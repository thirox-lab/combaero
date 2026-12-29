"""Second-law check per element and a control-volume ledger (#545).

Every converged solve is checked twice after the fact:

* **Per element: no flow work manufactured.** Over each element's control
  volume the entropy generation must not be negative::

      sigma = sum_out m s - sum_in m s - integral dQ / T  >=  0

  with ``s = cb.s_mass(Tt, X, Pt)`` (stagnation state; it includes the ideal
  mixing term) and the heat taken at the fluid's static temperature, which
  makes ``sigma`` the INTERNAL entropy generation -- a necessary condition
  that needs no wall temperature. Both sums and the heat integral are C++
  (``cb.entropy_generation``, ``cb.heat_entropy_flux``). For an adiabatic
  two-port of fixed composition sigma is exactly ``-m R ln(Pt_out / Pt_in)``,
  compressible flow included: "total pressure does not rise". Heating at Mach
  M costs total pressure and cooling may raise it (Rayleigh); the heat term
  allows exactly that, through the static temperature.

  Inside an element only its end Mach numbers are known (its own ``mach_in``
  / ``mach_out`` where it reports them), so the heat is taken along a linear
  Mach path and bracketed by constant-Mach paths at either end:
  ``sigma_norm_low <= sigma_norm <= sigma_norm_high``. ``sigma_norm = sigma /
  (R sum_in m)`` is dimensionless; for a two-port it is ``-ln(Pt_out /
  Pt_in)``. ``sigma_norm_high`` also takes bled gas at less than the
  duct's total pressure (see the chain below). A verdict is ``"pass"``, ``"fail"`` (``sigma_norm_high <
  -SIGMA_TOL``: even the most favourable path destroys entropy) or
  ``"not_checked"`` with the reason -- never a silent pass. A stream on the
  incompressible closure widens the band by that closure's resolution,
  order M^4 (``sigma_norm_resolution``; see ``_sigma``).

* **The network: mass and energy close over its control volume.** The
  streams crossing at the flow boundaries (``NetworkNode.is_flow_boundary``),
  the heat given to the network, and the heat leaving it (``Q_wall_out``, a
  wall's heat landing on a boundary; ``Q_loss``, a wall's heat to a HeatLoss
  side's external temperature, #970) or withheld (``Q_withheld``, heat a
  stagnant node cannot take). Enthalpy is absolute (formation included), so a
  combustor closes the balance as it is.

Both demote a converged solve that fails them to INCONSISTENT: the ledger
since #552, an element's verdict since #598. A ThermalWall's own check
(``wall_verdicts``) stays a report.

Control volumes
---------------
* A two-port element. The stream enters at its upstream node's state and
  leaves at the downstream node's total pressure (a merge chamber's main
  inlet: at the chamber's main face, either direction, #1477; a side stream:
  at the static it meets, #1545), with the upstream
  composition and the enthalpy its walls added (the solver deposits wall
  heat on the downstream node, so the node's own temperature is a mix).
* A merge chamber (``main_inlet`` declared, side streams present) with its
  side streams (#1480): each side stream at its own volume's inflow (its
  supply, a hole's drive pair) with its heat, the main at the main face in
  either direction, any other element leaving at the chamber's mixed state,
  the chamber's own heat as a station's. No element's volume holds the
  chamber, so with weak side jets it could raise the total pressure of the
  flow through it unrefused. Its verdict is keyed by the chamber node.
* A multi-port junction, the legacy ``TeeJunctionElement`` included (#1231).
  A stream into it at its port node's state; a stream out of it at the mix it
  delivers there, at the port node's total pressure (``_ports``).
* A chain of crossflow segments (a liner's backside duct). A segment's
  momentum spans half of each station, so one segment is not a control
  volume; the chain is. It is built from the segments' ``prev_seg`` /
  ``next_seg`` links; its stations are the nodes they declare
  (``from_kappa`` / ``to_kappa``), less any boundary. Streams crossing it:
  the chain's two ends, and every other element at a station (the holes), at
  the station's ``Pt`` (which a station's Pt = P closure makes its static
  pressure), a duct-fed hole at the duct's total, its drive (#1087). Against
  that a bleed station creates total pressure: Bassett's straight run gives
  what stays half a head per unit of flow bled, for small bleeds (#1125).
  The bled gas, the slow gas at the wall, gave it up, so ``sigma_norm_high``
  takes it at the total pressure that pays for that recovery and no more
  (``_bled_Pt``): a duct that bleeds most of its flow was refused with
  the loss left out (#1635). Heat on a station node is taken as raising
  the node's mixed stream to the node's temperature at constant impulse,
  which is reversible: its entropy is the gas's own rise, not a Mach path's
  (``_reversible_heat``, #1640). A hole whose jet brings
  axial momentum into the chain (``injection_angle_deg`` below 90, #813) is a
  member instead: its stream enters at its supply's total pressure. The
  chain's pressure recovery is the jet's, so closing the hole at the
  station's Pt would charge the chain with momentum it was given.

Not checked: elements without a solved flow and a stagnant control volume
(no flow through it).
"""

from __future__ import annotations

import copy
import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np

import combaero as cb
from combaero import _solver_tools

from .components import MassFlowBoundary, _applied_heat, _moving_total_P

#: Below this, sigma_norm counts as negative. Chosen from a sweep of 238 element
#: instances across the suite's networks plus 50 random junctions: the most
#: negative best-case sigma_norm_high seen was 0 (a lossless connection sits
#: exactly at 0) and the smallest real loss was 1.5e-5 (an iterative junction),
#: so nothing came within three orders of magnitude of this bound from below.
#: 1e-8 is 100x tighter than the former 1e-6 -- it now catches a sub-ppm
#: manufactured total pressure -- while keeping a ~10x margin over the ~1e-9
#: solver round-off. Global, not per element: no element class showed a noise
#: floor that would need a looser per-element bound (#545).
SIGMA_TOL = 1e-8

#: Above this relative mass or energy closure of the network's control volume,
#: a converged solve is demoted to INCONSISTENT (#552). Over the suite's
#: 25 147 accepted solves the worst closures were 4.2e-8 (mass) and 1.1e-7
#: (energy); the roots #552 found accepted were open by 4e-3 to 8e-3 in mass
#: (an LM fallback) and 2e-5 in energy (a stale reversed state). Both
#: reproducers converge closed on today's solver; this is the guard that would
#: have refused them.
LEDGER_CLOSURE_TOL = 1e-6


@dataclass
class _Stream:
    m: float  # > 0
    Tt: float
    Pt: float
    Y: Any
    #: (Pt - P) / P of the node whose Pt the stream carries when that node is
    #: on the incompressible closure, else 0 (see ``_sigma``, #598).
    x_inc: float = 0.0
    #: The total pressure ``sigma_norm_high`` takes the stream at where it is
    #: less than ``Pt``, the mean of the flow it is drawn from (bled gas,
    #: ``_bled_Pt``, #1635).
    Pt_least: float | None = None


class _Probe:
    """The (Tt, Y) of a stream, as a turbomachine's outlet_stagnation reads them."""

    def __init__(self, stream: Any) -> None:
        self.Tt = stream.Tt
        self.Y = stream.Y


@dataclass
class _Volume:
    inflows: list[_Stream] = field(default_factory=list)
    outflows: list[_Stream] = field(default_factory=list)
    #: Entropy the heat brought in [W/K], one entry per heat input, as
    #: (Mach linear along the path, lowest, highest): inside an element only
    #: the end Mach numbers are known, so the path is bracketed.
    heat: list[tuple[float, float, float]] = field(default_factory=list)


def _X(Y: Any) -> np.ndarray:
    return np.asarray(cb.mass_to_mole(list(Y)), dtype=float)


def _sigma(cv: _Volume) -> dict[str, float]:
    """sigma [W/K], sigma_norm [-] and its band, in C++: over the heat's Mach
    path, and over the total pressure of bled gas (``_bled_Pt``, #1635)."""

    def streams(sts: list[_Stream], least: bool = False) -> list[Any]:
        return [
            cb.MassStream(
                st.m,
                st.Tt,
                st.Pt if not least or st.Pt_least is None else st.Pt_least,
                list(st.Y),
            )
            for st in sts
        ]

    s_in, s_out = streams(cv.inflows), streams(cv.outflows)
    bled = any(st.Pt_least is not None for st in cv.outflows)
    s_out_least = streams(cv.outflows, least=True) if bled else s_out
    S_lin = sum(h[0] for h in cv.heat)
    S_low = sum(min(h) for h in cv.heat)
    S_high = sum(max(h) for h in cv.heat)
    central = cb.entropy_generation(s_in, s_out, S_lin)
    # Less heat entropy, more generation: the least favourable path is S_high.
    best = cb.entropy_generation(s_in, s_out_least, S_low) if cv.heat or bled else central
    worst = cb.entropy_generation(s_in, s_out, S_high) if cv.heat else central
    # THE INCOMPRESSIBLE CLOSURE'S RESOLUTION (#598). sigma_norm carries
    # -m ln(Pt) per stream over sum_in m. A stream on the incompressible
    # closure has its energy as (Pt - p_ref) / rho_i, each port at its own
    # constant density, where the gas has R T ln(Pt / p_ref): the two differ
    # by x_i |P_i - p_ref| / P + x_i^2 / 2 in ln(Pt), x = (Pt - P) / P its
    # head. With the static spread inside a control volume taken as at most
    # its largest head, each stream is resolved to x_i (x_max + x_i / 2).
    # Order gamma^2 M^4 / 4: an element lossless in its own model (an ideal
    # tee's loss_factor = 0 split) sits on the bound, and measured on that
    # split at port Mach 0.033 the gap was -3.0e-7 against a bound of
    # 1.1e-6. Zero on a compressible node.
    m_in = sum(st.m for st in cv.inflows)
    every = cv.inflows + cv.outflows
    x_max = max((st.x_inc for st in every), default=0.0)
    res = (
        sum(st.m * st.x_inc * (x_max + 0.5 * st.x_inc) for st in every) / m_in
        if m_in > 0.0
        else 0.0
    )
    out = {
        "sigma": float(central.sigma),
        "sigma_norm": float(central.sigma_norm),
        "sigma_norm_low": float(worst.sigma_norm) - res,
        "sigma_norm_high": float(best.sigma_norm) + res,
    }
    if res:
        out["sigma_norm_resolution"] = res
    return out


class SecondLawReport:
    """Evaluates both checks on a solver's converged vector ``x``."""

    def __init__(
        self, solver: Any, x: np.ndarray, sol: dict[str, Any], ctx: Any | None = None
    ) -> None:
        from ._eval_context import EvalContext

        self.solver = solver
        self.net = solver.network
        self.x = x
        self.sol = sol
        self.ctx = ctx if ctx is not None else (solver._last_solve_ctx or EvalContext())
        self._states: dict[str, Any] = {}

    # -- states and flows -------------------------------------------------

    def _state(self, nid: str) -> Any:
        if nid not in self._states:
            self._states[nid] = self.solver._get_node_state(self.net.nodes[nid], self.x, self.ctx)
        return self._states[nid]

    def _flow(self, eid: str) -> float | None:
        idx = self.solver._unknown_indices.get(eid, [])
        if not idx or not self.solver.unknown_names[idx[0]].endswith(".m_dot"):
            return None
        return float(self.x[idx[0]])

    def _mach(self, nid: str) -> float:
        return float(self.sol.get(f"{nid}.mach", 0.0) or 0.0)

    def _wall_heat_into(self, eid: str) -> float:
        """Heat the thermal walls give element ``eid``'s own stream [W] (Q > 0
        runs A -> B); none where the wall heats a node's gas (#1624), which
        books it."""
        if self.net.elements[eid].wall_gas_node is not None:
            return 0.0
        q = 0.0
        for wid, wall in self.net.walls.items():
            Q = self.sol.get(f"{wid}.Q")
            if Q is None:
                continue
            if wall.element_a == eid:
                q -= float(Q)
            if wall.element_b == eid:
                q += float(Q)
        return q

    def _element_mach(self, eid: str, up: str, dn: str, forward: bool) -> tuple[float, float]:
        """The duct's Mach at the element's inlet and outlet, in flow order.

        An element that reports ``mach_in`` / ``mach_out`` knows its duct's;
        the end nodes may be plenums at Mach 0.
        """
        diag = (self.sol.get("__element_diag__") or {}).get(eid) or {}
        m_from = diag.get("mach_in")
        m_to = diag.get("mach_out")
        if m_from is None or m_to is None:
            return self._mach(up), self._mach(dn)
        a, b = abs(float(m_from)), abs(float(m_to))
        return (a, b) if forward else (b, a)

    def _heat_entropy(
        self, m: float, T0_in: float, T0_out: float, Y: Any, M_in: float, M_out: float
    ) -> tuple[float, float, float]:
        Y = list(Y)
        lin = float(cb.heat_entropy_flux(m, T0_in, T0_out, Y, M_in, M_out))
        if M_in == M_out:
            return lin, lin, lin
        a = float(cb.heat_entropy_flux(m, T0_in, T0_out, Y, M_in, M_in))
        b = float(cb.heat_entropy_flux(m, T0_in, T0_out, Y, M_out, M_out))
        return lin, min(a, b, lin), max(a, b, lin)

    def _incompressible_head(self, nid: str) -> float:
        """(Pt - P) / P at a node on the incompressible closure, else 0 (#598)."""
        if getattr(self.net.nodes[nid], "regime", None) != "incompressible":
            return 0.0
        st = self._state(nid)
        P, Pt = float(st.P), float(st.Pt)
        return max(Pt - P, 0.0) / P if P > 0.0 else 0.0

    def _stream_at(
        self, nid: str, m: float, Pt: float | None = None, pt_node: str | None = None
    ) -> _Stream:
        """The stream at ``nid``'s state; its Pt from ``Pt`` (taken at node
        ``pt_node``) when given."""
        st = self._state(nid)
        return _Stream(
            m,
            float(st.Tt),
            float(st.Pt if Pt is None else Pt),
            st.Y,
            self._incompressible_head(nid if Pt is None else (pt_node or nid)),
        )

    def _heated(self, inflow: _Stream, Q: float) -> float:
        """Total temperature after ``Q`` [W] is added to ``inflow``."""
        if not Q:
            return inflow.Tt
        X = _X(inflow.Y)
        h = float(cb.h_mass(inflow.Tt, X)) + Q / inflow.m
        # An enthalpy no positive T reaches (a wall taking 3.5 MJ/kg from a
        # stream holding 1.45): the inverse raises (#606).
        try:
            return float(cb.calc_T_from_h_mass(h, X, inflow.Tt))
        except RuntimeError as err:
            raise ValueError(
                f"the heat ({Q:.4g} W) takes more than the stream's enthalpy "
                f"({inflow.m:.4g} kg/s at {inflow.Tt:.1f} K)"
            ) from err

    def _chamber_face_Pt(self, eid: str, nid: str, m_into: float) -> float | None:
        """The total pressure at which ``eid`` meets merge chamber ``nid``:
        the main face where it is the declared main inlet with side streams,
        the side static where it is a side stream without a drive of its own
        (#1545: its head is lost there, and reversed it draws gas at rest),
        else None. ``m_into`` is the element's signed flow
        into the chamber.

        A merge chamber's declared main inlet meets the chamber at its main
        FACE, not at its mixed outlet state (#471), in either direction (the
        face is kept for a reversed main, #493): the face is the one the
        solver hands the element (NetworkSolver._chamber_face). Forward, the side
        jets can lift the chamber's Pt above the main duct's own inlet Pt
        without the duct manufacturing anything. Reversed, the duct draws from
        the face: with the jets entering at 90 deg and leaving both ends, the
        impulse balance puts the stagnant main end above the tail's static by
        about rho u^2, above the tail's Pt (#1477: 120,330 Pa at the face
        against 120,289 Pa mixed; booked at the mixed Pt, the duct's 30 Pa
        friction loss read as an 11 Pa gain and the root was refused).
        """
        node = self.net.nodes[nid]
        st = self._state(nid)
        if self.net.elements[eid].meets_chamber_side(node):
            return float(node.side_static(st)[0])
        if not (
            getattr(node, "main_inlet", None) == eid
            and getattr(node, "has_side_streams", lambda _st=None: False)(st)
        ):
            return None
        face_in = copy.copy(st)
        face_in.m_dot = m_into
        return float(node.main_face_state(face_in, m_main=m_into)[1])

    def _outlet_Pt(self, eid: str, dn: str, m: float, forward: bool) -> float:
        """Total pressure the element delivers at its outlet node: a merge
        chamber's main face or side where it arrives forward at one
        (_chamber_face_Pt), else the node's Pt."""
        face = self._chamber_face_Pt(eid, dn, m) if forward else None
        return float(self._state(dn).Pt) if face is None else face

    def _segment_feed_Pt(self, element: Any) -> float:
        """The total pressure a crossflow segment's gas enters it with. A
        station node holds the duct's static, so its Pt lacks the segment's
        dynamic head (#1617): the segment's own end state has it."""
        st_in, st_out = self._state(element.from_node), self._state(element.to_node)
        m = self._flow(element.id)
        st_in, st_out = copy.copy(st_in), copy.copy(st_out)
        st_in.m_dot = st_out.m_dot = m
        flows = self.solver._network_flows(element, self.x)
        terms = element._momentum_terms(st_in, st_out, flows, self.ctx)
        src, dst, _, _ = element._duct_ends(st_in, st_out, terms, self.ctx)
        return float((src if m >= 0.0 else dst).Pt)

    # -- control volumes ---------------------------------------------------

    def _drive_pair(self, element: Any) -> Any:
        """A hole's drive pair (#1087, _HoleCdChain.drive_pair), or None
        where its streams are at its nodes' Pt."""
        chain = getattr(element, "_hole_cd", None)
        if chain is None:
            return None
        flows = self.solver._network_flows(element, self.x)
        # The state the solver hands the hole (a merge chamber's side static).
        out = copy.copy(self._state(element.to_node))
        self.solver._chamber_face(element, self.net.nodes[element.to_node], out)
        return chain.drive_pair(self._state(element.from_node), out, flows)

    def _two_port(self, eid: str, element: Any) -> _Volume | str:
        m = self._flow(eid)
        if m is None:
            return "no solved flow"
        up, dn = (
            (element.from_node, element.to_node)
            if m >= 0.0
            else (
                element.to_node,
                element.from_node,
            )
        )
        m = abs(m)
        if m < cb.MIXER_HEAT_MDOT_FLOOR:
            return "no flow"
        forward = up == element.from_node
        inflow = self._stream_at(up, m)
        if not forward:
            # A reversed main inlet draws from its chamber's main face (#1477),
            # a reversed side stream from the side static (#1545).
            face = self._chamber_face_Pt(eid, up, -m)
            if face is not None:
                inflow.Pt = face
        Q = self._wall_heat_into(eid)
        Tt_out = self._heated(inflow, Q)
        if getattr(element, "outlet_stagnation", None) is not None and forward:
            # A compressor or turbine (#893): shaft work enters as enthalpy and
            # carries no entropy, so the outlet is the machine's own Tt_out.
            # sigma >= 0 then holds for an efficiency <= 1.
            Tt_out = float(element.outlet_stagnation(_Probe(inflow))[0])
        outflow = _Stream(
            m,
            Tt_out,
            self._outlet_Pt(eid, dn, m, forward),
            inflow.Y,
            self._incompressible_head(dn),
        )
        pair = self._drive_pair(element)
        if pair is not None:
            # A hole between its drive pair (#1087): the stream leaves its
            # supply at the drive (a duct-fed hole's duct total) and its jet
            # discharges at the pressure it drives against (a merge
            # chamber's side static); reversed, it draws from that pressure and
            # discharges against the drive.
            inflow.Pt, outflow.Pt = (pair.p_up, pair.p_dn) if forward else (pair.p_dn, pair.p_rev)
        cv = _Volume([inflow], [outflow])
        if Q:
            M_in, M_out = self._element_mach(eid, up, dn, forward)
            cv.heat.append(self._heat_entropy(m, inflow.Tt, Tt_out, inflow.Y, M_in, M_out))
        return cv

    def _port_stream(
        self,
        pid: str,
        m_out: float,
        nodes: list[str],
        flows: list[float],
        dflows: list[dict[int, float]],
    ) -> _Stream:
        """Stream at junction port ``pid``, ``m_out`` positive leaving the
        junction."""
        st = self._stream_at(pid, abs(m_out))
        if m_out > 0.0:
            streams = [
                cb.MassStream(m, float(self._state(src).Tt), 0.0, list(self._state(src).Y))
                for src, m, _ in self.solver._junction_streams(pid, nodes, flows, dflows)
            ]
            if streams:
                mix = _solver_tools.mixer_from_streams_and_jacobians(streams, Q=0.0, fraction=0.0)
                st.Tt, st.Y = float(mix.Tt_mix), list(mix.Y_mix)
        return st

    def _ports(self, nodes: list[str], flows: list[float]) -> _Volume | str:
        """A junction's control volume, ``flows`` positive leaving it.

        A stream into the junction is at its port node's state. A stream out
        of it leaves at the mix the junction delivers there -- the streams
        ``_junction_streams`` gives that port, from the suppliers' port
        states -- at the port node's total pressure: as a two-port's outflow
        leaves at its inflow's state (#1231). The port node's own state is
        that mix only when nothing else feeds the node. A legacy tee port
        also taking a side stream (a chamber with a second inlet) or held at
        a boundary's set Tt read that other gas as the tee's: a cold side
        stream into a forward tee's outlet chamber gave sigma_norm -0.16 to
        -2.1, an 800 K supply into a 300 K boundary -3.5, and a hot one could
        hide a real violation.
        """
        cv = _Volume()
        dflows: list[dict[int, float]] = [{} for _ in nodes]
        for pid, m_out in zip(nodes, flows, strict=True):
            if m_out == 0.0:
                continue
            st = self._port_stream(pid, m_out, nodes, flows, dflows)
            (cv.outflows if m_out > 0.0 else cv.inflows).append(st)
        if sum(st.m for st in cv.inflows) < cb.MIXER_HEAT_MDOT_FLOOR:
            return "no flow"
        return cv

    def _junction_flows(self, eid: str, element: Any) -> tuple[list[str], list[float]] | str:
        """Port nodes and signed flows (positive leaving the junction) for a
        multi-port junction or legacy tee."""
        from .components import TeeJunctionElement

        if isinstance(element, TeeJunctionElement):
            ind = self.solver._unknown_indices.get(eid, [])
            if len(ind) < 2:
                return "no solved flow"
            nodes, flows, _, _ = element.port_flows(self.x, ind)
            return nodes, flows
        flows = []
        for i, pid in enumerate(element.port_nodes):
            outer = element._port_element_ids[i]
            m = self._flow(outer) if outer else None
            if m is None:
                return f"port {pid} has no solved flow"
            flows.append(float(element._port_signs[i]) * m)  # > 0 leaves the junction
        return list(element.port_nodes), flows

    def _junction(self, element: Any) -> _Volume | str:
        pf = self._junction_flows(element.id, element)
        return pf if isinstance(pf, str) else self._ports(*pf)

    def _tee(self, eid: str, element: Any) -> _Volume | str:
        """The legacy TeeJunctionElement (#1231): its three legs as a
        junction's ports."""
        pf = self._junction_flows(eid, element)
        return pf if isinstance(pf, str) else self._ports(*pf)

    def _momentum_jets(self, members: list[str]) -> list[str]:
        """Holes at the chain's stations whose jets join it with axial
        momentum (#813): a non-normal ``injection_angle_deg``, flowing in, as
        declared or backwards (#1641)."""
        stations = self._stations(members)
        out = []
        for eid, element in self.net.elements.items():
            if eid in members:
                continue
            angle = getattr(element, "injection_angle_deg", None)
            if angle is None or abs(np.cos(np.radians(float(angle)))) < 1e-12:
                continue
            m = self._flow(eid)
            if m and (element.to_node if m > 0.0 else element.from_node) in stations:
                out.append(eid)
        return out

    def _chain(self, members: list[str], jets: list[str] | None = None) -> _Volume | str:
        """A crossflow chain: its stations are the nodes its members declare.
        ``jets`` enter at their supply's total pressure (``_momentum_jets``)."""
        from .components import MultiPortChamberBase, TeeJunctionElement

        els = self.net.elements
        stations = self._stations(members)
        jets = jets or []
        cv = _Volume()
        for eid, element in els.items():
            if isinstance(element, (TeeJunctionElement, MultiPortChamberBase)):
                ports = (
                    [element.common_node, element.straight_node, element.branch_node]
                    if isinstance(element, TeeJunctionElement)
                    else list(element.port_nodes)
                )
                if not any(n in stations for n in ports):
                    continue
                pf = self._junction_flows(eid, element)
                if isinstance(pf, str):
                    return f"element {eid} at a station: {pf}"
                nodes, flows = pf
                dflows: list[dict[int, float]] = [{} for _ in nodes]
                for pid, m_out in zip(nodes, flows, strict=True):
                    if pid not in stations or m_out == 0.0:
                        continue
                    st = self._port_stream(pid, m_out, nodes, flows, dflows)
                    (cv.inflows if m_out > 0.0 else cv.outflows).append(st)
                continue
            touches = [n for n in (element.from_node, element.to_node) if n in stations]
            if not touches:
                continue
            m = self._flow(eid)
            if m is None:
                return f"element {eid} at a station has no solved flow"
            if eid in members:
                # a chain end: the member's far node is outside the chain
                outside = [n for n in (element.from_node, element.to_node) if n not in stations]
                if not outside:
                    continue
                far = outside[0]
                into_chain = (m >= 0.0) == (element.from_node == far)
                st_node = far if into_chain else touches[0]
                # At a merge chamber: its main face or side static, as in
                # _two_port, not the mixed Pt (#1617).
                Pt = self._chamber_face_Pt(eid, far, -abs(m) if into_chain else abs(m))
                if Pt is None:
                    Pt = self._state(far).Pt
                stream = self._stream_at(st_node, abs(m), Pt=Pt, pt_node=far)
                if not into_chain:
                    # its wall heat lands on the far node: add it on the way out
                    Q = self._wall_heat_into(eid)
                    if Q:
                        T0_in = stream.Tt
                        stream.Tt = self._heated(stream, Q)
                        forward = element.to_node == far
                        M_in, M_out = self._element_mach(eid, touches[0], far, forward)
                        cv.heat.append(
                            self._heat_entropy(stream.m, T0_in, stream.Tt, stream.Y, M_in, M_out)
                        )
                if stream.m:
                    (cv.inflows if into_chain else cv.outflows).append(stream)
            else:
                if eid in jets and len(touches) == 2:
                    # A momentum jet is a member of the chain's control volume
                    # (group = chain + jets): when both ends are stations of
                    # this chain it is wholly internal and does not cross the
                    # control-volume boundary.
                    continue
                # A hole (or any other two-port) at one station, or bridging
                # two stations of the same chain (#1614): book every end that
                # touches a station, each with its own state, so the control
                # volume closes in mass and the declared direction does not
                # decide the verdict.
                src = element.from_node if m >= 0.0 else element.to_node
                for station in touches:
                    into_chain = (m >= 0.0) == (element.to_node == station)
                    at = src if eid in jets else station
                    Pt = self._state(at).Pt
                    pair = self._drive_pair(element) if at == element.from_node else None
                    if pair is not None and (pair.supply or pair.conv is not None):
                        # A duct-fed hole at its drive pair (#1087): it draws at
                        # the duct's total, and a reversed jet discharges at
                        # p_rev (the total, or the station static where a
                        # converted static-referenced Cd recovers no head, a
                        # MomentumChamberNode station's included).
                        Pt = pair.p_up if m >= 0.0 else pair.p_rev
                    stream = self._stream_at(
                        src if into_chain else station,
                        abs(m),
                        Pt=Pt,
                        pt_node=at,
                    )
                    if not into_chain and pair is not None and pair.supply:
                        stream.Pt_least = self._bled_Pt(station, members, stream.Pt, jets)
                    if stream.m:
                        (cv.inflows if into_chain else cv.outflows).append(stream)
        for nid in stations:
            node = self.net.nodes[nid]
            wall_q = (
                self.ctx.wall_Q.get(nid, 0.0) if nid in self.solver._wall_coupled_nodes else 0.0
            )
            q = _applied_heat(node, extra_Q=wall_q, target_Q=self.ctx.target_Q)
            q -= float(self.sol.get(f"{nid}.Q_withheld", 0.0))
            m_thru = sum(m for m, _, _ in self.solver._node_inflows(nid, self.ctx))
            if q and m_thru > 0.0:
                # the node's heat raised its mixed stream to the node's Tt
                st = self._state(nid)
                X = _X(st.Y)
                T0_out = float(st.Tt)
                h_before = float(cb.h_mass(T0_out, X)) - q / m_thru
                T0_in = float(cb.calc_T_from_h_mass(h_before, X, T0_out))
                station = getattr(node, "_crossflow_station", None)
                if station is None:
                    M = self._mach(nid)
                    cv.heat.append(self._heat_entropy(m_thru, T0_in, T0_out, st.Y, M, M))
                    continue
                m_a, m_b = station.segment_flows({eid: self._flow(eid) or 0.0 for eid in members})
                seg = station.arriving or station.leaving
                cv.heat.append(
                    self._reversible_heat(
                        nid,
                        m_thru,
                        (max(m_a, 0.0), max(-m_b, 0.0)),
                        station.area,
                        T0_in,
                        seg.regime == "incompressible",
                    )
                )
        if sum(st.m for st in cv.inflows) < cb.MIXER_HEAT_MDOT_FLOOR:
            return "no flow"
        return cv

    def _reversible_heat(
        self,
        nid: str,
        m_thru: float,
        arriving: tuple[float, ...],
        area: float,
        T0_in: float,
        incompressible: bool,
    ) -> tuple[float, float, float]:
        """Entropy [W/K] the heat brings that takes ``m_thru`` through node
        ``nid`` from ``T0_in`` to the node's Tt, thrice, as the band of a heat
        with no band (#1640). ``arriving``: the flows along the duct.

        Heated at constant area and flow a gas keeps its impulse (Rayleigh),
        and that is reversible: the heat's entropy is the rise of the gas's
        own, s(T0, Pt) after less before, the state before from the balance
        the arriving stream obeys (C++ ``chamber_merge_face_state``). Each
        stream that arrives along the duct is heated at its own flow, as its
        segment's row has it; what joins from the side is heated at rest. No
        Mach path has to be assumed, and a chain that is lossless in the model
        comes out at zero. Booked at the node's own Mach number it came out
        below, by M^2 (dT/T)^2. On the incompressible closure each state's
        head is at the density of its own static pressure, as the segment on
        either side has it."""
        st = self._state(nid)
        P, T0_out, X, Y = float(st.P), float(st.Tt), list(st.X), list(st.Y)

        def rise(m: float) -> float:
            before = after = P
            if m > 0.0 and area > 0.0:
                face = cb.chamber_merge_face_state(
                    m, T0_in, X, m, P, T0_out, X, 0.0, area, incompressible
                )
                if incompressible:
                    half = 0.5 * (m / area) ** 2
                    static = float(face.P_face)
                    before = static + half / float(cb.density(T0_in, static, X))
                    after = P + half / float(cb.density(T0_out, P, X))
                else:
                    before = float(face.Pt_face)
                    after = _moving_total_P(P, T0_out, Y, m, area).Pt
            return float(cb.s_mass(T0_out, X, after) - cb.s_mass(T0_in, X, before))

        S = sum(m * rise(m) for m in arriving if m > 0.0)
        S += (m_thru - sum(arriving)) * rise(0.0)
        return S, S, S

    def _bled_Pt(
        self, nid: str, members: list[str], drive: float, jets: list[str] | None = None
    ) -> float | None:
        """The total pressure of the gas a station bleeds that pays for what
        Bassett's straight run gives the rest there, and no more (#1635).

        Over the station, with m the arriving flow and h its head, q m runs
        on, s m leaves through the side, and ``jets`` bring axial momentum J
        (along the arriving flow). The momentum balance the segments' ends
        obey (``_StationFace``) puts the duct's statics either side of the
        node's, at mid-station; to first order at P + D and P - D,

            D = (q^2 - 1 + kappa s) h - J / 2A,  kappa = STATION_KAPPA_BLEED_BASSETT

        and so its totals before and after. The bled gas closes the balance
        of sum m ln Pt, each other stream as the check books it: a jet at its
        supply's total, anything else that joins at P. For a small bleed
        alone that is half a head over P: the slow gas at the wall. J is
        taken here from the jets' own supplies, not from the station's model:
        a momentum the model made too large must not pay for itself.
        Not a claim about where it sits: the least the check has to grant for
        a recovery that is measured. One beyond it still counts as created.
        At least P. None where it is no less than ``drive``, the hole's own
        (no credit due), where no flow both arrives along the duct and stays
        in it, or where a tee or junction shares the station (its streams are
        not read here)."""
        from .components import _moving_static_T

        station = getattr(self.net.nodes[nid], "_crossflow_station", None)
        if station is None:
            return None
        flows = {eid: self._flow(eid) or 0.0 for eid in members}
        m_a, m_b = station.segment_flows(flows)
        if m_a * m_b <= 0.0:
            return None
        arriving, onward = (m_a, m_b) if m_a > 0.0 else (-m_b, -m_a)
        st = self._state(nid)
        P = float(st.P)
        leaving = 0.0
        joining: list[tuple[float, float]] = []  # flow, total pressure as booked
        J = 0.0  # along the chain's declared direction
        for eid, e in self.net.elements.items():
            if eid in members or nid not in {*e.all_source_nodes(), *e.all_sink_nodes()}:
                continue
            m = self._flow(eid)
            if m is None or nid not in (e.from_node, e.to_node):
                return None
            out = m if e.from_node == nid else -m
            if out > 0.0:
                leaving += out
            elif eid in (jets or ()):
                backwards = e.from_node == nid
                supply = self._state(e.to_node if backwards else e.from_node)
                joining.append((-out, float(supply.Pt)))
                jet = cb.jet_impulse(-out, supply.Pt, supply.Tt, P, supply.X)
                axial = math.cos(math.radians(e.injection_angle_deg))
                J += jet.J * axial * (e._reversed_jet_sign if backwards else 1.0)
            else:
                joining.append((-out, P))
        if leaving <= 0.0:
            return None
        seg = station.arriving or station.leaving
        incompressible = seg.regime == "incompressible"
        T = _moving_static_T(st, station.mean_flow(flows), station.area, incompressible).T
        rho = float(cb.density(T, P, list(st.X)))
        J = J if m_a > 0.0 else -J
        taken = cb.STATION_KAPPA_BLEED_BASSETT * leaving * arriving / (rho * station.area)
        S = 0.5 * (J - taken)  # [N], half on either side
        m_node = math.sqrt(0.5 * (arriving**2 + onward**2))

        def total(m: float, side: float) -> float:
            X, Tt = list(st.X), float(st.Tt)
            face = cb.chamber_merge_face_state(
                m, Tt, X, m_node, P, Tt, X, side, station.area, incompressible
            )
            return float(face.Pt_face)

        balance = arriving * math.log(total(arriving, S))
        balance -= onward * math.log(total(onward, -S))
        balance += sum(m * math.log(Pt) for m, Pt in joining)
        # What the flows do not close (rounding) is no pressure of the bled gas's.
        balance -= (arriving - onward + sum(m for m, _ in joining) - leaving) * math.log(P)
        ln_Pt = max(balance / leaving, math.log(P))
        return math.exp(ln_Pt) if ln_Pt < math.log(drive) else None

    def _stations(self, members: list[str]) -> set[str]:
        """Nodes a member declares a station (``from_kappa`` / ``to_kappa``).

        A boundary is never inside a control volume: an impingement array's
        last segment declares its exit (a PressureBoundary) a station whose
        onward flow is zero, and the stream into it leaves the chain.
        """
        out: set[str] = set()
        for eid in members:
            e = self.net.elements[eid]
            if e.from_kappa is not None:
                out.add(e.from_node)
            if e.to_kappa is not None:
                out.add(e.to_node)
        return {nid for nid in out if not self.net.nodes[nid].is_boundary}

    def _chains(self) -> list[list[str]]:
        from .components import CrossflowSegmentElement

        segs = {
            eid: e for eid, e in self.net.elements.items() if isinstance(e, CrossflowSegmentElement)
        }
        # A link is undirected: a segment that names no neighbour (one whose
        # only station is a neighbour's, #1150) is still in the chain of the
        # segment that names it. Walking only the links each segment declares
        # made it a chain of its own, visited first in insertion order, and
        # its control volume booked the station's static as a Pt: sigma < 0.
        adj: dict[str, set[str]] = {eid: set() for eid in segs}
        for eid, e in segs.items():
            for n in (e.prev_seg, e.next_seg):
                if n in segs:
                    adj[eid].add(n)
                    adj[n].add(eid)
        seen: set[str] = set()
        chains: list[list[str]] = []
        for eid in segs:
            if eid in seen:
                continue
            chain, todo = [], [eid]
            while todo:
                cur = todo.pop()
                if cur in seen:
                    continue
                seen.add(cur)
                chain.append(cur)
                todo += sorted(adj[cur])
            chains.append(sorted(chain))
        return chains

    # -- reports -----------------------------------------------------------

    def _merge_chambers(self) -> list[str]:
        """Merge chambers (a declared ``main_inlet``) with side streams at this
        root: the nodes whose own control volume is checked (#1480)."""
        out = []
        for nid, node in self.net.nodes.items():
            if getattr(node, "main_inlet", None) is None:
                continue
            if getattr(node, "has_side_streams", lambda _st=None: False)(self._state(nid)):
                out.append(nid)
        return out

    def _merge_chamber(self, nid: str) -> _Volume | str:
        """A merge chamber with its side streams as one control volume (#1480).

        No element's own volume holds the chamber: its side streams are booked
        out at the side static, its main at the main face (#471, #1477),
        its outlet from the mixed state. With weak inclined jets through large
        holes the impulse balance raised the total pressure of the flow
        through it unrefused (side 120,100 Pa, gas 120,090 Pa, exit 119,500
        Pa, 4 x 43 mm holes at 30 deg: sigma_norm -4.8e-4). Here each side
        stream enters at its own volume's inflow (its supply, a hole's drive
        pair; the most lenient choice, the holes' own losses included) with
        its heat, the main enters or leaves at the face, any other element
        leaves at the chamber's mixed state, and the chamber's own heat is
        booked as a station's (_chain).
        """
        from .components import CrossflowSegmentElement

        node = self.net.nodes[nid]
        cv = _Volume()
        side_q = 0.0  # wall heat of the side streams, in their own volumes
        for eid, element in self.net.elements.items():
            ends = (element.from_node, element.to_node)
            if nid not in ends:
                ports = set(element.all_source_nodes()) | set(element.all_sink_nodes())
                if nid in ports:
                    # A port that is neither end (a branching tee's branch):
                    # its flow is not this two-port's, so the volume would not
                    # close in mass (#1485 review).
                    return f"element {eid} meets the chamber at a port that is not an end"
                continue
            m = self._flow(eid)
            if m is None:
                return f"element {eid} at the chamber has no solved flow"
            into = (element.to_node == nid) == (m > 0.0)
            m = abs(m)
            if m == 0.0:
                continue
            if eid == node.main_inlet:
                # At the main face, in either direction: arriving with the
                # main's own gas, leaving with the chamber's.
                face = self._chamber_face_Pt(eid, nid, m if into else -m)
                src = element.from_node if (into and element.to_node == nid) else nid
                (cv.inflows if into else cv.outflows).append(
                    self._stream_at(src, m, Pt=face, pt_node=nid)
                )
            elif into and m < cb.MIXER_HEAT_MDOT_FLOOR:
                # Too little for a volume of its own, but booked: left out, the
                # mass does not close, and the entropy the others carry with
                # it read as a loss of 0.03 for 5e-7 of 3e-4 kg/s (#1545).
                cv.inflows.append(self._stream_at(ends[0] if ends[1] == nid else ends[1], m))
            elif into:
                part = self._two_port(eid, element)
                if isinstance(part, str):
                    return f"side stream {eid}: {part}"
                if isinstance(element, CrossflowSegmentElement):
                    part.inflows[0].Pt = self._segment_feed_Pt(element)
                cv.inflows.extend(part.inflows)
                cv.heat.extend(part.heat)
                side_q += self._wall_heat_into(eid)
            else:
                cv.outflows.append(self._stream_at(nid, m))
        wall_q = self.ctx.wall_Q.get(nid, 0.0) if nid in self.solver._wall_coupled_nodes else 0.0
        q = _applied_heat(node, extra_Q=wall_q, target_Q=self.ctx.target_Q)
        q -= float(self.sol.get(f"{nid}.Q_withheld", 0.0))
        # The solver deposits a side stream's wall heat on the chamber (its
        # downstream node), so the chamber's wall heat holds it; it is booked
        # once, in the side stream's own volume above, with its Mach path
        # (#1485 review: counted twice, 8.4 kW into a side channel refused a
        # genuine root at -0.29).
        q -= side_q
        m_thru = sum(m for m, _, _ in self.solver._node_inflows(nid, self.ctx))
        if q and m_thru > 0.0:
            st = self._state(nid)
            X = _X(st.Y)
            T0_out = float(st.Tt)
            h_before = float(cb.h_mass(T0_out, X)) - q / m_thru
            T0_in = float(cb.calc_T_from_h_mass(h_before, X, T0_out))
            main = self._flow(node.main_inlet) or 0.0
            if self.net.elements[node.main_inlet].to_node != nid:
                main = -main
            cv.heat.append(
                self._reversible_heat(
                    nid,
                    m_thru,
                    (max(main, 0.0),),
                    float(node.area or 0.0),
                    T0_in,
                    node.regime == "incompressible",
                )
            )
        if sum(st.m for st in cv.inflows) < cb.MIXER_HEAT_MDOT_FLOOR:
            return "no flow"
        return cv

    def element_verdicts(self) -> dict[str, dict[str, Any]]:
        from .components import MultiPortChamberBase, TeeJunctionElement

        out: dict[str, dict[str, Any]] = {}

        def record(eids: list[str], build: Any, group: str | None) -> None:
            # A REPORT must never take the solve down: a control volume that
            # cannot be evaluated (a converged but clamped state, heat beyond
            # what a stream holds) is not checked, and says why.
            try:
                cv = build()
                verdict_or_reason: dict[str, Any] | str = cv if isinstance(cv, str) else _sigma(cv)
            except (ValueError, RuntimeError) as exc:
                verdict_or_reason = f"cannot be evaluated: {exc}"
            if isinstance(verdict_or_reason, str):
                # The band keys stay, NaN: a result has the same keys whatever
                # its operating point (zero flow has no sigma per unit flow).
                verdict: dict[str, Any] = {
                    "verdict": "not_checked",
                    "reason": verdict_or_reason,
                    "sigma_norm": math.nan,
                    "sigma_norm_low": math.nan,
                    "sigma_norm_high": math.nan,
                }
            else:
                verdict = verdict_or_reason
                # Fail only where even the most favourable Mach path does.
                ok = verdict["sigma_norm_high"] >= -SIGMA_TOL
                verdict["verdict"] = "pass" if ok else "fail"
            if group:
                verdict["group"] = group
            for eid in eids:
                out[eid] = dict(verdict)

        chained: set[str] = set()
        for chain in self._chains():
            if not self._stations(chain):
                continue  # no side streams: each segment is a plain two-port
            jets = self._momentum_jets(chain)
            group = sorted(chain + jets)
            chained.update(group)
            record(
                group,
                lambda chain=chain, jets=jets: self._chain(chain, jets),
                group="+".join(group),
            )
        for eid, element in self.net.elements.items():
            if eid in chained:
                continue
            if isinstance(element, TeeJunctionElement):
                record([eid], lambda eid=eid, element=element: self._tee(eid, element), None)
            elif isinstance(element, MultiPortChamberBase):
                record([eid], lambda element=element: self._junction(element), None)
            else:
                record([eid], lambda eid=eid, element=element: self._two_port(eid, element), None)
        # Each merge chamber with its side streams, keyed by the chamber node
        # (#1480): no element's verdict is replaced.
        for nid in self._merge_chambers():
            record([nid], lambda nid=nid: self._merge_chamber(nid), f"chamber:{nid}")
        return out

    def _wall_side_entropy(self, eid: str, Q_in: float) -> tuple[float, float, float]:
        """Entropy [W/K] the heat ``Q_in`` brings into element ``eid``'s stream,
        integrated along the stream's own temperature path (lin, low, high)."""
        element = self.net.elements.get(eid)
        if element is None:
            raise ValueError(f"'{eid}' is a node, not a flowing element")
        n_walls = sum(1 for w in self.net.walls.values() if eid in w.heated_endpoints)
        if n_walls > 1:
            raise ValueError(f"'{eid}' carries {n_walls} walls; their heat paths are shared")
        if element.wall_gas_node is not None:
            # The heat goes to the gas mixed at that node, which leaves at the
            # node's Tt (#1624).
            nid = element.wall_gas_node
            m = sum(q for q, _, _ in self.solver._node_inflows(nid, self.ctx))
            if m < cb.MIXER_HEAT_MDOT_FLOOR:
                raise ValueError(f"'{nid}' has no solved flow")
            out = self._stream_at(nid, m)
            M = self._mach(nid)
            return self._heat_entropy(m, self._heated(out, -Q_in), out.Tt, out.Y, M, M)
        m = self._flow(eid)
        if m is None or abs(m) < cb.MIXER_HEAT_MDOT_FLOOR:
            raise ValueError(f"'{eid}' has no solved flow")
        up, dn = (
            (element.from_node, element.to_node)
            if m >= 0.0
            else (element.to_node, element.from_node)
        )
        inflow = self._stream_at(up, abs(m))
        Tt_out = self._heated(inflow, Q_in)
        M_in, M_out = self._element_mach(eid, up, dn, up == element.from_node)
        return self._heat_entropy(abs(m), inflow.Tt, Tt_out, inflow.Y, M_in, M_out)

    def wall_verdicts(self) -> dict[str, dict[str, Any]]:
        """Each ThermalWall as its own control volume (#551).

        The heat leaves side A's stream and enters side B's, each at that
        stream's own temperature along its path, so the wall generates
        ``sigma_wall = S_A + S_B`` [W/K] with ``S = integral dQ / T`` (negative
        on the side giving heat). It is negative when heat runs from the
        stream that is colder on average to the hotter one -- a wall model
        with no capacity limit can do that (a hot stream cooled below the cold
        stream's inlet). Evaluating it at the temperatures the wall model sees
        instead would be vacuous: ``Q = U (T_A - T_B)`` makes ``Q (1/T_B -
        1/T_A)`` non-negative by construction.

        A necessary condition, not a sufficient one: the path means can stay
        ordered while the end temperatures cross. ``sigma_wall_norm`` is
        ``sigma_wall`` over the mean ``|S|`` of the two sides. A REPORT only.
        """
        out: dict[str, dict[str, Any]] = {}
        for wid, wall in self.net.walls.items():
            Q = self.sol.get(f"{wid}.Q")
            if Q is None:
                out[wid] = {"verdict": "not_checked", "reason": "no heat solved for this wall"}
                continue
            if wall.adiabatic:
                out[wid] = {"verdict": "pass", "sigma_wall": 0.0, "sigma_wall_norm": 0.0}
                continue
            try:
                # Q > 0 runs A -> B.
                S_a = self._wall_side_entropy(wall.element_a, -float(Q))
                if wall.heat_loss is not None:
                    # A reservoir at T_ext takes the heat (#970): Q / T_ext.
                    s_ext = float(Q) / float(wall.heat_loss.T_ext)
                    S_b = (s_ext, s_ext, s_ext)
                else:
                    S_b = self._wall_side_entropy(wall.element_b, float(Q))
            except (ValueError, RuntimeError) as exc:
                out[wid] = {"verdict": "not_checked", "reason": f"cannot be evaluated: {exc}"}
                continue
            scale = 0.5 * (abs(S_a[0]) + abs(S_b[0]))
            if scale <= 0.0:
                out[wid] = {"verdict": "pass", "sigma_wall": 0.0, "sigma_wall_norm": 0.0}
                continue
            sigma = S_a[0] + S_b[0]
            # The most favourable paths: the largest entropy on both sides.
            sigma_high = S_a[2] + S_b[2]
            out[wid] = {
                "verdict": "pass" if sigma_high / scale >= -SIGMA_TOL else "fail",
                "sigma_wall": sigma,
                "sigma_wall_norm": sigma / scale,
                "sigma_wall_norm_low": (S_a[1] + S_b[1]) / scale,
                "sigma_wall_norm_high": sigma_high / scale,
            }
        return out

    def ledger(self) -> dict[str, Any]:
        """Mass and energy over the network's control volume."""
        rows: list[dict[str, Any]] = []

        def add(node: str, via: str, m_in: float, Tt: float, Y: Any) -> None:
            H = m_in * float(cb.h_mass(Tt, _X(Y)))
            rows.append({"node": node, "via": via, "m_dot_in": m_in, "H_in": H})

        rev_jct = self.solver._reversed_junctions(self.x)
        for nid, node in self.net.nodes.items():
            if not node.is_flow_boundary:
                continue
            ups = self.net.get_upstream_elements(nid)
            downs = self.net.get_downstream_elements(nid)
            elements = {e.id: e for e in [*ups, *downs]}
            if isinstance(node, MassFlowBoundary):
                # Its own stream alone crosses here (#1263): a supply at the
                # given Tt and Y, a withdrawal at the node's state (booked at
                # the given one, a valid root was refused at 0.22 relative).
                # Never by its elements' streams: at the state the node
                # delivers, a wrong mix closes the balance too. Its flow is
                # the net one its elements carry: at a root its own to the
                # solve's tolerance, which is the mass row's to judge.
                m_own = 0.0
                for e in elements.values():
                    ind = self.solver._unknown_indices.get(e.id, [])
                    if e.id in rev_jct:
                        ports, flows, _ = rev_jct[e.id]
                        m_own -= flows[ports.index(nid)]
                    elif ind:
                        m = float(e.flow_at_node(nid, self.x, ind))
                        m_own += m if nid in e.all_source_nodes() else -m
                via = next(iter(elements)) if len(elements) == 1 else nid
                if m_own < 0.0:
                    st = self._state(nid)
                    add(nid, via, m_own, float(st.Tt), st.Y)
                else:
                    Y_own = node.Y if node.Y is not None else self.solver._default_Y
                    add(nid, via, m_own, float(node.Tt), Y_own)
                continue
            # A PressureBoundary is a reservoir, between elements too: each
            # element's stream crosses at it (taken for an injection of
            # 0 kg/s there, it refused every such root).
            for element in elements.values():
                ind = self.solver._unknown_indices.get(element.id, [])
                if not ind:
                    continue
                if element.id in rev_jct:
                    # A junction with a reversed port (a legacy tee at a
                    # boundary, #1231): a port flow into it enters at the
                    # boundary's state; one out of it leaves carrying the
                    # streams the solver delivers there (_junction_streams).
                    ports, flows, dflows = rev_jct[element.id]
                    m_out = flows[ports.index(nid)]
                    if m_out <= 0.0:
                        st = self._state(nid)
                        add(nid, element.id, -m_out, float(st.Tt), st.Y)
                        continue
                    H = 0.0
                    for src, m_s, _ in self.solver._junction_streams(nid, ports, flows, dflows):
                        st = self._state(src)
                        H += m_s * float(cb.h_mass(float(st.Tt), _X(st.Y)))
                    rows.append({"node": nid, "via": element.id, "m_dot_in": -m_out, "H_in": -H})
                    continue
                # signed source -> sink, as the element itself reports it here
                m = float(element.flow_at_node(nid, self.x, ind))
                at_source = nid in element.all_source_nodes()
                if at_source == (m >= 0.0):
                    st = self._state(nid)
                    add(nid, element.id, abs(m), float(st.Tt), st.Y)
                    continue
                # leaving, at the mixed specific enthalpy of what feeds it
                far = element.all_sink_nodes() if at_source else element.all_source_nodes()
                m_far = H_far = 0.0
                for src in far:
                    if src == nid:
                        continue
                    m_src = abs(float(element.flow_at_node(src, self.x, ind)))
                    st = self._state(src)
                    m_far += m_src
                    H_far += m_src * float(cb.h_mass(float(st.Tt), _X(st.Y)))
                H = abs(m) * H_far / m_far if m_far > 0.0 else 0.0
                if getattr(element, "outlet_stagnation", None) is not None and m_far > 0.0:
                    # Leaving through a compressor or turbine (#893): at its
                    # outlet Tt, not at the enthalpy of what feeds it.
                    st = self._state(far[0])
                    Tt_out = float(element.outlet_stagnation(st)[0])
                    H = abs(m) * float(cb.h_mass(Tt_out, _X(st.Y)))
                rows.append({"node": nid, "via": element.id, "m_dot_in": -abs(m), "H_in": -H})

        q_given = 0.0
        # Each heat and work term by its size, for the closure's scale: in a
        # closed loop a cooler and a compressor cancel and no stream crosses
        # the boundary, and a 1 W scale refused a loop moving 120 W whose
        # energy closed to 1.7e-6 W (#1511).
        q_abs = 0.0
        for nid, node in self.net.nodes.items():
            for eb in getattr(node, "energy_boundaries", None) or []:
                if eb.is_target and eb.id in self.ctx.target_Q:
                    q = float(self.ctx.target_Q[eb.id])
                else:
                    q = float(eb.Q)
                q_given += q
                q_abs += abs(q)
            q_frac = float(self.sol.get(f"{nid}.Q_fraction", 0.0))
            q_given += q_frac
            q_abs += abs(q_frac)
        # Shaft work into the flow (#893): m dh of every compressor (> 0) and
        # turbine (< 0), an energy input like a given heat, with no entropy.
        w_shaft = 0.0
        for eid, element in self.net.elements.items():
            if getattr(element, "outlet_stagnation", None) is None:
                continue
            m = self._flow(eid)
            dh = self.sol.get(f"{eid}.dh")
            if m is not None and dh is not None and math.isfinite(float(dh)):
                w = abs(float(m)) * float(dh)
                w_shaft += w
                q_abs += abs(w)
        q_out = sum(float(v) for k, v in self.sol.items() if k.endswith(".Q_wall_out"))
        q_withheld = sum(float(v) for k, v in self.sol.items() if k.endswith(".Q_withheld"))
        # Heat a wall's HeatLoss side takes out of the network (#970).
        q_loss = sum(float(self.sol.get(f"{wid}.Q_loss", 0.0)) for wid in self.net.walls)

        m_in = sum(r["m_dot_in"] for r in rows if r["m_dot_in"] > 0.0)
        m_out = -sum(r["m_dot_in"] for r in rows if r["m_dot_in"] < 0.0)
        H_in = sum(r["H_in"] for r in rows if r["m_dot_in"] > 0.0)
        H_out = -sum(r["H_in"] for r in rows if r["m_dot_in"] < 0.0)
        energy = H_in + q_given + w_shaft - H_out - q_out - q_withheld - q_loss
        q_abs += abs(q_out) + abs(q_withheld) + abs(q_loss)
        h_scale = max(abs(H_in), abs(H_out), sum(abs(r["H_in"]) for r in rows), q_abs, 1.0)
        return {
            "streams": rows,
            "m_dot_in": m_in,
            "m_dot_out": m_out,
            "mass_closure": m_in - m_out,
            "mass_closure_rel": (m_in - m_out) / max(m_in, m_out, cb.MIXER_HEAT_MDOT_FLOOR),
            "H_in": H_in,
            "H_out": H_out,
            "Q_given": q_given,
            "W_shaft": w_shaft,
            "Q_wall_out": q_out,
            "Q_withheld": q_withheld,
            "Q_loss": q_loss,
            "energy_closure": energy,
            "energy_closure_rel": energy / h_scale,
        }
