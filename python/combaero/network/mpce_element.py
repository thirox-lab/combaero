"""
MPCE-v2: Mynard Unified0D residual structure on top of MPCE-v1's topology.

Subclasses :class:`MultiPortChamberBase` so all the topology resolution
(port-MCN flagging, port area inheritance, sign convention validation) is
inherited unchanged. Only the residuals method differs: instead of the
impulse-CV formula with the empirical cross-coupling correction
(``2*sin(theta)*cos((3/4)theta)*rho*u_0*u_i``), we use Mynard's
pseudosupplier-based smooth K relation.

Residual structure:

    For each port i:
        R_i = Pt_port_i - Pt_jct + K_i * q_dyn_pseudo = 0
    Plus the sum-mass conservation residual:
        R_mass = sum(port_mdots) = 0

where:
  Pt_jct          = junction chamber STAGNATION pressure (the lone unknown,
                    re-purposed from MPCE-v1's static P_jct slot)
  Pt_port_i       = port-MCN stagnation pressure (from the MCN's converged
                    state propagation)
  K_i             = Mynard per-port loss coefficient. For supplier ports
                    (flow into junction) K_i = 0 (total-pressure continuity
                    per Mynard Eq 14). For collector ports K_i comes from
                    the pseudosupplier-reorientation C value.
  q_dyn_pseudo    = 0.5 * rho_ref * U_pseudo^2 -- reference dynamic head at
                    the pseudosupplier velocity computed by Mynard.

This is a *prototype*. The Jacobian is left as an empty dict so the solver
falls back to numerical differencing. Once the residual structure is
validated empirically (does it converge under all three BC topologies?
Does it match Mynard's reference K at simple cases? Does theta=120 no
longer fail?), we move to either analytical Jacobian or a C++ port.
"""

from __future__ import annotations

import math
from typing import Literal

import numpy as np

import combaero as cb
from combaero import _core, _solver_tools
from combaero.network._mynard2010 import junction_loss_coefficient
from combaero.network.components import (
    MultiPortChamberBase,
    NetworkMixtureState,
)

FlowDirection = Literal["merge", "branch"]


#: Soft-barrier weight, in Pa/(kg/s)^2.
#:
#: It carries units, so it holds the barrier's fixed point
#: (``slack* = sqrt(dP / alpha)``) at a sensible fraction of the flow for one
#: network size only. A solver-derived ``P_ref / (0.005 m_ref)^2`` replaced it
#: for a while (#272, MPCE_CPP_PORT_DESIGN.md 7e) and was deleted once the
#: closure-consistent junction seed started every port in its declared basin:
#: over 100 random junctions at sizes 1e-6 to 1e4 and the whole junction
#: scorecard the two weights no longer changed a single outcome. If a network
#: far from 0.1 kg/s ever parks a port in the barrier, this constant is the
#: first suspect.
DEFAULT_SOFT_PENALTY_ALPHA: float = 1.0e11


def _port_gamma(state, rho: float | None = None) -> float:
    """Ratio of specific heats at a port, or 0.0 when the state cannot give one.

    Evaluated on the Python side because this is where the mixture is known --
    the same rule the MPCE kernel applies to rho and drho_dp. Minimal state
    stand-ins used in unit tests carry Pt, P and density but no temperature or
    composition; 0.0 tells the kernel to use the incompressible reference head,
    so those callers keep exactly the behaviour they had.
    """
    T = getattr(state, "Tt", None)
    X = getattr(state, "X", None)
    if T is None or X is None:
        return 0.0
    try:
        if rho is not None and rho > 0.0 and float(state.P) > 0.0:
            # At the port's STATIC T, P / (R rho), not the chamber's
            # stagnation state.Tt (#576).
            T = float(state.P) / (float(cb.specific_gas_constant(X)) * rho)
        return float(_core.isentropic_expansion_coefficient(float(T), X))
    except Exception:
        return 0.0


def _add_density_columns(
    jac: dict[int, dict[str, float]],
    port_densities: list[tuple[float, dict[str, float]]],
    port_nodes: list[str],
    J_full: list[list[float]],
    J_explicit: list[list[float]],
    drho_dp: list[float],
) -> None:
    """Add every non-P column the port density carries.

    Columns 0..N-1 of both kernel Jacobians are the port static pressures;
    their difference is d(row)/d(rho_i) * drho_dp[i]. Each port's density
    then brings its own sensitivities (``port_densities``, from the port
    chamber's closure, #576): the relayed port T and Y[k] (#517), and the
    flows that set the chamber's static state. The port's own P column is
    already in the kernel's output and is skipped here.
    """
    for i, (_rho_i, d_rho_i) in enumerate(port_densities):
        if not drho_dp[i] > 0.0:
            continue
        p_name = f"{port_nodes[i]}.P"
        for row, entries in jac.items():
            d_rho = (float(J_full[row][i]) - float(J_explicit[row][i])) / drho_dp[i]
            if d_rho == 0.0:
                continue
            for name, v in d_rho_i.items():
                if name != p_name and v != 0.0:
                    entries[name] = entries.get(name, 0.0) + d_rho * v


class MultiPortChamberElement(MultiPortChamberBase):
    """Mynard Unified0D residual on MPCE-v1's topology framework.

    The residual and its Jacobian come from
    ``_core.mpce_residuals_and_jacobian``, which seeds the whole element
    over ``(P_i, Pt_i, outer_mdot_i, Pt_jct)`` and returns exact partials for
    every one. What stays here is the GUARDS -- the degenerate-state
    fallbacks and the wrong-direction soft barrier -- which are solver policy
    rather than junction physics (issue #271, step 4.4).

    ``jacobian_method`` is RETIRED and selects nothing. It chose between a
    sympy derivation for the canonical 3-port separating T and an N+1-call
    finite-difference fallback for every other topology; both are gone. The
    sympy derivation survives in ``python/tests/_mpce_jacobian.py`` as an offline
    cross-check (``test_mpce_jacobian.py``), not as a runtime path. The
    attribute is kept so existing callers that set it do not break, and is
    documented here rather than removed silently -- a knob that quietly does
    nothing is worse than one that says so.

    ``flow_direction`` constrains which physical flow regime this element
    represents:
      - ``"merge"``: 2 suppliers + 1 collector (joining flow). The
        residual asserts at solve time and raises if the observed mdot
        signs imply separating flow instead.
      - ``"branch"``: 1 supplier + 2 collectors (separating flow). Errors
        on observed joining flow.

    The owned unknown is the junction TOTAL pressure, ``{id}.Pt_jct``
    (``{id}.P_jct`` before #773; the old ``initial_guess`` key was removed
    in 0.8.0).
    """

    JUNCTION_UNKNOWN = "Pt_jct"

    def row_scale_kinds(self) -> list[str]:
        """RESIDUAL-ROW-SCALING: the base pattern -- N impulse rows (Pa),
        then the sum-mass row (kg/s). Confirmed against the Jacobian at
        converged solves (row-kind classifier)."""
        return super().row_scale_kinds()

    jacobian_method: str = "sympy"

    # Soft-barrier penalty scale used when ``strict=False`` and the observed
    # flow direction disagrees with the declared one. Wraps the
    # one-sided quadratic ``alpha * max(0, -expected_sign * mdot)^2``.
    #
    # Sized by where the barrier's FIXED POINT lands, not by the size of the
    # penalty. The penalty is added into the same residual row as the
    # continuity relation, ``R_i = (Pt_i - Pt_jct) + alpha*slack^2``, so the
    # solver can zero that row by carrying a pressure error equal and
    # opposite to the penalty rather than by driving the slack to zero. The
    # barrier therefore has a fixed point at
    #
    #     slack* = sqrt(dP / alpha)
    #
    # where dP is the pressure error the surrounding network can absorb, and
    # a solve that reaches it parks there instead of returning to the
    # declared regime. Confirmed on a traced case to six digits: dP = 17088.3
    # Pa gave slack* = 0.041338 kg/s against a measured 0.041338.
    #
    # The old value of 1e7 came from sizing the penalty to reach the Pt scale
    # (1e5 Pa) at a representative wrong-sign mdot of 0.1 kg/s -- which is the
    # worst possible choice, because it places the fixed point AT that
    # representative mdot. On the traced case slack* was 45% of the common
    # mass flow. At 1e11 it is 0.45%, small enough that the sign flip that
    # restores the declared regime happens instead.
    #
    # Carries Pa/(kg/s)^2; see ``DEFAULT_SOFT_PENALTY_ALPHA``.
    soft_penalty_alpha: float = DEFAULT_SOFT_PENALTY_ALPHA

    #: TUNED CONSTANT -- combaero's joining-side etransfer correction, an
    #: extension to Mynard 2015 (not in the paper). Vanishes at psi = 1 by
    #: construction.
    #:
    #: Source of the value: ``validation/junction/calibrate_etransfer.py``,
    #: anchored on Bassett K11_corr/K12_corr + Idelchik tables over
    #: psi in [1.25, 3.33], theta in {30, 45, 90}, q in [0.1, 0.9].
    #:
    #: Provenance caveats (issue #271):
    #:   - 0.2 was fitted with the Bassett K11 anchor MIRRORED (lateral
    #:     fraction passed where Table 1 wants the straight one) and on
    #:     pre-#212 plumbing. The corrected-axis optimum is 0.28-0.31 and the
    #:     fit is shallow (#283). The value here has NOT been moved yet.
    #:   - The "145-point independent validation" once cited here is not in
    #:     the script that produced the value (scripts/
    #:     calibrate_mpce_v2_etransfer.py from #197: mirrored axis, no
    #:     validation code, stale import path, absolute DATA_DIR -- retired
    #:     and superseded by validation/junction/calibrate_etransfer.py). If
    #:     it was measured, it was outside the script and is not
    #:     reproducible; the in-network scorecard (#282) is the first
    #:     validation this constant has had that can be re-run.
    #:   - It is measured together with Mynard's eta (both live in
    #:     ``etransfer``; see ``eta_scale``), never one half of the pair.
    #:
    #: PROVEN 2026-09-05 (#271 step 1.3, imposed_q, eta on, alpha swept):
    #:   alpha        0.0     0.1     0.15    0.20    0.25    0.30
    #:   Idelchik all 0.512   0.404   0.380   0.377   0.385   0.411   (MAE)
    #:   Idelchik K11 bias    -0.309  ...    -0.025  +0.046  +0.116
    #: In-network optimum is 0.2, shallow over [0.15, 0.25]; sources pull
    #: slightly apart (Bassett K11 prefers ~0.25, Bassett K12 and Idelchik
    #: K11 ~0.15). The corrected-axis ANCHOR refit (#283) said 0.28-0.31 and
    #: is worse here (Idelchik +0.034): the anchors are Bassett's analytical
    #: curves, this table is measured/tabulated data, and measured wins.
    #: No alpha fixes Idelchik K12 (bias -0.27 at the MAE minimum) -- that
    #: is the closure's K12@90 shape limit, not a tuning question.
    #: No effect on any dividing cell or any psi = 1 cell, verified.
    #: Switch: pass 0.0.
    #: Multiplier on Mynard's CFD-fitted energy-transfer factor (Eq 35-36).
    #: **Default 0.0 since 2026-09-05**, which was 1.0 (Mynard's value).
    #:
    #: Restoring the dividing-streamline recovery that Hager and Bassett derive
    #: (``_mynard2010.DIVIDING_STREAMLINE_RECOVERY``) made the transfer factor's
    #: work on the continuing collector a duplicate of it, and the two together
    #: are worse than either alone. Measured at pinned operating points on the
    #: digitised data, RMSE by coefficient:
    #:
    #:     configuration              K_straight   K_lateral   admissible
    #:     no term, eta=1 (was)           0.3481      0.0808      NO
    #:     term,    eta=1                 0.6544      0.0808      NO
    #:     term,    eta=0 (now)           0.2247      0.1006      yes
    #:     no term, eta=0                 0.4264      0.1006      yes
    #:
    #: "Admissible" is whether the closure's flow-weighted mean K stays
    #: non-negative, i.e. whether the junction can be a net source of flow work.
    #: Only the eta=0 rows are. The transfer factor buys a 20% better lateral
    #: coefficient and pays for it by creating energy below a lateral fraction
    #: of about 0.25, so it does not earn its place at the default.
    #:
    #: It is kept as a knob, not deleted: it is Mynard's own Eq 36 fitted to his
    #: Fig 4 CFD. Mynard's published model is ``_mynard2010.junction_loss_coefficient``
    #: with ``eta_scale=1.0`` AND ``dividing_streamline_recovery=0.0`` (the
    #: recovery is ours); validation/junction/mynard_fidelity.py holds that
    #: configuration to his figures. Mynard's `(1 - lambda_j)` factor makes it inert in
    #: joining flow, so this default affects diverging junctions only.
    DEFAULT_ETA_SCALE: float = 0.0

    DEFAULT_JOINING_ETRANSFER_ALPHA: float = 0.2

    def __init__(
        self,
        id: str,
        inlet_nodes: list[str],
        outlet_nodes: list[str],
        inlet_angles_deg: list[float] | None = None,
        outlet_angles_deg: list[float] | None = None,
        port_areas: list[float] | None = None,
        flow_direction: FlowDirection = "branch",
        strict: bool = True,
        joining_etransfer_alpha: float | None = None,
        eta_scale: float = DEFAULT_ETA_SCALE,
    ):
        super().__init__(
            id=id,
            inlet_nodes=inlet_nodes,
            outlet_nodes=outlet_nodes,
            inlet_angles_deg=inlet_angles_deg,
            outlet_angles_deg=outlet_angles_deg,
            port_areas=port_areas,
        )
        if flow_direction not in ("merge", "branch"):
            raise ValueError(
                f"MultiPortChamberElement '{id}': flow_direction must be 'merge' or "
                f"'branch', got {flow_direction!r}."
            )
        self.flow_direction: FlowDirection = flow_direction
        # strict=True: raise on direction mismatch (default, safe).
        # strict=False: return a soft-barrier residual that pulls Newton
        # back toward the correct sign. Use for hard cases where the
        # solver starts in the wrong basin but a physical root exists.
        self.strict: bool = strict
        # joining_etransfer_alpha: pass None to use the calibrated default
        # (DEFAULT_JOINING_ETRANSFER_ALPHA = 0.2). Pass 0.0 to disable the
        # correction entirely (faithful-port Mynard). Pass a custom value
        # if you've re-calibrated against a different anchor set.
        self.joining_etransfer_alpha: float = (
            self.DEFAULT_JOINING_ETRANSFER_ALPHA
            if joining_etransfer_alpha is None
            else float(joining_etransfer_alpha)
        )
        # Measurement switch on Mynard's eta (MYNARD_ETA_A0/A1); 1.0 = faithful
        # port. Exposed so the term can be scored on and off (#271 step 1.3).
        self.eta_scale: float = float(eta_scale)
        # Mynard's K conversion (Eq 18) is defined for three branches only
        # (the reference code computes K for n <= 3). A larger junction used
        # to return finite residuals with an entirely zero loss-term Jacobian
        # -- silently (issue #271). Refuse at construction; the native C-form
        # residual is the route to N > 3 (design doc sec 8 step 3b).
        if self.N > 3:
            raise ValueError(
                f"MultiPortChamberElement '{id}': {self.N} ports, but the Mynard K closure is "
                f"defined for 3-branch junctions only. Split the junction, or use "
                f"MultiPortChamberBase."
            )

    def _common_port_index(self) -> int:
        # Port order is inlet_nodes + outlet_nodes: the single inlet of a
        # branch tee is port 0; the single outlet of a merge tee is the
        # last port.
        return 0 if self.flow_direction == "branch" else self.N - 1

    def _junction_pressures(
        self, diag: dict[str, float], states: list[NetworkMixtureState], Pt_jct: float
    ) -> None:
        """Report ``Pt_jct`` (the owned unknown, a TOTAL pressure) and the
        junction STATIC pressure ``P_jct`` (#773).

        The closure carries no loss on the common port (K = 0 there), so the
        junction total is the common port's total, and its reference head is
        the common port's dynamic head ``q_c = Pt_c - P_c`` -- the head K is
        referred to. The static is ``P_jct = Pt_jct - q_c``, which at a
        converged solution is the common port's static pressure. Reporting
        only; the residual is unchanged.
        """
        c = self._common_port_index()
        q_c = float(states[c].Pt) - float(states[c].P)
        diag["Pt_jct"] = float(Pt_jct)
        diag["P_jct"] = float(Pt_jct) - q_c

    def verify_solution_consistent(
        self,
        sol: dict[str, float],
        eps: float = 1e-6,
        energy_rel_tol: float = 1e-9,
    ) -> bool:
        """Post-solve check: declared flow directions, and an energy balance.

        **Direction.** For each port-connecting element, the canonical-direction
        unknown ``{elem_id}.m_dot`` should be > 0 at convergence (the sign
        mapping ``port_mdots[i] = port_signs[i] * outer_mdot[i]`` guarantees
        that outer_mdot > 0 implies the correct in/out direction at the port).
        Returns False when soft mode landed at a wrong-basin fixed point with
        at least one outer mdot at or below ``eps``.

        **Energy.** A passive junction cannot create flow work, so the
        mass-weighted total pressure must not increase across it:

            dissipation = sum_in |m_i| Pt_i - sum_out |m_i| Pt_i >= 0

        v1 has an energy check (`MultiPortChamberBase`); v2 had none, which
        is the gap this closes (issue #271, defect 10). The v1 form bounds each
        collector's Pt by the single supplier's, which is deliberately weak and
        single-supplier only. The mass-weighted balance is both stricter and
        more permissive in the right places: it **allows** one branch to gain
        total pressure at another's expense -- real physics, and the reason
        Bassett's K5 and Hager's xi_t go negative in dividing flow -- while
        forbidding a net gain, and it applies to joining flow too.

        Equivalently, in coefficient terms the condition is that the
        mass-weighted mean K is non-negative. Audited before being imposed:
        Bassett's analytical pair satisfies it everywhere and tends to exactly
        zero as the lateral flow vanishes, which is what a junction that
        diverts nothing must dissipate. The MODEL violates it at low lateral
        fraction (down to -0.06 near q = 0.1), which is the K_straight defect
        of #272 showing up as a hard physical violation rather than an accuracy
        gap. The mechanism is Mynard's energy-transfer factor (Eq 35-36): it is
        written as an exchange between collectors, but nothing constrains the
        credit to equal the debit, and measured on the closure it lowers the
        flow-weighted sum by up to 0.27.

        ``energy_rel_tol`` is relative to ``sum |m_i| * max |Pt_i|``. A
        converged solve leaves a residual of order 1e-10 Pa against dynamic
        heads of order 10 Pa, so the numerical floor on this quantity is
        ~1e-12 relative; 1e-9 sits three decades above it and still catches
        every measured violation, the smallest of which is ~1e-3 in
        weighted-mean-K units.

        SCOPE. This is the model's own dissipation identity, not a general
        entropy statement: it says the flow-weighted sum of the closure's loss
        terms may not be net negative. It is NOT replaced by the solver's
        second-law check (sigma, #598), and must not be: where the port total
        temperatures differ, sigma also carries the thermal mixing term, which
        is positive and can mask a gain in mechanical energy that no passive
        junction can make. A tee merging 900 K and 1200 K streams with a 0.1%
        volumetric energy gain passes sigma at +0.063 (stress tee3 seed 116).
        Where the ports are isothermal the two agree: on the 2026-10-20 audit
        every verdict of this check matched sigma's (23,601 on the suite, 86
        correctly directed stress roots). The two are complementary: sigma is
        the general necessary condition, and this is the junction's stronger
        one.

        Missing keys mean True: incomplete solution dicts are not policed, the
        same convention v1 uses.
        """
        for elem_id in self._port_element_ids:
            if not elem_id:
                continue
            key = f"{elem_id}.m_dot"
            if key not in sol:
                continue  # connecting element has no m_dot unknown
            if sol[key] < eps:
                return False

        flows: list[float] = []
        pts: list[float] = []
        for i in range(self.N):
            elem_id = self._port_element_ids[i]
            m_key = f"{elem_id}.m_dot"
            pt_key = f"{self.port_nodes[i]}.Pt"
            if not elem_id or m_key not in sol or pt_key not in sol:
                return True
            # Junction convention: positive = flow OUT of the junction.
            flows.append(float(self._port_signs[i]) * float(sol[m_key]))
            pts.append(float(sol[pt_key]))

        net_outflow_of_energy = sum(f * pt for f, pt in zip(flows, pts, strict=True))
        scale = sum(abs(f) for f in flows) * max(abs(pt) for pt in pts)
        return net_outflow_of_energy <= energy_rel_tol * scale

    def diagnostics(  # type: ignore[override]
        self,
        states: list[NetworkMixtureState],
        Pt_jct: float,
        port_mdots: list[float] | None = None,
    ) -> dict[str, float]:
        """Emit MPCE-v2 diagnostics: parent fields + Mynard K + named aliases.

        Beyond the parent class output (``n_ports``, per-port
        ``P/T/area/sign``) and the junction pressures (``Pt_jct`` total,
        ``P_jct`` static; see ``_junction_pressures``), this re-evaluates Mynard at the converged
        operating point to expose the K coefficient used in the residual,
        plus the topology-aware aliases that the GUI displays:

          - separating (flow_direction='branch'): ``K_straight``,
            ``K_branch``, ``mass_flow_ratio = m_dot_branch / m_dot_com``
          - joining (flow_direction='merge'): ``K11``, ``K12``,
            ``mass_flow_ratio = m_dot_branch / m_dot_com`` (same convention
            as Bassett's joining-T q)

        Re-evaluation rather than caching keeps diagnostics consistent with
        a converged state and avoids the residual call having to stash
        per-element state.
        """
        diag = super().diagnostics(states, Pt_jct, port_mdots)
        self._junction_pressures(diag, states, Pt_jct)
        if port_mdots is None or len(port_mdots) != self.N:
            return diag

        # Every K key is present whatever the converged flow pattern, NaN
        # where Mynard is not evaluated (a degenerate split, the common
        # port's own K): a result's keys never follow its operating point.
        for i in range(self.N):
            diag[f"port_{i}_K"] = math.nan
        if self.N == 3:
            if self.flow_direction == "branch":
                diag["K_straight"] = diag["K_branch"] = math.nan
                m_com = abs(float(port_mdots[0]))
                m_branch = abs(float(port_mdots[2]))
            else:  # "merge"
                diag["K11"] = diag["K12"] = math.nan
                m_com = abs(float(port_mdots[2]))
                m_branch = abs(float(port_mdots[1]))
            diag["mass_flow_ratio"] = m_branch / m_com if m_com > 1e-12 else math.nan
            diag["m_dot_com"] = m_com
            diag["m_dot_branch"] = m_branch
            diag["m_dot_straight"] = max(m_com - m_branch, 0.0)

        # Per-port mdot in junction convention is already in `port_mdots`.
        # Convert to Mynard's U (positive = supplier into junction).
        rho_port = np.array([r for r, _ in self.port_densities(states)])
        A = np.array([float(a or 0.0) for a in self.port_areas])
        if (A <= 0.0).any():
            return diag  # underspecified geometry; skip K emission
        U_mynard = -np.array(port_mdots) / (rho_port * A)

        # Reproduce the residual's angle-handling: axial-back at pi for the
        # lone opposite-sign port.
        theta_rad = np.array([math.radians(float(t)) for t in self.port_angles_deg])
        sup_count = int(np.sum(U_mynard > 1e-9))
        col_count = int(np.sum(U_mynard < -1e-9))
        if sup_count == 1 and col_count == self.N - 1:
            theta_rad[int(np.argmax(U_mynard))] = math.pi
        elif col_count == 1 and sup_count == self.N - 1:
            theta_rad[int(np.argmin(U_mynard))] = math.pi
        else:
            return diag  # degenerate / multi-supplier-multi-collector

        try:
            mynard = junction_loss_coefficient(
                U_mynard,
                A,
                theta_rad,
                joining_etransfer_alpha=self.joining_etransfer_alpha,
                eta_scale=self.eta_scale,
            )
        except (IndexError, ValueError) as exc:
            # The two exceptions the closure can raise on a degenerate flow
            # split. Post-solve, so report rather than raise -- but never
            # silently: an absent K field must be attributable.
            diag["closure_error"] = type(exc).__name__
            return diag

        if mynard.K is None:
            return diag

        # Mynard K is per non-common port (collectors for separating, suppliers
        # for joining). non_common_idxs preserves Si/Ci order, which for the
        # 3-port canonical setup matches (straight, branch) for separating and
        # (straight, branch) for joining (the lone-opposite port is common).
        sup_mask = U_mynard > 1e-9
        col_mask = U_mynard < -1e-9
        non_common_idxs = np.where(col_mask)[0] if sup_count == 1 else np.where(sup_mask)[0]
        if len(non_common_idxs) != len(mynard.K):
            return diag

        K_per_port = np.zeros(self.N)
        for j, port_idx in enumerate(non_common_idxs):
            K_per_port[port_idx] = float(mynard.K[j])
            diag[f"port_{port_idx}_K"] = float(mynard.K[j])

        # Topology-aware aliases. port ordering:
        #   "branch" (separating): port 0 = com (inlet), 1 = straight, 2 = branch
        #   "merge"  (joining):    port 0 = straight, 1 = branch, 2 = com (outlet)
        if self.N == 3:
            if self.flow_direction == "branch":
                diag["K_straight"] = float(K_per_port[1])
                diag["K_branch"] = float(K_per_port[2])
            else:  # "merge"
                # K11 (straight->common), K12 (branch->common)
                diag["K11"] = float(K_per_port[0])
                diag["K12"] = float(K_per_port[1])
        return diag

    def _soft_barrier_residual(
        self,
        states: list[NetworkMixtureState],
        Pt_jct: float,
        port_mdots: list[float],
    ) -> tuple[list[float], dict[int, dict[str, float]]]:
        """Continuity + sign-coercing penalty when in the wrong basin.

        Returns ``R_i = (Pt_i - Pt_jct) + alpha * max(0, -e_i * mdot_i)^2``
        where ``e_i = self._port_signs[i]`` is the canonical sign for that
        port given the declared ``flow_direction``. The penalty is C^1
        smooth, zero in the correct-direction half-space, and has gradient
        ``2 * alpha * (-e_i) * max(0, -e_i * mdot_i)`` in the wrong half.
        Newton's step on this residual is pulled toward ``mdot_i = 0``,
        from which a sign flip restores the strict-physics residual on the
        next iteration.
        """
        N = self.N
        alpha = float(self.soft_penalty_alpha)
        residuals: list[float] = []
        jac: dict[int, dict[str, float]] = {}
        for i in range(N):
            e_i = float(self._port_signs[i])
            mdot_i = float(port_mdots[i])
            slack = max(0.0, -e_i * mdot_i)  # positive when wrong-direction
            pen = alpha * slack * slack
            Pt_i = float(states[i].Pt)
            residuals.append(Pt_i - Pt_jct + pen)

            row: dict[str, float] = {
                f"{self.port_nodes[i]}.Pt": 1.0,
                self.junction_unknown: -1.0,
            }
            if slack > 0.0:
                # d(pen)/d(mdot_i) = 2 * alpha * slack * (-e_i)
                # Chain through outer-mdot sign: d(mdot_i)/d(outer_i) = sign_i = e_i.
                # So d(pen)/d(outer_i) = 2 * alpha * slack * (-e_i) * e_i = -2*alpha*slack.
                mdot_var = f"{self._port_element_ids[i]}.m_dot"
                row[mdot_var] = row.get(mdot_var, 0.0) - 2.0 * alpha * slack
            jac[i] = row

        residuals.append(sum(port_mdots))
        mass_row: dict[str, float] = {}
        for i in range(N):
            mass_var = f"{self._port_element_ids[i]}.m_dot"
            mass_row[mass_var] = mass_row.get(mass_var, 0.0) + self._port_signs[i]
        jac[N] = mass_row
        return residuals, jac

    def closure_split_seed(
        self,
        common_i: int,
        dpt: list[float | None],
        rho: float,
        m_common: float | None = None,
        prefer: float | None = None,
    ) -> tuple[dict[int, float], float] | None:
        """Initial port flows from this junction's OWN closure (#272).

        ``dpt[i]`` is the guessed ``Pt_i - Pt_common``. The residual says each
        non-common port's total-pressure difference to the common port is
        ``K_i(split) * q_com`` (a drop on a dividing junction's collectors, a
        rise on a joining one's suppliers), so the ratio of the two fixes the
        split independently of the level, and either one then gives the
        common head ``q_com`` and with it the common flow. Returns
        ``({port: share of the common flow}, m_common)``, or None where it
        does not apply (not three ports, a pressure missing, no consistent
        split) and the solver's generic share is used instead.

        A three-pressure network can have TWO consistent splits -- Bassett's
        own K5 changes sign at a straight fraction of 1/2, which makes the
        ratio non-monotone, e.g. q = 0.48 and q = 0.026 for his Fig 7b target
        at 0.48. The seed takes the one carrying the most flow; the solve
        remains free to go to the other.
        """
        if self.N != 3 or len(dpt) != 3 or not rho > 0.0:
            return None
        a, b = (i for i in range(3) if i != common_i)
        if dpt[a] is None or dpt[b] is None:
            return None
        dividing = self._port_signs[common_i] < 0  # the common port supplies
        # The residual's sign: collectors sit BELOW a supplying common port.
        d_a = -dpt[a] if dividing else dpt[a]
        d_b = -dpt[b] if dividing else dpt[b]
        if d_a == 0.0 and d_b == 0.0:
            return None
        areas = np.asarray([float(x) for x in self.port_areas])
        theta = np.asarray([math.radians(float(t)) for t in self.port_angles_deg])
        theta[common_i] = math.pi  # axial-back, as the kernel re-points it
        signs = np.asarray([float(s) for s in self._port_signs])

        def K_ab(s: float) -> tuple[float, float] | None:
            m = np.zeros(3)
            m[common_i], m[a], m[b] = 1.0, s, 1.0 - s
            U = -signs * m / areas  # Mynard: positive into the junction
            res = junction_loss_coefficient(
                U, areas, theta, self.joining_etransfer_alpha, self.eta_scale
            )
            K = None if res.K is None else np.atleast_1d(res.K)
            if K is None or len(K) != 2:
                return None
            return float(K[0]), float(K[1])  # the two non-common ports, in order

        q_known = None
        if m_common is not None and m_common > 0.0:
            # An imposed flow fixes the head; the common port's pressure is
            # then the unknown guess, and only the DIFFERENCE of the two other
            # ports' pressures is reliable: (K_a - K_b) q_com = d_a - d_b.
            q_known = m_common * m_common / (2.0 * rho * float(areas[common_i]) ** 2)

        def g(s: float) -> float:
            K = K_ab(s)
            if K is None:
                return math.nan
            if q_known is not None:
                return (K[0] - K[1]) * q_known - (d_a - d_b)
            return K[0] * d_b - K[1] * d_a

        # Uniform in the bulk, geometric toward both ends: a port that is
        # nearly idle (a share of 1e-4) is a real operating point too.
        ends = np.geomspace(1e-6, 1e-2, 9)
        grid = np.unique(np.concatenate([ends, np.linspace(1e-2, 1.0 - 1e-2, 50), 1.0 - ends]))
        vals = [g(s) for s in grid]
        best: tuple[float, float] | None = None  # (q_com, share of port a)
        for s0, s1, g0, g1 in zip(grid[:-1], grid[1:], vals[:-1], vals[1:], strict=True):
            if not (math.isfinite(g0) and math.isfinite(g1)) or g0 * g1 > 0.0:
                continue
            lo, hi, glo = s0, s1, g0
            for _ in range(50):  # bisection: g is smooth in s, no need for more
                mid = 0.5 * (lo + hi)
                gm = g(mid)
                if not math.isfinite(gm):
                    break
                if glo * gm <= 0.0:
                    hi = mid
                else:
                    lo, glo = mid, gm
            s = 0.5 * (lo + hi)
            K = K_ab(s)
            if K is None:
                continue
            if q_known is not None:
                # Several splits fit an imposed flow: the closure cannot choose
                # between them, so the one nearest the caller's own share.
                rank = -abs(s - prefer) if prefer is not None else 0.0
                if best is None or rank > best[0]:
                    best = (rank, s)
                continue
            k, d = (K[0], d_a) if abs(K[0]) >= abs(K[1]) else (K[1], d_b)
            q_com = d / k if k != 0.0 else -1.0
            if q_com > 0.0 and (best is None or q_com > best[0]):
                best = (q_com, s)
        if best is None:
            return None
        if q_known is not None:
            return {a: best[1], b: 1.0 - best[1]}, float(m_common)
        q_com, s = best
        m_common = float(areas[common_i]) * math.sqrt(2.0 * rho * q_com)
        return {a: s, b: 1.0 - s}, m_common

    def residuals(  # type: ignore[override]
        self,
        states: list[NetworkMixtureState],
        Pt_jct: float,
        port_mdots: list[float],
    ) -> tuple[list[float], dict[int, dict[str, float]]]:
        N = self.N
        A = np.array([float(a) for a in self.port_areas])

        # Convert: port_mdots are in junction convention (positive = out of
        # junction). For Mynard: positive U = supplier (into junction).
        # So Mynard's U = -port_mdots / (rho * A). rho is the port chamber's
        # STATIC density, the state its own closure solved (#576).
        port_dens = self.port_densities(states)
        rho_port = np.array([r for r, _ in port_dens])
        U_mynard = -np.array(port_mdots) / (rho_port * A)

        # Convert MPCE-v1 branch angles (angle from main axis) to Mynard
        # vessel-direction convention. The "axial back" port -- the single
        # port whose flow direction opposes the other N-1 ports (the lone
        # supplier in separating flow, or lone collector in joining flow) --
        # gets angle pi (pointing back along the main duct axis). All other
        # ports keep their MPCE-v1 angles. This is flow-direction-aware so
        # the same element handles separating and joining cleanly.
        theta_rad = np.array([math.radians(float(t)) for t in self.port_angles_deg])
        sup_count = int(np.sum(U_mynard > 1e-9))
        col_count = int(np.sum(U_mynard < -1e-9))
        if sup_count == 1 and col_count == N - 1:
            axial_idx = int(np.argmax(U_mynard))
            theta_rad[axial_idx] = math.pi
        elif col_count == 1 and sup_count == N - 1:
            axial_idx = int(np.argmin(U_mynard))
            theta_rad[axial_idx] = math.pi

        # Mynard requires at least one supplier (U > 0) AND at least one
        # collector (U < 0). When the imposed BCs imply a degenerate state
        # (all U near zero, or all same sign), fall back to a continuity-only
        # residual: Pt_i = Pt_jct, mass conservation.
        sup_mask = U_mynard > 1e-9
        col_mask = U_mynard < -1e-9
        if not sup_mask.any() and not col_mask.any():
            # Every port ~zero: a cold-start iterate. The soft barrier at zero
            # slack IS the continuity residual -- with its Jacobian. This used
            # to return jac = {}: N+1 zero rows, and every solve that reached
            # it stalled (26 of 26 on the scorecard, issue #271).
            return self._soft_barrier_residual(states, Pt_jct, port_mdots)
        # Every port flowing the same way is not handled here: it violates
        # mass conservation and is a wrong-direction state for at least one
        # port, which the check below routes to the strict raise or the soft
        # barrier -- both of which carry a Jacobian that pulls the offending
        # port back toward zero. Returning a lossless residual without one
        # was where those solves went to die.

        # Constrained topology: refuse if observed direction does not match
        # the declared one. Per-port check: port_mdots[i] should have the
        # canonical sign self._port_signs[i] (e.g., port_signs[i]=-1 for an
        # inlet -> port_mdots[i] < 0). The earlier count-based check
        # (1 supplier vs N-1) was insufficient because it accepted
        # configurations with the right count but wrong port distribution
        # (e.g., for "merge" port_mdots=[-, +, -] has 2 suppliers but at
        # the wrong ports). Per-port catches this exactly.
        # Correct direction at port i: an inlet (port_signs -1) supplies, U > 0;
        # an outlet collects, U < 0. Wrong when -port_signs[i] * U[i] is
        # negative beyond the SAME 1e-9 the supplier/collector masks use. A
        # tolerance on the mass flow instead (1e-9 kg/s) let an inlet carrying
        # 1e-9 kg/s outward -- U ~ 1e-6 m/s, a collector to the masks -- pass as
        # "not wrong" with no supplier left, and the kernel refused it (#481).
        wrong_ports = [
            i for i in range(N) if -float(self._port_signs[i]) * float(U_mynard[i]) < -1e-9
        ]
        if wrong_ports:
            if self.strict:
                expected = [
                    "into junction" if self._port_signs[i] < 0 else "out of junction"
                    for i in wrong_ports
                ]
                raise ValueError(
                    f"MultiPortChamberElement '{self.id}': declared "
                    f"flow_direction={self.flow_direction!r} but observed "
                    f"wrong flow direction at port(s) {wrong_ports} "
                    f"(expected {expected})."
                )
            # Soft-barrier fallback. Replace the physics residual with
            # continuity (Pt_i = Pt_jct) plus a one-sided quadratic penalty
            # on each port mdot whose sign is wrong, scaled by
            # ``soft_penalty_alpha``. Pulls Newton back toward the boundary
            # mdot=0 from which a sign flip can restore the declared regime.
            return self._soft_barrier_residual(states, Pt_jct, port_mdots)

        # A port excluded from both masks (|U| <= 1e-9, typically an exact
        # zero in an initial guess) must not be left for the closure to
        # classify on its own: Mynard puts Q = -0.0 with the suppliers, the two
        # classifications disagree, K comes back mis-shaped and was silently
        # zeroed -- a lossless junction 384 times per scorecard (issue #271).
        # Snap it to a tiny flow in its DECLARED direction and rebuild the
        # masks from the snapped values, so both sides agree by construction
        # and the FlowRatio -> 0 limit (K -> 1 for a dead outlet, step 1.4)
        # takes over.
        excluded = ~(sup_mask | col_mask)
        if excluded.any():
            U_mynard = U_mynard.copy()
            for i in np.where(excluded)[0]:
                # _port_signs: -1 = inlet (Mynard supplier, U > 0), +1 = outlet.
                U_mynard[i] = -float(self._port_signs[i]) * 1e-9
            sup_mask = U_mynard > 0.0
            col_mask = U_mynard < 0.0

        # ---- Whole-element (f, J) from C++ ---------------------------------
        #
        # Everything above is GUARD -- the degenerate-state fallbacks and the
        # wrong-direction soft barrier, which are solver policy rather than
        # junction physics and stay here where they are cheap to change
        # (#302, #303). From this point the state is a junction, and the
        # physics is one call.
        #
        # What this replaced: a Python closure evaluation, a sympy-lambdified
        # dKQ/dmdot block for the canonical separating tee, an N+1-call finite
        # -difference fallback for every other case, and a hand-derived dR/dP
        # column. The kernel seeds the whole element over
        # (P_i, Pt_i, outer_mdot_i, Pt_jct) and returns the Jacobian already
        # expressed in those unknowns, so nothing is left to assemble here.
        #
        # It is also MORE complete. The hand-derived column covered the common
        # port only, but K depends on every port's velocity and every velocity
        # on its own density; measured against central differences, the two
        # non-common dR/dP columns were absent and wrong by 4.4e-3 and 2.3e-3
        # (issue #271).
        #
        # The snapped velocities are handed over as mass flows, since the
        # kernel takes flows and derives its own U. d(rho)/dP is rho/P: the
        # mixture density is ideal to 1e-11 over the validation range, so this
        # is exact rather than an approximation.
        outer_mdot = [
            -float(U_mynard[i]) * float(rho_port[i]) * float(A[i]) * float(self._port_signs[i])
            for i in range(N)
        ]
        p_static = [float(s.P) for s in states]
        geom = _core.MpceGeometry()
        geom.area = [float(a) for a in A]
        # Declared angles: the kernel does the axial-back reassignment itself.
        geom.theta_rad = [math.radians(float(t)) for t in self.port_angles_deg]
        geom.port_sign = [float(s) for s in self._port_signs]
        geom.joining_etransfer_alpha = float(self.joining_etransfer_alpha)
        geom.eta_scale = float(self.eta_scale)
        # Ratio of specific heats per port, so the kernel can form the
        # compressible reference head. Evaluated here because this is where the
        # mixture is known -- the same rule the kernel applies to rho and
        # drho_dp. See issue #357.
        # A state without a temperature or composition cannot give gamma; the
        # kernel treats a non-positive value as "fall back to the incompressible
        # head", which is the behaviour such a caller had before.
        geom.gamma = [_port_gamma(st, r) for st, (r, _) in zip(states, port_dens, strict=True)]

        # d(rho)/dP from the port chamber's static state: rho/P at fixed T
        # less the static-T shift with P (#576).
        drho_dp = [float(port_dens[i][1].get(f"{self.port_nodes[i]}.P", 0.0)) for i in range(N)]
        kernel = _core.mpce_residuals_and_jacobian(
            p_static,
            [float(s.Pt) for s in states],
            [float(r) for r in rho_port],
            drho_dp,
            outer_mdot,
            float(Pt_jct),
            geom,
        )
        if not kernel.valid:
            # The guards above own every state the kernel refuses, so reaching
            # here means the two disagree -- an anomaly worth seeing rather
            # than one to paper over. This used to be an `except Exception`
            # returning a lossless residual with an EMPTY Jacobian, which
            # turned a plumbing error into a plausible-looking junction
            # mid-solve (issue #271).
            raise RuntimeError(
                f"MultiPortChamberElement '{self.id}': the C++ kernel refused a state the "
                f"guards accepted (port_mdots={list(port_mdots)}, "
                f"suppliers={sup_mask.tolist()}, collectors={col_mask.tolist()})."
            )

        residuals = [float(v) for v in kernel.residual]
        # The mass row uses the ORIGINAL flows, not the snapped ones: snapping
        # exists to let the closure classify a dead port, and must not add its
        # 1e-9 to the conservation statement.
        residuals[N] = float(sum(port_mdots))

        # Relabel the seeds onto the solver's unknown names. The seed order is
        # fixed by include/mpce_junction.h and pinned by
        # test_mpce_shim_relabelling.py.
        seed_names = (
            [f"{self.port_nodes[i]}.P" for i in range(N)]
            + [f"{self.port_nodes[i]}.Pt" for i in range(N)]
            + [f"{self._port_element_ids[i]}.m_dot" for i in range(N)]
            + [self.junction_unknown]
        )
        jac: dict[int, dict[str, float]] = {}
        for row in range(N + 1):
            entries: dict[str, float] = {}
            for seed, name in enumerate(seed_names):
                value = float(kernel.jacobian[row][seed])
                if value != 0.0:
                    entries[name] = entries.get(name, 0.0) + value
            jac[row] = entries

        # d(row)/d(port T, Y[k], flows) through the port density (#517,
        # #576). A port node's T and Y are derived by mixing, not unknowns;
        # the solver relays these entries through that chain. d(row)/d(rho_i)
        # comes from the kernel itself: the same call with d(rho)/dP = 0
        # leaves only the explicit P column, and the difference is
        # d(row)/d(rho_i) * drho_dp[i].
        explicit = _core.mpce_residuals_and_jacobian(
            p_static,
            [float(s.Pt) for s in states],
            [float(r) for r in rho_port],
            [0.0] * N,
            outer_mdot,
            float(Pt_jct),
            geom,
        )
        _add_density_columns(
            jac, port_dens, self.port_nodes, kernel.jacobian, explicit.jacobian, drho_dp
        )

        return residuals, jac


class ConstantKTeeElement(MultiPortChamberElement):
    """Junction with FIXED per-port loss coefficients (the "simplest
    model" tier): handbook/datasheet K values instead of the Mynard
    closure.

    Residual on each non-common port i:

        Pt_i - Pt_jct + sign * K_i * q_dyn_com = 0

    with ``sign = +1`` separating (flow_direction='branch') and ``-1``
    joining ('merge'); Pt continuity (K = 0) on the common port; the
    usual junction sum-mass row. ``q_dyn_com`` is the common port's own
    dynamic head, so K follows the Idelchik convention (coefficients
    referenced to the combined-leg velocity head). K does NOT depend on
    the flow split: the junction rows depend on m_com only and the
    network nearly decouples.

    The rows are smooth and even in m_com (no strict/soft barrier
    machinery; the ``strict`` flag is ignored). Like every even-form
    junction, the sign-flipped image of a root is also a root; the
    inherited MultiPortChamberElement ``verify_solution_consistent`` direction guard
    demotes wrong-direction results post-solve.

    Promoted from the certified-audit prototype
    (tmp/mpce_audit_v2_runner.py ConstantKTee, 2026-07-04: 28/32
    converged in 4-14 evaluations).
    """

    def row_scale_kinds(self) -> list[str]:
        """RESIDUAL-ROW-SCALING: the base pattern -- N impulse rows (Pa),
        then the sum-mass row (kg/s). Confirmed against the Jacobian at
        converged solves (row-kind classifier)."""
        return super().row_scale_kinds()

    def __init__(
        self,
        id: str,
        inlet_nodes: list[str],
        outlet_nodes: list[str],
        inlet_angles_deg: list[float] | None = None,
        outlet_angles_deg: list[float] | None = None,
        port_areas: list[float] | None = None,
        flow_direction: FlowDirection = "branch",
        strict: bool = False,
        K_ports: dict[int, float] | None = None,
    ):
        super().__init__(
            id=id,
            inlet_nodes=inlet_nodes,
            outlet_nodes=outlet_nodes,
            inlet_angles_deg=inlet_angles_deg,
            outlet_angles_deg=outlet_angles_deg,
            port_areas=port_areas,
            flow_direction=flow_direction,
            strict=strict,
        )
        if flow_direction == "branch" and len(inlet_nodes) != 1:
            raise ValueError(
                f"ConstantKTeeElement '{id}': flow_direction='branch' "
                f"requires exactly 1 inlet port, got {len(inlet_nodes)}."
            )
        if flow_direction == "merge" and len(outlet_nodes) != 1:
            raise ValueError(
                f"ConstantKTeeElement '{id}': flow_direction='merge' "
                f"requires exactly 1 outlet port, got {len(outlet_nodes)}."
            )
        # Per-port loss coefficient, keyed by port index (inlets first,
        # then outlets); the common port's entry is ignored (K = 0).
        self.K_ports: dict[int, float] = dict(K_ports) if K_ports else {}

    @staticmethod
    def bassett_design_K(
        flow_direction: FlowDirection,
        q_branch: float,
        psi: float,
        theta_deg: float,
    ) -> tuple[float, float]:
        """(K_straight, K_branch) from Bassett 2001's analytical pair at a
        DESIGN split, for use as constant K.

        A constant K belongs to one operating point: the branch loss of a tee
        referenced to the common-leg head grows like (q psi)^2, so a K typed
        for an equal-area tee is several times too low for a narrow branch.
        This evaluates Bassett, Winterbone & Pearson (2001, Proc IMechE C
        215(8)) at the split the user designs for -- the analytical pair the
        junction harness scores (K5/K6 dividing; K11/K12 joining, angle-
        corrected per Eq 33) -- so the default follows the geometry. The
        element still holds the result fixed: away from ``q_branch`` the
        loss is wrong in the way any constant K is.

        ``q_branch`` is the branch's share of the common-leg mass flow,
        ``psi = F_common / F_branch``. Each coefficient is read at the
        fraction of its OWN leg (Table 1), i.e. the straight one at
        ``1 - q_branch`` (see bassett2001.separating_pair_at for the slip
        this avoids). Sign convention as the element's: dividing K =
        (Pt_com - Pt_arm)/q_com, joining K = (Pt_arm - Pt_com)/q_com.
        """
        if not 0.0 < q_branch < 1.0:
            raise ValueError(f"q_branch must lie in (0, 1), got {q_branch}")
        if psi <= 0.0:
            raise ValueError(f"psi must be > 0, got {psi}")
        q = float(q_branch)
        qs = 1.0 - q
        # Hager's 3/4 effective-angle factor, intrinsic to Bassett's dividing
        # forms and his Eq 33 joining correction.
        c = math.cos(0.75 * math.radians(float(theta_deg)))
        if flow_direction == "branch":
            K5 = qs * qs - 1.5 * qs + 0.5
            K6 = 1.0 + q * q * psi * psi - 2.0 * q * psi * c
            return K5, K6
        D = psi + 0.5 * c
        K11 = (2.0 * psi / D) * (1.0 - qs * qs - q * q * psi * c) + qs * qs - 1.0
        K12 = (2.0 * psi / D) * (1.0 - qs * qs - q * q * psi * c) + q * q * psi * psi - 1.0
        return K11, K12

    @staticmethod
    def design_net_loss(q_branch: float, K_straight: float, K_branch: float) -> float:
        """Mass-weighted total-pressure loss of a constant-K pair at its
        design split, per common-leg dynamic head:
        ``(1 - q_branch) K_straight + q_branch K_branch``.

        With the element's sign convention (loss positive in both
        directions) this is the tee's total-pressure drop across all of its
        flow. Below zero the pair raises total pressure at the split it was
        chosen for, and the second-law check rejects the converged solve
        (#779). One negative K is physical (the branch at a low share, the
        straight run at a high one); a negative sum is not. Bassett's
        analytical pair (``bassett_design_K``) goes negative for joining at
        psi = 1 and theta <= 60 deg, and for dividing into a narrow, shallow
        branch.
        """
        if not 0.0 < q_branch < 1.0:
            raise ValueError(f"q_branch must lie in (0, 1), got {q_branch}")
        return (1.0 - q_branch) * K_straight + q_branch * K_branch

    def residuals(  # type: ignore[override]
        self,
        states: list[NetworkMixtureState],
        Pt_jct: float,
        port_mdots: list[float],
    ) -> tuple[list[float], dict[int, dict[str, float]]]:
        N = self.N
        common = self._common_port_index()
        sign = +1.0 if self.flow_direction == "branch" else -1.0
        A_c = float(self.port_areas[common])
        P_c = float(states[common].P)
        T_c = float(states[common].Tt)
        m_c = float(port_mdots[common])
        # Reference head = the common port's isentropic stagnation rise: the
        # SAME closure the port MomentumChamberNode solves, q = P0 - P with the
        # static state from (T0, P, |m| / A) (#357, #576). K is tabulated as
        # dPt/q_dyn; this reduces to 0.5*rho*u^2 as M -> 0, where the K data
        # was taken.
        #
        # Taken from the port's OWN state rather than Pt_c - P_c: the latter is
        # the same value at the solution but puts the common port's Pt into
        # every other port's row, which breaks the one-Pt-per-row structure of
        # the assembled Jacobian. Here the dependency set is unchanged -- P, T,
        # Y and m_dot of the common port. The closure's residual is Pt - P0,
        # so q = P0 - P and its derivatives are the closure's, negated, with
        # d/dP shifted by one.
        dq_dY: dict[int, float] = {}
        if P_c > 0.0 and T_c > 0.0 and A_c > 0.0:
            # In the port chamber's own regime (#588): its low-Mach limit
            # q = (m/A)^2 / (2 rho) on an incompressible network.
            port_objs = getattr(self, "_port_node_objs", None) or []
            incompressible = (
                common < len(port_objs)
                and getattr(port_objs[common], "regime", "compressible") == "incompressible"
            )
            r = _solver_tools.momentum_chamber_residual_and_jacobian(
                P_c,
                float(states[common].Pt),
                m_c,
                T_c,
                list(states[common].Y),
                A_c,
                incompressible,
            )
            # P expm1(ln(P0/P)): no cancellation against P (#579 on Linux).
            q_dyn = float(r.q_dyn)
            dq_dm = -float(r.d_res_dmdot)
            dq_dP = -float(r.d_res_dP) - 1.0
            dq_dT = -float(r.d_res_dT)
            for k_sp, d in enumerate(r.d_res_dY):
                if d != 0.0:
                    dq_dY[k_sp] = -float(d)
        else:
            q_dyn = dq_dm = dq_dP = dq_dT = 0.0

        residuals: list[float] = []
        jac: dict[int, dict[str, float]] = {}
        m_var_c = f"{self._port_element_ids[common]}.m_dot"
        p_var_c = f"{self.port_nodes[common]}.P"
        t_var_c = f"{self.port_nodes[common]}.Tt"
        for i in range(N):
            K_i = 0.0 if i == common else float(self.K_ports.get(i, 0.0))
            residuals.append(float(states[i].Pt) - Pt_jct + sign * K_i * q_dyn)
            row: dict[str, float] = {
                f"{self.port_nodes[i]}.Pt": 1.0,
                self.junction_unknown: -1.0,
            }
            if K_i != 0.0:
                # port_mdots[common] = sign_c * outer_c; q is quadratic in
                # m_c, so chain d q / d outer_c through the port sign.
                row[m_var_c] = row.get(m_var_c, 0.0) + (
                    sign * K_i * dq_dm * self._port_signs[common]
                )
                row[p_var_c] = row.get(p_var_c, 0.0) + sign * K_i * dq_dP
                row[t_var_c] = row.get(t_var_c, 0.0) + sign * K_i * dq_dT
                for k_sp, d in dq_dY.items():
                    name = f"{self.port_nodes[common]}.Y[{k_sp}]"
                    row[name] = row.get(name, 0.0) + sign * K_i * d
            jac[i] = row

        residuals.append(sum(port_mdots))
        mass_row: dict[str, float] = {}
        for i in range(N):
            mv = f"{self._port_element_ids[i]}.m_dot"
            mass_row[mv] = mass_row.get(mv, 0.0) + self._port_signs[i]
        jac[N] = mass_row
        return residuals, jac

    def diagnostics(  # type: ignore[override]
        self,
        states: list[NetworkMixtureState],
        Pt_jct: float,
        port_mdots: list[float] | None = None,
    ) -> dict[str, float]:
        """Parent per-port fields plus the FIXED K values actually used.

        Deliberately skips MultiPortChamberElement diagnostics (which re-evaluate the
        Mynard closure -- not the model in use here). For the 3-port tee
        the two non-common ports are aliased ``K_straight`` / ``K_branch``
        in port order, matching the GUI wiring.
        """
        diag = MultiPortChamberBase.diagnostics(self, states, Pt_jct, port_mdots)
        self._junction_pressures(diag, states, Pt_jct)
        common = self._common_port_index()
        noncommon = [i for i in range(self.N) if i != common]
        for i in noncommon:
            diag[f"port_{i}_K"] = float(self.K_ports.get(i, 0.0))
        if self.N == 3:
            k_str = float(self.K_ports.get(noncommon[0], 0.0))
            k_br = float(self.K_ports.get(noncommon[1], 0.0))
            diag["K_straight"] = k_str
            diag["K_branch"] = k_br
            if self.flow_direction == "merge":
                diag["K11"] = k_str
                diag["K12"] = k_br
        if port_mdots is not None and len(port_mdots) == self.N and self.N == 3:
            # NaN, not absent, without a common flow to be a ratio of.
            m_com = abs(float(port_mdots[common]))
            m_str = abs(float(port_mdots[noncommon[0]]))
            m_br = abs(float(port_mdots[noncommon[1]]))
            diag["m_dot_com"] = m_com
            diag["m_dot_straight"] = m_str
            diag["m_dot_branch"] = m_br
            diag["mass_flow_ratio"] = m_br / m_com if m_com > 1e-12 else math.nan
        return diag
