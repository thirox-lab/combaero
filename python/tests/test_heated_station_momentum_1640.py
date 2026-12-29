"""Heat and mixing cost a crossflow chain static pressure (#1640).

Gas heated at constant flow speeds up, and the momentum for it comes from the
static pressure: P + m^2 / (rho A^2) stays constant (Rayleigh flow). The
stations took both of their flows at the node's own density, so the step from
the arriving gas's density to the heated one was in no row: the static
pressure stayed flat, the total rose, and the second-law check refused chains
whose solve had converged. The arriving segment now carries that step, the
merge chamber's main face without side streams (C++
``chamber_merge_face_state``).
"""

from __future__ import annotations

import math
import time

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian
from _station_balance import end_static
from scipy.optimize import brentq
from test_second_law_bled_gas_1635 import _liner
from test_station_chain_jacobian_1157 import _net_error

import combaero as cb
from combaero.network import (
    ChannelElement,
    ConvectiveSurface,
    CrossflowSegmentElement,
    EnergyBoundary,
    FlowNetwork,
    MassFlowBoundary,
    MomentumChamberNode,
    NetworkMixtureState,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    RibbedModel,
    ThermalWall,
    WallLayer,
)
from combaero.network.components import _moving_static_T, _moving_total_P
from combaero.network.second_law import SecondLawReport

_AIR = list(cb.species.dry_air_mass())
_X = list(cb.mass_to_mole(_AIR))
_A = 1e-3
_N = 4


def _fuel_rich() -> list[float]:
    """A gas of another molar mass than air: a jet of it changes the density
    at equal temperature too."""
    x = [0.5 * v for v in _X]
    x[cb.species_index_from_name("CO2")] += 0.5
    return list(cb.mole_to_mass(x))


def _chain(
    regime: str = "compressible",
    Q: float = 500.0,
    length: float = 0.05,
    feed: tuple[float | None, float] = (None, 1.06e5),
    P_out: float = 1e5,
    jets: bool = False,
    walls: bool = False,
    ribs: bool = False,
    taper: float = 0.0,
    T: float = 600.0,
    recovered: bool = False,
) -> FlowNetwork:
    """in -> n0 .. n3 -> out, ``Q`` on every station node. ``feed``: (flow or
    None, Pt). ``jets``: hot CO2-rich gas joins at n1, n2 bleeds. ``walls``:
    every segment heated by a 1500 K duct. ``recovered``: the chain ends in a
    flowing chamber, which keeps its head."""
    g = FlowNetwork()
    m, Pt = feed
    if m is None:
        g.add_node(PressureBoundary("in", Pt=Pt, Tt=T, Y=_AIR))
    else:
        g.add_node(MassFlowBoundary("in", m_dot=m, Tt=T, Y=_AIR))
    g.add_node(PressureBoundary("out", Pt=P_out, Tt=700.0, Y=_AIR))
    nodes = ["in", *(f"n{i}" for i in range(_N)), "end" if recovered else "out"]
    if recovered:
        g.add_node(MomentumChamberNode("end", area=_A))
        bore = math.sqrt(4.0 * _A / math.pi)
        g.add_element(ChannelElement("tail", "end", "out", length=0.2, diameter=bore))
    for i in range(_N):
        node = PlenumNode(f"n{i}")
        node.add_energy_boundary(EnergyBoundary(f"q{i}", Q=Q))
        g.add_node(node)
    ids = [f"s{i}" for i in range(_N + 1)]
    for i, (a, b) in enumerate(zip(nodes[:-1], nodes[1:], strict=True)):
        ends: dict = {}
        if i > 0:
            ends.update(from_kappa=0.75, prev_seg=ids[i - 1])
        if i < _N:
            ends.update(to_kappa=0.75, next_seg=ids[i + 1])
        area, area_to = _A * (1.0 - taper * i), _A * (1.0 - taper * (i + 1))
        seg = CrossflowSegmentElement(
            ids[i], a, b, length=length, area=area, area_to=area_to if taper else None,
            regime=regime, **ends,
        )  # fmt: skip
        if walls:
            model = {"model": RibbedModel(e_D=0.05, p_e=10.0, W_H=1.0)} if ribs else {}
            seg.surface = ConvectiveSurface(area=0.01, **model)
        g.add_element(seg)
    hole = {"Cd": 0.7, "diameter": 0.006, "correlation": "fixed"}
    if jets:
        g.add_node(PressureBoundary("side", Pt=1.2e5, Tt=1100.0, Y=_fuel_rich()))
        g.add_node(PressureBoundary("sink", Pt=0.9e5, Tt=300.0, Y=_AIR))
        g.add_element(OrificeElement("jet", "side", "n1", **hole))
        g.add_element(OrificeElement("bleed", "n2", "sink", **hole))
    if walls:
        g.add_node(PressureBoundary("hin", Pt=1.05e5, Tt=1500.0, Y=_AIR))
        g.add_node(PressureBoundary("hout", Pt=1e5, Tt=1500.0, Y=_AIR))
        g.add_node(PlenumNode("hp"))
        hot = ConvectiveSurface(area=0.03)
        g.add_element(ChannelElement("hot", "hin", "hp", length=0.3, diameter=0.03, surface=hot))
        g.add_element(
            OrificeElement("ho", "hp", "hout", Cd=0.7, diameter=0.02, correlation="fixed")
        )
        for i in range(_N + 1):
            layers = [WallLayer(1e-3, 20.0)]
            g.add_wall(ThermalWall(f"w{i}", "hot", ids[i], layers=layers, contact_area=0.006))
    return g


def _solve(g: FlowNetwork) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(g)
    r = s.solve(timeout=60)
    assert r["__success__"], r["__message__"]
    return s, r


def _impulse(P: float, Tt: float, m: float, regime: str = "compressible") -> float:
    """P + m^2 / (rho A^2), rho at the moving gas's static T."""
    state = NetworkMixtureState(P, P, Tt=Tt, m_dot=m, Y=_AIR)
    T = _moving_static_T(state, m, _A, regime == "incompressible").T
    return P + m**2 / (cb.density(T, P, _X) * _A**2)


@pytest.mark.parametrize(("Q", "dT"), [(300.0, 17.0), (1000.0, 56.0), (3000.0, 160.0)])
def test_a_heated_chain_is_rayleigh_flow(Q: float, dT: float) -> None:
    """The static pressure between the first and the last station against
    constant-area flow with heat, friction taken from the cold chain. It was
    flat but for friction."""
    m = 0.05
    r = _solve(_chain(Q=Q, feed=(m, 0.0), length=2e-4))[1]
    cold = _solve(_chain(Q=0.0, feed=(m, 0.0), length=2e-4))[1]
    P0, T0, T1 = r["n0.P"], r["n0.Tt"], r["n3.Tt"]
    assert dT < T1 - T0
    I0 = _impulse(P0, T0, m)
    exact = P0 - brentq(lambda P: _impulse(P, T1, m) - I0, 0.8 * P0, P0)
    friction = cold["n0.P"] - cold["n3.P"]
    assert friction < 0.02 * exact
    assert r["n0.P"] - r["n3.P"] - friction == pytest.approx(exact, rel=5e-3)


def test_the_incompressible_chain_is_its_low_mach_limit() -> None:
    """There each density is at T0 and its own node's pressure."""
    m = 0.05
    r = _solve(_chain("incompressible", Q=1000.0, feed=(m, 0.0), length=1e-6))[1]
    drop = 0.0
    for a, b in zip(("n0", "n1", "n2"), ("n1", "n2", "n3"), strict=True):
        v = [1.0 / cb.density(r[f"{n}.Tt"], r[f"{b}.P"], _X) for n in (a, b)]
        drop += m**2 / _A**2 * (v[1] - v[0])
    assert drop > 300.0
    assert r["n0.P"] - r["n3.P"] == pytest.approx(drop, rel=1e-3)


@pytest.mark.parametrize("ribs", [False, True])
@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
def test_wall_heat_costs_momentum_once(regime: str, ribs: bool) -> None:
    """Whether the duct's own kernel carries the wall's heat (a smooth
    compressible one, to its own exit T0) or not: the impulse falls by the
    friction alone, the cold chain's scaled with m^2 T. The heat left out read
    25 to 50 % low, counted twice it would read as high."""
    hot = _solve(_chain(regime, Q=0.0, walls=True, ribs=ribs))[1]
    g = _chain(regime, Q=0.0, walls=True, ribs=ribs)
    g.walls.clear()
    cold = _solve(g)[1]

    def lost(r: dict) -> float:
        m = r["s0.m_dot"]
        return _impulse(r["n0.P"], r["n0.Tt"], m, regime) - _impulse(
            r["n3.P"], r["n3.Tt"], m, regime
        )

    T_mean = 0.5 * (hot["n0.Tt"] + hot["n3.Tt"])
    scale = (hot["s0.m_dot"] / cold["s0.m_dot"]) ** 2 * T_mean / 600.0
    assert hot["n3.Tt"] - hot["n0.Tt"] > 10.0
    assert lost(hot) == pytest.approx(scale * lost(cold), rel=0.06)


_REGIMES = ["compressible", "incompressible"]


@pytest.mark.parametrize("Q", [-3000.0, -1000.0, 300.0, 1000.0, 3000.0])
@pytest.mark.parametrize("regime", _REGIMES)
def test_the_second_law_accepts_a_heated_or_cooled_chain(regime: str, Q: float) -> None:
    """The issue's refusal, in a chain that keeps its exit head, so that
    nothing hides the sign. Heat booked at the station's own Mach refused
    cooled chains that had solved before (the review of #1651)."""
    s, r = _solve(_chain(regime, Q=Q, feed=(0.05, 0.0), length=2e-3, recovered=True))
    v = r["__second_law__"]["s1"]
    assert v["verdict"] == "pass"
    assert 0.0 < v["sigma_norm_high"] < 1e-3
    assert v["sigma_norm_low"] <= v["sigma_norm"] <= v["sigma_norm_high"]


def _scaled_step(monkeypatch: pytest.MonkeyPatch, factor: float) -> None:
    """The stations see the arriving gas ``factor`` of its way off the node's:
    0, and its heating costs no momentum."""
    face = CrossflowSegmentElement._station_face  # noqa: SLF001
    gas = CrossflowSegmentElement._own_exit_gas  # noqa: SLF001

    def scaled(self: CrossflowSegmentElement, end: str, a: object, b: object, *rest: object):  # noqa: ANN202
        nid, T = (self.to_node, b.Tt) if end == "to" else (self.from_node, a.Tt)

        def blended(*args: object) -> tuple[float, list[tuple[str, float]]]:
            T_own, keys = gas(self, *args)
            back = [(k, factor * c) for k, c in keys]
            return T + factor * (T_own - T), [*back, (f"{nid}.Tt", 1.0 - factor)]

        self._own_exit_gas = blended  # noqa: SLF001
        try:
            return face(self, end, a, b, *rest)
        finally:
            del self._own_exit_gas

    monkeypatch.setattr(CrossflowSegmentElement, "_station_face", scaled)


@pytest.mark.parametrize(
    ("factor", "Q", "m"),
    [(0.0, 1000.0, 0.05), (0.75, 1000.0, 0.05), (0.75, 3000.0, 0.1), (1.25, -3000.0, 0.1)],
)
@pytest.mark.parametrize("regime", _REGIMES)
def test_the_second_law_refuses_a_wrong_price_for_heat(
    monkeypatch: pytest.MonkeyPatch, regime: str, factor: float, Q: float, m: float
) -> None:
    """None of it, three quarters of it, or cooling that gives too much back:
    a band for the heat's Mach path or the closure's resolution let the last
    three through (the review of #1651)."""
    net = {"Q": Q, "feed": (m, 0.0), "length": 2e-3, "recovered": True}
    r = NetworkSolver(_chain(regime, **net)).solve(timeout=60)
    assert r["__success__"]
    _scaled_step(monkeypatch, factor)
    # From the right root: from cold some of these stall, refused by nobody.
    x0 = np.array(r["__x_solution__"])
    r = NetworkSolver(_chain(regime, **net)).solve(timeout=60, x0=x0)
    assert not r["__success__"] and "s1" in r["__second_law_failures__"], r["__message__"]


@pytest.mark.parametrize("Q", [0.0, 1.0])
def test_a_little_heat_hides_no_other_error(monkeypatch: pytest.MonkeyPatch, Q: float) -> None:
    """A bleed station that gives more than it should: 1 W on a station
    switched on a band that passed it."""

    def bled() -> FlowNetwork:
        g = _chain("incompressible", Q=Q, feed=(0.1, 0.0), length=1e-3, recovered=True)
        g.add_node(PressureBoundary("sink", Pt=1.0e5, Tt=300.0, Y=_AIR))
        g.add_element(
            OrificeElement("bleed", "n2", "sink", Cd=0.7, diameter=0.01, correlation="fixed")
        )
        return g

    assert _solve(bled())[1]["bleed.m_dot"] > 1e-3
    # A bleed that takes no axial momentum along: the rest regains too much.
    monkeypatch.setattr(CrossflowSegmentElement, "_station_kappa", lambda *a: 0.0)
    r = NetworkSolver(bled()).solve(timeout=60)
    assert not r["__success__"]


@pytest.mark.parametrize("regime", _REGIMES)
def test_heat_where_two_streams_meet_is_booked_by_stream(
    monkeypatch: pytest.MonkeyPatch, regime: str
) -> None:
    """Two streams meet at a heated station and leave through its side: each
    is heated at its own flow. Booked at either flow for all of it, a step
    left out passed (the review of #1651)."""

    def meeting(Q: float) -> FlowNetwork:
        g = FlowNetwork()
        bore = math.sqrt(4.0 * _A / math.pi)
        g.add_node(MassFlowBoundary("in_l", m_dot=0.08, Tt=600.0, Y=_AIR))
        g.add_node(PressureBoundary("in_r", Pt=1.24e5, Tt=600.0, Y=_AIR))
        g.add_node(PressureBoundary("sink", Pt=1e5, Tt=300.0, Y=_AIR))
        for side in "lr":
            g.add_node(MomentumChamberNode(f"end_{side}", area=_A))
            pipe = ("in_l", "end_l") if side == "l" else ("end_r", "in_r")
            g.add_element(ChannelElement(f"feed_{side}", *pipe, length=0.2, diameter=bore))
        st = PlenumNode("st")
        st.add_energy_boundary(EnergyBoundary("q", Q=Q))
        g.add_node(st)
        seg = {"length": 1e-3, "area": _A, "regime": regime}
        left = {"to_kappa": 0.75, "next_seg": "s1"}
        right = {"from_kappa": 0.75, "prev_seg": "s0"}
        g.add_element(CrossflowSegmentElement("s0", "end_l", "st", **left, **seg))
        g.add_element(CrossflowSegmentElement("s1", "st", "end_r", **right, **seg))
        hole = {"Cd": 0.8, "diameter": 0.031, "correlation": "fixed"}
        g.add_element(OrificeElement("side", "st", "sink", **hole))
        return g

    s, r = _solve(meeting(10000.0))
    flows = [r["s0.m_dot"], -r["s1.m_dot"]]
    assert min(flows) > 0.01
    report = SecondLawReport(s, s._last_x, r)  # noqa: SLF001
    booked = report._chain(["s0", "s1"], []).heat  # noqa: SLF001
    P, T1 = r["st.P"], r["st.Tt"]
    h0 = cb.h_mass(T1, _X) - 10000.0 / sum(flows)
    T0 = cb.calc_T_from_h_mass(h0, _X, T1)
    expected = 0.0
    for m in flows:
        face = cb.chamber_merge_face_state(m, T0, _X, m, P, T1, _X, 0.0, _A, regime == _REGIMES[1])
        totals = []
        for T, static in ((T0, face.P_face), (T1, P)):
            head = 0.5 * (m / _A) ** 2 / cb.density(T, static, _X)
            moving = _moving_total_P(static, T, _AIR, m, _A).Pt
            totals.append(moving if regime == _REGIMES[0] else static + head)
        expected += m * (cb.s_mass(T1, _X, totals[1]) - cb.s_mass(T0, _X, totals[0]))
    assert len(booked) == 1
    assert booked[0] == pytest.approx([expected] * 3, rel=1e-6)

    _scaled_step(monkeypatch, 0.0)
    r = NetworkSolver(meeting(40000.0)).solve(timeout=30)
    assert not r["__success__"]


def test_a_chains_wall_heat_needs_no_stage_of_its_own() -> None:
    """The first stage, wall heat out of the momentum, put this chain's hot
    duct past the fold of its cooled flow (the review of #1651)."""
    g = _chain(Q=0.0, length=0.0443, walls=True, jets=True, feed=(None, 1.03426e5))
    for i in range(_N + 1):
        g.elements[f"s{i}"].surface.area = g.walls[f"w{i}"].contact_area = 0.02185
    s, _ = _solve(g)
    assert [e.id for e in s._rayleigh_heated_elements()] == ["hot"]  # noqa: SLF001


def test_the_frictionless_chain_is_reversible() -> None:
    """Heat and cooling at constant impulse make no entropy: what the check
    finds is the friction, the cold chain's scaled with the hotter gas."""
    v = {}
    for Q in (0.0, 1000.0, 3000.0):
        r = _solve(_chain(Q=Q, feed=(0.05, 0.0), length=2e-4, recovered=True))[1]
        v[Q] = r["__second_law__"]["s1"]
        assert v[Q]["sigma_norm_low"] == pytest.approx(v[Q]["sigma_norm_high"], abs=1e-12)
    assert 0.0 < v[0.0]["sigma_norm"] < v[1000.0]["sigma_norm"] < v[3000.0]["sigma_norm"]
    assert v[3000.0]["sigma_norm"] < 1.6 * v[0.0]["sigma_norm"]


def test_heating_and_cooling_undo_each_other() -> None:
    """The static pressure a chain loses heated it gains cooled."""
    drops = []
    for T, Q in ((400.0, 2000.0), (560.0, -2000.0)):
        r = _solve(_chain(Q=Q, T=T, feed=(0.05, 0.0), length=2e-3, recovered=True))[1]
        drops.append((r["n0.Tt"], r["n3.Tt"], r["n0.P"] - r["n3.P"]))
    assert drops[0][0] < drops[0][1] and drops[1][0] > drops[1][1]
    assert drops[0][2] > 300.0
    assert drops[1][2] == pytest.approx(-drops[0][2], rel=0.1)


_CASES = {
    "heat": {},
    "jets": {"jets": True},
    "walls": {"jets": True, "walls": True},
    "ribs": {"jets": True, "walls": True, "ribs": True},
    "taper": {"jets": True, "taper": 0.05},
}


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("case", list(_CASES))
@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
def test_the_segment_rows_meet_finite_differences(regime: str, case: str, reverse: bool) -> None:
    ends = {"feed": (None, 1e5), "P_out": 1.06e5} if reverse else {}
    s, r = _solve(_chain(regime, **_CASES[case], **ends))
    assert (r["s2.m_dot"] < 0.0) == reverse
    x = np.array(s._last_x)  # noqa: SLF001
    x *= 1.0 + 0.003 * np.random.default_rng(0).uniform(-1.0, 1.0, len(x))
    s._residuals(x)  # noqa: SLF001
    J = s._residuals_and_jacobian(x)[1].toarray()  # noqa: SLF001
    fd = fd_jacobian(s, x)
    err = np.max(_net_error(J, np.asarray(fd), np.asarray(fd.est, dtype=float), x), axis=1)
    rows = [
        i for i, (owner, _) in enumerate(s._row_kinds(x))  # noqa: SLF001
        if "CrossflowSegment" in owner
    ]  # fmt: skip
    assert len(rows) == _N + 1
    assert max(err[rows]) < 1e-7


def _term(m: float, T_own: float, T_node: float) -> object:
    g = _chain(feed=(0.05, 0.0))
    g.resolve_all_topology()
    seg = g.elements["s1"]
    own = NetworkMixtureState(1.01e5, 1.01e5, Tt=T_own, m_dot=m, Y=_AIR)
    node = NetworkMixtureState(1.0e5, 1.0e5, Tt=T_node, m_dot=m, Y=_AIR)
    pair = (own, node) if m >= 0.0 else (node, own)
    terms = seg._momentum_terms(*pair, {"s0": m, "s2": m})  # noqa: SLF001
    return next(t[0] for t in terms if t[5] == ("to" if m >= 0.0 else "from"))


@pytest.mark.parametrize("sign", [1.0, -1.0])
def test_the_step_belongs_to_the_arriving_end(sign: float) -> None:
    """Zero for one gas, the mirror image reversed, and gone as m^2 at rest."""
    assert _term(sign * 0.05, 600.0, 600.0).dP == pytest.approx(0.0, abs=1e-7)
    full = _term(sign * 0.05, 600.0, 700.0)
    assert sign * full.dP > 500.0
    assert full.dP == pytest.approx(-_term(-sign * 0.05, 600.0, 700.0).dP, rel=1e-12)
    small = _term(sign * 0.05e-3, 600.0, 700.0)
    assert small.dP == pytest.approx(1e-6 * full.dP, rel=0.1)
    assert _term(0.0, 600.0, 700.0).dP == pytest.approx(0.0, abs=1e-9)


def test_the_starting_solve_uses_the_compressible_stations() -> None:
    """The incompressible stand-in differs from the solve it starts by O(M^2)
    of the heated drop, more than a short segment's whole drive."""
    g = _chain(Q=3000.0, length=4e-3, feed=(None, 1.2e5))
    s = NetworkSolver(g)
    seed = s._outlet_ref_incompressible_seed()  # noqa: SLF001
    assert seed is not None
    assert not any("_incompressible_p_ref" in e.__dict__ for e in g.elements.values())
    root = np.array(_solve(g)[0]._last_x)  # noqa: SLF001
    gap = [abs(seed[i] - root[i]) for i in (s._name_to_index[f"n{k}.Pt"] for k in range(_N))]  # noqa: SLF001
    drop = root[s._name_to_index["n0.Pt"]] - root[s._name_to_index["n3.Pt"]]  # noqa: SLF001
    assert max(gap) < 0.015 * drop  # at T0: 20 %, and no attempt reached the root


def _duct_ends(g: FlowNetwork, eid: str) -> tuple:
    s, r = _solve(g)
    ctx = s._last_solve_ctx  # noqa: SLF001
    x = np.asarray(r["__x_solution__"])
    seg = g.elements[eid]
    a, b = (s._get_node_state(g.nodes[n], x, ctx) for n in (seg.from_node, seg.to_node))  # noqa: SLF001
    a.m_dot = b.m_dot = r[f"{eid}.m_dot"]
    flows = s._network_flows(seg, x)  # noqa: SLF001
    terms = seg._momentum_terms(a, b, flows, ctx)  # noqa: SLF001
    return seg, r, ctx, a, b, terms, seg._duct_ends(a, b, terms, ctx)  # noqa: SLF001


@pytest.mark.parametrize("reverse", [False, True])
def test_a_mixing_station_counts_a_ducts_own_wall_heat_once(reverse: bool) -> None:
    """At n1 a jet joins, so its T0 is not the duct's exit T0: the duct's
    kernel ends at that, and the step goes from there to the mix."""
    ends = {"feed": (None, 1e5), "P_out": 1.06e5} if reverse else {}
    g = _chain(Q=0.0, walls=True, jets=True, **ends)
    seg, r, ctx, a, b, terms, (src, dst, _, _) = _duct_ends(g, "s2" if reverse else "s1")
    nid, T0_exit, _ = ctx.rayleigh_exit[seg.id]
    node = a if reverse else b
    assert nid == "n1" and abs(T0_exit - node.Tt) > 1.0
    m = abs(r[f"{seg.id}.m_dot"])
    term = next(t[0] for t in terms if t[5] == ("from" if reverse else "to"))
    static = node.P + (-1.0 if reverse else 1.0) * term.dP
    m_other = abs(r["s1.m_dot" if reverse else "s2.m_dot"])
    gases = {"X": node.X, "own_Tt": T0_exit, "own_X": _X}
    assert static == pytest.approx(
        end_static(m, m_other, node.P, node.Tt, area=_A, **gases), rel=1e-9
    )
    # and that end's total pressure is that gas's
    out = src if reverse else dst
    total = _moving_total_P(static, T0_exit, _AIR, m, _A).Pt
    assert out.Pt == pytest.approx(total, rel=1e-9)


def test_a_heated_duct_leaves_into_a_node_at_rest_at_its_exit_T0() -> None:
    g = _chain(Q=0.0, walls=True)
    seg, r, ctx, _, b, _, (_, dst, _, _) = _duct_ends(g, f"s{_N}")
    T0_exit = ctx.rayleigh_exit[seg.id][1]
    assert T0_exit > r[f"n{_N - 1}.Tt"] + 1.0
    total = _moving_total_P(b.P, T0_exit, _AIR, r[f"{seg.id}.m_dot"], _A).Pt
    assert dst.Pt == pytest.approx(total, rel=1e-9)


@pytest.mark.parametrize("reverse", [False, True])
def test_a_tapered_chain_takes_the_step_at_the_stations_own_section(reverse: bool) -> None:
    ends = {"feed": (None, 1e5), "P_out": 1.06e5} if reverse else {}
    g = _chain(Q=1000.0, taper=0.1, **ends)
    seg, r, _, a, b, terms, _ = _duct_ends(g, "s2")
    node, own, area = (a, b, seg.area_from) if reverse else (b, a, seg.area_to)
    assert seg.area_from != pytest.approx(seg.area_to, rel=0.05)
    m = abs(r["s2.m_dot"])
    term = next(t[0] for t in terms if t[5] == ("from" if reverse else "to"))
    static = node.P + (-1.0 if reverse else 1.0) * term.dP
    expected = end_static(m, m, node.P, node.Tt, node.X, area, own_Tt=own.Tt)
    assert static == pytest.approx(expected, rel=1e-9)
    assert static - node.P > 10.0


@pytest.mark.parametrize("regime", _REGIMES)
def test_a_station_only_the_neighbour_declares_has_the_step(regime: str) -> None:
    g = _chain(regime, Q=1000.0)
    whole = _solve(g)[1]
    g = _chain(regime, Q=1000.0)
    first = g.elements["s0"]
    first.to_kappa = first.next_seg = None
    part = _solve(g)[1]
    assert whole["s0.m_dot"] == pytest.approx(part["s0.m_dot"], rel=2e-3)
    P = [r["n0.P"] for r in (whole, part)]
    assert P[0] == pytest.approx(P[1], abs=5.0)


@pytest.mark.parametrize("regime", _REGIMES)
def test_the_reported_momentum_drop_has_the_step(regime: str) -> None:
    r = _solve(_chain(regime, Q=1000.0, feed=(0.05, 0.0), length=2e-4))[1]
    assert r["s1.dP_momentum"] == pytest.approx(r["n0.P"] - r["n1.P"], rel=0.02)
    assert r["s1.dP_momentum"] > 100.0


def test_the_starting_solves_second_step_is_optional(monkeypatch: pytest.MonkeyPatch) -> None:
    """It runs in what the first left of the time, and the first's root
    stands where it fails or raises."""
    g = _chain(Q=3000.0, length=4e-3, feed=(None, 1.2e5))
    s = NetworkSolver(g)
    solve = NetworkSolver._solve_impl  # noqa: SLF001
    seen: list[float] = []

    def spy(self: NetworkSolver, *a: object, **k: object) -> dict:
        seg = self.network.elements["s1"]
        if seg._stations_moving:  # noqa: SLF001
            seen.append(float(k["timeout"]))
            raise RuntimeError("no better start")
        return solve(self, *a, **k)

    monkeypatch.setattr(NetworkSolver, "_solve_impl", spy)
    seed = s._outlet_ref_incompressible_seed(timeout=5.0)  # noqa: SLF001
    assert seed is not None
    assert len(seen) == 1 and seen[0] < 5.0
    assert not any("_stations_moving" in e.__dict__ for e in g.elements.values())
    chains = list(g.elements.values())[:1]
    assert s._seed_with_moving_stations(chains, seed, True, 0.0) is seed  # noqa: SLF001
    assert len(seen) == 1


def test_chains_start_from_the_stand_in() -> None:
    assert CrossflowSegmentElement.prefers_warm_start


def test_a_slow_machine_reaches_the_same_solution(monkeypatch: pytest.MonkeyPatch) -> None:
    """A liner whose stand-in stalls is left with its cold start, which needs
    105 evaluations: the 5 s rule, there to free time for the stand-in, ended
    it on a CI runner. Here the solver's clock runs six times too fast."""
    real, t0 = time.perf_counter, time.perf_counter()
    monkeypatch.setattr(time, "perf_counter", lambda: t0 + 6.0 * (real() - t0))
    solve = NetworkSolver._solve_impl  # noqa: SLF001
    cold = []

    def spy(self: NetworkSolver, *a: object, **k: object) -> dict:
        r = solve(self, *a, **k)
        if k.get("x0") is None and not self._in_warmstart_proxy:  # noqa: SLF001
            cold.append((k["init_strategy"], bool(r["__success__"])))
        return r

    monkeypatch.setattr(NetworkSolver, "_solve_impl", spy)
    r = NetworkSolver(_liner(8000.0)).solve(timeout=600)
    assert r["__success__"], r["__message__"]
    # the stand-in once, then one cold start: not the same one twice
    assert cold == [("outletref_warmstart", False), ("default", True)]
