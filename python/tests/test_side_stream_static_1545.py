"""A side stream meets a merge chamber at the main face's static (#1545).

A bore just below its pipe drove from its Pt to the chamber's static (#1544);
a bore equal to it, an open pipe or any plain connection met the chamber's Pt.
So a barely restricting plate passed 0.067 kg/s where the open pipe passed
0.016 (supply 1.92e5 Pa here), and at 1.85e5 Pa the open pipe ran backwards.

Every side stream, holes and orifices included, now meets one static: that of
the main face, where it enters (``MomentumChamberNode.side_static``), not the
outlet's, which the impulse of the flow it adds has lowered. It loses its own
head there, and reversed draws from it.
"""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest
from _chamber_static import chamber_static_T
from _fd_jacobian import fd_jacobian, scaled_error
from scipy.optimize import brentq

import combaero as cb
from combaero.network import (
    AreaChangeElement,
    ChannelElement,
    ConstantFractionLoss,
    ConstantHeadLoss,
    CrossflowSegmentElement,
    FilmCoolingElement,
    FlowNetwork,
    FlowSplitter,
    HoleCd,
    LosslessConnectionElement,
    MassFlowBoundary,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    PressureLossElement,
    VortexElement,
)
from combaero.network.components import MergeChamberSide

Y = list(cb.species.dry_air_mass())
D = 0.03
A = math.pi * D * D / 4.0
#: What ends the 30 mm side pipe at the chamber. None of them restricts.
OPEN_ENDS = ("pipe", "lossless", "area_change", "loss", "bore", "vortex")
REGIMES = ("compressible", "incompressible")


def _net(
    end: str | float, Pt_side: float, regime: str = "compressible", merge: bool = True
) -> FlowNetwork:
    """Main 2.3e5 Pa through a 30 mm hole, side pipe "s" (1.5 m) from
    Pt_side ending in ``end`` (a number: a bore of that size; "none": no side), 40 mm chamber
    and tail to 1.8e5 Pa. Without ``merge`` the side pipe is the only inflow."""
    g = FlowNetwork()
    for name, Pt, Tt in (("main", 2.3e5, 400.0), ("sup", Pt_side, 500.0), ("out", 1.8e5, 400.0)):
        if merge or name != "main":
            g.add_node(PressureBoundary(name, Pt=Pt, Tt=Tt, Y=Y))
    g.add_node(MomentumChamberNode("ch", main_inlet="mp" if merge else None, regime=regime))
    if merge:
        g.add_node(MomentumChamberNode("m1", regime=regime))
        g.add_element(
            OrificeElement(
                "mo",
                "main",
                "m1",
                Cd=0.7,
                diameter=0.03,
                correlation="fixed",
                regime=regime,
                in_pipe=False,
            )
        )
        g.add_element(ChannelElement("mp", "m1", "ch", length=0.1, diameter=0.04, regime=regime))
    g.add_element(ChannelElement("tail", "ch", "out", length=1.0, diameter=0.04, regime=regime))
    if end == "none":
        return g
    if end == "segment":
        g.add_element(CrossflowSegmentElement("s", "sup", "ch", length=1.5, area=A, regime=regime))
        return g
    last = "ch" if end == "pipe" else "n"
    if last == "n":
        g.add_node(MomentumChamberNode("n", regime=regime))
    g.add_element(ChannelElement("s", "sup", last, length=1.5, diameter=D, regime=regime))
    if end == "pipe":
        return g
    if end == "lossless":
        g.add_element(LosslessConnectionElement("e", "n", "ch"))
    elif end == "area_change":
        g.add_element(AreaChangeElement("e", "n", "ch", F0=A, F1=A, regime=regime))
    elif end == "loss":
        g.add_element(PressureLossElement("e", "n", "ch", ConstantHeadLoss(zeta=0.0, area=A)))
    elif end == "vortex":
        g.add_element(VortexElement("e", "n", "ch"))
    else:
        bore = D if end == "bore" else float(end)
        g.add_element(
            OrificeElement(
                "e", "n", "ch", Cd=0.7, diameter=bore, correlation="fixed", regime=regime
            )
        )
    return g


def _side_P(r: dict) -> float:
    """The main face's static, as the forward main inlet reports it."""
    assert r["mp.m_dot"] > 0.0
    return float(r["__element_diag__"]["mp"]["P_out"])


def _solve(net: FlowNetwork) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(net)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=30)
    assert r["__success__"], r.get("__message__")
    return s, r


@pytest.mark.parametrize("regime", REGIMES)
@pytest.mark.parametrize("Pt_side", [1.85e5, 1.92e5, 2.2e5])
def test_the_flow_does_not_step_where_the_bore_reaches_the_pipe(
    Pt_side: float, regime: str
) -> None:
    """The issue's reproducer. Before: 0.0667 against 0.0161 kg/s at 1.92e5 Pa
    and +0.0253 against -0.0395 at 1.85e5 Pa."""
    near = _solve(_net(0.02999, Pt_side, regime))[1]["s.m_dot"]
    at = _solve(_net("bore", Pt_side, regime))[1]["s.m_dot"]
    assert near > 0.0
    # Over the last 0.01 mm the bore's own loss is worth 7e-4 of its head.
    assert at == pytest.approx(near, rel=2e-3)


@pytest.mark.parametrize("regime", REGIMES)
@pytest.mark.parametrize("Pt_side", [1.6e5, 1.92e5, 2.2e5])
def test_every_open_end_passes_what_the_open_pipe_does(Pt_side: float, regime: str) -> None:
    flows = {e: _solve(_net(e, Pt_side, regime))[1]["s.m_dot"] for e in OPEN_ENDS if e != "vortex"}
    # Incompressible, the pipe's exit head is at its inlet's density and the
    # connections' at the chamber's: 2 % of the flow at the highest drive.
    rel = 1e-4 if regime == "compressible" else 0.025
    for end, m in flows.items():
        assert m == pytest.approx(flows["pipe"], rel=rel), (end, flows)


@pytest.mark.parametrize("regime", REGIMES)
@pytest.mark.parametrize("end", [*OPEN_ENDS, "segment"])
def test_a_side_stream_turns_round_at_the_static(end: str, regime: str) -> None:
    """The side stream idles at the supply Pt that equals the static it meets;
    a little above it blows, though its Pt is below the chamber's."""

    def flow(Pt: float) -> float:
        return _solve(_net(end, Pt, regime))[1]["s.m_dot"]

    Pt_idle = brentq(flow, 1.7e5, 2.0e5, xtol=0.01)
    r = _solve(_net(end, Pt_idle, regime))[1]
    assert Pt_idle == pytest.approx(_side_P(r), abs=1.0)
    q = r["ch.Pt"] - r["ch.P"]
    assert q > 5e3
    up = _solve(_net(end, Pt_idle + 0.3 * q, regime))[1]
    assert up["s.m_dot"] > 0.005
    assert Pt_idle + 0.3 * q < up["ch.Pt"]
    assert flow(Pt_idle - 0.3 * q) < -0.005


@pytest.mark.parametrize("regime", REGIMES)
@pytest.mark.parametrize("end", [*OPEN_ENDS, "segment"])
def test_the_jacobian_is_exact_in_both_directions(end: str, regime: str) -> None:
    s, r = _solve(_net(end, 1.92e5, regime))
    x = np.array(r["__x_solution__"], dtype=float)
    own = [s.unknown_names.index(f"{e}.m_dot") for e in ("s", "e") if e in s.network.elements]
    for m in (None, 3e-4, -3e-4, 3e-2, -3e-2):
        y = x.copy()
        if m is not None:
            y[own] = m
        J = s._residuals_and_jacobian(y)[1].toarray()
        assert float(np.max(scaled_error(J, fd_jacobian(s, y), y))) < 1e-6, m


@pytest.mark.parametrize("end", OPEN_ENDS)
def test_the_exit_head_is_lost_and_booked_as_lost(end: str) -> None:
    """At 1.92e5 Pa the supply's Pt is below the chamber's: a report or a
    second-law volume that took the chamber's Pt for the delivered one would
    see a pressure gain."""
    s, r = _solve(_net(end, 1.92e5))
    assert r["s.m_dot"] > 0.0 and r["ch.Pt"] > 1.92e5
    last = "s" if end == "pipe" else "e"
    diag = r["__element_diag__"][last]
    assert diag.get("exit_head_recovered", 0.0) == 0.0
    assert diag["Pt_out"] == diag["P_out"] == pytest.approx(_side_P(r), rel=1e-12)
    assert _side_P(r) > r["ch.P"] + 1e3
    # A vortex has no section, so no head to lose.
    assert diag["dPt"] > 200.0 or end == "vortex"
    assert not r.get("__inconsistent_elements__")


@pytest.mark.parametrize("end", [e for e in OPEN_ENDS if e != "area_change"])
def test_only_a_side_stream_meets_the_chambers_side(end: str) -> None:
    """A single inflow, and the main inlet, still hand on their total
    pressure; an orifice with its own static drive reads the whole state."""
    s, r = _solve(_net(end, 2.2e5, merge=False))
    last = "s" if end == "pipe" else "e"
    assert r["__element_diag__"][last]["Pt_out"] == pytest.approx(r["ch.Pt"], rel=1e-12)
    assert r["ch.Pt"] > r["ch.P"] + 1e3
    net = _net(end, 1.92e5)
    NetworkSolver(net)._build_x0()
    ch = net.nodes["ch"]
    assert net.elements[last].meets_chamber_side(ch)
    assert not net.elements["mp"].meets_chamber_side(ch)
    assert not net.elements["tail"].meets_chamber_side(ch)


def test_what_the_solver_hands_a_side_stream() -> None:
    """A plain end sees gas at rest at the side static. A restricting orifice
    has that static for its P, and the chamber's own P and Pt beside it for
    what reads the moving gas (the exit crossflow)."""
    for end, at_rest in (("pipe", True), (0.02, False)):
        s, r = _solve(_net(end, 2.2e5))
        x = np.array(r["__x_solution__"], dtype=float)
        ch, last = s.network.nodes["ch"], s.network.elements["s" if at_rest else "e"]
        state = s._get_node_state(ch, x, s._last_solve_ctx)
        P, Pt = float(state.P), float(state.Pt)
        s._chamber_face(last, ch, state)
        assert pytest.approx(_side_P(r), rel=1e-12) == state.P
        assert state.Pt == (state.P if at_rest else Pt)
        assert ch.outlet_P(state) == (state.P if at_rest else P)
        if at_rest:
            assert isinstance(last._downstream_node, MergeChamberSide)


def test_a_bore_opened_between_solves_changes_what_it_meets() -> None:
    """The view follows the resolved bore, not the one of an earlier solve."""
    net = _net(0.02, 1.92e5)
    _solve(net)
    net.elements["e"].diameter, net.elements["e"].area = D, A
    again = _solve(net)[1]["s.m_dot"]
    assert again == pytest.approx(_solve(_net("bore", 1.92e5))[1]["s.m_dot"], rel=1e-9)


def test_the_side_pipe_reports_its_own_exit_state() -> None:
    """Its gas moves at the static it meets; the chamber's side is at rest, so
    the pipe's report takes the duct's own exit, as at a boundary."""
    r = _solve(_net("pipe", 2.2e5))[1]
    X = list(cb.species.dry_air())
    P, m = _side_P(r), r["s.m_dot"]
    T = chamber_static_T(P, 500.0, m, A, X)
    M = m / (float(cb.density(T, P, X)) * A) / float(cb.speed_of_sound(T, X))
    assert M > 0.15
    assert r["__element_diag__"]["s"]["mach_out"] == pytest.approx(M, rel=1e-5)


def test_the_start_guess_charges_the_lost_head() -> None:
    """A loss at a side pipe's end starts at the open pipe's flow: a fraction
    loss of next to nothing, and a head loss of none."""
    starts = {}
    for end, correlation in (
        ("none", ConstantHeadLoss(zeta=0.0, area=A)),
        ("fraction", ConstantFractionLoss(xi=1e-9)),
    ):
        net = _net("loss", 2.2e5)
        net.elements["e"].correlation, net.elements["e"].area = correlation, A
        s = NetworkSolver(net)
        x0 = np.asarray(s._build_x0(), dtype=float)
        starts[end] = x0[s.unknown_names.index("s.m_dot")]
        if end == "none":
            assert net.elements["e"]._seed_resistance(2.0, 1e5, 0.1) == pytest.approx(
                1.0 / (2.0 * 2.0 * A * A)
            )
    assert starts["fraction"] == pytest.approx(starts["none"], rel=1e-3)


# --- which static: the tee's control volume and its measurements -------------


def _tee(side_share: float, d_side: float = 0.04, regime: str = "incompressible") -> FlowNetwork:
    """A 90 deg tee of 40 mm main and tail at 1e6 Pa, 0.2 kg/s in all."""
    g = FlowNetwork()
    for name, m in (("main", 1.0 - side_share), ("sup", side_share)):
        g.add_node(MassFlowBoundary(name, m_dot=0.2 * m, Tt=500.0, Y=Y))
    g.add_node(PressureBoundary("out", Pt=1e6, Tt=500.0, Y=Y))
    g.add_node(MomentumChamberNode("ch", main_inlet="mp", regime=regime))
    for eid, a, b, d, length in (
        ("mp", "main", "ch", 0.04, 1e-3),
        ("s", "sup", "ch", d_side, 1e-3),
        ("tail", "ch", "out", 0.04, 1.0),
    ):
        g.add_element(ChannelElement(eid, a, b, length=length, diameter=d, regime=regime))
    return g


@pytest.mark.parametrize("regime", REGIMES)
@pytest.mark.parametrize("d_side", [0.02, 0.04, 0.05])
@pytest.mark.parametrize("share", [0.05, 0.2, 0.55, 0.8, 0.95])
def test_the_side_loss_is_idelchiks_tee(share: float, d_side: float, regime: str) -> None:
    """K = (Pt_side - Pt_out) / q_out = 1 + (w_s / w_c)^2 - 2 (1 - share)^2,
    Idelchik 1966 Eq. 7-1 at 90 deg with A = 1. On the outlet's static K was
    2 (1 - (1 - share)^2) lower, and side streams as wide as the main with more
    than half the flow created flow work: refused at 0.55 to 0.95."""
    _, r = _solve(_tee(share, d_side, regime))
    K = (r["sup.Pt"] - r["ch.Pt"]) / (r["ch.Pt"] - r["ch.P"])
    expected = 1.0 + (share * (0.04 / d_side) ** 2) ** 2 - 2.0 * (1.0 - share) ** 2
    assert pytest.approx(expected, abs=0.02 * max(1.0, abs(expected))) == K
    assert r["__second_law__"]["ch"]["sigma_norm"] > 0.0


@pytest.mark.parametrize(("share", "measured"), [(0.1, -0.49), (0.2, -0.21), (0.4, 0.25)])
def test_the_side_loss_against_gardels_tee(share: float, measured: float) -> None:
    """Gardel & Rechsteiner 1970, 90 deg, sharp edge, equal bores (Fig. 18-27
    curves): within 0.2 up to 40 % side flow, where the outlet's static gives
    -0.99, -0.96 and -0.84. Above that the control volume overstates the loss
    (1.56 against 0.80 at 80 %), as Idelchik's correction A < 1 says."""
    _, r = _solve(_tee(share))
    K = (r["sup.Pt"] - r["ch.Pt"]) / (r["ch.Pt"] - r["ch.P"])
    assert pytest.approx(measured, abs=0.2) == K


def _three_equal_pipes(
    Pt_main: float, Pt_side: float, Pt_out: float = 1.0e5, link: type | None = None
) -> FlowNetwork:
    """40 mm, 0.4 m each; ``link``: that element in place of the side pipe."""
    g = FlowNetwork()
    for name, Pt in (("main", Pt_main), ("sup", Pt_side), ("out", Pt_out)):
        g.add_node(PressureBoundary(name, Pt=Pt, Tt=300.0, Y=Y))
    g.add_node(MomentumChamberNode("ch", main_inlet="mp"))
    for eid, a, b in (("mp", "main", "ch"), ("s", "sup", "ch"), ("tail", "ch", "out")):
        if eid == "s" and link is not None:
            g.add_element(link(eid, a, b))
            continue
        g.add_element(ChannelElement(eid, a, b, length=0.4, diameter=0.04))
    return g


def test_equal_supplies_through_equal_pipes_bring_equal_flows() -> None:
    r = _solve(_three_equal_pipes(1.05e5, 1.05e5))[1]
    assert r["mp.m_dot"] == pytest.approx(r["s.m_dot"], rel=1e-6)
    # The weaker supply brings less; on the outlet's static it pushed the
    # stronger one back (-0.009 and +0.081 kg/s).
    r = _solve(_three_equal_pipes(1.05e5, 1.04e5))[1]
    assert r["mp.m_dot"] > r["s.m_dot"] > 0.0


@pytest.mark.parametrize("regime", REGIMES)
def test_with_the_main_reversed_the_side_meets_the_junctions_core(regime: str) -> None:
    """Feeding both ends, the side stream meets P + rho u^2 of either: one
    pressure, the same from both ends."""
    s, r = _solve(_net("pipe", 3.2e5, regime))
    s.network.nodes["main"].Pt = 1.9e5
    s = NetworkSolver(s.network)
    r = s.solve(timeout=30)
    assert r["__success__"] and r["mp.m_dot"] < -0.05 and r["tail.m_dot"] > 0.05
    A_ch, X = s.network.nodes["ch"].area, list(cb.species.dry_air())
    Tt = s._derived_states["ch"][0]
    d = r["__element_diag__"]
    for P, m in ((r["ch.P"], r["tail.m_dot"]), (d["mp"]["P_out"], r["mp.m_dot"])):
        T = Tt if regime == "incompressible" else chamber_static_T(P, Tt, m, A_ch, X)
        # Incompressible, both densities are at the chamber's P (#588).
        rho = float(cb.density(T, r["ch.P"] if regime == "incompressible" else P, X))
        assert d["s"]["P_out"] == pytest.approx(P + m * m / (rho * A_ch * A_ch), rel=1e-6)


def test_with_the_outlet_reversed_the_side_meets_the_chambers_own_static() -> None:
    """The mirror image: gas in at the outlet and out at the main, so the
    outlet's face is where the streams enter."""
    s, r = _solve(_three_equal_pipes(1.0e5, 1.04e5, 1.05e5))
    assert r["mp.m_dot"] < 0.0 and r["tail.m_dot"] < 0.0 < r["s.m_dot"]
    assert r["__element_diag__"]["s"]["P_out"] == pytest.approx(r["ch.P"], rel=1e-12)
    mirror = _solve(_three_equal_pipes(1.05e5, 1.04e5, 1.0e5))[1]
    assert r["s.m_dot"] == pytest.approx(mirror["s.m_dot"], rel=1e-6)
    assert -r["tail.m_dot"] == pytest.approx(mirror["mp.m_dot"], rel=1e-6)


@pytest.mark.parametrize("link", [LosslessConnectionElement, VortexElement])
def test_a_link_without_a_section_creates_no_flow_work(link: type) -> None:
    """From gas at rest it brings no head: on the outlet's static the chamber
    made its dynamic head from nothing (sigma_norm -0.18, refused)."""
    _, r = _solve(_three_equal_pipes(1.0e5, 1.05e5, link=link))
    assert r["s.m_dot"] > 0.0 and r["__second_law__"]["ch"]["sigma_norm"] > 0.0


def _splitter_net(Pt_vent: float, reference: str | None, auto: bool = True) -> FlowNetwork:
    """60 % of a supply into the merge chamber, 40 % through a pipe to a vent."""
    net = _net("none", 2.1e5)
    net.add_node(PressureBoundary("vent", Pt=Pt_vent, Tt=300.0, Y=Y))
    net.add_node(PlenumNode("pl"))
    net.add_node(PlenumNode("pv"))
    net.add_element(ChannelElement("cs", "sup", "pl", length=0.5, diameter=0.03))
    net.add_element(ChannelElement("cv", "pv", "vent", length=0.5, diameter=0.03))
    FlowSplitter(
        "sp",
        inlet="pl",
        outlets={"ch": 0.6, "pv": 0.4},
        reference=reference,
        auto_reference=auto,
    ).add_to(net)
    return net


@pytest.mark.parametrize("reference", [None, "ch", "pv"])
@pytest.mark.parametrize("Pt_vent", [1.6e5, 1.9e5, 1.98e5, 2.05e5])
def test_a_splitter_ranks_its_outlets_by_the_pressure_they_meet(
    Pt_vent: float, reference: str | None
) -> None:
    """An outlet into a merge chamber meets the side static, not the chamber's
    Pt: ranked by that, no reference was swapped and the solve was refused."""
    _, r = _solve(_splitter_net(Pt_vent, reference))
    need = {"ch": r["__element_diag__"]["sp__ch"]["Pt_out"], "pv": r["pv.P"]}
    if Pt_vent == 1.98e5:
        assert r["ch.Pt"] < need["pv"] < need["ch"]  # between the two
    assert r["__reference_swaps__"]["sp"]["reference"] == max(need, key=need.get)


def test_a_refused_splitter_outlet_names_the_pressure_it_meets() -> None:
    s = NetworkSolver(_splitter_net(1.98e5, "pv", auto=False))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=30)
    assert not r["__success__"]
    need = r["__element_diag__"]["sp__ch"]["Pt_out"]
    hint = s.network.elements["sp__ch"].second_law_hint(r)
    assert f"raised by {need - r['pl.Pt']:.4g} Pa" in hint and "make 'ch' the reference" in hint


@pytest.mark.parametrize("m_side", [None, 2e-3, -2e-3])
def test_the_jacobian_of_a_hole_that_reads_the_crossflow(m_side: float | None) -> None:
    """Its Cd reads the main face from the chamber's own P, its drive the side
    static: two pressures of one node in one row. Sixty holes at 30 deg: their
    impulse in the face, taken at the wrong one of the two, is off by 1e-5."""
    net = _net("none", 2.6e5)
    net.add_element(
        FilmCoolingElement(
            "s", "sup", "ch", hole_diameter=2e-3, holes_per_row=60, lateral_pitch=6e-3,
            wall_thickness=4e-3, hole_cd=HoleCd(exit_crossflow="rowbury_2001"),
        )
    )  # fmt: skip
    s, r = _solve(net)
    x = np.array(r["__x_solution__"], dtype=float)
    if m_side is not None:
        x[s.unknown_names.index("s.m_dot")] = m_side
    J = s._residuals_and_jacobian(x)[1].toarray()
    assert float(np.max(scaled_error(J, fd_jacobian(s, x), x))) < 1e-6


def test_the_second_law_books_the_smallest_stream() -> None:
    """A side stream of 5e-7 kg/s out of 3e-4 was left out of the chamber's
    volume, which then lost mass, and read as sigma_norm -0.03."""

    def solve(Pt: float) -> dict:
        net = _three_equal_pipes(1.0003e5, 1.0002e5)
        net.nodes["main"].Tt = 1500.0
        net.add_node(PressureBoundary("sup2", Pt=Pt, Tt=300.0, Y=Y))
        net.add_element(ChannelElement("s2", "sup2", "ch", length=0.4, diameter=0.01))
        return _solve(net)[1]

    P_side = solve(1.0001e5)["__element_diag__"]["s"]["P_out"]
    sigma = []
    for m in (5e-7, -5e-7):
        Pt = brentq(lambda p, m=m: solve(p)["s2.m_dot"] - m, P_side - 9.0, P_side + 9.0, xtol=1e-5)
        r = solve(Pt)
        assert r["s2.m_dot"] == pytest.approx(m, rel=0.2) and r["s.m_dot"] > 0.0
        assert r["__second_law__"]["ch"]["verdict"] == "pass"
        sigma.append(r["__second_law__"]["ch"]["sigma_norm"])
    assert sigma[0] == pytest.approx(sigma[1], abs=1e-3)


def test_with_no_side_stream_flowing_in_there_is_no_face() -> None:
    """A side stream that only draws meets the chamber's own P, at any main
    flow: the face of a supersonic main has no solution, and a start there
    could not be evaluated."""
    s, r = _solve(_net("pipe", 1.5e5))
    assert r["s.m_dot"] < 0.0
    assert r["__element_diag__"]["s"]["P_out"] == pytest.approx(r["ch.P"], rel=1e-12)
    x = np.array(r["__x_solution__"], dtype=float)
    x[s.unknown_names.index("mp.m_dot")] *= 4.0
    x[s.unknown_names.index("ch.P")] *= 0.7
    assert np.all(np.isfinite(np.asarray(s._residuals(x), dtype=float)))
