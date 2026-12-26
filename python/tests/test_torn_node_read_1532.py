"""Every reader of a torn node takes its unknown, whatever the order (#1532).

A recirculation's tear has its Tt as an unknown of the solver. A node behind
it read that unknown where the propagation order put it first, and the Tt just
derived where the order put the tear first. The order follows the signs of the
flows, so the reversal of an unrelated element changed a node's gas: 412 K for
519 K at the issue's point. At a solution the two are equal.
"""

from __future__ import annotations

import random
from collections.abc import Callable

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian, scaled_error

import combaero as cb
from combaero.network import (
    ChannelElement,
    CombustorNode,
    CompressorElement,
    ConstantHeadLoss,
    CrossflowSegmentElement,
    EnergyBoundary,
    FilmCoolingElement,
    FlowNetwork,
    HoleCd,
    LosslessConnectionElement,
    MassFlowBoundary,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    PressureLossElement,
)
from combaero.network._eval_context import EvalContext

Y_AIR = cb.species.dry_air_mass()


def _net(links: list[tuple[str, str]]) -> FlowNetwork:
    g = FlowNetwork()
    g.add_node(MassFlowBoundary("S", m_dot=0.02, Tt=260.0, Y=Y_AIR))
    g.add_node(PressureBoundary("B", Pt=2e5, Tt=800.0, Y=Y_AIR))
    for p in sorted({n for link in links for n in link} - {"S", "B"}):
        g.add_node(PlenumNode(p))
    for name, (a, b) in zip("abcdefghijkl", links, strict=False):
        g.add_element(OrificeElement(name, a, b, Cd=0.6, diameter=0.02, correlation="fixed"))
    return g


ISSUE = [("S", "P1"), ("P1", "P2"), ("P2", "S"), ("P1", "B"), ("S", "P3"), ("P3", "B")]
FLOWS = {"a": 0.0164, "b": 0.0174, "c": -0.0102, "d": -0.0471, "f": -0.02}


def _at(s: NetworkSolver, flows: dict[str, float], tear: float) -> np.ndarray:
    x = np.array(s._build_x0())
    for name, m in flows.items():
        x[s._name_to_index[f"{name}.m_dot"]] = m
    for i in s._tear_index.values():
        x[i] = tear
    return x


def _gas(s: NetworkSolver, x: np.ndarray) -> dict[str, float]:
    ctx = EvalContext()
    s._propagate_states(x, with_relay=False, ctx=ctx)
    assert ctx.propagation_settled
    return {n: float(d.Tt) for n, d in ctx.nodes.items()}


def test_an_unrelated_reversal_leaves_the_gas_alone() -> None:
    s = NetworkSolver(_net(ISSUE))
    s._build_x0()
    assert list(s._tear_index) == ["P1"]
    forward, back = (_gas(s, _at(s, {**FLOWS, "e": e}, 500.0)) for e in (1e-9, -1e-9))
    assert forward["P2"] == pytest.approx(412.1, abs=0.1)
    assert back == pytest.approx(forward, abs=1e-4)


# A reader outside the tear's cycle, and one that a cycle through a pressure
# boundary put ahead of the tear: found by crossing every flow of random
# networks through zero.
@pytest.mark.parametrize(
    ("links", "flows", "crossing"),
    [
        (
            [
                ("S", "P0"),
                ("P4", "B"),
                ("P3", "B"),
                ("P1", "P2"),
                ("P2", "S"),
                ("B", "P1"),
                ("S", "P3"),
                ("P3", "P2"),
            ],
            {
                "a": 0.0469,
                "b": -0.0207,
                "d": -0.0376,
                "e": -0.0456,
                "f": -0.0492,
                "g": 0.01,
                "h": 0.0061,
            },
            "c",
        ),
        (
            [
                ("S", "P0"),
                ("P4", "B"),
                ("P4", "P0"),
                ("P0", "P4"),
                ("B", "P3"),
                ("P3", "P2"),
                ("P3", "P0"),
                ("S", "P4"),
                ("B", "P1"),
                ("P4", "P3"),
            ],
            {
                "a": -0.0023,
                "b": 0.008,
                "c": -0.0495,
                "d": -0.0095,
                "e": -0.0383,
                "f": -0.0286,
                "g": -0.0251,
                "i": -0.0442,
                "j": -0.0436,
            },
            "h",
        ),
    ],
    ids=["through a boundary", "outside the cycle"],
)
def test_from_outside_the_cycle_too(
    links: list[tuple[str, str]], flows: dict[str, float], crossing: str
) -> None:
    s = NetworkSolver(_net(links))
    s._build_x0()
    assert s._tear_index
    forward, back = (_gas(s, _at(s, {**flows, crossing: e}, 626.0)) for e in (1e-9, -1e-9))
    assert back == pytest.approx(forward, abs=1e-3)


def _scaled(s: NetworkSolver, x: np.ndarray) -> float:
    _, J = s._residuals_and_jacobian(x)
    return float(np.max(scaled_error(J.toarray(), fd_jacobian(s, x), x)))


def test_the_slopes_are_those_of_what_is_read() -> None:
    """The tear's unknown carries the reader's whole slope in Tt, on both
    sides of the crossing."""
    r = random.Random(1532)
    s = NetworkSolver(_net(ISSUE))
    s._build_x0()
    for _ in range(12):
        flows = {n: r.choice((-1, 1)) * r.uniform(0.005, 0.05) for n in "abcdef"}
        x = _at(s, flows, r.uniform(300.0, 700.0))
        for i, name in enumerate(s.unknown_names):
            if name.endswith((".P", ".Pt")):
                x[i] = 2e5 * r.uniform(0.95, 1.05)
        assert _scaled(s, x) < 1e-6


# What reads a stream itself, not only the node it ends in: each names its
# slope in the stream's Tt, and took the node's own where it was the unknown's.


def _orifice(g: FlowNetwork, name: str, a: str, b: str, d: float, **kw: float) -> None:
    g.add_element(OrificeElement(name, a, b, Cd=0.7, diameter=d, correlation="fixed", **kw))


def _loop(gas: list[float] | None = None) -> FlowNetwork:
    """P, fed from src, with a heated recirculation through zL: P is the tear.
    ``gas``: a second source's composition, into the loop."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("src", Pt=3e5, Tt=600.0, Y=Y_AIR))
    g.add_node(PlenumNode("P"))
    g.add_node(PlenumNode("zL"))
    _orifice(g, "e0", "src", "P", 0.03)
    g.add_element(CompressorElement("mach", "P", "zL", pressure_ratio=1.05, eta_is=0.8))
    _orifice(g, "rec", "zL", "P", 0.02)
    g.nodes["zL"].add_energy_boundary(EnergyBoundary("q", Q=5e3))
    if gas is not None:
        g.add_node(MassFlowBoundary("second", m_dot=0.02, Tt=350.0, Y=gas))
        g.add_element(LosslessConnectionElement("l2", "second", "zL"))
    return g


def _out(g: FlowNetwork, node: str, Pt: float, d: float) -> FlowNetwork:
    g.add_node(PressureBoundary("out", Pt=Pt, Tt=300.0, Y=Y_AIR))
    _orifice(g, "o", node, "out", d)
    return g


def _feed(g: FlowNetwork, name: str, a: str, b: str, machine: bool) -> None:
    """a -> b by a duct, or straight from a compressor."""
    if machine:
        g.add_element(CompressorElement(name, a, b, pressure_ratio=1.3, eta_is=0.8))
    else:
        g.add_element(ChannelElement(name, a, b, length=0.1, diameter=0.039))


def _loss_on_theta(
    back: bool = False, machine: bool = False, gas: list[float] | None = None
) -> FlowNetwork:
    """A loss whose reference is the unburned temperature of a burner behind
    the tear; ``back``: with the burner in the loop."""
    g = _loop(gas)
    g.add_node(CombustorNode("cmb", method="complete"))
    fuel = cb.species.pure_species("CH4")
    g.add_node(MassFlowBoundary("fuel", m_dot=0.004, Tt=300.0, Y=fuel))
    _orifice(g, "f", "fuel", "cmb", 0.01)
    _feed(g, "p", "P", "cmb", machine)
    g.add_node(PlenumNode("dn"))
    loss = ConstantHeadLoss(zeta=2.0, area=1.5e-3)
    g.add_element(PressureLossElement("loss", "cmb", "dn", correlation=loss, area=1.5e-3))
    if back:
        _orifice(g, "egr", "dn", "P", 0.005)
    return _out(g, "dn", 1.6e5, 0.04)


def _merge(torn: str, hole: bool = False, machine: bool = False) -> FlowNetwork:
    """A merge chamber, its main or its side stream from the tear."""
    g = _loop()
    cold = 3.1e5 if hole else 4.2e5 if machine else 2.95e5
    g.add_node(PressureBoundary("cold", Pt=cold, Tt=300.0, Y=Y_AIR))
    g.add_node(MomentumChamberNode("mc", main_inlet="main", area=1.2e-3 if machine else None))
    main, side = ("P", "cold") if torn == "main" else ("cold", "P")
    _feed(g, "main", main, "mc", machine)
    if hole:
        crossflow = HoleCd(exit_crossflow="rowbury_2001")
        g.add_element(
            FilmCoolingElement(
                "side",
                side,
                "mc",
                hole_diameter=0.003,
                holes_per_row=10,
                lateral_pitch=0.009,
                wall_thickness=0.006,
                hole_cd=crossflow,
                angle_deg=35.0,
            )
        )
    else:
        _orifice(g, "side", side, "mc", 0.012, injection_angle_deg=30.0)
    return _out(g, "mc", 2.2e5, 0.03)


def _station() -> FlowNetwork:
    """An inclined jet from the tear into a crossflow station."""
    g = _loop()
    g.add_node(PressureBoundary("res", Pt=2.75e5, Tt=300.0, Y=Y_AIR))
    g.add_node(PlenumNode("b1"))
    g.add_node(PressureBoundary("ex", Pt=2.6e5, Tt=300.0, Y=Y_AIR))
    duct = {"length": 0.02, "area": 2e-3}
    g.add_element(
        CrossflowSegmentElement("s0", "res", "b1", **duct, entry_K=0.5, to_kappa=0.0, next_seg="s1")
    )
    g.add_element(CrossflowSegmentElement("s1", "b1", "ex", **duct, from_kappa=0.0, prev_seg="s0"))
    _orifice(g, "h1", "P", "b1", 0.02, injection_angle_deg=30.0)
    return g


@pytest.mark.parametrize(
    "build",
    [
        _loss_on_theta,
        lambda: _loss_on_theta(back=True),
        lambda: _merge("main"),
        lambda: _merge("side"),
        lambda: _merge("main", hole=True),
        _station,
        lambda: _loss_on_theta(machine=True),
        lambda: _merge("main", machine=True),
        lambda: _loss_on_theta(machine=True, gas=list(cb.species.pure_species("CO2"))),
    ],
    ids=[
        "theta",
        "theta in the loop",
        "main stream",
        "side jet",
        "film hole",
        "station",
        "theta behind a compressor",
        "main stream from a compressor",
        "a second gas through a compressor",
    ],
)
def test_the_slopes_of_what_keeps_the_stream(build: Callable[[], FlowNetwork]) -> None:
    s = NetworkSolver(build())
    r = s.solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    assert "P" in s._tear_index
    assert _scaled(s, np.array(r["__x_solution__"])) < 1e-6


@pytest.mark.parametrize("merge", [False, True], ids=["plenum", "merge chamber"])
def test_the_slopes_in_the_loops_composition(merge: bool) -> None:
    """A second gas in the loop, mixed again behind the tear: the reader takes
    the tear's Y as derived, whose slopes are the pass's own."""
    g = _loop(gas=list(cb.species.pure_species("CO2")))
    g.add_node(MomentumChamberNode("D", main_inlet="pd") if merge else PlenumNode("D"))
    g.add_node(PressureBoundary("side", Pt=2.9e5, Tt=300.0, Y=Y_AIR))
    g.add_element(ChannelElement("pd", "P", "D", length=0.1, diameter=0.039))
    _orifice(g, "sd", "side", "D", 0.015)
    s = NetworkSolver(_out(g, "D", 1.6e5, 0.03))
    r = s.solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    assert s._topological_order.index("P") < s._topological_order.index("D")
    x = np.array(r["__x_solution__"])
    assert _scaled(s, x) < 1e-6
    rng = np.random.default_rng(1532)
    for _ in range(4):
        assert _scaled(s, x * rng.uniform(0.98, 1.02, len(x))) < 1e-6


def test_the_slope_in_the_tears_pressure() -> None:
    """A rich equilibrium burner's Tt moves with its pressure, which is mixed
    from those of its streams, the tear's among them."""
    g = _loop()
    g.nodes["src"].Tt = 900.0
    g.add_node(CombustorNode("cmb", method="equilibrium"))
    fuel = cb.species.pure_species("CH4")
    g.add_node(MassFlowBoundary("fuel", m_dot=0.04, Tt=300.0, Y=fuel))
    _orifice(g, "f", "fuel", "cmb", 0.01)
    _orifice(g, "p", "P", "cmb", 0.03)
    s = NetworkSolver(_out(g, "cmb", 1.59e5, 0.04))
    r = s.solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    x = np.array(r["__x_solution__"])
    column = s._name_to_index["P.Pt"]
    assert abs(s._propagate_states(x)["cmb"][column]["T"]) > 1e-5  # [K/Pa]
    assert _scaled(s, x) < 1e-5
