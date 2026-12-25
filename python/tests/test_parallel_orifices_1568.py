"""Orifices in parallel between the same two nodes are one plate (#1568).

Each took its own bore over the whole pipe for its ratio: split in four, a hole
between two pipes passed 17 to 42 % less. Idelchik's grids (1966, diagrams
3-17, 3-18) take the holes' total area.
"""

from __future__ import annotations

import math
import warnings

import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    FlowNetwork,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)

D = 0.05
Y_AIR = list(cb.species.dry_air_mass())


def _net(
    areas: list[float],
    before: bool = True,
    behind: bool = True,
    regime: str = "incompressible",
    flip: bool = False,
    dP: float = 5e3,
    **hole: object,
) -> FlowNetwork:
    """Holes of ``areas`` (over the pipe's) in parallel, a pipe before and
    behind; ``flip``: every second one drawn against the flow."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=1e5 + dP, Tt=300.0, Y=Y_AIR))
    g.add_node(PressureBoundary("o", Pt=1e5, Tt=300.0, Y=Y_AIR))
    up, dn = ("q" if before else "a"), ("v" if behind else "o")
    if before:
        g.add_node(PlenumNode("q"))
        g.add_element(ChannelElement("e", "a", "q", length=0.05, diameter=D, regime=regime))
    if behind:
        g.add_node(PlenumNode("v"))
        g.add_element(ChannelElement("t", "v", "o", length=0.05, diameter=D, regime=regime))
    kw: dict = {"Cd": 0.6, "correlation": "fixed", **hole}
    for i, area in enumerate(areas):
        ends = (dn, up) if flip and i % 2 else (up, dn)
        g.add_element(
            OrificeElement(f"x{i}", *ends, diameter=D * math.sqrt(area), regime=regime, **kw)
        )
    return g


def _solve(g: FlowNetwork) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(g).solve()
    assert r["__success__"], r["__message__"]
    return r


def _flow(r: dict) -> float:
    return sum(abs(m) for k, m in r.items() if k.startswith("x") and k.endswith(".m_dot"))


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize(("before", "behind"), [(True, True), (True, False), (False, True)])
@pytest.mark.parametrize("area", [0.32, 0.8])
def test_a_split_hole_passes_what_the_whole_one_does(
    area: float, before: bool, behind: bool, regime: str
) -> None:
    whole = _flow(_solve(_net([area], before, behind, regime)))
    for parts in ([0.5, 0.5], [0.25] * 4, [0.7, 0.2, 0.1]):
        r = _solve(_net([area * p for p in parts], before, behind, regime, flip=True))
        # Equal to the solver's stop (2e-7 kg/s): their parts follow the flows
        # (#1574). Newton steps from there meet within 2e-9.
        assert _flow(r) == pytest.approx(whole, rel=5e-6), parts
        for i, p in enumerate(parts):
            assert abs(r[f"x{i}.m_dot"]) == pytest.approx(p * whole, rel=5e-6)


def test_a_thick_plate_loses_the_grids_entrance_loss() -> None:
    """Diagram 3-18, l/d 0.8, tau 0.42: four holes of 0.15 of a 1 m pipe."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=1.05e5, Tt=300.0, Y=Y_AIR))
    g.add_node(PressureBoundary("o", Pt=1e5, Tt=300.0, Y=Y_AIR))
    g.add_node(PlenumNode("v"))
    reg = "incompressible"
    g.add_element(ChannelElement("t", "v", "o", length=0.05, diameter=1.0, regime=reg))
    d = math.sqrt(0.15)
    for i in range(4):
        kw = {"correlation": "IdelchikThick", "plate_thickness": 0.8 * d, "regime": reg}
        g.add_element(OrificeElement(f"x{i}", "a", "v", diameter=d, **kw))
    r = _solve(g)
    f = 0.6
    w = r["x0.m_dot"] / (cb.density(300.0, 1.05e5, cb.species.dry_air()) * math.pi * d * d / 4.0)
    q = 0.5 * cb.density(300.0, 1.05e5, cb.species.dry_air()) * w * w
    expected = 0.5 + (1.0 - f) ** 2 + 0.42 * (1.0 - f) + 0.02 * 0.8
    assert (1.05e5 - r["v.Pt"]) / q == pytest.approx(expected, abs=0.07)


def test_only_holes_between_the_same_nodes_and_in_a_pipe_are_one_plate() -> None:
    g = _net([0.2, 0.2])
    g.add_node(PressureBoundary("z", Pt=1e5, Tt=300.0, Y=Y_AIR))
    kw = {"Cd": 0.6, "correlation": "fixed", "diameter": 0.03}
    g.add_element(OrificeElement("y", "q", "z", **kw))
    g.add_element(OrificeElement("w", "q", "v", in_pipe=False, **kw))
    g.resolve_all_topology()
    beta = {i: g.elements[i].beta for i in ("x0", "x1", "y", "w")}
    assert beta["x0"] == beta["x1"] == pytest.approx(math.sqrt(0.4), rel=1e-12)
    assert beta["y"] == pytest.approx(0.6, rel=1e-12)
    assert beta["w"] == 0.0


def test_in_a_dead_end_they_carry_nothing() -> None:
    """Each is a dead end to the other, so the pipe looked in line with the
    plate, which may be wider than it: refused as a beta above 1."""
    h = FlowNetwork()
    h.add_node(PressureBoundary("a", Pt=1.05e5, Tt=300.0, Y=Y_AIR))
    h.add_node(PressureBoundary("o", Pt=1e5, Tt=300.0, Y=Y_AIR))
    h.add_node(PlenumNode("q"))
    h.add_node(PlenumNode("v"))
    h.add_element(ChannelElement("e", "a", "q", length=0.05, diameter=D))
    h.add_element(ChannelElement("by", "a", "o", length=0.05, diameter=0.02))
    kw = {"Cd": 0.6, "correlation": "fixed", "diameter": D * math.sqrt(0.6)}
    h.add_element(OrificeElement("x0", "q", "v", **kw))
    h.add_element(OrificeElement("x1", "v", "q", **kw))
    r = _solve(h)
    assert abs(r["x0.m_dot"]) < 1e-9


def test_a_users_subclass_is_a_hole_of_the_plate() -> None:
    class Mine(OrificeElement):
        pass

    g = _net([0.35])
    kw = {"Cd": 0.6, "correlation": "fixed", "regime": "incompressible"}
    g.add_element(Mine("x1", "q", "v", diameter=D * math.sqrt(0.05), **kw))
    assert _flow(_solve(g)) == pytest.approx(_flow(_solve(_net([0.4]))), rel=1e-7)


def test_above_the_limit_the_plate_passes_less_than_a_hole_in_line() -> None:
    ratio = {a: _flow(_solve(_net([a / 2] * 2))) / _flow(_solve(_net([a]))) for a in (0.81, 0.99)}
    assert ratio[0.81] == pytest.approx(1.0, abs=1e-6)
    assert 0.90 < ratio[0.99] < 0.92
    m = [_flow(_solve(_net([a / 2] * 2))) for a in (0.7, 0.81, 0.9, 1.0, 1.2, 2.0)]
    assert m == sorted(m)


def test_a_norm_plate_has_one_hole() -> None:
    kw = {"correlation": "ReaderHarrisGallagher", "Cd": None}
    one, four = (_solve(_net(a, **kw)) for a in ([0.4], [0.1] * 4))
    assert one["x0.Cd_in_range"] == 1.0 and four["x0.Cd_in_range"] == 0.0
    # Only the size and Re terms of its Cd differ.
    assert _flow(four) == pytest.approx(_flow(one), rel=0.015)


def test_a_neighbour_resized_between_two_solves_counts_at_once() -> None:
    g = _net([0.2, 0.2])
    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s.solve()
        g.elements["x1"].diameter = D * math.sqrt(0.4)
        r = s.solve()
    assert _flow(r) == pytest.approx(_flow(_solve(_net([0.2, 0.4]))), rel=1e-9)
    g.elements["x1"].diameter = 0.0  # closed: the other is alone
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve()
    assert r["x0.m_dot"] == pytest.approx(_solve(_net([0.2]))["x0.m_dot"], rel=1e-9)
