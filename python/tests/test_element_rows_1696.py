"""Every element's equations and slopes at a solution, for a caller (#1696)."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    ConvectiveSurface,
    FlowNetwork,
    HeatLoss,
    LosslessConnectionElement,
    MassFlowBoundary,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    ThermalWall,
    WallLayer,
)

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "stress"))
from networks import FAMILIES  # noqa: E402

_AIR = cb.species.dry_air_mass()


def _pipe(Pt: float, *, heated: bool = False, orifice: bool = True) -> FlowNetwork:
    """A duct from ``Pt`` into a plenum, and an orifice from there into 1 bar."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=Pt, Tt=400.0, Y=_AIR))
    g.add_node(PressureBoundary("b", Pt=1.0e5, Tt=400.0, Y=_AIR))
    g.add_node(PlenumNode("p"))
    surface = ConvectiveSurface(area=0.0314)
    g.add_element(ChannelElement("d", "a", "p", length=0.5, diameter=0.02, surface=surface))
    g.add_element(
        OrificeElement("o", "p", "b", diameter=0.015, Cd=0.7, correlation="fixed")
        if orifice
        else LosslessConnectionElement("o", "p", "b")
    )
    if heated:
        loss = HeatLoss(T_ext=1200.0, h=500.0)
        g.add_wall(ThermalWall("w", "d", None, side_b=loss, layers=[WallLayer(1e-3, 20.0)]))
    return g


def _family(name: str, seed: int, h: float) -> FlowNetwork:
    g = FAMILIES[name](seed)[0]
    supply = next(n for n in g.nodes.values() if isinstance(n, PressureBoundary))
    supply.Pt *= 1.0 + h
    return g


_CASES = {
    "duct and orifice": lambda h: _pipe(1.2e5 * (1.0 + h)),
    "heated duct": lambda h: _pipe(1.2e5 * (1.0 + h), heated=True),
    "choked duct": lambda h: _pipe(4.0e5 * (1.0 + h), orifice=False),
    "heated choked duct": lambda h: _pipe(4.0e5 * (1.0 + h), heated=True, orifice=False),
    "side streams": lambda h: _family("bleed_station", 1, h),
    "array": lambda h: _family("impingement", 0, h),
    "merge chamber": lambda h: _family("merge_chamber", 0, h),
    "tee": lambda h: _family("tee3", 0, h),
    "splitter": lambda h: _family("splitter", 1, h),
}


@pytest.mark.parametrize("case", _CASES)
def test_the_rows_give_the_change_between_two_solutions(case: str) -> None:
    """A little more and a little less supply pressure: each row's slopes times
    the changes of what they belong to add up to nothing."""
    solver = NetworkSolver(_CASES[case](0.0))
    at = solver.solve(timeout=30.0)
    assert at["__success__"], at["__message__"]
    rows = solver.element_rows(at)
    assert set(rows) == set(solver.network.elements)
    h = 3e-5
    up, down = (
        NetworkSolver(_CASES[case](s * h)).solve(x0=at["__x_solution__"]) for s in (1.0, -1.0)
    )
    assert up["__success__"] and down["__success__"]
    for eid, element_rows in rows.items():
        for row in element_rows:
            assert row.kind in ("p", "mdot")
            parts = [d * (float(up[n]) - float(down[n])) for n, d in row.slopes.items()]
            size = max(map(abs, parts))
            floor = 1e-3 if row.kind == "p" else 1e-9
            assert abs(sum(parts)) <= 2e-3 * size + floor, (eid, row.kind, row.slopes)


def test_what_an_element_does_not_own_is_named() -> None:
    """A station's row reads its neighbour's flow: no two-port."""
    solver = NetworkSolver(_family("bleed_station", 1, 0.0))
    (row,) = solver.element_rows(solver.solve())["s0"]
    assert row.others == ("s1.m_dot",)
    solver = NetworkSolver(_pipe(1.2e5))
    rows = solver.element_rows(solver.solve())
    assert all(not r.others for element in rows.values() for r in element)


def test_an_orifices_slopes_are_its_law() -> None:
    """At low speed m^2 goes as rho dP: d(dP)/dm = 2 dP / m."""
    solver = NetworkSolver(_pipe(1.002e5))
    r = solver.solve()
    (row,) = solver.element_rows(r)["o"]
    by_flow = row.slopes["o.m_dot"] / row.slopes["p.P"]
    assert -by_flow == pytest.approx(2.0 * (r["p.P"] - 1.0e5) / r["o.m_dot"], rel=3e-3)


def test_another_networks_result_is_refused() -> None:
    a, b = NetworkSolver(_pipe(1.2e5)), NetworkSolver(_family("bleed_station", 1, 0.0))
    b.solve()
    with pytest.raises(ValueError, match="not a result of this solver"):
        b.element_rows(a.solve())


def test_a_flow_boundarys_own_pressure_keeps_its_name() -> None:
    g = _pipe(1.2e5)
    g.nodes["a"] = MassFlowBoundary("a", m_dot=0.02, Tt=400.0, Y=_AIR)
    solver = NetworkSolver(g)
    r = solver.solve()
    (row,) = solver.element_rows(r)["d"]
    assert all(n in r for n in row.slopes)
