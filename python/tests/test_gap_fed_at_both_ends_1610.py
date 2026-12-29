"""An impingement gap whose two ends both stand above the supply (#1610).

A cold start sends both ends' gas inwards, to a meeting place that exists in a
narrow band of end pressures only. Outside it one flow, from the higher end,
runs the whole gap, and the solve stalled for its whole time limit on the way
to a root that was not there.
"""

from __future__ import annotations

import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    FlowNetwork,
    HoleCd,
    ImpingementArray,
    NetworkSolver,
    PlenumNode,
    PressureBoundary,
)

_AIR = cb.species.dry_air_mass()


def _array(near: float, far: float, ducts: bool = False) -> FlowNetwork:
    """The issue's array: eight rows of 1 mm holes, supply 1 bar and 300 K,
    1700 K gas beyond the exit; ``ducts``: each end behind one."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("supply", Pt=1.0e5, Tt=300.0, Y=_AIR))
    ends = {"near": (near, 300.0), "far": (far, 1700.0)}
    for n, (P, T) in ends.items():
        g.add_node(PressureBoundary(n, Pt=P, Tt=T, Y=_AIR))
        if ducts:
            g.add_node(PlenumNode(f"{n}_p"))
            ways = (n, f"{n}_p") if n == "near" else (f"{n}_p", n)
            g.add_element(ChannelElement(f"{n}_d", *ways, length=0.1, diameter=0.05))
    if ducts:
        g.add_node(PlenumNode("s_p"))
        g.add_element(ChannelElement("s_d", "supply", "s_p", length=0.1, diameter=0.05))
    a = ImpingementArray(
        "ia", n_rows=8, d_jet=1e-3, xn_d=10.0, yn_d=4.0, z_d=1.5, span=0.048, plate_thickness=2e-3,
        hole_cd=HoleCd(correlation="fixed", Cd=0.7, exit_crossflow="none"),
    )  # fmt: skip
    tail = "_p" if ducts else ""
    a.add_to(g, "s_p" if ducts else "supply", f"far{tail}", bypass=f"near{tail}")
    return g


def _gap(r: dict) -> list[float]:
    return [r[f"ia__x{i}.m_dot"] for i in range(9)]


@pytest.mark.parametrize("ducts", [False, True])
@pytest.mark.parametrize("near", [1.20e5, 1.235e5, 1.27e5, 1.30e5])
def test_one_flow_runs_the_whole_gap(near: float, ducts: bool) -> None:
    """From the higher end to the lower one, found within seconds."""
    g = _array(near, 1.22e5, ducts)
    r = NetworkSolver(g).solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    assert not r["__second_law_failures__"]
    forward = near > 1.22e5
    assert all((m > 0.0) == forward for m in _gap(r))
    # The rows draw, and the ends have their own pressures again.
    assert all(r[f"ia__p{i}.m_dot"] < 0.0 for i in range(1, 9))
    assert (g.nodes["near"].Pt, g.nodes["far"].Pt) == (near, 1.22e5)
    assert "gaps fed at both ends" in r["__message__"]


def test_equal_ends_meet_half_way() -> None:
    g = _array(1.02e5, 1.02e5)
    g.nodes["far"].Tt = 300.0
    r = NetworkSolver(g).solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    gap = _gap(r)
    assert gap[0] > 0.0 > gap[-1]
    assert gap[0] == pytest.approx(-gap[-1], rel=0.15)  # unlike end pieces


def test_which_ends_are_climbed() -> None:
    """The lower of two ends above the supply; none where an end is below it,
    or where more than one way leads to a pressure."""

    def low(g: FlowNetwork) -> dict[str, float]:
        return NetworkSolver(g)._low_gap_ends()  # noqa: SLF001

    assert low(_array(1.20e5, 1.22e5)) == {"near": 1.0e5}
    assert low(_array(1.25e5, 1.22e5, ducts=True)) == {"far": 1.0e5}
    assert low(_array(0.99e5, 1.22e5)) == {}
    assert low(_array(1.22e5, 1.22e5)) == {}
    g = _array(1.25e5, 1.22e5, ducts=True)
    g.add_node(PressureBoundary("other", Pt=1.3e5, Tt=300.0, Y=_AIR))
    g.add_element(ChannelElement("o_d", "other", "far_p", length=0.1, diameter=0.02))
    assert low(g) == {}


def test_a_climb_that_does_not_arrive_leaves_the_cold_start(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Its failure is not the solve's, and the boundary has its pressure back."""
    g = _array(1.10e5, 1.01e5)
    s = NetworkSolver(g)
    inner, tried = s.solve, []

    def solve(**kw: object) -> dict:
        if getattr(s, "_in_gap_climb", False):
            tried.append(g.nodes["far"].Pt)
            return {"__success__": False, "__message__": "no"}
        return inner(**kw)

    monkeypatch.setattr(s, "solve", solve)
    r = s.solve(timeout=30.0)
    assert tried == [1.0e5]
    assert g.nodes["far"].Pt == 1.01e5
    assert "gaps fed at both ends" not in str(r["__message__"])


@pytest.mark.parametrize("near", [1.20e5, 1.21e5])
def test_each_step_starts_along_the_last_two(near: float, monkeypatch: pytest.MonkeyPatch) -> None:
    """Behind a duct. From the last solution as it stands the plenum was below
    the raised boundary, the first step inwards, and most steps failed."""
    g = _array(near, 1.22e5, ducts=True)
    s = NetworkSolver(g)
    inner, tried = s.solve, []

    def solve(**kw: object) -> dict:
        r = inner(**kw)
        if getattr(s, "_in_gap_climb", False):
            tried.append((g.nodes["near"].Pt, r["__success__"]))
        return r

    monkeypatch.setattr(s, "solve", solve)
    assert s.solve(timeout=30.0)["__success__"]
    assert tried == [(1.0e5, True), (pytest.approx(0.5 * (1.0e5 + near)), True), (near, True)]
