"""#1634: the start guess charged every segment of a duct-fed liner a velocity
head, so one of 15 stations started at an eighth of its duct flow and did not
solve once little of the drive was left along the duct."""

from __future__ import annotations

import pytest

import combaero as cb
from combaero.network import (
    EffusionLiner,
    FlowNetwork,
    ImpingementArray,
    LosslessConnectionElement,
    MassFlowBoundary,
    MomentumChamberNode,
    NetworkSolver,
    PressureBoundary,
)

_AIR = list(cb.species.dry_air_mass())
_P = 101325.0
_D, _PITCH, _WIDTH = 5e-4, 2.92e-3, 20 * 3.37e-3
_DUCT = 10.0 * _D * _WIDTH


def _liner(n: int, P_out: float, chained: bool) -> FlowNetwork:
    """One hole row per station, 333 K coolant at 8.1 kPa over 1133 K gas; the
    duct's outlet at ``P_out`` over it. A gas chamber per station, each fed by
    the one before or by its own inlet."""
    A_hot = 20.0 * _D * _WIDTH
    g = FlowNetwork()
    g.add_node(PressureBoundary("cold", Pt=_P + 8100.0, Tt=333.0, Y=_AIR))
    g.add_node(PressureBoundary("cold_out", Pt=_P + P_out, Tt=333.0, Y=_AIR))
    for i in range(n):
        g.add_node(MomentumChamberNode(f"ch{i}", area=A_hot, Dh=0.02, main_inlet=f"feed{i}"))
        if i == 0 or not chained:
            g.add_node(MassFlowBoundary(f"hot{i}", m_dot=17.0 * A_hot, Tt=1133.0, Y=_AIR))
            g.add_element(LosslessConnectionElement(f"feed{i}", f"hot{i}", f"ch{i}"))
        else:
            g.add_element(LosslessConnectionElement(f"feed{i}", f"ch{i - 1}", f"ch{i}"))
        if i == n - 1 or not chained:
            g.add_node(PressureBoundary(f"out{i}", Pt=_P, Tt=1133.0, Y=_AIR))
            g.add_element(LosslessConnectionElement(f"tail{i}", f"ch{i}", f"out{i}"))
    EffusionLiner(
        "ln",
        n_segments=n,
        length=n * _PITCH,
        width=_WIDTH,
        duct_height=_DUCT / _WIDTH,
        hole_diameter=_D,
        wall_thickness=8e-4,
        pitch_x=_PITCH,
        pitch_y=3.37e-3,
        angle_deg=30.0,
        entry_K=0.0,
    ).add_to(g, "cold", "cold_out", [f"ch{i}" for i in range(n)])
    return g


@pytest.mark.parametrize(
    ("n", "P_out", "chained"),
    [(10, 7900.0, False), (15, 7290.0, False), (15, 7900.0, False), (15, 7900.0, True)],
)
def test_a_long_liner_solves_from_the_cold_start(n: int, P_out: float, chained: bool) -> None:
    solver = NetworkSolver(_liner(n, P_out, chained))
    x0 = solver._build_x0()
    start = dict(zip(solver.unknown_names, x0, strict=True))
    r = solver.solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    # A quarter to a third of it; an eighth before, for 15 stations.
    assert 0.2 * r["ln__s0.m_dot"] < start["ln__s0.m_dot"] < r["ln__s0.m_dot"]


def test_the_start_guess_charges_a_bleeding_duct_one_head() -> None:
    n = 15
    g = _liner(n, 7900.0, True)
    g.resolve_all_topology()
    segments = [g.elements[f"ln__s{i}"] for i in range(n + 1)]
    # At the end it leaves by, whichever way it runs (#1652).
    assert [s._seed_exit_head() for s in segments] == [False] * n + [True]
    assert [s._seed_exit_head(False) for s in segments] == [True] + [False] * n
    head = 1.0 / (2.0 * 1.1 * _DUCT**2)
    along = [s._seed_resistance(1.1, 1e5, 0.01) for s in segments]
    back = [s._seed_reverse_resistance(1.1, 1e5, 0.01) for s in segments]
    assert head < sum(along) < 2.0 * head
    assert sum(back) == pytest.approx(sum(along), rel=1e-12)


def test_an_impingement_gap_pays_for_what_joins_it() -> None:
    """Its jets are brought up to speed at every row, so it has no fixed head at
    an end: two for each row's gas, less what arrives moving (#1684)."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("supply", Pt=1.03e5, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("exit", Pt=1.0e5, Tt=300.0, Y=_AIR))
    ImpingementArray(
        "ia", n_rows=5, d_jet=2.54e-3, xn_d=5.0, yn_d=4.0, z_d=2.0, span=0.12, plate_thickness=2e-3
    ).add_to(g, "supply", "exit")
    g.resolve_all_topology()
    gap = [g.elements[f"ia__x{i}"] for i in range(1, 6)]
    assert not any(x._seed_exit_head() or x._seed_exit_head(False) for x in gap)
    before = [None, *(x.id for x in gap[:-1])]
    assert [x._seed_heads(True) for x in gap] == [(2.0, b) for b in before]
    # Against it, the last one draws from the exit at rest.
    after = [(2.0, x.id) for x in gap[1:]]
    assert [x._seed_heads(False) for x in gap] == [*after, (1.0, None)]
