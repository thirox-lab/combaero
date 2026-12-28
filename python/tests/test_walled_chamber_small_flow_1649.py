"""A walled momentum chamber at small flows (#1649).

A wall between a node and a stream is read before the node's own Tt is
derived, so a pass takes the last pass's. Where the wall can move far more
heat than the node's trickle carries, that gives a Tt far below 0 K on the
way (-60,000 K at 1e-5 kg/s and 0.05 m^2), which the loop's Newton steps
correct. A combustor got there; a momentum chamber's own closure refused the
value first, and every network with one failed at its starting point. Such a
loop now starts again from the gas each node holds without the walls' heat.
"""

from __future__ import annotations

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian
from test_wall_heat_stagnant_node_1644 import _at, _net, _node, _states

import combaero as cb
from combaero.network import (
    EnergyBoundary,
    FlowNetwork,
    NetworkSolver,
    OrificeElement,
    PressureBoundary,
    ThermalWall,
    WallLayer,
)
from combaero.network._eval_context import EvalContext
from combaero.network._lagged_loop import LaggedLoop

_AIR = list(cb.species.dry_air_mass())
_X = list(cb.mass_to_mole(_AIR))


def _walled(kind: str, area: float = 0.05, P_out: float = 2e5) -> NetworkSolver:
    g = _net(kind, P_out)
    g.walls["w"].contact_area = area
    return NetworkSolver(g)


@pytest.mark.parametrize("relay", [False, True])
@pytest.mark.parametrize("area", [0.05, 5e-3, 5e-4])
def test_a_chamber_is_at_the_combustors_temperature(area: float, relay: bool) -> None:
    """Without fuel the two mix alike; the chamber raised from 1e-7 to 1e-4
    kg/s at 0.05 m^2."""
    for m in (1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2):
        T = []
        for kind in ("combustor", "chamber"):
            s = _walled(kind, area)
            ctx = EvalContext()
            x = _at(s, {"in": m, "ex": m, "c1": 0.01, "c2": 0.01})
            s._propagate_states(x, with_relay=relay, ctx=ctx)  # noqa: SLF001
            assert ctx.propagation_settled
            T.append(float(ctx.nodes["k"].Tt))
        assert 500.0 < T[1] < 1000.0
        assert T[1] == pytest.approx(T[0], rel=2e-3), m


@pytest.mark.parametrize("P_out", [201990.0, 201999.0, 201999.9, 201999.99])
def test_the_issues_networks_solve(P_out: float) -> None:
    r = {}
    for kind in ("combustor", "chamber"):
        r[kind] = _walled(kind, P_out=P_out).solve(timeout=30)
        assert r[kind]["__success__"], r[kind]["__message__"]
    m = r["chamber"]["in.m_dot"]
    assert 5e-6 < m < 2e-4
    assert r["chamber"]["k.Tt"] == pytest.approx(r["combustor"]["k.Tt"], rel=1e-4)
    lost = m * (cb.h_mass(1000.0, _X) - cb.h_mass(r["chamber"]["k.Tt"], _X))
    assert r["chamber"]["w.Q"] == pytest.approx(lost, rel=1e-6)


@pytest.mark.parametrize("m", [1e-6, 1e-5, 1e-4])
def test_its_slopes_with_the_flow_are_exact(m: float) -> None:
    s = _walled("chamber")
    flows = {"in": m, "ex": m, "c1": 0.01, "c2": 0.01}
    x = _at(s, flows)
    J = s._residuals_and_jacobian(x)[1].toarray()  # noqa: SLF001
    fd = np.asarray(fd_jacobian(s, x))
    scale = np.maximum(np.abs(x), 1e-12)
    err = np.abs(J - fd) * scale / np.max(np.abs(fd) * scale, axis=1)[:, None]
    assert np.max(err) < 1e-6
    h = 1e-4 * m
    up, dn = (
        _states(s, _at(s, {**flows, "in": m + d, "ex": m + d}))["k"] for d in (h, -h)
    )  # fmt: skip
    assert (up - dn) / (2.0 * h) > 1e4  # K per kg/s: the range is not flat


def test_heat_no_gas_can_give_is_still_refused() -> None:
    """A fixed heat that takes more than the stream holds has no state above
    0 K: that one is final, and the point is refused as before."""
    g = _net("chamber", 2.0e5)
    g.nodes["k"].add_energy_boundary(EnergyBoundary("eb", Q=-5000.0))
    s = NetworkSolver(g)
    x = _at(_walled("chamber"), {"in": 1e-3, "ex": 1e-3, "c1": 0.01, "c2": 0.01})
    s._build_x0()  # noqa: SLF001
    with pytest.raises(ValueError, match="0 K"):
        s._residuals(x)  # noqa: SLF001


def _hub(n: int, kind: str) -> NetworkSolver:
    """k beside ``n`` flowing nodes, a wall to each: they overshoot together."""
    g = FlowNetwork()
    ends = [("hot", 2.02e5, 900.0), ("out", 2e5, 300.0)]
    ends += [(f"cold{i}", 2.02e5, 500.0) for i in range(n)]
    ends += [(f"sink{i}", 2e5, 300.0) for i in range(n)]
    for nid, Pt, Tt in ends:
        g.add_node(PressureBoundary(nid, Pt=Pt, Tt=Tt, Y=_AIR))
    pairs = [("in", "hot", "k"), ("ex", "k", "out")]
    for i in range(n):
        pairs += [(f"c{i}", f"cold{i}", f"q{i}"), (f"d{i}", f"q{i}", f"sink{i}")]
    for nid in ("k", *(f"q{i}" for i in range(n))):
        g.add_node(_node(nid, kind))
    for eid, a, b in pairs:
        g.add_element(OrificeElement(eid, a, b, Cd=0.7, diameter=0.01, correlation="fixed"))
    for i in range(n):
        layers = [WallLayer(1e-3, 20.0)]
        g.add_wall(ThermalWall(f"w{i}", "k", f"q{i}", layers=layers, contact_area=0.05))
    return NetworkSolver(g)


@pytest.mark.parametrize("m", [3e-7, 1e-6, 1e-5, 1e-4])
@pytest.mark.parametrize("n", [2, 3])
def test_nodes_that_walls_couple_settle_together(n: int, m: float) -> None:
    """Newton steps from thousands of kelvin off ran away here, and full steps
    from the unheated gas still overshot."""
    T = []
    for kind in ("combustor", "chamber"):
        s = _hub(n, kind)
        x = _at(s, {"in": m, "ex": m, **{f"{e}{i}": 0.01 for i in range(n) for e in "cd"}})
        ctx = EvalContext()
        s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
        assert ctx.propagation_settled
        T.append([float(ctx.nodes[k].Tt) for k in ("k", *(f"q{i}" for i in range(n)))])
        given = m * (cb.h_mass(900.0, _X) - cb.h_mass(T[-1][0], _X))
        taken = sum(0.01 * (cb.h_mass(t, _X) - cb.h_mass(500.0, _X)) for t in T[-1][1:])
        assert taken == pytest.approx(given, rel=1e-6)
    assert 500.0 < T[1][0] < 900.0
    assert T[1] == pytest.approx(T[0], rel=5e-3)


def test_an_overshot_loop_restarts_once_without_the_walls_heat(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    run = NetworkSolver._propagate_pass  # noqa: SLF001
    seen: list[tuple[bool, float]] = []

    def spy(self: NetworkSolver, *a: object, **k: object) -> dict:
        off = k["pass_state"].walls_off
        try:
            return run(self, *a, **k)
        finally:
            seen.append((off, float(k["ctx"].nodes["k"].Tt)))

    monkeypatch.setattr(NetworkSolver, "_propagate_pass", spy)
    s = _walled("chamber")
    x = _at(s, {"in": 1e-5, "ex": 1e-5, "c1": 0.01, "c2": 0.01})
    seen.clear()
    s._propagate_states(x, with_relay=False, ctx=EvalContext())  # noqa: SLF001
    off = [i for i, (o, _) in enumerate(seen) if o]
    assert len(off) == 1
    assert seen[off[0] - 1][1] < 0.0
    assert seen[off[0]][1] == pytest.approx(1000.0, abs=1e-6)
    assert len(seen) < 16
    # A wall the flow can feed settles as before, no restart.
    x = _at(s, {"in": 1e-2, "ex": 1e-2, "c1": 0.01, "c2": 0.01})
    seen.clear()
    s._propagate_states(x, with_relay=False, ctx=EvalContext())  # noqa: SLF001
    assert not any(o for o, _ in seen)


def test_the_loops_rules_for_an_overshoot() -> None:
    loop = LaggedLoop(["a", "b"], [], set(), {}, 0, [0], 1)
    i, j = (sl.i_T for sl in loop.slots)
    out, read = np.zeros(loop.size), np.zeros(loop.size)
    out[i], out[j], read[i], read[j] = -6e4, 700.0, 900.0, 650.0
    assert loop.overshot(out, read) and loop.overshot(out, None)
    # No Tt more than halved or doubled, the step's direction kept.
    near = loop.near(out, read)
    assert near[i] == pytest.approx(450.0)
    assert (near[j] - 650.0) / 50.0 == pytest.approx((near[i] - 900.0) / (-6e4 - 900.0))
    out[i] = 9e4
    assert loop.near(out, read)[i] == pytest.approx(1800.0)
    assert not loop.overshot(out, read)
    out[i], read[i] = -60.0, -50.0  # read below 0 K already (#1505)
    assert not loop.overshot(out, read)
    assert loop.near(out, read)[i] == -60.0
