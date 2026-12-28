"""A walled momentum chamber at small flows (#1649).

A wall between a node and a stream is read before the node's own Tt is
derived, so a pass takes the last pass's. Where the wall can move far more
heat than the node's trickle carries, that gives a Tt far below 0 K on the
way (-60,000 K at 1e-5 kg/s and 0.05 m^2), which the loop's Newton steps
correct. A combustor got there; a momentum chamber's own closure refused the
value first, and every network with one failed at its starting point.

Such a loop now balances the walls' heat first, at the heat transfer
coefficients of the state it read: a conduction network, whose temperatures
lie between those of the gases that meet, whether a wall cools the trickle or
heats it. Newton takes over next to the answer.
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
from combaero.network.components import GasRadiation, HeatLoss

_AIR = list(cb.species.dry_air_mass())
_X = list(cb.mass_to_mole(_AIR))


def _walled(kind: str, area: float = 0.05, P_out: float = 2e5) -> NetworkSolver:
    g = _net(kind, P_out)
    g.walls["w"].contact_area = area
    return NetworkSolver(g)


def _between(kind: str, area: float, T_k: float, T_c: float, P_out: float = 2e5) -> NetworkSolver:
    """The issue's network with k's stream at ``T_k`` and the wall's other
    side fed at ``T_c``."""
    s = _walled(kind, area, P_out)
    s.network.nodes["hot"].Tt = T_k
    s.network.nodes["cold"].Tt = T_c
    return s


@pytest.mark.parametrize("relay", [False, True])
@pytest.mark.parametrize("area", [1.0, 0.05, 5e-3, 5e-4])
@pytest.mark.parametrize(("T_k", "T_c"), [(1000.0, 500.0), (300.0, 1000.0), (300.0, 1600.0)])
def test_a_chamber_is_at_the_combustors_temperature(
    T_k: float, T_c: float, area: float, relay: bool
) -> None:
    """Without fuel the two mix alike, cooled or heated; the chamber raised
    from 1e-7 to 1e-4 kg/s at 0.05 m^2. A loop restarted from its unheated
    gas ran away from the answer where the wall heats (the review of #1653)."""
    for m in (1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2):
        T = []
        for kind in ("combustor", "chamber"):
            s = _between(kind, area, T_k, T_c)
            ctx = EvalContext()
            x = _at(s, {"in": m, "ex": m, "c1": 0.01, "c2": 0.01})
            s._propagate_states(x, with_relay=relay, ctx=ctx)  # noqa: SLF001
            assert ctx.propagation_settled, (kind, m)
            T.append(float(ctx.nodes["k"].Tt))
        assert min(T_k, T_c) - 1.0 < T[1] < max(T_k, T_c) + 1.0
        assert T[1] == pytest.approx(T[0], rel=3e-3), m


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


@pytest.mark.parametrize("kind", ["combustor", "chamber"])
@pytest.mark.parametrize("P_out", [201999.0, 201999.9, 201999.99, 201999.999])
def test_a_cold_trickle_beside_a_hot_wall_solves(P_out: float, kind: str) -> None:
    r = _between(kind, 0.05, 300.0, 1000.0, P_out).solve(timeout=30)
    assert r["__success__"], r["__message__"]
    m = r["in.m_dot"]
    assert 1e-6 < m < 1e-4
    given = m * (cb.h_mass(r["k.Tt"], _X) - cb.h_mass(300.0, _X))
    assert r["w.Q"] == pytest.approx(-given, rel=1e-6)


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


def _hub(n: int, kind: str, area: float) -> NetworkSolver:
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
        g.add_wall(ThermalWall(f"w{i}", "k", f"q{i}", layers=layers, contact_area=area))
    return NetworkSolver(g)


@pytest.mark.parametrize("m", [3e-7, 1e-6, 1e-5, 1e-4])
@pytest.mark.parametrize("area", [0.05, 5.0])
@pytest.mark.parametrize("n", [2, 3])
def test_nodes_that_walls_couple_settle_together(n: int, area: float, m: float) -> None:
    """Newton steps from thousands of kelvin off ran away here. At 5 m^2 the
    balance needs all of its parts: the nodes read at one state, the
    coefficients held, more than one step."""
    T = []
    for kind in ("combustor", "chamber"):
        s = _hub(n, kind, area)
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


def _passes(monkeypatch: pytest.MonkeyPatch) -> list[tuple[bool, float]]:
    """(whether the pass was a balance one, k's Tt after it), per pass."""
    run = NetworkSolver._propagate_pass  # noqa: SLF001
    seen: list[tuple[bool, float]] = []

    def spy(self: NetworkSolver, *a: object, **k: object) -> dict:
        held = bool(k["pass_state"].held)
        try:
            return run(self, *a, **k)
        finally:
            seen.append((held, float(k["ctx"].nodes["k"].Tt)))

    monkeypatch.setattr(NetworkSolver, "_propagate_pass", spy)
    return seen


def test_a_newton_step_out_of_the_gases_is_an_overshoot_too() -> None:
    """Rich gas mixes in one node and burns in the next, a wall between them:
    every pass stays below 1,200 K, and with the relay the first Newton step
    from there lands at 10,000 K. The residual settled, its Jacobian raised."""
    g = FlowNetwork()
    fuel = list(cb.species.pure_species("CH4"))
    ends = (("air", 2.02e5, 500.0, _AIR), ("gas", 2.02e5, 300.0, fuel), ("out", 2e5, 300.0, _AIR))
    for nid, Pt, Tt, Y in ends:
        g.add_node(PressureBoundary(nid, Pt=Pt, Tt=Tt, Y=Y))
    g.add_node(_node("k0", "chamber"))
    k1 = _node("k1", "combustor")
    k1.add_energy_boundary(EnergyBoundary("eb", Q=487.3))
    g.add_node(k1)
    pairs = [("in", "air", "k0"), ("f", "gas", "k0"), ("on", "k0", "k1"), ("ex", "k1", "out")]
    for eid, a, b in pairs:
        g.add_element(OrificeElement(eid, a, b, Cd=0.7, diameter=0.01, correlation="fixed"))
    layers = [WallLayer(1e-3, 20.0)]
    rad = GasRadiation(beam_length=0.05, fuel_air_ratio=0.02)
    loss = HeatLoss(T_ext=420.0, h=200.0)
    out = {"layers": layers, "radiation_a": rad, "side_b": loss, "contact_area": 0.14}
    g.add_wall(ThermalWall("w0", "k1", None, **out))
    g.add_wall(ThermalWall("w1", "k1", "k0", layers=layers, contact_area=0.39))
    s = NetworkSolver(g)
    x = _at(s, {"in": 1.58e-4, "f": 1.86e-4, "on": 1.19e-3, "ex": 5.2e-4})
    T = []
    for relay in (False, True):
        ctx = EvalContext()
        s._propagate_states(x, with_relay=relay, ctx=ctx)  # noqa: SLF001
        assert ctx.propagation_settled
        T.append([float(ctx.nodes[n].Tt) for n in ("k0", "k1")])
    assert T[1] == pytest.approx(T[0], rel=1e-9)
    assert all(420.0 < t < 1500.0 for t in T[0])


@pytest.mark.parametrize(("T_k", "T_c"), [(1000.0, 500.0), (300.0, 1000.0)])
@pytest.mark.parametrize("m", [1e-6, 1e-5])
def test_an_overshot_loop_settles_in_a_few_balances(
    monkeypatch: pytest.MonkeyPatch, m: float, T_k: float, T_c: float
) -> None:
    seen = _passes(monkeypatch)
    s = _between("chamber", 0.05, T_k, T_c)
    x = _at(s, {"in": m, "ex": m, "c1": 0.01, "c2": 0.01})
    seen.clear()
    s._propagate_states(x, with_relay=False, ctx=EvalContext())  # noqa: SLF001
    held = [i for i, (h, _) in enumerate(seen) if h]
    assert 1 <= len(held) <= 5
    assert held == list(range(held[0], held[0] + len(held)))  # once, in one go
    T_before = seen[held[0] - 1][1]
    assert not 0.0 < T_before < 6000.0
    assert len(seen) <= 12  # cooled, main's combustor took 13
    # A wall the flow can feed settles as before.
    x = _at(s, {"in": 1e-2, "ex": 1e-2, "c1": 0.01, "c2": 0.01})
    seen.clear()
    s._propagate_states(x, with_relay=False, ctx=EvalContext())  # noqa: SLF001
    assert not any(h for h, _ in seen)


def test_a_wall_of_square_metres_settles_to_its_rounding() -> None:
    """A gain of 1e4 and more returns what it read with its rounding that many
    times larger: 1e-13 of Tt was never reached, and 50 passes ran."""
    for T_k, T_c in ((1000.0, 500.0), (300.0, 1000.0)):
        s = _between("chamber", 5.0, T_k, T_c)
        T = []
        for relay in (False, True):
            ctx = EvalContext()
            x = _at(s, {"in": 1e-6, "ex": 1e-6, "c1": 0.01, "c2": 0.01})
            s._propagate_states(x, with_relay=relay, ctx=ctx)  # noqa: SLF001
            assert ctx.propagation_settled
            T.append(float(ctx.nodes["k"].Tt))
        assert T[0] == pytest.approx(T_c, abs=2.0)
        assert T[1] == pytest.approx(T[0], rel=1e-9)


def test_the_loops_rule_for_an_overshoot() -> None:
    loop = LaggedLoop(["a", "b"], [], set(), {}, 0, [0], 1)
    i, j = (sl.i_T for sl in loop.slots)
    out, read = np.zeros(loop.size), np.zeros(loop.size)
    out[j], read[i], read[j] = 700.0, 900.0, 650.0
    for T, over in ((-6e4, True), (0.0, True), (7e3, True), (5e3, False), (400.0, False)):
        out[i] = T
        assert loop.overshot(out, read) == over
        assert loop.overshot(out, None) == over
    out[i], read[i] = -60.0, -50.0  # read below 0 K already (#1505)
    assert not loop.overshot(out, read)


def test_a_loop_that_settles_below_0_K_hands_on_that_state() -> None:
    """A fixed heat no gas can give, in a node a wall reads ahead: refused at
    the end, but its states are those of one pass, not a stand-in's."""
    g = _net("combustor", 2.0e5)
    g.nodes["k"].add_energy_boundary(EnergyBoundary("eb", Q=-3000.0))
    s = NetworkSolver(g)
    ctx = EvalContext()
    x = _at(s, {"in": 1e-3, "ex": 1e-3, "c1": 0.01, "c2": 0.01})
    s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
    assert ctx.propagation_settled
    assert ctx.nodes["k"].Tt < 0.0
    X = cb.mass_to_mole(_AIR)
    taken = 0.01 * (cb.h_mass(ctx.nodes["cool"].Tt, X) - cb.h_mass(500.0, X))
    assert taken == pytest.approx(ctx.wall_Q["cool"], rel=1e-9)
    assert ctx.wall_Q["k"] == pytest.approx(-ctx.wall_Q["cool"], rel=1e-9)
