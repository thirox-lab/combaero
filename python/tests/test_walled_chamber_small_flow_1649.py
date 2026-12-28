"""A walled momentum chamber at small flows (#1649).

A wall between a node and a stream is read before the node's own Tt is
derived, so a pass takes the last pass's. Where the wall can move far more
heat than the node's trickle carries, that gives a Tt far below 0 K on the
way (-60,000 K at 1e-5 kg/s and 0.05 m^2), which the loop's Newton steps
correct. A combustor got there; a momentum chamber's own closure refused the
value first, and every network with one failed at its starting point.

Such a loop now balances the walls' heat first, at fixed heat transfer
coefficients: a conduction network, whose temperatures lie between those of
the gases that meet, whether a wall cools the trickle or heats it. Newton
takes over next to the answer.
"""

from __future__ import annotations

import math

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian
from test_film_inf_wall_heat_1169 import X_ROOT
from test_film_inf_wall_heat_1169 import _net as _film_net
from test_wall_heat_stagnant_node_1644 import FAMILIES, _at, _net, _node, _states

import combaero as cb
from combaero.network import (
    ChannelElement,
    CombustorNode,
    ConvectiveSurface,
    EnergyBoundary,
    FlowNetwork,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    ThermalWall,
    WallLayer,
)
from combaero.network._eval_context import EvalContext
from combaero.network._lagged_loop import LaggedLoop
from combaero.network.components import GasRadiation, HeatLoss
from combaero.network.solver import _balanced_loop_settled

_AIR = list(cb.species.dry_air_mass())
_X = list(cb.mass_to_mole(_AIR))


def _walled(
    kind: str, area: float = 0.05, P_out: float = 2e5, k_first: bool = True
) -> NetworkSolver:
    g = _net(kind, P_out, k_first=k_first)
    g.walls["w"].contact_area = area
    return NetworkSolver(g)


def _between(
    kind: str, area: float, T_k: float, T_c: float, P_out: float = 2e5, k_first: bool = True
) -> NetworkSolver:
    """The issue's network with k's stream at ``T_k`` and the wall's other
    side fed at ``T_c``; ``k_first``: k as the wall's side A."""
    s = _walled(kind, area, P_out, k_first)
    s.network.nodes["hot"].Tt = T_k
    s.network.nodes["cold"].Tt = T_c
    return s


@pytest.mark.parametrize("relay", [False, True])
@pytest.mark.parametrize("area", [1.0, 0.05, 5e-3, 5e-4])
@pytest.mark.parametrize(
    ("T_k", "T_c"), [(1000.0, 500.0), (1000.0, 200.0), (300.0, 1000.0), (300.0, 1600.0)]
)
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


def _slopes_agree(s: NetworkSolver, x: np.ndarray, flows: list[str], nodes: list[str]) -> None:
    """The relay's dT/d(ln m) of ``nodes`` against finite differences."""
    ctx = EvalContext()
    relay = s._propagate_states(x, with_relay=True, ctx=ctx)  # noqa: SLF001
    assert ctx.propagation_settled
    for eid in flows:
        i = s._name_to_index[f"{eid}.m_dot"]  # noqa: SLF001
        T = []
        for h in (1e-5, -1e-5):
            y = x.copy()
            y[i] *= 1.0 + h
            c = EvalContext()
            s._propagate_states(y, with_relay=False, ctx=c)  # noqa: SLF001
            T.append([c.nodes[n].Tt for n in nodes])
        for n, up, dn in zip(nodes, *T, strict=True):
            fd = (up - dn) / 2e-5
            slope = relay[n].get(i, {"T": 0.0})["T"] * x[i]
            assert slope == pytest.approx(fd, rel=1e-4, abs=1e-3), (eid, n)


def _pair_of_ducts(g: FlowNetwork) -> dict[str, float]:
    """A hot and a cold duct with a wall between them, and their flows."""
    flows = {}
    for name, T, m in (("a", 1200.0, 0.01), ("b", 400.0, 0.012)):
        g.add_node(PressureBoundary(f"{name}_in", Pt=2.02e5, Tt=T, Y=_AIR))
        g.add_node(PressureBoundary(f"{name}_out", Pt=2e5, Tt=300.0, Y=_AIR))
        g.add_node(PlenumNode(f"{name}_end"))
        surface = ConvectiveSurface(area=math.pi * 0.02)
        ends = (f"{name}_in", f"{name}_end")
        g.add_element(ChannelElement(name, *ends, length=1.0, diameter=0.02, surface=surface))
        hole = {"Cd": 0.7, "diameter": 0.01, "correlation": "fixed"}
        g.add_element(OrificeElement(f"{name}_x", f"{name}_end", f"{name}_out", **hole))
        flows.update({name: m, f"{name}_x": m})
    g.add_wall(ThermalWall("ab", "a", "b", layers=[WallLayer(1e-3, 20.0)]))
    return flows


def test_a_balance_pass_is_never_the_returned_one() -> None:
    """A combustor whose own heat puts it at 24,600 K whatever it reads: one
    balance lands on the fixed point exactly. Returned from there, every wall
    of the network lost its coefficients' part of the slopes, 176 for 124 K
    on this pair (the review of #1653)."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("air", Pt=2.02e5, Tt=500.0, Y=_AIR))
    g.add_node(PressureBoundary("out", Pt=2e5, Tt=300.0, Y=_AIR))
    g.add_node(_node("k0", "chamber"))
    k1 = _node("k1", "combustor")
    k1.add_energy_boundary(EnergyBoundary("eb", Q=400.0))
    g.add_node(k1)
    for eid, a, b in (("rest", "k0", "out"), ("in", "air", "k1"), ("ex", "k1", "out")):
        g.add_element(OrificeElement(eid, a, b, Cd=0.7, diameter=0.01, correlation="fixed"))
    g.add_wall(ThermalWall("w", "k1", "k0", layers=[WallLayer(1e-3, 20.0)], contact_area=0.015))
    flows = _pair_of_ducts(g)
    s = NetworkSolver(g)
    x = _at(s, {"rest": 0.0, "in": 1e-5, "ex": 1e-5, **flows})
    _slopes_agree(s, x, ["a", "b"], ["a_end", "b_end"])


@pytest.mark.parametrize("k_first", [True, False])
@pytest.mark.parametrize(("T_k", "T_c"), [(1000.0, 500.0), (300.0, 1000.0)])
def test_a_balanced_loops_relay_is_exact(T_k: float, T_c: float, k_first: bool) -> None:
    s = _between("chamber", 0.05, T_k, T_c, k_first=k_first)
    flows = _pair_of_ducts(s.network)
    s = NetworkSolver(s.network)
    x = _at(s, {"in": 1e-5, "ex": 1e-5, "c1": 0.01, "c2": 0.01, **flows})
    _slopes_agree(s, x, ["in", "c1", "a"], ["k", "cool", "a_end"])


@pytest.mark.parametrize("k_first", [True, False])
def test_the_walls_side_does_not_matter(monkeypatch: pytest.MonkeyPatch, k_first: bool) -> None:
    """A square-metre wall that heats: the coefficients of either side held."""
    seen = _passes(monkeypatch)
    s = _between("chamber", 1.0, 300.0, 1000.0, k_first=k_first)
    x = _at(s, {"in": 1e-6, "ex": 1e-6, "c1": 0.01, "c2": 0.01})
    seen.clear()
    ctx = EvalContext()
    s._propagate_states(x, with_relay=True, ctx=ctx)  # noqa: SLF001
    assert ctx.propagation_settled
    assert len(seen) <= 10
    assert ctx.nodes["k"].Tt == pytest.approx(999.8, abs=0.3)


def test_a_runaway_node_does_not_stop_the_flame_behind_it() -> None:
    """Heated beyond 6,000 K in a first pass, the trickle feeds a combustor,
    whose chemistry has no such gas."""
    fuel = cb.species.pure_species("CH4")
    lean = [0.98 * a + 0.02 * f for a, f in zip(_AIR, fuel, strict=True)]
    g = FlowNetwork()
    for nid, Pt, Tt in (("air", 2.02e5, 300.0), ("hot", 2.02e5, 1600.0), ("out", 2e5, 300.0)):
        g.add_node(PressureBoundary(nid, Pt=Pt, Tt=Tt, Y=lean if nid == "air" else _AIR))
    g.add_node(PlenumNode("cool"))
    g.add_node(_node("k", "chamber"))
    g.add_node(CombustorNode("k2", method="equilibrium"))
    surface = ConvectiveSurface(area=math.pi * 0.02)
    g.add_element(ChannelElement("c1", "hot", "cool", length=1.0, diameter=0.02, surface=surface))
    pairs = (("in", "air", "k"), ("ex", "k", "k2"), ("on", "k2", "out"), ("c2", "cool", "out"))
    for eid, a, b in pairs:
        g.add_element(OrificeElement(eid, a, b, Cd=0.7, diameter=0.01, correlation="fixed"))
    g.add_wall(ThermalWall("w", "k", "c1", layers=[WallLayer(1e-3, 20.0)], contact_area=0.5))
    s = NetworkSolver(g)
    x = _at(s, {"in": 1e-5, "ex": 1e-5, "on": 1e-5, "c1": 0.01, "c2": 0.01})
    for relay in (False, True):
        ctx = EvalContext()
        s._propagate_states(x, with_relay=relay, ctx=ctx)  # noqa: SLF001
        assert ctx.propagation_settled
        assert 1550.0 < ctx.nodes["k"].Tt < 1600.0
        assert 300.0 < ctx.nodes["k2"].Tt - ctx.nodes["k"].Tt < 1000.0


@pytest.mark.parametrize("m", [1e-6, 1e-5])
def test_a_film_ahead_of_an_overshooting_node(m: float) -> None:
    """The film's gas is a lagged state of its own, beside the node's."""
    g = _film_net()
    g.nodes["g"] = _node("g", "chamber")
    g.add_wall(ThermalWall("wn", "g", "cold", layers=[WallLayer(1e-3, 20.0)], contact_area=0.05))
    s = NetworkSolver(g)
    s._build_x0()  # noqa: SLF001
    x = np.array([X_ROOT.get(n, 2e5) for n in s.unknown_names], dtype=float)
    for n, f in (("h0", 0.7), ("film", 0.3), ("hot", 1.0), ("ho", 1.0)):
        x[s._name_to_index[f"{n}.m_dot"]] = f * m  # noqa: SLF001
    T = []
    for relay in (False, True):
        ctx = EvalContext()
        s._propagate_states(x, with_relay=relay, ctx=ctx)  # noqa: SLF001
        assert ctx.propagation_settled
        assert ctx.film_inf
        T.append([float(ctx.nodes["g"].Tt), *(float(t) for t, _ in ctx.film_inf.values())])
    assert T[1] == pytest.approx(T[0], rel=1e-9)
    assert 400.0 < T[0][0] < 1500.0  # its coolant's and its gas's
    assert T[0][1] > 0.0


def test_a_loop_without_walls_is_left_alone(monkeypatch: pytest.MonkeyPatch) -> None:
    """Heat goes round a recirculation past 6,000 K: no wall to balance, and
    its passes are those it had. Balanced, a stress network was lost."""
    run = NetworkSolver._propagate_pass  # noqa: SLF001
    held, hottest = [], [0.0]

    def spy(self: NetworkSolver, *a: object, **k: object) -> dict:
        out = run(self, *a, **k)
        held.append(bool(k["pass_state"].held))
        lagged = k["pass_state"].lagged_nodes
        hottest[0] = max([hottest[0], *(k["ctx"].nodes[n].Tt for n in lagged)])
        return out

    monkeypatch.setattr(NetworkSolver, "_propagate_pass", spy)
    g = FAMILIES["random"](12)[0]
    assert not g.walls
    NetworkSolver(g).solve(timeout=5)
    assert hottest[0] > 6000.0
    assert not any(held)


def test_a_vanishing_step_from_a_pass_that_moved_is_no_solution() -> None:
    """At 1e13 K a slope of 1e14 made the step 3e-15 (the review of #1653)."""
    assert _balanced_loop_settled(5e-10, 1e-15)
    assert not _balanced_loop_settled(1.0, 3e-15)
    assert not _balanced_loop_settled(1e-5, 3e-15)
    assert not _balanced_loop_settled(5e-10, 1e-12)


def test_a_balance_without_a_gas_lets_the_loop_go_on(monkeypatch: pytest.MonkeyPatch) -> None:
    """Three kilowatts out of a gram a second: no gas balances that. The hold
    is off after one pass, for good, and the loop goes on from the state that
    pass read, not from the -1,934 K it made of it."""
    run = NetworkSolver._propagate_pass  # noqa: SLF001
    seen: list[tuple[bool, float | None]] = []

    def spy(self: NetworkSolver, *a: object, **k: object) -> dict:
        state = k["pass_state"]
        read = state.prev_nodes.get("k")
        seen.append((bool(state.held), None if read is None else float(read.Tt)))
        return run(self, *a, **k)

    monkeypatch.setattr(NetworkSolver, "_propagate_pass", spy)
    g = _net("combustor", 2.0e5)
    g.nodes["k"].add_energy_boundary(EnergyBoundary("eb", Q=-3000.0))
    s = NetworkSolver(g)
    x = _at(s, {"in": 1e-3, "ex": 1e-3, "c1": 0.01, "c2": 0.01})
    seen.clear()
    ctx = EvalContext()
    s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
    assert ctx.propagation_settled
    assert seen[:3] == [(False, None), (True, 300.0), (False, 300.0)]
    assert not any(held for held, _ in seen[2:])
    assert len(seen) <= 8
