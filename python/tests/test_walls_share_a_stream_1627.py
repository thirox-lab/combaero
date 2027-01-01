"""Walls washed by one stream share it (#1627).

Each wall used to exchange with the stream's whole capacity rate. Every wall
alone kept to the epsilon-NTU limit, and two together could heat a gas past
the gas that heated it. Walls that share streams are solved together now, each
stream at one mean temperature that all its walls drive against (C++
``wall_set_exchange_and_jacobian``), and each wall's heat moves with what all
the others read.
"""

from __future__ import annotations

import math

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian, scaled_error

import combaero as cb
from combaero import _solver_tools
from combaero.network import (
    ChannelElement,
    ConvectiveSurface,
    FlowNetwork,
    GasRadiation,
    HeatLoss,
    ImpingementArray,
    MassFlowBoundary,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    ThermalWall,
    WallLayer,
)
from combaero.network._eval_context import EvalContext

_AIR = list(cb.species.dry_air_mass())


def _duct(
    g: FlowNetwork,
    name: str,
    m: float,
    T: float,
    P: float = 1.0e5,
    area: float = 0.05,
    **kw: object,
) -> None:
    """A walled channel from a flow boundary to a plenum that empties."""
    g.add_node(MassFlowBoundary(f"{name}_in", m_dot=abs(m), Tt=T, Y=_AIR))
    g.add_node(PlenumNode(f"{name}_mix"))
    g.add_node(PressureBoundary(f"{name}_out", Pt=P, Tt=T, Y=_AIR))
    ends = (f"{name}_in", f"{name}_mix") if m > 0.0 else (f"{name}_mix", f"{name}_in")
    e = ChannelElement(name, *ends, length=0.5, diameter=0.02)
    e.surface = ConvectiveSurface(area=area, **kw)
    g.add_element(e)
    g.add_element(
        ChannelElement(f"{name}_tail", f"{name}_mix", f"{name}_out", length=0.1, diameter=0.03)
    )


def _reservoirs(T_ext: list[float], h: list[float], m: float, T_in: float = 400.0) -> FlowNetwork:
    """One cold duct with a HeatLoss wall to each reservoir."""
    g = FlowNetwork()
    _duct(g, "cold", m, T_in)
    for i, (T, k) in enumerate(zip(T_ext, h, strict=True)):
        g.add_wall(
            ThermalWall(f"w{i}", "cold", None, side_b=HeatLoss(T_ext=T, h=k), layers=[WallLayer(1e-3, 20.0)])
        )  # fmt: skip
    return g


def _solve(g: FlowNetwork) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(g)
    r = s.solve(timeout=60)
    assert r["__success__"], r["__message__"]
    return s, r


@pytest.mark.parametrize("m", [2e-5, 2e-4, 2e-3, 2e-2])
def test_the_walls_pass_the_exact_heat_together(m: float) -> None:
    """C dT/dx = sum UA_i (T_i - T), solved here with the walls' reported UA
    and the stream's secant cp: the outlet to the walls' cp spans' difference."""
    T_ext, T_in = [1500.0, 900.0, 600.0], 400.0
    _, r = _solve(_reservoirs(T_ext, [400.0, 900.0, 200.0], m))
    UA = [r[f"w{i}.UA"] for i in range(3)]
    mean = sum(u * T for u, T in zip(UA, T_ext, strict=True)) / sum(UA)
    T_out = r["cold_mix.Tt"]
    X = list(cb.mass_to_mole(_AIR))
    cp = cb.cp_secant_mass_and_jacobian(T_in, mean, X)[0]
    exact = mean + (T_in - mean) * math.exp(-sum(UA) / (m * cp))
    assert T_out == pytest.approx(exact, abs=0.02 * (mean - T_in))
    assert T_in < T_out < mean + 0.02 * (mean - T_in)


def test_two_hot_streams_do_not_heat_a_third_past_themselves() -> None:
    g = FlowNetwork()
    _duct(g, "cold", 1e-4, 400.0)
    for k in "ab":
        _duct(g, k, 5e-3, 1500.0)
        g.add_wall(ThermalWall(f"w{k}", k, "cold", layers=[WallLayer(1e-3, 20.0)]))
    _, r = _solve(g)
    # 2294 K before.
    assert 1300.0 < r["cold_mix.Tt"] < 1500.0
    assert r["wa.Q"] == pytest.approx(r["wb.Q"], rel=1e-9)
    # What the hot ducts give, the cold one takes.
    taken = 1e-4 * (cb.h_mass(r["cold_mix.Tt"], list(cb.mass_to_mole(_AIR))) - cb.h_mass(400.0, list(cb.mass_to_mole(_AIR))))  # fmt: skip
    assert r["wa.Q"] + r["wb.Q"] == pytest.approx(taken, rel=1e-6)


@pytest.mark.parametrize("n", [2, 3, 5])
def test_one_wall_drawn_as_several_is_the_same_wall(n: int) -> None:
    """Equal strips of a wall, side by side, are the wall."""

    def built(parts: int) -> FlowNetwork:
        g = FlowNetwork()
        _duct(g, "cold", 5e-4, 400.0)
        for i in range(parts):
            g.add_wall(
                ThermalWall(
                    f"w{i}",
                    "cold",
                    None,
                    side_b=HeatLoss(T_ext=1400.0, h=500.0),
                    layers=[WallLayer(1e-3, 20.0)],
                    contact_area=0.05 / parts,
                )
            )
        return g

    whole, parts = _solve(built(1))[1], _solve(built(n))[1]
    assert parts["cold_mix.Tt"] == pytest.approx(whole["cold_mix.Tt"], abs=1e-6)
    assert sum(parts[f"w{i}.Q"] for i in range(n)) == pytest.approx(whole["w0.Q"], rel=1e-9)


def _array(walls: int, creeping: bool = True, unlike: bool = False) -> FlowNetwork:
    """The review of #1625: ten rows of 0.8 mm holes, walls on every plate, each
    next one to cooler gas at a tenth of the h if ``unlike``: with one outer
    temperature the heat of all of them does not depend on their shares."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("supply", Pt=1.0002e5 if creeping else 1.02e5, Tt=600.0, Y=_AIR))
    g.add_node(PressureBoundary("exit", Pt=1.0e5, Tt=600.0, Y=_AIR))
    arr = ImpingementArray(
        "ia", n_rows=10, d_jet=8e-4, xn_d=5, yn_d=5, z_d=3, span=0.05, plate_thickness=8e-4
    )
    arr.add_to(g, "supply", "exit")
    for i in range(1, 11):
        for k in range(walls):
            g.add_wall(
                ThermalWall(
                    f"w{i}_{k}",
                    arr.plate_id(i),
                    None,
                    side_b=HeatLoss(T_ext=900.0, h=200.0)
                    if unlike and k
                    else HeatLoss(T_ext=1500.0, h=2000.0),
                    layers=[WallLayer(1e-3, 20.0)],
                )
            )
    return g


@pytest.mark.parametrize("walls", [1, 2, 3])
def test_a_gap_stays_below_the_gas_that_heats_it(walls: int) -> None:
    _, r = _solve(_array(walls))
    gap = [r[f"ia__c{i}.Tt"] for i in range(1, 11)]
    assert max(gap) < 1500.0
    assert gap[-1] > 700.0


def _plates(dp: float, T_2: float | None) -> list[float]:
    """The gaps of four rows fed with 600 K gas, each plate walled to 1500 K
    and to gas at ``T_2``."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("supply", Pt=1.0e5 + dp, Tt=600.0, Y=_AIR))
    g.add_node(PressureBoundary("exit", Pt=1.0e5, Tt=600.0, Y=_AIR))
    arr = ImpingementArray(
        "ia", n_rows=4, d_jet=8e-4, xn_d=5, yn_d=5, z_d=3, span=0.05, plate_thickness=8e-4
    )
    arr.add_to(g, "supply", "exit")
    for i in range(1, 5):
        for name, T, h in (("hot", 1500.0, 2000.0), ("second", T_2, 300.0)):
            if T is not None:
                wall = {"side_b": HeatLoss(T_ext=T, h=h), "layers": [WallLayer(1e-3, 20.0)]}
                g.add_wall(ThermalWall(f"{name}{i}", arr.plate_id(i), None, **wall))
    _, r = _solve(g)
    return [r[f"ia__c{i}.Tt"] for i in range(1, 5)]


@pytest.mark.parametrize("dp", [5.0, 20.0, 2000.0])
def test_a_plates_idle_wall_leaves_the_other_alone(dp: float) -> None:
    """A second wall to gas as warm as the jets passes nothing. Taken into one
    capacity rate with the hot wall it moved the gaps by 200 K, with a step at
    the jets' temperature, and by exactly that gave no number (review of
    #1658); to cooler gas it heated them."""
    alone = _plates(dp, None)
    for T in (599.999, 600.0, 600.001):
        assert _plates(dp, T) == pytest.approx(alone, abs=0.01), T
    cooler = _plates(dp, 500.0)
    assert all(a < b for a, b in zip(cooler, alone, strict=True))


def test_a_wall_between_ducts_into_one_node_is_in_each_ones_exit() -> None:
    """No net heat for the node, but each duct's own exit gas has its part, by
    which its momentum goes. Left out, the hot one's gas left at 1549 K beside
    a cooler neighbour for 1437 K without it, and at 75,000 K with a large wall."""

    def ducts(between: float) -> tuple[float, float]:
        g = FlowNetwork()
        g.add_node(PressureBoundary("in", Pt=1.003e5, Tt=400.0, Y=_AIR))
        g.add_node(PressureBoundary("out", Pt=1.0e5, Tt=400.0, Y=_AIR))
        for n in ("a", "b"):
            g.add_node(PlenumNode(n))
        for n, ends in (("f", ("in", "a")), ("t", ("b", "out"))):
            g.add_element(OrificeElement(n, *ends, Cd=0.6, diameter=0.03, correlation="fixed"))
        for n, d in (("c1", 8e-3), ("c2", 2e-2)):
            e = ChannelElement(n, "a", "b", length=0.5, diameter=d)
            e.surface = ConvectiveSurface(area=0.05)
            g.add_element(e)
        layers = [WallLayer(1e-3, 20.0)]
        outside = HeatLoss(T_ext=1500.0, h=2000.0)
        g.add_wall(ThermalWall("h", "c1", None, side_b=outside, layers=layers))
        if between:
            g.add_wall(ThermalWall("n", "c1", "c2", layers=layers, contact_area=between))
        s, r = _solve(g)
        ctx = EvalContext()
        x = np.array(r["__x_solution__"])
        s._propagate_states(x, with_relay=False, ctx=ctx)
        assert _worst_T_slope(s, x) < 1e-6
        return r["c1.m_dot"], ctx.rayleigh_exit["c1"][1]

    flows, exits = zip(*(ducts(A) for A in (0.0, 5e-3, 5e-2)), strict=True)
    assert exits[0] > exits[1] > exits[2] > 900.0
    assert flows[0] < flows[1] < flows[2]


@pytest.mark.parametrize("flow", [1e-3, 7e-7, 1e-7])
def test_a_chamber_walled_to_the_duct_that_feeds_it_keeps_its_energy(flow: float) -> None:
    """The heat goes round inside the node: next to no flow fades neither side."""
    g = FlowNetwork()
    g.add_node(MassFlowBoundary("in", m_dot=flow, Tt=900.0, Y=_AIR))
    g.add_node(MassFlowBoundary("cold", m_dot=flow, Tt=500.0, Y=_AIR))
    g.add_node(MomentumChamberNode("mc", area=1e-3, surface=ConvectiveSurface(area=0.02)))
    g.add_node(PressureBoundary("out", Pt=1.0e5, Tt=900.0, Y=_AIR))
    e = ChannelElement("duct", "in", "mc", length=0.3, diameter=0.02)
    e.surface = ConvectiveSurface(area=0.02)
    g.add_element(e)
    g.add_element(ChannelElement("side", "cold", "mc", length=0.1, diameter=0.02))
    g.add_element(ChannelElement("tail", "mc", "out", length=0.1, diameter=0.03))
    g.add_wall(ThermalWall("w", "duct", "mc"))
    s = NetworkSolver(g)
    x = np.array(s._build_x0())
    for name, m in (("duct", flow), ("side", flow), ("tail", 2.0 * flow)):
        x[s._name_to_index[f"{name}.m_dot"]] = m
    ctx = EvalContext()
    s._propagate_states(x, with_relay=False, ctx=ctx)
    X = list(cb.mass_to_mole(_AIR))
    mixed = 0.5 * (cb.h_mass(900.0, X) + cb.h_mass(500.0, X))
    assert cb.h_mass(ctx.nodes["mc"].Tt, X) == pytest.approx(mixed, rel=1e-9)
    assert _worst_T_slope(s, x) < 1e-6


def _variants() -> dict[str, FlowNetwork]:
    """Two and three walls on one stream, each with something of its own that
    a neighbour must feel: its own h (turbulent), k(T), radiation, a flowing
    other side either way round, a stream shared on both sides, a gap's gas."""
    out: dict[str, FlowNetwork] = {}
    out["reservoirs"] = _reservoirs([1500.0, 900.0, 600.0], [400.0, 900.0, 200.0], 8e-3)
    out["a cold and a hot one"] = _reservoirs([1500.0, 300.0], [400.0, 900.0], 8e-3)
    for orientation in ("aligned", "opposed"):
        g = FlowNetwork()
        _duct(g, "cold", 8e-4, 400.0)
        _duct(g, "a", 6e-4, 1500.0)
        _duct(g, "b", 2e-3, 1100.0)
        steel = [WallLayer(2e-3, 20.0, material="haynes230")]
        g.add_wall(ThermalWall("wa", "a", "cold", layers=steel, orientation=orientation))
        g.add_wall(ThermalWall("wb", "cold", "b", layers=steel))
        out[f"streams, k(T), {orientation}"] = g
    g = FlowNetwork()
    _duct(g, "cold", 8e-4, 400.0)
    _duct(g, "a", 6e-4, 1500.0)
    kw = {"layers": [WallLayer(2e-3, 20.0, material="haynes230")]}
    glow = GasRadiation(beam_length=0.1, fuel_air_ratio=0.03)
    g.add_wall(ThermalWall("wa", "a", "cold", radiation_a=glow, area_a=0.05, area_b=0.06, **kw))
    g.add_wall(ThermalWall("wb", "cold", "a", contact_area=0.02, **kw))
    g.add_wall(ThermalWall("wc", "cold", None, side_b=HeatLoss(T_ext=300.0, h=50.0)))
    out["two walls between the same streams, one radiating, and a loss"] = g
    g = FlowNetwork()
    for name, m, T in (
        ("a", 6e-3, 1500.0),
        ("b", 9e-3, 1000.0),
        ("c", 7e-3, 500.0),
        ("d", 5e-3, 400.0),
    ):
        _duct(g, name, m, T)
    for i, (p, q) in enumerate((("a", "b"), ("b", "c"), ("c", "d"), ("d", "a"))):
        g.add_wall(ThermalWall(f"w{i}", p, q, layers=[WallLayer(1e-3, 20.0)]))
    out["a ring of streams"] = g
    # The hot ducts' gas is a mix, so its T0 moves with the flows, and each
    # wall's k(T) with it.
    g = FlowNetwork()
    _duct(g, "cold", 8e-4, 400.0)
    steel = [WallLayer(8e-3, 20.0, material="haynes230")]
    for k, T in (("a", 1700.0), ("b", 1300.0)):
        g.add_node(MassFlowBoundary(f"{k}_hot", m_dot=1e-3, Tt=T, Y=_AIR))
        g.add_node(PressureBoundary(f"{k}_air", Pt=1.2e5, Tt=500.0, Y=_AIR))
        g.add_node(PlenumNode(f"{k}_mixer"))
        g.add_node(PlenumNode(f"{k}_end"))
        g.add_element(
            ChannelElement(f"{k}_feed", f"{k}_hot", f"{k}_mixer", length=0.1, diameter=0.03)
        )
        g.add_element(
            OrificeElement(
                f"{k}_dil", f"{k}_air", f"{k}_mixer", diameter=2e-3, Cd=0.7, correlation="fixed"
            )
        )
        e = ChannelElement(k, f"{k}_mixer", f"{k}_end", length=0.5, diameter=0.02)
        e.surface = ConvectiveSurface(area=0.05)
        g.add_element(e)
        g.add_node(PressureBoundary(f"{k}_out", Pt=1.0e5, Tt=T, Y=_AIR))
        g.add_element(
            ChannelElement(f"{k}_tail", f"{k}_end", f"{k}_out", length=0.1, diameter=0.03)
        )
        g.add_wall(ThermalWall(f"w{k}", k, "cold", layers=steel))
    out["mixed hot gases, k(T)"] = g
    out["a gap, two walls each"] = _array(2, creeping=False, unlike=True)
    out["a creeping gap"] = _array(2, unlike=True)
    return out


def _worst_T_slope(s: NetworkSolver, x: np.ndarray) -> float:
    """The nodes' T0 slopes in every unknown, as |x_j| dT/dx_j [K], against
    central differences: the largest error over the node's largest slope. The
    rows of these networks hardly move with T0 and would hide a wrong one."""

    def T(y: np.ndarray) -> np.ndarray:
        ctx = EvalContext()
        s._propagate_states(y, with_relay=False, ctx=ctx)
        return np.array([ctx.nodes[n].Tt for n in nodes])

    ctx = EvalContext()
    relay = s._propagate_states(x, with_relay=True, ctx=ctx)
    nodes = [n for n in ctx.nodes if relay.get(n)]
    J = np.zeros((len(nodes), x.size))
    fd = np.zeros_like(J)
    for i, n in enumerate(nodes):
        for j, d in relay[n].items():
            J[i, j] = d["T"] * abs(x[j])
    for j in range(x.size):
        h = 1e-6 * abs(x[j])
        e = np.zeros_like(x)
        e[j] = h
        D = (T(x + e) - T(x - e)) / 2e-6
        e[j] = 2.0 * h
        fd[:, j] = (4.0 * D - (T(x + e) - T(x - e)) / 4e-6) / 3.0
    scale = np.maximum(np.abs(fd).max(axis=1), 1.0)
    return float((np.abs(J - fd).max(axis=1) / scale).max())


@pytest.mark.parametrize("name", list(_variants()))
def test_the_slopes_meet_finite_differences(name: str, monkeypatch: pytest.MonkeyPatch) -> None:
    s, r = _solve(_variants()[name])
    assert not r.get("__second_law_failures__")
    x = np.array(r["__x_solution__"])
    y = x * (1.0 + 2e-3 * np.random.default_rng(3).uniform(-1.0, 1.0, x.size))
    for z in (x, y):
        J = s._residuals_and_jacobian(z)[1].toarray()
        assert scaled_error(J, fd_jacobian(s, z), z).max() < 1e-6
        assert _worst_T_slope(s, z) < 1e-6

    # Without the neighbours' part they are wrong: the check can see it.
    chained = NetworkSolver._shared_heat_slopes

    def own(self: NetworkSolver, shared: object, i: int, *a: object) -> np.ndarray:
        chained(self, shared, i, *a)
        by = np.zeros_like(shared.by_inputs[i])
        by[5 * i : 5 * i + 5] = shared.by_inputs[i][5 * i : 5 * i + 5]
        return by @ shared.inputs

    monkeypatch.setattr(NetworkSolver, "_shared_heat_slopes", own)
    assert _worst_T_slope(s, x) > 1e-4


def test_a_wall_that_fades_leaves_the_other_alone() -> None:
    """A neighbour of vanishing area changes nothing, and at first order in
    its area."""

    def Q(area: float | None) -> float:
        g = _reservoirs([1500.0], [400.0], 5e-4)
        if area is not None:
            g.add_wall(
                ThermalWall("x", "cold", None, side_b=HeatLoss(T_ext=900.0, h=900.0), contact_area=area)
            )  # fmt: skip
        return _solve(g)[1]["w0.Q"]

    alone = Q(None)
    gone = [abs(Q(a) / alone - 1.0) for a in (1e-4, 1e-5, 1e-6)]
    assert gone[2] < 1e-4
    assert gone[0] / gone[1] == pytest.approx(10.0, rel=0.05)
    assert gone[1] / gone[2] == pytest.approx(10.0, rel=0.05)


def test_an_adiabatic_neighbour_takes_no_share() -> None:
    g = _reservoirs([1500.0], [400.0], 5e-4)
    want = _solve(g)[1]["w0.Q"]
    g = _reservoirs([1500.0], [400.0], 5e-4)
    g.add_wall(ThermalWall("x", "cold", None, side_b="adiabatic"))
    assert _solve(g)[1]["w0.Q"] == want


def _pair(m_c: float, T_c: float) -> FlowNetwork:
    """A cold duct b between a wall to 1500 K gas and a wall to duct c."""
    g = FlowNetwork()
    _duct(g, "b", 2e-4, 400.0)
    _duct(g, "c", m_c, T_c)
    g.add_wall(ThermalWall("hot", "b", None, side_b=HeatLoss(T_ext=1500.0, h=300.0)))
    g.add_wall(ThermalWall("w", "b", "c", contact_area=0.02))
    return g


@pytest.mark.parametrize("T_c", [400.0, 1000.0])
def test_a_wall_that_passes_no_heat_takes_nothing_from_its_neighbour(T_c: float) -> None:
    """Shares by conductance alone gave it a third of the hot wall's heat
    (the review of #1658): 1151 K for 1494 K."""
    g = FlowNetwork()
    _duct(g, "b", 2e-4, 400.0)
    g.add_wall(ThermalWall("hot", "b", None, side_b=HeatLoss(T_ext=1500.0, h=300.0)))
    alone = _solve(g)[1]["hot.Q"]
    off = []
    for m in (2e-5, 2e-6):
        r = _solve(_pair(m, T_c))[1]
        off.append(abs(r["hot.Q"] / alone - 1.0))
        assert r["w.UA"] > 0.2 * r["hot.UA"]
    # Gone with the flow behind it, at first order.
    assert off[1] < 0.02
    assert off[0] / off[1] == pytest.approx(10.0, rel=0.3)


def test_a_neighbours_flow_turns_round_without_a_step() -> None:
    """Duct c, 300 K at one end and 1500 K at the other, runs through zero:
    its wall's UA steps there. What it draws does not. Shares by conductance
    stepped the outlet by 115 K, and pressures between had no solution."""
    g = _pair(1e-3, 300.0)
    g.add_node(PressureBoundary("warm", Pt=1.0e5, Tt=1500.0, Y=_AIR))
    g.add_element(ChannelElement("c_back", "warm", "c_mix", length=0.1, diameter=0.02))
    s = NetworkSolver(g)
    x0 = np.array(s._build_x0())
    names = s._name_to_index

    def outlet(m: float) -> tuple[float, float]:
        x = x0.copy()
        x[names["c.m_dot"]] = m
        x[names["c_back.m_dot"]] = 2e-3  # c_mix has gas of its own
        x[names["c_tail.m_dot"]] = 2e-3 + m
        ctx = EvalContext()
        s._propagate_states(x, with_relay=False, ctx=ctx)
        return float(ctx.nodes["b_mix"].Tt), float(ctx.wall_results["w"].UA)

    (up, UA_up), (down, UA_down) = outlet(1e-11), outlet(-1e-11)
    assert abs(UA_up / UA_down - 1.0) > 0.2  # the case is a real test
    assert up == pytest.approx(down, abs=1e-4)
    # At rest the relay has the slope of the flow that starts (it had none).
    x = x0.copy()
    own, back, tail = (names[f"{e}.m_dot"] for e in ("c", "c_back", "c_tail"))
    x[own], x[back], x[tail] = 0.0, 2e-3, 2e-3
    relay = s._propagate_states(x, with_relay=True, ctx=EvalContext())
    start = (outlet(1e-12)[0] - outlet(0.0)[0]) / 1e-12
    assert abs(start) > 1e5
    assert relay["b_mix"][own]["T"] == pytest.approx(start, rel=1e-4)
    # and on to the flows around it
    assert outlet(1e-6)[0] == pytest.approx(up, abs=5.0)
    assert outlet(-1e-6)[0] == pytest.approx(up, abs=5.0)


def _coupled(C: np.ndarray, T: np.ndarray, turn: np.ndarray, walls: list[tuple]) -> np.ndarray:
    """The outlets of streams side by side, walls (a, b, UA) between them, from
    their coupled equations: dT/dx = A T, each known at its own inlet."""
    n = len(C)
    A = np.zeros((n, n))
    for a, b, UA in walls:
        for p, q in ((a, b), (b, a)):
            A[p, p] -= turn[p] * UA / C[p]
            A[p, q] += turn[p] * UA / C[p]
    step = A / 2**16  # exp(A) by squaring: A can be defective
    end = np.linalg.matrix_power(np.eye(n) + step + step @ step / 2.0, 2**16)
    M = np.where(turn[:, None] < 0.0, end, np.eye(n))
    start = np.linalg.solve(M, T)
    return np.where(turn > 0.0, end @ start, start)


def _outlets(
    C: np.ndarray, T: np.ndarray, turn: np.ndarray, walls: list[tuple], together: bool
) -> np.ndarray:
    """The same by the kernel, all walls of a set or each on its own."""
    washes = np.bincount([s for a, b, _ in walls for s in (a, b)], minlength=len(C))
    ends = [
        [s if together and washes[s] > 1 else -1 for s in pair] for pair in (w[:2] for w in walls)
    ]
    heat = _solver_tools.wall_set_exchange_and_jacobian(
        [
            _solver_tools.WallOnStreams(*e, UA, C[a], C[b], T[a] - T[b], turn[a] != turn[b])
            for e, (a, b, UA) in zip(ends, walls, strict=True)
        ]
    ).Q
    out = T.copy()
    for (a, b, _), Q in zip(walls, heat, strict=True):
        out[a] -= Q / C[a]
        out[b] += Q / C[b]
    return out


@pytest.mark.parametrize("arrangement", ["star", "mesh"])
def test_every_outlet_is_close_to_the_coupled_streams(arrangement: str) -> None:
    """Three to five streams, walls from one to all others or between any two,
    0.1 to 3 NTU each, either way round: the worst outlet. With the whole
    stream for each wall 10 % off on average, up to 100 %."""
    rng = np.random.default_rng(7)
    shared, alone = [], []
    for _ in range(300):
        n = int(rng.integers(3, 6))
        C, T = 10.0 ** rng.uniform(-1.0, 1.0, n), rng.uniform(300.0, 1500.0, n)
        turn = rng.choice([-1.0, 1.0], n)
        pairs = [(a, b) for a in range(n) for b in range(a + 1, n)]
        pairs = (
            pairs[: n - 1] if arrangement == "star" else [p for p in pairs if rng.random() < 0.6]
        )
        if len(pairs) < 2:
            continue
        walls = [(a, b, min(C[a], C[b]) * 10.0 ** rng.uniform(-1.0, 0.5)) for a, b in pairs]
        want = _coupled(C, T, turn, walls)
        for off, together in ((shared, True), (alone, False)):
            got = _outlets(C, T, turn, walls, together)
            off.append(np.abs(got - want).max() / np.ptp(T))
            if together:
                assert T.min() - 1e-9 < got.min() and got.max() < T.max() + 1e-9
    assert np.mean(shared) < 0.025 and np.max(shared) < 0.2
    assert np.mean(alone) > 0.1


def test_segments_come_closer_to_the_coupled_streams() -> None:
    """A passage drawn in 2 and 4 pieces: the error falls with their number
    squared, for the small streams too. Shares of the stream fell with the
    number only, behind each wall with the whole stream (review of #1658)."""
    C, T = np.array([1.0, 0.1, 5.0]), np.array([400.0, 1500.0, 900.0])
    turn, walls = np.ones(3), [(0, 1, 0.3), (0, 2, 1.5)]
    want, off = _coupled(C, T, turn, walls), []
    for pieces in (1, 2, 4, 8):
        t = T
        for _ in range(pieces):
            t = _outlets(C, t, turn, [(a, b, UA / pieces) for a, b, UA in walls], True)
        off.append(np.abs(t - want).max())
    assert off[0] < 75.0
    assert all(b < 0.35 * a for a, b in zip(off, off[1:], strict=False))


def test_a_small_stream_reaches_the_gas_a_strong_wall_holds() -> None:
    """A trickle at 1500 K on a cold duct that a wall holds at 500 K. It left at
    412 K with the whole of the duct's stream, at 1322 K with a share of it."""
    g = FlowNetwork()
    _duct(g, "b", 2e-4, 400.0, area=0.2)
    _duct(g, "c", 2e-6, 1500.0, area=0.2)
    layers = [WallLayer(1e-3, 20.0)]
    g.add_wall(
        ThermalWall("strong", "b", None, side_b=HeatLoss(T_ext=500.0, h=500.0), layers=layers)
    )
    g.add_wall(ThermalWall("w", "c", "b", layers=layers))
    _, r = _solve(g)
    assert r["b_mix.Tt"] == pytest.approx(500.0, abs=10.0)
    assert r["c_mix.Tt"] == pytest.approx(500.0, abs=10.0)


def _through(orientation: str = "aligned") -> tuple[NetworkSolver, np.ndarray]:
    """Duct b between a hot and a cold one, with 400 K gas at one end and
    1500 K at the other."""
    g = FlowNetwork()
    _duct(g, "b", 1e-3, 400.0)
    _duct(g, "a", 1e-3, 1500.0)
    _duct(g, "c", 1e-3, 300.0)
    g.add_node(PressureBoundary("warm", Pt=1.0e5, Tt=1500.0, Y=_AIR))
    g.add_element(ChannelElement("b_back", "warm", "b_mix", length=0.1, diameter=0.02))
    g.add_wall(ThermalWall("ab", "a", "b", orientation=orientation))
    g.add_wall(ThermalWall("bc", "b", "c"))
    s = NetworkSolver(g)
    x = np.array(s._build_x0())
    x[s._name_to_index["b_back.m_dot"]] = 2e-3
    return s, x


def test_a_shared_stream_turns_round_without_a_step() -> None:
    """The gas of a duct at rest would carry heat from wall to wall, by the h of
    the end it last came from. The other ducts' outlets do not step."""
    s, x0 = _through()
    m = s._name_to_index["b.m_dot"]

    def outlets(flow: float) -> list[float]:
        x = x0.copy()
        x[m] = flow
        ctx = EvalContext()
        s._propagate_states(x, with_relay=False, ctx=ctx)
        return [float(ctx.nodes[n].Tt) for n in ("a_mix", "c_mix")]

    assert outlets(1e-19) == pytest.approx(outlets(-1e-19), abs=1e-3)
    assert outlets(0.0) == pytest.approx(outlets(1e-19), abs=1e-3)
    # and it does carry heat as soon as it flows, all of it from 1e-12 kg/s on
    # (#1675; 1e-7 to 1e-15 kg/s alike: 200 of 200 networks with such a duct
    # next to rest solve, at a quarter more time than with 1e-6).
    assert outlets(2e-12)[1] > outlets(0.0)[1] + 5.0


@pytest.mark.parametrize("flow", [3e-13, -6e-13, 3e-7, -6e-7, 1e-4])
def test_the_slopes_hold_where_a_shared_stream_fades(flow: float) -> None:
    s, x = _through("opposed")
    x[s._name_to_index["b.m_dot"]] = flow
    assert _worst_T_slope(s, x) < 1e-6


def _to_a_chamber(turned: bool = False) -> FlowNetwork:
    """Two ducts walled to each other and both to one chamber."""
    g = FlowNetwork()
    _duct(g, "a", 1e-3, 500.0)
    _duct(g, "b", 2e-3, 700.0)
    g.add_node(MassFlowBoundary("hot_in", m_dot=1e-2, Tt=1500.0, Y=_AIR))
    g.add_node(MomentumChamberNode("hot", area=3e-3, surface=ConvectiveSurface(area=0.05)))
    g.add_node(PressureBoundary("hot_out", Pt=1.0e5, Tt=1500.0, Y=_AIR))
    g.add_element(ChannelElement("feed", "hot_in", "hot", length=0.1, diameter=0.05))
    g.add_element(ChannelElement("tail", "hot", "hot_out", length=0.1, diameter=0.05))
    for name, ends in (("wa", ("a", "hot")), ("wb", ("b", "hot")), ("ab", ("a", "b"))):
        g.add_wall(ThermalWall(name, *(ends[::-1] if turned else ends)))
    return g


@pytest.mark.parametrize("turned", [False, True])
def test_the_slopes_hold_where_a_node_takes_part_of_the_heat(turned: bool) -> None:
    """A chamber with next to no flow on the far side of a shared stream: its
    walls' heat moves with that flow, twice (its part, and their weight)."""
    g = _to_a_chamber(turned)
    s = NetworkSolver(g)
    x = np.array(s._build_x0())
    for name in ("feed", "tail"):
        x[s._name_to_index[f"{name}.m_dot"]] = 4e-7
    assert _worst_T_slope(s, x) < 1e-6


def test_a_node_side_is_a_reservoir_however_many_walls_it_has() -> None:
    """Two walls to one node share nothing there; it was a stream of infinite
    capacity to the set, and the heat not a number."""
    s, r = _solve(_to_a_chamber())
    assert set(s._wall_sets) == {"wa", "wb", "ab"}
    assert s._shared_streams == {"a", "b"}
    assert 500.0 < r["a_mix.Tt"] < 1500.0
    assert r["wa.Q"] < 0.0


def test_a_node_waits_for_what_its_walls_neighbours_read() -> None:
    """The cold duct's outlet takes wa's heat, which reads wb's hot side: after
    both mixers, in one pass."""
    s = NetworkSolver(_variants()["mixed hot gases, k(T)"])
    x = np.array(s._build_x0())
    assert s._wall_reads(x)["a_end"] >= {"a_mixer", "b_mixer", "cold_in"}
