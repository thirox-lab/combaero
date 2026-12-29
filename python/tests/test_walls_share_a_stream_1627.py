"""Walls washed by one stream share it (#1627).

Each wall used to exchange with the stream's whole capacity rate. Every wall
alone kept to the epsilon-NTU limit, and two together could heat a gas past
the gas that heated it. A wall now takes its share of the stream, in
proportion to its conductance; the walls beside it enter its heat, and its
slopes, through theirs.
"""

from __future__ import annotations

import math

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian, scaled_error

import combaero as cb
from combaero.network import (
    ChannelElement,
    ConvectiveSurface,
    FlowNetwork,
    GasRadiation,
    HeatLoss,
    ImpingementArray,
    MassFlowBoundary,
    NetworkSolver,
    PlenumNode,
    PressureBoundary,
    ThermalWall,
    WallLayer,
)
from combaero.network import solver as solver_module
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
    # 1.7 times the way to the hot gas before: 2,4xx K.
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


def _array(walls: int, creeping: bool = True) -> FlowNetwork:
    """The review of #1625: ten rows of 0.8 mm holes, walls on every plate."""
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
                    side_b=HeatLoss(T_ext=1500.0, h=2000.0),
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
    out["a gap, two walls each"] = _array(2, creeping=False)
    out["a creeping gap"] = _array(2)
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
    exchange = solver_module._WallReader.exchange

    def alone(self: object, wall: object) -> object:
        ex = exchange(self, wall)
        if ex is not None:
            ex.beside.clear()
        return ex

    monkeypatch.setattr(solver_module._WallReader, "exchange", alone)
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
