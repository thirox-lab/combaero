"""A wall passes no more heat than a node side takes up (#1644).

A node takes up heat over its flow, fading to none below MIXER_HEAT_MDOT_FLOOR.
As a wall's side it was a reservoir at any flow: the stream on the other side
was given all of the wall's heat, 86 W from a chamber nothing flowed through.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    CombustorNode,
    ConvectiveSurface,
    EnergyBoundary,
    FlowNetwork,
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
from combaero.network.components import CasingRadiation, GasRadiation, HeatLoss

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "stress"))
from networks import FAMILIES  # noqa: E402

_AIR = list(cb.species.dry_air_mass())
_X = list(cb.species.dry_air())
_LAYERS = [WallLayer(0.001, 20.0)]


def _node(nid: str, kind: str) -> CombustorNode | MomentumChamberNode:
    kw = {"area": 3e-3, "Dh": 0.06, "surface": ConvectiveSurface(area=0.05)}
    if kind == "combustor":
        return CombustorNode(nid, method="complete", **kw)
    return MomentumChamberNode(nid, **kw)


#: What a HeatLoss side loses to: no gas or fallback temperature of the network.
_T_EXT = 420.0


def _net(
    kind: str = "combustor",
    P_out: float = 2e5,
    wall: str = "channel",
    k_first: bool = True,
    radiation: GasRadiation | None = None,
) -> FlowNetwork:
    """hot -> k -> out, k walled to a cooling channel, to a second chamber or
    to the surroundings; ``k_first``: as the wall's side A."""
    g = FlowNetwork()
    for nid, Pt, Tt in (
        ("hot", 2.02e5, 1000.0),
        ("out", P_out, 300.0),
        ("cold", 2.02e5, 500.0),
        ("cold_out", 2e5, 300.0),
    ):
        g.add_node(PressureBoundary(nid, Pt=Pt, Tt=Tt, Y=_AIR))
    g.add_node(_node("k", kind))

    def orifice(eid: str, a: str, b: str) -> None:
        g.add_element(OrificeElement(eid, a, b, Cd=0.7, diameter=0.01, correlation="fixed"))

    orifice("in", "hot", "k")
    orifice("ex", "k", "out")
    if wall == "loss":
        g.add_node(PlenumNode("cool"))
        orifice("c1", "cold", "cool")
        g.add_wall(
            ThermalWall("w", "k", None, side_b=HeatLoss(T_ext=_T_EXT, h=200.0), layers=_LAYERS)
        )
    elif wall == "chamber":
        g.add_node(_node("cool", kind))
        orifice("c1", "cold", "cool")
        g.add_wall(ThermalWall("w", "k", "cool", layers=_LAYERS))
    else:
        g.add_node(PlenumNode("cool"))
        g.add_element(
            ChannelElement(
                "c1", "cold", "cool", length=1.0, diameter=0.02,
                surface=ConvectiveSurface(area=math.pi * 0.02),
            )
        )  # fmt: skip
        sides = ("k", "c1") if k_first else ("c1", "k")
        rad = {"radiation_a" if k_first else "radiation_b": radiation}
        g.add_wall(ThermalWall("w", *sides, layers=_LAYERS, **rad))
    orifice("c2", "cool", "cold_out")
    return g


def _at(s: NetworkSolver, flows: dict[str, float]) -> np.ndarray:
    x = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    for eid, m in flows.items():
        x[s.unknown_names.index(f"{eid}.m_dot")] = m
    return x


def _states(s: NetworkSolver, x: np.ndarray) -> dict[str, float]:
    ctx = EvalContext()
    s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
    return {n: d.Tt for n, d in ctx.nodes.items()}


def _gain(m: float, T0: float, T: float) -> float:
    return m * (cb.h_mass(T, _X) - cb.h_mass(T0, _X))


@pytest.mark.parametrize("wall", ["channel", "chamber"])
@pytest.mark.parametrize("m", [0.0, 1e-9, 3e-7, 9e-7, 1e-6, 1e-4])
def test_what_one_side_loses_the_other_gains(wall: str, m: float) -> None:
    """Through the fade and at rest: energy is conserved between the sides."""
    s = NetworkSolver(_net(wall=wall))
    T = _states(s, _at(s, {"in": m, "ex": m, "c1": 0.01, "c2": 0.01}))
    lost, gained = -_gain(m, 1000.0, T["k"]), _gain(0.01, 500.0, T["cool"])
    assert gained == pytest.approx(lost, rel=1e-7, abs=1e-9)
    assert gained <= _gain(m, 500.0, 1000.0) + 1e-9
    if m == 0.0:
        assert T["cool"] == pytest.approx(500.0, abs=1e-12)


@pytest.mark.parametrize("m", [1e-9, 1e-7, 5e-7, 9.9e-7, -3e-7])
def test_the_coolants_slope_with_the_nodes_flow_is_exact(m: float) -> None:
    s = NetworkSolver(_net())
    x = _at(s, {"in": m, "ex": m, "c1": 0.01, "c2": 0.01})
    relay = s._propagate_states(x, ctx=EvalContext())  # noqa: SLF001
    i = s.unknown_names.index("in.m_dot" if m > 0.0 else "ex.m_dot")
    h = 1e-4 * abs(m)
    up, dn = x.copy(), x.copy()
    up[i] += h
    dn[i] -= h
    fd = (_states(s, up)["cool"] - _states(s, dn)["cool"]) / (2.0 * h)
    assert abs(fd) > 1.0
    assert relay["cool"][i]["T"] == pytest.approx(fd, rel=2e-3)


def test_at_the_floor_the_share_is_one_and_has_no_slope() -> None:
    s = NetworkSolver(_net())
    floor = cb.MIXER_HEAT_MDOT_FLOOR
    for m, whole in ((floor, True), (1e-2, True), (0.999 * floor, False)):
        ctx = EvalContext()
        x = _at(s, {"in": m, "ex": m})
        share, slopes = s._node_heat_share("k", x, ctx)  # noqa: SLF001
        assert (share == 1.0 and not slopes) == whole
        assert share > 0.999


@pytest.mark.parametrize("wall", ["channel", "channel_b", "chamber", "loss"])
@pytest.mark.parametrize("kind", ["combustor", "chamber"])
def test_a_solved_node_at_rest_is_left_out_of_the_balance(kind: str, wall: str) -> None:
    """hot, k and out at one pressure: nothing flows, so no heat passes, the
    coolant keeps its 500 K and nothing is withheld."""
    net = _net(kind, 2.02e5, wall.removesuffix("_b"), k_first=not wall.endswith("_b"))
    s = NetworkSolver(net)
    r = s.solve(timeout=30)
    assert r["__success__"], r["__message__"]
    assert abs(r["w.Q"]) < 1e-6
    assert r["k.Q_withheld"] == 0.0
    # What the second-law check reads as the node's heat is what it took.
    assert abs(s._last_solve_ctx.wall_Q["k"]) < 1e-6  # noqa: SLF001
    assert r["cool.Tt"] == pytest.approx(500.0, abs=1e-6)
    assert abs(r["__ledger__"]["energy_closure_rel"]) < 1e-9
    # Without heat the whole wall is at its other side's temperature.
    T_other = _T_EXT if wall == "loss" else 500.0
    assert r["w.T_hot"] == pytest.approx(T_other, abs=0.1)
    assert r["w.T_interface"] == pytest.approx([T_other] * len(r["w.T_interface"]), abs=0.1)
    assert r["w.effectiveness"] == pytest.approx(0.0, abs=1e-9)


@pytest.mark.parametrize("fam", ["random", "tee3", "ideal_nport", "legacy_tee", "splitter"])
def test_the_flow_read_ahead_is_the_one_the_pass_mixes(fam: str) -> None:
    """``_flow_into`` against the propagation's own record of arrivals, over
    elements, tees and junctions running either way."""
    checked = 0
    for seed in range(4):
        s = NetworkSolver(FAMILIES[fam](seed)[0])
        x0 = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
        flows = [i for i, n in enumerate(s.unknown_names) if "m_dot" in n and "ln" not in n]
        rng = np.random.default_rng(seed)
        for _ in range(4):
            x = x0.copy()
            x[flows] *= rng.uniform(-1.0, 1.5, len(flows))
            ctx = EvalContext()
            try:
                s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
            except (ValueError, RuntimeError):
                continue
            for nid, node in s.network.nodes.items():
                if node.is_flow_boundary or nid not in ctx.arrivals:
                    continue
                m, dm = s._flow_into(nid, x, ctx)  # noqa: SLF001
                want = sum(a.m for a in ctx.arrivals[nid])
                assert m == pytest.approx(want, rel=1e-12, abs=1e-15), (seed, nid)
                assert sum(c * x[j] for j, c in dm.items()) == pytest.approx(m, rel=1e-9, abs=1e-15)
                checked += 1
    assert checked > 10


@pytest.mark.parametrize("fraction", [-0.2, -0.05, 0.1])
def test_a_fraction_heat_beside_a_wall_closes(fraction: float) -> None:
    """At an ordinary flow: the fraction's heat left the node's wall heat out
    and the ledger refused the solve (the review of #1648)."""
    g = _net(P_out=2.0e5)
    g.nodes["k"].add_energy_boundary(EnergyBoundary("eb", fraction=fraction))
    r = NetworkSolver(g).solve(timeout=30)
    assert r["__success__"], r["__message__"]
    assert r["in.m_dot"] > 1e-3
    assert abs(r["__ledger__"]["energy_closure_rel"]) < 1e-12
    into = r["eb.Q"] - r["w.Q"]
    assert into == pytest.approx(_gain(r["in.m_dot"], 1000.0, r["k.Tt"]), rel=1e-9)


@pytest.mark.parametrize("k_first", [True, False])
def test_the_radiation_goes_with_the_heat(k_first: bool) -> None:
    """At rest its face is at the wall's temperature and radiates nothing:
    168.7 W onto a face at 590 K stood beside a wall at 500 K."""
    side = "a" if k_first else "b"
    spec = GasRadiation(beam_length=0.05)
    r = NetworkSolver(_net(P_out=2.02e5, k_first=k_first, radiation=spec)).solve(timeout=30)
    assert r["__success__"], r["__message__"]
    assert r[f"w.Q_rad_{side}"] == pytest.approx(0.0, abs=1e-6)
    assert r[f"w.q_rad_{side}"] == pytest.approx(0.0, abs=1e-4)
    assert r[f"w.T_surface_{side}"] == pytest.approx(500.0, abs=0.1)


def test_two_nodes_in_the_fade_each_get_the_others_share() -> None:
    """Both sides next to rest: what passes is the product of their shares."""
    g = _net(wall="chamber")
    # A small wall: the pass overshoots 0 K with a large one at these flows.
    g.walls["w"].contact_area = 1e-6
    s = NetworkSolver(g)
    m_k, m_c = 6e-7, 4e-7
    x = _at(s, {"in": m_k, "ex": m_k, "c1": m_c, "c2": m_c})
    ctx = EvalContext()
    s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
    taken = [m * cb.mixer_heat_per_unit_flow(m)[0] for m in (m_k, m_c)]
    Q = float(ctx.wall_results["w"].Q)
    gained = _gain(m_c, 500.0, ctx.nodes["cool"].Tt)
    lost = -_gain(m_k, 1000.0, ctx.nodes["k"].Tt)
    assert gained == pytest.approx(taken[0] * taken[1] * Q, rel=1e-6)
    assert lost == pytest.approx(gained, rel=1e-6)


def test_only_the_nodes_own_wall_counts_as_its_own() -> None:
    """Heat an inlet channel brings from another wall is the stream's: the
    node in the fade withholds the part it does not take up of that alone."""
    g = FlowNetwork()
    for nid, Pt, Tt in (("hot", 2.02e5, 1000.0), ("out", 2e5, 300.0), ("fire", 2.02e5, 1800.0)):
        g.add_node(PressureBoundary(nid, Pt=Pt, Tt=Tt, Y=_AIR))
    g.add_node(_node("k", "combustor"))
    g.add_node(PlenumNode("f"))
    for eid, a, b in (("in", "hot", "k"), ("fl", "fire", "f")):
        g.add_element(
            ChannelElement(
                eid, a, b, length=1.0, diameter=0.02,
                surface=ConvectiveSurface(area=math.pi * 0.02),
            )
        )  # fmt: skip
    for eid, a in (("ex", "k"), ("fx", "f")):
        g.add_element(OrificeElement(eid, a, "out", Cd=0.7, diameter=0.01, correlation="fixed"))
    g.add_wall(ThermalWall("own", "k", "fl", layers=_LAYERS))
    g.add_wall(ThermalWall("inlet", "in", "fl", layers=_LAYERS))
    s = NetworkSolver(g)
    x = _at(s, {"in": 5e-7, "ex": 5e-7, "fl": 0.01, "fx": 0.01})
    ctx = EvalContext()
    s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
    own = -float(ctx.wall_results["own"].Q)
    inlet = -float(ctx.wall_results["inlet"].Q)
    assert ctx.wall_Q_own["k"] == pytest.approx(own, rel=1e-8)
    assert ctx.wall_Q["k"] == pytest.approx(own + inlet, rel=1e-8)
    assert abs(inlet) > 1e-6


def test_the_report_of_two_nodes_in_the_fade_is_the_heat_passed() -> None:
    """Such a root is refused (a real flow below the floor takes up part of its
    heat only), but its report must agree with its own states."""
    g = FlowNetwork()
    m = {"k": 6e-7, "cool": 4e-7}
    for nid, T in (("k", 1000.0), ("cool", 500.0)):
        g.add_node(MassFlowBoundary(f"m_{nid}", m_dot=m[nid], Tt=T, Y=_AIR))
        g.add_node(_node(nid, "combustor"))
        g.add_node(PressureBoundary(f"out_{nid}", Pt=2e5, Tt=300.0, Y=_AIR))
        for eid, a, b in ((f"i_{nid}", f"m_{nid}", nid), (f"o_{nid}", nid, f"out_{nid}")):
            g.add_element(OrificeElement(eid, a, b, Cd=0.7, diameter=0.01, correlation="fixed"))
    g.add_wall(ThermalWall("w", "k", "cool", layers=_LAYERS, contact_area=1e-6))
    r = NetworkSolver(g).solve(timeout=30)
    assert not r["__success__"]
    assert "taking up only part of their heat" in r["__message__"]
    gained = _gain(m["cool"], 500.0, r["cool.Tt"])
    assert gained > 1e-9
    assert r["w.Q"] == pytest.approx(gained, rel=1e-5)
    assert r["w.Q"] == pytest.approx(-_gain(m["k"], 1000.0, r["k.Tt"]), rel=1e-5)


@pytest.mark.parametrize("k_first", [True, False])
@pytest.mark.parametrize("T_gas", [300.0, 1800.0])
def test_an_unheated_wall_is_at_its_flowing_sides_own_balance(k_first: bool, T_gas: float) -> None:
    """With a node at rest behind it the wall is as an adiabatic one on the
    same stream. At the stream's temperature instead, a filmed liner read 963
    for 1122 K (the review of #1648)."""
    spec = GasRadiation(beam_length=0.5, T_gas=T_gas, fuel_air_ratio=0.03)
    g = _net(P_out=2.02e5)
    side, pair = ("b", ("k", "c1")) if k_first else ("a", ("c1", "k"))
    g.walls.clear()
    kw = {"layers": _LAYERS, "contact_area": 0.05}
    g.add_wall(ThermalWall("w", *pair, **kw, **{f"radiation_{side}": spec}))
    g.add_wall(ThermalWall("ad", "c1", None, side_b="adiabatic", radiation_a=spec, **kw))
    r = NetworkSolver(g).solve(timeout=30)
    assert r["__success__"], r["__message__"]
    assert r["w.Q"] == pytest.approx(0.0, abs=1e-9)
    assert abs(r["ad.T_hot"] - 500.0) > 5.0
    assert r["w.T_hot"] == pytest.approx(r["ad.T_hot"], rel=1e-9)
    assert r["w.T_interface"] == pytest.approx([r["ad.T_hot"]] * 2, rel=1e-9)
    assert r[f"w.T_surface_{side}"] == pytest.approx(r["ad.T_surface_a"], rel=1e-9)
    out = -1.0 if side == "b" else 1.0  # side B's flux counts out of its face
    assert r[f"w.q_rad_{side}"] == pytest.approx(out * r["ad.q_rad_a"], rel=1e-9)
    assert r[f"w.Q_rad_{side}"] == pytest.approx(out * r["ad.Q_rad_a"], rel=1e-9)


@pytest.mark.parametrize("side", ["a", "b"])
def test_no_share_is_the_limit_of_an_insulating_wall(side: str) -> None:
    """The heat that vanishes with the share and the one that vanishes with
    the wall's conductance leave the same face, on either side and with
    unequal areas."""
    resting = "b" if side == "a" else "a"
    spec = CasingRadiation(T_casing=1500.0, area_ratio=1.0)
    hot, cold = (80.0, 900.0), (200.0, 500.0)
    gas = (900.0, 2e5, _AIR)

    def wall(R: float) -> ThermalWall:
        return ThermalWall(
            "w", "x", "y", layers=_LAYERS, R_fouling=R, area_a=0.05, area_b=0.08,
            **{f"radiation_{side}": spec, f"radiation_{resting}": GasRadiation(beam_length=0.5)},
        )  # fmt: skip

    def coupled(w: ThermalWall) -> object:
        return w.compute_coupling(
            *hot, 0.05, *cold, 0.08, math.inf, math.inf, False, gas_a=gas, gas_b=gas
        )

    w = wall(0.0)
    h, T_aw = hot if side == "a" else cold
    none = w.with_heat_share(coupled(w), 0.0, side, h, T_aw, (0.05, 0.08), gas)
    limit = coupled(wall(1e6)).radiation
    assert none.Q == 0.0
    assert abs(coupled(w).radiation[f"q_rad_{resting}"]) > 10.0
    assert none.radiation[f"q_rad_{resting}"] == 0.0  # the resting gas gives nothing
    for key in ("q_rad", "Q_rad", "T_surface"):
        assert none.radiation[f"{key}_{side}"] == pytest.approx(limit[f"{key}_{side}"], rel=1e-6)
    full = w.with_heat_share(coupled(w), 1.0, side, h, T_aw, (0.05, 0.08), gas)
    nearly = w.with_heat_share(coupled(w), 1.0 - 1e-9, side, h, T_aw, (0.05, 0.08), gas)
    assert nearly.radiation == pytest.approx(full.radiation, rel=1e-6)
    assert nearly.profile == pytest.approx(full.profile, rel=1e-6)


def _fading(fraction: float = 0.0, to_boundary: bool = False) -> FlowNetwork:
    """6e-7 kg/s through k, walled to a duct that ends in a boundary or in a
    plenum."""
    g = FlowNetwork()
    g.add_node(MassFlowBoundary("feed", m_dot=6e-7, Tt=1000.0, Y=_AIR))
    k = _node("k", "combustor")
    k.add_energy_boundary(EnergyBoundary("eb", fraction=fraction))
    g.add_node(k)
    for nid, Pt, Tt in (("out", 2e5, 300.0), ("cold", 2.02e5, 500.0), ("cout", 2e5, 300.0)):
        g.add_node(PressureBoundary(nid, Pt=Pt, Tt=Tt, Y=_AIR))
    end = "cout" if to_boundary else "cool"
    if not to_boundary:
        g.add_node(PlenumNode("cool"))
    pairs = [("in", "feed", "k"), ("ex", "k", "out")] + [("c2", "cool", "cout")] * (not to_boundary)
    for eid, a, b in pairs:
        g.add_element(OrificeElement(eid, a, b, Cd=0.7, diameter=0.01, correlation="fixed"))
    surface = ConvectiveSurface(area=math.pi * 0.02)
    g.add_element(ChannelElement("c1", "cold", end, length=1.0, diameter=0.02, surface=surface))
    g.add_wall(ThermalWall("w", "k", "c1", layers=_LAYERS))
    return g


def test_the_heat_out_at_a_boundary_is_the_heat_passed() -> None:
    r = NetworkSolver(_fading(to_boundary=True)).solve(timeout=30)
    assert r["w.Q"] > 1e-3
    assert r["w.Q"] == pytest.approx(-_gain(6e-7, 1000.0, r["k.Tt"]), rel=1e-6)
    assert r["w.Q_to_boundary"] == pytest.approx(r["w.Q"], rel=1e-12)
    assert r["cout.Q_wall_out"] == pytest.approx(r["w.Q"], rel=1e-12)


def test_a_fraction_heat_in_the_fade_closes() -> None:
    """The wall's heat enters the fraction's as the heat it is, not faded once
    more: k's own balance closes with both."""
    r = NetworkSolver(_fading(fraction=-0.05)).solve(timeout=30)
    into = r["eb.Q"] - r["w.Q"]
    assert r["w.Q"] > 1e-3
    assert into == pytest.approx(_gain(6e-7, 1000.0, r["k.Tt"]), rel=1e-6)


@pytest.mark.parametrize("side", ["a", "b"])
def test_the_unheated_face_reads_its_own_gas(side: str) -> None:
    """A gas radiation without a ``T_gas`` takes its own stream's: with a film
    the face is between the film and that gas, not the resting one's."""
    g = _net(P_out=2.02e5)
    g.walls.clear()
    pair = ("c1", "k") if side == "a" else ("k", "c1")
    spec = GasRadiation(beam_length=0.5, fuel_air_ratio=0.03)
    g.add_wall(ThermalWall("w", *pair, layers=_LAYERS, **{f"radiation_{side}": spec}))
    r = NetworkSolver(g).solve(timeout=30)
    assert r["__success__"], r["__message__"]
    # k's gas is at 300 or 1000 K; the cooling stream radiates at its own 500 K.
    assert r["w.T_hot"] == pytest.approx(500.0, abs=0.1)
    assert abs(r[f"w.q_rad_{side}"]) < 1.0


def test_the_material_range_is_that_of_the_wall_reported() -> None:
    """At full heat the layer is within its source's range, at none it is at
    the hot stream's temperature and beyond it."""
    w = ThermalWall(
        "w", "x", "y", layers=[WallLayer(1e-3, 0.0, material="inconel718")], contact_area=0.05
    )
    full = w.compute_coupling(50.0, 2500.0, 0.05, 5000.0, 400.0, 0.05, math.inf, math.inf, False)
    assert all(full.layers_in_range)
    areas = (0.05, 0.05)
    assert all(w.with_heat_share(full, 1.0, "a", 50.0, 2500.0, areas).layers_in_range)
    assert not all(w.with_heat_share(full, 0.0, "a", 50.0, 2500.0, areas).layers_in_range)
    assert all(w.with_heat_share(full, 0.0, "b", 5000.0, 400.0, areas).layers_in_range)
