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
    FlowNetwork,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    ThermalWall,
    WallLayer,
)
from combaero.network._eval_context import EvalContext
from combaero.network.components import HeatLoss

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


def _net(kind: str = "combustor", P_out: float = 2e5, wall: str = "channel") -> FlowNetwork:
    """hot -> k -> out, k walled to a cooling channel, to a second chamber or
    to the surroundings."""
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
            ThermalWall("w", "k", None, side_b=HeatLoss(T_ext=300.0, h=200.0), layers=_LAYERS)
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
        g.add_wall(ThermalWall("w", "k", "c1", layers=_LAYERS))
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


@pytest.mark.parametrize("wall", ["channel", "chamber", "loss"])
@pytest.mark.parametrize("kind", ["combustor", "chamber"])
def test_a_solved_node_at_rest_is_left_out_of_the_balance(kind: str, wall: str) -> None:
    """hot, k and out at one pressure: nothing flows, so no heat passes, the
    coolant keeps its 500 K and nothing is withheld."""
    s = NetworkSolver(_net(kind, P_out=2.02e5, wall=wall))
    r = s.solve(timeout=30)
    assert r["__success__"], r["__message__"]
    assert abs(r["w.Q"]) < 1e-6
    assert r["k.Q_withheld"] == 0.0
    # What the second-law check reads as the node's heat is what it took.
    assert abs(s._last_solve_ctx.wall_Q["k"]) < 1e-6  # noqa: SLF001
    assert r["cool.Tt"] == pytest.approx(500.0, abs=1e-6)
    assert abs(r["__ledger__"]["energy_closure_rel"]) < 1e-9
    # Without heat the wall is at its other side's temperature.
    assert r["w.T_hot"] == pytest.approx(300.0 if wall == "loss" else 500.0, abs=1.0)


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
