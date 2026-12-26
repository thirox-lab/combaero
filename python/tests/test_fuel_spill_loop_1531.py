"""Compressed fuel that spills back round its compressor is fuel alone (#1531).

The two nodes of the loop feed each other, and the search for the nodes that
hold fuel alone grew from the boundary, so it never took them in. The
oxidizer's own temperature, ``Tt_without_fuel``, then carried the fuel
compressor's work: up to 1008 K for air at 600 K that passes no machine.
"""

from __future__ import annotations

import warnings

import pytest

import combaero as cb
from combaero.network import (
    CombustorNode,
    CompressorElement,
    FlowNetwork,
    FuelBoundary,
    IdealMomentumTeeElement,
    LosslessConnectionElement,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)
from combaero.network._eval_context import EvalContext

_AIR = list(cb.species.dry_air_mass())
_CH4 = [0.0] * len(_AIR)
_CH4[cb.species_index_from_name("CH4")] = 1.0


def _net(pressure_ratio: float, target: float, method: str, tee: bool = False) -> FlowNetwork:
    def orifice(eid: str, a: str, b: str, d: float) -> OrificeElement:
        return OrificeElement(eid, a, b, Cd=0.7, diameter=d, correlation="fixed")

    g = FlowNetwork()
    g.add_node(PressureBoundary("air", Pt=3e5, Tt=600.0, Y=_AIR))
    g.add_node(PressureBoundary("o", Pt=1e5, Tt=300.0, Y=_AIR))
    g.add_node(FuelBoundary("F", combustor="B", Tt_target=target, Tt=300.0, Y=_CH4, branch="rich"))
    g.add_node(CombustorNode("B", method=method))
    g.add_node(PlenumNode("x"))
    # A tee's ports are momentum chambers.
    port = MomentumChamberNode if tee else PlenumNode
    for name in ("c", "s", "d") if tee else ("c",):
        g.add_node(port(name))
    g.add_element(LosslessConnectionElement("l", "F", "x"))
    g.add_element(CompressorElement("comp", "x", "c", pressure_ratio=pressure_ratio, eta_is=0.8))
    g.add_element(orifice("ea", "air", "B", 0.03))
    g.add_element(orifice("eo", "B", "o", 0.04))
    if tee:
        # The spill leaves the delivery line through a tee.
        g.add_element(
            IdealMomentumTeeElement(
                "t",
                inlet_nodes=["c"],
                outlet_nodes=["d", "s"],
                inlet_angles_deg=[0.0],
                outlet_angles_deg=[0.0, 90.0],
                port_areas=[1e-3] * 3,
            )
        )
        g.add_element(orifice("ef", "d", "B", 0.01))
        g.add_element(orifice("spill", "s", "x", 0.004))
    else:
        g.add_element(orifice("ef", "c", "B", 0.01))
        g.add_element(orifice("spill", "c", "x", 0.004))
    return g


def _solve(g: FlowNetwork) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(g).solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    return r


@pytest.mark.parametrize(
    ("pressure_ratio", "target", "method"),
    [
        (2.0, 1500.0, "complete"),
        (5.0, 1500.0, "complete"),
        (15.0, 1500.0, "complete"),
        (15.0, 1000.0, "equilibrium"),
    ],
)
def test_the_oxidizer_passes_no_machine(pressure_ratio: float, target: float, method: str) -> None:
    r = _solve(_net(pressure_ratio, target, method))
    assert r["spill.m_dot"] > 0.0
    assert r["F.Tt_without_fuel"] == pytest.approx(600.0, abs=0.05)


def test_a_spill_through_a_junction() -> None:
    r = _solve(_net(5.0, 1500.0, "complete", tee=True))
    assert r["F.Tt_without_fuel"] == pytest.approx(600.0, abs=0.05)


@pytest.mark.parametrize(
    ("streams", "expected"),
    [
        ({"x": ["F", "c"], "c": ["x"]}, {"F", "x", "c"}),
        # Air into the loop: none of it is fuel alone.
        ({"x": ["F", "c", None], "c": ["x"]}, {"F"}),
        ({"x": ["F", "c"], "c": ["x", "B"]}, {"F"}),
        # A loop turning by itself, at an iterate: it holds whatever was in it.
        ({"x": ["c"], "c": ["x"]}, {"F"}),
        ({"x": ["F"], "c": []}, {"F", "x"}),
    ],
    ids=["spill", "air into it", "exhaust into it", "cut off", "nothing passes"],
)
def test_which_nodes_hold_fuel_alone(
    monkeypatch: pytest.MonkeyPatch, streams: dict[str, list], expected: set[str]
) -> None:
    g = _net(5.0, 1500.0, "complete")
    s = NetworkSolver(g)
    s._build_x0()
    monkeypatch.setattr(
        s,
        "_node_inflow_streams",
        lambda nid, ctx: [(1.0, 300.0, _CH4, src) for src in streams.get(nid, [])],
    )
    assert s._fuel_only_nodes(g.nodes["F"], ctx=EvalContext()) == expected
