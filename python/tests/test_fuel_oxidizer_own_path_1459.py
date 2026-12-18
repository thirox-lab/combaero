"""A fuel controller's oxidizer through a turbomachine it shares with
premixed fuel arrives at its own temperature (#1459).

The oxidizer's arriving state was the combustor's inflow less the fuel taken
out at the boundary's Tt: exact through adiabatic mixing, but a compressor
after a premix plenum then counted all of its work to the oxidizer. Air and
CH4 premixed and compressed at PR 4 read 478.19 K lean and 558.26 K rich;
air compressed alone reaches 470.05 K.

Ground truth: the compressor's own outlet state for air alone at the
plenum's inlet state (CompressorElement.outlet_stagnation).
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
    LosslessConnectionElement,
    NetworkMixtureState,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)

_AIR = list(cb.mole_to_mass(cb.species.dry_air()))
_CH4 = [0.0] * len(_AIR)
_CH4[cb.species_index_from_name("CH4")] = 1.0


def _net(branch: str, compressor: bool = True, premix: bool = True) -> FlowNetwork:
    """Air (1.5 bar, 300 K) and CH4 (300 K) into a premix plenum, then a
    compressor (PR 4, eta 0.85) or a plain connection, into the combustor;
    out through an orifice to 3 bar (1 bar without the compressor); target
    1600 K. ``premix=False`` injects the fuel at the combustor instead."""

    def orf(eid: str, a: str, b: str, d: float) -> OrificeElement:
        return OrificeElement(eid, a, b, Cd=0.7, diameter=d, correlation="fixed")

    g = FlowNetwork()
    g.add_node(PressureBoundary("air", Pt=1.5e5, Tt=300.0, Y=_AIR))
    g.add_node(PlenumNode("pre"))
    g.add_node(PlenumNode("cmb_in"))
    g.add_node(CombustorNode("cmb"))
    g.add_node(PressureBoundary("out", Pt=3e5 if compressor else 1e5, Tt=300.0, Y=_AIR))
    g.add_node(
        FuelBoundary("fuel", combustor="cmb", Tt_target=1600.0, Tt=300.0, Y=_CH4, branch=branch)
    )
    g.add_element(orf("ea", "air", "pre", 0.03))
    g.add_element(orf("ef", "fuel", "pre" if premix else "cmb", 0.01))
    if compressor:
        g.add_element(CompressorElement("comp", "pre", "cmb_in", pressure_ratio=4.0, eta_is=0.85))
    else:
        g.add_element(LosslessConnectionElement("comp", "pre", "cmb_in"))
    g.add_element(LosslessConnectionElement("l", "cmb_in", "cmb"))
    g.add_element(orf("eo", "cmb", "out", 0.03))
    return g


def _air_compressed_alone() -> float:
    comp = CompressorElement("c", "a", "b", pressure_ratio=4.0, eta_is=0.85)
    state = NetworkMixtureState(P=1.5e5, Pt=1.5e5, Tt=300.0, Y=_AIR)
    return float(comp.outlet_stagnation(state)[0])


@pytest.mark.parametrize("branch", ["lean", "rich"])
def test_the_oxidizer_through_a_shared_compressor_is_air_compressed_alone(branch: str) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(_net(branch)).solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    assert r["fuel.Tt_without_fuel"] == pytest.approx(_air_compressed_alone(), rel=1e-9)


@pytest.mark.parametrize(("compressor", "premix"), [(False, True), (True, False)])
def test_no_shared_machine_keeps_the_subtraction(compressor: bool, premix: bool) -> None:
    """A premix with no machine after it, or fuel injected at the combustor
    behind a compressor on the air alone: the oxidizer is the air as it
    arrives (300 K adiabatic; compressed alone), as before."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(_net("lean", compressor=compressor, premix=premix)).solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    expected = _air_compressed_alone() if compressor else 300.0
    assert r["fuel.Tt_without_fuel"] == pytest.approx(expected, rel=1e-9)
