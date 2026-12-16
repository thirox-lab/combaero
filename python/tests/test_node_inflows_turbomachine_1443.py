"""A node's inflows carry a turbomachine's stream at its outlet stagnation Tt,
as the propagation mixes it (#1443).

``NetworkSolver._node_inflows`` took every stream at its source node's Tt. The
propagation mixes a compressor's stream at its outlet (``outlet_stagnation``),
so the solved states were right. But what reads the inflows was not:
- a compressor-fed combustor's fuel controller read its oxidizer at the
  compressor's inlet: 300 K against 470 K, ``Tt_without_fuel`` 300 K, and the
  fuel-fixed retry would have re-sized the fuel 13 % high;
- a compressor-fed node's reported ``Q_fraction`` was 87 W where its fraction
  EnergyBoundary applies 8,142 W.
"""

from __future__ import annotations

import warnings

import pytest

import combaero as cb
import combaero.network as cbn
from combaero.network import NetworkSolver

_Y_AIR = list(cb.species.dry_air_mass())


def _compressor_into(node: cbn.NetworkNode, extra: list) -> cbn.FlowNetwork:
    """Air (1.5 bar, 300 K) -> orifice -> plenum -> compressor (PR 4, eta 0.85)
    -> ``node`` -> orifice -> 3 bar outlet."""
    g = cbn.FlowNetwork()
    g.add_node(cbn.PressureBoundary("air", Pt=1.5e5, Tt=300.0, Y=_Y_AIR))
    g.add_node(cbn.PlenumNode("airp"))
    g.add_node(node)
    g.add_node(cbn.PressureBoundary("out", Pt=3e5, Tt=300.0, Y=_Y_AIR))
    orifice = {"Cd": 0.8, "correlation": "fixed", "in_pipe": False}
    g.add_element(cbn.OrificeElement("a_in", "air", "airp", diameter=0.05, **orifice))
    g.add_element(cbn.CompressorElement("comp", "airp", node.id, pressure_ratio=4.0, eta_is=0.85))
    g.add_element(cbn.OrificeElement("e_out", node.id, "out", diameter=0.03, **orifice))
    for item in extra:
        (g.add_node if isinstance(item, cbn.NetworkNode) else g.add_element)(item)
    return g


def _solve(g: cbn.FlowNetwork) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60.0)
    assert r["__converged__"], r["__message__"]
    return s, r


def test_fuel_controller_reads_the_compressor_outlet() -> None:
    """CH4 to 1600 K in a combustor fed by the compressor: the oxidizer the
    controller reads, and its Tt_without_fuel, are at the compressor's
    outlet Tt (470.05 K), not its inlet (300 K)."""
    Y_f = list(cb.species.to_mass(cb.species.pure_species("CH4")))
    fuel = cbn.FuelBoundary("fuel", combustor="burner", Tt_target=1600.0, Tt=300.0, Y=Y_f)
    inj = cbn.OrificeElement(
        "inj", "fuel", "burner", Cd=0.8, diameter=0.005, correlation="fixed", in_pipe=False
    )
    s, r = _solve(_compressor_into(cbn.CombustorNode("burner", method="complete"), [fuel, inj]))
    Tt_out = r["comp.Tt_out"]
    assert Tt_out == pytest.approx(470.05, abs=0.01)
    assert r["fuel.Tt_without_fuel"] == pytest.approx(Tt_out, rel=1e-12)
    streams, _ = s._fuel_inflows(s.network.nodes["fuel"], r["__x_solution__"])  # noqa: SLF001
    assert len(streams) == 1
    assert streams[0][1] == pytest.approx(Tt_out, rel=1e-12)


def test_fraction_heat_reported_at_the_compressor_outlet() -> None:
    """A fraction of 0.1 of the sensible enthalpy the compressor delivers:
    the reported Q_fraction is 0.1 m (h(Tt_out) - h_ref)."""
    node = cbn.PlenumNode("hot")
    node.add_energy_boundary(cbn.EnergyBoundary("f", fraction=0.1))
    _, r = _solve(_compressor_into(node, []))
    X = cb.species.dry_air()
    expected = (
        0.1
        * r["comp.m_dot"]
        * (cb.h_mass(r["comp.Tt_out"], X) - cb.h_mass(cb.SENSIBLE_ENTHALPY_REF_T, X))
    )
    assert r["hot.Q_fraction"] == pytest.approx(expected, rel=1e-9)
