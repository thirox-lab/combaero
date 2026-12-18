"""A network whose unknown names collide is refused at build (#1472).

Two EnergyBoundary(Tt_target) objects with one id on two plenums gave two
"heater.Q" unknowns; the name-to-index map kept one, and the solve stalled
(no_progress, a.Tt 300 K against its 500 K target) instead of refusing.
"""

from __future__ import annotations

import warnings

import pytest

from combaero.network import (
    EnergyBoundary,
    FlowNetwork,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)


def _net(id_a: str, id_b: str) -> FlowNetwork:
    g = FlowNetwork()
    g.add_node(PressureBoundary("in", Pt=2e5, Tt=300.0))
    a, b = PlenumNode("a"), PlenumNode("b")
    a.energy_boundaries.append(EnergyBoundary(id_a, Tt_target=500.0))
    b.energy_boundaries.append(EnergyBoundary(id_b, Tt_target=700.0))
    g.add_node(a)
    g.add_node(b)
    g.add_node(PressureBoundary("out", Pt=1e5, Tt=300.0))
    g.add_element(OrificeElement("o1", "in", "a", Cd=0.7, diameter=0.01, correlation="fixed"))
    g.add_element(OrificeElement("o2", "a", "b", Cd=0.7, diameter=0.01, correlation="fixed"))
    g.add_element(OrificeElement("o3", "b", "out", Cd=0.7, diameter=0.01, correlation="fixed"))
    return g


def test_two_boundaries_with_one_id_are_refused() -> None:
    with pytest.raises(ValueError, match=r"'heater\.Q' from a, b"):
        NetworkSolver(_net("heater", "heater")).solve()


def test_distinct_ids_solve() -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(_net("h1", "h2")).solve()
    assert r["__success__"], r["__message__"]
    assert r["a.Tt"] == pytest.approx(500.0, abs=1e-6)
    assert r["b.Tt"] == pytest.approx(700.0, abs=1e-6)
