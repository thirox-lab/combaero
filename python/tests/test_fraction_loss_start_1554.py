"""A fraction loss between two given pressures starts below its design flow.

Above ``m_ref`` the loss is xi Pt at any flow: its row does not move with the
flow, and a solve that started there had no slope to come back by (#1554).
"""

from __future__ import annotations

import math

import pytest

import combaero as cb
from combaero.network import (
    ConstantFractionLoss,
    FlowNetwork,
    NetworkSolver,
    OrificeElement,
    PressureBoundary,
    PressureLossElement,
)

Y_AIR = list(cb.species.dry_air_mass())
XI = 0.01


def _net(drop: float, flux_ref: float, d: float, coupling: str = "total") -> FlowNetwork:
    """``drop`` [Pa] drives from b to a where it is negative."""
    g = FlowNetwork()
    for name, Pt in (("a", 1e5 + min(drop, 0.0)), ("b", 1e5 - max(drop, 0.0))):
        g.add_node(PressureBoundary(name, Pt=Pt, Tt=300.0, Y=Y_AIR, coupling=coupling))
    area = math.pi / 4.0 * d * d
    loss = ConstantFractionLoss(xi=XI, m_ref=flux_ref * area)
    g.add_element(PressureLossElement("loss", "a", "b", loss, area=area))
    return g


@pytest.mark.parametrize("flux_ref", [2.0, 20.0, 200.0])
@pytest.mark.parametrize("d", [1e-3, 0.1])
@pytest.mark.parametrize("drop", [-900.0, -500.0, -50.0, 50.0, 500.0, 990.0])
def test_it_solves_from_cold(drop: float, d: float, flux_ref: float) -> None:
    m_ref = flux_ref * math.pi / 4.0 * d * d
    r = NetworkSolver(_net(drop, flux_ref, d)).solve(timeout=10.0)
    assert r["__success__"], r["__message__"]
    share = r["loss.m_dot"] / m_ref
    # The loss fades below m_ref as 1 - (1 - r^2)^3 of xi Pt; Pt upstream 1e5.
    assert 1.0 - (1.0 - share * share) ** 3 == pytest.approx(abs(drop) / (XI * 1e5), rel=1e-3)
    assert math.copysign(1.0, share) == math.copysign(1.0, drop)


def test_it_starts_below_its_design_flow() -> None:
    s = NetworkSolver(_net(300.0, 2.0, 0.1))
    x0 = s._build_x0()
    m_ref = 2.0 * math.pi / 4.0 * 0.01
    assert 0.0 < x0[s.unknown_names.index("loss.m_dot")] < m_ref


def test_a_neighbour_between_the_same_boundaries_keeps_its_solution() -> None:
    def flow(with_loss: bool) -> float:
        g = _net(500.0, 20.0, 0.01)
        if not with_loss:
            del g.elements["loss"]
            g._upstream_of_node["b"].remove("loss")
            g._downstream_of_node["a"].remove("loss")
        g.add_element(OrificeElement("o", "a", "b", Cd=0.6, diameter=0.01, correlation="fixed"))
        r = NetworkSolver(g).solve(timeout=10.0)
        assert r["__success__"], r["__message__"]
        return r["o.m_dot"]

    assert flow(True) == pytest.approx(flow(False), rel=1e-6)


@pytest.mark.parametrize("drop", [-3000.0, -500.0, 50.0, 3000.0])
def test_static_boundaries_still_solve(drop: float) -> None:
    r = NetworkSolver(_net(drop, 20.0, 0.01, coupling="static")).solve(timeout=10.0)
    assert r["__success__"], r["__message__"]
