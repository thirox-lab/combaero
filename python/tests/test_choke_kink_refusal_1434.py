"""A flow imposed just above an orifice's choked flow has no root (#1434).

in (Pt 1.5e5 Pa, 300 K) -> orifice A (Cd 0.7, 50 mm) -> plenum n -> orifice B
(Cd 0.7, 2 mm) -> MassFlowBoundary exit drawing k * M_STAR. B chokes at
7.698062e-4 kg/s (the same chain into 1500 Pa), so for k above about
0.999995 no state carries the drawn flow.

Before #1464 the solve reported success at k 1.0001 .. 1.001 (4 of 42 cases
over k 1.0001 .. 1.05 and A bores 50, 10 and 4 mm, all at 50 mm): just past
the kink the Gauss-Newton model reaches zero by stepping across it, so
#1433's root-reach check passed a point whose B row was off by up to 1.4e-3
of its flow. #1464's scaled acceptance (max|F/D_f| <= 1e-5 at the candidate
point) refuses them: their scaled residuals are 1.05e-4 .. 1.38e-3.

What stays accepted is within that tolerance: draws up to k 1.00001 (1.5e-5
above the choked flow) converge to a flow at most 1e-5 above it. With the
gate off (1e9) the solve accepts k 1.00001 .. 1.001 again, and both tests
fail.
"""

from __future__ import annotations

import warnings

import pytest

from combaero.network import (
    FlowNetwork,
    MassFlowBoundary,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)

#: B's choked flow as the issue measured it [kg/s] (5e-6 above the chain's).
M_STAR = 7.6981e-4


def _chain(k: float) -> FlowNetwork:
    g = FlowNetwork()
    g.add_node(PressureBoundary("in", Pt=1.5e5, Tt=300.0))
    g.add_node(PlenumNode("n"))
    g.add_node(MassFlowBoundary("exit", m_dot=k * M_STAR))
    g.add_element(OrificeElement("A", "in", "n", Cd=0.7, diameter=50e-3, correlation="fixed"))
    g.add_element(OrificeElement("B", "n", "exit", Cd=0.7, diameter=2e-3, correlation="fixed"))
    return g


def _solve(k: float) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return NetworkSolver(_chain(k)).solve()


@pytest.mark.parametrize("k", [1.0001, 1.0002, 1.0007, 1.001])
def test_a_flow_past_the_choke_is_refused(k: float) -> None:
    """The four draws main accepted before #1464: no root, so no success."""
    r = _solve(k)
    assert not r["__success__"], (k, r["__outcome__"], r.get("B.m_dot"))


def _choked_flow() -> float:
    """B's choked flow [kg/s]: the same chain into a 1500 Pa PressureBoundary
    (pressure ratio 0.01, far down the flat part)."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("in", Pt=1.5e5, Tt=300.0))
    g.add_node(PlenumNode("n"))
    g.add_node(PressureBoundary("exit", Pt=1500.0, Tt=300.0))
    g.add_element(OrificeElement("A", "in", "n", Cd=0.7, diameter=50e-3, correlation="fixed"))
    g.add_element(OrificeElement("B", "n", "exit", Cd=0.7, diameter=2e-3, correlation="fixed"))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(g).solve()
    assert r["__success__"]
    return float(r["B.m_dot"])


@pytest.mark.parametrize(
    "k", [0.99, 0.999, 0.9999, 1.000002, 1.000005, 1.00001, 1.00002, 1.0007, 1.001]
)
def test_an_accepted_point_stays_within_the_choked_flow(k: float) -> None:
    """Below the choke the solve converges (the control). Wherever a solve
    is accepted, its flow is at most the choked flow plus the acceptance
    tolerance (1e-5 of it); the issue's accepted points were 5e-4 .. 1.4e-3
    above."""
    r = _solve(k)
    if k < 1.0:
        assert r["__success__"], (k, r["__outcome__"])
    if r["__success__"]:
        assert float(r["B.m_dot"]) <= _choked_flow() * (1.0 + 1e-5), (k, r["B.m_dot"])
