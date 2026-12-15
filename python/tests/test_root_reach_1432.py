"""A success must have a root within one Newton step (#1432).

The success test was |F| <= 1e-3 on the raw residual, Pa and kg/s rows
mixed: a kg/s row at 1e-3 accepts any mass imbalance below 1 g/s. One
orifice into a MassFlowBoundary imposing more than the orifice's choked flow
has no root, yet it "converged" at 15 to 1500 Pa with the orifice passing
0.83 of the imposed flow (1.5 times choked). Such a point is a minimum of
|F|: the Gauss-Newton model from it does not reach zero, max |F + J dx| (in
the solve's scaled variables) staying at the imbalance itself, (k - 1) / 2 of
the flow for k times choked. A success now needs that below
_ROOT_REACH_TOL (1e-4); every genuine root measured lies at or below 1.1e-6.
"""

from __future__ import annotations

import warnings

import pytest
from test_lossless_loop_988 import Y_AIR, _orifice, _pb

from combaero.network import FlowNetwork, MassFlowBoundary, NetworkSolver


def _solve(g: FlowNetwork, **kw: object) -> dict:
    s = NetworkSolver(g)
    s.raise_internal_errors = False
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return s.solve(**kw)


def _choked_flow(p_in: float) -> float:
    """The orifice's flow at p_in into 1 % of it: choked."""
    g = FlowNetwork()
    g.add_node(_pb("in", p_in))
    g.add_node(_pb("out", 0.01 * p_in))
    g.add_element(_orifice("e", "in", "out"))
    r = _solve(g)
    assert r["__success__"], r["__message__"]
    return r["e.m_dot"]


def _into_a_flow_sink(p_in: float, m: float) -> FlowNetwork:
    g = FlowNetwork()
    g.add_node(_pb("in", p_in))
    g.add_node(MassFlowBoundary("exit", m_dot=m, Tt=300.0, Y=Y_AIR))
    g.add_element(_orifice("e", "in", "exit"))
    return g


@pytest.mark.parametrize("p_in", [15.0, 150.0, 1500.0])
@pytest.mark.parametrize("k", [1.001, 1.5])
def test_an_imposed_flow_past_choking_is_no_solution(p_in: float, k: float) -> None:
    """k times the choked flow has no root. On main every one of these
    "converged", the orifice passing 1 / k of the flow (0.9995 at k = 1.001,
    0.833 at 1.5). The gate sees (k - 1) / 2: 5e-4 at k = 1.001, so this
    binds the tolerance below 5e-4."""
    m = k * _choked_flow(p_in)
    r = _solve(_into_a_flow_sink(p_in, m))
    assert not r["__success__"], (r["__message__"], r["e.m_dot"] / m)


@pytest.mark.parametrize("p_in", [15.0, 1500.0])
def test_a_flow_below_choking_still_solves_exactly(p_in: float) -> None:
    """At 0.99 times the choked flow there is a root; it is reached to
    rounding (with the default retries, as on main) and the orifice passes
    all of the imposed flow."""
    m = 0.99 * _choked_flow(p_in)
    r = _solve(_into_a_flow_sink(p_in, m))
    assert r["__success__"], r["__message__"]
    assert r["e.m_dot"] == pytest.approx(m, rel=1e-9)
