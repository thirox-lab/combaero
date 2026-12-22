"""A node's inflows are the propagation's own record (``ctx.arrivals``).

The fuel controller, the second law and the heat checks read what arrives at
a node. They used to re-trace it from the network and x, a second copy of
the propagation's mixing rules that each new way of carrying flow broke
(#1436 a merging tee's branch leg, #1443 a compressor's outlet Tt). The pass
now writes down what it mixes, and every reader takes that.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from test_fuel_oxidizer_own_path_1459 import _loop as _premix_loop
from test_recirculation_tear_1451 import _loop as _tank_loop

import combaero as cb
from combaero.network import (
    FlowNetwork,
    MassFlowBoundary,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)
from combaero.network._eval_context import EvalContext


def _solved(net):  # noqa: ANN001, ANN202
    s = NetworkSolver(net)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60)
    assert r["__success__"], r["__message__"]
    return s, np.array(r["__x_solution__"], dtype=float)


def _propagated(s: NetworkSolver, x: np.ndarray) -> EvalContext:
    ctx = EvalContext()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
    return ctx


def test_inflows_need_a_propagation() -> None:
    """Nothing is re-derived: an evaluation that has not propagated has no
    inflows to give, and says so rather than returning none."""
    s, _ = _solved(_tank_loop(-50.0))
    with pytest.raises(RuntimeError, match="no propagation"):
        s._node_inflows("N1", EvalContext())  # noqa: SLF001


def test_a_torn_node_arrives_as_the_pass_mixed_it() -> None:
    """A torn node's stream carries its tear unknown, the Tt the pass mixed
    downstream and the residual uses, not the Tt it derives (off a root the
    two differ by the tear's residual)."""
    s, x = _solved(_premix_loop("lean", exhaust=True))
    (tear, i_tear), *_ = s._tear_index.items()  # noqa: SLF001
    x[i_tear] += 7.0
    ctx = _propagated(s, x)
    streams = [
        (Tt, src)
        for nid in s.network.nodes
        if nid != tear
        for _, Tt, _, src in s._node_inflow_streams(nid, ctx)  # noqa: SLF001
        if src == tear
    ]
    assert streams
    for Tt, _ in streams:
        assert Tt == x[i_tear]
    assert abs(ctx.nodes[tear].Tt - x[i_tear]) > 1.0


def test_a_zero_flow_feed_arrives_at_its_flow_not_its_weight() -> None:
    """A zero-flow feed (#1500) mixes in at a weight below the node's other
    flow, but what arrives is its flow: the mass the heat checks and the
    fuel controller count."""
    s, x = _solved(_tank_loop(-50.0))
    assert s._zero_flow_feeds == {"et": "N1"}  # noqa: SLF001
    x[s.unknown_names.index("et.m_dot")] = 1e-6
    ctx = _propagated(s, x)
    (feed,) = [a for a in ctx.arrivals["N1"] if a.elem is not None and a.elem.id == "et"]
    assert feed.m == 1e-6
    assert 0.0 < feed.weight < 0.5 * feed.m
    assert 1e-6 in [m for m, _, _ in s._node_inflows("N1", ctx)]  # noqa: SLF001


def test_a_two_port_element_at_exactly_zero_flow_delivers_no_stream() -> None:
    """It has no sign to deliver by: listed in the pass's record at weight
    0, it is no inflow (the #1245 sweep points rely on it)."""
    s, x = _solved(_tank_loop(-50.0))
    x[s.unknown_names.index("et.m_dot")] = 0.0
    ctx = _propagated(s, x)
    assert any(a.elem is not None and a.elem.id == "et" for a in ctx.arrivals["N1"])
    assert "tank" not in [src for *_, src in s._node_inflow_streams("N1", ctx)]  # noqa: SLF001


def test_an_inline_injection_arrives_from_outside() -> None:
    """An inline MassFlowBoundary's own stream comes from no node (source
    None): read as coming from itself, the premix fraction and the fuel-only
    walk would count it as a stream around a loop through the node."""
    air = list(cb.mole_to_mass(cb.species.dry_air()))
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=2e5, Tt=300.0, Y=air))
    g.add_node(MassFlowBoundary("M", m_dot=0.01, Tt=400.0, Y=air))
    g.add_node(PlenumNode("p"))
    g.add_node(PressureBoundary("o", Pt=1e5, Tt=300.0, Y=air))
    g.add_element(OrificeElement("e1", "a", "M", Cd=0.7, diameter=0.01, correlation="fixed"))
    g.add_element(OrificeElement("e2", "M", "p", Cd=0.7, diameter=0.012, correlation="fixed"))
    g.add_element(OrificeElement("e3", "p", "o", Cd=0.7, diameter=0.012, correlation="fixed"))
    s, x = _solved(g)
    streams = s._node_inflow_streams("M", _propagated(s, x))  # noqa: SLF001
    assert sorted((src or "", Tt) for _, Tt, _, src in streams) == [("", 400.0), ("a", 300.0)]


def test_an_inline_injection_arrives_when_every_leg_flows_out() -> None:
    """Its upstream element reversed, an inline MassFlowBoundary takes no
    stream from the network, but its own injection still arrives."""
    air = list(cb.mole_to_mass(cb.species.dry_air()))
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=1e5, Tt=300.0, Y=air))
    g.add_node(MassFlowBoundary("M", m_dot=0.05, Tt=700.0, Y=air))
    g.add_node(PressureBoundary("o", Pt=1e5, Tt=300.0, Y=air))
    g.add_element(OrificeElement("e1", "a", "M", Cd=0.7, diameter=0.012, correlation="fixed"))
    g.add_element(OrificeElement("e2", "M", "o", Cd=0.7, diameter=0.012, correlation="fixed"))
    s, x = _solved(g)
    assert x[s.unknown_names.index("e1.m_dot")] < 0.0
    streams = s._node_inflow_streams("M", _propagated(s, x))  # noqa: SLF001
    assert [(m, Tt, src) for m, Tt, _, src in streams] == [(0.05, 700.0, None)]


def test_a_fuel_start_is_kept_by_the_solver_not_the_node() -> None:
    """The start's oxidizer and note belong to the solve that made them: two
    solvers of one network each keep their own, and the user's node holds
    neither."""
    net = _premix_loop("lean", exhaust=False)
    a, _ = _solved(net)
    b = NetworkSolver(net)
    b._build_x0()  # noqa: SLF001
    (fid,) = a._fuel_starts  # noqa: SLF001
    assert a._fuel_starts[fid] is not b._fuel_starts[fid]  # noqa: SLF001
    assert a._fuel_starts[fid].oxidizer  # noqa: SLF001
    node = net.nodes[fid]
    assert not hasattr(node, "_start_oxidizer")
    assert not hasattr(node, "_guess_note")
