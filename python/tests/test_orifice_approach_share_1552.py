"""Every orifice at a node draws the same part of the pipes' gas (#1552).

What enters a node mixes there. An orifice's approach followed a pipe's flow
over the orifice's own, so each of several orifices counted the whole of it,
and other feeds' gas as the pipe's: a node with a feed at rest, a pipe and
three orifices had two solutions, one 90 % above the other.
"""

from __future__ import annotations

import copy
import math
import pickle
import warnings

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    FlowNetwork,
    MassFlowBoundary,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)
from combaero.network.orifice_approach import BETA_LIMIT

Y_AIR = list(cb.species.dry_air_mass())
BORE, PIPE = 0.027, 0.03


def _boundary(g: FlowNetwork, name: str, Pt: float) -> None:
    g.add_node(PressureBoundary(name, Pt=Pt, Tt=400.0, Y=Y_AIR))


def _node(P1: float, n: int, feed: float, runs: bool = False, bore: float = BORE) -> FlowNetwork:
    """2.0e5 Pa through a hole at rest and P1 through a pipe into v, n orifices
    out of it, each to a place of its own (else they are one plate, #1568):
    into a pipe if ``runs``."""
    g = FlowNetwork()
    _boundary(g, "p", P1)
    _boundary(g, "o", 1.6e5)
    g.add_node(PlenumNode("v"))
    if feed > 0.0:
        _boundary(g, "a", 2.0e5)
        g.add_element(
            OrificeElement("f", "a", "v", Cd=0.7, diameter=feed, correlation="fixed", in_pipe=False)
        )
    g.add_element(ChannelElement("t", "p", "v", length=0.1, diameter=PIPE))
    for i in range(n):
        end = f"o{i}" if i else "o"
        if i and not runs:
            _boundary(g, end, 1.6e5)
        if runs:
            end = f"w{i}"
            g.add_node(PlenumNode(end))
            g.add_element(ChannelElement(f"r{i}", end, "o", length=0.1, diameter=1.25 * bore))
        g.add_element(OrificeElement(f"x{i}", "v", end, Cd=0.7, diameter=bore, correlation="fixed"))
    return g


def _solve(g: FlowNetwork, x0: np.ndarray | None = None) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(g).solve(x0=x0)
    assert r["__success__"], r["__message__"]
    return r


@pytest.mark.parametrize(
    ("n", "feed", "runs", "P1"),
    [(3, 0.065, True, 192705.0), (6, 0.09, False, 192764.0)],
    ids=["three runs", "six holes"],
)
def test_one_solution_from_either_side(n: int, feed: float, runs: bool, P1: float) -> None:
    ends = []
    for start in (P1 - 5e3, P1 + 8e3):
        x: np.ndarray | None = None
        for P in np.linspace(start, P1, 9):
            r = _solve(_node(float(P), n, feed, runs), x)
            x = np.array(r["__x_solution__"], dtype=float)
        ends.append(r["x0.m_dot"])
    cold = _solve(_node(P1, n, feed, runs))
    assert ends == pytest.approx([cold["x0.m_dot"]] * 2, rel=1e-7)


@pytest.mark.parametrize("n", [1, 2, 5])
def test_the_share_is_the_pipes_part_of_what_enters(n: int) -> None:
    r = _solve(_node(1.995e5, n, 0.03, bore=0.015))
    part = r["t.m_dot"] / (r["t.m_dot"] + r["f.m_dot"])
    assert 0.1 < part < 0.95
    # The hole's own part of the pipe's section is an nth (#1574), up to the limit.
    beta = min(0.015 / PIPE * math.sqrt(n), BETA_LIMIT)
    for i in range(n):
        assert r[f"x{i}.beta_flow"] == pytest.approx(part**0.75 * beta, rel=1e-6)


def test_a_pipe_alone_brings_each_of_them_its_whole_velocity() -> None:
    """The one they all draw (#1574)."""
    for n in (1, 2, 4):
        r = _solve(_node(1.97e5, n, 0.0, bore=0.012))
        assert r["x0.beta_flow"] == pytest.approx(0.012 / PIPE * math.sqrt(n), rel=1e-9)


def test_a_reservoir_is_at_rest() -> None:
    """A pipe into a node held at its pressure brings an orifice from it
    nothing."""

    def net(pipe: bool) -> FlowNetwork:
        g = FlowNetwork()
        _boundary(g, "v", 1.8e5)
        _boundary(g, "o", 1.6e5)
        g.add_element(OrificeElement("x", "v", "o", Cd=0.7, diameter=0.02, correlation="fixed"))
        if pipe:
            _boundary(g, "p", 1.9e5)
            g.add_element(ChannelElement("t", "p", "v", length=0.1, diameter=PIPE))
        return g

    fed, alone = _solve(net(True)), _solve(net(False))
    assert fed["t.m_dot"] > fed["x.m_dot"] > 0.0
    assert fed["x.beta_flow"] == 0.0
    assert fed["x.m_dot"] == pytest.approx(alone["x.m_dot"], rel=1e-12)


@pytest.mark.parametrize("how", ["pickle", "deepcopy"])
def test_a_solved_network_can_be_copied(how: str) -> None:
    """The copy's flow boundary is the one its own orifice reads."""
    g = _node(1.97e5, 2, 0.03)
    g.nodes["v"] = MassFlowBoundary("v", m_dot=0.05, Tt=400.0, Y=Y_AIR)
    _solve(g)
    other = pickle.loads(pickle.dumps(g)) if how == "pickle" else copy.deepcopy(g)
    side = other.elements["x0"]._approach_sides[0]
    assert side.supply is other.nodes["v"]
    other.nodes["v"].m_dot = 0.02
    r = _solve(other)
    part = r["t.m_dot"] / (r["t.m_dot"] + r["f.m_dot"] + 0.02)
    assert r["x0.beta_flow"] == pytest.approx(part**0.75 * 0.9, rel=1e-6)


def test_a_subclass_of_a_flow_boundary_supplies_its_flow() -> None:
    class Bleed(MassFlowBoundary):
        pass

    flows = []
    for cls in (MassFlowBoundary, Bleed):
        g = _node(1.95e5, 1, 0.01, bore=0.02)
        g.nodes["v"] = cls("v", m_dot=0.02, Tt=400.0, Y=Y_AIR)
        flows.append(_solve(g)["x0.beta_flow"])
    assert flows[1] == flows[0] > 0.3


@pytest.mark.parametrize("start", [1e-14, 1e-11, 1e-8])
def test_a_start_of_almost_no_flow_solves(start: float) -> None:
    """The pipe's part of what enters is a ratio: at such a start it has no
    slope to solve with, below ``JET_RE_MIN``."""
    for n, feed, bore in ((3, 0.03, 0.015), (2, 0.05, 0.02)):
        cold = _solve(_node(1.96e5, n, feed, bore=bore))
        s = NetworkSolver(_node(1.96e5, n, feed, bore=bore))
        s.network.resolve_all_topology()
        x0 = np.array(s._build_x0(), dtype=float)
        x0[["m_dot" in name for name in s.unknown_names]] = start
        r = _solve(_node(1.96e5, n, feed, bore=bore), x0)
        assert r["x0.m_dot"] == pytest.approx(cold["x0.m_dot"], rel=1e-7)
