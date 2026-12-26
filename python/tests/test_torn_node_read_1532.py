"""Every reader of a torn node takes its unknown, whatever the order (#1532).

A recirculation's tear has its Tt as an unknown of the solver. A node behind
it read that unknown where the propagation order put it first, and the Tt just
derived where the order put the tear first. The order follows the signs of the
flows, so the reversal of an unrelated element changed a node's gas: 412 K for
519 K at the issue's point. At a solution the two are equal.
"""

from __future__ import annotations

import random

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian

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

Y_AIR = cb.species.dry_air_mass()


def _net(links: list[tuple[str, str]]) -> FlowNetwork:
    g = FlowNetwork()
    g.add_node(MassFlowBoundary("S", m_dot=0.02, Tt=260.0, Y=Y_AIR))
    g.add_node(PressureBoundary("B", Pt=2e5, Tt=800.0, Y=Y_AIR))
    for p in sorted({n for link in links for n in link} - {"S", "B"}):
        g.add_node(PlenumNode(p))
    for name, (a, b) in zip("abcdefghijkl", links, strict=False):
        g.add_element(OrificeElement(name, a, b, Cd=0.6, diameter=0.02, correlation="fixed"))
    return g


ISSUE = [("S", "P1"), ("P1", "P2"), ("P2", "S"), ("P1", "B"), ("S", "P3"), ("P3", "B")]
FLOWS = {"a": 0.0164, "b": 0.0174, "c": -0.0102, "d": -0.0471, "f": -0.02}


def _at(s: NetworkSolver, flows: dict[str, float], tear: float) -> np.ndarray:
    x = np.array(s._build_x0())
    for name, m in flows.items():
        x[s._name_to_index[f"{name}.m_dot"]] = m
    for i in s._tear_index.values():
        x[i] = tear
    return x


def _gas(s: NetworkSolver, x: np.ndarray) -> dict[str, float]:
    ctx = EvalContext()
    s._propagate_states(x, with_relay=False, ctx=ctx)
    assert ctx.propagation_settled
    return {n: float(d.Tt) for n, d in ctx.nodes.items()}


def test_an_unrelated_reversal_leaves_the_gas_alone() -> None:
    s = NetworkSolver(_net(ISSUE))
    s._build_x0()
    assert list(s._tear_index) == ["P1"]
    forward, back = (_gas(s, _at(s, {**FLOWS, "e": e}, 500.0)) for e in (1e-9, -1e-9))
    assert forward["P2"] == pytest.approx(412.1, abs=0.1)
    assert back == pytest.approx(forward, abs=1e-4)


# A reader outside the tear's cycle, and one that a cycle through a pressure
# boundary put ahead of the tear: found by crossing every flow of random
# networks through zero.
@pytest.mark.parametrize(
    ("links", "flows", "crossing"),
    [
        (
            [
                ("S", "P0"),
                ("P4", "B"),
                ("P3", "B"),
                ("P1", "P2"),
                ("P2", "S"),
                ("B", "P1"),
                ("S", "P3"),
                ("P3", "P2"),
            ],
            {
                "a": 0.0469,
                "b": -0.0207,
                "d": -0.0376,
                "e": -0.0456,
                "f": -0.0492,
                "g": 0.01,
                "h": 0.0061,
            },
            "c",
        ),
        (
            [
                ("S", "P0"),
                ("P4", "B"),
                ("P4", "P0"),
                ("P0", "P4"),
                ("B", "P3"),
                ("P3", "P2"),
                ("P3", "P0"),
                ("S", "P4"),
                ("B", "P1"),
                ("P4", "P3"),
            ],
            {
                "a": -0.0023,
                "b": 0.008,
                "c": -0.0495,
                "d": -0.0095,
                "e": -0.0383,
                "f": -0.0286,
                "g": -0.0251,
                "i": -0.0442,
                "j": -0.0436,
            },
            "h",
        ),
    ],
    ids=["through a boundary", "outside the cycle"],
)
def test_from_outside_the_cycle_too(
    links: list[tuple[str, str]], flows: dict[str, float], crossing: str
) -> None:
    s = NetworkSolver(_net(links))
    s._build_x0()
    assert s._tear_index
    forward, back = (_gas(s, _at(s, {**flows, crossing: e}, 626.0)) for e in (1e-9, -1e-9))
    assert back == pytest.approx(forward, abs=1e-3)


def test_the_slopes_are_those_of_what_is_read() -> None:
    """The tear's unknown carries the reader's whole slope in Tt, on both
    sides of the crossing."""
    r = random.Random(1532)
    s = NetworkSolver(_net(ISSUE))
    s._build_x0()
    for _ in range(12):
        flows = {n: r.choice((-1, 1)) * r.uniform(0.005, 0.05) for n in "abcdef"}
        x = _at(s, flows, r.uniform(300.0, 700.0))
        for i, name in enumerate(s.unknown_names):
            if name.endswith((".P", ".Pt")):
                x[i] = 2e5 * r.uniform(0.95, 1.05)
        _, J = s._residuals_and_jacobian(x)
        J = np.asarray(J.todense() if hasattr(J, "todense") else J)
        fd = np.asarray(fd_jacobian(s, x))
        scale = np.maximum(np.max(np.abs(fd), axis=1, keepdims=True), 1e-12)
        assert np.max(np.abs(J - fd) / scale) < 1e-5
