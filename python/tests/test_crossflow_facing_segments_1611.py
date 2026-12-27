"""Two crossflow segments declared towards each other are refused (#1611).

The station between them reads its neighbour's flow with the sign that segment
is declared in. Where only one named the other the network solved without a
word: a through-flow counted as two flows that meet, 5 to 9 % off.
"""

from __future__ import annotations

import pytest

import combaero as cb
from combaero.network import (
    CrossflowSegmentElement,
    FlowNetwork,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)

_AIR = cb.species.dry_air_mass()
_BLEED = cb.STATION_KAPPA_BLEED_BASSETT


def _net(s0: tuple, s1: tuple) -> FlowNetwork:
    """in 1.05 bar, st, out 1 bar; a hole at st. ``s0``, ``s1``: (from, to,
    keywords) of the two segments."""
    g = FlowNetwork()
    for n, P in (("in", 1.05e5), ("out", 1.0e5), ("side", 0.95e5)):
        g.add_node(PressureBoundary(n, Pt=P, Tt=400.0, Y=_AIR))
    g.add_node(PlenumNode("st"))
    for eid, (a, b, kw) in (("s0", s0), ("s1", s1)):
        g.add_element(CrossflowSegmentElement(eid, a, b, length=0.02, area=5e-4, **kw))
    g.add_element(OrificeElement("h", "st", "side", diameter=0.008, Cd=0.6, correlation="fixed"))
    return g


_FROM = {"from_kappa": _BLEED}
_TO = {"to_kappa": _BLEED}


@pytest.mark.parametrize(
    ("s0", "s1", "bad", "field"),
    [
        (("in", "st", _TO | {"next_seg": "s1"}), ("out", "st", {}), "s0", "next_seg"),
        (
            ("in", "st", _TO | {"next_seg": "s1"}),
            ("out", "st", _TO | {"next_seg": "s0"}),
            "s0",
            "next_seg",
        ),
        (("st", "in", {}), ("st", "out", _FROM | {"prev_seg": "s0"}), "s1", "prev_seg"),
    ],
)
def test_segments_that_face_each_other_are_refused(
    s0: tuple, s1: tuple, bad: str, field: str
) -> None:
    with pytest.raises(ValueError, match=rf"{bad}'.*its {field} .*declared one way"):
        NetworkSolver(_net(s0, s1)).solve()


@pytest.mark.parametrize("reverse", [False, True])
def test_a_chain_declared_one_way_solves_whichever_way(reverse: bool) -> None:
    """The mirrored chain runs against its declaration and gives the same
    flows; a station named by one segment alone is enough."""
    if reverse:
        g = _net(("st", "in", _FROM | {"prev_seg": "s1"}), ("out", "st", {}))
    else:
        g = _net(("in", "st", _TO | {"next_seg": "s1"}), ("st", "out", {}))
    r = NetworkSolver(g).solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    sign = -1.0 if reverse else 1.0
    assert sign * r["s0.m_dot"] > 0.0 and sign * r["s1.m_dot"] > 0.0
    assert abs(r["s0.m_dot"]) == pytest.approx(abs(r["s1.m_dot"]) + r["h.m_dot"], rel=1e-9)


@pytest.mark.parametrize("field", ["prev_seg", "next_seg"])
def test_a_neighbour_that_does_not_exist_is_refused(field: str) -> None:
    """A misspelt name left the station out: 1.6 % more flow, no word."""
    if field == "next_seg":
        g = _net(("in", "st", _TO | {"next_seg": "S1"}), ("st", "out", {}))
    else:
        g = _net(("in", "st", {}), ("st", "out", _FROM | {"prev_seg": "S0"}))
    with pytest.raises(ValueError, match=rf"its {field} 'S[01]' is no element"):
        NetworkSolver(g).solve()
