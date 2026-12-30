"""An end of a crossflow segment set after it was built (#1674): the mean
section, which its friction runs on, stayed that of the ends before."""

from __future__ import annotations

import math

import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    CrossflowSegmentElement,
    FlowNetwork,
    ImpingementCrossflowElement,
    NetworkSolver,
    PressureBoundary,
)

_AIR = cb.species.dry_air_mass()
_A = 5e-4


def _seg(area: float = _A, area_to: float | None = None, **kw: object) -> CrossflowSegmentElement:
    return CrossflowSegmentElement("d", "a", "b", 0.3, area, area_to=area_to, **kw)


def _solve(e: ChannelElement) -> dict:
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=1.2e5, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("b", Pt=1.0e5, Tt=300.0, Y=_AIR))
    g.add_element(e)
    r = NetworkSolver(g).solve()
    assert r["__success__"], r["__message__"]
    return r


@pytest.mark.parametrize("built_to", [None, 0.8 * _A])
@pytest.mark.parametrize("name", ["area_from", "area_to"])
def test_a_set_end_is_a_built_one(name: str, built_to: float | None) -> None:
    """On a constant and on a tapered one, before and after a solve."""
    ends = {"area_from": _A, "area_to": built_to or _A, name: 0.5 * _A}
    fresh = _seg(ends["area_from"], ends["area_to"])
    want = _solve(fresh)["d.m_dot"]
    for solved in (False, True):
        e = _seg(_A, built_to)
        if solved:
            _solve(e)
        setattr(e, name, 0.5 * _A)
        for attr in ("area", "diameter", "Dh", "area_from", "area_to"):
            assert getattr(e, attr) == getattr(fresh, attr), attr
        assert _solve(e)["d.m_dot"] == pytest.approx(want, rel=1e-12)
        assert abs(_solve(_seg(_A, built_to))["d.m_dot"] / want - 1.0) > 0.05


def test_it_is_written_and_read_back() -> None:
    e = _seg(_A, 0.8 * _A)
    e.area_to = 0.5 * _A
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=1.2e5, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("b", Pt=1.0e5, Tt=300.0, Y=_AIR))
    g.add_element(e)
    back = FlowNetwork.from_dict(g.to_dict()).elements["d"]
    assert (back.area_from, back.area_to, back.area) == (_A, 0.5 * _A, e.area)


def test_a_given_hydraulic_diameter_stays() -> None:
    e = _seg(_A, 0.8 * _A, Dh=0.01)
    e.area_to = 0.5 * _A
    assert e.Dh == 0.01
    e = _seg(_A)
    e.area_to = 0.5 * _A
    assert e.Dh == e.diameter == pytest.approx(math.sqrt(4.0 * 0.75 * _A / math.pi), rel=1e-15)


def test_what_is_no_size_of_its_own_is_refused() -> None:
    with pytest.raises(ValueError, match="Set area_from or area_to"):
        _seg(_A, 0.8 * _A).area = _A
    gap = ImpingementCrossflowElement("d", "a", "b", length=0.01, height=0.003, span=0.05)
    with pytest.raises(ValueError, match="height and span"):
        gap.area_to = 1e-4


@pytest.mark.parametrize("bad", [0.0, -1e-4, math.nan])
def test_an_impossible_end_is_refused_and_changes_nothing(bad: float) -> None:
    e, same = _seg(_A, 0.8 * _A), _seg(_A, 0.8 * _A)
    with pytest.raises(ValueError, match="area_to .* must be positive"):
        e.area_to = bad
    for attr in ("area", "diameter", "Dh", "area_from", "area_to"):
        assert getattr(e, attr) == getattr(same, attr), attr
