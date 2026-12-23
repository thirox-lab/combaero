"""A smooth incompressible duct reads the gas it carries down to Re = 300 (#1542).

Its two flow directions were blended over a fixed 1e-4 kg/s. A small duct runs
at about that flow, so one nowhere near reversing took part of its density and
viscosity from its outlet: the drop was 16 % low in a 3 mm duct at 0.1 g/s,
700 K in and 300 K out.
"""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian

import combaero as cb
from combaero.network import (
    ChannelElement,
    FlowNetwork,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)
from combaero.network.components import DUCT_REVERSAL_MU, DUCT_REVERSAL_RE, NetworkMixtureState

Y_AIR = list(cb.species.dry_air_mass())


def _duct(D: float) -> ChannelElement:
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=2.2e5, Tt=700.0, Y=Y_AIR))
    g.add_node(PressureBoundary("b", Pt=2.0e5, Tt=300.0, Y=Y_AIR))
    g.add_element(ChannelElement("ch", "a", "b", length=0.1, diameter=D, regime="incompressible"))
    g.resolve_all_topology()
    return g.elements["ch"]


def _drop(el: ChannelElement, m: float, T_in: float = 700.0, T_out: float = 300.0) -> float:
    a = NetworkMixtureState(P=2.2e5, Pt=2.2e5, Tt=T_in, m_dot=m, Y=Y_AIR)
    b = NetworkMixtureState(P=2.0e5, Pt=2.0e5, Tt=T_out, m_dot=m, Y=Y_AIR)
    return a.Pt - b.Pt - el.residuals(a, b)[0][0]


def _m(D: float, Re: float) -> float:
    return Re * DUCT_REVERSAL_MU * math.pi * D / 4.0


@pytest.mark.parametrize("D", [0.0005, 0.003, 0.03, 0.3])
def test_above_re_300_the_outlets_gas_is_not_read(D: float) -> None:
    el = _duct(D)
    for Re in (301.0, 2000.0, 2e4):
        m = _m(D, Re)
        assert _drop(el, m) == _drop(el, m, T_out=1500.0)
        assert _drop(el, -m) == _drop(el, -m, T_in=1500.0)


def test_the_issues_table() -> None:
    """3 mm, 0.1 g/s: 247.7 Pa whatever the outlet; it was 207.7."""
    el = _duct(0.003)
    assert _drop(el, 1e-4) == pytest.approx(247.729, rel=1e-5)
    assert _drop(el, 1e-4) == _drop(el, 1e-4, T_out=700.0)


def test_the_blend_is_wide_enough_to_have_no_corner() -> None:
    """The slope of the laminar drop differs fourfold between the ends; it
    hands over across the blend, not at a point."""
    el = _duct(0.003)
    h = _m(0.003, 1e-3)

    def slope(Re: float) -> float:
        m = _m(0.003, Re)
        return (_drop(el, m + h) - _drop(el, m - h)) / (2.0 * h)

    hot, cold = slope(200.0), slope(-200.0)
    assert hot / cold > 3.0
    # Either side of zero, a twentieth of the width apart: a corner would show
    # the whole difference.
    assert abs(slope(0.25) - slope(-0.25)) < 0.1 * (hot - cold)
    assert 1.0 <= DUCT_REVERSAL_RE <= 100.0


@pytest.mark.parametrize("dP", [0.0, 1.0, -300.0])
def test_a_hot_to_cold_bridge_solves_through_zero(dP: float) -> None:
    g = FlowNetwork()
    for i, (T, P) in enumerate(((1500.0, 5.05e5), (300.0, 5.05e5 + dP))):
        g.add_node(PressureBoundary(f"a{i}", Pt=P, Tt=T, Y=Y_AIR))
        g.add_node(PlenumNode(f"q{i}"))
    g.add_node(PressureBoundary("o", Pt=5.0e5, Tt=300.0, Y=Y_AIR))
    kw = {"Cd": 0.7, "diameter": 0.01, "correlation": "fixed", "in_pipe": False}
    for i in (0, 1):
        g.add_element(OrificeElement(f"i{i}", f"a{i}", f"q{i}", **kw))
        g.add_element(OrificeElement(f"x{i}", f"q{i}", "o", **kw))
    g.add_element(
        ChannelElement("b", "q0", "q1", length=1.0, diameter=0.002, regime="incompressible")
    )
    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve()
    assert r["__success__"], r["__message__"]
    assert abs(r["b.m_dot"]) < 2e-4
    x = np.array([float(r[k]) for k in s.unknown_names])
    row = next(i for i, (owner, _) in enumerate(s._row_kinds(x)) if "'b'" in owner or owner == "b")
    j_m = s.unknown_names.index("b.m_dot")
    for m in (x[j_m], _m(0.002, 5.0), 0.0, -_m(0.002, 20.0)):
        x[j_m] = m
        _, J = s._residuals_and_jacobian(x)
        J = np.asarray(J.toarray() if hasattr(J, "toarray") else J)[row]
        sc = np.maximum(np.abs(x), 1e-6)
        np.testing.assert_allclose(J * sc, fd_jacobian(s, x)[row] * sc, atol=2e-2)
