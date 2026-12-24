"""A smooth incompressible duct reads the gas it carries, at any flow (#1542).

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
from combaero.network.components import NetworkMixtureState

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
    return Re * 1.85e-5 * math.pi * D / 4.0


@pytest.mark.parametrize("D", [0.0005, 0.003, 0.03, 0.3])
def test_the_outlets_gas_is_not_read(D: float) -> None:
    el = _duct(D)
    for Re in (1e-3, 10.0, 300.0, 2e4):
        m = _m(D, Re)
        assert _drop(el, m) == _drop(el, m, T_out=1500.0)
        assert _drop(el, -m) == _drop(el, -m, T_in=1500.0)


def test_the_issues_table() -> None:
    """3 mm, 0.1 g/s: 247.7 Pa whatever the outlet; it was 207.7."""
    el = _duct(0.003)
    assert _drop(el, 1e-4) == pytest.approx(247.729, rel=1e-5)
    assert _drop(el, 1e-4) == _drop(el, 1e-4, T_out=700.0)


@pytest.mark.parametrize(("T_in", "T_out"), [(300.0, 1500.0), (300.0, 2200.0), (2200.0, 300.0)])
def test_the_drop_rises_with_the_flow_through_zero(T_in: float, T_out: float) -> None:
    """A blend a Reynolds number of 10 wide let it fall by a third between
    Re = 15 and 45 with 300 K at the inlet and 2200 K at the outlet."""
    el = _duct(0.0005)
    m = [_m(0.0005, Re) for Re in np.linspace(-300.0, 300.0, 1201)]
    assert np.all(np.diff([_drop(el, q, T_in, T_out) for q in m]) > 0.0)


@pytest.mark.parametrize("dP", [60.0, 122.84, 272.0])
def test_a_duct_towards_a_very_hot_end_has_one_flow(dP: float) -> None:
    """With that blend three roots at 272 Pa, and no solve at 122.84."""
    flows = []
    for start in (1e-9, 2e-7, 1e-5):
        g = FlowNetwork()
        g.add_node(PressureBoundary("a", Pt=2e5 + dP, Tt=300.0, Y=Y_AIR))
        g.add_node(PressureBoundary("b", Pt=2e5, Tt=2200.0, Y=Y_AIR))
        g.add_element(
            ChannelElement("ch", "a", "b", length=0.1, diameter=0.0005, regime="incompressible")
        )
        r = NetworkSolver(g).solve(x0=np.array([start]))
        assert r["__success__"], r["__message__"]
        flows.append(r["ch.m_dot"])
    assert flows == pytest.approx([flows[0]] * 3, rel=1e-6)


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
    for m in (x[j_m], _m(0.002, 5.0), -_m(0.002, 20.0)):
        if abs(m) < _m(0.002, 1.0):
            continue  # the root at no pressure difference: the corner itself
        x[j_m] = m
        _, J = s._residuals_and_jacobian(x)
        J = np.asarray(J.toarray() if hasattr(J, "toarray") else J)[row]
        sc = np.maximum(np.abs(x), 1e-6)
        np.testing.assert_allclose(J * sc, fd_jacobian(s, x)[row] * sc, atol=2e-2)
