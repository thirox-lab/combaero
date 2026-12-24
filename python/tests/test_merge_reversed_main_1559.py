"""A merge chamber whose main inlet runs backwards (#1559).

Its (P, Pt) is its outlet's state, so its dynamic head is the outlet flow's.
It was that of everything that flows in, the part that leaves again through
the reversed main included: the static fell below the pressure the outlet
discharges to, and side streams that drive against it (#1087, #1545) were
drawn in.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from _chamber_static import chamber_static_density
from _fd_jacobian import fd_jacobian, scaled_error

import combaero as cb
from combaero.network import (
    ChannelElement,
    FlowNetwork,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PressureBoundary,
)

Y = list(cb.species.dry_air_mass())
X = list(cb.species.dry_air())
REGIMES = ("compressible", "incompressible")


def _net(
    Pt_main: float, Pt_side: float, regime: str, merge: bool = True, bore: float = 0.03
) -> FlowNetwork:
    """80 mm main and tail (exit 1.2e5 Pa), a side orifice of ``bore``."""
    g = FlowNetwork()
    for name, Pt in (("gas", Pt_main), ("exit", 1.2e5), ("side", Pt_side)):
        if merge or name != "side":
            g.add_node(PressureBoundary(name, Pt=Pt, Tt=600.0, Y=Y))
    g.add_node(MomentumChamberNode("ch", main_inlet="duct" if merge else None, regime=regime))
    for eid, a, b in (("duct", "gas", "ch"), ("tail", "ch", "exit")):
        g.add_element(ChannelElement(eid, a, b, length=0.4, diameter=0.08, regime=regime))
    if merge:
        g.add_element(
            OrificeElement(
                "jet", "side", "ch", Cd=0.8, diameter=bore, correlation="fixed", regime=regime
            )
        )
    return g


def _solve(net: FlowNetwork) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(net)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=30)
    assert r["__success__"], r.get("__message__")
    return s, r


@pytest.mark.parametrize("regime", REGIMES)
def test_the_dynamic_head_is_the_outlet_flows(regime: str) -> None:
    s, r = _solve(_net(1.2e5, 1.6e5, regime))
    m_main, m_tail = r["duct.m_dot"], r["tail.m_dot"]
    assert m_main < -0.05  # the jet feeds both ends
    assert m_tail == pytest.approx(r["jet.m_dot"] + m_main, rel=1e-9)
    A = s.network.nodes["ch"].area
    P, Tt = r["ch.P"], s._derived_states["ch"][0]
    if regime == "compressible":
        rho = chamber_static_density(P, Tt, m_tail, A, X)
        u = m_tail / (rho * A)
        assert r["ch.velocity"] == pytest.approx(u, rel=1e-6)
    else:
        q = m_tail**2 / (2.0 * float(cb.density(Tt, P, X)) * A * A)
        assert r["ch.Pt"] - P == pytest.approx(q, rel=1e-6)
    # An outlet that only loses pressure: the static cannot be below its exit.
    assert P > 1.2e5


@pytest.mark.parametrize("regime", REGIMES)
def test_gas_running_backwards_through_a_merge_chamber_loses_nothing_there(regime: str) -> None:
    """Fed at the exit, out at the main, the side stream (nearly) nothing: the
    chamber passes what one without a main inlet does. It lost two dynamic
    heads: the face balance took the outlet flow as inflow less outflow, zero."""
    plain = _solve(_net(1.1e5, 1.2e5, regime, merge=False))[1]
    P_ch = plain["ch.P"]
    r = _solve(_net(1.1e5, P_ch, regime, bore=1e-4))[1]
    assert plain["duct.m_dot"] < -0.1
    assert r["duct.m_dot"] == pytest.approx(plain["duct.m_dot"], rel=1e-4)
    assert r["ch.P"] == pytest.approx(P_ch, rel=1e-5)


@pytest.mark.parametrize("regime", REGIMES)
@pytest.mark.parametrize("turning", ["duct", "tail"])
@pytest.mark.parametrize("m_duct", [0.1, -0.1])
@pytest.mark.parametrize("m_tail", [0.1, -0.1])
def test_the_chamber_is_continuous_where_a_stream_turns_round(
    m_tail: float, m_duct: float, turning: str, regime: str
) -> None:
    """Every row of the chamber and of its main, at 1e-9 kg/s either side of
    zero in one stream, the main and the outlet running either way."""
    s, r = _solve(_net(1.25e5, 1.6e5, regime))
    x = np.array(r["__x_solution__"], dtype=float)
    flows = {"duct": m_duct, "tail": m_tail, "jet": 0.05}
    rows = []
    for m in (1e-9, -1e-9):
        for eid, value in {**flows, turning: m}.items():
            x[s.unknown_names.index(f"{eid}.m_dot")] = value
        rows.append(np.asarray(s._residuals(x)))
    own = [i for i, (label, _) in enumerate(s._row_kinds(x)) if "'ch'" in label or "duct" in label]
    assert len(own) >= 3
    assert np.max(np.abs(rows[0] - rows[1])[own]) < 1e-2


@pytest.mark.parametrize("regime", REGIMES)
@pytest.mark.parametrize("m_main", [None, -1e-3, 0.02])
@pytest.mark.parametrize("m_tail", [None, -0.1])
def test_the_jacobian_is_exact(m_tail: float | None, m_main: float | None, regime: str) -> None:
    s, r = _solve(_net(1.2e5, 1.6e5, regime))
    x = np.array(r["__x_solution__"], dtype=float)
    for eid, m in (("duct", m_main), ("tail", m_tail)):
        if m is not None:
            x[s.unknown_names.index(f"{eid}.m_dot")] = m
    J = s._residuals_and_jacobian(x)[1].toarray()
    assert float(np.max(scaled_error(J, fd_jacobian(s, x), x))) < 1e-6


def test_a_side_stream_that_leaves_a_forward_main_costs_it_nothing() -> None:
    """The head stays the main's: a split without a loss along the main."""
    s, r = _solve(_net(1.5e5, 1.0e5, "compressible"))
    assert r["duct.m_dot"] > 0.0 > r["jet.m_dot"]
    x = np.array(r["__x_solution__"], dtype=float)
    m, jac = s._merge_throughflow(s.network.nodes["ch"], x)
    assert (m, jac) == (r["duct.m_dot"], {"duct.m_dot": 1.0})


def test_a_second_side_stream_that_runs_backwards_takes_no_head_away() -> None:
    """With the main reversed, a side stream that leaves too is a split as with
    a forward one: the head is that of what is on its way to the outlet."""
    net = _net(1.2e5, 1.6e5, "compressible")
    net.add_node(PressureBoundary("vent", Pt=1.1e5, Tt=600.0, Y=Y))
    net.add_element(
        OrificeElement("out2", "vent", "ch", Cd=0.8, diameter=0.02, correlation="fixed")
    )
    s, r = _solve(net)
    assert r["duct.m_dot"] < 0.0 and r["out2.m_dot"] < 0.0 < r["jet.m_dot"]
    x = np.array(r["__x_solution__"], dtype=float)
    m, jac = s._merge_throughflow(net.nodes["ch"], x)
    assert m == pytest.approx(r["jet.m_dot"] + r["duct.m_dot"], rel=1e-12)
    assert jac == {"jet.m_dot": 1.0, "duct.m_dot": 1.0}
    J = s._residuals_and_jacobian(x)[1].toarray()
    assert float(np.max(scaled_error(J, fd_jacobian(s, x), x))) < 1e-6
