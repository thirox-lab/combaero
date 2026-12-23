"""Small passages hold their losses (#1542).

A directional loss blended its forward and reversed forms over a fixed 1e-4
kg/s. The two have opposite signs, so over that width they cancelled: a 1 mm
passage, whose whole flow is below it, passed three times what its loss
allows.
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
    ConstantFractionLoss,
    ConstantHeadLoss,
    FlowNetwork,
    LosslessConnectionElement,
    MomentumChamberNode,
    NetworkSolver,
    PlenumNode,
    PressureBoundary,
    PressureLossElement,
    components,
)

Y_AIR = list(cb.species.dry_air_mass())
X_AIR = cb.mass_to_mole(Y_AIR)
SIZES = [0.3e-3, 1e-3, 3e-3, 1e-2, 5e-2]


def _area(d: float) -> float:
    return math.pi * d * d / 4.0


def _ends(dP: float, T_out: float = 300.0) -> FlowNetwork:
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=1e5 + dP, Tt=300.0, Y=Y_AIR))
    g.add_node(PressureBoundary("b", Pt=1e5, Tt=T_out, Y=Y_AIR))
    return g


def _solve(g: FlowNetwork) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(g).solve()
    assert r["__success__"], r["__message__"]
    return r


def _law(d: float, dP: float, heads: float) -> float:
    return _area(d) * math.sqrt(2.0 * cb.density(300.0, 1e5 + dP, X_AIR) * dP / heads)


class _UserHead:
    """A caller's own head loss, zeta 2, with no model behind it."""

    def __init__(self, area: float) -> None:
        self.area = area

    def __call__(self, ctx: object) -> tuple[float, float]:
        rho = cb.density(ctx.Tt_in, ctx.Pt_in, ctx.X_in)
        return 2.0 * ctx.mdot_total**2 / (2.0 * rho * self.area**2) / ctx.Pt_in, 0.0


@pytest.mark.parametrize("d", SIZES)
@pytest.mark.parametrize("dP", [1.0, 100.0])
@pytest.mark.parametrize("kind", ["built-in", "user"])
@pytest.mark.parametrize("drawn", ["with", "against"])
def test_a_head_loss_holds_at_every_size(d: float, dP: float, kind: str, drawn: str) -> None:
    """zeta 2 and the head lost at the exit, whatever gas waits there."""
    A = _area(d)
    loss = ConstantHeadLoss(zeta=2.0, area=A) if kind == "built-in" else _UserHead(A)
    ends = ("a", "b") if drawn == "with" else ("b", "a")
    flows = []
    for T_out in (300.0, 1500.0):
        g = _ends(dP, T_out)
        g.add_element(PressureLossElement("x", *ends, loss, area=A))
        flows.append(abs(_solve(g)["x.m_dot"]))
    assert flows[0] == pytest.approx(_law(d, dP, 3.0), rel=2e-3)
    assert flows[1] == pytest.approx(flows[0], rel=1e-9)


@pytest.mark.parametrize("d", SIZES)
def test_a_lossless_link_loses_the_exit_head_at_every_size(d: float) -> None:
    g = _ends(100.0)
    g.add_node(MomentumChamberNode("c", area=_area(d)))
    g.add_element(
        PressureLossElement("x", "a", "c", ConstantHeadLoss(zeta=2.0, area=_area(d)), area=_area(d))
    )
    g.add_element(LosslessConnectionElement("y", "c", "b"))
    assert _solve(g)["x.m_dot"] == pytest.approx(_law(d, 100.0, 3.0), rel=2e-3)


def _port(dP: float, d: float, P2: float | None = None) -> FlowNetwork:
    A = _area(d)
    g = _ends(dP)
    merge = {"main_inlet": "x"} if P2 is not None else {}
    g.add_node(MomentumChamberNode("c", area=A, **merge))
    g.add_element(PressureLossElement("x", "a", "c", ConstantHeadLoss(zeta=2.0, area=A), area=A))
    g.add_element(components.PortDischargeElement("d", "c", "b"))
    if P2 is not None:
        g.add_node(PressureBoundary("a2", Pt=P2, Tt=500.0, Y=Y_AIR))
        g.add_element(ChannelElement("y", "a2", "c", length=0.2, diameter=d))
    return g


@pytest.mark.parametrize("d", SIZES)
def test_a_port_discharges_the_same_at_every_size(d: float) -> None:
    assert _solve(_port(100.0, d))["d.m_dot"] == pytest.approx(_law(d, 100.0, 3.0), rel=2e-3)


def test_a_port_beside_a_crossing_stream_passes_nothing() -> None:
    """The boundary's pressure lies between the chamber's static and total:
    gas goes neither way, a state on the blend that a switch does not have."""
    r = _solve(_port(1.35e3, 0.022, P2=99299.0))
    assert r["c.P"] < 1e5 < r["c.Pt"]
    assert abs(r["d.m_dot"]) < 1e-4 * r["x.m_dot"]
    assert abs(r["d.m_dot"]) < 10.0 * components.PORT_REVERSAL_FLUX * _area(0.022)


class _UserFraction:
    def __call__(self, ctx: object) -> tuple[float, float]:
        return 0.02, 0.0


@pytest.mark.parametrize("loss", [ConstantFractionLoss(xi=0.02), _UserFraction()])
def test_a_loss_that_jumps_at_zero_flow_keeps_the_blend(loss: object) -> None:
    """2 % of the pressure at any flow, and 1 % to drive it: no flow, a state
    on the blend."""
    g = _ends(1e3)
    g.add_node(PlenumNode("p"))
    g.add_element(PressureLossElement("x", "a", "p", loss))
    g.add_element(ChannelElement("y", "p", "b", length=1.0, diameter=0.02))
    r = _solve(g)
    assert abs(r["x.m_dot"]) < 3.0 * components.FLOW_REVERSAL_M_SCALE


@pytest.mark.parametrize("m", [-3e-5, -1e-7, 1e-9, 2e-6, 1e-4])
@pytest.mark.parametrize("kind", ["head", "user", "link", "port"])
def test_the_rows_are_exact_at_small_flows(kind: str, m: float) -> None:
    d = 1e-3
    A = _area(d)
    if kind in ("head", "user"):
        g = _ends(10.0, 900.0)
        loss = ConstantHeadLoss(zeta=2.0, area=A) if kind == "head" else _UserHead(A)
        g.add_element(PressureLossElement("x", "a", "b", loss, area=A))
        row_of = "x"
    elif kind == "link":
        g = _ends(10.0, 900.0)
        g.add_node(MomentumChamberNode("c", area=A))
        g.add_element(ChannelElement("x", "a", "c", length=0.1, diameter=d))
        g.add_element(LosslessConnectionElement("y", "c", "b"))
        row_of = "y"
    else:
        g, row_of = _port(10.0, d), "d"
    s = NetworkSolver(g)
    s.network.resolve_all_topology()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        x = np.array(s._build_x0(), dtype=float)
    names = s.unknown_names
    x[[n.endswith("m_dot") for n in names]] = m
    rel = np.array([1e-4 if n.endswith("m_dot") else 1e-6 for n in names])
    row = next(i for i, (o, _) in enumerate(s._row_kinds(x)) if f"'{row_of}'" in o)
    J = s._residuals_and_jacobian(x)[1].toarray()[row]
    fd = fd_jacobian(s, x, rel=rel, floor=1e-14)[row]
    own = names.index(f"{row_of}.m_dot")
    np.testing.assert_allclose(np.delete(J, own), np.delete(fd, own), rtol=1e-5, atol=1e-7)
    np.testing.assert_allclose(J[own] * m, fd[own] * m, rtol=1e-4, atol=1e-6)
