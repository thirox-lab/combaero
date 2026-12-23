"""Small passages hold their losses (#1542).

A directional loss blends its forward and reversed forms, over a fixed 1e-4
kg/s until #1542. The two have opposite signs, so over that width they cancelled: a 1 mm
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
    MassFlowBoundary,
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


class _UserFloor:
    """A floor of 2 % of the pressure under a head loss."""

    def __init__(self, area: float) -> None:
        self.head = _UserHead(area)

    def __call__(self, ctx: object) -> tuple[float, float]:
        return 0.02 + self.head(ctx)[0], 0.0


class _OwnModel:
    """A caller's object that hands out a built-in model."""

    def pressure_loss_model(self) -> object:
        return ConstantFractionLoss(xi=0.02).pressure_loss_model()


def _behind_a_head(loss: object, dP: float, d: float) -> FlowNetwork:
    """``loss`` and then two heads and one at the exit."""
    A = _area(d)
    g = _ends(dP)
    g.add_node(PlenumNode("p"))
    g.add_element(PressureLossElement("x", "a", "p", loss, area=A))
    g.add_element(PressureLossElement("y", "p", "b", ConstantHeadLoss(zeta=2.0, area=A), area=A))
    return g


@pytest.mark.parametrize("kind", ["built-in", "user", "own model"])
@pytest.mark.parametrize("d", SIZES)
def test_a_loss_that_jumps_at_zero_flow(d: float, kind: str) -> None:
    """2 % of the pressure at any flow: held at every size where the drive is
    above it, no flow where it is below, a state on the blend."""
    loss = {
        "built-in": ConstantFractionLoss(xi=0.02),
        "user": _UserFloor(_area(d)),
        "own model": _OwnModel(),
    }[kind]
    r = _solve(_behind_a_head(loss, 2.5e3, d))
    left = 1.025e5 * 0.98 - 1e5
    heads = 5.0 if kind == "user" else 3.0
    law = _area(d) * math.sqrt(2.0 * cb.density(300.0, 1e5 + left, X_AIR) * left / heads)
    assert r["x.m_dot"] == pytest.approx(law, rel=2e-2 if kind == "user" else 3e-3)
    g = _behind_a_head(loss, 1e3, d)
    r = _solve(g)
    assert abs(r["x.m_dot"]) < 10.0 * g.elements["x"].reversal_width()


def test_a_loss_is_flagged_where_a_hundredth_of_it_is_missing() -> None:
    x = PressureLossElement("x", "a", "b", ConstantFractionLoss(xi=0.02), area=_area(1e-3))
    w = x.reversal_width()
    assert x.loss_missing(0.0) == 1.0
    assert x.loss_missing(-5.2 * w) > components.LOSS_MISSING_FLAG > x.loss_missing(5.4 * w)
    g = _behind_a_head(ConstantFractionLoss(xi=0.02), 1e3, 1e-3)
    r = _solve(g)
    assert r["x.fraction_unanchored"] == 1.0
    # A little more than the loss drives a flow, at 40 widths: held.
    r = _solve(_behind_a_head(ConstantFractionLoss(xi=0.02), 2041.0, 1e-3))
    assert 5.4 * w < r["x.m_dot"] < 1e-2 * components.FLOW_REVERSAL_M_SCALE
    assert r["x.fraction_unanchored"] == 0.0


def test_without_an_area_the_flag_reaches_as_far_as_the_missing_loss() -> None:
    """3 mm, 2.1 kPa on a loss of 2 %: a quarter of it is missing, flagged.
    Its design flow or its area restores it."""
    A = _area(3e-3)

    def solve(loss: ConstantFractionLoss, area: float | None) -> tuple[float, float]:
        g = _ends(2.1e3)
        g.add_node(PlenumNode("p"))
        g.add_element(PressureLossElement("x", "a", "p", loss, area=area))
        g.add_element(
            PressureLossElement("y", "p", "b", ConstantHeadLoss(zeta=2.0, area=A), area=A)
        )
        r = _solve(g)
        return 1.0 - r["p.Pt"] / 1.021e5, r["x.fraction_unanchored"]

    held, flag = solve(ConstantFractionLoss(xi=0.02), None)
    assert held < 0.018 and flag == 1.0
    for loss, area in (
        (ConstantFractionLoss(xi=0.02), A),
        (ConstantFractionLoss(xi=0.02, m_ref=1e-6), None),
    ):
        held, flag = solve(loss, area)
        assert held == pytest.approx(0.02, rel=1e-3) and flag == 0.0


@pytest.mark.parametrize("zeta", [1e2, 1e4, 1e6])
def test_a_dense_head_loss_holds_at_a_small_drop(zeta: float) -> None:
    """A filter's: slower than any blend, 18 % too much flow at 1 Pa with one."""
    d = 1e-2
    g = _ends(1.0)
    loss = ConstantHeadLoss(zeta=zeta, area=_area(d))
    g.add_element(PressureLossElement("x", "a", "b", loss, area=_area(d)))
    assert _solve(g)["x.m_dot"] == pytest.approx(_law(d, 1.0, zeta + 1.0), rel=1e-4)


def test_the_width_follows_the_losss_own_area() -> None:
    """The user's or the correlation's; a neighbour's says nothing of a
    fraction loss: 0.1 kg/s ran through one beside a 4 mm pipe."""
    flux, most = components.LOSS_REVERSAL_FLUX, components.FLOW_REVERSAL_M_SCALE
    A, fraction = _area(1e-3), ConstantFractionLoss(xi=0.002)
    for loss, area, want in (
        (fraction, A, flux * A),
        (fraction, None, most),
        (fraction, 1.0, most),
        (_OwnModel(), A, flux * A),
        (_UserHead(A), None, flux * _area(0.004)),  # the area it is given to compute with
        (ConstantHeadLoss(zeta=2.0), A, 0.0),
        (ConstantFractionLoss(xi=0.002, m_ref=0.1), None, 0.0),
        (ConstantFractionLoss(xi=0.0), None, 0.0),
    ):
        g = _ends(1e3)
        g.add_node(PlenumNode("p"))
        g.add_element(ChannelElement("c", "a", "p", length=1.0, diameter=0.004))
        g.add_element(PressureLossElement("x", "p", "b", loss, area=area))
        g.resolve_all_topology()
        assert g.elements["x"].reversal_width() == pytest.approx(want, rel=1e-12, abs=0.0)


class _UserMap:
    """A loss map with bounds, as an interpolation table has."""

    def __init__(self, area: float, lo: float, hi: float) -> None:
        self.head, self.lo, self.hi = _UserHead(area), lo, hi

    def __call__(self, ctx: object) -> tuple[float, float]:
        if not self.lo <= ctx.mdot_total <= self.hi:
            raise ValueError(f"{ctx.mdot_total:g} outside the map")
        return self.head(ctx)


def test_a_users_map_is_read_at_the_networks_flow_only() -> None:
    A = _area(5e-3)
    g = FlowNetwork()
    g.add_node(MassFlowBoundary("a", m_dot=1e-3, Tt=300.0, Y=Y_AIR))
    g.add_node(PlenumNode("p"))
    g.add_node(PressureBoundary("b", Pt=1e5, Tt=300.0, Y=Y_AIR, coupling="total"))
    g.add_element(LosslessConnectionElement("l", "a", "p"))
    g.add_element(PressureLossElement("x", "p", "b", _UserMap(A, 0.9e-3, 1.1e-3), area=A))
    assert _solve(g)["x.m_dot"] == pytest.approx(1e-3, rel=1e-9)


class _UserFriction:
    """64 / Re and a rough wall's constant: no power of the flow."""

    def __init__(self, d: float) -> None:
        self.d = d

    def __call__(self, ctx: object) -> tuple[float, float]:
        m = ctx.mdot_total
        assert m >= 0.0
        A = _area(self.d)
        rho = cb.density(ctx.Tt_in, ctx.Pt_in, ctx.X_in)
        laminar = 64.0 * 1.85e-5 * A / self.d * m
        return 100.0 * (laminar + 0.3 * m * m) / (2.0 * rho * A * A) / ctx.Pt_in, 0.0


@pytest.mark.parametrize("m", [-3e-5, -1e-7, -1e-8, 1e-9, 3e-7, 2e-6, 1e-4])
@pytest.mark.parametrize("kind", ["head", "user", "friction", "fraction", "link", "port"])
def test_the_rows_are_exact_at_small_flows(kind: str, m: float) -> None:
    d = 1e-3
    A = _area(d)
    losses = {
        "head": ConstantHeadLoss(zeta=2.0, area=A),
        "user": _UserHead(A),
        "friction": _UserFriction(d),
        "fraction": ConstantFractionLoss(xi=1e-4),
    }
    if kind in losses:
        g = _ends(10.0, 900.0)
        loss = losses[kind]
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
