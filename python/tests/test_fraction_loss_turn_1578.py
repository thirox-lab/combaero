"""A fraction loss that holds at any flow, as its flow turns round (#1578).

Its law jumps from -xi Pt to xi Pt within 1e-4 kg/s, and a network that gives
it less than its drop has its only root on that jump. Written as the flow's
blend of the two directions the row had no slope in the flow but there; it is
C++ loss_reversal's now, with the same roots.
"""

from __future__ import annotations

import importlib.util
import math
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian

import combaero as cb
from combaero.network import (
    ChannelElement,
    FlowNetwork,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    PressureLossElement,
)
from combaero.network.pressure_loss import (
    ConstantFractionLoss,
    ConstantHeadLoss,
    LinearThetaFractionLoss,
)

Y_AIR = list(cb.species.dry_air_mass())


def _net(xi: float, beside: float | None, regime: str = "incompressible") -> FlowNetwork:
    """5 bar through a pipe, the loss and an orifice to 1 bar; an orifice of
    diameter ``beside`` in parallel with the loss."""
    g = FlowNetwork()
    for n, P in (("a", 5e5), ("o", 1e5)):
        g.add_node(PressureBoundary(n, Pt=P, Tt=300.0, Y=Y_AIR))
    g.add_node(PlenumNode("q"))
    g.add_node(PlenumNode("v"))
    hole: dict = {"Cd": 0.6, "correlation": "fixed", "regime": regime}
    g.add_element(ChannelElement("e", "a", "q", length=1.0, diameter=0.03, regime=regime))
    g.add_element(PressureLossElement("l", "q", "v", correlation=ConstantFractionLoss(xi=xi)))
    if beside:
        g.add_element(OrificeElement("p", "q", "v", diameter=beside, in_pipe=False, **hole))
    g.add_element(OrificeElement("x", "v", "o", diameter=0.03, **hole))
    return g


def _solve(g: FlowNetwork) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(g).solve()
    assert r["__success__"], r["__message__"]
    return r


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize("xi", [0.01, 0.2])
@pytest.mark.parametrize("beside", [None, 0.05, 0.3])
def test_its_law_is_the_one_it_was(xi: float, beside: float | None, regime: str) -> None:
    """drop = xi Pt tanh(m / 2e-4), Pt the mean of the two ends weighted by
    the direction: the whole of it alone, less than a hundredth beside an
    orifice that takes the drop away."""
    r = _solve(_net(xi, beside, regime))
    m, up, dn = r["l.m_dot"], r["q.Pt"], r["v.Pt"]
    w = 0.5 * (1.0 + math.tanh(m / 2e-4))
    assert up - dn == pytest.approx(xi * (w * up - (1.0 - w) * dn), abs=0.05)
    if beside is None:
        assert dn == pytest.approx((1.0 - xi) * up, rel=1e-9)
    if beside == 0.3:
        assert 0.0 < m < 1e-5 and up - dn < 0.02 * xi * up


@pytest.mark.parametrize(
    "law",
    [ConstantFractionLoss(xi=0.05), LinearThetaFractionLoss(k=0.0, xi0=0.05)],
    ids=["constant", "linear"],
)
@pytest.mark.parametrize("m", [-3.0, -0.05, -1e-4, 0.0, 1e-5, 3e-4, 0.02, 0.09, 2.0])
@pytest.mark.parametrize("drop", [-0.06, -0.049, 0.0, 0.03, 0.0499, 0.3])
def test_its_partials_are_exact(law: object, m: float, drop: float) -> None:
    g = _net(0.05, None)
    g.elements["l"].correlation = law
    s = NetworkSolver(g)
    s.network.resolve_all_topology()
    x = np.array(s._build_x0(), dtype=float)
    names = s.unknown_names
    x[names.index("l.m_dot")] = m
    for n, P in (("q", 4e5), ("v", 4e5 * (1.0 - drop))):
        for i, name in enumerate(names):
            if name in (f"{n}.Pt", f"{n}.P"):
                x[i] = P
    row = next(i for i, (o, _) in enumerate(s._row_kinds(x)) if "'l'" in o)
    _, J = s._residuals_and_jacobian(x)
    fd = fd_jacobian(s, x)[row]
    scale = np.maximum(np.abs(x), 1e-3)
    np.testing.assert_allclose(J.toarray()[row] * scale, fd * scale, atol=2.0)  # of 4e5


def test_the_row_has_a_slope_in_the_flow_before_the_turn() -> None:
    """At a flow far from zero, with less than its drop across it, the row
    says that the flow is too large. The blend said nothing (0)."""
    s = NetworkSolver(_net(0.05, None))
    s.network.resolve_all_topology()
    x = np.array(s._build_x0(), dtype=float)
    names = s.unknown_names
    for name, value in (("l.m_dot", 0.01), ("q.Pt", 4e5), ("v.Pt", 3.95e5)):
        x[names.index(name)] = value
    row = next(i for i, (o, _) in enumerate(s._row_kinds(x)) if "'l'" in o)
    F, J = s._residuals_and_jacobian(x)
    by_flow = J.toarray()[row][names.index("l.m_dot")]
    # A Newton step in the flow alone takes it to where the drop belongs.
    assert np.asarray(F)[row] / by_flow == pytest.approx(0.01, rel=0.02)


@pytest.mark.parametrize("bore", [0.001, 0.002, 0.005, 0.01, 0.02, 0.05])
def test_a_loss_that_flows_in_a_small_pipe(bore: float) -> None:
    """A step meant for tens of g/s told the 16 g/s of a 5 mm pipe, its drop a
    little short of the loss's on the way, to stop: it did not solve."""
    g = FlowNetwork()
    for n, P in (("a", 11e5), ("o", 1e5)):
        g.add_node(PressureBoundary(n, Pt=P, Tt=300.0, Y=Y_AIR))
    for n in "pqr":
        g.add_node(PlenumNode(n))
    reg = "incompressible"
    hole: dict = {"Cd": 0.6, "correlation": "fixed", "regime": reg, "in_pipe": False}
    pipe: dict = {"length": 50.0 * bore, "diameter": bore, "regime": reg}
    g.add_element(OrificeElement("or", "a", "p", diameter=0.6 * bore, **hole))
    g.add_element(ChannelElement("c1", "p", "q", **pipe))
    g.add_element(ChannelElement("c2", "q", "r", **pipe))
    g.add_element(PressureLossElement("l", "r", "o", correlation=ConstantFractionLoss(xi=0.1)))
    r = _solve(g)
    # 639 kg/(s m2) of the pipe at 5 mm; friction moves it with the size.
    assert r["l.m_dot"] / bore**2 == pytest.approx(639.0, rel=0.35)
    assert "auto-retry" not in r["__message__"]
    assert "other form" not in r["__message__"]


def _wide(D: float, ratio: float, P: float, xi: float, chamber: bool) -> FlowNetwork:
    """A loss behind a passage far wider than the hole that sets the flow."""
    g = FlowNetwork()
    reg = "incompressible"
    hole: dict = {"Cd": 0.6, "correlation": "fixed", "regime": reg, "in_pipe": False}
    g.add_node(PressureBoundary("a", Pt=P, Tt=300.0, Y=Y_AIR))
    g.add_node(PressureBoundary("o", Pt=1e5, Tt=300.0, Y=Y_AIR))
    g.add_node(PlenumNode("q"))
    if chamber:
        g.add_node(MomentumChamberNode("r", area=ratio, regime=reg))
        g.add_element(OrificeElement("h", "a", "q", diameter=D, **hole))
        g.add_element(OrificeElement("w", "q", "r", diameter=0.1, **hole))
    else:
        g.add_node(PlenumNode("p"))
        g.add_node(PlenumNode("r"))
        g.add_element(ChannelElement("c", "a", "p", length=50 * D, diameter=D, regime=reg))
        g.add_element(OrificeElement("h", "p", "q", diameter=0.6 * D, **hole))
        wide = D * math.sqrt(ratio)
        g.add_element(ChannelElement("w", "q", "r", length=1.0, diameter=wide, regime=reg))
    g.add_element(PressureLossElement("l", "r", "o", correlation=ConstantFractionLoss(xi=xi)))
    return g


def test_a_wide_passage_beside_a_loss_does_not_set_its_step() -> None:
    """0.74 kg/s through a hole of 18 mm into a pipe of 0.95 m: 100 kg/(s m2) of
    that pipe are 71 kg/s, and with such a step the loss was told to stop."""
    g = _wide(0.03, 1000.0, 11e5, 0.0909, False)
    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve()
    assert r["__success__"], r["__message__"]
    assert "other form" not in r["__message__"], r["__message__"]


def test_a_loss_beside_a_chamber() -> None:
    """1.3 kg/s; 100 kg/(s m2) of its chamber are 10 kg/s."""
    r = _solve(_wide(0.05, 0.1, 3e5, 0.05, True))
    assert "other form" not in r["__message__"], r["__message__"]


def test_a_flow_below_the_step_takes_the_second_form() -> None:
    """20 g/s behind a wide pipe, against a step of 30: the first form fails,
    the second attempt has the plain blend."""
    r = _solve(_wide(0.005, 100.0, 11e5, 0.0909, False))
    assert "other form" in r["__message__"], r["__message__"]
    assert r["l.m_dot"] == pytest.approx(0.0202, rel=0.02)


@pytest.mark.parametrize("bore", [0.0005, 0.001, 0.005, 0.1])
@pytest.mark.parametrize("xi", [1e-4, 1e-3, 0.05])
@pytest.mark.parametrize("own_area", [True, False])
def test_a_solution_holds_the_law_at_any_size(bore: float, xi: float, own_area: bool) -> None:
    """A drive of 0.9 of the loss, which all but blocks it. With a step of 0.03
    kg/s at every size a 1 mm hole passed 2.0e-7 kg/s as solved, for 2.3e-8."""
    g = FlowNetwork()
    hole: dict = {"Cd": 0.6, "correlation": "fixed", "regime": "compressible", "in_pipe": False}
    g.add_node(PressureBoundary("a", Pt=1e5 * (1.0 + 0.9 * xi), Tt=300.0, Y=Y_AIR))
    g.add_node(PressureBoundary("o", Pt=1e5, Tt=300.0, Y=Y_AIR))
    g.add_node(PlenumNode("q"))
    g.add_node(PlenumNode("v"))
    g.add_element(OrificeElement("h", "a", "q", diameter=bore, **hole))
    area = math.pi / 4.0 * bore**2 if own_area else None
    law = ConstantFractionLoss(xi=xi)
    g.add_element(PressureLossElement("l", "q", "v", correlation=law, area=area))
    g.add_element(OrificeElement("k", "v", "o", diameter=bore, **hole))
    r = _solve(g)
    m, up, dn = r["l.m_dot"], r["q.Pt"], r["v.Pt"]
    w = 0.5 * (1.0 + math.tanh(m / (2.0 * g.elements["l"].reversal_width())))
    assert up - dn == pytest.approx(xi * (w * up - (1.0 - w) * dn), rel=1e-3)


def _second_form_net() -> FlowNetwork:
    return _wide(0.005, 100.0, 11e5, 0.0909, False)


@pytest.mark.parametrize("auto_retry", [True, False])
def test_the_second_form_solves_without_a_warning_of_the_first(auto_retry: bool) -> None:
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = NetworkSolver(_second_form_net()).solve(auto_retry=auto_retry)
    assert r["__success__"] and "other form" in r["__message__"]
    assert not [w for w in caught if "did not converge" in str(w.message)]


def test_an_error_in_the_second_form_leaves_the_first_ones_failure(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    s = NetworkSolver(_second_form_net())
    solve = s._solve_impl

    def failing(**kw: object) -> dict:
        if s._plain_loss_turn:
            raise ValueError("injected")
        return solve(**kw)

    monkeypatch.setattr(s, "_solve_impl", failing)
    with pytest.warns(Warning, match="did not converge"):
        r = s.solve(auto_retry=False)
    assert not r["__success__"] and "injected" not in r["__message__"]
    assert not s._plain_loss_turn


def test_a_code_error_in_the_second_form_is_raised(monkeypatch: pytest.MonkeyPatch) -> None:
    s = NetworkSolver(_second_form_net())
    solve = s._solve_impl

    def failing(**kw: object) -> dict:
        if s._plain_loss_turn:
            raise TypeError("injected")
        return solve(**kw)

    monkeypatch.setattr(s, "_solve_impl", failing)
    with pytest.raises(TypeError, match="injected"):
        s.solve(auto_retry=False)
    assert not s._plain_loss_turn


@pytest.mark.parametrize(
    "how", [{"auto_retry": False}, {"init_strategy": "homotopy", "auto_retry": False}, {"x0": True}]
)
def test_a_head_loss_finds_its_area_before_it_is_asked(how: dict) -> None:
    """A fresh solver whose first step is the attempt itself."""

    def net() -> FlowNetwork:
        g = FlowNetwork()
        g.add_node(PressureBoundary("a", Pt=1.2e5, Tt=300.0, Y=Y_AIR))
        g.add_node(PressureBoundary("o", Pt=1e5, Tt=300.0, Y=Y_AIR))
        g.add_node(PlenumNode("p"))
        g.add_element(ChannelElement("c", "a", "p", length=1.0, diameter=0.02))
        g.add_element(PressureLossElement("l", "p", "o", correlation=ConstantHeadLoss(zeta=1.5)))
        return g

    if "x0" in how:
        how = {"x0": np.asarray(NetworkSolver(net()).solve()["__x_solution__"])}
    r = NetworkSolver(net()).solve(**how)
    assert r["__success__"], r["__message__"]


def test_a_homotopy_step_has_one_form(monkeypatch: pytest.MonkeyPatch) -> None:
    """Its offset is the first form's residual at the start."""
    s = NetworkSolver(_second_form_net())
    forms: list[bool] = []

    def failing(**kw: object) -> dict:
        forms.append(s._plain_loss_turn)
        return {"__success__": False}

    monkeypatch.setattr(s, "_solve_impl", failing)
    s._homotopy_offset = np.zeros(1)
    s._solve_either_turn(timeout=None)
    assert forms == [False]


@pytest.mark.parametrize("seed", [464, 600])
def test_stress_networks_it_kept_from_solving(seed: int) -> None:
    """12 elements each; neither solved, nor with the boundary pressures
    nudged by 0.1 %."""
    path = Path(__file__).resolve().parents[2] / "scripts" / "stress" / "networks.py"
    spec = importlib.util.spec_from_file_location("stress_networks_1578", path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    g, _ = mod.FAMILIES["random"](seed)
    for e in (*g.elements.values(), *g.nodes.values()):
        if hasattr(e, "regime"):
            e.regime = "incompressible"
    _solve(g)
