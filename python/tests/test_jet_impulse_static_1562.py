"""An inclined jet's impulse belongs to the static it enters at (#1562).

A merge chamber's side stream drives against the static of the main face
(#1545), its axial impulse was reckoned down to the outlet's. For a jet of weak
drive that is a velocity it never has, and the chamber gained total pressure
from nothing: the second-law check left such a network without a solution. The
static the jets meet is an unknown of the network now.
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
    EnergyBoundary,
    FlowNetwork,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PressureBoundary,
)

Y_AIR = list(cb.species.dry_air_mass())
X_AIR = cb.species.dry_air()
R_AIR = cb.specific_gas_constant(X_AIR)
DUCT, AREA = 0.08, math.pi / 4.0 * 0.08**2


def _net(
    hole: float,
    angle: float,
    p_side: float = 120_100.0,
    p_gas: float = 120_090.0,
    p_exit: float = 119_500.0,
    regime: str = "compressible",
    n: int = 4,
) -> FlowNetwork:
    g = FlowNetwork()
    for name, P in (("side", p_side), ("gas", p_gas), ("exit", p_exit)):
        g.add_node(PressureBoundary(name, Pt=P, Tt=600.0, Y=Y_AIR))
    g.add_node(MomentumChamberNode("ch", main_inlet="duct", regime=regime))
    pipe: dict = {"length": 0.2, "diameter": DUCT, "regime": regime}
    g.add_element(ChannelElement("duct", "gas", "ch", **pipe))
    g.add_element(ChannelElement("tail", "ch", "exit", **pipe))
    for i in range(n):
        jet = OrificeElement(
            f"j{i}",
            "side",
            "ch",
            Cd=0.95,
            correlation="fixed",
            diameter=hole,
            regime=regime,
            injection_angle_deg=angle,
        )
        g.add_element(jet)
    return g


def _solve(g: FlowNetwork) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(g).solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    return r


@pytest.mark.parametrize(
    ("hole", "angle"),
    [(0.043, 0.0), (0.043, 30.0), (0.06, 30.0), (0.02, 0.0), (0.03, 120.0), (0.06, 150.0)],
)
def test_the_momentum_balance_by_hand(hole: float, angle: float) -> None:
    """Every term from the flows alone: P + rho u^2 at the main face, with the
    jets at the velocity sqrt(2 (Pt - P_face) / rho), against the outlet's."""
    r = _solve(_net(hole, angle, regime="incompressible"))
    P, m_out, m_main = r["ch.P"], r["tail.m_dot"], r["duct.m_dot"]
    P_face = r["j0.P_out"]
    rho, rho_side = P / (R_AIR * 600.0), 120_100.0 / (R_AIR * 600.0)
    assert r["j0.m_dot"] > 0.0
    assert m_main > 0.0
    w = math.sqrt(2.0 * (120_100.0 - P_face) / rho_side)
    impulse = 4.0 * r["j0.m_dot"] * w * math.cos(math.radians(angle))
    at_face = P_face + m_main**2 / (rho * AREA**2) + impulse / AREA
    at_outlet = P + m_out**2 / (rho * AREA**2)
    head = 0.5 * m_out**2 / (rho * AREA**2)
    assert at_face - at_outlet == pytest.approx(0.0, abs=2e-3 * head)
    # and the mixing loses total pressure
    assert r["__second_law__"]["ch"]["sigma_norm_high"] > 0.0


@pytest.mark.parametrize("p_side", [120_100.0, 125e3, 180e3, 900e3])
@pytest.mark.parametrize("angle", [30.0, 60.0, 150.0])
def test_the_compressible_balance_at_any_drive(p_side: float, angle: float) -> None:
    """From a jet of the chamber's own speed to one far past choking."""
    r = _solve(_net(0.01, angle, p_side=p_side))
    jet = cb.jet_impulse(r["j0.m_dot"], p_side, 600.0, r["j0.P_out"], X_AIR)
    J = 4.0 * jet.J * math.cos(math.radians(angle))
    face = cb.chamber_merge_face_state(
        r["duct.m_dot"], 600.0, X_AIR, r["tail.m_dot"], r["ch.P"], r["ch.Tt"], X_AIR, J, AREA
    )
    if r["duct.m_dot"] > 0.0:
        assert r["j0.P_out"] == pytest.approx(face.P_face, abs=0.1)


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize("angle", [0.0, 45.0, 150.0])
def test_the_jacobian_is_exact(regime: str, angle: float) -> None:
    s = NetworkSolver(_net(0.03, angle, p_side=125e3, regime=regime))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        x = np.asarray(s.solve()["__x_solution__"], dtype=float)
    assert "ch.P_side" in s.unknown_names
    x = x * (1.0 + 1e-4 * np.cos(np.arange(len(x))))
    _, J = s._residuals_and_jacobian(x)
    fd = fd_jacobian(s, x)
    scale = np.maximum(np.abs(x), 1e-3)
    size = np.maximum(np.abs(fd * scale).max(axis=1, keepdims=True), 1e-9)
    assert (np.abs((J.toarray() - fd) * scale) / size).max() < 1e-5


@pytest.mark.parametrize("angle", [90.0, 270.0])
def test_normal_jets_need_no_unknown(angle: float) -> None:
    s = NetworkSolver(_net(0.02, angle))
    s.network.resolve_all_topology()
    s._build_x0()
    assert "ch.P_side" not in s.unknown_names


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize("angle", [0.0, 30.0, 60.0])
@pytest.mark.parametrize("p_side", [1.05e5, 1.2e5, 3e5])
@pytest.mark.parametrize(
    "ends", [(1.02e5, 1e5), (1e5, 1e5), (1e5, 1.01e5)], ids=["along", "both ways", "back"]
)
def test_a_chamber_turned_round_is_the_same(
    regime: str, angle: float, p_side: float, ends: tuple[float, float]
) -> None:
    """The main inlet declared at the other end, the jets at 180 deg less
    their angle: the same side flow. Its impulse counted in full whichever
    way the jets' gas left, and the two differed by up to 28 %."""
    a = _solve(_net(0.015, angle, p_side, *ends, regime))
    b = _solve(_net(0.015, 180.0 - angle, p_side, *ends[::-1], regime))
    assert a["j0.m_dot"] == pytest.approx(b["j0.m_dot"], rel=0.02)


def test_the_impulse_share_is_continuous() -> None:
    """The jets' static as the outlet's flow crosses zero and the main's does."""
    g = _net(0.015, 120.0, 1.2e5, 1e5, 1e5)
    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        x = np.asarray(s.solve()["__x_solution__"], dtype=float)
    names = s.unknown_names
    row = [k for k, _ in s._row_kinds(x)].index("node 'ch'") + 1
    side = 4.0 * x[names.index("j0.m_dot")]
    for part in (0.0, 1.0):  # of the side streams' flow through the outlet
        values = []
        for step in (-1e-7, 1e-7):
            y = x.copy()
            y[names.index("tail.m_dot")] = (part + step) * side
            y[names.index("duct.m_dot")] = (part + step - 1.0) * side
            values.append(s._residuals_and_jacobian(y)[0][row])
        assert values[0] == pytest.approx(values[1], abs=0.05)


def test_a_face_below_zero_pressure_is_no_solution(monkeypatch: pytest.MonkeyPatch) -> None:
    """Incompressible, the balance has no sonic limit: jets strong enough ask
    for less than no pressure at the main face. The solve ended in an error."""
    s = NetworkSolver(_net(0.03, 0.0, 1.2e5, 1.02e5, 1e5, "incompressible"))
    monkeypatch.setattr(
        MomentumChamberNode, "main_face_state", lambda *_, **__: (-1.0, 1.0, {}, {})
    )
    monkeypatch.setattr(s, "_chamber_face", lambda *_: None)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(auto_retry=False)
    assert not r["__success__"]
    assert "below zero pressure" in r["__message__"]


def test_the_rows_of_a_heated_chamber_keep_their_units() -> None:
    """The jets' static is a pressure row before the Tt_target's."""
    g = _net(0.02, 30.0, p_side=1.3e5)
    heater = EnergyBoundary("heat", Tt_target=700.0)
    g.nodes["ch"].add_energy_boundary(heater)
    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve()
    assert r["__success__"], r["__message__"]
    assert r["ch.Tt"] == pytest.approx(700.0, rel=1e-6)
    x = np.asarray(r["__x_solution__"], dtype=float)
    kinds = [kind for owner, kind in s._row_kinds(x) if owner.startswith("node 'ch'")]
    assert kinds == ["p", "p", "T", "mdot"]
    checked = s.check_row_kinds(x)
    assert all(c["measured"] in (c["declared"], None) for c in checked), checked
    assert s._is_pressure_unknown("ch.P_side")
