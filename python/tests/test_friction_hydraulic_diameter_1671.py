"""The friction of a smooth duct that is not round (#1671).

It was the round duct's of the same area: a given ``Dh`` moved the reported f
and the heat transfer, not the flow, 3 to 39 % too much of it in flat ducts.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

import combaero as cb
from combaero import _solver_tools
from combaero.network import (
    ChannelElement,
    ConvectiveSurface,
    CrossflowSegmentElement,
    FlowNetwork,
    ImpingementCrossflowElement,
    NetworkMixtureState,
    NetworkSolver,
    PressureBoundary,
    RibbedModel,
)

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _fd_jacobian import fd_jacobian, scaled_error  # noqa: E402

_AIR = cb.species.dry_air_mass()
_X = cb.mass_to_mole(_AIR)
_H, _W, _L = 0.004, 0.04, 0.2  # a gap 10 : 1
_A = _H * _W
_DH = 2.0 * _A / (_H + _W)
_ROUND = math.sqrt(4.0 * _A / math.pi)


def _net(e: ChannelElement, PR: float) -> FlowNetwork:
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=PR * 1.0e5, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("b", Pt=1.0e5, Tt=300.0, Y=_AIR))
    g.add_element(e)
    return g


def _duct(kind: str, regime: str = "compressible", Dh: float | None = _DH) -> ChannelElement:
    kw: dict = {} if Dh is None else {"Dh": Dh}
    if kind == "channel":
        return ChannelElement("d", "a", "b", length=_L, diameter=_ROUND, regime=regime, **kw)
    return CrossflowSegmentElement("d", "a", "b", _L, _A, regime=regime, entry_K=0.0, **kw)


def _solve(e: ChannelElement, PR: float) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(_net(e, PR))
    r = s.solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    return s, r


@pytest.mark.parametrize("kind", ["channel", "segment"])
@pytest.mark.parametrize("PR", [1.02, 1.3, 3.0])
def test_a_flat_duct_has_its_own_friction(kind: str, PR: float) -> None:
    """The Fanno flow of length L and diameter 4 A / perimeter, per area. 7 to
    16 % less than the round duct's."""
    e = _duct(kind)
    m, rough = _solve(e, PR)[1]["d.m_dot"], e.roughness
    G = {
        D: cb.fanno_channel_flow(PR * 1.0e5, 300.0, _X, 1.0e5, False, _L, D, rough, "haaland").G
        for D in (_DH, _ROUND)
    }
    # To the friction factor's viscosity, at T0 for the kernel's at T (#1652).
    assert m == pytest.approx(_A * G[_DH], rel=2.5e-3)
    assert G[_ROUND] > 1.07 * G[_DH]


@pytest.mark.parametrize("kind", ["channel", "segment"])
def test_the_regimes_meet(kind: str) -> None:
    m = [
        _solve(_duct(kind, reg), 1.001)[1]["d.m_dot"] for reg in ("compressible", "incompressible")
    ]
    assert m[0] == pytest.approx(m[1], rel=2e-3)


def test_laminar_flow_between_the_walls() -> None:
    """dP = 32 mu L u / Dh^2, the factor 64 / Re of the correlations: a round
    duct's. Between parallel walls it is 96 / Re, 85 at 10 : 1: such a laminar
    flow is 32 % too high still (it was 5 times as much by the round diameter).
    A stated limit, not a check of the physics."""
    m, T, P = 1e-6, 300.0, 1.0e5
    r = _solver_tools.channel_residuals_and_jacobian(
        m, P, P, T, _AIR, P, _L, _ROUND, 0.0, "haaland", Dh=_DH
    )
    rho, mu = cb.density(T, P, _X), cb.viscosity(T, P, _X)
    assert m * _DH / (_A * mu) < 100.0
    assert r.dP_calc == pytest.approx(32.0 * mu * _L * m / (rho * _A) / _DH**2, rel=1e-4)
    with pytest.raises(ValueError, match="Dh"):
        _solver_tools.channel_residuals_and_jacobian(
            m, P, P, T, _AIR, P, _L, _ROUND, 0.0, "haaland", Dh=-1.0
        )


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
def test_its_slopes_meet_finite_differences(regime: str) -> None:
    s, r = _solve(_duct("channel", regime), 1.3)
    x = np.array(r["__x_solution__"]) * 1.001
    J = s._residuals_and_jacobian(x)[1].toarray()  # noqa: SLF001
    assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-7


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
def test_a_round_duct_is_unchanged(regime: str) -> None:
    """Its Dh given or not: bit for bit."""
    a, b = (_solve(_duct("channel", regime, Dh), 1.3)[1]["d.m_dot"] for Dh in (None, _ROUND))
    assert a == b


def test_the_wetted_wall_is_the_perimeters() -> None:
    """The default heat-transfer area: 2 (H + W) L, not that of the round duct."""
    for Dh, want in ((_DH, 2.0 * (_H + _W) * _L), (None, math.pi * _ROUND * _L)):
        e = _duct("channel", Dh=Dh)
        e.surface = ConvectiveSurface(area=0.0)
        _solve(e, 1.3)
        assert e.surface.area == pytest.approx(want, rel=1e-12)


def test_a_ribbed_wall_without_an_area_is_the_perimeters_too() -> None:
    """Its friction is its own law's and unchanged, its default area is not."""
    e = _duct("channel")
    e.surface = ConvectiveSurface(area=0.0, model=RibbedModel(e_D=0.05, p_e=10.0, W_H=1.0))
    _solve(e, 1.3)
    assert e.surface.area == pytest.approx(2.0 * (_H + _W) * _L, rel=1e-12)


def test_an_impingement_gap_takes_its_own() -> None:
    e = ImpingementCrossflowElement("d", "a", "b", length=0.1, height=_H, span=_W)
    assert e._friction_diameter() == pytest.approx(_DH)  # noqa: SLF001


def test_the_profile_ends_at_the_ducts_own_exit() -> None:
    """The static at the end of the marched profile is the outlet's."""
    for regime in ("compressible", "incompressible"):
        s, r = _solve(_duct("channel", regime), 1.1)
        at = NetworkMixtureState(P=1.1e5, Pt=1.1e5, Tt=300.0, m_dot=r["d.m_dot"], Y=_AIR)
        profile = s.network.elements["d"].get_spatial_profile(at)
        assert profile[-1].P < profile[0].P
        if regime == "compressible":
            assert pytest.approx(1.0e5, rel=2e-3) == profile[-1].P
