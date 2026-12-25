"""Kernels that took slopes by finite difference, against Richardson ones.

A channel's Nu, h and T_aw, the sonic states, and the Bassett tees over the
common port's pressure, temperature and composition.
"""

from __future__ import annotations

import math
from collections.abc import Callable

import pytest

import combaero as cb
from combaero import _core

AIR = cb.species.dry_air()
Y_AIR = list(cb.mole_to_mass(AIR))
# Products with hydrogen and steam, no species absent that a slope is asked of.
Y_HOT = list(
    cb.mole_to_mass(cb.species.from_mapping({"N2": 0.68, "H2O": 0.16, "CO2": 0.1, "H2": 0.06}))
)


def _slope(f: Callable[[float], float], x: float, h: float) -> float:
    """Central difference with its h^2 and h^4 errors removed."""
    d = [(f(x + s) - f(x - s)) / (2.0 * s) for s in (h, h / 2.0, h / 4.0)]
    e = [(4.0 * d[1] - d[0]) / 3.0, (4.0 * d[2] - d[1]) / 3.0]
    return (16.0 * e[1] - e[0]) / 15.0


def _one_sided(f: Callable[[float], float], h: float) -> float:
    """Slope of f at 0 from values at 0 and above."""
    d = [(f(s) - f(0.0)) / s for s in (h, h / 2.0, h / 4.0)]
    e = [2.0 * d[1] - d[0], 2.0 * d[2] - d[1]]
    return (4.0 * e[1] - e[0]) / 3.0


@pytest.mark.parametrize("Re", [1e-3, 5e3, 1e5, 4e6])
@pytest.mark.parametrize("Pr", [0.7, 5.0])
def test_petukhov_is_linear_in_re_at_a_given_friction(Re: float, Pr: float) -> None:
    nu, dnu = _core.nusselt_and_jacobian_petukhov(Re, Pr, 0.02).result
    assert dnu == pytest.approx(nu / Re, rel=1e-15, abs=0.0)


@pytest.mark.parametrize("correlation", ["gnielinski", "petukhov"])
@pytest.mark.parametrize("Re", [2600.0, 3300.0, 6000.0, 5e4, 2e6])
@pytest.mark.parametrize("roughness", [0.0, 5e-5])
@pytest.mark.parametrize("Y", [Y_AIR, Y_HOT], ids=["air", "products"])
def test_channel_slopes(correlation: str, Re: float, roughness: float, Y: list[float]) -> None:
    """h and T_aw over the flow and the temperature at a given flow: Nu's
    slopes by Re and Pr, the friction's with its multiplier, k(T), Pr(T), cp(T).
    2600 and 3300 lie in the laminar and the rough band."""
    X = list(cb.mass_to_mole(Y))
    T, P, D = 640.0, 4e5, 0.02
    A = math.pi * D * D / 4.0

    def at(m: float, t: float = T) -> _core.ChannelResult:
        u = m / (cb.density(t, P, X) * A)
        kw = {"correlation": correlation, "roughness": roughness, "f_multiplier": 1.3}
        return _core.channel_smooth(t, P, X, u, D, 1.0, Nu_multiplier=0.8, **kw)

    m = Re * cb.viscosity(T, P, X) * A / D
    r = at(m)
    assert r.dh_dmdot == pytest.approx(_slope(lambda x: at(x).h, m, 1e-3 * m), rel=1e-7)
    by_t = _slope(lambda t: at(m, t).h, T, 0.4)
    assert r.dh_dT == pytest.approx(by_t, rel=1e-7, abs=1e-8 * r.h / T)
    rise = _slope(lambda t: at(m, t).T_aw - t, T, 0.4)
    assert r.dT_aw_dT - 1.0 == pytest.approx(rise, rel=1e-6, abs=1e-11)


def test_a_channel_below_10_k() -> None:
    """The kernel's density leaves 1/T there."""
    m, A = 2e-3, math.pi * 1e-4

    def at(t: float) -> float:
        rho = _core.density_and_jacobians(t, 4e5, AIR)[0]
        return _core.channel_smooth(t, 4e5, AIR, m / (rho * A), 0.02, 1.0).T_aw - t

    rho = _core.density_and_jacobians(5.0, 4e5, AIR)[0]
    r = _core.channel_smooth(5.0, 4e5, AIR, m / (rho * A), 0.02, 1.0)
    assert r.dT_aw_dT - 1.0 == pytest.approx(_slope(at, 5.0, 0.1), rel=1e-3)


@pytest.mark.parametrize("share", [0.9985, 0.9995, 1.2])
@pytest.mark.parametrize("Y", [Y_AIR, Y_HOT], ids=["air", "products"])
def test_a_duct_near_choking(share: float, Y: list[float]) -> None:
    """From 0.998 of the sonic flux on, the flux is held short of it, and
    moves with it over the temperature and the composition."""
    X = list(cb.mass_to_mole(Y))
    Tt, Pt = 900.0, 3e5
    G = share * cb.mass_flux_isentropic(Tt, Pt, cb.critical_pressure_ratio(Tt, Pt, X) * Pt, X)
    s = _core.duct_htc_static_state(Tt, Pt, G, X)
    by_t = _slope(lambda t: _core.duct_htc_static_state(t, Pt, G, X).G_eff, Tt, 0.05)
    assert s.dGeff_dTt != 0.0
    assert s.dGeff_dTt == pytest.approx(by_t, rel=1e-5)

    dY = _core.duct_htc_static_state_dY(Tt, Pt, G, X, s).dGeff_dY
    along = sum(d * y for d, y in zip(dY, Y, strict=True))
    for i, y in enumerate(Y):

        def entering(x: float, i: int = i) -> float:
            """The flux with x kg of species i mixed into 1 kg."""
            y_x = [(v + (x if k == i else 0.0)) / (1.0 + x) for k, v in enumerate(Y)]
            return _core.duct_htc_static_state(Tt, Pt, G, list(cb.mass_to_mole(y_x))).G_eff

        # 1e-4 of hydrogen would leave the range near choking.
        by_y = _slope(entering, 0.0, 2e-5) if y > 1e-3 else _one_sided(entering, 1e-5)
        assert dY[i] - along == pytest.approx(by_y, rel=1e-5, abs=1e-6 * G), i


@pytest.mark.parametrize("total", [1.0, 0.8])
def test_a_sonic_pressure_over_the_composition(total: float) -> None:
    Y = [total * v for v in Y_HOT]

    def at(i: int, dy: float) -> float:
        return _core.sonic_static_pressure(1500.0, 700.0, [*Y[:i], Y[i] + dy, *Y[i + 1 :]]).P

    r = _core.sonic_static_pressure(1500.0, 700.0, Y)
    for i, v in enumerate(Y):
        if v > 1e-3:
            by_y = _slope(lambda x, i=i: at(i, x), 0.0, 1e-3)
        else:
            by_y = _one_sided(lambda x, i=i: at(i, x), 1e-4)
        assert r.dP_dY[i] == pytest.approx(by_y, rel=1e-5), i


@pytest.mark.parametrize(
    "tee", [_core.merging_tee_residuals_and_jacobian, _core.branching_tee_residuals_and_jacobian]
)
@pytest.mark.parametrize("m_com", [0.5, -0.5])
@pytest.mark.parametrize("total", [1.0, 0.8])
def test_tee_slopes_over_the_common_state(tee: Callable, m_com: float, total: float) -> None:
    """The drives are zero, so that a residual is the loss alone, to all
    digits. The mass fractions are raw, their sum need not be 1; a species
    that is absent has the slope of its entering (half of it until then)."""
    Y = [total * v for v in Y_AIR]

    def at(
        P: float = 2e5, T: float = 600.0, dY: float = 0.0, i: int = 0
    ) -> _core.TeeJunctionResult:
        y = [v + (dY if k == i else 0.0) for k, v in enumerate(Y)]
        return tee(m_com, 0.2, 0.0, 0.0, P, T, y, math.pi / 3, 1.2, 0.01)

    r = at()
    for path in ("straight", "branch"):
        value = f"R_{path}"
        assert getattr(r, value) != 0.0
        by_p = _slope(lambda x, v=value: getattr(at(P=x), v), 2e5, 2e3)
        by_t = _slope(lambda x, v=value: getattr(at(T=x), v), 600.0, 6.0)
        assert getattr(r, f"dR_{path}_dP_static_com") == pytest.approx(by_p, rel=1e-9)
        assert getattr(r, f"dR_{path}_dT_com") == pytest.approx(by_t, rel=1e-9)
        for i, y in enumerate(Y):

            def over_y(x: float, v: str = value, i: int = i) -> float:
                return getattr(at(dY=x, i=i), v)

            by_y = _slope(over_y, 0.0, 1e-4) if y > 1e-3 else _one_sided(over_y, 1e-5)
            assert getattr(r, f"dR_{path}_dY_com")[i] == pytest.approx(by_y, rel=1e-6), i
