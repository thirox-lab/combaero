"""Raw-Y composition Jacobian tests for off-simplex mass fractions (#1356).

Every kernel that normalises its raw mass-fraction input Y through
``normalize_fractions(Y)`` evaluates a function of X(Y) = mass_to_mole(hat_Y),
where hat_Y[k] = max(Y[k], 0) / S and S = sum max(Y[k], 0) (above 1e-10).
An along-simplex gradient at X is S times the derivative in the raw Y the
kernel reads, and fails to zero clamped negative entries.

Bounds:
- Direct kernel columns: central difference at step h = 1e-6 (second-order
  forward difference at absent species Y[k] == 0) compared against analytic
  partials normalized by max |g_an|; bound 1e-6 (measured errors are
  1e-11 .. 7e-9 from O(h^2) truncation and inner static-T solve tolerance
  1e-10; unfixed errors are 0.30 .. 0.43 at S = 0.7 / 1.3 and O(1) on clamped
  negatives).
- Stream mixer and combustion-from-streams: bound 1e-6 relative (unfixed
  errors are 0.16 .. 0.67 on Tt and > 1 on Y_mix).
- Network Jacobian (Issue #1356 merge network with boundary sum(Y) = 0.5):
  scaled_error bound 1e-6 (measured <= 2e-8; unfixed channel row is 1.38e-3).
"""

from __future__ import annotations

import warnings
from collections.abc import Callable

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian, scaled_error

import combaero as cb
from combaero import _solver_tools
from combaero.network import (
    ChannelElement,
    FlowNetwork,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)

SCALES = (0.7, 1.0, 1.3)
KERNEL_TOL = 1e-6


def _base_y() -> list[float]:
    y = [0.0] * cb.num_species()
    for name, val in (
        ("N2", 0.74),
        ("O2", 0.22),
        ("H2O", 0.02),
        ("CH4", 0.015),
        ("AR", 0.005),
    ):
        y[cb.species_index_from_name(name)] = val
    return y


def _rad_y() -> list[float]:
    y = [0.0] * cb.num_species()
    for name, val in (
        ("N2", 0.72),
        ("O2", 0.15),
        ("H2O", 0.08),
        ("CO2", 0.045),
        ("AR", 0.005),
    ):
        y[cb.species_index_from_name(name)] = val
    return y


def _fd_raw_y_error(
    fn_val: Callable[[list[float]], float],
    fn_grad: Callable[[list[float]], list[float]],
    y: list[float],
    indices: list[int],
    h: float = 1e-6,
) -> float:
    g_an = np.asarray(fn_grad(y), dtype=float)
    scale = max(float(np.max(np.abs(g_an))), 1e-30)
    worst = 0.0
    for k in indices:
        if y[k] < 0.0:
            # Clamped to 0 by normalize_fractions: local slope is identically 0.
            fd = 0.0
        elif y[k] == 0.0:
            # Right-hand second-order difference for absent species.
            yp = list(y)
            yp[k] += h
            yp2 = list(y)
            yp2[k] += 2.0 * h
            fd = (-3.0 * fn_val(y) + 4.0 * fn_val(yp) - fn_val(yp2)) / (2.0 * h)
        else:
            yp = list(y)
            ym = list(y)
            yp[k] += h
            ym[k] -= h
            fd = (fn_val(yp) - fn_val(ym)) / (2.0 * h)
        worst = max(worst, abs(float(g_an[k]) - fd) / scale)
    return worst


def _assert_raw_y_column(
    fn_val: Callable[[list[float]], float],
    fn_grad: Callable[[list[float]], list[float]],
    y0: list[float],
    indices: list[int],
    neg_idx: int,
    neg_val: float = -0.02,
    h: float = 1e-6,
) -> None:
    for s in SCALES:
        y = [s * v for v in y0]
        err = _fd_raw_y_error(fn_val, fn_grad, y, indices, h=h)
        assert err < KERNEL_TOL, f"S={s}: rel err {err:.3e} >= {KERNEL_TOL}"

    # Clamped negative entry at off-simplex S = 0.7: must have slope 0 and
    # must not perturb S = sum max(Y, 0) for the remaining entries.
    y_neg = [0.7 * v for v in y0]
    y_neg[neg_idx] = neg_val
    g_neg = np.asarray(fn_grad(y_neg), dtype=float)
    assert g_neg[neg_idx] == 0.0, f"clamped negative entry has slope {g_neg[neg_idx]:.3e}"
    err_neg = _fd_raw_y_error(fn_val, fn_grad, y_neg, indices, h=h)
    assert err_neg < KERNEL_TOL, f"negative-entry case: rel err {err_neg:.3e} >= {KERNEL_TOL}"


CHECK_INDICES = [cb.species_index_from_name(n) for n in ("N2", "O2", "H2O", "CH4", "AR", "CO2")]
NEG_INDEX = cb.species_index_from_name("CO2")


def test_orifice_incompressible_raw_y_reproducer_1356() -> None:
    """Issue #1356 reproducer: orifice_residuals_and_jacobian at S = 0.7, 1.0, 1.3."""
    y0 = _base_y()

    def val(y: list[float]) -> float:
        return float(
            _solver_tools.orifice_residuals_and_jacobian(
                0.01, 1.2e5, 1.2e5, 300.0, y, 1.0e5, 0.6, 1e-4, 0.0, -1.0
            ).m_dot_calc
        )

    def grad(y: list[float]) -> list[float]:
        return list(
            _solver_tools.orifice_residuals_and_jacobian(
                0.01, 1.2e5, 1.2e5, 300.0, y, 1.0e5, 0.6, 1e-4, 0.0, -1.0
            ).d_mdot_dY_up
        )

    _assert_raw_y_column(val, grad, y0, CHECK_INDICES, NEG_INDEX)

    # Below kNormalizeMinSum (1e-10): normalize_fractions passes Y through
    # unclamped, while mass_to_mole still divides by sum(Y_k / W_k).
    y_tiny = [1e-11 * v for v in y0]
    err_tiny = _fd_raw_y_error(val, grad, y_tiny, CHECK_INDICES[:5], h=1e-16)
    assert err_tiny < KERNEL_TOL, f"S=1e-11 rel err {err_tiny:.3e}"


def test_channel_incompressible_raw_y_shared_helper() -> None:
    """Channel regression after refactoring #1352 onto the shared helper."""
    y0 = _base_y()

    def val(y: list[float]) -> float:
        return float(
            _solver_tools.channel_residuals_and_jacobian(
                0.02, 1.2e5, 1.2e5, 350.0, y, 1.0e5, 1.0, 0.02, 1e-5, "haaland", 1.0, True
            ).dP_calc
        )

    def grad(y: list[float]) -> list[float]:
        return list(
            _solver_tools.channel_residuals_and_jacobian(
                0.02, 1.2e5, 1.2e5, 350.0, y, 1.0e5, 1.0, 0.02, 1e-5, "haaland", 1.0, True
            ).d_dP_dY_up
        )

    _assert_raw_y_column(val, grad, y0, CHECK_INDICES, NEG_INDEX)


@pytest.mark.parametrize(
    ("incompressible", "mdot", "pt", "p"),
    [
        (True, 0.05, 1.2e5, 1.15e5),
        (False, 0.05, 1.2e5, 1.10e5),
        (False, 0.50, 1.2e5, 0.40e5),
    ],
    ids=["incomp", "comp_subsonic", "comp_bounded"],
)
def test_momentum_chamber_raw_y(incompressible: bool, mdot: float, pt: float, p: float) -> None:
    y0 = _base_y()
    _assert_raw_y_column(
        lambda y: float(
            _solver_tools.momentum_chamber_residual_and_jacobian(
                p, pt, mdot, 350.0, y, 1e-3, incompressible
            ).residual
        ),
        lambda y: list(
            _solver_tools.momentum_chamber_residual_and_jacobian(
                p, pt, mdot, 350.0, y, 1e-3, incompressible
            ).d_res_dY
        ),
        y0,
        CHECK_INDICES,
        NEG_INDEX,
    )
    _assert_raw_y_column(
        lambda y: float(
            _solver_tools.momentum_chamber_residual_and_jacobian(
                p, pt, mdot, 350.0, y, 1e-3, incompressible
            ).rho_static
        ),
        lambda y: list(
            _solver_tools.momentum_chamber_residual_and_jacobian(
                p, pt, mdot, 350.0, y, 1e-3, incompressible
            ).drho_dY
        ),
        y0,
        CHECK_INDICES,
        NEG_INDEX,
    )
    if not incompressible:
        _assert_raw_y_column(
            lambda y: float(
                _solver_tools.momentum_chamber_residual_and_jacobian(
                    p, pt, mdot, 350.0, y, 1e-3, False
                ).T_static
            ),
            lambda y: list(
                _solver_tools.momentum_chamber_residual_and_jacobian(
                    p, pt, mdot, 350.0, y, 1e-3, False
                ).dT_static_dY
            ),
            y0,
            CHECK_INDICES,
            NEG_INDEX,
        )


@pytest.mark.parametrize(("beta", "p1"), [(0.0, 1.5e5), (0.5, 1.45e5)], ids=["beta0", "beta05"])
def test_orifice_compressible_raw_y(beta: float, p1: float) -> None:
    y0 = _base_y()
    _assert_raw_y_column(
        lambda y: float(
            _solver_tools.orifice_compressible_residuals_and_jacobian(
                0.01, 1.5e5, p1, 400.0, y, 1.0e5, 0.7, 1e-4, beta
            ).m_dot_calc
        ),
        lambda y: list(
            _solver_tools.orifice_compressible_residuals_and_jacobian(
                0.01, 1.5e5, p1, 400.0, y, 1.0e5, 0.7, 1e-4, beta
            ).d_mdot_dY_up
        ),
        y0,
        CHECK_INDICES,
        NEG_INDEX,
    )


def test_orifice_jobson_and_iso5167_raw_y() -> None:
    y0 = _base_y()
    _assert_raw_y_column(
        lambda y: float(
            _solver_tools.orifice_jobson_residuals_and_jacobian(
                0.01, 1.5e5, 1.45e5, 400.0, y, 1.0e5, 0.65, 1e-4, 0.4, 0.98
            ).m_dot_calc
        ),
        lambda y: list(
            _solver_tools.orifice_jobson_residuals_and_jacobian(
                0.01, 1.5e5, 1.45e5, 400.0, y, 1.0e5, 0.65, 1e-4, 0.4, 0.98
            ).d_mdot_dY_up
        ),
        y0,
        CHECK_INDICES,
        NEG_INDEX,
    )
    _assert_raw_y_column(
        lambda y: float(
            _solver_tools.orifice_iso5167_residuals_and_jacobian(
                0.01, 1.5e5, 1.48e5, 400.0, y, 1.3e5, 0.61, 1e-4, 0.4
            ).m_dot_calc
        ),
        lambda y: list(
            _solver_tools.orifice_iso5167_residuals_and_jacobian(
                0.01, 1.5e5, 1.48e5, 400.0, y, 1.3e5, 0.61, 1e-4, 0.4
            ).d_mdot_dY_up
        ),
        y0,
        CHECK_INDICES,
        NEG_INDEX,
    )


@pytest.mark.parametrize(
    ("incompressible", "g_flux"),
    [(True, 100.0), (False, 150.0), (False, 500.0)],
    ids=["incomp", "comp_subsonic", "comp_choked"],
)
def test_approach_static_pressure_raw_y(incompressible: bool, g_flux: float) -> None:
    y0 = _base_y()
    _assert_raw_y_column(
        lambda y: float(
            _solver_tools.approach_static_pressure(1.5e5, 350.0, g_flux, y, incompressible).P
        ),
        lambda y: list(
            _solver_tools.approach_static_pressure(1.5e5, 350.0, g_flux, y, incompressible).dP_dY
        ),
        y0,
        CHECK_INDICES,
        NEG_INDEX,
    )


@pytest.mark.parametrize(
    ("incompressible", "g_flux"),
    [(True, 100.0), (False, 150.0), (False, 500.0)],
    ids=["incomp", "comp_subsonic", "comp_choked"],
)
def test_discharge_total_pressure_raw_y(incompressible: bool, g_flux: float) -> None:
    y0 = _base_y()
    _assert_raw_y_column(
        lambda y: float(
            _solver_tools.discharge_total_pressure(1.0e5, 350.0, g_flux, y, incompressible).Pt
        ),
        lambda y: list(
            _solver_tools.discharge_total_pressure(1.0e5, 350.0, g_flux, y, incompressible).dPt_dY
        ),
        y0,
        CHECK_INDICES,
        NEG_INDEX,
    )


def test_area_change_flow_raw_y_and_clamped_negative() -> None:
    y0 = _base_y()
    _assert_raw_y_column(
        lambda y: float(
            cb.area_change_flow(
                1.5e5, 350.0, y, 1.2e5, 2e-4, 4e-4, "sharp", 0.0, 0.0, False, True
            ).m_dot
        ),
        lambda y: list(
            cb.area_change_flow(
                1.5e5, 350.0, y, 1.2e5, 2e-4, 4e-4, "sharp", 0.0, 0.0, False, True
            ).dm_dY
        ),
        y0,
        CHECK_INDICES,
        NEG_INDEX,
    )


def test_wsgg_bordbar2021_raw_y_clamped_negative() -> None:
    y0 = _rad_y()
    idx_rad = [cb.species_index_from_name(n) for n in ("N2", "O2", "H2O", "CO2", "AR", "H2")]
    neg_h2 = cb.species_index_from_name("H2")
    _assert_raw_y_column(
        lambda y: float(cb.gas_emissivity_bordbar2021_mixture(1400.0, 2.0e5, y, 0.3).eps),
        lambda y: list(cb.gas_emissivity_bordbar2021_mixture(1400.0, 2.0e5, y, 0.3).deps_dY),
        y0,
        idx_rad,
        neg_h2,
        neg_val=-5e-13,
    )


def test_hole_supply_recovery_cd_ratio_delegated_raw_y() -> None:
    """hole_supply_recovery_cd_ratio delegates to orifice_compressible_residuals_and_jacobian."""
    y0 = _base_y()
    # The ratio m_s / m_t cancels the leading sqrt(MW) dependence, leaving
    # d(ratio)/dY ~ 3e-4; step h = 1e-4 keeps inner calc_T_from_s (tol 1e-10)
    # cancellation noise below 3e-7 relative.
    _assert_raw_y_column(
        lambda y: float(
            cb.hole_supply_recovery_cd_ratio(1.4e5, 385.0, 1.5e5, 400.0, 1.0e5, y, 0.3, False).ratio
        ),
        lambda y: list(
            cb.hole_supply_recovery_cd_ratio(1.4e5, 385.0, 1.5e5, 400.0, 1.0e5, y, 0.3, False).d_dY
        ),
        y0,
        CHECK_INDICES,
        NEG_INDEX,
        h=1e-4,
    )


def test_mixer_from_streams_and_jacobians_off_simplex() -> None:
    """mixer_from_streams_and_jacobians chains normalize_fractions and uses normalized cp_mix."""
    y_air = list(cb.mole_to_mass(list(cb.species.dry_air())))
    y_h2n2 = [0.0] * cb.num_species()
    y_h2n2[cb.species_index_from_name("H2")] = 0.1
    y_h2n2[cb.species_index_from_name("N2")] = 0.9
    y1 = [0.5 * v for v in y_h2n2]
    y2 = list(y_air)
    k_co2 = cb.species_index_from_name("CO2")
    y1[k_co2] = -0.01  # forces negative mixed fraction Y_mix[CO2] < 0 when m1, m2 mix

    def eval_mix(
        m1: float,
        m2: float,
        t1: float = 350.0,
        t2: float = 300.0,
        s1y: list[float] | None = None,
        s2y: list[float] | None = None,
        q: float = 500.0,
        frac: float = 0.1,
    ) -> cb._core.MixerResult:
        return _solver_tools.mixer_from_streams_and_jacobians(
            [
                cb.MassStream(m1, t1, 1.5e5, list(y1 if s1y is None else s1y)),
                cb.MassStream(m2, t2, 1.5e5, list(y2 if s2y is None else s2y)),
            ],
            q,
            frac,
        )

    m1, m2 = 0.02, 0.05
    r0 = eval_mix(m1, m2)

    # d/dm1
    hm = 1e-7
    rp, rm = eval_mix(m1 + hm, m2), eval_mix(m1 - hm, m2)
    dt_dm1_fd = (rp.Tt_mix - rm.Tt_mix) / (2.0 * hm)
    assert abs(r0.dTt_mix_d_stream[0].d_mdot - dt_dm1_fd) / abs(dt_dm1_fd) < KERNEL_TOL
    dy_dm1_fd = (np.asarray(rp.Y_mix) - np.asarray(rm.Y_mix)) / (2.0 * hm)
    dy_dm1_an = np.asarray([r0.dY_mix_d_stream[k][0].d_mdot for k in range(len(y_air))])
    assert float(np.max(np.abs(dy_dm1_an - dy_dm1_fd))) < KERNEL_TOL
    assert dy_dm1_an[k_co2] == 0.0

    # d/dT1 and d/dQ (both divide by cp_mix)
    ht = 1e-4
    dt_dt1_fd = (
        eval_mix(m1, m2, t1=350.0 + ht).Tt_mix - eval_mix(m1, m2, t1=350.0 - ht).Tt_mix
    ) / (2.0 * ht)
    assert abs(r0.dTt_mix_d_stream[0].d_Tt - dt_dt1_fd) / abs(dt_dt1_fd) < KERNEL_TOL
    hq = 1e-3
    dt_dq_fd = (eval_mix(m1, m2, q=500.0 + hq).Tt_mix - eval_mix(m1, m2, q=500.0 - hq).Tt_mix) / (
        2.0 * hq
    )
    assert abs(r0.dTt_mix_dQ - dt_dq_fd) / abs(dt_dq_fd) < KERNEL_TOL

    # d/dY1[k] for positive (N2) and clamped negative (CO2) species
    hy = 1e-6
    for sp_name in ("N2", "H2", "CO2"):
        k = cb.species_index_from_name(sp_name)
        y1p, y1m = list(y1), list(y1)
        y1p[k] += hy
        y1m[k] -= hy
        rp, rm = eval_mix(m1, m2, s1y=y1p), eval_mix(m1, m2, s1y=y1m)
        dt_dy_fd = (rp.Tt_mix - rm.Tt_mix) / (2.0 * hy)
        dt_dy_an = r0.dTt_mix_d_stream[0].d_Y[k]
        assert abs(dt_dy_an - dt_dy_fd) / max(abs(dt_dy_fd), 1.0) < KERNEL_TOL
        dy_dy_fd = (np.asarray(rp.Y_mix) - np.asarray(rm.Y_mix)) / (2.0 * hy)
        dy_dy_an = np.asarray([r0.dY_mix_d_stream[j][0].d_Y[k] for j in range(len(y_air))])
        assert float(np.max(np.abs(dy_dy_an - dy_dy_fd))) < KERNEL_TOL


@pytest.mark.parametrize(
    ("s1", "s2", "frac"),
    [(5e-11, 5e-11, 0.0), (5e-11, 2e-11, 0.1)],
    ids=["review_reproducer", "asymmetric_with_fraction"],
)
def test_mixer_from_streams_below_normalize_min_sum(s1: float, s2: float, frac: float) -> None:
    """Below kNormalizeMinSum (1e-10), mixer Tt partials use cp_mass(T, X_mix) and 1/S_raw."""
    y_h2n2 = [0.0] * cb.num_species()
    y_h2n2[cb.species_index_from_name("H2")] = 0.1
    y_h2n2[cb.species_index_from_name("N2")] = 0.9
    y_air_2 = [0.0] * cb.num_species()
    y_air_2[cb.species_index_from_name("N2")] = 0.77
    y_air_2[cb.species_index_from_name("O2")] = 0.23
    y1 = [s1 * v for v in y_h2n2]
    y2 = [s2 * v for v in y_air_2]

    def eval_mix(
        m1: float,
        m2: float,
        t1: float = 350.0,
        t2: float = 300.0,
        s1y: list[float] | None = None,
        q: float = 500.0,
    ) -> cb._core.MixerResult:
        return _solver_tools.mixer_from_streams_and_jacobians(
            [
                cb.MassStream(m1, t1, 1.5e5, list(y1 if s1y is None else s1y)),
                cb.MassStream(m2, t2, 1.5e5, list(y2)),
            ],
            q,
            frac,
        )

    m1, m2 = 0.02, 0.05
    r0 = eval_mix(m1, m2)

    # dTt_mix/dQ (review reproducer: was 2.04e8 against FD 1.02e-2)
    hq = 1.0
    dt_dq_fd = (eval_mix(m1, m2, q=500.0 + hq).Tt_mix - eval_mix(m1, m2, q=500.0 - hq).Tt_mix) / (
        2.0 * hq
    )
    assert abs(r0.dTt_mix_dQ - dt_dq_fd) / abs(dt_dq_fd) < KERNEL_TOL

    # dTt_mix/dm1 and dY_mix/dm1
    hm = 1e-7
    rp, rm = eval_mix(m1 + hm, m2), eval_mix(m1 - hm, m2)
    dt_dm1_fd = (rp.Tt_mix - rm.Tt_mix) / (2.0 * hm)
    assert abs(r0.dTt_mix_d_stream[0].d_mdot - dt_dm1_fd) / max(abs(dt_dm1_fd), 1.0) < KERNEL_TOL
    dy_dm1_fd = (np.asarray(rp.Y_mix) - np.asarray(rm.Y_mix)) / (2.0 * hm)
    dy_dm1_an = np.asarray([r0.dY_mix_d_stream[k][0].d_mdot for k in range(cb.num_species())])
    assert float(np.max(np.abs(dy_dm1_an - dy_dm1_fd))) < KERNEL_TOL

    # dTt_mix/dT1 (tiny value ~1e-11 because h_stream scales with s1, while cp_mix is O(1e3))
    ht = 1.0
    dt_dt1_fd = (
        eval_mix(m1, m2, t1=350.0 + ht).Tt_mix - eval_mix(m1, m2, t1=350.0 - ht).Tt_mix
    ) / (2.0 * ht)
    assert abs(r0.dTt_mix_d_stream[0].d_Tt - dt_dt1_fd) < 1e-10

    # dTt_mix/dY1[k] and dY_mix/dY1[k] (step scaled to tiny s1 so perturbed Y stays below 1e-10)
    hy = 1e-16
    for sp_name in ("N2", "H2", "O2"):
        k = cb.species_index_from_name(sp_name)
        y1p, y1m = list(y1), list(y1)
        y1p[k] += hy
        y1m[k] -= hy
        rp, rm = eval_mix(m1, m2, s1y=y1p), eval_mix(m1, m2, s1y=y1m)
        dt_dy_fd = (rp.Tt_mix - rm.Tt_mix) / (2.0 * hy)
        dt_dy_an = r0.dTt_mix_d_stream[0].d_Y[k]
        assert abs(dt_dy_an - dt_dy_fd) / max(abs(dt_dy_fd), 1.0) < 1e-5
        dy_dy_fd = (np.asarray(rp.Y_mix) - np.asarray(rm.Y_mix)) / (2.0 * hy)
        dy_dy_an = np.asarray([r0.dY_mix_d_stream[j][0].d_Y[k] for j in range(cb.num_species())])
        assert float(np.max(np.abs(dy_dy_an - dy_dy_fd))) < KERNEL_TOL


@pytest.mark.parametrize("equilibrium", [False, True], ids=["complete", "equilibrium"])
def test_combustion_from_streams_off_simplex(equilibrium: bool) -> None:
    """Combustion stream wrappers inherit exact off-simplex derivatives from the mixer."""
    y_air = list(cb.mole_to_mass(list(cb.species.dry_air())))
    y_ch4 = [0.0] * cb.num_species()
    y_ch4[cb.species_index_from_name("CH4")] = 0.5  # S = 0.5

    def eval_comb(m1: float, m2: float) -> cb._core.MixerResult:
        streams = [
            cb.MassStream(m1, 300.0, 2.0e5, list(y_ch4)),
            cb.MassStream(m2, 600.0, 2.0e5, list(y_air)),
        ]
        if equilibrium:
            return _solver_tools.adiabatic_T_equilibrium_and_jacobians_from_streams(
                streams, 2.0e5, 0.0, 0.0
            )
        return _solver_tools.adiabatic_T_complete_and_jacobian_T_from_streams(
            streams, 2.0e5, 0.0, 0.0
        )

    m1, m2, hm = 0.005, 0.1, 1e-7
    r0 = eval_comb(m1, m2)
    rp, rm = eval_comb(m1 + hm, m2), eval_comb(m1 - hm, m2)
    dt_fd = (rp.Tt_mix - rm.Tt_mix) / (2.0 * hm)
    assert abs(r0.dTt_mix_d_stream[0].d_mdot - dt_fd) / abs(dt_fd) < KERNEL_TOL
    dy_fd = (np.asarray(rp.Y_mix) - np.asarray(rm.Y_mix)) / (2.0 * hm)
    dy_an = np.asarray([r0.dY_mix_d_stream[k][0].d_mdot for k in range(len(y_air))])
    assert float(np.max(np.abs(dy_an - dy_fd))) < KERNEL_TOL


@pytest.mark.parametrize("regime", ["incompressible", "compressible"])
@pytest.mark.parametrize("scale_h2n2", [1.0, 0.5])
def test_issue_1356_merge_network_jacobian(regime: str, scale_h2n2: float) -> None:
    """Issue #1356 merge network: H2/N2 (sum Y = 0.5) + air -> plenum -> channel."""
    y_air = list(cb.mole_to_mass(list(cb.species.dry_air())))
    y_h2n2 = [0.0] * cb.num_species()
    y_h2n2[cb.species_index_from_name("H2")] = 0.1
    y_h2n2[cb.species_index_from_name("N2")] = 0.9

    net = FlowNetwork()
    net.add_node(PressureBoundary("b_h2n2", Pt=1.5e5, Tt=350.0, Y=[scale_h2n2 * v for v in y_h2n2]))
    net.add_node(PressureBoundary("b_air", Pt=1.5e5, Tt=300.0, Y=list(y_air)))
    net.add_node(PlenumNode("plenum"))
    net.add_node(PressureBoundary("sink", Pt=1.0e5, Tt=300.0, Y=list(y_air)))
    net.add_element(
        OrificeElement(
            "in1", "b_h2n2", "plenum", Cd=0.6, diameter=0.01, correlation="fixed", in_pipe=False
        )
    )
    net.add_element(
        OrificeElement(
            "in2", "b_air", "plenum", Cd=0.6, diameter=0.015, correlation="fixed", in_pipe=False
        )
    )
    net.add_element(
        ChannelElement(
            "ch",
            "plenum",
            "sink",
            length=1.0,
            diameter=0.015,
            roughness=1e-5,
            regime=regime,
        )
    )

    solver = NetworkSolver(net)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sol = solver.solve()
    x0 = np.array([sol[k] for k in solver.unknown_names], dtype=float)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, j_an = solver._residuals_and_jacobian(x0)
        j_fd = fd_jacobian(solver, x0)
    err = scaled_error(j_an, j_fd, x0)
    assert float(np.max(err)) < KERNEL_TOL, (
        f"regime={regime}, scale_h2n2={scale_h2n2}: max scaled error {float(np.max(err)):.3e}, "
        f"rows={err}"
    )
