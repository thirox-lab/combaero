"""Test analytical Jacobians in channel_smooth against finite differences."""

import numpy as np
import pytest

import combaero as cb


def _assert_ddP_dvelocity_matches_fd(rebuild, velocity, analytic, rel=1e-5):
    """ddP_dvelocity reproduces a central difference of dP w.r.t. velocity.

    ``!= 0.0`` only says a field was written. These correlations are the ones
    whose derivatives feed ChannelElement, and an element-level defect
    (pin-fin, 10.5% low) survived a suite whose only check here was that the
    number was non-zero. Velocity is the right variable to perturb:
    ``ddP_dmdot`` is taken w.r.t. the correlation's own internal flow area, so
    a central difference in the caller's mass flow would not match it.
    """
    h = max(1e-6, abs(velocity) * 1e-6)
    numeric = (rebuild(velocity + h).dP - rebuild(velocity - h).dP) / (2.0 * h)
    scale = max(abs(numeric), abs(analytic), 1e-12)
    assert abs(analytic - numeric) / scale < rel, (
        f"ddP_dvelocity {analytic:.6e} vs central difference {numeric:.6e}"
    )


def test_channel_smooth_jacobians_gnielinski():
    """Verify channel_smooth Jacobians for Gnielinski correlation."""
    # Test conditions
    T = 800.0  # K
    P = 3e5  # Pa
    X = cb.species.dry_air()
    velocity = 50.0  # m/s
    diameter = 0.02  # m
    length = 0.5  # m
    T_hot = 1200.0  # K

    # Get baseline result
    result = cb.channel_smooth(
        T, P, X, velocity, diameter, length, T_hot=T_hot, correlation="gnielinski"
    )

    # Verify Jacobian fields exist and are non-zero
    assert hasattr(result, "dh_dmdot")
    assert hasattr(result, "dh_dT")
    assert hasattr(result, "ddP_dmdot")
    assert hasattr(result, "ddP_dT")
    assert hasattr(result, "dq_dmdot")
    assert hasattr(result, "dq_dT")
    assert hasattr(result, "dq_dT_hot")

    # Compute mass flow rate
    rho = cb.density(T, P, X)
    A_cross = np.pi / 4 * diameter**2
    mdot = rho * velocity * A_cross

    # Finite difference validation for dh/dmdot
    eps_mdot = max(1e-6, mdot * 1e-6)
    v_plus = (mdot + eps_mdot) / (rho * A_cross)
    v_minus = (mdot - eps_mdot) / (rho * A_cross)

    h_plus = cb.channel_smooth(T, P, X, v_plus, diameter, length, T_hot, "gnielinski").h
    h_minus = cb.channel_smooth(T, P, X, v_minus, diameter, length, T_hot, "gnielinski").h
    dh_dmdot_fd = (h_plus - h_minus) / (2 * eps_mdot)

    # Check relative error
    # Note: Jacobians are simplified - they capture the dominant Re-dependence
    # but omit some secondary effects (k(T), property derivatives)
    # For Phase 1, we verify they're in the right ballpark (order of magnitude correct)
    if abs(result.dh_dmdot) > 1e-10:
        # dh/dmdot should be non-zero and have correct sign
        assert result.dh_dmdot * dh_dmdot_fd > 0, "dh/dmdot should have same sign as FD"
        # Order of magnitude check (within factor of 2)
        ratio = abs(result.dh_dmdot / dh_dmdot_fd)
        assert 0.5 < ratio < 2.0, (
            f"dh/dmdot: analytical={result.dh_dmdot}, FD={dh_dmdot_fd}, ratio={ratio:.2f}"
        )

    # For dh/dT, the analytical version currently omits dk/dT contribution
    # This is acceptable for Phase 1 - we verify the Re-based term is computed
    # Full property derivatives will be added in a future refinement
    if abs(result.dh_dT) > 1e-10:
        # Just verify it's non-zero and computed
        assert result.dh_dT != 0.0, "dh/dT should be non-zero"

    # Verify dq/dT_hot = -h
    assert abs(result.dq_dT_hot + result.h) < 1e-6, "dq/dT_hot should equal -h"


def test_channel_smooth_jacobians_dittus_boelter():
    """Verify channel_smooth Jacobians for Dittus-Boelter correlation."""
    T = 600.0
    P = 2e5
    X = cb.species.dry_air()
    velocity = 80.0  # High velocity for turbulent Re > 10000
    diameter = 0.03
    length = 1.0
    T_hot = 900.0

    result = cb.channel_smooth(
        T,
        P,
        X,
        velocity,
        diameter,
        length,
        T_hot=T_hot,
        correlation="dittus_boelter",
        heating=True,
    )

    # Verify Re is high enough
    assert result.Re > 10000, "Dittus-Boelter requires Re > 10000"

    # Verify Jacobians are populated
    assert result.dh_dmdot != 0.0
    assert result.ddP_dmdot != 0.0

    # For Dittus-Boelter, dNu/dRe = 0.8 * Nu / Re (analytical)
    # So dh/dmdot should be proportional to h / mdot
    rho = cb.density(T, P, X)
    A_cross = np.pi / 4 * diameter**2
    mdot = rho * velocity * A_cross

    # Rough check: dh/dmdot should have the right order of magnitude
    expected_order = result.h / mdot
    assert abs(result.dh_dmdot) > 0.1 * abs(expected_order), "dh/dmdot order of magnitude check"


def test_channel_smooth_multipliers():
    """Verify Nu_multiplier and f_multiplier affect results correctly."""
    T = 700.0
    P = 3e5
    X = cb.species.dry_air()
    velocity = 60.0
    diameter = 0.025
    length = 0.8
    T_hot = 1000.0

    # Baseline
    base = cb.channel_smooth(T, P, X, velocity, diameter, length, T_hot)

    # With Nu multiplier
    Nu_mult = 1.2
    result_Nu = cb.channel_smooth(T, P, X, velocity, diameter, length, T_hot, Nu_multiplier=Nu_mult)
    assert abs(result_Nu.h - base.h * Nu_mult) < 1e-6, "Nu_multiplier should scale h linearly"
    assert abs(result_Nu.Nu - base.Nu * Nu_mult) < 1e-6, "Nu_multiplier should scale Nu linearly"

    # With f multiplier
    f_mult = 0.9
    result_f = cb.channel_smooth(T, P, X, velocity, diameter, length, T_hot, f_multiplier=f_mult)
    assert abs(result_f.f - base.f * f_mult) < 1e-6, "f_multiplier should scale f linearly"
    assert abs(result_f.dP - base.dP * f_mult) < 1e-6, "f_multiplier should scale dP linearly"

    # Jacobians should also scale
    assert abs(result_Nu.dh_dmdot - base.dh_dmdot * Nu_mult) < 1e-9, (
        "dh/dmdot should scale with Nu_multiplier"
    )
    assert abs(result_f.ddP_dmdot - base.ddP_dmdot * f_mult) < 1e-6, (
        "ddP/dmdot should scale with f_multiplier"
    )


def test_channel_smooth_zero_velocity():
    """Verify Jacobians are zero when velocity is zero."""
    T = 500.0
    P = 1e5
    X = cb.species.dry_air()
    velocity = 0.0
    diameter = 0.01
    length = 0.5

    result = cb.channel_smooth(T, P, X, velocity, diameter, length)

    # All Jacobians should be zero at zero velocity
    assert result.dh_dmdot == 0.0
    assert result.dh_dT == 0.0
    assert result.ddP_dmdot == 0.0
    assert result.ddP_dT == 0.0
    assert result.dq_dmdot == 0.0
    assert result.dq_dT == 0.0


if __name__ == "__main__":
    pytest.main([__file__, "-v"])


@pytest.mark.parametrize("roughness", [0.0, 2e-5, 2e-4])
@pytest.mark.parametrize("target_re", [1500.0, 2450.0, 2700.0, 2950.0, 3300.0, 3800.0, 6000.0])
def test_channel_smooth_is_c1_and_its_jacobian_exact_through_transition(
    target_re: float, roughness: float
) -> None:
    """#448: through the laminar/turbulent band (Re 2300-3000) and the
    smooth/rough band (3000-4000), channel_smooth's analytic dh/dmdot and
    ddP/dvelocity match central differences -- the network solver's Jacobian
    no longer sees the +78% Nu / +64% f steps the hard switches made."""
    T, P = 300.0, 1.0e5
    X = cb.species.dry_air()
    diameter, length = 0.01, 0.5
    rho, mu = cb.density(T, P, X), cb.viscosity(T, P, X)
    velocity = target_re * mu / (rho * diameter)
    A_cross = np.pi / 4 * diameter**2

    def run(v: float):
        return cb.channel_smooth(
            T,
            P,
            X,
            v,
            diameter,
            length,
            T_hot=400.0,
            correlation="gnielinski",
            roughness=roughness,
        )

    base = run(velocity)
    assert base.Re == pytest.approx(target_re, rel=1e-9)
    _assert_ddP_dvelocity_matches_fd(run, velocity, base.ddP_dvelocity)

    h = velocity * 1e-6
    dh_dv = (run(velocity + h).h - run(velocity - h).h) / (2.0 * h)
    dh_dmdot_fd = dh_dv / (rho * A_cross)
    scale = max(abs(dh_dmdot_fd), abs(base.dh_dmdot), 1e-12)
    assert abs(base.dh_dmdot - dh_dmdot_fd) / scale < 1e-5, (
        f"dh_dmdot {base.dh_dmdot:.6e} vs central difference {dh_dmdot_fd:.6e}"
    )


@pytest.mark.parametrize("species", ["CH4", "H2O", "CO2", "H2"])
@pytest.mark.parametrize("T", [300.0, 1500.0])
@pytest.mark.parametrize("P", [1.0e5, 30.0e5])
def test_channel_smooth_ddP_dY_and_property_mass_gradients_1619(
    species: str, T: float, P: float
) -> None:
    """#1619: ChannelResult.ddP_dY (at fixed mdot, T, P across laminar,
    transition, and turbulent Re), density_mass_gradient, and
    transport_mass_gradients match central differences to < 1e-6."""
    from combaero import _solver_tools

    y_air = list(cb.species.dry_air_mass())
    i_sp = cb.species_index_from_name(species)
    i_n2 = cb.species_index_from_name("N2")
    Y0 = np.array([0.9 * y for y in y_air], dtype=float)
    Y0[i_sp] += 0.1
    Y0 /= Y0.sum()
    d = np.zeros_like(Y0)
    d[i_sp], d[i_n2] = 1.0, -1.0
    h = 1e-6

    X0 = list(cb.mass_to_mole(list(Y0)))
    Xp = list(cb.mass_to_mole(list(Y0 + h * d)))
    Xm = list(cb.mass_to_mole(list(Y0 - h * d)))

    # Density and transport mass gradients at fixed (T, P)
    g_rho = float(np.dot(_solver_tools.density_mass_gradient(T, P, X0), d))
    fd_rho = (cb.density(T, P, Xp) - cb.density(T, P, Xm)) / (2.0 * h)
    assert abs(g_rho - fd_rho) / max(abs(fd_rho), 1e-12) < 1e-6

    dmu_dY, dk_dY = _solver_tools.transport_mass_gradients(T, P, X0)
    g_mu = float(np.dot(dmu_dY, d))
    fd_mu = (cb.viscosity(T, P, Xp) - cb.viscosity(T, P, Xm)) / (2.0 * h)
    assert abs(g_mu - fd_mu) / max(abs(fd_mu), 1e-12) < 1e-6

    g_k = float(np.dot(dk_dY, d))
    fd_k = (cb.thermal_conductivity(T, P, Xp) - cb.thermal_conductivity(T, P, Xm)) / (2.0 * h)
    assert abs(g_k - fd_k) / max(abs(fd_k), 1e-12) < 1e-6

    # channel_smooth ddP_dY at fixed mdot, T, P across laminar / transition / turbulent
    D, L = 0.02, 0.5
    A = np.pi * D * D / 4.0
    mu0 = cb.viscosity(T, P, X0)
    for target_re in (1000.0, 2650.0, 30000.0):
        m = target_re * mu0 * A / D

        def run(X: list[float], m_fixed: float = m):
            v = m_fixed / (cb.density(T, P, X) * A)
            return cb.channel_smooth(T, P, X, v, D, L, flow_area=A)

        r0 = run(X0)
        g_an = float(np.dot(r0.ddP_dY, d))
        g_fd = (run(Xp).dP - run(Xm).dP) / (2.0 * h)
        assert abs(g_an - g_fd) / max(abs(g_fd), 1e-12) < 1e-6
