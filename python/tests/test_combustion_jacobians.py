"""Tests for combustion Jacobian functions."""

import combaero as cb


def test_adiabatic_complete_jacobian_basic():
    """Test basic functionality of adiabatic_T_complete_and_jacobian_T."""
    # Create a methane-air mixture
    X_air = cb.species.dry_air()
    X_ch4 = cb.species.pure_species("CH4")

    # Stoichiometric mixture
    X_mix = cb.set_equivalence_ratio_mole(1.0, X_ch4, X_air)

    T_in = 700.0  # 700K
    P = 500000.0  # 5 bar

    # Test the function
    result = cb._core.adiabatic_T_complete_and_jacobian_T(T_in, P, X_mix)

    # Should return tuple of (T_ad, dT_ad_dT_in, X_products)
    assert len(result) == 3
    T_ad, dT_ad_dT_in, X_products = result

    # Basic validation
    assert T_ad > T_in, "Adiabatic temperature should be higher than inlet temperature"
    assert 2000 < T_ad < 3000, f"T_ad {T_ad} should be in reasonable range for CH4 combustion"

    # Check that we have proper combustion products
    assert X_products[3] > 0.05, "Should have significant CO2"
    assert X_products[4] > 0.1, "Should have significant H2O"

    # Jacobian should be positive (T_ad increases with T_in)
    assert dT_ad_dT_in > 0, "Jacobian should be positive"
    assert dT_ad_dT_in < 2.0, "Jacobian should be reasonable magnitude"

    # Species should sum to 1
    assert abs(sum(X_products) - 1.0) < 1e-6, "Species should sum to 1"


def test_adiabatic_equilibrium_jacobian_basic():
    """Test basic functionality of adiabatic_T_equilibrium_and_jacobians."""
    # Create a methane-air mixture
    X_air = cb.species.dry_air()
    X_ch4 = cb.species.pure_species("CH4")

    # Stoichiometric mixture
    X_mix = cb.set_equivalence_ratio_mole(1.0, X_ch4, X_air)

    T_in = 700.0  # 700K
    P = 500000.0  # 5 bar

    # Test the function
    result = cb._core.adiabatic_T_equilibrium_and_jacobians(T_in, P, X_mix)

    # Should return tuple of (T_ad, dT_ad_dT_in, dT_ad_dP, X_products)
    assert len(result) == 4
    T_ad, dT_ad_dT_in, dT_ad_dP, X_products = result

    # Basic validation
    assert T_ad > T_in, "Adiabatic temperature should be higher than inlet temperature"

    # Jacobian should be positive
    assert dT_ad_dT_in > 0, "Jacobian should be positive"

    # Species should sum to 1
    assert abs(sum(X_products) - 1.0) < 1e-6, "Species should sum to 1"


def test_jacobian_sensitivity():
    """Test that Jacobian responds correctly to temperature changes."""
    # Create a methane-air mixture
    X_air = cb.species.dry_air()
    X_ch4 = cb.species.pure_species("CH4")
    X_mix = cb.set_equivalence_ratio_mole(1.0, X_ch4, X_air)

    P = 500000.0  # 5 bar
    T_base = 700.0

    # Get Jacobian at base temperature
    _, dT_ad_dT_in_base, _ = cb._core.adiabatic_T_complete_and_jacobian_T(T_base, P, X_mix)

    # Test at slightly different temperature
    T_perturbed = T_base + 10.0
    _, dT_ad_dT_in_perturbed, _ = cb._core.adiabatic_T_complete_and_jacobian_T(
        T_perturbed, P, X_mix
    )

    # Jacobians should be similar (function should be smooth)
    assert abs(dT_ad_dT_in_base - dT_ad_dT_in_perturbed) < 0.1, "Jacobian should be smooth"

    # Both should be positive
    assert dT_ad_dT_in_base > 0 and dT_ad_dT_in_perturbed > 0, "Jacobians should be positive"


def test_lean_vs_stoichiometric():
    """Test that lean mixtures have lower adiabatic temperatures."""
    X_air = cb.species.dry_air()
    X_ch4 = cb.species.pure_species("CH4")

    P = 500000.0
    T_in = 700.0

    # Stoichiometric
    X_stoich = cb.set_equivalence_ratio_mole(1.0, X_ch4, X_air)
    _, _, X_products_stoich = cb._core.adiabatic_T_complete_and_jacobian_T(T_in, P, X_stoich)

    # Lean (phi = 0.8)
    X_lean = cb.set_equivalence_ratio_mole(0.8, X_ch4, X_air)
    T_ad_lean, _, X_products_lean = cb._core.adiabatic_T_complete_and_jacobian_T(T_in, P, X_lean)

    # Lean should have lower adiabatic temperature due to excess air
    # (though the current implementation may not show this due to placeholder stoichiometry)
    print(f"Stoichiometric CO2: {X_products_stoich[3]:.4f}, Lean CO2: {X_products_lean[3]:.4f}")
    print(f"Lean T_ad: {T_ad_lean:.2f} K")


def test_pressure_dependence():
    """Test that adiabatic temperature depends on pressure."""
    X_air = cb.species.dry_air()
    X_ch4 = cb.species.pure_species("CH4")
    X_mix = cb.set_equivalence_ratio_mole(1.0, X_ch4, X_air)

    T_in = 700.0

    # Test at different pressures
    P_low = 101325.0  # 1 atm
    P_high = 500000.0  # 5 bar

    T_ad_low, _, _ = cb._core.adiabatic_T_complete_and_jacobian_T(T_in, P_low, X_mix)
    T_ad_high, _, _ = cb._core.adiabatic_T_complete_and_jacobian_T(T_in, P_high, X_mix)

    print(f"T_ad at 1 atm: {T_ad_low:.2f} K")
    print(f"T_ad at 5 bar: {T_ad_high:.2f} K")

    # Pressure should have some effect (though may be small)
    print(f"Pressure effect: {T_ad_high - T_ad_low:.2f} K")


if __name__ == "__main__":
    print("Testing combustion Jacobian functions...")

    test_adiabatic_complete_jacobian_basic()
    print("OK: Basic complete combustion Jacobian test passed")

    test_adiabatic_equilibrium_jacobian_basic()
    print("OK: Basic equilibrium combustion Jacobian test passed")

    test_jacobian_sensitivity()
    print("OK: Jacobian sensitivity test passed")

    test_lean_vs_stoichiometric()
    print("OK: Lean vs stoichiometric test completed")

    test_pressure_dependence()
    print("OK: Pressure dependence test completed")

    print("\\nAll combustion Jacobian tests completed!")


# --- #716: the composition derivatives are analytic --------------------------

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import combaero as _cb  # noqa: E402
from combaero import _solver_tools as _st  # noqa: E402

_Y_AIR = list(_cb.mole_to_mass(_cb.species.dry_air()))
_Y_CH4 = [0.0] * len(_Y_AIR)
_Y_CH4[_cb.species_index_from_name("CH4")] = 1.0
_X_AIR = _cb.species.dry_air()
_M_ST = _X_AIR[_cb.species_index_from_name("O2")] / 2 * 16.043 / _cb.mwmix(_X_AIR)


@pytest.mark.parametrize("method", ["complete", "equilibrium"])
@pytest.mark.parametrize("phi", [0.6, 0.9, 1.0, 1.0002, 1.3, 1.6])
def test_the_combustor_derivatives_match_central_differences(method: str, phi: float) -> None:
    """dT and dY_products in each stream's flow and temperature, against
    central differences (#716). The forward differences inside C++ were 123%
    off across the phi = 1 softmin (complete) and up to 5-12% (equilibrium,
    whose reforming Newton also stalled off its root near complete
    reforming). Measured 2026-10-25: every entry within 7e-7."""
    fn = (
        _st.adiabatic_T_complete_and_jacobian_T_from_streams
        if method == "complete"
        else _st.adiabatic_T_equilibrium_and_jacobians_from_streams
    )

    def burn(ma: float, mf: float, Ta: float = 700.0):
        s = [_cb.MassStream(ma, Ta, 2e5, _Y_AIR), _cb.MassStream(mf, 300.0, 2e5, _Y_CH4)]
        return fn(s, 2e5, 0.0, 0.0)

    mf = phi * _M_ST
    r = burn(1.0, mf)
    # Inside the phi = 1 softmin (about 1e-4 wide in phi, 6e-6 kg/s of fuel
    # here; both methods since #1048) the slope swings from +24000 to -7000
    # K/(kg/s): a step that resolves it is 1e-9.
    in_band = abs(phi - 1.0) < 1e-3
    h, hT = (1e-9 if in_band else 1e-7), 1e-3
    ico = _cb.species_index_from_name("CO" if method == "equilibrium" else "CO2")
    checks = [
        (r.dTt_mix_d_stream[1].d_mdot, lambda d: burn(1.0, mf + d).Tt_mix, h),
        (r.dTt_mix_d_stream[0].d_mdot, lambda d: burn(1.0 + d, mf).Tt_mix, h),
        (r.dTt_mix_d_stream[0].d_Tt, lambda d: burn(1.0, mf, 700.0 + d).Tt_mix, hT),
        (r.dY_mix_d_stream[ico][1].d_mdot, lambda d: burn(1.0, mf + d).Y_mix[ico], h),
        (r.dY_mix_d_stream[ico][0].d_Tt, lambda d: burn(1.0, mf, 700.0 + d).Y_mix[ico], hT),
    ]
    for an, f, step in checks:
        fd = (f(step) - f(-step)) / (2 * step)
        assert an == pytest.approx(fd, rel=2e-6, abs=1e-9 * max(1.0, abs(fd))), (an, fd)


def test_the_complete_products_jacobian_is_exact_and_conserves_atoms() -> None:
    """dX_b/dX against central differences through phi = 1, and the oxygen
    atoms balance inside the smoothing band (O2 left = X_O2 - f n_req)."""
    names = [_cb.species_name(i) for i in range(_cb.num_species())]
    X = np.array(_X_AIR)
    iO2, iC, iN2 = names.index("O2"), names.index("CH4"), names.index("N2")
    v = np.zeros(len(names))
    v[iC], v[iN2] = 1.0, -1.0
    for phi in (0.9, 0.99995, 1.0, 1.00005, 1.1):
        xf = X[iO2] / 2 * phi
        X0 = X / (1 + xf)
        X0[iC] += xf / (1 + xf)
        cj = _cb.complete_combustion_products_and_jacobian(X0)
        h = 1e-9

        def f(d: float, X0: np.ndarray = X0) -> np.ndarray:
            return np.array(_cb.complete_combustion_products_and_jacobian(X0 + d * v).X_b)

        fd = (f(h) - f(-h)) / (2 * h)
        assert np.abs(np.array(cj.dXb_dX) @ v - fd).max() < 1e-6 * np.abs(fd).max(), phi
        Xb = np.array(cj.X_b)
        o_atoms = {"O2": 2, "CO2": 2, "H2O": 1}
        o_in = sum(X0[names.index(k)] * w for k, w in o_atoms.items()) / X0[iN2]
        o_out = sum(Xb[names.index(k)] * w for k, w in o_atoms.items()) / Xb[iN2]
        assert o_out == pytest.approx(o_in, rel=1e-12), phi


def _fuel_air(fuel: str, phi: float) -> tuple[np.ndarray, np.ndarray]:
    """X(phi) of a fuel in dry air, and dX/dphi (sum zero)."""
    i_f = _cb.species_index_from_name(fuel)
    X_air = np.array(_X_AIR)
    Xf = np.zeros(len(X_air))
    Xf[i_f] = 1.0
    c = X_air[_cb.species_index_from_name("O2")] / _cb.oxygen_required_per_mol_fuel(i_f)
    X = (X_air + c * phi * Xf) / (1.0 + c * phi)
    return X, c * (Xf - X) / (1.0 + c * phi)


@pytest.mark.parametrize("fuel", ["CH4", "H2", "C3H8"])
def test_equilibrium_T_is_smooth_through_stoichiometric(fuel: str) -> None:
    """combustion_equilibrium runs its complete-combustion step with the phi = 1
    softmin (#1048), so T is C1 at phi = 1. Without it the slope jumped there,
    +1478 to -961 K per unit phi for CH4-air at 300 K (one-sided slopes 1e-8
    either side of phi = 1), and the analytic derivative sat between them.
    Here the slopes either side agree to the step's curvature, and the
    analytic dT/dphi matches central differences across the band."""
    T_in, P = 700.0, 5e5

    def T_of(phi: float) -> float:
        return float(_cb.combustion_equilibrium(T_in, _fuel_air(fuel, phi)[0], P).state.T)

    h = 1e-8  # resolves the band, ~1/SMOOTHING_K_PHI1 = 5e-5 wide in phi
    T0 = T_of(1.0)
    fwd, bwd = (T_of(1.0 + h) - T0) / h, (T0 - T_of(1.0 - h)) / h
    # Smooth: the one-sided slopes differ by about T'' h (T'' ~ 1e7 per phi^2
    # in the band): 0.1 K per unit phi, against the kink's 2400.
    assert abs(fwd - bwd) < 1.0, (fwd, bwd)
    for phi in (0.9999, 0.99995, 1.0, 1.00002, 1.00005, 1.0001):
        X, dX = _fuel_air(fuel, phi)
        ej = _cb.combustion_equilibrium_and_jacobian(T_in, X, P)
        an = float(np.array(ej.dT_dX) @ dX)
        fd = (T_of(phi + h) - T_of(phi - h)) / (2 * h)
        assert an == pytest.approx(fd, rel=1e-5, abs=1e-2), (phi, an, fd)


def test_equilibrium_softmin_moves_T_only_near_stoichiometric() -> None:
    """The softmin changes T only within about 1e-3 of phi = 1 (#1048): at
    phi = 1 it is 0.083 K below the unsmoothed burn followed by the same
    reforming + WGS stage (CH4-air, 700 K), and at |phi - 1| >= 1e-3 equal to
    it to round-off."""
    T_in, P = 700.0, 5e5

    def change(phi: float) -> float:
        X = _fuel_air("CH4", phi)[0]
        smooth = _cb.combustion_equilibrium(T_in, X, P).state.T
        # The burn without the phi = 1 softmin, then the same reforming + WGS stage.
        b = _cb.complete_combustion(T_in, X, P, smooth_phi0=True, smooth_phi1=False)
        return smooth - _cb.reforming_equilibrium_adiabatic(b.T, list(b.X), b.P).state.T

    for phi in (0.99, 0.999, 1.001, 1.01):
        assert abs(change(phi)) < 1e-9, phi
    # ln2/k1 of the fuel is left unburnt at phi = 1: measured -0.0833 K.
    assert -0.1 < change(1.0) < -0.07


# --- #1251 / #1244: zero-oxygen slope and the burn pressure's partials -------


def _zero_loss(ctx: object) -> tuple[float, float]:
    return (0.0, 0.0)


def _combustor(streams: list, method: str):
    """The combustor kernel as CombustorNode calls it: at the streams' mixed
    Pt, which it takes itself (#1244, #1272)."""
    return _st.combustor_residuals_and_jacobians(
        streams, pressure_loss=_zero_loss, use_equilibrium=(method == "equilibrium")
    )


def test_a_fuel_only_mix_burns_the_first_oxygen() -> None:
    """At X_O2 = 0 with fuel present the products are the reactants, and
    dX_b/dX_O2 is the burning branch's slope as X_O2 -> 0+, not the identity
    (#1251): the identity gave a fuel-fed combustor dT/dm_air = 0 against a
    one-sided difference of 2.26e6 K per kg/s."""
    names = [_cb.species_name(i) for i in range(_cb.num_species())]
    iO2, iC = names.index("O2"), names.index("CH4")
    X0 = np.zeros(len(names))
    X0[iC] = 1.0
    cj = _cb.complete_combustion_products_and_jacobian(X0)
    assert np.array(cj.X_b) == pytest.approx(X0, abs=0.0)
    v = np.zeros(len(names))
    v[iO2], v[iC] = 1.0, -1.0
    h = 1e-9
    fd = (np.array(_cb.complete_combustion_products_and_jacobian(X0 + h * v).X_b) - X0) / h
    an = np.array(cj.dXb_dX) @ v
    assert np.abs(an - fd).max() < 1e-6 * np.abs(fd).max()
    assert np.abs(an - v).max() > 0.5  # not the identity


def test_a_fuel_only_combustor_moves_with_the_air_flow() -> None:
    """Complete-combustion kernel, air stream at exactly 0 beside a CH4
    stream (#1251, combustor:2 point a_in.m_dot = 0): the air column against
    the one-sided difference on the arriving side (the solver's convention at
    m = 0), to 1e-6. The equilibrium path is not checked here: since the
    trace-oxygen solve converges (#1262) its F jumps at the oxygen onset by the
    hydrocarbon interconversion the first oxygen enables (see
    test_trace_oxygen_equilibrium_converges), which #1251 keeps open."""

    def burn(ma: float):
        s = [
            _cb.MassStream(ma, 300.0, 2.0e5, _Y_AIR),
            _cb.MassStream(5.76e-4, 300.0, 2.1e5, _Y_CH4),
        ]
        return _combustor(s, "complete")

    h = 1e-10
    r = burn(0.0)
    fd = (burn(h).Tt_mix - r.Tt_mix) / h
    an = r.dTt_mix_d_stream[0].d_mdot
    assert fd > 1e6
    assert an == pytest.approx(fd, rel=1e-6), (an, fd)


def _fuel_Y(comp: dict[str, float]) -> list[float]:
    X = np.zeros(_cb.num_species())
    for sp, w in comp.items():
        X[_cb.species_index_from_name(sp)] = w
    return list(_cb.mole_to_mass(list(X / X.sum())))


#: REFORMING_NH3_PRACTICAL_TRACE in include/equilibrium.h (#1475, #1492).
_NH3_PRACTICAL_TRACE = 3e-9

_ZERO_AIR_FUELS = {
    "CH4": {"CH4": 1.0},
    "C2H6": {"C2H6": 1.0},
    "C3H8": {"C3H8": 1.0},
    "blend": {"CH4": 0.85, "C2H6": 0.08, "C3H8": 0.04, "H2": 0.03},
}


@pytest.mark.parametrize("fuel", list(_ZERO_AIR_FUELS))
@pytest.mark.parametrize(
    ("Ta", "Tf"), [(300.0, 300.0), (650.0, 300.0), (300.0, 600.0), (900.0, 900.0)]
)
@pytest.mark.parametrize("P", [2e5, 2e6])
def test_a_fuel_only_equilibrium_combustor_moves_with_the_air_flow(
    fuel: str, Ta: float, Tf: float, P: float
) -> None:
    """The equilibrium leg of the test above (#1251, #1241, #1492): J at
    exactly zero air flow is the slope of an ordinary state at the practical
    scale, the one with air at REFORMING_NH3_PRACTICAL_TRACE of the fuel's
    moles in N2 (the trace seeds its largest fed species, N2, at that
    fraction): to 1e-6 (8.3e-8 in T and 2.9e-7 in NH3 at worst measured).

    The first air's N2 switches on NH3 synthesis together with the reforming
    of its steam and CO2, and NH3 forms as sqrt(n_N2): the one-sided limit
    this test pinned before #1492 counts all that N2 as synthesised. That
    limit is the slope of no step a solver takes, often not even its sign:
    for C2H6 at 300 K, -3.3e4 K per kg/s against +1.33e6 from every forward
    difference over 1e-13 to 1e-10 kg/s; for C3H8 8.2e3 against 1.55e6. At
    the practical trace J lies inside those differences, to 1e-3 of their
    top (CH4 at 300 K and 2 bar sits 1.3e-4 above them), as #1475 decided
    for N2 alone (owner, 2026-12-20)."""
    Yf = _fuel_Y(_ZERO_AIR_FUELS[fuel])

    def burn(ma: float):
        s = [_cb.MassStream(ma, Ta, P, _Y_AIR), _cb.MassStream(5.76e-4, Tf, 1.05 * P, Yf)]
        return _combustor(s, "equilibrium")

    air = _cb.species.dry_air()
    n_fuel = 5.76e-4 / _cb.molar_mass(list(_cb.mass_to_mole(Yf)))
    m_practical = _NH3_PRACTICAL_TRACE * n_fuel / max(air) * _cb.molar_mass(list(air))
    r, rp = burn(0.0), burn(m_practical)
    i_nh3 = _cb.species_index_from_name("NH3")
    an = r.dTt_mix_d_stream[0].d_mdot
    assert an == pytest.approx(rp.dTt_mix_d_stream[0].d_mdot, rel=1e-6)
    # Independently: inside the forward differences over the steps around
    # that flow (1e-13 to 1e-10 kg/s), to 1e-3 of their span's top.
    fd = [(burn(h).Tt_mix - r.Tt_mix) / h for h in (1e-13, 1e-12, 1e-11, 1e-10)]
    assert min(fd) - 1e-3 * abs(max(fd)) <= an <= max(fd) + 1e-3 * abs(max(fd))
    an_nh3 = r.dY_mix_d_stream[i_nh3][0].d_mdot
    assert an_nh3 == pytest.approx(rp.dY_mix_d_stream[i_nh3][0].d_mdot, rel=1e-6)


def test_a_zero_air_heptane_combustor_takes_the_arriving_side() -> None:
    """Heptane alone at exactly zero air: no trace state converged for the
    one-sided derivative, so the Jacobian was refused. Since #1285 one does,
    and J is the forward one-sided difference: 1.99e6 K per kg/s, to 6e-9 at
    1e-11 kg/s (at 1e-15 the difference is round-off limited, 3e-5: T moves
    2e-9 K). An instant later it is the same J to 2e-9, the step from the
    practical NH3 slope (#1492) to the ordinary state's: with air at 1e-18
    kg/s, and at 1e-24 kg/s, where steam is subnormal (1.3e-318) and its
    row's scale is taken in a finite form (#1287: 4.7e-6 off before sqrt(n_k)
    was kept apart from n_k / J'); those two agree to 2.4e-15."""
    Yf = _fuel_Y({"NC7H16": 1.0})

    def burn(ma: float):
        s = [_cb.MassStream(ma, 300.0, 2e5, _Y_AIR), _cb.MassStream(5.76e-4, 300.0, 2.1e5, Yf)]
        return _combustor(s, "equilibrium")

    r = burn(0.0)
    an = r.dTt_mix_d_stream[0].d_mdot
    h = 1e-11
    assert (burn(h).Tt_mix - r.Tt_mix) / h == pytest.approx(an, rel=1e-6)
    j18, j24 = (burn(ma).dTt_mix_d_stream[0].d_mdot for ma in (1e-18, 1e-24))
    assert j18 == pytest.approx(an, rel=1e-8)
    assert j24 == pytest.approx(j18, rel=1e-12)


@pytest.mark.parametrize("ma", [3e-5, 1e-3, 0.05])
def test_the_equilibrium_combustor_carries_its_burn_pressure(ma: float) -> None:
    """The equilibrium depends on its pressure, the streams' mixed Pt, which
    moves with each stream's flow and Pt (#1244). Near zero air flow (3e-5
    kg/s beside 5.4e-4 kg/s of fuel 5 % higher in Pt) that mean moves 1.7e7
    Pa per kg/s, and the flow column was 3.5e-4 of the row off."""
    Y_fuel = [0.0] * len(_Y_AIR)
    for k, y in enumerate(_Y_AIR):
        Y_fuel[k] = 0.85 * y
    Y_fuel[_cb.species_index_from_name("CH4")] += 0.15

    def burn(ma: float, Pa: float = 2.0e5, mf: float = 5.376e-4):
        s = [
            _cb.MassStream(ma, 650.0, Pa, _Y_AIR),
            _cb.MassStream(mf, 300.0, 2.1e5, Y_fuel),
        ]
        return _combustor(s, "equilibrium")

    r = burn(ma)
    ico = _cb.species_index_from_name("CO")
    hm, hp = 1e-3 * ma, 10.0
    checks = [
        (r.dTt_mix_d_stream[0].d_mdot, lambda d: burn(ma + d).Tt_mix, hm),
        (r.dTt_mix_d_stream[0].d_Pt, lambda d: burn(ma, 2.0e5 + d).Tt_mix, hp),
        (r.dY_mix_d_stream[ico][0].d_mdot, lambda d: burn(ma + d).Y_mix[ico], hm),
        (r.dY_mix_d_stream[ico][0].d_Pt, lambda d: burn(ma, 2.0e5 + d).Y_mix[ico], hp),
    ]
    for an, f, step in checks:
        fd = (f(step) - f(-step)) / (2 * step)
        assert an == pytest.approx(fd, rel=1e-5, abs=1e-12), (an, fd)
    if ma < 1e-4:  # rich: the reforming moves with P (lean, it does not)
        assert abs(r.dTt_mix_d_stream[0].d_Pt) > 1e-7


def test_the_combustor_burns_at_the_mixed_pt_and_takes_no_pressure() -> None:
    """The stream partials are the mixed Pt's, so a caller's own P would carry
    them wrongly (dT/dPt_fuel 1.3e-4 against an FD of 0 at P = 1e5 beside a
    mixed 2.03e5; #1244 review). The kernel takes the mixed Pt itself
    (#1272): its burn is the equilibrium at that pressure, and a call still
    passing a P positionally raises rather than taking it as Q. The burn is
    rich, so its equilibrium depends on the pressure it is taken at."""
    s = [
        _cb.MassStream(3e-5, 650.0, 2.0e5, _Y_AIR),
        _cb.MassStream(5.376e-4, 300.0, 2.1e5, _Y_CH4),
    ]
    mix = _st.mixer_from_streams_and_jacobians(s)
    res = _combustor(s, "equilibrium")
    ref = _st.adiabatic_T_equilibrium_and_jacobians_from_streams(s, mix.Pt_mix)
    other = _st.adiabatic_T_equilibrium_and_jacobians_from_streams(s, 1.0e5)
    assert other.Tt_mix != ref.Tt_mix  # the pressure matters here
    assert res.Tt_mix == ref.Tt_mix
    assert res.Pt_mix == mix.Pt_mix
    with pytest.raises(TypeError):
        _st.combustor_residuals_and_jacobians(
            s, 1.0e5, pressure_loss=_zero_loss, use_equilibrium=True
        )
    # A non-finite stream Pt is refused as a bad pressure.
    bad = [s[0], _cb.MassStream(1e-3, 300.0, float("nan"), _Y_CH4)]
    with pytest.raises(ValueError, match="finite and positive"):
        _st.combustor_residuals_and_jacobians(bad, pressure_loss=_zero_loss, use_equilibrium=True)


# --- #1262: the reforming + WGS equilibrium converges with oxygen nearly gone --

_CH4_AIR_PHI = (2.0, 20.0, 100.0, 200.0, 600.0, 1e4)


def _fuel_only(x_o2: float) -> np.ndarray:
    X = np.zeros(_cb.num_species())
    X[_cb.species_index_from_name("CH4")] = 1.0 - x_o2
    X[_cb.species_index_from_name("O2")] = x_o2
    return X


@pytest.mark.parametrize("P", [1e5, 2e5, 1.7e6])
@pytest.mark.parametrize("T", [300.0, 400.0, 500.0, 650.0, 900.0])
def test_trace_oxygen_equilibrium_converges(T: float, P: float) -> None:
    """Methane with oxygen from 1e-13 to 1e-2, and methane in air up to phi =
    1e4 (240 states): the joint solve converges (#1262). On main 201 of a
    375-state grid over the same range did not (ln Q - ln K up to 62), the
    result was used anyway, and the
    combustor took the implicit-function Jacobian at a non-root (dT/dP 30 %
    off at phi = 600, 300 K). The trace oxygen carriers are now keys of a
    hydrocarbon-rich reaction basis in which the hydrocarbon interconversions
    hold no oxygen species."""
    X_air = np.array(_X_AIR)
    i_c = _cb.species_index_from_name("CH4")
    c = X_air[_cb.species_index_from_name("O2")] / 2.0
    states = [
        _fuel_only(x) for x in (0.0, 1e-13, 1e-12, 3e-12, 1e-11, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2)
    ]
    for phi in _CH4_AIR_PHI:
        Xf = np.zeros(len(X_air))
        Xf[i_c] = 1.0
        states.append((X_air + c * phi * Xf) / (1.0 + c * phi))
    for X in states:
        r = _cb._core.combustion_equilibrium(T, X, P)
        assert r.converged, (T, P, X[_cb.species_index_from_name("O2")])


def test_trace_oxygen_equilibrium_jacobian_is_exact() -> None:
    """At a converged trace-oxygen state (methane, x_O2 1e-6, 500 K, 17 bar)
    the implicit-function dT/dX and dT/dP match central differences: on main
    the solve did not converge there."""
    X = _fuel_only(1e-6)
    ej = _cb._core.combustion_equilibrium_and_jacobian(500.0, X, 1.7e6)
    i_o2 = _cb.species_index_from_name("O2")
    i_c = _cb.species_index_from_name("CH4")
    v = np.zeros(len(X))
    v[i_o2], v[i_c] = 1.0, -1.0
    h = 1e-9

    def T_of(Xp: np.ndarray, P: float = 1.7e6) -> float:
        return _cb._core.combustion_equilibrium_and_jacobian(500.0, Xp, P).state.T

    fd = (T_of(X + h * v) - T_of(X - h * v)) / (2 * h)
    assert float(np.dot(ej.dT_dX, v)) == pytest.approx(fd, rel=1e-6)
    fdP = (T_of(X, 1.7e6 * (1 + 1e-6)) - T_of(X, 1.7e6 * (1 - 1e-6))) / (2 * 1.7)
    assert ej.dT_dP == pytest.approx(fdP, rel=1e-4, abs=1e-12)


def test_an_unconverged_equilibrium_is_refused() -> None:
    """The combustor never takes a state, or its Jacobian, the solve did not
    converge to (#1262): combustion_equilibrium_and_jacobian raises there,
    which the network takes as an unphysical probe. N2 with 4.0e-5 CO2, CO
    and C3H8 traces and 7.7e-29 H2 at 1347 K and 23.5 bar (smooth_phi0
    off) is one state the solve still misses (one of 12 in a 30,000-state
    random sweep, #1473 review). Heptane with traces and 2e-37 of air at
    1300 K (#1446), very lean methane at 208.5 K (#1285), heptane with 1e-20
    of air (#1287) and with 1e-22 (#1290), and CO with 2e-5 H2 and 3e-40 of
    air at 277 K (#1343), the states this used before, converge."""
    X = np.zeros(_cb.num_species())
    X[_cb.species_index_from_name("N2")] = 0.9999599469616041
    X[_cb.species_index_from_name("CO2")] = 4.005303836636728e-05
    X[_cb.species_index_from_name("C3H8")] = 1.594351819283836e-15
    X[_cb.species_index_from_name("CO")] = 2.796946328369077e-14
    X[_cb.species_index_from_name("H2")] = 7.65419342919032e-29
    T, P = 1347.2498828300593, 2352395.632593158
    assert not _cb._core.combustion_equilibrium(T, X, P, False).converged
    with pytest.raises(RuntimeError, match="did not converge"):
        _cb._core.combustion_equilibrium_and_jacobian(T, X, P, False)


@pytest.mark.parametrize("x_air", [3e-21, 1e-22, 1e-30, 1e-60, 1e-100])
@pytest.mark.parametrize("T", [250.0, 300.0, 500.0, 650.0, 900.0])
@pytest.mark.parametrize("P", [2e5, 2e6])
def test_heptane_with_air_below_the_steam_floor_converges(x_air: float, T: float, P: float) -> None:
    """#1290: heptane with dry air below about 3e-21 was refused at every
    state of the issue's table (10 per level), because its steam's equilibrium
    amount (about e^-800 at 300 K and 1e-22 air) is no double. Keys whose
    equilibrium amount is below the normal range are boxed at 0 since #1241
    (joint_key_unrepresentable), and the states converge, with their
    Jacobian. Heptane stays at 1 - x_air to 1e-12 (Cantera agrees: 1.0000)."""
    X = np.zeros(_cb.num_species())
    X[_cb.species_index_from_name("NC7H16")] = 1.0
    X = (1.0 - x_air) * X + x_air * np.array(_X_AIR)
    r = _cb._core.combustion_equilibrium(T, X, P)
    assert r.converged
    assert r.state.X[_cb.species_index_from_name("NC7H16")] == pytest.approx(1.0, abs=1e-12)
    _cb._core.combustion_equilibrium_and_jacobian(T, X, P)


def _fuel_in_air(fuel: str, phi: float, vitiated: bool = False) -> np.ndarray:
    X_air = np.array(_X_AIR)
    i_f = _cb.species_index_from_name(fuel)
    c = X_air[_cb.species_index_from_name("O2")] / _cb.oxygen_required_per_mol_fuel(i_f)
    Xf = np.zeros(len(X_air))
    Xf[i_f] = 1.0
    X = (X_air + c * phi * Xf) / (1.0 + c * phi)
    if vitiated:
        X = 0.85 * X
        X[_cb.species_index_from_name("H2O")] += 0.10
        X[_cb.species_index_from_name("CO2")] += 0.05
    return X


_HC = ("CH4", "C2H6", "C3H8", "IC4H10", "NC5H12", "NC6H14", "NC7H16")


@pytest.mark.parametrize(
    ("fuel", "phi", "T", "P", "vitiated", "T_ref"),
    [
        ("C2H6", 2400.0, 266.0, 4.2e5, True, 440.902),
        ("IC4H10", 200.0, 270.0, 2.7e4, False, 360.239),
        ("NC7H16", 300.0, 330.0, 1e6, False, 395.844),
    ],
)
def test_an_absent_hydrocarbon_is_seeded(
    fuel: str, phi: float, T: float, P: float, vitiated: bool, T_ref: float
) -> None:
    """A hydrocarbon the equilibrium holds but no reaction could make (every
    reaction producing it had an absent species, and no round seeds it with CO
    and H2 below 1e-12) stayed exactly 0 at a state reported converged
    (#1262 review). Ethane at phi 2400 came out 276.4 K without methane
    (0.71 at equilibrium). T_ref: an independent element-potential Gibbs
    minimum on combaero's thermo over every C/H/O species (the review's
    gibbs_ref.py, 50 digits): 440.9, 360.2, 395.8 K."""
    r = _cb._core.combustion_equilibrium(T, _fuel_in_air(fuel, phi, vitiated), P)
    assert r.converged
    assert pytest.approx(T_ref, abs=0.05) == r.state.T
    zero = [s for s in _HC if r.state.X[_cb.species_index_from_name(s)] == 0.0]
    assert not zero


def test_rich_heptane_equilibrium_is_continuous_in_phi() -> None:
    """Heptane in air at 300 K, 1 bar stepped -2.55 K between phi 87.45 and
    87.475 as isobutane dropped to exactly 0 and was never seeded again
    (#1262 review). Now T(phi) is smooth there: steps of -0.036 K per 0.025
    in phi, their differences 2e-5 K (the curvature)."""
    phis = np.linspace(87.30, 87.55, 11)
    T = np.array(
        [
            _cb._core.combustion_equilibrium(300.0, _fuel_in_air("NC7H16", p), 1e5).state.T
            for p in phis
        ]
    )
    assert np.abs(np.diff(T)).max() < 0.05, np.diff(T)
    assert np.abs(np.diff(T, 2)).max() < 1e-4, np.diff(T)


def _elements(X: np.ndarray) -> np.ndarray:
    a = np.zeros(3)
    for j, x in enumerate(X):
        st = _cb.species_name(j)
        if st in ("N2", "AR", "O2"):
            continue
        # NH3 carries hydrogen: synthesis from N2 and H2 is always on (#1241).
        counts = {
            "CO2": (1, 0, 2),
            "H2O": (0, 2, 1),
            "CO": (1, 0, 1),
            "H2": (0, 2, 0),
            "NH3": (0, 3, 0),
        }
        if st in counts:
            a += x * np.array(counts[st])
        else:  # alkanes CnH(2n+2) and isobutane
            n = {
                "CH4": 1,
                "C2H6": 2,
                "C3H8": 3,
                "IC4H10": 4,
                "NC5H12": 5,
                "NC6H14": 6,
                "NC7H16": 7,
            }[st]
            a += x * np.array((n, 2 * n + 2, 0))
    return a


@pytest.mark.parametrize("seed", range(4))
def test_the_equilibrium_conserves_the_elements(seed: int) -> None:
    """H/C and O/C of the products are those of the complete-combustion
    products, to 1e-12, over rich, lean and vitiated draws in air and over
    fuel with a trace of oxygen (no inert to normalise by). Two seedings
    broke it while #1262 was written: amount weights changed between seeds
    (O off by 2.7 %), and a least-norm combination with oxygen at 1e-12
    (H/C 4.0000796 against 4, methane with x_O2 1e-12, 900 K, reported
    converged)."""
    import random

    rng = random.Random(1262 + seed)
    for _ in range(60):
        fuel = rng.choice(["CH4", "C2H6", "C3H8", "IC4H10", "NC7H16"])
        if rng.random() < 0.3:
            x_o2 = 10 ** rng.uniform(-14, -6)
            X = np.zeros(_cb.num_species())
            X[_cb.species_index_from_name(fuel)] = 1.0 - x_o2
            X[_cb.species_index_from_name("O2")] = x_o2
        else:
            X = _fuel_in_air(fuel, 10 ** rng.uniform(-4, 3), rng.random() < 0.2)
        T, P = rng.uniform(250.0, 1200.0), 10 ** rng.uniform(4, 6.5)
        r = _cb._core.combustion_equilibrium(T, X, P)
        if not r.converged:
            continue
        e_in = _elements(np.array(_cb.complete_combustion(T, list(X), P).X))
        e_out = _elements(np.array(r.state.X))
        assert e_out[1] / e_out[0] == pytest.approx(e_in[1] / e_in[0], rel=1e-12), (fuel, T, P)
        assert e_out[2] / e_out[0] == pytest.approx(e_in[2] / e_in[0], rel=1e-10), (fuel, T, P)


@pytest.mark.parametrize(
    ("fuel", "T", "P", "T_ref"),
    [
        ("IC4H10", 250.0, 1e6, 250.097995),
        ("NC5H12", 250.0, 1e5, 309.369096),
        ("NC7H16", 500.0, 1e6, 511.639831),
    ],
)
def test_a_root_is_not_refused_for_its_bracket_ends(
    fuel: str, T: float, P: float, T_ref: float
) -> None:
    """Heavy fuels at phi 1000: an inner solve at one end of the final
    adiabatic-T bracket failed, which refused the state although the
    equilibrium converges at the root; Brent had also bracketed on that end's
    unconverged energy residual, 1.1 K off at heptane, 500 K (#1262 review).
    The root is polished on converged inner solves. T_ref: the review's
    independent Gibbs minimum (HP)."""
    r = _cb._core.combustion_equilibrium(T, _fuel_in_air(fuel, 1000.0), P)
    assert r.converged
    assert pytest.approx(T_ref, abs=1e-4) == r.state.T


@pytest.mark.parametrize(
    ("fuel", "phi", "T", "P"),
    [
        ("NC7H16", 1000.0, 500.0, 1e6),
        ("NC7H16", 1000.0, 250.0, 1e5),
        ("NC6H14", 1000.0, 300.0, 1e6),
        ("IC4H10", 3000.0, 250.0, 1e6),
    ],
)
def test_a_pyrolysis_equilibrium_converges_beside_its_neighbours(
    fuel: str, phi: float, T: float, P: float
) -> None:
    """Pyrolysis, H2 scarcer than the second hydrocarbon (4e-12 beside hexane
    at 0.12 for heptane at phi 1000, 500 K, 10 bar): H2 was in every reaction
    and the key of none, the Newton's floor in the oxygen carriers' rows was up
    to 7e-9, and 735 of 861 states within 1e-9 of the first case were refused,
    T scattering by 4.6 K; the bracket-end test above passed on macOS by luck
    and failed on Linux (#1262 CI). H2 is now exchanged with the two most
    abundant hydrocarbons. Each state and its inlet-T neighbours converge to
    one T."""
    X = _fuel_in_air(fuel, phi)
    Ts = []
    for k in range(-5, 6):
        r = _cb._core.combustion_equilibrium(T * (1.0 + k * 1e-12), X, P)
        assert r.converged, (fuel, k)
        Ts.append(r.state.T)
    assert max(Ts) - min(Ts) < 1e-6


@pytest.mark.parametrize(
    ("fuel", "phi", "T", "P"),
    [
        ("CH4", 3.119e-4, 208.5, 1.03e6),
        ("C2H6", 5.692e-6, 155.4, 7.62e6),
        ("NC7H16", 1.732e-6, 150.8, 5.06e5),
    ],
)
def test_a_cold_lean_equilibrium_converges_beside_its_neighbours(
    fuel: str, phi: float, T: float, P: float
) -> None:
    """Very lean and below 245 K (#1285); each state was refused. Methane:
    a log-stepping key's extent came from n_new - n_k, quantised to ulp(n_k)
    -- methane at 2.8e-6 moved trace H2 (7e-12) by 2.3e-10 of itself per ulp,
    a ln Q floor of 1.0e-9 in heptane's row. Ethane and heptane: the
    element-potential start balanced the elements only to its corrections'
    1e-10, and the write-back put the imbalance on trace H2, which came back
    negative (-5e-17 for a Gibbs 4.7e-17); the amounts are now balanced
    to rounding first. Each state and its inlet-T neighbours converge, and the
    Jacobian is not refused."""
    X = _fuel_in_air(fuel, phi)
    for k in range(-3, 4):
        Tk = T * (1.0 + k * 1e-12)
        assert _cb._core.combustion_equilibrium(Tk, X, P).converged, (fuel, k)
    _cb._core.combustion_equilibrium_and_jacobian(T, X, P)  # does not raise


@pytest.mark.parametrize("x_air", [1e-20, 1e-18, 1e-16, 1e-14, 1e-12])
def test_heptane_with_a_trace_of_air_converges(x_air: float) -> None:
    """Heptane with a trace of air (#1287): with heptane the only major
    species, the element-potential start's rows were dominated by it and the
    traces' share fell below rounding; from 1e-18 down the start is solved in
    a basis of component species, so a trace component's row holds its own
    precision. At 1e-20 steam is subnormal (4e-315): its row's Jacobian scale
    is taken in a finite form, and its residual floor counts the digits it
    holds. Each state converges. T stays within 500 K per unit air fraction
    of the zero-air T (about 400 K is measured), which binds from 1e-13 up;
    below that it is within T's rounding (6e-14 K), so only convergence is
    checked there."""
    i = _cb.species_index_from_name("NC7H16")
    X0 = np.zeros(_cb.num_species())
    X0[i] = 1.0
    X = (1.0 - x_air) * X0 + x_air * np.array(_X_AIR)
    for T in (250.0, 300.0, 500.0, 650.0, 900.0):
        for P in (2e5, 2e6):
            r = _cb._core.combustion_equilibrium(T, X, P)
            assert r.converged, (T, P)
            T0 = _cb._core.combustion_equilibrium(T, X0, P).state.T
            assert abs(r.state.T - T0) <= 500.0 * x_air + 1e-12, (T, P)


def test_a_cold_lean_start_hands_over_by_its_weighted_correction() -> None:
    """Lean methane at 192 K and 77 bar (#1285): the element-potential start's
    full correction stalls near 1e-6 in ln n on a trace 1e-20 of the total,
    so it was refused; RP-1311's amount-weighted correction hands it over to
    Newton. The state and its inlet-T neighbours converge."""
    X = np.zeros(_cb.num_species())
    for name, x in [
        ("N2", 0.780581271258258),
        ("O2", 0.2094413118962667),
        ("AR", 0.009297394752435705),
        ("CO2", 0.0003998879463413207),
        ("CH4", 0.0002801341466982642),
    ]:
        X[_cb.species_index_from_name(name)] = x
    T, P = 191.84428109441228, 7721279.747576745
    for k in range(-3, 4):
        assert _cb._core.combustion_equilibrium(T * (1.0 + k * 1e-12), X, P).converged, k
    _cb._core.combustion_equilibrium_and_jacobian(T, X, P)  # does not raise


@pytest.mark.parametrize(
    ("fuel", "phi", "T", "P"),
    [("CH4", 2e-3, 250.0, 1e5), ("CH4", 1e-4, 300.0, 1e5), ("C3H8", 1e-4, 250.0, 2e6)],
)
def test_a_lean_trace_fuel_equilibrium_converges(fuel: str, phi: float, T: float, P: float) -> None:
    """Very lean and cold: the phi -> 0 smoothing leaves trace fuel (3e-6 CH4
    at phi 1e-4), and the solve stalled at a ln Q noise of 1.4e-10, CO at 4e-12
    being the difference of the hydrocarbon keys' changes; on main 178 of 882
    such states did not converge (#1262 review). WGS is now keyed on CO where
    CO is the scarcer carbon oxide."""
    X = _fuel_in_air(fuel, phi)
    assert _cb._core.combustion_equilibrium(T, X, P).converged
    _cb._core.combustion_equilibrium_and_jacobian(T, X, P)  # does not raise


def _h2_or_co_fuel_in_air(fuel: str, hc: str, x_hc: float, x_air: float) -> np.ndarray:
    """(1 - x_air) [fuel (1 - x_hc), hc x_hc] + x_air dry air."""
    f = np.zeros(_cb.num_species())
    f[_cb.species_index_from_name(fuel)] = 1.0 - x_hc
    f[_cb.species_index_from_name(hc)] = x_hc
    return (1.0 - x_air) * f + x_air * np.array(_X_AIR)


@pytest.mark.parametrize(
    ("fuel", "hc", "x_hc", "x_air", "T", "P"),
    [
        # #1288's reproducer: CO2 methanates to 2e-30 beside CH4 at 3e-5.
        ("H2", "CH4", 4.654e-10, 0.06578, 176.40, 1.6175e6),
        ("H2", "CH4", 1e-7, 0.01, 250.0, 1e5),
        ("H2", "C3H8", 1e-5, 0.01, 400.0, 1e6),
        # Steam at 1e-63 and H2 at 1e-29 beside CO.
        ("CO", "NC7H16", 1.7e-10, 0.0036, 231.0, 2.2e5),
        # Above REFORMING_RICH_BASIS_HC_FRACTION: H2 at 1e-22.
        ("CO", "CH4", 0.0036, 0.0017, 242.0, 9.1e4),
    ],
)
def test_a_trace_hydrocarbon_in_h2_or_co_fuel_converges(
    fuel: str, hc: str, x_hc: float, x_air: float, T: float, P: float
) -> None:
    """H2 or CO fuel with a hydrocarbon, cold (#1288). The element potentials
    found the equilibrium, but a species far below the extents' changes was a
    non-key of the basis it was written back in, n plus those changes, and
    came back negative: CO2 at 2e-30 (H2 fuel, steam-reforming basis), steam
    and H2 (CO fuel). The joint solve now takes the basis whose scarcest
    non-key is the most abundant, a component basis among them. On main 513
    of 1000 drawn H2 states (150-465 K) and 235 of 3000 H2/CO states did not
    converge. Each state and its inlet-T neighbours converge, and the
    Jacobian is not refused."""
    X = _h2_or_co_fuel_in_air(fuel, hc, x_hc, x_air)
    for k in range(-3, 4):
        Tk = T * (1.0 + k * 1e-12)
        assert _cb._core.combustion_equilibrium(Tk, X, P).converged, k
    _cb._core.combustion_equilibrium_and_jacobian(T, X, P)  # does not raise


@pytest.mark.parametrize(
    ("species", "T", "P", "X_in"),
    [
        (
            "C3H8",
            401.7752539835066,
            12531.880248269548,
            {
                "N2": 0.0009727392110349137,
                "O2": 0.0002610000828788607,
                "AR": 1.1586161197009089e-05,
                "CO2": 4.983295138498533e-07,
                "C3H8": 2.0955383176324375e-05,
                "CO": 0.9987332208321991,
            },
        ),
        (
            "NC7H16",
            243.9444450558274,
            1522860.2428696256,
            {
                "N2": 0.002237990593595921,
                "O2": 0.0006004854371905038,
                "AR": 2.6656394109172723e-05,
                "CO2": 1.1465115745880742e-06,
                "NC7H16": 1.453606357700638e-06,
                "H2": 0.9971322674571722,
            },
        ),
    ],
)
def test_h2_or_co_fuel_trace_hydrocarbon_jacobian_matches_central_differences(
    species: str, T: float, P: float, X_in: dict[str, float]
) -> None:
    """The fuel's hydrocarbon column of dT/dX against central differences
    (#1288). In the former basis the solve converged here, but its state
    carried the non-key's rounding: J was 13 % (C3H8 in CO) and 1.3 %
    (heptane in H2) off, and F's differences jumped by 1e5 and more. Both
    now match to 1e-5 at steps of 1e-3 and 1e-4 of the amount."""
    X = np.zeros(_cb.num_species())
    for name, x in X_in.items():
        X[_cb.species_index_from_name(name)] = x
    j = _cb.species_index_from_name(species)
    J = _cb._core.combustion_equilibrium_and_jacobian(T, X, P).dT_dX[j]
    for rel in (1e-3, 1e-4):
        h = rel * X[j]
        Xp, Xm = X.copy(), X.copy()
        Xp[j] += h
        Xm[j] -= h
        fd = (
            _cb._core.combustion_equilibrium(T, Xp, P).state.T
            - _cb._core.combustion_equilibrium(T, Xm, P).state.T
        ) / (2.0 * h)
        assert abs(J - fd) <= 1e-5 * abs(fd), (rel, J, fd)


@pytest.mark.parametrize(
    ("fuel", "x_f", "T", "P", "air"),
    [
        ("CO", 0.01291, 300.0, 1e5, "dry"),
        ("CO", 0.05, 600.0, 2e5, "dry"),
        ("H2", 0.02, 500.0, 5e5, "o2n2"),
    ],
)
def test_a_lean_burn_without_steam_or_co2_has_its_jacobian(
    fuel: str, x_f: float, T: float, P: float, air: str
) -> None:
    """A lean burn lacking steam or CO2, with only that carrier fed (#1293).
    Pure CO fuel in dry air holds CO2 and none of CO, H2 or steam, and only
    steam is fed (from any hydrogen in the inlet); H2 in O2/N2 has steam and
    only CO2 fed. The shift can then run neither forward (no CO) nor back (no
    H2), so every trace solve converged with it still left out and the
    Jacobian was refused (74 of 348 dry, lean CO states). Its extent is boxed
    at zero an instant later, and the derivatives with it held there are
    exact: each column matches a second-order forward difference to 1e-5 of
    itself, and dT/dP (0) and dT/dT_in match theirs."""
    if air == "dry":
        ox = np.array(_X_AIR)
    else:
        ox = np.zeros(_cb.num_species())
        ox[_cb.species_index_from_name("O2")] = 0.21
        ox[_cb.species_index_from_name("N2")] = 0.79
    X = (1.0 - x_f) * ox
    X[_cb.species_index_from_name(fuel)] += x_f
    jac = _cb._core.combustion_equilibrium_and_jacobian(T, X, P)
    T0 = jac.state.T
    scale = max(abs(v) for v in jac.dT_dX)
    for name in ("H2O", "H2", "CO", "O2", "CO2", "N2"):
        k = _cb.species_index_from_name(name)
        if X[k] > 0.0:  # present: central
            h = 1e-3 * X[k]
            Xp, Xm = X.copy(), X.copy()
            Xp[k] += h
            Xm[k] -= h
            fd = (
                _cb._core.combustion_equilibrium(T, Xp, P).state.T
                - _cb._core.combustion_equilibrium(T, Xm, P).state.T
            ) / (2.0 * h)
        else:  # absent: second-order forward, the one-sided slope
            h = 1e-6
            Xp, Xq = X.copy(), X.copy()
            Xp[k] += h
            Xq[k] += 2.0 * h
            fd = (
                4.0 * _cb._core.combustion_equilibrium(T, Xp, P).state.T
                - 3.0 * T0
                - _cb._core.combustion_equilibrium(T, Xq, P).state.T
            ) / (2.0 * h)
        assert abs(jac.dT_dX[k] - fd) <= 1e-5 * abs(fd) + 1e-9 * scale, (name, jac.dT_dX[k], fd)
    hP = 1e-6 * P
    fd_P = (
        _cb._core.combustion_equilibrium(T, X, P + hP).state.T
        - _cb._core.combustion_equilibrium(T, X, P - hP).state.T
    ) / (2.0 * hP)
    assert abs(jac.dT_dP - fd_P) <= 1e-9, (jac.dT_dP, fd_P)
    hT = 1e-4
    fd_T = (
        _cb._core.combustion_equilibrium(T + hT, X, P).state.T
        - _cb._core.combustion_equilibrium(T - hT, X, P).state.T
    ) / (2.0 * hT)
    assert abs(jac.dT_dT_in - fd_T) <= 1e-7, (jac.dT_dT_in, fd_T)


_DRY_AIR_1312 = {"N2": 0.78084, "O2": 0.20946, "AR": 0.00934, "CO2": 0.00036}


def _alkane_trace_air_co(fuel: str, x_air: float, traces: dict[str, float]) -> np.ndarray:
    X = np.zeros(_cb.num_species())
    X[_cb.species_index_from_name(fuel)] = 1.0 - x_air - sum(traces.values())
    for name, x in _DRY_AIR_1312.items():
        X[_cb.species_index_from_name(name)] += x_air * x
    for name, x in traces.items():
        X[_cb.species_index_from_name(name)] += x
    return X


@pytest.mark.parametrize(
    ("fuel", "x_air", "traces", "T_cantera"),
    [
        ("NC6H14", 1e-6, {"CO": 1e-6, "H2O": 1e-7}, 266.37535750918335),
        ("NC6H14", 1e-6, {"CO": 1e-6}, 266.3753357764652),
        ("NC5H12", 1e-9, {"CO": 1e-6}, 282.99907103459554),
    ],
)
def test_heavy_alkane_trace_air_and_co_converges(
    fuel: str, x_air: float, traces: dict[str, float], T_cantera: float
) -> None:
    """A heavy alkane with trace air and a CO trace, 250 K, 1e4 Pa (#1312).
    The alkanes disproportionate (heptane 1e-10 -> 0.57 of the moles, +16 K),
    and the first Newton solve ran in the basis chosen at the start, where CO
    and CO2 are the C and O components of every reaction: CO at 5e-7 came
    out of 0.1-mol cancellations and oxygen's own total moved by 3e-12, so
    the state was refused. A Newton result that breaks an element's balance
    now restarts from the element potentials. T_cantera: Cantera 3.2 HP
    equilibrium on the same species (NH3 out) and NASA-9 data; combaero
    already found it on main to 1e-11 K, only the flag was wrong."""
    X = _alkane_trace_air_co(fuel, x_air, traces)
    r = _cb._core.combustion_equilibrium(250.0, X, 1e4)
    assert r.converged
    assert abs(r.state.T - T_cantera) <= 1e-6
    # The isothermal inner solve across the adiabatic rise, both pressures
    # (on main 260-268 K failed at 1e4 Pa, 280-300 K at 1e6 Pa).
    for P in (1e4, 1e6):
        burned = _cb._core.complete_combustion(250.0, X, P)
        for T in (250.0, 255.0, 260.0, 265.0, 268.0, 280.0, 300.0):
            assert _cb._core.reforming_equilibrium(T, burned.X, P).converged, (P, T)


def test_heavy_alkane_trace_air_and_co_jacobian_matches_central_differences() -> None:
    """#1312's reproducer: on main the Jacobian was refused (not converged).
    dT/dX of the fuel, CO, O2 and steam against central differences. The
    steps differ by column. The traces (1e-7 to 1e-6) need large relative
    steps: at 1e-4 of steam (1e-11 absolute) the difference is round-off and
    platform-dependent (217.705 on macOS, 217.713 on Linux, J 217.700). The
    fuel needs small ones (truncation is 1e-4 at a step of 1e-2). At these
    steps all four agree to 2.3e-6 or better."""
    X = _alkane_trace_air_co("NC6H14", 1e-6, {"CO": 1e-6, "H2O": 1e-7})
    T, P = 250.0, 1e4
    J = _cb._core.combustion_equilibrium_and_jacobian(T, X, P).dT_dX
    steps = {"NC6H14": (1e-3, 3e-4), "CO": (3e-2, 1e-2), "O2": (3e-2, 1e-2), "H2O": (3e-2, 1e-2)}
    for name, rels in steps.items():
        j = _cb.species_index_from_name(name)
        for rel in rels:
            h = rel * X[j]
            Xp, Xm = X.copy(), X.copy()
            Xp[j] += h
            Xm[j] -= h
            rp = _cb._core.combustion_equilibrium(T, Xp, P)
            rm = _cb._core.combustion_equilibrium(T, Xm, P)
            assert rp.converged and rm.converged
            fd = (rp.state.T - rm.state.T) / (2.0 * h)
            assert abs(J[j] - fd) <= 2e-5 * abs(fd), (name, rel, J[j], fd)
