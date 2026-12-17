"""Directional equilibrium Jacobian at phi = 0 without smoothing (#1351).

At phi = 0 with ``smooth_phi0=False``, ``complete_combustion_core`` returns the
input mixture unchanged for ``n_req <= 1e-12`` (``dXb/dX = I``). Along a pure
hydrocarbon direction ``dX_dir = e_HC - dry_air``, the burned state holds the
unburned hydrocarbon without steam (H2O = CO = H2 = NH3 = 0). Inside the
``n_req <= 1e-12`` plateau, ``solve_reforming_wgs_joint`` converges with
``act = {}`` and leaves the hydrocarbon untouched; the exact one-sided limit of
``combustion_equilibrium(..., smooth_phi0=False)`` as ``t -> 0+`` is therefore
``dT/dt = 0`` and ``dX_out/dt = dX_dir``.

Acceptance is narrowed to that provably burn-free unsmooth plateau
(``smooth_phi0=False``, ``X_O2 > 0``, stage 1 ``burn_fraction == 0`` on a trace
step along ``dX_dir``, and every trace solve in the ladder frozen). States where
complete combustion makes oxidation products only at second order along
``dX_dir``, oxygen-free bases on the #1457 combined-reaction jump, and the
cliff edge ``n_req == 1e-12`` stay refused with cause-specific messages.
"""

from __future__ import annotations

import numpy as np
import pytest

import combaero as cb

_core = cb._core
_NAMES = [cb.species_name(i) for i in range(cb.num_species())]


def _vec(d: dict[str, float]) -> np.ndarray:
    x = np.zeros(len(_NAMES))
    for k, v in d.items():
        x[_NAMES.index(k)] += v
    return x / x.sum()


def _c3h8_air_stoich() -> np.ndarray:
    air = np.asarray(cb.species.dry_air(), dtype=float)
    x_o2 = air[_NAMES.index("O2")]
    f_stoich = x_o2 / (5.0 + x_o2)
    mix = (1.0 - f_stoich) * air
    mix[_NAMES.index("C3H8")] += f_stoich
    return mix


# (hydrocarbon, step t inside the n_req <= 1e-12 unsmooth plateau)
_HC_STEPS = [
    ("CH4", 4.0e-13),
    ("C2H6", 2.0e-13),
    ("C3H8", 1.5e-13),
    ("NC7H16", 8.0e-14),
]


@pytest.mark.parametrize(("hc", "step"), _HC_STEPS, ids=[h for h, _ in _HC_STEPS])
@pytest.mark.parametrize("T", [300.0, 800.0, 1500.0])
def test_issue_1351_unsmooth_dry_air_hc_direction(hc: str, step: float, T: float) -> None:
    """Issue #1351 reproducer: dry_air + e_HC - dry_air with smooth_phi0=False."""
    air = np.asarray(cb.species.dry_air(), dtype=float)
    idx = _NAMES.index(hc)
    d = -air.copy()
    d[idx] += 1.0

    jd = _core.combustion_equilibrium_and_jacobian(T, list(air), 1e5, False, 50.0, list(d))
    j0 = _core.combustion_equilibrium_and_jacobian(T, list(air), 1e5, False, 50.0)
    assert pytest.approx(T, abs=1e-12) == jd.state.T

    an_dT = float(np.dot(jd.dT_dX, d))
    an_dX = np.asarray(jd.dXout_dX) @ d

    # One-sided difference inside the n_req <= 1e-12 plateau where
    # complete_combustion_core(smooth_phi0=False) returns the unburned mix.
    r0 = _core.combustion_equilibrium(T, list(air), 1e5, False, 50.0)
    xt = air + step * d
    rt = _core.combustion_equilibrium(T, list(xt), 1e5, False, 50.0)
    assert rt.converged
    fd_dT = (rt.state.T - r0.state.T) / step
    fd_dX_hc = (rt.state.X[idx] - r0.state.X[idx]) / step

    assert abs(an_dT - fd_dT) < 1e-10
    assert abs(an_dX[idx] - fd_dX_hc) < 1e-12
    # Exact analytic slope equals dX_dir (and agrees with the dX_dir=None matrix).
    assert np.max(np.abs(an_dX - d)) < 1e-12
    assert abs(an_dT - float(np.dot(j0.dT_dX, d))) < 1e-12


@pytest.mark.parametrize(("hc", "step"), _HC_STEPS, ids=[h for h, _ in _HC_STEPS])
def test_unsmooth_o2_n2_hc_direction(hc: str, step: float) -> None:
    """Carbon- and steam-free O2/N2 with smooth_phi0=False and a HC direction."""
    base = _vec({"N2": 0.79, "O2": 0.21})
    idx = _NAMES.index(hc)
    d = -base.copy()
    d[idx] += 1.0

    jd = _core.combustion_equilibrium_and_jacobian(800.0, list(base), 1e5, False, 50.0, list(d))
    an_dT = float(np.dot(jd.dT_dX, d))
    an_dX = np.asarray(jd.dXout_dX) @ d

    r0 = _core.combustion_equilibrium(800.0, list(base), 1e5, False, 50.0)
    rt = _core.combustion_equilibrium(800.0, list(base + step * d), 1e5, False, 50.0)
    assert rt.converged
    assert abs(an_dT - (rt.state.T - r0.state.T) / step) < 1e-10
    assert np.max(np.abs(an_dX - d)) < 1e-12


@pytest.mark.parametrize(
    ("hc", "step"),
    [("CH4", 4.0e-13), ("C3H8", 1.5e-13), ("NC7H16", 8.0e-14)],
    ids=["CH4", "C3H8", "NC7H16"],
)
def test_unsmooth_humid_air_hc_still_reforms(hc: str, step: float) -> None:
    """Control: with steam present (1% H2O), smooth_phi0=False still activates reforming."""
    air = np.asarray(cb.species.dry_air(), dtype=float)
    humid = 0.99 * air
    humid[_NAMES.index("H2O")] += 0.01
    idx = _NAMES.index(hc)
    i_h2 = _NAMES.index("H2")
    d = -humid.copy()
    d[idx] += 1.0

    jd = _core.combustion_equilibrium_and_jacobian(800.0, list(humid), 1e5, False, 50.0, list(d))
    an_dT = float(np.dot(jd.dT_dX, d))
    an_dX = np.asarray(jd.dXout_dX) @ d
    assert an_dT < -1000.0  # endothermic steam reforming, not frozen

    # Each step stays inside the n_req <= 1e-12 plateau while moving T by ~2e-9 K
    # (~1.8e4 ulps of 800 K), giving rel_T <= 7e-5 (14x margin below 1e-3) and
    # rel_H2 ~ 5e-9 (200x margin below 1e-6).
    r0 = _core.combustion_equilibrium(800.0, list(humid), 1e5, False, 50.0)
    rt = _core.combustion_equilibrium(800.0, list(humid + step * d), 1e5, False, 50.0)
    fd_dT = (rt.state.T - r0.state.T) / step
    fd_dX_h2 = (rt.state.X[i_h2] - r0.state.X[i_h2]) / step
    assert abs(an_dT - fd_dT) / abs(fd_dT) < 1e-3
    assert abs(an_dX[i_h2] - fd_dX_h2) / abs(fd_dX_h2) < 1e-6


def test_second_order_burn_directions_stay_refused() -> None:
    """PR #1455 review Bug 1: oxygen-free bases fed O2 + HC must stay refused."""
    premix = _c3h8_air_stoich()
    co = _vec({"CO": 1.0})
    n2 = _vec({"N2": 1.0})
    o2_nc7 = _vec({"O2": 0.5, "NC7H16": 0.5})

    cases = [
        (1200.0, co, premix - co, True, 20000.0),
        (900.0, n2, premix - n2, True, 50.0),
        (2357.0, co, o2_nc7 - co, False, 50.0),
    ]
    for T, base, d, smooth_phi0, k0 in cases:
        with pytest.raises(RuntimeError, match="second order"):
            _core.combustion_equilibrium_and_jacobian(T, list(base), 1e5, smooth_phi0, k0, list(d))


@pytest.mark.parametrize(
    ("base_dict", "smooth_phi0"),
    [
        ({"CO2": 1.0}, True),
        ({"CO2": 1.0}, False),
        ({"CO": 1.0}, True),
    ],
    ids=["pure_co2_smooth", "pure_co2_unsmooth", "pure_co_smooth"],
)
def test_oxygen_free_combined_reaction_jump_states_stay_refused(
    base_dict: dict[str, float], smooth_phi0: bool
) -> None:
    """#1457 states where HC only reacts via combined reactions above 1e-4 stay refused."""
    base = _vec(base_dict)
    d = -base.copy()
    d[_NAMES.index("CH4")] += 1.0
    with pytest.raises(RuntimeError, match="without activating"):
        _core.combustion_equilibrium_and_jacobian(
            800.0, list(base), 1e5, smooth_phi0, 50.0, list(d)
        )


def test_unsmooth_plateau_cliff_edge_is_refused() -> None:
    """At n_req == 1e-12 with rising fuel demand, stage 1 activates on any t > 0."""
    air = np.asarray(cb.species.dry_air(), dtype=float)
    base = (1.0 - 5.0e-13) * air
    base[_NAMES.index("CH4")] = 5.0e-13
    assert _core.oxygen_required_per_mol_mixture(list(base)) == 1.0e-12
    d = -base.copy()
    d[_NAMES.index("C3H8")] += 1.0
    with pytest.raises(RuntimeError, match="past the unsmooth phi = 0 plateau"):
        _core.combustion_equilibrium_and_jacobian(800.0, list(base), 1e5, False, 50.0, list(d))
