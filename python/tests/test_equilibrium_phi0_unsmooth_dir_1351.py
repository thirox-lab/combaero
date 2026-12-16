"""Directional equilibrium Jacobian at phi = 0 without smoothing (#1351).

At phi = 0 with ``smooth_phi0=False``, ``complete_combustion_core`` returns the
input mixture unchanged for ``n_req <= 1e-12`` (``dXb/dX = I``). Along a pure
hydrocarbon direction ``dX_dir = e_HC - dry_air``, the burned state holds the
unburned hydrocarbon without steam (H2O = CO = H2 = NH3 = 0). Inside the
``n_req <= 1e-12`` plateau (``t <= 1e-12 / nu_HC``, well below
``REFORMING_RICH_BASIS_HC_FRACTION = 1e-4``), ``solve_reforming_wgs_joint``
converges with ``act = {}`` and leaves the hydrocarbon untouched; the exact
one-sided limit of ``combustion_equilibrium(..., smooth_phi0=False)`` as
``t -> 0+`` is therefore ``dT/dt = 0`` and ``dX_out/dt = dX_dir``.

Previously the trace ladder in ``combustion_equilibrium_and_jacobian`` saw
every trace solve in ``[1e-20, 1e-12]`` converge with ``act2 == act`` (no new
reaction active) and refused whenever ``has_hc`` was true. It now accepts the
no-trace derivatives whenever every trace solve across the ladder converges
with the same active set and leaves every fed absent species untouched without
producing any other absent species.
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


# (hydrocarbon, O2 stoichiometric coefficient nu_HC, step t inside n_req <= 1e-12)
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


@pytest.mark.parametrize("hc", ["CH4", "C3H8", "NC7H16"])
def test_unsmooth_humid_air_hc_still_reforms(hc: str) -> None:
    """Control: with steam present (1% H2O), smooth_phi0=False still activates reforming."""
    air = np.asarray(cb.species.dry_air(), dtype=float)
    humid = 0.99 * air
    humid[_NAMES.index("H2O")] += 0.01
    idx = _NAMES.index(hc)
    d = -humid.copy()
    d[idx] += 1.0

    jd = _core.combustion_equilibrium_and_jacobian(800.0, list(humid), 1e5, False, 50.0, list(d))
    an_dT = float(np.dot(jd.dT_dX, d))
    assert an_dT < -1000.0  # endothermic steam reforming, not frozen

    step = 1.0e-14
    r0 = _core.combustion_equilibrium(800.0, list(humid), 1e5, False, 50.0)
    rt = _core.combustion_equilibrium(800.0, list(humid + step * d), 1e5, False, 50.0)
    fd_dT = (rt.state.T - r0.state.T) / step
    assert abs(an_dT - fd_dT) / abs(fd_dT) < 1e-3


@pytest.mark.parametrize(
    ("name", "base_dict"),
    [
        ("n2_h2_nh3", {"N2": 0.5, "H2": 0.4, "NH3": 0.1}),
        ("pure_co", {"CO": 1.0}),
        ("pure_h2", {"H2": 1.0}),
        ("pure_co2", {"CO2": 1.0}),
    ],
    ids=["n2_h2_nh3", "pure_co", "pure_h2", "pure_co2"],
)
def test_frozen_hc_direction_with_default_smoothing(name: str, base_dict: dict[str, float]) -> None:
    """Oxygen- or steam-free mixtures with smooth_phi0=True and a CH4 direction match FD."""
    _ = name
    base = _vec(base_dict)
    d = -base.copy()
    d[_NAMES.index("CH4")] += 1.0

    jd = _core.combustion_equilibrium_and_jacobian(800.0, list(base), 1e5, True, 50.0, list(d))
    an_dT = float(np.dot(jd.dT_dX, d))
    an_dX = np.asarray(jd.dXout_dX) @ d

    step = 1.0e-8
    r0 = _core.combustion_equilibrium(800.0, list(base), 1e5, True, 50.0)
    rt = _core.combustion_equilibrium(800.0, list(base + step * d), 1e5, True, 50.0)
    assert rt.converged
    fd_dT = (rt.state.T - r0.state.T) / step
    fd_dX = (np.asarray(rt.state.X) - np.asarray(r0.state.X)) / step

    assert abs(an_dT - fd_dT) < 1e-5 * max(abs(fd_dT), 1.0)
    assert np.max(np.abs(an_dX - fd_dX)) < 1e-6
