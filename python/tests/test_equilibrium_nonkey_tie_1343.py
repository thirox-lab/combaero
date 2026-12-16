"""Near-pure CO with a hydrogen or methane trace and a vanishing trace of air
reaches its equilibrium (#1343).

The joint reforming solve picks, among bases of the same reactions, the one
whose non-key species are least scarce: a non-key far below the extents'
changes cancels. It compared the smallest non-key alone. With 1e-40 of air,
N2 is the scarcest species after NH3 and the only nitrogen carrier above it,
so it is a non-key of every basis and every basis tied on it. The start basis
was kept, with H2 (6e-23) or steam (1e-50) a non-key beside alkanes that had
to grow by e^20; Newton stalled, the element-potential start wrote the non-key
back negative, and the state was refused. Main refused 67 of the issue's 90
grid states; with the comparison carried on to the next smallest non-key, all
converge.

The reference amounts below are an independent solve: element potentials in
60-digit arithmetic over the same 14 species, with this library's per-species
h and s (it agrees with the solver to 6 digits at 900 K, where main converged
too).
"""

from __future__ import annotations

import math

import numpy as np
import pytest

import combaero as cb

_SP = cb.species
_N = len(_SP.names)
_AIR = np.array(_SP.dry_air())
_R = 8.31446261815324
_P0 = 101325.0
_ALKANES = {"C2H6": 2, "C3H8": 3, "IC4H10": 4, "NC5H12": 5, "NC6H14": 6, "NC7H16": 7}


def _state(parts: dict[str, float], x_air: float) -> np.ndarray:
    X = np.zeros(_N)
    for k, v in parts.items():
        X[_SP.species_index(k)] = v
    X /= X.sum()
    return (1.0 - x_air) * X + x_air * _AIR


def _affinities(T: float, P: float, X: np.ndarray) -> dict[str, float]:
    """ln Q - ln K of 9 independent reactions spanning the solve's species,
    from per-species g/RT (pure-species h and s at P0)."""

    def mu(k: str) -> float:
        Xp = np.zeros(_N)
        Xp[_SP.species_index(k)] = 1.0
        g = cb.h(T, Xp) / (_R * T) - cb.s(T, Xp, _P0, _P0) / _R
        return g + math.log(X[_SP.species_index(k)]) + math.log(P / _P0)

    out = {
        "CH4 + H2O = CO + 3 H2": mu("CO") + 3 * mu("H2") - mu("CH4") - mu("H2O"),
        "CO + H2O = CO2 + H2": mu("CO2") + mu("H2") - mu("CO") - mu("H2O"),
        "2 NH3 = N2 + 3 H2": mu("N2") + 3 * mu("H2") - 2 * mu("NH3"),
    }
    for k, n in _ALKANES.items():
        out[f"{k} + {n - 1} H2 = {n} CH4"] = n * mu("CH4") - mu(k) - (n - 1) * mu("H2")
    return out


#: (inputs, T_in, P, reference mole fractions at the burned state's T).
_H2_TRACE = (({"CO": 1.0, "H2": 2e-5}, 3e-40), 277.0, 6.7e5)
_CH4_TRACE = (({"CO": 1.0, "CH4": 1e-14}, 1e-40), 1200.0, 2.5e5)


@pytest.mark.parametrize(
    ("case", "ref"),
    [
        # Heptane forms from the seed (1e-10) to 2.5e-6, H2 falls to 1.4e-27.
        (_H2_TRACE, {"NC7H16": 2.45991e-6, "NC6H14": 4.47943e-8, "H2": 1.42623e-27,
                     "H2O": 6.79518e-38, "CO2": 1.74943e-5}),
        # Main stalled with steam at 1.4e-50 and CO2 at 3.9e-22.
        (_CH4_TRACE, {"H2O": 6.17912e-36, "CO2": 1.57615e-20, "CH4": 9.45211e-15,
                      "C2H6": 2.40924e-16, "H2": 2.85288e-16, "NH3": 2.01615e-47}),
    ],
    ids=["co-h2-277K", "co-ch4-1200K"],
)  # fmt: skip
def test_isothermal_solve_reaches_the_reference(case: tuple, ref: dict[str, float]) -> None:
    """The reforming solve on the burned state converges, every reaction's
    affinity is within 1e-8 (main stalled at 0.2 to 47), and the amounts the
    stall left far off match the independent reference to 1e-5."""
    (parts, x_air), T, P = case
    burned = cb.complete_combustion(T, _state(parts, x_air), P)
    r = cb.reforming_equilibrium(burned.T, np.array(burned.X), P)
    assert r.converged
    X = np.array(r.state.X)
    for name, a in _affinities(burned.T, P, X).items():
        assert abs(a) <= 1e-8, (name, a)
    for k, v in ref.items():
        assert X[_SP.species_index(k)] == pytest.approx(v, rel=1e-5), k


@pytest.mark.parametrize("case", [_H2_TRACE, _CH4_TRACE], ids=["co-h2-277K", "co-ch4-1200K"])
def test_combustion_equilibrium_and_its_jacobian_are_taken(case: tuple) -> None:
    """The issue's reproducers converge through the combustor's entry point,
    and the Jacobian call (which raises on an unconverged state) returns."""
    (parts, x_air), T, P = case
    X = _state(parts, x_air)
    assert cb.combustion_equilibrium(T, X, P).converged
    cb.combustion_equilibrium_and_jacobian(T, X, P)


def test_the_issues_grid_converges() -> None:
    """CO with 1e-16 to 1e-9 of CH4 and 1e-40 of air, T_in 900 to 1800 K,
    2.5 bar (the issue's 90 states; main refused 67). Each converges with
    every affinity within 1e-8."""
    for ch4 in np.logspace(-16, -9, 10):
        for T in np.linspace(900.0, 1800.0, 9):
            X = _state({"CO": 1.0, "CH4": ch4}, 1e-40)
            r = cb.combustion_equilibrium(T, X, 2.5e5)
            assert r.converged, (ch4, T)
            Xo = np.array(r.state.X)
            for name, a in _affinities(r.state.T, 2.5e5, Xo).items():
                assert abs(a) <= 1e-8, (ch4, T, name, a)
