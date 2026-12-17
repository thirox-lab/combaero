"""Complete combustion's phi = 1 softmin burns nothing at zero O2 for every
k1 (#1454).

The softmin f0(r) = -ln(e^-k1 + e^(-k1 r)) / k1 is -c at r = 0,
c = ln(1 + e^-k1) / k1: a negative burn fraction. With k1 = 10, as soon as any
O2 was present, the burned state held CO2 at -4.5e-7 and 9.1e-7 of O2 made
from nothing. Normalised, f = (f0 + c) / (1 + c) is 0 at r = 0 for every k1,
with a slope in (0, 1), so 0 <= f < min(1, r) (to round-off); near r = 0 it is
evaluated without the cancelling sum. (Adding c e^(-k1 r) instead, the PR's
first version, still went negative below k1 0.27 and cancelled at small r.)
At the default k1 = 2e4, c underflows to 0 and nothing changes (measured:
2000 random states, X_b and dXb_dX bit-identical to main).
"""

from __future__ import annotations

import numpy as np
import pytest

import combaero as cb

_NAMES = list(cb.species.names)
_N = len(_NAMES)


def _mix(x_o2: float) -> np.ndarray:
    X = np.zeros(_N)
    X[_NAMES.index("N2")] = 0.9
    X[_NAMES.index("CH4")] = 0.1
    X[_NAMES.index("O2")] = x_o2
    return X / X.sum()


@pytest.mark.parametrize("k1", [1e-3, 0.1, 0.27, 1.0, 10.0, 50.0])
@pytest.mark.parametrize("x_o2", [1e-300, 1e-16, 1e-12, 1e-6, 1e-3])
def test_a_small_k1_makes_no_negative_products(k1: float, x_o2: float) -> None:
    """Every burned mole fraction is >= 0, and no more O2 leaves than came
    in (k1 10 at 1e-300 O2 gave CO2 -4.5e-7 and O2 +9.1e-7 before)."""
    X = _mix(x_o2)
    Xb = np.array(cb.complete_combustion_products_and_jacobian(X, True, True, 2e4, k1).X_b)
    assert Xb.min() >= 0.0
    assert Xb[_NAMES.index("O2")] <= X[_NAMES.index("O2")] * (1.0 + 1e-12)


@pytest.mark.parametrize("k1", [1e-3, 0.27, 10.0, 50.0, 200.0])
@pytest.mark.parametrize("x_o2", [1e-6, 1e-3, 0.05, 0.2])
def test_the_slope_with_a_small_k1_matches_a_difference(k1: float, x_o2: float) -> None:
    """dXb_dX along each present species against a central difference, to
    1e-5 of the largest component (3.4e-6 at worst measured)."""
    X = _mix(x_o2)
    J = np.array(cb.complete_combustion_products_and_jacobian(X, True, True, 2e4, k1).dXb_dX)
    h = 1e-7 * max(x_o2, 1e-3)
    for k in range(_N):
        if X[k] <= 0.0:
            continue
        d = -X.copy()
        d[k] += 1.0
        hi = np.array(
            cb.complete_combustion_products_and_jacobian(X + h * d, True, True, 2e4, k1).X_b
        )
        lo = np.array(
            cb.complete_combustion_products_and_jacobian(X - h * d, True, True, 2e4, k1).X_b
        )
        fd = (hi - lo) / (2.0 * h)
        assert np.max(np.abs(J @ d - fd)) <= 1e-5 * max(np.max(np.abs(fd)), 1e-12), _NAMES[k]


@pytest.mark.parametrize("k1", [1e-3, 0.1, 1.0, 10.0, 1e3, 1e5])
def test_the_burn_fraction_stays_within_zero_and_r(k1: float) -> None:
    """f between 0 and min(1, r) over r from 0 to 1e3 (smooth_phi0 off, so
    f is CO2 over the carbon), including r = 2.8e-17 at k1 = 1, where the
    first version's cancellation gave f = 5.6e-17."""
    for r in [0.0, 2.818382931264472e-17, *np.logspace(-20, 3, 47)]:
        X = np.zeros(_N)
        xf = 0.5 / (1.0 + 2.0 * r)
        X[_NAMES.index("CH4")] = xf
        X[_NAMES.index("O2")] = 2.0 * r * xf
        X[_NAMES.index("N2")] = 1.0 - xf - 2.0 * r * xf
        Xb = np.array(
            cb.complete_combustion_products_and_jacobian(X / X.sum(), False, True, 2e4, k1).X_b
        )
        co2, ch4 = Xb[_NAMES.index("CO2")], Xb[_NAMES.index("CH4")]
        f = co2 / (co2 + ch4)
        assert Xb.min() >= 0.0, (k1, r)
        assert f <= min(1.0, r) * (1.0 + 1e-12), (k1, r, f)


def test_a_small_k1_does_not_cool_a_burn() -> None:
    """Stoichiometric CH4 in air at 300 K with k1 0.1: the burn is smeared
    over phi but never takes heat out (the first version gave 39.35 K)."""
    Xf = np.zeros(_N)
    Xf[_NAMES.index("CH4")] = 1.0
    X = cb.set_equivalence_ratio_mole(1.0, Xf, cb.species.dry_air())
    assert cb.complete_combustion(300.0, X, 101325.0, True, True, 2e4, 0.1).T > 300.0
