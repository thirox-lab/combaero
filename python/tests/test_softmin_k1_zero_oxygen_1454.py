"""Complete combustion's phi = 1 softmin burns nothing at zero O2 for every
k1 (#1454).

The softmin f(r) = -ln(e^-k1 + e^(-k1 r)) / k1 is -ln(1 + e^-k1) / k1 at
r = 0, a negative burn fraction. With k1 = 10, as soon as any O2 was present,
the burned state held CO2 at -4.5e-7 and 9.1e-7 of O2 made from nothing.
f + c e^(-k1 r), with c that value, is 0 at r = 0 and stays between 0 and
min(1, r). At the default k1 = 2e4, c underflows to 0 and nothing changes
(measured: 2000 random states, X_b and dXb_dX bit-identical to main).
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


@pytest.mark.parametrize("k1", [10.0, 50.0])
@pytest.mark.parametrize("x_o2", [1e-300, 1e-12, 1e-6])
def test_a_small_k1_makes_no_negative_products(k1: float, x_o2: float) -> None:
    """Every burned mole fraction is >= 0, and no more O2 leaves than came
    in (k1 10 at 1e-300 O2 gave CO2 -4.5e-7 and O2 +9.1e-7 before)."""
    X = _mix(x_o2)
    Xb = np.array(cb.complete_combustion_products_and_jacobian(X, True, True, 2e4, k1).X_b)
    assert Xb.min() >= 0.0
    assert Xb[_NAMES.index("O2")] <= X[_NAMES.index("O2")] * (1.0 + 1e-12)


@pytest.mark.parametrize("k1", [10.0, 50.0, 200.0])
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
