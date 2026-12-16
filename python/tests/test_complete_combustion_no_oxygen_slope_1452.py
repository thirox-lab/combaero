"""Complete combustion's one-sided slope at zero O2 keeps the arriving O2 when
the fuel is a trace below n_req's floor (#1452).

With no O2 the value is the unburnt mix and the Jacobian is the slope of the
burning branch as O2 arrives (#1251). The O2 left, X_O2 - f n_req, is 0 there,
and its slope along X_O2 is 1 - n_req/n_den: about 1 where the fuel's oxygen
need n_req is below n_den's 1e-15 floor (the trace burns next to nothing of
the arriving O2), about 0 where the fuel consumes it. The slope was taken as 0
whenever the O2 left was not positive, so along air the arriving O2 went into
CO2 with no carbon behind it.
"""

from __future__ import annotations

import numpy as np
import pytest

import combaero as cb

_SP = cb.species
_N = len(_SP.names)
_AIR = np.array(_SP.dry_air())
_I = {k: _SP.species_index(k) for k in ("O2", "CO2")}

#: CO2 with 4.8e-21 of alkanes, no O2 (the issue's case 1).
_X = np.zeros(_N)
for _k, _v in {
    "CO2": 1.0,
    "C3H8": 9.94e-31,
    "IC4H10": 4.285e-21,
    "NC5H12": 5.424e-22,
    "NC7H16": 1.69e-33,
}.items():
    _X[_SP.species_index(_k)] = _v
_X /= _X.sum()
_D = _AIR - _X


def test_burned_slope_along_air_keeps_the_oxygen() -> None:
    """dXb_O2 0.2095 (was 0) and dXb_CO2 -0.9996 (was -0.790) along air, as
    differences give: at 1e-16 for O2, 1e-10 for CO2. CO2's bound is 1e-5:
    the slope also carries the trace's own carbon (1.7e-6), which burns out
    by a step of about 5e-15, below what CO2 at 1 can be differenced at."""
    cj = cb.complete_combustion_products_and_jacobian(_X)
    slope = np.array(cj.dXb_dX) @ _D
    xb = np.array(cj.X_b)
    fd_o2 = (
        np.array(cb.complete_combustion_products_and_jacobian(_X + 1e-16 * _D).X_b) - xb
    ) / 1e-16
    fd_co2 = (
        np.array(cb.complete_combustion_products_and_jacobian(_X + 1e-10 * _D).X_b) - xb
    ) / 1e-10
    assert slope[_I["O2"]] == pytest.approx(fd_o2[_I["O2"]], rel=1e-9)
    assert slope[_I["CO2"]] == pytest.approx(fd_co2[_I["CO2"]], rel=1e-5)


def test_combustor_slope_along_air_where_nothing_burns() -> None:
    """dT along air was 1320.7 K; T does not move at any step from 1e-12 up
    (differences exactly 0). What is left, 0.04 K, is the exact slope of the
    trace's own burning, which ends at a step of about 5e-15 when the arriving
    O2 passes n_den's floor."""
    T, P = 526.34559137987, 649828.1327786559
    j = cb.combustion_equilibrium_and_jacobian(T, _X, P)
    assert abs(float(np.dot(j.dT_dX, _D))) < 0.1
    assert float(np.dot(np.array(j.dXout_dX)[_I["CO2"]], _D)) == pytest.approx(-0.9996, abs=1e-3)
