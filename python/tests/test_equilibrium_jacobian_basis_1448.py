"""combustion_equilibrium_and_jacobian takes its derivatives in the component
basis (#1448).

The implicit-function derivatives are the same in any basis of the same
reactions, but the basis the value solve ends in can hold a trace non-key in
every row, which makes the derivative system nearly rank one. CO fuel with a
propane trace and 8.5e-31 of air ended in the steam-reforming basis with steam
at 1.1e-22 as a non-key beside alkane extents of 1e-6: dT/dT_in was 1.5e-6
off and dX_CH4/dT_in had the wrong sign. The bounds below are central
differences of combustion_equilibrium, whose neighbours converge (#1447) and
lie on a smooth curve (second differences of 5e-13 K).
"""

from __future__ import annotations

import numpy as np
import pytest

import combaero as cb

_SP = cb.species
_N = len(_SP.names)
_AIR = np.array(_SP.dry_air())


def _state(parts: dict[str, float], x_air: float) -> np.ndarray:
    X = np.zeros(_N)
    for k, v in parts.items():
        X[_SP.species_index(k)] = v
    X /= X.sum()
    return (1.0 - x_air) * X + x_air * _AIR


def test_t_in_tangents_of_co_with_a_propane_trace() -> None:
    """dT/dT_in 0.9999978882 before, 0.9999964893 now (the value at 0, 1e-40
    and 1e-20 air); dX_CH4/dT_in +2.54e-10 before, -2.905e-9 now."""
    X = _state({"CO": 1.0, "C3H8": 2.631e-5, "H2O": 9.98e-32, "CO2": 2.33e-32}, 8.47e-31)
    T, P, h = 862.846, 2.2315e4, 1e-3
    j = cb.combustion_equilibrium_and_jacobian(T, X, P)
    hi, lo = cb.combustion_equilibrium(T + h, X, P), cb.combustion_equilibrium(T - h, X, P)
    assert hi.converged and lo.converged
    fd_T = (hi.state.T - lo.state.T) / (2 * h)
    assert j.dT_dT_in == pytest.approx(fd_T, rel=1e-7)
    i_ch4 = _SP.species_index("CH4")
    fd_x = (hi.state.X[i_ch4] - lo.state.X[i_ch4]) / (2 * h)
    assert j.dXout_dT_in[i_ch4] == pytest.approx(fd_x, rel=1e-4)


def test_p_tangent_of_co_with_steam_and_a_hexane_trace() -> None:
    """A random state of the #1448 sweep (seed 7, draw 2023): CO with 2e-6 of
    steam and traces of hexane, O2, CO2 and air, at 472 K and 105 bar (as
    drawn: rounded, it ends in another basis and was right before too).
    P dT/dP was -1.69e-5 K before, against +4.145e-5 by differences at steps
    of 1e-2, 1e-3 and 1e-4 of P. It binds only while these inputs end the
    value solve in the steam-reforming basis (as on macOS, where it was
    falsified): another libm could move the basis, and the test would then
    pass without testing the change."""
    X = np.zeros(_N)
    for k, v in {
        "N2": 6.496498294219156e-40, "O2": 2.202253947977864e-18, "AR": 7.737888593268204e-42,
        "CO2": 1.2424933351430988e-27, "H2O": 1.960698237078119e-06,
        "NC6H14": 7.808128033161008e-27, "CO": 0.999998039301763,
    }.items():  # fmt: skip
        X[_SP.species_index(k)] = v
    T, P, f = 471.8268953329449, 10537125.338900484, 1e-3
    j = cb.combustion_equilibrium_and_jacobian(T, X, P)
    hi = cb.combustion_equilibrium(T, X, P * (1 + f))
    lo = cb.combustion_equilibrium(T, X, P * (1 - f))
    assert hi.converged and lo.converged
    fd = (hi.state.T - lo.state.T) / (2 * f)
    assert P * j.dT_dP == pytest.approx(fd, rel=1e-3)
