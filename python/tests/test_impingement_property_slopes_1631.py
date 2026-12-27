"""#1631: an impingement surface's h moves with its gas's temperature and
composition through mu, k and Pr. The plate reported neither slope, the two
channel models the smooth duct's dh/dT and no composition slope."""

from __future__ import annotations

import math
from collections.abc import Callable
from typing import Any

import numpy as np
import pytest

import combaero as cb
from combaero.network import ConvectiveSurface, ImpingementPlateElement
from combaero.network.components import (
    ImpingementModel,
    NetworkMixtureState,
    SingleJetImpingementModel,
)

_D = 0.00254
_P = 1.2e5


def _gas() -> np.ndarray:
    """Air with 3 % water and 2 % methane by mass."""
    Y = 0.95 * np.array(cb.species.dry_air_mass())
    Y[cb.species_index_from_name("H2O")] += 0.03
    Y[cb.species_index_from_name("CH4")] += 0.02
    return Y


def _check(result: Callable[[float, np.ndarray], Any], T: float) -> None:
    """dh/dT and dh/dY of ``result(T, Y)`` against central differences."""
    Y = _gas()
    r = result(T, Y)
    e = 1e-4 * T
    fd = (result(T + e, Y).h - result(T - e, Y).h) / (2.0 * e)
    assert r.dh_dT == pytest.approx(fd, rel=1e-6)
    g = np.asarray(r.dh_dY)
    i_n2 = cb.species_index_from_name("N2")
    for species in ("H2O", "CH4", "O2"):
        d = np.zeros_like(Y)
        d[cb.species_index_from_name(species)], d[i_n2] = 1.0, -1.0
        e = 1e-5
        fd = (result(T, Y + e * d).h - result(T, Y - e * d).h) / (2.0 * e)
        assert float(g @ d) == pytest.approx(fd, rel=1e-5), species


@pytest.mark.parametrize("T", [300.0, 1200.0])
@pytest.mark.parametrize(
    ("m_jet", "m_c"),
    [
        (4e-3, 0.0),
        (4e-3, 8e-3),
        (1e-4, 8e-3),  # starved: the channel part alone
        (-3e-3, 8e-3),
        (4e-3, -2e-3),
        (1e-5, 1e-4),  # laminar crossflow: h goes with k alone
    ],
)
def test_the_plates_h_by_its_supplys_state(m_jet: float, m_c: float, T: float) -> None:
    plate = ImpingementPlateElement(
        "p", "s", "c", d_jet=_D, xn_d=5.0, yn_d=4.0, z_d=2.0, span=48.0 * _D, plate_thickness=_D
    )
    plate._crossflow_sources = ["x0"]
    plate.Nu_multiplier = 1.3

    def result(T: float, Y: np.ndarray) -> Any:
        state = NetworkMixtureState(P=_P, Pt=_P, Tt=T, m_dot=m_jet, Y=list(Y))
        return plate.htc_and_T(state, {"x0": m_c}, {})

    _check(result, T)


@pytest.mark.parametrize("T", [300.0, 1200.0])
@pytest.mark.parametrize(
    "model",
    [
        ImpingementModel(d_jet=_D, xn_d=5.0, yn_d=4.0, z_d=2.0, row=3),
        SingleJetImpingementModel(d_jet=0.01, L_D=6.0, R_D=2.0),
    ],
    ids=["array", "single jet"],
)
def test_a_channel_surfaces_h_by_its_own_state(model: Any, T: float) -> None:
    surface = ConvectiveSurface(area=0.01, model=model, Nu_multiplier=1.3)
    D, m = 0.03, 0.02
    A = math.pi / 4.0 * D * D

    def result(T: float, Y: np.ndarray) -> Any:
        X = list(cb.mass_to_mole(list(Y)))
        v = m / (A * cb.density(T, _P, X))
        return surface.htc_and_T(T, _P, X, v, D, 0.1, flow_area=A)

    _check(result, T)
