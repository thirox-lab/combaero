"""A duct's static state is found without its sonic state where the flux is far
from it. It must be the same state on either side of that limit, and nothing that
chokes may pass for slow."""

from __future__ import annotations

import numpy as np
import pytest

import combaero as cb


def _pure(name: str) -> list[float]:
    X = np.zeros(cb.num_species())
    X[cb.species_index_from_name(name)] = 1.0
    return X.tolist()


_GASES = {"air": cb.species.dry_air(), **{g: _pure(g) for g in ("AR", "H2", "CO2", "C3H8", "H2O")}}


@pytest.mark.parametrize("gas", _GASES)
@pytest.mark.parametrize("T0", [400.0, 1800.0])
def test_the_state_holds_from_rest_to_choking(gas: str, T0: float) -> None:
    X, P0 = _GASES[gas], 2.0e5
    ratio = cb.critical_pressure_ratio(T0, P0, X)
    G_max = cb.mass_flux_isentropic(T0, P0, ratio * P0, X)
    # P / P0 from next to rest to next to choking, and closely around 0.9.
    for pr in (1.0 - 1e-9, 0.99, 0.9 + 1e-9, 0.9, 0.9 - 1e-9, 0.8, 1.02 * ratio):
        G = cb.mass_flux_isentropic(T0, P0, pr * P0, X)
        s = cb.duct_static_state(T0, P0, G, X)
        assert not s.choked
        assert pytest.approx(pr * P0, rel=1e-9) == s.P
        V = G / cb.density(s.T, s.P, X)
        assert cb.h_mass(s.T, X) + 0.5 * V**2 == pytest.approx(cb.h_mass(T0, X), abs=1e-3)
    for over in (1.001, 1.5, 20.0):
        s = cb.duct_static_state(T0, P0, over * G_max, X)
        assert s.choked and s.M == 1.0
        assert pytest.approx(ratio * P0, rel=1e-6) == s.P
