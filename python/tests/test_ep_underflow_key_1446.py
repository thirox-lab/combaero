"""The element-potential start keeps a key whose amount underflows (#1446).

Near-pure n-heptane with traces of isobutane (3e-25) and CO2 (1.5e-22) and
2e-37 of dry air, 1250-1400 K, 1.5e5 Pa: the burned state's isothermal
reforming solve stalled from the start-up rounds, and the element-potential
start that converges was rejected because its write-back put the steam key
at exactly 0 (its equilibrium amount, beside heptane at 1 and oxygen near
1e-22, underflows). Such a key has an equilibrium amount no double holds
(#1241); it is now boxed at 0, as drop_unrepresentable_keys does, and the
solve leaves its reaction out. 2e-37 of air must not change the answer: the
result equals the air-free one (which always converged).
"""

from __future__ import annotations

import numpy as np
import pytest

import combaero as ca


def _x(air: float, h2o: float = 0.0) -> list[float]:
    X = np.zeros(ca.num_species())
    X[ca.species_index_from_name("NC7H16")] = 1.0
    X[ca.species_index_from_name("IC4H10")] = 3e-25
    X[ca.species_index_from_name("CO2")] = 1.5e-22
    if h2o:
        X[ca.species_index_from_name("H2O")] = h2o
    X /= X.sum()
    return list((1.0 - air) * X + air * np.asarray(ca.species.dry_air(), dtype=float))


@pytest.mark.parametrize("h2o", [0.0, 5e-28])
@pytest.mark.parametrize("T", [1250.0, 1300.0, 1333.0, 1400.0])
def test_heptane_with_a_trace_of_air_converges_like_without(T: float, h2o: float) -> None:
    got = ca.combustion_equilibrium(T, _x(2e-37, h2o), 1.5e5)
    ref = ca.combustion_equilibrium(T, _x(0.0, h2o), 1.5e5)
    assert got.converged and ref.converged
    assert got.state.T == ref.state.T
    np.testing.assert_allclose(got.state.X, ref.state.X, rtol=0.0, atol=1e-35)
