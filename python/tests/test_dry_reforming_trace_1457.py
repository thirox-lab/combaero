"""A hydrocarbon trace reached only by combined reactions reforms (#1457).

In CO2 with a CH4 trace and no H2O, CO or H2, every reaction of the plain
basis has an absent species on the side it needs: steam reforming lacks
H2O, and the reverse water-gas shift lacks H2. Their difference, dry
reforming CH4 + CO2 = 2 CO + 2 H2, has both reactants present. No single
reaction could be seeded, so the trace came out exactly as it went in,
reported converged, below REFORMING_RICH_BASIS_HC_FRACTION (1e-4); above it
the rich basis holds dry reforming as one reaction. The temperature stepped
by 0.65 K at 1e-4 (800.000 K at 9.9e-5, 799.353 K at 1e-4). A pair of
reactions that cancels an absent species is now seeded like a single one,
where no O2 is present and what the pair uses is at least
REFORMING_PAIR_SEED_FRACTION (1e-7) of the total. Below it the trace stays
as it came (the joint Newton fails from seeded traces near 1e-15), off by
at most that fraction.

Reference: Cantera 3 gri30 HP equilibrium of CO2 (1 - f) + CH4 f from 800 K
at 1e5 Pa (recorded 2026-12-17). There CO is 4 f and H2O 2 f: CH4 + CO2 ->
2 CO + 2 H2, then the shift H2 + CO2 -> CO + H2O takes nearly all the H2.
"""

from __future__ import annotations

import numpy as np
import pytest

import combaero as ca

# f: (T [K], X_CO, X_H2O) from Cantera gri30 HP.
_CANTERA = {
    1e-6: (799.99353, 3.999958e-6, 1.999962e-6),  # binds the floor from above
    1e-5: (799.935303, 3.999582e-5, 1.999622e-5),
    9e-5: (799.417849, 3.596612e-4, 1.796936e-4),
    9.9e-5: (799.359649, 3.955900e-4, 1.976292e-4),
    1e-4: (799.353183, 3.995817e-4, 1.996217e-4),
    1.1e-4: (799.288520, 4.394938e-4, 2.195422e-4),
    1e-3: (793.547987, 3.957544e-3, 1.961536e-3),
}


def _x(f: float) -> list[float]:
    X = np.zeros(ca.num_species())
    X[ca.species_index_from_name("CO2")] = 1.0 - f
    X[ca.species_index_from_name("CH4")] = f
    return list(X)


@pytest.mark.parametrize("f", sorted(_CANTERA))
def test_a_ch4_trace_in_co2_reforms_like_cantera(f: float) -> None:
    """From 1e-6 up, across the rich-basis threshold, T within 2e-3 K of
    Cantera's (the frozen trace was 0.58-0.65 K off below 1e-4) and CO and
    H2O within 1e-3 of Cantera's, relative."""
    got = ca.combustion_equilibrium(800.0, _x(f), 1e5)
    assert got.converged
    T_ref, co_ref, h2o_ref = _CANTERA[f]
    assert pytest.approx(T_ref, abs=2e-3) == got.state.T
    X = np.asarray(got.state.X)
    assert X[ca.species_index_from_name("CO")] == pytest.approx(co_ref, rel=1e-3)
    assert X[ca.species_index_from_name("H2O")] == pytest.approx(h2o_ref, rel=1e-3)


def test_no_step_at_the_rich_basis_threshold() -> None:
    """T across 1e-4 moves as Cantera's does: 9.9e-5 -> 1e-4 is a 0.0065 K
    change there, not the 0.65 K step of the frozen trace."""
    lo = ca.combustion_equilibrium(800.0, _x(9.9e-5), 1e5).state.T
    hi = ca.combustion_equilibrium(800.0, _x(1e-4), 1e5).state.T
    ref = _CANTERA[9.9e-5][0] - _CANTERA[1e-4][0]
    assert lo - hi == pytest.approx(ref, abs=1e-3)


def test_a_trace_below_the_floor_stays_within_it() -> None:
    """Below REFORMING_PAIR_SEED_FRACTION the trace stays as it came:
    converged, CH4 unchanged, T within 3.9e4 K times the trace of the
    reformed (Cantera) value (6.5e-5 K here; the floor's own step is 3.9e-3 K at most, n-heptane at
    500 K)."""
    f = 1e-8
    got = ca.combustion_equilibrium(800.0, _x(f), 1e5)
    assert got.converged
    assert got.state.X[ca.species_index_from_name("CH4")] == pytest.approx(f, rel=1e-9)
    assert pytest.approx(800.0 - 6469.3 * f, abs=3.9e4 * f) == got.state.T


@pytest.mark.parametrize(
    ("hc", "f", "T"),
    [("CH4", 1.0000001e-9, 2500.0), ("C2H6", 1.2e-9, 1800.0)],
)
def test_a_trace_near_1e_9_converges(hc: str, f: float, T: float) -> None:
    """Binds the floor from below: with it at 1e-9 these two (in CO2 at
    1e4 Pa) were seeded and the joint Newton failed from the seeded traces
    (11 states just above 1e-9 on the scan grid); at 1e-7 they stay as they
    came, converged."""
    X = np.zeros(ca.num_species())
    X[ca.species_index_from_name("CO2")] = 1.0 - f
    X[ca.species_index_from_name(hc)] = f
    assert ca.combustion_equilibrium(T, list(X), 1e4).converged


@pytest.mark.parametrize("T", [1000.0, 1500.0, 2000.0])
@pytest.mark.parametrize("hc", ["C3H8", "NC6H14"])
@pytest.mark.parametrize("co2", [1e-6, 1e-5, 1e-4])
def test_a_co2_trace_beside_an_alkane_trace_in_n2_converges(co2: float, hc: str, T: float) -> None:
    """A pair seed alone left steam and CH4 absent here, every basis
    reaction holding one, and the next Newton failed (review: 9 of these 18
    refused, main converged with the trace frozen). The single seed right
    after the pair makes the steam."""
    X = np.zeros(ca.num_species())
    X[ca.species_index_from_name("N2")] = 1.0
    X[ca.species_index_from_name("CO2")] = co2
    X[ca.species_index_from_name(hc)] = 1e-5
    X /= X.sum()
    assert ca.combustion_equilibrium(T, list(X), 1e5).converged


def test_the_review_reproducer_matches_cantera() -> None:
    """N2 with CO2 and C3H8 at 1e-5, 1500 K, 1e5 Pa. Cantera 3 (nasa_gas
    restricted to these species, O2 out): dT -0.0358 K, CH4 1.78e-5,
    C3H8 1.31e-7."""
    X = np.zeros(ca.num_species())
    X[ca.species_index_from_name("N2")] = 1.0
    X[ca.species_index_from_name("CO2")] = 1e-5
    X[ca.species_index_from_name("C3H8")] = 1e-5
    X /= X.sum()
    got = ca.combustion_equilibrium(1500.0, list(X), 1e5)
    assert got.converged
    assert pytest.approx(1500.0 - 0.0358, abs=2e-3) == got.state.T
    assert pytest.approx(1.78e-5, rel=1e-2) == got.state.X[ca.species_index_from_name("CH4")]
    assert pytest.approx(1.31e-7, rel=3e-2) == got.state.X[ca.species_index_from_name("C3H8")]
