"""The equilibrium Jacobian along N2 fed into a nitrogen-free state (#1475,
#1474).

NH3 synthesis forms NH3 as sqrt(n_N2) near n_N2 = 0, so its one-sided limit
(all of the N2 synthesised) was 1e3 to 1e5 off the slope over any real step:
4235 K per unit N2 against 0.040 at 800 K CO2 + 1e-5 CH4. The derivatives are
now taken at a practical trace of N2 (REFORMING_NH3_PRACTICAL_TRACE, owner
decision on #1475). The same states fed O2 with the N2 (air, O2 + N2) were
refused (#1474): their trace solves ran without pair seeding because O2 was
on the step, though no trace state holds O2.

Ground truth: a one-sided difference of the value path at h = 1e-7, stable
over h = 1e-5 to 1e-8 at these states.
"""

from __future__ import annotations

import numpy as np
import pytest

import combaero as cb

_NS = cb.num_species()
_IX = cb.species_index_from_name


def _x(comp: dict[str, float]) -> np.ndarray:
    x = np.zeros(_NS)
    for k, w in comp.items():
        x[_IX(k)] = w
    return x / x.sum()


def _slopes(T: float, comp: dict[str, float], toward: dict[str, float], smooth: bool = True):
    """(J @ d, one-sided difference at h) for d = toward - X."""
    X = _x(comp)
    d = _x(toward) - X
    r = cb.combustion_equilibrium_and_jacobian(T, list(X), 1e5, smooth, dX_dir=list(d))
    T0 = cb.combustion_equilibrium(T, list(X), 1e5, smooth).state.T

    def diff(h: float) -> float:
        return (cb.combustion_equilibrium(T, list(X + h * d), 1e5, smooth).state.T - T0) / h

    return float(np.dot(np.asarray(r.dT_dX), d)), diff


# The states the trace constant was scanned on that have a plateau: the slope
# along N2 is the difference's to under 0.6 % for traces 1e-9 to 1e-8.
_PLATEAU = [
    (800.0, {"CO2": 1.0, "CH4": 1e-5}),
    (800.0, {"CO2": 1.0, "C3H8": 1e-5}),
    (1200.0, {"CO2": 1.0, "CH4": 1e-3}),
    (1200.0, {"CO2": 1.0, "CO": 0.1, "CH4": 1e-5}),
    (1800.0, {"CO2": 1.0, "CH4": 1e-5}),
    (1800.0, {"CO2": 1.0, "CH4": 1e-3}),
    (1800.0, {"CO2": 1.0, "C3H8": 1e-5}),
    (1800.0, {"H2O": 1.0, "CH4": 1e-5}),
    (600.0, {"H2": 1.0, "CO2": 0.01}),
    (400.0, {"H2": 1.0}),
]


@pytest.mark.parametrize(("T", "comp"), _PLATEAU)
def test_the_slope_along_n2_is_the_practical_one(T: float, comp: dict[str, float]) -> None:
    """Within 1 % of the difference (the constant's plateau holds 0.6 %; at a
    trace of 1e-11 or 1e-7 the worst state is 4.6 % or 5 % off). Where NH3
    synthesis runs to completion (H2-rich, cold) the limit is the practical
    slope and is kept."""
    J, diff = _slopes(T, comp, {"N2": 1.0})
    ref = diff(1e-7)
    assert pytest.approx(ref, rel=1e-2) == J


def test_no_plateau_state_lies_within_the_real_secants() -> None:
    """CO2 + 1 % H2 at 800 K: NH3 is still in its sqrt range at real steps, so
    the secant runs from 4.2 (h 1e-4) to 5.9 (h 1e-9); the slope lies in that
    range, not at the limit (4098 before)."""
    J, diff = _slopes(800.0, {"CO2": 1.0, "H2": 0.01}, {"N2": 1.0})
    lo, hi = sorted((diff(1e-4), diff(1e-9)))
    assert lo <= J <= hi


@pytest.mark.parametrize("smooth", [True, False])
@pytest.mark.parametrize(
    "toward",
    [
        {"N2": 0.7808, "O2": 0.2095, "AR": 0.0093, "CO2": 0.0004},
        {"O2": 0.21, "N2": 0.79},
        {"O2": 0.21, "AR": 0.79},
    ],
    ids=["air", "O2+N2", "O2+Ar"],
)
def test_o2_fed_with_n2_into_reforming_co2_is_differentiated(toward: dict, smooth: bool) -> None:
    """#1474: CO2 with a 1e-5 CH4 trace at 800 K, toward air or O2 + N2, was
    refused ("needs oxidation products ... at second order"); toward O2 + Ar
    it was not. All three now give the difference's slope."""
    J, diff = _slopes(800.0, {"CO2": 1.0 - 1e-5, "CH4": 1e-5}, toward, smooth)
    assert pytest.approx(diff(1e-7), rel=1e-5) == J


# #1492: N2 fed together with a species that switches on a second reaction.
_WITH_ANOTHER = [
    (1800.0, {"H2": 1.0}, {"N2": 0.7808, "O2": 0.2095, "AR": 0.0093, "CO2": 0.0004}),
    (2200.0, {"CH4": 1.0, "H2": 0.17}, {"N2": 0.952, "H2O": 0.048}),
    (1800.0, {"CH4": 1.0, "H2": 0.787}, {"O2": 0.21, "N2": 0.79}),
    (2200.0, {"H2": 1.0}, {"N2": 0.9, "CH4": 0.1}),
    (1500.0, {"H2": 1.0}, {"N2": 0.9, "CH4": 0.1}),
]


@pytest.mark.parametrize("smooth", [True, False])
@pytest.mark.parametrize(
    ("T", "comp", "toward"),
    _WITH_ANOTHER,
    ids=["H2+air", "CH4/H2+N2/H2O", "CH4/H2+O2/N2", "H2+N2/CH4@2200", "H2+N2/CH4@1500"],
)
def test_n2_added_with_another_reaction_takes_the_practical_slope(
    T: float, comp: dict, toward: dict, smooth: bool
) -> None:
    """#1492: where N2 switches on NH3 synthesis together with another
    reaction (the shift on air's CO2, reforming of steam), the trace ladder
    walked to NH3's sqrt limit: 5744 against secants of 3140 to 3532 (air's
    CO2 into H2), +545 against -60.8 to -56.1 (steam with N2 into a CH4 burn,
    the sign flipped), 1414 against 194 to 252 (O2 + N2 into a fuel-only
    burn). The practical NH3 trace now applies there too: 3480, -56.6 and
    242, each inside its secants over h = 1e-4 to 1e-8.

    N2 with CH4 into H2 (#1509 review): at the practical trace the value path
    holds no C2H6 or heavier alkane, which the ladder's traces do, so the
    practical solve has fewer reactions active. Requiring the same set fell
    back to the limit: 2829 at 2200 K and 3136 at 1500 K. It is taken at the
    practical state's own set: 190 and 847, inside the secants over h = 1e-4
    to 1e-8 (2.19 to 212, 10.1 to 864)."""
    J, diff = _slopes(T, comp, toward, smooth)
    lo, hi = sorted((diff(1e-4), diff(1e-8)))
    assert lo <= J <= hi
