"""fanno_rayleigh: a fold peak just behind a scan point's slope step (#1404).

The cold scan takes the slope at a point as a backward difference over
kRayleighSlopeStep (1e-3 in log G). On a cooled duct whose needed drive peaks
less than half a step behind a scan point, that difference reads a fall where
the excess has already turned, and the bracket above it searched its minimum
from the scan point on. A drive just below the peak then returned the choke
(137.8) instead of the first fall just below the peak (about 32.16): on main
for drives up to 1e-9 Pt0 below the peak, depending on where the peak sits.
"""

from __future__ import annotations

import math

import pytest

import combaero as cb


def _h2_n2() -> list[float]:
    X = [0.0] * cb.species.num_species
    X[cb.species.names.index("H2")] = 0.5
    X[cb.species.names.index("N2")] = 0.5
    return X


X = _h2_n2()
# #1402's duct (total exit). f_multiplier places the fold's peak 0 to 5e-4 in
# log G behind the scan point log Gc - 7 + 8 ln 2; 0.6993413873 is the issue's.
PT0, TT0, TT_EXIT = 217495.70091125183, 2018.488283467515, 561.6644808133262
L, D = 0.031135079156647937, 0.0009773267799011922


def _peak(fm: float) -> tuple[float, float]:
    """The flux and the needed drive at the fold's peak, by golden section."""

    def needed(G: float) -> float:
        return (
            PT0
            - cb.fanno_rayleigh_march(G, PT0, TT0, TT_EXIT, X, L, D, 0.0, "serghides", fm).Pt_exit
        )

    a, b = 31.0, 33.5
    g = 0.5 * (math.sqrt(5.0) - 1.0)
    while b - a > 1e-12 * a:
        c, d = b - g * (b - a), a + g * (b - a)
        a, b = (a, d) if needed(c) > needed(d) else (c, b)
    G = 0.5 * (a + b)
    return G, needed(G)


@pytest.mark.parametrize(
    ("fm", "below"),
    [
        (0.6992, 1e-9),  # peak 4e-4 behind the scan point: main missed from 1e-9
        (0.6993413873, 1e-10),  # the issue's: main missed at 1e-10
        (0.6993413873, 1e-11),
        (0.69944, 1e-11),  # peak 5e-5 behind: main missed at 1e-11
    ],
)
def test_a_drive_just_below_a_fold_peak_finds_the_first_fall(fm: float, below: float) -> None:
    G_peak, drive = _peak(fm)
    r = cb.fanno_rayleigh_channel_flow(
        PT0, TT0, TT_EXIT, X, PT0 - (drive - below * PT0), True, L, D, 0.0, "serghides", fm,
        -1.0, [], False,
    )  # fmt: skip
    assert not r.choked
    # The first fall lies just below the peak; G* is 137.8.
    assert G_peak * (1.0 - 1e-3) < r.G < G_peak
