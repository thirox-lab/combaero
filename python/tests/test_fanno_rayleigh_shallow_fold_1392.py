"""fanno_rayleigh_channel_flow: folds shallower than the scan's cubics (#1392).

A cold call scans the excess pressure up from low flux in brackets of ln 2 and
returns the first flux where it falls to zero. A cooled duct's excess can fall,
rise and fall again; the scan looked for that with the cubic through each
half bracket's end values and slopes. Where the fold is shallower than that
cubic's error it showed nothing, and the scan returned the later fall, 20 %
more flux. The scan now reads the error at the middle of each bracket and
halves again what the cubic cannot decide.
"""

from __future__ import annotations

import math

import pytest

import combaero as cb

# Cooled combustion products, static exit, colebrook. The needed drive of each
# peaks, dips by 1e-5 (A) and 2.6e-3 (B, C) of itself and rises again.
X = [0.0] * cb.species.num_species
for _name, _x in (
    ("N2", 0.720129624985431),
    ("O2", 0.19322125567936446),
    ("AR", 0.008577363617270116),
    ("CO2", 0.048909067191685814),
    ("H2O", 0.02916268852624865),
):
    X[cb.species.names.index(_name)] = _x
D = 0.008679950539840569
# Pt0, Tt0, Tt_exit, L, f_multiplier
A = (
    55469.65357036994,
    1815.1670444610552,
    808.8533302570153,
    0.09795402195199274,
    0.5658936156532127,
)
B = (
    44739.99140842302,
    1802.6124450149287,
    802.5986888353838,
    0.09340999559934868,
    0.6027461653031764,
)
C = (44714.93334310365, 1802.6124450149287, 802.3591748925496, 0.09358346653924812, 0.6032144942027723)  # fmt: skip


def _needed_drive(duct: tuple[float, ...], G: float) -> float:
    Pt0, Tt0, Tte, L, fm = duct
    return Pt0 - cb.fanno_rayleigh_march(G, Pt0, Tt0, Tte, X, L, D, 0.0, "colebrook", fm).P_exit


def _first_reach(duct: tuple[float, ...], drive: float, lo: float, hi: float) -> float:
    """The first flux in [lo, hi] whose needed drive reaches this one, from the
    march alone: 400 even steps in log G, then bisection."""
    n = 400
    step = math.log(hi / lo) / n
    a = lo
    assert _needed_drive(duct, a) < drive
    for k in range(1, n + 1):
        b = lo * math.exp(k * step)
        if _needed_drive(duct, b) >= drive:
            for _ in range(60):
                m = math.sqrt(a * b)
                a, b = (a, m) if _needed_drive(duct, m) >= drive else (m, b)
            return b
        a = b
    raise AssertionError("the drive is not reached")


@pytest.mark.parametrize(
    ("duct", "drive"),
    [
        # A point at or below zero found past the fold's rise: the bracket it
        # ends still holds both falls. Fails without the test of that bracket.
        pytest.param(A, 33.82219068676204, id="A-dip-past-the-rise"),
        # Folds inside a half bracket. B is the issue's duct.
        pytest.param(B, 41.825, id="B-issue"),
        pytest.param(B, 41.87, id="B-near-the-top"),
        # C fails at a safety factor of 2.
        pytest.param(C, 41.97524644111036, id="C-mid-fold"),
        pytest.param(C, 42.018286910891035, id="C-near-the-top"),
    ],
)
def test_the_cold_scan_returns_the_first_fall(duct: tuple[float, ...], drive: float) -> None:
    """Against a reference that only marches. The later fall is 3 % (A) and
    20 % (B, C) higher; the bound is the root's rounding near the fold's top."""
    Pt0, Tt0, Tte, L, fm = duct
    flow = cb.fanno_rayleigh_channel_flow(
        Pt0, Tt0, Tte, X, Pt0 - drive, False, L, D, 0.0, "colebrook", fm, -1.0, [], False
    )
    assert not flow.choked
    assert pytest.approx(_first_reach(duct, drive, 5.0, 11.0), rel=1e-5) == flow.G
