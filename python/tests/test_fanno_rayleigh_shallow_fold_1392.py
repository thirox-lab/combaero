"""fanno_rayleigh_channel_flow: folds shallower than the scan's cubics (#1392).

A cold call scans the excess pressure up from low flux in brackets of ln 2 and
returns the first flux where it falls to zero. A cooled duct's excess can fall,
rise and fall again; the scan looked for that with the cubic through each
half bracket's end values and slopes. Where the fold is shallower than that
cubic's error it showed nothing, and the scan returned the later fall, up to
20 % more flux. The scan now reads the error at the middle of each bracket, in
value and slope, and halves again what the cubic cannot decide.
"""

from __future__ import annotations

import math
from typing import NamedTuple

import pytest

import combaero as cb


def _composition(**x: float) -> tuple[float, ...]:
    out = [0.0] * cb.species.num_species
    for name, value in x.items():
        out[cb.species.names.index(name)] = value
    return tuple(out)


PRODUCTS = _composition(
    N2=0.720129624985431,
    O2=0.19322125567936446,
    AR=0.008577363617270116,
    CO2=0.048909067191685814,
    H2O=0.02916268852624865,
)
AIR = _composition(N2=0.7809, O2=0.2095, AR=0.0096)
STEAM = _composition(H2O=1.0)


class Duct(NamedTuple):
    Pt0: float
    Tt0: float
    Tte: float
    x: tuple[float, ...]
    L: float
    D: float
    rough: float
    model: str
    fm: float
    total: bool


# The issue's duct and one like it: the needed drive peaks, dips by 2.6e-3 of
# itself and rises again; the later fall is 20 % higher.
ISSUE = Duct(
    44739.99140842302, 1802.6124450149287, 802.5986888353838, PRODUCTS, 0.09340999559934868,
    0.008679950539840569, 0.0, "colebrook", 0.6027461653031764, False,
)  # fmt: skip
LIKE_IT = ISSUE._replace(
    Pt0=44714.93334310365, Tte=802.3591748925496, L=0.09358346653924812, fm=0.6032144942027723
)
# Folds about 4e-5 of the drive deep, found in #1394's second review: the cubic's
# error passes through zero at the middle of their bracket, so only its slope
# there shows it. The later falls are 2 to 3 % higher.
BLIND_STEAM = Duct(
    27924.818028840626, 1066.9221292988561, 319.9008040772536, STEAM, 0.02272353386962204,
    0.0007494322037937271, 0.0, "serghides", 0.38533999942326436, False,
)  # fmt: skip
BLIND_AIR = BLIND_STEAM._replace(Tte=309.024176738627, x=AIR, fm=0.40159062873115575)
BLIND_DEEP = BLIND_STEAM._replace(Tte=308.0644743263952, x=AIR, fm=0.40279660579082593)
# Steam and air whose folds need the safety factor.
SAFETY_STEAM = Duct(
    23950.630170334818, 1830.912602445863, 493.4298706284048, STEAM, 0.05392583224315369,
    0.0011477343886182958, 0.0, "colebrook", 0.15615947995948706, False,
)  # fmt: skip
SAFETY_AIR = Duct(
    11164.176428350973, 1997.300438718753, 703.0348288492927, AIR, 0.0077266461591326725,
    0.0023640454936944494, 2.587885930319237e-06, "serghides", 2.4515768393896193, True,
)  # fmt: skip


def _needed_drive(d: Duct, G: float) -> float:
    m = cb.fanno_rayleigh_march(G, d.Pt0, d.Tt0, d.Tte, list(d.x), d.L, d.D, d.rough, d.model, d.fm)
    return d.Pt0 - (m.Pt_exit if d.total else m.P_exit)


def _first_reach(d: Duct, drive: float, lo: float, hi: float) -> float:
    """The first flux in [lo, hi] whose needed drive reaches this one, from the
    march alone: 800 even steps in log G, then bisection."""
    n = 800
    a = lo
    assert _needed_drive(d, a) < drive
    for k in range(1, n + 1):
        b = lo * (hi / lo) ** (k / n)
        if _needed_drive(d, b) >= drive:
            for _ in range(60):
                m = math.sqrt(a * b)
                a, b = (a, m) if _needed_drive(d, m) >= drive else (m, b)
            return b
        a = b
    raise AssertionError("the drive is not reached")


@pytest.mark.parametrize(
    ("duct", "drive", "lo", "hi"),
    [
        # Fail where each bracket is halved once only.
        pytest.param(ISSUE, 41.825, 5.0, 11.0, id="issue"),
        pytest.param(ISSUE, 41.87, 5.0, 11.0, id="issue-near-the-top"),
        pytest.param(LIKE_IT, 41.97524644111036, 5.0, 11.0, id="mid-fold"),
        pytest.param(LIKE_IT, 42.018286910891035, 5.0, 11.0, id="near-the-top"),
        # Fail without the error's slope at the middle, and at a depth of 3.
        pytest.param(BLIND_STEAM, 2046.62, 18.0, 26.0, id="blind-steam"),
        pytest.param(BLIND_AIR, 2204.38920609626, 24.0, 34.0, id="blind-air"),
        # The same, and at a depth of 4.
        pytest.param(BLIND_DEEP, 2205.5040777977265, 24.0, 34.0, id="blind-deep"),
        # Fail at a safety factor of 4.
        pytest.param(SAFETY_STEAM, 1625.771699588815, 11.0, 17.0, id="safety-steam"),
        pytest.param(SAFETY_AIR, 781.4119030238551, 6.0, 9.0, id="safety-air"),
    ],
)
def test_the_cold_scan_returns_the_first_fall(
    duct: Duct, drive: float, lo: float, hi: float
) -> None:
    """Against a reference that only marches; the bound is the root's rounding
    near a fold's top. A warm start whose guess is too far off to be taken warm
    (#1227) scans the same way and returns the same root."""
    d = duct

    def flow(guess: float) -> cb.FannoChannelFlow:
        return cb.fanno_rayleigh_channel_flow(
            d.Pt0, d.Tt0, d.Tte, list(d.x), d.Pt0 - drive, d.total, d.L, d.D, d.rough, d.model,
            d.fm, guess, [], False,
        )  # fmt: skip

    cold = flow(-1.0)
    assert not cold.choked
    assert pytest.approx(_first_reach(d, drive, lo, hi), rel=1e-5) == cold.G
    for s in (0.97, 1.005, 1.02):
        assert pytest.approx(cold.G, rel=1e-6) == flow(s * cold.G).G
