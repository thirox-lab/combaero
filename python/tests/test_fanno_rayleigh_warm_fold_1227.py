"""fanno_rayleigh_channel_flow: a fold inside the warm bracket itself (#1227).

A warm start brackets the root around G_guess and used to widen the bracket,
to 0.8 % and then 6.4 % of the guess, while it held no root. On a cooled duct
whose needed drive has a narrow fold, the widened bracket could hold the first
fall, the dip's rise and a later fall, and the solve took the later one.
#1191's check scans only below the bracket, so it did not see it. A cooled
duct now takes a warm root only within 0.1 % of the guess.
"""

from __future__ import annotations

import pytest

import combaero as cb


def _composition(**x: float) -> list[float]:
    out = [0.0] * cb.species.num_species
    for name, value in x.items():
        out[cb.species.names.index(name)] = value
    return out


# The issue's duct: cooled combustion products, static exit. Its needed drive
# peaks at 36.514515 Pa (G 8.675), dips to 36.513940 Pa (G 8.857) and rises
# again.
ISSUE_X = _composition(
    N2=0.720129624985431,
    O2=0.19322125567936446,
    AR=0.008577363617270116,
    CO2=0.048909067191685814,
    H2O=0.02916268852624865,
)
ISSUE_PT0 = 49525.76813958749


def _issue(drive: float, guess: float) -> cb.FannoChannelFlow:
    return cb.fanno_rayleigh_channel_flow(
        ISSUE_PT0,
        1788.1195470045275,
        798.9222977070807,
        ISSUE_X,
        ISSUE_PT0 - drive,
        False,
        0.09487521401501164,
        0.008679950539840569,
        0.0,
        "colebrook",
        0.5776628222574232,
        guess,
        [],
        False,
    )


@pytest.mark.parametrize("drive", [36.51410089821002, 36.51415395584699, 36.51415926161069])
def test_every_warm_start_returns_the_first_fall(drive: float) -> None:
    """Warm against cold at guesses within 10 % of the root: 0.98 and 1.05 of
    it returned a flux 3.6 % higher. Warm and cold agree to ~4e-9 here."""
    cold = _issue(drive, -1.0)
    assert not cold.choked
    for s in (0.9, 0.95, 0.97, 0.98, 0.99, 0.999, 1.001, 1.01, 1.03, 1.05, 1.06, 1.1):
        warm = _issue(drive, s * cold.G)
        assert not warm.choked
        assert pytest.approx(cold.G, rel=1e-6) == warm.G, s


# A duct whose whole fold is 0.6 % wide in flux: total-pressure exit, dry air.
# The fold is 2e-5 Pa deep, so a change of 2e-11 Pt0 in the march moves its
# roots by 2e-4. The drive is therefore the march's own at the first fall.
NARROW_PT0, NARROW_G = 108108.2622239683, 16.498373
NARROW_X = _composition(N2=0.7809, O2=0.2095, AR=0.0096)


def _narrow_target() -> float:
    return cb.fanno_rayleigh_march(
        NARROW_G,
        NARROW_PT0,
        1624.5061458253354,
        810.0291237109203,
        NARROW_X,
        0.04992529717773429,
        0.004447312105807553,
        0.0,
        "serghides",
        2.4697960593158785,
    ).Pt_exit


def _narrow(guess: float) -> cb.FannoChannelFlow:
    return cb.fanno_rayleigh_channel_flow(
        NARROW_PT0,
        1624.5061458253354,
        810.0291237109203,
        NARROW_X,
        _narrow_target(),
        True,
        0.04992529717773429,
        0.004447312105807553,
        0.0,
        "serghides",
        2.4697960593158785,
        guess,
        [],
        False,
    )


@pytest.mark.parametrize("guess", [16.614496527185256, 16.468597276815274, 17.065472879059364])
def test_a_fold_inside_one_percent(guess: float) -> None:
    """The first two guesses bracketed the whole fold at the first widening,
    to 0.8 %, and returned its later fall, 16.597139; a limit below 6.4 % alone
    does not cure it."""
    cold = _narrow(-1.0)
    assert pytest.approx(NARROW_G, rel=1e-5) == cold.G
    assert pytest.approx(cold.G, rel=1e-6) == _narrow(guess).G
