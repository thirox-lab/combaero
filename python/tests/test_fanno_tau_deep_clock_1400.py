"""fanno_rayleigh: the near-choke march next to a throat's choke on a deeply cooled duct (#1400).

Next to a throat's choke the march spends its fixed steps at the throat, and
the cold end behind it got too few: on the argon duct below (cooled to 0.097
Tt0) the exit pressure was 0.71 Pa high 1e-5 below G* and 4.1 Pa at G*, more
than LSODA's own fall of 2.44 Pa between the two. The march fell to the
target and rose again, so a cold call returned the choke and a warm one the
root 5e-6 below it. On a duct cooled to 0.0013 Tt0 the same error put a kink
into G(P) where a root stopped being carried. #1400 raised the clock's H below
0.2 Tt0; since #1420 the clock's floor keeps the steps from the saddle and one
H serves every duct (kRayleighTauFloor, kRayleighTauHeat).
"""

from __future__ import annotations

from dataclasses import replace

import _fanno_throat_harness as harness
import pytest

import combaero as cb


def _argon() -> list[float]:
    X = [0.0] * cb.num_species()
    X[[cb.species_name(k) for k in range(cb.num_species())].index("AR")] = 1.0
    return X


ARGON = harness.Duct(
    17988.220305542174, 1927.5041961888014, 187.28492669793764, 0.004562392638372119,
    0.0006855512914122015, 0.0, "serghides", 1.0, tuple(_argon()), label="argon",
)  # fmt: skip
# LSODA (rtol 1e-11, _fanno_throat_harness): G* and the exit pressure 1e-5
# below it, the drive of the issue.
ARGON_G_STAR = 19.69347346769574
ARGON_P = 15161.01187883829

KINK_ARGS = (1811046.1913630846, 1999.9632138358534, 2.51762479667067)
KINK_DUCT = (0.5541656370410257, 0.0018874293586516834, 0.0, "petukhov", 1.0)
# LSODA's dG/dP over 795735-795750 Pa (roots by brentq, 5 Pa apart:
# -5.29873e-5, -5.29930e-5, -5.29959e-5).
KINK_SLOPE = -5.2993e-5


def _flow(d: harness.Duct, P: float, guess: float) -> cb.FannoChannelFlow:
    return cb.fanno_rayleigh_channel_flow(
        d.Pt0, d.Tt0, d.Tte, d.x, P, False, d.L, d.D, d.rough, d.model, d.fm, guess, [], False
    )


def test_a_cold_and_a_warm_call_agree_next_to_a_throat_choke() -> None:
    """The issue's call: the cold call and warm calls from 0.999 to 0.99999 of
    its G return one root. With H 0.3 the cold call returned the choke and the
    guess 0.9995 a root 5.3e-6 below it."""
    cold = _flow(ARGON, ARGON_P, -1.0)
    for g in (0.999, 0.9995, 0.9999, 0.99999):
        warm = _flow(ARGON, ARGON_P, g * cold.G)
        assert warm.choked == cold.choked
        assert pytest.approx(cold.G, rel=1e-12) == warm.G
    # LSODA's root is the flux the drive was taken at, 1e-5 below G*.
    assert not cold.choked
    assert pytest.approx(ARGON_G_STAR * (1.0 - 1e-5), rel=1e-6) == cold.G


def test_the_march_next_to_a_throat_choke_matches_lsoda() -> None:
    """P_exit 1e-5 below G* within 0.1 Pa of LSODA, 4 % of LSODA's own fall
    from there to G* (2.44 Pa). Under the clock before #1420: 0.71 Pa with H
    0.3, 0.12 with a deep-cooling H of 0.6, 0.09 at 0.7, 0.05 at 1."""
    d = ARGON
    m = cb.fanno_rayleigh_march(
        ARGON_G_STAR * (1.0 - 1e-5), d.Pt0, d.Tt0, d.Tte, d.x, d.L, d.D, d.rough, d.model, d.fm
    )
    assert abs(m.P_exit - ARGON_P) < 0.1


def test_no_kink_where_a_root_stops_being_carried() -> None:
    """Dry air cooled to 0.0013 Tt0 (#1398 review round 4): between 795740 and
    795745 Pa the slope of G(P) jumped from -4.02e-5 to -1.92e-4. The
    differences and dG/dP now stay within 1 % of LSODA's slope."""
    Ps = [795735.0, 795740.0, 795745.0, 795750.0]
    rs = [
        cb.fanno_rayleigh_channel_flow(
            *KINK_ARGS, list(cb.species.dry_air()), P, False, *KINK_DUCT, -1.0, [], True
        )
        for P in Ps
    ]
    for r in rs:
        assert not r.choked
        assert r.dG_dP_target == pytest.approx(KINK_SLOPE, rel=1e-2)
    for a, b, Pa, Pb in zip(rs, rs[1:], Ps, Ps[1:], strict=False):
        assert (b.G - a.G) / (Pb - Pa) == pytest.approx(KINK_SLOPE, rel=1e-2)


@pytest.mark.parametrize("delta", [1e-3, 1e-4])
def test_tangents_where_the_clock_moves_with_tt_exit(delta: float) -> None:
    """The argon duct at Tt_exit = 0.1414 Tt0, delta below the kernel's G*:
    all four tangents against Richardson differences within the harness bounds.
    Before #1420 H depended on Tt_exit between 0.1 and 0.2 Tt0 and this was
    where its slope was largest; one H now serves every duct."""
    d = replace(ARGON, Tte=0.1414 * ARGON.Tt0)
    G = harness.kernel_g_star(d) * (1.0 - delta)
    P = cb.fanno_rayleigh_march(
        G, d.Pt0, d.Tt0, d.Tte, d.x, d.L, d.D, d.rough, d.model, d.fm
    ).P_exit
    for name, (an, ref, spread, excess, spread_excess) in harness._unchoked_tangents(
        d, P, False
    ).items():
        assert excess <= 1.0, (name, an, ref, spread)
        assert spread_excess <= 1.0, (name, ref, spread)
