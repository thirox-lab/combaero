"""Forward flow against an adverse drive on a strongly cooled duct (#1406).

With Tt_exit held below Tt0, cooling raises the total pressure (Rayleigh), so
a forward flux can reach an exit pressure above Pt0: up to 1.25 Pt0 on
#1406's ducts. fanno_rayleigh_channel_flow returns no flow for P_target >=
Pt0 all the same, by the owner's decision (2026-12-13): that branch has
dG/dP_target > 0, a negative resistance, statically unstable between two
plenums. FannoChokedAlternative.pressure_gain names the regime: with no
forward drive, whether some forward flux up to G* reaches P_target.

References: LSODA (rtol 1e-11) exit pressures at q G* on #1398's and
#1396's duct sets (the reviewers' integrations, transcribed); the flag must
hold at each one at or above Pt0, and not 1e-3 above the largest.
"""

from __future__ import annotations

import math

import pytest

import combaero as cb

AIR = list(cb.species.dry_air())

# #1406's reproducer: Pt0, Tt0, Tt_exit (0.0089 Tt0), L, D, roughness, model.
ISSUE = (1059942.1003827627, 682.1108743771011, 6.074217273443608, 0.17385079032869755,
         0.025449964660201312, 0.0, "petukhov")  # fmt: skip


def _alt(duct: tuple, P: float, exit_total: bool, Tte: float | None = None):
    Pt0, Tt0, Te, L, D, rough, model = duct
    return cb.fanno_rayleigh_choked_alternative(
        Pt0, Tt0, Te if Tte is None else Tte, AIR, P, exit_total, L, D, rough, model
    )


def _peak(duct: tuple, exit_total: bool) -> float:
    """The largest exit pressure the public march reads over forward fluxes
    it carries subsonically (zeta_min above the kernel's 1e-10 floor), on a
    q = k / 400 grid plus 1 - 4^-j (j to 20), refined on 201 points around
    the largest: an independent sampling of what the flag searches."""
    Pt0, Tt0, Te, L, D, rough, model = duct
    G = cb.fanno_rayleigh_choked_mass_flux(Pt0, Tt0, Te, AIR, L, D, rough, model)

    def p(q: float) -> float:
        m = cb.fanno_rayleigh_march(q * G, Pt0, Tt0, Te, AIR, L, D, rough, model)
        if not m.zeta_min > 1e-10:
            return -math.inf
        return m.Pt_exit if exit_total else m.P_exit

    qs = [k / 400 for k in range(1, 400)] + [1.0 - 4.0**-j for j in range(5, 21)]
    q0 = max(qs, key=p)
    fine = [q0 + (k - 100) * 1e-5 for k in range(201)]
    return max(p(q) for q in [*qs, *fine] if 0.0 < q < 1.0)


@pytest.mark.parametrize("ratio", [1.0, 1.0001, 1.1, 1.2518])
def test_the_issue_duct_flags_forward_flow_above_pt0(ratio: float) -> None:
    """#1406's table: forward roots at P_target 1.0001 (between 0.01 and 0.1
    G*), 1.1 (0.5-0.7 G*) and 1.2518 Pt0 (LSODA: 0.999 G*), static exit. The
    channel flow still returns no flow, and the #1307 fields keep their
    no-drive contract."""
    P = ratio * ISSUE[0]
    alt = _alt(ISSUE, P, False)
    assert alt.pressure_gain
    assert not alt.admissible and alt.G == 0.0 and math.isnan(alt.exit_margin)
    Pt0, Tt0, Te, L, D, rough, model = ISSUE
    flow = cb.fanno_rayleigh_channel_flow(
        Pt0, Tt0, Te, AIR, P, False, L, D, rough, model, 1.0, -1.0, [], False
    )
    assert flow.G == 0.0


@pytest.mark.parametrize("exit_total", [False, True])
def test_the_flag_ends_at_the_peak(exit_total: bool) -> None:
    """Just below the largest exit pressure a forward flux reaches, the flag
    holds; just above it, it does not (the issue duct rises into G*)."""
    pk = _peak(ISSUE, exit_total)
    assert _alt(ISSUE, pk * (1.0 - 1e-6), exit_total).pressure_gain
    assert not _alt(ISSUE, pk * (1.0 + 1e-6), exit_total).pressure_gain


def test_no_regime_with_a_forward_drive_or_without_cooling() -> None:
    """A forward drive is the channel flow's own case; heat and friction only
    lower the total pressure, so Tt_exit >= Tt0 has no forward flow at or
    above Pt0."""
    Pt0 = ISSUE[0]
    assert not _alt(ISSUE, 0.9 * Pt0, False).pressure_gain
    for Te in (ISSUE[1], 1.2 * ISSUE[1]):
        assert not _alt(ISSUE, Pt0, False, Tte=Te).pressure_gain
        assert not _alt(ISSUE, Pt0, True, Tte=Te).pressure_gain


# LSODA exit pressures over Pt0 (static, total) at q G* on four regime ducts:
# interior maxima (V43 near 0.999 G*, V92 near 0.99 G*) and rises into a sonic
# inlet (C49 at 0.40 Tt0, C119). Ducts: (Pt0, Tt0, Tt_exit, L, D, rough, model).
LSODA = {
    "V43": (
        (11577.202409102358, 993.4162879172063, 10.878012579240984, 0.5325603419396585,
         0.013343203847042203, 0.0, "colebrook"),
        [(0.5, 1.0091718288, 1.0097898005), (0.9, 1.0435811400, 1.0455175192),
         (0.99, 1.0542174099, 1.0565368457), (0.999, 1.0544278109, 1.0567891452),
         (0.9999, 1.0543601665, 1.0567259098)],
    ),
    "V92": (
        (23500.42659533859, 1887.666279640331, 93.66096337307985, 0.22709145332582964,
         0.007203928813476075, 0.0, "serghides"),
        [(0.5, 1.0096931023, 1.0124338228), (0.9, 1.0449939132, 1.0535771996),
         (0.99, 1.0460024869, 1.0563794972), (0.999, 1.0453878057, 1.0559607035),
         (0.9999999, 1.0452398434, 1.0558354336)],
    ),
    "C49": (
        (517301.6522175533, 1564.947825970008, 628.8091006041442, 0.012408587209313114,
         0.001504975322445626, 2.1269121798361708e-06, "serghides"),
        [(0.5, 1.0012377907, 1.0237724683), (0.9, 1.0248769085, 1.0965150110),
         (0.99, 1.0417099571, 1.1270844501), (0.9999999, 1.0445458703, 1.1314268642)],
    ),
    "C119": (
        (2092673.294753164, 1303.2426401636023, 251.62076940703503, 0.25838038588201023,
         0.00392052119409561, 9.652371391451415e-08, "colebrook"),
        [(0.9, 1.0021518635, 1.0374194509), (0.99, 1.0055163824, 1.0480688739),
         (0.99999, 1.0055432079, 1.0489603047), (0.9999999, 1.0055427192, 1.0489606996)],
    ),
}  # fmt: skip


@pytest.mark.parametrize("label", sorted(LSODA))
@pytest.mark.parametrize("exit_total", [False, True])
def test_the_flag_follows_lsoda(label: str, exit_total: bool) -> None:
    """At every LSODA exit pressure at or above Pt0 a forward flux reaches it;
    1e-3 above the largest none does. On #1398's and #1396's 181 regime
    ducts this held at all 3017 such points; the 1e-3 check failed on 9 ducts
    below 0.002 Tt0, where the march itself reads up to 8e-3 Pt0 high
    (#1420)."""
    duct, rows = LSODA[label]
    Pt0 = duct[0]
    col = 2 if exit_total else 1
    above = [r[col] for r in rows if r[col] >= 1.0]
    assert above
    for ratio in above:
        assert _alt(duct, ratio * Pt0, exit_total).pressure_gain
    top = max(r[col] for r in rows)
    assert not _alt(duct, 1.001 * top * Pt0, exit_total).pressure_gain


def test_an_interior_maximum_is_found() -> None:
    """#1396's C106, total exit: the exit pressure peaks at 0.68 G* (1.0068
    Pt0) and falls to 0.95 Pt0 at G*. kRayleighPressureGainScan binds here:
    with 2 scan points the flag missed 1e-3 below the peak (4 .. 128 find
    it)."""
    duct = (561430.9993166468, 1220.6303909679814, 121.97029321412946, 0.007857492980340932,
            0.00019946771523507998, 2.178408659014531e-09, "serghides")  # fmt: skip
    pk = _peak(duct, True)
    assert pk > 1.006 * duct[0]
    assert _alt(duct, pk * (1.0 - 1e-3), True).pressure_gain


@pytest.mark.parametrize("exit_total", [False, True])
def test_a_supremum_at_a_sonic_inlet_is_found(exit_total: bool) -> None:
    """#1398's V141 (0.0012 Tt0): the march's exit pressure rises to its
    supremum as G -> G* = G_max, and the reading at G* is the choked state
    (0.018 Pt0). kRayleighPressureGainApproach binds here (up to j = 5 the
    flag missed 1e-3 below the supremum; 6 .. 16 find it) and
    kRayleighPressureGainRefine (10 steps missed 1e-7 below; 20 .. 60 find
    it). The rise itself is the march's error at this cooling: LSODA falls
    past 0.9 G* (#1420). A fix there may move this case off the edge."""
    duct = (339906.99668173067, 1963.6809048349287, 2.319227526087524, 0.016864279896793895,
            0.0004536737207620466, 0.0, "haaland")  # fmt: skip
    pk = _peak(duct, exit_total)
    assert _alt(duct, pk * (1.0 - 1e-3), exit_total).pressure_gain
    assert _alt(duct, pk * (1.0 - 1e-7), exit_total).pressure_gain
