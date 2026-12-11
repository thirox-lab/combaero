"""fanno_rayleigh: the near-choke march on ducts cooled to a few per cent of Tt0 (#1396).

The march that takes over near the choke (#1372) spaced its steps almost evenly
in x away from the sonic line. At the cold end one step spanned up to a quarter
of the local temperature, and the exit pressure was up to 8e-3 of Pt0 off. Its
clock now follows the temperature too.
"""

from __future__ import annotations

import math

import _fanno_throat_harness as harness
import pytest

import combaero as cb

# Dry air. The issue's duct, cooled to 0.031 Tt0, chokes at a sonic inlet; the
# other, to 0.033, at a throat a quarter of the way in.
ISSUE = harness.Duct(
    2974307.2517967536, 1488.2432627318808, 46.077913575456606, 0.024356540997679605,
    0.0009331092310070782, 0.0, "serghides", 1.0, label="issue",
)  # fmt: skip
LONG = harness.Duct(
    595012.478938972, 933.8594615680943, 30.770952586451287, 2.6745424869870127,
    0.008081613643405748, 0.0, "colebrook", 1.0, label="long",
)  # fmt: skip


@pytest.mark.parametrize(
    ("duct", "frac", "bound"),
    [(ISSUE, 0.5, 1e-6), (ISSUE, 0.9, 1e-5), (LONG, 0.5, 1e-6), (LONG, 0.9, 1e-5)],
    ids=["issue-0.5", "issue-0.9", "long-0.5", "long-0.9"],
)
def test_exit_pressure_of_a_deeply_cooled_duct(
    duct: harness.Duct, frac: float, bound: float
) -> None:
    """At a fraction of the choke flux, against LSODA (rtol 1e-11), over Pt0."""
    d = duct
    G = frac * harness.kernel_g_star(d)
    m = cb.fanno_rayleigh_march(G, d.Pt0, d.Tt0, d.Tte, d.x, d.L, d.D, d.rough, d.model, d.fm)
    assert abs(m.P_exit - harness.exit_pressure_ref(d, G, False)) < bound * d.Pt0


def test_the_tangents_follow_the_clock() -> None:
    """dG/d(P, Pt0, Tt0, Tt_exit) through the temperature term, against
    Richardson differences, at a drive that gives about 0.8 of the choke flux
    (on the long duct: cooling raises the issue's P_exit above Pt0)."""
    d = LONG
    G = 0.8 * harness.kernel_g_star(d)
    P = cb.fanno_rayleigh_march(
        G, d.Pt0, d.Tt0, d.Tte, d.x, d.L, d.D, d.rough, d.model, d.fm
    ).P_exit
    r = harness.kernel_flow(d, P, False)
    assert not r.choked
    checks = [
        (r.dG_dP_target, lambda v: harness.kernel_flow(d, v, False, False).G, P),
        (r.dG_dPt0, lambda v: harness.kernel_flow(d, P, False, False, Pt0=v).G, d.Pt0),
        (r.dG_dTt0, lambda v: harness.kernel_flow(d, P, False, False, Tt0=v).G, d.Tt0),
        (r.dG_dTt_exit, lambda v: harness.kernel_flow(d, P, False, False, Tte=v).G, d.Tte),
    ]
    for an, f, x in checks:
        ref, spread = harness.resolved(f, x)
        assert an == pytest.approx(ref, rel=1e-6 + 2 * spread / abs(ref))


@pytest.mark.parametrize(
    ("duct", "frac"),
    [
        (harness.Duct(1e5, 1800.0, 14.0, 0.1, 0.002, 0.0, "haaland", 1.0, label="14K"), 0.3),
        (harness.Duct(3e5, 2000.0, 5.0, 0.5, 0.005, 0.0, "haaland", 1.0, label="5K"), 0.1),
        (harness.Duct(1e5, 1800.0, 4.0, 0.1, 0.002, 0.0, "haaland", 1.0, label="4K"), 0.8),
        (harness.Duct(1e5, 1800.0, 6.0, 0.1, 0.002, 0.0, "haaland", 1.0, label="6K"), 0.9),
    ],
    ids=["14K", "5K", "4K", "6K"],
)
def test_a_choked_exit_below_one_percent(duct: harness.Duct, frac: float) -> None:
    """Next to a throat's choke the march ends up to 3 % short of so cold an
    exit. One step over the rest probed past Tt = 0 and raised (14K, 5K); once
    held at the overshoot limit it gave a wrong unchoked root, and its tangent
    pass divided 0 by 0 (4K, 6K). The rest is now marched in shorter steps."""
    g_ref, _ = harness.g_star_ref(duct)
    assert harness.kernel_g_star(duct) == pytest.approx(g_ref, rel=1e-6)
    r = harness.kernel_flow(duct, frac * duct.Pt0, False)
    assert r.choked
    assert pytest.approx(g_ref, rel=1e-6) == r.G
    assert all(math.isfinite(v) for v in (r.dG_dP_target, r.dG_dPt0, r.dG_dTt0, r.dG_dTt_exit))


# Dry air cooled to 0.00126 Tt0: near its throat's choke the march stops at the
# overshoot edge, 1e-5 short of the exit, and is carried on (tau_carry).
CARRIED = harness.Duct(
    1811046.1913630846, 1999.9632138358534, 2.51762479667067, 0.5541656370410257,
    0.0018874293586516834, 0.0, "petukhov", 1.0, label="carried",
)  # fmt: skip


@pytest.mark.parametrize("P", [795000.0, 795400.0])
def test_the_tangents_of_a_carried_root(P: float) -> None:
    """Holding T fixed on a carried end gave dG/dP 100-1000x too small and
    dG/dTt_exit of the wrong sign (review round 3); T's tangent comes from the
    edge it stops at, and the replay no longer holds its stages at the edge."""
    d = CARRIED
    r = harness.kernel_flow(d, P, False)
    assert not r.choked
    checks = [
        (r.dG_dP_target, lambda v: harness.kernel_flow(d, v, False, False).G, P),
        (r.dG_dTt_exit, lambda v: harness.kernel_flow(d, P, False, False, Tte=v).G, d.Tte),
    ]
    for an, f, x in checks:
        ref, spread = harness.resolved(f, x)
        assert an == pytest.approx(ref, rel=1e-4 + 2 * spread / abs(ref))
