"""#1374: an exit choke's flux is the forward march's own onset.

The choked flux came from the backward exit march, the less accurate of the
two marches that decide the choke: on #1161's cooled static duct 6.05e-9
below LSODA's G*, the forward march's onset 2.5e-9. The forward march stayed
subsonic above G*, and #1372 read a polished root there as the choke at G*.
An exit choke's G* is now the onset itself: the largest flux at which the
forward march (tau's, main's single grid, or their blend) ends subsonic, its
tangents from that march's exit w through the onset (C1 there). Throats keep
the backward march (#1365): forward shooting at a saddle has no C1 indicator.

Two seams come with it, each with its constant:
- kRayleighTauKappaMin: tau's kappa had no floor, and a short weakly cooled
  duct's kappa (0.018 on F1-607) crowded the steps so far toward sonic that
  tau's onset sat 1.35e-6 below LSODA's G* (#1420's clock replaced kappa and
  its floor by kRayleighTauFloor);
- kRayleighExitGate: the exit's forward root is weighted in by g_L = -N(L) L /
  lam_L, so where a throat leaves through the exit (g_L = 0) G* is the
  backward root, continuous with the throat's.
"""

import _fanno_throat_harness as harness
import numpy as np
import pytest
from _fanno_throat_harness import Duct

import combaero as cb

pytestmark = pytest.mark.slow

# #1161's cooled static duct and LSODA's G* (rtol 1e-11, the harness's
# g_star_ref), as measured in #1374.
COOLED_STATIC = Duct(1.0e6, 1200.0, 824.0167669773003, 0.5, 0.006, 0.0, "haaland", label="1161")
G_REF_1161 = 982.15134466

# Weakly cooled exit chokes of #1361's F1 sample (f1_random(1500, seed 1)) and
# their LSODA G*: the two that set kRayleighTauKappaMin's lower edge before
# #1420 removed kappa.
F1_414 = Duct(
    724320.608747337, 1429.6056572211146, 1377.620201854943, 0.11796609164105688,
    0.0035769123742710697, 1e-05, "fixed", 0.034074973851119135, label="F1-414",
)  # fmt: skip
F1_607 = Duct(
    830423.1922772693, 1133.5549273347524, 1129.9002040425569, 0.06738906894543176,
    0.007503939581074692, 0.0, "colebrook", label="F1-607",
)  # fmt: skip


def _zeta(d: Duct, G: float) -> float:
    m = cb.fanno_rayleigh_march(G, d.Pt0, d.Tt0, d.Tte, d.x, d.L, d.D, d.rough, d.model, d.fm)
    return m.zeta_min


def test_the_exit_choke_is_the_forward_onset() -> None:
    """G* is where the forward march stops carrying the flow subsonically:
    zeta_min above kRayleighZetaFloor (1e-10, the level below which every
    unchoked search reads a flux as choked) at G*, not a relative 3e-14 above
    (G*'s log G is located to adjacent doubles). Against LSODA 1.5e-11, the
    backward exit march's 6.05e-9."""
    G = harness.kernel_g_star(COOLED_STATIC)
    assert _zeta(COOLED_STATIC, G) > 1e-10
    assert not _zeta(COOLED_STATIC, G * (1.0 + 3e-14)) > 1e-10
    assert abs(G / G_REF_1161 - 1.0) < 1e-10


@pytest.mark.parametrize(
    ("duct", "G_ref"),
    [(F1_414, 576.7896476965655), (F1_607, 919.9588792772704)],
    ids=["F1-414", "F1-607"],
)
def test_a_weakly_cooled_exit_chokes_at_its_reference_flux(duct: Duct, G_ref: float) -> None:
    """kRayleighTauKappaMin's lower edge. G* against LSODA by floor (F1-414 /
    F1-607): none 1.7e-7 / 9.0e-7, 0.1 6.6e-8 / 1.2e-9, 0.2 1.2e-8 / 1.2e-10,
    0.3 2.6e-9 / 4.6e-11. The backward exit march had 5.8e-9 / 6.1e-10.
    #1420's clock has no kappa; this test now holds kRayleighTauFloor."""
    assert abs(harness.kernel_g_star(duct) / G_ref - 1.0) < 2e-8


def _trough(L: float) -> Duct:
    return Duct(1.2e5, 1000.0, 300.0, L, 5e-4, 2e-5, "haaland", label=f"trough-L{L}")


def test_the_exit_takes_over_from_the_throat_without_a_step() -> None:
    """The trough swept in L across x* = L (0.028226 m): the throat's G* is
    the backward march's, the exit's the forward onset, 4.2e-8 of G above the
    exit's backward root here. Without kRayleighExitGate G* stepped by that
    where the exit took over: the second difference over the step was 1.8e-3
    at L 0.028225 (2.98e-5 elsewhere, and with the gate). With the backward
    marches at 96 cells (#1365) the roots' offset shrinks and the gate-off
    step reads 4.9e-5 (2.9e-5 with it), inside this bound; the gate is bound
    by the handover tangent below and the F3 trough's takeover step."""
    Ls = np.linspace(0.02820, 0.02826, 25)
    G = np.array([harness.kernel_g_star(_trough(float(L))) for L in Ls])
    d2 = np.diff(G, 2) / np.abs(np.diff(G)[:-1])
    assert np.max(np.abs(d2)) < 1e-4


@pytest.mark.parametrize(
    ("L", "bound"), [(0.028227, 1e-8), (0.0283, 1e-8)], ids=["handover", "band"]
)
def test_tangents_inside_the_exit_gate(L: float, bound: float) -> None:
    """The choked tangents against Richardson differences of G*, relative,
    worst of Pt0, Tt0 and Tt_exit. At L 0.028227 (g_L 1e-4) the forward
    onset's own tangent is poor (8e-7) and the gate keeps it out. With the
    backward marches at 96 cells (#1365), by gate width: off 1.6e-4, 1e-4
    1.3e-5, 1e-3 9.0e-8, 3e-3 1.2e-8, 1e-2 3.8e-9, 2e-2 3.1e-9, 1e-1 2.7e-9
    (at 32 cells 3e-3 8.2e-7, 1e-2 1.5e-7, 2e-2 1.0e-7, 1e-1 8.9e-8, the
    backward march's own 8.8e-8). At 0.0283 (gate 0.12) the gate's slope carries the
    roots' offset: without that term dG/dTt0 is 4e-6 of itself off, with W
    taken at G* rather than at its own root 4e-6 as well."""
    t = harness._choked_tangents(_trough(L))
    worst = max(abs(v[0] / v[1] - 1.0) for v in t.values())
    assert worst < bound


def test_the_tangent_where_the_onset_tangent_once_broke() -> None:
    """W's tangent comes from the onset's choked end. At its subsonic end u's
    maximum reaches 1 as sigma -> 0, a double root of the unchoked finish.
    With G* at zeta_min = 0, taken there, it came out on
    test_fanno_sonic_throat_1334's long duct as -3.74 at Tt_exit 576.042 K
    (Richardson -0.64; -1.83 at 508.33 K), and before kRayleighTauKappaMin as
    exactly 0 at 479.896 K, where the finish's discriminant fell below zero
    and left a stale end. With G* at kRayleighZetaFloor, its point lies
    1e-10 / (dzeta/d ln G) below that root (3e-12 of G here) and passes this
    test too: the test no longer tells the two apart. It stays as the
    tangent's check at the point that broke."""
    T = 595.0 - 14 * (595.0 - 270.0) / 240.0
    r = cb.fanno_rayleigh_channel_flow(
        5e5, 600.0, T, list(cb.species.dry_air()), 1e3, True, 1.0, 0.02, 1e-5, "haaland",
        1.0, -1.0, [], True,
    )  # fmt: skip
    assert r.choked
    d = Duct(5e5, 600.0, T, 1.0, 0.02, 1e-5, "haaland", label="long")
    ref, spread = harness.resolved(lambda v: harness.kernel_g_star(d, Tte=v), T)
    assert r.dG_dTt_exit == pytest.approx(ref, rel=1e-6 + 2 * spread / abs(ref))


def test_a_frictionless_heated_exit_choke_has_finite_tangents() -> None:
    """f_multiplier 0 (a pure Rayleigh duct, heated 600 -> 900 K): the exit
    gate's g_L = -N(L) L / lam_L divided by lam_L = 0, and every tangent came
    out NaN (review of #1378; main 0.00119, 0.159, -0.447 in Pt0, Tt0,
    Tt_exit). They match Richardson differences of G*."""
    d = Duct(5e5, 600.0, 900.0, 0.1, 0.02, 0.0, "haaland", 0.0, label="rayleigh")
    r = harness.kernel_flow(d, 1e3, False)
    assert r.choked
    for an, name in ((r.dG_dPt0, "Pt0"), (r.dG_dTt0, "Tt0"), (r.dG_dTt_exit, "Tte")):
        ref, spread = harness.resolved(
            lambda v, n=name: harness.kernel_g_star(d, **{n: v}), getattr(d, name)
        )
        assert an == pytest.approx(ref, rel=1e-7 + 2 * spread / abs(ref)), name
