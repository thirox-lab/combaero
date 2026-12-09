"""The Fanno-Rayleigh march at vanishing flow (#1348, #1205, #1373).

At G -> 0 the flow is at rest, P = Pt0, and the needed drive Pt0 - P_exit
must vanish with G. The w march's RK4 left a G-independent relative error
in w at strong heating or cooling (its zero-flow part, a rational function
of x, over 32 graded steps), which the exit relation turned into a constant
drive: F1-1051 +1.6e-7 Pt0, F1-441 -5.2e-7, #1205's cooled ducts up to
2e-6. The forward marches now carry v = w - w0(x), w0 the zero-flow
trajectory, exactly (zero_flow_w in src/fanno_mach.cpp).
"""

from __future__ import annotations

import _fanno_throat_harness as harness
import numpy as np
import pytest

import combaero as cb

AIR = list(cb.species.dry_air())

# #1348's two F1 ducts (static exit), from #1361's F1 sample.
F1_1051 = harness.Duct(
    1719411.2135508652, 1398.697585687374, 594.79827528193, 0.6384677431447492,
    0.01653928099750576, 0.0, "fixed", 0.028294233166328602, label="F1-1051",
)  # fmt: skip
F1_441 = harness.Duct(
    182705.58965863756, 1193.2507397008749, 450.888443116072, 3.763654561421158,
    0.033790312409177514, 0.0, "serghides", 1.0, label="F1-441",
)  # fmt: skip
# #1373's duct: air cooled 1500 -> 30 K, laminar at these drives.
COLD_1373 = harness.Duct(5e5, 1500.0, 30.0, 0.5, 0.01, 1e-5, "haaland", 1.0, label="1373")


def _march(d: harness.Duct, G: float) -> cb.FannoRayleighMarch:
    return cb.fanno_rayleigh_march(G, d.Pt0, d.Tt0, d.Tte, d.x, d.L, d.D, d.rough, d.model, d.fm)


@pytest.mark.parametrize("duct", [F1_1051, F1_441], ids=["F1-1051", "F1-441"])
@pytest.mark.parametrize("frac", [1e-4, 1e-3, 1e-2])
def test_the_needed_drive_vanishes_with_the_flow(duct: harness.Duct, frac: float) -> None:
    """The exit pressure against LSODA's (rtol 1e-11) at the same flux, as a
    fraction of Pt0: 3e-11 .. 9e-11 now, +1.55e-7 and -5.19e-7 at every one
    of these fluxes before (a constant, so a drive offset)."""
    G = frac * harness.kernel_g_star(duct)
    ref = harness.exit_pressure_ref(duct, G, False)
    assert abs(_march(duct, G).P_exit - ref) < 1e-9 * duct.Pt0


def test_a_laminar_duct_needs_a_drive_linear_in_the_flow() -> None:
    """On #1373's duct (cooled 1500 -> 30 K) the needed drive at low flux is
    laminar friction, linear in G: drive / G 2.958678 and 2.958664 at G
    1e-5 and 1e-4 (the 5e-6 between them is inertia's G^2 term). The old
    march's offset (+1.79 Pa, 3.6e-6 Pt0) made it 1.8e5 and 1.8e4. LSODA's
    own floor here is ~1.6e-4 Pa (its drive / G swings from -12.9 to 1.38
    over the same fluxes), so the kernel is checked against the limit."""
    k = [(COLD_1373.Pt0 - _march(COLD_1373, G).P_exit) / G for G in (1e-5, 1e-4)]
    assert abs(k[0] / k[1] - 1.0) < 2e-5


@pytest.mark.parametrize(("drive", "G_ref"), [(2.0, 0.755803), (10.0, 14.4953)])
def test_the_1373_roots_meet_the_reference(drive: float, G_ref: float) -> None:
    """The unchoked roots against LSODA's: 1e-4 and 5.5e-5 relative now (the
    reference's own ~1.6e-4 Pa floor). The old march's 1.79 Pa offset left
    0.0704 and 13.34 (-91 % and -8 %, #1373's 190x jump between them)."""
    d = COLD_1373
    r = harness.kernel_flow(d, d.Pt0 - drive, False)
    assert not r.choked
    assert pytest.approx(G_ref, rel=2e-4) == r.G


def test_1373s_small_drives_solve() -> None:
    """#1373: below the old march's 1.79 Pa offset the excess was negative
    at every small flux, the cold scan probed toward G = 0, and static_T
    threw on a NaN (drives 1e-3 .. 1.5 Pa). Below the 1 Pa drive floor
    (kFannoFlowDriveFloor) the flux is the low-Mach closure's, at 1e-3 Pa
    the laminar limit drive / 2.958678; from the floor up each root meets
    its drive (to the march's round-off, ~1e-14 Pt0, #1324); the flux rises
    with the drive throughout."""
    d = COLD_1373
    G = []
    for drive in (1e-3, 0.5, 1.0, 1.5):
        r = harness.kernel_flow(d, d.Pt0 - drive, False)
        assert not r.choked
        if drive >= 1.0:
            assert d.Pt0 - _march(d, r.G).P_exit == pytest.approx(drive, abs=1e-7)
        G.append(r.G)
    assert all(a < b for a, b in zip(G, G[1:], strict=False))
    assert pytest.approx(1e-3 / 2.958678, rel=1e-4) == G[0]


def test_1205s_rsweep_duct_reads_choked_without_throwing() -> None:
    """#1205's follow-up: rsweep duct (2, 800), cooled 1377.3 -> 455.5 K at
    3.36 MPa, colebrook, static exit. Its needed drive peaks at 0.028 Pa, so a drive of
    1.4695 Pa chokes it. The old march's zero-flow offset (1.51 Pa) made the
    excess negative at every small flux; the cold scan then probed toward
    G = 0 and static_T threw on a NaN."""
    d = harness.Duct(
        3362476.849483879, 1377.3327696861377, 455.54818828670005, 0.2862078427358203,
        0.025248857680696197, 8.326036974648397e-07, "colebrook", 1.0, label="rsweep-2-800",
    )  # fmt: skip
    r = harness.kernel_flow(d, d.Pt0 - 1.4695, False, False)
    assert r.choked
    assert d.Pt0 - _march(d, 1e-9 * r.G).P_exit < 1e-3


@pytest.mark.parametrize("duct", [F1_1051, F1_441], ids=["F1-1051", "F1-441"])
def test_low_drive_tangents_carry_the_zero_flow_trajectory(duct: harness.Duct) -> None:
    """At a drive of 1e-4 Pt0 the march's w is ~1/M^2, almost all w0, so the
    Dual4 and composition passes' tangents of w0 carry the root's tangents.
    Against Richardson differences, allowance 1e-6 plus twice their spread
    (the harness's TANGENT_REL)."""
    P = duct.Pt0 * (1.0 - 1e-4)
    Y = np.array(cb.mole_to_mass(duct.x))
    names = [cb.species_name(k) for k in range(cb.num_species())]
    v = np.zeros(len(Y))
    v[names.index("O2")], v[names.index("N2")] = 1.0, -1.0
    r = cb.fanno_rayleigh_channel_flow(
        duct.Pt0, duct.Tt0, duct.Tte, duct.x, P, False, duct.L, duct.D, duct.rough, duct.model,
        duct.fm, -1.0, [list(v)], True,
    )  # fmt: skip
    assert not r.choked

    def G(**kw: float) -> float:
        a = {"Pt0": duct.Pt0, "Tt0": duct.Tt0, "Tte": duct.Tte, "P": P, "X": duct.x} | kw
        return cb.fanno_rayleigh_channel_flow(
            a["Pt0"], a["Tt0"], a["Tte"], a["X"], a["P"], False, duct.L, duct.D, duct.rough,
            duct.model, duct.fm, -1.0, [], False,
        ).G  # fmt: skip

    checks = [
        (r.dG_dP_target, lambda x: G(P=x), P),
        (r.dG_dPt0, lambda x: G(Pt0=x, P=P), duct.Pt0),
        (r.dG_dTt0, lambda x: G(Tt0=x), duct.Tt0),
        (r.dG_dTt_exit, lambda x: G(Tte=x), duct.Tte),
    ]
    for an, f, x in checks:
        ref, spread = harness.resolved(f, x)
        assert an == pytest.approx(ref, rel=1e-6 + 2 * spread / abs(ref))
    comp = [harness.richardson(lambda s: G(X=list(cb.mass_to_mole(list(Y + s * v)))), 0.0, h)
            for h in (1e-4, 3e-5, 1e-5)]  # fmt: skip
    spread = abs(comp[0] - comp[2])
    assert r.dG_ddir[0] == pytest.approx(comp[1], rel=1e-6 + 2 * spread / abs(comp[1]))
