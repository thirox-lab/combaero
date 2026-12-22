"""fanno_rayleigh: the near-choke march's clock is arc length along the trajectory (#1420, #1442).

The march's 128 fixed RK4 steps in tau were spaced by q = theta / (sqrt(2) (p +
kappa)), kappa a closed form of the duct's ends whose cooling term grows as
(Tt0 - Tt_exit) / Tt_exit. Where kappa >> sigma the steps went as dx ~ sigma
over the whole duct:
- #1420: #1398's V141, cooled to 0.0012 Tt0, read its exit pressure up to
  8.4e-3 Pt0 high next to G* (kappa 512);
- #1442: a throat duct at 0.136 Tt0 read it up to 1.6 Pa high next to G*, and
  stepped by 1.3 Pa where the end condition u_N(T) = 1 gained a second root
  (kappa 6.0).

The clock is now q = 1 / sqrt((sigma / theta)^2 + (F / (S s))^2 + K^2),
F = L dw/dx, s = sqrt(sigma^2 + K^2) (kRayleighTauSigmaScale S,
kRayleighTauFloor K, kRayleighTauHeat in theta). These tests pin the plateaus
of all three constants (scans in src/fanno_mach.cpp, at kRayleighTauSteps):
- V141 within 2e-6 Pt0 fails at H 0.1 (2.8e-6) and H 1.5 (8.4e-6);
- #1442 within 0.1 Pa with no jump above 0.05 Pa fails at S 2 (0.16 Pa) and
  at K 0.05 (0.38 Pa) and K 1 (0.105 Pa, jump 0.057 Pa);
- R11-111 within 5 Pa fails at S 30 (6.2 Pa; the error grows about as S^2);
  F1-91's G* within 1e-6 fails at S 300 (2.2e-6). An absolute F term (F / S,
  S 1000: #1523's first head) put F1-91 8.2e-6 off and stepped R11-111's exit
  pressure by 299 Pa.

References: LSODA at rtol 1e-11 (the harness's exit_pressure_ref).
"""

from __future__ import annotations

import pytest

import combaero as cb

AIR = list(cb.species.dry_air())

# #1398's V141: dry air, Tt_exit 0.0012 Tt0; G* is LSODA's (a sonic inlet).
V141 = {
    "Pt0": 339906.99668173067, "Tt0": 1963.6809048349287, "Tte": 2.319227526087524,
    "L": 0.016864279896793895, "D": 0.0004536737207620466, "rough": 0.0, "model": "haaland", "fm": 1.0,
}  # fmt: skip
V141_G_STAR = 302.24963053932646
V141_P_EXIT = [  # q = G / G*, exit static pressure [Pa]
    (0.9, 356497.8214635136),
    (0.99, 355397.5500353469),
    (0.999, 354679.28745984734),
    (0.9999, 354571.5516908846),
]

# #1442's throat duct (x*/L 0.90, 0.136 Tt0); G* is the kernel's, 7.6e-9 below
# LSODA's.
T1442 = {
    "Pt0": 23366.90613553855, "Tt0": 1778.2258826116008, "Tte": 241.5767222944542,
    "L": 0.10681790965550944, "D": 0.0015792751949144015, "rough": 0.0, "model": "colebrook",
    "fm": 1.25185719314934,
}  # fmt: skip
T1442_G_STAR = 10.261791176345726
T1442_P_EXIT = [  # eps = 1 - G / G* (1e-5 .. 1e-9, 10 per decade), exit static pressure [Pa]
    (1e-05, 3796.714234815101),
    (7.943e-06, 3793.423497859243),
    (6.31e-06, 3790.608855341091),
    (5.012e-06, 3788.2021059765),
    (3.981e-06, 3786.144420618303),
    (3.162e-06, 3784.3856349647217),
    (2.512e-06, 3782.8826166817607),
    (1.995e-06, 3781.598227375211),
    (1.585e-06, 3780.5009745135385),
    (1.259e-06, 3779.5637461853694),
    (1e-06, 3778.7633231217424),
    (7.943e-07, 3778.079879405509),
    (6.31e-07, 3777.4964209949167),
    (5.012e-07, 3776.9983616621694),
    (3.981e-07, 3776.5735310601863),
    (3.162e-07, 3776.2110492497545),
    (2.512e-07, 3775.9019693600644),
    (1.995e-07, 3775.6383984645777),
    (1.585e-07, 3775.4141455637646),
    (1.259e-07, 3775.2231337901744),
    (1e-07, 3775.0606715914296),
    (7.943e-08, 3774.922506791871),
    (6.31e-08, 3774.8052820218613),
    (5.012e-08, 3774.7062203289215),
    (3.981e-08, 3774.6220094630903),
    (3.162e-08, 3774.5512214439505),
    (2.512e-08, 3774.491420952828),
    (1.995e-08, 3774.4415833075955),
    (1.585e-08, 3774.3993149692546),
    (1.259e-08, 3774.3642733891625),
    (1e-08, 3774.3355412871942),
    (7.943e-09, 3774.311268547734),
    (6.31e-09, 3774.2913163966987),
    (5.012e-09, 3774.27535048626),
    (3.981e-09, 3774.261778519102),
    (3.162e-09, 3774.2508114995703),
    (2.512e-09, 3774.2422559379393),
    (1.995e-09, 3774.2348715443886),
    (1.585e-09, 3774.2291283309187),
    (1.259e-09, 3774.224512244646),
    (1e-09, 3774.2212185021845),
]


def _p_exit(duct: dict, G: float) -> float:
    m = cb.fanno_rayleigh_march(
        G, duct["Pt0"], duct["Tt0"], duct["Tte"], AIR, duct["L"], duct["D"],
        duct["rough"], duct["model"], duct["fm"],
    )  # fmt: skip
    return m.P_exit


@pytest.mark.parametrize(("q", "P_ref"), V141_P_EXIT)
def test_a_duct_cooled_to_a_thousandth_meets_lsoda_next_to_its_choke(
    q: float, P_ref: float
) -> None:
    """#1420: 1.1e-3, 3.9e-3, 6.8e-3, 8.4e-3 Pt0 high with kappa's clock; now
    5.6e-7 at most."""
    err = (_p_exit(V141, q * V141_G_STAR) - P_ref) / V141["Pt0"]
    assert abs(err) < 2e-6


def test_a_throat_ducts_exit_pressure_is_continuous_next_to_its_choke() -> None:
    """#1442: 0.5 to 1.6 Pa high with kappa's clock, and a 1.3 Pa step between
    eps 2e-7 and 1.5e-7; now within 0.034 Pa, no jump above 0.009 Pa."""
    errs = [_p_exit(T1442, (1.0 - e) * T1442_G_STAR) - P_ref for e, P_ref in T1442_P_EXIT]
    assert max(abs(x) for x in errs) < 0.1, errs
    assert max(abs(b - a) for a, b in zip(errs, errs[1:], strict=False)) < 0.05, errs


# #1360's F1-91 (f1_random(1500, seed 1)): a long (L/D 486), moderately cooled
# (0.57 Tt0) friction duct that chokes at its exit; G* is LSODA's.
F1_91 = {
    "Pt0": 1318812.3547492542, "Tt0": 819.1505431904989, "Tte": 466.66919548125054,
    "L": 3.9710138612373975, "D": 0.008163823278056233, "rough": 1e-05, "model": "fixed",
    "fm": 0.04868096375058986,
}  # fmt: skip
F1_91_G_STAR = 590.0094461078135


def test_a_long_moderately_cooled_exit_choke_meets_lsoda() -> None:
    """#1523 review round 1: with sigma's speed bounded in absolute terms
    (S 1000) the march ran short at a long duct's choking exit, G* -8.2e-6 off
    (main 6e-10); now 1.7e-8."""
    d = F1_91
    G = cb.fanno_rayleigh_choked_mass_flux(
        d["Pt0"], d["Tt0"], d["Tte"], AIR, d["L"], d["D"], d["rough"], d["model"], d["fm"]
    )
    assert abs(G / F1_91_G_STAR - 1.0) < 1e-6


# #1523 review's R11-111: L/D 1407, 0.50 Tt0, exit choke; G* 251.9058.
R11_111 = {
    "Pt0": 812493.5327834869, "Tt0": 1028.4483362784192, "Tte": 512.8581107969596,
    "L": 2.0328813022659045, "D": 0.0014447991330962147, "rough": 0.0, "model": "colebrook",
    "fm": 1.0,
}  # fmt: skip
R11_111_P_EXIT = [  # G [kg/(m2 s)], LSODA exit static pressure [Pa]
    (251.90165248110563, 78565.04374611234),
    (251.90165122159195, 78565.59547329161),
]


def test_a_long_cooled_ducts_exit_pressure_and_flow_are_smooth_next_to_its_choke() -> None:
    """#1523 review round 1: P_exit stepped by 299 Pa between these two
    fluxes, 1800 Pa below LSODA, and the channel solve's dG/dP_target
    alternated in sign over 76775-77075 Pa. Now within 0.7 Pa of LSODA, and
    dG/dP_target is negative throughout."""
    d = R11_111
    for G, P_ref in R11_111_P_EXIT:
        assert abs(_p_exit(d, G) - P_ref) < 5.0
    for P in (76775.0 + 10.0 * k for k in range(31)):
        f = cb.fanno_rayleigh_channel_flow(
            d["Pt0"], d["Tt0"], d["Tte"], AIR, P, False, d["L"], d["D"], d["rough"],
            d["model"], d["fm"], -1.0, [], True,
        )  # fmt: skip
        assert not f.choked
        assert f.dG_dP_target < 0.0, (P, f.dG_dP_target)
