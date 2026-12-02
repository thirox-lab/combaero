"""Slow tier of the Fanno-Rayleigh choke harness (#1334, design v2, section D).

Each case is checked against an independent LSODA integration of the kernel's
own dw/dx (``_fanno_throat_harness``): G* against the bisected edge of
feasibility, tangents against Richardson differences of the kernel, no throws,
and no jump at the onset of choking. Tt_exit sweeps check that each step of
G* is the trapezoid of its slope.

Every case passes on #1334's kernel but one: the stretch of Tt_exit where N's
interior bump vanishes and the binding sonic point hands over from the rise to
the exit (design v2's open case), a strict xfail with its measured size. The
classes' docstrings keep what main (8e722d82) failed. One class per family:
``--dist loadscope`` then spreads the families over the slow tier's workers.
"""

from __future__ import annotations

from dataclasses import replace

import _fanno_throat_harness as h
import pytest
from _fanno_throat_harness import AIR, Case, Duct, mixture

pytestmark = pytest.mark.slow

ARGON = mixture("AR")


def _open(reason: str) -> pytest.MarkDecorator:
    return pytest.mark.xfail(strict=True, reason=f"open (#1334, design v2 A): {reason}")


def _check(case: Case) -> None:
    row = case.run()
    assert h.failures(row) == []


def _check_sweep(duct: Duct, values: list[float]) -> None:
    assert h.sweep_failures(h.sweep_tte(duct, values)) == []


def _param(case: Case | Duct) -> object:
    c = case if isinstance(case, Case) else Case(case)
    label = c.duct.label if c.P is None else f"{c.duct.label}@P{c.P:.7g}"
    return pytest.param(c, id=label)


# --- the reference ------------------------------------------------------------


@pytest.mark.parametrize(
    ("duct", "G_ref"),
    [
        (replace(h.BLEND, Tte=620.5), 644.00545341),
        (h.MPM_22MM, 31.54047111),
        (h.LOBE_AT_GE, 157.69719774),
        (h.f4_ends()[1], 166.56018077),
    ],
    ids=["blend-620.5", "mpm-2.2mm", "lobe-at-Ge", "plus-minus-plus"],
)
def test_the_reference_meets_the_reviewers_integrations(duct: Duct, G_ref: float) -> None:
    """The reference reproduces the LSODA values #1360's reviews measured
    with their own integrations of the kernel's dw/dx, to their 8 digits."""
    assert h.g_star_ref(duct)[0] == pytest.approx(G_ref, rel=1e-9)


def test_the_reference_brackets_the_round_1_duct() -> None:
    """Review round 1 put the - + - duct's threshold between 645.640 and 645.645."""
    assert 645.640 < h.g_star_ref(h.BLEND)[0] < 645.645


def test_the_reference_fails_on_the_near_sonic_stretch() -> None:
    """At 626 K N has no rise left on the blend duct (its interior maximum is
    -0.72 at G*), so the exit binds; yet a trajectory just above G* goes sonic
    inside, on the near-sonic stretch, not at the exit. The reference's x_s
    therefore names where G* + 0 fails, not which candidate binds."""
    assert h.g_star_ref(replace(h.BLEND, Tte=626.0))[1] < 0.7
    assert h.g_star_ref(replace(h.BLEND, Tte=630.0))[1] > 0.999


def test_the_reference_is_converged_in_its_tolerance() -> None:
    """Tightening LSODA's rtol by 100 moves no G* beyond the bisection's width."""
    a = h.g_star_ref(h.LOBE_AT_GE)[0]
    rtol, h.RTOL = h.RTOL, 1e-13
    try:
        b = h.g_star_ref(h.LOBE_AT_GE)[0]
    finally:
        h.RTOL = rtol
    assert abs(a / b - 1.0) <= 2.0 * h.G_BRACKET_REL


# --- F2: sonic lines that change sign more than once --------------------------


class TestF2MultipleCrossings:
    """Blend micro-ducts (review round 2's search) and #1360's reproducers."""

    @pytest.mark.parametrize(
        "case",
        [
            _param(h.BLEND),
            _param(replace(h.BLEND, Tte=620.5, label="blend-620.5")),
            _param(replace(h.BLEND, Tte=623.0, label="blend-623")),
            _param(replace(h.BLEND, Tte=601.5, label="blend-601.5")),
            _param(h.MPM_22MM),
            _param(h.LOBE_AT_GE),
            # From f2_blend(seed 2): 4 of 2000 draws change sign twice or more.
            _param(Duct(349821.0362342511, 940.4328017606676, 655.7873318518576, 0.0019127426620424738,
                        0.00017657845247514813, 6.6462580331974255e-06, "colebrook", 1.039595186620415,
                        label="F2-321:+-+")),
            _param(Duct(37805.99729242085, 739.7863044747303, 395.16167167219976, 0.0267354812273004,
                        0.0010424006025434277, 2.7975438588732287e-05, "haaland", 0.9337249067136459,
                        label="F2-1246:-+-+")),
            _param(Duct(839260.6260114397, 986.8181488545437, 733.8249350850391, 0.000811005834761153,
                        6.816256838672248e-05, 2.9193685084957985e-06, "haaland", 0.9904423198039063,
                        label="F2-1275:-+-")),
            _param(Duct(121412.86460362209, 1127.7013093235125, 537.7158031948137, 0.01464666787728995,
                        0.0005746934373922774, 1.8701860867280347e-05, "colebrook", 0.9264321925059672,
                        label="F2-1346:+-+")),
        ],
    )  # fmt: skip
    def test_case(self, case: Case) -> None:
        _check(case)


# --- F3: the laminar-trough - + duct (Gemini's bug 4) -------------------------


class TestF3Trough:
    """G* on main jumps by 9e-5 between L 0.01606 and 0.01607 m, and is
    2.6e-5 .. 7.4e-5 off across the whole sweep in L. Its tangents and onset
    were not checked there (main's G* sawtoothed); they are now."""

    @pytest.mark.parametrize(
        "case",
        [
            _param(Case(replace(h.TROUGH, L=L, label=f"trough-L{L}")))
            for L in (0.01606, 0.01607, 0.01624)
        ],
    )  # fmt: skip
    def test_case(self, case: Case) -> None:
        _check(case)

    def test_sweep_in_tt_exit(self) -> None:
        _check_sweep(*h.TROUGH_SWEEP)

    @pytest.mark.parametrize(
        "case",
        [
            # A + - pair near the inlet exists below G_max only; the rise at
            # x/L 0.68 is invalid there.
            _param(Case(replace(h.TROUGH, Tte=298.7, label="trough-Tte298.7"))),
            # The same, 1e-4 up in Pt0: the binding rise (x/L 0.11) is just
            # born at G* and moves 1.2e-3 L across the bracket, and a widened
            # bracket reaches G_max, where the forward march fails. G* only:
            # at 298.6985 K an RK stage of the throat's backward march crosses
            # w = 0, where dw/dx has its sqrt(w) corner, and the slope bends
            # within 1 mK; Richardson's steps cross it.
            _param(
                Case(
                    replace(h.TROUGH, Tte=298.7, Pt0=120012.0, label="trough-Tte298.7-Pt0+1e-4"),
                    tangents=False,
                )
            ),
            # A rise leaving the duct through x = L as G falls, the exit then
            # binding; another rise further down must not continue its branch.
            _param(Case(replace(h.TROUGH, Tte=424.95, label="trough-Tte424.95"))),
            _param(Case(replace(h.TROUGH, Tte=425.0, label="trough-Tte425.0"))),
            _param(Case(replace(h.TROUGH, L=0.0283, label="trough-L0.0283"))),
            _param(Case(replace(h.TROUGH, L=0.02835, label="trough-L0.02835"))),
        ],
    )  # fmt: skip
    def test_hand_over(self, case: Case) -> None:
        """#1362 review round 2: the kernel returned G_max (+2.1e-4 and
        +2.35e-2) or a root on another rise's branch (-0.11, -0.26) here; main
        was within 2e-8. The bracket's first build returned G_max (+2.1e-4)
        at Pt0 120012 Pa."""
        _check(case)

    @pytest.mark.parametrize(
        ("duct", "Tte"),
        [
            (h.TROUGH, 298.866),
            (replace(h.TROUGH, Pt0=120012.0), 298.766),
            (h.BLEND, 625.556),
        ],
        ids=["trough-298.866", "trough-Pt0+1e-4-298.766", "blend-625.556"],
    )  # fmt: skip
    def test_a_rise_dying_inside_the_bracket(self, duct: Duct, Tte: float) -> None:
        """The binding rise's bump dies between G* and the bracket's upper end.
        Skipped, G* fell to the forward edge: 2.6e-7, 5.4e-7 and 5.5e-7 off,
        within the harness's 2e-6 bound (#1362's fresh review). Elsewhere these
        ducts sit at 4e-9 (trough) and 6e-8 (blend)."""
        d = replace(duct, Tte=Tte)
        ref, _ = h.g_star_ref(d)
        assert abs(h.kernel_g_star(d) - ref) / ref < 1e-7

    def test_no_step_where_the_exit_takes_over(self) -> None:
        """At Tt_exit 424.9125 K the throat's rise leaves through x = L and
        the exit binds. Without the throat grid's fade into the exit's, G*
        stepped by 1.7e-6 there (#1362 review round 2); a smooth G* leaves
        about 1e-10 per 1e-3 K step."""
        T = [424.905 + 1e-3 * k for k in range(16)]
        rows = [h.kernel_flow(h.TROUGH, 120.0, False, Tte=t) for t in T]
        miss = [
            abs(b.G - a.G - 0.5 * (a.dG_dTt_exit + b.dG_dTt_exit) * (t1 - t0))
            for a, b, t0, t1 in zip(rows, rows[1:], T, T[1:], strict=False)
        ]
        assert all(r.choked for r in rows)
        assert max(miss) < 1e-8


# --- F4: the ends of the sonic line --------------------------------------------


class TestF4Ends:
    """+ - and + - + sonic lines, frictionless and near-adiabatic ducts."""

    @pytest.mark.parametrize(
        "case",
        [
            _param(h.f4_ends()[0]),
            _param(h.f4_ends()[1]),
            _param(Case(h.NEAR_FRICTIONLESS, tangents=False)),
            _param(Case(h.FRICTIONLESS_NEAR_ADIABATIC, tangents=False)),
            _param(h.f4_ends()[4]),
        ],
    )  # fmt: skip
    def test_case(self, case: Case) -> None:
        _check(case)


# --- F5: where a candidate's sonic point appears or vanishes ------------------


class TestF5Sweeps:
    """The blend duct across Tt_exit (``F5_*_SWEEP``) and hotcold's old rootless
    band. Main took an exit candidate from about 624 K whose own march crosses
    the sonic line, its G* within 5e-7 but its slope up to 28 % off; its exit
    chokes along the near-sonic stretch rippled by up to 1e-2 of the step."""

    def test_blend_where_the_throat_binds(self) -> None:
        _check_sweep(*h.F5_THROAT_SWEEP)

    @_open(
        "trapezoid residue up to 5.7e-4 of the step where N's bump vanishes; G* continuous, within 6.2e-8"
    )
    def test_blend_where_the_bump_vanishes(self) -> None:
        _check_sweep(*h.F5_HANDOVER_SWEEP)

    def test_blend_exit_along_the_near_sonic_stretch(self) -> None:
        _check_sweep(*h.F5_NEAR_SONIC_SWEEP)

    def test_blend_where_the_exit_binds(self) -> None:
        _check_sweep(*h.F5_EXIT_SWEEP)

    def test_hotcold_through_the_old_rootless_band(self) -> None:
        _check_sweep(*h.HOTCOLD_SWEEP)


class TestNearSonicSplitEdges:
    """Where N's near-sonic maximum leaves the 32-sample scan's interior or
    x_L reaches the inlet, the split must fade out, not switch off (#1362
    review round 1). With a switch, G jumped by 4.8e-7 across 2e-13 K and
    1.1e-7 across 3e-11 Pa, and on the trough G* sat on the relation's jump
    for 5e-6 K of Tt0 with dG/dTt0 of the wrong sign. The steps here are a few
    ulps, so a smooth G moves by its slope times the step to round-off."""

    BLEND_HOT = replace(h.BLEND, Tte=706.51, label="blend-706.51")

    def test_choked_flux_across_the_scan_end(self) -> None:
        T0, T1 = 706.5108662873957, 706.5108662873959
        r0 = h.kernel_flow(self.BLEND_HOT, 1e-3 * h.BLEND.Pt0, False, Tte=T0)
        r1 = h.kernel_flow(self.BLEND_HOT, 1e-3 * h.BLEND.Pt0, False, Tte=T1)
        assert r0.choked and r1.choked
        assert abs(r1.G - r0.G - r0.dG_dTt_exit * (T1 - T0)) < 1e-10

    def test_unchoked_root_across_the_scan_end(self) -> None:
        P0, P1 = 217243.3273291796, 217243.32732917962
        r0 = h.kernel_flow(self.BLEND_HOT, P0, False)
        r1 = h.kernel_flow(self.BLEND_HOT, P1, False)
        assert not r0.choked and not r1.choked
        assert abs(r1.G - r0.G - r0.dG_dP_target * (P1 - P0)) < 1e-10

    @pytest.mark.parametrize(
        ("duct", "P", "name", "center"),
        [
            # N's maximum leaves through the exit (N_x(L) = 0), g about 0.34.
            (replace(h.BLEND, label="blend"), 1e-3 * h.BLEND.Pt0, "Tte", 709.1827886297524),
            # The maximum leaves through the inlet (N_x(0) = 0): x_L reaches it.
            (replace(h.TROUGH, label="trough"), 120.0, "Tt0", 953.7002436867106),
        ],
        ids=["maximum-leaves-through-the-exit", "level-point-reaches-the-inlet"],
    )
    def test_choked_flux_where_the_split_fades_out(
        self, duct: Duct, P: float, name: str, center: float
    ) -> None:
        slope = "dG_dTt_exit" if name == "Tte" else "dG_dTt0"
        for w in (1e-6, 1e-5, 1e-4, 1e-3):
            r0 = h.kernel_flow(duct, P, False, **{name: center - w})
            r1 = h.kernel_flow(duct, P, False, **{name: center + w})
            trapezoid = 0.5 * (getattr(r0, slope) + getattr(r1, slope)) * 2 * w
            assert abs(r1.G - r0.G - trapezoid) < 1e-10, w

    def test_trough_tangents_where_the_split_left_the_scan(self) -> None:
        duct = replace(h.TROUGH, Tt0=958.398453, label="trough-958.4")
        r = h.kernel_flow(duct, 120.0, False)
        assert r.choked

        def G(**kw: float) -> float:
            return h.kernel_flow(duct, 120.0, False, derivs=False, **kw).G

        fd_Tt0 = (G(Tt0=duct.Tt0 + 3e-7) - G(Tt0=duct.Tt0 - 3e-7)) / 6e-7
        fd_Pt0 = (G(Pt0=duct.Pt0 + 1e-4) - G(Pt0=duct.Pt0 - 1e-4)) / 2e-4
        assert r.dG_dTt0 == pytest.approx(fd_Tt0, rel=1e-3)
        assert r.dG_dPt0 == pytest.approx(fd_Pt0, rel=1e-3)


# --- F6: strongly cooled laminar throats, air and argon -----------------------


class TestF6Laminar:
    """From f6_laminar(seed 6); odd draws are argon."""

    @pytest.mark.parametrize(
        "case",
        [
            _param(Duct(182416.01429201465, 940.2896088693369, 321.8299248557547, 0.00857382649114886,
                        0.00013906527478711262, 2.9228185344441742e-06, "haaland", 0.9649817276927293,
                        AIR, "F6-0")),
            _param(Duct(117313.64517793886, 1079.9137505697036, 504.5044576531436, 0.01284959795908895,
                        0.00038520283625204956, 7.170963552044071e-06, "colebrook", 1.0248295544766117,
                        AIR, "F6-8")),
            _param(Duct(31247.938957181104, 1207.0279740962756, 545.6308105560571, 0.054845540612613645,
                        0.0022171934772662713, 2.9139942172985073e-05, "serghides", 1.065406806803255,
                        ARGON, "F6-11-argon")),
            _param(Duct(340412.6317115936, 1013.9934469761158, 319.3096755922344, 0.008302833154618718,
                        0.00016255741123700584, 5.37341342990309e-06, "colebrook", 0.8208685206074732,
                        AIR, "F6-16")),
            _param(Duct(56290.68394374284, 1088.1767978957753, 293.41649525340773, 0.04481828863930251,
                        0.0007828007413079642, 7.1380706939081e-06, "serghides", 1.1451879462594363,
                        ARGON, "F6-17-argon")),
            _param(Duct(52848.704055578346, 1257.5303246459544, 596.2083293709107, 0.028610142091528318,
                        0.0012703532326430035, 1.1393141576197837e-05, "colebrook", 1.2239907050674352,
                        AIR, "F6-18")),
            _param(Duct(26251.549909968533, 969.2880165836776, 300.04090613339724, 0.005349188277730918,
                        0.00033166499331826804, 1.6399088469897634e-05, "serghides", 0.8582138554999958,
                        AIR, "F6-20")),
            _param(Duct(293013.7841274408, 1240.5925277424299, 417.0844377116879, 0.009265685082347807,
                        0.0002565511852668802, 4.054934655630761e-06, "colebrook", 1.2482969175102525,
                        ARGON, "F6-21-argon")),
        ],
    )  # fmt: skip
    def test_case(self, case: Case) -> None:
        _check(case)


# --- F7: #1167's folds, #1210's low flux, #1334's own ducts --------------------


class TestF7Pinned:
    @pytest.mark.parametrize(
        "case",
        [_param(c) for c in h.f7_cases()]
        + [
            _param(h.HOTCOLD),
            _param(h.LONG),
        ],
    )
    def test_case(self, case: Case) -> None:
        _check(case)


# --- F1: #1360's random sample (seed 1) ---------------------------------------


class TestF1Sample:
    """From f1_random(1500, seed 1), run in full by the script: main's worst
    exit choke, three throats main passes and the three it misses most. On
    main 49 of the sample's 106 throats fail, and no inlet or exit choke."""

    @pytest.mark.parametrize(
        "case",
        [
            _param(Duct(1654257.6911757742, 949.7278142420328, 1709.1498965451233, 5.017271866501193,
                        0.022862784518052723, 1e-05, "petukhov", label="F1-286")),
            _param(Duct(1269926.2657173383, 1323.1397023345066, 829.0832345130589, 1.4138915512123864,
                        0.016798086778960844, 0.0, "haaland", label="F1-854")),
            _param(Duct(1175204.077285138, 1288.985825356946, 624.5291679413103, 3.9425319756318293,
                        0.02604862160312584, 1e-05, "petukhov", label="F1-440")),
            _param(Duct(798815.7305761307, 1239.756327950076, 1099.4935246006798, 0.06869001751443826,
                        0.0070640716952219745, 1e-05, "colebrook", label="F1-559")),
            _param(Duct(1610586.7848113058, 1017.9821570011251, 434.81646826497126, 0.24754189849827013,
                        0.00871289959191189, 1e-05, "fixed", 0.03682060890667251, label="F1-1279")),
            _param(Duct(142410.10622267638, 524.3955971714472, 260.27426967341864, 0.6214422318345068,
                        0.014175607871939716, 1e-05, "serghides", label="F1-913")),
            _param(Duct(277702.24538560887, 346.76296694538956, 157.97619281990467, 2.3929983141267233,
                        0.029322456904689688, 0.0, "haaland", label="F1-107")),
        ],
    )  # fmt: skip
    def test_case(self, case: Case) -> None:
        _check(case)
