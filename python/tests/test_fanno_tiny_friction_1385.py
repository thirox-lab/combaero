"""Regression tests for #1385: tiny positive f_multiplier and sub-floor f -> 0+ limit.

Verifies:
1. Issue #1385 reproducers ("fixed" at f <= 1e-12, "haaland" at f <= 1e-10,
   and all registered friction models down to 1e-308 and 0) evaluate on both
   static and total exits, with and without derivatives.
2. Below the 1 Pa drive floor, viscous models at f -> 0+ (1e-8..1e-308) agree
   with f = 0 on the 1 Pa odd cubic (in both fanno_channel_flow and
   fanno_rayleigh_channel_flow), with finite zero-drive slope.
3. Physical short ducts (L/D = 1e-4..1e-2) and realistic tuners
   (f_multiplier = 1e-3..1) stay on main's #1216 low-Mach closure.
4. Analytic partials match central differences inside both C2 blend bands
   ([kFannoSmallFricLo, kFannoSmallFricHi] and [kFannoLowMachFmultLo,
   kFannoLowMachFmultHi]) and in pure small_friction_flow.
5. Continuity in G and all partials as f_multiplier sweeps continuously across
   both exits.
"""

from __future__ import annotations

import math

import pytest

import combaero as cb

X_AIR = list(cb.species.dry_air())
Y_AIR = list(cb.mole_to_mass(X_AIR))
K_O2 = cb.species_index_from_name("O2")
K_N2 = cb.species_index_from_name("N2")
K_CH4 = cb.species_index_from_name("CH4")
V_SWAP = [0.5 if i == K_O2 else (-0.5 if i == K_N2 else 0.0) for i in range(cb.num_species())]
V_ABS = [1.0 if i == K_CH4 else 0.0 for i in range(cb.num_species())]

PT0 = 2.0e5
TT0 = 400.0
L = 0.5
D = 0.01


def _shift_x(direction: list[float], step: float) -> list[float]:
    return list(cb.mass_to_mole([y + step * v for y, v in zip(Y_AIR, direction, strict=True)]))


@pytest.mark.parametrize("model", ["fixed", "haaland", "serghides", "colebrook", "petukhov"])
@pytest.mark.parametrize("exit_total", [False, True])
@pytest.mark.parametrize("fm", [0.0, 1e-308, 1e-16, 1e-14, 1e-12, 1e-10, 1e-8, 1e-6])
def test_tiny_f_multiplier_evaluates_with_and_without_derivatives(
    model: str, exit_total: bool, fm: float
) -> None:
    """Issue #1385 reproducer table evaluates across every tiny f_multiplier."""
    for drive in (0.0, 0.3, 0.5, 1.0, 2.0, 300.0, 3.0e4, 1.5e5):
        p_target = PT0 - drive
        r0 = cb.fanno_channel_flow(
            PT0, TT0, X_AIR, p_target, exit_total, L, D, 0.0, model, fm, -1.0, [], False
        )
        r1 = cb.fanno_channel_flow(
            PT0,
            TT0,
            X_AIR,
            p_target,
            exit_total,
            L,
            D,
            0.0,
            model,
            fm,
            -1.0,
            [V_SWAP, V_ABS],
            True,
        )
        assert r0.G == r1.G
        assert r0.choked == r1.choked
        assert math.isfinite(r1.G)
        assert math.isfinite(r1.dG_dP_target)
        assert math.isfinite(r1.dG_dPt0)
        assert math.isfinite(r1.dG_dTt0)
        assert len(r1.dG_ddir) == 2
        assert all(math.isfinite(v) for v in r1.dG_ddir)
        if drive == 0.0:
            assert r1.G == 0.0
            assert r1.dG_dP_target < 0.0
        else:
            assert r1.G > 0.0


@pytest.mark.parametrize("model", ["haaland", "serghides", "colebrook", "petukhov"])
@pytest.mark.parametrize("drive", [0.0, 0.05, 0.3, 0.5, 0.9])
def test_subfloor_viscous_f_to_zero_matches_frictionless(model: str, drive: float) -> None:
    """Issue #1385 part 2: haaland at 0.3 Pa (and 0.05..0.9 Pa, 0 Pa) agrees
    between f = 0 and f -> 0+ instead of jumping 33% / 72%."""
    p_target = PT0 - drive
    r0 = cb.fanno_channel_flow(
        PT0, TT0, X_AIR, p_target, False, L, D, 0.0, model, 0.0, -1.0, [V_SWAP], True
    )
    for fm in (1e-8, 1e-10, 1e-12, 1e-308):
        rf = cb.fanno_channel_flow(
            PT0, TT0, X_AIR, p_target, False, L, D, 0.0, model, fm, -1.0, [V_SWAP], True
        )
        if drive > 0.0:
            assert pytest.approx(r0.G, rel=1e-6) == rf.G
            assert rf.dG_dTt0 == pytest.approx(r0.dG_dTt0, rel=1e-5)
            assert rf.dG_ddir[0] == pytest.approx(r0.dG_ddir[0], rel=1e-5)
        assert rf.dG_dP_target == pytest.approx(r0.dG_dP_target, rel=1e-6)
        assert rf.dG_dPt0 == pytest.approx(r0.dG_dPt0, rel=1e-6)


def test_short_ducts_and_tuners_match_main() -> None:
    """PR #1386 review reproducers: physical short ducts and realistic tuners
    stay on main's #1216 low-Mach closure rather than blending onto the odd cubic."""
    # colebrook short duct (L/D = 1e-4, fm = 1, drive = 0.01 Pa):
    # w_f = 1.0 bit-identically; 1.1e-11 relative diff is solely from raw_flow(1 Pa)
    # entering [kFannoSmallFricLo, kFannoSmallFricHi] (delta_est = 1.9e-11).
    r_cb = cb.fanno_channel_flow(
        1.0e5, 300.0, X_AIR, 1.0e5 - 0.01, False, 1.0e-4, 1.0, 0.0, "colebrook", 1.0, -1.0, [], True
    )
    assert pytest.approx(0.15239849353147353, rel=1e-7) == r_cb.G
    assert r_cb.dG_dP_target == pytest.approx(-7.619922089529433, rel=1e-7)

    # haaland tuned short duct (L/D = 1e-2, fm = 0.1, drive = 0.05 Pa):
    # bit-identical to main (2badef32) on same platform; rel=1e-7 for <= 6.6e-9
    # cross-platform libm/FMA differences at the 1 Pa floor across CI runners.
    r_hl = cb.fanno_channel_flow(
        1.0e5, 350.0, X_AIR, 1.0e5 - 0.05, False, 1.0e-3, 0.1, 0.0, "haaland", 0.1, -1.0, [], True
    )
    assert pytest.approx(0.31548837013185654, rel=1e-7) == r_hl.G
    assert r_hl.dG_dP_target == pytest.approx(-3.1549435568244246, rel=1e-7)
    assert r_hl.dG_dPt0 == pytest.approx(3.1549451343034387, rel=1e-7)
    assert r_hl.dG_dTt0 == pytest.approx(-0.00045072012287490594, rel=1e-7)

    # Realistic tuner (fm = 1e-3, drive = 0.3 Pa): bit-identical to main (2badef32).
    r_tuner = cb.fanno_channel_flow(
        PT0, TT0, X_AIR, PT0 - 0.3, False, L, D, 0.0, "haaland", 1e-3, -1.0, [], True
    )
    assert pytest.approx(1.0186317780534335, rel=1e-7) == r_tuner.G
    assert r_tuner.dG_dP_target == pytest.approx(-1.7038567098724076, rel=1e-7)


@pytest.mark.parametrize(("tt_exit", "exit_total"), [(400.0, False), (500.0, True)])
def test_rayleigh_subfloor_tiny_fmult_matches_zero(tt_exit: float, exit_total: bool) -> None:
    """Shared apply_sub_floor_blend makes Rayleigh fm = 1e-8 match f = 0 at 0.05 Pa."""
    p_target = PT0 - 0.05
    r0 = cb.fanno_rayleigh_channel_flow(
        PT0, TT0, tt_exit, X_AIR, p_target, exit_total, L, D, 0.0, "haaland", 0.0, -1.0, [], True
    )
    rf = cb.fanno_rayleigh_channel_flow(
        PT0, TT0, tt_exit, X_AIR, p_target, exit_total, L, D, 0.0, "haaland", 1e-8, -1.0, [], True
    )
    assert pytest.approx(r0.G, rel=1e-6) == rf.G
    assert rf.dG_dP_target == pytest.approx(r0.dG_dP_target, rel=1e-6)
    assert rf.dG_dPt0 == pytest.approx(r0.dG_dPt0, rel=1e-6)
    assert rf.dG_dTt0 == pytest.approx(r0.dG_dTt0, rel=1e-5)
    assert rf.dG_dTt_exit == pytest.approx(r0.dG_dTt_exit, rel=1e-5)


def test_rayleigh_short_duct_bit_identical_to_main() -> None:
    """Short Rayleigh ducts (fm = 1.0, L = 1e-5, D = 0.01) stay bit-identical to main (b0c81d15)."""
    p_target = PT0 - 0.05
    r_400 = cb.fanno_rayleigh_channel_flow(
        PT0, TT0, 400.0, X_AIR, p_target, False, 1.0e-5, 0.01, 0.0, "haaland", 1.0, -1.0, [], True
    )
    assert pytest.approx(0.41728725038958187, rel=1e-7) == r_400.G
    assert r_400.dG_dP_target == pytest.approx(-4.1736092385143015, rel=1e-7)

    r_500 = cb.fanno_rayleigh_channel_flow(
        PT0, TT0, 500.0, X_AIR, p_target, True, 1.0e-5, 0.01, 0.0, "haaland", 1.0, -1.0, [], True
    )
    assert pytest.approx(0.8343551264147929, rel=1e-7) == r_500.G
    assert r_500.dG_dP_target == pytest.approx(-8.347137644792305, rel=1e-7)


@pytest.mark.parametrize(
    ("pt0", "drive", "exit_total", "length", "model", "fm", "tol"),
    [
        # Pure small_friction_flow
        (2e5, 2.0, False, 0.5, "fixed", 1e-12, 5e-6),
        (2e5, 2.0, False, 0.5, "haaland", 1e-10, 5e-6),
        (2e5, 300.0, False, 0.5, "haaland", 1e-12, 1e-6),
        (2e5, 1.5e5, False, 0.5, "fixed", 1e-14, 1e-6),
        (2e5, 300.0, True, 0.5, "haaland", 1e-12, 1e-6),
        (1e8, 1.01, False, 0.5, "fixed", 1e-8, 5e-6),
        (1e8, 1.01, False, 0.5, "haaland", 1e-6, 5e-6),
        (2e5, 2.0, False, 1e-4, "fixed", 1e-8, 5e-6),
        (2e5, 2.0, False, 100.0, "fixed", 1e-14, 5e-6),
        # Inside [kFannoSmallFricLo, kFannoSmallFricHi] blend band
        (2e5, 2.0, False, 0.5, "fixed", 1e-7, 5e-5),
        (2e5, 300.0, False, 0.5, "fixed", 7e-10, 1e-5),
        (2e5, 1.0e5, False, 0.5, "fixed", 1.5e-12, 1e-5),
        (2e5, 2.0, False, 0.5, "haaland", 2e-6, 5e-5),
        (2e5, 300.0, False, 0.5, "haaland", 2.5e-8, 1e-5),
        (2e5, 300.0, True, 0.5, "haaland", 6e-11, 1e-5),
        # Inside [kFannoLowMachFmultLo, kFannoLowMachFmultHi] sub-floor band
        (2e5, 0.3, False, 0.5, "haaland", 5e-7, 5e-5),
        (2e5, 0.5, False, 0.5, "haaland", 5e-7, 5e-5),
    ],
)
def test_partials_match_central_differences(
    pt0: float,
    drive: float,
    exit_total: bool,
    length: float,
    model: str,
    fm: float,
    tol: float,
) -> None:
    p_target = pt0 - drive
    r = cb.fanno_channel_flow(
        pt0,
        TT0,
        X_AIR,
        p_target,
        exit_total,
        length,
        D,
        0.0,
        model,
        fm,
        -1.0,
        [V_SWAP, V_ABS],
        True,
    )
    hp = min(1e-4 * drive, 1e-4 * p_target)
    if drive < cb.FANNO_FLOW_DRIVE_FLOOR:
        hp = min(hp, 0.1 * min(drive, cb.FANNO_FLOW_DRIVE_FLOOR - drive))
    elif drive < 1.1 * cb.FANNO_FLOW_DRIVE_FLOOR:
        hp = min(hp, 0.1 * (drive - cb.FANNO_FLOW_DRIVE_FLOOR))
    ht = (1e-3 * TT0) if drive < cb.FANNO_FLOW_DRIVE_FLOOR else (1e-4 * TT0)
    hy = 1e-3 if drive < cb.FANNO_FLOW_DRIVE_FLOOR else 1e-4

    def g(p0: float = pt0, t0: float = TT0, x: list[float] = X_AIR, pb: float = p_target) -> float:
        return cb.fanno_channel_flow(
            p0, t0, x, pb, exit_total, length, D, 0.0, model, fm, -1.0, [], False
        ).G

    fd_p = (g(pb=p_target + hp) - g(pb=p_target - hp)) / (2.0 * hp)
    fd_pt = (g(p0=pt0 + hp) - g(p0=pt0 - hp)) / (2.0 * hp)
    fd_tt = (g(t0=TT0 + ht) - g(t0=TT0 - ht)) / (2.0 * ht)
    fd_ys = (g(x=_shift_x(V_SWAP, hy)) - g(x=_shift_x(V_SWAP, -hy))) / (2.0 * hy)
    fd_ya = (-3.0 * g() + 4.0 * g(x=_shift_x(V_ABS, hy)) - g(x=_shift_x(V_ABS, 2.0 * hy))) / (
        2.0 * hy
    )

    if r.choked:
        # Blend weight's P dependence leaves ~1e-20 .. 2e-16 kg/(m^2 s Pa)
        # inside [kFannoSmallFricLo, kFannoSmallFricHi] on static exits.
        assert abs(r.dG_dP_target) <= 1e-12 * r.G / pt0
    else:
        assert r.dG_dP_target == pytest.approx(fd_p, rel=tol)
    assert r.dG_dPt0 == pytest.approx(fd_pt, rel=tol)
    assert r.dG_dTt0 == pytest.approx(fd_tt, rel=tol)
    assert r.dG_ddir[0] == pytest.approx(fd_ys, rel=tol)
    assert r.dG_ddir[1] == pytest.approx(fd_ya, rel=tol)


@pytest.mark.parametrize(
    ("drive", "exit_total", "model", "fm_lo", "fm_hi"),
    [
        (2.0, False, "fixed", 1e-13, 1e-6),
        (300.0, False, "fixed", 1e-15, 1e-8),
        (3.0e4, False, "fixed", 1e-16, 1e-10),
        (1.5e5, False, "fixed", 1e-16, 1e-10),
        (300.0, True, "fixed", 1e-16, 1e-10),
        (2.0, False, "haaland", 1e-12, 1e-5),
        (300.0, False, "haaland", 1e-14, 1e-7),
        (300.0, True, "haaland", 1e-14, 1e-9),
    ],
)
def test_continuous_in_f_multiplier_across_switch(
    drive: float, exit_total: bool, model: str, fm_lo: float, fm_hi: float
) -> None:
    """G and all partials change smoothly across the small-friction blend."""
    p_target = PT0 - drive
    n = 60
    prev = None
    for i in range(n):
        fm = fm_lo * (fm_hi / fm_lo) ** (i / (n - 1))
        r = cb.fanno_channel_flow(
            PT0, TT0, X_AIR, p_target, exit_total, L, D, 0.0, model, fm, -1.0, [V_SWAP], True
        )
        if prev is not None:
            assert abs(r.G - prev.G) / prev.G < 1e-4
            assert abs(r.dG_dPt0 - prev.dG_dPt0) / abs(prev.dG_dPt0) < 1e-4
            assert abs(r.dG_dTt0 - prev.dG_dTt0) / abs(prev.dG_dTt0) < 1e-4
            assert abs(r.dG_ddir[0] - prev.dG_ddir[0]) / abs(prev.dG_ddir[0]) < 1e-4
            if not (r.choked and prev.choked):
                assert abs(r.dG_dP_target - prev.dG_dP_target) / abs(prev.dG_dP_target) < 1e-4
        prev = r
