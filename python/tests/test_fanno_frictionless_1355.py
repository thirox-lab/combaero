"""Frictionless adiabatic fanno_channel_flow (f_multiplier == 0, #1355).

With f = 0 the duct is isentropic (M_in = M_exit, Pt_exit = Pt0):
- Static exit (exit_total=False): isentropic nozzle flux at P_target, choking
  at the sonic flux G* for P_target <= P*, with odd-cubic regularization below
  the 1 Pa drive floor (consistent with fixed/frictionless ducts).
- Total exit (exit_total=True): Pt_exit = Pt0 > P_target at every positive
  drive, so it chokes at G* from the floor up and blends smoothly below,
  matching the f -> 0+ limit.
"""

from __future__ import annotations

import math

import pytest

import combaero as cb

X_AIR = list(cb.species.dry_air())
Y_AIR = list(cb.mole_to_mass(X_AIR))
NS = cb.num_species()


def _dir(**comps: float) -> list[float]:
    v = [0.0] * NS
    for name, val in comps.items():
        v[cb.species_index_from_name(name)] = val
    return v


V_O2_N2 = _dir(O2=0.5, N2=-0.5)
V_CH4 = _dir(CH4=1.0)


def _shift_X(v: list[float], step: float) -> list[float]:
    return list(cb.mass_to_mole([y + step * vk for y, vk in zip(Y_AIR, v, strict=True)]))


@pytest.mark.parametrize("drive", [0.0, 0.5, 1.0, 300.0, 3e4, 1.5e5])
@pytest.mark.parametrize("with_derivatives", [False, True])
@pytest.mark.parametrize("model", ["fixed", "haaland"])
def test_reproducer_table_evaluates_and_matches_isentropic_limit(
    drive: float, with_derivatives: bool, model: str
) -> None:
    """Issue #1355 reproducer table across fixed and viscous models at f_multiplier=0."""
    Pt0, Tt0, L, D = 2e5, 400.0, 0.5, 0.01
    dirs = [V_O2_N2, V_CH4] if with_derivatives else []
    r = cb.fanno_channel_flow(
        Pt0, Tt0, X_AIR, Pt0 - drive, False, L, D, 0.0, model, 0.0, -1.0, dirs, with_derivatives
    )
    assert math.isfinite(r.G)
    assert r.M_in == pytest.approx(r.M_exit, abs=1e-15)
    assert r.dG_dTt_exit == 0.0

    if drive == 0.0:
        assert not r.choked
        assert r.G == 0.0
        if with_derivatives:
            assert r.dG_dP_target < 0.0
            assert r.dG_dPt0 == pytest.approx(-r.dG_dP_target, rel=1e-14)
    elif drive < 1.0:
        assert not r.choked
        assert r.G > 0.0
        if with_derivatives:
            assert r.dG_dP_target < 0.0
            assert r.dG_dPt0 > 0.0
    elif drive < 1e5:
        assert not r.choked
        G_iso = cb.mass_flux_isentropic(Tt0, Pt0, Pt0 - drive, X_AIR)
        assert pytest.approx(G_iso, rel=1e-8) == r.G
        assert r.M_exit_root == r.M_exit
    else:
        assert r.choked
        G_star = cb.fanno_sonic_mass_flux(Pt0, Tt0, X_AIR)
        assert pytest.approx(G_star, rel=1e-14) == r.G
        assert r.M_in == 1.0
        assert r.M_exit == 1.0
        if with_derivatives:
            assert r.dG_dP_target == 0.0


@pytest.mark.parametrize("drive", [0.0, 0.5, 1.0, 300.0, 3e4])
@pytest.mark.parametrize("with_derivatives", [False, True])
def test_total_exit_chokes_above_floor_and_blends_below(
    drive: float, with_derivatives: bool
) -> None:
    """With exit_total=True and f=0, Pt_exit = Pt0 > P_target for every positive drive."""
    Pt0, Tt0 = 2e5, 400.0
    G_star = cb.fanno_sonic_mass_flux(Pt0, Tt0, X_AIR)
    dirs = [V_O2_N2] if with_derivatives else []
    r = cb.fanno_channel_flow(
        Pt0,
        Tt0,
        X_AIR,
        Pt0 - drive,
        True,
        0.5,
        0.01,
        0.0,
        "fixed",
        0.0,
        -1.0,
        dirs,
        with_derivatives,
    )
    if drive >= 1.0:
        assert r.choked
        assert pytest.approx(G_star, rel=1e-14) == r.G
        if with_derivatives:
            assert r.dG_dP_target == 0.0
            assert r.dG_dPt0 == pytest.approx(G_star / Pt0, rel=1e-14)
    else:
        assert not r.choked
        t = drive / 1.0
        assert pytest.approx(G_star * 0.5 * t * (3.0 - t * t), rel=1e-12) == r.G


@pytest.mark.parametrize(
    ("Pt0", "Tt0", "P", "exit_total", "model", "rel_tol"),
    [
        (2e5, 400.0, 2e5 - 0.5, False, "fixed", 5e-5),
        (2e5, 400.0, 2e5 - 1.001, False, "fixed", 5e-5),
        (2e5, 400.0, 2e5 - 300.0, False, "fixed", 1e-6),
        (2e5, 400.0, 2e5 - 3e4, False, "fixed", 1e-6),
        (2e5, 400.0, 2e5 - 1.5e5, False, "fixed", 1e-6),
        (2e5, 400.0, -100.0, False, "fixed", 1e-6),
        (1e8, 400.0, 1e8 - 1.01, False, "fixed", 5e-5),
        (2e5, 3000.0, 1.5e5, False, "fixed", 1e-6),
        (2e5, 50.0, 1.5e5, False, "fixed", 1e-6),
        (2e5, 400.0, 2e5 - 300.0, False, "haaland", 1e-6),
        (2e5, 400.0, 2e5 - 0.5, True, "fixed", 5e-5),
        (2e5, 400.0, 2e5 - 300.0, True, "fixed", 1e-6),
    ],
)
def test_analytic_derivatives_match_central_differences(
    Pt0: float, Tt0: float, P: float, exit_total: bool, model: str, rel_tol: float
) -> None:
    """All analytic partials (P_target, Pt0, Tt0, O2/N2, absent CH4) match FD."""
    r = cb.fanno_channel_flow(
        Pt0, Tt0, X_AIR, P, exit_total, 0.5, 0.01, 0.0, model, 0.0, -1.0, [V_O2_N2, V_CH4], True
    )

    def G_at(Pt0_: float = Pt0, Tt0_: float = Tt0, P_: float = P, X_: list[float] = X_AIR) -> float:
        return cb.fanno_channel_flow(
            Pt0_, Tt0_, X_, P_, exit_total, 0.5, 0.01, 0.0, model, 0.0, -1.0, [], False
        ).G

    drive = Pt0 - P
    hP = max(1e-4 * (min(drive, P) if P > 0.0 else Pt0), 1e-6)
    hT = 1e-5 * Tt0
    hY = 1e-5

    fd_P = (G_at(P_=P + hP) - G_at(P_=P - hP)) / (2.0 * hP)
    fd_Pt0 = (G_at(Pt0_=Pt0 + hP) - G_at(Pt0_=Pt0 - hP)) / (2.0 * hP)
    fd_Tt0 = (G_at(Tt0_=Tt0 + hT) - G_at(Tt0_=Tt0 - hT)) / (2.0 * hT)
    fd_o2 = (G_at(X_=_shift_X(V_O2_N2, hY)) - G_at(X_=_shift_X(V_O2_N2, -hY))) / (2.0 * hY)
    fd_ch4 = (
        -3.0 * r.G + 4.0 * G_at(X_=_shift_X(V_CH4, hY)) - G_at(X_=_shift_X(V_CH4, 2 * hY))
    ) / (2.0 * hY)

    if r.choked:
        assert r.dG_dP_target == 0.0
    else:
        assert r.dG_dP_target == pytest.approx(fd_P, rel=rel_tol)
    assert r.dG_dPt0 == pytest.approx(fd_Pt0, rel=rel_tol)
    assert r.dG_dTt0 == pytest.approx(fd_Tt0, rel=rel_tol)
    assert r.dG_ddir[0] == pytest.approx(fd_o2, rel=rel_tol)
    assert r.dG_ddir[1] == pytest.approx(fd_ch4, rel=rel_tol)


def test_c1_continuity_across_drive_floor_and_sonic_choke() -> None:
    """Value and all partials are C1 across both the 1 Pa floor and the sonic choke P*."""
    Pt0, Tt0 = 2e5, 400.0
    eps = 1e-6
    rm = cb.fanno_channel_flow(
        Pt0,
        Tt0,
        X_AIR,
        Pt0 - (1.0 - eps),
        False,
        0.5,
        0.01,
        0.0,
        "fixed",
        0.0,
        -1.0,
        [V_O2_N2],
        True,
    )
    rp = cb.fanno_channel_flow(
        Pt0,
        Tt0,
        X_AIR,
        Pt0 - (1.0 + eps),
        False,
        0.5,
        0.01,
        0.0,
        "fixed",
        0.0,
        -1.0,
        [V_O2_N2],
        True,
    )
    assert pytest.approx(rm.G, rel=1e-5) == rp.G
    assert rp.dG_dP_target == pytest.approx(rm.dG_dP_target, rel=1e-5)
    assert rp.dG_dPt0 == pytest.approx(rm.dG_dPt0, rel=1e-5)
    assert rp.dG_dTt0 == pytest.approx(rm.dG_dTt0, rel=1e-5)
    assert rp.dG_ddir[0] == pytest.approx(rm.dG_ddir[0], rel=1e-5)

    Pc_est = cb.critical_pressure_ratio(Tt0, Pt0, X_AIR) * Pt0
    a, b = Pc_est * 0.999, Pc_est * 1.001
    for _ in range(60):
        mid = 0.5 * (a + b)
        if cb.fanno_channel_flow(
            Pt0, Tt0, X_AIR, mid, False, 0.5, 0.01, 0.0, "fixed", 0.0, -1.0, [], False
        ).choked:
            a = mid
        else:
            b = mid
    P_star = 0.5 * (a + b)
    rc = cb.fanno_channel_flow(
        Pt0,
        Tt0,
        X_AIR,
        P_star * (1.0 - 1e-10),
        False,
        0.5,
        0.01,
        0.0,
        "fixed",
        0.0,
        -1.0,
        [V_O2_N2],
        True,
    )
    ru = cb.fanno_channel_flow(
        Pt0,
        Tt0,
        X_AIR,
        P_star * (1.0 + 1e-10),
        False,
        0.5,
        0.01,
        0.0,
        "fixed",
        0.0,
        -1.0,
        [V_O2_N2],
        True,
    )
    assert rc.choked and not ru.choked
    assert pytest.approx(rc.G, rel=1e-12) == ru.G
    assert abs(ru.dG_dP_target) < 1e-6
    assert ru.dG_dPt0 == pytest.approx(rc.dG_dPt0, rel=1e-6)
    assert ru.dG_dTt0 == pytest.approx(rc.dG_dTt0, rel=1e-6)
    assert ru.dG_ddir[0] == pytest.approx(rc.dG_ddir[0], rel=1e-6)


@pytest.mark.parametrize("drive", [0.5, 1.0, 300.0, 3e4, 1.5e5])
def test_matches_vanishing_friction_limit(drive: float) -> None:
    """f_multiplier=0 matches the f_multiplier -> 0+ limit in G and every partial."""
    Pt0, Tt0 = 2e5, 400.0
    r0 = cb.fanno_channel_flow(
        Pt0, Tt0, X_AIR, Pt0 - drive, False, 0.5, 0.01, 0.0, "fixed", 0.0, -1.0, [V_O2_N2], True
    )
    r8 = cb.fanno_channel_flow(
        Pt0, Tt0, X_AIR, Pt0 - drive, False, 0.5, 0.01, 0.0, "fixed", 1e-8, -1.0, [V_O2_N2], True
    )
    assert pytest.approx(r8.G, rel=1e-6) == r0.G
    if not r0.choked:
        assert r0.dG_dP_target == pytest.approx(r8.dG_dP_target, rel=1e-6)
    assert r0.dG_dPt0 == pytest.approx(r8.dG_dPt0, rel=1e-6)
    assert r0.dG_dTt0 == pytest.approx(r8.dG_dTt0, rel=1e-6)
    assert r0.dG_ddir[0] == pytest.approx(r8.dG_ddir[0], rel=1e-5)


def test_validation_and_warm_start_invariance() -> None:
    """Unknown friction tags and bad dY lengths still raise; warm start is bit-identical."""
    Pt0, Tt0 = 2e5, 400.0
    with pytest.raises(ValueError, match="Unknown friction model"):
        cb.fanno_channel_flow(Pt0, Tt0, X_AIR, Pt0 - 300.0, False, 0.5, 0.01, 0.0, "bogus", 0.0)
    for drive in (300.0, 1.5e5):
        with pytest.raises(ValueError, match="wrong length"):
            cb.fanno_channel_flow(
                Pt0,
                Tt0,
                X_AIR,
                Pt0 - drive,
                False,
                0.5,
                0.01,
                0.0,
                "fixed",
                0.0,
                -1.0,
                [[0.0, 0.0]],
                True,
            )
    cold = cb.fanno_channel_flow(
        Pt0, Tt0, X_AIR, Pt0 - 300.0, False, 0.5, 0.01, 0.0, "fixed", 0.0, -1.0, [], True
    )
    warm = cb.fanno_channel_flow(
        Pt0, Tt0, X_AIR, Pt0 - 300.0, False, 0.5, 0.01, 0.0, "fixed", 0.0, 0.5, [], True
    )
    assert warm.G == cold.G
    assert warm.dG_dP_target == cold.dG_dP_target
