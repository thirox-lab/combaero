"""A throat's backward march is stiff next to the sonic line (#1365).

On the trough duct the march hugs the sonic line from the throat to the
inlet. RK4's stages alternated across w = 0 there, each crossing taking the
sqrt corner of dw/dx, so dG*/dTt_exit jumped by up to 9e-4 relative inside
sub-mK windows (a trapezoid residue of 1.0e-3 of the step at 298.6985 K).
Radau IIA's stages, solved in the signed sonic coordinate, meet no corner.
"""

import pytest

import combaero as cb

AIR = list(cb.species.dry_air())
TROUGH = {"Pt0": 120012.0, "Tt0": 1000.0, "L": 0.01624, "D": 5e-4, "rough": 2e-5}
# LSODA's dG*/dTt_exit through this window (#1365): smooth, -0.003935.
LSODA_SLOPE = -0.003935


def _flow(Tte: float) -> cb.FannoChannelFlow:
    d = TROUGH
    return cb.fanno_rayleigh_channel_flow(
        d["Pt0"], d["Tt0"], Tte, AIR, 0.2 * d["Pt0"], False, d["L"], d["D"], d["rough"],
        "haaland", 1.0, -1.0, [], True,
    )  # fmt: skip


@pytest.mark.slow
def test_the_throat_slope_is_smooth_through_the_old_corner() -> None:
    """0.1 mK steps through 298.698-298.6995 K: the analytic slope integrates
    G* to rounding (main: residue 1.0e-3 of the step at 298.6985 K, 2.6e-6
    here, which is G's rounding over a 4e-7 change), and stays within 1e-4 of
    LSODA's."""
    T = [298.6980 + 1e-4 * k for k in range(16)]
    rows = [_flow(t) for t in T]
    assert all(r.choked for r in rows)
    for a, b, t0, t1 in zip(rows, rows[1:], T, T[1:], strict=False):
        step = 0.5 * (a.dG_dTt_exit + b.dG_dTt_exit) * (t1 - t0)
        assert abs((b.G - a.G) - step) < 1e-4 * abs(step)
    for r in rows:
        assert abs(r.dG_dTt_exit / LSODA_SLOPE - 1.0) < 1e-3
    # Neighbouring slopes differ by the smooth trend only (2.6e-6 relative per
    # step here; main jumped 9e-4).
    for a, b in zip(rows, rows[1:], strict=False):
        assert abs(b.dG_dTt_exit / a.dG_dTt_exit - 1.0) < 2e-5


@pytest.mark.parametrize(
    ("Pt0", "G_lsoda"), [(120019.62, 151.1548808015), (120019.63, 151.154893229)]
)
def test_a_degenerate_saddle_does_not_lose_the_choke(Pt0: float, G_lsoda: float) -> None:
    """PR #1418 review: a non-binding candidate's first cell sits on a
    near-double zero of N, its stages at ~1e-13, where dw/dx is at its
    rounding quantum. Newton cycled there at 1.5e-4 .. 7.4e-4 of the stage
    size; with kRadauStallTol 1e-4 the cell returned NaN, which the root solve
    absorbed, and G* came out 8.8e-6 low and 4.6e-6 high. LSODA (the
    harness's g_star_ref) gives the reference."""
    r = cb.fanno_rayleigh_channel_flow(
        Pt0, 1000.0, 298.6985, AIR, 0.2 * Pt0, False, TROUGH["L"], TROUGH["D"], TROUGH["rough"],
        "haaland", 1.0, -1.0, [], True,
    )  # fmt: skip
    assert r.choked
    assert abs(r.G / G_lsoda - 1.0) < 1e-8
