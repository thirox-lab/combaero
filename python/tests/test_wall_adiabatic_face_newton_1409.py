"""wall_adiabatic_face takes a converged Newton step before its bracket test (#1409).

When Newton landed on the root, the bracket end had just moved onto the
iterate, so the converged step failed the strict test T_new > lo && T_new < hi
and the loop bisected from the far end down to its 1e-13 tolerance. On a
4,000-case sweep (T_aw 300-2500 K, h 5-5000 W/m^2K, gas and surface
radiation) that was 78 % of all iterations: 77,172 iterations, max 52 per call;
after the fix 20,684, max 10.
"""

import itertools

import combaero as cb
from combaero import _solver_tools

SIGMA = cb.STEFAN_BOLTZMANN


def test_a_hot_face_facing_a_cold_surface_converges_by_newton() -> None:
    """A hot face radiating to a cold casing: 45 iterations before, 10 after."""
    r = _solver_tools.wall_adiabatic_face(2351.17, 8.62, 2, 368.36, 0.932 * SIGMA)
    assert r.iterations <= 15
    h_r = r.q_rad / (368.36 - r.T_s)
    assert abs(8.62 * (2351.17 - r.T_s) + h_r * (368.36 - r.T_s)) < 1e-9 * 8.62 * 2351.17


def test_no_face_of_a_grid_bisects_to_tolerance() -> None:
    """Gas and surface radiation over a grid of drives: at most 15 iterations
    each (the bracket-first loop took up to 50 on this grid)."""
    worst = 0
    for T_aw, h, kind, T_src, eps in itertools.product(
        (400.0, 1200.0, 2300.0), (8.0, 80.0, 800.0), (1, 2), (300.0, 900.0, 2500.0), (0.05, 0.9)
    ):
        r = _solver_tools.wall_adiabatic_face(T_aw, h, kind, T_src, eps * SIGMA)
        worst = max(worst, r.iterations)
    assert worst <= 15
