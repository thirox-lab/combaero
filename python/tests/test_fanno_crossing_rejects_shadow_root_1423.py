"""back_march's sonic-crossing test keeps the accurate candidate at a
co-binding tie (#1423).

Where two throats, or a throat and the exit, bind at the same flux, the
backward march from the non-binding one meets the binding one's saddle. By
marching error it then yields a shadow root a little BELOW the true G*. The
choke search keeps the smallest candidate, so without the crossing test it
would keep the shadow root.

The independent review of PR #1439 (which removed the test) measured 12 tie
points on 5 ducts against LSODA. Main was within 3.5e-12 of the reference;
without the test G* was 7e-11 to 1.43e-9 low every time, and the choked
tangents moved by up to 2.7e-4. The two cases below are the largest of each
kind. The bounds sit between the two builds, each with a margin of at least
5x on either side.
"""

from __future__ import annotations

from dataclasses import replace

from _fanno_throat_harness import Duct, g_star_ref, kernel_flow, kernel_g_star, resolved

#: A random two-throat cooled micro-duct (sonic line -+-+ at G*). Main sits
#: +1.6e-12 from LSODA; without the crossing test, -1.43e-9.
TWO_THROAT = Duct(
    850402.4386803218, 1304.4683524796453, 326.4074222213704, 0.004103961144268712,
    7.616504278135042e-05, 3.5265825321439283e-06, "colebrook", 0.965806111652556,
)  # fmt: skip

#: The harness's laminar trough at L 0.016 m (two throats binding together).
TROUGH = Duct(120000.0, 1000.0, 300.0, 0.016, 5e-4, 2e-5, "haaland", 1.0)


def test_two_throat_g_star_is_the_accurate_candidate() -> None:
    """G* within 1e-10 of LSODA. Main: 1.6e-12. Without the test: 1.43e-9."""
    g = kernel_g_star(TWO_THROAT)
    g_ref, _ = g_star_ref(TWO_THROAT)
    assert abs(g / g_ref - 1.0) <= 1e-10, (g, g_ref)


def test_trough_choked_tangent_follows_the_binding_throat() -> None:
    """dG/dTt_exit, deep in the choke (drive to 1e-3 Pt0), within 5e-5 of a
    Richardson difference of LSODA's G*. Main: 6.5e-6. Without the test:
    2.66e-4."""
    r = kernel_flow(TROUGH, 1e-3 * TROUGH.Pt0, False)
    assert r.choked
    ref, spread = resolved(lambda v: g_star_ref(replace(TROUGH, Tte=v))[0], TROUGH.Tte)
    assert abs(r.dG_dTt_exit / ref - 1.0) <= 5e-5, (r.dG_dTt_exit, ref, spread)
