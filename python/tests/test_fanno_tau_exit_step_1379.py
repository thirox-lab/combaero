"""The tau solve's second-order step near a sonic exit (#1379) and the end
shift it feeds (#1388).

Near a sonic exit u_N(T) meets 1 almost tangentially, so the secant only
halved the gap each march; tau_solve now steps by the march end's own
second-order Taylor model and often converges in one jump. The end shift
(w_shift) then must not take the far start as its second evaluation: that
march's finish, clamped to one step, ends short of the exit, and the secant
through it carried a first-order error (#1428 review).
"""

import combaero as cb

# Duct c3x-301 of the C3X example's recorded kernel calls.
PT0, TT0, TTE = 236230.16966319742, 827.9143689259926, 827.8604148105964
L, D = 0.015848616473357634, 0.0856389517461667
X = [0.7637020518578059, 0.17710918125480773, 0.009096348722179296, 0.0142928360540104,
     0.03579958211119672] + [0.0] * 10  # fmt: skip


def test_the_exit_pressure_has_no_blip_where_the_solve_converges_in_one_jump() -> None:
    """Exit static pressure at four consecutive fluxes about 8e-7 below G*;
    the second is where the step converged in one jump. Its third difference
    is 2.2e-4 Pa (the curve's own); with the far start as the shift's second
    evaluation it was -2.9e-3 Pa, P_exit 1.0e-3 Pa (4.3e-9 Pt0) off."""
    Gs = (325.7973363379688, 325.79733084036894, 325.79732521471357, 325.7973194580198)
    P = [
        cb._core.fanno_rayleigh_march(G, PT0, TT0, TTE, X, L, D, 0.0, "haaland").P_exit for G in Gs
    ]
    assert abs(P[3] - 3.0 * P[2] + 3.0 * P[1] - P[0]) < 1e-3
