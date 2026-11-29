"""The throat-choked Fanno-Rayleigh flux from its sonic singular point (#1334).

A cooled duct can go sonic inside it. On the sonic line friction accelerates
the flow and cooling decelerates it, so a subsonic flow passes M = 1 smoothly
only at x*, where the two balance and the march's slope there vanishes. The
choked flux is the one whose trajectory, marched back from (x*, M = 1), meets
the isentropic inlet.

Until #1334 the throat was the forward march's smoothed peak. Its relation
went as (G* - G)^(2/3), so G* was differenced at 1e-4: 5e-5 off in
dG/dTt_exit, which was all of the hotcold:10 Jacobian miss. On that duct,
between Tt_exit 573.16 and 573.42 K, the relation had no root, and the slope
jumped by up to 8 %.

The references are Richardson-extrapolated central differences of the choked
flux itself (`fanno_rayleigh_choked_mass_flux`), never of the tangent code.
"""

import numpy as np
import pytest

import combaero as cb

AIR = list(cb.species.dry_air())
# hotcold:10's cooled duct 'cch' at the sweep's perturbation 0 (#1334).
HOTCOLD = {"Pt0": 1e6, "Tt0": 700.0, "L": 0.2, "D": 0.008, "rough": 0.0, "P": 881767.8}
# test_fanno_rayleigh_tangents_1276's throat case.
LONG = {"Pt0": 5e5, "Tt0": 600.0, "L": 1.0, "D": 0.02, "rough": 1e-5, "P": 1e3}


# Smooth G*(Tt_exit): the trapezoid of the analytic slope over a step is off
# by its h^3 curvature term only. Measured 6.7e-8 (relative to the step) over
# the 0.02 K steps of the old rootless band, and 1.4e-6 / 2.0e-6 (relative to
# G) over the 1.4-1.6 K steps of the full cooling sweeps. Before #1334 the
# band read 9.6e-3, and the sweeps 1.7e-4 and 1.0e-5, from a jump of G* where
# the throat met the sonic inlet.
TRAPEZOID_BOUND = 1e-6
JOIN_BOUND = 5e-6


def _flow(duct: dict, Tte: float, X: list[float] = AIR, dirs: list | None = None):
    return cb.fanno_rayleigh_channel_flow(
        duct["Pt0"], duct["Tt0"], Tte, X, duct["P"], True, duct["L"], duct["D"],
        duct["rough"], "haaland", 1.0, -1.0, dirs or [], True,
    )  # fmt: skip


def _gc(duct: dict, Pt0: float, Tt0: float, Tte: float, X: list[float] = AIR) -> float:
    return cb.fanno_rayleigh_choked_mass_flux(
        Pt0, Tt0, Tte, X, duct["L"], duct["D"], duct["rough"], "haaland", 1.0
    )


def _rfd(f, x: float, h: float) -> float:
    d1 = (f(x + h) - f(x - h)) / (2 * h)
    d2 = (f(x + h / 2) - f(x - h / 2)) / h
    return (4 * d2 - d1) / 3


def _resolved(f, x: float) -> tuple[float, float]:
    """A Richardson difference and its spread over three step sizes."""
    refs = [_rfd(f, x, s * abs(x)) for s in (1e-4, 3e-5, 1e-5)]
    return refs[1], abs(refs[0] - refs[2])


def _is_throat(duct: dict, G: float, Tte: float) -> bool:
    """Sonic inside, decelerated after it: the march at G* ends well subsonic."""
    m = cb.fanno_rayleigh_march(
        G, duct["Pt0"], duct["Tt0"], Tte, AIR, duct["L"], duct["D"], duct["rough"], "haaland", 1.0
    )
    return m.M_exit < 0.95


CASES = [("hotcold", HOTCOLD, T) for T in (573.0176, 573.16, 573.25, 573.31, 573.42)] + [
    ("long", LONG, 320.0)
]


@pytest.mark.parametrize(("label", "duct", "Tte"), CASES)
def test_the_throat_tangents_are_exact(label: str, duct: dict, Tte: float) -> None:
    r = _flow(duct, Tte)
    assert r.choked and _is_throat(duct, r.G, Tte), label
    assert r.dG_dP_target == 0.0
    Pt0, Tt0 = duct["Pt0"], duct["Tt0"]
    for an, f, x in (
        (r.dG_dPt0, lambda v: _gc(duct, v, Tt0, Tte), Pt0),
        (r.dG_dTt0, lambda v: _gc(duct, Pt0, v, Tte), Tt0),
        (r.dG_dTt_exit, lambda v: _gc(duct, Pt0, Tt0, v), Tte),
    ):
        ref, spread = _resolved(f, x)
        assert an == pytest.approx(ref, rel=1e-8 + 2 * spread / abs(ref))


def test_the_choked_flux_is_smooth_through_the_old_rootless_band() -> None:
    """Integrating the analytic slope reproduces every step of G*(Tt_exit)
    across 573.0-573.6 K: no jump in G* or in its slope."""
    T = np.linspace(573.0, 573.6, 31)
    rs = [_flow(HOTCOLD, t) for t in T]
    assert all(r.choked and _is_throat(HOTCOLD, r.G, t) for r, t in zip(rs, T, strict=True))
    G = np.array([r.G for r in rs])
    S = np.array([r.dG_dTt_exit for r in rs])
    trapezoid = 0.5 * (S[1:] + S[:-1]) * np.diff(T)
    assert np.max(np.abs(np.diff(G) / trapezoid - 1.0)) < TRAPEZOID_BOUND


def test_composition_tangents_at_a_throat() -> None:
    """Along O2 - N2, with x* moving as -N_v / N_x. The differenced tangent
    before #1334 was already within ~5e-9 here; this pins the exact path, and
    dropping x*'s move along v fails it."""
    Y = np.array(cb.mole_to_mass(AIR))
    names = [cb.species_name(k) for k in range(cb.num_species())]
    v = np.zeros(len(Y))
    v[names.index("O2")], v[names.index("N2")] = 1.0, -1.0
    r = _flow(HOTCOLD, 573.0176, dirs=[list(v)])

    def G(s: float) -> float:
        Xs = list(cb.mass_to_mole(list(Y + s * v)))
        return _gc(HOTCOLD, HOTCOLD["Pt0"], HOTCOLD["Tt0"], 573.0176, Xs)

    refs = [_rfd(G, 0.0, h) for h in (1e-4, 3e-5, 1e-5)]
    spread = abs(refs[0] - refs[2])
    assert r.dG_ddir[0] == pytest.approx(refs[1], rel=1e-8 + 2 * spread / abs(refs[1]))


@pytest.mark.parametrize("duct", [LONG, dict(HOTCOLD, P=1e3)], ids=["long", "hotcold"])
def test_the_throat_joins_the_exit_and_inlet_chokes(duct: dict) -> None:
    """From mild cooling (exit choke) through the throat to a sonic inlet,
    the analytic slope integrates to every step of G*(Tt_exit): G* and its
    slope are continuous where x* reaches L and where it reaches 0."""
    T = np.linspace(duct["Tt0"] - 5.0, 0.45 * duct["Tt0"], 241)
    rs = [_flow(duct, t) for t in T]
    assert all(r.choked for r in rs)
    G = np.array([r.G for r in rs])
    S = np.array([r.dG_dTt_exit for r in rs])
    trapezoid = 0.5 * (S[1:] + S[:-1]) * np.diff(T)
    err = np.abs(np.diff(G) - trapezoid) / np.abs(G[1:])
    assert np.max(err) < JOIN_BOUND
