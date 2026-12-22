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
# A throat whose forward march, on a grid clustered toward L alone, went sonic
# 8.8e-5 below the choked flux, so G jumped by that much where it started to
# choke (#1360 review).
SERGHIDES = {
    "Pt0": 338298.9004525346, "Tt0": 843.562557211881, "Tte": 292.46972630713555,
    "L": 0.33787667177422886, "D": 0.005485353644998541, "rough": 1e-6, "model": "serghides",
}  # fmt: skip
# A rough micro-duct in the laminar-turbulent blend, cooled by 355 K: friction
# grows with Re there, and the sonic-line slope N(x) goes - + -. Its throat
# at N's rise chokes 1.5e-3 below the exit's flux (#1360 review).
BLEND = {
    "Pt0": 506832.83828573854, "Tt0": 965.6822074775004, "Tte": 611.11142416288,
    "L": 0.002045535672899541, "D": 0.00010251963651864218, "rough": 3.0755890955592655e-06,
    "model": "colebrook",
}  # fmt: skip


# Smooth G*(Tt_exit): the trapezoid of the analytic slope over a step is off
# by its h^3 curvature term only. Measured 6.7e-8 (relative to the step) over
# the 0.02 K steps of the old rootless band, and 1.4e-6 / 2.0e-6 (relative to
# G) over the 1.4-1.6 K steps of the full cooling sweeps. Before #1334 the
# band read 9.6e-3, and the sweeps 1.7e-4 and 1.0e-5, from a jump of G* where
# the throat met the sonic inlet.
TRAPEZOID_BOUND = 1e-6
JOIN_BOUND = 5e-6


def _flow(
    duct: dict, Tte: float, X: list[float] = AIR, dirs: list | None = None, **kw: float | bool
):
    a = dict(duct, **kw)
    return cb.fanno_rayleigh_channel_flow(
        a["Pt0"], a["Tt0"], Tte, X, a["P"], a.get("exit_total", True), a["L"], a["D"],
        a["rough"], a.get("model", "haaland"), 1.0, -1.0, dirs or [], True,
    )  # fmt: skip


def _gc(duct: dict, Pt0: float, Tt0: float, Tte: float, X: list[float] = AIR) -> float:
    return cb.fanno_rayleigh_choked_mass_flux(
        Pt0, Tt0, Tte, X, duct["L"], duct["D"], duct["rough"], duct.get("model", "haaland"),
        duct.get("fm", 1.0),
    )  # fmt: skip


def _onset(duct: dict, exit_total: bool) -> tuple[float, float]:
    """The drive where the duct starts to choke: the largest P_target found
    unchoked and the smallest found choked, by bisection."""
    a, b = duct["Pt0"] * (1.0 - 1e-6), 1.0
    for _ in range(50):
        m = 0.5 * (a + b)
        if _flow(duct, duct["Tte"], P=m, exit_total=exit_total).choked:
            b = m
        else:
            a = m
    return a, b


def _rfd(f, x: float, h: float) -> float:
    d1 = (f(x + h) - f(x - h)) / (2 * h)
    d2 = (f(x + h / 2) - f(x - h / 2)) / h
    return (4 * d2 - d1) / 3


def _resolved(f, x: float) -> tuple[float, float]:
    """A Richardson difference and its spread over three step sizes: the
    widest gap among all three (the middle one's noise counts, #1371)."""
    refs = [_rfd(f, x, s * abs(x)) for s in (1e-4, 3e-5, 1e-5)]
    return refs[1], max(refs) - min(refs)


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
    the analytic slope integrates to every step of G*(Tt_exit): G* is
    continuous where x* reaches L and where it reaches 0. Its slope is
    continuous there only to the 32-step march's discretisation (2e-6
    relative at the exit join; in the continuum dPsi/dx* vanishes where
    N = 0, the moving grid leaves a residue), far below these steps' reach;
    a jump of G* fails it."""
    T = np.linspace(duct["Tt0"] - 5.0, 0.45 * duct["Tt0"], 241)
    rs = [_flow(duct, t) for t in T]
    assert all(r.choked for r in rs)
    G = np.array([r.G for r in rs])
    S = np.array([r.dG_dTt_exit for r in rs])
    trapezoid = 0.5 * (S[1:] + S[:-1]) * np.diff(T)
    err = np.abs(np.diff(G) - trapezoid) / np.abs(G[1:])
    assert np.max(err) < JOIN_BOUND


@pytest.mark.parametrize("exit_total", [False, True], ids=["static", "total"])
@pytest.mark.parametrize(
    "duct", [SERGHIDES, dict(HOTCOLD, Tte=573.0176)], ids=["serghides", "hotcold"]
)
def test_no_jump_where_the_duct_starts_to_choke(duct: dict, exit_total: bool) -> None:
    """The unchoked root reaches the choked flux as the drive rises: the
    forward march's own sonic flux lies at or just above the throat's. On a
    grid clustered toward L alone it lay up to 4e-5 below, and G jumped by
    that gap: 8.8e-5 on the serghides duct. The tau march (#1363) crowds its
    steps wherever w is small; with kappa (kRayleighTauKappa) at 0.1 the jump
    is 2.9e-10 here, at 0.01 1.4e-9 (this test's lower edge for kappa).
    #1420's clock replaced kappa by kRayleighTauFloor."""
    unchoked, choked = _onset(duct, exit_total)
    G_u = _flow(duct, duct["Tte"], P=unchoked, exit_total=exit_total).G
    G_c = _flow(duct, duct["Tte"], P=choked, exit_total=exit_total).G
    assert abs(G_c / G_u - 1.0) < 1e-9


# Ducts from #1360's second read (Gemini) and review round 2, with the choked
# flux of an independent LSODA integration (rtol 1e-11) of the kernel's dw/dx.
# - + -: N rises and falls inside, on a 2.2 mm duct; main threw here.
MPM_22MM = {
    "Pt0": 25422.194686034632, "Tt0": 1021.9382587905437, "Tte": 557.2283688125776,
    "L": 0.0548761537663769, "D": 0.002195046150655076, "rough": 8.135588286785838e-5,
    "model": "colebrook", "fm": 0.9440521015938446,
}  # fmt: skip
# N < 0 throughout at G_max, but - + - at the exit's flux.
LOBE_AT_GE = {
    "Pt0": 156951.3363505514, "Tt0": 1353.8396375215762, "Tte": 528.9540323374532,
    "L": 0.014295748487532072, "D": 0.00042781848134823086, "rough": 1.8424744588602806e-5,
    "model": "colebrook", "fm": 1.2922233752522634,
}  # fmt: skip


@pytest.mark.parametrize(
    "duct",
    [
        BLEND, dict(BLEND, Tte=620.5), dict(BLEND, Tte=623.0), dict(BLEND, Tte=601.5),
        MPM_22MM, LOBE_AT_GE, SERGHIDES, dict(HOTCOLD, Tte=573.0176),
    ],
    ids=[
        "blend", "blend-620.5", "blend-623", "blend-601.5",
        "mpm-2.2mm", "lobe-at-Ge", "serghides", "hotcold",
    ],
)  # fmt: skip
def test_the_choked_flux_is_reachable_subsonically(duct: dict) -> None:
    """Just below G* the forward march stays subsonic all along the duct:
    the choke is the smallest flux of every candidate sonic point (the exit,
    N's rise), not the exit's alone, and N's rise is looked for at the exit's
    own flux. Before, the blend duct's exit-choke flux was 1.5e-3 above what
    any subsonic trajectory carries at 611 K and 7e-5 above it at 620.5 K,
    the lobe-at-Ge duct's 3.8e-4, and the 2.2 mm and 601.5 K ducts threw."""
    Gc = _gc(duct, duct["Pt0"], duct["Tt0"], duct["Tte"])
    m = cb.fanno_rayleigh_march(
        Gc * (1.0 - 1e-7), duct["Pt0"], duct["Tt0"], duct["Tte"], AIR, duct["L"], duct["D"],
        duct["rough"], duct.get("model", "haaland"), duct.get("fm", 1.0),
    )  # fmt: skip
    assert m.zeta_min > 0.0


@pytest.mark.parametrize(
    ("duct", "G_ref"),
    [(MPM_22MM, 31.54047111), (LOBE_AT_GE, 157.69719774), (dict(BLEND, Tte=620.5), 644.00545341)],
    ids=["mpm-2.2mm", "lobe-at-Ge", "blend-620.5"],
)
def test_the_choked_flux_meets_an_independent_integration(duct: dict, G_ref: float) -> None:
    """The throat flux of - + - sonic lines against LSODA (rtol 1e-11) on the
    kernel's own dw/dx, as the second read and review round 2 measured it."""
    assert _gc(duct, duct["Pt0"], duct["Tt0"], duct["Tte"]) == pytest.approx(G_ref, rel=1e-7)


@pytest.mark.parametrize(
    "args",
    [
        (123006.59925701549, 1000.0, 650.0, 0.007468794808272429, 0.0005, 2e-5, "colebrook", 1.0),
        (5e5, 600.0, 600.0, 0.1, 0.02, 0.0, "fixed", 1e-13),
        (5e5, 600.0, 600.0 + 1e-11, 0.1, 0.02, 0.0, "haaland", 0.0),
    ],
    ids=["plus-minus", "near-frictionless", "frictionless-near-adiabatic"],
)  # fmt: skip
def test_a_sonic_inlet_where_the_exit_cannot_choke(args: tuple) -> None:
    """Where the exit relation is still positive at the inlet's sonic flux
    (a + - sonic line, no friction), even that flux passes the exit subsonic:
    the duct chokes at the inlet. The exit's relation has no root to bracket
    there; it threw "brent: no sign change" before #1360's second read."""
    Pt0, Tt0, Tte, L, D, rough, model, fm = args
    Gc = cb.fanno_rayleigh_choked_mass_flux(Pt0, Tt0, Tte, AIR, L, D, rough, model, fm)
    assert Gc == cb.fanno_sonic_mass_flux(Pt0, Tt0, AIR)


def test_the_choked_flux_is_continuous_where_the_rise_leaves_g_max() -> None:
    """On the blend duct N's interior rise vanishes at G_max near Tt_exit
    620.2937 K while it persists at G*: G* jumped there by 7.1e-5 when the
    rise was looked for at G_max. Its slope there is -2.9e-4 /K (relative),
    so a bound on the move between two points hides a jump of its size: the
    second difference over 1e-4 K is -6e-14 of G here, and at 619.5, 620 and
    621 K alike, so a jump above 1e-10 anywhere in the span shows."""
    g = [_gc(BLEND, BLEND["Pt0"], BLEND["Tt0"], 620.2937 + k * 1e-4) for k in (-1, 0, 1)]
    assert abs((g[0] + g[2] - 2.0 * g[1]) / g[1]) < 1e-10


# test_fanno_rayleigh_fold_1167's LAST duct, unchoked at two drives with the
# split's sonic-proximity r = w_in / lam inside the gate's fade (1 < r < 64):
# the split point moves as L - (L - x*) phi(r) there.
LAST_FOLD = {"Pt0": 3.0e6, "Tt0": 1400.0, "Tte": 1000.0, "L": 0.03, "D": 0.01, "rough": 0.0}


@pytest.mark.parametrize(
    ("duct", "P", "exit_total"),
    [
        (dict(HOTCOLD, Tte=573.0176), None, True),
        (LAST_FOLD, 3.0e6 - 260957.0, False),
        (LAST_FOLD, 3.0e6 - 200000.0, False),
    ],
    ids=["hotcold", "fade-r1.6", "fade-mid"],
)
def test_unchoked_tangents_on_the_split_grid(duct: dict, P: float | None, exit_total: bool) -> None:
    """Unchoked on a throat duct, x* moves the forward grid's split node as
    -N_p / N_x, and inside the gate's fade with phi(r) as well: the root's
    tangents match Richardson differences of G."""
    if P is None:
        unchoked, _ = _onset(duct, exit_total)
        P = unchoked + 3e-2 * (duct["Pt0"] - unchoked)
    duct = dict(duct, exit_total=exit_total)
    Y = np.array(cb.mole_to_mass(AIR))
    names = [cb.species_name(k) for k in range(cb.num_species())]
    v = np.zeros(len(Y))
    v[names.index("O2")], v[names.index("N2")] = 1.0, -1.0
    r = _flow(duct, duct["Tte"], dirs=[list(v)], P=P)
    assert not r.choked

    def G(**kw: float) -> float:
        return _flow(duct, kw.pop("Tte", duct["Tte"]), P=kw.pop("P", P), **kw).G

    def G_v(s: float) -> float:
        return _flow(duct, duct["Tte"], X=list(cb.mass_to_mole(list(Y + s * v))), P=P).G

    for an, f, x in (
        (r.dG_dPt0, lambda t: G(Pt0=t), duct["Pt0"]),
        (r.dG_dTt0, lambda t: G(Tt0=t), duct["Tt0"]),
        (r.dG_dTt_exit, lambda t: G(Tte=t), duct["Tte"]),
        (r.dG_dP_target, lambda t: G(P=t), P),
    ):
        ref, spread = _resolved(f, x)
        assert an == pytest.approx(ref, rel=1e-7 + 2 * spread / abs(ref))
    refs = [_rfd(G_v, 0.0, h) for h in (1e-4, 3e-5, 1e-5)]
    spread = max(refs) - min(refs)
    assert r.dG_ddir[0] == pytest.approx(refs[1], rel=1e-7 + 2 * spread / abs(refs[1]))
