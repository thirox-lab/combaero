"""#1363 / #1367: a forward march with no split point to jump.

Near the choke main's forward march split its grid at N's first rise, and
jumped wherever that rise stopped being one: where its bump closed (the trough
at P 80 kPa, Tt_exit 300.1454 K; P 76 kPa, 298.8821 K) or where it left
through the inlet (#1367, with NaN tangents). A cooled duct's forward march
now runs in a Sundman time tau, du/dtau = s / (s + kappa) with u = x / L and
s = (w^2 + delta^4)^(1/4), over a fixed 128 RK4 steps whose length T solves
u(T) = 1: the steps crowd wherever w is small, wherever that is, so nothing
appears or vanishes as an input moves. It blends with main's grid by a weight
that goes smoothly to zero away from the choke. The unchoked flux and its exact
tangents are continuous through each of those points and through a switch of
the binding throat (P 76 kPa, 298.8725 K).

The search runs on main's grid and only its answer is re-solved on tau (the
polish): the gate tests below pin the margin above which main's choke is
taken as tau's without a bracket.
"""

import _fanno_throat_harness as harness
import numpy as np
import pytest

import combaero as cb

pytestmark = pytest.mark.slow

AIR = list(cb.species.dry_air())
TROUGH = {"Pt0": 1.2e5, "Tt0": 1000.0, "L": 0.01624, "D": 5e-4, "rough": 2e-5}


def _flow(
    Tte: float,
    P: float,
    derivs: bool = True,
    X: list[float] = AIR,
    dirs: list[list[float]] | None = None,
    **kw: float,
) -> cb.FannoChannelFlow:
    d = TROUGH | kw
    return cb.fanno_rayleigh_channel_flow(
        d["Pt0"], d["Tt0"], Tte, X, P, False, d["L"], d["D"], d["rough"], "haaland", 1.0,
        -1.0, dirs or [], derivs,
    )  # fmt: skip


def _worst_residue(P: float, T0: float, T1: float, h: float) -> tuple[float, int]:
    """Worst trapezoid residue of the analytic dG/dTt_exit, as a fraction of
    the step, and the number of NaN slopes."""
    Ts = np.arange(T0, T1 + 1e-12, h)
    r = [_flow(float(t), P) for t in Ts]
    assert not any(x.choked for x in r)
    G = np.array([x.G for x in r])
    s = np.array([x.dG_dTt_exit for x in r])
    res = (G[1:] - G[:-1] - 0.5 * (s[1:] + s[:-1]) * h) / (np.nanmean(np.abs(s)) * h)
    return float(np.nanmax(np.abs(res))), int(np.isnan(s).sum())


# (static exit pressure, Tt_exit where main's split jumped)
JUMPS = [(80000.0, 300.1454322), (76000.0, 298.8820938)]


@pytest.mark.parametrize(("P", "T0"), JUMPS, ids=["bump-80kPa", "bump-76kPa"])
def test_the_unchoked_root_is_continuous_where_the_first_rise_stops(P: float, T0: float) -> None:
    """Three roots 1 mK apart across main's jump: it stepped the root by
    2.1e-6 and 4.6e-7 of G there, which the second difference reads in full;
    on the tau march it is 1.0e-11 at both. (At #1367's inlet point the root
    pinned itself to the grid's jump instead, so G stayed continuous and only
    its slope was wrong: the slope test below.)"""
    g = [_flow(T0 + k * 1e-3, P, derivs=False).G for k in (-1, 0, 1)]
    assert abs((g[0] + g[2] - 2.0 * g[1]) / g[1]) < 1e-9


@pytest.mark.parametrize(
    ("P", "T0", "T1", "h"),
    [
        (80000.0, 299.9454, 300.3454, 0.02),
        (76000.0, 298.68, 299.08, 0.02),
        (76000.0, 298.870, 298.875, 2e-4),
        (85000.0, 283.06, 283.11, 2e-3),
    ],
    ids=["bump-80kPa", "bump-76kPa", "binding-switch-76kPa", "inlet-85kPa"],
)
def test_the_unchoked_slope_is_continuous_and_finite(
    P: float, T0: float, T1: float, h: float
) -> None:
    """Trapezoid residue of the analytic slope through each point, as a
    fraction of the step: main 0.45, 0.64, and at the inlet 6.5 with NaN
    slopes; on the tau march 1.3e-7, 2.8e-6, 6.8e-6 (the binding switch at
    0.2 mK steps) and 5.1e-8, with no NaN."""
    worst, nans = _worst_residue(P, T0, T1, h)
    assert nans == 0
    assert worst < 1e-4


def _richardson(f, x: float, h: float) -> float:  # noqa: ANN001
    d1 = (f(x + h) - f(x - h)) / (2.0 * h)
    d2 = (f(x + 0.5 * h) - f(x - 0.5 * h)) / h
    return (4.0 * d2 - d1) / 3.0


def test_the_tangents_carry_the_march_length() -> None:
    """The tau march's length T is solved from u(T) = 1, so it moves with the
    inputs, and so does the spacing of its steps: dE/dp = E_p + E_T T*_p.
    Trough at P 76 kPa, Tt_exit 298.88 K, unchoked: dG/dTt_exit is 1.0e-7 off
    Richardson with the T*_p term, 6.6e-5 without (dG/dPt0 5.5e-11, 1.6e-6).
    G is 151 there and moves only 3.7e-5 of itself per K, so at a 1e-3 K step
    G's round-off (~1e-14 of G) reads ~1e-6 in the reference: 1.9e-7 on
    #1382, 1.1e-6 with #1388's end on the root, the analytic tangent
    identical. At 1e-2 K both agree with it to 2e-8 (3e-3 .. 3e-2 K: <= 2e-8).
    The composition tangent takes the same term in its own march
    (march_w_comp): along O2 -> N2 in mass fraction at 76 kPa, 3.0e-8 off with
    it, 1.2e-4 without."""
    P, T = 76000.0, 298.88
    r = _flow(T, P)
    assert not r.choked
    ref_T = _richardson(lambda x: _flow(x, P, derivs=False).G, T, 1e-2)
    ref_P = _richardson(lambda x: _flow(T, P, derivs=False, Pt0=x).G, TROUGH["Pt0"], 0.5)
    assert r.dG_dTt_exit == pytest.approx(ref_T, rel=1e-6)
    assert r.dG_dPt0 == pytest.approx(ref_P, rel=1e-7)


def test_the_composition_tangent_carries_the_march_length() -> None:
    """See above: the composition direction's T*_p term, at P 76 kPa on the
    trough (Tt_exit 300 K), against Richardson in mass fraction."""
    P, T = 76000.0, 300.0
    names = [cb.species_name(k) for k in range(cb.num_species())]
    Y = list(cb.mole_to_mass(AIR))
    v = [0.0] * len(Y)
    v[names.index("O2")], v[names.index("N2")] = 1.0, -1.0
    r = _flow(T, P, dirs=[v])
    assert not r.choked

    def G(s: float) -> float:
        X = list(cb.mass_to_mole([y + s * dv for y, dv in zip(Y, v, strict=True)]))
        return _flow(T, P, derivs=False, X=X).G

    assert r.dG_ddir[0] == pytest.approx(_richardson(G, 0.0, 3e-5), rel=1e-6)


ARGON = [0.0, 0.0, 1.0] + [0.0] * 12  # F6-17 of #1361's harness: argon, laminar blend
F6_17 = {
    "Pt0": 56290.68394374284, "Tt0": 1088.1767978957753, "Tte": 293.41649525340773,
    "L": 0.04481828863930251, "D": 0.0007828007413079642, "rough": 7.1380706939081e-06,
}  # fmt: skip
F6_17_FM = 1.1451879462594363


def test_tangents_of_a_laminar_argon_duct_near_its_choke() -> None:
    """F6-17 at P 31895.2 Pa, unchoked near its choke, argon in the laminar
    blend. On main's split grid the followed rise's weight moved with x*, and
    dG/dTt_exit was 2.3e-4 off here and dG/dPt0 3.1e-5; on the tau march all
    three are within 4.7e-9 of Richardson."""
    d = F6_17
    P = 31895.2

    def flow(**kw: float) -> cb.FannoChannelFlow:
        e = d | kw
        return cb.fanno_rayleigh_channel_flow(
            e["Pt0"], e["Tt0"], e["Tte"], ARGON, P, False, e["L"], e["D"], e["rough"],
            "serghides", F6_17_FM, -1.0, [], True,
        )  # fmt: skip

    r = flow()
    assert not r.choked
    for an, key, h in (
        (r.dG_dTt_exit, "Tte", 1e-3),
        (r.dG_dPt0, "Pt0", 0.5),
        (r.dG_dTt0, "Tt0", 1e-3),
    ):
        ref = _richardson(lambda t, k=key: flow(**{k: t}).G, d[key], h)
        assert an == pytest.approx(ref, rel=1e-6)


# The polish's choke gate (kRayleighChokedMargin). Main's grid reads a duct
# choked where tau has a root only within 1.6e-4 Pt0 of the onset (#1361's
# harness, F2-F7). Scanned over margins 0 .. 0.5 on F2-F7: from 2e-4 up every
# result is the ungated polish's; below it the onset jumps grow, F6-17's from
# 3.3e-8 to 2.0e-7 at 1e-4 and long's from 5.4e-10 to 3.2e-8 at 1e-5 (F6-20's
# to 1.06e-6 at 0, past the harness's 1e-6). In sigma (#1372, scanned at
# kappa 0.2) F6-17's jump is
# 8.9e-16 from 2e-4 up, 1.2e-7 at 1e-4 and 9.4e-7 at 0, long's 0 and 4.4e-8.
F6_17_DUCT = harness.Duct(
    F6_17["Pt0"], F6_17["Tt0"], F6_17["Tte"], F6_17["L"], F6_17["D"], F6_17["rough"],
    "serghides", F6_17_FM, harness.mixture("AR"), "F6-17-argon",
)  # fmt: skip


@pytest.mark.parametrize(
    ("duct", "bound"), [(F6_17_DUCT, 1e-7), (harness.LONG, 1e-8)], ids=["F6-17-argon", "long"]
)
def test_the_choke_gate_leaves_the_onset_to_tau(duct: harness.Duct, bound: float) -> None:
    """The jump in G across the kernel's own onset of choking stays at the
    ungated polish's (8.9e-16 and 0 in sigma); a margin below 2e-4 moves it
    past the bound."""
    assert harness.kernel_onset_jump(duct, False) < bound


# F1-372 of #1361's harness: a strongly cooled long air duct that chokes at its
# inlet, at an exit stagnation pressure 1.9 % below Pt0.
F1_372 = harness.Duct(
    417400.5780487321, 357.26139630055593, 135.53589844977782, 0.7645272424643631,
    0.015237673832594147, 1e-05, "serghides", label="F1-372",
)  # fmt: skip


def test_the_polish_takes_the_root_from_tau() -> None:
    """The search runs on main's 32-step grid, whose unchoked root here is
    2.0e-4 off the LSODA reference (#1361's, rtol 1e-11); the polish re-solves
    it on tau, 3.0e-9 off. Against the harness's own bound for G."""
    P = 409413.47627196123
    r = harness.kernel_flow(F1_372, P, True, False)
    assert not r.choked
    G_star, _ = harness.g_star_ref(F1_372)
    G_ref = harness.unchoked_ref(F1_372, P, True, G_star)
    assert abs(r.G / G_ref - 1.0) < harness.G_BOUND


# Review rounds 2 and 3 of #1372: the weak-cooling blend (0 < phi < 1), where
# tau chokes while the blended zeta_min is still positive.
BLEND_592 = harness.Duct(5e5, 600.0, 592.0, 1.0, 0.02, 1e-5, "haaland", label="blend-592")


def _onset(duct: harness.Duct) -> float:
    """The lowest unchoked static exit pressure (the kernel's onset, bisected)."""
    a, b = duct.Pt0 * (1.0 - 1e-6), 1.0
    for _ in range(50):
        m = 0.5 * (a + b)
        if harness.kernel_flow(duct, m, False, False).choked:
            b = m
        else:
            a = m
    return a


def test_the_blend_onset_is_continuous() -> None:
    """No jump in G across the onset: since #1374 this exit choke's G* is
    the forward march's own onset, 5.9e-12 here. With the backward exit
    march's G* (#1372) it was 1.2e-7 at kappa 0.25, growing as kappa fell
    (3.1e-7 at 0.2, 8.4e-7 at 0.15, 2.2e-6 at 0.1): tau resolved this
    near-sonic exit coarsely, and the two marches' onsets parted."""
    assert harness.kernel_onset_jump(BLEND_592, False) < 1e-10


@pytest.mark.parametrize("eps", [1e-3, 1e-2])
def test_the_blend_tangents_near_the_onset(eps: float) -> None:
    """Near the onset tau's root march is choked and T is refined to the root
    of sigma_N(T) = 0, from which tau_T_partials takes T*_p. Each tangent's
    miss against its Richardson difference, as a fraction of the harness's
    allowance (TANGENT_REL |ref| + 2 spread), is at most 0.023 here (0.045 at
    kappa 0.3, 0.054 at 0.2). Off the plateau dG/dP uses 69.5 of it without
    the refinement (round 2: 3.7e-2 off) and 0.64 at end tolerance 1e-6; at
    kappa 0.3 also 0.30 with the refinement's old lower bracket (round 3;
    0.054 at 0.25, not caught), and 0.34 at kappa 0.15 (each at eps 1e-3 or
    1e-2)."""
    P = _onset(BLEND_592)
    P += eps * (BLEND_592.Pt0 - P)
    assert not harness.kernel_flow(BLEND_592, P, False, False).choked
    for name, (_, _, _, excess, spread) in harness._unchoked_tangents(BLEND_592, P, False).items():
        assert excess < 0.25, name
        assert spread <= 1.0, name


def test_the_settle_rule_holds_plus_minus_plus_at_its_onset() -> None:
    """plus-minus-plus's polished root above tau's G* has zeta_min 2.9e-4: a
    settle threshold of 1e-4 left it unsettled, an onset jump of 2.4e-7
    (round 2), against 2.6e-15 at kRayleighSettleZeta 1e-2."""
    pmp = next(d for d in harness.f4_ends() if d.label == "plus-minus-plus")
    assert harness.kernel_onset_jump(pmp, False) < 1e-9


BLEND_597 = harness.Duct(5e5, 600.0, 597.0, 1.0, 0.02, 1e-5, "haaland", label="blend-597")
SWEEP = np.linspace(1e-5, 3e-3, 1500)  # fractions of the drive above the onset, 0.59 Pa apart


@pytest.mark.parametrize(
    ("duct", "peak"), [(BLEND_592, 6.39e-5), (BLEND_597, 4.11e-4)], ids=["592K", "597K"]
)
def test_the_blend_has_no_kink_above_its_onset(duct: harness.Duct, peak: float) -> None:
    """Trapezoid residue of the analytic dG/dP, (G1 - G0 - h (s0 + s1) / 2) /
    (mean|s| h), over 61 steps of #1375's sweep around the peaks it had; mean|s|
    is the full sweep's, from every 100th step. A corner leaves about its slope
    step, whatever h; smooth curvature leaves h^2 (medians 1.7e-6 .. 1.8e-6).
    Full-sweep peaks (592 K / 597 K): main before the tau march 7.6e-6 /
    1.3e-5, the march in w 1.5e-4 / 1.5e-4, sigma at kappa 0.25 2.3e-4 /
    3.1e-3, after #1374 4.1e-4 / 1.5e-4 (at drive fractions 6.39e-5 / 4.11e-4,
    these windows), now 1.7e-5 / 1.9e-5, scattered over the sweep. The two
    peaks had two causes (#1375):
    - 597 K: the polish's Brent root stopped at 1e-13 in log G and returned
      either end of its last bracket, so G carried +-2e-10 from one drive to
      the next (P residual +-1.6e-4 Pa). It now returns the bracket's secant
      root: 1.8e-5 with that alone.
    - 592 K: in the blend tau keeps the flow subsonic while main's grid is
      already past sonic, and the grid's last RK4 stage, at the step's end,
      crossed w = 0, where dw/dx has its sqrt(w) corner. The last step is
      now Gauss-Legendre, whose stages are interior: 4.1e-4 with the secant
      root alone.
    The bound is 2.3x main's worst."""
    on = _onset(duct)
    drive = duct.Pt0 - on
    k = max(int(np.argmin(np.abs(SWEEP - peak))), 30)
    Ps = on + SWEEP[k - 30 : k + 31] * drive
    rs = [harness.kernel_flow(duct, float(P), False) for P in Ps]
    assert not any(r.choked for r in rs)
    G = np.array([r.G for r in rs])
    s = np.array([r.dG_dP_target for r in rs])
    s_mean = np.mean(
        [
            abs(harness.kernel_flow(duct, float(on + f * drive), False).dG_dP_target)
            for f in SWEEP[::100]
        ]
    )
    h = Ps[1] - Ps[0]
    res = (G[1:] - G[:-1] - 0.5 * (s[1:] + s[:-1]) * h) / (s_mean * h)
    assert np.abs(res).max() < 3e-5


@pytest.mark.parametrize("frac", np.linspace(4.05e-4, 4.19e-4, 8))
def test_the_polish_root_meets_its_drive(frac: float) -> None:
    """The unchoked root's own exit pressure against the drive it solved for,
    on #1375's 597 K peak, to the march's own rounding. Brent's last bracket
    is ~3e-13 wide in log G, or ~3e-4 Pa of drive here; returning one end of
    it left +-1.6e-4 Pa. The bracket's secant root lands where the march's
    noisy P_exit crosses the drive, so the value at the root is one noise
    sample. The band is P_exit's largest deviation off its line over 201
    fluxes 1e-13 apart around the root (+-1e-11): 2.6e-5 .. 3.7e-5 Pa at
    every drive here, on #1382's march and on #1388's (macOS). 41 fluxes
    under-sampled it: their band ranged 7e-6 .. 3e-5 from drive to drive, and
    with #1388's smoother T solve one drive's band fell to 7.1e-6 against a
    1.6e-5 residual on Linux GCC (2.3x). Against the 201-flux band the
    residual is at most 0.63 of it on #1382 and 0.42 on #1388. The bound is
    twice the band; a bracket end (~1.5e-4 Pa) fails it by 2.0x or more
    (#1382: a fixed 3e-5 sat inside the noise and failed on GCC at 3.3e-5)."""
    on = _onset(BLEND_597)
    P = on + frac * (BLEND_597.Pt0 - on)
    d = BLEND_597
    r = harness.kernel_flow(d, P, False, False)
    assert not r.choked

    def p_exit(G: float) -> float:
        return cb.fanno_rayleigh_march(
            G, d.Pt0, d.Tt0, d.Tte, list(d.x), d.L, d.D, d.rough, d.model, d.fm
        ).P_exit

    k = np.arange(-100, 101)
    pe = np.array([p_exit(r.G * (1.0 + j * 1e-13)) for j in k])
    band = np.abs(pe - np.polyval(np.polyfit(k, pe, 1), k)).max()
    assert band < 5e-5  # the march's own noise, not a bracket end
    assert abs(p_exit(r.G) - P) < 2.0 * band


def test_the_grid_last_step_is_the_converged_gauss_step() -> None:
    """kRayleighGaussIters' plateau: at 0.99999 of blend-597's G*, where the
    exit is near sonic (w 8.5e-5, the last step starting at 1.2e-4), the exit
    pressure equals the fully iterated Gauss-Legendre step's (12 iterations)
    to 1e-12. Off the plateau: 1 iteration 3.4e-11, 0 (explicit Euler)
    2.6e-7, RK4 as the last step 2.1e-11; 2 iterations 3.3e-15, 3 and more
    identical. The value pins the whole march, so a deliberate change to
    the march re-pins it from 12 iterations. Re-pinned for #1348's v = w - w0
    march (from 206704.48882248593, 1.8e-11): the scan there gives 0
    iterations 2.6e-7, 1 3.4e-11, RK4 as the last step 2.1e-11, 2 and more
    identical."""
    d = BLEND_597
    m = cb.fanno_rayleigh_march(
        636.9072265746038, d.Pt0, d.Tt0, d.Tte, list(d.x), d.L, d.D, d.rough, d.model, d.fm
    )
    assert abs(m.P_exit / 206704.48881873983 - 1.0) < 1e-12
