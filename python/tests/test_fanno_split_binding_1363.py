"""#1363 / #1367: the forward grid's split follows the choke's binding throat.

Near the choke the forward march splits its grid at a throat x*. It took N's
first rise, and jumped wherever that rise stopped being one: where its bump
closed (the trough at P 80 kPa, Tt_exit 300.1454 K; P 76 kPa, 298.8821 K) or
where it left through the inlet (#1367, with NaN tangents). It now follows the
choke's binding throat, faded to the grid without a rise split wherever that
throat stops binding cleanly, so the unchoked flux and its exact tangents are
continuous through each of those points and through a switch of the binding
throat itself (P 76 kPa, 298.8725 K).
"""

import numpy as np
import pytest

import combaero as cb

pytestmark = pytest.mark.slow

AIR = list(cb.species.dry_air())
TROUGH = {"Pt0": 1.2e5, "Tt0": 1000.0, "L": 0.01624, "D": 5e-4, "rough": 2e-5}


def _flow(Tte: float, P: float, derivs: bool = True, **kw: float) -> cb.FannoChannelFlow:
    d = TROUGH | kw
    return cb.fanno_rayleigh_channel_flow(
        d["Pt0"], d["Tt0"], Tte, AIR, P, False, d["L"], d["D"], d["rough"], "haaland", 1.0,
        -1.0, [], derivs,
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
    the smooth root's is 1e-11. (At #1367's inlet point the root pinned
    itself to the grid's jump instead, so G stayed continuous and only its
    slope was wrong: the slope test below.)"""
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
    """Trapezoid residue of the analytic slope through each point (main: 0.45,
    0.64, and at the inlet 6.5 with NaN slopes); the binding switch at
    298.8725 K at 0.2 mK steps, where a fade by the gap between the two
    candidates' roots alone left a jump (residue 3.6 of the step). Now <= 3e-6."""
    worst, nans = _worst_residue(P, T0, T1, h)
    assert nans == 0
    assert worst < 1e-4


def _richardson(f, x: float, h: float) -> float:  # noqa: ANN001
    d1 = (f(x + h) - f(x - h)) / (2.0 * h)
    d2 = (f(x + 0.5 * h) - f(x - 0.5 * h)) / h
    return (4.0 * d2 - d1) / 3.0


ARGON = [0.0, 0.0, 1.0] + [0.0] * 12  # F6-17 of #1361's harness: argon, laminar blend
F6_17 = {
    "Pt0": 56290.68394374284, "Tt0": 1088.1767978957753, "Tte": 293.41649525340773,
    "L": 0.04481828863930251, "D": 0.0007828007413079642, "rough": 7.1380706939081e-06,
}  # fmt: skip


def test_tangents_where_the_followed_rise_drifts_from_x_star() -> None:
    """F6-17 at P 31895.2 Pa: at the unchoked flux the followed rise sits
    between half and one scan cell from G*'s x*, so its weight is open, and
    that weight moves with x*(p) through G*(p) too. Without that term
    dG/dTt_exit was 2.3e-4 off and dG/dPt0 3.1e-5."""
    d = F6_17
    P = 31895.2

    def flow(**kw: float) -> cb.FannoChannelFlow:
        e = d | kw
        return cb.fanno_rayleigh_channel_flow(
            e["Pt0"], e["Tt0"], e["Tte"], ARGON, P, False, e["L"], e["D"], e["rough"],
            "serghides", 1.1451879462594363, -1.0, [], True,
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
