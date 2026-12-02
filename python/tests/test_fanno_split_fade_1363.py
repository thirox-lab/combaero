"""#1363: the forward grid's split slides between rises of N instead of jumping.

On the trough duct the first rise of the sonic-line slope N (x/L ~0.118)
vanishes as Tt_exit rises. The forward march used to split at the first rise
and jumped to the next (x/L ~0.68) there: the unchoked root stepped by 2.1e-6
of G, and the rise's own speed bent its slope before the step. The split now
weights each rise by its bump's height, so it slides across instead.
"""

import numpy as np
import pytest

import combaero as cb

AIR = list(cb.species.dry_air())
TROUGH = {"Pt0": 1.2e5, "Tt0": 1000.0, "L": 0.01624, "D": 5e-4, "rough": 2e-5}


def _flow(Tte: float, P: float) -> cb.FannoChannelFlow:
    d = TROUGH
    return cb.fanno_rayleigh_channel_flow(
        d["Pt0"], d["Tt0"], Tte, AIR, P, False, d["L"], d["D"], d["rough"], "haaland", 1.0,
        -1.0, [], True,
    )  # fmt: skip


# (static exit pressure, Tt_exit where the first rise vanishes at the root)
POINTS = [(80000.0, 300.1454322), (76000.0, 298.8820938)]


@pytest.mark.parametrize(("P", "T0"), POINTS, ids=["80kPa", "76kPa"])
def test_the_unchoked_root_is_continuous_where_a_rise_vanishes(P: float, T0: float) -> None:
    """Three roots 1 mK apart across the point: the old split stepped the root
    by 2.1e-6 (80 kPa) and 4.5e-7 (76 kPa) of G there, which its second
    difference reads in full; the smooth root's is 1e-11."""
    g = [_flow(T0 + k * 1e-3, P).G for k in (-1, 0, 1)]
    assert not any(_flow(T0 + k * 1e-3, P).choked for k in (-1, 0, 1))
    assert abs((g[0] + g[2] - 2.0 * g[1]) / g[1]) < 1e-9


@pytest.mark.parametrize(("P", "T0"), POINTS, ids=["80kPa", "76kPa"])
def test_the_unchoked_slope_is_continuous_where_a_rise_vanishes(P: float, T0: float) -> None:
    """Trapezoid residue of the analytic dG/dTt_exit on 0.02 K steps over
    +-0.2 K: up to 0.45 and 0.64 of the step with the old split (the rise
    speeds up as 1 / sqrt(H) while its bump closes); <= 4e-6 now."""
    Ts = np.arange(T0 - 0.2, T0 + 0.2 + 1e-9, 0.02)
    r = [_flow(float(t), P) for t in Ts]
    G = np.array([x.G for x in r])
    s = np.array([x.dG_dTt_exit for x in r])
    h = Ts[1] - Ts[0]
    res = (G[1:] - G[:-1] - 0.5 * (s[1:] + s[:-1]) * h) / (np.abs(s).mean() * h)
    assert np.abs(res).max() < 1e-4
