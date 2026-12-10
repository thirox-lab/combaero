"""The tau march's T solve leaves no step where its iteration count changes (#1388).

The T solve stops anywhere within kRayleighTauEndTol of u_N(T) = 1, and the
finished end still moves with T through the steps' spacing. On #1335's cooled
duct each change in the solve's iteration count stepped Pt_exit (by 7.3e-8 Pt0
at Tt_exit 9.7155 K). The finished end is now carried onto the root along the
secant through the two evaluations nearest it.

Each window (81 fluxes over +-2e-4) is centred on a step that main 2badef32
showed in a 1001-point scan over +-0.05. Pt_exit minus its median slope is
compared step by step; no step may exceed 1e-10 Pt0. Main's steps are 7.3e-8,
1.4e-9 and 3.9e-9 Pt0. What the secant leaves is second order in the
residuals of the two evaluations: 5.0e-11, 1.5e-13 and 2.4e-13 Pt0, below the
1001-point scan's own step-to-step variation (its largest step is then within
1.2x of the next-largest at each temperature).
"""

from __future__ import annotations

import numpy as np
import pytest

import combaero as cb

PT0, TT0, L, D = 1e6, 450.0, 0.5, 0.004


def _air() -> list[float]:
    names = [cb.species_name(k) for k in range(cb.num_species())]
    x = [0.0] * len(names)
    for n, v in {"N2": 0.78084, "O2": 0.20946, "AR": 0.00934, "CO2": 0.00036}.items():
        x[names.index(n)] = v
    return x


X = _air()


@pytest.mark.parametrize(
    ("tt_exit", "g_off"),
    [(9.7155, -4.81170), (26.0, -5.41770), (22.0, -5.81990)],
)
def test_no_step_where_the_t_solve_stops_differently(tt_exit: float, g_off: float) -> None:
    gc = cb._core.fanno_rayleigh_choked_mass_flux(PT0, TT0, tt_exit, X, L, D, 0.0, "haaland")
    g = np.linspace(gc + g_off - 2e-4, gc + g_off + 2e-4, 81)
    pt = np.array(
        [
            cb._core.fanno_rayleigh_march(v, PT0, TT0, tt_exit, X, L, D, 0.0, "haaland").Pt_exit
            for v in g
        ]
    )
    slope = np.median(np.diff(pt) / np.diff(g))
    steps = np.diff(pt - slope * g)
    worst = float(np.max(np.abs(steps - np.median(steps))))
    assert worst <= 1e-10 * PT0, worst
