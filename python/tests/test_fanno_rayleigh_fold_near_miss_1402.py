"""fanno_rayleigh_channel_flow: a fold the grid just misses is checked on tau (#1402).

The search scans for the first fall on the 32-cell grid, and only its root is
solved again on the tau march. Near the peak of a fold in the needed drive the
grid's peak can lie below tau's (by up to 1.4e-7 Pt0 here): for a drive between
the two the grid's dip stays just above zero, the search sees no first fall, and
the later fall was returned, 8 to 55 % too much flux.
"""

from __future__ import annotations

import math

import pytest

import combaero as cb


def _composition(**x: float) -> list[float]:
    out = [0.0] * cb.species.num_species
    for name, value in x.items():
        out[cb.species.names.index(name)] = value
    return out


# Cooled ducts, as (Pt0, Tt0, Tt_exit, X, L, D, roughness, friction model,
# f_multiplier), then whether the exit is total and fluxes around the fold's peak.
H2_N2 = (
    217495.70091125183, 2018.488283467515, 561.6644808133262, _composition(H2=0.5, N2=0.5),
    0.031135079156647937, 0.0009773267799011922, 0.0, "serghides", 1.1718658286828765,
)  # fmt: skip
SYNGAS = (
    670835.0124531819, 1655.7442454452482, 682.4541355036393,
    _composition(H2=0.6, H2O=0.1, CO=0.2, CO2=0.05, N2=0.05),
    0.058347861156053324, 0.0030818175260178566, 8.396372029152328e-05, "colebrook",
    0.7778678413312077,
)  # fmt: skip
DUCTS = [(H2_N2, True, 57.0, 60.0), (SYNGAS, True, 190.0, 205.0)]


@pytest.mark.parametrize("below", [1e-8, 1e-9, 1e-10])
@pytest.mark.parametrize(("duct", "exit_total", "a", "b"), DUCTS, ids=["h2n2", "syngas"])
def test_a_fold_the_grid_misses(
    duct: tuple, exit_total: bool, a: float, b: float, below: float
) -> None:
    """Drives a fraction of Pt0 below the tau march's own peak of the needed
    drive, cold and warm, return the first fall, below the peak; the later
    falls lie 55 and 8 % above it."""

    def needed(G: float) -> float:
        m = cb.fanno_rayleigh_march(G, *duct)
        return duct[0] - (m.Pt_exit if exit_total else m.P_exit)

    golden = 0.5 * (math.sqrt(5.0) - 1.0)
    while b - a > 1e-7 * a:
        c, d = b - golden * (b - a), a + golden * (b - a)
        a, b = (a, d) if needed(c) > needed(d) else (c, b)
    peak = 0.5 * (a + b)
    drive = needed(peak) - below * duct[0]

    Pt0, Tt0, Tte, X, L, D, rough, model, fm = duct
    for guess in (-1.0, 0.98 * peak, 0.9996 * peak):
        r = cb.fanno_rayleigh_channel_flow(
            Pt0, Tt0, Tte, X, Pt0 - drive, exit_total, L, D, rough, model, fm, guess, [], False
        )
        assert not r.choked
        assert peak > r.G
        assert needed(r.G) == pytest.approx(drive, abs=1e-12 * Pt0)
        assert 0.95 * peak < r.G
