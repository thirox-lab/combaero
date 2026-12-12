"""fanno_rayleigh_channel_flow: the polish stays on the first fall (#1397).

The search finds the root on the 32-cell grid and the polish solves it again on
the tau march, in a bracket around it that widens while it holds no root. Near a
fold's peak the two marches' first falls lie further apart than the first
bracket, and a widened one held the fold's rise and its later fall.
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
METHANE = (
    99534.20084214219, 1714.4291665928756, 640.2142138182944, _composition(CH4=0.9, N2=0.1),
    0.012946043089210595, 0.0006009033861820827, 0.0, "serghides", 0.684306048296733,
)  # fmt: skip
CO2 = (
    9497.317029425767, 2045.6447662703154, 697.6098432376206, _composition(CO2=1.0),
    0.007817335243731453, 0.002809532533803427, 2.587885930319237e-06, "serghides",
    3.466737978986627,
)  # fmt: skip
DUCTS = [(METHANE, False, 65.4, 66.1), (CO2, True, 8.06, 8.15)]


@pytest.mark.parametrize("below", [1e-8, 1e-9, 1e-10])
@pytest.mark.parametrize(("duct", "exit_total", "a", "b"), DUCTS, ids=["methane", "co2"])
def test_the_polish_keeps_the_first_fall(
    duct: tuple, exit_total: bool, a: float, b: float, below: float
) -> None:
    """Drives a fraction of Pt0 below the needed drive's peak, cold and warm. The
    peak is the march's own, so a change in the march does not move the case.
    The later fall lies 1.0 and 1.3 % above the peak."""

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
    for guess in (-1.0, 0.98 * peak, 0.9996 * peak, 1.011 * peak):
        r = cb.fanno_rayleigh_channel_flow(
            Pt0, Tt0, Tte, X, Pt0 - drive, exit_total, L, D, rough, model, fm, guess, [], False
        )
        assert not r.choked
        assert peak > r.G
        assert needed(r.G) == pytest.approx(drive, abs=1e-12 * Pt0)
        assert 0.99 * peak < r.G
