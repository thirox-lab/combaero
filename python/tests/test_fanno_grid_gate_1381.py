"""The forward grid follows sonic proximity and the temperature change (#1381, #1357).

The forward march's grid x_k = L (1 - t^3 exp(-alpha s^3)) crowds its nodes at
the exit, which only a near-sonic exit needs. At mid flux it left the inlet
cells coarse, and the truncation reached 1.3e-7 Pt0 on strongly cooled ducts
at 0.3-0.5 G* and 1.3e-6 on a 1.8x heated one. Away from the onset the grid
now equidistributes 1/L + B |d ln Tt / dx| (monitor_grid), blended with the
t^3 grid by r_h = w_in / Lambda, Lambda = gamma lam_L + (gamma + 1)^2 / 2
ln+(Tt_exit / Tt0), the inlet's w over the duct's pull on the sonic line
(fwd_grid_weight in src/fanno_mach.cpp).
"""

from __future__ import annotations

import math

import _fanno_throat_harness as harness
import pytest

import combaero as cb
from combaero import _core

# From #1361's F1 sample: two strongly cooled ducts and a 1.8x heated one.
F1_766 = harness.Duct(
    629457.6392901281, 1038.8844413056008, 465.33809307967385, 0.21250881081055972,
    0.008889348087008099, 1e-05, "haaland", 1.0, label="F1-766",
)  # fmt: skip
F1_1443 = harness.Duct(
    1749483.5076453115, 1099.566118159386, 456.0897742008676, 0.4402489204197685,
    0.00924782285564963, 1e-05, "colebrook", 1.0, label="F1-1443",
)  # fmt: skip
F1_296 = harness.Duct(
    1548829.9957168382, 953.3791198133019, 1718.1556310793583, 2.0294658409806146,
    0.041024008818477536, 1e-05, "haaland", 1.0, label="F1-296",
)  # fmt: skip


def _r_h(d: harness.Duct, G: float) -> float:
    """The gate's r_h, as fwd_grid_weight forms it."""
    Re = G * d.D / cb.viscosity(d.Tte, d.Pt0, d.x)
    lam = _core.friction_and_jacobian(d.model, Re, d.rough / d.D).result[0] * d.fm * d.L / d.D
    cp = cb.cp_mass(d.Tte, d.x)
    gam = cp / (cp - cb.specific_gas_constant(d.x))
    heat = 0.5 * (gam + 1.0) ** 2 * max(math.log(d.Tte / d.Tt0), 0.0)
    return harness.inlet_w(d, G) / (gam * lam + heat)


@pytest.mark.parametrize("duct", [F1_766, F1_1443, F1_296], ids=lambda d: d.label)
@pytest.mark.parametrize("frac", [0.3, 0.5])
def test_mid_flux_exit_pressure_meets_the_reference(duct: harness.Duct, frac: float) -> None:
    """P_exit against LSODA (rtol 1e-11) at the same flux, as a fraction of
    Pt0: <= 9.8e-9 on these three now (F1-766 2.1e-9 / 4.0e-9 at 0.3 / 0.5
    G*, F1-1443 3.4e-9 / 4.7e-9, F1-296 4.7e-9 / 9.8e-9); on the t^3 grid
    F1-766 +1.3e-7 (both), F1-1443 +1.5e-7 / +7.6e-8, F1-296 +1.6e-7 /
    +5.3e-7. The bound separates the scan's plateau (<= 1.5e-8) from its
    edges (>= 3.5e-8; kRayleighGridGateLo)."""
    G = frac * harness.kernel_g_star(duct)
    m = cb.fanno_rayleigh_march(
        G, duct.Pt0, duct.Tt0, duct.Tte, duct.x, duct.L, duct.D, duct.rough, duct.model, duct.fm
    )
    assert abs(m.P_exit - harness.exit_pressure_ref(duct, G, False)) < 2e-8 * duct.Pt0


@pytest.mark.parametrize("duct", [F1_766, F1_296], ids=lambda d: d.label)
def test_tangents_inside_the_gates_blend(duct: harness.Duct) -> None:
    """At a root whose r_h sits inside the blend (2.5 < r_h < 5), the blend
    weight moves with every input and the monitor nodes with Tt0 and Tt_exit,
    and both enter each node's tangents. Analytic dG/dP_target, dG/dPt0, dG/dTt0 and dG/dTt_exit against
    Richardson differences, by #1361's harness criterion."""
    Gs = harness.kernel_g_star(duct)
    G = next(f * Gs for f in (0.8, 0.75, 0.7, 0.65, 0.6, 0.55) if 3.0 < _r_h(duct, f * Gs) < 4.5)
    assert 2.5 < _r_h(duct, G) < 5.0
    m = cb.fanno_rayleigh_march(
        G, duct.Pt0, duct.Tt0, duct.Tte, duct.x, duct.L, duct.D, duct.rough, duct.model, duct.fm
    )
    for name, (_an, _ref, _spread, err, spread) in harness._unchoked_tangents(
        duct, m.P_exit, False
    ).items():
        assert err <= 1.0, (name, _an, _ref)
        assert spread <= 1.0, (name, _spread)
