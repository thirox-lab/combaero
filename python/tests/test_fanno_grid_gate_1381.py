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
@pytest.mark.parametrize("frac", [0.3, 0.5, 0.7])
def test_mid_flux_exit_pressure_meets_the_reference(duct: harness.Duct, frac: float) -> None:
    """P_exit against LSODA (rtol 1e-11) at the same flux, as a fraction of
    Pt0: <= 9.8e-9 on these three now (at 0.3 / 0.5 / 0.7 G*: F1-766 2.1e-9
    / 4.0e-9 / 3.3e-9, F1-1443 3.4e-9 / 4.7e-9 / 1.7e-11, F1-296 4.7e-9 /
    9.8e-9 / 1.8e-10); on the t^3 grid F1-766 +1.3e-7 (both), F1-1443
    +1.5e-7 / +7.6e-8, F1-296 +1.6e-7 / +5.3e-7 / +1.3e-6. The bound
    separates the scans' plateau (<= 1.8e-8 over B 0.25-8, (Lo, Hi) up to
    (2.5, 8), d <= 1e-2) from kRayleighGridGateHi's edge: at Hi 16 F1-296
    is 7.7e-8 off at 0.7 G*, where the blend still holds the t^3 grid."""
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


# Two heated F1 ducts whose exit chokes (#1361's sample, G* against LSODA's
# bisection on feasibility, harness.g_star_ref) sit near the gate's upper r_h.
F1_1430 = harness.Duct(
    604705.1612004491, 601.9423061893838, 1094.4617934857017, 0.01710152409366436,
    0.003340513882649504, 1e-05, "fixed", 0.024507037667986786, label="F1-1430",
)  # fmt: skip
F1_298 = harness.Duct(
    1119712.3721247877, 687.9186903284372, 1143.600284018422, 0.19086351934027723,
    0.011826469587104297, 0.0, "petukhov", 1.0, label="F1-298",
)  # fmt: skip


@pytest.mark.parametrize(
    ("duct", "G_ref"), [(F1_1430, 619.0334137187497), (F1_298, 1109.561312975753)],
    ids=lambda v: getattr(v, "label", ""),
)  # fmt: skip
def test_heated_exit_chokes_keep_the_onset_grid(duct: harness.Duct, G_ref: float) -> None:
    """A heated exit choke's G* is the forward march's own sonic exit (#1374),
    which needs the t^3 grid's exit crowding. The gate keeps it there through
    Lambda's heating term and kRayleighGridGateLo above every onset's r_h
    (F1's largest 1.94): G* is 2.6e-8 / 1.1e-8 off LSODA's on these two now.
    Without the heating term the gate counts friction only, the monitor grid
    reaches the onset and G* moves 5.6e-6 / 4.2e-6 off (546 heated exits: p95
    1.1e-7 -> 4.2e-6); at Lo 1 1.1e-6 / 5.2e-7."""
    assert harness.kernel_g_star(duct) == pytest.approx(G_ref, rel=1e-7)
