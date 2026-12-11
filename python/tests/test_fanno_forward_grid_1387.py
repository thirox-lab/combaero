"""The forward grid resolves the sonic exit, Tt's change and cp's joins (#1387).

The Fanno-Rayleigh forward march takes 32 cells. Since #1387 one grid, set by
the duct's two end temperatures, divides them between the duct's length, its
log-temperature change, the sonic exit and the window around each point where
cp's derivatives jump (kFwdGridHeat in src/fanno_mach.cpp has the monitor and
its scans). It replaced #1381's blend of two grids by flux, which kept heated
ducts near the choke on a grid that resolved neither their temperature change
nor cp's 950-1050 K join: 2.8e-6 Pt0 at 0.9 G* on a 1.8x heated duct, and
choke fluxes up to 7.4e-6 off.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor

import _fanno_throat_harness as harness
import pytest

import combaero as cb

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
# From #1357's sample: 3.7-3.9x heated, across cp's 950-1050 K join.
M_370 = harness.Duct(
    2665378.167341897, 610.6615137009651, 2406.693318238437, 0.03070752465550934,
    0.001029568385790751, 0.0, "haaland", 1.0, label="M-370",
)  # fmt: skip
M_98 = harness.Duct(
    644549.1704239558, 968.9518048550927, 3616.352491953018, 0.3672806165621409,
    0.013172087571503743, 0.0, "haaland", 1.0, label="M-98",
)  # fmt: skip
M_26 = harness.Duct(
    658936.4143330792, 719.7435610297416, 2696.01407420386, 0.7309863664438304,
    0.041234502506878434, 0.0, "haaland", 1.0, label="M-26",
)  # fmt: skip


def _p_exit(d: harness.Duct, G: float) -> float:
    return cb.fanno_rayleigh_march(
        G, d.Pt0, d.Tt0, d.Tte, d.x, d.L, d.D, d.rough, d.model, d.fm
    ).P_exit


@pytest.mark.parametrize(
    ("duct", "bound"),
    [(F1_766, 2e-8), (F1_1443, 2e-8), (F1_296, 2e-8), (M_370, 6e-8), (M_98, 6e-8)],
    ids=lambda v: getattr(v, "label", ""),
)
@pytest.mark.parametrize("frac", [0.3, 0.5, 0.7, 0.9])
def test_exit_pressure_meets_the_reference(duct: harness.Duct, bound: float, frac: float) -> None:
    """P_exit against LSODA (rtol 1e-11) at the same flux, as a fraction of
    Pt0: <= 1.2e-8 on the F1 ducts now, <= 4.0e-8 on the two heated 3.7-3.9x
    (both at 0.9 G*). #1381's grid was 2.8e-6 off on F1-296 and 1.8e-7 /
    2.2e-7 on M-370 / M-98 there."""
    G = frac * harness.kernel_g_star(duct)
    ref = harness.exit_pressure_ref(duct, G, False)
    assert abs(_p_exit(duct, G) - ref) < bound * duct.Pt0


# Two more heated F1 ducts.
F1_1430 = harness.Duct(
    604705.1612004491, 601.9423061893838, 1094.4617934857017, 0.01710152409366436,
    0.003340513882649504, 1e-05, "fixed", 0.024507037667986786, label="F1-1430",
)  # fmt: skip
F1_298 = harness.Duct(
    1119712.3721247877, 687.9186903284372, 1143.600284018422, 0.19086351934027723,
    0.011826469587104297, 0.0, "petukhov", 1.0, label="F1-298",
)  # fmt: skip


@pytest.mark.parametrize(
    ("duct", "G_ref", "rel"),
    [
        (F1_296, 1143.192171748356, 1e-7),
        (F1_1430, 619.0334137187497, 1e-7),
        (F1_298, 1109.561312975753, 1e-7),
        (M_370, 1631.8227566711278, 3.5e-7),
        (M_98, 326.49330524119335, 3.5e-7),
        (M_26, 400.6624334252175, 3.5e-7),
    ],
    ids=lambda v: getattr(v, "label", ""),
)
def test_heated_exit_chokes_meet_the_reference(
    duct: harness.Duct, G_ref: float, rel: float
) -> None:
    """A heated exit choke's G* is the forward march's own sonic exit (#1374),
    so the grid sets its error. Against LSODA's bisection on feasibility
    (harness.g_star_ref): 4.0e-8 / 3.6e-8 / 3.4e-8 on the F1 ducts, 1.8e-7 /
    1.5e-7 / 2.3e-7 on the ducts heated 3.7-3.9x; on #1381's grid 1.5e-6 /
    2.6e-8 / 1.1e-8 and 5.0e-6 / 4.0e-6 / 7.4e-6."""
    assert harness.kernel_g_star(duct) == pytest.approx(G_ref, rel=rel)


@pytest.mark.parametrize("duct", [F1_766, F1_296, M_370], ids=lambda d: d.label)
@pytest.mark.parametrize("frac", [0.5, 0.9])
def test_tangents_meet_differences(duct: harness.Duct, frac: float) -> None:
    """Analytic dG/dP_target, dG/dPt0, dG/dTt0 and dG/dTt_exit against
    Richardson differences, by #1361's harness criterion, at mid flux and
    near the choke. The nodes move with both temperatures."""
    P = _p_exit(duct, frac * harness.kernel_g_star(duct))
    for name, (_an, _ref, _spread, err, spread) in harness._unchoked_tangents(
        duct, P, False
    ).items():
        assert err <= 1.0, (name, _an, _ref)
        assert spread <= 1.0, (name, _spread)


def test_the_cached_grid_follows_the_thermo_model() -> None:
    """The nodes are cached per thread, and each thermo model has its own
    breakpoints: after a switch, the same temperatures need another grid. The
    reference is a new thread, whose cache is empty."""

    def root() -> float:
        return harness.kernel_flow(M_370, 2.2e6, False, derivs=False).G

    def root_in_a_new_thread() -> float:
        with ThreadPoolExecutor(max_workers=1) as pool:
            return pool.submit(root).result()

    before = cb.thermo_model()
    try:
        for model in ("nasa9_c2", "nasa9", "nasa9_c2"):
            cb.set_thermo_model(model)
            assert root() == pytest.approx(root_in_a_new_thread(), rel=1e-12), model
    finally:
        cb.set_thermo_model(before)
