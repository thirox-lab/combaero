"""#1201: integral-mean conductivity k_mean = (theta(T1) - theta(T2)) / (T1 - T2)
in ThermalWall.

The midpoint closure k((T1 + T2) / 2) is a second-order approximation to 1-D
steady conduction and can admit multiple fixed points on thick layers with steep
k(T) (three roots 5% apart in Q on the issue's cryogenic alumina stack). Using
the exact integral mean over each layer's temperature span makes 1-D conduction
monotone (unique root) and matches -d/dx(k(T) dT/dx) = 0 to machine precision.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian, worst
from scipy.integrate import quad
from scipy.optimize import brentq

import combaero as cb
from combaero.heat_transfer import ConvectiveSurface, SmoothModel
from combaero.network import (
    ChannelElement,
    FlowNetwork,
    GasRadiation,
    MassFlowBoundary,
    NetworkSolver,
    PressureBoundary,
    ThermalWall,
    WallLayer,
    components,
)

AIR = list(cb.mole_to_mass(cb.species.dry_air()))
MATERIALS = list(cb.list_materials())


@pytest.mark.parametrize("extrapolate", [False, True])
@pytest.mark.parametrize("name", MATERIALS)
def test_material_conductivity_mean_matches_quadrature_and_fd(name: str, extrapolate: bool) -> None:
    """Closed-form integral mean matches numerical quadrature, is symmetric in
    (T1, T2), reduces to (k, 0.5*dk/dT, 0.5*dk/dT) at T1 == T2, and its
    analytic face derivatives match central differences."""
    info = cb.get_material_info(name)
    T_min, T_max = info["T_min"], info["T_max"]
    env_lo, env_hi = info["T_envelope_min"], info["T_envelope_max"]
    spans = [
        (T_min + 10.0, T_max - 10.0),
        (T_min + 25.0, T_min + 25.0 + 1e-8),
        (0.5 * (T_min + T_max), 0.5 * (T_min + T_max)),
        (max(30.0, env_lo - 40.0), T_min + 30.0),
        (T_max - 30.0, env_hi + 120.0),
        (max(30.0, env_lo - 40.0), env_hi + 120.0),
    ]
    for T1, T2 in spans:
        try:
            cb.get_material_conductivity(name, T1, extrapolate=extrapolate)
            cb.get_material_conductivity(name, T2, extrapolate=extrapolate)
        except RuntimeError:
            with pytest.raises(RuntimeError):
                cb.get_material_conductivity_mean(name, T1, T2, extrapolate=extrapolate)
            continue

        k_m, dk1, dk2 = cb.get_material_conductivity_mean(name, T1, T2, extrapolate=extrapolate)
        k_r, dk1_r, dk2_r = cb.get_material_conductivity_mean(name, T2, T1, extrapolate=extrapolate)
        assert k_m == pytest.approx(k_r, rel=1e-13)
        assert dk1 == pytest.approx(dk2_r, rel=1e-12, abs=1e-12)
        assert dk2 == pytest.approx(dk1_r, rel=1e-12, abs=1e-12)

        if T1 == T2:
            k_pt, dk_pt = cb.get_material_conductivity_and_slope(name, T1, extrapolate=extrapolate)
            assert k_m == k_pt
            assert dk1 == pytest.approx(0.5 * dk_pt, rel=1e-13, abs=1e-13)
            assert dk2 == pytest.approx(0.5 * dk_pt, rel=1e-13, abs=1e-13)
            continue

        lo, hi = min(T1, T2), max(T1, T2)
        if hi - lo > 1e-3:
            pts = sorted(
                {
                    p
                    for p in (env_lo, T_min - 100.0, T_min, T_max, T_max + 100.0, env_hi)
                    if lo < p < hi
                }
            )
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                ref, _ = quad(
                    lambda t: cb.get_material_conductivity(name, t, extrapolate=extrapolate),
                    lo,
                    hi,
                    points=pts,
                    limit=200,
                    epsrel=1e-9,
                    epsabs=1e-9,
                )
            assert k_m == pytest.approx(ref / (hi - lo), rel=1e-7), (name, T1, T2, extrapolate)

            h = 1e-4
            try:
                fd1 = (
                    cb.get_material_conductivity_mean(name, T1 + h, T2, extrapolate=extrapolate)[0]
                    - cb.get_material_conductivity_mean(name, T1 - h, T2, extrapolate=extrapolate)[
                        0
                    ]
                ) / (2.0 * h)
                fd2 = (
                    cb.get_material_conductivity_mean(name, T1, T2 + h, extrapolate=extrapolate)[0]
                    - cb.get_material_conductivity_mean(name, T1, T2 - h, extrapolate=extrapolate)[
                        0
                    ]
                ) / (2.0 * h)
            except RuntimeError:
                continue
            assert dk1 == pytest.approx(fd1, rel=1e-5, abs=1e-7), (name, "dT1", T1, T2)
            assert dk2 == pytest.approx(fd2, rel=1e-5, abs=1e-7), (name, "dT2", T1, T2)


def test_material_conductivity_mean_invalid_inputs() -> None:
    """NaN, Inf, non-positive T, and unknown material are refused."""
    for bad in (float("nan"), float("inf"), float("-inf"), 0.0, -50.0):
        with pytest.raises((ValueError, RuntimeError)):
            cb.get_material_conductivity_mean("alumina", bad, 500.0)
        with pytest.raises((ValueError, RuntimeError)):
            cb.get_material_conductivity_mean("alumina", 500.0, bad)
    with pytest.raises((ValueError, RuntimeError)):
        cb.get_material_conductivity_mean("unknown_material", 400.0, 500.0)


def test_issue_1201_wall_has_unique_root_and_start_independence(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Issue #1201 reproducer (alumina 58.8 mm + 81.8 mm, 2236.6 K to 37.48 K):
    interface-T scan finds exactly 1 root, and 11 starts from 20 to 3000 K
    give the same Q under both the accelerated and plain loops."""
    L0 = WallLayer(0.0588, 10.0, material="alumina")
    L1 = WallLayer(0.0818, 10.0, material="alumina")
    h_a, T_a, h_b, T_b = 5.49e4, 2236.6, 4.66e5, 37.48

    def flux_mismatch(T1: float) -> float:
        T0 = brentq(
            lambda t0: h_a * (T_a - t0) - L0.k_mean(t0, T1) * (t0 - T1) / L0.thickness,
            T1,
            T_a,
            xtol=1e-12,
        )
        T2 = brentq(
            lambda t2: L1.k_mean(T1, t2) * (T1 - t2) / L1.thickness - h_b * (t2 - T_b),
            T_b,
            T1,
            xtol=1e-12,
        )
        return h_a * (T_a - T0) - h_b * (T2 - T_b)

    grid = np.linspace(T_b + 0.5, T_a - 0.5, 400)
    vals = [flux_mismatch(float(t)) for t in grid]
    sign_changes = sum(1 for a, b in zip(vals[:-1], vals[1:], strict=True) if a * b <= 0.0)
    assert sign_changes == 1

    starts = np.linspace(20.0, 3000.0, 11)
    Qs_acc: list[float] = []
    for T0 in starts:
        k0 = cb.get_material_conductivity("alumina", float(T0))
        w = ThermalWall(
            "w",
            "a",
            "b",
            layers=[WallLayer(L0.thickness, k0, "alumina"), WallLayer(L1.thickness, k0, "alumina")],
            contact_area=0.01,
        )
        r = w.compute_coupling(h_a, T_a, 0.01, h_b, T_b, 0.01)
        assert r.kT_converged
        Qs_acc.append(float(r.Q))

    monkeypatch.setattr(components, "_KT_PLAIN_STEPS", 10**9)
    monkeypatch.setattr(components, "_KT_MAX_STEPS", 5000)
    Qs_plain: list[float] = []
    for T0 in starts:
        k0 = cb.get_material_conductivity("alumina", float(T0))
        w = ThermalWall(
            "w",
            "a",
            "b",
            layers=[WallLayer(L0.thickness, k0, "alumina"), WallLayer(L1.thickness, k0, "alumina")],
            contact_area=0.01,
        )
        r = w.compute_coupling(h_a, T_a, 0.01, h_b, T_b, 0.01)
        assert r.kT_converged
        Qs_plain.append(float(r.Q))

    Q_ref = Qs_acc[0]
    assert (max(Qs_acc) - min(Qs_acc)) <= 1e-11 * abs(Q_ref)
    assert (max(Qs_plain) - min(Qs_plain)) <= 1e-11 * abs(Q_ref)
    assert max(abs(a - b) for a, b in zip(Qs_acc, Qs_plain, strict=True)) <= 1e-11 * abs(Q_ref)


def _solve_1d_ode(
    layers: list[WallLayer],
    h_a: float,
    T_a: float,
    h_b: float,
    T_b: float,
    n_per_layer: int = 1000,
) -> tuple[float, list[float]]:
    """Independent 1-D steady conduction solver for -d/dx(k(T) dT/dx) = 0:
    bisect heat flux q while integrating dT/dx = -q / k(T) by RK4."""

    def march(q: float) -> tuple[float, list[float]]:
        T = T_a - q / h_a
        if T <= 0.0:
            return -1e9, []
        ifaces = [T]
        for L in layers:
            dx = L.thickness / n_per_layer
            mat_name, extrap = L.material, L.extrapolate
            for _ in range(n_per_layer):

                def slope(temp: float, m: str = mat_name, ex: bool = extrap) -> float:
                    if temp <= 0.0:
                        return -1e12
                    return -q / cb.get_material_conductivity(m, temp, extrapolate=ex)

                k1 = slope(T)
                k2 = slope(T + 0.5 * dx * k1)
                k3 = slope(T + 0.5 * dx * k2)
                k4 = slope(T + dx * k3)
                T = T + (dx / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
                if T <= 0.0:
                    return -1e9, []
            ifaces.append(T)
        return T - (T_b + q / h_b), ifaces

    q_sol = brentq(lambda q: march(q)[0], 0.0, h_a * (T_a - T_b), xtol=1e-12, rtol=1e-12)
    _, ifaces = march(q_sol)
    return float(q_sol), ifaces


@pytest.mark.parametrize(
    ("layers", "args"),
    [
        pytest.param(
            [WallLayer(0.05, 10.0, material="alumina")],
            (5000.0, 2100.0, 0.01, 20000.0, 120.0, 0.01),
            id="single_thick_alumina",
        ),
        pytest.param(
            [
                WallLayer(0.004, 10.0, material="alumina"),
                WallLayer(0.005, 20.0, material="haynes230"),
                WallLayer(0.006, 300.0, material="copper"),
            ],
            (4000.0, 1950.0, 0.01, 15000.0, 220.0, 0.01),
            id="three_layer_alumina_haynes230_copper",
        ),
    ],
)
def test_integral_mean_matches_independent_1d_ode(
    layers: list[WallLayer], args: tuple[float, ...]
) -> None:
    """Matches an independent fine-grid RK4 solution of -d/dx(k dT/dx) = 0
    to well within 1e-6 of Q (midpoint misses by ~4% on thick alumina and
    ~2% on the three-layer stack)."""
    w = ThermalWall("w", "a", "b", layers=layers, contact_area=0.01)
    r = w.compute_coupling(*args)
    q_ode, ifaces_ode = _solve_1d_ode(layers, args[0], args[1], args[3], args[4])
    Q_ode = q_ode * 0.01
    assert pytest.approx(Q_ode, rel=1e-6) == r.Q
    for t_got, t_ref in zip(r.profile, ifaces_ode, strict=True):
        assert t_got == pytest.approx(t_ref, abs=1e-3)


@pytest.mark.parametrize(
    ("layers", "T_hot", "T_cold", "wall_kw"),
    [
        pytest.param(
            [WallLayer(0.02, 10.0, material="alumina")],
            1800.0,
            250.0,
            {},
            id="thick_alumina",
        ),
        pytest.param(
            [
                WallLayer(0.004, 10.0, material="alumina"),
                WallLayer(0.005, 20.0, material="haynes230"),
                WallLayer(0.004, 300.0, material="copper"),
            ],
            1900.0,
            300.0,
            {"area_a": 0.03, "area_b": 0.02},
            id="three_layer_per_side_areas",
        ),
        pytest.param(
            [
                WallLayer(0.003, 10.0, material="alumina"),
                WallLayer(0.004, 20.0, material="haynes230"),
                WallLayer(0.003, 20.0, material="ss310"),
            ],
            1900.0,
            350.0,
            {"contact_area": 0.03, "radiation_a": GasRadiation(beam_length=0.05)},
            id="three_layer_radiative",
        ),
    ],
)
def test_network_jacobian_with_steep_layers_matches_fd(
    layers: list[WallLayer], T_hot: float, T_cold: float, wall_kw: dict
) -> None:
    """Every row of the network Jacobian agrees with _fd_jacobian to < 1e-6."""
    n = FlowNetwork()
    n.add_node(PressureBoundary("h_in", Pt=1.2e5, Tt=T_hot, Y=AIR))
    n.add_node(PressureBoundary("h_out", Pt=1.1e5, Tt=T_hot, Y=AIR))
    n.add_node(MassFlowBoundary("c_in", m_dot=0.05, Tt=T_cold, Y=AIR))
    n.add_node(PressureBoundary("c_out", Pt=1.5e5, Tt=T_cold, Y=AIR))
    for eid, a, b, d in (("hot", "h_in", "h_out", 0.04), ("cold", "c_in", "c_out", 0.01)):
        n.add_element(
            ChannelElement(
                eid, a, b, length=0.3, diameter=d, surface=ConvectiveSurface(model=SmoothModel())
            )
        )
    n.add_wall(ThermalWall("w", "hot", "cold", layers=layers, **wall_kw))
    s = NetworkSolver(n)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve()
    assert r["__success__"], r["__message__"]
    x = np.array(r["__x_solution__"])
    _, J = s._residuals_and_jacobian(x)
    fd = fd_jacobian(s, x)
    err, msg = worst(J, fd, x)
    assert err < 1e-6, msg


def test_material_in_range_checks_both_faces() -> None:
    """A layer whose midpoint is inside [T_min, T_max] while one face leaves it
    is reported out of range, since k_mean integrates over the whole span."""
    # ss310 sourced range is [533.15, 1073.15] K.
    w = ThermalWall("w", "a", "b", layers=[WallLayer(0.01, 20.0, material="ss310")])
    # Faces ~750 K and ~450 K -> midpoint ~600 K (in range), cold face < 533.15 K (out).
    r_straddle = w.compute_coupling(5000.0, 900.0, 0.01, 5000.0, 350.0, 0.01)
    assert cb.material_in_range("ss310", 0.5 * (r_straddle.profile[0] + r_straddle.profile[1]))
    assert not cb.material_in_range("ss310", r_straddle.profile[1])
    assert r_straddle.layers_in_range == [False]
    assert not r_straddle.material_in_range

    # Both faces strictly inside [533.15, 1073.15] K -> in range.
    r_inside = w.compute_coupling(5000.0, 900.0, 0.01, 5000.0, 600.0, 0.01)
    assert r_inside.layers_in_range == [True]
    assert r_inside.material_in_range
