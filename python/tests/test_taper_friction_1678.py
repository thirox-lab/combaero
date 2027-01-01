"""A tapered segment's friction in each section of it (#1678).

It ran in the mean section, with the gas as dense as where it leaves: up to
11 % off the flow of a long taper, and up to 2 % more by the mean diameter.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

import combaero as cb
from combaero import _solver_tools
from combaero.network import (
    ConvectiveSurface,
    CrossflowSegmentElement,
    FlowNetwork,
    NetworkSolver,
    PinFinModel,
    PlenumNode,
    PressureBoundary,
    RibbedModel,
)

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _fd_jacobian import fd_jacobian, scaled_error  # noqa: E402

_AIR = cb.species.dry_air_mass()
_X = cb.mass_to_mole(_AIR)
_R = cb.specific_gas_constant(_X)
_A = 1.0e-3
_D = math.sqrt(4.0 * _A / math.pi)
_MODELS = {
    "smooth": {},
    "ribs": {"model": RibbedModel(e_D=0.05, p_e=10.0, W_H=1.0)},
    "pins": {"model": PinFinModel(N_rows=16)},
}


def _net(
    ratio: float,
    L_D: float,
    PR: float,
    *,
    f_mult: float = 1.0,
    T0: float = 300.0,
    regime: str = "compressible",
    surface: str = "smooth",
    n: int = 1,
    reverse: bool = False,
    **kw: object,
) -> FlowNetwork:
    """``n`` segments, together one taper to ``ratio`` of 10 cm2, from rest at
    ``PR`` bar into 1 bar."""
    g = FlowNetwork()
    names = ["a", *(f"s{i}" for i in range(1, n)), "b"]
    for name, Pt in (("a", PR * 1.0e5), ("b", 1.0e5)):
        g.add_node(PressureBoundary(name, Pt=Pt, Tt=T0, Y=_AIR))
    for name in names[1:-1]:
        g.add_node(PlenumNode(name))
    for i in range(n):
        ends = names[i : i + 2]
        areas = [_A * (1.0 + (ratio - 1.0) * k / n) for k in (i, i + 1)]
        own: dict = {"from_kappa": 0.0, "prev_seg": f"d{i - 1}"} if i else {}
        own |= {"to_kappa": 0.0, "next_seg": f"d{i + 1}"} if i < n - 1 else {}
        if reverse:
            ends, areas = ends[::-1], areas[::-1]
        e = CrossflowSegmentElement(
            f"d{i}", *ends, L_D * _D / n, areas[0], area_to=areas[1], regime=regime, **own, **kw
        )
        model = dict(_MODELS[surface])
        if surface == "pins":
            model["model"] = PinFinModel(N_rows=16 // n)
        e.surface = ConvectiveSurface(area=0.01, f_multiplier=f_mult, **model)
        g.add_element(e)
    return g


def _solve(g: FlowNetwork) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(g)
    r = s.solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    return s, r


def _static_T(G: float, P: float, T0: float) -> float:
    T = T0
    for _ in range(60):  # h(T) + (G v)^2 / 2 = h(T0)
        u = G * _R * T / P
        step = (cb.h_mass(T, _X) + 0.5 * u * u - cb.h_mass(T0, _X)) / (
            cb.cp_mass(T, _X) + u * u / T
        )
        T -= step
        if abs(step) < 1e-10 * T:
            break
    return T


def _needed(m: float, ratio: float, L_D: float, f_mult: float, T0: float) -> float:
    """Total pressure a smooth taper needs at its inlet for ``m`` into 1 bar,
    from the equations of one-dimensional flow with friction, by x:

        dP / rho + d(u^2) / 2 + f u^2 / (2 D) dx = 0,  rho u A = m,  h + u^2/2 = h0

    solved for dx/dP, which has no singularity at a sonic outlet."""
    mu = cb.viscosity(T0, 1.0e5, _X)

    def area(x: float) -> float:
        return _A * (1.0 + x * (ratio - 1.0))

    def slope(x: float, P: float) -> float:  # dP/dx, x from 0 at the inlet to 1
        G = m / area(x)
        D = math.sqrt(4.0 * area(x) / math.pi)
        T = _static_T(G, P, T0)
        rho = P / (_R * T)
        cp = cb.cp_mass(T, _X)
        k = cp / (cp - _R)
        q = G * G / rho
        M2 = q / (k * P)
        f = f_mult * cb.friction_haaland(G * D / mu, 0.0) * L_D * _D / (2.0 * D)
        return q * (_A * (ratio - 1.0) / area(x) - f * (1.0 + (k - 1.0) * M2)) / (1.0 - M2)

    def sonic(A: float) -> float:
        return float(_solver_tools.sonic_static_pressure(T0, m / A, _AIR).P)

    throat = sonic(_A)
    throat += cb.channel_entry_head(m, throat, T0, _X, _A, 0.0).dP
    x, P, star = 1.0, 1.0e5, sonic(_A * ratio)
    if star > P / 1.02:
        P = max(P, star * (1.0 + 1e-9))
        by_P = solve_ivp(
            lambda p, y: [1.0 / slope(y[0], p)], (P, 1.03 * star), [1.0], rtol=1e-9, atol=1e-11,
            events=_at_inlet,
        )  # fmt: skip
        x, P = float(by_P.y[0, -1]), float(by_P.t[-1])
        if x > 1.0:  # sonic at the inlet instead
            return throat

    def held(x: float, y: np.ndarray) -> float:
        return y[0] - 1.0001 * sonic(area(x))

    held.terminal = True
    if x > 1e-12:
        back = solve_ivp(
            lambda x, y: [slope(x, y[0])], (x, 0.0), [P], rtol=1e-9, atol=1e-4, events=held
        )
        if back.status == 1:
            return throat
        P = float(back.y[0, -1])
    return P + cb.channel_entry_head(m, P, T0, _X, _A, 0.0).dP


def _at_inlet(p: float, y: np.ndarray) -> float:
    return y[0]


_at_inlet.terminal = True


def _exact(ratio: float, L_D: float, PR: float, f_mult: float = 1.0, T0: float = 300.0) -> float:
    at_most = min(1.0, ratio) * _A * PR * 1.0e5 * 0.0405 / math.sqrt(T0)
    return brentq(
        lambda m: _needed(m, ratio, L_D, f_mult, T0) - PR * 1.0e5, 0.02 * at_most, at_most,
        rtol=1e-7,
    )  # fmt: skip


@pytest.mark.parametrize(
    ("ratio", "L_D", "f_mult", "PR", "before"),
    [
        (1.25, 20.0, 1.0, 1.2, 1.2),
        (1.25, 80.0, 1.0, 2.0, 3.8),
        (1.25, 80.0, 1.0, 4.0, 4.1),  # sonic at the outlet
        (2.0, 80.0, 1.0, 1.2, 11.3),
        (0.5, 80.0, 1.0, 2.0, -1.4),
        (0.8, 80.0, 1.0, 2.0, -1.8),
        (0.6, 40.0, 2.8, 3.9, None),  # sonic at the outlet
        (1.5, 20.0, 1.0, 3.0, None),  # sonic at the inlet
    ],
)
def test_a_long_taper_passes_the_flow_of_its_equations(
    ratio: float, L_D: float, f_mult: float, PR: float, before: float | None
) -> None:
    """``before``: the error in % until now. Of 300 random tapers (area 0.5 to 2,
    L/D 2 to 80, friction 0.5 to 3 times, pressure ratio to 4) the largest error
    is 0.64 %, the median 0.03 %."""
    for reverse in (False, True):
        m = _solve(_net(ratio, L_D, PR, f_mult=f_mult, reverse=reverse))[1]["d0.m_dot"]
        assert abs(m) == pytest.approx(_exact(ratio, L_D, PR, f_mult), rel=5e-3)


@pytest.mark.parametrize("surface", ["smooth", "ribs", "pins"])
@pytest.mark.parametrize("ratio", [0.5, 0.7, 1.5, 2.0])
@pytest.mark.parametrize("PR", [1.05, 2.0])
def test_one_taper_is_eight(PR: float, ratio: float, surface: str) -> None:
    """Up to 15 % apart at twice the area before. (A choked smooth one in 16 takes
    20 s from cold.)"""
    m = [_solve(_net(ratio, 30.0, PR, surface=surface, n=n))[1]["d0.m_dot"] for n in (1, 8)]
    assert m[0] == pytest.approx(m[1], rel=7e-3)


@pytest.mark.parametrize("surface", ["smooth", "ribs", "pins"])
@pytest.mark.parametrize("ratio", [0.5, 2.0])
def test_the_regimes_meet_at_low_speed(ratio: float, surface: str) -> None:
    """The incompressible friction is by section too, and the gap goes as the
    pressure drop."""
    gap = []
    for dp in (20.0, 200.0):
        m = [
            _solve(_net(ratio, 40.0, 1.0 + dp / 1e5, regime=x, surface=surface))[1]["d0.m_dot"]
            for x in ("compressible", "incompressible")
        ]
        gap.append(abs(m[1] / m[0] - 1.0))
    if surface == "pins":  # its last row is marched on its own, in finer cells
        assert gap[0] < 1e-3
        return
    assert gap[0] < 2e-4
    assert gap[0] < 0.2 * gap[1]


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
def test_an_entry_loses_the_heads_of_its_own_section(regime: str) -> None:
    """K heads at the speed the gas enters with, not at the far end's: at 20 Pa
    both regimes, so the loss is K rho u^2 / 2 by hand."""
    ratio, K = 0.5, 2.0
    for surface in ("smooth", "ribs"):
        kw = {"regime": regime, "f_mult": 1e-9, "surface": surface}
        m = _solve(_net(ratio, 2.0, 1.0 + 2e-4, entry_K=K, **kw))[1]["d0.m_dot"]
        rho = cb.density(300.0, 1.0e5, _X)
        want = 20.0 / (0.5 / rho * (1.0 / (ratio * _A) ** 2 + K / _A**2))
        assert m**2 == pytest.approx(want, rel=1e-3)


@pytest.mark.parametrize("PR", [1.02, 1.5, 4.0])
@pytest.mark.parametrize("ratio", [0.6, 1.6])
@pytest.mark.parametrize("surface", ["smooth", "ribs", "pins"])
@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
def test_the_rows_slopes(regime: str, surface: str, ratio: float, PR: float) -> None:
    if regime == "incompressible" and PR > 2.0:
        pytest.skip("no incompressible flow")
    s, r = _solve(_net(ratio, 30.0, PR, surface=surface, regime=regime, n=2))
    x = np.array(r["__x_solution__"])
    x = x * (1.0 + 1e-4 * np.sin(np.arange(x.size)))  # off the root
    J = s._residuals_and_jacobian(x)[1].toarray()  # noqa: SLF001
    assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-6


def _march(
    v: list[float], A_in: float, A_out: float, X: list[float] = _X, cells: int = cb.DUCT_MARCH_CELLS
) -> cb.MarchRise:
    """From m, P, both ends' T0 and the friction K: phi = K (m / A)^2."""
    m, P, T_in, T_out, K = v
    at = [cb.duct_march_station(k, cells) for k in range(cells + 1)]
    phi = [K * (m / (A_in + x * (A_out - A_in))) ** 2 for x in at]
    return cb.duct_march_rise(m, P, T_in, T_out, X, A_in, A_out, phi)


@pytest.mark.parametrize(
    ("ratio", "m", "T_in", "T_out", "K", "choked"),
    [
        (1.7, 0.08, 400.0, 400.0, 1.0, False),
        (0.6, 0.08, 400.0, 400.0, 1.0, False),
        (1.7, 0.08, 400.0, 700.0, 1.0, False),
        (0.6, 0.06, 900.0, 600.0, 1.0, False),
        (1.7, 0.30, 400.0, 400.0, 0.05, True),
        (1.7, 0.30, 400.0, 480.0, 0.05, True),
    ],
)
def test_the_marchs_slopes(
    ratio: float, m: float, T_in: float, T_out: float, K: float, choked: bool
) -> None:
    """By every input, held at the inlet's sonic pressure or not."""
    v = [m, 1.0e5, T_in, T_out, K]
    at = [cb.duct_march_station(k, 8) for k in range(9)]
    G = [m / (_A * (1.0 + x * (ratio - 1.0))) for x in at]
    r = _march(v, _A, ratio * _A)
    assert r.choked is choked
    by_phi = [float(d) for d in r.d_dphi]
    slopes = [
        r.d_dm + sum(2.0 * d * K * g * g / m for d, g in zip(by_phi, G, strict=True)),
        r.d_dP,
        r.d_dT_in,
        r.d_dT_out,
        sum(d * g * g for d, g in zip(by_phi, G, strict=True)),
    ]
    for i, slope in enumerate(slopes):
        up, down = list(v), list(v)
        h = 1e-5 * v[i]
        up[i] += h
        down[i] -= h
        fd = (_march(up, _A, ratio * _A).dP - _march(down, _A, ratio * _A).dP) / (2.0 * h)
        assert slope * v[i] == pytest.approx(fd * v[i], rel=1e-6, abs=1e-7 * v[1])
    to = np.array(cb.species.pure_species("CO2")) - np.array(_AIR)
    e = 1e-4
    X = [cb.mass_to_mole(list(np.array(_AIR) + s * e * to)) for s in (1.0, -1.0)]
    fd = (_march(v, _A, ratio * _A, X[0]).dP - _march(v, _A, ratio * _A, X[1]).dP) / (2.0 * e)
    assert float(np.dot(r.d_dY, to)) == pytest.approx(fd, rel=1e-5)


def test_a_duct_of_one_section_is_its_own_march() -> None:
    """The split adds up: one section, marched as a taper of nothing."""
    v = [0.15, 1.0e5, 400.0, 400.0, 2.0]
    assert _march(v, _A * (1.0 + 1e-12), _A).dP == pytest.approx(_march(v, _A, _A).dP, rel=1e-8)


@pytest.mark.parametrize("share", [0.3, 0.7, 0.9, 0.98])
def test_a_widening_duct_is_held_by_its_inlet_alone(share: float) -> None:
    """Where the section opens faster than friction (``share``) lets the gas
    speed up, Mach 1 is at the inlet, and the duct needs the throat's total
    pressure and no more. With each station's friction on top it asked for
    0.3 % more in ribs, and was not called choked."""
    ratio, T0, k = 1.25, 300.0, 1.4
    K = share * math.log(ratio) / k
    m = 2.0 * _A * 1.0e5 * 0.0405 / math.sqrt(T0)
    r = _march([m, 1.0e5, T0, T0, K], _A, ratio * _A)
    star = float(_solver_tools.sonic_static_pressure(T0, m / _A, _AIR).P)
    assert r.choked
    assert 1.0e5 + r.dP == pytest.approx(star, rel=1e-12)


def test_the_pressure_needed_rises_with_the_flow() -> None:
    """Through the choke, where the march goes over to the throat: one root."""
    need = []
    for m in np.linspace(0.15, 0.40, 400):
        r = _march([float(m), 1.0e5, 300.0, 300.0, 0.12], _A, 1.25 * _A)
        P = 1.0e5 + r.dP
        need.append(P + cb.channel_entry_head(float(m), P, 300.0, _X, _A, 0.0).dP)
    steps = np.diff(need)
    assert steps.min() > 0.0
    assert steps.max() < 3.0 * np.median(steps)


def test_eight_cells_are_enough_and_four_are_not() -> None:
    """Second order, no plateau: DUCT_MARCH_CELLS is where the largest error of
    the tapers is half a percent."""
    ratio, K = 2.0, 0.9
    v = [0.24, 1.0e5, 300.0, 300.0, K]
    fine = _march(v, _A, ratio * _A, cells=128).dP
    error = [abs(_march(v, _A, ratio * _A, cells=n).dP / fine - 1.0) for n in (4, 8, 16)]
    assert cb.DUCT_MARCH_CELLS == 8
    assert error[1] < 0.35 * error[0]
    assert error[2] < 0.35 * error[1]


@pytest.mark.parametrize("surface", ["smooth", "pins"])
def test_an_entry_loss_ahead_of_a_choked_inlet(surface: str) -> None:
    """K heads on top of the throat's total pressure, in a widening duct too. The
    first pin row's choke left them out: 4.5 % too much at K 0.5, and a smooth inlet at Mach 1 reported
    the far reservoir's 0.33."""
    K, PR = 0.5, 4.0
    flow = {}
    for k in (0.0, K):
        s, r = _solve(_net(2.0, 1.4, PR, surface=surface, entry_K=k))
        flow[k] = r["d0.m_dot"]
        assert r["d0.choked"] == 1.0
        x = np.array(r["__x_solution__"]) * (1.0 + 1e-5)
        J = s._residuals_and_jacobian(x)[1].toarray()  # noqa: SLF001
        assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-6
        last = r
    if surface == "smooth":
        assert last["d0.mach_in"] == last["d0.M_in_duct"] == 1.0
    # The same Mach number ahead of the throat, so flow and total go together.
    G = flow[0.0] / _A
    P = float(_solver_tools.sonic_static_pressure(300.0, G, _AIR).P)
    if surface == "pins":
        P = float(_solver_tools.approach_static_pressure(PR * 1e5, 300.0, G, _AIR, False).P)
    with_loss = P + cb.channel_entry_head(flow[0.0], P, 300.0, _X, _A, K).dP
    assert flow[K] == pytest.approx(flow[0.0] * PR * 1e5 / with_loss, rel=1e-6)


@pytest.mark.parametrize("m", [0.0, 1e-9])
def test_at_rest_each_stations_friction_has_its_own_temperature(m: float) -> None:
    """It took the outlet's in all of them at exactly no flow: 5 times the slope at
    the inlet of a duct from 300 to 1500 K."""
    share = [0.5 * (a - b) for a, b in zip(*_neighbours(), strict=True)]
    T = [300.0 + 1200.0 * cb.duct_march_station(k, 8) for k in range(9)]
    r = cb.duct_march_rise(m, 1.0e5, 300.0, 1500.0, _X, _A, _A, [100.0] * 9)
    P_in = math.sqrt(1.0e10 + 2.0 * _R * 100.0 * sum(s * t for s, t in zip(share, T, strict=True)))
    assert r.dP == pytest.approx(P_in - 1.0e5, rel=1e-6)
    for d, s, t in zip(r.d_dphi, share, T, strict=True):
        assert d == pytest.approx(s * _R * t / P_in, rel=1e-5)
    x = [300.0, 1500.0]
    for i, slope in enumerate((r.d_dT_in, r.d_dT_out)):
        rise = []
        for h in (0.1, -0.1):
            y = list(x)
            y[i] += h
            rise.append(cb.duct_march_rise(m, 1.0e5, *y, _X, _A, _A, [100.0] * 9).dP)
        assert slope == pytest.approx((rise[0] - rise[1]) / 0.2, rel=1e-6)


def _neighbours() -> tuple[list[float], list[float]]:
    x = [cb.duct_march_station(k, 8) for k in range(9)]
    return [x[max(k - 1, 0)] for k in range(9)], [x[min(k + 1, 8)] for k in range(9)]


@pytest.mark.parametrize(
    ("ratio", "T_in", "K", "over"),
    [
        (1.75, 530.0, 1.83, 1.001),
        (1.45, 516.0, 1.55, 1.001),
        (2.05, 517.0, 1.79, 1.001),
        (1.0, 480.0, 1.2, 1.001),
        (0.7, 480.0, 1.2, 1.001),
    ],
)
def test_a_step_past_mach_1_that_friction_makes_up_for_is_no_choke(
    ratio: float, T_in: float, K: float, over: float
) -> None:
    """The heat's step, like the section's, can take more than the gas has before
    the same cell's friction gives it back. What was short was lost there, and
    the duct called choked: up to 21 % off in total pressure in 3,000 random
    ducts, now 6 %, in those choked inside."""
    m, T_out = 0.2, 300.0
    P = over * float(_solver_tools.sonic_static_pressure(T_out, m / (ratio * _A), _AIR).P)
    v = [m, P, T_in, T_out, K]
    r, fine = (_march(v, _A, ratio * _A, cells=n) for n in (8, 128))
    assert r.choked == fine.choked
    total = [P + x.dP + cb.channel_entry_head(m, P + x.dP, T_in, _X, _A, 0.0).dP for x in (r, fine)]
    assert total[0] == pytest.approx(total[1], rel=0.02)


def _with_entry(
    ratio: float, L_D: float, PR: float, K: float, T0: float = 300.0, **surface: object
) -> dict:
    g = _net(ratio, L_D, PR, T0=T0, entry_K=K)
    if surface:
        model = PinFinModel(**surface) if "N_rows" in surface else RibbedModel(**surface)
        g.elements["d0"].surface = ConvectiveSurface(area=0.02, model=model)
    return _solve(g)[1]


@pytest.mark.parametrize(
    ("ratio", "L_D", "PR", "K", "ribs", "mach"),
    [
        (1.3, 20.0, 1.6, 1.0, {}, 0.720),
        (1.2, 40.0, 2.0, 2.0, {}, 0.625),
        (1.0001, 5.0, 3.0, 2.0, {"e_D": 0.05, "p_e": 10.0, "W_H": 1.0}, 0.595),
    ],
)
def test_a_large_entry_loss_is_no_choke(
    ratio: float, L_D: float, PR: float, K: float, ribs: dict, mach: float
) -> None:
    """With K heads lost the total pressure a flow needs is not lowest at Mach 1, so
    a comparison of totals called ducts choked from Mach 0.69 on at K 1."""
    r = _with_entry(ratio, L_D, PR, K, **ribs)
    assert r["d0.choked"] == 0.0
    assert r["d0.M_in_duct"] == pytest.approx(mach, abs=2e-3)


@pytest.mark.parametrize(
    ("ratio", "PR", "K", "T0", "rows", "S_D"),
    [
        (1.5, 3.0, 2.0, 300.0, 8, 2.5),
        (1.594, 3.801, 4.0, 501.0, 2, 5.0),
        (1.3, 3.0, 3.0, 300.0, 1, 5.0),
    ],
)
def test_the_first_pin_row_holds_the_duct_behind_an_entry_loss(
    ratio: float, PR: float, K: float, T0: float, rows: int, S_D: float
) -> None:
    """Its gap is sonic, so the duct ahead of it has the static that goes with that,
    and K heads come on top: by hand. The loss was left out, or the choke missed:
    14 % too little in the second."""
    m = (r := _with_entry(ratio, 5.0, PR, K, T0, N_rows=rows, S_D=S_D))["d0.m_dot"]
    assert r["d0.choked"] == 1.0
    gap = (1.0 - 1.0 / S_D) * _A
    star = float(_solver_tools.sonic_static_pressure(T0, m / gap, _AIR).P)
    total = star + cb.channel_entry_head(m, star, T0, _X, gap, 0.0).dP
    ahead = float(_solver_tools.approach_static_pressure(total, T0, m / _A, _AIR, False).P)
    need = ahead + cb.channel_entry_head(m, ahead, T0, _X, _A, K).dP
    assert need == pytest.approx(PR * 1.0e5, rel=1e-6)
