"""Wall heat in the momentum of ribbed and pin-fin ducts (#1665).

Their row left it out: up to 53 % too much flow through a heated duct, and
Mach and choking at the inlet's temperature.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import brentq

import combaero as cb
from combaero import _solver_tools
from combaero.network import (
    ChannelElement,
    ConvectiveSurface,
    CrossflowSegmentElement,
    FlowNetwork,
    HeatLoss,
    LosslessConnectionElement,
    MassFlowBoundary,
    MomentumChamberNode,
    NetworkMixtureState,
    NetworkSolver,
    PinFinModel,
    PlenumNode,
    PressureBoundary,
    RibbedModel,
    ThermalWall,
    WallLayer,
)

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _fd_jacobian import fd_jacobian, scaled_error  # noqa: E402

_AIR = cb.species.dry_air_mass()
_X = cb.mass_to_mole(_AIR)
_D = 0.02
_A = math.pi / 4.0 * _D**2
_L = 0.6
_HOT, _COLD = (1500.0, 300.0), (300.0, 900.0)  # wall's surroundings, gas at the inlet


def _net(
    PR: float,
    T_ext: float | None,
    T_in: float = 300.0,
    *,
    pins: bool = False,
    f_mult: float = 1.0,
    n: int = 0,
    reverse: bool = False,
    h: float = 2000.0,
    ends: dict[str, object] | None = None,
) -> FlowNetwork:
    """A duct between two rest pressures (or the nodes ``ends``), its wall losing
    heat to ``T_ext``: a channel, or ``n`` crossflow segments."""
    g = FlowNetwork()
    k = max(n, 1)
    names = ["a", *(f"s{i}" for i in range(1, k)), "b"]
    names = names[::-1] if reverse else names
    for name in names:
        if ends and name in ends:
            g.add_node(ends[name])
        elif name in "ab":
            Pt = PR * 1.0e5 if name == "a" else 1.0e5
            g.add_node(PressureBoundary(name, Pt=Pt, Tt=T_in, Y=_AIR))
        else:
            g.add_node(PlenumNode(name))
    model = PinFinModel(N_rows=4) if pins else RibbedModel(e_D=0.05, p_e=10.0, W_H=1.0)
    for i in range(k):
        surface = ConvectiveSurface(area=0.0377 / k, model=model, f_multiplier=f_mult)
        if n:
            kw: dict = {"from_kappa": 0.0, "prev_seg": f"d{i - 1}"} if i else {}
            kw |= {"to_kappa": 0.0, "next_seg": f"d{i + 1}"} if i < k - 1 else {}
            e = CrossflowSegmentElement(f"d{i}", *names[i : i + 2], length=_L / k, area=_A, **kw)
            e.surface = surface
        else:
            e = ChannelElement("d0", *names, length=_L, diameter=_D, surface=surface)
        g.add_element(e)
        if T_ext is not None:
            g.add_wall(
                ThermalWall(
                    f"w{i}",
                    f"d{i}",
                    None,
                    side_b=HeatLoss(T_ext=T_ext, h=h),
                    layers=[WallLayer(1e-3, 20.0)],
                )
            )
    return g


def _solve(g: FlowNetwork) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(g)
    r = s.solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    return s, r


def _T_out(r: dict, T_in: float) -> float:
    """The exit's T0, from the flow and the wall's heat."""
    h = cb.h_mass(T_in, _X) - r["w0.Q"] / abs(r["d0.m_dot"])
    return cb.calc_T_from_h_mass(h, _X)


def _mach(G: float, P: float, T0: float) -> float:
    """Of the flux ``G`` at the static ``P`` and stagnation ``T0``."""

    def over(T: float) -> float:
        u = G / cb.density(T, P, _X)
        return cb.h_mass(T, _X) + 0.5 * u * u - cb.h_mass(T0, _X)

    T = brentq(over, 0.8 * T0, T0)
    return G / cb.density(T, P, _X) / cb.speed_of_sound(T, _X)


def _smooth(PR: float, T_in: float, T_out: float, f: float) -> tuple[float, float, float, bool]:
    """(m, M_in, M_exit, choked) of the smooth duct's Fanno-Rayleigh kernel with
    the Darcy factor ``f`` in the mean over its length."""
    rough = 1e-5
    mult = 1.0
    for _ in range(12):  # its own f depends on the flow
        k = cb.fanno_rayleigh_channel_flow(
            PR * 1.0e5, T_in, T_out, _X, 1.0e5, False, _L, _D, rough, "haaland", mult, -1.0, [],
            False,
        )  # fmt: skip
        T = np.linspace(T_in, T_out, 21)
        own = [cb.friction_haaland(k.G * _D / cb.viscosity(t, 1e5, _X), rough / _D) for t in T]
        mult = f / float(np.mean(own))
    return k.G * _A, k.M_in, k.M_exit, bool(k.choked)


@pytest.mark.parametrize("f_mult", [1.0, 0.1])
@pytest.mark.parametrize("PR", [1.05, 1.5, 4.0])
@pytest.mark.parametrize(("T_ext", "T_in"), [_HOT, _COLD])
def test_a_ribbed_duct_is_the_smooth_one_of_its_friction(
    T_ext: float, T_in: float, PR: float, f_mult: float
) -> None:
    """Independent: the smooth duct's kernel marches T and P along x. Up to 71 %
    too much flow before (PR 1.5, a tenth of the friction). Both have
    their factor follow the temperature."""
    r = _solve(_net(PR, T_ext, T_in, f_mult=f_mult))[1]
    T_out = _T_out(r, T_in)
    assert abs(T_out / T_in - 1.0) > 0.1
    m, M_in, M_exit, choked = _smooth(PR, T_in, T_out, r["d0.f"])
    assert r["d0.m_dot"] == pytest.approx(m, rel=4e-3)
    assert r["d0.M_in_duct"] == pytest.approx(M_in, rel=1.5e-2)
    assert r["d0.M_exit_duct"] == pytest.approx(M_exit, rel=4e-3)
    assert r["d0.choked"] == float(choked)
    assert r["d0.mach_out"] == pytest.approx(r["d0.M_exit_duct"], rel=1e-9)
    assert r["d0.rayleigh_in_momentum"] == 1.0


def _flow(PR: float, T_in: float, T_out: float, K: float, cells: int) -> float:
    """The flow from rest at ``PR`` bar into 1 bar, phi = K G^2."""

    def over(m: float) -> float:
        G = m / _A
        P = max(float(_solver_tools.sonic_static_pressure(T_out, G, _AIR).P), 1.0e5)
        P += cb.duct_march_rise(m, P, T_in, T_out, _X, _A, _A, [K * G * G] * (cells + 1)).dP
        return P + cb.channel_entry_head(m, P, T_in, _X, _A, 0.0).dP - PR * 1.0e5

    return brentq(over, 1e-6, 3.0, xtol=1e-13)


@pytest.mark.parametrize(
    ("PR", "T_in", "T_out", "K"),
    [(6.845, 1180.0, 286.0, 6.958), (2.412, 284.0, 1434.0, 4.204), (7.75, 592.0, 2272.0, 4.11)],
)
def test_the_steps_are_enough(PR: float, T_in: float, T_out: float, K: float) -> None:
    """The worst of 240 random ducts that are not sonic inside: a tenth of a percent at the default,
    not at half of it."""
    ref = _flow(PR, T_in, T_out, K, 200)
    error = [abs(_flow(PR, T_in, T_out, K, n) / ref - 1.0) for n in (cb.DUCT_MARCH_CELLS, 4)]
    assert error[0] < 1.2e-3 < error[1]


def test_without_heat_it_is_the_friction_rise() -> None:
    """The same value, and the two ends' slopes add up to its one."""
    m, P, T, phi = 0.08, 1.2e5, 450.0, 3.0e4
    a = cb.duct_friction_rise(m, P, T, _X, _A, phi)
    n = cb.DUCT_MARCH_CELLS
    at = [cb.duct_march_station(k, n) for k in range(n + 1)]
    b = cb.duct_march_rise(m, P, T, T, _X, _A, _A, [phi * (0.8 + 0.4 * x) for x in at])
    near = cb.duct_march_rise(m, P, T, T * (1.0 + 1e-7), _X, _A, _A, [phi] * (n + 1))
    assert b.dP == pytest.approx(a.dP, rel=1e-12) and not b.choked
    assert b.d_dm == pytest.approx(a.d_dm, rel=1e-12)
    assert near.dP == pytest.approx(a.dP, rel=1e-3)
    assert b.d_dT_in + b.d_dT_out == pytest.approx(a.d_dT, rel=1e-3)
    same = cb.duct_march_rise(m, P, T, T, _X, _A, _A, [phi] * (n + 1))
    assert same.d_dT_in == pytest.approx(near.d_dT_in, rel=1e-4)
    assert same.d_dphi == pytest.approx(near.d_dphi, rel=1e-4)
    assert sum(same.d_dphi) == pytest.approx(a.d_dphi, rel=1e-12)
    at_rest = cb.duct_march_rise(0.0, P, T, 2.0 * T, _X, _A, _A, [0.0] * (n + 1))
    assert at_rest.dP == 0.0


@pytest.mark.parametrize(
    ("m", "P", "T_in", "T_out", "K", "choked"),
    [
        (0.05, 1.3e5, 300.0, 700.0, 2.0, False),
        (0.05, 1.3e5, 900.0, 500.0, 2.0, False),
        (0.12, 1.5e5, 900.0, 420.0, 0.15, True),
        (0.12, 1.5e5, 900.0, 420.0, 0.0, True),  # what friction hides of the held state
    ],
)
def test_the_kernels_slopes(
    m: float, P: float, T_in: float, T_out: float, K: float, choked: bool
) -> None:
    """By every input, held at Mach 1 or not. Slopes were 6e-8 off at most in
    300 random ducts."""
    x = [m, P, T_in, T_out, *(c * K * (m / _A) ** 2 for c in (0.6, 0.9, 0.7, 1.0, 1.1))]

    def dP(v: list[float], X: list[float] = _X) -> float:
        return cb.duct_march_rise(*v[:4], X, _A, _A, v[4:]).dP

    r = cb.duct_march_rise(*x[:4], _X, _A, _A, x[4:])
    assert r.choked is choked
    slopes = [r.d_dm, r.d_dP, r.d_dT_in, r.d_dT_out, *r.d_dphi]
    for i, slope in enumerate(slopes):
        if x[i] == 0.0:
            continue
        h = 1e-5 * x[i]
        up, down = list(x), list(x)
        up[i] += h
        down[i] -= h
        fd = (dP(up) - dP(down)) / (2.0 * h)
        assert slope * x[i] == pytest.approx(fd * x[i], rel=1e-6, abs=1e-6 * P)
    # Along a change of composition, some of the air replaced by CO2.
    to = np.array(cb.species.pure_species("CO2")) - np.array(_AIR)
    e = 1e-4
    fd = (
        dP(x, cb.mass_to_mole(list(np.array(_AIR) + e * to)))
        - dP(x, cb.mass_to_mole(list(np.array(_AIR) - e * to)))
    ) / (2.0 * e)
    assert float(np.dot(r.d_dY, to)) == pytest.approx(fd, rel=1e-5)


def test_a_cooled_duct_short_of_its_choke_is_not_called_choked() -> None:
    """A jump back to hotter gas from a nearly sonic outlet, taken before the
    friction, passed Mach 1 there."""
    for PR, T_in, T_out, K in ((3.602, 680.0, 574.0, 2.617), (2.744, 1210.0, 836.0, 1.136)):
        m = _flow(PR, T_in, T_out, K, cb.DUCT_MARCH_CELLS)
        G = m / _A
        assert 0.9e5 < _solver_tools.sonic_static_pressure(T_out, G, _AIR).P < 1.0e5
        phi = [K * G * G] * (cb.DUCT_MARCH_CELLS + 1)
        assert not cb.duct_march_rise(m, 1.0e5, T_in, T_out, _X, _A, _A, phi).choked


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("PR", [1.2, 4.0])
def test_a_heated_chain_is_the_duct_it_divides(PR: float, reverse: bool) -> None:
    """Even heat; in 4 segments between stations."""
    kw = {"T_ext": 1.0e6, "h": 0.4, "reverse": reverse}
    one = _solve(_net(PR, **kw))[1]
    r = _solve(_net(PR, n=4, **kw))[1]
    assert _T_out(one, 300.0) > 380.0
    assert abs(r["d0.m_dot"]) == pytest.approx(abs(one["d0.m_dot"]), rel=1.2e-2 / PR)
    last = "d0" if reverse else "d3"
    assert r[f"{last}.choked"] == one["d0.choked"]
    assert r[f"{last}.M_exit_duct"] == pytest.approx(one["d0.M_exit_duct"], rel=2e-2)


@pytest.mark.parametrize("n", [0, 3])
def test_a_cooled_duct_chokes_inside(n: int) -> None:
    """Cooled more than its friction speeds it up, it is sonic ahead of its
    outlet: its flow goes with the inlet's pressure alone, the exit subsonic."""
    m = []
    for PR in (1.9, 2.2):
        r = _solve(_net(PR, 100.0, 1500.0, f_mult=0.1, h=1.0e5, n=n))[1]
        assert r["d0.choked"] == 1.0
        assert r[f"d{max(n - 1, 0)}.M_exit_duct"] < 0.96 + 0.05 * (n > 0)
        m.append(r["d0.m_dot"] / PR)
    assert m[1] == pytest.approx(m[0], rel=2e-3)


@pytest.mark.parametrize("pins", [False, True])
def test_into_a_plenum_and_a_chamber_its_total_is_at_its_own_exit(pins: bool) -> None:
    """The node's Pt is met by the exit's total pressure at the exit's T0."""
    for node in (PlenumNode("b"), MomentumChamberNode("b", area=_A)):
        g = _net(1.5, 1500.0, pins=pins, ends={"b": node})
        g.add_node(PressureBoundary("c", Pt=1.0e5, Tt=300.0, Y=_AIR))
        g.add_element(LosslessConnectionElement("l", "b", "c"))
        r = _solve(g)[1]
        T_out, G = _T_out(r, 300.0), r["d0.m_dot"] / _A
        assert r["b.Tt"] == pytest.approx(T_out, rel=1e-6) and T_out > 400.0
        P = float(_solver_tools.approach_static_pressure(r["b.Pt"], T_out, G, _AIR, False).P)
        M = _mach(G, P, T_out)
        assert M > 0.2
        assert r["d0.M_exit_duct"] == pytest.approx(M, rel=1e-6)


@pytest.mark.parametrize("pins", [False, True])
@pytest.mark.parametrize("n", [0, 2])
@pytest.mark.parametrize("PR", [1.5, 4.0])
@pytest.mark.parametrize(("T_ext", "T_in"), [_HOT, _COLD])
def test_network_slopes(T_ext: float, T_in: float, PR: float, n: int, pins: bool) -> None:
    s, r = _solve(_net(PR, T_ext, T_in, pins=pins, n=n))
    x = np.array(r["__x_solution__"])
    x = x * (1.0 + 1e-4 * np.sin(np.arange(x.size)))  # off the root
    J = s._residuals_and_jacobian(x)[1].toarray()  # noqa: SLF001
    assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-7


def test_network_slopes_of_a_mixed_gas() -> None:
    """Fed by two gases, the composition moves with the flow."""
    g = _net(1.5, 1500.0, ends={"a": PlenumNode("a")})
    for name, m, Y in (("m1", 0.02, _AIR), ("m2", 0.01, cb.species.pure_species("CO2"))):
        g.add_node(MassFlowBoundary(name, m_dot=m, Tt=300.0, Y=Y))
        g.add_element(LosslessConnectionElement(f"l{name}", name, "a"))
    s, r = _solve(g)
    x = np.array(r["__x_solution__"])
    x = x * (1.0 + 1e-3 * np.sin(np.arange(x.size)))
    J = s._residuals_and_jacobian(x)[1].toarray()  # noqa: SLF001
    assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-7


@pytest.mark.parametrize(("h", "f_mult"), [(2000.0, 1.0), (1.0e5, 1.0), (1.0e5, 0.2)])
@pytest.mark.parametrize("PR", [2.2, 4.0])
def test_a_cooled_pin_duct_is_held_by_its_first_gap(PR: float, h: float, f_mult: float) -> None:
    """The gas is hottest there: no number of rows passes more than the sonic
    flow of one gap at the inlet's state. Held at the last row only, two passed
    11 % more than one, 60 % with a fifth of the friction (review of #1672)."""
    X, T0 = _X, 1500.0
    m = []
    for rows in (1, 2, 3, 4, 8):
        g = _net(PR, 300.0, T0, h=h, pins=True, f_mult=f_mult)
        s = g.elements["d0"].surface
        g.elements["d0"].surface = ConvectiveSurface(
            area=s.area, model=PinFinModel(N_rows=rows), f_multiplier=f_mult
        )
        r = _solve(g)[1]
        m.append(r["d0.m_dot"])
    blockage = 1.0 - 1.0 / PinFinModel().S_D
    G = cb.fanno_sonic_mass_flux(PR * 1.0e5, T0, X)
    assert max(m) <= G * blockage * _A * (1.0 + 1e-6)
    assert all(b <= a * (1.0 + 1e-6) for a, b in zip(m, m[1:], strict=False))
    assert m[1] > 0.99 * m[0]  # the bound is at work


def test_the_slopes_with_a_heat_of_nothing() -> None:
    """At one T0 by chance, each end's slope is still its own: the friction's was
    split in halves."""
    from combaero.network.components import _DuctGas, _FrictionRise  # noqa: PLC0415

    e = _net(1.5, 1500.0).elements["d0"]
    wall = e._duct_wall(_A, _A)  # noqa: SLF001
    gas = NetworkMixtureState(P=1.4e5, Pt=1.5e5, Tt=400.0, m_dot=0.05, Y=_AIR)

    def term(T_in: float, T_out: float) -> _FrictionRise:
        gas.Tt = T_in
        return _FrictionRise(wall, 1.0, 0.05, 1.2e5, {}, _DuctGas(gas, "a", T_out, [("x", 1.0)]))

    t, h = term(400.0, 400.0), 0.04
    fd_in = (term(400.0 + h, 400.0).dP - term(400.0 - h, 400.0).dP) / (2 * h)
    fd_out = (term(400.0, 400.0 + h).dP - term(400.0, 400.0 - h).dP) / (2 * h)
    assert t.extra["a.Tt"] == pytest.approx(fd_in, rel=1e-5)
    assert t.extra["x"] == pytest.approx(fd_out, rel=1e-5)
    assert abs(t.extra["x"] - t.extra["a.Tt"]) > 0.1 * abs(t.extra["x"])


def test_without_a_wall_nothing_changes() -> None:
    r = _solve(_net(1.5, None))[1]
    assert "d0.rayleigh_in_momentum" not in r
    # A wall that lets 0.2 W through, 4 mK of the gas.
    same = _solve(_net(1.5, 1500.0, h=1e-6))[1]
    assert same["d0.m_dot"] == pytest.approx(r["d0.m_dot"], rel=1e-5)


@pytest.mark.parametrize("ratio", [0.6, 1.0 - 1e-7, 1.5])
@pytest.mark.parametrize("PR", [1.3, 4.0])
def test_a_heated_taper(PR: float, ratio: float) -> None:
    """Its slopes, and its report at its own exit's temperature: a taper of
    nothing has the constant segment's."""
    runs = {}
    for q in (1.0, ratio):
        g = _net(PR, 1500.0, n=1)
        e = CrossflowSegmentElement("d0", "a", "b", length=_L, area=_A, area_to=_A * q)
        e.surface = g.elements["d0"].surface
        g.elements["d0"] = e
        s, r = _solve(g)
        x = np.array(r["__x_solution__"]) * (1.0 + 1e-4)
        J = s._residuals_and_jacobian(x)[1].toarray()  # noqa: SLF001
        assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-7
        assert r["d0.rayleigh_in_momentum"] == 1.0
        assert r["d0.mach_out"] == pytest.approx(r["d0.M_exit_duct"], rel=1e-9)
        # The flux of that Mach number at the exit's static pressure and T0.
        T0, G = _T_out(r, 300.0), r["d0.m_dot"] / (_A * q)
        P = max(1.0e5, float(_solver_tools.sonic_static_pressure(T0, G, _AIR).P))
        assert r["d0.M_exit_duct"] == pytest.approx(_mach(G, P, T0), rel=1e-5)
        runs[q] = r
    if abs(ratio - 1.0) < 1e-3:
        for key in ("m_dot", "M_in_duct", "M_exit_duct", "mach_in", "choked"):
            assert runs[ratio][f"d0.{key}"] == pytest.approx(runs[1.0][f"d0.{key}"], rel=1e-5)


@pytest.mark.parametrize("rows", [1, 4, 10])
@pytest.mark.parametrize(("T_ext", "T_in"), [_HOT, _COLD])
def test_a_pin_duct_is_the_smooth_one_of_its_friction(T_ext: float, T_in: float, rows: int) -> None:
    """Below its choke, its rows' friction and heat spread along the duct. Their
    factor is here at the mean temperature: 2 % where that nearly trebles."""
    g = _net(1.05, T_ext, T_in, pins=True)
    s = g.elements["d0"].surface
    g.elements["d0"].surface = ConvectiveSurface(area=s.area, model=PinFinModel(N_rows=rows))
    r = _solve(g)[1]
    T_out, m = _T_out(r, T_in), r["d0.m_dot"]
    assert abs(T_out / T_in - 1.0) > 0.1 and r["d0.choked"] == 0.0
    law = g.elements["d0"]._surface_friction()  # noqa: SLF001
    mu = cb.viscosity(0.5 * (T_in + T_out), 1e5, _X)
    f = law.factor(m * law.D_c / (law.A_c * mu))[0]
    darcy = law.K * f * (_A / law.A_c) ** 2 * 2.0 * _D / _L
    assert m == pytest.approx(_smooth(1.05, T_in, T_out, darcy)[0], rel=2.5e-2)


def test_a_cooled_pin_duct_can_be_held_by_a_row_between(monkeypatch: pytest.MonkeyPatch) -> None:
    """Neither the first nor the last: 1.7 % more with those two alone."""
    from combaero.network import components  # noqa: PLC0415

    def flow() -> float:
        g = _net(2.059, 300.0, 1262.0, h=7640.0)
        g.elements["d0"].surface = ConvectiveSurface(
            area=0.0616, model=PinFinModel(N_rows=7), f_multiplier=0.909
        )
        return _solve(g)[1]["d0.m_dot"]

    held, real = flow(), components._PinThroat.__init__  # noqa: SLF001

    def ends_only(self: object, m: float, P: float, *args: object) -> None:
        real(self, m, P, *args)
        if 0.0 < args[-1] < 6.0 / 7.0:
            self.dP, self.d_dm_a, self.extra = 0.0, 0.0, {}

    monkeypatch.setattr(components._PinThroat, "__init__", ends_only)  # noqa: SLF001
    assert flow() > 1.01 * held


@pytest.mark.parametrize(
    ("ratio", "h", "PR"), [(0.5, 1.0e5, 4.0), (0.7, 2000.0, 2.0), (1.5, 1.0e5, 4.0)]
)
def test_a_cooled_pin_taper_holds_each_row_in_its_own_section(
    ratio: float, h: float, PR: float
) -> None:
    """One segment against one per row. Held by the outlet's gap in every row a
    contraction to a half passed 20 % too little (review of #1672)."""
    rows, T0 = 8, 1500.0
    m = []
    for n in (1, rows):
        g = _net(PR, 300.0, T0, pins=True, n=n, h=h)
        for i in range(n):
            old = g.elements[f"d{i}"]
            A = [_A * (1.0 + (ratio - 1.0) * k / n) for k in (i, i + 1)]
            kw: dict = {"from_kappa": 0.0, "prev_seg": f"d{i - 1}"} if i else {"entry_K": 0.0}
            kw |= {"to_kappa": 0.0, "next_seg": f"d{i + 1}"} if i < n - 1 else {}
            e = CrossflowSegmentElement(
                old.id, old.from_node, old.to_node, _L / n, A[0], area_to=A[1], **kw
            )
            e.surface = ConvectiveSurface(area=0.0377 / n, model=PinFinModel(N_rows=rows // n))
            g.elements[old.id] = e
        m.append(_solve(g)[1]["d0.m_dot"])
    assert m[0] == pytest.approx(m[1], rel=0.05)
