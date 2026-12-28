"""Heat and mixing cost a crossflow chain static pressure (#1640).

Gas heated at constant flow speeds up, and the momentum for it comes from the
static pressure: P + m^2 / (rho A^2) stays constant (Rayleigh flow). The
stations took both of their flows at the node's own density, so the step from
the arriving gas's density to the heated one was in no row: the static
pressure stayed flat, the total rose, and the second-law check refused chains
whose solve had converged. The arriving segment now carries that step, the
merge chamber's main face without side streams (C++
``chamber_merge_face_state``).
"""

from __future__ import annotations

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian
from scipy.optimize import brentq
from test_station_chain_jacobian_1157 import _net_error

import combaero as cb
from combaero.network import (
    ChannelElement,
    ConvectiveSurface,
    CrossflowSegmentElement,
    EnergyBoundary,
    FlowNetwork,
    MassFlowBoundary,
    NetworkMixtureState,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    RibbedModel,
    ThermalWall,
    WallLayer,
)
from combaero.network.components import _moving_static_T

_AIR = list(cb.species.dry_air_mass())
_X = list(cb.mass_to_mole(_AIR))
_A = 1e-3
_N = 4


def _fuel_rich() -> list[float]:
    """A gas of another molar mass than air: a jet of it changes the density
    at equal temperature too."""
    x = [0.5 * v for v in _X]
    x[cb.species_index_from_name("CO2")] += 0.5
    return list(cb.mole_to_mass(x))


def _chain(
    regime: str = "compressible",
    Q: float = 500.0,
    length: float = 0.05,
    feed: tuple[float | None, float] = (None, 1.06e5),
    P_out: float = 1e5,
    jets: bool = False,
    walls: bool = False,
    ribs: bool = False,
    taper: float = 0.0,
) -> FlowNetwork:
    """in -> n0 .. n3 -> out, ``Q`` on every station node. ``feed``: (flow or
    None, Pt). ``jets``: hot CO2-rich gas joins at n1, n2 bleeds. ``walls``:
    every segment heated by a 1500 K duct."""
    g = FlowNetwork()
    m, Pt = feed
    if m is None:
        g.add_node(PressureBoundary("in", Pt=Pt, Tt=600.0, Y=_AIR))
    else:
        g.add_node(MassFlowBoundary("in", m_dot=m, Tt=600.0, Y=_AIR))
    g.add_node(PressureBoundary("out", Pt=P_out, Tt=700.0, Y=_AIR))
    nodes = ["in", *(f"n{i}" for i in range(_N)), "out"]
    for i in range(_N):
        node = PlenumNode(f"n{i}")
        node.add_energy_boundary(EnergyBoundary(f"q{i}", Q=Q))
        g.add_node(node)
    ids = [f"s{i}" for i in range(_N + 1)]
    for i, (a, b) in enumerate(zip(nodes[:-1], nodes[1:], strict=True)):
        ends: dict = {}
        if i > 0:
            ends.update(from_kappa=0.75, prev_seg=ids[i - 1])
        if i < _N:
            ends.update(to_kappa=0.75, next_seg=ids[i + 1])
        area, area_to = _A * (1.0 - taper * i), _A * (1.0 - taper * (i + 1))
        seg = CrossflowSegmentElement(
            ids[i], a, b, length=length, area=area, area_to=area_to if taper else None,
            regime=regime, **ends,
        )  # fmt: skip
        if walls:
            model = {"model": RibbedModel(e_D=0.05, p_e=10.0, W_H=1.0)} if ribs else {}
            seg.surface = ConvectiveSurface(area=0.01, **model)
        g.add_element(seg)
    hole = {"Cd": 0.7, "diameter": 0.006, "correlation": "fixed"}
    if jets:
        g.add_node(PressureBoundary("side", Pt=1.2e5, Tt=1100.0, Y=_fuel_rich()))
        g.add_node(PressureBoundary("sink", Pt=0.9e5, Tt=300.0, Y=_AIR))
        g.add_element(OrificeElement("jet", "side", "n1", **hole))
        g.add_element(OrificeElement("bleed", "n2", "sink", **hole))
    if walls:
        g.add_node(PressureBoundary("hin", Pt=1.05e5, Tt=1500.0, Y=_AIR))
        g.add_node(PressureBoundary("hout", Pt=1e5, Tt=1500.0, Y=_AIR))
        g.add_node(PlenumNode("hp"))
        hot = ConvectiveSurface(area=0.03)
        g.add_element(ChannelElement("hot", "hin", "hp", length=0.3, diameter=0.03, surface=hot))
        g.add_element(
            OrificeElement("ho", "hp", "hout", Cd=0.7, diameter=0.02, correlation="fixed")
        )
        for i in range(_N + 1):
            layers = [WallLayer(1e-3, 20.0)]
            g.add_wall(ThermalWall(f"w{i}", "hot", ids[i], layers=layers, contact_area=0.006))
    return g


def _solve(g: FlowNetwork) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(g)
    r = s.solve(timeout=60)
    assert r["__success__"], r["__message__"]
    return s, r


def _impulse(P: float, Tt: float, m: float, regime: str = "compressible") -> float:
    """P + m^2 / (rho A^2), rho at the moving gas's static T."""
    state = NetworkMixtureState(P, P, Tt=Tt, m_dot=m, Y=_AIR)
    T = _moving_static_T(state, m, _A, regime == "incompressible").T
    return P + m**2 / (cb.density(T, P, _X) * _A**2)


@pytest.mark.parametrize(("Q", "dT"), [(300.0, 17.0), (1000.0, 56.0), (3000.0, 160.0)])
def test_a_heated_chain_is_rayleigh_flow(Q: float, dT: float) -> None:
    """The static pressure between the first and the last station against
    constant-area flow with heat, friction taken from the cold chain. It was
    flat but for friction."""
    m = 0.05
    r = _solve(_chain(Q=Q, feed=(m, 0.0), length=2e-4))[1]
    cold = _solve(_chain(Q=0.0, feed=(m, 0.0), length=2e-4))[1]
    P0, T0, T1 = r["n0.P"], r["n0.Tt"], r["n3.Tt"]
    assert dT < T1 - T0
    I0 = _impulse(P0, T0, m)
    exact = P0 - brentq(lambda P: _impulse(P, T1, m) - I0, 0.8 * P0, P0)
    friction = cold["n0.P"] - cold["n3.P"]
    assert friction < 0.02 * exact
    assert r["n0.P"] - r["n3.P"] - friction == pytest.approx(exact, rel=5e-3)


def test_the_incompressible_chain_is_its_low_mach_limit() -> None:
    """There each density is at T0 and its own node's pressure."""
    m = 0.05
    r = _solve(_chain("incompressible", Q=1000.0, feed=(m, 0.0), length=1e-6))[1]
    drop = 0.0
    for a, b in zip(("n0", "n1", "n2"), ("n1", "n2", "n3"), strict=True):
        v = [1.0 / cb.density(r[f"{n}.Tt"], r[f"{b}.P"], _X) for n in (a, b)]
        drop += m**2 / _A**2 * (v[1] - v[0])
    assert drop > 300.0
    assert r["n0.P"] - r["n3.P"] == pytest.approx(drop, rel=1e-3)


@pytest.mark.parametrize("ribs", [False, True])
@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
def test_wall_heat_costs_momentum_once(regime: str, ribs: bool) -> None:
    """Whether the duct's own kernel carries the wall's heat (a smooth
    compressible one, to its own exit T0) or not: the impulse falls by the
    friction alone, the cold chain's scaled with m^2 T. The heat left out read
    25 to 50 % low, counted twice it would read as high."""
    hot = _solve(_chain(regime, Q=0.0, walls=True, ribs=ribs))[1]
    g = _chain(regime, Q=0.0, walls=True, ribs=ribs)
    g.walls.clear()
    cold = _solve(g)[1]

    def lost(r: dict) -> float:
        m = r["s0.m_dot"]
        return _impulse(r["n0.P"], r["n0.Tt"], m, regime) - _impulse(
            r["n3.P"], r["n3.Tt"], m, regime
        )

    T_mean = 0.5 * (hot["n0.Tt"] + hot["n3.Tt"])
    scale = (hot["s0.m_dot"] / cold["s0.m_dot"]) ** 2 * T_mean / 600.0
    assert hot["n3.Tt"] - hot["n0.Tt"] > 10.0
    assert lost(hot) == pytest.approx(scale * lost(cold), rel=0.06)


@pytest.mark.parametrize("Q", [300.0, 1000.0, 3000.0])
@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
def test_the_total_pressure_falls_along_a_heated_chain(regime: str, Q: float) -> None:
    """The issue's refusal: with little friction it rose with the heat."""
    m = 0.05
    r = _solve(_chain(regime, Q=Q, feed=(m, 0.0), length=2e-4))[1]
    Pt = []
    for i in range(_N):
        P, Tt = r[f"n{i}.P"], r[f"n{i}.Tt"]
        Pt.append(P + 0.5 * (_impulse(P, Tt, m, regime) - P))
    assert all(b < a for a, b in zip(Pt[:-1], Pt[1:], strict=True))
    assert not r["__second_law_failures__"]


_CASES = {
    "heat": {},
    "jets": {"jets": True},
    "walls": {"jets": True, "walls": True},
    "ribs": {"jets": True, "walls": True, "ribs": True},
    "taper": {"jets": True, "taper": 0.05},
}


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("case", list(_CASES))
@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
def test_the_segment_rows_meet_finite_differences(regime: str, case: str, reverse: bool) -> None:
    ends = {"feed": (None, 1e5), "P_out": 1.06e5} if reverse else {}
    s, r = _solve(_chain(regime, **_CASES[case], **ends))
    assert (r["s2.m_dot"] < 0.0) == reverse
    x = np.array(s._last_x)  # noqa: SLF001
    x *= 1.0 + 0.003 * np.random.default_rng(0).uniform(-1.0, 1.0, len(x))
    s._residuals(x)  # noqa: SLF001
    J = s._residuals_and_jacobian(x)[1].toarray()  # noqa: SLF001
    fd = fd_jacobian(s, x)
    err = np.max(_net_error(J, np.asarray(fd), np.asarray(fd.est, dtype=float), x), axis=1)
    rows = [
        i for i, (owner, _) in enumerate(s._row_kinds(x))  # noqa: SLF001
        if "CrossflowSegment" in owner
    ]  # fmt: skip
    assert len(rows) == _N + 1
    assert max(err[rows]) < 1e-7


def _term(m: float, T_own: float, T_node: float) -> object:
    g = _chain(feed=(0.05, 0.0))
    g.resolve_all_topology()
    seg = g.elements["s1"]
    own = NetworkMixtureState(1.01e5, 1.01e5, Tt=T_own, m_dot=m, Y=_AIR)
    node = NetworkMixtureState(1.0e5, 1.0e5, Tt=T_node, m_dot=m, Y=_AIR)
    pair = (own, node) if m >= 0.0 else (node, own)
    terms = seg._momentum_terms(*pair, {"s0": m, "s2": m})  # noqa: SLF001
    return next((t[0] for t in terms if t[5].startswith("gas")), None)


@pytest.mark.parametrize("sign", [1.0, -1.0])
def test_the_step_belongs_to_the_arriving_end(sign: float) -> None:
    """Zero for one gas, the mirror image reversed, and gone as m^2 at rest."""
    assert _term(sign * 0.05, 600.0, 600.0).dP == pytest.approx(0.0, abs=1e-7)
    full = _term(sign * 0.05, 600.0, 700.0)
    assert sign * full.dP > 500.0
    assert full.dP == pytest.approx(-_term(-sign * 0.05, 600.0, 700.0).dP, rel=1e-12)
    small = _term(sign * 0.05e-3, 600.0, 700.0)
    assert small.dP == pytest.approx(1e-6 * full.dP, rel=0.1)
    assert _term(0.0, 600.0, 700.0) is None


def test_the_starting_solve_uses_the_compressible_stations() -> None:
    """The incompressible stand-in differs from the solve it starts by O(M^2)
    of the heated drop, more than a short segment's whole drive."""
    g = _chain(Q=3000.0, length=4e-3, feed=(None, 1.2e5))
    s = NetworkSolver(g)
    seed = s._outlet_ref_incompressible_seed()  # noqa: SLF001
    assert seed is not None
    assert not any("_incompressible_p_ref" in e.__dict__ for e in g.elements.values())
    root = np.array(_solve(g)[0]._last_x)  # noqa: SLF001
    gap = [abs(seed[i] - root[i]) for i in (s._name_to_index[f"n{k}.Pt"] for k in range(_N))]  # noqa: SLF001
    drop = root[s._name_to_index["n0.Pt"]] - root[s._name_to_index["n3.Pt"]]  # noqa: SLF001
    assert max(gap) < 0.015 * drop  # at T0: 20 %, and no attempt reached the root
