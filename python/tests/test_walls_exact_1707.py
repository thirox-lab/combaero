"""Walls that share gas streams pass the heat of the streams' own equations (#1707)."""

from __future__ import annotations

import numpy as np
import pytest
from scipy.integrate import solve_bvp

import combaero as cb
from combaero import _solver_tools
from combaero.network import (
    ChannelElement,
    ConvectiveSurface,
    FlowNetwork,
    HeatLoss,
    MassFlowBoundary,
    NetworkSolver,
    PressureBoundary,
    ThermalWall,
    WallLayer,
)

_X = cb.species.dry_air()
_Y = list(cb.mole_to_mass(_X))
_T = np.linspace(200.0, 2000.0, 1801)
_H = np.array([cb.h_mass(float(t), _X) for t in _T])
_CP = np.array([cb.cp_mass(float(t), _X) for t in _T])


def _outlets(
    m: np.ndarray, turn: np.ndarray, T_in: np.ndarray, walls: list[tuple], guess: np.ndarray
) -> np.ndarray:
    """From turn m cp(T) dT/dx = sum UA (T_other - T), solved as it stands."""

    def rhs(_x: np.ndarray, T: np.ndarray) -> np.ndarray:
        q = np.zeros_like(T)
        for a, b, UA in walls:
            d = UA * (T[a] - (T[b] if b >= 0 else 500.0))
            q[a] -= d
            if b >= 0:
                q[b] += d
        return turn[:, None] * q / (m[:, None] * np.interp(T, _T, _CP))

    def ends(left: np.ndarray, right: np.ndarray) -> np.ndarray:
        return np.where(turn > 0.0, left, right) - T_in

    x = np.linspace(0.0, 1.0, 41)
    first = np.where(turn > 0.0, T_in, guess)[:, None]
    last = np.where(turn > 0.0, guess, T_in)[:, None]
    r = solve_bvp(rhs, ends, x, first * (1.0 - x) + last * x, tol=1e-6, max_nodes=20000)
    assert r.success
    return np.where(turn > 0.0, r.y[:, -1], r.y[:, 0])


@pytest.mark.parametrize(("size", "off"), [(1.0, 0.004), (10.0, 0.015), (40.0, 0.02)])
def test_against_the_equations_with_cp_of_T(size: float, off: float) -> None:
    """Three to six streams at up to ``size`` NTU a wall: the worst outlet, in the
    span of the temperatures. With one mean temperature for each stream 0.028,
    0.38 and 0.61 in 200 such sets."""
    rng = np.random.default_rng(11)
    worst = 0.0
    for _ in range(25):
        n = int(rng.integers(3, 7))
        m = 10.0 ** rng.uniform(-1.0, 1.0, n)
        turn, T = rng.choice([-1.0, 1.0], n), rng.uniform(300.0, 1500.0, n)
        pairs = [(int(rng.integers(0, i)), i) for i in range(1, n)]
        walls = [
            (a, b, size * float(rng.uniform(0.1, 1.0)) * 1000.0 * min(m[a], m[b])) for a, b in pairs
        ]
        walls.append((0, -1, size * 500.0 * float(m[0])))
        r = _solver_tools.wall_set_exchange_and_jacobian(
            [
                _solver_tools.WallOnStreams(
                    a, b, UA, 0.0, 0.0 if b >= 0 else np.inf,
                    T[a] - (T[b] if b >= 0 else 500.0), bool(b >= 0 and turn[a] != turn[b]),
                )
                for a, b, UA in walls
            ],
            [_solver_tools.SharedStream(*g, _X) for g in zip(m, T, strict=True)],
        )  # fmt: skip
        got = np.array(r.T_out)
        low, high = min(500.0, T.min()), max(500.0, T.max())
        assert low - 1e-6 < got.min() and got.max() < high + 1e-6
        want = _outlets(m, turn, T, walls, got)
        worst = max(worst, float(np.abs(got - want).max()) / (high - low))
    assert worst < off


@pytest.mark.parametrize("m", [3e-6, 1e-4])
def test_a_duct_beside_a_cooled_one_stays_within_what_surrounds_it(m: float) -> None:
    """1200 K gas beside 1500 K gas that a 300 K wall cools left at 216 K."""
    g = FlowNetwork()
    for k, T in enumerate((1500.0, 1200.0)):
        g.add_node(MassFlowBoundary(f"a{k}", m_dot=m, Tt=T, Y=_Y))
        g.add_node(PressureBoundary(f"b{k}", Pt=101325.0, Tt=300.0, Y=_Y))
        surface = ConvectiveSurface(area=0.05)
        g.add_element(ChannelElement(f"d{k}", f"a{k}", f"b{k}", 1.0, 0.02, surface=surface))
    layers = [WallLayer(1e-3, 20.0)]
    g.add_wall(ThermalWall("w", "d0", "d1", layers=layers))
    g.add_wall(ThermalWall("o", "d0", None, side_b=HeatLoss(T_ext=300.0, h=1000.0), layers=layers))
    r = NetworkSolver(g).solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    for k in range(2):
        assert 300.0 - 1e-5 < r[f"d{k}.Tt_out"] < 1500.0


def test_the_effectiveness_of_a_wall_beside_others_is_its_own() -> None:
    """Heat of its neighbours passes through it too, also where its own inlets
    are equally warm: by that heat it came out at 82 and -82."""

    def solved(T_b: float, outer: bool) -> dict:
        g = FlowNetwork()
        for k, T in (("a", 500.0), ("b", T_b)):
            g.add_node(MassFlowBoundary(f"{k}i", m_dot=2e-3, Tt=T, Y=_Y))
            g.add_node(PressureBoundary(f"{k}o", Pt=101325.0, Tt=300.0, Y=_Y))
            surface = ConvectiveSurface(area=0.05)
            g.add_element(ChannelElement(k, f"{k}i", f"{k}o", 0.5, 0.02, surface=surface))
        layers = [WallLayer(1e-3, 20.0)]
        g.add_wall(ThermalWall("shared", "a", "b", layers=layers))
        if outer:
            side = HeatLoss(T_ext=1500.0, h=1000.0)
            g.add_wall(ThermalWall("outer", "a", None, side_b=side, layers=layers))
        r = NetworkSolver(g).solve(timeout=30.0)
        assert r["__success__"], r["__message__"]
        return r

    own = solved(300.0, False)["shared.effectiveness"]
    for T_b in (300.0, 499.0, 500.0, 501.0):
        r = solved(T_b, True)
        assert r["shared.Q"] > 100.0
        assert r["shared.effectiveness"] == pytest.approx(own, rel=0.1)
