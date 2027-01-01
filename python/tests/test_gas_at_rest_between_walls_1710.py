"""Gas that hardly flows or stands still between several walls (#1710).

It carries heat from wall to wall. By the h of the end it last came from, or by a
conductance that faded next to rest, the answer hung on the rounding of no flow.
"""

from __future__ import annotations

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian, scaled_error

import combaero as cb
from combaero.network import (
    ChannelElement,
    ConvectiveSurface,
    FlowNetwork,
    MassFlowBoundary,
    NetworkSolver,
    PlenumNode,
    PressureBoundary,
    ThermalWall,
    WallLayer,
)
from combaero.network._eval_context import EvalContext

_AIR = cb.species.dry_air_mass()


def _duct(g: FlowNetwork, e: str, a: str, b: str, D: float, area: float | None = None) -> None:
    surface = {} if area is None else {"surface": ConvectiveSurface(area=area)}
    g.add_element(ChannelElement(e, a, b, length=0.5, diameter=D, **surface))


def _bridge(rows: int = 1, T_l: float = 300.0, T_r: float = 1100.0) -> FlowNetwork:
    """``rows`` ducts in a line, ends at one pressure and in gases of their own,
    between a hot duct and a cold one."""
    g = FlowNetwork()
    for k, T in (("h", 1500.0), ("c", 300.0)):
        g.add_node(MassFlowBoundary(f"{k}i", m_dot=1e-3, Tt=T, Y=_AIR))
        g.add_node(PressureBoundary(f"{k}o", Pt=1.0e5, Tt=300.0, Y=_AIR))
        _duct(g, k, f"{k}i", f"{k}o", 0.03, 0.02)
    ends = []
    for side, T in (("l", T_l), ("r", T_r)):
        g.add_node(PressureBoundary(f"s{side}", Pt=1.02e5, Tt=T, Y=_AIR))
        g.add_node(PlenumNode(side))
        g.add_node(PressureBoundary(f"o{side}", Pt=1.0e5, Tt=T, Y=_AIR))
        _duct(g, f"i{side}", f"s{side}", side, 0.01)
        _duct(g, f"e{side}", side, f"o{side}", 0.01)
        ends.append(side)
    line = ["h", *(f"b{i}" for i in range(rows)), "c"]
    for i in range(rows):
        g.add_node(PlenumNode(f"z{i}"))
        _duct(g, f"b{i}", "l", f"z{i}", 0.004, 0.005)
        _duct(g, f"t{i}", f"z{i}", "r", 0.004)
    for a, b in zip(line, line[1:], strict=False):
        g.add_wall(ThermalWall(f"{a}_{b}", a, b, layers=[WallLayer(1e-3, 20.0)], contact_area=5e-3))
    return g


@pytest.mark.parametrize("rows", [1, 2, 3])
def test_the_answer_does_not_depend_on_the_first_guess(rows: int) -> None:
    """The two branches differ in temperature only, so what crosses is next to
    nothing: between 1e-20 and 1e-10 kg/s, either way. With the fade at 1e-12 kg/s
    outlets differed by up to 880 K; by the h of the end it comes from by 78 K."""
    got = []
    for k in range(5):
        g = _bridge(rows, 700.0, 700.0)
        s = NetworkSolver(g)
        x = np.array(s._build_x0())  # noqa: SLF001
        x *= 1.0 + 1e-3 * (k > 0) * np.random.default_rng(k).normal(size=x.size)
        r = s.solve(x0=x if k else None, timeout=30.0)
        assert r["__success__"], r["__message__"]
        assert all(abs(r[f"b{i}.m_dot"]) < 1e-8 for i in range(rows))
        got.append((r["h.Tt_out"], r["c.Tt_out"]))
    assert np.ptp(got, axis=0).max() < 0.02
    assert got[0][0] < 1499.0 and got[0][1] > 301.0  # it does carry heat


def _at(s: NetworkSolver, m: float) -> np.ndarray:
    x = np.array(s._build_x0())  # noqa: SLF001
    for name, v in (("h", 1e-3), ("c", 1e-3), ("b0", m), ("t0", m)):
        x[s.unknown_names.index(f"{name}.m_dot")] = v
    return x


def test_the_heat_across_goes_through_rest_without_a_step() -> None:
    """300 K at one end and 1100 K at the other: the same heat at rest from either
    side, and little by little that of the gas that comes as it flows."""
    s = NetworkSolver(_bridge())

    def heat(m: float) -> float:
        ctx = EvalContext()
        s._propagate_states(_at(s, m), with_relay=False, ctx=ctx)  # noqa: SLF001
        return float(ctx.wall_results["h_b0"].Q)

    rest = heat(0.0)
    assert rest > 1.0
    for m in (1e-20, 1e-13, 1e-11):
        assert heat(m) == pytest.approx(rest, rel=1e-4)
        assert heat(-m) == pytest.approx(rest, rel=1e-4)
    flows = np.linspace(-1e-6, 1e-6, 81)
    q = np.array([heat(float(m)) for m in flows])
    assert np.abs(np.diff(q)).max() < 0.05 * rest


@pytest.mark.parametrize("m", [3e-9, -2e-8, 1e-7, -2.9e-7, 3.1e-7, 1e-6])
def test_the_slopes_as_it_comes_to_rest(m: float) -> None:
    s = NetworkSolver(_bridge(2))
    x = _at(s, m)
    x[s.unknown_names.index("b1.m_dot")] = -0.3 * m
    J = s._residuals_and_jacobian(x)[1].toarray()  # noqa: SLF001
    assert np.max(scaled_error(J, fd_jacobian(s, x), x)) < 1e-5


@pytest.mark.parametrize("rows", [2, 3])
def test_ducts_at_rest_side_by_side_count_by_what_flows_behind_them(rows: int) -> None:
    """300 K and 1100 K at their ends, each at rest from either: a neighbour at
    rest has the temperature of the end it last came from, and none of its own."""
    s = NetworkSolver(_bridge(rows))
    seen = []
    for way in np.ndindex(*(2,) * rows):
        x = _at(s, 0.0)
        for i, w in enumerate(way):
            for e in "bt":
                x[s.unknown_names.index(f"{e}{i}.m_dot")] = 1e-14 * (1.0 if w else -1.0)
        ctx = EvalContext()
        s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
        seen.append([float(ctx.wall_results[w].Q) for w in s.network.walls])
    assert seen[0][0] > 1.0
    assert np.ptp(seen, axis=0).max() < 1e-4 * seen[0][0]


@pytest.mark.parametrize("m", [4e-8, 1.2e-7])
def test_the_slopes_through_what_is_behind_its_walls(m: float) -> None:
    """The hot duct's inlet moves with its own flow, and the next duct is half at
    rest: the temperature the gas at rest is taken at moves with both."""
    g = _bridge(2)
    g.nodes["hi"].Tt = 600.0
    g.add_node(PlenumNode("hm"))
    hot = g.elements.pop("h")
    _duct(g, "warm", "hi", "hm", 0.03, 0.02)
    _duct(g, "h", "hm", "ho", 0.03, 0.02)
    assert hot.id == "h"
    g.add_node(PressureBoundary("gi", Pt=1.3e5, Tt=1800.0, Y=_AIR))
    g.add_node(PressureBoundary("go", Pt=1.0e5, Tt=300.0, Y=_AIR))
    _duct(g, "gas", "gi", "go", 0.03, 0.02)
    g.add_wall(ThermalWall("w", "gas", "warm", layers=[WallLayer(1e-3, 20.0)]))
    s = NetworkSolver(g)
    x = _at(s, m)
    for name, v in (("warm", 1e-3), ("gas", 0.05), ("b1", -0.4 * m), ("t1", -0.4 * m)):
        x[s.unknown_names.index(f"{name}.m_dot")] = v

    def T(z: np.ndarray) -> np.ndarray:
        ctx = EvalContext()
        s._propagate_states(z, with_relay=False, ctx=ctx)  # noqa: SLF001
        return np.array([float(ctx.rayleigh_exit[e][1]) for e in ("h", "c")])

    relay = s._propagate_states(x, with_relay=True, ctx=EvalContext())  # noqa: SLF001
    for name in ("warm", "b0", "b1", "h"):
        i = s.unknown_names.index(f"{name}.m_dot")
        step = np.zeros(x.size)
        step[i] = 1e-4 * abs(x[i])
        fd = (T(x + step) - T(x - step)) / (2.0 * step[i])
        # Each duct by itself: the hot one's slopes would hide the cold one's.
        for k, e in enumerate(("h", "c")):
            got = relay[f"__rayleigh_exit__{e}"].get(i, {"T": 0.0})["T"]
            assert got == pytest.approx(fd[k], rel=1e-3, abs=1e-6 / step[i]), (name, e)
