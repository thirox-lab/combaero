"""A recirculation loop without flow reports its supply's gas (#1637).

Nothing sets the temperature or composition of a loop nothing flows round: its
flows are rounding, and any temperature closed the torn node's row. A loop of
three plenums on one 500 K tank converged, reported as a success, at 58 to
27,530 K by the start, and one on a methane tank held air.

The report now gives such a loop the gas that would reach it from its supply.
The solution itself stays the one the solver found, and a real flow, however
small, keeps its own mix.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    CombustorNode,
    CompressorElement,
    ConvectiveSurface,
    FlowNetwork,
    MassFlowBoundary,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    ThermalWall,
    WallLayer,
)
from combaero.network._eval_context import EvalContext

_AIR = list(cb.mole_to_mass(cb.species.dry_air()))

#: A network with no flow at all has no balance to close. Its rounding flows,
#: about 1e-13 kg/s through wide holes, carry the outlet's gas in and the
#: reported gas out: 1.8e-7 W on the x86 runners, over the guard's 1e-7 W.
_NOTHING_FLOWS = pytest.mark.no_closure_check


def _orifice(g: FlowNetwork, eid: str, a: str, b: str, d: float = 0.01) -> None:
    g.add_element(OrificeElement(eid, a, b, Cd=0.7, diameter=d, correlation="fixed"))


def _tank(g: FlowNetwork, nid: str, Tt: float, Pt: float = 2e5) -> None:
    g.add_node(PressureBoundary(nid, Pt=Pt, Tt=Tt, Y=_AIR))


def _ring(g: FlowNetwork, channels: bool = False) -> None:
    """N1 -> N2 -> N3 -> N1, the tear at one of them; nothing drives it."""
    for n in ("N1", "N2", "N3"):
        g.add_node(PlenumNode(n))
    for eid, a, b in (("a", "N1", "N2"), ("b", "N2", "N3")):
        if channels:
            g.add_element(ChannelElement(eid, a, b, length=1.0, diameter=0.02))
        else:
            _orifice(g, eid, a, b)
    _orifice(g, "c", "N3", "N1")


def _fed(channels: bool = False) -> FlowNetwork:
    g = FlowNetwork()
    _tank(g, "tank", 500.0)
    _ring(g, channels)
    _orifice(g, "feed", "tank", "N1", 0.005)
    return g


def _two_tanks() -> FlowNetwork:
    g = _fed()
    _tank(g, "tank2", 900.0)
    _orifice(g, "feed2", "tank2", "N2", 0.005)
    return g


def _behind_a_dead_end() -> FlowNetwork:
    g = FlowNetwork()
    _tank(g, "tank", 500.0)
    g.add_node(PlenumNode("M"))
    _ring(g)
    _orifice(g, "f1", "tank", "M")
    _orifice(g, "f2", "M", "N1")
    return g


def _outlet_only() -> FlowNetwork:
    g = FlowNetwork()
    _tank(g, "out", 650.0)
    _ring(g)
    _orifice(g, "o", "N2", "out")
    return g


def _on_a_flowing_plenum() -> FlowNetwork:
    """The loop hangs on M, through which 400 K and 1000 K streams run to a
    300 K outlet: its supply is M's mix, no boundary's Tt."""
    g = FlowNetwork()
    _tank(g, "cold", 400.0, 2.1e5)
    _tank(g, "hot", 1000.0, 2.1e5)
    _tank(g, "out", 300.0, 1.9e5)
    g.add_node(PlenumNode("M"))
    _ring(g)
    _orifice(g, "e1", "cold", "M")
    _orifice(g, "e2", "hot", "M", 0.006)
    _orifice(g, "e3", "M", "out")
    _orifice(g, "feed", "M", "N1", 0.005)
    return g


def _nudged(s: NetworkSolver, seed: int) -> None:
    build = s._build_x0  # noqa: SLF001
    rng = np.random.default_rng(seed)

    def nudged() -> np.ndarray:
        x = np.array(build(), dtype=float)
        return x * (1.0 + 1e-3 * rng.normal(size=x.size)) if seed else x

    s._build_x0 = nudged  # type: ignore[method-assign]  # noqa: SLF001


def _solve(net: FlowNetwork, seed: int = 0, must: bool = True) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(net)
    _nudged(s, seed)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=30)
    assert r["__success__"] or not must, r["__message__"]
    return s, r


def _scaled(net: FlowNetwork, P: float, d: float) -> FlowNetwork:
    for n in net.nodes.values():
        if isinstance(n, PressureBoundary):
            n.Pt *= P
    for e in net.elements.values():
        if isinstance(e, OrificeElement | ChannelElement):
            e.diameter *= d
    return net


def _on_a_compressor(plenum: bool) -> FlowNetwork:
    g = FlowNetwork()
    _tank(g, "tank", 500.0)
    _ring(g)
    to = "D" if plenum else "N1"
    if plenum:
        g.add_node(PlenumNode("D"))
        _orifice(g, "in", "D", "N1")
    g.add_element(CompressorElement("feed", "tank", to, pressure_ratio=2.0, eta_is=0.8))
    return g


def _with_a_shut_source() -> FlowNetwork:
    g = _fed()
    g.add_node(MassFlowBoundary("shut", m_dot=0.0, Tt=900.0, Y=_AIR))
    _orifice(g, "s", "shut", "N1")
    return g


def _with_an_outlet() -> FlowNetwork:
    """An outlet at the tank's pressure: declared to take gas, not to give it."""
    g = _fed()
    _tank(g, "out", 900.0)
    _orifice(g, "o", "N2", "out")
    return g


def _behind_a_shut_line() -> FlowNetwork:
    g = _fed()
    g.add_node(MassFlowBoundary("shut", m_dot=0.0, Tt=900.0, Y=_AIR))
    g.add_node(PlenumNode("D"))
    _orifice(g, "s1", "shut", "D")
    _orifice(g, "s2", "D", "N1")
    return g


def _outlet_beyond_a_plenum() -> FlowNetwork:
    g = FlowNetwork()
    _tank(g, "out", 650.0)
    _ring(g)
    g.add_node(PlenumNode("D"))
    _orifice(g, "o1", "N2", "D")
    _orifice(g, "o2", "D", "out")
    return g


def _through_an_injection_at_zero() -> FlowNetwork:
    g = FlowNetwork()
    _tank(g, "tank", 500.0)
    g.add_node(MassFlowBoundary("inject", m_dot=0.0, Tt=900.0, Y=_AIR))
    _ring(g)
    _orifice(g, "f1", "tank", "inject")
    _orifice(g, "f2", "inject", "N1")
    return g


def _two_loops_in_series() -> FlowNetwork:
    """The tank on the second loop, the elements between declared away from it."""
    g = FlowNetwork()
    _tank(g, "tank", 500.0)
    _ring(g)
    for n in ("P1", "P2", "P3"):
        g.add_node(PlenumNode(n))
    for eid, a, b in (("d", "P1", "P2"), ("e", "P2", "P3"), ("f", "P3", "P1")):
        _orifice(g, eid, a, b)
    _orifice(g, "link", "N2", "P1")
    _orifice(g, "feed", "tank", "P2", 0.005)
    return g


@_NOTHING_FLOWS
@pytest.mark.parametrize("scale", [(1.0, 1.0), (15.0, 1.0), (15.0, 20.0), (1.0, 0.1)])
@pytest.mark.parametrize(
    ("make", "T"),
    [
        (_fed, 500.0),
        (lambda: _fed(channels=True), 500.0),
        (_behind_a_dead_end, 500.0),
        (_outlet_only, 650.0),
        (_outlet_beyond_a_plenum, 650.0),
        (_with_an_outlet, 500.0),
        (_with_a_shut_source, 500.0),
        (_behind_a_shut_line, 500.0),
        (_through_an_injection_at_zero, 500.0),
        (_two_loops_in_series, 500.0),
    ],
    ids=[
        "orifices",
        "channels",
        "behind_a_dead_end",
        "outlet_only",
        "outlet_beyond_a_plenum",
        "with_an_outlet",
        "shut_source",
        "shut_line",
        "injection_at_zero",
        "two_loops",
    ],
)
def test_a_dead_loop_reports_its_supplys_gas(make, T: float, scale: tuple[float, float]) -> None:
    """Every node of the region, from every start that solves, at any size."""
    solved = 0
    for seed in range(4):
        s, r = _solve(_scaled(make(), *scale), seed, must=False)
        if r["__success__"]:
            solved += 1
            for n, node in s.network.nodes.items():
                # An injection at zero is a plain node of the line.
                if not node.is_flow_boundary or n == "inject":
                    assert r[f"{n}.Tt"] == pytest.approx(T, rel=1e-9), (seed, n)
                    assert r[f"{n}.T"] == pytest.approx(T, rel=1e-9), (seed, n)
    assert solved or scale[0] > 1.0  # at 30 bar few starts solve at all


@_NOTHING_FLOWS
@pytest.mark.parametrize("plenum", [False, True])
def test_a_dead_loop_behind_a_compressor_holds_the_compressed_gas(plenum: bool) -> None:
    """What a vanishing leak would bring: the compressor's outlet, 631 K, also
    with a plenum between (which has no flow, for all the pressure rise)."""
    for seed in range(4):
        _, r = _solve(_on_a_compressor(plenum), seed)
        for n in ("N1", "N2", "N3"):
            assert r[f"{n}.Tt"] == pytest.approx(631.37, abs=0.01)


@_NOTHING_FLOWS
def test_a_dead_loop_between_two_supplies_holds_equal_parts_of_both() -> None:
    """Undetermined between 500 and 900 K: equal masses, whatever the path."""
    X = list(cb.mass_to_mole(_AIR))
    h = 0.5 * (cb.h_mass(500.0, X) + cb.h_mass(900.0, X))
    T = cb.calc_T_from_h_mass(h, X, 700.0)
    solved = 0
    for seed in range(5):
        _, r = _solve(_two_tanks(), seed, must=False)
        if r["__success__"]:
            solved += 1
            for n in ("N1", "N2", "N3"):
                assert r[f"{n}.Tt"] == pytest.approx(T, rel=1e-9)
    assert solved


@_NOTHING_FLOWS
def test_a_dead_loop_reports_its_supplys_composition() -> None:
    """On a methane tank five of six starts reported air."""
    Y = [0.0] * len(_AIR)
    Y[list(cb.species.names).index("CH4")] = 1.0
    X = list(cb.mass_to_mole(Y))
    for seed in range(5):
        g = _fed()
        g.nodes["tank"].Y = Y
        _, r = _solve(g, seed, must=False)
        if r["__success__"]:
            assert r["N2.rho"] == pytest.approx(cb.density(500.0, 2e5, X), rel=1e-6)


@pytest.mark.parametrize("d", [1.0, 0.1, 1e-3])
def test_a_dead_loop_on_a_flowing_plenum_reports_its_gas(d: float) -> None:
    """The plenum's own flow from 0.1 kg/s down to 1e-7 of that."""
    solved = 0
    for seed in range(4):
        g = _on_a_flowing_plenum()
        for eid in ("e1", "e2", "e3"):
            g.elements[eid].diameter *= d
        _, r = _solve(g, seed, must=False)
        if r["__success__"]:
            solved += 1
            assert 500.0 < r["M.Tt"] < 700.0
            for n in ("N1", "N2", "N3"):
                assert r[f"{n}.Tt"] == pytest.approx(r["M.Tt"], rel=1e-9)
    assert solved


def _between_tanks(d: float) -> FlowNetwork:
    """A loop between two tanks and an outlet, all holes of diameter ~d."""
    g = FlowNetwork()
    _tank(g, "cold", 500.0, 2.1e5)
    _tank(g, "hot", 900.0, 2.1e5)
    _tank(g, "out", 300.0, 1.9e5)
    for n in ("N1", "N2", "N3"):
        g.add_node(PlenumNode(n))
    _orifice(g, "a", "N1", "N2", d)
    _orifice(g, "b", "N2", "N3", d)
    _orifice(g, "c", "N3", "N1", d)
    _orifice(g, "f1", "cold", "N1", d)
    _orifice(g, "f2", "hot", "N2", 0.8 * d)
    _orifice(g, "o", "N3", "out", d)
    _orifice(g, "main", "hot", "out", 0.02)
    return g


@pytest.mark.parametrize("d", [1e-4, 1e-5, 1e-6])
def test_a_small_real_flow_keeps_its_own_mix(d: float) -> None:
    """Down to 6e-11 kg/s beside a main flow: the temperatures of the same
    loop at 1 mm. (At 1 um the solve itself holds them to 1 % only.)"""
    _, big = _solve(_between_tanks(1e-3))
    _, small = _solve(_between_tanks(d))
    for n in ("N1", "N2", "N3"):
        assert small[f"{n}.Tt"] == pytest.approx(big[f"{n}.Tt"], rel=1e-2 if d < 1e-5 else 1e-4)


def test_an_imposed_flow_through_wide_holes_is_a_flow() -> None:
    """5e-7 kg/s of 900 K gas through 2 cm holes shows in no pressure. It
    leaves into a tank declared to feed the loop."""
    g = FlowNetwork()
    _tank(g, "tank", 500.0)
    _ring(g)
    g.add_node(MassFlowBoundary("f", m_dot=5e-7, Tt=900.0, Y=_AIR))
    _orifice(g, "in", "f", "N1", 0.02)
    _orifice(g, "ex", "tank", "N2", 0.02)
    for eid in ("a", "b", "c"):
        g.elements[eid].diameter = 0.02
    _, r = _solve(g)
    for n in ("N1", "N2", "N3"):
        assert r[f"{n}.Tt"] == pytest.approx(900.0, rel=1e-4)


def _at_one_pressure(g: FlowNetwork) -> set[str]:
    """The nodes at rest with every interior node at 2 bar."""
    s = NetworkSolver(g)
    x = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    for n, node in g.nodes.items():
        if not node.is_flow_boundary:
            for name in (f"{n}.P", f"{n}.Pt"):
                x[s.unknown_names.index(name)] = 2e5
    ctx = EvalContext()
    s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
    return set(s._gas_at_rest(x, ctx))  # noqa: SLF001


def test_a_loop_a_small_flow_passes_through_is_left_as_solved() -> None:
    """Two plenums with flow hold the loop, 1 um holes beyond them and 1 cm
    holes between: the stream through the loop shows in no pressure, and only
    mass conservation tells it from a loop at rest."""
    for ex, rest in ((("N2", "B"), set()), (("A", "B"), {"N1", "N2", "N3"})):
        g = FlowNetwork()
        _tank(g, "hot", 900.0, 2.1e5)
        _tank(g, "out", 300.0, 1.9e5)
        g.add_node(PlenumNode("A"))
        g.add_node(PlenumNode("B"))
        _ring(g)
        _orifice(g, "f", "hot", "A", 1e-6)
        _orifice(g, "o", "B", "out", 1e-6)
        _orifice(g, "in", "A", "N1")
        _orifice(g, "ex", *ex)  # the way on: through the loop, or past it
        assert _at_one_pressure(g) == rest


@_NOTHING_FLOWS
def test_the_solution_stays_the_solvers_own(monkeypatch: pytest.MonkeyPatch) -> None:
    """Only the report changes: the same x bit for bit with the rule off, and
    the same x again from it as a start."""
    runs = []
    for on in (True, False):
        with monkeypatch.context() as m:
            if not on:
                m.setattr(NetworkSolver, "_gas_at_rest", lambda *_a: {})
            runs.append([_solve(_two_tanks(), seed, must=False)[1] for seed in range(4)])
    assert any(r["__success__"] for r in runs[0])
    for new, old in zip(*runs, strict=True):
        assert new["__success__"] == old["__success__"]
        assert np.array_equal(new["__x_solution__"], old["__x_solution__"])
        if new["__success__"]:
            again = NetworkSolver(_two_tanks()).solve(x0=np.asarray(new["__x_solution__"]))
            assert again["__success__"], again["__message__"]
            assert again["N1.Tt"] == new["N1.Tt"]


@pytest.mark.parametrize("d", [0.005, 5e-4])
def test_a_boundary_at_zero_that_gas_passes_through_is_no_shut_line(d: float) -> None:
    """An injection at 0 kg/s, the first point of a sweep, in the line that
    feeds the loop's node with 900 K gas. Taken for shut, the loop's node read
    its outlet's 300 K."""
    g = FlowNetwork()
    _tank(g, "hot", 900.0, 2.1e5)
    _tank(g, "out", 300.0, 1.9e5)
    g.add_node(MassFlowBoundary("inject", m_dot=0.0, Tt=400.0, Y=_AIR))
    _ring(g)
    _orifice(g, "f", "hot", "inject", d)
    _orifice(g, "i", "inject", "N1", d)
    _orifice(g, "o", "N1", "out", d)
    _orifice(g, "main", "hot", "out", 0.02)
    _, r = _solve(g)
    for n in ("N1", "N2", "N3"):
        assert r[f"{n}.Tt"] == pytest.approx(900.0, rel=1e-6)


def test_a_dead_loop_on_its_own_torn_node_reports_that_nodes_gas() -> None:
    """The torn node carries the stream, the rest of the loop nothing: by the
    sign of its rounding it read the 300 K a node without inflow falls back to."""
    g = FlowNetwork()
    _tank(g, "hot", 900.0, 2.1e5)
    _tank(g, "out", 300.0, 1.9e5)
    _ring(g)
    _orifice(g, "f", "hot", "N1", 0.005)
    _orifice(g, "o", "N1", "out", 0.005)
    s, r = _solve(g)
    assert list(s._tear_index) == ["N1"]  # noqa: SLF001
    x = np.array(r["__x_solution__"], dtype=float)
    # Rounding that leaves N2 and N3 without inflow.
    x[s.unknown_names.index("a.m_dot")] = -1e-15
    x[s.unknown_names.index("c.m_dot")] = 1e-15
    x[s.unknown_names.index("b.m_dot")] = -0.0
    ctx = EvalContext()
    s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
    gas = s._gas_at_rest(x, ctx)  # noqa: SLF001
    assert set(gas) == {"N2", "N3"}
    assert [T for T, _ in gas.values()] == pytest.approx([900.0, 900.0], rel=1e-6)


@_NOTHING_FLOWS
def test_a_compressor_out_of_a_dead_loop_leaves_its_gas() -> None:
    """Crossed against its direction it compresses nothing: the 500 K of the
    tank it would deliver to, not 631 K."""
    solved = 0
    for seed in range(4):
        g = FlowNetwork()
        _tank(g, "tank", 500.0)
        _ring(g)
        g.add_element(CompressorElement("ex", "N2", "tank", pressure_ratio=2.0, eta_is=0.8))
        _, r = _solve(g, seed, must=False)
        if r["__success__"]:
            solved += 1
            assert r["N1.Tt"] == pytest.approx(500.0, rel=1e-9)
    assert solved


def test_a_walled_chamber_at_rest_takes_no_heat() -> None:
    """The hot stream beside it left at 1274 to 1468 K by the start, with the
    arbitrary gas of a loop at rest behind the wall (#1644)."""
    A = 1e-3
    solved = 0
    for seed in range(3):
        g = FlowNetwork()
        _tank(g, "tank", 500.0)
        g.add_node(PlenumNode("N1"))
        g.add_node(MomentumChamberNode("N2", area=A, Dh=0.03, surface=ConvectiveSurface(area=0.02)))
        g.add_node(PlenumNode("N3"))
        _orifice(g, "a", "N1", "N2")
        _orifice(g, "b", "N2", "N3")
        _orifice(g, "c", "N3", "N1")
        _orifice(g, "feed", "tank", "N1", 0.005)
        _tank(g, "hot", 1500.0, 2.05e5)
        _tank(g, "out", 300.0)
        g.add_node(PlenumNode("H"))
        g.add_element(
            ChannelElement(
                "h", "hot", "H", length=1.0, diameter=0.02,
                surface=ConvectiveSurface(area=0.06),
            )
        )  # fmt: skip
        _orifice(g, "x", "H", "out")
        g.add_wall(
            ThermalWall(id="w", element_a="N2", element_b="h", layers=[WallLayer(0.001, 20.0)])
        )
        _, r = _solve(g, seed, must=False)
        if not r["__success__"]:
            continue
        solved += 1
        assert r["H.Tt"] == pytest.approx(1500.0, abs=1e-6)
        assert abs(r["w.Q"]) < 1e-6
        assert r["w.T_hot"] == pytest.approx(1500.0, abs=1.0)
        for n in ("N1", "N2", "N3"):
            assert r[f"{n}.Tt"] == pytest.approx(500.0, rel=1e-6)
    assert solved


@_NOTHING_FLOWS
def test_a_dead_loop_with_a_combustor_reports_its_unburned_gas() -> None:
    solved = 0
    for seed in range(4):
        g = FlowNetwork()
        _tank(g, "tank", 500.0)
        g.add_node(CombustorNode("N1", method="complete"))
        g.add_node(PlenumNode("N2"))
        g.add_node(PlenumNode("N3"))
        _orifice(g, "a", "N1", "N2")
        _orifice(g, "b", "N2", "N3")
        _orifice(g, "c", "N3", "N1")
        _orifice(g, "feed", "tank", "N1", 0.005)
        s, r = _solve(g, seed, must=False)
        if r["__success__"]:
            solved += 1
            nd = s._last_solve_ctx.nodes["N1"]  # noqa: SLF001
            assert (nd.Tt, nd.T_unburned, nd.T_burned) == (500.0, 500.0, 500.0)
    assert solved
