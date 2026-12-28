"""A recirculation loop without flow holds its supply's gas (#1637).

Nothing sets the temperature or composition of a loop nothing flows round: its
flows are rounding, and any temperature closed the torn node's row. A loop of
three plenums on one 500 K tank converged, reported as a success, at 58 to
27,530 K by the start, and one on a methane tank held air.

At the root such a loop is now found from the pressures and mass conservation
and given a vanishing feed from what supplies it. The search for the root is
untouched, and a real flow, however small, keeps its own mix.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    CompressorElement,
    FlowNetwork,
    MassFlowBoundary,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)
from combaero.network._eval_context import EvalContext

_AIR = list(cb.mole_to_mass(cb.species.dry_air()))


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


def _on_a_compressor() -> FlowNetwork:
    g = FlowNetwork()
    _tank(g, "tank", 500.0)
    _ring(g)
    g.add_element(CompressorElement("feed", "tank", "N1", pressure_ratio=2.0, eta_is=0.8))
    return g


def _with_a_shut_source() -> FlowNetwork:
    g = _fed()
    g.add_node(MassFlowBoundary("shut", m_dot=0.0, Tt=900.0, Y=_AIR))
    _orifice(g, "s", "shut", "N1")
    return g


@pytest.mark.parametrize("scale", [(1.0, 1.0), (15.0, 1.0), (15.0, 20.0), (1.0, 0.1)])
@pytest.mark.parametrize(
    ("make", "T"),
    [
        (_fed, 500.0),
        (lambda: _fed(channels=True), 500.0),
        (_behind_a_dead_end, 500.0),
        (_outlet_only, 650.0),
        (_with_a_shut_source, 500.0),
    ],
    ids=["orifices", "channels", "behind_a_dead_end", "outlet_only", "shut_source"],
)
def test_a_dead_loop_holds_its_supplys_gas(make, T: float, scale: tuple[float, float]) -> None:
    """Every node of the loop, from every start that solves, at any size."""
    solved = 0
    for seed in range(5):
        _, r = _solve(_scaled(make(), *scale), seed, must=False)
        if r["__success__"]:
            solved += 1
            for n in ("N1", "N2", "N3"):
                assert r[f"{n}.Tt"] == pytest.approx(T, rel=1e-6), (seed, n)
    assert solved


def test_a_dead_loop_behind_a_compressor_holds_the_compressed_gas() -> None:
    """What a vanishing leak would bring: the compressor's outlet, 631 K."""
    for seed in range(4):
        _, r = _solve(_on_a_compressor(), seed)
        for n in ("N1", "N2", "N3"):
            assert r[f"{n}.Tt"] == pytest.approx(631.37, abs=0.01)


def test_a_dead_loop_between_two_supplies_does_not_depend_on_the_start() -> None:
    """Undetermined between 500 and 900 K: equal feeds into a loop of nearly
    one temperature, whatever the path."""
    seen = []
    for seed in range(5):
        _, r = _solve(_two_tanks(), seed, must=False)
        if r["__success__"]:
            seen.append([r[f"{n}.Tt"] for n in ("N1", "N2", "N3")])
    assert len(seen) >= 2
    assert np.ptp(np.array(seen), axis=0) == pytest.approx(0.0, abs=1e-6)
    assert all(695.0 < T < 715.0 for T in seen[0])


def test_a_dead_loop_holds_its_supplys_composition() -> None:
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
def test_a_dead_loop_on_a_flowing_plenum_holds_its_gas(d: float) -> None:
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
                assert r[f"{n}.Tt"] == pytest.approx(r["M.Tt"], rel=1e-6)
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
    # A main flow beside it: the ledger, relative to the throughflow, would
    # not notice a loop at the wrong temperature.
    _orifice(g, "main", "hot", "out", 0.02)
    return g


@pytest.mark.parametrize("d", [1e-4, 1e-5, 1e-6])
def test_a_small_real_flow_keeps_its_own_mix(d: float) -> None:
    """Down to 6e-11 kg/s: the temperatures of the same loop at 1 mm. (At 1 um
    the solve itself holds them to 1 %, on its flow tolerance.)"""
    _, big = _solve(_between_tanks(1e-3))
    s, small = _solve(_between_tanks(d))
    x = np.asarray(small["__x_solution__"])
    ctx = EvalContext()
    s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
    assert not s._loops_at_rest(x, ctx)  # noqa: SLF001
    for n in ("N1", "N2", "N3"):
        assert small[f"{n}.Tt"] == pytest.approx(big[f"{n}.Tt"], rel=1e-2 if d < 1e-5 else 1e-4)


def test_a_loop_a_small_flow_passes_through_is_left_as_solved() -> None:
    """Two plenums with flow hold the loop, 1 um holes beyond them and 1 cm
    holes between: the stream through the loop shows in no pressure, and only
    mass conservation tells it from a loop at rest."""
    g = FlowNetwork()
    _tank(g, "hot", 900.0, 2.1e5)
    _tank(g, "out", 300.0, 1.9e5)
    g.add_node(PlenumNode("A"))
    g.add_node(PlenumNode("B"))
    _ring(g)
    _orifice(g, "f", "hot", "A", 1e-6)
    _orifice(g, "o", "B", "out", 1e-6)
    _orifice(g, "in", "A", "N1")
    _orifice(g, "ex", "N2", "B")
    s = NetworkSolver(g)
    x = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    P = 2e5
    for n in ("A", "B", "N1", "N2", "N3"):
        for name in (f"{n}.P", f"{n}.Pt"):
            x[s.unknown_names.index(name)] = P
    ctx = EvalContext()
    s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
    assert not s._loops_at_rest(x, ctx)  # noqa: SLF001
    # With the way out shut to the loop, nothing can pass.
    del g.elements["ex"]
    _orifice(g, "ex", "A", "B")
    s = NetworkSolver(g)
    x = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    for n in ("A", "B", "N1", "N2", "N3"):
        for name in (f"{n}.P", f"{n}.Pt"):
            x[s.unknown_names.index(name)] = P
    s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
    ((flows, level),) = s._loops_at_rest(x, ctx)  # noqa: SLF001
    assert set(flows) == {"a", "b", "c", "in"}
    assert set(level) == {"N1", "N2", "N3"}


def test_a_state_that_is_no_root_is_not_taken() -> None:
    s, r = _solve(_fed())
    x = np.asarray(r["__x_solution__"], dtype=float).copy()
    x[-1] = 1234.0
    assert s._settle_loops_at_rest(x, lambda _x: False) is x  # noqa: SLF001
    settled = s._settle_loops_at_rest(x, lambda _x: True)  # noqa: SLF001
    assert settled[-1] == pytest.approx(500.0, rel=1e-9)


def test_a_loop_at_rest_settles_its_composition() -> None:
    """A fuel-rich and an air supply: the lagged passes reach the loop's mix
    (at smaller flows the mixers relay no slopes and 50 passes did not)."""
    g = _two_tanks()
    Y = [0.0] * len(_AIR)
    Y[list(cb.species.names).index("CH4")] = 1.0
    g.nodes["tank2"].Y = Y
    solved = 0
    for seed in range(5):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            s = NetworkSolver(g)
            _nudged(s, seed)
            r = s.solve(timeout=30)
        if not r["__success__"]:
            continue
        solved += 1
        x = np.asarray(r["__x_solution__"])
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            s._propagation_cap_warned = False  # noqa: SLF001
            s._propagate_states(x, with_relay=False, ctx=EvalContext())  # noqa: SLF001
        assert not [w for w in caught if "did not settle" in str(w.message)]
    assert solved
