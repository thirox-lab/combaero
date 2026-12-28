"""A recirculation tear in a loop without flow has a defined temperature (#1637).

The tear's row held its Tt unknown to the node's mixed Tt. With no flow round
the loop that mix is the unknown itself, so any value closed the row: a loop
of three plenums on one 500 K tank converged, reported as a success, at 58 to
27,530 K by the start.

Now the row fades, below MIXER_HEAT_MDOT_FLOOR of flow into the node, to the
Tt of the gas that supplies the loop: the limit of a vanishing feed. A root
with a flow in that range is finished on the mix alone.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    FlowNetwork,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)
from combaero.network.solver import TEAR_SUFFIX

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


def _solve(net: FlowNetwork, seed: int = 0) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(net)
    _nudged(s, seed)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=30)
    assert r["__success__"], r["__message__"]
    return s, r


@pytest.mark.parametrize("seed", range(6))
@pytest.mark.parametrize(
    ("make", "T"),
    [
        (_fed, 500.0),
        (lambda: _fed(channels=True), 500.0),
        # Undetermined between the tanks: their mean, whatever the path.
        (_two_tanks, 700.0),
        (_behind_a_dead_end, 500.0),
        (_outlet_only, 650.0),
    ],
    ids=["orifices", "channels", "two_tanks", "behind_a_dead_end", "outlet_only"],
)
def test_a_dead_loop_holds_its_supplys_temperature(make, T: float, seed: int) -> None:
    """The torn node reports the supply's Tt from every start."""
    s, r = _solve(make(), seed)
    (tear,) = s._tear_index  # noqa: SLF001
    assert r[f"{tear}.Tt"] == pytest.approx(T, rel=1e-9)
    x = np.asarray(r["__x_solution__"])
    assert x[s.unknown_names.index(f"{tear}{TEAR_SUFFIX}")] == pytest.approx(T, rel=1e-6)


@pytest.mark.parametrize("seed", range(4))
def test_a_dead_loop_on_a_flowing_plenum_holds_its_gas(seed: int) -> None:
    s, r = _solve(_on_a_flowing_plenum(), seed)
    (tear,) = s._tear_index  # noqa: SLF001
    assert 500.0 < r["M.Tt"] < 700.0
    assert r[f"{tear}.Tt"] == pytest.approx(r["M.Tt"], rel=1e-6)


@pytest.mark.parametrize("make", [_two_tanks, _on_a_flowing_plenum])
@pytest.mark.parametrize("m", [3e-8, 3e-7, 8e-7])
def test_the_row_matches_finite_differences_in_the_fade(make, m: float) -> None:
    """The tear row at small loop flows, against central differences; its
    entries for the loop's flows carry the fade's own slope."""
    s = NetworkSolver(make())
    x = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    names = s.unknown_names
    (i_tear,) = s._tear_index.values()  # noqa: SLF001
    for eid, f in (("feed", 0.3), ("a", 1.0), ("b", 1.1), ("c", 0.9), ("feed2", 0.4)):
        if f"{eid}.m_dot" in names:
            x[names.index(f"{eid}.m_dot")] = f * m
    x[i_tear] = 620.0
    _, J = s._residuals_and_jacobian(x)  # noqa: SLF001
    row = J.toarray()[-1]
    assert abs(row[names.index("c.m_dot")]) * m > 1e-3  # not vacuous
    for j, xj in enumerate(x):
        h = 1e-5 * max(abs(xj), 1e-12)
        up, dn = x.copy(), x.copy()
        up[j] += h
        dn[j] -= h
        fd = (s._residuals(up)[-1] - s._residuals(dn)[-1]) / (2.0 * h)  # noqa: SLF001
        assert row[j] * abs(xj) == pytest.approx(fd * abs(xj), abs=2e-5), names[j]


def test_a_flowing_loop_closes_on_its_mix_alone() -> None:
    """At and above the floor the row is the mixed Tt's, bit for bit; just
    below, it is continuous with it."""
    s = NetworkSolver(_two_tanks())
    x = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    names = s.unknown_names
    (nid,) = s._tear_index  # noqa: SLF001
    x[s._tear_index[nid]] = 620.0  # noqa: SLF001
    into = [n for n in ("feed", "c") if f"{n}.m_dot" in names]
    assert nid == "N1"

    def closure(m: float) -> tuple[float, float, dict[str, float]]:
        from combaero.network._eval_context import EvalContext

        for eid in ("feed", "a", "b", "c", "feed2"):
            x[names.index(f"{eid}.m_dot")] = m / len(into)
        ctx = EvalContext()
        s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
        T, dT = s._tear_closure(nid, ctx)  # noqa: SLF001
        return T, ctx.nodes[nid].Tt, dT

    floor = cb.MIXER_HEAT_MDOT_FLOOR
    closed, mix, dT = closure(1.001 * floor)
    assert closed == mix
    assert dT == {f"{nid}.Tt": 1.0}
    closed, mix, _ = closure(0.999 * floor)
    assert 0.0 < abs(closed - mix) < 1e-2
    closed, mix, _ = closure(1e-4 * floor)
    assert closed == pytest.approx(700.0, abs=1e-6)
    assert abs(mix - 700.0) > 1.0


@pytest.mark.parametrize("seed", range(3))
def test_a_small_real_flow_keeps_its_own_mix(seed: int) -> None:
    """A loop between two tanks and an outlet, all holes at 1/10 of the
    diameter: 1/100 of the flow, below the floor, and the same temperatures
    to the solve's acceptance (1e-5)."""

    def make(d: float) -> FlowNetwork:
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
        return g

    _, big = _solve(make(1e-3))
    s, small = _solve(make(1e-4), seed)
    (tear,) = s._tear_index  # noqa: SLF001
    into = sum(max(small[f"{e.id}.m_dot"], 0.0) for e in s.network.get_upstream_elements(tear))
    into += sum(max(-small[f"{e.id}.m_dot"], 0.0) for e in s.network.get_downstream_elements(tear))
    assert 1e-8 < into < 0.9 * cb.MIXER_HEAT_MDOT_FLOOR
    for n in ("N1", "N2", "N3"):
        assert small[f"{n}.Tt"] == pytest.approx(big[f"{n}.Tt"], rel=1e-5)


def test_every_solve_searches_with_the_fade() -> None:
    """A root finished on the exact rows does not leave them on for the next
    solve of the same solver."""
    s = NetworkSolver(_fed())
    s._tear_fade = False  # as a solve with a small real flow leaves it  # noqa: SLF001
    seen: list[bool] = []
    closure = s._tear_closure  # noqa: SLF001

    def spy(nid: str, ctx) -> tuple[float, dict[str, float]]:
        seen.append(s._tear_fade)  # noqa: SLF001
        return closure(nid, ctx)

    s._tear_closure = spy  # type: ignore[method-assign]  # noqa: SLF001
    assert s.solve(timeout=30)["__success__"]
    assert seen and all(seen)
