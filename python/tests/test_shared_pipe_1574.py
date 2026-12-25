"""Orifices that share a pipe divide its section, wherever they lead (#1574).

Each brought only its own share of the pipe's velocity in the whole pipe, so
four holes of 0.75 of its area passed 20 % less into four outlets than into one.
"""

from __future__ import annotations

import copy
import math
import warnings

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    FlowNetwork,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)
from combaero.network.orifice_approach import (
    BETA_LIMIT,
    OWN_FLOW_AT_ITERATE,
    ApproachSide,
    Neighbour,
    Stream,
)

D = 0.05
Y_AIR = list(cb.species.dry_air_mass())


def _net(
    areas: list[float],
    drops: list[float] | None = None,
    outlets: bool = True,
    regime: str = "incompressible",
    jets: bool = False,
    flip: bool = False,
    Cd: list[float] | None = None,
) -> FlowNetwork:
    """Holes of ``areas`` (over the pipe's) from one pipe at 1.05 bar, each at
    its drop [Pa] to an outlet of its own, or all to one; ``jets``: from there
    into the pipe, at 1 bar. ``flip``: every second one drawn the other way."""
    g = FlowNetwork()
    end, sign = (1e5, 1.0) if jets else (1.05e5, -1.0)
    g.add_node(PressureBoundary("a", Pt=end, Tt=300.0, Y=Y_AIR))
    g.add_node(PlenumNode("q"))
    pipe = ("q", "a") if jets else ("a", "q")
    g.add_element(ChannelElement("e", *pipe, length=0.05, diameter=D, regime=regime))
    for i, area in enumerate(areas):
        o = f"o{i}" if outlets else "o"
        if o not in g.nodes:
            drop = drops[i] if drops else 5e3
            g.add_node(PressureBoundary(o, Pt=end + sign * drop, Tt=300.0, Y=Y_AIR))
        ends = (o, "q") if jets != (flip and i % 2 == 1) else ("q", o)
        g.add_element(
            OrificeElement(
                f"x{i}",
                *ends,
                Cd=Cd[i] if Cd else 0.6,
                diameter=D * math.sqrt(area),
                correlation="fixed",
                regime=regime,
            )
        )
    return g


def _solve(g: FlowNetwork) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(g).solve()
    assert r["__success__"], r["__message__"]
    return r


def _flows(r: dict, n: int) -> np.ndarray:
    return np.array([abs(r[f"x{i}.m_dot"]) for i in range(n)])


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize("jets", [False, True], ids=["from the pipe", "into it"])
@pytest.mark.parametrize("area", [0.2, 0.75, 0.95])
def test_equal_outlets_are_one_node(area: float, jets: bool, regime: str) -> None:
    for parts in ([0.25] * 4, [0.7, 0.2, 0.1]):
        a = [area * p for p in parts]
        one, each = (
            _flows(_solve(_net(a, outlets=o, regime=regime, jets=jets, flip=True)), len(a))
            for o in (False, True)
        )
        assert each == pytest.approx(one, rel=1e-5), parts


def test_holes_of_other_cd_share_by_cd_a() -> None:
    """At one drop they arrive in one velocity V: u^2 = 2 C^2 dPt / rho +
    (1 - C^2) V^2."""
    a, Cd = np.array([0.3, 0.2, 0.1]), np.array([0.9, 0.6, 0.7])
    for outlets in (True, False):
        r = _solve(_net(list(a), Cd=list(Cd), outlets=outlets))
        rho = cb.density(300.0, r["x0.P_approach"], cb.species.dry_air())
        u = _flows(r, 3) / (rho * a * math.pi * D * D / 4.0)
        V = float(np.sum(a * u))
        want = np.sqrt(2.0 * Cd**2 * (r["q.Pt"] - 1e5) / rho + (1.0 - Cd**2) * V * V)
        assert u == pytest.approx(want, rel=3e-3)


def test_unlike_drops_stay_near_one_approach_velocity() -> None:
    """Drops 1 to 0.4 of the largest: with the whole pipe each, 9.6 % low."""
    a, dp = np.full(4, 0.16), np.array([5e3, 4e3, 3e3, 2e3])
    r = _solve(_net(list(a), list(dp)))
    rho = cb.density(300.0, 1.05e5, cb.species.dry_air())
    u = _flows(r, 4) / (rho * a * math.pi * D * D / 4.0)
    drop = 2.0 * 0.36 * (r["q.Pt"] - (1.05e5 - dp)) / rho
    V = 0.0
    for _ in range(200):
        V = float(np.sum(a * np.sqrt(drop + 0.64 * V * V)))
    assert float(np.sum(a * u)) == pytest.approx(V, rel=0.01)


def test_a_hole_that_feeds_the_node_takes_no_part_of_the_section() -> None:
    """x1 turns round as its outlet's pressure passes the node's: there it is
    no neighbour, and x0's flow has no step and no corner."""
    base = _solve(_net([0.3]))["x0.beta_flow"]
    r = _solve(_net([0.3, 0.05], [5e3, -5e3]))
    share = abs(r["e.m_dot"]) / r["x0.m_dot"]
    assert r["x1.m_dot"] < 0.0 < share < 0.95
    assert r["x0.beta_flow"] == pytest.approx(share**0.75 * base, rel=1e-6)

    side = _side()
    for way in (1.0, -1.0):
        at = [
            side._crowd({"p": 0.1, "r": 0.0, "x": 0.05, "n": n, "f": -n}, way)  # noqa: SLF001
            for n in (-1e-6, 0.0, 1e-6)
        ]
        assert [x for x, _ in at] == pytest.approx([side.section] * 3, rel=1e-8)
        assert max(abs(c) for _, dx in at for c in dx.values()) < 5e-3


class _P:
    def __init__(self, i: str, diameter: float, to: str) -> None:
        self.id, self.diameter, self.to_node = i, diameter, to


def _side(d: float = 0.02, beta_max: float = 0.75) -> ApproachSide:
    """x drawn from q in the pipes p and r; n drawn out of q, f into it."""
    return ApproachSide(
        "x",
        "q",
        d,
        [_P("p", 0.03, "q"), _P("r", 0.05, "else")],
        False,
        beta_max,
        others=[Stream("n", -1.0, {"n.m_dot": 1.0}), Stream("f", 1.0, {"f.m_dot": 1.0})],
        neighbours=[Neighbour("n", -1.0, 1.7), Neighbour("f", 1.0, 0.6)],
        section=0.9,
    )


FLOWS = [
    {"p": 0.10, "r": -0.02, "x": 0.05, "n": 0.05, "f": -0.02},
    {"p": 0.10, "r": 0.02, "x": 0.07, "n": 0.004, "f": -0.007},
    {"p": 0.05, "r": -0.02, "x": 0.03, "n": 0.07, "f": 0.03},
    {"p": -0.10, "r": 0.02, "x": -0.05, "n": -0.06, "f": 0.03},
    {"p": -0.04, "r": -0.02, "x": -0.05, "n": 0.02, "f": 0.03},
    {"p": 1e-8, "r": 0.0, "x": 1e-7, "n": 2e-7, "f": -1e-7},
]


@pytest.mark.parametrize("d", [0.012, 0.018, 0.02, 0.029])
@pytest.mark.parametrize("fl", FLOWS)
def test_the_partials_are_exact(d: float, fl: dict[str, float]) -> None:
    side = _side(d)

    def read(f: dict[str, float]) -> np.ndarray:
        a, j = side.at(f), side.jet(f)
        return np.array([a.beta, a.beyond, j.carried, j.momentum, j.energy])

    a, j = side.at(fl), side.jet(fl)
    scale = max(abs(m) for m in fl.values())
    for name in fl:
        key = OWN_FLOW_AT_ITERATE if name == "x" else f"{name}.m_dot"
        parts = (a.dbeta, a.dbeyond, j.dcarried, j.dmomentum, j.denergy)
        got = np.array([p.get(key, 0.0) for p in parts]) * scale
        h = 1e-6 * scale
        hi, lo = (read({**fl, name: fl[name] + s * h}) for s in (1.0, -1.0))
        if fl[name] == 0.0:  # a pipe at rest: what it brings has a corner
            continue
        assert got == pytest.approx((hi - lo) / 2e-6, abs=1e-6), name


def test_the_ratio_is_bounded_where_the_hole_runs_dry() -> None:
    """The pipe's velocity over the hole's own has no limit there; two of the
    neighbours' parts have."""
    side = _side(0.01)
    b = [side.at({"p": 0.2, "r": 0.0, "x": x, "n": 0.2, "f": 0.0}).beta for x in (1e-3, 1e-4)]
    assert b[0] == pytest.approx(b[1], rel=1e-3)
    want = 0.01 / 0.03 * math.sqrt(1.0 + 1.7 * 2.0)
    assert b[1] == pytest.approx(want, rel=1e-3) and want < BETA_LIMIT


def test_the_nozzle_comes_in_with_no_step() -> None:
    """Beyond Jobson's beta by the neighbours' flows alone: from none at 0.75
    to all of it at the limit."""
    side = _side(0.018)
    n = np.linspace(0.0, 0.3, 3001)
    s = [side.at({"p": 0.3, "r": 0.0, "x": 0.05, "n": m, "f": 0.0}) for m in n]
    share3 = np.array([(0.3 / max(0.3, 0.05 + m)) ** 3 for m in n])
    beta = np.array([a.beta for a in s]) / share3**0.25
    weight = np.array([a.beyond for a in s]) / share3
    assert weight[beta < 0.7499].max() == 0.0 and weight[-1] > 0.9
    assert abs(np.diff(weight)).max() < 0.02


def test_flows_that_make_no_jet_do_not_count() -> None:
    """A ratio of two flows of nothing has no slope to solve with."""
    side = _side()
    fl = {"p": 0.1, "r": 0.0, "x": 0.0, "n": 1e-9, "f": 0.0}
    x, dx = side._crowd(fl, 1.0)  # noqa: SLF001
    assert x == pytest.approx(side.section, rel=1e-4)
    assert max(abs(c) * 1e-9 for c in dx.values()) < 1e-4


def test_a_plate_with_neighbours_is_not_the_norms() -> None:
    """The norm's plate has one hole (its pipe is 50 mm or more)."""
    for n in (1, 2):
        g = FlowNetwork()
        g.add_node(PressureBoundary("a", Pt=1.05e5, Tt=300.0, Y=Y_AIR))
        g.add_node(PlenumNode("q"))
        g.add_element(ChannelElement("e", "a", "q", length=0.05, diameter=0.2))
        for i in range(n):
            g.add_node(PressureBoundary(f"o{i}", Pt=1e5, Tt=300.0, Y=Y_AIR))
            kw = {"diameter": 0.06, "correlation": "ReaderHarrisGallagher"}
            g.add_element(OrificeElement(f"x{i}", "q", f"o{i}", **kw))
        assert _solve(g)["x0.Cd_in_range"] == (1.0 if n == 1 else 0.0)


@pytest.mark.parametrize("area", [0.4, 0.6, 0.75])
@pytest.mark.parametrize("corr", ["ReaderHarrisGallagher", "McGreehanSchotsch"])
def test_equal_outlets_are_one_node_with_jobsons_jet(corr: str, area: float) -> None:
    """The model an unset ``compressible_model`` takes follows the plate's
    beta, 0.63 to 0.87, not how its outlets are drawn."""
    flows = []
    for outlets in (True, False):
        g = _net([area / 4] * 4, [5e4] * 4, outlets=outlets)
        for i in range(4):
            o, d = g.elements[f"x{i}"].to_node, D * math.sqrt(area / 4)
            kw = {"plate_thickness": 0.004} if corr == "McGreehanSchotsch" else {}
            g.elements[f"x{i}"] = OrificeElement(
                f"x{i}", "q", o, diameter=d, correlation=corr, **kw
            )
        flows.append(_flows(_solve(g), 4))
    assert flows[0] == pytest.approx(flows[1], rel=1e-6)


@pytest.mark.parametrize("last", [True, False], ids=["drawn last", "drawn first"])
def test_a_bore_as_wide_as_its_pipe_is_that_pipe(last: bool) -> None:
    reg = "incompressible"
    kw: dict = {"Cd": 0.6, "correlation": "fixed", "regime": reg}

    def net(orifice: bool) -> FlowNetwork:
        g = FlowNetwork()
        for n, P in (("a", 1.05e5), ("o", 1e5), ("z", 1e5)):
            g.add_node(PressureBoundary(n, Pt=P, Tt=300.0, Y=Y_AIR))
        g.add_node(PlenumNode("q"))
        g.add_element(ChannelElement("e", "a", "q", length=0.05, diameter=D, regime=reg))
        holes = [OrificeElement("x0", "q", "o", diameter=D * math.sqrt(0.3), **kw)]
        if orifice:
            g.add_node(PlenumNode("m"))
            holes.append(OrificeElement("x1", "q", "m", diameter=0.04, **kw))
        for e in holes if last else holes[::-1]:
            g.add_element(e)
        up = "m" if orifice else "q"
        g.add_element(ChannelElement("b", up, "z", length=0.2, diameter=0.04, regime=reg))
        return g

    assert _solve(net(True))["x0.m_dot"] == pytest.approx(_solve(net(False))["x0.m_dot"], rel=1e-7)


def test_a_bore_as_wide_as_its_chamber_is_no_part_of_a_plate() -> None:
    """x0 as wide as the merge chamber behind it, s0 beside it in parallel."""
    g = FlowNetwork()
    for n, P in (("a", 1.1e5), ("o", 1e5)):
        g.add_node(PressureBoundary(n, Pt=P, Tt=300.0, Y=Y_AIR))
    area = 0.4 * math.pi * D * D / 4.0
    g.add_node(PlenumNode("q"))
    g.add_node(MomentumChamberNode("c", main_inlet="x0", area=area))
    g.add_element(ChannelElement("e", "a", "q", length=0.05, diameter=D))
    g.add_element(
        OrificeElement("s0", "q", "c", Cd=0.6, diameter=D * 0.3**0.5, correlation="fixed")
    )
    g.add_element(OrificeElement("x0", "q", "c", Cd=0.6, area=area, correlation="fixed"))
    g.add_element(ChannelElement("t", "c", "o", length=0.2, diameter=D))
    g.resolve_all_topology()
    assert g.elements["s0"].beta == pytest.approx(0.3**0.5, rel=1e-12)


def test_a_long_chain_can_be_copied() -> None:
    """No orifice holds another: a copy would walk the whole network."""
    g = FlowNetwork()
    n = 100
    for i in range(n + 1):
        g.add_node(
            PlenumNode(f"n{i}")
            if 0 < i < n
            else PressureBoundary(f"n{i}", Pt=1e5 * (1 + (i == 0)), Tt=300.0, Y=Y_AIR)
        )
    for i in range(n):
        ends = (f"n{i}", f"n{i + 1}")
        g.add_element(OrificeElement(f"x{i}", *ends, Cd=0.6, diameter=0.02, correlation="fixed"))
        g.add_element(ChannelElement(f"c{i}", *ends, length=0.05, diameter=0.01))
    g.resolve_all_topology()
    assert len(copy.deepcopy(g).elements) == 2 * n


def test_a_side_stream_takes_no_part_of_the_pipe_behind_a_merge_chamber() -> None:
    """The main face is met before the side jets join: x0 expands into the
    whole pipe, 1 - 0.51 of the tapping drop lost, whatever they bring."""
    ratio = []
    for side in (0.02, 0.5):
        g = FlowNetwork()
        for n, P in (("a", 1.1e5), ("s", 1.1e5), ("o", 1e5)):
            g.add_node(PressureBoundary(n, Pt=P, Tt=300.0, Y=Y_AIR))
        g.add_node(MomentumChamberNode("c", main_inlet="x0"))
        reg = "incompressible"
        for i, up, area in (("x0", "a", 0.5), ("s0", "s", side)):
            kw: dict = {"Cd": 0.6, "correlation": "fixed", "regime": reg}
            g.add_element(OrificeElement(i, up, "c", diameter=D * math.sqrt(area), **kw))
        g.add_element(ChannelElement("t", "c", "o", length=0.2, diameter=D, regime=reg))
        ratio.append(_solve(g)["x0.loss_ratio"])
    assert ratio == pytest.approx([0.49, 0.49], rel=1e-9)


@pytest.mark.parametrize("outlets", [True, False], ids=["apart", "in parallel"])
def test_a_hole_of_no_cd_is_refused_as_before(outlets: bool) -> None:
    g = _net([0.1, 0.1], Cd=[0.6, 1.0], outlets=outlets)
    g.elements["x1"].Cd = 0.0
    g.resolve_all_topology()
    assert g.elements["x0"]._approach_sides[0].neighbours == ()  # noqa: SLF001
    with pytest.raises(ValueError, match="C > 0"):
        _solve(g)
