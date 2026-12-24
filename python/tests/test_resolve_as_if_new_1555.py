"""A network resolves its geometry as if it were new (#1555).

What an element or node inherited, or derived from another of its attributes,
was found at the first resolve and kept. A pipe resized between two solves of
one network left the chamber, tee, area change or loss beside it with the old
size, and the pipe itself where only its ``diameter`` was set.
"""

from __future__ import annotations

import copy
import itertools
import math
import pickle
import random
import warnings
from collections.abc import Callable
from typing import Any

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    AreaChangeElement,
    ChannelElement,
    CombustorNode,
    ConstantHeadLoss,
    CrossflowSegmentElement,
    FilmCoolingElement,
    FlowNetwork,
    IdealMomentumTeeElement,
    ImpingementCrossflowElement,
    LosslessConnectionElement,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    PressureLossElement,
    TeeJunctionElement,
)
from combaero.network._found_geometry import geometry_state
from combaero.network.ejector_element import EjectorElement

Y_AIR = list(cb.species.dry_air_mass())


def _ends(*names: str) -> FlowNetwork:
    g = FlowNetwork()
    for i, name in enumerate(names):
        g.add_node(PressureBoundary(name, Pt=1.05e5 if i == 0 else 1e5, Tt=300.0, Y=Y_AIR))
    return g


def _pipe(name: str, a: str, b: str, D: float | None) -> ChannelElement:
    return ChannelElement(name, a, b, length=0.1, diameter=D)


def _through(node: Callable[[], Any], *after: Any) -> Callable[[float], FlowNetwork]:
    def net(D: float) -> FlowNetwork:
        g = _ends("a", "b")
        g.add_node(node())
        g.add_element(_pipe("c", "a", "m", D))
        g.add_element(_pipe("y", "m", "b", 0.04))
        return g

    return net


def _loss(D: float) -> FlowNetwork:
    g = _ends("a", "b")
    g.add_node(PlenumNode("m"))
    g.add_element(_pipe("c", "a", "m", D))
    g.add_element(PressureLossElement("x", "m", "b", ConstantHeadLoss(zeta=2.0)))
    return g


def _area_change(D: float) -> FlowNetwork:
    g = _ends("a", "b")
    g.add_node(PlenumNode("m"))
    g.add_node(PlenumNode("n"))
    g.add_element(_pipe("c", "a", "m", D))
    g.add_element(AreaChangeElement("x", "m", "n"))
    g.add_element(_pipe("y", "n", "b", 0.04))
    return g


def _tee(D: float) -> FlowNetwork:
    g = _ends("a", "b", "d")
    for n in ("m", "n", "o"):
        g.add_node(MomentumChamberNode(n))
    g.add_element(_pipe("c", "a", "m", D))
    g.add_element(TeeJunctionElement("x", "m", "n", "o", theta=1.5, tee_type="branching"))
    g.add_element(_pipe("y", "n", "b", None))
    g.add_element(_pipe("z", "o", "d", 0.015))
    return g


def _unsized_pipe(D: float) -> FlowNetwork:
    g = _ends("a", "b")
    g.add_node(PlenumNode("m"))
    g.add_element(_pipe("c", "a", "m", D))
    g.add_element(_pipe("x", "m", "b", None))
    return g


def _late_area(D: float) -> FlowNetwork:
    """The first pipe asks before any area is known, and notes that it did."""
    g = _ends("a", "b")
    g.add_node(PlenumNode("m"))
    g.add_node(PlenumNode("n"))
    g.add_element(_pipe("x", "a", "m", None))
    g.add_element(PressureLossElement("l", "m", "n", ConstantHeadLoss(zeta=2.0)))
    g.add_element(_pipe("c", "n", "b", D))
    return g


NETS = {
    "late area": _late_area,
    "chamber": _through(lambda: MomentumChamberNode("m")),
    "combustor": _through(lambda: CombustorNode("m")),
    "loss": _loss,
    "area change": _area_change,
    "tee": _tee,
    "unsized pipe": _unsized_pipe,
}


def _resolved(g: FlowNetwork) -> dict[str, dict[str, Any]]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        g.resolve_all_topology()
    states = {c.id: geometry_state(c) for c in (*g.nodes.values(), *g.elements.values())}
    for state in states.values():
        state.pop("_nominal_area_warned", None)  # that a warning was given
    return states


@pytest.mark.parametrize("kind", NETS)
def test_a_resized_pipe_reaches_all_that_took_its_size(kind: str) -> None:
    g = NETS[kind](0.05)
    first = _resolved(g)
    assert _resolved(g) == first
    g.elements["c"].diameter = 0.02
    assert _resolved(g) == _resolved(NETS[kind](0.02)) != first
    g.elements["c"].diameter = 0.05
    assert _resolved(g) == first


@pytest.mark.parametrize("kind", ["chamber", "loss", "area change", "unsized pipe"])
def test_a_solve_after_a_resize_is_a_new_networks(kind: str) -> None:
    def flow(g: FlowNetwork) -> float:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = NetworkSolver(g).solve()
        assert r["__success__"], r["__message__"]
        return r["c.m_dot"]

    g = NETS[kind](0.05)
    wide = flow(g)
    g.elements["c"].diameter = 0.02
    assert flow(g) == pytest.approx(flow(NETS[kind](0.02)), rel=1e-7)
    assert flow(g) < 0.7 * wide


def test_a_pipes_measures_move_together() -> None:
    c = _pipe("c", "a", "b", 0.05)
    c.diameter = 0.02
    assert c.area == math.pi * 0.01**2 and c.Dh == 0.02
    duct = ChannelElement("c", "a", "b", length=0.1, diameter=0.05, Dh=0.01)
    duct.diameter = 0.02
    assert duct.area == math.pi * 0.01**2 and duct.Dh == 0.01  # the user's stays


@pytest.mark.parametrize(
    ("kind", "comp", "name", "source"),
    [
        ("area change", "x", "F0", "_F0_source"),
        ("tee", "x", "F_C", "_area_source"),
        ("chamber", "m", "Dh", "_Dh_source"),
    ],
)
def test_what_is_set_since_counts_as_given(kind: str, comp: str, name: str, source: str) -> None:
    """It stays through a resize, says so, and None gives it back."""
    g = NETS[kind](0.05)
    first = _resolved(g)
    item = {**g.nodes, **g.elements}[comp]
    value = getattr(item, name)
    setattr(item, name, 0.9 * value)
    if name != "Dh":  # a face has its pipe's size, or is refused
        g.elements["c"].diameter *= math.sqrt(0.9)
    _resolved(g)
    assert getattr(item, name) == 0.9 * value
    assert getattr(item, source) == "user"
    if name != "Dh":
        g.elements["c"].diameter /= math.sqrt(0.9)
    setattr(item, name, None)
    again = _resolved(g)
    assert again[comp][name] == pytest.approx(first[comp][name], rel=1e-12)


def test_a_surface_filled_from_the_pipe_follows_it() -> None:
    g = _unsized_pipe(0.05)
    assert _resolved(g)["c"]["surface.area"] == pytest.approx(math.pi * 0.05 * 0.1)
    g.elements["c"].diameter = 0.02
    assert _resolved(g)["c"]["surface.area"] == pytest.approx(math.pi * 0.02 * 0.1)
    g.elements["c"].surface.area = 0.5
    assert _resolved(g)["c"]["surface.area"] == 0.5


def test_a_refused_resolve_leaves_nothing_behind() -> None:
    g = _area_change(0.05)
    _resolved(g)
    del g.elements["c"]
    g._downstream_of_node["a"].remove("c")
    g._upstream_of_node["m"].remove("c")
    g.add_element(OrificeElement("h", "a", "m", Cd=0.6, diameter=0.01, correlation="fixed"))
    for _ in range(2):  # it had kept the area of a pipe that is gone
        with pytest.raises(ValueError, match="cannot determine upstream area F0"):
            _resolved(g)


@pytest.mark.parametrize("forward", [True, False])
@pytest.mark.parametrize("pipe_first", [True, False])
def test_an_area_runs_along_any_row_of_losses(forward: bool, pipe_first: bool) -> None:
    """Against the order they were added in it moves one or two a pass."""
    n = 40
    g = _ends("a", "b")
    nodes = ["a", *(f"p{i}" for i in range(n)), "b"]
    for name in nodes[1:-1]:
        g.add_node(PlenumNode(name))
    row = [
        PressureLossElement(f"l{i}", nodes[i], nodes[i + 1], ConstantHeadLoss(zeta=2.0))
        for i in range(n + 1)
    ]
    at = 0 if pipe_first else n
    row[at] = _pipe("c", nodes[at], nodes[at + 1], 0.05)
    for e in row if forward else reversed(row):
        g.add_element(e)
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # no nominal area on the way
        g.resolve_all_topology()
    areas = [e.area for e in row]
    assert areas == pytest.approx([math.pi * 0.025**2] * len(row))


def _random_net(seed: int) -> tuple[list[Any], Callable[[list[Any]], FlowNetwork]]:
    """Rows of pipes with and without a diameter, losses with every kind of
    area, area changes, chambers, combustors and plenums."""
    r = random.Random(seed)
    n = r.randint(3, 9)
    kinds = [
        r.choice([PlenumNode, PlenumNode, MomentumChamberNode, CombustorNode]) for _ in range(n)
    ]

    def element(j: int) -> list[Any]:
        kind = r.choice(["pipe", "pipe", "loss", "loss", "loss", "step"])
        size = {
            "pipe": lambda: r.choice([0.05, 0.02, None]),
            "loss": lambda: (r.choice([None, None, 1e-3]), r.choice([None, None, 2e-3])),
            "step": lambda: None,
        }[kind]()
        return [f"e{j}", kind, j, j + 1, size]

    spec = [element(j) for j in range(n + 1)]
    r.shuffle(spec)

    def build(spec: list[Any]) -> FlowNetwork:
        g = _ends("n0", f"n{n + 1}")
        for i, cls in enumerate(kinds, start=1):
            g.add_node(cls(f"n{i}"))
        for name, kind, a, b, size in spec:
            ends = (name, f"n{a}", f"n{b}")
            if kind == "pipe":
                g.add_element(_pipe(*ends, size))
            elif kind == "step":
                g.add_element(AreaChangeElement(*ends))
            else:
                loss = ConstantHeadLoss(zeta=2.0, area=size[1])
                g.add_element(PressureLossElement(*ends, loss, area=size[0]))
        return g

    return spec, build


def test_random_networks_changed_and_changed_back() -> None:
    changed = 0
    for seed in range(700):
        spec, build = _random_net(seed)
        g = build(spec)
        try:
            first = _resolved(g)
        except ValueError:
            continue  # an area nothing knows
        assert _resolved(g) == first, seed
        new = [list(e) for e in spec]
        for e in new:
            if e[1] == "pipe" and e[4]:
                e[4] = g.elements[e[0]].diameter = 0.03
            elif e[1] == "loss" and e[4][0]:
                g.elements[e[0]].area = None
                e[4] = (None, e[4][1])
        try:
            want = _resolved(build(new))
        except ValueError:
            with pytest.raises(ValueError):
                _resolved(g)
        else:
            assert _resolved(g) == want, seed
            changed += want != first
        for old, e in zip(spec, new, strict=True):
            if e[1] == "pipe" and e[4]:
                g.elements[e[0]].diameter = old[4]
            elif e[1] == "loss":
                g.elements[e[0]].area = old[4][0]
        assert _resolved(g) == first, seed
    assert changed > 150


@pytest.mark.parametrize("how", ["pickle", "deepcopy"])
@pytest.mark.parametrize("kind", NETS)
def test_a_copy_resolves_as_the_original(kind: str, how: str) -> None:
    """An attribute that was not there before a resolve was marked by an
    object, and a copy has another."""
    g = NETS[kind](0.05)
    first = _resolved(g)
    h = pickle.loads(pickle.dumps(g)) if how == "pickle" else copy.deepcopy(g)
    assert _resolved(h) == first
    h.elements["c"].diameter = 0.02
    assert _resolved(h) == _resolved(NETS[kind](0.02))
    assert _resolved(g) == first


def test_a_bores_measures_move_together() -> None:
    def net(**size: float) -> FlowNetwork:
        g = _ends("a", "b")
        g.add_element(OrificeElement("o", "a", "b", Cd=0.6, correlation="fixed", **size))
        return g

    def flow(g: FlowNetwork) -> float:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return NetworkSolver(g).solve()["o.m_dot"]

    for start in ({}, {"diameter": 0.05}):
        g = net(**start)
        flow(g)
        for name, value in (("area", 1e-3), ("diameter", 0.03)):
            setattr(g.elements["o"], name, value)
            assert flow(g) == pytest.approx(flow(net(**{name: value})), rel=1e-9)
    g.elements["o"].area = None
    assert flow(g) == flow(net())  # the default bore's


@pytest.mark.parametrize(
    ("kind", "comp", "name"),
    [
        ("chamber", "m", "area"),
        ("chamber", "m", "Dh"),
        ("combustor", "m", "area"),
        ("combustor", "m", "Dh"),
        ("loss", "x", "area"),
        ("unsized pipe", "x", "diameter"),
        ("unsized pipe", "x", "area"),
    ],
)
def test_a_size_set_stays_and_none_gives_it_back(kind: str, comp: str, name: str) -> None:
    """Also one set to the value it had inherited."""
    g = NETS[kind](0.05)
    first = _resolved(g)
    item = {**g.nodes, **g.elements}[comp]
    for factor in (1.0, 0.5):
        value = factor * first[comp][name]
        setattr(item, name, value)
        g.elements["c"].diameter = 0.02
        for _ in range(2):
            assert _resolved(g)[comp][name] == value
        setattr(item, name, None)
        assert _resolved(g) == _resolved(NETS[kind](0.02))
        g.elements["c"].diameter = 0.05
        assert _resolved(g) == first


def test_faces_pinned_to_the_pipe_are_the_users() -> None:
    for kind, name in (("area change", "F0"), ("tee", "F_C")):
        g = NETS[kind](0.05)
        _resolved(g)
        x = g.elements["x"]
        setattr(x, name, getattr(x, name))
        g.elements["c"].diameter = 0.02  # no longer the pipe's
        with pytest.raises(ValueError, match="contradicts the channel"):
            _resolved(g)


def test_a_given_dh_stays_whichever_is_set_first() -> None:
    for order in itertools.permutations(("Dh", "diameter")):
        c = _pipe("c", "a", "b", 0.05)
        for name in order:
            setattr(c, name, {"Dh": 0.01, "diameter": 0.03}[name])
        assert (c.Dh, c.diameter, c.area) == (0.01, 0.03, math.pi * 0.015**2)
        c.Dh = None
        assert c.Dh == 0.03


@pytest.mark.parametrize("order", list(itertools.permutations(range(4))))
def test_an_unsized_pipe_waits_for_the_rows_area(order: tuple[int, ...]) -> None:
    """Refused only when no pass finds one, whatever was added first."""
    g = _ends("a", "b")
    for n in ("p", "q", "r"):
        g.add_node(PlenumNode(n))
    row = [
        _pipe("c", "a", "p", None),
        PressureLossElement("l0", "p", "q", ConstantHeadLoss(zeta=2.0)),
        PressureLossElement("l1", "q", "r", ConstantHeadLoss(zeta=2.0)),
        _pipe("d", "r", "b", 0.05),
    ]
    for i in order:
        g.add_element(row[i])
    _resolved(g)
    assert row[0].diameter == pytest.approx(0.05)
    row[3].diameter = None
    with pytest.raises(ValueError, match="cannot determine diameter"):
        _resolved(g)


def test_a_junctions_ports_are_each_their_own() -> None:
    def net(D: float) -> FlowNetwork:
        g = _ends("a", "b", "d")
        for n in ("m", "n", "o"):
            g.add_node(MomentumChamberNode(n))
        g.add_element(_pipe("c", "a", "m", D))
        g.add_element(_pipe("y", "n", "b", 0.04))
        g.add_element(_pipe("z", "o", "d", 0.03))
        g.add_element(
            IdealMomentumTeeElement(
                "x",
                inlet_nodes=["m"],
                outlet_nodes=["n", "o"],
                inlet_angles_deg=[0.0],
                outlet_angles_deg=[0.0, 90.0],
            )
        )
        return g

    g = net(0.05)
    first = _resolved(g)
    x = g.elements["x"]
    x.port_areas[2] = 5e-4
    g.elements["c"].diameter = 0.06
    _resolved(g)
    assert x.port_areas[:2] == _resolved(net(0.06))["x"]["port_areas"][:2]
    assert x.port_areas[2] == 5e-4
    assert x._port_area_sources[2] == "user" != x._port_area_sources[0]
    g.elements["c"].diameter = 0.05
    assert _resolved(g)["x"]["port_areas"][:2] == first["x"]["port_areas"][:2]


def test_a_segment_is_resized_whole_or_not_at_all() -> None:
    kw = {"length": 0.1, "regime": "incompressible"}
    s = CrossflowSegmentElement("s", "a", "b", area=1e-3, **kw)
    new = CrossflowSegmentElement("s", "a", "b", area=4e-3, **kw)
    s.area = 4e-3
    assert (s.area, s.area_from, s.area_to) == (4e-3, 4e-3, 4e-3)
    assert s.diameter == new.diameter and s.Dh == new.Dh and s._given_area == 4e-3
    s.diameter = new.diameter
    assert s.area_from == s.area_to == s.area == pytest.approx(4e-3)
    taper = CrossflowSegmentElement("s", "a", "b", area=1e-3, area_to=2e-3, **kw)
    before = geometry_state(taper)
    for name in ("diameter", "area"):
        with pytest.raises(ValueError, match="is tapered"):
            setattr(taper, name, 0.05)
    assert geometry_state(taper) == before  # as it was, refused or not
    gap = ImpingementCrossflowElement("s", "a", "b", length=0.1, height=0.01, span=0.1)
    before = geometry_state(gap)
    for name in ("diameter", "area", "Dh"):
        with pytest.raises(ValueError, match="follows from height and span"):
            setattr(gap, name, 0.05)
    assert geometry_state(gap) == before


def test_a_rows_diameter_is_no_holes() -> None:
    """It is that of a circle of the area of all its holes: set to a hole's it
    left the row 1 of its 20."""
    film = FilmCoolingElement(
        "f",
        "a",
        "b",
        hole_diameter=1e-3,
        holes_per_row=20,
        lateral_pitch=3e-3,
        wall_thickness=2e-3,
    )
    before = geometry_state(film)
    with pytest.raises(ValueError, match="not a hole's"):
        film.diameter = 1e-3
    assert geometry_state(film) == before


def _ejector_net(mixing_area: float | None) -> FlowNetwork:
    g = FlowNetwork()
    for name, Pt in (("bp", 7e5), ("bs", 7e4), ("bo", 7.5e4)):
        g.add_node(PressureBoundary(name, Pt=Pt, Tt=300.0, Y=Y_AIR))
    for name in ("mp", "ms", "mo"):
        g.add_node(MomentumChamberNode(name))
    g.add_element(LosslessConnectionElement("cp", "bp", "mp"))
    g.add_element(LosslessConnectionElement("cs", "bs", "ms"))
    g.add_element(_pipe("co", "mo", "bo", 0.05))
    kw = {"throat_area": 3e-5, "nozzle_exit_area": 8e-5, "mixing_area": mixing_area}
    g.add_element(EjectorElement("e", "mp", "ms", "mo", **kw))
    return g


def test_an_ejectors_ports_follow_its_mixing_area() -> None:
    def ports(first: float | None, then: float | None = None) -> list[float]:
        g = _ejector_net(first)
        _resolved(g)
        if then is not None:
            g.elements["e"].mixing_area = then
            _resolved(g)
        return g.elements["e"].port_areas

    for first in (None, 6e-4):
        assert ports(first, 9e-4) == ports(9e-4) != ports(first)
    g = _ejector_net(6e-4)
    _resolved(g)
    g.elements["e"].mixing_area = None
    assert _resolved(g)["e"]["port_areas"] == ports(None)
    g.elements["e"].mixing_area = 1e-6
    with pytest.raises(ValueError, match="must exceed nozzle_exit_area"):
        _resolved(g)


@pytest.mark.parametrize("kind", ["chamber", "combustor"])
def test_a_size_set_after_a_solve_is_saved(kind: str) -> None:
    g = NETS[kind](0.05)
    _resolved(g)
    assert FlowNetwork.from_dict(g.to_dict()).nodes["m"]._auto_area
    g.nodes["m"].area = 1e-3
    again = FlowNetwork.from_dict(g.to_dict())
    assert again.nodes["m"].area == 1e-3 and not again.nodes["m"]._auto_area


def test_the_first_refusal_is_told_when_another_error_follows() -> None:
    class Broken(ChannelElement):
        def resolve_topology(self, graph: FlowNetwork) -> None:
            raise KeyError("zz")

    g = _ends("a", "b")
    g.add_node(PlenumNode("m"))
    g.add_node(PlenumNode("n"))
    g.add_element(AreaChangeElement("x", "a", "m"))
    g.add_element(Broken("y", "m", "n", length=0.1, diameter=0.02))
    with pytest.raises(ValueError, match="cannot determine upstream area F0"):
        g.resolve_all_topology()


@pytest.mark.parametrize("number", [np.float32, np.float64])
def test_a_numpy_size_is_taken_back_too(number: type) -> None:
    for kind in ("chamber", "area change", "loss"):
        g = NETS[kind](number(0.05))
        _resolved(g)
        g.elements["c"].diameter = number(0.02)
        assert _resolved(g) == _resolved(NETS[kind](number(0.02)))
