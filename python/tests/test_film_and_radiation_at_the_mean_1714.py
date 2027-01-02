"""Walls that radiate or carry a film at their gases' mean temperatures (#1714).

They kept the inlets', so one with next to no film or radiation was not the bare wall,
and gas that hardly flows handed on only part of their heat.
"""

from __future__ import annotations

from copy import copy
from dataclasses import replace
from typing import Any

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian, scaled_error

import combaero as cb
from combaero.network import (
    CasingRadiation,
    ChannelElement,
    ConvectiveSurface,
    FilmCoolingElement,
    FlowNetwork,
    GasRadiation,
    HeatLoss,
    ImpingementArray,
    MassFlowBoundary,
    NetworkSolver,
    PlenumNode,
    PressureBoundary,
    SlotFilmElement,
    ThermalWall,
    WallLayer,
)
from combaero.network._eval_context import EvalContext
from combaero.network.solver import _WallReader

_AIR = cb.species.dry_air_mass()
_STEEL = [WallLayer(3e-3, 20.0, material="haynes230")]

GLOW = GasRadiation(beam_length=0.1, fuel_air_ratio=0.04, luminosity=2.0)
CASING = CasingRadiation(area_ratio=0.8, emissivity_wall=0.7, emissivity_casing=0.5)
FLAME = GasRadiation(beam_length=0.1, fuel_air_ratio=0.04, T_gas=1900.0)
COLD_CASING = CasingRadiation(
    area_ratio=0.8, emissivity_wall=0.7, emissivity_casing=0.5, T_casing=450.0
)


def _walled(
    pieces: int = 1, coolant: float | None = None, m: float = 4e-3, into: str = "h0", **wall: Any
) -> FlowNetwork:
    """Hot gas along a wall to a cold duct, in ``pieces`` one after the other, and the
    flow of ``coolant`` from holes ``into`` a node, for a film on it."""
    g = FlowNetwork()
    for e, flow, T in (("h", m, 1500.0), ("c", 3e-3, 400.0)):
        g.add_node(MassFlowBoundary(f"{e}in", m_dot=flow, Tt=T, Y=_AIR))
        g.add_node(PressureBoundary(f"{e}out", Pt=5e5, Tt=300.0, Y=_AIR))
        for i in range(pieces + 1):
            g.add_node(PlenumNode(f"{e}{i}"))
        g.add_element(ChannelElement(f"{e}_in", f"{e}in", f"{e}0", length=0.1, diameter=0.05))
        g.add_element(
            ChannelElement(f"{e}_t", f"{e}{pieces}", f"{e}out", length=0.1, diameter=0.05)
        )
        for i in range(pieces):
            surface = ConvectiveSurface(area=0.1 / pieces)
            size = {"length": 0.6 / pieces, "diameter": 0.03, "surface": surface}
            g.add_element(ChannelElement(f"{e}_{i}", f"{e}{i}", f"{e}{i + 1}", **size))
    if coolant is not None:
        g.add_node(MassFlowBoundary("cool", m_dot=coolant, Tt=600.0, Y=_AIR))
        g.add_node(PlenumNode("supply"))
        g.add_element(ChannelElement("pipe", "cool", "supply", length=0.1, diameter=0.02))
        holes = {"hole_type": "cylindrical", "lateral_pitch": 3e-3, "n_rows": 2, "row_pitch": 6e-3}
        g.add_element(
            FilmCoolingElement(
                "film",
                "supply",
                into,
                hole_diameter=1e-3,
                holes_per_row=30,
                wall_thickness=2e-3,
                **holes,
            )  # fmt: skip
        )
    for i in range(pieces):
        kw = dict(wall)
        if kw.get("film"):
            kw |= {"film_start": 0.6 * i / pieces, "film_end": 0.6 * (i + 1) / pieces}
        g.add_wall(ThermalWall(f"w{i}", f"h_{i}", f"c_{i}", layers=_STEEL, **kw))
    return g


def _solved(g: FlowNetwork) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(g)
    r = s.solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    return s, r


def _outlets(g: FlowNetwork, pieces: int = 1) -> np.ndarray:
    r = _solved(g)[1]
    return np.array([r[f"{e}_{pieces - 1}.Tt_out"] for e in "hc"])


def _worst_T_slope(s: NetworkSolver, x: np.ndarray) -> float:
    """The nodes' T0 slopes in every unknown, as |x_j| dT/dx_j, against central
    differences: the largest error over the node's largest slope."""

    def T(y: np.ndarray) -> np.ndarray:
        ctx = EvalContext()
        s._propagate_states(y, with_relay=False, ctx=ctx)  # noqa: SLF001
        return np.array([ctx.nodes[n].Tt for n in nodes])

    ctx = EvalContext()
    relay = s._propagate_states(x, with_relay=True, ctx=ctx)  # noqa: SLF001
    nodes = [n for n in ctx.nodes if relay.get(n)]
    J, fd = np.zeros((2, len(nodes), x.size))
    for i, n in enumerate(nodes):
        for j, d in relay[n].items():
            J[i, j] = d["T"] * abs(x[j])
    for j in range(x.size):
        e = np.zeros_like(x)
        e[j] = 1e-5 * abs(x[j])
        D = [(T(x + k * e) - T(x - k * e)) / (2e-5 * k) for k in (1.0, 2.0)]
        fd[:, j] = (4.0 * D[0] - D[1]) / 3.0
    return float((np.abs(J - fd).max(axis=1) / np.maximum(np.abs(fd).max(axis=1), 1.0)).max())


def test_a_wall_that_does_not_glow_is_the_bare_wall() -> None:
    dark = GasRadiation(beam_length=0.1, fuel_air_ratio=0.04, luminosity=0.0)
    bare = _solved(_walled())[1]
    for sides in ({"radiation_a": dark}, {"radiation_b": dark}):
        r = _solved(_walled(**sides))[1]
        for key in ("Q", "UA", "T_hot", "T_aw_a", "T_aw_b", "h_a", "h_b", "effectiveness"):
            assert r[f"w0.{key}"] == pytest.approx(bare[f"w0.{key}"], rel=1e-11), key


def test_a_film_that_fades_leaves_the_bare_wall() -> None:
    """At the inlets it left it 5 K and 7 K off, however little film there was."""
    off = [
        np.abs(_outlets(_walled(coolant=m, film="film")) - _outlets(_walled(coolant=m))).max()
        for m in (1e-4, 1e-5, 1e-6)
    ]
    assert 0.5 < off[0] < 3.0
    assert off[1] < 0.1 * off[0] and off[2] < 0.01


@pytest.mark.parametrize(
    ("wall", "most"),
    [({"radiation_a": GLOW}, 2.0), ({"radiation_b": CASING}, 2.0)],
)
def test_a_wall_in_one_piece_is_nearly_that_in_many(wall: dict, most: float) -> None:
    """Over 1100 K, and a quarter of it with each halving; at the inlets 8 and 29 K
    off, and half of it. A film in pieces is another film: every piece has the gas that
    reaches it for the gas ahead of the holes."""
    exact = _outlets(_walled(24, **wall), 24)
    off = [np.abs(_outlets(_walled(n, **wall), n) - exact).max() for n in (1, 4)]
    assert off[0] < most
    assert off[1] < 0.15 * off[0]


@pytest.mark.parametrize("into", ["h0", "hout"])
def test_a_film_is_that_integrated_along_the_wall(into: str) -> None:
    """Small steps along the wall with the surfaces' h at the temperatures there. The
    film is that on an adiabatic wall, (1 - eta) 1500 K + eta 600 K at the inlet, and
    moves by all that the gas does. At the inlets it was 6 K off, with the coolant held
    5 K."""
    g = _walled(coolant=4e-4, film="film", into=into)
    s, r = _solved(g)
    ex = _WallReader(s, np.array(r["__x_solution__"]), s._last_solve_ctx).exchange(g.walls["w0"])  # noqa: SLF001
    reader = _WallReader(s, np.array(r["__x_solution__"]), s._last_solve_ctx)  # noqa: SLF001
    X, n, eta = cb.mass_to_mole(_AIR), 200, r["w0.eta_film"]
    T_in = np.array([float(side.state.Tt) for side in (ex.a, ex.b)])
    m = np.array([abs(float(side.state.m_dot)) for side in (ex.a, ex.b)])

    def slope(T: np.ndarray) -> np.ndarray:
        at = []
        for side, here, start in zip((ex.a, ex.b), T, T_in, strict=True):
            gas = copy(side.state)
            gas.Tt = float(here)
            bare = reader._bare(side.obj, gas)  # noqa: SLF001
            T_aw = float(bare.T_aw)
            if side is ex.a:
                T_aw = (1.0 - eta) * 1500.0 + eta * 600.0 + float(here - start)
            at.append((bare.h, T_aw, side.obj.surface.area))
        Q = g.walls["w0"].compute_coupling(*at[0], *at[1]).Q
        return np.array([-Q, Q]) / (m * [cb.cp_mass(float(t), X) for t in T])

    T = T_in
    for _ in range(n):
        half = T + slope(T) * 0.5 / n
        T = T + slope(half) / n
    assert np.array([r["h_0.Tt_out"], r["c_0.Tt_out"]]) == pytest.approx(T, abs=1.0)


@pytest.mark.parametrize("cold", [5.0, 30.0])
def test_a_strong_film_keeps_the_gas_within_what_is_around_it(cold: float) -> None:
    """Short behind a slot, many transfer units: with the coolant held at its own
    temperature along the wall the gas fell below the cold air, and below 0 K."""
    g = _walled(m=1e-2)
    g.nodes["cin"].m_dot = cold * 1e-2
    g.add_node(MassFlowBoundary("cool", m_dot=5e-3, Tt=700.0, Y=_AIR))
    g.add_node(PlenumNode("supply"))
    g.add_element(ChannelElement("pipe", "cool", "supply", length=0.1, diameter=0.02))
    slot = {"slot_height": 2e-3, "span": 0.09, "lip_thickness": 1e-3}
    g.add_element(SlotFilmElement("slot", "supply", "hout", **slot))
    for name, D in (("c_0", 0.1), ("c_in", 0.2), ("c_t", 0.2)):
        g.elements[name].diameter = D
    for e in "hc":
        g.elements[f"{e}_0"].surface.area = 2.0
    g.walls["w0"].film, g.walls["w0"].film_end = "slot", 0.02
    r = _solved(g)[1]
    assert r["w0.eta_film"] > 0.9 and r["w0.NTU"] > 3.0
    assert 400.0 < r["h_0.Tt_out"] < 1500.0


def test_what_is_reported_is_the_walls_average() -> None:
    """The heat is what convection and radiation bring to the face, at the gas's mean."""
    r = _solved(_walled(radiation_a=GLOW))[1]
    face = r["w0.T_interface"][0]
    by = 0.1 * (r["w0.h_a"] * (r["w0.T_aw_a"] - face) + r["w0.q_rad_a"])
    assert r["w0.q_rad_a"] > 1e3
    assert r["h_0.Tt_out"] < r["w0.T_aw_a"] < 1500.0
    assert r["w0.Q"] == pytest.approx(by, rel=1e-3)


@pytest.mark.parametrize("m", [4e-3, 1e-4, 6e-7, 2e-7, 1e-9])
@pytest.mark.parametrize("wall", ["glow", "casing", "flame", "cold casing", "both", "film"])
def test_the_slopes(wall: str, m: float) -> None:
    """Also where the gas comes to rest and what a film or a given source puts on top
    of the gas's own temperature fades."""
    kw: dict = {
        "glow": {"radiation_a": GLOW},
        "casing": {"radiation_b": CASING},
        "flame": {"radiation_a": FLAME},
        "cold casing": {"radiation_b": COLD_CASING},
        "both": {"radiation_a": FLAME, "radiation_b": CASING},
        "film": {"film": "film"},
    }[wall]
    g = _walled(coolant=0.1 * m if wall == "film" else None, **kw)
    g.add_wall(ThermalWall("loss", "h_0", None, side_b=HeatLoss(T_ext=700.0, h=90.0)))
    # Cooler gas beside, so that the inlet's temperature moves with the flows.
    g.add_node(MassFlowBoundary("side", m_dot=0.5 * m, Tt=1100.0, Y=_AIR))
    g.add_element(ChannelElement("h_side", "side", "h0", length=0.1, diameter=0.05))
    s = NetworkSolver(g)
    x = np.array(s._build_x0())  # noqa: SLF001
    for name, part in (("h_in", 0.5), ("h_side", 0.5), ("h_0", 1.0), ("h_t", 1.0)):
        x[s.unknown_names.index(f"{name}.m_dot")] = part * m
    if wall == "film":
        for name in ("pipe", "film"):
            x[s.unknown_names.index(f"{name}.m_dot")] = 0.1 * m

    assert _worst_T_slope(s, x) < 1e-6


def test_a_film_on_next_to_no_gas() -> None:
    """Where the part of it that acts is 0 to the last bit."""
    s = NetworkSolver(_walled(coolant=1e-201, film="film"))
    x = np.array(s._build_x0())  # noqa: SLF001
    for name, m in (("h_in", 1e-200), ("h_0", 1e-200), ("h_t", 1e-200), ("film", 1e-201)):
        x[s.unknown_names.index(f"{name}.m_dot")] = m
    F, J = s._residuals_and_jacobian(x)  # noqa: SLF001
    assert np.isfinite(F).all() and np.isfinite(J.toarray()).all()


def _gap(**wall: Any) -> FlowNetwork:
    """Jets on the back of a wall whose front a hot duct washes."""
    g = FlowNetwork()
    g.add_node(MassFlowBoundary("hin", m_dot=4e-3, Tt=1500.0, Y=_AIR))
    g.add_node(PressureBoundary("hout", Pt=1e5, Tt=300.0, Y=_AIR))
    surface = ConvectiveSurface(area=0.02)
    g.add_element(ChannelElement("h", "hin", "hout", length=0.2, diameter=0.04, surface=surface))
    g.add_node(PressureBoundary("supply", Pt=1.0002e5, Tt=500.0, Y=_AIR))
    g.add_node(PressureBoundary("exit", Pt=1.0e5, Tt=500.0, Y=_AIR))
    arr = ImpingementArray(
        "ia", n_rows=3, d_jet=8e-4, xn_d=5, yn_d=5, z_d=3, span=0.05, plate_thickness=8e-4
    )
    arr.add_to(g, "supply", "exit")
    for i in (1, 2, 3):
        g.add_wall(ThermalWall(f"w{i}", "h", arr.plate_id(i), layers=_STEEL, **wall))
    return g


@pytest.mark.parametrize("glow", [GLOW, FLAME])
def test_a_gap_behind_a_glowing_wall(glow: GasRadiation) -> None:
    """Its gas takes up what brings it to the temperature the wall is driven by, which
    the radiation moves: the slopes, and no gap past it."""
    s, r = _solved(_gap(radiation_a=glow))
    x = np.array(r["__x_solution__"])
    J = s._residuals_and_jacobian(x)[1].toarray()  # noqa: SLF001
    assert np.max(scaled_error(J, fd_jacobian(s, x), x)) < 1e-5
    assert _worst_T_slope(s, x) < 1e-6
    assert 600.0 < max(r[f"ia__c{i}.Tt"] for i in (1, 2, 3)) < 1900.0


# --- gas at rest ----------------------------------------------------------


def _bridge(T_l: float = 300.0, T_r: float = 1100.0, **wall: Any) -> FlowNetwork:
    """A duct with its ends at one pressure and in gases of their own, between a hot
    duct and a cold one."""
    g = FlowNetwork()

    def duct(e: str, a: str, b: str, D: float, area: float | None = None) -> None:
        surface = {} if area is None else {"surface": ConvectiveSurface(area=area)}
        g.add_element(ChannelElement(e, a, b, length=0.5, diameter=D, **surface))

    for k, T in (("h", 1500.0), ("c", 300.0)):
        g.add_node(MassFlowBoundary(f"{k}i", m_dot=1e-3, Tt=T, Y=_AIR))
        g.add_node(PressureBoundary(f"{k}o", Pt=1.0e5, Tt=300.0, Y=_AIR))
        g.add_node(PlenumNode(f"{k}e"))
        duct(k, f"{k}i", f"{k}e", 0.03, 0.02)
        duct(f"{k}t", f"{k}e", f"{k}o", 0.03)
    for side, T in (("l", T_l), ("r", T_r)):
        g.add_node(PressureBoundary(f"s{side}", Pt=1.02e5, Tt=T, Y=_AIR))
        g.add_node(PlenumNode(side))
        g.add_node(PressureBoundary(f"o{side}", Pt=1.0e5, Tt=T, Y=_AIR))
        duct(f"i{side}", f"s{side}", side, 0.01)
        duct(f"e{side}", side, f"o{side}", 0.01)
    duct("b", "l", "r", 0.004, 0.005)
    size = {"layers": [WallLayer(1e-3, 20.0)], "contact_area": 5e-3}
    g.add_wall(ThermalWall("hb", "h", "b", **size, **wall))
    g.add_wall(ThermalWall("bc", "b", "c", **size))
    return g


def _heat_across(g: FlowNetwork, m: float) -> float:
    s = NetworkSolver(g)
    x = np.array(s._build_x0())  # noqa: SLF001
    for name, v in (("h", 1e-3), ("ht", 1e-3), ("c", 1e-3), ("ct", 1e-3), ("b", m)):
        x[s.unknown_names.index(f"{name}.m_dot")] = v
    ctx = EvalContext()
    s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
    return float(ctx.wall_results["bc"].Q)


@pytest.mark.parametrize(
    "wall",
    [{"radiation_a": GLOW}, {"radiation_b": CASING}, {"radiation_b": COLD_CASING}],
)
def test_gas_at_rest_hands_on_the_heat_of_a_wall_that_glows(wall: dict) -> None:
    """None at all before. The same from either end its gas last came from, and little
    by little that of the gas that comes as it flows."""
    g = _bridge(**wall)
    rest = _heat_across(g, 0.0)
    assert rest > 1.02 * _heat_across(_bridge(), 0.0) > 1.0
    for m in (1e-20, 1e-13, 1e-11):
        assert _heat_across(g, m) == pytest.approx(rest, rel=1e-4)
        assert _heat_across(g, -m) == pytest.approx(rest, rel=1e-4)
    q = np.array([_heat_across(g, float(m)) for m in np.linspace(-1e-6, 1e-6, 81)])
    assert np.abs(np.diff(q)).max() < 0.06 * rest


def test_the_heat_through_gas_at_rest_does_not_depend_on_the_first_guess() -> None:
    got = []
    for k in range(4):
        s = NetworkSolver(_bridge(700.0, 700.0, radiation_b=CASING))
        x = np.array(s._build_x0())  # noqa: SLF001
        x *= 1.0 + 1e-3 * (k > 0) * np.random.default_rng(k).normal(size=x.size)
        r = s.solve(x0=x, timeout=30.0)
        assert r["__success__"], r["__message__"]
        got.append((r["h.Tt_out"], r["c.Tt_out"]))
    assert np.ptp(got, axis=0).max() < 0.02


@pytest.mark.parametrize("T_casing", [450.0, 1000.0, 1400.0])
def test_a_casing_has_the_temperature_it_is_given(T_casing: float) -> None:
    """Moved with the gas along the wall, 1000 K was 1287 K, and the heat ran the other
    way. Such a wall keeps the gases' inlets (#1705)."""
    spec = replace(COLD_CASING, T_casing=T_casing)
    r = _solved(_walled(radiation_b=spec))[1]
    R2 = cb.liner_casing_radiation(r["w0.T_surface_b"], T_casing, 0.7, 0.5, 0.8)[0]
    assert r["w0.q_rad_b"] == pytest.approx(R2, rel=1e-9)
    assert r["w0.T_aw_b"] == pytest.approx(400.0, abs=1.0)


@pytest.mark.parametrize("m", [1e-5, 1e-4])
def test_gas_that_hardly_flows_past_a_given_flame_solves(m: float) -> None:
    """With the flame at 1900 K all along at the means the gas fell below 0 K."""
    _solved(_walled(m=m, radiation_a=FLAME))


@pytest.mark.parametrize("spec", ["bordbar2021", "lefebvre"])
def test_the_slopes_where_gases_that_radiate_mix(spec: str) -> None:
    """A duct all but at rest between air and steam: the emissivity is the mixture's,
    and moves with what reaches it from either end."""
    steam = cb.mole_to_mass(cb.species.pure_species("H2O"))
    glow = GasRadiation(beam_length=0.1, emissivity_model=spec)
    g = _bridge(900.0, 1100.0, radiation_b=glow)
    for name in ("sr", "or"):
        g.nodes[name].Y = 0.7 * np.asarray(_AIR) + 0.3 * np.asarray(steam)
    # Air beside it: what lies at that end is a matter of the flows.
    g.add_node(MassFlowBoundary("air", m_dot=1e-3, Tt=1000.0, Y=_AIR))
    g.add_element(ChannelElement("j", "air", "r", length=0.1, diameter=0.02))
    s = NetworkSolver(g)
    x = np.array(s._build_x0())  # noqa: SLF001
    flows = dict.fromkeys(("h", "ht", "c", "ct", "il", "el", "ir", "j"), 1e-3)
    for name, m in (flows | {"er": 2e-3, "b": 1e-8}).items():
        x[s.unknown_names.index(f"{name}.m_dot")] = m
    assert _worst_T_slope(s, x) < 1e-6


@pytest.mark.parametrize("model", ["seban1960", "ballal_lefebvre1973"])
def test_a_slot_films_own_h_fades_as_the_film_does(model: str) -> None:
    """It held to the last bit of flow, and was gone at none."""

    def heat(m: float) -> float:
        g = _walled()
        g.add_node(MassFlowBoundary("cool", m_dot=1e-3, Tt=600.0, Y=_AIR))
        g.add_node(PlenumNode("supply"))
        g.add_element(ChannelElement("pipe", "cool", "supply", length=0.1, diameter=0.02))
        g.add_element(
            SlotFilmElement(
                "slot",
                "supply",
                "hout",
                slot_height=2e-3,
                span=0.09,
                lip_thickness=1e-3,
                film_htc=model,
            )
        )
        g.walls["w0"].film = "slot"
        g.walls["w0"].film_end = 0.6
        g.add_wall(ThermalWall("loss", "h_0", None, side_b=HeatLoss(T_ext=900.0, h=900.0)))
        s = NetworkSolver(g)
        x = np.array(s._build_x0())  # noqa: SLF001
        for name in ("h_in", "h_0", "h_t"):
            x[s.unknown_names.index(f"{name}.m_dot")] = m
        for name in ("pipe", "slot"):
            x[s.unknown_names.index(f"{name}.m_dot")] = 1e-3
        ctx = EvalContext()
        s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
        return float(ctx.wall_results["w0"].Q)

    rest = heat(0.0)
    assert abs(rest) > 1.0
    assert heat(1e-12) == pytest.approx(rest, rel=1e-6)
    assert heat(1e-5) != pytest.approx(rest, rel=1e-2)


@pytest.mark.parametrize("blowing", [1.04, 3.9])
@pytest.mark.parametrize("m", [3e-3, 6e-7, 2e-7])
def test_the_slopes_of_a_slot_films_own_h(m: float, blowing: float) -> None:
    """At a blowing ratio of 1.04 the duct's h takes over from the film's."""
    half = 0.5 * m * blowing * (2e-3 * 0.09) / (np.pi / 4.0 * 0.03**2)
    g = _walled(m=m)
    g.add_node(MassFlowBoundary("cool", m_dot=half, Tt=600.0, Y=_AIR))
    g.add_node(MassFlowBoundary("cooler", m_dot=half, Tt=450.0, Y=_AIR))
    g.add_node(PlenumNode("supply"))
    for name in ("cool", "cooler"):
        pipe = {"length": 0.1, "diameter": 0.02}
        g.add_element(ChannelElement(f"p_{name}", name, "supply", **pipe))
    slot = {"slot_height": 2e-3, "span": 0.09, "lip_thickness": 1e-3, "film_htc": "seban1960"}
    g.add_element(SlotFilmElement("slot", "supply", "hout", **slot))
    g.walls["w0"].film, g.walls["w0"].film_end = "slot", 0.1
    # Heat that passes through the gas: what h is counts also where that all but rests.
    g.add_wall(ThermalWall("loss", "h_0", None, side_b=HeatLoss(T_ext=900.0, h=900.0)))
    s = NetworkSolver(g)
    x = np.array(s._build_x0())  # noqa: SLF001
    flows = {"h_in": m, "h_0": m, "h_t": m, "p_cool": half, "p_cooler": half}
    for name, v in (flows | {"slot": 2.0 * half}).items():
        x[s.unknown_names.index(f"{name}.m_dot")] = v
    assert _worst_T_slope(s, x) < 1e-6
    ctx = EvalContext()
    s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
    side = _WallReader(s, x, ctx).exchange(g.walls["w0"]).a
    film = side.ch.film
    assert film["film_h"] == side.ch.h
    part = (film["film_h"] - film["film_h_duct"]) / (film["film_h_film"] - film["film_h_duct"])
    assert 0.0 < part <= (0.5 if m < 1e-6 else 1.0)


def test_the_film_reported_is_the_one_that_acts() -> None:
    """Also where it fades: its parts give the T_aw reported."""
    for m in (3e-6, 5e-7, 1e-7):
        r = _solved(_walled(m=m, coolant=0.1 * m, film="film"))[1]
        eta = r["w0.eta_film"]
        cool = r["w0.T_coolant_film"] + r["w0.film_gas_rise"]
        T_aw = (1.0 - eta) * r["w0.T_aw_unfilmed"] + eta * cool
        assert r["w0.T_coolant_film"] == pytest.approx(600.0, abs=1e-9)
        assert r["w0.T_aw_a"] == pytest.approx(T_aw, rel=1e-12)


def test_an_adiabatic_wall_reads_its_gas_where_the_others_do() -> None:
    """With radiation of its own too: the gas radiated at its inlet's temperature there
    and convected at its mean's."""
    g = _walled()
    g.add_wall(ThermalWall("i", "h_0", None, side_b="adiabatic", radiation_a=GLOW))
    r = _solved(g)[1]
    assert r["i.T_hot"] == pytest.approx(r["w0.T_aw_a"], abs=0.5)
    assert r["i.T_hot"] < 1490.0


def test_an_adiabatic_walls_report_does_not_hang_on_the_order_of_walls() -> None:
    """Beside a wall at the mean and one with a given flame, at the inlets."""
    got = []
    for first in ("plain", "flame"):
        g = _walled()
        plain = g.walls.pop("w0")
        flame = ThermalWall(
            "f", "h_0", None, side_b=HeatLoss(T_ext=700.0, h=90.0), radiation_a=FLAME
        )
        for wall in (plain, flame) if first == "plain" else (flame, plain):
            g.add_wall(wall)
        g.add_wall(ThermalWall("bare", "h_0", None, side_b="adiabatic"))
        g.add_wall(ThermalWall("lit", "h_0", None, side_b="adiabatic", radiation_a=FLAME))
        r = _solved(g)[1]
        assert r["bare.T_hot"] == pytest.approx(r["w0.T_aw_a"], abs=1e-6)
        assert r["lit.T_aw_a"] == pytest.approx(r["f.T_aw_a"], abs=1e-6)
        got.append((r["bare.T_hot"], r["lit.T_hot"]))
    assert got[0] == pytest.approx(got[1], abs=1e-6)


def test_a_look_at_gas_colder_than_its_properties_go() -> None:
    """The search for the means may step below 0 K, where no radiation is defined."""
    g = _walled(radiation_a=GLOW)
    s, r = _solved(g)
    reader = _WallReader(s, np.array(r["__x_solution__"]), s._last_solve_ctx)  # noqa: SLF001
    walls = [reader._read_alone(g.walls["w0"])]  # noqa: SLF001
    streams = {"h_0": walls[0].a, "c_0": walls[0].b}
    at, by_T, _ = reader._at_means(walls, streams, {"h_0": 0, "c_0": 1}, np.array([-50.0, 500.0]))  # noqa: SLF001
    assert at[0].a.gas.Tt == cb.T_FLOOR
    assert not by_T[:, 0].any() and by_T[:, 1].any()
