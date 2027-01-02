"""Heat from a wall to a stream that hardly flows (#1675).

A mixing node takes up part of its heat below MIXER_HEAT_MDOT_FLOOR (1e-6 kg/s).
What a wall gives a stream is limited by that stream, so there it takes up all.
"""

from __future__ import annotations

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    CasingRadiation,
    ChannelElement,
    ConvectiveSurface,
    EnergyBoundary,
    FlowNetwork,
    GasRadiation,
    HeatLoss,
    MassFlowBoundary,
    MomentumChamberNode,
    NetworkSolver,
    PlenumNode,
    PressureBoundary,
    ThermalWall,
    WallLayer,
)

_AIR = cb.species.dry_air_mass()


def _net(T_in: float, T_ext: float | None) -> FlowNetwork:
    """A wide duct along a wall and a fine one behind it, 1000 Pa over both."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=102325.0, Tt=T_in, Y=_AIR))
    g.add_node(PressureBoundary("b", Pt=101325.0, Tt=300.0, Y=_AIR))
    g.add_node(PlenumNode("p"))
    kw = {"regime": "incompressible"}
    wall = ConvectiveSurface(area=0.157)
    g.add_element(ChannelElement("d", "a", "p", length=1.0, diameter=0.05, surface=wall, **kw))
    g.add_element(ChannelElement("fine", "p", "b", length=0.5, diameter=0.001, **kw))
    if T_ext is not None:
        loss = HeatLoss(T_ext=T_ext, h=1000.0)
        g.add_wall(ThermalWall("w", "d", None, side_b=loss, layers=[WallLayer(1e-3, 20.0)]))
    return g


def _at(solver: NetworkSolver, m: float) -> np.ndarray:
    x = np.array(solver._build_x0())  # noqa: SLF001
    for name, v in (("d.m_dot", m), ("fine.m_dot", m), ("p.P", 102325.0), ("p.Pt", 102325.0)):
        x[solver.unknown_names.index(name)] = v
    return x


@pytest.mark.parametrize(("T_in", "T_ext"), [(1500.0, 300.0), (300.0, 1500.0)])
def test_it_has_one_solution_from_any_start(T_in: float, T_ext: float) -> None:
    """The gas leaves at the wall's far temperature. With the heat fading, hot gas
    that hardly flows stayed hot and viscous: two more solutions for the cooled
    case, at 0.23 and 0.71 mg/s where 3.1 flow."""
    flows = []
    for m in (None, 1e-9, 2.3e-7, 7e-7, 3e-6):
        s = NetworkSolver(_net(T_in, T_ext))
        r = s.solve(x0=None if m is None else _at(s, m), timeout=30.0)
        assert r["__success__"], r["__message__"]
        assert r["p.Tt"] == pytest.approx(T_ext, abs=1e-6)
        assert r["p.Q_withheld"] == 0.0
        assert abs(r["__ledger__"]["energy_closure_rel"]) < 1e-9
        flows.append(r["fine.m_dot"])
    assert flows == pytest.approx([flows[0]] * 5, rel=1e-9)
    # Laminar: dP = 128 mu L m / (pi rho D^4), and the exit's small head.
    nu = cb.viscosity(T_ext, 101825.0, cb.mass_to_mole(_AIR)) / cb.density(
        T_ext, 101825.0, cb.mass_to_mole(_AIR)
    )
    assert flows[0] == pytest.approx(1000.0 * np.pi * 0.001**4 / (128.0 * nu * 0.5), rel=0.03)


@pytest.mark.parametrize("m", [1e-10, 1e-8, 3e-7, 9.9e-7, 2e-6])
@pytest.mark.parametrize(("T_in", "T_ext"), [(1500.0, 300.0), (300.0, 1500.0)])
def test_the_slopes_by_a_creeping_flow(T_in: float, T_ext: float, m: float) -> None:
    s = NetworkSolver(_net(T_in, T_ext))
    x = _at(s, m)
    i = s.unknown_names.index("d.m_dot")
    J = s._residuals_and_jacobian(x)[1].toarray()[:, i]  # noqa: SLF001
    step = np.zeros(x.size)
    step[i] = 1e-4 * m
    fd = (s._residuals(x + step) - s._residuals(x - step)) / (2.0 * step[i])  # noqa: SLF001
    assert np.abs(J - fd).max() < 1e-3 * np.abs(fd).max()


def test_heat_given_to_a_creeping_node_still_fades() -> None:
    """A fixed heat has no such limit: a solution inside the fade is refused."""
    g = _net(300.0, None)
    g.nodes["p"].add_energy_boundary(EnergyBoundary("q", Q=3.0))
    s = NetworkSolver(g)
    seen = [s.solve(x0=_at(s, m), timeout=30.0) for m in (1e-7, 3e-7, 6e-7)]
    faded = [r for r in seen if r["__heat_faded__"]]
    assert faded
    assert not any(r["__success__"] for r in faded)


def _loss(wid: str, element: str, T: float, **kw: object) -> ThermalWall:
    side = HeatLoss(T_ext=T, h=1000.0)
    return ThermalWall(wid, element, None, side_b=side, layers=[WallLayer(1e-3, 20.0)], **kw)


@pytest.mark.parametrize("T_ext", [None, 300.0, 1500.0])
def test_a_chambers_wall_on_the_duct_into_it(T_ext: float | None) -> None:
    """What one half gives the node the other takes, at any flow. Booked as the
    chamber's half alone, the heat of the duct's other wall did not close."""
    g = _net(900.0, T_ext)
    g.nodes["p"] = MomentumChamberNode("p", area=0.01, surface=ConvectiveSurface(area=0.1))
    g.add_wall(ThermalWall("w2", "p", "d", layers=[WallLayer(1e-3, 20.0)]))
    g.nodes["a"].Pt = 101395.0
    r = NetworkSolver(g).solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    assert 0.0 < r["d.m_dot"] < 1e-6
    assert abs(r["__ledger__"]["energy_closure"]) < 1e-9
    if T_ext is None:
        assert r["p.Tt"] == pytest.approx(900.0, abs=1e-6)
    else:
        assert abs(r["p.Tt"] - T_ext) < 1.0


def _pair(dp: float, T1: float, outlets: str, T_ext: float | None) -> FlowNetwork:
    """Two fine ducts that exchange heat, to one outlet or to two alike."""
    g = FlowNetwork()
    for nid, T in (("a", T1), ("c", 300.0)):
        g.add_node(PressureBoundary(nid, Pt=101325.0 + dp, Tt=T, Y=_AIR))
    for nid in outlets:
        g.add_node(PressureBoundary(nid, Pt=101325.0, Tt=300.0, Y=_AIR))
    for eid, x, y in (("d1", "a", outlets[0]), ("d2", "c", outlets[-1])):
        surface = ConvectiveSurface(area=0.00628)
        g.add_element(ChannelElement(eid, x, y, length=1.0, diameter=0.002, surface=surface))
    g.add_wall(ThermalWall("w", "d1", "d2", layers=[WallLayer(1e-3, 20.0)]))
    if T_ext is not None:
        g.add_wall(_loss("we", "d1", T_ext))
    return g


@pytest.mark.parametrize(
    ("dp", "T1", "T_ext"),
    [
        (100.0, 1500.0, None),
        (150.0, 600.0, 1500.0),
    ],
)
def test_two_ducts_that_share_a_wall_and_an_outlet(
    dp: float, T1: float, T_ext: float | None
) -> None:
    """The ducts do not know whether they end in one place or in two."""
    one, two = (NetworkSolver(_pair(dp, T1, o, T_ext)).solve(timeout=30.0) for o in ("b", "bB"))
    for r in (one, two):
        assert r["__success__"], r["__message__"]
    assert two["d1.m_dot"] < 1e-6
    for key in ("d1.m_dot", "d2.m_dot", "d1.Tt_out", "d2.Tt_out"):
        assert one[key] == pytest.approx(two[key], rel=1e-3)


@pytest.mark.parametrize("outlet", ["boundary", "plenum"])
@pytest.mark.parametrize(("T_in", "T_ext"), [(1500.0, 300.0), (300.0, 1500.0)])
def test_one_wall_drawn_as_two_is_the_same_wall(T_in: float, T_ext: float, outlet: str) -> None:
    """Walls that share a stream lost their conductance below 1e-6 kg/s: in two
    halves the hot gas left at 1353 K for 300 K, with half of the flow."""

    def built(parts: int) -> FlowNetwork:
        g = FlowNetwork()
        g.add_node(PressureBoundary("a", Pt=101355.0, Tt=T_in, Y=_AIR))
        g.add_node(PressureBoundary("b", Pt=101325.0, Tt=300.0, Y=_AIR))
        end = "b"
        if outlet == "plenum":
            end = "p"
            g.add_node(PlenumNode("p"))
            g.add_element(ChannelElement("o", "p", "b", length=0.1, diameter=0.002))
        surface = ConvectiveSurface(area=1e-4)
        g.add_element(ChannelElement("d", "a", end, length=1.0, diameter=0.002, surface=surface))
        for i in range(parts):
            g.add_wall(_loss(f"w{i}", "d", T_ext, contact_area=1e-4 / parts))
        return g

    whole, halves = (NetworkSolver(built(n)).solve(timeout=30.0) for n in (1, 2))
    for r in (whole, halves):
        assert r["__success__"], r["__message__"]
    assert 1e-8 < whole["d.m_dot"] < 1e-6
    assert halves["d.m_dot"] == pytest.approx(whole["d.m_dot"], rel=1e-5)
    assert halves["d.Tt_out"] == pytest.approx(whole["d.Tt_out"], rel=1e-5)


def test_a_ducts_own_gas_at_a_shared_outlet() -> None:
    """What it reports there (``Tt_out``) and what its friction reads: both at
    the far side's temperature."""
    g = _pair(100.0, 1500.0, "b", None)
    del g.walls["w"]
    g.add_wall(_loss("we", "d1", 300.0))
    r = NetworkSolver(g).solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    assert 0.0 < r["d1.m_dot"] < 1e-6 < r["d2.m_dot"]
    assert r["d1.Tt_out"] == pytest.approx(300.0, abs=0.1)
    assert r["d1.m_dot"] > 3e-7  # 1.67e-7 with the gas as hot as it came


@pytest.mark.parametrize("glows", [False, True])
def test_which_walls_heat_is_limited_by_its_stream(glows: bool) -> None:
    """Not that of a stream joined through walls to one that radiates or has a
    film: it warms or cools the gas that drives the plain one. With one heat whole
    and the other fading gas came to 1721 K with 1490 K around."""
    g = _pair(100.0, 800.0, "b", None)
    g.add_wall(_loss("w2", "d2", 290.0))
    if glows:
        g.walls["w2"].radiation_a = GasRadiation(beam_length=0.1, fuel_air_ratio=0.03)
    s = NetworkSolver(g)
    seen = []
    mixer_heat = s._mixer_heat  # noqa: SLF001

    def spy(walls, streams):  # noqa: ANN001, ANN202
        seen.extend(walls)
        return mixer_heat(walls, streams)

    s._mixer_heat = spy  # noqa: SLF001
    s._propagate_states(  # noqa: SLF001
        np.array(s._build_x0()),
        with_relay=True,  # noqa: SLF001
    )
    of = {e: [wc for wc in seen if wc.element == e] for e in ("d1", "d2")}
    assert of["d1"] and of["d2"]
    assert all(wc.limited is not glows for wcs in of.values() for wc in wcs)
    for other in ("radiation_a", "radiation_b", "film"):
        setattr(g.walls["w2"], other, None)
    assert s._all_plain(list(g.walls.values()))  # noqa: SLF001
    for other in ("radiation_a", "radiation_b", "film"):
        setattr(g.walls["w2"], other, "any")
        assert not s._all_plain(list(g.walls.values()))  # noqa: SLF001
        setattr(g.walls["w2"], other, None)


@pytest.mark.parametrize("m", [6.2e-9, 3e-8])
def test_a_radiating_and_a_plain_wall_on_a_creeping_stream(m: float) -> None:
    """Never past all that surrounds it."""
    g = FlowNetwork()
    g.add_node(MassFlowBoundary("a", m_dot=m, Tt=800.0, Y=_AIR))
    g.add_node(PlenumNode("p"))
    g.add_node(PressureBoundary("b", Pt=101325.0, Tt=300.0, Y=_AIR))
    surface = ConvectiveSurface(area=0.157)
    g.add_element(ChannelElement("d", "a", "p", length=1.0, diameter=0.05, surface=surface))
    g.add_element(ChannelElement("o", "p", "b", length=0.5, diameter=0.01))
    glow = CasingRadiation(
        area_ratio=0.8, emissivity_wall=0.7, emissivity_casing=0.4, T_casing=1358.0
    )
    g.add_wall(_loss("w", "d", 1490.0))
    g.add_wall(_loss("w2", "d", 290.0, radiation_a=glow))
    r = NetworkSolver(g).solve(timeout=30.0)
    assert 290.0 < r["p.Tt"] < 1490.0


def test_radiation_is_not_limited_by_the_stream() -> None:
    """It drives with a temperature of its own: that heat still fades, and a
    solution inside the fade is refused, not given at some thousand kelvin."""
    g = _net(400.0, None)
    hot = CasingRadiation(
        area_ratio=0.8, emissivity_wall=0.7, emissivity_casing=0.4, T_casing=1500.0
    )
    g.add_wall(
        ThermalWall(
            "w", "d", None, side_b=HeatLoss(T_ext=400.0, h=5.0),
            layers=[WallLayer(1e-3, 20.0)], radiation_a=hot,
        )
    )  # fmt: skip
    g.nodes["a"].Pt = 101375.0
    r = NetworkSolver(g).solve(timeout=30.0)
    assert r["fine.m_dot"] < cb.MIXER_HEAT_MDOT_FLOOR
    assert r["__heat_faded__"] == ["p"] and not r["__success__"]


def test_two_streams_one_along_a_wall() -> None:
    """The wall's stream brings all of its heat into the mix, whatever the other
    one is: energy by hand."""
    g = _net(300.0, 1500.0)
    g.add_node(PressureBoundary("c", Pt=102325.0, Tt=300.0, Y=_AIR))
    kw = {"regime": "incompressible"}
    g.add_element(ChannelElement("side", "c", "p", length=0.5, diameter=0.001, **kw))
    s = NetworkSolver(g)
    r = s.solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    X = cb.mass_to_mole(_AIR)
    m, side = r["d.m_dot"], r["side.m_dot"]
    assert 0.0 < m < 1e-6
    h = (m * cb.h_mass(1500.0, X) + side * cb.h_mass(300.0, X)) / (m + side)
    assert r["p.Tt"] == pytest.approx(cb.calc_T_from_h_mass(h, X), rel=1e-6)
    x = np.array(r["__x_solution__"])
    J = s._residuals_and_jacobian(x)[1].toarray()  # noqa: SLF001
    for name in ("d.m_dot", "side.m_dot"):
        i = s.unknown_names.index(name)
        step = np.zeros(x.size)
        step[i] = 1e-3 * x[i]
        fd = (s._residuals(x + step) - s._residuals(x - step)) / (2.0 * step[i])  # noqa: SLF001
        assert np.abs(J[:, i] - fd).max() < 1e-3 * np.abs(fd).max()


def test_an_outer_wall_beside_a_shared_one_makes_no_heat() -> None:
    """With the shared wall's heat fading at a common outlet and the outer
    wall's taken whole, a duct left at 4576 K with 1500 K around it."""
    r = NetworkSolver(_pair(150.0, 600.0, "b", 1500.0)).solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    assert 600.0 < r["d1.Tt_out"] < 1500.0 + 1e-5 and 300.0 < r["d2.Tt_out"] < 1500.0 + 1e-5


def test_a_stream_behind_one_with_two_walls() -> None:
    """Gas that hardly flows along one wall, behind which gas that hardly flows
    has a second, to 300 K: both come to that. It was refused while streams with
    several walls held their heat back (#1710)."""
    g = FlowNetwork()
    for k, T in ((1, 1500.0), (2, 300.0)):
        g.add_node(PressureBoundary(f"a{k}", Pt=101345.0, Tt=T, Y=_AIR))
        g.add_node(PlenumNode(f"p{k}"))
        g.add_node(PressureBoundary(f"b{k}", Pt=101325.0, Tt=300.0, Y=_AIR))
        surface = ConvectiveSurface(area=0.00628)
        g.add_element(ChannelElement(f"d{k}", f"a{k}", f"p{k}", 1.0, 0.002, surface=surface))
        g.add_element(ChannelElement(f"t{k}", f"p{k}", f"b{k}", length=0.1, diameter=0.002))
    g.add_wall(ThermalWall("w", "d1", "d2", layers=[WallLayer(1e-3, 20.0)]))
    assert NetworkSolver(g).solve(timeout=30.0)["__success__"]
    g.add_wall(_loss("we", "d2", 300.0))
    r = NetworkSolver(g).solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    assert 0.0 < r["d2.m_dot"] < 1e-6
    for p in ("p1", "p2"):
        assert r[f"{p}.Tt"] == pytest.approx(300.0, abs=0.1)


def test_what_arrives_late_next_to_no_flow_is_booked() -> None:
    """Below 1e-12 kg/s the heat fades after all: what the gas did not take up
    is reported, and the balance closes."""
    g = FlowNetwork()
    g.add_node(MassFlowBoundary("a", m_dot=5e-13, Tt=300.0, Y=_AIR))
    g.add_node(PlenumNode("p"))
    g.add_node(PressureBoundary("b", Pt=101325.0, Tt=300.0, Y=_AIR))
    wall = ConvectiveSurface(area=0.157)
    g.add_element(ChannelElement("d", "a", "p", length=1.0, diameter=0.05, surface=wall))
    g.add_element(ChannelElement("o", "p", "b", length=0.5, diameter=0.01))
    g.add_wall(_loss("w", "d", 1500.0))
    r = NetworkSolver(g).solve(timeout=30.0)
    assert abs(r["p.Q_withheld"]) > 0.1 * abs(r["w.Q"]) > 0.0
    assert abs(r["__ledger__"]["energy_closure_rel"]) < 1e-9
