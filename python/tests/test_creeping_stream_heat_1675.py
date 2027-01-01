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
    HeatLoss,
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


def test_a_wall_back_into_its_own_node_gives_it_nothing() -> None:
    """A chamber's wall that heats the duct into the chamber: what one half gives
    the node the other takes, at any flow."""
    g = _net(300.0, None)
    g.nodes["p"] = MomentumChamberNode("p", area=0.01, surface=ConvectiveSurface(area=0.1))
    g.add_wall(ThermalWall("w", "p", "d", layers=[WallLayer(1e-3, 20.0)]))
    s = NetworkSolver(g)
    r = s.solve(x0=_at(s, 5e-7), timeout=30.0)
    assert r["__converged__"], r["__message__"]
    assert r["p.Tt"] == pytest.approx(300.0, abs=1e-6)
    assert abs(r["__ledger__"]["energy_closure"]) < 1e-9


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
