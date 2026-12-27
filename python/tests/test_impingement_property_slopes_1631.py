"""#1631: an impingement surface's h moves with its gas's temperature and
composition through mu, k and Pr. The plate reported neither slope, the two
channel models the smooth duct's dh/dT and no composition slope."""

from __future__ import annotations

import math
from collections.abc import Callable
from typing import Any

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian, scaled_error

import combaero as cb
from combaero.network import (
    ChannelElement,
    CombustorNode,
    ConvectiveSurface,
    FlowNetwork,
    ImpingementPlateElement,
    MassFlowBoundary,
    MomentumChamberNode,
    NetworkNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    ThermalWall,
    WallLayer,
)
from combaero.network.components import (
    ImpingementModel,
    NetworkMixtureState,
    SingleJetImpingementModel,
)

_D = 0.00254
_P = 1.2e5


def _gas() -> np.ndarray:
    """Air with 3 % water and 2 % methane by mass."""
    Y = 0.95 * np.array(cb.species.dry_air_mass())
    Y[cb.species_index_from_name("H2O")] += 0.03
    Y[cb.species_index_from_name("CH4")] += 0.02
    return Y


def _check(result: Callable[[float, np.ndarray], Any], T: float) -> None:
    """dh/dT and dh/dY of ``result(T, Y)`` against central differences."""
    Y = _gas()
    r = result(T, Y)
    e = 1e-4 * T
    fd = (result(T + e, Y).h - result(T - e, Y).h) / (2.0 * e)
    assert r.dh_dT == pytest.approx(fd, rel=1e-6)
    g = np.asarray(r.dh_dY)
    i_n2 = cb.species_index_from_name("N2")
    for species in ("H2O", "CH4", "O2"):
        d = np.zeros_like(Y)
        d[cb.species_index_from_name(species)], d[i_n2] = 1.0, -1.0
        e = 1e-5
        fd = (result(T, Y + e * d).h - result(T, Y - e * d).h) / (2.0 * e)
        assert float(g @ d) == pytest.approx(fd, rel=1e-5), species


@pytest.mark.parametrize("T", [300.0, 1200.0])
@pytest.mark.parametrize(
    ("m_jet", "m_c"),
    [
        (4e-3, 0.0),
        (4e-3, 8e-3),
        (1e-4, 8e-3),  # starved: the channel part alone
        (-3e-3, 8e-3),
        (4e-3, -2e-3),
        (1e-5, 1e-4),  # laminar crossflow: h goes with k alone
    ],
)
def test_the_plates_h_by_its_supplys_state(m_jet: float, m_c: float, T: float) -> None:
    plate = ImpingementPlateElement(
        "p", "s", "c", d_jet=_D, xn_d=5.0, yn_d=4.0, z_d=2.0, span=48.0 * _D, plate_thickness=_D
    )
    plate._crossflow_sources = ["x0"]
    plate.Nu_multiplier = 1.3

    def result(T: float, Y: np.ndarray) -> Any:
        state = NetworkMixtureState(P=_P, Pt=_P, Tt=T, m_dot=m_jet, Y=list(Y))
        return plate.htc_and_T(state, {"x0": m_c}, {})

    _check(result, T)


@pytest.mark.parametrize("T", [300.0, 1200.0])
@pytest.mark.parametrize(
    "model",
    [
        ImpingementModel(d_jet=_D, xn_d=5.0, yn_d=4.0, z_d=2.0, row=3),
        SingleJetImpingementModel(d_jet=0.01, L_D=6.0, R_D=2.0),
    ],
    ids=["array", "single jet"],
)
def test_a_channel_surfaces_h_by_its_own_state(model: Any, T: float) -> None:
    surface = ConvectiveSurface(area=0.01, model=model, Nu_multiplier=1.3)
    D, m = 0.03, 0.02
    A = math.pi / 4.0 * D * D

    def result(T: float, Y: np.ndarray) -> Any:
        X = list(cb.mass_to_mole(list(Y)))
        v = m / (A * cb.density(T, _P, X))
        return surface.htc_and_T(T, _P, X, v, D, 0.1, flow_area=A)

    _check(result, T)


_MODELS = {
    "array": ImpingementModel(d_jet=0.005, xn_d=6.0, yn_d=5.0, z_d=2.0),
    "single jet": SingleJetImpingementModel(d_jet=0.02, L_D=6.0, R_D=3.0),
}


def _walled(place: str, model: Any) -> FlowNetwork:
    """700 K air and 300 K methane mix (or burn) at "c", whose gas
    passes the surface: on the duct behind it, on a momentum chamber, or on the
    combustor itself. The gas's T and Y are free, moved by both feeds."""
    air = list(cb.species.dry_air_mass())
    fuel = list(np.eye(len(air))[cb.species_index_from_name("CH4")])
    surface = ConvectiveSurface(area=0.05, model=model)
    node: NetworkNode = PlenumNode("c")
    if place == "combustor":
        node = CombustorNode("c", area=0.005, Dh=0.07, surface=surface)
    elif place == "chamber":
        node = MomentumChamberNode("m", area=0.005, Dh=0.07, surface=surface)
    g = FlowNetwork()
    g.add_node(MassFlowBoundary("a", m_dot=0.3, Tt=700.0, Y=air))
    g.add_node(MassFlowBoundary("f", m_dot=0.005, Tt=300.0, Y=fuel))
    g.add_node(MassFlowBoundary("cold_in", m_dot=0.1, Tt=500.0, Y=air))
    g.add_node(PressureBoundary("out", Pt=1e5, Tt=300.0, Y=air))
    g.add_node(PressureBoundary("cold_out", Pt=1e5, Tt=300.0, Y=air))
    if place == "chamber":
        g.add_node(PlenumNode("c"))
        g.add_node(node)
        g.add_element(ChannelElement("cm", "c", "m", length=0.1, diameter=0.08))
    else:
        g.add_node(node)
    for eid, a, d in (("oa", "a", 0.06), ("of", "f", 0.01)):
        g.add_element(OrificeElement(eid, a, "c", Cd=0.8, diameter=d, correlation="fixed"))
    on_duct = surface if place == "duct" else None
    g.add_element(ChannelElement("d", node.id, "out", length=0.3, diameter=0.08, surface=on_duct))
    cold = ConvectiveSurface(area=0.05)
    g.add_element(
        ChannelElement("cold", "cold_in", "cold_out", length=0.3, diameter=0.05, surface=cold)
    )
    hot = "d" if place == "duct" else node.id
    g.add_wall(ThermalWall("w", hot, "cold", layers=[WallLayer(0.002, 25.0)]))
    g.thermal_coupling_enabled = True
    return g


@pytest.mark.parametrize("model", list(_MODELS))
@pytest.mark.parametrize("place", ["duct", "chamber", "combustor"])
def test_the_networks_jacobian(place: str, model: str) -> None:
    """Exact in the feed's T and Y, 1e-6 to 5e-5 of a row off before; and a
    combustor's surface is read at no flow in the first pass, where the smooth
    duct beside the jets gives no dT_aw/dY."""
    s = NetworkSolver(_walled(place, _MODELS[model]))
    r = s.solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    assert abs(r["w.Q"]) > 100.0
    x = np.array(r["__x_solution__"])
    J = s._residuals_and_jacobian(x)[1].toarray()
    assert scaled_error(J, fd_jacobian(s, x), x).max() < 5e-7


@pytest.mark.parametrize("model", list(_MODELS))
def test_a_duct_at_no_flow(model: str) -> None:
    s = NetworkSolver(_walled("duct", _MODELS[model]))
    duct = s.network.elements["d"]
    duct.resolve_topology(s.network)
    state = NetworkMixtureState(P=1e5, Pt=1e5, Tt=300.0, m_dot=0.0, Y=list(_gas()))
    r = duct.htc_and_T(state)
    assert len(r.dh_dY) == len(r.dT_aw_dY) == len(state.Y)
    assert np.any(np.asarray(r.dh_dY) != 0.0)
    assert not np.any(r.dT_aw_dY)
