"""h and k(T) of a wall at its gases' mean temperatures along it (#1712).

They were the inlets', where a gas enters: right at one end of the wall only, and for
a gas at rest a matter of which end it last came from.
"""

from __future__ import annotations

import numpy as np
import pytest

import combaero as cb
import combaero.network.solver as solver_module
from combaero.network import (
    ChannelElement,
    ConvectiveSurface,
    FlowNetwork,
    MassFlowBoundary,
    NetworkMixtureState,
    NetworkSolver,
    PlenumNode,
    PressureBoundary,
    ThermalWall,
    WallLayer,
)

_AIR = cb.species.dry_air_mass()


def _side_by_side(pieces: int, third: bool = False) -> tuple[np.ndarray, dict]:
    """A hot and a cold duct along one wall, and maybe a warm one behind the cold,
    all in ``pieces`` one after the other. Their outlets."""
    g = FlowNetwork()
    ducts = [("h", 4e-3, 1500.0, 0.03), ("c", 3e-3, 300.0, 0.02), ("w", 5e-3, 700.0, 0.025)]
    ducts = ducts[: 3 if third else 2]
    for e, m, T, D in ducts:
        g.add_node(MassFlowBoundary(f"{e}0", m_dot=m, Tt=T, Y=_AIR))
        g.add_node(PressureBoundary(f"{e}{pieces}", Pt=5e5, Tt=300.0, Y=_AIR))
        for i in range(1, pieces):
            g.add_node(PlenumNode(f"{e}{i}"))
        for i in range(pieces):
            surface = ConvectiveSurface(area=0.12 / pieces)
            size = {"length": 0.6 / pieces, "diameter": D, "surface": surface}
            g.add_element(ChannelElement(f"{e}_{i}", f"{e}{i}", f"{e}{i + 1}", **size))
    layers = [WallLayer(8e-3, 20.0, material="haynes230")]
    for i in range(pieces):
        for (a, *_), (b, *_) in zip(ducts, ducts[1:], strict=False):
            g.add_wall(ThermalWall(f"{a}{b}{i}", f"{a}_{i}", f"{b}_{i}", layers=layers))
    r = NetworkSolver(g).solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    return np.array([r[f"{e}_{pieces - 1}.Tt_out"] for e, *_ in ducts]), r


@pytest.mark.parametrize("third", [False, True])
def test_a_wall_in_one_piece_is_nearly_that_in_many(third: bool) -> None:
    """1.9 K and 2.4 K off over 1200 K, where h at the inlets left 12 and 10, and a
    quarter of it with each halving, where it was half."""
    exact = _side_by_side(24, third)[0]
    off = [np.abs(_side_by_side(n, third)[0] - exact).max() for n in (1, 2, 4)]
    assert off[0] < 3.0
    assert off[1] < 0.3 * off[0] and off[2] < 0.3 * off[1]


def test_the_means_are_settled(monkeypatch: pytest.MonkeyPatch) -> None:
    """Far below what a flow or a temperature is solved to; at 1e-8 they are not."""

    def moved() -> float:
        got = _side_by_side(1, True)[0]
        with monkeypatch.context() as m:
            m.setattr(solver_module, "_MEAN_TOL", 1e-14)
            return float(np.abs(got - _side_by_side(1, True)[0]).max())

    assert moved() < 1e-8
    monkeypatch.setattr(solver_module, "_MEAN_TOL", 1e-6)
    assert moved() > 1e-8


def test_what_is_reported_is_the_walls_average() -> None:
    """The heat is UA times the difference reported, with and without a neighbour,
    and the faces lie where it passes the films. Recovery is taken at the mean too:
    a few hundredths of a kelvin here."""
    r = _side_by_side(1, True)[1]
    for w in ("hc0", "cw0"):
        Q, UA = r[f"{w}.Q"], r[f"{w}.UA"]
        assert abs(Q) > 10.0
        assert pytest.approx(UA * (r[f"{w}.T_aw_a"] - r[f"{w}.T_aw_b"]), rel=1e-3) == Q
        face_a, face_b = r[f"{w}.T_interface"][0], r[f"{w}.T_interface"][-1]
        assert pytest.approx(0.12 * r[f"{w}.h_a"] * (r[f"{w}.T_aw_a"] - face_a), rel=1e-3) == Q
        assert pytest.approx(0.12 * r[f"{w}.h_b"] * (face_b - r[f"{w}.T_aw_b"]), rel=1e-3) == Q
    assert r["h_0.Tt_out"] < r["hc0.T_aw_a"] < 1500.0


@pytest.mark.parametrize("m", [1e-5, 3e-5, 1e-4])
def test_cold_gas_that_creeps_past_a_hot_one(m: float) -> None:
    """Cold at the inlet and hot all along: its h is some five times the inlet's. The
    slopes of the means point the wrong way there, and following them it kept the
    inlet's h without a word."""
    g = FlowNetwork()
    for e, flow, T in (("h", 0.1, 1950.0), ("c", m, 260.0)):
        g.add_node(MassFlowBoundary(f"{e}0", m_dot=flow, Tt=T, Y=_AIR))
        g.add_node(PressureBoundary(f"{e}1", Pt=2e5, Tt=300.0, Y=_AIR))
        size = {"length": 0.5, "diameter": 0.03, "surface": ConvectiveSurface(area=0.047)}
        g.add_element(ChannelElement(e, f"{e}0", f"{e}1", regime="incompressible", **size))
    g.add_wall(ThermalWall("w", "h", "c", layers=[WallLayer(2e-3, 25.0)]))
    r = NetworkSolver(g).solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    duct = g.elements["c"]
    gas = NetworkMixtureState(2e5, 2e5, Tt=r["w.T_aw_b"], m_dot=m, Y=_AIR)
    assert r["w.T_aw_b"] > 900.0
    assert r["w.h_b"] == pytest.approx(duct.htc_and_T(gas).h, rel=1e-6)


def test_means_that_do_not_settle_are_refused(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(solver_module, "_MEAN_STEPS", 2)
    with pytest.raises(ArithmeticError, match="do not settle"):
        _side_by_side(1)
