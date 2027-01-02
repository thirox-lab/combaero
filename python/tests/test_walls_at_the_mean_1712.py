"""h and k(T) of a wall at its gases' mean temperatures along it (#1712).

They were the inlets', where a gas enters: right at one end of the wall only, and for
a gas at rest a matter of which end it last came from.
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
import pytest

import combaero as cb
import combaero.network.solver as solver_module
from combaero.network import (
    ChannelElement,
    ConvectiveSurface,
    FlowNetwork,
    HeatLoss,
    MassFlowBoundary,
    NetworkMixtureState,
    NetworkSolver,
    PlenumNode,
    PressureBoundary,
    RibbedModel,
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
    """1.8 K and 2.4 K off over 1200 K, where h at the inlets left 12 and 10, and a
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
    slopes of the means point the wrong way there. Following them to the bound and no
    further it kept the inlet's h without a word."""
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


@pytest.mark.parametrize("m", [0.98e-3, 1.0e-3, 1.02e-3])
def test_a_duct_heated_through_transition(m: float) -> None:
    """h falls so fast with the gas's temperature that full steps towards the mean go
    to and fro, 200 K apart: an ordinary duct with one wall was refused."""
    g = FlowNetwork()
    g.add_node(MassFlowBoundary("a", m_dot=m, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("b", Pt=2e5, Tt=300.0, Y=_AIR))
    size = {"length": 0.62, "diameter": 0.0135, "surface": ConvectiveSurface(area=0.0561)}
    g.add_element(ChannelElement("d", "a", "b", **size))
    g.add_wall(ThermalWall("w", "d", None, side_b=HeatLoss(T_ext=1631.0, h=622.0)))
    r = NetworkSolver(g).solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    gas = NetworkMixtureState(2e5, r["a.Pt"], Tt=r["w.T_aw_a"], m_dot=m, Y=_AIR)
    assert r["w.h_a"] == pytest.approx(g.elements["d"].htc_and_T(gas).h, rel=1e-3)
    # An adiabatic wall on the same duct reads the same gas.
    g.add_wall(ThermalWall("i", "d", None, side_b="adiabatic"))
    r = NetworkSolver(g).solve(timeout=30.0)
    assert r["i.T_hot"] == pytest.approx(r["w.T_aw_a"], abs=1e-9)


@pytest.mark.parametrize("ducts", [3, 5])
def test_ducts_at_rest_side_by_side_solve(ducts: int) -> None:
    """Between boundaries at one pressure, with walls between neighbours only: their
    common temperature comes out to a rounding, and a converged solve was lost to it
    in the report."""
    for seed in range(6):
        g = FlowNetwork()
        for i in range(ducts):
            T = (1500.0, 300.0)[i % 2]
            g.add_node(PressureBoundary(f"a{i}", Pt=1e5, Tt=T, Y=_AIR))
            g.add_node(PressureBoundary(f"b{i}", Pt=1e5, Tt=700.0, Y=_AIR))
            surface = ConvectiveSurface(area=0.02 * (1 + i), model=RibbedModel())
            size = {"length": 0.5, "diameter": 0.01 + 0.005 * i, "surface": surface}
            g.add_element(ChannelElement(f"d{i}", f"a{i}", f"b{i}", **size))
        for i in range(1, ducts):
            g.add_wall(ThermalWall(f"w{i}", f"d{i - 1}", f"d{i}", layers=[WallLayer(1e-3, 20.0)]))
        s = NetworkSolver(g)
        x = np.array(s._build_x0())  # noqa: SLF001
        x *= 1.0 + 1e-3 * np.random.default_rng(seed).normal(size=x.size)
        r = s.solve(x0=x, timeout=30.0)
        assert r["__success__"], r["__message__"]


def _search(mean: Callable[[float], float], known: float | None = None) -> float | None:
    """``_settle_means`` for one gas that enters at 1500 K and can come to 300 K, whose
    mean temperature is ``mean`` of the one its h is taken at."""

    def look(T: np.ndarray) -> object:
        off = T - np.array([mean(float(T[0]))])
        return solver_module._AtMeans(T, off, [], np.zeros((1, 1)), None, ([], []), {})  # noqa: SLF001

    def inverse(p: object) -> np.ndarray:
        t = float(p.T[0])
        return np.array([[1.0 / (1.0 - (mean(t + 1e-3) - mean(t - 1e-3)) / 2e-3)]])

    bounds = np.array([300.0]), np.array([1500.0])
    start = None if known is None else np.array([known])
    got = solver_module._settle_means(  # noqa: SLF001
        look, inverse, bounds, start, None, np.array([1500.0]), 1500.0
    )[0]
    return None if got is None else float(got.T[0])


def _cooled(low: float, high: float, at: float) -> Callable[[float], float]:
    """Its mean falls from ``high`` to ``low`` where it is cooler than ``at``."""
    return lambda T: low + (high - low) / (1.0 + np.exp(-(T - at) / 30.0))


def test_the_search_for_the_means() -> None:
    # Where the slopes point away from it, and steeply down.
    for mean in (
        lambda T: 1400.0 - 800.0 * np.exp(-(T - 300.0) / 400.0),
        lambda T: 900.0 - 400.0 * np.tanh((T - 850.0) / 60.0),
    ):
        for known in (None, 300.0, 700.0, 1499.0):
            T = _search(mean, known)
            assert T is not None and pytest.approx(mean(T), abs=1e-6) == T
    # One at 600 K, and a least distance of some kelvins 340 K from it.
    trap = _cooled(600.0, 1000.0, 940.0)
    assert min(abs(t - trap(t)) for t in np.linspace(900.0, 1100.0, 401)) > 1.0
    for known in (None, 1020.0, 1499.0):
        assert _search(trap, known) == pytest.approx(600.0, abs=0.1)
    # Three: the middle one is left, towards the inlet.
    three = _cooled(600.0, 1100.0, 860.0)
    assert _search(three, 865.0) == pytest.approx(1100.0, abs=0.5)
    middle = next(t for t in np.linspace(700.0, 1000.0, 300001) if three(t) > t)
    assert three(middle) == pytest.approx(middle, abs=0.1)
    assert _search(three, middle) == pytest.approx(1100.0, abs=0.5)

    # Down to a rounding no step gets below, or none that low.
    def rough(least: float) -> Callable[[float], float]:
        return lambda T: T - float(np.copysign(max(abs(T - 900.0), least), T - 900.0))

    assert _search(rough(5e-3)) == pytest.approx(900.0, abs=2e-2)
    assert _search(rough(1.0)) is None


@pytest.mark.parametrize("m", [4.925e-3, 5.0e-3, 5.2e-3])
def test_hot_gas_cooled_through_transition(m: float) -> None:
    """It cools the faster the cooler it is: the search came to a stop 190 K from the
    only mean there is."""
    g = FlowNetwork()
    g.add_node(MassFlowBoundary("a", m_dot=m, Tt=1768.3, Y=_AIR))
    g.add_node(PressureBoundary("b", Pt=1e5, Tt=300.0, Y=_AIR))
    size = {"length": 2.626, "diameter": 0.0567, "surface": ConvectiveSurface(area=1.75)}
    g.add_element(ChannelElement("d", "a", "b", **size))
    g.add_wall(ThermalWall("w", "d", None, side_b=HeatLoss(T_ext=368.0, h=184.0)))
    r = NetworkSolver(g).solve(timeout=30.0)
    assert r["__success__"], r["__message__"]


@pytest.mark.parametrize("flow", [1e-11, 1e-13, 1e-15])
def test_a_ring_of_both_arrangements_next_to_rest(flow: float) -> None:
    g = FlowNetwork()
    for i, T in enumerate((1500.0, 300.0, 900.0)):
        g.add_node(MassFlowBoundary(f"a{i}", m_dot=(i + 1) * flow, Tt=T, Y=_AIR))
        g.add_node(PressureBoundary(f"b{i}", Pt=1e5, Tt=300.0, Y=_AIR))
        size = {"length": 0.5, "diameter": 0.02, "surface": ConvectiveSurface(area=0.02)}
        g.add_element(ChannelElement(f"d{i}", f"a{i}", f"b{i}", **size))
    for a, b, way in ((0, 1, "aligned"), (1, 2, "aligned"), (0, 2, "opposed")):
        g.add_wall(ThermalWall(f"w{a}{b}", f"d{a}", f"d{b}", orientation=way))
    r = NetworkSolver(g).solve(timeout=30.0)
    assert r["__success__"], r["__message__"]


def test_means_that_do_not_settle_are_refused(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(solver_module, "_MEAN_STEPS", 2)
    with pytest.raises(ArithmeticError, match="do not settle"):
        _side_by_side(1)
