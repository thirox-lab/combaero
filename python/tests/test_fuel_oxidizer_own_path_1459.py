"""A fuel controller's oxidizer through a turbomachine it shares with
premixed fuel arrives at its own temperature (#1459).

The oxidizer's arriving state was the combustor's inflow less the fuel taken
out at the boundary's Tt: exact through adiabatic mixing, but a compressor
after a premix plenum then counted all of its work to the oxidizer. Air and
CH4 premixed and compressed at PR 4 read 478.19 K lean and 558.26 K rich;
air compressed alone reaches 470.05 K.

Ground truth: the compressor's own outlet state for air alone at the
plenum's inlet state (CompressorElement.outlet_stagnation).
"""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    CombustorNode,
    CompressorElement,
    FlowNetwork,
    FuelBoundary,
    LosslessConnectionElement,
    NetworkMixtureState,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    TeeJunctionElement,
    TurbineElement,
)
from combaero.network._eval_context import EvalContext

_AIR = list(cb.mole_to_mass(cb.species.dry_air()))
_CH4 = [0.0] * len(_AIR)
_CH4[cb.species_index_from_name("CH4")] = 1.0


def _net(branch: str, compressor: bool = True, premix: bool = True) -> FlowNetwork:
    """Air (1.5 bar, 300 K) and CH4 (300 K) into a premix plenum, then a
    compressor (PR 4, eta 0.85) or a plain connection, into the combustor;
    out through an orifice to 3 bar (1 bar without the compressor); target
    1600 K. ``premix=False`` injects the fuel at the combustor instead."""

    def orf(eid: str, a: str, b: str, d: float) -> OrificeElement:
        return OrificeElement(eid, a, b, Cd=0.7, diameter=d, correlation="fixed")

    g = FlowNetwork()
    g.add_node(PressureBoundary("air", Pt=1.5e5, Tt=300.0, Y=_AIR))
    g.add_node(PlenumNode("pre"))
    g.add_node(PlenumNode("cmb_in"))
    g.add_node(CombustorNode("cmb"))
    g.add_node(PressureBoundary("out", Pt=3e5 if compressor else 1e5, Tt=300.0, Y=_AIR))
    g.add_node(
        FuelBoundary("fuel", combustor="cmb", Tt_target=1600.0, Tt=300.0, Y=_CH4, branch=branch)
    )
    g.add_element(orf("ea", "air", "pre", 0.03))
    g.add_element(orf("ef", "fuel", "pre" if premix else "cmb", 0.01))
    if compressor:
        g.add_element(CompressorElement("comp", "pre", "cmb_in", pressure_ratio=4.0, eta_is=0.85))
    else:
        g.add_element(LosslessConnectionElement("comp", "pre", "cmb_in"))
    g.add_element(LosslessConnectionElement("l", "cmb_in", "cmb"))
    g.add_element(orf("eo", "cmb", "out", 0.03))
    return g


def _air_compressed_alone() -> float:
    comp = CompressorElement("c", "a", "b", pressure_ratio=4.0, eta_is=0.85)
    state = NetworkMixtureState(P=1.5e5, Pt=1.5e5, Tt=300.0, Y=_AIR)
    return float(comp.outlet_stagnation(state)[0])


@pytest.mark.parametrize("branch", ["lean", "rich"])
def test_the_oxidizer_through_a_shared_compressor_is_air_compressed_alone(branch: str) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(_net(branch)).solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    assert r["fuel.Tt_without_fuel"] == pytest.approx(_air_compressed_alone(), rel=1e-9)


@pytest.mark.parametrize(("compressor", "premix"), [(False, True), (True, False)])
def test_no_shared_machine_keeps_the_subtraction(compressor: bool, premix: bool) -> None:
    """A premix with no machine after it, or fuel injected at the combustor
    behind a compressor on the air alone: the oxidizer is the air as it
    arrives (300 K adiabatic; compressed alone), as before."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(_net("lean", compressor=compressor, premix=premix)).solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    expected = _air_compressed_alone() if compressor else 300.0
    assert r["fuel.Tt_without_fuel"] == pytest.approx(expected, rel=1e-9)


def _fuel(name: str) -> list[float]:
    names = list(cb.species.names)
    X = [0.0] * len(names)
    if name == "CH4":
        X[names.index("CH4")] = 1.0
    else:  # H2/N2 50/50 by mole: N2 is the main species by mass, and in the air
        X[names.index("H2")] = 0.5
        X[names.index("N2")] = 0.5
    return list(cb.mole_to_mass(X))


def _comp_out(T_in: float, eta: float) -> float:
    comp = CompressorElement("c", "a", "b", pressure_ratio=4.0, eta_is=eta)
    return float(comp.outlet_stagnation(NetworkMixtureState(P=1e5, Pt=1e5, Tt=T_in, Y=_AIR))[0])


def _mix(parts: list[tuple[float, float]]) -> float:
    X = list(cb.mass_to_mole(_AIR))
    h = sum(m * float(cb.h_mass(T, X)) for m, T in parts) / sum(m for m, _ in parts)
    return float(cb.calc_T_from_h_mass(h, X, T_guess=400.0))


def _bypass(branch: str, fuel: str, premix_machine: bool, bypass_machine: bool, join: str):
    """Air a1 (300 K) premixed with the fuel in p1, then a compressor (or a
    plain connection) to c1; air a2 (600 K) to c2, through its own compressor
    or not; c1 and c2 join at a mixer M before the combustor, or at it."""

    def orf(eid: str, a: str, b: str, d: float) -> OrificeElement:
        return OrificeElement(eid, a, b, Cd=0.7, diameter=d, correlation="fixed")

    g = FlowNetwork()
    g.add_node(PressureBoundary("a1", Pt=1.5e5, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("a2", Pt=1.5e5 if bypass_machine else 6.5e5, Tt=600.0, Y=_AIR))
    for n in ("p1", "c1", "b1", "c2") + (("M",) if join == "mixer" else ()):
        g.add_node(PlenumNode(n))
    g.add_node(CombustorNode("cmb"))
    g.add_node(PressureBoundary("out", Pt=3e5 if premix_machine else 1e5, Tt=300.0, Y=_AIR))
    g.add_node(
        FuelBoundary(
            "fuel", combustor="cmb", Tt_target=1700.0, Tt=300.0, Y=_fuel(fuel), branch=branch
        )
    )
    g.add_element(orf("e1", "a1", "p1", 0.03))
    g.add_element(orf("ef", "fuel", "p1", 0.01))
    if premix_machine:
        g.add_element(CompressorElement("m1", "p1", "c1", pressure_ratio=4.0, eta_is=0.85))
    else:
        g.add_element(LosslessConnectionElement("m1", "p1", "c1"))
    g.add_element(orf("e2", "a2", "b1", 0.02))
    if bypass_machine:
        g.add_element(CompressorElement("m2", "b1", "c2", pressure_ratio=4.0, eta_is=0.80))
    else:
        g.add_element(LosslessConnectionElement("m2", "b1", "c2"))
    dst = "M" if join == "mixer" else "cmb"
    g.add_element(orf("j1", "c1", dst, 0.05))
    g.add_element(orf("j2", "c2", dst, 0.05))
    if join == "mixer":
        g.add_element(LosslessConnectionElement("jm", "M", "cmb"))
    g.add_element(orf("eo", "cmb", "out", 0.04))
    return g


@pytest.mark.parametrize(
    ("branch", "fuel", "premix_machine", "bypass_machine", "join"),
    [
        ("lean", "CH4", True, False, "mixer"),
        ("rich", "CH4", True, False, "mixer"),
        ("rich", "H2N2", True, False, "mixer"),
        ("lean", "H2N2", False, True, "cmb"),
    ],
)
def test_each_oxidizer_stream_arrives_at_its_own_temperature(
    branch: str, fuel: str, premix_machine: bool, bypass_machine: bool, join: str
) -> None:
    """#1493 review: a 600 K air bypass meeting a compressed premix at a mixer
    was weighted by flows still holding the fuel (CH4 rich 17 K off); a fuel
    whose main species the air also holds (H2/N2: N2) split the fuel by it
    (63 K off where the premix has no machine and the subtraction was exact).
    The oxidizer is each air stream at its own temperature, mixed by the air
    flows."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(_bypass(branch, fuel, premix_machine, bypass_machine, join)).solve(
            timeout=60.0
        )
    assert r["__success__"], r["__message__"]
    T1 = _comp_out(300.0, 0.85) if premix_machine else 300.0
    T2 = _comp_out(600.0, 0.80) if bypass_machine else 600.0
    expected = _mix([(r["e1.m_dot"], T1), (r["e2.m_dot"], T2)])
    assert r["fuel.Tt_without_fuel"] == pytest.approx(expected, rel=1e-9)


def _orf(eid: str, a: str, b: str, d: float) -> OrificeElement:
    return OrificeElement(eid, a, b, Cd=0.7, diameter=d, correlation="fixed")


def _loop(branch: str, exhaust: bool) -> FlowNetwork:
    """Air and CH4 premixed in pre, compressed to c1 and burnt; a 2 cm orifice
    recirculates c1 back to pre (``exhaust=False``), or a 6 mm one the
    combustor's products (``exhaust=True``, exhaust gas recirculation)."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("air", Pt=1.5e5, Tt=300.0, Y=_AIR))
    g.add_node(
        FuelBoundary(
            "fuel",
            combustor="cmb",
            Tt_target=1400.0 if exhaust else 1600.0,
            Tt=300.0,
            Y=_CH4,
            branch=branch,
        )
    )
    g.add_node(PlenumNode("pre"))
    g.add_node(PlenumNode("c1"))
    g.add_node(CombustorNode("cmb"))
    g.add_node(PressureBoundary("out", Pt=4.5e5, Tt=300.0, Y=_AIR))
    g.add_element(_orf("ea", "air", "pre", 0.03))
    g.add_element(_orf("ef", "fuel", "pre", 0.01))
    g.add_element(CompressorElement("mach", "pre", "c1", pressure_ratio=4.0, eta_is=0.85))
    g.add_element(LosslessConnectionElement("l", "c1", "cmb"))
    if exhaust:
        g.add_element(_orf("rec", "cmb", "pre", 0.006))
    else:
        g.add_element(_orf("rec", "c1", "pre", 0.02))
    g.add_element(_orf("eo", "cmb", "out", 0.03))
    return g


@pytest.mark.parametrize("branch", ["lean", "rich"])
def test_a_loop_around_the_compressor_settles_the_fuel_fraction(branch: str) -> None:
    """#1493 review round 2: a premix whose compressor outlet recirculates to
    it. The fuel's fraction there is m_f / (m_a + m_f) exactly; a sweep capped
    at the node count stopped short (0.2941 against 0.3013 rich, 8.3 K). The
    oxidizer: air at 300 K mixed with its own recirculated share, compressed,
    at the fixed point."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(_loop(branch, exhaust=False)).solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    m_a, m_r, m_f = r["ea.m_dot"], r["rec.m_dot"], r["fuel.m_dot"]
    m_rox = m_r * (1.0 - m_f / (m_a + m_f))
    Tp = 300.0
    for _ in range(200):
        Tp = _mix([(m_a, 300.0), (m_rox, _comp_out(Tp, 0.85))])
    assert r["fuel.Tt_without_fuel"] == pytest.approx(_comp_out(Tp, 0.85), rel=1e-9)


def _subtraction_only(monkeypatch: pytest.MonkeyPatch, net: FlowNetwork) -> tuple[dict, dict]:
    """The solve, and the same with the own-path enthalpy switched off."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(net()).solve(timeout=60.0)
        monkeypatch.setattr(NetworkSolver, "_oxidizer_enthalpy_alone", lambda *args, **kwargs: None)
        r0 = NetworkSolver(net()).solve(timeout=60.0)
    return r, r0


def _tee_premix() -> FlowNetwork:
    """The fuel reaches the premix through a merging legacy tee."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("air", Pt=1.5e5, Tt=300.0, Y=_AIR))
    g.add_node(
        FuelBoundary("fuel", combustor="cmb", Tt_target=1600.0, Tt=300.0, Y=_CH4, branch="lean")
    )
    for n in ("airp", "fuelp", "pre", "c1"):
        g.add_node(PlenumNode(n))
    g.add_node(CombustorNode("cmb"))
    g.add_node(PressureBoundary("out", Pt=3e5, Tt=300.0, Y=_AIR))
    g.add_element(_orf("ea", "air", "airp", 0.03))
    g.add_element(LosslessConnectionElement("ef", "fuel", "fuelp"))
    g.add_element(
        TeeJunctionElement(
            id="tin",
            common_node="pre",
            straight_node="airp",
            branch_node="fuelp",
            tee_type="merging",
            theta=math.radians(90.0),
            F_C=2e-3,
            psi=1.0,
        )
    )
    g.add_element(CompressorElement("mach", "pre", "c1", pressure_ratio=4.0, eta_is=0.85))
    g.add_element(LosslessConnectionElement("l", "c1", "cmb"))
    g.add_element(_orf("eo", "cmb", "out", 0.03))
    return g


def _exhaust_into_air_line() -> FlowNetwork:
    """The premix compressed into the combustor as in ``_loop``, and a second
    air line A, compressed into the combustor too, that takes part of the
    combustor's exhaust through a 6 mm orifice: the products come back to the
    combustor without passing a node that holds the fuel (#1493 review round
    3)."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("air", Pt=1.5e5, Tt=300.0, Y=_AIR))
    g.add_node(
        FuelBoundary("fuel", combustor="cmb", Tt_target=1400.0, Tt=300.0, Y=_CH4, branch="lean")
    )
    for n in ("pre", "c1", "A", "c2"):
        g.add_node(PlenumNode(n))
    g.add_node(CombustorNode("cmb"))
    g.add_node(PressureBoundary("out", Pt=4.5e5, Tt=300.0, Y=_AIR))
    g.add_element(_orf("ea", "air", "pre", 0.03))
    g.add_element(_orf("ef", "fuel", "pre", 0.01))
    g.add_element(CompressorElement("mach", "pre", "c1", pressure_ratio=4.0, eta_is=0.85))
    g.add_element(LosslessConnectionElement("l", "c1", "cmb"))
    g.add_element(_orf("eb", "air", "A", 0.02))
    g.add_element(_orf("rec", "cmb", "A", 0.006))
    g.add_element(CompressorElement("mach2", "A", "c2", pressure_ratio=4.0, eta_is=0.85))
    g.add_element(_orf("l2", "c2", "cmb", 0.03))
    g.add_element(_orf("eo", "cmb", "out", 0.03))
    return g


def _recuperator() -> FlowNetwork:
    """The premix compressed into c1, then through channel sh (the cold side
    of a recuperator) to the combustor; the exhaust through channel hot,
    walled to sh: the products' heat reaches the oxidizer through a wall only
    (#1493 review round 4)."""
    from combaero.network import ChannelElement, ConvectiveSurface, ThermalWall, WallLayer
    from combaero.network.components import SmoothModel

    g = FlowNetwork()
    g.add_node(PressureBoundary("air", Pt=1.5e5, Tt=300.0, Y=_AIR))
    g.add_node(
        FuelBoundary("fuel", combustor="cmb", Tt_target=1300.0, Tt=300.0, Y=_CH4, branch="lean")
    )
    for n in ("pre", "c1", "c2", "h1"):
        g.add_node(PlenumNode(n))
    g.add_node(CombustorNode("cmb"))
    g.add_node(PressureBoundary("out", Pt=4.0e5, Tt=300.0, Y=_AIR))
    g.add_element(_orf("ea", "air", "pre", 0.03))
    g.add_element(_orf("ef", "fuel", "pre", 0.01))
    g.add_element(CompressorElement("mach", "pre", "c1", pressure_ratio=4.0, eta_is=0.85))
    surface = ConvectiveSurface(model=SmoothModel())
    g.add_element(ChannelElement("sh", "c1", "c2", length=2.0, diameter=0.05, surface=surface))
    g.add_element(LosslessConnectionElement("l", "c2", "cmb"))
    g.add_element(_orf("eo", "cmb", "h1", 0.04))
    g.add_element(
        ChannelElement(
            "hot",
            "h1",
            "out",
            length=2.0,
            diameter=0.05,
            surface=ConvectiveSurface(model=SmoothModel()),
        )
    )
    g.add_wall(ThermalWall("w", "sh", "hot", layers=[WallLayer(0.001, 20.0)]))
    return g


@pytest.mark.parametrize(
    "net",
    [lambda: _loop("lean", exhaust=True), _exhaust_into_air_line, _recuperator, _tee_premix],
    ids=[
        "exhaust-into-the-premix",
        "exhaust-into-an-air-line",
        "exhaust-heat-through-a-wall",
        "fuel-through-a-junction",
    ],
)
def test_where_the_own_path_does_not_apply_the_subtraction_stands(
    net, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The combustor's products recirculated into the premix or into an air
    line that feeds the combustor, or their heat brought to the oxidizer
    through a wall (the oxidizer alone would burn nothing and bring them back
    cold: 564 K against 600 K, 548 K against 577 K, 470 K against 618 K;
    #1493 review rounds 2 to 4), and fuel that reaches the premix through a
    junction element (its flows are not split): the oxidizer is the
    subtraction's, as before, bitwise."""
    r, r0 = _subtraction_only(monkeypatch, net)
    assert r["__success__"], r["__message__"]
    assert r["fuel.Tt_without_fuel"] == r0["fuel.Tt_without_fuel"]


def test_a_machine_after_the_combustor_does_not_take_the_own_path() -> None:
    """Only a machine whose inlet carries this controller's fuel takes the
    oxidizer's own path; a turbine after a rich combustor (its products hold
    CH4) did, at round 1 (#1493 review)."""

    def orf(eid: str, a: str, b: str, d: float) -> OrificeElement:
        return OrificeElement(eid, a, b, Cd=0.7, diameter=d, correlation="fixed")

    g = FlowNetwork()
    g.add_node(PressureBoundary("air", Pt=2e5, Tt=300.0, Y=_AIR))
    g.add_node(
        FuelBoundary("fuel", combustor="cmb", Tt_target=1500.0, Tt=300.0, Y=_CH4, branch="rich")
    )
    g.add_node(PlenumNode("pre"))
    g.add_node(CombustorNode("cmb"))
    g.add_node(PlenumNode("t_in"))
    g.add_node(PressureBoundary("out", Pt=0.5e5, Tt=300.0, Y=_AIR))
    g.add_element(orf("ea", "air", "pre", 0.03))
    g.add_element(orf("ef", "fuel", "pre", 0.01))
    g.add_element(LosslessConnectionElement("l", "pre", "cmb"))
    g.add_element(orf("eo", "cmb", "t_in", 0.04))
    g.add_element(TurbineElement("turb", "t_in", "out", pressure_ratio=1.5, eta_is=0.85))
    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    x = np.asarray(r["__x_solution__"], dtype=float)
    fnode = g.nodes["fuel"]
    ctx = s._last_solve_ctx  # noqa: SLF001
    fuel_nodes = s._fuel_only_nodes(fnode, x, ctx=ctx)  # noqa: SLF001
    assert s._oxidizer_enthalpy_alone(fnode, x, fuel_nodes, ctx) is None  # noqa: SLF001


def test_an_unsettled_own_path_gives_no_enthalpy() -> None:
    """The untorn oxidizer-only propagation (#1493 after #1494) that stops
    unsettled gives None, not its last pass: where the oxidizer's own loop
    has no fixed point (a failed solve's iterate) that pass read 8.4e23 K.
    Here the loop's root, with the pass cap at 2 for the own path."""
    s = NetworkSolver(_loop("lean", exhaust=False))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60.0)
        assert r["__success__"], r["__message__"]
        x = np.array(r["__x_solution__"])
        ctx = EvalContext()
        s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
        fuel = s.network.nodes["fuel"]
        assert s._oxidizer_enthalpy_alone(fuel, x, {"fuel"}, ctx) is not None  # noqa: SLF001
        s._MAX_PROPAGATION_PASSES = 2  # noqa: SLF001
        assert s._oxidizer_enthalpy_alone(fuel, x, {"fuel"}, ctx) is None  # noqa: SLF001
