"""A mass-flow boundary delivers the mix of its own supply and what flows
into it, whichever way its elements are declared (#1263).

A source whose outgoing element runs reversed took the arriving gas's state
alone: its own stream counted in the mass row and not in the mix (500 K where
the mix is 352 K, at a converged root), its state jumped as the element's
flow crossed zero, and readers before and after it in the propagation order
took different gases. One rule now: what a boundary supplies enters at its
given state, what it withdraws leaves at the mix.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from _jacobian_sweep import Case, _dense, point, resolved_solver

import combaero as cb
from combaero.network import (
    ChannelElement,
    CombustorNode,
    CompressorElement,
    ConvectiveSurface,
    EnergyBoundary,
    FlowNetwork,
    FuelBoundary,
    HeatLoss,
    MassFlowBoundary,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    ThermalWall,
    WallLayer,
)
from combaero.network._eval_context import EvalContext

_AIR = list(cb.mole_to_mass(cb.species.dry_air()))


def _pure(name: str) -> list[float]:
    names = list(cb.species.names)
    return [1.0 if n == name else 0.0 for n in names]


def _orifice(g: FlowNetwork, eid: str, a: str, b: str, d: float) -> None:
    g.add_element(OrificeElement(eid, a, b, Cd=0.7, diameter=d, correlation="fixed"))


def _source(*, reversed_leg: bool, m_dot: float = 0.05, Y_a: list[float] | None = None):  # noqa: ANN202
    """Gas from ``a`` into the boundary S, both on to p and o."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=2e5, Tt=500.0, Y=Y_a or _AIR))
    g.add_node(MassFlowBoundary("S", m_dot=m_dot, Tt=300.0, Y=_AIR))
    g.add_node(PlenumNode("p"))
    g.add_node(PressureBoundary("o", Pt=1e5, Tt=300.0, Y=_AIR))
    _orifice(g, "e1", *(("S", "a") if reversed_leg else ("a", "S")), 0.012)
    _orifice(g, "e2", "S", "p", 0.02)
    _orifice(g, "e3", "p", "o", 0.02)
    return g


def _solve(g: FlowNetwork) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60)
    assert r["__success__"], r["__message__"]
    return s, r


def _h(Tt: float, Y: list[float]) -> float:
    return float(cb.h_mass(Tt, cb.mass_to_mole(list(Y))))


def _worst_fd(s: NetworkSolver, x: np.ndarray) -> float:
    """Largest J error against central differences, by row scale."""
    _, J = s._residuals_and_jacobian(x)  # noqa: SLF001
    J = _dense(J)
    scale = np.maximum(np.abs(J) @ np.abs(x), 1e-300)
    worst = 0.0
    for j in range(len(x)):
        h = 1e-6 * max(abs(x[j]), 1e-6)
        xp, xm = x.copy(), x.copy()
        xp[j] += h
        xm[j] -= h
        fd = (np.asarray(s._residuals(xp)) - np.asarray(s._residuals(xm))) / (2.0 * h)  # noqa: SLF001
        worst = max(worst, float(np.max(np.abs(fd - J[:, j]) * abs(x[j]) / scale)))
    return worst


def test_a_source_does_not_depend_on_how_its_leg_is_declared() -> None:
    _, rev = _solve(_source(reversed_leg=True))
    _, fwd = _solve(_source(reversed_leg=False))
    assert rev["e1.m_dot"] < 0.0 < fwd["e1.m_dot"]
    assert -rev["e1.m_dot"] == pytest.approx(fwd["e1.m_dot"], rel=1e-8)
    assert rev["p.Tt"] == pytest.approx(fwd["p.Tt"], rel=1e-8)
    # The enthalpy balance over S, from the boundary's given values.
    m_a = -rev["e1.m_dot"]
    h_mix = (0.05 * _h(300.0, _AIR) + m_a * _h(500.0, _AIR)) / (0.05 + m_a)
    assert _h(rev["p.Tt"], _AIR) == pytest.approx(h_mix, rel=1e-9)
    assert abs(rev["__ledger__"]["energy_closure_rel"]) < 1e-9


def test_the_mixs_jacobian_is_exact_with_a_reversed_leg() -> None:
    """T and composition both mix (CO2 arriving in an air supply)."""
    s, r = _solve(_source(reversed_leg=True, Y_a=_pure("CO2")))
    x = np.array(r["__x_solution__"], dtype=float)
    assert _worst_fd(s, x) < 1e-6
    rng = np.random.default_rng(0)
    assert _worst_fd(s, x * (1.0 + 0.03 * rng.uniform(-1.0, 1.0, len(x)))) < 1e-6


def test_the_supply_is_continuous_as_its_leg_reverses() -> None:
    """The arriving gas enters with weight zero: S stays at its 300 K where
    it used to jump to the 500 K of a 1e-9 kg/s stream."""
    s, r = _solve(_source(reversed_leg=True))
    x = np.array(r["__x_solution__"], dtype=float)
    i = s.unknown_names.index("e1.m_dot")
    Tt = []
    for m in (1e-9, 0.0, -1e-9):
        x[i] = m
        ctx = EvalContext()
        s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
        Tt.append(ctx.nodes["S"].Tt)
    assert Tt == pytest.approx([300.0] * 3, abs=1e-4)


def test_every_reader_takes_the_same_gas() -> None:
    """The splitter's inlet comes last in the pass (the reversed leg closes a
    cycle): the outlet read ahead of it took its fixed 1100 K, its later
    readers the mix. Each outlet it feeds is now at its state."""
    case = Case("splitter", 0, 3, 2)
    _, pt = point(case, "o0 flows +-1e-09")
    s = resolved_solver(case)
    x = pt.x.copy()
    # As much gas back up the splitter leg from o0 as the inlet supplies.
    x[s.unknown_names.index("sp__o0.m_dot")] = -s.network.nodes["in"].m_dot
    ctx = EvalContext()
    s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
    T_in = ctx.nodes["in"].Tt
    assert T_in < 1000.0  # it does mix
    read = [
        (a.Tt, a.weight)
        for arr in ctx.arrivals.values()
        for a in arr
        if a.src == "in" and a.weight > 0.0
    ]
    assert len(read) == 1
    for Tt, _ in read:
        assert Tt == pytest.approx(T_in, rel=1e-9)
    # Its readers' rows carry the mix's sensitivities, read ahead or not.
    assert _worst_fd(s, x) < 1e-6


@pytest.mark.parametrize("reversed_leg", [True, False])
def test_what_a_boundary_withdraws_leaves_at_the_mix(reversed_leg: bool) -> None:
    """m_dot < 0: the boundary draws 0.01 kg/s of a's 500 K gas. Between
    elements the ledger booked it at the boundary's given 300 K and refused
    the root (energy 0.22 relative)."""
    _, r = _solve(_source(reversed_leg=reversed_leg, m_dot=-0.01))
    assert r["p.Tt"] == pytest.approx(500.0, rel=1e-9)
    assert abs(r["__ledger__"]["energy_closure_rel"]) < 1e-9


def test_a_sink_that_supplies_mixes_its_supply() -> None:
    """The mirror case: elements into S only and m_dot < 0 is a supply."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=2e5, Tt=500.0, Y=_AIR))
    g.add_node(MassFlowBoundary("S", m_dot=-0.05, Tt=300.0, Y=_AIR))
    g.add_node(PlenumNode("p"))
    g.add_node(PressureBoundary("o", Pt=1e5, Tt=300.0, Y=_AIR))
    _orifice(g, "e1", "a", "S", 0.012)
    _orifice(g, "e0", "a", "p", 0.004)
    _orifice(g, "e2", "p", "S", 0.02)
    _orifice(g, "e3", "p", "o", 0.02)
    s, r = _solve(g)
    m_a = r["e1.m_dot"]
    assert m_a > 0.0 > r["e2.m_dot"]
    h_mix = (0.05 * _h(300.0, _AIR) + m_a * _h(500.0, _AIR)) / (0.05 + m_a)
    assert _h(r["S.Tt"], _AIR) == pytest.approx(h_mix, rel=1e-9)
    assert _worst_fd(s, np.array(r["__x_solution__"], dtype=float)) < 1e-6


def test_a_pressure_boundary_between_elements_closes_the_ledger() -> None:
    """It is a reservoir each element's stream crosses at, not an injection
    of 0 kg/s: read as one, every such root was refused (mass 0.16)."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("h", Pt=3e5, Tt=700.0, Y=_AIR))
    g.add_node(PressureBoundary("b", Pt=2e5, Tt=400.0, Y=_AIR))
    g.add_node(PlenumNode("p"))
    g.add_node(PressureBoundary("o", Pt=1e5, Tt=300.0, Y=_AIR))
    _orifice(g, "e1", "h", "b", 0.012)
    _orifice(g, "e2", "b", "p", 0.012)
    _orifice(g, "e3", "p", "o", 0.02)
    _, r = _solve(g)
    assert r["p.Tt"] == pytest.approx(400.0, rel=1e-9)
    assert abs(r["__ledger__"]["mass_closure_rel"]) < 1e-9


def test_air_flowing_back_through_a_fuel_boundary_is_not_fuel() -> None:
    """A fuel supply with two legs, one reversed by a 3 bar air plenum: the
    boundary delivers fuel and air to the burner. Its flow is an unknown, so
    the mix has a column for it, and the controller still tells the fuel
    from the oxidizer (the gross outflow read phi 1.52 for 0.39)."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("air", Pt=3e5, Tt=600.0, Y=_AIR))
    g.add_node(FuelBoundary("F", combustor="B", Tt_target=1500.0, Tt=300.0, Y=_pure("CH4")))
    g.add_node(PlenumNode("m"))
    g.add_node(CombustorNode("B"))
    g.add_node(PressureBoundary("o", Pt=1e5, Tt=300.0, Y=_AIR))
    _orifice(g, "ea", "air", "m", 0.03)
    _orifice(g, "el", "F", "m", 0.008)
    _orifice(g, "ef", "F", "B", 0.006)
    _orifice(g, "em", "m", "B", 0.02)
    _orifice(g, "eo", "B", "o", 0.04)
    s, r = _solve(g)
    assert r["el.m_dot"] < 0.0
    assert r["B.Tt"] == pytest.approx(1500.0, abs=1e-3)
    assert r["F.phi"] == pytest.approx(r["B.phi"], rel=5e-3)
    assert r["F.Tt_without_fuel"] == pytest.approx(600.0, abs=1e-3)
    assert _worst_fd(s, np.array(r["__x_solution__"], dtype=float)) < 1e-6


def test_backflow_compressed_with_the_fuel_is_told_from_it() -> None:
    """Air that comes back through the fuel boundary is compressed with the
    fuel on its way to the burner: Tt_without_fuel is that air compressed
    alone, mixed with the rest of the air, from a compressor solved by itself."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("air", Pt=3e5, Tt=600.0, Y=_AIR))
    g.add_node(FuelBoundary("F", combustor="B", Tt_target=1500.0, Tt=300.0, Y=_pure("CH4")))
    g.add_node(PlenumNode("m"))
    g.add_node(PlenumNode("c"))
    g.add_node(CombustorNode("B"))
    g.add_node(PressureBoundary("o", Pt=1e5, Tt=300.0, Y=_AIR))
    _orifice(g, "ea", "air", "m", 0.03)
    _orifice(g, "el", "F", "m", 0.02)
    g.add_element(CompressorElement("k", "F", "c", pressure_ratio=2.0, eta_is=0.8))
    _orifice(g, "ef", "c", "B", 0.01)
    _orifice(g, "em", "m", "B", 0.02)
    _orifice(g, "eo", "B", "o", 0.04)
    _, r = _solve(g)
    assert r["el.m_dot"] < 0.0 < r["k.m_dot"]

    alone = FlowNetwork()
    alone.add_node(PressureBoundary("a", Pt=2e5, Tt=600.0, Y=_AIR))
    alone.add_node(PlenumNode("c"))
    alone.add_node(PressureBoundary("o", Pt=2e5, Tt=300.0, Y=_AIR))
    alone.add_element(CompressorElement("k", "a", "c", pressure_ratio=2.0, eta_is=0.8))
    _orifice(alone, "e", "c", "o", 0.01)
    _, a = _solve(alone)

    m_back, m_direct = -r["el.m_dot"], r["em.m_dot"]
    h = (m_back * _h(a["c.Tt"], _AIR) + m_direct * _h(600.0, _AIR)) / (m_back + m_direct)
    assert _h(r["F.Tt_without_fuel"], _AIR) == pytest.approx(h, rel=1e-7)


@pytest.mark.parametrize("reversed_leg", [True, False])
def test_a_withdrawal_is_no_arrival(reversed_leg: bool) -> None:
    """The record of what arrives holds what flows in only: a withdrawal
    listed at its negative flow lowers the node's inflow for its readers."""
    s, r = _solve(_source(reversed_leg=reversed_leg, m_dot=-0.01))
    x = np.array(r["__x_solution__"], dtype=float)
    ctx = EvalContext()
    s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
    ((m, Tt, _, src),) = s._node_inflow_streams("S", ctx)  # noqa: SLF001
    assert (m, Tt, src) == (pytest.approx(abs(r["e1.m_dot"])), 500.0, "a")


def _walled(*, reversed_leg: bool) -> FlowNetwork:
    """a's gas flows into S through a duct a 1200 K stream heats."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=2e5, Tt=500.0, Y=_AIR))
    g.add_node(PressureBoundary("hi", Pt=2e5, Tt=1200.0, Y=_AIR))
    g.add_node(PressureBoundary("ho", Pt=1.9e5, Tt=300.0, Y=_AIR))
    g.add_node(MassFlowBoundary("S", m_dot=0.05, Tt=300.0, Y=_AIR))
    g.add_node(PlenumNode("h"))
    g.add_node(PlenumNode("p"))
    g.add_node(PressureBoundary("o", Pt=1e5, Tt=300.0, Y=_AIR))
    for eid, a, b in (("e1", *(("S", "a") if reversed_leg else ("a", "S"))), ("h1", "hi", "h")):
        surface = ConvectiveSurface(area=np.pi * 0.03 * 1.5)
        g.add_element(ChannelElement(eid, a, b, length=1.5, diameter=0.03, surface=surface))
    _orifice(g, "h2", "h", "ho", 0.02)
    _orifice(g, "e2", "S", "p", 0.024)
    _orifice(g, "e3", "p", "o", 0.024)
    g.add_wall(ThermalWall("w", element_a="h1", element_b="e1", layers=[WallLayer(0.002, 25.0)]))
    return g


@pytest.mark.parametrize("reversed_leg", [True, False])
def test_a_boundary_takes_the_wall_heat_its_duct_brings(reversed_leg: bool) -> None:
    """The arriving gas is the heated one: its wall heat used to be booked as
    leaving at the boundary while the gas went on without it (p 60 K cold),
    and the Jacobian carried it all the same (1.6e-2 off)."""
    s, r = _solve(_walled(reversed_leg=reversed_leg))
    m_a = abs(r["e1.m_dot"])
    assert r["w.Q"] > 1000.0
    h = (0.05 * _h(300.0, _AIR) + m_a * _h(500.0, _AIR) + r["w.Q"]) / (0.05 + m_a)
    assert _h(r["p.Tt"], _AIR) == pytest.approx(h, rel=1e-8)
    assert "S.Q_wall_out" not in r
    assert r["w.Q_to_boundary"] == 0.0
    assert _worst_fd(s, np.array(r["__x_solution__"], dtype=float)) < 1e-6


@pytest.mark.no_closure_check
@pytest.mark.parametrize(
    ("into_s", "m_dot"), [(True, 0.002), (False, -0.002), (False, 0.002), (True, -0.002)]
)
def test_the_ledger_refuses_a_wrong_mix_at_any_boundary(
    into_s: bool, m_dot: float, monkeypatch: pytest.MonkeyPatch
) -> None:
    """S passes b's or a's gas on in all four. Booked by its elements'
    streams, at the state it delivers, a mix 100 K off closed the balance
    where S was declared a sink."""

    def net() -> FlowNetwork:
        g = FlowNetwork()
        g.add_node(PressureBoundary("a", Pt=2e5, Tt=500.0, Y=_AIR))
        g.add_node(PressureBoundary("b", Pt=1.8e5, Tt=800.0, Y=_AIR))
        g.add_node(MassFlowBoundary("S", m_dot=m_dot, Tt=300.0, Y=_AIR))
        _orifice(g, "e1", *(("a", "S") if into_s else ("S", "a")), 0.012)
        _orifice(g, "e2", *(("b", "S") if into_s else ("S", "b")), 0.012)
        return g

    _, r = _solve(net())
    assert abs(r["__ledger__"]["energy_closure_rel"]) < 1e-9
    mix = MassFlowBoundary.compute_derived_state

    def off(self, streams, **kw):  # noqa: ANN001, ANN003, ANN202
        Tt, Y, res = mix(self, streams, **kw)
        return (Tt + 100.0 if streams else Tt), Y, res

    monkeypatch.setattr(MassFlowBoundary, "compute_derived_state", off)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(net()).solve(timeout=60)
    assert not r["__success__"]
    assert abs(r["__ledger__"]["energy_closure_rel"]) > 0.05


def test_a_heated_loop_through_a_boundary_without_supply_is_refused() -> None:
    """As through a plenum (#1344): the loop's heat has nothing to carry it
    away (28,500 K before the cap ended it). With a supply it has."""

    def point(m_dot: float) -> EvalContext:
        g = FlowNetwork()
        g.add_node(PressureBoundary("B", Pt=2e5, Tt=400.0, Y=_AIR))
        g.add_node(MassFlowBoundary("S", m_dot=m_dot, Tt=300.0, Y=_AIR))
        g.add_node(PlenumNode("P1"))
        g.add_node(PlenumNode("P2"))
        g.nodes["P1"].add_energy_boundary(EnergyBoundary("Q", Q=500.0))
        for eid, a, b in (("a", "S", "P1"), ("b", "P1", "P2"), ("c", "P2", "S"), ("d", "P1", "B")):
            _orifice(g, eid, a, b, 0.02)
        s = NetworkSolver(g)
        x = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
        for eid, m in (("a", 0.02), ("b", 0.02), ("c", 0.02), ("d", 1e-9)):
            x[s.unknown_names.index(f"{eid}.m_dot")] = m
        ctx = EvalContext()
        s._propagate_states(x, with_relay=False, ctx=ctx, untorn=True)  # noqa: SLF001
        return ctx

    with pytest.raises(ValueError, match="no inflow from outside"):
        point(0.0)
    assert point(0.005).nodes["P1"].Tt < 1000.0


@pytest.mark.parametrize("m_dot", [1e-8, 5e-7, 2e-6])
def test_a_walled_outlet_at_a_tiny_set_flow_is_accepted(m_dot: float) -> None:
    """Below 1 mg/s a node takes up part of its heat only, and a root that
    does is refused where the fade could have made it. The one flow into this
    outlet is given: the root is the network's, what is withheld reported."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=2e5, Tt=500.0, Y=_AIR))
    g.add_node(MassFlowBoundary("S", m_dot=m_dot, Tt=300.0, Y=_AIR))
    surface = ConvectiveSurface(area=np.pi * 0.03 * 0.5)
    g.add_element(ChannelElement("e", "a", "S", length=0.5, diameter=0.03, surface=surface))
    loss = HeatLoss(T_ext=900.0, h=50.0)
    g.add_wall(ThermalWall("w", "e", None, side_b=loss, layers=[WallLayer(0.002, 20.0)]))
    _, r = _solve(g)
    assert r["e.m_dot"] == pytest.approx(m_dot, rel=1e-6)
    assert (r["S.Q_withheld"] != 0.0) == (m_dot < 1e-6)
