"""A tapered crossflow segment with neither a station nor ``entry_K`` (#1668).

It ran as a channel of its mean section and passed up to 48 % more than its
narrowest one can.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

import combaero as cb
from combaero import _solver_tools
from combaero.network import (
    ChannelElement,
    ConvectiveSurface,
    CrossflowSegmentElement,
    FlowNetwork,
    LosslessConnectionElement,
    MomentumChamberNode,
    NetworkSolver,
    PinFinModel,
    PlenumNode,
    PressureBoundary,
    RibbedModel,
)

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _fd_jacobian import fd_jacobian, scaled_error  # noqa: E402
from _station_balance import isentropic_flux  # noqa: E402

_AIR = cb.species.dry_air_mass()
_A = math.pi / 4.0 * 0.025**2
_MODELS = {
    "smooth": None,
    "ribs": RibbedModel(e_D=0.05, p_e=10.0, W_H=1.0),
    "pins": PinFinModel(N_rows=4),
}


def _net(
    ratio: float,
    PR: float,
    *,
    surface: str = "smooth",
    into: str = "boundary",
    regime: str = "compressible",
    reverse: bool = False,
    f_mult: float = 1.0,
    **kw: object,
) -> FlowNetwork:
    """A segment from ``PR`` bar and 25 mm to ``ratio`` of that section, into a
    boundary at 1 bar or a node before it."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=PR * 1.0e5, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("b", Pt=1.0e5, Tt=300.0, Y=_AIR))
    end = "b"
    if into != "boundary":
        end = "p"
        link = ("b", "p") if reverse else ("p", "b")
        if into == "plenum":
            g.add_node(PlenumNode("p"))
            g.add_element(LosslessConnectionElement("l", *link))
        else:
            g.add_node(MomentumChamberNode("p", area=4.0 * _A))
            g.add_element(ChannelElement("l", *link, length=0.05, diameter=0.05))
    ends, sections = ("a", end), (_A, _A * ratio)
    if reverse:
        ends, sections = ends[::-1], sections[::-1]
    e = CrossflowSegmentElement(
        "d", *ends, 0.05, sections[0], area_to=sections[1], regime=regime, **kw
    )
    if _MODELS[surface] is not None or f_mult != 1.0:
        s = {} if _MODELS[surface] is None else {"model": _MODELS[surface]}
        e.surface = ConvectiveSurface(area=0.004, f_multiplier=f_mult, **s)
    g.add_element(e)
    return g


def _solve(g: FlowNetwork) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(g)
    r = s.solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    return s, r


@pytest.mark.parametrize("surface", ["smooth", "ribs", "pins"])
@pytest.mark.parametrize("ratio", [0.5, 2.0])
@pytest.mark.parametrize("PR", [1.05, 4.0])
def test_into_a_boundary_it_is_the_duct_with_a_lossless_entry(
    ratio: float, PR: float, surface: str
) -> None:
    """Both take the inlet's total pressure and lose the head of their own exit.
    By the mean section 35 to 48 % too much at a pressure ratio of 4."""
    m = [
        _solve(_net(ratio, PR, surface=surface, reverse=back, **kw))[1]["d.m_dot"]
        for back, kw in ((False, {"entry_K": 0.0}), (False, {}), (True, {}))
    ]
    assert m[1] == pytest.approx(m[0], rel=1e-9)
    assert m[2] == pytest.approx(-m[0], rel=1e-9)


@pytest.mark.parametrize("into", ["boundary", "plenum"])
@pytest.mark.parametrize("ratio", [0.5, 2.0])
def test_without_friction_it_passes_its_narrowest_sections_flow(ratio: float, into: str) -> None:
    r = _solve(_net(ratio, 3.0, into=into, f_mult=1e-2))[1]
    X = cb.mass_to_mole(_AIR)
    G = max(isentropic_flux(3.0e5, 300.0, p * 3.0e5, X) for p in np.linspace(0.5, 0.56, 61))
    assert r["d.m_dot"] == pytest.approx(G * _A * min(1.0, ratio), rel=2e-3)
    assert r["d.choked"] == 1.0


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize("ratio", [0.5, 2.0])
def test_a_plenum_takes_its_total_pressure(ratio: float, regime: str) -> None:
    """As a channel's: only friction is lost, and the report has the head the
    plenum takes up, at the segment's own exit."""
    r = _solve(_net(ratio, 1.005, into="plenum", regime=regime, f_mult=5.0))[1]
    m, A = r["d.m_dot"], _A * ratio
    into_boundary = _solve(_net(ratio, 1.005, regime=regime, f_mult=5.0))[1]["d.m_dot"]
    assert m > 1.1 * into_boundary
    at = _solver_tools.approach_static_pressure(
        r["p.Pt"], 300.0, m / A, _AIR, regime == "incompressible"
    )
    assert r["d.exit_head_recovered"] == pytest.approx(r["p.Pt"] - float(at.P), rel=1e-9)
    assert r["d.exit_head_recovered"] > 50.0


@pytest.mark.parametrize("surface", ["smooth", "ribs"])
@pytest.mark.parametrize("ratio", [0.5, 2.0])
@pytest.mark.parametrize("reverse", [False, True])
def test_the_regimes_meet_at_low_mach_number(ratio: float, surface: str, reverse: bool) -> None:
    """Incompressible the exit head was the mean section's as well: 48 % too
    much flow into half the section."""
    m = [
        _solve(_net(ratio, 1.002, surface=surface, regime=regime, reverse=reverse))[1]["d.m_dot"]
        for regime in ("compressible", "incompressible")
    ]
    assert m[0] == pytest.approx(m[1], rel=5e-3)


def test_a_slight_taper_is_a_channel() -> None:
    """No step at a taper of nothing, into any kind of node; incompressible to
    the Mach number squared, by where each takes its density."""
    for into in ("boundary", "plenum", "chamber"):
        for regime in ("compressible", "incompressible"):
            m = [
                _solve(_net(q, 1.02, into=into, regime=regime))[1]["d.m_dot"]
                for q in (1.0 - 1e-6, 1.0, 1.0 + 1e-6)
            ]
            rel = 1e-4 if regime == "compressible" else 1e-3
            assert m == pytest.approx([m[1]] * 3, rel=rel), (into, regime)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("into", ["boundary", "plenum", "chamber"])
@pytest.mark.parametrize("ratio", [0.5, 2.0])
@pytest.mark.parametrize("PR", [1.05, 1.6])
def test_the_slopes_meet_finite_differences(
    PR: float, ratio: float, into: str, reverse: bool
) -> None:
    cases = (("smooth", "compressible"), ("ribs", "compressible"), ("smooth", "incompressible"))
    for surface, regime in cases:
        s, r = _solve(_net(ratio, PR, surface=surface, into=into, regime=regime, reverse=reverse))
        x = np.array(r["__x_solution__"])
        x = x * (1.0 + 1e-4 * np.sin(np.arange(x.size)))
        J = s._residuals_and_jacobian(x)[1].toarray()  # noqa: SLF001
        assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-6


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("f_mult", [1e-3, 0.03, 0.1])
@pytest.mark.parametrize("ratio", [0.5, 0.9])
def test_a_choked_contraction_solves_with_little_friction(
    ratio: float, f_mult: float, reverse: bool
) -> None:
    """Its throat's total pressure drove the mean section's duct: with little
    friction a flow without a bound on its slope, and a third to a half of these
    stalled. Its static has the same root."""
    for PR in (1.3, 2.3, 3.2, 4.6):
        s, r = _solve(_net(ratio, PR, into="plenum", f_mult=f_mult, reverse=reverse))
        assert r["d.choked"] == 1.0
        assert r["d.exit_head_recovered"] == 0.0
        x = np.array(r["__x_solution__"]) * (1.0 + 1e-6)
        J = s._residuals_and_jacobian(x)[1].toarray()  # noqa: SLF001
        assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-6


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("surface", ["smooth", "ribs"])
@pytest.mark.parametrize("K", [0.5, 1.5])
def test_an_entry_loss_ahead_of_a_choked_contraction(K: float, surface: str, reverse: bool) -> None:
    """K heads of its exit's flow, on top of the sonic total pressure there;
    reversed the entry is an exit and costs nothing."""
    g = _net(0.6, 4.0, f_mult=1e-3, entry_K=K, surface=surface)
    if reverse:  # drawn against its flow, which leaves by the small section
        g = _net(1.0 / 0.6, 1.0, f_mult=1e-3, entry_K=K, surface=surface)
        g.nodes["b"].Pt = 4.0e5
    r = _solve(g)[1]
    A = _A if reverse else 0.6 * _A
    m = abs(r["d.m_dot"])
    son = float(_solver_tools.sonic_static_pressure(300.0, m / A, _AIR).P)
    X = cb.mass_to_mole(_AIR)
    total = son + cb.channel_entry_head(m, son, 300.0, X, A, 0.0).dP
    if not reverse:
        # The smooth row takes the loss at the outlet node's static, 1 bar (#1656).
        P = son if surface == "ribs" else 1.0e5
        T = cb.fanno_state_at_mach(m / A, 300.0, 1.0, X).T if surface == "ribs" else None
        if T is None:
            head = cb.channel_entry_head(m, P, 300.0, X, A, 1.0).dP
            total += K * (head - cb.channel_entry_head(m, P, 300.0, X, A, 0.0).dP)
        else:
            total += K * m**2 / (2.0 * cb.density(T, P, X) * A**2)
    assert total == pytest.approx(4.0e5, rel=4e-3)
    assert r["d.choked"] == 1.0


@pytest.mark.parametrize("reverse", [False, True])
def test_a_choked_contraction_fed_by_a_mix(reverse: bool) -> None:
    """Hot air and methane meet ahead of it: the throat's static moves with the
    gas's temperature and composition."""
    g = FlowNetwork()
    CH4 = [0.0] * len(_AIR)
    CH4[cb.species_index_from_name("CH4")] = 1.0
    for n, P, T, Y in (("a", 4.0e5, 900.0, _AIR), ("f", 5.0e5, 350.0, CH4), ("b", 1.0e5, 300.0, _AIR)):  # fmt: skip
        g.add_node(PressureBoundary(n, Pt=P, Tt=T, Y=Y))
    g.add_node(PlenumNode("m"))
    for n, d in (("a", 0.03), ("f", 0.004)):
        ends = ("m", n) if reverse and n == "a" else (n, "m")
        g.add_element(ChannelElement(f"c{n}", *ends, length=0.05, diameter=d))
    ends, areas = (("b", "m"), (0.5 * _A, _A)) if reverse else (("m", "b"), (_A, 0.5 * _A))
    g.add_element(CrossflowSegmentElement("d", *ends, 0.05, areas[0], area_to=areas[1]))
    s, r = _solve(g)
    assert r["d.choked"] == 1.0 and r["m.Tt"] < 895.0
    x = np.array(r["__x_solution__"])
    x = x * (1.0 + 1e-4 * np.sin(np.arange(x.size)))
    J = s._residuals_and_jacobian(x)[1].toarray()  # noqa: SLF001
    assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-6


@pytest.mark.parametrize("ratio", [0.5, 1.0, 2.0])
def test_a_lone_segment_into_a_chamber_starts_as_a_channel(ratio: float) -> None:
    """Between two chambers' or plenums' total pressures the same start as a
    ChannelElement's: 9 to 19 of 40 of these pressure ratios stalled (#1669)."""
    for PR in np.linspace(1.6, 4.6, 7):
        r = _solve(_net(ratio, float(PR), into="chamber"))[1]
        assert r["d.choked"] == 1.0


def test_a_segment_that_is_a_channel_bounds_a_junction() -> None:
    """A chamber smaller than its choked flow needs stands for the plenum ahead
    of the duct behind it (#788), whatever the class of the duct that feeds it."""
    m = []
    for segment in (False, True):
        g = FlowNetwork()
        for n, P in (("a", 3.0e5), ("b", 1.0e5)):
            g.add_node(PressureBoundary(n, Pt=P, Tt=300.0, Y=_AIR))
        g.add_node(MomentumChamberNode("p", area=1.5 * _A))
        g.add_element(
            CrossflowSegmentElement("d", "a", "p", 0.05, _A, roughness=1e-5)
            if segment
            else ChannelElement("d", "a", "p", length=0.05, diameter=0.025)
        )
        g.add_element(ChannelElement("l", "p", "b", length=0.05, diameter=0.05))
        r = _solve(g)[1]
        assert r["__choked_bounded_junctions__"] == ["p"]
        m.append(r["d.m_dot"])
    assert m[1] == pytest.approx(m[0], rel=1e-9)
