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
    HeatLoss,
    LosslessConnectionElement,
    MomentumChamberNode,
    NetworkSolver,
    PinFinModel,
    PlenumNode,
    PressureBoundary,
    RibbedModel,
    ThermalWall,
    WallLayer,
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


def _head(Pt: float, T0: float, G: float, incompressible: bool) -> float:
    """rho V^2 / 2 of the flux ``G`` that comes to rest at ``Pt``."""
    X = cb.mass_to_mole(_AIR)
    if incompressible:
        return 0.5 * G * G / cb.density(T0, Pt, X)
    P = float(_solver_tools.approach_static_pressure(Pt, T0, G, _AIR, False).P)
    T = T0
    for _ in range(50):  # h(T) + V^2 / 2 = h(T0)
        V = G / cb.density(T, P, X)
        T += (cb.h_mass(T0, X) - 0.5 * V * V - cb.h_mass(T, X)) / cb.cp_mass(T, X)
    return 0.5 * G * G / cb.density(T, P, X)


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
    head = _head(r["p.Pt"], 300.0, m / A, regime == "incompressible")
    assert r["d.exit_head_recovered"] == pytest.approx(head, rel=1e-6)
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


@pytest.mark.parametrize("ratio", [0.5, 0.7, 0.9])
@pytest.mark.parametrize("f_mult", [0.01, 1.0])
def test_a_contraction_next_to_its_choke_solves(ratio: float, f_mult: float) -> None:
    """Cold, over the onset of the choke. With the mean section's static taken
    from the choke on alone, the row jumped there off the root: up to 27 of 60
    of these stalled (review of #1670)."""
    choked = set()
    for PR in np.arange(1.83, 2.0, 0.01):
        g = _net(ratio, float(PR), f_mult=f_mult)
        g.elements["d"].length = 0.01
        choked.add(_solve(g)[1]["d.choked"])
    assert choked == {0.0, 1.0}


def test_the_row_of_a_contraction_has_no_jump() -> None:
    """Off the root too: around the flow at which its end chokes."""
    s, r = _solve(_net(0.7, 1.88, f_mult=0.01))
    x, step = np.array(r["__x_solution__"]), 1e-4
    F = [s._residuals_and_jacobian(x * k)[0][0] for k in np.arange(0.98, 1.05, step)]  # noqa: SLF001
    # Smooth to a kink: no step of a thousandth of the flow in a ten-thousandth.
    assert np.abs(np.diff(F)).max() < 10.0 * step * r["d.m_dot"]


def _heated(ratio: float, PR: float, into: str, f_mult: float = 1.0) -> FlowNetwork:
    g = _net(ratio, PR, into=into, f_mult=f_mult)
    g.add_wall(
        ThermalWall(
            "w",
            "d",
            None,
            side_b=HeatLoss(T_ext=1500.0, h=3000.0),
            layers=[WallLayer(1e-3, 20.0)],
        )
    )
    return g


@pytest.mark.parametrize(("ratio", "f_mult"), [(0.5, 1.0), (0.8, 1.0), (0.8, 3.0)])
def test_a_heated_contraction_into_a_plenum_solves(ratio: float, f_mult: float) -> None:
    """Over the onset too: 7, 6 and 8 of 30 stalled."""
    choked = set()
    for PR in np.arange(1.004, 1.12, 0.008):
        choked.add(_solve(_heated(ratio, float(PR), "plenum", f_mult))[1]["d.choked"])
    assert choked == {0.0, 1.0}


@pytest.mark.parametrize("into", ["boundary", "plenum"])
def test_a_heated_contraction_ends_at_its_own_temperature(into: str) -> None:
    """Choked, the flow is the sonic one of the exit's T0 and total pressure:
    2 % off with the inlet's in the mean section. The head it brings to a plenum
    was 31 % low."""
    s, r = _solve(_heated(0.7, 2.5 if into == "boundary" else 1.1, into))
    x = np.array(r["__x_solution__"]) * 1.0001
    J = s._residuals_and_jacobian(x)[1].toarray()  # noqa: SLF001
    assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-6
    assert r["d.choked"] == 1.0
    r0 = _solve(_heated(0.7, 1.003, "plenum", 3.0))[1]
    m, X = r0["d.m_dot"], cb.mass_to_mole(_AIR)
    T0 = cb.calc_T_from_h_mass(cb.h_mass(300.0, X) - r0["w.Q"] / m, X)
    assert T0 > 330.0 and r0["d.choked"] == 0.0
    head = _head(r0["p.Pt"], T0, m / (0.7 * _A), False)
    assert r0["d.exit_head_recovered"] == pytest.approx(head, rel=1e-6)


@pytest.mark.parametrize("q", [0.7, 0.9])
def test_a_contraction_with_a_tail_solves(q: float) -> None:
    """Between stations: a contraction, then 10 mm of its narrow section. Its
    end is next to Mach 1 by nature: 6 and 3 of 16 stalled for a while."""
    for PR in np.geomspace(1.6, 5.0, 16):
        g = FlowNetwork()
        g.add_node(PressureBoundary("a", Pt=float(PR) * 1.0e5, Tt=300.0, Y=_AIR))
        g.add_node(PressureBoundary("b", Pt=1.0e5, Tt=300.0, Y=_AIR))
        g.add_node(PlenumNode("s"))
        for e in (
            CrossflowSegmentElement(
                "s1", "a", "s", 0.03, _A, area_to=_A * q, to_kappa=0.5, next_seg="s2"
            ),
            CrossflowSegmentElement("s2", "s", "b", 0.01, _A * q, from_kappa=0.5, prev_seg="s1"),
        ):
            e.surface = ConvectiveSurface(area=0.002, f_multiplier=0.1 if q == 0.9 else 1.0)
            g.add_element(e)
        _solve(g)


_REPORT = ("mach_in", "mach_out", "M_in_duct", "M_exit_duct", "velocity", "rho_ref", "Re")
_REPORT += ("exit_head_recovered", "dP_momentum")


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize("surface", ["smooth", "ribs", "pins"])
@pytest.mark.parametrize(
    ("PR", "into", "reverse"),
    [(1.1, "boundary", False), (1.1, "boundary", True), (3.0, "boundary", True)]
    + [(1.01, "plenum", False), (1.01, "chamber", False)],
)
def test_the_report_of_a_slight_taper_is_a_channels(
    PR: float, into: str, reverse: bool, surface: str, regime: str
) -> None:
    """Each end in its own section. It read the reservoirs' states: Mach 0.57 at
    an inlet at 0.88, and 1.16 at another."""
    a, b = (
        _solve(_net(q, PR, into=into, reverse=reverse, surface=surface, regime=regime))[1]
        for q in (1.0, 1.0 - 1e-7)
    )
    for key in _REPORT:
        if f"d.{key}" not in a:
            assert f"d.{key}" not in b and regime == "incompressible"
            continue
        assert b[f"d.{key}"] == pytest.approx(a[f"d.{key}"], rel=1e-5, abs=1e-3), key


@pytest.mark.parametrize("surface", ["smooth", "ribs"])
@pytest.mark.parametrize("ratio", [0.5, 1.5])
def test_the_report_has_each_end_in_its_own_section(ratio: float, surface: str) -> None:
    r = _solve(_net(ratio, 1.05, surface=surface))[1]
    X, G = cb.mass_to_mole(_AIR), r["d.m_dot"] / _A
    assert r["d.mach_out"] == r["d.M_exit_duct"]
    for key, Pt in (("mach_in", 1.05e5), ("mach_out", None)):
        at = 1.0e5
        flux = G if Pt else G / ratio
        if Pt:
            at = float(_solver_tools.approach_static_pressure(Pt, 300.0, flux, _AIR, False).P)
        M = r[f"d.{key}"]
        # The flux of that Mach number at that static pressure and T0 = 300 K.
        T = cb.fanno_state_at_mach(flux, 300.0, M, X).T
        assert flux == pytest.approx(cb.density(T, at, X) * M * cb.speed_of_sound(T, X), rel=1e-6)


@pytest.mark.parametrize("ratio", [0.7, 1.3])
def test_its_start_guess_pays_its_exit_head(ratio: float) -> None:
    """As its row does into a boundary, and as a channel's: 2.3 times as much
    flow without."""
    seeds = []
    for q in (1.0, 1.0 - 1e-6, ratio):
        g = _net(q, 1.05)
        g.resolve_all_topology()
        X = cb.mass_to_mole(_AIR)
        seeds.append(g.elements["d"]._seed_flow(1.05e5, 1.0e5, 300.0, X, _AIR))  # noqa: SLF001
    assert seeds[1] == pytest.approx(seeds[0], rel=1e-5)
    m = _solve(_net(ratio, 1.05))[1]["d.m_dot"]
    assert 0.5 * m < seeds[2] < 1.5 * m


def test_a_contraction_into_a_narrow_chamber_starts_at_its_throat() -> None:
    """Into 1.2 of its exit's section: 8 of 40 stalled from the mean section's
    flow, half again the throat's."""
    for PR in np.linspace(1.6, 3.0, 12):
        g = FlowNetwork()
        g.add_node(PressureBoundary("a", Pt=float(PR) * 1.0e5, Tt=300.0, Y=_AIR))
        g.add_node(PressureBoundary("b", Pt=1.0e5, Tt=300.0, Y=_AIR))
        g.add_node(MomentumChamberNode("p", area=0.6 * _A))
        behind = math.sqrt(4.0 * 0.6 * _A / math.pi)
        g.add_element(ChannelElement("l", "p", "b", length=0.05, diameter=behind))
        g.add_element(CrossflowSegmentElement("d", "a", "p", 0.05, _A, area_to=0.5 * _A))
        _solve(g)


@pytest.mark.parametrize("PR", [2.27, 2.37, 2.47])
def test_a_contraction_into_a_chamber_of_one_and_a_half(PR: float) -> None:
    """The incompressible stand-in it starts from has the throat's limit too:
    without it that began at 0.193 kg/s where 0.129 pass, and stalled."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=PR * 1.0e5, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("b", Pt=1.0e5, Tt=300.0, Y=_AIR))
    g.add_node(MomentumChamberNode("p", area=0.75 * _A))
    behind = math.sqrt(4.0 * 0.75 * _A / math.pi)
    g.add_element(ChannelElement("l", "p", "b", length=0.1, diameter=behind))
    g.add_element(CrossflowSegmentElement("d", "a", "p", 0.05, _A, area_to=0.5 * _A))
    _solve(g)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("PR", [1.03, 3.0])
def test_the_report_at_a_chamber_is_in_the_ends_own_section(PR: float, reverse: bool) -> None:
    """A widening duct into a chamber reported Mach 1.13 there, at PR 3, and
    0.40 for 0.31 at 1.03: the mean section's."""
    r = _solve(_net(2.0, PR, into="chamber", reverse=reverse))[1]
    G, X = abs(r["d.m_dot"]) / (2.0 * _A), cb.mass_to_mole(_AIR)
    P = max(r["p.P"], float(_solver_tools.sonic_static_pressure(300.0, G, _AIR).P))
    M = r["d.mach_in" if reverse else "d.mach_out"]
    assert M <= 1.0 + 1e-9
    if r["p.P"] == P:
        T = r["p.T"]
        assert pytest.approx(G / cb.density(T, P, X) / cb.speed_of_sound(T, X), rel=1e-6) == M


def test_a_choked_end_at_a_chamber_reports_its_own_speed() -> None:
    """The sonic one, not that of the chamber's lower pressure."""
    r = _solve(_net(0.5, 3.0, into="chamber", reverse=True))[1]
    son = _solver_tools.sonic_static_pressure(300.0, abs(r["d.m_dot"]) / (0.5 * _A), _AIR)
    assert r["p.P"] < 0.9 * float(son.P)
    a = cb.fanno_state_at_mach(abs(r["d.m_dot"]) / (0.5 * _A), 300.0, 1.0, cb.mass_to_mole(_AIR))
    assert r["d.mach_in"] == 1.0
    assert r["d.velocity"] == pytest.approx(cb.speed_of_sound(a.T, cb.mass_to_mole(_AIR)), rel=1e-6)


def test_a_choked_inlet_behind_a_chamber_reports_its_own_speed() -> None:
    """Mach 1 beside 203 m/s, the chamber's state (review of #1670)."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=3.0e5, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("b", Pt=1.0e5, Tt=300.0, Y=_AIR))
    g.add_node(MomentumChamberNode("p", area=4.0 * _A))
    g.add_element(ChannelElement("l", "a", "p", length=0.05, diameter=0.05))
    g.add_element(CrossflowSegmentElement("d", "p", "b", 0.05, _A, area_to=2.0 * _A))
    r, X = _solve(g)[1], cb.mass_to_mole(_AIR)
    at = cb.fanno_state_at_mach(r["d.m_dot"] / _A, 300.0, 1.0, X)
    assert (r["d.mach_in"], r["d.M_in_duct"]) == pytest.approx((1.0, 1.0), abs=1e-9)
    assert r["d.velocity"] == pytest.approx(cb.speed_of_sound(at.T, X), rel=1e-6)
