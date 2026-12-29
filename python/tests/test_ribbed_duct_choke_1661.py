"""Compressible ribbed and pin-fin ducts at their own states (#1659, #1661).

Their row had one density for the friction and no term that knew the speed of
sound: up to 18 % too much flow for the acceleration friction causes, and Mach 3
at a pressure ratio of 4, reported as solved.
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
    MassFlowBoundary,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PinFinModel,
    PlenumNode,
    PressureBoundary,
    RibbedModel,
)

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _fd_jacobian import fd_jacobian, scaled_error  # noqa: E402
from _station_balance import isentropic_flux  # noqa: E402

_AIR = cb.species.dry_air_mass()
_X = cb.mass_to_mole(_AIR)
_D = 0.025
_A = math.pi / 4.0 * _D**2


def _surface(pins: bool = False, f_mult: float = 1.0) -> ConvectiveSurface:
    model = PinFinModel(N_rows=4) if pins else RibbedModel(e_D=0.05, p_e=10.0, W_H=1.0)
    return ConvectiveSurface(area=0.004, model=model, f_multiplier=f_mult)


def _between(Pt_a: float, Pt_b: float, T_b: float = 300.0) -> FlowNetwork:
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=Pt_a, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("b", Pt=Pt_b, Tt=T_b, Y=_AIR))
    return g


def _duct(Pt_a: float, Pt_b: float, *, pins: bool = False, **kw: object) -> FlowNetwork:
    g = _between(Pt_a, Pt_b)
    kw.setdefault("surface", _surface(pins))
    g.add_element(ChannelElement("d", "a", "b", length=0.05, diameter=_D, **kw))
    return g


def _chain(
    n: int, length: float, Pt_a: float, reverse: bool = False, taper: float = 0.0
) -> FlowNetwork:
    """``n`` ribbed segments from rest into 1 bar, stations between them, the
    outlet ``taper`` smaller than the inlet."""
    g = _between(Pt_a, 1.0e5)
    names = ["a", *(f"s{i}" for i in range(1, n)), "b"]
    names = names[::-1] if reverse else names
    for name in names[1:-1]:
        g.add_node(PlenumNode(name))
    for i in range(n):
        kw: dict = {"from_kappa": 0.0, "prev_seg": f"d{i - 1}"} if i else {}
        kw |= {} if n > 1 or reverse else {"entry_K": 0.0}  # else a plain channel
        kw |= {"to_kappa": 0.0, "next_seg": f"d{i + 1}"} if i < n - 1 else {}
        at = [_A * (1.0 - taper * ((n - k) if reverse else k) / n) for k in (i, i + 1)]
        kw |= {"area": at[0], "area_to": at[1]}
        e = CrossflowSegmentElement(f"d{i}", *names[i : i + 2], length=length / n, **kw)
        e.surface = _surface()
        g.add_element(e)
    return g


def _solve(g: FlowNetwork) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(g)
    r = s.solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    return s, r


def _slope_error(g: FlowNetwork) -> float:
    s, r = _solve(g)
    x = np.array(r["__x_solution__"])
    x = x * (1.0 + 1e-4 * np.sin(np.arange(x.size)))  # off the root
    J = s._residuals_and_jacobian(x)[1].toarray()  # noqa: SLF001
    return float(scaled_error(J, fd_jacobian(s, x), x).max())


def _marched_total(m: float, fL_D: float, P_exit: float) -> float:
    """Fanno flow from its ODE, dP/dx = -(f / 2D) G^2 v / (1 + G^2 dv/dP), from
    the exit back to the inlet, and the total pressure there. In r^2 = 1 - x / L,
    in which the slope at a sonic exit has a limit."""
    G = m / _A

    def v(P: float) -> float:
        head = cb.channel_entry_head(m, P, 300.0, _X, _A, 0.0).dP
        T = 300.0
        for _ in range(60):  # h(T) + (G v)^2 / 2 = h(T0)
            rho = cb.density(T, P, _X)
            f = cb.h_mass(300.0, _X) - cb.h_mass(T, _X) - 0.5 * (G / rho) ** 2
            T += f / (cb.cp_mass(T, _X) + (G / rho) ** 2 / T)
        assert head >= 0.0
        return 1.0 / cb.density(T, P, _X)

    def slope(r: float, P: float) -> float:
        h = 1e-5 * P
        dv = (v(P + h) - v(P - h)) / (2.0 * h)
        return 2.0 * r * 0.5 * fL_D * G * G * v(P) / (1.0 + G * G * dv)

    n, P = 200, P_exit
    for i in range(n):
        r, dr = i / n, 1.0 / n
        k1 = slope(r + 1e-9, P)
        k2 = slope(r + dr / 2, P + dr / 2 * k1)
        k3 = slope(r + dr / 2, P + dr / 2 * k2)
        k4 = slope(r + dr, P + dr * k3)
        P += dr / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return P + cb.channel_entry_head(m, P, 300.0, _X, _A, 0.0).dP


@pytest.mark.parametrize("fL_D", [0.13, 1.29])
@pytest.mark.parametrize("PR", [1.3, 1.8])
def test_the_rise_is_the_fanno_line(fL_D: float, PR: float) -> None:
    """Against the marched ODE, and a round trip through the element."""
    g = _chain(1, fL_D * _D / 0.1, PR * 1.0e5)
    _, r = _solve(g)
    m, f = r["d0.m_dot"], r["d0.f"]
    Pt = _marched_total(m, f * fL_D / 0.1, 1.0e5)
    # f is reported at the inlet's Re, the row's is the exit's: 1e-3 of it.
    assert Pt == pytest.approx(PR * 1.0e5, rel=3e-4)


def test_a_channel_into_a_plenum_brings_its_total() -> None:
    """As a smooth one does: its exit's total pressure is the plenum's."""
    g = _between(1.08e5, 1.0e5)
    g.add_node(PlenumNode("p"))
    g.add_element(ChannelElement("d", "a", "p", length=0.05, diameter=_D, surface=_surface()))
    g.add_element(LosslessConnectionElement("l", "p", "b"))
    r = _solve(g)[1]
    m = r["d.m_dot"]
    out = _solver_tools.approach_static_pressure(r["p.Pt"], 300.0, m / _A, _AIR, False)
    assert float(out.P) < 0.85 * r["p.Pt"]
    Pt = _marched_total(m, r["d.f"] * 0.05 / _D, float(out.P))
    assert Pt == pytest.approx(1.08e5, rel=3e-4)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("n", [2, 8])
@pytest.mark.parametrize("fL_D", [0.02, 0.43, 1.29])
def test_a_chain_is_the_duct_it_divides(fL_D: float, n: int, reverse: bool) -> None:
    """At a pressure ratio of 3: 1, 11 and 18 % too much before, in any number
    of segments."""
    length = fL_D * _D / 0.1
    m1 = _solve(_chain(1, length, 3.0e5))[1]["d0.m_dot"]
    r = _solve(_chain(n, length, 3.0e5, reverse))[1]
    assert abs(r["d0.m_dot"]) == pytest.approx(m1, rel=1e-3)
    assert r["d0.choked" if reverse else f"d{n - 1}.choked"] == 1.0


@pytest.mark.parametrize("pins", [False, True])
def test_a_channel_chokes(pins: bool) -> None:
    """Its flow goes with the inlet's pressure from there on (and f(Re), which
    falls for pins), not with the outlet's, and stays below a smooth duct's."""
    runs = {PR: _solve(_duct(PR * 1.0e5, 1.0e5, pins=pins))[1] for PR in (1.2, 4.0, 6.0)}
    assert runs[1.2]["d.choked"] == 0.0 and runs[1.2]["d.mach_out"] < 0.9
    for PR in (4.0, 6.0):
        r = runs[PR]
        assert r["d.choked"] == 1.0
        if not pins:  # pins choke between them, not at the exit
            assert r["d.mach_out"] == pytest.approx(1.0, abs=1e-6)
        smooth = _solve(_duct(PR * 1.0e5, 1.0e5, surface=None))[1]
        assert r["d.m_dot"] < smooth["d.m_dot"]
        lower = _solve(_duct(PR * 1.0e5, 0.7e5, pins=pins))[1]
        assert lower["d.m_dot"] == pytest.approx(r["d.m_dot"], rel=1e-9)
    assert runs[6.0]["d.m_dot"] == pytest.approx(
        1.5 * runs[4.0]["d.m_dot"], rel=0.04 if pins else 5e-3
    )


@pytest.mark.parametrize("S_D", [1.5, 2.5])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("segment", [False, True])
def test_a_pin_fin_duct_chokes_between_its_pins(S_D: float, reverse: bool, segment: bool) -> None:
    """Nearly without friction it passes the isentropic choked flow of the gap,
    0.33 and 0.60 of the duct: up to 77 % less than the duct's own choke would
    let through with friction (review of #1664)."""
    model = PinFinModel(N_rows=4, S_D=S_D)
    surface = ConvectiveSurface(area=0.004, model=model, f_multiplier=1e-6)
    ends = ("b", "a") if reverse else ("a", "b")
    g = _between(2.2e5, 1.0e5)
    if segment:
        kw: dict = {} if reverse else {"entry_K": 0.0}  # bare, and stationed
        e = CrossflowSegmentElement("d", *ends, length=0.05, area=_A, **kw)
        e.surface = surface
    else:
        e = ChannelElement("d", *ends, length=0.05, diameter=_D, surface=surface)
    g.add_element(e)
    r = _solve(g)[1]
    G = max(isentropic_flux(2.2e5, 300.0, p * 2.2e5, _X) for p in np.linspace(0.5, 0.56, 61))
    gap = _A * cb.pin_fin_amin_over_afrontal(model.geometry())
    assert abs(r["d.m_dot"]) == pytest.approx(G * gap, rel=1e-4)
    assert r["d.choked"] == 1.0
    surface.f_multiplier = 1.0
    assert _solve(g)[1]["d.choked"] == 1.0
    assert _slope_error(g) < 1e-6


def _pin_chain(n: int, rows: int, ratio: float, PR: float, reverse: bool = False) -> FlowNetwork:
    """``rows`` pin rows in ``n`` segments, the outlet ``ratio`` of the inlet,
    from rest (forwards by an ``entry_K``) into 1 bar."""
    g = _chain(n, 0.05, PR * 1.0e5, reverse, taper=1.0 - ratio)
    for e in g.elements.values():
        e.surface = ConvectiveSurface(area=0.004, model=PinFinModel(N_rows=rows // n))
    return g


@pytest.mark.parametrize("PR", [1.5, 4.0])
@pytest.mark.parametrize("ratio", [0.6, 1.3, 2.0])
def test_a_tapered_pin_fin_duct_chokes_at_its_narrowest_gap(ratio: float, PR: float) -> None:
    """The first row's in a widening one, the last's in a contracting one,
    against a segment for each row: 3 to 33 % too much with the last row's in
    both (review of #1664), 7 % at 0.6 with the gap of the mean section."""
    one, each = (_solve(_pin_chain(n, 4, ratio, PR))[1] for n in (1, 4))
    assert one["d0.m_dot"] == pytest.approx(each["d0.m_dot"], rel=0.02)
    assert one["d0.choked"] == 1.0
    # The duct ahead of the first pins is not at Mach 1; nor is it where they
    # choke.
    assert one["d0.M_in_duct"] == pytest.approx(each["d0.M_in_duct"], rel=0.05)
    assert one["d0.M_in_duct"] < 0.5 and one["d0.mach_in"] < 0.5


@pytest.mark.parametrize("PR", [1.5, 4.0])
@pytest.mark.parametrize("reverse", [False, True])
def test_widening_pin_segments_choke_behind_a_station(reverse: bool, PR: float) -> None:
    """Two segments, the second fed by a station's static."""
    g = _pin_chain(2, 4, 2.0, PR, reverse)
    r = _solve(g)[1]
    flow = _solve(_pin_chain(4, 4, 2.0, PR, reverse))[1]["d0.m_dot"]
    assert r["d0.m_dot"] == pytest.approx(flow, rel=0.02)
    # Hot methane joining there: the station's temperature and composition move
    # with the flows.
    CH4 = [0.0] * len(_AIR)
    CH4[cb.species_index_from_name("CH4")] = 1.0
    g.add_node(PressureBoundary("hot", Pt=2.0 * PR * 1.0e5, Tt=1200.0, Y=CH4))
    g.add_element(OrificeElement("j", "hot", "s1", Cd=0.8, correlation="fixed", diameter=5e-3))
    assert _solve(g)[1]["s1.Tt"] > 310.0
    assert _slope_error(g) < 1e-6


@pytest.mark.parametrize("S_D", [1.5, 2.5])
def test_the_duct_ahead_of_choked_pins_reads_its_own_mach_number(S_D: float) -> None:
    """The subsonic Mach number of the pins' area ratio, from rest (a total
    pressure there) and behind a station (a static one)."""
    model = PinFinModel(N_rows=2, S_D=S_D)
    ratio = cb.pin_fin_amin_over_afrontal(model.geometry())
    g = _chain(2, 0.05, 4.0e5, taper=-1.0)
    for e in g.elements.values():
        e.surface = ConvectiveSurface(area=0.004, model=model)
    r = _solve(g)[1]
    for i in range(2):
        M = r[f"d{i}.M_in_duct"]
        assert r[f"d{i}.choked"] == 1.0
        flow_function = M * (1.2 / (1.0 + 0.2 * M * M)) ** 3  # A* / A at gamma 1.4
        assert flow_function == pytest.approx(ratio, rel=0.01)


def test_choked_pins_leave_a_plenum_its_head() -> None:
    """Their exit is slower than sound and meets the plenum's total; only a
    sonic exit loses its head."""
    heads = []
    for bore in (0.0199, 0.0205, 0.03):
        g = _between(3.0e5, 1.0e5)
        g.add_node(PlenumNode("p"))
        g.add_element(
            ChannelElement("d", "a", "p", length=0.05, diameter=_D, surface=_surface(True))
        )
        g.add_element(ChannelElement("t", "p", "b", length=0.05, diameter=bore))
        r = _solve(g)[1]
        heads.append((r["d.choked"], r["d.exit_head_recovered"]))
    assert [c for c, _ in heads] == [0.0, 1.0, 1.0]
    assert heads[1][1] == pytest.approx(heads[0][1], rel=0.2)
    assert heads[2][1] == 0.0


def test_a_choked_exit_recovers_no_head() -> None:
    """Into a plenum below the sonic pressure: nothing of the head arrives."""
    for PR, choked in ((1.05, False), (3.0, True)):
        g = _between(PR * 1.0e5, 1.0e5)
        g.add_node(PlenumNode("p"))
        g.add_element(ChannelElement("d", "a", "p", length=0.05, diameter=_D, surface=_surface()))
        g.add_element(LosslessConnectionElement("l", "p", "b"))
        r = _solve(g)[1]
        assert r["d.choked"] == float(choked)
        assert (r["d.exit_head_recovered"] == 0.0) == choked


@pytest.mark.parametrize("taper", [-1.0, 0.4])
def test_a_tapers_inlet_is_read_in_its_own_section(taper: float) -> None:
    """From rest the row accelerates the gas in the leaving section; the report
    has the inlet's own. A widening duct is at Mach 1 there when choked."""
    r = _solve(_chain(1, 0.1, 1.5e5, taper=taper))[1]
    m, A_in = r["d0.m_dot"], _A
    if taper < 0.0:
        assert r["d0.choked"] == 1.0 and r["d0.M_in_duct"] == 1.0
        return
    at = _solver_tools.approach_static_pressure(1.5e5, 300.0, m / A_in, _AIR, False)
    st = cb.complete_state(300.0, float(at.P), _X)
    # Mach number from the flow at that static, T from energy at constant cp.
    u = m / (A_in * st.thermo.rho)
    assert r["d0.M_in_duct"] == pytest.approx(u / st.thermo.a, rel=0.03)


def test_a_tapers_friction_is_in_its_leaving_section() -> None:
    """One contracting segment against the chain that divides it: -0.4 %, and
    +3.4 % with the friction in the mean section."""
    m = [_solve(_chain(n, 0.3, 1.5e5, taper=0.4))[1]["d0.m_dot"] for n in (1, 16)]
    assert m[0] == pytest.approx(m[1], rel=0.01)


def test_without_friction_it_is_the_isentropic_nozzle() -> None:
    r = _solve(_duct(3.0e5, 1.0e5, surface=_surface(f_mult=1e-6)))[1]
    head = _solver_tools.sonic_static_pressure(300.0, r["d.m_dot"] / _A, _AIR)
    at_star = cb.channel_entry_head(r["d.m_dot"], float(head.P), 300.0, _X, _A, 0.0)
    assert float(head.P) + at_star.dP == pytest.approx(3.0e5, rel=1e-6)
    G = max(isentropic_flux(3.0e5, 300.0, p * 3.0e5, _X) for p in np.linspace(0.5, 0.56, 61))
    assert r["d.m_dot"] == pytest.approx(G * _A, rel=1e-4)


@pytest.mark.parametrize("pins", [False, True])
def test_slow_flow_is_the_incompressible_row(pins: bool) -> None:
    """The two differ by the Mach number squared, a few parts in 1e4 here."""
    m = [
        _solve(_duct(1.0005e5, 1.0e5, pins=pins, regime=regime))[1]["d.m_dot"]
        for regime in ("compressible", "incompressible")
    ]
    assert m[0] == pytest.approx(m[1], rel=6e-4)


def test_a_reversed_channel_is_its_mirror_image() -> None:
    for PR in (1.4, 4.0):
        fwd = _solve(_duct(PR * 1.0e5, 1.0e5))[1]
        back = _solve(_duct(1.0e5, PR * 1.0e5))[1]
        assert back["d.m_dot"] == pytest.approx(-fwd["d.m_dot"], rel=1e-9)
        assert back["d.mach_in"] == pytest.approx(fwd["d.mach_out"], rel=1e-9)
        assert back["d.choked"] == fwd["d.choked"]


@pytest.mark.parametrize("pins", [False, True])
@pytest.mark.parametrize("Pt_b", [1.0e5, 1.3e5, 4.0e5])
@pytest.mark.parametrize("middle", ["plenum", "chamber"])
def test_the_slopes_meet_finite_differences(middle: str, Pt_b: float, pins: bool) -> None:
    """Two channels through a node, forwards, backwards and choked, with a
    methane stream that moves the plenum's gas."""
    g = _between(1.2e5, Pt_b, T_b=900.0)
    if middle == "plenum":
        g.add_node(PlenumNode("p"))
        CH4 = [0.0] * len(_AIR)
        CH4[cb.species_index_from_name("CH4")] = 1.0
        g.add_node(MassFlowBoundary("fuel", m_dot=2e-3, Tt=350.0, Y=CH4))
        g.add_element(LosslessConnectionElement("l", "fuel", "p"))
    else:
        g.add_node(MomentumChamberNode("p", area=5e-4))
    for name, ends, d in (("d1", ("a", "p"), 0.025), ("d2", ("p", "b"), 0.022)):
        g.add_element(ChannelElement(name, *ends, length=0.1, diameter=d, surface=_surface(pins)))
    assert _slope_error(g) < 1e-6


@pytest.mark.parametrize("fL_D", [0.02, 1.29])
def test_a_choked_chains_slopes_meet_finite_differences(fL_D: float) -> None:
    assert _slope_error(_chain(3, fL_D * _D / 0.1, 3.0e5)) < 1e-6


@pytest.mark.parametrize("taper", [0.0, 0.3])
@pytest.mark.parametrize("reverse", [False, True])
def test_a_segment_reports_its_own_ends(reverse: bool, taper: float) -> None:
    """Along a choked chain the Mach number rises from each end to the next, to
    1 where the last segment delivers, whichever way it was drawn."""
    r = _solve(_chain(4, 0.2, 3.0e5, reverse, taper))[1]
    machs = [(r[f"d{i}.M_in_duct"], r[f"d{i}.M_exit_duct"]) for i in range(4)]
    along = [M for pair in (machs[::-1] if reverse else machs) for M in pair]
    assert all(b > a - 1e-9 for a, b in zip(along, along[1:], strict=False))
    assert along[-1] == pytest.approx(1.0, abs=1e-6)
    for a, b in zip(along[1:-1:2], along[2::2], strict=True):  # the same gas at a station
        assert a == pytest.approx(b, rel=1e-6)
