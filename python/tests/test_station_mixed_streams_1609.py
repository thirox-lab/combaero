"""A station with a jet and a bleed counts each by what it does (#1609).

One stream enters, another leaves at the same node. Only their difference took
axial momentum along, 16 to 20 % of the duct's dynamic head at 12 % of its flow
in and out. (An impingement array drained at its rows, a double-walled liner,
has this layout too; ``ImpingementPlateElement`` refuses it until #468.)
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    CrossflowSegmentElement,
    EffusionPlateElement,
    FlowNetwork,
    HoleCd,
    MassFlowBoundary,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    TeeJunctionElement,
)

sys.path.insert(0, str(Path(__file__).parent))
from _fd_jacobian import fd_jacobian, scaled_error  # noqa: E402

_AIR = cb.species.dry_air_mass()
_X = cb.species.dry_air()
_BLEED = cb.STATION_KAPPA_BLEED_BASSETT
_AREA = 5e-4


def _duct(order: str, m_in: float, m_out: float, away: str = "") -> FlowNetwork:
    """0.05 kg/s along a duct; ``m_in`` enters and ``m_out`` leaves at one
    station ("one"), or at two a micron apart in either order. The holes named
    in ``away`` (j, b) are declared from the station to their boundary."""
    g = FlowNetwork()
    g.add_node(MassFlowBoundary("in", m_dot=0.05, Tt=400.0, Y=_AIR))
    g.add_node(PlenumNode("a"))
    g.add_node(PressureBoundary("out", Pt=1.0e5, Tt=400.0, Y=_AIR))
    g.add_element(OrificeElement("o", "in", "a", diameter=0.024, Cd=0.6, correlation="fixed"))
    stations = ["st"] if order == "one" else ["p", "q"]
    for n in stations:
        g.add_node(PlenumNode(n))
    chain = ["a", *stations, "out"]
    last = len(chain) - 2
    for i in range(last + 1):
        k, prev, nxt = _BLEED, f"s{i - 1}", f"s{i + 1}"
        ends = {"entry_K": 0.0} if i == 0 else {"from_kappa": k, "prev_seg": prev}
        ends |= {} if i == last else {"to_kappa": k, "next_seg": nxt}
        g.add_element(
            CrossflowSegmentElement(
                f"s{i}",
                chain[i],
                chain[i + 1],
                length=1e-6,
                area=_AREA,
                regime="incompressible",
                **ends,
            )
        )
    jet, bleed = {"one": ("st", "st"), "jet first": ("p", "q"), "bleed first": ("q", "p")}[order]
    # A boundary's flow counts along its element as declared.
    kw = {"diameter": 0.01, "Cd": 0.6, "correlation": "fixed"}
    for name, node, m in (("j", jet, m_in), ("b", bleed, -m_out)):
        sign, ends = (-1.0, (node, name)) if name in away else (1.0, (name, node))
        g.add_node(MassFlowBoundary(name, m_dot=sign * m, Tt=400.0, Y=_AIR))
        g.add_element(OrificeElement(f"h{name}", *ends, **kw))
    return g


def _solve(g: FlowNetwork) -> tuple[NetworkSolver, dict, np.ndarray]:
    s = NetworkSolver(g)
    r = s.solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    return s, r, np.array(r["__x_solution__"])


@pytest.mark.parametrize("away", ["", "b", "jb"])
@pytest.mark.parametrize(("m_in", "m_out"), [(0.006, 0.006), (0.01, 0.004), (0.004, 0.006)])
def test_one_station_is_the_bleed_first_of_two_a_micron_apart(
    m_in: float, m_out: float, away: str
) -> None:
    """The order of a jet and a bleed at one row is not known; the station
    takes the bleed from the arriving flow, and is that order: up to 0.45 of
    the gap off it while its ends' densities stood at the node's pressure
    (#1650), and 930 Pa below it at 0.006 kg/s by the net flow."""
    P = {
        k: _solve(_duct(k, m_in, m_out, away))[1]["a.P"]
        for k in ("one", "jet first", "bleed first")
    }
    lo, hi = sorted((P["jet first"], P["bleed first"]))
    assert hi - lo > 50.0
    assert abs(P["one"] - P["bleed first"]) < 1e-3 * (hi - lo)


def test_the_mixed_station_has_exact_slopes_in_every_side_flow() -> None:
    for m_in, m_out in ((0.01, 0.004), (0.004, 0.006), (0.006, 0.0061)):
        s, _, x = _solve(_duct("one", m_in, m_out))
        ix = s._name_to_index
        for f in (1.0, 0.7, 1.3):  # off the mass balance too
            y = x.copy()
            y[ix["hj.m_dot"]] *= f
            J = s._residuals_and_jacobian(y)[1].toarray()
            assert scaled_error(J, fd_jacobian(s, y), y).max() < 1e-6


def test_the_kernels_hidden_part() -> None:
    """m_leaving = max(m_a - m_b, 0) + min(m_in, m_out): m_out where the mass
    balance holds, and the channel's own difference with one kind of stream."""
    P, T, kappa = 1.1e5, 450.0, _BLEED
    rho = float(cb.density(T, P, _X))
    k = 0.5 / (rho * _AREA**2)
    for m_a, m_in, m_out in ((0.05, 0.01, 0.004), (0.05, 0.004, 0.01), (0.05, 0.0, 0.01)):
        m_b = m_a + m_in - m_out
        r = cb.station_half_drop(m_a, m_b, P, T, _X, _AREA, kappa, m_in, m_out)
        assert r.dP == pytest.approx((m_b**2 - m_a**2 + kappa * m_a * m_out) * k, rel=1e-12)
        # The mirrored station: the same drop the other way.
        q = cb.station_half_drop(-m_b, -m_a, P, T, _X, _AREA, kappa, m_in, m_out)
        assert q.dP == pytest.approx(-r.dP, rel=1e-12)
        for name, d in (("m_in", r.d_dm_in), ("m_out", r.d_dm_out)):
            v = {"m_in": m_in, "m_out": m_out}
            h = 1e-7
            up, dn = v | {name: v[name] + h}, v | {name: v[name] - h}
            if min(dn.values()) < 0.0:
                continue
            fd = (
                cb.station_half_drop(m_a, m_b, P, T, _X, _AREA, kappa, **up).dP
                - cb.station_half_drop(m_a, m_b, P, T, _X, _AREA, kappa, **dn).dP
            ) / (2.0 * h)
            assert d == pytest.approx(fd, rel=1e-6, abs=1e-6)
    one = cb.station_half_drop(0.05, 0.04, P, T, _X, _AREA, kappa)
    assert one.dP == cb.station_half_drop(0.05, 0.04, P, T, _X, _AREA, kappa, 0.0, 0.01).dP


def test_a_gap_fed_by_jets_and_drained_at_the_same_rows_has_exact_slopes() -> None:
    """Four rows of a hand-built gap, jets in from 1.06 bar and effusion panels
    out to 1 bar at each, the rest leaving at the end."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("sup", Pt=1.06e5, Tt=700.0, Y=_AIR))
    g.add_node(PressureBoundary("ex", Pt=1.02e5, Tt=700.0, Y=_AIR))
    g.add_node(PressureBoundary("gas", Pt=1.0e5, Tt=1800.0, Y=_AIR))
    n = 4
    for i in range(1, n + 1):
        g.add_node(PlenumNode(f"c{i}"))
    for i in range(1, n + 1):
        ends = {"from_kappa": _BLEED, "prev_seg": f"x{i - 1}" if i > 1 else None}
        ends |= {"to_kappa": _BLEED, "next_seg": f"x{i + 1}"} if i < n else {}
        to = f"c{i + 1}" if i < n else "ex"
        g.add_element(CrossflowSegmentElement(f"x{i}", f"c{i}", to, length=0.01, area=4e-4, **ends))
        g.add_element(
            OrificeElement(f"p{i}", "sup", f"c{i}", diameter=0.012, Cd=0.75, correlation="fixed")
        )
        g.add_element(
            EffusionPlateElement(
                f"e{i}",
                f"c{i}",
                "gas",
                hole_diameter=1.5e-3,
                wall_thickness=3e-3,
                pitch_x=0.01,
                pitch_y=0.008,
                panel_length=0.01,
                panel_width=0.096,
                hole_cd=HoleCd(correlation="fixed", Cd=0.7),
            )
        )
    s, r, x = _solve(g)
    assert all(r[f"p{i}.m_dot"] > 0.0 and r[f"e{i}.m_dot"] > 0.0 for i in range(1, n + 1))
    J = s._residuals_and_jacobian(x)[1].toarray()
    assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-6
    seg = s.network.elements["x2"]
    assert {e for e, _ in seg.network_flow_inputs()} == {"x1", "x3", "p2", "e2", "p3", "e3"}


@pytest.mark.parametrize(
    ("m_a", "m_b"),
    [(0.05, 0.044), (0.05, 0.056), (-0.044, -0.05), (-0.056, -0.05), (0.03, -0.02), (-0.02, 0.03)],
)
@pytest.mark.parametrize(("m_in", "m_out"), [(0.01, 0.004), (0.004, 0.01)])
def test_the_kernels_partials_hold_in_every_flow_case(
    m_a: float, m_b: float, m_in: float, m_out: float
) -> None:
    """Forward, reversed, meeting and leaving, on and off the mass balance."""
    v = {"m_a": m_a, "m_b": m_b, "m_in": m_in, "m_out": m_out}

    def drop(**kw: float) -> object:
        return cb.station_half_drop(P=1.1e5, T=450.0, X=_X, area=_AREA, kappa=_BLEED, **(v | kw))

    r = drop()
    for name in v:
        h = 1e-7
        fd = (drop(**{name: v[name] + h}).dP - drop(**{name: v[name] - h}).dP) / (2.0 * h)
        assert getattr(r, f"d_d{name}") == pytest.approx(fd, rel=1e-6, abs=1e-3), name


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
def test_a_tee_on_both_stations_of_a_segment_is_read_at_each(regime: str) -> None:
    """Its two ports carry different flows. Read by the element alone the
    second hid the first: 0.0002 kg/s for 0.006, 340 Pa on the station."""
    g = FlowNetwork()
    for n, P, T in (
        ("L", 1.04e5, 400.0),
        ("R", 1.0e5, 400.0),
        ("S", 1.1e5, 500.0),
        ("G0", 0.97e5, 500.0),
        ("G1", 0.97e5, 500.0),
    ):
        g.add_node(PressureBoundary(n, Pt=P, Tt=T, Y=_AIR))
    for n in ("c0", "c1", "tc"):
        g.add_node(PlenumNode(n))
    kw = {"length": 0.02, "area": _AREA, "regime": regime}
    k = _BLEED
    for eid, a, b, ends in (
        ("x0", "L", "c0", {"entry_K": 0.0, "to_kappa": k, "next_seg": "x1"}),
        ("x1", "c0", "c1", {"from_kappa": k, "prev_seg": "x0", "to_kappa": k, "next_seg": "x2"}),
        ("x2", "c1", "R", {"from_kappa": k, "prev_seg": "x1"}),
    ):
        g.add_element(CrossflowSegmentElement(eid, a, b, **kw, **ends))
    o = {"Cd": 0.65, "correlation": "fixed", "regime": regime}
    g.add_element(OrificeElement("fs", "S", "tc", diameter=0.01, **o))
    g.add_element(OrificeElement("h0", "c0", "G0", diameter=0.012, **o))
    g.add_element(OrificeElement("h1", "c1", "G1", diameter=0.005, **o))
    g.add_element(
        TeeJunctionElement(
            "T", "tc", "c0", "c1", theta=1.5, F_C=3e-4, F_branch=0.5e-4, tee_type="branching"
        )
    )
    s, _, x = _solve(g)
    J = s._residuals_and_jacobian(x)[1].toarray()
    assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-6
    flows = s._network_flows(g.elements["x1"], x)
    assert flows["T", "c0"] > 5.0 * flows["T", "c1"] > 0.0


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
def test_an_orifice_bypassed_by_a_tee_reads_it_at_its_own_side(regime: str) -> None:
    """The same reading, in an orifice's velocity of approach: the tee's far
    port stood for its near one, 2.4 to 2.9 % less flow."""
    g = FlowNetwork()
    for n, P, T in (("L", 1.03e5, 400.0), ("R", 1.0e5, 400.0), ("S", 1.1e5, 500.0)):
        g.add_node(PressureBoundary(n, Pt=P, Tt=T, Y=_AIR))
    for n in ("a", "b", "tc"):
        g.add_node(PlenumNode(n))
    pipe = {"length": 0.3, "diameter": 0.03, "regime": regime}
    g.add_element(ChannelElement("p1", "L", "a", **pipe))
    g.add_element(ChannelElement("p2", "b", "R", **pipe))
    o = {"Cd": 0.65, "correlation": "fixed", "regime": regime}
    g.add_element(OrificeElement("o", "a", "b", diameter=0.021, **o))
    g.add_element(OrificeElement("fs", "S", "tc", diameter=0.02, **o))
    g.add_element(TeeJunctionElement("T", "tc", "a", "b", theta=1.5, tee_type="branching"))
    s, r, x = _solve(g)
    J = s._residuals_and_jacobian(x)[1].toarray()
    assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-6
    assert r["o.m_dot"] == pytest.approx(
        {"compressible": 0.01576, "incompressible": 0.01578}[regime], rel=1e-3
    )
