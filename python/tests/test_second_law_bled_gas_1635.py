"""The second-law check credits bled gas with what its station gives the rest (#1635).

A duct that bleeds through its wall gives up its slow gas, and what stays has
a higher mean total pressure: Bassett's straight run gains half a velocity
head per unit of flow bled, for small bleeds. The check booked the bled gas at
the duct's mean total, so a duct whose bleeds gave more than friction took was
refused, from about half its flow bled, though the solve had converged.
"""

from __future__ import annotations

import math
from types import SimpleNamespace

import pytest
from _station_balance import end_static, moving_density
from test_hole_supply_drive import _reversing_liner_net

import combaero as cb
from combaero.network import (
    ChannelElement,
    CrossflowSegmentElement,
    EffusionLiner,
    EffusionPlateElement,
    FlowNetwork,
    HoleCd,
    ImpingementArray,
    LosslessConnectionElement,
    MassFlowBoundary,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)
from combaero.network.components import _moving_total_P
from combaero.network.second_law import SecondLawReport

_AIR = list(cb.species.dry_air_mass())
_P = 101325.0
_W, _H, _D = 0.05, 7e-3, 7e-4
_N = 14


def _liner(P_out: float) -> FlowNetwork:
    """The issue's: 14 hole rows of 0.7 mm at 4.2 % porosity on a 7 mm duct,
    333 K coolant at 8.1 kPa over 1133 K gas, the duct's outlet at ``P_out``."""
    pitch = math.sqrt(math.pi / 4.0 * _D**2 / 0.042)
    A_hot = 0.02 * _W
    g = FlowNetwork()
    g.add_node(PressureBoundary("cold", Pt=_P + 8100.0, Tt=333.0, Y=_AIR))
    g.add_node(PressureBoundary("cold_out", Pt=_P + P_out, Tt=333.0, Y=_AIR))
    for i in range(_N):
        g.add_node(MomentumChamberNode(f"ch{i}", area=A_hot, Dh=0.02, main_inlet=f"feed{i}"))
        g.add_node(MassFlowBoundary(f"hot{i}", m_dot=17.0 * A_hot, Tt=1133.0, Y=_AIR))
        g.add_node(PressureBoundary(f"out{i}", Pt=_P, Tt=1133.0, Y=_AIR))
        g.add_element(LosslessConnectionElement(f"feed{i}", f"hot{i}", f"ch{i}"))
        g.add_element(LosslessConnectionElement(f"tail{i}", f"ch{i}", f"out{i}"))
    EffusionLiner(
        "ln",
        n_segments=_N,
        length=_N * pitch,
        width=_W,
        duct_height=_H,
        hole_diameter=_D,
        wall_thickness=8e-4,
        pitch_x=pitch,
        pitch_y=pitch,
        angle_deg=30.0,
        entry_K=0.0,
    ).add_to(g, "cold", "cold_out", [f"ch{i}" for i in range(_N)])
    return g


def _segments(g: FlowNetwork) -> list[CrossflowSegmentElement]:
    return [e for e in g.elements.values() if isinstance(e, CrossflowSegmentElement)]


@pytest.mark.parametrize(
    ("P_out", "bled_min"), [(7900.0, 0.45), (8000.0, 0.5), (8050.0, 0.54), (8090.0, 0.6)]
)
def test_a_duct_that_bleeds_most_of_its_flow_is_accepted(P_out: float, bled_min: float) -> None:
    """Refused at 8000 and 8090 Pa, and at 8050 Pa no attempt was accepted."""
    g = _liner(P_out)
    r = NetworkSolver(g).solve(timeout=60)
    assert r["__success__"], r["__message__"]
    flows = [r[f"{e.id}.m_dot"] for e in _segments(g)]
    assert 1.0 - flows[-1] / flows[0] > bled_min
    v = r["__second_law__"][_segments(g)[0].id]
    assert v["verdict"] == "pass"
    if P_out >= 8000.0:
        # The duct's own total pressure does rise: only the bled gas's loss
        # pays for it.
        assert v["sigma_norm"] < 0.0 < v["sigma_norm_high"]


def test_the_credit_is_what_the_station_gives_the_rest() -> None:
    """The band's upper end takes each bled stream at the total pressure that
    keeps its station's flow work: rebuilt here from the station's
    momentum, sum m_i ln(Pt_duct / Pt_neutral) / m_in."""
    g = _liner(7500.0)
    r = NetworkSolver(g).solve(timeout=60)
    segs = _segments(g)
    X = list(cb.mass_to_mole(_AIR))
    area = _W * _H
    credit = 0.0
    for a, b in zip(segs[:-1], segs[1:], strict=True):
        m_a, m_b = r[f"{a.id}.m_dot"], r[f"{b.id}.m_dot"]
        P = r[f"{a.to_node}.P"]
        rho = moving_density(P, 333.0, 0.5 * (m_a + m_b) / area, X)
        taken = cb.STATION_KAPPA_BLEED_BASSETT * (m_a - m_b) * m_a / (rho * area)
        before, after, drive = (
            _moving_total_P(static, 333.0, _AIR, m, area).Pt
            for static, m in (
                (end_static(m_a, m_b, P, 333.0, X, area, -0.5 * taken), m_a),
                (end_static(m_b, m_a, P, 333.0, X, area, 0.5 * taken), m_b),
                (P, 0.5 * (m_a + m_b)),
            )
        )
        # sum m ln Pt over the station's three streams closes.
        neutral = math.exp((m_a * math.log(before) - m_b * math.log(after)) / (m_a - m_b))
        credit += (m_a - m_b) * math.log(drive / neutral)
    v = r["__second_law__"][segs[0].id]
    band = v["sigma_norm_high"] - v["sigma_norm"]
    assert credit > 0.0
    assert band == pytest.approx(credit / r[f"{segs[0].id}.m_dot"], rel=0.02)
    assert v["sigma_norm_low"] == v["sigma_norm"]


def test_a_recovery_beyond_bassetts_is_refused(monkeypatch: pytest.MonkeyPatch) -> None:
    """The station term of before #1178 (kappa following the LEAVING stream in
    reversed flow) manufactured total pressure, and this check caught it: the
    credit for bled gas must not hide it."""
    kernel = cb.station_half_drop

    def before_1178(m_a, m_b, P, T, X, area, kappa, m_in=0.0, m_out=0.0):  # noqa: ANN001, ANN202
        r = kernel(m_a, m_b, P, T, X, area, kappa, m_in, m_out)
        if kappa == 0.0 or m_a <= m_b or (m_a >= 0.0 and m_b >= 0.0):
            return r
        none = kernel(m_a, m_b, P, T, X, area, 0.0)
        c = 0.5 * kappa / (cb.density(T, P, list(X)) * area * area)
        t = c * m_a * (m_a - m_b)
        return SimpleNamespace(
            dP=none.dP + t,
            d_dm_a=none.d_dm_a + c * (2.0 * m_a - m_b),
            d_dm_b=none.d_dm_b - c * m_a,
            d_dP=none.d_dP - t / P,
            d_dT=none.d_dT + t / T,
            d_dm_in=0.0,
            d_dm_out=0.0,
            d_dY=none.d_dY,
        )

    assert NetworkSolver(_reversing_liner_net()).solve(timeout=60)["__success__"]
    monkeypatch.setattr(cb, "station_half_drop", before_1178)
    r = NetworkSolver(_reversing_liner_net()).solve(timeout=60)
    assert not r["__success__"]
    assert "second law" in r["__message__"]


def test_a_chain_that_bleeds_nothing_has_no_band() -> None:
    """An impingement array into a flowing chamber: the pipe that carries the
    whole flow on is no bleed (the review of #1639 found it credited with the
    chamber's head)."""
    D = 0.00254
    span = 48.0 * D
    area = 2.0 * D * span
    g = FlowNetwork()
    g.add_node(PressureBoundary("supply", Pt=1.15e5, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("exit", Pt=1e5, Tt=300.0, Y=_AIR))
    g.add_node(MomentumChamberNode("mc", area=area))
    ImpingementArray(
        "ia", n_rows=6, d_jet=D, xn_d=5.0, yn_d=4.0, z_d=2.0, span=span,
        plate_thickness=D, pattern="inline",
    ).add_to(g, "supply", "mc")  # fmt: skip
    g.add_element(
        ChannelElement("pipe", "mc", "exit", length=0.1, diameter=math.sqrt(4.0 * area / math.pi))
    )
    r = NetworkSolver(g).solve(timeout=60)
    assert r["__success__"], r["__message__"]
    v = r["__second_law__"]["ia__x1"]
    assert v["group"].count("+") == 5
    assert v["sigma_norm_low"] == v["sigma_norm"] == v["sigma_norm_high"]


def test_a_station_the_flow_meets_at_gets_no_credit() -> None:
    """Where the duct's two flows meet, all of both leaves through the holes:
    nothing stays in the duct to have gained."""
    s = NetworkSolver(_reversing_liner_net())
    r = s.solve(timeout=60)
    report = SecondLawReport(s, r["__x_solution__"], r)
    segs = _segments(s.network)
    ids = [e.id for e in segs]
    given = {}
    for a, b in zip(segs[:-1], segs[1:], strict=True):
        meeting = r[f"{a.id}.m_dot"] > 0.0 > r[f"{b.id}.m_dot"]
        given[meeting] = report._bled_Pt(a.to_node, ids, 1e6)  # noqa: SLF001
    assert given[True] is None
    assert given[False] is not None


def _station(kappa: float, jet_area: float) -> FlowNetwork:
    """One bleed station between two segments of 1 um (no friction) into a
    flowing chamber, which keeps the duct's head; ``jet_area`` [m^2] of a
    normal jet joins at the same station."""
    A = 1e-3
    g = FlowNetwork()
    for nid, Pt in (("in", 1.3e5), ("ex", 1.3e5 - 600.0), ("gas", 1.1e5)):
        g.add_node(PressureBoundary(nid, Pt=Pt, Tt=333.0, Y=_AIR))
    g.add_node(PlenumNode("b"))
    g.add_node(MomentumChamberNode("mc", area=A))
    g.add_element(
        ChannelElement("tail", "mc", "ex", length=0.01, diameter=math.sqrt(4.0 * A / math.pi))
    )
    seg = {"length": 1e-6, "area": A, "regime": "incompressible"}
    g.add_element(
        CrossflowSegmentElement("s0", "in", "b", entry_K=0.0, to_kappa=kappa, next_seg="s1", **seg)
    )
    g.add_element(CrossflowSegmentElement("s1", "b", "mc", from_kappa=kappa, prev_seg="s0", **seg))
    d, pitch = 1e-3, 4e-3
    g.add_element(
        EffusionPlateElement(
            "holes", "b", "gas", hole_diameter=d, wall_thickness=1e-3, pitch=pitch,
            panel_area=0.1 * A / (math.pi / 4.0 * d**2 / pitch**2), angle_deg=30.0,
            hole_cd=HoleCd(correlation="McGreehanSchotsch"), crossflow_segments=("s0", "s1"),
        )
    )  # fmt: skip
    if jet_area:
        g.add_node(PressureBoundary("sup", Pt=1.31e5, Tt=333.0, Y=_AIR))
        g.add_element(
            OrificeElement(
                "jet", "sup", "b", Cd=0.7, correlation="fixed",
                diameter=math.sqrt(4.0 / math.pi * jet_area),
            )
        )  # fmt: skip
    return g


@pytest.mark.parametrize("jet_area", [0.0, 5e-5, 1e-4, 2e-4])
def test_a_frictionless_station_passes_with_bassetts_recovery_only(jet_area: float) -> None:
    """Nothing but the station's own balance here: 0.75 sits at zero, 0.5
    recovers too much. A jet that joins at the same station pays for a part,
    or all, of the regain (the review of #1639: credited in full, 0.5 passed
    with 22 % jets)."""
    r = NetworkSolver(_station(cb.STATION_KAPPA_BLEED_BASSETT, jet_area)).solve(timeout=60)
    assert r["__success__"], r["__message__"]
    v = r["__second_law__"]["s0"]
    assert 0.0 <= v["sigma_norm_high"] < 4e-4
    if v["sigma_norm"] > 0.0:
        assert v["sigma_norm_high"] == v["sigma_norm"]
    r = NetworkSolver(_station(0.5, jet_area)).solve(timeout=60)
    assert not r["__success__"]
    assert "second law" in r["__message__"]
