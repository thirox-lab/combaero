"""A hole under a crossflow term reads the gas that enters it (#1535).

Every other hole's Cd follows the flow; one with U1/Vi, Rowbury's exit term
or an impingement jet law kept the declared inlet's gas when it ran in
reverse. The jet law also chose its branch by the supply's pressure against
the channel's static where the flow goes by the channel's total. One weight
(_HoleCdChain.entry_weight) now decides for all of them.
"""

from __future__ import annotations

import copy
import sys
from pathlib import Path

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    CrossflowSegmentElement,
    EffusionPlateElement,
    FilmCoolingElement,
    FlowNetwork,
    HoleCd,
    ImpingementArray,
    MomentumChamberNode,
    NetworkSolver,
    PlenumNode,
    PressureBoundary,
)

sys.path.insert(0, str(Path(__file__).parent))
import test_effusion_liner as liner  # noqa: E402
import test_hole_supply_drive as supply  # noqa: E402
import test_impingement_moving_supply as moving  # noqa: E402
from _fd_jacobian import fd_jacobian, scaled_error  # noqa: E402
from test_impingement_cap_band_1248 import _row_inputs  # noqa: E402

_AIR = cb.species.dry_air_mass()
_CO2 = cb.species.pure_species("CO2")
_LAWS = ("rogers_hersh_1976", "florschuetz_metzger_su_1982")


def _row(law: str, correlation: str = "IdelchikThick", Pt_supply: float = 1.0e5) -> FlowNetwork:
    """500 K air behind an impingement plate of 0.25 mm holes, 1700 K CO2 at
    1.02 bar in front of it."""
    d = 2.54e-4
    g = FlowNetwork()
    g.add_node(PressureBoundary("sup", Pt=Pt_supply, Tt=500.0, Y=_AIR))
    g.add_node(PressureBoundary("ex", Pt=1.02e5, Tt=1700.0, Y=_CO2))
    ImpingementArray(
        "ia",
        n_rows=3,
        d_jet=d,
        xn_d=5.0,
        yn_d=4.0,
        z_d=3.0,
        span=48 * d,
        plate_thickness=2 * d,
        hole_cd=HoleCd(correlation=correlation, exit_crossflow=law),
    ).add_to(g, "sup", "ex")
    return g


def _film(correlation: str = "IdelchikThick") -> FlowNetwork:
    """A film row from 1 bar, 500 K air into a 1.04 bar, 1700 K CO2 stream. Fed
    by the boundary: a plenum behind it would fill with the ingested gas."""
    d = 5e-4
    g = FlowNetwork()
    g.add_node(PressureBoundary("sup", Pt=1.0e5, Tt=500.0, Y=_AIR))
    g.add_node(PressureBoundary("gas", Pt=1.04e5, Tt=1700.0, Y=_CO2))
    g.add_node(PressureBoundary("out", Pt=1.0244e5, Tt=300.0, Y=_AIR))
    g.add_node(MomentumChamberNode("ch", main_inlet="m"))
    g.add_element(ChannelElement("m", "gas", "ch", length=0.05, diameter=0.03))
    g.add_element(ChannelElement("o", "ch", "out", length=0.05, diameter=0.03))
    g.add_element(
        FilmCoolingElement(
            "h",
            "sup",
            "ch",
            hole_diameter=d,
            holes_per_row=20,
            lateral_pitch=3 * d,
            wall_thickness=3 * d,
            angle_deg=30.0,
            hole_cd=HoleCd(
                correlation=correlation,
                Cd=0.7 if correlation == "fixed" else None,
                exit_crossflow="rowbury_2001",
            ),
        )
    )
    return g


def _solved(g: FlowNetwork) -> tuple[NetworkSolver, dict, np.ndarray]:
    s = NetworkSolver(g)
    r = s.solve(timeout=30.0)
    return s, r, np.array(r["__x_solution__"])


def _expected_base(s: NetworkSolver, x: np.ndarray, eid: str) -> float:
    """The Cd of the hole at the entering gas, straight from the kernel."""
    el = s.network.elements[eid]
    gas = copy.copy(s._get_node_state(s.network.nodes[el.to_node], x, s._last_solve_ctx))
    gas.m_dot = float(x[s._name_to_index[f"{eid}.m_dot"]])
    ch = el._hole_cd
    state = cb.DischargeHoleState(Re=el._hole_reynolds(gas), U1_over_Vi=0.0)
    return float(cb.discharge_cd(ch.discharge_selector(True), ch.discharge_hole(True), state))


@pytest.mark.parametrize("law", _LAWS)
def test_a_reversed_impingement_row_reads_the_entering_gas(law: str) -> None:
    s, r, x = _solved(_row(law))
    assert r["ia__p1.m_dot"] < 0.0
    assert r["ia__p1.Cd_entry_reversed"] == 1.0
    assert r["ia__p1.Cd_base"] == pytest.approx(_expected_base(s, x, "ia__p1"), rel=1e-12)
    J = s._residuals_and_jacobian(x)[1].toarray()
    assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-6


@pytest.mark.parametrize("correlation", ["fixed", "IdelchikThick"])
def test_a_reversed_film_row_reads_the_entering_gas_under_rowburys_term(correlation: str) -> None:
    s, r, x = _solved(_film(correlation))
    assert r["__success__"], r["__message__"]
    assert r["h.m_dot"] < 0.0
    assert r["h.Cd_exit_crossflow_applied"] == 1.0
    # In the solver's row too, whose supply is the boundary's own 500 K (the
    # results report a boundary that is flowed into at the arriving gas).
    el = s.network.elements["h"]
    si, so, flows = _row_inputs(s, el, x)
    assert si.Tt == 500.0
    row, ctx = el._hole_cd._evaluate(si, so, flows, jet=True, reverse=True)
    assert r["h.Cd"] == pytest.approx(float(row.Cd), rel=1e-9)  # was 0.527 for 0.605
    if correlation != "fixed":
        assert float(row.cd_base) == pytest.approx(_expected_base(s, x, "h"), rel=1e-12)
    # Rowbury's k reads the ingested gas's density, not the coolant's.
    rho = cb.rowbury_2001_exit_density(so.P, so.Tt, si.P, so.X).rho
    assert float(ctx.exit_density.rho) == pytest.approx(float(rho), rel=1e-12)
    J = s._residuals_and_jacobian(x)[1].toarray()
    assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-6


@pytest.mark.parametrize("P_gas", [1.2e5, 1.6e5])
def test_a_duct_fed_hole_ingests_gas_above_the_ducts_pressure(P_gas: float) -> None:
    """U1/Vi is the flow's that the duct feeds. Kept on the reversed one, its
    drive was none, U1/Vi without bound and Cd 0: no gas entered at any
    pressure above the duct's, and the solve reported no cooling path."""
    g = liner._net(liner._liner(4), p_in=1.5e5, p_out=1.1e5)
    g.nodes["gas"].Pt = P_gas
    s, r, x = _solved(g)
    assert r["__success__"], r["__message__"]
    for i in range(1, 5):
        assert r[f"ln__p{i}.m_dot"] < -1e-3
        assert r[f"ln__p{i}.Cd_inlet_crossflow_applied"] == 0.0
        assert r[f"ln__p{i}.Cd_inlet_crossflow_U1_over_Vi"] == 0.0
        assert r[f"ln__p{i}.Cd_base"] == pytest.approx(_expected_base(s, x, f"ln__p{i}"), rel=1e-12)
    J = s._residuals_and_jacobian(x)[1].toarray()
    assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-6


@pytest.mark.parametrize("drive", ["auto", "static"])
def test_a_duct_fed_holes_flow_falls_steadily_as_the_gas_pressure_rises(drive: str) -> None:
    """Cd is 0 forward at no drive and 0.8 reversed. Weighted over a band of
    pressures, the reversed flow leaked into the forward one: 20 times more
    at 0.05 Pa than at 5 Pa."""
    spec = HoleCd(correlation="McGreehanSchotsch", supply_drive=drive)
    s = NetworkSolver(supply._duct_net(spec))
    r = s.solve(timeout=30.0)
    x = np.array(r["__x_solution__"])
    i = s.unknown_names.index("h.m_dot")
    steps = np.logspace(-3, 3, 60)
    m = []
    for d in (*-steps[::-1], *steps):
        s.network.nodes["gas"].Pt = r["n1.P"] + d
        m.append(x[i] - s._residuals(x)[i])
    assert np.diff(m).max() <= 0.0
    assert m[0] > 1e-3 and m[-1] < -1e-3


@pytest.mark.parametrize("law", _LAWS)
@pytest.mark.parametrize("correlation", ["fixed", "McGreehanSchotsch", "IdelchikThick"])
def test_the_jet_law_takes_the_flows_direction_exactly(law: str, correlation: str) -> None:
    """The channel's dynamic head puts the supply between its static and its
    total: the flow is reversed there, and the jet law read an injecting jet.
    The composed Cd's partials hold on both sides and through the reversal
    (not at equal pressures exactly, where the flow kernel's reversed square
    root starts, with or without a law)."""
    s = NetworkSolver(_row(law, correlation, Pt_supply=1.05e5))
    x0 = np.array(s._build_x0())
    el = s.network.elements["ia__p3"]
    ix = s._name_to_index
    pt, p = ix[f"{el.to_node}.Pt"], ix[f"{el.to_node}.P"]
    seen = []
    for d_total in (-400.0, -4.0, -1.0, -0.1, 0.1, 1.0, 4.0, 400.0):
        x = x0.copy()
        for i, name in enumerate(s.unknown_names):
            if name.endswith(".m_dot"):
                x[i] = 2e-5 if name.startswith("ia__p") else 2e-3
        x[pt] = 1.05e5 + d_total  # the channel's total about the supply's
        x[p] = 1.05e5 - 900.0  # its static below
        J = s._residuals_and_jacobian(x)[1].toarray()
        row = next(i for i, (n, _) in enumerate(s._row_kinds(x)) if "'ia__p3'" in n)
        assert scaled_error(J, fd_jacobian(s, x), x)[row] < 1e-5, d_total
        si, so, flows = _row_inputs(s, el, x)
        w, _ = el._hole_cd.flow_weight(si, so, flows)
        seen.append(w)
        r, ctx = el._hole_cd._evaluate(si, so, flows, jet=True, reverse=d_total > 0.0)
        assert r.jet_acts
        assert ctx.jet.forward == (d_total <= 0.0)
        assert ctx.jet.dP > 0.0  # the drive the flow kernel runs on
        if law == "rogers_hersh_1976" and abs(d_total) == 400.0:
            # CR-2681's velocity-ratio band is the branch's own: the flags are
            # those of the law as evaluated, not of an injecting jet.
            env = cb.rogers_hersh_1976_envelope(
                float(r.Cd) * ctx.jet.G_i * el.channel_area / abs(ctx.jet.m_c),
                el.plate_thickness / el.d_jet,
                abs(ctx.jet.m_c)
                / el.channel_area
                / float(cb.density(float(so.T), float(so.P), list(so.X))),
                d_total > 0.0,
            )
            flags = el._hole_cd.diagnostics(si, so, flows)
            for key, attr in (("velocity_ratio", "velocity_ratio"), ("l_d", "l_over_d")):
                assert flags[f"Cd_exit_crossflow_extrapolated_{key}"] == getattr(env, attr)
    assert seen[0] == 1.0 and seen[-1] == 0.0 and 0.0 < seen[4] < seen[3] < 1.0


def _moving_point(offset: float, drive: float) -> tuple[NetworkSolver, np.ndarray, int]:
    """The duct-fed impingement rows of test_impingement_moving_supply under a
    strong bypass, row 2's channel at 1 bar with its total ``offset`` above
    its static, and row 2's supply ``drive`` above that total."""
    s = NetworkSolver(moving._channel_net(bypass_P=1.2e5))
    r = s.solve(timeout=30.0)
    x = np.array(r["__x_solution__"])
    ix = s._name_to_index
    x[ix["c2.P"]] = 1.0e5
    x[ix["c2.Pt"]] = 1.0e5 + offset
    x[ix["s2.P"]] = x[ix["s2.Pt"]] = 1.0e5 + offset + drive
    return s, x, ix["p2.m_dot"]


@pytest.mark.parametrize("offset", [0.0, 30.0, 300.0])
def test_a_duct_fed_row_does_not_jump_where_its_channels_total_is_met(offset: float) -> None:
    """A plenum's P and Pt are one at a root only. The direction switched at
    its Pt with the forward flow running to its P: a full jet, 1.3e-3 kg/s at
    300 Pa, appeared within 2e-3 Pa."""
    m = []
    for drive in (-1e-3, 1e-3):
        s, x, i = _moving_point(offset, drive)
        m.append(x[i] - s._residuals(x)[i])
    assert abs(m[1] - m[0]) < 1e-6


@pytest.mark.parametrize("law", ["rogers_hersh_1976", "florschuetz_metzger_su_1982"])
@pytest.mark.parametrize("drive", [-800.0, -50.0, 50.0])
def test_a_duct_fed_rows_jet_law_has_exact_slopes_both_ways(drive: float, law: str) -> None:
    s, x, i = _moving_point(0.0, drive)
    el = s.network.elements["p2"]
    el._hole_cd.jet_crossflow = law
    x[i] = 1e-4 if drive > 0.0 else -1e-4
    si, so, flows = _row_inputs(s, el, x)
    r, ctx = el._hole_cd._evaluate(si, so, flows, jet=True, reverse=drive < 0.0)
    assert r.jet_acts and ctx.jet.forward == (drive > 0.0)
    J = s._residuals_and_jacobian(x)[1].toarray()
    row = next(k for k, (n, _) in enumerate(s._row_kinds(x)) if "'p2'" in n)
    assert scaled_error(J, fd_jacobian(s, x), x)[row] < 1e-6


def _two_panels() -> FlowNetwork:
    """Station 1 of a duct takes 1700 K CO2 in, station 2 blows it out."""
    area, kappa = 3e-4, cb.STATION_KAPPA_BLEED_BASSETT
    g = FlowNetwork()
    g.add_node(PressureBoundary("in", Pt=1.3e5, Tt=500.0, Y=_AIR))
    g.add_node(PressureBoundary("out", Pt=1.2e5, Tt=500.0, Y=_AIR))
    g.add_node(PressureBoundary("g1", Pt=1.6e5, Tt=1700.0, Y=_CO2))
    g.add_node(PressureBoundary("g2", Pt=1.15e5, Tt=1700.0, Y=_CO2))
    g.add_node(PlenumNode("n1"))
    g.add_node(PlenumNode("n2"))
    kw = {"length": 0.03, "area": area}
    chain = (
        ("s0", "in", "n1", {"entry_K": 0.0, "to_kappa": kappa, "next_seg": "s1"}),
        (
            "s1",
            "n1",
            "n2",
            {"from_kappa": kappa, "prev_seg": "s0", "to_kappa": kappa, "next_seg": "s2"},
        ),
        ("s2", "n2", "out", {"from_kappa": kappa, "prev_seg": "s1"}),
    )
    for eid, a, b, ends in chain:
        g.add_element(CrossflowSegmentElement(eid, a, b, **kw, **ends))
    for i in (1, 2):
        g.add_element(
            EffusionPlateElement(
                f"h{i}",
                f"n{i}",
                f"g{i}",
                hole_diameter=2e-3,
                wall_thickness=6e-3,
                pitch_x=0.01,
                pitch_y=0.01,
                panel_length=0.06,
                panel_width=0.06,
                angle_deg=30.0,
                hole_cd=HoleCd(correlation="McGreehanSchotsch"),
                crossflow_segments=(f"s{i - 1}", f"s{i}"),
                crossflow_area=area,
            )
        )
    return g


def test_the_velocity_ratios_slopes_carry_the_ducts_composition() -> None:
    """Behind an ingesting panel the duct's gas moves with the flows. U1/Vi's
    own composition slopes were missing: h2's row was 6.3 % off in h1's flow."""
    s, r, x = _solved(_two_panels())
    assert r["__success__"], r["__message__"]
    assert r["h1.m_dot"] < 0.0 < r["h2.m_dot"]
    J = s._residuals_and_jacobian(x)[1].toarray()
    errors = [
        scaled_error(J, np.asarray(fd), x)
        for fd in (fd_jacobian(s, x), fd_jacobian(s, x, 1e-8, adaptive=False))
    ]
    kinds = [owner for owner, _ in s._row_kinds(x)]
    s1 = next(i for i, owner in enumerate(kinds) if "'s1'" in owner)
    assert max(e for i, e in enumerate(errors[0]) if i != s1) < 1e-6
    # s1 passes 0.5 g/s, next to its own reversal: its row bends within the
    # usual step (2.4e-5 off at 1e-6 of h1's flow, 1.3e-7 at 1e-8).
    assert errors[1][s1] < 3e-6


def test_the_velocity_ratios_composition_partials() -> None:
    Y = 0.7 * np.array(_AIR) + 0.3 * np.array(_CO2)

    def ratio(y: np.ndarray) -> object:
        X = cb.mass_to_mole(list(y))
        return cb.crossflow_velocity_ratio(0.05, 0.04, 1.2e5, 600.0, X, 1.1e5, 3e-4)

    d = ratio(Y).d_dY
    a, b = (next(k for k, v in enumerate(y) if v == max(y)) for y in (_AIR, _CO2))
    h = 1e-5
    step = np.zeros_like(Y)
    step[a], step[b] = h, -h  # along sum(Y) = 1
    fd = (ratio(Y + step).U1_over_Vi - ratio(Y - step).U1_over_Vi) / (2.0 * h)
    assert d[a] - d[b] == pytest.approx(fd, rel=1e-6)
    assert abs(fd) > 0.1


def test_an_ingesting_liners_wall_reads_the_gas_not_the_coolant() -> None:
    """1500 K gas drawn through the holes: the wall cannot be cooled by it.
    Read as coolant at the duct's temperature it stood at 661 K."""
    g = liner._net(liner._liner(4), p_in=1.5e5, p_out=1.1e5)
    g.nodes["gas"].Pt = 1.6e5
    _, r, _ = _solved(g)
    T_gas = g.nodes["gas"].Tt
    assert r["__success__"], r["__message__"]
    for i in range(1, 5):
        d = r["__element_diag__"][f"ln__p{i}"]
        assert d["is_ingesting"] == 1.0
        assert d["T_wall_hot"] == pytest.approx(T_gas, abs=1e-6)
        # The reported hole-side coefficients are the wall's own.
        assert d["h_plate_area"] == d["h_internal_plate_area"]


def test_an_ingesting_panel_into_a_chamber_claims_no_cooling() -> None:
    d = 1.5e-3
    plate = EffusionPlateElement(
        "h",
        "sup",
        "ch",
        hole_diameter=d,
        wall_thickness=3 * d,
        pitch_x=6 * d,
        pitch_y=6 * d,
        panel_length=0.05,
        panel_width=0.05,
        gas_film="baldauf_sellers",
        hole_cd=HoleCd(correlation="IdelchikThick"),
    )
    for Pt_supply, cools in ((1.06e5, True), (0.98e5, False)):
        g = FlowNetwork()
        g.add_node(PressureBoundary("sup", Pt=Pt_supply, Tt=500.0, Y=_AIR))
        g.add_node(PressureBoundary("gas", Pt=1.04e5, Tt=1700.0, Y=_CO2))
        g.add_node(PressureBoundary("out", Pt=1.0244e5, Tt=300.0, Y=_AIR))
        g.add_node(MomentumChamberNode("ch", main_inlet="m"))
        g.add_element(ChannelElement("m", "gas", "ch", length=0.05, diameter=0.03))
        g.add_element(ChannelElement("o", "ch", "out", length=0.05, diameter=0.03))
        g.add_element(copy.deepcopy(plate))
        _, r, _ = _solved(g)
        q = r["__element_diag__"]["h"]
        assert (r["h.m_dot"] > 0.0) == cools
        if cools:
            assert q["eta_overall"] > 0.1 and q["eta_film"] > 0.0 and q["blowing_ratio"] > 0.0
        else:
            assert q["eta_overall"] == q["eta_film"] == q["blowing_ratio"] == 0.0
            assert q["T_wall_hot"] == pytest.approx(q["T_gas"], abs=30.0)


def test_a_reversed_fixed_hole_reports_no_velocity_ratio() -> None:
    """U1/Vi is reported with the term off too; reversed it read 1093."""
    g = liner._net(
        liner._liner(2, hole_cd=HoleCd(correlation="fixed", Cd=0.7, inlet_crossflow="none")),
        p_in=1.5e5,
        p_out=1.1e5,
    )
    g.nodes["gas"].Pt = 1.6e5
    _, r, _ = _solved(g)
    assert r["ln__p1.m_dot"] < 0.0
    assert r["ln__p1.Cd_inlet_crossflow_U1_over_Vi"] == 0.0
