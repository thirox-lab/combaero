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
    FilmCoolingElement,
    FlowNetwork,
    HoleCd,
    ImpingementArray,
    MomentumChamberNode,
    NetworkSolver,
    PressureBoundary,
)

sys.path.insert(0, str(Path(__file__).parent))
import test_effusion_liner as liner  # noqa: E402
import test_hole_supply_drive as supply  # noqa: E402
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
