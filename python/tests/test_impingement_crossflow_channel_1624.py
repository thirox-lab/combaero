"""An impingement row whose crossflow outweighs its jets, against the rows of
NASA CR-3936 Appendix A and CR-3630 Table D.2 (#1624).

CROSS-SOURCE: accuracy, not fidelity (docs/VALIDATION_POLICY.md). The jets are
Florschuetz et al. (1981), measured to Gc/Gj 0.8, the channel Gnielinski's
smooth duct; neither saw these rows. The blend's one exponent was chosen on
them (JET_ROW_BLEND_EXPONENT). Each row is evaluated at its own printed Re_j and Gc/Gj, D.2's taken from the D.1 test
of the same geometry and nearest mc/mj (that report's extraction record). The
rig solved as a network is test_impingement_d2_validation.py.
"""

from __future__ import annotations

import copy
import csv
import itertools
from collections import defaultdict
from functools import cache
from typing import Any

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian, scaled_error

import combaero as cb
from combaero.network import (
    ChannelElement,
    ConvectiveSurface,
    FlowNetwork,
    HeatLoss,
    ImpingementArray,
    ImpingementCrossflowElement,
    MassFlowBoundary,
    NetworkSolver,
    PlenumNode,
    PressureBoundary,
    ThermalWall,
    WallLayer,
)
from combaero.network._eval_context import EvalContext
from combaero.network.components import NetworkMixtureState
from combaero.network.second_law import SecondLawReport
from validation.cooling import jet_array_runner
from validation.cooling.schema import DATA_ROOT, load_dataset

_SETS = {"I": cb.florschuetz_1981_inline(), "S": cb.florschuetz_1981_staggered()}
_D, _N, _MU, _K, _PR = 0.00254, 18.0, 1.85e-5, 0.026, 0.71

Row = tuple[
    tuple[float, float, float], str, float, float, float
]  # geometry, pattern, Re_j, Gc/Gj, Nu


def _table(name: str) -> list[dict[str, str]]:
    with open(DATA_ROOT / name, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def _geom(r: dict[str, str]) -> tuple[int, int, int]:
    return int(r["xn_d"]), int(r["yn_d"]), int(r["z_d"])


@cache
def _cr3936() -> tuple[Row, ...]:
    return tuple(
        (_geom(r), r["pattern"], 1e3 * float(r["Re_j_k"]), float(r["Gc_Gj"]), float(r["Nu_r"]))
        for r in _table("florschuetz_su1985/appendix_a_row.csv")
        if r["Nu_r"] and r["Re_j_k"] and r["Gc_Gj"]
    )


@cache
def _cr3630() -> tuple[Row, ...]:
    flows: dict[tuple, dict[float, tuple[float, float]]] = defaultdict(dict)
    for r in _table("florschuetz_metzger_su1982/table_d1_flow.csv"):
        if r["Gj_Gjbar"] and r["Gc_Gj"]:
            flows[(*_geom(r), float(r["mc_mj"]))][round(float(r["x_L"]), 2)] = (
                float(r["Gj_Gjbar"]),
                float(r["Gc_Gj"]),
            )
    out: list[Row] = []
    for r in _table("florschuetz_metzger_su1982/table_d2_heat_transfer.csv"):
        g, mc_mj, x = _geom(r), float(r["mc_mj"]), round(float(r["x_L"]), 2)
        near = [k for k in flows if k[:3] == g and abs(k[3] - mc_mj) <= 0.05]
        if r["pattern"] != "I" or not r["Nu"] or not 0.0 < x < 1.0 or not near:
            continue
        flow = flows[min(near, key=lambda k: abs(k[3] - mc_mj))].get(x)
        if flow is not None and flow[0] > 0.0:
            Re_j = 1e3 * float(r["Re_mean_k"]) * flow[0]
            out.append((g, "I", Re_j, flow[1], float(r["Nu"])))
    return tuple(out)


def _row(q: Row, m_jet: float | None = None) -> object:
    (xn, yn, z), pattern, Re_j, G, _ = q
    m_j = Re_j * np.pi * _D * _MU * _N / 4.0
    m_c = G * m_j / cb.jet_row_gc_gj_per_flow_ratio(yn, z)
    g = cb.JetRowGeometry(_D, xn, yn, z, _N)
    return cb.jet_row_heat_transfer(
        _SETS[pattern], g, m_j if m_jet is None else m_jet, m_c, _MU, _K, _PR
    )


def _rms(e: list[float]) -> float:
    return float(np.sqrt(np.mean(np.square(e))))


@pytest.mark.parametrize(
    ("rows", "lo", "hi", "n", "bias", "rms"),
    [
        # Measured 2026-12-27: median ratio and RMS error; the jets alone gave
        # 0.70, 32 % / 0.43, 60 % and 0.87, 20 % / 0.54, 50 %, then below zero.
        (_cr3936, 1.2, 2.0, 12, 0.08, 0.08),
        (_cr3936, 2.0, 6.0, 10, 0.05, 0.12),
        (_cr3630, 1.2, 2.0, 15, 0.12, 0.16),
        (_cr3630, 2.0, 6.0, 12, 0.18, 0.17),
        (_cr3630, 6.0, 200.0, 6, 0.20, 0.22),
        # Where the correlation was measured the jets decide, as before.
        (_cr3936, 0.0, 0.5, 212, 0.17, 0.25),
        (_cr3630, 0.0, 0.5, 192, 0.05, 0.20),
    ],
)
def test_nu_per_row(rows: object, lo: float, hi: float, n: int, bias: float, rms: float) -> None:
    q = [r for r in rows() if lo <= r[3] < hi]
    ratio = [_row(r).Nu / r[4] for r in q]
    assert len(q) == n
    assert abs(np.median(ratio) - 1.0) < bias
    assert _rms([v - 1.0 for v in ratio]) < rms


def test_the_authors_own_figure_through_the_row_kernel() -> None:
    """FIDELITY of the jets with the channel added: Nu / Nu_1 of Florschuetz et
    al. (1981) Fig. 6, 242 points. The correlation alone: RMS 9.6 %, bias
    +3.7 %; with the channel 10.2 % and +5.0 %."""
    e = []
    for s in load_dataset():
        if not jet_array_runner.owns(s) or s.figure != "6":
            continue
        geom = tuple(float(s.geometry[k]) for k in ("xn_d", "yn_d", "z_d"))
        for r in jet_array_runner.run_series(s):
            row, first = (_row((geom, "I", 1e4, G, 0.0)).Nu for G in (r.x, 0.0))
            e.append(row / first / r.measured - 1.0)
    assert len(e) == 242
    assert _rms(e) < 0.105
    assert abs(np.mean(e)) < 0.055


def test_the_blend_exponent_sits_on_its_plateau() -> None:
    """RMS at Gc/Gj >= 0.5 over the exponent, the shipped one against a scan
    done here from the two parts."""

    def score(p: float | None) -> tuple[float, float]:
        out = []
        for rows in (_cr3936(), _cr3630()):
            e = []
            for q in rows:
                if q[3] < 0.5:
                    continue
                if p is None:
                    nu = _row(q).Nu
                else:
                    (xn, yn, z), pattern, Re_j, G, _ = q
                    jet = cb.jet_array_impingement_nu(_SETS[pattern], Re_j, G, _PR, xn, yn, z)
                    channel = _row(q, m_jet=0.0).Nu
                    nu = (max(jet.Nu, 0.0) ** p + channel**p) ** (1.0 / p)
                e.append(nu / q[4] - 1.0)
            out.append(_rms(e))
        return out[0], out[1]

    shipped = score(None)
    best = [min(score(p)[i] for p in (3.0, 4.0, 5.0, 6.0)) for i in (0, 1)]
    assert all(s < b + 0.02 for s, b in zip(shipped, best, strict=True)), (shipped, best)
    # Off it: 2 adds the channel to jets that do not need it.
    assert score(2.0)[1] > shipped[1] + 0.05
    assert score(1.5)[0] > shipped[0] + 0.04


_ROWS = 10


def _starved_array(bypass: float | None) -> FlowNetwork:
    """CR-3630's B(5,4,1) with a wall to 1200 K gas, its plenum fed through a
    duct, and a bypass strong enough to starve and reverse the first rows. With
    None the bypass end is an outlet below the exit: the gap runs backwards."""
    air = cb.species.dry_air_mass()
    span, pitch = 48 * _D, 5.0 * _D
    g = FlowNetwork()
    for n, P, T in (
        ("feed", 1.032e5, 300.0),
        ("exit", 1.0e5 if bypass is not None else 1.02e5, 300.0),
        ("hot_in", 1.02e5, 1200.0),
        ("hot_out", 1.0e5, 1200.0),
    ):
        g.add_node(PressureBoundary(n, Pt=P, Tt=T, Y=air))
    if bypass is None:
        g.add_node(PressureBoundary("bypass_in", Pt=1.0e5, Tt=300.0, Y=air))
    else:
        g.add_node(MassFlowBoundary("bypass_in", m_dot=bypass, Tt=300.0, Y=air))
    g.add_node(PlenumNode("supply"))
    g.add_node(PlenumNode("bypass"))
    g.add_element(ChannelElement("sf", "feed", "supply", length=0.2, diameter=0.03))
    g.add_element(ChannelElement("bf", "bypass_in", "bypass", length=0.2, diameter=0.05))
    hot = ConvectiveSurface(area=_ROWS * pitch * span)
    g.add_element(
        ChannelElement("hot", "hot_in", "hot_out", length=_ROWS * pitch, diameter=0.05, surface=hot)
    )
    a = ImpingementArray(
        "ia", n_rows=_ROWS, d_jet=_D, xn_d=5.0, yn_d=4.0, z_d=1.0, span=span, plate_thickness=_D
    )
    a.add_to(g, "supply", "exit", bypass="bypass")
    a.add_wall(g, "w", "hot", [WallLayer(thickness=0.001, conductivity=20.0)])
    return g


@pytest.mark.parametrize("bypass", [0.01, 0.02])
def test_a_starved_rows_wall_gives_its_heat_to_the_gap(bypass: float) -> None:
    """Capped by its own jets, a row at 2e-8 kg/s with h 326 passed 0.3 W of
    the 125 W its wall temperature stands for; and the reversed rows heated the
    supply plenum, 300 K to 339 K at the stronger bypass."""
    g = _starved_array(bypass)
    solver = NetworkSolver(g)
    r = solver.solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    jets = [r[f"ia__p{i}.m_dot"] for i in range(1, _ROWS + 1)]
    assert min(jets) < 0.0 < max(jets)
    for i in range(1, _ROWS + 1):
        w, plate = f"w__r{i}", g.elements[f"ia__p{i}"]
        face = r[f"{w}.T_interface"][-1]
        assert face < 0.7 * 1200.0
        film = r[f"{w}.h_b"] * plate.surface.area * (face - r[f"{w}.T_aw_b"])
        # 1.2 % under the inlets' difference: the hot duct cools along the
        # wall, by the heat of all the rows' walls (#1627).
        assert r[f"{w}.Q"] == pytest.approx(film, rel=0.02), i
        assert r[f"{w}.h_b"] == pytest.approx(r[f"{plate.id}.htc"], rel=0.02), i
    # What comes back through the reversed holes is gap gas, no wall heat.
    back = [(-m, r[f"ia__c{i}.Tt"]) for i, m in enumerate(jets, 1) if m < 0.0]
    fresh = r["sf.m_dot"]
    mix = (300.0 * fresh + sum(m * T for m, T in back)) / (fresh + sum(m for m, _ in back))
    assert r["supply.Tt"] == pytest.approx(mix, abs=0.05)
    # The gap carries it all.
    Q = sum(r[f"w__r{i}.Q"] for i in range(1, _ROWS + 1))
    m = r[f"ia__x{_ROWS}.m_dot"]
    X = cb.species.dry_air()
    rise = m * (cb.h_mass(r[f"ia__c{_ROWS}.Tt"], X) - cb.h_mass(300.0, X))
    assert rise == pytest.approx(Q, rel=5e-3)
    # The report books the heat on the gap's gas, not on a row's trickle.
    assert {v["verdict"] for v in r["__second_law__"].values()} == {"pass"}
    report = SecondLawReport(solver, solver._last_x, r)
    for i in range(1, _ROWS + 1):
        Q = r[f"w__r{i}.Q"]
        lin, low, high = report._wall_side_entropy(f"ia__p{i}", Q)
        assert low <= lin <= high
        own = report._two_port(f"ia__p{i}", g.elements[f"ia__p{i}"])
        assert own.heat == [] and own.inflows[0].Tt == own.outflows[0].Tt
        # At the gap gas's temperature, warmed by a few kelvin on the way.
        assert lin == pytest.approx(Q / r[f"ia__c{i}.Tt"], rel=0.08), i
    assert r["__second_law__"]["ia__p1"]["sigma_norm"] < 1e-2


@pytest.mark.parametrize(
    ("bypass", "dead_row"), [(0.02, None), (0.02, 1e-5), (0.02, -1e-5), (None, None)]
)
def test_the_wall_heat_of_starved_rows_has_exact_slopes(
    bypass: float | None, dead_row: float | None
) -> None:
    solver = NetworkSolver(_starved_array(bypass))
    r = solver.solve(timeout=60.0)
    assert r["__converged__"], r["__message__"]
    assert (r["ia__x3.m_dot"] < 0.0) == (bypass is None)
    x = np.array(r["__x_solution__"])
    if dead_row is not None:
        x[solver.unknown_names.index("ia__p4.m_dot")] = dead_row
    J = solver._residuals_and_jacobian(x)[1].toarray()
    assert scaled_error(J, fd_jacobian(solver, x), x).max() < 1e-5


def _creeping_array() -> FlowNetwork:
    """Ten rows of 0.8 mm holes at Re_j 70 to 470 under 1500 K gas: far more
    wall than the gas in the gap can take heat from."""
    air = cb.species.dry_air_mass()
    d, n = 8e-4, 10
    span, pitch = 48 * d, 15.0 * d
    g = FlowNetwork()
    for name, P, T in (
        ("supply", 1.001e5, 300.0),
        ("exit", 1.0e5, 300.0),
        ("hot_in", 1.05e5, 1500.0),
        ("hot_out", 1.0e5, 1500.0),
    ):
        g.add_node(PressureBoundary(name, Pt=P, Tt=T, Y=air))
    hot = ConvectiveSurface(area=n * pitch * span)
    g.add_element(
        ChannelElement("hot", "hot_in", "hot_out", length=n * pitch, diameter=0.1, surface=hot)
    )
    a = ImpingementArray(
        "ia", n_rows=n, d_jet=d, xn_d=15.0, yn_d=8.0, z_d=1.0, span=span, plate_thickness=d
    )
    a.add_to(g, "supply", "exit")
    a.add_wall(g, "w", "hot", [WallLayer(thickness=0.001, conductivity=20.0)])
    for i in range(1, n + 1):  # with the gap's own the first rows stand still
        g.elements[f"ia__x{i}"].surface.f_multiplier = 0.1
    return g


@pytest.mark.parametrize("drive", [100.0, 1000.0])
def test_a_narrow_heated_array_solves_with_the_gaps_own_friction(drive: float) -> None:
    """The array below with all of its friction: its first rows stand nearly
    still, below MIXER_HEAT_MDOT_FLOOR, and it was refused for that (#1675). They
    take up all of their wall's heat and come to the hot gas's temperature."""
    g = _creeping_array()
    g.nodes["supply"].Pt = 1.0e5 + drive
    for i in range(1, 11):
        g.elements[f"ia__x{i}"].surface.f_multiplier = 1.0
    r = NetworkSolver(g).solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    creeping = [i for i in range(1, 11) if 1e-11 < r[f"ia__x{i}.m_dot"] < 1e-6]
    assert creeping
    for i in creeping:
        assert r[f"ia__c{i}.Tt"] == pytest.approx(r["w__r1.T_aw_a"], abs=0.5)
    assert sum(r[f"ia__c{i}.Q_withheld"] for i in range(1, 11)) == pytest.approx(0.0, abs=1e-5)


def test_two_walls_on_each_row_of_a_creeping_array_are_the_one() -> None:
    """A gap's gas does not carry heat from wall to wall through a conductance
    that fades: with several walls too it takes up all of theirs (#1675)."""

    def gas(halves: bool) -> dict[int, float]:
        g = _creeping_array()
        g.nodes["supply"].Pt = 1.0e5 + 200.0
        for i in range(1, 11):
            g.elements[f"ia__x{i}"].surface.f_multiplier = 1.0
        for wid, wall in list(g.walls.items()) if halves else ():
            del g.walls[wid]
            area = min(g.elements[e].surface.area for e in wall.endpoints)
            for part in "ab":
                half = copy.copy(wall)
                half.id, half.contact_area = wid + part, area / 2.0
                g.add_wall(half)
        r = NetworkSolver(g).solve(timeout=60.0)
        assert r["__success__"], r["__message__"]
        # Not the rows next to no flow at all (1e-12 kg/s): rounding sets how much
        # of its heat such a one has.
        return {i: r[f"ia__c{i}.Tt"] for i in range(1, 11) if abs(r[f"ia__x{i}.m_dot"]) > 1e-10}

    whole, halves = gas(False), gas(True)
    assert len(whole) >= 7 and min(whole) < 5  # some that hardly flow among them
    assert halves == pytest.approx(whole, abs=0.5)


def test_the_gap_gas_never_passes_the_hot_gas() -> None:
    """Each row takes heat with all the gas in the gap. With the supply's
    temperature as that gas's inlet, every row heated it again from 300 K, to
    2243 K under 1500 K gas."""
    r = NetworkSolver(_creeping_array()).solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    gap = [r[f"ia__c{i}.Tt"] for i in range(1, 11)]
    assert max(gap) > 1400.0  # the limit is at work
    assert max(gap) < 1500.0


def test_a_row_running_backwards_reads_the_gas_in_the_gap() -> None:
    """Supply below the gap, a 700 K bypass: gas leaves through every hole and
    no supply gas enters. T_aw read 749 K, above every gas there."""
    g = _starved_array(0.03)
    g.nodes["feed"].Pt = 0.98e5
    g.nodes["bypass_in"].Tt = 700.0
    solver = NetworkSolver(g)
    r = solver.solve(timeout=60.0)
    assert r["__converged__"], r["__message__"]
    for i in range(1, _ROWS + 1):
        assert r[f"ia__p{i}.m_dot"] < 0.0
        assert r[f"w__r{i}.T_aw_b"] == pytest.approx(700.0, abs=1e-6), i
        assert r[f"ia__p{i}.eta_r"] == 1.0
        assert r[f"ia__p{i}.bypass_fraction"] == pytest.approx(1.0, abs=1e-12)
        # From the supply's side, so that nothing jumps where the row stops.
        ends = solver._flow_ends(g.elements[f"ia__p{i}"], np.array(r["__x_solution__"]))
        assert ends == ("supply", f"ia__c{i}")
    x = np.array(r["__x_solution__"])
    # The rows feed the supply here, whose temperature moves their h: 7e-6
    # without that slope (#1631).
    J = solver._residuals_and_jacobian(x)[1].toarray()
    assert scaled_error(J, fd_jacobian(solver, x), x).max() < 1e-6


@pytest.mark.parametrize("bypass", [0.02, None])
@pytest.mark.parametrize("row", [1, 4, 8])
def test_the_capacity_of_the_gap_gas_and_its_slopes(bypass: float | None, row: int) -> None:
    """C (T_other - T_aw) = the most the arriving streams can take up, with
    slopes by every flow, node temperature and T_aw: rows starved, reversed and
    blowing, and a gap running backwards."""
    solver = NetworkSolver(_starved_array(bypass))
    r = solver.solve(timeout=60.0)
    x = np.array(r["__x_solution__"])
    eid, gap = f"ia__p{row}", f"ia__c{row}"
    air = cb.species.dry_air_mass()
    T0 = {n: float(r.get(f"{n}.Tt", 300.0)) for n in solver.network.nodes}

    def capacity(
        x: np.ndarray, T: dict[str, float], T_aw: float = 305.0, T_hot: float = 1200.0
    ) -> Any:
        def read(n: str) -> NetworkMixtureState:
            return NetworkMixtureState(P=1e5, Pt=1e5, Tt=T[n], m_dot=0.0, Y=list(air))

        return solver._wall_capacity(
            eid,
            ("supply", read("supply"), T_aw),
            ("hot_in", 1234.0, T_hot),  # its Tt is not what the wall drives with
            x,
            read,
            EvalContext(),
        )

    cap = capacity(x, T0)
    streams = solver._flows_arriving(gap, x)
    X = cb.species.dry_air()
    most = sum(m * (cb.h_mass(1200.0, X) - cb.h_mass(T0[n], X)) for m, _, _, n in streams)
    taken = cap.C * (1200.0 - 305.0)
    assert taken == pytest.approx(most, rel=1e-9)
    assert cap.sign == 1.0
    assert set(cap.dm) == {i for _, i, _, _ in streams}
    for i, d in cap.dm.items():
        e = abs(x[i]) * 1e-4
        up, dn = x.copy(), x.copy()
        up[i] += e
        dn[i] -= e
        assert d == pytest.approx((capacity(up, T0).C - capacity(dn, T0).C) / (2 * e), rel=1e-7)
    for n, d in cap.dT.items():
        C = [capacity(x, {**T0, n: T0[n] + s * 0.01}).C for s in (1.0, -1.0)]
        assert d == pytest.approx((C[0] - C[1]) / 0.02, rel=1e-5, abs=1e-9 * cap.C), n
    C = [capacity(x, T0, 305.0 + s * 0.01).C for s in (1.0, -1.0)]
    assert cap.dT_aw == pytest.approx((C[0] - C[1]) / 0.02, rel=1e-6)
    C = [capacity(x, T0, T_hot=1200.0 + s * 0.01).C for s in (1.0, -1.0)]
    assert cap.dT_aw_other == pytest.approx((C[0] - C[1]) / 0.02, rel=1e-5, abs=1e-9 * cap.C)
    # Gas already past the other side's temperature takes up nothing.
    assert capacity(x, T0, 200.0, T_hot=min(T0.values()) - 1.0).C == 0.0
    # No difference to drive with: no limit either, and no heat.
    assert np.isinf(capacity(x, T0, 400.0, T_hot=400.0).C)
    assert "supply" not in solver._wall_coupled_nodes


def _back_to_back(
    T_hot_supply: float,
    d: float = _D,
    drive: float = 0.03,
    T_bypass_a: float | None = None,
    pitches: tuple[float, float, float] = (5.0, 4.0, 2.0),
) -> FlowNetwork:
    """Two five-row arrays with one wall between their gaps, the hot one's gas a
    900 K bypass, its supply cold: its feed is no measure of what it heats with."""
    air = cb.species.dry_air_mass()
    g = FlowNetwork()
    arrays = []
    for name, T, bypass in (("a", 300.0, T_bypass_a), ("b", T_hot_supply, 900.0)):
        g.add_node(PressureBoundary(f"{name}_in", Pt=1.0e5 * (1.0 + drive), Tt=T, Y=air))
        g.add_node(PressureBoundary(f"{name}_out", Pt=1.0e5, Tt=300.0, Y=air))
        ends: dict[str, str] = {}
        if bypass is not None:
            Pt = 1.0e5 * (1.0 + 0.67 * drive)
            g.add_node(PressureBoundary(f"{name}_by", Pt=Pt, Tt=bypass, Y=air))
            ends["bypass"] = f"{name}_by"
        xn, yn, z = pitches
        array = ImpingementArray(
            name, n_rows=5, d_jet=d, xn_d=xn, yn_d=yn, z_d=z, span=48 * d, plate_thickness=d
        )
        array.add_to(g, f"{name}_in", f"{name}_out", **ends)
        arrays.append(array)
    for i in range(1, 6):
        ids = [a.plate_id(i) for a in arrays]
        g.add_wall(ThermalWall(f"w{i}", *ids, layers=[WallLayer(0.001, 20.0)]))
    g.thermal_coupling_enabled = True
    return g


def test_two_arrays_back_to_back_do_not_jump_with_a_supply() -> None:
    """The limit read the other side's feed, 600 K below the gas that heats:
    0.1 K of its supply moved the wall's heat from 2972 to 297 W."""
    heat = []
    for T in (299.9, 300.0, 300.1):
        solver = NetworkSolver(_back_to_back(T))
        r = solver.solve(timeout=60.0)
        assert r["__success__"], r["__message__"]
        heat.append(-sum(r[f"w{i}.Q"] for i in range(1, 6)))
        gas = [r[f"{n}__c{i}.Tt"] for n in "ab" for i in range(1, 6)]
        assert min(gas) > 299.8 and max(gas) < 900.0
    assert heat[1] > 100.0
    assert heat == pytest.approx([heat[1]] * 3, rel=1e-3)
    x = np.array(r["__x_solution__"])
    J = solver._residuals_and_jacobian(x)[1].toarray()
    assert scaled_error(J, fd_jacobian(solver, x), x).max() < 1e-5


def test_a_row_drawing_exit_gas_reads_that_gas() -> None:
    """Supply below an exit at 900 K, no bypass: hot gas runs up the gap and
    out through the holes. T_aw read the supply's 300 K, and no heat passed.
    What the wall itself adds to that gas on its way is in the gap's
    temperature, not in the reference, as for a bypass (#1630)."""
    g = _starved_array(None)
    for n, P, T in (("feed", 0.989e5, 300.0), ("bypass_in", 0.99e5, 300.0), ("exit", 1.0e5, 900.0)):
        g.nodes[n].Pt, g.nodes[n].Tt = P, T
    r = NetworkSolver(g).solve(timeout=60.0)
    assert r["__converged__"], r["__message__"]
    for i in range(2, _ROWS + 1):
        assert r[f"ia__p{i}.m_dot"] < 0.0 and r[f"ia__x{i}.m_dot"] < 0.0
        assert r[f"w__r{i}.T_aw_b"] == pytest.approx(900.0, abs=1e-6)
        assert r[f"w__r{i}.Q"] > 1.0


def test_a_row_between_two_gases_reads_their_mix() -> None:
    """Rows draining a 700 K bypass from one end and 300 K exit gas from the
    other: where they meet the reference goes over from one to the other."""
    g = _starved_array(0.02)
    g.nodes["feed"].Pt = 0.9e5
    g.nodes["bypass_in"].Tt = 700.0
    solver = NetworkSolver(g)
    r = solver.solve(timeout=60.0)
    assert r["__converged__"], r["__message__"]
    T_aw = [r[f"w__r{i}.T_aw_b"] for i in range(1, _ROWS + 1)]
    assert T_aw[0] == pytest.approx(700.0, abs=1e-6)
    assert T_aw[-1] == pytest.approx(300.0, abs=1e-6)
    assert all(a >= b - 1e-9 for a, b in itertools.pairwise(T_aw))


@pytest.mark.parametrize("m_jet", [2e-3, 1e-5, -1e-5, -2e-3])
@pytest.mark.parametrize("m_up", [4e-3, 1e-4, -1e-4, -4e-3])
def test_the_reference_temperature_and_its_slopes(m_up: float, m_jet: float) -> None:
    """T_aw by every flow and temperature it reads, for a row that blows or
    drains, under gas from above or below: a 700 K bypass, 900 K from the exit."""
    g = _starved_array(0.02)
    NetworkSolver(g)
    plate = g.elements["ia__p4"]
    plate.resolve_topology(g)
    m_down = m_up + m_jet  # what leads on; it runs back where negative
    end = f"ia__x{_ROWS}"
    flows = {"ia__x3": m_up, "ia__x0": 1.5e-3, "ia__x4": m_down, end: -1.2e-3}
    temperatures = {"bypass": 700.0, "exit": 900.0}
    air = list(cb.species.dry_air_mass())

    def T_aw(m: float, q: dict[str, float], T: dict[str, float], Tt: float) -> Any:
        state = NetworkMixtureState(P=1e5, Pt=1e5, Tt=Tt, m_dot=m, Y=air)
        return plate.htc_and_T(state, q, T)

    r = T_aw(m_jet, flows, temperatures, 300.0)
    assert 300.0 <= r.T_aw <= 900.0
    if m_jet < 0.0 and m_up < 0.0:
        share = min(1.2e-3 / -m_down, 1.0)
        assert r.T_aw == pytest.approx(300.0 + 600.0 * share, abs=1e-9)
    for name, value in flows.items():
        e = 1e-5 * abs(value)
        up, dn = ({**flows, name: value + s * e} for s in (1.0, -1.0))
        fd = T_aw(m_jet, up, temperatures, 300.0).T_aw - T_aw(m_jet, dn, temperatures, 300.0).T_aw
        got = r.dT_aw_dsources.get(name, 0.0)
        assert got == pytest.approx(fd / (2 * e), rel=1e-6, abs=1e-3), name
    for name, value in temperatures.items():
        up, dn = ({**temperatures, name: value + s} for s in (1.0, -1.0))
        fd = T_aw(m_jet, flows, up, 300.0).T_aw - T_aw(m_jet, flows, dn, 300.0).T_aw
        assert r.dT_aw_dT_nodes.get(name, 0.0) == pytest.approx(fd / 2.0, abs=1e-9), name
    fd = [T_aw(m_jet, flows, temperatures, 300.0 + s).T_aw for s in (1.0, -1.0)]
    assert r.dT_aw_dT == pytest.approx((fd[0] - fd[1]) / 2.0, abs=1e-9)
    e = 1e-5 * abs(m_jet)
    fd = [T_aw(m_jet + s * e, flows, temperatures, 300.0).T_aw for s in (1.0, -1.0)]
    assert r.dT_aw_dmdot == pytest.approx((fd[0] - fd[1]) / (2 * e), rel=1e-6, abs=1e-3)


def test_the_reference_goes_over_from_one_gas_to_the_other() -> None:
    """Without a step where the crossflow from above runs out (#1624 review
    round 3's own fix had one, and two networks no longer solved)."""
    g = _starved_array(0.02)
    NetworkSolver(g)
    plate = g.elements["ia__p4"]
    plate.resolve_topology(g)
    air = list(cb.species.dry_air_mass())
    state = NetworkMixtureState(P=1e5, Pt=1e5, Tt=300.0, m_dot=-2e-3, Y=air)
    T = {"bypass": 700.0, "exit": 900.0}
    end = {f"ia__x{_ROWS}": -3e-3}
    ref = [
        plate.htc_and_T(state, {"ia__x3": m, "ia__x0": 1.5e-3, "ia__x4": m - 2e-3, **end}, T).T_aw
        for m in (1e-12, -1e-12)
    ]
    assert ref[0] == pytest.approx(ref[1], abs=1e-6)


@pytest.mark.parametrize(
    ("m_jet", "m_up", "m_down", "expected"),
    [
        # 4 g/s from above, 1.5 of it the bypass at 700 K: 300 + 0.375 * 400 =
        # 450 K, and 2 g/s of 900 K from the exit: (4 * 450 + 2 * 900) / 6.
        (-6e-3, 4e-3, -2e-3, 600.0),
        (-2e-3, -4e-3, -6e-3, 500.0),  # a third of it from the exit
        (-1e-3, -1e-3, -2e-3, 900.0),
        # Parted here: nothing arrives.
        (4e-3, -2e-3, 2e-3, 300.0),
    ],
)
def test_the_reference_temperature_by_hand(
    m_jet: float, m_up: float, m_down: float, expected: float
) -> None:
    g = _starved_array(0.02)
    NetworkSolver(g)
    plate = g.elements["ia__p4"]
    plate.resolve_topology(g)
    air = list(cb.species.dry_air_mass())
    state = NetworkMixtureState(P=1e5, Pt=1e5, Tt=300.0, m_dot=m_jet, Y=air)
    flows = {"ia__x3": m_up, "ia__x0": 1.5e-3, "ia__x4": m_down, f"ia__x{_ROWS}": -2e-3}
    r = plate.htc_and_T(state, flows, {"bypass": 700.0, "exit": 900.0})
    assert r.T_aw == pytest.approx(expected, abs=1e-9)


def _between(supply: float, near: tuple[float, float], far: tuple[float, float]) -> FlowNetwork:
    """Eight rows with walls to 1200 K, gas at (P, T) beyond either end."""
    air = cb.species.dry_air_mass()
    g = FlowNetwork()
    for n, (P, T) in (("supply", (supply, 300.0)), ("near", near), ("far", far)):
        g.add_node(PressureBoundary(n, Pt=P, Tt=T, Y=air))
    a = ImpingementArray(
        "ia",
        n_rows=8,
        d_jet=2.54e-3,
        xn_d=5.0,
        yn_d=4.0,
        z_d=2.0,
        span=0.12,
        plate_thickness=2.54e-3,
    )
    a.add_to(g, "supply", "far", bypass="near")
    for i in range(1, 9):
        outside = HeatLoss(T_ext=1200.0, h=1000.0)
        g.add_wall(
            ThermalWall(
                f"w{i}", a.plate_id(i), None, side_b=outside, layers=[WallLayer(1e-3, 20.0)]
            )
        )
    return g


@pytest.mark.parametrize("supply", [1.03e5, 1.005e5, 0.995e5])
def test_an_array_run_backwards_is_its_mirror_image(supply: float) -> None:
    """900 K gas let in at the near end or at the exit: the same rows, counted
    from the other end, to the 1 % that the two end pieces of the gap differ
    (a pitch and half a pitch long, so with a tenth of the gap's friction).
    A row under gas from below read the supply's 300 K and took twice the heat,
    its h and its Cd by the flow that leaves it (#1630)."""
    hot, cold = (1.01e5 if supply < 1.02e5 else 1.02e5, 900.0), (1.0e5, 300.0)
    seen = []
    for ends in ((hot, cold), (cold, hot)):
        g = _between(supply, *ends)
        for e in g.elements.values():
            if isinstance(e, ImpingementCrossflowElement):
                e.surface.f_multiplier = 0.1
        r = NetworkSolver(g).solve(timeout=60.0)
        assert r["__success__"], r["__message__"]
        d = r["__element_diag__"]
        rows = [
            [d[f"ia__p{i}"][k] for k in ("htc", "T_aw", "Gc_Gj")] + [r[f"w{i}.Q"]]
            for i in range(1, 9)
        ]
        seen.append(np.array(rows if ends[0] is hot else rows[::-1]))
    for k, tol in ((0, 0.01), (1, 0.003), (3, 0.015)):
        assert seen[1][:, k] == pytest.approx(seen[0][:, k], rel=tol), k
    if supply > 1.02e5:
        assert seen[1][:, 2] == pytest.approx(seen[0][:, 2], rel=0.02)


def _rows(r: dict, name: str, n: int) -> np.ndarray:
    d = r["__element_diag__"]
    return np.array(
        [
            [d[f"{name}__p{i}"]["T_aw"], d[f"{name}__p{i}"]["htc"], r[f"w{name}{i}.Q"]]
            for i in range(1, n + 1)
        ]
    )


def _add_rows(g: FlowNetwork, name: str, n: int, near: str, far: str) -> None:
    a = ImpingementArray(
        name,
        n_rows=n,
        d_jet=2.54e-3,
        xn_d=5.0,
        yn_d=4.0,
        z_d=2.0,
        span=0.12,
        plate_thickness=2.54e-3,
    )
    a.add_to(g, "supply", far, bypass=near)
    for i in range(1, n + 1):
        outside = HeatLoss(T_ext=1200.0, h=1000.0)
        layers = [WallLayer(1e-3, 20.0)]
        g.add_wall(ThermalWall(f"w{name}{i}", a.plate_id(i), None, side_b=outside, layers=layers))


def test_both_ends_of_an_array_open_into_one_plenum() -> None:
    """Vented into it: as into an exhaust for each end. The next lead-in down
    the chain was taken for the gap's end, here the array's own: rows at 360 K
    with no other gas than the supply's (review of #1662)."""
    air = cb.species.dry_air_mass()
    seen = []
    for common in (True, False):
        g = FlowNetwork()
        g.add_node(PressureBoundary("supply", Pt=1.03e5, Tt=300.0, Y=air))
        ends = ("one", "one") if common else ("near", "far")
        for n in ("out",) if common else ends:
            g.add_node(PressureBoundary(n, Pt=1.0e5, Tt=300.0, Y=air))
        if common:
            g.add_node(PlenumNode("one"))
            g.add_element(ChannelElement("vent", "one", "out", length=0.05, diameter=0.4))
        _add_rows(g, "ia", 8, *ends)
        r = NetworkSolver(g).solve(timeout=60.0)
        assert r["__success__"], r["__message__"]
        assert {g.elements[f"ia__p{i}"]._exit_segment for i in range(1, 9)} == {"ia__x8"}
        seen.append(_rows(r, "ia", 8))
    assert seen[0][:, 0] == pytest.approx(300.0, abs=1e-6)
    assert seen[0] == pytest.approx(seen[1], rel=0.01)


def test_two_arrays_fed_where_they_meet() -> None:
    """900 K gas let in between them runs up one gap and down the other: each is
    the other's mirror image, to their gaps' end pieces."""
    air = cb.species.dry_air_mass()
    g = FlowNetwork()
    for n, P, T in (("supply", 0.995e5, 300.0), ("near", 0.99e5, 300.0), ("far", 0.99e5, 300.0)):
        g.add_node(PressureBoundary(n, Pt=P, Tt=T, Y=air))
    # High enough for the first rows to draw: at 1.00 bar they blew once the two
    # gaps' gas paid for its speed (#1655).
    g.add_node(PressureBoundary("side", Pt=1.02e5, Tt=900.0, Y=air))
    g.add_node(PlenumNode("joint"))
    g.add_element(ChannelElement("feed", "side", "joint", length=0.05, diameter=0.04))
    _add_rows(g, "a", 5, "near", "joint")
    _add_rows(g, "b", 5, "joint", "far")
    r = NetworkSolver(g).solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    up, down = _rows(r, "a", 5)[::-1], _rows(r, "b", 5)
    assert up == pytest.approx(down, rel=0.03)
    assert up[0, 0] == pytest.approx(900.0, abs=1.0)


def test_no_step_at_zero_jet_flow_under_gas_from_below() -> None:
    """The residual on either side of a row at rest: 3 to 8e-3 kg/s apart where
    the reference went from the supply's to the exit gas's temperature."""
    s = NetworkSolver(_between(0.995e5, (0.99e5, 300.0), (1.0e5, 900.0)))
    r = s.solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    x = np.array(r["__x_solution__"])
    for i in range(1, 9):
        F = []
        for m in (1e-12, -1e-12):
            y = x.copy()
            y[s._name_to_index[f"ia__p{i}.m_dot"]] = m
            F.append(np.asarray(s._residuals(y)))
        # In each row's scale: 1e-12 kg/s of a gap's laminar slope is 1e-7 Pa.
        assert np.abs((F[0] - F[1]) / s._build_residual_scales(x)).max() < 1e-8, i
    J = s._residuals_and_jacobian(x)[1].toarray()
    assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-5


def test_surroundings_heat_the_gap_to_their_own_temperature_at_most() -> None:
    """A wall to surroundings at 1200 K instead of a second stream, creeping
    flow: the gap gas takes up what is left to 1200 K, no more."""
    air = cb.species.dry_air_mass()
    g = FlowNetwork()
    g.add_node(PressureBoundary("in", Pt=1.001e5, Tt=300.0, Y=air))
    g.add_node(PressureBoundary("out", Pt=1.0e5, Tt=300.0, Y=air))
    a = ImpingementArray(
        "ia", n_rows=8, d_jet=5e-4, xn_d=15.0, yn_d=8.0, z_d=1.0, span=0.024, plate_thickness=5e-4
    )
    a.add_to(g, "in", "out")
    for i in range(1, 9):
        loss = HeatLoss(T_ext=1200.0, h=1e4)
        g.add_wall(ThermalWall(f"w{i}", a.plate_id(i), None, side_b=loss))
    g.thermal_coupling_enabled = True
    r = NetworkSolver(g).solve(timeout=60.0)
    assert r["__converged__"], r["__message__"]
    gas = [r[f"ia__c{i}.Tt"] for i in range(1, 9)]
    assert 1000.0 < max(gas) < 1200.0 + 1e-9  # its first rows come to it


def test_slopes_where_the_gas_limits_the_heat_on_both_sides() -> None:
    """Creeping flow in both gaps, a bypass in each: the capacities decide the
    heat, and they move with both T_aw, which move with the bypass shares."""
    g = _back_to_back(300.0, d=5e-4, drive=1e-2, T_bypass_a=400.0, pitches=(15.0, 8.0, 1.0))
    solver = NetworkSolver(g)
    r = solver.solve(timeout=60.0)
    assert r["__converged__"], r["__message__"]
    # Wall 1 moves none: the gas in its gap comes from the bypass, already past
    # the other side's T_aw (_wall_capacity). The other four are limited.
    eff = [r[f"w{i}.effectiveness"] for i in range(1, 6)]
    assert eff[0] == 0.0 and min(eff[1:]) > 0.17
    x = np.array(r["__x_solution__"])
    J = solver._residuals_and_jacobian(x)[1].toarray()
    assert scaled_error(J, fd_jacobian(solver, x), x).max() < 1e-6
