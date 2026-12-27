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

import csv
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
    ImpingementArray,
    MassFlowBoundary,
    NetworkSolver,
    PlenumNode,
    PressureBoundary,
    WallLayer,
)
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


@pytest.mark.parametrize("bypass", [0.01, 0.03])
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
        assert r[f"{w}.Q"] == pytest.approx(film, rel=0.01), i
        assert r[f"{w}.h_b"] == pytest.approx(r[f"{plate.id}.htc"], rel=0.02), i
    # What comes back through the reversed holes is gap gas, no wall heat.
    assert r["supply.Tt"] < 301.0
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
    return g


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
    T0["hot_in"] = 1200.0

    def capacity(x: np.ndarray, T: dict[str, float], T_aw: float = 305.0) -> Any:
        def read(n: str) -> NetworkMixtureState:
            return NetworkMixtureState(P=1e5, Pt=1e5, Tt=T[n], m_dot=0.0, Y=list(air))

        return solver._wall_capacity(
            eid, ("supply", read("supply"), T_aw), ("hot_in", T["hot_in"]), x, read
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
    # Gas already past the other side's temperature takes up nothing.
    assert capacity(x, {**T0, "hot_in": min(T0.values()) - 1.0}, 200.0).C == 0.0
    assert "supply" not in solver._wall_coupled_nodes
