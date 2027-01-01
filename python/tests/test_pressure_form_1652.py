"""A smooth compressible duct's row is a pressure balance (#1652).

Pt_in - Pt_out - friction - heads = 0 with the duct's flow as its unknown, like
the incompressible and the ribbed row. It was a flow, m = A G(Pt_in, Pt_out),
which folds where the duct chokes and needed a drive floor, a warm start and a
stage of its own for heat. Here: the row's shape, its friction law near rest,
the solver's finish on it and the start guess it is given."""

from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

import combaero as cb
from combaero import _core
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
    PlenumNode,
    PressureBoundary,
    ThermalWall,
    WallLayer,
)
from combaero.network import solver as solver_mod

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "stress"))
from networks import FAMILIES  # noqa: E402

Y_AIR = list(cb.species.dry_air_mass())
X_AIR = list(cb.species.dry_air())
MODELS = ("haaland", "serghides", "colebrook", "petukhov")


def _pb(nid: str, P: float, T: float = 300.0) -> PressureBoundary:
    return PressureBoundary(nid, Pt=P, Tt=T, Y=Y_AIR)


def _solve(g: FlowNetwork, **kw: object) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=30, **kw)
    return s, r


# --- the friction law near rest -----------------------------------------------


@pytest.mark.parametrize("model", MODELS)
def test_f_re_is_64_at_rest_and_f_times_re_elsewhere(model: str) -> None:
    """The product stays finite where f itself is infinite (64 less the
    laminar-turbulent blend's 1e-5)."""
    at_rest, _ = _core.friction_f_re_and_jacobian(model, 0.0, 1e-4)
    assert at_rest == pytest.approx(64.0, rel=2e-5)
    for Re in (10.0, 1500.0, 3000.0, 1e4, 1e6):
        f = _core.friction_and_jacobian(model, Re, 1e-4).result[0]
        product, slope = _core.friction_f_re_and_jacobian(model, Re, 1e-4)
        assert product == pytest.approx(f * Re, rel=1e-12)
        h = 1e-4 * Re
        up, dn = (_core.friction_f_re_and_jacobian(model, Re + d, 1e-4)[0] for d in (h, -h))
        assert slope == pytest.approx((up - dn) / (2.0 * h), rel=1e-5, abs=1e-6)


# --- the row ------------------------------------------------------------------


def _duct(P_in: float, flip: bool = False, T: float = 600.0) -> FlowNetwork:
    g = FlowNetwork()
    g.add_node(_pb("a", P_in, T))
    g.add_node(_pb("b", 1.0e5))
    ends = ("b", "a") if flip else ("a", "b")
    g.add_element(ChannelElement("d", *ends, length=0.5, diameter=0.02, regime="compressible"))
    return g


def test_the_row_is_in_pascals_and_its_flow_slope_never_vanishes() -> None:
    """Through rest, both ways, up to near the choke: Newton always has a slope
    to follow. The old row's slope in the drive was 0 past the choke."""
    s = NetworkSolver(_duct(1.2e5))
    x = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    i = s.unknown_names.index("d.m_dot")

    def row(m: float) -> tuple[float, float]:
        x[i] = m
        F, J = s._residuals_and_jacobian(x)  # noqa: SLF001
        return float(F[0]), float(J.toarray()[0, i])

    slopes = []
    for m in (-0.09, -1e-3, -1e-6, 1e-6, 1e-3, 0.09):
        h = 1e-4 * abs(m)
        slopes.append(row(m)[1])
        assert slopes[-1] == pytest.approx((row(m + h)[0] - row(m - h)[0]) / (2.0 * h), rel=1e-4)
    # At rest the gas changes from one end's to the other's (600 K, 300 K): the
    # row is continuous there, its laminar slope is each side's own.
    assert row(1e-12)[0] == pytest.approx(row(-1e-12)[0], abs=1e-7)
    assert slopes[2] == pytest.approx(row(-1e-12)[1], rel=1e-2)
    assert slopes[3] == pytest.approx(row(1e-12)[1], rel=1e-2)
    assert max(slopes) < -100.0  # Pa per kg/s
    assert s._row_kinds(x)[0][1] == "p"  # noqa: SLF001


@pytest.mark.parametrize("P_in", [1.0001e5, 1.2e5, 1.6e5, 4.0e5])
def test_its_root_is_the_fanno_flow(P_in: float) -> None:
    """Against the kernel the old row was, which marches Fanno's line on its
    own: to 1e-3, choked too (one viscosity along the duct, not the local)."""
    _, r = _solve(_duct(P_in))
    assert r["__success__"], r["__message__"]
    G = cb.fanno_channel_flow(P_in, 600.0, X_AIR, 1.0e5, False, 0.5, 0.02, 1e-5, "haaland", 1.0).G
    assert r["d.m_dot"] == pytest.approx(np.pi * 0.01**2 * float(G), rel=1e-3)
    _, back = _solve(_duct(P_in, flip=True))
    assert back["d.m_dot"] == pytest.approx(-r["d.m_dot"], rel=1e-9)


@pytest.mark.parametrize(
    ("D", "T_in", "T_hot", "drop"),
    [
        pytest.param(
            3e-3,
            300.0,
            1800.0,
            20.0,
            # Whether the solver gets there is luck: 6 or 7 of 90 like it fail.
            marks=pytest.mark.xfail(strict=False, reason="no drop at the orifice (#1703)"),
        ),
        (3e-3, 300.0, 1800.0, 60.0),
        (3e-3, 300.0, 1800.0, 2000.0),
        (1e-2, 1800.0, 400.0, 20.0),
    ],
)
def test_the_friction_of_a_heated_duct_follows_its_gas(
    D: float, T_in: float, T_hot: float, drop: float
) -> None:
    """Laminar, through the transition and cooled, against the kernel that
    marches the factor along the duct. With the factor of the two ends' gas,
    linear between, 4.4 % more, 3.6 % less and 1 % off (review of #1652)."""
    A = np.pi * D * 60.0 * D
    g = FlowNetwork()
    for nid, P, T in (
        ("a", 1e5 + drop, T_in),
        ("b", 1e5, T_in),
        ("ha", 1.2e5, T_hot),
        ("hb", 1e5, T_hot),
    ):
        g.add_node(_pb(nid, P, T))
    g.add_node(PlenumNode("p"))
    g.add_node(PlenumNode("hp"))
    for eid, x, y, d in (("d", "a", "p", D), ("h", "ha", "hp", 5.0 * D)):
        surface = ConvectiveSurface(area=A)
        g.add_element(ChannelElement(eid, x, y, length=60.0 * D, diameter=d, surface=surface))
    g.add_element(OrificeElement("o", "p", "b", Cd=0.8, diameter=0.98 * D, correlation="fixed"))
    g.add_element(OrificeElement("ho", "hp", "hb", Cd=0.8, diameter=4.0 * D, correlation="fixed"))
    g.add_wall(ThermalWall("w", "h", "d", layers=[WallLayer(1e-3, 20.0)], contact_area=A))
    _, r = _solve(g)
    assert r["__success__"], r["__message__"]
    assert abs(r["p.Tt"] / T_in - 1.0) > 0.5
    ref = cb.fanno_rayleigh_channel_flow(
        1e5 + drop, T_in, r["p.Tt"], X_AIR, r["p.Pt"], True, 60.0 * D, D, 1e-5, "haaland"
    )
    assert r["d.m_dot"] == pytest.approx(np.pi * D**2 / 4.0 * float(ref.G), rel=5e-3)


@pytest.mark.parametrize("flip", [False, True])
@pytest.mark.parametrize("orifice_first", [False, True])
def test_a_duct_without_friction_has_a_start(orifice_first: bool, flip: bool) -> None:
    """Between plenums it resists nothing, one way or both: the start divided by
    that (review of #1652)."""
    g = FlowNetwork()
    g.add_node(_pb("a", 1.2e5, 400.0))
    g.add_node(_pb("b", 1.0e5))
    g.add_node(PlenumNode("p"))
    pipe, hole = (("p", "b"), ("a", "p")) if orifice_first else (("a", "p"), ("p", "b"))
    if flip:
        pipe, hole = pipe[::-1], hole[::-1]
    duct = ChannelElement("d", *pipe, length=0.1, diameter=0.02)
    duct.surface.f_multiplier = 0.0
    g.add_element(duct)
    g.add_element(OrificeElement("o", *hole, Cd=0.7, diameter=0.01, correlation="fixed"))
    _, r = _solve(g)
    assert r["__success__"], r["__message__"]
    m = 0.0115492 if orifice_first else 0.0103889
    assert r["o.m_dot"] == pytest.approx(-m if flip else m, rel=1e-5)


def test_a_segments_own_slope_at_rest_is_one_sides() -> None:
    """At exactly no flow a tapered segment read one end's static and the other
    end's terms, and its slope was neither side's (review of #1652)."""
    g = FlowNetwork()
    g.add_node(_pb("a", 1.01e5, 600.0))
    g.add_node(_pb("b", 1.0e5))
    seg = CrossflowSegmentElement("d", "a", "b", length=0.5, area=3e-4, area_to=5e-4, entry_K=0.5)
    g.add_element(seg)
    s = NetworkSolver(g)
    x = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    i = s.unknown_names.index("d.m_dot")
    slope = {}
    for m in (-1e-11, 0.0, 1e-11):
        x[i] = m
        slope[m] = float(s._residuals_and_jacobian(x)[1].toarray()[0, i])  # noqa: SLF001
    assert slope[0.0] == pytest.approx(slope[1e-11], rel=1e-3)
    assert slope[-1e-11] != pytest.approx(slope[1e-11], rel=0.1)


def test_a_probe_below_the_gas_tables_does_not_end_the_solve() -> None:
    """The duct kernels hold a probe's T0 at the tables' floor, as the flow
    kernels do, with no slope there."""
    heads = [cb.channel_entry_head(0.02, 1e5, T, X_AIR, 3e-4, 0.0) for T in (1.0, 2.0)]
    assert heads[0].dP == heads[1].dP and heads[0].d_dT == 0.0
    rises = [cb.duct_friction_rise(0.02, 1e5, T, X_AIR, 3e-4, 1.0) for T in (1.0, 2.0)]
    assert rises[0].dP == rises[1].dP and rises[0].d_dT == 0.0
    # Below 0 K too, where a cooled branch's probes go (#1590); not a NaN.
    assert cb.duct_friction_rise(0.02, 1e5, -5.0, X_AIR, 3e-4, 1.0).dP == rises[0].dP
    with pytest.raises(ValueError):
        cb.duct_friction_rise(0.02, 1e5, float("nan"), X_AIR, 3e-4, 1.0)


# --- the finish ---------------------------------------------------------------


def _family(name: str, seed: int) -> dict:
    return _solve(FAMILIES[name](seed)[0])[1]


@pytest.mark.parametrize(("name", "seed"), [("random", 33), ("series", 67)])
def test_a_solve_that_stops_short_of_its_root_is_finished(
    name: str, seed: int, monkeypatch: pytest.MonkeyPatch
) -> None:
    """hybr ends on its step, next to the root and above a tolerance. Both
    solve with the finish and fail without it at each of 22 nudges of their
    pressures, from 1e-13 to 5e-7 of them; random 156, here before, hung on the
    machine's rounding (#1694)."""
    assert _family(name, seed)["__success__"]
    monkeypatch.setattr(solver_mod, "_NEWTON_FINISH_STEPS", 0)
    assert not _family(name, seed)["__success__"]


def test_the_finish_has_steps_and_halvings_to_spare(monkeypatch: pytest.MonkeyPatch) -> None:
    """A quarter of either is still enough; 4 steps or 1 halving is not."""
    steps, halvings = solver_mod._NEWTON_FINISH_STEPS, solver_mod._NEWTON_FINISH_HALVINGS  # noqa: SLF001
    for n, h, ok in ((steps // 4, halvings // 4, True), (4, halvings, False), (steps, 1, False)):
        monkeypatch.setattr(solver_mod, "_NEWTON_FINISH_STEPS", n)
        monkeypatch.setattr(solver_mod, "_NEWTON_FINISH_HALVINGS", h)
        assert bool(_family("series", 67)["__success__"]) is ok, (n, h)


# --- the start guess ----------------------------------------------------------


def _start(g: FlowNetwork) -> dict[str, float]:
    s = NetworkSolver(g)
    s.network.resolve_all_topology()
    x = s._build_x0()  # noqa: SLF001
    return dict(zip(s.unknown_names, (float(v) for v in x), strict=True))


def _bleeding(flip: bool, P_out: float = 1.0e5) -> FlowNetwork:
    """Two segments with a bleed between them, into a pipe."""
    g = FlowNetwork()
    for nid, P in (("in", 1.03e5), ("out", P_out), ("low", 0.97e5)):
        g.add_node(_pb(nid, P))
    g.add_node(PlenumNode("st"))
    g.add_node(MomentumChamberNode("end", area=1e-3))
    seg = {"length": 0.02, "area": 1e-3}
    if flip:
        g.add_element(
            CrossflowSegmentElement("s1", "st", "in", from_kappa=0.5, prev_seg="s2", **seg)
        )
        g.add_element(
            CrossflowSegmentElement("s2", "end", "st", to_kappa=0.5, next_seg="s1", **seg)
        )
    else:
        g.add_element(CrossflowSegmentElement("s1", "in", "st", to_kappa=0.5, next_seg="s2", **seg))
        g.add_element(
            CrossflowSegmentElement("s2", "st", "end", from_kappa=0.5, prev_seg="s1", **seg)
        )
    ends = ("out", "end") if flip else ("end", "out")
    g.add_element(ChannelElement("tail", *ends, length=0.05, diameter=0.0357))
    g.add_element(OrificeElement("o", "st", "low", Cd=0.7, diameter=0.01, correlation="fixed"))
    return g


@pytest.mark.parametrize("P_out", [1.0e5, 0.6e5])
def test_a_duct_starts_the_same_whichever_way_it_is_drawn(P_out: float) -> None:
    """Its outlet head is lost where the gas leaves. Counted at the declared
    outlet only, a pipe drawn against its flow started at four times it. At
    0.6 bar the start is refitted to the compressible kernel."""
    fwd, rev = _start(_bleeding(False, P_out)), _start(_bleeding(True, P_out))
    for name in ("s1", "s2", "tail"):
        assert rev[f"{name}.m_dot"] == pytest.approx(-fwd[f"{name}.m_dot"], rel=1e-6)
        assert fwd[f"{name}.m_dot"] > 0.0
    assert rev["o.m_dot"] == pytest.approx(fwd["o.m_dot"], rel=1e-6)


def test_each_stream_starts_at_its_own_temperature() -> None:
    """A cold duct that feeds a hot chamber started at their mean, and with a
    third of the flow (a liner of 14 rows, #1635, did not solve then)."""

    def cold_duct(T_hot: float) -> FlowNetwork:
        g = FlowNetwork()
        g.add_node(_pb("cold", 1.1e5, 300.0))
        g.add_node(MassFlowBoundary("hot", m_dot=0.2, Tt=T_hot, Y=Y_AIR))
        g.add_node(_pb("out", 1.0e5, T_hot))
        g.add_node(PlenumNode("mix"))
        g.add_element(LosslessConnectionElement("l", "hot", "mix"))
        g.add_element(ChannelElement("d", "cold", "mix", length=0.1, diameter=0.01))
        g.add_element(ChannelElement("exit", "mix", "out", length=0.1, diameter=0.2))
        return g

    alone, beside = _start(cold_duct(300.0)), _start(cold_duct(1500.0))
    assert beside["d.m_dot"] == pytest.approx(alone["d.m_dot"], rel=0.02)
