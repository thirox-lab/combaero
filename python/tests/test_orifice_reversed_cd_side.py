"""A reversed orifice takes its Cd from the side the flow enters.

The kernel reads the pressures, the density and the velocity of approach of
the node the flow comes from (#554); the Cd correlation kept the declared
inlet's pipe and gas. A plate between a 15 mm and a 40 mm pipe took its
reversed Reader-Harris/Gallagher Cd at the 15 mm pipe's beta: 0.6243 where
the same plate drawn the other way gives 0.6084, 2.2 % more flow.
"""

from __future__ import annotations

import copy
import warnings

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    EffusionLiner,
    FlowNetwork,
    HoleCd,
    LosslessConnectionElement,
    MomentumChamberNode,
    NetworkMixtureState,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)

_AIR = list(cb.mole_to_mass(cb.species.dry_air()))
_CO2 = [1.0 if n == "CO2" else 0.0 for n in cb.species.names]

_HOLES = [
    ("ReaderHarrisGallagher", {}),
    ("McGreehanSchotsch", {"plate_thickness": 0.01, "edge_radius": 0.001}),
    ("IdelchikThick", {"plate_thickness": 0.01}),
]


def _net(correlation: str, kw: dict, regime: str, *, mirrored: bool) -> FlowNetwork:
    """1.1 bar, 900 K CO2 at b drives through a 40 mm pipe, a 10 mm orifice
    and a 15 mm pipe to a. Drawn a -> b (all reversed), or mirrored, b -> a."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=1.0e5, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("b", Pt=1.1e5, Tt=900.0, Y=_CO2))
    g.add_node(PlenumNode("u"))
    g.add_node(PlenumNode("d"))

    def ends(p: str, q: str) -> tuple[str, str]:
        return (q, p) if mirrored else (p, q)

    g.add_element(ChannelElement("c1", *ends("a", "u"), length=0.5, diameter=0.015))
    g.add_element(ChannelElement("c2", *ends("d", "b"), length=0.5, diameter=0.04))
    # Both edges alike: this file is about the pipes and the gas.
    spec = HoleCd(correlation=correlation, far_edge="same")
    g.add_element(
        OrificeElement("x", *ends("u", "d"), diameter=0.01, regime=regime, hole_cd=spec, **kw)
    )
    return g


def _solve(g: FlowNetwork) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(g).solve(timeout=60)
    assert r["__success__"], r["__message__"]
    return r


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize(("correlation", "kw"), _HOLES)
def test_a_reversed_orifice_is_the_same_orifice_drawn_the_other_way(
    correlation: str, kw: dict, regime: str
) -> None:
    rev = _solve(_net(correlation, kw, regime, mirrored=False))
    fwd = _solve(_net(correlation, kw, regime, mirrored=True))
    assert rev["x.m_dot"] < 0.0 < fwd["x.m_dot"]
    assert -rev["x.m_dot"] == pytest.approx(fwd["x.m_dot"], rel=1e-6)
    for key in ("Cd", "Cd_base", "Cd_in_range", "Cd_extrapolated_Re", "beta_flow", "dP_tap"):
        assert rev[f"x.{key}"] == pytest.approx(fwd[f"x.{key}"], rel=1e-5), key


def test_a_tap_other_than_the_networks_reads_the_entry_pipe() -> None:
    """dP_tap at corner taps scales by the Cd ratio at the entry pipe's beta."""
    kw = {"tap": "Corner"}
    rev = _solve(_net("ReaderHarrisGallagher", kw, "compressible", mirrored=False))
    fwd = _solve(_net("ReaderHarrisGallagher", kw, "compressible", mirrored=True))
    assert rev["x.dP_tap"] == pytest.approx(fwd["x.dP_tap"], rel=1e-5)


def _resolved(correlation: str, kw: dict, regime: str) -> OrificeElement:
    s = NetworkSolver(_net(correlation, kw, regime, mirrored=False))
    s._build_x0()  # noqa: SLF001
    return s.network.elements["x"]


@pytest.mark.parametrize("dpt", [-400.0, -1.0, -0.15, -0.02, 0.02, 0.15, 1.0, 400.0])
@pytest.mark.parametrize(("correlation", "kw"), _HOLES)
def test_the_cds_partials_are_exact_through_the_reversal(
    correlation: str, kw: dict, dpt: float
) -> None:
    """Hot CO2 on one side, air on the other, different pipes: the two sides'
    Cd differ. Each direction's Cd has exact partials, and so has the row
    that blends the two directions' flows."""
    x = _resolved(correlation, kw, "compressible")
    m = 2e-3 if dpt > 0.0 else -2e-3

    def states(v: dict[str, float]) -> tuple[NetworkMixtureState, NetworkMixtureState]:
        a = NetworkMixtureState(P=v["u.P"], Pt=v["u.Pt"], Tt=v["u.Tt"], m_dot=v["x.m_dot"], Y=_AIR)
        b = NetworkMixtureState(P=v["d.P"], Pt=v["d.Pt"], Tt=v["d.Tt"], m_dot=v["x.m_dot"], Y=_CO2)
        return a, b

    v0 = {"u.Pt": 1e5 + dpt, "d.Pt": 1e5, "u.P": 1e5 + dpt, "d.P": 1e5}
    v0 |= {"u.Tt": 300.0, "d.Tt": 900.0, "x.m_dot": m}
    rev = dpt < 0.0
    d = x._dCd_dnames(*states(v0), reverse=rev)  # noqa: SLF001
    cd = x._effective_Cd(*states(v0), reverse=rev)  # noqa: SLF001

    def cd_at(v: dict[str, float]) -> float:
        return x._effective_Cd(*states(v), reverse=rev)  # noqa: SLF001

    row = x.residuals(*states(v0))[1][0]
    for key, step in (
        ("u.Pt", 1e-4),
        ("d.Pt", 1e-4),
        ("u.Tt", 1e-2),
        ("d.Tt", 1e-2),
        ("x.m_dot", 1e-8),
    ):
        hi, lo = copy.copy(v0), copy.copy(v0)
        hi[key] += step
        lo[key] -= step
        fd = (cd_at(hi) - cd_at(lo)) / (2.0 * step)
        # Compared as the change of Cd over 0.1 Pa, 1 K or the whole flow.
        size = {"u.Pt": 0.1, "d.Pt": 0.1, "u.Tt": 1.0, "d.Tt": 1.0, "x.m_dot": abs(m)}[key]
        assert abs(d.get(key, 0.0) - fd) * size < 1e-7 * cd, (key, d.get(key), fd)
        if key.endswith("Pt"):
            step, size = 1e-3 * abs(dpt), abs(dpt)  # m ~ sqrt(dPt)
            hi, lo = v0 | {key: v0[key] + step}, v0 | {key: v0[key] - step}
        f_hi, f_lo = (x.residuals(*states(v))[0][0] for v in (hi, lo))
        fd = (f_hi - f_lo) / (2.0 * step)
        assert abs(row.get(key, 0.0) - fd) * size < 1e-5 * abs(m), (key, row.get(key), fd)


def test_the_two_sides_differ_here() -> None:
    """The cases above have something to tell apart."""
    x = _resolved("ReaderHarrisGallagher", {}, "compressible")
    a = NetworkMixtureState(P=1e5, Pt=1e5, Tt=300.0, m_dot=2e-3, Y=_AIR)
    b = NetworkMixtureState(P=9.9e4, Pt=9.9e4, Tt=900.0, m_dot=2e-3, Y=_CO2)
    forward = x._effective_Cd(a, b)  # noqa: SLF001
    assert abs(x._effective_Cd(a, b, reverse=True) - forward) > 5e-3  # noqa: SLF001


def test_a_pipe_taken_away_leaves_no_beta_behind() -> None:
    """The approach pipe is found afresh on every resolve."""
    g = _net("ReaderHarrisGallagher", {}, "compressible", mirrored=True)
    x = g.elements["x"]
    x.resolve_topology(g)
    assert x.beta == pytest.approx(0.25)
    g._upstream_of_node["d"].remove("c2")  # noqa: SLF001
    x.resolve_topology(g)
    assert x.beta == 0.0
    assert x.upstream_diameter is None
    np.testing.assert_allclose(x.beta_reverse, 0.01 / 0.015)


def test_a_side_jet_drawing_from_a_chamber_reads_no_pipe() -> None:
    """Reversed, a side jet's hole draws from the chamber's static with no
    approach pipe (#1087): its Cd is the plenum one, not that of the pipe
    that drains the chamber."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("cool", Pt=1.0e5, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("feed", Pt=1.5e5, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("out", Pt=1.2e5, Tt=300.0, Y=_AIR))
    g.add_node(MomentumChamberNode("ch", area=np.pi * 0.01**2 / 4.0, main_inlet="main"))
    g.add_element(LosslessConnectionElement("main", "feed", "ch"))
    g.add_element(ChannelElement("p2", "ch", "out", length=0.05, diameter=0.01))
    g.add_element(OrificeElement("x", "cool", "ch", diameter=0.004))
    x = g.elements["x"]
    g.resolve_all_topology()
    assert x.beta_reverse == pytest.approx(0.4)
    assert x._orifice_geom_reverse.D == x._orifice_geom.D == 1.0  # noqa: SLF001


def test_the_range_flag_is_the_entry_pipes() -> None:
    """ISO 5167's range needs an approach pipe of 50 mm or more: the plate
    has one on the to-side only, so it is in range reversed, not forward."""
    flags = {}
    for hi, lo in ((1.05e5, 1.0e5), (1.0e5, 1.05e5)):
        g = FlowNetwork()
        g.add_node(PressureBoundary("a", Pt=hi, Tt=300.0, Y=_AIR))
        g.add_node(PressureBoundary("b", Pt=lo, Tt=300.0, Y=_AIR))
        g.add_node(PlenumNode("d"))
        g.add_element(OrificeElement("x", "a", "d", diameter=0.03))
        g.add_element(ChannelElement("c", "d", "b", length=0.5, diameter=0.06))
        r = _solve(g)
        flags[r["x.m_dot"] > 0.0] = r["x.Cd_in_range"]
    assert flags == {True: 0.0, False: 1.0}


@pytest.mark.parametrize("dpt", [-0.1, -0.02, 0.02, 0.1])
@pytest.mark.parametrize(("correlation", "kw"), _HOLES)
def test_the_reported_cd_is_the_rows_through_the_reversal(
    correlation: str, kw: dict, dpt: float
) -> None:
    """Inside the band the row blends the two directions' flows, each at its
    own Cd: the reported one is theirs by the same weight. From one side alone
    it was 2.6 to 19 % off and jumped at zero drive."""
    x = _resolved(correlation, kw, "compressible")
    m = 1e-4 if dpt > 0.0 else -1e-4
    a = NetworkMixtureState(P=1e5 + dpt, Pt=1e5 + dpt, Tt=300.0, m_dot=m, Y=_AIR)
    b = NetworkMixtureState(P=1e5, Pt=1e5, Tt=900.0, m_dot=m, Y=_CO2)
    group = x._hole_cd.diagnostics(a, b, None)  # noqa: SLF001
    w = x._hole_cd.flow_weight(a, b)[0]  # noqa: SLF001
    assert 0.0 < w < 1.0
    cd_f, cd_r = (x._effective_Cd(a, b, reverse=rev) for rev in (False, True))  # noqa: SLF001
    assert group["Cd"] == pytest.approx(w * cd_f + (1.0 - w) * cd_r, rel=1e-12)
    assert group["Cd_base"] == pytest.approx(group["Cd"], rel=1e-12)


def test_a_duct_fed_hole_without_its_crossflow_term_reads_the_entering_gas() -> None:
    """A liner whose gas side stands above its duct: the holes run backwards,
    on 1700 K gas. Cd at that gas's Reynolds number, 0.526; at the 600 K
    duct's it was 0.684. (0.540 until #1184: the gas that enters the duct
    brings no axial momentum, which leaves the holes less drive. 0.535 until
    #1640: it heats the duct's, whose acceleration takes more. 0.529 until
    #1671: the flat duct's own friction takes more too.)"""
    g = FlowNetwork()
    for nid, Pt, Tt in (
        ("cin", 100300.0, 600.0),
        ("cout", 99700.0, 600.0),
        ("gas", 1.004e5, 1.7e3),
    ):
        g.add_node(PressureBoundary(nid, Pt=Pt, Tt=Tt, Y=_AIR))
    d, t = 5e-4, 1e-3
    EffusionLiner(
        "ln",
        n_segments=2,
        length=0.03,
        width=0.03,
        duct_height=0.005,
        hole_diameter=d,
        wall_thickness=t,
        pitch_x=0.003,
        pitch_y=0.003,
        hole_cd=HoleCd(correlation="IdelchikThick", inlet_crossflow="none"),
    ).add_to(g, "cin", "cout", "gas")
    r = _solve(g)
    panel = g.elements["ln__p1"]
    m = r["ln__p1.m_dot"]
    assert m < 0.0
    mu = cb.transport_state(1700.0, 1.004e5, cb.species.dry_air()).mu
    Re = 4.0 * abs(m) / panel._hole_count() / (np.pi * d * mu)  # noqa: SLF001
    hole = cb.DischargeHoleGeometry(d=d, L=t, r=0.0)
    selector = cb.DischargeCdCorrelation.Idelchik1966Thick
    cd = cb.discharge_cd(selector, hole, cb.DischargeHoleState(Re=Re))
    assert r["ln__p1.Cd"] == pytest.approx(cd, rel=1e-6)
    assert r["ln__p1.Cd"] == pytest.approx(0.526, abs=2e-3)
