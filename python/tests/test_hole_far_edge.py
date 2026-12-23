"""A hole's Cd is set by the edge the flow enters by (HoleCd.far_edge).

edge_radius and bevel_depth describe the declared inlet. They used to serve
both directions, so a hole rounded on one side (r/d 0.2) kept Cd 0.88 with
the flow entering its sharp side, 48 % above that side's 0.60. ISO 5167-2
5.1.9 asks both edges of a plate metering both ways to meet the upstream
edge's rules; Hay & Lampard (1996) put a sharp hole's Cd down to the
separation at its inlet edge.
"""

from __future__ import annotations

import warnings
from typing import Any

import numpy as np
import pytest
from _jacobian_sweep import _dense

import combaero as cb
from combaero.network import (
    ChannelElement,
    FilmCoolingElement,
    FlowNetwork,
    HoleCd,
    ImpingementPlateElement,
    NetworkMixtureState,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)

_AIR = list(cb.mole_to_mass(cb.species.dry_air()))
_D = 0.01

# (correlation, its hole, the correlation of that hole with sharp edges:
# Idelchik's rounded and beveled diagrams carry no wall thickness, 4-18a does)
_EDGES = [
    ("IdelchikRounded", {"edge_radius": 0.002}, "IdelchikThick"),
    ("IdelchikRounded", {"edge_radius": 0.002, "plate_thickness": 0.02}, "IdelchikThick"),
    ("IdelchikBeveled", {"bevel_depth": 0.0015, "plate_thickness": 0.01}, "IdelchikThick"),
    ("McGreehanSchotsch", {"edge_radius": 0.002, "plate_thickness": 0.02}, "McGreehanSchotsch"),
]


def _net(
    correlation: str, edge: dict, far_edge: str, regime: str, pipes: bool, *, mirrored: bool
) -> FlowNetwork:
    """The flow runs from b (1.4 bar, 900 K) to a. Drawn a -> b (every
    element reversed), or mirrored."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=1.0e5, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("b", Pt=1.4e5, Tt=900.0, Y=_AIR))

    def ends(p: str, q: str) -> tuple[str, str]:
        return (q, p) if mirrored else (p, q)

    u, d = "a", "b"
    if pipes:
        g.add_node(PlenumNode("u"))
        g.add_node(PlenumNode("d"))
        g.add_element(ChannelElement("c1", *ends("a", "u"), length=0.5, diameter=0.015))
        g.add_element(ChannelElement("c2", *ends("d", "b"), length=0.5, diameter=0.04))
        u, d = "u", "d"
    spec = HoleCd(correlation=correlation, far_edge=far_edge)
    g.add_element(
        OrificeElement("x", *ends(u, d), diameter=_D, regime=regime, hole_cd=spec, **edge)
    )
    return g


def _solve(g: FlowNetwork) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60)
    assert r["__success__"], r["__message__"]
    return s, r


def _sharp(edge: dict) -> dict:
    return {k: (v if k == "plate_thickness" else 0.0) for k, v in edge.items()}


@pytest.mark.parametrize("pipes", [False, True])
@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize(("correlation", "edge", "sharp"), _EDGES)
def test_reversed_the_hole_is_the_one_its_far_edge_makes(
    correlation: str, edge: dict, sharp: str, regime: str, pipes: bool
) -> None:
    """Entered by a sharp far edge it is the sharp hole of the same depth
    drawn the other way, its expansion model included; by a far edge like the
    inlet's, itself. (A thin plate's Cd at any depth was 25 % low at l/d 2.)"""
    seen = {}
    for far_edge, corr, hole in (("sharp", sharp, _sharp(edge)), ("same", correlation, edge)):
        _, rev = _solve(_net(correlation, edge, far_edge, regime, pipes, mirrored=False))
        _, fwd = _solve(_net(corr, hole, "sharp", regime, pipes, mirrored=True))
        assert rev["x.m_dot"] < 0.0 < fwd["x.m_dot"]
        assert -rev["x.m_dot"] == pytest.approx(fwd["x.m_dot"], rel=1e-6)
        assert rev["x.Cd"] == pytest.approx(fwd["x.Cd"], rel=1e-6)
        assert rev.get("x.compressible_model") == fwd.get("x.compressible_model")
        assert rev["x.Cd_correlation"] == fwd["x.Cd_correlation"] == corr
        assert (rev["x.Cd_entry_reversed"], fwd["x.Cd_entry_reversed"]) == (1.0, 0.0)
        seen[far_edge] = rev["x.Cd"]
    assert seen["same"] != pytest.approx(seen["sharp"], rel=0.02)


@pytest.mark.parametrize("pipes", [False, True])
@pytest.mark.parametrize("dpt", [-3e4, -30.0, -0.1, -0.02, 0.02, 0.1, 30.0, 3e4])
@pytest.mark.parametrize(("correlation", "edge", "sharp"), _EDGES)
def test_the_row_is_exact_through_the_reversal(
    correlation: str, edge: dict, sharp: str, dpt: float, pipes: bool
) -> None:
    """The two directions differ in Cd, entry pipe and expansion model. The
    reversed one, Jobson's, is not linear in Cd: without pipes the row's own
    Cd(Re) solve has to know (#854);
    McGreehan-Schotsch's Cd moves with Re at the largest drive."""
    g = _net(correlation, edge, "sharp", "compressible", pipes, mirrored=False)
    x = g.elements["x"]
    NetworkSolver(g)._build_x0()  # noqa: SLF001
    u, d_ = ("u", "d") if pipes else ("a", "b")
    v0 = {"u.Pt": 1e5 + dpt, "u.P": 1e5 + dpt, "u.Tt": 300.0}
    v0 |= {"d.Pt": 1e5, "d.P": 1e5, "d.Tt": 900.0, "x.m_dot": np.sign(dpt) * 5e-4}

    def row(v: dict[str, float]) -> tuple[float, dict[str, float]]:
        a = NetworkMixtureState(P=v["u.P"], Pt=v["u.Pt"], Tt=v["u.Tt"], m_dot=v["x.m_dot"], Y=_AIR)
        b = NetworkMixtureState(P=v["d.P"], Pt=v["d.Pt"], Tt=v["d.Tt"], m_dot=v["x.m_dot"], Y=_AIR)
        res, jac = x.residuals(a, b)
        names = {f"{u}.": "u.", f"{d_}.": "d."}
        return res[0], {names.get(k[:2], k[:2]) + k[2:]: c for k, c in jac[0].items()}

    _, d = row(v0)
    # The row is m - m*(x), and m* does not depend on the iterate's m.
    other = {**v0, "x.m_dot": 20.0 * v0["x.m_dot"]}
    m_star = [v["x.m_dot"] - row(v)[0] for v in (v0, other)]
    assert m_star[0] == pytest.approx(m_star[1], rel=1e-9)
    # The flow's size at this drive; pressures as the change over the drive.
    m = abs(v0["x.m_dot"] - row(v0)[0]) + 1e-9
    steps = {"u.Pt": 1e-4, "d.Pt": 1e-4, "u.P": 1e-4, "d.P": 1e-4, "u.Tt": 1e-2, "d.Tt": 1e-2}
    for key, step in steps.items():
        step *= max(1.0, abs(dpt)) if key.endswith(("P", "Pt")) else 1.0
        hi, lo = dict(v0), dict(v0)
        hi[key] += step
        lo[key] -= step
        fd = (row(hi)[0] - row(lo)[0]) / (2.0 * step)
        size = abs(dpt) if key.endswith(("P", "Pt")) else 1.0
        assert abs(d.get(key, 0.0) - fd) * size < 1e-5 * m, (key, d.get(key, 0.0), fd)


def test_a_sharp_hole_takes_no_notice() -> None:
    """The option has nothing to say on a sharp-edged hole, or forward."""
    flows = {}
    for far_edge in ("sharp", "same"):
        for name, edge in (("sharp hole", {}), ("rounded, forward", {"edge_radius": 0.002})):
            mirrored = name != "sharp hole"
            args = ("McGreehanSchotsch", {"plate_thickness": 0.01, **edge}, far_edge)
            _, r = _solve(_net(*args, "compressible", False, mirrored=mirrored))
            flows.setdefault(name, []).append(r["x.m_dot"])
    for name, (a, b) in flows.items():
        assert a == b, name


@pytest.mark.parametrize(
    ("correlation", "hole"),
    [
        ("ReaderHarrisGallagher", {"bevel_depth": 0.002}),
        ("IdelchikThick", {"edge_radius": 0.001, "plate_thickness": 0.02}),
        ("Lichtarowicz", {"edge_radius": 0.001, "plate_thickness": 0.03}),
        ("McGreehanSchotsch", {"bevel_depth": 0.001, "plate_thickness": 0.02}),
    ],
)
def test_an_edge_the_correlation_does_not_read_changes_nothing(
    correlation: str, hole: dict
) -> None:
    """Nor does it switch the reversed expansion model alone: a beveled
    Reader-Harris/Gallagher plate passed 24 % more in reverse at 2 bar."""
    x = {}
    for mirrored in (False, True):
        _, r = _solve(_net(correlation, hole, "sharp", "compressible", False, mirrored=mirrored))
        x[mirrored] = (abs(r["x.m_dot"]), r["x.Cd"], r.get("x.compressible_model"))
    assert x[False][:2] == pytest.approx(x[True][:2], rel=1e-9)
    assert x[False][2] == x[True][2]


def _fixed(hi: float, lo: float, **cd: Any) -> tuple[NetworkSolver, dict]:
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=hi, Tt=300.0, Y=_AIR))
    g.add_node(PlenumNode("p"))
    g.add_node(PressureBoundary("b", Pt=lo, Tt=300.0, Y=_AIR))
    spec = HoleCd(correlation="fixed", **cd)
    g.add_element(OrificeElement("x", "a", "p", diameter=_D, hole_cd=spec))
    g.add_element(OrificeElement("y", "p", "b", diameter=0.05, correlation="fixed", Cd=0.8))
    return _solve(g)


def test_a_fixed_cd_can_have_a_reversed_value() -> None:
    _, fwd = _fixed(1.1e5, 1.0e5, Cd=0.8, Cd_reverse=0.6)
    s, rev = _fixed(1.0e5, 1.1e5, Cd=0.8, Cd_reverse=0.6)
    _, one = _fixed(1.0e5, 1.1e5, Cd=0.6)
    _, both = _fixed(1.0e5, 1.1e5, Cd=0.8)
    assert fwd["x.Cd"] == 0.8 == both["x.Cd"]
    assert rev["x.Cd"] == 0.6
    assert rev["x.m_dot"] == pytest.approx(one["x.m_dot"], rel=1e-9)
    x = np.array(rev["__x_solution__"], dtype=float)
    _, J = s._residuals_and_jacobian(x)  # noqa: SLF001
    J = _dense(J)
    for j in range(len(x)):
        h = 1e-6 * max(abs(x[j]), 1e-6)
        hi, lo = x.copy(), x.copy()
        hi[j] += h
        lo[j] -= h
        fd = (np.asarray(s._residuals(hi)) - np.asarray(s._residuals(lo))) / (2.0 * h)  # noqa: SLF001
        assert np.max(np.abs(fd - J[:, j])) * abs(x[j]) < 1e-5 * np.max(np.abs(J) @ np.abs(x))


def test_a_film_hole_ingesting_enters_by_its_far_edge() -> None:
    """The plates take their edge through the same chain."""
    cd = {}
    for far_edge in ("sharp", "same"):
        g = FlowNetwork()
        g.add_node(PressureBoundary("cool", Pt=1.0e5, Tt=600.0, Y=_AIR))
        g.add_node(PressureBoundary("gas", Pt=1.1e5, Tt=600.0, Y=_AIR))
        spec = HoleCd(correlation="McGreehanSchotsch", far_edge=far_edge)
        g.add_element(
            FilmCoolingElement(
                "h",
                "cool",
                "gas",
                hole_diameter=1e-3,
                holes_per_row=10,
                lateral_pitch=3e-3,
                wall_thickness=3e-3,
                angle_deg=90.0,
                edge_radius=2e-4,
                hole_cd=spec,
            )
        )
        _, r = _solve(g)
        assert r["h.m_dot"] < 0.0
        cd[far_edge] = r["h.Cd"]
    assert cd["same"] > 1.1 * cd["sharp"]


@pytest.mark.parametrize("angle", [30.0, 90.0])
def test_an_inclined_rounded_hole_reversed_is_the_inclined_sharp_one(angle: float) -> None:
    """The sharp hole takes Idelchik's inclined-inlet term (3-2) by default,
    which his rounded diagram does not compose with: left off, the reversed
    30 deg hole passed 9.7 % too much."""
    out = []
    for corr, r_edge, up, down in (
        ("IdelchikRounded", 2e-4, "gas", "cool"),
        ("IdelchikThick", 0.0, "cool", "gas"),
    ):
        g = FlowNetwork()
        for nid in ("cool", "gas"):
            Pt = 1.1e5 if nid == up else 1.0e5
            g.add_node(PressureBoundary(nid, Pt=Pt, Tt=600.0, Y=_AIR))
        g.add_element(
            FilmCoolingElement(
                "h",
                "cool",
                "gas",
                hole_diameter=1e-3,
                holes_per_row=10,
                lateral_pitch=3e-3,
                wall_thickness=1.5e-3,
                angle_deg=angle,
                edge_radius=r_edge,
                hole_cd=HoleCd(correlation=corr),
            )
        )
        _, r = _solve(g)
        keys = ("Cd", "Cd_correlation", "Cd_inclination_model", "Cd_inclination_dzeta")
        out.append((abs(r["h.m_dot"]), *(r[f"h.{k}"] for k in keys)))
        assert (r["h.m_dot"] < 0.0) == (up == "gas"), down
    rev, fwd = out
    assert rev[:2] == pytest.approx(fwd[:2], rel=1e-9)
    assert rev[2:] == fwd[2:]
    assert (rev[4] > 0.0) == (angle < 90.0)


def test_the_refusals() -> None:
    with pytest.raises(ValueError, match="far_edge 'round' is not one of"):
        HoleCd(far_edge="round")
    for bad in (float("nan"), 0.0, -0.5):
        with pytest.raises(ValueError, match="Cd_reverse=.* must be a positive finite number"):
            HoleCd(correlation="fixed", Cd=0.8, Cd_reverse=bad)
    with pytest.raises(ValueError, match="goes with 'fixed' only"):
        HoleCd(correlation="IdelchikThick", Cd_reverse=0.6)
    # The element's default correlation is no 'fixed' either.
    with pytest.raises(ValueError, match="goes with 'fixed' only"):
        OrificeElement("x", "a", "b", diameter=_D, hole_cd=HoleCd(Cd_reverse=0.6))
    # An impingement row's default jet law keeps one base Cd both ways.
    for law, refused in (("auto", True), ("none", False)):
        spec = HoleCd(correlation="fixed", Cd=0.8, Cd_reverse=0.6, exit_crossflow=law)
        row = ImpingementPlateElement(
            "i",
            "a",
            "b",
            d_jet=2e-3,
            xn_d=5.0,
            yn_d=4.0,
            z_d=2.0,
            span=0.06,
            plate_thickness=2e-3,
            hole_cd=spec,
        )
        if refused:
            with pytest.raises(ValueError, match=r"Switch the term off \(exit_crossflow='none'\)"):
                row._hole_cd.validate()  # noqa: SLF001
        else:
            row._hole_cd.validate()  # noqa: SLF001
    # A duct-fed panel's term is the inlet one: the message names that switch.
    row._hole_cd.supply_duct = True  # noqa: SLF001
    with pytest.raises(ValueError, match=r"Switch the term off \(inlet_crossflow='none'\)"):
        row._hole_cd.validate()  # noqa: SLF001
