"""One loss relation for an orifice, whatever pipes stand before and behind it (#1556).

A plate between pipes charged ISO 5167-2's permanent loss, one that a plenum
feeds the whole head of its jet, though a pipe carried it on: 1.4 times
Idelchik's entrance loss at half the pipe's diameter, 5.8 times at the pipe's
own. Both are one expansion from the vena contracta (C++ orifice_loss_ratio).
"""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian

import combaero as cb
from combaero.network import (
    ChannelElement,
    FlowNetwork,
    LosslessConnectionElement,
    MassFlowBoundary,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)

D = 0.05
Y_AIR = list(cb.species.dry_air_mass())


def _net(
    bore: float,
    behind: float | None = D,
    before: float | None = None,
    correlation: str = "fixed",
    regime: str = "incompressible",
    dP: float = 5e3,
    chamber: bool = False,
    flowing: bool = False,
    **hole: float,
) -> FlowNetwork:
    """a -> (pipe ``before``, or ``flowing``: a small chamber) -> orifice x ->
    (pipe ``behind``) -> o."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=1e5 + dP, Tt=300.0, Y=Y_AIR))
    g.add_node(PressureBoundary("o", Pt=1e5, Tt=300.0, Y=Y_AIR))
    up = dn = None
    if before is not None:
        up = "q"
        g.add_node(PlenumNode("q"))
        g.add_element(ChannelElement("e", "a", "q", length=0.05, diameter=before, regime=regime))
    if flowing:
        up = "c"
        g.add_node(MomentumChamberNode("c", area=1.2e-3, regime=regime))
        g.add_element(LosslessConnectionElement("l", "a", "c"))
    if behind is not None:
        dn = "v"
        area = math.pi * behind**2 / 4.0
        g.add_node(
            MomentumChamberNode("v", area=area, regime=regime) if chamber else PlenumNode("v")
        )
        g.add_element(ChannelElement("t", "v", "o", length=0.05, diameter=behind, regime=regime))
    Cd = 0.6 if correlation == "fixed" else None
    x = OrificeElement(
        "x",
        up or "a",
        dn or "o",
        Cd=Cd,
        diameter=bore,
        correlation=correlation,
        regime=regime,
        **hole,
    )
    g.add_element(x)
    return g


def _solve(g: FlowNetwork) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(g).solve()
    assert r["__success__"], r["__message__"]
    return r


def _zeta(r: dict, d: float, p1: str, up: str) -> float:
    """The solved loss up -> v on the head of the hole's mean velocity."""
    rho = cb.density(300.0, r[p1], cb.species.dry_air())
    w = r["x.m_dot"] / (rho * math.pi * d * d / 4.0)
    return (r[f"{up}.Pt"] - r["v.Pt"]) / (0.5 * rho * w * w)


@pytest.mark.parametrize("beta", [0.3, 0.5, 0.7, 0.9, 0.99])
def test_a_plenum_fed_orifice_expands_into_its_pipe(beta: float) -> None:
    """(1 / C - f)^2 on the hole's head, f = F0/F2: Idelchik's Eq. 3-8 with
    his contraction (diagram 3-17). It was 1 / C^2."""
    r = _solve(_net(beta * D))
    f = beta**2
    assert _zeta(r, beta * D, "a.Pt", "a") == pytest.approx((1.0 / 0.6 - f) ** 2, rel=2e-4)
    assert r["x.pressure_recovery"] == 1.0
    assert r["x.loss_ratio"] == pytest.approx((1.0 - 0.6 * f) ** 2, rel=1e-12)


@pytest.mark.parametrize(("ld", "tau"), [(0.0, 1.35), (0.8, 0.42), (2.4, 0.0)])
@pytest.mark.parametrize("beta", [0.5, 0.8, 0.95])
def test_a_plenum_fed_hole_loses_idelchiks_entrance_loss(
    ld: float, tau: float, beta: float
) -> None:
    """Diagram 3-18, with its printed tau: 0.5 + (1 - f)^2 + tau (1 - f)
    + lam l/d on the hole's head. A 1 m pipe: Re above 1e6, the diagram's
    range. The wall Cd's own friction factor, 0.012 for his 0.02, and its tau
    table (within 0.06 of this column) set the bound."""
    d = beta * 1.0
    r = _solve(_net(d, behind=1.0, correlation="IdelchikThick", plate_thickness=ld * d))
    f = beta**2
    expected = 0.5 + (1.0 - f) ** 2 + tau * (1.0 - f) + 0.02 * ld
    assert _zeta(r, d, "a.Pt", "a") == pytest.approx(expected, abs=0.07)


@pytest.mark.parametrize("correlation", ["fixed", "IdelchikThick"])
def test_pipes_of_two_sizes_take_their_own_ratios(correlation: str) -> None:
    """Idelchik Eq. 4-18 / ISO's derivation with F1 and F2 apart. The approach
    pipe's ratio stood for both."""
    d, D1, D2 = 0.03, 0.04, 0.06
    r = _solve(_net(d, before=D1, behind=D2, correlation=correlation))
    C = r["x.Cd"] * r["x.Cd_pipe_ratio"]
    b1, f2 = (d / D1) ** 4, (d / D2) ** 2
    s = math.sqrt(1.0 - b1 * (1.0 - C * C))
    assert _zeta(r, d, "x.P_approach", "q") == pytest.approx((s / C - f2) ** 2, rel=3e-4)
    # Wider behind than before: a larger loss than between two of 40 mm.
    same = _solve(_net(d, before=D1, behind=D1, correlation=correlation))
    assert _zeta(r, d, "x.P_approach", "q") > 1.1 * _zeta(same, d, "x.P_approach", "q")


def test_as_the_approach_pipes_share_vanishes_the_loss_is_the_plenum_fed_ones() -> None:
    """A supply beside the approach pipe takes over the flow. The recovery
    used to fall to none with the pipe's share."""

    def flow(share: float) -> float:
        g = _net(0.03, before=D)
        m = 0.05
        g.add_node(MassFlowBoundary("s", m_dot=m * (1.0 - share), Tt=300.0, Y=Y_AIR))
        g.add_element(
            OrificeElement(
                "h",
                "s",
                "q",
                Cd=0.7,
                diameter=0.1,
                correlation="fixed",
                in_pipe=False,
                regime="incompressible",
            )
        )
        g.nodes["a"] = MassFlowBoundary("a", m_dot=m * share, Tt=300.0, Y=Y_AIR)
        r = _solve(g)
        return (r["q.Pt"] - r["v.Pt"]) * r["q.Pt"] / r["x.m_dot"] ** 2  # rho as P

    fed = _solve(_net(0.03, dP=1e3))
    plenum = (fed["a.Pt"] - fed["v.Pt"]) * fed["a.Pt"] / fed["x.m_dot"] ** 2
    assert flow(1e-3) == pytest.approx(plenum, rel=1e-3)
    assert flow(1.0) < 0.95 * plenum


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
def test_a_flowing_chamber_feeds_it_as_its_total_pressure_does(regime: str) -> None:
    """No pipe before: the jet is driven by the source's Pt, whatever static
    pressure the chamber holds. Incompressible the density is that static's,
    0.4 % here; the static as the drive is 5 to 6 % off."""
    r = _solve(_net(0.03, regime=regime, flowing=True))
    assert r["c.Pt"] - r["c.P"] > 500.0
    assert r["x.m_dot"] == pytest.approx(
        _solve(_net(0.03, regime=regime))["x.m_dot"], rel=1e-7 if regime == "compressible" else 5e-3
    )


def test_a_jet_with_no_pipe_behind_still_loses_its_head() -> None:
    r = _solve(_net(0.03, behind=None))
    rho = cb.density(300.0, 1.05e5, cb.species.dry_air())
    m = 0.6 * math.pi * 0.03**2 / 4.0 * math.sqrt(2.0 * rho * 5e3)
    assert r["x.m_dot"] == pytest.approx(m, rel=2e-4)
    assert r["x.pressure_recovery"] == 0.0


@pytest.mark.parametrize(("ld", "tau"), [(0.0, 1.35), (0.8, 0.42)])
@pytest.mark.parametrize("beta", [0.5, 0.85])
def test_a_hole_out_of_a_pipe_into_no_pipe(ld: float, tau: float, beta: float) -> None:
    """Idelchik Eq. 4-20 with F2 infinite: 0.5 (1 - n) + 1 + tau sqrt(1 - n)
    + lam l/d on the hole's head. The factor of the Cd supposed a pipe behind
    as well, up to 13 % less flow."""
    d = beta * 1.0
    g = _net(d, before=1.0, behind=None, correlation="IdelchikThick", plate_thickness=ld * d)
    r = _solve(g)
    n = beta**2
    expected = 0.5 * (1.0 - n) + 1.0 + tau * math.sqrt(1.0 - n) + 0.02 * ld
    rho = cb.density(300.0, r["x.P_approach"], cb.species.dry_air())
    w = r["x.m_dot"] / (rho * math.pi * d * d / 4.0)
    assert (r["q.Pt"] - 1e5) / (0.5 * rho * w * w) == pytest.approx(expected, abs=0.07)


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize(
    ("Cd", "bore", "dP"),
    [(0.6, 0.0499, 1.0), (0.7, 0.0499, 3.0), (0.8, 0.0495, 10.0), (0.85, 0.048, 3.0)],
)
def test_a_bore_near_the_pipes_size_solves_at_a_small_drop(
    Cd: float, bore: float, dP: float, regime: str
) -> None:
    """The orifice's own drop is a few tenths of a Pa, where the reversed form
    is blended in. It took |m| for a velocity of approach and ran away, 1.0
    kg/s for 0.002 at a drop of 0.1 Pa, so the row had no root."""
    g = _net(bore, regime=regime, dP=dP)
    g.elements["x"].Cd = Cd
    r = _solve(g)
    # A pipe alone passes no less.
    alone = FlowNetwork()
    alone.add_node(PressureBoundary("a", Pt=1e5 + dP, Tt=300.0, Y=Y_AIR))
    alone.add_node(PressureBoundary("o", Pt=1e5, Tt=300.0, Y=Y_AIR))
    alone.add_element(ChannelElement("t", "a", "o", length=0.05, diameter=D, regime=regime))
    assert 0.5 < r["x.m_dot"] / _solve(alone)["t.m_dot"] < 1.0


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize(
    ("before", "Cd", "bore", "dP"),
    [
        (None, 1.0, 0.0499, 1e3),
        (None, 1.0, 0.049, 3.0),
        (None, 0.98, 0.0499, 10.0),
        (0.06, 1.0, 0.0499, 100.0),
        (0.06, 0.98, 0.0499, 100.0),
    ],
)
def test_an_orifice_of_almost_no_loss_solves_from_the_cold_start(
    before: float | None, Cd: float, bore: float, dP: float, regime: str
) -> None:
    """Its start guess gave it a plenum-to-plenum share of the drop, of which
    it takes a thousandth (#1573)."""
    g = _net(bore, before=before, regime=regime, dP=dP)
    g.elements["x"].Cd = Cd
    assert _solve(g)["x.m_dot"] > 0.0


@pytest.mark.parametrize(("before", "behind"), [(None, D), (0.06, D), (D, None), (None, None)])
def test_the_start_guess_has_the_rows_loss(before: float | None, behind: float | None) -> None:
    """Of the flow the row passes in line: k (1 - beta^4) of the plenum's drop."""
    g = _net(0.03, before=before, behind=behind)
    r = _solve(g)
    x = g.elements["x"]
    up, dn = ("q" if before else "a"), ("v" if behind else "o")
    p1 = r["x.P_approach"] if before else r["a.Pt"]
    rho = cb.density(300.0, p1, cb.species.dry_air())
    drop = x._seed_resistance(rho, 1e5, 1.0) * r["x.m_dot"] ** 2
    assert drop == pytest.approx(r[f"{up}.Pt"] - r[f"{dn}.Pt"], rel=1e-3)
    # The compressible guess is its kernel's, near this at a small drop.
    args = (300.0, list(cb.species.dry_air()), Y_AIR)
    Pt = r[f"{up}.Pt"]
    assert x._seed_flow(Pt, Pt - 100.0, *args) == pytest.approx(
        math.sqrt(
            100.0 / x._seed_resistance(cb.density(300.0, Pt, cb.species.dry_air()), 1e5, 1.0)
        ),
        rel=5e-3,
    )


def test_a_growing_bore_meets_the_pipe_without_a_fall_in_flow() -> None:
    """At the pipe's own size the orifice is none (#788). What is left of its
    loss there is (1/C - 1)^2, 0.44 pipe heads at Cd 0.6: 0.5 is a sharp
    entrance's."""
    m = [_solve(_net(b * D))["x.m_dot"] for b in (0.8, 0.9, 0.97, 0.999, 1.0)]
    assert np.all(np.diff(m) > 0.0)


@pytest.mark.parametrize("chamber", [False, True], ids=["plenum", "chamber"])
@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize("correlation", ["fixed", "ReaderHarrisGallagher", "IdelchikThick"])
@pytest.mark.parametrize(
    "pipes", [((0.03, 1.0),), ((0.025, 1.0), (0.015, 1.0))], ids=["one", "two"]
)
def test_the_rows_partials_are_exact(
    pipes: tuple, correlation: str, regime: str, chamber: bool
) -> None:
    """A plenum-fed orifice into a node with a vent and one or two pipes: the
    share, the momentum and the energy its jet keeps all move with the flows."""
    g = _net(
        0.02,
        behind=0.03,
        correlation=correlation,
        regime=regime,
        dP=1e5,
        chamber=chamber,
        plate_thickness=0.01,
    )
    if len(pipes) == 2:
        g.elements["t"].diameter = pipes[0][0]
        g.add_element(
            ChannelElement("t2", "o", "v", length=0.05, diameter=pipes[1][0], regime=regime)
        )
    g.add_element(
        OrificeElement(
            "h", "v", "o", Cd=0.7, diameter=0.01, correlation="fixed", in_pipe=False, regime=regime
        )
    )
    s = NetworkSolver(g)
    s.network.resolve_all_topology()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s._build_x0()
    names = s.unknown_names
    row = next(i for i, (o, _) in enumerate(s._row_kinds(np.ones(len(names)))) if "x" in o)
    at = {
        "v.Pt": 1.8e5,
        "v.P": 1.785e5,
        "x.m_dot": 0.06,
        "h.m_dot": 0.02,
        "t.m_dot": 0.03,
        "t2.m_dot": -0.01,
    }
    x = np.array([at[n] for n in names])
    _, J = s._residuals_and_jacobian(x)
    J = np.asarray(J.toarray() if hasattr(J, "toarray") else J)[row]
    fd = fd_jacobian(s, x)[row]
    np.testing.assert_allclose(J * np.abs(x), fd * np.abs(x), atol=3e-7)
    assert J[names.index("t.m_dot")] != 0.0
