"""An orifice's velocity of approach is what its pipes' own flows bring (#1530).

beta was d / D of the one channel drawn into the upstream node. Drawn the
other way round, the same pipe set none (10 % less flow); a pipe that brought
a hundredth of the flow set all of it (up to 17 % more). Now each pipe at the
node brings its share of the orifice's flow, s_i, at the velocity it has:

    beta_eff^4 = sum_i s_i^3 beta_i^4,

Idelchik's (1966) kinetic-energy coefficient, Eq. 1-25 and 1-30, of an
approach made of streams (combaero/network/orifice_approach.py).
"""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian

import combaero as cb
from combaero import _solver_tools
from combaero.network import (
    ChannelElement,
    FlowNetwork,
    LosslessConnectionElement,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)
from combaero.network.orifice_approach import OWN_FLOW_AT_ITERATE, ApproachSide

Y_AIR = list(cb.species.dry_air_mass())
CORRELATIONS = ["fixed", "ReaderHarrisGallagher", "IdelchikThick"]


def _orifice(eid: str, a: str, b: str, d: float, corr: str = "fixed", **kw) -> OrificeElement:
    return OrificeElement(
        eid,
        a,
        b,
        Cd=0.7 if corr == "fixed" else None,
        diameter=d,
        correlation=corr,
        plate_thickness=0.02,
        **kw,
    )


def _pipe(eid: str, a: str, b: str, D: float = 0.03, flip: bool = False) -> ChannelElement:
    ends = (b, a) if flip else (a, b)
    return ChannelElement(eid, *ends, length=1.5, diameter=D, regime="incompressible")


def _boundaries(**Pt_Tt: tuple[float, float]) -> FlowNetwork:
    g = FlowNetwork()
    for nid, (Pt, Tt) in Pt_Tt.items():
        g.add_node(PressureBoundary(nid, Pt=Pt, Tt=Tt, Y=Y_AIR))
    return g


def _solve(g: FlowNetwork) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(g).solve()
    assert r["__success__"], r["__message__"]
    return r


def _fed(
    flip: bool,
    corr: str = "fixed",
    regime: str = "compressible",
    tail: bool = False,
    reverse_x: bool = False,
    feed_d: float = 0.004,
    x_d: float = 0.02,
) -> FlowNetwork:
    """The issue's network: a pipe ``e`` and a small cold jet ``s`` feed the
    orifice ``x``; ``tail``: into a pipe that recovers the jet."""
    g = _boundaries(a=(2e5, 500.0), z=(2e5, 300.0), o=(1.8e5, 300.0))
    g.add_node(PlenumNode("q"))
    g.add_element(_pipe("e", "a", "q", flip=flip))
    g.add_element(_orifice("s", "z", "q", feed_d, regime=regime))
    end = "o"
    if tail:
        end = "d"
        g.add_node(MomentumChamberNode("d", area=math.pi * 0.02**2, regime=regime))
        g.add_element(_pipe("t", "d", "o", D=0.04, flip=reverse_x))
    ends = (end, "q") if reverse_x else ("q", end)
    g.add_element(_orifice("x", *ends, x_d, corr, regime=regime))
    return g


@pytest.mark.parametrize("tail", [False, True], ids=["to_boundary", "recovering"])
@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize("corr", CORRELATIONS)
def test_the_drawing_of_the_pipe_and_the_orifice_does_not_matter(
    corr: str, regime: str, tail: bool
) -> None:
    ref = _solve(_fed(False, corr, regime, tail))
    assert ref["x.beta_flow"] > 0.6  # the pipe brings nearly all of it
    # The fourth drawing, into q three times, is refused: nothing leaves q.
    for flip, reverse_x in ((True, False), (True, True)):
        r = _solve(_fed(flip, corr, regime, tail, reverse_x))
        assert abs(r["x.m_dot"]) == pytest.approx(ref["x.m_dot"], rel=1e-7), (flip, reverse_x)
        assert r["x.beta_flow"] == pytest.approx(ref["x.beta_flow"], rel=1e-7)


@pytest.mark.parametrize("corr", CORRELATIONS)
@pytest.mark.parametrize("flip", [False, True])
def test_a_branch_that_leaves_brings_no_approach(flip: bool, corr: str) -> None:
    """A parallel pipe out of the node, whichever way it is drawn: the orifice
    passes what it does without one. At d / D 0.8 the pipe is past Jobson's
    range too: counted, it switched a correlated hole to the nozzle, 14 % low."""

    def net(branch: bool) -> FlowNetwork:
        g = _boundaries(a=(2e5, 500.0), o=(1.2e5, 300.0))
        g.add_node(PlenumNode("q"))
        g.add_element(_orifice("feed", "a", "q", 0.2, in_pipe=False))
        if branch:
            g.add_node(PressureBoundary("z", Pt=1.95e5, Tt=300.0, Y=Y_AIR))
            g.add_element(_pipe("e", "q", "z", flip=flip))
        g.add_element(_orifice("x", "q", "o", 0.024, corr))
        return g

    r, plain = _solve(net(True)), _solve(net(False))
    assert abs(r["e.m_dot"]) > 0.05
    assert r["x.beta_flow"] == 0.0 and r["x.E"] == 1.0
    # The feed's own small loss moves q a little; the orifice's law does not.
    assert r["x.m_dot"] / r["q.Pt"] == pytest.approx(plain["x.m_dot"] / plain["q.Pt"], rel=1e-3)


@pytest.mark.parametrize("feed_d", [0.004, 0.012, 0.02])
def test_the_loss_counts_the_kinetic_energy_the_streams_arrive_with(feed_d: float) -> None:
    """dPt = (1/C^2 - 1)(q_hole - KE1) to the jet's static, KE1 the mass
    average of rho u^2 / 2 over the pipe's stream and the one from rest,
    computed here from the solved flows alone (incompressible)."""
    r = _solve(_fed(False, regime="incompressible", feed_d=feed_d))
    m, m_pipe = r["x.m_dot"], r["e.m_dot"]
    share = m_pipe / m
    assert 0.2 < share < 0.99
    A_hole, A_pipe = math.pi * 0.02**2 / 4, math.pi * 0.03**2 / 4
    u_pipe_rho = m_pipe / A_pipe
    # rho at the approach's static, which the drive is measured from.
    p1 = r["x.P_approach"]
    rho = cb.density(r["q.Tt"], p1, r["q.X"]) if "q.X" in r else p1 / (287.0 * r["q.Tt"])
    KE1 = share * u_pipe_rho**2 / (2.0 * rho)
    q_hole = (m / A_hole) ** 2 / (2.0 * rho)
    dPt = r["q.Pt"] - 1.8e5 - q_hole  # to the hole's own velocity head
    assert dPt == pytest.approx((1.0 / 0.7**2 - 1.0) * (q_hole - KE1), rel=2e-3)


@pytest.mark.parametrize("feed_d", [0.012, 0.02])
def test_a_metering_cd_reads_the_pipe_of_that_ratio(feed_d: float) -> None:
    """Its beta and Re_D are those of D = d / beta_eff, not the drawn pipe's."""
    g = _fed(False, "ReaderHarrisGallagher", "incompressible", feed_d=feed_d)
    r = _solve(g)
    geom = cb.OrificeGeometry()
    geom.d, geom.D, geom.tap = 0.02, 0.02 / r["x.beta_flow"], cb.OrificeTap.D_D2
    assert geom.D > 0.032  # the pipe is 0.03
    mu = cb.transport_state(r["q.Tt"], r["q.Pt"], cb.mass_to_mole(Y_AIR)).mu
    Re_D = 4.0 * r["x.m_dot"] / (math.pi * geom.D * mu)
    rhg = cb.MeteringCdCorrelation.ReaderHarrisGallagher
    assert r["x.Cd"] == pytest.approx(cb.metering_cd_and_dRe(rhg, geom, Re_D)[0], rel=1e-9)
    geom.D = 0.03
    assert abs(r["x.Cd"] / cb.metering_cd_and_dRe(rhg, geom, Re_D)[0] - 1.0) > 1e-3


def test_the_share_and_its_partials() -> None:
    """beta_eff over the three cases of the share, and every partial against
    central differences: pipes that bring part of it beside a feed from rest,
    all of it with a branch, and pipes alone at an unbalanced iterate."""

    class _P:
        def __init__(self, i: str, D: float, to: str) -> None:
            self.id, self.diameter, self.to_node = i, D, to

    d = 0.02
    pipes = [_P("a", 0.03, "q"), _P("b", 0.04, "other")]  # b is drawn out of q
    for unlisted in (True, False):
        side = ApproachSide("x", "q", d, pipes, False, unlisted=unlisted)
        for fa, fb, m in ((0.02, -0.01, 0.05), (0.04, -0.03, 0.05), (0.02, 0.01, -0.05)):
            fl = {"a": fa, "b": fb, "x": m}
            st = side.at(fl)
            S = fa + max(-fb, 0.0)
            phi = S / (abs(m) + max(fb, 0.0))  # over all that leaves
            tot = 1.0 if phi >= 1.0 else phi if unlisted else phi * (2.0 - phi)
            s = [tot * fa / S, tot * max(-fb, 0.0) / S]
            assert st.share == pytest.approx(tot, rel=1e-14)
            want = (s[0] ** 3 * (d / 0.03) ** 4 + s[1] ** 3 * (d / 0.04) ** 4) ** 0.25
            assert st.beta == pytest.approx(want, rel=1e-14)
            assert pytest.approx(d / want, rel=1e-14) == st.D
            for name in ("a", "b", "x"):
                up, dn = (
                    side.at({k: v + (h if k == name else 0.0) for k, v in fl.items()})
                    for h in (1e-7, -1e-7)
                )
                key = OWN_FLOW_AT_ITERATE if name == "x" else f"{name}.m_dot"
                assert st.dbeta.get(key, 0.0) == pytest.approx(
                    (up.beta - dn.beta) / 2e-7, rel=1e-6, abs=1e-6
                ), (unlisted, name)
                assert st.dshare.get(key, 0.0) == pytest.approx(
                    (up.share - dn.share) / 2e-7, rel=1e-6, abs=1e-6
                ), (unlisted, name)
    assert side.at({"a": -0.1, "b": 0.1, "x": 0.05}).beta == 0.0


def test_pipes_alone_leave_no_corner_at_their_solution() -> None:
    """Two pipes meeting at an orifice bring all of its flow at every root;
    the one-sided slopes of beta in its own flow agree there."""

    class _P:
        def __init__(self, i: str) -> None:
            self.id, self.diameter, self.to_node = i, 0.03, "q"

    side = ApproachSide("x", "q", 0.02, [_P("a"), _P("b")], in_line=False)
    fl, h = {"a": 0.03, "b": 0.02}, 1e-6
    b0 = side.at({**fl, "x": 0.05}).beta
    assert side.at({**fl, "x": 0.05 - h}).beta == b0
    assert abs(side.at({**fl, "x": 0.05 + h}).beta - b0) / h < 1e-3  # of order h, not of order 1


@pytest.mark.parametrize("fwd", [True, False], ids=["forward", "reversed"])
@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize("corr", CORRELATIONS)
def test_the_rows_partials_are_exact(corr: str, regime: str, fwd: bool) -> None:
    """The whole orifice row against central differences, where the pipe brings
    part of the flow, all of it, and none; into a pipe that recovers the jet
    behind a momentum chamber (its Pt and P both read)."""
    s = NetworkSolver(_fed(True, corr, regime, tail=True, reverse_x=not fwd))
    s.network.resolve_all_topology()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s._build_x0()
    names = s.unknown_names
    row = next(i for i, (owner, _) in enumerate(s._row_kinds(np.ones(len(names)))) if "x" in owner)
    base = {"q.Pt": 1.95e5, "q.P": 1.95e5, "d.Pt": 1.86e5, "d.P": 1.853e5}
    base |= {"s.m_dot": 0.02, "t.m_dot": 0.06, "x.m_dot": 0.06 if fwd else -0.06}
    for m_e in (-0.04, -0.09, 0.03):  # drawn out of q: it brings 0.04, 0.09, none
        x = np.array([{**base, "e.m_dot": m_e}[n] for n in names])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            _, J = s._residuals_and_jacobian(x)
            fd = fd_jacobian(s, x)[row]
        J = np.asarray(J.toarray() if hasattr(J, "toarray") else J)[row]
        np.testing.assert_allclose(J * np.abs(x), fd * np.abs(x), atol=2e-7, err_msg=str(m_e))


@pytest.mark.parametrize("corr", CORRELATIONS)
def test_the_flow_meets_the_plenum_fed_one_as_the_pipe_runs_dry(corr: str) -> None:
    """No step where the pipe's flow passes zero, a recovering pipe beyond
    included: there the far node's Pt hands over to its static."""
    s = NetworkSolver(_fed(True, corr, tail=True))
    s.network.resolve_all_topology()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s._build_x0()
    names = s.unknown_names
    row = next(i for i, (owner, _) in enumerate(s._row_kinds(np.ones(len(names)))) if "x" in owner)
    base = {"q.Pt": 1.95e5, "q.P": 1.95e5, "d.Pt": 1.86e5, "d.P": 1.853e5}
    base |= {"s.m_dot": 0.06, "t.m_dot": 0.06, "x.m_dot": 0.06}

    def res(m_e: float) -> float:
        x = np.array([{**base, "e.m_dot": m_e}[n] for n in names])
        return float(s._residuals_and_jacobian(x)[0][row])

    dry = res(1e-3)
    assert res(0.0) == dry
    # The far node's head is the largest part: 700 Pa on a 9.7 kPa drive.
    assert res(-1e-7) == pytest.approx(dry, abs=1e-7)
    assert abs(res(-0.06) - dry) > 1e-3


@pytest.mark.parametrize("m_e", [0.0, 0.02, 0.05, 0.08])
def test_a_pipe_past_jobsons_range_brings_the_nozzle_in_by_its_weight(m_e: float) -> None:
    """d / D 0.8: the row is Jobson's where the pipe brings nothing, the
    nozzle's where it brings it all, and s^3 of the way between."""
    m_s = max(0.06 - m_e, 0.0)  # the other feed makes up the rest

    def flow(model: str | None) -> tuple[float, np.ndarray, np.ndarray, float]:
        g = _boundaries(a=(2e5, 500.0), z=(2e5, 300.0), o=(1.2e5, 300.0))
        g.add_node(PlenumNode("q"))
        g.add_element(_pipe("e", "a", "q"))
        g.add_element(_orifice("s", "z", "q", 0.012))
        kw = {} if model is None else {"compressible_model": model}
        g.add_element(_orifice("x", "q", "o", 0.024, "ReaderHarrisGallagher", **kw))
        s = NetworkSolver(g)
        s.network.resolve_all_topology()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s._build_x0()
        names = s.unknown_names
        at = {"q.Pt": 1.9e5, "q.P": 1.9e5, "e.m_dot": m_e, "s.m_dot": m_s, "x.m_dot": 0.06}
        x = np.array([at[n] for n in names])
        row = next(i for i, (o, _) in enumerate(s._row_kinds(x)) if "x" in o)
        F, J = s._residuals_and_jacobian(x)
        J = np.asarray(J.toarray() if hasattr(J, "toarray") else J)[row]
        fd = J if m_e == 0.0 else fd_jacobian(s, x)[row]  # one-sided in e there
        el = s.network.elements["x"]
        approach = el._approach_along(True, {"e": m_e, "s": m_s, "x": 0.06})  # noqa: SLF001
        w = el._nozzle_weight(True, approach)  # noqa: SLF001
        return 0.06 - float(F[row]), J * np.abs(x), fd * np.abs(x), w

    m, J, fd, w = flow(None)
    (m_j, *_, w_j), (m_n, *_, w_n) = flow("jobson1955"), flow("nozzle")
    assert w == pytest.approx(min(m_e / 0.06, 1.0) ** 3, rel=1e-14)
    assert w_j == w_n == 0.0  # an explicit choice always wins
    np.testing.assert_allclose(J, fd, atol=2e-7)
    if w in (0.0, 1.0):
        assert m == (m_n if w else m_j)
        assert abs(m_n / m_j - 1.0) > 0.02
    else:
        assert m_n < m < m_j


def _merge(pa: float, flip: bool = False, feed_d: float = 0.012) -> FlowNetwork:
    """The issue's shared node feeding a side jet into a merge chamber."""
    g = _boundaries(a=(pa, 500.0), w=(2.3e5, 400.0), o=(1.8e5, 300.0))
    g.add_node(PlenumNode("q"))
    g.add_node(PlenumNode("m"))
    g.add_node(MomentumChamberNode("d", area=math.pi * 0.02**2, main_inlet="mi"))
    g.add_element(_pipe("e", "a", "q", flip=flip))
    if feed_d > 0.0:
        g.add_node(PressureBoundary("z", Pt=pa, Tt=300.0, Y=Y_AIR))
        g.add_element(_orifice("s", "z", "q", feed_d))
    g.add_element(_orifice("x", "q", "d", 0.02))
    g.add_element(_orifice("fm", "w", "m", 0.03))
    g.add_element(LosslessConnectionElement("mi", "m", "d"))
    g.add_element(ChannelElement("t", "d", "o", length=1.0, diameter=0.04, regime="incompressible"))
    return g


@pytest.mark.parametrize("pa", [1.84e5, 1.86e5, 1.895e5, 1.92e5, 2.0e5])
def test_a_side_jet_drives_to_the_static_whatever_feeds_it(pa: float) -> None:
    """Out of a pipe alone, beside a 10 micron leak, or with a second feed
    (#1544). Exempt between pipes, it drew gas back at 1.86e5 Pa where it now
    blows, and with the exemption at a shared node the solves around 1.895e5
    ended in a second-law refusal."""
    alone = _solve(_merge(pa, feed_d=0.0))
    assert alone["x.pressure_recovery"] == 0.0
    assert alone["x.m_dot"] > 0.0 and alone["q.Pt"] > alone["d.P"]
    leak = _solve(_merge(pa, feed_d=1e-5))
    assert leak["x.m_dot"] == pytest.approx(alone["x.m_dot"], rel=1e-4)
    r = [_solve(_merge(pa, flip)) for flip in (False, True)]
    assert r[1]["x.m_dot"] == pytest.approx(r[0]["x.m_dot"], rel=1e-6)


def test_a_recovering_row_does_not_jump_with_the_pipes_flow() -> None:
    """Pt barely above a far chamber of large dynamic head: with the share
    inside the element's own solve the flow fell from 0.0125 to 0.0029 kg/s at
    one value of the pipe's. It is steep there, and continuous: the largest
    step shrinks with the spacing."""
    s = NetworkSolver(_fed(False, tail=True))
    s.network.resolve_all_topology()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s._build_x0()
    names = s.unknown_names
    row = next(i for i, (owner, _) in enumerate(s._row_kinds(np.ones(len(names)))) if "x" in owner)
    at = {"q.Pt": 1.86e5 + 20.0, "q.P": 1.86e5 + 20.0, "d.Pt": 1.86e5, "d.P": 1.84e5}
    at |= {"s.m_dot": 0.0, "t.m_dot": 0.02}

    def m_star(m_e: float, m_x: float) -> float:
        x = np.array([{**at, "e.m_dot": m_e, "x.m_dot": m_x}[n] for n in names])
        return m_x - float(s._residuals_and_jacobian(x)[0][row])

    for m_x in (0.003, 0.013):
        coarse, fine = (
            max(abs(np.diff([m_star(m_e, m_x) for m_e in np.linspace(0.0, 0.02, n)])))
            for n in (101, 801)
        )
        assert coarse < 4e-3
        assert fine < 0.5 * coarse


def test_a_dead_end_or_a_closed_plate_leaves_the_pipe_in_line() -> None:
    """Neither carries flow at any root, so the pipe still carries the
    orifice's: the exact in-line path, no flow read."""
    g = _boundaries(a=(2e5, 500.0), o=(1.8e5, 300.0))
    for nid in ("q", "blind", "far"):
        g.add_node(PlenumNode(nid))
    g.add_element(_pipe("e", "a", "q", flip=True))
    g.add_element(_pipe("stub", "q", "blind"))
    g.add_element(_orifice("shut", "q", "far", 0.0))
    g.add_element(_orifice("more", "far", "o", 0.01))
    g.add_element(_orifice("x", "q", "o", 0.02))
    g.resolve_all_topology()
    x = g.elements["x"]
    assert x.network_flow_inputs() == []
    assert x._approach_along(True, None).beta == pytest.approx(2.0 / 3.0)  # noqa: SLF001
    assert g.elements["x"].upstream_diameter == 0.03


def test_the_flows_are_asked_for() -> None:
    g = _fed(False)
    g.resolve_all_topology()
    x = g.elements["x"]
    assert x.network_flow_inputs() == [("e", "q"), ("x", "q"), ("s", "q")]
    with pytest.raises(ValueError, match="follows the flows of"):
        x._approach_along(True, None)  # noqa: SLF001


@pytest.mark.parametrize("model", ["incompressible", "compressible", "jobson", "iso5167"])
def test_the_flow_kernels_partial_in_beta(model: str) -> None:
    """d(m)/d(beta) at fixed pressures, sub- and supercritical, and below the
    zero-drive floor."""
    name = "orifice" if model == "incompressible" else f"orifice_{model}"
    kernel = getattr(_solver_tools, f"{name}_residuals_and_jacobian")
    Pt, p1, h = 2.0e5, 1.98e5, 1e-5
    for b in (0.3, 0.6, 0.74):
        for p2 in (1.9e5, 1.6e5, 0.9e5, p1 - 5e-4):

            def m(beta: float, p2: float = p2):
                return kernel(0.0, Pt, p1, 500.0, Y_AIR, p2, 0.62, 1e-3, beta)

            fd = (m(b + h).m_dot_calc - m(b - h).m_dot_calc) / (2 * h)
            assert m(b).d_mdot_dbeta == pytest.approx(fd, rel=1e-6, abs=1e-9), (b, p2)
    assert kernel(0.0, Pt, p1, 500.0, Y_AIR, 1.6e5, 0.62, 1e-3, 0.0).d_mdot_dbeta == 0.0


def test_the_beta_derivatives_of_the_relations() -> None:
    """d/dbeta of the relations a moving beta enters by, against central
    differences; their values are the fixed-beta functions'."""
    hole = cb.DischargeHoleGeometry()
    hole.d, hole.L = 0.01, 0.02
    sel = cb.DischargeCdCorrelation.Idelchik1966Thick
    rhg = cb.MeteringCdCorrelation.ReaderHarrisGallagher
    h = 1e-5
    for b in (0.1, 0.45, 0.7):
        R, dR = cb.discharge_pipe_cd_ratio_and_dbeta(sel, hole, b)
        assert cb.discharge_pipe_cd_ratio(sel, hole, b) == R
        fd = cb.discharge_pipe_cd_ratio(sel, hole, b + h)
        fd = (fd - cb.discharge_pipe_cd_ratio(sel, hole, b - h)) / (2 * h)
        assert dR == pytest.approx(fd, rel=1e-6)
        k, dk = cb.permanent_loss_ratio_and_dbeta(b, 0.6)
        assert k == cb.permanent_loss_ratio_and_dC(b, 0.6)[0]
        fd = cb.permanent_loss_ratio_and_dC(b + h, 0.6)[0]
        fd = (fd - cb.permanent_loss_ratio_and_dC(b - h, 0.6)[0]) / (2 * h)
        assert dk == pytest.approx(fd, rel=1e-6)
        for tap in (cb.OrificeTap.D_D2, cb.OrificeTap.Flange):
            for Re_D in (2e3, 4.9e3, 3e5):
                g = cb.OrificeGeometry()
                g.d, g.D, g.tap = 0.02, 0.02 / b, tap
                C, dC = cb.metering_cd_and_dD(rhg, g, Re_D)
                assert cb.metering_cd_and_dRe(rhg, g, Re_D)[0] == C
                D, e = g.D, 1e-5 * g.D
                g.D = D + e
                up = cb.metering_cd_and_dRe(rhg, g, Re_D)[0]
                g.D = D - e
                dn = cb.metering_cd_and_dRe(rhg, g, Re_D)[0]
                assert dC * D == pytest.approx((up - dn) / (2 * e) * D, rel=1e-4, abs=1e-8)
