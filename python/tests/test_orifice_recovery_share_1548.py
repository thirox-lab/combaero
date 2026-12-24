"""An orifice recovers the pressure of the jet its pipes beyond carry (#1548).

ISO 5167-2's permanent loss is for one flow through two pipes. Whether a jet
recovered was decided by the drawing: a single pipe wider than the bore at the
far node. An idle 25 mm pipe beside a vent put the whole recovery on, 28 %
more flow; a second pipe took it off; and where a growing bore reached the
pipe's diameter the flow fell by a fifth. Now a share r of the jet recovers:
the pipes' part of all that leaves the node.
"""

from __future__ import annotations

import copy
import pickle
import warnings

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian

import combaero as cb
from combaero import _solver_tools
from combaero.network import (
    ChannelElement,
    FlowNetwork,
    MassFlowBoundary,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    TeeJunctionElement,
)
from combaero.network.orifice_approach import (
    JET_RE_MIN,
    OWN_FLOW_AT_ITERATE,
    ApproachSide,
    Stream,
)

Y_AIR = list(cb.species.dry_air_mass())


def _net(
    bore: float = 0.02,
    vent: float = 0.03,
    pipes: tuple[tuple[float, float], ...] = (),
    corr: str = "fixed",
    flip: bool = False,
    chamber: bool = False,
    regime: str = "compressible",
) -> FlowNetwork:
    """A 30 mm pipe -> q -> orifice -> v -> a hole of ``vent``, with ``pipes``
    of (diameter, length) beside it, drawn against the flow by ``flip``."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=2.0e5, Tt=400.0, Y=Y_AIR))
    g.add_node(PressureBoundary("o", Pt=1.7e5, Tt=300.0, Y=Y_AIR))
    g.add_node(PlenumNode("q"))
    v = MomentumChamberNode("v", area=2e-3, regime=regime) if chamber else PlenumNode("v")
    g.add_node(v)
    g.add_element(ChannelElement("e", "a", "q", length=0.3, diameter=0.03, regime=regime))
    Cd = 0.7 if corr == "fixed" else None
    x = OrificeElement(
        "x", "q", "v", Cd=Cd, diameter=bore, correlation=corr, plate_thickness=0.02, regime=regime
    )
    g.add_element(x)
    if vent > 0.0:
        hole = {"Cd": 0.7, "correlation": "fixed", "in_pipe": False, "regime": regime}
        g.add_element(OrificeElement("h", "v", "o", diameter=vent, **hole))
    for i, (D, L) in enumerate(pipes):
        ends = ("o", "v") if flip else ("v", "o")
        g.add_element(ChannelElement(f"t{i}", *ends, length=L, diameter=D, regime=regime))
    return g


def _solve(g: FlowNetwork) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(g).solve()
    assert r["__success__"], r["__message__"]
    return r


@pytest.mark.parametrize("corr", ["fixed", "ReaderHarrisGallagher", "IdelchikThick"])
@pytest.mark.parametrize("pipe", [(0.0005, 0.1), (0.025, 4000.0)], ids=["hairline", "idle"])
def test_a_pipe_that_carries_nothing_recovers_nothing(pipe: tuple[float, float], corr: str) -> None:
    r, plain = _solve(_net(pipes=(pipe,), corr=corr)), _solve(_net(corr=corr))
    assert 0.0 < r["x.pressure_recovery"] < 0.02
    assert plain["x.pressure_recovery"] == 0.0
    assert r["x.m_dot"] == pytest.approx(plain["x.m_dot"], rel=1e-2)


def test_the_recovery_is_the_pipes_share_of_the_jet() -> None:
    """One pipe, two (the second narrower than the bore), and the same drawn
    against the flow."""
    one = _solve(_net(pipes=((0.025, 0.1),)))
    assert one["x.pressure_recovery"] == pytest.approx(one["t0.m_dot"] / one["x.m_dot"], rel=1e-6)
    two = _solve(_net(pipes=((0.025, 0.1), (0.018, 0.1))))
    share = (two["t0.m_dot"] + two["t1.m_dot"]) / two["x.m_dot"]
    assert two["x.pressure_recovery"] == pytest.approx(share, rel=1e-6)
    assert share > one["x.pressure_recovery"] > 0.3
    flipped = _solve(_net(pipes=((0.025, 0.1), (0.018, 0.1)), flip=True))
    assert flipped["x.m_dot"] == pytest.approx(two["x.m_dot"], rel=1e-7)


def test_alone_the_pipe_beyond_recovers_the_whole_jet() -> None:
    """In line, and with a hairline vent beside it: ISO's plate, unchanged."""
    alone = _solve(_net(vent=0.0, pipes=((0.03, 0.3),)))
    assert alone["x.pressure_recovery"] == 1.0
    leak = _solve(_net(vent=1e-5, pipes=((0.03, 0.3),)))
    assert leak["x.m_dot"] == pytest.approx(alone["x.m_dot"], rel=1e-4)


@pytest.mark.parametrize("corr", ["fixed", "ReaderHarrisGallagher", "IdelchikThick"])
@pytest.mark.parametrize("vent", [0.015, 0.002])
def test_the_flow_rises_through_the_pipe_beyonds_diameter(vent: float, corr: str) -> None:
    """Only a pipe wider than the bore recovered: 19 to 22 % less flow at it.
    Then the part of a jet wider than the pipe lost its head, though the pipe
    takes all but a small vent's part: up to 43 % less beyond it (#1556)."""
    bores = [0.013, 0.0149, 0.01499, 0.015, 0.01501, 0.0152, 0.017, 0.02]
    m = np.array(
        [_solve(_net(d, vent=vent, pipes=((0.015, 0.02),), corr=corr))["x.m_dot"] for d in bores]
    )
    assert np.all(np.diff(m) > 0.0)
    assert m[4] / m[2] - 1.0 < 5e-3


def test_the_loss_is_the_mass_average_of_the_two_shares() -> None:
    """r of the jet loses k dp, the rest dp and the approach head."""
    p1, Pt, Pt_far = args = (1.95e5, 2.0e5, 1.8e5)

    def tap(r: float) -> object:
        """r of the jet into a pipe of the approach's size."""
        return _solver_tools.orifice_tap_pressure_and_jacobian(
            *args, 0.6, 0.7, False, r, r * 0.6**2, r * 0.6**4
        )

    k = cb.permanent_loss_ratio_and_dC(0.6, 0.7)[0]
    for r in (0.0, 0.3, 1.0):
        dp = p1 - tap(r).p_tap
        assert Pt - Pt_far == pytest.approx(r * k * dp + (1.0 - r) * (dp + Pt - p1), rel=1e-12)
    assert tap(1.0).p_tap == pytest.approx(p1 - (Pt - Pt_far) / k, rel=1e-13)
    assert tap(0.0).p_tap == pytest.approx(Pt_far, rel=1e-14)
    with pytest.raises(ValueError, match="carried"):
        tap(1.5)


@pytest.mark.parametrize("vent", [0.03, 0.0], ids=["beside a vent", "pipes alone"])
@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize("corr", ["fixed", "ReaderHarrisGallagher", "IdelchikThick"])
def test_the_rows_partials_are_exact(corr: str, regime: str, vent: float) -> None:
    pipes = ((0.025, 0.1), (0.018, 0.1))
    g = _net(vent=vent, pipes=pipes, corr=corr, flip=True, chamber=True, regime=regime)
    s = NetworkSolver(g)
    s.network.resolve_all_topology()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s._build_x0()
    names = s.unknown_names
    row = next(i for i, (o, _) in enumerate(s._row_kinds(np.ones(len(names)))) if "x" in o)
    at = {"q.Pt": 1.95e5, "q.P": 1.95e5, "v.Pt": 1.8e5, "v.P": 1.785e5, "e.m_dot": 0.07}
    at |= {"h.m_dot": 0.03, "x.m_dot": 0.07}
    # Drawn out of o: they carry 0.6 and all of it away, one of them feeds v.
    for t0, t1 in ((-0.03, -0.012), (-0.06, -0.03), (-0.03, 0.01)):
        x = np.array([{**at, "t0.m_dot": t0, "t1.m_dot": t1}[n] for n in names])
        _, J = s._residuals_and_jacobian(x)
        J = np.asarray(J.toarray() if hasattr(J, "toarray") else J)[row]
        fd = fd_jacobian(s, x)[row]
        np.testing.assert_allclose(J * np.abs(x), fd * np.abs(x), atol=3e-7)
        assert J[names.index("t0.m_dot")] != 0.0


def test_the_flow_meets_the_lost_jets_as_the_pipe_beyond_runs_dry() -> None:
    """Into a chamber of 1.5 kPa dynamic head: nothing carried away, the jet
    expands to its static, however little less than nothing the pipe carries."""
    g = _net(pipes=((0.025, 0.1),), chamber=True)
    s = NetworkSolver(g)
    s.network.resolve_all_topology()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s._build_x0()
    names = s.unknown_names
    row = next(i for i, (o, _) in enumerate(s._row_kinds(np.ones(len(names)))) if "x" in o)
    at = {"q.Pt": 1.82e5, "q.P": 1.82e5, "v.Pt": 1.8e5, "v.P": 1.785e5, "e.m_dot": 0.05}
    at |= {"h.m_dot": 0.05, "x.m_dot": 0.05}

    def flow(t0: float) -> float:
        x = np.array([{**at, "t0.m_dot": t0}[n] for n in names])
        return 0.05 - float(s._residuals_and_jacobian(x)[0][row])

    dry = flow(-1e-3)
    assert flow(0.0) == dry
    assert flow(1e-9) == pytest.approx(dry, rel=1e-6)
    assert abs(flow(-0.05) / dry - 1.0) < 1e-12
    assert abs(flow(0.45) / dry - 1.0) > 0.03


def _boundaries(g: FlowNetwork, **Pt: float) -> None:
    for name, p in Pt.items():
        g.add_node(PressureBoundary(name, Pt=p, Tt=400.0, Y=Y_AIR))


def _manifold(P2: float, n: int = 6) -> FlowNetwork:
    """n runs of pipe and orifice into one plenum, from which a hole in its
    wall and a pipe lead away."""
    g = FlowNetwork()
    _boundaries(g, a=2.0e5, o=1.6e5, o2=P2)
    g.add_node(PlenumNode("v"))
    for i in range(n):
        g.add_node(PlenumNode(f"q{i}"))
        g.add_element(ChannelElement(f"e{i}", "a", f"q{i}", length=0.1, diameter=0.02))
        g.add_element(
            OrificeElement(f"x{i}", f"q{i}", "v", Cd=0.7, diameter=0.016, correlation="fixed")
        )
    g.add_element(
        OrificeElement("h", "v", "o", Cd=0.7, diameter=0.05, correlation="fixed", in_pipe=False)
    )
    g.add_element(ChannelElement("t", "v", "o2", length=0.1, diameter=0.03))
    return g


def test_a_manifold_has_one_solution_from_either_side() -> None:
    """The pipe's flow over each orifice's own credited it six times: a full
    recovery that fed itself (0.0657 kg/s an orifice) beside none (0.0441)."""
    x: np.ndarray | None = None
    for P2 in np.linspace(1.60e5, 1.745e5, 12):
        s = NetworkSolver(_manifold(float(P2)))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = s.solve(x0=x)
        assert r["__success__"], (P2, r["__message__"])
        x = np.array(r["__x_solution__"], dtype=float)
        cold = _solve(_manifold(float(P2)))
        assert r["x0.m_dot"] == pytest.approx(cold["x0.m_dot"], rel=1e-7)
        total = sum(cold[f"x{i}.m_dot"] for i in range(6))
        share = max(cold["t.m_dot"], 0.0) / total
        assert cold["x0.pressure_recovery"] == pytest.approx(share, abs=1e-6)


def test_other_gas_in_the_pipe_is_not_the_jet() -> None:
    """A node flushed by a wide feed and vent: the pipe takes its part of all
    of it, and the small jet recovers that part, not the whole."""
    g = FlowNetwork()
    _boundaries(g, a=2.0e5, f=1.75e5, o=1.7e5)
    for n in ("q", "v"):
        g.add_node(PlenumNode(n))
    hole = {"Cd": 0.7, "correlation": "fixed", "in_pipe": False}
    g.add_element(ChannelElement("e", "a", "q", length=0.1, diameter=0.01))
    g.add_element(OrificeElement("x", "q", "v", Cd=0.7, diameter=0.007, correlation="fixed"))
    g.add_element(OrificeElement("feed", "f", "v", diameter=0.05, **hole))
    g.add_element(OrificeElement("vent", "v", "o", diameter=0.05, **hole))
    g.add_element(ChannelElement("t", "v", "o", length=0.1, diameter=0.012))
    r = _solve(g)
    assert r["t.m_dot"] > r["x.m_dot"]
    share = r["t.m_dot"] / (r["t.m_dot"] + r["vent.m_dot"])
    assert 0.02 < share < 0.2
    assert r["x.pressure_recovery"] == pytest.approx(share, rel=1e-6)


@pytest.mark.parametrize("pipes", [1, 3])
def test_a_jet_into_a_reservoir_recovers_nothing(pipes: int) -> None:
    """Whatever else draws from a node held at its pressure."""
    g = FlowNetwork()
    _boundaries(g, a=2.0e5, b=1.7e5)
    g.add_node(PlenumNode("q"))
    g.add_element(ChannelElement("e", "a", "q", length=0.3, diameter=0.03))
    g.add_element(OrificeElement("x", "q", "b", Cd=0.7, diameter=0.02, correlation="fixed"))
    alone = _solve(g)
    _boundaries(g, o=1.4e5)
    for i in range(pipes):
        g.add_element(ChannelElement(f"t{i}", "b", "o", length=0.3, diameter=0.03))
    r = _solve(g)
    assert r["x.pressure_recovery"] == 0.0
    assert r["x.m_dot"] == pytest.approx(alone["x.m_dot"], rel=1e-9)


def test_a_pipe_narrower_than_the_bore_carries_its_share_too() -> None:
    """10, 15 and 25 mm pipes behind a 20 mm bore: each its part of the flow."""
    r = _solve(_net(bore=0.02, pipes=((0.010, 0.1), (0.015, 0.1), (0.025, 0.1))))
    t = [r[f"t{i}.m_dot"] for i in range(3)]
    assert r["x.pressure_recovery"] == pytest.approx(sum(t) / (sum(t) + r["h.m_dot"]), rel=1e-6)


@pytest.mark.parametrize("bore", [0.0149, 0.015, 0.02])
def test_beside_a_vent_a_pipe_counts_with_nine_tenths_of_its_size(bore: float) -> None:
    """BETA_LIMIT, as on the approach side: without it a bore of Cd 1 as wide
    as the pipe has no loss, and its row no slope."""
    g = _net(bore, vent=1e-4, pipes=((0.015, 0.1),))
    r = _solve(g)
    assert r["x.pressure_recovery"] == pytest.approx(1.0, abs=1e-3)
    k = cb.orifice_loss_ratio(r["x.beta_flow"], 0.7, 1.0, 0.81, 0.81**2).k
    assert r["x.loss_ratio"] == pytest.approx(k, abs=2e-3)
    g.elements["x"].Cd = 1.0
    assert _solve(g)["x.m_dot"] > r["x.m_dot"]


@pytest.mark.parametrize("unlisted", [False, True])
def test_the_share_is_continuous_and_its_partials_exact(unlisted: bool) -> None:
    """At flows that balance and at iterates that do not, 0 <= r <= 1; where
    all that leaves is listed it meets the balance without a corner."""

    class Pipe:
        def __init__(self, name: str, D: float) -> None:
            self.id, self.diameter, self.to_node = name, D, "far"

    side = ApproachSide(
        "x",
        "v",
        0.02,
        [Pipe("a", 0.03), Pipe("b", 0.01)],
        False,
        others=(Stream("c", 1.0, {"c.m_dot": 1.0}), Stream("d", -1.0, {"d.m_dot": 1.0})),
        unlisted=unlisted,
    )
    rng = np.random.default_rng(1548)
    names = ["a", "b", "c", "d", "x"]
    corner = 0
    for _ in range(400):
        f = dict(zip(names, rng.uniform(-1.0, 1.0, 5), strict=True))
        jet = side.jet(f)
        assert 0.0 <= jet.energy <= jet.momentum <= jet.carried <= 1.0
        for n in names:
            key = OWN_FLOW_AT_ITERATE if n == "x" else f"{n}.m_dot"
            up, dn = (side.jet({**f, n: f[n] + h}) for h in (1e-7, -1e-7))
            for what in ("carried", "momentum", "energy"):
                slope = (getattr(up, what) - getattr(dn, what)) / 2e-7
                got = getattr(jet, f"d{what}").get(key, 0.0)
                assert got == pytest.approx(slope, abs=2e-5), what
        # The orifice's flow that balances the node, from either side.
        need = f["a"] + f["b"] - f["c"] + f["d"]
        if need > 1e-3:
            at = side.jet({**f, "x": need}).carried
            lo, hi = (side.jet({**f, "x": need * (1.0 + h)}).carried for h in (-1e-6, 1e-6))
            assert lo == pytest.approx(at, abs=1e-12)
            bound = 3e-6 if unlisted else 1e-10
            assert abs(hi - at) < bound
            corner += abs(hi - at) > 1e-8
    assert (corner > 0) == unlisted


@pytest.mark.parametrize("feed", [0.05, -0.02], ids=["feeds", "bleeds"])
def test_a_flow_boundarys_own_stream_counts(feed: float) -> None:
    """At a node with a flow of its own, given to it or taken from it."""
    g = _net(pipes=((0.025, 0.1),))
    v = MassFlowBoundary("v", m_dot=feed, Tt=400.0, Y=Y_AIR)
    g.nodes["v"] = v
    r = _solve(g)
    leaves = r["t0.m_dot"] + r["h.m_dot"] + max(-feed, 0.0)
    assert leaves == pytest.approx(r["x.m_dot"] + max(feed, 0.0), rel=1e-6)
    assert r["x.pressure_recovery"] == pytest.approx(r["t0.m_dot"] / leaves, rel=1e-6)


def _with_tee(supply: float | None) -> FlowNetwork:
    g = _net(vent=0.0, pipes=((0.025, 0.1),))
    if supply is not None:
        g.nodes["v"] = MassFlowBoundary("v", m_dot=supply, Tt=400.0, Y=Y_AIR)
    _boundaries(g, s=1.7e5, b=1.7e5)
    for n in ("ps", "pb"):
        g.add_node(PlenumNode(n))
    g.add_element(TeeJunctionElement("tee", "v", "ps", "pb", theta=np.pi / 2, tee_type="branching"))
    g.add_element(ChannelElement("cs", "ps", "s", length=0.1, diameter=0.02))
    g.add_element(ChannelElement("cb", "pb", "b", length=0.1, diameter=0.02))
    return g


@pytest.mark.parametrize("supply", [None, 0.05])
def test_what_a_tee_takes_counts(supply: float | None) -> None:
    """Beside a flow boundary's own feed too: one stream in and one out that
    no two-port carries cancelled unseen, 0.75 for 0.46."""
    r = _solve(_with_tee(supply))
    away = r["cs.m_dot"] + r["cb.m_dot"]
    assert away > 0.01
    share = r["t0.m_dot"] / (r["t0.m_dot"] + away)
    assert r["x.pressure_recovery"] == pytest.approx(share, rel=1e-6)


@pytest.mark.parametrize("leg", ["common", "straight"])
def test_the_tees_flows_have_their_columns(leg: str) -> None:
    """The straight leg's flow is the common one less the branch's."""
    if leg == "common":
        g = _with_tee(0.05)
    else:
        g = _net(pipes=((0.025, 0.1),))
        _boundaries(g, s=1.6e5, b=1.8e5)
        for n in ("ps", "pb"):
            g.add_node(PlenumNode(n))
        g.add_element(TeeJunctionElement("tee", "ps", "v", "pb", theta=np.pi / 2))
        g.add_element(ChannelElement("cs", "ps", "s", length=0.1, diameter=0.03))
        g.add_element(ChannelElement("cb", "b", "pb", length=0.1, diameter=0.02))
    s = NetworkSolver(g)
    s.network.resolve_all_topology()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s._build_x0()
    names = s.unknown_names
    row = next(i for i, (o, _) in enumerate(s._row_kinds(np.ones(len(names)))) if "'x'" in o)
    at = {"q": 1.95e5, "v": 1.8e5, "ps": 1.75e5, "pb": 1.75e5}
    flow = {"tee.m_dot_com": 0.06, "tee.m_dot_branch": 0.02, "t0.m_dot": 0.04, "h.m_dot": 0.03}
    x = np.array([flow.get(n, at.get(n.split(".")[0], 0.07)) for n in names])
    J = s._residuals_and_jacobian(x)[1].toarray()[row]
    fd = fd_jacobian(s, x)[row]
    np.testing.assert_allclose(J * np.abs(x), fd * np.abs(x), atol=3e-7)
    com, branch = (J[names.index(f"tee.m_dot_{n}")] for n in ("com", "branch"))
    assert abs(com) > 1e-3
    assert branch == pytest.approx(0.0 if leg == "common" else -com, rel=1e-9)


def test_a_start_of_almost_no_flow_solves() -> None:
    """A ratio of flows of 1e-14 kg/s, taken for a constant in the first step
    to a flow of grams: 6 of 6 such starts of #1242's network failed, 30 s."""
    from test_fanno_mach_bracket_1242 import _net_deadend

    for start in (1e-14, 1e-13):
        s = NetworkSolver(_net_deadend())
        x0 = np.array(s._build_x0(), dtype=float)
        x0[["m_dot" in n for n in s.unknown_names]] = start
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = s.solve(x0=x0, timeout=20)
        assert r["__success__"], r["__message__"]


def test_no_jet_no_recovery() -> None:
    """The share falls to 0 with the flow below a hole Reynolds number of
    ``JET_RE_MIN``, without a corner, and is untouched above it."""

    class Pipe:
        id, diameter, to_node = "a", 0.03, "far"

    d = 0.02
    side = ApproachSide("x", "v", d, [Pipe()], False, others=(Stream("c", -1.0, {"c.m_dot": 1.0}),))
    scale = JET_RE_MIN * 1.8e-5 * np.pi * d / 4.0

    def at(m: float) -> tuple[float, dict[str, float]]:
        jet = side.jet({"a": 0.5 * m, "c": 0.5 * m, "x": m})
        return jet.carried, jet.dcarried

    for m in (1.0, 1e-3, 1.0001 * scale):
        assert at(m)[0] == pytest.approx(0.5, rel=1e-12)
    assert at(0.999 * scale)[0] == pytest.approx(0.5, rel=2e-6)
    assert at(0.1 * scale)[0] == pytest.approx(0.5 * 0.19, rel=1e-9)
    assert at(1e-14)[0] < 1e-7
    assert max(map(abs, at(1e-14)[1].values())) <= 2.0 / scale
    for m in (0.1 * scale, 0.7 * scale):
        f = {"a": 0.5 * m, "c": 0.5 * m, "x": m}
        for n in ("a", "c"):
            h = 1e-4 * m
            up, dn = (side.jet({**f, n: f[n] + s * h}).carried for s in (1.0, -1.0))
            assert side.jet(f).dcarried[f"{n}.m_dot"] == pytest.approx(
                (up - dn) / (2 * h), rel=1e-3
            )


@pytest.mark.parametrize("how", ["pickle", "deepcopy"])
def test_a_solved_network_can_be_copied(how: str) -> None:
    """The copy's orifice reads the copy's flow boundary."""
    g = _net(pipes=((0.025, 0.1),))
    g.nodes["v"] = MassFlowBoundary("v", m_dot=0.05, Tt=400.0, Y=Y_AIR)
    _solve(g)
    other = pickle.loads(pickle.dumps(g)) if how == "pickle" else copy.deepcopy(g)
    assert other.elements["x"]._approach_sides[1].supply is other.nodes["v"]
    other.nodes["v"].m_dot = 0.02
    r = _solve(other)
    share = r["t0.m_dot"] / (r["t0.m_dot"] + r["h.m_dot"])
    assert r["x.pressure_recovery"] == pytest.approx(share, rel=1e-6)
    assert share == pytest.approx(r["t0.m_dot"] / (r["x.m_dot"] + 0.02), rel=1e-6)
