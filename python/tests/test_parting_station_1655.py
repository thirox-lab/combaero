"""A crossflow station whose gas leaves both ways (#1655).

Both ends of its duct stood at the node's static pressure with a dynamic head on
top that nothing had paid: closed ring manifolds fed at one of their stations were
refused, and two impingement arrays fed where they meet drew four times too much.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    CrossflowSegmentElement,
    FlowNetwork,
    ImpingementArray,
    MassFlowBoundary,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _fd_jacobian import fd_jacobian, scaled_error  # noqa: E402

_AIR = cb.species.dry_air_mass()
_CH4 = [0.0] * len(_AIR)
_CH4[cb.species_index_from_name("CH4")] = 1.0


def _ring(
    bore: float,
    *,
    n: int = 16,
    feeds: tuple[int, ...] = (0,),
    kappa: float = 0.75,
    regime: str = "compressible",
    skew: float = 0.0,
) -> FlowNetwork:
    """The issue's: methane into a closed ring of ``n`` segments, a nozzle at
    every station; ``skew``: half of the ring longer by that part."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("out", Pt=1.05e5, Tt=700.0, Y=_AIR))
    for i in range(n):
        g.add_node(PlenumNode(f"s{i}"))
    pitch = 2.0 * math.pi * 0.175 / n
    for i in range(n):
        kw = {"from_kappa": kappa, "to_kappa": kappa, "regime": regime}
        kw |= {"prev_seg": f"r{(i - 1) % n}", "next_seg": f"r{(i + 1) % n}"}
        length = pitch * (1.0 + skew * (i < n // 2))
        g.add_element(
            CrossflowSegmentElement(
                f"r{i}", f"s{i}", f"s{(i + 1) % n}", length, math.pi / 4.0 * bore**2, **kw
            )
        )
        g.add_element(
            OrificeElement(f"n{i}", f"s{i}", "out", Cd=0.8, correlation="fixed", diameter=2.4e-3)
        )
    for j, f in enumerate(feeds):
        g.add_node(MassFlowBoundary(f"f{j}", m_dot=2.33e-3 / len(feeds), Tt=300.0, Y=_CH4))
        g.add_element(
            OrificeElement(f"o{j}", f"f{j}", f"s{f}", Cd=0.8, correlation="fixed", diameter=6e-3)
        )
    return g


def _solve(g: FlowNetwork) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(g)
    r = s.solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    return s, r


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize(
    "kw",
    [
        {"bore": 0.012},
        {"bore": 0.008},
        {"bore": 0.008, "feeds": (0, 8)},
        {"bore": 0.008, "feeds": (0, 5)},
        {"bore": 0.008, "skew": 0.5},
        {"bore": 0.008, "kappa": 0.0},
    ],
    ids=["12 mm", "8 mm", "two feeds", "two unlike feeds", "unlike halves", "kappa 0"],
)
def test_a_ring_fed_at_a_station_solves(kw: dict, regime: str) -> None:
    _, r = _solve(_ring(regime=regime, **kw))
    assert not r["__second_law_failures__"]
    m_a, m_b = r["r15.m_dot"], r["r0.m_dot"]
    assert m_a < 0.0 < m_b


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
def test_the_slopes_meet_finite_differences(regime: str) -> None:
    s, r = _solve(_ring(0.006, n=5, skew=0.7, regime=regime))
    x = np.array(r["__x_solution__"])
    x = x * (1.0 + 1e-3 * np.sin(np.arange(x.size)))
    i = s._name_to_index  # noqa: SLF001
    assert x[i["r4.m_dot"]] < 0.0 < x[i["r0.m_dot"]]
    J = s._residuals_and_jacobian(x)[1].toarray()  # noqa: SLF001
    assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-6


@pytest.mark.parametrize("skew", [0.0, 0.5, 3.0])
def test_the_two_streams_have_their_heads_from_the_node(skew: float) -> None:
    """Their mean total pressure, by flow, is the station's static: nothing
    free, nothing lost. Read from the neighbours' ends, less friction."""
    _, r = _solve(_ring(0.008, skew=skew, regime="incompressible"))
    A = math.pi / 4.0 * 0.008**2
    P0 = r["s0.P"]
    rho = cb.density(300.0, P0, cb.mass_to_mole(_CH4))

    def ahead(nid: str, eid: str, onward: str) -> tuple[float, float]:
        """(flow, total pressure) where this stream leaves s0."""
        m, m_on = abs(r[f"{eid}.m_dot"]), abs(r[f"{onward}.m_dot"])
        head = 0.5 / (rho * A * A)
        # Its static at the next station's near end: half of that station.
        kappa = 0.75
        static = r[f"{nid}.P"] + (m_on**2 - m**2 + kappa * m * (m - m_on)) * head
        length = 2.0 * math.pi * 0.175 / 16 * (1.0 + skew * (eid == "r0"))
        mu = cb.viscosity(300.0, P0, cb.mass_to_mole(_CH4))
        f = cb._core.friction_and_jacobian("haaland", m * 0.008 / (A * mu), 0.0).result[0]  # noqa: SLF001
        return m, static + m * m * head * (1.0 + f * length / 0.008)

    streams = [ahead("s1", "r0", "r1"), ahead("s15", "r15", "r14")]
    mean = sum(m * Pt for m, Pt in streams) / sum(m for m, _ in streams)
    q = max(streams)[0] ** 2 * 0.5 / (rho * A * A)
    assert mean == pytest.approx(P0, abs=0.01 * q)


def test_the_flow_at_the_node() -> None:
    """(m_a^2 + m_b^2) / 2, and m_a m_b / 2 more where the gas parts: the mean
    of u^2 on either side of where it stands still, which this rebuilds."""
    for a, b in ((1.0, 2.0), (-2.0, -0.5), (1.0, -3.0), (0.0, 1.0), (-1.0, 0.0)):
        assert cb.station_impulse_flow(a, b).m == pytest.approx(math.sqrt((a * a + b * b) / 2.0))
    for a, b in ((-1.0, 1.0), (-0.3, 2.0), (-4.0, 1.0)):
        u = np.linspace(a, b, 4)
        zero = -a / (b - a)
        by_parts = zero * a * a / 2.0 + (1.0 - zero) * b * b / 2.0
        assert cb.station_impulse_flow(a, b).m ** 2 == pytest.approx(by_parts)
        assert by_parts < np.mean(u[[0, -1]] ** 2)
    zero = cb.station_impulse_flow(0.0, 0.0)
    assert (zero.m, zero.d_dm_a, zero.d_dm_b) == (0.0, 0.0, 0.0)
    for a, b in ((1.0, 2.0), (-1.0, 0.7), (2.0, -1.0), (-3.0, -1.0)):
        r, h = cb.station_impulse_flow(a, b), 1e-6
        for got, da, db in ((r.d_dm_a, h, 0.0), (r.d_dm_b, 0.0, h)):
            up, down = (cb.station_impulse_flow(a + s * da, b + s * db).m for s in (1.0, -1.0))
            assert got == pytest.approx((up - down) / (2.0 * h), rel=1e-8)


def test_a_branch_that_stops_makes_no_step() -> None:
    for b in (1.0, -1.0):
        at = [cb.station_impulse_flow(a, b).m for a in (-1e-9, 0.0, 1e-9)]
        assert max(at) - min(at) < 1e-9


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize("declared", ["from", "to"])
def test_a_station_is_one_balance_whoever_declares_it(declared: str, regime: str) -> None:
    """With the declaring segment's half alone the symmetric ring sent 43 % more
    one way than the other."""
    flows = []
    for one_sided in (False, True):
        g = _ring(0.008, regime=regime)
        for e in g.elements.values() if one_sided else ():
            if isinstance(e, CrossflowSegmentElement):
                if declared == "from":
                    e.to_kappa = e.next_seg = None
                else:
                    e.from_kappa = e.prev_seg = None
        r = _solve(g)[1]
        flows.append([r[f"r{i}.m_dot"] for i in range(16)])
    assert flows[1][0] == pytest.approx(-flows[1][15], rel=1e-6)
    assert flows[1] == pytest.approx(flows[0], rel=1e-6)


@pytest.mark.parametrize("side", [1.0e5, 1.02e5])
def test_two_arrays_fed_where_they_meet_draw_what_one_does(side: float) -> None:
    """Each takes what it takes alone from a reservoir at the joint's pressure:
    11.9 and 23.6 g/s, where 52 and 84 came out of the joint for nothing."""

    def array(g: FlowNetwork, name: str, ends: tuple[str, str]) -> None:
        a = ImpingementArray(
            name, n_rows=5, d_jet=2.54e-3, xn_d=5.0, yn_d=4.0, z_d=2.0, span=0.12,
            plate_thickness=2.54e-3,
        )  # fmt: skip
        a.add_to(g, "supply", ends[1], bypass=ends[0])

    def bounds(joint: float | None) -> FlowNetwork:
        g = FlowNetwork()
        ends = {"supply": (0.995e5, 300.0), "far": (0.99e5, 300.0)}
        ends |= {"near": (0.99e5, 300.0), "side": (side, 900.0)} if joint is None else {}
        ends |= {"joint": (joint, 900.0)} if joint is not None else {}
        for n, (P, T) in ends.items():
            g.add_node(PressureBoundary(n, Pt=P, Tt=T, Y=_AIR))
        return g

    g = bounds(None)
    g.add_node(PlenumNode("joint"))
    g.add_element(ChannelElement("feed", "side", "joint", length=0.05, diameter=0.04))
    array(g, "a", ("near", "joint"))
    array(g, "b", ("joint", "far"))
    r = _solve(g)[1]
    alone = bounds(r["joint.P"])
    array(alone, "b", ("joint", "far"))
    one = _solve(alone)[1]["b__x0.m_dot"]
    assert r["b__x0.m_dot"] == pytest.approx(one, rel=0.01)
    assert r["a__x5.m_dot"] == pytest.approx(-one, rel=0.03)  # unlike end pieces


def test_against_bassetts_measured_tee() -> None:
    """Cross-source accuracy, not fidelity: the loss K4 from a 90 degree branch
    into one leg taking ``q`` of its flow, equal areas (Fig. 8), in the branch's
    dynamic heads, which the node takes away."""

    def K(q: float, m_node: float) -> float:
        # P_node = Pt_branch - 1; the leg's total P_node + 2 m_node^2 - q^2.
        return 1.0 - (2.0 * m_node**2 - q * q)

    path = Path(__file__).parents[2] / "validation/junction/data/bassett2001"
    rows = (path / "bassett_fig08_K4_theta=90_psi=1_measured.csv").read_text().splitlines()[1:]
    data = [tuple(map(float, line.split(","))) for line in rows if line.strip()]
    data = [(q, k) for q, k in data if 0.1 < q < 0.9]
    assert len(data) == 8
    ours = [K(q, cb.station_impulse_flow(-(1.0 - q), q).m) - k for q, k in data]
    before = [K(q, math.sqrt(0.5 * (q * q + (1.0 - q) ** 2))) - k for q, k in data]
    rms, rms_before = (math.sqrt(sum(e * e for e in v) / len(v)) for v in (ours, before))
    assert rms == pytest.approx(0.148, abs=0.002)
    assert rms_before == pytest.approx(0.209, abs=0.002)


def _bled(regime: str, declared: str, reverse: bool = False) -> FlowNetwork:
    """A duct of four segments with a bleed and a jet at each of three stations,
    its stations declared by both segments, by one, or named by one only."""
    g = FlowNetwork()
    hi, lo = (1.0e5, 1.05e5) if reverse else (1.05e5, 1.0e5)
    for n, P, T in (("in", hi, 300.0), ("out", lo, 300.0), ("low", 0.8e5, 300.0), ("jet", 1.3e5, 500.0)):  # fmt: skip
        g.add_node(PressureBoundary(n, Pt=P, Tt=T, Y=_AIR))
    names = ["in", "s1", "s2", "s3", "out"]
    for n in names[1:-1]:
        g.add_node(PlenumNode(n))
    for i in range(4):
        kw: dict = {"regime": regime, "area": math.pi / 4.0 * 0.012**2}
        if i > 0:
            kw |= {"from_kappa": 0.75, "prev_seg": f"d{i - 1}"}
        if i < 3:
            kw |= {"to_kappa": 0.75, "next_seg": f"d{i + 1}"}
        for key in {
            "both": (),
            "from": ("to_kappa", "next_seg"),
            "to": ("from_kappa", "prev_seg"),
            "names back": ("next_seg",),
            "names on": ("prev_seg",),
        }[declared]:
            kw.pop(key, None)
        g.add_element(CrossflowSegmentElement(f"d{i}", names[i], names[i + 1], 0.05, **kw))
    for n in names[1:-1]:
        for name, ends, d in (("b", (n, "low"), 3e-3), ("j", ("jet", n), 2e-3)):
            g.add_element(
                OrificeElement(f"{name}{n}", *ends, Cd=0.7, correlation="fixed", diameter=d)
            )
    return g


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize("declared", ["from", "to", "names back", "names on"])
def test_through_flow_with_a_jet_and_a_bleed(declared: str, regime: str, reverse: bool) -> None:
    """The duct declared on both sides, whatever part of it is written down."""
    both, r = (_solve(_bled(regime, d, reverse))[1] for d in ("both", declared))
    for i in range(4):
        assert r[f"d{i}.m_dot"] == pytest.approx(both[f"d{i}.m_dot"], rel=1e-6)


@pytest.mark.parametrize("own", [False, True])
@pytest.mark.parametrize("case", ["branch", "merge"])
def test_two_segments_that_claim_one_side_are_refused(case: str, own: bool) -> None:
    """Which of them was the neighbour hung on the order they were added in: 11.36
    and 0.67 g/s or 3.62 and 9.27 (review of #1666)."""
    g = FlowNetwork()
    for n, P in (("a", 1.05e5), ("b", 1.05e5), ("c", 1.0e5), ("d", 1.0e5)):
        g.add_node(PressureBoundary(n, Pt=P, Tt=300.0, Y=_AIR))
    g.add_node(PlenumNode("n"))
    area = math.pi / 4.0 * 0.012**2
    kw: dict = {"to_kappa": 0.75} if case == "branch" else {"from_kappa": 0.75}
    if own:
        kw |= {"next_seg": "y1"} if case == "branch" else {"prev_seg": "y1"}
    main = ("a", "n") if case == "branch" else ("n", "c")
    g.add_element(CrossflowSegmentElement("x", *main, 0.05, area, **kw))
    for i, end in enumerate(("c", "d") if case == "branch" else ("a", "b"), 1):
        ends = ("n", end) if case == "branch" else (end, "n")
        kw = {"prev_seg": "x"} if case == "branch" else {"next_seg": "x", "to_kappa": 0.75}
        if not (own and i == 1):
            g.add_element(CrossflowSegmentElement(f"y{i}", *ends, 0.05 * i, area, **kw))
        else:
            g.add_element(CrossflowSegmentElement("y1", *ends, 0.05, area))
    with pytest.raises(ValueError, match="'y1', 'y2'"):
        NetworkSolver(g).solve(timeout=10.0)
