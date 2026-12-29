"""A crossflow station whose gas leaves both ways (#1655).

Both ends of its duct stood at the node's static pressure with a dynamic head on
top that nothing had paid; the second law refused every closed ring manifold fed
at one of its stations.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    CrossflowSegmentElement,
    FlowNetwork,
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
