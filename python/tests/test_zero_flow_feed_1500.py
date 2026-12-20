"""A feed with no flow at any root (#1500).

A closed recirculation loop whose pressure a tank holds through one element
has, by mass conservation, that element's flow at exactly zero at every
steady state. Its stream used to enter the loop's node by the sign of its
flow alone, so the node's state had a kink at the root, and whether the
hybrid solve reached it was decided by last-bit rounding. Such a feed is now
found at build and mixed in at a weight with zero slope at m = 0 below c M
(M the other streams arriving; _ZERO_FLOW_FEED_WEIGHT), its flow above:
exactly 0 at every root. A converged root takes the feed at exactly 0.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from test_recirculation_tear_1451 import _clear_warm_starts, _loop

import combaero as cb
from combaero.network import (
    CompressorElement,
    FlowNetwork,
    MassFlowBoundary,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)

_AIR = list(cb.mole_to_mass(cb.species.dry_air()))


def _nudged(s: NetworkSolver, seed: int) -> None:
    """Every F and J entry times (1 + 1e-15 u), u uniform on (-1, 1), per
    evaluation: another machine's rounding (#1500's scan)."""
    rng = np.random.default_rng(seed)
    inner = s._residuals_and_jacobian  # noqa: SLF001

    def nudged(x: np.ndarray, *, compute_jacobian: bool = True):  # noqa: ANN202
        F, J = inner(x, compute_jacobian=compute_jacobian)
        F = np.asarray(F) * (1.0 + 1e-15 * rng.uniform(-1.0, 1.0, len(F)))
        if J is not None and hasattr(J, "multiply"):
            J = J.multiply(1.0 + 1e-15 * rng.uniform(-1.0, 1.0, J.shape)).tocsr()
        return F, J

    s._residuals_and_jacobian = nudged  # noqa: SLF001


def test_the_tank_feed_of_a_closed_loop_is_a_zero_flow_feed() -> None:
    s = NetworkSolver(_loop(-30.0))
    s._build_x0()  # noqa: SLF001
    assert s._zero_flow_feeds == {"et": "N1"}  # noqa: SLF001


def test_a_loop_with_an_inline_injection_has_no_zero_flow_feed() -> None:
    """The injection's 1e-5 kg/s leaves through the tank feed: it carries
    flow at the root, so it is mixed in by its flow as before."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("tank", Pt=2e5, Tt=300.0, Y=_AIR))
    g.add_node(PlenumNode("N1"))
    g.add_node(PlenumNode("N2"))
    g.add_node(MassFlowBoundary("M", m_dot=1e-5, Tt=300.0, Y=_AIR))
    g.add_element(OrificeElement("et", "tank", "N1", Cd=0.7, diameter=0.002, correlation="fixed"))
    g.add_element(CompressorElement("c", "N1", "N2", pressure_ratio=1.05, eta_is=0.8))
    g.add_element(OrificeElement("rm", "N2", "M", Cd=0.7, diameter=0.01, correlation="fixed"))
    g.add_element(OrificeElement("r", "M", "N1", Cd=0.7, diameter=0.01, correlation="fixed"))
    s = NetworkSolver(g)
    s._build_x0()  # noqa: SLF001
    assert s._zero_flow_feeds == {}  # noqa: SLF001


def test_a_dead_end_branch_keeps_its_feed() -> None:
    """A tank feeding a closed plenum: zero flow at the root too, but no
    cycle at the plenum, so its only stream stays its state's source."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("tank", Pt=2e5, Tt=300.0, Y=_AIR))
    g.add_node(PlenumNode("dead"))
    g.add_element(OrificeElement("f", "tank", "dead", Cd=0.7, diameter=0.002, correlation="fixed"))
    s = NetworkSolver(g)
    s._build_x0()  # noqa: SLF001
    assert s._zero_flow_feeds == {}  # noqa: SLF001


def test_the_weight_leaves_the_root_unchanged() -> None:
    """At the root the feed carries no flow, so its weight is 0 there as its
    flow is: F at the root is the unweighted F (c = 0) to the last bit with
    the feed's flow at 0 or leaving, and to 1e-12 with 1e-19 kg/s entering."""
    s = NetworkSolver(_loop(-50.0))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        x = np.array(s.solve(timeout=60)["__x_solution__"], dtype=float)
        i_et = s.unknown_names.index("et.m_dot")
        for m_et in (0.0, -abs(x[i_et])):
            x[i_et] = m_et
            _clear_warm_starts(s.network)
            F = np.asarray(s._residuals(x))  # noqa: SLF001
            s._ZERO_FLOW_FEED_WEIGHT = 0.0  # noqa: SLF001
            _clear_warm_starts(s.network)
            F_plain = np.asarray(s._residuals(x))  # noqa: SLF001
            s._ZERO_FLOW_FEED_WEIGHT = NetworkSolver._ZERO_FLOW_FEED_WEIGHT  # noqa: SLF001
            assert F.tobytes() == F_plain.tobytes()
        # Entering at the solver's last-bit flow the weight applies, and F
        # moves by that flow's share only.
        x[i_et] = 1e-19
        _clear_warm_starts(s.network)
        F = np.asarray(s._residuals(x))  # noqa: SLF001
        s._ZERO_FLOW_FEED_WEIGHT = 0.0  # noqa: SLF001
        _clear_warm_starts(s.network)
        F_plain = np.asarray(s._residuals(x))  # noqa: SLF001
        s._ZERO_FLOW_FEED_WEIGHT = NetworkSolver._ZERO_FLOW_FEED_WEIGHT  # noqa: SLF001
        assert np.allclose(F, F_plain, rtol=1e-12, atol=1e-15 * np.max(np.abs(F_plain)))


@pytest.mark.parametrize("seed", range(8))
def test_a_tank_held_loop_reaches_its_root_from_the_cold_start_on_every_path(seed: int) -> None:
    """#1500: at -30 W (root 70.35 K at N1), 2 of 8 nudged paths reached the
    root from the cold start and 6 only through the zero-flow retry (12k to
    17k passes, 21-29 s on a CI runner); at -20 W 7 of 8 failed. Without the
    kink every path reaches it from the cold start."""
    s = NetworkSolver(_loop(-30.0))
    _nudged(s, seed)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60)
    assert r["__success__"], r["__message__"]
    assert r["__message__"].startswith("The solution converged"), r["__message__"]
    assert r["N1.Tt"] == pytest.approx(70.35, abs=0.01)


def test_a_converged_root_takes_the_feed_at_exactly_zero() -> None:
    """The root a solve converges to keeps the feed at a residual flow of
    the order of the tolerance, which the smoothed weight mixes in at nearly
    nothing, so the node's energy balance missed that flow's enthalpy. The
    feed carries no flow at any root, so the reported root takes it at 0,
    where weight and flow agree: the ledger closes on the root F accepts."""
    s = NetworkSolver(_loop(-120.0))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60)
    assert r["__success__"], r["__message__"]
    x = dict(zip(s.unknown_names, r["__x_solution__"], strict=True))
    assert x["et.m_dot"] == 0.0
    assert abs(r["__ledger__"]["energy_closure_rel"]) < 1e-6  # LEDGER_CLOSURE_TOL
