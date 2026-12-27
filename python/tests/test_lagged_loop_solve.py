"""A propagation's lagged states are Newton-solved, with exact slopes.

A pass that reads a node ahead of its order (a recirculation loop, a reversed
element, a wall or film back-edge) reads it lagged: handed s, it derives
G(s). The states are the fixed point s = G(s). It used to be reached by
repeating the pass, one pass per factor of the loop's gain, with jumps to the
contraction's limit (#1494), their signs (#1510), guards at 0 K (#1505),
early stops and a relay iterated to its own fixed point (#1162, #1504,
#1514): 12 fixes in a week, each for a new loop shape.

Now the lagged states are one vector, Newton-solved with dG/ds from the
pass's own relay, seeded at each lagged read with unit columns
(``combaero.network._lagged_loop``), and the relay's lagged columns are
substituted out with ds/dx = (I - dG/ds)^-1 dG/dx.

Ground truth: each scenario below is a reproducer of one of those fixes. On
main, plain passes run to 20,000 without jumps or early stops give the
reference F and J; this solve matches it to the same digits as main's jumps
do, or better (PR body). Here: the pass count, and the two derivatives the
algebra rests on, dG/ds and dG/dx of one pass, against central differences of
that pass -- well conditioned even where the loop's gain is within 1e-8 of 1
and differences of the settled F hold no digits.
"""

from __future__ import annotations

import warnings
from collections.abc import Callable

import numpy as np
import pytest
import test_heated_closed_loop_1344 as heated
import test_recirculation_tear_1451 as tear
from _lagged_loop_check import pass_slope_errors
from test_walled_node_htc import _network

from combaero.network import NetworkSolver
from combaero.network._eval_context import EvalContext, NodeDerived
from combaero.network._lagged_loop import LaggedLoop


def _chamber(scale: float) -> tuple[NetworkSolver, np.ndarray]:
    """#1510: a walled chamber whose wall reads its own lagged temperature,
    at a fraction of its flow (a mode the passes multiply by -0.18 / -0.76)."""
    s = NetworkSolver(_network("chamber", 0.002))
    x = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    for i, name in enumerate(s.unknown_names):
        if name.startswith(("hin.", "hout.")) and name.endswith("m_dot"):
            x[i] *= scale
    return s, x


def _heated(Q: float, values: list[float]) -> Callable[[], tuple[NetworkSolver, np.ndarray]]:
    def make() -> tuple[NetworkSolver, np.ndarray]:
        s = heated._solver(Q)  # noqa: SLF001
        return s, heated._x(s, values)  # noqa: SLF001

    return make


def _slow(fraction: float) -> list[float]:
    """#1504: M's loop D -> M returns ``fraction`` of M's inflow."""
    loop = fraction / (1.0 - fraction) * 1.1e-4
    return [1.19e5, 1.17e5, 1.16e5, 1.165e5, 1e-4, 1e-3, loop, loop, 1e-5, 700.0]


def _walled(layout: str) -> Callable[[], tuple[NetworkSolver, np.ndarray]]:
    def make() -> tuple[NetworkSolver, np.ndarray]:
        s = NetworkSolver(tear._walled_loop(layout))  # noqa: SLF001
        return s, np.array(s._build_x0(), dtype=float)  # noqa: SLF001

    return make


def _r37(values: list[float]) -> Callable[[], tuple[NetworkSolver, np.ndarray]]:
    return lambda: (tear._r37(), np.array(values))  # noqa: SLF001


#: (scenario, builder, passes main took for F + J, passes now for F and J).
#: Main's counts are with its jumps and early stops; run plain they were 42 ..
#: 20,000. A residual's first passes are plain (no relay).
SCENARIOS = [
    ("#1504 loop at 0.5", _heated(1e3, _slow(0.5)), "18+22", (5, 3)),
    ("#1504 loop at 0.99", _heated(1e3, _slow(0.99)), "7+11", (5, 3)),
    ("#1504 loop at 0.999", _heated(1e3, _slow(0.999)), "7+11", (5, 3)),
    ("#1514 x86 runner point", _heated(1e3, heated._X_RUNNER_MARGINAL), "7+108", (5, 3)),  # noqa: SLF001
    ("#1514 second runner point", _heated(1e3, heated._X_RUNNER_FLAT), "7+108", (5, 3)),  # noqa: SLF001
    ("#1505 loop below 0 K", _heated(-500.0, heated._X_BELOW_0_K), "17+21", (5, 3)),  # noqa: SLF001
    # 8 plain passes before #1631 ordered the nodes by what walls read too.
    ("#1494 random 37, slow", _r37(tear._X_R37_SLOW), "49+61", (9, 6)),  # noqa: SLF001
    ("#1494 random 37, moving rate", _r37(tear._X_R37_MOVING), "184+184", (7, 7)),  # noqa: SLF001
    ("#1504 random 37, period 2", _r37(tear._X_R37_STATES_MOVING), "282+282", (8, 6)),  # noqa: SLF001
    ("#1510 chamber at 0.05", lambda: _chamber(0.05), "11+15", (18, 5)),
    ("#1510 chamber at 0.01", lambda: _chamber(0.01), "26+30", (8, 6)),
    ("#1451 walled tear chamber", _walled("chamber"), "3+3", (2, 2)),
    ("#1451 walled tear recuperator", _walled("recuperator"), "10+12", (15, 4)),
]


def _counted(s: NetworkSolver) -> list[int]:
    passes = [0]
    inner = s._propagate_pass  # noqa: SLF001

    def counted(*a: object, **k: object) -> object:
        passes[0] += 1
        return inner(*a, **k)

    s._propagate_pass = counted  # type: ignore[method-assign]  # noqa: SLF001
    return passes


@pytest.mark.parametrize(
    ("make", "now"), [(m, n) for _, m, _, n in SCENARIOS], ids=[s[0] for s in SCENARIOS]
)
def test_each_reproducer_settles_in_a_few_passes(
    make: Callable[[], tuple[NetworkSolver, np.ndarray]], now: tuple[int, int]
) -> None:
    """The residual and the Jacobian evaluation each settle in at most the
    measured count, without the unsettled warning: a Jacobian's first pass
    finds what lags, then Newton (2 to 7); a residual's plain passes go on
    while they contract fast, then Newton (2 to 18, the most of them plain).
    The residual counts also bind _PLAIN_PASS_BUDGET's plateau from above:
    at 100 the loop at 0.5 runs 40 plain passes, at 1000 the loop below 0 K
    runs the cap."""
    s, x = make()
    passes = _counted(s)
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message=".*did not settle", category=RuntimeWarning)
        tear._clear_warm_starts(s.network)  # noqa: SLF001
        s._residuals(x)  # noqa: SLF001
        n_F = passes[0]
        tear._clear_warm_starts(s.network)  # noqa: SLF001
        s._residuals_and_jacobian(x)  # noqa: SLF001
    assert n_F <= now[0], n_F
    assert passes[0] - n_F <= now[1], passes[0] - n_F


@pytest.mark.parametrize("make", [m for _, m, _, _ in SCENARIOS], ids=[s[0] for s in SCENARIOS])
def test_each_reproducers_loop_slopes_match_central_differences_of_a_pass(
    make: Callable[[], tuple[NetworkSolver, np.ndarray]],
) -> None:
    """dG/ds within 1.6e-8 of each row's scale (bound 1e-6) and dG/dx within
    7e-6, the differences' own rounding where the slope is 0 (bound 1e-4),
    at a 1e-5 step."""
    s, x = make()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tear._clear_warm_starts(s.network)  # noqa: SLF001
        err_s, err_x, _ = pass_slope_errors(s, x, rel_step=1e-5)
    assert err_s < 1e-6, err_s
    assert err_x < 1e-4, err_x


def test_a_tank_held_loop_keeps_the_composition_it_holds() -> None:
    """The walled recuperator loop takes no flow from its tank at x0: the
    pass gives back any composition it reads (dG/dY = 1, a free mode), and
    with it the temperature that composition settles at. The step stays out
    of such modes, as the passes did: a least-squares step bought the
    temperature's residual with 0.56 % of the loop's mass moved between
    species."""
    s, x = _walled("recuperator")()
    air = np.asarray(tear._AIR)  # noqa: SLF001
    ctx = EvalContext()
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message=".*did not settle", category=RuntimeWarning)
        s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
    for nid in ("N1", "N2", "A3"):
        assert np.max(np.abs(np.asarray(ctx.nodes[nid].Y) - air)) < 1e-14, nid


def _gas_loop() -> LaggedLoop:
    return LaggedLoop({"D"}, set(), set(), {}, 10, (0, 1), 2)


@pytest.mark.parametrize(
    ("T_read", "T_out", "T_new", "kept"),
    [
        (200.0, 100.0, -50.0, False),  # a gas state the step would take below 0 K
        (-50.0, -100.0, -250.0, True),  # already below 0 K (#1505)
        (50.0, -100.0, -550.0, True),  # crossed 0 K on this pass
        (-50.0, 100.0, 550.0, True),  # crossed back above 0 K
        (200.0, 100.0, float("nan"), False),  # not finite
    ],
)
def test_a_newton_point_is_refused_only_where_it_leaves_the_gas_range(
    T_read: float, T_out: float, T_new: float, kept: bool
) -> None:
    """#1494's guard, kept: a step that takes a lagged Tt that both the read
    and the pass's state hold above 0 K to or below it is not taken (the
    next pass reads the pass's own state). A state at or below 0 K on either
    side has no gas range to keep (#1505)."""
    loop = _gas_loop()
    s = np.array([T_new, 0.5, 0.5])
    assert loop.gas_point(s, np.array([T_read, 0.5, 0.5]), np.array([T_out, 0.5, 0.5])) is kept


def test_the_lagged_vector_round_trips_through_the_states() -> None:
    """A tear lags in its composition only, a film gas in both; of each
    composition only the species present are unknowns."""
    loop = LaggedLoop({"A", "B"}, {"film:p"}, {"B"}, {"A": 4}, 10, (0, 2), 3)
    nodes = {
        "A": NodeDerived(Tt=500.0, Y=[0.2, 0.0, 0.8]),
        "B": NodeDerived(Tt=600.0, Y=[0.3, 0.0, 0.7]),
    }
    films = {"film:p": (400.0, [0.1, 0.0, 0.9])}
    v = loop.vector(nodes, films)
    assert v is not None
    np.testing.assert_array_equal(v, [500.0, 0.2, 0.8, 0.3, 0.7, 400.0, 0.1, 0.9])
    n2, f2 = loop.with_vector(v + 1.0, nodes, films)
    assert n2["A"].Tt == 501.0 and n2["B"].Tt == 600.0  # the tear's Tt is the unknown's
    assert n2["A"].Y == [1.2, 0.0, 1.8]  # the absent species stays 0
    assert f2["film:p"][0] == 401.0
    seeds = loop.seeds()
    assert seeds["A"][4]["Pt"] == 1.0  # its own Pt unknown
    assert seeds["A"][10]["T"] == 1.0  # A's Tt column
    np.testing.assert_array_equal(seeds["A"][12]["Y"], [0.0, 0.0, 1.0])  # A's species 2
    assert all(p["T"] == 0.0 for p in seeds["B"].values())  # B has no Tt column


def test_a_residual_turns_to_newton_once_its_plain_passes_would_run_long() -> None:
    """_PLAIN_PASS_BUDGET's plateau from below (its scan): stress random 29
    solves with 36 relay-carrying passes (299 plain) at budgets 5 to 100,
    with 112 (114 plain) at 1 and 3, where a residual turns to Newton on
    loops its plain passes settle cheaper (1.55 s against 1.16 s)."""
    import sys
    from pathlib import Path

    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "stress"))
    from networks import FAMILIES

    net, _ = FAMILIES["random"](29)
    s = NetworkSolver(net)
    s.homotopy_retry = True
    s.bc_ramp_retry = True
    relay = [0]
    inner = s._propagate_pass  # noqa: SLF001

    def counted(*a: object, **k: object) -> object:
        relay[0] += bool(a[3])
        return inner(*a, **k)

    s._propagate_pass = counted  # type: ignore[method-assign]  # noqa: SLF001
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=20.0)
    assert r["__success__"], r["__message__"]
    assert relay[0] <= 60, relay[0]
