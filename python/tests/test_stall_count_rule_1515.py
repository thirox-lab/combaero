"""The evaluation-count stall rule beside the wall-clock ones (#1515).

A cold attempt's hybr phase hands over to the LM fallback, and its LM fallback
abandons the attempt, when the best |F| stalls far from the root. The two
wall-clock rules (``_stall_detected``, ``_crawl_too_slow``) let a crawl run as
many evaluations as fit in their 5 s windows: a number set by the machine's
speed. ``_stall_by_count`` ends the same crawls after a number of evaluations,
the same on every machine; the windows stay for genuinely slow evaluations.

Seeded attempts (an explicit x0 or a warm-start seed) run no stall rule, of
either kind: #1515's own reproducer, #1344's rootless start, is one, and its
LM fallback is bounded only by MINPACK (maxiter) there.
"""

from __future__ import annotations

import sys
import time
import types
import warnings
from pathlib import Path
from typing import Any

import pytest

from combaero.network import (
    ChannelElement,
    CrossflowSegmentElement,
    FlowNetwork,
    NetworkSolver,
)
from combaero.network import solver as solver_mod
from combaero.network.solver import (
    _STALL_COUNT_EVALS,
    _STALL_COUNT_MIN_REL,
    _stall_by_count,
)


def _trace(bests: list[float]) -> list[tuple[float, float]]:
    # times are never read by the count rule: all at 0
    return [(0.0, b) for b in bests]


def test_a_far_plateau_stalls_after_n_evaluations() -> None:
    n = _STALL_COUNT_EVALS
    assert not _stall_by_count(_trace([10.0] * n), tol=1e-3)
    assert _stall_by_count(_trace([10.0] * (n + 1)), tol=1e-3)


def test_progress_of_the_fraction_over_n_evaluations_is_not_a_stall() -> None:
    n, f = _STALL_COUNT_EVALS, _STALL_COUNT_MIN_REL
    step = (1.0 - 2.0 * f) ** (1.0 / n)  # 2f per n evaluations
    assert not _stall_by_count(_trace([10.0 * step**i for i in range(3 * n)]), tol=1e-3)
    step = (1.0 - 0.5 * f) ** (1.0 / n)  # f/2 per n evaluations
    assert _stall_by_count(_trace([10.0 * step**i for i in range(3 * n)]), tol=1e-3)


def test_the_count_rule_never_fires_near_the_root() -> None:
    """Below 100 x tol, as ``_crawl_too_slow``: the time rules' near-root
    plateau and crawl tests own that region."""
    assert not _stall_by_count(_trace([0.09] * (5 * _STALL_COUNT_EVALS)), tol=1e-3)


def _stress(family: str, seed: int) -> FlowNetwork:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "stress"))
    from networks import FAMILIES

    return FAMILIES[family](seed)[0]


def _solve_stress(
    family: str, seed: int, monkeypatch: pytest.MonkeyPatch, *, frozen: bool, **kw: Any
) -> tuple[dict[str, Any], list[int], dict[str, int]]:
    """Solve a stress draw as scripts/stress/run.py does (lenient, homotopy and
    BC-ramp retries, 20 s). Returns the result, the phase lengths at which the
    count rule fired, and the residual and Jacobian evaluation counts.

    ``frozen`` stops the solver's clock: no time rule and no timeout can fire,
    a machine of unbounded speed. Only evaluation counts end a phase."""
    if frozen:
        clock = types.SimpleNamespace(
            perf_counter=lambda: 0.0, time=lambda: 0.0, strftime=time.strftime
        )
        monkeypatch.setattr(solver_mod, "time", clock)
    fired: list[int] = []
    rule = solver_mod._stall_by_count

    def spy(samples: list[tuple[float, float]], *a: Any, **k: Any) -> bool:
        hit = rule(samples, *a, **k)
        if hit:
            fired.append(len(samples))
        return hit

    monkeypatch.setattr(solver_mod, "_stall_by_count", spy)
    counts = {"F": 0, "J": 0}
    evaluate = NetworkSolver._residuals_and_jacobian

    def counted(self: NetworkSolver, x: Any, *, compute_jacobian: bool = True) -> Any:
        counts["J" if compute_jacobian else "F"] += 1
        return evaluate(self, x, compute_jacobian=compute_jacobian)

    monkeypatch.setattr(NetworkSolver, "_residuals_and_jacobian", counted)
    s = NetworkSolver(_stress(family, seed))
    s.raise_internal_errors = False
    s.homotopy_retry = True
    s.bc_ramp_retry = True
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=20.0, **kw)
    return r, fired, counts


def test_a_fast_hybr_that_recovers_is_not_cut(monkeypatch: pytest.MonkeyPatch) -> None:
    """The plateau's lower edge in N and upper edge in f. legacy_tee 40's
    hybr runs 1,081 evaluations in 0.3 s, stalled for about 100 near its
    600th, and then goes on from |F| 0.57 to 2.7e-3: the LM fallback lands on
    the junction's inconsistent root, the outcome main has. Cutting that hybr
    turns the outcome into a stall of every rung ("timeout"): at f = 0.03
    N = 75 does, N = 100 not; at N = 200 f = 0.5 does, f = 0.3 not (those two
    hold by the 10-evaluation check cadence: the true edges are just above N
    100 and just below f 0.3). The clock is frozen, so no time rule decides."""
    r, fired, _ = _solve_stress("legacy_tee", 40, monkeypatch, frozen=True)
    assert fired == [], f"the count rule cut a recovering hybr at {fired}"
    assert r["__outcome__"] == "inconsistent"


def test_a_flat_lm_fallback_ends_after_a_bounded_count_on_any_clock(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Machine independence. effusion 33 stalls. With the clock frozen (a
    machine of unbounded speed) and no count rule the solve takes 569 residual
    evaluations. With the rule the phase ends about N evaluations on, on every
    machine; the warm-start retry then converges to the same root. (effusion
    19, 3,629 evaluations, was the draw here until #1535, bleed_station 26,
    1,253, until #1634: they no longer stall.) Started cold: since #1640 a chain
    takes the proxy first, and never comes here. With round ducts of the same
    area: since #1671 no flat one of 240 draws stalls like this."""

    def old_start() -> None:
        monkeypatch.setattr(CrossflowSegmentElement, "prefers_warm_start", False)
        build = _stress

        def round_ducts(family: str, seed: int) -> FlowNetwork:
            g = build(family, seed)
            for e in g.elements.values():
                if isinstance(e, ChannelElement):
                    e.Dh = e.diameter
            return g

        monkeypatch.setattr(sys.modules[__name__], "_stress", round_ducts)

    old_start()
    r, fired, counts = _solve_stress("effusion", 33, monkeypatch, frozen=True)
    assert r["__outcome__"] == "converged"
    assert fired and fired[0] <= 1.25 * _STALL_COUNT_EVALS  # 209 measured
    assert counts["F"] < 2 * _STALL_COUNT_EVALS, counts  # 243 measured
    monkeypatch.undo()
    old_start()
    real, _, _ = _solve_stress("effusion", 33, monkeypatch, frozen=False)
    assert real["__outcome__"] == "converged"
    x, x_real = r["__x_solution__"], real["__x_solution__"]
    assert len(x) == len(x_real)
    assert all(abs(a - b) <= 1e-9 * max(abs(b), 1.0) for a, b in zip(x, x_real, strict=True))


def test_a_crawl_is_cut_before_the_time_rule_would_cut_it(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The plateau's upper edge in N and lower edge in f, on a slow crawl
    (tee3 31), the clock frozen. 504 evaluations is where the projected-time
    rule ended the scan's crawl (tee3 28, which no longer crawls since its
    source mixes its backflow, #1263). The count rule must end this one
    first: it does at N = 400 (479) and f = 0.003 (419), no longer at N = 500
    (579) or f = 0.001 (529)."""
    r, fired, _ = _solve_stress("tee3", 31, monkeypatch, frozen=True)
    assert r["__outcome__"] == "no_progress"
    assert fired and min(fired) <= 504, fired  # 279 measured
