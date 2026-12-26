"""The Newton homotopy again, with the time that the boundary ramp leaves.

With the ramp to follow the homotopy has 3 s, so that the ramp has time. Where
the ramp failed quickly the solve gave up with most of its time unused, on
networks that the homotopy solves by itself.
"""

from __future__ import annotations

import warnings
from typing import Any

import pytest
from test_jet_impulse_static_1562 import _net

from combaero.network import NetworkSolver


@pytest.mark.slow
def test_a_network_the_homotopy_needs_more_time_for() -> None:
    """Four holes of 60 mm against the main flow; the homotopy alone solves it
    in 3 s, with the ramp switched on it was given up after 7 of 60 s."""
    s = NetworkSolver(_net(0.06, 180.0, p_gas=120_050.0))
    s.homotopy_retry = s.bc_ramp_retry = True
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=120.0)
    assert r["__success__"], r["__message__"]


@pytest.mark.parametrize(
    ("cut_short", "timeout", "ramp_solves", "runs"),
    [
        (True, 60.0, False, 2),
        (True, 60.0, True, 1),
        (False, 60.0, False, 1),
        (True, None, False, 1),
    ],
    ids=["again", "ramp solved it", "not held back", "no timeout"],
)
def test_when_it_runs_again(
    monkeypatch: pytest.MonkeyPatch,
    cut_short: bool,
    timeout: float | None,
    ramp_solves: bool,
    runs: int,
) -> None:
    s = NetworkSolver(_net(0.02, 30.0))
    s.homotopy_retry = s.bc_ramp_retry = True
    failed: dict[str, Any] = {"__success__": False, "__converged__": False, "__message__": "no"}
    budgets: list[float | None] = []

    def homotopy(sol: dict, *_: Any) -> dict:
        budgets.append(s.homotopy_budget)
        s._homotopy_cut_short = cut_short
        return sol

    monkeypatch.setattr(s, "_solve_flow_retries", lambda **_: dict(failed))
    monkeypatch.setattr(s, "_newton_homotopy_retry", homotopy)
    monkeypatch.setattr(s, "_bc_ramp_retry", lambda sol, *_: {**sol, "__success__": ramp_solves})
    before = s.homotopy_budget
    r = s.solve(timeout=timeout)
    assert len(budgets) == runs
    assert budgets[0] == 3.0
    assert budgets[1:] == [None] * (runs - 1)
    assert s.homotopy_budget == before
    assert r["__success__"] is ramp_solves
