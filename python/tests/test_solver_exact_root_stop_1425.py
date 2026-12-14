"""The root solve stops at the exact-root tolerance (#1425).

MINPACK's hybr stops when its trust radius falls below xtol |x| or F is
exactly 0. At a root whose residual sits at round-off, its steps succeed or
fail on noise, so it can go on for many evaluations: on the C3X example 28 of
140 residual evaluations came after |F| had reached 1e-12, where the verdict
(``|F| <= _EXACT_ROOT_TOL``) already counts the solve as converged. The
primary root phase now ends at the first iterate that meets that rule.
"""

import sys
import warnings
from pathlib import Path

import pytest

from combaero.network import NetworkSolver
from combaero.network import solver as solver_module


def _stress_network(family: str, seed: int):  # noqa: ANN202
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "stress"))
    from networks import FAMILIES

    return FAMILIES[family](seed)[0]


def _solve_counting(net, monkeypatch: pytest.MonkeyPatch) -> tuple[dict, int]:  # noqa: ANN001
    count = [0]
    inner = solver_module.NetworkSolver._residuals_and_jacobian

    def counted(self, x, *, compute_jacobian=True):  # noqa: ANN001, ANN202
        count[0] += 1
        return inner(self, x, compute_jacobian=compute_jacobian)

    monkeypatch.setattr(solver_module.NetworkSolver, "_residuals_and_jacobian", counted)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        sol = NetworkSolver(net).solve()
    return sol, count[0]


def test_a_root_at_round_off_ends_the_solve(monkeypatch: pytest.MonkeyPatch) -> None:
    """The stress sweep's effusion network, seed 28, reaches |F| at round-off
    on its fourth evaluation; hybr then went on for 10 more (14 in all)."""
    sol, n_eval = _solve_counting(_stress_network("effusion", 28), monkeypatch)
    assert sol["__success__"]
    assert sol["__final_norm__"] <= 1e-12
    assert n_eval <= 6
