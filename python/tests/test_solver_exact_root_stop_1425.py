"""The root solve stops once hybr probes round-off at an exact root (#1425).

MINPACK's hybr stops when its trust radius falls below xtol |x| or F is
exactly 0. At a root whose residual sits at round-off, its steps succeed or
fail on noise, so it can go on for many evaluations: on the C3X example 28 of
140 residual evaluations came after |F| had reached 1e-12. The primary root
phase now ends once the best iterate meets the verdict's exact-root rule
(|F| <= _EXACT_ROOT_TOL) and an evaluation lies within _EXACT_ROOT_STEP of
it. The step test keeps a singular root, where |F| is small long before the
weakly determined unknown is, converging as before.
"""

import importlib.util
import sys
import warnings
from pathlib import Path

import pytest
from test_lossless_loop_988 import _between

from combaero.network import NetworkSolver, PressureLossElement
from combaero.network import solver as solver_module
from combaero.network.pressure_loss import ConstantFractionLoss

REPO = Path(__file__).resolve().parents[2]


def _solve_counting(solve, monkeypatch: pytest.MonkeyPatch):  # noqa: ANN001, ANN202
    count = [0]
    inner = solver_module.NetworkSolver._residuals_and_jacobian

    def counted(self, x, *, compute_jacobian=True):  # noqa: ANN001, ANN202
        count[0] += 1
        return inner(self, x, compute_jacobian=compute_jacobian)

    monkeypatch.setattr(solver_module.NetworkSolver, "_residuals_and_jacobian", counted)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        sol = solve()
    return sol, count[0]


def _stress_network(family: str, seed: int):  # noqa: ANN202
    sys.path.insert(0, str(REPO / "scripts" / "stress"))
    from networks import FAMILIES

    return FAMILIES[family](seed)[0]


def test_a_root_at_round_off_ends_the_solve(monkeypatch: pytest.MonkeyPatch) -> None:
    """The stress sweep's effusion network, seed 28, reaches |F| = 1.7e-18 on
    its fourth evaluation; hybr then went on for 10 more (14 in all)."""
    sol, n_eval = _solve_counting(
        lambda: NetworkSolver(_stress_network("effusion", 28)).solve(), monkeypatch
    )
    assert sol["__success__"]
    assert sol["__final_norm__"] <= 1e-12
    assert n_eval <= 6


def test_a_singular_root_converges_as_before() -> None:
    """A fraction loss in parallel with a lossless link at 1 kPa: the loss
    element's flow (truly 0) enters its residual only quadratically, so |F|
    reaches 1e-12 with that flow still at 2e-4 of the through flow, and hybr
    goes on converging with steps of 1e-6 and more. Stopping on |F| alone
    returned 2.3e-4; with the step test the stop waits for main's point,
    1.07e-5. The step bound's upper edge: 1e-6 gives 1.14e-5, 3e-6 2.0e-5,
    1e-5 2.8e-5 (#1425)."""
    g = _between(("l", "p1", "p2"))
    g.add_element(
        PressureLossElement("pl", "p1", "p2", correlation=ConstantFractionLoss(xi=0.01, m_ref=0.05))
    )
    g.nodes["out"].Pt = 1e3
    g.nodes["in"].Pt = 2e3
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        sol = NetworkSolver(g).solve()
    assert sol["__success__"]
    assert abs(sol["pl.m_dot"]) < 1.5e-5 * sol["l.m_dot"]


@pytest.mark.slow
def test_the_c3x_run_158_solve_stops_at_round_off(monkeypatch: pytest.MonkeyPatch) -> None:
    """The C3X example's run 158 (untuned, cold), under the suite's strict
    solver mode: 65 residual evaluations without the stop or with a step
    bound of 1e-14, 56 with the bound on its plateau (1e-10 .. 1e-6). (58 and
    49 without strict mode.)"""
    spec = importlib.util.spec_from_file_location(
        "c3x_1425", REPO / "python" / "examples" / "papers" / "hylton1983_c3x_vane.py"
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    (sol, _), n_eval = _solve_counting(lambda: mod.solve(158), monkeypatch)
    assert sol["__success__"]
    assert n_eval <= 60


def test_a_finite_difference_jacobian_keeps_its_own_stop() -> None:
    """Without the analytic Jacobian hybr probes each column within sqrt(eps)
    of the iterate, inside the step bound, so the stop is not armed there.
    With it armed, this singular root (1 kPa, xi 0.001, m_ref 0.5) stopped at
    a loss-element flow of 1.9e-3 of the through flow; main 7.7e-8 (#1426
    review round 2)."""
    g = _between(("l", "p1", "p2"))
    g.add_element(
        PressureLossElement("pl", "p1", "p2", correlation=ConstantFractionLoss(xi=0.001, m_ref=0.5))
    )
    g.nodes["out"].Pt = 1e3
    g.nodes["in"].Pt = 2e3
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        sol = NetworkSolver(g).solve(use_jac=False)
    assert sol["__success__"]
    assert abs(sol["pl.m_dot"]) < 1e-5 * sol["l.m_dot"]
