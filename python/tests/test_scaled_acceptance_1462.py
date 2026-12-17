"""A converged solve must satisfy the per-row scaled residual gate (#1462).

MINPACK hybr reports success on its trust-region step test (delta <= xtol |x|)
and never checks |F|. When the scaled Jacobian reaches ~1e9 (a crossflow
segment at a 1e-3 Pa drive on 20 bar, stress jet_chain 8 and 15), hybr stops
on default xtol at max|F / D_f(x)| = 1.35-1.72 while unscaled |F| =
1.3e-4..2.6e-4 passes _RESIDUAL_TOL (1e-3) and the exact linear model passes
_root_unreached.

A success now requires max|F_i / D_f(x)[i]| <= _SCALED_ACCEPT_TOL (1e-5),
with row scales built at the candidate point x (start-independent). When a
root finder stops above it, up to 3 exact-Jacobian Newton steps run first,
followed by one tight-xtol (1e-12) hybr pass only if still above tol. If cut
short by timeout, the outcome is TIMEOUT (not RESIDUAL_TOO_LARGE) and the
point is not marked polished so a later fallback with remaining budget can
still polish it; if still above without timeout, the solve is demoted to
RESIDUAL_TOO_LARGE naming the worst row.

Edge bindings (see _SCALED_ACCEPT_TOL comment in solver.py):
- Upper edge (> 1e-5): series 4 (1.88e-5 unpolished) fails at >= 3e-5, and
  random 5 (1.79e-4 unpolished) fails at >= 3e-4.
- Lower cost/path edge (< 1e-5): jet_chain 8 (6.52e-7 after primary polish)
  spills out of primary polish into LM fallback at <= 5e-7.
- Lower verdict edge (<= 1e-8): jet_chain 14, 15, and 20 are demoted to
  RESIDUAL_TOO_LARGE even after LM fallback.
"""

from __future__ import annotations

import sys
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pytest

import combaero.network.solver as solver_mod
from combaero.network import NetworkSolver, SolveOutcome

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "stress"))
from networks import FAMILIES  # noqa: E402


def _solve_family(
    family: str,
    seed: int,
    monkeypatch: pytest.MonkeyPatch,
    *,
    auto_retry: bool = True,
    x0: np.ndarray | None = None,
) -> tuple[NetworkSolver, dict[str, Any]]:
    t_frozen = solver_mod.time.time()
    monkeypatch.setattr(solver_mod.time, "time", lambda: t_frozen)
    monkeypatch.setattr(solver_mod.time, "perf_counter", lambda: t_frozen)
    net, _ = FAMILIES[family](seed)
    solver = NetworkSolver(net)
    solver.homotopy_retry = True
    solver.bc_ramp_retry = True
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res = solver.solve(x0=x0, timeout=20.0, auto_retry=auto_retry)
    return solver, res


def _max_scaled_residual(solver: NetworkSolver, x: np.ndarray) -> float:
    res = np.asarray(solver._residuals(x), dtype=float)  # noqa: SLF001
    scales = solver._build_residual_scales(x)  # noqa: SLF001
    return float(np.max(np.abs(res / scales)))


@pytest.mark.parametrize("seed", [8, 14, 15, 20, 31])
def test_jet_chain_seeds_converge_below_scaled_tolerance(
    seed: int,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Every jet_chain seed that main reported converged at s_sol = 1.8e-3..1.72
    now polishes to a genuine root with max|F_i / D_f(x)[i]| <= 1e-5.

    Falsification:
    - On main (without the gate/polish), all five fail (s_sol = 1.35, 3.37e-3,
      1.72, 0.319, 1.82e-3).
    - Lower verdict edge (<= 1e-8): fails seeds 14, 15, and 20 (refused).
    """
    solver, r = _solve_family("jet_chain", seed, monkeypatch)
    assert r["__success__"], r["__message__"]
    x = np.asarray(r["__x_solution__"], dtype=float)
    s_sol = _max_scaled_residual(solver, x)
    assert s_sol <= 1e-5, f"jet_chain({seed}) scaled residual {s_sol:.3e} > 1e-5"
    assert s_sol <= solver_mod._SCALED_ACCEPT_TOL  # noqa: SLF001


@pytest.mark.parametrize(("family", "seed"), [("random", 5), ("series", 4)])
def test_upper_edge_premature_stops_are_polished(
    family: str,
    seed: int,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Premature stops above 1e-5 polish to s_sol <= 1e-5:
    - series(4) sits at s_sol = 1.88e-5 unpolished -> binds >= 3e-5.
    - random(5) sits at s_sol = 1.79e-4 unpolished -> binds >= 3e-4.
    """
    solver, r = _solve_family(family, seed, monkeypatch)
    assert r["__success__"], r["__message__"]
    x = np.asarray(r["__x_solution__"], dtype=float)
    s_sol = _max_scaled_residual(solver, x)
    assert s_sol <= 1e-5, f"{family}({seed}) scaled residual {s_sol:.3e} > 1e-5"
    assert s_sol <= solver_mod._SCALED_ACCEPT_TOL  # noqa: SLF001


def test_lower_cost_path_edge_jet_chain_8_finishes_in_primary_polish_without_lm_fallback(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Cost/path lower edge (NOT a verdict edge; the verdict edge is 1e-8,
    bound by test_jet_chain_seeds_converge_below_scaled_tolerance).

    jet_chain(8) reaches s_sol = 6.52e-7 in primary polish without LM fallback.
    At _SCALED_ACCEPT_TOL <= 5e-7 it spills out of primary polish into LM
    fallback."""
    _, r = _solve_family("jet_chain", 8, monkeypatch, auto_retry=False)
    assert r["__success__"], r["__message__"]
    assert "LM fallback" not in str(r["__message__"]), r["__message__"]


@pytest.mark.parametrize(
    ("family", "seed", "scale_factor"),
    [("jet_chain", 31, 100.0), ("jet_chain", 8, 1e4)],
)
def test_warm_start_with_inflated_mdot_is_judged_on_solution_scales(
    family: str,
    seed: int,
    scale_factor: float,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Inflating .m_dot in x0 inflates inv_D_f(x0)'s mass-flow scale so an
    x0-scaled gate at 1e-5 accepts jet_chain(31) x100 at s_sol = 1.24e-4 and
    jet_chain(8) x1e4 at s_sol = 7.9e-3 without polishing. Because the gate
    uses D_f(x) at the candidate point rather than D_f(x0), both polish to
    s_sol <= 1e-5 (falsified when replacing candidate scales with D_f)."""
    solver_cold, r_cold = _solve_family(family, seed, monkeypatch)
    assert r_cold["__success__"], r_cold["__message__"]
    x_warm = np.asarray(r_cold["__x_solution__"], dtype=float).copy()
    for i, name in enumerate(solver_cold.unknown_names):
        if name.endswith(".m_dot") or ".m_dot_" in name:
            x_warm[i] *= scale_factor
    solver_warm, r_warm = _solve_family(family, seed, monkeypatch, x0=x_warm)
    assert r_warm["__success__"], r_warm["__message__"]
    x = np.asarray(r_warm["__x_solution__"], dtype=float)
    s_sol = _max_scaled_residual(solver_warm, x)
    assert s_sol <= 1e-5, f"{family}({seed}) warm x{scale_factor:g} s_sol {s_sol:.3e} > 1e-5"
    assert s_sol <= solver_mod._SCALED_ACCEPT_TOL  # noqa: SLF001


def _solve_jet_chain_8_with_clock_jump_on_first_polish(
    monkeypatch: pytest.MonkeyPatch,
    *,
    timeout: float,
    jump_to: float,
) -> tuple[NetworkSolver, dict[str, Any], bool]:
    """Run jet_chain(8) (auto_retry=False) with a frozen clock that jumps to
    jump_to on the first residual/Jacobian evaluation after primary hybr
    returns (i.e. inside the first scaled polish pass)."""
    clock = [0.0]
    monkeypatch.setattr(solver_mod.time, "time", lambda: clock[0])
    monkeypatch.setattr(solver_mod.time, "perf_counter", lambda: clock[0])

    orig_root = solver_mod.root
    primary_done = [False]
    jumped = [False]

    def _track_primary(*args: Any, **kwargs: Any) -> Any:
        res = orig_root(*args, **kwargs)
        if not primary_done[0] and kwargs.get("method") == "hybr":
            primary_done[0] = True
        return res

    monkeypatch.setattr(solver_mod, "root", _track_primary)

    net, _ = FAMILIES["jet_chain"](8)
    solver = NetworkSolver(net)
    orig_rj = solver._residuals_and_jacobian  # noqa: SLF001

    def _jump_in_polish(*args: Any, **kwargs: Any) -> Any:
        if primary_done[0] and not jumped[0]:
            jumped[0] = True
            clock[0] = jump_to
        return orig_rj(*args, **kwargs)

    monkeypatch.setattr(solver, "_residuals_and_jacobian", _jump_in_polish)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = solver.solve(timeout=timeout, auto_retry=False)
    return solver, r, jumped[0]


def test_polish_timeout_reports_timeout_not_residual_too_large(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """When the scaled polish is cut short by the solve timeout and no
    remaining budget exists for LM fallback, the outcome must be TIMEOUT
    (never RESIDUAL_TOO_LARGE), the message must say the polish was cut short
    and report max|F/D_f|, and the best point must be kept."""
    _, r, jumped = _solve_jet_chain_8_with_clock_jump_on_first_polish(
        monkeypatch, timeout=0.4, jump_to=0.30
    )
    assert jumped, "expected scaled polish to start on jet_chain(8)"
    assert not r["__success__"], r["__message__"]
    assert r["__outcome__"] == SolveOutcome.TIMEOUT, r["__outcome__"]
    msg = str(r["__message__"])
    assert "polish" in msg.lower() and "timeout" in msg.lower(), msg
    assert "max|F/D_f|" in msg, msg
    assert float(r["__final_norm__"]) <= 1e-3
    assert np.all(np.isfinite(r["__x_solution__"]))


def test_cut_short_polish_does_not_block_lm_fallback_polish(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """When the primary polish is cut short at the 65% hybr budget (13.05 s of
    20 s), _polished_x must NOT be marked so the LM fallback's remaining 6.95 s
    budget can still polish best_x to convergence instead of ending as TIMEOUT
    with time left (falsified against 792b6522)."""
    solver, r, jumped = _solve_jet_chain_8_with_clock_jump_on_first_polish(
        monkeypatch, timeout=20.0, jump_to=13.05
    )
    assert jumped, "expected primary scaled polish to start on jet_chain(8)"
    assert r["__outcome__"] != SolveOutcome.TIMEOUT, r["__message__"]
    assert r["__success__"], r["__message__"]
    x = np.asarray(r["__x_solution__"], dtype=float)
    assert _max_scaled_residual(solver, x) <= 1e-5


def test_unpolishable_scaled_residual_is_demoted_naming_worst_row(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """When a point stays above _SCALED_ACCEPT_TOL after polish (and LM
    fallback cannot beat it either), the solve is demoted to
    RESIDUAL_TOO_LARGE and its message names the row with the largest scaled
    residual. LM fallback must not re-accept the demoted point."""
    # Below the ~6.9e-8 floor that both polish and LM reach on jet_chain(15).
    monkeypatch.setattr(solver_mod, "_SCALED_ACCEPT_TOL", 1e-9)
    _, r = _solve_family("jet_chain", 15, monkeypatch, auto_retry=False)
    assert not r["__success__"], r["__message__"]
    assert r["__outcome__"] == SolveOutcome.RESIDUAL_TOO_LARGE
    msg = str(r["__message__"])
    assert "max|F/D_f|" in msg, msg
    assert "CrossflowSegmentElement 's1'" in msg, msg
    assert "[mdot]" in msg, msg


def _hybr_polish_calls(monkeypatch: pytest.MonkeyPatch) -> list[int]:
    """Counts root() calls made with the polish's tight xtol."""
    calls = [0]
    orig = solver_mod.root

    def counting(*args: Any, **kwargs: Any) -> Any:
        if (kwargs.get("options") or {}).get("xtol") == solver_mod._SCALED_POLISH_XTOL:  # noqa: SLF001
            calls[0] += 1
        return orig(*args, **kwargs)

    monkeypatch.setattr(solver_mod, "root", counting)
    return calls


@pytest.mark.parametrize(("family", "seed"), [("impingement", 18), ("jet_chain", 15)])
def test_newton_polish_steps_reach_tol_without_hybr(
    family: str, seed: int, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The Newton polish carries these to the tolerance with no hybr polish
    (_NEWTON_POLISH_STEPS scan): impingement 18 is the cost case (2.56 s with
    hybr only, 1.61 s with Newton), jet_chain 15 needs the third step (it
    falls through to hybr at 2 steps or fewer)."""
    calls = _hybr_polish_calls(monkeypatch)
    solver, res = _solve_family(family, seed, monkeypatch)
    assert res["__success__"], res.get("__message__")
    x = np.asarray(res["__x_solution__"], dtype=float)
    assert _max_scaled_residual(solver, x) <= 1e-5
    assert calls[0] == 0, f"{family} {seed}: {calls[0]} hybr polish call(s)"
