"""A converged solve must satisfy the per-row scaled residual gate (#1462).

MINPACK hybr reports success on its trust-region step test (delta <= xtol |x|)
and never checks |F|. When the scaled Jacobian reaches ~1e9 (a crossflow
segment at a 1e-3 Pa drive on 20 bar, stress jet_chain 8 and 15), hybr stops
on default xtol at max|F / D_f(x)| = 1.35-1.72 while unscaled |F| =
1.3e-4..2.6e-4 passes _RESIDUAL_TOL (1e-3) and the exact linear model passes
_root_unreached.

A success now requires max|F_i / D_f(x)[i]| <= _SCALED_ACCEPT_TOL (1e-5),
with row scales built at the candidate point x (start-independent). When a
root finder stops above it, one tight-xtol (1e-12) hybr polish pass runs from
best_x within the remaining timeout; if cut short by timeout, the outcome is
TIMEOUT (not RESIDUAL_TOO_LARGE); if still above without timeout, the solve is
demoted to RESIDUAL_TOO_LARGE naming the worst row.

Edge bindings (see _SCALED_ACCEPT_TOL comment in solver.py):
- Upper edge (> 1e-5): series 4 (1.88e-5 unpolished) fails at >= 3e-5, and
  random 5 (1.79e-4 unpolished) fails at >= 3e-4.
- Lower edge (< 1e-5): jet_chain 20 (1.63e-6 after primary polish) spills out
  of primary polish into LM fallback at <= 1e-6; at <= 1e-8, jet_chain 14, 15,
  and 20 are demoted even after LM fallback.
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
    - Lowering _SCALED_ACCEPT_TOL to 1e-8 fails seeds 14, 15, and 20 (refused).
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


def test_lower_edge_jet_chain_20_finishes_in_primary_polish_without_lm_fallback(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """jet_chain(20) reaches s_sol = 1.63e-6 in primary polish without LM
    fallback. Binds the lower edge below 1e-5: at _SCALED_ACCEPT_TOL = 1e-6
    it spills out of primary polish into LM fallback."""
    _, r = _solve_family("jet_chain", 20, monkeypatch, auto_retry=False)
    assert r["__success__"], r["__message__"]
    assert "LM fallback" not in str(r["__message__"]), r["__message__"]


@pytest.mark.parametrize(("family", "seed"), [("jet_chain", 8), ("series", 36)])
def test_warm_start_with_100x_mdot_is_judged_on_solution_scales(
    family: str,
    seed: int,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A 100x-flow warm start inflates inv_D_f(x0)'s mass-flow scale by 100x.
    Because the gate uses D_f(x) at the candidate point rather than D_f(x0),
    the solve is never accepted above _SCALED_ACCEPT_TOL (falsified against
    x0-scaled gate, which accepted jet_chain 8 at s_sol=3.16e-3 and series 36
    at s_sol=3.42e-3 without polishing)."""
    solver_cold, r_cold = _solve_family(family, seed, monkeypatch)
    assert r_cold["__success__"], r_cold["__message__"]
    x_warm = np.asarray(r_cold["__x_solution__"], dtype=float).copy()
    for i, name in enumerate(solver_cold.unknown_names):
        if name.endswith(".m_dot") or ".m_dot_" in name:
            x_warm[i] *= 100.0
    solver_warm, r_warm = _solve_family(family, seed, monkeypatch, x0=x_warm)
    if r_warm["__success__"]:
        x = np.asarray(r_warm["__x_solution__"], dtype=float)
        s_sol = _max_scaled_residual(solver_warm, x)
        assert s_sol <= 1e-5, f"{family}({seed}) warm100x s_sol {s_sol:.3e} > 1e-5"
        assert s_sol <= solver_mod._SCALED_ACCEPT_TOL  # noqa: SLF001


def test_polish_timeout_reports_timeout_not_residual_too_large(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """When the tight-xtol polish is cut short by the solve timeout, the
    outcome must be TIMEOUT (never RESIDUAL_TOO_LARGE), the message must say
    the polish was cut short and report max|F/D_f|, and the best point must be
    kept. Deterministic injection of the jet_chain(8) timeout=0.4 reproducer."""
    clock = [0.0]
    monkeypatch.setattr(solver_mod.time, "time", lambda: clock[0])
    monkeypatch.setattr(solver_mod.time, "perf_counter", lambda: clock[0])

    orig_root = solver_mod.root
    polish_seen = [False]

    def _timeout_on_polish(*args: Any, **kwargs: Any) -> Any:
        opts = kwargs.get("options")
        if (
            kwargs.get("method") == "hybr"
            and isinstance(opts, dict)
            and opts.get("xtol") == solver_mod._SCALED_POLISH_XTOL  # noqa: SLF001
        ):
            polish_seen[0] = True
            # Cross the 65% hybr budget (0.26 s) right as polish begins.
            clock[0] = 0.30
        return orig_root(*args, **kwargs)

    monkeypatch.setattr(solver_mod, "root", _timeout_on_polish)

    net, _ = FAMILIES["jet_chain"](8)
    solver = NetworkSolver(net)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = solver.solve(timeout=0.4, auto_retry=False)

    assert polish_seen[0], "expected scaled polish to be triggered on jet_chain(8)"
    assert not r["__success__"], r["__message__"]
    assert r["__outcome__"] == SolveOutcome.TIMEOUT, r["__outcome__"]
    msg = str(r["__message__"])
    assert "polish" in msg.lower() and "timeout" in msg.lower(), msg
    assert "max|F/D_f|" in msg, msg
    assert float(r["__final_norm__"]) <= 1e-3
    assert np.all(np.isfinite(r["__x_solution__"]))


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
