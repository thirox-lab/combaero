"""A converged solve must satisfy the per-row scaled residual gate (#1462).

MINPACK hybr reports success on its trust-region step test (delta <= xtol |x|)
and never checks |F|. When the scaled Jacobian reaches ~1e9 (a crossflow
segment at a 1e-3 Pa drive on 20 bar, stress jet_chain 8 and 15), hybr stops
on default xtol at max|F / D_f| = 1.7-2.4 while unscaled |F| = 1.3e-4..2.6e-4
passes _RESIDUAL_TOL (1e-3) and the exact linear model passes _root_unreached.

A success now requires max|F_i / D_f[i]| <= _SCALED_ACCEPT_TOL (1e-4). When a
root finder stops above it, one tight-xtol (1e-12) hybr polish pass runs from
best_x within the remaining timeout; if still above, the solve is demoted to
RESIDUAL_TOO_LARGE naming the worst row.

Plateau bindings (see _SCALED_ACCEPT_TOL comment in solver.py):
- Upper edge (>= 1e-2): jet_chain 14 (3.50e-3) and 31 (3.44e-3) pass unpolished
  and fail the <= 1e-4 scaled residual assertion.
- Lower edge (<= 1e-8): jet_chain 14, 15, and 20 are demoted even after LM
  fallback and fail __success__.
- Primary polish lower edge (<= 1e-6): jet_chain 8 (1.06e-6) and 20 (1.47e-6)
  spill out of primary polish into LM fallback.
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


def _solve_jet_chain(
    seed: int,
    monkeypatch: pytest.MonkeyPatch,
    *,
    auto_retry: bool = True,
) -> tuple[NetworkSolver, dict[str, Any]]:
    t_frozen = solver_mod.time.time()
    monkeypatch.setattr(solver_mod.time, "time", lambda: t_frozen)
    monkeypatch.setattr(solver_mod.time, "perf_counter", lambda: t_frozen)
    net, _ = FAMILIES["jet_chain"](seed)
    solver = NetworkSolver(net)
    solver.homotopy_retry = True
    solver.bc_ramp_retry = True
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res = solver.solve(timeout=20.0, auto_retry=auto_retry)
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
    """Every jet_chain seed that main reported converged at s = 1.8e-3..1.72
    now polishes to a genuine root with max|F_i / D_f[i]| <= 1e-4.

    Falsification:
    - On main (without the gate/polish), all five fail (s = 1.35, 3.37e-3,
      1.72, 0.319, 1.82e-3).
    - Raising _SCALED_ACCEPT_TOL to 1e-2 fails seeds 14 and 31 (unpolished).
    - Lowering _SCALED_ACCEPT_TOL to 1e-8 fails seeds 14, 15, and 20 (refused).
    """
    solver, r = _solve_jet_chain(seed, monkeypatch)
    assert r["__success__"], r["__message__"]
    x = np.asarray(r["__x_solution__"], dtype=float)
    s_sol = _max_scaled_residual(solver, x)
    assert s_sol <= solver_mod._SCALED_ACCEPT_TOL  # noqa: SLF001
    assert s_sol <= 1e-4, f"jet_chain({seed}) scaled residual {s_sol:.3e} > 1e-4"


@pytest.mark.parametrize("seed", [8, 20])
def test_jet_chain_8_and_20_finish_in_primary_polish_without_lm_fallback(
    seed: int,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Seeds 8 (1.06e-6) and 20 (1.47e-6) polish inside the primary hybr phase
    without spilling into LM fallback. Binds the primary-polish lower edge of
    the plateau (at _SCALED_ACCEPT_TOL = 1e-6 both spill into LM fallback)."""
    _, r = _solve_jet_chain(seed, monkeypatch, auto_retry=False)
    assert r["__success__"], r["__message__"]
    assert "LM fallback" not in str(r["__message__"]), r["__message__"]


def test_unpolishable_scaled_residual_is_demoted_naming_worst_row(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """When a point stays above _SCALED_ACCEPT_TOL after polish (and LM
    fallback cannot beat it either), the solve is demoted to
    RESIDUAL_TOO_LARGE and its message names the row with the largest scaled
    residual. LM fallback must not re-accept the demoted point."""
    # Below the ~6.9e-8 floor that both polish and LM reach on jet_chain(15).
    monkeypatch.setattr(solver_mod, "_SCALED_ACCEPT_TOL", 1e-9)
    _, r = _solve_jet_chain(15, monkeypatch, auto_retry=False)
    assert not r["__success__"], r["__message__"]
    assert r["__outcome__"] == SolveOutcome.RESIDUAL_TOO_LARGE
    msg = str(r["__message__"])
    assert "max|F/D_f|" in msg, msg
    assert "CrossflowSegmentElement 's1'" in msg, msg
    assert "[mdot]" in msg, msg
