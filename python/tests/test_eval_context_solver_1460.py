"""Tests for per-evaluation EvalContext isolation on NetworkSolver (#1460 step 2a).

Pins three invariants:
1. Residual and Jacobian evaluations (eager, residual-only, and deferred
   assembly) mutate no attribute on NetworkSolver outside the explicit
   allow-list (``_deferred_jacobian``, deferred to step 2d), and leave
   ``_last_solve_ctx`` pointing to the same object.
2. After ``solve()``, evaluating F and J at a point other than ``x_root``
   gives bitwise identical results to a fresh solver (once step-4 Fanno
   element warm starts are cleared).
3. Evaluation error locations (``where`` in ``__caught_exceptions__``) never
   leak across evaluations or solves: on ``ejector/2``, a second solve after
   a 2 % inlet-Pt bump reports the exact same locations as a fresh solver.
"""

from __future__ import annotations

import copy
import sys
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from combaero.network import NetworkSolver, PressureBoundary
from combaero.network.solver import _KERNEL_WARM_STARTS

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "stress"))
from networks import FAMILIES  # noqa: E402

# The one solver attribute _residuals_and_jacobian writes: the deferred Jacobian,
# a memo keyed on the exact x of the residual it belongs to (#1460 2d).
ALLOWED_SOLVER_MUTATIONS: frozenset[str] = frozenset({"_deferred_jacobian"})

SNAPSHOT_CASES: list[tuple[str, int]] = [
    ("hotcold", 0),
    ("random", 0),
    ("impingement", 0),
    ("effusion", 0),
    ("tee3", 0),
    ("fuel_controller", 0),
]

FJ_REUSE_CASES: list[tuple[str, int]] = [
    ("series", 0),
    ("tee3", 0),
    ("ideal_nport", 0),
    ("splitter", 0),
    ("hotcold", 0),
    ("random", 0),
    ("impingement", 0),
    ("effusion", 0),
    ("fuel_controller", 0),
]


def _freeze(val: Any) -> Any:
    """Comparable snapshot of a solver attribute value."""
    if isinstance(val, np.ndarray):
        return ("ndarray", val.dtype.str, val.shape, val.tobytes())
    if isinstance(val, dict):
        return ("dict", tuple((k, _freeze(v)) for k, v in val.items()))
    if isinstance(val, list):
        return ("list", tuple(_freeze(v) for v in val))
    if isinstance(val, tuple):
        return ("tuple", tuple(_freeze(v) for v in val))
    if isinstance(val, set):
        return ("set", frozenset(_freeze(v) for v in val))
    if isinstance(val, (int, float, str, bool, type(None))):
        return (type(val).__name__, val)
    return ("id", id(val))


def _snapshot_solver_vars(solver: NetworkSolver) -> dict[str, Any]:
    return {k: _freeze(v) for k, v in vars(solver).items() if k not in ALLOWED_SOLVER_MUTATIONS}


def _perturbed_point(x_root: np.ndarray) -> np.ndarray:
    """Deterministic point distinct from x_root."""
    offsets = 0.015 * np.sin(np.arange(len(x_root), dtype=float) + 1.0)
    return x_root * (1.0 + offsets)


def _clear_fanno_warm_starts(solver: NetworkSolver) -> None:
    """Clear step-4 element-held Fanno warm starts so solver-state isolation is tested."""
    for el in solver.network.elements.values():
        for attr in _KERNEL_WARM_STARTS:
            if attr in vars(el):
                delattr(el, attr)


@pytest.mark.parametrize(("family", "seed"), SNAPSHOT_CASES)
def test_evaluation_does_not_mutate_solver_attributes(family: str, seed: int) -> None:
    """vars(solver) is unchanged across eager, residual-only, and deferred J
    evaluations on a solved solver, outside ALLOWED_SOLVER_MUTATIONS."""
    net, _ = FAMILIES[family](seed)
    s = NetworkSolver(net)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sol = s.solve()
    assert sol["__success__"], sol.get("__message__")
    assert not hasattr(s, "_eval_where")

    xp = _perturbed_point(np.asarray(sol["__x_solution__"], dtype=float))
    ctx_before = s._last_solve_ctx
    assert ctx_before is not None
    derived_before = _freeze(s._derived_states)
    film_before = _freeze(s._film_inf_states)
    snap_before = _snapshot_solver_vars(s)

    # 1. Eager F + J evaluation
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s._residuals_and_jacobian(xp, compute_jacobian=True)
    snap_after_eager = _snapshot_solver_vars(s)
    assert snap_after_eager == snap_before, {
        k: (snap_before.get(k), snap_after_eager.get(k))
        for k in snap_before.keys() | snap_after_eager.keys()
        if snap_before.get(k) != snap_after_eager.get(k)
    }
    assert s._last_solve_ctx is ctx_before
    assert _freeze(s._derived_states) == derived_before
    assert _freeze(s._film_inf_states) == film_before

    # 2. Residual-only followed by deferred Jacobian assembly
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, none_j = s._residuals_and_jacobian(xp, compute_jacobian=False)
        assert none_j is None
        j_def = s._jacobian_at_last(xp)
        assert j_def is not None
    snap_after_deferred = _snapshot_solver_vars(s)
    assert snap_after_deferred == snap_before, {
        k: (snap_before.get(k), snap_after_deferred.get(k))
        for k in snap_before.keys() | snap_after_deferred.keys()
        if snap_before.get(k) != snap_after_deferred.get(k)
    }
    assert s._last_solve_ctx is ctx_before
    assert _freeze(s._derived_states) == derived_before
    assert _freeze(s._film_inf_states) == film_before


@pytest.mark.parametrize(("family", "seed"), FJ_REUSE_CASES)
def test_fj_after_solve_matches_fresh_solver(family: str, seed: int) -> None:
    """After solve(), F and J at a point other than x_root equal a fresh
    solver's bitwise (clearing only step-4 element Fanno warm starts)."""
    net, _ = FAMILIES[family](seed)
    net_fresh = copy.deepcopy(net)

    s_solved = NetworkSolver(net)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sol = s_solved.solve()
    assert sol["__success__"], sol.get("__message__")

    xp = _perturbed_point(np.asarray(sol["__x_solution__"], dtype=float))
    _clear_fanno_warm_starts(s_solved)

    s_fresh = NetworkSolver(net_fresh)
    s_fresh.network.resolve_all_topology()
    s_fresh._build_x0()

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        f_after, j_after = s_solved._residuals_and_jacobian(xp, compute_jacobian=True)
        f_fresh, j_fresh = s_fresh._residuals_and_jacobian(xp, compute_jacobian=True)

    assert np.array_equal(f_after, f_fresh)
    assert np.array_equal(j_after.toarray(), j_fresh.toarray())


def test_ejector_2_reuse_locations_match_fresh_solver() -> None:
    """Reusing a solver on ejector/2 after bumping the first PressureBoundary's
    Pt by 2 % must produce the exact same __caught_exceptions__ locations as a
    fresh solver, with no stale location leaked from the first solve."""
    net_reused, _ = FAMILIES["ejector"](2)
    net_fresh = copy.deepcopy(net_reused)

    s_reused = NetworkSolver(net_reused)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s_reused.solve()
    assert not hasattr(s_reused, "_eval_where")

    for net in (net_reused, net_fresh):
        pb = next(n for n in net.nodes.values() if isinstance(n, PressureBoundary))
        pb.Pt = float(pb.Pt) * 1.02

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r_reused = s_reused.solve()
        r_fresh = NetworkSolver(net_fresh).solve()

    caught_reused = r_reused["__caught_exceptions__"]
    caught_fresh = r_fresh["__caught_exceptions__"]
    assert [e["where"] for e in caught_reused] == [e["where"] for e in caught_fresh]

    nan_probes = [
        e for e in caught_reused if e["message"] == "non-finite residual at a solver iterate"
    ]
    assert nan_probes, "ejector/2 reproducer should exercise non-finite residual probes"
    assert all(e["where"].startswith("rows of ") for e in nan_probes), nan_probes


@pytest.mark.parametrize(("family", "seed"), [("ejector", 1), ("ejector", 2), ("tee3", 1)])
def test_failed_solve_with_retries_restores_last_solve_ctx_and_last_x(
    family: str, seed: int
) -> None:
    """After a FAILED solve that ran and discarded retries, _last_x and
    _derived_states (backed by _last_solve_ctx) must match a fresh propagation
    at the returned __x_solution__."""
    from combaero.network._eval_context import EvalContext

    net, _ = FAMILIES[family](seed)
    s = NetworkSolver(net)
    s.homotopy_retry = True
    s.bc_ramp_retry = True
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sol = s.solve(timeout=20.0)
    assert not sol["__success__"]

    x_ret = np.asarray(sol["__x_solution__"], dtype=float)
    assert np.array_equal(s._last_x, x_ret)

    fresh_ctx = EvalContext()
    s._propagate_states(x_ret, with_relay=False, ctx=fresh_ctx)
    derived = s._derived_states
    assert set(derived) == set(fresh_ctx.nodes)
    for nid, nd in fresh_ctx.nodes.items():
        T_saved, Y_saved, _ = derived[nid]
        assert T_saved == pytest.approx(nd.Tt, rel=1e-12, abs=1e-12), (family, seed, nid)
        assert np.allclose(Y_saved, nd.Y, rtol=1e-12, atol=1e-12), (family, seed, nid)


def test_lazy_jacobian_exception_is_tagged_with_owner_where() -> None:
    """An exception raised when assembling a deferred/lazy Jacobian carries
    its owning element's location on _eval_where rather than ''."""
    net, _ = FAMILIES["series"](0)
    s = NetworkSolver(net)
    s.network.resolve_all_topology()
    x0 = s._build_x0()
    eid, elem = next(iter(s.network.elements.items()))
    orig_res = elem.residuals

    class _BoomJac(dict):
        def items(self):
            raise ValueError("boom in lazy jacobian")

    def boom_residuals(*args: Any, **kwargs: Any) -> tuple[list[float], dict[Any, Any]]:
        r, _ = orig_res(*args, **kwargs)
        return r, _BoomJac()

    elem.residuals = boom_residuals  # type: ignore[method-assign]
    s._residuals_and_jacobian(x0, compute_jacobian=False)
    with pytest.raises(ValueError, match="boom in lazy jacobian") as exc_info:
        s._jacobian_at_last(x0)
    assert getattr(exc_info.value, "_eval_where", "") == f"element '{eid}'"
