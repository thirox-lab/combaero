"""MINPACK on a Jacobian that is singular but for underflow-level entries.

lmder (#1020) and hybrj (#1027) take a pivot of 1e-308 for a real one: the
step overflows, the trust radius turns NaN and every later iterate with it. It
was found on two effusion liners. Their solve paths moved away from it as the
solver changed, and the tests that followed them passed with and without the
flush (#1298). Here the matrix is built instead: two unknowns that enter every
row by their difference, but for one row that holds their level by a trace,
as a plate whose crossflow Cd underflows holds its chamber's pressure.
"""

from __future__ import annotations

import warnings
from typing import Any

import numpy as np
import pytest
from scipy.optimize import root

import combaero as cb
import combaero.network.solver as solver_mod
from combaero.network import ChannelElement, FlowNetwork, NetworkSolver, PressureBoundary


def _non_finite_iterates(seed: int, method: str, flush: bool) -> int:
    r = np.random.default_rng(seed)
    n = int(r.integers(3, 7))
    A = r.normal(size=(n, n))
    A[:, 1] = -A[:, 0]
    A[-1] = 0.0
    A[-1, 1] = 10.0 ** r.uniform(-309.0, -300.0)
    c = r.normal(size=n) * 10.0 ** r.uniform(0.0, 3.0)
    seen: list[np.ndarray] = []

    def f(x: np.ndarray) -> np.ndarray:
        seen.append(np.array(x))
        return A @ x + c

    def jac(_x: np.ndarray) -> np.ndarray:
        return solver_mod._flush_trace_entries(A) if flush else A

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        root(f, r.normal(size=n), jac=jac, method=method)
    return sum(not np.all(np.isfinite(x)) for x in seen)


@pytest.mark.parametrize("method", ["hybr", "lm"])
def test_the_flush_keeps_every_iterate_finite(method: str) -> None:
    seeds = range(100)
    raw = sum(_non_finite_iterates(k, method, flush=False) > 0 for k in seeds)
    assert raw > 0, f"MINPACK no longer needs the flush? {raw} of 100 raw systems fail"
    assert [k for k in seeds if _non_finite_iterates(k, method, flush=True)] == []


def test_the_flush_drops_only_what_a_column_cannot_resolve() -> None:
    eps = np.finfo(float).eps
    A = np.array([[1.0, 2.0e5], [0.5 * eps, 1.0], [2.0 * eps, 1e-12]])
    out = solver_mod._flush_trace_entries(A)
    # 1e-12 is a trace beside its own column's 2e5.
    np.testing.assert_array_equal(out, [[1.0, 2.0e5], [0.0, 1.0], [2.0 * eps, 0.0]])
    B = np.array([[1.0, 0.0], [0.0, 1.0]])
    assert solver_mod._flush_trace_entries(B) is B


@pytest.mark.parametrize("method", ["hybr", "lm"])
def test_both_root_finders_get_the_flushed_jacobian(
    monkeypatch: pytest.MonkeyPatch, method: str
) -> None:
    flushed: list[np.ndarray] = []
    handed: list[np.ndarray] = []
    real_flush, real_root = solver_mod._flush_trace_entries, solver_mod.root

    def flush(jac: np.ndarray) -> np.ndarray:
        flushed.append(real_flush(jac))
        return flushed[-1]

    def traced_root(fun: Any, x0: np.ndarray, method: str = "hybr", **kw: Any) -> Any:
        used.append(method)
        fun(x0)
        handed.append(kw["jac"](x0))
        return real_root(fun, x0, method=method, **kw)

    used: list[str] = []
    monkeypatch.setattr(solver_mod, "_flush_trace_entries", flush)
    monkeypatch.setattr(solver_mod, "root", traced_root)
    air = cb.species.dry_air_mass()
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=1.02e5, Tt=300.0, Y=air))
    g.add_node(PressureBoundary("b", Pt=1.0e5, Tt=300.0, Y=air))
    g.add_element(ChannelElement("c", "a", "b", length=0.5, diameter=0.02))
    assert NetworkSolver(g).solve(method=method)["__success__"]
    assert used[0] == method
    assert any(handed[0] is j for j in flushed)
