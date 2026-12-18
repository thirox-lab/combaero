"""A FuelBoundary's flow and its target Tt live in the evaluation, not the node
(#1460 step 2c, FuelBoundary part).

Each evaluation used to write ``FuelBoundary.m_dot`` (exp of its ln m_dot
unknown) and ``_target_Tt`` (its combustor's Tt) onto the boundary; the
start guess wrote ``m_dot`` too. Now the flow is ``ctx.fuel_m_dot`` (read
through ``NetworkSolver._boundary_m_dot``) and both ride on the state the
residual row is handed. Pinned: no evaluation or solve writes them; the
reported flow is the solution's; a subclass overriding ``residuals`` with the
old signature keeps working (nothing changed in it).
"""

from __future__ import annotations

import math
import sys
import warnings
from pathlib import Path
from typing import Any

import numpy as np

from combaero.network import FuelBoundary, NetworkSolver

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "stress"))
from networks import FAMILIES  # noqa: E402


def _fuel(net: Any) -> FuelBoundary:
    return next(n for n in net.nodes.values() if isinstance(n, FuelBoundary))


def test_no_evaluation_or_solve_writes_the_boundary() -> None:
    net, _ = FAMILIES["fuel_controller"](0)
    f = _fuel(net)
    before = {k: v for k, v in vars(f).items() if k in ("m_dot", "_target_Tt")}
    s = NetworkSolver(net)
    x0 = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    s._residuals_and_jacobian(x0)  # noqa: SLF001
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=20.0)
    assert r["__success__"], r["__message__"]
    after = {k: v for k, v in vars(f).items() if k in ("m_dot", "_target_Tt")}
    assert after == before


def test_the_reported_flow_is_the_solutions() -> None:
    net, _ = FAMILIES["fuel_controller"](0)
    f = _fuel(net)
    s = NetworkSolver(net)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=20.0)
    assert r["__success__"], r["__message__"]
    x = np.asarray(r["__x_solution__"], dtype=float)
    ln_m = x[s.unknown_names.index(f.m_dot_unknown)]
    assert r[f"{f.id}.m_dot"] == math.exp(ln_m)


def test_a_residuals_override_with_the_old_signature_solves() -> None:
    """The row reads its flow and target from the state, so an override that
    forwards ``residuals(state)`` is unchanged: same root as the base."""
    net, _ = FAMILIES["fuel_controller"](0)
    f = _fuel(net)

    class Legacy(FuelBoundary):
        def residuals(self, state: Any) -> Any:
            return super().residuals(state)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ref = NetworkSolver(net).solve(timeout=20.0)
        net2, _ = FAMILIES["fuel_controller"](0)
        _fuel(net2).__class__ = Legacy
        got = NetworkSolver(net2).solve(timeout=20.0)
    assert ref["__success__"] and got["__success__"]
    assert got[f"{f.id}.m_dot"] == ref[f"{f.id}.m_dot"]
