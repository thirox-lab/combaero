"""A residual-only method's success is finished by hybr (#1427).

scipy's nonlin family (krylov, broyden, anderson, ...) and df-sane stop on
|F| alone. With a fraction loss (m_ref) in parallel with a lossless link the
loss element's flow enters its own row only as m^2, so |F| says almost nothing
about it: krylov stopped at |F| = 4.9e-6 with that element carrying 15 % of the
through flow, where the root has none, and broyden1 at 11 % on another draw.
hybr, from that point, takes it to where an analytic-Jacobian solve stops
(5.5e-4 here; hybr alone 1.9e-4, lm 7.3e-4).
"""

from __future__ import annotations

import warnings

import pytest
from test_lossless_loop_988 import _between

import combaero.network.solver as solver_mod
from combaero.network import NetworkSolver, PressureLossElement
from combaero.network.pressure_loss import ConstantFractionLoss
from combaero.network.solver import _RESIDUAL_ONLY_METHODS, SolverTimeoutError


def _parallel_fraction_loss(
    p0: float = 1e3, ratio: float = 2.0, m_ref: float = 0.2
) -> NetworkSolver:
    g = _between(("l", "p1", "p2"))
    g.add_element(
        PressureLossElement("pl", "p1", "p2", correlation=ConstantFractionLoss(0.003, m_ref))
    )
    g.nodes["out"].Pt = p0
    g.nodes["in"].Pt = ratio * p0
    return NetworkSolver(g)


def _solve(s: NetworkSolver, method: str, **kw: object) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return s.solve(method=method, **kw)


@pytest.mark.parametrize("method", sorted(_RESIDUAL_ONLY_METHODS))
def test_the_loss_element_beside_a_lossless_link_carries_no_flow(method: str) -> None:
    """Bound 1e-2 of the through flow: unfinished krylov gave 0.15, the
    finished and the analytic-Jacobian solves 2e-4 to 7e-4, so the bound sits
    a decade from each."""
    r = _solve(_parallel_fraction_loss(), method)
    assert r["__success__"], r["__message__"]
    assert abs(r["pl.m_dot"]) < 1e-2 * r["o_in.m_dot"], (r["pl.m_dot"], r["__message__"])


@pytest.mark.parametrize(
    "method, p0, ratio",
    [
        ("krylov", 1e3, 2.0),  # unfinished: the loss element carried all the flow
        ("broyden1", 3e3, 1.05),  # unfinished: 0.113 of it
    ],
)
def test_a_design_flow_far_above_the_flow_leaves_no_flow_in_the_loss_element(
    method: str, p0: float, ratio: float
) -> None:
    """m_ref = 2 kg/s against a through flow of order 1e-3: the loss fades
    further still. Finished: 9.4e-4 (krylov) and 2.8e-4 (broyden1)."""
    r = _solve(_parallel_fraction_loss(p0, ratio, m_ref=2.0), method)
    assert r["__success__"], r["__message__"]
    assert abs(r["pl.m_dot"]) < 1e-2 * r["o_in.m_dot"], (r["pl.m_dot"], r["__message__"])


def test_a_timeout_inside_the_finish_keeps_the_methods_own_verdict(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The budget running out in the finish must not fail a solve the method
    alone passed (it did, before the finish existed): after krylov's success
    every later root call raises the solver's own timeout, as a spent budget
    does, so no fallback can rescue the verdict either."""
    real_root = solver_mod.root
    seen: list[str] = []

    def root(fun, x0, method, **kw):  # noqa: ANN001, ANN202
        seen.append(method)
        if seen[:1] == ["krylov"] and len(seen) > 1:
            raise SolverTimeoutError("budget spent in the finish")
        return real_root(fun, x0, method=method, **kw)

    monkeypatch.setattr(solver_mod, "root", root)
    r = _solve(_parallel_fraction_loss(), "krylov")
    assert seen[:2] == ["krylov", "hybr"], seen
    assert r["__success__"], r["__message__"]
    assert r["__message__"].startswith("krylov: ")
    assert "cut short by the timeout" in r["__message__"]
