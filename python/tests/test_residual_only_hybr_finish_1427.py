"""A residual-only method's success is finished by hybr (#1427).

scipy's nonlin family (krylov, broyden, anderson, ...) and df-sane stop on
|F| alone. With a fraction loss (m_ref) in parallel with a lossless link the
loss element's flow enters its own row only as m^2, so |F| says almost nothing
about it: krylov stopped at |F| = 4.9e-6 with that element carrying 15 % of the
through flow, where the root has none. hybr, from that point, takes it to the
singular root's floor (5.5e-4 here; hybr alone 1.9e-4, lm 7.3e-4).
"""

from __future__ import annotations

import warnings

import pytest
from test_lossless_loop_988 import _between

from combaero.network import NetworkSolver, PressureLossElement
from combaero.network.pressure_loss import ConstantFractionLoss
from combaero.network.solver import _RESIDUAL_ONLY_METHODS


def _parallel_fraction_loss() -> NetworkSolver:
    g = _between(("l", "p1", "p2"))
    g.add_element(
        PressureLossElement("pl", "p1", "p2", correlation=ConstantFractionLoss(0.003, 0.2))
    )
    g.nodes["out"].Pt = 1e3
    g.nodes["in"].Pt = 2e3
    return NetworkSolver(g)


@pytest.mark.parametrize("method", sorted(_RESIDUAL_ONLY_METHODS))
def test_the_loss_element_beside_a_lossless_link_carries_no_flow(method: str) -> None:
    """Bound 1e-2 of the through flow: unfinished krylov gave 0.15, the
    singular root's floor is 2e-4 to 7e-4 by path, so the bound sits a decade
    from each."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = _parallel_fraction_loss().solve(method=method)
    assert r["__success__"], r["__message__"]
    assert abs(r["pl.m_dot"]) < 1e-2 * r["o_in.m_dot"], (r["pl.m_dot"], r["__message__"])
