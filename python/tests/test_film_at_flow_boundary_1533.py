"""A film whose holes discharge into a MassFlowBoundary (#1533).

The boundary mixes what arrives with its own supply, as a plenum does, but the
film read the mixed gas, its own coolant included, for the undiluted gas its
effectiveness is defined against: -12.5 K on T_aw and -2.5 % on the heat here.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian
from test_film_wall_386 import Y_AIR, _net

from combaero.network import (
    FlowNetwork,
    LosslessConnectionElement,
    MassFlowBoundary,
    NetworkSolver,
)


def _solve(g: FlowNetwork) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve()
    assert r["__success__"], r["__message__"]
    return s, r


@pytest.mark.parametrize("mixes", [{}, {"hot_mix": True, "mixed_supply": True}])
@pytest.mark.parametrize("supply", [0.0, 0.02, -0.02])
def test_the_film_is_that_of_a_plenum(mixes: dict, supply: float) -> None:
    """The boundary in the plenum's place, against the plenum with the same
    flow put in, or taken out, beside it."""
    at_boundary = _net(**mixes)
    at_boundary.nodes["g"] = MassFlowBoundary("g", m_dot=supply, Tt=500.0, Y=Y_AIR)
    beside = _net(**mixes)
    if supply:
        beside.add_node(MassFlowBoundary("own", m_dot=supply, Tt=500.0, Y=Y_AIR))
        beside.add_element(LosslessConnectionElement("link", "own", "g"))
    s, r = _solve(at_boundary)
    _, ref = _solve(beside)
    for key in ("w.Q", "w.T_aw_a", "hot.m_dot", "film.m_dot"):
        assert r[key] == pytest.approx(ref[key], rel=1e-7), key

    x = np.asarray(r["__x_solution__"], dtype=float)
    _, jac = s._residuals_and_jacobian(x)
    fd = fd_jacobian(s, x)
    scale = np.maximum(np.abs(x), 1e-3)
    size = np.maximum(np.abs(fd * scale).max(axis=1, keepdims=True), 1e-9)
    assert (np.abs((jac.toarray() - fd) * scale) / size).max() < 1e-6
