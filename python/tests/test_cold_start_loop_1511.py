"""The cold start of a loop whose compressor no chain of fixed pressures
reaches (#1511), and the energy ledger of a closed loop.

#1451's loop: a tank holds the pressure of N1 -> compressor -> N2 -> channel
-> N3 -> orifice -> N1 through an orifice into N1, and N3 is cooled. The
resistance-network seed gave up on a compressor neither of whose ends a chain
fixes, so the start took the propagated flows, 7.2e-4 kg/s at every load,
whatever the compressor's pressure rise: the roots run 0.036 kg/s (-20 W) to
0.0053 kg/s (-130 W). Cooled at that flow the loop fell below 0 K at -150 W
and beyond, and the start could not be evaluated.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from test_recirculation_tear_1451 import _loop

from combaero.network import NetworkSolver


@pytest.mark.parametrize("Q", [-20.0, -130.0, -160.0])
def test_the_start_drives_the_loop_by_its_compressor(Q: float) -> None:
    """The compressor is a pressure-ratio row of the seed's network: the
    start's loop flow is its rise against the loop's losses (0.0115 kg/s at
    the seed's 300 K), the tank feed carries none, and the start can be
    evaluated at every load (it could not from -150 W)."""
    s = NetworkSolver(_loop(Q))
    start = s._build_x0()  # noqa: SLF001
    x0 = dict(zip(s.unknown_names, start, strict=True))
    assert x0["c.m_dot"] == pytest.approx(x0["r.m_dot"], rel=1e-9)
    assert 3e-3 < x0["c.m_dot"] < 0.05
    assert abs(x0["et.m_dot"]) < 1e-9 * x0["c.m_dot"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        F = s._residuals(np.array(list(x0.values())))  # noqa: SLF001
    assert np.all(np.isfinite(F))


def test_a_closed_loop_root_is_not_refused_by_its_ledger() -> None:
    """With no stream crossing the boundary the ledger's energy scale fell to
    1 W while the cooler and the compressor each move 100 W: a root closing to
    1.7e-6 W (1.7e-8 of that) was refused as inconsistent. The scale now
    counts each heat and work term by its size."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(_loop(-100.0)).solve(timeout=60)
    assert r["__success__"], r["__message__"]
    led = r["__ledger__"]
    scale = abs(led["Q_given"]) + abs(led["W_shaft"])
    assert led["energy_closure"] != 0.0  # else the scale check below binds nothing
    assert led["energy_closure_rel"] == pytest.approx(led["energy_closure"] / scale, rel=1e-12)
