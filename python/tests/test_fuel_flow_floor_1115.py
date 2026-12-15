"""A fuel controller's flow probe is refused outside 1e-16 of its combustor's
throughput, either way (#1115).

The fuel unknown is ln(m_dot), so its column (m dTt/dm) vanishes with the
flow. On stress fuel_controller 8 hybr stepped onto the flat rich side, then
to m = 1e-75 kg/s, then to ln(m_dot) = 1e3 (exp overflowed) and NaN, and the
solve converged only through the incompressible warm-start retry. The scan
behind ``_FUEL_FLOW_FLOOR_REL`` is in its comment in solver.py; the two
end-to-end tests bind its edges:

- seed 8 converges in its first attempt only with the floor at 1e-50 or
  above (at 1e-100 it converges through the retry again);
- seed 41's lean H2 root carries fuel ~1e-3 of the throughput, and a floor
  of 1e-3 refuses it.

Stress seeds are round-off sensitive (see #1298): if one leaves its path,
replace it with another seed of the same case from the scan, not with a
wider bound.
"""

from __future__ import annotations

import math
import sys
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pytest

import combaero.network.solver as solver_mod
from combaero.network import NetworkSolver

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "stress"))
from networks import FAMILIES  # noqa: E402


def _solve(seed: int, monkeypatch: pytest.MonkeyPatch) -> dict[str, Any]:
    """Solve a stress fuel_controller draw as scripts/stress/run.py does, on a
    frozen clock: no budget or stall check depends on the machine's load
    (#1118), so the path is the one iteration limits alone give."""
    t_frozen = solver_mod.time.time()
    monkeypatch.setattr(solver_mod.time, "time", lambda: t_frozen)
    monkeypatch.setattr(solver_mod.time, "perf_counter", lambda: t_frozen)
    net, _ = FAMILIES["fuel_controller"](seed)
    solver = NetworkSolver(net)
    solver.homotopy_retry = True
    solver.bc_ramp_retry = True
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return solver.solve(timeout=60.0)


def _caught_types(r: dict[str, Any]) -> list[str]:
    return [str(c.get("type")) for c in r.get("__caught_exceptions__", [])]


def test_vanished_fuel_column_does_not_send_hybr_to_overflow(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Seed 8 (coupled turbine, H2, rich): the first attempt converges, and
    no probe overflows exp(ln m_dot). Without the floor (or at 1e-100) the
    first attempt ends "not making good progress" after overflow probes and
    the solve converges through the warm-start retry."""
    r = _solve(8, monkeypatch)
    msg = str(r.get("__message__"))
    assert r.get("__converged__"), msg
    assert "retry" not in msg and "via" not in msg, msg
    assert "OverflowError" not in _caught_types(r)


def test_lean_root_at_1e3_of_the_throughput_is_found(monkeypatch: pytest.MonkeyPatch) -> None:
    """Seed 41 (H2, a rich target with no rich root): the solve reaches the
    lean root, phi 0.063, and reports it as not the branch asked for. Its
    fuel is ~1e-3 of the combustor's throughput, so a floor of 1e-3 refuses
    the root itself and the solve ends with a residual too large."""
    r = _solve(41, monkeypatch)
    msg = str(r.get("__message__"))
    assert "the root found is lean (phi 0.063)" in msg, msg


def _resolved_solver() -> tuple[NetworkSolver, np.ndarray, Any]:
    net, _ = FAMILIES["fuel_controller"](8)
    solver = NetworkSolver(net)
    net.resolve_all_topology()
    x0 = solver._build_x0()  # noqa: SLF001 -- also builds the unknown index
    fuel = net.nodes["fuel"]
    return solver, x0, fuel


def test_guard_bounds_are_relative_to_the_combustor_throughput() -> None:
    """Refused below 1e-16 and above 1e16 times the summed |m_dot| unknowns
    at the combustor; accepted inside; a non-finite ln(m_dot) refused; with
    no flow counted at the combustor only the non-finite case is refused."""
    solver, x, fuel = _resolved_solver()
    through = sum(
        abs(float(x[solver._name_to_index[f"{e.id}.m_dot"]]))  # noqa: SLF001
        for e in solver.network.elements.values()
        if fuel.combustor in (e.from_node, e.to_node) and f"{e.id}.m_dot" in solver._name_to_index  # noqa: SLF001
    )
    assert through > 0.0
    lo = math.log(1e-16 * through)
    hi = math.log(through / 1e-16)
    solver._refuse_vanishing_fuel(fuel, lo + 1e-9, x)  # noqa: SLF001
    solver._refuse_vanishing_fuel(fuel, hi - 1e-9, x)  # noqa: SLF001
    for ln_m in (lo - 1e-9, hi + 1e-9, math.nan, math.inf, -math.inf):
        with pytest.raises(ValueError, match="#1115"):
            solver._refuse_vanishing_fuel(fuel, ln_m, x)  # noqa: SLF001
    x_zero = x.copy()
    for e in solver.network.elements.values():
        k = solver._name_to_index.get(f"{e.id}.m_dot")  # noqa: SLF001
        if k is not None:
            x_zero[k] = 0.0
    solver._refuse_vanishing_fuel(fuel, -1e3, x_zero)  # noqa: SLF001
    with pytest.raises(ValueError, match="#1115"):
        solver._refuse_vanishing_fuel(fuel, math.nan, x_zero)  # noqa: SLF001
