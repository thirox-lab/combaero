"""A fuel controller's flow probe is refused outside 1e-16 of its combustor's
throughput, either way (#1115).

The fuel unknown is ln(m_dot), so its column (m dTt/dm) vanishes with the
flow. On stress fuel_controller 8 hybr stepped onto the flat rich side, then
to m = 1e-75 kg/s, then to ln(m_dot) = 1e3 (exp overflowed) and NaN, and the
solve converged only through the incompressible warm-start retry. The scan
behind ``_FUEL_FLOW_FLOOR_REL`` is in its comment in solver.py; the
end-to-end tests bind its edges and each bound:

- seed 8 converges in its first attempt only with the lower bound at 1e-50
  or above (at 1e-100 it converges through the retry again);
- seed 41's lean H2 root carries fuel ~1e-3 of the throughput, and a floor
  of 1e-3 refuses it;
- seed 44 converges on its rich root in its first attempt only with the
  upper bound (without it the first attempt reaches the lean root); this
  pins the bound's presence, and the unit test pins its value.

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

import combaero as cb
import combaero.network as cbn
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
    assert "OverflowError" not in _caught_types(r)
    assert r.get("__converged__"), msg
    assert "retry" not in msg and "via" not in msg, msg


def test_upper_bound_keeps_the_first_attempt_on_the_rich_root(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Seed 44 (coupled turbine, CH4, rich): the first attempt converges on
    the rich root asked for. Its path depends on the upper bound's
    refusals: without them (and with no overflow either) the first attempt
    reaches the lean root, which is refused, and the solve converges only
    through the warm-start retry. A path-dependent pin, not a proof that the
    bound helps in general (the scan: 200 -> 201 direct of 201)."""
    r = _solve(44, monkeypatch)
    msg = str(r.get("__message__"))
    assert r.get("__converged__"), msg
    assert "retry" not in msg and "via" not in msg, msg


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
    """Refused below 1e-16 and above 1e16 times the summed |m_dot| of the
    combustor's mass row (here three 2-port elements); accepted inside; a non-finite ln(m_dot) refused; with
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
    from combaero.network._eval_context import EvalContext

    ctx = EvalContext()
    solver._refuse_vanishing_fuel(fuel, lo + 1e-9, x, ctx)  # noqa: SLF001
    solver._refuse_vanishing_fuel(fuel, hi - 1e-9, x, ctx)  # noqa: SLF001
    for ln_m in (lo - 1e-9, hi + 1e-9, math.nan, math.inf, -math.inf):
        with pytest.raises(ValueError, match="#1115"):
            solver._refuse_vanishing_fuel(fuel, ln_m, x, ctx)  # noqa: SLF001
    x_zero = x.copy()
    for e in solver.network.elements.values():
        k = solver._name_to_index.get(f"{e.id}.m_dot")  # noqa: SLF001
        if k is not None:
            x_zero[k] = 0.0
    solver._refuse_vanishing_fuel(fuel, -1e3, x_zero, ctx)  # noqa: SLF001
    with pytest.raises(ValueError, match="#1115"):
        solver._refuse_vanishing_fuel(fuel, math.nan, x_zero, ctx)  # noqa: SLF001


def test_tee_flows_count_in_the_throughput() -> None:
    """A combustor reached only through legacy tees (flows m_dot_com and
    m_dot_branch, no ``<id>.m_dot``): the throughput is read by port, as the
    combustor's mass row reads it, so the guard has a reference. Counting
    only ``<id>.m_dot`` unknowns left it none, and the solve overflowed
    exp(ln m_dot) 16 times (the oxidizer lookup's own gap is #1436)."""
    Y_air = list(cb.species.dry_air_mass())
    Y_f = list(cb.species.to_mass(cb.species.pure_species("CH4")))
    g = cbn.FlowNetwork()
    g.add_node(cbn.PressureBoundary("air", Pt=5e5, Tt=650.0, Y=Y_air))
    g.add_node(cbn.FuelBoundary("fuel", combustor="burner", Tt_target=1500.0, Tt=300.0, Y=Y_f))
    for n in ("airp", "fuelp", "s", "b"):
        g.add_node(cbn.PlenumNode(n))
    g.add_node(cbn.CombustorNode("burner", method="complete"))
    g.add_node(cbn.PressureBoundary("o1", Pt=4.2e5, Tt=300.0, Y=Y_air))
    g.add_node(cbn.PressureBoundary("o2", Pt=4.2e5, Tt=300.0, Y=Y_air))
    orifice = {"Cd": 0.8, "diameter": 0.03, "correlation": "fixed", "in_pipe": False}
    g.add_element(cbn.OrificeElement("a_in", "air", "airp", **orifice))
    g.add_element(cbn.LosslessConnectionElement("inj", "fuel", "fuelp"))
    tee = {"theta": math.radians(90.0), "F_C": 2e-3, "psi": 1.0}
    g.add_element(
        cbn.TeeJunctionElement(
            id="tin", common_node="burner", straight_node="airp", branch_node="fuelp",
            tee_type="merging", **tee,
        )
    )  # fmt: skip
    g.add_element(
        cbn.TeeJunctionElement(
            id="tout", common_node="burner", straight_node="s", branch_node="b",
            tee_type="branching", **tee,
        )
    )  # fmt: skip
    g.add_element(cbn.OrificeElement("e1", "s", "o1", **orifice))
    g.add_element(cbn.OrificeElement("e2", "b", "o2", **orifice))
    solver = NetworkSolver(g)
    g.resolve_all_topology()
    x = solver._build_x0()  # noqa: SLF001 -- also builds the unknown index
    idx = solver._name_to_index  # noqa: SLF001
    assert "tin.m_dot" not in idx and "tout.m_dot" not in idx
    through = abs(float(x[idx["tin.m_dot_com"]])) + abs(float(x[idx["tout.m_dot_com"]]))
    assert through > 0.0
    from combaero.network._eval_context import EvalContext

    ctx = EvalContext()
    fuel = g.nodes["fuel"]
    solver._refuse_vanishing_fuel(fuel, math.log(1e-16 * through) + 1e-9, x, ctx)  # noqa: SLF001
    with pytest.raises(ValueError, match="#1115"):
        solver._refuse_vanishing_fuel(fuel, math.log(1e-16 * through) - 1e-9, x, ctx)  # noqa: SLF001
