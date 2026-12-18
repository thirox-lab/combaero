"""FuelBoundary start guess uses the oxidizer as it arrives (#1458).

``_fuel_guess`` runs before ``x0`` is assembled and reads oxidizer sources at
their boundary ``Tt``. Behind a compressor (300 K air compressed to 470 K),
targets between the 300 K peak (2327.7 K) and the 470 K peak (2435 K) had no
root at the boundary temperature, so the start fell back to ``0.01 * m_air``:
the 2350 K rich case landed on the lean side and failed, and the 2350 K lean
case converged only through the incompressible warm-start auto-retry.

After ``_solve_impl``'s own first evaluation of ``x0`` (using that evaluation's
``EvalContext``, with no probe propagation or snapshot/restore in
``_build_x0``), ``_refine_fuel_starts`` takes only the arriving oxidizer's
``Tt`` and ``Y`` through ``_fuel_inflows`` / ``_node_inflow_streams``, keeps
``_fuel_guess``'s guessed air flow, updates ``x0``, ``node.m_dot``,
``_start_oxidizer``, and ``_guess_note`` consistently, and closes a refined
combustor's single 2-port outflow to the updated total inflow before ``root()``
starts.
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
from combaero.network import NetworkSolver, SolveOutcome
from combaero.network._eval_context import EvalContext

_Y_AIR = list(cb.species.dry_air_mass())
_Y_CH4 = list(cb.species.to_mass(cb.species.pure_species("CH4")))
_ORIFICE = {"Cd": 0.8, "correlation": "fixed", "in_pipe": False}


def _compressor_fed_burner(
    target: float,
    branch: str,
    supply: str = "mass",
    pr: float = 4.0,
    m_dot_guess: float | None = None,
    air_pt_scale: float = 1.0,
) -> cbn.FlowNetwork:
    """Air (mass 0.3 kg/s or pressure 1.2 bar, 300 K) -> orifice -> plenum ->
    CompressorElement (PR, eta 0.85) -> CombustorNode burner (complete) ->
    orifice -> outlet; CH4 FuelBoundary (300 K) -> orifice (5 mm) -> burner."""
    g = cbn.FlowNetwork()
    if supply == "mass":
        g.add_node(cbn.MassFlowBoundary("air", m_dot=0.3, Tt=300.0, Y=_Y_AIR))
        p_out = 3e5
    else:
        g.add_node(cbn.PressureBoundary("air", Pt=1.2e5 * air_pt_scale, Tt=300.0, Y=_Y_AIR))
        p_out = 0.85 * pr * 1e5
    g.add_node(cbn.PlenumNode("airp"))
    g.add_node(cbn.CombustorNode("burner", method="complete"))
    g.add_node(cbn.PressureBoundary("out", Pt=p_out, Tt=300.0, Y=_Y_AIR))
    g.add_node(
        cbn.FuelBoundary(
            "fuel",
            combustor="burner",
            Tt_target=target,
            Tt=300.0,
            Y=_Y_CH4,
            branch=branch,
            m_dot_guess=m_dot_guess,
        )
    )
    g.add_element(cbn.OrificeElement("a_in", "air", "airp", diameter=0.05, **_ORIFICE))
    g.add_element(cbn.CompressorElement("comp", "airp", "burner", pressure_ratio=pr, eta_is=0.85))
    g.add_element(cbn.OrificeElement("inj", "fuel", "burner", diameter=0.005, **_ORIFICE))
    g.add_element(cbn.OrificeElement("e_out", "burner", "out", diameter=0.03, **_ORIFICE))
    return g


def _preheated_burner(target: float, branch: str) -> cbn.FlowNetwork:
    """Air (0.3 kg/s, 300 K) preheated by 52 kW (~470 K) -> CombustorNode."""
    g = cbn.FlowNetwork()
    g.add_node(cbn.MassFlowBoundary("air", m_dot=0.3, Tt=300.0, Y=_Y_AIR))
    airp = cbn.PlenumNode("airp")
    airp.add_energy_boundary(cbn.EnergyBoundary("preheat", Q=52e3))
    g.add_node(airp)
    g.add_node(cbn.CombustorNode("burner", method="complete"))
    g.add_node(cbn.PressureBoundary("out", Pt=3e5, Tt=300.0, Y=_Y_AIR))
    g.add_node(
        cbn.FuelBoundary(
            "fuel", combustor="burner", Tt_target=target, Tt=300.0, Y=_Y_CH4, branch=branch
        )
    )
    g.add_element(cbn.OrificeElement("a_in", "air", "airp", diameter=0.05, **_ORIFICE))
    g.add_element(cbn.OrificeElement("a_b", "airp", "burner", diameter=0.05, **_ORIFICE))
    g.add_element(cbn.OrificeElement("inj", "fuel", "burner", diameter=0.005, **_ORIFICE))
    g.add_element(cbn.OrificeElement("e_out", "burner", "out", diameter=0.03, **_ORIFICE))
    return g


def _walled_channel_burner() -> cbn.FlowNetwork:
    """Two-stream wall-coupled channel network feeding a FuelBoundary combustor
    (exercises ConvectiveSurface, WallLayer, and ChannelElement sub-objects)."""
    g = cbn.FlowNetwork()
    g.add_node(cbn.MassFlowBoundary("air", m_dot=0.3, Tt=300.0, Y=_Y_AIR))
    g.add_node(cbn.PlenumNode("airp"))
    g.add_node(cbn.CombustorNode("burner", method="complete"))
    g.add_node(cbn.PressureBoundary("out", Pt=3e5, Tt=300.0, Y=_Y_AIR))
    g.add_node(
        cbn.FuelBoundary(
            "fuel", combustor="burner", Tt_target=2350.0, Tt=300.0, Y=_Y_CH4, branch="rich"
        )
    )
    g.add_node(cbn.MassFlowBoundary("hot_in", m_dot=0.5, Tt=1200.0, Y=_Y_AIR))
    g.add_node(cbn.PressureBoundary("hot_out", Pt=3e5, Tt=1200.0, Y=_Y_AIR))

    g.add_element(
        cbn.ChannelElement("ch_air", "air", "airp", length=0.5, diameter=0.05, roughness=1e-5)
    )
    g.add_element(
        cbn.ChannelElement("ch_hot", "hot_in", "hot_out", length=0.5, diameter=0.05, roughness=1e-5)
    )
    g.add_element(cbn.CompressorElement("comp", "airp", "burner", pressure_ratio=4.0, eta_is=0.85))
    g.add_element(cbn.OrificeElement("inj", "fuel", "burner", diameter=0.005, **_ORIFICE))
    g.add_element(cbn.OrificeElement("e_out", "burner", "out", diameter=0.03, **_ORIFICE))
    g.add_wall(
        cbn.ThermalWall(
            id="w_pre",
            element_a="ch_air",
            element_b="ch_hot",
            layers=[cbn.WallLayer(thickness=0.003, conductivity=15.0, material="inconel718")],
            contact_area=0.08,
        )
    )
    return g


def test_compressor_fed_rich_2350_lands_on_rich_root() -> None:
    """#1458 reproducer: 2350 K rich behind a PR 4 compressor refines to the
    470 K compressor outlet and converges directly onto its rich root."""
    g = _compressor_fed_burner(2350.0, "rich")
    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    assert r["burner.Tt"] == pytest.approx(2350.0, abs=1e-3)
    assert r["fuel.phi"] > 1.0
    assert r["comp.Tt_out"] == pytest.approx(470.053, abs=0.01)


def test_compressor_fed_lean_2350_converges_directly() -> None:
    """#1458 reproducer: 2350 K lean behind the compressor converges directly
    without auto-retry (and with auto_retry=True takes no retry)."""
    g_no = _compressor_fed_burner(2350.0, "lean")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r_no = NetworkSolver(g_no).solve(timeout=60.0, auto_retry=False)
    assert r_no["__success__"], r_no["__message__"]
    assert r_no["burner.Tt"] == pytest.approx(2350.0, abs=1e-3)
    assert r_no["fuel.phi"] < 1.0

    g_yes = _compressor_fed_burner(2350.0, "lean")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r_yes = NetworkSolver(g_yes).solve(timeout=60.0, auto_retry=True)
    assert r_yes["__success__"], r_yes["__message__"]
    assert "retry" not in str(r_yes["__message__"]).lower()


def test_preheated_oxidizer_rich_2350_lands_on_rich_root() -> None:
    """Upstream heat addition raises the arriving oxidizer to ~470 K; the same
    arriving-state refinement puts 2350 K rich on its rich root directly."""
    g = _preheated_burner(2350.0, "rich")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(g).solve(timeout=60.0, auto_retry=False)
    assert r["__success__"], r["__message__"]
    assert r["burner.Tt"] == pytest.approx(2350.0, abs=1e-3)
    assert r["fuel.phi"] > 1.0


def test_pressure_supplied_pr3_1900k_rich_no_auto_retry_nudge_set() -> None:
    """#1465 review round 2 bug: pressure-supplied PR 3 compressor, 1900 K
    rich, auto_retry=False must converge cleanly across all 13 Pt nudges
    (1 + k * 1e-13 for k = -6..6), matching main's 13/13."""
    converged = 0
    for k in range(-6, 7):
        g = _compressor_fed_burner(
            1900.0, "rich", supply="pressure", pr=3.0, air_pt_scale=1.0 + k * 1e-13
        )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = NetworkSolver(g).solve(timeout=60.0, auto_retry=False)
        assert r["__success__"], (k, r["__message__"])
        assert r["burner.Tt"] == pytest.approx(1900.0, abs=1e-3)
        assert r["fuel.phi"] == pytest.approx(2.885, abs=1e-2)
        converged += 1
    assert converged == 13


@pytest.mark.parametrize("seed", [47, 128])
def test_stress_fuel_controller_premix_near_peak_rich_seeds(seed: int) -> None:
    """#1465 review Bug 1: premix mass-supply near-peak rich seeds 47 and 128
    keep _fuel_guess's guessed air flow and stay on the rich root."""
    stress_dir = str(Path(__file__).resolve().parents[2] / "scripts" / "stress")
    if stress_dir not in sys.path:
        sys.path.insert(0, stress_dir)
    import networks  # type: ignore[import-not-found]

    g, _ = networks.fuel_controller(seed)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(g).solve(timeout=20.0)
    assert r["__success__"], (seed, r["__message__"])
    assert r["fuel.phi"] > 1.0


def _stress_fuel_controller(seed: int) -> cbn.FlowNetwork:
    stress_dir = str(Path(__file__).resolve().parents[2] / "scripts" / "stress")
    if stress_dir not in sys.path:
        sys.path.insert(0, stress_dir)
    import networks  # type: ignore[import-not-found]

    return networks.fuel_controller(seed)[0]


@pytest.mark.slow
@pytest.mark.parametrize("seed", [1370, 1721])
def test_a_premix_route_keeps_the_guessed_start(seed: int) -> None:
    """#1465 review round 3: on a premix route the oxidizer read behind the
    fuel's share at x0 is 16-95 K hot (the mixed node's mass rows do not
    close), and these two premix, pressure-supplied, near-peak lean seeds
    (main 13/13) failed at every nudge of the air Pt (rich root). A premix
    route now keeps _fuel_guess's start: 13/13 again."""
    ok = 0
    for k in range(-6, 7):
        g = _stress_fuel_controller(seed)
        air = next(
            n for n in g.nodes.values() if isinstance(n, cbn.PressureBoundary) and n.Pt > 0.0
        )
        air.Pt *= 1.0 + k * 1e-13
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ok += bool(NetworkSolver(g).solve(timeout=20.0)["__success__"])
    assert ok == 13


def _two_burners_in_series() -> cbn.FlowNetwork:
    """Air -> compressor -> c1 (fuel f1, 1100 K) -> e_mid -> c2 (fuel f2,
    1600 K) -> e_out -> outlet: two refined combustors in series."""
    orf: dict[str, Any] = {"Cd": 0.8, "correlation": "fixed"}
    g = cbn.FlowNetwork()
    g.add_node(cbn.PressureBoundary("air", Pt=1.2e5, Tt=300.0, Y=_Y_AIR))
    g.add_node(cbn.PlenumNode("airp"))
    g.add_node(cbn.CombustorNode("c1", method="complete"))
    g.add_node(cbn.CombustorNode("c2", method="complete"))
    g.add_node(cbn.PressureBoundary("out", Pt=2.5e5, Tt=300.0, Y=_Y_AIR))
    g.add_node(cbn.FuelBoundary("f1", combustor="c1", Tt_target=1100.0, Tt=300.0, Y=_Y_CH4))
    g.add_node(cbn.FuelBoundary("f2", combustor="c2", Tt_target=1600.0, Tt=300.0, Y=_Y_CH4))
    g.add_element(cbn.OrificeElement("a_in", "air", "airp", diameter=0.05, **orf))
    g.add_element(cbn.CompressorElement("comp", "airp", "c1", pressure_ratio=3.0, eta_is=0.85))
    g.add_element(cbn.OrificeElement("i1", "f1", "c1", diameter=0.005, **orf))
    g.add_element(cbn.OrificeElement("e_mid", "c1", "c2", diameter=0.04, **orf))
    g.add_element(cbn.OrificeElement("i2", "f2", "c2", diameter=0.005, **orf))
    g.add_element(cbn.OrificeElement("e_out", "c2", "out", diameter=0.03, **orf))
    return g


def test_combustors_in_series_close_upstream_first() -> None:
    """#1465 review round 3: the outflow closure ran over a set in hash
    order, so with c2 closed before c1 its outflow summed c1's unclosed one
    (e_out started at 0.2278 or 0.1442 kg/s by PYTHONHASHSEED). Upstream
    first, e_out starts at c2's inflow after c1's outflow is closed."""
    s = NetworkSolver(_two_burners_in_series())
    x0 = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    ctx = EvalContext()
    s._residuals_and_jacobian(x0, compute_jacobian=False, ctx=ctx)  # noqa: SLF001
    assert s._refine_fuel_starts(x0, ctx=ctx)  # noqa: SLF001
    idx = s._name_to_index  # noqa: SLF001
    c2_in = x0[idx["e_mid.m_dot"]] + math.exp(float(x0[idx["f2.ln_m_dot"]]))
    assert x0[idx["e_mid.m_dot"]] == pytest.approx(
        x0[idx["comp.m_dot"]] + math.exp(float(x0[idx["f1.ln_m_dot"]])), rel=1e-12
    )
    assert x0[idx["e_out.m_dot"]] == pytest.approx(c2_in, rel=1e-12)


def test_refined_start_updates_attrs_and_costs_at_most_one_extra_eval(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Refinement updates node.m_dot, _guess_note, and _start_oxidizer
    consistently (clearing any stale 300 K note), and adds at most 1 start
    evaluation when the start moves (0 when unchanged)."""
    g = _compressor_fed_burner(2350.0, "rich")
    s = NetworkSolver(g)
    start_evals = [0]
    orig_raj = NetworkSolver._residuals_and_jacobian  # noqa: SLF001
    snap_after_refine: dict[str, Any] = {}
    orig_refine = NetworkSolver._refine_fuel_starts  # noqa: SLF001

    def count_raj(
        self: NetworkSolver,
        x: np.ndarray,
        *,
        compute_jacobian: bool = True,
        ctx: EvalContext | None = None,
    ) -> tuple[np.ndarray, Any]:
        if self._eval_phase == "start":  # noqa: SLF001
            start_evals[0] += 1
        return orig_raj(self, x, compute_jacobian=compute_jacobian, ctx=ctx)

    def spy_refine(self: NetworkSolver, x: np.ndarray, *, ctx: EvalContext) -> bool:
        changed = orig_refine(self, x, ctx=ctx)
        f = self.network.nodes["fuel"]
        snap_after_refine["changed"] = changed
        snap_after_refine["m_dot"] = float(f.m_dot)
        snap_after_refine["exp_ln_m"] = math.exp(float(x[self._name_to_index[f.m_dot_unknown]]))  # noqa: SLF001
        snap_after_refine["guess_note"] = f._guess_note  # noqa: SLF001
        snap_after_refine["start_ox_T"] = f._start_oxidizer[0][1]  # noqa: SLF001
        return changed

    monkeypatch.setattr(NetworkSolver, "_residuals_and_jacobian", count_raj)
    monkeypatch.setattr(NetworkSolver, "_refine_fuel_starts", spy_refine)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60.0, auto_retry=False)
    assert r["__success__"], r["__message__"]
    assert snap_after_refine["changed"] is True
    assert snap_after_refine["m_dot"] == pytest.approx(snap_after_refine["exp_ln_m"], rel=1e-12)
    assert snap_after_refine["guess_note"] == ""
    assert snap_after_refine["start_ox_T"] == pytest.approx(470.053, abs=0.05)
    assert start_evals[0] == 2

    # Unchanged start (no compressor/preheater): 0 extra start evaluations.
    g_plain = _preheated_burner(1600.0, "lean")
    g_plain.nodes["airp"].energy_boundaries.clear()
    start_evals[0] = 0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r_plain = NetworkSolver(g_plain).solve(timeout=60.0, auto_retry=False)
    assert r_plain["__success__"], r_plain["__message__"]
    assert start_evals[0] == 1


def test_explicit_m_dot_guess_is_not_overridden() -> None:
    """A user-supplied m_dot_guess is kept unchanged by start refinement."""
    g = _compressor_fed_burner(2350.0, "rich", m_dot_guess=0.025)
    s = NetworkSolver(g)
    x0 = s._build_x0()  # noqa: SLF001
    start_ctx = EvalContext()
    s._residuals_and_jacobian(x0, compute_jacobian=False, ctx=start_ctx)  # noqa: SLF001
    assert not s._refine_fuel_starts(x0, ctx=start_ctx)  # noqa: SLF001
    assert math.exp(x0[s._name_to_index["fuel.ln_m_dot"]]) == pytest.approx(  # noqa: SLF001
        0.025, rel=1e-12
    )
    assert x0[s._name_to_index["inj.m_dot"]] == pytest.approx(0.025, rel=1e-12)  # noqa: SLF001


def test_raising_fuel_inflows_during_refinement_leaves_x0_unchanged(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """#1465 review robustness: if _fuel_inflows raises a _STATE_EXCEPTIONS
    error during start refinement, x0 is left unchanged for that fuel and the
    solve proceeds instead of ending as ERROR."""
    g = _compressor_fed_burner(1900.0, "lean", supply="mass", pr=4.0)
    s = NetworkSolver(g)
    orig_inflows = NetworkSolver._fuel_inflows  # noqa: SLF001
    raised_once = [False]

    def fail_at_start(
        self: NetworkSolver, fnode: cbn.FuelBoundary, x: np.ndarray, ctx: EvalContext
    ) -> Any:
        if self._eval_phase == "start" and not raised_once[0]:  # noqa: SLF001
            raised_once[0] = True
            raise RuntimeError("injected start-refinement failure")
        return orig_inflows(self, fnode, x, ctx=ctx)

    monkeypatch.setattr(NetworkSolver, "_fuel_inflows", fail_at_start)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60.0, auto_retry=False)
    assert raised_once[0]
    assert r["__success__"], r["__message__"]
    assert r["burner.Tt"] == pytest.approx(1900.0, abs=1e-3)
    assert r["fuel.phi"] < 1.0


def test_nonfinite_first_evaluation_is_not_masked_by_refinement(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """#1465 review robustness: a non-finite residual from the first evaluation
    at x0 must fail at the start (SolveOutcome.ERROR) rather than being
    silently overwritten by _refine_fuel_starts."""
    g = _compressor_fed_burner(2350.0, "rich")
    s = NetworkSolver(g)
    s.raise_internal_errors = False
    orig_raj = NetworkSolver._residuals_and_jacobian  # noqa: SLF001
    refine_called = [False]
    orig_refine = NetworkSolver._refine_fuel_starts  # noqa: SLF001

    def nan_first_raj(
        self: NetworkSolver,
        x: np.ndarray,
        *,
        compute_jacobian: bool = True,
        ctx: EvalContext | None = None,
    ) -> tuple[np.ndarray, Any]:
        res, jac = orig_raj(self, x, compute_jacobian=compute_jacobian, ctx=ctx)
        if self._eval_phase == "start":  # noqa: SLF001
            res = res.copy()
            res[0] = float("nan")
        return res, jac

    def spy_refine(self: NetworkSolver, x: np.ndarray, *, ctx: EvalContext) -> bool:
        refine_called[0] = True
        return orig_refine(self, x, ctx=ctx)

    monkeypatch.setattr(NetworkSolver, "_residuals_and_jacobian", nan_first_raj)
    monkeypatch.setattr(NetworkSolver, "_refine_fuel_starts", spy_refine)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60.0, auto_retry=False)
    assert not r["__success__"]
    assert r["__outcome__"] == SolveOutcome.ERROR
    assert "non-finite residual" in str(r["__message__"])
    assert not refine_called[0]


def _deep_snapshot(root: Any) -> dict[str, Any]:
    """Recursively snapshot combaero objects and sub-objects (ConvectiveSurface,
    WallLayer, EnergyBoundary, etc.) by value."""
    prim = (int, float, str, bool, type(None), complex)
    out: dict[str, Any] = {}
    seen: set[int] = set()

    def walk(v: Any, path: str, depth: int) -> None:
        if isinstance(v, prim):
            out[path] = ("v", repr(v))
            return
        if isinstance(v, np.ndarray):
            out[path] = ("arr", v.dtype.str, v.shape, v.tobytes())
            return
        if isinstance(v, np.generic):
            out[path] = ("v", repr(v))
            return
        if depth > 25:
            return
        if isinstance(v, (list, tuple)):
            out[path] = (type(v).__name__, len(v))
            for i, it in enumerate(v):
                walk(it, f"{path}[{i}]", depth + 1)
            return
        if isinstance(v, (set, frozenset)):
            out[path] = (type(v).__name__, tuple(sorted(repr(x) for x in v)))
            return
        if isinstance(v, dict):
            out[path] = ("dict", tuple(sorted(repr(k) for k in v)))
            for k, it in v.items():
                walk(it, f"{path}[{k!r}]", depth + 1)
            return
        oid = id(v)
        if oid in seen:
            return
        seen.add(oid)
        d = getattr(v, "__dict__", None)
        mod = type(v).__module__ or ""
        if d is None or not mod.startswith("combaero"):
            return
        out[path] = ("obj", type(v).__name__, tuple(sorted(d)))
        for k, it in d.items():
            walk(it, f"{path}.{k}", depth + 1)

    walk(root, "root", 0)
    return out


def test_build_x0_leaves_no_subobject_side_effects_on_walled_channel_network() -> None:
    """Building x0 on a wall-coupled channel + fuel controller network runs no
    probe propagation and leaves channel surfaces, wall layers, and solver
    derived states untouched (no ConvectiveSurface._flow_area or
    WallLayer.in_range leak)."""
    g = _walled_channel_burner()
    g.resolve_all_topology()
    before_surfaces = _deep_snapshot(
        {eid: getattr(e, "surface", None) for eid, e in g.elements.items()}
    )
    before_walls = _deep_snapshot(g.walls)
    before_caches = {
        eid: (
            getattr(e, "_last_G", None),
            getattr(e, "_last_M_exit", None),
            getattr(e, "_rayleigh_exit", None),
        )
        for eid, e in g.elements.items()
    }

    s = NetworkSolver(g)
    x0 = s._build_x0()  # noqa: SLF001

    assert (
        _deep_snapshot({eid: getattr(e, "surface", None) for eid, e in g.elements.items()})
        == before_surfaces
    )
    assert _deep_snapshot(g.walls) == before_walls
    assert {
        eid: (
            getattr(e, "_last_G", None),
            getattr(e, "_last_M_exit", None),
            getattr(e, "_rayleigh_exit", None),
        )
        for eid, e in g.elements.items()
    } == before_caches
    assert s._derived_states == {}  # noqa: SLF001

    # And the walled network solves cleanly to its 2350 K rich root.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    assert r["burner.Tt"] == pytest.approx(2350.0, abs=1e-3)
    assert r["fuel.phi"] > 1.0
    assert len(x0) == len(s.unknown_names)
