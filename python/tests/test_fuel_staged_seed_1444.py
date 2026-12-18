"""Fuel-fixed staged solve accepts a rich Stage 1 seed and reseeds tee fuel legs (#1444).

In a pressure-driven fuel-controlled network, ``_solve_fuel_fixed_staged`` holds
each controller's fuel flow at its cold start in Stage 1 to measure the real
oxidizer flow, then re-sizes fuel for Stage 2 on the requested branch.

Two bugs broke this on tee-fed premix plenums (9/36 grid points straight-air,
8/36 branch-air) and on high-target plain premix networks (8 bar, 2100 K,
60 mm):
- ``_solve_impl`` still applied the lean/rich branch refusal during Stage 1
  while ``_frozen_ln_m`` was set, discarding valid converged flow seeds
  whenever the crude cold fuel guess exceeded stoichiometric for the true air
  flow;
- Stage 2 updated only ``<eid>.m_dot`` along ``_fuel_path_elements``, leaving a
  merging ``TeeJunctionElement``'s fuel leg at the old Stage 1 fuel flow and
  clobbering mixed downstream elements (like ``pm_b``) down to the fuel flow.
"""

from __future__ import annotations

import math
import time
import warnings

import numpy as np
import pytest

import combaero as cb
import combaero.network as cbn
import combaero.network.solver as solver_mod
from combaero.network import NetworkSolver, SolveOutcome
from combaero.network._eval_context import EvalContext

_Y_AIR = list(cb.species.dry_air_mass())
_Y_CH4 = list(cb.species.to_mass(cb.species.pure_species("CH4")))
_ORIFICE = {"Cd": 0.8, "correlation": "fixed", "in_pipe": False}
_TEE = {"theta": math.radians(90.0), "F_C": 2e-3, "psi": 1.0}


def _premix_net(
    Pt_bar: float,
    target: float,
    d_pm_mm: float,
    merge: str = "straight_air",
    branch: str = "lean",
    m_dot_guess: float | None = None,
) -> cbn.FlowNetwork:
    """#1444 reproducer: air (Pt_bar, 650 K) and CH4 (300 K) merge into premix
    plenum ``pm`` via a merging TeeJunctionElement or two lossless connections,
    then through orifice ``pm_b`` (d_pm_mm) into CombustorNode ``burner``."""
    g = cbn.FlowNetwork()
    g.add_node(cbn.PressureBoundary("air", Pt=Pt_bar * 1e5, Tt=650.0, Y=_Y_AIR))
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
    for n in ("airp", "fuelp", "pm"):
        g.add_node(cbn.PlenumNode(n))
    g.add_node(cbn.CombustorNode("burner", method="complete"))
    g.add_node(cbn.PressureBoundary("out", Pt=4.2e5, Tt=300.0, Y=_Y_AIR))
    g.add_element(cbn.OrificeElement("a_in", "air", "airp", diameter=0.03, **_ORIFICE))
    g.add_element(cbn.LosslessConnectionElement("inj", "fuel", "fuelp"))
    if merge == "plain":
        g.add_element(cbn.LosslessConnectionElement("a_pm", "airp", "pm"))
        g.add_element(cbn.LosslessConnectionElement("f_pm", "fuelp", "pm"))
    else:
        straight, branch_n = ("airp", "fuelp") if merge == "straight_air" else ("fuelp", "airp")
        g.add_element(
            cbn.TeeJunctionElement(
                id="tin",
                common_node="pm",
                straight_node=straight,
                branch_node=branch_n,
                tee_type="merging",
                **_TEE,
            )
        )
    g.add_element(cbn.OrificeElement("pm_b", "pm", "burner", diameter=d_pm_mm * 1e-3, **_ORIFICE))
    g.add_element(cbn.OrificeElement("e_out", "burner", "out", diameter=0.03, **_ORIFICE))
    return g


@pytest.mark.parametrize("merge", ["straight_air", "branch_air"])
@pytest.mark.parametrize(
    ("Pt_bar", "target", "d_pm_mm"),
    [
        (4.6, 1500.0, 60.0),
        (5.0, 1500.0, 60.0),
        (6.0, 1800.0, 40.0),
        (8.0, 1800.0, 60.0),
    ],
)
def test_tee_fed_premix_failing_points_converge_lean(
    merge: str, Pt_bar: float, target: float, d_pm_mm: float
) -> None:
    """Failing points from #1444 in both tee orientations converge on the lean
    root via the fuel-fixed staged solve."""
    g = _premix_net(Pt_bar, target, d_pm_mm, merge=merge)
    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    assert r["burner.Tt"] == pytest.approx(target, abs=1e-3)
    assert r["fuel.phi"] < 1.0
    assert "from the fuel-fixed solution" in str(r["__message__"])
    assert g.nodes["fuel"]._frozen_ln_m is None  # noqa: SLF001


def test_plain_premix_2100k_stage1_is_not_refused() -> None:
    """On plain 8 bar / 2100 K / 60 mm, Stage 1 converges at phi ~ 1.42; it is
    accepted as a flow seed rather than refused for being rich, so Stage 2
    delivers the lean root."""
    g = _premix_net(8.0, 2100.0, 60.0, merge="plain")
    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    assert r["burner.Tt"] == pytest.approx(2100.0, abs=1e-3)
    assert r["fuel.phi"] < 1.0
    assert "from the fuel-fixed solution" in str(r["__message__"])
    assert g.nodes["fuel"]._frozen_ln_m is None  # noqa: SLF001


@pytest.mark.parametrize("merge", ["straight_air", "branch_air"])
def test_stage2_reseeds_tee_fuel_leg_without_clobbering_mixed_orifice(
    merge: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Stage 2 updates the merging tee's fuel leg (and m_dot_com by dm) to the
    re-sized lean fuel flow while preserving the air leg and not clobbering
    the mixed downstream orifice ``pm_b``."""
    g = _premix_net(5.0, 1500.0, 60.0, merge=merge)
    s = NetworkSolver(g)
    orig_solve = NetworkSolver.solve
    stage2_x0: list[np.ndarray] = []

    def spy_solve(self: NetworkSolver, *args: object, **kwargs: object) -> dict:
        if kwargs.get("x0") is not None:
            stage2_x0.append(np.asarray(kwargs["x0"], dtype=float).copy())
        return orig_solve(self, *args, **kwargs)

    monkeypatch.setattr(NetworkSolver, "solve", spy_solve)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    assert len(stage2_x0) == 1
    x2 = stage2_x0[0]
    idx = s._name_to_index  # noqa: SLF001
    m_new = math.exp(float(x2[idx["fuel.ln_m_dot"]]))
    m_com = float(x2[idx["tin.m_dot_com"]])
    m_br = float(x2[idx["tin.m_dot_branch"]])
    m_fuel_leg = m_br if merge == "straight_air" else (m_com - m_br)
    m_air_leg = (m_com - m_br) if merge == "straight_air" else m_br
    assert float(x2[idx["inj.m_dot"]]) == pytest.approx(m_new, rel=1e-9)
    assert m_fuel_leg == pytest.approx(m_new, rel=1e-9)
    assert m_air_leg == pytest.approx(float(x2[idx["a_in.m_dot"]]), rel=1e-6)
    assert float(x2[idx["pm_b.m_dot"]]) > 10.0 * m_new


def test_final_solve_still_refuses_wrong_branch() -> None:
    """Skipping the branch refusal in Stage 1 never weakens the final solve:
    a wrong-branch root is still refused (with or without auto-retry), and
    even a stray ``_frozen_ln_m`` outside Stage 1 cannot bypass the check."""
    # Target with no rich root: even with auto_retry=True, the final solve
    # lands lean and refuses it as inconsistent.
    g_no_rich = _premix_net(5.0, 800.0, 60.0, merge="plain", branch="rich")
    s_no_rich = NetworkSolver(g_no_rich)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r_no_rich = s_no_rich.solve(timeout=60.0)
    assert not r_no_rich["__success__"]
    assert r_no_rich["__outcome__"] == SolveOutcome.INCONSISTENT
    assert "the root found is lean" in str(r_no_rich["__message__"])
    assert g_no_rich.nodes["fuel"]._frozen_ln_m is None  # noqa: SLF001

    # Lean target started deep on the rich side with auto_retry=False lands
    # rich and is refused.
    g = _premix_net(5.0, 1500.0, 60.0, merge="plain", branch="lean", m_dot_guess=0.07)
    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60.0, auto_retry=False)
    assert not r["__success__"]
    assert r["__outcome__"] == SolveOutcome.INCONSISTENT
    assert "the root found is rich" in str(r["__message__"])

    # Even if _frozen_ln_m is set directly outside _solve_fuel_fixed_staged,
    # _in_fuel_fixed_stage is False so the branch refusal still applies.
    g2 = _premix_net(5.0, 1500.0, 60.0, merge="plain", branch="lean", m_dot_guess=0.07)
    g2.nodes["fuel"]._frozen_ln_m = math.log(0.07)  # noqa: SLF001
    s2 = NetworkSolver(g2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r2 = s2.solve(timeout=60.0, auto_retry=False)
    assert not r2["__success__"]
    assert r2["__outcome__"] == SolveOutcome.INCONSISTENT
    assert "the root found is rich" in str(r2["__message__"])


def _split_tee_premix(Pt_bar: float, target: float, d_mm: float) -> cbn.FlowNetwork:
    """Fuel splits in branching tee ``tf`` into ``f1`` and ``f2``; each merges
    with air in ``t1`` / ``t2`` into ``pm1`` / ``pm2``, both feeding ``burner``."""
    g = cbn.FlowNetwork()
    g.add_node(cbn.PressureBoundary("air", Pt=Pt_bar * 1e5, Tt=650.0, Y=_Y_AIR))
    g.add_node(
        cbn.FuelBoundary(
            "fuel", combustor="burner", Tt_target=target, Tt=300.0, Y=_Y_CH4, branch="lean"
        )
    )
    for n in ("airp", "a1", "a2", "fuelp", "f1", "f2", "pm1", "pm2"):
        g.add_node(cbn.PlenumNode(n))
    g.add_node(cbn.CombustorNode("burner", method="complete"))
    g.add_node(cbn.PressureBoundary("out", Pt=4.2e5, Tt=300.0, Y=_Y_AIR))
    g.add_element(cbn.OrificeElement("a_in", "air", "airp", diameter=0.03, **_ORIFICE))
    g.add_element(cbn.LosslessConnectionElement("a_1", "airp", "a1"))
    g.add_element(cbn.LosslessConnectionElement("a_2", "airp", "a2"))
    g.add_element(cbn.LosslessConnectionElement("inj", "fuel", "fuelp"))
    g.add_element(
        cbn.TeeJunctionElement(
            id="tf",
            common_node="fuelp",
            straight_node="f1",
            branch_node="f2",
            tee_type="branching",
            **_TEE,
        )
    )
    g.add_element(
        cbn.TeeJunctionElement(
            id="t1",
            common_node="pm1",
            straight_node="a1",
            branch_node="f1",
            tee_type="merging",
            **_TEE,
        )
    )
    g.add_element(
        cbn.TeeJunctionElement(
            id="t2",
            common_node="pm2",
            straight_node="f2",
            branch_node="a2",
            tee_type="merging",
            **_TEE,
        )
    )
    g.add_element(cbn.OrificeElement("b1", "pm1", "burner", diameter=d_mm * 1e-3, **_ORIFICE))
    g.add_element(cbn.OrificeElement("b2", "pm2", "burner", diameter=d_mm * 1e-3, **_ORIFICE))
    g.add_element(cbn.OrificeElement("e_out", "burner", "out", diameter=0.03, **_ORIFICE))
    return g


def test_split_tee_4_6_1200_30_stage2_reseeds_t1_branch(monkeypatch: pytest.MonkeyPatch) -> None:
    """#1466 review mechanism test: at the Stage 1 seed of split
    (4.6 bar, 1200 K, 30 mm), a ~4.1e-9 relative round-off branch flow on
    ``tf`` used to drop ``f1`` from ``_fuel_only_nodes``, leaving
    ``t1.m_dot_branch`` at the Stage 1 flow in Stage 2. With
    ``_FUEL_STREAM_REL_TOL``, ``f1`` stays in ``_fuel_only_nodes`` and
    Stage 2's ``x0`` carries ``t1.m_dot_branch`` at the re-sized fuel flow
    (and ``t1.m_dot_com`` shifted by ``dm``). See #1470 for the remaining
    Stage-2 stall on this split topology."""
    g = _split_tee_premix(4.6, 1200.0, 30.0)
    s = NetworkSolver(g)
    f = g.nodes["fuel"]
    orig_solve = s.solve
    stage1_x: list[np.ndarray] = []
    stage2_x: list[np.ndarray] = []

    def spy_solve(*args: object, **kwargs: object) -> dict[str, object]:
        if kwargs.get("x0") is not None:
            stage2_x.append(np.asarray(kwargs["x0"], dtype=float).copy())
            return {"__success__": False, "__message__": "captured stage 2 x0"}
        res = orig_solve(*args, **kwargs)
        if res.get("__success__") and res.get("__x_solution__") is not None:
            stage1_x.append(np.asarray(res["__x_solution__"], dtype=float).copy())
        return res

    monkeypatch.setattr(s, "solve", spy_solve)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s._solve_fuel_fixed_staged(  # noqa: SLF001
            [f],
            {"__success__": False, "__message__": "primary failed"},
            method="hybr",
            timeout=60.0,
            options=None,
            use_jac=True,
            t0=time.time(),
        )

    assert len(stage1_x) == 1, "Stage 1 seed should converge"
    assert len(stage2_x) == 1, "Stage 2 x0 should be constructed from the Stage 1 seed"
    xs = stage1_x[0]
    x2 = stage2_x[0]
    idx = s._name_to_index  # noqa: SLF001

    seed_ctx = EvalContext()
    s._propagate_states(xs, with_relay=False, ctx=seed_ctx)  # noqa: SLF001
    assert "f1" in s._fuel_only_nodes(f, xs, ctx=seed_ctx)  # noqa: SLF001

    m_old = math.exp(float(xs[idx[f.m_dot_unknown]]))
    m_new = math.exp(float(x2[idx[f.m_dot_unknown]]))
    scale = m_new / m_old
    assert abs(scale - 1.0) > 0.1, f"expected fuel re-sizing from Stage 1 seed, got scale={scale}"

    br_old = float(xs[idx["t1.m_dot_branch"]])
    br_expected = br_old * scale
    assert float(x2[idx["t1.m_dot_branch"]]) == pytest.approx(br_expected, rel=1e-12)
    com_expected = float(xs[idx["t1.m_dot_com"]]) + (br_expected - br_old)
    assert float(x2[idx["t1.m_dot_com"]]) == pytest.approx(com_expected, rel=1e-12)


def test_fuel_stream_rel_tol_plateau_edges(monkeypatch: pytest.MonkeyPatch) -> None:
    """Bind both edges of ``_FUEL_STREAM_REL_TOL`` (valid window [1e-8, 1e-4)):
    - measured lower edge: on split (4.6, 1200, 30)'s default Stage 1 seed
      (round-off ratio ~4.1e-9, ~24x below 1e-7), 1e-9 drops ``f1`` while
      1e-8 keeps it;
    - defined upper edge (not measured by the grids, which are flat through
      1e-3): a genuine 1e-4 air bleed (1e-6 kg/s into 0.01 kg/s fuel, ratio
      9.999e-5) into a fuel plenum keeps ``fp`` out at 1e-7 and 1e-5, and is
      wrongly absorbed at 1e-4."""
    # Lower edge: split (4.6, 1200, 30) default Stage 1 seed has ~4.1e-9 inflow into f1.
    g = _split_tee_premix(4.6, 1200.0, 30.0)
    s = NetworkSolver(g)
    x_start = s._build_x0()  # noqa: SLF001
    idx = s._name_to_index  # noqa: SLF001
    f = g.nodes["fuel"]
    s._in_fuel_fixed_stage = True  # noqa: SLF001
    f._frozen_ln_m = float(x_start[idx[f.m_dot_unknown]])  # noqa: SLF001
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            seed = s.solve(timeout=60.0)
    finally:
        f._frozen_ln_m = None  # noqa: SLF001
        s._in_fuel_fixed_stage = False  # noqa: SLF001
    assert seed["__success__"]
    xs = np.asarray(seed["__x_solution__"], dtype=float)
    seed_ctx = EvalContext()
    s._propagate_states(xs, with_relay=False, ctx=seed_ctx)  # noqa: SLF001
    assert "f1" in s._fuel_only_nodes(f, xs, ctx=seed_ctx)  # noqa: SLF001
    with monkeypatch.context() as mp:
        mp.setattr(solver_mod, "_FUEL_STREAM_REL_TOL", 1e-8)
        assert "f1" in s._fuel_only_nodes(f, xs, ctx=seed_ctx)  # noqa: SLF001
        mp.setattr(solver_mod, "_FUEL_STREAM_REL_TOL", 1e-9)
        assert "f1" not in s._fuel_only_nodes(f, xs, ctx=seed_ctx)  # noqa: SLF001

    # Defined upper edge: a 1e-6 kg/s air bleed into 0.01 kg/s fuel (ratio 9.999e-5)
    # must keep fp out of _fuel_only_nodes.
    g_bleed = cbn.FlowNetwork()
    g_bleed.add_node(cbn.MassFlowBoundary("air", m_dot=0.3, Tt=650.0, Y=_Y_AIR))
    g_bleed.add_node(cbn.MassFlowBoundary("bleed", m_dot=1e-6, Tt=650.0, Y=_Y_AIR))
    g_bleed.add_node(
        cbn.FuelBoundary(
            "fuel", combustor="burner", Tt_target=1500.0, Tt=300.0, Y=_Y_CH4, branch="lean"
        )
    )
    g_bleed.add_node(cbn.PlenumNode("fp"))
    g_bleed.add_node(cbn.CombustorNode("burner", method="complete"))
    g_bleed.add_node(cbn.PressureBoundary("out", Pt=3e5, Tt=300.0, Y=_Y_AIR))
    g_bleed.add_element(cbn.LosslessConnectionElement("a_in", "air", "burner"))
    g_bleed.add_element(cbn.LosslessConnectionElement("f_in", "fuel", "fp"))
    g_bleed.add_element(cbn.LosslessConnectionElement("b_in", "bleed", "fp"))
    g_bleed.add_element(cbn.LosslessConnectionElement("fp_b", "fp", "burner"))
    g_bleed.add_element(cbn.OrificeElement("e_out", "burner", "out", diameter=0.03, **_ORIFICE))
    sb = NetworkSolver(g_bleed)
    xb = sb._build_x0()  # noqa: SLF001
    # Set fuel flow to 0.01 kg/s -> bleed ratio = 1e-6 / (0.01 + 1e-6) = 9.999e-5.
    xb[sb._name_to_index["f_in.m_dot"]] = 0.01  # noqa: SLF001
    xb[sb._name_to_index["b_in.m_dot"]] = 1e-6  # noqa: SLF001
    fb = g_bleed.nodes["fuel"]
    bleed_ctx = EvalContext()
    sb._propagate_states(xb, with_relay=False, ctx=bleed_ctx)  # noqa: SLF001
    assert "fp" not in sb._fuel_only_nodes(fb, xb, ctx=bleed_ctx)  # noqa: SLF001
    with monkeypatch.context() as mp:
        mp.setattr(solver_mod, "_FUEL_STREAM_REL_TOL", 1e-5)
        assert "fp" not in sb._fuel_only_nodes(fb, xb, ctx=bleed_ctx)  # noqa: SLF001
        mp.setattr(solver_mod, "_FUEL_STREAM_REL_TOL", 1e-4)
        assert "fp" in sb._fuel_only_nodes(fb, xb, ctx=bleed_ctx)  # noqa: SLF001
