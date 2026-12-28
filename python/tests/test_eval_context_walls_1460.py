"""Tests for PR 2b of the hidden-state refactor (#1460): walls, wall EBs, Q_solved, extra_Q.

Pins five invariants:
1. ``ThermalWall``, ``WallLayer``, and ``EnergyBoundary`` (including ``Tt_target``
   boundaries, k(T) layers, gas radiation, and one-sided adiabatic / HeatLoss
   walls) are never mutated during ``solve()`` or ``_residuals_and_jacobian(x)``
   (eager or deferred), and no synthetic ``_wall_<nid>`` boundary is ever
   attached to ``node.energy_boundaries``.
2. After a FAILED solve with discarded retries on a k(T)-walled network,
   ``sol["<wall>.T_interface"]``, ``sol["<wall>.material_in_range"]``,
   ``sol["<wall>.kT_converged"]``, and ``solver._last_solve_ctx.wall_results``
   describe the returned ``__x_solution__`` (verified against a fresh
   propagation at ``__x_solution__``).
3. ``_applied_heat`` preserves bit-exact IEEE-754 summation order: user EBs in
   insertion order, then wall heat last.
4. A wall-coupled node with no user ``EnergyBoundary`` still reports
   ``{nid}.Q_withheld`` and ``{nid}.Q_fraction`` and captures withheld wall heat
   when stagnant.
5. A custom ``PlenumNode`` subclass overriding ``compute_derived_state(self,
   upstream_states)`` without ``extra_Q`` / ``target_Q`` still runs cleanly in
   ``NetworkSolver``.
"""

from __future__ import annotations

import warnings
from typing import Any

import numpy as np
import pytest

import combaero as cb
from combaero.heat_transfer import ConvectiveSurface, SmoothModel
from combaero.network import (
    ChannelElement,
    EnergyBoundary,
    FlowNetwork,
    GasRadiation,
    HeatLoss,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    ThermalWall,
    WallLayer,
)
from combaero.network._eval_context import EvalContext
from combaero.network.components import _applied_heat

AIR = list(cb.mole_to_mass(cb.species.dry_air()))


def _freeze(val: Any) -> Any:
    if isinstance(val, np.ndarray):
        return ("ndarray", val.dtype.str, val.shape, val.tobytes())
    if isinstance(val, dict):
        return ("dict", tuple((k, _freeze(v)) for k, v in val.items()))
    if isinstance(val, list):
        return ("list", tuple(_freeze(v) for v in val))
    if isinstance(val, tuple):
        return ("tuple", tuple(_freeze(v) for v in val))
    if isinstance(val, (int, float, str, bool, type(None))):
        return (type(val).__name__, val)
    return ("id", id(val))


def _snapshot_obj(obj: Any) -> dict[str, Any]:
    return {k: _freeze(v) for k, v in vars(obj).items()}


def _kt_wall_and_target_network() -> FlowNetwork:
    """Two-sided radiative k(T) wall, one-sided HeatLoss k(T) wall, one-sided
    adiabatic k(T) wall, and fixed + Tt_target EnergyBoundaries."""
    net = FlowNetwork()
    net.add_node(PressureBoundary("h_in", Pt=2.0e5, Tt=1200.0, Y=AIR))
    net.add_node(PlenumNode("h_mid"))
    net.add_node(PressureBoundary("h_out", Pt=1.5e5, Tt=1200.0, Y=AIR))
    net.add_node(PressureBoundary("c_in", Pt=2.0e5, Tt=350.0, Y=AIR))
    net.add_node(PlenumNode("c_mid"))
    net.add_node(PressureBoundary("c_out", Pt=1.5e5, Tt=350.0, Y=AIR))

    net.nodes["h_mid"].add_energy_boundary(EnergyBoundary("fixed_q", Q=500.0))
    net.nodes["c_mid"].add_energy_boundary(EnergyBoundary("tgt_q", Tt_target=500.0))

    net.add_element(
        ChannelElement(
            "hot1",
            "h_in",
            "h_mid",
            length=0.3,
            diameter=0.04,
            surface=ConvectiveSurface(model=SmoothModel()),
        )
    )
    net.add_element(
        ChannelElement(
            "hot2",
            "h_mid",
            "h_out",
            length=0.3,
            diameter=0.04,
            surface=ConvectiveSurface(model=SmoothModel()),
        )
    )
    net.add_element(
        ChannelElement(
            "cold1",
            "c_in",
            "c_mid",
            length=0.3,
            diameter=0.02,
            surface=ConvectiveSurface(model=SmoothModel()),
        )
    )
    net.add_element(
        ChannelElement(
            "cold2",
            "c_mid",
            "c_out",
            length=0.3,
            diameter=0.02,
            surface=ConvectiveSurface(model=SmoothModel()),
        )
    )

    net.add_wall(
        ThermalWall(
            "w_two",
            "hot1",
            "cold1",
            layers=[WallLayer(0.002, 20.0, material="ss310")],
            contact_area=0.04,
            radiation_a=GasRadiation(beam_length=0.05),
        )
    )
    net.add_wall(
        ThermalWall(
            "w_loss",
            "hot2",
            None,
            side_b=HeatLoss(T_ext=300.0, h=50.0),
            layers=[WallLayer(0.002, 20.0, material="ss310")],
            contact_area=0.02,
        )
    )
    net.add_wall(
        ThermalWall(
            "w_adiab",
            "cold2",
            None,
            side_b="adiabatic",
            layers=[WallLayer(0.002, 20.0, material="ss310")],
            contact_area=0.02,
        )
    )
    return net


def test_wall_and_energy_boundary_immutable_during_solve_and_eval() -> None:
    """ThermalWall, WallLayer, and EnergyBoundary objects are never mutated by
    solve() or by eager/deferred _residuals_and_jacobian(xp)."""
    net = _kt_wall_and_target_network()

    wall_snaps = {wid: _snapshot_obj(w) for wid, w in net.walls.items()}
    layer_snaps = {
        (wid, i): _snapshot_obj(layer)
        for wid, w in net.walls.items()
        for i, layer in enumerate(w.layers)
    }
    eb_lists = {
        nid: list(getattr(node, "energy_boundaries", ())) for nid, node in net.nodes.items()
    }
    eb_snaps = {
        eb.id: _snapshot_obj(eb)
        for node in net.nodes.values()
        for eb in getattr(node, "energy_boundaries", ())
    }

    s = NetworkSolver(net)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sol = s.solve()
    assert sol["__success__"], sol.get("__message__")

    # Post-solve: all wall and EB results are reported in sol_dict and _last_solve_ctx.
    assert s._last_solve_ctx is not None
    for wid in ("w_two", "w_loss", "w_adiab"):
        assert len(sol[f"{wid}.T_interface"]) == 2
        assert sol[f"{wid}.kT_converged"] == 1.0
        assert sol[f"{wid}.material_in_range"] in (0.0, 1.0)
        assert wid in s._last_solve_ctx.wall_results
    assert np.isfinite(sol["tgt_q.Q"]) and sol["tgt_q.Q"] != 0.0
    # Cold adiabatic wall sits near 500 K, outside ss310's sourced range (>= 573 K),
    # while layer.in_range on the model stays untouched (True).
    assert sol["w_adiab.material_in_range"] == 0.0
    assert net.walls["w_adiab"].layers[0].in_range is True

    # Perturbed evaluation (eager + deferred) leaves all wall/layer/EB objects and
    # _last_solve_ctx.wall_results untouched.
    x_root = np.asarray(sol["__x_solution__"], dtype=float)
    xp = x_root * (1.0 + 0.015 * np.sin(np.arange(len(x_root), dtype=float) + 1.0))
    wall_res_before = {
        wid: (
            list(wr.profile),
            list(wr.layer_k),
            wr.kT_converged,
            list(wr.layers_in_range),
        )
        for wid, wr in s._last_solve_ctx.wall_results.items()
    }

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s._residuals_and_jacobian(xp, compute_jacobian=True)
        _, none_j = s._residuals_and_jacobian(xp, compute_jacobian=False)
        assert none_j is None
        assert s._jacobian_at_last(xp) is not None

    for wid, w in net.walls.items():
        assert _snapshot_obj(w) == wall_snaps[wid], wid
        for removed in ("_last_profile", "_last_k", "_kT_converged"):
            assert not hasattr(w, removed)
        for i, layer in enumerate(w.layers):
            assert _snapshot_obj(layer) == layer_snaps[(wid, i)], (wid, i)
    for nid, node in net.nodes.items():
        ebs = list(getattr(node, "energy_boundaries", ()))
        assert ebs == eb_lists[nid], nid
        assert not any(eb.id.startswith("_wall_") for eb in ebs)
        for eb in ebs:
            assert _snapshot_obj(eb) == eb_snaps[eb.id], eb.id
            assert not hasattr(eb, "Q_solved")

    assert not hasattr(s, "_wall_ebs")
    for wid, expected in wall_res_before.items():
        wr = s._last_solve_ctx.wall_results[wid]
        assert (
            list(wr.profile),
            list(wr.layer_k),
            wr.kT_converged,
            list(wr.layers_in_range),
        ) == expected


def _failed_kt_wall_retry_network() -> FlowNetwork:
    """Two-channel k(T)-walled network plus a stagnant Tt_target branch so the
    solve fails and discards bc_ramp_retry at a different wall temperature."""
    net = FlowNetwork()
    net.add_node(PressureBoundary("h_in", Pt=2.0e5, Tt=1200.0, Y=AIR))
    net.add_node(PlenumNode("h_mid"))
    net.add_node(PressureBoundary("h_out", Pt=1.5e5, Tt=1200.0, Y=AIR))
    net.add_node(PressureBoundary("c_in", Pt=2.0e5, Tt=350.0, Y=AIR))
    net.add_node(PlenumNode("c_mid"))
    net.add_node(PressureBoundary("c_out", Pt=1.5e5, Tt=350.0, Y=AIR))
    net.add_node(PlenumNode("dead"))
    net.add_node(PressureBoundary("dead_out", Pt=2.0e5, Tt=350.0, Y=AIR))
    net.nodes["dead"].add_energy_boundary(EnergyBoundary("impossible", Tt_target=900.0))

    net.add_element(
        OrificeElement("dead_o1", "c_in", "dead", Cd=0.6, diameter=0.01, correlation="fixed")
    )
    net.add_element(
        OrificeElement("dead_o2", "dead", "dead_out", Cd=0.6, diameter=0.01, correlation="fixed")
    )
    net.add_element(
        ChannelElement(
            "hot1",
            "h_in",
            "h_mid",
            length=0.3,
            diameter=0.04,
            surface=ConvectiveSurface(model=SmoothModel()),
        )
    )
    net.add_element(
        ChannelElement(
            "hot2",
            "h_mid",
            "h_out",
            length=0.3,
            diameter=0.04,
            surface=ConvectiveSurface(model=SmoothModel()),
        )
    )
    net.add_element(
        ChannelElement(
            "cold1",
            "c_in",
            "c_mid",
            length=0.3,
            diameter=0.02,
            surface=ConvectiveSurface(model=SmoothModel()),
        )
    )
    net.add_element(
        ChannelElement(
            "cold2",
            "c_mid",
            "c_out",
            length=0.3,
            diameter=0.02,
            surface=ConvectiveSurface(model=SmoothModel()),
        )
    )
    net.add_wall(
        ThermalWall(
            "w",
            "hot1",
            "cold1",
            layers=[WallLayer(0.002, 20.0, material="ss310")],
            contact_area=0.05,
        )
    )
    return net


def test_failed_solve_with_retries_restores_kt_wall_results() -> None:
    """After a FAILED solve that ran and discarded bc_ramp_retry on a k(T) wall,
    sol_dict wall keys and _last_solve_ctx.wall_results must both match a fresh
    evaluation at the returned __x_solution__."""
    s = NetworkSolver(_failed_kt_wall_retry_network())
    s.bc_ramp_retry = True
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sol = s.solve(timeout=15.0)
    assert not sol["__success__"]
    assert s._last_solve_ctx is not None

    x_ret = np.asarray(sol["__x_solution__"], dtype=float)
    assert np.array_equal(s._last_x, x_ret)

    # Fresh propagation at x_ret (never reading _last_solve_ctx).
    fresh_ctx = EvalContext()
    s._propagate_states(x_ret, with_relay=False, ctx=fresh_ctx)
    fresh_wr = fresh_ctx.wall_results["w"]

    saved_wr = s._last_solve_ctx.wall_results["w"]
    assert saved_wr.profile == pytest.approx(fresh_wr.profile, rel=1e-12, abs=1e-12)
    assert saved_wr.layer_k == pytest.approx(fresh_wr.layer_k, rel=1e-12, abs=1e-12)
    assert saved_wr.kT_converged == fresh_wr.kT_converged
    assert saved_wr.layers_in_range == fresh_wr.layers_in_range

    assert sol["w.T_interface"] == pytest.approx(fresh_wr.profile, rel=1e-12, abs=1e-12)
    assert sol["w.material_in_range"] == float(all(fresh_wr.layers_in_range))
    assert sol["w.kT_converged"] == float(fresh_wr.kT_converged)


def test_applied_heat_preserves_bit_exact_summation_order() -> None:
    """_applied_heat sums user EBs in insertion order, then wall extra_Q last,
    matching the IEEE-754 addition order when synthetic _wall_<nid> was appended."""
    node = PlenumNode("p")
    node.add_energy_boundary(EnergyBoundary("a", Q=1.0e16))
    node.add_energy_boundary(EnergyBoundary("t", Tt_target=600.0))
    node.add_energy_boundary(EnergyBoundary("b", Q=-1.0e16))

    target_q = 3.0
    wall_q = 7.0
    expected = (((0.0 + 1.0e16) + target_q) + (-1.0e16)) + wall_q
    reordered = ((0.0 + 1.0e16) + (-1.0e16)) + (target_q + wall_q)
    assert expected != reordered, "test values must distinguish summation order"

    got = _applied_heat(node, extra_Q=wall_q, target_Q={"t": target_q})
    assert got == expected


def test_wall_coupled_node_without_user_eb_reports_Q_withheld() -> None:
    """A wall-coupled interior node with no user EnergyBoundary still reports
    Q_withheld and Q_fraction. A stagnant node that is itself a wall's side is
    given none to withhold: the hot stream keeps the heat (#1644; the hot
    stream lost over 50 W to it, reported as withheld)."""
    net = FlowNetwork()
    net.add_node(PressureBoundary("h_in", Pt=2.0e5, Tt=1000.0, Y=AIR))
    net.add_node(PlenumNode("h_mid"))
    net.add_node(PressureBoundary("h_out", Pt=1.5e5, Tt=1000.0, Y=AIR))
    # Zero pressure drop on the cold side -> stagnant cold MomentumChamberNode
    # c_mid acting directly as wall side B (C_b = inf, nonzero wall Q > 0).
    net.add_node(PressureBoundary("c_in", Pt=1.5e5, Tt=300.0, Y=AIR))
    net.add_node(
        MomentumChamberNode(
            "c_mid",
            area=1.0e-3,
            Dh=0.03,
            surface=ConvectiveSurface(area=0.04, model=SmoothModel()),
        )
    )
    net.add_node(PressureBoundary("c_out", Pt=1.5e5, Tt=300.0, Y=AIR))

    for eid, a, b in (
        ("hot1", "h_in", "h_mid"),
        ("hot2", "h_mid", "h_out"),
        ("cold1", "c_in", "c_mid"),
        ("cold2", "c_mid", "c_out"),
    ):
        net.add_element(
            ChannelElement(
                eid,
                a,
                b,
                length=0.3,
                diameter=0.03,
                surface=ConvectiveSurface(model=SmoothModel()),
            )
        )
    net.add_wall(
        ThermalWall(
            "w",
            "hot1",
            "c_mid",
            layers=[WallLayer(0.002, 20.0)],
            contact_area=0.04,
        )
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sol = NetworkSolver(net).solve()
    assert sol["__success__"], sol.get("__message__")
    # Both wall-coupled nodes have no user EBs yet still report Q_withheld/Q_fraction.
    for nid in ("h_mid", "c_mid"):
        assert not net.nodes[nid].energy_boundaries
        assert f"{nid}.Q_withheld" in sol
        assert f"{nid}.Q_fraction" in sol
        assert f"{nid}.Q" not in sol
        assert sol[f"{nid}.Q_fraction"] == 0.0
    assert sol["h_mid.Q_withheld"] == 0.0
    assert sol["c_mid.Q_withheld"] == 0.0
    assert abs(sol["w.Q"]) < 1e-9
    assert sol["h_mid.Tt"] == pytest.approx(1000.0, abs=1e-9)


@pytest.mark.parametrize("mode", ["wall", "target", "both"])
def test_legacy_node_subclass_refused_on_walled_or_target_node(mode: str) -> None:
    """A custom node overriding compute_derived_state without extra_Q/target_Q
    or **kwargs is refused in _build_x0 with TypeError when wall-coupled or
    holding a Tt_target boundary so heat is never silently dropped."""

    class LegacyPlenum(PlenumNode):
        def compute_derived_state(self, upstream_states: list) -> tuple[float, list[float], Any]:
            return super().compute_derived_state(upstream_states)

    net = FlowNetwork()
    net.add_node(PressureBoundary("h_in", Pt=2.0e5, Tt=900.0, Y=AIR))
    net.add_node(LegacyPlenum("h_mid"))
    net.add_node(PressureBoundary("h_out", Pt=1.5e5, Tt=900.0, Y=AIR))
    net.add_element(
        ChannelElement(
            "hot1",
            "h_in",
            "h_mid",
            length=0.3,
            diameter=0.03,
            surface=ConvectiveSurface(model=SmoothModel()),
        )
    )
    net.add_element(
        ChannelElement(
            "hot2",
            "h_mid",
            "h_out",
            length=0.3,
            diameter=0.03,
            surface=ConvectiveSurface(model=SmoothModel()),
        )
    )
    if mode in ("wall", "both"):
        net.add_node(PressureBoundary("c_in", Pt=2.0e5, Tt=350.0, Y=AIR))
        net.add_node(PlenumNode("c_mid"))
        net.add_node(PressureBoundary("c_out", Pt=1.5e5, Tt=350.0, Y=AIR))
        net.add_element(
            ChannelElement(
                "cold1",
                "c_in",
                "c_mid",
                length=0.3,
                diameter=0.03,
                surface=ConvectiveSurface(model=SmoothModel()),
            )
        )
        net.add_element(
            ChannelElement(
                "cold2",
                "c_mid",
                "c_out",
                length=0.3,
                diameter=0.03,
                surface=ConvectiveSurface(model=SmoothModel()),
            )
        )
        net.add_wall(
            ThermalWall("w", "hot1", "cold1", layers=[WallLayer(0.002, 20.0)], contact_area=0.02)
        )
    if mode in ("target", "both"):
        net.nodes["h_mid"].add_energy_boundary(EnergyBoundary("tq", Tt_target=1000.0))

    with pytest.raises(
        TypeError,
        match=r"Node 'h_mid' \(LegacyPlenum\).*extra_Q.*target_Q",
    ):
        NetworkSolver(net).solve()


def test_custom_node_subclass_without_extra_Q_works_in_solver() -> None:
    """A custom PlenumNode subclass overriding compute_derived_state(self,
    upstream_states) without extra_Q/target_Q still runs in NetworkSolver on a
    non-walled node, and one forwarding **kwargs receives wall extra_Q."""

    class LegacyPlenum(PlenumNode):
        def compute_derived_state(self, upstream_states: list) -> tuple[float, list[float], Any]:
            return super().compute_derived_state(upstream_states)

    class WallAwarePlenum(PlenumNode):
        def compute_derived_state(
            self, upstream_states: list, **kwargs: Any
        ) -> tuple[float, list[float], Any]:
            return super().compute_derived_state(upstream_states, **kwargs)

    net = FlowNetwork()
    net.add_node(PressureBoundary("h_in", Pt=2.0e5, Tt=900.0, Y=AIR))
    net.add_node(WallAwarePlenum("h_mid"))
    net.add_node(LegacyPlenum("h_after"))
    net.add_node(PressureBoundary("h_out", Pt=1.5e5, Tt=900.0, Y=AIR))
    net.add_node(PressureBoundary("c_in", Pt=2.0e5, Tt=350.0, Y=AIR))
    net.add_node(PlenumNode("c_mid"))
    net.add_node(PressureBoundary("c_out", Pt=1.5e5, Tt=350.0, Y=AIR))
    for eid, a, b in (
        ("hot1", "h_in", "h_mid"),
        ("hot2", "h_mid", "h_after"),
        ("hot3", "h_after", "h_out"),
        ("cold1", "c_in", "c_mid"),
        ("cold2", "c_mid", "c_out"),
    ):
        net.add_element(
            ChannelElement(
                eid,
                a,
                b,
                length=0.3,
                diameter=0.03,
                surface=ConvectiveSurface(model=SmoothModel()),
            )
        )
    net.add_wall(
        ThermalWall("w", "hot1", "cold1", layers=[WallLayer(0.002, 20.0)], contact_area=0.02)
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sol = NetworkSolver(net).solve()
    assert sol["__success__"], sol.get("__message__")
    assert sol["h_mid.Tt"] < 900.0
    assert sol["h_after.Tt"] == pytest.approx(sol["h_mid.Tt"], rel=1e-12)
