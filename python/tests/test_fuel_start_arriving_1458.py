"""FuelBoundary start guess uses the oxidizer as it arrives (#1458).

``_fuel_guess`` runs before ``x0`` is assembled and reads oxidizer sources at
their boundary ``Tt``. Behind a compressor (300 K air compressed to 470 K),
targets between the 300 K peak (2327.7 K) and the 470 K peak (2435 K) had no
root at the boundary temperature, so the start fell back to ``0.01 * m_air``:
the 2350 K rich case landed on the lean side and failed, and the 2350 K lean
case converged only through the incompressible warm-start auto-retry.

After ``x0`` is built, ``_seed_fuel_starts`` runs one state propagation on
``x0`` and calls ``_fuel_inflows`` (via ``_node_inflow_streams``) to refine
each controller's ``ln(m_dot)`` and fuel-only path flows, then restores all
solver and model state touched by the probe propagation so ``F(x)`` is
unchanged.
"""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest

import combaero as cb
import combaero.network as cbn
from combaero.network import NetworkSolver

_Y_AIR = list(cb.species.dry_air_mass())
_Y_CH4 = list(cb.species.to_mass(cb.species.pure_species("CH4")))
_ORIFICE = {"Cd": 0.8, "correlation": "fixed", "in_pipe": False}


def _compressor_fed_burner(
    target: float, branch: str, m_dot_guess: float | None = None
) -> cbn.FlowNetwork:
    """MassFlowBoundary air (0.3 kg/s, 300 K) -> orifice -> plenum ->
    CompressorElement (PR 4, eta 0.85) -> CombustorNode burner (complete) ->
    orifice -> 3 bar; CH4 FuelBoundary (300 K) -> orifice (5 mm) -> burner."""
    g = cbn.FlowNetwork()
    g.add_node(cbn.MassFlowBoundary("air", m_dot=0.3, Tt=300.0, Y=_Y_AIR))
    g.add_node(cbn.PlenumNode("airp"))
    g.add_node(cbn.CombustorNode("burner", method="complete"))
    g.add_node(cbn.PressureBoundary("out", Pt=3e5, Tt=300.0, Y=_Y_AIR))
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
    g.add_element(cbn.CompressorElement("comp", "airp", "burner", pressure_ratio=4.0, eta_is=0.85))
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


def test_compressor_fed_rich_2350_lands_on_rich_root() -> None:
    """#1458 reproducer: 2350 K rich behind a PR 4 compressor starts from the
    470 K compressor outlet and converges directly onto its rich root."""
    g = _compressor_fed_burner(2350.0, "rich")
    s = NetworkSolver(g)
    x0 = s._build_x0()  # noqa: SLF001
    m_start = math.exp(x0[s._name_to_index["fuel.ln_m_dot"]])  # noqa: SLF001
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    assert r["burner.Tt"] == pytest.approx(2350.0, abs=1e-3)
    assert r["fuel.phi"] > 1.0
    assert r["comp.Tt_out"] == pytest.approx(470.053, abs=0.01)
    assert m_start == pytest.approx(r["fuel.m_dot"], rel=1e-3)
    assert x0[s._name_to_index["inj.m_dot"]] == pytest.approx(m_start, rel=1e-12)  # noqa: SLF001


def test_compressor_fed_lean_2350_converges_without_auto_retry() -> None:
    """#1458 reproducer: 2350 K lean behind the compressor starts at its lean
    root and converges directly without auto-retry."""
    g = _compressor_fed_burner(2350.0, "lean")
    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60.0, auto_retry=False)
    assert r["__success__"], r["__message__"]
    assert r["burner.Tt"] == pytest.approx(2350.0, abs=1e-3)
    assert r["fuel.phi"] < 1.0
    assert "retry" not in str(r["__message__"]).lower()


def test_preheated_oxidizer_rich_2350_lands_on_rich_root() -> None:
    """Upstream heat addition raises the arriving oxidizer to ~470 K; the same
    _fuel_inflows start path puts 2350 K rich on its rich root directly."""
    g = _preheated_burner(2350.0, "rich")
    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60.0, auto_retry=False)
    assert r["__success__"], r["__message__"]
    assert r["burner.Tt"] == pytest.approx(2350.0, abs=1e-3)
    assert r["fuel.phi"] > 1.0


def test_explicit_m_dot_guess_is_not_overridden() -> None:
    """A user-supplied m_dot_guess is kept unchanged by start refinement."""
    g = _compressor_fed_burner(2350.0, "rich", m_dot_guess=0.025)
    s = NetworkSolver(g)
    x0 = s._build_x0()  # noqa: SLF001
    assert math.exp(x0[s._name_to_index["fuel.ln_m_dot"]]) == pytest.approx(  # noqa: SLF001
        0.025, rel=1e-12
    )
    assert x0[s._name_to_index["inj.m_dot"]] == pytest.approx(0.025, rel=1e-12)  # noqa: SLF001


def _model_attrs(net: cbn.FlowNetwork) -> dict[str, dict[str, object]]:
    out: dict[str, dict[str, object]] = {}
    for nid, n in net.nodes.items():
        out[f"node:{nid}"] = {k: v for k, v in n.__dict__.items() if k != "energy_boundaries"}
        for eb in getattr(n, "energy_boundaries", None) or ():
            out[f"eb:{nid}:{eb.id}"] = dict(eb.__dict__)
    for eid, e in net.elements.items():
        out[f"elem:{eid}"] = dict(e.__dict__)
    for wid, w in net.walls.items():
        out[f"wall:{wid}"] = dict(w.__dict__)
    return out


def test_fuel_start_refinement_has_no_side_effects(monkeypatch: pytest.MonkeyPatch) -> None:
    """Refining x0 leaves every model attribute identical to an unrefined build
    and produces the exact same residual function F(x) at any x."""
    g_ref = _compressor_fed_burner(2350.0, "rich")
    s_ref = NetworkSolver(g_ref)
    x0_ref = s_ref._build_x0()  # noqa: SLF001
    attrs_ref = _model_attrs(g_ref)

    monkeypatch.setattr(NetworkSolver, "_seed_fuel_starts", lambda self, x0: None)
    g_raw = _compressor_fed_burner(2350.0, "rich")
    s_raw = NetworkSolver(g_raw)
    x0_raw = s_raw._build_x0()  # noqa: SLF001
    attrs_raw = _model_attrs(g_raw)

    assert s_ref.unknown_names == s_raw.unknown_names
    fuel_names = {"fuel.ln_m_dot", "inj.m_dot"}
    for i, name in enumerate(s_ref.unknown_names):
        if name in fuel_names:
            assert x0_ref[i] != x0_raw[i]
        else:
            assert x0_ref[i] == x0_raw[i], name

    # Model attributes are identical (compare keys and values; skip object-identity refs).
    assert attrs_ref.keys() == attrs_raw.keys()
    for key in attrs_ref:
        assert attrs_ref[key].keys() == attrs_raw[key].keys(), key
        for attr, val_ref in attrs_ref[key].items():
            val_raw = attrs_raw[key][attr]
            if isinstance(val_ref, (int, float, str, bool, type(None))):
                assert val_ref == val_raw, (key, attr, val_ref, val_raw)

    # F(x) is bit-for-bit identical at both x0_raw and x0_ref.
    for x_probe in (x0_raw, x0_ref):
        F_ref, _ = s_ref._residuals_and_jacobian(x_probe, compute_jacobian=False)  # noqa: SLF001
        F_raw, _ = s_raw._residuals_and_jacobian(x_probe, compute_jacobian=False)  # noqa: SLF001
        assert np.array_equal(F_ref, F_raw)
