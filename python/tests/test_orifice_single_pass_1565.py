"""Regression bounds for single-pass Cd and lazy Jacobian evaluation (#1565).

OrificeElement (and its effusion, film, slot and impingement subclasses) must:
- evaluate cb.hole_cd_compose once per state (never a second time to build
  partials for the same state);
- skip _HoleCdChain._dcd_by_name and viscosity gradients in inner consistency
  iterations and on residual-only evaluations (LazyJacobian);
- compute drive_pair once per orifice row instead of repeating it per inner
  iteration or per kernel/Cd call.

Every test below fails on main (4b13ce0c), where each orifice row evaluated the
Cd chain twice per state, built the full partial table on every inner iterate,
and rebuilt drive_pair on every flow and Cd call.
"""

from __future__ import annotations

import sys
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    FlowNetwork,
    HoleCd,
    ImpingementArray,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)
from combaero.network.components import OrificeElement as _OrificeElement
from combaero.network.hole_cd import _HoleCdChain

sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_effusion_liner as tl  # noqa: E402

Y_AIR = list(cb.species.dry_air_mass())


def _count_calls(monkeypatch: pytest.MonkeyPatch, fn: Any) -> dict[str, int]:
    counts = {
        "rows": 0,
        "hole_cd_compose": 0,
        "_dcd_by_name": 0,
        "drive_pair": 0,
        "supply_crossflow": 0,
        "_re_viscosity_dnames": 0,
    }

    with monkeypatch.context() as mp:

        def wrap(target: Any, attr: str, key: str) -> None:
            raw = target.__dict__.get(attr)
            orig = getattr(target, attr)

            def wrapped(*args: Any, **kwargs: Any) -> Any:
                counts[key] += 1
                return orig(*args, **kwargs)

            if isinstance(raw, staticmethod):
                mp.setattr(target, attr, staticmethod(wrapped))
            else:
                mp.setattr(target, attr, wrapped)

        wrap(_OrificeElement, "residuals", "rows")
        wrap(cb, "hole_cd_compose", "hole_cd_compose")
        wrap(_HoleCdChain, "_dcd_by_name", "_dcd_by_name")
        wrap(_HoleCdChain, "drive_pair", "drive_pair")
        wrap(_HoleCdChain, "supply_crossflow", "supply_crossflow")
        wrap(_HoleCdChain, "_re_viscosity_dnames", "_re_viscosity_dnames")

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fn()
    return counts


def _effusion_liner_solver() -> tuple[NetworkSolver, np.ndarray]:
    g = tl._net(tl._liner(4), p_in=1.5e5, p_out=1.1e5)
    s = NetworkSolver(g)
    x0 = np.array(s._build_x0(), dtype=float)
    return s, x0


def _impingement_solver(correlation: str) -> tuple[NetworkSolver, np.ndarray]:
    g = FlowNetwork()
    d_jet = 0.00254
    g.add_node(PressureBoundary("sup", Pt=3.0e5 * 1.03, Tt=600.0, Y=Y_AIR))
    g.add_node(PressureBoundary("ex", Pt=3.0e5, Tt=600.0, Y=Y_AIR))
    ImpingementArray(
        "ia",
        n_rows=4,
        d_jet=d_jet,
        xn_d=5.0,
        yn_d=4.0,
        z_d=1.0,
        span=12 * 4.0 * d_jet,
        plate_thickness=d_jet,
        hole_cd=HoleCd(correlation=correlation, exit_crossflow="rogers_hersh_1976"),
    ).add_to(g, "sup", "ex")
    s = NetworkSolver(g)
    x0 = np.array(s._build_x0(), dtype=float)
    return s, x0


def _pipe_orifice_solver(correlation: str) -> tuple[NetworkSolver, np.ndarray]:
    g = FlowNetwork()
    g.add_node(PressureBoundary("in", Pt=2.0e5, Tt=500.0, Y=Y_AIR))
    g.add_node(PlenumNode("p1"))
    g.add_node(PlenumNode("p2"))
    g.add_node(PressureBoundary("out", Pt=1.5e5, Tt=500.0, Y=Y_AIR))
    g.add_element(ChannelElement("c1", "in", "p1", length=0.2, diameter=0.05))
    g.add_element(
        OrificeElement(
            "o",
            "p1",
            "p2",
            diameter=0.025,
            hole_cd=HoleCd(correlation=correlation, Cd=0.62 if correlation == "fixed" else None),
        )
    )
    g.add_element(ChannelElement("c2", "p2", "out", length=0.2, diameter=0.05))
    s = NetworkSolver(g)
    x0 = np.array(s._build_x0(), dtype=float)
    return s, x0


def test_effusion_row_evaluates_cd_single_pass_and_defers_partials(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Duct-fed effusion panels (_self_consistent_residuals): residual-only
    calls build zero partial tables, and Jacobian calls build one per panel
    without re-evaluating cb.hole_cd_compose."""
    s, x0 = _effusion_liner_solver()
    n_panels = 4

    c_res = _count_calls(monkeypatch, lambda: s._residuals(x0))
    c_jac = _count_calls(monkeypatch, lambda: s._residuals_and_jacobian(x0))

    assert c_res["rows"] == n_panels
    assert c_jac["rows"] == n_panels
    # Residual-only: never builds full Cd partial tables or viscosity gradients.
    assert c_res["_dcd_by_name"] == 0
    assert c_res["_re_viscosity_dnames"] == 0
    assert c_res["drive_pair"] == n_panels
    assert c_res["supply_crossflow"] == n_panels
    # Jacobian: one partial-table build per panel, zero extra hole_cd_compose calls.
    assert c_jac["_dcd_by_name"] == n_panels
    assert c_jac["_re_viscosity_dnames"] == n_panels
    assert c_jac["drive_pair"] == n_panels
    assert c_jac["supply_crossflow"] == n_panels
    assert c_jac["hole_cd_compose"] == c_res["hole_cd_compose"]
    # Single-pass inner loop: at most 6 hole_cd_compose per panel (was ~10-12 on main).
    assert c_res["hole_cd_compose"] <= 6 * n_panels


@pytest.mark.parametrize("correlation", ["fixed", "IdelchikThick"])
def test_impingement_row_evaluates_cd_single_pass_and_defers_partials(
    correlation: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Impingement rows (simple path for fixed, self-consistent for IdelchikThick):
    residual-only calls skip _dcd_by_name, and Jacobian calls reuse the same
    hole_cd_compose count with at most one _dcd_by_name per row."""
    s, x0 = _impingement_solver(correlation)
    n_rows = 4

    c_res = _count_calls(monkeypatch, lambda: s._residuals(x0))
    c_jac = _count_calls(monkeypatch, lambda: s._residuals_and_jacobian(x0))

    assert c_res["rows"] == n_rows
    assert c_jac["rows"] == n_rows
    assert c_res["_dcd_by_name"] == 0
    assert c_res["drive_pair"] == n_rows
    assert c_jac["_dcd_by_name"] == n_rows
    assert c_jac["drive_pair"] == n_rows
    assert c_jac["hole_cd_compose"] == c_res["hole_cd_compose"]
    if correlation == "fixed":
        assert c_res["hole_cd_compose"] == n_rows
    else:
        assert c_res["hole_cd_compose"] <= 5 * n_rows


@pytest.mark.parametrize("correlation", ["fixed", "ReaderHarrisGallagher"])
def test_pipe_orifice_evaluates_cd_once_and_defers_partials(
    correlation: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    """In-pipe orifice (_flow_consistent_residuals with own_cd=False): one
    hole_cd_compose for both residual and Jacobian, zero _dcd_by_name on
    residual-only, one _dcd_by_name on Jacobian."""
    s, x0 = _pipe_orifice_solver(correlation)

    c_res = _count_calls(monkeypatch, lambda: s._residuals(x0))
    c_jac = _count_calls(monkeypatch, lambda: s._residuals_and_jacobian(x0))

    assert c_res["rows"] == 1
    assert c_res["hole_cd_compose"] == 1
    assert c_res["_dcd_by_name"] == 0
    assert c_res["drive_pair"] == 1
    assert c_jac["rows"] == 1
    assert c_jac["hole_cd_compose"] == 1
    assert c_jac["_dcd_by_name"] == 1
    assert c_jac["drive_pair"] == 1
