"""Regression tests for constant_k tee flow reporting and missing m_dot handling.

1. `ConstantKTeeElement.diagnostics` omitted `m_dot_com`, `m_dot_straight`,
   `m_dot_branch` (and `K11`/`K12` in merge mode), so `_build_result_objects`
   fell back to 0.0 and reported `m_dot = 0.0` even with 1 kg/s flowing.
2. `_build_result_objects` must never fabricate `0.0` when an element has no
   `m_dot` unknown or flow diagnostic: it must record `math.nan` (serialized
   as `null` in JSON).
"""

from __future__ import annotations

import json
import math
import warnings
from types import SimpleNamespace

import pytest
from _asgi_client import request

from gui.backend.main import app
from gui.backend.runner import _build_result_objects
from gui.backend.schemas import ElementResult, SolveResponse


def _node(nid: str, ntype: str, data: dict | None = None) -> dict:
    return {"id": nid, "type": ntype, "position": {"x": 0.0, "y": 0.0}, "data": data or {}}


def _edge(eid: str, src: str, tgt: str, sh: str | None = None, th: str | None = None) -> dict:
    e: dict = {"id": eid, "source": src, "target": tgt, "data": {}}
    if sh:
        e["sourceHandle"] = sh
    if th:
        e["targetHandle"] = th
    return e


def _constant_k_tee_branch_network(m_dot: float = 1.0) -> dict:
    return {
        "nodes": [
            _node("in", "mass_boundary", {"m_dot": m_dot, "Tt": 300.0}),
            _node("c1", "channel", {"L": 0.5, "D": 0.2}),
            _node(
                "tee",
                "mpce_tee",
                {
                    "flow_direction": "branch",
                    "junction_model": "constant_k",
                    "theta_deg": 90.0,
                },
            ),
            _node("c2", "channel", {"L": 0.5, "D": 0.2}),
            _node("c3", "channel", {"L": 0.5, "D": 0.2}),
            _node("o1", "pressure_boundary", {"Pt": 1.0e5, "Tt": 300.0}),
            _node("o2", "pressure_boundary", {"Pt": 1.0e5, "Tt": 300.0}),
        ],
        "edges": [
            _edge("e1", "in", "c1"),
            _edge("e2", "c1", "tee", th="port-common-target"),
            _edge("e3", "tee", "c2", sh="port-straight-source"),
            _edge("e4", "c2", "o1"),
            _edge("e5", "tee", "c3", sh="port-branch-source"),
            _edge("e6", "c3", "o2"),
        ],
        "solver_settings": {"timeout": 20.0},
    }


def _constant_k_tee_merge_network(m_str: float = 0.6, m_br: float = 0.4) -> dict:
    return {
        "nodes": [
            _node("in1", "mass_boundary", {"m_dot": m_str, "Tt": 300.0}),
            _node("in2", "mass_boundary", {"m_dot": m_br, "Tt": 300.0}),
            _node("c1", "channel", {"L": 0.5, "D": 0.2}),
            _node("c2", "channel", {"L": 0.5, "D": 0.2}),
            _node(
                "tee",
                "mpce_tee",
                {
                    "flow_direction": "merge",
                    "junction_model": "constant_k",
                    "theta_deg": 90.0,
                },
            ),
            _node("c3", "channel", {"L": 0.5, "D": 0.2}),
            _node("out", "pressure_boundary", {"Pt": 1.0e5, "Tt": 300.0}),
        ],
        "edges": [
            _edge("e1", "in1", "c1"),
            _edge("e2", "c1", "tee", th="port-straight-target"),
            _edge("e3", "in2", "c2"),
            _edge("e4", "c2", "tee", th="port-branch-target"),
            _edge("e5", "tee", "c3", sh="port-common-source"),
            _edge("e6", "c3", "out"),
        ],
        "solver_settings": {"timeout": 20.0},
    }


def test_constant_k_tee_branch_reports_real_mass_flow() -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        resp = request(app, "POST", "/solve", json_body=_constant_k_tee_branch_network(1.0))
    assert resp.status_code == 200, resp.text[:300]
    body = resp.json()
    assert body["success"] is True, body["message"]

    tee = body["element_results"]["tee"]
    assert tee["m_dot"] == pytest.approx(1.0, rel=1e-4)
    assert tee["m_dot_com"] == pytest.approx(1.0, rel=1e-4)
    assert tee["m_dot_straight"] + tee["m_dot_branch"] == pytest.approx(1.0, rel=1e-4)
    assert tee["m_dot_straight"] == pytest.approx(body["element_results"]["c2"]["m_dot"], rel=1e-4)
    assert tee["m_dot_branch"] == pytest.approx(body["element_results"]["c3"]["m_dot"], rel=1e-4)


def test_constant_k_tee_merge_reports_real_mass_flow_and_k_aliases() -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        resp = request(app, "POST", "/solve", json_body=_constant_k_tee_merge_network(0.6, 0.4))
    assert resp.status_code == 200, resp.text[:300]
    body = resp.json()
    assert body["success"] is True, body["message"]

    tee = body["element_results"]["tee"]
    assert tee["m_dot"] == pytest.approx(1.0, rel=1e-4)
    assert tee["m_dot_com"] == pytest.approx(1.0, rel=1e-4)
    assert tee["m_dot_straight"] == pytest.approx(0.6, rel=1e-4)
    assert tee["m_dot_branch"] == pytest.approx(0.4, rel=1e-4)
    assert tee["K11"] == pytest.approx(tee["K_straight"])
    assert tee["K12"] == pytest.approx(tee["K_branch"])


def test_missing_element_m_dot_is_nan_not_zero() -> None:
    """When neither `<id>.m_dot` nor a flow diagnostic exists, m_dot is NaN (null in JSON)."""
    fake_net = SimpleNamespace(nodes={}, elements={"mystery": object()}, walls={})
    _, element_results, _ = _build_result_objects(
        {"__success__": False, "__element_diag__": {"mystery": {}}},
        fake_net,
    )
    assert math.isnan(element_results["mystery"].m_dot)
    assert math.isnan(ElementResult().m_dot)

    payload = json.loads(
        SolveResponse(success=False, element_results=element_results).model_dump_json()
    )
    assert payload["element_results"]["mystery"]["m_dot"] is None
