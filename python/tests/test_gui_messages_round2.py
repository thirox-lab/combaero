"""Tests for GUI message humanization, advice extraction, display naming,
partial resolve_preview, option refusals, and zero-flow diagnosis.
"""

from __future__ import annotations

import math

import pytest

from combaero.network import (
    ChannelElement,
    CompressorElement,
    FlowNetwork,
    MassFlowBoundary,
    MomentumChamberNode,
    PlenumNode,
    PressureBoundary,
)
from combaero.network.ejector_element import EjectorElement
from gui.backend.graph_builder import build_network_for_preview, build_network_from_schema
from gui.backend.main import _resolve_preview_sync
from gui.backend.messages import (
    extract_solve_advice,
    humanize,
    node_display_names,
    translate_terms,
    zero_flow_reason,
)
from gui.backend.resolve_preview import preview_option_refusals
from gui.backend.results import load_results
from gui.backend.runner import NetworkRunner
from gui.backend.schemas import NetworkGraphSchema


def _node(nid: str, ntype: str, data: dict | None = None) -> dict:
    return {
        "id": nid,
        "type": ntype,
        "position": {"x": 0.0, "y": 0.0},
        "data": {"id": nid, **(data or {})},
    }


def _edge(
    eid: str,
    src: str,
    tgt: str,
    src_handle: str | None = "flow-source",
    tgt_handle: str | None = "flow-target",
) -> dict:
    return {
        "id": eid,
        "source": src,
        "target": tgt,
        "sourceHandle": src_handle,
        "targetHandle": tgt_handle,
        "data": {},
    }


# ---------------------------------------------------------------------------
# Item 2: Readable, stable node display names
# ---------------------------------------------------------------------------


def test_node_display_names_uses_label_or_stable_display_index() -> None:
    schema = NetworkGraphSchema(
        nodes=[
            _node("node_1798001", "channel", {"display_index": 1}),
            _node("node_1798003", "channel", {"display_index": 3}),
            _node("node_1798004", "channel", {"label": "Hot Duct", "display_index": 4}),
            _node("node_1798005", "pressure_boundary", {}),
        ],
        edges=[],
    )
    names = node_display_names(schema)
    assert names["node_1798001"] == "Channel 1"
    # Deleting Channel 2 leaves Channel 3 as Channel 3.
    assert names["node_1798003"] == "Channel 3"
    assert names["node_1798004"] == "Hot Duct"
    assert names["node_1798005"] == "Pressure Boundary 1"


def test_node_display_names_skips_used_indices_for_unindexed_nodes() -> None:
    schema = NetworkGraphSchema(
        nodes=[
            _node("node_a", "channel", {"display_index": 2}),
            _node("node_b", "channel", {}),
            _node("node_c", "channel", {}),
        ],
        edges=[],
    )
    names = node_display_names(schema)
    assert names["node_a"] == "Channel 2"
    assert names["node_b"] == "Channel 1"
    assert names["node_c"] == "Channel 3"


def test_humanize_keeps_labelled_type_and_uses_stable_unlabelled_name() -> None:
    schema = NetworkGraphSchema(
        nodes=[
            _node("node_1798123456", "channel", {"display_index": 1}),
            _node("node_1798999999", "channel", {"display_index": 2}),
            _node("node_1798000001", "mpce_tee", {"label": "T1"}),
        ],
        edges=[],
    )
    msg = humanize("Element 'node_1798999999' is not fully connected.", schema)
    assert "Channel 2" in msg
    assert "node_1798999999" not in msg

    labelled_raw = "Element '__tee_step__node_1798000001_straight' failed on 'node_1798000001'."
    once = humanize(labelled_raw, schema)
    assert "the area step at T1 (Tee) port straight (s)" in once
    assert "'node_1798000001' [T1 (Tee)]" in once
    # Idempotent: a second pass must not double-translate or double-bracket.
    assert humanize(once, schema) == once


def test_csv_export_adds_readable_name_column_and_keeps_load_results_intact() -> None:
    graph = {
        "nodes": [
            _node("node_1798001", "pressure_boundary", {"Pt": 120000.0, "Tt": 300.0}),
            _node("node_1798002", "channel", {"L": 1.0, "D": 0.05, "display_index": 2}),
            _node("node_1798003", "pressure_boundary", {"Pt": 100000.0, "Tt": 300.0}),
        ],
        "edges": [
            _edge("e1", "node_1798001", "node_1798002"),
            _edge("e2", "node_1798002", "node_1798003"),
        ],
    }
    res = NetworkRunner.from_dict(graph).solve(timeout=30.0)
    assert res.success
    df = res.to_dataframe()
    assert "name" in df.columns
    assert list(df.columns)[:6] == [
        "type",
        "kind",
        "is_boundary",
        "combustion_method",
        "id",
        "label",
    ]
    ch_row = df[df["id"] == "node_1798002"].iloc[0]
    assert ch_row["name"] == "Channel 2"
    # load_results treats 'name' as metadata (not an output quantity).
    table = load_results(df)
    assert ("outputs", "node_1798002", "name") not in table.columns
    assert ("outputs", "node_1798002", "m_dot") in table.columns


# ---------------------------------------------------------------------------
# Item 4: Internal-name edge translation table & false hint guard
# ---------------------------------------------------------------------------


def test_translate_terms_maps_internal_names_once_without_double_translation() -> None:
    assert '"Deep Hole in Wall (Idelchik 4-18a)"' in translate_terms(
        "Use Idelchik1966Thick for a short hole."
    )
    assert 'untick "In a pipe"' in translate_terms("for a lumped restriction set in_pipe=False")
    assert "Momentum Chamber" in translate_terms("must be a MomentumChamberNode")
    assert "MomentumChamberNode" not in translate_terms("must be a MomentumChamberNode")
    # Single-pass and idempotent: Lichtarowicz1965 must not be re-translated inside its label.
    once = translate_terms("Use Lichtarowicz1965 for long holes.")
    assert once == 'Use "Long Orifice (Lichtarowicz 1965)" for long holes.'
    assert translate_terms(once) == once


def test_rowbury_plenum_refusal_does_not_trigger_tee_port_hint() -> None:
    schema = NetworkGraphSchema(
        nodes=[
            _node("node_1798001", "effusion_plate", {"display_index": 1}),
            _node("node_1798002", "plenum", {"display_index": 1}),
        ],
        edges=[],
    )
    raw = (
        "EffusionPlateElement 'node_1798001': exit_crossflow='rowbury_2001' needs a flowing "
        "discharge node, which must be a MomentumChamberNode with an area (got PlenumNode 'node_1798002')."
    )
    out = humanize(raw, schema)
    assert "Momentum Chamber" in out
    assert "Plenum 1" in out
    assert "MomentumChamberNode" not in out
    assert "PlenumNode" not in out
    # Must NOT emit the tee/ejector port hint.
    assert "connect this port through an element" not in out


def test_tee_port_error_still_triggers_port_hint() -> None:
    schema = NetworkGraphSchema(
        nodes=[_node("node_1798001", "mpce_tee", {"display_index": 1})],
        edges=[],
    )
    raw = "Tee port '__tee_jct__node_1798001_common' must be a MomentumChamberNode."
    out = humanize(raw, schema)
    assert "connect this port through an element" in out
    assert "Tee 1 port common (c)" in out


# ---------------------------------------------------------------------------
# Item 1: Structured solve advice extraction
# ---------------------------------------------------------------------------


def test_extract_solve_advice_surfaces_ejector_no_root_hint() -> None:
    import combaero as cb

    y_air = list(cb.mole_to_mass(cb.species.dry_air()))
    net = FlowNetwork()
    net.add_node(PressureBoundary("pb_p", Pt=3.0e5, Tt=300.0, Y=y_air))
    net.add_node(PressureBoundary("pb_s", Pt=1.0e5, Tt=300.0, Y=y_air))
    net.add_node(PressureBoundary("pb_o", Pt=2.8e5, Tt=300.0, Y=y_air))
    net.add_node(MomentumChamberNode("mc_p", area=1.0e-3))
    net.add_node(MomentumChamberNode("mc_s", area=1.0e-3))
    net.add_node(MomentumChamberNode("mc_o", area=1.0e-3))
    net.add_element(ChannelElement("ch_p", "pb_p", "mc_p", length=0.1, diameter=0.03))
    net.add_element(ChannelElement("ch_s", "pb_s", "mc_s", length=0.1, diameter=0.03))
    net.add_element(ChannelElement("ch_o", "mc_o", "pb_o", length=0.1, diameter=0.03))
    net.add_element(
        EjectorElement(
            "node_1798500",
            primary_node="mc_p",
            secondary_node="mc_s",
            outlet_node="mc_o",
            throat_area=3.14e-5,
            nozzle_exit_area=1.0e-4,
            mixing_area=4.0e-4,
        )
    )
    schema = NetworkGraphSchema(
        nodes=[_node("node_1798500", "ejector", {"display_index": 1})],
        edges=[],
    )
    result = {
        "__success__": False,
        "__outcome__": "no_progress",
        "__message__": "Solver did not converge.",
    }
    advice = extract_solve_advice(result, net, schema)
    assert len(advice) >= 1
    first = advice[0]
    assert "lower the outlet pressure or raise the primary supply" in first["text"]
    assert "Ejector 1" in first["text"]
    assert "EjectorElement" not in first["text"]
    assert "anchor_closure='huang1999'" not in first["text"]
    assert "node_1798500" in first["node_ids"]


def test_extract_solve_advice_handles_structured_keys_without_inventing_advice() -> None:
    schema = NetworkGraphSchema(
        nodes=[
            _node("node_1798100", "plenum", {"display_index": 2}),
            _node("node_1798200", "discrete_loss", {"display_index": 1}),
        ],
        edges=[],
    )
    # Generic failure with no structured cause -> no invented advice.
    empty = extract_solve_advice(
        {"__success__": False, "__outcome__": "no_progress", "__message__": "hybr stalled"},
        None,
        schema,
    )
    assert empty == []

    # Structured keys -> actionable advice with clickable canvas node ids.
    flagged = extract_solve_advice(
        {
            "__success__": False,
            "__outcome__": "inconsistent",
            "__P_nonpositive__": ["node_1798100"],
            "__element_diag__": {"node_1798200": {"fraction_unanchored": 1.0}},
            "__message__": "raw message",
        },
        None,
        schema,
    )
    texts = [a["text"] for a in flagged]
    all_nids = {nid for a in flagged for nid in a["node_ids"]}
    assert any("Plenum 2" in t and "below zero" in t for t in texts)
    assert any("Discrete Loss 1" in t and "m_ref" in t for t in texts)
    assert {"node_1798100", "node_1798200"} <= all_nids


# ---------------------------------------------------------------------------
# Item 5: Disabled menu options from backend rules (no copied threshold)
# ---------------------------------------------------------------------------


def test_preview_option_refusals_lichtarowicz_and_effusion_liner() -> None:
    schema = NetworkGraphSchema(
        nodes=[
            _node("ori_default", "orifice", {}),
            _node("ori_long", "orifice", {"diameter": 0.01, "plate_thickness": 0.02}),
            _node("arr_default", "impingement_array", {}),
            _node("slot_default", "slot_film", {}),
            _node("liner_default", "effusion_liner", {}),
            _node(
                "liner_plenum",
                "effusion_liner",
                {"hole_cd": {"inlet_crossflow": "none"}},
            ),
        ],
        edges=[],
    )
    refusals = preview_option_refusals(schema)

    assert "Lichtarowicz" in refusals["ori_default"]["hole_cd.correlation"]
    assert "ori_long" not in refusals
    assert "Lichtarowicz" in refusals["arr_default"]["hole_cd.correlation"]
    assert "Lichtarowicz" in refusals["slot_default"]["hole_cd.correlation"]

    liner_disabled = refusals["liner_default"]["hole_cd.correlation"]
    assert set(liner_disabled) == {"IdelchikThick", "Lichtarowicz", "fixed"}
    assert "McGreehanSchotsch" not in liner_disabled

    # Setting Supply Crossflow = None unlocks IdelchikThick and fixed on the liner
    # (and Lichtarowicz too at Andrews defaults: 6.3 mm / 3.27 mm = 1.93 >= 1.5).
    assert "liner_plenum" not in refusals


# ---------------------------------------------------------------------------
# Item 7: Partial /resolve_preview while drawing
# ---------------------------------------------------------------------------


def test_resolve_preview_resolves_connected_part_with_loose_channel_present() -> None:
    schema = NetworkGraphSchema(
        nodes=[
            _node("pb_in", "pressure_boundary", {"Pt": 200000.0, "Tt": 300.0}),
            _node("ch_main", "channel", {"L": 1.0, "D": 0.1, "display_index": 1}),
            _node("mc", "momentum_chamber", {"area": None, "display_index": 1}),
            _node("pb_out", "pressure_boundary", {"Pt": 100000.0, "Tt": 300.0}),
            _node("ch_loose", "channel", {"L": 1.0, "D": None, "display_index": 2}),
        ],
        edges=[
            _edge("e1", "pb_in", "ch_main"),
            _edge("e2", "ch_main", "mc"),
            _edge("e3", "mc", "pb_out"),
        ],
    )

    # Strict build for /solve must still refuse the loose channel.
    with pytest.raises(ValueError, match="not fully connected"):
        build_network_from_schema(schema)

    # Partial preview build succeeds and resolves the connected Momentum Chamber.
    net, skipped = build_network_for_preview(schema)
    assert "ch_loose" in skipped
    assert "ch_main" in net.elements
    assert "mc" in net.nodes

    out = _resolve_preview_sync(schema)["items"]
    assert out["mc"]["status"] == "resolved"
    assert out["mc"]["fields"]["area"]["value"] == pytest.approx(0.25 * math.pi * 0.1**2, rel=1e-12)
    assert "Channel 1" in out["mc"]["fields"]["area"]["source"]
    assert out["ch_loose"]["status"] == "unresolved"
    assert "Channel 2" in out["ch_loose"]["reason"]


# ---------------------------------------------------------------------------
# Item 8: Zero-flow reason when all pressure boundaries share Pt
# ---------------------------------------------------------------------------


def test_zero_flow_reason_reports_equal_pt_and_ignores_driven_networks() -> None:
    import combaero as cb

    y_air = list(cb.mole_to_mass(cb.species.dry_air()))

    net_equal = FlowNetwork()
    net_equal.add_node(PressureBoundary("pb1", Pt=101325.0, Tt=300.0, Y=y_air))
    net_equal.add_node(PressureBoundary("pb2", Pt=101325.0, Tt=300.0, Y=y_air))
    net_equal.add_element(ChannelElement("ch1", "pb1", "pb2", length=1.0, diameter=0.1))

    reason = zero_flow_reason({"__success__": True, "ch1.m_dot": 0.0}, net_equal)
    assert reason is not None
    assert "101.325 kPa" in reason
    assert "same Pt" in reason

    # Non-zero flow -> None.
    assert zero_flow_reason({"__success__": True, "ch1.m_dot": 0.05}, net_equal) is None

    # Different Pt -> None.
    net_diff = FlowNetwork()
    net_diff.add_node(PressureBoundary("pb1", Pt=120000.0, Tt=300.0, Y=y_air))
    net_diff.add_node(PressureBoundary("pb2", Pt=101325.0, Tt=300.0, Y=y_air))
    net_diff.add_element(ChannelElement("ch1", "pb1", "pb2", length=1.0, diameter=0.1))
    assert zero_flow_reason({"__success__": True, "ch1.m_dot": 0.0}, net_diff) is None

    # Equal Pt but driven by a compressor (PR != 1) -> None.
    net_comp = FlowNetwork()
    net_comp.add_node(PressureBoundary("pb1", Pt=101325.0, Tt=300.0, Y=y_air))
    net_comp.add_node(PlenumNode("p1"))
    net_comp.add_node(PressureBoundary("pb2", Pt=101325.0, Tt=300.0, Y=y_air))
    net_comp.add_element(CompressorElement("c1", "pb1", "p1", pressure_ratio=2.0, eta_poly=0.88))
    net_comp.add_element(ChannelElement("ch1", "p1", "pb2", length=1.0, diameter=0.1))
    assert (
        zero_flow_reason({"__success__": True, "c1.m_dot": 0.0, "ch1.m_dot": 0.0}, net_comp) is None
    )

    # Equal Pt but driven by a MassFlowBoundary -> None.
    net_mfb = FlowNetwork()
    net_mfb.add_node(MassFlowBoundary("mb1", m_dot=0.1, Tt=300.0, Y=y_air))
    net_mfb.add_node(PressureBoundary("pb1", Pt=101325.0, Tt=300.0, Y=y_air))
    net_mfb.add_node(PressureBoundary("pb2", Pt=101325.0, Tt=300.0, Y=y_air))
    net_mfb.add_element(ChannelElement("ch1", "mb1", "pb1", length=1.0, diameter=0.1))
    assert zero_flow_reason({"__success__": True, "ch1.m_dot": 0.0}, net_mfb) is None


def test_a_quoted_name_keeps_one_pair_of_quotes() -> None:
    assert (
        translate_terms("Pick 'ReaderHarrisGallagher' here")
        == 'Pick "Reader-Harris/Gallagher (Sharp)" here'
    )
    assert translate_terms("a 'PlenumNode' here") == "a 'Plenum' here"
