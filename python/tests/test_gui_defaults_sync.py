"""Keep every shown GUI field default in sync with the backend schemas and builder.

The frontend owns its field defaults in `gui/frontend/src/utils/fieldDefaults.ts`:
- `FIELD_DEFAULTS`: unconditional defaults that must equal the Pydantic model
  default in `gui/backend/schemas.py`.
- `CONDITIONAL_FIELD_DEFAULTS`: defaults for fields whose schema default is
  `None` (refused by the backend when the activating mode is set without a
  value) and which `prepareGraphForSend` materializes before `/solve`,
  `/resolve_preview`, and `/export`.

This test fails if any shown default disagrees with what the backend uses, or
if a conditional default fails to build a valid backend element.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

import pytest
from pydantic import BaseModel

from gui.backend.graph_builder import build_network_from_schema
from gui.backend.schemas import (
    AreaChangeData,
    ChannelData,
    CombustorData,
    DiscreteLossData,
    EffusionLinerData,
    EffusionPlateData,
    EjectorData,
    FilmCoolingData,
    FlowSplitterData,
    FuelBoundaryData,
    HeatSourceData,
    ImpingementArrayData,
    MassBoundaryData,
    MomentumChamberData,
    MPCETeeData,
    NetworkGraphSchema,
    OrificeData,
    PressureBoundaryData,
    SlotFilmData,
    ThermalWallData,
    TurbomachineData,
    VortexData,
)

_REPO = Path(__file__).resolve().parents[2]
_DEFAULTS_TS = _REPO / "gui" / "frontend" / "src" / "utils" / "fieldDefaults.ts"

_KIND_TO_SCHEMA: dict[str, type[BaseModel]] = {
    "mass_boundary": MassBoundaryData,
    "fuel_boundary": FuelBoundaryData,
    "pressure_boundary": PressureBoundaryData,
    "compressor": TurbomachineData,
    "turbine": TurbomachineData,
    "flow_splitter": FlowSplitterData,
    "heat_source": HeatSourceData,
    "channel": ChannelData,
    "orifice": OrificeData,
    "effusion_liner": EffusionLinerData,
    "effusion_plate": EffusionPlateData,
    "film_cooling": FilmCoolingData,
    "slot_film": SlotFilmData,
    "impingement_array": ImpingementArrayData,
    "area_change": AreaChangeData,
    "mpce_tee": MPCETeeData,
    "vortex": VortexData,
    "ejector": EjectorData,
    "discrete_loss": DiscreteLossData,
    "combustor": CombustorData,
    "momentum_chamber": MomentumChamberData,
    "thermal": ThermalWallData,
}


def _parse_ts_const_table(text: str, const_name: str) -> dict[str, dict[str, Any]]:
    """Parse a two-level `export const NAME = { kind: { k: v } } as const;` block."""
    pattern = rf"export const {re.escape(const_name)} = \{{(.*?)\n\}} as const;"
    match = re.search(pattern, text, re.S)
    assert match is not None, f"Could not find {const_name} in {_DEFAULTS_TS}"
    body = re.sub(r"//[^\n]*", "", match.group(1))
    table: dict[str, dict[str, Any]] = {}
    for kind_match in re.finditer(r"^\t(\w+):\s*\{(.*?)\n\t\},", body, re.M | re.S):
        kind = kind_match.group(1)
        fields: dict[str, Any] = {}
        for field_match in re.finditer(r"^\t\t(\w+):\s*([^,\n]+),", kind_match.group(2), re.M):
            key = field_match.group(1)
            raw = field_match.group(2).strip()
            fields[key] = json.loads(raw)
        table[kind] = fields
    return table


def _built(schema: NetworkGraphSchema) -> Any:
    """Built and resolved, where the elements check their sizes."""
    net = build_network_from_schema(schema)
    net.resolve_all_topology()
    net.validate()
    return net


def _node(nid: str, ntype: str, data: dict[str, Any] | None = None) -> dict[str, Any]:
    return {"id": nid, "type": ntype, "position": {"x": 0.0, "y": 0.0}, "data": data or {}}


def _edge(eid: str, src: str, tgt: str, data: dict[str, Any] | None = None) -> dict[str, Any]:
    return {"id": eid, "source": src, "target": tgt, "data": data or {}}


def test_every_unconditional_gui_default_matches_backend_schema() -> None:
    text = _DEFAULTS_TS.read_text(encoding="utf-8")
    defaults = _parse_ts_const_table(text, "FIELD_DEFAULTS")
    assert set(defaults) == set(_KIND_TO_SCHEMA)

    mismatches: list[str] = []
    for kind, fields in defaults.items():
        schema_cls = _KIND_TO_SCHEMA[kind]
        instance = schema_cls()
        for field_name, gui_val in fields.items():
            if field_name not in schema_cls.model_fields:
                mismatches.append(f"{kind}.{field_name}: not a field on {schema_cls.__name__}")
                continue
            backend_val = getattr(instance, field_name)
            if isinstance(gui_val, (int, float)) and isinstance(backend_val, (int, float)):
                if float(gui_val) != float(backend_val):
                    mismatches.append(
                        f"{kind}.{field_name}: GUI={gui_val!r} != backend={backend_val!r}"
                    )
            elif gui_val != backend_val:
                mismatches.append(
                    f"{kind}.{field_name}: GUI={gui_val!r} != backend={backend_val!r}"
                )
    assert mismatches == [], "\n".join(mismatches)


def test_conditional_defaults_are_none_in_schema_and_build_cleanly_when_applied() -> None:
    text = _DEFAULTS_TS.read_text(encoding="utf-8")
    cond = _parse_ts_const_table(text, "CONDITIONAL_FIELD_DEFAULTS")

    # Verify each conditional field is indeed None by default on its schema.
    for kind, fields in cond.items():
        schema_cls = _KIND_TO_SCHEMA[kind]
        instance = schema_cls()
        for field_name in fields:
            assert getattr(instance, field_name) is None, (
                f"{kind}.{field_name} has a non-None backend default; move to FIELD_DEFAULTS"
            )

    pb = "pressure_boundary"
    hi = {"Pt": 1.05e5, "Tt": 300.0}
    lo = {"Pt": 1.0e5, "Tt": 300.0}

    # 1. Conical area_change: refused without length, builds with CONDITIONAL_FIELD_DEFAULTS.
    def conical_graph(extra: dict[str, Any]) -> NetworkGraphSchema:
        return NetworkGraphSchema(
            nodes=[
                _node("in", pb, hi),
                _node("c1", "channel", {"L": 0.5, "D": 0.05}),
                _node("ac", "area_change", {"model_type": "conical", **extra}),
                _node("c2", "channel", {"L": 0.5, "D": 0.08}),
                _node("out", pb, lo),
            ],
            edges=[
                _edge("e1", "in", "c1"),
                _edge("e2", "c1", "ac"),
                _edge("e3", "ac", "c2"),
                _edge("e4", "c2", "out"),
            ],
        )

    with pytest.raises(ValueError, match="length"):
        _built(conical_graph({}))
    net = _built(conical_graph({"length": cond["area_change"]["length"]}))
    assert net.elements["ac"].length == pytest.approx(cond["area_change"]["length"])

    # 2. Multi-row film_cooling: refused without row_pitch, builds with CONDITIONAL_FIELD_DEFAULTS.
    def film_graph(extra: dict[str, Any]) -> NetworkGraphSchema:
        return NetworkGraphSchema(
            nodes=[
                _node("in", pb, hi),
                _node("fc", "film_cooling", {"n_rows": 2, **extra}),
                _node("out", pb, lo),
            ],
            edges=[_edge("e1", "in", "fc"), _edge("e2", "fc", "out")],
        )

    with pytest.raises(ValueError, match="row_pitch"):
        _built(film_graph({}))
    net = _built(film_graph({"row_pitch": cond["film_cooling"]["row_pitch"]}))
    assert net.elements["fc"].row_pitch == pytest.approx(cond["film_cooling"]["row_pitch"])

    # 3. Flat-plate effusion_plate: refused without gas_start_length, builds with default.
    def plate_graph(extra: dict[str, Any]) -> NetworkGraphSchema:
        return NetworkGraphSchema(
            nodes=[
                _node("in", pb, hi),
                _node("ep", "effusion_plate", {"gas_baseline": "flat_plate", **extra}),
                _node("gas", "momentum_chamber", {"area": 0.05}),
                _node("c", "channel", {"L": 0.5, "D": 0.2}),
                _node("out", pb, lo),
            ],
            edges=[
                _edge("e1", "in", "ep"),
                _edge("e2", "ep", "gas"),
                _edge("e3", "gas", "c"),
                _edge("e4", "c", "out"),
            ],
        )

    with pytest.raises(ValueError, match="gas_start_length"):
        _built(plate_graph({}))
    net = _built(plate_graph({"gas_start_length": cond["effusion_plate"]["gas_start_length"]}))
    assert net.elements["ep"].gas_start_length == pytest.approx(
        cond["effusion_plate"]["gas_start_length"]
    )
