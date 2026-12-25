"""Resolve a network's geometry inheritance WITHOUT solving it (#559).

The solver's `resolve_all_topology` is the authoritative geometry-inheritance
pass: each element/node fills its diameter / area / F0 / F1 / port areas from its
neighbours, or refuses (raises) when the value IS the physics and nothing can be
inferred. This module runs that pass ahead of a solve and reports, per element
and per geometry-bearing node:

  * the resolved value of each geometry field,
  * its provenance (`"user"` / `"inherited from <id>"` / `"channel '<id>'"` /
    `"default"`), read from the `_area_source` / `_F0_source` / ... attributes
    the elements record (B1a/B1b), and
  * whether it is unresolved -- the element would refuse, so the network is not
    yet solvable, and why.

The GUI reads this instead of re-deriving inheritance in its own graph walk, so
the placeholder it shows and the value the solver uses are the same number, and a
"you must set this" is surfaced before Solve rather than as a bare failure.

Read-only to the caller: it resolves the given network in place (as a solve
would) but does not solve or mutate solver state.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any

import combaero as cb
from combaero.network.components import (
    DEFAULT_ORIFICE_BORE,
    AreaChangeElement,
    ChannelElement,
    CombustorNode,
    MomentumChamberNode,
    MultiPortChamberBase,
    OrificeElement,
    PressureLossElement,
    TeeJunctionElement,
)
from combaero.network.ejector_element import EjectorElement
from combaero.network.orifice_approach import BETA_LIMIT

if TYPE_CHECKING:
    from combaero.network.graph import FlowNetwork

    from .schemas import NetworkGraphSchema


@dataclass
class FieldResolution:
    """One geometry field's resolved value and where it came from."""

    value: float | None
    #: "user" | "inherited from <id>" | "channel '<id>'" | "default" | "" (unset)
    source: str


@dataclass
class ItemResolution:
    """Resolution of one element or geometry-bearing node."""

    #: "resolved" (every field has a value) or "unresolved" (it would refuse).
    status: str
    fields: dict[str, FieldResolution] = field(default_factory=dict)
    #: When unresolved, the refusal message (which field to set, and where it
    #: searched). Empty when resolved.
    reason: str = ""
    #: A warning the solve will issue about this item's geometry, which does
    #: not stop it (#1023: a momentum chamber narrower than an adjoining
    #: pipe). Empty when there is none.
    warning: str = ""
    #: A resolved geometry the solver will refuse at validate() (#1024):
    #: overlapping holes, a zero-area duct or node, a Dh no section of its
    #: area has. Empty when there is nothing to refuse.
    refusal: str = ""


def _s(obj: Any, name: str) -> str:
    """A source attribute, defaulting to "" when absent."""
    return str(getattr(obj, name, "") or "")


def _extract(item: Any) -> dict[str, FieldResolution]:
    """The geometry fields and provenance of one element or node, by type.

    Only covers the items that inherit/derive geometry; anything else returns an
    empty dict and is reported as trivially resolved.
    """
    # Builder-resolved geometry (a GUI tee's F_C / F_branch are resolved in
    # graph_builder and handed to the element as explicit port areas, so the
    # element itself would report "user"). The builder records the real source.
    preview_fields = getattr(item, "_preview_fields", None)
    if preview_fields:
        return {
            name: FieldResolution(float(value) if value is not None else None, str(source))
            for name, (value, source) in preview_fields.items()
        }
    # Nodes.
    if isinstance(item, (MomentumChamberNode, CombustorNode)):
        return {
            "area": FieldResolution(_f(item, "area"), _s(item, "_area_source")),
            "Dh": FieldResolution(_f(item, "Dh"), _s(item, "_Dh_source")),
        }
    # Elements. Order matters: Effusion/Impingement plates subclass Orifice but
    # take their geometry from construction, so they are not inheriting items.
    if isinstance(item, ChannelElement):
        return {
            "diameter": FieldResolution(_f(item, "diameter"), _s(item, "_area_source")),
            "Dh": FieldResolution(_f(item, "Dh"), _s(item, "_Dh_source")),
        }
    if isinstance(item, AreaChangeElement):
        # Equal faces are no area change (#1023): pass_through = 1, zero
        # loss. An explicit face contradicting its pipe is refused, so it
        # arrives here as unresolved.
        pass_through = bool(item._pass_through)
        return {
            "F0": FieldResolution(_f(item, "F0"), _s(item, "_F0_source")),
            "F1": FieldResolution(_f(item, "F1"), _s(item, "_F1_source")),
            "pass_through": FieldResolution(
                1.0 if pass_through else 0.0,
                "F0 = F1: no area change" if pass_through else "",
            ),
        }
    if isinstance(item, TeeJunctionElement):
        return {"F_C": FieldResolution(_f(item, "F_C"), _s(item, "_area_source"))}
    if isinstance(item, EjectorElement):
        # Throat and nozzle exit are internal geometry (always the user's or the
        # schema default); only the mixing duct A_3 inherits, from the outlet pipe.
        return {
            "throat_area": FieldResolution(_f(item, "throat_area"), "user"),
            "nozzle_exit_area": FieldResolution(_f(item, "nozzle_exit_area"), "user"),
            "mixing_area": FieldResolution(_f(item, "mixing_area"), _s(item, "_mixing_source")),
        }
    if isinstance(item, MultiPortChamberBase):
        sources = getattr(item, "_port_area_sources", None) or [""] * item.N
        areas = getattr(item, "port_areas", None) or [None] * item.N
        return {
            f"port_{i}_area": FieldResolution(
                float(areas[i]) if areas[i] is not None else None, str(sources[i] or "")
            )
            for i in range(item.N)
        }
    if isinstance(item, PressureLossElement):
        return {"area": FieldResolution(_f(item, "area"), _s(item, "_area_source"))}
    if type(item) is OrificeElement:  # not the plate subclasses
        # The bore never inherits (it is the restriction); the diameter of the
        # narrowest pipe at its inlet does, and gives beta = d / D and E for a
        # flow that arrives in it alone; what a pipe at a shared node brings
        # is known once solved (beta_flow, #1530). beta = 0 means no
        # correction: no pipe there, or in_pipe=False (a lumped Cd*A restriction). A bore equal to the pipe
        # is no orifice (pass_through = 1, beta = 1, zero loss); a larger one
        # is refused, so it arrives here as unresolved (#788). The same for a
        # bore against an adjacent momentum chamber's area (#1016); the
        # field's source says which. Reversed flow
        # approaches through the to-node's pipes (#554). E comes from the
        # C++ factor the kernels use, never re-derived in the frontend.
        ratio = "derived from bore / pipe D"
        if any(side is not None and side.section < 1.0 for side in item._approach_sides):
            ratio = "derived from the total Cd A of the orifices in parallel / the pipe's area"
        beta = _f(item, "beta") or 0.0
        beta_rev = _f(item, "beta_reverse") or 0.0
        return {
            **_pass_through_field(item),
            "diameter": FieldResolution(_f(item, "diameter"), _s(item, "_area_source")),
            "pipe_diameter": FieldResolution(
                _f(item, "upstream_diameter"), _s(item, "_upstream_source")
            ),
            "beta": FieldResolution(beta, ratio),
            "E": _approach_factor(item, 0),
            "pipe_diameter_reverse": FieldResolution(
                _f(item, "_reverse_pipe_diameter"), _s(item, "_reverse_pipe_source")
            ),
            "beta_reverse": FieldResolution(beta_rev, ratio),
            "E_reverse": _approach_factor(item, 1),
            # The compressible model the element runs (#861): 1 = jobson1955,
            # 0 = anything else; selected at build unless the user set one.
            # Per flow direction: a reversed flow can enter by another edge.
            **{
                key: FieldResolution(
                    1.0 if item._compressible_model_along(forward) == "jobson1955" else 0.0,
                    "user" if item._compressible_model_explicit else "selected at build",
                )
                for key, forward in (("jobson1955", True), ("jobson1955_reverse", False))
            },
        }
    if isinstance(item, OrificeElement):
        # The plates (effusion, film, slot, impingement) take their geometry
        # from construction; only the verdict against an adjacent momentum
        # chamber is resolved (#1016). A wider one is refused: unresolved.
        return _pass_through_field(item)
    return {}


def _approach_factor(orifice: OrificeElement, side: int) -> FieldResolution:
    """E of a flow that arrives in the narrowest pipe alone, at the beta that
    pipe counts with (up to BETA_LIMIT at a node other elements share)."""
    pipes = orifice._approach_sides[side]
    beta = pipes.narrowest.beta if pipes is not None else 0.0
    limited = beta == BETA_LIMIT
    source = f"derived from beta, counted up to {BETA_LIMIT:g}" if limited else "derived from beta"
    return FieldResolution(float(cb.velocity_of_approach_factor(beta)), source)


def _pass_through_field(item: Any) -> dict[str, FieldResolution]:
    """1 when the orifice is no orifice (#788 bore = pipe, #1016 bore area =
    an adjacent momentum chamber's), with the element's own reason."""
    pass_through = bool(getattr(item, "_pass_through", False))
    return {
        "pass_through": FieldResolution(
            1.0 if pass_through else 0.0,
            _s(item, "_pass_through_reason") if pass_through else "",
        )
    }


def _f(obj: Any, name: str) -> float | None:
    v = getattr(obj, name, None)
    return float(v) if v is not None else None


def resolve_preview(net: FlowNetwork) -> dict[str, ItemResolution]:
    """Resolve ``net``'s geometry inheritance and report it per item.

    Runs the solver's own resolve (``FlowNetwork._resolve_to_fixed_point``,
    the passes ``resolve_all_topology`` repeats until the geometry settles)
    but catches each item's refusal (``ValueError``) instead of stopping at
    the first, so a partially-specified network still yields a full report.
    The geometry it reports is the one a solve uses: a node that inherits
    from an element whose own geometry is inherited settles only on a later
    pass (#1148). Keys are element and node ids (including the builder's
    synthetic ids; the caller maps them to canvas nodes).
    """
    refusals: dict[str, str] = {}
    net._resolve_to_fixed_point(refusals)

    report: dict[str, ItemResolution] = {}
    for item_id, item in {**net.nodes, **net.elements}.items():
        reason = refusals.get(item_id, "")
        fields = _extract(item)
        # The warning FlowNetwork.validate issues (#1023), from the same
        # method, on the resolved geometry.
        warning = (
            " ".join(item.pipe_area_warnings(net)) if isinstance(item, MomentumChamberNode) else ""
        )
        if isinstance(item, OrificeElement) and item.closed:
            # A zero bore (#1024): closed, a wall in the flow path, no flow.
            fields["closed"] = FieldResolution(1.0, "zero area: closed, no flow")
        if reason:
            report[item_id] = ItemResolution(
                status="unresolved", fields=fields, reason=reason, warning=warning
            )
        else:
            report[item_id] = ItemResolution(
                status="resolved",
                fields=fields,
                warning=warning,
                refusal=_geometry_refusal(item),
            )
    return report


def _geometry_refusal(item: Any) -> str:
    """The element's or node's own geometry refusal (#1024), the message its
    validate() raises, or "": checked on the resolved values, before Solve."""
    check = getattr(item, "_geometry_error", None)
    if not callable(check):
        return ""
    try:
        return str(check() or "")
    except (ValueError, TypeError, ArithmeticError):
        return ""


def _short_lichtarowicz_reason(exc_text: str, l_over_d: float) -> str:
    """Short user-facing reason derived directly from C++'s Lichtarowicz refusal."""
    head = exc_text.split(",", 1)[0].split(".", 1)[0].strip()
    for prefix in ("Lichtarowicz (1965) is ", "Lichtarowicz (1965): "):
        if head.startswith(prefix):
            head = head[len(prefix) :]
            break
    head = head[0].upper() + head[1:] if head else "Not valid for this l/d"
    return f"{head} (current l/d = {l_over_d:.2g})"


def _hole_geometry_for_schema_node(node_type: str, raw_data: dict[str, Any]) -> Any | None:
    """Build C++ DischargeHoleGeometry from one drawn hole node's schema data."""
    from pydantic import ValidationError

    from .schemas import (
        EffusionLinerData,
        EffusionPlateData,
        FilmCoolingData,
        ImpingementArrayData,
        OrificeData,
        SlotFilmData,
    )

    angled_models = {
        "effusion_plate": EffusionPlateData,
        "film_cooling": FilmCoolingData,
        "effusion_liner": EffusionLinerData,
    }
    try:
        if node_type == "orifice":
            d_obj = OrificeData(**raw_data)
            d = d_obj.diameter if d_obj.diameter is not None else DEFAULT_ORIFICE_BORE
            L = d_obj.plate_thickness
        elif node_type == "impingement_array":
            d_obj = ImpingementArrayData(**raw_data)
            d, L = d_obj.d_jet, d_obj.plate_thickness
        elif node_type == "slot_film":
            d_obj = SlotFilmData(**raw_data)
            d = 2.0 * d_obj.slot_height * d_obj.span / (d_obj.slot_height + d_obj.span)
            L = d_obj.lip_thickness
        elif node_type in angled_models:
            d_obj = angled_models[node_type](**raw_data)
            d = d_obj.hole_diameter
            L = d_obj.wall_thickness / math.sin(math.radians(d_obj.angle_deg))
        else:
            return None
    except (ValidationError, ValueError, ZeroDivisionError):
        return None

    if not (d > 0.0 and L >= 0.0):
        return None
    hole = cb.DischargeHoleGeometry()
    hole.d = float(d)
    hole.L = float(L)
    hole.inclination_deg = 90.0
    return hole


def preview_option_refusals(
    schema: NetworkGraphSchema,
) -> dict[str, dict[str, dict[str, str]]]:
    """Return per-node disabled select options directly from the backend rules.

    Shape: ``{node_id: {field_key: {option_value: reason}}}``.
    - Lichtarowicz is checked by calling C++ ``cb.discharge_cd`` on the node's
      current hole geometry (so C++'s ``l_over_d_min`` stays the single source
      of truth; no threshold is copied into Python or TypeScript).
    - Effusion liner non-McGreehan-Schotsch discharge models are checked against
      the liner's supply-crossflow rule (refused unless ``inlet_crossflow`` is
      ``"none"``).
    """
    out: dict[str, dict[str, dict[str, str]]] = {}
    for node in schema.nodes:
        raw_data = node.data or {}
        corr_refusals: dict[str, str] = {}

        hole = _hole_geometry_for_schema_node(node.type, raw_data)
        if hole is not None:
            try:
                cb.discharge_cd(
                    cb.DischargeCdCorrelation.Lichtarowicz1965,
                    hole,
                    cb.DischargeHoleState(Re=1.0e4),
                )
            except ValueError as exc:
                corr_refusals["Lichtarowicz"] = _short_lichtarowicz_reason(
                    str(exc), hole.L / hole.d
                )

        if node.type == "effusion_liner":
            inlet_xf = (raw_data.get("hole_cd") or {}).get("inlet_crossflow", "auto")
            if inlet_xf != "none":
                # Duct-fed panels need McGreehan-Schotsch's U1/Vi crossflow term;
                # other discharge models are refused unless Supply Crossflow is None.
                for other in ("IdelchikThick", "Lichtarowicz", "fixed"):
                    corr_refusals[other] = 'Requires Supply Crossflow = "None"'

        if corr_refusals:
            out[node.id] = {"hole_cd.correlation": corr_refusals}
    return out
