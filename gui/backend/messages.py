"""User-facing wording, display naming, and structured solve advice (#321).

The network elements and solver raise with internal ids, Python class names,
and keyword spellings (e.g. ``__tee_jct__<id>_<port>``, ``MomentumChamberNode``,
``Idelchik1966Thick``, ``in_pipe=False``). The Python API keeps those messages
as they are for script users; everything that crosses the GUI edge is
translated here through one table and one node-naming function.
"""

from __future__ import annotations

import math
import re
from typing import Any

from combaero.network._other_starts import BUDGET_WITHOUT_TIMEOUT

from .schemas import SPLITTER_MAX_OUTLETS, NetworkGraphSchema

#: handle port name -> the letter or label the canvas draws next to that port
PORT_TAG: dict[str, str] = {
    "common": "c",
    "straight": "s",
    "branch": "b",
    "primary": "p",
    "secondary": "s",
    "outlet": "o",
    "coolantin": "coolant in",
    "coolantout": "coolant out",
    "discharge": "discharge",
    # A flow splitter's (#903) inlet and outlets, drawn unlabelled.
    "in": "in",
    **{f"out{i}": f"outlet {i + 1}" for i in range(SPLITTER_MAX_OUTLETS)},
}

#: node type -> the display name the palette uses (Title Case)
KIND_NAME: dict[str, str] = {
    "mass_boundary": "Mass Boundary",
    "fuel_boundary": "Fuel Boundary",
    "plenum": "Plenum",
    "pressure_boundary": "Pressure Boundary",
    "wall": "Wall",
    "combustor": "Combustor",
    "heat_source": "Heat Source",
    "momentum_chamber": "Momentum Chamber",
    "channel": "Channel",
    "orifice": "Orifice",
    "compressor": "Compressor",
    "turbine": "Turbine",
    "impingement_array": "Impingement Array",
    "effusion_plate": "Effusion Plate",
    "film_cooling": "Film Cooling Holes",
    "slot_film": "Film Slot",
    "effusion_liner": "Effusion Liner",
    "area_change": "Area Change",
    "discrete_loss": "Discrete Loss",
    "lossless_connection": "Lossless Connection",
    "mpce_tee": "Tee",
    "flow_splitter": "Flow Splitter",
    "ejector": "Ejector",
    "vortex": "Vortex",
    "probe": "Probe",
}

#: Single edge translation table: Python/C++ internal names -> GUI words.
#: Applied in a single left-to-right regex pass (longest key first), so no
#: phrase can ever be translated twice.
GUI_TERM_TRANSLATIONS: tuple[tuple[str, str], ...] = (
    # Orifice pipe flag
    ("set in_pipe=False", 'untick "In a pipe"'),
    ("in_pipe=False", '"In a pipe" unchecked'),
    ("in_pipe=True", '"In a pipe" checked'),
    # Tee flow direction and junction models
    ("(flow_direction='merge')", '(Flow Direction "Merge")'),
    ("(flow_direction='branch')", '(Flow Direction "Branch")'),
    ("flow_direction='merge'", 'Flow Direction "Merge"'),
    ("flow_direction='branch'", 'Flow Direction "Branch"'),
    ("change flow_direction", "change the tee's Flow Direction"),
    ("IdealMomentumTeeElement", 'the "Ideal momentum (parameter-free)" junction model'),
    ("MultiPortChamberElement", 'Tee (junction model "Momentum CV (Mynard)")'),
    ("MultiPortChamberBase", "Junction"),
    ("ConstantKTeeElement", 'Tee (junction model "Constant K (handbook)")'),
    # Discharge / metering correlation enum & string names
    ("Idelchik1966Thick", '"Deep Hole in Wall (Idelchik 4-18a)"'),
    ("IdelchikThick", '"Deep Hole in Wall (Idelchik 4-18a)"'),
    ("Idelchik1966Beveled", '"Beveled Hole in Wall (Idelchik 4-18b)"'),
    ("IdelchikBeveled", '"Beveled Hole in Wall (Idelchik 4-18b)"'),
    ("Idelchik1966Rounded", '"Rounded Hole in Wall (Idelchik 4-18c)"'),
    ("IdelchikRounded", '"Rounded Hole in Wall (Idelchik 4-18c)"'),
    ("Idelchik1966Sharp", '"Sharp-Edged Hole in Wall (Idelchik 4-17)"'),
    ("McGreehanSchotsch1988", '"Cooling Hole (M-S 1988)"'),
    ("McGreehanSchotsch", '"Cooling Hole (M-S 1988)"'),
    ("Lichtarowicz1965", '"Long Orifice (Lichtarowicz 1965)"'),
    ("Lichtarowicz", '"Long Orifice (Lichtarowicz 1965)"'),
    ("ReaderHarrisGallagher", '"Reader-Harris/Gallagher (Sharp)"'),
    # Hole-Cd and solver parameter spellings
    (
        "exit_crossflow='rowbury_2001'",
        'Exit Crossflow "Mainstream past the exit (Rowbury et al. 2001)"',
    ),
    ("inlet_crossflow='none'", 'Supply Crossflow "None"'),
    ("inlet_crossflow='mcgreehan_schotsch'", 'Supply Crossflow "Duct crossflow U1/Vi (M-S 1988)"'),
    ("inclination='idelchik_3_2'", 'Hole Angle Term "Inclined inlet (Idelchik 3-2)"'),
    ("gas_baseline='flat_plate'", 'Gas h Baseline "Flat plate"'),
    ("anchor_closure='huang1999'", 'Anchor Closure "Huang 1999"'),
    ("anchor_closure='kracik_dvorak'", 'Anchor Closure "Kracik & Dvorak"'),
    ("init_strategy='analytical_pt_prop'", 'Init Strategy "Analytical (Pt Prop.)"'),
    # Node and element class names
    ("MomentumChamberNode", "Momentum Chamber"),
    ("PlenumNode", "Plenum"),
    ("CombustorNode", "Combustor"),
    ("PressureBoundary", "Pressure Boundary"),
    ("MassFlowBoundary", "Mass Boundary"),
    ("FuelBoundary", "Fuel Boundary"),
    ("an EnergyBoundary", "a Heat Source"),
    ("EnergyBoundary", "Heat Source"),
    ("WallNode", "Wall"),
    ("ChannelElement", "Channel"),
    ("OrificeElement", "Orifice"),
    ("AreaChangeElement", "Area Change"),
    ("PressureLossElement", "Discrete Loss"),
    ("LosslessConnectionElement", "Lossless Connection"),
    ("EjectorElement", "Ejector"),
    ("VortexElement", "Vortex"),
    ("CompressorElement", "Compressor"),
    ("TurbineElement", "Turbine"),
    ("EffusionPlateElement", "Effusion Plate"),
    ("EffusionLiner", "Effusion Liner"),
    ("FilmCoolingElement", "Film Cooling Holes"),
    ("SlotFilmElement", "Film Slot"),
    ("ImpingementPlateElement", "Impingement Array"),
    ("ImpingementArray", "Impingement Array"),
    ("SplitterOutletElement", "Flow Splitter"),
    ("FlowSplitter", "Flow Splitter"),
    ("TeeJunctionElement", "Tee"),
    ("ThermalWall", "Thermal Wall"),
    # Field names
    ("m_dot_guess", "Initial Guess m_dot"),
)

_TERM_MAP: dict[str, str] = dict(GUI_TERM_TRANSLATIONS)


def _term_pattern(raw: str) -> str:
    # Guard "Lichtarowicz" against re-matching inside its own replacement
    # '"Long Orifice (Lichtarowicz 1965)"' if translate_terms is called twice.
    if raw == "Lichtarowicz":
        return r"Lichtarowicz(?! 1965\))"
    return re.escape(raw)


_TERMS = "|".join(
    _term_pattern(raw) for raw, _ in sorted(GUI_TERM_TRANSLATIONS, key=lambda kv: -len(kv[0]))
)
# With the quotes a message puts around a name, as some names here bring theirs.
_TERM_RE = re.compile(f"'({_TERMS})'|({_TERMS})")


def _translated(m: re.Match[str]) -> str:
    text = _TERM_MAP[m[1] or m[2]]
    return f"'{text}'" if m[1] and not text.startswith('"') else text


_PORT_ID = re.compile(r"__tee_(jct|step)__(.+?)_(" + "|".join(PORT_TAG) + r")(?:__node)?\b")
_BARE_RF_ID = re.compile(r"(?<!['\"])\bnode_[A-Za-z0-9_]+\b(?!['\"])")
_ANY_RF_ID = re.compile(r"\bnode_[A-Za-z0-9_]+\b")

# Hints checked against the RAW message (before term translation) so internal
# triggers match reliably and never misfire on unrelated elements.
_HINTS: tuple[tuple[str, str, tuple[str, ...]], ...] = (
    (
        "is declared as an",
        "Hint: this usually means the junction's flow direction (merge / branch) "
        "does not match how it is wired.",
        (),
    ),
    (
        # Only for junction ports (tee/ejector), NOT Rowbury exit crossflow into a plenum.
        "must be a MomentumChamberNode",
        "Hint: connect this port through an element (for example a Channel), "
        "not straight to a boundary or Plenum.",
        ("exit_crossflow", "Rowbury", "rowbury"),
    ),
    (
        "inclination='idelchik_3_2') is Idelchik",
        'Hint: the Hole Cd section\'s Hole Angle Term "Inclined inlet (Idelchik 3-2)" '
        'needs Discharge Model "Deep Hole in Wall (Idelchik 4-18a)"; select it to see '
        "the field and set the term to Auto or None, or keep that Discharge Model.",
        (),
    ),
    (
        "does not apply to this element",
        "Hint: this node has no such term, so its Hole Cd section does not show it; "
        'set that field of the node\'s hole_cd to "auto" in the file (or remove it).',
        (),
    ),
)

_LEDGER_TOL = 1e-6
_ZERO_FLOW_TOL = 1e-12
_PT_EQUAL_RTOL = 1e-6
_TURBO_REVERSAL_TOL = 1e-6

_STRUCTURED_KEY_ADVICE: tuple[tuple[str, str], ...] = (
    (
        "__P_nonpositive__",
        "Pressure dropped to or below zero at {names}. An element between it and the "
        "supply cannot pass the imposed flow (choked or too restrictive); check the "
        "flow or restriction size.",
    ),
    (
        "__T_clamped__",
        "Temperature dropped to or below 0 K at {names}: more heat was removed than "
        "the stream holds. Check heat inputs against the flow.",
    ),
    (
        "__heat_faded__",
        "Heated node {names} is below the minimum flow floor and takes up only part "
        "of its heat. Check heat inputs against the flow.",
    ),
    (
        "__heat_undetermined__",
        "{names} sets Target Tt on a node with no through-flow, so the heat is "
        "undetermined. Drive flow through the node, or set heat flow Q instead.",
    ),
    (
        "__wall_undetermined__",
        "{names} has no cooling path (no coolant flow and no flowing gas side), so "
        "wall temperature is undetermined. Drive coolant through it, or discharge into "
        "a flowing Momentum Chamber.",
    ),
    (
        "__supersonic_chambers__",
        "{names} is below the sonic limit of its area (no subsonic state). Check "
        "downstream restriction geometry, or increase the chamber area.",
    ),
    (
        "__inconsistent_elements__",
        "Unphysical root rejected at {names}: check the junction's Flow Direction "
        '(Merge / Branch), port areas, or try Init Strategy "Analytical (Pt Prop.)" '
        'or the "Ideal momentum (parameter-free)" junction model.',
    ),
)


def node_display_names(schema: NetworkGraphSchema) -> dict[str, str]:
    """Compute stable, user-facing display names for every node in ``schema``.

    One rule shared with the frontend (``utils/nodeNames.ts``):
    - If ``data.label`` is a non-empty string, use its trimmed value.
    - Otherwise ``"<Type> <N>"`` (e.g. ``"Channel 2"``), taking
      ``data.display_index`` when present and valid so deletion never renumbers
      survivors and save/load keeps the same names; nodes without a stored
      index take the next unused 1-based number for their type in node order.
    """
    used_by_type: dict[str, set[int]] = {}
    for node in schema.nodes:
        idx = (node.data or {}).get("display_index")
        if isinstance(idx, int) and not isinstance(idx, bool) and idx >= 1:
            used_by_type.setdefault(node.type, set()).add(idx)

    next_by_type: dict[str, int] = {}
    names: dict[str, str] = {}
    for node in schema.nodes:
        data = node.data or {}
        raw_label = data.get("label")
        if isinstance(raw_label, str) and raw_label.strip():
            names[node.id] = raw_label.strip()
            continue
        idx = data.get("display_index")
        if not (isinstance(idx, int) and not isinstance(idx, bool) and idx >= 1):
            used = used_by_type.setdefault(node.type, set())
            cand = next_by_type.get(node.type, 1)
            while cand in used:
                cand += 1
            used.add(cand)
            next_by_type[node.type] = cand + 1
            idx = cand
        kind = KIND_NAME.get(node.type, node.type.replace("_", " ").title())
        names[node.id] = f"{kind} {idx}"
    return names


def translate_terms(text: str) -> str:
    """Apply the single GUI edge translation table to ``text`` in one pass."""
    return _TERM_RE.sub(_translated, text)


def _owner_canvas_id(raw_id: str, gui_ids: set[str]) -> str | None:
    """Map an internal solver element/node id back to its drawn canvas node id."""
    if raw_id in gui_ids:
        return raw_id
    m = _PORT_ID.match(raw_id)
    if m and m[2] in gui_ids:
        return m[2]
    if "__" in raw_id:
        prefix = raw_id.split("__", 1)[0]
        if prefix in gui_ids:
            return prefix
    return None


def _extract_node_ids(raw_message: str, schema: NetworkGraphSchema) -> list[str]:
    """Return drawn canvas node ids referenced in ``raw_message``, in order."""
    if not raw_message:
        return []
    gui_ids = {n.id for n in schema.nodes}
    found: list[tuple[int, str]] = []
    for m in _PORT_ID.finditer(raw_message):
        if m[2] in gui_ids:
            found.append((m.start(), m[2]))
    for node in schema.nodes:
        for q in ("'", '"'):
            pos = raw_message.find(f"{q}{node.id}{q}")
            if pos != -1:
                found.append((pos, node.id))
    for m in _ANY_RF_ID.finditer(raw_message):
        owner = _owner_canvas_id(m.group(0), gui_ids)
        if owner is not None:
            found.append((m.start(), owner))
    found.sort(key=lambda item: item[0])
    return list(dict.fromkeys(nid for _, nid in found))


def _hints_for_raw(raw_message: str) -> list[str]:
    """Return applicable hints evaluated against the raw (pre-translation) message."""
    out: list[str] = []
    for trigger, hint, excludes in _HINTS:
        if trigger not in raw_message or any(ex in raw_message for ex in excludes):
            continue
        if (
            trigger == "must be a MomentumChamberNode"
            and "__tee_jct__" not in raw_message
            and "__tee_step__" not in raw_message
            and "port" not in raw_message.lower()
        ):
            continue
        out.append(hint)
    return out


def _message_names(schema: NetworkGraphSchema) -> tuple[dict[str, str], set[str]]:
    """Per-node message names: labelled keeps ``Label (Type)``; unlabelled uses ``Type N``."""
    display = node_display_names(schema)
    msg_names: dict[str, str] = {}
    labelled_ids: set[str] = set()
    for node in schema.nodes:
        raw_label = (node.data or {}).get("label")
        kind = KIND_NAME.get(node.type)
        if isinstance(raw_label, str) and raw_label.strip():
            labelled_ids.add(node.id)
            msg_names[node.id] = f"{raw_label.strip()} ({kind})" if kind else raw_label.strip()
        elif kind is not None:
            msg_names[node.id] = display[node.id]
    return msg_names, labelled_ids


def _replace_node_ids(text: str, schema: NetworkGraphSchema) -> str:
    """Translate internal terms, port ids, and node ids for GUI display.

    Term translation runs first in a single pass so user labels and port
    phrases inserted afterwards are never re-scanned or translated twice.
    Labelled nodes keep their type behind them in messages (``T1 (Tee)`` /
    ``'id' [T1 (Tee)]``); unlabelled nodes of a known kind use their stable
    ``Type N`` display name (``Channel 3``, no type suffix). Unknown node kinds
    keep their id untouched so the refusal still names them.
    """
    out = translate_terms(text)
    msg_names, labelled_ids = _message_names(schema)

    splitters = {n.id for n in schema.nodes if n.type == "flow_splitter"}
    out = _PORT_ID.sub(
        lambda m: (
            f"{msg_names.get(m[2], m[2])} {PORT_TAG[m[3]]}"
            if m[2] in splitters
            else ("the area step at " if m[1] == "step" else "")
            + f"{msg_names.get(m[2], m[2])} port {m[3]} ({PORT_TAG[m[3]]})"
        ),
        out,
    )

    # Sort longest id first so prefix ids cannot corrupt longer ones.
    for node in sorted(schema.nodes, key=lambda n: len(n.id), reverse=True):
        nid = node.id
        if nid not in msg_names:
            continue  # unknown node kind: leave raw id untouched
        label = msg_names[nid]
        if nid in labelled_ids:
            # Guard against appending a second [Label (Type)] if already humanized.
            out = re.sub(
                rf"(['\"]){re.escape(nid)}\1(?! \[)",
                lambda m, _nid=nid, _lbl=label: f"{m.group(1)}{_nid}{m.group(1)} [{_lbl}]",
                out,
            )
            continue

        kind = KIND_NAME[node.type]
        for q in ("'", '"'):
            quoted = f"{q}{nid}{q}"
            if quoted not in out:
                continue
            for prefix in (kind, kind.lower(), kind.capitalize()):
                stutter = f"{prefix} {quoted}"
                if stutter in out:
                    out = out.replace(stutter, label)
            out = out.replace(quoted, label)

    # Bare (unquoted) React Flow ids (e.g. second-law failure lists).
    out = _BARE_RF_ID.sub(lambda m: msg_names.get(m.group(0), m.group(0)), out)
    return out


def humanize(message: str, schema: NetworkGraphSchema, *, with_hints: bool = True) -> str:
    """Rewrite internal ids and Python/C++ names in a solver message for the GUI."""
    if not message:
        return message
    out = _replace_node_ids(message, schema)
    if not with_hints:
        return out
    hints = _hints_for_raw(message)
    return "\n".join([out, *hints]) if hints else out


def _format_name_list(
    raw_ids: list[str],
    names: dict[str, str],
    gui_ids: set[str],
) -> tuple[str, list[str]]:
    """Map raw solver ids to (readable comma list, unique drawn canvas ids)."""
    labels: list[str] = []
    canvas_ids: list[str] = []
    seen_canvas: set[str] = set()
    for rid in raw_ids:
        owner = _owner_canvas_id(rid, gui_ids)
        if owner is not None:
            labels.append(names.get(owner, owner))
            if owner not in seen_canvas:
                seen_canvas.add(owner)
                canvas_ids.append(owner)
        else:
            labels.append(names.get(rid, rid))
    return ", ".join(dict.fromkeys(labels)), canvas_ids


def extract_solve_advice(
    result: dict[str, Any],
    net: Any,
    schema: NetworkGraphSchema,
) -> list[dict[str, Any]]:
    """Extract actionable advice from structured solver keys and element hints.

    Reads only what the backend and solver already know: element
    ``no_root_hint`` / ``second_law_hint``, structured refusal/admissibility
    keys on ``result``, element diagnostics, and declared-direction hints.
    Never invents advice for generic convergence failures with no structured cause.
    """
    if result.get("__success__", False):
        return []

    names, _ = _message_names(schema)
    gui_ids = {n.id for n in schema.nodes}
    advice: list[dict[str, Any]] = []
    seen_texts: set[str] = set()

    def add(raw_text: str, raw_ids: list[str] | None = None) -> None:
        text = humanize(raw_text.strip(), schema, with_hints=False)
        if not text or text in seen_texts:
            return
        seen_texts.add(text)
        nids = [
            owner
            for rid in (raw_ids or [])
            if (owner := _owner_canvas_id(rid, gui_ids)) is not None
        ]
        nids.extend(_extract_node_ids(raw_text, schema))
        advice.append({"text": text, "node_ids": list(dict.fromkeys(nids))})

    # 1. Element-owned no_root_hint(net) (e.g. Ejector dead-head back pressure).
    if net is not None:
        for eid, elem in net.elements.items():
            hint_fn = getattr(elem, "no_root_hint", None)
            if callable(hint_fn):
                try:
                    hint_text = str(hint_fn(net) or "").strip()
                except Exception:  # noqa: BLE001 -- advisory only
                    hint_text = ""
                if hint_text:
                    add(hint_text, [eid])

    # 2. Structured admissibility & refusal keys from NetworkSolver.
    for key, template in _STRUCTURED_KEY_ADVICE:
        ids = list(result.get(key) or [])
        if ids:
            label_str, nids = _format_name_list(ids, names, gui_ids)
            add(template.format(names=label_str), nids)

    # 3. Second-law failures and element-owned second_law_hint(result).
    sigma_bad = list(result.get("__second_law_failures__") or [])
    if sigma_bad:
        label_str, nids = _format_name_list(sigma_bad, names, gui_ids)
        add(
            f"Second-law violation at {label_str}: the element creates total pressure "
            "(destroys entropy).",
            nids,
        )
        if net is not None:
            for eid in sigma_bad:
                hint_fn = getattr(net.elements.get(eid), "second_law_hint", None)
                if callable(hint_fn):
                    try:
                        text = str(hint_fn(result) or "").strip()
                    except Exception:  # noqa: BLE001
                        text = ""
                    if text:
                        add(text, [eid])

    # 4. Open control-volume ledger (mass or energy imbalance).
    ledger = result.get("__ledger__")
    if isinstance(ledger, dict) and "error" not in ledger and "mass_closure_rel" in ledger:
        open_parts = [
            f"{kind} {float(v):+.2e}"
            for kind in ("mass", "energy")
            if (v := ledger.get(f"{kind}_closure_rel")) is not None
            and not (abs(float(v)) <= _LEDGER_TOL)
        ]
        if open_parts:
            add(
                f"Network balance does not close ({', '.join(open_parts)} relative). "
                "Open View balance to inspect boundary streams and heat terms."
            )

    # 5. Structured element diagnostics: unanchored fraction loss, reversed
    #    turbomachine, and fuel controller branch/oxidizer refusals.
    elem_diag = result.get("__element_diag__") or {}
    unanchored = [
        eid
        for eid, diag in elem_diag.items()
        if isinstance(diag, dict) and float(diag.get("fraction_unanchored", 0.0)) == 1.0
    ]
    if unanchored:
        label_str, nids = _format_name_list(unanchored, names, gui_ids)
        add(
            f"{label_str} is a constant-fraction loss near zero flow with no Design flow "
            "m_ref. Set Design flow m_ref, or set its area.",
            nids,
        )

    if net is not None:
        from combaero.network.components import FuelBoundary, TurbomachineElement

        if bool(result.get("__converged__", False)):
            for eid, elem in net.elements.items():
                if isinstance(elem, TurbomachineElement):
                    m_tm = float(result.get(f"{eid}.m_dot", 0.0))
                    if m_tm < -_TURBO_REVERSAL_TOL:
                        kind = "Compressor" if not elem.expansion else "Turbine"
                        add(
                            f"{kind} '{eid}': flow is reversed ({m_tm:.4g} kg/s), which a "
                            f"fixed pressure ratio ({elem.pressure_ratio:g}) cannot model. "
                            "Check boundary pressures and flow direction.",
                            [eid],
                        )

        for fid, fnode in net.nodes.items():
            if not isinstance(fnode, FuelBoundary):
                continue
            phi = result.get(f"{fid}.phi")
            t_without = result.get(f"{fid}.Tt_without_fuel")
            if phi is not None and math.isfinite(float(phi)):
                phi_val = float(phi)
                if fnode.branch == "lean" and phi_val > 1.0 + 1e-6:
                    add(
                        f"FuelBoundary '{fid}': root found is rich (phi {phi_val:.3f}), "
                        "not lean. Check Target Tt or set an initial guess on the lean side.",
                        [fid, fnode.combustor],
                    )
                elif fnode.branch == "rich" and phi_val < 1.0 - 1e-6:
                    add(
                        f"FuelBoundary '{fid}': root found is lean (phi {phi_val:.3f}), "
                        "not rich. Check Target Tt or set an initial guess on the rich side.",
                        [fid, fnode.combustor],
                    )
                elif (
                    fnode.branch == "rich"
                    and t_without is not None
                    and math.isfinite(float(t_without))
                    and float(fnode.Tt_target) <= float(t_without)
                ):
                    add(
                        f"FuelBoundary '{fid}': Target Tt ({float(fnode.Tt_target):.1f} K) "
                        f"is at or below the oxidizer temperature ({float(t_without):.1f} K).",
                        [fid, fnode.combustor],
                    )

    # 6. Timeout outcome and raw message hints (e.g. tee declared-direction mismatch).
    starts = result.get("__other_starts__") or []
    if more_time_may_help(result):
        rest = sum(s["status"] != "failed" for s in starts)
        still = f" with {rest} of {len(starts)} other ways to solve it still to try" if rest else ""
        if schema.solver_settings.timeout is None:
            # Without a limit each of them has a time of its own.
            add(
                f"The other ways to solve it had {BUDGET_WITHOUT_TIMEOUT:g} s each. A Max Solver "
                "Time of several minutes gives them more."
            )
        else:
            add(f"The time limit stopped the solve{still}. A higher Max Solver Time lets it go on.")
    elif starts and not result.get("__success__", False):
        add(
            f"All {len(starts)} other ways to solve it failed too, with time to spare: more "
            "time will not help. Check the boundary conditions and sizes."
        )

    for hint in _hints_for_raw(str(result.get("__message__", "") or "")):
        add(hint)

    return advice


def more_time_may_help(result: dict[str, Any]) -> bool:
    """Did the time limit stop a failed solve with something left to try?"""
    if result.get("__success__", False) or result.get("__converged__", False):
        return False
    cut = str(result.get("__outcome__", "")) == "timeout"
    return bool(result.get("__more_time_may_help__", cut))


def zero_flow_reason(
    result: dict[str, Any],
    net: Any,
) -> str | None:
    """Explain a successful zero-flow solve when all pressure boundaries share Pt.

    Returns a short factual reason when:
    - the solve succeeded,
    - the network has at least one flow element and every flow element has ~0 flow,
    - every Pressure Boundary has the same Pt, and
    - nothing else drives flow (no FuelBoundary, no non-zero Mass Boundary,
      no Compressor/Turbine with PR != 1, and no non-zero Heat Source).
    """
    if not result.get("__success__", False) or net is None:
        return None

    from combaero.network.components import (
        FuelBoundary,
        MassFlowBoundary,
        PressureBoundary,
        TurbomachineElement,
    )

    elem_diag = result.get("__element_diag__") or {}
    flows: list[float] = []
    for eid in net.elements:
        if f"{eid}.m_dot" in result:
            flows.append(float(result[f"{eid}.m_dot"]))
        elif isinstance(elem_diag.get(eid), dict) and "m_dot" in elem_diag[eid]:
            flows.append(float(elem_diag[eid]["m_dot"]))

    if not flows:
        return None
    if not all(math.isfinite(m) and abs(m) <= _ZERO_FLOW_TOL for m in flows):
        return None

    pressures: list[float] = []
    for node in net.nodes.values():
        if isinstance(node, FuelBoundary):
            return None
        if isinstance(node, MassFlowBoundary) and abs(float(node.m_dot)) > _ZERO_FLOW_TOL:
            return None
        for eb in getattr(node, "energy_boundaries", None) or []:
            if (
                abs(float(getattr(eb, "Q", 0.0))) > 0.0
                or abs(float(getattr(eb, "fraction", 0.0))) > 0.0
                or getattr(eb, "is_target", False)
            ):
                return None
        if isinstance(node, PressureBoundary):
            pressures.append(float(node.Pt))

    for elem in net.elements.values():
        if isinstance(elem, TurbomachineElement) and abs(float(elem.pressure_ratio) - 1.0) > 1e-12:
            return None

    if len(pressures) < 2:
        return None

    lo, hi = min(pressures), max(pressures)
    if (hi - lo) > _PT_EQUAL_RTOL * max(abs(hi), abs(lo), 1.0):
        return None

    pt_kpa = lo / 1000.0
    return (
        f"No flow: every Pressure Boundary is at the same Pt ({pt_kpa:.3f} kPa) "
        "and nothing else drives flow."
    )
