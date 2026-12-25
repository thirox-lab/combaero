import type { Node } from "reactflow";

/**
 * Single source of truth for user-facing node display names in the GUI.
 *
 * Mirrors `gui/backend/messages.py:node_display_names` so canvas cards,
 * Inspector headers, multi-selection notices, validation errors, solver
 * banners, balance modals, and CSV exports all use the exact same name:
 * - the user's trimmed `data.label` if set,
 * - otherwise `"<Type> <N>"` (e.g. `"Channel 2"`), numbered by a stable
 *   `data.display_index` that survives save/load and never renumbers
 *   remaining nodes when one is deleted. Saved node `id`s never change.
 */

export interface NamedNode {
	id: string;
	type?: string | null;
	data?: {
		label?: string | null;
		display_index?: unknown;
		[key: string]: unknown;
	};
}

export const NODE_TYPE_TITLE: Record<string, string> = {
	mass_boundary: "Mass Boundary",
	fuel_boundary: "Fuel Boundary",
	plenum: "Plenum",
	pressure_boundary: "Pressure Boundary",
	wall: "Wall",
	combustor: "Combustor",
	heat_source: "Heat Source",
	momentum_chamber: "Momentum Chamber",
	channel: "Channel",
	orifice: "Orifice",
	compressor: "Compressor",
	turbine: "Turbine",
	impingement_array: "Impingement Array",
	effusion_plate: "Effusion Plate",
	film_cooling: "Film Cooling Holes",
	slot_film: "Film Slot",
	effusion_liner: "Effusion Liner",
	area_change: "Area Change",
	discrete_loss: "Discrete Loss",
	lossless_connection: "Lossless Connection",
	mpce_tee: "Tee",
	flow_splitter: "Flow Splitter",
	ejector: "Ejector",
	vortex: "Vortex",
	probe: "Probe",
};

/** Title-Case user-facing name for a node type. */
export function nodeTypeTitle(type?: string | null): string {
	if (!type) return "Node";
	const known = NODE_TYPE_TITLE[type];
	if (known) return known;
	return type.replace(/_/g, " ").replace(/\b\w/g, (ch) => ch.toUpperCase());
}

function validDisplayIndex(val: unknown): number | null {
	return typeof val === "number" && Number.isInteger(val) && val >= 1
		? val
		: null;
}

/**
 * Resolve every node's display index (stored or fallback 1-based ordinal per
 * type, skipping indices already claimed by explicit `display_index` values).
 */
export function resolveDisplayIndices(
	nodes: readonly NamedNode[],
): Map<string, number> {
	const usedByType = new Map<string, Set<number>>();
	for (const n of nodes) {
		const t = n.type ?? "";
		const idx = validDisplayIndex(n.data?.display_index);
		if (idx !== null) {
			let used = usedByType.get(t);
			if (!used) {
				used = new Set<number>();
				usedByType.set(t, used);
			}
			used.add(idx);
		}
	}

	const nextByType = new Map<string, number>();
	const resolved = new Map<string, number>();
	for (const n of nodes) {
		const t = n.type ?? "";
		const explicit = validDisplayIndex(n.data?.display_index);
		if (explicit !== null) {
			resolved.set(n.id, explicit);
			continue;
		}
		let used = usedByType.get(t);
		if (!used) {
			used = new Set<number>();
			usedByType.set(t, used);
		}
		let cand = nextByType.get(t) ?? 1;
		while (used.has(cand)) cand += 1;
		used.add(cand);
		nextByType.set(t, cand + 1);
		resolved.set(n.id, cand);
	}
	return resolved;
}

/** Next display index to assign when dropping or pasting a new node of `type`. */
export function nextDisplayIndex(
	type: string,
	existingNodes: readonly NamedNode[],
): number {
	const resolved = resolveDisplayIndices(existingNodes);
	let max = 0;
	for (const n of existingNodes) {
		if ((n.type ?? "") !== type) continue;
		const idx = resolved.get(n.id) ?? 0;
		if (idx > max) max = idx;
	}
	return max + 1;
}

/**
 * Stamp missing `display_index` values onto loaded nodes without changing any
 * node `id` or existing `display_index`, so deleting a node later never
 * renumbers the remaining ones.
 */
export function ensureDisplayIndices<T extends Node>(nodes: readonly T[]): T[] {
	const resolved = resolveDisplayIndices(nodes);
	return nodes.map((n) => {
		const existing = validDisplayIndex(n.data?.display_index);
		if (existing !== null) return n;
		return {
			...n,
			data: {
				...(n.data ?? {}),
				display_index: resolved.get(n.id) ?? 1,
			},
		};
	});
}

/**
 * The user-facing display name of one node: its trimmed label if set, else
 * `"<Type> <N>"` (e.g. `"Channel 2"`).
 */
export function nodeDisplayName(
	node: NamedNode,
	allNodes: readonly NamedNode[],
): string {
	const rawLabel = node.data?.label;
	if (typeof rawLabel === "string" && rawLabel.trim()) {
		return rawLabel.trim();
	}
	const explicit = validDisplayIndex(node.data?.display_index);
	const idx = explicit ?? resolveDisplayIndices(allNodes).get(node.id) ?? 1;
	return `${nodeTypeTitle(node.type)} ${idx}`;
}

/** Display name lookup by node id (returns `id` when no node matches). */
export function nodeDisplayNameById(
	id: string,
	allNodes: readonly NamedNode[],
): string {
	const node = allNodes.find((n) => n.id === id);
	return node ? nodeDisplayName(node, allNodes) : id;
}
