/** A sweep of one input: the network solved at each value, each point started
 *  from the last solution, and solved afresh where that start fails (as
 *  NetworkRunner.sweep does). The network on the canvas is not touched. */
import type { Edge, Node } from "reactflow";
import type { NetworkGraph, SolveResponse } from "../api";
import { stripResults, withResults } from "../store/useStore";
import { probeKeyOptions, resolveKey } from "./diagnostics";
import { FIELD_DEFAULTS } from "./fieldDefaults";
import { nodeDisplayName } from "./nodeNames";
import { inputUnit, siUnit, THERMAL_WALL_KIND } from "./quantities";

/** Inputs with a unit that are counts or switches, not a range to sweep. */
const NOT_A_RANGE = new Set([
	"auto_reference",
	"fractions",
	"holes_per_row",
	"in_pipe",
	"is_staggered",
	"n_ribbed_walls",
	"n_rows",
	"N_rows",
	"n_segments",
	"reference",
	"row",
]);

export const MAX_POINTS = 201;

export interface SweepItem {
	id: string;
	name: string;
	kind: string;
	/** Its numeric inputs and their values now (SI). */
	fields: { key: string; value: number }[];
}

const kindOf = (item: Node | Edge): string =>
	item.type === "thermal" ? THERMAL_WALL_KIND : (item.type ?? "");

/** Every node and thermal wall of the network, with the inputs to sweep. */
export const sweepItems = (nodes: Node[], edges: Edge[]): SweepItem[] =>
	[...nodes, ...edges.filter((e) => e.type === "thermal")].map((item) => {
		const defaults = (FIELD_DEFAULTS as Record<string, object>)[
			item.type ?? ""
		];
		const data: Record<string, unknown> = { ...defaults, ...item.data };
		return {
			id: item.id,
			name:
				"position" in item
					? nodeDisplayName(item, nodes)
					: item.data?.label || `Wall ${item.id}`,
			kind: kindOf(item),
			fields: Object.entries(data).flatMap(([key, value]) =>
				typeof value === "number" &&
				Number.isFinite(value) &&
				inputUnit(key) !== undefined &&
				!NOT_A_RANGE.has(key)
					? [{ key, value }]
					: [],
			),
		};
	});

/** `steps` values from `from` to `to`, both included. */
export const sweepValues = (from: number, to: number, steps: number) =>
	Array.from({ length: steps }, (_, i) =>
		i === steps - 1 ? to : from + ((to - from) * i) / (steps - 1),
	);

export interface SweepPoint {
	value: number;
	results: SolveResponse;
}

const setInput = <T extends Node | Edge>(
	items: T[],
	id: string,
	key: string,
	value: number,
): T[] =>
	items.map((i) =>
		i.id === id ? { ...i, data: { ...i.data, [key]: value } } : i,
	);

export const runSweep = async ({
	nodes,
	edges,
	solverSettings,
	itemId,
	field,
	values,
	solve,
	onPoint,
	stopped,
}: {
	nodes: Node[];
	edges: Edge[];
	solverSettings: Record<string, any>;
	itemId: string;
	field: string;
	values: number[];
	solve: (graph: NetworkGraph) => Promise<SolveResponse>;
	onPoint: (point: SweepPoint) => void;
	stopped: () => boolean;
}): Promise<void> => {
	const cold = { nodes: stripResults(nodes), edges: stripResults(edges) };
	let last: SolveResponse | null = null;
	for (const value of values) {
		const graph = (from: { nodes: Node[]; edges: Edge[] }): NetworkGraph => ({
			nodes: setInput(from.nodes, itemId, field, value),
			edges: setInput(from.edges, itemId, field, value),
			// "continuation" is about the network on the canvas.
			solver_settings:
				solverSettings.init_strategy === "continuation"
					? { ...solverSettings, init_strategy: "default" }
					: solverSettings,
		});
		let results: SolveResponse | null = last
			? await solve(graph(withResults(cold.nodes, cold.edges, last)))
			: null;
		if (stopped()) return;
		if (!results?.success) results = await solve(graph(cold));
		if (stopped()) return;
		if (results.success) last = results;
		onPoint({ value, results });
	}
};

const resultOf = (r: SolveResponse, id: string): unknown =>
	r.node_results?.[id] ??
	r.element_results?.[id] ??
	(r as { edge_results?: Record<string, unknown> }).edge_results?.[id];

/** The outputs of an item that any solved point carries. */
export const sweepOutputs = (points: SweepPoint[], id: string): string[] => [
	...new Set(
		points.flatMap((p) => {
			const r = p.results.success ? resultOf(p.results, id) : undefined;
			return r ? probeKeyOptions(r, undefined) : [];
		}),
	),
];

/** One output over the sweep; null where the solve failed. */
export const sweepSeries = (
	points: SweepPoint[],
	id: string,
	key: string,
): { x: number; y: number | null }[] =>
	points.map((p) => ({
		x: p.value,
		y: p.results.success
			? (resolveKey(resultOf(p.results, id), key) ?? null)
			: null,
	}));

const cell = (v: unknown): string => {
	const s = v === null || v === undefined ? "" : String(v);
	return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
};
const unitTag = (u: string | undefined): string => (u ? ` [${u}]` : "");

/** Every output of every item, one row per point, in SI units. */
export const sweepCsv = (
	points: SweepPoint[],
	items: SweepItem[],
	itemId: string,
	field: string,
): string => {
	const swept = items.find((i) => i.id === itemId)?.name ?? itemId;
	const columns = items.flatMap((i) =>
		sweepOutputs(points, i.id).map((key) => ({ item: i, key })),
	);
	const raw = (key: string) => key.replace(/^state\./, "");
	const rows: unknown[][] = [
		[
			`${swept}.${field}${unitTag(inputUnit(field))}`,
			"success",
			"message",
			...columns.map(
				({ item, key }) =>
					`${item.name}.${raw(key)}${unitTag(siUnit(raw(key)))}`,
			),
		],
		...points.map((p) => [
			p.value,
			p.results.success,
			p.results.success ? "" : p.results.message,
			...columns.map(({ item, key }) =>
				p.results.success
					? resolveKey(resultOf(p.results, item.id), key)
					: null,
			),
		]),
	];
	return `${rows.map((r) => r.map(cell).join(",")).join("\n")}\n`;
};
