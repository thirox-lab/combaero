/** When are two states of the store the same network? */
import type { Edge, Node } from "reactflow";
import type { RFState } from "../store/useStore";

type Drawn = Pick<RFState, "nodes" | "edges" | "solverSettings">;

/** Data that changes how the canvas looks, not what it solves (the backend's
 *  _DISPLAY_KEYS). */
const DISPLAY_KEYS = [
	"result",
	"label",
	"display_index",
	"rotation",
	"label_offset",
	"show_label",
	"probe_mode",
	"probe_preset",
	"probe_depth",
];

/** Settings of the search for a solution, not of the network. */
const SEARCH_KEYS = ["timeout", "init_strategy", "method", "stall_handover"];

const sameData = (a: any, b: any, without: string[]): boolean => {
	if (a === b) return true;
	const text = (data: any) =>
		JSON.stringify(
			Object.fromEntries(
				Object.entries(data ?? {}).filter(([k]) => !without.includes(k)),
			),
		);
	return text(a) === text(b);
};

const sameNode =
	(without: string[], placed: boolean) =>
	(a: Node, b: Node): boolean =>
		a === b ||
		(a.id === b.id &&
			a.type === b.type &&
			(!placed ||
				(a.position.x === b.position.x && a.position.y === b.position.y)) &&
			sameData(a.data, b.data, without));

const sameEdge =
	(without: string[]) =>
	(a: Edge, b: Edge): boolean =>
		a === b ||
		(a.id === b.id &&
			a.type === b.type &&
			a.source === b.source &&
			a.target === b.target &&
			(a.sourceHandle ?? null) === (b.sourceHandle ?? null) &&
			(a.targetHandle ?? null) === (b.targetHandle ?? null) &&
			sameData(a.data, b.data, without));

const sameList = <T>(a: T[], b: T[], same: (x: T, y: T) => boolean): boolean =>
	a === b || (a.length === b.length && a.every((x, i) => same(x, b[i])));

/** The same drawing, whatever is selected, measured or solved. */
export const sameDocument = (a: Drawn, b: Drawn): boolean =>
	sameList(a.nodes, b.nodes, sameNode(["result"], true)) &&
	sameList(a.edges, b.edges, sameEdge(["result"])) &&
	sameData(a.solverSettings, b.solverSettings, []);

/** The same network to solve, wherever and however it is drawn. */
export const sameSystem = (a: Drawn, b: Drawn): boolean => {
	const solved = (nodes: Node[]) => nodes.filter((n) => n.type !== "probe");
	return (
		sameList(solved(a.nodes), solved(b.nodes), sameNode(DISPLAY_KEYS, false)) &&
		sameList(a.edges, b.edges, sameEdge(DISPLAY_KEYS)) &&
		sameData(a.solverSettings, b.solverSettings, SEARCH_KEYS)
	);
};
