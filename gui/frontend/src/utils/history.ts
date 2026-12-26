/**
 * Undo and redo of edits to the network.
 *
 * A listener beside the store, not a call in each action: whatever changes the
 * document (nodes, edges, solver settings) is recorded, a Load and a Clear
 * included. A snapshot is the store's own immutable objects, so a step costs
 * only what the edit replaced, and it carries the results that belonged to
 * that document: undoing an edit brings its solution back too.
 */
import type { Edge, Node } from "reactflow";
import { create } from "zustand";
import type { RFState } from "../store/useStore";

/** Changes closer together than this are one step (typing a label). */
export const HISTORY_QUIET_MS = 400;
export const HISTORY_LIMIT = 100;

const KEYS = [
	"nodes",
	"edges",
	"solverSettings",
	"solveResults",
	"filename",
	"exampleInfo",
] as const;
export type HistorySnapshot = Pick<RFState, (typeof KEYS)[number]>;

const pick = (s: RFState): HistorySnapshot => ({
	nodes: s.nodes,
	edges: s.edges,
	solverSettings: s.solverSettings,
	solveResults: s.solveResults,
	filename: s.filename,
	exampleInfo: s.exampleInfo,
});

const withoutResult = (data: any): string => {
	const { result: _result, ...rest } = data ?? {};
	return JSON.stringify(rest);
};
const sameData = (a: any, b: any): boolean =>
	a === b || withoutResult(a) === withoutResult(b);

const sameNode = (a: Node, b: Node): boolean =>
	a === b ||
	(a.id === b.id &&
		a.type === b.type &&
		a.position.x === b.position.x &&
		a.position.y === b.position.y &&
		sameData(a.data, b.data));

const sameEdge = (a: Edge, b: Edge): boolean =>
	a === b ||
	(a.id === b.id &&
		a.type === b.type &&
		a.source === b.source &&
		a.target === b.target &&
		(a.sourceHandle ?? null) === (b.sourceHandle ?? null) &&
		(a.targetHandle ?? null) === (b.targetHandle ?? null) &&
		sameData(a.data, b.data));

const sameList = <T>(a: T[], b: T[], same: (x: T, y: T) => boolean): boolean =>
	a === b || (a.length === b.length && a.every((x, i) => same(x, b[i])));

/** The same network, whatever is selected, measured or solved. */
export const sameDocument = (a: HistorySnapshot, b: HistorySnapshot): boolean =>
	sameList(a.nodes, b.nodes, sameNode) &&
	sameList(a.edges, b.edges, sameEdge) &&
	(a.solverSettings === b.solverSettings ||
		JSON.stringify(a.solverSettings) === JSON.stringify(b.solverSettings));

interface HistoryState {
	canUndo: boolean;
	canRedo: boolean;
	undo: () => void;
	redo: () => void;
}

const nothing = () => {};

/** What the buttons and shortcuts use; `startHistory` fills it in. */
export const useHistory = create<HistoryState>(() => ({
	canUndo: false,
	canRedo: false,
	undo: nothing,
	redo: nothing,
}));

interface HistoryStore {
	getState: () => RFState;
	setState: (partial: Partial<RFState>) => void;
	subscribe: (listener: (state: RFState) => void) => () => void;
}

/** Record `store` from now on. Returns a stop function. */
export const startHistory = (store: HistoryStore): (() => void) => {
	const past: HistorySnapshot[] = [];
	let future: HistorySnapshot[] = [];
	let present = pick(store.getState());
	/** The document before the edit under way; null between edits. */
	let base: HistorySnapshot | null = null;
	let timer: ReturnType<typeof setTimeout> | null = null;
	let applying = false;

	const publish = () => {
		const canUndo = past.length > 0 || base !== null;
		const canRedo = future.length > 0;
		const now = useHistory.getState();
		if (now.canUndo !== canUndo || now.canRedo !== canRedo)
			useHistory.setState({ canUndo, canRedo });
	};

	const settle = () => {
		if (timer !== null) clearTimeout(timer);
		timer = null;
		if (base !== null && !sameDocument(base, present)) {
			past.push(base);
			if (past.length > HISTORY_LIMIT) past.shift();
		}
		base = null;
		publish();
	};

	const unsubscribe = store.subscribe((state) => {
		if (applying || KEYS.every((k) => state[k] === present[k])) return;
		const next = pick(state);
		if (base === null) {
			if (sameDocument(present, next)) {
				// A solve, a selection, a measured size: the same document.
				present = next;
				return;
			}
			base = present;
			future = [];
		}
		present = next;
		if (timer !== null) clearTimeout(timer);
		// A drag is one step, however long: its last change ends it.
		timer = next.nodes.some((n) => n.dragging)
			? null
			: setTimeout(settle, HISTORY_QUIET_MS);
		publish();
	});

	const apply = (target: HistorySnapshot) => {
		const { nodes: shown, loadVersion } = store.getState();
		const ids = new Set(shown.map((n) => n.id));
		// Another network altogether (a Load undone): bring it into view.
		const other =
			target.nodes.length > 0 && !target.nodes.some((n) => ids.has(n.id));
		applying = true;
		try {
			store.setState({
				...target,
				nodes: target.nodes.map((n) =>
					n.dragging ? { ...n, dragging: false } : n,
				),
				selectedProbeLinks: [],
				loadNotice: null,
				restoredAt: null,
				...(other ? { loadVersion: loadVersion + 1 } : {}),
			});
		} finally {
			applying = false;
		}
		present = pick(store.getState());
		publish();
	};

	useHistory.setState({
		undo: () => {
			settle();
			const target = past.pop();
			if (!target) return;
			future.push(present);
			apply(target);
		},
		redo: () => {
			settle();
			const target = future.pop();
			if (!target) return;
			past.push(present);
			apply(target);
		},
	});
	publish();

	return () => {
		if (timer !== null) clearTimeout(timer);
		unsubscribe();
		useHistory.setState({
			canUndo: false,
			canRedo: false,
			undo: nothing,
			redo: nothing,
		});
	};
};

/** Undo or redo for a key press, or null when it is not theirs. A text field
 *  with an edit under way keeps the browser's own undo. */
export const historyKey = (e: KeyboardEvent): "undo" | "redo" | null => {
	if (!(e.ctrlKey || e.metaKey) || e.altKey) return null;
	const key = e.key.toLowerCase();
	if (key !== "z" && !(key === "y" && e.ctrlKey)) return null;
	const el = e.target as HTMLElement | null;
	if (el?.isContentEditable || el?.tagName === "TEXTAREA") return null;
	if (el?.tagName === "INPUT" && el.dataset.committed !== "true") return null;
	return key === "y" || e.shiftKey ? "redo" : "undo";
};
