/** @vitest-environment jsdom */
import type { Edge, Node } from "reactflow";
import { afterEach, beforeEach, describe, expect, it, vi } from "vitest";
import useStore from "../store/useStore";
import {
	HISTORY_LIMIT,
	HISTORY_QUIET_MS,
	historyKey,
	startHistory,
	useHistory,
} from "./history";

const node = (id: string, data: any = {}): Node => ({
	id,
	type: "channel",
	position: { x: 0, y: 0 },
	data,
});
const store = () => useStore.getState();
const history = () => useHistory.getState();
const quiet = () => vi.advanceTimersByTime(HISTORY_QUIET_MS);
const D = (id: string) => store().nodes.find((n) => n.id === id)?.data.D;

let stop: () => void;
beforeEach(() => {
	vi.useFakeTimers();
	useStore.setState({
		nodes: [node("a", { D: 1 }), node("b", { D: 1 })],
		edges: [{ id: "e", source: "a", target: "b", data: {} } as Edge],
		solveResults: null,
		filename: "one",
	});
	stop = startHistory(useStore);
});
afterEach(() => {
	stop();
	vi.useRealTimers();
});

describe("undo and redo", () => {
	it("steps back and forth through edits", () => {
		expect(history().canUndo).toBe(false);
		store().updateNodeData("a", { D: 2 });
		quiet();
		store().updateNodeData("a", { D: 3 });
		quiet();
		history().undo();
		expect(D("a")).toBe(2);
		history().undo();
		expect(D("a")).toBe(1);
		expect(history().canUndo).toBe(false);
		history().redo();
		history().redo();
		expect(D("a")).toBe(3);
		expect(history().canRedo).toBe(false);
	});

	it("takes an edit it has not yet closed", () => {
		store().updateNodeData("a", { D: 2 });
		expect(history().canUndo).toBe(true);
		history().undo();
		expect(D("a")).toBe(1);
	});

	it("brings back the results that belonged to the network", () => {
		const results = {
			success: true,
			node_results: {},
			element_results: { a: { m_dot: 5, success: true } },
		};
		store().setSolveResults(results);
		quiet();
		expect(history().canUndo).toBe(false);
		store().updateNodeData("b", { D: 2 });
		expect(store().nodes[0].data.result).toBeUndefined();
		history().undo();
		expect(store().nodes[0].data.result.m_dot).toBe(5);
		expect(store().solveResults).toBe(results);
	});

	it("does not take a selection or a measured size for an edit", () => {
		store().selectNode("a");
		store().onNodesChange([
			{ id: "a", type: "dimensions", dimensions: { width: 9, height: 9 } },
		]);
		quiet();
		expect(history().canUndo).toBe(false);
	});

	it("takes a drag as one step, however long", () => {
		const move = (x: number, dragging: boolean) =>
			store().onNodesChange([
				{ id: "a", type: "position", position: { x, y: 0 }, dragging },
			]);
		move(10, true);
		quiet();
		quiet();
		move(20, true);
		move(20, false);
		quiet();
		history().undo();
		expect(store().nodes[0].position.x).toBe(0);
		expect(history().canUndo).toBe(false);
		history().redo();
		expect(store().nodes[0].position.x).toBe(20);
		expect(store().nodes[0].dragging).toBeFalsy();
	});

	it("restores a deleted node with its connection", () => {
		store().onEdgesChange([{ id: "e", type: "remove" }]);
		store().onNodesChange([{ id: "a", type: "remove" }]);
		quiet();
		history().undo();
		expect(store().nodes).toHaveLength(2);
		expect(store().edges).toHaveLength(1);
	});

	it("undoes a Clear and a Load, and brings the network into view", () => {
		store().clearCanvas();
		quiet();
		history().undo();
		expect(store().nodes).toHaveLength(2);
		expect(store().filename).toBe("one");
		store().loadNetwork({ nodes: [node("z")], edges: [] }, "two.json");
		quiet();
		const seen = store().loadVersion;
		history().undo();
		expect(store().nodes.map((n) => n.id)).toEqual(["a", "b"]);
		expect(store().filename).toBe("one");
		expect(store().loadVersion).toBe(seen + 1);
	});

	it("undoes a solver setting", () => {
		store().updateSolverSettings({ timeout: 77 });
		quiet();
		history().undo();
		expect(store().solverSettings.timeout).not.toBe(77);
	});

	it("forgets what was undone once there is a new edit", () => {
		store().updateNodeData("a", { D: 2 });
		quiet();
		history().undo();
		store().updateNodeData("a", { D: 4 });
		quiet();
		expect(history().canRedo).toBe(false);
	});

	it("makes no step of an edit that ends where it began", () => {
		store().updateNodeData("a", { D: 2 });
		store().updateNodeData("a", { D: 1 });
		quiet();
		expect(history().canUndo).toBe(false);
	});

	it(`keeps ${HISTORY_LIMIT} steps`, () => {
		for (let i = 0; i < HISTORY_LIMIT + 5; i++) {
			store().updateNodeData("a", { D: 10 + i });
			quiet();
		}
		for (let i = 0; i < HISTORY_LIMIT + 5; i++) history().undo();
		expect(D("a")).toBe(14);
	});
});

describe("the shortcuts", () => {
	const press = (target: HTMLElement, init: KeyboardEventInit) => {
		const e = new KeyboardEvent("keydown", init);
		Object.defineProperty(e, "target", { value: target });
		return historyKey(e);
	};
	const input = (committed?: string) => {
		const el = document.createElement("input");
		if (committed) el.dataset.committed = committed;
		return el;
	};

	it("are Ctrl/Cmd+Z, with Shift, and Ctrl+Y", () => {
		const el = document.body;
		expect(press(el, { key: "z", metaKey: true })).toBe("undo");
		expect(press(el, { key: "z", ctrlKey: true })).toBe("undo");
		expect(press(el, { key: "Z", metaKey: true, shiftKey: true })).toBe("redo");
		expect(press(el, { key: "y", ctrlKey: true })).toBe("redo");
		expect(press(el, { key: "y", metaKey: true })).toBeNull();
		expect(press(el, { key: "z" })).toBeNull();
	});

	it("leave typed text to the browser", () => {
		const undo = { key: "z", metaKey: true };
		expect(press(input(), undo)).toBeNull();
		expect(press(input("false"), undo)).toBeNull();
		expect(press(input("true"), undo)).toBe("undo");
		expect(press(document.createElement("textarea"), undo)).toBeNull();
	});
});
