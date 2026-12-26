import type { Node } from "reactflow";
import { beforeEach, describe, expect, it } from "vitest";
import useStore from "../store/useStore";
import { editReach, spreadEdit } from "./multiEdit";

const node = (
	id: string,
	type: string,
	selected: boolean,
	data: any,
): Node => ({
	id,
	type,
	position: { x: 0, y: 0 },
	selected,
	data,
});
let nodes: Node[];
beforeEach(() => {
	nodes = [
		node("a", "channel", true, { label: "A", L: 1, D: 2 }),
		node("b", "channel", true, { label: "B", L: 3, D: 2 }),
		node("c", "channel", false, { L: 9 }),
		node("p", "plenum", true, {}),
	];
});

describe("an edit with several selected", () => {
	it("reaches the selected ones of its kind", () => {
		expect([...spreadEdit("a", { L: 5 }, nodes).keys()].sort()).toEqual([
			"a",
			"b",
		]);
	});

	it("keeps names and links to the item shown", () => {
		const edits = spreadEdit("a", { label: "X", target_id: "p" }, nodes);
		expect([...edits.keys()]).toEqual(["a"]);
		const both = spreadEdit("a", { label: "X", L: 5 }, nodes);
		expect(both.get("b")).toEqual({ L: 5 });
		expect(both.get("a")).toEqual({ label: "X", L: 5 });
	});

	it("shares no object between the items", () => {
		const surface = { type: "ribbed" };
		const edits = spreadEdit("a", { surface }, nodes);
		expect(edits.get("b")?.surface).toEqual(surface);
		expect(edits.get("b")?.surface).not.toBe(surface);
	});

	it("reaches one item when it is not in the selection", () => {
		expect([...spreadEdit("c", { L: 5 }, nodes).keys()]).toEqual(["c"]);
	});

	it("says how many it reaches and where they differ", () => {
		expect(editReach(nodes[0], nodes)).toEqual({
			count: 2,
			others: 1,
			differing: ["L"],
		});
	});

	it("drops every stored result, unless told to keep them", () => {
		useStore.setState({
			nodes: nodes.map((n) => ({ ...n, data: { ...n.data, result: {} } })),
			edges: [],
			solveResults: {},
		});
		const { updateManyNodeData } = useStore.getState();
		updateManyNodeData(new Map([["a", { rotation: 90 }]]), true);
		expect(useStore.getState().nodes[3].data.result).toBeDefined();
		updateManyNodeData(spreadEdit("a", { L: 5 }, nodes));
		const now = useStore.getState();
		expect(now.nodes.map((n) => n.data.L)).toEqual([5, 5, 9, undefined]);
		expect(now.nodes.some((n) => n.data.result)).toBe(false);
		expect(now.solveResults).toBeNull();
	});
});
