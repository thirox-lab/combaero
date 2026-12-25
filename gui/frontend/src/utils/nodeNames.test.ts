import type { Node } from "reactflow";
import { describe, expect, it } from "vitest";
import {
	ensureDisplayIndices,
	nextDisplayIndex,
	nodeDisplayName,
	nodeDisplayNameById,
} from "./nodeNames";

const makeNode = (
	id: string,
	type: string,
	data: Record<string, unknown> = {},
): Node => ({
	id,
	type,
	position: { x: 0, y: 0 },
	data: { id, ...data },
});

describe("nodeNames", () => {
	it("uses trimmed label when set, else Type + N", () => {
		const nodes = [
			makeNode("node_1798001", "channel", { display_index: 1 }),
			makeNode("node_1798002", "channel", {
				display_index: 2,
				label: "  Hot Duct  ",
			}),
			makeNode("node_1798003", "mpce_tee", { display_index: 1 }),
		];
		expect(nodeDisplayName(nodes[0], nodes)).toBe("Channel 1");
		expect(nodeDisplayName(nodes[1], nodes)).toBe("Hot Duct");
		expect(nodeDisplayName(nodes[2], nodes)).toBe("Tee 1");
		expect(nodeDisplayNameById("node_1798001", nodes)).toBe("Channel 1");
		expect(nodeDisplayNameById("missing", nodes)).toBe("missing");
	});

	it("does not renumber surviving nodes when one is deleted and survives save/load", () => {
		// Simulate dropping three channels sequentially.
		let nodes: Node[] = [];
		for (const id of ["node_1", "node_2", "node_3"]) {
			const idx = nextDisplayIndex("channel", nodes);
			nodes = [...nodes, makeNode(id, "channel", { display_index: idx })];
		}
		expect(nodes.map((n) => nodeDisplayName(n, nodes))).toEqual([
			"Channel 1",
			"Channel 2",
			"Channel 3",
		]);

		// Delete Channel 2: Channel 3 keeps its number, and a new drop gets 4.
		const afterDelete = nodes.filter((n) => n.id !== "node_2");
		expect(afterDelete.map((n) => nodeDisplayName(n, afterDelete))).toEqual([
			"Channel 1",
			"Channel 3",
		]);
		expect(nextDisplayIndex("channel", afterDelete)).toBe(4);

		// Survives JSON save/load without changing node ids.
		const reloaded: Node[] = ensureDisplayIndices(
			JSON.parse(JSON.stringify(afterDelete)),
		);
		expect(reloaded.map((n) => n.id)).toEqual(["node_1", "node_3"]);
		expect(reloaded.map((n) => nodeDisplayName(n, reloaded))).toEqual([
			"Channel 1",
			"Channel 3",
		]);
	});

	it("stamps missing display_index on legacy loaded files without changing ids", () => {
		const legacy = [
			makeNode("node_a", "channel"),
			makeNode("node_b", "channel"),
			makeNode("node_c", "channel"),
		];
		const stamped = ensureDisplayIndices(legacy);
		expect(stamped.map((n) => n.id)).toEqual(["node_a", "node_b", "node_c"]);
		expect(stamped.map((n) => n.data.display_index)).toEqual([1, 2, 3]);

		// Deleting Channel 2 after load leaves Channel 3 at 3.
		const remaining = stamped.filter((n) => n.id !== "node_b");
		expect(remaining.map((n) => nodeDisplayName(n, remaining))).toEqual([
			"Channel 1",
			"Channel 3",
		]);
	});
});
