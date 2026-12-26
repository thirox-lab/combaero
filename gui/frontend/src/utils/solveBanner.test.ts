import type { Node } from "reactflow";
import { describe, expect, it } from "vitest";
import {
	buildFailureBanner,
	splitSuccessMessage,
	tokenizeNodeNames,
} from "./solveBanner";

const node = (
	id: string,
	type: string,
	data: Record<string, unknown> = {},
): Node => ({
	id,
	type,
	position: { x: 0, y: 0 },
	data: { id, ...data },
});

describe("buildFailureBanner", () => {
	it("shows structured advice first and folds raw solver message into details", () => {
		const view = buildFailureBanner({
			message: "Solver failed after retries... raw trace",
			advice: [
				{
					text: "Ejector 1: lower the outlet pressure or raise the primary supply.",
					node_ids: ["ej_1"],
				},
			],
		});
		expect(view.title).toBe("Solver: Failed");
		expect(view.advice).toHaveLength(1);
		expect(view.advice[0].text).toContain("lower the outlet pressure");
		expect(view.details).toBe("Solver failed after retries... raw trace");
	});

	it("shows validation checks in the same banner without a solver details fold", () => {
		const view = buildFailureBanner({
			isValidationError: true,
			advice: [
				{ text: "Channel 2: Channel length must be > 0", node_ids: ["c2"] },
			],
		});
		expect(view.title).toBe("Check inputs before solving");
		expect(view.advice).toEqual([
			{ text: "Channel 2: Channel length must be > 0", node_ids: ["c2"] },
		]);
		expect(view.details).toBeNull();
	});

	it("omits redundant details when raw message equals the only advice item", () => {
		const view = buildFailureBanner({
			message: "Element Channel 2 is not fully connected.",
			advice: [{ text: "Element Channel 2 is not fully connected." }],
		});
		expect(view.details).toBeNull();
	});
});

describe("tokenizeNodeNames", () => {
	it("matches longest node name first and respects word boundaries", () => {
		const nodes = [
			node("c1", "channel", { display_index: 1 }),
			node("c10", "channel", { display_index: 10 }),
			node("short", "plenum", { label: "a" }),
		];
		const segs = tokenizeNodeNames(
			"Channel 10 feeds a pressure boundary after Channel 1.",
			nodes,
		);
		const clickable = segs.filter((s) => s.kind === "node");
		expect(clickable).toEqual([
			{ kind: "node", nodeId: "c10", text: "Channel 10" },
			{ kind: "node", nodeId: "short", text: "a" },
			{ kind: "node", nodeId: "c1", text: "Channel 1" },
		]);
	});

	it("prefers hintNodeIds when two nodes share a user label", () => {
		const nodes = [
			node("p1", "plenum", { label: "Inlet" }),
			node("p2", "plenum", { label: "Inlet" }),
		];
		const segs = tokenizeNodeNames("Pressure low at Inlet.", nodes, ["p2"]);
		expect(segs).toEqual([
			{ kind: "text", text: "Pressure low at " },
			{ kind: "node", nodeId: "p2", text: "Inlet" },
			{ kind: "text", text: "." },
		]);
	});
});

describe("splitSuccessMessage", () => {
	it("keeps the route the solver took apart", () => {
		expect(splitSuccessMessage("The solution converged.")).toEqual({
			text: "The solution converged.",
			how: null,
		});
		expect(
			splitSuccessMessage(
				"The solution converged. [solved from another start: a; the usual solve: b [c]]",
			),
		).toEqual({
			text: "The solution converged.",
			how: "Solved from another start: a; the usual solve: b [c]",
		});
	});
});
