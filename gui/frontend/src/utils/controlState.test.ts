import type { Edge, Node } from "reactflow";
import { describe, expect, it } from "vitest";
import {
	filenameFromLoaded,
	isThetaCorrelation,
	plateDischargesToPlenum,
} from "./controlState";
import { disabledCorrelationReason } from "./holeCd";
import { validateNetworkIssues } from "./validation";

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

const edge = (
	id: string,
	source: string,
	target: string,
	extra: Partial<Edge> = {},
): Edge => ({
	id,
	source,
	target,
	data: {},
	...extra,
});

describe("dead-control predicates", () => {
	it("enables Theta Source only for linear-theta discrete loss correlations", () => {
		expect(isThetaCorrelation("linear_theta_fraction")).toBe(true);
		expect(isThetaCorrelation("linear_theta_head")).toBe(true);
		expect(isThetaCorrelation("constant_fraction")).toBe(false);
		expect(isThetaCorrelation("constant_head")).toBe(false);
	});

	it("detects effusion plate and liner discharging into a plenum vs momentum chamber", () => {
		const nodes = [
			node("ep", "effusion_plate"),
			node("el", "effusion_liner"),
			node("pl", "plenum"),
			node("mc", "momentum_chamber"),
		];
		expect(
			plateDischargesToPlenum("ep", "effusion_plate", nodes, [
				edge("e1", "ep", "pl"),
			]),
		).toBe(true);
		expect(
			plateDischargesToPlenum("ep", "effusion_plate", nodes, [
				edge("e1", "ep", "mc"),
			]),
		).toBe(false);
		expect(plateDischargesToPlenum("ep", "effusion_plate", nodes, [])).toBe(
			false,
		);

		// Liner checks its port-discharge-source handle specifically.
		expect(
			plateDischargesToPlenum("el", "effusion_liner", nodes, [
				edge("e2", "el", "pl", { sourceHandle: "port-discharge-source" }),
			]),
		).toBe(true);
		expect(
			plateDischargesToPlenum("el", "effusion_liner", nodes, [
				edge("e2", "el", "pl", { sourceHandle: "port-coolantout-source" }),
				edge("e3", "el", "mc", { sourceHandle: "port-discharge-source" }),
			]),
		).toBe(false);
	});
});

describe("filenameFromLoaded", () => {
	it("strips path and .json extension and falls back to network", () => {
		expect(filenameFromLoaded("my_combustor.json")).toBe("my_combustor");
		expect(filenameFromLoaded("C:\\tmp\\case_01.JSON")).toBe("case_01");
		expect(filenameFromLoaded("andrews_plate_c")).toBe("andrews_plate_c");
		expect(filenameFromLoaded("")).toBe("network");
		expect(filenameFromLoaded(".json")).toBe("network");
		expect(filenameFromLoaded(undefined)).toBe("network");
	});
});

describe("disabledCorrelationReason", () => {
	it("surfaces backend refusal reasons (e.g. Lichtarowicz) without copying numbers", () => {
		const backend = {
			Lichtarowicz: "Not valid below l/d = 1.5 (current l/d = 0)",
		};
		expect(
			disabledCorrelationReason("orifice", "Lichtarowicz", {}, backend),
		).toBe("Not valid below l/d = 1.5 (current l/d = 0)");
		expect(
			disabledCorrelationReason("orifice", "IdelchikThick", {}, backend),
		).toBeUndefined();
	});

	it("disables non-McGreehan-Schotsch models on effusion liner while supply crossflow is active", () => {
		expect(
			disabledCorrelationReason("effusion_liner", "IdelchikThick", {}),
		).toContain("Supply Crossflow");
		expect(
			disabledCorrelationReason("effusion_liner", "McGreehanSchotsch", {}),
		).toBeUndefined();
		expect(
			disabledCorrelationReason("effusion_liner", "IdelchikThick", {
				inlet_crossflow: "none",
			}),
		).toBeUndefined();
	});
});

describe("validateNetworkIssues", () => {
	it("names nodes with readable display names and carries nodeId", () => {
		const nodes = [
			node("node_1798001", "channel", { L: 1.0, display_index: 1 }),
			node("node_1798002", "channel", { L: 0, display_index: 2 }),
		];
		const issues = validateNetworkIssues(nodes);
		expect(issues).toEqual([
			{
				nodeId: "node_1798002",
				message: "Channel 2: Channel length must be > 0",
			},
		]);
	});
});
