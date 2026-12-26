import { describe, expect, it } from "vitest";
import {
	CONDITIONAL_FIELD_DEFAULTS,
	newBoundaryPt,
	prepareGraphForSend,
	resolveEdgeDataForSend,
	resolveNodeDataForSend,
} from "./fieldDefaults";

describe("resolveNodeDataForSend", () => {
	it("fills conical area_change.length from the shared default when omitted", () => {
		expect(
			resolveNodeDataForSend("area_change", { model_type: "conical" }),
		).toEqual({
			model_type: "conical",
			length: CONDITIONAL_FIELD_DEFAULTS.area_change.length,
		});
	});

	it("preserves explicit conical area_change.length and leaves sharp unchanged", () => {
		const explicit = { model_type: "conical", length: 0.25 };
		expect(resolveNodeDataForSend("area_change", explicit)).toBe(explicit);
		const sharp = { model_type: "sharp" };
		expect(resolveNodeDataForSend("area_change", sharp)).toBe(sharp);
	});

	it("fills multi-row film_cooling.row_pitch from the shared default when omitted", () => {
		expect(resolveNodeDataForSend("film_cooling", { n_rows: 3 })).toEqual({
			n_rows: 3,
			row_pitch: CONDITIONAL_FIELD_DEFAULTS.film_cooling.row_pitch,
		});
	});

	it("leaves single-row film_cooling and explicit row_pitch unchanged", () => {
		const single = { n_rows: 1 };
		expect(resolveNodeDataForSend("film_cooling", single)).toBe(single);
		const explicit = { n_rows: 2, row_pitch: 0.02 };
		expect(resolveNodeDataForSend("film_cooling", explicit)).toBe(explicit);
	});

	it("fills flat_plate effusion_plate.gas_start_length when omitted", () => {
		expect(
			resolveNodeDataForSend("effusion_plate", { gas_baseline: "flat_plate" }),
		).toEqual({
			gas_baseline: "flat_plate",
			gas_start_length:
				CONDITIONAL_FIELD_DEFAULTS.effusion_plate.gas_start_length,
		});
	});
});

describe("resolveEdgeDataForSend", () => {
	it("fills thermal area_b from area_a when area_b is omitted", () => {
		expect(resolveEdgeDataForSend({ type: "thermal", area_a: 0.12 })).toEqual({
			type: "thermal",
			area_a: 0.12,
			area_b: 0.12,
		});
	});

	it("leaves non-thermal edges and complete thermal edges unchanged", () => {
		const flow = {};
		expect(resolveEdgeDataForSend(flow)).toBe(flow);
		const complete = { type: "thermal", area_a: 0.12, area_b: 0.15 };
		expect(resolveEdgeDataForSend(complete)).toBe(complete);
	});
});

describe("prepareGraphForSend", () => {
	it("materializes conditional defaults without mutating input nodes or edges", () => {
		const origNode = {
			id: "ac1",
			type: "area_change",
			data: { model_type: "conical" },
		};
		const origEdge = {
			id: "w1",
			source: "a",
			target: "b",
			data: { type: "thermal", area_a: 0.1 },
		};
		const out = prepareGraphForSend({
			nodes: [origNode],
			edges: [origEdge],
		});
		expect(out.nodes[0].data).toMatchObject({
			length: CONDITIONAL_FIELD_DEFAULTS.area_change.length,
		});
		expect(out.edges[0].data).toMatchObject({ area_b: 0.1 });
		expect("length" in origNode.data).toBe(false);
		expect("area_b" in origEdge.data).toBe(false);
	});
});

describe("newBoundaryPt", () => {
	it("is above ambient for the first boundary only", () => {
		expect(newBoundaryPt([])).toBe(2e5);
		expect(newBoundaryPt([{ type: "channel" }])).toBe(2e5);
		expect(newBoundaryPt([{ type: "pressure_boundary" }])).toBe(101325);
		expect(newBoundaryPt([{ type: "mass_boundary" }])).toBe(101325);
	});
});
