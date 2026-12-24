import { describe, expect, it } from "vitest";
import { NO_FLOW, solvedFlowAsMref } from "./fractionLoss";

describe("solvedFlowAsMref (#1004)", () => {
	it("is the solved |m_dot| after a converged solve", () => {
		expect(solvedFlowAsMref({ result: { success: true, m_dot: 0.25 } })).toBe(
			0.25,
		);
		expect(solvedFlowAsMref({ result: { success: true, m_dot: -0.25 } })).toBe(
			0.25,
		);
	});

	it("is off with no result or a failed solve", () => {
		expect(solvedFlowAsMref({})).toBeNull();
		expect(solvedFlowAsMref({ result: null })).toBeNull();
		expect(
			solvedFlowAsMref({ result: { success: false, m_dot: 0.25 } }),
		).toBeNull();
	});

	it("is off where the element carries no flow", () => {
		expect(
			solvedFlowAsMref({
				result: { success: true, m_dot: 0.5 * NO_FLOW },
			}),
		).toBeNull();
		expect(
			solvedFlowAsMref({ result: { success: true, m_dot: null } }),
		).toBeNull();
	});

	it("is off where part of the loss is missing, and on for a small flow", () => {
		const result = { success: true, m_dot: 3.8e-5 };
		expect(
			solvedFlowAsMref({ result: { ...result, fraction_unanchored: 1 } }),
		).toBeNull();
		expect(
			solvedFlowAsMref({ result: { ...result, fraction_unanchored: 0 } }),
		).toBe(3.8e-5);
	});

	it("is off below a set m_ref, where the loss was faded", () => {
		expect(
			solvedFlowAsMref({ m_ref: 0.5, result: { success: true, m_dot: 0.25 } }),
		).toBeNull();
		expect(
			solvedFlowAsMref({ m_ref: 0.1, result: { success: true, m_dot: 0.25 } }),
		).toBe(0.25);
	});
});
