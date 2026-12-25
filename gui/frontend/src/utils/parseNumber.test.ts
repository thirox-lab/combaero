import { describe, expect, it } from "vitest";
import { type ParseNumericOptions, parseNumericInput } from "./parseNumber";

describe("parseNumericInput", () => {
	it.each<[string, number, ParseNumericOptions | undefined]>([
		["0", 0, undefined],
		["-0", 0, undefined],
		["42", 42, undefined],
		["+42", 42, undefined],
		["-3.5", -3.5, undefined],
		[".5", 0.5, undefined],
		["5.", 5, undefined],
		["0,05", 0.05, undefined],
		["300,5", 300.5, undefined],
		["-0,25", -0.25, undefined],
		[",5", 0.5, undefined],
		["2e-4", 2e-4, undefined],
		["2E+4", 2e4, undefined],
		["1,5e-3", 1.5e-3, undefined],
		["  3.14  ", 3.14, undefined],
		["0", 0, { min: 0, max: 1 }],
		["1", 1, { min: 0, max: 1 }],
	])("accepts %j as %s", (raw, expected, opts) => {
		const res = parseNumericInput(raw, opts);
		expect(res).toEqual({ ok: true, value: expected });
		if (res.ok) {
			expect(Object.is(res.value, -0)).toBe(false);
		}
	});

	it.each<
		[string, "empty" | "invalid" | "range", ParseNumericOptions | undefined]
	>([
		["", "empty", undefined],
		["   ", "empty", undefined],
		["1 000", "invalid", undefined],
		["1\t000", "invalid", undefined],
		["2 e-4", "invalid", undefined],
		["1,000.5", "invalid", undefined],
		["1.000,5", "invalid", undefined],
		["1,2,3", "invalid", undefined],
		["1.2.3", "invalid", undefined],
		["2e", "invalid", undefined],
		["2E", "invalid", undefined],
		["2e-", "invalid", undefined],
		["2e+", "invalid", undefined],
		["2e1.5", "invalid", undefined],
		["-", "invalid", undefined],
		["+", "invalid", undefined],
		[".", "invalid", undefined],
		[",", "invalid", undefined],
		["-.", "invalid", undefined],
		["12abc", "invalid", undefined],
		["abc", "invalid", undefined],
		["0x10", "invalid", undefined],
		["Infinity", "invalid", undefined],
		["-Infinity", "invalid", undefined],
		["NaN", "invalid", undefined],
		["1e999", "invalid", undefined],
		["-1e999", "invalid", undefined],
		["-1", "range", { min: 0 }],
		["1.5", "range", { min: 0, max: 1 }],
	])("refuses %j as %s with a reason", (raw, expectedKind, opts) => {
		const res = parseNumericInput(raw, opts);
		expect(res.ok).toBe(false);
		if (!res.ok) {
			expect(res.kind).toBe(expectedKind);
			expect(res.reason.length).toBeGreaterThan(0);
		}
	});
});
