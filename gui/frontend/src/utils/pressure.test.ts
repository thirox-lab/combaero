import { describe, expect, it } from "vitest";
import { formatPressure, fromPa, PRESSURE_UNITS, toPa } from "./pressure";
import { quantityMeta } from "./quantities";

describe("one pressure unit", () => {
	it("goes to the unit and back without a trace of the conversion", () => {
		expect(fromPa(101325, "bar")).toBe(1.01325);
		expect(toPa(1.1, "bar")).toBe(110000);
		for (const u of PRESSURE_UNITS)
			for (const pa of [101325, 123456.789, 7, 3.3e6])
				expect(toPa(fromPa(pa, u), u)).toBe(pa);
	});

	it("keeps the resolution whatever the unit", () => {
		expect(formatPressure(123456, "bar", 3)).toBe("1.235");
		expect(formatPressure(123456, "kPa", 3)).toBe("123.5");
		expect(formatPressure(123456, "MPa", 3)).toBe("0.1235");
		expect(formatPressure(123456, "Pa", 3)).toBe("123456");
	});

	it("reaches every pressure a result can carry", () => {
		// Catalogued, and one known only by the backend's unit.
		expect(quantityMeta("P", "kPa").unit).toBe("kPa");
		expect(quantityMeta("P", "kPa").format(1e5)).toBe("100.0");
		expect(quantityMeta("dPt", "Pa").format(1234.4)).toBe("1234");
		expect(quantityMeta("port_0_P", "bar").unit).toBe("bar");
		expect(quantityMeta("port_0_P", "bar").format(1.5e5)).toBe("1.5");
	});

	it("leaves everything else alone", () => {
		expect(quantityMeta("mu", "kPa").unit).toBe("Pa·s");
		expect(quantityMeta("Tt", "kPa").format(300)).toBe("300.00");
	});
});
