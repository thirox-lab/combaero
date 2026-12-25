import { describe, expect, it } from "vitest";
import {
	cardBorderClass,
	cardResultStatus,
	cardStatusLabel,
	cardStatusTitle,
	hasCardResult,
	isCardFailed,
} from "./cardStatus";
import { REFUSED_ROOT_KEY } from "./diagnostics";

describe("cardStatus", () => {
	it("classifies empty, solved, failed, and refused results", () => {
		expect(cardResultStatus(undefined)).toBe("none");
		expect(cardResultStatus(null)).toBe("none");
		expect(cardResultStatus({ m_dot: 0.5, success: true })).toBe("solved");
		expect(cardResultStatus({ m_dot: 0.5 })).toBe("solved");
		expect(cardResultStatus({ m_dot: 0.5, success: false })).toBe("failed");
		expect(
			cardResultStatus({
				m_dot: 0.5,
				success: false,
				[REFUSED_ROOT_KEY]: true,
			}),
		).toBe("refused");
	});

	it("never uses the solved border on a failed or refused solve", () => {
		const solved = { m_dot: 0.5, success: true };
		const failed = { m_dot: 0.5, success: false };
		const refused = {
			m_dot: 0.5,
			success: false,
			[REFUSED_ROOT_KEY]: true,
		};

		expect(cardBorderClass(false, undefined)).toBe("border-stone-300");
		expect(cardBorderClass(false, solved)).toBe("border-green-400");
		expect(cardBorderClass(false, failed)).toBe("border-red-400 border-dashed");
		expect(cardBorderClass(false, refused)).toBe(
			"border-red-400 border-dashed",
		);
		expect(cardBorderClass(false, failed)).not.toContain("green");
		expect(cardBorderClass(true, failed)).toBe(
			"border-blue-500 shadow-blue-100",
		);
	});

	it("respects custom solved and idle border colors without hiding failure", () => {
		const opts = { solved: "border-amber-400", idle: "border-stone-300" };
		expect(cardBorderClass(false, { success: true }, opts)).toBe(
			"border-amber-400",
		);
		expect(cardBorderClass(false, { success: false }, opts)).toBe(
			"border-red-400 border-dashed",
		);
	});

	it("exposes failed/refused badges and tooltips only when unaccepted", () => {
		const solved = { m_dot: 1.0, success: true };
		const failed = { m_dot: 1.0, success: false };
		const refused = { m_dot: 1.0, success: false, [REFUSED_ROOT_KEY]: true };

		expect(hasCardResult(undefined)).toBe(false);
		expect(hasCardResult(failed)).toBe(true);
		expect(isCardFailed(solved)).toBe(false);
		expect(isCardFailed(failed)).toBe(true);
		expect(isCardFailed(refused)).toBe(true);
		expect(cardStatusLabel(solved)).toBeNull();
		expect(cardStatusLabel(failed)).toBe("failed");
		expect(cardStatusLabel(refused)).toBe("refused");
		expect(cardStatusTitle(solved)).toBeUndefined();
		expect(cardStatusTitle(failed)).toContain("did not converge");
		expect(cardStatusTitle(refused)).toContain("refused");
	});
});
