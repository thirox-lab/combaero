/**
 * Whole-string numeric input parser for NumericInput.
 *
 * Accepts standard decimal and scientific notation plus a single decimal comma
 * when no decimal point is present (e.g. "0,05" -> 0.05). Refuses partial or
 * ambiguous strings (spaces inside a number, letters, multiple separators,
 * half-typed exponents like "2e" or "2e-", non-finite values) and out-of-range
 * values so nothing is ever stored that the user did not type.
 */

export interface ParseNumericOptions {
	min?: number;
	max?: number;
}

export type ParseNumericResult =
	| { ok: true; value: number }
	| { ok: false; kind: "empty" | "invalid" | "range"; reason: string };

const COMPLETE_NUMBER_RE = /^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?$/;
const INCOMPLETE_EXPONENT_RE = /^[+-]?(?:\d+\.?\d*|\.\d+)[eE][+-]?$/;
const INCOMPLETE_SIGN_OR_DOT_RE = /^[+-]?\.?$/;
const NON_FINITE_WORD_RE = /^[+-]?(?:infinity|inf|nan)$/i;

export function parseNumericInput(
	raw: string,
	opts?: ParseNumericOptions,
): ParseNumericResult {
	const trimmed = raw.trim();
	if (trimmed === "") {
		return { ok: false, kind: "empty", reason: "Enter a number" };
	}

	if (/\s/.test(trimmed)) {
		return {
			ok: false,
			kind: "invalid",
			reason: "Spaces inside a number are not allowed",
		};
	}

	const commas = (trimmed.match(/,/g) ?? []).length;
	const dots = (trimmed.match(/\./g) ?? []).length;
	if (commas > 0 && dots > 0) {
		return {
			ok: false,
			kind: "invalid",
			reason: "Use one decimal separator, not both",
		};
	}
	if (commas > 1 || dots > 1) {
		return {
			ok: false,
			kind: "invalid",
			reason: "Use only one decimal separator",
		};
	}

	const normalized = commas === 1 ? trimmed.replace(",", ".") : trimmed;

	if (INCOMPLETE_EXPONENT_RE.test(normalized)) {
		return { ok: false, kind: "invalid", reason: "Incomplete exponent" };
	}
	if (INCOMPLETE_SIGN_OR_DOT_RE.test(normalized)) {
		return { ok: false, kind: "invalid", reason: "Incomplete number" };
	}
	if (NON_FINITE_WORD_RE.test(normalized)) {
		return { ok: false, kind: "invalid", reason: "Must be a finite number" };
	}
	if (!COMPLETE_NUMBER_RE.test(normalized)) {
		return { ok: false, kind: "invalid", reason: "Not a valid number" };
	}

	const parsed = Number(normalized);
	if (!Number.isFinite(parsed)) {
		return { ok: false, kind: "invalid", reason: "Must be a finite number" };
	}
	const value = Object.is(parsed, -0) ? 0 : parsed;

	if (opts?.min !== undefined && value < opts.min) {
		return {
			ok: false,
			kind: "range",
			reason: `Must be >= ${opts.min}`,
		};
	}
	if (opts?.max !== undefined && value > opts.max) {
		return {
			ok: false,
			kind: "range",
			reason: `Must be <= ${opts.max}`,
		};
	}

	return { ok: true, value };
}
