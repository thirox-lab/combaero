/**
 * Shared result-status styling for every canvas card (nodes and edges).
 *
 * The backend returns the last iterate of a failed solve (or the refused root
 * of an inconsistent solve) with `success: false`. Cards must never look solved
 * (e.g. solid green border) when `success === false`, while still keeping the
 * numbers available and visibly marked as coming from a failed/refused solve.
 *
 * Lives under `src/utils/` (not `src/components/`) so the component direct-read
 * test (`quantities.test.ts`) stays focused on physics result keys.
 */

import {
	isConvergedResult,
	unacceptedNote,
	unacceptedResult,
} from "./diagnostics";

export type CardStatus = "none" | "solved" | "failed" | "refused";

export function cardResultStatus(result: unknown): CardStatus {
	if (!result || typeof result !== "object") return "none";
	if (isConvergedResult(result)) return "solved";
	return unacceptedResult(result) === "refused" ? "refused" : "failed";
}

export function hasCardResult(result: unknown): boolean {
	return cardResultStatus(result) !== "none";
}

export function isCardFailed(result: unknown): boolean {
	const status = cardResultStatus(result);
	return status === "failed" || status === "refused";
}

/** Short label shown beside numbers from a failed/refused solve, or null. */
export function cardStatusLabel(result: unknown): string | null {
	const status = cardResultStatus(result);
	if (status === "refused") return "refused";
	if (status === "failed") return "failed";
	return null;
}

/** Tooltip explaining why a card's numbers are marked failed/refused. */
export function cardStatusTitle(result: unknown): string | undefined {
	const kind = unacceptedResult(result);
	return kind ? unacceptedNote(kind) : undefined;
}

export interface CardBorderOptions {
	selected?: string;
	solved?: string;
	idle?: string;
	failed?: string;
}

/**
 * Border class for a node card based on selection and result status.
 *
 * Failed and refused solves always get a dashed red border so they are
 * visually distinct from both idle and solved cards.
 */
export function cardBorderClass(
	selected: boolean | undefined,
	result: unknown,
	opts?: CardBorderOptions,
): string {
	if (selected) return opts?.selected ?? "border-blue-500 shadow-blue-100";
	const status = cardResultStatus(result);
	if (status === "solved") return opts?.solved ?? "border-green-400";
	if (status === "failed" || status === "refused") {
		return opts?.failed ?? "border-red-400 border-dashed";
	}
	return opts?.idle ?? "border-stone-300";
}
