import { type NamedNode, nodeDisplayName } from "./nodeNames";

export interface AdviceItem {
	text: string;
	node_ids?: string[];
}

export type TextSegment =
	| { kind: "text"; text: string }
	| { kind: "node"; nodeId: string; text: string };

export interface FailureBannerView {
	title: string;
	advice: AdviceItem[];
	details: string | null;
}

function isWordChar(ch: string | undefined): boolean {
	return ch !== undefined && /[A-Za-z0-9_]/.test(ch);
}

/**
 * Split `text` into plain text and clickable node-name segments using the
 * single display-name function. Longer names match first so "Channel 10" is
 * never split into "Channel 1" + "0". When two nodes share a user label, any
 * id listed in `hintNodeIds` wins.
 */
export function tokenizeNodeNames(
	text: string,
	nodes: readonly NamedNode[],
	hintNodeIds?: readonly string[],
): TextSegment[] {
	if (!text || nodes.length === 0) {
		return text ? [{ kind: "text", text }] : [];
	}

	const hintSet = new Set(hintNodeIds ?? []);
	const byName = new Map<string, string>();
	for (const n of nodes) {
		const name = nodeDisplayName(n, nodes);
		if (!name) continue;
		const existing = byName.get(name);
		if (
			existing === undefined ||
			(hintSet.has(n.id) && !hintSet.has(existing))
		) {
			byName.set(name, n.id);
		}
	}

	const entries = [...byName.entries()].sort(
		(a, b) => b[0].length - a[0].length,
	);

	const segments: TextSegment[] = [];
	let cursor = 0;
	let plainStart = 0;

	while (cursor < text.length) {
		let matched: [string, string] | null = null;
		for (const entry of entries) {
			const [name] = entry;
			if (!text.startsWith(name, cursor)) continue;
			const before = cursor > 0 ? text[cursor - 1] : undefined;
			const after =
				cursor + name.length < text.length
					? text[cursor + name.length]
					: undefined;
			// Require non-word boundaries at ends that start/end with word chars so
			// short labels never match mid-word.
			if (isWordChar(name[0]) && isWordChar(before)) continue;
			if (isWordChar(name[name.length - 1]) && isWordChar(after)) continue;
			matched = entry;
			break;
		}
		if (matched) {
			if (cursor > plainStart) {
				segments.push({ kind: "text", text: text.slice(plainStart, cursor) });
			}
			segments.push({ kind: "node", nodeId: matched[1], text: matched[0] });
			cursor += matched[0].length;
			plainStart = cursor;
		} else {
			cursor += 1;
		}
	}

	if (plainStart < text.length) {
		segments.push({ kind: "text", text: text.slice(plainStart) });
	}
	return segments;
}

/**
 * Build the failure / validation banner layout:
 * - Pre-solve input checks (`isValidationError`): every check item is shown
 *   directly with its clickable node name, and no "Solver details" fold.
 * - Backend solve failures with structured `advice`: show all advice first,
 *   in full, and fold the raw solver `message` into "Solver details".
 * - Backend refusals (400/500/504) or failures without structured advice:
 *   show each line of the message directly so the banner is never empty.
 */
export function buildFailureBanner(solveResults: {
	message?: string;
	advice?: AdviceItem[];
	isValidationError?: boolean;
}): FailureBannerView {
	if (solveResults.isValidationError) {
		return {
			title: "Check inputs before solving",
			advice: solveResults.advice ?? [],
			details: null,
		};
	}

	const rawMessage = (solveResults.message ?? "").trim();
	const structuredAdvice = (solveResults.advice ?? []).filter(
		(a) => a.text && a.text.trim().length > 0,
	);

	if (structuredAdvice.length > 0) {
		const singleSame =
			structuredAdvice.length === 1 &&
			structuredAdvice[0].text.trim() === rawMessage;
		return {
			title: "Solver: Failed",
			advice: structuredAdvice,
			details: rawMessage && !singleSame ? rawMessage : null,
		};
	}

	if (!rawMessage) {
		return {
			title: "Solver: Failed",
			advice: [{ text: "Failed to converge." }],
			details: null,
		};
	}

	const lines = rawMessage
		.split("\n")
		.map((l) => l.trim())
		.filter(Boolean);
	return {
		title: "Solver: Failed",
		advice: lines.map((text) => ({ text })),
		details: null,
	};
}

/** A successful solve's message: what to show, and the route the solver took
 *  (it adds that in brackets when the usual way did not work). */
export function splitSuccessMessage(message: string): {
	text: string;
	how: string | null;
} {
	const at = message.indexOf(" [");
	if (at < 0) return { text: message, how: null };
	return {
		text: message.slice(0, at),
		how: message
			.slice(at + 2)
			.replace(/\]$/, "")
			.replace(/^./, (c) => c.toUpperCase()),
	};
}
