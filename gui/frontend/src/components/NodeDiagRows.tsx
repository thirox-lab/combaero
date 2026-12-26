/**
 * Shared micro-component for node cards.
 *
 * Renders up to `maxRows` diagnostic values from a solve result: the card
 * rows of this kind (utils/cardRows.ts), which are the curated per-kind
 * default unless the user pinned others in the Live Telemetry (#775). Only
 * keys that resolve to a finite number in this result are shown, so a row a
 * variant does not carry is skipped and the next one takes its place.
 */

import { useMemo } from "react";
import { useQuantityMeta } from "../hooks/useQuantityMeta";
import useStore from "../store/useStore";
import { type CardKind, cardRowKeys } from "../utils/cardRows";
import {
	cardStatusLabel,
	cardStatusTitle,
	isCardFailed,
} from "../utils/cardStatus";
import { resolveKey } from "../utils/diagnostics";

export function CardStatusTag({ result }: { result: unknown }) {
	const label = cardStatusLabel(result);
	if (!label) return null;
	return (
		<span
			className="text-[8px] font-sans font-bold uppercase text-red-600 mr-1"
			title={cardStatusTitle(result)}
		>
			[{label}]
		</span>
	);
}

interface Props {
	kind: CardKind;
	result: unknown;
	maxRows?: number;
}

export function NodeDiagRows({ kind, result, maxRows = 3 }: Props) {
	const cardRows = useStore((s) => s.cardRows);
	const failed = isCardFailed(result);
	const quantityMeta = useQuantityMeta();

	const rows = useMemo(() => {
		if (!result) return [];
		return cardRowKeys(kind, cardRows)
			.map((key) => {
				const val = resolveKey(result, key);
				if (val === undefined) return null;
				const meta = quantityMeta(key);
				return {
					key,
					label: meta.cardLabel ?? meta.label,
					formatted: meta.format(val),
					unit: meta.unit === "—" ? "" : meta.unit,
				};
			})
			.filter(Boolean)
			.slice(0, maxRows) as {
			key: string;
			label: string;
			formatted: string;
			unit: string;
		}[];
	}, [kind, result, cardRows, maxRows, quantityMeta]);

	if (rows.length === 0) {
		return failed ? (
			<div className="text-[9px] leading-none">
				<CardStatusTag result={result} />
			</div>
		) : null;
	}

	return (
		<>
			{rows.map((row, i) => (
				<div
					key={row.key}
					className={`text-[9px] font-mono whitespace-nowrap truncate max-w-full ${
						failed ? "text-red-600/90" : "text-gray-500"
					}`}
				>
					{i === 0 && <CardStatusTag result={result} />}
					{row.label}: {row.formatted}{" "}
					<span className={failed ? "text-red-400" : "text-gray-400"}>
						{row.unit}
					</span>
				</div>
			))}
		</>
	);
}
