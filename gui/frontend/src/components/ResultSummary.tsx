import { useQuantityMeta } from "../hooks/useQuantityMeta";
import { summaryKeys } from "../utils/cardRows";
import {
	resolveKey,
	unacceptedNote,
	unacceptedResult,
} from "../utils/diagnostics";
import { withPortArm } from "../utils/portArms";

const MAX_ROWS = 6;

/** The main results of the selected item, at the top of the Inspector; the
 *  Live Telemetry below the inputs has every selected field. */
const ResultSummary = ({
	kind,
	data,
	solveResults,
}: {
	kind: string | undefined;
	data: any;
	solveResults: any;
}) => {
	const quantityMeta = useQuantityMeta();
	const result = data?.result;
	const rows = summaryKeys(kind)
		.map((key) => ({ key, value: resolveKey(result, key) }))
		.filter((r): r is { key: string; value: number } => r.value !== undefined)
		.slice(0, MAX_ROWS);
	if (rows.length === 0) return null;
	const why = unacceptedResult(result, solveResults);
	return (
		<section
			aria-label="Result summary"
			className={`mb-2 rounded border px-3 py-2 ${
				why ? "border-red-200 bg-red-50" : "border-green-200 bg-green-50/60"
			}`}
		>
			{why && (
				<p className="mb-1 text-[10px] text-red-600">{unacceptedNote(why)}</p>
			)}
			<dl className="grid grid-cols-2 gap-x-3 gap-y-1.5">
				{rows.map(({ key, value }) => {
					const meta = quantityMeta(key);
					return (
						<div key={key} title={key}>
							<dt className="text-[9px] font-bold text-stone-500">
								{withPortArm(meta.cardLabel ?? meta.label, key, kind, data)}
							</dt>
							<dd className="font-mono text-sm font-bold whitespace-nowrap">
								{meta.format(value)}{" "}
								<span className="text-[9px] font-normal text-stone-500">
									{meta.unit === "—" ? "" : meta.unit}
								</span>
							</dd>
						</div>
					);
				})}
			</dl>
		</section>
	);
};

export default ResultSummary;
