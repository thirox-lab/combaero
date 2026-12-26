import axios from "axios";
import { Download, X } from "lucide-react";
import { useMemo, useRef, useState } from "react";
import { type SolveResponse, solveNetwork } from "../api";
import { useQuantityMeta } from "../hooks/useQuantityMeta";
import useStore from "../store/useStore";
import { fromPa, toPa } from "../utils/pressure";
import { formatGeneric, inputUnit } from "../utils/quantities";
import { solveErrorMessage } from "../utils/solveError";
import {
	MAX_POINTS,
	runSweep,
	type SweepPoint,
	sweepCsv,
	sweepItems,
	sweepOutputs,
	sweepSeries,
	sweepValues,
} from "../utils/sweep";
import NumericInput from "./NumericInput";
import SweepChart from "./SweepChart";

const INPUT = "p-1.5 border rounded text-sm bg-white min-w-0 w-full";
const LABEL = "flex flex-col gap-1 text-xs font-medium text-stone-600 min-w-0";

/** What a finished or running sweep was of; the form may have moved on. */
interface Run {
	itemId: string;
	field: string;
	total: number;
	points: SweepPoint[];
	items: ReturnType<typeof sweepItems>;
}

/** Sweep one input of the network and plot any output (utils/sweep.ts). It
 *  stays mounted while closed, so its last sweep is still there. */
const SweepModal = ({
	open,
	onClose,
}: {
	open: boolean;
	onClose: () => void;
}) => {
	const { nodes, edges, unitPreferences } = useStore();
	const quantityMeta = useQuantityMeta();
	const pUnit = unitPreferences.pressure;
	const items = useMemo(() => sweepItems(nodes, edges), [nodes, edges]);
	const inputs = items.filter((i) => i.fields.length > 0);

	const [itemId, setItemId] = useState<string | null>(null);
	const [field, setField] = useState<string | null>(null);
	const [range, setRange] = useState<{ from?: number; to?: number }>({});
	const [steps, setSteps] = useState(11);
	const [run, setRun] = useState<Run | null>(null);
	const [running, setRunning] = useState(false);
	const [error, setError] = useState<string | null>(null);
	const [outItem, setOutItem] = useState<string | null>(null);
	const [outKey, setOutKey] = useState<string | null>(null);
	const abort = useRef<AbortController | null>(null);

	if (!open) return null;

	const selected =
		nodes.find((n) => n.selected) ?? edges.find((e) => e.selected);
	const item =
		inputs.find((i) => i.id === itemId) ??
		inputs.find((i) => i.id === selected?.id) ??
		inputs[0];
	const now = item?.fields.find((f) => f.key === field) ?? item?.fields[0];
	const isPressure = (key: string) => inputUnit(key) === "Pa";
	const shown = (key: string, v: number) =>
		isPressure(key) ? fromPa(v, pUnit) : v;
	const stored = (key: string, v: number) =>
		isPressure(key) ? toPa(v, pUnit) : v;
	const unitOf = (key: string) => {
		const u = isPressure(key) ? pUnit : inputUnit(key);
		return u && u !== "-" ? ` [${u}]` : "";
	};
	// Until typed: from the value now to a fifth above it.
	const from = range.from ?? now?.value ?? 0;
	const to = range.to ?? (now ? now.value * 1.2 || 1 : 1);

	const start = async () => {
		if (!item || !now) return;
		const controller = new AbortController();
		abort.current = controller;
		const next: Run = {
			itemId: item.id,
			field: now.key,
			total: steps,
			points: [],
			items,
		};
		setRun(next);
		setError(null);
		setRunning(true);
		const solve = async (
			graph: Parameters<typeof solveNetwork>[0],
		): Promise<SolveResponse> => {
			try {
				return await solveNetwork(graph, {
					remember: false,
					signal: controller.signal,
				});
			} catch (e) {
				// The backend answered with a refusal: this point's outcome. No
				// answer at all ends the sweep.
				if (!axios.isAxiosError(e) || !e.response) throw e;
				return {
					success: false,
					node_results: {},
					...solveErrorMessage(e, true),
				} as SolveResponse;
			}
		};
		try {
			await runSweep({
				nodes,
				edges,
				solverSettings: useStore.getState().solverSettings,
				itemId: item.id,
				field: now.key,
				values: sweepValues(from, to, steps),
				solve,
				onPoint: (p) =>
					setRun((r) => (r ? { ...r, points: [...r.points, p] } : r)),
				stopped: () => controller.signal.aborted,
			});
		} catch (e) {
			if (!controller.signal.aborted)
				setError(solveErrorMessage(e, false).message);
		} finally {
			setRunning(false);
		}
	};

	const points = run?.points ?? [];
	const outputs = (run?.items ?? []).filter(
		(i) => sweepOutputs(points, i.id).length > 0,
	);
	const out =
		outputs.find((i) => i.id === outItem) ??
		outputs.find((i) => sweepOutputs(points, i.id).includes("m_dot")) ??
		outputs[0];
	const keys = out ? sweepOutputs(points, out.id) : [];
	const key =
		outKey && keys.includes(outKey)
			? outKey
			: keys.includes("m_dot")
				? "m_dot"
				: keys[0];
	const meta = key ? quantityMeta(key) : null;
	const metaUnit = meta && meta.unit !== "—" ? ` [${meta.unit}]` : "";
	const series =
		out && key
			? sweepSeries(points, out.id, key).map((p) => ({
					x: shown(run?.field ?? "", p.x),
					y: p.y,
				}))
			: [];
	// The axis in the unit shown: a pressure is stored in Pa.
	const isP = meta !== null && ["bar", "kPa", "MPa", "Pa"].includes(meta.unit);
	const plotted = series.map((p) => ({
		x: p.x,
		y: p.y === null ? null : isP ? fromPa(p.y, pUnit) : p.y,
	}));
	const failed = points.filter((p) => !p.results.success);
	const runItem = run?.items.find((i) => i.id === run.itemId);
	const xLabel = run ? `${runItem?.name} ${run.field}${unitOf(run.field)}` : "";

	const download = () => {
		if (!run) return;
		const blob = new Blob(
			[sweepCsv(run.points, run.items, run.itemId, run.field)],
			{ type: "text/csv" },
		);
		const url = URL.createObjectURL(blob);
		const a = document.createElement("a");
		a.href = url;
		a.download = `sweep-${run.field}.csv`;
		a.click();
		URL.revokeObjectURL(url);
	};

	return (
		<div className="fixed inset-0 z-[200] flex items-center justify-center bg-black/40">
			<div
				role="dialog"
				aria-modal="true"
				aria-label="Sweep an input"
				className="bg-white rounded-lg shadow-xl border border-gray-200 p-4 w-[720px] max-w-[95vw] max-h-[92vh] overflow-y-auto flex flex-col gap-3"
				onKeyDown={(e) => e.key === "Escape" && onClose()}
			>
				<div className="flex items-center justify-between">
					<h2 className="font-semibold text-sm text-gray-700">
						Sweep an input
					</h2>
					<button
						type="button"
						onClick={onClose}
						className="hover:bg-gray-100 p-1 rounded-full"
						aria-label="Close"
					>
						<X size={16} />
					</button>
				</div>

				{!item || !now ? (
					<p className="text-sm text-stone-500">
						Draw a network first: there is no input to sweep.
					</p>
				) : (
					<div className="grid grid-cols-2 sm:grid-cols-[2fr_1.5fr_1fr_1fr_0.7fr] gap-2 items-end">
						<label className={LABEL}>
							Item
							<select
								className={INPUT}
								value={item.id}
								onChange={(e) => {
									setItemId(e.target.value);
									setRange({});
								}}
							>
								{inputs.map((i) => (
									<option key={i.id} value={i.id}>
										{i.name}
									</option>
								))}
							</select>
						</label>
						<label className={LABEL}>
							Input
							<select
								className={INPUT}
								value={now.key}
								onChange={(e) => {
									setField(e.target.value);
									setRange({});
								}}
							>
								{item.fields.map((f) => (
									<option key={f.key} value={f.key}>
										{f.key.replace(/_/g, " ")}
										{unitOf(f.key)}
									</option>
								))}
							</select>
						</label>
						<div className={LABEL}>
							<label htmlFor="sweep_from">From</label>
							<NumericInput
								id="sweep_from"
								className={INPUT}
								value={shown(now.key, from)}
								onChange={(v) =>
									setRange((r) => ({ ...r, from: stored(now.key, v) }))
								}
							/>
						</div>
						<div className={LABEL}>
							<label htmlFor="sweep_to">To</label>
							<NumericInput
								id="sweep_to"
								className={INPUT}
								value={shown(now.key, to)}
								format={(v) => String(Number(v.toPrecision(8)))}
								onChange={(v) =>
									setRange((r) => ({ ...r, to: stored(now.key, v) }))
								}
							/>
						</div>
						<div className={LABEL}>
							<label htmlFor="sweep_steps">Points</label>
							<NumericInput
								id="sweep_steps"
								className={INPUT}
								value={steps}
								min={2}
								max={MAX_POINTS}
								onChange={(v) => setSteps(Math.round(v))}
							/>
						</div>
					</div>
				)}

				{item && now && (
					<div className="flex items-center gap-3">
						<button
							type="button"
							onClick={running ? () => abort.current?.abort() : start}
							disabled={!running && from === to}
							className="px-4 py-1.5 rounded-md bg-orange-600 text-white text-sm font-bold hover:bg-orange-700 disabled:opacity-60"
						>
							{running ? "Stop" : "Run sweep"}
						</button>
						<span role="status" className="text-xs text-stone-600">
							{run &&
								`${points.length} of ${run.total} points${
									failed.length > 0 ? `, ${failed.length} not solved` : ""
								}`}
						</span>
					</div>
				)}
				{error && <p className="text-xs text-red-600">{error}</p>}

				{out && key && meta && (
					<>
						<div className="flex flex-wrap items-end gap-2 border-t pt-3">
							<label className={`${LABEL} flex-1`}>
								Show
								<select
									className={INPUT}
									value={out.id}
									onChange={(e) => setOutItem(e.target.value)}
								>
									{outputs.map((i) => (
										<option key={i.id} value={i.id}>
											{i.name}
										</option>
									))}
								</select>
							</label>
							<label className={`${LABEL} flex-1`}>
								Result
								<select
									className={INPUT}
									value={key}
									onChange={(e) => setOutKey(e.target.value)}
								>
									{keys.map((k) => (
										<option key={k} value={k}>
											{quantityMeta(k).label} ({k.replace("state.", "")})
										</option>
									))}
								</select>
							</label>
							<button
								type="button"
								onClick={download}
								title="Every result of every item, one row per point, in SI units"
								className="flex items-center gap-2 px-3 py-1.5 border rounded-md text-sm hover:bg-slate-50"
							>
								<Download size={14} /> CSV
							</button>
						</div>
						<h3 className="text-xs font-bold text-stone-700">
							{out.name}: {meta.label}
							{metaUnit}
						</h3>
						<SweepChart
							points={plotted}
							xLabel={xLabel}
							yLabel={`${meta.label}${metaUnit}`}
							formatX={(v) => `${run?.field} ${formatGeneric(v)}`}
							formatY={(v) =>
								`${meta.format(isP ? toPa(v, pUnit) : v)} ${metaUnit.slice(2, -1)}`
							}
						/>
						<div className="max-h-40 overflow-y-auto border-t">
							<table className="w-full text-xs font-mono">
								<thead className="sticky top-0 bg-white text-stone-500">
									<tr>
										<th className="py-1 text-left font-semibold">{xLabel}</th>
										<th className="py-1 text-right font-semibold">
											{meta.label}
											{metaUnit}
										</th>
									</tr>
								</thead>
								<tbody>
									{series.map((p, i) => (
										<tr key={p.x} className="border-t border-stone-100">
											<td className="py-0.5">{formatGeneric(p.x)}</td>
											<td className="py-0.5 text-right">
												{p.y === null ? (
													<span
														className="text-red-600"
														title={points[i].results.message}
													>
														not solved
													</span>
												) : (
													meta.format(p.y)
												)}
											</td>
										</tr>
									))}
								</tbody>
							</table>
						</div>
					</>
				)}
				{!running && points.length > 0 && failed.length === points.length && (
					<p className="text-xs text-red-600">{failed[0].results.message}</p>
				)}
			</div>
		</div>
	);
};

export default SweepModal;
