import axios from "axios";
import { Download, LineChart, Play, Redo2, Undo2, Zap } from "lucide-react";
import { useCallback, useEffect, useRef, useState } from "react";
import { ReactFlowProvider } from "reactflow";
import { isBackendReachable, solveNetwork } from "./api";
import ExamplePanel from "./components/ExamplePanel";
import ExamplesMenu from "./components/ExamplesMenu";
import Inspector from "./components/Inspector";
import NetworkCanvas from "./components/NetworkCanvas";
import Sidebar from "./components/Sidebar";
import SweepModal from "./components/SweepModal";
import useStore from "./store/useStore";
import { readAutosave, startAutosave } from "./utils/autosave";
import { historyKey, startHistory, useHistory } from "./utils/history";
import { solveErrorMessage } from "./utils/solveError";
import { startUnitPreferences } from "./utils/unitPreferences";
import { validateNetworkIssues } from "./utils/validation";

const App = () => {
	const reactFlowWrapper = useRef<HTMLDivElement>(null);
	const {
		nodes,
		edges,
		setSolveResults,
		isExporting,
		exportNetworkResults,
		refreshPreview,
		loadNotice,
		dismissLoadNotice,
		// When the canvas came back from the autosave (#596), so the restored
		// network is never mistaken for a fresh start. In the store: a Load or
		// a Clear replaces the restored canvas and resets it.
		restoredAt,
		setRestoredAt,
	} = useStore();
	const { canUndo, canRedo, undo, redo } = useHistory();
	const [isSolving, setIsSolving] = useState(false);
	const solvingRef = useRef(false);
	const [sweepOpen, setSweepOpen] = useState(false);

	// Restore the last session once, then keep it saved. Only into an empty
	// canvas: StrictMode runs this twice in development, and a restore must
	// never overwrite work.
	useEffect(() => {
		const stopUnits = startUnitPreferences(useStore);
		const store = useStore.getState();
		if (store.nodes.length === 0 && store.edges.length === 0) {
			const rec = readAutosave();
			if (rec) {
				store.loadNetwork(rec);
				const t = new Date(rec.savedAt);
				store.setRestoredAt(
					Number.isNaN(t.getTime())
						? "earlier"
						: t.toLocaleString([], {
								dateStyle: "short",
								timeStyle: "short",
							}),
				);
			}
		}
		const stopAutosave = startAutosave(useStore);
		// After the restore, which is not an edit to undo.
		const stopHistory = startHistory(useStore);
		return () => {
			stopHistory();
			stopUnits();
			stopAutosave();
		};
	}, []);

	// Ctrl/Cmd+Z undoes, with Shift (or Ctrl+Y) redoes.
	useEffect(() => {
		const onKeyDown = (e: KeyboardEvent) => {
			const step = e.defaultPrevented ? null : historyKey(e);
			if (step === null) return;
			e.preventDefault();
			// A focused number field shows its own text until it is left.
			(document.activeElement as HTMLElement | null)?.blur?.();
			useHistory.getState()[step]();
		};
		window.addEventListener("keydown", onKeyDown);
		return () => window.removeEventListener("keydown", onKeyDown);
	}, []);

	// Keep the geometry-inheritance preview (#559) fresh as the graph changes,
	// debounced so a drag or a burst of edits triggers one resolve, not many.
	// The preview is advisory: the Inspector reads it for inherited placeholders
	// and to flag unresolved geometry before Solve. nodes/edges are intentional
	// re-run triggers -- refreshPreview reads the current graph from the store via
	// get(), so biome cannot see that the effect depends on them.
	// biome-ignore lint/correctness/useExhaustiveDependencies: nodes/edges are intentional re-run triggers; refreshPreview reads the graph via store get()
	useEffect(() => {
		const t = setTimeout(() => {
			void refreshPreview();
		}, 300);
		return () => clearTimeout(t);
	}, [nodes, edges, refreshPreview]);

	const handleSolve = useCallback(async () => {
		if (solvingRef.current) return;
		const {
			nodes: currentNodes,
			edges: currentEdges,
			solverSettings: currentSettings,
		} = useStore.getState();
		if (currentNodes.length === 0) return;

		const issues = validateNetworkIssues(currentNodes);
		if (issues.length > 0) {
			setSolveResults({
				success: false,
				isValidationError: true,
				message: issues.map((i) => i.message).join("\n"),
				advice: issues.map((i) => ({
					text: i.message,
					node_ids: i.nodeId ? [i.nodeId] : [],
				})),
			});
			return;
		}

		solvingRef.current = true;
		setSolveResults(null);
		setIsSolving(true);
		try {
			const results = await solveNetwork({
				nodes: currentNodes,
				edges: currentEdges,
				solver_settings: currentSettings,
			});
			setSolveResults(results);
		} catch (err) {
			console.error("Solve failed:", err);
			// A request error may mean the backend is down rather than the solve
			// failing; a /health probe tells the two apart.
			const backendReachable = axios.isAxiosError(err)
				? await isBackendReachable()
				: true;
			setSolveResults({
				success: false,
				...solveErrorMessage(err, backendReachable),
			});
		} finally {
			solvingRef.current = false;
			setIsSolving(false);
		}
	}, [setSolveResults]);

	// Ctrl+Enter / Cmd+Enter solves the network from anywhere in the window
	// (NumericInput commits valid edits first and blocks invalid ones).
	useEffect(() => {
		const onKeyDown = (e: KeyboardEvent) => {
			if (e.defaultPrevented) return;
			if (!(e.ctrlKey || e.metaKey) || e.key !== "Enter") return;
			if (solvingRef.current || useStore.getState().nodes.length === 0) return;
			e.preventDefault();
			void handleSolve();
		};
		window.addEventListener("keydown", onKeyDown);
		return () => window.removeEventListener("keydown", onKeyDown);
	}, [handleSolve]);

	return (
		<div className="flex flex-col h-screen w-screen overflow-hidden text-slate-900">
			{/* Header */}
			<header className="shrink-0 relative h-14 border-b bg-white flex items-center justify-between px-6 shadow-sm z-10">
				<div className="flex items-center gap-2">
					<Zap className="text-orange-500 fill-orange-500" size={24} />
					<h1 className="text-xl font-bold tracking-tight">
						CombAero{" "}
						<span className="font-light text-slate-400">Network Designer</span>
					</h1>
				</div>

				<div className="flex items-center gap-3">
					<div className="flex items-center">
						<button
							type="button"
							onClick={undo}
							disabled={!canUndo}
							aria-label="Undo"
							title="Undo (Ctrl/Cmd+Z)"
							className="p-1.5 rounded-md hover:bg-slate-100 disabled:opacity-30 disabled:cursor-not-allowed"
						>
							<Undo2 size={16} />
						</button>
						<button
							type="button"
							onClick={redo}
							disabled={!canRedo}
							aria-label="Redo"
							title="Redo (Shift+Ctrl/Cmd+Z)"
							className="p-1.5 rounded-md hover:bg-slate-100 disabled:opacity-30 disabled:cursor-not-allowed"
						>
							<Redo2 size={16} />
						</button>
					</div>
					<ExamplesMenu />
					<button
						type="button"
						onClick={() => setSweepOpen(true)}
						disabled={nodes.length === 0}
						title="Solve the network over a range of one input"
						className="flex items-center gap-2 px-4 py-1.5 border rounded-md hover:bg-slate-50 transition-colors text-sm font-medium disabled:opacity-60 disabled:cursor-not-allowed"
					>
						<LineChart size={16} /> Sweep
					</button>
					<button
						type="button"
						onClick={exportNetworkResults}
						disabled={isExporting || nodes.length === 0}
						className="flex items-center gap-2 px-4 py-1.5 border rounded-md hover:bg-slate-50 transition-colors text-sm font-medium disabled:opacity-60 disabled:cursor-not-allowed min-w-[124px] justify-center"
					>
						{isExporting ? (
							<>
								<svg
									aria-label="Exporting"
									role="img"
									className="animate-spin text-slate-400"
									width={16}
									height={16}
									viewBox="0 0 24 24"
									fill="none"
									stroke="currentColor"
									strokeWidth={2.5}
								>
									<title>Exporting</title>
									<circle cx="12" cy="12" r="10" strokeOpacity={0.25} />
									<path d="M12 2a10 10 0 0 1 10 10" />
								</svg>
								Exporting…
							</>
						) : (
							<>
								<Download size={16} /> Export CSV
							</>
						)}
					</button>
					<button
						type="button"
						onClick={handleSolve}
						disabled={isSolving || nodes.length === 0}
						title="Solve network (Ctrl/Cmd+Enter)"
						className="flex items-center gap-2 px-6 py-1.5 bg-orange-500 text-white rounded-md hover:bg-orange-600 transition-colors shadow-sm text-sm font-bold disabled:opacity-60 disabled:cursor-not-allowed"
					>
						{isSolving ? (
							<>
								<svg
									aria-label="Solving"
									role="img"
									className="animate-spin"
									width={16}
									height={16}
									viewBox="0 0 24 24"
									fill="none"
									stroke="currentColor"
									strokeWidth={2.5}
								>
									<title>Solving</title>
									<circle cx="12" cy="12" r="10" strokeOpacity={0.25} />
									<path d="M12 2a10 10 0 0 1 10 10" />
								</svg>
								Solving…
							</>
						) : (
							<>
								<Play size={16} fill="white" /> Solve Network
							</>
						)}
					</button>
				</div>
			</header>

			{restoredAt && (
				<div className="flex items-center justify-between gap-4 px-6 py-1 bg-amber-50 border-b border-amber-200 text-xs text-amber-800">
					<span>
						Restored your last session (autosaved {restoredAt}). Use Clear in
						the sidebar to start empty.
					</span>
					<button
						type="button"
						onClick={() => setRestoredAt(null)}
						className="px-2 rounded hover:bg-amber-100"
						aria-label="Dismiss restore note"
					>
						×
					</button>
				</div>
			)}

			{loadNotice && (
				<div className="flex items-center justify-between gap-4 px-6 py-1 bg-amber-50 border-b border-amber-200 text-xs text-amber-800">
					<span>{loadNotice}</span>
					<button
						type="button"
						onClick={dismissLoadNotice}
						className="px-2 rounded hover:bg-amber-100"
						aria-label="Dismiss load note"
					>
						×
					</button>
				</div>
			)}

			<ExamplePanel />

			{/* Main Content */}
			<div className="flex flex-grow overflow-hidden" ref={reactFlowWrapper}>
				<Sidebar />
				<ReactFlowProvider>
					<NetworkCanvas />
				</ReactFlowProvider>
				<Inspector />
			</div>

			<SweepModal open={sweepOpen} onClose={() => setSweepOpen(false)} />

			{/* Footer / Status Bar */}
			<footer className="shrink-0 h-8 border-t bg-stone-100 flex items-center px-4 text-[10px] text-stone-500 uppercase tracking-widest font-bold">
				{isSolving
					? "Engine Solver Status: Running…"
					: isExporting
						? "Engine Solver Status: Exporting Data…"
						: "Engine Solver Status: Idle"}{" "}
				| Nodes: {nodes.length} | Elements: {edges.length}
			</footer>
		</div>
	);
};

export default App;
