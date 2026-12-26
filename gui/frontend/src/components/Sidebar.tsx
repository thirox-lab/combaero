import { Eraser, Save, Upload } from "lucide-react";
import type React from "react";
import { useEffect, useRef, useState } from "react";
import { checkContinuationAvailable } from "../api";
import useStore from "../store/useStore";
import { clearAutosave } from "../utils/autosave";
import {
	fromPa,
	PRESSURE_UNITS,
	type PressureUnit,
	toPa,
} from "../utils/pressure";
import { DiagnosticsPanel } from "./DiagnosticsPanel";
import NodeIcon from "./NodeIcon";
import NumericInput from "./NumericInput";

const Sidebar = () => {
	const fileInputRef = useRef<HTMLInputElement>(null);

	const {
		filename,
		setFilename,
		saveNetwork,
		loadNetwork,
		solverSettings,
		updateSolverSettings,
		unitPreferences,
		setRotSpeedUnit,
		setPressureUnit,
		nodes,
		edges,
		setNodes,
		solveResults,
		clearCanvas,
	} = useStore();

	// Clear (#596): empties the canvas and deletes the autosaved copy. Two
	// clicks instead of a browser confirm() dialog, which behaves differently
	// across browsers and blocks the page; the second click must come within
	// a few seconds.
	const [confirmClear, setConfirmClear] = useState(false);
	useEffect(() => {
		if (!confirmClear) return;
		const t = setTimeout(() => setConfirmClear(false), 4000);
		return () => clearTimeout(t);
	}, [confirmClear]);
	const onClear = () => {
		if (!confirmClear) {
			setConfirmClear(true);
			return;
		}
		setConfirmClear(false);
		clearCanvas();
		clearAutosave();
	};

	const [isContinuationAvailable, setIsContinuationAvailable] = useState(false);

	useEffect(() => {
		// Use dependencies to satisfy linter while ensuring re-check on change
		const _trigger = [solverSettings, solveResults];
		void _trigger;
		const check = async () => {
			try {
				const available = await checkContinuationAvailable();
				setIsContinuationAvailable(available);
			} catch (err) {
				console.error("Failed to check continuation availability:", err);
			}
		};
		check();
	}, [solverSettings, solveResults]);

	// True reset: clears explicit initial-guess overrides AND stored solve
	// results. The graph builder warm-starts from node.data.result whenever
	// initial_guess is empty, so clearing guesses alone would silently
	// RE-ENABLE result-based seeding instead of giving a cold start. After
	// this, the next solve behaves like a freshly built network.
	const resetGuessesAndResults = () => {
		let touched = 0;
		const next = nodes.map((n) => {
			const hasGuess =
				n.data?.initial_guess && Object.keys(n.data.initial_guess).length > 0;
			const hasResult = n.data?.result != null;
			if (hasGuess || hasResult) {
				touched += 1;
				const { initial_guess: _ig, result: _res, ...rest } = n.data;
				return { ...n, data: { ...rest, initial_guess: {} } };
			}
			return n;
		});
		if (touched === 0) return;
		setNodes(next);
	};

	const onSave = () => saveNetwork(filename.trim() || "network");

	const onDragStart = (event: React.DragEvent, nodeType: string) => {
		event.dataTransfer.setData("application/reactflow", nodeType);
		event.dataTransfer.effectAllowed = "move";
	};

	const handleBlur = () => {
		if (!filename.trim()) {
			setFilename("network");
		}
	};

	const handleFileChange = (event: React.ChangeEvent<HTMLInputElement>) => {
		const input = event.target;
		const file = input.files?.[0];
		// Reset so loading the same file twice in a row still triggers onChange.
		input.value = "";
		if (!file) return;
		const hasWork = nodes.length > 0 || edges.length > 0;
		if (hasWork && !window.confirm(`Replace the canvas with "${file.name}"?`)) {
			return;
		}
		const reader = new FileReader();
		reader.onload = (e) => {
			try {
				const json = JSON.parse(e.target?.result as string);
				loadNetwork(json, file.name);
			} catch (error) {
				console.error("Failed to parse network JSON:", error);
				alert("Invalid network file");
			}
		};
		reader.readAsText(file);
	};

	return (
		<aside className="w-64 border-r bg-white p-4 flex flex-col gap-4 overflow-y-auto">
			<div className="text-sm font-bold text-gray-500 uppercase tracking-wider">
				Project
			</div>

			<div className="flex gap-2">
				<button
					type="button"
					onClick={onSave}
					className="flex-1 flex items-center justify-center gap-2 p-2 border rounded hover:bg-stone-50 transition-colors text-sm bg-white"
				>
					<Save size={16} className="text-blue-600" />
					<span>Save</span>
				</button>
				<button
					type="button"
					onClick={() => fileInputRef.current?.click()}
					className="flex-1 flex items-center justify-center gap-2 p-2 border rounded hover:bg-stone-50 transition-colors text-sm bg-white"
				>
					<Upload size={16} className="text-emerald-600" />
					<span>Load</span>
				</button>
				<button
					type="button"
					onClick={onClear}
					title="Empty the canvas and delete the autosaved copy"
					className={`flex items-center justify-center gap-1 p-2 border rounded transition-colors text-sm ${
						confirmClear
							? "bg-red-600 text-white border-red-600 hover:bg-red-700"
							: "bg-white hover:bg-stone-50"
					}`}
				>
					<Eraser size={16} className={confirmClear ? "" : "text-red-600"} />
					{confirmClear && <span>Sure?</span>}
				</button>
				<input
					type="file"
					ref={fileInputRef}
					onChange={handleFileChange}
					className="hidden"
					accept=".json"
				/>
			</div>

			<div className="flex flex-col gap-1">
				<label className="text-[10px] font-bold text-gray-400 uppercase tracking-tighter">
					Filename
				</label>
				<div className="flex gap-1">
					<input
						type="text"
						value={filename}
						onChange={(e) => setFilename(e.target.value)}
						onBlur={handleBlur}
						className="p-1 border rounded text-xs w-full bg-white outline-none focus:ring-1 focus:ring-stone-200"
						placeholder="MyNetwork"
					/>
					<span className="text-gray-400 text-xs self-center">.json</span>
				</div>
			</div>

			<div className="mt-4 text-sm font-bold text-gray-500 uppercase tracking-wider">
				Nodes
			</div>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "mass_boundary")}
				title="Fixed mass flow rate, total temperature and composition (Pt is solved)"
				draggable
			>
				<NodeIcon type="mass_boundary" size={18} />
				<span>Mass Boundary</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "fuel_boundary")}
				title="The fuel flow that sets a combustor's exit Tt (solved)"
				draggable
			>
				<NodeIcon type="fuel_boundary" size={18} />
				<span>Fuel Boundary</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "plenum")}
				title="Zero-velocity reservoir (P = Pt); mixes inflows and splits outflows"
				draggable
			>
				<NodeIcon type="plenum" size={18} />
				<span>Plenum</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "pressure_boundary")}
				title="Fixed total pressure, total temperature and composition (flow is solved)"
				draggable
			>
				<NodeIcon type="pressure_boundary" size={18} />
				<span>Pressure Boundary</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "wall")}
				title="Closed dead end (m_dot = 0)"
				draggable
			>
				<NodeIcon type="wall" size={18} />
				<span>Wall</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "combustor")}
				title="Adiabatic combustion chamber (complete or partial equilibrium) with mixing"
				draggable
			>
				<NodeIcon type="combustor" size={18} />
				<span>Combustor</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "heat_source")}
				title="A heat source or sink on a plenum, momentum chamber or combustor: a set heat flow, a fraction of the sensible enthalpy, or a set outlet total temperature (the heat is then solved for). Wire it by one edge to the node it heats."
				draggable
			>
				<NodeIcon type="heat_source" size={18} />
				<span>Heat Source</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "momentum_chamber")}
				title="Finite-area flow chamber (Pt > P, Mach from area); accepts side streams on s"
				draggable
			>
				<NodeIcon type="momentum_chamber" size={18} />
				<span>Momentum Chamber</span>
			</button>

			<div className="mt-4 text-sm font-bold text-gray-500 uppercase tracking-wider">
				Elements
			</div>
			<div className="text-[9px] text-stone-400 flex gap-2">
				<span>
					<span className="font-bold text-blue-500">i</span> flow in
				</span>
				<span>
					<span className="font-bold text-green-500">o</span> flow out
				</span>
				<span>
					<span className="font-bold text-orange-400">q</span> thermal
				</span>
			</div>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "channel")}
				title="Pipe or duct with friction (Fanno/Darcy) and convective wall heat transfer"
				draggable
			>
				<NodeIcon type="channel" size={18} />
				<span>Channel</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "orifice")}
				title="Flow restriction with discharge-coefficient correlation (ISO 5167, Idelchik, M-S, Lichtarowicz, or fixed Cd)"
				draggable
			>
				<NodeIcon type="orifice" size={18} />
				<span>Orifice</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "compressor")}
				title="Fixed pressure ratio Pt_out / Pt_in, polytropic or isentropic efficiency"
				draggable
			>
				<NodeIcon type="compressor" size={18} />
				<span>Compressor</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "turbine")}
				title="Fixed pressure ratio Pt_in / Pt_out, polytropic or isentropic efficiency"
				draggable
			>
				<NodeIcon type="turbine" size={18} />
				<span>Turbine</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "impingement_array")}
				draggable
				title="Jet plate impinging on a target; spent air exits down the gap (Florschuetz 1981)"
			>
				<NodeIcon type="impingement_array" size={18} />
				<span>Impingement Array</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "effusion_plate")}
				draggable
				title="Plenum-fed effusion/film plate; owns its wall. Discharge into a momentum chamber (gas flow) or a plenum (imposed heat flux)."
			>
				<NodeIcon type="effusion_plate" size={18} />
				<span>Effusion Plate</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "film_cooling")}
				draggable
				title="Rows of film-cooling holes, coolant into the gas. Owns no wall: a thermal wall on the gas duct downstream names it as its film."
			>
				<NodeIcon type="film_cooling" size={18} />
				<span>Film Cooling Holes</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "slot_film")}
				draggable
				title="A 2-D film slot (a liner's cooling ring), coolant into the gas. Owns no wall: a thermal wall on the gas duct downstream names it as its film."
			>
				<NodeIcon type="slot_film" size={18} />
				<span>Film Slot</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "effusion_liner")}
				draggable
				title="Backside coolant duct whose wall bleeds through effusion holes into the gas. Ports: coolant in, coolant out, discharge (to a chamber's s handle)."
			>
				<NodeIcon type="effusion_liner" size={18} />
				<span>Effusion Liner</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "area_change")}
				title="Sudden (sharp) or gradual (conical) cross-section expansion or contraction"
				draggable
			>
				<NodeIcon type="area_change" size={18} />
				<span>Area Change</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "discrete_loss")}
				title="Lumped pressure drop: constant or temperature-ratio (Theta) fraction or Euler head loss"
				draggable
			>
				<NodeIcon type="discrete_loss" size={18} />
				<span>Discrete Loss</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "lossless_connection")}
				title="Zero-loss link (equal total pressure, no friction or heat transfer)"
				draggable
			>
				<NodeIcon type="lossless_connection" size={18} />
				<span>Lossless Connection</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "mpce_tee")}
				title="Three-port branching or merging tee (Mynard momentum CV, Constant K, or Ideal momentum)"
				draggable
			>
				<NodeIcon type="mpce_tee" size={18} />
				<span>Tee</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "flow_splitter")}
				title="One inlet to N outlets at given flow fractions; each outlet's valve drop is reported"
				draggable
			>
				<NodeIcon type="flow_splitter" size={18} />
				<span>Flow Splitter</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "ejector")}
				title="Critical-mode supersonic ejector (primary motive + secondary suction to mixed outlet)"
				draggable
			>
				<NodeIcon type="ejector" size={18} />
				<span>Ejector</span>
			</button>

			<button
				type="button"
				className="flex items-center gap-2 p-2 border rounded cursor-grab hover:bg-stone-50 transition-colors w-full text-left bg-white"
				onDragStart={(event) => onDragStart(event, "vortex")}
				title="Free or forced rotating-cavity vortex (radial pressure gradient from shaft speed)"
				draggable
			>
				<NodeIcon type="vortex" size={18} />
				<span>Vortex</span>
			</button>

			{/* Diagnostics divider */}
			<div className="text-[10px] font-bold text-stone-400 uppercase tracking-wider mt-2 mb-0.5">
				Diagnostics
			</div>
			<button
				type="button"
				className="flex items-center gap-2 p-2 border border-blue-200 rounded cursor-grab hover:bg-blue-50 transition-colors w-full text-left bg-white text-blue-700"
				onDragStart={(event) => onDragStart(event, "probe")}
				title="Display-only readout pinned to any node or thermal wall; does not affect the solve"
				draggable
			>
				<NodeIcon type="probe" size={18} />
				<span>Probe</span>
			</button>

			{/* Display field picker */}
			<div className="border-t border-stone-100 pt-3 mt-1">
				<DiagnosticsPanel />
			</div>

			<div className="mt-6 text-sm font-bold text-gray-500 uppercase tracking-wider">
				Solver Configuration
			</div>
			<div className="flex flex-col gap-4 mt-2 p-3 bg-stone-50 rounded border border-stone-200">
				<div className="flex flex-col gap-1">
					<label className="text-[10px] font-bold text-gray-400 uppercase">
						Global Regime
					</label>
					<select
						className="p-1 border rounded text-xs bg-white"
						value={solverSettings.global_regime}
						onChange={(e) =>
							updateSolverSettings({ global_regime: e.target.value as any })
						}
					>
						<option value="compressible">Compressible (Full)</option>
						<option value="incompressible">Incompressible (Fast)</option>
					</select>
				</div>
				<div className="flex flex-col gap-1">
					<label className="text-[10px] font-bold text-gray-400 uppercase">
						Incompressible Mach Limit
					</label>
					<NumericInput
						className="p-1 border rounded text-xs bg-white h-7 outline-none focus:ring-1 focus:ring-stone-200"
						value={solverSettings.incompressible_mach_limit ?? null}
						onChange={(val) =>
							updateSolverSettings({ incompressible_mach_limit: val })
						}
						onClear={() =>
							updateSolverSettings({ incompressible_mach_limit: null })
						}
						min={0}
						placeholder="0.2"
					/>
					<span className="text-[9px] text-stone-400">
						Flags elements running incompressible above this Mach (report only;
						~4% error on a channel at 0.2)
					</span>
				</div>
				<div className="flex flex-col gap-1">
					<label className="text-[10px] font-bold text-gray-400 uppercase">
						Init Strategy
					</label>
					<select
						className="p-1 border rounded text-xs bg-white"
						value={solverSettings.init_strategy}
						onChange={(e) =>
							updateSolverSettings({ init_strategy: e.target.value as any })
						}
					>
						<option value="default">Default Cold Start</option>
						<option value="analytical_pt_prop">Analytical (Pt Prop.)</option>
						<option value="outletref_warmstart">
							Incomp. Warmstart (Outlet-ref)
						</option>
						<option value="homotopy">Load-Stepping (Homotopy)</option>
						<option
							value="continuation"
							disabled={!isContinuationAvailable}
							title={
								!isContinuationAvailable
									? "Run a standard solve first to enable continuation"
									: ""
							}
						>
							Continuation {!isContinuationAvailable ? "(Locked)" : ""}
						</option>
					</select>
				</div>
				<div className="flex flex-col gap-1">
					<label className="text-[10px] font-bold text-gray-400 uppercase">
						Solver Method
					</label>
					<select
						className="p-1 border rounded text-xs bg-white"
						value={solverSettings.method}
						onChange={(e) => updateSolverSettings({ method: e.target.value })}
					>
						<option value="hybr">hybr (Powell)</option>
						<option value="lm">lm (Levenberg-M.)</option>
						<option value="krylov">krylov (Iterative)</option>
						<option value="broyden1">broyden1 (Quasi-N.)</option>
						<option value="broyden2">broyden2 (Quasi-N.)</option>
						<option value="anderson">anderson</option>
						<option value="linearmixing">linearmixing</option>
						<option value="diagbroyden">diagbroyden</option>
						<option value="excitingmixing">excitingmixing</option>
						<option value="df-sane">df-sane</option>
					</select>
				</div>
				<div className="flex flex-col gap-1">
					<label className="text-[10px] font-bold text-gray-400 uppercase">
						Max Solver Time (s)
					</label>
					<NumericInput
						className="p-1 border rounded text-xs bg-white h-7 outline-none focus:ring-1 focus:ring-stone-200"
						value={solverSettings.timeout}
						onChange={(val) => updateSolverSettings({ timeout: val })}
						onClear={() => updateSolverSettings({ timeout: null })}
						min={0}
						placeholder="No limit"
					/>
					<span className="text-[9px] text-stone-400">
						The solve, its retries and the last homotopy retry all run within
						this. A network that cannot be solved reports after it runs out.
					</span>
				</div>

				<div className="flex flex-col gap-1">
					<label className="flex items-center gap-2 text-xs text-gray-600 cursor-pointer select-none">
						<input
							type="checkbox"
							checked={solverSettings.stall_handover ?? true}
							onChange={(e) =>
								updateSolverSettings({ stall_handover: e.target.checked })
							}
							className="rounded"
						/>
						Stall handover
					</label>
					<span className="text-[9px] text-stone-400">
						A cold attempt that stalls far from the root hands the rest of its
						time to the next retry. Off: every attempt runs to its share of the
						time.
					</span>
				</div>

				<div className="border-t border-stone-200 pt-2 flex flex-col gap-2">
					<button
						type="button"
						onClick={resetGuessesAndResults}
						className="w-full text-[10px] font-bold uppercase tracking-wider bg-white hover:bg-amber-50 text-amber-700 border border-amber-200 rounded px-2 py-1.5 transition-colors"
						title="Clear initial-guess overrides AND stored solve results on every node; the next solve starts cold, like a freshly built network"
					>
						Reset Guesses & Results
					</button>

					{solveResults && (solveResults as any).isTopologyMismatch && (
						<button
							type="button"
							onClick={() => updateSolverSettings({ init_strategy: "default" })}
							className="w-full text-[10px] font-bold uppercase tracking-wider bg-red-50 hover:bg-red-100 text-red-700 border border-red-200 rounded px-2 py-1.5 transition-colors"
						>
							Reset Solver (Cold Start)
						</button>
					)}
				</div>
			</div>

			<div className="mt-6 text-sm font-bold text-gray-500 uppercase tracking-wider">
				Global Settings
			</div>
			<div className="flex flex-col gap-4 mt-2 p-3 bg-stone-50 rounded border border-stone-200">
				<div className="flex flex-col gap-1">
					<label className="text-[10px] font-bold text-gray-400 uppercase">
						Shaft Speed
					</label>
					<div className="flex flex-wrap items-center gap-1 w-full">
						<NumericInput
							className="p-1 border rounded text-xs bg-white h-7 outline-none focus:ring-1 focus:ring-stone-200 flex-1 min-w-0"
							value={
								solverSettings.shaft_speed_rpm != null
									? solverSettings.shaft_speed_rpm *
										(unitPreferences.rotSpeed === "Hz" ? 1 / 60 : 1)
									: null
							}
							onChange={(val) =>
								updateSolverSettings({
									shaft_speed_rpm:
										val * (unitPreferences.rotSpeed === "Hz" ? 60 : 1),
								})
							}
							onClear={() => updateSolverSettings({ shaft_speed_rpm: null })}
							min={0}
							placeholder="None"
						/>
						<select
							value={unitPreferences.rotSpeed}
							onChange={(e) => setRotSpeedUnit(e.target.value as "rpm" | "Hz")}
							className="w-12 h-7 border rounded text-[9px] bg-white outline-none shrink-0"
						>
							<option value="rpm">rpm</option>
							<option value="Hz">Hz</option>
						</select>
					</div>
				</div>
				<div className="flex flex-col gap-1">
					<label className="text-[10px] font-bold text-gray-400 uppercase">
						Nu Multiplier
					</label>
					<NumericInput
						className="p-1 border rounded text-xs bg-white h-7 outline-none focus:ring-1 focus:ring-stone-200"
						value={solverSettings.Nu_multiplier ?? null}
						onChange={(val) => updateSolverSettings({ Nu_multiplier: val })}
						onClear={() => updateSolverSettings({ Nu_multiplier: null })}
						min={0}
						placeholder="1.0"
					/>
					<span className="text-[9px] text-stone-400">
						Scales heat transfer on all elements multiplicatively
					</span>
				</div>
				<div className="flex flex-col gap-1">
					<label className="text-[10px] font-bold text-gray-400 uppercase">
						f Multiplier
					</label>
					<NumericInput
						className="p-1 border rounded text-xs bg-white h-7 outline-none focus:ring-1 focus:ring-stone-200"
						value={solverSettings.f_multiplier ?? null}
						onChange={(val) => updateSolverSettings({ f_multiplier: val })}
						onClear={() => updateSolverSettings({ f_multiplier: null })}
						min={0}
						placeholder="1.0"
					/>
					<span className="text-[9px] text-stone-400">
						Scales friction factor on all elements multiplicatively
					</span>
				</div>
				<div className="border-t border-stone-200 my-1" />
				<div className="flex flex-col gap-1">
					<label className="text-[10px] font-bold text-gray-400 uppercase">
						Ambient Temperature
					</label>
					<div className="flex flex-wrap items-center gap-1 w-full">
						<NumericInput
							className="p-1 border rounded text-xs bg-white h-7 outline-none focus:ring-1 focus:ring-stone-200 flex-1 min-w-0"
							value={solverSettings.ambient_T ?? null}
							onChange={(val) => updateSolverSettings({ ambient_T: val })}
							onClear={() => updateSolverSettings({ ambient_T: null })}
							placeholder="288.15"
						/>
						<span className="text-[10px] text-stone-400 w-10 text-right shrink-0">
							K
						</span>
					</div>
				</div>
				<div className="flex flex-col gap-1">
					<label className="text-[10px] font-bold text-gray-400 uppercase">
						Ambient Pressure
					</label>
					<div className="flex flex-wrap items-center gap-1 w-full">
						<NumericInput
							className="p-1 border rounded text-xs bg-white h-7 outline-none focus:ring-1 focus:ring-stone-200 flex-1 min-w-0"
							value={
								solverSettings.ambient_P != null
									? fromPa(solverSettings.ambient_P, unitPreferences.pressure)
									: null
							}
							onChange={(val) =>
								updateSolverSettings({
									ambient_P: toPa(val, unitPreferences.pressure),
								})
							}
							onClear={() => updateSolverSettings({ ambient_P: null })}
							placeholder={`${fromPa(101325, unitPreferences.pressure)}`}
						/>
						<select
							value={unitPreferences.pressure}
							onChange={(e) => setPressureUnit(e.target.value as PressureUnit)}
							aria-label="Pressure unit, everywhere"
							title="The pressure unit of the whole interface"
							className="w-12 h-7 border rounded text-[9px] bg-white outline-none shrink-0"
						>
							{PRESSURE_UNITS.map((u) => (
								<option key={u} value={u}>
									{u}
								</option>
							))}
						</select>
					</div>
				</div>
				<div className="flex flex-col gap-1">
					<label className="text-[10px] font-bold text-gray-400 uppercase">
						Ambient Rel. Humidity
					</label>
					<div className="flex flex-wrap items-center gap-1 w-full">
						<NumericInput
							className="p-1 border rounded text-xs bg-white h-7 outline-none focus:ring-1 focus:ring-stone-200 flex-1 min-w-0"
							value={solverSettings.ambient_RH ?? null}
							onChange={(val) => updateSolverSettings({ ambient_RH: val })}
							onClear={() => updateSolverSettings({ ambient_RH: null })}
							min={0}
							max={1}
							placeholder="0.6"
						/>
						<span className="text-[10px] text-stone-400 w-10 text-right shrink-0">
							0–1
						</span>
					</div>
				</div>
			</div>
		</aside>
	);
};

export default Sidebar;
