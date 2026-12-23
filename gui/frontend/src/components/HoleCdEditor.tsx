import type React from "react";
import {
	autoInletCrossflow,
	correlationLabel,
	exitCrossflowLabel,
	fixedCdDefault,
	HOLE_CD_RULES,
	inclinationLabel,
	inletCrossflowLabel,
	resolvedCorrelation,
	resolvedExitCrossflow,
	showsFarEdge,
	showsSupplyRecovery,
	withCorrelation,
	withInletCrossflow,
} from "../utils/holeCd";
import type {
	HoleCdCorrelation,
	HoleCdData,
	HoleCdExitCrossflow,
	HoleCdFarEdge,
	HoleCdInclination,
	HoleCdInletCrossflow,
	HoleCdNodeType,
} from "./flowTypes";
import NumericInput from "./NumericInput";

// A hole node's discharge coefficient (#1098): the node's `hole_cd`, the
// library's HoleCd, edited as one section. Each select offers only what this
// node type builds (utils/holeCd.ts), and its "auto" names what it is here.

interface HoleCdEditorProps {
	id: string;
	type: HoleCdNodeType;
	value: HoleCdData | null | undefined;
	onChange: (next: HoleCdData) => void;
	// The node fields "auto" inclination reads.
	geom?: { hole_type?: string; angle_deg?: number };
	// Shown under the exit-crossflow select while Rowbury et al. is chosen:
	// the term's geometry, which is the node's (region, orientation).
	rowburyFields?: React.ReactNode;
}

const labelCls = "text-xs font-bold text-gray-500 uppercase";
const selectCls = "p-2 border rounded bg-white text-xs border-stone-200";

// The user's last fixed Cd per editor (per node), so fixed -> another
// correlation -> fixed restores it. UI state for this session only: the file
// carries the Cd with 'fixed' alone, as HoleCd does.
const rememberedCd = new Map<string, number>();

const HoleCdEditor: React.FC<HoleCdEditorProps> = ({
	id,
	type,
	value,
	onChange,
	geom = {},
	rowburyFields,
}) => {
	const hc: HoleCdData = value ?? {};
	const rules = HOLE_CD_RULES[type];
	const correlation = resolvedCorrelation(type, hc);
	const set = (patch: Partial<HoleCdData>) => onChange({ ...hc, ...patch });
	const showInclination =
		rules.inclination.length > 0 && correlation === "IdelchikThick";
	const inlet = hc.inlet_crossflow ?? "auto";
	// The liner's duct-fed panels need McGreehan-Schotsch's crossflow term;
	// another correlation is refused unless the duct is taken as a plenum.
	const ductRefused =
		rules.inletCrossflow.length > 0 &&
		correlation !== "McGreehanSchotsch" &&
		(inlet === "mcgreehan_schotsch" ||
			(inlet === "auto" && autoInletCrossflow(type) === "mcgreehan_schotsch"));
	return (
		<div className="flex flex-col gap-2 rounded border border-stone-200 p-2">
			<span className="text-xs font-bold uppercase text-gray-500">Hole Cd</span>
			<div className="flex flex-col gap-1">
				<label htmlFor={`${id}_correlation`} className={labelCls}>
					Discharge Model
				</label>
				<select
					id={`${id}_correlation`}
					className={selectCls}
					value={hc.correlation ?? ""}
					onChange={(e) => {
						if (correlation === "fixed" && hc.Cd != null)
							rememberedCd.set(id, hc.Cd);
						onChange(
							withCorrelation(
								type,
								hc,
								(e.target.value || null) as HoleCdCorrelation | null,
								rememberedCd.get(id),
							),
						);
					}}
				>
					<option value="">
						{`Default: ${correlationLabel(type, rules.defaultCorrelation)}`}
					</option>
					{rules.correlations.map((c) => (
						<option key={c} value={c}>
							{correlationLabel(type, c)}
						</option>
					))}
				</select>
			</div>
			{correlation === "fixed" && (
				<div className="flex flex-col gap-1">
					<label htmlFor={`${id}_Cd`} className={labelCls}>
						Fixed Cd Value
					</label>
					<NumericInput
						id={`${id}_Cd`}
						value={hc.Cd ?? null}
						onChange={(val) => set({ Cd: val })}
						onClear={() => set({ Cd: null })}
						className="p-1.5 h-8 text-sm border rounded bg-white"
						placeholder={
							fixedCdDefault(type) != null
								? `${fixedCdDefault(type)} (default)`
								: "required"
						}
						min={0}
					/>
					{hc.Cd == null && fixedCdDefault(type) == null && (
						<p className="text-[9px] text-amber-700">
							No Cd: a fixed discharge coefficient needs a value; the solver
							refuses it without one.
						</p>
					)}
				</div>
			)}
			{correlation === "fixed" && type === "orifice" && (
				<div className="flex flex-col gap-1">
					<label htmlFor={`${id}_Cd_reverse`} className={labelCls}>
						Fixed Cd, Reversed Flow
					</label>
					<NumericInput
						id={`${id}_Cd_reverse`}
						value={hc.Cd_reverse ?? null}
						onChange={(val) => set({ Cd_reverse: val })}
						onClear={() => set({ Cd_reverse: null })}
						className="p-1.5 h-8 text-sm border rounded bg-white"
						placeholder="same as forward"
						min={0}
					/>
				</div>
			)}
			{showsFarEdge(type, hc) && (
				<div className="flex flex-col gap-1">
					<label htmlFor={`${id}_far_edge`} className={labelCls}>
						Outlet Edge (Reversed Inlet)
					</label>
					<select
						id={`${id}_far_edge`}
						className={selectCls}
						value={hc.far_edge ?? "sharp"}
						onChange={(e) => set({ far_edge: e.target.value as HoleCdFarEdge })}
					>
						<option value="sharp">Sharp</option>
						<option value="same">Same as inlet</option>
					</select>
				</div>
			)}
			{showInclination && (
				<div className="flex flex-col gap-1">
					<label htmlFor={`${id}_inclination`} className={labelCls}>
						Hole Angle Term
					</label>
					<select
						id={`${id}_inclination`}
						className={selectCls}
						value={hc.inclination ?? "auto"}
						onChange={(e) =>
							set({ inclination: e.target.value as HoleCdInclination })
						}
					>
						{rules.inclination.map((v) => (
							<option key={v} value={v}>
								{inclinationLabel(v, type, hc, geom)}
							</option>
						))}
					</select>
				</div>
			)}
			{rules.inletCrossflow.length > 0 && (
				<div className="flex flex-col gap-1">
					<label htmlFor={`${id}_inlet_crossflow`} className={labelCls}>
						Supply Crossflow
					</label>
					<select
						id={`${id}_inlet_crossflow`}
						className={selectCls}
						value={inlet}
						onChange={(e) =>
							onChange(
								withInletCrossflow(hc, e.target.value as HoleCdInletCrossflow),
							)
						}
					>
						{rules.inletCrossflow.map((v) => (
							<option
								key={v}
								value={v}
								disabled={
									v === "mcgreehan_schotsch" &&
									correlation !== "McGreehanSchotsch"
								}
							>
								{inletCrossflowLabel(v, type)}
							</option>
						))}
					</select>
					{ductRefused && (
						<p className="text-[9px] text-amber-700">
							The duct crossflow term is McGreehan-Schotsch's own: with this
							correlation the solver refuses the duct-fed panels. Pick None to
							take the duct as a plenum.
						</p>
					)}
				</div>
			)}
			{showsSupplyRecovery(type, hc) && (
				<div className="flex flex-col gap-1">
					<label htmlFor={`${id}_supply_recovery`} className={labelCls}>
						Supply Head Recovered (f)
					</label>
					<NumericInput
						id={`${id}_supply_recovery`}
						value={hc.supply_recovery ?? null}
						onChange={(val) => set({ supply_recovery: val })}
						onClear={() => set({ supply_recovery: null })}
						className="p-1.5 h-8 text-sm border rounded bg-white"
						placeholder="0 (default)"
						min={0}
						max={1}
					/>
					<div className="text-[9px] text-gray-400">
						The share of the duct's dynamic head the plenum-fed Cd is referenced
						to: 0 (default) the station static, as normal holes behave (held
						data). Which holes recover more is #1124.
					</div>
				</div>
			)}
			{rules.exitCrossflow.length > 0 && (
				<div className="flex flex-col gap-1">
					<label htmlFor={`${id}_exit_crossflow`} className={labelCls}>
						{type === "impingement_array"
							? "Crossflow on the Holes"
							: "Exit Crossflow"}
					</label>
					<select
						id={`${id}_exit_crossflow`}
						className={selectCls}
						value={hc.exit_crossflow ?? "auto"}
						onChange={(e) =>
							set({ exit_crossflow: e.target.value as HoleCdExitCrossflow })
						}
					>
						{rules.exitCrossflow.map((v) => (
							<option key={v} value={v}>
								{exitCrossflowLabel(v, type)}
							</option>
						))}
					</select>
					<div className="text-[9px] text-gray-400">
						{type === "impingement_array"
							? "A strong crossflow bends the jets over and lowers the Cd. Below Gc/Gj ~1.5 the hole's own Cd holds."
							: "Rowbury et al.: the mainstream of a flowing discharge chamber lowers the Cd; the solver refuses it into a plenum."}
					</div>
					{resolvedExitCrossflow(type, hc) === "rowbury_2001" && rowburyFields}
				</div>
			)}
		</div>
	);
};

export default HoleCdEditor;
