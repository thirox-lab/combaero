import type React from "react";
import {
	correlationLabel,
	disabledCorrelationReason,
	exitCrossflowLabel,
	fixedCdDefault,
	HOLE_CD_RULES,
	inclinationLabel,
	inletCrossflowActive,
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
import {
	NumericField,
	SelectField,
	type SelectOption,
} from "./InspectorFields";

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
	// Backend-evaluated correlation refusals from /resolve_preview (e.g.
	// Lichtarowicz l/d bound from C++), keyed by correlation value.
	disabledCorrelations?: Record<string, string>;
}

const FAR_EDGE_OPTIONS: readonly SelectOption<HoleCdFarEdge>[] = [
	{ value: "sharp", label: "Sharp" },
	{ value: "same", label: "Same as inlet" },
];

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
	disabledCorrelations,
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
		inletCrossflowActive(type, hc) && correlation !== "McGreehanSchotsch";

	const selectedDisabledReason = disabledCorrelationReason(
		type,
		correlation,
		hc,
		disabledCorrelations,
	);
	const defaultDisabledReason = disabledCorrelationReason(
		type,
		rules.defaultCorrelation,
		hc,
		disabledCorrelations,
	);

	const correlationOptions: SelectOption[] = [
		{
			value: "",
			label: defaultDisabledReason
				? `Default: ${correlationLabel(type, rules.defaultCorrelation)} — ${defaultDisabledReason}`
				: `Default: ${correlationLabel(type, rules.defaultCorrelation)}`,
			disabled: Boolean(defaultDisabledReason) && (hc.correlation ?? "") !== "",
		},
		...rules.correlations.map((c) => {
			const reason = disabledCorrelationReason(
				type,
				c,
				hc,
				disabledCorrelations,
			);
			return {
				value: c,
				label: reason
					? `${correlationLabel(type, c)} — ${reason}`
					: correlationLabel(type, c),
				disabled: Boolean(reason) && hc.correlation !== c,
			};
		}),
	];

	return (
		<div className="flex flex-col gap-2 rounded border border-stone-200 p-2">
			<span className="text-xs font-bold uppercase text-gray-500">Hole Cd</span>
			<SelectField
				id={`${id}_correlation`}
				label="Discharge Model"
				value={hc.correlation ?? ""}
				options={correlationOptions}
				onChange={(val) => {
					if (correlation === "fixed" && hc.Cd != null)
						rememberedCd.set(id, hc.Cd);
					onChange(
						withCorrelation(
							type,
							hc,
							(val || null) as HoleCdCorrelation | null,
							rememberedCd.get(id),
						),
					);
				}}
				hint={
					selectedDisabledReason && !ductRefused ? (
						<p className="text-[9px] text-amber-700">
							{selectedDisabledReason}
						</p>
					) : undefined
				}
			/>
			{correlation === "fixed" && (
				<NumericField
					id={`${id}_Cd`}
					label="Fixed Cd Value"
					value={hc.Cd ?? null}
					onChange={(val) => set({ Cd: val })}
					onClear={() => set({ Cd: null })}
					placeholder={
						fixedCdDefault(type) != null
							? `${fixedCdDefault(type)} (default)`
							: "required"
					}
					min={0}
					hint={
						hc.Cd == null && fixedCdDefault(type) == null ? (
							<p className="text-[9px] text-amber-700">
								No Cd: a fixed discharge coefficient needs a value; the solver
								refuses it without one.
							</p>
						) : undefined
					}
				/>
			)}
			{correlation === "fixed" && type === "orifice" && (
				<NumericField
					id={`${id}_Cd_reverse`}
					label="Fixed Cd, Reversed Flow"
					value={hc.Cd_reverse ?? null}
					onChange={(val) => set({ Cd_reverse: val })}
					onClear={() => set({ Cd_reverse: null })}
					placeholder="same as forward"
					min={0}
				/>
			)}
			{showsFarEdge(type, hc) && (
				<SelectField
					id={`${id}_far_edge`}
					label="Outlet Edge (Reversed Inlet)"
					value={hc.far_edge ?? "sharp"}
					options={FAR_EDGE_OPTIONS}
					onChange={(far_edge) => set({ far_edge })}
				/>
			)}
			{showInclination && (
				<SelectField
					id={`${id}_inclination`}
					label="Hole Angle Term"
					value={hc.inclination ?? "auto"}
					options={rules.inclination.map((v) => ({
						value: v,
						label: inclinationLabel(v, type, hc, geom),
					}))}
					onChange={(inclination) =>
						set({ inclination: inclination as HoleCdInclination })
					}
				/>
			)}
			{rules.inletCrossflow.length > 0 && (
				<SelectField
					id={`${id}_inlet_crossflow`}
					label="Supply Crossflow"
					value={inlet}
					options={rules.inletCrossflow.map((v) => ({
						value: v,
						label: inletCrossflowLabel(v, type),
						disabled:
							v === "mcgreehan_schotsch" && correlation !== "McGreehanSchotsch",
					}))}
					onChange={(val) =>
						onChange(withInletCrossflow(hc, val as HoleCdInletCrossflow))
					}
					hint={
						ductRefused ? (
							<p className="text-[9px] text-amber-700">
								The duct crossflow term is McGreehan-Schotsch&apos;s own: with
								this correlation the solver refuses the duct-fed panels. Pick
								None to take the duct as a plenum.
							</p>
						) : undefined
					}
				/>
			)}
			{showsSupplyRecovery(type, hc) && (
				<NumericField
					id={`${id}_supply_recovery`}
					label="Supply Head Recovered (f)"
					value={hc.supply_recovery ?? null}
					onChange={(val) => set({ supply_recovery: val })}
					onClear={() => set({ supply_recovery: null })}
					placeholder="0 (default)"
					min={0}
					max={1}
					hint="The share of the duct's dynamic head the plenum-fed Cd is referenced to: 0 (default) the station static, as normal holes behave (held data). Which holes recover more is #1124."
				/>
			)}
			{rules.exitCrossflow.length > 0 && (
				<>
					<SelectField
						id={`${id}_exit_crossflow`}
						label={
							type === "impingement_array"
								? "Crossflow on the Holes"
								: "Exit Crossflow"
						}
						value={hc.exit_crossflow ?? "auto"}
						options={rules.exitCrossflow.map((v) => ({
							value: v,
							label: exitCrossflowLabel(v, type),
						}))}
						onChange={(val) =>
							set({ exit_crossflow: val as HoleCdExitCrossflow })
						}
						hint={
							type === "impingement_array"
								? "A strong crossflow bends the jets over and lowers the Cd. Below Gc/Gj ~1.5 the hole's own Cd holds."
								: "Rowbury et al.: the mainstream of a flowing discharge chamber lowers the Cd; the solver refuses it into a plenum."
						}
					/>
					{resolvedExitCrossflow(type, hc) === "rowbury_2001" && rowburyFields}
				</>
			)}
		</div>
	);
};

export default HoleCdEditor;
