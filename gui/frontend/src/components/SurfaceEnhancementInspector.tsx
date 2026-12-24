import type React from "react";
import {
	CheckboxField,
	NumericField,
	SelectField,
	type SelectOption,
} from "./InspectorFields";
import LengthInput from "./LengthInput";

interface SurfaceModelData {
	type:
		| "smooth"
		| "ribbed"
		| "dimpled"
		| "pin_fin"
		| "impingement"
		| "single_jet_impingement";
	// Ribbed, rebuilt in 0.7.0 on a provenanced correlation set.
	e_D?: number;
	p_e?: number;
	alpha_deg?: number;
	W_H?: number;
	n_ribbed_walls?: number;
	smooth_wall_Nu_multiplier?: number;
	// Kept for pre-0.7.0 networks whose rib nodes used the old field name.
	pitch_to_height?: number;
	d_Dh?: number;
	h_d?: number;
	S_d?: number;
	pin_diameter?: number;
	S_D?: number;
	X_D?: number;
	N_rows?: number;
	is_staggered?: boolean;
	channel_height?: number;
	// Pin-fin, rebuilt on provenanced sets (#335). The fields above keep their
	// pre-0.7.0 names so saved networks load intact; k_pin is new.
	k_pin?: number;
	// Impingement (array), rebuilt in 0.7.0 on Florschuetz, Truman and Metzger
	// (1981) with a real Gc/Gj crossflow term -- see issue #337. d_jet is
	// shared with the single-jet block below.
	d_jet?: number;
	xn_d?: number;
	yn_d?: number;
	z_d?: number;
	row?: number;
	C_D?: number;
	// Impingement, single jet (Goldstein, Behbahani and Heppelmann 1986).
	bc?: "constant_heat_flux" | "constant_wall_temperature";
	L_D?: number;
	R_D?: number;
	// Kept for pre-0.7.0 networks whose impingement nodes used the old,
	// crossflow-less field names -- see #332 for why that correlation was
	// removed. Unreachable from this dropdown's new "impingement" defaults.
	z_D?: number;
	x_D?: number;
	y_D?: number;
	A_target?: number;
	Cd_jet?: number;
}

interface Props {
	surface: SurfaceModelData;
	onChange: (data: SurfaceModelData) => void;
}

// Dimpled was removed from the dropdown in 0.7.0 (#339); its parameter block
// below is kept so pre-0.7.0 networks still display and preserve its fields.
const ENHANCEMENT_OPTIONS: readonly SelectOption<SurfaceModelData["type"]>[] = [
	{ value: "smooth", label: "Smooth (Default)" },
	{ value: "ribbed", label: "Ribbed" },
	{ value: "impingement", label: "Impingement (Jet Array)" },
	{ value: "single_jet_impingement", label: "Impingement (Single Jet)" },
	{ value: "pin_fin", label: "Pin-Fin Array" },
];

const RIBBED_WALL_OPTIONS: readonly SelectOption[] = [
	{ value: "1", label: "1" },
	{ value: "2", label: "2 (opposite walls)" },
	{ value: "4", label: "4 (all walls)" },
];

const SINGLE_JET_BC_OPTIONS: readonly SelectOption<
	NonNullable<SurfaceModelData["bc"]>
>[] = [
	{ value: "constant_heat_flux", label: "Constant Heat Flux" },
	{ value: "constant_wall_temperature", label: "Constant Wall Temperature" },
];

const SURFACE_DEFAULTS: Record<SurfaceModelData["type"], SurfaceModelData> = {
	smooth: { type: "smooth" },
	ribbed: {
		type: "ribbed",
		e_D: 0.06,
		p_e: 10.0,
		alpha_deg: 90.0,
		W_H: 1.0,
		n_ribbed_walls: 2,
		smooth_wall_Nu_multiplier: 1.0,
	},
	dimpled: { type: "dimpled", d_Dh: 0.2, h_d: 0.15, S_d: 2.0 },
	pin_fin: {
		type: "pin_fin",
		pin_diameter: 0.005,
		channel_height: 0.005,
		S_D: 2.5,
		X_D: 2.5,
		N_rows: 10,
		is_staggered: true,
		k_pin: 20.0,
	},
	impingement: {
		type: "impingement",
		d_jet: 0.002,
		xn_d: 8.0,
		yn_d: 6.0,
		z_d: 2.0,
		row: 1,
		C_D: 0.79,
	},
	single_jet_impingement: {
		type: "single_jet_impingement",
		bc: "constant_heat_flux",
		d_jet: 0.003,
		L_D: 7.75,
		R_D: 5.0,
	},
};

const BLOCK_CLS =
	"grid grid-cols-1 gap-3 bg-stone-50 p-2 rounded border border-stone-100";

const SurfaceEnhancementInspector: React.FC<Props> = ({
	surface,
	onChange,
}) => {
	const currentType = surface.type || "smooth";
	const updateFields = (fields: Partial<SurfaceModelData>) => {
		onChange({ ...surface, ...fields });
	};

	return (
		<div className="flex flex-col gap-3 border-t pt-3 mt-2">
			<div className="text-[10px] font-bold text-stone-400 uppercase">
				Surface Geometry
			</div>

			<SelectField
				label="Enhancement Type"
				value={currentType}
				options={ENHANCEMENT_OPTIONS}
				onChange={(type) => onChange(SURFACE_DEFAULTS[type])}
			/>

			{currentType === "ribbed" && (
				<div className={BLOCK_CLS}>
					<NumericField
						compact
						label="e/Dh (Rib Height Ratio)"
						value={surface.e_D ?? 0.06}
						onChange={(val) => updateFields({ e_D: val })}
					/>
					<NumericField
						compact
						label="P/e (Rib Pitch Ratio)"
						value={surface.p_e ?? 10.0}
						onChange={(val) => updateFields({ p_e: val })}
					/>
					<NumericField
						compact
						label="Angle (deg)"
						value={surface.alpha_deg ?? 90.0}
						onChange={(val) => updateFields({ alpha_deg: val })}
					/>
					<NumericField
						compact
						label="W/H (Channel Aspect Ratio)"
						value={surface.W_H ?? 1.0}
						onChange={(val) => updateFields({ W_H: val })}
					/>
					<SelectField
						compact
						label="Ribbed walls (1, 2 or 4)"
						value={String(surface.n_ribbed_walls ?? 2)}
						options={RIBBED_WALL_OPTIONS}
						onChange={(val) => updateFields({ n_ribbed_walls: Number(val) })}
					/>
					<NumericField
						compact
						label="Smooth-wall Nu multiplier"
						value={surface.smooth_wall_Nu_multiplier ?? 1.0}
						onChange={(val) => updateFields({ smooth_wall_Nu_multiplier: val })}
						hint="Plain smooth walls under-predict the channel average by about 20% against Han's data, because ribs enhance the adjacent smooth wall too. ~1.67 reproduces Han."
					/>
				</div>
			)}

			{currentType === "dimpled" && (
				<div className={BLOCK_CLS}>
					<NumericField
						compact
						label="d/Dh (Dimple Dia Ratio)"
						value={surface.d_Dh ?? 0.2}
						onChange={(val) => updateFields({ d_Dh: val })}
					/>
					<NumericField
						compact
						label="h/d (Depth Ratio)"
						value={surface.h_d ?? 0.15}
						onChange={(val) => updateFields({ h_d: val })}
					/>
					<NumericField
						compact
						label="S/d (Spacing Ratio)"
						value={surface.S_d ?? 2.0}
						onChange={(val) => updateFields({ S_d: val })}
					/>
				</div>
			)}

			{currentType === "pin_fin" && (
				<div className={BLOCK_CLS}>
					<LengthInput
						label="Pin Diameter"
						value={surface.pin_diameter ?? 0.005}
						onChange={(val) => updateFields({ pin_diameter: val })}
					/>
					<NumericField
						compact
						label="S/D (Transverse Spacing)"
						value={surface.S_D ?? 2.5}
						onChange={(val) => updateFields({ S_D: val })}
					/>
					<NumericField
						compact
						label="X/D (Streamwise Spacing)"
						value={surface.X_D ?? 2.5}
						onChange={(val) => updateFields({ X_D: val })}
					/>
					<NumericField
						compact
						label="Number of Rows"
						value={surface.N_rows ?? 10}
						onChange={(val) =>
							updateFields({ N_rows: Math.max(1, Math.round(val)) })
						}
					/>
					<LengthInput
						label="Channel (Pin) Height"
						value={surface.channel_height ?? 0.005}
						onChange={(val) => updateFields({ channel_height: val })}
					/>
					<NumericField
						compact
						label="Pin Conductivity (W/m-K)"
						value={surface.k_pin ?? 20.0}
						onChange={(val) => updateFields({ k_pin: val })}
						hint="For the fin efficiency. 20 is a nickel superalloy at metal temperature."
					/>
					<CheckboxField
						label="Staggered"
						checked={surface.is_staggered !== false}
						onChange={(val) => updateFields({ is_staggered: val })}
						hint={
							surface.is_staggered === false ? (
								<span className="text-[9px] text-amber-600">
									Inline friction comes from a single source (Chyu 1990) at one
									geometry: H/D 1, S/D = X/D = 2.5. Results elsewhere are
									flagged as extrapolated.
								</span>
							) : undefined
						}
					/>
				</div>
			)}

			{currentType === "impingement" && (
				<div className={BLOCK_CLS}>
					<span className="text-[9px] text-stone-400">
						One spanwise row. The channel is the row&apos;s crossflow channel
						and its mass flow is the row&apos;s jet flow; the heated area is the
						row&apos;s footprint, so the hole count follows from the channel.
						Check &quot;Re (surface)&quot; after solving: Florschuetz covers
						Re_j 2,500 to 70,000.
					</span>
					<LengthInput
						label="Jet Diameter"
						value={surface.d_jet ?? 0.002}
						onChange={(val) => updateFields({ d_jet: val })}
					/>
					<NumericField
						compact
						label="xn/d (Streamwise Spacing Ratio)"
						value={surface.xn_d ?? 8.0}
						onChange={(val) => updateFields({ xn_d: val })}
					/>
					<NumericField
						compact
						label="yn/d (Spanwise Spacing Ratio)"
						value={surface.yn_d ?? 6.0}
						onChange={(val) => updateFields({ yn_d: val })}
					/>
					<NumericField
						compact
						label="z/d (Channel Height Ratio)"
						value={surface.z_d ?? 2.0}
						onChange={(val) => updateFields({ z_d: val })}
					/>
					<NumericField
						compact
						label="Row (1 = first, no crossflow)"
						value={surface.row ?? 1}
						onChange={(val) =>
							updateFields({ row: Math.max(1, Math.round(val)) })
						}
						hint="One row per element. A full array is a chain of these, each with its own row number -- downstream rows see progressively more crossflow from the rows upstream of them."
					/>
					<NumericField
						compact
						label="C_D (Jet Plate Discharge Coefficient)"
						value={surface.C_D ?? 0.79}
						onChange={(val) => updateFields({ C_D: val })}
						hint="0.79 is Florschuetz's own recommended default absent a measured value; combaero has no discharge-coefficient correlation of its own for a jet-plate array yet (issue #375)."
					/>
				</div>
			)}

			{currentType === "single_jet_impingement" && (
				<div className={BLOCK_CLS}>
					<span className="text-[9px] text-stone-400">
						One jet carries the channel&apos;s whole mass flow. Nu is the
						average over a disc of radius R/D jet diameters, which is also the
						heated area. Check &quot;Re (surface)&quot; after solving; the
						source&apos;s check point is Re 25,000.
					</span>
					<SelectField
						compact
						label="Boundary Condition"
						value={surface.bc || "constant_heat_flux"}
						options={SINGLE_JET_BC_OPTIONS}
						onChange={(bc) => updateFields({ bc })}
					/>
					<LengthInput
						label="Jet Diameter"
						value={surface.d_jet ?? 0.003}
						onChange={(val) => updateFields({ d_jet: val })}
					/>
					<NumericField
						compact
						label="L/D (Jet-to-Plate Spacing Ratio)"
						value={surface.L_D ?? 7.75}
						onChange={(val) => updateFields({ L_D: val })}
						hint="7.75 is the correlation's own optimum spacing."
					/>
					<NumericField
						compact
						label="R/D (Radial Position Ratio)"
						value={surface.R_D ?? 5.0}
						onChange={(val) => updateFields({ R_D: val })}
						hint="Nu is local to this radial position, not area-averaged -- pick a representative value for the target patch this surface covers."
					/>
				</div>
			)}
		</div>
	);
};

export default SurfaceEnhancementInspector;
