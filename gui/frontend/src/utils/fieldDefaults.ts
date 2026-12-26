/**
 * Single owner of every scalar field default shown by the Inspector and cards.
 *
 * Every unconditional entry matches its Pydantic model default in
 * `gui/backend/schemas.py` (enforced by `python/tests/test_gui_defaults_sync.py`).
 * Conditional fields that the backend leaves as `None` until enabled
 * (`area_change.length` for conical, `film_cooling.row_pitch` for > 1 row,
 * `effusion_plate.gas_start_length` for flat_plate, and `thermal.area_b` when
 * `area_a` is set) live here too AND are materialized by `prepareGraphForSend`
 * before `/solve`, `/resolve_preview`, and `/export`, so a default shown in the
 * UI can never disagree with what the backend receives.
 */

export const FIELD_DEFAULTS = {
	mass_boundary: {
		m_dot: 1.0,
		Tt: 300.0,
	},
	fuel_boundary: {
		Tt_target: 1500.0,
		branch: "lean",
		Tt: 300.0,
	},
	pressure_boundary: {
		Pt: 101325.0,
		Tt: 300.0,
	},
	compressor: {
		pressure_ratio: 4.0,
		efficiency_type: "polytropic",
		efficiency: 0.88,
	},
	turbine: {
		// Backend TurbomachineData is shared with compressor (4.0, 0.88);
		// freshly dropped turbines explicitly store 3.8 / 0.9 in node data.
		pressure_ratio: 4.0,
		efficiency_type: "polytropic",
		efficiency: 0.88,
	},
	flow_splitter: {
		auto_reference: true,
	},
	heat_source: {
		mode: "Q",
		Q: 1000.0,
		fraction: 0.01,
		Tt_target: 600.0,
	},
	channel: {
		L: 1.0,
		friction_model: "haaland",
		roughness: 1e-5,
		Nu_multiplier: 1.0,
		f_multiplier: 1.0,
		regime: "default",
	},
	orifice: {
		in_pipe: true,
		plate_thickness: 0.0,
		edge_radius: 0.0,
		bevel_depth: 0.0,
		tap: "Flange",
		regime: "default",
		compressible_model: "default",
		Cv: 1.0,
	},
	effusion_liner: {
		n_segments: 4,
		length: 0.152,
		width: 0.152,
		duct_height: 0.03,
		hole_diameter: 3.27e-3,
		wall_thickness: 6.3e-3,
		pitch_x: 15.24e-3,
		pitch_y: 15.24e-3,
		angle_deg: 90.0,
		entry_K: 0.5,
		wall_conductivity: 20.0,
		gas_augmentation: 1.0,
		gas_film: "none",
		turbulence_intensity: 0.05,
		gas_heat_flux: 0.0,
		film_direction: "with_coolant",
	},
	effusion_plate: {
		hole_diameter: 3.27e-3,
		wall_thickness: 6.3e-3,
		pitch_x: 15.24e-3,
		pitch_y: 15.24e-3,
		panel_length: 0.152,
		panel_width: 0.152,
		angle_deg: 90.0,
		exit_crossflow_region: "suction_surface",
		exit_crossflow_orientation_deg: 0.0,
		wall_conductivity: 20.0,
		gas_baseline: "chamber",
		gas_augmentation: 1.0,
		gas_film: "none",
		turbulence_intensity: 0.05,
		gas_heat_flux: 0.0,
	},
	film_cooling: {
		hole_type: "shaped",
		hole_diameter: 1.0e-3,
		holes_per_row: 20,
		lateral_pitch: 6.0e-3,
		n_rows: 1,
		wall_thickness: 3.0e-3,
		angle_deg: 30.0,
		area_ratio: 3.5,
		breakout_width: 2.94e-3,
		turbulence_intensity: 0.04,
		exit_crossflow_region: "suction_surface",
		exit_crossflow_orientation_deg: 0.0,
	},
	slot_film: {
		slot_height: 6.3e-3,
		span: 0.37,
		lip_thickness: 1.0e-3,
		turbulence_intensity: 0.14,
		C_m_multiplier: 1.0,
		film_htc: "none",
	},
	impingement_array: {
		n_rows: 10,
		d_jet: 0.00254,
		xn_d: 5.0,
		yn_d: 4.0,
		z_d: 2.0,
		span: 0.122,
		plate_thickness: 0.00254,
		pattern: "inline",
		Nu_multiplier: 1.0,
		bypass_entry_K: 0.0,
	},
	area_change: {
		model_type: "sharp",
	},
	mpce_tee: {
		flow_direction: "branch",
		junction_model: "mynard",
		loss_factor: 1.0,
		design_branch_share: 0.5,
		theta_deg: 90.0,
		psi: 1.0,
	},
	vortex: {
		r_in: 0.05,
		r_out: 0.1,
	},
	ejector: {
		throat_area: 3.14e-5,
		nozzle_exit_area: 1.0e-4,
		recovery_efficiency: 1.0,
		anchor_closure: "huang1999",
	},
	discrete_loss: {
		correlation_type: "constant_fraction",
		xi: 0.03,
		xi0: 0.02,
		k: 0.001,
		zeta: 1.0,
		zeta0: 1.0,
		Nu_multiplier: 1.0,
		f_multiplier: 1.0,
	},
	combustor: {
		method: "complete",
		Nu_multiplier: 1.0,
		f_multiplier: 1.0,
	},
	momentum_chamber: {
		Nu_multiplier: 1.0,
		f_multiplier: 1.0,
	},
	thermal: {
		area: 0.05,
		wall_area: "log_mean",
		R_fouling: 0.0,
		orientation: "aligned",
		film_side: "a",
		film_start: 0.0,
	},
} as const;

/**
 * Defaults for conditionally required fields whose backend schema default is
 * `None` (the backend refuses the node when the mode is active and the field
 * is missing). Both the Inspector display and `resolveNodeDataForSend` read
 * from this table so displayed and sent values cannot drift apart.
 */
export const CONDITIONAL_FIELD_DEFAULTS = {
	area_change: {
		length: 0.1,
	},
	film_cooling: {
		row_pitch: 0.01,
	},
	effusion_plate: {
		gas_start_length: 0.0,
	},
} as const;

/**
 * Materialize any active conditional default onto a node's data copy before
 * sending it to the backend. Returns the input object unchanged when nothing
 * needs to be filled.
 */
export function resolveNodeDataForSend(
	type: string | undefined,
	data: Record<string, unknown> | undefined,
): Record<string, unknown> {
	const d = data ?? {};
	if (type === "area_change") {
		if (d.model_type === "conical" && d.length == null) {
			return { ...d, length: CONDITIONAL_FIELD_DEFAULTS.area_change.length };
		}
		return d;
	}
	if (type === "film_cooling") {
		const nRows =
			typeof d.n_rows === "number"
				? d.n_rows
				: FIELD_DEFAULTS.film_cooling.n_rows;
		if (nRows > 1 && d.row_pitch == null) {
			return {
				...d,
				row_pitch: CONDITIONAL_FIELD_DEFAULTS.film_cooling.row_pitch,
			};
		}
		return d;
	}
	if (type === "effusion_plate") {
		if (d.gas_baseline === "flat_plate" && d.gas_start_length == null) {
			return {
				...d,
				gas_start_length:
					CONDITIONAL_FIELD_DEFAULTS.effusion_plate.gas_start_length,
			};
		}
		return d;
	}
	return d;
}

/**
 * Materialize any conditional default on an edge's data copy before sending
 * to the backend (e.g. a thermal wall with `area_a` set and `area_b` omitted
 * shows `area_a` in the Inspector while the backend requires both).
 */
export function resolveEdgeDataForSend(
	data: Record<string, unknown> | undefined,
): Record<string, unknown> | undefined {
	if (data?.type !== "thermal") return data;
	if (data.area_a != null && data.area_b == null) {
		return { ...data, area_b: data.area_a };
	}
	return data;
}

export function prepareGraphForSend<
	G extends { nodes: any[]; edges: any[]; solver_settings?: any },
>(graph: G): G {
	return {
		...graph,
		nodes: graph.nodes.map((node) => {
			const resolved = resolveNodeDataForSend(node.type, node.data);
			return resolved === node.data ? node : { ...node, data: resolved };
		}),
		edges: graph.edges.map((edge) => {
			const resolved = resolveEdgeDataForSend(edge.data);
			return resolved === edge.data ? edge : { ...edge, data: resolved };
		}),
	};
}

/** Pt [Pa] of a pressure boundary dropped on the canvas. The first boundary is
 *  the feed, at 2 bar, so that with an outlet at ambient the network flows
 *  without another edit; every later one is at ambient. */
export const newBoundaryPt = (nodes: readonly { type?: string }[]): number =>
	nodes.some(
		(n) => n.type === "pressure_boundary" || n.type === "mass_boundary",
	)
		? 101325
		: 2e5;
