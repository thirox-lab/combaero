/**
 * Shared pre-solve network validation.
 *
 * Returns structured issues (with nodeId and readable display name) so the
 * status banner and the inspector panel stay consistent and clicking a node
 * name selects its node.
 */

import type { Node } from "reactflow";
import { nodeDisplayName } from "./nodeNames";
import { validateSplitter } from "./splitter";

export interface ValidationIssue {
	nodeId?: string;
	message: string;
}

// Fields the backend schema types as a plain float with a default: an absent
// key takes the default, an explicit null is refused ("Input should be a valid
// number"). The checks below read an absent field as that default, so an
// explicit null is refused here first, as the backend would (#1038).
// Fields typed `float | None` (null = inherit / default) are not listed.
const NULL_REFUSED: Record<string, Record<string, string>> = {
	compressor: { pressure_ratio: "Pressure ratio", efficiency: "Efficiency" },
	turbine: { pressure_ratio: "Pressure ratio", efficiency: "Efficiency" },
	mpce_tee: {
		theta_deg: "Tee branch angle",
		loss_factor: "Tee loss factor",
		design_branch_share: "Tee design branch share",
		psi: "Tee area ratio psi",
	},
	ejector: { recovery_efficiency: "Ejector recovery_efficiency" },
	discrete_loss: { zeta: "Discrete loss zeta", zeta0: "Discrete loss zeta0" },
};

interface RawValidationIssue {
	nodeId?: string;
	nodeName?: string;
	detail: string;
}

function collectValidationIssues(nodes: Node[]): RawValidationIssue[] {
	const issues: RawValidationIssue[] = [];

	if (nodes.length === 0) {
		issues.push({
			detail: "Network is empty. Add nodes and elements before solving.",
		});
		return issues;
	}

	for (const node of nodes) {
		const nodeName = nodeDisplayName(node, nodes);
		const push = (detail: string) =>
			issues.push({ nodeId: node.id, nodeName, detail });

		const nullRefused = NULL_REFUSED[node.type ?? ""] ?? {};
		for (const [key, label] of Object.entries(nullRefused)) {
			if (node.data?.[key] === null)
				push(`${label} is null; set a number (the solver refuses null)`);
		}
		if (node.type === "fuel_boundary") {
			const comb = nodes.find((n) => n.id === node.data.combustor_id);
			if (comb?.type !== "combustor")
				push(
					"Fuel boundary controls no combustor (connect it to one, or drag its link handle onto one)",
				);
			if ((node.data.Tt_target || 0) <= 0) push("Target Tt must be > 0");
		}
		if (
			node.type === "pressure_boundary" ||
			node.type === "mass_boundary" ||
			node.type === "fuel_boundary"
		) {
			if ((node.data.Pt || 0) <= 0 && node.type === "pressure_boundary") {
				push("Total Pressure must be > 0");
			}
			if ((node.data.Tt || 0) <= 0) {
				push("Temperature must be > 0");
			}
			if (node.data.composition?.source === "custom") {
				const values = Object.values(
					node.data.composition.custom_fractions || {},
				) as number[];
				const sum = values.reduce((a: number, b: number) => a + (b || 0), 0);
				if (Math.abs(sum - 1.0) > 1e-3) {
					push(`Custom composition sum is ${sum.toFixed(3)} (expected 1.0)`);
				}
			}
		}
		if (node.type === "channel") {
			// null/undefined D means "inherit from graph" — only flag explicit non-positive values
			if (node.data.D != null && node.data.D <= 0)
				push("Channel diameter must be > 0");
			if ((node.data.L || 0) <= 0) push("Channel length must be > 0");
		}
		if (node.type === "compressor" || node.type === "turbine") {
			const pr = node.data.pressure_ratio ?? 4;
			if (!(pr >= 1 && Number.isFinite(pr)))
				push("Pressure ratio must be finite and >= 1");
			const eta = node.data.efficiency ?? 0.88;
			if (!(eta > 0 && eta <= 1)) push("Efficiency must be in (0, 1]");
		}
		if (node.type === "flow_splitter") {
			for (const e of validateSplitter(node.data)) push(`Flow splitter ${e}`);
		}
		if (node.type === "orifice") {
			// null diameter means "use default 0.08 m"; 0 is a closed restriction,
			// a wall (#1024). Only a negative value is refused.
			if (node.data.diameter != null && !(node.data.diameter >= 0))
				push("Orifice diameter must be >= 0 (0 closes it: no flow)");
		}
		if (node.type === "momentum_chamber") {
			// null area means "derive from Dh" — only flag explicit non-positive values
			if (node.data.area != null && node.data.area <= 0)
				push("Momentum Chamber area must be > 0");
			if (node.data.Dh != null && node.data.Dh <= 0)
				push("Momentum Chamber Dh must be > 0 (or left blank to inherit)");
		}
		if (node.type === "combustor") {
			// null area means "derive from Dh" — only flag explicit non-positive values
			if (node.data.area != null && node.data.area <= 0)
				push("Combustor area must be > 0");
			if (node.data.Dh != null && node.data.Dh <= 0)
				push("Combustor Dh must be > 0 (or left blank to inherit)");
		}
		if (node.type === "discrete_loss") {
			// `area` is optional: when undefined/null it is inferred from the
			// upstream node in the backend graph builder. We only reject
			// *explicit* non-positive values, which would otherwise silently
			// fall back to a 0.1 m² default and produce wrong HTC/Nu results.
			const area = node.data.area;
			if (area !== undefined && area !== null && area <= 0) {
				push("Discrete loss area must be > 0 (or left blank to auto-infer)");
			}
			// Head-type correlations use zeta * 0.5 * rho * v^2 / P and require
			// a non-zero zeta coefficient; zero would trivially zero the loss.
			const corr = node.data.correlation_type;
			if (
				(corr === "constant_head" || corr === "linear_theta_head") &&
				(node.data.zeta ?? 0) <= 0 &&
				(node.data.zeta0 ?? 0) <= 0
			) {
				push("Discrete loss zeta must be > 0");
			}
		}
		if (node.type === "mpce_tee") {
			const thetaDeg = node.data.theta_deg ?? 90;
			// Mirrors MPCETeeData's validator: 0 lays the branch on the straight run.
			if (!(Math.abs(thetaDeg) > 0 && Math.abs(thetaDeg) <= 90)) {
				push(
					`Tee branch angle must satisfy 0 < |theta| <= 90 deg, got ${thetaDeg} deg`,
				);
			}
			const lossFactor = node.data.loss_factor ?? 1.0;
			if (!(lossFactor >= 0.25))
				push(`Tee loss factor must be >= 0.25, got ${lossFactor}`);
			const share = node.data.design_branch_share ?? 0.5;
			if (!(share > 0 && share < 1))
				push(`Tee design branch share must lie in (0, 1), got ${share}`);
			// null F_C means "inherit from connected channels" — only flag explicit non-positive values
			if (node.data.F_C != null && node.data.F_C <= 0)
				push("Tee common arm area F_C must be > 0");
			if ((node.data.psi ?? 1) <= 0) push("Tee area ratio psi must be > 0");
		}
		if (node.type === "ejector") {
			// Mirrors EjectorElement.__init__ validation (see
			// python/combaero/network/ejector_element.py).
			// Unset = the default (shown greyed in the Inspector, applied by the
			// backend schema), not 0.
			const At = node.data.throat_area ?? 3.14e-5;
			const Ap1 = node.data.nozzle_exit_area ?? 1.0e-4;
			// mixing_area null = inherited from the outlet pipe; the backend checks
			// the inherited value.
			const A3 = node.data.mixing_area;
			const eta = node.data.recovery_efficiency ?? 1;
			if (At <= 0) push("Ejector throat_area must be > 0");
			if (Ap1 <= At) push("Ejector nozzle_exit_area must exceed throat_area");
			if (A3 != null && A3 <= Ap1)
				push("Ejector mixing_area must exceed nozzle_exit_area");
			// Above 1 is a pressure gain beyond lossless mixing (#769).
			if (!(eta > 0 && eta <= 1))
				push("Ejector recovery_efficiency must be in (0, 1]");
		}
		if (node.type === "area_change") {
			// null F0/F1 means "inherit from connected channels" — only flag explicit non-positive values
			if (node.data.F0 != null && node.data.F0 <= 0)
				push("AreaChange Upstream Area (F0) must be > 0");
			if (node.data.F1 != null && node.data.F1 <= 0)
				push("AreaChange Downstream Area (F1) must be > 0");
			if (
				node.data.D_h !== undefined &&
				node.data.D_h !== null &&
				node.data.D_h < 0
			)
				push("AreaChange Dh must be >= 0 (or left blank for auto)");
		}
	}

	return issues;
}

export function validateNetworkIssues(nodes: Node[]): ValidationIssue[] {
	return collectValidationIssues(nodes).map((issue) => ({
		nodeId: issue.nodeId,
		message: issue.nodeName
			? `${issue.nodeName}: ${issue.detail}`
			: issue.detail,
	}));
}

export function validateNetwork(nodes: Node[]): string[] {
	return collectValidationIssues(nodes).map((issue) =>
		issue.nodeId ? `${issue.nodeId}: ${issue.detail}` : issue.detail,
	);
}
