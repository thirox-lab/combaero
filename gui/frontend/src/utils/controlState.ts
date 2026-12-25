import type { Edge, Node } from "reactflow";

/**
 * Pure predicates for controls that only apply in specific modes or wirings,
 * and filename normalisation on load.
 */

/** Theta Source is only read by Linear-Theta discrete-loss correlations. */
export function isThetaCorrelation(corrType: string | undefined): boolean {
	return (
		corrType === "linear_theta_fraction" || corrType === "linear_theta_head"
	);
}

/**
 * True when an effusion plate or effusion liner discharges into a reservoir
 * with no flow (a Plenum or Pressure Boundary). There the gas side is only the
 * imposed heat flux; Gas Film and Gas Radiation are not used.
 *
 * Returns false when unwired so a user configuring a plate before wiring can
 * still edit those controls.
 */
export function plateDischargesToPlenum(
	nodeId: string,
	nodeType: string | undefined,
	nodes: readonly Node[],
	edges: readonly Edge[],
): boolean {
	if (nodeType !== "effusion_plate" && nodeType !== "effusion_liner") {
		return false;
	}
	const outEdge =
		nodeType === "effusion_liner"
			? edges.find(
					(e) =>
						e.source === nodeId && e.sourceHandle === "port-discharge-source",
				)
			: edges.find((e) => e.source === nodeId && e.data?.type !== "thermal");
	if (!outEdge) return false;
	const target = nodes.find((n) => n.id === outEdge.target);
	return target?.type === "plenum" || target?.type === "pressure_boundary";
}

/**
 * Extract the editable base filename from a loaded file name or example id:
 * strips directory prefixes and a trailing `.json`, falling back to `"network"`.
 */
export function filenameFromLoaded(rawName: string | null | undefined): string {
	if (!rawName) return "network";
	const base = rawName.split(/[\\/]/).pop() ?? "";
	const withoutExt = base.replace(/\.json$/i, "").trim();
	return withoutExt || "network";
}
