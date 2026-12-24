/**
 * Discrete loss with a fraction correlation (#1004): the "use the solved
 * flow as ṁ_ref" button. A fraction loss without ṁ_ref holds ΔPt = ξ·Pt at
 * every flow but zero; ṁ_ref anchors it (below it the loss fades with the
 * dynamic head). At ṁ = ṁ_ref the loss is exactly ξ, so setting ṁ_ref to
 * the solved flow leaves the solved point unchanged.
 */

/** [kg/s] below this a solved flow is round-off, not a flow to copy. */
export const NO_FLOW = 1e-9;

interface FractionLossData {
	m_ref?: number | null;
	result?: {
		success?: boolean;
		m_dot?: number | null;
		fraction_unanchored?: number | null;
	} | null;
}

/**
 * The ṁ_ref the button sets, |ṁ| of the last converged solve, or null when
 * the button is off: no result, a failed solve, no flow, a loss that is not
 * held at the solved flow (fraction_unanchored: the full ξ there would move
 * the point), or a set ṁ_ref above the solved flow (the loss was faded there, so
 * replacing ṁ_ref would move the point).
 */
export function solvedFlowAsMref(data: FractionLossData): number | null {
	const r = data.result;
	if (r?.success !== true) return null;
	const m = Math.abs(Number(r.m_dot));
	if (!Number.isFinite(m) || m < NO_FLOW) return null;
	if (r.fraction_unanchored === 1) return null;
	const mRef = data.m_ref;
	if (mRef != null && mRef > 0 && m < mRef) return null;
	return m;
}
