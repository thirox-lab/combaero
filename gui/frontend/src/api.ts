import axios from "axios";
import type { ExampleListing } from "./utils/exampleInfo";
import { prepareGraphForSend } from "./utils/fieldDefaults";
import type { IncompressibleFlag } from "./utils/incompressible";
import type { Ledger, SecondLawFlag } from "./utils/secondLaw";
import type { AdviceItem } from "./utils/solveBanner";

const API_BASE_URL = "";

export interface NetworkGraph {
	nodes: any[];
	edges: any[];
	solver_settings?: Record<string, any>;
}

export interface NodeResult {
	T: number;
	P: number;
	Y: number[];
	success: boolean;
}

export interface ConvergencePoint {
	eval: number;
	t: number;
	norm: number;
	best?: number | null;
}

export interface WorstResidual {
	name: string;
	residual: number;
}

export interface SolveResponse {
	success: boolean;
	/** The root finder got there (true on a refused root too). */
	converged?: boolean;
	consistent?: boolean | null;
	/** NetworkSolver's SolveOutcome: "converged", "inconsistent", ... */
	outcome?: string;
	message: string;
	/** Actionable advice from structured solver keys and element hints. */
	advice?: AdviceItem[];
	/** Reason for a zero-flow success when all pressure boundaries share Pt. */
	zero_flow_reason?: string | null;
	final_norm?: number;
	node_results: Record<string, NodeResult>;
	element_results?: Record<string, any>;
	convergence_history?: ConvergencePoint[];
	worst_residuals?: WorstResidual[];
	solver_settings_used?: Record<string, unknown>;
	lm_started_at_eval?: number | null;
	/** A failed solve that its time limit stopped with something left to try. */
	more_time_may_help?: boolean;
	second_law_failures?: SecondLawFlag[];
	incompressible_warnings?: IncompressibleFlag[];
	ledger?: Ledger | Record<string, never>;
}

export const solveNetwork = async (
	graph: NetworkGraph,
	/** A sweep's point: not the network shown, so not kept for the export. */
	{
		remember = true,
		signal,
	}: { remember?: boolean; signal?: AbortSignal } = {},
): Promise<SolveResponse> => {
	const response = await axios.post(
		`${API_BASE_URL}/solve`,
		prepareGraphForSend(graph),
		{ params: remember ? {} : { remember: false }, signal },
	);
	return response.data;
};

// --- geometry-inheritance preview (resolve without solving, #559) ----------

export interface PreviewField {
	value: number | null;
	// "user" | "inherited from <id>" | "channel '<id>'" | "default" | ""
	source: string;
}

export interface PreviewItem {
	status: "resolved" | "unresolved";
	reason: string;
	// A warning the solve will issue, which does not stop it (#1023: a
	// momentum chamber narrower than an adjoining pipe). Empty when none.
	warning?: string;
	// A resolved geometry the solver refuses at validate() (#1024): overlapping
	// holes, a zero-area duct or node, a Dh no section of its area has.
	refusal?: string;
	// Per-field disabled select options evaluated by the backend rules:
	// { "hole_cd.correlation": { "Lichtarowicz": "Not valid below ..." } }.
	disabled_options?: Record<string, Record<string, string>>;
	fields: Record<string, PreviewField>;
}

export interface ResolvePreviewResponse {
	items: Record<string, PreviewItem>;
}

export const resolvePreview = async (
	graph: NetworkGraph,
): Promise<ResolvePreviewResponse> => {
	const response = await axios.post(
		`${API_BASE_URL}/resolve_preview`,
		prepareGraphForSend(graph),
	);
	return response.data;
};

export interface ExportResponse {
	blob: Blob;
	// Whether the exported solve succeeded (every CSV row carries the same
	// status columns).
	success: boolean;
	outcome: string;
	// "displayed": the result on screen; "solved": no displayed result
	// matched the canvas, so the export solved it (#783).
	source: string;
}

export const exportResults = async (
	graph: NetworkGraph,
): Promise<ExportResponse> => {
	try {
		const response = await axios.post(
			`${API_BASE_URL}/export`,
			prepareGraphForSend(graph),
			{
				responseType: "blob",
			},
		);
		return {
			blob: response.data,
			success: response.headers["x-combaero-success"] !== "false",
			outcome: response.headers["x-combaero-outcome"] ?? "",
			// "displayed": the result on screen; "solved": none matched (#783).
			source: response.headers["x-combaero-export-source"] ?? "",
		};
	} catch (err) {
		// With responseType "blob" an error body arrives as a Blob too: decode
		// it so the backend's `detail` reaches the user like a solve error's.
		if (axios.isAxiosError(err) && err.response?.data instanceof Blob) {
			try {
				err.response.data = JSON.parse(await err.response.data.text());
			} catch {
				// not JSON: leave it; the caller falls back to a generic message
			}
		}
		throw err;
	}
};

export const fetchMaterials = async (): Promise<string[]> => {
	const response = await axios.get(`${API_BASE_URL}/metadata/materials`);
	return response.data.names || [];
};

// Worked examples from papers (#793), shipped with the package.
export const fetchExamples = async (): Promise<ExampleListing[]> => {
	const response = await axios.get(`${API_BASE_URL}/examples`);
	return response.data.examples || [];
};

export const fetchExample = async (id: string): Promise<any> => {
	const response = await axios.get(
		`${API_BASE_URL}/examples/${encodeURIComponent(id)}`,
	);
	return response.data;
};

export const checkContinuationAvailable = async (): Promise<boolean> => {
	const response = await axios.get(
		`${API_BASE_URL}/solver/continuation_available`,
	);
	return response.data.available;
};

// Probe used after a failed request to tell "backend is down" apart from
// "backend answered with an error". Returns false on any failure (no response,
// connection refused, timeout).
export const isBackendReachable = async (): Promise<boolean> => {
	try {
		await axios.get(`${API_BASE_URL}/health`, { timeout: 3000 });
		return true;
	} catch {
		return false;
	}
};
