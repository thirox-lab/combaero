/** @vitest-environment jsdom */
import { act } from "react";
import { createRoot, type Root } from "react-dom/client";
import type { Node } from "reactflow";
import { afterEach, beforeEach, describe, expect, it, vi } from "vitest";
import useStore from "../store/useStore";
import Inspector from "./Inspector";

vi.mock("../api", () => ({
	exportResults: vi.fn(),
	fetchMaterials: vi.fn().mockResolvedValue([]),
	isBackendReachable: vi.fn().mockResolvedValue(false),
	resolvePreview: vi.fn().mockResolvedValue({ items: {} }),
}));

(
	globalThis as { IS_REACT_ACT_ENVIRONMENT?: boolean }
).IS_REACT_ACT_ENVIRONMENT = true;

let host: HTMLDivElement;
let root: Root;

const setInputValue = Object.getOwnPropertyDescriptor(
	HTMLInputElement.prototype,
	"value",
)?.set as (v: string) => void;

beforeEach(() => {
	host = document.createElement("div");
	document.body.appendChild(host);
	root = createRoot(host);
	useStore.setState({
		nodes: [],
		edges: [],
		solveResults: null,
		previewItems: {},
	});
});

afterEach(() => {
	act(() => root.unmount());
	host.remove();
});

async function renderNode(
	type: string,
	data: Record<string, unknown> = {},
): Promise<void> {
	const node: Node = {
		id: "n1",
		type,
		position: { x: 0, y: 0 },
		selected: true,
		data,
	};
	useStore.setState({ nodes: [node], edges: [], previewItems: {} });
	await act(async () => {
		root.render(<Inspector />);
	});
}

function typeAndBlur(input: HTMLInputElement, text: string): void {
	act(() => {
		input.focus();
	});
	act(() => {
		setInputValue.call(input, text);
		input.dispatchEvent(new Event("input", { bubbles: true }));
	});
	act(() => {
		input.blur();
	});
}

function guessSection(): HTMLElement | null {
	const heading = Array.from(host.querySelectorAll("h3")).find((h) =>
		h.textContent?.includes("Initial Guess Overrides"),
	);
	return heading?.parentElement ?? null;
}

function selectByLabel(label: string): HTMLSelectElement {
	const lbl = Array.from(host.querySelectorAll("label")).find(
		(el) => el.textContent?.trim() === label,
	);
	const sel = lbl?.htmlFor
		? (document.getElementById(lbl.htmlFor) as HTMLSelectElement | null)
		: null;
	if (!sel) throw new Error(`Missing select for ${label}`);
	return sel;
}

describe("Inspector (#1570)", () => {
	it("stores 0 for m_dot, clears on empty, and takes 0 Pa as automatic", async () => {
		await renderNode("channel", { initial_guess: { m_dot: 0.5 } });
		const mdotInput = guessSection()?.querySelector("input");
		expect(mdotInput).not.toBeNull();
		typeAndBlur(mdotInput as HTMLInputElement, "0");
		expect(useStore.getState().nodes[0].data.initial_guess.m_dot).toBe(0);
		typeAndBlur(mdotInput as HTMLInputElement, "");
		expect("m_dot" in useStore.getState().nodes[0].data.initial_guess).toBe(
			false,
		);

		await renderNode("plenum", { initial_guess: { P: 2e5 } });
		const pInput = guessSection()?.querySelector("input");
		typeAndBlur(pInput as HTMLInputElement, "0");
		expect("P" in useStore.getState().nodes[0].data.initial_guess).toBe(false);
	});

	it("shows InitialGuessEditor on vortex and ejector panels", async () => {
		await renderNode("vortex", {});
		const vortexSection = guessSection();
		expect(vortexSection?.textContent).toContain("m_dot");
		expect(vortexSection?.querySelector("input")).not.toBeNull();

		await renderNode("ejector", {});
		const ejectorSection = guessSection();
		expect(ejectorSection?.textContent).toContain("P_jct");
		expect(ejectorSection?.querySelector("input")).not.toBeNull();
	});

	it("shows Turbulence Intensity on effusion_liner gas film", async () => {
		await renderNode("effusion_liner", { gas_film: "none" });
		expect(host.querySelector("#turbulence_intensity_n1")).toBeNull();

		await renderNode("effusion_liner", { gas_film: "baldauf_sellers" });
		const input = host.querySelector<HTMLInputElement>(
			"#turbulence_intensity_n1",
		);
		expect(input).not.toBeNull();
		expect(input?.value).toBe("0.05");
		typeAndBlur(input as HTMLInputElement, "0.1");
		expect(useStore.getState().nodes[0].data.turbulence_intensity).toBe(0.1);
	});

	it("keeps loaded linear_theta_* without a combustor", async () => {
		await renderNode("discrete_loss", {
			correlation_type: "linear_theta_fraction",
			theta_source: null,
		});
		const loaded = selectByLabel("Correlation Type");
		expect(Array.from(loaded.options).map((o) => o.value)).toEqual([
			"constant_fraction",
			"constant_head",
			"linear_theta_fraction",
		]);
		expect(loaded.value).toBe("linear_theta_fraction");
		expect(host.textContent).toContain("No combustor nodes in network");

		await renderNode("discrete_loss", {
			correlation_type: "constant_fraction",
			theta_source: null,
		});
		const plain = selectByLabel("Correlation Type");
		expect(Array.from(plain.options).map((o) => o.value)).toEqual([
			"constant_fraction",
			"constant_head",
		]);
	});

	it("shows a dash for impingement_array holes at zero pitch/d", async () => {
		for (const bad of [
			{ yn_d: 0 },
			{ d_jet: 0 },
			{ yn_d: 0, d_jet: 0, span: 0 },
		]) {
			await renderNode("impingement_array", bad);
			expect(host.textContent).not.toContain("Infinity");
			expect(host.textContent).not.toContain("NaN");
			expect(host.textContent).toContain("\u2014 holes per row");
		}

		await renderNode("impingement_array", {});
		expect(host.textContent).toContain("12 holes per row");
	});

	it("shows a multi-select notice naming the node being edited", async () => {
		const nodes: Node[] = [
			{
				id: "n1",
				type: "channel",
				position: { x: 0, y: 0 },
				selected: true,
				data: { label: "Main Duct", L: 1 },
			},
			{
				id: "n2",
				type: "channel",
				position: { x: 100, y: 0 },
				selected: true,
				data: { label: "Branch Duct", L: 1 },
			},
			{
				id: "n3",
				type: "plenum",
				position: { x: 200, y: 0 },
				selected: true,
				data: {},
			},
		];
		useStore.setState({ nodes, edges: [], previewItems: {} });
		await act(async () => {
			root.render(<Inspector />);
		});
		expect(host.textContent).toContain(
			"An edit changes all 2 selected (Channel).",
		);
	});

	it("stores conditional defaults when enabling conical area_change or multi-row film_cooling", async () => {
		await renderNode("area_change", { model_type: "sharp" });
		const modelSel = selectByLabel("Model Type");
		act(() => {
			modelSel.value = "conical";
			modelSel.dispatchEvent(new Event("change", { bubbles: true }));
		});
		expect(useStore.getState().nodes[0].data.model_type).toBe("conical");
		expect(useStore.getState().nodes[0].data.length).toBe(0.1);

		await renderNode("film_cooling", { n_rows: 1 });
		const rowsInput = host.querySelector<HTMLInputElement>("#n_rows_n1");
		expect(rowsInput).not.toBeNull();
		typeAndBlur(rowsInput as HTMLInputElement, "2");
		expect(useStore.getState().nodes[0].data.n_rows).toBe(2);
		expect(useStore.getState().nodes[0].data.row_pitch).toBe(0.01);
	});
});
