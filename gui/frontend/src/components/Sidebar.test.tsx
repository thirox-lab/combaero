/** @vitest-environment jsdom */
import { act } from "react";
import { createRoot, type Root } from "react-dom/client";
import { afterEach, beforeEach, describe, expect, it, vi } from "vitest";
import useStore from "../store/useStore";
import Sidebar from "./Sidebar";

vi.mock("../api", () => ({
	checkContinuationAvailable: vi.fn().mockResolvedValue(false),
	exportResults: vi.fn(),
	isBackendReachable: vi.fn().mockResolvedValue(false),
	resolvePreview: vi.fn().mockResolvedValue({ items: {} }),
}));

(
	globalThis as { IS_REACT_ACT_ENVIRONMENT?: boolean }
).IS_REACT_ACT_ENVIRONMENT = true;

let host: HTMLDivElement;
let root: Root;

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
	vi.restoreAllMocks();
});

function pickFile(input: HTMLInputElement, file: File): void {
	Object.defineProperty(input, "files", {
		value: [file],
		configurable: true,
	});
	act(() => {
		input.dispatchEvent(new Event("change", { bubbles: true }));
	});
}

describe("Sidebar file loading", () => {
	it("asks before replacing a non-empty canvas and keeps it when declined", async () => {
		useStore.setState({
			nodes: [
				{ id: "existing", type: "plenum", position: { x: 0, y: 0 }, data: {} },
			],
			edges: [],
		});
		const confirmSpy = vi.spyOn(window, "confirm").mockReturnValue(false);
		const loadSpy = vi.spyOn(useStore.getState(), "loadNetwork");

		await act(async () => {
			root.render(<Sidebar />);
		});
		const fileInput = host.querySelector(
			'input[type="file"]',
		) as HTMLInputElement;
		const file = new File(
			[JSON.stringify({ nodes: [], edges: [] })],
			"other.json",
			{ type: "application/json" },
		);
		pickFile(fileInput, file);

		expect(confirmSpy).toHaveBeenCalledTimes(1);
		expect(confirmSpy.mock.calls[0][0]).toContain("other.json");
		expect(loadSpy).not.toHaveBeenCalled();
		expect(fileInput.value).toBe("");
	});

	it("resets the file input value so the same file can be loaded twice", async () => {
		const confirmSpy = vi.spyOn(window, "confirm").mockReturnValue(true);
		await act(async () => {
			root.render(<Sidebar />);
		});
		const fileInput = host.querySelector(
			'input[type="file"]',
		) as HTMLInputElement;
		const setValueSpy = vi.fn();
		Object.defineProperty(fileInput, "value", {
			get: () => "",
			set: setValueSpy,
			configurable: true,
		});
		const payload = JSON.stringify({
			nodes: [{ id: "n1", type: "plenum", position: { x: 0, y: 0 }, data: {} }],
			edges: [],
		});
		const file = new File([payload], "same.json", {
			type: "application/json",
		});

		pickFile(fileInput, file);
		expect(setValueSpy).toHaveBeenCalledWith("");
		expect(confirmSpy).not.toHaveBeenCalled();
	});
});
