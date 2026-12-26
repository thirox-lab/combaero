/** @vitest-environment jsdom */
import type { Node } from "reactflow";
import { beforeEach, expect, it, vi } from "vitest";
import { solveNetwork } from "../api";
import useStore from "./useStore";

vi.mock("../api", async (original) => ({
	...(await original<typeof import("../api")>()),
	solveNetwork: vi.fn(),
}));

const store = () => useStore.getState();
const node = (id: string, type: string, data: any): Node => ({
	id,
	type,
	position: { x: 0, y: 0 },
	data,
});
let answer: (results: any) => void;
beforeEach(() => {
	vi.mocked(solveNetwork).mockReset();
	vi.mocked(solveNetwork).mockImplementation(
		() =>
			new Promise((resolve) => {
				answer = resolve;
			}),
	);
	useStore.setState({
		nodes: [
			node("a", "plenum", {}),
			node("p", "probe", { target_id: "a", slot1_key: "m_dot" }),
		],
		edges: [],
		solveResults: null,
		loadNotice: null,
		isSolving: false,
	});
});
const results = { success: true, node_results: { a: { success: true } } };

it("shows the result of the network it solved", async () => {
	const done = store().solve();
	expect(store().isSolving).toBe(true);
	answer(results);
	await done;
	expect(store().isSolving).toBe(false);
	expect(store().solveResults).toBe(results);
	expect(store().nodes[0].data.result).toBeDefined();
});

it("does not show it on a network edited meanwhile", async () => {
	const done = store().solve();
	store().updateNodeData("a", { D: 2 });
	answer(results);
	await done;
	expect(store().solveResults).toBeNull();
	expect(store().nodes[0].data.result).toBeUndefined();
	expect(store().loadNotice).toMatch(/edited while/);
});

it("shows it after a change of looks alone", async () => {
	const done = store().solve();
	store().updateNodeData("a", { label: "New" }, true);
	store().onNodesChange([
		{ id: "a", type: "position", position: { x: 50, y: 0 }, dragging: false },
	]);
	store().setProbeTarget("p", null);
	store().updateSolverSettings({ timeout: 90 });
	answer(results);
	await done;
	expect(store().solveResults).toBe(results);
	expect(store().nodes[0].data.label).toBe("New");
});

it("takes the regime for part of the network", async () => {
	const done = store().solve();
	const before = store().solverSettings.global_regime;
	store().updateSolverSettings({
		global_regime:
			before === "compressible" ? "incompressible" : "compressible",
	});
	answer(results);
	await done;
	expect(store().solveResults).toBeNull();
	store().updateSolverSettings({ global_regime: before });
});

it("solves once at a time", async () => {
	const done = store().solve();
	await store().solve();
	expect(solveNetwork).toHaveBeenCalledTimes(1);
	answer(results);
	await done;
});
