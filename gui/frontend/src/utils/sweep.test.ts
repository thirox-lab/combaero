import type { Edge, Node } from "reactflow";
import { describe, expect, it, vi } from "vitest";
import type { NetworkGraph, SolveResponse } from "../api";
import {
	runSweep,
	type SweepPoint,
	sweepCsv,
	sweepItems,
	sweepOutputs,
	sweepSeries,
	sweepValues,
} from "./sweep";
import { niceTicks } from "./ticks";

const node = (id: string, type: string, data: any): Node => ({
	id,
	type,
	position: { x: 0, y: 0 },
	data,
});
const nodes = [
	node("pb", "pressure_boundary", { label: "Feed", Pt: 2e5, Tt: 300 }),
	node("ch", "channel", {
		label: 'Duct, "A"',
		L: 1,
		D: null,
		display_index: 1,
		rotation: 90,
		result: { m_dot: 9, success: true },
	}),
];
const edges: Edge[] = [];
const answer = (m_dot: number, success = true) =>
	({
		success,
		message: success ? "" : "no",
		node_results: {},
		element_results: { ch: { m_dot, success } },
	}) as unknown as SolveResponse;
const Pt = (g: NetworkGraph): number => g.nodes[0].data.Pt;
const seeded = (g: NetworkGraph): boolean => !!g.nodes[1].data.result;

const sweep = async (
	solve: (g: NetworkGraph) => Promise<SolveResponse>,
	stopped = () => false,
	solverSettings = {},
) => {
	const points: SweepPoint[] = [];
	await runSweep({
		nodes,
		edges,
		solverSettings,
		itemId: "pb",
		field: "Pt",
		values: [1, 2, 3],
		solve,
		onPoint: (p) => points.push(p),
		stopped,
	});
	return points;
};

describe("a sweep", () => {
	it("offers the ranges of an item, not its counts or its place", () => {
		const [pb, ch] = sweepItems(nodes, edges);
		expect(pb.fields.map((f) => f.key).sort()).toEqual(["Pt", "Tt"]);
		expect(ch.name).toBe('Duct, "A"');
		const keys = ch.fields.map((f) => f.key);
		expect(keys).toContain("L");
		expect(keys).not.toContain("rotation");
		expect(keys).not.toContain("D");
	});

	it("ends exactly where it was told to", () => {
		expect(sweepValues(0, 0.3, 4)[3]).toBe(0.3);
		expect(sweepValues(5, 1, 3)).toEqual([5, 3, 1]);
	});

	it("starts afresh, then from each last solution", async () => {
		const seeds: boolean[] = [];
		const points = await sweep(async (g) => {
			seeds.push(seeded(g));
			return answer(Pt(g));
		});
		expect(seeds).toEqual([false, true, true]);
		expect(points.map((p) => p.value)).toEqual([1, 2, 3]);
		expect(nodes[0].data.Pt).toBe(2e5);
	});

	it("solves a point afresh where the last solution does not lead to it", async () => {
		const solve = vi.fn(async (g: NetworkGraph) =>
			answer(Pt(g), !(seeded(g) && Pt(g) === 2)),
		);
		const points = await sweep(solve);
		expect(points.every((p) => p.results.success)).toBe(true);
		expect(solve).toHaveBeenCalledTimes(4);
	});

	it("goes on after a point that has no solution", async () => {
		const points = await sweep(async (g) => answer(Pt(g), Pt(g) !== 2));
		expect(sweepSeries(points, "ch", "m_dot")).toEqual([
			{ x: 1, y: 1 },
			{ x: 2, y: null },
			{ x: 3, y: 3 },
		]);
	});

	it("stops when told to", async () => {
		let n = 0;
		const points = await sweep(
			async (g) => {
				n++;
				return answer(Pt(g));
			},
			() => n >= 2,
		);
		expect(points).toHaveLength(1);
	});

	it("does not continue from the canvas's last solve", async () => {
		const used: string[] = [];
		await sweep(
			async (g) => {
				used.push(g.solver_settings?.init_strategy);
				return answer(1);
			},
			undefined,
			{ init_strategy: "continuation" },
		);
		expect(new Set(used)).toEqual(new Set(["default"]));
	});

	it("writes every output with its unit", async () => {
		const points = await sweep(async (g) => answer(Pt(g), Pt(g) !== 2));
		const items = sweepItems(nodes, edges);
		expect(sweepOutputs(points, "ch")).toEqual(["m_dot"]);
		expect(sweepCsv(points, items, "pb", "Pt")).toBe(
			'Feed.Pt [Pa],success,message,"Duct, ""A"".m_dot [kg/s]"\n1,true,,1\n2,false,no,\n3,true,,3\n',
		);
	});
});

describe("niceTicks", () => {
	it("spans the values in round steps", () => {
		expect(niceTicks(0.13, 0.87)).toEqual([0, 0.2, 0.4, 0.6, 0.8, 1]);
		expect(niceTicks(2e5, 2.4e5)).toEqual([2e5, 2.1e5, 2.2e5, 2.3e5, 2.4e5]);
	});
	it("has a range for a constant", () => {
		const t = niceTicks(3, 3);
		expect(t[0]).toBeLessThan(3);
		expect(t[t.length - 1]).toBeGreaterThan(3);
		expect(niceTicks(0, 0).length).toBeGreaterThan(1);
	});
});
