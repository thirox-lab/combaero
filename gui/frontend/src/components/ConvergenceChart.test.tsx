/** @vitest-environment jsdom */
import { act } from "react";
import { createRoot, type Root } from "react-dom/client";
import { afterEach, beforeEach, describe, expect, it } from "vitest";
import ConvergenceChart, { type ConvergencePoint } from "./ConvergenceChart";

(
	globalThis as { IS_REACT_ACT_ENVIRONMENT?: boolean }
).IS_REACT_ACT_ENVIRONMENT = true;

let host: HTMLDivElement;
let root: Root;

beforeEach(() => {
	host = document.createElement("div");
	document.body.appendChild(host);
	root = createRoot(host);
});

afterEach(() => {
	act(() => root.unmount());
	host.remove();
});

const draw = (history: ConvergencePoint[]) =>
	act(() =>
		root.render(<ConvergenceChart history={history} onClose={() => {}} />),
	);

const heights = () =>
	(host.querySelector("polyline")?.getAttribute("points") ?? "")
		.split(" ")
		.map((p) => Number(p.split(",")[1]));

const kept: ConvergencePoint[] = [
	{ eval: 0, t: 0, norm: 100, best: 100 },
	{ eval: 1, t: 1, norm: 1, best: 1 },
];

describe("ConvergenceChart", () => {
	it("draws the best so far, and a worse point as a dot", () => {
		draw([...kept, { eval: 2, t: 2, norm: 1e6, best: 1 }]);
		const y = heights();
		expect(y).toHaveLength(3);
		expect(y[2]).toBe(y[1]);
		expect(host.querySelectorAll("circle")).toHaveLength(1);
		expect(host.textContent).toContain("other points tried");
	});

	it("draws the norm itself for a result saved without a best", () => {
		draw(kept.map(({ eval: e, t, norm }) => ({ eval: e, t, norm })));
		const y = heights();
		expect(y).toHaveLength(2);
		expect(y[1]).toBeGreaterThan(y[0]);
		expect(host.querySelectorAll("circle")).toHaveLength(0);
	});
});
