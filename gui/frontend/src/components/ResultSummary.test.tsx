/** @vitest-environment jsdom */
import { act } from "react";
import { createRoot, type Root } from "react-dom/client";
import { afterEach, beforeEach, expect, it } from "vitest";
import useStore from "../store/useStore";
import ResultSummary from "./ResultSummary";

(
	globalThis as { IS_REACT_ACT_ENVIRONMENT?: boolean }
).IS_REACT_ACT_ENVIRONMENT = true;

let host: HTMLDivElement;
let root: Root;
beforeEach(() => {
	host = document.createElement("div");
	root = createRoot(host);
});
afterEach(() => {
	act(() => root.unmount());
	useStore.getState().setPressureUnit("bar");
});

const result = {
	success: true,
	m_dot: 0.2,
	Pt_in: 2e5,
	Pt_out: 1.5e5,
	dP: 5e4,
};
const show = (data: any, solveResults: any = { success: true }) => {
	act(() =>
		root.render(
			<ResultSummary kind="channel" data={data} solveResults={solveResults} />,
		),
	);
	return host.textContent ?? "";
};

it("shows the main results in the chosen pressure unit", () => {
	expect(show({ result })).toContain("2.000 bar");
	act(() => useStore.getState().setPressureUnit("kPa"));
	expect(host.textContent).toContain("0.2000 kg/s");
	expect(host.textContent).toContain("200.0 kPa");
});

it("shows nothing before a solve", () => {
	expect(show({})).toBe("");
});

it("says so when the solve was not accepted", () => {
	const text = show(
		{ result: { ...result, success: false } },
		{ success: false },
	);
	expect(text).toMatch(/converge/i);
});
