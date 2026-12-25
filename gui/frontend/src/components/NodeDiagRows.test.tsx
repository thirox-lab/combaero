/** @vitest-environment jsdom */
import { act } from "react";
import { createRoot, type Root } from "react-dom/client";
import { afterEach, beforeEach, describe, expect, it } from "vitest";
import useStore from "../store/useStore";
import { REFUSED_ROOT_KEY } from "../utils/diagnostics";
import { CardStatusTag, NodeDiagRows } from "./NodeDiagRows";

(
	globalThis as { IS_REACT_ACT_ENVIRONMENT?: boolean }
).IS_REACT_ACT_ENVIRONMENT = true;

let host: HTMLDivElement;
let root: Root;

beforeEach(() => {
	host = document.createElement("div");
	document.body.appendChild(host);
	root = createRoot(host);
	useStore.setState({ cardRows: {} });
});

afterEach(() => {
	act(() => root.unmount());
	host.remove();
});

describe("NodeDiagRows and CardStatusTag", () => {
	it("shows numbers without a failure tag on a converged solve", () => {
		const converged = { m_dot: 0.42, success: true };
		act(() => {
			root.render(
				<NodeDiagRows kind="channel" result={converged} maxRows={1} />,
			);
		});
		expect(host.textContent).toContain("0.4200");
		expect(host.textContent).not.toContain("[failed]");
		expect(host.textContent).not.toContain("[refused]");
	});

	it("keeps numbers visible and marks them [failed] on a failed solve", () => {
		const failed = { m_dot: 0.42, success: false };
		act(() => {
			root.render(<NodeDiagRows kind="channel" result={failed} maxRows={1} />);
		});
		expect(host.textContent).toContain("0.4200");
		expect(host.textContent).toContain("[failed]");
	});

	it("marks refused roots as [refused] and renders standalone CardStatusTag", () => {
		const refused = {
			m_dot: 0.42,
			success: false,
			[REFUSED_ROOT_KEY]: true,
		};
		act(() => {
			root.render(<CardStatusTag result={refused} />);
		});
		expect(host.textContent).toContain("[refused]");
	});
});
