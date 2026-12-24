/** @vitest-environment jsdom */
import { act } from "react";
import { createRoot, type Root } from "react-dom/client";
import { afterEach, beforeEach, describe, expect, it, vi } from "vitest";
import SurfaceEnhancementInspector from "./SurfaceEnhancementInspector";

// #1564: a stored 0 was shown as the field's fallback (`value || fallback`)
// while the network kept the 0.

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

const ZEROS: Record<string, string[]> = {
	ribbed: ["smooth_wall_Nu_multiplier"],
	dimpled: ["d_Dh", "h_d", "S_d"],
	pin_fin: ["pin_diameter", "S_D", "X_D", "N_rows", "channel_height", "k_pin"],
	impingement: ["d_jet", "xn_d", "yn_d", "z_d"],
	single_jet_impingement: ["d_jet"],
};

describe("SurfaceEnhancementInspector", () => {
	it.each(Object.entries(ZEROS))(
		"shows a stored 0 of %s as 0",
		(type, keys) => {
			const values = Object.fromEntries(keys.map((k) => [k, 0]));
			act(() => {
				root.render(
					<SurfaceEnhancementInspector
						surface={{ type, ...values } as never}
						onChange={vi.fn()}
					/>,
				);
			});
			const shown = Array.from(host.querySelectorAll("input"))
				.filter((i) => i.type !== "checkbox")
				.map((i) => i.value);
			expect(shown.filter((v) => v === "0")).toHaveLength(keys.length);
		},
	);

	it("ties each label to its field without an id", () => {
		act(() => {
			root.render(
				<SurfaceEnhancementInspector
					surface={{ type: "dimpled" }}
					onChange={vi.fn()}
				/>,
			);
		});
		const fields = Array.from(host.querySelectorAll("input"));
		expect(fields.length).toBeGreaterThan(2);
		for (const f of fields) expect(f.labels).toHaveLength(1);
	});
});
