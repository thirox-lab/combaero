/** @vitest-environment jsdom */
import { act } from "react";
import { createRoot, type Root } from "react-dom/client";
import { afterEach, beforeEach, describe, expect, it, vi } from "vitest";
import NumericInput from "./NumericInput";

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
});

afterEach(() => {
	act(() => root.unmount());
	host.remove();
});

function typeText(input: HTMLInputElement, text: string): void {
	act(() => {
		setInputValue.call(input, text);
		input.dispatchEvent(new Event("input", { bubbles: true }));
	});
}

function typeAndBlur(
	text: string,
	onChange: (v: number) => void,
	props: {
		value?: number | null;
		min?: number;
		max?: number;
		id?: string;
	} = {},
): HTMLInputElement {
	act(() => {
		root.render(
			<NumericInput
				value={props.value === undefined ? 4 : props.value}
				onChange={onChange}
				min={props.min}
				max={props.max}
				id={props.id}
			/>,
		);
	});
	const input = host.querySelector("input") as HTMLInputElement;
	act(() => {
		input.focus();
	});
	typeText(input, text);
	act(() => {
		input.blur();
	});
	return input;
}

describe("NumericInput parsing and validation", () => {
	it.each(["Infinity", "1e999", "-Infinity"])(
		"refuses non-finite %s without calling onChange",
		(text) => {
			const onChange = vi.fn();
			const input = typeAndBlur(text, onChange);
			expect(onChange).not.toHaveBeenCalled();
			expect(input.getAttribute("aria-invalid")).toBe("true");
			expect(host.querySelector('[role="alert"]')?.textContent).toBeTruthy();
		},
	);

	it.each([
		["0,05", 0.05],
		["300,5", 300.5],
		["2e-4", 2e-4],
		["6", 6],
	])("commits %s as %s", (text, expected) => {
		const onChange = vi.fn();
		const input = typeAndBlur(text, onChange);
		expect(onChange).toHaveBeenCalledTimes(1);
		expect(onChange).toHaveBeenLastCalledWith(expected);
		expect(input.getAttribute("aria-invalid")).toBeNull();
		expect(host.querySelector('[role="alert"]')).toBeNull();
	});

	it.each(["1 000", "2e", "2e-", "1,2.3", "12abc"])(
		"refuses %s, keeps text marked with reason, and preserves last good value",
		(text) => {
			const onChange = vi.fn();
			const input = typeAndBlur(text, onChange);
			expect(onChange).not.toHaveBeenCalled();
			expect(input.value).toBe(text);
			expect(input.getAttribute("aria-invalid")).toBe("true");
			expect(host.querySelector('[role="alert"]')?.textContent).toBeTruthy();
		},
	);

	it("does not store mantissa while typing a scientific exponent", () => {
		const onChange = vi.fn();
		act(() => {
			root.render(<NumericInput value={1} onChange={onChange} />);
		});
		const input = host.querySelector("input") as HTMLInputElement;
		act(() => {
			input.focus();
		});
		for (const step of ["2", "2e", "2e-"]) {
			typeText(input, step);
		}
		expect(onChange).not.toHaveBeenCalled();
		typeText(input, "2e-4");
		act(() => {
			input.blur();
		});
		expect(onChange).toHaveBeenCalledTimes(1);
		expect(onChange).toHaveBeenLastCalledWith(2e-4);
	});

	it("commits pending valid edit to the original node on unmount without blur", () => {
		const onChangeA = vi.fn();
		const onChangeB = vi.fn();
		act(() => {
			root.render(
				<NumericInput
					key="nodeA"
					id="L_nodeA"
					value={1}
					onChange={onChangeA}
				/>,
			);
		});
		const input = host.querySelector("input") as HTMLInputElement;
		act(() => {
			input.focus();
		});
		typeText(input, "2e-4");
		expect(onChangeA).not.toHaveBeenCalled();

		// Switch directly to another node without firing blur (as React Flow mousedown does).
		act(() => {
			root.render(
				<NumericInput
					key="nodeB"
					id="L_nodeB"
					value={5}
					onChange={onChangeB}
				/>,
			);
		});
		expect(onChangeA).toHaveBeenCalledTimes(1);
		expect(onChangeA).toHaveBeenLastCalledWith(2e-4);
		expect(onChangeB).not.toHaveBeenCalled();
		expect((host.querySelector("input") as HTMLInputElement).value).toBe("5");
	});

	it("commits pending valid edit to the original node when id changes without remount", () => {
		const onChangeA = vi.fn();
		const onChangeB = vi.fn();
		act(() => {
			root.render(<NumericInput id="L_nodeA" value={1} onChange={onChangeA} />);
		});
		const input = host.querySelector("input") as HTMLInputElement;
		act(() => {
			input.focus();
		});
		typeText(input, "2e-4");

		act(() => {
			root.render(<NumericInput id="L_nodeB" value={5} onChange={onChangeB} />);
		});
		expect(onChangeA).toHaveBeenCalledTimes(1);
		expect(onChangeA).toHaveBeenLastCalledWith(2e-4);
		expect(onChangeB).not.toHaveBeenCalled();
		expect((host.querySelector("input") as HTMLInputElement).value).toBe("5");
	});

	it("does not commit an incomplete exponent on unmount", () => {
		const onChangeA = vi.fn();
		const onChangeB = vi.fn();
		act(() => {
			root.render(
				<NumericInput
					key="nodeA"
					id="L_nodeA"
					value={1}
					onChange={onChangeA}
				/>,
			);
		});
		const input = host.querySelector("input") as HTMLInputElement;
		act(() => {
			input.focus();
		});
		typeText(input, "2e-");
		expect(onChangeA).not.toHaveBeenCalled();

		act(() => {
			root.render(
				<NumericInput
					key="nodeB"
					id="L_nodeB"
					value={5}
					onChange={onChangeB}
				/>,
			);
		});
		expect(onChangeA).not.toHaveBeenCalled();
		expect(onChangeB).not.toHaveBeenCalled();
	});

	it("selects its content on focus", () => {
		const onChange = vi.fn();
		act(() => {
			root.render(<NumericInput value={123.45} onChange={onChange} />);
		});
		const input = host.querySelector("input") as HTMLInputElement;
		const selectSpy = vi.spyOn(input, "select");
		act(() => {
			input.focus();
		});
		expect(selectSpy).toHaveBeenCalledTimes(1);
	});

	it("refuses out-of-range values instead of clamping them", () => {
		const onChange = vi.fn();
		const input = typeAndBlur("-5", onChange, { value: 2, min: 0 });
		expect(onChange).not.toHaveBeenCalled();
		expect(input.value).toBe("-5");
		expect(input.getAttribute("aria-invalid")).toBe("true");
		expect(host.querySelector('[role="alert"]')?.textContent).toContain(">= 0");
	});
});
