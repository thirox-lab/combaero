import { renderToStaticMarkup } from "react-dom/server";
import { describe, expect, it } from "vitest";
import CardName from "./CardName";

describe("CardName", () => {
	it("cuts the type and keeps the number", () => {
		const html = renderToStaticMarkup(<CardName name="Pressure Boundary 12" />);
		expect(html).toContain('<span class="truncate">Pressure Boundary</span>');
		expect(html).toContain('<span class="shrink-0"> 12</span>');
		expect(html).toContain('title="Pressure Boundary 12"');
	});

	it("leaves a name without a number whole", () => {
		const html = renderToStaticMarkup(<CardName name="Casing" />);
		expect(html).toContain('<span class="truncate">Casing</span></span>');
	});
});
