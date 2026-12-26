/** @vitest-environment jsdom */
import { beforeEach, expect, it } from "vitest";
import useStore from "../store/useStore";
import { startUnitPreferences, UNITS_KEY } from "./unitPreferences";

const unit = () => useStore.getState().unitPreferences.pressure;
beforeEach(() => {
	window.localStorage.clear();
	useStore.getState().setPressureUnit("bar");
});

it("keeps the units over a reload", () => {
	startUnitPreferences(useStore)();
	expect(unit()).toBe("bar");
	const stop = startUnitPreferences(useStore);
	useStore.getState().setPressureUnit("kPa");
	stop();
	useStore.getState().setPressureUnit("bar");
	startUnitPreferences(useStore)();
	expect(unit()).toBe("kPa");
});

it("ignores a unit it does not know and a broken record", () => {
	for (const bad of ['{"pressure":"psi"}', "{", "null", "3"]) {
		window.localStorage.setItem(UNITS_KEY, bad);
		startUnitPreferences(useStore)();
		expect(unit()).toBe("bar");
	}
});
