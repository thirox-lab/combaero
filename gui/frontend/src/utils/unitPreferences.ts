/** The viewer's units, kept in this browser (not in the project file). Storage
 *  can be blocked or full (see autosave.ts): the units then last the session. */
import type { RFState } from "../store/useStore";
import { PRESSURE_UNITS } from "./pressure";

export const UNITS_KEY = "combaero.units.v1";
type Units = RFState["unitPreferences"];
const ALLOWED: { [K in keyof Units]: readonly Units[K][] } = {
	pressure: PRESSURE_UNITS,
	length: ["m", "mm"],
	area: ["m²", "mm²"],
	rotSpeed: ["rpm", "Hz"],
};

const readUnits = (): Partial<Units> => {
	try {
		const saved = JSON.parse(window.localStorage.getItem(UNITS_KEY) ?? "{}");
		return Object.fromEntries(
			Object.entries(ALLOWED).flatMap(([k, allowed]) =>
				(allowed as readonly unknown[]).includes(saved?.[k])
					? [[k, saved[k]]]
					: [],
			),
		);
	} catch {
		return {};
	}
};

/** Take the kept units, then keep every change. Returns a stop function. */
export const startUnitPreferences = (store: {
	getState: () => RFState;
	setState: (partial: Partial<RFState>) => void;
	subscribe: (l: (s: RFState, prev: RFState) => void) => () => void;
}): (() => void) => {
	store.setState({
		unitPreferences: { ...store.getState().unitPreferences, ...readUnits() },
	});
	return store.subscribe((s, prev) => {
		if (s.unitPreferences === prev.unitPreferences) return;
		try {
			window.localStorage.setItem(UNITS_KEY, JSON.stringify(s.unitPreferences));
		} catch {
			// Kept for the session only.
		}
	});
};
