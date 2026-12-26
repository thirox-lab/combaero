/** The one pressure unit the whole interface shows and takes (store
 *  `unitPreferences.pressure`). Stored values and requests stay in Pa. */
export const PRESSURE_SCALE = {
	bar: 1e5,
	kPa: 1e3,
	MPa: 1e6,
	Pa: 1,
} as const;
export type PressureUnit = keyof typeof PRESSURE_SCALE;
export const PRESSURE_UNITS = Object.keys(PRESSURE_SCALE) as PressureUnit[];

/** Rounds off what the division adds: 101325 Pa reads 1.01325 bar. */
const clean = (v: number): number => Number(v.toPrecision(14));

export const fromPa = (pa: number, unit: PressureUnit): number =>
	clean(pa / PRESSURE_SCALE[unit]);
export const toPa = (v: number, unit: PressureUnit): number =>
	clean(v * PRESSURE_SCALE[unit]);

/** `pa` in `unit`, to the resolution `barDecimals` decimals give in bar. */
export const formatPressure = (
	pa: number,
	unit: PressureUnit,
	barDecimals: number,
): string => {
	const shift = Math.round(Math.log10(PRESSURE_SCALE[unit] / 1e5));
	return (pa / PRESSURE_SCALE[unit]).toFixed(Math.max(barDecimals + shift, 0));
};
