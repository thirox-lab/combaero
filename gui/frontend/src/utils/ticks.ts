/** Round axis ticks (1, 2 or 5 times a power of ten) that span the values. */
export const niceTicks = (lo: number, hi: number, about = 5): number[] => {
	let [a, b] = [lo, hi];
	if (a === b) {
		const pad = Math.abs(a) * 0.01 || 1;
		[a, b] = [a - pad, b + pad];
	}
	const raw = (b - a) / about;
	const power = 10 ** Math.floor(Math.log10(raw));
	const step = [1, 2, 5, 10].map((m) => m * power).find((s) => s >= raw) ?? raw;
	const first = Math.floor(a / step + 1e-9);
	const last = Math.ceil(b / step - 1e-9);
	return Array.from({ length: last - first + 1 }, (_, i) =>
		Number(((first + i) * step).toPrecision(12)),
	);
};
