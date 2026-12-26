import { useState } from "react";
import { niceTicks } from "../utils/ticks";

const W = 620;
const H = 260;
const PAD = { top: 12, right: 16, bottom: 40, left: 64 };
const PW = W - PAD.left - PAD.right;
const PH = H - PAD.top - PAD.bottom;

/** One output over the swept input. A failed point leaves a gap in the line
 *  and a mark on the axis. */
const SweepChart = ({
	points,
	xLabel,
	yLabel,
	formatX,
	formatY,
}: {
	points: { x: number; y: number | null }[];
	xLabel: string;
	yLabel: string;
	formatX: (v: number) => string;
	formatY: (v: number) => string;
}) => {
	const [hover, setHover] = useState<number | null>(null);
	const solved = points.flatMap((p) => (p.y === null ? [] : [p.y]));
	if (points.length === 0 || solved.length === 0) return null;
	const xs = points.map((p) => p.x);
	const xTicks = niceTicks(Math.min(...xs), Math.max(...xs));
	const yTicks = niceTicks(Math.min(...solved), Math.max(...solved));
	const scale = (ticks: number[], at: number, size: number) => (v: number) =>
		at + ((v - ticks[0]) / (ticks[ticks.length - 1] - ticks[0])) * size;
	const px = scale(xTicks, PAD.left, PW);
	const py = scale(yTicks, PAD.top + PH, -PH);
	const line = points
		.map((p, i) => {
			if (p.y === null) return "";
			const start = i === 0 || points[i - 1].y === null;
			return `${start ? "M" : "L"}${px(p.x).toFixed(1)},${py(p.y).toFixed(1)}`;
		})
		.join(" ");
	const at = hover === null ? undefined : points[hover];

	const onMove = (e: React.PointerEvent<SVGSVGElement>) => {
		const box = e.currentTarget.getBoundingClientRect();
		const x = ((e.clientX - box.left) / box.width) * W;
		let best = 0;
		points.forEach((p, i) => {
			if (Math.abs(px(p.x) - x) < Math.abs(px(points[best].x) - x)) best = i;
		});
		setHover(best);
	};

	return (
		<div className="relative">
			<svg
				viewBox={`0 0 ${W} ${H}`}
				className="block w-full"
				role="img"
				aria-label={`${yLabel} over ${xLabel}`}
				onPointerMove={onMove}
				onPointerLeave={() => setHover(null)}
			>
				{yTicks.map((t) => (
					<g key={t}>
						<line
							x1={PAD.left}
							x2={PAD.left + PW}
							y1={py(t)}
							y2={py(t)}
							stroke="#e7e5e4"
						/>
						<text
							x={PAD.left - 6}
							y={py(t)}
							textAnchor="end"
							dominantBaseline="middle"
							fontSize={10}
							fill="#78716c"
						>
							{t}
						</text>
					</g>
				))}
				{xTicks.map((t) => (
					<text
						key={t}
						x={px(t)}
						y={PAD.top + PH + 14}
						textAnchor="middle"
						fontSize={10}
						fill="#78716c"
					>
						{t}
					</text>
				))}
				<text
					x={PAD.left + PW / 2}
					y={H - 6}
					textAnchor="middle"
					fontSize={11}
					fill="#57534e"
				>
					{xLabel}
				</text>
				{at && (
					<line
						x1={px(at.x)}
						x2={px(at.x)}
						y1={PAD.top}
						y2={PAD.top + PH}
						stroke="#a8a29e"
						strokeDasharray="3 3"
					/>
				)}
				<path d={line} fill="none" stroke="#ea580c" strokeWidth={2} />
				{points.map((p, i) =>
					p.y === null ? (
						<text
							key={p.x}
							x={px(p.x)}
							y={PAD.top + PH - 3}
							textAnchor="middle"
							fontSize={11}
							fontWeight="bold"
							fill="#dc2626"
						>
							×
						</text>
					) : (
						<circle
							key={p.x}
							cx={px(p.x)}
							cy={py(p.y)}
							r={i === hover ? 5 : points.length > 60 ? 2 : 4}
							fill="#ea580c"
							stroke="white"
							strokeWidth={1.5}
						/>
					),
				)}
			</svg>
			{at && (
				<div
					className="absolute top-1 pointer-events-none rounded border border-stone-200 bg-white px-2 py-1 text-[11px] shadow-sm whitespace-nowrap"
					style={
						px(at.x) > W / 2
							? { right: `${100 - (100 * px(at.x)) / W + 1.5}%` }
							: { left: `${(100 * px(at.x)) / W + 1.5}%` }
					}
				>
					<div className="text-stone-500">{formatX(at.x)}</div>
					<div className="font-mono font-bold text-stone-800">
						{at.y === null ? "not solved" : formatY(at.y)}
					</div>
				</div>
			)}
		</div>
	);
};

export default SweepChart;
