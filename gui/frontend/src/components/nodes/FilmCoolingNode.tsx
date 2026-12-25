import { useEffect } from "react";
import {
	Handle,
	type NodeProps,
	Position,
	useUpdateNodeInternals,
} from "reactflow";
import { cardBorderClass, hasCardResult } from "../../utils/cardStatus";
import { handleStyle, rotPos } from "../../utils/nodeUtils";
import { NodeDiagRows } from "../NodeDiagRows";
import NodeIcon from "../NodeIcon";
import CardName from "./CardName";
import { FilmHandle } from "./FilmHandle";
import { useNodeDisplayName } from "./useNodeDisplayName";

// Film-cooling holes (#386): coolant in, into the gas out. The node owns no
// wall, so it has no thermal handles: a thermal wall on the gas duct
// downstream names it as its film. Dragging from the "f" handle onto that
// wall's label box sets it (NetworkCanvas); it never makes an edge.
const FilmCoolingNode = ({ id, data, selected }: NodeProps) => {
	const rotation = data.rotation || 0;
	const hasResult = hasCardResult(data.result);
	const updateNodeInternals = useUpdateNodeInternals();
	const textRotation = rotation === 90 || rotation === 180 ? 180 : 0;
	const displayName = useNodeDisplayName(id, "film_cooling", data);
	const nHoles = (data.n_rows ?? 1) * (data.holes_per_row ?? 20);

	// biome-ignore lint/correctness/useExhaustiveDependencies: rotation triggers handle re-measurement
	useEffect(() => {
		updateNodeInternals(id);
	}, [id, rotation, updateNodeInternals]);

	return (
		<div
			className={`shadow-sm rounded bg-stone-50 border-2 flex items-center gap-2 px-3 py-1 ${cardBorderClass(selected, data.result)}`}
			style={{
				width: 140,
				height: 48,
				transform: `rotate(${rotation}deg)`,
				transformOrigin: "center center",
			}}
		>
			<div className="flex items-center justify-center p-1 bg-white rounded border border-stone-200 shrink-0">
				<NodeIcon type="film_cooling" size={12} />
			</div>

			<div
				className="flex flex-col items-start flex-1 min-w-0 overflow-hidden"
				style={{ transform: `rotate(${textRotation}deg)` }}
			>
				<CardName
					name={displayName}
					className="text-[10px] uppercase leading-none"
				/>
				<div className="text-[9px] font-mono text-gray-500 whitespace-nowrap truncate max-w-full">
					{nHoles} {data.hole_type === "cylindrical" ? "cyl." : "shaped"}
				</div>
				{hasResult && (
					<NodeDiagRows kind="film_cooling" result={data.result} maxRows={1} />
				)}
			</div>

			<div
				className="absolute -left-3 top-1/2 -translate-y-1/2 text-[7px] font-extrabold leading-none select-none pointer-events-none bg-white/70 rounded-sm px-0.5 text-blue-500"
				style={{ transform: `rotate(${-rotation}deg)` }}
			>
				i
			</div>
			<div
				className="absolute -right-3 top-1/2 -translate-y-1/2 text-[7px] font-extrabold leading-none select-none pointer-events-none bg-white/70 rounded-sm px-0.5 text-green-500"
				style={{ transform: `rotate(${-rotation}deg)` }}
			>
				o
			</div>

			<Handle
				type="target"
				position={rotPos(Position.Left, rotation)}
				style={handleStyle(Position.Left, rotation)}
				id="flow-target"
			/>
			<Handle
				type="source"
				position={rotPos(Position.Right, rotation)}
				style={handleStyle(Position.Right, rotation)}
				id="flow-source"
			/>
			<FilmHandle rotation={rotation} />
		</div>
	);
};

export default FilmCoolingNode;
