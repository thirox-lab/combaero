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
import { useNodeDisplayName } from "./useNodeDisplayName";

const MomentumChamberNode = ({ id, data, selected }: NodeProps) => {
	const rotation = data.rotation || 0;
	const hasResult = hasCardResult(data.result);
	const updateNodeInternals = useUpdateNodeInternals();
	const textRotation = rotation === 90 || rotation === 180 ? 180 : 0;
	const displayName = useNodeDisplayName(id, "momentum_chamber", data);

	// biome-ignore lint/correctness/useExhaustiveDependencies: rotation triggers handle re-measurement
	useEffect(() => {
		updateNodeInternals(id);
	}, [id, rotation, updateNodeInternals]);

	return (
		<div
			className={`shadow-md rounded border-2 bg-white flex items-center gap-2 px-3 py-2 ${cardBorderClass(
				selected,
				data.result,
				{ solved: "border-blue-500" },
			)}`}
			style={{
				width: 160,
				height: 72,
				transform: `rotate(${rotation}deg)`,
				transformOrigin: "center center",
			}}
		>
			<div className="flex items-center justify-center rounded-full w-8 h-8 bg-blue-50 p-1.5 shrink-0">
				<NodeIcon type="momentum_chamber" size={16} />
			</div>

			<div
				className="flex flex-col items-center flex-1 min-w-0"
				style={{ transform: `rotate(${textRotation}deg)` }}
			>
				<CardName name={displayName} className="text-xs" />
				{hasResult && (
					<NodeDiagRows kind="momentum_chamber" result={data.result} />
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
			<div
				className="absolute -top-3 left-1/2 -translate-x-1/2 text-[7px] font-extrabold leading-none select-none pointer-events-none bg-white/70 rounded-sm px-0.5 text-orange-400"
				style={{ transform: `rotate(${-rotation}deg)` }}
			>
				q
			</div>
			<div
				className="absolute -bottom-3 left-1/2 -translate-x-1/2 text-[7px] font-extrabold leading-none select-none pointer-events-none bg-white/70 rounded-sm px-0.5 text-orange-400"
				style={{ transform: `rotate(${-rotation}deg)` }}
			>
				q
			</div>

			{/* Flow handles */}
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
			{/* Side streams (#471): a merge chamber's further inflows. The flow
			    handle on the left is the MAIN inlet and sets the axis and area. */}
			<Handle
				type="target"
				position={rotPos(Position.Top, rotation)}
				style={{ ...handleStyle(Position.Top, rotation), left: "22%" }}
				id="side-target"
				title="Side stream (merge)"
			/>
			<div
				className="absolute -top-3 text-[7px] font-extrabold leading-none select-none pointer-events-none bg-white/70 rounded-sm px-0.5 text-purple-500"
				style={{ left: "17%", transform: `rotate(${-rotation}deg)` }}
			>
				s
			</div>
			<Handle
				type="target"
				position={rotPos(Position.Top, rotation)}
				style={handleStyle(Position.Top, rotation)}
				id="thermal-target"
			/>
			<Handle
				type="source"
				position={rotPos(Position.Bottom, rotation)}
				style={handleStyle(Position.Bottom, rotation)}
				id="thermal-source"
			/>
		</div>
	);
};

export default MomentumChamberNode;
