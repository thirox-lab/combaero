import { useEffect } from "react";
import {
	Handle,
	type NodeProps,
	Position,
	useUpdateNodeInternals,
} from "reactflow";
import useStore from "../../store/useStore";
import { handleStyle, rotPos } from "../../utils/nodeUtils";
import { formatPressure } from "../../utils/pressure";
import NodeIcon from "../NodeIcon";
import CardName from "./CardName";
import { useNodeDisplayName } from "./useNodeDisplayName";

const PressureBoundaryNode = ({ id, data, selected }: NodeProps) => {
	const unit = useStore((s) => s.unitPreferences.pressure);
	const rotation = data.rotation || 0;
	const updateNodeInternals = useUpdateNodeInternals();
	const textRotation = rotation === 90 || rotation === 180 ? 180 : 0;
	const displayName = useNodeDisplayName(id, "pressure_boundary", data);

	// biome-ignore lint/correctness/useExhaustiveDependencies: rotation triggers handle re-measurement
	useEffect(() => {
		updateNodeInternals(id);
	}, [id, rotation, updateNodeInternals]);

	return (
		<div
			className={`shadow-md rounded border-2 bg-stone-50 flex items-center gap-2 px-4 py-2 ${
				selected ? "border-blue-500 shadow-blue-100" : "border-stone-400"
			}`}
			style={{
				width: 128,
				height: 56,
				transform: `rotate(${rotation}deg)`,
				transformOrigin: "center center",
			}}
		>
			<NodeIcon type="pressure_boundary" size={20} className="shrink-0" />

			<div
				className="flex flex-col items-start min-w-0 overflow-hidden"
				style={{ transform: `rotate(${textRotation}deg)` }}
			>
				<CardName
					name={displayName}
					className="text-[10px] text-gray-600 uppercase"
				/>
				<div className="text-[10px] text-gray-500 font-mono whitespace-nowrap truncate max-w-full">
					{formatPressure(data.Pt, unit, 2)} {unit}
				</div>
			</div>

			<Handle
				type="source"
				position={rotPos(Position.Right, rotation)}
				style={handleStyle(Position.Right, rotation)}
				id="flow-source"
			/>
			<Handle
				type="target"
				position={rotPos(Position.Left, rotation)}
				style={handleStyle(Position.Left, rotation)}
				id="flow-target"
			/>
		</div>
	);
};

export default PressureBoundaryNode;
