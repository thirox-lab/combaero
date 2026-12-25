import { useEffect } from "react";
import {
	Handle,
	type NodeProps,
	Position,
	useUpdateNodeInternals,
} from "reactflow";
import {
	cardBorderClass,
	hasCardResult,
	isCardFailed,
} from "../../utils/cardStatus";
import {
	formatHeat,
	HEAT_SOURCE_HANDLE,
	heatSourceSummary,
} from "../../utils/heatSource";
import { handleStyle, rotPos } from "../../utils/nodeUtils";
import { CardStatusTag } from "../NodeDiagRows";
import NodeIcon from "../NodeIcon";
import CardName from "./CardName";
import { useNodeDisplayName } from "./useNodeDisplayName";

/**
 * A heat source/sink (#792): an EnergyBoundary on the plenum, chamber or
 * combustor its one edge points at. The card shows what is set and, once
 * solved, the heat applied (the solved Q in an outlet-Tt mode).
 */
const HeatSourceNode = ({ id, data, selected }: NodeProps) => {
	const rotation = data.rotation || 0;
	const updateNodeInternals = useUpdateNodeInternals();
	const textRotation = rotation === 90 || rotation === 180 ? 180 : 0;
	const displayName = useNodeDisplayName(id, "heat_source", data);
	const result = data.result;
	const hasResult = hasCardResult(result);
	const failed = isCardFailed(result);

	// biome-ignore lint/correctness/useExhaustiveDependencies: rotation triggers handle re-measurement
	useEffect(() => {
		updateNodeInternals(id);
	}, [id, rotation, updateNodeInternals]);

	return (
		<div
			className={`shadow-md rounded border-2 bg-rose-50 flex items-center gap-2 px-3 py-2 ${cardBorderClass(
				selected,
				result,
				{ solved: "border-rose-400", idle: "border-rose-200" },
			)}`}
			style={{
				width: 150,
				height: 60,
				transform: `rotate(${rotation}deg)`,
				transformOrigin: "center center",
			}}
		>
			<NodeIcon type="heat_source" size={20} className="shrink-0" />
			<div
				className="flex flex-col items-start min-w-0"
				style={{ transform: `rotate(${textRotation}deg)` }}
			>
				<CardName
					name={displayName}
					className="text-[10px] text-gray-600 uppercase"
				/>
				<span className="text-[10px] text-stone-500 font-mono whitespace-nowrap truncate max-w-full">
					{heatSourceSummary(data)}
				</span>
				{hasResult && (
					<span
						className={`text-[10px] font-mono font-bold whitespace-nowrap truncate max-w-full ${
							failed ? "text-red-600" : "text-rose-700"
						}`}
					>
						<CardStatusTag result={result} />Q = {formatHeat(result.Q)}
					</span>
				)}
			</div>
			<Handle
				type="source"
				position={rotPos(Position.Right, rotation)}
				style={handleStyle(Position.Right, rotation)}
				id={HEAT_SOURCE_HANDLE}
			/>
		</div>
	);
};

export default HeatSourceNode;
