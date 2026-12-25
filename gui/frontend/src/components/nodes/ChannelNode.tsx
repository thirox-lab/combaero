import { useEffect } from "react";
import {
	Handle,
	type NodeProps,
	Position,
	useUpdateNodeInternals,
} from "reactflow";
import useStore from "../../store/useStore";
import { cardBorderClass, hasCardResult } from "../../utils/cardStatus";
import { inheritedField } from "../../utils/inheritance";
import { handleStyle, rotPos } from "../../utils/nodeUtils";
import { formatGeneric } from "../../utils/quantities";
import { NodeDiagRows } from "../NodeDiagRows";
import NodeIcon from "../NodeIcon";
import CardName from "./CardName";
import { useNodeDisplayName } from "./useNodeDisplayName";

const ChannelNode = ({ id, data, selected }: NodeProps) => {
	const rotation = data.rotation || 0;
	const hasResult = hasCardResult(data.result);
	const updateNodeInternals = useUpdateNodeInternals();
	const textRotation = rotation === 90 || rotation === 180 ? 180 : 0;
	const displayName = useNodeDisplayName(id, "channel", data);
	// An unset D is inherited: show the solver's value greyed (#559), or
	// amber when nothing could be inherited and the default stands (#570).
	const previewItems = useStore((s) => s.previewItems);
	const dField =
		data.D == null ? inheritedField(previewItems, id, "diameter") : undefined;
	const inheritedD = dField?.value;
	const isDefaultD = dField?.source === "default";

	// biome-ignore lint/correctness/useExhaustiveDependencies: rotation triggers handle re-measurement
	useEffect(() => {
		updateNodeInternals(id);
	}, [id, rotation, updateNodeInternals]);

	return (
		<div
			className={`shadow-md rounded border-2 bg-white flex items-center gap-2 px-3 py-1 ${cardBorderClass(selected, data.result)}`}
			style={{
				width: 140,
				height: 56,
				transform: `rotate(${rotation}deg)`,
				transformOrigin: "center center",
			}}
		>
			<div className="flex items-center justify-center p-1 bg-stone-100 rounded shrink-0">
				<NodeIcon type="channel" size={14} />
			</div>

			<div
				className="flex flex-col items-start flex-1 min-w-0 overflow-hidden"
				style={{ transform: `rotate(${textRotation}deg)` }}
			>
				<CardName
					name={displayName}
					className="text-[10px] uppercase leading-none"
				/>
				<span className="text-[9px] font-mono text-gray-500 whitespace-nowrap truncate max-w-full">
					L:{typeof data.L === "number" ? formatGeneric(data.L) : data.L} D:
					{data.D != null ? (
						typeof data.D === "number" ? (
							formatGeneric(data.D)
						) : (
							data.D
						)
					) : inheritedD != null ? (
						<span className={isDefaultD ? "text-amber-600" : "text-gray-400"}>
							{Number(inheritedD.toPrecision(3))}
						</span>
					) : (
						<span className="text-amber-600">?</span>
					)}
				</span>
				{hasResult && (
					<NodeDiagRows kind="channel" result={data.result} maxRows={1} />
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

export default ChannelNode;
