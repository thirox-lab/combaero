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

// Impingement array, channel exit (#465): ONE configuration. The backend
// expands it into the row chain and reports the rows back under this id.
// The "b" handle at the upstream end takes an initial (bypass) crossflow
// (#467); unwired, that end of the gap is closed.
const ImpingementArrayNode = ({ id, data, selected }: NodeProps) => {
	const rotation = data.rotation || 0;
	const hasResult = hasCardResult(data.result);
	const updateNodeInternals = useUpdateNodeInternals();
	const textRotation = rotation === 90 || rotation === 180 ? 180 : 0;
	const displayName = useNodeDisplayName(id, "impingement_array", data);

	// biome-ignore lint/correctness/useExhaustiveDependencies: rotation triggers handle re-measurement
	useEffect(() => {
		updateNodeInternals(id);
	}, [id, rotation, updateNodeInternals]);

	return (
		<div
			className={`shadow-sm rounded bg-stone-50 border-2 flex items-center gap-2 px-3 py-1 ${cardBorderClass(selected, data.result)}`}
			style={{
				width: 172,
				height: 48,
				transform: `rotate(${rotation}deg)`,
				transformOrigin: "center center",
			}}
		>
			<div className="flex items-center justify-center p-1 bg-white rounded border border-stone-200 shrink-0">
				<NodeIcon type="impingement_array" size={12} />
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
					{data.n_rows ?? 10} rows, d{" "}
					{((data.d_jet ?? 0.00254) * 1000).toFixed(2)} mm
				</div>
				{hasResult && (
					<NodeDiagRows
						kind="impingement_array"
						result={data.result}
						maxRows={1}
					/>
				)}
			</div>

			<div
				className="absolute -left-3 text-[7px] font-extrabold leading-none select-none pointer-events-none bg-white/70 rounded-sm px-0.5 text-blue-500"
				style={{ top: "calc(35% - 4px)", transform: `rotate(${-rotation}deg)` }}
			>
				i
			</div>
			<div
				className="absolute -left-3 text-[7px] font-extrabold leading-none select-none pointer-events-none bg-white/70 rounded-sm px-0.5 text-purple-500"
				style={{ top: "calc(80% - 4px)", transform: `rotate(${-rotation}deg)` }}
			>
				b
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
				style={{
					...handleStyle(Position.Left, rotation),
					top: "calc(35% - 6px)",
				}}
				id="flow-target"
				title="Jet supply plenum"
			/>
			<Handle
				type="target"
				position={rotPos(Position.Left, rotation)}
				style={{
					...handleStyle(Position.Left, rotation),
					top: "calc(80% - 6px)",
				}}
				id="port-bypass-target"
				title="Bypass (initial crossflow) into the gap's upstream end; unwired = closed end"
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

export default ImpingementArrayNode;
