import { useEffect } from "react";
import {
	Handle,
	type NodeProps,
	Position,
	useUpdateNodeInternals,
} from "reactflow";
import { cardBorderClass, isCardFailed } from "../../utils/cardStatus";
import { FIELD_DEFAULTS } from "../../utils/fieldDefaults";
import { handleStyle, rotPos } from "../../utils/nodeUtils";
import { CardStatusTag } from "../NodeDiagRows";
import NodeIcon from "../NodeIcon";
import CardName from "./CardName";
import { useNodeDisplayName } from "./useNodeDisplayName";

/**
 * A compressor or turbine at a fixed total-to-total pressure ratio (#893).
 * The flow is set by the network; the card shows the pressure ratio and the
 * efficiency, and the shaft power once a solve has run (power > 0 for both:
 * absorbed by a compressor, delivered by a turbine). No surface: no thermal
 * handles.
 */
const TurbomachineNode = ({ id, type, data, selected }: NodeProps) => {
	const rotation = data.rotation || 0;
	const updateNodeInternals = useUpdateNodeInternals();
	const textRotation = rotation === 90 || rotation === 180 ? 180 : 0;
	const kind = type === "turbine" ? "turbine" : "compressor";
	const displayName = useNodeDisplayName(id, kind, data);

	// biome-ignore lint/correctness/useExhaustiveDependencies: rotation triggers handle re-measurement
	useEffect(() => {
		updateNodeInternals(id);
	}, [id, rotation, updateNodeInternals]);

	const power = data.result?.power;
	const failed = isCardFailed(data.result);
	const defaults =
		kind === "turbine" ? FIELD_DEFAULTS.turbine : FIELD_DEFAULTS.compressor;
	const pr = data.pressure_ratio ?? defaults.pressure_ratio;
	const eta = data.efficiency ?? defaults.efficiency;
	const etaName = data.efficiency_type === "isentropic" ? "ηs" : "ηp";
	return (
		<div
			className={`shadow-sm rounded bg-stone-50 border-2 flex items-center gap-2 px-3 py-1 ${cardBorderClass(selected, data.result)}`}
			style={{
				width: 140,
				height: 56,
				transform: `rotate(${rotation}deg)`,
				transformOrigin: "center center",
			}}
		>
			<div className="flex items-center justify-center p-1 bg-white rounded border border-stone-200 shrink-0">
				<NodeIcon type={kind} size={14} />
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
					{`PR ${Number(pr).toPrecision(3)} ${etaName} ${Number(eta).toFixed(3)}`}
				</div>
				{typeof power === "number" ? (
					<div
						className={`text-[9px] font-mono whitespace-nowrap truncate max-w-full ${
							failed ? "text-red-600/90" : "text-gray-500"
						}`}
					>
						<CardStatusTag result={data.result} />
						{`${(power / 1000).toPrecision(4)} kW`}
					</div>
				) : failed ? (
					<div className="text-[9px] leading-none">
						<CardStatusTag result={data.result} />
					</div>
				) : null}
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
		</div>
	);
};

export default TurbomachineNode;
