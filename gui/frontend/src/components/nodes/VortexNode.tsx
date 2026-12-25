import { Handle, type NodeProps, Position } from "reactflow";
import { cardBorderClass, hasCardResult } from "../../utils/cardStatus";
import { formatGeneric } from "../../utils/quantities";
import { NodeDiagRows } from "../NodeDiagRows";
import NodeIcon from "../NodeIcon";
import CardName from "./CardName";
import { useNodeDisplayName } from "./useNodeDisplayName";

const VortexNode = ({ id, data, selected }: NodeProps) => {
	const hasResult = hasCardResult(data.result);
	const hasLocalRpm = data.shaft_speed_rpm != null;
	const displayName = useNodeDisplayName(id, "vortex", data);

	return (
		<div
			className={`shadow-sm rounded bg-stone-50 border-2 flex items-center gap-2 px-3 py-1 ${cardBorderClass(selected, data.result)}`}
			style={{ width: 140, height: 56 }}
		>
			<div className="flex items-center justify-center p-1 bg-violet-50 border border-violet-200 rounded shrink-0">
				<NodeIcon type="vortex" size={16} />
			</div>

			<div className="flex flex-col items-start flex-1 min-w-0 overflow-hidden">
				<CardName
					name={displayName}
					className="text-[10px] uppercase leading-none"
				/>
				<div className="text-[9px] font-mono text-violet-500 whitespace-nowrap truncate max-w-full">
					{hasLocalRpm
						? `${typeof data.shaft_speed_rpm === "number" ? formatGeneric(data.shaft_speed_rpm) : data.shaft_speed_rpm} rpm`
						: "global rpm"}
				</div>
				{hasResult && (
					<NodeDiagRows kind="vortex" result={data.result} maxRows={1} />
				)}
			</div>

			<div className="absolute -left-3 top-1/2 -translate-y-1/2 text-[7px] font-extrabold leading-none select-none pointer-events-none bg-white/70 rounded-sm px-0.5 text-blue-500">
				i
			</div>
			<div className="absolute -right-3 top-1/2 -translate-y-1/2 text-[7px] font-extrabold leading-none select-none pointer-events-none bg-white/70 rounded-sm px-0.5 text-green-500">
				o
			</div>

			<Handle type="target" position={Position.Left} id="flow-target" />
			<Handle type="source" position={Position.Right} id="flow-source" />
		</div>
	);
};

export default VortexNode;
