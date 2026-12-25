import { Handle, type NodeProps, Position } from "reactflow";
import { cardBorderClass } from "../../utils/cardStatus";
import { CardStatusTag } from "../NodeDiagRows";
import NodeIcon from "../NodeIcon";
import CardName from "./CardName";
import { useNodeDisplayName } from "./useNodeDisplayName";

const LosslessNode = ({ id, data, selected }: NodeProps) => {
	const displayName = useNodeDisplayName(id, "lossless_connection", data);
	return (
		<div
			className={`px-3 py-1 shadow-sm rounded bg-stone-50 border-2 flex items-center gap-2 ${cardBorderClass(selected, data.result)}`}
			style={{ minWidth: "120px" }}
		>
			<div className="flex flex-col items-center justify-center p-1 bg-white rounded border border-stone-200">
				<NodeIcon type="lossless_connection" size={14} />
			</div>

			<div className="flex flex-col">
				<CardName name={displayName} className="text-[10px] uppercase" />
				<div className="text-[9px] font-mono text-gray-500 whitespace-nowrap">
					<CardStatusTag result={data.result} />
					connection
				</div>
			</div>

			<div className="absolute -left-3 top-1/2 -translate-y-1/2 text-[7px] font-extrabold leading-none select-none pointer-events-none bg-white/70 rounded-sm px-0.5 text-blue-500">
				i
			</div>
			<div className="absolute -right-3 top-1/2 -translate-y-1/2 text-[7px] font-extrabold leading-none select-none pointer-events-none bg-white/70 rounded-sm px-0.5 text-green-500">
				o
			</div>

			<Handle
				type="target"
				position={Position.Left}
				className="w-2 h-2 !bg-stone-400"
			/>
			<Handle
				type="source"
				position={Position.Right}
				className="w-2 h-2 !bg-stone-400"
			/>
		</div>
	);
};

export default LosslessNode;
