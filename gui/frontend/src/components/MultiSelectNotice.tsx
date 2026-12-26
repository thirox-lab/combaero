import type { Edge, Node } from "reactflow";
import { editReach } from "../utils/multiEdit";

/** With several items selected: which of them an edit reaches, and the fields
 *  in which they differ (editing one makes them equal in it). */
const MultiSelectNotice = <T extends Node | Edge>({
	item,
	items,
	name,
	kind,
}: {
	item: T;
	items: readonly T[];
	name: string;
	kind: string;
}) => {
	const { count, others, differing } = editReach(item, items);
	if (count + others < 2) return null;
	return (
		<div
			role="note"
			className="rounded border border-blue-200 bg-blue-50 px-2.5 py-1.5 text-xs text-blue-800"
		>
			<p className="font-medium">
				{count > 1
					? `An edit changes all ${count} selected (${kind}).`
					: `An edit changes ${name} only.`}
			</p>
			{count > 1 && <p>Shown: {name}</p>}
			{differing.length > 0 && (
				<p>Different now: {differing.join(", ").replace(/_/g, " ")}</p>
			)}
			{others > 0 && (
				<p>
					{others} selected of another kind {others === 1 ? "stays" : "stay"} as{" "}
					{others === 1 ? "it is" : "they are"}.
				</p>
			)}
		</div>
	);
};

export default MultiSelectNotice;
