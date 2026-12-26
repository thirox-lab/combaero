import useStore from "../store/useStore";
import { spreadEdit } from "../utils/multiEdit";

type Edit = (
	id: string,
	data: Record<string, unknown>,
	preserveResults?: boolean,
) => void;

/** Edits from the Inspector: of the item shown and, with several selected, of
 *  every other one of its kind. The selection is the one last drawn: a field
 *  commits when a click elsewhere takes it away, with the selection already
 *  changed in the store. */
export const useEditSelected = (): { editNode: Edit; editEdge: Edit } => {
	const { nodes, edges, updateManyNodeData, updateManyEdgeData } = useStore();
	return {
		editNode: (id, data, preserveResults) =>
			updateManyNodeData(spreadEdit(id, data, nodes), preserveResults),
		editEdge: (id, data, preserveResults) =>
			updateManyEdgeData(spreadEdit(id, data, edges), preserveResults),
	};
};
