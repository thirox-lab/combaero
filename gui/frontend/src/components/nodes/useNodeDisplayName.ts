import useStore from "../../store/useStore";
import { nodeDisplayName } from "../../utils/nodeNames";

/** Subscribe to one canvas node's stable user-facing display name. */
export function useNodeDisplayName(
	id: string,
	type: string,
	data: Record<string, unknown>,
): string {
	return useStore((s) => nodeDisplayName({ id, type, data }, s.nodes));
}
