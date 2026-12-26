import type { Edge, Node } from "reactflow";

/** Fields that belong to one item: its name, its place, and what refers to its
 *  own connections. An edit of these never spreads. */
const OWN_FIELDS = new Set([
	"id",
	"label",
	"display_index",
	"label_offset",
	"target_id",
	"combustor_id",
	"theta_source",
	"fractions",
	"reference",
	"film",
	"film_side",
	"result",
]);

type Item = Node | Edge;

/** The selected items an edit of `item` reaches: those of its own kind. */
const peers = <T extends Item>(item: T, items: readonly T[]): T[] =>
	item.selected
		? items.filter((i) => i.selected && i.type === item.type)
		: [item];

/** The data of an edit per item it reaches. A field takes the value shown in
 *  the Inspector whole, a group such as the composition included. */
export const spreadEdit = <T extends Item>(
	id: string,
	data: Record<string, unknown>,
	items: readonly T[],
): Map<string, Record<string, unknown>> => {
	const item = items.find((i) => i.id === id);
	const shared = Object.fromEntries(
		Object.entries(data).filter(([k]) => !OWN_FIELDS.has(k)),
	);
	const edits = new Map<string, Record<string, unknown>>();
	if (item && Object.keys(shared).length > 0)
		for (const p of peers(item, items))
			edits.set(p.id, structuredClone(shared));
	edits.set(id, data);
	return edits;
};

/** For the notice: how many items an edit reaches, how many selected ones it
 *  does not, and the fields in which those it reaches differ now. */
export const editReach = <T extends Item>(
	item: T,
	items: readonly T[],
): { count: number; others: number; differing: string[] } => {
	const reached = peers(item, items);
	const keys = new Set(reached.flatMap((p) => Object.keys(p.data ?? {})));
	const differing = [...keys].filter(
		(k) =>
			!OWN_FIELDS.has(k) &&
			k !== "rotation" &&
			new Set(reached.map((p) => JSON.stringify(p.data?.[k] ?? null))).size > 1,
	);
	return {
		count: reached.length,
		others: items.filter((i) => i.selected).length - reached.length,
		differing,
	};
};
