import { useEffect, useRef } from "react";
import type { Node } from "reactflow";
import useStore, { stripResults } from "../store/useStore";
import { nextDisplayIndex } from "../utils/nodeNames";
import { DISPLAY_ONLY_KINDS } from "../utils/probeLink";

const PASTE_OFFSET = 50;

type Clipboard = Node[];

export const useCopyPaste = () => {
	const { nodes, setNodes } = useStore();
	const nodesRef = useRef(nodes);
	const clipboard = useRef<Clipboard | null>(null);

	useEffect(() => {
		nodesRef.current = nodes;
	}, [nodes]);

	useEffect(() => {
		const onKeyDown = (e: KeyboardEvent) => {
			if (!(e.ctrlKey || e.metaKey)) return;

			// Do not intercept copy/paste when the user is editing text
			const target = e.target as HTMLElement;
			if (
				target.tagName === "INPUT" ||
				target.tagName === "TEXTAREA" ||
				target.tagName === "SELECT" ||
				target.isContentEditable
			)
				return;

			if (e.key === "c") {
				const selected = nodesRef.current.filter((n) => n.selected);
				if (!selected.length) return;
				// Deep-clone: the clipboard must be a snapshot, and pasted
				// nodes must never share nested data objects (composition,
				// initial_guess, wall layers, ...) with the originals.
				clipboard.current = structuredClone(selected);
			}

			if (e.key === "v" && clipboard.current?.length) {
				e.preventDefault();
				const stamp = Date.now().toString(36);
				const accumulated: Node[] = [...nodesRef.current];
				const newNodes: Node[] = clipboard.current.map((n, i) => {
					// Copy physics/config data; strip identity fields, numbering and stale results.
					// structuredClone again: repeated pastes from the same clipboard
					// must not share nested data objects with each other either.
					const {
						id: _id,
						label: _label,
						display_index: _displayIndex,
						result: _result,
						...physicsData
					} = structuredClone(n.data) as Record<string, unknown>;
					const newId = `node_${stamp}_${i}`;
					const display_index = nextDisplayIndex(n.type ?? "", accumulated);
					const created: Node = {
						...n,
						id: newId,
						position: {
							x: n.position.x + PASTE_OFFSET,
							y: n.position.y + PASTE_OFFSET,
						},
						selected: true,
						data: {
							...physicsData,
							id: newId,
							display_index,
						},
					};
					accumulated.push(created);
					return created;
				});

				// Structural edit: stored results solved a different network,
				// so drop them from the existing nodes too. Pasted probes alone
				// change nothing the solve saw (#856) and keep them.
				const onlyDisplay = newNodes.every((n) =>
					DISPLAY_ONLY_KINDS.has(n.type ?? ""),
				);
				const current = onlyDisplay
					? nodesRef.current
					: stripResults(nodesRef.current);
				setNodes([
					...current.map((n) => ({ ...n, selected: false })),
					...newNodes,
				]);
			}
		};

		document.addEventListener("keydown", onKeyDown);
		return () => document.removeEventListener("keydown", onKeyDown);
	}, [setNodes]);
};
