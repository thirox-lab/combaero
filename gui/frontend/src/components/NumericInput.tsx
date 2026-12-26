import type React from "react";
import { useEffect, useRef, useState } from "react";
import { parseNumericInput } from "../utils/parseNumber";

export { parseNumericInput };

interface NumericInputProps {
	value?: number | null;
	onChange: (val: number) => void;
	/**
	 * Optional callback invoked when the user leaves the field empty on blur.
	 * When provided, the cleared state is propagated to the parent instead of
	 * refusing the empty value. Use this for inputs where "empty" is a
	 * meaningful state (e.g. auto-inferred from topology).
	 */
	onClear?: () => void;
	id?: string;
	className?: string;
	placeholder?: string;
	step?: string;
	min?: number;
	max?: number;
	disabled?: boolean;
	// Shown but not editable (an inherited value locked until the user opts out).
	readOnly?: boolean;
	/**
	 * Display-only format (e.g. a value copied from a solve, shown at 6
	 * significant figures). The stored value stays exact: leaving the field
	 * without typing in it never commits the rounded display, and what the
	 * user types replaces it as usual. Without it the field shows
	 * `value.toString()`.
	 */
	format?: (v: number) => string;
}

interface PendingSnapshot {
	localValue: string;
	dirty: boolean;
	value: number | null | undefined;
	onChange: (val: number) => void;
	onClear?: () => void;
	min?: number;
	max?: number;
	readOnly?: boolean;
	disabled?: boolean;
	format?: (v: number) => string;
}

function formatExternal(
	value: number | null | undefined,
	format?: (v: number) => string,
): string {
	return value !== undefined && value !== null ? (format ?? String)(value) : "";
}

function commitSnapshot(snap: PendingSnapshot): {
	ok: boolean;
	error: string | null;
	nextText?: string;
} {
	if (!snap.dirty || snap.readOnly || snap.disabled) {
		return { ok: true, error: null };
	}
	const trimmed = snap.localValue.trim();
	if (trimmed === "") {
		if (snap.onClear) {
			snap.onClear();
			return { ok: true, error: null, nextText: "" };
		}
		if (snap.value === undefined || snap.value === null) {
			return { ok: true, error: null, nextText: "" };
		}
		return { ok: false, error: "Enter a number" };
	}

	const parsed = parseNumericInput(snap.localValue, {
		min: snap.min,
		max: snap.max,
	});
	if (!parsed.ok) {
		return { ok: false, error: parsed.reason };
	}

	if (snap.value == null || Math.abs(parsed.value - snap.value) > 1e-12) {
		snap.onChange(parsed.value);
	}
	return {
		ok: true,
		error: null,
		nextText: (snap.format ?? String)(parsed.value),
	};
}

const NumericInput: React.FC<NumericInputProps> = ({
	value,
	onChange,
	onClear,
	id,
	className,
	placeholder,
	min,
	max,
	disabled,
	readOnly,
	format,
}) => {
	const [localValue, setLocalValue] = useState(() =>
		formatExternal(value, format),
	);
	const [isFocused, setIsFocused] = useState(false);
	// Typed in since focus/commit: only then may the field commit to the model.
	const [dirty, setDirty] = useState(false);
	const [error, setError] = useState<string | null>(null);

	const prevValueRef = useRef(value);
	const prevIdRef = useRef(id);
	const mouseDownFocusRef = useRef(false);

	const latestRef = useRef<PendingSnapshot>({
		localValue,
		dirty,
		value,
		onChange,
		onClear,
		min,
		max,
		readOnly,
		disabled,
		format,
	});

	// Commit or refuse any pending edit when the field's target node changes
	// (id changes) or when the component unmounts (e.g. clicking another node
	// on the React Flow canvas without firing blur). Runs BEFORE the prop-sync
	// effect below so latestRef still holds the previous node's callbacks.
	// biome-ignore lint/correctness/useExhaustiveDependencies: it runs where the field turns to another node or goes away, not on every value
	useEffect(() => {
		const idChanged = prevIdRef.current !== id;
		prevIdRef.current = id;
		if (idChanged) {
			const nextText = formatExternal(value, format);
			setLocalValue(nextText);
			setDirty(false);
			setError(null);
			setIsFocused(false);
			prevValueRef.current = value;
			latestRef.current.localValue = nextText;
			latestRef.current.dirty = false;
		}
		return () => {
			const snap = latestRef.current;
			if (snap.dirty) {
				snap.dirty = false;
				commitSnapshot({ ...snap, dirty: true });
			}
		};
	}, [id]);

	// Keep latestRef's prop fields aligned with the current render AFTER the
	// id-change / unmount commit effect above has run its cleanup. localValue
	// and dirty are owned synchronously by the handlers and reset effects so a
	// stale closure can never re-arm dirty across a node switch.
	useEffect(() => {
		latestRef.current.value = value;
		latestRef.current.onChange = onChange;
		latestRef.current.onClear = onClear;
		latestRef.current.min = min;
		latestRef.current.max = max;
		latestRef.current.readOnly = readOnly;
		latestRef.current.disabled = disabled;
		latestRef.current.format = format;
	}, [value, onChange, onClear, min, max, readOnly, disabled, format]);

	// Sync external value changes when not focused. When a field holds a
	// refused edit (`error !== null`), keep the user's text until either they
	// edit it or the external value prop actually changes.
	useEffect(() => {
		const valueChanged = prevValueRef.current !== value;
		prevValueRef.current = value;
		if (isFocused) return;
		if (error !== null && !valueChanged) return;
		if (dirty && !valueChanged) return;

		const next = formatExternal(value, format);
		if (valueChanged) {
			setError(null);
			setDirty(false);
			latestRef.current.dirty = false;
		}
		if (localValue !== next) {
			setLocalValue(next);
			latestRef.current.localValue = next;
		}
	}, [value, isFocused, format, error, dirty, localValue]);

	const runCommit = (): boolean => {
		const snap: PendingSnapshot = {
			...latestRef.current,
			localValue: latestRef.current.localValue,
			dirty: latestRef.current.dirty,
			value,
			onChange,
			onClear,
			min,
			max,
			readOnly,
			disabled,
			format,
		};
		if (!snap.dirty) {
			if (format && error === null) {
				setLocalValue(formatExternal(value, format));
			}
			return error === null;
		}
		const res = commitSnapshot(snap);
		if (res.ok) {
			setError(null);
			setDirty(false);
			latestRef.current.dirty = false;
			if (res.nextText !== undefined) {
				setLocalValue(res.nextText);
				latestRef.current.localValue = res.nextText;
			}
			return true;
		}
		setError(res.error);
		return false;
	};

	const handleChange = (e: React.ChangeEvent<HTMLInputElement>) => {
		const raw = e.target.value;
		setLocalValue(raw);
		setDirty(true);
		setError(null);
		latestRef.current.localValue = raw;
		latestRef.current.dirty = true;
	};

	const handleFocus = (e: React.FocusEvent<HTMLInputElement>) => {
		setIsFocused(true);
		if (!readOnly && !disabled) {
			e.currentTarget.select();
		}
	};

	const handleMouseDown = (e: React.MouseEvent<HTMLInputElement>) => {
		if (!readOnly && !disabled && document.activeElement !== e.currentTarget) {
			mouseDownFocusRef.current = true;
		}
	};

	const handleMouseUp = (e: React.MouseEvent<HTMLInputElement>) => {
		if (mouseDownFocusRef.current) {
			mouseDownFocusRef.current = false;
			e.preventDefault();
		}
	};

	const handleBlur = () => {
		mouseDownFocusRef.current = false;
		setIsFocused(false);
		runCommit();
	};

	const handleKeyDown = (e: React.KeyboardEvent<HTMLInputElement>) => {
		if (e.key === "Enter") {
			const ok = runCommit();
			if (e.ctrlKey || e.metaKey) {
				// Let valid Ctrl/Cmd+Enter bubble to the global solve shortcut;
				// stop it when the typed value is invalid so we never solve on stale data.
				if (!ok) {
					e.preventDefault();
					e.stopPropagation();
					e.nativeEvent.stopPropagation();
				}
			} else {
				e.preventDefault();
			}
			return;
		}
		if (e.key === "Escape") {
			e.preventDefault();
			const reverted = formatExternal(value, format);
			setLocalValue(reverted);
			setDirty(false);
			setError(null);
			latestRef.current.localValue = reverted;
			latestRef.current.dirty = false;
		}
	};

	const inputClassName = error
		? `${className ? `${className} ` : ""}border-red-500 bg-red-50/40 focus:ring-red-500`
		: className;

	return (
		<>
			<input
				id={id}
				type="text"
				value={localValue}
				onChange={handleChange}
				onFocus={handleFocus}
				onMouseDown={handleMouseDown}
				onMouseUp={handleMouseUp}
				onBlur={handleBlur}
				onKeyDown={handleKeyDown}
				className={inputClassName}
				placeholder={placeholder}
				disabled={disabled}
				readOnly={readOnly}
				// Nothing typed since the last commit: Ctrl/Cmd+Z undoes the edit
				// to the network (utils/history.ts), not the text.
				data-committed={!dirty && error === null}
				aria-invalid={error ? true : undefined}
				title={error ?? undefined}
			/>
			{error && (
				<span
					role="alert"
					className="block w-full text-[10px] text-red-600 leading-tight"
				>
					{error}
				</span>
			)}
		</>
	);
};

export default NumericInput;
