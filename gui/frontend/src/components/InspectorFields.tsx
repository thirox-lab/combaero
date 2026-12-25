import type React from "react";
import { useId } from "react";
import useStore from "../store/useStore";
import NumericInput from "./NumericInput";

export interface SelectOption<T extends string = string> {
	value: T;
	label: string;
	disabled?: boolean;
}

function renderHint(hint: React.ReactNode): React.ReactNode {
	if (!hint) return null;
	if (typeof hint === "string") {
		return <p className="text-[9px] text-stone-400">{hint}</p>;
	}
	return hint;
}

export interface NumericFieldProps {
	label: React.ReactNode;
	value: number | null | undefined;
	onChange: (val: number) => void;
	onClear?: () => void;
	id?: string;
	placeholder?: string;
	min?: number;
	max?: number;
	hint?: React.ReactNode;
	compact?: boolean;
}

export const NumericField: React.FC<NumericFieldProps> = ({
	label,
	value,
	onChange,
	onClear,
	id,
	placeholder,
	min,
	max,
	hint,
	compact = false,
}) => {
	const ownId = useId();
	return (
		<div className={compact ? "flex flex-col gap-1" : "flex flex-col gap-1.5"}>
			<label
				htmlFor={id ?? ownId}
				className={
					compact
						? "text-[10px] text-stone-500"
						: "text-xs font-bold text-gray-500 uppercase"
				}
			>
				{label}
			</label>
			<NumericInput
				id={id ?? ownId}
				value={value}
				onChange={onChange}
				onClear={onClear}
				placeholder={placeholder}
				min={min}
				max={max}
				className={
					compact
						? "p-1 border rounded text-xs"
						: "p-1.5 h-8 text-sm border rounded bg-white"
				}
			/>
			{renderHint(hint)}
		</div>
	);
};

export interface SelectFieldProps<T extends string = string> {
	label: string;
	value: T;
	options: readonly SelectOption<T>[];
	onChange: (value: T) => void;
	id?: string;
	hint?: React.ReactNode;
	compact?: boolean;
	disabled?: boolean;
}

export function SelectField<T extends string = string>({
	label,
	value,
	options,
	onChange,
	id,
	hint,
	compact = false,
	disabled = false,
}: SelectFieldProps<T>) {
	const ownId = useId();
	return (
		<div className={compact ? "flex flex-col gap-1" : "flex flex-col gap-1.5"}>
			<label
				htmlFor={id ?? ownId}
				className={
					compact
						? "text-[10px] text-stone-500"
						: "text-xs font-bold text-gray-500 uppercase"
				}
			>
				{label}
			</label>
			<select
				id={id ?? ownId}
				value={value}
				disabled={disabled}
				onChange={(e) => onChange(e.target.value as T)}
				className={
					compact
						? "p-1 border rounded text-xs disabled:bg-stone-100 disabled:text-stone-400 disabled:cursor-not-allowed"
						: "p-2 border rounded bg-white text-xs border-stone-200 disabled:bg-stone-100 disabled:text-stone-400 disabled:cursor-not-allowed"
				}
			>
				{options.map((o) => (
					<option key={o.value} value={o.value} disabled={o.disabled}>
						{o.label}
					</option>
				))}
			</select>
			{renderHint(hint)}
		</div>
	);
}

export interface CheckboxFieldProps {
	label: string;
	checked: boolean;
	onChange: (checked: boolean) => void;
	hint?: React.ReactNode;
}

export const CheckboxField: React.FC<CheckboxFieldProps> = ({
	label,
	checked,
	onChange,
	hint,
}) => (
	<div className="flex flex-col gap-1">
		<label className="flex items-center gap-2 text-xs text-gray-600 cursor-pointer select-none">
			<input
				type="checkbox"
				checked={checked}
				onChange={(e) => onChange(e.target.checked)}
				className="rounded"
			/>
			{label}
		</label>
		{renderHint(hint)}
	</div>
);

export interface MultiplierPairProps {
	nu: number | null | undefined;
	f: number | null | undefined;
	onChange: (patch: { Nu_multiplier?: number; f_multiplier?: number }) => void;
	idPrefix?: string;
}

export const MultiplierPair: React.FC<MultiplierPairProps> = ({
	nu,
	f,
	onChange,
	idPrefix,
}) => {
	const { solverSettings } = useStore();
	return (
		<div className="grid grid-cols-2 gap-3">
			<NumericField
				id={idPrefix ? `Nu_multiplier_${idPrefix}` : undefined}
				label="Nu Multiplier"
				value={nu ?? 1.0}
				onChange={(val) => onChange({ Nu_multiplier: val })}
				hint={`global: \u00d7${solverSettings.Nu_multiplier ?? 1}`}
			/>
			<NumericField
				id={idPrefix ? `f_multiplier_${idPrefix}` : undefined}
				label="F Multiplier"
				value={f ?? 1.0}
				onChange={(val) => onChange({ f_multiplier: val })}
				hint={`global: \u00d7${solverSettings.f_multiplier ?? 1}`}
			/>
		</div>
	);
};

const ROWBURY_REGIONS: readonly SelectOption[] = [
	{ value: "suction_surface", label: "Suction surface (flat wall)" },
	{ value: "pressure_surface", label: "Pressure surface" },
	{ value: "leading_edge", label: "Leading edge" },
];

export interface RowburyFieldsProps {
	idPrefix: string;
	region: string | undefined;
	orientationDeg: number | undefined;
	onChange: (patch: {
		exit_crossflow_region?: string;
		exit_crossflow_orientation_deg?: number;
	}) => void;
}

export const RowburyFields: React.FC<RowburyFieldsProps> = ({
	idPrefix,
	region,
	orientationDeg,
	onChange,
}) => (
	<>
		<SelectField
			id={`exit_crossflow_region_${idPrefix}`}
			label="Rowbury Region (Table 2)"
			value={region || "suction_surface"}
			options={ROWBURY_REGIONS}
			onChange={(val) => onChange({ exit_crossflow_region: val })}
		/>
		<NumericField
			id={`exit_crossflow_orientation_deg_${idPrefix}`}
			label="Compound Angle alpha [deg]"
			value={orientationDeg ?? 0}
			placeholder="0"
			onChange={(val) => onChange({ exit_crossflow_orientation_deg: val })}
		/>
	</>
);
