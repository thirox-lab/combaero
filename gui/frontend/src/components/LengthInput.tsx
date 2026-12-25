import type React from "react";
import useStore from "../store/useStore";
import NumericInput from "./NumericInput";

interface LengthInputProps {
	label: string;
	value?: number | null;
	onChange: (val: number) => void;
	id?: string;
	placeholder?: string | number;
	onClear?: () => void;
	disabled?: boolean;
	inputClassName?: string;
	readOnly?: boolean;
}

const LengthInput: React.FC<LengthInputProps> = ({
	label,
	value,
	onChange,
	id,
	onClear,
	placeholder = "0.00",
	disabled,
	inputClassName,
	readOnly,
}) => {
	const { unitPreferences, setLengthUnit } = useStore();
	const unit = unitPreferences.length;

	// Scale factor to convert internal (m) to display (m or mm)
	const displayScale = unit === "mm" ? 1000 : 1;

	const scaledValue =
		value !== undefined && value !== null ? value * displayScale : undefined;

	const scaledPlaceholder =
		typeof placeholder === "number"
			? (placeholder * displayScale).toFixed(unit === "mm" ? 1 : 3)
			: placeholder;

	return (
		<div
			className={`flex flex-col gap-1${disabled ? " opacity-40 pointer-events-none" : ""}`}
		>
			<label htmlFor={id} className="text-xs font-medium text-stone-500">
				{label}
			</label>
			<div className="flex flex-wrap gap-1">
				<NumericInput
					id={id}
					value={scaledValue}
					onChange={(v) => onChange(v / displayScale)}
					onClear={onClear}
					readOnly={readOnly}
					className={`flex-1 min-w-0 p-1.5 border rounded text-xs bg-stone-50 focus:bg-white focus:ring-1 focus:ring-orange-500 outline-none${inputClassName ? ` ${inputClassName}` : ""}`}
					placeholder={scaledPlaceholder.toString()}
					disabled={disabled}
				/>
				<select
					value={unit}
					onChange={(e) => setLengthUnit(e.target.value as "m" | "mm")}
					className="w-14 h-[30px] border rounded text-[9px] bg-white outline-none shrink-0"
					disabled={disabled}
				>
					<option value="m">m</option>
					<option value="mm">mm</option>
				</select>
			</div>
		</div>
	);
};

export default LengthInput;
