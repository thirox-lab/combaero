import type React from "react";
import useStore from "../store/useStore";
import {
	fromPa,
	PRESSURE_UNITS,
	type PressureUnit,
	toPa,
} from "../utils/pressure";
import NumericInput from "./NumericInput";

interface UnitInputProps {
	label: string;
	value: number | null;
	onChange: (val: number) => void;
	onClear?: () => void;
	id?: string;
	/** Placeholder shown when value is null, in Pa; scaled to the display unit. */
	placeholder?: number;
}

const UnitInput: React.FC<UnitInputProps> = ({
	label,
	value,
	onChange,
	onClear,
	id,
	placeholder,
}) => {
	const { unitPreferences, setPressureUnit } = useStore();
	const unit = unitPreferences.pressure;

	return (
		<div className="flex flex-col gap-1">
			<label htmlFor={id} className="text-xs font-medium text-stone-500">
				{label}
			</label>
			<div className="flex flex-wrap gap-1">
				<NumericInput
					id={id}
					value={value != null ? fromPa(value, unit) : null}
					onChange={(v) => onChange(toPa(v, unit))}
					onClear={onClear}
					className="flex-1 min-w-0 p-1.5 border rounded text-sm bg-stone-50 focus:bg-white focus:ring-1 focus:ring-orange-500 outline-none"
					placeholder={
						placeholder != null ? `${fromPa(placeholder, unit)}` : "0.00"
					}
				/>
				<select
					value={unit}
					onChange={(e) => setPressureUnit(e.target.value as PressureUnit)}
					aria-label="Pressure unit, everywhere"
					title="The pressure unit of the whole interface"
					className="w-16 p-1.5 border rounded text-xs bg-white outline-none"
				>
					{PRESSURE_UNITS.map((u) => (
						<option key={u} value={u}>
							{u}
						</option>
					))}
				</select>
			</div>
		</div>
	);
};

export default UnitInput;
