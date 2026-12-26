import { useCallback } from "react";
import useStore from "../store/useStore";
import { type QuantityMeta, quantityMeta } from "../utils/quantities";

/** `quantityMeta` in the user's pressure unit. */
export const useQuantityMeta = (): ((key: string) => QuantityMeta) => {
	const unit = useStore((s) => s.unitPreferences.pressure);
	return useCallback((key: string) => quantityMeta(key, unit), [unit]);
};
