import { useEffect, useState } from "react";
import useStore from "../store/useStore";

/** "Solving…", with the time and its limit once it takes a while. */
const SolvingTime = () => {
	const limit = useStore((s) => s.solverSettings.timeout);
	const [seconds, setSeconds] = useState(0);
	useEffect(() => {
		const t0 = Date.now();
		const t = setInterval(
			() => setSeconds(Math.floor((Date.now() - t0) / 1000)),
			250,
		);
		return () => clearInterval(t);
	}, []);
	if (seconds < 2) return <>Solving…</>;
	// The step under way when the time ran out cannot be interrupted.
	if (limit !== null && seconds > limit) return <>Finishing…</>;
	return (
		<span className="tabular-nums" title="Time so far / Max Solver Time">
			{limit === null ? `Solving… ${seconds} s` : `${seconds} / ${limit} s`}
		</span>
	);
};

export default SolvingTime;
