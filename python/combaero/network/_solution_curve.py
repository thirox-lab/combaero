"""The solutions of a network over the pressure of one of its boundaries (#1681).

They form a curve, and neither the pressure nor the flow of the boundary can
lead along it. An impingement gap fed at both ends has a solution at every end
pressure, but the curve turns back each time the place where the two flows meet
passes a row, about ten times within 0.1 % of equal pressures, and a step in
pressure lands beside it. Over the flow it turns back too, and a choked end
keeps its flow while its pressure moves. So the curve is followed by its own
length (pseudo-arclength continuation): the boundary's pressure and its flow are
both unknown, one unknown more than there are rows. A step goes along the
tangent, and Newton brings it back the shortest way.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import TYPE_CHECKING, Any

import numpy as np

from .components import MassFlowBoundary, PressureBoundary

if TYPE_CHECKING:
    from .solver import NetworkSolver

# Lengths are in units of the largest flow (flows) and of the span of the
# boundary pressures (pressures). Each constant was scanned on 468 arrays of
# jets, each followed from its low end at the supply's pressure: 455 arrive, the
# other 13 have no start to follow from. "Flat" is all 455.
#: The first step (flat from 0.001 to 1) and the longest (0.25 to 8).
FIRST_STEP = 0.1
LONGEST_STEP = 1.0
#: A step that fails is shortened (flat from 0.1 to 0.5), one that succeeds
#: lengthened (1.5 to 4), by these.
SHORTEN = 0.25
LENGTHEN = 2.0
#: Where the pressure passes the goal and no solution is found there, a longer
#: step is shortened before going on. Flat from 0.001 to 0.1; at 0.3 three arrays
#: do not arrive, without it 42.
CROSSING_STEP = 0.01
#: The curve is given up where even this step fails: flat from 1e-4 down, at 1e-3
#: two do not arrive. A choked end needs it, where the curve has corners.
SHORTEST_STEP = 1e-6
#: Newton's last change: flat from 1e-5 to 1e-8, at 1e-4 two do not arrive.
ON_CURVE = 1e-6
#: Steps along the curve, failed ones included: flat from 100, at 50 three do not
#: arrive.
MAX_STEPS = 200
#: Newton's steps (flat from 3 to 12) and the halvings of each (1 to 6).
_NEWTON_STEPS = 8
_NEWTON_HALVINGS = 3


class _FreeEnd(MassFlowBoundary):
    """A pressure boundary with its flow given and its pressure unknown. What
    leaves by it still leaves by a pressure boundary."""

    def __init__(self, end: PressureBoundary) -> None:
        super().__init__(end.id, m_dot=0.0, Tt=end.Tt, Y=end.Y)
        self.exit_head_lost = end.exit_head_lost


class SolutionCurve:
    """The curve of ``solver``'s network over the pressure of ``end``. A point z
    on it is the unknowns with ``end`` freed, then what it supplies [kg/s]."""

    def __init__(self, solver: NetworkSolver, end: PressureBoundary) -> None:
        self._solver, self._end, self._free = solver, end, _FreeEnd(end)
        self._sink = solver._is_sink(end.id)  # noqa: SLF001

    def follow(
        self,
        x: dict[str, float],
        Pt: float,
        goal: float,
        finish: Callable[[dict[str, float]], dict[str, Any]],
        out_of_time: Callable[[], bool],
    ) -> dict[str, Any] | None:
        """From the solution ``x`` (by unknown name) at ``Pt`` to where the
        boundary has the higher pressure ``goal``. ``finish`` solves the network
        itself from there, its boundary back in place; the first success is the
        result, None if there is none."""
        self._put(self._free)
        try:
            z = self._start(x, Pt)
            point = self._correct(z)
            if point is None:
                return None
            z, slopes = point
            up = np.zeros(len(z))
            up[[self._pressure, -1]] = 1.0
            along, step = self._tangent(slopes, up), FIRST_STEP
            for _ in range(MAX_STEPS):
                if out_of_time() or step < SHORTEST_STEP:
                    return None
                taken = self._step(z, along, step)
                if taken is None:
                    step *= SHORTEN
                    continue
                z_next, along_next = taken
                before, after = z[self._pressure] - goal, z_next[self._pressure] - goal
                if before * after <= 0.0 and before != after:
                    there = z + before / (before - after) * (z_next - z)
                    crossing = self._correct(there, goal)
                    if crossing is not None:
                        sol = self._finished(finish, crossing[0])
                        if sol is not None:
                            return sol
                    if step > CROSSING_STEP:
                        step *= SHORTEN
                        continue
                z, along, step = z_next, along_next, min(LENGTHEN * step, LONGEST_STEP)
            return None
        finally:
            if self._solver.network.nodes[self._end.id] is self._free:
                self._put(self._end)

    def _put(self, node: PressureBoundary | _FreeEnd) -> None:
        self._solver.network.nodes[self._end.id] = node
        self._solver._build_x0()  # noqa: SLF001  # the unknowns' names and places

    def _finished(
        self, finish: Callable[[dict[str, float]], dict[str, Any]], z: np.ndarray
    ) -> dict[str, Any] | None:
        self._put(self._end)
        sol = finish(dict(zip(self._names, z[:-1], strict=True)))
        if sol.get("__success__", False):
            return sol
        self._put(self._free)
        return None

    def _start(self, x: dict[str, float], Pt: float) -> np.ndarray:
        solver, end = self._solver, self._end.id
        self._names = list(solver.unknown_names)
        self._pressure = self._names.index(f"{end}.Pt")
        x = x | {f"{end}.P": Pt, f"{end}.Pt": Pt}
        z = np.array([x[name] for name in self._names] + [0.0])
        kinds = [name.rsplit(".", 1)[-1] for name in self._names] + ["m_dot"]
        flows = np.array([kind.startswith("m_dot") for kind in kinds])
        pressures = np.array([kind in ("P", "Pt") or kind.startswith("P_") for kind in kinds])
        given = [n.Pt for n in solver.network.nodes.values() if isinstance(n, PressureBoundary)]
        given += [self._end.Pt, Pt]
        self._unit = np.where(pressures, max(given) - min(given), 1.0)
        self._unit[flows] = np.abs(z[flows]).max()
        rows = [owner for owner, _ in solver._row_kinds(z[:-1])]  # noqa: SLF001
        self._mass_row = rows.index(f"node '{end}' mass")
        # What it supplies closes its own balance.
        self._free.m_dot = 0.0
        z[-1] = -solver._residuals_and_jacobian(z[:-1])[0][self._mass_row]  # noqa: SLF001
        return z

    def _rows(self, z: np.ndarray) -> tuple[np.ndarray, np.ndarray] | None:
        """(F, dF/dz) in the units above, each row by its largest slope; None
        where the network has no state."""
        self._free.m_dot = -z[-1] if self._sink else z[-1]
        try:
            F, J = self._solver._residuals_and_jacobian(z[:-1])  # noqa: SLF001
        except (ValueError, RuntimeError, ArithmeticError):
            return None
        slopes = np.zeros((len(F), len(z)))
        slopes[:, :-1] = J.toarray()
        slopes[self._mass_row, -1] = 1.0
        slopes *= self._unit
        size = np.maximum(np.abs(slopes).max(axis=1), np.finfo(float).tiny)
        F, slopes = np.asarray(F) / size, slopes / size[:, None]
        return (F, slopes) if np.isfinite(F).all() and np.isfinite(slopes).all() else None

    def _correct(
        self, z: np.ndarray, goal: float | None = None
    ) -> tuple[np.ndarray, np.ndarray] | None:
        """(the point on the curve near ``z``, dF/dz), the shortest way there; or
        the one with the boundary at ``goal``."""

        def rows_at(z: np.ndarray) -> tuple[np.ndarray, np.ndarray] | None:
            rows = self._rows(z)
            if rows is None or goal is None:
                return rows
            held = np.zeros(len(z))
            held[self._pressure] = 1.0
            off = (z[self._pressure] - goal) / self._unit[self._pressure]
            return np.append(rows[0], off), np.vstack([rows[1], held])

        rows = rows_at(z)
        for _ in range(_NEWTON_STEPS):
            if rows is None:
                return None
            F, slopes = rows
            change = np.linalg.lstsq(slopes, -F, rcond=1e-13)[0]
            size = np.abs(change).max()
            if size < ON_CURVE:
                return z + change * self._unit, slopes[: len(z) - 1]
            part = min(1.0, 1.0 / size)
            for _ in range(_NEWTON_HALVINGS):
                there = z + part * change * self._unit
                rows = rows_at(there)
                if rows is not None and np.linalg.norm(rows[0]) < (1.0 - 0.1 * part) * (
                    np.linalg.norm(F)
                ):
                    break
                part *= 0.5
            else:
                return None
            z = there
        return None

    @staticmethod
    def _tangent(slopes: np.ndarray, onward: np.ndarray) -> np.ndarray:
        along = np.linalg.svd(slopes)[2][-1]
        return along if along @ onward > 0.0 else -along

    def _step(
        self, z: np.ndarray, along: np.ndarray, step: float
    ) -> tuple[np.ndarray, np.ndarray] | None:
        """(the point ``step`` further along the curve, the tangent there), None
        if Newton does not get back to it."""
        point = self._correct(z + step * along * self._unit)
        return None if point is None else (point[0], self._tangent(point[1], along))
