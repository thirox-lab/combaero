"""The solutions of a network over the pressure of one of its boundaries (#1681).

They form a curve, and neither the pressure nor the flow of the boundary can
lead along it. An impingement gap fed at both ends has a solution at every end
pressure, but the curve turns back nearly every time the place where the two
flows meet passes a row, and a step in pressure lands beside it. Over the flow
it turns back too, and a choked end keeps its flow while its pressure moves. So
the curve is followed by its own length (pseudo-arclength continuation): the
boundary's pressure is one unknown more than there are rows. A step goes along
the tangent, and Newton brings it back the shortest way.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import TYPE_CHECKING, Any

import numpy as np

from .components import PressureBoundary

if TYPE_CHECKING:
    from .solver import NetworkSolver

# Lengths are in units of the largest flow (flows), of the span of the boundary
# pressures (pressures), both near the followed boundary, and of an unknown's own
# size (any other). Each constant was scanned on 468 arrays of jets, each followed
# from its low end at the supply's pressure: 455 arrive, the other 13 have no
# start to follow from. "Flat" is all 455.
#: The first step (flat from 0.001 to 1) and the longest (0.05 to 30, at 0.25
#: with a third more evaluations).
FIRST_STEP = 0.1
LONGEST_STEP = 1.0
#: A step that fails is shortened (flat from 0.1 to 0.8), one that succeeds
#: lengthened (1.2 to 4), by these.
SHORTEN = 0.25
LENGTHEN = 2.0
#: Where the pressure passes the goal and no solution is found there, a longer
#: step is shortened before going on. Flat from 0.001 to 0.1; at 0.3 three arrays
#: do not arrive, without it 38.
CROSSING_STEP = 0.01
#: The curve is given up where even this step fails: flat from 1e-3 down, at 0.01
#: seven do not arrive. With 1e-6 it creeps at a jump instead, where a flow that
#: turns round brings another gas.
SHORTEST_STEP = 1e-4
#: Newton's last change: flat from 1e-3 to 1e-8.
ON_CURVE = 1e-6
#: Steps along the curve, failed ones included: flat from 100, at 50 one does not
#: arrive.
MAX_STEPS = 200
#: Times ON_CURVE that a step may end behind its start; more, and it is shortened.
#: Flat from 1 to 100. Without it one of 110 networks of two to four arrays between
#: the same ends goes round in circles; with none allowed, a corner is not passed.
BACKWARD = 10.0
#: Reversals in a row, one with every step, after which the curve is taken to go
#: to and fro where another one crosses it (two arrays alike), and not round so many
#: corners. Odd, so that it ends beyond the crossing. Of the 110 networks and 72
#: pairs of arrays 179 solve with 7 to 15, 178 with 3 and 5, 177 with 25.
TO_AND_FRO = 9
#: Newton's steps (flat from 3 to 12) and the halvings of each (1 to 6).
_NEWTON_STEPS = 8
_NEWTON_HALVINGS = 3


class SolutionCurve:
    """The curve of ``solver``'s network over the pressure of ``end``. A point z
    on it is the unknowns, then that pressure [Pa]."""

    def __init__(self, solver: NetworkSolver, end: PressureBoundary) -> None:
        self._solver, self._end = solver, end

    def follow(
        self,
        x: np.ndarray,
        Pt: float,
        finish: Callable[[np.ndarray], dict[str, Any]],
        out_of_time: Callable[[], bool],
    ) -> dict[str, Any] | None:
        """From the solution ``x`` at the pressure ``Pt`` up to the boundary's own.
        ``finish`` solves the network itself from there; the first success is the
        result, None if there is none."""
        goal = float(self._end.Pt)
        self._unit = self._units(x, goal - Pt)
        point = self._correct(np.append(x, Pt))
        if point is None:
            return None
        z, slopes = point
        self._sense = 1.0
        self._sense = float(np.copysign(1.0, self._tangent(slopes)[-1]))  # the pressure rises
        along, step, back = self._tangent(slopes), FIRST_STEP, 0
        for _ in range(MAX_STEPS):
            if out_of_time() or step < SHORTEST_STEP:
                return None
            point = self._correct(z + step * along * self._unit)
            if point is None or (point[0] - z) / self._unit @ along < -BACKWARD * ON_CURVE:
                step *= SHORTEN
                continue
            z_next, slopes = point
            before, after = z[-1] - goal, z_next[-1] - goal
            if before * after <= 0.0 and before != after:
                there = z + before / (before - after) * (z_next - z)
                crossing = self._correct(there, goal)
                if crossing is not None:
                    sol = finish(crossing[0][:-1])
                    if sol.get("__success__", False):
                        return sol
                if step > CROSSING_STEP:
                    step *= SHORTEN
                    continue
            onward = self._tangent(slopes)
            back = back + 1 if onward @ along < 0.0 else 0
            if back == TO_AND_FRO:  # there the determinant's sign changes
                self._sense, onward, back = -self._sense, -onward, 0
            z, along = z_next, onward
            step = min(LENGTHEN * step, LONGEST_STEP)
        return None

    def _units(self, x: np.ndarray, rise: float) -> np.ndarray:
        """The scale of each unknown, from what the boundary feeds or drains:
        beyond another pressure boundary may be a line a hundred times as large."""
        solver, nodes = self._solver, self._solver.network.nodes
        links = {
            eid: {*e.all_source_nodes(), *e.all_sink_nodes()}
            for eid, e in solver.network.elements.items()
        }
        reached, walked, new = set(), set(), {self._end.id}
        while new:
            reached |= new
            walked |= {
                n for n in new if n == self._end.id or not isinstance(nodes[n], PressureBoundary)
            }
            new = {n for ends in links.values() if ends & walked for n in ends} - reached
        names = solver.unknown_names
        pressures = np.array([solver._is_pressure_unknown(n) or n.endswith("_jct") for n in names])  # noqa: SLF001
        flows = np.array([solver._is_mdot_unknown(n) for n in names])  # noqa: SLF001
        elements = [e for e, ends in links.items() if ends & walked]
        here = [i for e in elements for i in solver._unknown_indices.get(e, ()) if flows[i]]  # noqa: SLF001
        given = [nodes[n].Pt for n in reached if isinstance(nodes[n], PressureBoundary)]
        span = max(max(given) - min(given), rise)
        # The start's values too: with every pressure alike the solution is at
        # rest. Any other unknown (a loop's temperature, a heat) has its own.
        size = np.maximum(np.abs(x), np.abs(solver._build_x0()))  # noqa: SLF001
        unit = np.where(pressures, span, np.maximum(size, 1.0))
        unit[flows] = size[here].max()
        return np.append(unit, span)

    def _rows(self, z: np.ndarray) -> tuple[np.ndarray, np.ndarray] | None:
        """(F, dF/dz) in the units above, each row by its largest slope; None
        where the network has no state."""
        solver, end = self._solver, self._end
        own, last = end.Pt, len(z) - 1
        # For this evaluation the pressure is an unknown by name, so its slopes
        # come with the others'. (Not in _unknown_indices: what a node or element
        # has there is read as a flow.)
        added = {f"{end.id}.P": last, f"{end.id}.Pt": last}
        try:
            solver._name_to_index |= added  # noqa: SLF001
            end.Pt = float(z[-1])
            F, J = solver._residuals_and_jacobian(z)  # noqa: SLF001
        except (ValueError, RuntimeError, ArithmeticError):
            return None
        finally:
            end.Pt = own
            for name in added:
                solver._name_to_index.pop(name, None)  # noqa: SLF001
        slopes = J.toarray() * self._unit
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
            off = (z[-1] - goal) / self._unit[-1]
            return np.append(rows[0], off), np.vstack([rows[1], np.eye(len(z))[-1]])

        rows = rows_at(z)
        for _ in range(_NEWTON_STEPS):
            if rows is None:
                return None
            F, slopes = rows
            change = np.linalg.lstsq(slopes, -F, rcond=1e-13)[0]
            size = np.abs(change).max()
            if size < ON_CURVE:
                return z + change * self._unit, slopes[: len(z) - 1]
            part = 1.0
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

    def _tangent(self, slopes: np.ndarray) -> np.ndarray:
        """The curve's direction, onward. Its sign follows the determinant of the
        rows and the direction, which stays the same along a curve, also past a
        corner of more than 90 degrees, where the direction before it misleads:
        the rows on both sides of a kink have the same slopes within the surface
        that divides them. Only where another curve crosses does it change."""
        along = np.linalg.svd(slopes)[2][-1]
        return along * self._sense * np.linalg.slogdet(np.vstack([slopes, along]))[0]
