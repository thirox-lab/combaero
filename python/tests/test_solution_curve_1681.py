"""A network's solutions over one end's pressure, followed by the curve's length
(#1681): the impingement gap fed at both ends at nearly one pressure.

There the gap's two flows meet inside it or one runs it whole, and between the
two layouts the solutions turn back at almost every row. Raising the lower end
in steps of pressure ended beside them.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from test_gap_fed_at_both_ends_1610 import _array, _gap, _solve

from combaero.network import NetworkSolver
from combaero.network._solution_curve import SolutionCurve


def _followed(near: float, far: float, ducts: bool = False, friction: float = 0.5) -> dict:
    """The climb alone, without the cold start before it: the solution, and the
    curve's points (step, z, tangent) as they were reached."""
    s = NetworkSolver(_array(near, far, ducts, friction))
    points: list = []
    inner = SolutionCurve._step  # noqa: SLF001

    def step(self: SolutionCurve, z: np.ndarray, along: np.ndarray, length: float):  # noqa: ANN202
        out = inner(self, z, along, length)
        rows = None if out is None else self._rows(out[0])  # noqa: SLF001
        points.append((length, self, out, rows))
        return out

    with pytest.MonkeyPatch.context() as m, warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m.setattr(SolutionCurve, "_step", step)
        sol = s._solve_gap_climb(s._low_gap_ends(), "hybr", None, None, True)  # noqa: SLF001
    return {"sol": sol, "points": points, "solver": s}


@pytest.mark.parametrize(
    ("near", "far", "ducts", "friction"),
    [
        (1.22e5, 1.22e5, False, 0.5),  # the issue's
        (1.0978e5, 1.1e5, False, 0.5),  # neither end's pressure led there
        (1.0978e5, 1.1e5, False, 0.4),
        (1.4028e5, 1.4e5, False, 0.8),
        (1.4e5, 1.4e5, True, 0.8),  # behind ducts
        (1.4e5, 1.4e5, True, 1.0),
    ],
)
def test_ends_at_nearly_one_pressure_solve(
    near: float, far: float, ducts: bool, friction: float
) -> None:
    r = _solve(_array(near, far, ducts, friction))
    assert _gap(r)[0] > 0.0
    drawn = sum(r[f"ia__p{i}.m_dot"] for i in range(1, 9))
    assert _gap(r)[0] - _gap(r)[-1] == pytest.approx(-drawn, rel=1e-6)


def test_the_curve_turns_back_and_every_point_is_a_solution() -> None:
    out = _followed(1.22e5, 1.22e5)
    assert out["sol"] is not None
    pressures = []
    for _, curve, point, rows in out["points"]:
        if point is None:
            continue
        pressures.append(point[0][curve._pressure])  # noqa: SLF001
        assert np.abs(rows[0]).max() < 1e-6
    rising = np.diff(pressures) > 0.0
    assert np.count_nonzero(rising[1:] != rising[:-1]) >= 2


def test_a_choked_end_comes_off_its_choke() -> None:
    """The lower end draws all it can: its pressure rises while its flow stays,
    and at the corner behind that only a short step gets on."""
    out = _followed(6.0e5, 6.1e5, friction=1.0)
    assert out["sol"] is not None
    taken = [(p[0][-1], p[0][c._pressure]) for _, c, p, _ in out["points"] if p is not None]  # noqa: SLF001
    (m0, P0), (m1, P1) = taken[:2]
    assert P1 > P0 + 1e3
    assert m1 == pytest.approx(m0, rel=1e-5)


@pytest.mark.parametrize(
    ("near", "far", "friction"),
    [
        # Neither with 50 steps, nor with a shortest one of 1e-3, nor with points
        # 1e-4 off the curve.
        (6.3e5, 6.0e5, 1.0),
        # The first point at the end's own pressure is no solution of the array:
        # not with steps of 0.3 past it.
        (4.725e5, 4.5e5, 0.3),
    ],
)
def test_arrays_that_need_the_steps_constants(near: float, far: float, friction: float) -> None:
    assert _followed(near, far, friction=friction)["sol"] is not None


def test_the_freed_end_still_takes_its_gas_at_its_static_pressure() -> None:
    """The far end, behind a duct, draws at the start of the climb. As a plain
    flow boundary it would keep the duct's velocity head, and the start would be
    no solution."""
    out = _followed(1.4007e5, 1.4e5, ducts=True, friction=0.1)
    assert out["sol"] is not None
    _, curve, point, _ = out["points"][0]
    assert point is not None
    assert curve._free.exit_head_lost(True)  # noqa: SLF001


def test_the_boundary_is_itself_again() -> None:
    s = NetworkSolver(_array(1.22e5, 1.22e5, friction=0.5))
    end = s.network.nodes["near"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert s._solve_gap_climb({"near": 1.0e5}, "hybr", 0.0, None, True) is None  # noqa: SLF001
        assert s.network.nodes["near"] is end
        assert end.Pt == 1.22e5
        assert s._solve_gap_climb({"near": 1.0e5}, "hybr", None, None, True) is not None  # noqa: SLF001
    assert s.network.nodes["near"] is end
    assert end.Pt == 1.22e5
    assert "near.P" not in s.unknown_names
