"""A network's solutions over one end's pressure, followed by the curve's length
(#1681): the impingement gap fed at both ends at nearly one pressure.

There the gap's two flows meet inside it or one runs it whole, and between the
two layouts the solutions turn back at almost every row. Raising the lower end
in steps of pressure ended beside them.
"""

from __future__ import annotations

import warnings
from collections.abc import Callable

import _jacobian_sweep as js
import numpy as np
import pytest
from test_gap_fed_at_both_ends_1610 import _array, _gap, _solve

import combaero as cb
from combaero.network import (
    ChannelElement,
    CombustorNode,
    EnergyBoundary,
    FlowNetwork,
    FuelBoundary,
    HoleCd,
    ImpingementArray,
    LosslessConnectionElement,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)
from combaero.network._solution_curve import SolutionCurve


def _quietly(run: Callable[[], dict | None]) -> dict | None:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return run()


def _followed(g: FlowNetwork) -> tuple[dict | None, list[tuple[SolutionCurve, np.ndarray]]]:
    """The climb alone, without the cold start before it: the solution, and the
    curve's points as they were reached."""
    s = NetworkSolver(g)
    points: list[tuple[SolutionCurve, np.ndarray]] = []
    inner = SolutionCurve._correct  # noqa: SLF001

    def correct(self: SolutionCurve, z: np.ndarray, goal: float | None = None):  # noqa: ANN202
        out = inner(self, z, goal)
        if out is not None and goal is None:
            points.append((self, out[0]))
        return out

    with pytest.MonkeyPatch.context() as m:
        m.setattr(SolutionCurve, "_correct", correct)
        sol = _quietly(lambda: s._solve_gap_climb(s._low_gap_ends(), "hybr", None, None, True))  # noqa: SLF001
    return sol, points


def _with_outlet(g: FlowNetwork, end: str) -> FlowNetwork:
    """A duct from the array's end to 0.9 bar: the end serves it as well."""
    g.add_node(PressureBoundary("out", Pt=0.9e5, Tt=900.0))
    g.add_element(ChannelElement("leak", end, "out", length=0.1, diameter=0.01))
    return g


def _with_hole(g: FlowNetwork, end: str) -> FlowNetwork:
    """An orifice from 1.6 bar into the array's end."""
    g.add_node(PressureBoundary("in", Pt=1.6e5, Tt=900.0))
    g.add_element(OrificeElement("hole", "in", end, Cd=0.7, diameter=0.01, correlation="fixed"))
    return g


def _with_combustor(g: FlowNetwork, end: str) -> FlowNetwork:
    """The array's end is the only air of a combustor with a fuel controller."""
    Y = list(cb.species.pure_species("CH4"))
    g.add_node(CombustorNode("B"))
    g.add_node(PressureBoundary("out", Pt=0.9e5))
    g.add_node(FuelBoundary("F", combustor="B", Tt_target=1900.0, Tt=300.0, Y=Y))
    g.add_element(ChannelElement("air", end, "B", length=0.1, diameter=0.02))
    g.add_element(ChannelElement("exit", "B", "out", length=0.1, diameter=0.03))
    g.add_element(LosslessConnectionElement("fuel", "F", "B"))
    return g


def _one_boundary() -> FlowNetwork:
    """The array with one boundary behind both ends, each through its duct."""
    array = _array(1.1e5, 1.1e5, ducts=True, friction=0.3)
    g = FlowNetwork()
    for node in array.nodes.values():
        if node.id != "far":
            g.add_node(node)
    for e in array.elements.values():
        back = ChannelElement("far_d", "far_p", "near", length=0.1, diameter=0.05)
        g.add_element(back if e.id == "far_d" else e)
    g.nodes["near"].Tt = 1700.0
    return g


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
    sol, points = _followed(_array(1.22e5, 1.22e5, friction=0.5))
    assert sol is not None
    for curve, z in points:
        assert np.abs(curve._rows(z)[0]).max() < 1e-6  # noqa: SLF001
    rising = np.diff([z[-1] for _, z in points]) > 0.0
    assert np.count_nonzero(rising[1:] != rising[:-1]) >= 2


@pytest.mark.parametrize(
    "network",
    [
        lambda: _array(1.22e5, 1.22e5, friction=0.5),
        lambda: _array(1.4007e5, 1.4e5, ducts=True, friction=0.3),
        lambda: _array(6.0e5, 6.1e5, friction=1.0),  # starts choked
        lambda: _with_outlet(_array(1.222e5, 1.22e5, friction=0.5), "far"),
        lambda: _with_combustor(_array(1.22e5, 1.2212e5, friction=0.5), "near"),
        # A hole reads the static pressure where it leaves, ducts the total one.
        lambda: _with_hole(_array(1.222e5, 1.22e5, friction=0.5), "far"),
        _one_boundary,
    ],
    ids=["plain", "ducts", "choked", "outlet", "combustor", "hole", "one boundary"],
)
def test_the_slopes_by_the_ends_pressure(network: Callable[[], FlowNetwork]) -> None:
    """The last column of the rows, against central differences in the best of
    three steps, at every third point of the curve."""
    sol, points = _followed(network())
    assert sol is not None
    for curve, z in points[::3]:
        _assert_last_column(curve, z, curve._rows(z)[1], 1e-7)  # noqa: SLF001


def _assert_last_column(
    curve: SolutionCurve, z: np.ndarray, slopes: np.ndarray, tol: float
) -> None:
    unit = curve._unit  # noqa: SLF001
    raw = _raw(curve, z, True) * unit
    size = np.abs(raw).max(axis=1) / np.abs(slopes[:, :-1]).max(axis=1)
    off = []
    for h in (1e-4, 1e-5, 1e-6, 1e-7):
        d = h * unit * np.eye(len(z))[-1]
        slope = (_raw(curve, z + d, False) - _raw(curve, z - d, False)) / (2.0 * h)
        off.append(np.abs(slope / size - slopes[:, -1]))
    assert np.min(off, axis=0).max() < tol


def _raw(curve: SolutionCurve, z: np.ndarray, slopes: bool) -> np.ndarray:
    """The network's own residuals at ``z``, or their slopes by its unknowns."""
    end, own = curve._end, curve._end.Pt  # noqa: SLF001
    try:
        end.Pt = float(z[-1])
        F, J = curve._solver._residuals_and_jacobian(z[:-1])  # noqa: SLF001
    finally:
        end.Pt = own
    return np.pad(J.toarray(), ((0, 0), (0, 1))) if slopes else np.asarray(F)


def test_a_choked_end_comes_off_its_choke() -> None:
    """The lower end draws all it can: its pressure rises while its flow stays."""
    sol, points = _followed(_array(6.0e5, 6.1e5, friction=1.0))
    assert sol is not None
    curve = points[0][0]
    m = curve._solver.unknown_names.index("ia__x0.m_dot")  # noqa: SLF001
    (z0, z1) = (z for _, z in points[:2])
    assert z1[-1] > z0[-1] + 1e3
    assert z1[m] == pytest.approx(z0[m], rel=1e-5)


@pytest.mark.parametrize(
    ("near", "far", "friction"),
    [
        (1.28e5, 1.22e5, 0.05),  # not with MAX_STEPS 50
        (1.25e5, 1.22e5, 0.05),  # not with SHORTEST_STEP 0.01
        (2.0e5, 2.0e5, 1.0),  # not where a long step goes on past the goal
    ],
)
def test_arrays_that_need_the_steps_constants(near: float, far: float, friction: float) -> None:
    assert _followed(_array(near, far, friction=friction))[0] is not None


@pytest.mark.parametrize("build", [_with_outlet, _with_combustor])
@pytest.mark.parametrize(("near", "far"), [(1.22e5, 1.2212e5), (1.22122e5, 1.22e5)])
def test_an_end_that_serves_something_else(
    build: Callable[[FlowNetwork, str], FlowNetwork], near: float, far: float
) -> None:
    """The lower end. It stays the same boundary while the curve is followed: as a
    flow boundary it delivered a mix, and a combustor on it was refused."""
    g = build(_array(near, far, friction=0.5), "near" if near < far else "far")
    sol, _ = _followed(g)
    assert sol is not None


def test_one_boundary_that_feeds_both_ends() -> None:
    """At the supply's pressure it all stands still: the curve starts from rest."""
    assert _followed(_one_boundary())[0] is not None


def _with_more_arrays(g: FlowNetwork, *arrays: tuple[int, float]) -> FlowNetwork:
    """Further ones (rows, friction) on the same supply and between the same ends."""
    for k, (n_rows, friction) in enumerate(arrays):
        a = ImpingementArray(
            f"i{k}", n_rows=n_rows, d_jet=1e-3, xn_d=10.0, yn_d=4.0, z_d=1.5, span=0.048,
            plate_thickness=2e-3,
            hole_cd=HoleCd(correlation="fixed", Cd=0.7, exit_crossflow="none"),
        )  # fmt: skip
        a.add_to(g, "supply", "far", bypass="near")
        for i in range(n_rows + 1):
            g.elements[f"i{k}__x{i}"].surface.f_multiplier = friction
    return g


def test_a_corner_of_more_than_a_right_angle() -> None:
    """Led by the direction before the corner, the curve went back and forth at it
    for all its steps."""
    sol, points = _followed(_with_more_arrays(_array(1.4e5, 1.4e5, friction=0.5), (5, 0.5)))
    assert sol is not None
    along = [curve._tangent(curve._rows(z)[1]) for curve, z in points]  # noqa: SLF001
    assert min(a @ b for a, b in zip(along, along[1:], strict=False)) < 0.0


@pytest.mark.parametrize("P", [1.22e5, 1.4e5])
def test_where_two_curves_cross(P: float) -> None:
    """Two arrays alike turn at once: the determinant's sign changes there, and led
    by it alone the curve went back and forth."""
    assert _followed(_with_more_arrays(_array(P, P, friction=0.5), (8, 0.5)))[0] is not None


def test_six_corners_in_a_row() -> None:
    """Four arrays, six real reversals one after the other: taken for a crossing
    after the third, the curve ran back to where it came from."""
    g = _with_more_arrays(_array(1.4e5, 1.4e5, friction=0.5), (3, 0.8), (4, 0.5), (4, 0.5))
    assert _followed(g)[0] is not None


def test_a_step_that_ends_behind_its_start() -> None:
    """Newton may come back to the curve behind the point it left from: the curve
    then went round in circles, forward by its direction all the time."""
    g = FlowNetwork()
    for name, P, T in (("supply", 1.0e5, 300.0), ("near", 1.996e5, 300.0), ("far", 2.0e5, 1700.0)):
        g.add_node(PressureBoundary(name, Pt=P, Tt=T, Y=cb.species.dry_air_mass()))
    assert _followed(_with_more_arrays(g, (6, 0.5), (5, 0.8)))[0] is not None


def test_an_unknown_heat_has_its_own_scale() -> None:
    """One row's node is held at 900 K: its heat, in W, is an unknown as well. In
    steps of one watt the curve did not get there."""
    g = _array(1.22e5, 1.22e5, friction=0.5)
    g.nodes["ia__c4"].add_energy_boundary(EnergyBoundary("q", Tt_target=900.0))
    assert _followed(g)[0] is not None


@pytest.mark.parametrize("on", [None, "supply", "far"])
def test_a_large_line_sets_no_scale(on: str | None) -> None:
    """40 bar and 1 m bore, apart from the array or on one of its boundaries."""
    g = _array(1.1e5, 1.1e5, friction=0.5)
    g.add_node(PressureBoundary("in40", Pt=40.0e5))
    g.add_node(PlenumNode("mid"))
    if on is None:
        g.add_node(PressureBoundary("out40", Pt=39.0e5))
    g.add_element(ChannelElement("l1", "in40", "mid", length=0.1, diameter=1.0))
    g.add_element(ChannelElement("l2", "mid", on or "out40", length=0.1, diameter=1.0))
    assert _followed(g)[0] is not None


@pytest.mark.parametrize("family", ["combustor", "walled_combustor", "merge_chamber", "film"])
def test_the_slopes_by_any_boundarys_pressure(family: str) -> None:
    """Where the boundary's stream is mixed, burnt or meets a chamber, on networks
    of the Jacobian sweep. A burner's temperature follows the pressure its streams
    arrive with; that part was missing."""
    compared = 0
    for case in js.full_cases(range(1), js.EXTRA_SEEDS, ((3, 2),), [family]):
        x0, points = js.case_points(case, 3)
        for p in points:
            s = js.resolved_solver(case)
            for b in [n for n in s.network.nodes.values() if isinstance(n, PressureBoundary)]:
                curve = SolutionCurve(s, b)
                curve._unit = np.append(js.column_scale(s, p.x, x0), b.Pt)  # noqa: SLF001
                rows = curve._rows(np.append(p.x, b.Pt))  # noqa: SLF001
                if rows is not None:
                    _assert_last_column(curve, np.append(p.x, b.Pt), rows[1], 2e-5)
                    compared += 1
    assert compared > 5


def test_the_boundary_has_its_pressure_back() -> None:
    """After an interruption on the way as well, and no unknown is left over."""
    s = NetworkSolver(_array(1.22e5, 1.22e5, friction=0.5))
    end = s.network.nodes["near"]
    inner, count = s._residuals_and_jacobian, [0]  # noqa: SLF001

    def interrupted(*a: object, **k: object) -> tuple:
        if end.Pt not in (1.0e5, 1.22e5):
            count[0] += 1
            if count[0] == 5:
                raise KeyboardInterrupt
        return inner(*a, **k)  # type: ignore[arg-type]

    s._residuals_and_jacobian = interrupted  # type: ignore[method-assign]  # noqa: SLF001
    with pytest.raises(KeyboardInterrupt):
        _quietly(lambda: s._solve_gap_climb({"near": 1.0e5}, "hybr", None, None, True))  # noqa: SLF001
    assert end.Pt == 1.22e5
    assert not {"near.P", "near.Pt"} & s._name_to_index.keys()  # noqa: SLF001


def test_the_curve_ends_with_the_time() -> None:
    s = NetworkSolver(_array(1.22e5, 1.22e5, friction=0.5))
    s.network.nodes["near"].Pt = 1.0e5
    x = np.asarray(_quietly(lambda: s.solve(timeout=None))["__x_solution__"])
    s.network.nodes["near"].Pt = 1.22e5
    asked = []

    def out_of_time() -> bool:
        asked.append(1)
        return len(asked) > 3

    def finish(x: np.ndarray) -> dict:
        raise AssertionError("not on the way yet")

    end = s.network.nodes["near"]
    assert SolutionCurve(s, end).follow(x, 1.0e5, finish, out_of_time) is None
    assert len(asked) == 4
    assert end.Pt == 1.22e5  # exactly: the array is solved at it
