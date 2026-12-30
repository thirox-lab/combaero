"""A station's side stream takes axial momentum only where it leaves (#1184).

Gas that leaves a channel through a hole takes 0.75 of the channel's axial
velocity with it (Bassett, Winterbone and Pearson 2001); gas that enters
through a hole brings none. The coefficient was fixed when the station was
built: a liner's hole that turned round pushed the duct flow along, and an
impingement row that ran backwards left its momentum in the gap, whose total
pressure then rose along the flow.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    CrossflowSegmentElement,
    FlowNetwork,
    HoleCd,
    ImpingementArray,
    MassFlowBoundary,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)

sys.path.insert(0, str(Path(__file__).parent))
from _fd_jacobian import fd_jacobian, scaled_error  # noqa: E402

_AIR = cb.species.dry_air_mass()
_X = cb.species.dry_air()
_BLEED = cb.STATION_KAPPA_BLEED_BASSETT


def _solve(g: FlowNetwork) -> tuple[NetworkSolver, dict, np.ndarray]:
    s = NetworkSolver(g)
    r = s.solve(timeout=30.0)
    return s, r, np.array(r["__x_solution__"])


def _row(Pt_exit: float, Tt_exit: float, d: float, n: int) -> FlowNetwork:
    g = FlowNetwork()
    g.add_node(PressureBoundary("sup", Pt=1.0e5, Tt=500.0, Y=_AIR))
    g.add_node(PressureBoundary("ex", Pt=Pt_exit, Tt=Tt_exit, Y=_AIR))
    ImpingementArray(
        "ia",
        n_rows=n,
        d_jet=d,
        xn_d=5.0,
        yn_d=4.0,
        z_d=3.0,
        span=48 * d,
        plate_thickness=2 * d,
        hole_cd=HoleCd(correlation="fixed", Cd=0.7, exit_crossflow="none"),
    ).add_to(g, "sup", "ex")
    return g


@pytest.mark.parametrize(
    ("Pt_exit", "Tt_exit", "d", "n"),
    [
        (1.02e5, 500.0, 2.54e-4, 3),
        (1.02e5, 1700.0, 2.54e-4, 3),
        (1.02e5, 1700.0, 2.54e-3, 3),
        (1.2e5, 1700.0, 2.54e-4, 3),
        (1.2e5, 1700.0, 2.54e-3, 10),
        (1.6e5, 1700.0, 2.54e-3, 10),
    ],
)
def test_an_impingement_array_running_backwards_solves(
    Pt_exit: float, Tt_exit: float, d: float, n: int
) -> None:
    """Refused by the second law before (sigma -5e-5 to -6e-4), the ten-row
    arrays not even converged."""
    s, r, x = _solve(_row(Pt_exit, Tt_exit, d, n))
    assert r["__success__"], r["__message__"]
    assert all(r[f"ia__p{i}.m_dot"] < 0.0 for i in range(1, n + 1))
    # Both halves of a row's station take Bassett's coefficient.
    for i in range(1, n + 1):
        seg = s.network.elements[f"ia__x{i}"]
        assert seg.from_kappa == _BLEED and seg.to_kappa == _BLEED
    J = s._residuals_and_jacobian(x)[1].toarray()
    # 1.2e-6 with a pressure drive of 1e-3 of P: exact to 1e-10 by the flows.
    assert scaled_error(J, fd_jacobian(s, x), x).max() < 2e-6


def _station(m_side: float, kappa: float) -> FlowNetwork:
    """0.05 kg/s along a duct with one station; a side stream of m_side
    leaves it there (enters where negative)."""
    g = FlowNetwork()
    g.add_node(MassFlowBoundary("in", m_dot=0.05, Tt=400.0, Y=_AIR))
    g.add_node(PlenumNode("a"))
    g.add_node(PlenumNode("st"))
    g.add_node(PressureBoundary("out", Pt=1.0e5, Tt=400.0, Y=_AIR))
    kw = {"length": 1e-6, "area": 5e-4, "regime": "incompressible"}
    g.add_element(OrificeElement("o", "in", "a", diameter=0.024, Cd=0.6, correlation="fixed"))
    g.add_element(
        CrossflowSegmentElement("s0", "a", "st", entry_K=0.0, to_kappa=kappa, next_seg="s1", **kw)
    )
    g.add_element(CrossflowSegmentElement("s1", "st", "out", from_kappa=kappa, prev_seg="s0", **kw))
    sign = 1.0 if m_side < 0.0 else -1.0
    g.add_node(PressureBoundary("side", Pt=1.0e5 + sign * 5e3, Tt=400.0, Y=_AIR))
    g.add_element(OrificeElement("h", "st", "side", diameter=0.008, Cd=0.6, correlation="fixed"))
    return g


@pytest.mark.parametrize("leaves", [True, False])
def test_the_stations_coefficient_follows_the_hole(leaves: bool) -> None:
    """The same bleed station: with the hole blowing out its kappa counts,
    with the hole feeding the duct it is a normal merge, kappa 0."""
    flows = {}
    for kappa in (_BLEED, 0.0):
        s, r, x = _solve(_station(0.01 if leaves else -0.01, kappa))
        assert r["__success__"], r["__message__"]
        assert (r["h.m_dot"] > 0.0) == leaves
        flows[kappa] = r["h.m_dot"], r["st.P"]
        J = s._residuals_and_jacobian(x)[1].toarray()
        assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-6
    # Both segments carry half of the station: at one state, each one's row
    # reads the kappa where the hole blows out and neither does otherwise.
    F = {}
    for kappa in (_BLEED, 0.0):
        s = NetworkSolver(_station(0.01 if leaves else -0.01, kappa))
        s._build_x0()
        F[kappa] = np.asarray(s._residuals(x))
    rows = [i for i, (n, _) in enumerate(s._row_kinds(x)) if "'s0'" in n or "'s1'" in n]
    assert len(rows) == 2
    for i in rows:
        assert (abs(F[_BLEED][i] - F[0.0][i]) > 1e-6) == leaves
    if leaves:
        assert abs(flows[_BLEED][1] - flows[0.0][1]) > 10.0  # [Pa]
    else:
        assert flows[_BLEED] == pytest.approx(flows[0.0], rel=1e-9)


def test_a_station_with_nothing_beside_it_has_no_kink_at_its_root() -> None:
    """Two arrays in series meet at a node without a hole, where the mass
    balance holds the two flows equal: the point where the kappa term starts.
    The station takes kappa 0, and a closed hole is no hole."""
    kw = {"length": 0.02, "area": 5e-4}

    def solver(hole: str) -> tuple[NetworkSolver, np.ndarray, dict]:
        g = FlowNetwork()
        g.add_node(PressureBoundary("in", Pt=1.05e5, Tt=400.0, Y=_AIR))
        g.add_node(PlenumNode("st"))
        g.add_node(PressureBoundary("out", Pt=1.0e5, Tt=400.0, Y=_AIR))
        g.add_element(
            CrossflowSegmentElement(
                "s0", "in", "st", entry_K=0.0, to_kappa=_BLEED, next_seg="s1", **kw
            )
        )
        g.add_element(
            CrossflowSegmentElement("s1", "st", "out", from_kappa=_BLEED, prev_seg="s0", **kw)
        )
        if hole != "none":
            g.add_node(PressureBoundary("side", Pt=0.9e5, Tt=400.0, Y=_AIR))
            size = {"area": 0.0} if hole == "closed" else {"diameter": 0.005}
            g.add_element(OrificeElement("h", "st", "side", Cd=0.6, correlation="fixed", **size))
        s, r, x = _solve(g)
        assert r["__success__"], r["__message__"]
        return s, x, r

    for hole, side in (("none", False), ("closed", False), ("open", True)):
        s, x, r = solver(hole)
        seg = s.network.elements["s0"], s.network.elements["s1"]
        assert (bool(seg[0]._to_sides), bool(seg[1]._from_sides)) == (side, side)
        J = s._residuals_and_jacobian(x)[1].toarray()
        assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-6
        if not side:
            assert r["s0.m_dot"] == pytest.approx(r["s1.m_dot"], rel=1e-12)


def test_a_hole_at_the_joint_of_two_arrays_takes_its_momentum_along() -> None:
    """The second array continues the first's gap: a station of its own, with
    Bassett's coefficient for a hole that draws from it there."""
    d = 1e-3
    kw = {"n_rows": 3, "d_jet": d, "xn_d": 5.0, "yn_d": 4.0, "z_d": 3.0, "span": 48 * d}
    kw |= {
        "plate_thickness": 2 * d,
        "hole_cd": HoleCd(correlation="fixed", Cd=0.7, exit_crossflow="none"),
    }
    g = FlowNetwork()
    g.add_node(PressureBoundary("sup", Pt=1.2e5, Tt=500.0, Y=_AIR))
    g.add_node(PlenumNode("mid"))
    g.add_node(PressureBoundary("ex", Pt=1.0e5, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("side", Pt=0.9e5, Tt=300.0, Y=_AIR))
    ImpingementArray("a", **kw).add_to(g, "sup", "mid")
    ImpingementArray("b", **kw).add_to(g, "sup", "ex", bypass="mid")
    g.add_element(OrificeElement("h", "mid", "side", diameter=0.003, Cd=0.6, correlation="fixed"))
    s, r, x = _solve(g)
    assert r["__success__"], r["__message__"]
    assert r["h.m_dot"] > 0.0
    into, out = s.network.elements["a__x3"], s.network.elements["b__x0"]
    assert into.to_kappa == out.from_kappa == _BLEED
    assert [e for e, _ in into._to_sides] == [e for e, _ in out._from_sides] == ["h"]
    J = s._residuals_and_jacobian(x)[1].toarray()
    assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-6


class _Stop(BaseException):
    """What a superseded or interrupted solve raises."""


def _staged() -> tuple[NetworkSolver, list, list]:
    d = 1e-3
    g = FlowNetwork()
    g.add_node(PressureBoundary("sup", Pt=1.2e5, Tt=500.0, Y=_AIR))
    g.add_node(PressureBoundary("ex", Pt=1.0e5, Tt=300.0, Y=_AIR))
    ImpingementArray(
        "ia", n_rows=3, d_jet=d, xn_d=5.0, yn_d=4.0, z_d=3.0, span=48 * d, plate_thickness=2 * d
    ).add_to(g, "sup", "ex")
    s = NetworkSolver(g)
    return s, s._crossflow_cd_plates(), [g.elements[f"ia__x{i}"] for i in (1, 2, 3)]


def _run_stage(s: NetworkSolver, plates: list) -> dict | None:
    return s._solve_constant_cd_staged(plates, {}, "hybr", 30.0, None, True, time.time())


def _switches(plates: list, gaps: list) -> tuple[set[bool], set[bool]]:
    return {e._cd_crossflow_suspended for e in plates}, {e._bleed_momentum_suspended for e in gaps}


def test_the_solvers_first_stage_runs_with_and_without_the_momentum_term() -> None:
    """Each form finds starts the other misses. The exact problem has the
    term, and a stage that fails leaves nothing switched."""
    s, plates, gaps = _staged()
    solve = s.solve
    for failing in (0, 1, 2):
        seen: list[tuple] = []

        def spy(seen: list = seen, failing: int = failing, **kw: object) -> dict:
            seen.append((*_switches(plates, gaps), "x0" in kw))
            stages = sum(not start for *_, start in seen)
            if "x0" not in kw and stages <= failing:
                return {"__success__": False}
            return solve(**kw)

        s.solve = spy
        r = _run_stage(s, plates)
        first = [({True}, {False}, False), ({True}, {True}, False)]
        exact = ({False}, {False}, True)
        if failing == 2:
            assert r is None and seen == first
        else:
            assert r is not None and r["__success__"]
            assert seen == [*first[: failing + 1], exact]
        assert _switches(plates, gaps) == ({False}, {False})


def test_an_interrupted_first_stage_leaves_nothing_switched() -> None:
    s, plates, gaps = _staged()

    def stop(**kw: object) -> dict:
        raise _Stop

    s.solve = stop
    with pytest.raises(_Stop):
        _run_stage(s, plates)
    assert _switches(plates, gaps) == ({False}, {False})
    assert not s._in_constant_cd_stage


def test_a_stage_inside_a_stage_puts_the_switches_back() -> None:
    """A wall-free seed's solver runs its own stage on the same elements. It
    cleared the outer stage's switch, which then solved a mixture."""
    s, plates, gaps = _staged()
    after: list[tuple] = []

    def nested(**kw: object) -> dict:
        before = _switches(plates, gaps)
        inner = NetworkSolver(s.network)
        inner.solve = lambda **k: {"__success__": False}
        _run_stage(inner, plates)
        after.append((before, _switches(plates, gaps)))
        return {"__success__": False}

    s.solve = nested
    assert _run_stage(s, plates) is None
    assert len(after) == 2
    assert all(before == now for before, now in after)
    assert after[1][0] == ({True}, {True})


def test_the_second_form_runs_where_the_exact_problem_fails_from_the_firsts_root() -> None:
    """Half of what it is for: the first form finds a root, too far from the
    exact one. Each form starts from the state the stage was entered with."""
    s, plates, gaps = _staged()
    solve = s.solve
    entered = s._last_x = np.array([1.0, 2.0])
    seen: list[tuple] = []

    def spy(**kw: object) -> dict:
        seen.append(("exact" if "x0" in kw else "stage", s._last_x is entered))
        if len(seen) == 2:
            return {"__success__": False}
        return solve(**kw)

    s.solve = spy
    r = _run_stage(s, plates)
    assert r is not None and r["__success__"]
    assert [k for k, _ in seen] == ["stage", "exact", "stage", "exact"]
    assert seen[0][1] and seen[2][1]


def test_a_failed_fallback_leaves_the_state_it_found() -> None:
    s, plates, _ = _staged()
    entered = s._last_x = np.array([1.0, 2.0])

    def fail(**kw: object) -> dict:
        s._last_x = np.array([3.0])
        return {"__success__": False}

    s.solve = fail
    assert _run_stage(s, plates) is None
    assert s._last_x is entered


def test_no_form_starts_without_time_left() -> None:
    s, plates, _ = _staged()
    calls = []

    def slow(**kw: object) -> dict:
        calls.append(kw["timeout"])
        return {"__success__": False}

    s.solve = slow
    # 30 s, of which 29.5 are gone.
    assert (
        s._solve_constant_cd_staged(plates, {}, "hybr", 30.0, None, True, time.time() - 29.5)
        is None
    )
    assert calls == []
