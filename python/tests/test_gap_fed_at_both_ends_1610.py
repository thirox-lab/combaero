"""An impingement gap whose two ends both stand above the supply (#1610).

A cold start sends both ends' gas inwards, to a meeting place that exists in a
narrow band of end pressures only. Outside it one flow, from the higher end,
runs the whole gap, and the solve crawled on the way to a root that was not
there. After a cold start that fails the lower end climbs from the supply's
pressure to its own.
"""

from __future__ import annotations

import warnings

import pytest

import combaero as cb
import combaero.network.solver as solver_module
from combaero.network import (
    ChannelElement,
    CrossflowSegmentElement,
    FlowNetwork,
    HoleCd,
    ImpingementArray,
    NetworkSolver,
    PlenumNode,
    PressureBoundary,
)
from combaero.network._solution_curve import MAX_STEPS
from combaero.network.solver import GAP_ATTEMPT_MAX_EVALS

_AIR = cb.species.dry_air_mass()


def _array(
    near: float, far: float, ducts: bool = False, friction: float = 0.2, lead_in: bool = False
) -> FlowNetwork:
    """The issue's array: eight rows of 1 mm holes, supply 1 bar and 300 K,
    1700 K gas beyond the exit; ``ducts``: each end behind one. ``friction``: of
    the gap's own, about what it had when #1610 was found (#1671). ``lead_in``:
    the near end at a node "entry", still to be fed."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("supply", Pt=1.0e5, Tt=300.0, Y=_AIR))
    ends = {"near": (near, 300.0), "far": (far, 1700.0)}
    for n, (P, T) in ends.items():
        g.add_node(PressureBoundary(n, Pt=P, Tt=T, Y=_AIR))
        if ducts:
            g.add_node(PlenumNode(f"{n}_p"))
            ways = (n, f"{n}_p") if n == "near" else (f"{n}_p", n)
            g.add_element(ChannelElement(f"{n}_d", *ways, length=0.1, diameter=0.05))
    if ducts:
        g.add_node(PlenumNode("s_p"))
        g.add_element(ChannelElement("s_d", "supply", "s_p", length=0.1, diameter=0.05))
    a = ImpingementArray(
        "ia", n_rows=8, d_jet=1e-3, xn_d=10.0, yn_d=4.0, z_d=1.5, span=0.048, plate_thickness=2e-3,
        hole_cd=HoleCd(correlation="fixed", Cd=0.7, exit_crossflow="none"),
    )  # fmt: skip
    tail = "_p" if ducts else ""
    if lead_in:
        g.add_node(PlenumNode("entry"))
    a.add_to(
        g, "s_p" if ducts else "supply", f"far{tail}", bypass="entry" if lead_in else f"near{tail}"
    )
    for i in range(9):
        g.elements[f"ia__x{i}"].surface.f_multiplier = friction
    return g


def _gap(r: dict) -> list[float]:
    return [r[f"ia__x{i}.m_dot"] for i in range(9)]


def _solve(g: FlowNetwork, timeout: float | None = 60.0) -> dict:
    r = NetworkSolver(g).solve(timeout=timeout)
    assert r["__success__"], r["__message__"]
    assert not r["__second_law_failures__"]
    return r


@pytest.mark.parametrize(
    ("near", "ducts"),
    [(1.20e5, False), (1.208e5, False), (1.24e5, False), (1.21e5, True), (1.30e5, True)],
)
def test_one_flow_runs_the_whole_gap(near: float, ducts: bool) -> None:
    """From the higher end to the lower one, where no cold start gets there."""
    g = _array(near, 1.22e5, ducts)
    r = _solve(g)
    forward = near > 1.22e5
    assert all((m > 0.0) == forward for m in _gap(r))
    # The rows draw, and the ends have their own pressures again.
    assert all(r[f"ia__p{i}.m_dot"] < 0.0 for i in range(1, 9))
    assert (g.nodes["near"].Pt, g.nodes["far"].Pt) == (near, 1.22e5)
    assert "gaps fed at both ends" in r["__message__"]


@pytest.mark.parametrize("near", [1.18e5, 1.2183e5])
def test_what_solves_cold_is_left_alone(near: float, monkeypatch: pytest.MonkeyPatch) -> None:
    """The one-way root at 1.18 bar, the meeting one at 1.218: the start
    that found it before finds it now, whatever the time limit."""

    def climb(*_a: object, **_k: object) -> None:
        raise AssertionError("no climb where a cold start solves")

    monkeypatch.setattr(NetworkSolver, "_solve_gap_climb", climb)
    for timeout in (20.0, None):
        gap = _gap(_solve(_array(near, 1.22e5), timeout))
        assert (gap[0] > 0.0 > gap[-1]) == (near > 1.21e5)


@pytest.mark.parametrize("near", [1.20e5, 1.21e5, 1.22e5, 1.229e5])
def test_with_all_of_its_friction_the_gap_solves_cold(near: float) -> None:
    """It holds the two flows apart from 1.194 to 1.229 bar, not only around
    1.219, and no climb is needed there (#1671)."""
    s = NetworkSolver(_array(near, 1.22e5, friction=1.0))
    r = s.solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    assert _gap(r)[0] > 0.0 > _gap(r)[-1]
    assert "gaps fed at both ends" not in r["__message__"]


def test_which_ends_are_climbed() -> None:
    """The lower of two ends above the supply; none where an end is below it,
    or where more than one way leads to a pressure."""

    def low(g: FlowNetwork) -> dict[str, float]:
        return NetworkSolver(g)._low_gap_ends()  # noqa: SLF001

    assert low(_array(1.20e5, 1.22e5)) == {"near": 1.0e5}
    assert low(_array(1.25e5, 1.22e5, ducts=True)) == {"far": 1.0e5}
    assert low(_array(0.99e5, 1.22e5)) == {}
    assert low(_array(1.22e5, 1.22e5)) == {"near": 1.0e5}
    g = _array(1.25e5, 1.22e5, ducts=True)
    g.add_node(PressureBoundary("other", Pt=1.3e5, Tt=300.0, Y=_AIR))
    g.add_element(ChannelElement("o_d", "other", "far_p", length=0.1, diameter=0.02))
    assert low(g) == {}
    g = _array(1.25e5, 1.22e5, ducts=True)  # a supply fed two ways
    g.add_node(PressureBoundary("other", Pt=0.9e5, Tt=300.0, Y=_AIR))
    g.add_element(ChannelElement("o_d", "other", "s_p", length=0.1, diameter=0.02))
    assert low(g) == {}


def _traced(
    g: FlowNetwork, monkeypatch: pytest.MonkeyPatch, fail: tuple[float, ...] = ()
) -> tuple[NetworkSolver, list[tuple[float, bool, bool, int | None]]]:
    """The solver, and its climb's attempts as they come: (the near end's
    pressure, from a start, solved, limit); those at ``fail`` fail."""
    s = NetworkSolver(g)
    inner, tried = s._solve_impl, []  # noqa: SLF001

    def attempt(**kw: object) -> dict:
        r = inner(**kw)
        if s._in_gap_climb:  # noqa: SLF001
            s._caught_count += 1  # noqa: SLF001  # as an attempt with a bad probe
            if g.nodes["near"].Pt in fail:
                r["__success__"] = False
            seeded = kw.get("x0") is not None
            tried.append((g.nodes["near"].Pt, seeded, r["__success__"], kw.get("max_evals")))
        return r

    monkeypatch.setattr(s, "_solve_impl", attempt)
    return s, tried


def test_the_climb_ends_with_one_solve_of_the_array_itself(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """At its own pressures, from the end of the curve, limited by its
    evaluations and not by the clock."""
    near = 1.208e5
    s, tried = _traced(_array(near, 1.22e5), monkeypatch)
    r = s.solve(timeout=None)
    assert r["__success__"], r["__message__"]
    assert all(m < 0.0 for m in _gap(r))
    raised = [(P, ok, n) for P, seeded, ok, n in tried if seeded and P > 1.0e5]
    assert raised == [(near, True, GAP_ATTEMPT_MAX_EVALS)]


def test_a_climb_that_does_not_arrive_changes_nothing(monkeypatch: pytest.MonkeyPatch) -> None:
    """The boundary has its pressure back, the solve goes on as before, and the
    curve is followed to its end once."""
    g = _array(1.22e5, 1.24e5)  # the near end is the lower one
    s, tried = _traced(g, monkeypatch, fail=(1.22e5,))
    s.solve(timeout=None)
    assert g.nodes["near"].Pt == 1.22e5
    assert not s._in_gap_climb  # noqa: SLF001
    assert 1 <= sum(P == 1.22e5 for P, seeded, _, _ in tried if seeded) <= MAX_STEPS


def test_a_failed_climb_leaves_the_solvers_state(monkeypatch: pytest.MonkeyPatch) -> None:
    """What the solve reports is then the cold start's, not a step's of another
    boundary pressure."""
    s, tried = _traced(_array(1.208e5, 1.22e5), monkeypatch, fail=(1.208e5,))
    assert not s._solve_impl(max_evals=30)["__success__"]  # noqa: SLF001
    before = s._last_x.copy()  # noqa: SLF001
    s._caught_exceptions, s._caught_count = ["kept"], 7  # noqa: SLF001
    assert s._solve_gap_climb({"near": 1.0e5}, "hybr", None, None, True) is None  # noqa: SLF001
    assert any(ok for *_, ok, _ in tried)
    assert (s._caught_exceptions, s._caught_count) == (["kept"], 7)  # noqa: SLF001
    assert (s._last_x == before).all()  # noqa: SLF001


def test_an_exception_in_the_climb_puts_the_boundary_back(monkeypatch: pytest.MonkeyPatch) -> None:
    g = _array(1.208e5, 1.22e5)
    s = NetworkSolver(g)
    inner = s._solve_impl  # noqa: SLF001

    def attempt(**kw: object) -> dict:
        if s._in_gap_climb:  # noqa: SLF001
            raise KeyboardInterrupt
        return inner(**kw)

    monkeypatch.setattr(s, "_solve_impl", attempt)
    with pytest.raises(KeyboardInterrupt):
        s.solve(timeout=None)
    assert g.nodes["near"].Pt == 1.208e5 and not s._in_gap_climb  # noqa: SLF001


def test_a_solve_that_succeeds_does_not_warn_of_its_attempts() -> None:
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        _solve(_array(1.94e5, 2.0e5, friction=0.1))  # one of its steps fails
    assert not [w for w in caught if "did not converge" in str(w.message)]


def test_an_attempt_ends_by_its_evaluations() -> None:
    g = _array(1.23e5, 1.22e5)
    r = NetworkSolver(g)._solve_impl(max_evals=12)  # noqa: SLF001
    assert not r["__success__"]
    assert "stopped after 12 evaluations" in r["__message__"]


def test_a_solve_climbs_once(monkeypatch: pytest.MonkeyPatch) -> None:
    """The constant-Cd stage solves cold again; a climb that has failed is not
    repeated there. The next solve has its own."""
    s = NetworkSolver(_array(1.208e5, 1.22e5))
    calls = []

    def climb(*_a: object, **_k: object) -> None:
        calls.append(1)

    monkeypatch.setattr(s, "_solve_gap_climb", climb)
    cold = {"method": "hybr", "timeout": None, "options": None, "use_jac": True, "x0": None}
    cold |= {"init_strategy": "default", "lambda_steps": None, "auto_retry": True}

    def stages(**_kw: object) -> dict:
        for _ in range(2):
            r = s._solve_flow_retries(**cold)  # noqa: SLF001
        return r

    monkeypatch.setattr(s, "_solve_entry", stages)
    s.solve()
    assert len(calls) == 1
    s.solve()
    assert len(calls) == 2


def test_a_doomed_start_is_cut_short(monkeypatch: pytest.MonkeyPatch) -> None:
    """At 1.225 bar the cold start crawls for as long as it may: 380 evaluations
    for the whole solve with the limit of 200, 521 with one of 500."""

    def evaluations() -> int:
        s = NetworkSolver(_array(1.225e5, 1.22e5))
        inner, count = s._residuals_and_jacobian, [0]  # noqa: SLF001

        def counted(*a: object, **kw: object) -> tuple:
            count[0] += 1
            return inner(*a, **kw)

        s._residuals_and_jacobian = counted  # type: ignore[method-assign]  # noqa: SLF001
        assert s.solve(timeout=None)["__success__"]
        return count[0]

    limited = evaluations()
    monkeypatch.setattr(solver_module, "GAP_ATTEMPT_MAX_EVALS", 500)
    assert limited < evaluations()


def test_arrays_that_share_their_low_end() -> None:
    """It starts from the lower of their supplies, in whichever order they were
    added: from the other's, one array would still be fed at both ends."""
    for order in ((1.0e5, 1.05e5), (1.05e5, 1.0e5)):
        g = _array(1.20e5, 1.22e5)
        g.nodes["supply"].Pt = order[0]
        g.add_node(PressureBoundary("supply2", Pt=order[1], Tt=300.0, Y=_AIR))
        a = ImpingementArray(
            "ib", n_rows=4, d_jet=1e-3, xn_d=10.0, yn_d=4.0, z_d=1.5, span=0.048,
            plate_thickness=2e-3,
        )  # fmt: skip
        a.add_to(g, "supply2", "far", bypass="near")
        assert NetworkSolver(g)._low_gap_ends() == {"near": 1.0e5}  # noqa: SLF001


def _in_series(
    near: float,
    rows: tuple[int, int],
    friction: float,
    second: float | None = None,
    plenum: bool = False,
) -> FlowNetwork:
    """Two arrays on one supply at 1 bar (``second``: the second on its own;
    ``plenum``: from a plenum fed two ways), the second's gap going on from the
    first's; the far end at 1.22 bar."""
    g = FlowNetwork()
    for n, P, T in (("supply", 1.0e5, 300.0), ("near", near, 300.0), ("far", 1.22e5, 1700.0)):
        g.add_node(PressureBoundary(n, Pt=P, Tt=T, Y=_AIR))
    g.add_node(PlenumNode("between"))
    if second is not None:
        g.add_node(PressureBoundary("supply_2", Pt=second, Tt=300.0, Y=_AIR))
    if plenum:  # fed two ways
        g.add_node(PlenumNode("supply_2"))
        for n, P in (("feed_1", 1.02e5), ("feed_2", 0.98e5)):
            g.add_node(PressureBoundary(n, Pt=P, Tt=300.0, Y=_AIR))
            g.add_element(ChannelElement(f"{n}_d", n, "supply_2", length=0.1, diameter=0.05))
    for a, n, start, end in (("ia", rows[0], "near", "between"), ("ib", rows[1], "between", "far")):
        ImpingementArray(
            a, n_rows=n, d_jet=1e-3, xn_d=10.0, yn_d=4.0, z_d=1.5, span=0.048,
            plate_thickness=2e-3,
            hole_cd=HoleCd(correlation="fixed", Cd=0.7, exit_crossflow="none"),
        ).add_to(g, "supply" if a == "ia" or "supply_2" not in g.nodes else "supply_2", end, bypass=start)  # fmt: skip
        for i in range(n + 1):
            g.elements[f"{a}__x{i}"].surface.f_multiplier = friction
    return g


@pytest.mark.parametrize(
    ("near", "rows", "friction"),
    [(1.22e5, (3, 3), 0.5), (1.22e5, (1, 3), 0.5), (1.2322e5, (4, 4), 0.2)],
)
def test_arrays_in_series_are_one_gap(near: float, rows: tuple[int, int], friction: float) -> None:
    """Looked at one by one, neither has two ends of its own, and no climb went
    (#1684)."""
    g = _in_series(near, rows, friction)
    low = "near" if near <= 1.22e5 else "far"
    assert NetworkSolver(g)._low_gap_ends() == {low: 1.0e5}  # noqa: SLF001
    r = _solve(g)
    assert all(r[f"{a}__p{i}.m_dot"] < 0.0 for a, n in zip(("ia", "ib"), rows, strict=True)
               for i in range(1, n + 1))  # fmt: skip


@pytest.mark.parametrize("second", [1.0e5, 0.9e5, 1.21e5, 1.25e5])
def test_arrays_in_series_on_two_supplies(second: float) -> None:
    """The climb starts at the lower one, also where the other is close below
    the ends or above them."""
    g = _in_series(1.22e5, (3, 3), 0.5, second)
    assert NetworkSolver(g)._low_gap_ends() == {"near": min(second, 1.0e5)}  # noqa: SLF001
    _solve(g)


def test_a_supply_fed_two_ways_leaves_the_other_one() -> None:
    """Its pressure is not known before the solve; the other array's is."""
    g = _in_series(1.22e5, (3, 3), 0.5, plenum=True)
    assert NetworkSolver(g)._low_gap_ends() == {"near": 1.0e5}  # noqa: SLF001
    _solve(g)


@pytest.mark.parametrize("named", [False, True])
def test_a_duct_that_leads_into_the_gap(named: bool) -> None:
    """Whether it names the gap's first segment as its next or not, the gap is
    entered from a node: it is climbed, and its start pays the entry."""
    g = _array(1.208e5, 1.22e5, lead_in=True)
    lead = g.elements["ia__x0"]
    g.add_element(
        CrossflowSegmentElement(
            "duct", "near", "entry", length=0.01, area=lead.area, Dh=lead.Dh,
            next_seg="ia__x0" if named else None,
        )
    )  # fmt: skip
    s = NetworkSolver(g)
    assert s._low_gap_ends() == {"near": 1.0e5}  # noqa: SLF001
    assert (lead._prev is not None) == named  # noqa: SLF001
    assert lead._seed_heads(True) == (1.0, None)  # noqa: SLF001
    _solve(g)
