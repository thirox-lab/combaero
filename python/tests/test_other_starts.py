"""Other starts where the usual cold solve does not converge.

Each start solves its own copy of the network, so that none sees what another
left behind, and may run in a process of its own. The first in the list that
solves is used, whichever is fastest: a network with two solutions must give
the same one every time.
"""

from __future__ import annotations

import copy
import multiprocessing as mp
import os
import signal
import subprocess
import sys
import time
import warnings
from collections.abc import Iterator
from typing import Any

import numpy as np
import pytest
from test_jet_impulse_static_1562 import _net

import combaero as cb
from combaero.network import (
    FlowNetwork,
    LosslessConnectionElement,
    MassFlowBoundary,
    NetworkSolver,
    OtherStarts,
    _other_starts,
)
from combaero.network import solver as _solver
from combaero.network._other_starts import STARTS, Outcome, Race, Request
from combaero.network.solver import _never, _Superseded

REQUEST = Request("hybr", None, True)


@pytest.fixture(autouse=True)
def _quiet() -> Iterator[None]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        yield


def _race(processes: int = 4, timeout: float | None = 30.0) -> Race:
    # A network that every start applies to.
    g = FlowNetwork()
    g.add_node(MassFlowBoundary("m", m_dot=0.1, Tt=300.0, Y=list(cb.species.dry_air_mass())))
    return Race(OtherStarts(processes), g, {}, REQUEST, timeout)


def _solved(i: int) -> Outcome:
    return Outcome(STARTS[i].name, "solved", 0.1, ["x"], np.array([float(i)]))


def _failed(i: int) -> Outcome:
    return Outcome(STARTS[i].name, "failed", 0.1)


# Stand-ins for a start's process; imported by name in the child.
def _slow_first(conn: Any, job: Any) -> None:
    time.sleep(1.0 if job.start == 0 else 0.0)
    conn.send(_solved(job.start) if job.start < 2 else _failed(job.start))


def _first_fails(conn: Any, job: Any) -> None:
    conn.send(_failed(0) if job.start == 0 else _solved(job.start))


def _first_dies(conn: Any, job: Any) -> None:
    if job.start == 0:
        os.kill(os.getpid(), signal.SIGKILL)
    conn.send(_solved(1) if job.start == 1 else _failed(job.start))


def _cannot_start(conn: Any, job: Any) -> None:
    sys.exit(1)


def _first_two_solve(conn: Any, job: Any) -> None:
    conn.send(_solved(job.start) if job.start < 2 else _failed(job.start))


def _never_ends(conn: Any, job: Any) -> None:
    time.sleep(120.0)


@pytest.mark.parametrize(
    ("child", "processes", "used"),
    [(_slow_first, 4, 0), (_first_fails, 4, 1), (_first_fails, 2, 1), (_first_dies, 4, 1)],
    ids=["slow first", "first fails", "two at a time", "first dies"],
)
def test_the_first_in_the_list_that_solves_is_used(
    monkeypatch: pytest.MonkeyPatch, child: Any, processes: int, used: int
) -> None:
    monkeypatch.setattr(_other_starts, "_child", child)
    with _race(processes) as race:
        found = [o for o in race.outcomes() if o.x is not None]
        assert race.solved
    assert found[0].name == STARTS[used].name
    assert mp.active_children() == []


def test_a_start_that_does_not_end_is_cut_short(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(_other_starts, "_child", _never_ends)
    monkeypatch.setattr(_other_starts, "_GRACE", 0.5)
    t0 = time.time()
    with _race(timeout=2.0) as race:
        status = [o.status for o in race.outcomes()]
    assert status == ["cut_short"] * len(STARTS)
    assert time.time() - t0 < 10.0
    assert mp.active_children() == []


def test_a_usual_solve_that_converges_stops_them(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(_other_starts, "_child", _never_ends)
    monkeypatch.setattr(_other_starts, "HEAD_START", 0.0)
    with _race():
        time.sleep(1.0)
        assert mp.active_children()
    assert mp.active_children() == []


def test_a_quick_usual_solve_starts_none(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(_other_starts, "_child", _never_ends)
    with _race():
        time.sleep(0.2)
        assert mp.active_children() == []


def test_in_turn_each_gets_a_share_of_the_time(monkeypatch: pytest.MonkeyPatch) -> None:
    budgets: list[float] = []

    def run(job: Any) -> Outcome:
        budgets.append(job.timeout)
        return _failed(job.start)

    monkeypatch.setattr(_other_starts, "_run", run)
    for timeout, expected in (
        (100.0, [20.0, 35.0, 20.0, 100.0]),
        # Never less than a solve needs for its own fallbacks, while it lasts.
        (10.0, [6.0, 6.0, 6.0, 10.0]),
        (3.0, [3.0] * 4),
        (0.5, []),
        (None, [20.0] * 4),
    ):
        budgets.clear()
        with _race(1, timeout) as race:
            status = [o.status for o in race.outcomes()]
        assert budgets == pytest.approx(expected, abs=0.1)
        assert status == (["failed"] * 4 if expected else ["not_tried"] * 4)


def test_the_thermo_model_goes_with_a_start(monkeypatch: pytest.MonkeyPatch) -> None:
    """It belongs to the process: another one would start with the default."""
    before = cb.thermo_model()
    other = next(m for m in ("nasa9", "nasa9_c2") if m != before)
    sent: list[Any] = []

    class Conn:
        send = staticmethod(sent.append)
        close = staticmethod(lambda: None)

    monkeypatch.setattr(_other_starts, "_run", lambda job: cb.thermo_model())
    try:
        cb.set_thermo_model(other)
        job = _race()._job(0, 1.0)
        cb.set_thermo_model(before)
        _other_starts._child(Conn(), job)  # type: ignore[arg-type]
    finally:
        cb.set_thermo_model(before)
    assert sent == [other]


def _usual_solve_fails(monkeypatch: pytest.MonkeyPatch, s: NetworkSolver) -> None:
    real = s._solve_flow_retries
    failed = {"__success__": False, "__converged__": False, "__message__": "stalled"}
    monkeypatch.setattr(
        s,
        "_solve_flow_retries",
        lambda **kw: dict(failed) if kw["x0"] is None else real(**kw),
    )


def _flows(r: dict[str, Any]) -> dict[str, float]:
    return {k: v for k, v in r.items() if k.endswith(".m_dot")}


@pytest.mark.parametrize("processes", [1, 2])
def test_a_network_is_solved_from_another_start(
    monkeypatch: pytest.MonkeyPatch, processes: int
) -> None:
    s = NetworkSolver(_net(0.02, 30.0))
    s.other_starts = OtherStarts(processes)
    _usual_solve_fails(monkeypatch, s)
    r = s.solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    assert "solved from another start: the residuals released step by step" in r["__message__"]
    assert "stalled" in r["__message__"]
    assert r["__other_starts__"][0]["name"] == "newton_homotopy"
    assert r["__other_starts__"][0]["status"] == "solved"
    assert _flows(r) == pytest.approx(_flows(NetworkSolver(_net(0.02, 30.0)).solve()), rel=1e-6)


def test_without_the_option_there_are_none(monkeypatch: pytest.MonkeyPatch) -> None:
    s = NetworkSolver(_net(0.02, 30.0))
    _usual_solve_fails(monkeypatch, s)
    r = s.solve(timeout=60.0)
    assert not r["__success__"]
    assert "__other_starts__" not in r


def test_a_refused_root_is_not_searched_again(monkeypatch: pytest.MonkeyPatch) -> None:
    s = NetworkSolver(_net(0.02, 30.0))
    s.other_starts = OtherStarts()
    refused = {"__success__": False, "__converged__": True, "__message__": "refused"}
    monkeypatch.setattr(s, "_solve_flow_retries", lambda **_: dict(refused))
    assert s.solve(timeout=60.0)["__message__"] == "refused"


def test_all_fail(monkeypatch: pytest.MonkeyPatch) -> None:
    s = NetworkSolver(_net(0.02, 30.0))
    s.other_starts = OtherStarts()
    _usual_solve_fails(monkeypatch, s)
    monkeypatch.setattr(_other_starts, "_run", lambda job: _failed(job.start))
    r = s.solve(timeout=60.0)
    # No flow is imposed in this network: none to raise step by step.
    assert r["__message__"] == "stalled [3 of 3 other starts tried, none solved it]"
    assert [o["name"] for o in r["__other_starts__"]] == [
        "newton_homotopy",
        "plain_guess",
        "boundary_ramp",
    ]


def test_a_solution_that_does_not_hold_here_is_passed_over(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    good = NetworkSolver(_net(0.02, 30.0))
    x = np.asarray(good.solve()["__x_solution__"])
    s = NetworkSolver(_net(0.02, 30.0))
    s.other_starts = OtherStarts()
    _usual_solve_fails(monkeypatch, s)

    def run(job: Any) -> Outcome:
        names = list(good.unknown_names) if job.start else ["another"]
        return Outcome(STARTS[job.start].name, "solved", 0.1, names, x)

    monkeypatch.setattr(_other_starts, "_run", run)
    r = s.solve(timeout=60.0)
    assert r["__success__"]
    assert "a plain first guess of the flows" in r["__message__"]
    assert [o["status"] for o in r["__other_starts__"]] == ["failed", "solved"]


def test_a_network_that_cannot_be_copied_says_so(monkeypatch: pytest.MonkeyPatch) -> None:
    g = _net(0.02, 30.0)
    g.nodes["gas"].note = lambda: None  # type: ignore[attr-defined]
    s = NetworkSolver(g)
    s.other_starts = OtherStarts()
    _usual_solve_fails(monkeypatch, s)
    r = s.solve(timeout=60.0)
    assert not r["__success__"]
    assert "no other starts: the network cannot be copied" in r["__message__"]


def test_a_found_start_ends_the_usual_solve(monkeypatch: pytest.MonkeyPatch) -> None:
    s = NetworkSolver(_net(0.02, 30.0))
    s.other_starts = OtherStarts(2)
    monkeypatch.setattr(_other_starts, "HEAD_START", 0.0)
    real = s._solve_flow_retries

    def endless(**kw: Any) -> dict:
        if kw["x0"] is not None:
            return real(**kw)
        while True:
            real(**{**kw, "x0": None})

    monkeypatch.setattr(s, "_solve_flow_retries", endless)
    r = s.solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    assert "the usual solve: had not ended yet" in r["__message__"]
    assert s._superseded is _never


@pytest.mark.parametrize("evaluations", [1, 4, 9])
@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
def test_a_solve_ended_midway_leaves_nothing_behind(evaluations: int, regime: str) -> None:
    """A solver whose solve was cut off solves as a new one does (to what the
    Fanno kernels' own starting values change, some 1e-15)."""
    fresh = NetworkSolver(_net(0.02, 30.0, regime=regime))
    want = fresh.solve(timeout=60.0)
    s = NetworkSolver(_net(0.02, 30.0, regime=regime))
    before = {k: copy.copy(v) for k, v in vars(s).items() if isinstance(v, bool | int | str)}
    count = 0

    def superseded() -> bool:
        nonlocal count
        count += 1
        return count > evaluations

    s._superseded = superseded
    with pytest.raises(_Superseded):
        s.solve(timeout=60.0)
    s._superseded = _never
    after = {k: v for k, v in vars(s).items() if k in before}
    changed = {k for k in before if before[k] != after[k]}
    assert changed <= {"_caught_count", "_eval_phase"}, changed
    got = s.solve(timeout=60.0)
    assert got["__x_solution__"] == pytest.approx(want["__x_solution__"], rel=1e-11, abs=1e-14)


@pytest.mark.parametrize(
    ("status", "used", "helps"),
    [("failed", 0.0, False), ("cut_short", 0.0, True), ("not_tried", 0.0, True)]
    # The usual solve ran to the limit, whatever outcome it reports; or it says
    # so itself, before the limit (a stage's share of the time).
    + [("failed", 9.0, True), ("failed", -1.0, True)],
)
def test_whether_more_time_can_help(
    monkeypatch: pytest.MonkeyPatch, status: str, used: float, helps: bool
) -> None:
    from gui.backend.messages import extract_solve_advice, more_time_may_help
    from gui.backend.schemas import NetworkGraphSchema

    s = NetworkSolver(_net(0.02, 30.0))
    s.other_starts = OtherStarts()
    _usual_solve_fails(monkeypatch, s)
    clock = time.time()
    monkeypatch.setattr(_other_starts, "_run", lambda job: Outcome(STARTS[job.start].name, status))
    retries = s._solve_flow_retries

    def takes(**kw: Any) -> dict:
        if used > 0.0:
            monkeypatch.setattr(_solver.time, "time", lambda: clock + used)
        outcome = "timeout" if used < 0.0 else "no_progress"
        return {**retries(**kw), "__outcome__": outcome}

    monkeypatch.setattr(s, "_solve_flow_retries", takes)
    r = s.solve(timeout=10.0)
    assert r["__more_time_may_help__"] is helps
    assert more_time_may_help(r) is helps
    empty = NetworkGraphSchema(nodes=[], edges=[])
    advice = " ".join(a["text"] for a in extract_solve_advice(r, None, empty))
    assert ("stopped the solve" in advice) is helps
    assert ("more time will not help" in advice) is not helps


def test_without_a_limit_the_gui_does_not_blame_it() -> None:
    from gui.backend.messages import extract_solve_advice
    from gui.backend.schemas import NetworkGraphSchema

    schema = NetworkGraphSchema(nodes=[], edges=[], solver_settings={"timeout": None})
    starts = [{"name": s.name, "status": "cut_short", "seconds": 20.0} for s in STARTS]
    r = {"__success__": False, "__other_starts__": starts, "__more_time_may_help__": True}
    advice = " ".join(a["text"] for a in extract_solve_advice(r, None, schema))
    assert "had 20 s each" in advice
    assert "limit stopped" not in advice


def test_a_start_that_reports_a_timeout_was_cut(monkeypatch: pytest.MonkeyPatch) -> None:
    job = _race()._job(2, 30.0)
    monkeypatch.setattr(NetworkSolver, "solve", lambda *_, **__: {"__outcome__": "timeout"})
    assert _other_starts._run(job).status == "cut_short"


def test_a_solve_without_other_starts_goes_by_its_outcome() -> None:
    from gui.backend.messages import more_time_may_help

    failed = {"__success__": False, "__converged__": False}
    assert more_time_may_help({**failed, "__outcome__": "timeout"})
    assert not more_time_may_help({**failed, "__outcome__": "no_progress"})
    assert not more_time_may_help({"__success__": True, "__outcome__": "timeout"})


def test_after_a_solution_that_does_not_hold_the_others_go_on(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The first solution had stopped them; its caller asks for the next."""
    monkeypatch.setattr(_other_starts, "_child", _first_two_solve)
    names = []
    with _race() as race:
        for outcome in race.outcomes():
            names.append((outcome.name, outcome.status))
            if outcome.x is not None:
                outcome.status = "failed"
    assert names[:2] == [(STARTS[0].name, "solved"), (STARTS[1].name, "solved")]
    assert [status for _, status in names[2:]] == ["failed", "failed"]


def test_a_usual_solve_ended_for_nothing_is_run_after_all(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Whatever a start reports, a network that solves today must solve."""
    s = NetworkSolver(_net(0.02, 30.0))
    s.other_starts = OtherStarts(4)
    monkeypatch.setattr(_other_starts, "HEAD_START", 0.0)
    monkeypatch.setattr(_other_starts, "_child", _first_two_solve)  # not of this network
    real = s._solve_flow_retries
    calls = 0

    def slow_once(**kw: Any) -> dict:
        nonlocal calls
        calls += 1
        while calls == 1:
            real(**kw)
        return real(**kw)

    monkeypatch.setattr(s, "_solve_flow_retries", slow_once)
    r = s.solve(timeout=60.0)
    assert calls == 2
    assert r["__success__"], r["__message__"]


@pytest.mark.parametrize("answer", [b"garbage", b""])
def test_an_answer_that_cannot_be_read_is_a_failed_start(
    monkeypatch: pytest.MonkeyPatch, answer: bytes
) -> None:
    monkeypatch.setattr(_other_starts, "_child", _garbles if answer else _first_dies)
    with _race() as race:
        found = [(o.status, o.message) for o in race.outcomes()]
    assert found[0] == ("failed", "its process crashed")
    assert found[1][0] == "solved"


def _garbles(conn: Any, job: Any) -> None:
    if job.start == 0:
        conn.send_bytes(b"garbage")
        time.sleep(5.0)
    conn.send(_solved(1) if job.start == 1 else _failed(job.start))


_UNGUARDED = """
import sys, pathlib, warnings
sys.path[:0] = [{tests!r}]
warnings.simplefilter("ignore")
with open({log!r}, "a") as f:
    f.write("run\\n")
from combaero.network import NetworkSolver, OtherStarts
from test_jet_impulse_static_1562 import _net
s = NetworkSolver(_net(0.02, 30.0))
s.other_starts = OtherStarts(4)
real = s._solve_flow_retries
s._solve_flow_retries = lambda **kw: (
    dict(__success__=False, __converged__=False, __message__="stalled")
    if kw["x0"] is None
    else real(**kw)
)
r = s.solve(timeout=60.0)
with open({log!r}, "a") as f:
    f.write("solved %s\\n" % r["__success__"])
"""


def test_a_script_without_a_guard_solves_once_and_is_told(tmp_path: Any) -> None:
    script, log = tmp_path / "script.py", tmp_path / "log"
    script.write_text(_UNGUARDED.format(tests=os.path.dirname(__file__), log=str(log)))
    done = subprocess.run(
        [sys.executable, str(script)], capture_output=True, text=True, timeout=120
    )
    lines = log.read_text().split("\n")
    assert lines.count("solved True") == 1
    assert "__main__" in done.stderr


@pytest.mark.parametrize("why", ["options", "child"])
def test_without_a_process_a_start_runs_in_turn(
    monkeypatch: pytest.MonkeyPatch, why: str, capfd: pytest.CaptureFixture[str]
) -> None:
    """Options that cannot be sent to a process; a script it cannot import."""
    s = NetworkSolver(_net(0.02, 30.0))
    s.other_starts = OtherStarts(4)
    _usual_solve_fails(monkeypatch, s)
    if why == "child":
        monkeypatch.setattr(_other_starts, "_child", _cannot_start)
        options = None
    else:
        options = {"note": lambda: None}
        monkeypatch.setattr(
            _other_starts, "_run", lambda job, run=_other_starts._run: run(_plain(job))
        )
    r = s.solve(timeout=60.0, options=options)
    assert r["__success__"], r["__message__"]
    assert "Traceback" not in capfd.readouterr().err
    assert mp.active_children() == []


def _plain(job: Any) -> Any:
    """The job without the option that only keeps it from being pickled."""
    return _other_starts._Job(
        job.start, job.network, job.settings, job.thermo_model, REQUEST, job.timeout
    )


def test_fewer_processes_leave_time_for_the_later_starts(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(_other_starts, "_child", _tells_its_time)
    with _race(2, 40.0) as race:
        times = [o.seconds for o in race.outcomes()]
    assert times[:2] == pytest.approx([20.0, 40.0 * 2 / 3], abs=1.0)
    # The later ones get what is left of the 40 s, all but the time it takes to
    # start a process: over 2 s on a busy CI machine.
    assert all(30.0 < t <= 40.0 for t in times[2:])


def _tells_its_time(conn: Any, job: Any) -> None:
    conn.send(Outcome(STARTS[job.start].name, "failed", job.timeout))


def test_an_error_in_a_start_is_not_the_callers(monkeypatch: pytest.MonkeyPatch) -> None:
    def broken(*_: Any) -> dict:
        raise AttributeError("no such thing")

    starts = tuple(_other_starts.Start(s.name, s.label, broken, s.share, s.applies) for s in STARTS)
    monkeypatch.setattr(_other_starts, "STARTS", starts)
    s = NetworkSolver(_net(0.02, 30.0))
    s.raise_internal_errors = False
    s.other_starts = OtherStarts()
    _usual_solve_fails(monkeypatch, s)
    r = s.solve(timeout=60.0)
    assert r["__message__"].startswith("stalled")
    s.raise_internal_errors = True
    with pytest.raises(AttributeError):
        s.solve(timeout=60.0)


def test_the_flow_ladder_from_a_start_that_cannot_be_evaluated(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """It read the last iterate of a solver that had made none yet."""
    g = _imposed()
    s = NetworkSolver(g)
    s.raise_internal_errors = False

    def refuse(*_: Any, **__: Any) -> Any:
        raise ValueError("not a gas state")

    monkeypatch.setattr(s, "_residuals", refuse)
    r = s.solve(timeout=5.0, init_strategy="homotopy", auto_retry=False)
    assert not r["__success__"]
    assert "not a gas state" in r["__message__"]


def _imposed() -> FlowNetwork:
    g = _net(0.02, 30.0)
    y = list(cb.species.dry_air_mass())
    g.add_node(MassFlowBoundary("inj", m_dot=1e-3, Tt=600.0, Y=y))
    g.add_element(LosslessConnectionElement("link", "inj", "ch"))
    return g


def test_a_start_keeps_to_its_time_as_a_whole(monkeypatch: pytest.MonkeyPatch) -> None:
    """Whatever least times its stages have: the flow ladder's last solve has
    the whole time again."""
    monkeypatch.setattr(NetworkSolver, "_residuals", _slow(NetworkSolver._residuals))
    for name in ("_residuals_and_jacobian",):
        monkeypatch.setattr(NetworkSolver, name, _slow(getattr(NetworkSolver, name)))
    job = Race(OtherStarts(), _imposed(), {}, REQUEST, 2.0)._job(1, 2.0)
    t0 = time.time()
    outcome = _other_starts._run(job)
    assert outcome.status == "cut_short"
    assert time.time() - t0 < 3.5


def _slow(f: Any) -> Any:
    def g(*a: Any, **k: Any) -> Any:
        time.sleep(0.4)
        return f(*a, **k)

    return g


def test_the_solve_without_walls_is_ended_too(monkeypatch: pytest.MonkeyPatch) -> None:
    s = NetworkSolver(_net(0.02, 30.0))
    s._build_x0()
    s._superseded = lambda: True
    with pytest.raises(_Superseded):
        s._wall_free_seed("hybr", 10.0, True)
    assert s.network.thermal_coupling_enabled


_PARENT = """
import os, signal, sys, time
sys.path[:0] = [{tests!r}]
from combaero.network import _other_starts
import test_other_starts as t
if __name__ == "__main__":
    _other_starts._run = None
    _other_starts._child = t._reports_and_never_ends
    _other_starts.HEAD_START = 0.0
    with t._race(2, 100.0):
        time.sleep(30.0)
"""


def _reports_and_never_ends(conn: Any, job: Any) -> None:
    print(os.getpid(), flush=True)
    _other_starts.threading.Thread(target=_other_starts._end_with_parent, daemon=True).start()
    time.sleep(100.0)


@pytest.mark.skipif(sys.platform == "win32", reason="signals")
def test_the_processes_end_with_a_killed_parent(tmp_path: Any) -> None:
    script = tmp_path / "parent.py"
    script.write_text(_PARENT.format(tests=os.path.dirname(__file__)))
    parent = subprocess.Popen([sys.executable, str(script)], stdout=subprocess.PIPE, text=True)
    assert parent.stdout is not None
    children = [int(parent.stdout.readline()) for _ in range(2)]
    parent.kill()
    parent.wait()
    deadline = time.time() + 10.0

    def alive(pid: int) -> bool:
        try:
            os.kill(pid, 0)
        except ProcessLookupError:
            return False
        return True

    while any(map(alive, children)) and time.time() < deadline:
        time.sleep(0.1)
    assert not any(map(alive, children))


def test_the_constants_stay_where_they_were_measured() -> None:
    """The scans are in _other_starts.py: outside these ranges the wait or the
    needless processes grow, or a start has no time for its own fallbacks."""
    assert 1.0 <= _other_starts.HEAD_START <= 4.0
    assert 5.0 <= _other_starts.MIN_BUDGET <= 10.0
    assert _other_starts.BUDGET_WITHOUT_TIMEOUT >= 11.0
    assert [s.name for s in STARTS] == [
        "newton_homotopy",
        "flow_ramp",
        "plain_guess",
        "boundary_ramp",
    ]
