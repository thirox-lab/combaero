"""Other starts for a network whose usual solve fails.

A root finder that stalls from one start often converges from another. Each
start here solves its own copy of the network with its own solver, so none
sees what another left behind, and it can run in a process of its own. What it
hands back is the solution vector alone; the caller's solver then solves its
own network from there, with every check.

The order of ``STARTS`` is the order of preference: the first start in the
list that solves is the one used, not the fastest, so that a network with more
than one solution gives the same one every time. (None had two of the 76 stress
networks below that several starts solved.)
"""

from __future__ import annotations

import os
import pickle
import threading
import time
import warnings
from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass, field
from multiprocessing import connection, current_process, get_context, parent_process
from typing import TYPE_CHECKING, Any

import numpy as np

import combaero as cb

if TYPE_CHECKING:
    from .graph import FlowNetwork
    from .solver import NetworkSolver


@dataclass(frozen=True)
class OtherStarts:
    """``NetworkSolver.other_starts``: try other starts when a solve fails.

    ``processes``: how many run at the same time, each in a process of its
    own. With 1 they run one after the other in this process. More need a
    script guarded by ``if __name__ == "__main__":``, as any use of
    ``multiprocessing`` does."""

    processes: int = 1


@dataclass(frozen=True)
class Request:
    """The solve() call a start repeats."""

    method: str
    options: dict[str, Any] | None
    use_jac: bool


@dataclass(frozen=True)
class Start:
    name: str
    #: How it reads in "solved from another start: ...".
    label: str
    run: Callable[[NetworkSolver, float | None, Request], dict[str, Any]]
    #: The part of the time left it may take when the starts run in turn.
    share: float
    #: Has the network what this start works on?
    applies: Callable[[FlowNetwork], bool] = lambda _: True


def _newton_homotopy(s: NetworkSolver, timeout: float | None, q: Request) -> dict[str, Any]:
    s.homotopy_budget = None
    return s._newton_homotopy_retry({}, q.method, timeout, q.options, q.use_jac, time.time())


def _flow_ramp(s: NetworkSolver, timeout: float | None, q: Request) -> dict[str, Any]:
    return s.solve(q.method, timeout, q.options, q.use_jac, init_strategy="homotopy")


def _has_imposed_flow(network: FlowNetwork) -> bool:
    from .components import FuelBoundary, MassFlowBoundary

    return any(
        isinstance(n, MassFlowBoundary) and not isinstance(n, FuelBoundary)
        for n in network.nodes.values()
    )


def _plain_guess(s: NetworkSolver, timeout: float | None, q: Request) -> dict[str, Any]:
    s.resistance_seed = False
    return s.solve(q.method, timeout, q.options, q.use_jac)


def _boundary_ramp(s: NetworkSolver, timeout: float | None, q: Request) -> dict[str, Any]:
    return s._bc_ramp_retry({}, q.method, timeout, q.options, q.use_jac, time.time())


# The choice comes from 2120 cold solves of random stress networks, both
# regimes. Of the 333 that failed, 197 were tried from each start alone, with
# 20 s: the Newton homotopy solved 74, the boundary ramp 73, the flow ramp 70
# and the plain guess 13, together 110. Two more starts, a 0.3 % change of the
# boundaries and an outlet-referenced warm start, added one each and were left
# out. Where several solved a network (76) they had the same solution.
# The order and the shares are for the starts in turn. All 24 orders with
# shares of 0.2, 0.35 and 0.5 were played through for limits of 20, 30, 60 and
# 120 s; the networks solved, summed over the limits, go from 327 to 376. This
# order has the 376, and 371 or more whatever its shares.
STARTS: tuple[Start, ...] = (
    Start("newton_homotopy", "the residuals released step by step", _newton_homotopy, 0.2),
    Start(
        "flow_ramp",
        "the imposed flows raised step by step",
        _flow_ramp,
        0.35,
        applies=_has_imposed_flow,
    ),
    Start("plain_guess", "a plain first guess of the flows", _plain_guess, 0.2),
    Start("boundary_ramp", "every boundary condition raised step by step", _boundary_ramp, 1.0),
)

#: The least time [s] a start gets, if that much is left: a solve runs its LM
#: fallback only with more than 2 s left, and rescues that take 1.4 s failed
#: under a cap of 3 s for want of it.
MIN_BUDGET = 6.0
#: Each start's time [s] where the caller sets no limit: 90 % of the solutions
#: above took under 11 s.
BUDGET_WITHOUT_TIMEOUT = 20.0
#: With processes: how long [s] the usual solve runs alone. The usual solves
#: that succeed but launch the starts for nothing (of 1787), and the mean wait
#: for the 110 solutions that only another start finds: 0.5 s: 26 %, 6.6 s;
#: 1 s: 14 %, 7.0 s; 2 s: 7 %, 7.7 s; 3 s: 4 %, 8.3 s; 4 s: 3 %, 8.8 s;
#: 8 s: 1 %, 10.6 s. From 1 to 4 s neither moves much.
HEAD_START = 2.0
#: What a process may take beyond its own limit before it counts as stuck [s].
_GRACE = 5.0


@dataclass(frozen=True)
class _Job:
    start: int
    network: bytes
    settings: dict[str, Any]
    thermo_model: str
    request: Request
    timeout: float


@dataclass
class Outcome:
    """What a start came to: ``solved``, ``failed`` (it gave up by itself),
    ``cut_short`` (its time ran out) or ``not_tried``."""

    name: str
    status: str = "not_tried"
    seconds: float = 0.0
    names: list[str] = field(default_factory=list, repr=False)
    x: np.ndarray | None = field(default=None, repr=False)
    message: str = ""


def _run(job: _Job) -> Outcome:
    from .solver import NetworkSolver, SolveOutcome, _Superseded

    start = STARTS[job.start]
    t0 = time.time()
    message = ""
    r: dict[str, Any] = {}
    solver = NetworkSolver(pickle.loads(job.network))
    for key, value in job.settings.items():
        setattr(solver, key, value)
    # Its limit as a whole: some stages of a solve have a least time of their
    # own, or the whole time again.
    solver._superseded = lambda: time.time() - t0 > job.timeout
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = start.run(solver, job.timeout, job.request)
    except _Superseded:
        message = "its time ran out"
    except Exception as exc:  # noqa: BLE001 -- the usual solve's failure is the one to report
        if solver._strict():
            raise
        message = f"{type(exc).__name__}: {str(exc)[:200]}"
    took = time.time() - t0
    if r.get("__success__", False) and r.get("__x_solution__") is not None:
        x = np.asarray(r["__x_solution__"], dtype=float)
        return Outcome(start.name, "solved", took, list(solver.unknown_names), x)
    # Within its last 2 s a solve leaves out its own fallbacks (MIN_BUDGET),
    # and one that shares its time among stages is cut before its limit.
    late = took > job.timeout - 2.0 or r.get("__outcome__") == SolveOutcome.TIMEOUT
    status = "cut_short" if late else "failed"
    return Outcome(start.name, status, took, message=message or str(r.get("__message__", "")))


def _end_with_parent() -> None:
    parent = parent_process()
    if parent is not None:
        connection.wait([parent.sentinel])
        os._exit(1)


def _child(conn: connection.Connection, job: _Job) -> None:
    threading.Thread(target=_end_with_parent, daemon=True).start()
    if cb.thermo_model() != job.thermo_model:
        cb.set_thermo_model(job.thermo_model)
    conn.send(_run(job))
    conn.close()


class Race:
    """The other starts of one solve, as a context manager.

    With one process they run in turn when asked for. With more, a thread
    launches them when the usual solve has failed, or ``HEAD_START`` after it
    began, and stops them all once one has solved or the context ends;
    ``solved`` tells the usual solve that it need not go on. Where a process
    cannot be had, its start runs in turn after all."""

    def __init__(
        self,
        spec: OtherStarts,
        network: FlowNetwork,
        settings: dict[str, Any],
        request: Request,
        timeout: float | None,
    ) -> None:
        self._processes = spec.processes
        self._settings = settings
        self._request = request
        self._t_end = None if timeout is None else time.time() + timeout
        #: Why there are no starts, if there are none.
        self.unavailable = ""
        self._starts = [i for i, start in enumerate(STARTS) if start.applies(network)]
        try:
            # Now, before the usual solve writes to it.
            self._network = pickle.dumps(network)
        except Exception as exc:  # noqa: BLE001 -- anything a user's network holds
            self.unavailable = f"the network cannot be copied ({type(exc).__name__}: {exc})"
            self._starts = []
        #: What each start came to; the ones not in it have still to run.
        self._done: dict[int, Outcome] = {}
        #: Set when the usual solve has ended: go now, or not at all.
        self._go = threading.Event()
        self._stop = threading.Event()
        self._solved = threading.Event()
        self._thread: threading.Thread | None = None

    def __enter__(self) -> Race:
        if self._processes > 1 and getattr(current_process(), "_inheriting", False):
            # A process of ours, still importing the script that asked for it.
            raise RuntimeError(
                "OtherStarts(processes > 1) needs the script's own code under "
                '`if __name__ == "__main__":`. Without it every process runs the '
                "script again; the starts run one after the other instead."
            )
        if self._processes > 1 and self._starts:
            self._thread = threading.Thread(target=self._race_after_head_start, daemon=True)
            self._thread.start()
        return self

    def __exit__(self, *_: object) -> None:
        self._stop.set()
        self._go.set()
        if self._thread is not None:
            self._thread.join()

    @property
    def solved(self) -> bool:
        """Has the start to use been found while the usual solve still ran?"""
        return self._solved.is_set()

    def outcomes(self) -> Iterator[Outcome]:
        """Each start's outcome in the order of ``STARTS``; waits for it. Asked
        for the next one after a solution, it goes on with the starts that the
        solution had stopped."""
        if self._thread is not None:
            self._go.set()
            self._thread.join()
        for i in self._starts:
            if i not in self._done and self._processes > 1:
                self._race()
            if i not in self._done:
                self._done[i] = self._in_turn(i)
            yield self._done[i]

    def _left(self) -> float:
        return BUDGET_WITHOUT_TIMEOUT if self._t_end is None else self._t_end - time.time()

    def _in_turn(self, i: int) -> Outcome:
        left = self._left()
        if left < 1.0:
            return Outcome(STARTS[i].name)
        if self._t_end is not None:
            left = min(max(STARTS[i].share * left, MIN_BUDGET), left)
        return _run(self._job(i, left))

    def _job(self, i: int, timeout: float) -> _Job:
        return _Job(i, self._network, self._settings, cb.thermo_model(), self._request, timeout)

    def _race_after_head_start(self) -> None:
        self._go.wait(HEAD_START)
        self._race()

    def _race(self) -> None:
        """Run the starts still to run at the same time, until the first of
        them in the list that can solve has."""
        context = get_context("spawn")
        waiting = [i for i in self._starts if i not in self._done]
        entered = set(waiting)
        running: dict[connection.Connection, tuple[int, Any, float]] = {}
        try:
            while not self._stop.is_set():
                while waiting and len(running) < self._processes and self._left() >= 1.0:
                    timeout = self._left()
                    if self._t_end is not None:
                        # Fewer processes than starts: time for the later ones.
                        fair = timeout * self._processes / len(waiting)
                        timeout = min(max(fair, MIN_BUDGET), timeout)
                    i = waiting.pop(0)
                    mine, theirs = context.Pipe(duplex=False)
                    process = context.Process(
                        target=_child, args=(theirs, self._job(i, timeout)), daemon=True
                    )
                    try:
                        process.start()
                    except Exception:  # noqa: BLE001 -- options that cannot be
                        # pickled, or a process that may have none: in turn.
                        self._processes = 1
                        mine.close()
                        return
                    finally:
                        theirs.close()
                    running[mine] = (i, process, time.time() + timeout + _GRACE)
                if not running:
                    return
                ready = connection.wait(list(running), timeout=0.1)
                for conn, (i, process, until) in list(running.items()):
                    if conn in ready:
                        try:
                            self._done[i] = conn.recv()
                        except Exception:  # noqa: BLE001 -- nothing, or nothing readable
                            process.join(1.0)
                            if process.exitcode == 1:
                                # Python ended it, before it got to the start:
                                # a script without a __main__ guard, or read
                                # from stdin.
                                self._processes = 1
                                return
                            self._done[i] = Outcome(
                                STARTS[i].name, "failed", message="its process crashed"
                            )
                    elif time.time() < until:
                        continue
                    else:
                        self._done[i] = Outcome(
                            STARTS[i].name, "cut_short", message="its process did not end"
                        )
                    del running[conn]
                    _end(conn, process)
                still = {*waiting, *(i for i, _, _ in running.values())}
                solved = [i for i in entered & set(self._done) if self._done[i].x is not None]
                if solved and not any(i < min(solved) for i in still):
                    self._solved.set()
                    return
        finally:
            for conn, (_, process, _) in running.items():
                _end(conn, process)


def _end(conn: connection.Connection, process: Any) -> None:
    process.terminate()
    process.join()
    conn.close()


def summary(outcomes: Sequence[Outcome]) -> list[dict[str, Any]]:
    """``__other_starts__``: one record per start, in order."""
    return [{"name": o.name, "status": o.status, "seconds": round(o.seconds, 2)} for o in outcomes]


def label(name: str) -> str:
    return next(s.label for s in STARTS if s.name == name)


__all__ = ["STARTS", "OtherStarts", "Outcome", "Race", "Start", "label", "summary"]
