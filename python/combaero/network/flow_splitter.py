"""Flow splitter: one inlet to N outlets in given fractions (#903).

A rig divides one supply into metered fractions. ``FlowSplitter`` is that
division as one configuration, a mass-flow controller per outlet: outlet i
carries f_i of the splitter's throughput, with sum f_i = 1. One outlet may be
declared the remainder (``None``), 1 - sum of the others, so the sum cannot
drift; a set that does not sum to 1 is refused, never renormalised.

``FlowSplitter`` is the configuration, not a network element. It adds one
``SplitterOutletElement`` per outlet, each a two-port from the inlet node to
its outlet node, so the solver sees nothing new::

    inlet --{id}__{o1}--> o1      m_1 = f_1 M     (valve: dPt free)
          --{id}__{o2}--> o2      m_2 = f_2 M     (valve: dPt free)
          --{id}__{oN}--> oN      Pt_oN = Pt_in   (the reference: open)

with M = sum_j m_j. Each metered outlet's row is linear in the flows and
holds no pressure, so its total-pressure drop is free: the drop its valve
would have to take, reported with the effective area that meters it. Of N
fractions only N - 1 are independent, so one outlet, the **reference**, has
no valve. It has to be the path that needs the most pressure: a metered
outlet needing more than the reference gets would need a pump, a root the
second-law check refuses.

**The reference is found, not picked** (``auto_reference``, default True).
The user's ``reference``, else the remainder, else a first guess (the path
with the largest seed resistance at its fraction) is where the search begins;
``solve_with_reference_swaps`` finds the one that holds:

* a cold solve starts with the outlet that needs the most pressure in its own
  start guess, which costs next to nothing;
* where a root is refused because a metered outlet would need a pump, the
  reference moves to the outlet that needs the most pressure at that root. Of
  splitters behind one another the last moves first: its inlet pressure
  decides the others';
* where the solve stalls, the other outlets are tried;
* a reference that leaves a part of the network without a pressure, as a
  metered outlet into a mass-flow sink does, comes after one that does not.

An outer loop around the smooth Newton problem. The swaps are reported
(``__reference_swaps__``, the message, each outlet's ``reference_swaps``).
With no feasible reference, or ``auto_reference=False``, the refusal stands
and names the outlet to make the reference.

Each outlet carries the inlet's Tt and composition; Pt follows each outlet's
own path.
"""

from __future__ import annotations

import math
import time
import warnings
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

from .components import (
    SPLITTER_FRACTION_SUM_TOL,
    NetworkNode,
    PressureBoundary,
    SplitterOutletElement,
    _is_closed_restriction,
    delivery_Pt,
)

if TYPE_CHECKING:
    from .graph import FlowNetwork
    from .solver import NetworkSolver

#: Density [kg/m^3], pressure [Pa] and flow [kg/s] the first reference guess
#: evaluates the outlet paths' seed resistances at. Only their ORDER is used,
#: and a guess only: a wrong one costs one swap.
_GUESS_RHO, _GUESS_P, _GUESS_MDOT = 1.2, 1.0e5, 0.1

#: The per-outlet diagnostics ``summarize`` collects, when present.
_OUTLET_KEYS = (
    "m_dot",
    "fraction",
    "fraction_achieved",
    "is_reference",
    "Pt_in",
    "Pt_out",
    "valve_dPt",
    "valve_CdA",
    "valve_Cd",
    "valve_zeta",
    "valve_choked",
    "valve_needs_pump",
)


@dataclass
class FlowSplitter:
    """One inlet node split to N outlet nodes in given mass-flow fractions.

    Parameters
    ----------
    id : str
        The splitter's id; its outlet elements are ``{id}__{outlet node}``.
    inlet : str
        The node the splitter draws from (a plenum, or a mass-flow or
        pressure boundary supplying it). It must be in the network.
    outlets : dict[str, float | None]
        Outlet node id -> fraction of the throughput, each in (0, 1). At most
        one ``None``: the remainder, 1 - the sum of the others. Without a
        remainder the fractions must sum to 1 within
        ``SPLITTER_FRACTION_SUM_TOL``; they are never renormalised.
    reference : str or None
        The outlet node whose valve is open (``Pt_out = Pt_in``) to start
        from. Default: the remainder, else the first guess (``add_to``).
        With ``auto_reference`` the solve moves it when it is infeasible.
    areas : dict[str, float] or None
        Valve reference areas [m^2] per outlet node, for the reported
        ``valve_Cd`` and ``valve_zeta``. Outlets without one report the
        effective area ``valve_CdA`` only.
    auto_reference : bool
        Move the reference to the outlet needing the most pressure when a
        solve is refused for a pump at a metered outlet (default True).
        False keeps the reference as given, and such a solve is refused.
    """

    id: str
    inlet: str
    outlets: dict[str, float | None]
    reference: str | None = None
    areas: dict[str, float] | None = None
    auto_reference: bool = True

    def __post_init__(self) -> None:
        where = f"FlowSplitter {self.id!r}"
        self.outlets = dict(self.outlets)
        if len(self.outlets) < 2:
            raise ValueError(f"{where}: needs at least two outlets, got {len(self.outlets)}")
        if self.inlet in self.outlets:
            raise ValueError(f"{where}: the inlet {self.inlet!r} is also an outlet")
        rest = [o for o, f in self.outlets.items() if f is None]
        if len(rest) > 1:
            raise ValueError(f"{where}: at most one remainder outlet (None), got {rest}")
        for o, f in self.outlets.items():
            if f is None:
                continue
            if not (isinstance(f, int | float) and math.isfinite(f) and 0.0 < f < 1.0):
                raise ValueError(
                    f"{where}: outlet {o!r} fraction must be in (0, 1), got {f!r}. An "
                    "outlet that carries nothing is no outlet: remove it."
                )
        given = math.fsum(float(f) for f in self.outlets.values() if f is not None)
        if rest:
            left = 1.0 - given
            if not left > SPLITTER_FRACTION_SUM_TOL:
                raise ValueError(
                    f"{where}: the given fractions sum to {given!r}, leaving the "
                    f"remainder {rest[0]!r} nothing; they are not renormalised."
                )
        elif not abs(given - 1.0) <= SPLITTER_FRACTION_SUM_TOL:
            raise ValueError(
                f"{where}: the fractions sum to {given!r}, not 1 (tolerance "
                f"{SPLITTER_FRACTION_SUM_TOL:g}); they are not renormalised. Declare "
                "one outlet the remainder (None) to take what the others leave."
            )
        if self.reference is None:
            # Without a remainder the first guess is made in add_to, which
            # sees the paths.
            self.reference = rest[0] if rest else None
        elif self.reference not in self.outlets:
            raise ValueError(f"{where}: reference {self.reference!r} is not one of its outlets")
        self.areas = dict(self.areas or {})
        for o, a in self.areas.items():
            if o not in self.outlets:
                raise ValueError(f"{where}: area given for {o!r}, which is not an outlet")
            if not (math.isfinite(a) and a > 0.0):
                raise ValueError(f"{where}: outlet {o!r} area must be positive, got {a!r}")

    @property
    def fractions(self) -> dict[str, float]:
        """Outlet node -> its fraction, the remainder resolved."""
        given = math.fsum(float(f) for f in self.outlets.values() if f is not None)
        return {o: (1.0 - given if f is None else float(f)) for o, f in self.outlets.items()}

    def element_id(self, outlet: str) -> str:
        """The id of the element feeding ``outlet``."""
        return f"{self.id}__{outlet}"

    def first_guess(self, net: FlowNetwork) -> str:
        """The outlet to start from when none is given and there is no
        remainder: the one whose path needs the most pressure by its seed
        resistance K at its fraction, K f^2 (each outlet node feeding one
        element, the sinks at one pressure). Else the first outlet."""
        first = next(iter(self.outlets))
        need: dict[str, float] = {}
        sinks: set[float] = set()
        for o, f in self.fractions.items():
            downs = net.get_downstream_elements(o) if o in net.nodes else []
            if len(downs) != 1:
                return first
            try:
                k = downs[0]._seed_resistance(_GUESS_RHO, _GUESS_P, _GUESS_MDOT)
            except (ValueError, RuntimeError, TypeError, AttributeError):
                return first
            if k is None or not math.isfinite(k):
                return first
            sink: NetworkNode | None = net.nodes.get(downs[0].to_node)
            if isinstance(sink, PressureBoundary):
                sinks.add(float(sink.Pt))
            need[o] = float(k) * f * f
        if len(sinks) > 1:
            return first
        return max(need, key=lambda o: need[o])

    def add_to(self, net: FlowNetwork) -> list[SplitterOutletElement]:
        """Add the outlet elements to ``net`` (its inlet and outlet nodes must
        be in it already) and return them. Without a given reference or a
        remainder, the start is ``first_guess``."""
        if self.reference is None:
            self.reference = self.first_guess(net)
        ids = [self.element_id(o) for o in self.outlets]
        elements = [
            SplitterOutletElement(
                self.element_id(o),
                from_node=self.inlet,
                to_node=o,
                fraction=f,
                outlets=ids,
                reference=(o == self.reference),
                area=self.areas.get(o) if self.areas else None,
                splitter=self.id,
                auto_reference=self.auto_reference,
            )
            for o, f in self.fractions.items()
        ]
        for e in elements:
            net.add_element(e)
        return elements

    def summarize(self, element_diag: dict[str, dict[str, Any]]) -> dict[str, Any]:
        """The splitter's result from a solve's ``__element_diag__``: the
        throughput, the reference the solve ended with (``reference``; the
        one it started from is ``reference_start``), and per outlet node its
        flow, fraction set and reached, and the valve's drop and metering."""
        outlets: dict[str, dict[str, Any]] = {}
        for o in self.outlets:
            d = element_diag.get(self.element_id(o), {})
            outlets[o] = {k: d[k] for k in _OUTLET_KEYS if k in d}
        m_in = math.fsum(float(v.get("m_dot", 0.0)) for v in outlets.values())
        used = [o for o, v in outlets.items() if v.get("is_reference")]
        return {
            "m_dot": m_in,
            "reference": used[0] if len(used) == 1 else self.reference,
            "reference_start": self.reference,
            "needs_pump": sorted(o for o, v in outlets.items() if v.get("valve_needs_pump")),
            "outlets": outlets,
        }


# ---------------------------------------------------------------------------
# The reference, found by the solve (#903)
# ---------------------------------------------------------------------------


def auto_reference_groups(net: FlowNetwork) -> dict[str, list[SplitterOutletElement]]:
    """{splitter id: its outlet elements} for the splitters whose reference
    the solve may move (``auto_reference``)."""
    groups: dict[str, list[SplitterOutletElement]] = {}
    for e in net.elements.values():
        if isinstance(e, SplitterOutletElement) and e.auto_reference:
            groups.setdefault(e.splitter, []).append(e)
    return groups


Groups = dict[str, list[SplitterOutletElement]]
#: One reference outlet element per automatic splitter: {splitter id: element id}.
References = dict[str, str]


def _splitters_behind(net: FlowNetwork, groups: Groups) -> dict[str, set[str]]:
    """{splitter id: the splitters of ``groups`` its outlets lead to}, along
    the elements' own directions."""
    behind: dict[str, set[str]] = {}
    for sid, group in groups.items():
        seen = {e.to_node for e in group}
        todo = list(seen)
        while todo:
            for e in net.get_downstream_elements(todo.pop()):
                new = set(e.all_sink_nodes()) - seen
                seen |= new
                todo += new
        behind[sid] = {other for other, g in groups.items() if g[0].from_node in seen}
    return behind


def _floating_parts(net: FlowNetwork, groups: Groups, refs: References) -> list[set[str]]:
    """The parts of the network whose pressure nothing sets, as sets of nodes,
    with the outlets ``refs`` of ``groups`` open.

    A metering valve passes a flow and no pressure, a closed element neither.
    They cut the network into parts. One without a pressure boundary, behind
    which only flows are given, mostly has no pressure of its own and the
    references no solution. Mostly: a loop with a compressor sets one by its
    flow, and given flows can agree. So this orders the search, no more."""
    auto = {e.id for g in groups.values() for e in g}
    next_to: dict[str, set[str]] = {nid: set() for nid in net.nodes}
    for e in net.elements.values():
        if isinstance(e, SplitterOutletElement):
            cut = e.id not in refs.values() if e.id in auto else not e.reference
        else:
            cut = _is_closed_restriction(e)
        if not cut:
            ends = {*e.all_source_nodes(), *e.all_sink_nodes()}
            for n in ends:
                next_to[n] |= ends
    floating: list[set[str]] = []
    left = set(net.nodes)
    while left:
        todo = [left.pop()]
        part = set(todo)
        while todo:
            new = next_to[todo.pop()] - part
            part |= new
            todo += new
        left -= part
        if not any(isinstance(net.nodes[n], PressureBoundary) for n in part):
            floating.append(part)
    return floating


def _nearest_without_floating_parts(
    net: FlowNetwork, groups: Groups, refs: References, tried: list[References]
) -> References | None:
    """``refs`` or the set nearest to it that leaves no part of the network
    floating and is not one of ``tried``: each step opens a valve at the edge
    of such a part. None where there is no such set."""
    # An open valve joins two parts, and each splitter has one.
    if len(_floating_parts(net, groups, {})) > len(groups):
        return None
    queue = [refs]
    seen = {tuple(refs.values())}
    for at in queue:  # grows: breadth first
        floating = _floating_parts(net, groups, at)
        if not floating and at not in tried:
            return at
        for sid, g in groups.items():
            for e in g:
                step = {**at, sid: e.id}
                if tuple(step.values()) not in seen and any(
                    (e.from_node in part) != (e.to_node in part) for part in floating
                ):
                    seen.add(tuple(step.values()))
                    queue.append(step)
    return None


def _pumping(
    group: list[SplitterOutletElement], sol: dict[str, Any], at_root: bool = True
) -> list[str]:
    """The group's metered outlets whose stream would have to gain total
    pressure: at a root, those the second-law check refused; at the best
    iterate of a solve that did not converge (a wrong reference can stall a
    cold start before it reaches the refused root), every one flowing
    against its drop there."""
    failed = set(sol.get("__second_law_failures__") or [])
    out = []
    for e in group:
        if e.reference or (at_root and e.id not in failed):
            continue
        m = float(sol.get(f"{e.id}.m_dot", 0.0))
        drop = float(sol.get(f"{e.from_node}.Pt", 0.0)) - float(
            delivery_Pt(sol, e.id, e.to_node, 0.0)
        )
        if m * drop < 0.0:  # flow against the drop: a pump
            out.append(e.id)
    return out


def _references(groups: Groups) -> References:
    return {sid: next(e.id for e in g if e.reference) for sid, g in groups.items()}


def _set_references(groups: Groups, refs: References) -> None:
    for sid, g in groups.items():
        for e in g:
            e.reference = e.id == refs[sid]


def _attempt(solver: NetworkSolver, kw: dict[str, Any]) -> tuple[dict[str, Any], list[Any]]:
    """One solve, its warnings held back: only the attempt returned speaks."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        sol = solver.solve(**kw)
    return sol, list(caught)


def _need(Pt: dict[str, float], m_dot: float) -> dict[str, float]:
    """What each outlet asks of an open valve, largest for the one that has to
    be open: its total pressure, or with the flow ``m_dot`` running back into
    the inlet the lowest one's, against which every other can throttle."""
    return Pt if m_dot >= 0.0 else {eid: -p for eid, p in Pt.items()}


def _toward_the_neediest(
    now: References, need: dict[str, dict[str, float]], behind: dict[str, set[str]]
) -> References:
    """``now`` with each splitter of ``need`` ({splitter: {outlet element:
    the pressure it needs}}) on its neediest outlet. One with another of them
    behind it waits: with a wrong reference behind it its own inlet asks for
    too little, and a reference that is right would be left (#1689)."""
    return {
        **now,
        **{
            sid: max(p, key=lambda k: p[k])
            for sid, p in need.items()
            if not any(b in need and sid not in behind[b] for b in behind[sid])
        },
    }


def _from_the_guess(
    solver: NetworkSolver, groups: Groups, refs: References, behind: dict[str, set[str]]
) -> References:
    """The references the cold start's guess asks for, from ``refs`` on
    (#1692). The guess holds the splits, so the pressure it has at each outlet
    is what the path behind it needs; it costs a few small linear solves where
    a wrong reference costs a solve. Splitters the guess does not cover keep
    theirs. Leaves the network with some other references."""
    from .second_law import SIGMA_TOL

    seen = [refs]
    while True:
        _set_references(groups, refs)
        Pt, m_dot = solver._seed_state()
        need: dict[str, dict[str, float]] = {}
        for sid, g in groups.items():
            if g[0].from_node not in Pt:
                continue
            path = _need({e.id: Pt[e.to_node] for e in g}, sum(m_dot[e.id] for e in g))
            # Equal paths differ by rounding: the second law's margin for a pump.
            if max(path.values()) - path[refs[sid]] > SIGMA_TOL * Pt[g[0].from_node]:
                need[sid] = path
        asked = _toward_the_neediest(refs, need, behind)
        if asked in seen or _floating_parts(solver.network, groups, asked):
            return refs
        seen.append(asked)
        refs = asked


def _after_a_refusal(
    sol: dict[str, Any], groups: Groups, refs: References, behind: dict[str, set[str]]
) -> list[References]:
    """The references a refused root or a stalled iterate asks for; none where
    it was refused for something else, or shows no pump. Two where a splitter
    runs back there: the next root may have it forwards again."""
    converged = bool(sol.get("__converged__", False))
    pumps = {sid: _pumping(g, sol, at_root=converged) for sid, g in groups.items()}
    failed = set(sol.get("__second_law_failures__") or []) if converged else set()
    # A merge chamber a pump feeds is refused with it: its volume takes the
    # stream at the splitter's inlet, below the pressure it enters at.
    pumping = {eid for p in pumps.values() for eid in p}
    fed = {e.to_node for g in groups.values() for e in g if e.id in pumping}
    if not pumping or failed - pumping - fed:
        return []
    Pt = {
        sid: {e.id: float(delivery_Pt(sol, e.id, e.to_node, -math.inf)) for e in g}
        for sid, g in groups.items()
        if pumps[sid]
    }
    as_it_runs = {
        sid: _need(p, sum(float(sol[f"{e.id}.m_dot"]) for e in groups[sid]))
        for sid, p in Pt.items()
    }
    asked = _toward_the_neediest(refs, as_it_runs, behind)
    forwards = _toward_the_neediest(refs, Pt, behind)
    return [asked] if forwards == asked else [asked, forwards]


#: The solver's settings that spend a failed solve's time on other ways to the
#: solution, and their value without: no set of references gets them before
#: each had a plain solve.
_RESCUES = {"other_starts": None, "homotopy_retry": False, "bc_ramp_retry": False}


class _Search:
    """The solves of ``solve_with_reference_swaps``: which sets of references
    were tried, with what result, and the time left."""

    def __init__(
        self, solver: NetworkSolver, kw: dict[str, Any], groups: Groups, given: References
    ) -> None:
        self.solver, self.kw, self.groups, self.given = solver, kw, groups, given
        self.t0 = time.time()
        self.tried: list[References] = []
        #: Of the sets the network let itself be solved with.
        self.results: list[tuple[References, dict[str, Any], list[Any]]] = []

    def seconds(self) -> float:
        return time.time() - self.t0

    def out_of_time(self) -> bool:
        limit = self.kw.get("timeout")
        return bool(self.results) and limit is not None and self.seconds() >= limit

    def solve(self, refs: References, x0: Any = None) -> dict[str, Any] | None:
        """One solve with ``refs``, from ``x0``, else as the caller asked. None
        for a set the network itself refuses (two open valves can close a loop
        without a loss); the references given raise, as without a search."""
        _set_references(self.groups, refs)
        limit = self.kw.get("timeout")
        left = None if limit is None else max(limit - self.seconds(), 0.0)
        self.tried.append(refs)
        try:
            start = self.kw.get("x0") if x0 is None else x0
            sol, caught = _attempt(self.solver, {**self.kw, "timeout": left, "x0": start})
        except ValueError:
            if refs == self.given:
                raise
            return None
        self.results.append((refs, sol, caught))
        return sol


def solve_with_reference_swaps(solver: NetworkSolver, kw: dict[str, Any]) -> dict[str, Any]:
    """Solve, moving each auto-reference splitter's reference until no
    metered outlet needs a pump (``NetworkSolver.solve`` calls this when the
    network holds such a splitter).

    An outer loop around the smooth problem, never a switch inside Newton: a
    walk through sets of references, one per splitter, each solved once, cold
    or from the ``x0`` given. It starts from the references given; a cold solve
    first from those its start guess asks for. Each solve without success names
    the next set:

    * a root refused only for pumps at metered outlets, or a stalled iterate
      that shows them: each such splitter moves to the outlet that needs the
      most total pressure there, one behind another first;
    * a stall of the references given, or a set the network itself refuses: the
      other outlets of each splitter that were not tried yet, in turn.

    A set that leaves a part of the network without a pressure
    (``_floating_parts``) comes after the nearest one that does not, and only
    where it was given or a refused root asks for it. When every set has
    failed, the solver's rescues (``other_starts`` and the single retries) get
    the first set and the one given; last, the sets named by a refused root are
    solved from that root, where a solve can creep for a minute and rarely is
    the one that helps.

    A solve that succeeds is returned with the swaps reported. Otherwise it is
    the solve with the references given, or with the nearest that leave no
    part without a pressure (the first one made, if the time was up before
    those), and the network's references are as they were given. Its message
    lists what was tried.

    Reported: ``__reference_swaps__`` = {splitter: {"reference", "start",
    "swapped_from" (the references left, in order)}}, ``__reference_swap_solves__``
    (solves run, the first included), ``__reference_swap_time__`` [s], and
    on each outlet's diagnostics ``reference_swaps`` (swaps of its splitter).
    """
    net = solver.network
    groups = auto_reference_groups(net)
    given = _references(groups)
    search = _Search(solver, kw, groups, given)
    rescues = {name: getattr(solver, name) for name in _RESCUES}
    way: list[References] = []
    try:
        for name, off in _RESCUES.items():
            setattr(solver, name, off)
        base, way, roots = _walk(search)
        if not way and any(rescues.values()) and kw.get("x0") is None:
            for name, setting in rescues.items():
                setattr(solver, name, setting)
            way = _first_that_solves(
                search, [(refs, None) for refs in _unique([search.tried[0], base])]
            )
            for name, off in _RESCUES.items():
                setattr(solver, name, off)
        way = way or _first_that_solves(search, roots)
    finally:
        for name, setting in rescues.items():
            setattr(solver, name, setting)
        if not way:
            _set_references(groups, given)
    success = bool(way)
    if success:
        _, sol, caught = search.results[-1]
    else:
        solved = [refs for refs, _, _ in search.results]
        refs, sol, caught = search.results[solved.index(base) if base in solved else 0]
        way = [given, refs]
    _report(sol, groups, base, way, [] if success else search.tried)
    sol["__reference_swap_solves__"] = len(search.tried)
    sol["__reference_swap_time__"] = search.seconds()
    for w in caught:
        warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    return sol


def _walk(
    search: _Search,
) -> tuple[References, list[References], list[tuple[References, Any]]]:
    """The walk of ``solve_with_reference_swaps``: (the set to report on after
    a failure, the way from the references given to those that solve, empty
    where none do, the sets refused roots asked for, each with its root)."""
    solver, groups, given = search.solver, search.groups, search.given
    net = solver.network
    behind = _splitters_behind(net, groups)
    base = _nearest_without_floating_parts(net, groups, given, []) or given
    starts = [(base, True), (given, True)]  # and whether to walk on from there
    if search.kw.get("x0") is None and solver.resistance_seed:
        starts.insert(0, (_from_the_guess(solver, groups, base, behind), True))
    roots: list[tuple[References, Any]] = []
    for start, walk_on in starts:  # grows
        refs: References | None = start
        way = [given]
        while refs is not None and refs not in search.tried and not search.out_of_time():
            sol = search.solve(refs)
            way.append(refs)
            if sol is not None and sol.get("__success__", False):
                return base, way, roots
            converged = sol is not None and bool(sol.get("__converged__", False))
            if sol is None or (refs == base and not converged):
                # Neither says anything about the references beside these.
                near = [{**refs, sid: e.id} for sid, g in groups.items() for e in g]
                starts += [(r, False) for r in near if not _floating_parts(net, groups, r)]
            asked = _after_a_refusal(sol, groups, refs, behind) if sol is not None else []
            if not asked or not walk_on:
                break
            refs = _nearest_without_floating_parts(net, groups, asked[0], search.tried)
            starts += [(other, True) for other in asked if other != refs]
            if converged:
                roots += [(r, sol["__x_solution__"]) for r in asked]
    return base, [], roots


def _first_that_solves(search: _Search, sets: list[tuple[References, Any]]) -> list[References]:
    """The way to the first of ``sets`` (references, start) that solves."""
    for refs, x in sets:
        if search.out_of_time():
            break
        sol = search.solve(refs, x)
        if sol is not None and sol.get("__success__", False):
            return [search.given, refs]
    return []


def _unique(sets: list[References]) -> list[References]:
    return [refs for k, refs in enumerate(sets) if refs not in sets[:k]]


def _report(
    sol: dict[str, Any],
    groups: Groups,
    base: References,
    way: list[References],
    failed: list[References],
) -> None:
    """Write the search into the result: the way from the references given to
    those of ``sol``, and after no success the sets that ``failed``."""
    names = {e.id: e.to_node for g in groups.values() for e in g}
    ways = {sid: _without_repeats([refs[sid] for refs in way]) for sid in groups}
    notes = []
    if len(failed) > 1:
        what = (
            "found no feasible reference"
            if sol.get("__converged__", False)
            else "did not reach a solution"
        )
        order = [way[-1], *failed]
        text = "; ".join(
            f"'{sid}': " + ", ".join(names[r] for r in used)
            for sid in groups
            if len(used := list(dict.fromkeys(refs[sid] for refs in order))) > 1
        )
        notes.append(f"Automatic reference swaps {what} (tried {text}).")
    for sid, refs_of in ways.items():
        if refs_of[-1] != refs_of[0]:
            why = (
                "with the one given, nothing sets the pressure in a part of the network"
                if base[sid] == refs_of[-1]
                else "the outlet needing the most pressure"
            )
            notes.append(
                f"Flow splitter '{sid}': reference moved from '{names[refs_of[0]]}' to "
                f"'{names[refs_of[-1]]}', {why}."
            )
    if notes:
        sol["__message__"] = " ".join([str(sol.get("__message__", "")), *notes])
    sol["__reference_swaps__"] = {
        sid: {
            "reference": names[used[-1]],
            "start": names[used[0]],
            "swapped_from": [names[r] for r in used[:-1]],
        }
        for sid, used in ways.items()
    }
    diag = sol.get("__element_diag__") or {}
    for sid, g in groups.items():
        for e in g:
            if e.id in diag:
                diag[e.id]["reference_swaps"] = float(len(ways[sid]) - 1)


def _without_repeats(refs: list[str]) -> list[str]:
    return [r for k, r in enumerate(refs) if k == 0 or r != refs[k - 1]]
