import contextlib
import copy
import inspect
import math
import os
import time
import traceback
import warnings
from collections import Counter
from collections.abc import Callable, Mapping
from dataclasses import dataclass, field, replace
from enum import StrEnum
from typing import Any, Literal, NamedTuple

import numpy as np
import scipy.sparse as sp
from scipy.optimize import root

import combaero as cb
from combaero import _solver_tools

from . import _impossible_request, _other_starts
from ._eval_context import Arrival, EvalContext, NodeDerived, _DerivedStateReturn, _PassState
from ._gas_mixing import GasMixing, MixedGas
from ._lagged_loop import FALLBACK_TT, LaggedLoop, is_gas_Tt
from ._other_starts import OtherStarts
from ._solution_curve import SolutionCurve
from .components import (
    FLOW_REVERSAL_M_SCALE,
    LOSS_MISSING_FLAG,
    RAYLEIGH_EXIT_PREFIX,
    ChannelElement,
    CombustorNode,
    CrossflowSegmentElement,
    EnergyBoundary,
    FuelBoundary,
    ImpingementCrossflowElement,
    ImpingementPlateElement,
    LosslessConnectionElement,
    MassFlowBoundary,
    MomentumChamberNode,
    MultiPortChamberBase,
    NetworkMixtureState,
    NetworkNode,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    PressureLossElement,
    SplitterOutletElement,
    TurbomachineElement,
    WallGas,
    WallNode,
    _applied_heat,
    _HeldGasHtc,
    _is_closed_restriction,
    _state_total_m_dot,
    _WallSlopes,
    declared_row_kinds,
    film_discharge_node,
    film_on_wall_side,
    film_sources,
    is_side_stream,
    target_energy_boundaries,
)
from .graph import FlowNetwork
from .ideal_tee_element import IdealMomentumTeeElement

# Relay key of the gas a film's holes discharge into, before their coolant
# mixes in (#694): FILM_INF_PREFIX + provider id.
FILM_INF_PREFIX = "__film_inf__"


def _station_ends(diag: dict[str, Any], element: Any, station_pt: dict[str, tuple]) -> None:
    """A crossflow segment ending at a station reports the station's true Pt
    (#782 audit): the node holds Pt = P, its gas moves along the chain. dPt
    and the total pressure ratio follow. Only the chain's own segments: a
    plate's or hole's jets discharge into the station's STATIC pressure and
    do not recover the crossflow's head, so their drop stays the drop to P."""
    if not isinstance(element, CrossflowSegmentElement):
        return
    ends = (
        ("Pt_in", getattr(element, "from_node", None)),
        ("Pt_out", getattr(element, "to_node", None)),
    )
    changed = False
    for key, nid in ends:
        if nid in station_pt and key in diag:
            diag[key] = float(station_pt[nid][0])
            changed = True
    if changed and "Pt_in" in diag and "Pt_out" in diag:
        if "dPt" in diag:
            diag["dPt"] = float(diag["Pt_in"] - diag["Pt_out"])
        if "pr_total" in diag:
            diag["pr_total"] = float(diag["Pt_out"] / diag["Pt_in"]) if diag["Pt_in"] > 0 else 0.0


class SolverTimeoutError(Exception):
    """Raised when the solver exceeds the specified wall-clock timeout."""


class _Superseded(BaseException):
    """Ends a solve that another start has made needless
    (``_solve_with_other_starts``), or a start at its time limit. Not an
    ``Exception``: no handler of a failed attempt may take it for one and go
    on to the next."""


@dataclass(frozen=True)
class _WallCapacity:
    """Capacity rate C [W/K] of the stream on one wall side and its partials:
    ``dm`` by flow unknown index, ``dT`` by the Tt of a node, ``dY`` by a node's
    composition (callables, evaluated only when the relay needs them), ``dT_aw``
    and ``dT_aw_other`` by the T_aw of this side and the other. ``sign``: whether
    the stream runs along the element's declared direction. ``share``: the part
    of the wall's heat this side takes up, below 1 only for a node with next to
    no flow (``_node_heat_share``), and its slopes ``dshare`` by flow unknown."""

    C: float
    dm: dict[int, float] = field(default_factory=dict)
    dT: dict[str, float] = field(default_factory=dict)
    dY: list[tuple[str, Callable[[], np.ndarray]]] = field(default_factory=list)
    dT_aw: float = 0.0
    dT_aw_other: float = 0.0
    sign: float = 1.0
    share: float = 1.0
    dshare: dict[int, float] = field(default_factory=dict)


@dataclass
class _WallSide:
    """One wall side's stream as an evaluation reads it: the element or node,
    the node that feeds it and its state, the node its heat goes into, and the
    surface's result (h, T_aw and their slopes): ``bare`` its own, ``ch`` under the
    wall's film if it has one on this side (#386)."""

    eid: str
    obj: Any
    feed: str
    target: str
    state: NetworkMixtureState
    bare: Any
    ch: Any
    #: The gas its ``ch`` is of: ``state``, or that gas at its mean temperature along
    #: the walls (#1712).
    gas: NetworkMixtureState
    #: That gas where it is not just what flows in.
    mixed: MixedGas | None = None
    #: How far its temperature is from the inlet's to the mean, and the slope of that
    #: by the flow.
    part: float = 0.0
    dpart: float = 0.0

    @property
    def rise(self) -> float:
        """How much warmer that gas is than at the inlet."""
        return float(self.gas.Tt) - float(self.state.Tt)


class _ReadAhead(NamedTuple):
    """Something read of a wall, and the nodes and films it read ahead of the
    order: it stands until one of them is derived."""

    value: Any
    ahead: set[str]


class _WallSet:
    """Walls that share streams (#1627): each one's exchange as read, at its
    streams' inlets, and as it settles with all of them, and the heat of all
    together (C++ ``wall_set_exchange_and_jacobian``) with the ``inputs`` it came
    from and a side of each stream."""

    def __init__(
        self,
        walls: list["_WallExchange"],
        settled: list["_WallExchange"],
        heat: Any,
        inputs: tuple[list[Any], list[Any]],
        streams: dict[str, "_WallSide"],
        by_T: np.ndarray,
        gases: dict[str, Any],
    ) -> None:
        self.walls = walls
        self.settled = settled
        self.heat = heat
        self.inputs = inputs
        self.streams = streams
        #: [5 wall + input, stream]: the slopes of each wall's inputs (UA, drive, C_a,
        #: C_b, share) by the streams' mean temperatures they are taken at (#1712).
        self.by_T = by_T
        #: Each stream's gas at its mean temperature (``_WallReader._at_means``).
        self.gases = gases
        #: The slopes in the unknowns, a row per wall's heat and per heat a stream
        #: takes up, once the relay has asked for them.
        self.by_wall: np.ndarray | None = None
        self.by_stream: np.ndarray | None = None


@dataclass
class _WallExchange:
    """A wall's exchange (#627): its two sides (``b`` None without a stream
    there, #970) and their capacity rates, as read at its streams' inlets. Settled
    with the set of walls joined with it through streams, maybe itself only, its
    sides are at the gases' means and ``result`` is the coupling there; ``shared``:
    that set and its place in it, whose heat ``result.Q`` is then (#1707)."""

    wall: Any
    a: _WallSide
    b: _WallSide | None
    cap_a: _WallCapacity
    cap_b: _WallCapacity
    counterflow: bool
    result: Any = None
    shared: tuple[_WallSet, int] | None = None

    @property
    def effectiveness(self) -> float:
        """Q / (C_min dT) at the inlets; 0 between two reservoirs. Beside other
        walls that is no measure: their heat passes through this one too, also with
        no dT at its inlets (82 and -82 at 1 K). There it is the wall's own, if
        alone."""
        assert self.shared is not None
        joined = self.shared[0]
        C, most = sorted((self.cap_a.C, self.cap_b.C))
        dT = float(self.result.drive)
        if not math.isfinite(C) or C <= 0.0:
            return 0.0
        if len(joined.walls) == 1 and dT != 0.0:
            return float(self.result.Q) / (C * dT)
        own = cb.effectiveness_counterflow if self.counterflow else cb.effectiveness_parallelflow
        return float(own(float(self.result.UA) / C, C / most))


@dataclass
class _WallHeat:
    """The heat a wall gives a node, by its side A (``to_a``) or B; ``passes``:
    the sides whose uptake it is given by."""

    exchange: _WallExchange
    to_a: bool
    passes: tuple[_WallCapacity, ...]

    @property
    def Q(self) -> float:
        Q = -self.exchange.result.Q if self.to_a else self.exchange.result.Q
        return Q * math.prod(cap.share for cap in self.passes)

    @property
    def element(self) -> str:
        """The element (or node) whose stream carries this heat."""
        ex = self.exchange
        if self.to_a or ex.b is None:
            return ex.a.eid
        return ex.b.eid

    @property
    def limited(self) -> bool:
        """Whether what takes this heat up limits it to what brings it to the
        other side's temperature, so that it goes to nothing with its flow, and
        all of it is taken up. So it is for the gas of a gap; for a node's own
        side it is not, but where the other side's stream goes into that node too
        and brings back what this one gives."""
        ex = self.exchange
        cap = ex.cap_a if self.to_a or ex.b is None else ex.cap_b
        return math.isfinite(cap.C) or len(self.passes) == 2

    def alone(self) -> "_WallHeat":
        """This heat in the stream's own exit gas, before it meets the others of
        the node (#672): given by what the other side takes up, also where that
        goes into the same node. Of two heats of one stream that nearly cancel
        none may be taken up in part and the other whole."""
        ex = self.exchange
        other = ex.cap_b if self.to_a else ex.cap_a
        return _WallHeat(ex, self.to_a, (other,)) if len(self.passes) == 2 else self

    def relay(self, solver: "NetworkSolver", held: bool, *at: Any) -> dict[int, float]:
        """Its slopes by the unknowns."""
        ex = self.exchange
        assert ex.shared is not None
        shared, i = ex.shared
        solver._chain_set(shared, held, *at)
        assert shared.by_wall is not None
        sign = -1.0 if self.to_a else 1.0
        row = sign * math.prod(q.share for q in self.passes) * shared.by_wall[i]
        out = {k: float(row[k]) for k in np.flatnonzero(row).tolist()}
        for cap in self.passes:
            rest = math.prod(q.share for q in self.passes if q is not cap)
            for k, d in cap.dshare.items():
                out[k] = out.get(k, 0.0) + sign * rest * ex.result.Q * d
        return out


@dataclass
class _StreamHeat:
    """What a stream along walls takes up of all their heat, into the node it
    flows to: from its own rise, without the rounding of their difference."""

    shared: _WallSet
    index: int
    element: str
    #: The stream limits it; so the node takes up all of it.
    limited = True
    passes = ()

    @property
    def Q(self) -> float:
        return float(self.shared.heat.heat[self.index])

    def alone(self) -> "_StreamHeat":
        return self

    def relay(self, solver: "NetworkSolver", held: bool, *at: Any) -> dict[int, float]:
        solver._chain_set(self.shared, held, *at)
        assert self.shared.by_stream is not None
        row = self.shared.by_stream[self.index]
        return {k: float(row[k]) for k in np.flatnonzero(row).tolist()}


class _HeatLift(NamedTuple):
    """What a mixer is given so that it takes up all of the heat its streams
    limit (``NetworkSolver._mixer_heat``): that heat ``Q``, the factor on it, the
    factor's slope by the flow into the mixer, and the part of ``Q`` the mixer
    takes up then."""

    Q: float = 0.0
    factor: float = 1.0
    slope: float = 0.0
    taken: float = 1.0


class _WallReader:
    """The walls as one pass sees them: the one place that puts a wall's
    streams together, for the residuals, the relay and the report. A wall is
    read once, and again only when a node it read ahead of the order has been
    derived since; walls that share streams once per pass (#1627).
    ``pass_state`` None: the final states, nothing lagged."""

    def __init__(
        self,
        solver: "NetworkSolver",
        x: np.ndarray,
        ctx: EvalContext,
        pass_state: _PassState | None = None,
    ) -> None:
        self._solver = solver
        self._x = x
        self._ctx = ctx
        self._pass = pass_state
        self._sides: dict[str, _ReadAhead] = {}
        self._alone: dict[str, _ReadAhead] = {}
        self._sets: dict[tuple[str, ...], _WallSet] = {}
        self._gases: dict[str, MixedGas | None] = {}

    def node(self, nid: str) -> NetworkMixtureState:
        s, node = self._solver, self._solver.network.nodes[nid]
        if self._pass is None:
            return s._get_node_state(node, self._x, self._ctx)
        return s._get_node_state_with_prev(node, self._x, self._ctx, self._pass)

    def _read_once(self, cache: dict[str, Any], wall: Any, read: Callable[[Any], Any]) -> Any:
        known = cache.get(wall.id)
        if known is not None and not self._outdated(known.ahead):
            return known.value
        outer = None if self._pass is None else self._pass.reading
        ahead: set[str] = set()
        if self._pass is not None:
            self._pass.reading = ahead
        try:
            value = read(wall)
        finally:
            if self._pass is not None:
                self._pass.reading = outer
        if outer is not None:
            outer |= ahead
        cache[wall.id] = _ReadAhead(value, ahead)
        return value

    def _outdated(self, ahead: set[str]) -> bool:
        """Whether something read ahead of the order has its turn behind it.
        A held node (#1649) reads the same throughout."""
        if not ahead:
            return False
        held = frozenset() if self._pass is None else self._pass.held
        return any(
            (k in self._ctx.nodes or k in self._ctx.film_inf) and k not in held for k in ahead
        )

    def sides(self, wall: Any) -> tuple[_WallSide, _WallSide | None] | None:
        """The wall's two sides, B None for one with no stream there; None
        when a side has no surface."""
        return self._read_once(self._sides, wall, self._read_sides)

    def _read_sides(self, wall: Any) -> tuple[_WallSide, _WallSide | None] | None:
        s, x = self._solver, self._x
        ends = s._wall_ends(wall, x)
        if ends is None:
            return None
        states = [self.node(feed) for _, _, feed, _ in ends]
        for (eid, *_), state in zip(ends, states, strict=True):
            own = s._unknown_indices.get(eid, [])
            if own and eid not in s.network.nodes:
                state.m_dot = x[own[0]]
        out = []
        for (eid, obj, feed, target), state in zip(ends, states, strict=True):
            bare = self._bare(obj, state)
            ch = self._under_film(wall, obj, bare, state)
            out.append(_WallSide(eid, obj, feed, target, state, bare, ch, state))
        if any(side.ch is None for side in out):
            return None
        return out[0], out[1] if len(out) > 1 else None

    def _bare(self, obj: Any, gas: NetworkMixtureState) -> Any:
        """A wall side's surface result, without a film."""
        if not obj.has_convective_surface:
            return None
        lagged = self._pass is not None
        return self._solver._htc_and_T(
            obj, gas, self._x, lagged, ctx=self._ctx, pass_state=self._pass
        )

    def _under_film(
        self, wall: Any, obj: Any, bare: Any, gas: NetworkMixtureState, rise: float = 0.0
    ) -> Any:
        """It under the wall's film, if that covers this side (#386)."""
        if bare is None or wall.film is None or wall.film_side_id != obj.id:
            return bare
        return self._solver._film_on(
            wall, obj, bare, gas, self._x, self._pass is not None, rise,
            ctx=self._ctx, pass_state=self._pass,
        )  # fmt: skip

    def _read_alone(self, wall: Any) -> _WallExchange | None:
        """The wall's two sides with the whole of their streams: their capacity
        rates, and whether they run counter along the wall, from the flow signs
        and the declared orientation (#627)."""
        sides = self.sides(wall)
        if sides is None:
            return None
        a, b = sides
        T_b = float(wall.heat_loss.T_ext) if b is None else float(b.ch.T_aw)
        cap_a, cap_b = self._capacities(a, b, float(a.ch.T_aw), T_b)
        counterflow = b is not None and wall.is_counterflow(cap_a.sign, cap_b.sign)
        return _WallExchange(wall, a, b, cap_a, cap_b, counterflow)

    def _capacities(
        self, a: _WallSide, b: _WallSide | None, T_a: float, T_b: float
    ) -> tuple[_WallCapacity, _WallCapacity]:
        """Those of both sides, which drive the heat with ``T_a`` and ``T_b``."""

        def of(side: _WallSide, T: float, other: tuple[str | None, float, float]) -> _WallCapacity:
            at = (side.feed, side.state, T)
            return self._solver._wall_capacity(side.eid, at, other, self._x, self.node, self._ctx)

        if b is None:
            return of(a, T_a, (None, T_b, T_b)), _WallCapacity(math.inf)
        return (
            of(a, T_a, (b.feed, float(b.state.Tt), T_b)),
            of(b, T_b, (a.feed, float(a.state.Tt), T_a)),
        )

    def exchange(self, wall: Any) -> _WallExchange | None:
        """What the wall's streams exchange, with all the walls they wash
        (#1627). None without a surface on both sides."""
        members = self._solver._wall_sets[wall.id]
        # A set stands for the pass, all its heat from one reading: its slopes
        # are chained at once too, and nothing it lags is mixed with what has
        # been derived since.
        key = tuple(w.id for w in members)
        known = self._sets.get(key)
        if known is None:
            read = [self._read_once(self._alone, w, self._read_alone) for w in members]
            walls = [ex for ex in read if ex is not None]
            known = self._sets[key] = self._settle(walls)
        for i, (alone, settled) in enumerate(zip(known.walls, known.settled, strict=True)):
            if alone.wall is wall:
                result = copy.copy(settled.result)
                result.Q = known.heat.Q[i]
                return replace(settled, result=result, shared=(known, i))
        return None

    def along(self, side: _WallSide, adiabatic: Any) -> _WallSide:
        """The side of an ``adiabatic`` wall, in its stream's gas as the other walls
        that stream washes read it."""
        for wall in self._solver.network.walls.values():
            if wall.adiabatic or side.eid not in wall.endpoints:
                continue
            ex = self.exchange(wall)
            if ex is not None:
                return self._side_at_mean(adiabatic, side, ex.shared[0].gases)
        return side

    def set_of(self, wall: Any) -> _WallSet:
        """The set of a wall ``exchange`` has read."""
        return self._sets[tuple(w.id for w in self._solver._wall_sets[wall.id])]

    def _settle(self, walls: list[_WallExchange]) -> _WallSet:
        """The heat of walls that share streams (C++
        ``wall_set_exchange_and_jacobian``). A node side is a reservoir, however
        many walls it has.

        h and k(T) of the layers are taken at the mean temperature of each stream
        along its walls, which comes with the heat (#1712): a Newton iteration on
        those means. At the inlets', h was right only where the gas enters, and of
        a gas at rest that is a matter of which end it last came from."""
        solver = self._solver
        sides = {side.eid: side for ex in walls for side in (ex.a, ex.b) if side is not None}
        streams = {e: side for e, side in sides.items() if e in solver._wall_streams}
        number = {e: i for i, e in enumerate(streams)}
        gaps = {e: i for i, e in enumerate(e for e in sides if e in solver._wall_gaps)}
        gases = [
            _solver_tools.SharedStream(
                abs(float(st.m_dot)), float(st.Tt), list(cb.mass_to_mole(list(st.Y)))
            )
            for st in (side.state for side in streams.values())
        ]

        def heat(at: list[_WallExchange], slopes: bool) -> tuple[Any, tuple[list, list]]:
            inputs = [
                _solver_tools.WallOnStreams(
                    *(number.get(eid, -1) for eid in pair), float(ex.result.UA),
                    ex.cap_a.C, ex.cap_b.C, float(ex.result.drive), ex.counterflow,
                    ex.cap_a.share * ex.cap_b.share, *(gaps.get(eid, -1) for eid in pair),
                )
                for ex in at
                for pair in [(ex.a.eid, None if ex.b is None else ex.b.eid)]
            ]  # fmt: skip
            res = _solver_tools.wall_set_exchange_and_jacobian(inputs, gases, slopes=slopes)
            return res, (inputs, gases)

        # No gas passes what drives the heat around it: T_aw, which its own total
        # temperature is ahead of by its recovery. Under a film or with radiation from
        # a given temperature one can: the heat is the stream's, whatever drives it.
        key = tuple(ex.wall.id for ex in walls)
        bounds = np.full(len(streams), -np.inf), np.full(len(streams), np.inf)
        around = [float(side.bare.T_aw) for side in sides.values()]
        around += [float(ex.wall.heat_loss.T_ext) for ex in walls if ex.b is None]
        if all(_is_plain(ex.wall) for ex in walls):
            ahead = np.array([float(s.state.Tt) - float(s.bare.T_aw) for s in streams.values()])
            bounds = min(around) + ahead, max(around) + ahead

        def look(T: np.ndarray) -> _AtMeans:
            at, by_T, gases = self._at_means(walls, streams, number, T)
            res, inputs = heat(at, False)
            return _AtMeans(T, T - np.asarray(res.T_mean), at, by_T, res, inputs, gases)

        def inverse_slopes(p: _AtMeans) -> np.ndarray:
            by_input = _by_inputs(heat(p.at, True)[0].dT_mean, p.T.size, len(walls))
            return np.linalg.inv(np.eye(p.T.size) - by_input @ p.by_T)

        # From the last pass of this evaluation, or the inlets.
        T, J = self._ctx.wall_means.get(key, (None, None))
        inlets = np.array([float(side.state.Tt) for side in streams.values()])
        found, J = _settle_means(look, inverse_slopes, bounds, T, J, inlets, max(around))
        if found is None:
            raise ArithmeticError(
                f"walls {', '.join(key)}: the mean temperatures of their gases do not settle"
            )
        self._ctx.wall_means[key] = (found.T, J)
        return _WallSet(walls, found.at, found.res, found.inputs, streams, found.by_T, found.gases)

    def _mixed(self, eid: str) -> MixedGas | None:
        """The gas in a duct next to rest, once per pass."""
        if eid not in self._gases:
            mixing = self._solver._mixing()
            self._gases[eid] = mixing.in_duct(eid, self._x, lambda n: self.node(n).Y)
        return self._gases[eid]

    def _at_means(
        self,
        walls: list[_WallExchange],
        streams: dict[str, _WallSide],
        number: dict[str, int],
        T: np.ndarray,
    ) -> tuple[list[_WallExchange], np.ndarray, dict[str, Any]]:
        """The walls with their streams' gas at the temperatures ``T``, no colder than
        its properties go, the slopes of their inputs by ``T``, and those gases: what
        they are, where they mix, and the surfaces' results in them."""
        gases: dict[str, tuple[NetworkMixtureState, MixedGas | None, Any]] = {}
        for (eid, side), at in zip(streams.items(), T.tolist(), strict=True):
            gas = copy.copy(side.state)
            gas.Tt = max(at, cb.T_FLOOR)
            m = self._mixed(eid)
            if m is not None:
                gas = NetworkMixtureState(
                    gas.P, gas.Pt, Tt=gas.Tt, m_dot=gas.m_dot, Y=m.Y.tolist(),
                    incompressible=gas.incompressible,
                )  # fmt: skip
            gases[eid] = gas, m, self._bare(side.obj, gas)

        by_T = np.zeros((_INPUTS * len(walls), T.size))
        out = []
        for w, ex in enumerate(walls):
            a, b = (self._side_at_mean(ex.wall, side, gases) for side in (ex.a, ex.b))
            assert a is not None
            now = replace(ex, a=a, b=b, result=self._coupling(ex.wall, a, b))
            rows = by_T[_INPUTS * w : _INPUTS * (w + 1)]
            plain = _is_plain(ex.wall)
            if plain:
                T_b = ex.wall.heat_loss.T_ext if ex.b is None else ex.b.ch.T_aw
                now.result.drive = float(ex.a.ch.T_aw) - float(T_b)
            else:
                now = self._driven(ex, now)
            d_ends = [] if plain else now.result.d_ends
            for name, side in (("a", a), ("b", b)):
                k = None if side is None else number.get(side.eid)
                if k is None or T[k] < cb.T_FLOOR:
                    continue
                rows[0, k] += side.part * _by_gas(now.result.dUA, name, side)
                if plain:
                    continue
                ends = [
                    side.part * (_by_gas(d, name, side) - (own == name) * float(side.bare.dT_aw_dT))
                    for own, d in zip("ab", d_ends, strict=True)
                ]
                rows[1, k] += ends[0] - ends[1]
                rows[2, k] += now.cap_a.dT_aw * ends[0] + now.cap_a.dT_aw_other * ends[1]
                rows[3, k] += now.cap_b.dT_aw * ends[1] + now.cap_b.dT_aw_other * ends[0]
            out.append(now)
        return out, by_T, gases

    def _side_at_mean(
        self, wall: Any, side: _WallSide | None, gases: dict[str, Any]
    ) -> _WallSide | None:
        """The wall's side in its stream's gas at the mean."""
        if side is None or side.eid not in gases:
            return side
        gas, m, bare = gases[side.eid]
        part, dpart = 1.0, 0.0
        if _has_given_source(wall):
            fade, dfade = self._solver._stream_fade(side.obj, side.state)
            part, dpart = 1.0 - fade, -dfade
            gas = copy.copy(gas)
            gas.Tt = float(side.state.Tt) + part * (gas.Tt - float(side.state.Tt))
            bare = self._bare(side.obj, gas) if part or m is not None else side.bare
        ch = self._under_film(wall, side.obj, bare, gas, gas.Tt - float(side.state.Tt))
        return replace(side, bare=bare, ch=ch, gas=gas, mixed=m, part=part, dpart=dpart)

    def _coupling(self, wall: Any, a: _WallSide, b: _WallSide | None) -> Any:
        """The wall between its sides' gases as they are."""
        gas = self._solver._wall_gas(wall, a, b)
        at_a = (a.ch.h, a.ch.T_aw, a.obj.surface.area)
        if b is None:
            return wall.heat_loss_coupling(*at_a, gas_a=gas.get("gas_a"))
        return wall.compute_coupling(*at_a, b.ch.h, b.ch.T_aw, b.obj.surface.area, **gas)

    def _driven(self, ex: _WallExchange, now: _WallExchange) -> _WallExchange:
        """A wall under a film or with radiation, whose heat the surfaces' own T_aw do
        not drive: its drive at the inlets, as the kernel wants it, and the capacity
        rates that go with it. Each side drives with its own T_aw at the inlet, as a
        plain wall's, and what the film and the radiation put on top at the gas's mean
        (#1714): that stays the same along the wall."""
        T_a, T_b = (
            float(T) if side is None else float(side.bare.T_aw) + (float(T) - float(at.bare.T_aw))
            for side, at, T in zip((ex.a, ex.b), (now.a, now.b), now.result.ends, strict=True)
        )
        now.result.drive = T_a - T_b
        if not {ex.a.eid, ex.b.eid if ex.b else None} & self._solver._wall_gaps:
            return now  # no other's goes by what drives
        cap_a, cap_b = self._capacities(ex.a, ex.b, T_a, T_b)
        return replace(now, cap_a=cap_a, cap_b=cap_b)


#: What the kernel reads of a wall: UA, the drive, both capacity rates, the share.
_INPUTS = 5


def _is_plain(wall: Any) -> bool:
    """Whether it neither radiates nor carries a film."""
    return wall.film is None and wall.radiation_a is None and wall.radiation_b is None


def _has_given_source(wall: Any) -> bool:
    """Whether it radiates with something whose temperature is given. It stays at its
    gases' inlets, but for gas next to rest, which has none: what such a source does to
    gas that cools or warms along it is open (#1705). Held all along at the means it
    took gas that hardly flows below 0 K; moved with the gas it was another source than
    the one given."""
    return any(
        getattr(face, given, None) is not None
        for face in (wall.radiation_a, wall.radiation_b)
        for given in ("T_gas", "T_casing")
    )


def _by_gas(d: Any, side: str, at: _WallSide) -> float:
    """The slope of a wall's quantity with the slopes ``d`` (``_WallSlopes``) by the
    temperature of the gas on one side: through h, T_aw, a film's own gas and coolant,
    and radiation."""
    d_h, d_T, d_gas = (getattr(d, f"{q}_{side}") for q in ("h", "T_aw", "Tt"))
    by_T_aw = float(at.ch.dT_aw_dT) + float(getattr(at.ch, "dT_aw_drise", 0.0))
    return d_h * float(at.ch.dh_dT) + d_T * by_T_aw + d_gas


def _by_inputs(d: Any, count: int, n: int) -> np.ndarray:
    """A set's ``count`` results by the inputs of its ``n`` walls, wall by wall."""
    walls = np.reshape([d.dUA, d.ddT, d.dC_a, d.dC_b, d.dshare], (_INPUTS, count, n))
    return walls.transpose(1, 2, 0).reshape(count, _INPUTS * n)


class _AtMeans(NamedTuple):
    """The walls of a set with their gases at the temperatures ``T``, and how far
    those are ``off`` the means the heat then gives."""

    T: np.ndarray
    off: np.ndarray
    at: list[_WallExchange]
    by_T: np.ndarray
    res: Any
    inputs: tuple[list, list]
    gases: dict[str, Any]

    @property
    def size(self) -> float:
        return float(np.abs(self.off).max(initial=0.0))


def _settle_means(
    look_at: Callable[[np.ndarray], _AtMeans],
    inverse_slopes: Callable[[_AtMeans], np.ndarray],
    bounds: tuple[np.ndarray, np.ndarray],
    T: np.ndarray | None,
    J: np.ndarray | None,
    inlets: np.ndarray,
    scale: float,
) -> tuple[_AtMeans | None, np.ndarray | None]:
    """The temperatures at which ``off`` is none, from ``T`` or the ``inlets``; None
    where they are not found in ``_MEAN_STEPS`` looks.

    By Newton steps, taken where they bring ``off`` down. ``J``, the inverse of its
    slopes, is brought up to date by what each step turned out to do (Broyden) and
    taken anew when one does not. The first step from the inlets is ``off`` itself,
    towards the means: with cold gas that creeps past a hot one h grows with T as fast
    as the heat does, and the slopes point away.

    Hot gas that cools through transition cools the faster the cooler it is. So
    ``off`` can have a least value that is not none, which ``_past`` leaves, and three
    zeros. The middle one is none a gas comes to, and is left towards the inlet."""
    left = _MEAN_STEPS

    def look(T: np.ndarray) -> _AtMeans:
        nonlocal left
        left -= 1
        return look_at(np.clip(T, *bounds))

    now = look(inlets if T is None else T)
    if T is None and now.size > _MEAN_TOL * scale:
        now = look(now.T - now.off)
    middle = False
    while left > 0:
        if now.size <= _MEAN_TOL * scale:
            if middle or J is None or np.linalg.det(J) > 0.0:
                return now, J
            # Along the slopes' one direction that leads away, and by the gases in it.
            by, ways = np.linalg.eig(J.T)
            k = int(np.argmin(np.where(np.abs(by.imag) < 1e-12 * np.abs(by), by.real, np.inf)))
            lead = ways[:, k].real
            apart = lead * float(np.sign(lead @ (inlets - now.T)) or 1.0)
            size = _MEAN_NUDGE * float(np.abs(inlets - now.T).max())
            middle, J = True, None
            now = _past(look, look(now.T + size * apart / np.abs(apart).max()), lead)
        fresh = J is None
        try:
            J = inverse_slopes(now) if J is None else J
            new = look(now.T - J @ now.off)
        except np.linalg.LinAlgError:
            new = now
        if new.size < now.size:
            dT, moved = new.T - now.T, J @ (new.off - now.off)
            if (along := float(dT @ moved)) != 0.0:
                J = J + np.outer(dT - moved, dT @ J) / along
            now = new
        elif fresh and now.size <= _MEAN_OFF * scale:
            return now, None
        else:
            now, J = _past(look, now) if fresh else now, None
    return None, None


def _past(
    look: Callable[[np.ndarray], _AtMeans], now: _AtMeans, lead: np.ndarray | None = None
) -> _AtMeans:
    """On from ``now`` along ``off``, by longer and longer steps, over its peak: to
    where it is well below that, or between two points where it turned. ``lead``: what
    part of it counts for that, else all as it was."""

    def along(new: _AtMeans, old: _AtMeans) -> float:
        if lead is None:
            return float(new.off @ old.off)
        return float(new.off @ lead) * float(old.off @ lead)

    part, peak = 1.0, now.size
    for _ in range(_MEAN_STEPS):
        new = look(now.T - part * now.off)
        if along(new, now) < 0.0:
            break
        if new.size < 0.5 * peak:
            return new
        now, part, peak = new, 1.5 * part, max(peak, new.size)
    ahead, back = now, new
    near = min(now.size, new.size)
    for _ in range(_MEAN_HALVINGS):
        new = look(0.5 * (ahead.T + back.T))
        if along(new, ahead) < 0.0:
            back = new
        else:
            ahead = new
        if new.size < 0.1 * near:
            break
    return min(ahead, back, key=lambda p: p.size)


def _never() -> bool:
    return False


class ElementRow(NamedTuple):
    """One equation of an element at a solution (``NetworkSolver.element_rows``)."""

    #: Its unit: "p" a pressure balance [Pa], "mdot" a flow [kg/s].
    kind: str
    #: What is left of it at the solution.
    residual: float
    #: Its slopes in SI units, by result key: ``<node>.Pt``, ``<node>.P``,
    #: ``<node>.Tt``, ``<node>.Y[i]``, ``<element>.m_dot`` and other unknowns.
    slopes: dict[str, float]
    #: Those of ``slopes`` that belong neither to the element nor to its nodes.
    others: tuple[str, ...]


class SolveOutcome(StrEnum):
    """Why a solve ended, in one machine-readable value.

    A ``StrEnum``, so it compares and serialises as a plain string and an
    existing ``== "converged"`` keeps working.

    ``NetworkSolver`` used to report only ``__success__`` and a free-text
    ``__message__``, so every consumer that needed to know WHY a solve failed
    matched on substrings of that message -- and the messages come partly from
    SciPy, which is free to reword them. This does that classification once, at
    the point that knows the answer.
    """

    #: A root was found, and it passed every element's consistency check (or
    #: no element had one).
    CONVERGED = "converged"
    #: A root was found and then rejected by an element's own physical
    #: consistency check. ``__inconsistent_elements__`` names them.
    INCONSISTENT = "inconsistent"
    #: The minimiser stopped improving before reaching tolerance.
    NO_PROGRESS = "no_progress"
    #: The method reported success at a non-zero local minimum of ||F||.
    RESIDUAL_TOO_LARGE = "residual_too_large"
    #: The wall-clock budget ran out.
    TIMEOUT = "timeout"
    #: An exception was raised while evaluating residuals.
    ERROR = "error"
    #: Did not converge, with no more specific reason available.
    NOT_CONVERGED = "not_converged"
    #: Nothing to solve: the network is empty or fully constrained.
    NO_UNKNOWNS = "no_unknowns"


#: Environment switch for the starting-point safety net: any value but "" or
#: "0" makes ``NetworkSolver.raise_internal_errors`` default to True, so a
#: numerical exception at the starting point raises instead of returning an
#: ERROR result. The test suite sets it (python/tests/conftest.py) so the net
#: can never hide a bug there; a stress harness can set it to stop at the first
#: finding, or leave it off and read ``__caught_exceptions__``.
SOLVER_STRICT_ENV = "COMBAERO_SOLVER_STRICT"

#: Exceptions a physical-but-extreme state can raise from the property and
#: closure layer (C++ std::runtime_error -> RuntimeError, std::invalid_argument
#: -> ValueError). TypeError, AttributeError, KeyError, IndexError are code
#: bugs, never states: they always raise.
_STATE_EXCEPTIONS = (RuntimeError, ValueError, ArithmeticError)

# A FuelBoundary's combustor with less oxidizer than this [kg/s] has nothing
# to burn with (#892). With every flow vanishing, the Tt row is met by an
# undetermined state, so such a "root" is refused, never returned.
_FUEL_MIN_OXIDIZER_FLOW = 1e-9


@dataclass
class _FuelStart:
    """A fuel controller's start (``_fuel_guess``), kept by the solver for
    the diagnosis of the solve it starts; never on the user's node, which
    other solvers of the same network share."""

    #: The oxidizer at the start state [(m_dot, Tt, Y)].
    oxidizer: list[tuple[float, float, list[float]]] = field(default_factory=list)
    #: Why the start could not be put on the requested branch, if it could not.
    note: str = ""


# A stream entering a candidate fuel-only node whose mass flow is at most this
# fraction of the node's total positive inflow is treated as absent (#1444 /
# #1466 review). Using strict ``m > 0.0`` admitted solver round-off flows
# (e.g. a closed dividing-tee branch at -8.6e-12 kg/s against a 2.1e-3 kg/s
# fuel leg on split (4.6, 1200, 30), ratio 4.1e-9), causing _fuel_only_nodes
# to drop a fuel plenum and Stage 2 to leave a merging tee's fuel leg at the
# Stage 1 flow.
# - Measured lower edge: on split (4.6, 1200, 30)'s default Stage 1 path the
#   round-off ratio is 4.11-4.15e-9 across input nudges (1e-9 drops f1, 1e-8
#   keeps it). 1e-7 sits ~24x above 4.1e-9. The round-off magnitude is
#   path-dependent (-2e-15 to +8.6e-8 kg/s from perturbed Stage 1 starts),
#   but _solve_fuel_fixed_staged always runs Stage 1 from _build_x0()'s
#   default start, so the default path's value is the one that governs.
# - Scan over split (48 pts), serial (48 pts), #1444 core (108 pts), and
#   stress fuel_controller 0:180 (100 converged seeds, _fuel_inflows diffs vs
#   0.0): 0.0..1e-10 split 29/48, 1e-9 split 30/48, 1e-8..1e-3 flat plateau
#   (split 31/48, serial 48/48, #1444 core 108/108, #1444 wide 504/504 at
#   1e-7, 0 _fuel_inflows diffs across 1e-14..1e-6 on fuel_controller 0:180).
# - Upper edge is a definition, not a measurement (grids are flat through
#   1e-3): a genuine air bleed at 1e-4 of a fuel plenum's flow (1e-6 kg/s
#   into 0.01 kg/s fuel, ratio 9.999e-5) must keep the plenum out of
#   _fuel_only_nodes. Valid window: [1e-8, 1e-4) (passes at 1e-8 and 1e-5;
#   fails at 1e-9 and 1e-4). Pinned in test_fuel_staged_seed_1444.py.
_FUEL_STREAM_REL_TOL = 1e-7

# A fuel controller's target proven unreachable before the solve (#1114) must
# lie at least this far [K] outside the window its fixed oxidizer allows; one
# at the window's ends is left to the solve. The smoothing at zero fuel moves
# the combustor's Tt by under 1e-5 K (stress fuels, 300-900 K).
_FUEL_PROOF_MARGIN_K = 0.1

# Two PressureBoundary total pressures closer than this, relative to the
# larger, drive no flow (#1004, the fraction-loss check's "driven" rule). The
# values are the user's inputs, so equal ones are equal floats; the tolerance
# only absorbs a unit round trip in the GUI (bar or psi to Pa: ~1e-16
# relative) and is far below any drive a network means: 1e-9 of 1 bar is
# 1e-4 Pa.
_FRACTION_DRIVE_PT_RTOL = 1e-9

# A node's Q_withheld below this fraction of the heat given is the rounding
# of m * (1/m), not heat withheld: reported as 0.0. The real fade below the
# 1 mg/s uptake floor passes it within 4e-7 (relative) below the floor
# (6e-12 at m = 0.999999 mg/s), so only heat at that level is dropped.
_WITHHELD_RTOL = 1e-12

#: Default wall-clock budget [s] (``NetworkSolver.homotopy_budget``) of the
#: Newton-homotopy last retry (#642), within the
#: caller's timeout. Inside the solver its stress rescues took 1.2-4.2 s; every
#: solve that does not converge pays it -- unbounded, a junction scorecard with
#: expected failures went from 8 s to 106 s (10 s: 87 s).
NEWTON_HOMOTOPY_BUDGET = 5.0
#: Its cap when the boundary-condition ramp follows (#1018). Its stress
#: rescues take under 2 s (random 60, 91, 136: 0.5-1.8 s for the whole
#: solve); the 5 s it spent on draws it did not rescue was what the ramp then
#: lacked to finish random 119 within the harness's 20 s. Not 2 s: a step's
#: timeout is the cap's remainder, and a solve runs its LM fallback only with
#: more than 2 s left, which random 91's last step needs.
NEWTON_HOMOTOPY_BUDGET_BEFORE_RAMP = 3.0

#: Boundary-condition ramp retry (#642, ``NetworkSolver.bc_ramp_retry``): the
#: gentle end it first solves cold, halved down to BC_RAMP_LAM_MIN until one
#: does, and its solve cap. On the stress random draws the homotopy left
#: unsolved it rescued 3 of 21 in 6-12 solves (15-34 s).
BC_RAMP_LAM0 = 0.05
BC_RAMP_LAM_MIN = 1.0e-3
BC_RAMP_MAX_SOLVES = 40

#: Name suffix of a recirculation tear node's Tt unknown (#1451):
#: ``<node id>.Tt_loop``, the node's mixed Tt as every node that takes gas
#: from it reads it (#1532); its row closes it on the Tt the pass derives.
TEAR_SUFFIX = ".Tt_loop"

#: Resistance-network cold start (``NetworkSolver.resistance_seed``): the
#: damped fixed-point iteration's cap and relaxation, the flow floor [kg/s]
#: that keeps a zero-flow element's conductance finite, and the fraction of
#: the network's smallest resistance a lossless connection gets. On 160
#: stress random draws it took the cold path from 67 to 110 converged.
SEED_MAX_ITER = 200
SEED_RELAX = 0.5
SEED_MDOT_FLOOR = 1.0e-4
SEED_LOSSLESS_FRACTION = 1.0e-2
#: An impingement gap's losses depend on its flows, and where some rows blow and
#: others drink the iteration above can go round in circles: past this many
#: steps it is damped more (#1684). Of 760 arrays fed at one end 118 ran out of
#: steps without; 19 do with 0.75, 12 with 0.8, 7 with 0.85, 4 with 0.9 and
#: 0.95, which take 7 and 33 % more steps. From 10 to 100 steps before it
#: changes nothing but the work; ordinary arrays are done by 50.
SEED_GAP_STEPS = 50
SEED_GAP_RELAX = 0.85
#: Passes that re-fit a compressible element's seed K to the flow its own
#: kernel passes at the seed's pressures (#971), and the change in ln K under
#: which they stop.
SEED_COMPRESSIBLE_PASSES = 4
SEED_COMPRESSIBLE_RTOL = 0.05
#: Passes of the start's own temperatures (_seed_temperatures, #1652): each
#: re-solves the flows with them. 0 passes solve 353 of 378 networks (liners,
#: station chains, stress families), 1 to 8 all 356, within 0.4 % of the same
#: evaluations.
SEED_TEMPERATURE_PASSES = 3
#: Seed flux, as a fraction of the sonic flux at the upstream Pt, from which
#: an element's seed K is re-fitted to its compressible kernel (about M 0.2).
SEED_COMPRESSIBLE_FLUX_GATE = 0.3
#: Times a fraction loss may change state in the seed's Picard loop (ratio or
#: resistance; #989) before it keeps the one it is in.
SEED_FRACTION_MAX_SWITCHES = 8
_SEED_NODE_TYPES = (
    PlenumNode,
    MomentumChamberNode,
    CombustorNode,
    PressureBoundary,
    MassFlowBoundary,
    WallNode,
)

#: At most this many exceptions keep their full record per solve; the rest are
#: counted (``__caught_exception_count__``).
_MAX_CAUGHT_RECORDS = 50

# Evaluations after which an attempt at an impingement gap fed at both ends above
# its supply stops, for the climb of the lower end to go next (#1610); it may
# crawl on for over 1,000. Of 730 arrays all solve with 60 to 400, 726 with 40,
# and with 400 they take 2 % more evaluations than with 200 (#1684).
GAP_ATTEMPT_MAX_EVALS = 200

#: RESIDUAL-ROW-SCALING check (``NetworkSolver.check_row_kinds``): a row's
#: units are those of the unknown family carrying an EXACT unit coefficient,
#: | |J_ij| - 1 | <= this. A residual written X - f(...) carries +-1 on its
#: own unknown (a Pa row on a pressure, a kg/s row on a flow). The first
#: rule, any coefficient in [0.5, 2], took a coincidental gain for one: a
#: 1 um compressible crossflow segment's kg/s row has dm/dPt ~ 1.7 kg/(s Pa)
#: and no flow coefficient near 1, and read as Pa. Exact, on 349k suite rows
#: and 5.5k stress rows (tmp/band_sum.py): 0 false DISAGREE at any tolerance
#: from 1e-1 to 1e-9, and more rows decided than the band (unclear 2.5k ->
#: 0.5k on the suite).
_ROW_KIND_UNIT_TOL = 1e-3

#: A success must have a root within one Gauss-Newton step (#1432). At the
#: returned x, dx the least-squares step in the solve's scaled variables
#: (rows / D_f, columns * D_x), each row's leftover |F + J dx|_i is measured
#: against that row's own terms, sum_j |J_ij x_j| (an orifice's flows, a
#: node's through-flow), floored at _ROOT_REACH_ROW_FLOOR of its global
#: scale D_f; the largest of these must be at most _ROOT_REACH_TOL.
#: - At a root, even a singular one, F lies in J's range and the leftover is
#:   0; at a minimum of |F| that is no root (J^T F = 0, F != 0) it is the
#:   imbalance. An orifice into a MassFlowBoundary at k times its choked flow
#:   has none and reads (k - 1) / 2: 5e-4 at k = 1.001, 0.2 at 1.5.
#: - Neither |F| nor the step separates them: an orifice row off by 1.7 times
#:   its own flow sat 4e-8 (step) from its root (stress jet_chain 15), and
#:   the past-choking points have steps of 4e-16.
#: - Row-local, not global: with D_f alone a mass row is judged against the
#:   network's median flow, and a 0.5 mm orifice past choking beside a 20 mm
#:   main path read 4e-6 at 17 % imbalance (review of #1433). Locally it
#:   reads (k - 1) / 2 like any other.
#: Scan (suite 30,503 and stress 3,664 checks, families x seeds 0-119, and 17
#: false successes; every accepted solve logged):
#: - floor 1e-6: genuine roots at most 4.1e-6 (an effusion liner at zero
#:   flow); false at least 5e-4. 1e-7 / 1e-8 lift that liner to 4.1e-5 /
#:   4.1e-4. A branch whose own terms lie below the floor is judged against
#:   the floor: from 3e-5 the 0.5 mm branch at k = 1.001 (own scale 1.65e-5)
#:   passes, and a branch below about 1e-10 of the main flow is missed at any
#:   k (review of #1433).
#: - tolerance 1e-4: between 4.1e-6 and 5e-4. It is the imbalance a point
#:   with no root may carry and pass.
#: One inner solve at scaled |F| = 16 (stress random 68, rank 27 of 31) reads
#: 1.1e-4 and is rejected; its top-level solve fails on main as well.
#: test_root_reach_1432.py binds the upper edges (floor 3e-5, tolerance
#: 1e-3 fail); the lower edges (1e-8, 1e-6) change no suite verdict.
#: Not caught: a point just past a choke's kink with a full-rank J. The
#: linear model reaches zero across the kink where the flow goes flat
#: (#1434: an orifice chain into a MassFlowBoundary at 1.001 times choked,
#: its row off by 1.4e-3 of its flow).
_ROOT_REACH_TOL = 1e-4
_ROOT_REACH_ROW_FLOOR = 1e-6

#: Maximum per-row scaled residual max |F_i / D_f(x)[i]| accepted on a
#: converged solve, and the tight xtol used for a single hybr polish fallback
#: when up to _NEWTON_POLISH_STEPS exact-Jacobian Newton steps leave a candidate above it (#1462).
#: - hybr reports success on its trust-region step test (delta <= xtol |x|) and
#:   never checks |F|. When the scaled Jacobian is ~1e9 (a crossflow segment
#:   at a 1e-3 Pa drive on 20 bar, stress jet_chain 8 and 15) the step test
#:   stops at max |F / D_f(x)| = 1.35-1.72 while unscaled |F| = 1.3e-4..2.6e-4
#:   passes _RESIDUAL_TOL (1e-3) and the exact linear model passes
#:   _root_unreached.
#: - The gate evaluates D_f at the candidate point x (via
#:   _build_residual_scales(x)), not at x0, so acceptance is start-independent;
#:   the solve itself keeps inv_D_f from x0.
#: - This is an accuracy demand, not a gap between real and false roots:
#:   on main (640 stress draws, 580 successes), s_sol = max |F / D_f(x)| is
#:   continuous across 1e-5..1e-3 (480 <= 1e-6, 60 in (1e-6, 1e-5], 13 in
#:   (1e-5, 3e-5], 9 in (3e-5, 1e-4], 4 in (1e-4, 3e-4], 3 in (3e-4, 1e-3],
#:   11 > 1e-3), and every premature stop polishes to a root.
#: - Polish strategy: up to _NEWTON_POLISH_STEPS exact-Jacobian Newton steps (accepted only when
#:   |F| <= _RESIDUAL_TOL and s_sol strictly falls), then one tight-xtol hybr
#:   pass only if still above tol. Across all 640 stress draws at 1e-5,
#:   44 / 47 polished draws (94%, 63 Newton steps total) reach <= 1e-5 with
#:   Newton alone; only 3 draws (jet_chain 8, bleed_station 28, bleed_station
#:   15) fall through to hybr polish.
#: - Polish xtol scan (hybr fallback, all 41 main successes with s_x0 > 1e-5):
#:   - 1e-10: 41/41 ok (4-14 evals), worst s = 1.08e-5 (jet_chain 8).
#:   - 1e-12: 41/41 ok (4-25 evals), worst s = 1.63e-6 (jet_chain 20).
#:   - 1e-14: 18/41 hit MINPACK's "xtol is too small" (ok=False, 5-26 evals).
#: - Tolerance scan under solution scales (640 draws, --jobs 5):
#:   - 1e-6..1e-4: 0 verdict changes vs main; at 3e-4 and 1e-3, random 30
#:     flips from converged to no_progress (homotopy rung path change).
#:   - At 1e-5 with Newton + hybr polish on top of main 2c80498b (2x2
#:     interleaved A/B vs gate off, --jobs 5): 0 verdict changes (580/580 ok,
#:     max s_sol = 9.57e-6), total summed time +0.64% (313.14 -> 315.14 s,
#:     down from +2.8% with hybr-only polish), impingement +4.3% (26.24 ->
#:     27.37 s, down from +24% with hybr-only; impingement 18 +11.9%, 28 +8.2%,
#:     15 +13.1%, 16 +11.4%), jet_chain +1.5%, random +0.8%.
#: - Edge bindings in test_scaled_acceptance_1462.py:
#:   - Upper edge (> 1e-5): series 4 (1.88e-5) fails at >= 3e-5; random 5
#:     (1.79e-4) fails at >= 3e-4.
#:   - Lower cost/path edge (< 1e-5): jet_chain 8 (6.52e-7 after primary
#:     polish) spills into LM fallback below 6.52e-7 (fails at 6e-7, 4e-7).
#:   - Lower verdict edge: at <= 1e-8, genuine roots jet_chain 14, 15, and 20
#:     are demoted to RESIDUAL_TOO_LARGE even after LM fallback.
_SCALED_ACCEPT_TOL = 1e-5
_SCALED_POLISH_XTOL = 1e-12
#: Damped Newton steps that finish a solve whose method stopped on its step
#: above a tolerance (_newton_finish, #1652), and halvings of each. A row is
#: kinked where its duct chokes: there every step is halved and |F| falls by 2.
#: Guards only, the steps end where |F| stops falling. Scans: steps 0, 1, 2, 4,
#: 8, 16, 32, 64 leave 27, -, -, 26, 26, 25, 25, 25 of 380 networks unsolved,
#: the same evaluations from 24 on; stress series 67 needs 8, a chain with
#: every duct at Mach 1 needs 16. Halvings 1, 2, 4, 8, 16: series 67 needs 2.
_NEWTON_FINISH_STEPS = 32
_NEWTON_FINISH_HALVINGS = 8
#: Exact-Jacobian Newton steps tried before the hybr polish (#1462). Scan
#: over the 640 stress draws (as scripts/stress/run.py solves them, 4 procs):
#: verdicts are the same at every count (580 ok, 598 converged, 0
#: unexpected); draws falling through to hybr: 47 at 0 steps, 9 at 1, 4 at
#: 2, 3 at 3 and 5 (the plateau starts at 3; jet_chain 15 needs the third
#: step); summed time 293.8 s at 0, 288.2-288.4 s at 1-5 (impingement 28.4
#: -> 24.0-24.1 s, impingement 18 2.56 -> 1.61 s). Bound by
#: test_newton_polish_steps_* in test_scaled_acceptance_1462.py.
_NEWTON_POLISH_STEPS = 3

#: A probe whose fuel flow is below this fraction of its combustor's
#: throughput (the summed |flow| of the combustor's own mass row),
#: or above its inverse, is refused as unphysical (#1115).
#: - No root is excluded. Above: at a root the fuel is part of the flow
#:   through its combustor. Below: a fuel fraction f raises Tt by about
#:   f LHV / cp, a few hundred f times Tt, so a root below 1e-16 would need a
#:   target within ~1e-13 Tt of the Tt with no injected fuel: inside the
#:   round-off of Tt itself, next to the targets at or below it that are
#:   refused ("no combustion operating point exists").
#: - Without it the ln(m_dot) column (m dTt/dm) vanishes far below: on stress
#:   fuel_controller 8 a step onto the flat rich side sent hybr to
#:   m = 1e-75 kg/s, then to ln(m_dot) = 1e3 (exp overflows) and NaN, and
#:   the solve converged only through the incompressible warm-start retry.
#: Scan (stress fuel_controller seeds 0-299; "direct" = converged without a
#: retry; 201 converge at every value up to 1e-4):
#: - off: direct 198, 175 overflow probes, seed 22 refused for the wrong
#:   reason. Both bounds: 1e-50 direct 200, 1e-16 and 1e-4 direct 201, all
#:   with 0 overflow probes.
#: - Lower bound only: 1e-300 and 1e-200 leave seeds 8 and 22 as off; 1e-100
#:   frees 22 but not 8; 1e-50 to 1e-4 are flat (direct 200). 1e-3 refuses
#:   genuine lean H2 roots (fuel ~1e-3 of the throughput): three
#:   rich_no_root seeds no longer find the lean root they report; 1e-2 loses
#:   54 of the 201 converged solves.
#: test_fuel_flow_floor_1115.py binds both edges (1e-100 and 1e-3 fail).
_FUEL_FLOW_FLOOR_REL = 1e-16

#: Methods whose own success test is on |F| alone (scipy's nonlin family,
#: f_tol 6e-6 on the scaled residual, and df-sane). |F| does not bound the
#: error in an unknown the residual sees only weakly: with a fraction loss
#: (m_ref) in parallel with a lossless link, its flow enters its own row as
#: m^2, and krylov stopped at |F| = 4.9e-6 with that element carrying 15 % of
#: the through flow where the root has none (#1427). hybr and lm test the step
#: as well (xtol), so their answer is the one these methods' success hands on:
#: see the hybr finish in ``_solve_impl``.
_RESIDUAL_ONLY_METHODS = frozenset(
    {
        "broyden1",
        "broyden2",
        "anderson",
        "linearmixing",
        "diagbroyden",
        "excitingmixing",
        "krylov",
        "df-sane",
    }
)


class RowKindMismatchError(TypeError):
    """A residual row's declared units disagree with its Jacobian
    (RESIDUAL-ROW-SCALING). A code bug, raised by strict solves only."""


def _classify_solver_message(message: str) -> SolveOutcome:
    """The one place SciPy's free-text failure message is interpreted."""
    text = (message or "").lower()
    if "not making good progress" in text:
        return SolveOutcome.NO_PROGRESS
    return SolveOutcome.NOT_CONVERGED

    pass


class SolverStallError(SolverTimeoutError):
    """Raised when a solve phase's best residual plateaus far from the root.

    Subclasses SolverTimeoutError so every existing handler treats it as
    "this phase is over, keep the best iterate". In the hybr phase the
    LM fallback then runs with all the remaining budget instead of
    waiting for hybr to burn its fixed share; in the LM fallback phase
    the primary attempt fails fast so the outlet-referenced warm-start
    auto-retry gets the budget instead of a doomed LM grind.
    """

    pass


# Stall-handover tuning. Validated offline against recorded convergence
# histories (tmp/stall_detector_sim.py) and live (tmp/stall_handover_
# verify.py, 2026-07-05): with a 5 s window and a 10% relative-improvement
# floor the detector fired at 15.5 s on a 16 kg/s 20 bar 5-tee network
# where hybr plateaus at |F| ~ 1e4 and LM-from-cold converges in ~6 s
# (103.5 s -> 23.0 s total), and never fired on networks where hybr
# converges steadily (one-tee 0.4, 5-tee 0.18). The far-from-tolerance
# gate (100x tol) exists because slow-but-steady grinding NEAR the root
# is not a stall: the outlet-ref seeded retry on the 5-tee at 0.18 kg/s
# crawls at |F| ~ 1e-2 for a while and then converges -- cutting it over
# to LM (which cannot finish that network) turned a success into a
# failure during live verification.
_STALL_WINDOW_S = 5.0
_STALL_MIN_REL_IMPROVEMENT = 0.10
_STALL_FAR_FACTOR = 100.0
# Below the far gate a crawl is not a stall, but a DEAD plateau is: the best
# |F| not improved at all over this many windows. The 5-row hot impingement
# array (#605) parks LM at |F| = 0.0718, just under the gate, with not one
# better point in 175 s; it was only caught when its plateau happened to sit
# at 0.138, above it. Faster thermo moved it below (#626).
_STALL_DEAD_WINDOWS = 3
# ... and a CRAWL is: under this relative improvement across those windows.
# With the duct heat transfer at the duct's static state (#636) the same array
# no longer parks dead but creeps, 0.5% every 3 s at |F| ~ 0.075 (1.7% per
# 15 s), for 200 s of LM before the warm-start retry solved it in 0.3 s. LM
# converging near a root is quadratic, orders of magnitude faster than this.
_STALL_NEAR_MIN_REL = 0.05
# Far from the root a crawl that beats the 10% floor is not a stall either,
# but it can still never arrive: LM on the jobson1955 jet_chain stress net
# improves just over 10% per 5 s at |F| ~ 2 and times out at 20 s, while the
# warm-start retry solves it in 6 s (#864). So far from tol, a phase also
# hands over when the time to tol projected from its log-rate over the window
# exceeds _STALL_PROJ_FACTOR x the attempt's remaining budget (or a fixed
# horizon without a timeout). Measured on 14 stress families x 80 seeds under
# both orifice models plus the audit set: no success lost, one gained, 2-3%
# less time; a 2.5 s window lost one, so the window stays at 5 s.
_STALL_PROJ_FACTOR = 3.0
_STALL_PROJ_HORIZON_S = 60.0
# The stall rules are checked every this many evaluations of a solve.
_STALL_CHECK_EVERY = 10
# A propagation's lagged states are settled when a pass returns them to this:
# T (relative), Y (absolute) and wall-node flow (relative).
_LAGGED_SETTLE_TOL = 1e-13
# A wall loop that overshot balances its heat at fixed coefficients until a
# step moves no lagged Tt by more than this share, then goes on by Newton
# (NetworkSolver._propagate_states, #1649). Scanned on 1,200 loops (15 wall
# layouts, 1e-3 to 5 m^2, 1e-8 to 1e-4 kg/s): all settle from 0.5 to 1e-4, in
# 14.9 / 15.0 / 15.0 / 15.1 / 15.2 / 15.4 / 16.1 thousand passes at 0.5 / 0.2 /
# 0.1 / 0.05 / 0.02 / 0.005 / 1e-4. After a single balance step 404 instead of
# 205 of 8,400 evaluations of random networks fail.
_BALANCE_HANDOVER = 0.05
# Such a loop is settled when its Newton step is, and its last pass came back
# to what it read but for this (relative Tt): the rounding of a gain of up to
# 1e5. Of 333 loops settled so the largest was 5e-10; a state 1.0 off, whose
# step a slope of 1e14 made vanish, passed without it.
_BALANCED_PASS_TOL = 1e-6


def _balanced_loop_settled(change: float, step: float) -> bool:
    """Whether a balanced loop is at its fixed point: by the Newton ``step``
    from its last pass, whose own ``change`` need only be small."""
    return change < _BALANCED_PASS_TOL and step < _LAGGED_SETTLE_TOL


# Far from the root a phase also stalls when its best |F| improves by less
# than _STALL_COUNT_MIN_REL over its last _STALL_COUNT_EVALS evaluations
# (_stall_by_count, #1515). The time rules let a crawl run as many evaluations
# as fit in their windows, which depends on the machine: with the solver's
# clock frozen (a machine of unbounded speed) the effusion stress draw 19's LM
# fallback sat flat at |F| = 1.75 for 3,629 evaluations, where the scan
# machine's (Apple arm64) 5 s window ended it at 590. The windows stay for
# genuinely slow evaluations.
# Scan, 16 stress families x seeds 0:60 (960 draws), against main: outcome and
# root per draw.
# - Outcomes change only at N = 50 and 75 (f = 0.01) and N = 100 (f = 0.1),
#   all on legacy_tee 40, whose hybr stalls for ~100 evaluations near its
#   600th before it converges. The 14 other points (N 150 to 1000, f 0.001
#   to 0.3) change none. On that draw alone: at f = 0.03 N = 75 cuts it and
#   N = 100 does not; at N = 200 f = 0.5 cuts it and f = 0.3 does not. Those
#   two edges hold by the check cadence, not by margin (review of #1515): at
#   N = 100 three evaluations near the 701st have no gain over 100, and at
#   N = 200 two near the 904th gain 0.2989, but none falls on a 10th
#   evaluation. So the true edges are N just above 100 and f just below 0.3;
#   (200, 0.03) keeps 2x in N and 10x in f from them.
# - The rule pre-empts the two stops the scan machine's time rules make
#   (effusion 19 at 590 evaluations, tee3 28's crawl, 0.13 % per 200, at
#   504) for N <= 400 and f >= 0.003. At N = 500 the crawl is cut only at
#   514, after that machine's time rule; at f = 0.001 it is not cut.
#   Since #1263 tee3 28 no longer crawls; tee3 31's crawl holds the same two
#   edges: cut at 279, 479 at N = 400, 579 at N = 500, 419 at f = 0.003, 529
#   at f = 0.001. Since #1535 effusion 19 does not stall; bleed_station 26's
#   LM fallback, cut at 228, pins the first stop (1,253 evaluations uncut).
# - So the plateau is N in [100, 400] (at f = 0.03) and f in [0.003, 0.3]
#   (at N = 200); 200 and 0.03 are their log-middles. At (200, 0.03) the
#   rule fires on 9 of 960 draws, all with the outcome and root of main;
#   residual evaluations fall by 3.5 % (164,844 to 158,925 and 159,101 on
#   two runs; draws that end at the 20 s timeout vary).
#   test_stall_count_rule_1515.py fails off the plateau.
_STALL_COUNT_EVALS = 200
_STALL_COUNT_MIN_REL = 0.03
# A heated node's share of its heat taken up (cb.mixer_heat_per_unit_flow) is
# 1 at or above MIXER_HEAT_MDOT_FLOOR and 0 when stagnant. A root strictly
# between, by more than this, sits in the fade below the floor: one the fade
# made (in a driven net, the hotter the node the less it flows), not the
# network's. A dead end's root takes up < 1e-12 of its heat (#626).
_HEAT_FADE_TOL = 1e-6
# A wall's heat to a stream is at most what its flow times its heat capacity
# can take, so heat per flow stays finite however little flows, and the mixer's
# fade below MIXER_HEAT_MDOT_FLOOR has no reason there: it left rows that stand
# nearly still hundreds of kelvin short of their wall (#1675). That heat is
# taken up whole down to this flow [kg/s], then as the cube of the flow. Heat of
# the array of #1675 at 50 Pa against 1e-15: 2e-4 off at 1e-8, 2e-6 at 1e-10,
# 2e-8 at 1e-12; flows, evaluations and time are the same from 1e-8 to 1e-15.
# Below 1e-12 the partials of a mix of several streams are 0 (kMixerNoFlowBand).
_WHOLE_HEAT_MDOT = 1e-12
# The mean temperatures of a set's streams are settled to this part of its hottest
# gas. Outlets of 40 random networks of ducts against 1e-14, and evaluations of a
# set: 1e-2 K and 2.8 at 1e-4, 2e-4 K and 3.5 at 1e-6, 1e-6 K and 4.1 at 1e-8, 1e-8 K
# and 4.6 at 1e-10, 2e-10 K and 5.1 at 1e-12, with no difference in time.
_MEAN_TOL = 1e-12
# Looks at a set's state before it is given up, a safety bound: 5 on average and 13
# at most in 18,000 random sets of 1 to 5 ducts, 75 at most in 5,900 made for hot gas
# cooled through transition, where single tubes take up to 25 (20 refused 1 of 600).
_MEAN_STEPS = 100
# Bisections once the error turned between two points. Those 600 tubes come to the
# same answers from 0 to 40 (7.0 to 7.3 looks); a narrower least error needs some.
_MEAN_HALVINGS = 20
# Off the middle one of three solutions, as a part of the way to the inlet: the same
# answers from 1e-6 (31 looks at most) to 0.1 (16).
_MEAN_NUDGE = 1e-3
# Where no step helps any more it is the rounding, if no larger than this: gases that
# all but rest and see only each other have a common temperature with a rounding of up
# to 6e-7 of it in rows of walls and 8e-5 in rings of both arrangements (12,000 sets
# at 1e-22 to 1e-8 kg/s). At 1e-5 three of these were refused, at 1e-8 a third of the
# starts of ducts at rest side by side. Above it the point is: its heat would be that
# of no state.
_MEAN_OFF = 1e-4
# An element whose ends' Pt agree to this share has no drive (_gas_at_rest,
# #1637). Loops at rest agree to 8e-13 or better (orifices of 1 mm to 20 cm, 2
# and 30 bar, 350 nudged starts); the drives of a real flow through 1 um holes
# were 1e-2 there. The same loops are found from 1e-12 to 1e-3;
# _FRACTION_DRIVE_PT_RTOL's value and meaning.
_NO_DRIVE_PT_RTOL = _FRACTION_DRIVE_PT_RTOL
# A compressible momentum chamber's closure Pt = P0(P, T0, |m|/A) had two
# static roots for one (Pt, m): the subsonic one and a supersonic one below the
# sonic P*. No element here accelerates a stream past Mach 1 (a constant-area
# channel chokes at 1; an orifice discharges at a static P there), so a
# chamber on the supersonic root was an artifact of the root finder, not a
# flow. Since #788 the closure is continued past P* so that each Pt has one
# root; a chamber past its sonic point (Mach above 1 by more than this) has a
# Pt below the sonic Pt* of its flux: a choked-bounded junction, or refused.
_SUPERSONIC_CHAMBER_TOL = 1e-6


def _flush_trace_entries(jac: np.ndarray) -> np.ndarray:
    """The scaled Jacobian for MINPACK, trace entries flushed to 0.

    lmder detects a singular Jacobian by an EXACT zero on R's diagonal
    (lmpar's nsing test) and otherwise divides by that pivot. A column that is
    singular but for an entry at the underflow level passes the test with a
    pivot of ~1e-308; Q^T F / R_jj overflows to inf, the step to NaN, and the
    trust radius it updates (delta = pnorm / 0.5) becomes NaN for good: every
    later iterate is NaN (#1020). hybrj's dogleg has the same guard: it
    replaces only an exactly zero R_jj (by eps times the column's largest R
    entry), so the Gauss-Newton step overflowed, alpha = delta / inf = 0 times
    inf gave a NaN step and delta went NaN (#1027). The pivot is in the
    Jacobian hybrj has just requested, not in a Broyden-updated R. An entry
    below eps times its column's largest is below the column's own Householder
    rounding (QR is backward stable column by column), so zeroing it changes
    nothing QR can resolve and lets lmpar take its rank-deficient branch and
    dogleg its zero-pivot guard. The case: an effusion plate whose
    McGreehan-Schotsch crossflow Cd = exp(-Rv^n) underflows at a far iterate,
    so the only row that sets a chamber's pressure level carries derivatives
    of 1e-308.
    """
    col_max = np.max(np.abs(jac), axis=0)
    trace = np.abs(jac) < np.finfo(float).eps * col_max[None, :]
    if np.any(trace & (jac != 0.0)):
        jac = np.where(trace, 0.0, jac)
    return jac


def _stall_detected(
    samples: list[tuple[float, float]],
    window: float = _STALL_WINDOW_S,
    min_rel: float = _STALL_MIN_REL_IMPROVEMENT,
    tol: float = 1e-3,
    far_factor: float = _STALL_FAR_FACTOR,
) -> bool:
    """Return True when the best-|F| trace has plateaued far from the root.

    Phase-agnostic: used for both the hybr phase and the LM fallback
    phase (the LM phase feeds phase-relative times so the grace period
    applies from the start of the phase, not the solve).

    ``samples`` is the per-eval history of ``(t_elapsed_s, best_norm)``
    with best_norm non-increasing. Stall = the newest best norm is still
    far above tolerance (``> far_factor * tol``) and improved by less
    than ``min_rel`` relative to the best norm from ``window`` seconds
    ago; or, nearer the root, it has improved by less than
    ``_STALL_NEAR_MIN_REL`` over ``_STALL_DEAD_WINDOWS`` windows (a dead
    plateau or a crawl).
    Histories shorter than the window never stall (grace period).
    """
    if not samples:
        return False
    t_now, best_now = samples[-1]
    if t_now < window:
        return False
    if best_now <= far_factor * tol:
        # Near the root: a dead plateau or a crawl over several windows.
        t_dead = t_now - _STALL_DEAD_WINDOWS * window
        if t_dead < 0.0:
            return False
        for tv, bv in reversed(samples):
            if tv <= t_dead:
                return bv <= 0.0 or (bv - best_now) / bv < _STALL_NEAR_MIN_REL
        return False
    best_then = None
    for tv, bv in reversed(samples):
        if tv <= t_now - window:
            best_then = bv
            break
    if best_then is None or best_then <= 0.0:
        return False
    return (best_then - best_now) / best_then < min_rel


def _crawl_too_slow(
    samples: list[tuple[float, float]],
    remaining: float | None,
    window: float = _STALL_WINDOW_S,
    tol: float = 1e-3,
    far_factor: float = _STALL_FAR_FACTOR,
) -> bool:
    """Return True when a far-from-root crawl cannot reach tol in time.

    ``samples`` as for ``_stall_detected``. The projected time to ``tol`` is
    ``ln(best_now / tol) / r`` with ``r = ln(best_then / best_now) / window``
    the log-rate over the last window; it fires when that exceeds
    ``_STALL_PROJ_FACTOR`` x ``remaining`` seconds of the attempt
    (``_STALL_PROJ_HORIZON_S`` when the attempt has no timeout). Near the root
    (``<= far_factor * tol``) it never fires: convergence there turns
    quadratic and a log-rate projection says nothing (#864).
    """
    if not samples:
        return False
    t_now, best_now = samples[-1]
    if t_now < window or best_now <= far_factor * tol:
        return False
    best_then = None
    for tv, bv in reversed(samples):
        if tv <= t_now - window:
            best_then = bv
            break
    if best_then is None or best_then <= 0.0:
        return False
    rate = math.log(best_then / best_now) / window
    budget = _STALL_PROJ_HORIZON_S if remaining is None else max(remaining, 0.0)
    if rate <= 0.0:
        return True
    return math.log(best_now / tol) / rate > _STALL_PROJ_FACTOR * budget


def _stall_by_count(
    samples: list[tuple[float, float]],
    n: int = _STALL_COUNT_EVALS,
    min_rel: float = _STALL_COUNT_MIN_REL,
    tol: float = 1e-3,
    far_factor: float = _STALL_FAR_FACTOR,
) -> bool:
    """Return True when the best |F| improved by less than ``min_rel`` over
    the phase's last ``n`` evaluations, far from the root (#1515).

    ``samples`` as for ``_stall_detected``, one per evaluation: only their
    order is read, never their times, so the verdict is the same on every
    machine. The time rules alone let a crawl run as many evaluations as fit
    in their windows, which is set by the machine's speed. Near the root
    (``<= far_factor * tol``) it never fires, as ``_crawl_too_slow``.
    """
    if len(samples) <= n:
        return False
    best_now = samples[-1][1]
    best_then = samples[-1 - n][1]
    if best_now <= far_factor * tol or not best_then > 0.0:
        return False
    return (best_then - best_now) / best_then < min_rel


class _StallWatch:
    """One solve phase's best-|F| trace and the rules that end the phase.

    A cold attempt's hybr phase and its LM fallback each get one: hybr's
    stall hands the rest of the budget to the LM fallback, the LM fallback's
    abandons the attempt for the warm-start retry (SolverStallError). The
    rules are checked every ``_STALL_CHECK_EVERY`` evaluations of the solve:
    the two wall-clock ones (``_stall_detected``, ``_crawl_too_slow``), then
    the evaluation-count one (``_stall_by_count``).
    """

    def __init__(self) -> None:
        self.t0 = 0.0  # the phase's start, solve-relative
        self.samples: list[tuple[float, float]] = []  # (phase time, best |F|)
        self.fired = False

    def check(
        self,
        t_solve: float,
        best: float,
        n_eval: int,
        remaining: float | None,
        tol: float,
        clock: bool = True,
    ) -> str:
        """Record an evaluation; why the phase is over, or "" to go on.
        ``clock`` False: by the evaluation count alone."""
        self.samples.append((t_solve - self.t0, best))
        if n_eval % _STALL_CHECK_EVERY:
            return ""
        why = ""
        if clock and _stall_detected(self.samples, tol=tol):
            why = (
                f"improved less than {_STALL_MIN_REL_IMPROVEMENT:.0%} over the "
                f"last {_STALL_WINDOW_S:.0f} s"
            )
        elif clock and _crawl_too_slow(self.samples, remaining, tol=tol):
            why = f"projects past {_STALL_PROJ_FACTOR:.0f}x the remaining budget to reach tolerance"
        elif _stall_by_count(self.samples, _STALL_COUNT_EVALS, _STALL_COUNT_MIN_REL, tol=tol):
            why = (
                f"improved less than {_STALL_COUNT_MIN_REL:.0%} over the "
                f"last {_STALL_COUNT_EVALS} evaluations"
            )
        self.fired = self.fired or bool(why)
        return why


class NetworkSolver:
    """
    Orchestrates the numerical solution of a fluid flow network using scipy.optimize.root.
    Translates the graph topology into a flat array of unknowns and residuals.
    Nodes define their Pressure (P) and Total Pressure (Pt) as unknowns,
    while Temperature (T) and Composition (Y) are forward-propagated using
    topological ordering and automatic differentiation (chain-rule relay).
    """

    SUPPORTED_METHODS = [
        "hybr",
        "lm",
        "broyden1",
        "broyden2",
        "anderson",
        "linearmixing",
        "diagbroyden",
        "excitingmixing",
        "krylov",
        "df-sane",
    ]

    @staticmethod
    def _is_pressure_unknown(name: str) -> bool:
        return name.endswith((".P", ".Pt", ".P_side"))

    @staticmethod
    def _is_mdot_unknown(name: str) -> bool:
        return (
            name.endswith(".m_dot") or name.endswith(".m_dot_com") or name.endswith(".m_dot_branch")
        )

    @staticmethod
    def _to_incompressible_regime(regime: str) -> str | None:
        if regime == "compressible":
            return "incompressible"
        return None

    def _compressible_element_overrides(self) -> dict[str, str]:
        """Map compressible element IDs to their incompressible fallback regimes."""
        overrides: dict[str, str] = {}
        for elem_id, element in self.network.elements.items():
            regime = getattr(element, "regime", None)
            if not isinstance(regime, str):
                continue
            fallback = self._to_incompressible_regime(regime)
            if fallback is not None:
                overrides[elem_id] = fallback
        return overrides

    def _reference_scales(self, x0_use: np.ndarray) -> tuple[float, float]:
        pressure_vals = [
            abs(float(v))
            for n, v in zip(self.unknown_names, x0_use, strict=False)
            if self._is_pressure_unknown(n)
        ]
        mdot_vals = [
            abs(float(v))
            for n, v in zip(self.unknown_names, x0_use, strict=False)
            if self._is_mdot_unknown(n)
        ]

        ref_p_abs = float(np.median(pressure_vals)) if pressure_vals else 1.0e5
        ref_mdot = float(np.median(mdot_vals)) if mdot_vals else 1.0

        # Pressure-residual scale: use boundary DP (not absolute P)
        # to match actual residual magnitudes in pressure equations
        if len(pressure_vals) >= 2:
            p_spread = max(pressure_vals) - min(pressure_vals)
            ref_p_residual = max(p_spread, ref_p_abs * 1e-4)
        else:
            ref_p_residual = ref_p_abs * 0.01

        ref_p_residual = max(ref_p_residual, 1.0)
        ref_mdot = max(ref_mdot, 1e-6)
        return ref_p_residual, ref_mdot

    def _build_residual_scales(self, x0_use: np.ndarray) -> np.ndarray:
        """Per-row residual scales D_f, one per residual row, by the row's UNITS.

        RESIDUAL-ROW-SCALING -- the canonical description; every place that
        declares a row's units or compares Jacobians points here.

        What the solver iterates on:
            F_scaled[i] = F_real[i] / D_f[i]            (rows,    see inv_D_f)
            x_real[j]   = x_scaled[j] * D_x[j]          (columns, D_x = |x0|)
            J_scaled    = diag(1/D_f) @ J_real @ diag(D_x)
        hybr/LM accept or reject steps on ||F_scaled||, so D_f decides how
        much each equation counts.

        D_f[i] is chosen by what row i MEASURES, not by which object owns it:
            "p"    -> ref_p    [Pa]   (boundary pressure spread)
            "mdot" -> ref_mdot [kg/s] (median flow unknown)
            "T"    -> ref_T    [K]    (_reference_T_scale: an
                                       EnergyBoundary Tt_target row, #792)
        ref_p / ref_mdot is ~1e5, so a row filed under the wrong kind is
        weighted ~1e5 too heavily or too lightly and Newton stalls. This has
        happened repeatedly:
          * MPCE impulse rows filed as "mdot" (2026-07): 187 s stalls.
          * the compressible ChannelElement switched to a mass-flow residual
            (m - m_calc) while still filed as "p" (#481): 697 evaluations
            and a failed solve where 15 sufficed.

        Who declares what (in residual-row order):
          * nodes: their own rows "p", then the mass-conservation row "mdot"
            (skipped for junction ports);
          * junctions (MultiPortChamberBase): row_scale_kinds(), one per row;
          * every other element: ``residual_scale_kind``, a class attribute,
            or a property when the units follow the configuration
            (ChannelElement: "mdot" when compressible, "p" otherwise).
        There is NO default. ``declared_row_kinds`` (components.py) raises at
        network validation unless the kind is declared on the class that
        defines ``residuals`` or a subclass of it, so a subclass that rewrites
        its residual must re-declare its units. Until then a silent "mdot"
        default filed PressureLoss, AreaChange, BorderCarnotLoss (removed in 0.8.0) and Vortex
        rows (all Pa) 1e5-1e9 too heavily (#614).
        Changing an element's residual form means changing its declared kind
        in the same commit. A strict solve (the test suite) then checks every
        declaration against the Jacobian at the converged solution
        (``check_row_kinds``) and raises ``RowKindMismatchError`` on a
        misfiled row: with #616 reverted, 51 suite tests fail naming the
        element, where the suite had passed with the bug in place.

        Testing Jacobians against finite differences has the same trap: a row
        mixes kg/s and Pa columns, so compare J_ij |x_j| (scaled variables),
        never raw entries normalised by the row's largest -- that hid a 100%
        error in a Pa column next to d/dm = 1 (#481).
        """
        ref_p, ref_mdot = self._reference_scales(x0_use)
        _row_scale_kind_map = {"p": ref_p, "mdot": ref_mdot, "T": self._reference_T_scale()}
        return np.asarray(
            [_row_scale_kind_map[kind] for _owner, kind in self._row_kinds(x0_use)], dtype=float
        )

    def _reference_T_scale(self) -> float:
        """Row scale [K] of a temperature row (an EnergyBoundary Tt_target,
        #792): the spread of the boundary and target total temperatures, at
        least 1% of their largest and at least 1 K -- the temperature analogue
        of ref_p (boundary pressure spread with a relative floor)."""
        temps = [
            float(n.Tt)
            for n in self.network.nodes.values()
            if isinstance(n, PressureBoundary | MassFlowBoundary)
            and math.isfinite(float(getattr(n, "Tt", math.nan)))
        ]
        temps += [
            float(eb.Tt_target)
            for n in self.network.nodes.values()
            for eb in target_energy_boundaries(n)
        ]
        if not temps:
            return 1.0
        return max(max(temps) - min(temps), 1e-2 * max(abs(t) for t in temps), 1.0)

    def _row_kinds(self, x: np.ndarray) -> list[tuple[str, str]]:
        """(owner, declared kind) per residual row, in residual-row order.

        RESIDUAL-ROW-SCALING: the one list both the row scales and the
        strict-mode check (``check_row_kinds``) read, so the check tests
        exactly the units the solver weights by.
        """
        rows: list[tuple[str, str]] = []

        empty_ctx = EvalContext()
        for node_id, node in self.network.nodes.items():
            if isinstance(node, PressureBoundary):
                continue

            state = self._get_node_state(node, x, empty_ctx)
            node_res, _ = node.residuals(state)
            # The node's own rows are pressure rows, except the trailing
            # Tt_target rows of its EnergyBoundaries (temperature, #792) and a
            # FuelBoundary's combustor-Tt row (temperature, #892).
            n_T = len(target_energy_boundaries(node)) + (1 if isinstance(node, FuelBoundary) else 0)
            rows.extend((f"node '{node_id}'", "p") for _ in node_res[: len(node_res) - n_T])
            rows.extend((f"node '{node_id}' Tt_target", "T") for _ in range(n_T))

            # Node mass conservation equation appended in _residuals_and_jacobian,
            # unless the node is a junction port (then the MultiPortChamberBase's
            # sum-mass residual covers conservation; mass row is skipped).
            if not getattr(node, "_is_junction_port", False):
                rows.append((f"node '{node_id}' mass", "mdot"))

        from .components import declared_row_kinds

        for element in self.network.elements.values():
            # MultiPortChamberBase's rows are a MIX of pressure- and
            # mass-flow-magnitude residuals, and which row is which depends
            # on the subclass's own physics (row_scale_kinds()). The base
            # class's own impulse rows, (P_i + rho_i u_i^2) - P_jct, are all
            # PRESSURE-magnitude, followed by one sum-mass row -- but a
            # subclass with different residual physics (e.g. EjectorElement)
            # can have the opposite pattern. Classifying all N+1 rows as
            # ref_mdot (the pre-2026-07-07 behavior) over-weighted the
            # impulse rows by ref_p/ref_mdot (~1e5) in the scaled system
            # hybr/LM optimize -- the root cause of the "doomed primary"
            # stall class on MPCE networks (three-port fixture: cold hybr
            # 187 s stall -> 2.6 s clean convergence with correct scales;
            # 5-tee slow pockets and the 16 kg/s net likewise solve cold
            # with no stall handover). Getting a subclass's row types wrong
            # silently reintroduces the same class of stall, hence
            # row_scale_kinds() being a real per-subclass override point
            # rather than a hard-coded N-then-1 pattern.
            # RESIDUAL-ROW-SCALING: every element declares its rows' units
            # (row_scale_kinds() for a junction, residual_scale_kind
            # otherwise); there is no default to fall back on (see this
            # method's docstring and declared_row_kinds).
            label = f"{type(element).__name__} '{element.id}'"
            rows.extend((label, k) for k in declared_row_kinds(element))

        # Recirculation tears (#1451): Tt_loop - Tt, a temperature row.
        rows.extend((f"node '{nid}' tear", "T") for nid in self._tear_index)
        return rows

    def check_row_kinds(self, x: np.ndarray) -> list[dict[str, Any]]:
        """Each residual row's declared units against its Jacobian at ``x``.

        RESIDUAL-ROW-SCALING. A pressure row (Pa) written X - f(...) has a
        coefficient of exactly +-1 on some pressure unknown; a mass-flow row
        (kg/s) on some flow unknown. Per row, ``measured`` is the family with
        a coefficient within ``_ROW_KIND_UNIT_TOL`` (1e-3) of unit magnitude,
        when exactly one has one (a gain that only happens to be near 1, such
        as dm/dPt of a very short segment, is not exact).
        ``verdict``:
          * ``agree`` / ``DISAGREE``: measured equals / differs from declared;
          * ``unclear``: both or neither family has such a coefficient;
          * ``untestable``: the row has no pressure or no flow unknown.
        Only DISAGREE is evidence of a misfiled row; the strict solve
        (``raise_internal_errors`` / COMBAERO_SOLVER_STRICT) raises
        ``RowKindMismatchError`` on it at every converged solution. Evaluate
        at a converged ``x``: far from a root a coefficient can be off by
        orders of magnitude. Pressure unknowns are named ``.P``, ``.Pt`` or
        ``.P_*``; flow unknowns ``.m_dot*``.
        """
        x = np.asarray(x, dtype=float)
        _, J = self._residuals_and_jacobian(x)
        J = J.tocsr()
        rows = self._row_kinds(x)
        if len(rows) != J.shape[0]:
            raise RowKindMismatchError(
                f"{len(rows)} declared row kinds for {J.shape[0]} residual rows"
            )
        last = [name.rsplit(".", 1)[-1] for name in self.unknown_names]
        is_p = [s in ("P", "Pt") or s.startswith("P_") for s in last]
        is_m = [s.startswith("m_dot") for s in last]
        report: list[dict[str, Any]] = []
        for i, (owner, declared) in enumerate(rows):
            lo, hi = J.indptr[i], J.indptr[i + 1]
            has_p = has_m = p_unit = m_unit = False
            for j, v in zip(J.indices[lo:hi], J.data[lo:hi], strict=True):
                unit = abs(abs(v) - 1.0) <= _ROW_KIND_UNIT_TOL
                if is_p[j]:
                    has_p, p_unit = True, p_unit or unit
                elif is_m[j]:
                    has_m, m_unit = True, m_unit or unit
            measured = "p" if p_unit and not m_unit else "mdot" if m_unit and not p_unit else None
            if declared == "T":
                # A temperature row (#792) is written on a DERIVED Tt, never on
                # an unknown of its own, so no unit coefficient identifies it.
                verdict = "untestable"
            elif measured is not None:
                verdict = "agree" if measured == declared else "DISAGREE"
            else:
                verdict = "unclear" if has_p and has_m else "untestable"
            report.append(
                {
                    "row": i,
                    "owner": owner,
                    "declared": declared,
                    "measured": measured,
                    "verdict": verdict,
                }
            )
        return report

    def _assert_row_kinds(self, sol: dict[str, Any]) -> None:
        """Strict mode: raise if a converged solution shows a misfiled row."""
        if not (self._strict() and sol.get("__converged__") and "__x_solution__" in sol):
            return
        x = np.asarray(sol["__x_solution__"], dtype=float)
        if len(x) != len(self.unknown_names):
            return
        bad = [r for r in self.check_row_kinds(x) if r["verdict"] == "DISAGREE"]
        if bad:
            lines = "; ".join(
                f"row {r['row']} of {r['owner']}: declared {r['declared']!r}, "
                f"Jacobian says {r['measured']!r}"
                for r in bad[:10]
            )
            raise RowKindMismatchError(
                f"RESIDUAL-ROW-SCALING: {len(bad)} row(s) filed under the wrong units "
                f"({lines}). Fix the element's residual_scale_kind / row_scale_kinds."
            )

    def __init__(self, network: FlowNetwork):
        self.network = network
        # The starting-point safety net: None follows SOLVER_STRICT_ENV.
        self.raise_internal_errors: bool | None = None
        # Every exception the solve caught (start, rejected probes), with
        # where it was raised; returned as __caught_exceptions__.
        self._caught_exceptions: list[dict[str, Any]] = []
        self._caught_count = 0
        self._eval_phase = "start"
        self.unknown_names: list[str] = []
        # Mapping from node/element ID to index in the flattened x array
        self._unknown_indices: dict[str, list[int]] = {}
        # EnergyBoundary(Tt_target) heat unknowns per node (#792):
        # {node id: [(boundary, global index)]}, set by _build_x0.
        self._target_q_columns: dict[str, list[tuple[EnergyBoundary, int]]] = {}
        # Each FuelBoundary's start, set by _build_x0 (_fuel_guess).
        self._fuel_starts: dict[str, _FuelStart] = {}
        # Nodes that can receive thermal-wall heat (topology-only, set by _build_x0).
        self._wall_coupled_nodes: set[str] = set()
        self._wall_sets: dict[str, tuple[Any, ...]] = {}
        self._wall_streams: set[str] = set()
        self._gas_mixing: GasMixing | None = None
        self._wall_gaps: set[str] = set()
        # Cached (accepts_extra_Q, accepts_target_Q) per node for compute_derived_state.
        self._derived_state_kwargs: dict[str, tuple[bool, bool]] = {}
        # Elements whose residuals() / diagnostics() accept keyword eval_ctx.
        self._elem_residuals_eval_ctx: set[str] = set()
        self._elem_diagnostics_eval_ctx: set[str] = set()
        # Mapping from unknown name to global index
        self._name_to_index: dict[str, int] = {}
        # Canonical default composition (Mass Fractions)
        self._default_Y: list[float] = list(cb.species.dry_air_mass())
        self._n_species: int = len(self._default_Y)
        self._topological_order: list[str] = []
        # Recirculation tears (#1451): node id -> index of its <nid>.Tt_loop
        # unknown, and the (tear, reader) edges the propagation order cuts.
        self._tear_index: dict[str, int] = {}
        self._tear_cut_edges: set[tuple[str, str]] = set()
        self._zero_flow_feeds: dict[str, str] = {}
        # Inline MassFlowBoundaries (#1496): read ahead of the pass, they
        # lag like any node, since their state is the mix of what arrives.
        self._inline_injections: frozenset[str] = frozenset()
        # Context of the returned solve() result at final_x (#1460). Updated
        # and restored alongside _last_x and _diagnostic_data across retries,
        # cleared to None when a solve returns without derived states (before
        # solve(), pre-solve refusal, or failed start), and never written or
        # read during _residuals_and_jacobian().
        self._last_solve_ctx: EvalContext | None = None
        self._deferred_jacobian: Any = None
        # Optional initial-guess overrides keyed by unknown name; consulted
        # by _build_x0 after user-provided initial_guess dicts and before
        # the topological p_guess / mdot_guess propagators. Populated by
        # init_strategy branches (e.g. analytical_pt_prop) and cleared
        # once the solve returns.
        self._init_overrides: dict[str, float] = {}
        # Mach above which an element on an incompressible closure is
        # reported outside its validity (#588; report only).
        from .compressibility import INCOMPRESSIBLE_MACH_LIMIT

        self.incompressible_mach_limit: float = INCOMPRESSIBLE_MACH_LIMIT
        # Opt-in last retry of a cold solve that did not converge: a Newton
        # homotopy from the cold guess (#642). Off by default -- every
        # non-converging solve pays up to its budget. homotopy_budget [s] caps
        # it within the caller's timeout; None gives it all the time the
        # timeout leaves, or NEWTON_HOMOTOPY_BUDGET when there is no timeout
        # either. ``other_starts`` below has it among its starts.
        self.homotopy_retry: bool = False
        self.homotopy_budget: float | None = NEWTON_HOMOTOPY_BUDGET
        # Opt-in retry after the homotopy: continuation in the boundary
        # conditions (#642). Every pressure boundary moves from the mean of
        # their Pt to its own, every flow and heat boundary from zero to its
        # own, each step warm-started from the last. It runs in the time the
        # timeout leaves.
        self.bc_ramp_retry: bool = False
        #: Other starts of a cold solve that did not converge, within the
        #: caller's timeout (``OtherStarts``); None: none. Set, it takes the
        #: place of the two retries above, which are among the starts. The
        #: GUI, NetworkRunner and the stress harness turn it on.
        self.other_starts: OtherStarts | None = None
        #: Asked at every evaluation: is this solve needless (another start has
        #: solved), or out of time as a whole?
        self._superseded: Callable[[], bool] = _never
        # Cold start from a quadratic-resistance network solve (dPt = K m|m|,
        # mass conserved), where every element offers a seed resistance
        # (``_seed_resistance``); other networks keep the propagated start.
        self.resistance_seed: bool = True
        # solve(stall_handover=False) turns this off for the duration of the
        # call, nested solves and the wall-free seed solver included (#864).
        self._stall_handover: bool = True
        #: The attempt under way takes ``EvalContext.plain_loss_turn``.
        self._plain_loss_turn: bool = False
        # Inside _solve_gap_climb, whose first step is a cold solve of its own;
        # and whether one has failed in this (outermost) solve.
        self._in_gap_climb: bool = False
        self._gap_climb_failed: bool = False

    _SOLVE_STATE_ATTRS: tuple[str, ...] = ("_last_x", "_diagnostic_data", "_last_solve_ctx")

    def _snapshot_solve_state(self) -> dict[str, Any]:
        """Capture solver post-solve state before a retry that may be discarded."""
        return {k: getattr(self, k) for k in self._SOLVE_STATE_ATTRS if hasattr(self, k)}

    def _restore_solve_state(self, saved: dict[str, Any]) -> None:
        """Restore post-solve state after a discarded retry so it belongs to
        the returned result."""
        for k in self._SOLVE_STATE_ATTRS:
            if k in saved:
                setattr(self, k, saved[k])
            elif k == "_last_solve_ctx":
                self._last_solve_ctx = None
            elif hasattr(self, k):
                delattr(self, k)

    @staticmethod
    def _tag_eval_where(exc: BaseException, where: str) -> None:
        """Attach an evaluation location to ``exc`` without mutating the solver."""
        if where:
            with contextlib.suppress(AttributeError):
                exc._eval_where = where  # type: ignore[attr-defined]

    def _nonfinite_rows_where(
        self,
        x: np.ndarray,
        res: np.ndarray,
        row_kinds: list[tuple[str, str]] | None = None,
    ) -> str:
        """Name the residual rows carrying non-finite entries via ``_row_kinds``."""
        bad = np.flatnonzero(~np.isfinite(res))
        if row_kinds is None:
            try:
                row_kinds = self._row_kinds(x)
            except Exception:  # noqa: BLE001 -- naming only
                row_kinds = []
        owners = sorted({row_kinds[i][0] for i in bad if i < len(row_kinds)})
        return f"rows of {', '.join(owners[:4])}" if owners else ""

    @property
    def _derived_states(self) -> dict[str, tuple[float, list[float], Any]]:
        """Read-only view of the returned solve()'s derived node states from
        ``_last_solve_ctx`` (empty before solve() or after a failed start;
        never updated during ``_residuals_and_jacobian``)."""
        if self._last_solve_ctx is None:
            return {}
        return {nid: (d.Tt, d.Y, None) for nid, d in self._last_solve_ctx.nodes.items()}

    @property
    def _film_inf_states(self) -> dict[str, tuple[float, list[float]]]:
        """Read-only view of the returned solve()'s undiluted film gas states
        from ``_last_solve_ctx`` (empty before solve() or after a failed start;
        never updated during ``_residuals_and_jacobian``)."""
        if self._last_solve_ctx is None:
            return {}
        return dict(self._last_solve_ctx.film_inf)

    def _flow_components(self) -> list[tuple[list[str], list[str]]]:
        """(node ids, element ids) of each connected flow component, in the
        network's insertion order (#899). Only elements connect: a thermal
        wall, a film provider or a node a FuelBoundary names couples no flow.
        Insertion order, never a set's: a set of ids iterates by hash(str),
        which Python randomises per process (see _propagate_pressure_guess)."""
        net = self.network
        seen: set[str] = set()
        comps: list[tuple[list[str], list[str]]] = []
        for nid in net.nodes:
            if nid in seen:
                continue
            members = net._reachable_from(nid)
            seen |= members
            nodes = [n for n in net.nodes if n in members]
            elems = [
                eid
                for eid, e in net.elements.items()
                if any(n in members for n in (*e.all_source_nodes(), *e.all_sink_nodes()))
            ]
            comps.append((nodes, elems))
        return comps

    @contextlib.contextmanager
    def _component_view(self, node_ids: list[str], elem_ids: list[str]) -> Any:
        """``self.network`` as one flow component while the cold-start
        estimates are made (#899): the same node and element objects in a
        topology of their own, no walls. Topology is not re-resolved."""
        full = self.network
        sub = FlowNetwork()
        for nid in node_ids:
            sub.add_node(full.nodes[nid])
        for eid in elem_ids:
            sub.add_element(full.elements[eid])
        sub.thermal_coupling_enabled = full.thermal_coupling_enabled
        sub.film_providers = full.film_providers
        self.network = sub
        try:
            yield
        finally:
            self.network = full

    def _infer_reference_state(self) -> dict[str, Any]:
        """Derive sensible default values for unknowns from boundary nodes.

        Uses the **minimum** ``PressureBoundary`` pressure so that
        interior nodes start near the downstream end of the network,
        consistent with the previous hard-coded 1 atm default for
        low-pressure networks while giving a physically meaningful
        starting point for high-pressure ones.  Temperature and
        composition are averaged
        across all boundary nodes that carry them.  Mass-flow defaults
        to the total prescribed mass flow divided by the number of flow
        elements, counting neither a FuelBoundary (its flow is solved) nor an
        inline injection (it adds to what arrives, #1495); with none left,
        the Bernoulli reference (``_bernoulli_reference_mdot``).

        Returns a dict with keys ``'P'``, ``'T'``, ``'Y'``, ``'m_dot'``.
        """
        pressures: list[float] = []
        temperatures: list[float] = []
        compositions: list[list[float]] = []
        total_mdot = 0.0

        for node in self.network.nodes.values():
            if isinstance(node, PressureBoundary):
                pressures.append(getattr(node, "Pt", 101325.0))
                T = getattr(node, "Tt", None)
                if T is not None:
                    temperatures.append(T)
                Y = getattr(node, "Y", None)
                if Y is not None:
                    compositions.append(list(Y))

            elif isinstance(node, MassFlowBoundary):
                T = getattr(node, "Tt", None)
                if T is not None:
                    temperatures.append(T)
                Y = getattr(node, "Y", None)
                if Y is not None:
                    compositions.append(list(Y))
                # A FuelBoundary's flow is solved, not given (#892): its
                # m_dot is no flow of this solve, and counted it set the
                # reference from it (#899; then the last start's): the C3X
                # burner's cold solve 21 s, without it 15 s.
                # Nor does an inline injection set the flow's scale (#1495):
                # it adds to what arrives, which the boundaries and machines
                # drive. Counted, a 1e-5 kg/s injection into a cooled
                # compressor loop set every start flow near 1e-5 kg/s, where
                # the cooling took the loop below 0 K before the first step.
                if not isinstance(node, FuelBoundary) and not self._inline_injection(node.id):
                    total_mdot += getattr(node, "m_dot", 0.0)

        ref_P = float(min(pressures)) if pressures else 101325.0
        ref_T = float(np.mean(temperatures)) if temperatures else 300.0
        if compositions:
            ref_Y = [float(v) for v in np.mean(compositions, axis=0)]
        else:
            ref_Y = list(self._default_Y)

        n_elems = max(len(self.network.elements), 1)
        if total_mdot > 0:
            ref_mdot = total_mdot / n_elems
        else:
            ref_mdot = self._bernoulli_reference_mdot(pressures, ref_P, ref_T, ref_Y)

        return {"P": ref_P, "T": ref_T, "Y": ref_Y, "m_dot": ref_mdot}

    def _bernoulli_reference_mdot(
        self,
        pressures: list[float],
        ref_P: float,
        ref_T: float,
        ref_Y: list[float],
    ) -> float:
        """Reference mass flow for a network driven only by pressures.

        With no ``MassFlowBoundary`` that sets the flow's scale (none, or
        only inline injections and fuel boundaries), nothing tells the solver the
        scale of the flow, and this used to return a hard 0.1 kg/s. The level
        is then set entirely by the imposed pressure differences, which is
        exactly what a Bernoulli estimate reads off:

            m = A sqrt(2 rho dP)

        the same estimate ``_propagate_analytical_pt_prop`` already makes for a
        ``ChannelElement``; it was simply never made for the reference level.

        Measured on the random-boundary-condition sweep
        (``validation/junction/random_robustness.py``), over junctions driven
        by three pressure boundaries: the implied level spans 2e-3 to 36 kg/s,
        the fixed 0.1 was off by more than a decade in 27 of 60 draws, and
        replacing it with this estimate takes convergence from 80% to 93% with
        stalls falling from 18% to 3%.

        Falls back to the old constant when the network offers no area or no
        pressure spread to work from.
        """
        if len(pressures) < 2:
            return 0.1
        # Per ELEMENT, not the whole network's spread. The same step
        # `_propagate_pressure_guess` uses for its BFS: in a chain the total
        # drop is shared out, and charging all of it to one element
        # overestimates the flow by roughly the square root of the chain
        # length. Measured: the global spread broke a bypass scenario that
        # converges either side of this change.
        n_elems = max(len(self.network.elements), 1)
        dp = float(max(pressures) - min(pressures)) / n_elems
        if dp <= 0.0:
            return 0.1
        areas = [
            float(a)
            for a in (
                getattr(obj, "area", None)
                for obj in (*self.network.nodes.values(), *self.network.elements.values())
            )
            if a is not None and float(a) > 0.0
        ]
        if not areas:
            return 0.1
        try:
            rho = float(cb.density(ref_T, ref_P, list(cb.mass_to_mole(ref_Y))))
        except Exception:  # noqa: BLE001 -- a reference estimate must not raise
            return 0.1
        if rho <= 0.0:
            return 0.1
        # The median area, so one unusually small or large port does not set
        # the scale for the whole network.
        area = float(np.median(areas))
        return max(area * math.sqrt(2.0 * rho * dp), 1e-9)

    def _component_drive(self, node_ids: list[str], elem_ids: list[str]) -> str:
        """Why a flow component is driven, from its INPUTS only (#1004), or ""
        when nothing drives it. Never reads an iterate.

        - (a) its PressureBoundary Pt differ by more than
          _FRACTION_DRIVE_PT_RTOL of the largest;
        - (b) a MassFlowBoundary (not a fuel controller) feeds a nonzero m_dot;
        - (c) a FuelBoundary's target asks for fuel: Tt_target above the
          coldest other boundary Tt in the component (the fuel flow itself is
          an unknown, so its target is read; which boundary feeds the
          combustor is not known before the solve, so the coldest);
        - (d) a compressor or turbine at a pressure ratio other than 1 sets a
          Pt ratio whatever its flow.

        Nothing else raises Pt from its own inputs: a free vortex conserves
        it (#661), junctions, ejectors and tees redistribute what the
        boundaries supply, a splitter valve or metered outlet only divides a
        flow, heat release lowers Pt and there is no gravity term."""
        net = self.network
        pts: list[float] = []
        temps: list[float] = []
        fuels: list[FuelBoundary] = []
        for nid in node_ids:
            n = net.nodes[nid]
            if isinstance(n, PressureBoundary):
                pts.append(float(n.Pt))
                if getattr(n, "Tt", None) is not None:
                    temps.append(float(n.Tt))
            elif isinstance(n, FuelBoundary):
                fuels.append(n)
            elif isinstance(n, MassFlowBoundary):
                if getattr(n, "Tt", None) is not None:
                    temps.append(float(n.Tt))
                if float(n.m_dot) != 0.0:
                    return f"MassFlowBoundary '{nid}' feeds {float(n.m_dot):g} kg/s"
        if len(pts) >= 2 and max(pts) - min(pts) > _FRACTION_DRIVE_PT_RTOL * max(map(abs, pts)):
            return f"pressure boundaries at {min(pts):g} to {max(pts):g} Pa"
        for f in fuels:
            if temps and float(f.Tt_target) > min(temps):
                return f"FuelBoundary '{f.id}' targets Tt {float(f.Tt_target):g} K"
        for eid in elem_ids:
            e = net.elements[eid]
            if isinstance(e, TurbomachineElement) and float(e.pressure_ratio) != 1.0:
                return f"{type(e).__name__} '{eid}' at pressure ratio {float(e.pressure_ratio):g}"
        return ""

    def _dead_end(self, eid: str) -> bool:
        """True when the element's flow is zero by mass balance, from the
        graph alone (#1004): the part of the network on one side of it,
        without it, reaches no node that passes flow -- no PressureBoundary,
        no fuel controller, no MassFlowBoundary feeding a nonzero m_dot. A
        closed restriction (#1024) passes none: the search stops at it."""
        net = self.network
        el = net.elements[eid]
        touching: dict[str, list[str]] = {}
        for oid, other in net.elements.items():
            if oid == eid or _is_closed_restriction(other):
                continue
            for n in (*other.all_source_nodes(), *other.all_sink_nodes()):
                touching.setdefault(n, []).append(oid)

        def opens(nid: str) -> bool:
            n = net.nodes[nid]
            if isinstance(n, (PressureBoundary, FuelBoundary)):
                return True
            return isinstance(n, MassFlowBoundary) and float(n.m_dot) != 0.0

        for start in (el.from_node, el.to_node):
            seen: set[str] = set()
            queue = [start]
            found = False
            while queue and not found:
                nid = queue.pop()
                if nid in seen:
                    continue
                seen.add(nid)
                if opens(nid):
                    found = True
                    break
                for oid in touching.get(nid, []):
                    other = net.elements[oid]
                    queue.extend(
                        n
                        for n in (*other.all_source_nodes(), *other.all_sink_nodes())
                        if n not in seen
                    )
            if not found:
                return True
        return False

    def _fraction_unanchored(self, sol: dict[str, Any]) -> dict[str, dict[str, Any]]:
        """Per unanchored fraction loss (``PressureLossElement.unanchored_fraction``,
        #1004): its |m_dot| in ``sol``, its component's drive
        (``_component_drive``), whether it is a dead end (``_dead_end``) and
        the flag: 1 where the blend of its forward and reverse forms takes more
        than LOSS_MISSING_FLAG of its loss (``loss_missing``), in a driven component and not in a
        dead end; 0 otherwise; NaN where its flow is not finite. Only the
        flow is read from the result; the rest is inputs and topology."""
        cand = [
            eid
            for eid, e in self.network.elements.items()
            if isinstance(e, PressureLossElement) and e.unanchored_fraction
        ]
        if not cand:
            return {}
        out: dict[str, dict[str, Any]] = {}
        for node_ids, elem_ids in self._flow_components():
            mine = [eid for eid in cand if eid in elem_ids]
            if not mine:
                continue
            drive = self._component_drive(node_ids, elem_ids)
            for eid in mine:
                v = sol.get(f"{eid}.m_dot")
                try:
                    m = abs(float(v)) if v is not None else math.nan
                except (TypeError, ValueError):
                    m = math.nan
                dead = self._dead_end(eid)
                if not math.isfinite(m):
                    flag = math.nan
                else:
                    missing = self.network.elements[eid].loss_missing(m) > LOSS_MISSING_FLAG
                    flag = 1.0 if (missing and drive and not dead) else 0.0
                out[eid] = {"m_dot": m, "drive": drive, "dead_end": dead, "flag": flag}
        return out

    def _mark_fraction_unanchored(self, sol: dict[str, Any]) -> dict[str, Any]:
        """The #1004 check on a top-level solve's result, once, after every
        retry, homotopy and boundary ramp has restored the user's boundaries:
        sets ``fraction_unanchored`` on each PressureLossElement's result and
        ``__fraction_unanchored__``, and on a failed solve names the flagged
        losses (at the best iterate) in ``__message__``. Reported only: it
        never demotes a solve."""
        try:
            fu = self._fraction_unanchored(sol)
        except Exception:  # noqa: BLE001 -- a diagnostic never breaks a solve
            fu = {}
        diags = sol.get("__element_diag__") or {}
        flagged: list[str] = []
        for eid, info in fu.items():
            diag = diags.get(eid)
            if diag is not None and "fraction_unanchored" in diag:
                diag["fraction_unanchored"] = info["flag"]
                sol[f"{eid}.fraction_unanchored"] = info["flag"]
            if info["flag"] == 1.0:
                flagged.append(eid)
        flagged.sort()
        sol["__fraction_unanchored__"] = flagged
        if flagged and not sol.get("__success__", False):
            sol["__message__"] = (
                f"{sol.get('__message__', '')} PressureLossElement "
                + ", ".join(f"'{eid}'" for eid in flagged)
                + ": a fraction loss without m_ref on the blend of its two "
                "directions, where part of its loss is missing. It holds dPt = xi Pt "
                "at every flow but zero, so a network that gives it a smaller drop has "
                "no root but zero flow through it: set its m_ref (design flow), or use "
                "a head loss. If it stands for a small passage, set its area."
            ).strip()
        return sol

    def _propagate_pressure_guess(self, ref: dict[str, Any]) -> dict[str, float]:
        """Estimate per-node pressures by walking the graph from boundaries.

        Starting from every ``PressureBoundary``, pressures are propagated
        both downstream (subtracting dP) and upstream (adding dP) per
        element via BFS.  ``MassFlowBoundary`` nodes are *not* seeded -
        their pressure is discovered by reverse propagation from known
        outlets, ensuring the pressure gradient points in the correct
        flow direction.
        """
        p_guess: dict[str, float] = {}

        # Seed only PressureBoundary nodes (known pressures).
        # MassFlowBoundary nodes have unknown pressure - let BFS
        # discover them by propagating upstream from known outlets.
        for nid, node in self.network.nodes.items():
            if isinstance(node, PressureBoundary):
                p_guess[nid] = getattr(node, "Pt", ref["P"])

        # Estimated per-element dP: spread across the elements that HAVE a
        # drop, or 0.1 % of ref_P. A LosslessConnectionElement imposes Pt
        # continuity, so it carries none (#272): applying a hop's dP across one
        # put a junction port above its own supply (a straight outlet 50 Pa
        # over the inlet in Bassett's Fig 7b network), and the junction seed
        # read flows in the wrong direction from it.
        seed_pressures = list(p_guess.values())
        lossy = [
            e
            for e in self.network.elements.values()
            if not isinstance(e, (LosslessConnectionElement, TurbomachineElement))
        ]
        if len(seed_pressures) >= 2:
            dp_est = (max(seed_pressures) - min(seed_pressures)) / max(len(lossy), 1)
        else:
            dp_est = ref["P"] * 0.001

        def hop(elem: Any) -> float:
            return 0.0 if isinstance(elem, LosslessConnectionElement) else dp_est

        p_top = max(seed_pressures, default=ref["P"])

        def below(p: float, elem: Any) -> float:
            # A drop as large as the pressure it leaves seeds no gas state: a
            # compressor between 1 and 3 bar boundaries (dp_est 1 bar per
            # lossy element) seeded its inlet plenum at exactly 0 Pa, which
            # only the former 1 kPa state floor let the solve start from
            # (#1427). There the same drop is taken as a fraction of the top
            # boundary pressure, p (1 - dp_est / p_top), which stays positive.
            # That node's seed changes, and with it those walked from it (the
            # #554 range clamp below had made some of them positive before);
            # across the stress families every seed is as before.
            p_next = p - hop(elem)
            if p_next > 0.0 or not 0.0 < dp_est < p_top:
                return p_next
            return p * (1.0 - dp_est / p_top)

        # BFS propagation from known nodes.
        # Seed the queue from the dict, NOT from `visited`: iterating a set of
        # node-ID strings follows hash(str), which Python randomises per
        # process, and every BFS hop applies dp_est -- so the propagated x0
        # pressures, and with them the Newton basin, depended on
        # PYTHONHASHSEED. Measured on the junction scorecard (issue #271):
        # mfb_two_pb converged 618 or 629 of 691 depending on the seed, and
        # Bassett's own Fig 7b case landed on a different root in 5 of 10
        # identical processes. Dicts are insertion-ordered, so this is
        # deterministic.
        visited = set(p_guess.keys())
        queue = list(p_guess.keys())
        while queue:
            nid = queue.pop(0)
            for elem in self.network.get_downstream_elements(nid):
                to_id = elem.to_node
                if to_id not in visited:
                    # A compressor or turbine sets its pressure ratio (#893).
                    p_guess[to_id] = (
                        p_guess[nid] * elem.pt_factor
                        if isinstance(elem, TurbomachineElement)
                        else below(p_guess[nid], elem)
                    )
                    visited.add(to_id)
                    queue.append(to_id)
            for elem in self.network.get_upstream_elements(nid):
                from_id = elem.from_node
                if from_id not in visited:
                    p_guess[from_id] = (
                        p_guess[nid] / elem.pt_factor
                        if isinstance(elem, TurbomachineElement)
                        else p_guess[nid] + hop(elem)
                    )
                    visited.add(from_id)
                    queue.append(from_id)

        # The walk follows the DECLARED directions, so an element declared
        # against its flow walks a node out of the physical range: a plenum
        # between 1 and 2 bar boundaries, wired 1 bar -> p -> 2 bar, was
        # guessed at 0.5 bar, below both, where every element feeds it and
        # Newton stalls (#554). Driven by pressure boundaries alone, a passive
        # interior node lies within their range, so the guess is clamped
        # there. Not when a mass-flow boundary or an ejector can push a node
        # outside it.
        if len(seed_pressures) >= 2 and not any(
            isinstance(n, MassFlowBoundary) for n in self.network.nodes.values()
        ):
            from .ejector_element import EjectorElement

            # Nor when an ejector or a compressor (#893) can raise a node above them.
            if not any(
                isinstance(e, (EjectorElement, TurbomachineElement))
                for e in self.network.elements.values()
            ):
                lo, hi = min(seed_pressures), max(seed_pressures)
                for nid in p_guess:
                    if not isinstance(self.network.nodes[nid], PressureBoundary):
                        p_guess[nid] = min(max(p_guess[nid], lo), hi)

        # WallNode dead-ends carry no flow, so the correct pressure equals the
        # upstream node pressure (no friction drop).  Override the BFS estimate.
        for nid, node in self.network.nodes.items():
            if isinstance(node, WallNode):
                for elem in self.network.get_upstream_elements(nid):
                    p_guess[nid] = p_guess.get(elem.from_node, p_guess.get(nid, ref["P"]))
                    break

        return p_guess

    def _propagate_mdot_guess(self, ref: dict[str, Any]) -> dict[str, float]:
        """Estimate per-element mass flow by propagating boundary flows.

        Mass flow is seeded from ``MassFlowBoundary`` nodes and propagated
        in topological order. Merge nodes sum incoming flows; split nodes
        divide the available flow equally among downstream elements.

        For compressible elements, the propagated value is capped using
        an isentropic estimate at a conservative target Mach number
        (``M=0.3``), based on the element area and reference state.
        This keeps startup states safely subsonic while preserving
        topology-derived split behavior.

        Returns a dict mapping element ID to estimated ``m_dot`` [kg/s].
        """
        mach_target = 0.3
        mdot_guess: dict[str, float] = {}
        node_flow: dict[str, float] = {
            nid: node._given_m_dot()
            for nid, node in self.network.nodes.items()
            if isinstance(node, MassFlowBoundary)
        }

        ref_X = list(cb.mass_to_mole(ref["Y"]))
        gamma_ref = float(cb.isentropic_expansion_coefficient(ref["T"], ref_X))
        rho_ref = float(cb.density(ref["T"], ref["P"], ref_X))
        a_ref = float(cb.speed_of_sound(ref["T"], ref_X))

        term = 1.0 + 0.5 * (gamma_ref - 1.0) * mach_target**2
        exponent = -(gamma_ref + 1.0) / (2.0 * (gamma_ref - 1.0))
        mdot_ratio = mach_target * term**exponent

        for nid in self._compute_topological_order():
            node = self.network.nodes[nid]

            if isinstance(node, MassFlowBoundary):
                available = node_flow[nid]
            else:
                available = node_flow.get(nid, ref["m_dot"])

            down_elems = self.network.get_downstream_elements(nid)
            if not down_elems:
                continue

            share = available / len(down_elems)
            # Only substitute a nonzero reference guess for elements whose
            # source is unknown.  If the share is zero because an upstream
            # MassFlowBoundary is genuinely OFF (m_dot=0), keep zero.
            if abs(share) < 1e-12 and not isinstance(node, MassFlowBoundary):
                share = ref["m_dot"]

            from_mass_boundary = isinstance(node, MassFlowBoundary)
            for elem in down_elems:
                elem_share = share
                regime = getattr(elem, "regime", None)

                # Dead-end channels (to_node is a WallNode) carry zero flow.
                # Start Newton at m_dot=0 so the mass-balance constraint is
                # trivially satisfied from the first iteration.
                # So does a closed restriction (#1024), whatever lies beyond.
                if isinstance(
                    self.network.nodes.get(elem.to_node), WallNode
                ) or _is_closed_restriction(elem):
                    elem_share = 0.0

                # Only apply the Mach cap when the flow is estimated (pressure-
                # boundary seeded).  When a MassFlowBoundary seeds the element
                # directly, the mass flow is a known constraint and capping it
                # produces an initial guess that is too far from the solution,
                # causing hybr to converge to a spurious local minimum.
                elif regime == "compressible" and not from_mass_boundary:
                    area = getattr(elem, "area", None)
                    if area is not None and area > 0.0:
                        mdot_cap = rho_ref * a_ref * area * mdot_ratio
                        elem_share = min(abs(elem_share), mdot_cap)
                        if share < 0:
                            elem_share = -elem_share

                # Accumulate rather than overwrite: multi-source elements (e.g.
                # merging tee) are visited once per source node and each visit
                # contributes its share, so the total equals the sum of all inflows.
                mdot_guess[elem.id] = mdot_guess.get(elem.id, 0.0) + elem_share
                node_flow[elem.to_node] = node_flow.get(elem.to_node, 0.0) + elem_share

        return mdot_guess

    def _propagate_analytical_pt_prop(self, ref: dict[str, Any]) -> dict[str, float]:
        """Compute topology-aware initial guesses for MPCE compressible cold-start.

        For each ``ChannelElement`` with a signed pressure gradient across
        it, seed the m_dot unknown via a Bernoulli estimate
        ``m_dot = sign(dP) * A * sqrt(2 * rho_ref * |dP|)``.

        For each ``MultiPortChamberBase`` (and subclasses), seed the
        junction unknown (``P_jct`` or ``Pt_jct``) from the propagated Pt at the junction's
        "common" port (the arm on the single-inlet side for a branch or
        the single-outlet side for a merge). The default
        ``ref["P"] = min(boundary Pt)`` is almost never near the true
        junction static, which is what motivated this strategy (see
        LHS-32 audit, ``tmp/mpce_cold_start_audit.py``).

        Returns a dict mapping unknown name to seed value. Consumed by
        ``_build_x0`` via ``self._init_overrides``.
        """
        from .components import MultiPortChamberBase

        p_guess = self._propagate_pressure_guess(ref)
        if not p_guess:
            return {}
        # Reference density from Pt/RT at the propagated mean pressure and
        # ambient reference temperature. R_air is a stand-in for the local
        # gas; MPCE audit shows this level of approximation is enough to
        # get Newton into the correct basin.
        R_air = 287.0
        Tt = float(ref.get("T", 300.0))
        Pt_ref = float(np.mean(list(p_guess.values())))
        rho_ref = max(Pt_ref / (R_air * Tt), 1e-3)

        overrides: dict[str, float] = {}
        for elem_id, elem in self.network.elements.items():
            if isinstance(elem, ChannelElement):
                pt_from = p_guess.get(elem.from_node)
                pt_to = p_guess.get(elem.to_node)
                if pt_from is None or pt_to is None:
                    continue
                dp = pt_from - pt_to
                if dp == 0.0:
                    continue
                diameter = getattr(elem, "diameter", None)
                if diameter is None or diameter <= 0.0:
                    continue
                area = math.pi * (float(diameter) / 2.0) ** 2
                mdot_mag = area * math.sqrt(2.0 * rho_ref * abs(dp))
                overrides[f"{elem_id}.m_dot"] = math.copysign(mdot_mag, dp)
            elif isinstance(elem, MultiPortChamberBase):
                inlets = list(getattr(elem, "inlet_nodes", []))
                outlets = list(getattr(elem, "outlet_nodes", []))
                if len(inlets) == 1:
                    common = inlets[0]
                elif len(outlets) == 1:
                    common = outlets[0]
                else:
                    continue
                pt = p_guess.get(common)
                if pt is None:
                    continue
                overrides[elem.junction_unknown] = pt
                if getattr(elem, "seeds_ports_by_pressure_split", False):
                    overrides.update(
                        self._junction_split_guess(elem, common, p_guess, rho_ref, ref)
                    )
                # A closure whose P_jct is a STATIC pressure (#517) moves the
                # seed off the common port's Pt by that port's head.
                seed_P_jct = getattr(elem, "seed_P_jct", None)
                common_elem = elem._port_element_ids[elem.port_nodes.index(common)]
                m_common = overrides.get(f"{common_elem}.m_dot")
                if seed_P_jct is not None and m_common is not None:
                    overrides[elem.junction_unknown] = seed_P_jct(
                        pt, float(m_common), rho_ref, elem.port_nodes.index(common)
                    )
        return overrides

    def _junction_split_guess(
        self,
        elem: Any,
        common: str,
        p_guess: dict[str, float],
        rho_ref: float,
        ref: dict[str, Any],
    ) -> dict[str, float]:
        """Seed a junction's port flows so x0 conserves mass and reflects the
        imposed pressures.

        The Bernoulli seed above only reaches `ChannelElement`. Junctions in
        both the validation harness and `gui/backend/graph_builder.py` are
        wired with `LosslessConnectionElement`, which got nothing, so every
        port fell back to the flat reference flow: on a three-port junction
        that is 0.1 kg/s in against 0.2 kg/s out, with a 1:1 split whatever the
        boundary pressures say (issue #271, defect 11).

        What this changes is only the SPLIT and the CONTINUITY. The total is
        taken from whatever the topological propagator already put on the
        common port's element, so no new flow-scale heuristic is introduced
        and a MassFlowBoundary upstream still sets the level. The non-common
        ports are then given a Bernoulli share of that total,
        ``A_i * sqrt(2 rho dPt_i)``, normalised to sum to it -- and every port
        is seeded in its own canonical direction, since the sign mapping
        ``port_mdots[i] = port_signs[i] * outer_mdot[i]`` makes a positive
        outer flow the correct direction at that port.

        Ports whose imposed pressure difference is unknown or zero fall back
        to an area-weighted share, which is the incompressible answer when
        nothing distinguishes them.
        """
        port_nodes = list(getattr(elem, "port_nodes", []))
        port_elems = list(getattr(elem, "_port_element_ids", []))
        if len(port_nodes) != len(port_elems) or common not in port_nodes:
            return {}
        areas = list(getattr(elem, "port_areas", [])) or [1.0] * len(port_nodes)
        if len(areas) != len(port_nodes):
            return {}

        common_i = port_nodes.index(common)
        pt_com = p_guess[common]
        mdot_guess = self._propagate_mdot_guess(ref)
        total = abs(float(mdot_guess.get(port_elems[common_i], ref["m_dot"])))
        if total <= 0.0:
            return {}

        # The element's OWN closure, inverted on the guessed port pressures,
        # where it offers one (#272): a junction's port drops are K_i(split)
        # times the common head, so their ratio fixes the split and either one
        # the level. The Bernoulli share below assumes each port's drop drives
        # its own flow, which a dividing straight leg contradicts -- its total
        # pressure RISES for a lateral fraction under 1/2 (K5 < 0) -- and it
        # seeded q ~ 0.25 whatever the target, on the far side of that sign
        # change, from where Newton collapsed onto a dead lateral. The level is
        # taken from the closure only on a pressure-driven network: an imposed
        # flow sets it otherwise.
        closure_seed = getattr(elem, "closure_split_seed", None)
        if closure_seed is not None:
            dpt = [None if p_guess.get(n) is None else p_guess[n] - pt_com for n in port_nodes]
            # The common flow is KNOWN when the common port's own element ends
            # at a MassFlowBoundary (source or sink): the closure then solves
            # for the split at that flow, and the common port's pressure --
            # only a guess there -- drops out.
            m_imposed = None
            common_elem = self.network.elements.get(port_elems[common_i])
            if common_elem is not None:
                for end in (common_elem.from_node, common_elem.to_node):
                    node = self.network.nodes.get(end)
                    if isinstance(node, MassFlowBoundary):
                        m_imposed = abs(node._given_m_dot())
            prefer = None
            if m_imposed is not None:
                generic = self._bernoulli_shares(
                    port_nodes, areas, common_i, pt_com, p_guess, rho_ref
                )
                prefer = generic.get(next(i for i in range(len(port_nodes)) if i != common_i))
            seed = closure_seed(common_i, dpt, rho_ref, m_common=m_imposed, prefer=prefer)
            if seed is not None:
                shares, m_common = seed
                total = m_common
                out: dict[str, float] = {}
                if port_elems[common_i]:
                    out[f"{port_elems[common_i]}.m_dot"] = total
                for i, share in shares.items():
                    if port_elems[i]:
                        out[f"{port_elems[i]}.m_dot"] = share * total
                return out

        out = {}
        if port_elems[common_i]:
            out[f"{port_elems[common_i]}.m_dot"] = total
        for i, share in self._bernoulli_shares(
            port_nodes, areas, common_i, pt_com, p_guess, rho_ref
        ).items():
            if port_elems[i]:
                out[f"{port_elems[i]}.m_dot"] = share * total
        return out

    @staticmethod
    def _bernoulli_shares(
        port_nodes: list[str],
        areas: list[float],
        common_i: int,
        pt_com: float,
        p_guess: dict[str, float],
        rho_ref: float,
    ) -> dict[int, float]:
        """Each non-common port's share of the common flow, A_i sqrt(2 rho
        dPt_i) normalised; area-weighted where no pressure difference is known."""
        others = [i for i in range(len(port_nodes)) if i != common_i]
        shares = []
        for i in others:
            pt_i = p_guess.get(port_nodes[i])
            dpt = 0.0 if pt_i is None else abs(pt_com - pt_i)
            area = abs(float(areas[i])) or 1.0
            shares.append(area * math.sqrt(2.0 * rho_ref * dpt) if dpt > 0.0 else 0.0)
        if sum(shares) <= 0.0:
            shares = [abs(float(areas[i])) or 1.0 for i in others]
        total = sum(shares)
        return {i: s / total for i, s in zip(others, shares, strict=True)}

    @staticmethod
    def _balanced_machine_flows(
        els: list, m: np.ndarray, pinned: set[int], idx: dict[str, int], inj: np.ndarray
    ) -> np.ndarray:
        """Flows that close their node's balance exactly where the seed can
        say so: the one element leaving a node carries what enters it, its
        injection included, when it is a loose machine (#1511) or the node is
        a pure source (a mass-flow boundary with nothing entering). The
        solve's flows balance a node only to its rounding of pressure
        differences (eps P / dP), and the fuel-fixed stage's start closes the
        combustor's balance at a held fuel flow to 1e-9 of it (#1517: 1.7e-9
        on an x86 runner). In passes, so a chain takes its upstream balance."""
        if not pinned:
            return m
        m = np.array(m, dtype=float)
        leaving: dict[str, list[int]] = {}
        entering: dict[str, list[int]] = {}
        for k, e in enumerate(els):
            leaving.setdefault(e.from_node, []).append(k)
            entering.setdefault(e.to_node, []).append(k)
        for _ in range(len(els)):
            moved = False
            for node, outs in leaving.items():
                if node not in idx or len(outs) != 1:
                    continue
                k = outs[0]
                ins = entering.get(node, [])
                if k not in pinned and ins:
                    continue
                value = inj[idx[node]] + sum(m[j] for j in ins)
                if value != m[k]:
                    m[k] = value
                    moved = True
            if not moved:
                break
        return m

    def _resistance_network_guess(
        self, ref: dict[str, Any]
    ) -> tuple[dict[str, float], dict[str, float]] | None:
        """Node pressures and element flows of the network as quadratic
        resistances, for the cold start.

        Each element is dPt = K m|m| with K its incompressible
        ``_seed_resistance`` at the reference density; pressure boundaries are
        fixed, mass-flow boundaries inject (a sink draws) their m_dot, every
        other node conserves mass. A monotone network, so it has one solution,
        but for an impingement gap, whose K follows its flows (#1684);
        damped Picard on the conductances G = 1 / (K |m|) finds it. The
        propagated start sets a node's pressure from its neighbours one element
        at a time, and in a large network of resistances decades apart it
        leaves a duct carrying MPa at the guessed flow -- where 48 of 160
        stress random draws stalled even incompressible and adiabatic.

        None when an element offers no resistance, a node is of a type the
        mass balance here does not cover, there is no pressure boundary, or a
        metered splitter outlet leads only to given flows or a closed
        restriction: nothing sets the pressure behind it, in the solve
        neither.
        """
        net = self.network
        if not all(isinstance(n, _SEED_NODE_TYPES) for n in net.nodes.values()):
            return None
        fixed = {
            nid: float(n.Pt) for nid, n in net.nodes.items() if isinstance(n, PressureBoundary)
        }
        if not fixed:
            return None
        walls = {nid for nid, n in net.nodes.items() if isinstance(n, WallNode)}
        # A closed restriction (#1024) is a wall in the path: no resistance to
        # fit, no flow; it is seeded at zero below.
        shut = [e.id for e in net.elements.values() if _is_closed_restriction(e)]
        els = [
            e
            for e in net.elements.values()
            if e.from_node not in walls and e.to_node not in walls and e.id not in shut
        ]
        # A compressor or turbine (#893) is a pressure ratio, not a resistance:
        # with one end at a fixed pressure it fixes the other (in a chain, in
        # turn), and it leaves the linear network; its flow is the balance at
        # the end it fixed. With neither end fixed the seed does not apply.
        machines = [e for e in els if isinstance(e, TurbomachineElement)]
        boundary = set(fixed)
        changed = True
        while changed:
            changed = False
            for e in machines:
                if e.from_node in fixed and e.to_node not in fixed:
                    fixed[e.to_node] = fixed[e.from_node] * e.pt_factor
                    changed = True
                elif e.to_node in fixed and e.from_node not in fixed:
                    fixed[e.from_node] = fixed[e.to_node] / e.pt_factor
                    changed = True
        # A machine neither of whose ends a chain fixes (a compressor inside a
        # loop that a tank holds through a resistance, #1511) is a ratio row
        # of the linear network below, Pt_out = factor Pt_in with its flow the
        # unknown, in its declared direction. Leaving it out started such a
        # loop at the propagated flows, whatever its pressure rise: #1451's
        # loop started at 7.2e-4 kg/s for roots at 5.3e-3 to 0.036 kg/s.
        loose = [e for e in machines if e.from_node not in fixed or e.to_node not in fixed]
        machines = [e for e in machines if e not in loose]
        els = [e for e in els if not isinstance(e, TurbomachineElement)]
        if not els:
            return None
        P_ref = float(np.mean(list(fixed.values())))
        X_ref = list(cb.mass_to_mole(ref["Y"]))
        # The flow component's own boundary Tt (#990): D-7156 run 19's Mach
        # 0.7 coolant passage (297 K) seeded at a wall-joined mean of 446 K
        # started its pressures 19% high and took the warm-start retry.
        T_seed = float(ref["T"])
        rho = float(cb.density(T_seed, P_ref, X_ref))
        m_ref = max(float(ref["m_dot"]), SEED_MDOT_FLOOR)
        K_list, K_back = [], []
        for e in els:
            both = (
                e._seed_resistance(rho, P_ref, m_ref),
                e._seed_reverse_resistance(rho, P_ref, m_ref),
            )
            if any(k is None or not math.isfinite(k) or k < 0.0 for k in both):
                return None
            chamber = 0.0
            node = net.nodes[e.to_node]
            if (
                isinstance(node, MomentumChamberNode)
                and node.main_inlet == e.id
                and node.area > 0.0
                and len(net.get_upstream_elements(e.to_node)) > 1
            ):
                # The main stream makes up the side streams' momentum in a
                # merge chamber, about a dynamic head at its area. Without
                # it a chamber narrower than its pipes started at two to four
                # times its flow, past sonic, and stalled there (#1581): 552
                # of 1100 random merge networks solve without it, 578 with
                # half a head, 577 with one.
                chamber = 1.0 / (2.0 * rho * node.area**2)
            K_list.append(both[0] + chamber)
            K_back.append(both[1] + chamber)
        # The loose machines go last, with no resistance of their own.
        els = els + loose
        K_list += [0.0] * len(loose)
        K_back += [0.0] * len(loose)
        # By a flow along the element, and by one against it.
        K = np.array([K_list, K_back])
        if not np.any(K > 0.0):
            return None
        # A fraction loss is a pressure ratio, Pt_dn = Pt_up (1 - xi), at any
        # flow (#989): it fixes the drop and leaves the flow to the rest of the
        # network. Its K at the reference flow, xi P_ref / m_ref^2, has no
        # scale -- stress random 3832186739 started its 117 kg/s through one
        # at 0.56 kg/s. The Picard loop below carries it as that ratio once
        # its resistance would take more than xi Pt_up; below that it stays a
        # resistance (with a design flow m_ref, the dynamic head the loss fades
        # with). Between two fixed ends the flow is not its to set: its K.
        from .components import _end_nodes_of, _node_exit_head_lost

        frac: dict[int, tuple[float, float | None]] = {}
        frac_q_exit: dict[int, tuple[float, float]] = {}
        for k, e in enumerate(els):
            law = e._seed_fraction() if isinstance(e, PressureLossElement) else None
            if (
                law is not None
                and law[0] > 0.0
                and not (e.from_node in fixed and e.to_node in fixed)
            ):
                frac[k] = law
                # When a fraction loss carries an exit velocity area into a
                # static-coupled boundary (#1128), its drop is xi Pt_up + q_exit
                # rather than flow-independent xi Pt_up; keep q_k = 1/(2 rho A^2)
                # on the ratio row's diagonal so the seed respects exit head.
                exit_area = e._exit_head_area()
                if exit_area is not None:
                    q_k = 1.0 / (2.0 * rho * exit_area * exit_area)
                    q_rev, q_fwd = (
                        q_k if _node_exit_head_lost(n) else 0.0 for n in _end_nodes_of(e, net)
                    )
                    if q_fwd > 0.0 or q_rev > 0.0:
                        frac_q_exit[k] = (q_fwd, q_rev)
        # A loose machine is a ratio row in its declared direction for good:
        # keep = its Pt factor, so xi = 1 - factor (negative for a compressor).
        pinned = set(range(len(els) - len(loose), len(els)))
        for k in pinned:
            frac[k] = (1.0 - els[k].pt_factor, None)
        sized = [k for k in range(len(els)) if k not in frac and np.all(K[:, k] > 0.0)]
        # What an impingement gap's segments pay for speeding up gas depends on
        # the flows (#1684): (heads, the segment before) along and against.
        at = {e.id: k for k, e in enumerate(els)}
        gaps = {
            k: [(n, at.get(before)) for n, before in (e._seed_heads(True), e._seed_heads(False))]
            for k, e in enumerate(els)
            if isinstance(e, ImpingementCrossflowElement)
        }
        head = {k: 1.0 / (2.0 * rho * float(els[k].area) ** 2) for k in gaps}
        # A flow splitter's outlets are rows of the linear network too, as in
        # the solve: the split it imposes and its open reference valve, that
        # with the lossless connection's resistance or a merge chamber's. As
        # lossless connections they left the split to the branches' own
        # resistances, a branch at a twentieth of its flow (#1679).
        split = {
            k: e._seed_row() for k, e in enumerate(els) if isinstance(e, SplitterOutletElement)
        }
        # Without friction: that fraction of its own head. Of the smallest K
        # beside it, a row of holes, it came to several heads.
        for k in gaps:
            K[K[:, k] == 0.0, k] = SEED_LOSSLESS_FRACTION * head[k]
        K[K == 0.0] = SEED_LOSSLESS_FRACTION * (K[:, sized] if sized else K[K > 0.0]).min()

        free = [nid for nid in net.nodes if nid not in fixed and nid not in walls]
        # With every pressure given, the propagated start does, and is kept,
        # but for a fraction loss with a design flow m_ref: above m_ref its
        # row does not move with its flow, and a start there stays there
        # (#1554). Its K, xi Pt / m_ref^2, starts it below.
        flat_above = any(
            isinstance(e, PressureLossElement) and (e._seed_fraction() or (0.0, None))[1]
            for e in els
        )
        if not free and not machines and not flat_above:
            return None
        idx = {nid: i for i, nid in enumerate(free)}
        inj = np.zeros(len(free))
        for nid in free:
            node = net.nodes[nid]
            if isinstance(node, MassFlowBoundary):
                sink = net.get_upstream_elements(nid) and not net.get_downstream_elements(nid)
                inj[idx[nid]] += -node._given_m_dot() if sink else node._given_m_dot()
        a_ix = [idx.get(e.from_node) for e in els]
        b_ix = [idx.get(e.to_node) for e in els]
        a_fix = np.array([fixed.get(e.from_node, 0.0) for e in els])
        b_fix = np.array([fixed.get(e.to_node, 0.0) for e in els])

        # A fraction loss's state in the loop: a resistance (2) while the drop
        # it takes stays under xi Pt_up, else a forward (+1) or reverse (-1)
        # ratio, a row of its own with its flow as the unknown. With a design
        # flow m_ref the resistance is the fade 1 - (1 - r^2)^3, K = xi Pt_up
        # (3 - 3 r^2 + r^4) / m_ref^2 at r = |m| / m_ref < 1 (``_m_ref_arg``).
        # Without one it is the reference-flow K: its residual holds a drop
        # inside +-xi Pt_up at zero flow (blending the two directions), where
        # a seed at no flow left random 10 to the warm-start retry (11 s
        # against 0.1 s), and where a lossless loop closes on it.
        mode = dict.fromkeys(frac, 2)
        mode.update(dict.fromkeys(pinned, 1))
        switches = dict.fromkeys(frac, 0)
        pu0 = np.array(
            [
                max(a_fix[k] if a_ix[k] is None else P_ref, b_fix[k] if b_ix[k] is None else P_ref)
                for k in range(len(els))
            ]
        )

        def picard(
            K: np.ndarray, m: np.ndarray
        ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None:
            """(p, m, pa, pb): the quadratic-resistance root for K, from m."""
            p = np.full(len(free), P_ref)
            if not free:
                # Every pressure fixed (by boundaries and machines): each
                # element's flow follows from its own drop, dPt = K m |m|.
                dp = a_fix - b_fix
                return (
                    p,
                    np.sign(dp) * np.sqrt(np.abs(dp) / np.where(dp < 0.0, K[1], K[0])),
                    a_fix,
                    b_fix,
                )
            pa, pb = a_fix, b_fix
            pu = pu0
            for step in range(SEED_MAX_ITER):
                K_it = np.where(m < 0.0, K[1], K[0])
                for k, ways in gaps.items():
                    n, before = ways[int(m[k] < 0.0)]
                    if before is not None and m[k] * m[before] > 0.0:
                        n *= 1.0 - min(m[before] / m[k], 1.0) ** 2
                    K_it[k] += head[k] * n
                if frac:
                    for k, (xi, mr) in frac.items():
                        if mode[k] == 2 and mr is not None:
                            r2 = min(abs(m[k]) / mr, 1.0) ** 2
                            K_it[k] = xi * pu[k] * (3.0 - 3.0 * r2 + r2 * r2) / (mr * mr)
                G = 1.0 / (K_it * (np.abs(m) + SEED_MDOT_FLOOR))
                ratio = [k for k in frac if mode[k] in (1, -1)]
                rows = ratio + list(split)
                G[rows] = 0.0
                n_free = len(free)
                L = np.zeros((n_free + len(rows), n_free + len(rows)))
                b = np.zeros(n_free + len(rows))
                b[:n_free] = inj
                for k, g in enumerate(G):
                    i, j = a_ix[k], b_ix[k]
                    if i is not None:
                        L[i, i] += g
                        if j is not None:
                            L[i, j] -= g
                        else:
                            b[i] += g * b_fix[k]
                    if j is not None:
                        L[j, j] += g
                        if i is not None:
                            L[j, i] -= g
                        else:
                            b[j] += g * a_fix[k]
                # A ratio's flow leaves its from node and enters its to node;
                # its row is Pt_dn - (1 - xi) Pt_up = 0 in the flow's direction.
                # So does a splitter outlet's; its row is its share of the
                # splitter's flow, the reference's its own resistance.
                tied = np.zeros(n_free, dtype=bool)
                col_of = {k: n_free + c for c, k in enumerate(rows)}
                for k, col in col_of.items():
                    i, j = a_ix[k], b_ix[k]
                    for node, sign in ((i, 1.0), (j, -1.0)):
                        if node is not None:
                            L[node, col] += sign
                            tied[node] = True
                    if split.get(k):
                        for eid, coef in split[k].items():
                            L[col, col_of[at[eid]]] = coef
                        continue
                    if k in split:
                        # Open, but for the head of a merge chamber it feeds.
                        keep = 1.0
                        L[col, col] += K_it[k] * (abs(m[k]) + SEED_MDOT_FLOOR)
                    else:
                        keep = 1.0 - frac[k][0]
                    up, dn = ((i, a_fix[k]), (j, b_fix[k]))[:: mode.get(k, 1)]
                    for (node, fix), coef in ((dn, 1.0), (up, -keep)):
                        if node is not None:
                            L[col, node] += coef
                        else:
                            b[col] -= coef * fix
                    q_pair = frac_q_exit.get(k)
                    if q_pair is not None:
                        q_dir = q_pair[0] if mode[k] == 1 else q_pair[1]
                        if q_dir > 0.0:
                            L[col, col] += mode[k] * q_dir * (abs(m[k]) + SEED_MDOT_FLOOR)
                # A free node no element reaches (or one only through walls)
                # keeps the reference pressure.
                diag = np.diag(L)[:n_free].copy()
                lone = np.flatnonzero((diag == 0.0) & ~tied)
                L[lone, lone] = 1.0
                b[lone] = P_ref
                try:
                    z = np.linalg.solve(L, b)
                except np.linalg.LinAlgError:
                    z = None
                if z is None or not np.all(np.isfinite(z)):
                    if frac and not pinned:
                        # Ratios the rest cannot close (two in parallel, say):
                        # the fraction losses keep their reference-flow K.
                        frac.clear()
                        return picard(K, np.full(len(els), m_ref))
                    return None
                p = z[:n_free]
                pa = np.array([p[i] if i is not None else a_fix[k] for k, i in enumerate(a_ix)])
                pb = np.array([p[j] if j is not None else b_fix[k] for k, j in enumerate(b_ix)])
                m_new = G * (pa - pb)
                for k, col in col_of.items():
                    m_new[k] = z[col]
                if not np.all(np.isfinite(m_new)):
                    return None
                pu = np.maximum(pa, pb)
                switched = False
                for k, (xi, mr) in frac.items():
                    was = mode[k]
                    if k in pinned or switches[k] > SEED_FRACTION_MAX_SWITCHES:
                        continue  # a machine, or cycling: it keeps this state
                    if was == 2:
                        # The resistance takes more than the ratio would.
                        if abs(pa[k] - pb[k]) > xi * pu[k]:
                            mode[k] = 1 if pa[k] > pb[k] else -1
                    elif was * m_new[k] < 0.0:
                        mode[k] = 2
                    elif mr is not None:
                        if abs(m_new[k]) < mr:
                            mode[k] = 2
                    elif K[0, k] * m_new[k] * m_new[k] < xi * pu[k]:
                        mode[k] = 2  # it would take less at this flow
                    if mode[k] != was:
                        switches[k] += 1
                        switched = True
                done = np.max(np.abs(m_new - m)) <= 1e-6 * (np.max(np.abs(m_new)) + SEED_MDOT_FLOOR)
                keep = SEED_GAP_RELAX if gaps and step >= SEED_GAP_STEPS else SEED_RELAX
                m = keep * m + (1.0 - keep) * m_new
                if done and not switched:
                    m = m_new
                    break
            return p, m, pa, pb

        root = picard(K, np.full(len(els), m_ref))
        if root is None:
            return None
        p, m, pa, pb = root
        m = self._balanced_machine_flows(els, m, pinned, idx, inj)
        # Each element's gas at the temperature its flow brings, not at the
        # network's mean (#1652).
        T_els = np.full(len(els), T_seed)
        for _ in range(SEED_TEMPERATURE_PASSES):
            T_new = self._seed_temperatures(els, m, T_seed)
            hotter = T_new / T_els
            if np.max(np.abs(np.log(hotter))) <= SEED_COMPRESSIBLE_RTOL:
                break  # one gas temperature: the start stands as it is
            T_els = T_new
            # Every head is 1 / rho; a fraction loss's drop is no head, the one
            # it loses behind it is.
            K = K * np.where([k in frac for k in range(len(els))], 1.0, hotter)
            for k, (fwd, rev) in frac_q_exit.items():
                frac_q_exit[k] = (fwd * hotter[k], rev * hotter[k])
            for k in head:
                head[k] *= hotter[k]
            root = picard(K, m)
            if root is None:
                return None
            p, m, pa, pb = root
            m = self._balanced_machine_flows(els, m, pinned, idx, inj)
        # Compressible elements (#971): the incompressible K misses what their
        # residual's own kernel does past low Mach -- a short duct between
        # plenums passes the choked flux on a small Pt difference. An element
        # whose seed flux reaches SEED_COMPRESSIBLE_FLUX_GATE of the sonic flux
        # at its upstream Pt joins the re-fit (and stays in it); each pass sets
        # its K to the drop over the flow its kernel passes at the seed's
        # pressures (``_seed_flow``), then re-solves. Below the gate the
        # incompressible K stands, so a low-Mach network keeps its start.
        kernels = [k for k, e in enumerate(els) if e._seed_flow_applies()]
        Y_ref = [float(v) for v in ref["Y"]]
        active: set[int] = set()
        for _ in range(SEED_COMPRESSIBLE_PASSES if kernels else 0):
            for k in kernels:
                if k in active:
                    continue
                hi = float(max(pa[k], pb[k]))
                area = float(getattr(els[k], "area", 0.0) or 0.0)
                if hi > 0.0 and area > 0.0:
                    sonic = area * float(cb.fanno_sonic_mass_flux(hi, float(T_els[k]), X_ref))
                    if abs(m[k]) >= SEED_COMPRESSIBLE_FLUX_GATE * sonic:
                        active.add(k)
            if not active:
                break
            K_new = K.copy()
            for k in active:
                hi, lo = max(pa[k], pb[k]), min(pa[k], pb[k])
                if not hi - lo > 0.0:
                    continue
                along = bool(pa[k] >= pb[k])
                m_c = els[k]._seed_flow(float(hi), float(lo), float(T_els[k]), X_ref, Y_ref, along)
                if m_c is not None and m_c > 0.0 and math.isfinite(m_c):
                    K_new[0 if along else 1, k] = (hi - lo) / (m_c * m_c)
            moved = np.max(np.abs(np.log(K_new / K)))
            K = K_new
            root = picard(K, m)
            if root is None:
                return None
            p, m, pa, pb = root
            m = self._balanced_machine_flows(els, m, pinned, idx, inj)
            if moved <= SEED_COMPRESSIBLE_RTOL:
                break
        # An imposed flow past what the resistances pass at the drawn
        # pressures can put a node below zero; the start stays positive.
        # Loose machines (#1511) take a pressure ratio across them: lowered
        # by their combined ratio the floor leaves a compressor's inlet (a
        # turbine's outlet) where its row put it (#1517 review: a PR-10 inlet
        # lifted to half the outlet boundary started F at 7.8e5).
        spread = math.prod(max(els[k].pt_factor, 1.0 / els[k].pt_factor) for k in pinned)
        p_floor = 0.5 * min(fixed.values()) / spread
        p_map = {nid: max(float(p[idx[nid]]), p_floor) for nid in free}
        m_map = {e.id: float(mi) for e, mi in zip(els, m, strict=True)}
        m_map.update(dict.fromkeys(shut, 0.0))
        for nid, P in fixed.items():
            if nid not in boundary:
                p_map[nid] = P  # set by a machine's pressure ratio
        for e in machines:
            # Its flow: the balance at an end it fixed that is no boundary.
            end = e.to_node if e.to_node not in boundary else e.from_node
            sign = 1.0 if end == e.to_node else -1.0
            out = sum(m_map.get(d.id, 0.0) for d in net.get_downstream_elements(end) if d is not e)
            into = sum(m_map.get(u.id, 0.0) for u in net.get_upstream_elements(end) if u is not e)
            m_map[e.id] = sign * (out - into)
        return p_map, m_map

    def _seed_state(self) -> tuple[dict[str, float], dict[str, float]]:
        """The total pressure at every node and the flow of every element, as
        the cold start has them, of the flow components that the resistance
        network covers and that hold no merge chamber. A stream enters one
        below the node's total pressure, so there the node does not show what
        the stream needs."""
        net = self.network
        net.resolve_all_topology()
        Pt: dict[str, float] = {}
        m_dot: dict[str, float] = {}
        for node_ids, elem_ids in self._flow_components():
            if any(
                isinstance(net.nodes[nid], MomentumChamberNode)
                and len(net.get_upstream_elements(nid)) > 1
                for nid in node_ids
            ):
                continue
            with self._component_view(node_ids, elem_ids):
                guess = self._resistance_network_guess(self._infer_reference_state())
                if guess is not None:
                    for nid in node_ids:
                        node = self.network.nodes[nid]
                        if isinstance(node, PressureBoundary):
                            Pt[nid] = float(node.Pt)
                        elif nid in guess[0]:
                            Pt[nid] = guess[0][nid]
                    m_dot.update(guess[1])
        return Pt, m_dot

    def _seed_temperatures(self, els: list[Any], m: np.ndarray, T_mean: float) -> np.ndarray:
        """The total temperature each element's gas arrives at under the flows
        ``m``: the boundaries', mixed at every node by mass. No heat from walls
        or combustion; ``T_mean`` where nothing flows."""
        nodes = self.network.nodes
        idx = {nid: i for i, nid in enumerate(nodes)}
        up = [e.from_node if mi >= 0.0 else e.to_node for e, mi in zip(els, m, strict=True)]
        dn = [e.to_node if mi >= 0.0 else e.from_node for e, mi in zip(els, m, strict=True)]
        A, b = np.zeros((len(idx), len(idx))), np.zeros(len(idx))
        for u, d, mi in zip(up, dn, m, strict=True):
            A[idx[d], idx[d]] += abs(mi)
            A[idx[d], idx[u]] -= abs(mi)
        floor = 1e-9 * (float(np.max(np.abs(m))) + SEED_MDOT_FLOOR)
        for nid, i in idx.items():
            T_own = getattr(nodes[nid], "Tt", None) if nodes[nid].is_boundary else None
            if T_own is not None:
                A[i, :], b[i] = 0.0, float(T_own)
                A[i, i] = 1.0
            else:
                A[i, i] += floor
                b[i] = floor * T_mean
        T = np.linalg.solve(A, b)
        return np.array([T[idx[u]] for u in up])

    def _fuel_out(self, fnode: "FuelBoundary", x: np.ndarray) -> float:
        """The fuel flowing out of the boundary [kg/s]: its unknown at a root,
        and what actually left it where the mass rows do not close. Read by
        port (``flow_at_node``), as the boundary's mass row reads it, so a
        fuel line that is a tee's leg counts too (#1436). Net of what a
        reversed leg brings back (#1263): the gross outflow counted that air
        as fuel, phi 1.52 for a combustor at 0.39."""
        out = 0.0
        for e in self.network.get_downstream_elements(fnode.id):
            ind = self._unknown_indices.get(e.id)
            if ind:
                out += float(e.flow_at_node(fnode.id, x, ind))
        return max(out, 0.0)

    def _fuel_inflows(
        self, fnode: "FuelBoundary", x: np.ndarray, ctx: EvalContext
    ) -> tuple[list[tuple[float, float, list[float]]], list[float]]:
        """The oxidizer the fuel's combustor burns it with, as one stream
        [(m_dot, Tt, Y)] (empty when none flows), and the fuel's Y.

        From the combustor's whole inflow less the injected fuel's mass and
        enthalpy, so it holds for any route the fuel takes to the combustor --
        a direct injector, a fuel line, a premix plenum the air also enters --
        as long as all of the fuel reaches it, which
        FuelBoundary.resolve_topology checks. The inflow is the propagation's
        (``_node_inflows``), so a tee's legs count by port (#1436): summing
        ``<id>.m_dot`` of the elements ending at the combustor found no
        oxidizer behind a merging tee."""
        Y_f = list(fnode.Y if fnode.Y is not None else cb.mole_to_mass(cb.species.dry_air()))
        X_f = list(cb.mass_to_mole(Y_f))
        n = len(Y_f)
        # A stream from a node that holds fuel alone (_fuel_only_nodes) is
        # fuel as it arrives, a fuel compressor's or preheater's work
        # included: it is left out whole (#1456 review: subtracting the fuel at the
        # boundary's Tt put a fuel turbomachine's work into the oxidizer, up
        # to +2096 K on Tt_without_fuel).
        fuel_nodes = self._fuel_only_nodes(fnode, ctx=ctx)
        m_u, H_u, mY_u = 0.0, 0.0, [0.0] * n
        m_direct = 0.0
        for m, Tt, Y, src in self._node_inflow_streams(fnode.combustor, ctx=ctx):
            if m <= 0.0:
                continue
            if src is not None and src in fuel_nodes:
                m_direct += m
                continue
            m_u += m
            H_u += m * float(cb.h_mass(float(Tt), list(cb.mass_to_mole(Y))))
            mY_u = [a_ + m * y for a_, y in zip(mY_u, Y, strict=True)]
        # The fuel still in the other streams (a premix): the fuel that flows
        # out of the boundary (its unknown at a root, what actually left it
        # where the mass rows do not close) less what came on its own path,
        # taken out at the boundary's Tt. Through adiabatic mixing that is
        # exact (the air alone keeps its Tt; the fuel route does not change
        # the answer). Work or heat on a stream the fuel shares with the air
        # (a compressor after a premix plenum) is then all counted to the
        # oxidizer: its fuel share is not separable here.
        m_f = max(self._fuel_out(fnode, x) - m_direct, 0.0)
        m_ox = m_u - m_f
        if m_ox <= max(1e-12, 1e-9 * (m_u + m_direct)):
            return [], Y_f
        Y_ox = [max(a_ - m_f * y, 0.0) / m_ox for a_, y in zip(mY_u, Y_f, strict=True)]
        total = sum(Y_ox)
        Y_ox = [y / total for y in Y_ox]
        X_ox = list(cb.mass_to_mole(Y_ox))
        H_ox = H_u - m_f * float(cb.h_mass(float(fnode.Tt), X_f))
        h_ox = H_ox / m_ox
        if m_f > 0.0:
            h_alone = self._oxidizer_enthalpy_alone(fnode, x, fuel_nodes, ctx)
            if h_alone is not None:
                h_ox = h_alone
        T_ox = float(cb.calc_T_from_h_mass(h_ox, X_ox, T_guess=float(fnode.Tt)))
        return [(m_ox, T_ox, Y_ox)], Y_f

    def _oxidizer_enthalpy_alone(
        self,
        fnode: "FuelBoundary",
        x: np.ndarray,
        fuel_nodes: set[str],
        ctx: EvalContext,
    ) -> float | None:
        """The oxidizer's specific enthalpy into the combustor along its own
        path, where a turbomachine on the way works on a stream that carries
        this controller's premixed fuel (#1459); None elsewhere (the
        subtraction at the fuel's Tt is exact through adiabatic mixing).

        Taking the fuel out at the combustor counted all of a shared
        machine's work to the oxidizer: air and CH4 premixed and compressed
        at PR 4 read 478 K lean and 558 K rich, air compressed alone 470 K.
        A turbomachine's outlet Tt depends on its inlet Tt and composition
        only, so the oxidizer's own arrival is a propagation with every flow
        reduced to its oxidizer part: each element's flow times (1 - z) of
        the node it comes from, z the fuel's mass fraction there
        (``_premixed_fuel_fraction``). The fuel's injections then carry
        nothing, and each node mixes its oxidizer streams by their own flows
        (#1493 review: zeroing the injections alone kept the fuel's mass in
        every flow downstream and mis-weighted a bypass joining a compressed
        premix by up to 17 K). A fixed heat (an EnergyBoundary's Q) on a node
        the fuel passes is counted to the oxidizer; a wall's heat is the one
        the oxidizer alone takes there."""
        try:
            z, inflow = self._premixed_fuel_fraction(fnode, fuel_nodes, ctx)
            # The combustor's own products coming back to it (exhaust
            # recirculated into the premix, or into an air line that feeds the
            # combustor, or their heat through a wall): the oxidizer-only
            # propagation burns nothing and would
            # return them cold (#1493 review round 2: 564 K against 600 K,
            # main 605 K; round 3: a second air line fed by the exhaust, 548 K
            # against 577 K). The subtraction is kept wherever the products
            # reach the combustor again or a node carrying the fuel.
            succ: dict[str, set[str]] = {}
            into_combustor = [
                (m, src)
                for m, _, _, src in self._node_inflow_streams(fnode.combustor, ctx=ctx)
                if m > 0.0
            ]
            for nid, streams in (*inflow.items(), (fnode.combustor, into_combustor)):
                for _, src in streams:
                    if src is not None:
                        succ.setdefault(src, set()).add(nid)
            # A wall carries the products' heat as a stream carries their mass
            # (a recuperator, a liner walled to the inlet annulus): the oxidizer
            # alone would see cold exhaust on its other side (#1493 review
            # round 4: 470 K against 618 K, main 623 K). Each side reaches the
            # other.
            if self.network.thermal_coupling_enabled:
                for wall in self.network.walls.values():
                    sides = []
                    for end in wall.heated_endpoints:
                        el = self.network.elements.get(end)
                        sides.append({el.from_node, el.to_node} if el is not None else {end})
                    for a, side_a in enumerate(sides):
                        for b, side_b in enumerate(sides):
                            if a != b:
                                for n_a in side_a:
                                    succ.setdefault(n_a, set()).update(side_b)
            seen: set[str] = set()
            stack = [fnode.combustor]
            while stack:
                for nid in succ.get(stack.pop(), ()):
                    if nid == fnode.combustor or z.get(nid, 0.0) > 0.0:
                        return None
                    if nid not in seen:
                        seen.add(nid)
                        stack.append(nid)
            two = self._two_port_mdot_indices()
            shared = False
            for el in self.network.elements.values():
                i_m = two.get(el.id)
                if (
                    isinstance(el, TurbomachineElement)
                    and i_m is not None
                    and float(x[i_m]) > 0.0
                    and z.get(el.from_node, 0.0) > 0.0
                ):
                    shared = True
            if not shared:
                return None
            xp = np.array(x, dtype=float)
            for el in self.network.elements.values():
                i_m = two.get(el.id)
                if i_m is None:
                    if any(z.get(n, 0.0) > 0.0 for n in el.all_source_nodes()):
                        return None  # fuel through a junction: not split here
                    continue
                m = float(x[i_m])
                src = el.from_node if m >= 0.0 else el.to_node
                xp[i_m] = m * (1.0 - z.get(src, 0.0))
            ctx_alone = EvalContext()
            # Untorn: a tear's unknown is the fuelled loop's Tt, not the
            # oxidizer's own; read from x it held a premix loop at the mixture
            # temperature (972 K against 994 K lean, 766 against 913 rich).
            # Not one of the solve's evaluations: it neither warns nor uses up
            # the solver's one "did not settle" warning.
            warned = getattr(self, "_propagation_cap_warned", False)
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    self._propagate_states(
                        xp, with_relay=False, ctx=ctx_alone, untorn=True, without_fuel=fnode.id
                    )
            finally:
                self._propagation_cap_warned = warned
            if not ctx_alone.propagation_settled:
                # The oxidizer's own loop has no fixed point here (its gain
                # at or above 1, at a failed solve's iterate): the last pass
                # read 8.4e23 K (#1493 review of the untorn path).
                return None
            alone = self._node_inflow_streams(fnode.combustor, ctx=ctx_alone)
        except (ValueError, RuntimeError):
            return None
        m_tot, H = 0.0, 0.0
        for m, Tt, Y, src in alone:
            if m <= 0.0 or (src is not None and src in fuel_nodes):
                continue
            m_tot += m
            H += m * float(cb.h_mass(float(Tt), list(cb.mass_to_mole(Y))))
        return H / m_tot if m_tot > 0.0 else None

    def _premixed_fuel_fraction(
        self, fnode: "FuelBoundary", fuel_nodes: set[str], ctx: EvalContext
    ) -> tuple[dict[str, float], dict[str, list[tuple[float, str | None]]]]:
        """The mass fraction z of this controller's fuel in each node's gas at
        the propagated point, up to its combustor (#1459), and the positive streams into each
        node it was taken from.

        z is 1 on the nodes that hold fuel alone and 0 at a pressure boundary
        or an inline injection (a stream with no source node); every other
        node takes the flow-weighted mean of what arrives: a passive scalar
        along the streams the propagation mixes. Not from the composition: a
        fuel's main species can be in the oxidizer too (N2 in a H2/N2 blend,
        CO2 in biogas; #1493 review). Solved as one linear system, so a loop
        around the premix is settled exactly (#1493 review round 2: a sweep
        capped at the node count stopped short at the loop's recirculation
        ratio per sweep, z 0.2941 against 0.3013). A boundary something flows
        into is no fuel-alone node: its own supply is fuel, what arrives is
        not (#1263)."""
        nodes = self.network.nodes
        inflow: dict[str, list[tuple[float, str | None]]] = {}
        for nid, node in nodes.items():
            if nid in fuel_nodes or nid == fnode.combustor or isinstance(node, PressureBoundary):
                continue
            streams = [
                (m, src) for m, _, _, src in self._node_inflow_streams(nid, ctx=ctx) if m > 0.0
            ]
            if streams:
                inflow[nid] = streams
        order = list(inflow)
        at = {nid: k for k, nid in enumerate(order)}
        A = np.eye(len(order))
        b = np.zeros(len(order))
        for nid, streams in inflow.items():
            m_tot = sum(m for m, _ in streams)
            for m, src in streams:
                if src in fuel_nodes or (src is None and nid == fnode.id):
                    b[at[nid]] += m / m_tot
                elif src in at:
                    A[at[nid], at[src]] -= m / m_tot
        z = dict.fromkeys(fuel_nodes, 1.0)
        if order:
            sol = np.linalg.solve(A, b)
            if not np.all(np.isfinite(sol)):
                raise ValueError("premixed fuel fraction: no solution")
            z.update({nid: float(min(max(v, 0.0), 1.0)) for nid, v in zip(order, sol, strict=True)})
        return z, inflow

    def _fuel_only_nodes(self, fnode: "FuelBoundary", ctx: EvalContext) -> set[str]:
        """The fuel boundary, unless something flows into it (#1263), and the
        nodes whose every positive inflow at x comes from one of them: the
        nodes holding fuel alone, up to (not including) the combustor. Decided
        from the streams at x, not from the topology: a node one element feeds
        can still take two sources (a merging tee, an ejector), an injection
        (an inline MassFlowBoundary) or air through a reversed element, and
        two fuel branches can rejoin (#1456 review round 2). Only the nodes
        downstream of the boundary are candidates."""
        g = self.network
        cand: list[str] = []
        seen = {fnode.id}
        stack = [fnode.id]
        while stack:
            for e in g.get_downstream_elements(stack.pop()):
                for nid in e.all_sink_nodes():
                    if nid in seen or nid == fnode.combustor:
                        continue
                    seen.add(nid)
                    if not g.nodes[nid].is_flow_boundary:
                        cand.append(nid)
                        stack.append(nid)
        inflow_src: dict[str, list[str | None]] = {}
        for nid in (fnode.id, *cand):
            pos = [(m, src) for m, _, _, src in self._node_inflow_streams(nid, ctx=ctx) if m > 0.0]
            m_tot = sum(m for m, _ in pos)
            cut = _FUEL_STREAM_REL_TOL * m_tot
            inflow_src[nid] = [src for m, src in pos if m > cut]
        if any(src is not None for src in inflow_src[fnode.id]):
            return set()
        # Out with every node that something else flows into, until none is
        # left: a loop of nodes that feed each other (compressed fuel spilling
        # back round its compressor) stays in, where growing the set from the
        # boundary never let it in (#1531).
        fuel = {fnode.id, *(nid for nid in cand if inflow_src[nid])}
        changed = True
        while changed:
            mixed = {nid for nid in fuel for src in inflow_src[nid] if src not in fuel}
            mixed.discard(fnode.id)
            fuel -= mixed
            changed = bool(mixed)
        # Of those, the ones the boundary feeds: a loop turning by itself
        # holds whatever was in it.
        fed = {fnode.id}
        changed = True
        while changed:
            more = {nid for nid in fuel - fed if any(src in fed for src in inflow_src[nid])}
            fed |= more
            changed = bool(more)
        return fed

    @staticmethod
    def _as_stream(m: float, T: float, Y: list[float]) -> Any:
        st = cb.Stream()
        st.set_T(T)
        st.set_P(101325.0)
        st.set_X(list(cb.mass_to_mole(Y)))
        st.set_mdot(m)
        return st

    def _fuel_stoich_T(
        self,
        fnode: "FuelBoundary",
        streams: list[tuple[float, float, list[float]]],
        Y_f: list[float],
    ) -> float:
        """The combustor's Tt with exactly the stoichiometric injected fuel for
        given oxidizer ``streams`` and fuel ``Y_f`` (peak of the reachable
        complete-combustion window)."""
        if not streams:
            return float("nan")
        try:
            ox = cb.mix([self._as_stream(m, T, Y) for m, T, Y in streams])
            Y_ox = list(cb.mole_to_mass(list(ox.X)))
            o2_spare = Y_ox[list(cb.species.names).index("O2")] - float(
                cb.oxygen_required_per_kg_mixture(list(ox.X))
            )
            need_f = float(cb.oxygen_required_per_kg_mixture(list(cb.mass_to_mole(Y_f))))
            if o2_spare <= 0.0 or need_f <= 0.0:
                return float("nan")
            m_st = float(ox.mdot) * o2_spare / need_f
            mixed = cb.mix([ox, self._as_stream(m_st, float(fnode.Tt), Y_f)])
            return float(cb.complete_combustion(mixed.T, list(mixed.X), mixed.P).T)
        except (ValueError, RuntimeError):
            return float("nan")

    def _fuel_reactant_view(
        self,
        fnode: "FuelBoundary",
        x: np.ndarray,
        sol_dict: dict[str, Any],
        ctx: EvalContext,
    ) -> tuple[float, float]:
        """(phi, Tt with no injected fuel) at the combustor, from the unburnt
        reactants (#892).

        phi = O2 required by the reactants' combustible species / O2 they
        carry (oxygen_required_per_kg_mixture over Y_O2). The products'
        elemental phi would count the H of water vapour in humid air as fuel
        (0.026 at 60% RH). The Tt with no injected fuel is the oxidizer
        inflows burnt alone -- above their mixing T when they carry fuel."""
        streams, Y_f = self._fuel_inflows(fnode, x, ctx=ctx)
        if not streams:
            return float("nan"), float("nan")
        try:
            names = list(cb.species.names)
            i_o2 = names.index("O2")
            m_f = self._fuel_out(fnode, x)
            m_tot = sum(m for m, _, _ in streams) + m_f
            Y_u = [
                (sum(m * Y[k] for m, _, Y in streams) + m_f * Y_f[k]) / m_tot
                for k in range(len(names))
            ]
            o2_have = Y_u[i_o2]
            o2_need = float(cb.oxygen_required_per_kg_mixture(list(cb.mass_to_mole(Y_u))))
            phi = o2_need / o2_have if o2_have > 0.0 else float("inf")
            T_without = self._fuel_T_without(streams)
        except (ValueError, RuntimeError):
            return float("nan"), float("nan")
        return phi, T_without

    def _fuel_T_without(self, streams: list[tuple[float, float, list[float]]]) -> float:
        """The oxidizer streams burnt alone: their mixing T, or above it when
        they carry fuel of their own (complete combustion)."""
        ox = cb.mix([self._as_stream(m, T, Y) for m, T, Y in streams])
        if float(cb.oxygen_required_per_kg_mixture(list(ox.X))) > 0.0:
            return float(cb.complete_combustion(ox.T, list(ox.X), ox.P).T)
        return float(ox.T)

    def _fuel_window_reason(
        self,
        fnode: "FuelBoundary",
        streams: list[tuple[float, float, list[float]]],
        Y_f: list[float],
        T_without: float,
        where: str,
    ) -> str:
        """Why a fuel controller's target is outside its reachable window
        with this oxidizer (#892): not above the oxidizer's Tt (what the
        combustor reaches with no injected fuel), on either branch, or above
        the stoichiometric peak; "" when it is inside.

        Rich, a target below the oxidizer's Tt but above the fuel's has a
        root at very rich phi (~ 40 for 700 K with air at 800 K and CH4 at
        300 K): the fuel as a coolant, not combustion. It is refused by rule,
        before the solve where the inputs fix the oxidizer and after it at any
        root, so the outcome never depends on whether Newton finds it (owner
        decision 2026-11-13: no real-world use)."""
        fid = fnode.id
        if math.isfinite(T_without) and fnode.Tt_target <= T_without:
            T_mix = float(cb.mix([self._as_stream(m, T, Y) for m, T, Y in streams]).T)
            carries = " (the oxidizer carries fuel of its own)" if T_without > T_mix + 1.0 else ""
            return (
                f"FuelBoundary '{fid}': the target {fnode.Tt_target:.1f} K is not "
                f"above the oxidizer's Tt, what the combustor reaches with no injected fuel, "
                f"{T_without:.1f} K{carries}{where}: no combustion operating point exists. "
                "A non-reacting solution with the fuel as a coolant at very rich phi is "
                "deliberately not returned."
            )
        T_peak = self._fuel_stoich_T(fnode, streams, Y_f)
        if math.isfinite(T_peak) and fnode.Tt_target > T_peak:
            return (
                f"FuelBoundary '{fid}': the target {fnode.Tt_target:.1f} K "
                f"is above the peak, {T_peak:.1f} K at stoichiometric: the hottest "
                f"this fuel burns in this oxidizer (complete combustion){where}."
            )
        return ""

    def _fuel_guess(
        self, node: "FuelBoundary", mdot_guess: dict[str, float], ref: dict[str, Any]
    ) -> float:
        """A FuelBoundary's start on its branch (#892): the fuel that takes the
        combustor's other inflows (their guessed flows, at their sources' Tt and
        composition) to the target on the chosen side of stoichiometric, by
        complete combustion. An explicit ``m_dot_guess`` wins."""
        comb = node.combustor
        fuel_path = node._fuel_path_elements(self.network)
        inflow = [e for e in self.network.get_upstream_elements(comb) if e.id not in fuel_path]
        m_air_guessed = sum(abs(mdot_guess.get(e.id, ref["m_dot"])) for e in inflow)
        m_air = m_air_guessed or ref["m_dot"]
        sources = self._fuel_oxidizer_sources(node)
        # Known before the solve: no source can supply oxidizer -- none
        # upstream, or only fixed flows of zero. Every flow could then vanish
        # and the Tt row be met by an undetermined state (a "root" Linux CI
        # returned as a success), so it is refused here.
        if all(
            isinstance(n, MassFlowBoundary)
            and not isinstance(n, FuelBoundary)
            and abs(float(n.m_dot)) <= _FUEL_MIN_OXIDIZER_FLOW
            for n in sources
        ):
            raise ValueError(
                f"FuelBoundary '{node.id}': the combustor {comb!r} gets no oxidizer flow "
                "(no source upstream of it supplies any): the fuel has nothing to burn with."
            )
        temps = [float(n.Tt) for n in sources if getattr(n, "Tt", None) is not None]
        T_ox = float(np.mean(temps)) if temps else float(ref["T"])
        Y_ox = next((n.Y for n in sources if getattr(n, "Y", None) is not None), ref["Y"])
        Y_f = (
            node.Y
            if node.Y is not None
            else list(cb.species.to_mass(cb.species.pure_species("CH4")))
        )
        # Kept for the diagnosis of a failed solve: at a point where the mass
        # rows do not close (a premix plenum), the at-point oxidizer is not
        # the network's.
        start = _FuelStart(
            oxidizer=(
                [(m_air_guessed, T_ox, list(Y_ox))]
                if sources and m_air_guessed > _FUEL_MIN_OXIDIZER_FLOW
                else []
            )
        )
        self._fuel_starts[node.id] = start
        if node.m_dot_guess is not None:
            return float(node.m_dot_guess)
        try:
            m = self._fuel_flow_for(node, m_air, T_ox, list(Y_ox), list(Y_f))
            # The unknown is ln(m_dot): a start at ~0 leaves Newton no slope.
            return max(m, 1e-9 * m_air)
        except (ValueError, RuntimeError) as exc:
            # No root on that branch at the guessed oxidizer state: start lean
            # and small; the solve then reports whether the target is
            # reachable, with this reason.
            method = getattr(self.network.nodes.get(comb), "method", "complete")
            start.note = (
                f"No {node.branch} root at the start ({exc}; oxidizer {T_ox:.1f} K, "
                f"{method} combustion)."
            )
            return 0.01 * m_air

    def _fuel_oxidizer_sources(self, node: "FuelBoundary") -> list[NetworkNode]:
        """The oxidizer's sources: every flow boundary upstream of the
        combustor that is not this fuel (a premix plenum's air, or direct)."""
        seen: set[str] = set()
        stack = [node.combustor]
        sources: list[NetworkNode] = []
        while stack:
            nid = stack.pop()
            for e in self.network.get_upstream_elements(nid):
                # Every source, so a merging tee's branch leg counts (#1436).
                for up in e.all_source_nodes():
                    if up in seen or up == node.id:
                        continue
                    seen.add(up)
                    upn = self.network.nodes[up]
                    if isinstance(upn, (PressureBoundary, MassFlowBoundary)):
                        sources.append(upn)
                    else:
                        stack.append(up)
        return sources

    def _fuel_flow_for(
        self,
        node: "FuelBoundary",
        m_air: float,
        T_ox: float,
        Y_ox: list[float],
        Y_f: list[float],
    ) -> float:
        """The fuel flow that burns ``m_air`` of oxidizer to the target on the
        node's branch by the combustor's own model (mix, then
        complete_combustion with its smooth phi blending, or
        combustion_equilibrium for an equilibrium combustor): bisection, exact
        to 1e-6 K; lean on [0, stoichiometric], rich on [stoichiometric, 10 x].
        It finds a target a fraction of a kelvin above the no-fuel Tt, which
        a coarse search returns as no fuel.

        Rich of stoichiometric the two models part far: at phi 2.2, 1500 K by
        equilibrium is 2020 K complete, so a complete-combustion start for an
        equilibrium combustor began at about twice the root's fuel flow and
        reached the rich root only through the LM fallback, or not at all."""
        comb = self.network.nodes.get(node.combustor)
        equilibrium = getattr(comb, "method", "complete") == "equilibrium"
        ox = self._as_stream(m_air, T_ox, Y_ox)
        X_ox = list(ox.X)
        own = float(cb.oxygen_required_per_kg_mixture(X_ox))
        o2 = Y_ox[list(cb.species.names).index("O2")] - own
        need = float(cb.oxygen_required_per_kg_mixture(list(cb.mass_to_mole(Y_f))))
        if o2 <= 0.0 or need <= 0.0:
            raise ValueError("no oxygen to spare, or nothing to burn")
        m_st = m_air * o2 / need

        def burnt(m: float) -> float:
            if m <= 0.0:
                if own > 0.0:
                    return float(cb.complete_combustion(ox.T, X_ox, ox.P).T)
                return float(ox.T)
            mixed = cb.mix([ox, self._as_stream(m, float(node.Tt), Y_f)])
            if equilibrium:
                return float(cb.combustion_equilibrium(mixed.T, list(mixed.X), mixed.P).state.T)
            return float(cb.complete_combustion(mixed.T, list(mixed.X), mixed.P).T)

        lo, hi = (0.0, m_st) if node.branch == "lean" else (m_st, 10.0 * m_st)
        f_lo = burnt(lo) - node.Tt_target
        f_hi = burnt(hi) - node.Tt_target
        if f_lo * f_hi > 0.0:
            raise ValueError(
                f"target outside [{burnt(lo):.1f}, {burnt(hi):.1f}] K on the {node.branch} side"
            )
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            f_mid = burnt(mid) - node.Tt_target
            if abs(f_mid) < 1e-6 or hi - lo <= 1e-15 * m_st:
                return mid
            if (f_mid > 0.0) == (f_lo > 0.0):
                lo, f_lo = mid, f_mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    def _fuel_fixed_oxidizer(
        self, node: "FuelBoundary"
    ) -> list[tuple[float, float, list[float]]] | None:
        """The oxidizer a fuel controller's combustor burns, as fixed-flow
        streams [(m_dot, Tt, Y)], when the inputs alone fix it (#1114); None
        otherwise.

        Fixed means: everything upstream of the combustor is an in-tree of
        plain OrificeElement / LosslessConnectionElement edges (no wall on
        any) through PlenumNodes with no energy boundary, whose leaves are
        this fuel and fixed-flow MassFlowBoundaries (m_dot above
        _FUEL_MIN_OXIDIZER_FLOW, one edge each); and the combustor, with no
        energy boundary, has exactly one other edge, its outflow. Mass
        balance from the leaves then fixes every flow in the tree, all
        towards the combustor whatever the pressures, and those edges and
        nodes conserve total enthalpy and composition. So at ANY root the
        combustor burns the fuel with exactly these streams, and with the
        single outflow nothing else enters it. A PressureBoundary leaf is
        not fixed: its flow can reverse and carry other gas in."""
        net = self.network
        comb = net.nodes.get(node.combustor)
        if type(comb) is not CombustorNode or comb.energy_boundaries:
            return None
        walled: set[str] = set()
        for w in net.walls.values():
            walled.update(e for e in (w.element_a, w.element_b) if e)
        touching: dict[str, list[Any]] = {}
        for e in net.elements.values():
            for nid in {*e.all_source_nodes(), *e.all_sink_nodes()}:
                touching.setdefault(nid, []).append(e)

        def plain(e: Any) -> bool:
            return (
                type(e) in (OrificeElement, LosslessConnectionElement)
                and e.id not in walled
                and not _is_closed_restriction(e)
            )

        outflow = [e for e in touching.get(comb.id, []) if e.to_node != comb.id]
        if len(outflow) != 1 or comb.id in outflow[0].all_sink_nodes():
            return None
        stack = [e for e in touching.get(comb.id, []) if e.to_node == comb.id]
        seen: set[str] = set()
        fuel_seen = False
        streams: list[tuple[float, float, list[float]]] = []
        while stack:
            e = stack.pop()
            up = e.from_node
            if not plain(e) or up in seen or up == comb.id:
                return None
            seen.add(up)
            n = net.nodes[up]
            edges = touching.get(up, [])
            if n is node or type(n) is MassFlowBoundary:
                if len(edges) != 1 or edges[0] is not e:
                    return None
                if n is node:
                    fuel_seen = True
                    continue
                if n.Tt is None or n.Y is None or float(n.m_dot) <= _FUEL_MIN_OXIDIZER_FLOW:
                    return None
                streams.append((float(n.m_dot), float(n.Tt), list(n.Y)))
            elif type(n) is PlenumNode and not getattr(n, "energy_boundaries", None):
                for other in edges:
                    if other is e:
                        continue
                    if other.to_node != up:
                        return None
                    stack.append(other)
            else:
                return None
        return streams if fuel_seen and streams else None

    def _fuel_proven_unreachable(self, node: "FuelBoundary") -> tuple[str, float]:
        """Why no root of the solve can meet this fuel controller's target on
        its branch, proven from the inputs alone (#1114), or "" when that
        cannot be proven (the solve then decides, as before); and the Tt with
        no injected fuel.

        Only with the oxidizer fixed (``_fuel_fixed_oxidizer``). The
        combustor's Tt is then a function T(r) of the fuel to oxidizer ratio
        alone (ideal gas: mixing and complete combustion do not depend on P),
        and, complete combustion being exothermic and its heat release per kg
        of fuel above the fuel's own sensible heat up to the flame:

        - lean, T(r) rises from T(0), the Tt with no injected fuel, to
          stoichiometric, so a target below T(0) has no lean root (the
          partial equilibrium is complete combustion when lean);
        - T(r) for every r is at most T_hi, complete combustion WITHOUT the
          phi = 0 / phi = 1 smoothing at stoichiometric (the smoothing burns
          less, rich fuel only dilutes), so a target above T_hi has no root.

        Refused by rule, not by proof: a rich target below T(0), the
        oxidizer's Tt, either method. Above the fuel's Tt it has a root at
        large phi -- the fuel as a coolant (phi ~ 44 for 700 K with air at
        800 K and CH4 at 300 K) -- which is deliberately not returned
        (_fuel_window_reason); the same rule rejects such a root after the
        solve. With the oxidizer fixed, T(0) is known here, so the solve is
        skipped. Not proven, and left to the solve: a rich target above T_hi
        for an equilibrium combustor, whose reforming is P-dependent and at
        very rich phi runs above complete combustion. A root on the other
        branch is refused after the solve anyway. A margin of
        _FUEL_PROOF_MARGIN_K keeps targets at the window's ends to the solve
        (and its rule after it)."""
        streams = self._fuel_fixed_oxidizer(node)
        if streams is None:
            return "", math.nan
        try:
            Y_f = list(node.Y if node.Y is not None else cb.mole_to_mass(cb.species.dry_air()))
            ox = cb.mix([self._as_stream(m, T, Y) for m, T, Y in streams])
            X_ox = list(ox.X)
            Y_ox = list(cb.mole_to_mass(X_ox))
            o2 = Y_ox[list(cb.species.names).index("O2")] - float(
                cb.oxygen_required_per_kg_mixture(X_ox)
            )
            need = float(cb.oxygen_required_per_kg_mixture(list(cb.mass_to_mole(Y_f))))
            if o2 <= 0.0 or need <= 0.0:
                return "", math.nan
            m_st = float(ox.mdot) * o2 / need
            mixed = cb.mix([ox, self._as_stream(m_st, float(node.Tt), Y_f)])
            T_hi = float(
                cb.complete_combustion(
                    mixed.T, list(mixed.X), mixed.P, smooth_phi0=False, smooth_phi1=False
                ).T
            )
            T_without = self._fuel_T_without(streams)
        except (ValueError, RuntimeError):
            return "", math.nan
        complete = getattr(self.network.nodes[node.combustor], "method", "complete") == "complete"
        target = float(node.Tt_target)
        # Below the oxidizer's Tt: no lean root (proof), and rich refused by
        # rule (no fuel-as-coolant root), on either method.
        proven = target < T_without - _FUEL_PROOF_MARGIN_K or (
            target > T_hi + _FUEL_PROOF_MARGIN_K and (node.branch == "lean" or complete)
        )
        if not proven:
            return "", math.nan
        return self._fuel_window_reason(node, streams, Y_f, T_without, ""), T_without

    def _fuel_refused_before_solve(self) -> dict[str, Any] | None:
        """A failed result, without a Newton search, when a fuel controller's
        target is proven unreachable from the inputs (#1114,
        ``_fuel_proven_unreachable``); None otherwise. The reason is the one
        a failed solve reports."""
        fuels = [n for n in self.network.nodes.values() if isinstance(n, FuelBoundary)]
        if not fuels:
            return None
        self.network.resolve_all_topology()
        proofs = {f.id: self._fuel_proven_unreachable(f) for f in fuels}
        reasons = [why for why, _ in proofs.values() if why]
        if not reasons:
            return None
        self.network.validate()
        self._caught_exceptions = []
        self._caught_count = 0
        self._init_overrides = {}
        x0 = self._build_x0()
        sol: dict[str, Any] = {
            "__success__": False,
            "__message__": (
                "Refused before the solve (the combustor's inflows are fixed by the "
                f"inputs): {' '.join(reasons)}"
            ),
            "__iterations__": 0,
            "__converged__": False,
            "__consistent__": None,
            "__inconsistent_elements__": [],
            "__P_nonpositive__": [],
            "__T_clamped__": [],
            "__heat_faded__": [],
            "__supersonic_chambers__": [],
            "__choked_bounded_junctions__": [],
            "__impossible__": [],
            "__outcome__": SolveOutcome.NOT_CONVERGED,
            "__final_norm__": float("inf"),
            "__worst_residuals__": [],
            "__unknown_names__": list(self.unknown_names),
            "__x_solution__": list(x0),
        }
        for f in fuels:
            sol[f"{f.id}.m_dot"] = float("nan")
            sol[f"{f.id}.phi"] = float("nan")
            sol[f"{f.id}.Tt_target"] = float(f.Tt_target)
            sol[f"{f.id}.Tt_without_fuel"] = proofs[f.id][1]
            sol[f"{f.id}.rich_branch"] = 1.0 if f.branch == "rich" else 0.0
        return self._with_caught(sol)

    def _guess_start(
        self,
    ) -> tuple[
        dict[str, Any], dict[str, float], dict[str, float], dict[str, float], dict[str, float]
    ]:
        """The cold start's estimates for the network ``self.network`` holds:
        (reference state, node pressures, element mass flows, FuelBoundary
        starts, tee branch flows). ``_build_x0`` runs it once per flow
        component (#899)."""
        ref = self._infer_reference_state()
        p_guess = self._propagate_pressure_guess(ref)
        mdot_guess = self._propagate_mdot_guess(ref)
        if self.resistance_seed:
            seeded = self._resistance_network_guess(ref)
            if seeded is not None:
                p_guess.update(seeded[0])
                mdot_guess.update(seeded[1])

        # A FuelBoundary's start (#892), from the other guessed inflows of its
        # combustor; the element that carries the fuel starts at that flow too,
        # or Newton begins with a mass balance decades out.
        # Its own m_dot is then that start until the first evaluation; the
        # estimates above never read it (``_given_m_dot``, #1163).
        fuel_start: dict[str, float] = {}
        for nid, node in self.network.nodes.items():
            if isinstance(node, FuelBoundary):
                g = self._fuel_guess(node, mdot_guess, ref)
                fuel_start[nid] = g
                for eid in node._fuel_path_elements(self.network):
                    mdot_guess[eid] = g

        # Bernoulli-based initial guess for TeeJunctionElement unknowns.
        # The generic mdot_guess propagator seeds from ref["m_dot"]=0.1 (arbitrary
        # when no MassFlowBoundary exists), but tee flows scale as A*sqrt(2*rho*dP)
        # which can be O(1) kg/s for typical pressure differences.  A factor-of-10
        # error in the starting mass flow prevents Newton from converging.
        from .components import TeeJunctionElement as _TeeJE

        _ref_X_tee = list(cb.mass_to_mole(ref["Y"]))
        _rho_tee = float(cb.density(ref["T"], ref["P"], _ref_X_tee))
        _a_tee = float(cb.speed_of_sound(ref["T"], _ref_X_tee))
        _gamma_tee = float(cb.isentropic_expansion_coefficient(ref["T"], _ref_X_tee))
        _mach_cap_target = 0.3
        _term_tee = 1.0 + 0.5 * (_gamma_tee - 1.0) * _mach_cap_target**2
        _exp_tee = -(_gamma_tee + 1.0) / (2.0 * (_gamma_tee - 1.0))
        _mdot_ratio_tee = _mach_cap_target * _term_tee**_exp_tee

        def _node_pt(n: str) -> float:
            node = self.network.nodes[n]
            if isinstance(node, PressureBoundary):
                return float(node.Pt)
            return p_guess.get(n, ref["P"])

        _tee_branch_guess: dict[str, float] = {}
        for _eid, _elem in self.network.elements.items():
            if not isinstance(_elem, _TeeJE):
                continue
            _src = _elem.all_source_nodes()
            _snk = _elem.all_sink_nodes()
            _pt_src = max(_node_pt(n) for n in _src)
            _pt_snk = min(_node_pt(n) for n in _snk)
            _dP_total = max(_pt_src - _pt_snk, 1.0)
            # F_C may be None before topology is resolved (e.g. when _build_x0
            # is called directly before NetworkSolver.solve resolves topology).
            # Skip the Bernoulli estimate and fall back to the propagated guess.
            if not _elem.F_C:
                continue
            # Mach cap: the tee duct cannot carry more than M=0.3 at reference
            # conditions.  Without this cap the Bernoulli estimate can overestimate
            # the tee flow by 3x when downstream channel losses are included in the
            # boundary-to-boundary dP, causing Newton to start at a wildly
            # inconsistent mass balance.
            _mdot_cap_tee = _rho_tee * _a_tee * _elem.F_C * _mdot_ratio_tee
            _bernoulli_com = min(
                _elem.F_C * math.sqrt(2.0 * _rho_tee * _dP_total),
                _mdot_cap_tee,
            )
            # Prefer a propagated mdot (e.g. from MassFlowBoundary) over the
            # Bernoulli estimate when the former is larger -- the propagated value
            # is exact when a mass-flow BC seeds the network, while the Bernoulli
            # estimate can be a factor of ~6 too small when only one pressure
            # boundary exists (dP from p_guess is only 0.1% of ref_P).
            mdot_guess[_eid] = max(_bernoulli_com, mdot_guess.get(_eid, 0.0))
            # Branch guess: Bernoulli estimate for the branch arm pressure drop.
            _pt_br = _node_pt(_elem.branch_node)
            if _elem.tee_type == "merging":
                _dP_br = max(_pt_br - _pt_snk, 1.0)
            else:
                _dP_br = max(_pt_src - _pt_br, 1.0)
            _bernoulli_br = min(
                _elem.F_C * math.sqrt(2.0 * _rho_tee * _dP_br),
                mdot_guess[_eid] * 0.75,
            )
            _tee_branch_guess[_eid] = max(_bernoulli_br, mdot_guess[_eid] * 0.25)
        return ref, p_guess, mdot_guess, fuel_start, _tee_branch_guess

    def _build_x0(self) -> np.ndarray:
        """
        Constructs the initial guess vector by gathering all unknowns.

        Pressure unknowns are initialised via topological propagation
        from boundary nodes with an estimated per-element drop.
        Temperature and composition are averaged across boundaries.
        Mass-flow is propagated from ``MassFlowBoundary`` nodes through
        the topology, with conservative capping for compressible elements.

        Returns a flat numpy array.
        """
        # Every residual and Jacobian evaluation needs the unknowns built
        # here, so this is where the model is made the one a solve uses
        # (#1148, #1142): a solver built and evaluated without solve() used
        # to read an unresolved network -- a merge chamber with no inflow
        # elements, its face without the side jets' momentum and without the
        # main stream's relayed T0 and Y columns. One call reaches the
        # resolve's fixed point, so a further one changes nothing; solve()
        # keeps its own calls for a network mutated between solves.
        self.network.resolve_all_topology()
        self.unknown_names = []
        self._unknown_indices = {}
        x0_list = []

        # --- Infer sensible defaults from boundary nodes ----------------
        # Per flow component (#899): a part no element connects to the rest
        # -- a coolant supply -- gets its own reference state. One global
        # reference mixed them: a disconnected 358 K coolant duct beside 19
        # near-sonic 808 K gas paths pulled the reference to 583 K, every gas
        # path started 18% high (density), and the solve landed nine chambers
        # on the supersonic root. A network of one component takes the
        # global path unchanged.
        comps = self._flow_components()
        ref_of: dict[str, dict[str, Any]] = {}
        if len(comps) <= 1:
            ref, p_guess, mdot_guess, fuel_start, _tee_branch_guess = self._guess_start()
        else:
            p_guess, mdot_guess, fuel_start, _tee_branch_guess = {}, {}, {}, {}
            for node_ids, elem_ids in comps:
                with self._component_view(node_ids, elem_ids):
                    r, pg, mg, fs, tb = self._guess_start()
                p_guess.update(pg)
                mdot_guess.update(mg)
                fuel_start.update(fs)
                _tee_branch_guess.update(tb)
                for i in (*node_ids, *elem_ids):
                    ref_of[i] = r
            ref = ref_of[comps[0][0][0]]

        # EnergyBoundary(Tt_target) heat unknowns (#792): {name: (node, eb)}
        target_q = {
            eb.unknown_name: (nid, eb)
            for nid, n in self.network.nodes.items()
            for eb in target_energy_boundaries(n)
        }

        # Iterate through interior nodes and gather unknowns
        for node_id, node in self.network.nodes.items():
            if not isinstance(node, PressureBoundary):
                unknowns = node.unknowns()
                if unknowns:
                    R = ref_of.get(node_id, ref)
                    start_idx = len(x0_list)
                    for unk in unknowns:
                        self.unknown_names.append(unk)
                        guess_dict = getattr(node, "initial_guess", {})
                        if unk in guess_dict:
                            x0_list.append(guess_dict[unk])
                        elif unk in self._init_overrides:
                            x0_list.append(self._init_overrides[unk])
                        elif self._is_pressure_unknown(unk):
                            # A seed is a start, never a state the solve
                            # refuses (#1427): the resistance seed floors at
                            # half the lowest fixed pressure and the walk can
                            # step below 1 Pa, so with a 1.5 Pa inlet a
                            # plenum whose root is 1.4 Pa was seeded at
                            # 0.75 Pa and every attempt ended at its start.
                            # A user guess is kept as given.
                            x0_list.append(max(p_guess.get(node_id, R["P"]), cb.P_FLOOR))
                        elif unk.endswith(".T") or unk.endswith(".Tt"):
                            x0_list.append(R["T"])
                        elif ".Y[" in unk:
                            idx = int(unk.split(".Y[")[1].replace("]", ""))
                            x0_list.append(R["Y"][idx])
                        elif unk in target_q:
                            # Refined below, from the propagated start.
                            x0_list.append(0.0)
                        elif isinstance(node, FuelBoundary) and unk == node.m_dot_unknown:
                            x0_list.append(math.log(max(fuel_start[node_id], 1e-12)))
                        else:
                            x0_list.append(R["m_dot"])
                    self._unknown_indices[node_id] = list(range(start_idx, len(x0_list)))

        # Iterate through elements and gather unknowns (m_dot)
        for elem_id, element in self.network.elements.items():
            unknowns = element.unknowns()
            if unknowns:
                R = ref_of.get(elem_id, ref)
                start_idx = len(x0_list)
                for unk in unknowns:
                    self.unknown_names.append(unk)
                    guess_dict = getattr(element, "initial_guess", {})
                    if unk in guess_dict:
                        x0_list.append(guess_dict[unk])
                    elif unk in self._init_overrides:
                        x0_list.append(self._init_overrides[unk])
                    elif unk.endswith(".m_dot") or unk.endswith(".m_dot_com"):
                        x0_list.append(mdot_guess.get(elem_id, R["m_dot"]))
                    elif unk.endswith(".m_dot_branch"):
                        x0_list.append(
                            _tee_branch_guess.get(
                                elem_id, mdot_guess.get(elem_id, R["m_dot"]) * 0.5
                            )
                        )
                    elif unk.endswith(".P_jct") or unk.endswith(".Pt_jct"):
                        # MultiPortChamberBase: P_jct should be close to the
                        # ambient port static pressure. Use the max boundary Pt
                        # as a stand-in (P_jct >= Pt at every port since the
                        # impulse equation gives P_jct = Pt + q with q >= 0).
                        x0_list.append(R["P"])
                    else:
                        x0_list.append(1.0)
                self._unknown_indices[elem_id] = list(range(start_idx, len(x0_list)))

        # One Tt unknown per recirculation tear node (#1451), after every
        # node's and element's own: a loop's temperature closes in the solve,
        # not by repeated passes. Refined from the first pass below.
        self._tear_index = {}
        self._tear_cut_edges = set()
        self._inline_injections = frozenset(
            n for n in self.network.nodes if self._inline_injection(n)
        )
        tears = self._compute_tear_nodes()
        self._zero_flow_feeds = self._compute_zero_flow_feeds()
        for nid in tears:
            unk = f"{nid}{TEAR_SUFFIX}"
            self._tear_index[nid] = len(x0_list)
            self.unknown_names.append(unk)
            guess = getattr(self.network.nodes[nid], "initial_guess", {})
            x0_list.append(guess.get(unk, self._init_overrides.get(unk, ref_of.get(nid, ref)["T"])))

        # One unknown per name (#1472): two EnergyBoundaries with one id on two
        # nodes gave two "<id>.Q" columns, the name-to-index map kept one, and
        # the solve stalled (no_progress) instead of refusing the network.
        seen: dict[str, list[str]] = {}
        for owner, idxs in self._unknown_indices.items():
            for i in idxs:
                seen.setdefault(self.unknown_names[i], []).append(owner)
        dup = {name: owners for name, owners in seen.items() if len(owners) > 1}
        if dup:
            raise ValueError(
                "NetworkSolver: unknown names must be unique; "
                + "; ".join(f"{name!r} from {', '.join(owners)}" for name, owners in dup.items())
                + " (an EnergyBoundary's heat unknown is '<boundary id>.Q': give each "
                "boundary its own id)"
            )

        # Build name to index mapping
        self._name_to_index = {name: i for i, name in enumerate(self.unknown_names)}

        # MultiPortChamberBase ports carry their throughflow on the outer
        # connecting elements' m_dot unknowns. Stash the resolved global
        # indices on each junction so flow_at_node / flow_jac_at_node can
        # report real port flows during state propagation: collector-port
        # MCNs need them for the Pt = P + 0.5*rho*v^2 closure and for
        # mass-weighted mixing of merging streams.
        from .components import MultiPortChamberBase as _MPCElem

        for element in self.network.elements.values():
            if isinstance(element, _MPCElem):
                element._port_outer_mdot_idx = {
                    outer_id: self._name_to_index[f"{outer_id}.m_dot"]
                    for outer_id in element._port_element_ids
                    if f"{outer_id}.m_dot" in self._name_to_index
                }

        # The propagation order while every flow runs as declared
        if tears:
            self._cut_tear_edges(tears)
        self._topological_order = self._propagation_order(set())

        # Identify the nodes that can receive thermal-wall heat (topology-only;
        # per-evaluation wall heat lives in EvalContext.wall_Q, #1460).
        self._wall_coupled_nodes = set()
        self._wall_sets = {}
        if self.network.thermal_coupling_enabled and self.network.walls:
            self._setup_wall_coupled_nodes()
            self._wall_sets = self._find_wall_sets()

        x0 = np.array(x0_list, dtype=float)
        self._target_q_columns = {
            nid: [(eb, self._name_to_index[name])] for name, (nid, eb) in target_q.items()
        }

        # Cache whether each node's compute_derived_state accepts extra_Q / target_Q.
        # Overrides without them keep working on nodes with neither wall heat nor
        # Tt_target boundaries, but are refused when either applies so heat is never
        # silently dropped (#1460).
        self._derived_state_kwargs = {}
        for nid, node in self.network.nodes.items():
            params = inspect.signature(node.compute_derived_state).parameters
            varkw = any(p.kind is inspect.Parameter.VAR_KEYWORD for p in params.values())
            acc_extra = varkw or "extra_Q" in params
            acc_target = varkw or "target_Q" in params
            self._derived_state_kwargs[nid] = (acc_extra, acc_target)
            needs_wall = nid in self._wall_coupled_nodes
            needs_target = nid in self._target_q_columns
            if (needs_wall and not acc_extra) or (needs_target and not acc_target):
                reasons = []
                if needs_wall and not acc_extra:
                    reasons.append("wall heat ('extra_Q')")
                if needs_target and not acc_target:
                    reasons.append("Tt_target heat ('target_Q')")
                raise TypeError(
                    f"Node '{nid}' ({type(node).__name__}): compute_derived_state() does not "
                    f"accept {' or '.join(reasons)}; overrides on wall-coupled or Tt_target "
                    "nodes must accept keyword arguments 'extra_Q' and 'target_Q' (or **kwargs) "
                    "and forward them to super().compute_derived_state() or _applied_heat()."
                )

        # Cache which element residuals() / diagnostics() take eval_ctx: only
        # PressureLossElement's (its theta source's split, #1460 2c) and
        # ChannelElement's (its Rayleigh exit and composition directions,
        # #1460 2d), so a subclass of another element that forwards **kwargs
        # to its base is never handed a keyword the base does not take (#1484
        # review). A PressureLossElement subclass with a resolved theta source,
        # and any ChannelElement subclass, must accept eval_ctx (or **kwargs)
        # so what it reads from the evaluation is never silently dropped.
        self._elem_residuals_eval_ctx = set()
        self._elem_diagnostics_eval_ctx = set()
        for eid, elem in self.network.elements.items():
            if not isinstance(elem, (PressureLossElement, ChannelElement)):
                continue
            res_params = inspect.signature(elem.residuals).parameters
            res_ok = "eval_ctx" in res_params or any(
                p.kind is inspect.Parameter.VAR_KEYWORD for p in res_params.values()
            )
            if res_ok:
                self._elem_residuals_eval_ctx.add(eid)
            diag_fn = getattr(elem, "diagnostics", None)
            diag_ok = False
            if diag_fn is not None:
                diag_params = inspect.signature(diag_fn).parameters
                diag_ok = "eval_ctx" in diag_params or any(
                    p.kind is inspect.Parameter.VAR_KEYWORD for p in diag_params.values()
                )
                if diag_ok:
                    self._elem_diagnostics_eval_ctx.add(eid)
            if isinstance(elem, ChannelElement):
                needs = "ChannelElement overrides"
            elif getattr(elem, "_theta_source_resolved", None) is not None:
                needs = "PressureLossElement overrides with a theta source"
            else:
                continue
            for method, ok in (("residuals", res_ok), ("diagnostics", diag_ok)):
                if not ok and (method == "residuals" or diag_fn is not None):
                    raise TypeError(
                        f"Element '{eid}' ({type(elem).__name__}): {method}() does not accept "
                        f"'eval_ctx'; {needs} must accept keyword argument 'eval_ctx' "
                        "(or **kwargs) and forward it."
                    )

        self._seed_tears(x0)
        self._seed_chambers_past_sonic(x0)
        if target_q:
            self._seed_target_heat(x0, target_q)
        return x0

    def _compute_zero_flow_feeds(self) -> dict[str, str]:
        """Two-node elements whose flow is zero at every steady state (#1500):
        the only connection of a region holding no flow boundary to the rest.
        Mass conservation over that region leaves the element no flow at a
        root, so its stream is never mixed into the region's node (element id
        -> that node). Kept to a node on a cycle inside the region (a
        tank-held loop), where the region's own streams always arrive; a
        dead-end branch keeps the stream it is fed by."""
        nodes = self.network.nodes
        adj: dict[str, list[tuple[str, str]]] = {n: [] for n in nodes}
        two_node: dict[str, tuple[str, str]] = {}
        for e in self.network.elements.values():
            ends = list(dict.fromkeys([*e.all_source_nodes(), *e.all_sink_nodes()]))
            ends = [n for n in ends if n in nodes]
            if len(ends) == 2:
                two_node[e.id] = (ends[0], ends[1])
            for i, a in enumerate(ends):
                for b in ends[i + 1 :]:
                    adj[a].append((b, e.id))
                    adj[b].append((a, e.id))

        def region(start: str, cut: set[str]) -> set[str]:
            seen = {start}
            stack = [start]
            while stack:
                n = stack.pop()
                for m, eid in adj[n]:
                    if eid not in cut and m not in seen:
                        seen.add(m)
                        stack.append(m)
            return seen

        def on_cycle(n: str, cut: str) -> bool:
            # another element of n's still reaches n's far end without it
            return any(eid != cut and n in region(m, {cut, eid}) for m, eid in adj[n])

        out: dict[str, str] = {}
        for eid, (a, b) in two_node.items():
            for near, far in ((a, b), (b, a)):
                side = region(near, {eid})
                if far in side:
                    break  # not a bridge
                if any(nodes[n].is_flow_boundary for n in side):
                    continue
                if on_cycle(near, eid):
                    out[eid] = near
        return out

    #: A zero-flow feed's mixing weight (#1500): its flow m below d = c M, M
    #: the other streams arriving at its node, enters the mixing as
    #: 2 m^2 / d - m^3 / d^2, zero slope at m = 0 and value and slope m's at
    #: d, so the node's state has no kink where the feed's flow changes sign.
    #: Any c leaves the roots (the feed carries no flow there) and, below 1,
    #: a start whose feed carries the loop's flow untouched. Scan, cold solves
    #: of #1451's loop at -20 to -100 W (5 W steps, 4 paths each with F and J
    #: nudged by 1e-15), cold / retry / failed of 68: main 54 / 11 / 3 (114
    #: s); c = 1e-6, 1e-4, 1e-3 (and 0.01 to 0.9 at -20 to -125 W): 68 / 0 / 0
    #: (5.5 s). From c = 1.5 the start is weighted too: at -120 W it falls
    #: below 0 K and a strict solve raises (test_the_compressor_loop_
    #: converges_to_its_energy_balance). Flat from 1e-6 to 0.9; 1e-3 near
    #: its logarithmic middle. Beyond -125 W the cold start itself fails by
    #: load (#1511) at every c and on main.
    _ZERO_FLOW_FEED_WEIGHT = 1e-3

    def _stream_flow_jac(self, nid: str, elem: Any, src_nid: str, coeffs: Any) -> dict[int, float]:
        """d(stream's m_dot into nid)/dx, as _relay_mix takes it."""
        if elem is None:
            return {}
        if coeffs is not None:
            return dict(coeffs)
        m_indices = self._unknown_indices.get(elem.id)
        if not m_indices:
            return {}
        jac_node = nid if len(elem.all_source_nodes()) == 1 else src_nid
        return dict(elem.flow_jac_at_node(jac_node, m_indices))

    def _weigh_zero_flow_feeds(
        self, nid: str, stream_info: list[tuple], zf_idx: list[int]
    ) -> list[tuple]:
        """A zero-flow feed's stream (#1500) mixed in at its weight below
        c M (_ZERO_FLOW_FEED_WEIGHT) instead of its flow, with its flow
        derivative through m and M. Its flow is 0 at every root, where the
        weight is 0 too: the roots are unchanged."""
        c = self._ZERO_FLOW_FEED_WEIGHT
        others = [i for i in range(len(stream_info)) if i not in zf_idx]
        M = 0.0
        dM: dict[int, float] = {}
        dM_names: dict[str, float] = {}
        named: set[str] = set()
        for i in others:
            s_up, elem, src, coeffs = stream_info[i]
            M += float(s_up.m_dot)
            for j, v in self._stream_flow_jac(nid, elem, src, coeffs).items():
                dM[j] = dM.get(j, 0.0) + v
            # By name each stream of a multi-source element carries the
            # element's total: counted once per element, as
            # _summed_inflow_jac does (#1516 review).
            eid = getattr(s_up, "_element_id", None)
            if eid is None or eid not in named:
                if eid is not None:
                    named.add(eid)
                for name, v in getattr(s_up, "_m_dot_jac_names", {}).items():
                    dM_names[name] = dM_names.get(name, 0.0) + v
        out = list(stream_info)
        for i in zf_idx:
            s_up, elem, src, coeffs = stream_info[i]
            m = float(s_up.m_dot)
            d = c * M
            # m = 0 included: its slope there is the weight's (0), not the
            # mixer's one-sided one (#1516 review).
            if not (m >= 0.0 and m < d):
                continue
            # 2 m^2 / d - m^3 / d^2 below d: zero slope at 0, and value and
            # slope m's at d, above which the stream mixes by its flow.
            r = m / d
            f = m * r * (2.0 - r)
            g_m = r * (4.0 - 3.0 * r)
            g_M = c * r * r * (2.0 * r - 2.0)
            jac = {j: g_m * v for j, v in self._stream_flow_jac(nid, elem, src, coeffs).items()}
            for j, v in dM.items():
                jac[j] = jac.get(j, 0.0) + g_M * v
            # The same derivative by unknown name, for the node's own rows
            # that read a stream's flow (a chamber's momentum, its htc).
            names = {k: g_m * v for k, v in getattr(s_up, "_m_dot_jac_names", {}).items()}
            for k, v in dM_names.items():
                names[k] = names.get(k, 0.0) + g_M * v
            s_up._m_dot_jac_names = names
            s_up.m_dot = f
            out[i] = (s_up, elem, src, jac)
        return out

    def _flow_digraph(self) -> dict[str, set[str]]:
        """Successors of each interior node along the DECLARED flow direction
        (each element's sources to its sinks). Flow boundaries are left out
        (their state is their own), except an inline MassFlowBoundary, one
        with elements in and out: it mixes what arrives with its injection,
        so a loop through it is a loop (#1490). Before the pass reached it, a
        reader took its set Tt, never iterated: a cooled compressor loop
        through one was inconsistent at every load."""
        nodes = self.network.nodes
        succ: dict[str, set[str]] = {
            n: set()
            for n, node in nodes.items()
            if not node.is_flow_boundary or self._inline_injection(n)
        }
        for e in self.network.elements.values():
            for a in e.all_source_nodes():
                if a not in succ:
                    continue
                for b in e.all_sink_nodes():
                    if b in succ and b != a:
                        succ[a].add(b)
        return succ

    def _inline_injection(self, nid: str) -> bool:
        """A MassFlowBoundary with elements in and out: it mixes what arrives
        with its own injection (#481)."""
        return (
            isinstance(self.network.nodes[nid], MassFlowBoundary)
            and bool(self.network.get_upstream_elements(nid))
            and bool(self.network.get_downstream_elements(nid))
        )

    @staticmethod
    def _strong_components(succ: dict[str, set[str]]) -> list[list[str]]:
        """Tarjan's strongly connected components, iteratively, in the
        insertion order of ``succ`` (deterministic)."""
        index: dict[str, int] = {}
        low: dict[str, int] = {}
        on_stack: set[str] = set()
        stack: list[str] = []
        comps: list[list[str]] = []
        counter = 0
        for start in succ:
            if start in index:
                continue
            work = [(start, iter(sorted(succ[start])))]
            index[start] = low[start] = counter
            counter += 1
            stack.append(start)
            on_stack.add(start)
            while work:
                v, it = work[-1]
                advanced = False
                for w in it:
                    if w not in index:
                        index[w] = low[w] = counter
                        counter += 1
                        stack.append(w)
                        on_stack.add(w)
                        work.append((w, iter(sorted(succ[w]))))
                        advanced = True
                        break
                    if w in on_stack:
                        low[v] = min(low[v], index[w])
                if advanced:
                    continue
                work.pop()
                if work:
                    low[work[-1][0]] = min(low[work[-1][0]], low[v])
                if low[v] == index[v]:
                    comp: list[str] = []
                    while True:
                        w = stack.pop()
                        on_stack.discard(w)
                        comp.append(w)
                        if w == v:
                            break
                    comps.append(comp)
        return comps

    def _compute_tear_nodes(self) -> list[str]:
        """The recirculation tear nodes (#1451), fixed at build from the
        declared flow digraph: per cycle (strongly connected component of
        more than one node) a small feedback vertex set, chosen greedily --
        the node with the most in-component in- times out-edges, ties by id --
        until no cycle is left. Each gets a Tt unknown that every node taking
        gas from it reads, so the pass needs no lagged Tt. A
        cycle that only a reversed element creates keeps the lagged passes."""
        succ = self._flow_digraph()
        tears: list[str] = []
        pending = [c for c in self._strong_components(succ) if len(c) > 1]
        while pending:
            comp = set(pending.pop())
            sub = {n: succ[n] & comp for n in comp}
            indeg = dict.fromkeys(comp, 0)
            for a in comp:
                for b in sub[a]:
                    indeg[b] += 1
            # An inline MassFlowBoundary is not a tear (#1490): a reader
            # ahead of it takes its lagged mix (#1496), never a torn Tt. A
            # cycle of injections alone has no tear and settles by lagged
            # passes.
            cand = [n for n in comp if not self.network.nodes[n].is_flow_boundary]
            if not cand:
                continue
            pick = min(cand, key=lambda n: (-(indeg[n] * len(sub[n])), n))
            tears.append(pick)
            rest = {n: {m for m in sub[n] if m != pick} for n in comp if n != pick}
            pending.extend(c for c in self._strong_components(rest) if len(c) > 1)
        order = list(self.network.nodes)
        return sorted(tears, key=order.index)

    def _cut_tear_edges(self, tears: list[str]) -> None:
        """Cut each tear node's edges to the nodes of its own cycle out of the
        propagation order (``_tear_cut_edges``): those readers take its Tt
        unknown and may come first."""
        comp_of: dict[str, int] = {}
        for i, comp in enumerate(self._strong_components(self._flow_digraph())):
            for n in comp:
                comp_of[n] = i
        # Every edge from a tear to a node of its own cycle is cut, whichever
        # way the flow runs: a loop whose flows all reverse (a trial point of
        # #1451 ran N1 -> N3 -> N2 -> N1) still reads its tear's Tt.
        self._tear_cut_edges = {
            (a, b) for a in tears for b in comp_of if b != a and comp_of[b] == comp_of[a]
        }

    def _gas_at_rest(self, x: np.ndarray, ctx: EvalContext) -> dict[str, tuple[float, list[float]]]:
        """The gas (Tt, Y) of the nodes of recirculation loops that carry no
        flow at the root ``x``, and of the dead ends on them (#1637).

        Nothing sets it: what flows there is rounding, and a loop on one 500 K
        tank read 58 to 27,530 K, by the start. It is given the gas that would
        reach it from what supplies it, through a compressor or turbine on the
        way; of several supplies equal parts. For the report alone: ``x``
        stays the root the solver found.

        A region at rest spreads from a torn node, or its neighbours where it
        has flow itself, through elements that carry nothing: those without a
        drive (their ends' Pt agree to _NO_DRIVE_PT_RTOL), those of a shut
        mass-flow boundary, and those that alone join a part without any flow
        boundary to the rest (mass conservation). It ends at its supplies:
        pressure boundaries, and nodes some other element runs into or out of.
        With at most one such node, or boundaries alone, no flow can pass
        through the region. With more, one too small to show in the pressures
        may, and the region is left as solved; so is one a tee or junction
        touches."""
        nodes = self.network.nodes
        elements = self.network.elements
        two = self._two_port_mdot_indices()
        ends = {
            eid: tuple(dict.fromkeys([*e.all_source_nodes(), *e.all_sink_nodes()]))
            for eid, e in elements.items()
        }
        meets: dict[str, list[str]] = {n: [] for n in nodes}
        for eid, ns in ends.items():
            for n in ns:
                meets[n].append(eid)

        def no_drive(eid: str) -> bool:
            if eid not in two:
                return False
            a, b = (float(self._get_node_state(nodes[n], x, ctx).Pt) for n in ends[eid])
            return abs(a - b) <= _NO_DRIVE_PT_RTOL * max(a, b)

        # A torn node sits on a cycle: at rest, two elements of it have no
        # drive. Without one the search below, linear per element, is spared.
        tears = [n for n in self._tear_index if sum(map(no_drive, meets[n])) >= 2]
        if not tears:
            return {}

        # A mass-flow boundary at zero is shut at the end of a line, and a
        # plain node where gas passes through it.
        zero = {
            n
            for n, node in nodes.items()
            if isinstance(node, MassFlowBoundary) and self._boundary_m_dot(node, ctx) == 0.0
        }
        shut = {n for n in zero if len(meets[n]) == 1}
        boundaries = {n for n, node in nodes.items() if node.is_flow_boundary} - zero
        given = {n for n in boundaries if isinstance(nodes[n], MassFlowBoundary)}
        live = {eid: ns for eid, ns in ends.items() if not shut.intersection(ns)}

        def closed_off(start: str, cut: str) -> bool:
            """Whether nothing but ``cut`` joins ``start`` to a flow boundary."""
            seen, stack = {start}, [start]
            while stack:
                n = stack.pop()
                if n in boundaries:
                    return False
                for eid in meets[n]:
                    if eid != cut and eid in live:
                        new = [b for b in live[eid] if b not in seen]
                        seen.update(new)
                        stack.extend(new)
            return True

        def at_rest(eid: str) -> bool:
            if eid not in two:
                return False
            if any(closed_off(n, eid) for n in live[eid]):
                return True
            return not given.intersection(live[eid]) and no_drive(eid)

        resting = {eid for eid in live if at_rest(eid)}
        running = {n for eid, ns in live.items() if eid not in resting for n in ns}
        # A torn node with flow may carry a loop that has none.
        starts = [
            n
            for tear in tears
            for n in (
                [b for eid in meets[tear] if eid in resting for b in live[eid]]
                if tear in running
                else [tear]
            )
            if n not in running and n not in boundaries
        ]
        out: dict[str, tuple[float, list[float]]] = {}
        for start in starts:
            if start in out:
                continue
            region, stack = [start], [start]
            supplies: dict[str, bool] = {}  # whether one is declared to feed it
            while stack:
                n = stack.pop()
                for eid in meets[n]:
                    for b in live.get(eid, ()):
                        if b in running or b in boundaries:
                            feeds = b in elements[eid].all_source_nodes()
                            supplies[b] = supplies.get(b, False) or feeds
                        elif b not in region:
                            region.append(b)
                            stack.append(b)
            tanks = [n for n in supplies if n in boundaries]
            if not supplies or len(supplies) - len(tanks) + bool(tanks) > 1:
                continue
            fed = [n for n, feeds in supplies.items() if feeds] or list(supplies)
            out.update(self._gas_reaching(region, sorted(fed), live, ctx))
        return out

    def _gas_reaching(
        self,
        region: list[str],
        supplies: list[str],
        live: Mapping[str, tuple[str, ...]],
        ctx: EvalContext,
    ) -> dict[str, tuple[float, list[float]]]:
        """The gas (Tt, Y) each node of ``region`` would hold, fed equally by
        each of ``supplies`` over the fewest elements, a compressor's or
        turbine's outlet gas behind one crossed as declared."""
        arrivals: dict[str, list[tuple[float, list[float]]]] = {n: [] for n in region}
        joins: dict[str, list[str]] = {}
        for eid, ns in live.items():
            for n in ns:
                joins.setdefault(n, []).append(eid)
        for supply in supplies:
            nd = ctx.nodes[supply]
            gas = {supply: (float(nd.Tt), [float(y) for y in nd.Y])}
            queue = [supply]
            for n in queue:
                for eid in joins.get(n, ()):
                    e = self.network.elements[eid]
                    for b in live[eid]:
                        if b in gas or b not in arrivals:
                            continue
                        T, Y = gas[n]
                        if isinstance(e, TurbomachineElement) and e.from_node == n:
                            probe = NetworkMixtureState(P=0.0, Pt=0.0, Tt=T, m_dot=0.0, Y=Y)
                            T = float(e.outlet_stagnation(probe)[0])
                        gas[b] = (T, Y)
                        arrivals[b].append(gas[b])
                        queue.append(b)
        out = {}
        for n, gases in arrivals.items():
            if len(gases) == 1:
                out[n] = gases[0]
                continue
            Y = np.mean([Y for _, Y in gases], axis=0)
            h = float(np.mean([cb.h_mass(T, cb.mass_to_mole(Y_i)) for T, Y_i in gases]))
            T_mean = float(np.mean([T for T, _ in gases]))
            out[n] = (float(cb.calc_T_from_h_mass(h, cb.mass_to_mole(Y), T_mean)), Y.tolist())
        return out

    def _seed_tears(self, x0: np.ndarray) -> None:
        """Start each tear's Tt unknown at the Tt the first pass derives at its
        node from the start (one fixed-point step from the reference T), so
        the start is no further from the root than the lagged passes' first
        pass was. A guess the node's ``initial_guess`` (or an internal
        override) gives for ``<nid>.Tt_loop`` is kept."""
        if not self._tear_index:
            return
        ctx = EvalContext()
        # A start estimate: it neither warns nor uses up the solver's one
        # "did not settle" warning, which belongs to the solve's evaluations.
        warned = getattr(self, "_propagation_cap_warned", False)
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                self._propagate_states(x0, with_relay=False, ctx=ctx)
        except (ValueError, RuntimeError):
            return
        finally:
            self._propagation_cap_warned = warned
        for nid, i in self._tear_index.items():
            unk = f"{nid}{TEAR_SUFFIX}"
            if unk in self._init_overrides or unk in getattr(
                self.network.nodes[nid], "initial_guess", {}
            ):
                continue
            nd = ctx.nodes.get(nid)
            if nd is not None and float(nd.Tt) > 0.0:
                x0[i] = float(nd.Tt)

    def _seed_chambers_past_sonic(self, x0: np.ndarray) -> None:
        """Start a compressible momentum chamber whose start lies past its
        sonic point on its closure's root (#788).

        The closure is monotone in P with ONE root per Pt, but its slope is
        zero at the sonic static pressure P*. A start with P = Pt that the
        flux puts below P* (a choked channel into a junction whose
        downstream fixes a low Pt: a bore equal to the pipe) made the first
        Newton step cross that fold and overshoot to a negative P, and the
        cold solve stalled. Only such a start moves; a chamber with a user
        initial guess for P, or a start on the subsonic side, keeps its x0.
        """
        chambers = [
            (nid, node)
            for nid, node in self.network.nodes.items()
            if isinstance(node, MomentumChamberNode)
            and node.regime != "incompressible"
            and node.area
            and f"{nid}.P" in self._name_to_index
            and f"{nid}.P" not in getattr(node, "initial_guess", {})
        ]
        if not chambers:
            return
        # Probe propagation stays strictly local to seed_ctx (leaves no trace
        # on the solver).
        seed_ctx = EvalContext()
        try:
            self._propagate_states(x0, with_relay=False, ctx=seed_ctx)
            self._seed_chamber_roots(x0, chambers, seed_ctx)
        except Exception:  # noqa: BLE001 -- a start estimate never breaks a solve
            pass

    def _seed_chamber_roots(
        self,
        x0: np.ndarray,
        chambers: list[tuple[str, MomentumChamberNode]],
        ctx: EvalContext | None = None,
    ) -> None:
        """``_seed_chambers_past_sonic`` on the propagated start."""
        from scipy.optimize import brentq

        for nid, node in chambers:
            try:
                state = self._get_node_state(node, x0, ctx)
                c = node._closure(state)
                Pt = float(state.Pt)
                if not c.bounded or not (math.isfinite(Pt) and Pt > 0.0):
                    continue
                P_star = float(c.P_sonic)

                def r(
                    lnP: float,
                    state: NetworkMixtureState = state,
                    node: MomentumChamberNode = node,
                ) -> float:
                    state.P = math.exp(lnP)
                    return float(node._closure(state).residual)

                lo, hi = math.log(1e-4 * P_star), math.log(max(Pt, P_star))
                if not (r(lo) > 0.0 > r(hi)):
                    continue
                x0[self._name_to_index[f"{nid}.P"]] = math.exp(brentq(r, lo, hi, xtol=1e-10))
            except (ValueError, RuntimeError):
                continue

    def _seed_target_heat(
        self, x0: np.ndarray, target_q: dict[str, tuple[str, EnergyBoundary]]
    ) -> None:
        """Start each Tt_target heat unknown (#792) at the heat that takes the
        node's propagated start temperature (with no target heat) to its
        target at the start flow: Q0 = m (h(Tt_target) - h(T0)). It also sets
        the column scale (D_x = |x0|), so it is floored at the heat of 1 K of
        that flow. A user initial_guess for the unknown is kept."""
        seed_ctx = EvalContext()
        try:
            self._propagate_states(x0, with_relay=False, ctx=seed_ctx)
        except Exception:  # noqa: BLE001 -- a start estimate never breaks a solve
            return
        for name, (nid, eb) in target_q.items():
            if name in getattr(self.network.nodes[nid], "initial_guess", {}):
                continue
            derived = seed_ctx.nodes.get(nid)
            if derived is None:
                continue
            T0, Y0 = derived.Tt, derived.Y
            m = abs(sum(m for m, _, _ in self._node_inflows(nid, ctx=seed_ctx)))
            m = max(m, 1e-3)
            try:
                X = list(cb.mass_to_mole(list(Y0)))
                cp = float(cb.cp_mass(float(T0), X))
                q = m * (float(cb.h_mass(float(eb.Tt_target), X)) - float(cb.h_mass(float(T0), X)))
            except (ValueError, RuntimeError):
                continue
            floor = m * cp * 1.0
            if not math.isfinite(q):
                continue
            x0[self._name_to_index[name]] = q if abs(q) >= floor else math.copysign(floor, q)

    def _compute_topological_order(self) -> list[str]:
        """Simple topological sort starting from boundary nodes, outlets
        included: the start guess's order (``_propagate_mdot_guess``), not the
        propagation's (``_propagation_order``)."""
        order = []
        visited = set()
        queue = []
        # Boundaries are starting points
        for nid, node in self.network.nodes.items():
            if node.is_flow_boundary:
                queue.append(nid)
                visited.add(nid)

        while queue:
            nid = queue.pop(0)
            order.append(nid)
            for elem in self.network.get_downstream_elements(nid):
                for to_id in elem.all_sink_nodes():
                    if to_id not in visited:
                        up_elems = self.network.get_upstream_elements(to_id)
                        # Ready when all source nodes of all upstream elements are visited
                        if all(src in visited for e in up_elems for src in e.all_source_nodes()):
                            visited.add(to_id)
                            queue.append(to_id)

        # Cleanup: append any unvisited (cycles or islands)
        for nid in self.network.nodes:
            if nid not in visited:
                order.append(nid)
        return order

    def _setup_wall_coupled_nodes(self) -> None:
        """Record the nodes that can receive heat from ThermalWalls.

        Per-evaluation wall heat is accumulated in ``ctx.wall_Q[nid]`` inside
        ``_evaluate_walls_for_node`` rather than attaching synthetic
        ``EnergyBoundary`` objects to the network nodes (#1460).
        """

        def _endpoint_to_node_ids(endpoint_id: str) -> list[str] | None:
            # Either end of an element can receive the heat: the one its
            # flow goes into, which reverses with the flow (#481).
            if endpoint_id in self.network.elements:
                e = self.network.elements[endpoint_id]
                if e.wall_gas_node is not None:
                    return [e.wall_gas_node]
                return [e.to_node, e.from_node]
            if endpoint_id in self.network.nodes:
                return [endpoint_id]
            return None

        # Build a mapping: node_id -> set of wall IDs that affect it
        affected_nodes: dict[str, set[str]] = {}
        for wall in self.network.walls.values():
            # A wall with a side B of no stream (#970) heats side A's alone;
            # an adiabatic one heats nothing.
            ends = [_endpoint_to_node_ids(e) for e in wall.heated_endpoints]

            if not ends or any(n is None for n in ends):
                continue

            for n in (n for ns in ends for n in ns):
                affected_nodes.setdefault(n, set()).add(wall.id)

        for nid in affected_nodes:
            node = self.network.nodes[nid]
            # A MassFlowBoundary mixes what flows into it, heat included
            # (#1263); a PressureBoundary's state is given.
            if not hasattr(node, "energy_boundaries") and not isinstance(node, MassFlowBoundary):
                continue
            self._wall_coupled_nodes.add(nid)

    def _wall_gas(self, wall: Any, a: _WallSide, b: _WallSide | None) -> dict[str, WallGas]:
        """The streams a wall's radiation reads (#793), ``b`` None without one there;
        nothing for a wall without radiation."""
        if wall.radiation_a is None and wall.radiation_b is None:
            return {}
        out = {}
        for name, side in (("gas_a", a), ("gas_b", b)):
            if side is not None:
                gas = side.gas
                fade = self._stream_fade(side.obj, side.state)
                out[name] = WallGas(float(gas.Tt), float(gas.P), list(gas.Y), *fade)
        return out

    def _flows_arriving(self, nid: str, x: np.ndarray) -> list[tuple[float, int, float, str]]:
        """The streams arriving at node ``nid``: (flow [kg/s], its unknown's
        index, d(flow)/d(unknown), the node it comes from), from x alone (a
        wall side is read before its node's turn in the propagation order)."""
        two_port = self._two_port_mdot_indices()
        out = []
        for e in self.network.get_upstream_elements(nid):
            i = two_port.get(e.id)
            if i is not None and x[i] >= 0.0:
                out.append((float(x[i]), i, 1.0, e.from_node))
        for e in self.network.get_downstream_elements(nid):
            i = two_port.get(e.id)
            if i is not None and x[i] < 0.0:
                out.append((-float(x[i]), i, -1.0, e.to_node))
        return out

    def _flow_into(
        self, nid: str, x: np.ndarray, ctx: EvalContext
    ) -> tuple[float, dict[int, float]]:
        """The flow [kg/s] the elements deliver into node ``nid`` at ``x``, and
        its slopes by unknown index: from ``x`` alone, for a wall's side read
        before the node's turn. A zero-flow feed (#1500) counts in full, where
        the mixer weighs it down: equal at a root, where it has no flow."""
        two = self._two_port_mdot_indices()
        rev = {eid for eid, i in two.items() if x[i] < 0.0}
        up_elems, rev_in, jct_in = self._delivering_elements(nid, rev, ctx.rev_junctions)
        m = 0.0
        dm: dict[int, float] = {}

        def add(flow: float, jac: Mapping[int, float]) -> None:
            nonlocal m
            m += flow
            for j, c in jac.items():
                dm[j] = dm.get(j, 0.0) + c

        for elem in up_elems:
            indices = self._unknown_indices.get(elem.id, [])
            if indices:
                add(float(elem.flow_at_node(nid, x, indices)), elem.flow_jac_at_node(nid, indices))
        for elem in rev_in:
            add(-float(x[two[elem.id]]), {two[elem.id]: -1.0})
        for elem in jct_in:
            for _, flow, jac in self._junction_streams(nid, *ctx.rev_junctions[elem.id]):
                add(flow, jac)
        return m, dm

    def _node_heat_share(
        self, nid: str, x: np.ndarray, ctx: EvalContext
    ) -> tuple[float, dict[int, float]]:
        """The part of its heat a node takes up at the flow that arrives, and
        its slopes by unknown index: 1 at and above MIXER_HEAT_MDOT_FLOOR,
        fading to 0 at rest as the mixer's own (cb.mixer_heat_per_unit_flow).

        A wall on a node passes its other side this part alone (#1644). Given
        all of it, a coolant was heated by 86 W from a chamber nothing flows
        through, which nothing had lost."""
        m, dm = self._flow_into(nid, x, ctx)
        if m >= cb.MIXER_HEAT_MDOT_FLOOR:
            return 1.0, {}
        phi, dphi = cb.mixer_heat_per_unit_flow(m)
        slope = phi + m * dphi
        return m * phi, {j: slope * c for j, c in dm.items()}

    def _wall_capacity(
        self,
        eid: str,
        side: tuple[str, NetworkMixtureState, float],
        other: tuple[str | None, float, float],
        x: np.ndarray,
        read: Callable[[str], NetworkMixtureState],
        ctx: EvalContext,
    ) -> _WallCapacity:
        """The capacity rate of one wall side's stream.

        ``side``: its feed node, state and T_aw; ``other``: the other side's
        feed node (None: a reservoir), its Tt and T_aw; ``read``: a node's
        state.

        C = |m| cp [W/K] of the stream feeding it, cp the secant over the span
        from its own inlet T to the other side's (cb.cp_secant_mass_and_jacobian):
        the variable-property capacity, so C_min dT is the exact maximum heat
        and the weaker stream at most reaches the other's inlet T. cp at its
        own inlet let a 1600 K stream's high cp overstate what it gives up and
        the parallel outlets cross by 43 K. A node side is a well-mixed
        reservoir: C = inf (#627).

        A wall washed by the gas of a node (``wall_gas_node``) gives its heat
        to all that arrives there, not to the element's own flow alone: a
        starved impingement row's wall is cooled by the gap flow (#1624), and
        capped by its own jets it passed none. Each stream takes up at most
        what brings it from its own T to the other side's, so

            C (T_other - T_aw) = sum_i m_i cp_i (T_other - T_i).

        T_aw, the coefficients' reference, is not that gas's temperature: with
        C = sum_i m_i cp_i every row heated the same gap gas from the supply's
        T again, past the hot side's. Gas already beyond T_other takes none.
        T_other is the other side's T_aw here, what the exchange drives with:
        its feed can be hundreds of kelvin off (another plate's supply)."""
        feed, state, T_aw = side
        feed_other, T_other, T_aw_other = other
        if eid in self.network.nodes:
            share, dshare = self._node_heat_share(eid, x, ctx)
            return _WallCapacity(math.inf, share=share, dshare=dshare)
        nid = self.network.elements[eid].wall_gas_node
        if nid is None:
            m = float(state.m_dot)
            sign = -1.0 if m < 0.0 else 1.0
            own = self._unknown_indices.get(eid, [])
            streams = [(abs(m), own[0] if own else None, sign, feed, state)]
        else:
            sign = 1.0
            feed_other, T_other = None, T_aw_other
            streams = [(m, i, d, src, read(src)) for m, i, d, src in self._flows_arriving(nid, x)]

        # Each stream's cp, and how far it is from the other side's T as a
        # share of the reference's distance (1 for the element's own stream).
        span = T_other - T_aw if nid is not None else 1.0
        if span == 0.0:
            return _WallCapacity(math.inf, sign=sign)
        C = 0.0
        dC_dT_other = 0.0
        dm: dict[int, float] = {}
        dT: dict[str, float] = {}
        dY: list[tuple[str, Callable[[], np.ndarray]]] = []

        def add_T(node: str | None, d: float) -> None:
            if node is not None:
                dT[node] = dT.get(node, 0.0) + d

        for m, i, d, src, st in streams:
            T = float(st.Tt)
            X = list(cb.mass_to_mole(list(st.Y)))
            cp, dcp, dcp_other = cb.cp_secant_mass_and_jacobian(T, float(T_other), X)
            r = (T_other - T) / span if nid is not None else 1.0
            C += m * cp * r
            if i is not None:
                dm[i] = dm.get(i, 0.0) + d * cp * r
            add_T(src, m * dcp * r)
            dC_dT_other += m * dcp_other * r
            if nid is not None:
                add_T(src, -m * cp / span)
                dC_dT_other += m * cp / span

            # Its composition moves cp too (#717): on demand, for the relay.
            def cp_dY(T: float = T, X: list[float] = X, w: float = m * r) -> np.ndarray:
                return np.asarray(cb.cp_secant_mass_dY(T, float(T_other), X)) * w

            dY.append((src, cp_dY))
        if nid is None:
            add_T(feed_other, dC_dT_other)
            return _WallCapacity(C, dm, dT, dY, sign=sign)
        if not C > 0.0:
            return _WallCapacity(0.0, sign=sign)
        return _WallCapacity(
            C, dm, dT, dY, dT_aw=C / span, dT_aw_other=dC_dT_other - C / span, sign=sign
        )

    @staticmethod
    def _wall_side_dQ_dY(dQ_dh: float, dQ_dTaw: float, ch: Any) -> np.ndarray | None:
        """dQ/dY of one wall side's feed composition (#717) through its h and
        T_aw (a surface that gives no composition partials contributes none).
        None when nothing moves."""
        out = None
        for coeff, get in (
            (dQ_dh, lambda: getattr(ch, "dh_dY", None)),
            (dQ_dTaw, lambda: getattr(ch, "dT_aw_dY", None)),
        ):
            if coeff == 0.0:
                continue
            grad = get()
            if grad is None or len(grad) == 0:
                continue
            term = coeff * np.asarray(grad, dtype=float)
            out = term if out is None else out + term
        return out

    def _wall_ends(self, wall: Any, x: np.ndarray) -> list[tuple[str, Any, str, str]] | None:
        """Per side with a stream: its id, its object, the node feeding it and
        the node its heat goes into, by the sign of its flow (#481). None when
        an end is not in the network."""
        out = []
        for eid in wall.endpoints:
            obj = self.network.elements.get(eid) or self.network.nodes.get(eid)
            if obj is None:
                return None
            out.append((eid, obj, *self._flow_ends(obj, x)))
        return out

    def _stream_fade(self, obj: Any, gas: NetworkMixtureState) -> tuple[float, float]:
        """The part that acts in a side's stream of a film, or of a source whose
        temperature is given, and its slope by the flow: 1 from
        MIXER_HEAT_MDOT_FLOOR up, below it as a node takes up its heat
        (``_node_heat_share``). Next to rest the film has mixed into its gas, and the
        gas the source is given for is a matter of which end that last came from."""
        m = abs(float(gas.m_dot))
        reservoir = obj.id in self.network.nodes or obj.wall_gas_node is not None
        if reservoir or m >= cb.MIXER_HEAT_MDOT_FLOOR:
            return 1.0, 0.0
        phi, dphi = cb.mixer_heat_per_unit_flow(m)
        return m * phi, phi + m * dphi

    def _find_wall_sets(self) -> dict[str, tuple[Any, ...]]:
        """{wall: all walls that share a stream with it, directly or through
        others, itself among them} (#1627), of all that pass heat. A stream is an
        element's (a gap's gas washes one plate, which refuses a second at its
        node); a node side is a reservoir and joins nothing. An adiabatic wall
        takes no heat from a stream."""
        walls = [w for w in self.network.walls.values() if not w.adiabatic]
        washes = Counter(eid for w in walls for eid in w.endpoints if eid in self.network.elements)
        self._wall_gaps = {e for e in washes if self.network.elements[e].wall_gas_node is not None}
        self._wall_streams = set(washes) - self._wall_gaps
        self._gas_mixing = None
        sets: list[tuple[set[str], list[Any]]] = []
        for wall in walls:
            streams = {eid for eid in wall.endpoints if eid in self.network.elements}
            joined = [q for q in sets if q[0] & streams]
            sets = [q for q in sets if not q[0] & streams]
            sets.append(
                (streams.union(*(q[0] for q in joined)), [w for q in joined for w in q[1]] + [wall])
            )
        return {w.id: tuple(members) for _, members in sets for w in members}

    def _mixing(self) -> GasMixing:
        if self._gas_mixing is None:
            self._gas_mixing = GasMixing(
                self.network, self._two_port_mdot_indices(), self._unknown_indices
            )
        return self._gas_mixing

    @staticmethod
    def _mixer_heat(walls: list[_WallHeat], streams: list[Any]) -> tuple[float, _HeatLift]:
        """(heat to give a mixer of ``streams`` [W], its lift): that of
        ``walls``, the part the streams limit raised by what the mixer's fade
        takes off it (``_WHOLE_HEAT_MDOT``)."""
        Q = sum(float(w.Q) for w in walls)
        # The mixer's total: the streams that arrive, all where none does.
        flows = [float(s.m_dot) for s in streams]
        arriving = [m for m in flows if m > 0.0]
        total = sum(arriving or flows)
        m = abs(total)
        if m >= cb.MIXER_HEAT_MDOT_FLOOR or not any(w.limited for w in walls):
            return Q, _HeatLift()
        whole = sum(float(w.Q) for w in walls if w.limited)
        at = max(m, _WHOLE_HEAT_MDOT)
        phi, dphi = cb.mixer_heat_per_unit_flow(at)
        part = at * phi
        slope = 0.0
        if m > _WHOLE_HEAT_MDOT:
            slope = math.copysign((phi + at * dphi) / part**2, -total)
        taken = m * cb.mixer_heat_per_unit_flow(m)[0] / part
        lift = _HeatLift(whole, 1.0 / part, slope, taken)
        return Q + (lift.factor - 1.0) * whole, lift

    def _evaluate_walls_for_node(
        self,
        nid: str,
        x: np.ndarray,
        ctx: EvalContext,
        walls: _WallReader,
    ) -> list[_WallHeat]:
        """The heat of every wall whose stream goes into *nid*. Stores each
        coupling in ``ctx.wall_results`` and the summed heat in
        ``ctx.wall_Q[nid]`` for ``compute_derived_state`` and ``_film_unmix``."""
        out: list[_WallHeat | _StreamHeat] = []
        seen: set[str] = set()
        for wall in self.network.walls.values():
            if wall.adiabatic:
                continue  # it passes no heat (#970)
            ends = self._wall_ends(wall, x)
            targets = [] if ends is None else [end[3] for end in ends]
            if nid not in targets:
                continue
            ex = walls.exchange(wall)
            if ex is None:
                continue
            ctx.wall_results[wall.id] = ex.result
            # Q > 0 flows A -> B (a HeatLoss side takes it out of the network).
            # This side is given the part the other side takes up; its own, its
            # mixer fades. Both sides into this node: no net heat there, so no
            # mixer to fade it and both are given what both take up, but each
            # duct's own exit gas and momentum have their part (#672).
            both = (ex.cap_a, ex.cap_b)
            one = len(targets) == 2 and targets[0] == targets[1]
            shared = walls.set_of(wall)
            for to_a, end in zip((True, False), ends, strict=False):
                if end[3] != nid:
                    continue
                if end[0] in shared.streams:
                    # A stream's walls together, once.
                    if end[0] not in seen:
                        seen.add(end[0])
                        index = list(shared.streams).index(end[0])
                        out.append(_StreamHeat(shared, index, end[0]))
                    continue
                passes = both if one else (ex.cap_b if to_a else ex.cap_a,)
                out.append(_WallHeat(ex, to_a, passes))

        # Record accumulated wall Q in the per-evaluation context
        if nid in self._wall_coupled_nodes:
            ctx.wall_Q[nid] = sum(c.Q for c in out)
            ctx.wall_Q_own[nid] = sum(c.Q for c in out if c.element == nid and len(c.passes) == 1)
            ctx.wall_Q_whole[nid] = sum(c.Q for c in out if c.limited)
            ctx.wall_Q_late[nid] = 0.0
        return out

    def _report_one_sided_wall(
        self,
        wid: str,
        wall: Any,
        walls: _WallReader,
        sol_dict: dict[str, Any],
        ctx: EvalContext,
    ) -> None:
        """Results of a wall whose side B has no stream (#970), the same
        evaluation as the residuals'. Adiabatic: Q = 0 and the wall at side
        A's face balance. HeatLoss: Q > 0 leaves side A's stream for T_ext,
        reported again as ``{wid}.Q_loss``, the heat leaving the network."""
        sides = walls.sides(wall)
        if sides is None:
            return
        a = sides[0]
        tgt_a = a.target
        A_a = a.obj.surface.area
        hl = wall.heat_loss
        share, effectiveness = 1.0, 0.0
        if hl is None:
            # Where the other walls of its stream read the gas: at their mean.
            at = walls.along(a, wall)
            ch_a, gas = at.ch, self._wall_gas(wall, at, None)
            res: Any = wall.adiabatic_coupling(ch_a.h, ch_a.T_aw, A_a, gas.get("gas_a"))
            C_a = math.inf
        else:
            ex = walls.exchange(wall)
            assert ex is not None
            res, C_a, share = ex.result, ex.cap_a.C, ex.cap_a.share
            ch_a, effectiveness = ex.a.ch, ex.effectiveness
        ctx.wall_results[wid] = res
        h_b, T_b = (float(hl.h), float(hl.T_ext)) if hl else (0.0, 0.0)
        passed = wall.with_heat_share(res, share, "b", h_b, T_b, (A_a, A_a))
        Q = passed.Q
        sol_dict[f"{wid}.Q"] = Q
        sol_dict[f"{wid}.Q_loss"] = Q
        sol_dict[f"{wid}.T_hot"] = passed.T_hot
        sol_dict[f"{wid}.UA"] = float(res.UA)
        sol_dict[f"{wid}.NTU"] = float(res.UA) / C_a if 0.0 < C_a < math.inf else 0.0
        sol_dict[f"{wid}.effectiveness"] = share * effectiveness
        sol_dict[f"{wid}.counterflow"] = 0.0
        # Side A's heat on a node that cannot take it, as for two streams.
        q_to_boundary = 0.0
        if Q != 0.0 and tgt_a not in self._wall_coupled_nodes:
            if self.network.nodes[tgt_a].is_flow_boundary:
                q_to_boundary = -Q
                key = f"{tgt_a}.Q_wall_out"
            else:
                key = f"{tgt_a}.Q_withheld"
            sol_dict[key] = sol_dict.get(key, 0.0) - Q
        sol_dict[f"{wid}.Q_to_boundary"] = q_to_boundary
        sol_dict[f"{wid}.h_a"] = float(ch_a.h)
        sol_dict[f"{wid}.T_aw_a"] = float(ch_a.T_aw)
        if hl is not None:
            sol_dict[f"{wid}.h_b"] = float(hl.h)
            sol_dict[f"{wid}.T_aw_b"] = float(hl.T_ext)
        for key, val in (getattr(ch_a, "film", None) or {}).items():
            sol_dict[f"{wid}.{key}"] = float(val)
        for key, val in passed.radiation.items():
            sol_dict[f"{wid}.{key}"] = val
        sol_dict[f"{wid}.T_interface"] = passed.profile
        sol_dict[f"{wid}.material_in_range"] = float(all(passed.layers_in_range))
        sol_dict[f"{wid}.kT_converged"] = float(res.kT_converged)

    # Passes per evaluation when a state is read ahead of the order (wall
    # back-edges, recirculation): the first finds what lags, later ones are
    # plain or Newton passes (_propagate_states). A safety bound only: the
    # reproducers of the loop fixes take 2 to 18 (test_lagged_loop_solve),
    # and 2,544 perturbed stress points none near it.
    _MAX_LOOP_PASSES = 50
    # A residual evaluation's plain passes go on while their contraction
    # predicts at most this many more to settle (_plain_passes_too_slow); a
    # Newton pass carries the relay, 5-20x a plain pass. Scan (stress, 16
    # families x seeds 0:30, 4 jobs; total 217 s on main, outcomes the same
    # at every value): 224 / 221 / 218 / 218 s at 1 / 3 / 10 / 30, all of it
    # the random family (24.4 / 21.3 / 18.5 / 18.4 s, main 20.0). Its random
    # 29 and 11 solves are flat from 5 to 100 (1.16 s / 0.51 s; 1.55 / 0.75
    # at 3); random 12 from 10 to 30. 20 sits in the joint plateau;
    # test_lagged_loop_solve binds both edges.
    _PLAIN_PASS_BUDGET = 20.0
    _PROPAGATION_SETTLE_TOL = _LAGGED_SETTLE_TOL

    def _two_port_mdot_indices(self) -> dict[str, int]:
        """element id -> index of its own m_dot, for plain 2-port elements
        (whose flow may reverse); multi-port elements keep their declared
        directions, which their own models enforce."""
        cache = getattr(self, "_two_port_cache", None)
        if cache is not None and cache[0] is self.unknown_names:
            return cache[1]
        out: dict[str, int] = {}
        for eid, e in self.network.elements.items():
            ind = self._unknown_indices.get(eid, [])
            if (
                len(ind) == 1
                and self.unknown_names[ind[0]] == f"{eid}.m_dot"
                and e.all_source_nodes() == [e.from_node]
                and e.all_sink_nodes() == [e.to_node]
            ):
                out[eid] = ind[0]
        self._two_port_cache = (self.unknown_names, out)
        return out

    def _reversed_elements(self, x: np.ndarray) -> set[str]:
        return {eid for eid, i in self._two_port_mdot_indices().items() if x[i] < 0.0}

    def _reversed_junctions(
        self, x: np.ndarray
    ) -> dict[str, tuple[list[str], list[float], list[dict[int, float]]]]:
        """Junctions with at least one port running against its declared
        direction: id -> (port nodes, port flows positive OUT of the junction,
        d(each port flow)/d(x) by global unknown index).

        A junction feeds its port nodes in the declared direction otherwise
        (flow_at_node). At a reversed port that counts the stream leaving the
        node as a negative inflow, which cancels the real inflow from the
        reversed outer element: the node saw no flow and its Pt fell to P
        (0 Pa against a 711 Pa head, #517). Junctions listed here are fed by
        the sign of their port flows instead -- see _junction_streams. A
        junction with several inlets AND several outlets is always listed
        (flow_at_node credits each outlet with the whole throughput); other
        fully forward junctions are not, so their propagation is unchanged.

        The legacy TeeJunctionElement is a three-port junction here too
        (#1231, ``port_flows``). It used to hand its sink nodes signed leg
        flows: a merging tee's common node took a leg drawing flow out of it
        as a negative stream, and the node that leg flows into received
        nothing and kept the 300 K fallback.
        """
        from .components import MultiPortChamberBase, TeeJunctionElement

        out: dict[str, tuple[list[str], list[float], list[dict[int, float]]]] = {}
        for eid, e in self.network.elements.items():
            if isinstance(e, TeeJunctionElement):
                ind = self._unknown_indices.get(eid, [])
                if len(ind) < 2:
                    continue
                nodes, flows, dflows, declared = e.port_flows(x, ind)
                if all(d * m >= 0.0 for d, m in zip(declared, flows, strict=True)):
                    continue
                out[eid] = (nodes, flows, dflows)
                continue
            if not isinstance(e, MultiPortChamberBase):
                continue
            idx_map = getattr(e, "_port_outer_mdot_idx", None) or {}
            idxs = [idx_map.get(oid) for oid in e._port_element_ids]
            if any(i is None for i in idxs):
                continue
            outer = [float(x[i]) for i in idxs]
            # Several inlets AND several outlets are always fed by the port
            # flows: flow_at_node gives each sink every source's own flow,
            # right for a merge (one outlet) but crediting EACH outlet with
            # the whole throughput here -- an outlet chamber's velocity head
            # at the total flow, and a 10 kPa jump in its closure as its own
            # port flow crossed zero (the stress ideal_nport family).
            several_each = len(e.inlet_nodes) >= 2 and len(e.outlet_nodes) >= 2
            if all(m >= 0.0 for m in outer) and not several_each:
                continue
            flows = [float(s) * m for s, m in zip(e._port_signs, outer, strict=True)]
            dflows = [{int(i): float(s)} for s, i in zip(e._port_signs, idxs, strict=True)]
            out[eid] = (list(e.port_nodes), flows, dflows)
        return out

    def _declared_direction_hints(self, x: np.ndarray) -> str:
        """Why a failed solve may have no root: a junction with a declared
        flow_direction (MultiPortChamberElement, ConstantKTeeElement) whose
        best iterate holds a port at zero or against that direction. Such a
        junction does not reverse a port, so an operating point that needs it
        has no root; the stress tee3 draws that stalled all solve with
        IdealMomentumTeeElement, with that port reversed. The legacy
        TeeJunctionElement is named the same way for a leg against its
        tee_type (#1231), which its verify_solution_consistent refuses.
        """
        from .components import MultiPortChamberBase

        hints = []
        for eid, e in self.network.elements.items():
            direction = getattr(e, "flow_direction", None)
            if not isinstance(e, MultiPortChamberBase) or direction not in ("branch", "merge"):
                continue
            idx_map = getattr(e, "_port_outer_mdot_idx", None) or {}
            idxs = [idx_map.get(oid) for oid in e._port_element_ids]
            if any(i is None for i in idxs):
                continue
            # Positive out of the junction, as in _reversed_junctions.
            flows = [float(sg) * float(x[i]) for sg, i in zip(e._port_signs, idxs, strict=True)]
            scale = max(abs(f) for f in flows)
            if not scale > 0.0:
                continue
            inlets = set(e.inlet_nodes)
            bad = [
                node
                for node, f in zip(e.port_nodes, flows, strict=True)
                if ((f > -1e-3 * scale) if node in inlets else (f < 1e-3 * scale))
            ]
            if bad:
                hints.append(
                    f"{type(e).__name__} '{eid}' (flow_direction='{direction}') holds "
                    f"port(s) {bad} at zero or against its declared direction at the "
                    "best iterate: a declared-direction junction does not reverse a "
                    "port, so this operating point may have no root for it. Check the "
                    "boundary pressures, change flow_direction, or use "
                    "IdealMomentumTeeElement, which reverses ports."
                )
        # The legacy tee's closure is its tee_type's flow pattern (#1231): a
        # leg the other way at the best iterate (a root it demoted included)
        # is outside its model.
        from .components import TEE_REVERSE_FLOW_TOL, TeeJunctionElement

        for eid, e in self.network.elements.items():
            ind = self._unknown_indices.get(eid, [])
            if not isinstance(e, TeeJunctionElement) or len(ind) < 2:
                continue
            bad = e.reversed_legs(x, ind, TEE_REVERSE_FLOW_TOL)
            if bad:
                hints.append(
                    f"TeeJunctionElement '{eid}' (tee_type='{e.tee_type}') runs leg(s) "
                    f"{bad} against its tee_type at the best iterate: its Bassett "
                    "coefficients describe that flow pattern only, so this operating "
                    "point is outside its model. Check the boundary pressures, or use "
                    "IdealMomentumTeeElement, which reverses ports."
                )
        # Elements that can tell from their boundaries alone that the
        # operating point is outside their model (an ejector's outlet above
        # its dead head).
        for e in self.network.elements.values():
            hint = getattr(e, "no_root_hint", None)
            if callable(hint):
                text = hint(self.network)
                if text:
                    hints.append(text)
        return " ".join(hints)

    def _outflow(self, nid: str, x: np.ndarray, ctx: EvalContext) -> float:
        """What leaves a node at ``x`` [kg/s], as its mass row counts it."""
        node = self.network.nodes[nid]
        out = max(-self._own_supply(nid, ctx), 0.0) if isinstance(node, MassFlowBoundary) else 0.0
        ends = (
            (self.network.get_upstream_elements(nid), -1.0, "from_node"),
            (self.network.get_downstream_elements(nid), 1.0, "to_node"),
        )
        for elements, sign, far in ends:
            for e in elements:
                own = self._unknown_indices.get(e.id)
                if own:
                    m = float(e.flow_at_node(nid, x, own))
                else:
                    m = float(self._boundary_m_dot(self.network.nodes[getattr(e, far)], ctx))
                out += max(sign * m, 0.0)
        return out

    def _impossible_requests(
        self, x: np.ndarray, ctx: EvalContext | None = None
    ) -> list[dict[str, Any]]:
        """What a failed solve's network probably asks for in vain, read at
        ``x`` (_impossible_request.py, #1579), and nothing where ``x`` gives no
        states to read: a diagnostic never breaks a solve."""
        warned = getattr(self, "_propagation_cap_warned", False)
        found: list[dict[str, Any]] = []
        with warnings.catch_warnings(), contextlib.suppress(Exception):
            warnings.simplefilter("ignore")
            if ctx is None:
                ctx = EvalContext()
                # The nodes before the one it stops at are what we ask about.
                with contextlib.suppress(Exception):
                    self._propagate_states(x, with_relay=False, ctx=ctx)
            for nid, node in self.network.nodes.items() if ctx.propagation_settled else ():
                with contextlib.suppress(Exception):
                    request = self._impossible_request(nid, node, x, ctx)
                    if request is not None:
                        found.append(request)
        self._propagation_cap_warned = warned
        return found

    def _impossible_request(
        self, nid: str, node: NetworkNode, x: np.ndarray, ctx: EvalContext
    ) -> dict[str, Any] | None:
        """The one of node ``nid``. Of the heat only what the user takes out
        by a fixed amount: a target sets its own, and a wall stops at the
        other side's temperature, though it may bring some back."""
        cooled = (
            _applied_heat(node) < 0.0
            and not isinstance(node, PressureBoundary)
            and not target_energy_boundaries(node)
        )
        chamber = isinstance(node, MomentumChamberNode) and node.area
        if not (cooled or chamber):
            return None
        inflows = self._node_inflows(nid, ctx=ctx)
        m_out = self._outflow(nid, x, ctx)
        Y = ctx.nodes[nid].Y
        if cooled:
            wall_q = ctx.wall_Q.get(nid, 0.0) if nid in self._wall_coupled_nodes else 0.0
            fraction = sum(eb.fraction for eb in node.energy_boundaries)
            request = _impossible_request.heat_request(
                nid, -_applied_heat(node, extra_Q=wall_q), inflows, Y, m_out, fraction
            )
            if request is not None:
                return request
        if not chamber or nid in ctx.choked_bounded or nid in ctx.T_no_gas:
            return None
        state = self._get_node_state(node, x, ctx)
        m_in = sum(m for m, _, _ in inflows)
        return _impossible_request.sonic_request(
            nid, float(node.area), float(state.Pt), float(state.Tt), Y, m_in, m_out
        )

    @staticmethod
    def _junction_streams(
        nid: str, nodes: list[str], flows: list[float], dflows: list[dict[int, float]]
    ) -> list[tuple[str, float, dict[int, float]]]:
        """Streams a reversed-port junction delivers INTO port node nid, by
        the sign of the port flows: (supplying port node, mass, d mass/d x).

        A port that supplies the junction (flow into it) gets nothing from
        it. A receiving port j gets its own flow m_j, drawn from the
        suppliers k (flow m_k < 0):

        - one supplier: one stream of m_j from it -- what a dividing junction
          does in its declared direction;
        - one receiver: one stream of |m_k| from each supplier -- what a
          joining junction does in its declared direction;
        - several of each: m_j |m_k| / sum|m| from each supplier, so every
          receiver carries the supplied mixture at its own flow.

        ``dflows[i]`` is d m_i / d x by global unknown index: one outer m_dot
        times its port sign for a #517 junction, m_com and m_branch for the
        legacy tee's straight leg (#1231). A port flow enters a stream's
        weight linearly, so a port crossing zero enters (or leaves) with
        weight zero: the delivered states are continuous there.
        """
        i = nodes.index(nid)
        m_i = flows[i]
        if not m_i > 0.0:
            return []
        sup = [k for k, m in enumerate(flows) if m < 0.0]
        rec = [j for j, m in enumerate(flows) if m > 0.0]
        if not sup:
            return []
        if len(sup) == 1:
            k = sup[0]
            return [(nodes[k], m_i, dict(dflows[i]))]
        if len(rec) == 1:
            return [(nodes[k], -flows[k], {c: -v for c, v in dflows[k].items()}) for k in sup]
        total = -sum(flows[k] for k in sup)
        out = []
        for k in sup:
            a_k = -flows[k]
            jac: dict[int, float] = {c: v * a_k / total for c, v in dflows[i].items()}
            for k2 in sup:
                # d(m_i a_k / S)/d a_k2, then d a_k2 / d x = -d m_k2 / d x.
                d_a = m_i * ((total - a_k) if k2 == k else -a_k) / (total * total)
                for c, v in dflows[k2].items():
                    jac[c] = jac.get(c, 0.0) - v * d_a
            out.append((nodes[k], m_i * a_k / total, jac))
        return out

    def _flow_ends(self, obj: Any, x: np.ndarray) -> tuple[str, str]:
        """(node feeding the flow, node it delivers into) of a wall endpoint:
        a node is both; an element by the sign of its flow (#481), but one
        whose wall is washed by a node's gas (``wall_gas_node``) gives that
        node its heat whichever way its own flow runs (#1624): a reversed
        impingement row heated the supply of all the others. Its coefficients
        stay referenced to its supply, so they run through zero flow."""
        if obj.id in self.network.nodes:
            return obj.id, obj.id
        if obj.wall_gas_node is not None:
            return obj.from_node, obj.wall_gas_node
        i = self._two_port_mdot_indices().get(obj.id)
        if i is not None and x[i] < 0.0:
            return obj.to_node, obj.from_node
        return obj.from_node, obj.to_node

    def _stream_sources(
        self,
        reversed_ids: set[str],
        reversed_junctions: dict[str, tuple[list[str], list[float], list[dict[int, float]]]],
    ) -> dict[str, set[str]]:
        """{node: the nodes its streams come from}, each element pointing the
        way its flow goes; a tear's cut edges (#1451) left out."""
        preds: dict[str, set[str]] = {n: set() for n in self.network.nodes}
        for e in self.network.elements.values():
            if e.id in reversed_junctions:
                ports, flows, _ = reversed_junctions[e.id]
                srcs = [n for n, m in zip(ports, flows, strict=True) if m < 0.0]
                sinks = [n for n, m in zip(ports, flows, strict=True) if m > 0.0]
            elif e.id in reversed_ids:
                srcs, sinks = [e.to_node], [e.from_node]
            else:
                srcs, sinks = e.all_source_nodes(), e.all_sink_nodes()
            for b in sinks:
                preds[b].update(a for a in srcs if a != b and (a, b) not in self._tear_cut_edges)
        return preds

    def _wall_reads(self, x: np.ndarray) -> dict[str, set[str]]:
        """{node that takes a wall's heat: the nodes that wall reads}, by the
        signs of the flows in x: what ``_evaluate_walls_for_node`` asks of the
        propagation for the node. A read missing here costs a pass, not
        accuracy: it lags, and the passes settle it."""
        targets: dict[str, list[str]] = {}
        reads: dict[str, set[str]] = {}
        gap: dict[str, set[str]] = {}
        two_port = self._two_port_mdot_indices()
        for wall in self.network.walls.values():
            if wall.adiabatic:
                continue
            into = targets.setdefault(wall.id, [])
            of = reads.setdefault(wall.id, set())
            for eid in wall.endpoints:
                obj = self.network.elements.get(eid) or self.network.nodes.get(eid)
                if obj is None:
                    continue
                feed, target = self._flow_ends(obj, x)
                into.append(target)
                of.add(feed)
                if eid in self._wall_streams:
                    of |= self._mixing().reads(eid, x)
                if getattr(obj, "wall_gas_node", None) is not None:
                    arriving = {src for *_, src in self._flows_arriving(target, x)}
                    gap[wall.id] = gap.get(wall.id, set()) | arriving
                inputs = getattr(obj, "network_temperature_inputs", None)
                if inputs is not None and eid in two_port:
                    of.update(inputs(float(x[two_port[eid]]), self._network_flows(obj, x) or {}))
                if wall.film is not None and wall.film_side_id == eid:
                    sources = film_sources(self.network.film_provider(wall.film))
                    of.update(s.supply_node for s in sources)
        out: dict[str, set[str]] = {}
        for wid, into in targets.items():
            # The walls that share a stream with it are read with it (#1627).
            members = [wid, *(w.id for w in self._wall_sets.get(wid, ()))]
            for t in into:
                read = out.setdefault(t, set())
                for w in members:
                    read.update(reads.get(w, ()), gap.get(w, ()))
        return out

    def _propagation_order(
        self,
        reversed_ids: set[str],
        reversed_junctions: dict[str, tuple[list[str], list[float], list[dict[int, float]]]]
        | None = None,
        wall_reads: dict[str, set[str]] | None = None,
    ) -> list[str]:
        """Each node after the nodes its streams come from, each reversed
        element pointing the way its flow goes; the nodes of a loop in network
        order. A junction with a reversed port points from the ports that
        supply it to the ports it supplies.

        A boundary that receives gas is no exception: placed first with the
        others (``_compute_topological_order``), an outlet read its supplier
        before the pass had derived it, and almost every network took a second
        pass. A node that takes a wall's heat comes after the nodes the wall
        reads (``_wall_reads``): a hot duct's outlet waits for the gap nodes of
        the walls along the duct (#1631). Among the nodes that are ready, the
        one that waits for the fewest reads goes first: in a loop that wall
        reads close, fewer nodes are then read ahead."""
        streams = self._stream_sources(reversed_ids, reversed_junctions or {})
        place = {n: i for i, n in enumerate(streams)}
        loop = self._loops(streams)
        before = {b: {a for a in feeds if loop[a] != loop[b]} for b, feeds in streams.items()}
        reads = wall_reads or {}
        if reads:
            loop = self._loops({n: streams[n] | reads.get(n, set()) for n in streams})
            for n, r in reads.items():
                before[n] |= {a for a in r if loop[a] != loop[n]}
        left, done, order = list(streams), set(), []
        while left:
            ready = (n for n in left if before[n] <= done)
            n = min(ready, key=lambda n: (len(reads.get(n, set()) - done), place[n]))
            order.append(n)
            done.add(n)
            left.remove(n)
        return order

    def _loops(self, sources: dict[str, set[str]]) -> dict[str, int]:
        """{node: the number of its loop} in the graph {node: its sources};
        a node on no loop has a number of its own."""
        succ: dict[str, set[str]] = {n: set() for n in sources}
        for b, feeds in sources.items():
            for a in feeds:
                succ[a].add(b)
        return {n: i for i, comp in enumerate(self._strong_components(succ)) for n in comp}

    def _propagate_states(
        self,
        x: np.ndarray,
        with_relay: bool = True,
        *,
        ctx: EvalContext | None = None,
        record_boundary_arrivals: bool = False,
        untorn: bool = False,
        without_fuel: str | None = None,
    ) -> dict:
        """Derive every node's T and Y (and the relay) at x into ``ctx``.

        untorn=True reads no tear unknown (#1451): a loop's tear node lags
        like any node read ahead of the order, and the passes settle its Tt.
        For a propagation at flows other than the solve's (#1459), where the
        unknown is the solve's loop temperature, not this one's.

        without_fuel names a FuelBoundary that supplies nothing here (the
        oxidizer's own path): the gas flowing back through it (#1263) is then
        all it delivers.

        with_relay=False returns no sensitivity relay (dT/dx, dY/dx), which
        only the Jacobian uses and which dominates a residual evaluation on
        mixing and wall networks; the states are the same either way. Only a
        loop's Newton passes carry it then, for the loop's slopes.

        Streams follow the SIGN of the flow: a reversed element feeds its
        from_node from its to_node (#481). A pass that reads a state ahead of
        its order (a wall back-edge, a recirculation loop, a film's gas) reads
        it *lagged*: the state it is handed, s, comes back as G(s). The
        propagation's states are the fixed point s = G(s), solved by Newton
        on the lagged states alone (_lagged_loop.LaggedLoop) with exact
        slopes: each lagged read hands its readers unit relay columns of its
        own, so a pass's relay carries dG/ds. The first pass finds what lags,
        from the nodes' fallback states (every evaluation starts there, so
        the residual depends on x alone, #1461); each later pass of a
        Jacobian evaluation reads the Newton point of the one before. A
        mixing loop at fixed flows is linear in s, so the second pass lands
        on the fixed point and the third confirms it. A residual evaluation,
        which needs no relay, first repeats plain passes, each reading the
        last, while they contract fast (a wall back-edge, x1000 a pass), and
        turns to Newton once their rate predicts more than
        _PLAIN_PASS_BUDGET passes to go.

        This replaced repeated passes, each reading the last, which took one
        pass per factor of the loop's gain (up to 1,000 at gains near 1) and
        needed jumps to the contraction's limit (#1494), their signs (#1510),
        guards at 0 K (#1505), early stops and a relay of its own that
        iterated to its fixed point too (#1162, #1504, #1514).

        The relay at the fixed point is exact: the lagged columns are
        substituted out with ds/dx = (I - dG/ds)^-1 dG/dx (LaggedLoop.
        substitute). A propagation that does not settle within the cap
        returns its last pass's states and relay -- still a function of x
        alone, but not the settled states -- and warns once (#1451).
        """
        if ctx is None:
            ctx = EvalContext()
        # A FuelBoundary's flow is an unknown (#892): every reader of its m_dot
        # (propagation, mass rows, ledger) sees the current iterate. A start
        # estimate never reads it (``_given_m_dot``, #1163).
        for node in self.network.nodes.values():
            if node.id == without_fuel:
                ctx.fuel_m_dot[node.id] = 0.0
            elif isinstance(node, FuelBoundary):
                ln_m = float(x[self._name_to_index[node.m_dot_unknown]])
                self._refuse_vanishing_fuel(node, ln_m, x, ctx=ctx)
                ctx.fuel_m_dot[node.id] = math.exp(ln_m)
        # Every evaluation starts from the same state, whatever was evaluated
        # before: a state read ahead of the order in the first pass is the
        # node's fallback, not the previous evaluation's (which made F depend
        # on the evaluation history: up to 220 row scales at an unsettled
        # trial point of stress random 37, and 380 / 817 / 2647 K at one
        # point of a compressor loop on three calls). The flows a wall reads
        # at a node not yet reached are cleared with them.
        pass_state = _PassState(tears={} if untorn else self._tear_index)
        ctx.propagation_settled = True
        reversed_ids = self._reversed_elements(x)
        ctx.rev_junctions = self._reversed_junctions(x)
        pass_state.mixing = self._mixing_boundaries(reversed_ids, ctx.rev_junctions)
        if self.network.thermal_coupling_enabled and self.network.walls:
            order = self._propagation_order(reversed_ids, ctx.rev_junctions, self._wall_reads(x))
        elif reversed_ids or ctx.rev_junctions:
            order = self._propagation_order(reversed_ids, ctx.rev_junctions)
        else:
            order = self._topological_order
        relay: dict = {}
        wall_nodes = self._wall_endpoint_nodes()
        change = math.inf
        loop: LaggedLoop | None = None
        seeded: LaggedLoop | None = None
        s_out: np.ndarray | None = None
        # A Jacobian evaluation carries the relay in every pass, so it seeds
        # (Newton) from its second; a residual's passes stay plain while they
        # contract fast enough (_plain_passes_too_slow).
        newton = with_relay
        balanced = False  # the loop overshot and had its heat balanced (#1649)
        prev_change = math.inf
        cap = self._MAX_LOOP_PASSES
        for n_pass in range(1, cap + 1):
            pass_state.lagged_read = False
            pass_state.lagged_nodes = set()
            pass_state.lagged_films = set()
            seeded = loop if newton else None
            pass_state.seeds = seeded.seeds() if seeded is not None else None
            m_read = {
                nid: (
                    prev.total_m_dot
                    if (prev := pass_state.prev_nodes.get(nid)) is not None
                    else None
                )
                for nid in wall_nodes
            }
            ctx.nodes = {}
            ctx.film_inf = {}
            ctx.T_no_gas = set()
            ctx.arrivals = {}
            ctx.boundary_arrivals = {}
            # A seeded pass carries the relay, whose seed columns are the
            # loop's slopes; the first pass only finds what lags.
            relay = self._propagate_pass(
                x,
                order,
                reversed_ids,
                with_relay or seeded is not None,
                ctx=ctx,
                pass_state=pass_state,
                record_boundary_arrivals=record_boundary_arrivals,
            )
            if not pass_state.lagged_read:
                return relay
            if n_pass == 1:
                self._refuse_heated_closed_loop(ctx)
            torn = {n for n in pass_state.lagged_nodes if n in pass_state.tears}
            species = self._present_species(ctx)
            signature = (
                tuple(sorted(pass_state.lagged_nodes)),
                tuple(sorted(pass_state.lagged_films)),
                frozenset(torn),
                species,
            )
            same = seeded is not None and seeded.signature == signature
            if loop is None or loop.signature != signature:
                loop = LaggedLoop(
                    pass_state.lagged_nodes,
                    pass_state.lagged_films,
                    torn,
                    self._own_pt_columns(pass_state.lagged_nodes),
                    len(self.unknown_names),
                    species,
                    self._n_species,
                )
            s_read = loop.vector(pass_state.prev_nodes, pass_state.prev_film_inf)
            s_out = loop.vector(ctx.nodes, ctx.film_inf)
            if s_out is None:
                break
            change = self._lagged_change(loop, s_read, s_out, m_read, ctx)
            # A NaN state never settles: stop now rather than run the cap.
            if change != change:
                break
            if (
                change < self._PROPAGATION_SETTLE_TOL
                and (same or not with_relay)
                and not pass_state.held  # its relay lacks the coefficients' part
            ):
                if not with_relay:
                    return {k: {} for k in relay}
                return loop.substitute(relay, loop.slopes(relay), s_out)
            Gs = loop.slopes(relay) if same and s_read is not None else None
            s_try = None
            if Gs is not None and not pass_state.held:
                s_try = loop.newton_point(s_read, s_out, Gs)
            walled = not self._wall_coupled_nodes.isdisjoint(pass_state.lagged_nodes)
            if (
                walled
                and not balanced
                and (
                    loop.overshot(s_out, s_read)
                    or (s_try is not None and loop.overshot(s_try, s_read))
                )
            ):
                # Off course (#1649). First the balance of the walls' heat, from
                # the nodes' fallback Tt, wherever the loop ran off to: with
                # every lagged node read at one state and the coefficients held
                # (``_PassState.held``), the Newton point is a conduction
                # network's solution, between the temperatures of the gases
                # that meet (a flame or a fixed heat adds its own). With their
                # slopes it can lie anywhere: a wall that heats a trickle
                # moves more with the trickle's Tt, not less.
                pass_state.held = frozenset(pass_state.lagged_nodes - pass_state.tears.keys())
                newton = balanced = True
                pass_state.prev_nodes, pass_state.prev_film_inf = loop.with_vector(
                    loop.at_fallback(s_out), ctx.nodes, ctx.film_inf
                )
                continue
            # The next pass reads the fixed point of this pass's linearisation
            # (Newton); a pass that was not seeded with this loop's columns
            # has no slopes, and the next reads its states as they are.
            s_next = s_out
            if pass_state.held:
                if Gs is None:
                    continue  # no slopes for this loop yet: read the same again
                s_try = loop.newton_point(s_read, s_out, Gs)
                if s_try is not None and loop.gas_point(s_try, s_read, s_read):
                    s_next = loop.clean_composition(s_try)
                    if loop.largest_step(s_next, s_read) < _BALANCE_HANDOVER:
                        pass_state.held = frozenset()
                else:
                    # No gas balances it (a fixed heat): on as a loop that did
                    # not overshoot, from the state this pass read.
                    pass_state.held = frozenset()
                    continue
            elif Gs is not None:
                if (
                    balanced
                    and s_try is not None
                    and _balanced_loop_settled(
                        change, self._lagged_change(loop, s_read, s_try, m_read, ctx)
                    )
                ):
                    # A strong wall's loop has a gain of 1e3 and more: the
                    # pass returns the rounding of what it read that many
                    # times larger, and never the state to the last digit.
                    # The Newton step takes the gain out.
                    return (
                        loop.substitute(relay, Gs, s_out) if with_relay else {k: {} for k in relay}
                    )
                if s_try is not None and loop.gas_point(s_try, s_read, s_out):
                    s_next = loop.clean_composition(s_try)
            elif not newton:
                newton = self._plain_passes_too_slow(prev_change, change)
            prev_change = change
            pass_state.prev_nodes, pass_state.prev_film_inf = loop.with_vector(
                s_next, ctx.nodes, ctx.film_inf
            )
        # Not settled: F is the last pass's, a function of x (each evaluation
        # starts from the fallbacks) but not the settled states (#1162, #1451).
        # Reported once per solver, as the penalty residual is.
        ctx.propagation_settled = False
        if not getattr(self, "_propagation_cap_warned", False):
            self._propagation_cap_warned = True
            warnings.warn(
                "NetworkSolver: the state propagation around a back-edge did not "
                f"settle in {n_pass} passes (largest lagged "
                f"change {change:.2e}"
                f"{' at ' + ctx.eval_where if ctx.eval_where else ''}); the "
                "residual at this point is the last pass's, not that of settled states.",
                RuntimeWarning,
                stacklevel=2,
            )
        if not with_relay:
            return {k: {} for k in relay}
        if seeded is not None and seeded is loop and s_out is not None:
            return loop.substitute(relay, loop.slopes(relay), s_out)
        base = len(self.unknown_names)
        return {k: {c: p for c, p in v.items() if c < base} for k, v in relay.items()}

    def _refuse_heated_closed_loop(self, ctx: EvalContext) -> None:
        """Refuse (ValueError) a trial point where heat goes round a
        recirculation loop that has no inflow from outside and nothing that
        could take the heat out (#1344).

        From the pass's positive streams (``ctx.arrivals``): a cycle none of
        whose nodes has a positive stream from outside the cycle (not from a
        boundary or an injection, not from a node with no inflow, which feeds
        its fallback state, and not from another closed loop, which has a
        steady state of its own: #1449 review) and that holds a fixed heat Q
        is refused when nothing else in it exchanges energy:
        - no node of it is wall-coupled (its ``_wall_`` EnergyBoundary), a
          combustor, or holds a Tt_target or fraction EnergyBoundary (a
          fraction < 0 contracts to its reference; a target's heat is an
          unknown, 0 at any root of such a loop, and is left alone
          conservatively);
        - no element between its nodes is a turbomachine (the only element
          that rewrites a stream's Tt) or a wall's heated endpoint;
        - its fixed Q are all of one sign.
        Then each pass adds the heat to the loop with no fixed point, and no
        root has the loop either: with no inflow, its outflow is zero at a
        root, so its energy balance needs the Q to sum to zero. A loop whose
        heat a compressor, a wall or a cooling fraction balances has roots
        and steady states, and is propagated as before (#1449 review).

        The passes used to run until the rate test could stop them, at least
        _PROPAGATION_RATE_MIN_PASSES per evaluation: the #1242 dead-end
        network from flows of 1e-11 took 31.7 s for ~147,000 passes, its
        loop's T rising 30,000 K a pass to 3e6 K."""
        # (source node, element) of each positive stream; an injection's
        # (None, None) comes from outside.
        sources = {
            nid: [(a.src, a.elem) for a in arr if a.weight > 0.0]
            for nid, arr in ctx.arrivals.items()
        }
        nodes = self.network.nodes
        # Nodes fed by other nodes only, and their streams among each other.
        # A MassFlowBoundary is a node here: its supply is a stream from
        # outside, and one that nothing flows into is in no loop.
        unfed = {
            n
            for n, srcs in sources.items()
            if srcs
            and not isinstance(nodes[n], PressureBoundary)
            and all(
                src is not None and not isinstance(nodes[src], PressureBoundary) for src, _ in srcs
            )
        }
        if not unfed:
            return
        succ: dict[str, list[tuple[str, Any]]] = {}
        for nid in unfed:
            for src, elem in sources[nid]:
                succ.setdefault(src, []).append((nid, elem))
        pred: dict[str, list[str]] = {}
        for src, nxts in succ.items():
            for n, _ in nxts:
                pred.setdefault(n, []).append(src)

        def reach(start: str, edges: dict[str, list[str]]) -> set[str]:
            out: set[str] = set()
            todo = [n for n in edges.get(start, ()) if n in unfed]
            while todo:
                n = todo.pop()
                if n not in out:
                    out.add(n)
                    todo.extend(m for m in edges.get(n, ()) if m in unfed)
            return out

        down_edges = {k: [n for n, _ in v] for k, v in succ.items()}
        heated_ends = {e for w in self.network.walls.values() for e in w.heated_endpoints}
        done: set[str] = set()
        for nid in sorted(unfed):
            if nid in done:
                continue
            down = reach(nid, down_edges)
            if nid not in down:
                continue
            loop = down & reach(nid, pred)
            done |= loop
            if any(src not in loop for n in loop for src, _ in sources[n]):
                continue  # fed from outside the loop
            q_signs: set[bool] = set()
            balanced = False
            for n in loop:
                node = nodes[n]
                if n in self._wall_coupled_nodes or isinstance(node, CombustorNode):
                    balanced = True
                for eb in getattr(node, "energy_boundaries", None) or ():
                    if eb.is_target or float(eb.fraction) != 0.0:
                        balanced = True
                    elif float(eb.Q) != 0.0:
                        q_signs.add(float(eb.Q) > 0.0)
                for nxt, elem in succ.get(n, ()):
                    if nxt in loop and (
                        isinstance(elem, TurbomachineElement) or elem.id in heated_ends
                    ):
                        balanced = True
            if balanced or len(q_signs) != 1:
                continue
            raise ValueError(
                f"heated recirculation through {sorted(loop)} has no inflow from outside "
                "at this point: its heat has nothing to carry it away, and the loop's "
                "temperature no steady value"
            )

    def _wall_endpoint_nodes(self) -> list[str]:
        """Nodes that are a wall's side: their htc reads the node's
        throughput (its NodeDerived ``total_m_dot`` in the context), which a
        pass sets only when it reaches the node, so a wall read ahead of it
        takes the previous pass's (a lagged read)."""
        if not (self.network.thermal_coupling_enabled and self.network.walls):
            return []
        nodes = self.network.nodes
        out: list[str] = []
        for wall in self.network.walls.values():
            for end in (wall.element_a, wall.element_b):
                if end in nodes and end not in out:
                    out.append(end)
        return out

    def _own_pt_columns(self, nodes: Any) -> dict[str, int]:
        """node id -> index of its own Pt unknown, for the nodes that have one."""
        out: dict[str, int] = {}
        for nid in nodes:
            i = self._name_to_index.get(f"{nid}.Pt")
            if i is not None:
                out[nid] = i
        return out

    def _plain_passes_too_slow(self, prev: float, change: float) -> bool:
        """Whether a residual evaluation's plain passes, contracting at the
        rate of their last two changes, would need more than
        _PLAIN_PASS_BUDGET passes more to settle: then the next passes are
        Newton's. A plain pass skips the relay, a Newton pass carries it; a
        wall back-edge contracting x1000 a pass settles in three plain ones."""
        if not (math.isfinite(prev) and prev > 0.0):
            return False
        rate = change / prev
        if not rate < 1.0:
            return True
        tol = self._PROPAGATION_SETTLE_TOL
        if change <= tol:
            return False
        return math.log(tol / change) / math.log(rate) > self._PLAIN_PASS_BUDGET

    def _present_species(self, ctx: EvalContext) -> tuple[int, ...]:
        """The species any node or film gas of this pass holds."""
        held = np.zeros(self._n_species, dtype=bool)
        for Y in [nd.Y for nd in ctx.nodes.values()] + [fi[1] for fi in ctx.film_inf.values()]:
            if len(Y) == self._n_species:
                held |= np.asarray(Y, dtype=float) != 0.0
        return tuple(int(i) for i in np.flatnonzero(held))

    def _lagged_change(
        self,
        loop: LaggedLoop,
        s_read: np.ndarray | None,
        s_out: np.ndarray,
        m_read: dict[str, Any],
        ctx: EvalContext,
    ) -> float:
        """How far a pass is from the fixed point: the largest gap between
        each lagged state it derived and the one it read -- T relative, Y
        absolute -- and between each wall node's throughput and the one its
        walls read (``total_m_dot``, relative; #1162). inf where a pass read
        a state the previous one did not hold (the first pass reads the
        fallbacks); NaN for a NaN state, which never settles."""
        if np.any(s_out != s_out):
            return math.nan
        if s_read is None:
            return math.inf
        d = np.abs(s_out - s_read)
        if np.any(d != d):
            return math.nan
        for sl in loop.slots:
            if sl.i_T is not None:
                d[sl.i_T] /= max(abs(float(s_out[sl.i_T])), 1.0)
        worst = float(np.max(d, initial=0.0))
        for nid, m_prev in m_read.items():
            nd = ctx.nodes.get(nid)
            m = nd.total_m_dot if nd is not None else None
            if m is None and m_prev is None:
                continue
            if m is None or m_prev is None:
                return math.inf
            worst = max(worst, abs(float(m) - float(m_prev)) / max(abs(float(m)), 1e-300))
        return worst

    def _relay_mix(
        self,
        out: dict,
        nid: str,
        stream_info: list[tuple],
        mix_res: Any,
        wall_contributions: list[_WallHeat],
        lift: _HeatLift,
        x: np.ndarray,
        relay: dict,
        up: Any,
        ctx: EvalContext,
        pass_state: _PassState | None = None,
    ) -> None:
        """Chain one mixer's sensitivities into ``out`` (relay[node] layout):
        its streams (by flow into ``nid`` and through each stream's source
        node) and the wall heat it takes. Used for every node, and for a
        heated duct's exit state (its own stream and its own wall heat, #672).
        ``lift``: of the heat the mixer was given (``_mixer_heat``).
        """
        by_lift = float(mix_res.dTt_mix_dQ) * lift.Q * lift.slope if lift.slope else 0.0
        n_species = self._n_species
        arriving = any(float(st[0].m_dot) > 0.0 for st in stream_info)
        # Iterate over stream_info (one entry per upstream stream, including
        # multiple entries for multi-port elements like TeeJunctionElement).
        for i, (s_up, elem, src_nid, coeffs) in enumerate(stream_info):
            # A turbomachine's stream arrives at Tt_out(Tt_in, Y), f Pt_in (#893).
            tm = getattr(s_up, "_turbomachine", None)
            t_jac = mix_res.dTt_mix_d_stream[i]
            pt_jac = mix_res.dPt_mix_d_stream[i]
            # dY_mix_d_stream is indexed by [species][stream]
            y_jacs = [mix_res.dY_mix_d_stream[k][i] for k in range(n_species)]

            # 1. Direct dependency on upstream mass flow (if it's a solver unknown)
            # A boundary's own supply (no element) has its flow's columns only.
            m_indices = None if elem is None else self._unknown_indices.get(elem.id)
            if m_indices or (elem is None and coeffs):
                # flow_jac_at_node maps each unknown index to its coefficient
                # in d(stream_i.m_dot)/d(x). For 2-port: {idx: 1.0}. For tee:
                # may involve 2 unknowns (m_dot_com and m_dot_branch).
                # The stream's flow is the one INTO this node for a
                # single-source element (flow_at_node(nid), as set in
                # stream_info above), so its derivative must be taken at
                # nid too. Taking it at src_nid gave a branching tee's
                # straight sink d/d(m_com) only and dropped the -1 on
                # m_branch.
                if coeffs is not None:
                    flow_jac = coeffs
                else:
                    jac_node = nid if len(elem.all_source_nodes()) == 1 else src_nid
                    flow_jac = elem.flow_jac_at_node(jac_node, m_indices)
                for idx, coeff in flow_jac.items():
                    node_relay = out.setdefault(
                        idx, {"T": 0.0, "Y": np.zeros(n_species), "Pt_mix": 0.0}
                    )
                    node_relay["T"] += t_jac.d_mdot * coeff
                    if not arriving or float(s_up.m_dot) >= 0.0:  # in the mix
                        node_relay["T"] += by_lift * coeff
                    node_relay["Pt_mix"] += pt_jac.d_mdot * coeff
                    for k in range(n_species):
                        node_relay["Y"][k] += y_jacs[k].d_mdot * coeff

            # 2. Recursive dependency on upstream P/T/Y via src_nid relay:
            # dT/dx = dT/dTt_in dTt_in/dx + dT/dPt_in dPt_in/dx + dT/dY_in dY_in/dx,
            # and dPt_mix/dx and dY_mix/dx alike, all unknowns together.
            sens = up(src_nid) if elem is not None and src_nid in relay else {}
            if sens:
                Tt = np.array([q["T"] for q in sens.values()])
                Pt = np.array([q.get("Pt", 0.0) for q in sens.values()])
                Y = np.array([q["Y"] for q in sens.values()])
                if tm is not None:
                    dT_dT, dT_dY, f_pt = tm
                    Tt, Pt = dT_dT * Tt + Y @ np.asarray(dT_dY), f_pt * Pt
                # Note: stagnation Pt doesn't usually have T/Y dependency, but we relay it if present
                dT = t_jac.d_Tt * Tt + t_jac.d_Pt * Pt + Y @ np.asarray(t_jac.d_Y)
                dPt = pt_jac.d_Tt * Tt + pt_jac.d_Pt * Pt + Y @ np.asarray(pt_jac.d_Y)
                dY = (
                    np.outer(Tt, [q.d_Tt for q in y_jacs])
                    + np.outer(Pt, [q.d_Pt for q in y_jacs])
                    + Y @ np.array([q.d_Y for q in y_jacs]).T
                )
                for n, idx in enumerate(sens):
                    node_relay = out.setdefault(
                        idx, {"T": 0.0, "Y": np.zeros(n_species), "Pt_mix": 0.0}
                    )
                    node_relay["T"] += float(dT[n])
                    node_relay["Pt_mix"] += float(dPt[n])
                    node_relay["Y"] += dY[n]

        # Wall coupling relay extension: dT_node/dx += dT_mix/dQ * dQ/dx
        # Full chain rule with channel Jacobians:
        #   dQ/dmdot = dQ/dh_a * dh_a/dmdot + dQ/dT_aw_a * dT_aw_a/dmdot + (side B terms)
        #   dQ/dT    = dQ/dh_a * dh_a/dT    + dQ/dT_aw_a * dT_aw_a/dT    + (side B terms)
        if wall_contributions:
            # Wall Q is a heat rate [W]: dT/dQ = (1/cp) / m_eff, m_eff
            # the flow the mixer spreads Q over (dTt_mix_dQ, exact also
            # below kMixerHeatMdotFloor and for a non-positive total).
            dTt_mix_dQ = mix_res.dTt_mix_dQ
            # A held pass (#1649) keeps the coefficients it read.
            held = bool(pass_state is not None and pass_state.held)
            at = (x, relay, up, ctx, pass_state)
            for w in wall_contributions:
                f = dTt_mix_dQ * (lift.factor if w.limited else 1.0)
                for idx, d in w.relay(self, held, *at).items():
                    nr = out.setdefault(idx, {"T": 0.0, "Y": np.zeros(n_species), "Pt": 0.0})
                    nr["T"] += f * d

    def _chain_set(self, shared: _WallSet, held: bool, *at: Any) -> None:
        """The slopes of a set's heats in the unknowns, through what every wall of
        it reads (#1627): once per reading, a liner's rows all move each other."""
        if shared.by_wall is not None:
            return
        n, m = len(shared.walls), len(shared.streams)
        rows: list[dict] = []
        for ex, now in zip(shared.walls, shared.settled, strict=True):
            rows += self._wall_input_slopes(ex, now, shared, held, *at)
        h = _solver_tools.wall_set_exchange_and_jacobian(*shared.inputs)
        inlets: list[dict[int, float]] = []
        relay, up = at[1], at[2]
        for k, side in enumerate(shared.streams.values()):
            cap = self._stream_capacity(side, shared.inputs[1][k], h.T_out[k], h.dC_dT_in[k])
            rows.append({})
            self._relay_capacity(rows[-1], 1.0, cap, relay, up)
            feed = up(side.feed) if side.feed in relay else {}
            inlets.append({idx: float(q["T"]) for idx, q in feed.items()})
        width = 1 + max((idx for row in [*rows, *inlets] for idx in row), default=0)
        by_input = np.zeros((_INPUTS * n + m, width))
        for k, row in enumerate(rows):
            for idx, v in row.items():
                by_input[k, idx] = v["T"]

        def of(d: Any, count: int) -> np.ndarray:
            # A set between nodes alone has no stream: no rows then.
            return np.hstack([_by_inputs(d, count, n), np.reshape(d.dC, (count, m))])

        if m and not held:
            # The means move with the inlets and all inputs, and the walls' with them:
            # dT = dT_in + M (inputs + by_T dT).
            dT_in = np.zeros((m, width))
            for k, row in enumerate(inlets):
                for idx, v in row.items():
                    dT_in[k, idx] = v
            M, own = of(h.dT_mean, m), _INPUTS * n
            J = np.eye(m) - M[:, :own] @ shared.by_T
            by_input[:own] += shared.by_T @ np.linalg.solve(J, M @ by_input + dT_in)
        shared.by_wall = of(h.dQ, n) @ by_input
        shared.by_stream = of(h.dheat, m) @ by_input

    def _stream_capacity(
        self, side: _WallSide, gas: Any, T_out: float, dC_dT_in: float
    ) -> _WallCapacity:
        """The capacity rate of a stream along walls, m cp to its own outlet, by
        what moves it but the heat (#1707)."""
        T, X = float(gas.T_in), list(gas.X)
        cp = cb.cp_secant_mass_and_jacobian(T, T_out, X)[0]
        sign = -1.0 if float(side.state.m_dot) < 0.0 else 1.0
        return _WallCapacity(
            gas.m * cp,
            dict.fromkeys(self._unknown_indices.get(side.eid, [])[:1], sign * cp),
            {side.feed: dC_dT_in},
            [(side.feed, lambda: gas.m * np.asarray(cb.cp_secant_mass_dY(T, T_out, X)))],
            sign=sign,
        )

    def _wall_input_slopes(
        self, ex: _WallExchange, now: _WallExchange, shared: _WallSet, held: bool, *at: Any
    ) -> list[dict]:
        """The slopes of a wall's UA, drive, capacity rates and share in the unknowns,
        at its streams' mean temperatures as they are: their own come with the
        set's."""
        none = _WallSlopes(0.0, 0.0, 0.0, 0.0)
        a_T, b_T = none._replace(T_aw_a=1.0), none._replace(T_aw_b=1.0)
        out: list[dict] = [{} for _ in range(_INPUTS)]
        res = now.result

        def at_mean(side: _WallSide | None) -> _WallSide | None:
            if side is None or side.eid not in shared.streams:
                return side
            by = side.part, side.dpart * (side.rise / side.part if side.part else 0.0)
            return replace(side, ch=_HeldGasHtc(side.ch, *by), bare=_HeldGasHtc(side.bare, *by))

        def without(d: _WallSlopes) -> _WallSlopes:
            """Those but by the temperature of a gas at its mean."""
            for name, side in (("a", now.a), ("b", now.b)):
                if side is None or side.eid not in shared.streams:
                    continue
                by_T, by_m = getattr(d, f"Tt_{name}"), getattr(d, f"m_{name}")
                moved = side.dpart * (side.rise / side.part if side.part else 0.0)
                d = d._replace(
                    **{f"Tt_{name}": (1.0 - side.part) * by_T, f"m_{name}": by_m + moved * by_T}
                )
            return d

        mean = replace(now, a=at_mean(now.a), b=at_mean(now.b))
        self._relay_wall(out[0], 1.0, mean, without(res.dUA), held, *at)
        if _is_plain(ex.wall):
            self._relay_wall(out[1], 1.0, ex, a_T._replace(T_aw_b=-1.0), held, *at)
            for k, by_a, by_b in (
                (2, now.cap_a.dT_aw, now.cap_a.dT_aw_other),
                (3, now.cap_b.dT_aw_other, now.cap_b.dT_aw),
            ):
                if by_a or by_b:
                    by = none._replace(T_aw_a=by_a, T_aw_b=by_b)
                    self._relay_wall(out[k], 1.0, ex, by, held, *at)
        else:
            # Each end drives with the surface's own T_aw at the inlet and what the film
            # and radiation put on top at the mean.
            ends: list[dict] = [{}, {}]
            for end, side, own, d in zip(ends, (now.a, now.b), (a_T, b_T), res.d_ends, strict=True):
                self._relay_wall(end, 1.0, mean, without(d), held, *at)
                if side is None:
                    continue
                for f, of in ((1.0, ex), (-1.0, mean)):
                    bare = [q and replace(q, ch=q.bare) for q in (of.a, of.b)]
                    self._relay_wall(end, f, replace(of, a=bare[0], b=bare[1]), own, held, *at)
            for k, by_a, by_b in (
                (1, 1.0, -1.0),
                (2, now.cap_a.dT_aw, now.cap_a.dT_aw_other),
                (3, now.cap_b.dT_aw_other, now.cap_b.dT_aw),
            ):
                for f, end in ((by_a, ends[0]), (by_b, ends[1])):
                    if f != 0.0:
                        for idx, v in end.items():
                            out[k].setdefault(idx, {"T": 0.0})["T"] += f * v["T"]
        self._relay_capacity(out[2], 1.0, now.cap_a, *at[1:3])
        self._relay_capacity(out[3], 1.0, now.cap_b, *at[1:3])
        self._relay_uptake(out[4], now.cap_b.share, now.cap_a)
        self._relay_uptake(out[4], now.cap_a.share, now.cap_b)
        return out

    def _relay_wall(
        self,
        out: dict,
        f: float,
        ex: _WallExchange,
        slopes: _WallSlopes,
        held: bool,
        x: np.ndarray,
        relay: dict,
        up: Any,
        ctx: EvalContext,
        pass_state: _PassState | None,
    ) -> None:
        """Chain a quantity of a wall into ``out`` through all its sides read:
        ``slopes`` in their h, T_aw and gas; ``f``: the slope of ``out``'s
        temperature in it."""
        if held:
            slopes = slopes._replace(h_a=0.0, h_b=0.0)
        at = (x, relay, up, ctx, pass_state)
        self._relay_wall_side(out, f, ex.wall, ex.a, slopes.h_a, slopes.T_aw_a, slopes[4:8], *at)
        if ex.b is not None:  # else no stream there (#970)
            self._relay_wall_side(out, f, ex.wall, ex.b, slopes.h_b, slopes.T_aw_b, slopes[8:], *at)

    def _relay_uptake(self, out: dict, f: float, cap: _WallCapacity) -> None:
        """Chain the part of a wall's heat a node side takes up
        (``_WallCapacity.share``) into ``out``."""
        for idx, d in cap.dshare.items():
            nr = out.setdefault(idx, {"T": 0.0, "Y": np.zeros(self._n_species), "Pt": 0.0})
            nr["T"] += f * d

    def _relay_capacity(
        self, out: dict, f: float, cap: _WallCapacity, relay: dict, up: Any
    ) -> None:
        """Chain a capacity rate into ``out``: by the flows it is made of, and
        by the temperature and composition of the nodes they come from."""
        if f == 0.0:
            return
        n_species = self._n_species
        for idx, d in cap.dm.items():
            nr = out.setdefault(idx, {"T": 0.0, "Y": np.zeros(n_species), "Pt": 0.0})
            nr["T"] += f * d
        for node, d in cap.dT.items():
            for idx, sens_up in up(node).items() if node in relay else ():
                nr = out.setdefault(idx, {"T": 0.0, "Y": np.zeros(n_species), "Pt": 0.0})
                nr["T"] += f * d * sens_up["T"]
        for node, grad in cap.dY:
            ups = up(node) if node in relay else {}
            moved = [(i, q["Y"]) for i, q in ups.items() if np.any(q["Y"])]
            dC_dY = grad() if moved else None
            for idx, sens_Y in moved:
                nr = out.setdefault(idx, {"T": 0.0, "Y": np.zeros(n_species), "Pt": 0.0})
                nr["T"] += f * float(np.dot(dC_dY, sens_Y))

    def _relay_wall_side(
        self,
        out: dict,
        f: float,
        wall: Any,
        side: _WallSide,
        dh: float,
        dT_aw: float,
        radiation: tuple[float, float, Any, float],
        x: np.ndarray,
        relay: dict,
        up: Any,
        ctx: EvalContext,
        pass_state: _PassState | None,
    ) -> None:
        """Chain what a wall quantity (its heat, or its UA) reads of one side
        into ``out``: ``dh`` and ``dT_aw`` its slopes in the side's h and T_aw,
        ``radiation`` those in the stream's Tt, P and composition and its flow
        (#793), ``f``
        the slope of ``out``'s temperature in the quantity."""
        n_species = self._n_species
        obj, ch = side.obj, side.ch
        rad_T, rad_P, rad_Y, rad_m = radiation

        # Its composition (#717): h, T_aw and C move with Y, and radiation by its
        # fuel/air ratio or emissivity (#793).
        by_Y = self._wall_side_dQ_dY(dh, dT_aw, ch)
        if rad_Y is not None:
            arr = np.asarray(rad_Y, dtype=float)
            by_Y = arr if by_Y is None else by_Y + arr
        # Temperature coupling: through the node feeding the side
        if side.feed in relay:
            factor_T = f * (dT_aw * ch.dT_aw_dT + dh * ch.dh_dT + rad_T)
            for idx, sens_up in up(side.feed).items():
                nr = out.setdefault(idx, {"T": 0.0, "Y": np.zeros(n_species), "Pt": 0.0})
                nr["T"] += factor_T * sens_up["T"]
                if by_Y is not None and side.mixed is None:
                    nr["T"] += f * float(np.dot(by_Y, sens_up["Y"]))
        if side.mixed is not None and by_Y is not None:
            moved = side.mixed.slopes(
                lambda n: {k: q["Y"] for k, q in up(n).items()} if n in relay else {}
            )
            for idx, dY in moved.items():
                nr = out.setdefault(idx, {"T": 0.0, "Y": np.zeros(n_species), "Pt": 0.0})
                nr["T"] += f * float(np.dot(by_Y, dY))

        # Mass-flow coupling (direct)
        for idx, dm in self._htc_flow_columns(side.eid, ctx, pass_state):
            by_m = dh * ch.dh_dmdot + dT_aw * ch.dT_aw_dmdot + rad_m
            factor_mdot = f * self._htc_mdot_sign(obj, x) * by_m
            nr = out.setdefault(idx, {"T": 0.0, "Y": np.zeros(n_species), "Pt": 0.0})
            nr["T"] += factor_mdot * dm

        # Neighbour flows the side's htc reads (#465)
        self._relay_flow_inputs(out, obj, ch, f * dh)
        # The film's provider flow and coolant temperature (#386)
        self._relay_film(out, wall, ch, f * dT_aw, relay, up)
        # and the film's own h on that side (#962)
        self._relay_film_h(out, wall, ch, f * dh, relay, up)
        # A reference temperature on neighbours' flows and T (#467)
        self._relay_reference_inputs(out, obj, ch, f * dT_aw, relay, up)

        # Pressure coupling (#496): the side's T_aw moves with its feed node's
        # static P at fixed flow (v ~ 1/rho); h does not. A momentum chamber's
        # h does too, through its static T. A duct's T_aw moves with its feed's
        # Pt instead (#636), and so does its h, through the duct's static T.
        for key, rad in (("P", rad_P), ("Pt", None)):
            idx_P = self._name_to_index.get(f"{side.feed}.{key}")
            d = dT_aw * getattr(ch, f"dT_aw_d{key}", 0.0) + dh * getattr(ch, f"dh_d{key}", 0.0)
            if rad:
                d += rad
            if idx_P is not None and d != 0.0:
                nr = out.setdefault(idx_P, {"T": 0.0, "Y": np.zeros(n_species), "Pt": 0.0})
                nr["T"] += f * d

    def _boundary_seed_relay(self, nid: str) -> dict:
        """A flow boundary's relay from its own state alone: d(Pt)/d(own Pt
        unknown) = 1, no T or Y sensitivity (its T and Y are fixed)."""
        i = self._name_to_index.get(f"{nid}.Pt")
        return {} if i is None else {i: {"T": 0.0, "Y": np.zeros(self._n_species), "Pt": 1.0}}

    def _propagate_pass(
        self,
        x: np.ndarray,
        order: list[str],
        reversed_ids: set[str],
        with_relay: bool = True,
        *,
        ctx: EvalContext | None = None,
        pass_state: _PassState | None = None,
        record_boundary_arrivals: bool = False,
    ) -> dict:
        """One pass of the state propagation in ``order`` (see _propagate_states)."""
        if ctx is None:
            ctx = EvalContext()
        if pass_state is None:
            pass_state = _PassState(tears=self._tear_index)
        # relay[node_id][global_unknown_index] = {'T': dT/dx, 'Y': [dY/dx], 'Pt_mix': dP_total_mix/dx}
        relay = {nid: {} for nid in self.network.nodes}
        done: set[str] = set()
        current: list[str] = [""]

        def up(n: str) -> dict:
            if n in done and n != current[0] and n not in pass_state.held:
                i_tear = pass_state.tears.get(n)
                if i_tear is None:
                    return relay[n]
                # As its state is read: the unknown's Tt, this pass's Y.
                no_Y = {"Y": np.zeros(self._n_species), "Pt_mix": 0.0}
                torn = {k: {**v, "T": 0.0} for k, v in relay[n].items()}
                torn[i_tear] = {**torn.get(i_tear, no_Y), "T": 1.0}
                return torn
            node_n = self.network.nodes.get(n)  # None for a film/Rayleigh key
            if (
                node_n is not None
                and node_n.is_flow_boundary
                and n not in done
                and n not in pass_state.mixing
            ):
                # A flow boundary read ahead of its order gives its OWN state,
                # not the previous pass's (_get_node_state_with_prev): its
                # fixed T and Y, its pressures from x. Its sensitivities are
                # those of that state -- the own-unknown seeds. A borrowed
                # mix put 1.85e12 on a splitter outlet's row where the
                # residual had no such dependence (#1253).
                # A mass-flow boundary that something flows into is no such
                # boundary: its state is the mix, so read ahead it lags, and
                # so do its sensitivities (#1496, #1263).
                return self._boundary_seed_relay(n)
            # Read ahead of the order (a back-edge), or by the node being
            # processed through its own walls (its relay is still being
            # built): the lagged key's seed (_lagged_loop), unit columns that
            # _propagate_states substitutes out at the fixed point. A pass
            # before the seeds exist borrows nothing.
            seed = pass_state.seeds.get(n) if pass_state.seeds is not None else None
            lagged = pass_state.lagged_nodes if node_n is not None else pass_state.lagged_films
            lagged.add(n)
            # A relay read ahead lags as a state read does: the propagation
            # solves for it, and its seed columns never leave unsubstituted.
            pass_state.lagged_read = True
            i_tear = pass_state.tears.get(n)
            if i_tear is not None:
                # A tear (#1451), also one read by itself through its own
                # walls (#1451 review: a walled tear chamber's row was 20 %
                # off, its state the unknown's and its relay the lagged one):
                # its Tt is the unknown's (d/d itself = 1); only its
                # composition lags, as its Y does.
                torn = dict(seed or {})
                torn[i_tear] = {
                    **torn.get(i_tear, {"Y": np.zeros(self._n_species), "Pt_mix": 0.0}),
                    "T": 1.0,
                }
                return torn
            return seed or {}

        has_walls = self.network.thermal_coupling_enabled and bool(self.network.walls)
        walls = _WallReader(self, x, ctx, pass_state)
        film_discharges = self._film_discharges() if has_walls else {}
        # Each pass derives the heated ducts' exit states afresh (#672): one
        # that no node takes this pass (no flow into it) reads as adiabatic.
        ctx.rayleigh_exit.clear()

        for nid in order:
            ctx.eval_where = f"node '{nid}'"
            node = self.network.nodes[nid]
            done.add(nid)
            current[0] = nid

            # Elements delivering INTO nid by the sign of their flow (#481). A
            # junction with a reversed port delivers by the sign of its port
            # flows instead, below (#517). So no stream handed to a node is
            # negative (#1239): a node's signed inflow sum is its arriving
            # total and its throughput. Exceptions: an inline
            # MassFlowBoundary's own stream, which only its own node takes,
            # and a junction port fed by a legacy tee, which has no index of
            # its own to reverse by (#1301).
            rev_jct = ctx.rev_junctions
            up_elems, rev_in, jct_in = self._delivering_elements(nid, reversed_ids, rev_jct)

            # Boundaries with NO inflow are pure sources
            if node.is_flow_boundary and not up_elems and not rev_in and not jct_in:
                T, Y, _ = node.compute_derived_state([])
                ctx.nodes[nid] = NodeDerived(Tt=float(T), Y=Y)
                if nid in self._inline_injections and self._own_supply(nid, ctx) > 0.0:
                    # Every leg flows out: its injection is all that arrives.
                    m_inj = self._own_supply(nid, ctx)
                    ctx.arrivals[nid] = [
                        Arrival(m=m_inj, Tt=float(T), Y=list(Y), src=None, elem=None, weight=m_inj)
                    ]
                if not with_relay:
                    continue
                # Seed relay for boundary's own unknowns
                relay[nid] = self._boundary_seed_relay(nid)
                continue

            # stream_info: (state, elem, src_nid) - one entry per upstream stream.
            # Multi-port elements (e.g. TeeJunctionElement) contribute multiple entries.
            stream_info: list[tuple] = []
            for elem in up_elems:
                indices = self._unknown_indices.get(elem.id, [])
                # Compute named m_dot Jacobian for this element once (flow into nid).
                # Stored on each upstream state so MomentumChamberNode can build the
                # correct d_res/dm_dot Jacobian even when the element has named unknowns
                # like tee.m_dot_com / tee.m_dot_branch instead of a plain elem.m_dot.
                elem_jac_names: dict[str, float] = {}
                if indices:
                    for col, coeff in elem.flow_jac_at_node(nid, indices).items():
                        if col < len(self.unknown_names):
                            elem_jac_names[self.unknown_names[col]] = coeff
                _single_source = len(elem.all_source_nodes()) == 1
                for src_nid in elem.all_source_nodes():
                    state_up = self._get_node_state_with_prev(
                        self.network.nodes[src_nid], x, ctx, pass_state
                    )
                    if indices:
                        # For single-source elements (channels, branching tees) use the
                        # flow INTO the current sink node (nid) so that each sink's
                        # throughput reflects its actual partial flow, not the
                        # supplier's total.  For multi-source elements (merging tees) each
                        # source contributes its own partial flow, so keep flow_at_node
                        # called with src_nid.
                        if _single_source:
                            state_up.m_dot = elem.flow_at_node(nid, x, indices)
                        else:
                            state_up.m_dot = elem.flow_at_node(src_nid, x, indices)
                        state_up._element_id = elem.id
                        state_up._m_dot_jac_names = elem_jac_names
                    self._name_source(state_up, src_nid, pass_state)
                    if isinstance(elem, TurbomachineElement):
                        # A compressor or turbine delivers its stream at its
                        # outlet stagnation state (#893); _relay_mix chains
                        # Tt_out through Tt_in and Y, and Pt_out through Pt_in.
                        Tt_out, dT_dT, dT_dY, f_pt = elem.outlet_stagnation(state_up)
                        state_up.Tt = Tt_out
                        state_up.Pt = f_pt * float(state_up.Pt)
                        state_up._turbomachine = (dT_dT, np.asarray(dT_dY, dtype=float), f_pt)
                    stream_info.append((state_up, elem, src_nid, None))
            # A reversed element delivers -m_dot from its to_node (#481).
            for elem in rev_in:
                i_m = self._two_port_mdot_indices()[elem.id]
                state_up = self._get_node_state_with_prev(
                    self.network.nodes[elem.to_node], x, ctx, pass_state
                )
                state_up.m_dot = -float(x[i_m])
                state_up._element_id = elem.id
                state_up._m_dot_jac_names = {f"{elem.id}.m_dot": -1.0}
                self._name_source(state_up, elem.to_node, pass_state)
                stream_info.append((state_up, elem, elem.to_node, {i_m: -1.0}))
            # A junction with a reversed port, by the sign of its port flows.
            for elem in jct_in:
                streams = self._junction_streams(nid, *rev_jct[elem.id])
                # The node takes d(total inflow)/dx once per element (it
                # de-duplicates by element id), so every stream carries the
                # element's TOTAL, as flow_jac_at_node does for a merge.
                total_jac: dict[str, float] = {}
                for _, _, jac in streams:
                    for col, coeff in jac.items():
                        name = self.unknown_names[col]
                        total_jac[name] = total_jac.get(name, 0.0) + coeff
                for src_nid, m, jac in streams:
                    state_up = self._get_node_state_with_prev(
                        self.network.nodes[src_nid], x, ctx, pass_state
                    )
                    state_up.m_dot = m
                    state_up._element_id = elem.id
                    state_up._m_dot_jac_names = total_jac
                    self._name_source(state_up, src_nid, pass_state)
                    stream_info.append((state_up, elem, src_nid, jac))
            # A MassFlowBoundary that something flows into mixes its own
            # supply with it: the mass row already counts its m_dot, so the
            # mixing must too, at its own Tt and Y, whichever way its elements
            # are declared (#481 between elements; #1263 a source with a
            # reversed leg delivered the arriving gas alone, 500 K for a
            # 352 K mix, and jumped there at the leg's reversal). What a
            # boundary withdraws leaves at the mix, so it is no stream here.
            # Its Tt and Y are fixed; a FuelBoundary's flow is an unknown.
            m_own = self._own_supply(nid, ctx) if isinstance(node, MassFlowBoundary) else 0.0
            if m_own > 0.0 and (stream_info or nid in self._inline_injections):
                own = self._get_node_state(node, x, ctx)
                inj = NetworkMixtureState(
                    P=own.P,
                    Pt=own.Pt,
                    Tt=float(node.Tt),
                    m_dot=m_own,
                    Y=node.Y if node.Y is not None else self._default_Y,
                )
                own_jac: dict[int, float] = {}
                if isinstance(node, FuelBoundary):
                    # d(m_dot)/d(ln m_dot) = m_dot
                    own_jac[self._name_to_index[node.m_dot_unknown]] = m_own
                stream_info.append((inj, None, nid, own_jac))
            flows = [float(s.m_dot) for s, _, _, _ in stream_info]
            zf_here = [
                i
                for i, (_, elem, _, _) in enumerate(stream_info)
                if elem is not None and self._zero_flow_feeds.get(elem.id) == nid
            ]
            if zf_here:
                stream_info = self._weigh_zero_flow_feeds(nid, stream_info, zf_here)
            no_inflow = not stream_info and not node.is_flow_boundary
            up_states = [s for s, _, _, _ in stream_info]
            # What this pass mixes into nid, as it mixes it: the one record of
            # a node's inflows (``_node_inflow_streams``).
            ctx.arrivals[nid] = [
                Arrival(
                    m=m,
                    Tt=float(s.Tt),
                    Y=list(s.Y),
                    src=None if elem is None else src,
                    elem=elem,
                    weight=float(s.m_dot),
                )
                for m, (s, elem, src, _) in zip(flows, stream_info, strict=True)
            ]

            # Wall Coupling: evaluate walls BEFORE compute_derived_state
            # so that wall heat enters via ctx.wall_Q (extra_Q).
            wall_contributions: list[_WallHeat] = []
            if has_walls:
                wall_contributions = self._evaluate_walls_for_node(nid, x, ctx, walls)

            # A Tt_target boundary's heat is its unknown's value at x (#792).
            target_cols = self._target_q_columns.get(nid, ())
            for eb, i_q in target_cols:
                ctx.target_Q[eb.id] = float(x[i_q])

            # The gas a film's holes discharge into, before their coolant
            # mixes in (#694): the T_inf the film's eta is defined against.
            # After the node's walls (#1169) and its target heat (#1181): it
            # takes both at this x.
            for pid in film_discharges.get(nid, ()):
                if self._film_unmix(
                    nid,
                    pid,
                    stream_info,
                    wall_contributions,
                    x,
                    relay,
                    up,
                    with_relay,
                    ctx,
                    pass_state,
                ):
                    done.add(f"{FILM_INF_PREFIX}{pid}")

            wall_q, lift = 0.0, _HeatLift()
            if nid in self._wall_coupled_nodes:
                wall_q, lift = self._mixer_heat(wall_contributions, up_states)
                ctx.wall_Q_late[nid] = lift.Q * (1.0 - lift.taken)
            if wall_q != 0.0 or target_cols:
                acc_extra, acc_target = self._derived_state_kwargs.get(nid, (False, False))
                derived_kw: dict[str, Any] = {}
                if acc_extra and wall_q != 0.0:
                    derived_kw["extra_Q"] = wall_q
                if acc_target and target_cols:
                    derived_kw["target_Q"] = ctx.target_Q
                raw_derived: Any = node.compute_derived_state(up_states, **derived_kw)
            else:
                raw_derived = node.compute_derived_state(up_states)
            if isinstance(raw_derived, _DerivedStateReturn):
                nd = raw_derived.derived
                T, Y, mix_res = float(nd.Tt), nd.Y, raw_derived.mix_res
            else:
                if isinstance(node, (PlenumNode, MomentumChamberNode, CombustorNode)):
                    # These nodes' aggregates (inflows, throughput, a
                    # combustor's burned / unburned split) live in the
                    # returned NodeDerived since #1460 step 2c, no longer on
                    # the node: a bare (Tt, Y, mix) would drop them silently
                    # (a merge chamber would see no side streams, a combustor
                    # no unburned temperature), as #1471's review found for
                    # the wall heat.
                    raise TypeError(
                        f"Node '{nid}' ({type(node).__name__}): compute_derived_state() "
                        "returned a plain tuple; an override on a PlenumNode, "
                        "MomentumChamberNode or CombustorNode must return the base "
                        "method's result (super().compute_derived_state(...)), which "
                        "carries the node's inflows and aggregates."
                    )
                T_raw, Y, mix_res = raw_derived
                T = float(T_raw)
                nd = NodeDerived(Tt=T, Y=Y)
                if getattr(node, "has_theta", False):
                    # A custom theta node returning a plain tuple: its own
                    # _T_unburned / _T_burned attributes, the documented
                    # compatibility fallback (NetworkNode.has_theta).
                    nd.T_unburned = float(getattr(node, "_T_unburned", T))
                    nd.T_burned = float(getattr(node, "_T_burned", T))
                    nd.unburned_streams = list(getattr(node, "_unburned_streams", ()))
            if no_inflow:
                # A node whose flows all leave it carries no flow: continuous
                # with a vanishing last inflow. Nodes used to set 1 kg/s here,
                # a 4.3 kPa jump in a momentum chamber's dynamic head as its
                # feed reversed (#481). Its T/Y stay the nodes' fallback: a
                # continuous fallback (the sources it would be fed from,
                # weighted 1/|m|) was measured and REJECTED -- it doubled the
                # cold-start time of hot impingement arrays and failed one,
                # with no gain elsewhere.
                nd.total_m_dot = 0.0
                nd.inflows = []
                nd.upstream_m_dot_jac = {}
            if isinstance(node, MomentumChamberNode) and node.main_inlet is not None:
                net, jac = self._merge_throughflow(node, x)
                nd.outlet_reversed = net < 0.0
                nd.total_m_dot = abs(net)
                nd.upstream_m_dot_jac = {k: -v for k, v in jac.items()} if net < 0.0 else jac
            # No clamp: the node carries its T(h) as is. The gas is ideal down
            # to 0 K (the thermo's low tail); at or below it T is the mixer's
            # continuation on h's line, derivatives consistent with it: the
            # stream holds less enthalpy than at 0 K, no gas state, which the
            # post-solve check reports. A [200, 5000] K clamp here used to
            # flatten T (zero sensitivity), discard the energy, and flag a node
            # fed by a clamped one or not by the last bit.
            nd.Tt = T
            if not T > 0.0:
                ctx.T_no_gas.add(nid)
            # Keep C++ MixerResult local to _propagate_pass for _relay_mix
            # below; NodeDerived carries only pure-Python values so ctx stays
            # picklable (#1164).
            ctx.nodes[nid] = nd

            if record_boundary_arrivals and isinstance(node, PressureBoundary):
                for s_up, elem, _src, _coeffs in stream_info:
                    if elem is None or not hasattr(elem, "to_node") or not s_up.m_dot > 0.0:
                        continue
                    own = [wc.alone() for wc in wall_contributions if wc.element == elem.id]
                    arrive = _solver_tools.mixer_from_streams_and_jacobians(
                        [cb.MassStream(s_up.m_dot, s_up.Tt, s_up.Pt, s_up.Y)],
                        Q=self._mixer_heat(own, [s_up])[0],
                        fraction=0.0,
                    )
                    ctx.boundary_arrivals[(nid, elem.id)] = (
                        float(arrive.Tt_mix),
                        list(arrive.Y_mix),
                    )

            # A wall-heated duct into a node whose T is not its exit Tt (the
            # node mixes other streams or heat, or is a boundary): its own exit
            # state, from its stream and its own wall heat alone, through the
            # same mixer and relay as a node (#672). The duct reads it for its
            # Fanno-Rayleigh momentum.
            for s_up, elem, src_nid, coeffs in stream_info:
                if elem is None or nid not in getattr(elem, "_rayleigh_mix_ends", ()):
                    continue
                own = [wc.alone() for wc in wall_contributions if wc.element == elem.id]
                own_q, own_lift = self._mixer_heat(own, [s_up])
                exit_mix = _solver_tools.mixer_from_streams_and_jacobians(
                    [cb.MassStream(s_up.m_dot, s_up.Tt, s_up.Pt, s_up.Y)],
                    Q=own_q,
                    fraction=0.0,
                )
                ctx.rayleigh_exit[elem.id] = (nid, float(exit_mix.Tt_mix), src_nid)
                if with_relay:
                    key = f"{RAYLEIGH_EXIT_PREFIX}{elem.id}"
                    relay[key] = {}
                    self._relay_mix(
                        relay[key],
                        nid,
                        [(s_up, elem, src_nid, coeffs)],
                        exit_mix,
                        own,
                        own_lift,
                        x,
                        relay,
                        up,
                        ctx,
                        pass_state,
                    )

            if not with_relay:
                continue

            # Sensitivity Relay (Chain-Rule)
            if mix_res:
                self._relay_mix(
                    relay[nid],
                    nid,
                    stream_info,
                    mix_res,
                    wall_contributions,
                    lift,
                    x,
                    relay,
                    up,
                    ctx,
                    pass_state,
                )
                # The Tt_target heat unknown's own column (#792): dT_mix/dQ
                # from C++ (the heat per unit flow over cp, fading to 0 at no
                # flow). The composition does not move with Q: the mixer's
                # Y_mix is Q-free and a combustor shifts its products' T at
                # frozen composition.
                for _eb, i_q in target_cols:
                    pkg = relay[nid].setdefault(
                        i_q, {"T": 0.0, "Y": np.zeros(self._n_species), "Pt_mix": 0.0}
                    )
                    pkg["T"] += float(mix_res.dTt_mix_dQ)

            # 3. Add the node's own Pt to the relay
            i_Pt = self._name_to_index.get(f"{nid}.Pt")
            if i_Pt is not None:
                own = {"T": 0.0, "Y": np.zeros(self._n_species), "Pt": 0.0}
                relay[nid].setdefault(i_Pt, own)["Pt"] = 1.0

        return relay

    def _merge_throughflow(
        self, node: MomentumChamberNode, x: np.ndarray
    ) -> tuple[float, dict[str, float]]:
        """(flow on its way to a merge chamber's outlet, its partials by
        unknown): the side streams that flow in, and the main with its sign.

        The chamber's (P, Pt) is its outlet's state, so its dynamic head is
        this flow's, as in the impulse balance of the main face (#493). A
        reversed main takes part of what the side streams bring; the sum of the
        inflows, any other chamber's throughflow, held that part too, and the
        chamber's static fell below the pressure its outlet discharges to
        (#1559). What a reversed outlet brings is no part of it: with the main
        reversed too, it is that flow, negative. A side stream that leaves
        splits off without a loss to the rest. With everything running forward
        it is the sum of the inflows."""
        flows, jac = [], {}
        for elem in self.network.get_upstream_elements(node.id):
            indices = self._unknown_indices.get(elem.id, [])
            if not indices:
                continue
            flow = elem.flow_at_node(node.id, x, indices)
            if flow < 0.0 and elem.id != node.main_inlet:
                continue
            flows.append(flow)
            for col, coeff in elem.flow_jac_at_node(node.id, indices).items():
                name = self.unknown_names[col]
                jac[name] = jac.get(name, 0.0) + coeff
        return float(sum(flows)), jac  # sum(): rounds as the inflows' own sum does

    @staticmethod
    def _chamber_face(
        element: Any, node_out: Any, state_out: NetworkMixtureState
    ) -> dict[str, dict[str, float]] | None:
        """Hand ``state_out`` the face of a merge chamber the element meets.

        The chamber's (P, Pt) is its outlet state. The declared main inlet
        arrives at the face state the impulse balance gives (#471). A side
        stream meets the side static (``side_static``, #1545): gas at rest
        there (``MergeChamberSide``), or, for a hole or an orifice with a
        static drive of its own, that static in place of the chamber's P, which
        the state keeps for what reads the moving gas (``outlet_P``).

        Returns the face's Jacobian chain, {the name an element's row uses:
        its partials by unknown}, or None when it does not apply.
        """
        P_name, Pt_name = f"{element.to_node}.P", f"{element.to_node}.Pt"
        if is_side_stream(node_out, element):
            P, dP = node_out.side_static(state_out)
            if element.meets_chamber_side(node_out):
                state_out.P = state_out.Pt = P
                return {P_name: dP, Pt_name: dP}
            state_out.__dict__["_P_outlet"] = state_out.P
            state_out.P = P
            return {P_name: dP, f"{element.to_node}.P_outlet": {P_name: 1.0}}
        if getattr(node_out, "main_inlet", None) != element.id:
            return None
        if not node_out.has_side_streams(state_out):
            return None
        # The element's own signed flow into the chamber: a reversed main
        # keeps its face (#493).
        P, Pt, dP, dPt = node_out.main_face_state(state_out, m_main=float(state_out.m_dot))
        state_out.P, state_out.Pt = P, Pt
        return {P_name: dP, Pt_name: dPt}

    def _main_face_choked(self, nid: str, node: Any, x: np.ndarray, ctx: EvalContext) -> bool:
        """Is ``nid`` a merge chamber whose main face is at its choked bound,
        or, incompressible, without a pressure above zero?"""
        main = self.network.elements.get(getattr(node, "main_inlet", None) or "")
        if main is None:
            return False
        state = self._get_node_state(node, x, ctx)
        if not node.has_side_streams(state):
            return False
        indices = self._unknown_indices.get(main.id)
        m_main = float(main.flow_at_node(nid, x, indices)) if indices else float(state.m_dot)
        if node.regime == "incompressible":
            return not node.main_face_state(state, m_main=m_main)[0] > 0.0
        return bool(node.main_face_choked(state, m_main))

    def _stations_entered_past_sonic(self, x: np.ndarray, ctx: EvalContext) -> list[str]:
        """The crossflow stations a segment would have to enter faster than
        sound (#1650, ``stations_entered_past_sonic``)."""
        out: set[str] = set()
        for e in self.network.elements.values():
            if not isinstance(e, CrossflowSegmentElement) or e.regime == "incompressible":
                continue
            a, b = (
                self._get_node_state(self.network.nodes[n], x, ctx)
                for n in (e.from_node, e.to_node)
            )
            a.m_dot = b.m_dot = float(x[self._unknown_indices[e.id][0]])
            out.update(e.stations_entered_past_sonic(a, b, self._network_flows(e, x), ctx))
        return sorted(out)

    @staticmethod
    def _chain_chamber_face(elem_jac: dict, face: dict[str, dict[str, float]]) -> None:
        """Replace the element's partials in what it was handed of a merge
        chamber's face by the face's own chain (``_chamber_face``)."""
        for row in elem_jac.values():
            taken = [(row.pop(name, 0.0), chain) for name, chain in face.items()]
            for coeff, chain in taken:
                if coeff == 0.0:
                    continue
                for k, v in chain.items():
                    row[k] = row.get(k, 0.0) + coeff * v

    def _network_flows(self, obj: Any, x: np.ndarray) -> dict[str | tuple[str, str], float] | None:
        """Flows an element reads besides its own, or None if it reads none.

        Opt-in: an element that defines ``network_flow_inputs()`` -- a list of
        (element id, node id) pairs -- gets each element's flow at that node,
        taken from the unknown vector, as ``flows=`` on ``residuals``,
        ``htc_and_T`` and ``diagnostics``, by element id and by the pair: a
        tee read at two nodes has another flow at each (#1609). ImpingementPlateElement reads the
        crossflow approaching its row; ImpingementCrossflowElement reads the
        jets merging at its outlet (#465). Residual Jacobians name the
        neighbours' unknowns directly; an htc's neighbour sensitivity comes
        back as ``dh_dsources`` and is relayed by ``_relay_flow_inputs``.
        """
        inputs = getattr(obj, "network_flow_inputs", None)
        if inputs is None:
            return None
        flows: dict[str | tuple[str, str], float] = {}
        for eid, node_id in inputs():
            indices = self._unknown_indices.get(eid, [])
            if indices:
                m = float(self.network.elements[eid].flow_at_node(node_id, x, indices))
                flows[eid] = flows[eid, node_id] = m
        return flows

    def _node_inflows(self, nid: str, ctx: EvalContext) -> list[tuple[float, float, list[float]]]:
        """(m_dot, Tt, Y) of every stream INTO nid; see _node_inflow_streams."""
        return [(m, Tt, Y) for m, Tt, Y, _ in self._node_inflow_streams(nid, ctx)]

    def _delivering_elements(
        self,
        nid: str,
        reversed_ids: set[str],
        rev_jct: Mapping[str, Any],
    ) -> tuple[list[Any], list[Any], list[Any]]:
        """The elements that can deliver into nid by the sign of their flow
        (#481): (forward ones that end at it, reversed 2-port ones that start
        at it, junctions with a reversed port on it, which deliver by port)."""
        ups = self.network.get_upstream_elements(nid)
        downs = self.network.get_downstream_elements(nid)
        return (
            [e for e in ups if e.id not in reversed_ids and e.id not in rev_jct],
            [e for e in downs if e.id in reversed_ids],
            [e for e in ups + downs if e.id in rev_jct],
        )

    def _mixing_boundaries(
        self, reversed_ids: set[str], rev_jct: Mapping[str, Any]
    ) -> frozenset[str]:
        """The MassFlowBoundaries whose state at this evaluation is a mix of
        what flows into them (with their own supply), not their given Tt and
        Y: read ahead of the propagation order, they lag like any node, so
        every reader takes the same gas (#1263: a splitter's inlet handed one
        outlet its own 1100 K and its later readers the 445 K mix)."""
        return self._inline_injections | {
            nid
            for nid, node in self.network.nodes.items()
            if isinstance(node, MassFlowBoundary)
            and any(self._delivering_elements(nid, reversed_ids, rev_jct))
        }

    def _passes_flow_on(self, nid: str) -> bool:
        """Whether two or more elements meet at nid, so that what flows in
        through one can leave through another."""
        ups = self.network.get_upstream_elements(nid)
        downs = self.network.get_downstream_elements(nid)
        return len({e.id for e in (*ups, *downs)}) > 1

    def _is_sink(self, nid: str) -> bool:
        """A flow boundary with elements into it only: its m_dot counts out
        of the network, any other's into it."""
        return bool(
            self.network.get_upstream_elements(nid)
            and not self.network.get_downstream_elements(nid)
        )

    def _own_supply(self, nid: str, ctx: EvalContext | None) -> float:
        """The flow a MassFlowBoundary puts into the network [kg/s], negative
        where it withdraws: +m_dot, or -m_dot for a sink."""
        m = self._boundary_m_dot(self.network.nodes[nid], ctx)
        return -m if self._is_sink(nid) else m

    @staticmethod
    def _boundary_m_dot(node: Any, ctx: EvalContext | None) -> float:
        """A flow boundary's flow at the evaluation: a FuelBoundary's from the
        context (exp of its ln m_dot unknown at this x, #1460), any other its
        given m_dot."""
        if isinstance(node, FuelBoundary) and ctx is not None and node.id in ctx.fuel_m_dot:
            return float(ctx.fuel_m_dot[node.id])
        return float(getattr(node, "m_dot", 0.0))

    def _node_inflow_streams(
        self, nid: str, ctx: EvalContext
    ) -> list[tuple[float, float, list[float], str | None]]:
        """(m_dot, Tt, Y, source node) of every stream INTO nid, read from the
        record the propagation wrote as it mixed them (``ctx.arrivals``): by
        flow sign for 2-port elements, by port for a junction, a
        MassFlowBoundary's own injection included (source None), and a
        turbomachine's stream at its outlet stagnation Tt.

        It used to re-trace those rules from the network and x, a second copy
        that each new way of carrying flow broke: a compressor-fed
        combustor's oxidizer read at the compressor's inlet, 300 K against
        470 K (#1443), a merging tee's branch leg missed (#1436). A torn node
        is read as the pass mixed it, at its tear unknown, not at its derived
        Tt; at a root the two agree to the solve's tolerance.

        A 2-port element at exactly zero flow delivers no stream (it has no
        sign to deliver by), though the pass mixes it in at weight 0: a node
        it alone feeds lists none, as a node with no inflow does.

        ``ctx`` must hold a propagation at the x of interest: nothing is
        re-derived here. A pure source (no inflow) has no streams."""
        if not ctx.nodes:
            raise RuntimeError("node inflows read from an evaluation with no propagation")
        two = self._two_port_mdot_indices()
        return [
            (a.m, a.Tt, a.Y, a.src)
            for a in ctx.arrivals.get(nid, ())
            if not (a.m == 0.0 and a.elem is not None and a.elem.id in two)
        ]

    def _htc_mdot_sign(self, obj: Any, x: np.ndarray) -> float:
        """Sign that turns an htc's own-flow derivative into one in the
        signed unknown. Surface correlations take |m_dot| (the element hands
        them abs(m_dot)), so for a reversed element d/dm = -d/d|m| (#481);
        an element whose derivative is already signed says so with
        ``_htc_dmdot_is_signed``."""
        if getattr(obj, "_htc_dmdot_is_signed", False):
            return 1.0
        i = self._two_port_mdot_indices().get(getattr(obj, "id", None))
        return -1.0 if i is not None and x[i] < 0.0 else 1.0

    def _htc_flow_columns(
        self, obj_id: str, ctx: EvalContext, pass_state: _PassState | None = None
    ) -> list[tuple[int, float]]:
        """(unknown index, d(flow the htc reads)/d(unknown)) of a wall side.

        An element's htc reads its own flow, its first unknown. A node's reads
        its throughput, the sum of its inflows: its first unknown is its own
        P, which took the node's dh_dmdot until a walled combustor or chamber
        node showed a Jacobian off by its whole flow column.
        """
        if obj_id in self.network.nodes:
            nd = ctx.nodes.get(obj_id)
            if nd is None and pass_state is not None:
                nd = pass_state.prev_nodes.get(obj_id)
            jac = nd.upstream_m_dot_jac if nd is not None else {}
            return [
                (self._name_to_index[name], float(c))
                for name, c in jac.items()
                if name in self._name_to_index
            ]
        ind = self._unknown_indices.get(obj_id, [])
        return [(ind[0], 1.0)] if ind else []

    def _htc_and_T(
        self,
        obj: Any,
        state: NetworkMixtureState,
        x: np.ndarray,
        lagged: bool = True,
        *,
        ctx: EvalContext,
        pass_state: _PassState | None = None,
    ) -> Any:
        flows = self._network_flows(obj, x)
        temps = self._network_temperatures(
            obj, float(state.m_dot), flows, x, lagged, ctx=ctx, pass_state=pass_state
        )
        if flows is None:
            return obj.htc_and_T(state)
        if temps is None:
            return obj.htc_and_T(state, flows=flows)
        return obj.htc_and_T(state, flows=flows, temperatures=temps)

    def _network_temperatures(
        self,
        obj: Any,
        m_dot: float,
        flows: dict[str, float] | None,
        x: np.ndarray,
        lagged: bool = True,
        *,
        ctx: EvalContext,
        pass_state: _PassState | None = None,
    ) -> dict[str, float] | None:
        """Node temperatures an element's htc reads, or None if it reads none.

        Opt-in, like ``network_flow_inputs``: an element that defines
        ``network_temperature_inputs(m_dot, flows)`` -- the node ids it reads
        at its own flow and the ``network_flow_inputs`` ones -- gets each
        node's total temperature as ``temperatures=``. ImpingementPlateElement
        reads its bypass node's (#467). ``lagged`` reads a node not yet derived this
        pass from the previous one, as the wall reads do; the T_aw
        sensitivity comes back as ``dT_aw_dT_nodes``, relayed by
        ``_relay_reference_inputs``.
        """
        inputs = getattr(obj, "network_temperature_inputs", None)
        if inputs is None:
            return None
        out: dict[str, float] = {}
        for nid in inputs(m_dot, flows or {}):
            node = self.network.nodes[nid]
            if lagged:
                assert pass_state is not None
                st = self._get_node_state_with_prev(node, x, ctx, pass_state)
            else:
                st = self._get_node_state(node, x, ctx)
            out[nid] = float(st.Tt)
        return out

    def _film_discharges(self) -> dict[str, list[str]]:
        """{node: film providers discharging into it} for the walls' films
        whose node only mixes (a plenum or momentum chamber, #694, or a
        MassFlowBoundary, with its own supply as one of the streams, #1533). A
        combustor's or a pressure boundary's state is not its inflows mixed, so
        no undiluted gas is taken there: the film reads the side's own state. A
        provider whose sources discharge into different nodes (a liner with a
        gas node per station, #695) has none either."""
        out: dict[str, list[str]] = {}
        for wall in self.network.walls.values():
            if wall.film is None:
                continue
            to_node = film_discharge_node(self.network.film_provider(wall.film))
            node = self.network.nodes.get(to_node) if to_node is not None else None
            if isinstance(node, PlenumNode | MomentumChamberNode) or (
                isinstance(node, MassFlowBoundary) and not isinstance(node, FuelBoundary)
            ):
                pids = out.setdefault(to_node, [])
                if wall.film not in pids:
                    pids.append(wall.film)
        return out

    def _film_unmix(
        self,
        nid: str,
        pid: str,
        stream_info: list[tuple],
        wall_contributions: list[_WallHeat],
        x: np.ndarray,
        relay: dict,
        up: Any,
        with_relay: bool,
        ctx: EvalContext,
        pass_state: _PassState | None = None,
    ) -> bool:
        """Mix ``nid``'s inflows except provider ``pid``'s (every one of its
        sources) into the undiluted gas its film sees (#694), with the node's
        energy boundaries and the same mixer and relay as the node. The wall
        heat into the node is included (#1169): heat a walled duct gives up
        before the holes cools the gas that reaches them. ``wall_contributions``
        are the node's walls evaluated at this x (``_evaluate_walls_for_node``,
        which sets the wall boundary's Q this mix reads), so T_inf and its
        relay take that heat at the current x, not the previous pass's. So is
        a Tt_target boundary's solved heat (#1181): each boundary enters with
        the heat it applies (``heat``, its unknown's value at this x in target
        mode, set before this mix) and the relay takes that unknown's column,
        dT_inf/dQ of this mix. A fraction applies to these inflows' sensible
        enthalpy, as at the node. False (nothing stored) when the holes do
        not deliver into nid now or nothing else does."""
        own = {src.element_id for src in film_sources(self.network.film_provider(pid))}
        others = [st for st in stream_info if st[1] is None or st[1].id not in own]
        if len(others) == len(stream_info) or not others:
            return False
        if sum(float(st[0].m_dot) for st in others) <= 0.0:
            return False
        node = self.network.nodes[nid]
        ebs = getattr(node, "energy_boundaries", [])
        wall_q, lift = 0.0, _HeatLift()
        if nid in self._wall_coupled_nodes:
            wall_q, lift = self._mixer_heat(wall_contributions, [st for st, _, _, _ in others])
        mix = _solver_tools.mixer_from_streams_and_jacobians(
            [cb.MassStream(st.m_dot, st.Tt, st.Pt, st.Y) for st, _, _, _ in others],
            Q=_applied_heat(node, extra_Q=wall_q, target_Q=ctx.target_Q),
            fraction=sum(eb.fraction for eb in ebs),
        )
        key = f"{FILM_INF_PREFIX}{pid}"
        ctx.film_inf[key] = (float(mix.Tt_mix), list(mix.Y_mix))
        if with_relay:
            relay[key] = {}
            self._relay_mix(
                relay[key],
                nid,
                others,
                mix,
                wall_contributions,
                lift,
                x,
                relay,
                up,
                ctx,
                pass_state,
            )
            # The Tt_target heat unknown's column, as at the node (#792).
            for _eb, i_q in self._target_q_columns.get(nid, ()):
                pkg = relay[key].setdefault(
                    i_q, {"T": 0.0, "Y": np.zeros(self._n_species), "Pt_mix": 0.0}
                )
                pkg["T"] += float(mix.dTt_mix_dQ)
        return True

    def _film_inf(
        self,
        provider: Any,
        obj: Any,
        x: np.ndarray,
        lagged: bool,
        *,
        ctx: EvalContext,
        pass_state: _PassState | None = None,
    ) -> Any:
        """(T, Y) of the undiluted gas the film on ``obj`` sees, or None when
        ``obj`` is not fed by the node the holes discharge into (#694)."""
        to_node = film_discharge_node(provider)
        if to_node is None or self._flow_ends(obj, x)[0] != to_node:
            return None
        key = f"{FILM_INF_PREFIX}{provider.id}"
        if key in ctx.film_inf:
            return ctx.film_inf[key]
        if lagged and pass_state is not None and key in pass_state.prev_film_inf:
            pass_state.read_ahead(key, pass_state.lagged_films)
            return pass_state.prev_film_inf[key]
        return None

    def _film_on(
        self,
        wall: Any,
        obj: Any,
        bare: Any,
        gas: NetworkMixtureState,
        x: np.ndarray,
        lagged: bool,
        rise: float = 0.0,
        *,
        ctx: EvalContext,
        pass_state: _PassState | None = None,
    ) -> Any:
        """A wall side's surface result ``bare`` under the wall's film (#386), its
        ``gas`` warmer than at the inlet by ``rise``: so are the undiluted gas the film
        is defined against (#694) and its coolant.

        The film reads each source's flow and its supply node's temperature;
        ``lagged`` reads those nodes as the propagation does (a back-edge gives
        the previous pass's state).
        """
        provider = self.network.film_provider(wall.film)
        coolant = []
        for src in film_sources(provider):
            ind = self._unknown_indices.get(src.element_id, [])
            if not ind:
                return bare
            node = self.network.nodes[src.supply_node]
            if lagged:
                assert pass_state is not None
                c_state = self._get_node_state_with_prev(node, x, ctx, pass_state)
            else:
                c_state = self._get_node_state(node, x, ctx)
            coolant.append((c_state, float(x[ind[0]])))
        m_gas = _state_total_m_dot(obj, gas) if obj.id in self.network.nodes else float(gas.m_dot)
        undiluted = self._film_inf(provider, obj, x, lagged, ctx=ctx, pass_state=pass_state)
        return film_on_wall_side(
            provider, obj, bare, gas, coolant, m_gas, wall.film_start, wall.film_end,
            gas_inf=undiluted, rise=rise, fade=self._stream_fade(obj, gas),
        )  # fmt: skip

    def _relay_film(
        self, out: dict, wall: Any, ch: Any, factor: float, relay: dict, up: Any
    ) -> None:
        """Relay a filmed side's T_aw onto each source's flow and its supply
        node's temperature (#386, #695). ``factor`` is dT_node/dT_aw of that
        side."""
        d_ms = getattr(ch, "dT_aw_dfilm_mdot", None)
        if d_ms is None or factor == 0.0:
            return
        provider = self.network.film_provider(wall.film)
        n_species = self._n_species
        for src, d_m, d_T in zip(film_sources(provider), d_ms, ch.dT_aw_dT_coolant, strict=True):
            ind = self._unknown_indices.get(src.element_id, [])
            if ind and d_m != 0.0:
                nr = out.setdefault(ind[0], {"T": 0.0, "Y": np.zeros(n_species), "Pt": 0.0})
                nr["T"] += factor * d_m
            if src.supply_node in relay and d_T != 0.0:
                for idx, sens_up in up(src.supply_node).items():
                    nr = out.setdefault(idx, {"T": 0.0, "Y": np.zeros(n_species), "Pt": 0.0})
                    nr["T"] += factor * d_T * sens_up["T"]
        # The undiluted gas temperature (#694), through its own mix's relay.
        d_inf = float(getattr(ch, "dT_aw_dT_inf", 0.0))
        if d_inf != 0.0:
            for idx, sens_up in up(f"{FILM_INF_PREFIX}{provider.id}").items():
                nr = out.setdefault(idx, {"T": 0.0, "Y": np.zeros(n_species), "Pt": 0.0})
                nr["T"] += factor * d_inf * sens_up["T"]

    def _relay_film_h(
        self, out: dict, wall: Any, ch: Any, factor: float, relay: dict, up: Any
    ) -> None:
        """Relay a filmed side's film-side h (#962) onto each source's flow
        and its supply node's temperature, as _relay_film does its T_aw.
        ``factor`` is dT_node/dh of that side."""
        d_ms = getattr(ch, "dh_dfilm_mdot", None)
        if d_ms is None or factor == 0.0:
            return
        provider = self.network.film_provider(wall.film)
        n_species = self._n_species
        for src, d_m, d_T in zip(film_sources(provider), d_ms, ch.dh_dT_coolant, strict=True):
            ind = self._unknown_indices.get(src.element_id, [])
            if ind and d_m != 0.0:
                nr = out.setdefault(ind[0], {"T": 0.0, "Y": np.zeros(n_species), "Pt": 0.0})
                nr["T"] += factor * d_m
            if src.supply_node in relay and d_T != 0.0:
                for idx, sens_up in up(src.supply_node).items():
                    nr = out.setdefault(idx, {"T": 0.0, "Y": np.zeros(n_species), "Pt": 0.0})
                    nr["T"] += factor * d_T * sens_up["T"]

    def _relay_reference_inputs(
        self, out: dict, obj: Any, ch: Any, factor: float, relay: dict, up: Any
    ) -> None:
        """Relay a side's T_aw onto the neighbour flows (``dT_aw_dsources``)
        and node temperatures (``dT_aw_dT_nodes``) it reads (#467): an
        impingement row's reference temperature moves with its bypass share
        and the bypass temperature. ``factor`` is dT_node/dT_aw of that side.
        """
        if factor == 0.0:
            return
        n_species = self._n_species
        d_src = getattr(ch, "dT_aw_dsources", None)
        inputs = getattr(obj, "network_flow_inputs", None)
        if d_src and inputs is not None:
            for eid, node_id in inputs():
                indices = self._unknown_indices.get(eid, [])
                if not indices or eid not in d_src:
                    continue
                elem = self.network.elements[eid]
                for col, coeff in elem.flow_jac_at_node(node_id, indices).items():
                    nr = out.setdefault(col, {"T": 0.0, "Y": np.zeros(n_species), "Pt": 0.0})
                    nr["T"] += factor * d_src[eid] * coeff
        for nid, d_T in (getattr(ch, "dT_aw_dT_nodes", None) or {}).items():
            if nid not in relay or d_T == 0.0:
                continue
            for idx, sens_up in up(nid).items():
                nr = out.setdefault(idx, {"T": 0.0, "Y": np.zeros(n_species), "Pt": 0.0})
                nr["T"] += factor * d_T * sens_up["T"]

    def _relay_flow_inputs(self, node_relay: dict, obj: Any, ch: Any, dT_dh: float) -> None:
        """Relay ``dh_dsources`` onto the neighbours' flow unknowns.

        The wall's own-flow path carries ``dh_dmdot`` to the element's first
        unknown only; an htc that reads a neighbour's flow would otherwise
        lose that column of the Jacobian.
        """
        dh_ds = getattr(ch, "dh_dsources", None)
        inputs = getattr(obj, "network_flow_inputs", None)
        if not dh_ds or inputs is None:
            return
        for eid, node_id in inputs():
            indices = self._unknown_indices.get(eid, [])
            if not indices or eid not in dh_ds:
                continue
            elem = self.network.elements[eid]
            for col, coeff in elem.flow_jac_at_node(node_id, indices).items():
                nr = node_relay.setdefault(
                    col, {"T": 0.0, "Y": np.zeros(self._n_species), "Pt": 0.0}
                )
                nr["T"] += dT_dh * dh_ds[eid] * coeff

    def _get_node_state_with_prev(
        self,
        node: NetworkNode,
        x: np.ndarray,
        ctx: EvalContext,
        pass_state: _PassState,
    ) -> NetworkMixtureState:
        """The node's state, its T/Y from the PREVIOUS pass if this pass has
        not derived it yet (a back-edge: a wall or stream read ahead of the
        propagation order). Such a read is flagged, and _propagate_states
        repeats the pass until the lagged states settle, so the residual is a
        function of x alone (#481). Pressures come from x with the same
        floors as ``_get_node_state``.
        """
        state = self._get_node_state(node, x, ctx)
        i_tear = pass_state.tears.get(node.id)
        if node.id in ctx.nodes and i_tear is not None:
            # A tear's readers all take its unknown, those after it in the
            # order too (#1532): the order follows the signs of the flows, and
            # an unrelated element's reversal changed what a node read, 412 K
            # for 519 K at one point. The tear's own row holds the two equal.
            state.Tt = self._tear_Tt(node.id, x, i_tear, ctx)
            return state
        if (node.id in ctx.nodes and node.id not in pass_state.held) or (
            node.is_flow_boundary and node.id not in pass_state.mixing
        ):
            # A boundary nothing flows into, and a PressureBoundary always,
            # is at its own state. A MassFlowBoundary that something flows
            # into is at the mix (#1496, #1263), so read ahead it lags like
            # any node: before, its set Tt stood in, and a loop through it
            # that a reversal creates never iterated (energy 0.25 to 0.97
            # relative).
            if (
                node.id in pass_state.lagged_nodes
                and node.id in self._wall_coupled_nodes
                and not is_gas_Tt(state.Tt)
            ):
                # Out of the gases after a pass that read it ahead of itself: not
                # settled (LaggedLoop.overshot), and no gas. The readers
                # after it take what those before it read (#1649): in a loop
                # that does settle below 0 K the two are the same.
                read = pass_state.prev_nodes.get(node.id)
                state.Tt = FALLBACK_TT if read is None else float(read.Tt)
            return state
        pass_state.read_ahead(node.id, pass_state.lagged_nodes)
        prev = pass_state.prev_nodes.get(node.id)
        if prev is not None:
            state.Tt = float(prev.Tt)
            state.Y = prev.Y
            state._derived = prev  # type: ignore[attr-defined]
        if i_tear is not None:
            # A recirculation tear (#1451): its Tt is the unknown, not the
            # previous pass's; only its composition still lags.
            state.Tt = self._tear_Tt(node.id, x, i_tear, ctx)
        return state

    @staticmethod
    def _name_source(state: NetworkMixtureState, src: str, pass_state: _PassState) -> None:
        """Name a stream's source on it, and what its Tt is a function of: the
        readers that keep the stream key their derivatives by these."""
        state._src_node = src  # type: ignore[attr-defined]
        if src in pass_state.tears:
            state._src_Tt = f"{src}{TEAR_SUFFIX}"  # type: ignore[attr-defined]

    @staticmethod
    def _tear_Tt(nid: str, x: np.ndarray, i_tear: int, ctx: EvalContext) -> float:
        """A tear's Tt unknown. A trial point with it at or below 0 K (or not
        finite) is not a gas state: a trust-region step through a near-singular
        dead end put it at -5.5e7 K and the kernels failed deep inside. Refused
        here, by name, as a pressure below the floor is."""
        Tt = float(x[i_tear])
        if not Tt > 0.0 or not math.isfinite(Tt):
            ctx.eval_where = f"node '{nid}' tear"
            raise ValueError(
                f"node '{nid}': its recirculation temperature unknown "
                f"{nid}{TEAR_SUFFIX} = {Tt:.6g} K is not a gas state (#1451)"
            )
        return Tt

    def _report_moving_nodes(
        self, x: np.ndarray, sol: dict[str, Any], ctx: EvalContext
    ) -> dict[str, tuple[float, float]]:
        """Static T of the nodes that hold Pt = P while their gas moves (#782
        audit): a crossflow station (the segment's mean-flow state, as its
        half-drops form it) and a combustor with an area. Kept for
        ``_report_state``; returns the stations' (Pt, Mach). Reporting only."""
        report_T: dict[str, float] = {}
        station_pt: dict[str, tuple[float, float]] = {}
        for nid, node in self.network.nodes.items():
            # The station the chain registered on the node (_CrossflowStation),
            # a closed-end station (row 1 of an impingement gap) included.
            station = getattr(node, "_crossflow_station", None)
            if station is None:
                continue
            flows = {
                sid: float(sol.get(f"{sid}.m_dot", 0.0))
                for sid in station.segment_ids
                if sid is not None
            }
            try:
                r = station.moving_state(self._get_node_state(node, x, ctx), flows)
            except (ValueError, RuntimeError):
                r = None
            if r is not None:
                report_T[nid] = r.T
                station_pt[nid] = (r.Pt, r.mach)
        for nid, node in self.network.nodes.items():
            static_T = getattr(node, "static_T", None)
            if static_T is None or nid in report_T:
                continue
            with contextlib.suppress(ValueError, RuntimeError):
                report_T[nid] = float(static_T(self._get_node_state(node, x, ctx)))
        ctx.report_T = report_T
        return station_pt

    def _verify_consistent(
        self, element: Any, sol: dict[str, float], x: np.ndarray, root_ctx: list[EvalContext]
    ) -> bool:
        """``element.verify_solution_consistent(sol)`` at the root ``x``. An
        ideal tee's energy check is volumetric, with its ports' static
        densities at that root (#588), so it is handed the ports' states
        there; an override without ``port_states`` gets the solution only.
        Before #1460 the tee read the densities of the last point evaluated,
        which need not be the root. ``root_ctx`` holds the one propagation at
        ``x`` the tees share, built on first use."""
        if isinstance(element, IdealMomentumTeeElement):
            params = inspect.signature(element.verify_solution_consistent).parameters
            if "port_states" in params or any(
                q.kind is inspect.Parameter.VAR_KEYWORD for q in params.values()
            ):
                if not root_ctx:
                    root_ctx.append(EvalContext())
                    self._propagate_states(x, with_relay=False, ctx=root_ctx[0])
                ctx = root_ctx[0]
                nodes = self.network.nodes
                port_states = [self._get_node_state(nodes[p], x, ctx) for p in element.port_nodes]
                return bool(element.verify_solution_consistent(sol, port_states=port_states))
        return bool(element.verify_solution_consistent(sol))

    def _report_state(
        self, node: NetworkNode, x: np.ndarray, ctx: EvalContext
    ) -> NetworkMixtureState:
        """``_get_node_state`` with the reported static T of a moving node
        that holds Pt = P (``_report_moving_nodes``), and the reported static
        P of a choked-bounded junction (#788, ``_choked_bounded_junction``).
        For diagnostics only: no residual reads either."""
        state = self._get_node_state(node, x, ctx)
        bounded = ctx.choked_bounded.get(node.id)
        if bounded is not None:
            state.P = float(bounded["P"])
            state.__dict__["_choked_bounded"] = bounded
        T_s = ctx.report_T.get(node.id)
        if T_s is not None:
            state.__dict__["_T_static"] = T_s
        return state

    def _choked_bounded_junction(
        self, nid: str, x: np.ndarray, ctx: EvalContext
    ) -> tuple[dict[str, float] | None, str]:
        """(report, "") when momentum chamber ``nid``, at a root past its
        sonic limit, is a CHOKED-BOUNDED junction (#788); (None, why not)
        otherwise.

        The chamber's Pt is below the sonic Pt* of its mass flux at its area:
        no state of that area carries the flow at that Pt. It is the
        under-expanded exit of a choked duct when
          * exactly one element discharges into it, a plain compressible
            channel (the Fanno flow), choked (``choked_discharge_into``), of
            no larger area than the chamber: its sonic exit has Pt* at least
            the chamber's, and the jet loses the excess as it expands, as at
            a pressure boundary taking a choked duct ("choked bounded",
            #636); and
          * no row but the chamber's own reads its static pressure (its
            Jacobian column): the static P is then the closure's alone, the
            network's other rows are those of a plenum in its place, and the
            root is the plenum's.
        Mass and Tt pass the chamber unchanged; the loss Pt* - Pt sits in the
        channel's control volume (sigma = m R ln(Pt_in / Pt) > 0).

        The report states the chamber as the plenum its root is: P = Pt,
        the gas at rest, with the sonic state of its flux (P*, Pt*) and the
        expansion loss Pt* - Pt beside it. The channel reports its own
        choked exit (mach_out 1).
        """
        node = self.network.nodes[nid]
        two = self._two_port_mdot_indices()
        feeds = []
        for e in self.network.get_upstream_elements(nid) + self.network.get_downstream_elements(
            nid
        ):
            idx = two.get(e.id)
            if idx is None:
                return None, f"'{e.id}' ({type(e).__name__}) is not a two-port element"
            m = float(x[idx])
            if (e.to_node == nid and m > 0.0) or (e.from_node == nid and m < 0.0):
                feeds.append(e)
        if len(feeds) != 1:
            return None, f"{len(feeds)} elements discharge into it, not one choked channel"
        feed = feeds[0]
        if not isinstance(feed, ChannelElement):
            return None, f"'{feed.id}' ({type(feed).__name__}) feeds it, not a choked channel"
        st_in = self._get_node_state(self.network.nodes[feed.from_node], x, ctx)
        st_out = self._get_node_state(self.network.nodes[feed.to_node], x, ctx)
        st_in.m_dot = st_out.m_dot = float(x[two[feed.id]])
        why = feed.choked_discharge_into(nid, st_in, st_out, eval_ctx=ctx)
        if why:
            return None, why
        if not float(feed.area or 0.0) <= node.area * (1.0 + 1e-9):
            return None, (
                f"'{feed.id}' ({float(feed.area or 0.0):.4g} m^2) is wider than the "
                f"chamber ({node.area:.4g} m^2), which would choke first"
            )
        _, J = self._residuals_and_jacobian(x)
        col = self.unknown_names.index(f"{nid}.P")
        column = J.tocsc()[:, col] if sp.issparse(J) else sp.csc_matrix(np.asarray(J)[:, [col]])
        own = set(self._unknown_indices.get(nid, []))
        readers = sorted(
            {self.unknown_names[i] for i, v in zip(column.indices, column.data, strict=True) if v}
            - {self.unknown_names[i] for i in own}
        )
        if readers:
            return None, f"row(s) {readers} read its static pressure"
        state = self._get_node_state(node, x, ctx)
        c = node._closure(state)
        if not c.bounded or not c.Pt_sonic > 0.0 or not state.Pt > 0.0:
            return None, "no sonic state at its flux"
        return {
            "P": float(state.Pt),
            "P_sonic": float(c.P_sonic),
            "Pt_sonic": float(c.Pt_sonic),
        }, ""

    def _refuse_below_p_floor(self, node_id: str, P: float, ctx: EvalContext) -> None:
        """Refuse a node pressure below the kernels' floor (#1427).

        The static pressure is the iterate's own. A 1 kPa floor in
        ``_get_node_state`` (#154, against NaN near P = 0) made every node
        below it read 1 kPa while the Jacobian saw the unknown: two orifices
        in series failed for any outlet below 500 Pa. The kernels floor their
        own inputs at ``thermo::P_FLOOR`` (1 Pa) and answer for it below, so
        a state under it is refused rather than converged on (with the
        compressible kernels answering for 1 Pa, two orifices at a 0.5 Pa
        outlet "converged" with no flow; removing those floors is #1431). A
        P at or below zero falls under the same refusal: the kernels do not
        all refuse it (the #788 junction net probed at -6e7 Pa evaluated to
        finite residuals and stalled). In a solve the refusal is a rejected
        probe, so the trust region shrinks; at the start it ends the attempt
        with outcome ERROR, naming the node.
        """
        if not P >= cb.P_FLOOR:
            where = f"node '{node_id}'"
            ctx.eval_where = where
            exc = ValueError(
                f"node {node_id!r}: pressure {P:.6g} Pa is below the kernels' floor "
                f"P_FLOOR = {cb.P_FLOOR:g} Pa (#1431)"
            )
            self._tag_eval_where(exc, where)
            raise exc

    def _refuse_vanishing_fuel(
        self,
        fnode: "FuelBoundary",
        ln_m: float,
        x: np.ndarray,
        ctx: EvalContext,
    ) -> None:
        """Refuse a probe whose fuel flow is outside ``_FUEL_FLOW_FLOOR_REL``
        of its combustor's throughput (either way), or whose ln(m_dot) is not
        finite (#1115).

        The unknown is ln(m_dot), so the fuel row's column is m dTt/dm and
        vanishes with the flow: at 1e-75 kg/s the step along it is unbounded,
        and hybr's next probes went to ln(m_dot) = 1e3 (overflow) and then to
        NaN. No controller root lies out there (see the constant), so such a
        probe is refused like any other unphysical one and the trust region
        shrinks. With no flow counted at the combustor (a zero-flow seed)
        there is no reference and nothing is refused but a non-finite value.
        """
        where = f"node '{fnode.id}'"
        if not math.isfinite(ln_m):
            ctx.eval_where = where
            exc = ValueError(f"FuelBoundary {fnode.id!r}: ln(m_dot) = {ln_m} (#1115)")
            self._tag_eval_where(exc, where)
            raise exc
        # The flows of the combustor's own mass row (a tee's by its port).
        through = 0.0
        cid = fnode.combustor
        for e in (
            *self.network.get_upstream_elements(cid),
            *self.network.get_downstream_elements(cid),
        ):
            indices = self._unknown_indices.get(e.id)
            if indices:
                through += abs(float(e.flow_at_node(cid, x, indices)))
        if through > 0.0 and ln_m < math.log(_FUEL_FLOW_FLOOR_REL * through):
            ctx.eval_where = where
            exc = ValueError(
                f"FuelBoundary {fnode.id!r}: fuel flow exp({ln_m:.6g}) kg/s is below "
                f"{_FUEL_FLOW_FLOOR_REL:g} of its combustor's throughput {through:.6g} kg/s (#1115)"
            )
            self._tag_eval_where(exc, where)
            raise exc
        if through > 0.0 and ln_m > math.log(through / _FUEL_FLOW_FLOOR_REL):
            ctx.eval_where = where
            exc = ValueError(
                f"FuelBoundary {fnode.id!r}: fuel flow exp({ln_m:.6g}) kg/s is above "
                f"1/{_FUEL_FLOW_FLOOR_REL:g} times its combustor's throughput {through:.6g} kg/s "
                "(#1115)"
            )
            self._tag_eval_where(exc, where)
            raise exc

    def _get_node_state(
        self, node: NetworkNode, x: np.ndarray, ctx: EvalContext
    ) -> NetworkMixtureState:
        """Constructs a NetworkMixtureState for a given node based on the current solver vector x."""
        default_Y = self._default_Y

        # Determine boundaries
        if isinstance(node, PressureBoundary):
            guess = getattr(node, "initial_guess", {})
            P_tot = guess.get(f"{node.id}.Pt", getattr(node, "Pt", 101325.0))
            P_stat = guess.get(f"{node.id}.P", P_tot)
            T_tot = guess.get(f"{node.id}.Tt", getattr(node, "Tt", 300.0))
            Y = getattr(node, "Y", None)
            if Y is None:
                Y = default_Y
            self._refuse_below_p_floor(node.id, float(P_stat), ctx=ctx)
            self._refuse_below_p_floor(node.id, float(P_tot), ctx=ctx)
            return NetworkMixtureState(P=float(P_stat), Pt=float(P_tot), Tt=float(T_tot), Y=Y)

        if isinstance(node, MassFlowBoundary):
            guess = getattr(node, "initial_guess", {})
            m = getattr(node, "m_dot", 0.0)
            T_tot = guess.get(f"{node.id}.Tt", getattr(node, "Tt", 300.0))
            Y = getattr(node, "Y", None)

            # If this boundary has upstream connections (sink), use derived mixed state
            derived = ctx.nodes.get(node.id)
            if derived is not None:
                T_tot = derived.Tt
                Y = derived.Y

            if Y is None:
                Y = default_Y

            p_val = guess.get(f"{node.id}.P", 101325.0)
            ptot_val = guess.get(f"{node.id}.Pt", 101325.0)

            indices = self._unknown_indices.get(node.id, [])
            unknowns = node.unknowns()
            for i, unk in zip(indices, unknowns, strict=False):
                if unk.endswith(".P"):
                    p_val = x[i]
                elif unk.endswith(".Pt"):
                    ptot_val = x[i]

            # Between zero and the kernels' floor a flow sink's pressure is
            # refused like any node's (#1427): an orifice into it is
            # evaluated at 1 Pa there, and a 1.2 Pa inlet "converged" with
            # the sink at 0.68 Pa, its orifice passing 1.84 times the imposed
            # flow, where the root lies wholly above 1 Pa. At or below zero
            # it is let through to the root, which ``__P_nonpositive__``
            # demotes with its own diagnosis (#810).
            if 0.0 < float(p_val) < cb.P_FLOOR:
                self._refuse_below_p_floor(node.id, float(p_val), ctx=ctx)

            st_mfb = NetworkMixtureState(
                P=float(p_val), Pt=float(ptot_val), Tt=float(T_tot), m_dot=float(m), Y=Y
            )
            if derived is not None:
                st_mfb._derived = derived  # type: ignore[attr-defined]
            return st_mfb

        # For interior nodes, unpack from x
        indices = self._unknown_indices.get(node.id, [])
        unknowns = node.unknowns()

        # Default state
        state_dict = {
            "P": 101325.0,
            "Pt": 101325.0,
            "Tt": FALLBACK_TT,
            "m_dot": 0.0,
            "Y": default_Y,
        }

        # Override with derived state if available
        derived = ctx.nodes.get(node.id)
        if derived is not None:
            state_dict["Tt"] = derived.Tt
            state_dict["Y"] = derived.Y

        extra: dict[str, float] = {}
        for i, unk in zip(indices, unknowns, strict=False):
            var_name = unk.split(".")[-1]
            if var_name in state_dict:
                state_dict[var_name] = x[i]
            elif var_name == "P_side":
                extra[var_name] = float(x[i])
            elif var_name.startswith("Y[") and var_name.endswith("]"):
                idx_str = var_name[2:-1]
                idx = int(idx_str)
                # default_Y is shared, so we must copy it if we intend to mutate it.
                if state_dict["Y"] is default_Y:
                    state_dict["Y"] = list(default_Y)
                state_dict["Y"][idx] = x[i]

        # P1-4: Clamp fractions to [0, 1] before creating state to avoid NaNs in thermo conversion
        Y_raw = state_dict["Y"]
        Y_safe = [max(0.0, min(1.0, float(yi))) for yi in Y_raw]
        y_sum = sum(Y_safe)
        if y_sum > 0:
            Y_safe = [yi / y_sum for yi in Y_safe]

        P = float(state_dict["P"])
        self._refuse_below_p_floor(node.id, P, ctx=ctx)
        st_node = NetworkMixtureState(
            P=P,
            Pt=float(state_dict["Pt"]),
            Tt=float(state_dict["Tt"]),
            m_dot=float(state_dict["m_dot"]),
            Y=Y_safe,
            incompressible=getattr(node, "regime", None) == "incompressible",
        )
        if derived is not None:
            st_node._derived = derived  # type: ignore[attr-defined]
        if "P_side" in extra:
            st_node.P_side = extra["P_side"]  # type: ignore[attr-defined]
        return st_node

    def element_rows(self, result: Mapping[str, Any]) -> dict[str, list[ElementRow]]:
        """Every element's equations at a solution of this solver, with their
        exact slopes by the quantities they read (#1696).

        ``result``: what ``solve`` returned. For small changes of the solution
        ``sum(slope * change) = 0`` in each row: an element's answer to slow
        changes, with nothing of the network around it."""
        unknowns = result.get("__unknown_names__")
        if unknowns is None or list(unknowns) != list(self.unknown_names):
            raise ValueError("element_rows: not a result of this solver's network")
        x = np.array(result["__x_solution__"], dtype=float)
        collect: dict[str, tuple[int, Any]] = {}
        res, _ = self._residuals_and_jacobian(x, collect=collect)
        out: dict[str, list[ElementRow]] = {}
        for eid, (start, jac) in collect.items():
            element = self.network.elements[eid]
            ends = {eid, *element.all_source_nodes(), *element.all_sink_nodes()}
            out[eid] = []
            for k, kind in enumerate(declared_row_kinds(element)):
                slopes = {n: float(d) for n, d in jac.get(k, {}).items() if d != 0.0}
                out[eid].append(
                    ElementRow(
                        kind,
                        float(res[start + k]),
                        slopes,
                        tuple(n for n in slopes if n.rsplit(".", 1)[0] not in ends),
                    )
                )
        return out

    def _residuals_and_jacobian(
        self,
        x: np.ndarray,
        *,
        compute_jacobian: bool = True,
        collect: dict[str, tuple[int, Any]] | None = None,
    ) -> tuple[np.ndarray, Any]:
        """
        Evaluates the global residual vector and its sparse Jacobian.

        LAZY JACOBIAN (#489): the evaluation collects every element's and
        node's derivative dicts (they come with the residuals anyway); only
        the sparse ASSEMBLY -- name lookup, relay chaining, coo->csr -- is
        deferred. With compute_jacobian=False it is kept for the point just
        evaluated, and _jacobian_at_last(x) assembles it if the root finder
        then asks for J at that same point, so asking costs no second
        evaluation.

        ``collect``: filled with each element's first row and its slopes, by
        the names of node states and unknowns (``element_rows``).
        """
        # Pure Pressure-Flow: Propagate states forward first. The relay
        # (state sensitivities) only for an immediate assembly; a deferred one
        # rebuilds it at the same x if J is asked for.
        ctx = EvalContext(plain_loss_turn=self._plain_loss_turn)
        res: list[float] = []
        # (first row, {eq_idx: {unknown: d}}, chains "Pt" relays, owner label)
        terms: list[tuple[int, dict, bool, str]] = []
        # (row, element, node id, unknown indices, sign) for the mass rows
        mass_terms: list[tuple[int, Any, str, list[int], float]] = []
        # (row, column, coefficient) for a FuelBoundary's own m_dot unknown (#892)
        fuel_terms: list[tuple[int, int, float]] = []
        # terms index -> the face's chain for an element meeting a merge
        # chamber's main face or side: its Jacobian is chained onto the face in
        # assemble(), once, after the composition directions are set -- not
        # here, where reading it would resolve a LazyJacobian without them.
        chamber_faces: dict[int, dict[str, dict[str, float]]] = {}

        try:
            relay = self._propagate_states(x, with_relay=compute_jacobian, ctx=ctx)

            # 1. Node Residuals
            for node_id, node in self.network.nodes.items():
                ctx.eval_where = f"node '{node_id}'"
                if isinstance(node, PressureBoundary):
                    continue

                start_res_idx = len(res)

                # Node thermodynamic/stagnation constraints
                state = self._get_node_state(node, x, ctx)
                if isinstance(node, FuelBoundary):
                    # The combustor's derived Tt, for the fuel controller's row
                    # (#892), and the fuel's flow at this x, on the evaluation's
                    # state, not the node (#1460).
                    state._target_Tt = float(  # type: ignore[attr-defined]
                        self._get_node_state(self.network.nodes[node.combustor], x, ctx).Tt
                    )
                    state.m_dot = self._boundary_m_dot(node, ctx)
                node_res, node_jac = node.residuals(state)
                res.extend(node_res)
                terms.append((start_res_idx, node_jac, False, ctx.eval_where))

                # Mass Conservation: Sum(m_dot_in) - Sum(m_dot_out) = 0
                #
                # Skip for port-MCNs of a MultiPortChamberBase: the junction's
                # sum-mdot residual replaces the per-port mass row. Without this
                # skip the row degenerates to 0=0 (both the channel and the junction
                # report the same flow at the node with opposite signs, producing a
                # zero row in the Jacobian).
                if getattr(node, "_is_junction_port", False):
                    continue
                mass_res_idx = len(res)
                upstream_elems = self.network.get_upstream_elements(node_id)
                downstream_elems = self.network.get_downstream_elements(node_id)

                m_dot_in = 0.0
                m_dot_out = 0.0

                if isinstance(node, MassFlowBoundary):
                    # If connected as a sink (has upstream, no downstream), subtract from balance.
                    # Otherwise (source or injection) add to balance.
                    sink = self._is_sink(node_id)
                    if sink:
                        m_dot_out += self._boundary_m_dot(node, ctx)
                    else:
                        m_dot_in += self._boundary_m_dot(node, ctx)
                    if isinstance(node, FuelBoundary):
                        # d(m_dot)/d(ln m_dot) = m_dot
                        fuel_terms.append(
                            (
                                mass_res_idx,
                                self._name_to_index[node.m_dot_unknown],
                                (-1.0 if sink else 1.0) * self._boundary_m_dot(node, ctx),
                            )
                        )

                for elem in upstream_elems:
                    indices = self._unknown_indices.get(elem.id)
                    if indices:
                        m_dot_in += elem.flow_at_node(node_id, x, indices)
                        mass_terms.append((mass_res_idx, elem, node_id, indices, 1.0))
                    else:
                        from_node = self.network.nodes[elem.from_node]
                        m_dot_in += self._boundary_m_dot(from_node, ctx)
                        if isinstance(from_node, FuelBoundary):
                            fuel_terms.append(
                                (
                                    mass_res_idx,
                                    self._name_to_index[from_node.m_dot_unknown],
                                    self._boundary_m_dot(from_node, ctx),
                                )
                            )

                for elem in downstream_elems:
                    indices = self._unknown_indices.get(elem.id)
                    if indices:
                        m_dot_out += elem.flow_at_node(node_id, x, indices)
                        mass_terms.append((mass_res_idx, elem, node_id, indices, -1.0))
                    else:
                        to_node = self.network.nodes[elem.to_node]
                        m_dot_out += getattr(to_node, "m_dot", 0.0)

                res.append(m_dot_in - m_dot_out)

            # 2. Element Residuals
            from .components import MultiPortChamberBase, TeeJunctionElement

            for elem_id, element in self.network.elements.items():
                ctx.eval_where = f"element '{elem_id}'"
                start_res_idx = len(res)

                m_indices = self._unknown_indices.get(elem_id)

                if isinstance(element, TeeJunctionElement):
                    nodes = self.network.nodes
                    state_com = self._get_node_state(nodes[element.common_node], x, ctx)
                    state_straight = self._get_node_state(nodes[element.straight_node], x, ctx)
                    state_branch = self._get_node_state(nodes[element.branch_node], x, ctx)
                    if m_indices:
                        state_com.m_dot = float(x[m_indices[0]])
                        state_branch.m_dot = float(x[m_indices[1]])
                        state_straight.m_dot = float(x[m_indices[0]]) - float(x[m_indices[1]])
                    elem_res, elem_jac = element.residuals(state_com, state_straight, state_branch)
                elif isinstance(element, MultiPortChamberBase):
                    # N-port momentum-CV junction: one P_jct unknown plus N+1 residuals.
                    # Port mdots are sourced from each connecting element's m_dot
                    # unknown, sign-mapped to junction convention (positive = out).
                    nodes = self.network.nodes
                    port_states = [
                        self._get_node_state(nodes[pid], x, ctx) for pid in element.port_nodes
                    ]
                    P_jct_val = float(x[m_indices[0]]) if m_indices else 0.0
                    port_mdots: list[float] = []
                    for i, outer_id in enumerate(element._port_element_ids):
                        outer_indices = self._unknown_indices.get(outer_id, [])
                        outer_mdot = float(x[outer_indices[0]]) if outer_indices else 0.0
                        port_mdots.append(element._port_signs[i] * outer_mdot)
                    elem_res, elem_jac = element.residuals(port_states, P_jct_val, port_mdots)
                else:
                    node_in = self.network.nodes[element.from_node]
                    node_out = self.network.nodes[element.to_node]

                    state_in = self._get_node_state(node_in, x, ctx)
                    state_out = self._get_node_state(node_out, x, ctx)

                    # Unpack element-specific unknowns (like m_dot) into the state
                    if m_indices:
                        state_in.m_dot = x[m_indices[0]]
                        state_out.m_dot = x[m_indices[0]]

                    face = self._chamber_face(element, node_out, state_out)

                    flows = self._network_flows(element, x)
                    res_kw: dict[str, Any] = {}
                    if flows is not None:
                        res_kw["flows"] = flows
                    if elem_id in self._elem_residuals_eval_ctx:
                        res_kw["eval_ctx"] = ctx
                    elem_res, elem_jac = element.residuals(state_in, state_out, **res_kw)
                    if face is not None:
                        chamber_faces[len(terms)] = face
                res.extend(elem_res)
                terms.append((start_res_idx, elem_jac, True, ctx.eval_where))

            # 3. Recirculation tears (#1451): each tear's Tt unknown equals the
            # Tt the pass derived at its node from its inflows.
            for nid, i_tear in self._tear_index.items():
                ctx.eval_where = f"node '{nid}' tear"
                start_res_idx = len(res)
                res.append(float(x[i_tear]) - float(ctx.nodes[nid].Tt))
                terms.append(
                    (
                        start_res_idx,
                        {0: {f"{nid}{TEAR_SUFFIX}": 1.0, f"{nid}.Tt": -1.0}},
                        False,
                        ctx.eval_where,
                    )
                )
        except BaseException as exc:
            self._tag_eval_where(exc, ctx.eval_where)
            raise

        n_res = len(res)

        def assemble() -> Any:
            nonlocal relay
            if not compute_jacobian:
                # Same x, same states: only the sensitivities are new.
                relay_ctx = EvalContext()
                try:
                    relay = self._propagate_states(x, ctx=relay_ctx)
                except BaseException as exc:
                    self._tag_eval_where(exc, relay_ctx.eval_where)
                    raise
            rows: list[int] = []
            cols: list[int] = []
            data: list[float] = []
            name_to_index = self._name_to_index
            for t_idx, (start, jac_dict, chain_pt, where) in enumerate(terms):
                try:
                    chamber_face = chamber_faces.pop(t_idx, None)
                    if chamber_face is not None:
                        self._chain_chamber_face(jac_dict, chamber_face)
                    if collect is not None and where.startswith("element '"):
                        collect[where[9:-1]] = (start, self._by_known_names(jac_dict, relay))
                    for eq_idx, var_derivs in jac_dict.items():
                        row = start + eq_idx
                        for unk_name, deriv in var_derivs.items():
                            if unk_name in name_to_index:
                                rows.append(row)
                                cols.append(name_to_index[unk_name])
                                data.append(deriv)
                            elif "." in unk_name:
                                # Relay for derived properties (T, Y, Pt_mix; and
                                # Pt for element residuals)
                                parts = unk_name.split(".")
                                nid, prop = parts[0], parts[1]
                                if prop == "T":
                                    # The 0.7 name of the stagnation-T column
                                    # (#782); relayed with a warning in 0.8.
                                    raise KeyError(
                                        f"Jacobian key {unk_name!r}: the stagnation-T "
                                        f"column is {nid + '.Tt'!r} since 0.8; the "
                                        "'.T' spelling was removed in 0.9.0"
                                    )
                                if nid in relay:
                                    for unk_idx, sens_pkg in relay[nid].items():
                                        if prop == "Tt" and "T" in sens_pkg:
                                            rows.append(row)
                                            cols.append(unk_idx)
                                            data.append(deriv * sens_pkg["T"])
                                        elif prop.startswith("Y") and "Y" in sens_pkg:
                                            # Handle species composition relay
                                            if "[" in prop:
                                                s_idx = int(prop.split("[")[1].replace("]", ""))
                                                rows.append(row)
                                                cols.append(unk_idx)
                                                data.append(deriv * sens_pkg["Y"][s_idx])
                                        elif prop == "Pt_mix" and "Pt_mix" in sens_pkg:
                                            rows.append(row)
                                            cols.append(unk_idx)
                                            data.append(deriv * sens_pkg["Pt_mix"])
                                        elif chain_pt and prop == "Pt" and "Pt" in sens_pkg:
                                            rows.append(row)
                                            cols.append(unk_idx)
                                            data.append(deriv * sens_pkg["Pt"])
                except BaseException as exc:
                    self._tag_eval_where(exc, where)
                    raise
            for row, elem, node_id, indices, sign in mass_terms:
                for col, coeff in elem.flow_jac_at_node(node_id, indices).items():
                    rows.append(row)
                    cols.append(col)
                    data.append(sign * coeff)
            for row, col, coeff in fuel_terms:
                rows.append(row)
                cols.append(col)
                data.append(coeff)
            return sp.coo_matrix((data, (rows, cols)), shape=(n_res, len(x))).tocsr()

        if compute_jacobian:
            self._deferred_jacobian = None
            return self._offset(np.array(res, dtype=float)), assemble()
        self._deferred_jacobian = (x.copy(), assemble)
        return self._offset(np.array(res, dtype=float)), None

    def _by_known_names(self, jac: Mapping[int, Any], relay: dict[str, Any]) -> dict[int, Any]:
        """An element's slopes by what a result holds: its own heated exit's
        temperature replaced by the unknowns it follows from, and where a node's
        gas is at rest one pressure for its P and Pt: a boundary's Pt, else P.
        (A station's Pt in a result is that of the stream passing it.)"""
        one = {
            f"{n}.{'P' if isinstance(node, PressureBoundary) else 'Pt'}": (
                f"{n}.{'Pt' if isinstance(node, PressureBoundary) else 'P'}"
            )
            for n, node in self.network.nodes.items()
            if node.state_at_rest and not isinstance(node, MassFlowBoundary)
        }
        out: dict[int, dict[str, float]] = {}
        for k, row in jac.items():
            named = out.setdefault(k, {})
            for name, d in row.items():
                own = name.rpartition(".")[0]
                name = one.get(name, name)
                if not own.startswith(RAYLEIGH_EXIT_PREFIX):
                    named[name] = named.get(name, 0.0) + d
                    continue
                for i, by in relay.get(own, {}).items():
                    key = self.unknown_names[i]
                    named[key] = named.get(key, 0.0) + d * by.get("T", 0.0)
        return out

    def _offset(self, res: np.ndarray) -> np.ndarray:
        """The residual less the Newton homotopy's offset (1 - lam) F(x0), if one
        is active (#642); the Jacobian is the same."""
        off = getattr(self, "_homotopy_offset", None)
        return res if off is None else res - off

    def _jacobian_at_last(self, x: np.ndarray) -> Any:
        """The deferred Jacobian of the last residual-only evaluation, if it
        was at exactly x; else None (the caller evaluates afresh)."""
        pending = getattr(self, "_deferred_jacobian", None)
        if pending is None or not np.array_equal(pending[0], x):
            return None
        return pending[1]()

    def _residuals(self, x: np.ndarray) -> np.ndarray:
        """
        Evaluates the global residual vector given the current unknown vector x.
        """
        res, _ = self._residuals_and_jacobian(x, compute_jacobian=False)
        return res

    def _strict(self) -> bool:
        """Whether the starting-point safety net re-raises (see SOLVER_STRICT_ENV)."""
        if self.raise_internal_errors is not None:
            return bool(self.raise_internal_errors)
        return os.environ.get(SOLVER_STRICT_ENV, "") not in ("", "0")

    def _record_exception(
        self, exc: BaseException, phase: str | None = None, where: str | None = None
    ) -> None:
        """Keep a caught exception for ``__caught_exceptions__``: the phase
        (``start``: the attempt's first point; ``probe``: a trial point the
        root finder then rejected), the node or element being evaluated, the
        type, the message and the innermost frames."""
        self._caught_count += 1
        if len(self._caught_exceptions) >= _MAX_CAUGHT_RECORDS:
            return
        frames = traceback.extract_tb(exc.__traceback__)[-3:]
        loc = where if where is not None else str(getattr(exc, "_eval_where", ""))
        self._caught_exceptions.append(
            {
                "phase": phase or self._eval_phase,
                "where": loc,
                "type": type(exc).__name__,
                "message": str(exc)[:500],
                "frames": [f"{f.filename.rsplit('/', 1)[-1]}:{f.lineno} {f.name}" for f in frames],
            }
        )

    def _record_diagnostics_exception(self, exc: BaseException, where: str) -> None:
        """Keep a diagnostics exception on a FAILED solve's final state
        (phase ``diagnostics``, ``where`` the node or element): that state
        reports no diagnostics for it instead of raising out of solve (#810)."""
        self._record_exception(exc, phase="diagnostics", where=where)

    def _failed_start_result(
        self, x0_use: np.ndarray, exc: BaseException, where: str = ""
    ) -> dict[str, Any]:
        """The result of an attempt whose starting point could not be
        evaluated: not converged, outcome ERROR, nothing derived. The retries
        in ``solve`` then try their other starts."""
        self._last_solve_ctx = None
        loc = where or str(getattr(exc, "_eval_where", ""))
        at_where = f" at {loc}" if loc else ""
        message = (
            f"The starting point could not be evaluated{at_where}: "
            f"{type(exc).__name__}: {str(exc)[:300]}"
        )
        impossible = self._impossible_requests(x0_use)
        if impossible:
            message = f"{message} {_impossible_request.note(impossible)}"
        return {
            "__success__": False,
            "__message__": message,
            "__iterations__": 0,
            "__converged__": False,
            "__consistent__": None,
            "__inconsistent_elements__": [],
            "__P_nonpositive__": [],
            "__T_clamped__": [],
            "__heat_faded__": [],
            "__supersonic_chambers__": [],
            "__choked_bounded_junctions__": [],
            "__impossible__": impossible,
            "__outcome__": SolveOutcome.ERROR,
            "__final_norm__": float("inf"),
            "__worst_residuals__": [],
            "__unknown_names__": list(self.unknown_names),
            "__x_solution__": list(x0_use),
        }

    def _with_caught(self, sol: dict[str, Any]) -> dict[str, Any]:
        """``sol`` with this solve's caught-exception record attached; in
        strict mode, after checking its row kinds (``check_row_kinds``)."""
        self._assert_row_kinds(sol)
        sol["__caught_exceptions__"] = list(self._caught_exceptions)
        sol["__caught_exception_count__"] = self._caught_count
        return sol

    def solve(
        self,
        method: str = "hybr",
        timeout: float | None = None,
        options: dict[str, Any] | None = None,
        use_jac: bool = True,
        x0: np.ndarray | None = None,
        init_strategy: Literal[
            "default",
            "outletref_warmstart",
            "homotopy",
            "analytical_pt_prop",
        ] = "default",
        lambda_steps: list[float] | None = None,
        auto_retry: bool = True,
        stall_handover: bool = True,
    ) -> dict[str, float]:
        """
        Executes the root finding algorithm to solve the network.
        Returns a dictionary mapping unknown names to their solved values.

        For cold solves (``x0=None``, ``init_strategy`` 'default' or
        'analytical_pt_prop') on COMPRESSIBLE networks, a failed solve is
        automatically retried once from an outlet-referenced incompressible warm
        start (disable via ``auto_retry=False``): the network is
        re-solved in the incompressible regime with element densities
        evaluated at the DOWNSTREAM static pressure, and that solution
        seeds the compressible retry. On blow-down networks this proxy
        tracks the compressible solution 6-7x closer than the classic
        inlet-referenced incompressible solve and rescues the cold
        path's non-monotone 'slow pockets' (5-tee GUI network at
        0.32 kg/s: cold needs 510 evals/161 s, the seeded retry 96
        evals/30 s; the seed even converges cases where the
        inlet-referenced seed fails -- 2026-07-05 outlet-ref seed
        experiment, tmp/outlet_ref_seed_experiment.py). When a
        ``timeout`` is given and the network holds a
        ``MultiPortChamberBase``, the primary attempt gets 40% of the
        budget, the proxy at most 25%, and the seeded retry the remainder
        (at least 30%). Compressible tee networks are best given 90-120 s
        total. Any other network keeps the whole budget for its cold
        attempt and retries only in the time left, the proxy taking at most
        half of it. Until #585 the retry was limited to junction networks; a
        duct-fed effusion liner, whose cold compressible solve stalls, is
        seeded to its root in one pass from the incompressible one.

        The mirror case: a network INCOMPRESSIBLE throughout (every
        two-regime element incompressible) whose cold solve fails is retried
        from a compressible warm start -- the same network solved with those
        elements compressible, whose root it shares at low Mach (#588). Its
        mass-flow residual forms converge from cold starts where the
        pressure-drop forms stall (a jet pump behind an incompressible pipe:
        zero entrainment from every cold seed, the physical root in a few
        steps from the compressible one). Same budget rules; the strategy is
        reported as ``compressible_warmstart``.

        Pass ``init_strategy='outletref_warmstart'`` to run the proxy
        seed directly as the primary initialization (no cold attempt
        first) -- useful on networks known to stall the cold path.
        Certified audit (2026-07): 16/16 same-root on branch
        topologies, 11/16 on merge -- prefer 'default' /
        'analytical_pt_prop' for merge networks.

        A cold solve of a network with ``ThermalWall`` s that still fails
        is retried once more from the same network solved WITHOUT its walls
        (``thermal_coupling_enabled = False``): the walls move a lot of heat
        into small flows, and a cold Newton step that reverses one of them
        leaves a node heated with almost nothing to carry the heat. The
        wall-less flows are a start on the right side of that (#471:
        impingement array under a hot duct, 6/9 cold vs 9/9 seeded).

        A cold solve of a network with channels carrying their wall heat in
        the momentum (Fanno-Rayleigh, #551) runs in two stages: those channels
        adiabatic first (this whole chain, 60% of the budget), then the exact
        problem from that root; the plain cold chain runs only if that fails.
        Cold, the guess's node temperatures put extreme heating or cooling into
        their first iterates (an impingement crossflow chain: 23 s cold, 4.7 s
        staged).

        A cold solve of a network with a jet plate under CR-3630's Table 4.1
        Cd (``cd_crossflow='florschuetz_metzger_su_1982'``) also runs in two
        stages: every crossflow-Cd plate at its own constant Cd first (60% of
        the budget), then the exact problem from that root; the plain cold
        chain only if that fails (#1021: B(5,4,1) at mc/mj 0.99, 25 s through
        the retries, staged a few s). Under the default Rogers-Hersh law the
        constant-Cd stage stays a retry after a failed cold chain.

        A numerical exception while evaluating an attempt's STARTING point
        (a property or closure refusing a physical-but-extreme state) does not
        abort the solve: that attempt ends with outcome ERROR and the retries
        above try their other starts. Exceptions at trial points the root
        finder then rejects were already caught. Every caught exception is
        returned in ``__caught_exceptions__`` (phase, the node or element
        being evaluated, type, message, innermost frames; at most 50, all
        counted in ``__caught_exception_count__``). Set
        ``raise_internal_errors = True`` on the solver, or the environment
        variable ``COMBAERO_SOLVER_STRICT=1``, to make the starting point raise
        as it used to (the test suite runs strict). Code bugs (TypeError,
        AttributeError, KeyError, IndexError) always raise. A strict solve
        also checks each converged solution's residual rows against their
        declared units and raises ``RowKindMismatchError`` on a misfiled one
        (``check_row_kinds``; RESIDUAL-ROW-SCALING).

        ``stall_handover`` (default True): a COLD attempt whose best |F|
        stalls (``_StallWatch``: two wall-clock rules and an evaluation-count
        one, #1515) hands the rest of its budget to the next
        rung -- hybr to the LM fallback, the LM fallback to the warm-start
        retry. False turns every stall handover off for this call, its
        retries and nested solves included: each cold rung then runs to its
        own share of the budget (#864).

        A solve from a given ``x0`` that fails in a network whose unknowns are
        all flows is retried once without it (#1550, ``_retry_flows_cold``).

        The fraction-loss check (#1004, ``fraction_unanchored``,
        ``__fraction_unanchored__``) runs once on the result of the outermost
        call, after every retry has restored the boundaries.
        """
        depth = getattr(self, "_solve_depth", 0)
        self._solve_depth = depth + 1
        if depth == 0:
            self._gap_climb_failed = False
        if depth == 0:
            self._tee_forward_retried = False
        t_start = time.time()
        try:
            # A fuel controller's target proven unreachable (#1114): refused
            # without the Newton search and its retries (up to 8 s).
            refused = self._fuel_refused_before_solve() if depth == 0 else None
            if refused is not None:
                self._last_solve_ctx = None
            sol = refused or self._solve_entry(
                method=method,
                timeout=timeout,
                options=options,
                use_jac=use_jac,
                x0=x0,
                init_strategy=init_strategy,
                lambda_steps=lambda_steps,
                auto_retry=auto_retry,
                stall_handover=stall_handover,
            )
        finally:
            self._solve_depth = depth
        if depth == 0:
            if auto_retry:
                left = None if timeout is None else timeout - (time.time() - t_start)
                sol = self._retry_legacy_tees_forward(sol, left, method, options, use_jac)
                if x0 is not None and not sol.get("__success__", False):
                    left = None if timeout is None else timeout - (time.time() - t_start)
                    sol = self._retry_flows_cold(
                        sol, left, method, options, use_jac, stall_handover
                    )
            self._tee_forward_retried = False
            sol = self._mark_fraction_unanchored(sol)
        return sol

    def _retry_flows_cold(
        self,
        sol: dict[str, Any],
        timeout: float | None,
        method: str,
        options: dict[str, Any] | None,
        use_jac: bool,
        stall_handover: bool,
    ) -> dict[str, Any]:
        """Retry a failed solve from a given start without it, where every
        unknown is a flow (#1550).

        Elements between fixed pressures are independent of each other, and the
        solution of such a network at rest says nothing about where its flows
        go: they are zero, or what the residual tolerance leaves of them (up
        to 3e-7 kg/s behind a head loss). hybr sizes its first step by the
        start and gives up there, at a flow that scales with the network, so
        no cutoff tells such a start from another. With a pressure among the
        unknowns a failed start stays the caller's to judge: it can be meant
        to pick a root. The retry's result is returned only if it succeeds.
        """
        # A tee's are m_dot_com and m_dot_branch.
        if not all(name.split(".")[-1].startswith("m_dot") for name in self.unknown_names):
            return sol
        if timeout is not None and timeout <= 0.0:
            return sol
        saved = self._snapshot_solve_state()
        cold = self.solve(
            method=method,
            timeout=timeout,
            options=options,
            use_jac=use_jac,
            stall_handover=stall_handover,
        )
        if not cold.get("__success__", False):
            self._restore_solve_state(saved)
            return sol
        cold["__message__"] = (
            "Converged from a cold start after the given x0 failed "
            f"({str(sol.get('__message__', '')).strip()[:120]}): {cold['__message__']}"
        )
        self._keep_caught(sol, cold)
        return cold

    @staticmethod
    def _keep_caught(first: dict[str, Any], retry: dict[str, Any]) -> None:
        """The first attempt's caught exceptions stay on the retry's record."""
        records = [r for sol in (first, retry) for r in sol.get("__caught_exceptions__", []) or []]
        retry["__caught_exceptions__"] = records[:_MAX_CAUGHT_RECORDS]
        retry["__caught_exception_count__"] = sum(
            int(sol.get("__caught_exception_count__", 0)) for sol in (first, retry)
        )

    def _retry_legacy_tees_forward(
        self,
        sol: dict[str, Any],
        timeout: float | None,
        method: str,
        options: dict[str, Any] | None,
        use_jac: bool,
    ) -> dict[str, Any]:
        """A failed solve whose best iterate leaves a legacy tee reversed
        against its tee_type (#1231, #1128), retried once from a forward start
        (#1234).

        Outside the tee's flow pattern Bassett's coefficients are extrapolated
        and have roots of their own (or, under static boundary discharge, stall
        past sonic on the reversed branch), so a cold solve can get trapped
        there although the forward root exists: the residuals of a tee with
        every leg forward are those of #1230, whose solve found it. The start
        is the failed solve's best iterate with each reversed tee's legs
        mirrored into the tee_type's direction (their magnitudes kept, the
        common leg their sum). Both refused reversed roots
        (``__inconsistent_elements__``) and non-converged solves whose best
        iterate has reversed tee legs trigger it; the retry's own result is
        returned only when it succeeds, else the original failed result stands,
        and the solver's last iterate and diagnostics stay the original
        solve's. ``timeout`` is the time left of the caller's budget;
        ``auto_retry=False`` skips it. Only a port node joined by exactly one
        two-port has that element's flow mirrored too; any other is left as the
        failed iterate had it.
        """
        from .components import TEE_REVERSE_FLOW_TOL, TeeJunctionElement

        x = sol.get("__x_solution__")
        if x is None or sol.get("__success__", False):
            return sol
        if getattr(self, "_in_tee_forward_retry", False) or getattr(
            self, "_tee_forward_retried", False
        ):
            return sol
        x = np.array(x, dtype=float)
        if len(x) != len(self.unknown_names):
            return sol
        tees = []
        for eid, e in self.network.elements.items():
            ind = self._unknown_indices.get(eid, [])
            if (
                isinstance(e, TeeJunctionElement)
                and len(ind) >= 2
                and e.reversed_legs(x, ind, TEE_REVERSE_FLOW_TOL)
            ):
                tees.append((eid, ind))
        if not tees:
            return sol
        two = self._two_port_mdot_indices()
        for eid, ind in tees:
            tee = self.network.elements[eid]
            m_s = abs(float(x[ind[0]]) - float(x[ind[1]]))
            m_b = abs(float(x[ind[1]]))
            x[ind[0]], x[ind[1]] = m_s + m_b, m_b
            # The port nodes' mass rows: a port node joined to the tee by one
            # other two-port carries the mirrored leg through it.
            nodes, flows, _, _ = tee.port_flows(x, ind)
            for nid, f_out in zip(nodes, flows, strict=True):
                if self.network.nodes[nid].is_boundary:
                    continue
                others = [
                    e
                    for e in self.network.get_upstream_elements(nid)
                    + self.network.get_downstream_elements(nid)
                    if e.id != eid
                ]
                if len(others) != 1 or others[0].id not in two:
                    continue
                e = others[0]
                x[two[e.id]] = f_out if e.from_node == nid else -f_out
        if timeout is not None and timeout < 0.5:
            return sol
        saved = self._snapshot_solve_state()
        self._in_tee_forward_retry = True
        self._tee_forward_retried = True
        try:
            retry = self.solve(
                method=method, timeout=timeout, options=options, use_jac=use_jac, x0=x
            )
        finally:
            self._in_tee_forward_retry = False
        if not retry.get("__success__", False):
            self._restore_solve_state(saved)
            sol["__message__"] = (
                f"{sol.get('__message__', '')} A retry from a forward start (every "
                "legacy tee leg along its tee_type) did not converge."
            )
            return sol
        retry["__message__"] = (
            "Converged from a forward start (every legacy tee leg along its tee_type) "
            f"after the cold solve found a root outside the tee's model: {retry['__message__']}"
        )
        self._keep_caught(sol, retry)
        return retry

    def _solve_entry(
        self,
        method: str = "hybr",
        timeout: float | None = None,
        options: dict[str, Any] | None = None,
        use_jac: bool = True,
        x0: np.ndarray | None = None,
        init_strategy: Literal[
            "default",
            "outletref_warmstart",
            "homotopy",
            "analytical_pt_prop",
        ] = "default",
        lambda_steps: list[float] | None = None,
        auto_retry: bool = True,
        stall_handover: bool = True,
    ) -> dict[str, float]:
        """``solve`` without the outermost-call checks; recursive calls go
        through ``solve``."""
        if not getattr(self, "_in_reference_swap", False):
            # Flow splitters whose reference the solve finds (#903): an outer
            # loop around this whole solve, see solve_with_reference_swaps.
            from .flow_splitter import auto_reference_groups, solve_with_reference_swaps

            if auto_reference_groups(self.network):
                self._in_reference_swap = True
                try:
                    return solve_with_reference_swaps(
                        self,
                        {
                            "method": method,
                            "timeout": timeout,
                            "options": options,
                            "use_jac": use_jac,
                            "x0": x0,
                            "init_strategy": init_strategy,
                            "lambda_steps": lambda_steps,
                            "auto_retry": auto_retry,
                            "stall_handover": stall_handover,
                        },
                    )
                finally:
                    self._in_reference_swap = False
        if not stall_handover and self._stall_handover:
            self._stall_handover = False
            try:
                return self.solve(
                    method=method,
                    timeout=timeout,
                    options=options,
                    use_jac=use_jac,
                    x0=x0,
                    init_strategy=init_strategy,
                    lambda_steps=lambda_steps,
                    auto_retry=auto_retry,
                )
            finally:
                self._stall_handover = True
        if (
            self.other_starts is not None
            and x0 is None
            and auto_retry
            and not getattr(self, "_in_rescue", False)
            and not getattr(self, "_in_bc_ramp", False)
        ):
            return self._solve_with_other_starts(
                self.other_starts, method, timeout, options, use_jac, init_strategy, lambda_steps
            )
        if (
            (self.homotopy_retry or self.bc_ramp_retry)
            and x0 is None
            and auto_retry
            and not getattr(self, "_in_rescue", False)
            and not getattr(self, "_in_bc_ramp", False)
        ):
            _h0 = time.time()
            self._in_rescue = True
            try:
                sol = self.solve(
                    method=method,
                    timeout=timeout,
                    options=options,
                    use_jac=use_jac,
                    init_strategy=init_strategy,
                    lambda_steps=lambda_steps,
                )
            finally:
                self._in_rescue = False
            # Only a solve that did not converge: a root the checks rejected
            # (an unphysical junction root, an open ledger) is a different
            # failure, and a homotopy from the same guess tends to find it again.
            if sol.get("__success__", False) or sol.get("__converged__", False):
                return sol
            # If the failed cold solve stranded a legacy tee on reversed legs
            # (#1231, #1128), mirror it to a forward start BEFORE burning the
            # budget on homotopy / BC-ramp retries.
            _left_tee = None if timeout is None else timeout - (time.time() - _h0)
            sol = self._retry_legacy_tees_forward(sol, _left_tee, method, options, use_jac)
            if sol.get("__success__", False):
                return sol
            if self.homotopy_retry:
                # With the ramp to follow, an uncapped homotopy takes half of
                # the time left, not all of it.
                cap = self.homotopy_budget
                if cap is None and self.bc_ramp_retry and timeout is not None:
                    self.homotopy_budget = 0.5 * max(timeout - (time.time() - _h0), 0.0)
                elif cap is not None and self.bc_ramp_retry:
                    self.homotopy_budget = min(cap, NEWTON_HOMOTOPY_BUDGET_BEFORE_RAMP)
                try:
                    sol = self._newton_homotopy_retry(sol, method, timeout, options, use_jac, _h0)
                finally:
                    self.homotopy_budget = cap
                if sol.get("__success__", False):
                    return sol
            if self.bc_ramp_retry:
                sol = self._bc_ramp_retry(sol, method, timeout, options, use_jac, _h0)
            return sol
        kw: dict[str, Any] = {
            "method": method,
            "timeout": timeout,
            "options": options,
            "use_jac": use_jac,
            "init_strategy": init_strategy,
            "lambda_steps": lambda_steps,
        }
        staged_first: list[Any] = []
        # Why each fuel-fixed stage failed (#1470), for the chain's final message.
        staged_notes: list[str] = []
        if x0 is None and auto_retry and not getattr(self, "_in_fuel_fixed_stage", False):
            # A fuel controller whose oxidizer comes through a pressure
            # boundary (#892): its start is sized on a guessed air flow, which
            # can be decades off, so the fuel-fixed stage runs FIRST and the
            # plain cold chain only if it fails -- after a failed cold attempt
            # the C3X rig network (GUI budget 30 s) had 0.2 s left.
            self.network.resolve_all_topology()
            guessed = [
                n
                for n in self.network.nodes.values()
                if isinstance(n, FuelBoundary)
                and n.m_dot_guess is None
                and any(isinstance(b, PressureBoundary) for b in self._fuel_oxidizer_sources(n))
            ]
            if guessed:
                staged_first = guessed
                _t0 = time.time()
                staged, staged_why = self._solve_fuel_fixed_staged(
                    guessed, {"__message__": ""}, method, timeout, options, use_jac, _t0
                )
                if staged is not None:
                    return self._with_caught(staged)
                if staged_why:
                    staged_notes.append(staged_why)
                if timeout is not None:
                    kw["timeout"] = max(timeout - (time.time() - _t0), 1.0)
                    timeout = kw["timeout"]
        cd_first = False
        if x0 is None and auto_retry and not getattr(self, "_in_constant_cd_stage", False):
            # A plate under CR-3630's Table 4.1 Cd (#1021): its stagnant rows'
            # flow goes as dP^1.07, with no slope at dP = 0 to pull a backwards
            # cold seed round, and the root's basin is narrow (B(5,4,1) at
            # mc/mj 0.99: 1 of 3 starts at the root +/-1% converge). The
            # constant-Cd root is a start inside it, so that stage runs FIRST
            # and the plain cold chain only if it fails. Rogers-Hersh solves
            # cold and keeps its path.
            plates = self._crossflow_cd_plates()
            if any(el.cd_crossflow == "florschuetz_metzger_su_1982" for el in plates):
                cd_first = True
                _t0 = time.time()
                staged = self._solve_constant_cd_staged(
                    plates,
                    {"__message__": ""},
                    method,
                    None if timeout is None else 0.6 * timeout,
                    options,
                    use_jac,
                    _t0,
                )
                if staged is not None:
                    return self._with_caught(staged)
                if timeout is not None:
                    kw["timeout"] = max(timeout - (time.time() - _t0), 1.0)
                    timeout = kw["timeout"]
        self._caught_exceptions = []
        self._caught_count = 0
        _t0 = time.time()
        sol = self._solve_flow_retries(
            method=method,
            timeout=timeout,
            options=options,
            use_jac=use_jac,
            x0=x0,
            init_strategy=init_strategy,
            lambda_steps=lambda_steps,
            auto_retry=auto_retry,
        )
        if sol.get("__success__", False) or not auto_retry or x0 is not None:
            return self._with_caught(sol)
        if not getattr(self, "_in_fuel_fixed_stage", False):
            fuels = [
                n
                for n in self.network.nodes.values()
                if isinstance(n, FuelBoundary) and n not in staged_first
            ]
            if fuels:
                staged, staged_why = self._solve_fuel_fixed_staged(
                    fuels, sol, method, timeout, options, use_jac, _t0
                )
                if staged is not None:
                    return self._with_caught(staged)
                if staged_why:
                    staged_notes.append(staged_why)
        if staged_notes:
            sol["__message__"] = (
                f"{str(sol.get('__message__', '')).strip()} [Fuel-fixed stage: "
                + "; ".join(staged_notes)
                + "]"
            )
        if not cd_first and not getattr(self, "_in_constant_cd_stage", False):
            plates = self._crossflow_cd_plates()
            if plates:
                staged = self._solve_constant_cd_staged(
                    plates, sol, method, timeout, options, use_jac, _t0
                )
                if staged is not None:
                    return self._with_caught(staged)
        # Zero-flow fallback: a network whose only solution is zero flow -- equal
        # boundary pressures, nothing imposing a flow -- stalls because dP/dm -> 0
        # at m=0, so the default non-zero flow seed cannot descend to it. Seeding
        # the flows at zero lands on it directly. Gated to networks with no
        # pressure driving potential so it adds no attempt to ordinary failed
        # solves, and accepted only if it genuinely converges, so it never
        # invents a zero-flow answer for a network that actually carries flow.
        if self._no_pressure_driving_potential():
            zsol = self._zero_flow_retry(
                method=method,
                timeout=timeout,
                t0=_t0,
                options=options,
                use_jac=use_jac,
                primary=sol,
            )
            if zsol is not None:
                return self._with_caught(zsol)
        if not (self.network.thermal_coupling_enabled and self.network.walls):
            return self._with_caught(sol)
        remaining = None
        if timeout is not None:
            remaining = timeout - (time.time() - _t0)
            if remaining <= 0.0:
                return self._with_caught(sol)
        seed = self._wall_free_seed(method=method, timeout=remaining, use_jac=use_jac)
        if seed is None:
            return self._with_caught(sol)
        saved = self._snapshot_solve_state()
        if timeout is not None:
            remaining = max(timeout - (time.time() - _t0), 0.0)
        retry = self._solve_impl(
            method=method, timeout=remaining, options=options, use_jac=use_jac, x0=seed
        )
        primary_msg = str(sol.get("__message__", "")).strip()
        if retry.get("__success__", False):
            retry["__message__"] = (
                "Converged from the wall-free flow solution after the cold "
                f"attempt failed ({primary_msg[:120]})."
            )
            return self._with_caught(retry)
        r_norm, p_norm = retry.get("__final_norm__"), sol.get("__final_norm__")
        if r_norm is not None and p_norm is not None and float(r_norm) < float(p_norm):
            return self._with_caught(retry)
        self._restore_solve_state(saved)
        sol["__message__"] = f"{primary_msg} [wall-free warm-start retry also failed]"
        return self._with_caught(sol)

    def _crossflow_cd_plates(self) -> list[Any]:
        """Jet plates whose hole Cd follows the crossflow (#800)."""
        from .components import ImpingementPlateElement

        return [
            el
            for el in self.network.elements.values()
            if isinstance(el, ImpingementPlateElement) and el.cd_crossflow != "none"
        ]

    def _solve_fuel_fixed_staged(
        self,
        fuels: list["FuelBoundary"],
        failed: dict[str, Any],
        method: str,
        timeout: float | None,
        options: dict[str, Any] | None,
        use_jac: bool,
        t0: float,
    ) -> tuple[dict[str, Any] | None, str]:
        """Retry of a failed cold solve with fuel controllers (#892): first
        with each fuel flow held at its start (the full retry chain), then the
        fuel re-sized on the oxidizer that root carries, and the controllers
        solved from there. Returns (solution, "") on success, else (None, why
        the stage failed), the why empty where the caller's own reason stands.
        The caller appends the why to the chain's final failure (#1470): a
        later attempt can land on the fuel's other branch and be refused for
        that alone, while this stage's message named the cause (a
        declared-direction junction held against a reversal its lean root
        needs).

        A fuel start is sized on the guessed oxidizer flow, which can be
        decades off: the C3X rig's burner carries 27 kg/s against the generic
        0.01 kg/s reference, so the controller started 2700x lean and the cold
        solve stalled at |F| 5e4, where the same network with its fuel fixed
        solves.
        """

        def left() -> float | None:
            return None if timeout is None else max(timeout - (time.time() - t0), 1.0)

        if timeout is not None and timeout - (time.time() - t0) <= 1.0:
            return None, ""
        saved = self._snapshot_solve_state()
        x_start = self._build_x0()
        idx = {n: i for i, n in enumerate(self.unknown_names)}
        self._in_fuel_fixed_stage = True
        was = [f._frozen_ln_m for f in fuels]
        try:
            for f in fuels:
                f._frozen_ln_m = float(x_start[idx[f.m_dot_unknown]])
            seed = self.solve(method=method, timeout=left(), options=options, use_jac=use_jac)
        finally:
            for f, v in zip(fuels, was, strict=True):
                f._frozen_ln_m = v
            self._in_fuel_fixed_stage = False
        if not seed.get("__success__", False) or seed.get("__x_solution__") is None:
            self._restore_solve_state(saved)
            why = " ".join(str(seed.get("__message__", "")).split())
            return None, (
                f"the solve with each fuel flow held at its start failed: {why}" if why else ""
            )
        x_seed = np.asarray(seed["__x_solution__"], dtype=float)
        x = x_seed.copy()
        idx = {n: i for i, n in enumerate(self.unknown_names)}
        # Evaluate the residual at the Stage-1 root to prime model-held Fanno
        # warm starts before Stage 2 (#1460 step 4 removes that), and propagate
        # node states into a local context for the oxidizer each fuel burns with.
        self._residuals_and_jacobian(x_seed, compute_jacobian=False)
        seed_ctx = EvalContext()
        self._propagate_states(x_seed, with_relay=False, ctx=seed_ctx)
        reseed: list[tuple[FuelBoundary, float, float, set[str]]] = []
        for f in fuels:
            streams, Y_f = self._fuel_inflows(f, x_seed, ctx=seed_ctx)
            if not streams:
                self._restore_solve_state(saved)
                return None, ""
            m_ox, T_ox, Y_ox = streams[0]
            try:
                m = max(self._fuel_flow_for(f, m_ox, T_ox, Y_ox, Y_f), 1e-9 * m_ox)
            except (ValueError, RuntimeError):
                self._restore_solve_state(saved)
                return None, ""  # no root on its branch: the primary's reason stands
            m_old = math.exp(float(x_seed[idx[f.m_dot_unknown]]))
            reseed.append((f, m, m_old, self._fuel_only_nodes(f, ctx=seed_ctx)))

        from .components import TeeJunctionElement as _TeeJE

        # Re-seed each controller's fuel-only path from the converged Stage 1
        # flows (#1444): scale fuel-only 2-port elements and update a merging
        # tee's fuel leg (adjusting m_dot_com by dm) without clobbering mixed
        # elements downstream of the merge.
        for f, m, m_old, fuel_nodes in reseed:
            scale = m / m_old if m_old > 0.0 else 1.0
            x[idx[f.m_dot_unknown]] = math.log(m)
            seen_elems: set[str] = set()
            for nid in fuel_nodes:
                for e in self.network.get_downstream_elements(nid):
                    if e.id in seen_elems:
                        continue
                    seen_elems.add(e.id)
                    k = idx.get(f"{e.id}.m_dot")
                    if k is not None:
                        x[k] = float(x_seed[k]) * scale if m_old > 0.0 else m
                        continue
                    if not isinstance(e, _TeeJE):
                        continue
                    k_com = idx.get(f"{e.id}.m_dot_com")
                    k_br = idx.get(f"{e.id}.m_dot_branch")
                    if k_com is None or k_br is None:
                        continue
                    if e.tee_type == "merging":
                        br_fuel = e.branch_node in fuel_nodes
                        str_fuel = e.straight_node in fuel_nodes
                        if br_fuel and str_fuel:
                            x[k_com] = float(x_seed[k_com]) * scale
                            x[k_br] = float(x_seed[k_br]) * scale
                        elif br_fuel:
                            m_br_old = float(x_seed[k_br])
                            m_br_new = m_br_old * scale
                            x[k_br] = m_br_new
                            x[k_com] = float(x_seed[k_com]) + (m_br_new - m_br_old)
                        elif str_fuel:
                            m_str_old = float(x_seed[k_com]) - float(x_seed[k_br])
                            m_str_new = m_str_old * scale
                            x[k_com] = float(x_seed[k_com]) + (m_str_new - m_str_old)
                    elif e.common_node in fuel_nodes:
                        x[k_com] = float(x_seed[k_com]) * scale
                        x[k_br] = float(x_seed[k_br]) * scale
        sol = self.solve(method=method, timeout=left(), options=options, use_jac=use_jac, x0=x)
        if not sol.get("__success__", False):
            self._restore_solve_state(saved)
            why = " ".join(str(sol.get("__message__", "")).split())
            return None, (
                f"the controllers, started from the root with each fuel flow held, failed: {why}"
                if why
                else ""
            )
        primary_msg = str(failed.get("__message__", "")).strip()
        why = f"; the primary attempt failed with: {primary_msg}" if primary_msg else ""
        sol["__message__"] = (
            f"{str(sol.get('__message__', '')).strip()} [from the fuel-fixed solution: "
            "the flows solved with each fuel flow held at its start, then the fuel "
            f"controllers{why}]"
        )
        return sol, ""

    def _solve_constant_cd_staged(
        self,
        plates: list[Any],
        failed: dict[str, Any],
        method: str,
        timeout: float | None,
        options: dict[str, Any] | None,
        use_jac: bool,
        t0: float,
    ) -> dict[str, Any] | None:
        """Retry of a failed cold solve with crossflow-Cd jet plates (#800):
        first with every plate at its own constant Cd (the full retry chain),
        then the exact problem from that root. None if either stage fails.

        The first stage runs with the axial momentum that a reversed row takes
        from its gap (#1184), and where that route fails without it. Each
        finds roots the other misses. The constant Cd turns stagnant rows
        round, where the term starts at a corner: CR-3630 B(5,4,1) at mc/mj
        1.01 solved from 3 of 12 starts 1e-11 apart with the term, from all
        without. An array that does run backwards needs it: without it the
        stage's root breaks the second law or lies too far off. The other
        order solves as many of 400 reversed arrays and rig points (365) in
        13 % more evaluations.

        A retry, not a stage of every solve: a network that converges cold
        keeps its path. CR-3630 D.2 B(5,4,1) at mc/mj 1.01 with a 20 K
        heated bypass stalled cold at |F| 1.8e-2 (Jacobian exact there to
        3e-7); from the constant-Cd root, whose flows differ only at the
        crossflow-dominated rows, it converged in 1.1 s.

        The exception is a network with a plate under Table 4.1
        (``'florschuetz_metzger_su_1982'``, #1021): ``solve`` runs this stage
        first there, with 60% of the budget, and the cold chain only if it
        fails. ``failed`` is then empty.
        """

        def left() -> float | None:
            return None if timeout is None else max(timeout - (time.time() - t0), 1.0)

        gaps = [
            el
            for el in self.network.elements.values()
            if isinstance(el, ImpingementCrossflowElement)
        ]
        saved = self._snapshot_solve_state()
        sol: dict[str, Any] = {}
        for suspend in (False, True):
            if timeout is not None and timeout - (time.time() - t0) <= 1.0:
                return None
            self._in_constant_cd_stage = True
            plates_were = [el._cd_crossflow_suspended for el in plates]
            gaps_were = [el._bleed_momentum_suspended for el in gaps]
            try:
                for el in plates:
                    el._cd_crossflow_suspended = True
                for el in gaps:
                    el._bleed_momentum_suspended = suspend
                seed = self.solve(method=method, timeout=left(), options=options, use_jac=use_jac)
            finally:
                # Put back, not cleared: a wall-free seed's solver runs its
                # own stage on these elements inside this one.
                for el, flag in zip(plates, plates_were, strict=True):
                    el._cd_crossflow_suspended = flag
                for el, flag in zip(gaps, gaps_were, strict=True):
                    el._bleed_momentum_suspended = flag
                self._in_constant_cd_stage = False
            if seed.get("__success__", False) and seed.get("__x_solution__") is not None:
                sol = self.solve(
                    method=method,
                    timeout=left(),
                    options=options,
                    use_jac=use_jac,
                    x0=np.asarray(seed["__x_solution__"]),
                )
                if sol.get("__success__", False):
                    break
            self._restore_solve_state(saved)
        if not sol.get("__success__", False):
            return None
        primary_msg = str(failed.get("__message__", "")).strip()
        why = (
            f"the primary attempt failed with: {primary_msg}"
            if primary_msg
            else "run first for the Table 4.1 Cd"
        )
        sol["__message__"] = (
            f"{str(sol.get('__message__', '')).strip()} [from the constant-Cd solution: "
            f"jet plates solved with their own Cd, then with the crossflow Cd; {why}]"
        )
        return sol

    def _driving_boundary(self, nid: str, came: str) -> PressureBoundary | None:
        """The pressure boundary behind a node of an array: itself, or the one
        at the end of the only way on from it, seen from element ``came``."""
        net, seen = self.network, {nid}
        while True:
            node = net.nodes[nid]
            if isinstance(node, PressureBoundary):
                return node
            ways = [
                e
                for e in (*net.get_upstream_elements(nid), *net.get_downstream_elements(nid))
                if e.id != came
            ]
            if len(ways) != 1 or len({*ways[0].all_source_nodes(), *ways[0].all_sink_nodes()}) != 2:
                return None
            came = ways[0].id
            nid = next(
                n for n in (*ways[0].all_source_nodes(), *ways[0].all_sink_nodes()) if n != nid
            )
            if nid in seen:
                return None
            seen.add(nid)

    def _low_gap_ends(self) -> dict[str, float]:
        """{boundary: its array's supply Pt} at the lower end of each
        impingement gap whose two ends both stand above the supply (#1610),
        be it one array's or that of several in series (#1684). Of several
        supplies the lowest whose pressure is known (of 1,200 such chains 1,159
        solve from the highest, 1,178 from the lowest). Of ends at one pressure,
        the first."""
        net = self.network
        net.resolve_all_topology()
        out: dict[str, float] = {}
        for lead in net.elements.values():
            if not (isinstance(lead, ImpingementCrossflowElement) and lead.bypass_inlet):
                continue
            last, plates, passed = lead, {}, {lead.id}
            while True:
                for e in net.get_upstream_elements(last.to_node):
                    if isinstance(e, ImpingementPlateElement):
                        plates.setdefault(e.from_node, set()).add(e.id)
                if last._next is None or last._next.id in passed:
                    break
                last = last._next
                passed.add(last.id)
            near = self._driving_boundary(lead.from_node, lead.id)
            far = self._driving_boundary(last.to_node, last.id)
            supplies = [self._supply_pressure(nid, rows) for nid, rows in plates.items()]
            known = [Pt for Pt in supplies if Pt is not None]
            if near is None or far is None or not known:
                continue
            Pt = min(known)
            if min(near.Pt, far.Pt) > Pt:
                low = min((near, far), key=lambda b: b.Pt).id
                out[low] = min(Pt, out.get(low, Pt))
        return out

    def _supply_pressure(self, nid: str, plates: set[str]) -> float | None:
        """The boundary pressure that feeds a plenum of jet rows, None if more
        than one way leads there."""
        node = self.network.nodes[nid]
        if isinstance(node, PressureBoundary):
            return float(node.Pt)
        ways = [e for e in self.network.get_upstream_elements(nid) if e.id not in plates]
        if len(ways) != 1 or ways[0].all_sink_nodes() != [nid]:
            return None
        b = self._driving_boundary(ways[0].all_source_nodes()[0], ways[0].id)
        return None if b is None else float(b.Pt)

    def _solve_gap_climb(
        self,
        low_ends: dict[str, float],
        method: str,
        timeout: float | None,
        options: dict[str, Any] | None,
        use_jac: bool,
    ) -> dict[str, Any] | None:
        """Impingement gaps fed at both ends above their supply that did not
        solve cold (#1610): with the lower end at the supply's pressure, then
        from that root along the solutions to the end's own. None if it does not
        get there.

        The two gap flows of a cold start meet inside the array, and that root
        exists in a narrow band of end pressures only. Outside it one flow, from
        the higher end, runs the whole gap: the layout of an array with one end
        above its supply, which solves cold. For one array a single curve joins the
        two layouts and turns back many times between them, so it is followed by its
        length (``SolutionCurve``, #1681), one end after the other."""
        t0 = time.time()
        ends = {nid: self.network.nodes[nid] for nid in low_ends}
        own = {nid: float(b.Pt) for nid, b in ends.items()}
        saved = self._snapshot_solve_state()
        caught, n_caught = list(self._caught_exceptions), self._caught_count
        kw: dict[str, Any] = {"method": method, "options": options, "use_jac": use_jac}

        def left() -> float | None:
            return None if timeout is None else max(timeout - (time.time() - t0), 0.0)

        def finish(x: np.ndarray) -> dict[str, Any]:
            return self._solve_impl(timeout=left(), x0=x, max_evals=GAP_ATTEMPT_MAX_EVALS, **kw)

        sol: dict[str, Any] | None = None
        self._in_gap_climb = True
        try:
            # A step's failure is not the solve's.
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                for nid, b in ends.items():
                    b.Pt = low_ends[nid]
                sol = self._solve_flow_retries(
                    timeout=left(),
                    x0=None,
                    init_strategy="default",
                    lambda_steps=None,
                    auto_retry=True,
                    **kw,
                )
                for nid, b in ends.items():
                    if sol is None or not sol.get("__success__", False):
                        break
                    b.Pt = own[nid]
                    sol = SolutionCurve(self, b).follow(
                        np.asarray(sol["__x_solution__"], dtype=float),
                        low_ends[nid],
                        finish,
                        lambda: left() == 0.0,
                    )
        finally:
            for nid, b in ends.items():
                b.Pt = own[nid]
            self._in_gap_climb = False
        if sol is None or not sol.get("__success__", False):
            self._restore_solve_state(saved)
            self._caught_exceptions, self._caught_count = caught, n_caught
            return None
        sol["__message__"] = (
            f"{str(sol.get('__message__', '')).strip()} [from the solution with the lower end of "
            f"{', '.join(low_ends)} at the supply's pressure: gaps fed at both ends]"
        )
        return sol

    def _solve_with_other_starts(
        self,
        spec: OtherStarts,
        method: str,
        timeout: float | None,
        options: dict[str, Any] | None,
        use_jac: bool,
        init_strategy: str,
        lambda_steps: list[float] | None,
    ) -> dict[str, Any]:
        """The usual cold solve and, where it does not converge, the other
        starts (_other_starts.py). A start hands back a solution vector; the
        solve from it here is a plain one, with every check."""
        t0 = time.time()

        def left() -> float | None:
            return None if timeout is None else timeout - (time.time() - t0)

        settings = {
            "raise_internal_errors": self.raise_internal_errors,
            "incompressible_mach_limit": self.incompressible_mach_limit,
            "resistance_seed": self.resistance_seed,
            "_stall_handover": self._stall_handover,
            # Its solution is for the references this solve has, not for others
            # a search of its own finds (#1693).
            "_in_reference_swap": getattr(self, "_in_reference_swap", False),
        }
        request = _other_starts.Request(method, options, use_jac)

        def usual(rest: float | None) -> dict[str, Any]:
            self._in_rescue = True
            try:
                return self.solve(
                    method=method,
                    timeout=rest,
                    options=options,
                    use_jac=use_jac,
                    init_strategy=init_strategy,
                    lambda_steps=lambda_steps,
                )
            finally:
                self._in_rescue = False

        def cut(result: dict[str, Any]) -> bool:
            """Did the time end this solve? In its last 2 s it leaves out
            fallbacks, and its outcome may be that of an earlier attempt; one
            that shares its time among stages returns before the limit."""
            rest = left()
            late = rest is not None and rest < 2.0
            return late or result.get("__outcome__") == SolveOutcome.TIMEOUT

        with _other_starts.Race(spec, self.network, settings, request, timeout) as race:
            sol: dict[str, Any] = {}
            saved: dict[str, Any] = {}
            self._superseded = lambda: race.solved
            try:
                sol = usual(timeout)
                # A root the checks refused is not a failed search: other
                # starts tend to find it again.
                if sol.get("__success__", False) or sol.get("__converged__", False):
                    return sol
                saved = self._snapshot_solve_state()
                sol = self._retry_legacy_tees_forward(sol, left(), method, options, use_jac)
                if sol.get("__success__", False):
                    return sol
                saved = self._snapshot_solve_state()
            except _Superseded:
                pass
            finally:
                self._superseded = _never
            usual_cut = cut(sol)
            why = str(sol.get("__message__", "had not ended yet")).strip()
            self._build_x0()  # the unknowns' names, wherever the usual solve ended
            outcomes: list[_other_starts.Outcome] = []
            for outcome in race.outcomes():
                outcomes.append(outcome)
                if outcome.x is None:
                    continue
                rest = left()
                found: dict[str, Any] = {}
                if outcome.names == self.unknown_names:
                    found = self.solve(
                        method=method,
                        # It starts at the solution: a few evaluations.
                        timeout=None if rest is None else max(rest, 5.0),
                        options=options,
                        use_jac=use_jac,
                        x0=outcome.x,
                        auto_retry=False,
                    )
                if found.get("__success__", False):
                    found["__message__"] = (
                        f"{str(found.get('__message__', '')).strip()} [solved from another "
                        f"start: {_other_starts.label(outcome.name)}; the usual solve: "
                        f"{why[:120]}]"
                    )
                    self._keep_caught(sol, found)
                    found["__other_starts__"] = _other_starts.summary(outcomes)
                    return found
                outcome.status = "failed"
                if sol:
                    self._restore_solve_state(saved)
                    continue
                # It had ended the usual solve, for a solution that does not
                # hold here: that solve after all, before any other start.
                rest = left()
                sol = usual(None if rest is None else max(rest, 1.0))
                if sol.get("__success__", False) or sol.get("__converged__", False):
                    return sol
                why = str(sol.get("__message__", "")).strip()
                saved = self._snapshot_solve_state()
                usual_cut = cut(sol)
        if race.unavailable:
            sol["__message__"] = f"{why} [no other starts: {race.unavailable}]"
        else:
            tried = sum(o.status != "not_tried" for o in outcomes)
            sol["__message__"] = (
                f"{why} [{tried} of {len(outcomes)} other starts tried, none solved it]"
            )
        sol["__more_time_may_help__"] = usual_cut or any(o.status != "failed" for o in outcomes)
        sol["__other_starts__"] = _other_starts.summary(outcomes)
        return sol

    def _bc_ramp_retry(
        self,
        failed: dict[str, Any],
        method: str,
        timeout: float | None,
        options: dict[str, Any] | None,
        use_jac: bool,
        t0: float,
    ) -> dict[str, Any]:
        """Last retry of a failed cold solve (#642): continuation in the
        boundary conditions. At lam every PressureBoundary sits at
        Pm + lam (Pt - Pm), Pm the mean of their Pt, and every
        MassFlowBoundary m_dot and user EnergyBoundary Q / fraction at lam
        times its own. The gentle end (BC_RAMP_LAM0, halved down to
        BC_RAMP_LAM_MIN until it solves) is solved cold with the usual
        retries; lam then rises, each solve warm-started from the last root,
        the step doubling after a solve (at most 0.5) and halving after a
        failure. The lam = 1 solve is a plain warm solve with every physical
        check. The boundaries are restored whatever happens.

        Complementary to the Newton homotopy: that one starts from the cold
        guess, a state with flow; this one from a network with almost no
        drive, which is easy for some networks and is itself the hard
        near-zero-drive regime for others (15 of the 21 random draws it did
        not rescue have no gentle end that solves).
        """
        pbs = [n for n in self.network.nodes.values() if isinstance(n, PressureBoundary)]
        # A FuelBoundary's flow is an unknown (#892), not a drive to ramp.
        mfbs = [
            n
            for n in self.network.nodes.values()
            if isinstance(n, MassFlowBoundary) and not isinstance(n, FuelBoundary)
        ]
        ebs = [
            eb
            for n in self.network.nodes.values()
            for eb in (getattr(n, "energy_boundaries", None) or [])
        ]
        if not pbs and not mfbs:
            return failed
        pt0 = [float(n.Pt) for n in pbs]
        m0 = [float(n.m_dot) for n in mfbs]
        q0 = [(float(eb.Q), float(eb.fraction)) for eb in ebs]
        pm = float(np.mean(pt0)) if pt0 else 0.0

        def set_lam(lam: float) -> None:
            for n, pt in zip(pbs, pt0, strict=True):
                n.Pt = pt if lam >= 1.0 else pm + lam * (pt - pm)
            for n, m in zip(mfbs, m0, strict=True):
                n.m_dot = m if lam >= 1.0 else lam * m
            for eb, (q, f) in zip(ebs, q0, strict=True):
                eb.Q, eb.fraction = (q, f) if lam >= 1.0 else (lam * q, lam * f)

        def left() -> float | None:
            return None if timeout is None else timeout - (time.time() - t0)

        saved = self._snapshot_solve_state()
        x: np.ndarray | None = None
        lam_ok, lam, step, solves = 0.0, BC_RAMP_LAM0, BC_RAMP_LAM0, 0
        self._in_bc_ramp = True
        try:
            while solves < BC_RAMP_MAX_SOLVES:
                remaining = left()
                if remaining is not None and remaining < 0.5:
                    break
                set_lam(lam)
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore")
                        r = (
                            self.solve(
                                method=method, timeout=remaining, options=options, use_jac=use_jac
                            )
                            if x is None
                            else self.solve(
                                method=method,
                                timeout=remaining,
                                options=options,
                                use_jac=use_jac,
                                x0=x,
                            )
                        )
                except _STATE_EXCEPTIONS:
                    r = {}
                solves += 1
                if r.get("__success__", False) and r.get("__x_solution__") is not None:
                    x, lam_ok = np.asarray(r["__x_solution__"], dtype=float), lam
                    if lam >= 1.0:
                        r["__message__"] = (
                            f"{str(r.get('__message__', '')).strip()} [boundary-condition "
                            f"ramp in {solves} solves after the cold solve and its retries "
                            f"failed: {str(failed.get('__message__', '')).strip()[:120]}]"
                        )
                        return r
                    step = min(2.0 * step, 0.5)
                    lam = min(1.0, lam + step)
                elif x is None:
                    lam *= 0.5  # an even gentler cold start
                    if lam < BC_RAMP_LAM_MIN:
                        break
                else:
                    step *= 0.5
                    if step < BC_RAMP_LAM_MIN:
                        break
                    lam = lam_ok + step
        finally:
            set_lam(1.0)
            self._in_bc_ramp = False
        self._restore_solve_state(saved)
        return failed

    def _newton_homotopy_retry(
        self,
        failed: dict[str, Any],
        method: str,
        timeout: float | None,
        options: dict[str, Any] | None,
        use_jac: bool,
        t0: float,
    ) -> dict[str, Any]:
        """Last retry of a failed cold solve (#642): a Newton homotopy from the
        cold guess x0, H(x, lam) = F(x) - (1 - lam) F(x0).

        At lam = 0 the guess itself is the root -- a state WITH flow, unlike a
        ramp of the boundary pressures, which starts at zero drive and had no
        solution to start from in 13 of 23 failed random draws. lam rises
        adaptively (doubling after a solved step, halving after a failed one,
        down to 1/128), each step warm-started from the last; the lam = 1 step
        is a plain solve with every physical check. It rescued 9 of those 23
        draws (the pressure ramp 7). It cannot help where the Jacobian at x0
        is itself singular -- the solve then stalls at lam ~ 0, and it stops
        once no step from the guess has succeeded down to 1/16. It runs for at
        most ``homotopy_budget`` seconds within the caller's time left (default
        NEWTON_HOMOTOPY_BUDGET; None: all of the time left).
        """
        left0 = None if timeout is None else timeout - (time.time() - t0)
        if left0 is not None and left0 < 1.0:
            return failed
        cap = self.homotopy_budget
        if left0 is None:
            budget = NEWTON_HOMOTOPY_BUDGET if cap is None else cap
        else:
            budget = left0 if cap is None else min(left0, cap)
        h_t0 = time.time()
        try:
            x0 = self._build_x0()
            F0 = np.asarray(self._residuals(x0), dtype=float).copy()
        except _STATE_EXCEPTIONS:
            return failed
        if not np.all(np.isfinite(F0)):
            return failed
        x, lam_ok, step = x0, 0.0, 0.25
        # A failed homotopy leaves the solver as the cold solve left it: its
        # last iterate and diagnostics describe the attempt that is returned.
        saved = self._snapshot_solve_state()
        self._in_rescue = True
        try:
            while step >= 1.0 / 128:
                left = budget - (time.time() - h_t0)
                # No step at all from the guess: its Jacobian is singular
                # there, which no homotopy can fix.
                if left < 0.5 or (lam_ok == 0.0 and step < 1.0 / 16):
                    break
                lam = min(1.0, lam_ok + step)
                self._homotopy_offset = None if lam >= 1.0 else (1.0 - lam) * F0
                try:
                    r = self._solve_flow_retries(
                        method=method,
                        timeout=left,
                        options=options,
                        use_jac=use_jac,
                        x0=x,
                        init_strategy="default",
                        lambda_steps=None,
                        auto_retry=False,
                    )
                except _STATE_EXCEPTIONS:
                    r = {}
                ok = bool(r.get("__success__") if lam >= 1.0 else r.get("__converged__"))
                if ok and r.get("__x_solution__") is not None:
                    x, lam_ok = np.asarray(r["__x_solution__"], dtype=float), lam
                    if lam >= 1.0:
                        r["__message__"] = (
                            f"{str(r.get('__message__', '')).strip()} [Newton homotopy from "
                            "the cold guess after the cold solve and its retries failed: "
                            f"{str(failed.get('__message__', '')).strip()[:120]}]"
                        )
                        return self._with_caught(r)
                    step = min(2.0 * step, 0.5)
                else:
                    step *= 0.5
        finally:
            self._homotopy_offset = None
            self._in_rescue = False
        self._restore_solve_state(saved)
        return failed

    def _wall_free_seed(
        self, method: str, timeout: float | None, use_jac: bool
    ) -> np.ndarray | None:
        """This network's solution with its walls switched off, ordered as
        this solver's unknowns; ``None`` when it fails or the unknowns differ."""
        net = self.network
        net.thermal_coupling_enabled = False
        try:
            seed_solver = NetworkSolver(net)
            seed_solver.raise_internal_errors = self.raise_internal_errors
            seed_solver._stall_handover = self._stall_handover
            seed_solver._superseded = self._superseded
            # Of the same network: a search of its own would move the
            # references under the one that runs (#1693).
            seed_solver._in_reference_swap = getattr(self, "_in_reference_swap", False)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                r = seed_solver.solve(method=method, timeout=timeout, use_jac=use_jac)
        finally:
            net.thermal_coupling_enabled = True
        for rec in r.get("__caught_exceptions__", []):
            if len(self._caught_exceptions) < _MAX_CAUGHT_RECORDS:
                self._caught_exceptions.append({**rec, "phase": f"wall_free_seed:{rec['phase']}"})
        self._caught_count += int(r.get("__caught_exception_count__", 0))
        if not r.get("__success__", False):
            return None
        by_name = dict(zip(seed_solver.unknown_names, r["__x_solution__"], strict=True))
        if set(by_name) != set(self.unknown_names):
            return None
        return np.array([by_name[k] for k in self.unknown_names], dtype=float)

    def _no_pressure_driving_potential(self) -> bool:
        """True when the boundaries cannot drive flow by a pressure difference:
        every ``PressureBoundary`` is at the same total pressure and no
        ``MassFlowBoundary`` imposes a flow. A heat source can still drive flow,
        so the zero-flow retry this gates stays self-validating (accepted only
        on convergence); this only keeps that retry off ordinary failed solves
        that plainly have a driving potential."""
        pressures: list[float] = []
        for node in self.network.nodes.values():
            # A fuel controller imposes a flow: its unknown is ln(m_dot), a
            # positive flow by construction. Its m_dot is not read: it is the
            # given value, not this solve's flow (#1163, #1460), and exp()
            # underflows to 0 below ln m_dot -745.
            if isinstance(node, FuelBoundary):
                return False
            if isinstance(node, MassFlowBoundary) and abs(float(node.m_dot)) > 0.0:
                return False
            if isinstance(node, PressureBoundary):
                pressures.append(float(node.Pt))
        if not pressures:
            return False
        lo, hi = min(pressures), max(pressures)
        return (hi - lo) <= 1e-6 * max(abs(hi), abs(lo), 1.0)

    def _zero_flow_seed(self) -> np.ndarray | None:
        """The default initial guess with every flow unknown set to zero.

        ``None`` if the network has no flow unknowns (nothing to seed)."""
        x0 = np.array(self._build_x0(), dtype=float)
        touched = False
        for i, name in enumerate(self.unknown_names):
            if name.endswith(".m_dot"):
                x0[i] = 0.0
                touched = True
        return x0 if touched else None

    def _zero_flow_retry(
        self,
        method: str,
        timeout: float | None,
        t0: float,
        options: dict[str, Any] | None,
        use_jac: bool,
        primary: dict[str, float],
    ) -> dict[str, float] | None:
        """Retry a failed cold solve from an all-zero-flow seed.

        Returns the retry only if it genuinely converges (so a network that
        actually carries flow, where zero flow leaves a non-zero residual, is
        never reported as zero flow); otherwise ``None`` and the primary's
        diagnostics are restored. Cheap: on the zero-flow solution it lands in a
        step or two, and on any other network it fails fast."""
        seed = self._zero_flow_seed()
        if seed is None:
            return None
        remaining = None
        if timeout is not None:
            # A couple of seconds is plenty to confirm |F|=0 at the seed; grant
            # that floor even if the primary used the budget (the backend's hard
            # deadline has its own buffer on top).
            remaining = max(timeout - (time.time() - t0), 2.0)
        saved = self._snapshot_solve_state()
        retry = self._solve_impl(
            method=method, timeout=remaining, options=options, use_jac=use_jac, x0=seed
        )
        if retry.get("__success__", False):
            primary_msg = str(primary.get("__message__", "")).strip()
            retry["__message__"] = (
                "Converged to zero flow after the initial attempt failed "
                f"({primary_msg[:120]}): the network has no net driving potential."
            )
            return retry
        self._restore_solve_state(saved)
        return None

    def _solve_either_turn(self, timeout: float | None, **kw: Any) -> dict[str, Any]:
        """``_solve_impl``, and where it fails on a network with a fraction loss
        that jumps at zero flow, again with that loss's row as the plain blend
        of its two directions. The two have the same solutions and fail on
        different networks: with the drop a little short of the loss's, the
        first tells a loss that flows less than its step to stop, and the
        blend says nothing about the flow of one that has to (#1578)."""
        losses = [e for e in self.network.elements.values() if isinstance(e, PressureLossElement)]
        if not losses or getattr(self, "_homotopy_offset", None) is not None:
            # A homotopy step's offset is the first form's.
            return self._solve_impl(timeout=timeout, **kw)

        def emit(caught: list[warnings.WarningMessage]) -> None:
            for w in caught:
                warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)

        # Each attempt's warnings are held back: those of the one returned count.
        t0 = time.time()
        try:
            with warnings.catch_warnings(record=True) as first_warnings:
                warnings.simplefilter("always")
                sol = self._solve_impl(timeout=timeout, **kw)
        except Exception:
            emit(first_warnings)
            raise
        left = None if timeout is None else timeout - (time.time() - t0)
        if (
            sol.get("__success__", False)
            or (left is not None and left < 0.5)
            # Only now: a loss has its area once the first attempt resolved it.
            or not any(e.unanchored_fraction for e in losses)
        ):
            emit(first_warnings)
            return sol
        saved = self._snapshot_solve_state()
        caught, n_caught = list(self._caught_exceptions), self._caught_count
        again: dict[str, Any] = {}
        self._plain_loss_turn = True
        try:
            with warnings.catch_warnings(record=True) as second_warnings:
                warnings.simplefilter("always")
                again = self._solve_impl(timeout=left, **kw)
        except _STATE_EXCEPTIONS:
            again = {}  # the first attempt's failure stands
        finally:
            self._plain_loss_turn = False
        if again.get("__success__", False):
            emit(second_warnings)
            self._keep_caught(sol, again)
            again["__message__"] = (
                "Converged with the other form of a fraction loss's zero-flow turn (the same "
                f"solutions, #1578) after the first failed ({str(sol.get('__message__', ''))[:120]})."
            )
            return again
        self._restore_solve_state(saved)
        self._caught_exceptions, self._caught_count = caught, n_caught
        emit(first_warnings)
        return sol

    def _solve_flow_retries(
        self,
        method: str,
        timeout: float | None,
        options: dict[str, Any] | None,
        use_jac: bool,
        x0: np.ndarray | None,
        init_strategy: str,
        lambda_steps: list[float] | None,
        auto_retry: bool,
    ) -> dict[str, float]:
        """The cold solve with its warm-start auto-retry (see solve).

        A network with compressible elements retries from the incompressible
        proxy; one that is incompressible throughout retries from the
        compressible proxy (#588) -- the same root at low Mach, reached from
        the other side.
        """
        has_compressible = bool(self._compressible_element_overrides())
        all_incompressible = not has_compressible and bool(self._incompressible_element_ids())
        retry_applicable = (
            auto_retry
            and x0 is None
            and init_strategy in ("default", "analytical_pt_prop")
            and (has_compressible or all_incompressible)
        )
        if not retry_applicable:
            return self._solve_either_turn(
                method=method,
                timeout=timeout,
                options=options,
                use_jac=use_jac,
                x0=x0,
                init_strategy=init_strategy,
                lambda_steps=lambda_steps,
            )

        _t0 = time.time()
        # A gap fed at both ends above its supply (#1610): the attempts below
        # solve it where its two flows meet inside, or crawl on for as long as
        # they may. They stop early, and the climb goes next.
        climbing = self._in_gap_climb
        low_ends = self._low_gap_ends()  # none in a climb's first step
        max_evals = GAP_ATTEMPT_MAX_EVALS if climbing or low_ends else None
        warm_seeded = warm_ran = False
        # Warm-start proxy roots the second-law check refused, for the
        # failure message (_proxy_refusal_note).
        self._proxy_refusals = []
        if (
            init_strategy == "default"
            and has_compressible
            and any(getattr(e, "prefers_warm_start", False) for e in self.network.elements.values())
        ):
            # Elements that converge slowly from the cold start declare it
            # (#706): try the outlet-referenced warm start first, and fall
            # back to the cold path below, with its own auto-retry, only if
            # it fails. Its warnings are held back the same way.
            warm_timeout = None if timeout is None else 0.5 * timeout
            with warnings.catch_warnings(record=True) as warm_warnings:
                warnings.simplefilter("always")
                warm = self._solve_impl(
                    method=method,
                    timeout=warm_timeout,
                    options=options,
                    use_jac=use_jac,
                    x0=None,
                    init_strategy="outletref_warmstart",
                    lambda_steps=lambda_steps,
                    cold_without_seed=False,
                    max_evals=max_evals,
                )
            if warm.get("__success__", False):
                for w in warm_warnings:
                    warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
                return warm
            # Its proxy converged: the outlet-referenced retry below would
            # solve from that same seed again (#1018: 7 s of a 25 s solve).
            warm_seeded = bool(getattr(self, "_outletref_seeded", False))
            warm_ran = True
            if timeout is not None:
                timeout = max(timeout - (time.time() - _t0), 0.0)
            _t0 = time.time()
        # Junction (MultiPortChamberBase) networks reserve budget for the
        # retry up front: their cold path has slow pockets the seeded retry
        # rescues (see solve). Any other network keeps its whole budget for
        # the cold attempt, which is what converges it nearly always, and
        # retries only in the time left (#585).
        split_budget = any(
            isinstance(e, MultiPortChamberBase) for e in self.network.elements.values()
        )
        primary_timeout = 0.4 * timeout if timeout is not None and split_budget else timeout
        # The cold attempt's warnings are held back: its "did not converge"
        # is not the outcome when the seeded retry runs (a coupled combustor
        # liner warned on every operating point the retry then converged).
        with warnings.catch_warnings(record=True) as primary_warnings:
            warnings.simplefilter("always")
            sol = self._solve_either_turn(
                method=method,
                timeout=primary_timeout,
                options=options,
                use_jac=use_jac,
                x0=None,
                init_strategy=init_strategy,
                lambda_steps=lambda_steps,
                # The rules by the clock free time for the outlet-referenced
                # start. Behind it they cost a slow machine the only path
                # left: a bleeding liner needs 105 evaluations, 3 s here and
                # over 5 s without progress on a CI runner (#1640).
                stall_clock=not warm_ran,
                max_evals=max_evals,
            )

        def replay(retrying: bool) -> dict[str, float]:
            for w in primary_warnings:
                if retrying and "did not converge" in str(w.message):
                    continue
                warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
            return sol

        if sol.get("__success__", False):
            return replay(retrying=False)
        left = None if timeout is None else timeout - (time.time() - _t0)
        if not split_budget and left is not None and left <= 0.0:
            return replay(retrying=False)
        if low_ends and not self._gap_climb_failed:
            climbed = self._solve_gap_climb(
                low_ends, method, None if left is None else 0.5 * left, options, use_jac
            )
            if climbed is not None:
                replay(retrying=True)
                return climbed
            # Not again in a later stage of this solve: it took as long, and
            # brought none of the arrays that solve.
            self._gap_climb_failed = True
            left = None if timeout is None else timeout - (time.time() - _t0)
            if left is not None and left <= 0.0:
                return replay(retrying=False)
        if climbing:
            return replay(retrying=False)  # its first step: solved cold, or not at all

        primary_norm = sol.get("__final_norm__")
        primary_msg = str(sol.get("__message__", "")).strip()
        # A primary that converged but was refused (outcome INCONSISTENT: a
        # second-law root, no cooling path, ...) still gets the retry -- it can
        # reach another root -- but its message already says "Converged, but
        # ...": the retry's notes must not call it a failed solve.
        primary_converged = bool(sol.get("__converged__", False))
        primary_what = "converged to a refused root" if primary_converged else "solve failed"
        warnings.warn(
            f"Cold '{init_strategy}' {primary_what} (|F|={primary_norm:.3e}); "
            + (
                "auto-retrying from a compressible warm start"
                if all_incompressible
                else "auto-retrying from an outlet-referenced incompressible warm start"
            )
            + ". Pass auto_retry=False to disable.",
            RuntimeWarning,
            stacklevel=3,
        )
        # Heavy networks (high Re, thermal surfaces) can need tens of
        # seconds even for the incompressible proxy (observed 35 s on a
        # 16 kg/s 20 bar 5-tee net), so give it up to 60 s / 30% of budget.
        proxy_timeout = 60.0 if timeout is None else max(min(0.3 * timeout, 60.0), 10.0)
        if not split_budget and left is not None:
            proxy_timeout = min(proxy_timeout, 0.5 * left)
        _primary_state = self._snapshot_solve_state()
        if all_incompressible:
            seed_x0 = self._compressible_seed(use_jac=use_jac, timeout=proxy_timeout)
            if seed_x0 is None:
                self._restore_solve_state(_primary_state)
                if not primary_converged:
                    sol["__message__"] = (
                        f"{primary_msg} [compressible warm-start auto-retry "
                        "skipped: the compressible proxy solve did not converge]"
                    )
                return replay(retrying=False)
            _seed_kind = "compressible"
        elif warm_ran:
            seed_x0 = None  # tried first, above: on to the inlet-referenced seed
        else:
            seed_x0 = self._outlet_ref_incompressible_seed(use_jac=use_jac, timeout=proxy_timeout)
            _seed_kind = "outlet-referenced"
        if seed_x0 is None:
            # The outlet-referenced system is stiffer and can time out where
            # the classic inlet-referenced proxy solves in a handful of
            # evaluations; its (coarser) seed still rescues heavy MFB-driven
            # networks, so fall back to it before giving up.
            seed_x0 = self._outlet_ref_incompressible_seed(
                use_jac=use_jac, timeout=proxy_timeout, p_ref="inlet"
            )
            _seed_kind = (
                "inlet-referenced (the outlet-referenced warm start ran first)"
                if warm_seeded
                else "inlet-referenced (outlet-ref proxy did not converge)"
            )
        if seed_x0 is None:
            # Restore the primary attempt's state -- the failed proxy
            # solves overwrote it, and we are returning the primary result.
            self._restore_solve_state(_primary_state)
            # Skipped only matters to a solve that did not converge; on a
            # refused root it read as "did not converge" after "Converged,
            # but ..." (the no-cooling-path refusal, #998).
            if not primary_converged:
                sol["__message__"] = f"{primary_msg} [incompressible warm-start auto-retry " + (
                    "skipped: the outlet-referenced warm start ran first and "
                    "the inlet-referenced proxy solve did not converge]"
                    if warm_seeded
                    else "skipped: neither the outlet- nor the inlet-referenced "
                    "proxy solve converged]"
                )
            sol["__message__"] = self._with_proxy_refusal_note(sol.get("__message__", ""))
            return replay(retrying=False)

        remaining = None
        if timeout is not None:
            # The proxy took at most half of what was left, so the seeded
            # retry keeps at least the other half.
            floor = 0.3 * timeout if split_budget else 0.0
            remaining = max(timeout - (time.time() - _t0), floor)
        replay(retrying=True)
        retry_sol = self._solve_impl(
            method=method,
            timeout=remaining,
            options=options,
            use_jac=use_jac,
            x0=seed_x0,
            init_strategy="default",
        )
        # Stamp what actually ran so the GUI badge and headless tooling
        # report the effective strategy.
        _diag = getattr(self, "_diagnostic_data", None)
        if isinstance(_diag, dict):
            _ssu = _diag.get("solver_settings_used")
            if isinstance(_ssu, dict):
                _ssu["init_strategy"] = (
                    "compressible_warmstart"
                    if _seed_kind == "compressible"
                    else "outletref_warmstart"
                    if _seed_kind.startswith("outlet")
                    else "inletref_warmstart"
                )
                _ssu["auto_retry"] = True
        if retry_sol.get("__success__", False):
            proxy = (
                "compressible" if _seed_kind == "compressible" else f"{_seed_kind} incompressible"
            )
            retry_sol["__message__"] = (
                f"Converged via {proxy} warm-start "
                f"auto-retry after the '{init_strategy}' attempt "
                f"{'reached a refused root' if primary_converged else 'failed'} "
                f"({primary_msg[:120]})."
            )
            return retry_sol
        primary_end = (
            "converged to a refused root"
            if primary_converged
            else f"failed at |F|={primary_norm:.3e}"
        )
        retry_sol["__message__"] = (
            f"{str(retry_sol.get('__message__', '')).strip()} "
            f"[{_seed_kind} warm-start auto-retry; the primary "
            f"'{init_strategy}' attempt {primary_end} "
            f"with: {primary_msg[:120]}]"
        )
        retry_sol["__message__"] = self._with_proxy_refusal_note(retry_sol["__message__"])
        # Neither attempt converged, so hand back whichever got closer. The
        # retry used to be returned unconditionally, which could replace a
        # near-miss with something far worse and still warn that the best
        # iterate was being returned.
        retry_norm = retry_sol.get("__final_norm__")
        if (
            primary_norm is not None
            and retry_norm is not None
            and float(retry_norm) > float(primary_norm)
        ):
            self._restore_solve_state(_primary_state)
            sol["__message__"] = (
                f"{primary_msg} [{_seed_kind} warm-start auto-retry also "
                f"failed, at |F|={float(retry_norm):.3e}, so the closer "
                f"primary result is returned]"
                if not primary_converged
                else f"{primary_msg} [{_seed_kind} warm-start auto-retry found "
                f"no admissible root either (|F|={float(retry_norm):.3e})]"
            )
            sol["__message__"] = self._with_proxy_refusal_note(sol["__message__"])
            return sol
        return retry_sol

    def _record_proxy_refusal(self, kind: str, proxy_sol: dict[str, Any]) -> None:
        """Keep a warm-start proxy root the second-law check refused (the
        root converged, its __second_law_failures__ name the elements) for
        the solve's failure message: a refused proxy is otherwise reported
        as one that "did not converge"."""
        bad = list(proxy_sol.get("__second_law_failures__", []) or [])
        if not bad or bool(proxy_sol.get("__success__", False)):
            return
        verdicts = proxy_sol.get("__second_law__", {}) or {}
        worst = {
            eid: float((verdicts.get(eid) or {}).get("sigma_norm_high", math.nan)) for eid in bad
        }
        refusals = getattr(self, "_proxy_refusals", None)
        if refusals is None:
            refusals = self._proxy_refusals = []
        refusals.append((kind, worst))

    def _with_proxy_refusal_note(self, message: str) -> str:
        """``message`` with the warm-start proxy roots the second law refused
        (each element and its sigma_norm_high). A duct-fed hole among them
        is a channel with side-stream stations: the check grants Bassett's
        straight-run regain there (#1635), so what it refuses is a recovery
        beyond it (as the reversed-flow excess #1178 removed)."""
        refusals = getattr(self, "_proxy_refusals", None) or []
        if not refusals:
            return message
        parts = []
        duct_fed = False
        for kind, worst in refusals:
            els = ", ".join(f"{eid} (sigma_norm {s:+.2e})" for eid, s in worst.items())
            parts.append(
                f"the {kind} incompressible proxy root was refused by the second law at {els}"
            )
            for eid in worst:
                el = self.network.elements.get(eid)
                chain = getattr(el, "_hole_cd", None)
                duct_fed = (
                    duct_fed
                    or bool(getattr(chain, "duct_fed", False))
                    or isinstance(el, CrossflowSegmentElement)
                )
        note = "; ".join(parts)
        if duct_fed:
            note += (
                ": a channel with side-stream stations, which at this root gains total "
                "pressure beyond what its bled gas explains (#1125, #1635)"
            )
        return f"{str(message).strip()} [{note}]"

    def _incompressible_element_ids(self) -> list[str]:
        """Elements running the incompressible form of a two-regime closure."""
        return [
            eid
            for eid, e in self.network.elements.items()
            if getattr(e, "regime", None) == "incompressible"
        ]

    def _compressible_seed(self, use_jac: bool = True, timeout: float = 30.0) -> np.ndarray | None:
        """Solve the network with its incompressible elements compressible.

        The mirror of the incompressible proxy, for a network that is
        incompressible throughout: at low Mach the two regimes share their
        root to O(Ma^2) (#588), so the compressible solution is a near-root
        of the incompressible system -- and its mass-flow residual forms
        converge from cold starts where the pressure-drop forms stall (a jet
        pump behind an incompressible pipe sat at zero entrainment from every
        cold seed, and converged in a few steps from the compressible root).
        Returns the solution vector, or ``None`` when the proxy fails.
        """
        ids = self._incompressible_element_ids()
        if not ids:
            return None
        seed: np.ndarray | None = None
        # Each element may ask for proxy-only settings (the ejector takes its
        # wider anchor window); restored with the regime below.
        saved: list[tuple[Any, str, Any]] = []
        try:
            for eid in ids:
                el = self.network.elements[eid]
                overrides = getattr(el, "compressible_proxy_overrides", None)
                for attr, value in (overrides() if callable(overrides) else {}).items():
                    saved.append((el, attr, getattr(el, attr)))
                    setattr(el, attr, value)
                el.regime = "compressible"
            self.network.resolve_all_topology()
            # Started as a plain compressible solve would be (cold-start
            # auto-upgrades included): that is the solve known to converge.
            proxy_sol = self._solve_impl(
                method="hybr",
                timeout=timeout,
                use_jac=use_jac,
                x0=None,
                init_strategy="default",
            )
            if bool(proxy_sol.get("__success__", False)):
                candidate = getattr(self, "_last_x", None)
                if candidate is not None:
                    seed = np.asarray(candidate, dtype=float)
        except Exception as e:
            warnings.warn(
                f"Compressible proxy solve raised; skipping warm-start auto-retry: {e}",
                RuntimeWarning,
                stacklevel=2,
            )
            seed = None
        finally:
            for eid in ids:
                self.network.elements[eid].regime = "incompressible"
            for el, attr, value in saved:
                setattr(el, attr, value)
            self.network.resolve_all_topology()
        return seed

    def _outlet_ref_incompressible_seed(
        self,
        use_jac: bool = True,
        timeout: float = 30.0,
        p_ref: str = "outlet",
    ) -> np.ndarray | None:
        """Solve the incompressible proxy; return its solution vector.

        Temporarily flips every compressible element to its incompressible
        fallback regime and sets ``_incompressible_p_ref = p_ref`` on all
        channel/orifice elements. ``p_ref='outlet'`` (default) evaluates
        densities at the downstream static -- the seed that tracks the
        compressible solution best; ``p_ref='inlet'`` is the classic,
        easier-to-solve proxy used as a fallback. Returns the proxy
        solution vector for use as a compressible warm start, or ``None``
        when the proxy fails.
        """
        overrides = self._compressible_element_overrides()
        if not overrides:
            return None
        original_regimes = {
            elem_id: getattr(self.network.elements[elem_id], "regime", None)
            for elem_id in overrides
        }
        ref_elems = [
            e
            for e in self.network.elements.values()
            if isinstance(e, (ChannelElement, OrificeElement))
        ]
        # Restored as found (absent stays absent), not to "inlet": a proxy
        # nested inside another would otherwise reset the outer one's
        # reference for the rest of its solve.
        _absent = object()
        started = time.time()
        # A chain's stations once more, now at their moving gas's density
        # (``CrossflowSegmentElement._station_at_T0``): closer to the
        # compressible root. In one step from cold it is less robust.
        chains = [
            self.network.elements[eid]
            for eid in overrides
            if isinstance(self.network.elements[eid], CrossflowSegmentElement)
        ]
        original_p_ref = {e.id: e.__dict__.get("_incompressible_p_ref", _absent) for e in ref_elems}
        seed: np.ndarray | None = None
        try:
            for elem_id, fallback_regime in overrides.items():
                self.network.elements[elem_id].regime = fallback_regime
            for e in ref_elems:
                e._incompressible_p_ref = p_ref
            for e in chains:
                e._stands_in = True
            self.network.resolve_all_topology()
            self._in_warmstart_proxy = True
            # No maxfev cap: the outlet-referenced system is stiffer than
            # the classic inlet-referenced one (couples pressures through
            # the downstream density) and can need a few hundred cheap
            # incompressible evaluations. A tight timeout would push the
            # solve into the slower LM fallback phase and starve it.
            proxy_sol = self._solve_impl(
                method="hybr",
                timeout=timeout,
                use_jac=use_jac,
                x0=None,
                init_strategy="default",
            )
            if bool(proxy_sol.get("__success__", False)):
                candidate = getattr(self, "_last_x", None)
                if candidate is not None:
                    seed = np.asarray(candidate, dtype=float)
            else:
                self._record_proxy_refusal(f"{p_ref}-referenced", proxy_sol)
            if seed is not None and chains:
                seed = self._seed_with_moving_stations(
                    chains, seed, use_jac, timeout - (time.time() - started)
                )
        except Exception as e:
            warnings.warn(
                "Outlet-referenced incompressible proxy solve raised; "
                f"skipping warm-start auto-retry: {e}",
                RuntimeWarning,
                stacklevel=2,
            )
            seed = None
        finally:
            self._in_warmstart_proxy = False
            for e in chains:
                e.__dict__.pop("_stands_in", None)
            for elem_id, regime in original_regimes.items():
                self.network.elements[elem_id].regime = regime
            for e in ref_elems:
                was = original_p_ref[e.id]
                if was is _absent:
                    e.__dict__.pop("_incompressible_p_ref", None)
                else:
                    e._incompressible_p_ref = was
            self.network.resolve_all_topology()
        return seed

    def _seed_with_moving_stations(
        self, chains: list[Any], seed: np.ndarray, use_jac: bool, timeout: float
    ) -> np.ndarray:
        """The proxy's second step, in what is left of its time: ``seed``
        solved on with the chains' stations at their moving gas's density.
        ``seed`` itself where that fails, raises or has no time."""
        if timeout <= 0.0:
            return seed
        for e in chains:
            e._stations_moving = True
        try:
            nearer = self._solve_impl(
                method="hybr", timeout=timeout, use_jac=use_jac, x0=seed.copy()
            )
            if bool(nearer.get("__success__", False)):
                return np.asarray(self._last_x, dtype=float)
        except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError):
            pass  # a better start only: the one it had is good
        finally:
            for e in chains:
                del e._stations_moving
        return seed

    def _solve_impl(
        self,
        method: str = "hybr",
        timeout: float | None = None,
        options: dict[str, Any] | None = None,
        use_jac: bool = True,
        x0: np.ndarray | None = None,
        init_strategy: Literal[
            "default",
            "outletref_warmstart",
            "homotopy",
            "analytical_pt_prop",
        ] = "default",
        lambda_steps: list[float] | None = None,
        *,
        cold_without_seed: bool = True,
        stall_clock: bool = True,
        max_evals: int | None = None,
    ) -> dict[str, float]:
        """
        Single solve attempt (no auto-retry). See ``solve`` for the
        public entry point and argument semantics.

        Args:
            method: The scipy.optimize.root method to use.
            timeout: Maximum wall-clock time in seconds before stopping
                and returning the best iterate.
            options: Dictionary of solver options (e.g., maxiter, maxfev,
                xtol).
            use_jac: Whether to supply the analytical Jacobian to the
                solver (default True).
            x0: Optional initial guess vector.  When ``None`` (default),
                an initial guess is built automatically.  Pass a
                previous solution's ``_last_x`` for warm-starting
                parameter sweeps.
            init_strategy: Initialization strategy. ``default`` uses
                direct x0 construction; for networks containing a
                ``MultiPortChamberBase`` AND at least two
                ``PressureBoundary`` nodes it auto-upgrades to
                ``analytical_pt_prop`` (32/32 vs 28/32 certified-root
                convergence on the 2026-07 inverse-design audit,
                ``tmp/mpce_audit_v2_runner.py``) -- pass another
                strategy or an explicit ``x0`` to opt out. The >= 2 PB
                requirement exists because the strategy's Pt
                propagation needs a boundary pressure gradient: on
                MFB-driven networks it seeds reversed channel m_dots
                from path-length artifacts.
                ``analytical_pt_prop`` seeds topology-aware initial
                guesses (channel Bernoulli m_dot + MPCE junction P_jct
                at the common port). ``outletref_warmstart`` solves the outlet-referenced
                incompressible proxy (densities at the DOWNSTREAM
                static; the auto-retry's seed) and warm-starts from it
                directly -- 16/16 same-root on branch topologies,
                11/16 on merge in the certified audit.
            lambda_steps: Optional list of mass flow scaling factors for
                ``init_strategy='homotopy'``. Defaults to 10 steps
                from 0.1 to 1.0.
            cold_without_seed: Whether ``outletref_warmstart`` goes on
                cold where its proxy fails (default), or returns.
            stall_clock: Whether the stall rules by the clock may end a
                cold attempt, beside the one by evaluations.
            max_evals: Evaluations after which the attempt ends, as at its
                time limit.
        """
        if method not in self.SUPPORTED_METHODS:
            raise ValueError(
                f"Method '{method}' is not supported. Supported methods are: {', '.join(self.SUPPORTED_METHODS)}"
            )

        if init_strategy not in (
            "default",
            "outletref_warmstart",
            "homotopy",
            "continuation",
            "analytical_pt_prop",
        ):
            raise ValueError(
                f"init_strategy must be one of: 'default', 'outletref_warmstart', "
                f"'homotopy', 'continuation', 'analytical_pt_prop'; got {init_strategy!r}."
            )

        options = {} if options is None else dict(options)

        # Normalise caller option names across methods.
        # scipy.root uses different names for the iteration limit:
        # - hybr: maxfev
        # - lm and quasi-Newton/fixed-point methods: maxiter
        # Translate before applying defaults to avoid stale duplicates.
        if method != "hybr" and "maxfev" in options:
            options.setdefault("maxiter", options.pop("maxfev"))

        # Ensure topology is resolved before solving
        self.network.resolve_all_topology()
        self.network.validate()

        # MPCE networks auto-upgrade the default initialization to the
        # analytical Pt-propagation seeds: on the certified inverse-design
        # audit (tmp/mpce_audit_v2_*, 2026-07-04) analytical_pt_prop
        # converged 32/32 to the certified root vs 28/32 for the plain
        # cold start, and was the fastest strategy overall. Explicitly
        # passing any other init_strategy (or an x0) opts out.
        # A warm-start proxy solve passes "default" and keeps the plain
        # cold start (flag below).
        # The upgrade additionally requires >= 2 PressureBoundary nodes:
        # the strategy's Pt propagation needs a boundary pressure
        # gradient to be meaningful. On MFB-driven networks with a
        # single PB, propagated per-node Pt differences are path-length
        # artifacts and the Bernoulli sign logic seeds REVERSED channel
        # m_dots, parking the first iterate inside the junctions'
        # soft-barrier region (observed on a real 5-tee GUI network:
        # |F(x0)| = 1.15e6 of pure penalty, hybr immediately stuck,
        # while the plain cold start converges in 16 evals).
        if (
            x0 is None
            and init_strategy == "default"
            and not getattr(self, "_in_warmstart_proxy", False)
        ):
            from .components import MultiPortChamberBase as _MPCElem

            _n_pb = sum(isinstance(n, PressureBoundary) for n in self.network.nodes.values())
            if _n_pb >= 2 and any(isinstance(e, _MPCElem) for e in self.network.elements.values()):
                init_strategy = "analytical_pt_prop"

        # analytical_pt_prop seeds channel m_dot + MPCE P_jct through the
        # regular _build_x0 path via self._init_overrides. _build_x0 reads
        # the dict once and clears it, so no cross-solve leakage.
        if x0 is None and init_strategy == "analytical_pt_prop":
            comps = self._flow_components()
            if len(comps) <= 1:
                _ref = self._infer_reference_state()
                self._init_overrides = self._propagate_analytical_pt_prop(_ref)
            else:
                # Per flow component, as _build_x0's reference state (#899).
                self._init_overrides = {}
                for node_ids, elem_ids in comps:
                    with self._component_view(node_ids, elem_ids):
                        self._init_overrides.update(
                            self._propagate_analytical_pt_prop(self._infer_reference_state())
                        )
        else:
            self._init_overrides = {}

        # Build initial guess to populate unknown_names early
        x0_auto = self._build_x0()
        self._init_overrides = {}
        if not self.unknown_names:
            return {
                "__success__": True,
                "__message__": "Network is empty or fully constrained (no unknowns).",
                "__iterations__": 0,
                "__converged__": True,
                "__consistent__": None,
                "__inconsistent_elements__": [],
                "__impossible__": [],
                "__outcome__": SolveOutcome.NO_UNKNOWNS,
                "__worst_residuals__": [],
            }

        # Set default iteration limit based on problem size (matches hybr's own default
        # of 200*(n+1)) now that we know n.  Applied after the early-return check so
        # the network can't be empty when we read len(unknown_names).
        _n_unk = len(self.unknown_names)
        _default_iters = max(500, 200 * (_n_unk + 1))
        if method == "hybr":
            options.setdefault("maxfev", _default_iters)
            # Reduce initial trust-region step bound (hybr default is 100).
            # Smaller steps prevent large oscillating Newton steps near
            # ill-conditioned Jacobians (e.g., compressible flow near choking).
            options.setdefault("factor", 10)
        else:
            options.setdefault("maxiter", _default_iters)

        warmstart_x0: np.ndarray | None = None
        if x0 is None and init_strategy == "outletref_warmstart":
            # Explicit selection of the auto-retry's seed: solve the
            # outlet-referenced incompressible proxy and warm-start the
            # compressible solve from it. Same budget formula as the
            # retry path. When the proxy fails, warn and proceed cold.
            _proxy_timeout = 60.0 if timeout is None else max(min(0.3 * timeout, 60.0), 10.0)
            warmstart_x0 = self._outlet_ref_incompressible_seed(
                use_jac=use_jac, timeout=_proxy_timeout
            )
            self._outletref_seeded = warmstart_x0 is not None
            if warmstart_x0 is None and not cold_without_seed:
                # The caller's cold attempt comes next.
                return {
                    "__success__": False,
                    "__outcome__": SolveOutcome.NO_PROGRESS.value,
                    "__message__": "The outlet-referenced proxy did not converge.",
                }
            if warmstart_x0 is None:
                warnings.warn(
                    "Outlet-referenced incompressible proxy did not converge. "
                    "Proceeding with default initialization.",
                    RuntimeWarning,
                    stacklevel=2,
                )

        if x0 is None and init_strategy == "homotopy":
            # Identify all MassFlowBoundary nodes and their target m_dot
            targets = {
                nid: node.m_dot
                for nid, node in self.network.nodes.items()
                if isinstance(node, MassFlowBoundary) and not isinstance(node, FuelBoundary)
            }

            if targets:
                # Sequential solve loop with increasing mass flow lambda.
                # Use more steps for better robustness near choking.
                if lambda_steps is None:
                    lambda_steps = [0.2, 0.4, 0.6, 0.8, 0.9, 1.0]

                current_x0 = None
                last_sol = {"__success__": False}
                # The whole ladder shares the caller's timeout as a
                # deadline. Previously each rung got the full budget, so
                # a slow ladder could run to ~6x the requested timeout --
                # blowing straight through the GUI's hard (soft + 10 s)
                # request timeout.
                _ladder_t0 = time.time()

                # The ramp writes the user's boundaries: restored however it
                # ends, or a rung that raised left them at a fraction of the
                # flow for every later start (#1163).
                try:
                    for lam in lambda_steps:
                        # Update boundaries
                        for nid, target_mdot in targets.items():
                            self.network.nodes[nid].m_dot = lam * target_mdot

                        # Solve intermediate step.
                        # Limit maxfev/maxiter for intermediate steps to stay fast.
                        # This is decremental to convergence: trade speed versus robustness near choking.
                        step_options = dict(options)
                        # options already has maxfev/_default_iters set above; honour
                        # it.  The setdefault here is only reached if the caller
                        # explicitly zeroed out maxfev/maxiter, which should not happen.

                        rung_timeout = (
                            None
                            if timeout is None
                            else max(timeout - (time.time() - _ladder_t0), 1.0)
                        )
                        last_sol = self._solve_impl(
                            method=method,
                            timeout=rung_timeout,
                            options=step_options,
                            use_jac=use_jac,
                            x0=current_x0,
                            init_strategy="default",
                        )

                        # Update x0 for next step anyway (best guess propagation)
                        current_x0 = getattr(self, "_last_x", None)

                        if not last_sol["__success__"]:
                            # If an intermediate step fails badly, we might still
                            # want to continue if progress was made, but for now
                            # we stop to avoid compounding errors.
                            # Note: we still use the failed result as x0 if it's the best we have.
                            break
                finally:
                    for nid, target_mdot in targets.items():
                        self.network.nodes[nid].m_dot = target_mdot

                # If homotopy reached lam=1.0 and succeeded, return that solution
                if last_sol["__success__"]:
                    return last_sol

                # If it failed at lam=1.0 but current_x0 is much better than cold start,
                # we will naturally use it as warmstart_x0 below.
                warmstart_x0 = current_x0
        elif x0 is None and init_strategy == "continuation":
            raise ValueError(
                "continuation init: no prior converged solution provided via 'x0'. "
                "The caller is responsible for persisting and passing the previous 'x' vector."
            )

        # --- Initial guess: user-supplied (warm-start) or auto-built ----
        if x0 is not None:
            if len(x0) != len(x0_auto):
                raise ValueError(
                    f"Warm-start x0 length ({len(x0)}) does not match "
                    f"number of unknowns ({len(x0_auto)})."
                )
            x0_use = np.asarray(x0, dtype=float)
        elif warmstart_x0 is not None:
            x0_use = warmstart_x0 if len(warmstart_x0) == len(x0_auto) else x0_auto
        else:
            x0_use = x0_auto

        # Seed forward-propagated thermo/composition states once before the
        # first residual/scaling pass by ensuring the first residual evaluation
        # triggers the propagation internally.

        # Dimension check. The starting point is the one evaluation the root
        # finder's penalty does not cover: an exception here used to abort the
        # whole solve, retries included (#552: the mixer's T(h) inverse
        # refusing a heat withdrawal larger than the stream holds).
        self._eval_phase = "start"
        try:
            res0 = self._residuals(x0_use)
            if not np.all(np.isfinite(res0)):
                # A NaN start raised nothing and was then reported converged:
                # |F| = NaN fails every "<" in the best-iterate tracking and
                # the "> tol" success guard alike. Seen on an ejector seeded
                # from its incompressible proxy, whose P_jct (-4e4 Pa) means
                # something else in the compressible form (stress sweep,
                # 2026-10-17).
                bad = np.flatnonzero(~np.isfinite(res0))
                where = self._nonfinite_rows_where(x0_use, res0)
                exc = FloatingPointError(f"non-finite residual in {len(bad)} row(s) at the start")
                self._tag_eval_where(exc, where)
                raise exc
        except _STATE_EXCEPTIONS as exc:
            where = str(getattr(exc, "_eval_where", ""))
            self._record_exception(exc, where=where)
            if self._strict():
                raise
            warnings.warn(
                f"NetworkSolver: the starting point could not be evaluated"
                f"{' at ' + where if where else ''} "
                f"({type(exc).__name__}: {str(exc)[:200]}); this attempt ends "
                "with outcome ERROR.",
                RuntimeWarning,
                stacklevel=2,
            )
            return self._failed_start_result(x0_use, exc, where=where)
        finally:
            self._eval_phase = "probe"
        if len(x0_use) != len(res0):
            raise ValueError(f"System not square: {len(x0_use)} unknowns vs {len(res0)} equations.")

        # --- Variable & residual scaling (RESIDUAL-ROW-SCALING) ----------
        # Unknowns:  x_real = x_scaled * D_x            (D_x = |x0|)
        # Residuals: F_scaled = F_real / D_f = F_real * inv_D_f
        # D_f is per row, by the row's units: see _build_residual_scales,
        # which is the canonical description. (This comment used to say
        # F_real * D_f, the inverse of what the code does.)
        D_x = np.abs(x0_use).copy()
        D_x[D_x < 1e-12] = 1.0  # avoid division by zero for near-zero guesses
        D_f = self._build_residual_scales(x0_use)
        _solve_row_kinds = self._row_kinds(x0_use)
        inv_D_x = 1.0 / D_x
        inv_D_f = 1.0 / D_f

        x0_scaled = x0_use * inv_D_x  # should be ~1.0

        # For compressible networks hybr can oscillate near choking.  Reserve
        # 35% of the wall-clock budget for an LM fallback that has better
        # global convergence via (J^TJ + lI) regularisation.
        # Incompressible inner solves (regime overrides applied) have no
        # compressible elements and keep the full budget.
        # Tee junctions couple two supplier stagnation pressures whose
        # common mode leaves hybr's Jacobian near-singular; LM's regularised
        # step resolves it, so route tee networks through the same fallback.
        # Same near-singularity affects MultiPortChamberBase networks (the
        # P_jct unknown couples N port-pressure rows that share a common-mode
        # direction at low-Mach).
        from .components import MultiPortChamberBase as _MPCElem
        from .components import TeeJunctionElement as _TeeJE

        _has_tee = any(isinstance(e, _TeeJE) for e in self.network.elements.values())
        _has_mpce = any(isinstance(e, _MPCElem) for e in self.network.elements.values())
        # Merge chambers (#471) are junctions too: side-stream momentum feeds
        # back on the main inflow, and from a cold guess hybr can step into
        # reversed main flow where the merge is not a merge. LM from x0
        # converges (2026-10-07, 30-deg effusion into a liner chamber).
        _has_merge = any(
            getattr(n, "main_inlet", None) is not None for n in self.network.nodes.values()
        )
        # Blocked unanchored fraction losses (#1004/#1128) have dF/dm = 0
        # outside the narrow zero-flow reversal blend, where hybr exits fast
        # with NO_PROGRESS after 10 rejections while LM converges to ~1e-11.
        # Gate ONLY the post-failure LM fallback (below), never hybr's 65%
        # budget cut or stall handover, so incompressible proxy solves and
        # ordinary PressureLoss networks keep their full hybr budget.
        _has_unanchored_fraction = (
            method == "hybr"
            and not getattr(self, "_in_warmstart_proxy", False)
            and any(
                isinstance(e, PressureLossElement) and e.unanchored_fraction
                for e in self.network.elements.values()
            )
        )
        _has_compressible = method == "hybr" and (
            bool(self._compressible_element_overrides()) or _has_tee or _has_mpce or _has_merge
        )
        _hybr_budget = timeout * 0.65 if (_has_compressible and timeout is not None) else timeout
        # Mutable so the LM fallback block can extend the effective limit.
        _timeout_eff: list[float | None] = [_hybr_budget]

        # Convergence history: record on every ||F|| improvement and at most
        # once per 0.1 s to show oscillation without excessive overhead.
        # Cap at 1 000 entries (~50 KB JSON) regardless of problem size.
        _history: list[dict] = []
        _last_record_t: list[float] = [0.0]
        _RECORD_INTERVAL = 0.1
        _eval_count: list[int] = [0]
        _lm_started_at_eval: list[int | None] = [None]
        # The stall rules' per-phase traces (_StallWatch): hybr's from the
        # solve's start, the LM fallback's from its own (set when it starts),
        # so the time rules' grace period applies from the start of each.
        _hybr_watch = _StallWatch()
        _lm_watch = _StallWatch()
        # Stall detection (both phases) only makes sense for COLD
        # attempts, where a later rung (LM fallback / warm-start retry)
        # exists to receive the freed budget. Seeded solves (explicit
        # x0 or a warmstart proxy seed) are the LAST rung and must keep
        # their full grind: on the certified audit the seeded LM phase
        # can plateau far from tolerance for > 5 s and still dig out to
        # the root (4/32 outletref cases), and the hybr handover firing
        # mid-seeded-solve turned two 20 s successes into failures
        # (audit cases 13/19) because LM cannot always finish from the
        # same seed.
        # solve(stall_handover=False) turns both handovers off (#864).
        _cold_attempt = x0 is None and warmstart_x0 is None and self._stall_handover

        def _stall_reason(watch: _StallWatch, t_solve: float) -> str:
            # The remaining budget is the attempt's, from solve-relative time.
            remaining = None if timeout is None else timeout - t_solve
            return watch.check(
                t_solve,
                float(best_res_norm),
                _eval_count[0],
                remaining,
                _RESIDUAL_TOL,
                clock=stall_clock,
            )

        # State for timeout and best iterate tracking (in real space)
        start_time = time.perf_counter()
        best_x = x0_use.copy()
        best_res = res0.copy()
        best_res_norm = np.linalg.norm(res0)
        best_scaled_norm = float(np.linalg.norm(res0 * inv_D_f))
        last_exception: Exception | None = None
        # Last PHYSICAL evaluation (scaled F, scaled J): what a rejected
        # probe is answered with (see the except branch below).
        last_ok: list[Any] = [None, None]

        # LAZY JACOBIAN (#489). The residual callback returns F only and the
        # Jacobian is a separate callable, assembled only when the root
        # finder asks for it. MINPACK hybrj asks at the start and on
        # restarts, running Broyden updates in between: 74 of 401
        # evaluations on a 36-case mixing study. Returning (F, J) from one
        # callback (scipy's MemoizeJac) assembled J on every evaluation.
        def _jac_for(m: str) -> Any:
            if not use_jac or m not in ("hybr", "lm"):
                return False
            # Both MINPACK drivers get the trace-flushed Jacobian: see
            # _flush_trace_entries (#1020 for lmder, #1027 for hybrj).
            return flushed_jacobian_wrapper

        n_rejected = [0]

        # The last (x_scaled, F_scaled) answered: scipy evaluates F at x0
        # once to check its shape and the root finder again to start.
        last_call: list[Any] = [None, None]

        def check_time() -> None:
            if self._superseded():
                raise _Superseded
            if _timeout_eff[0] is not None and (time.perf_counter() - start_time) > _timeout_eff[0]:
                raise SolverTimeoutError(f"Solver timed out after {_timeout_eff[0]:.1f} seconds.")
            if max_evals is not None and _eval_count[0] + n_rejected[0] >= max_evals:
                raise SolverTimeoutError(f"Solver stopped after {max_evals} evaluations.")

        def residuals_wrapper(x_scaled: np.ndarray) -> Any:
            if last_call[0] is not None and np.array_equal(last_call[0], x_scaled):
                return last_call[1]
            f = _residuals_scaled(x_scaled)
            last_call[0], last_call[1] = x_scaled.copy(), f
            return f

        def _residuals_scaled(x_scaled: np.ndarray) -> Any:
            nonlocal best_x, best_res, best_res_norm, best_scaled_norm, last_exception

            check_time()

            # Un-scale to real space
            x_real = x_scaled * D_x

            try:
                # Residuals only: the Jacobian is jacobian_wrapper's job.
                res, _ = self._residuals_and_jacobian(x_real, compute_jacobian=False)
                if not np.all(np.isfinite(res)):
                    exc = FloatingPointError("non-finite residual at a solver iterate")
                    self._tag_eval_where(
                        exc, self._nonfinite_rows_where(x_real, res, _solve_row_kinds)
                    )
                    raise exc

                # Track best iterate (in real space, unscaled residual)
                res_norm = np.linalg.norm(res)
                _improved = res_norm < best_res_norm
                if _improved:
                    best_res_norm = res_norm
                    best_scaled_norm = float(np.linalg.norm(res * inv_D_f))
                    best_x = x_real.copy()
                    best_res = res.copy()

                # Record convergence history point
                _t = time.perf_counter() - start_time
                if (_improved or _t - _last_record_t[0] >= _RECORD_INTERVAL) and len(
                    _history
                ) < 1000:
                    # The point evaluated and the best so far: a root finder
                    # also tries points that it rejects, and LM restarts a
                    # network with an MPCE junction from x0 (see there), so
                    # the norm alone reads as progress lost.
                    _history.append(
                        {
                            "eval": _eval_count[0],
                            "t": round(_t, 3),
                            "norm": res_norm,
                            "best": float(best_res_norm),
                        }
                    )
                    _last_record_t[0] = _t
                _eval_count[0] += 1

                # Stall-triggered handover to the LM fallback: when hybr's
                # best |F| plateaus there is no point burning the rest of
                # its budget share -- LM (which is what actually cracks
                # these networks) should get the time instead. Active only
                # while a compressible/tee LM fallback exists and has not
                # started yet, and only on cold attempts -- see
                # _cold_attempt above.
                if (
                    method == "hybr"
                    and _has_compressible
                    and _cold_attempt
                    and _lm_started_at_eval[0] is None
                    and (_why := _stall_reason(_hybr_watch, _t))
                ):
                    raise SolverStallError(
                        f"hybr stalled: best |F|={best_res_norm:.3e} "
                        f"{_why}; handing over to the LM fallback."
                    )

                # Same detector for the LM fallback phase (phase-relative
                # times): when LM also plateaus far from tolerance the
                # primary attempt is doomed -- fail fast so the caller's
                # outlet-referenced warm-start auto-retry gets the budget
                # instead of an unbounded LM grind (observed 180 s flat at
                # |F| ~ 4e3 on nets the retry then solves in seconds).
                # Cold attempts only -- see _cold_attempt above.
                if (
                    _has_compressible
                    and _cold_attempt
                    and _lm_started_at_eval[0] is not None
                    and (_why := _stall_reason(_lm_watch, _t))
                ):
                    raise SolverStallError(
                        f"LM fallback stalled: best |F|={best_res_norm:.3e} "
                        f"{_why}; abandoning this attempt."
                    )

                # Scale residuals
                res_scaled = res * inv_D_f
                last_ok[0] = res_scaled
                return res_scaled
            except SolverTimeoutError:
                raise
            except Exception as e:
                last_exception = e
                self._record_exception(e, "probe")
                # Return a large penalty residual so the trust-region
                # solver can shrink its step instead of terminating.
                # Warn once so developers can trace unexpected failures.
                if not getattr(self, "_penalty_warning_issued", False):
                    warnings.warn(
                        "NetworkSolver hit an unphysical intermediate state; "
                        "returning penalty residual to allow step reduction. "
                        "Enable debug logging to see the original exception.",
                        RuntimeWarning,
                        stacklevel=2,
                    )
                    self._penalty_warning_issued = True
                n_rejected[0] += 1
                # A penalty the trust region must REJECT: the last physical
                # residual's direction at ten times its norm (at least 10 in
                # scaled units); jacobian_wrapper answers a Jacobian request
                # there with the last physical Jacobian. The step then
                # reads as a clear increase and the region shrinks. The former
                # F = x - x_best (J = I) was SMALL near x_best, so a step into
                # the unphysical region read as an improvement and was
                # accepted (#481).
                f_ref = last_ok[0]
                n_f = len(x_scaled)
                if f_ref is None:
                    f_ref = np.ones(n_f)
                ref_norm = float(np.linalg.norm(f_ref))
                direction = f_ref / ref_norm if ref_norm > 0.0 else np.ones(n_f) / np.sqrt(n_f)
                target = 10.0 * max(ref_norm, 1.0)
                return direction * target

        def jacobian_wrapper(x_scaled: np.ndarray) -> np.ndarray:
            """Scaled Jacobian at x_scaled, assembled on request only."""
            check_time()
            try:
                x_real = x_scaled * D_x
                # Usually the point F was just evaluated at: assemble its
                # deferred Jacobian instead of evaluating again.
                jac = self._jacobian_at_last(x_real)
                if jac is not None and np.array_equal(last_call[0], x_scaled):
                    f_scaled = last_call[1]
                else:
                    res, jac = self._residuals_and_jacobian(x_real)
                    f_scaled = res * inv_D_f
                if not np.all(np.isfinite(jac.data)) or not np.all(np.isfinite(f_scaled)):
                    # Name the rows and columns: the last element evaluated
                    # is not where a non-finite entry came from.
                    coo = jac.tocoo()
                    bad = ~np.isfinite(coo.data)
                    rows = sorted(
                        set(coo.row[bad].tolist())
                        | set(np.flatnonzero(~np.isfinite(f_scaled)).tolist())
                    )
                    cols = sorted(set(coo.col[bad].tolist()))
                    names = self.unknown_names
                    where = (
                        f"Jacobian rows {[names[i] for i in rows[:4]]} "
                        f"cols {[names[j] for j in cols[:4]]}"
                    )
                    exc = FloatingPointError("non-finite Jacobian at a solver iterate")
                    self._tag_eval_where(exc, where)
                    raise exc
                # J_scaled = diag(inv_D_f) @ J @ diag(D_x)
                jac_scaled = (inv_D_f[:, None] * jac.toarray()) * D_x[None, :]
                # The root finder asks for J at the point it has ACCEPTED, so
                # that point's residual is the reference a later rejected
                # probe is answered from (the penalty above).
                last_ok[0], last_ok[1] = f_scaled, jac_scaled
                return jac_scaled
            except SolverTimeoutError:
                raise
            except Exception as e:
                # A point the model refuses: the last physical Jacobian, as
                # for the rejected-probe residual above.
                self._record_exception(e, "probe_jacobian")
                return last_ok[1] if last_ok[1] is not None else np.eye(len(x_scaled))

        def flushed_jacobian_wrapper(x_scaled: np.ndarray) -> np.ndarray:
            return _flush_trace_entries(jacobian_wrapper(x_scaled))

        _node_pressure_columns = np.array(
            [
                i
                for i, name in enumerate(self.unknown_names)
                if name.endswith((".P", ".Pt")) and name.rsplit(".", 1)[0] in self.network.nodes
            ],
            dtype=int,
        )

        def _root_unreached(x_real: np.ndarray, scaled_norm: float) -> float:
            """The largest row leftover |F + J dx|_i over the Gauss-Newton step
            from x_real, each against its own terms (_ROOT_REACH_TOL, #1432):
            0 at a root, the imbalance at a minimum of |F| that is none. A
            leftover never exceeds the scaled |F| at x_real (the step dx = 0
            leaves exactly that) and a row's scale is at least
            _ROOT_REACH_ROW_FLOOR, so a tracked scaled norm at or below their
            product answers without a Jacobian. A point the model cannot
            evaluate is not judged here (0.0): it was evaluated once
            already."""
            if scaled_norm <= _ROOT_REACH_TOL * _ROOT_REACH_ROW_FLOOR:
                return scaled_norm / _ROOT_REACH_ROW_FLOOR
            try:
                res, jac = self._residuals_and_jacobian(x_real, compute_jacobian=True)
                jac = jac.toarray() if hasattr(jac, "toarray") else np.asarray(jac)
                f_s = np.asarray(res, dtype=float) * inv_D_f
                j_s = (inv_D_f[:, None] * jac) * D_x[None, :]
                dx_s = np.linalg.lstsq(j_s, -f_s, rcond=None)[0]
                # The root the model reaches must be a state the solve can
                # hold (#1427): a sink whose root lies below P_FLOOR sat at
                # the floor, its refused probes leaving |F| ~ 1e-7 kg/s on a
                # 3e-7 kg/s flow, and the step from there crosses the floor.
                # A column already at or below zero (a flow sink, let
                # through to the root) is left to the __P_nonpositive__
                # demotion, whose diagnosis says more (review of #1430).
                x_now = np.asarray(x_real, dtype=float)
                x_next = x_now + dx_s * D_x
                held = _node_pressure_columns[x_now[_node_pressure_columns] > 0.0]
                if np.any(x_next[held] < cb.P_FLOOR):
                    return math.inf
                left = np.abs(f_s + j_s @ dx_s)
                own = (np.abs(jac) @ np.abs(np.asarray(x_real, dtype=float))) * inv_D_f
                scale = np.maximum(own, _ROOT_REACH_ROW_FLOOR)
                return float(np.max(left / scale)) if len(f_s) else 0.0
            except Exception as exc:  # noqa: BLE001 -- the check never fails a solve
                self._record_exception(exc, "probe")
                return 0.0

        # Solve with timing
        _RESIDUAL_TOL = 1e-3
        _EXACT_ROOT_TOL = 1e-12
        _polished_x: list[np.ndarray | None] = [None]

        def _scaled_row_label(row_idx: int, x_real: np.ndarray) -> str:
            if row_idx < 0:
                return "unknown row"
            try:
                kinds = self._row_kinds(x_real)
                if row_idx < len(kinds):
                    owner, kind = kinds[row_idx]
                    return f"row {row_idx} ({owner} [{kind}])"
            except Exception:  # noqa: BLE001 -- message formatting only
                pass
            return f"row {row_idx}"

        def _candidate_scaled_residual(
            x_cand: np.ndarray,
            res_cand: np.ndarray,
        ) -> tuple[float, int]:
            """Return (max |F_i / D_f(x_cand)[i]|, argmax row) at x_cand.

            Row scales are built at x_cand with _build_residual_scales (the
            same routine as inv_D_f) so the acceptance gate is independent of
            the start point x0 (#1462).
            """
            if not np.all(np.isfinite(res_cand)):
                return math.inf, -1
            if len(res_cand) == 0:
                return 0.0, -1
            try:
                scales = self._build_residual_scales(x_cand)
            except Exception:  # noqa: BLE001
                return math.inf, -1
            if len(scales) != len(res_cand) or not np.all(np.isfinite(scales)):
                return math.inf, -1
            res_sc = np.abs(res_cand / scales)
            row = int(np.argmax(res_sc))
            return float(res_sc[row]), row

        def _adopt_if_better_scaled(x_cand: np.ndarray) -> None:
            """Adopt x_cand when it satisfies the unscaled tolerance and has a
            smaller candidate-scaled max residual than best_x (best_x tracks
            unscaled |F|, which can stay larger on a Pa row while a kg/s row
            drops by orders of magnitude during polish)."""
            nonlocal best_x, best_res, best_res_norm, best_scaled_norm
            if not np.all(np.isfinite(x_cand)) or np.array_equal(x_cand, best_x):
                return
            try:
                res_c, _ = self._residuals_and_jacobian(x_cand, compute_jacobian=False)
                if not np.all(np.isfinite(res_c)):
                    return
            except Exception:  # noqa: BLE001
                return
            norm_c = float(np.linalg.norm(res_c))
            if norm_c > _RESIDUAL_TOL:
                return
            s_c, _ = _candidate_scaled_residual(x_cand, res_c)
            s_best, _ = _candidate_scaled_residual(best_x, best_res)
            if s_c < s_best:
                best_x = x_cand.copy()
                best_res = res_c.copy()
                best_res_norm = norm_c
                best_scaled_norm = float(np.linalg.norm(res_c * inv_D_f))

        def _newton_finish() -> None:
            """Exact-Jacobian Newton steps from best_x down to the root, each
            halved until |F| falls (#1652).

            hybr ends on its step, not on |F|: where it does so above the
            limit, next to the root of a pressure row in Pa, a few of these
            finish it (stress random 35 from 0.48 Pa in 1 step, a chain with
            every duct at Mach 1 from 2.3e-3 Pa in 4). It ends on a root both
            tolerances accept or leaves the point as it was: two tanks at rest,
            brought inside the limit on |F| alone, missed the retry that
            solves them."""
            nonlocal best_x, best_res, best_res_norm, best_scaled_norm
            x, res, norm = best_x, best_res, best_res_norm
            for _ in range(_NEWTON_FINISH_STEPS):
                if _timeout_eff[0] is not None and (
                    time.perf_counter() - start_time > _timeout_eff[0]
                ):
                    return
                try:
                    F, jac = self._residuals_and_jacobian(x, compute_jacobian=True)
                    J = jac.toarray() if sp.issparse(jac) else np.asarray(jac)
                    step = np.linalg.lstsq(
                        J * inv_D_f[:, None] * D_x[None, :], -np.asarray(F) * inv_D_f, rcond=None
                    )[0]
                except Exception:  # noqa: BLE001  # the point stands as it is
                    return
                for k in range(_NEWTON_FINISH_HALVINGS):
                    x_n = x + 0.5**k * step * D_x
                    try:
                        res_n, _ = self._residuals_and_jacobian(x_n, compute_jacobian=False)
                    except Exception:  # noqa: BLE001, S112  # a step too long
                        continue
                    norm_n = float(np.linalg.norm(res_n))
                    if norm_n < norm:
                        break
                else:
                    break
                x, res, norm = x_n, np.asarray(res_n).copy(), norm_n
                # At the root, not just inside.
                if norm <= 1e-3 * _RESIDUAL_TOL and (
                    _candidate_scaled_residual(x, res)[0] <= _SCALED_ACCEPT_TOL
                ):
                    break
            if norm <= _RESIDUAL_TOL and (
                _candidate_scaled_residual(x, res)[0] <= _SCALED_ACCEPT_TOL
            ):
                best_x, best_res, best_res_norm = x, res, norm
                best_scaled_norm = float(np.linalg.norm(res * inv_D_f))

        def _newton_polish_steps(s_best: float) -> tuple[float, bool]:
            """Up to _NEWTON_POLISH_STEPS exact-Jacobian Newton steps from best_x (#1462).

            A step is accepted only when |F| <= _RESIDUAL_TOL and the
            candidate-scaled residual max |F_i / D_f(x)[i]| strictly falls.
            Returns (s_best, timed_out).
            """
            nonlocal best_x, best_res, best_res_norm, best_scaled_norm
            if not use_jac:
                return s_best, False
            for _ in range(_NEWTON_POLISH_STEPS):
                if s_best <= _SCALED_ACCEPT_TOL:
                    break
                if (
                    _timeout_eff[0] is not None
                    and (time.perf_counter() - start_time) > _timeout_eff[0]
                ):
                    return s_best, True
                try:
                    res_j, jac = self._residuals_and_jacobian(best_x, compute_jacobian=True)
                    if not np.all(np.isfinite(res_j)):
                        break
                    jac_arr = (
                        jac.toarray() if hasattr(jac, "toarray") else np.asarray(jac, dtype=float)
                    )
                    scales_f = self._build_residual_scales(best_x)
                    scales_x = np.abs(best_x).copy()
                    scales_x[scales_x < 1e-12] = 1.0
                    f_s = np.asarray(res_j, dtype=float) / scales_f
                    j_s = (jac_arr / scales_f[:, None]) * scales_x[None, :]
                    dx_s = np.linalg.solve(j_s, -f_s)
                    x_next = best_x + dx_s * scales_x
                    if not np.all(np.isfinite(x_next)):
                        break
                    if (
                        _timeout_eff[0] is not None
                        and (time.perf_counter() - start_time) > _timeout_eff[0]
                    ):
                        return s_best, True
                    res_n, _ = self._residuals_and_jacobian(x_next, compute_jacobian=False)
                    if not np.all(np.isfinite(res_n)):
                        break
                    norm_n = float(np.linalg.norm(res_n))
                    if norm_n > _RESIDUAL_TOL:
                        break
                    s_n, _ = _candidate_scaled_residual(x_next, res_n)
                    if not s_n < s_best:
                        break
                    best_x = x_next
                    best_res = res_n.copy()
                    best_res_norm = norm_n
                    best_scaled_norm = float(np.linalg.norm(res_n * inv_D_f))
                    s_best = s_n
                except SolverTimeoutError:
                    return s_best, True
                except Exception as exc:  # noqa: BLE001
                    self._record_exception(exc, "probe")
                    break
            return s_best, False

        def _polish_scaled() -> bool:
            """Polish best_x when its candidate-scaled max residual exceeds
            _SCALED_ACCEPT_TOL (#1462): first up to _NEWTON_POLISH_STEPS
            exact-Jacobian Newton steps, then one tight-xtol hybr pass only if still above tol.
            Runs within the remaining solve timeout; marks best_x as polished
            only when the polish was not cut short by SolverTimeoutError.
            Returns True if cut short by timeout."""
            s_now, _ = _candidate_scaled_residual(best_x, best_res)
            if s_now <= _SCALED_ACCEPT_TOL:
                return False
            if _polished_x[0] is not None and np.array_equal(best_x, _polished_x[0]):
                return False
            if _timeout_eff[0] is not None and (time.perf_counter() - start_time) > _timeout_eff[0]:
                return True
            s_now, newton_timed_out = _newton_polish_steps(s_now)
            if newton_timed_out:
                return True
            if s_now <= _SCALED_ACCEPT_TOL:
                _polished_x[0] = best_x.copy()
                return False
            if _timeout_eff[0] is not None and (time.perf_counter() - start_time) > _timeout_eff[0]:
                return True
            try:
                sol_p = root(
                    residuals_wrapper,
                    best_x * inv_D_x,
                    method="hybr",
                    options={
                        "maxfev": _default_iters,
                        "factor": 10,
                        "xtol": _SCALED_POLISH_XTOL,
                    },
                    jac=_jac_for("hybr"),
                )
                _adopt_if_better_scaled(sol_p.x * D_x)
                _polished_x[0] = best_x.copy()
                return False
            except SolverStallError:
                _polished_x[0] = best_x.copy()
                return False
            except SolverTimeoutError:
                return True
            except Exception as exc:  # noqa: BLE001
                self._record_exception(exc, "probe")
                _polished_x[0] = best_x.copy()
                return False

        solve_start_time = time.time()
        outcome: SolveOutcome = SolveOutcome.NOT_CONVERGED
        try:
            sol = root(
                residuals_wrapper, x0_scaled, method=method, options=options, jac=_jac_for(method)
            )
            success = sol.success
            message = sol.message
            if success and method in _RESIDUAL_ONLY_METHODS:
                # The hybr finish (#1427): the method's |F| test says nothing
                # about a weakly determined unknown, so its point is a start
                # for hybr, whose verdict (and the rules below) decide. From
                # a regular root it costs a few evaluations and moves nothing
                # it already had; on #1427 it took the loss element from
                # 15 % of the through flow to 5.5e-4 (hybr alone: 1.9e-4,
                # lm 7.3e-4: where the analytic Jacobian's column for that
                # flow, which vanishes with it, stops them; hybr by finite
                # differences reaches 1.6e-9).
                try:
                    sol = root(
                        residuals_wrapper,
                        best_x * inv_D_x,
                        method="hybr",
                        options={"maxfev": _default_iters, "factor": 10},
                        jac=_jac_for("hybr"),
                    )
                    success = sol.success
                    message = f"{method} stopped on |F|; hybr finish: {sol.message}"
                except SolverTimeoutError:
                    # The budget ran out inside the finish: keep the method's
                    # own verdict, as before the finish, on the best point
                    # (never worse than the method's). A timeout here must
                    # not fail a solve the method alone would have passed.
                    message = f"{method}: {message} (hybr finish cut short by the timeout)"
            solve_end_time = time.time()
            self._wall_time = solve_end_time - solve_start_time
            final_x = best_x
            outcome = SolveOutcome.CONVERGED if success else _classify_solver_message(message)
            # Efficiently use tracked norm instead of re-evaluating
            final_norm = float(best_res_norm)
            # MINPACK's progress test misfires at an EXACT root: once |F| is 0
            # (or within rounding of it) its actual/predicted reduction ratio
            # is 0/0 and hybr reports "not making good progress" from the
            # root itself. A residual at machine level IS the solution (#582:
            # a row linear in its own unknown reaches |F| = 1e-19 in one step).
            if not success and (
                final_norm <= _EXACT_ROOT_TOL
                or (best_scaled_norm <= _EXACT_ROOT_TOL and final_norm <= _RESIDUAL_TOL)
            ):
                success = True
                outcome = SolveOutcome.CONVERGED
                message = (
                    f"Converged (|F|={final_norm:.1e}; {method} stopped on its "
                    f"progress test at the root)."
                )
            if (
                success
                and use_jac
                and math.isfinite(final_norm)
                and not (
                    final_norm <= _RESIDUAL_TOL
                    and _candidate_scaled_residual(best_x, best_res)[0] <= _SCALED_ACCEPT_TOL
                )
            ):
                # The step test ended it short of a tolerance (#1652).
                _newton_finish()
                final_x, final_norm = best_x, float(best_res_norm)
            # Guard against methods (e.g. lm) that report success at a
            # non-zero local minimum of ||F||^2. Written NaN-safe: a NaN
            # norm is not a converged one.
            if success and not final_norm <= _RESIDUAL_TOL:
                success = False
                outcome = SolveOutcome.RESIDUAL_TOO_LARGE
                message = (
                    f"Solver reported success but |F|={final_norm:.3e} "
                    f"exceeds residual tolerance ({_RESIDUAL_TOL})."
                )
            if success:
                _s_max, _s_row = _candidate_scaled_residual(final_x, best_res)
                if not _s_max <= _SCALED_ACCEPT_TOL:
                    _polish_timed_out = _polish_scaled()
                    final_x = best_x
                    final_norm = float(best_res_norm)
                    self._wall_time = time.time() - solve_start_time
                    _s_max, _s_row = _candidate_scaled_residual(final_x, best_res)
                    if not _s_max <= _SCALED_ACCEPT_TOL:
                        success = False
                        if _polish_timed_out:
                            outcome = SolveOutcome.TIMEOUT
                            message = (
                                f"Solver reported success at |F|={final_norm:.3e}, but scaled "
                                f"residual polish was cut short by timeout at "
                                f"max|F/D_f|={_s_max:.3e} (> {_SCALED_ACCEPT_TOL:g}) at "
                                f"{_scaled_row_label(_s_row, final_x)}."
                            )
                        else:
                            outcome = SolveOutcome.RESIDUAL_TOO_LARGE
                            message = (
                                f"Solver reported success at |F|={final_norm:.3e}, but scaled "
                                f"residual max|F/D_f|={_s_max:.3e} exceeds tolerance "
                                f"({_SCALED_ACCEPT_TOL:g}) at "
                                f"{_scaled_row_label(_s_row, final_x)}."
                            )
            if (
                success
                and (_unreached := _root_unreached(final_x, best_scaled_norm)) > _ROOT_REACH_TOL
            ):
                success = False
                outcome = SolveOutcome.RESIDUAL_TOO_LARGE
                message = (
                    f"Solver reported success at |F|={final_norm:.3e}, but no root "
                    f"is within one Newton step (scaled |F + J dx| = {_unreached:.1e} "
                    f"> {_ROOT_REACH_TOL:g}): a minimum of |F|, not a solution."
                )
            if not success and last_exception is not None and _eval_count[0] == 0:
                # Not one physical evaluation since the start: that is a
                # failing model, not a search that strayed.
                raise last_exception
            if not success and last_exception is not None:
                # Rejected probes are part of the search, not the outcome:
                # say so, keep the classification of why the solve stopped.
                message = (
                    f"{message} [{n_rejected[0]} unphysical probe(s) rejected; "
                    f"last: {type(last_exception).__name__}: {str(last_exception)[:160]}]"
                )
        except SolverTimeoutError as e:
            final_x = best_x
            success = False
            outcome = SolveOutcome.TIMEOUT
            message = str(e)
            final_norm = float(best_res_norm)
        except Exception as e:
            # Fallback for unexpected errors during residuals evaluation
            final_x = best_x
            success = False
            outcome = SolveOutcome.ERROR
            message = f"Unexpected error during residual evaluation: {e}"
            final_norm = float(best_res_norm)

        # Automatic fallback: if the chosen method failed and isn't hybr,
        # retry with hybr (Powell's method) which is more robust for square
        # nonlinear systems.
        if not success and method != "hybr":
            try:
                sol2 = root(residuals_wrapper, x0_scaled, method="hybr", jac=_jac_for("hybr"))
                _fb_polish_timed_out = False
                if sol2.success and float(best_res_norm) < _RESIDUAL_TOL:
                    _fb_polish_timed_out = _polish_scaled()
                fallback_x = best_x
                fallback_norm = float(best_res_norm)
                _fb_s_max, _fb_s_row = _candidate_scaled_residual(fallback_x, best_res)
                if (
                    sol2.success
                    and fallback_norm < _RESIDUAL_TOL
                    and _fb_s_max <= _SCALED_ACCEPT_TOL
                    and _root_unreached(fallback_x, best_scaled_norm) <= _ROOT_REACH_TOL
                ):
                    final_x = fallback_x
                    success = True
                    outcome = SolveOutcome.CONVERGED
                    message = f"Converged after fallback to hybr (original {method} failed)."
                    final_norm = fallback_norm
                elif _fb_polish_timed_out and _fb_s_max > _SCALED_ACCEPT_TOL:
                    final_x = fallback_x
                    final_norm = fallback_norm
                    outcome = SolveOutcome.TIMEOUT
                    message = (
                        f"Fallback hybr reached |F|={fallback_norm:.3e}, but scaled "
                        f"residual polish was cut short by timeout at "
                        f"max|F/D_f|={_fb_s_max:.3e} (> {_SCALED_ACCEPT_TOL:g}) at "
                        f"{_scaled_row_label(_fb_s_row, fallback_x)}."
                    )
            except Exception:
                pass  # keep original failure

        # LM fallback for hybr oscillation on compressible networks.
        # Levenberg-Marquardt's (J^TJ + lI) regularisation prevents the
        # ill-conditioned Newton step that causes hybr to bounce near a
        # choked solution or across a sharp reversal blend without making
        # progress.  Start from the best iterate hybr found; restore the full
        # timeout so LM gets the remaining 35% of the budget. Also for ANY
        # network where hybr reported success at a non-root (its xtol test on
        # a Broyden-updated Jacobian): an 8-row impingement array with the
        # epsilon-NTU wall heat stopped there at |F| = 1.7e-3, where LM from
        # its best iterate reaches 3e-11 (#627). Only a failed solve gets the
        # extra phase.
        if not success and (
            _has_compressible
            or _has_unanchored_fraction
            or outcome == SolveOutcome.RESIDUAL_TOO_LARGE
        ):
            _elapsed = time.perf_counter() - start_time
            _remaining = (timeout - _elapsed) if timeout is not None else None
            if _remaining is None or _remaining > 2.0:
                _lm_started_at_eval[0] = _eval_count[0]
                _lm_watch.t0 = time.perf_counter() - start_time
                _timeout_eff[0] = timeout
                # (Measured again 2026-12 on 900 stress networks with one: the
                # best iterate first and x0 after it solves the same 731, the
                # solvable ones 17 % slower; the best iterate alone loses one.)
                # For MPCE networks the impulse + sum-mass residual structure
                # leaves hybr near-singular at low Mach; its "best iterate" is
                # often a worse LM starting point than the original x0. Restart
                # LM from x0 in that case to avoid getting trapped in hybr's
                # poor basin. For tee / compressible networks -- and merge
                # chambers, which this used to restart too -- the warm start
                # from hybr is better: on the GUI-default effusion liner hybr
                # stopped at |F| ~ 1e-2 with an exact Jacobian and a full
                # Newton step still cutting |F| by a third, and the cold LM
                # restart threw that away (#582).
                _lm_x0_scaled = x0_scaled if _has_mpce else best_x * inv_D_x
                try:
                    root(
                        residuals_wrapper,
                        _lm_x0_scaled,
                        method="lm",
                        jac=_jac_for("lm"),
                        options={"maxiter": _default_iters},
                    )
                    _lm_polish_timed_out = False
                    if float(best_res_norm) < _RESIDUAL_TOL:
                        _lm_polish_timed_out = _polish_scaled()
                    _lm_norm = float(best_res_norm)
                    _lm_s_max, _lm_s_row = _candidate_scaled_residual(best_x, best_res)
                    if (
                        _lm_norm < _RESIDUAL_TOL
                        and _lm_s_max <= _SCALED_ACCEPT_TOL
                        and _root_unreached(best_x, best_scaled_norm) <= _ROOT_REACH_TOL
                    ):
                        final_x = best_x
                        success = True
                        outcome = SolveOutcome.CONVERGED
                        _hybr_end = "stalled at" if _hybr_watch.fired else "|F|="
                        message = (
                            f"Converged with LM fallback "
                            f"(hybr {_hybr_end} {final_norm:.3e}, "
                            f"LM |F|={_lm_norm:.3e})."
                        )
                        final_norm = _lm_norm
                    elif _lm_polish_timed_out and _lm_s_max > _SCALED_ACCEPT_TOL:
                        final_x = best_x
                        final_norm = _lm_norm
                        outcome = SolveOutcome.TIMEOUT
                        message = (
                            f"LM fallback reached |F|={_lm_norm:.3e}, but scaled "
                            f"residual polish was cut short by timeout at "
                            f"max|F/D_f|={_lm_s_max:.3e} (> {_SCALED_ACCEPT_TOL:g}) at "
                            f"{_scaled_row_label(_lm_s_row, best_x)}."
                        )
                except SolverTimeoutError:
                    pass
                except Exception:
                    pass
                if not success and _lm_watch.fired:
                    message = (
                        f"{message} LM fallback also stalled at |F|={float(best_res_norm):.3e}."
                    )

        # Honour the promise made in the non-convergence warning: return the
        # BEST iterate, not the one that happened to be current when the
        # primary phase ended.
        #
        # `final_x` and `final_norm` are captured immediately after the primary
        # root() call. Every later phase -- the hybr fallback, and above all
        # the LM fallback -- keeps evaluating through the same wrapper, so
        # `best_x` and `best_res_norm` go on improving; but those phases only
        # re-point `final_x` when they REACH the convergence tolerance. An
        # improvement that falls short of it was being thrown away. Measured
        # over 38 non-converged junction solves before this guard: 30 returned
        # a state worse than the best they had evaluated, by a median of 5.8x
        # and up to 2e5x, and in every case inspected the better point was
        # found after the LM fallback started.
        #
        # Placed before the consistency verification below so the junction
        # checks judge the state that is actually returned.
        if float(best_res_norm) < final_norm:
            final_x = best_x
            final_norm = float(best_res_norm)

        # Post-solve physical-consistency verification for junctions.
        # Two known ways a junction net converges (|F| ~ 1e-10) onto an
        # unphysical exact root: (a) MultiPortChamberElement strict=False soft-barrier
        # mode, where the one-sided penalty alpha * mdot^2 on a slightly
        # reversed port cancels that row's Pt-continuity mismatch
        # (exposed by constant-K warm starts on the certified audit,
        # 2026-07-04: a merge feed reversed to -0.0035 kg/s while the
        # strict residual raises at the same state); (b) v1 MPCE mirror
        # roots -- the impulse rows are even in the flows, so the
        # sign-flipped image of any root is also exact, and the image of
        # a physical root collects flow from low-Pt ports into a
        # higher-Pt port (a passive junction manufacturing flow work).
        # Each element's verify_solution_consistent encodes its own
        # criterion; demote failures to honest non-convergence.
        #
        # The verdict is REPORTED as well as applied. "Not checked" is not the
        # same as "fine": a network whose elements carry no verifier gets
        # ``__consistent__ = None``, never True, so a caller cannot read a
        # silent absence of checking as a clean bill of health.
        # The root finder's own verdict, before the consistency check can
        # demote it. ``__success__`` folds the two together and must keep
        # doing so; this is the half that says whether Newton got there.
        converged = bool(success)
        _bad_junctions: list[str] = []
        _checkable = [
            element
            for element in self.network.elements.values()
            if hasattr(element, "verify_solution_consistent")
        ]
        consistent: bool | None = None
        # One propagation at final_x, shared by the ideal tees' energy check
        # and the root checks below (ctx_check); built on first use.
        _root_ctx: list[EvalContext] = []
        if success:
            _sol_names = dict(zip(self.unknown_names, final_x, strict=False))
            _bad_junctions = [
                eid
                for eid, element in self.network.elements.items()
                if hasattr(element, "verify_solution_consistent")
                and not self._verify_consistent(element, _sol_names, final_x, _root_ctx)
            ]
            if _checkable:
                consistent = not _bad_junctions
            if _bad_junctions:
                success = False
                outcome = SolveOutcome.INCONSISTENT
                message = (
                    "Converged to an unphysical artifact root at "
                    f"junction(s) {_bad_junctions}: the solution failed "
                    "the junction's physical-consistency verification "
                    "(wrong-direction port flow under a soft barrier, an "
                    "energy-inconsistent mirror root, a state where the "
                    "junction's own loss closure is not net dissipative, or a "
                    "flow pattern outside the junction's model). "
                    "Treating as non-converged; "
                )
                # Suggest another start only where one is left to try: a root
                # the topology-aware seed itself converged to is the model's
                # answer for this geometry, and re-solving lands on it again
                # (#536: a tee port narrower than its channel, reproduced from
                # every start).
                if x0 is not None or init_strategy != "analytical_pt_prop":
                    message += (
                        "try init_strategy='analytical_pt_prop' or a different initial guess."
                    )
                else:
                    message += (
                        "this root was reached from the topology-aware start, so "
                        "a different start rarely changes it. Check the junction's "
                        "geometry first: a port area that differs from the "
                        "connected element's is the usual cause."
                    )

        # A node at or below zero pressure is not a gas state, whatever the
        # residuals say: an element's continuation can close its row there (a
        # crossflow array on a false choke "converged" with the free exit at
        # -113 kPa, #810). Not admissible. Checked here, before anything evaluates the
        # state: the element diagnostics below raise on a converged state they
        # cannot evaluate, and that raise used to escape solve() before the
        # second-law check (NaN sigma) could demote the root. NaN-safe.
        _P_nonpositive: list[str] = []
        if success:
            _P_nonpositive = sorted(
                {
                    name.rsplit(".", 1)[0]
                    for name, val in zip(self.unknown_names, final_x, strict=False)
                    if name.rsplit(".", 1)[-1] in ("P", "Pt")
                    and name.rsplit(".", 1)[0] in self.network.nodes
                    and not float(val) > 0.0
                }
            )
            if _P_nonpositive:
                success = False
                consistent = False
                outcome = SolveOutcome.INCONSISTENT
                message = (
                    f"Converged with node pressure(s) at or below zero at "
                    f"{_P_nonpositive}: not a gas state. Usually an element "
                    "between them and the supply cannot pass the imposed flow "
                    "(choked or too restrictive); check the flow against it."
                )

        # A node at T(h) <= 0 K had more heat taken out than its flow holds at
        # 0 K (the gas is ideal down to it): the residuals can close on the
        # continuation while the state is not a gas. Not admissible, and
        # reported, not silently accepted (#481 C4; ``__T_clamped__`` keeps its
        # name). A node with no inflow carries no enthalpy anywhere -- its heat
        # is reported as Q_withheld -- and one whose inflow vanishes takes up
        # none, so its T stays its gas's. In between any inflow counts: below
        # the mixer's flow floor a pipe beside a node below 0 K passed next to
        # nothing under a drive of bars, and the rows closed on that (#1590).
        # Until #481 a [200, 5000] K clamp discarded the energy instead; a node
        # heated past 5000 K is now simply hot (the thermo's tails carry it),
        # energy conserved.
        _T_clamped: list[str] = []
        ctx_check: EvalContext | None = None
        if success:
            if not _root_ctx:
                _root_ctx.append(EvalContext())
                self._propagate_states(final_x, with_relay=False, ctx=_root_ctx[0])
            ctx_check = _root_ctx[0]
            _T_clamped = [
                nid
                for nid in ctx_check.nodes
                if nid in ctx_check.T_no_gas
                and sum(m for m, _, _ in self._node_inflows(nid, ctx=ctx_check)) > 0.0
            ]
            if _T_clamped:
                success = False
                consistent = False
                outcome = SolveOutcome.INCONSISTENT
                message = (
                    f"Converged with node temperature(s) at or below 0 K at "
                    f"{_T_clamped}: more heat out than the stream holds as a gas. "
                    "Check heat inputs against the flow they heat."
                )

        # A heated node at a root inside the heat fade below
        # MIXER_HEAT_MDOT_FLOOR: neither flowing (all its heat taken up) nor
        # stagnant (none). In a driven net heating a stream past ~1e5 K makes
        # it flow less, until the fade, which takes up less heat the less it
        # flows, offers a second, spurious root (100 kW into 1 mg/s of air
        # under a 10 kPa drive: 5.8e7 K, 10 kW withheld). Heat a stream limits
        # does not fade (``_WHOLE_HEAT_MDOT``).
        _heat_faded: list[str] = []
        if success:
            assert ctx_check is not None
            for nid, node in self.network.nodes.items():
                wall_q = ctx_check.wall_Q.get(nid, 0.0) if nid in self._wall_coupled_nodes else 0.0
                wall_q -= ctx_check.wall_Q_whole.get(nid, 0.0)
                q_given = _applied_heat(node, extra_Q=wall_q, target_Q=ctx_check.target_Q)
                if q_given == 0.0:
                    continue
                if isinstance(node, MassFlowBoundary) and not self._passes_flow_on(nid):
                    # Its one element carries the flow it is given: the fade
                    # cannot make that root. What it withholds is reported.
                    continue
                m_in = sum(m for m, _, _ in self._node_inflows(nid, ctx=ctx_check))
                phi, _ = cb.mixer_heat_per_unit_flow(m_in)
                taken = m_in * phi
                if _HEAT_FADE_TOL < taken < 1.0 - _HEAT_FADE_TOL:
                    _heat_faded.append(nid)
            if _heat_faded:
                success = False
                consistent = False
                outcome = SolveOutcome.INCONSISTENT
                message = (
                    f"Converged with heated node(s) {_heat_faded} taking up only part of "
                    f"their heat: their flow is below MIXER_HEAT_MDOT_FLOOR "
                    f"({cb.MIXER_HEAT_MDOT_FLOOR:g} kg/s) but not stagnant, a root the "
                    "fade of the heat makes, not the network's. Check heat inputs "
                    "against the flow they heat."
                )

        # An EnergyBoundary(Tt_target) on a node with (next to) no through-flow
        # (#792): Q enters as Q phi(m) / cp, so below MIXER_HEAT_MDOT_FLOOR the
        # target row hardly sees Q and at zero flow not at all -- any Q "meets"
        # the target, or none does. Such a Q is not an answer: a converged solve
        # is demoted, a failed one says why, and neither reports the iterate's
        # Q (it is NaN below).
        _target_stagnant: list[str] = []
        _stagnant_ctx = ctx_check
        if _stagnant_ctx is None and self._target_q_columns:
            # A failed solve has no root propagation: one at final_x, for the
            # inflows it records. Unguarded, as the report's below: the
            # propagation has already succeeded at that x.
            _stagnant_ctx = EvalContext()
            self._propagate_states(final_x, with_relay=False, ctx=_stagnant_ctx)
        for nid, cols in self._target_q_columns.items():
            m_in = sum(m for m, _, _ in self._node_inflows(nid, ctx=_stagnant_ctx))
            if not m_in >= cb.MIXER_HEAT_MDOT_FLOOR:
                _target_stagnant.extend(eb.id for eb, _ in cols)
        if _target_stagnant:
            note = (
                f"EnergyBoundary {_target_stagnant} sets Tt_target on a node with no "
                f"through-flow (below MIXER_HEAT_MDOT_FLOOR, {cb.MIXER_HEAT_MDOT_FLOOR:g} "
                "kg/s): the heat that sets an outlet temperature is undetermined "
                "without flow, so no Q is reported. Drive flow through the node, or "
                "set Q instead."
            )
            if success:
                success = False
                consistent = False
                outcome = SolveOutcome.INCONSISTENT
                message = f"Converged, but {note[0].lower()}{note[1:]}"
            else:
                message = f"{message} {note}"

        # A momentum chamber on the supersonic root of its closure (the
        # states are those of the propagation above). Seen on a channel into a
        # junction before a wide orifice: the junction at Mach 1.46, the
        # channel "leaving" at Mach 1.67 unchoked, the orifice's static
        # pressure rising across it -- reported as converged and consistent.
        #
        # Since #788 the closure has ONE root per Pt (continued past the sonic
        # point, C++ momentum_chamber_residual_and_jacobian), so a chamber is
        # only ever there when its Pt is below the sonic Pt* of its flow: its
        # area cannot carry the flow at that stagnation pressure. That is a
        # CHOKED-BOUNDED junction, the under-expanded exit a pressure boundary
        # takes as "choked bounded" (#636), when a choked duct of no larger
        # area discharges into it and nothing reads its static pressure; it is
        # accepted and reported as such. Anything else is refused.
        _supersonic: list[str] = []
        _choked_faces: list[str] = []
        _supersonic_notes: list[str] = []
        _choked_bounded: list[str] = []
        if success:
            assert ctx_check is not None
            for nid, node in self.network.nodes.items():
                if (
                    not isinstance(node, MomentumChamberNode)
                    or node.regime == "incompressible"
                    or not node.area
                    or nid in ctx_check.T_no_gas
                ):
                    continue
                M = float(node.mach(self._get_node_state(node, final_x, ctx_check)))
                if M > 1.0 + _SUPERSONIC_CHAMBER_TOL:
                    bounded, why = self._choked_bounded_junction(nid, final_x, ctx=ctx_check)
                    if bounded is not None:
                        _choked_bounded.append(nid)
                        ctx_check.choked_bounded[nid] = bounded
                        continue
                    _supersonic.append(nid)
                    _supersonic_notes.append(f"'{nid}' ({why})")
            # A merge chamber's main face has a sonic limit of its own (#1563).
            _choked_faces = [
                nid
                for nid, node in self.network.nodes.items()
                if nid not in ctx_check.T_no_gas
                and nid not in _supersonic
                and self._main_face_choked(nid, node, final_x, ctx_check)
            ]
            _fast_inlets = self._stations_entered_past_sonic(final_x, ctx_check)
            if _fast_inlets and not (_supersonic or _choked_faces):
                success = False
                consistent = False
                outcome = SolveOutcome.INCONSISTENT
                message = (
                    f"Converged with a duct leaving crossflow station(s) {_fast_inlets} faster "
                    "than sound: its static pressure there is below the sonic one of its flow in "
                    "its section, which no duct's inlet has. The section is a throat: it is the "
                    "narrowest after the station, or more flow joins there than it can carry. "
                    "Lower the pressure ratio, or give the duct more area."
                )
            if _choked_faces and not _supersonic:
                success = False
                consistent = False
                outcome = SolveOutcome.INCONSISTENT
                message = (
                    f"Converged with the main inlet's face of merge chamber(s) {_choked_faces} "
                    "choked, or below zero pressure if incompressible: the outlet's impulse less the side streams' is below the least "
                    "any flow of the main stream's mass flux has in the chamber's area, so "
                    "the state there is a bound, not a solution. The chamber's area may be "
                    "too small for the flow, or the side streams too strong."
                )
            if _supersonic:
                success = False
                consistent = False
                outcome = SolveOutcome.INCONSISTENT
                message = (
                    f"Converged with momentum chamber(s) {', '.join(_supersonic_notes)} "
                    "below the sonic limit of its area: its total pressure is less than "
                    "the least any flow of its mass flux has at its area (the sonic "
                    "Pt*), so the chamber has no subsonic state, and none is a choked "
                    "duct's under-expanded exit (a choked-bounded junction: one choked "
                    "compressible channel of no larger area feeding the chamber, and no "
                    "element reading its static pressure). Usually the element downstream "
                    "is no restriction for that flow -- check its geometry -- or the "
                    "chamber's area is smaller than the flow it is given needs."
                )

        _impossible: list[dict[str, Any]] = []
        if not success:
            try:
                _hint = self._declared_direction_hints(final_x)
            except Exception:  # noqa: BLE001 -- a diagnostic never breaks a solve
                _hint = ""
            if _hint:
                message = f"{message} {_hint}"
            _impossible = self._impossible_requests(final_x, ctx_check or _stagnant_ctx)
            if _impossible:
                _told = {*_T_clamped, *_supersonic}
                message = f"{message} {_impossible_request.note(_impossible, _told)}"
            warnings.warn(
                f"NetworkSolver did not converge: {message} "
                f"(|F|={final_norm:.3e}). "
                "Returning best iterate.",
                stacklevel=2,
            )

        # Store solution for warm-start reuse
        self._last_x = final_x.copy()

        # Decompose final residual vector into per-unknown contributions.
        # One extra _residuals() call; same cost as a single Newton step.
        # Guard with try-except: mocked or patched _residuals_and_jacobian in
        # tests may raise, and diagnostic collection must never break the caller.
        try:
            _res_final = self._residuals(final_x)
            _breakdown = {
                name: float(abs(r)) for name, r in zip(self.unknown_names, _res_final, strict=False)
            }
            _worst = sorted(_breakdown.items(), key=lambda kv: kv[1], reverse=True)[:10]
        except Exception:
            _breakdown = {}
            _worst = []

        # Store diagnostic data
        self._diagnostic_data = {
            "x0": x0_use.copy(),
            "solution": final_x.copy(),
            "converged": success,
            "final_norm": final_norm,
            "message": message,
            "unknown_names": self.unknown_names.copy(),
            "solver_method": method,
            "solver_options": options.copy() if options else {},
            "wall_time": getattr(self, "_wall_time", None),
            "convergence_history": _history,
            "residual_breakdown": _breakdown,
            "worst_residuals": [{"name": n, "residual": v} for n, v in _worst],
            "lm_started_at_eval": _lm_started_at_eval[0],
            "stall_handover": _hybr_watch.fired,
            "lm_stall": _lm_watch.fired,
            "solver_settings_used": {
                "method": method,
                "init_strategy": init_strategy,
                "timeout": timeout,
                "stall_handover": self._stall_handover,
                **options,
            },
        }

        sol_dict = dict(zip(self.unknown_names, final_x, strict=False))
        # A recirculation tear's Tt unknown is internal (#1451): the node
        # reports its own Tt, as any node; __x_solution__ keeps the unknown.
        for nid in self._tear_index:
            sol_dict.pop(f"{nid}{TEAR_SUFFIX}", None)
        # A choked-bounded junction reports as the plenum its root is (P = Pt);
        # its P unknown is the closure's continuation past the sonic point
        # (#788), which no other row reads. __x_solution__ keeps the unknown.
        for nid in _choked_bounded:
            assert ctx_check is not None
            sol_dict[f"{nid}.P"] = float(ctx_check.choked_bounded[nid]["P"])

        # Propagate once at final_x (best iterate) into ctx_root, not the
        # last trial point the solver happened to evaluate.  This is cheap:
        # forward T/Y propagation only, no residuals or Jacobian. Unguarded on
        # purpose: final_x is always best_x, which is x0 (a start that raised
        # returned through _failed_start_result above) or an iterate whose
        # residuals were evaluated without an exception (best_x is set only on
        # that branch of _residuals_scaled), so the propagation has already
        # succeeded at that x (kernel warm starts move an inner root by its
        # tolerance only). #1262 review: the equilibrium combustor now raises
        # where its solve does not converge.
        ctx_root = EvalContext()
        self._propagate_states(final_x, ctx=ctx_root, record_boundary_arrivals=True)
        # From here on a node's own wall heat is what it took up: the rest was
        # never taken from the wall's other side (_node_heat_share, #1644).
        for nid, q in ctx_root.wall_Q_own.items():
            share, _ = self._node_heat_share(nid, final_x, ctx_root)
            if share < 1.0:
                ctx_root.wall_Q_own[nid] = share * q
                ctx_root.wall_Q[nid] = (ctx_root.wall_Q[nid] - q) + share * q
        if ctx_check is not None:
            ctx_root.choked_bounded = dict(ctx_check.choked_bounded)
        if success:
            for nid, (T, Y) in self._gas_at_rest(final_x, ctx_root).items():
                nd = ctx_root.nodes[nid]
                nd.Tt, nd.Y = T, Y
                if nd.T_unburned is not None:
                    nd.T_unburned = nd.T_burned = T
                ctx_root.T_no_gas.discard(nid)
        from combaero import mass_to_mole

        station_pt = self._report_moving_nodes(final_x, sol_dict, ctx=ctx_root)
        for nid, derived in ctx_root.nodes.items():
            T, Y = derived.Tt, derived.Y
            # The node's stagnation T; ".T" is its static T (#782), set below once
            # the state is evaluable (a node with no gas state keeps T = Tt).
            sol_dict[f"{nid}.Tt"] = T
            sol_dict[f"{nid}.T"] = T
            for i, yi in enumerate(Y):
                sol_dict[f"{nid}.Y[{i}]"] = float(yi)

            # Store mole fractions as well (cheap, prevents redundant conversions)
            X = mass_to_mole(np.array(Y))
            for i, xi in enumerate(X):
                sol_dict[f"{nid}.X[{i}]"] = float(xi)

            # Node-specific diagnostics (e.g. mach, transport/thermo properties).
            # A node at or below 0 K has no thermodynamic state to report:
            # flagged, not evaluated. Any other node a failed solve leaves
            # unevaluable reports nothing, as the elements below do; on a
            # successful solve that is a bug and raises.
            node = self.network.nodes[nid]
            if nid in ctx_root.T_no_gas:
                sol_dict[f"{nid}.no_gas_state"] = 1.0
                continue
            try:
                state = self._report_state(node, final_x, ctx=ctx_root)
                sol_dict[f"{nid}.mach"] = node.mach(state)
                diag = dict(node.diagnostics(state)) if hasattr(node, "diagnostics") else {}
                # The static T: a momentum chamber's is the one its closure
                # solved (its diagnostics' "T_static", reported as "<node>.T"
                # only; the "<chamber>.T_static" alias went in 0.9.0); any
                # other node's is the state's (Tt at a plenum or
                # incompressible node).
                T_static = diag.pop("T_static", None)
                for key, val in diag.items():
                    sol_dict[f"{nid}.{key}"] = val
                sol_dict[f"{nid}.T"] = float(state.T if T_static is None else T_static)
                if nid in station_pt:
                    sol_dict[f"{nid}.Pt"], sol_dict[f"{nid}.mach"] = station_pt[nid]
            except (ValueError, RuntimeError) as exc:
                if success:
                    raise
                self._record_diagnostics_exception(exc, f"node '{nid}'")

        # Element-specific diagnostics (e.g. throat Mach, P-ratio)
        from .components import (
            MultiPortChamberBase as _MultiPortChamberBase,
        )
        from .components import (
            TeeJunctionElement as _TeeJunctionElement,
        )

        sol_dict["__element_diag__"] = {}
        for eid, element in self.network.elements.items():
            try:
                m_indices = self._unknown_indices.get(eid, [])
                if isinstance(element, _TeeJunctionElement):
                    nodes = self.network.nodes
                    state_com = self._report_state(
                        nodes[element.common_node], final_x, ctx=ctx_root
                    )
                    state_straight = self._report_state(
                        nodes[element.straight_node], final_x, ctx=ctx_root
                    )
                    state_branch = self._report_state(
                        nodes[element.branch_node], final_x, ctx=ctx_root
                    )
                    if m_indices:
                        state_com.m_dot = float(final_x[m_indices[0]])
                        state_branch.m_dot = float(final_x[m_indices[1]])
                        state_straight.m_dot = float(final_x[m_indices[0]]) - float(
                            final_x[m_indices[1]]
                        )
                    diag = element.diagnostics(state_com, state_straight, state_branch)
                elif isinstance(element, _MultiPortChamberBase):
                    nodes = self.network.nodes
                    port_states = [
                        self._report_state(nodes[pid], final_x, ctx=ctx_root)
                        for pid in element.port_nodes
                    ]
                    P_jct_val = float(final_x[m_indices[0]]) if m_indices else 0.0
                    # Per-port mdots in junction convention (positive = out of
                    # junction), same sign-mapping the residual call uses.
                    port_mdots: list[float] = []
                    for i, outer_id in enumerate(element._port_element_ids):
                        outer_indices = self._unknown_indices.get(outer_id, [])
                        outer_mdot = float(final_x[outer_indices[0]]) if outer_indices else 0.0
                        port_mdots.append(element._port_signs[i] * outer_mdot)
                    diag = element.diagnostics(port_states, P_jct_val, port_mdots)
                else:
                    state_in = self._report_state(
                        self.network.nodes[element.from_node], final_x, ctx=ctx_root
                    )
                    state_out = self._report_state(
                        self.network.nodes[element.to_node], final_x, ctx=ctx_root
                    )
                    # Inject solved m_dot so velocity-dependent diagnostics (e.g. Mach) are correct
                    if m_indices:
                        m_solved = float(final_x[m_indices[0]])
                        state_in.m_dot = m_solved
                        state_out.m_dot = m_solved
                    # An end at a PressureBoundary that RECEIVES this element's
                    # flow reports the gas arriving, not the boundary's set Tt/Y.
                    for end_id, end_state in (
                        (element.to_node, state_out),
                        (element.from_node, state_in),
                    ):
                        arrival = ctx_root.boundary_arrivals.get((end_id, eid))
                        if arrival is not None:
                            end_state.Tt = arrival[0]
                            end_state.Y = arrival[1]
                    self._chamber_face(element, self.network.nodes[element.to_node], state_out)
                    flows = self._network_flows(element, final_x)
                    temps = self._network_temperatures(
                        element,
                        float(state_in.m_dot),
                        flows,
                        final_x,
                        lagged=False,
                        ctx=ctx_root,
                    )
                    diag_kw: dict[str, Any] = {}
                    if flows is not None:
                        diag_kw["flows"] = flows
                        if temps is not None:
                            diag_kw["temperatures"] = temps
                    if eid in self._elem_diagnostics_eval_ctx:
                        diag_kw["eval_ctx"] = ctx_root
                    diag = element.diagnostics(state_in, state_out, **diag_kw)
            except (ValueError, RuntimeError) as exc:
                # A failed solve can end on a state no element can evaluate
                # (a negative pressure from a diverging iterate). Raising here
                # threw away the auto-retry that would have recovered it (#536:
                # a tee with port steps, recovered by the warm-start retry), so
                # a FAILED solve reports no diagnostics for that element
                # instead, and records why in __caught_exceptions__ (#810),
                # strict mode or not: a failed state is expected to be
                # unevaluable, as a rejected probe is. A converged state that
                # cannot be evaluated is a bug and still raises; the
                # admissibility checks above demote the non-physical roots
                # (#810: a negative node pressure) before this runs.
                if success:
                    raise
                self._record_diagnostics_exception(exc, f"element '{eid}'")
                diag = {}
            _station_ends(diag, element, station_pt)
            sol_dict["__element_diag__"][eid] = diag
            for key, val in diag.items():
                sol_dict[f"{eid}.{key}"] = val

        # Wall-specific thermodynamics. With coupling off the walls applied no
        # heat, so they report none: a Q computed here would be heat the
        # solution never saw (#481).

        walls = self.network.walls if self.network.thermal_coupling_enabled else {}
        reader = _WallReader(self, final_x, ctx_root)
        for wid, wall in walls.items():
            if wall.one_sided:
                self._report_one_sided_wall(wid, wall, reader, sol_dict, ctx=ctx_root)
                continue
            # The same exchange as in the residual evaluation (#627)
            ex = reader.exchange(wall)
            if ex is not None:
                assert ex.b is not None
                obj_a, tgt_a, ch_result_a = ex.a.obj, ex.a.target, ex.a.ch
                obj_b, tgt_b, ch_result_b = ex.b.obj, ex.b.target, ex.b.ch
                cap_a, cap_b, wall_res, counterflow = ex.cap_a, ex.cap_b, ex.result, ex.counterflow
                ctx_root.wall_results[wid] = wall_res

                gas = self._wall_gas(wall, ex.a, ex.b)
                side, flowing = (
                    ("b", ch_result_b) if cap_a.share <= cap_b.share else ("a", ch_result_a)
                )
                passed = wall.with_heat_share(
                    wall_res,
                    cap_a.share * cap_b.share,
                    side,
                    flowing.h,
                    flowing.T_aw,
                    (obj_a.surface.area, obj_b.surface.area),
                    gas.get(f"gas_{side}"),
                )
                Q_passed = passed.Q
                sol_dict[f"{wid}.Q"] = Q_passed
                sol_dict[f"{wid}.T_hot"] = passed.T_hot
                # The exchange: UA, NTU on the smaller capacity rate, and the
                # effectiveness Q / (C_min dT), of the wall alone where it shares a
                # stream (0 between two reservoirs).
                C_min = min(cap_a.C, cap_b.C)
                sol_dict[f"{wid}.UA"] = float(wall_res.UA)
                sol_dict[f"{wid}.NTU"] = (
                    float(wall_res.UA) / C_min if 0.0 < C_min < math.inf else 0.0
                )
                sol_dict[f"{wid}.effectiveness"] = passed.share * ex.effectiveness
                sol_dict[f"{wid}.counterflow"] = float(counterflow)

                # Heat injected into a node that cannot take it -- a pressure
                # boundary, whose state is fixed -- leaves the network with the stream
                # crossing that boundary: the network is the control volume
                # and the far side is out of scope. Report it, so the balance
                # closes: the stream leaves with m h(T_upstream) + Q_wall_out.
                # Q > 0 flows A -> B, so A's target receives -Q and B's +Q.
                q_to_boundary = 0.0
                if tgt_a != tgt_b:
                    for tgt, q_in in ((tgt_a, -Q_passed), (tgt_b, Q_passed)):
                        if tgt in self._wall_coupled_nodes:
                            continue
                        if self.network.nodes[tgt].is_flow_boundary:
                            q_to_boundary += q_in
                            key = f"{tgt}.Q_wall_out"
                        else:
                            # A node that takes no heat (a WallNode): no
                            # stream carries it anywhere, so it is withheld,
                            # not 'out' (#481).
                            key = f"{tgt}.Q_withheld"
                        sol_dict[key] = sol_dict.get(key, 0.0) + q_in
                sol_dict[f"{wid}.Q_to_boundary"] = q_to_boundary
                sol_dict[f"{wid}.h_a"] = float(ch_result_a.h)
                sol_dict[f"{wid}.h_b"] = float(ch_result_b.h)
                sol_dict[f"{wid}.T_aw_a"] = float(ch_result_a.T_aw)
                sol_dict[f"{wid}.T_aw_b"] = float(ch_result_b.T_aw)
                # The film on its side (#386): eta_bar, M, DR, envelope flag.
                for ch in (ch_result_a, ch_result_b):
                    for key, val in (getattr(ch, "film", None) or {}).items():
                        sol_dict[f"{wid}.{key}"] = float(val)
                # The radiation on its faces (#793): q_rad [W/m^2 of that
                # face], Q_rad [W], the face's surface T and eps_g.
                for key, val in passed.radiation.items():
                    sol_dict[f"{wid}.{key}"] = val

                # Temperature profile [K], side A to side B: from wall_res
                # (k(T) at its fixed point, h floored as the coupling floors it).
                sol_dict[f"{wid}.T_interface"] = passed.profile
                # 1 when every layer's k came from its material's sourced range,
                # 0 when any followed the k(T) envelope (#882).
                sol_dict[f"{wid}.material_in_range"] = float(all(passed.layers_in_range))
                # 1 when the layers' k(T) loop settled, 0 when it stopped at
                # its cap (#1170); 1 with no k(T) layer.
                sol_dict[f"{wid}.kT_converged"] = float(wall_res.kT_converged)

        # Heat an energy boundary gives a node that the node does not take up:
        # below a 1 mg/s floor the heat taken up fades to none at zero flow
        # (cb.mixer_heat_per_unit_flow), so only a stagnant node withholds any
        # (#481). And the heat a 'fraction' boundary applied.
        for nid, node in self.network.nodes.items():
            ebs = getattr(node, "energy_boundaries", None) or []
            has_wall_eb = nid in self._wall_coupled_nodes
            if not ebs and not has_wall_eb:
                continue
            wall_q = ctx_root.wall_Q.get(nid, 0.0) if has_wall_eb else 0.0
            # An undetermined Tt_target heat (no through-flow) applies none.
            q_given = _applied_heat(
                node,
                extra_Q=wall_q,
                target_Q=ctx_root.target_Q,
                exclude_ids=_target_stagnant,
            )
            frac = sum(float(eb.fraction) for eb in ebs)
            inflows = self._node_inflows(nid, ctx=ctx_root)
            m_in = sum(m for m, _, _ in inflows)
            # Always reported, 0.0 when nothing is withheld: which keys a
            # result has follows the network, never a solved value. Above the
            # floor phi = 1/m_in, and m_in * (1/m_in) can round to 1 - 1 ulp
            # (m_in = 7.3), so that remainder is snapped to zero rather than
            # reported as heat withheld.
            withheld = 0.0
            # The node's own walls gave it what it took up, no more (#1644).
            # Nor does what its streams limit fade, down to _WHOLE_HEAT_MDOT.
            q_own = ctx_root.wall_Q_own.get(nid, 0.0) + ctx_root.wall_Q_whole.get(nid, 0.0)
            q_fading = q_given - q_own
            if q_fading != 0.0:
                phi, _ = cb.mixer_heat_per_unit_flow(m_in)
                withheld = q_fading * (1.0 - m_in * phi)
                if abs(withheld) <= _WITHHELD_RTOL * abs(q_fading):
                    withheld = 0.0
            late = ctx_root.wall_Q_late.get(nid, 0.0)
            withheld += late
            q_own -= late
            sol_dict[f"{nid}.Q_withheld"] = sol_dict.get(f"{nid}.Q_withheld", 0.0) + withheld
            if frac != 0.0 and not isinstance(node, CombustorNode) and m_in > 0.0:
                Y_mix = np.zeros(self._n_species)
                H = 0.0
                for m, Tt, Y in inflows:
                    X = cb.mass_to_mole(list(Y))
                    H += m * float(cb.h_mass(Tt, X))
                    Y_mix += m * np.asarray(Y, dtype=float)
                X_mix = cb.mass_to_mole(list(Y_mix / m_in))
                h_ref = float(cb.h_mass(cb.SENSIBLE_ENTHALPY_REF_T, X_mix))
                sol_dict[f"{nid}.Q_fraction"] = frac * (H - m_in * h_ref)
            elif frac != 0.0 and isinstance(node, CombustorNode) and m_in > 0.0:
                # On a combustor the fraction is of the PRODUCTS' sensible
                # enthalpy at T_ad (#481): h_out - h_ref = (1+f)(h_ad - h_ref)
                # + Q phi, so the heat it applied is f m (h_out - h_ref - Q
                # phi)/(1+f) from the solved products. Unreported, the ledger
                # saw an unexplained imbalance and demoted the root.
                st = self._get_node_state(node, final_x, ctx_root)
                X_b = list(st.X)
                h_out = float(cb.h_mass(float(st.Tt), X_b))
                h_ref = float(cb.h_mass(cb.SENSIBLE_ENTHALPY_REF_T, X_b))
                phi, _ = cb.mixer_heat_per_unit_flow(m_in)
                sol_dict[f"{nid}.Q_fraction"] = (
                    frac * m_in * (h_out - h_ref - q_fading * phi - q_own / m_in) / (1.0 + frac)
                )
            # No fraction, or no flow for it to be a fraction of: none applied.
            sol_dict.setdefault(f"{nid}.Q_fraction", 0.0)
            # The heat each user boundary applied, in every mode (#792): the
            # declared Q, a Tt_target's SOLVED Q (its unknown at final_x, NaN
            # when no through-flow determines it), plus its share of the
            # fraction heat; summed per node as {node}.Q. > 0 heats the fluid.
            # A wall's heat is its wall's {wid}.Q.
            q_frac = float(sol_dict.get(f"{nid}.Q_fraction", 0.0))
            for eb in ebs:
                share = q_frac * float(eb.fraction) / frac if frac != 0.0 else 0.0
                undetermined = eb.id in _target_stagnant
                if eb.is_target and eb.id in ctx_root.target_Q:
                    base_q = float(ctx_root.target_Q[eb.id])
                else:
                    base_q = float(eb.Q)
                sol_dict[f"{eb.id}.Q"] = math.nan if undetermined else base_q + share
            if ebs:
                sol_dict[f"{nid}.Q"] = float(sum(sol_dict[f"{eb.id}.Q"] for eb in ebs))

        # Second law per element and the network's control-volume ledger
        # (#545). Both demote, below. Evaluated where the root finder
        # converged; a diverged iterate has no balance worth reporting.
        verdicts: dict[str, dict[str, Any]] = {}
        wall_verdicts: dict[str, dict[str, Any]] = {}
        ledger: dict[str, Any] = {}
        if converged:
            from .second_law import SecondLawReport

            report = SecondLawReport(self, final_x, sol_dict, ctx=ctx_root)
            verdicts = report.element_verdicts()
            wall_verdicts = report.wall_verdicts()
            try:
                ledger = report.ledger()
            except (ValueError, RuntimeError) as exc:
                # a report, never a reason for the solve to raise
                ledger = {"error": str(exc)}
        for eid, verdict in verdicts.items():
            if "sigma_norm" in verdict:
                sol_dict[f"{eid}.sigma_norm"] = verdict["sigma_norm"]
                sol_dict["__element_diag__"].setdefault(eid, {})["sigma_norm"] = verdict[
                    "sigma_norm"
                ]
        sol_dict["__second_law__"] = verdicts
        sol_dict["__second_law_failures__"] = sorted(
            eid for eid, v in verdicts.items() if v["verdict"] == "fail"
        )
        # Each ThermalWall as its own control volume (#551), kept apart from the
        # per-element verdicts the GUI attributes to canvas elements.
        sol_dict["__second_law_walls__"] = wall_verdicts
        sol_dict["__second_law_wall_failures__"] = sorted(
            wid for wid, v in wall_verdicts.items() if v["verdict"] == "fail"
        )
        sol_dict["__ledger__"] = ledger

        # A root whose control volume does not close in mass or energy is not
        # a solution of the network, whatever |F| says (#552). The bound sits
        # 9x above the worst closure of any accepted solve in the suite.
        if success and ledger and "error" not in ledger:
            from .second_law import LEDGER_CLOSURE_TOL

            _rel = {kind: ledger.get(f"{kind}_closure_rel") for kind in ("mass", "energy")}
            _open = {
                kind: float(v)
                for kind, v in _rel.items()
                if v is not None and not abs(float(v)) <= LEDGER_CLOSURE_TOL  # NaN is open
            }
            if _open:
                success = False
                consistent = False
                outcome = SolveOutcome.INCONSISTENT
                message = (
                    "Converged to a root whose network balance does not close: "
                    + ", ".join(f"{k} {v:+.2e} relative" for k, v in _open.items())
                    + f" (bound {LEDGER_CLOSURE_TOL:.0e}). See __ledger__."
                )
                warnings.warn(f"NetworkSolver: {message}", stacklevel=2)

        # A root on which some element destroys entropy -- manufactures flow
        # work on its most favourable heat path -- is not a physical answer
        # (#598). Demoted like an open ledger. On the stress sweep at the
        # switch, the roots this newly refuses were an ejector entraining more
        # power than its primary jet carries and a lossless (loss_factor = 0)
        # ideal-tee split at Mach, both outside their models. The walls' own
        # check stays a report: it was not part of that audit.
        _sigma_bad = list(sol_dict["__second_law_failures__"])
        if success and _sigma_bad:
            from .second_law import SIGMA_TOL

            success = False
            consistent = False
            outcome = SolveOutcome.INCONSISTENT
            _worst_sigma = {
                eid: float(verdicts[eid].get("sigma_norm_high", float("nan"))) for eid in _sigma_bad
            }
            message = (
                "Converged to a root that violates the second law at "
                + ", ".join(f"{eid} (sigma_norm_high {s:+.2e})" for eid, s in _worst_sigma.items())
                + (
                    ": the element creates flow work"
                    if all(eid in self.network.elements for eid in _sigma_bad)
                    else ": the control volume creates flow work"
                )
                + f" (bound -{SIGMA_TOL:.0e}). "
                "See __second_law__."
            )
            # An element that knows why its own closure creates flow work at
            # this root names the cause (an ideal tee below f ~ M^2/4).
            for eid in _sigma_bad:
                hint = getattr(self.network.elements.get(eid), "second_law_hint", None)
                text = hint(sol_dict) if callable(hint) else ""
                if text:
                    message = f"{message} {text}"
            warnings.warn(f"NetworkSolver: {message}", stacklevel=2)

        # Compressors and turbines (#893): a root with the flow reversed is a
        # surging compressor or a turbine driven backwards, which the fixed
        # pressure ratio cannot describe: refused, never returned.
        for eid, el in self.network.elements.items():
            if not isinstance(el, TurbomachineElement):
                continue
            m_tm = float(sol_dict.get(f"{eid}.m_dot", 0.0))
            if converged and m_tm < -FLOW_REVERSAL_M_SCALE:
                # The cause first: the ledger and second law, which price the
                # machine forward, may already have demoted this root.
                kind = "compressor" if not el.expansion else "turbine"
                why = (
                    f"{type(el).__name__} '{eid}': the flow through it is reversed "
                    f"({m_tm:.4g} kg/s); a {kind} at a fixed pressure ratio "
                    f"{el.pressure_ratio:g} has no reversed operating point "
                    "(surge, or driven backwards). Check what drives the flow."
                )
                message = why if success else f"{why} {message}"
                success = False
                consistent = False
                outcome = SolveOutcome.INCONSISTENT
                warnings.warn(f"NetworkSolver: {why}", stacklevel=2)

        # Fuel controllers (#892): report the fuel flow and the equivalence ratio
        # the combustor reached, and refuse a root on the other side of
        # stoichiometric -- a target has a lean and a rich root, and the one
        # asked for is the answer, never the other.
        for fid, fnode in self.network.nodes.items():
            if not isinstance(fnode, FuelBoundary):
                continue
            phi, T_without = self._fuel_reactant_view(fnode, final_x, sol_dict, ctx=ctx_root)
            m_fuel = self._boundary_m_dot(fnode, ctx_root)
            sol_dict[f"{fid}.m_dot"] = m_fuel
            sol_dict[f"{fid}.phi"] = phi
            sol_dict[f"{fid}.Tt_target"] = float(fnode.Tt_target)
            sol_dict[f"{fid}.Tt_without_fuel"] = T_without
            sol_dict[f"{fid}.rich_branch"] = 1.0 if fnode.branch == "rich" else 0.0
            # Inside Stage 1 of _solve_fuel_fixed_staged the fuel flow is held
            # fixed only to measure the network's oxidizer flow (#1444): skip
            # the target-branch refusals there, never on the final solve.
            frozen = getattr(self, "_in_fuel_fixed_stage", False) and fnode._frozen_ln_m is not None
            other = not frozen and (
                (fnode.branch == "lean" and phi > 1.0 + 1e-6)
                or (fnode.branch == "rich" and phi < 1.0 - 1e-6)
            )
            if success and not other:
                streams, _ = self._fuel_inflows(fnode, final_x, ctx=ctx_root)
                if sum(m for m, _, _ in streams) <= _FUEL_MIN_OXIDIZER_FLOW:
                    success = False
                    consistent = False
                    outcome = SolveOutcome.INCONSISTENT
                    message = (
                        f"FuelBoundary '{fid}': the combustor {fnode.combustor!r} gets no "
                        "oxidizer flow at this root: the fuel has nothing to burn with, and "
                        "the target is met only by vanishing flows."
                    )
                    warnings.warn(f"NetworkSolver: {message}", stacklevel=2)
                elif not frozen and fnode.branch == "rich" and fnode.Tt_target <= T_without:
                    # The fuel-as-coolant root: rich, at or below the
                    # oxidizer's Tt at this root. Refused by rule, as before the
                    # solve, so the outcome does not depend on Newton finding
                    # it. The same reason as a refusal before the solve.
                    success = False
                    consistent = False
                    outcome = SolveOutcome.INCONSISTENT
                    _, Y_f = self._fuel_inflows(fnode, final_x, ctx=ctx_root)
                    message = (
                        f"FuelBoundary '{fid}': the rich root found (phi {phi:.3g}) is refused. "
                        + self._fuel_window_reason(fnode, streams, Y_f, T_without, "")
                    )
                    warnings.warn(f"NetworkSolver: {message}", stacklevel=2)
            if success and other:
                success = False
                consistent = False
                outcome = SolveOutcome.INCONSISTENT
                message = (
                    f"FuelBoundary '{fid}': the root found is {'rich' if phi > 1.0 else 'lean'} "
                    f"(phi {phi:.3f}), not the {fnode.branch} one asked for. Give "
                    "m_dot_guess on the requested side, or check that the target is "
                    "reachable on it."
                )
                start = self._fuel_starts.get(fid)
                note = start.note if start is not None else ""
                if note:
                    message = f"{message} {note}"
                warnings.warn(f"NetworkSolver: {message}", stacklevel=2)
            if not success:
                streams, Y_f = self._fuel_inflows(fnode, final_x, ctx=ctx_root)
                m_ox = sum(m for m, _, _ in streams)
                where = ""
                start = self._fuel_starts.get(fid)
                start_ox = start.oxidizer if start is not None else []
                if m_ox <= max(_FUEL_MIN_OXIDIZER_FLOW, 1e-6 * m_fuel) and start_ox:
                    # No oxidizer at this point, but the network has one: the
                    # point is far from closing its mass rows. Diagnose with
                    # the oxidizer at the start state.
                    streams, where = start_ox, " (oxidizer at the start state)"
                    m_ox = sum(m for m, _, _ in streams)
                    try:
                        T_without = self._fuel_T_without(streams)
                    except (ValueError, RuntimeError):
                        T_without = float("nan")
                if m_ox <= max(_FUEL_MIN_OXIDIZER_FLOW, 1e-6 * m_fuel):
                    message = (
                        f"{message} FuelBoundary '{fid}': the combustor {fnode.combustor!r} gets no "
                        "oxidizer flow at this point: the fuel has nothing to burn with."
                    )
                else:
                    reason = self._fuel_window_reason(fnode, streams, Y_f, T_without, where)
                    if reason and reason not in message:
                        message = f"{message} {reason}"

        # An effusion plate with no cooling path (#998): no coolant through its
        # holes and no gas flow on its other side, so nothing takes heat from
        # it and its wall temperature is undetermined (NaN in its keys). The
        # flow root is fine; the plate's answer is not one. Refused like a
        # Tt_target with no through-flow (#792): a converged solve is demoted,
        # a failed one says why. What would model it: the comment at
        # EffusionPlateElement.wall_heat_transfer.
        _wall_undetermined = sorted(
            eid
            for eid, diag in (sol_dict.get("__element_diag__") or {}).items()
            if float(diag.get("no_cooling_path", 0.0)) == 1.0
        )
        if _wall_undetermined:
            note = (
                "EffusionPlateElement "
                + ", ".join(f"'{eid}'" for eid in _wall_undetermined)
                + ": no cooling path: wall T undetermined (heats until failure). No "
                "coolant flows through its holes and its gas side has no flow (a "
                "plenum, or a chamber with none), so nothing takes heat from the "
                "plate; radiation, backside convection and conduction to its mounts "
                "are not modelled. Drive coolant through it, or discharge it into a "
                "flowing chamber."
            )
            if success:
                success = False
                consistent = False
                outcome = SolveOutcome.INCONSISTENT
                message = f"Converged, but {note}"
                warnings.warn(f"NetworkSolver: {message}", stacklevel=2)
            else:
                message = f"{message} {note}"
        # Reported only (#998): plates with a face above their material's
        # limit -- in hot gas with no coolant, the adiabatic T_aw.
        _wall_above_limit = sorted(
            eid
            for eid, diag in (sol_dict.get("__element_diag__") or {}).items()
            if float(diag.get("wall_above_limit", 0.0)) == 1.0
        )

        # Incompressible validity (#588): each element on an incompressible
        # closure against one Mach limit. REPORTED only.
        validity: dict[str, dict[str, Any]] = {}
        if converged:
            from .compressibility import validity_verdicts

            validity = validity_verdicts(
                self.network,
                sol_dict.get("__element_diag__") or {},
                float(self.incompressible_mach_limit),
                {nid: sol_dict.get(f"{nid}.mach") for nid in self.network.nodes},
            )
        sol_dict["__incompressible_validity__"] = validity
        sol_dict["__incompressible_warnings__"] = sorted(
            eid for eid, v in validity.items() if v["verdict"] == "warn"
        )

        sol_dict["__complete_states__"] = self.extract_complete_states(sol_dict)
        sol_dict["__success__"] = success
        sol_dict["__message__"] = message
        sol_dict["__final_norm__"] = final_norm
        # Why the solve ended, split into the two questions ``__success__``
        # conflates: did the root finder get there, and is what it found
        # physically admissible. ``__success__`` keeps its meaning -- both.
        sol_dict["__converged__"] = bool(converged)
        sol_dict["__consistent__"] = consistent
        sol_dict["__inconsistent_elements__"] = list(_bad_junctions)
        sol_dict["__P_nonpositive__"] = list(_P_nonpositive)
        sol_dict["__T_clamped__"] = list(_T_clamped)
        sol_dict["__heat_faded__"] = list(_heat_faded)
        sol_dict["__heat_undetermined__"] = list(_target_stagnant)
        sol_dict["__wall_undetermined__"] = _wall_undetermined
        sol_dict["__wall_above_limit__"] = _wall_above_limit
        sol_dict["__supersonic_chambers__"] = _supersonic + _choked_faces
        sol_dict["__choked_bounded_junctions__"] = list(_choked_bounded)
        sol_dict["__impossible__"] = _impossible
        sol_dict["__outcome__"] = outcome
        # The rows carrying the residual, largest first. Already computed for
        # the diagnostic payload; a failed solve is far easier to read with
        # them than with a single norm.
        sol_dict["__worst_residuals__"] = [{"name": n, "residual": v} for n, v in _worst]
        sol_dict["__unknown_names__"] = list(self.unknown_names)
        sol_dict["__x_solution__"] = list(final_x)
        # Convergence history: per-eval (eval_idx, t_elapsed_s, residual_norm)
        # triples accumulated by the residuals wrapper. Throttled at 0.1s
        # intervals (or whenever the iterate improves), capped at 1000 points.
        # Used by GUI diagnostics to plot the |F| vs iteration trace -- helps
        # diagnose slow-converging networks ("Newton overshoots 5 steps then
        # damps" vs "monotone but many iterations" tell different stories).
        sol_dict["__convergence_history__"] = list(_history)
        self._last_solve_ctx = ctx_root
        return sol_dict

    def extract_complete_states(self, result: dict[str, float] | None = None) -> dict[str, Any]:
        """
        Extract CompleteState for all network nodes.

        Leverages the existing C++ CompleteState structure for maximum accuracy
        and performance. By default, it uses the solver's internal cached derived
        states populated during solve().

        Args:
            result: Optional dictionary containing node T, P, X and Y. If omitted,
                uses internal solver state from the last solve() call.

        Returns:
            Dictionary mapping node IDs to CompleteState objects.
        """
        import combaero as cb
        from combaero import mass_to_mole

        complete_states = {}

        if result is None:
            # OPTIMIZED: Use cached derived states from _propagate_states
            # Note: This is primarily for manual diagnostic exploration after solve()
            if not self._derived_states:
                return {}

            for nid, (T, Y, _) in self._derived_states.items():
                # For P, we rely on node.P or total P if defined in the network
                node = self.network.nodes[nid]
                P = getattr(node, "P", getattr(node, "Pt", 101325.0))
                X = mass_to_mole(np.array(Y))
                complete_states[nid] = cb.complete_state(T, P, X)
            return complete_states

        # DICT PATH: Consumption from solve() result (as used in the GUI)
        # Try to get composition from first node that has data to use as default
        default_X = None
        for node_id in self.network.nodes:
            # Prefer pre-computed X if available
            if f"{node_id}.X[0]" in result:
                X_list = []
                idx = 0
                while f"{node_id}.X[{idx}]" in result:
                    X_list.append(result[f"{node_id}.X[{idx}]"])
                    idx += 1
                if X_list:
                    default_X = np.array(X_list)
                    break
            elif f"{node_id}.Y[0]" in result:
                Y_list = []
                idx = 0
                while f"{node_id}.Y[{idx}]" in result:
                    Y_list.append(result[f"{node_id}.Y[{idx}]"])
                    idx += 1
                if Y_list:
                    default_X = mass_to_mole(np.array(Y_list))
                    break

        if default_X is None:
            default_X = cb.humid_air_composition(350.0, 101325.0, 0.0)

        for node_id in self.network.nodes:
            try:
                T = result.get(f"{node_id}.T", result.get(f"{node_id}.Tt", 300.0))
                P = result.get(f"{node_id}.P", result.get(f"{node_id}.Pt", 101325.0))

                # Use pre-computed X if available, otherwise fallback to Y-parsing
                X = None
                if f"{node_id}.X[0]" in result:
                    X_list = []
                    idx = 0
                    while f"{node_id}.X[{idx}]" in result:
                        X_list.append(result[f"{node_id}.X[{idx}]"])
                        idx += 1
                    if X_list:
                        X = np.array(X_list)

                if X is None and f"{node_id}.Y[0]" in result:
                    Y_list = []
                    idx = 0
                    while f"{node_id}.Y[{idx}]" in result:
                        Y_list.append(result[f"{node_id}.Y[{idx}]"])
                        idx += 1
                    if Y_list:
                        X = mass_to_mole(np.array(Y_list))

                X = X if X is not None else default_X

                if not (math.isnan(T) or math.isnan(P)):
                    complete_states[node_id] = cb.complete_state(T, P, X)
                else:
                    complete_states[node_id] = None
            except Exception:
                complete_states[node_id] = None

        return complete_states

    def get_diagnostic_report(self) -> dict[str, Any]:
        """
        Generate comprehensive diagnostic report comparing initial guess to final solution.

        Returns:
            Dictionary containing detailed analysis of solver behavior including
            x0 vs solution comparison, convergence metrics, and per-variable analysis.
        """
        if not hasattr(self, "_diagnostic_data"):
            raise RuntimeError("No diagnostic data available. Run solve() first.")

        data = self._diagnostic_data
        x0 = data["x0"]
        solution = data["solution"]
        unknown_names = data["unknown_names"]

        # Calculate differences and statistics
        differences = solution - x0
        abs_differences = np.abs(differences)
        rel_differences = np.abs(differences / (x0 + 1e-10))  # Avoid division by zero

        # Per-variable analysis
        variable_analysis = {}
        for i, name in enumerate(unknown_names):
            variable_analysis[name] = {
                "x0": float(x0[i]),
                "solution": float(solution[i]),
                "difference": float(differences[i]),
                "abs_difference": float(abs_differences[i]),
                "rel_difference": float(rel_differences[i]),
            }

        # Overall statistics
        overall_stats = {
            "max_abs_difference": float(np.max(abs_differences)),
            "mean_abs_difference": float(np.mean(abs_differences)),
            "median_abs_difference": float(np.median(abs_differences)),
            "max_rel_difference": float(np.max(rel_differences)),
            "mean_rel_difference": float(np.mean(rel_differences)),
            "median_rel_difference": float(np.median(rel_differences)),
            "std_difference": float(np.std(differences)),
        }

        # Convergence analysis
        convergence_analysis = {
            "converged": data["converged"],
            "final_norm": data["final_norm"],
            "message": data["message"],
            "wall_time": data["wall_time"],
            "solver_method": data["solver_method"],
            "solver_options": data["solver_options"],
            "num_unknowns": len(unknown_names),
        }

        # Identify most changed variables
        most_changed_indices = np.argsort(abs_differences)[-5:]  # Top 5
        most_changed = [
            {
                "name": unknown_names[i],
                "abs_difference": float(abs_differences[i]),
                "rel_difference": float(rel_differences[i]),
                "x0": float(x0[i]),
                "solution": float(solution[i]),
            }
            for i in reversed(most_changed_indices)
        ]

        return {
            "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
            "variable_analysis": variable_analysis,
            "overall_statistics": overall_stats,
            "convergence_analysis": convergence_analysis,
            "most_changed_variables": most_changed,
            "unknown_names": unknown_names,
        }
