"""The approach pipes of an orifice: which bring it a velocity, and how much.

An orifice in line with a pipe, nothing else at the node between them, is ISO
5167's case: all its flow arrives in the pipe, beta = d / D. At a node other
elements share, a pipe may feed the orifice, feed it in part, or be a branch
that takes flow away; how it was drawn says nothing about that (#554, #1530).
Its flow does.

A plate's loss is what it takes to speed the stream up from its approach to
the hole: with C the discharge coefficient and u the hole's mean velocity,

    dPt = (1/C^2 - 1) (rho u^2 / 2 - KE1),

KE1 the kinetic energy per volume the flow arrives with; KE1 = beta^4 rho
u^2 / 2 is ISO's E = 1 / sqrt(1 - beta^4). KE1 is the mass average over the
streams that make up the flow. Pipe i brings the share s_i of it at the
velocity that share has in the pipe, s_i m / (rho A_i), and what no pipe
brings starts from rest:

    KE1 = sum_i s_i (s_i m / A_i)^2 / (2 rho),  beta_eff^4 = sum_i s_i^3 beta_i^4,

the kinetic-energy (Coriolis) correction of an uneven approach. The velocity
is that of the orifice's own share in the pipe, a choice: where others draw
from it too the stream is faster, and none of that is credited. beta_eff takes
beta's place everywhere: E, the approach's static pressure, the in-pipe Cd
and the recovery.

What enters a node mixes there, so every element that draws from it draws of
each pipe the part it has of everything that enters (#1552),

    s_i = f_i / (what enters the node),  f_i = max(m_i, 0).

One pipe that brings all of it gives beta_i, whatever else draws from the
node, and one that takes flow away 0. The pipe's flow over the ORIFICE's
counts the same gas for every orifice there, and other feeds' gas as the
pipe's: three orifices drawing from one node had two solutions.

The jet's recovery beyond (#645) is weighed alike (#1548): of each jet into a
node a pipe beyond carries the part it has of everything that leaves, s_i. A
pipe narrower than the bore, which only a shared node can have, stands in the
way of (D / d)^2 of the jet's section, and the rest meets the wall around it.
That is a geometric argument of ours, not a sourced one: the handbooks' pipes
are no narrower than the bore. So pipe i takes up

    r_i = min(1, D_i^2 / d^2) s_i

of the jet, which expands from its vena contracta to the velocity it has
there, b_i = r_i d^2 / D_i^2 = s_i min(1, d^2 / D_i^2) of the hole's (#1556):
its own share's, as on the approach side, though the stream may be faster. The
rest comes to rest. C++'s orifice_loss_ratio needs the sums of r_i, r_i b_i
and r_i b_i^2 (``JetBehind``), whatever feeds the hole.

At a solution what enters a node leaves it. At an iterate where it does not,
the larger of the two divides, joined so that no solution lies on a corner
(``_weight``).

m here is the orifice's flow at the solver's iterate, an ordinary unknown of
its row, not the flow the element solves for itself (#651): with the share
inside that solve, a recovering orifice had three consistent flows where
Pt - Pt_far is under about 0.2 of the far node's dynamic head, and its row
jumped from one to another.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

#: The largest beta a pipe counts with at a node other elements share. A pipe
#: there may be as narrow as the bore, or narrower (#1540): its stream reaches
#: the hole at least as fast as it passes it, and the plate would take nothing
#: from it. That limit is singular (E at beta = 1, a loss that vanishes), and a
#: stream that crosses a node with others in it does not arrive whole. Scan on
#: the 300 stress networks `random`, 268 of them with such a pipe, of which
#: 258 solve with these pipes left out: 258, 257, 257, 257 solve at 0.75,
#: 0.80, 0.85, 0.90, then 253 and 243 at 0.95 and 0.98, in up to 40 % more
#: time. The largest value before that knee is the nearest to an orifice in
#: line, which has its own beta up to the pass-through. A network's flows move
#: by at most 3 % of its largest between 0.85 and 0.90, 7 % between 0.75 and
#: 0.90 (medians below 1e-3).
BETA_LIMIT = 0.90


#: Below this Reynolds number, of all that passes the node taken through the
#: hole, there is no jet to recover and no head in the approach: both shares
#: fall to 0. The order of magnitude is physical, the value a choice. Starts
#: of 1e-15 to 1e-13 kg/s on #1242's network (a jet beyond) solve 0 of 6 times
#: at 0, 3 at 1e-6 and 6 at every value tried from 1e-4 to 1000. Starts of
#: 1e-14 to 1e-8 kg/s of 14 nodes with one to seven orifices drawing from them
#: solve 3 of 42 times without it for the approach, 21 at 0.01, 37 at 10, 38
#: at 1000.
JET_RE_MIN = 10.0
#: The viscosity [Pa s] it is formed with: a scale, air's at 300 K.
_JET_MU = 1.8e-5


@dataclass(frozen=True)
class Stream:
    """What an element beside the pipes and the orifice brings to the node:
    ``sign`` turns its flow there into one INTO the node, ``by_name`` holds
    that flow's derivatives by its own unknowns."""

    id: str
    sign: float
    by_name: Mapping[str, float]


@dataclass(frozen=True)
class ApproachPipe:
    """A pipe at the orifice's node: ``sign`` turns its flow into one INTO the
    node, ``beta`` is the ratio it counts with: the bore over its diameter
    ``D``, at a shared node up to BETA_LIMIT. ``mouth``: the part of the
    bore's section it takes up, at most 1. ``speed``: the velocity a jet all
    of whose section it takes up has in it, over the hole's, at most 1."""

    id: str
    D: float
    beta: float
    sign: float
    mouth: float = 1.0
    speed: float = 1.0


@dataclass(frozen=True)
class ApproachState:
    """beta_eff and its derivatives by unknown name. ``D`` is the pipe that
    has that ratio, d / beta_eff (None: no approach velocity)."""

    beta: float = 0.0
    D: float | None = None
    #: sum of s_i^3, each pipe's weight in beta_eff^4, over the pipes beyond
    #: the side's ``beta_max``.
    beyond: float = 0.0
    dbeta: Mapping[str, float] = field(default_factory=dict)
    dbeyond: Mapping[str, float] = field(default_factory=dict)


NO_APPROACH = ApproachState()


@dataclass(frozen=True)
class JetBehind:
    """What the pipes behind a hole make of its jet (C++ JetBehind): the parts
    r_i they carry at b_i of the hole's velocity, as the sums of r_i, r_i b_i
    and r_i b_i^2, with their derivatives by unknown name."""

    carried: float = 0.0
    momentum: float = 0.0
    energy: float = 0.0
    dcarried: Mapping[str, float] = field(default_factory=dict)
    dmomentum: Mapping[str, float] = field(default_factory=dict)
    denergy: Mapping[str, float] = field(default_factory=dict)


#: No pipe behind: the jet comes to rest and loses its head.
JET_LOST = JetBehind()

#: The name an orifice's own flow, read at the solver's iterate, has among the
#: derivatives: a column of its row beside the one its inner solve removes.
OWN_FLOW_AT_ITERATE = "__own_flow_at_iterate__"


@dataclass(frozen=True)
class _Part:
    """The pipes' flows ``f`` one way through a node times ``w``, one over all
    that goes that way, and the derivatives of sums of them."""

    f: list[float]
    w: float
    by_name: Callable[[Sequence[float]], dict[str, float]]


class ApproachSide:
    """The pipes on one side of an orifice, and what else meets there. A pipe
    with nothing else is ``in_line``: it carries the orifice's flow, at any
    iterate. ``beta_max``: the range of the expansion model
    (``ApproachState.beyond``). ``others``: the elements beside the pipes and
    the orifice. ``supply``: a flow boundary, whose ``m_dot`` [kg/s] enters.
    ``unlisted``: is there a stream neither gives (a ``FuelBoundary``'s own)?
    It is what the others leave to balance. ``reservoir``: a node held at its pressure,
    where gas is at rest and a jet's head lost, whatever pipes meet there."""

    def __init__(
        self,
        orifice_id: str,
        node_id: str,
        bore: float,
        pipes: list[Any],
        in_line: bool,
        beta_max: float = 1.0,
        others: Sequence[Stream] = (),
        unlisted: bool = False,
        reservoir: bool = False,
        supply: Any | None = None,
    ) -> None:
        self.orifice_id = orifice_id
        self.node_id = node_id
        self.bore = bore
        self.in_line = in_line
        self.beta_max = beta_max
        self.others = tuple(others)
        self.unlisted = unlisted
        self.reservoir = reservoir
        self.supply = supply
        self._no_jet = JET_RE_MIN * _JET_MU * 0.25 * math.pi * bore
        self.pipes = [
            ApproachPipe(
                e.id,
                float(e.diameter),
                bore / e.diameter if in_line else min(bore / e.diameter, BETA_LIMIT),
                1.0 if e.to_node == node_id else -1.0,
                min(1.0, (e.diameter / bore) ** 2),
                min(1.0, (bore / e.diameter) ** 2),
            )
            for e in pipes
        ]
        #: Its beta is the largest beta_eff the side can reach.
        self.narrowest = min(self.pipes, key=lambda p: p.D)
        self._whole = ApproachState(self.narrowest.beta, self.narrowest.D)
        speed = self.narrowest.speed
        self._whole_jet = JetBehind(1.0, speed, speed**2)

    @property
    def D_max(self) -> float:
        return max(p.D for p in self.pipes)

    def flow_inputs(self) -> list[tuple[str, str]]:
        """(element id, node id) of the flows read here: the pipes', the
        orifice's own and the others' (``network_flow_inputs``)."""
        if self.in_line or self.reservoir:
            return []
        ids = (*(p.id for p in self.pipes), self.orifice_id, *(e.id for e in self.others))
        return [(eid, self.node_id) for eid in ids]

    @staticmethod
    def _weight(a: float, b: float, can_differ: bool) -> tuple[float, float, float]:
        """(w, dw/da, dw/db), w = 1 / max(a, b), for a > 0. Where a < b only at
        a solver's iterate (not ``can_differ``), a w follows phi (2 - phi),
        phi = a / b, and joins 1 with no slope."""
        if b <= a:
            return 1.0 / a, -1.0 / a**2, 0.0
        if can_differ:
            return 1.0 / b, 0.0, -1.0 / b**2
        phi = a / b
        return (2.0 - phi) / b, -1.0 / b**2, -2.0 * (1.0 - phi) / b**2

    def _part(self, flows: Mapping[str, float] | None, way: float) -> _Part | None:
        """The pipes' part of all that enters (``way`` 1) or leaves (-1) the
        node; None where they carry nothing that way. The orifice draws from
        what enters, and its jet leaves with the rest.

        Where less passes than makes a jet (``JET_RE_MIN``) the part falls to
        0 with it. A ratio of flows has no slope there to solve with: from a
        start of 1e-14 kg/s, the first step to a main flow of grams took the
        ratio at the start for a constant."""
        needed = [eid for eid, _ in self.flow_inputs()]
        if flows is None or any(eid not in flows for eid in needed):
            raise ValueError(
                f"OrificeElement {self.orifice_id!r}: its approach at {self.node_id!r} follows "
                f"the flows of {needed!r}; pass them as flows= (network_flow_inputs)."
            )
        m_dot = float(flows[self.orifice_id])
        # Flows along ``way`` and their derivatives by name, the pipes' first.
        streams: list[tuple[float, Mapping[str, float]]] = [
            (way * p.sign * float(flows[p.id]), {f"{p.id}.m_dot": way * p.sign}) for p in self.pipes
        ]
        streams += [
            (way * e.sign * float(flows[e.id]), {n: way * e.sign * c for n, c in e.by_name.items()})
            for e in self.others
        ]
        if self.supply is not None:
            streams.append((way * float(self.supply.m_dot), {}))
        f = [max(x, 0.0) for x, _ in streams[: len(self.pipes)]]
        if not any(f):
            return None
        along = sum(x for x, _ in streams if x > 0.0)
        against = abs(m_dot) - sum(x for x, _ in streams if x < 0.0)
        w, w_along, w_against = self._weight(along, against, self.unlisted)
        if w * self._no_jet > 1.0:
            total = 1.0 / w
            w, w_total, _ = self._weight(total, self._no_jet, False)
            w_along, w_against = (-w_total * total**2 * c for c in (w_along, w_against))

        def by_name(per_part: Sequence[float]) -> dict[str, float]:
            """sum_i per_part[i] d(f_i w) / d(name)."""
            whole = sum(c * x for c, x in zip(per_part, f, strict=True))
            out: dict[str, float] = {}
            for k, (x, names) in enumerate(streams):
                if x > 0.0:
                    slope = whole * w_along + (per_part[k] * w if k < len(f) else 0.0)
                else:
                    slope = -whole * w_against if x < 0.0 else 0.0
                if slope != 0.0:
                    for name, c in names.items():
                        out[name] = out.get(name, 0.0) + slope * c
            if w_against != 0.0:
                out[OWN_FLOW_AT_ITERATE] = (1.0 if m_dot > 0.0 else -1.0) * whole * w_against
            return out

        return _Part(f, w, by_name)

    @property
    def fixed(self) -> bool:
        """Is its approach, and its jet, the same at any flow?"""
        return self.in_line or self.reservoir

    def jet(self, flows: Mapping[str, float] | None) -> JetBehind:
        """What these pipes make of a jet into the node (#1548, #1556): each
        carries its part of all that leaves, by the part of the jet it is wide
        enough for."""
        if self.reservoir:
            return JET_LOST
        if self.in_line:
            return self._whole_jet
        part = self._part(flows, -1.0)
        if part is None:
            return JET_LOST
        s = [x * part.w for x in part.f]
        r = [p.mouth for p in self.pipes]  # r_i / s_i
        m = [p.mouth * p.speed for p in self.pipes]  # r_i b_i / s_i^2
        e = [p.mouth * p.speed**2 for p in self.pipes]  # r_i b_i^2 / s_i^3
        return JetBehind(
            min(sum(c * x for c, x in zip(r, s, strict=True)), 1.0),
            sum(c * x**2 for c, x in zip(m, s, strict=True)),
            sum(c * x**3 for c, x in zip(e, s, strict=True)),
            part.by_name(r),
            part.by_name([2.0 * c * x for c, x in zip(m, s, strict=True)]),
            part.by_name([3.0 * c * x**2 for c, x in zip(e, s, strict=True)]),
        )

    def at(self, flows: Mapping[str, float] | None) -> ApproachState:
        """The approach at these flows, whichever way the orifice's own runs."""
        if self.reservoir:
            return NO_APPROACH
        if self.in_line:
            return self._whole
        part = self._part(flows, 1.0)
        if part is None:
            return NO_APPROACH
        shares = [x * part.w for x in part.f]
        b4 = sum(s**3 * p.beta**4 for p, s in zip(self.pipes, shares, strict=True))
        if not b4 > 0.0:
            return NO_APPROACH
        beta = b4**0.25
        # d(beta)/d(s_i) = 3 s_i^2 beta_i^4 / (4 beta^3).
        g = [0.75 * s * s * p.beta**4 / beta**3 for p, s in zip(self.pipes, shares, strict=True)]
        wide = [
            3.0 * s * s if p.beta > self.beta_max else 0.0
            for p, s in zip(self.pipes, shares, strict=True)
        ]
        return ApproachState(
            beta,
            self.bore / beta,
            beyond=sum(c * s for c, s in zip(wide, shares, strict=True)) / 3.0,
            dbeta=part.by_name(g),
            dbeyond=part.by_name(wide) if any(wide) else {},
        )
