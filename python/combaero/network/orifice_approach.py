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

the kinetic-energy (Coriolis) correction of an uneven approach. beta_eff takes
beta's place everywhere: E, the approach's static pressure, the in-pipe Cd
and the recovery. s_i is the pipe's own flow into the node over the
orifice's, scaled down where the pipes together bring more than the orifice
takes, so 0 <= sum s_i <= 1. What a branch carries on is not credited to the
orifice: a network does not know where in the pipe's stream the orifice sits.


    s_i = f_i / max(S, |m|),  f_i = max(m_i, 0),  S = sum_i f_i.

One pipe that brings all of it gives beta_i, one that takes flow away 0.

The jet's recovery beyond (#645) is weighed too (#1548). What enters a node
mixes there, so of each jet into it a pipe beyond carries the share it has of
everything that leaves. A pipe narrower than the bore, which only a shared
node can have, stands in the way of (D / d)^2 of the jet's section, and the
rest meets the wall around it. That is a geometric argument of ours, not a
sourced one: ISO's relation is for pipes no narrower than the bore. So

    r = sum_i min(1, D_i^2 / d^2) f_i / (what leaves the node)

of the jet recovers as behind a plate between pipes; the rest loses its head
(``carried``). The pipes' flow over the ORIFICE's credits the same gas to
every orifice at the node and other feeds' gas to the jet: six orifices into
one manifold then had two solutions, a full recovery that feeds itself and
none.

Where pipes alone meet the orifice nothing can arrive from rest, so every
solution has S >= |m|. Below that, at a solver's iterate only, the share
follows phi (2 - phi), phi = S / |m|, in place of phi: it joins 1 with a zero
slope, so the row has no corner at S = |m|, where pipes that meet head-on
have their solution.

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


#: Below this Reynolds number, of all that leaves the node taken through the
#: hole, the hole makes no jet and nothing recovers. The order of magnitude is
#: physical, the value a choice: starts of 1e-15 to 1e-13 kg/s on #1242's
#: network solve 0 of 6 times at 0, 3 at 1e-6 and 6 at every value tried from
#: 1e-4 to 1000 (0.01, 0.1, 1, 3, 10, 30, 100, 300 between).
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
    bore's section it takes up, at most 1."""

    id: str
    D: float
    beta: float
    sign: float
    mouth: float = 1.0


@dataclass(frozen=True)
class ApproachState:
    """beta_eff and its derivatives by unknown name. ``D`` is the pipe that
    has that ratio, d / beta_eff (None: no approach velocity)."""

    beta: float = 0.0
    D: float | None = None
    share: float = 0.0  # sum of s_i
    #: sum of s_i^3, each pipe's weight in beta_eff^4, over the pipes beyond
    #: the side's ``beta_max``.
    beyond: float = 0.0
    dbeta: Mapping[str, float] = field(default_factory=dict)
    dshare: Mapping[str, float] = field(default_factory=dict)
    dbeyond: Mapping[str, float] = field(default_factory=dict)


NO_APPROACH = ApproachState()

#: The name an orifice's own flow, read at the solver's iterate, has among the
#: derivatives: a column of its row beside the one its inner solve removes.
OWN_FLOW_AT_ITERATE = "__own_flow_at_iterate__"


class ApproachSide:
    """The approach pipes on one side of an orifice. ``rest_feed``: can flow
    arrive there from rest, through anything but these pipes? One pipe
    without is ``in_line``: it carries the orifice's flow, at any iterate.
    ``beta_max``: the range of the expansion model (``ApproachState.beyond``).

    For ``carried``: ``others``, what else meets there; ``supply``, a flow
    boundary's own flow into the node [kg/s]; ``unlisted``, whether a stream
    neither gives can (the port of a ``MultiPortChamberBase`` junction, a
    ``FuelBoundary``'s own);
    ``reservoir``, a node held at its pressure, where a jet's head is lost
    whatever else draws from it."""

    def __init__(
        self,
        orifice_id: str,
        node_id: str,
        bore: float,
        pipes: list[Any],
        rest_feed: bool,
        beta_max: float = 1.0,
        others: Sequence[Stream] = (),
        unlisted: bool = False,
        reservoir: bool = False,
        supply: Callable[[], float] | None = None,
    ) -> None:
        self.orifice_id = orifice_id
        self.node_id = node_id
        self.bore = bore
        self.rest_feed = rest_feed
        self.beta_max = beta_max
        self.others = tuple(others)
        self.unlisted = unlisted
        self.reservoir = reservoir
        self.supply = supply
        self._no_jet = JET_RE_MIN * _JET_MU * 0.25 * math.pi * bore
        self.in_line = len(pipes) == 1 and not rest_feed
        self.pipes = [
            ApproachPipe(
                e.id,
                float(e.diameter),
                bore / e.diameter if self.in_line else min(bore / e.diameter, BETA_LIMIT),
                1.0 if e.to_node == node_id else -1.0,
                min(1.0, (e.diameter / bore) ** 2),
            )
            for e in pipes
        ]
        #: Its beta is the largest beta_eff the side can reach.
        self.narrowest = min(self.pipes, key=lambda p: p.D)
        self._whole = ApproachState(self.narrowest.beta, self.narrowest.D, 1.0)

    @property
    def D_max(self) -> float:
        return max(p.D for p in self.pipes)

    def flow_inputs(self) -> list[tuple[str, str]]:
        """(element id, node id) of the flows read here: the pipes', the
        orifice's own and, by ``carried``, the others'
        (``network_flow_inputs``)."""
        if self.in_line:
            return []
        ids = (*(p.id for p in self.pipes), self.orifice_id, *(e.id for e in self.others))
        return [(eid, self.node_id) for eid in ids]

    @staticmethod
    def _weight(S: float, own: float, can_differ: bool) -> tuple[float, float, float]:
        """(w, dw/dS, dw/d(own)), w = 1 / max(S, own), for S > 0. Where S <
        own only at a solver's iterate (not ``can_differ``), S w follows
        phi (2 - phi), phi = S / own, and joins 1 with no slope."""
        if own <= S:
            return 1.0 / S, -1.0 / S**2, 0.0
        if can_differ:
            return 1.0 / own, 0.0, -1.0 / own**2
        phi = S / own
        return (2.0 - phi) / own, -1.0 / own**2, -2.0 * (1.0 - phi) / own**2

    def _checked(
        self, flows: Mapping[str, float] | None, others: bool = False
    ) -> Mapping[str, float]:
        needed = [*(p.id for p in self.pipes), self.orifice_id]
        if others:
            needed += [e.id for e in self.others]
        if flows is None or any(eid not in flows for eid in needed):
            raise ValueError(
                f"OrificeElement {self.orifice_id!r}: its approach at {self.node_id!r} follows "
                f"the flows of {needed!r}; pass them as flows= (network_flow_inputs)."
            )
        return flows

    def carried(self, flows: Mapping[str, float] | None) -> tuple[float, dict[str, float]]:
        """(r, dr/d(name)): the share of a jet into the node that these pipes
        recover (#1548): theirs of all that leaves, by the part of the jet
        each is wide enough for.

        What enters, the jet included, equals what leaves at every solution;
        ``_weight`` joins the two at an iterate where it does not, so r stays
        within 0..1 and meets 0 as the pipes' flows do. An ``unlisted`` stream
        is what the others leave to balance.

        Where less leaves than a jet needs (``JET_RE_MIN``) r falls to 0 with
        it. A ratio of flows has no slope there to solve with: from a start
        of 1e-14 kg/s, the first step to a main flow of grams took the ratio
        at the start for a constant."""
        if self.reservoir:
            return 0.0, {}
        if self.in_line:
            return 1.0, {}
        flows = self._checked(flows, others=True)
        m_dot = float(flows[self.orifice_id])
        # (flow in, its derivatives by name, the part of the jet it recovers)
        streams: list[tuple[float, Mapping[str, float], float]] = [
            (p.sign * float(flows[p.id]), {f"{p.id}.m_dot": p.sign}, p.mouth) for p in self.pipes
        ]
        streams += [
            (e.sign * float(flows[e.id]), {n: e.sign * c for n, c in e.by_name.items()}, 0.0)
            for e in self.others
        ]
        if self.supply is not None:
            streams.append((float(self.supply()), {}, 0.0))
        S = -sum(part * f for f, _, part in streams if f < 0.0)
        if not S > 0.0:
            return 0.0, {}
        out = -sum(f for f, _, _ in streams if f < 0.0)
        into = abs(m_dot) + sum(f for f, _, _ in streams if f > 0.0)
        w, w_out, w_in = self._weight(out, into, self.unlisted)
        if w * self._no_jet > 1.0:
            leaves = 1.0 / w
            w, w_leaves, _ = self._weight(leaves, self._no_jet, False)
            w_out, w_in = (-w_leaves * leaves**2 * c for c in (w_out, w_in))
        d: dict[str, float] = {}
        for f, by_name, part in streams:
            slope = -(w * part + S * w_out) if f < 0.0 else S * w_in if f > 0.0 else 0.0
            if slope != 0.0:
                for name, c in by_name.items():
                    d[name] = d.get(name, 0.0) + slope * c
        if w_in != 0.0:
            d[OWN_FLOW_AT_ITERATE] = (1.0 if m_dot > 0.0 else -1.0) * S * w_in
        return min(S * w, 1.0), d

    def at(self, flows: Mapping[str, float] | None) -> ApproachState:
        """The approach at these flows, whichever way the orifice's own runs."""
        if self.in_line:
            return self._whole
        flows = self._checked(flows)
        into = [max(p.sign * float(flows[p.id]), 0.0) for p in self.pipes]
        brought = sum(into)
        m_dot = float(flows[self.orifice_id])
        own = abs(m_dot)
        if not brought > 0.0:
            return NO_APPROACH
        w, w_S, w_m = self._weight(brought, own, self.rest_feed)
        shares = [f * w for f in into]
        b4 = sum(s**3 * p.beta**4 for p, s in zip(self.pipes, shares, strict=True))
        if not b4 > 0.0:
            return NO_APPROACH
        beta = b4**0.25
        D = self.bore / beta

        # d(beta)/d(s_i) = 3 s_i^2 beta_i^4 / (4 beta^3).
        g = [0.75 * s * s * p.beta**4 / beta**3 for p, s in zip(self.pipes, shares, strict=True)]
        wide = [
            3.0 * s * s if p.beta > self.beta_max else 0.0
            for p, s in zip(self.pipes, shares, strict=True)
        ]

        def by_name(per_share: list[float]) -> dict[str, float]:
            """sum_i per_share[i] d(s_i) / d(name), s_i = f_i w(S, |m|)."""
            along = sum(c * f for c, f in zip(per_share, into, strict=True))
            out = {
                f"{p.id}.m_dot": p.sign * (c * w + along * w_S)
                for p, f, c in zip(self.pipes, into, per_share, strict=True)
                if f > 0.0
            }
            if w_m != 0.0:
                out[OWN_FLOW_AT_ITERATE] = (1.0 if m_dot > 0.0 else -1.0) * along * w_m
            return out

        return ApproachState(
            beta,
            D,
            share=brought * w,
            beyond=sum(c * s for c, s in zip(wide, shares, strict=True)) / 3.0,
            dbeta=by_name(g),
            dshare=by_name([1.0] * len(g)),
            dbeyond=by_name(wide) if any(wide) else {},
        )
