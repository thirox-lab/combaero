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

The jet's recovery beyond (#645) is weighed alike (#1548): the pipes at the
far node carry the share r of the jet away, and that share recovers as behind
a plate between pipes, the rest loses its head (``carried``).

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

from collections.abc import Mapping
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


@dataclass(frozen=True)
class ApproachPipe:
    """A pipe at the orifice's node: ``sign`` turns its flow into one INTO the
    node, ``beta`` is the ratio it counts with: the bore over its diameter
    ``D``, at a shared node up to BETA_LIMIT."""

    id: str
    D: float
    beta: float
    sign: float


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
    ``beta_max``: the range of the expansion model (``ApproachState.beyond``)."""

    def __init__(
        self,
        orifice_id: str,
        node_id: str,
        bore: float,
        pipes: list[Any],
        rest_feed: bool,
        beta_max: float = 1.0,
    ) -> None:
        self.orifice_id = orifice_id
        self.node_id = node_id
        self.bore = bore
        self.rest_feed = rest_feed
        self.beta_max = beta_max
        self.in_line = len(pipes) == 1 and not rest_feed
        self.pipes = [
            ApproachPipe(
                e.id,
                float(e.diameter),
                bore / e.diameter if self.in_line else min(bore / e.diameter, BETA_LIMIT),
                1.0 if e.to_node == node_id else -1.0,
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
        """(element id, node id) of the flows ``at`` reads: the pipes' and
        the orifice's own (``network_flow_inputs``)."""
        if self.in_line:
            return []
        return [(eid, self.node_id) for eid in (*(p.id for p in self.pipes), self.orifice_id)]

    def _weight(self, S: float, own: float) -> tuple[float, float, float]:
        """(w, dw/dS, dw/d|m|) of the shares f_i w of the orifice's flow
        ``own`` = |m| in pipes that carry S > 0 together."""
        if own <= S:
            return 1.0 / S, -1.0 / S**2, 0.0
        if self.rest_feed:
            return 1.0 / own, 0.0, -1.0 / own**2
        phi = S / own
        return (2.0 - phi) / own, -1.0 / own**2, -2.0 * (1.0 - phi) / own**2

    def _checked(self, flows: Mapping[str, float] | None) -> Mapping[str, float]:
        needed = [eid for eid, _ in self.flow_inputs()]
        if flows is None or any(eid not in flows for eid in needed):
            raise ValueError(
                f"OrificeElement {self.orifice_id!r}: its approach at {self.node_id!r} follows "
                f"the flows of {needed!r}; pass them as flows= (network_flow_inputs)."
            )
        return flows

    def carried(self, flows: Mapping[str, float] | None) -> tuple[float, dict[str, float]]:
        """(r, dr/d(name)): the share of the orifice's flow these pipes carry
        AWAY from the node, for a jet into it (#1548): their flows out over
        the orifice's, as ``at`` counts what they bring."""
        if self.in_line:
            return 1.0, {}
        flows = self._checked(flows)
        out = [max(-p.sign * float(flows[p.id]), 0.0) for p in self.pipes]
        S, m_dot = sum(out), float(flows[self.orifice_id])
        if not S > 0.0:
            return 0.0, {}
        w, w_S, w_m = self._weight(S, abs(m_dot))
        d = {
            f"{p.id}.m_dot": -p.sign * (w + S * w_S)
            for p, f in zip(self.pipes, out, strict=True)
            if f > 0.0
        }
        if w_m != 0.0:
            d[OWN_FLOW_AT_ITERATE] = (1.0 if m_dot > 0.0 else -1.0) * S * w_m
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
        w, w_S, w_m = self._weight(brought, own)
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
