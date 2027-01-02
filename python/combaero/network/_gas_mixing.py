"""The gas in ducts next to rest, where it mixes by diffusion (#1712).

A steady flow brings each node the gas that arrives there. Where nothing flows that
is the gas the last rounding of zero came from, and what a wall's heat transfer
coefficient reads would be a matter of chance. There the gases at the ends of the
ducts mix: along a duct flow m and diffusion g = rho D A / L give, exactly,

    flow of a gas into a node = w(m) (Y_other - Y_node),  w(m) = m / (1 - exp(-m / g)),

the upstream gas as the duct flows in, next to nothing as it flows out, and g each
way at rest. What the walls read only: the nodes' own states are the steady flow's.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from typing import Any, NamedTuple

import numpy as np

import combaero as cb

from .components import MassFlowBoundary, MomentumChamberNode, PlenumNode, PressureBoundary

# Density times diffusivity [kg/(m s)]: air's viscosity at 700 K over a Schmidt number
# of 0.7.
RHO_D = 5e-5
# Flow that mixes them besides [kg/s]: the gas must not change over less than the
# solver settles flows to, some 5e-9 kg/s. Of 40 random meshes of air, steam, CO2 and
# methane at rest between walls, those with an outlet over 1 K apart from four nudged
# starts, and the worst: 3 (2.6 K) without it, none (0.40 K) at 2e-8, none (0.07 K) at
# 1e-7, (0.34 K) at 2e-7, (0.05 K) at 4e-7, (0.39 K) at 2e-6, (0.03 K) at 2e-5.
SETTLED_FLOW = 2e-7
# Flow over diffusion of a duct from which on it brings its upstream gas alone: the
# other's weight is 4e-18 of it there, 4e-3 at 8 and 1e-9 at 24. What other ducts at
# rest still give the node is dropped with it, a step of some mK at 40.
MOST_PE = 40.0


class _Link(NamedTuple):
    """A duct: the nodes it runs from and to, its flow unknown, and its g."""

    a: str
    b: str
    flow: int
    g: float


def inflow_weight(m: float, g: float) -> tuple[float, float]:
    """w(m) and its slope; 0 against a flow past ``MOST_PE``."""
    u = m / g
    if abs(u) < 1e-4:
        return g * (1.0 + u / 2.0 + u * u / 12.0), 0.5 + u / 6.0
    if u < -MOST_PE:
        return 0.0, 0.0
    if u < 0.0:  # as below, times exp(u) twice
        q = math.exp(u)
        return m * q / (q - 1.0), q * (q - 1.0 - u) / (q - 1.0) ** 2
    e = math.exp(-u)
    return m / (1.0 - e), (1.0 - e * (1.0 + u)) / (1.0 - e) ** 2


class MixedGas:
    """The gas in the middle of a duct (``Y``), and its slopes by the unknowns."""

    def __init__(self, Y: np.ndarray, slopes: Callable[[Callable], dict[int, np.ndarray]]) -> None:
        self.Y = Y
        #: Of ``dY``: node -> {unknown: slope of its composition}.
        self.slopes = slopes


def _own_gas(boundary: Any) -> np.ndarray:
    """The gas behind a boundary, whatever leaves through it now."""
    Y = boundary.Y
    return np.asarray(cb.mole_to_mass(cb.species.dry_air()) if Y is None else Y, dtype=float)


class GasMixing:
    """The ducts of a network, for what gas is in those next to rest."""

    def __init__(self, network: Any, flows: dict[str, int]) -> None:
        """``flows``: the flow unknown of each element with one inlet and one outlet.
        Nodes at any other, a tee or a chamber, keep the gas of the steady flow."""
        self._nodes = network.nodes
        self._at_junctions = {
            n
            for eid, el in network.elements.items()
            if eid not in flows
            for n in el.all_source_nodes() + el.all_sink_nodes()
        }
        self._ducts: dict[str, _Link] = {}
        self._at: dict[str, list[_Link]] = {}
        for eid, index in flows.items():
            el = network.elements[eid]
            a, b = el.from_node, el.to_node
            if a == b:
                continue
            area = float(getattr(el, "area", None) or 1e-4)
            length = float(getattr(el, "length", None) or math.sqrt(area))
            link = _Link(a, b, index, RHO_D * area / length + SETTLED_FLOW)
            self._ducts[eid] = link
            self._at.setdefault(a, []).append(link)
            self._at.setdefault(b, []).append(link)

    def _mixes(self, node: str, x: np.ndarray) -> bool:
        """Whether gas reaches the node by diffusion. Not one with a gas of its own."""
        if node in self._at_junctions:
            return False
        if type(self._nodes[node]) not in (PlenumNode, MomentumChamberNode, MassFlowBoundary):
            return False
        return any(abs(float(x[k.flow])) < MOST_PE * k.g for k in self._at[node])

    def _around(self, duct: _Link, x: np.ndarray) -> tuple[dict[str, int], set[str]]:
        """The nodes that gas reaches the duct through by diffusion, numbered, and
        those around them, whose gas is that of the steady flow or a boundary's."""
        row: dict[str, int] = {}
        known: set[str] = set()
        todo = [duct.a, duct.b]
        while todo:
            n = todo.pop()
            if n in row or n in known:
                continue
            if not self._mixes(n, x):
                known.add(n)
                continue
            row[n] = len(row)
            todo += [
                k.a if k.b == n else k.b
                for k in self._at[n]
                if inflow_weight(float(x[k.flow]) * (1.0 if k.b == n else -1.0), k.g)[0] > 0.0
            ]
        return row, known

    def _next_to_rest(self, eid: str, x: np.ndarray) -> _Link | None:
        duct = self._ducts.get(eid)
        at_rest = duct is not None and abs(float(x[duct.flow])) < MOST_PE * duct.g
        return duct if at_rest else None

    def reads(self, eid: str, x: np.ndarray) -> set[str]:
        """The nodes whose gas ``in_duct`` asks for."""
        duct = self._next_to_rest(eid, x)
        if duct is None:
            return set()
        return {
            n for n in self._around(duct, x)[1] if not isinstance(self._nodes[n], PressureBoundary)
        }

    def in_duct(
        self, eid: str, x: np.ndarray, composition: Callable[[str], Any]
    ) -> MixedGas | None:
        """The gas in the middle of a duct; None where it is just what flows in.
        ``composition``: that of a node as the steady flow has it."""
        duct = self._next_to_rest(eid, x)
        if duct is None:
            return None
        row, around = self._around(duct, x)
        known = {
            n: _own_gas(self._nodes[n])
            if isinstance(self._nodes[n], PressureBoundary)
            else np.asarray(composition(n), dtype=float)
            for n in around
        }
        size = len(row)
        A = np.zeros((size, size))
        given: list[tuple[int, float, str]] = []  # (row, weight, known node)
        moves: list[tuple[int, str, int, float]] = []  # (row, other node, unknown, slope)
        sources = [
            (i, float(node.m_dot), _own_gas(node))
            for n, i in row.items()
            if isinstance(node := self._nodes[n], MassFlowBoundary) and node.m_dot > 0.0
        ]
        for n, i in row.items():
            for k in self._at[n]:
                other, sign = (k.a, 1.0) if k.b == n else (k.b, -1.0)
                w, dw = inflow_weight(sign * float(x[k.flow]), k.g)
                if w == 0.0:
                    continue
                A[i, i] += w
                if other in row:
                    A[i, row[other]] -= w
                else:
                    given.append((i, w, other))
                moves.append((i, other, k.flow, sign * dw))
        if not given and not sources and size:
            return None  # closed off, and no gas given anywhere
        species = len(next(iter(known.values()))) if known else len(sources[0][2])
        b = np.zeros((size, species))
        for i, w, other in given:
            b[i] += w * known[other]
        for i, m, Y in sources:
            A[i, i] += m
            b[i] += m * Y
        solved = np.linalg.solve(A, b) if size else b

        def at(n: str) -> np.ndarray:
            return solved[row[n]] if n in row else known[n]

        half = float(x[duct.flow]) / (2.0 * duct.g)
        part = 1.0 / (1.0 + math.exp(-half))
        Y = part * at(duct.a) + (1.0 - part) * at(duct.b)

        def slopes(dY: Callable[[str], dict[int, np.ndarray]]) -> dict[int, np.ndarray]:
            by: dict[int, np.ndarray] = {}
            for i, other, index, dw in moves:
                by.setdefault(index, np.zeros((size, species)))[i] += dw * (at(other) - solved[i])
            ends = {n: {} if isinstance(self._nodes[n], PressureBoundary) else dY(n) for n in known}
            for i, w, other in given:
                for index, d in ends[other].items():
                    by.setdefault(index, np.zeros((size, species)))[i] += w * np.asarray(d)
            moved = {index: np.linalg.solve(A, r) if size else r for index, r in by.items()}
            zero = np.zeros(species)
            out: dict[int, np.ndarray] = {}
            for index in {duct.flow, *moved, *(j for d in ends.values() for j in d)}:
                d = zero
                for n, share in ((duct.a, part), (duct.b, 1.0 - part)):
                    if n not in row:
                        d = d + share * np.asarray(ends[n].get(index, zero))
                    elif index in moved:
                        d = d + share * moved[index][row[n]]
                if index == duct.flow:
                    d = d + part * (1.0 - part) / (2.0 * duct.g) * (at(duct.a) - at(duct.b))
                out[index] = d
            return out

        return MixedGas(Y, slopes)
