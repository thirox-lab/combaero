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


# The size of an opening that has none given [m].
_OPENING = 0.01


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


def balance(
    W: np.ndarray,
    lack: np.ndarray,
    b: np.ndarray,
    dW: np.ndarray,
    dlack: np.ndarray,
    db: np.ndarray,
) -> tuple[np.ndarray, np.ndarray] | None:
    """Rows y_i = (sum_j W_ij y_j + b_i) / (sum_j W_ij + lack_i), W and lack not
    negative, and their slopes: the last axis of ``dW``, ``dlack`` and ``db``. None
    where nothing comes in.

    By elimination without a difference, and that differentiated. Where the rows
    exchange among themselves far faster than anything given comes in, one large sum
    from another is rounding (mass fractions of -2169), and so are the slopes from the
    differences of such rows."""
    n = lack.size
    W, lack, b, dW, dlack, db = (a.copy() for a in (W, lack, b, dW, dlack, db))
    total, dtotal = np.zeros(n), np.zeros_like(dlack)
    for k in range(n):
        later = slice(k + 1, n)
        total[k] = lack[k] + W[k, later].sum()
        dtotal[k] = dlack[k] + dW[k, later].sum(axis=0)
        if total[k] == 0.0:
            return None
        for i in range(k + 1, n):
            f = W[i, k] / total[k]
            df = (dW[i, k] - f * dtotal[k]) / total[k]
            dlack[i] += df * lack[k] + f * dlack[k]
            lack[i] += f * lack[k]
            db[i] += np.multiply.outer(b[k], df) + f * db[k]
            b[i] += f * b[k]
            dW[i, later] += np.multiply.outer(W[k, later], df) + f * dW[k, later]
            W[i, later] += f * W[k, later]
            W[i, i] = 0.0
            dW[i, i] = 0.0
    for k in reversed(range(n)):
        later = slice(k + 1, n)
        b[k] = (b[k] + W[k, later] @ b[later]) / total[k]
        db[k] += np.einsum("jm,js->sm", dW[k, later], b[later])
        db[k] += np.einsum("j,jsm->sm", W[k, later], db[later])
        db[k] = (db[k] - np.multiply.outer(b[k], dtotal[k])) / total[k]
    return b, db


class _Way(NamedTuple):
    """One way a gas reaches a node: from which other, by what weight, and the slopes
    of that by the flow unknowns."""

    other: str
    weight: float
    slopes: list[tuple[int, float]]


class GasMixing:
    """The ducts of a network, for what gas is in those next to rest."""

    def __init__(self, network: Any, flows: dict[str, int], unknowns: dict[str, list[int]]) -> None:
        """``flows``: the flow unknown of each element with one inlet and one outlet,
        the ducts here. Any other, a tee or a chamber, is a junction. ``unknowns``:
        those of each element."""
        self._nodes = network.nodes
        self._ducts: dict[str, _Link] = {}
        self._at: dict[str, list[_Link]] = {n: [] for n in network.nodes}
        #: The element, and its unknowns where it knows the flow at each port.
        self._junctions: dict[str, tuple[Any, list[int]]] = {}
        self._ports_at: dict[str, list[str]] = {n: [] for n in network.nodes}
        for eid, el in network.elements.items():
            if eid not in flows:
                own = unknowns.get(eid, []) if hasattr(el, "port_flows") else []
                self._junctions[eid] = el, own
                for n in {*el.all_source_nodes(), *el.all_sink_nodes()}:
                    self._ports_at[n].append(eid)
                continue
            a, b = el.from_node, el.to_node
            if a == b:
                continue
            area = float(getattr(el, "area", None) or _OPENING**2)
            length = float(getattr(el, "length", None) or math.sqrt(area))
            link = _Link(a, b, flows[eid], RHO_D * area / length + SETTLED_FLOW)
            self._ducts[eid] = link
            self._at[a].append(link)
            self._at[b].append(link)

    def _mixes(self, node: str, x: np.ndarray) -> bool:
        """Whether gas reaches the node by diffusion. Not one with a gas of its own."""
        if type(self._nodes[node]) not in (PlenumNode, MomentumChamberNode, MassFlowBoundary):
            return False
        return any(abs(float(x[k.flow])) < MOST_PE * k.g for k in self._at[node])

    def _leaving(self, eid: str, node: str, x: np.ndarray) -> tuple[float, dict[int, float]]:
        """The flow a junction lets out at a node, and its slopes: its own, or where
        it has none, a chamber, what all else at the node takes less what it brings."""
        el, own = self._junctions[eid]
        if own:
            nodes, flows, by, _ = el.port_flows(x, own)
            k = nodes.index(node)
            return float(flows[k]), by[k]
        m = 0.0
        dm: dict[int, float] = {}
        if isinstance(source := self._nodes[node], MassFlowBoundary):
            m -= float(source.m_dot)
        for k in self._at[node]:
            sign = 1.0 if k.a == node else -1.0
            m += sign * float(x[k.flow])
            dm[k.flow] = dm.get(k.flow, 0.0) + sign
        for other in self._ports_at[node]:
            if other != eid and self._junctions[other][1]:
                out, by = self._leaving(other, node, x)
                m -= out
                for i, d in by.items():
                    dm[i] = dm.get(i, 0.0) - d
        return m, dm

    def _ways(self, node: str, x: np.ndarray) -> list[_Way]:
        """All ways a gas reaches the node. Out of a junction comes what its other
        ports bring, by what flows into each."""
        out = []
        for k in self._at[node]:
            other, sign = (k.a, 1.0) if k.b == node else (k.b, -1.0)
            w, dw = inflow_weight(sign * float(x[k.flow]), k.g)
            out.append(_Way(other, w, [(k.flow, sign * dw)]))
        g = RHO_D * _OPENING + SETTLED_FLOW
        for eid in self._ports_at[node]:
            m, by = self._leaving(eid, node, x)
            w, dw = inflow_weight(m, g)
            brought = []
            el = self._junctions[eid][0]
            for port in {*el.all_source_nodes(), *el.all_sink_nodes()} - {node}:
                m, by_port = self._leaving(eid, port, x)
                f, df = inflow_weight(-m, g)
                brought.append((port, f, {i: -df * d for i, d in by_port.items()}))
            total = sum(f for _, f, _ in brought)
            if w == 0.0 or total == 0.0:
                continue
            for port, f, slopes in brought:
                part = f / total
                all_slopes = [(i, w * d / total) for i, d in slopes.items()]
                all_slopes += [
                    (i, -w * part * d / total) for _, _, q in brought for i, d in q.items()
                ]
                all_slopes += [(i, dw * d * part) for i, d in by.items()]
                out.append(_Way(port, w * part, all_slopes))
        return [way for way in out if way.weight > 0.0]

    def _around(self, duct: _Link, x: np.ndarray) -> tuple[dict[str, list[_Way]], set[str]]:
        """The nodes that gas reaches the duct through by diffusion, with their ways,
        and those around them, whose gas is that of the steady flow or a boundary's."""
        through: dict[str, list[_Way]] = {}
        known: set[str] = set()
        todo = [duct.a, duct.b]
        while todo:
            n = todo.pop()
            if n in through or n in known:
                continue
            if self._mixes(n, x):
                through[n] = self._ways(n, x)
                todo += [way.other for way in through[n]]
            else:
                known.add(n)
        return through, known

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
        through, around = self._around(duct, x)
        row = {n: i for i, n in enumerate(through)}
        known = {
            n: _own_gas(self._nodes[n])
            if isinstance(self._nodes[n], PressureBoundary)
            else np.asarray(composition(n), dtype=float)
            for n in around
        }
        size, species = len(row), cb.num_species()

        def solve(of: dict[int, int], ends: dict[str, np.ndarray]) -> tuple | None:
            """The nodes' gases and their slopes by the unknowns ``of`` {index:
            column}, through the flows and through the ``ends``' gases."""
            m = len(of)
            W, lack, b = np.zeros((size, size)), np.zeros(size), np.zeros((size, species))
            dW, dlack, db = (np.zeros((*a.shape, m)) for a in (W, lack, b))
            for n, ways in through.items():
                i, node = row[n], self._nodes[n]
                if isinstance(node, MassFlowBoundary) and node.m_dot > 0.0:
                    lack[i] += float(node.m_dot)
                    b[i] += float(node.m_dot) * _own_gas(node)
                for way in ways:
                    dw = np.zeros(m)
                    for index, d in way.slopes if m else ():
                        dw[of[index]] += d
                    if way.other in row:
                        W[i, row[way.other]] += way.weight
                        dW[i, row[way.other]] += dw
                    else:
                        lack[i] += way.weight
                        dlack[i] += dw
                        b[i] += way.weight * known[way.other]
                        db[i] += np.multiply.outer(known[way.other], dw)
                        if m:
                            db[i] += way.weight * ends[way.other]
            return balance(W, lack, b, dW, dlack, db)

        found = solve({}, {})
        if found is None:
            return None  # closed off, and no gas given anywhere
        mixed = found[0]

        def at(n: str) -> np.ndarray:
            return mixed[row[n]] if n in row else known[n]

        half = float(x[duct.flow]) / (2.0 * duct.g)
        part = 1.0 / (1.0 + math.exp(-half))
        Y = part * at(duct.a) + (1.0 - part) * at(duct.b)

        def slopes(dY: Callable[[str], dict[int, np.ndarray]]) -> dict[int, np.ndarray]:
            by = {n: {} if isinstance(self._nodes[n], PressureBoundary) else dY(n) for n in known}
            indices = {duct.flow, *(i for d in by.values() for i in d)}
            indices.update(i for ways in through.values() for way in ways for i, _ in way.slopes)
            of = {index: k for k, index in enumerate(sorted(indices))}
            ends = {n: np.zeros((species, len(of))) for n in known}
            for n, d in by.items():
                for index, v in d.items():
                    ends[n][:, of[index]] = v
            found = solve(of, ends)
            assert found is not None
            moved = {n: found[1][row[n]] if n in row else ends[n] for n in (duct.a, duct.b)}
            out = part * moved[duct.a] + (1.0 - part) * moved[duct.b]
            by_part = part * (1.0 - part) / (2.0 * duct.g)
            out[:, of[duct.flow]] += by_part * (at(duct.a) - at(duct.b))
            return {index: out[:, k] for index, k in of.items()}

        return MixedGas(Y, slopes)
