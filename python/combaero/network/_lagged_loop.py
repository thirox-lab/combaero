"""The states a propagation pass reads ahead of its order, solved as one system.

A pass derives every node's Tt and Y in propagation order. A node read before
the pass reaches it (a recirculation loop, a reversed element, a wall or film
back-edge) is read *lagged*: the pass takes the state it is handed for that
node, s, and derives a new one, G(s). The propagation's states are the fixed
point s = G(s).

This module holds the lagged states as one vector and Newton-solves
s - G(s) = 0. The slopes dG/ds are exact: the pass's own sensitivity relay
(the chain rule it already carries for the Jacobian) is seeded at each lagged
read with unit columns of its own, one per lagged Tt and Y_k. Those columns
sit after the solver's unknowns (``base`` onward) and never leave
``_propagate_states``: at the fixed point they are substituted out,

    ds/dx = (I - dG/ds)^-1 dG/dx,

which is the settled relay exactly, so the Jacobian needs no relay passes of
its own. Mixing at fixed flows is linear in the lagged states, so one Newton
step lands on the fixed point and a second pass confirms it.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Iterable, Sequence
from typing import Any

import numpy as np

from ._eval_context import NodeDerived

#: The Tt [K] of a node no pass has reached yet: where every loop starts.
FALLBACK_TT = 300.0

#: A relay package's scalar entries besides its composition "Y".
_SCALARS = ("T", "Pt", "Pt_mix")


@dataclasses.dataclass(frozen=True)
class _Slot:
    """One lagged key's place in the vector: [T] then its present species."""

    key: str
    #: Index of its Tt in the vector, or None for a tear (its Tt is a
    #: solver unknown, only its composition lags).
    i_T: int | None
    #: Index of its first present species.
    i_Y: int
    #: The column of the node's own Pt unknown, if it has one: a lagged
    #: read's pressure sensitivity is that unknown's identity, as the pass's
    #: own relay gives it (``_propagate_pass``, step 3).
    pt_col: int | None
    is_film: bool


class LaggedLoop:
    """The lagged states of one propagation (one x, one order).

    ``nodes`` and ``films`` are the keys a pass read lagged; ``torn`` the
    nodes among them whose Tt is a tear unknown (#1451). Of each composition
    only the ``species`` present in the network this pass are unknowns: an
    absent one stays 0 through a pass, and its columns would cost the relay
    without moving anything (an air network carries 4 of 15). A pass that
    makes a new species changes the loop's signature, and the next pass
    takes its states as they are."""

    def __init__(
        self,
        nodes: Iterable[str],
        films: Iterable[str],
        torn: set[str],
        pt_cols: dict[str, int],
        base: int,
        species: Sequence[int],
        n_species: int,
    ) -> None:
        nodes, films = sorted(nodes), sorted(films)
        self.species = np.asarray(species, dtype=int)
        self.n_species = n_species
        ny = len(self.species)
        slots: list[_Slot] = []
        n = 0
        for key, is_film in [(k, False) for k in nodes] + [(k, True) for k in films]:
            i_T = None if (not is_film and key in torn) else n
            n += i_T is not None
            slots.append(_Slot(key, i_T, n, None if is_film else pt_cols.get(key), is_film))
            n += ny
        self.slots = slots
        self.size = n
        self.base = base
        self.signature = (tuple(nodes), tuple(films), frozenset(torn), tuple(species))

    # -- the relay seeds ---------------------------------------------------

    def seeds(self) -> dict[str, dict[int, dict]]:
        """The relay package each lagged key hands its readers: a unit column
        of its own per lagged component, and its own Pt unknown's identity."""
        ns = self.n_species
        out: dict[str, dict[int, dict]] = {}
        for s in self.slots:
            pkg: dict[int, dict] = {}
            if s.i_T is not None:
                pkg[self.base + s.i_T] = {"T": 1.0, "Y": np.zeros(ns), "Pt": 0.0}
            for k, sp in enumerate(self.species):
                e = np.zeros(ns)
                e[sp] = 1.0
                pkg[self.base + s.i_Y + k] = {"T": 0.0, "Y": e, "Pt": 0.0}
            if s.pt_col is not None:
                pkg[s.pt_col] = {"T": 0.0, "Y": np.zeros(ns), "Pt": 1.0}
            out[s.key] = pkg
        return out

    # -- states <-> vector -------------------------------------------------

    def _state(self, s: _Slot, nodes: dict, films: dict) -> tuple[float, Any] | None:
        if s.is_film:
            return films.get(s.key)
        nd = nodes.get(s.key)
        return None if nd is None else (nd.Tt, nd.Y)

    def vector(
        self, nodes: dict[str, NodeDerived], films: dict[str, tuple[float, list[float]]]
    ) -> np.ndarray | None:
        """The lagged components of ``nodes`` / ``films``; None if one is
        missing or its composition has another length."""
        v = np.empty(self.size)
        ny = len(self.species)
        for s in self.slots:
            st = self._state(s, nodes, films)
            if st is None or len(st[1]) != self.n_species:
                return None
            if s.i_T is not None:
                v[s.i_T] = float(st[0])
            v[s.i_Y : s.i_Y + ny] = np.asarray(st[1], dtype=float)[self.species]
        return v

    def with_vector(
        self,
        v: np.ndarray,
        nodes: dict[str, NodeDerived],
        films: dict[str, tuple[float, list[float]]],
    ) -> tuple[dict[str, NodeDerived], dict[str, tuple[float, list[float]]]]:
        """``nodes`` / ``films`` with the lagged components set from ``v``;
        every other field of a node's derived state as the pass left it."""
        nodes = dict(nodes)
        films = dict(films)
        ny = len(self.species)
        for s in self.slots:
            T, Y0 = self._state(s, nodes, films)  # type: ignore[misc]
            if s.i_T is not None:
                T = float(v[s.i_T])
            Y = np.array(Y0, dtype=float)
            Y[self.species] = v[s.i_Y : s.i_Y + ny]
            if s.is_film:
                films[s.key] = (T, list(Y))
            else:
                nodes[s.key] = dataclasses.replace(nodes[s.key], Tt=T, Y=list(Y))
        return nodes, films

    # -- slopes and the Newton point -----------------------------------------

    def _rows(self, relay: dict, cols: list[int]) -> np.ndarray:
        """d(lagged component)/d(column) for ``cols``, from a seeded pass's
        relay: one row per lagged component."""
        index = {c: j for j, c in enumerate(cols)}
        out = np.zeros((self.size, len(cols)))
        for s in self.slots:
            for col, pkg in relay.get(s.key, {}).items():
                j = index.get(col)
                if j is None:
                    continue
                if s.i_T is not None:
                    out[s.i_T, j] = float(pkg.get("T", 0.0))
                if "Y" in pkg:
                    y = np.asarray(pkg["Y"], dtype=float)[self.species]
                    out[s.i_Y : s.i_Y + len(y), j] = y
        return out

    def slopes(self, relay: dict) -> np.ndarray:
        """dG/ds: the lagged states' derivatives with respect to what the pass
        read for them."""
        return self._rows(relay, [self.base + i for i in range(self.size)])

    def _scale(self, s: np.ndarray) -> np.ndarray:
        """Each component's natural size, as the settle test measures it: a
        Tt by itself (at least 1 K), a mass fraction by 1."""
        d = np.ones(self.size)
        for sl in self.slots:
            if sl.i_T is not None:
                d[sl.i_T] = max(abs(float(s[sl.i_T])), 1.0)
        return d

    def _solve(self, Gs: np.ndarray, b: np.ndarray, s: np.ndarray) -> np.ndarray | None:
        """The solution of (I - dG/ds) d = b that lies in the range of
        I - dG/ds.

        A loop with no inflow from outside has free modes: the pass gives
        back any composition it reads (dG/ds = 1 there), and with it the
        temperature that composition settles at. The passes never move
        along such a mode, so neither does the step: a least-squares step
        bought the temperature's residual with a composition change (0.6 %
        of a tank-held loop's O2). Where I - dG/ds is regular this is its
        inverse. A mode is free when its singular value is at the rounding
        level of the matrix (numpy's numerical rank: sigma_max n eps), on
        the matrix scaled to the settle test's units, which keeps its
        eigenvalues and so the loop gains. None where a slope, the right
        side or the state is not finite: a NaN state has no step (and the
        SVD of a NaN matrix raises)."""
        d = self._scale(s)
        A = (np.eye(self.size) - Gs) * (d[None, :] / d[:, None])
        bs = b / (d[:, None] if b.ndim == 2 else d)
        if not (np.all(np.isfinite(A)) and np.all(np.isfinite(bs))):
            return None
        U, S, _ = np.linalg.svd(A)
        tol = (S[0] if S.size else 0.0) * self.size * np.finfo(float).eps
        rank = int(np.sum(tol < S))
        if rank == self.size:
            out = np.linalg.solve(A, bs)
        else:
            Ur = U[:, :rank]
            out = Ur @ np.linalg.lstsq(A @ Ur, bs, rcond=None)[0]
        return out * (d[:, None] if b.ndim == 2 else d)

    def newton_point(
        self, s_read: np.ndarray, s_out: np.ndarray, Gs: np.ndarray
    ) -> np.ndarray | None:
        """The fixed point of G's linearisation at s_read:
        s_read + (I - dG/ds)^-1 (G(s_read) - s_read); None where it has
        none to give (``_solve``)."""
        step = self._solve(Gs, s_out - s_read, s_read)
        return None if step is None else s_read + step

    def gas_point(self, s: np.ndarray, s_read: np.ndarray, s_out: np.ndarray) -> bool:
        """Whether ``s`` keeps every lagged Tt that both the read and the
        pass's states hold above 0 K above it, and is finite. A state
        already below 0 K (a trial point whose cooling drives it past any
        gas) has no gas range to keep (#1505)."""
        if not np.all(np.isfinite(s)):
            return False
        for sl in self.slots:
            if sl.i_T is None:
                continue
            i = sl.i_T
            if s[i] <= 0.0 and s_read[i] > 0.0 and s_out[i] > 0.0:
                return False
        return True

    def overshot(self, s_out: np.ndarray, s_read: np.ndarray | None) -> bool:
        """Whether a pass took a lagged Tt from a gas's to 0 K or below
        (#1649). A wall takes far more from a trickle than it carries when it
        reads the node at a Tt that is not its own: no gas a next pass could
        read, and not the fixed point either, which a pass returns as it read
        it. A state read below 0 K already is another matter (#1505)."""
        return any(
            sl.i_T is not None and s_out[sl.i_T] <= 0.0 and (s_read is None or s_read[sl.i_T] > 0.0)
            for sl in self.slots
        )

    def near(self, s: np.ndarray, s_read: np.ndarray) -> np.ndarray:
        """The Newton point ``s`` brought back along its step until no lagged
        Tt is more than doubled or halved from what the pass read (#1649),
        for a loop that has overshot. A loop whose fixed point is below 0 K halves its way down and
        is let go under 1 K, to be refused as before (#1505).

        The factor 2, scanned on 15 wall layouts of 1e-3 to 5 m^2 at 1e-8 to
        1e-4 kg/s (1,200 loops): 0 / 0 / 2 / 2 / 4 / 18 / 110 refused at 1.2 /
        1.5 / 2 / 3 / 5 / 20 / no limit, 29.6 / 27.7 / 26.6 / 27.0 / 27.7 /
        28.3 / 24.0 thousand passes."""
        t = 1.0
        for sl in self.slots:
            i = sl.i_T
            if i is None or not s_read[i] > 1.0:
                continue
            step = s[i] - s_read[i]
            room = s_read[i] if step > 0.0 else 0.5 * s_read[i]
            if abs(step) > room:
                t = min(t, room / abs(step))
        return s if t == 1.0 else s_read + t * (s - s_read)

    def clean_composition(self, s: np.ndarray) -> np.ndarray:
        """``s`` with each composition's rounding-level negative fractions
        clipped and the fractions renormalised to sum 1 (the absent species
        hold none)."""
        s = s.copy()
        for sl in self.slots:
            y = np.clip(s[sl.i_Y : sl.i_Y + len(self.species)], 0.0, None)
            total = float(y.sum())
            if total > 0.0:
                s[sl.i_Y : sl.i_Y + len(y)] = y / total
        return s

    # -- the settled relay -------------------------------------------------

    def substitute(self, relay: dict, Gs: np.ndarray, s: np.ndarray) -> dict:
        """The relay with the virtual columns substituted out at the fixed
        point: every package's d/dx += sum_v d/d(s_v) ds_v/dx, with
        ds/dx = (I - dG/ds)^-1 dG/dx. Exact for the linear relay."""
        top = self.base + self.size
        x_cols = sorted({c for s in self.slots for c in relay.get(s.key, {}) if c < self.base})
        Gx = self._rows(relay, x_cols)
        R = self._solve(Gs, Gx, s) if x_cols else None
        if R is None:
            # Nothing lagged moves with x, or a slope or state is not finite
            # (an unsettled exit on a NaN state): the lagged columns go.
            return {k: {c: p for c, p in v.items() if c < self.base} for k, v in relay.items()}
        out: dict = {}
        for key, cols in relay.items():
            virt = [(c - self.base, p) for c, p in cols.items() if self.base <= c < top]
            new = {c: p for c, p in cols.items() if c < self.base}
            if not virt:
                out[key] = new
                continue
            vi = np.array([i for i, _ in virt])
            Rv = R[vi, :]  # (n_virt, n_x)
            for field in _SCALARS:
                if not any(field in p for _, p in virt):
                    continue
                a = np.array([float(p.get(field, 0.0)) for _, p in virt])
                d = a @ Rv
                for j in np.nonzero(d)[0]:
                    c = x_cols[j]
                    pkg = new.get(c)
                    if pkg is None:
                        pkg = new[c] = _empty_like(virt[0][1])
                    else:
                        pkg = new[c] = _copy(pkg)
                    pkg[field] = float(pkg.get(field, 0.0)) + float(d[j])
            ys = [p.get("Y") for _, p in virt]
            if any(y is not None for y in ys):
                ny = next(len(y) for y in ys if y is not None)
                A = np.array(
                    [np.zeros(ny) if y is None else np.asarray(y, dtype=float) for y in ys]
                )  # (n_virt, ny)
                D = Rv.T @ A  # (n_x, ny)
                for j in np.nonzero(np.any(D != 0.0, axis=1))[0]:
                    c = x_cols[j]
                    pkg = new.get(c)
                    pkg = new[c] = _empty_like(virt[0][1]) if pkg is None else _copy(pkg)
                    y0 = pkg.get("Y")
                    pkg["Y"] = (np.zeros(ny) if y0 is None else np.asarray(y0, dtype=float)) + D[j]
            out[key] = new
        return out


def _empty_like(pkg: dict) -> dict:
    out: dict[str, Any] = {"T": 0.0, "Pt": 0.0}
    y = pkg.get("Y")
    if y is not None:
        out["Y"] = np.zeros(len(y))
    return out


def _copy(pkg: dict) -> dict:
    out = dict(pkg)
    if "Y" in out and out["Y"] is not None:
        out["Y"] = np.array(out["Y"], dtype=float)
    return out
