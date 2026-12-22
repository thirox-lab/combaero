"""Check a propagation's loop slopes against central differences of one pass.

A propagation that reads states ahead of its order Newton-solves the lagged
states s = G(s, x) (``combaero.network._lagged_loop``) and substitutes them out
of the relay with ds/dx = (I - dG/ds)^-1 dG/dx. That algebra is exact, so the
relay is right exactly when the seeded pass's dG/ds and dG/dx are. Both are
derivatives of ONE pass at fixed lagged states: well conditioned even where
the loop's own gain is within 1e-8 of 1 and central differences of the
settled F carry no digits.
"""

from __future__ import annotations

import copy
from typing import Any

import numpy as np

from combaero.network._eval_context import EvalContext, _PassState
from combaero.network._lagged_loop import LaggedLoop

#: Rows whose entries (in units of the row's state) stay below this carry
#: no signal a central difference resolves: rounding over a 1e-6 step left
#: up to 6e-11 where the slope is 0 (x rows of the walled loops).
_ROW_FLOOR = 1e-6


def _scaled_error(analytic: np.ndarray, fd: np.ndarray, col_scale: np.ndarray) -> float:
    """Largest deviation per row, relative to the row's largest |entry * column
    scale|, at least _ROW_FLOOR."""
    a = analytic * col_scale[None, :]
    f = fd * col_scale[None, :]
    worst = 0.0
    for i in range(a.shape[0]):
        ref = max(
            float(np.max(np.abs(f[i]), initial=0.0)),
            float(np.max(np.abs(a[i]), initial=0.0)),
            _ROW_FLOOR,
        )
        worst = max(worst, float(np.max(np.abs(a[i] - f[i]))) / ref)
    return worst


def pass_slope_errors(s: Any, x: np.ndarray, rel_step: float = 1e-6) -> tuple[float, float, int]:
    """(dG/ds error, dG/dx error, lagged vector size) of the last pass of a
    propagation at x, each relative to its rows' scale (T by itself, a mass
    fraction by 1, x_j by |x_j|)."""
    x = np.asarray(x, dtype=float)
    seen: dict[str, Any] = {}
    inner = s._propagate_pass  # noqa: SLF001

    def capture(*args: Any, **kw: Any) -> Any:
        ps = kw["pass_state"]
        seeds_before = ps.seeds
        prev_nodes, prev_film = dict(ps.prev_nodes), dict(ps.prev_film_inf)
        relay = inner(*args, **kw)
        if seeds_before is not None:
            seen.update(
                args=args,
                ctx=copy.copy(kw["ctx"]),
                prev_nodes=prev_nodes,
                prev_film=prev_film,
                lagged_nodes=set(ps.lagged_nodes),
                lagged_films=set(ps.lagged_films),
                species=s._present_species(kw["ctx"]),  # noqa: SLF001
                tears=ps.tears,
                relay=relay,
            )
        return relay

    s._propagate_pass = capture  # type: ignore[method-assign]  # noqa: SLF001
    try:
        s._propagate_states(x, ctx=EvalContext())  # noqa: SLF001
    finally:
        s._propagate_pass = inner  # type: ignore[method-assign]  # noqa: SLF001
    assert seen, "no seeded pass: nothing lags at this x"
    torn = {n for n in seen["lagged_nodes"] if n in seen["tears"]}
    loop = LaggedLoop(
        seen["lagged_nodes"],
        seen["lagged_films"],
        torn,
        s._own_pt_columns(seen["lagged_nodes"]),  # noqa: SLF001
        len(s.unknown_names),
        seen["species"],
        s._n_species,  # noqa: SLF001
    )
    _x0, order, reversed_ids = seen["args"][:3]
    s_read = loop.vector(seen["prev_nodes"], seen["prev_film"])
    assert s_read is not None

    def G(sv: np.ndarray, xv: np.ndarray) -> np.ndarray:
        nodes, films = loop.with_vector(sv, seen["prev_nodes"], seen["prev_film"])
        ps = _PassState(tears=seen["tears"])
        ps.prev_nodes, ps.prev_film_inf = nodes, films
        ctx = copy.copy(seen["ctx"])
        ctx.nodes, ctx.film_inf = {}, {}
        ctx.wall_Q, ctx.wall_results, ctx.target_Q = {}, {}, {}
        ctx.T_no_gas, ctx.pass_sources, ctx.boundary_arrivals = set(), {}, {}
        ctx.rayleigh_exit = {}
        inner(xv, order, reversed_ids, False, ctx=ctx, pass_state=ps)
        out = loop.vector(ctx.nodes, ctx.film_inf)
        assert out is not None
        return out

    relay = seen["relay"]
    Gs = loop.slopes(relay)
    d = loop._scale(s_read)  # noqa: SLF001
    fd_s = np.zeros_like(Gs)
    # A species absent from a lagged gas (Y_k = 0) is left out: no gas
    # holds a negative fraction to difference against, and the transport
    # mixing rules are not smooth there.
    present = [j for j in range(loop.size) if s_read[j] - rel_step * d[j] >= 0.0]
    for j in present:
        h = rel_step * d[j]
        sp, sm = s_read.copy(), s_read.copy()
        sp[j] += h
        sm[j] -= h
        fd_s[:, j] = (G(sp, x) - G(sm, x)) / (2.0 * h)
    err_s = _scaled_error(Gs[:, present] / d[:, None], fd_s[:, present] / d[:, None], d[present])

    cols = list(range(len(x)))
    Gx = loop._rows(relay, cols)  # noqa: SLF001
    fd_x = np.zeros_like(Gx)
    for j in cols:
        h = rel_step * max(abs(x[j]), 1e-12)
        xp, xm = x.copy(), x.copy()
        xp[j] += h
        xm[j] -= h
        fd_x[:, j] = (G(s_read, xp) - G(s_read, xm)) / (2.0 * h)
    err_x = _scaled_error(Gx / d[:, None], fd_x / d[:, None], np.maximum(np.abs(x), 1e-12))
    return err_s, err_x, loop.size
