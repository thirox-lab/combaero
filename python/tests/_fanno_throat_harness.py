"""Acceptance harness for the Fanno-Rayleigh choke (#1334, design v2).

The reference is an independent integration of the kernel's own dw/dx, so it
measures the choke's definition directly and never depends on which candidate
sonic point the kernel picks:

    G* is the largest G whose inlet trajectory reaches the exit subsonic:
    w > 0 at every x in [0, L), on the kernel's dw/dx.

``dw_dx`` transcribes ``rayleigh_dw_dx_impl`` (src/fanno_mach.cpp) in double
precision, on the same thermo, transport and friction calls. The march itself
(grid, RK4, choke modes) is not reused: LSODA at rtol 1e-11 integrates the
trajectory, stopped where w reaches 0, and G* is the bisected edge of
feasibility. The unchoked root is a Brent solve of the exit pressure of that
integration.

Run as a script for the per-family table (``--family F2``, ``--out x.jsonl``);
``test_fanno_throat_harness_1334.py`` runs the slow tier.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from collections.abc import Callable, Iterator
from dataclasses import asdict, dataclass, field, replace

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

import combaero as cb
from combaero import _core

AIR = tuple(cb.species.dry_air())

#: thermo::R_GAS (include/thermo.h) [J/(mol K)].
R_GAS = 8.31446261815324
#: The reference integration's tolerance (the reviewers' LSODA on #1360).
RTOL = 1e-11
#: Bisection on feasibility stops at this relative width of the G* bracket.
G_BRACKET_REL = 1e-12


@dataclass(frozen=True)
class Duct:
    """One cooled or heated duct: the arguments of fanno_rayleigh_channel_flow."""

    Pt0: float
    Tt0: float
    Tte: float
    L: float
    D: float
    rough: float = 0.0
    model: str = "haaland"
    fm: float = 1.0
    X: tuple[float, ...] = AIR
    label: str = ""

    @property
    def x(self) -> list[float]:
        return list(self.X)


# --- the kernel's dw/dx -----------------------------------------------------


def w_of_mach2(M2: float) -> float:
    """w = 1/M^2 - 1 + ln M^2, with the kernel's series near sonic."""
    eps = 1.0 - M2
    if not eps > 0.0:
        return 0.0
    if eps < 1e-4:
        return (
            eps * eps * (0.5 + eps * (2.0 / 3.0 + eps * (0.75 + eps * (0.8 + eps * (5.0 / 6.0)))))
        )
    return eps / M2 + math.log(M2)


def d_of_w(w: float) -> float:
    """d = 1/M^2 - 1 from w (the kernel's Newton)."""
    if w < 1e-4:
        s = math.sqrt(2.0 * w)
        dv = s * (1.0 + s * (1.0 / 3.0 + s / 36.0))
    else:
        dv = w + math.log(w + 1.0 + math.log(w + 2.0))
    for _ in range(12):
        if dv < 1e-3:
            fv = dv * dv * (0.5 - dv * (1.0 / 3.0 - dv * (0.25 - dv * (0.2 - dv / 6.0)))) - w
        else:
            fv = dv - math.log1p(dv) - w
        step = fv / (dv / (1.0 + dv))
        dv -= step
        if abs(step) <= 1e-15 * dv:
            break
    return dv


def dw_dx(duct: Duct, G: float, Tt: float, w: float) -> float:
    """The kernel's rayleigh_dw_dx at mass flux G, stagnation T Tt and w.

    dw/dx = -(2 k / (a cv)) [f a / (2 D) + (cp(Tt) / k)(a_T + (R/a - a_T/gamma)/M^2) dTt/dx],
    k = cp(T) + M^2 (da^2/dT) / 2; w <= 0 is evaluated at M = 1, as the kernel does.
    """
    X = duct.x
    inv_M2 = 1.0 + d_of_w(w) if w > 0.0 else 1.0
    M2 = 1.0 / inv_M2
    M = math.sqrt(M2)
    T = cb.fanno_state_at_mach(1.0, Tt, M, X).T
    R = cb.specific_gas_constant(X)
    cpT = cb.cp_mass(T, X)
    cpTt = cb.cp_mass(Tt, X)
    cp_mol = cb.cp(T, X)
    cv_mol = cp_mol - R_GAS
    gam = cp_mol / cv_mol
    a2 = gam * R * T
    # d(a^2)/dT = R (gamma + T dgamma/dT), dgamma/dT = -R_u cp' / cv^2 (molar).
    da2 = R * (gam + T * (-R_GAS * cb.dcp_dT(T, X) / (cv_mol * cv_mol)))
    a = math.sqrt(a2)
    a_T = 0.5 * da2 / a
    cv = cpT - R
    k = cpT + 0.5 * M2 * da2
    u = M * a
    if duct.model == "fixed":
        f = duct.fm
    else:
        P = G * R * T / u
        Re = G * duct.D / cb.viscosity(T, P, X)
        f = _core.friction_and_jacobian(duct.model, Re, duct.rough / duct.D).result[0] * duct.fm
    gamma = cpT / cv
    dTt_dx = (duct.Tte - duct.Tt0) / duct.L
    fric = f * a / (2.0 * duct.D)
    heat = (cpTt / k) * (a_T + inv_M2 * (R / a - a_T / gamma)) * dTt_dx
    return -(2.0 * k / (a * cv)) * (fric + heat)


def sonic_slope(duct: Duct, G: float, x: float) -> float:
    """N(x) = dw/dx on the sonic line w = 0."""
    return dw_dx(duct, G, duct.Tt0 + (duct.Tte - duct.Tt0) * x / duct.L, 0.0)


# --- the reference trajectory ----------------------------------------------


@dataclass
class Trajectory:
    reached: bool  # w > 0 all the way to L
    x_sonic: float  # where w reached 0 (L if it did not)
    w_min: float
    w_exit: float
    nfev: int


def g_max(duct: Duct) -> float:
    """The inlet's sonic flux."""
    return _core.fanno_sonic_mass_flux(duct.Pt0, duct.Tt0, duct.x)


def inlet_w(duct: Duct, G: float) -> float:
    M = cb.fanno_inlet_mach(duct.Pt0, duct.Tt0, G, duct.x)
    return w_of_mach2(M * M)


def trajectory(duct: Duct, G: float) -> Trajectory:
    """Integrate w from the isentropic inlet at G; stop where w reaches 0."""
    w0 = inlet_w(duct, G)
    if not w0 > 0.0:
        return Trajectory(False, 0.0, 0.0, 0.0, 0)
    dTt = (duct.Tte - duct.Tt0) / duct.L

    def rhs(x: float, y: np.ndarray) -> list[float]:
        return [dw_dx(duct, G, duct.Tt0 + dTt * x, float(y[0]))]

    def sonic(x: float, y: np.ndarray) -> float:
        return float(y[0])

    sonic.terminal = True  # type: ignore[attr-defined]
    sonic.direction = -1  # type: ignore[attr-defined]
    atol = RTOL * 1e-6 * w0
    try:
        sol = solve_ivp(
            rhs, (0.0, duct.L), [w0], method="LSODA", rtol=RTOL, atol=atol, events=sonic
        )
    except ValueError:
        # The event's root finder found no sign change inside a step (w0 near
        # 0, at G_max): integrate on fine steps instead. dw/dx at w <= 0 is
        # the kernel's M = 1 value, so the integration continues through it.
        sol = solve_ivp(
            rhs, (0.0, duct.L), [w0], method="LSODA", rtol=RTOL, atol=atol,
            max_step=duct.L / 4096,
        )  # fmt: skip
        below = np.nonzero(sol.y[0] <= 0.0)[0]
        if below.size:
            return Trajectory(False, float(sol.t[below[0]]), 0.0, float(sol.y[0][-1]), sol.nfev)
    ws = sol.y[0]
    if sol.t_events is not None and sol.t_events[0].size:
        return Trajectory(False, float(sol.t_events[0][0]), 0.0, float(ws[-1]), sol.nfev)
    return Trajectory(bool(ws.min() > 0.0), duct.L, float(ws.min()), float(ws[-1]), sol.nfev)


def g_star_ref(duct: Duct) -> tuple[float, float]:
    """G* by bisection on feasibility, and where the first infeasible
    trajectory above it went sonic (x*/L of the binding sonic point)."""
    hi = g_max(duct)
    lo_t = trajectory(duct, hi * (1.0 - 1e-13))
    if lo_t.reached:
        return hi, 0.0
    lo = 0.5 * hi
    while not trajectory(duct, lo).reached:
        hi, lo = lo, 0.5 * lo
    x_hi = 0.0
    while hi - lo > G_BRACKET_REL * hi:
        mid = 0.5 * (lo + hi)
        t = trajectory(duct, mid)
        if t.reached:
            lo = mid
        else:
            hi, x_hi = mid, t.x_sonic
    return 0.5 * (lo + hi), x_hi / duct.L


def exit_pressure_ref(duct: Duct, G: float, exit_total: bool) -> float:
    """Exit static (or stagnation) pressure of the reference trajectory at G."""
    t = trajectory(duct, G)
    d = d_of_w(t.w_exit) if t.w_exit > 0.0 else 0.0
    Me = math.sqrt(1.0 / (1.0 + d))
    s = cb.fanno_state_at_mach(1.0, duct.Tte, Me, duct.x)
    P = G * s.P
    if exit_total:
        X = duct.x
        R = cb.specific_gas_constant(X)
        P *= math.exp((cb.s_mass(duct.Tte, X, 101325.0) - cb.s_mass(s.T, X, 101325.0)) / R)
    return P


def unchoked_ref(duct: Duct, P: float, exit_total: bool, G_star: float) -> float:
    """The unchoked root of the reference: the first G (from low flux) whose
    exit pressure falls to P. The needed drive can fold (#1167), so the
    bracket comes from a scan up to G*, not from G* alone."""
    f = lambda G: exit_pressure_ref(duct, G, exit_total) - P  # noqa: E731
    grid = list(G_star * np.geomspace(1e-6, 1.0 - 1e-9, 48))
    lo, f_lo = grid[0], f(grid[0])
    for G in grid[1:]:
        f_G = f(G)
        if (f_lo > 0.0) != (f_G > 0.0):
            return brentq(f, lo, G, xtol=1e-14 * G_star, rtol=1e-15)
        lo, f_lo = G, f_G
    raise ValueError(f"no unchoked root below G* at P {P}")


# --- the kernel ---------------------------------------------------------------


def kernel_g_star(duct: Duct, **kw: float) -> float:
    d = replace(duct, **kw) if kw else duct
    return cb.fanno_rayleigh_choked_mass_flux(
        d.Pt0, d.Tt0, d.Tte, d.x, d.L, d.D, d.rough, d.model, d.fm
    )


def kernel_flow(
    duct: Duct, P: float, exit_total: bool, derivs: bool = True, **kw: float
) -> cb.FannoChannelFlow:
    d = replace(duct, **kw) if kw else duct
    return cb.fanno_rayleigh_channel_flow(
        d.Pt0, d.Tt0, d.Tte, d.x, P, exit_total, d.L, d.D, d.rough, d.model, d.fm, -1.0, [],
        derivs,
    )  # fmt: skip


def richardson(f: Callable[[float], float], x: float, h: float) -> float:
    d1 = (f(x + h) - f(x - h)) / (2.0 * h)
    d2 = (f(x + 0.5 * h) - f(x - 0.5 * h)) / h
    return (4.0 * d2 - d1) / 3.0


def resolved(f: Callable[[float], float], x: float) -> tuple[float, float]:
    """A Richardson difference (step 3e-5 |x|) and its spread over 1e-4 .. 1e-5 |x|:
    the widest gap among all three, so the middle step's own noise counts (#1371)."""
    r = [richardson(f, x, s * abs(x)) for s in (1e-4, 3e-5, 1e-5)]
    return r[1], max(r) - min(r)


# --- metrics ------------------------------------------------------------------

#: Proposed bounds (design v2, section D), to be confirmed on main's numbers.
#: Kernel G* against the reference, relative. Design v2 proposed 1e-6; main's worst
#: exit choke on F1 is 1.01e-6 (F1-286, a heated duct, L/D 219), and exit chokes
#: stay bit-identical to main (owner, 2026-11-30), so the bound must hold them.
G_BOUND = 2e-6
TANGENT_REL = 1e-6  # tangent against Richardson: TANGENT_REL |ref| + 2 spread
RESOLVED_REL = 1e-4  # Richardson spread (steps 1e-4 .. 1e-5 |x|) against |ref|
ONSET_BOUND = 1e-6  # |G_choked / G_unchoked - 1| across the onset of choking
#: A sweep's step against the trapezoid of the kernel's slopes, relative to the
#: step: a wrong slope shows at its own size, a jump of G* as O(1). The h^3
#: curvature term is ~1e-7 of the step at #1360's 0.02 K steps on hotcold.
TRAPEZOID_BOUND = 1e-6

#: The drives of the unchoked checks, as fractions of (Pt0 - P_onset) above the onset.
DRIVES = (0.03, 0.3)


def topology(duct: Duct, G: float, n: int = 128) -> str:
    """Sign pattern of N(x) over the duct at G, e.g. '-+-'."""
    out = ""
    for k in range(n + 1):
        c = "+" if sonic_slope(duct, G, duct.L * k / n) >= 0.0 else "-"
        if not out or out[-1] != c:
            out += c
    return out


def _tangent_excess(an: float, ref: float, spread: float, scale: float) -> tuple[float, float]:
    """(|an - ref| over its allowance, the spread over its allowance); each
    <= 1 passes. ``scale`` floors |ref| at 1e-3 G / |x| for slopes near zero.
    A spread above RESOLVED_REL scale means G itself is not smooth at the
    difference step (a sawtooth, a rootless band): the difference then proves
    nothing either way, and that is a failure of its own."""
    s = max(abs(ref), scale)
    return abs(an - ref) / (TANGENT_REL * s + 2.0 * spread), spread / (RESOLVED_REL * s)


def _choked_tangents(duct: Duct) -> dict[str, list[float]]:
    r = kernel_flow(duct, 1e-3 * duct.Pt0, False)
    out = {}
    for name, an in (("Pt0", r.dG_dPt0), ("Tt0", r.dG_dTt0), ("Tte", r.dG_dTt_exit)):
        x0 = getattr(duct, name)
        ref, spread = resolved(lambda v, n=name: kernel_g_star(duct, **{n: v}), x0)
        out[name] = [an, ref, spread, *_tangent_excess(an, ref, spread, 1e-3 * r.G / abs(x0))]
    return out


def _unchoked_tangents(duct: Duct, P: float, exit_total: bool) -> dict[str, list[float]]:
    r = kernel_flow(duct, P, exit_total)
    out = {}
    for name, an in (
        ("P", r.dG_dP_target), ("Pt0", r.dG_dPt0), ("Tt0", r.dG_dTt0), ("Tte", r.dG_dTt_exit)
    ):  # fmt: skip
        x0 = P if name == "P" else getattr(duct, name)
        if name == "P":
            ref, spread = resolved(lambda v: kernel_flow(duct, v, exit_total, False).G, P)
        else:
            ref, spread = resolved(
                lambda v, n=name: kernel_flow(duct, P, exit_total, False, **{n: v}).G, x0
            )
        out[name] = [an, ref, spread, *_tangent_excess(an, ref, spread, 1e-3 * r.G / abs(x0))]
    return out


def kernel_onset_jump(duct: Duct, exit_total: bool) -> float:
    """|G_c / G_u - 1| across the kernel's own onset of choking (P_target bisected)."""
    a, b = duct.Pt0 * (1.0 - 1e-6), 1.0
    for _ in range(50):
        m = 0.5 * (a + b)
        if kernel_flow(duct, m, exit_total, False).choked:
            b = m
        else:
            a = m
    return abs(
        kernel_flow(duct, b, exit_total, False).G / kernel_flow(duct, a, exit_total, False).G - 1.0
    )


def _guard(fn: Callable[[], object]) -> object:
    try:
        return fn()
    except Exception as e:  # noqa: BLE001 -- a throw is a metric here
        return f"THROW {type(e).__name__}: {str(e)[:120]}"


def evaluate(
    duct: Duct,
    drives: tuple[float, ...] = DRIVES,
    exit_total: bool = False,
    tangents: bool = True,
    onset: bool = True,
    P: float | None = None,
) -> dict:
    """Every metric of one duct. ``P`` adds one unchoked check at that drive
    (F1's sampled target, F7's pinned drives)."""
    t0 = time.perf_counter()
    row: dict = {"label": duct.label, "duct": asdict(duct) | {"X": None}}
    G_ref, xs = g_star_ref(duct)
    row |= {"G_max": g_max(duct), "G_ref": G_ref, "xs_ref": xs, "topo": topology(duct, G_ref)}
    sonic_inlet = G_ref >= row["G_max"] * (1.0 - 1e-11)
    row["mode_ref"] = "inlet" if sonic_inlet else ("exit" if xs > 0.999 else "throat")
    g = _guard(lambda: kernel_g_star(duct))
    row["G_kernel"] = g
    row["G_err"] = g / G_ref - 1.0 if isinstance(g, float) else None
    if tangents and isinstance(g, float):
        row["t_choked"] = _guard(lambda: _choked_tangents(duct))
    P_on = exit_pressure_ref(duct, G_ref * (1.0 - 1e-9), exit_total)
    targets = [P_on + s * (duct.Pt0 - P_on) for s in drives] + ([P] if P is not None else [])
    row["unchoked"] = []
    for Pk in targets:
        u: dict = {"P": Pk}
        if Pk <= P_on:
            u["skip"] = "choked"
            row["unchoked"].append(u)
            continue
        u["G_ref"] = unchoked_ref(duct, Pk, exit_total, G_ref)
        r = _guard(lambda P_=Pk: kernel_flow(duct, P_, exit_total, False))
        if isinstance(r, str):
            u["G_kernel"] = r
        else:
            u["G_kernel"], u["choked"] = r.G, r.choked
            u["G_err"] = r.G / u["G_ref"] - 1.0
            if tangents:
                u["t"] = _guard(lambda P_=Pk: _unchoked_tangents(duct, P_, exit_total))
        row["unchoked"].append(u)
    # The onset of a sonic-inlet choke can be the end of a fold of the needed
    # drive (#1167), where G jumps by definition: checked at throats and exits.
    if onset and isinstance(g, float) and row["mode_ref"] != "inlet":
        row["onset_jump"] = _guard(lambda: kernel_onset_jump(duct, exit_total))
    row["kernel_ms"] = {"choked": _kernel_ms(duct, 1e-3 * duct.Pt0, exit_total)}
    live = [u["P"] for u in row["unchoked"] if "G_ref" in u]
    if live:
        row["kernel_ms"]["unchoked"] = _kernel_ms(duct, live[0], exit_total)
    row["seconds"] = time.perf_counter() - t0
    return row


def _kernel_ms(duct: Duct, P: float, exit_total: bool, n: int = 5) -> float | None:
    """Mean wall time of one fanno_rayleigh_channel_flow call with tangents [ms]."""
    t = time.perf_counter()
    for _ in range(n):
        if isinstance(_guard(lambda: kernel_flow(duct, P, exit_total)), str):
            return None
    return 1e3 * (time.perf_counter() - t) / n


def _tangent_failures(name: str, t: dict, where: str) -> list[str]:
    out = []
    for k, v in t.items():
        if not v[4] <= 1.0:
            out.append(f"{name}/d{k} unresolved (spread x{v[4]:.1g}){where}")
        elif not v[3] <= 1.0:
            out.append(f"{name}/d{k} {v[0]:.6g} vs {v[1]:.6g} (x{v[3]:.1f}){where}")
    return out


def failures(row: dict) -> list[str]:
    """The bounds a row breaks (empty: the duct passes)."""
    out = []
    if isinstance(row.get("G_kernel"), str):
        out.append(f"G*: {row['G_kernel']}")
    elif abs(row["G_err"]) > G_BOUND:
        out.append(f"G* {row['G_err']:+.2e}")
    tc = row.get("t_choked")
    if isinstance(tc, str):
        out.append(f"choked tangents: {tc}")
    elif tc:
        out += _tangent_failures("dG*", tc, "")
    for u in row.get("unchoked", []):
        if "skip" in u:
            continue
        if isinstance(u["G_kernel"], str):
            out.append(f"unchoked: {u['G_kernel']}")
            continue
        # The drive lies above the reference's onset: a kernel that chokes
        # there returns G* with dG/dP = 0, which a difference of the same
        # constant G* would confirm.
        if u.get("choked"):
            out.append(f"choked at P {u['P']:.6g}, the reference is not")
            continue
        t = u.get("t")
        if isinstance(t, str):
            out.append(f"unchoked tangents: {t}")
        elif t:
            out += _tangent_failures("dG", t, f" at P {u['P']:.6g}")
    j = row.get("onset_jump")
    if isinstance(j, str):
        out.append(f"onset: {j}")
    elif j is not None and j > ONSET_BOUND:
        out.append(f"onset jump {j:.2e}")
    return out


def notes(row: dict) -> list[str]:
    """Reported, not bound: the unchoked root against the reference. It is the
    forward march's 32-step error, which #1334 does not target; at low flux it
    is #1210's (up to 4e-4 of G on main). The kernel PR compares it with main."""
    return [
        f"unchoked G {u['G_err']:+.1e} at G/G* {u['G_ref'] / row['G_ref']:.3g}"
        for u in row.get("unchoked", []) if "G_err" in u and abs(u["G_err"]) > G_BOUND
    ]  # fmt: skip


def compare(base: str, new: str) -> None:
    """Two harness runs of the same cases: bit identity of G* and of the
    unchoked roots by reference mode, the error change, and the cost ratio."""

    def load(path: str) -> dict:
        with open(path) as fh:
            rows = [json.loads(line) for line in fh]
        return {(r["family"], r["label"]): r for r in rows if "G_ref" in r}

    a, b = load(base), load(new)
    stats: dict = {}
    for k in a.keys() & b.keys():
        ra, rb = a[k], b[k]
        m = stats.setdefault(ra["mode_ref"], {"n": 0, "same": 0, "worse": 0, "us": 0, "us_same": 0})
        m["n"] += 1
        m["same"] += ra["G_kernel"] == rb["G_kernel"]
        if isinstance(ra["G_err"], float) and isinstance(rb["G_err"], float):
            m["worse"] += abs(rb["G_err"]) > abs(ra["G_err"]) * 1.01 + 1e-12
        for ua, ub in zip(ra["unchoked"], rb["unchoked"], strict=False):
            if "G_kernel" in ua and "G_kernel" in ub:
                m["us"] += 1
                m["us_same"] += ua["G_kernel"] == ub["G_kernel"]
        for kind in ("choked", "unchoked"):
            ta, tb = ra.get("kernel_ms", {}).get(kind), rb.get("kernel_ms", {}).get(kind)
            if ta and tb:
                m.setdefault("t_" + kind, []).append(tb / ta)
    for mode, m in sorted(stats.items()):
        print(f"{mode:6s} {m['n']:5d} ducts: G* identical {m['same']}, worse {m['worse']}; "
              f"unchoked identical {m['us_same']}/{m['us']}; kernel time x"
              f"{np.median(m.get('t_choked', [np.nan])):.2f} choked, "
              f"x{np.median(m.get('t_unchoked', [np.nan])):.2f} unchoked")  # fmt: skip


def sweep_tte(duct: Duct, values: list[float]) -> dict:
    """G* and its slope along Tt_exit: each step against the trapezoid of the
    kernel's slopes, and each point against the reference."""
    pts = []
    for T in values:
        d = replace(duct, Tte=T)
        p: dict = {"Tte": T, "G_ref": g_star_ref(d)[0]}
        r = _guard(lambda d_=d: kernel_flow(d_, 1e-3 * d_.Pt0, False))
        if isinstance(r, str):
            p["G_kernel"] = r
        else:
            p["G_kernel"], p["slope"] = r.G, r.dG_dTt_exit
            p["G_err"] = r.G / p["G_ref"] - 1.0
        pts.append(p)
    steps = []
    for a, b in zip(pts, pts[1:], strict=False):
        if "slope" in a and "slope" in b:
            trap = 0.5 * (b["Tte"] - a["Tte"]) * (a["slope"] + b["slope"])
            step = b["G_kernel"] - a["G_kernel"]
            steps.append((step - trap) / max(abs(step), 1e-12 * a["G_kernel"]))
    return {"label": duct.label, "points": pts, "trapezoid": steps}


def sweep_failures(sw: dict) -> list[str]:
    out = [
        f"Tte {p['Tte']}: {p['G_kernel']}" for p in sw["points"] if isinstance(p["G_kernel"], str)
    ]
    out += [
        f"Tte {p['Tte']}: G* {p['G_err']:+.2e}" for p in sw["points"]
        if "G_err" in p and abs(p["G_err"]) > G_BOUND
    ]  # fmt: skip
    out += [
        f"step {k} ({sw['points'][k]['Tte']}): trapezoid {e:+.2e}"
        for k, e in enumerate(sw["trapezoid"]) if abs(e) > TRAPEZOID_BOUND
    ]  # fmt: skip
    return out


# --- families -----------------------------------------------------------------


@dataclass(frozen=True)
class Case:
    """A duct and how to check it: ``P`` / ``exit_total`` add one pinned drive."""

    duct: Duct
    P: float | None = None
    exit_total: bool = False
    tangents: bool = True
    onset: bool = True
    drives: tuple[float, ...] = field(default=DRIVES)

    def run(self) -> dict:
        return evaluate(self.duct, self.drives, self.exit_total, self.tangents, self.onset, self.P)


def mixture(name: str) -> tuple[float, ...]:
    X = [0.0] * cb.num_species()
    X[[cb.species_name(k) for k in range(cb.num_species())].index(name)] = 1.0
    return tuple(X)


def f1_random(n: int = 1500, seed: int = 1) -> Iterator[Case]:
    """#1360's sample: the draws of its sample_ducts script, in order."""
    rng = np.random.default_rng(seed)
    models = ["haaland", "colebrook", "serghides", "petukhov", "fixed"]
    for i in range(n):
        Pt0 = float(10 ** rng.uniform(5, 6.3))
        Tt0 = float(rng.uniform(300, 1500))
        Tte = float(Tt0 * math.exp(rng.uniform(-1.0, 0.6)))
        D = float(10 ** rng.uniform(-2.5, -1.3))
        L = float(D * 10 ** rng.uniform(0.7, 2.7))
        model = models[int(rng.integers(len(models)))]
        fm = float(rng.uniform(0.02, 0.05)) if model == "fixed" else 1.0
        rough = float(rng.choice([0.0, 1e-5]))
        et = bool(rng.integers(2))
        P = float(Pt0 * (1 - rng.uniform(0, 1) ** 2))
        d = Duct(Pt0, Tt0, Tte, L, D, rough, model, fm, label=f"F1-{i}")
        yield Case(d, P=P, exit_total=et, tangents=False, onset=False, drives=())


def _micro_duct(
    rng: np.random.Generator, label: str, X: tuple[float, ...], Re: tuple, cool: tuple
) -> Duct:
    """A cooled duct sized to a target inlet Reynolds number at the sonic flux."""
    Pt0 = float(10 ** rng.uniform(4.4, 6.0))
    Tt0 = float(rng.uniform(700, 1400))
    Tte = float(Tt0 * rng.uniform(*cool))
    G = _core.fanno_sonic_mass_flux(Pt0, Tt0, list(X))
    D = float(rng.uniform(*Re)) * cb.viscosity(Tt0, Pt0, list(X)) / G
    L = float(D * 10 ** rng.uniform(1.0, 1.8))
    rough = float(D * 10 ** rng.uniform(-2.5, -1.2))
    model = ["colebrook", "haaland", "serghides"][int(rng.integers(3))]
    return Duct(Pt0, Tt0, Tte, L, D, rough, model, float(rng.uniform(0.8, 1.3)), X, label)


def search(
    make: Callable[[np.random.Generator, int], Duct],
    keep: Callable[[str], bool],
    n: int,
    seed: int,
    tries: int = 2000,
) -> list[Duct]:
    """Draw ducts until ``n`` have a sonic line (N at the reference G*) that ``keep`` accepts."""
    rng = np.random.default_rng(seed)
    out = []
    for i in range(tries):
        d = make(rng, i)
        try:
            if not keep(topology(d, 0.99 * g_max(d), 32)):  # cheap prefilter
                continue
            G, _ = g_star_ref(d)
        except Exception:  # noqa: BLE001, S112 -- an unreachable draw is skipped
            continue
        if keep(topology(d, G)):
            out.append(replace(d, label=f"{d.label}:{topology(d, G)}"))
            if len(out) == n:
                break
    return out


def f2_blend(n: int = 12, seed: int = 2) -> list[Duct]:
    """Rough micro-ducts in the laminar-turbulent blend whose sonic line
    changes sign at least twice (- + -, + - +, ...): review round 2's search."""
    return search(
        lambda r, i: _micro_duct(r, f"F2-{i}", AIR, (1500, 5000), (0.45, 0.8)),
        lambda t: len(t) >= 3, n, seed,
    )  # fmt: skip


def f6_laminar(n: int = 8, seed: int = 6) -> list[Duct]:
    """Strongly cooled laminar throats, in air and in argon (gamma 5/3)."""
    ar = mixture("AR")
    return search(
        lambda r, i: _micro_duct(r, f"F6-{i}", ar if i % 2 else AIR, (200, 1800), (0.25, 0.5)),
        lambda t: t.startswith("-+"), n, seed,
    )  # fmt: skip


def f1_cases(n: int, seed: int = 1) -> list[Case]:
    return list(f1_random(n, seed))


#: The - + - blend duct of #1360's review round 1, and its neighbours.
BLEND = Duct(
    506832.83828573854, 965.6822074775004, 611.11142416288, 0.002045535672899541,
    0.00010251963651864218, 3.0755890955592655e-06, "colebrook", label="blend",
)  # fmt: skip
#: - + -: N rises and falls inside a 2.2 mm duct (#1360's second read).
MPM_22MM = Duct(
    25422.194686034632, 1021.9382587905437, 557.2283688125776, 0.0548761537663769,
    0.002195046150655076, 8.135588286785838e-5, "colebrook", 0.9440521015938446, label="mpm-2.2mm",
)  # fmt: skip
#: N < 0 throughout at G_max, - + - at the exit's flux (#1360 review round 2).
LOBE_AT_GE = Duct(
    156951.3363505514, 1353.8396375215762, 528.9540323374532, 0.014295748487532072,
    0.00042781848134823086, 1.8424744588602806e-5, "colebrook", 1.2922233752522634,
    label="lobe-at-Ge",
)  # fmt: skip
#: Gemini's bug 4 (#1360 follow-up): a laminar-trough - + duct.
TROUGH = Duct(120000.0, 1000.0, 300.0, 0.01624, 0.0005, 2e-5, "haaland", label="trough")
#: hotcold:10's cooled duct (#1334) and test_fanno_rayleigh_tangents_1276's throat.
HOTCOLD = Duct(1e6, 700.0, 573.0176, 0.2, 0.008, 0.0, "haaland", label="hotcold")
LONG = Duct(5e5, 600.0, 320.0, 1.0, 0.02, 1e-5, "haaland", label="long")


def f2_anchors() -> list[Duct]:
    return [
        BLEND, replace(BLEND, Tte=620.5, label="blend-620.5"),
        replace(BLEND, Tte=623.0, label="blend-623"), replace(BLEND, Tte=601.5, label="blend-601.5"),
        MPM_22MM, LOBE_AT_GE,
    ]  # fmt: skip


def f3_trough_l(n: int = 51) -> list[Duct]:
    """Bug 4's duct swept in L over 0.0160-0.0165 m (G* sawtoothed by ~1e-4)."""
    return [
        replace(TROUGH, L=float(L), label=f"trough-L{L:.6f}")
        for L in np.linspace(0.0160, 0.0165, n)
    ]


#: Both sit on the kink between the heated and the cooled mode (Tt_exit = Tt0):
#: their G* has one-sided slopes there, so they are checked without tangents.
NEAR_FRICTIONLESS = Duct(
    5e5, 600.0, 600.0, 0.1, 0.02, 0.0, "fixed", 1e-13, label="near-frictionless"
)
FRICTIONLESS_NEAR_ADIABATIC = Duct(
    5e5, 600.0, 600.0 + 1e-11, 0.1, 0.02, 0.0, "haaland", 0.0, label="frictionless-near-adiabatic"
)


def f4_ends() -> list[Duct]:
    """+ - and + - + sonic lines, frictionless and near-adiabatic ducts."""
    return [
        Duct(123006.59925701549, 1000.0, 650.0, 0.007468794808272429, 0.0005, 2e-5, "colebrook",
             label="plus-minus"),
        Duct(132232.09420129165, 1000.0, 300.0, 0.013967, 0.0005, 2e-5, "haaland", label="plus-minus-plus"),
        NEAR_FRICTIONLESS, FRICTIONLESS_NEAR_ADIABATIC,
        Duct(5e5, 600.0, 600.0, 0.5, 0.02, 0.0, "haaland", label="adiabatic"),
    ]  # fmt: skip


#: F5: where the binding candidate changes along Tt_exit, on the blend duct.
#: N's interior rise binds from 618 K (x*/L 0.49) until N's bump vanishes,
#: near 625.5 K; above, the exit binds, its trajectory first running along a
#: near-sonic stretch (N's interior maximum just below zero; the zero of dw/dx
#: at w ~ 1e-6 there). Main took the exit candidate from about 624 K although
#: its own march crosses the sonic line inside N's bump. The reference's x_s
#: (where G* + 0 fails) stays inside until about 628.5 K: on the near-sonic
#: stretch a trajectory just above G* goes sonic there, while the exit binds.
#: Four sweeps, so each regime is judged apart:
#:   - THROAT: the rise binds;
#:   - HANDOVER: the bump vanishes (design v2's open case), with the exit
#:     just above it, where the residue decays to 5e-7 of a 0.05 K step only
#:     by 625.75 K;
#:   - NEAR_SONIC: the exit binds along the near-sonic stretch;
#:   - EXIT: the exit binds, the stretch gone.
#: #1360's build, where its throat binds, leaves trapezoid residues of at
#: most 1.5e-7 of the step at 0.1 K and 6.7e-8 at hotcold's 0.02 K: the
#: steps resolve a smooth G* within the bound.
F5_THROAT_SWEEP = (BLEND, [float(T) for T in np.arange(618.0, 625.1 + 1e-9, 0.1)])
F5_HANDOVER_SWEEP = (BLEND, [float(T) for T in np.arange(625.1, 625.8 + 1e-9, 0.1)])
F5_NEAR_SONIC_SWEEP = (BLEND, [float(T) for T in np.arange(625.8, 629.0 + 1e-9, 0.1)])
F5_EXIT_SWEEP = (BLEND, [float(T) for T in np.arange(629.0, 631.5 + 1e-9, 0.1)])
#: hotcold's old rootless band (Tt_exit 573.02-573.42 K) and its throat/inlet join.
HOTCOLD_SWEEP = (HOTCOLD, [float(T) for T in np.arange(572.9, 573.6 + 1e-9, 0.02)])
#: Bug 4's duct in Tt_exit (dG/dTt_exit up to 15x off on #1360's branch).
TROUGH_SWEEP = (TROUGH, [float(T) for T in np.arange(299.5, 300.5 + 1e-9, 0.05)])


def f7_cases() -> list[Case]:
    """#1167's folds at its pinned drives and #1210's low-flux duct."""
    last = Duct(3.0e6, 1400.0, 1000.0, 0.03, 0.01, label="1167-last")
    interior = Duct(2.0e5, 1800.0, 400.0, 0.3, 0.01, label="1167-interior")
    peak = Duct(204095.106, 627.788, 327.196, 0.0475957, 0.0329094, label="1167-near-peak")
    lowflux = Duct(111759.76, 1390.05, 428.78, 12.80e-3, 3.922e-3, 4.6e-6, "petukhov", 1.26,
                   label="1210-low-flux")  # fmt: skip
    return [
        Case(last, P=3.0e6 - 260294.0), Case(last, P=3.0e6 - 260957.0),
        Case(last, P=3.0e6 - 261621.0), Case(interior, P=2.0e5 - 100.0),
        Case(interior, P=2.0e5 - 13.7, exit_total=True), Case(peak, P=204095.106 - 353.9),
        Case(lowflux, P=111759.76 - 1.0, exit_total=True),
    ]  # fmt: skip


def family(name: str, n: int | None = None) -> tuple[list[Case], list[tuple[Duct, list[float]]]]:
    """The cases and Tt_exit sweeps of one family."""
    if name == "F1":
        return f1_cases(n or 1500), []
    if name == "F2":
        return [Case(d) for d in f2_anchors() + f2_blend(n or 12)], []
    if name == "F3":
        return [Case(d, tangents=False, onset=False, drives=()) for d in f3_trough_l(n or 51)], [
            TROUGH_SWEEP
        ]
    if name == "F4":
        kink = (NEAR_FRICTIONLESS, FRICTIONLESS_NEAR_ADIABATIC)
        return [Case(d, tangents=d not in kink) for d in f4_ends()], []
    if name == "F5":
        return [], [
            F5_THROAT_SWEEP,
            F5_HANDOVER_SWEEP,
            F5_NEAR_SONIC_SWEEP,
            F5_EXIT_SWEEP,
            HOTCOLD_SWEEP,
        ]
    if name == "F6":
        return [Case(d) for d in f6_laminar(n or 8)], []
    if name == "F7":
        return f7_cases() + [Case(HOTCOLD), Case(LONG)], []
    raise ValueError(name)


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--family", action="append", default=[], help="F1 .. F7 (repeatable)")
    p.add_argument("--n", type=int, default=None, help="cases for the sampled families")
    p.add_argument("--out", default=None, help="JSON lines, one per case and sweep")
    p.add_argument("--compare", nargs=2, metavar=("BASE", "NEW"), help="compare two --out runs")
    a = p.parse_args(argv)
    if a.compare:
        compare(*a.compare)
        return 0
    fh = open(a.out, "w") if a.out else None  # noqa: SIM115
    bad = 0
    for fam in a.family or ["F1", "F2", "F3", "F4", "F5", "F6", "F7"]:
        cases, sweeps = family(fam, a.n)
        errs = []
        for c in cases:
            row = c.run() | {"family": fam}
            fails = failures(row)
            bad += bool(fails)
            if isinstance(row["G_err"], float):
                errs.append(abs(row["G_err"]))
            print(f"{fam} {row['label']:34s} {row['mode_ref']:6s} {row['topo']:6s} "
                  f"G* {'throw' if row['G_err'] is None else format(row['G_err'], '+.1e'):>8s} "
                  f"{'; '.join(fails) or 'ok'}{''.join(' | ' + n for n in notes(row))}", flush=True)  # fmt: skip
            if fh:
                fh.write(json.dumps(row | {"failures": fails}, default=str) + "\n")
        for duct, values in sweeps:
            sw = sweep_tte(duct, values) | {"family": fam}
            fails = sweep_failures(sw)
            bad += bool(fails)
            worst = max((abs(e) for e in sw["trapezoid"]), default=float("nan"))
            print(f"{fam} sweep {sw['label']:28s} {len(values)} points, worst trapezoid {worst:.1e}: "
                  f"{'; '.join(fails[:6]) or 'ok'}{' ...' if len(fails) > 6 else ''}", flush=True)  # fmt: skip
            if fh:
                fh.write(json.dumps(sw | {"failures": fails}, default=str) + "\n")
        if errs:
            print(f"{fam}: {len(errs)} G*, |err| median {np.median(errs):.1e} max {max(errs):.1e}")
    if fh:
        fh.close()
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
