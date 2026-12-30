"""The #1142 station chain's Jacobian meets FD on every row (#1157).

The network: a 5-row ImpingementPlateElement array fed by a
CrossflowSegmentElement chain src -> s1..s5 -> sink with Bassett bleed
stations, its gap an ImpingementCrossflowElement chain x1..x5 to the exit.
Fresh solvers on it read up to 3.8e-3 (``s2x`` / ``s3.P``, the supply
reversing at s3) against ``_fd_jacobian.fd_jacobian``.

The analytic Jacobian was right; the FD was not. Each flagged row's DUCT
drive (the Fanno kernel's Pt_in - Pt_out between the segment's own end
states, after the station half-drops) sits just above
``FANNO_FLOW_DRIVE_FLOOR`` (1 Pa): s2x 1.06 Pa, x3 1.19 Pa, forward x4
1.28 Pa. Below the floor the C++ kernel blends the flux into a cubic that
is C1 at the floor, so G'' jumps there. ``fd_jacobian`` stepped a pressure
column by 1 % of its smallest pressure GAP (0.24 Pa on s3.P, 0.48 Pa at the
Richardson 2h), which straddles that joint: the extrapolation assumes a
smooth h^2 error and amplifies the jump instead. Refining the step, the
s2x / s3.P entry converges to J as h^2 (7e-3 at 0.1 Pa, 8e-5 at 0.03 Pa,
9e-6 at 0.01 Pa central; 1e-8 Richardson at 0.01 Pa). Every other flagged
entry does the same. The step the pressure unknowns show is not the scale the
row curves on.

The helper (``_fd_jacobian.fd_jacobian``) now differences each row on its
own step ladder; a duct's row takes the largest step at most 1/50 of its
drive and 1/5 of the drive's distance to the floor, the cap this module
carried by hand before (``_fd_jacobian.FLOOR_MARGIN``,
``DRIVE_DIVISOR``). The helper also clears the kernels' warm starts before
each evaluation (with them, one x read twice differs by ~1e-11, the noise in
a structurally zero column).

Measured on the fixed points, the solved roots and perturbations, both supply
directions (macOS arm64, #1461), net of the FD's own error (``_net_error``):
at most 4.2e-8; without the net, 6.5e-8 (forward, x2's c2.P). x86 Linux read
1.09e-7 at x4's c4.P without the net, its FD estimate 7.9e-8. Near-zero holes
are held to ``NEAR_ZERO_HOLE_TOL``. The fixed points
are the quiet-machine roots of #1157 (the reversed one a point since #1178,
which moved that root: ``FIXED_X``, ``ROOT_X``), and the solved-root test
starts its solve at a root: a cold solve on a slow machine hands hybr over to LM on the wall-clock
stall rule, times out and returns an unconverged iterate (#1177).
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian, is_pressure, scaled_error

import combaero as cb
from combaero.network import (
    CrossflowSegmentElement,
    FlowNetwork,
    ImpingementCrossflowElement,
    ImpingementPlateElement,
    NetworkSolver,
    PlenumNode,
    PressureBoundary,
)

pytestmark = pytest.mark.slow

D = 0.00254
SPAN = 0.122
Z_D = 2.0
XN_D = 5.0
N_ROWS = 5
TOL = 1e-7
#: The kernels' warm starts (``solver._KERNEL_WARM_STARTS``).
WARM_STARTS = ("_last_G", "_last_M_exit")
#: Supply-duct area [m^2]: the supply reverses at a station / runs forward.
A_SUP = {"reversed": 1.2e-4, "forward": 1e-3}

#: The roots of #1157 on a quiet machine (compressible), by unknown; each
#: PlenumNode's Pt unknown is its P. The reversed one is a POINT since #1178:
#: the root of the kappa term that followed the leaving stream, with s3.P
#: moved +193.43 Pa (from 102632.282588) so that s2x's duct drive is again
#: 1.08 Pa (at 1.03 the difference passed the bound in 5 of 24 round-off
#: samples, #1673), the #1157 case (at the old s3.P it is 194 Pa under the
#: arriving-flow term). Its stations are still reversed (s4, s5) and meeting
#: (s3).
#: Its gap pressures are those its flows need (#1671).
#: The forward one is the root since #1671.
FIXED_X = {
    "reversed": {
        "s1.P": 101947.932693,
        "c1.P": 100714.937113,
        "s2.P": 102656.168413,
        "c2.P": 100666.810599,
        "s3.P": 102825.666241,
        "c3.P": 100548.149101,
        "s4.P": 101866.733778,
        "c4.P": 100364.876879,
        "s5.P": 100819.780339,
        "c5.P": 100155.327556,
        "s0x.m_dot": 0.00724152047452,
        "s1x.m_dot": 0.00443261598258,
        "p1.m_dot": 0.00280890449194,
        "x1.m_dot": 0.00280890449194,
        "s2x.m_dot": 0.000981516565898,
        "p2.m_dot": 0.00345109941668,
        "x2.m_dot": 0.00626000390862,
        "s3x.m_dot": -0.00252431448381,
        "p3.m_dot": 0.00350583104971,
        "x3.m_dot": 0.00976583495833,
        "s4x.m_dot": -0.00551278836964,
        "p4.m_dot": 0.00298847388584,
        "x4.m_dot": 0.0127543088442,
        "s5x.m_dot": -0.00752823457069,
        "p5.m_dot": 0.00201544620105,
        "x5.m_dot": 0.0147697550452,
    },
    "forward": {
        "s1.P": 101330.364687,
        "c1.P": 100516.499082,
        "s2.P": 101465.201642,
        "c2.P": 100492.606632,
        "s3.P": 101608.021536,
        "c3.P": 100432.61714,
        "s4.P": 101759.076689,
        "c4.P": 100324.143877,
        "s5.P": 101918.279835,
        "c5.P": 100150.054201,
        "s0x.m_dot": 0.0638404179046,
        "s1x.m_dot": 0.06174227438,
        "p1.m_dot": 0.00209814352461,
        "x1.m_dot": 0.00209814352461,
        "s2x.m_dot": 0.0594494190032,
        "p2.m_dot": 0.00229285537682,
        "x2.m_dot": 0.00439099890144,
        "s3x.m_dot": 0.0569301907352,
        "p3.m_dot": 0.00251922826796,
        "x3.m_dot": 0.00691022716939,
        "s4x.m_dot": 0.0541489717424,
        "p4.m_dot": 0.0027812189928,
        "x4.m_dot": 0.00969144616219,
        "s5x.m_dot": 0.0510652451788,
        "p5.m_dot": 0.00308372656363,
        "x5.m_dot": 0.0127751727258,
    },
}


#: Where the solved-root test starts, by supply; FIXED_X where absent. Since
#: #1178 the reversed network's root runs THROUGH into the sink (every supply
#: segment forward, holes p1 and p3 ingesting a little), supply chain
#: sigma_norm +5.85e-3: Bassett's regain alone carries the supply past the
#: sink's Pt. A cold compressible solve does not reach it (no_progress, 60
#: s), nor does a cold incompressible one with default settings
#: (no_progress). The incompressible solve converges only with
#: ``bc_ramp_retry`` (the boundary-condition ramp, 13 solves, 17 s, sigma_norm
#: +5.71e-3); the compressible solve from that root converges in 0.5 s
#: (+5.85e-3), giving these values.
ROOT_X = {
    "reversed": {
        "s1.P": 100050.771599,
        "c1.P": 100051.084526,
        "s2.P": 100065.228152,
        "c2.P": 100051.069095,
        "s3.P": 100048.963602,
        "c3.P": 100050.769236,
        "s4.P": 100364.130912,
        "c4.P": 100048.327361,
        "s5.P": 101385.282008,
        "c5.P": 100027.495257,
        "s0x.m_dot": 0.00983056038704,
        "s1x.m_dot": 0.009871521543,
        "p1.m_dot": -4.09611559604e-05,
        "x1.m_dot": -4.09611559604e-05,
        "s2x.m_dot": 0.00959488668213,
        "p2.m_dot": 0.000276634860873,
        "x2.m_dot": 0.000235673704913,
        "s3x.m_dot": 0.00969328085488,
        "p3.m_dot": -9.83941727485e-05,
        "x3.m_dot": 0.000137279532164,
        "s4x.m_dot": 0.00838770697918,
        "p4.m_dot": 0.0013055738757,
        "x4.m_dot": 0.00144285340786,
        "s5x.m_dot": 0.00568561466389,
        "p5.m_dot": 0.00270209231529,
        "x5.m_dot": 0.00414494572315,
    },
}


def _boundary(name: str, Pt: float) -> PressureBoundary:
    b = PressureBoundary(name)
    b.Pt, b.Tt, b.Y = Pt, 300.0, cb.mole_to_mass(cb.species.dry_air())
    return b


def _build(supply: str, regime: str) -> FlowNetwork:
    """The #1142 network: bleed-station supply chain, plate rows, gap chain."""
    net = FlowNetwork()
    net.add_node(_boundary("src", 1.03e5))
    net.add_node(_boundary("sink", 1.02e5))
    net.add_node(_boundary("exit", 1.0e5))
    bleed = cb.STATION_KAPPA_BLEED_BASSETT
    dx = XN_D * D
    area = A_SUP[supply]
    for i in range(1, N_ROWS + 1):
        net.add_node(PlenumNode(f"s{i}"))
        net.add_node(PlenumNode(f"c{i}"))
    net.add_element(
        CrossflowSegmentElement(
            "s0x", "src", "s1", length=0.5 * dx, area=area, entry_K=0.0, to_kappa=bleed,
            next_seg="s1x", regime=regime,
        )
    )  # fmt: skip
    for i in range(1, N_ROWS + 1):
        last = i == N_ROWS
        net.add_element(
            CrossflowSegmentElement(
                f"s{i}x", f"s{i}", "sink" if last else f"s{i + 1}",
                length=(0.5 if last else 1.0) * dx, area=area, from_kappa=bleed,
                prev_seg=f"s{i - 1}x", to_kappa=None if last else bleed,
                next_seg=None if last else f"s{i + 1}x", regime=regime,
            )
        )  # fmt: skip
        net.add_element(
            ImpingementPlateElement(
                f"p{i}", f"s{i}", f"c{i}", d_jet=D, xn_d=XN_D, yn_d=4.0, z_d=Z_D, span=SPAN,
                plate_thickness=D, row=i,
            )
        )  # fmt: skip
        net.add_element(
            ImpingementCrossflowElement(
                f"x{i}", f"c{i}", "exit" if last else f"c{i + 1}", length=dx,
                height=Z_D * D, span=SPAN, regime=regime,
            )
        )  # fmt: skip
        # Ten times the gap's friction: its drives of 0.3 to 8 Pa on 1e5 Pa sat
        # around the Fanno floor's 1 Pa, where a difference resolves no more
        # than the bound (x2's 1.3 Pa read 0.9 to 7e-7; review of #1673).
        net.elements[f"x{i}"].surface.f_multiplier = 10.0
    return net


def _fresh(supply: str, regime: str) -> NetworkSolver:
    s = NetworkSolver(_build(supply, regime))
    s._build_x0()
    return s


def _fixed_x(s: NetworkSolver, supply: str, points: dict | None = None) -> np.ndarray:
    point = (points or FIXED_X)[supply]
    x = []
    for name in s.unknown_names:
        if name.endswith(".Pt"):
            name = name[: -len("Pt")] + "P"
        x.append(point[name])
    return np.array(x, dtype=float)


def _residuals(s: NetworkSolver, x: np.ndarray) -> np.ndarray:
    """F at x with the kernels started cold: a function of x alone."""
    for el in s.network.elements.values():
        for key in WARM_STARTS:
            if key in vars(el):
                delattr(el, key)
    return np.asarray(s._residuals(x))


def _duct_drives(s: NetworkSolver, x: np.ndarray) -> dict[str, float]:
    """Each compressible segment's duct drive |Pt_in - Pt_out| [Pa]: the
    Fanno kernel's, between the segment's own end states (``_duct_ends``)."""
    from combaero.network._eval_context import EvalContext

    ctx = EvalContext()
    s._propagate_states(x, ctx=ctx)
    out = {}
    for eid, el in s.network.elements.items():
        if not isinstance(el, CrossflowSegmentElement) or el.regime != "compressible":
            continue
        st_in = s._get_node_state(s.network.nodes[el.from_node], x, ctx)
        st_out = s._get_node_state(s.network.nodes[el.to_node], x, ctx)
        st_in.m_dot = st_out.m_dot = float(x[s._unknown_indices[eid][0]])
        terms = el._momentum_terms(st_in, st_out, s._network_flows(el, x))
        src, dst, _, _ = el._duct_ends(st_in, st_out, terms)
        out[eid] = abs(float(src.Pt) - float(dst.Pt))
    return out


#: Near-zero holes (``_worst(near_zero_holes=True)``). A hole within a pascal
#: of its zero flow curves on that scale. At #1178's reversed root p1 and p3
#: ingest 2.2e-5 and 8.8e-5 kg/s (s1 - c1 is 0.14 Pa): p3's s3.P entry reads
#: 8.6e-2, 6.0e-4, 5.9e-6, 1.3e-7 central at 1, 0.1, 0.01, 0.001 Pa (h^2 down
#: to round-off), and p1's row reads 2.3e-7 at the helper's chosen steps:
#: such a row is held to NEAR_ZERO_HOLE_TOL.
#:
#: The old helper capped a pressure step at 1 % of its column's smallest gap,
#: which pinned c2.P at the round-off floor (1e-8 |P|, 1e-3 Pa) by a nearby
#: level; p2's (2.3e-4 kg/s, a 9.6 Pa drive) c2.P entry then read round-off
#: that depends on the platform's libm: 7.9e-8 on macOS, 2.8e-7 on Linux
#: arm64 (GCC 15) and 5.96e-7 on CI's ubuntu-26.04 x86_64, while its central
#: error falls as h^2 (1.4e-3, 1.4e-5, 1.1e-7 at 1, 0.1, 0.01 Pa). This
#: module then also differenced every row with each pressure step lifted to
#: 10x the floor and kept the smaller error (#1187). The helper's ladder
#: chooses c2.P's step per row itself (_fd_jacobian docstring): 0.05 Pa,
#: where the entry reads 6.7e-10 on macOS and on Linux arm64 (GCC 15) at one
#: x, the macOS root. The worst row other than the near-zero holes reads
#: 1.5e-8 on both; with the old rule at that x it read 2.5e-7 (macOS) and
#: 7.4e-7 (Linux), 6.7e-8 and 7.8e-8 lifted.
#:
#: A wrong analytic entry misses at every step
#: (``test_a_wrong_partial_fails_the_check``).
NEAR_ZERO_HOLE_TOL = 1e-6
NEAR_ZERO_HOLE_FLOW = 1e-4  # [kg/s]
#: Below this drive a central difference cannot check a hole's row at all: its
#: flow goes with sqrt(dP), so a step h is (h / dP)^2 / 8 off, and the drive is
#: a difference of two 1e5 Pa levels, resolved to 1.5e-11 Pa. Since #1184 p1
#: sits at 0.024 Pa on the reversed root: the difference closes in on the
#: analytic slope as h^2 (3.5e-3 at 4e-3 Pa, 1.4e-4 at 8e-4 Pa, 6.5e-6 at 2e-4
#: Pa) and then scatters by 1e-5. Its row is checked at the perturbed point.
UNRESOLVED_HOLE_DRIVE = 0.05  # [Pa]


def _net_error(J: np.ndarray, fd: np.ndarray, est: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Per entry: |J_ij - fd_ij| |x_j| over the row's largest |fd_ij x_j| (as
    ``scaled_error``), less the FD's own estimated error there (``est``, in
    the same units, nan where none), that estimate taken at most TOL, and
    never below 0. The cap is TOL because the FD helper refines an entry
    only while its estimate is above UNRESOLVED, which equals TOL: an
    estimate above it is an unresolved entry, not a wider band
    (test_the_fd_slack_is_capped_at_tol)."""
    cols = np.maximum(np.abs(x), 1e-12)[None, :]
    scale = np.maximum(np.max(np.abs(fd * cols), axis=1), 1e-300)[:, None]
    entry = np.abs((J - fd) * cols) / scale
    slack = np.minimum(np.nan_to_num(est, nan=0.0), TOL)
    return np.maximum(entry - slack, 0.0)


def _worst(s: NetworkSolver, x: np.ndarray, near_zero_holes: bool = False) -> tuple[float, str]:
    """The worst row's scaled error, and its row and step. ``near_zero_holes``:
    a hole row with |m| < NEAR_ZERO_HOLE_FLOW is held to NEAR_ZERO_HOLE_TOL
    and one below UNRESOLVED_HOLE_DRIVE left out;
    the error is then in units of TOL (error * TOL / its bound).

    Each entry's error is what exceeds the FD's own estimated error there,
    that estimate taken at most TOL. The helper stops refining an entry once
    its estimate is below UNRESOLVED, which is TOL itself: x4's c4.P on the
    reversed root read 1.09e-7 on x86 Linux with an FD estimate of 7.9e-8
    (main on arm64 Linux: x1's c2.P, 7.7e-8 with an estimate of 1.9e-7), a
    pass or a failure decided by round-off on the solve path (#1461). A wrong
    partial of 1e-6 relative still fails
    (test_the_net_check_catches_a_small_wrong_partial); the most an
    always-caught error needs is about 2 TOL."""
    _residuals(s, x)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        J = s._residuals_and_jacobian(x)[1].toarray()
    fd = fd_jacobian(s, x)
    net = _net_error(J, np.asarray(fd), np.asarray(fd.est, dtype=float), x)
    e = np.max(net, axis=1)
    kinds = s._row_kinds(x)
    if near_zero_holes:
        for i, (owner, _) in enumerate(kinds):
            eid = owner.rsplit("'", 2)[1] if "'" in owner else None
            el = s.network.elements.get(eid) if eid else None
            if isinstance(el, ImpingementPlateElement):
                m = float(x[s._unknown_indices[eid][0]])
                if abs(m) < NEAR_ZERO_HOLE_FLOW:
                    e[i] *= TOL / NEAR_ZERO_HOLE_TOL
                pt = [x[s._name_to_index[f"{n}.Pt"]] for n in (el.from_node, el.to_node)]
                if abs(pt[0] - pt[1]) < UNRESOLVED_HOLE_DRIVE:
                    e[i] = 0.0
    i = int(np.argmax(e))
    j = int(np.argmax(net[i]))
    return float(e[i]), f"{kinds[i][0]} at {fd.why(i, j)}"


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize("supply", ["reversed", "forward"])
def test_every_row_meets_fd_at_the_1157_point(supply: str, regime: str) -> None:
    """All rows at #1157's root (both regimes evaluate the compressible root:
    the check needs a point, not a root)."""
    s = _fresh(supply, regime)
    e, row = _worst(s, _fixed_x(s, supply))
    assert e <= TOL, f"{supply} {regime}: {row} scaled {e:.2e}"


def test_the_reversed_point_puts_s2x_just_above_the_floor() -> None:
    """The point exercises #1157's case: s2x's duct drive within 0.1 Pa
    above the 1 Pa floor, where the default FD step straddles the joint."""
    s = _fresh("reversed", "compressible")
    d = _duct_drives(s, _fixed_x(s, "reversed"))["s2x"]
    assert cb.FANNO_FLOW_DRIVE_FLOOR < d < cb.FANNO_FLOW_DRIVE_FLOOR + 0.1


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize("m_dot", [0.0, 1e-7, -1e-7])
@pytest.mark.parametrize("segment", ["s2x", "s3x"])
def test_every_row_meets_fd_through_a_segments_zero_flow(
    segment: str, m_dot: float, regime: str
) -> None:
    """The reversed point with s2x (forward, slow) or s3x (the first reversed
    leg) at zero flow and either side of it."""
    s = _fresh("reversed", regime)
    x = _fixed_x(s, "reversed")
    x[s.unknown_names.index(f"{segment}.m_dot")] = m_dot
    e, row = _worst(s, x)
    assert e <= TOL, f"{segment}.m_dot={m_dot:+.0e} {regime}: {row} scaled {e:.2e}"


@pytest.mark.parametrize("supply", ["reversed", "forward"])
def test_every_row_meets_fd_at_the_solved_root_and_off_it(supply: str) -> None:
    """The root a solve returns, and a perturbation of it (30 Pa on pressures,
    3 % on flows). The solve starts at ROOT_X (else FIXED_X): a cold solve's
    path depends on the wall clock (its stall handover), and on a slow machine
    it timed out and returned an unconverged iterate, where the FD check
    failed (#1177)."""
    s = _fresh(supply, "compressible")
    solver = _fresh(supply, "compressible")
    start = ROOT_X if supply in ROOT_X else FIXED_X
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = solver.solve(x0=_fixed_x(solver, supply, start))
    assert r["__converged__"], r.get("__message__")
    x0 = np.array(r["__x_solution__"], dtype=float)
    rng = np.random.default_rng(1157)
    xp = x0.copy()
    for j, name in enumerate(s.unknown_names):
        if is_pressure(name):
            xp[j] += 30.0 * rng.normal()
        else:
            xp[j] *= 1.0 + 0.03 * rng.normal()
    for tag, x in (("root", x0), ("perturbed", xp)):
        # Only the reversed supply's root has holes near zero flow; the
        # forward one passes the plain check.
        e, row = _worst(s, x, near_zero_holes=supply == "reversed")
        assert e <= TOL, f"{supply} {tag}: {row} scaled {e:.2e}"


#: Wrong partials the check must catch (falsification), by element type:
#: (row's element, column, factor on that entry; 0 drops it). s2x's s3.P is
#: #1157's floor-adjacent entry, p2's c2.P #1187's platform-sensitive one.
WRONG_PARTIALS = [
    ("s2x", "s3.P", 1.01),
    ("p2", "c2.P", 1.01),
    ("x3", "c4.P", 0.0),
]


def test_a_wrong_partial_fails_the_check() -> None:
    """At the reversed point, each wrong entry reads above TOL on its own row,
    and the right Jacobian passes: the helper's per-row steps do not hide an
    error. One FD serves every injection (it reads F only)."""
    s = _fresh("reversed", "compressible")
    x = _fixed_x(s, "reversed")
    _residuals(s, x)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        J = s._residuals_and_jacobian(x)[1].toarray()
    fd = fd_jacobian(s, x)
    e, row = _worst(s, x)  # net of the difference's own error
    assert e <= TOL, row
    owners = [owner for owner, _ in s._row_kinds(x)]
    for eid, col, factor in WRONG_PARTIALS:
        i = next(k for k, o in enumerate(owners) if o.endswith(f"'{eid}'"))
        j = s.unknown_names.index(col)
        assert J[i, j] != 0.0, (eid, col)
        wrong = J.copy()
        wrong[i, j] *= factor
        e = scaled_error(wrong, fd, x)
        assert e[i] > 100.0 * TOL, f"{eid} {col} x{factor}: {e[i]:.2e} at {fd.why(i, j)}"


def test_the_net_check_catches_a_small_wrong_partial() -> None:
    """``_worst``'s check net of the FD's own error (#1461) at the reversed
    point: x4's c4.P off by 1e-6 relative reads 9.1e-7 (FD estimate 3.6e-8),
    nine times TOL; the right Jacobian passes."""
    s = _fresh("reversed", "compressible")
    x = _fixed_x(s, "reversed")
    _residuals(s, x)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        J = s._residuals_and_jacobian(x)[1].toarray()
    fd = fd_jacobian(s, x)
    est = np.asarray(fd.est, dtype=float)
    assert float(np.max(_net_error(J, np.asarray(fd), est, x))) <= TOL
    owners = [owner for owner, _ in s._row_kinds(x)]
    i = next(k for k, o in enumerate(owners) if o.endswith("'x4'"))
    j = s.unknown_names.index("c4.P")
    for factor in (1.0 + 1e-6, 1.0 - 1e-6):
        wrong = J.copy()
        wrong[i, j] *= factor
        assert float(np.max(_net_error(wrong, np.asarray(fd), est, x)[i])) > 5.0 * TOL, factor


def test_the_fd_slack_is_capped_at_tol() -> None:
    """An entry whose FD estimate is 5 TOL (unresolved) and whose J is 2.5
    TOL off: capped at TOL the slack leaves 1.5 TOL, a failure; uncapped,
    or capped at 2.5 TOL or more, it would pass."""
    J = np.array([[1.0 + 2.5 * TOL, 1.0]])
    fd = np.array([[1.0, 1.0]])
    x = np.array([1.0, 1.0])
    est = np.array([[5.0 * TOL, np.nan]])
    net = _net_error(J, fd, est, x)
    assert net[0, 0] == pytest.approx(1.5 * TOL, rel=1e-6)
    assert net[0, 1] == 0.0
