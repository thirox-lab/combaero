"""An impingement array with an initial crossflow, against the authors' own
flow data: Florschuetz, Metzger and Su (1982), NASA CR-3630, Table D.1 (#467).

42 tests: 11 inline geometries (xn/d 5, 10; yn/d 4, 8; z/d 1, 2, 3), each at
initial-to-jet flow ratios mc/mj of 0 to about 1, ten rows each. Per row the
table gives P/P0 (channel static over jet plenum), Gj/Gj_mean and Gc/Gj. The
jet flows are the authors' own, inferred from the measured P with a constant
plate Cd (their Eq. 4.1): that is the quantity this network computes, so the
comparison is like for like. Fidelity: the source's own data
(docs/VALIDATION_POLICY.md).

The rig is reproduced as built: jet plenum at the measured P0 and T0; the
total jet flow from Re_j; the initial crossflow a fixed flow delivered along
the gap's upstream end (CR-3630 ran it 16 to 95 hydraulic diameters before
the array, so it arrives with its momentum, which the lead-in carries); the
plate's own mean Cd from Table 3.1; channel width 18.29 cm (18 holes at
yn/d 4, d 0.254 cm).

What the network leaves out, and where it shows: the authors' own analysis
says the discharge coefficient falls with crossflow and wall shear matters
at z/d = 1 with large crossflow, and that no adequate friction model exists
for these flows. Those cases are reported, with a looser bound, not dropped.
"""

from __future__ import annotations

import csv
import math
import statistics
from collections import defaultdict
from functools import cache

import pytest
from _station_balance import moving_density

import combaero as cb
from combaero.network import (
    CrossflowSegmentElement,
    FlowNetwork,
    HoleCd,
    ImpingementArray,
    MassFlowBoundary,
    NetworkSolver,
    PressureBoundary,
)
from validation.cooling.schema import DATA_ROOT

TABLE = DATA_ROOT / "florschuetz_metzger_su1982" / "table_d1_flow.csv"
N_ROWS = 10
SPAN = 0.1829  # channel width [m]: 18 holes at yn/d 4, d 0.254 cm
# Table 3.1: hole diameter by streamwise pitch, mean plate Cd by (xn/d, yn/d).
D_JET = {5: 0.00254, 10: 0.00127}
PLATE_CD = {(5, 4): 0.85, (5, 8): 0.80, (10, 4): 0.76, (10, 8): 0.76}
Y_AIR = cb.mole_to_mass(cb.species.dry_air())
X_AIR = cb.species.dry_air()

# Over 20 s on one worker: runs in CI's parallel slow job.
pytestmark = pytest.mark.slow

Key = tuple[int, int, int, float]

# Tests the network does not solve from a cold start, each with its reason
# (a strict xfail below). None since #802: B(5,4,1) at mc/mj 0.99 stalled on a
# false Fanno choke at its exit segment, a station's static P fed to the
# kernel as P0 (99.7% of that choke; 81% of the true one). It now solves cold.
# Its stagnant rows 1-4 (data Gj/Gj_mean 0.00-0.16) came out with
# alternating signs under a constant Cd (#799); under the holes' crossflow
# Cd (#800) they are monotone, as the data are.
STALLED: dict[Key, str] = {}


@cache
def _table() -> dict[Key, list[dict[str, float]]]:
    out: dict[Key, list[dict[str, float]]] = defaultdict(list)
    with TABLE.open() as fh:
        for r in csv.DictReader(fh):
            key = (int(r["xn_d"]), int(r["yn_d"]), int(r["z_d"]), float(r["mc_mj"]))
            out[key].append({k: (float(v) if v else math.nan) for k, v in r.items()})
    return dict(out)


def _solved() -> list[Key]:
    """Every test but the STALLED ones, in table order."""
    return [k for k in sorted(_table()) if k not in STALLED]


@cache
def _solve(
    key: Key, with_bypass: bool = True, law: str | None = None, friction: float = 1.0
) -> tuple[list[float], list[float], list[float]]:
    """Per row (Gj/Gj_mean, Gc/Gj, P/P0). ``with_bypass=False`` drops the
    initial crossflow, keeping the jets: the falsification. ``law``: the
    holes' crossflow Cd (default: the shipped one). ``friction``: the
    channel's f_multiplier."""
    xn, yn, z, mc = key
    rows = _table()[key]
    d = D_JET[xn]
    T0, P0, Re_j = rows[0]["T0_K"], rows[0]["P0_kPa"] * 1.0e3, rows[0]["Re_j"]
    mu = cb.complete_state(T0, P0, X_AIR).transport.mu
    n_holes = round(SPAN / (yn * d))
    m_j = Re_j * mu * N_ROWS * n_holes * math.pi * d / 4.0
    m_c = mc * m_j if with_bypass else 0.0

    net = FlowNetwork()
    supply = PressureBoundary("supply")
    supply.Pt, supply.Tt, supply.Y = P0, T0, Y_AIR
    net.add_node(supply)
    net.add_node(MassFlowBoundary("exit", m_dot=m_j + m_c, Tt=T0, Y=Y_AIR))
    arr = ImpingementArray(
        "a",
        n_rows=N_ROWS,
        d_jet=d,
        xn_d=xn,
        yn_d=yn,
        z_d=z,
        span=SPAN,
        plate_thickness=d,  # Table 3.1: b = d
        hole_cd=HoleCd(Cd=PLATE_CD[(xn, yn)], **({} if law is None else {"exit_crossflow": law})),
    )
    bypass = None
    if m_c > 0.0:
        # The metered initial crossflow, straight into the lead-in. The rig's
        # 24 cm development run only sets the feed pressure, which floats
        # here: at a fixed bypass flow it cannot move the split (see
        # test_impingement_bypass.py::test_the_feed_node_does_not_matter).
        net.add_node(MassFlowBoundary("feed", m_dot=m_c, Tt=T0, Y=Y_AIR))
        bypass = "feed"
    arr.add_to(net, "supply", "exit", bypass=bypass)
    for e in net.elements.values():
        if isinstance(e, CrossflowSegmentElement):
            e.surface.f_multiplier = friction
    # The default start is warm for impingement networks (#706).
    res = NetworkSolver(net).solve()
    assert res["__success__"], f"{key}: {res.get('__message__')}"
    diag = res["__element_diag__"]
    m = [diag[arr.plate_id(i)]["m_dot"] for i in range(1, N_ROWS + 1)]
    mean = sum(m) / N_ROWS
    return (
        [x / mean for x in m],
        [diag[arr.plate_id(i)]["Gc_Gj"] for i in range(1, N_ROWS + 1)],
        [res[f"{arr.node_id(i)}.P"] / P0 for i in range(1, N_ROWS + 1)],
    )


def _gj_err(key: Key, with_bypass: bool = True) -> float:
    """Worst row's |Gj/Gj_mean - measured| for one test."""
    gj, _, _ = _solve(key, with_bypass)
    return max(abs(g - r["Gj_Gjbar"]) for g, r in zip(gj, _table()[key], strict=True))


def _closed_form(xn: int, yn: int, z: int, mc: float) -> list[float]:
    """The authors' own model, CR-3630 Eq. 4.10 (constant Cd, no friction)."""
    B = N_ROWS * math.sqrt(2.0) * PLATE_CD[(xn, yn)] * (math.pi / 4.0) / (yn * z)
    return [
        B * ((1 + mc) * math.cosh(B * x) - mc * math.cosh(B * (1 - x))) / math.sinh(B)
        for x in ((i + 0.5) / N_ROWS for i in range(N_ROWS))
    ]


def test_the_transcription_closes_on_itself() -> None:
    """Table D.1 is parsed from the report's text layer. Two of its own
    identities catch a misread digit: the jet flows average to 1, and each
    Gc/Gj follows from the initial crossflow and the jets upstream of it,

        Gc_i/Gj_i = (pi/4)/((yn/d)(z/d)) (N (mc/mj)/MC + sum_{k<i} g_k) / g_i

    MC is the table's mass closure (inferred jet flows over the metered
    total, 0.91 to 1.02): the authors' Gc counts the metered initial
    crossflow against the inferred jets. Without it B(5,8,1) at mc/mj 0.52,
    MC 0.91, misses by 11% -- the printed 1.18, confirmed on the page."""
    table = _table()
    assert len(table) == 42
    for (xn, yn, z, mc), rows in table.items():
        g = [r["Gj_Gjbar"] for r in rows]
        assert len(g) == N_ROWS
        assert sum(g) / N_ROWS == pytest.approx(1.0, abs=0.003), (xn, yn, z, mc)
        closure = rows[0]["mass_closure"]
        for i, r in enumerate(rows):
            # 0.30: below that the printed two decimals dominate the ratio;
            # a few rows have Gj 0.0-0.02, where nothing can be checked.
            if r["Gc_Gj"] < 0.30 or g[i] < 0.10:
                continue
            want = (math.pi / 4) / (yn * z) * (N_ROWS * mc / closure + sum(g[:i])) / g[i]
            # Measured worst 4.4%, two-decimal rounding.
            assert r["Gc_Gj"] == pytest.approx(want, rel=0.06), (xn, yn, z, mc, i + 1)


@pytest.mark.parametrize(
    "key",
    [
        pytest.param(k, marks=pytest.mark.xfail(reason=STALLED[k], strict=True))
        if k in STALLED
        else k
        for k in sorted(_table())
    ],
    ids=str,
)
def test_each_test_solves(key: Key) -> None:
    """Every Table D.1 test reaches a root; the STALLED ones are expected not
    to, strictly, so a solve there is looked at rather than scored."""
    _solve(key)


def test_the_flow_distribution_matches_the_authors_data() -> None:
    """Row-by-row Gj/Gj_mean over all 42 tests (STALLED aside: none).

    Measured 2026-12-28 (#1650, every density at its own static pressure),
    worst row per test: z/d >= 2 median 0.015, max 0.081; z/d = 1 up to 0.568
    (B(5,4,1) mc/mj 0.99, row 10: its P/P0 is 0.735 against 0.76 measured).
    P/P0 mean absolute error 0.0059, worst 0.035.

    The gap's friction is its own since #1671 (0.020, 0.069, 0.441, 0.0066 and
    0.073 with a tenth to a quarter of it, that of the round duct of the same
    area). The
    measured pressures agree better, by half in the worst row, best at 0.7 to 1
    of it, over the 14 tests at z/d 1: RMS better in 9, worse in 5, the four of
    B(5,4,1) among them. At z/d 2 and 3 it changes little (largest 0.029 to
    0.035). The inferred jet flows are worse at z/d 1, mean 0.052 to 0.068, and
    better in the median above it. Some first rows run back (test below).

    NOT strictly like for like: the authors reduced Table D.1's Gj/Gj_mean
    with their own Table 4.1 Cd(Gc/Gj) above each plate's break point
    (CR-3630 Sec. 4; the extraction record), the network uses CR-2681's
    generic law. The measured quantity is P/P0. ``cd_crossflow=
    'florschuetz_metzger_su_1982'`` is the authors' law.

    History: #800 to #1650 (the crossflow Cd, Rogers & Hersh 1976 by
    default) z/d >= 2 median 0.021, max 0.085, z/d = 1 up to 0.231, P/P0
    0.0073, worst 0.107: both flows of a station at its node's density.
    #802 (constant Cd) z/d >= 2 max 0.111 (B(5,4,2) mc/mj 1.01,
    row 10), z/d = 1 up to 0.269 (B(5,4,1) mc/mj 0.99, row 4: the stagnant
    rows alternating in sign, #799), P/P0 0.0075. Before #782 (kernels fed
    T0): median 0.021, max 0.100.
    """
    wide, narrow, p_err = [], [], []
    for key in _solved():
        rows = _table()[key]
        err = _gj_err(key)
        (narrow if key[2] == 1 else wide).append(err)
        _, _, p = _solve(key)
        p_err += [abs(a - r["P_P0"]) for a, r in zip(p, rows, strict=True)]
    print(
        f"\nGj/Gj_mean worst row: z/d>=2 median {statistics.median(wide):.3f} max {max(wide):.3f};"
        f" z/d=1 max {max(narrow):.3f}; P/P0 mean |err| {statistics.mean(p_err):.4f}"
    )
    assert len(wide) + len(narrow) == 42
    assert statistics.median(wide) < 0.03
    # From the measurement band, not from the score: CR-3630 Appendix B
    # (Section 4.4.1) puts Gj/Gj_mean at about +/-2%. The worst z/d >= 2 row
    # is B(5,4,2) mc/mj 1.01 row 10, measured Gj/Gj_mean 1.98, where the
    # network missed by 0.100 with the kernels fed T0 and a constant Cd
    # (the authors' Table 4.1 has CD falling with Gc/Gj; 0.085 under the
    # crossflow Cd, #800). A change smaller than that row's band,
    # 0.02 * 1.98 = 0.04, cannot be told from the data: the guard is
    # 0.100 + 0.04.
    assert max(wide) < 0.14
    # The same band on B(5,4,1)'s row 10, measured 3.19: 0.568 + 0.064.
    assert max(narrow) < 0.64
    # Main before #1650: 0.0073 and 0.107.
    assert statistics.mean(p_err) < 0.0065
    assert max(p_err) < 0.05


def test_the_distribution_under_the_authors_own_hole_law() -> None:
    """Like for like: Table D.1's Gj was reduced with the authors' Table 4.1
    Cd(Gc/Gj), here in the network too (the plates it covers). P/P0 is
    measured. With the gap's own friction (#1671): P/P0 mean 0.0060, worst
    0.033; Gj/Gj_mean mean 0.032, worst row 0.397. With a tenth of it 0.0059,
    0.059, 0.039 and 0.281; before #1650 0.0072, 0.092, 0.047 and 0.350."""
    p_err: list[float] = []
    gj_err: list[float] = []
    for key in _solved():
        if key[1] == 8 and key[2] > 1 or key[0] == 10 and key[2] > 1:
            continue  # not a plate of Table 4.1
        gj, _, p = _solve(key, law="florschuetz_metzger_su_1982")
        rows = _table()[key]
        p_err += [abs(a - r["P_P0"]) for a, r in zip(p, rows, strict=True)]
        gj_err += [abs(a - r["Gj_Gjbar"]) for a, r in zip(gj, rows, strict=True)]
    print(
        f"\nauthors' law, {len(p_err) // N_ROWS} tests: P/P0 mean {statistics.mean(p_err):.4f} max"
        f" {max(p_err):.3f}; Gj/Gj_mean mean {statistics.mean(gj_err):.4f} max {max(gj_err):.3f}"
    )
    assert statistics.mean(p_err) < 0.0065 and max(p_err) < 0.045
    assert statistics.mean(gj_err) < 0.036 and max(gj_err) < 0.46


def test_row_ones_crossflow_is_the_bypass() -> None:
    """Gc/Gj at row 1 is the initial crossflow alone: where it is large the
    table pins the hand-off directly. Rows with z/d >= 2 and measured Gc/Gj
    above 0.3; measured worst 2026-12-30: 8%, which includes the table's own
    mass closure (down to 0.91) between the metered bypass and the jets.

    AND ONE MISS, 31 %: B(5,4,2) at mc/mj 1.01, 6.22 against 4.73, 6 % before
    the gap had its own friction (#1671). That row is starved, 0.16 of the mean
    jet against 0.21, its P/P0 0.996 against a printed 0.99."""
    errs, missed = [], {}
    for key, rows in _table().items():
        if key[2] == 1 or key[3] == 0.0 or rows[0]["Gc_Gj"] < 0.3:
            continue
        _, gc, _ = _solve(key)
        err = gc[0] / rows[0]["Gc_Gj"] - 1.0
        errs.append(abs(err))
        if abs(err) >= 0.15:
            missed[key] = err
    print(f"\nrow-1 Gc/Gj: n {len(errs)}, worst {max(errs):.1%}, missed {missed}")
    assert len(errs) >= 8
    assert missed == {(5, 4, 2, 1.01): pytest.approx(0.315, abs=0.04)}


def test_rows_that_run_back_are_within_the_prints_resolution() -> None:
    """With the gap's own friction (#1671) the first rows of three of the 42
    tests run back, where the authors, who inferred the flows from the
    pressures, have 0 to 16 % of the mean jet forwards. One row of one test did
    before. The gap's pressure there is up to 0.4 % above the plenum's; the
    table prints P/P0 to +/-0.005 and 1.00 in these rows, so it does not decide."""
    back = {}
    for key, rows in _table().items():
        gj, _, p = _solve(key)
        n = [i for i, g in enumerate(gj) if g < 0.0]
        if n:
            back[key] = len(n)
            assert n == list(range(len(n)))  # the first ones
            assert all(abs(p[i] - rows[i]["P_P0"]) < 0.005 for i in n), key
    assert back == {(5, 4, 1, 0.51): 2, (5, 4, 1, 0.99): 4, (10, 4, 1, 0.49): 2}


def _compressible_model(key: Key) -> tuple[list[float], list[float]]:
    """The authors' model (CR-3630 Eqs. 4.1 to 4.9) with real densities, per
    row (Gj/Gj_mean, P/P0), marched apart from the network: isentropic jets of
    one Cd from P0 to the channel's static, and P + G^2/rho one constant along
    a channel without friction. A row's static is the one at the mean of the
    momentum fluxes on its two sides. Their closed form, Eq. 4.10, has one
    density for everything."""
    xn, yn, z, mc = key
    row, d = _table()[key][0], D_JET[xn]
    T0, P0 = row["T0_K"], row["P0_kPa"] * 1.0e3
    thermo = cb.complete_state(T0, P0, X_AIR)
    g, rho0 = thermo.thermo.gamma, cb.density(T0, P0, X_AIR)
    n_holes = round(SPAN / (yn * d))
    A = SPAN * z * d
    CdA = PLATE_CD[(xn, yn)] * n_holes * math.pi * d * d / 4.0
    m_jets = row["Re_j"] * thermo.transport.mu * N_ROWS * n_holes * math.pi * d / 4.0

    def jet(p: float) -> float:
        head = 2.0 * g / (g - 1.0) * P0 * rho0 * (1.0 - p ** ((g - 1.0) / g))
        return CdA * p ** (1.0 / g) * math.sqrt(max(head, 0.0))

    def march(K: float) -> tuple[list[float], list[float]]:
        m, jets, statics = mc * m_jets, [], []
        for _ in range(N_ROWS):
            lo, hi = 0.35 * P0, P0
            for _ in range(60):
                P = 0.5 * (lo + hi)
                G = math.sqrt(0.5 * (m * m + (m + jet(P / P0)) ** 2)) / A
                if P + G * G / moving_density(P, T0, G, X_AIR) > K:
                    hi = P
                else:
                    lo = P
            jets.append(jet(P / P0))
            statics.append(P / P0)
            m += jets[-1]
        return jets, statics

    lo, hi = 0.6 * P0, 1.3 * P0
    for _ in range(50):
        K = 0.5 * (lo + hi)
        if sum(march(K)[0]) > m_jets:
            lo = K
        else:
            hi = K
    jets, statics = march(K)
    return [j * N_ROWS / sum(jets) for j in jets], statics


def test_the_network_discretises_the_authors_model() -> None:
    """MODEL VS MODEL, not fidelity: with the authors' assumptions (one Cd, no
    wall friction) the network is their momentum balance with real densities,
    solved apart from it. At xn/d 5, z/d 2 and 3 at every bypass, and z/d 1
    while no jet stagnates (up to 0.2 of the jets' flow).

    A friction of 0.7 %, not none, and the worst row is 6.5e-4 off, that
    friction's own share: it goes with it.
    With both flows of a station at its node's density (before #1650) it was
    0.081, at B(5,4,1) mc/mj 0.2, and 0.074 at that test; no refinement of the
    chain reduces that.

    Until #1650 this compared with the incompressible Eq. 4.10, within the
    jets' own compressibility: the channel's was in neither."""
    worst, n = 0.0, 0
    for key in _solved():
        if key[0] != 5 or key[2] == 1 and key[3] > 0.2:
            continue
        gj, _, p = _solve(key, law="none", friction=0.007)
        want_gj, want_p = _compressible_model(key)
        err = max(abs(a - b) for a, b in zip(gj, want_gj, strict=True))
        worst, n = max(worst, err), n + 1
        assert err < 1.0e-3, (key, err)
        assert max(abs(a - b) for a, b in zip(p, want_p, strict=True)) < 1.0e-4, key
    assert n == 20
    print(f"\nnetwork vs the authors' model at real densities, {n} tests: worst row {worst:.1e}")


def test_eq_4_10_is_the_low_mach_limit_of_the_reference() -> None:
    """The march against the authors' closed form: 0.0017 on the slowest test,
    0.017 on the fastest of z/d >= 2 (B(5,4,2), mc/mj 1.01)."""
    gaps = {
        key: max(
            abs(a - b) for a, b in zip(_compressible_model(key)[0], _closed_form(*key), strict=True)
        )
        for key in _solved()
        if key[0] == 5 and key[2] > 1
    }
    assert min(gaps.values()) < 0.002
    assert max(gaps.values()) < 0.02


def test_dropping_the_bypass_scores_worse() -> None:
    """Falsify the metric: the same jets with no initial crossflow must miss
    the tests that had one. Every z/d >= 2 test at mc/mj near 1."""
    for key in _table():
        if key[2] == 1 or key[3] < 0.95:
            continue
        assert _gj_err(key, with_bypass=False) > 2.0 * _gj_err(key), key
