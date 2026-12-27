"""An impingement row whose crossflow outweighs its jets, against the rows of
NASA CR-3936 Appendix A and CR-3630 Table D.2 (#1624).

CROSS-SOURCE: accuracy, not fidelity (docs/VALIDATION_POLICY.md). The jets are
Florschuetz et al. (1981), measured to Gc/Gj 0.8, the channel Gnielinski's
smooth duct; neither saw these rows, and the blend adds one exponent. Each row
is evaluated at its own printed Re_j and Gc/Gj, D.2's taken from the D.1 test
of the same geometry and nearest mc/mj (that report's extraction record). The
rig solved as a network is test_impingement_d2_validation.py.
"""

from __future__ import annotations

import csv
from collections import defaultdict
from functools import cache

import numpy as np
import pytest

import combaero as cb
from validation.cooling.schema import DATA_ROOT

_SETS = {"I": cb.florschuetz_1981_inline(), "S": cb.florschuetz_1981_staggered()}
_D, _N, _MU, _K, _PR = 0.00254, 18.0, 1.85e-5, 0.026, 0.71

Row = tuple[tuple[int, int, int], str, float, float, float]  # geometry, pattern, Re_j, Gc/Gj, Nu


def _table(name: str) -> list[dict[str, str]]:
    with open(DATA_ROOT / name, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def _geom(r: dict[str, str]) -> tuple[int, int, int]:
    return int(r["xn_d"]), int(r["yn_d"]), int(r["z_d"])


@cache
def _cr3936() -> tuple[Row, ...]:
    return tuple(
        (_geom(r), r["pattern"], 1e3 * float(r["Re_j_k"]), float(r["Gc_Gj"]), float(r["Nu_r"]))
        for r in _table("florschuetz_su1985/appendix_a_row.csv")
        if r["Nu_r"] and r["Re_j_k"] and r["Gc_Gj"]
    )


@cache
def _cr3630() -> tuple[Row, ...]:
    flows: dict[tuple, dict[float, tuple[float, float]]] = defaultdict(dict)
    for r in _table("florschuetz_metzger_su1982/table_d1_flow.csv"):
        if r["Gj_Gjbar"] and r["Gc_Gj"]:
            flows[(*_geom(r), float(r["mc_mj"]))][round(float(r["x_L"]), 2)] = (
                float(r["Gj_Gjbar"]),
                float(r["Gc_Gj"]),
            )
    out: list[Row] = []
    for r in _table("florschuetz_metzger_su1982/table_d2_heat_transfer.csv"):
        g, mc_mj, x = _geom(r), float(r["mc_mj"]), round(float(r["x_L"]), 2)
        near = [k for k in flows if k[:3] == g and abs(k[3] - mc_mj) <= 0.05]
        if r["pattern"] != "I" or not r["Nu"] or not 0.0 < x < 1.0 or not near:
            continue
        flow = flows[min(near, key=lambda k: abs(k[3] - mc_mj))].get(x)
        if flow is not None and flow[0] > 0.0:
            Re_j = 1e3 * float(r["Re_mean_k"]) * flow[0]
            out.append((g, "I", Re_j, flow[1], float(r["Nu"])))
    return tuple(out)


def _row(q: Row, m_jet: float | None = None) -> object:
    (xn, yn, z), pattern, Re_j, G, _ = q
    m_j = Re_j * np.pi * _D * _MU * _N / 4.0
    m_c = G * m_j / cb.jet_row_gc_gj_per_flow_ratio(yn, z)
    g = cb.JetRowGeometry(_D, xn, yn, z, _N)
    return cb.jet_row_heat_transfer(
        _SETS[pattern], g, m_j if m_jet is None else m_jet, m_c, _MU, _K, _PR
    )


def _rms(e: list[float]) -> float:
    return float(np.sqrt(np.mean(np.square(e))))


@pytest.mark.parametrize(
    ("rows", "lo", "hi", "n", "bias", "rms"),
    [
        # Measured 2026-12-27: median ratio and RMS error; the jets alone gave
        # 0.70, 32 % / 0.43, 60 % and 0.87, 20 % / 0.54, 50 %, then below zero.
        (_cr3936, 1.2, 2.0, 12, 0.08, 0.08),
        (_cr3936, 2.0, 6.0, 10, 0.05, 0.12),
        (_cr3630, 1.2, 2.0, 15, 0.12, 0.16),
        (_cr3630, 2.0, 6.0, 12, 0.18, 0.17),
        (_cr3630, 6.0, 200.0, 6, 0.20, 0.22),
        # Where the correlation was measured the jets decide, as before.
        (_cr3936, 0.0, 0.5, 212, 0.17, 0.25),
        (_cr3630, 0.0, 0.5, 192, 0.05, 0.20),
    ],
)
def test_nu_per_row(rows: object, lo: float, hi: float, n: int, bias: float, rms: float) -> None:
    q = [r for r in rows() if lo <= r[3] < hi]
    ratio = [_row(r).Nu / r[4] for r in q]
    assert len(q) == n
    assert abs(np.median(ratio) - 1.0) < bias
    assert _rms([v - 1.0 for v in ratio]) < rms


def test_the_blend_exponent_sits_on_its_plateau() -> None:
    """RMS at Gc/Gj >= 0.5 over the exponent, the shipped one against a scan
    done here from the two parts."""

    def score(p: float | None) -> tuple[float, float]:
        out = []
        for rows in (_cr3936(), _cr3630()):
            e = []
            for q in rows:
                if q[3] < 0.5:
                    continue
                if p is None:
                    nu = _row(q).Nu
                else:
                    (xn, yn, z), pattern, Re_j, G, _ = q
                    jet = cb.jet_array_impingement_nu(_SETS[pattern], Re_j, G, _PR, xn, yn, z)
                    channel = _row(q, m_jet=0.0).Nu
                    nu = (max(jet.Nu, 0.0) ** p + channel**p) ** (1.0 / p)
                e.append(nu / q[4] - 1.0)
            out.append(_rms(e))
        return out[0], out[1]

    shipped = score(None)
    best = [min(score(p)[i] for p in (3.0, 4.0, 5.0, 6.0)) for i in (0, 1)]
    assert all(s < b + 0.02 for s, b in zip(shipped, best, strict=True)), (shipped, best)
    # Off it: 2 adds the channel to jets that do not need it.
    assert score(2.0)[1] > shipped[1] + 0.05
    assert score(1.5)[0] > shipped[0] + 0.04
