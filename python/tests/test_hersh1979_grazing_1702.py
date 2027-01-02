"""The resistance that flow past a hole gives it, scored on NASA CR-3177 (#1702)."""

from __future__ import annotations

import sys
from collections import Counter
from pathlib import Path
from statistics import median

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import combaero as cb  # noqa: E402
from validation.acoustics import hersh1979_grazing as h  # noqa: E402


def test_the_tables_are_complete() -> None:
    rows = h._rows("grazing_flow.csv")
    assert Counter(r["trust"] for r in rows) == {"sure": 1796, "misfit": 41, "blank": 13, "cut": 10}
    known = h.resonators()
    assert Counter(s for s, _ in known) == {"single": 15, "group": 20, "thick": 6}
    assert set(h.points()) == set(known)
    assert ("single", 14) not in known  # its page is not in the scan


@pytest.mark.parametrize(
    ("series", "n", "ours", "mid", "flat", "flat_mid"),
    [
        ("single", 15, 13, 1.04, 3, 1.34),
        ("group", 20, 18, 1.16, 3, 1.63),
        ("thick", 6, 6, 1.03, 3, 1.34),
    ],
)
def test_the_scores_quoted(
    series: str, n: int, ours: int, mid: float, flat: int, flat_mid: float
) -> None:
    """Fidelity: combaero has the authors' own fit to these data. M / 2, which it had,
    leaves out the boundary layer and is too high (cross-source)."""
    for law, good, middle in (
        (h.combaero_resistance, ours, mid),
        (h.no_layer_resistance, flat, flat_mid),
    ):
        now = h.scores(series, law)
        assert len(now) == n
        assert h.within(now) == good
        assert median(s.ratio for s in now) == pytest.approx(middle, abs=0.01)


def test_eq_54() -> None:
    """Per hole, as printed, and over the open area of a wall."""
    g = cb.grazing_resistance_hersh1979(0.2, 7.62e-3, 1.78e-3)
    assert pytest.approx(0.2 / (1.87 + 0.17 * 7.62 / 1.78), rel=1e-14) == g.R
    assert g.delta_over_d == pytest.approx(7.62 / 1.78, rel=1e-14)
    args = (500.0, 0.0, 0.2 * 340.0, 1.78e-3, 1e-3, 0.08, 0.7, 1.2, 340.0)
    Z = cb.orifice_impedance_with_flow(*args, 7.62e-3)
    assert Z.real == pytest.approx(g.R / 0.08, rel=1e-14)


def test_flow_past_a_hole_needs_its_boundary_layer() -> None:
    args = (500.0, 2.0, 10.0, 1e-3, 1e-3, 0.05, 0.7, 1.2, 340.0)
    for given in ((), (-1e-3,), (float("nan"),)):
        with pytest.raises(ValueError, match="boundary layer"):
            cb.orifice_impedance_with_flow(*args, *given)
    still = (*args[:2], 0.0, *args[3:])
    assert cb.orifice_impedance_with_flow(*still).real > 0.0  # of the flow through it
    flow = cb.LinerFlowState()
    assert flow.u_bias == flow.u_grazing == 0.0
    assert np.isnan(flow.boundary_layer)


@pytest.mark.parametrize("at", ["face", "septum"])
def test_a_liner_passes_its_boundary_layer_on(at: str) -> None:
    """Each face its own."""
    medium, orifice = cb.AcousticMedium(), cb.LinerOrificeGeometry()
    medium.rho, medium.c = 1.2, 340.0
    orifice.d_orifice = orifice.l_orifice = 2e-3
    orifice.porosity, orifice.Cd = 0.05, 0.7

    def Z(delta: float) -> complex:
        flows = {"face": cb.LinerFlowState(), "septum": cb.LinerFlowState()}
        flows[at].u_grazing, flows[at].boundary_layer = 50.0, delta
        return cb.liner_2dof_serial_impedance_norm(
            500.0, orifice, orifice, 0.02, 0.03, flows["face"], flows["septum"], medium
        )

    assert abs(Z(1e-2) - Z(2e-3)) > 1e-3
    with pytest.raises(ValueError, match="boundary layer"):
        Z(float("nan"))


def test_what_lies_outside_the_data_is_told() -> None:
    """The holes and speeds of the tables."""
    d = [q.d for q in h.resonators().values()]
    u = [p.u for ps in h.points().values() for p in ps]
    g = cb.grazing_resistance_hersh1979
    for size in (min(d), max(d)):
        assert not g(0.1, h.DELTA, size).delta_over_d_extrapolated
    assert g(0.1, h.DELTA, 0.98 * min(d)).delta_over_d_extrapolated
    assert g(0.1, h.DELTA, 1.02 * max(d)).delta_over_d_extrapolated
    M = max(u) / cb.speed_of_sound(293.0, cb.species.dry_air())
    assert not g(0.98 * M, h.DELTA, 2e-3).mach_extrapolated
    assert g(1.05 * M, h.DELTA, 2e-3).mach_extrapolated
