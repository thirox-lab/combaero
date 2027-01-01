"""The Mach numbers a stationed crossflow segment reports at its ends (#1699)."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import pytest

import combaero as cb

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_taper_friction_1678 import _A, _net, _solve  # noqa: E402

_X = cb.species.dry_air()


@pytest.mark.parametrize("surface", ["smooth", "ribs", "pins"])
@pytest.mark.parametrize("ratio", [0.5, 1.0, 1.7])
@pytest.mark.parametrize("PR", [1.05, 1.6, 1.9, 4.0])
def test_the_ends_are_the_ducts_own(PR: float, ratio: float, surface: str) -> None:
    """In the mean section, and with still gas at a boundary taken at its total
    temperature, they came out up to 1.9: here they are those the duct has."""
    r = _solve(_net(ratio, 20.0, PR, surface=surface, n=3))[1]
    for i in range(3):
        d = {k: r[f"d{i}.{k}"] for k in ("mach_in", "mach_out", "M_in_duct", "M_exit_duct")}
        assert max(d.values()) < 1.0 + 1e-9
        assert d["mach_in"] == pytest.approx(d["M_in_duct"], rel=2e-3)
        assert d["mach_out"] == pytest.approx(d["M_exit_duct"], rel=2e-3)
        area = _A * (1.0 + (ratio - 1.0) * i / 3)
        assert r[f"d{i}.velocity"] == pytest.approx(
            r[f"d{i}.m_dot"] / (r[f"d{i}.rho_ref"] * area), rel=1e-9
        )
        assert r[f"d{i}.velocity"] == pytest.approx(d["mach_in"] * r[f"d{i}.a_ref"], rel=1e-9)


def test_an_incompressible_taper_reads_each_end_in_its_own_section() -> None:
    r = _solve(_net(0.5, 10.0, 1.002, n=2, regime="incompressible"))[1]
    m, rho = r["d1.m_dot"], cb.density(300.0, 1.0e5, _X)
    a = cb.speed_of_sound(300.0, _X)
    assert r["d1.mach_out"] == pytest.approx(m / (rho * 0.5 * _A * a), rel=5e-3)
    assert r["d1.mach_in"] == pytest.approx(m / (rho * 0.75 * _A * a), rel=5e-3)
    assert math.isfinite(r["d1.Re"])
