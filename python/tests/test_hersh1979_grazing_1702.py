"""The resistance that flow past a hole gives it, scored on NASA CR-3177 (#1702)."""

from __future__ import annotations

import sys
from collections import Counter
from pathlib import Path
from statistics import median

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from validation.acoustics import hersh1979_grazing as h  # noqa: E402


def test_the_tables_are_complete() -> None:
    rows = h._rows("grazing_flow.csv")
    assert Counter(r["trust"] for r in rows) == {"sure": 1796, "misfit": 41, "blank": 13, "cut": 10}
    known = h.resonators()
    assert Counter(s for s, _ in known) == {"single": 15, "group": 20, "thick": 6}
    assert set(h.points()) == set(known)
    assert ("single", 14) not in known  # its page is not in the scan


@pytest.mark.parametrize(
    ("series", "n", "ours", "mid", "theirs"),
    [("single", 15, 3, 1.34, 13), ("group", 20, 3, 1.63, 18), ("thick", 6, 3, 1.34, 6)],
)
def test_the_scores_quoted(series: str, n: int, ours: int, mid: float, theirs: int) -> None:
    """Cross-source: M / 2 is too high. The authors' own fit holds their data, so the
    tables and what counts as set by the flow are read as they meant them."""
    now = h.scores(series, h.combaero_resistance)
    assert len(now) == n
    assert h.within(now) == ours
    assert median(s.ratio for s in now) == pytest.approx(mid, abs=0.01)
    assert h.within(h.scores(series, h.eq54_resistance)) == theirs


def test_the_resistance_is_half_the_mach_number() -> None:
    q = h.resonators()["single", 8]
    p = h.Point(u=50.0, level=100.0, R=0.05)
    c = h.cb.speed_of_sound(q.T, h.cb.species.dry_air())
    assert h.combaero_resistance(q, p) == pytest.approx(0.5 * p.u / c, rel=1e-12)
