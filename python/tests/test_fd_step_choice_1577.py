"""The finite-difference helper's step choice (``_fd_jacobian._pick``)."""

from __future__ import annotations

import numpy as np
import pytest
from _fd_jacobian import _pick

#: The extrapolations' errors (scaled) of the entry that failed #1577's CI, by
#: base step from 1e-6 |P| halving: row 9 in res.Pt of the reversed
#: incompressible 'comb'/'chainjet' network of #1146.
LUCKY = np.array([8.9e-9, 3.3e-8, -1.3e-7, -7.8e-8, -1.5e-7, 1.9e-7, 1.1e-6])
STEPS = 1e-6 * 0.5 ** np.arange(LUCKY.size)


@pytest.mark.parametrize("levels", [6, 7])
def test_noise_that_agrees_by_luck_is_not_taken(levels: int) -> None:
    """Three levels agree to 7e-8 and are 1.3e-7 off; the smaller steps beside
    them scatter by 3.4e-7. The larger steps' window is taken, 8.9e-9 off."""
    value, _, estimate, more = _pick(LUCKY[:levels], STEPS[:levels], np.ones(levels, dtype=bool))
    assert abs(value) < 1e-8
    assert estimate > abs(value)
    assert not more


def test_a_window_with_no_smaller_step_beside_it_asks_for_one() -> None:
    """The same three as the ladder's last: nothing shows the luck yet, so the
    ladder is to go on."""
    assert _pick(LUCKY[:5], STEPS[:5], np.ones(5, dtype=bool))[3]


def test_truncation_still_goes_to_the_smaller_steps() -> None:
    """An error falling 16x per level and no round-off: the smallest window,
    with its own spread as the estimate."""
    R = 1e-3 * (STEPS / STEPS[0]) ** 4
    value, k, estimate, more = _pick(R, STEPS, np.ones(R.size, dtype=bool))
    assert more
    assert k == R.size - 2
    assert value == R[-2]
    assert estimate == pytest.approx(R[-3] - R[-1], rel=1e-12)
