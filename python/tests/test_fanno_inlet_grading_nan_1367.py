"""#1367: the forward grid's inlet grading returned NaN tangents.

Where N's rise leaves the duct through the inlet (the trough at P 85 kPa,
Tt_exit about 283.086 K) the split grid's inlet segment shrinks to about
1e-220 of the duct, its friction length lam with it, and the grading's
lam / (1 + w_in / lam) overflowed: 0 * inf = NaN in every flux tangent. The
form lam^2 / (lam + w_in) is the same number without the overflow.

This pins only finiteness. At these inputs the unchoked root sits on the
split grid's jump (#1367's other half, still open), so the tangents are
finite but do not match differences there.
"""

import math

import numpy as np
import pytest

import combaero as cb

AIR = list(cb.species.dry_air())


@pytest.mark.slow
def test_tangents_stay_finite_where_the_rise_leaves_through_the_inlet() -> None:
    nan = []
    for t in np.arange(283.06, 283.11 + 1e-9, 0.002):
        r = cb.fanno_rayleigh_channel_flow(
            1.2e5, 1000.0, float(t), AIR, 85000.0, False, 0.01624, 5e-4, 2e-5, "haaland", 1.0,
            -1.0, [], True,
        )  # fmt: skip
        assert not r.choked
        parts = (r.dG_dTt_exit, r.dG_dPt0, r.dG_dTt0, r.dG_dP_target, *r.dG_ddir)
        if any(math.isnan(v) for v in parts):
            nan.append(round(float(t), 3))
    assert nan == []
