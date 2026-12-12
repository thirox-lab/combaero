"""fanno_rayleigh: the choke flux of exit chokes cooled far below Tt0 (#1395).

The forward march carried w = 1/M^2 - 1 + ln M^2 as its difference from the
zero-flow trajectory w0 (#1348). Along a strongly cooled duct w0 grows while w
falls to 0 at the choke, so w0's truncation error landed on a small w. The
march now carries their ratio.
"""

from __future__ import annotations

import _fanno_throat_harness as harness
import pytest

# The issue's ducts, dry air, and the reference: LSODA at rtol 1e-11. Before:
# 1.7e-4 and 1.5e-3 off.
D108 = harness.Duct(
    24648.315087626943, 1169.9088362840175, 88.8408313203912, 1.7418649829451265,
    0.001276903855634269, 0.0, "haaland", 1.0, label="d108",
)  # fmt: skip
W126 = harness.Duct(
    32381.16137632614, 1032.796521313618, 34.793861321108395, 0.09469394141309745,
    0.0001301221902530179, 0.0, "colebrook", 1.0, label="w126",
)  # fmt: skip


@pytest.mark.parametrize(
    ("duct", "reference"),
    [(D108, 1.36905447383), (W126, 0.581659486897)],
    ids=["to-0.076-Tt0", "to-0.034-Tt0"],
)
def test_the_choke_flux_of_a_deeply_cooled_exit(duct: harness.Duct, reference: float) -> None:
    """4e-8 and 5e-8 off now. Fails from kZeroFlowOffset 1e4, where the ratio
    turns back into the difference (3e-6 and 1.2e-7)."""
    assert harness.kernel_g_star(duct) == pytest.approx(reference, rel=1e-7)


@pytest.mark.slow
@pytest.mark.parametrize("duct", [D108, W126], ids=["to-0.076-Tt0", "to-0.034-Tt0"])
def test_its_tangents_match_differences(duct: harness.Duct) -> None:
    """dG*/d(Pt0, Tt0, Tt_exit) through the new variable, against Richardson
    differences."""
    r = harness.kernel_flow(duct, 0.0, False, derivs=True)
    assert r.choked
    for name, an in (("Pt0", r.dG_dPt0), ("Tt0", r.dG_dTt0), ("Tte", r.dG_dTt_exit)):
        ref, spread = harness.resolved(
            lambda x, n=name: harness.kernel_g_star(duct, **{n: x}), getattr(duct, name)
        )
        assert an == pytest.approx(ref, rel=1e-6 + 2 * spread / abs(ref)), name
