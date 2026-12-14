"""A cold throat's backward march resolves its duct at 96 cells (#1365).

At 32 cells per segment the throat's choked flux sat 0.8e-7 .. 1.7e-7 above
an independent integration on cold throats. The march's error collects where
the trajectory crosses narrow, smooth features of dw/dx: the thermo bridge's
950-1050 K window, and the friction blend at Re 2300 +- 400. The forward
onset converges onto the reference, so G stepped at the onset of choking.
References: LSODA at rtol 1e-11 (the throat harness's g_star_ref), on three
cold throats of #1418's review set.
"""

import pytest

import combaero as cb


def _argon() -> list[float]:
    names = [cb.species_name(k) for k in range(cb.num_species())]
    X = [0.0] * len(names)
    X[names.index("AR")] = 1.0
    return X


# (Pt0, Tt0, Tt_exit, L, D, roughness, model, f_multiplier, argon), LSODA G*,
# bound on |G* / LSODA - 1|.
CASES = {
    # Argon through Re 2300 (Re 1530 at the inlet, 4880 at the exit), throat
    # at 0.993 L. 1.08e-8 at 96 cells; 3.9e-8 at 64, 1.7e-7 at 48 and 32.
    "C-83": ((662249.2657590136, 1046.1056136773582, 224.07768201734848, 0.01836609685659814,
              0.00013298652555081416, 0.0, "haaland", 1.1738916713151382, True),
             659.3615939573443, 2e-8),
    # Laminar air, crossing the 950 K bridge edge near the inlet. 1.3e-9 at
    # 96; 5.2e-9 at 64, 8.0e-8 at 48, 7.7e-8 at 32.
    "C-738": ((47161.36481020824, 1138.1311976582426, 216.67998671152225, 0.07183932488568488,
               0.0006014456037711466, 2e-05, "petukhov", 0.9778372839023738, False),
              23.225028252941218, 1e-8),
    # Turbulent air (Re 2e4 - 6e4), crossing the bridge window at x/L 0.3.
    # 1.7e-9 at 96; 4.4e-10 at 64, 1.7e-9 at 48, 1.5e-7 at 32.
    "C-1044": ((481996.6099576926, 1362.5326314103806, 256.2578271307623, 0.7637794855152348,
                0.0031955221136602463, 2e-05, "petukhov", 1.2989691476903407, False),
               328.56480493127356, 1e-8),
}  # fmt: skip


@pytest.mark.parametrize("label", sorted(CASES))
def test_a_cold_throats_choked_flux_meets_lsoda(label: str) -> None:
    (Pt0, Tt0, Tte, L, D, rough, model, fm, argon), G_ref, bound = CASES[label]
    X = _argon() if argon else list(cb.species.dry_air())
    G = cb.fanno_rayleigh_choked_mass_flux(Pt0, Tt0, Tte, X, L, D, rough, model, fm)
    assert abs(G / G_ref - 1.0) < bound
