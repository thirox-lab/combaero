"""Directional equilibrium Jacobian at phi = 0 without smoothing (#1351).

At phi = 0 with ``smooth_phi0=False``, ``complete_combustion_core`` returns the
input mixture unchanged for ``n_req <= 1e-12`` (``dXb/dX = I``). Along a
direction that stays on that unsmooth plateau (``a0 < 1e-12``, or ``a0 <= 1e-12``
and ``da <= 0``, with ``X_O2(t) > 0`` on ``t > 0``), stage 1 burns nothing at
any order; when every stage-2 solve inside the plateau stays frozen at the base
active reaction set, the no-trace implicit-function derivatives are the exact
one-sided limit of ``combustion_equilibrium(..., smooth_phi0=False)`` as
``t -> 0+``.

States where stage 2 moves fed species or forms other absent species inside the
plateau, states where complete combustion makes oxidation products only at
second order along ``dX_dir``, oxygen-free bases on the #1457 combined-reaction
jump, and the cliff edge ``n_req == 1e-12`` with ``da > 0`` stay refused with
cause-specific messages.
"""

from __future__ import annotations

import numpy as np
import pytest

import combaero as cb

_core = cb._core
_NAMES = [cb.species_name(i) for i in range(cb.num_species())]


def _vec(d: dict[str, float]) -> np.ndarray:
    x = np.zeros(len(_NAMES))
    for k, v in d.items():
        x[_NAMES.index(k)] += v
    return x / x.sum()


def _hc_air_stoich(hc: str, nu_hc: float) -> np.ndarray:
    air = np.asarray(cb.species.dry_air(), dtype=float)
    x_o2 = air[_NAMES.index("O2")]
    f_stoich = x_o2 / (nu_hc + x_o2)
    mix = (1.0 - f_stoich) * air
    mix[_NAMES.index(hc)] += f_stoich
    return mix


# (hydrocarbon, step t inside the n_req <= 1e-12 unsmooth plateau)
_HC_STEPS = [
    ("CH4", 4.0e-13),
    ("C2H6", 2.0e-13),
    ("C3H8", 1.5e-13),
    ("NC7H16", 8.0e-14),
]


@pytest.mark.parametrize(("hc", "step"), _HC_STEPS, ids=[h for h, _ in _HC_STEPS])
@pytest.mark.parametrize("T", [300.0, 800.0, 1500.0])
def test_issue_1351_unsmooth_dry_air_hc_direction(hc: str, step: float, T: float) -> None:
    """Issue #1351 reproducer: dry_air + e_HC - dry_air with smooth_phi0=False."""
    air = np.asarray(cb.species.dry_air(), dtype=float)
    idx = _NAMES.index(hc)
    d = -air.copy()
    d[idx] += 1.0

    jd = _core.combustion_equilibrium_and_jacobian(T, list(air), 1e5, False, 50.0, list(d))
    j0 = _core.combustion_equilibrium_and_jacobian(T, list(air), 1e5, False, 50.0)
    assert pytest.approx(T, abs=1e-12) == jd.state.T

    an_dT = float(np.dot(jd.dT_dX, d))
    an_dX = np.asarray(jd.dXout_dX) @ d

    # One-sided difference inside the n_req <= 1e-12 plateau where
    # complete_combustion_core(smooth_phi0=False) returns the unburned mix.
    r0 = _core.combustion_equilibrium(T, list(air), 1e5, False, 50.0)
    xt = air + step * d
    rt = _core.combustion_equilibrium(T, list(xt), 1e5, False, 50.0)
    assert rt.converged
    fd_dT = (rt.state.T - r0.state.T) / step
    fd_dX_hc = (rt.state.X[idx] - r0.state.X[idx]) / step

    assert abs(an_dT - fd_dT) < 1e-10
    assert abs(an_dX[idx] - fd_dX_hc) < 1e-12
    # Exact analytic slope equals dX_dir (and agrees with the dX_dir=None matrix).
    assert np.max(np.abs(an_dX - d)) < 1e-12
    assert abs(an_dT - float(np.dot(j0.dT_dX, d))) < 1e-12


@pytest.mark.parametrize(("hc", "step"), _HC_STEPS, ids=[h for h, _ in _HC_STEPS])
def test_unsmooth_o2_n2_hc_direction(hc: str, step: float) -> None:
    """Carbon- and steam-free O2/N2 with smooth_phi0=False and a HC direction."""
    base = _vec({"N2": 0.79, "O2": 0.21})
    idx = _NAMES.index(hc)
    d = -base.copy()
    d[idx] += 1.0

    jd = _core.combustion_equilibrium_and_jacobian(800.0, list(base), 1e5, False, 50.0, list(d))
    an_dT = float(np.dot(jd.dT_dX, d))
    an_dX = np.asarray(jd.dXout_dX) @ d

    r0 = _core.combustion_equilibrium(800.0, list(base), 1e5, False, 50.0)
    rt = _core.combustion_equilibrium(800.0, list(base + step * d), 1e5, False, 50.0)
    assert rt.converged
    assert abs(an_dT - (rt.state.T - r0.state.T) / step) < 1e-10
    assert np.max(np.abs(an_dX - d)) < 1e-12


def test_unsmooth_inert_base_fed_o2_and_hc_on_plateau() -> None:
    """Inert N2 or Ar base fed O2 + HC with smooth_phi0=False is frozen on stage 1's plateau."""
    n2 = _vec({"N2": 1.0})
    d_ch4_air = _hc_air_stoich("CH4", 2.0) - n2
    ar = _vec({"AR": 1.0})
    d_o2_c3h8 = _vec({"O2": 0.5, "C3H8": 0.5}) - ar

    for base, d, step in [(n2, d_ch4_air, 1.0e-12), (ar, d_o2_c3h8, 2.0e-13)]:
        jd = _core.combustion_equilibrium_and_jacobian(800.0, list(base), 1e5, False, 50.0, list(d))
        an_dT = float(np.dot(jd.dT_dX, d))
        an_dX = np.asarray(jd.dXout_dX) @ d

        r0 = _core.combustion_equilibrium(800.0, list(base), 1e5, False, 50.0)
        rt = _core.combustion_equilibrium(800.0, list(base + step * d), 1e5, False, 50.0)
        assert rt.converged
        assert abs(an_dT - (rt.state.T - r0.state.T) / step) < 1e-10
        assert np.max(np.abs(an_dX - d)) < 1e-12


@pytest.mark.parametrize("w", [1.0e-6, 1.0e-9, 1.0e-11], ids=["w1e-6", "w1e-9", "w1e-11"])
def test_unsmooth_partial_plateau_tiny_hc_weight(w: float) -> None:
    """O2/N2 + 1.2e-12 H2 along ((1-w) H2 + w CH4) stays frozen up to t = 8e-13 for tiny w."""
    base = (1.0 - 1.2e-12) * _vec({"O2": 0.21, "N2": 0.79})
    base[_NAMES.index("H2")] = 1.2e-12
    d = _vec({"H2": 1.0 - w, "CH4": w}) - base

    jd = _core.combustion_equilibrium_and_jacobian(800.0, list(base), 1e5, False, 50.0, list(d))
    an_dX = np.asarray(jd.dXout_dX) @ d

    step = 4.0e-13
    r0 = _core.combustion_equilibrium(800.0, list(base), 1e5, False, 50.0)
    rt = _core.combustion_equilibrium(800.0, list(base + step * d), 1e5, False, 50.0)
    assert rt.converged
    i_ch4 = _NAMES.index("CH4")
    fd_dX_ch4 = (rt.state.X[i_ch4] - r0.state.X[i_ch4]) / step
    assert abs(an_dX[i_ch4] - w) < 1e-12 * w
    assert abs(an_dX[i_ch4] - fd_dX_ch4) < 1e-10 * w


def test_unsmooth_narrow_plateau_gap_and_nonincreasing_cliff() -> None:
    """Analytic plateau accepts gaps below REFORMING_JACOBIAN_TRACE and a0 == 1e-12 with da <= 0."""
    o2_n2 = _vec({"O2": 0.21, "N2": 0.79})
    i_h2 = _NAMES.index("H2")
    i_ch4 = _NAMES.index("CH4")
    i_n2 = _NAMES.index("N2")

    # Gap 1e-22 below 1e-12 (well below REFORMING_JACOBIAN_TRACE = 1e-20).
    h2_gap = 2.0e-12 - 2.0e-22
    b_gap = (1.0 - h2_gap) * o2_n2
    b_gap[i_h2] = h2_gap
    d_gap = -b_gap.copy()
    d_gap[i_ch4] += 1.0
    a0 = _core.oxygen_required_per_mol_mixture(list(b_gap))
    assert 0.0 < 1.0e-12 - a0 < 1.0e-21
    jd_gap = _core.combustion_equilibrium_and_jacobian(
        800.0, list(b_gap), 1e5, False, 50.0, list(d_gap)
    )
    an_gap = np.asarray(jd_gap.dXout_dX) @ d_gap
    t_gap = 0.25 * (1.0e-12 - a0) / 2.0
    r0_gap = _core.combustion_equilibrium(800.0, list(b_gap), 1e5, False, 50.0)
    rt_gap = _core.combustion_equilibrium(800.0, list(b_gap + t_gap * d_gap), 1e5, False, 50.0)
    assert abs(an_gap[i_ch4] - (rt_gap.state.X[i_ch4] - r0_gap.state.X[i_ch4]) / t_gap) < 1e-10

    # Exact a0 == 1e-12 with da = -0.5 + 0.2 = -0.3 <= 0 stays on the plateau.
    b_eq = (1.0 - 2.0e-12) * o2_n2
    b_eq[i_h2] = 2.0e-12
    assert _core.oxygen_required_per_mol_mixture(list(b_eq)) == 1.0e-12
    d_dec = np.zeros(len(_NAMES))
    d_dec[i_h2] = -1.0
    d_dec[i_ch4] = 0.1
    d_dec[i_n2] = 0.9
    jd_eq = _core.combustion_equilibrium_and_jacobian(
        800.0, list(b_eq), 1e5, False, 50.0, list(d_dec)
    )
    an_eq = np.asarray(jd_eq.dXout_dX) @ d_dec
    assert abs(an_eq[i_ch4] - 0.1) < 1e-12


def test_unsmooth_plateau_ignores_rung_past_plateau() -> None:
    """O2/N2 + 4.3e-13 H2 along NC6H14/NC7H16 is frozen on (0, 7.66e-14] despite the 1e-12 rung."""
    base = (1.0 - 4.3e-13) * _vec({"O2": 0.21, "N2": 0.79})
    base[_NAMES.index("H2")] = 4.3e-13
    d = _vec({"NC6H14": 0.5, "NC7H16": 0.5}) - base

    jd = _core.combustion_equilibrium_and_jacobian(881.0, list(base), 5.0e6, False, 50.0, list(d))
    an_dX = np.asarray(jd.dXout_dX) @ d

    step = 4.0e-14
    r0 = _core.combustion_equilibrium(881.0, list(base), 5.0e6, False, 50.0)
    rt = _core.combustion_equilibrium(881.0, list(base + step * d), 5.0e6, False, 50.0)
    assert rt.converged
    for sp in ("NC6H14", "NC7H16"):
        i = _NAMES.index(sp)
        fd = (rt.state.X[i] - r0.state.X[i]) / step
        assert abs(an_dX[i] - 0.5) < 1e-12
        assert abs(an_dX[i] - fd) < 1e-10


@pytest.mark.parametrize(
    ("hc", "step"),
    [("CH4", 4.0e-13), ("C3H8", 1.5e-13), ("NC7H16", 8.0e-14)],
    ids=["CH4", "C3H8", "NC7H16"],
)
def test_unsmooth_humid_air_hc_still_reforms(hc: str, step: float) -> None:
    """Control: with steam present (1% H2O), smooth_phi0=False still activates reforming."""
    air = np.asarray(cb.species.dry_air(), dtype=float)
    humid = 0.99 * air
    humid[_NAMES.index("H2O")] += 0.01
    idx = _NAMES.index(hc)
    i_h2 = _NAMES.index("H2")
    d = -humid.copy()
    d[idx] += 1.0

    jd = _core.combustion_equilibrium_and_jacobian(800.0, list(humid), 1e5, False, 50.0, list(d))
    an_dT = float(np.dot(jd.dT_dX, d))
    an_dX = np.asarray(jd.dXout_dX) @ d
    assert an_dT < -1000.0  # endothermic steam reforming, not frozen

    # Each step stays inside the n_req <= 1e-12 plateau while moving T by ~2e-9 K
    # (~1.8e4 ulps of 800 K), giving rel_T <= 7e-5 (14x margin below 1e-3) and
    # rel_H2 ~ 5e-9 (200x margin below 1e-6).
    r0 = _core.combustion_equilibrium(800.0, list(humid), 1e5, False, 50.0)
    rt = _core.combustion_equilibrium(800.0, list(humid + step * d), 1e5, False, 50.0)
    fd_dT = (rt.state.T - r0.state.T) / step
    fd_dX_h2 = (rt.state.X[i_h2] - r0.state.X[i_h2]) / step
    assert abs(an_dT - fd_dT) / abs(fd_dT) < 1e-3
    assert abs(an_dX[i_h2] - fd_dX_h2) / abs(fd_dX_h2) < 1e-6


def test_plateau_reacting_alkanes_stay_refused() -> None:
    """O2/Ar at 1526 K, 5 MPa along NC5H12/NC6H14/H2 moves fed alkanes at act2 == act (refused)."""
    base = _vec({"O2": 0.375, "AR": 0.625})
    d = _vec({"NC5H12": 0.318, "NC6H14": 0.400, "H2": 0.282}) - base
    with pytest.raises(RuntimeError, match="moved fed species or formed other absent species"):
        _core.combustion_equilibrium_and_jacobian(
            1526.36, list(base), 4.975e6, False, 50.0, list(d)
        )


def test_narrow_plateau_base_alkanes_reacting_stay_refused() -> None:
    """Narrow plateau (t_plateau ~ 7.3e-22) with base alkane traces must be probed and refused."""
    base = np.zeros(len(_NAMES))
    base[_NAMES.index("O2")] = 0.6840361149328406
    base[_NAMES.index("AR")] = 0.31596388506687917
    base[_NAMES.index("C2H6")] = 2.6723641715984194e-13
    base[_NAMES.index("C3H8")] = 1.293450729466227e-14
    d = (
        _vec(
            {
                "IC4H10": 0.25410646448448043,
                "NC5H12": 0.360317336717269,
                "H2": 0.38557619879825056,
            }
        )
        - base
    )
    with pytest.raises(RuntimeError, match="moved fed species or formed other absent species"):
        _core.combustion_equilibrium_and_jacobian(
            1906.6012660806407,
            list(base),
            6505984.06907647,
            False,
            20000.0,
            list(d),
        )


def test_second_order_burn_directions_stay_refused() -> None:
    """Oxygen-free bases fed O2 + HC off the plateau burn at second order and must stay refused."""
    premix = _hc_air_stoich("C3H8", 5.0)
    co = _vec({"CO": 1.0})
    n2 = _vec({"N2": 1.0})
    o2_nc7 = _vec({"O2": 0.5, "NC7H16": 0.5})

    cases = [
        (1200.0, co, premix - co, True, 20000.0),
        (900.0, n2, premix - n2, True, 50.0),
        (2357.0, co, o2_nc7 - co, False, 50.0),
    ]
    for T, base, d, smooth_phi0, k0 in cases:
        with pytest.raises(RuntimeError, match="second order"):
            _core.combustion_equilibrium_and_jacobian(T, list(base), 1e5, smooth_phi0, k0, list(d))


@pytest.mark.parametrize(
    ("base_dict", "smooth_phi0"),
    [
        ({"CO2": 1.0}, True),
        ({"CO2": 1.0}, False),
        ({"CO": 1.0}, True),
    ],
    ids=["pure_co2_smooth", "pure_co2_unsmooth", "pure_co_smooth"],
)
def test_oxygen_free_combined_reaction_jump_states_stay_refused(
    base_dict: dict[str, float], smooth_phi0: bool
) -> None:
    """#1457 states where HC only reacts via combined reactions above 1e-4 stay refused."""
    base = _vec(base_dict)
    d = -base.copy()
    d[_NAMES.index("CH4")] += 1.0
    with pytest.raises(RuntimeError, match="without activating"):
        _core.combustion_equilibrium_and_jacobian(
            800.0, list(base), 1e5, smooth_phi0, 50.0, list(d)
        )


def test_unsmooth_plateau_cliff_edge_is_refused() -> None:
    """At n_req == 1e-12 with rising fuel demand, stage 1 activates on any t > 0."""
    air = np.asarray(cb.species.dry_air(), dtype=float)
    base = (1.0 - 5.0e-13) * air
    base[_NAMES.index("CH4")] = 5.0e-13
    assert _core.oxygen_required_per_mol_mixture(list(base)) == 1.0e-12
    d = -base.copy()
    d[_NAMES.index("C3H8")] += 1.0
    with pytest.raises(RuntimeError, match="past the unsmooth phi = 0 plateau"):
        _core.combustion_equilibrium_and_jacobian(800.0, list(base), 1e5, False, 50.0, list(d))
