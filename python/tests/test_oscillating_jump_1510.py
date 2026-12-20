"""The lagged-pass jump on a mode the passes multiply by a negative factor
(#1510).

The jump moves the lagged states to s + (s - s_read) r / (1 - r) once their
pass-to-pass change contracts at a steady rate r (#1494). The rate was read
from the change's norms, which contract as steadily for an alternating mode
as for a monotone one, so an alternating mode was jumped the wrong way, its
deviation moved 2 / (1 - |r|) times. A walled chamber whose wall reads its
own lagged temperature is such a mode: each pass's wall heat answers the
last pass's temperature, a factor -0.177 here.
"""

from __future__ import annotations

import warnings

import numpy as np
from test_walled_node_htc import _network

from combaero.network import NetworkSolver


def _chamber_at_low_flow(scale: float = 0.05) -> tuple[NetworkSolver, np.ndarray]:
    s = NetworkSolver(_network("chamber", 0.002))
    x0 = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    for i, name in enumerate(s.unknown_names):
        if name.startswith(("hin.", "hout.")) and name.endswith("m_dot"):
            x0[i] *= scale
    return s, x0


def test_an_alternating_mode_is_jumped_with_its_sign() -> None:
    """Jumped at -0.177 the chamber settles in 11 passes and its Jacobian in
    15, where the passes alone take 18 and the unsigned jump took 20, at
    the F and J the unjumped passes reach."""
    s, x0 = _chamber_at_low_flow()
    passes = [0]
    inner = s._propagate_pass  # noqa: SLF001

    def counted(*a: object, **k: object) -> object:
        passes[0] += 1
        return inner(*a, **k)

    rates: list[float] = []
    extrapolate = s._extrapolated_lagged  # noqa: SLF001

    def recorded(*a: object, **k: object) -> object:
        rates.append(float(a[3]))
        return extrapolate(*a, **k)

    s._propagate_pass = counted  # noqa: SLF001
    s._extrapolated_lagged = recorded  # noqa: SLF001
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        F = np.asarray(s._residuals(x0))  # noqa: SLF001
        n_F = passes[0]
        plain, _ = _chamber_at_low_flow()
        plain._PROPAGATION_JUMP_RATIOS = 10**9  # no jump  # noqa: SLF001
        F_plain = np.asarray(plain._residuals(x0))  # noqa: SLF001
    assert rates and all(r < 0.0 for r in rates), rates
    assert n_F <= 12, n_F
    assert np.allclose(F, F_plain, rtol=1e-12, atol=0.0)


def test_a_jacobians_relay_jumps_an_alternating_mode_with_its_sign() -> None:
    """At a tenth of the flow above the mode is -0.764 a pass: the relay,
    which alternates with the states, jumped unsigned ran every Jacobian
    evaluation to the 1,000-pass cap with J at 1e110 (#1518 review). Signed
    it settles in 30 passes, within 1e-12 of a row's scale of the unjumped
    relay run until it settles."""
    s, x0 = _chamber_at_low_flow(0.01)
    passes = [0]
    inner = s._propagate_pass  # noqa: SLF001

    def counted(*a: object, **k: object) -> object:
        passes[0] += 1
        return inner(*a, **k)

    s._propagate_pass = counted  # noqa: SLF001
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, J = s._residuals_and_jacobian(x0)  # noqa: SLF001
        ref, _ = _chamber_at_low_flow(0.01)
        ref._MAX_PROPAGATION_PASSES = 20_000  # noqa: SLF001
        ref._PROPAGATION_RATE_STRIKES = 10**9  # noqa: SLF001
        ref._PROPAGATION_JUMP_RATIOS = 10**9  # noqa: SLF001
        _, J_ref = ref._residuals_and_jacobian(x0)  # noqa: SLF001
    assert passes[0] < 50, passes[0]
    J, J_ref = J.toarray(), J_ref.toarray()
    scaled = np.abs(J_ref) * np.abs(x0)
    diff = np.abs(J - J_ref) * np.abs(x0)
    assert np.max(diff.max(axis=1) / scaled.max(axis=1)) < 1e-11  # 8.7e-13 measured
