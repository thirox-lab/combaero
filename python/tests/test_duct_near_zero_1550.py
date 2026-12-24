"""A network of flows leaves a start at rest (#1550).

Solved at equal end pressures a duct ends at some 1e-160 kg/s, a head loss at
up to 1e-7 kg/s, where its quadratic drop meets the residual tolerance.
Restarted from there with a pressure difference, the solve reported no
progress: hybr's first step is a multiple of the start. A given start that
fails is now retried cold where flows are the only unknowns. And below 1e-13
kg/s a duct's laminar drop, 64 / Re held above a floor, had lost its slope.
"""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest

import combaero as cb
from combaero import _solver_tools
from combaero.network import (
    ChannelElement,
    ConstantHeadLoss,
    FlowNetwork,
    NetworkSolver,
    PlenumNode,
    PressureBoundary,
    PressureLossElement,
    TeeJunctionElement,
)

Y_AIR = list(cb.species.dry_air_mass())
MODELS = ["haaland", "serghides", "colebrook", "petukhov"]


def _ends(dP: float) -> FlowNetwork:
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=1e5 + dP, Tt=300.0, Y=Y_AIR))
    g.add_node(PressureBoundary("b", Pt=1e5, Tt=300.0, Y=Y_AIR))
    return g


def _duct(name: str, a: str, b: str, D: float, L: float = 1.0) -> ChannelElement:
    return ChannelElement(name, a, b, length=L, diameter=D, regime="incompressible")


def _ducts(dP: float, diameters: tuple[float, ...], length: float) -> FlowNetwork:
    """Side by side between two boundaries: flows are the only unknowns."""
    g = _ends(dP)
    for i, D in enumerate(diameters):
        g.add_element(_duct(f"c{i}", "a", "b", D, length))
    return g


def _losses(dP: float, diameters: tuple[float, ...], zeta: float) -> FlowNetwork:
    g = _ends(dP)
    for i, D in enumerate(diameters):
        g.add_element(
            PressureLossElement(
                f"c{i}", "a", "b", ConstantHeadLoss(zeta=zeta), area=math.pi * D**2 / 4.0
            )
        )
    return g


def _run(g: FlowNetwork, x0: object = None, **kw: object) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return NetworkSolver(g).solve(x0=x0, **kw)


def _solve(g: FlowNetwork, x0: object = None, **kw: object) -> np.ndarray:
    r = _run(g, x0, **kw)
    assert r["__success__"], r["__message__"]
    return np.array(r["__x_solution__"], dtype=float)


# Narrow and wide, small and large drives; the number is the length or zeta.
CASES = [
    (_ducts, (0.01,), 1.0, 1.0),
    (_ducts, (0.1,), 1.0, 1e4),
    (_ducts, (0.02366,), 0.114, 1e4),
    (_ducts, (0.3, 0.012, 0.05), 1.0, 100.0),
    (_losses, (0.02,), 1.0, 1.0),
    (_losses, (0.3, 0.02), 1.0, 1e4),
]


@pytest.mark.parametrize(("build", "diameters", "number", "dP"), CASES)
@pytest.mark.parametrize("start", [0.0, 1e-160, -1e-15, 1e-11, 1e-9])
def test_a_solve_leaves_a_start_of_almost_no_flow(
    build: object, diameters: tuple[float, ...], number: float, dP: float, start: float
) -> None:
    cold = _solve(build(dP, diameters, number))
    warm = _solve(build(dP, diameters, number), np.full(len(diameters), start))
    assert warm == pytest.approx(cold, rel=1e-6)


@pytest.mark.parametrize("strategy", ["default", "continuation"])
@pytest.mark.parametrize(("build", "diameters", "number", "dP"), CASES)
def test_a_restart_from_the_solution_at_rest(
    build: object, diameters: tuple[float, ...], number: float, dP: float, strategy: str
) -> None:
    before = _solve(build(dP, diameters, number))
    at_rest = _solve(build(0.0, diameters, number), before)
    assert np.max(np.abs(at_rest)) < 1e-6
    again = _solve(build(dP, diameters, number), at_rest, init_strategy=strategy)
    assert again == pytest.approx(before, rel=1e-6)


def test_only_a_failed_start_in_a_network_of_flows_is_retried() -> None:
    wide = (0.1,)
    x = _solve(_ducts(1e4, wide, 1.0))
    assert "cold start" not in _run(_ducts(1e4, wide, 1.0), x * 1.01)["__message__"]
    r = _run(_ducts(1e4, wide, 1.0), np.zeros(1))
    assert r["__message__"].startswith("Converged from a cold start after the given x0 failed")
    assert not _run(_ducts(1e4, wide, 1.0), np.zeros(1), auto_retry=False)["__success__"]
    with pytest.raises(ValueError, match="does not match"):
        _run(_ducts(1e4, wide, 1.0), np.zeros(5))


def test_the_retry_keeps_the_calls_options_and_record(monkeypatch: pytest.MonkeyPatch) -> None:
    seen: set[tuple[bool, bool]] = set()
    inner = NetworkSolver._solve_impl

    def spy(self: NetworkSolver, *a: object, **k: object) -> dict:
        seen.add((k.get("x0") is None, self._stall_handover))
        return inner(self, *a, **k)

    monkeypatch.setattr(NetworkSolver, "_solve_impl", spy)
    _solve(_ducts(1e4, (0.1,), 1.0), np.zeros(1), stall_handover=False)
    assert seen == {(False, False), (True, False)}
    # A start that cannot be evaluated: caught, reported, and solved cold.
    monkeypatch.delenv("COMBAERO_SOLVER_STRICT", raising=False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = NetworkSolver(_ducts(1e4, (0.1,), 1.0))
        s.raise_internal_errors = False
        r = s.solve(x0=np.array([np.nan]))
    assert r["__success__"], r["__message__"]
    assert r["__caught_exception_count__"] == 1 == len(r["__caught_exceptions__"])


def test_a_tee_between_boundaries_is_a_network_of_flows() -> None:
    def tee() -> FlowNetwork:
        g = _ends(-1e3)  # b, and c with it, into a
        g.add_node(PressureBoundary("c", Pt=1e5, Tt=300.0, Y=Y_AIR))
        g.add_element(
            TeeJunctionElement("t", "a", "b", "c", theta=math.pi / 2, F_C=1e-3, F_branch=1e-3)
        )
        return g

    cold = _solve(tee())
    assert _solve(tee(), np.full(2, 1e-11)) == pytest.approx(cold, rel=1e-6)


def test_a_failed_start_with_pressures_stays_the_callers(monkeypatch: pytest.MonkeyPatch) -> None:
    """It can be meant to pick a root, so it is judged as given."""
    g = _ends(1e4)
    g.add_node(PlenumNode("p"))
    g.add_element(_duct("c0", "a", "p", 0.1))
    g.add_element(_duct("c1", "p", "b", 0.1))
    starts: list[object] = []

    def fails(self: NetworkSolver, *a: object, **k: object) -> dict:
        starts.append(k["x0"])
        self._build_x0()
        return {"__success__": False, "__message__": "no"}

    monkeypatch.setattr(NetworkSolver, "_solve_entry", fails)
    _run(g, np.zeros(4))
    assert len(starts) == 1
    _run(_ducts(1e4, (0.1,), 1.0), np.zeros(1))
    assert len(starts) == 3 and starts[-1] is None


@pytest.mark.parametrize("model", MODELS)
def test_the_laminar_drop_is_linear_down_to_zero_flow(model: str) -> None:
    """32 mu L / (rho A D^2) per kg/s, value and slope, from 1e-6 kg/s to
    1e-300 and at 0 (64 / Re held at Re = 1e-6 fell below it at 1e-13)."""
    D, L, T, P = 0.01, 1.0, 300.0, 1e5
    X = cb.mass_to_mole(Y_AIR)
    rho, mu = cb.density(T, P, X), cb.viscosity(T, P, X)
    slope = 32.0 * mu * L / (rho * math.pi * D * D / 4.0 * D * D)

    def kernel(m: float):
        return _solver_tools.channel_residuals_and_jacobian(m, P, P, T, Y_AIR, P, L, D, 0.0, model)

    for m in (1e-7, 1e-12, 1e-14, 1e-20, 1e-300):
        r = kernel(m)
        assert r.dP_calc == pytest.approx(slope * m, rel=2e-4)
        assert r.d_dP_d_mdot == pytest.approx(slope, rel=2e-4)
        assert r.dP_calc == -kernel(-m).dP_calc
    r = kernel(0.0)
    assert r.dP_calc == 0.0 and r.d_dP_dTt_up == 0.0
    assert r.d_dP_d_mdot == pytest.approx(slope, rel=2e-4)


def test_an_unknown_friction_model_is_refused_at_every_flow() -> None:
    for m in (0.0, 1e-3):
        with pytest.raises(ValueError, match="friction model"):
            _solver_tools.channel_residuals_and_jacobian(
                m, 1e5, 1e5, 300.0, Y_AIR, 1e5, 1.0, 0.01, 0.0, "nope"
            )
