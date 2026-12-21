"""A heated recirculation loop with no inflow from outside is refused as an
unphysical point, not propagated pass after pass (#1344).

The #1242 dead-end network: air from 'a' and methane from 'f' into a plenum
M that drains to 'b', and a heated plenum D in a loop with M (e3 M->D, e5
D->M). At trial points where every element between M and the boundaries
carries flow away from M, M is fed by D alone and D by M alone: the 1 kW
goes round the loop with nothing to carry it away. Each propagation pass
added Q/(m cp) (30,000 K) to the loop, with no fixed point, and the passes ran
until the rate test could stop them, at least 100 per evaluation. Solved from
every flow at 1e-11 kg/s, that was 146,946 passes and 31.7 s before the solve
gave up.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    CompressorElement,
    EnergyBoundary,
    FlowNetwork,
    HeatLoss,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    ThermalWall,
    WallLayer,
)

_AIR = list(cb.mole_to_mass(cb.species.dry_air()))
_CH4 = [0.0] * len(_AIR)
_CH4[cb.species.species_index("CH4")] = 1.0


def _net(Q: float) -> FlowNetwork:
    def orf(eid: str, a: str, b: str, d: float = 0.01) -> OrificeElement:
        return OrificeElement(eid, a, b, Cd=0.7, diameter=d, correlation="fixed")

    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=1.2e5, Tt=500.0, Y=_AIR))
    g.add_node(PressureBoundary("b", Pt=1.0e5, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("f", Pt=1.15e5, Tt=300.0, Y=_CH4))
    g.add_node(PlenumNode("M"))
    g.add_node(PlenumNode("D"))
    g.add_element(orf("e1", "a", "M"))
    g.add_element(orf("e2", "M", "b"))
    g.add_element(ChannelElement("e3", "M", "D", length=0.5, diameter=0.02))
    g.add_element(orf("e5", "D", "M", d=0.006))
    g.add_element(orf("e4", "f", "M", d=0.003))
    if Q:
        g.nodes["D"].add_energy_boundary(EnergyBoundary("q", Q=Q))
    return g


def _solver(Q: float) -> NetworkSolver:
    g = _net(Q)
    g.resolve_all_topology()
    s = NetworkSolver(g)
    s._build_x0()  # noqa: SLF001 -- sets the propagation order
    return s


#: A trial point of the stalled solve: e1 and e4 run out of M (reversed), e2
#: out to 'b', and the loop M -> D -> M carries 6e-6 and 1.2e-5 kg/s.
_UNKNOWNS = [
    "M.P",
    "M.Pt",
    "D.P",
    "D.Pt",
    "e1.m_dot",
    "e2.m_dot",
    "e3.m_dot",
    "e5.m_dot",
    "e4.m_dot",
    "D.Tt_loop",  # the loop's tear temperature (#1451)
]
_X_CLOSED = [
    1.19270678e5, 1.15729421e5, 1.15729421e5, 1.15729421e5,
    -1.29618720e-4, 4.00066510e-4, 5.95966300e-6, 1.19170820e-5, -1.29619582e-4,
    500.0,
]  # fmt: skip


def _x(s: NetworkSolver, values: list[float]) -> np.ndarray:
    assert list(s.unknown_names) == _UNKNOWNS
    return np.array(values, dtype=float)


def test_a_heated_loop_with_no_inflow_from_outside_is_refused() -> None:
    s = _solver(1e3)
    with pytest.raises(ValueError, match=r"heated recirculation through \['D', 'M'\]"):
        s._residuals(_x(s, _X_CLOSED))  # noqa: SLF001


def test_the_same_loop_fed_from_outside_is_evaluated() -> None:
    """With e1 running into M from 'a', the loop has an inflow and a steady
    temperature: the point is evaluated."""
    s = _solver(1e3)
    x = list(_X_CLOSED)
    x[4] = -x[4]
    F = s._residuals(_x(s, x))  # noqa: SLF001
    assert np.all(np.isfinite(F))


def test_an_unheated_closed_loop_is_evaluated() -> None:
    """Without heat the closed loop keeps a steady temperature (any value is
    one); only heat makes it run away."""
    s = _solver(0.0)
    F = s._residuals(_x(s, _X_CLOSED))  # noqa: SLF001
    assert np.all(np.isfinite(F))


@pytest.mark.parametrize("nudge", [None, 0, 1, 2, 3])
def test_a_start_at_1e_11_flows_ends_without_the_pass_runaway(nudge: int | None) -> None:
    """#1344's reproducer: every flow at 1e-11 kg/s. The solve still finds no
    root from there (a given x0 gets no retries), but it no longer runs the
    propagation passes out at each trial point: 146,946 passes before #1344.

    The path is chaotic: last-bit differences between machines move the
    trial points, and some (M -> D -> M running reversed) lag the loop's
    composition at a recirculated fraction near 1, about 100 passes each
    until the jump to the contraction's limit (#1494). A merge-queue runner
    took 326,461 passes, 377 s. ``nudge`` seeds a relative 1e-15 change of
    x at every evaluation, standing in for another machine's rounding: 213
    to 930 passes on 17 such paths, the Jacobian's relay jumped with the
    states (#1504). With residual evaluations jumping alone the paths took
    317 to 7,789, and a CI runner whose rounding tipped Jacobian
    evaluations over the 1,000-pass cap took 148,613.

    What is asserted is that claim, per propagation: none runs the cap, and
    they average under 20 passes (here at most 22 and 7.1 on 17 paths; on an
    x86 runner, with the relay's early stop (#1514), at most 118 and about
    10). The total is not: on x86 runners the path itself runs long, the LM
    fallback taking ~2,000 iterations from this rootless start where arm64
    ends after ~100 evaluations (#1515), so the total measured path length
    rather than the runaway."""
    s0 = _solver(1e3)
    x0 = np.array(s0._build_x0(), dtype=float)  # noqa: SLF001
    for i, name in enumerate(s0.unknown_names):
        if "m_dot" in name:
            x0[i] = 1e-11
    s = NetworkSolver(_net(1e3))
    passes = [0]
    inner = s._propagate_pass  # noqa: SLF001

    by_caller: dict[str, int] = {}

    def counted(*args: object, **kwargs: object) -> object:
        import sys

        passes[0] += 1
        # the first frame above the propagation that is not the solver's
        # propagation machinery itself
        f = sys._getframe(1)
        while f is not None and f.f_code.co_name in (
            "_propagate_states",
            "_residuals_and_jacobian",
            "_residuals",
            "logged",
        ):
            f = f.f_back
        key = f.f_code.co_name if f is not None else "?"
        by_caller[key] = by_caller.get(key, 0) + 1
        return inner(*args, **kwargs)

    s._propagate_pass = counted  # type: ignore[method-assign]  # noqa: SLF001
    rng = np.random.default_rng(nudge) if nudge is not None else None
    evaluate = s._residuals_and_jacobian  # noqa: SLF001
    per_eval: list[tuple[bool, int, list[float]]] = []

    def logged(x: np.ndarray, *, compute_jacobian: bool = True) -> object:
        x = np.asarray(x, dtype=float)
        if rng is not None:
            x = x * (1.0 + 1e-15 * rng.uniform(-1.0, 1.0, len(x)))
        before = passes[0]
        try:
            return evaluate(x, compute_jacobian=compute_jacobian)
        finally:
            per_eval.append((compute_jacobian, passes[0] - before, [float(v) for v in x]))

    s._residuals_and_jacobian = logged  # type: ignore[method-assign]  # noqa: SLF001
    # passes per propagation, lazily assembled Jacobians included
    per_call: list[int] = []
    propagate = s._propagate_states  # noqa: SLF001

    def per_propagation(*args: object, **kwargs: object) -> object:
        before = passes[0]
        try:
            return propagate(*args, **kwargs)
        finally:
            per_call.append(passes[0] - before)

    s._propagate_states = per_propagation  # type: ignore[method-assign]  # noqa: SLF001
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s.solve(x0=x0)
    report = (
        _runaway_report(passes[0], per_eval)
        + f"; {len(per_call)} propagations, max {max(per_call)}"
        + f"; by caller {sorted(by_caller.items(), key=lambda kv: -kv[1])[:6]}"
    )
    assert max(per_call) < NetworkSolver._MAX_PROPAGATION_PASSES, report  # noqa: SLF001
    assert passes[0] / len(per_call) < 20.0, report


def _runaway_report(total: int, per_eval: list[tuple[bool, int, list[float]]]) -> str:
    """Where the passes went, for a machine this test cannot be rerun on."""
    import platform

    cpu = platform.machine()
    try:
        with open("/proc/cpuinfo") as f:
            cpu += " " + next(
                (ln.split(":", 1)[1].strip() for ln in f if ln.startswith("model name")), ""
            )
    except OSError:
        pass
    worst = sorted(per_eval, key=lambda e: -e[1])[:3]
    n_j = sum(1 for e in per_eval if e[0])
    big = [(j, n) for j, n, _ in per_eval if n >= 100]
    return (
        f"{total} passes over {len(per_eval)} evaluations ({n_j} with J); "
        f">= 100 passes: {len(big)} ({sum(1 for j, _ in big if j)} with J), "
        f">= 1000: {sum(1 for _, n in big if n >= 1000)}; cpu {cpu}; "
        f"worst {[(j, n) for j, n, _ in worst]} at x = {[repr(v) for v in worst[0][2]] if worst else []}"
    )


def _jacobian_passes_and_fd_error(s: NetworkSolver, x: np.ndarray) -> tuple[int, float]:
    """Passes of the Jacobian evaluation at x, and its largest deviation
    from central differences of F, relative to each row's scale (|J_ij x_j|
    over the row)."""
    passes = [0]
    inner = s._propagate_pass  # noqa: SLF001

    def counted(*args: object, **kwargs: object) -> object:
        passes[0] += 1
        return inner(*args, **kwargs)

    s._propagate_pass = counted  # type: ignore[method-assign]  # noqa: SLF001
    _, J = s._residuals_and_jacobian(x, compute_jacobian=True)  # noqa: SLF001
    n_jac = passes[0]
    J = J.toarray()
    J_fd = np.zeros_like(J)
    for j in range(len(x)):
        h = 1e-6 * abs(x[j])
        xp, xm = x.copy(), x.copy()
        xp[j] += h
        xm[j] -= h
        F_p = s._residuals_and_jacobian(xp, compute_jacobian=False)[0]  # noqa: SLF001
        F_m = s._residuals_and_jacobian(xm, compute_jacobian=False)[0]  # noqa: SLF001
        J_fd[:, j] = (F_p - F_m) / (2.0 * h)
    scaled = np.abs(J_fd) * np.abs(x)
    err = (np.abs(J - J_fd) * np.abs(x)).max(axis=1) / scaled.max(axis=1)
    return n_jac, float(err.max())


def test_a_jacobian_at_a_slow_lagged_loop_jumps_with_its_states() -> None:
    """#1504: M is fed by 'a', 'f' and the loop D -> M, which returns 99 % of
    M's inflow: M's composition is read lagged and contracts by 0.99 a pass.
    Residual evaluations jumped that contraction to its limit since #1494;
    a Jacobian evaluation did not, and stopped early after 103 passes with J
    0.11 of a row's scale off (0.19 at 0.999). With the states jumped, and
    the relay at its own rate once they settle, it ends in 11 passes, and J
    matches central differences to 9e-9 of the row scale (at 0.5 / 0.9 /
    0.99 / 0.999: 22 / 25 / 11 / 11 passes, 1e-8 / 5e-8 / 9e-9 / 6e-8). The
    bound, 1e-6, leaves room for the central differences' own error."""
    s = _solver(1e3)
    loop = 0.99 / 0.01 * 1.1e-4  # e3 = e5: 0.99 of M's inflow comes round again
    x = _x(s, [1.19e5, 1.17e5, 1.16e5, 1.165e5, 1e-4, 1e-3, loop, loop, 1e-5, 700.0])
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # an unsettled propagation warns
        n_jac, err = _jacobian_passes_and_fd_error(s, x)
    assert n_jac < 50, n_jac
    assert err < 1e-6, err


# Loops whose energy something else balances have steady states, and roots:
# they are propagated as before (#1449 review).


def _loop(
    eb: EnergyBoundary | None = None, eb_L: EnergyBoundary | None = None, wall: bool = False
) -> NetworkSolver:
    """'a' (500 K) feeds H, H -> L -> H is a loop, L drains to 'b'."""

    def orf(eid: str, a: str, b: str) -> OrificeElement:
        return OrificeElement(eid, a, b, Cd=0.7, diameter=0.01, correlation="fixed")

    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=1.2e5, Tt=500.0, Y=_AIR))
    g.add_node(PressureBoundary("b", Pt=1.0e5, Tt=300.0, Y=_AIR))
    g.add_node(PlenumNode("H"))
    g.add_node(PlenumNode("L"))
    g.add_element(orf("e1", "a", "H"))
    g.add_element(ChannelElement("e3", "H", "L", length=1.0, diameter=0.02))
    g.add_element(orf("e4", "L", "H"))
    g.add_element(orf("e5", "L", "b"))
    if eb is not None:
        g.nodes["H"].add_energy_boundary(eb)
    if eb_L is not None:
        g.nodes["L"].add_energy_boundary(eb_L)
    if wall:
        g.add_wall(
            ThermalWall(
                "w",
                "e3",
                None,
                side_b=HeatLoss(T_ext=350.0, h=50.0),
                layers=[WallLayer(0.002, 20.0)],
            )
        )
    g.resolve_all_topology()
    s = NetworkSolver(g)
    s._build_x0()  # noqa: SLF001
    return s


def _closed(s: NetworkSolver) -> np.ndarray:
    """e1 runs out of H into 'a', the rest forward: H and L feed each other
    only, and L drains to 'b'."""
    x = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    for name, v in {
        "e1.m_dot": -1e-3,
        "e3.m_dot": 1e-3,
        "e4.m_dot": 1e-3,
        "e5.m_dot": 1e-3,
    }.items():
        x[s.unknown_names.index(name)] = v
    # The loop's tear temperature (#1451) at a gas state for 1 kW at 1 g/s.
    for i, name in enumerate(s.unknown_names):
        if name.endswith(".Tt_loop"):
            x[i] = 1300.0
    return x


@pytest.mark.parametrize(
    ("label", "kw"),
    [
        ("wall to 350 K", {"eb": EnergyBoundary("h", Q=1e3), "wall": True}),
        (
            "cooling fraction",
            {"eb": EnergyBoundary("h", Q=1e3), "eb_L": EnergyBoundary("c", fraction=-0.5)},
        ),
        (
            "heat and cooling",
            {"eb": EnergyBoundary("h", Q=1e3), "eb_L": EnergyBoundary("c", Q=-1e3)},
        ),
    ],
)
def test_a_heated_closed_loop_whose_energy_can_balance_is_evaluated(label: str, kw: dict) -> None:
    """1 kW in H, balanced by a wall to a fixed temperature, a cooling
    fraction (it contracts to its reference) or 1 kW out of L: the passes
    settle, as on main. Each case fails if its rule is dropped."""
    s = _loop(**kw)
    F = s._residuals(_closed(s))  # noqa: SLF001
    assert np.all(np.isfinite(F)), label


def test_a_closed_loop_with_cooling_only_is_refused() -> None:
    """Fixed cooling of one sign has no fixed point either: main's passes took
    the loop to -102,497 K."""
    s = _loop(eb=EnergyBoundary("c", Q=-1e3))
    with pytest.raises(ValueError, match="heated recirculation"):
        s._residuals(_closed(s))  # noqa: SLF001


def _orf(eid: str, a: str, b: str) -> OrificeElement:
    return OrificeElement(eid, a, b, Cd=0.7, diameter=0.01, correlation="fixed")


def _evaluate(g: FlowNetwork, flows: dict[str, float]) -> np.ndarray:
    g.resolve_all_topology()
    s = NetworkSolver(g)
    x = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    for name, v in flows.items():
        x[s.unknown_names.index(name)] = v
    return s._residuals(x)  # noqa: SLF001


def test_a_heated_loop_fed_by_a_node_with_no_inflow_is_evaluated() -> None:
    """X has no inflow (its feed from 'a' reversed) and feeds the heated loop
    H <-> L, which drains to 'b': X's fallback state is an inflow, and the
    loop has a steady state (main settles in 43 passes)."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=1.2e5, Tt=500.0, Y=_AIR))
    g.add_node(PressureBoundary("b", Pt=1.0e5, Tt=300.0, Y=_AIR))
    for n in "XHL":
        g.add_node(PlenumNode(n))
    for eid, a, b in (
        ("e1", "a", "X"),
        ("e2", "X", "H"),
        ("e3", "H", "L"),
        ("e4", "L", "H"),
        ("e5", "H", "b"),
    ):
        g.add_element(_orf(eid, a, b))
    g.nodes["H"].add_energy_boundary(EnergyBoundary("q", Q=1e3))
    m = 1e-3
    F = _evaluate(g, {"e1.m_dot": -m, "e2.m_dot": m, "e3.m_dot": m, "e4.m_dot": m, "e5.m_dot": m})
    assert np.all(np.isfinite(F))


def test_a_heated_loop_fed_by_another_closed_loop_is_evaluated() -> None:
    """The heated loop H <-> L is fed by the loop N1 <-> N2, which itself has no
    inflow from outside (its feed from 'a' reversed) and keeps a steady state
    through a wall. H <-> L's state is N2's T plus Q/(m cp): main settles it
    (#1449 review round 2)."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=1.2e5, Tt=500.0, Y=_AIR))
    g.add_node(PressureBoundary("b", Pt=1.0e5, Tt=300.0, Y=_AIR))
    for n in ("N1", "N2", "H", "L"):
        g.add_node(PlenumNode(n))
    g.add_element(_orf("e1", "a", "N1"))
    g.add_element(ChannelElement("w1", "N1", "N2", length=1.0, diameter=0.02))
    for eid, a, b in (
        ("w2", "N2", "N1"),
        ("e2", "N2", "H"),
        ("h1", "H", "L"),
        ("h2", "L", "H"),
        ("e5", "L", "b"),
    ):
        g.add_element(_orf(eid, a, b))
    g.nodes["H"].add_energy_boundary(EnergyBoundary("q", Q=1e3))
    g.add_wall(
        ThermalWall(
            "w", "w1", None, side_b=HeatLoss(T_ext=350.0, h=50.0), layers=[WallLayer(0.002, 20.0)]
        )
    )
    flows = dict.fromkeys(
        ("w1.m_dot", "w2.m_dot", "e2.m_dot", "h1.m_dot", "h2.m_dot", "e5.m_dot"), 0.001
    )
    flows["e1.m_dot"] = -1e-3
    assert np.all(np.isfinite(_evaluate(g, flows)))


def _compressor_loop(cooler: EnergyBoundary) -> FlowNetwork:
    """A closed coolant loop N1 -> compressor -> N2 -> channel -> N3 -> N1,
    cooled in N3, its pressure set by a tank on a dead-end orifice."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("tank", Pt=2.0e5, Tt=300.0, Y=_AIR))
    for n in ("N1", "N2", "N3"):
        g.add_node(PlenumNode(n))
    g.add_element(OrificeElement("et", "tank", "N1", Cd=0.7, diameter=0.002, correlation="fixed"))
    g.add_element(CompressorElement("c", "N1", "N2", pressure_ratio=1.05, eta_is=0.8))
    g.add_element(ChannelElement("hx", "N2", "N3", length=2.0, diameter=0.02))
    g.add_element(OrificeElement("r", "N3", "N1", Cd=0.7, diameter=0.01, correlation="fixed"))
    g.nodes["N3"].add_energy_boundary(cooler)
    return g


def test_a_compressor_loop_solves_from_its_root_with_no_tank_flow() -> None:
    """Cooled by a fraction of -0.1: at the root (N1 at 354 K) the tank flow
    is 0 and the loop has no inflow from outside, but the compressor's work
    balances the cooling. Solved from the root with the tank flow at exactly
    0, it converges (the first version of #1449 refused it)."""
    g = _compressor_loop(EnergyBoundary("cool", fraction=-0.1))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sol = NetworkSolver(g).solve(timeout=30.0)
        assert sol["__converged__"], sol["__outcome__"]
        assert sol["N1.Tt"] == pytest.approx(353.95, abs=0.1)
        x0 = np.array(sol["__x_solution__"], dtype=float)
        x0[list(sol["__unknown_names__"]).index("et.m_dot")] = 0.0
        again = NetworkSolver(g).solve(x0=x0, timeout=30.0)
    assert again["__converged__"], again["__outcome__"]


def test_a_compressor_loop_with_a_fixed_cooler_is_evaluated() -> None:
    """Cooled by a fixed 50 W, at a trial point with the tank flow leaving N1
    and 0.01 kg/s round the loop: the compressor's work, which grows with T,
    balances the cooling at a fixed point of its own (about 280 K), so the
    point is not refused. The passes do not settle there (each multiplies a
    deviation by about 1.018 and the rate test stops them), as on main."""
    g = _compressor_loop(EnergyBoundary("cool", Q=-50.0))
    g.resolve_all_topology()
    s = NetworkSolver(g)
    x = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    for name, v in {"et.m_dot": -1e-5, "c.m_dot": 1e-2, "hx.m_dot": 1e-2, "r.m_dot": 1e-2}.items():
        x[s.unknown_names.index(name)] = v
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        F = s._residuals(x)  # noqa: SLF001
    assert np.all(np.isfinite(F))


#: An x86 CI runner's trial point of the #1344 reproducer (AMD EPYC 7763,
#: nudge 0): D's loop takes about 1e-9 of its flow from outside (e4 at 3e-14
#: kg/s against 3.5e-5 round the loop), at 435,877 K.
_X_RUNNER_MARGINAL = [
    120000.01392215585, 114121.21106311724, 111121.43506078747, 111121.43506100871,
    -5.4069699050890854e-11, 0.00011183961351753223, -3.4632214502041986e-05,
    -8.702876716793412e-11, 3.137662738374899e-14, 435877.1420990616,
]  # fmt: skip


def test_a_relay_that_cannot_settle_stops_early() -> None:
    """At settled states a Jacobian evaluation's relay alone was iterated:
    contracting at 1 - 1e-8 there (1e-9 of the loop's flow from outside), it
    stays about 3 floors off for good, and every Jacobian evaluation ran the
    1,000-pass cap, on x86 runners at up to 48 trial points a solve (120,533
    passes). The relay now stops early by the states' own rule, with its
    floor as the tolerance: 108 passes, J within 1.7e-8 of a row's scale of
    the relay run until it settles."""
    s = _solver(1e3)
    x = _x(s, _X_RUNNER_MARGINAL)
    passes = [0]
    inner = s._propagate_pass  # noqa: SLF001

    def counted(*a: object, **k: object) -> object:
        passes[0] += 1
        return inner(*a, **k)

    s._propagate_pass = counted  # noqa: SLF001
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, J = s._residuals_and_jacobian(x)  # noqa: SLF001
        # against a reference run until the relay settles (6,881 passes)
        ref = _solver(1e3)
        ref._MAX_PROPAGATION_PASSES = 20_000  # noqa: SLF001
        ref._PROPAGATION_RATE_STRIKES = 10**9  # noqa: SLF001
        _, J_ref = ref._residuals_and_jacobian(x)  # noqa: SLF001
    assert passes[0] < 200, passes[0]
    J, J_ref = J.toarray(), J_ref.toarray()
    scaled = np.abs(J_ref) * np.abs(x)
    diff = np.abs(J - J_ref) * np.abs(x)
    assert np.max(diff.max(axis=1) / scaled.max(axis=1)) < 1e-7  # 1.7e-8 measured


#: A second x86 runner point (#1514): D's relay drifts flat at 59 floors
#: and settles only after 475 passes here (not within the cap there).
_X_RUNNER_FLAT = [
    120000.00419242363, 114323.4312102898, 111122.82191352315, 111122.82191373582,
    -5.179235492012269e-11, 0.00011112416155967665, -3.433089983819551e-05,
    -8.68281023755798e-11, 9.127589045686353e-17, 447113.3092783884,
]  # fmt: skip


def test_a_relay_flat_well_above_its_floor_stops_early() -> None:
    """At _X_RUNNER_FLAT the relay's drift stays at 59 floors for hundreds of
    passes: a gate of 30 floors let it run to the cap on an x86 runner. At
    _RELAY_STOP_FLOORS = 150 it stops at 108 passes, J within 4e-9 of a
    row's scale of the relay run until it settles."""
    s = _solver(1e3)
    x = _x(s, _X_RUNNER_FLAT)
    passes = [0]
    inner = s._propagate_pass  # noqa: SLF001

    def counted(*a: object, **k: object) -> object:
        passes[0] += 1
        return inner(*a, **k)

    s._propagate_pass = counted  # noqa: SLF001
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, J = s._residuals_and_jacobian(x)  # noqa: SLF001
        ref = _solver(1e3)
        ref._MAX_PROPAGATION_PASSES = 20_000  # noqa: SLF001
        ref._PROPAGATION_RATE_STRIKES = 10**9  # noqa: SLF001
        _, J_ref = ref._residuals_and_jacobian(x)  # noqa: SLF001
    assert passes[0] < 200, passes[0]
    J, J_ref = J.toarray(), J_ref.toarray()
    scaled = np.abs(J_ref) * np.abs(x)
    diff = np.abs(J - J_ref) * np.abs(x)
    assert np.max(diff.max(axis=1) / scaled.max(axis=1)) < 1e-7  # 4e-9 measured


@pytest.mark.parametrize(("drift", "stops"), [(59.0, True), (400.0, False)])
def test_the_relay_stop_gate_sits_on_its_plateau(drift: float, stops: bool) -> None:
    """_RELAY_STOP_FLOORS's scan (its comment) is flat from 60 to 300: an x86
    runner's relay drifting flat at 59 floors must stop, and a stress
    random-64 relay ~400-870 floors off, falling in bursts as its jumps land,
    must not (stopped at 500 it was 0.4 of a row's scale off, at 1000 1.0,
    against 0.08 at the cap). #1501 tears random 64's loop, after which that
    point settles in 8 passes, so the gate is pinned here by a relay that
    never settles at a fixed drift, at a point whose states settle at once."""
    s = _solver(1e3)
    x = _x(s, _X_RUNNER_MARGINAL)
    passes = [0]
    inner = s._propagate_pass  # noqa: SLF001

    def counted(*a: object, **k: object) -> object:
        passes[0] += 1
        return inner(*a, **k)

    s._propagate_pass = counted  # noqa: SLF001
    s._relay_change = lambda *a, **k: (False, drift)  # noqa: SLF001
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s._residuals_and_jacobian(x)  # noqa: SLF001
    if stops:
        assert passes[0] < 200, passes[0]
    else:
        assert passes[0] == NetworkSolver._MAX_PROPAGATION_PASSES, passes[0]  # noqa: SLF001


#: A trial point at which D's loop is propagated to about -1900 K: the
#: cooling (-500 W) drives the recirculated gas (fraction about 0.97) below
#: any gas state (#1505).
_X_BELOW_0_K = [
    1.19e5, 1.17e5, 1.16e5, 1.165e5,
    -1.5431e-4, 2.6219e-6, 1.69546e-4, 1.68524e-4, 5.2437e-6, 633.58,
]  # fmt: skip


def test_a_loop_propagated_below_0_k_jumps_its_passes() -> None:
    """A lagged loop's passes are jumped to their limit (#1494, #1504) unless
    the jump would take a gas state out of the gas range. A loop already
    below 0 K has no gas state to keep; refused, it ran 870 plain passes per
    evaluation at about 0.97 a pass (#1505). Jumped, a residual evaluation
    settles in 17 passes and a Jacobian evaluation in 21, at the F and J the
    unjumped passes reach (1.6e-12 and 3.9e-11 of a row's scale)."""
    s = _solver(-500.0)
    x = _x(s, _X_BELOW_0_K)
    passes = [0]
    inner = s._propagate_pass  # noqa: SLF001

    def counted(*a: object, **k: object) -> object:
        passes[0] += 1
        return inner(*a, **k)

    def evaluate() -> tuple[np.ndarray, np.ndarray, int]:
        passes[0] = 0
        F = np.asarray(s._residuals(x))  # noqa: SLF001
        n_F = passes[0]
        _, J = s._residuals_and_jacobian(x)  # noqa: SLF001
        return F, J.toarray(), max(n_F, passes[0] - n_F)

    s._propagate_pass = counted  # noqa: SLF001
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        F, J, n_jumped = evaluate()
        s._PROPAGATION_JUMP_RATIOS = 10**9  # no jump  # noqa: SLF001
        F_plain, J_plain, n_plain = evaluate()
    assert n_jumped < 50, n_jumped
    assert n_plain > 500, n_plain
    assert np.allclose(F, F_plain, rtol=1e-9, atol=0.0)
    scaled = np.abs(J_plain) * np.abs(x)
    diff = np.abs(J - J_plain) * np.abs(x)
    assert np.max(diff.max(axis=1) / scaled.max(axis=1)) < 1e-8


@pytest.mark.parametrize(
    ("T", "T_read", "jumped"),
    [
        (100.0, 200.0, None),  # a gas state the jump would take below 0 K: refused
        (-100.0, -50.0, -250.0),  # already below 0 K: jumped (#1505)
        (-100.0, 50.0, -550.0),  # crossed 0 K on this pass: jumped
        (100.0, -50.0, 550.0),  # crossed back above 0 K: jumped
    ],
)
def test_the_lagged_jump_refuses_only_to_leave_the_gas_range(
    T: float, T_read: float, jumped: float | None
) -> None:
    """The jump s + (s - s_read) r / (1 - r), here at r = 0.75 (a factor 3),
    is refused only where this pass and the one it read are above 0 K and
    the jumped T is not (#1494's guard). A state at or below 0 K on either
    side has no gas state to keep and is jumped (#1505). No network in the
    suite or stress reaches the refused case (#1508 review), so it is pinned
    here directly."""
    from types import SimpleNamespace

    from combaero.network._eval_context import NodeDerived

    s = _solver(-500.0)
    Y = list(_AIR)
    ctx = SimpleNamespace(nodes={"D": NodeDerived(Tt=T, Y=Y)}, film_inf={})
    out = s._extrapolated_lagged({"D": NodeDerived(Tt=T_read, Y=Y)}, {}, ctx, 0.75)  # noqa: SLF001
    if jumped is None:
        assert out is None
    else:
        assert out is not None
        assert out[0]["D"].Tt == pytest.approx(jumped)
