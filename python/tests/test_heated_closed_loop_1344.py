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
    x at every evaluation, standing in for another machine's rounding: 317
    to 7,789 passes on 16 such paths with the jump (residual evaluations
    jump; a Jacobian evaluation still runs its passes), up to 32,942 without
    (seeds 0 to 3: 32,942 / 5,026 / 458 / 459). Main took 6,755."""
    s0 = _solver(1e3)
    x0 = np.array(s0._build_x0(), dtype=float)  # noqa: SLF001
    for i, name in enumerate(s0.unknown_names):
        if "m_dot" in name:
            x0[i] = 1e-11
    s = NetworkSolver(_net(1e3))
    passes = [0]
    inner = s._propagate_pass  # noqa: SLF001

    def counted(*args: object, **kwargs: object) -> object:
        passes[0] += 1
        return inner(*args, **kwargs)

    s._propagate_pass = counted  # type: ignore[method-assign]  # noqa: SLF001
    if nudge is not None:
        rng = np.random.default_rng(nudge)
        evaluate = s._residuals_and_jacobian  # noqa: SLF001

        def nudged(x: np.ndarray, *, compute_jacobian: bool = True) -> object:
            x = np.asarray(x, dtype=float) * (1.0 + 1e-15 * rng.uniform(-1.0, 1.0, len(x)))
            return evaluate(x, compute_jacobian=compute_jacobian)

        s._residuals_and_jacobian = nudged  # type: ignore[method-assign]  # noqa: SLF001
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s.solve(x0=x0)
    assert passes[0] < 20_000, passes[0]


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
