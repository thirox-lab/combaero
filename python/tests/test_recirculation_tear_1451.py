"""A recirculation loop's temperature is an unknown (#1451).

A loop's Tt was closed by repeating the propagation pass, each pass reading
the previous pass's return state: a fixed-point iteration whose rate is the
recirculated fraction times (1 + dW/dh). With a compressor in the loop that
exceeds 1 (0.986 x 1.018 here), the passes diverged, the rate test stopped
them, and the solve closed F on unsettled states: over Q = -20 .. -160 W
nothing converged (17 inconsistent, 10 error, 1 residual_too_large,
1 no_progress on 29 loads).

Now each recirculation cycle of the declared flow digraph gets a tear node
(a greedy feedback vertex set, fixed at build) with a Tt unknown,
``<node>.Tt_loop``: the readers ahead of the propagation order take it, and
its row closes it on the Tt the pass derives at the node. Composition and
wall back-edges keep the lagged passes (decided on #1451).

Ground truth: in a closed loop (no tank flow at the root) the compressor's
work is exactly the heat taken out, and the ledger closes.
"""

from __future__ import annotations

import sys
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian

import combaero as cb
from combaero.network import (
    ChannelElement,
    CompressorElement,
    EnergyBoundary,
    FlowNetwork,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)
from combaero.network._eval_context import EvalContext
from combaero.network.solver import _KERNEL_WARM_STARTS, TEAR_SUFFIX

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "stress"))
from networks import FAMILIES  # noqa: E402

_AIR = list(cb.mole_to_mass(cb.species.dry_air()))


def _loop(Q: float) -> FlowNetwork:
    """#1451: a tank holds the pressure of a closed loop N1 -> compressor ->
    N2 -> channel -> N3 -> orifice -> N1, cooled at N3 by a fixed Q."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("tank", Pt=2e5, Tt=300.0, Y=_AIR))
    for n in ("N1", "N2", "N3"):
        g.add_node(PlenumNode(n))
    g.add_element(OrificeElement("et", "tank", "N1", Cd=0.7, diameter=0.002, correlation="fixed"))
    g.add_element(CompressorElement("c", "N1", "N2", pressure_ratio=1.05, eta_is=0.8))
    g.add_element(ChannelElement("hx", "N2", "N3", length=2.0, diameter=0.02))
    g.add_element(OrificeElement("r", "N3", "N1", Cd=0.7, diameter=0.01, correlation="fixed"))
    g.nodes["N3"].energy_boundaries.append(EnergyBoundary("cool", Q=Q))
    return g


def _clear_warm_starts(net: FlowNetwork) -> None:
    for el in net.elements.values():
        for attr in _KERNEL_WARM_STARTS:
            if attr in vars(el):
                delattr(el, attr)


@pytest.mark.parametrize("Q", [-40.0, -60.0, -80.0, -100.0, -120.0])
def test_the_compressor_loop_converges_to_its_energy_balance(Q: float) -> None:
    """Converged from the cold start (it was never, on any load), the loop
    closed (no tank flow) with the compressor's work equal to the heat taken
    out, and no unsettled-propagation warning: the loop needs no repeated
    passes.

    The root has the tank flow at exactly 0, on the kink where the tank's
    stream stops entering N1, and the orifice's drop has zero slope there
    (#1500): whether the cold solve reaches it is decided by last-bit
    rounding. These loads did on 32 of 32 paths with every F and J entry
    nudged by 1e-15 or 1e-13 (relative, per evaluation). At -30 and -50 W
    most nudged paths need the zero-flow retry (the same root, at 3,300 to
    5,700 evaluations instead of ~100: 21 to 29 s on a CI runner); -20 and
    -160 W mostly fail."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = NetworkSolver(_loop(Q)).solve(timeout=30)
    assert r["__success__"], r["__message__"]
    assert r["__message__"].startswith("The solution converged"), r["__message__"]
    assert abs(r["et.m_dot"]) < 1e-9 * r["c.m_dot"]
    assert r["c.power"] == pytest.approx(-Q, rel=1e-7)
    assert abs(r["__ledger__"]["energy_closure_rel"]) < 1e-6
    assert not [w for w in caught if "did not settle" in str(w.message)]


def test_more_cooling_holds_a_hotter_loop() -> None:
    """The compressor's work grows with the loop temperature (W ~ m T with
    m ~ T^-1/2 at a fixed pressure ratio, so W ~ T^1/2): the root moves up
    with the heat taken out, about as Q^2 (loads off #1500's kink-luck
    range)."""
    T = {Q: NetworkSolver(_loop(Q)).solve(timeout=30)["N1.Tt"] for Q in (-60.0, -120.0)}
    assert 3.5 < T[-120.0] / T[-60.0] < 4.5


def test_the_tear_is_chosen_at_build_and_kept_internal() -> None:
    """One tear for the one cycle, its readers placed first; the unknown is
    in the solve vector but not among the result's keys, where the node
    reports its own Tt (equal to the unknown at the root)."""
    s = NetworkSolver(_loop(-60.0))
    s._build_x0()  # noqa: SLF001
    assert list(s._tear_index) == ["N1"]  # noqa: SLF001
    assert s._topological_order == ["tank", "N2", "N3", "N1"]  # noqa: SLF001
    r = s.solve(timeout=30)
    assert f"N1{TEAR_SUFFIX}" not in r
    x = np.asarray(r["__x_solution__"])
    assert x[s.unknown_names.index(f"N1{TEAR_SUFFIX}")] == pytest.approx(r["N1.Tt"], rel=1e-9)


def test_networks_without_a_declared_cycle_get_no_tear() -> None:
    """Only the stress family with declared recirculation (random) has tears:
    every other network's unknowns, order and F/J are unchanged."""
    for fam, build in FAMILIES.items():
        if fam == "random":
            continue
        for seed in range(3):
            net, _ = build(seed)
            s = NetworkSolver(net)
            s._build_x0()  # noqa: SLF001
            assert not s._tear_index, (fam, seed)  # noqa: SLF001
            assert not any(n.endswith(TEAR_SUFFIX) for n in s.unknown_names)


@pytest.mark.parametrize(
    "make", [lambda: _loop(-50.0), lambda: FAMILIES["random"](18)[0]], ids=["loop", "random18"]
)
def test_the_tear_columns_and_rows_match_finite_differences(make) -> None:
    """The tear's column (its readers' relay seed) and its row (Tt_loop minus
    the node's relayed Tt), at the start and a perturbed point, against
    central differences scaled by |x_j| and the row's largest entry."""
    s = NetworkSolver(make())
    x0 = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    rng = np.random.default_rng(1)
    tears = list(s._tear_index.values())  # noqa: SLF001
    assert tears
    for x in (x0, x0 * (1.0 + 0.02 * rng.normal(size=x0.size))):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            _clear_warm_starts(s.network)
            _, J = s._residuals_and_jacobian(x)  # noqa: SLF001
            fd = fd_jacobian(s, x)
        cols = np.maximum(np.abs(x), 1e-12)[None, :]
        Js, fds = J.toarray() * cols, fd * cols
        scale = np.maximum(np.max(np.abs(fds), axis=1, keepdims=True), 1e-300)
        err = np.abs(Js - fds) / scale
        assert float(err[:, tears].max()) < 1e-6
        assert float(err[-len(tears) :, :].max()) < 1e-6


def test_the_residual_is_history_free_with_a_tear() -> None:
    """F at a point is the same fresh, twice, and after F elsewhere (#1461)."""
    s = NetworkSolver(_loop(-60.0))
    x0 = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    y = x0 * 1.03
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _clear_warm_starts(s.network)
        a = s._residuals(x0)  # noqa: SLF001
        _clear_warm_starts(s.network)
        s._residuals(y)  # noqa: SLF001
        _clear_warm_starts(s.network)
        b = s._residuals(x0)  # noqa: SLF001
    assert a.tobytes() == b.tobytes()


def test_a_loop_running_backwards_still_needs_no_repeated_passes() -> None:
    """A trial point with every loop flow reversed (N1 -> N3 -> N2 -> N1, met
    on the -30 W solve's path): the tear's edges are cut both ways, so its
    readers take the unknown and the propagation takes at most two passes
    (the second only for the lagged composition). Cut along the declared
    direction alone, this point ran the passes out (103) unsettled."""
    s = NetworkSolver(_loop(-30.0))
    x = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    for name in ("et.m_dot", "c.m_dot", "hx.m_dot", "r.m_dot"):
        i = s.unknown_names.index(name)
        x[i] = -abs(x[i]) - 1e-3
    passes = [0]
    inner = s._propagate_pass  # noqa: SLF001

    def counted(*args: object, **kwargs: object) -> object:
        passes[0] += 1
        return inner(*args, **kwargs)

    s._propagate_pass = counted  # type: ignore[method-assign]  # noqa: SLF001
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s._residuals(x)  # noqa: SLF001
    assert passes[0] <= 2, passes[0]


def _walled_loop(layout: str) -> FlowNetwork:
    """#1451's loop with its return node A3 the tear (in the tie on in- x
    out-edges, the first id) and a wall that reads it in its own pass
    (#1451 review): ``chamber``, A3 a MomentumChamberNode walled to a coolant
    channel; ``recuperator``, A3 a plenum, a wall between its outflow duct r
    and its inflow duct hx (a recuperator) and r walled to the coolant."""
    from combaero.network import ConvectiveSurface, MomentumChamberNode, ThermalWall, WallLayer
    from combaero.network.components import SmoothModel

    recup = layout == "recuperator"
    g = FlowNetwork()
    g.add_node(PressureBoundary("tank", Pt=2e5, Tt=300.0, Y=_AIR))
    g.add_node(PlenumNode("N1"))
    g.add_node(PlenumNode("N2"))
    if recup:
        g.add_node(PlenumNode("A3"))
    else:
        g.add_node(
            MomentumChamberNode(
                "A3",
                area=3.1416e-4,
                Dh=0.02,
                surface=ConvectiveSurface(model=SmoothModel(), area=0.05),
            )
        )
    g.add_element(OrificeElement("et", "tank", "N1", Cd=0.7, diameter=0.002, correlation="fixed"))
    g.add_element(CompressorElement("c", "N1", "N2", pressure_ratio=1.05, eta_is=0.8))
    g.add_element(
        ChannelElement(
            "hx",
            "N2",
            "A3",
            length=2.0,
            diameter=0.02,
            surface=ConvectiveSurface(area=0.05) if recup else None,
        )
    )
    if recup:
        g.add_element(
            ChannelElement(
                "r", "A3", "N1", length=0.5, diameter=0.02, surface=ConvectiveSurface(area=0.05)
            )
        )
    else:
        g.add_element(OrificeElement("r", "A3", "N1", Cd=0.7, diameter=0.01, correlation="fixed"))
    g.add_node(PressureBoundary("cin", Pt=1.5e5, Tt=250.0, Y=_AIR))
    g.add_node(PressureBoundary("cout", Pt=1.0e5, Tt=250.0, Y=_AIR))
    g.add_element(
        ChannelElement(
            "cool", "cin", "cout", length=0.5, diameter=0.02, surface=ConvectiveSurface(area=0.05)
        )
    )
    layers = [WallLayer(0.002, 25.0)]
    if recup:
        g.add_wall(ThermalWall(id="w2", element_a="r", element_b="hx", layers=layers))
        g.add_wall(ThermalWall(id="w", element_a="r", element_b="cool", layers=layers))
    else:
        g.add_wall(ThermalWall(id="w", element_a="A3", element_b="cool", layers=layers))
    return g


@pytest.mark.parametrize("layout", ["chamber", "recuperator"])
def test_a_walled_tear_reads_its_own_unknown_in_its_jacobian(layout: str) -> None:
    """A tear read by a wall in its own pass takes the unknown's Tt (F) and
    must take its relay too (J): with the lagged relay the tear's row and
    column were 0.20 (chamber) and 0.18 (recuperator) off central
    differences (#1451 review)."""
    s = NetworkSolver(_walled_loop(layout))
    x0 = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    assert list(s._tear_index) == ["A3"]  # noqa: SLF001
    tears = list(s._tear_index.values())  # noqa: SLF001
    rng = np.random.default_rng(1)
    for x in (x0, x0 * (1.0 + 0.02 * rng.normal(size=x0.size))):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            _clear_warm_starts(s.network)
            _, J = s._residuals_and_jacobian(x)  # noqa: SLF001
            fd = fd_jacobian(s, x)
        cols = np.maximum(np.abs(x), 1e-12)[None, :]
        Js, fds = J.toarray() * cols, fd * cols
        scale = np.maximum(np.max(np.abs(fds), axis=1, keepdims=True), 1e-300)
        err = np.abs(Js - fds) / scale
        assert float(err[:, tears].max()) < 1e-6
        assert float(err[-len(tears) :, :].max()) < 1e-6


def test_a_rebuild_without_a_cycle_keeps_no_cut_edges() -> None:
    """The cut edges are the build's: a solver rebuilt on a network without a
    cycle keeps none of the earlier loop's (they would cut its signed order)."""
    s = NetworkSolver(_loop(-60.0))
    s._build_x0()  # noqa: SLF001
    assert s._tear_cut_edges  # noqa: SLF001
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=2e5, Tt=300.0, Y=_AIR))
    g.add_node(PlenumNode("N1"))
    g.add_node(PressureBoundary("b", Pt=1e5, Tt=300.0, Y=_AIR))
    g.add_element(OrificeElement("e1", "a", "N1", Cd=0.7, diameter=0.01, correlation="fixed"))
    g.add_element(OrificeElement("e2", "N1", "b", Cd=0.7, diameter=0.01, correlation="fixed"))
    s.network = g
    s._build_x0()  # noqa: SLF001
    assert not s._tear_index  # noqa: SLF001
    assert s._tear_cut_edges == set()  # noqa: SLF001


def test_a_node_guess_for_the_tear_is_kept() -> None:
    """``initial_guess`` on the tear node holds its Tt_loop start."""
    g = _loop(-60.0)
    g.nodes["N1"].initial_guess = {f"N1{TEAR_SUFFIX}": 444.0}
    s = NetworkSolver(g)
    x0 = s._build_x0()  # noqa: SLF001
    assert x0[s.unknown_names.index(f"N1{TEAR_SUFFIX}")] == 444.0


# The jump to a steady contraction's limit (#1494): lagged passes whose change
# contracts at a steady rate r are moved to s + (s - s_read) r / (1 - r).
# Three trial points of the random-37 stress solve, where a lagged loop
# contracts slowly.

#: 272 passes without the jump; 49 with it (54 waiting 6 passes, 109 waiting 10).
_X_R37_SLOW = [
    124388.37916263906, 124388.37916263878, 2793026.437051407, 2793026.4370458587,
    1627336.3290004279, 1627336.3290004297, 124388.13266298387, 124388.13266298249,
    1370415.992646948, 1370415.9926468937, 1627342.9925141712, 1627342.9925141057,
    1627280.1042093232, 1627280.1042093358, 102049.52891411711, 102049.52891411987,
    0.0009999999999999799, 0.003446198890279901, 0.05657499251350753, -0.22240905852145676,
    -0.2604339017288538, 0.09904603461118439, 1.9367482274008336, 0.0378867138012695,
    0.0007254190810619995, 0.038612132882331764, -2.549649066670518, -0.0708677104985224,
    2.659128910051372, -1.19611404503545e-19, -2.098136094518503, -1.898136094518503,
]  # fmt: skip

#: Settles in 184 passes with or without the jump; a trigger at a spread of
#: 1e-1 (or on one ratio) jumps on a rate still moving and stops unsettled.
_X_R37_MOVING = [
    124374.405009534, 124371.15934970137, 2194365.7997613763, 2194364.8967888416,
    2194584.3089832803, 2194582.445598723, 124366.30394449508, 124378.28828718617,
    2228617.59954363, 2180854.2340213987, 2194391.6972364965, 2194367.249055174,
    2168430.8431099514, 2160548.844408499, 102583.4577599438, 102056.92347884126,
    -0.00476636652440186, -0.02125121597706113, 0.03649102787344895, -0.22883466256272533,
    -0.06714102539978226, 0.012259943909808056, -0.7151924396188928, 0.5837318459756715,
    0.24590501852112698, 0.1940139010470113, -2.462247898708377, 0.03954034108238436,
    2.7093755569557807, 0.479555035234501, 0.5291127160852799, 2.121022947716121,
]  # fmt: skip


def _r37() -> NetworkSolver:
    s = NetworkSolver(FAMILIES["random"](37)[0])
    s._build_x0()  # noqa: SLF001
    return s


def _settle(s: NetworkSolver, x: list[float]) -> tuple[Any, int, bool]:
    """(context, passes, settled) of one propagation at x."""
    passes = [0]
    inner = s._propagate_pass  # noqa: SLF001

    def counted(*args: object, **kwargs: object) -> object:
        passes[0] += 1
        return inner(*args, **kwargs)

    s._propagate_pass = counted  # type: ignore[method-assign]  # noqa: SLF001
    s._propagation_cap_warned = False  # noqa: SLF001
    ctx = EvalContext()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        s._propagate_states(np.array(x), with_relay=False, ctx=ctx)  # noqa: SLF001
    s._propagate_pass = inner  # type: ignore[method-assign]  # noqa: SLF001
    settled = not [w for w in caught if "did not settle" in str(w.message)]
    return ctx, passes[0], settled


def test_a_steady_contraction_jumps_to_the_states_it_settles_at() -> None:
    """The jump ends a slow lagged loop in 49 passes, not 272, at the states
    the passes settle at without it."""
    s = _r37()
    jumped, passes, settled = _settle(s, _X_R37_SLOW)
    assert settled
    assert passes <= 80, passes
    s._PROPAGATION_JUMP_RATIOS = 10**9  # no jump  # noqa: SLF001
    plain, passes_plain, settled_plain = _settle(s, _X_R37_SLOW)
    assert settled_plain and passes_plain > 200, passes_plain
    for nid, nd in plain.nodes.items():
        assert jumped.nodes[nid].Tt == pytest.approx(nd.Tt, rel=1e-9)
        assert np.max(np.abs(np.subtract(jumped.nodes[nid].Y, nd.Y))) < 1e-9


def test_a_moving_contraction_rate_is_not_jumped() -> None:
    """A rate still moving from pass to pass predicts no limit: a looser
    trigger jumped it and the passes stopped unsettled."""
    _, passes, settled = _settle(_r37(), _X_R37_MOVING)
    assert settled
    assert passes <= 200, passes


def test_a_jacobian_evaluation_is_not_jumped() -> None:
    """The jump is for residual evaluations: J at a point whose residual
    passes jump is the unjumped one, bit for bit. A jumped relay left a torn
    node's composition sensitivities unsettled (J 0.24 of a row's scale off
    on #1344's tear, review of #1494)."""
    s = _r37()
    x = np.array(_X_R37_SLOW)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _clear_warm_starts(s.network)
        _, J = s._residuals_and_jacobian(x)  # noqa: SLF001
        s._PROPAGATION_JUMP_RATIOS = 10**9  # no jump  # noqa: SLF001
        _clear_warm_starts(s.network)
        _, J_plain = s._residuals_and_jacobian(x)  # noqa: SLF001
    assert J.toarray().tobytes() == J_plain.toarray().tobytes()


def _loop_through(Q: float, injection: bool) -> FlowNetwork:
    """#1451's loop with a node M between N3 and N1: an inline
    MassFlowBoundary injecting 1e-5 kg/s of air at 300 K, or a plenum (#1490)."""
    from combaero.network import MassFlowBoundary

    g = FlowNetwork()
    for n in ("N1", "N2", "N3"):
        g.add_node(PlenumNode(n))
    g.add_node(
        MassFlowBoundary("M", m_dot=1e-5, Tt=300.0, Y=_AIR) if injection else PlenumNode("M")
    )
    g.add_node(PressureBoundary("tank", Pt=2e5, Tt=300.0, Y=_AIR))
    g.add_element(OrificeElement("et", "tank", "N1", Cd=0.7, diameter=0.002, correlation="fixed"))
    g.add_element(CompressorElement("c", "N1", "N2", pressure_ratio=1.05, eta_is=0.8))
    g.add_element(ChannelElement("hx", "N2", "N3", length=2.0, diameter=0.02))
    g.add_element(OrificeElement("rm", "N3", "M", Cd=0.7, diameter=0.01, correlation="fixed"))
    g.add_element(OrificeElement("r", "M", "N1", Cd=0.7, diameter=0.01, correlation="fixed"))
    g.nodes["N3"].energy_boundaries.append(EnergyBoundary("cool", Q=Q))
    return g


@pytest.mark.parametrize("Q", [-30.0, -60.0, -100.0])
def test_a_loop_through_an_inline_injection_is_torn(Q: float) -> None:
    """#1490: an inline MassFlowBoundary in the loop mixes what arrives with
    its injection, so the loop through it is a loop: it gets a tear (not the
    injection itself). Before, a reader ahead of the pass took the
    injection's set Tt and the loop never iterated: inconsistent or a residual
    too large at every load, from the same start. Started from the root of
    the same loop with a plenum in its place (the cold start sizes the loop's
    flows on the injection, 1e-5 kg/s: #1495), it converges and the ledger
    closes."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sp = NetworkSolver(_loop_through(Q, injection=False))
        rp = sp.solve(timeout=30)
        assert rp["__success__"], rp["__message__"]
        root = dict(zip(sp.unknown_names, rp["__x_solution__"], strict=True))
        s = NetworkSolver(_loop_through(Q, injection=True))
        x0 = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
        assert list(s._tear_index) == ["N1"]  # noqa: SLF001
        for i, name in enumerate(s.unknown_names):
            if name in root:
                x0[i] = root[name]
            elif name.endswith(TEAR_SUFFIX):
                x0[i] = rp[f"{name.split('.')[0]}.Tt"]
        r = s.solve(timeout=30, x0=x0)
    assert r["__success__"], r["__message__"]
    assert abs(r["__ledger__"]["energy_closure_rel"]) < 1e-6


@pytest.mark.parametrize(("Q", "T_N1"), [(-30.0, 122.1), (-60.0, 626.8), (-100.0, 2531.6)])
def test_a_loop_through_an_inline_injection_solves_cold(Q: float, T_N1: float) -> None:
    """#1495: the start's flow scale came from the injection (1e-5 kg/s), so
    every start flow round the cooled loop was about 1e-5 kg/s and the start
    could not be evaluated (the cooling took N3 below 0 K). An inline
    injection adds to what arrives and no longer sets the scale: the cold
    solve reaches the same roots as from the plenum loop's (122.1, 626.8 and
    2531.6 K at N1)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(_loop_through(Q, injection=True)).solve(timeout=30)
    assert r["__success__"], r["__message__"]
    assert abs(r["__ledger__"]["energy_closure_rel"]) < 1e-6
    assert r["N1.Tt"] == pytest.approx(T_N1, abs=0.1)


def _reversal_loop(dc: float, db: float) -> FlowNetwork:
    """A loop through an inline MassFlowBoundary M that only a reversal
    creates (#1496): tank -> N1 -> M -> compressor -> N2 -> outlet, and an
    orifice ``c`` declared N1 -> N2 that the compressor drives back, N2 -> N1.
    The declared flow has no cycle, so there is no tear: the passes iterate."""
    from combaero.network import MassFlowBoundary

    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=2e5, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("b", Pt=1.9e5, Tt=300.0, Y=_AIR))
    g.add_node(PlenumNode("N1"))
    g.add_node(PlenumNode("N2"))
    g.add_node(MassFlowBoundary("M", m_dot=1e-5, Tt=300.0, Y=_AIR))
    g.add_element(OrificeElement("ea", "a", "N1", Cd=0.7, diameter=0.004, correlation="fixed"))
    g.add_element(OrificeElement("em", "N1", "M", Cd=0.7, diameter=0.01, correlation="fixed"))
    g.add_element(CompressorElement("k", "M", "N2", pressure_ratio=1.05, eta_is=0.8))
    g.add_element(OrificeElement("eb", "N2", "b", Cd=0.7, diameter=db, correlation="fixed"))
    g.add_element(OrificeElement("c", "N1", "N2", Cd=0.7, diameter=dc, correlation="fixed"))
    return g


_REVERSAL_SIZES = [(0.002, 0.004), (0.004, 0.004), (0.004, 0.008)]


@pytest.mark.parametrize(("dc", "db"), _REVERSAL_SIZES)
def test_a_reversal_loop_through_an_inline_injection_iterates(dc: float, db: float) -> None:
    """#1496: read ahead of the pass, an inline injection gave its set Tt,
    not the mix it derives later, so the loop the reversal of ``c`` creates
    was never iterated: every size ended inconsistent (energy 0.25 to 0.97
    relative). It now lags like any node and the ledger closes."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(_reversal_loop(dc, db)).solve(timeout=30)
    assert r["__success__"], r["__message__"]
    assert r["c.m_dot"] < 0.0
    assert abs(r["__ledger__"]["energy_closure_rel"]) < 1e-6


@pytest.mark.parametrize(("dc", "db"), _REVERSAL_SIZES[::2])
def test_a_reversal_loop_through_an_inline_injection_matches_finite_differences(
    dc: float, db: float
) -> None:
    """#1496: the injection read ahead lags its sensitivities too. With its
    own-unknown seeds, the loop's rows were 2e-4 to 5e-4 off central
    differences at the root and a perturbed point."""
    s = NetworkSolver(_reversal_loop(dc, db))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=30)
    xr = np.asarray(r["__x_solution__"], dtype=float)
    rng = np.random.default_rng(3)
    for x in (xr, xr * (1.0 + 0.02 * rng.normal(size=xr.size))):
        assert x[s.unknown_names.index("c.m_dot")] < 0.0
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            _clear_warm_starts(s.network)
            _, J = s._residuals_and_jacobian(x)  # noqa: SLF001
            fd = fd_jacobian(s, x)
        cols = np.maximum(np.abs(x), 1e-12)[None, :]
        Js, fds = J.toarray() * cols, fd * cols
        scale = np.maximum(np.max(np.abs(fds), axis=1, keepdims=True), 1e-300)
        assert float((np.abs(Js - fds) / scale).max()) < 1e-6


def _injection_cycle(m: float) -> FlowNetwork:
    """A declared cycle of inline injections only: tank -> M1 -compressor->
    M2 -> M3 -> M1, and M3 -> outlet. No node of it can be the tear."""
    from combaero.network import MassFlowBoundary

    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=2e5, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("b", Pt=1.95e5, Tt=300.0, Y=_AIR))
    for i, t in enumerate((300.0, 600.0, 450.0), 1):
        g.add_node(MassFlowBoundary(f"M{i}", m_dot=m, Tt=t, Y=_AIR))
    g.add_element(OrificeElement("ea", "a", "M1", Cd=0.7, diameter=0.003, correlation="fixed"))
    g.add_element(CompressorElement("k", "M1", "M2", pressure_ratio=1.05, eta_is=0.8))
    g.add_element(OrificeElement("e23", "M2", "M3", Cd=0.7, diameter=0.01, correlation="fixed"))
    g.add_element(OrificeElement("e31", "M3", "M1", Cd=0.7, diameter=0.006, correlation="fixed"))
    g.add_element(OrificeElement("eb", "M3", "b", Cd=0.7, diameter=0.003, correlation="fixed"))
    return g


@pytest.mark.parametrize("m", [1e-3, 1e-4])
def test_a_cycle_of_inline_injections_alone_iterates(m: float) -> None:
    """#1496 review: a declared cycle made only of inline injections has no
    tear, and its first reader ahead took an injection's set Tt, so the loop
    never iterated (energy +0.057 and -0.28 relative). Lagged, it settles."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = NetworkSolver(_injection_cycle(m))
        r = s.solve(timeout=30)
    assert not s._tear_index  # noqa: SLF001
    assert r["__success__"], r["__message__"]
    assert abs(r["__ledger__"]["energy_closure_rel"]) < 1e-6


@pytest.mark.parametrize("b_first", [True, False])
def test_an_element_after_an_injection_reports_the_mix(b_first: bool) -> None:
    """#1496 review: with the outlet added before the injection, the outlet
    was read ahead of it and the element between them reported the
    injection's set 600 K (Mach 0.520) instead of the mix (475.11 K, Mach
    0.460). The report no longer depends on the order nodes were added in."""
    from combaero.network import MassFlowBoundary

    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=2e5, Tt=300.0, Y=_AIR))
    if b_first:
        g.add_node(PressureBoundary("b", Pt=1.5e5, Tt=300.0, Y=_AIR))
    g.add_node(MassFlowBoundary("M", m_dot=0.01, Tt=600.0, Y=_AIR))
    if not b_first:
        g.add_node(PressureBoundary("b", Pt=1.5e5, Tt=300.0, Y=_AIR))
    g.add_element(OrificeElement("e1", "a", "M", Cd=0.7, diameter=0.01, correlation="fixed"))
    g.add_element(OrificeElement("e2", "M", "b", Cd=0.7, diameter=0.01, correlation="fixed"))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(g).solve(timeout=30)
    assert r["__success__"], r["__message__"]
    assert r["e2.Tt_out"] == pytest.approx(r["M.Tt"], abs=1e-9)
    assert r["M.Tt"] == pytest.approx(475.11, abs=0.01)
