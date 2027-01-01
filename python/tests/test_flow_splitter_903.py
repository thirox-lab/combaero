"""#903: the flow splitter -- one inlet to N outlets in given fractions.

Each outlet is a mass-flow controller: its flow is its fraction of the
splitter's throughput (a linear row), its total-pressure drop is free and
reported as the valve's metering, and one reference outlet is open
(Pt_out = Pt_in). These tests pin the fractions to solver precision, the
reported drops and metering against a hand calculation, the exact Jacobian,
the inlet state carried to every outlet, the refusals, and the C3X coolant
supply through one splitter against its per-hole flow boundaries. The
collector side (a many-inlet plenum or merge chamber) is checked against a
hand energy and species balance at very different inlet temperatures.
"""

from __future__ import annotations

import importlib.util
import math
import sys
import time
import warnings
from pathlib import Path
from types import ModuleType

import numpy as np
import pytest
from scipy.optimize import brentq

import combaero as cb
from combaero.network import (
    ChannelElement,
    CompressorElement,
    FlowNetwork,
    FlowSplitter,
    LosslessConnectionElement,
    MassFlowBoundary,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    OtherStarts,
    PlenumNode,
    PressureBoundary,
    PressureLossElement,
    SplitterOutletElement,
    flow_splitter,
)
from combaero.network.components import SPLITTER_FRACTION_SUM_TOL
from combaero.network.flow_splitter import (
    _from_the_guess,
    _nearest_without_floating_parts,
    _references,
    _toward_the_neediest,
    auto_reference_groups,
)
from combaero.network.pressure_loss import ConstantHeadLoss

AIR = list(cb.mole_to_mass(cb.species.dry_air()))
N_SPECIES = len(cb.species.names)
P_SINK = 1.0e5
T_SUPPLY = 500.0
# Outlet node -> (fraction, head-loss zeta, loss area [m^2]) downstream of it.
PATHS = {
    "o1": (0.2, 6.0, 1.0e-4),
    "o2": (0.3, 1.5, 1.6e-4),
    "o3": (None, 1.0, 3.0e-4),
}
#: The path needing the most pressure at these fractions: the reference.
REFERENCE = "o1"
VALVE_AREA = 2.0e-4
M_SUPPLY = 0.05  # [kg/s] a mass-flow supply


def _solve(net: FlowNetwork, guess: bool = True) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(net)
    s.resistance_seed = guess
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return s, s.solve()


def _supply(net: FlowNetwork, kind: str, m_dot: float = M_SUPPLY) -> str:
    """The splitter's inlet node: a mass-flow boundary supplying it, or a
    plenum fed through an orifice from a pressure boundary."""
    if kind == "mass":
        net.add_node(MassFlowBoundary("sup", m_dot=m_dot, Tt=T_SUPPLY, Y=AIR))
        return "sup"
    net.add_node(PressureBoundary("res", Pt=3.0e5, Tt=T_SUPPLY, Y=AIR))
    net.add_node(PlenumNode("sup"))
    net.add_element(
        OrificeElement("feed", "res", "sup", diameter=0.03, Cd=0.8, correlation="fixed")
    )
    return "sup"


def _network(
    kind: str = "mass",
    outlets: dict[str, float | None] | None = None,
    reference: str | None = REFERENCE,
    m_supply: float = M_SUPPLY,
    auto_reference: bool = True,
    sink_coupling: str = "auto",
) -> tuple[FlowNetwork, FlowSplitter]:
    """supply -> splitter -> o_i -> head loss -> sink_i (one per outlet)."""
    net = FlowNetwork()
    inlet = _supply(net, kind, m_supply)
    for o, (_, zeta, area) in PATHS.items():
        net.add_node(PlenumNode(o))
        net.add_node(PressureBoundary(f"{o}_x", Pt=P_SINK, Tt=300.0, Y=AIR, coupling=sink_coupling))
        net.add_element(
            PressureLossElement(
                f"{o}_loss", o, f"{o}_x", correlation=ConstantHeadLoss(zeta, area), area=area
            )
        )
    sp = FlowSplitter(
        "sp",
        inlet,
        outlets if outlets is not None else {o: f for o, (f, _, _) in PATHS.items()},
        reference=reference,
        areas=dict.fromkeys(PATHS, VALVE_AREA),
        auto_reference=auto_reference,
    )
    sp.add_to(net)
    return net, sp


# --- the fractions -----------------------------------------------------------


@pytest.mark.parametrize("kind", ["mass", "pressure"])
@pytest.mark.parametrize(
    "outlets",
    [
        {"o1": 0.2, "o2": 0.3, "o3": None},  # a remainder
        {"o1": 0.2, "o2": 0.3, "o3": 0.5},  # all given, summing to 1
        {"o1": 0.1, "o2": 0.2, "o3": 0.7},  # 1 + 2.2e-16 in floating point
    ],
)
def test_the_fractions_hold_to_solver_precision(kind: str, outlets: dict) -> None:
    _, r = _solve(_network(kind, outlets)[0])
    assert r["__success__"], r["__message__"]
    m = {o: r[f"sp__{o}.m_dot"] for o in PATHS}
    M = sum(m.values())
    f = {
        o: (1.0 - sum(v for v in outlets.values() if v is not None) if v is None else v)
        for o, v in outlets.items()
    }
    for o in PATHS:
        assert m[o] / M == pytest.approx(f[o], abs=1e-13), o
    if kind == "mass":
        assert pytest.approx(M_SUPPLY, rel=1e-13) == M
    # The network's control volume closes and every outlet passes the second law.
    assert abs(r["__ledger__"]["mass_closure_rel"]) < 1e-12
    assert abs(r["__ledger__"]["energy_closure_rel"]) < 1e-12
    for o in PATHS:
        assert r["__second_law__"][f"sp__{o}"]["verdict"] == "pass"


def test_each_outlet_carries_the_inlet_state() -> None:
    """Tt and composition of the supply at every outlet; Pt per its path."""
    _, r = _solve(_network("mass")[0])
    assert r["__success__"], r["__message__"]
    for o in PATHS:
        assert r[f"{o}.Tt"] == pytest.approx(T_SUPPLY, rel=1e-14)
        for k in range(N_SPECIES):
            assert r[f"{o}.Y[{k}]"] == pytest.approx(AIR[k], abs=1e-15)
    pts = {r[f"{o}.Pt"] for o in PATHS}
    assert len(pts) == len(PATHS)  # each outlet at its own path's pressure


# --- the valve drops against a hand calculation ------------------------------


def _hand_Pt(m: float, zeta: float, area: float) -> float:
    """Pt at an outlet plenum whose head loss zeta m^2 / (2 rho A^2), rho at
    the plenum (Pt, T_SUPPLY), takes it to P_SINK: the root of
    Pt (Pt - P_SINK) = zeta m^2 R T / (2 A^2)."""
    R = float(cb.specific_gas_constant(cb.mass_to_mole(AIR)))
    c = zeta * m * m * R * T_SUPPLY / (2.0 * area * area)
    return 0.5 * (P_SINK + math.sqrt(P_SINK * P_SINK + 4.0 * c))


def _hand_flux(Pt: float, P: float) -> float:
    """Isentropic jet mass flux [kg/m^2/s] from (T_SUPPLY, Pt) to P, ideal gas
    at the supply's gamma. The C++ flux follows cp(T) along the jet; on these
    jets (a few percent of Pt) the two differ by 1.1e-4."""
    X = cb.mass_to_mole(AIR)
    g = float(cb.cp_mass(T_SUPPLY, X)) / float(cb.cv_mass(T_SUPPLY, X))
    R = float(cb.specific_gas_constant(X))
    pr = P / Pt
    return (
        Pt
        / math.sqrt(R * T_SUPPLY)
        * math.sqrt(2.0 * g / (g - 1.0) * (pr ** (2.0 / g) - pr ** ((g + 1.0) / g)))
    )


@pytest.mark.parametrize("m_supply", [M_SUPPLY, 0.3 * M_SUPPLY])
def test_the_valve_drops_and_metering_match_a_hand_calculation(m_supply: float) -> None:
    """Supplied at a fixed flow, every outlet flow is known; each outlet's
    Pt is the closed-form head-loss root at that flow; the inlet sits at the
    reference's; each valve takes the difference, metered by an isentropic
    jet. At 0.3 of the flow the drops are ~3% of Pt, and the valve's zeta is
    the incompressible K with the jet's first-order compressibility. (Lower, the head loss's flow
    reversal blend, exp(-m / 1e-4 kg/s), would show in the hand comparison.)"""
    _, r = _solve(_network("mass", m_supply=m_supply, sink_coupling="total")[0])
    assert r["__success__"], r["__message__"]
    fr = {"o1": 0.2, "o2": 0.3, "o3": 0.5}
    Pt = {o: _hand_Pt(fr[o] * m_supply, z, a) for o, (_, z, a) in PATHS.items()}
    Pt_in = Pt[REFERENCE]
    assert r["sup.Pt"] == pytest.approx(Pt_in, rel=1e-10)
    d = r["__element_diag__"]
    checked_low_mach = False
    for o in PATHS:
        dg = d[f"sp__{o}"]
        assert r[f"{o}.Pt"] == pytest.approx(Pt[o], rel=1e-10), o
        assert dg["valve_dPt"] == pytest.approx(Pt_in - Pt[o], rel=1e-8, abs=1e-6), o
        assert dg["fraction_achieved"] == pytest.approx(fr[o], abs=1e-13)
        assert dg["valve_needs_pump"] == 0.0
        if o == REFERENCE:
            assert dg["is_reference"] == 1.0
            assert "valve_CdA" not in dg
            continue
        m = fr[o] * m_supply
        CdA = m / _hand_flux(Pt_in, Pt[o])
        assert dg["valve_CdA"] == pytest.approx(CdA, rel=1e-3), o
        assert dg["valve_Cd"] == pytest.approx(dg["valve_CdA"] / VALVE_AREA, rel=1e-14)
        assert dg["valve_zeta"] == pytest.approx(1.0 / dg["valve_Cd"] ** 2, rel=1e-14)
        assert dg["valve_choked"] == 0.0
        if dg["valve_dPt"] < 0.05 * Pt_in:
            # The low-Mach K: the drop over the dynamic head at the valve
            # area, with the jet's first-order compressibility: G^2 = 2 rho
            # dPt (1 - 3 x / (2 gamma)), x = dPt / Pt, so zeta = (G A / m)^2
            # is zeta_inc (1 - 3 x / (2 gamma)) + O(x^2).
            X = cb.mass_to_mole(AIR)
            rho = float(cb.density(T_SUPPLY, Pt_in, X))
            g = float(cb.cp_mass(T_SUPPLY, X)) / float(cb.cv_mass(T_SUPPLY, X))
            q = m * m / (2.0 * rho * VALVE_AREA**2)
            x = dg["valve_dPt"] / Pt_in
            zeta_inc = dg["valve_dPt"] / q
            assert dg["valve_zeta"] == pytest.approx(
                zeta_inc * (1.0 - 1.5 * x / g), rel=2.0 * x * x
            )
            checked_low_mach = True
    assert checked_low_mach == (m_supply < M_SUPPLY)


def test_summarize_collects_the_outlets() -> None:
    net, sp = _network("pressure")
    _, r = _solve(net)
    assert r["__success__"], r["__message__"]
    s = sp.summarize(r["__element_diag__"])
    assert s["reference"] == REFERENCE
    assert s["needs_pump"] == []
    assert s["m_dot"] == pytest.approx(r["feed.m_dot"], rel=1e-12)
    assert set(s["outlets"]) == set(PATHS)
    assert s["outlets"]["o2"]["valve_dPt"] > 0.0


# --- the Jacobian ------------------------------------------------------------


@pytest.mark.parametrize("kind", ["mass", "pressure"])
@pytest.mark.parametrize("at", ["root", "perturbed"])
def test_every_row_is_exact(kind: str, at: str) -> None:
    """Every row against central differences, columns scaled by |x|, at the
    root and at a perturbed point (a fraction row is linear in the flows, so
    it is exact anywhere; the reference row likewise in the pressures)."""
    s, r = _solve(_network(kind)[0])
    assert r["__success__"], r["__message__"]
    x = np.array(r["__x_solution__"], dtype=float)
    if at == "perturbed":
        x = x * (1.0 + 0.03 * np.random.default_rng(903).standard_normal(x.size))
    J = s._residuals_and_jacobian(x)[1].toarray()

    def F(v: np.ndarray) -> np.ndarray:
        return np.asarray(s._residuals_and_jacobian(v, compute_jacobian=False)[0])

    for j, name in enumerate(s.unknown_names):
        h = 1e-6 * max(abs(x[j]), 1e-3)
        e = np.zeros_like(x)
        e[j] = h
        fd = (F(x + e) - F(x - e)) / (2 * h)
        for i in range(J.shape[0]):
            scale = (np.abs(J[i]) * np.abs(x)).max()
            assert J[i, j] * abs(x[j]) == pytest.approx(
                fd[i] * abs(x[j]), rel=1e-5, abs=1e-7 * scale
            ), (i, name)


def test_a_fraction_row_is_the_linear_controller() -> None:
    """The element's own row and its partials: m_i - f_i sum_j m_j, with
    1 - f_i on its own flow and -f_i on each sibling's."""
    net, _ = _network("mass")
    net.resolve_all_topology()
    e = net.elements["sp__o2"]
    assert isinstance(e, SplitterOutletElement)
    from combaero.network import NetworkMixtureState

    st = NetworkMixtureState(P=2e5, Pt=2e5, Tt=T_SUPPLY, m_dot=0.17, Y=AIR)
    res, jac = e.residuals(st, st, flows={"sp__o1": 0.11, "sp__o3": 0.23})
    assert res[0] == pytest.approx(0.17 - 0.3 * (0.17 + 0.11 + 0.23), rel=1e-15)
    assert jac[0] == {"sp__o2.m_dot": 0.7, "sp__o1.m_dot": -0.3, "sp__o3.m_dot": -0.3}
    with pytest.raises(ValueError, match="sibling outlets"):
        e.residuals(st, st, flows={"sp__o1": 0.11})
    ref = net.elements["sp__o1"]
    res, jac = ref.residuals(st, st)
    assert jac[0] == {"sup.Pt": 1.0, "o1.Pt": -1.0}
    assert e.residual_scale_kind == "mdot" and ref.residual_scale_kind == "p"


# --- refusals ----------------------------------------------------------------


@pytest.mark.parametrize(
    ("outlets", "reference", "match"),
    [
        ({"o1": 0.2, "o2": 0.3, "o3": 0.4}, "o1", "sum to 0.9"),
        ({"o1": 0.2, "o2": 0.3, "o3": 0.6}, "o1", "not renormalised"),
        ({"o1": 0.5, "o2": 0.5, "o3": None}, None, "leaving the remainder"),
        ({"o1": None, "o2": None, "o3": 0.5}, None, "at most one remainder"),
        ({"o1": 0.0, "o2": 0.5, "o3": None}, None, r"in \(0, 1\)"),
        ({"o1": 1.0, "o2": 0.5, "o3": None}, None, r"in \(0, 1\)"),
        ({"o1": -0.2, "o2": 0.5, "o3": None}, None, r"in \(0, 1\)"),
        ({"o1": 0.2, "o2": 0.3, "o3": 0.5}, "o9", "not one of its outlets"),
        ({"o1": 1.0}, "o1", "at least two outlets"),
    ],
)
def test_a_bad_set_is_refused(outlets: dict, reference: str | None, match: str) -> None:
    with pytest.raises(ValueError, match=match):
        FlowSplitter("sp", "sup", outlets, reference=reference)


def test_the_sum_tolerance_is_round_off_only() -> None:
    FlowSplitter("sp", "sup", {"a": 0.5, "b": 0.5 + 0.5 * SPLITTER_FRACTION_SUM_TOL}, reference="a")
    with pytest.raises(ValueError, match="not 1"):
        FlowSplitter("sp", "sup", {"a": 0.5, "b": 0.5 + 2.0 * SPLITTER_FRACTION_SUM_TOL}, "a")


def _hand_built(fractions: list[float], refs: list[bool]) -> FlowNetwork:
    net = FlowNetwork()
    _supply(net, "mass")
    ids = [f"e{i}" for i in range(len(fractions))]
    for i, (f, ref) in enumerate(zip(fractions, refs, strict=True)):
        net.add_node(PlenumNode(f"n{i}"))
        net.add_node(PressureBoundary(f"x{i}", Pt=P_SINK, Tt=300.0, Y=AIR))
        net.add_element(SplitterOutletElement(ids[i], "sup", f"n{i}", f, ids, reference=ref))
        net.add_element(
            PressureLossElement(
                f"l{i}", f"n{i}", f"x{i}", correlation=ConstantHeadLoss(1.0, 1e-4), area=1e-4
            )
        )
    return net


@pytest.mark.parametrize(
    ("fractions", "refs", "match"),
    [
        ([0.5, 0.4], [True, False], "sum to 0.9"),
        ([0.5, 0.5], [True, True], "exactly one reference"),
        ([0.5, 0.5], [False, False], "exactly one reference"),
    ],
)
def test_hand_built_outlets_are_checked_as_one_splitter(fractions, refs, match) -> None:
    """The elements check the splitter as a whole, without FlowSplitter."""
    with pytest.raises(ValueError, match=match):
        _hand_built(fractions, refs).resolve_all_topology()


@pytest.mark.parametrize("kind", ["mass", "pressure"])
@pytest.mark.parametrize("start", ["o2", "o3"])
@pytest.mark.parametrize("guess", [True, False])
def test_a_wrong_reference_is_swapped_to_the_right_one(kind: str, start: str, guess: bool) -> None:
    """Given a less resistive path, the start guess has o1 needing the most
    pressure and the first solve starts from it (#1692). Without the guess the
    first root is refused (o1 would need a pump) and the reference moves then.
    Both end at the root a correct pick gives: the same flows, fractions and
    valve drops."""
    _, good = _solve(_network(kind, reference="o1")[0])
    _, r = _solve(_network(kind, reference=start)[0], guess=guess)
    assert good["__success__"] and r["__success__"], r["__message__"]
    assert good["__reference_swap_solves__"] == 1
    assert good["__reference_swaps__"]["sp"]["swapped_from"] == []
    assert r["__reference_swaps__"]["sp"] == {
        "reference": "o1",
        "start": start,
        "swapped_from": [start],
    }
    assert r["__reference_swap_solves__"] == (1 if guess else 2)
    assert f"reference moved from '{start}' to 'o1'" in r["__message__"]
    d, dg = r["__element_diag__"], good["__element_diag__"]
    for o in PATHS:
        e = f"sp__{o}"
        assert r[f"{e}.m_dot"] == pytest.approx(good[f"{e}.m_dot"], rel=1e-9)
        assert d[e]["fraction_achieved"] == pytest.approx(dg[e]["fraction_achieved"], abs=1e-13)
        assert d[e]["valve_dPt"] == pytest.approx(dg[e]["valve_dPt"], rel=1e-7, abs=1e-4)
        assert d[e]["is_reference"] == (1.0 if o == "o1" else 0.0)
        assert d[e]["reference_swaps"] == 1.0
    assert r["__second_law_failures__"] == []


def test_the_first_guess_without_a_remainder_or_reference() -> None:
    """No remainder, no reference: the start is the path with the largest
    seed resistance at its fraction, here o1, so no swap is needed."""
    net, sp = _network("mass", outlets={"o1": 0.2, "o2": 0.3, "o3": 0.5}, reference=None)
    assert sp.reference == "o1"
    _, r = _solve(net)
    assert r["__success__"], r["__message__"]
    assert r["__reference_swap_solves__"] == 1


def test_opting_out_keeps_the_refusal_and_its_message() -> None:
    """auto_reference=False: o3 as given, the root refused, the message
    naming the outlet that should be the reference."""
    _, r = _solve(_network("mass", reference="o3", auto_reference=False)[0])
    assert not r["__success__"]
    assert "make 'o1' the reference" in r["__message__"]
    assert "__reference_swaps__" not in r
    d = r["__element_diag__"]
    assert d["sp__o1"]["valve_needs_pump"] == 1.0
    assert d["sp__o1"]["valve_dPt"] < 0.0


def _nested(
    fractions: tuple[float, float],
    paths: dict[str, float | tuple[float, float]],
    references: tuple[str, str],
    feed: float | None = None,
    supply: float = 0.01,
) -> FlowNetwork:
    """Splitter ``outer`` to a and b, and behind b splitter ``inner`` to c and
    d; a, c and d run to 1 bar through an orifice (its diameter) or a tube
    (length, diameter). Fed at ``supply`` [kg/s], or [Pa] through an orifice
    of diameter ``feed``."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("out", Pt=1.0e5, Tt=300.0, Y=AIR))
    if feed is None:
        g.add_node(MassFlowBoundary("in", m_dot=supply, Tt=300.0, Y=AIR))
    else:
        g.add_node(PressureBoundary("res", Pt=supply, Tt=300.0, Y=AIR))
        g.add_node(PlenumNode("in"))
        g.add_element(
            OrificeElement("feed", "res", "in", Cd=0.7, diameter=feed, correlation="fixed")
        )
    for n in ("a", "b", "c", "d", "mid"):
        g.add_node(PlenumNode(n))
    g.add_element(OrificeElement("e_b", "b", "mid", Cd=0.7, diameter=0.02, correlation="fixed"))
    for n, size in paths.items():
        if isinstance(size, tuple):
            tube = ChannelElement(
                f"e_{n}", n, "out", length=size[0], diameter=size[1], roughness=1.0e-6
            )
            g.add_element(tube)
        else:
            g.add_element(
                OrificeElement(f"e_{n}", n, "out", Cd=0.7, diameter=size, correlation="fixed")
            )
    f, h = fractions
    FlowSplitter("outer", "in", {"a": f, "b": 1.0 - f}, reference=references[0]).add_to(g)
    FlowSplitter("inner", "mid", {"c": h, "d": 1.0 - h}, reference=references[1]).add_to(g)
    return g


def test_a_right_outer_reference_waits_for_the_inner_one() -> None:
    """The inner splitter's reference is wrong, so its inlet asks for too
    little and the outer one's, right as given, shows a pump at a. Moving both
    at once left b for good, and the network was refused (#1689)."""
    paths = {"a": 0.006, "c": 0.004, "d": 0.006}
    _, r = _solve(_nested((0.5, 0.5), paths, ("b", "d")), guess=False)
    assert r["__success__"], r["__message__"]
    swaps = r["__reference_swaps__"]
    assert swaps["outer"] == {"reference": "b", "start": "b", "swapped_from": []}
    assert swaps["inner"] == {"reference": "c", "start": "d", "swapped_from": ["d"]}
    assert r["__reference_swap_solves__"] == 2
    _, good = _solve(_nested((0.5, 0.5), paths, ("b", "c")))
    assert r["in.Pt"] == pytest.approx(good["in.Pt"], rel=1e-9)


def test_a_splitter_comes_back_to_a_reference_at_another_flow() -> None:
    """At a fixed supply pressure the outer swap lowers the flow, and with it
    the inner splitter's neediest path goes from the orifice c back to the
    tube d, its given reference. Each reference tried once per splitter, the
    network was refused (#1689)."""
    paths = {"a": 0.0041, "c": 0.006, "d": (0.79, 0.0067)}
    net = _nested((0.4, 0.53), paths, ("b", "d"), feed=0.013, supply=1.2e5)
    _, r = _solve(net, guess=False)
    assert r["__success__"], r["__message__"]
    swaps = r["__reference_swaps__"]
    assert swaps["outer"] == {"reference": "a", "start": "b", "swapped_from": ["b"]}
    assert swaps["inner"] == {"reference": "d", "start": "d", "swapped_from": ["d", "c"]}
    assert "splitter 'inner'" not in r["__message__"]  # it ends where it began
    assert net.elements["inner__d"].reference and net.elements["outer__a"].reference


def _into_a_sink(Pt: float | None, reference: str, sink: float = 1.0e-3) -> FlowNetwork:
    """A supply at ``Pt`` (None: of 5 g/s) through an orifice, split to A (0.8, to 1 bar) and S
    (0.2, to a mass-flow sink)."""
    g = FlowNetwork()
    if Pt is None:
        g.add_node(MassFlowBoundary("res", m_dot=5.0e-3, Tt=300.0, Y=AIR))
    else:
        g.add_node(PressureBoundary("res", Pt=Pt, Tt=300.0, Y=AIR))
    g.add_node(PressureBoundary("out", Pt=1.0e5, Tt=300.0, Y=AIR))
    g.add_node(MassFlowBoundary("sink", m_dot=sink, Tt=300.0, Y=AIR))
    for n in ("in", "A", "S"):
        g.add_node(PlenumNode(n))
    for eid, a, b, d in (
        ("feed", "res", "in", 0.015),
        ("a", "A", "out", 0.01),
        ("s", "S", "sink", 0.01),
    ):
        g.add_element(OrificeElement(eid, a, b, Cd=0.8, diameter=d, correlation="fixed"))
    FlowSplitter("sp", "in", {"A": 0.8, "S": 0.2}, reference=reference).add_to(g)
    return g


@pytest.mark.parametrize("reference", ["A", "S"])
def test_an_outlet_into_a_given_flow_is_the_reference(reference: str) -> None:
    """Nothing sets the pressure behind a metered S, so only S can be the
    reference: the solve makes it that before it starts (#1691)."""
    _, r = _solve(_into_a_sink(1.2e5, reference))
    assert r["__success__"], r["__message__"]
    assert r["__reference_swap_solves__"] == 1
    assert r["__reference_swaps__"]["sp"] == {
        "reference": "S",
        "start": reference,
        "swapped_from": ["A"] if reference == "A" else [],
    }
    assert ("nothing sets the pressure in a part of the network" in r["__message__"]) == (
        reference == "A"
    )
    assert r["a.m_dot"] == pytest.approx(4.0e-3, rel=1e-9)
    assert r["S.Pt"] == pytest.approx(r["in.Pt"], rel=1e-12)


def test_an_outlet_into_a_given_flow_stays_the_reference() -> None:
    """20 g/s of A's share need more than the supply has. A as the reference
    has no solution either; it is tried, last, and S stays."""
    _, r = _solve(_into_a_sink(1.05e5, "S", sink=5.0e-3))
    assert not r["__success__"]
    assert r["__converged__"]
    assert "found no feasible reference (tried 'sp': S, A)" in r["__message__"]
    assert r["__reference_swaps__"]["sp"] == {"reference": "S", "start": "S", "swapped_from": []}


def test_two_outlets_into_given_flows_have_no_reference() -> None:
    """Whichever is open, nothing sets the pressure behind the other. Flows
    that contradict each other stall, no better outlet is left to try, and the
    reference stays as given."""
    g = _into_a_sink(1.2e5, "A")
    g.nodes["out"] = MassFlowBoundary("out", m_dot=4.5e-3, Tt=300.0, Y=AIR)
    groups = auto_reference_groups(g)
    assert _nearest_without_floating_parts(g, groups, _references(groups), []) is None
    _, r = _solve(g)
    assert not r["__success__"]
    assert r["__reference_swap_solves__"] == 1
    assert g.elements["sp__A"].reference


def test_the_order_of_moves_and_the_sets_tried() -> None:
    """One behind another moves first; of two that lead into each other both
    move. A set tried already is not proposed again, nor by the guess one that
    leaves a part without a pressure."""
    now = {"o": "a", "i": "c"}
    need = {"o": {"a": 1.0, "b": 2.0}, "i": {"c": 1.0, "d": 2.0}}
    assert _toward_the_neediest(now, need, {"o": {"i"}, "i": set()}) == {"o": "a", "i": "d"}
    assert _toward_the_neediest(now, need, {"o": {"i"}, "i": {"o"}}) == {"o": "b", "i": "d"}

    g = _into_a_sink(1.05e5, "S", sink=5.0e-3)
    s = NetworkSolver(g)
    s.network.resolve_all_topology()
    groups = auto_reference_groups(g)
    to_S = {"sp": "sp__S"}
    assert _nearest_without_floating_parts(g, groups, {"sp": "sp__A"}, []) == to_S
    assert _nearest_without_floating_parts(g, groups, {"sp": "sp__A"}, [to_S]) is None
    assert _nearest_without_floating_parts(g, groups, to_S, [to_S]) is None
    Pt, _ = s._seed_state()
    assert Pt["A"] > Pt["S"]  # what the guess would ask for
    assert _from_the_guess(s, groups, to_S, {"sp": set()}) == to_S


@pytest.mark.parametrize("reference", ["A", "B"])
def test_given_flows_that_agree_still_solve(reference: str) -> None:
    """5 g/s in, 1 g/s of it out through B by a sink: no reference sets the
    pressure everywhere, but the flows agree, and a solve finds one."""
    g = FlowNetwork()
    g.add_node(MassFlowBoundary("in", m_dot=5.0e-3, Tt=300.0, Y=AIR))
    g.add_node(PressureBoundary("out", Pt=1.0e5, Tt=300.0, Y=AIR))
    g.add_node(MassFlowBoundary("sink", m_dot=1.0e-3, Tt=300.0, Y=AIR))
    for n, to in (("A", "out"), ("B", "sink")):
        g.add_node(PlenumNode(n))
        g.add_element(OrificeElement(f"e_{n}", n, to, Cd=0.8, diameter=0.01, correlation="fixed"))
    FlowSplitter("sp", "in", {"A": 0.8, "B": 0.2}, reference=reference).add_to(g)
    _, r = _solve(g)
    assert r["__success__"], r["__message__"]
    assert r["e_A.m_dot"] == pytest.approx(4.0e-3, rel=1e-9)


@pytest.mark.parametrize("reference", ["rec", "vent"])
def test_a_loop_with_a_compressor_sets_its_own_pressure(reference: str) -> None:
    """Half of a given flow runs through an orifice and a compressor back to the
    inlet: at that flow the orifice takes what the compressor gives, at one
    pressure. No pressure boundary touches that part of the network with
    ``rec`` open, and it is the one reference that holds."""
    g = FlowNetwork()
    g.add_node(MassFlowBoundary("in", m_dot=0.02, Tt=300.0, Y=AIR))
    g.add_node(PressureBoundary("out", Pt=1.0e5, Tt=300.0, Y=AIR))
    for n in ("rec", "vent", "m"):
        g.add_node(PlenumNode(n))
    for eid, a, b, d in (("r", "rec", "m", 0.01), ("v", "vent", "out", 0.03)):
        hole = OrificeElement(eid, a, b, Cd=0.7, diameter=d, correlation="fixed")
        hole.in_pipe = False
        g.add_element(hole)
    g.add_element(CompressorElement("c", "m", "in", pressure_ratio=1.3, eta_is=0.8))
    FlowSplitter("sp", "in", {"rec": 0.5, "vent": 0.5}, reference=reference).add_to(g)
    _, r = _solve(g)
    assert r["__success__"], r["__message__"]
    assert r["__reference_swaps__"]["sp"]["reference"] == "rec"
    assert r["r.m_dot"] == pytest.approx(0.02, rel=1e-9)
    assert r["in.Pt"] > 1.5e5


def _two_on_one_inlet(references: tuple[str, str], header: float = 0.012) -> FlowNetwork:
    """Two splitters on one inlet that both feed the header H. With H open in
    both, two connections without a loss run side by side, which the network
    refuses."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("res", Pt=1.5e5, Tt=300.0, Y=AIR))
    g.add_node(PressureBoundary("out", Pt=1.0e5, Tt=300.0, Y=AIR))
    for n in ("in", "H", "o1", "o2"):
        g.add_node(PlenumNode(n))
    for eid, a, b, d in (
        ("f", "res", "in", 0.015),
        ("h", "H", "out", header),
        ("e1", "o1", "out", 0.012),
        ("e2", "o2", "out", 0.012),
    ):
        hole = OrificeElement(eid, a, b, Cd=0.7, diameter=d, correlation="fixed")
        hole.in_pipe = False
        g.add_element(hole)
    FlowSplitter("s1", "in", {"H": 0.5, "o1": 0.5}, reference=references[0]).add_to(g)
    FlowSplitter("s2", "in", {"H": 0.4, "o2": 0.6}, reference=references[1]).add_to(g)
    return g


@pytest.mark.parametrize("references", [("H", "o2"), ("o1", "H")])
def test_a_set_the_network_refuses_is_a_failed_one(references: tuple[str, str]) -> None:
    """The guess asks for H in both, which raises; the set given solves."""
    g = _two_on_one_inlet(references)
    _, r = _solve(g)
    assert r["__success__"], r["__message__"]
    assert [e.to_node for e in g.elements.values() if _is_reference(e)] == list(references)


def test_a_set_given_that_the_network_refuses_raises() -> None:
    """As without a search, and the references are left as given."""
    g = _two_on_one_inlet(("H", "H"), header=0.004)
    with pytest.raises(ValueError, match="validation failed"):
        _solve(g)
    assert [e.to_node for e in g.elements.values() if _is_reference(e)] == ["H", "H"]


def test_a_fixed_splitters_valve_cuts_the_network_too() -> None:
    """The metered outlet of a splitter that is not searched passes no
    pressure either: behind it X has none, and A into X must be open."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("res", Pt=1.5e5, Tt=300.0, Y=AIR))
    g.add_node(PressureBoundary("out", Pt=1.0e5, Tt=300.0, Y=AIR))
    g.add_node(MassFlowBoundary("sink", m_dot=5.0e-3, Tt=300.0, Y=AIR))
    for n in ("A", "B", "C", "D", "X"):
        g.add_node(PlenumNode(n))
    for a, b in (("A", "X"), ("C", "X"), ("X", "sink"), ("B", "out"), ("D", "out")):
        g.add_element(OrificeElement(f"e_{a}", a, b, Cd=0.7, diameter=0.01, correlation="fixed"))
    FlowSplitter("auto", "res", {"A": 0.5, "B": 0.5}, reference="B").add_to(g)
    FlowSplitter("fixed", "res", {"C": 0.5, "D": 0.5}, reference="D", auto_reference=False).add_to(
        g
    )
    groups = auto_reference_groups(g)
    assert list(groups) == ["auto"]
    found = _nearest_without_floating_parts(g, groups, _references(groups), [])
    assert found == {"auto": "auto__A"}


def _script(monkeypatch: pytest.MonkeyPatch, results: dict[str, dict]) -> list[tuple]:
    """Replace the solve by a table {reference node: result}; returns the log
    of (reference node, x0 given, other_starts on)."""
    log: list[tuple] = []

    def solve(solver: NetworkSolver, kw: dict) -> tuple[dict, list]:
        ref = next(e.to_node for e in solver.network.elements.values() if _is_reference(e))
        log.append((ref, kw["x0"] is not None, solver.other_starts is not None))
        base = {"__success__": False, "__converged__": False, "__message__": ref}
        return {**base, **results.get(ref, {})}, []

    monkeypatch.setattr(flow_splitter, "_attempt", solve)
    return log


def _refused(at: list[str], pumping: str) -> dict:
    """A root refused at elements ``at``, the outlet ``pumping`` above the inlet."""
    Pt = {f"{n}.Pt": 1.0e5 for n in ("in", "A", "S", *PATHS)} | {f"{pumping}.Pt": 2.0e5}
    flows = {f"sp__{n}.m_dot": 1.0 for n in ("A", "S", *PATHS)}
    more = {"__converged__": True, "__second_law_failures__": at, "__x_solution__": [0.0]}
    return {**Pt, **flows, **more}


@pytest.mark.parametrize("at", [["e_x"], ["e_x", "sp__o2"]])
def test_a_root_refused_for_something_else_ends_the_search(
    monkeypatch: pytest.MonkeyPatch, at: list[str]
) -> None:
    """Only a stall, or a pump alone, leaves the reference open. A root the
    second law refuses at another element too is the network's own."""
    log = _script(monkeypatch, {"o1": _refused(at, pumping="o2")})
    _solve(_network("mass", reference="o1")[0])
    assert log == [("o1", False, False)]


def test_a_set_with_a_floating_part_comes_later(monkeypatch: pytest.MonkeyPatch) -> None:
    """S into a sink leaves A no choice, mostly. Where S does not hold, A is
    solved after all: because it was given, or because the root asks for it,
    and then also from that root. A node the pump feeds is refused with it."""
    log = _script(monkeypatch, {"S": _refused(["e_x"], pumping="A")})
    _solve(_into_a_sink(1.2e5, "A"))
    assert log == [("S", False, False), ("A", False, False)]
    log = _script(monkeypatch, {"S": _refused(["sp__A", "A"], pumping="A")})
    _solve(_into_a_sink(1.2e5, "S"))
    assert log == [("S", False, False), ("A", False, False), ("A", True, False)]


def test_the_order_of_the_solves(monkeypatch: pytest.MonkeyPatch) -> None:
    """The solver's rescues wait until each outlet had a plain solve, then the
    guess's reference gets them and the one given. A start x0 goes to every
    set, the one given first. The settings and the references are put back."""
    log = _script(monkeypatch, {})
    net = _network("mass", reference="o3")[0]
    s = NetworkSolver(net)
    starts = s.other_starts = OtherStarts()
    s._solve_entry()
    plain = [("o1", False, False), ("o3", False, False), ("o2", False, False)]
    assert log == [*plain, ("o1", False, True), ("o3", False, True)]
    log.clear()
    s._solve_entry(x0=[0.0])
    assert log == [("o3", True, False), ("o1", True, False), ("o2", True, False)]
    assert s.other_starts is starts
    assert next(e.to_node for e in net.elements.values() if _is_reference(e)) == "o3"


def test_the_rescues_come_before_the_starts_from_a_refused_root(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    log = _script(monkeypatch, {"S": _refused(["sp__A"], pumping="A")})
    s = NetworkSolver(_into_a_sink(1.2e5, "S"))
    s.other_starts = OtherStarts()
    s._solve_entry()
    plain = [("S", False, False), ("A", False, False)]
    assert log == [*plain, ("S", False, True), ("A", True, False)]


def test_no_rescue_after_a_success(monkeypatch: pytest.MonkeyPatch) -> None:
    log = _script(monkeypatch, {"o3": {"__success__": True, "__converged__": True}})
    s = NetworkSolver(_network("mass", reference="o3")[0])
    s.other_starts = OtherStarts()
    assert s._solve_entry()["__reference_swap_solves__"] == 2
    assert log == [("o1", False, False), ("o3", False, False)]


def test_the_first_solves_limit_is_never_negative(monkeypatch: pytest.MonkeyPatch) -> None:
    """Some of it has passed before the first solve starts."""
    limits = []

    def solve(solver: NetworkSolver, kw: dict) -> tuple[dict, list]:
        limits.append(kw["timeout"])
        return {"__success__": False, "__converged__": False, "__message__": "stalled"}, []

    monkeypatch.setattr(flow_splitter, "_attempt", solve)
    NetworkSolver(_network("mass", reference="o1")[0])._solve_entry(timeout=0.0)
    assert limits == [0.0]


def test_without_time_one_solve_is_made(monkeypatch: pytest.MonkeyPatch) -> None:
    """No limit is too small for the first, and none of the later stages starts
    after it."""
    log = _script(monkeypatch, {"S": _refused(["sp__A"], pumping="A")})
    s = NetworkSolver(_into_a_sink(1.2e5, "S"))
    s.other_starts = OtherStarts()
    r = s._solve_entry(timeout=0.0)
    assert log == [("S", False, False)]
    assert r["__reference_swap_solves__"] == 1


@pytest.mark.parametrize("own_search", [False, True])
def test_a_helper_solver_leaves_the_references_alone(own_search: bool) -> None:
    """The solve without walls builds a solver of its own on the same network.
    Within a search it must not search too: it moved the references, and the
    report named an outlet that was not the open one (#1693)."""
    g = _network("mass", reference="o3")[0]
    s = NetworkSolver(g)
    s._build_x0()
    s._in_reference_swap = not own_search
    x = s._wall_free_seed("hybr", 10.0, True)
    refs = [e.to_node for e in g.elements.values() if _is_reference(e)]
    assert (x is not None, refs) == ((True, ["o1"]) if own_search else (False, ["o3"]))


def test_a_refused_sets_neighbours_are_tried(monkeypatch: pytest.MonkeyPatch) -> None:
    """The refused root of (o1, o2) asks for H in both, which the network does
    not take; H in one of them holds."""
    monkeypatch.setattr(flow_splitter, "_from_the_guess", lambda s, g, refs, b: refs)
    g = _two_on_one_inlet(("o1", "o2"))
    _, r = _solve(g)
    assert r["__success__"], r["__message__"]
    assert [e.to_node for e in g.elements.values() if _is_reference(e)].count("H") == 1


def test_the_refusal_of_a_backwards_splitter_names_the_lowest_outlet() -> None:
    g = FlowNetwork()
    g.add_node(PressureBoundary("in", Pt=0.97e5, Tt=300.0, Y=AIR))
    g.add_node(PressureBoundary("out", Pt=1.0e5, Tt=300.0, Y=AIR))
    for n, d in (("A", 0.006), ("B", 0.01)):
        g.add_node(PlenumNode(n))
        g.add_element(OrificeElement(f"e_{n}", n, "out", Cd=0.7, diameter=d, correlation="fixed"))
    FlowSplitter("sp", "in", {"A": 0.5, "B": 0.5}, reference="B", auto_reference=False).add_to(g)
    _, r = _solve(g)
    assert not r["__success__"]
    assert "The reference outlet 'B' is not the lowest; make 'A' the reference" in r["__message__"]


def test_what_sets_the_pressure_behind_an_outlet() -> None:
    """A path back to the inlet does, also where only the reference's path sets
    the inlet's pressure; a closed orifice to a boundary does not."""

    def required(extra: OrificeElement | None, Pt: float | None = 1.2e5) -> str:
        g = _into_a_sink(Pt, "A")
        if extra is not None:
            g.add_element(extra)
        g.resolve_all_topology()
        groups = auto_reference_groups(g)
        return _nearest_without_floating_parts(g, groups, _references(groups), [])["sp"]

    def hole(a: str, b: str, diameter: float) -> OrificeElement:
        return OrificeElement("x", a, b, Cd=0.8, diameter=diameter, correlation="fixed")

    assert required(None) == "sp__S"
    assert required(hole("in", "S", 0.005)) == "sp__A"
    assert required(hole("in", "S", 0.005), Pt=None) == "sp__A"
    assert required(hole("S", "out", 0.005)) == "sp__A"
    assert required(hole("S", "out", 0.0)) == "sp__S"


def test_a_required_inner_reference_can_require_the_outer_one() -> None:
    """The inner splitter's d ends in a sink and must be its reference; then
    nothing sets the pressure at its inlet, and the outer outlet that feeds it
    must be the reference too."""
    g = _nested((0.5, 0.5), {"a": 0.01, "c": 0.01}, ("a", "c"), feed=0.02, supply=1.4e5)
    g.add_node(MassFlowBoundary("sink", m_dot=1.0e-3, Tt=300.0, Y=AIR))
    g.add_element(OrificeElement("e_d", "d", "sink", Cd=0.7, diameter=0.01, correlation="fixed"))
    _, r = _solve(g)
    assert r["__success__"], r["__message__"]
    assert r["__reference_swap_solves__"] == 1
    swaps = r["__reference_swaps__"]
    assert (swaps["outer"]["reference"], swaps["inner"]["reference"]) == ("b", "d")
    assert r["e_a.m_dot"] == pytest.approx(2.0e-3, rel=1e-9)


def _into_a_chamber(reference: str) -> FlowNetwork:
    """A supply at 1.05 bar split to a merge chamber's main inlet, to B, whose
    jet joins in that chamber, and to C, a pipe of its own."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("in", Pt=1.05e5, Tt=900.0, Y=AIR))
    g.add_node(PressureBoundary("out", Pt=1.0e5, Tt=300.0, Y=AIR))
    g.add_node(
        MomentumChamberNode("ch", main_inlet="sp__ch", area=1.717e-4, regime="incompressible")
    )
    g.add_node(PlenumNode("B"))
    g.add_node(PlenumNode("C"))
    jet = OrificeElement("b", "B", "ch", Cd=0.8, diameter=8.92e-3, correlation="fixed")
    jet.in_pipe = False
    g.add_element(jet)
    g.add_element(
        ChannelElement(
            "c", "C", "out", length=1.0, diameter=0.014, roughness=1e-6, regime="compressible"
        )
    )
    g.add_element(ChannelElement("tail", "ch", "out", length=0.592, diameter=0.02, roughness=1e-6))
    FlowSplitter("sp", "in", {"ch": 0.76, "B": 0.12, "C": 0.12}, reference=reference).add_to(g)
    return g


def test_after_a_stall_the_other_references_are_tried() -> None:
    """With B as the reference the solve stalls where no outlet shows a pump.
    The search used to end there; it goes on with the other outlets (#1692)."""
    net = _into_a_chamber("B")
    _, r = _solve(net)
    assert r["__success__"], r["__message__"]
    assert r["__reference_swaps__"]["sp"] == {
        "reference": "ch",
        "start": "B",
        "swapped_from": ["B"],
    }
    assert r["__reference_swap_solves__"] == 2
    assert net.elements["sp__ch"].reference


@pytest.mark.parametrize("reference", ["ch", "B"])
def test_a_given_reference_that_holds_is_kept(reference: str) -> None:
    """A stream enters a merge chamber below the node's total pressure, so two
    references can hold there, each with a solution of its own. The guess does
    not see that difference and leaves the given one alone (#1692)."""
    g = FlowNetwork()
    for n, Pt, Tt in (("in", 1.2e5, 300.0), ("side", 1.305e5, 900.0), ("out", 1.0e5, 300.0)):
        g.add_node(PressureBoundary(n, Pt=Pt, Tt=Tt, Y=AIR))
    g.add_node(
        MomentumChamberNode("ch", main_inlet="sp__ch", area=1.872e-4, regime="incompressible")
    )
    g.add_node(PlenumNode("B"))
    for eid, a, b, d in (("s", "side", "ch", 6.32e-3), ("b", "B", "out", 1.201e-2)):
        g.add_element(OrificeElement(eid, a, b, Cd=0.8, diameter=d, correlation="fixed"))
    g.add_element(ChannelElement("t", "ch", "out", length=0.75, diameter=0.02, roughness=1e-6))
    FlowSplitter("sp", "in", {"ch": 0.64, "B": 0.36}, reference=reference).add_to(g)
    _, r = _solve(g)
    assert r["__success__"], r["__message__"]
    assert r["__reference_swaps__"]["sp"]["reference"] == reference
    assert r["__reference_swap_solves__"] == 1


def test_of_two_equal_paths_the_given_one_stays() -> None:
    """Outlets that need the same differ by rounding: no reason to move."""
    paths = {"a": 0.006, "c": 0.0047, "d": 0.0047}
    net = _nested((0.3, 0.5), paths, ("b", "d"))
    Pt, _ = NetworkSolver(net)._seed_state()
    assert Pt["c"] == pytest.approx(Pt["d"], rel=1e-12)
    _, r = _solve(net)
    assert r["__success__"], r["__message__"]
    assert r["__reference_swaps__"]["inner"]["swapped_from"] == []


def test_a_given_start_keeps_the_given_reference_first() -> None:
    """With x0 the solve goes from there, not from the guess."""
    s, right = _solve(_network("mass", reference="o1")[0])
    s2 = NetworkSolver(_network("mass", reference="o3")[0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s2.solve(x0=right["__x_solution__"])
    assert r["__success__"], r["__message__"]
    assert r["__reference_swap_solves__"] == 2


def test_references_are_restored_when_every_one_stalls(monkeypatch: pytest.MonkeyPatch) -> None:
    """Each outlet is tried once, and the network is left as it was given."""
    tried = []

    def stall(solver: NetworkSolver, kw: dict) -> tuple[dict, list]:
        tried.append([e.to_node for e in solver.network.elements.values() if _is_reference(e)])
        return {"__success__": False, "__converged__": False, "__message__": "stalled"}, []

    monkeypatch.setattr(flow_splitter, "_attempt", stall)
    net = _into_a_chamber("B")
    _, r = _solve(net)
    assert tried == [["B"], ["ch"], ["C"]]
    assert r["__reference_swap_solves__"] == 3
    assert [e.id for e in net.elements.values() if _is_reference(e)] == ["sp__B"]


def _is_reference(e: object) -> bool:
    return isinstance(e, SplitterOutletElement) and e.reference


@pytest.mark.parametrize("guess", [True, False])
def test_a_splitter_run_backwards_opens_its_lowest_outlet(guess: bool) -> None:
    """With the flow back into the inlet a valve throttles an outlet that is
    above the inlet, so the open one is the lowest: here A behind the smaller
    orifice. The highest was taken, which was the wrong one given, and the
    network was refused."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("in", Pt=0.97e5, Tt=300.0, Y=AIR))
    g.add_node(PressureBoundary("out", Pt=1.0e5, Tt=300.0, Y=AIR))
    for n, d in (("A", 0.006), ("B", 0.01)):
        g.add_node(PlenumNode(n))
        g.add_element(OrificeElement(f"e_{n}", n, "out", Cd=0.7, diameter=d, correlation="fixed"))
    FlowSplitter("sp", "in", {"A": 0.5, "B": 0.5}, reference="B").add_to(g)
    _, r = _solve(g, guess=guess)
    assert r["__success__"], r["__message__"]
    assert r["__reference_swaps__"]["sp"]["reference"] == "A"
    assert r["sp__A.m_dot"] < 0.0
    assert r["B.Pt"] > r["in.Pt"]
    assert r["__reference_swap_solves__"] == (1 if guess else 2)


@pytest.mark.parametrize("given", [("x", "x"), ("x", "o"), ("o", "x"), ("o", "o")])
def test_two_splitters_into_one_header(given: tuple[str, str]) -> None:
    """Splitters A and B on supplies of their own, each to 1 bar (o) and into
    a header (x) that ends in a given flow. Which one feeds the header at the
    header's pressure cannot be told ahead, and with a wrong reference a
    splitter can run backwards at the refused root though it does not in the
    solution: the same one is found from every start."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("out", Pt=1.0e5, Tt=300.0, Y=AIR))
    g.add_node(PlenumNode("X"))
    g.add_node(MassFlowBoundary("sink", m_dot=0.02219, Tt=300.0, Y=AIR))

    def hole(eid: str, a: str, b: str, d: float) -> None:
        e = OrificeElement(eid, a, b, Cd=0.7, diameter=d, correlation="fixed")
        e.in_pipe = False
        g.add_element(e)

    hole("s", "X", "sink", 0.02)
    for k, Pt, feed, out, header, f, ref in (
        ("A", 2.3791e5, 0.01137, 0.01012, 0.01002, 0.747, given[0]),
        ("B", 1.77623e5, 0.01959, 0.00818, 0.0112, 0.727, given[1]),
    ):
        g.add_node(PressureBoundary(f"res{k}", Pt=Pt, Tt=300.0, Y=AIR))
        for n in (f"in{k}", f"{k}x", f"{k}o"):
            g.add_node(PlenumNode(n))
        hole(f"f{k}", f"res{k}", f"in{k}", feed)
        hole(f"e{k}", f"{k}o", "out", out)
        hole(f"h{k}", f"{k}x", "X", header)
        FlowSplitter(k, f"in{k}", {f"{k}x": f, f"{k}o": 1.0 - f}, reference=k + ref).add_to(g)
    _, r = _solve(g)
    assert r["__success__"], r["__message__"]
    swaps = r["__reference_swaps__"]
    assert (swaps["A"]["reference"], swaps["B"]["reference"]) == ("Ax", "Bx")


def test_after_a_failed_cold_start_the_refused_root_is_the_start(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The next references are solved cold, and from the refused root only
    where that fails."""
    starts = []
    real = flow_splitter._attempt

    def second_cold_fails(solver: NetworkSolver, kw: dict) -> tuple[dict, list]:
        starts.append(kw["x0"])
        if len(starts) == 2:
            return {"__success__": False, "__converged__": False, "__message__": "no"}, []
        return real(solver, kw)

    monkeypatch.setattr(flow_splitter, "_attempt", second_cold_fails)
    monkeypatch.setattr(flow_splitter, "_from_the_guess", lambda s, g, refs, b: refs)
    _, r = _solve(_network("mass", reference="o3")[0])
    assert r["__success__"], r["__message__"]
    assert [x is None for x in starts] == [True, True, False]
    assert r["__reference_swap_solves__"] == 3


def test_a_stall_without_time_left_ends_the_search(monkeypatch: pytest.MonkeyPatch) -> None:
    """The timeout is the whole search's."""
    limits = []

    def slow(solver: NetworkSolver, kw: dict) -> tuple[dict, list]:
        limits.append(kw["timeout"])
        time.sleep(0.03)
        return {"__success__": False, "__converged__": False, "__message__": "stalled"}, []

    monkeypatch.setattr(flow_splitter, "_attempt", slow)
    net = _into_a_chamber("B")
    r = NetworkSolver(net).solve(timeout=0.05)
    assert not r["__success__"]
    assert r["__reference_swap_solves__"] == 2
    assert 0.0 < limits[1] < 0.03
    assert net.elements["sp__B"].reference


def test_without_success_from_the_guess_the_given_reference_counts(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A guess that picks a reference that stalls costs a solve, no more: the
    given one is solved after it, and the report names no swap."""
    monkeypatch.setattr(
        flow_splitter,
        "_from_the_guess",
        lambda *args: {"sp": "sp__B"},
    )
    net = _into_a_chamber("ch")
    _, r = _solve(net)
    assert r["__success__"], r["__message__"]
    assert r["__reference_swap_solves__"] == 2
    assert r["__reference_swaps__"]["sp"] == {
        "reference": "ch",
        "start": "ch",
        "swapped_from": [],
    }
    assert net.elements["sp__ch"].reference


def test_no_feasible_reference_is_refused_with_the_swaps_tried() -> None:
    """One outlet ends above the supply's pressure: with it as the reference
    the supply runs backwards and the other valve pumps; with the other, it
    pumps. The first refusal is returned, its reference restored, the swap
    tried listed, and the outlet to make the reference still named."""
    net = FlowNetwork()
    net.add_node(PressureBoundary("res", Pt=1.5e5, Tt=300.0, Y=AIR))
    net.add_node(PlenumNode("in"))
    net.add_element(OrificeElement("feed", "res", "in", diameter=0.02, Cd=0.8, correlation="fixed"))
    net.add_node(PressureBoundary("hi", Pt=2.0e5, Tt=300.0, Y=AIR))
    net.add_node(PressureBoundary("lo", Pt=1.0e5, Tt=300.0, Y=AIR))
    FlowSplitter("sp", "in", {"hi": 0.5, "lo": None}).add_to(net)
    _, r = _solve(net)
    assert not r["__success__"]
    assert "found no feasible reference (tried 'sp': lo, hi)" in r["__message__"]
    assert "make 'hi' the reference" in r["__message__"]
    assert r["__reference_swaps__"]["sp"]["reference"] == "lo"
    assert r["__reference_swap_solves__"] >= 2
    assert net.elements["sp__lo"].reference and not net.elements["sp__hi"].reference


# --- the network round trip --------------------------------------------------


def test_to_dict_round_trips_the_splitter() -> None:
    net, _ = _network("pressure")
    _, a = _solve(net)
    _, b = _solve(FlowNetwork.from_dict(net.to_dict()))
    assert a["__success__"] and b["__success__"]
    for o in PATHS:
        assert b[f"sp__{o}.m_dot"] == pytest.approx(a[f"sp__{o}.m_dot"], rel=1e-12)


# --- the C3X coolant supply through one splitter ------------------------------


def _c3x() -> ModuleType:
    path = Path(__file__).resolve().parents[1] / "examples" / "papers" / "hylton1983_c3x_vane.py"
    spec = importlib.util.spec_from_file_location("c3x_for_splitter_903", path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def _c3x_coolant(mod: ModuleType, split: str | None) -> tuple[FlowNetwork, dict[str, float]]:
    """The C3X example's 19 coolant paths (each segment's share of its hole,
    a compressible channel to the hole exit plenum) at one supply
    temperature: fed per path by its own MassFlowBoundary (``split`` None,
    as the example), or from ONE supply of the summed flow through a
    splitter at the paths' fractions, ``split`` its reference."""
    run = mod.TUNE_RUN
    holes = mod.coolant(run)
    paths = {}
    for g in mod.segments(run):
        h = holes[g["hole"]]
        paths[f"c{g['hole']}_{g['id']}"] = (g["f"] * h["m_dot"], g["f"], h["D"])
    total = sum(m for m, _, _ in paths.values())
    T = sum(holes[i]["T_avg"] * holes[i]["m_dot"] for i in holes) / sum(
        holes[i]["m_dot"] for i in holes
    )
    Y = mod._air()
    net = FlowNetwork()
    if split is not None:
        net.add_node(MassFlowBoundary("coolant", m_dot=total, Tt=T, Y=Y))
    for c, (m, f, D) in paths.items():
        if split is None:
            net.add_node(MassFlowBoundary(f"{c}_in", m_dot=m, Tt=T, Y=Y))
        else:
            net.add_node(PlenumNode(f"{c}_in"))
        net.add_node(PressureBoundary(f"{c}_out", Pt=mod.P_COOLANT_EXIT, Tt=T, Y=Y))
        net.add_element(
            ChannelElement(
                c,
                from_node=f"{c}_in",
                to_node=f"{c}_out",
                length=mod.SPAN,
                diameter=D * math.sqrt(f),
                Dh=D,
                roughness=0.0,
                regime="compressible",
            )
        )
    if split is not None:
        FlowSplitter(
            "split",
            "coolant",
            {f"{c}_in": m / total for c, (m, _, _) in paths.items()},
            reference=f"{split}_in",
        ).add_to(net)
    return net, {c: m for c, (m, _, _) in paths.items()}


def test_the_c3x_coolant_through_one_splitter_gives_the_per_hole_flows() -> None:
    """One supply and a splitter at the measured fractions reproduce the
    example's per-path flows and the pressures its per-path boundaries float
    to, to solver precision; the reference is the path needing the most."""
    mod = _c3x()
    net, flows = _c3x_coolant(mod, None)
    _, a = _solve(net)
    assert a["__success__"], a["__message__"]
    worst = max(flows, key=lambda c: a[f"{c}_in.Pt"])
    _, b = _solve(_c3x_coolant(mod, worst)[0])
    assert b["__success__"], b["__message__"]
    assert b["__reference_swap_solves__"] == 1
    # Given the least demanding path instead, the solve takes the same
    # reference from its start guess, and finds the same root.
    easiest = min(flows, key=lambda c: a[f"{c}_in.Pt"])
    _, w = _solve(_c3x_coolant(mod, easiest)[0])
    assert w["__success__"], w["__message__"]
    # The two walls' 8th holes are one path twice: either may be named.
    found = w["__reference_swaps__"]["split"]["reference"]
    assert a[f"{found}.Pt"] == pytest.approx(a[f"{worst}_in.Pt"], rel=1e-9)
    assert w["__reference_swap_solves__"] == 1
    for c in flows:
        assert w[f"{c}_in.Pt"] == pytest.approx(b[f"{c}_in.Pt"], rel=1e-8), c
    assert len(flows) == 19
    for c, m in flows.items():
        assert a[f"{c}.m_dot"] == pytest.approx(m, rel=1e-12), c
        assert b[f"{c}.m_dot"] == pytest.approx(m, rel=1e-10), c
        assert b[f"{c}_in.Pt"] == pytest.approx(a[f"{c}_in.Pt"], rel=1e-8), c
        valve = b["__element_diag__"][f"split__{c}_in"]["valve_dPt"]
        assert valve == pytest.approx(a[f"{worst}_in.Pt"] - a[f"{c}_in.Pt"], rel=1e-7, abs=1e-3)
        assert valve >= -1e-3  # 0 at the reference's twin, of 4e5 Pa
    assert b["coolant.Pt"] == pytest.approx(a[f"{worst}_in.Pt"], rel=1e-8)


# --- the collector: many inlets against a hand balance -----------------------


def _species(**mole: float) -> list[float]:
    X = [0.0] * N_SPECIES
    for name, x in mole.items():
        X[cb.species_index_from_name(name)] = x
    s = sum(X)
    return list(cb.mole_to_mass([v / s for v in X]))


#: (Tt [K], Y, supplied m_dot [kg/s]) of each stream into the collector:
#: ambient air, hot combustion products, warm nitrogen, superheated steam.
STREAMS = [
    (300.0, AIR, 0.30),
    (1900.0, _species(N2=0.72, CO2=0.09, H2O=0.17, O2=0.02), 0.12),
    (800.0, _species(N2=1.0), 0.20),
    (550.0, _species(H2O=1.0), 0.05),
]


def _hand_mix() -> tuple[float, list[float]]:
    """The adiabatic mix by hand: Y = sum m_i Y_i / M, and the Tt that holds
    sum m_i h_i(Tt_i) = M h(Tt, Y) (absolute enthalpies, root by brentq)."""
    M = sum(m for _, _, m in STREAMS)
    Y = [sum(m * y[k] for _, y, m in STREAMS) / M for k in range(N_SPECIES)]
    H = sum(m * float(cb.h_mass(T, cb.mass_to_mole(y))) for T, y, m in STREAMS)
    X = cb.mass_to_mole(Y)
    T = brentq(lambda t: M * float(cb.h_mass(t, X)) - H, 200.0, 3000.0, xtol=1e-12)
    return T, Y


@pytest.mark.parametrize("collector", ["plenum", "merge_chamber"])
def test_a_many_inlet_collector_closes_a_hand_energy_and_species_balance(collector: str) -> None:
    """Four streams 300-1900 K of four compositions, each fed at a fixed flow
    (the first through a duct, the others through orifices) into a plenum or
    a merge chamber (the duct its main inlet, the others side streams), out
    through a duct to ambient."""
    net = FlowNetwork()
    main = "f0"
    if collector == "plenum":
        net.add_node(PlenumNode("mix"))
    else:
        net.add_node(MomentumChamberNode("mix", main_inlet=main))
    for i, (T, Y, m) in enumerate(STREAMS):
        net.add_node(MassFlowBoundary(f"s{i}", m_dot=m, Tt=T, Y=Y))
        if f"f{i}" == main:
            # The main inlet: a duct of the chamber's bore.
            net.add_element(
                ChannelElement(main, f"s{i}", "mix", length=0.5, diameter=0.1, roughness=0.0)
            )
            continue
        net.add_element(
            OrificeElement(f"f{i}", f"s{i}", "mix", diameter=0.03, Cd=0.7, correlation="fixed")
        )
    net.add_node(PressureBoundary("amb", Pt=1.0e5, Tt=300.0, Y=AIR))
    net.add_element(ChannelElement("out", "mix", "amb", length=0.5, diameter=0.1, roughness=0.0))
    _, r = _solve(net)
    assert r["__success__"], r["__message__"]
    T, Y = _hand_mix()
    assert r["mix.Tt"] == pytest.approx(T, rel=1e-9)
    for k in range(N_SPECIES):
        assert r[f"mix.Y[{k}]"] == pytest.approx(Y[k], abs=1e-12), cb.species_name(k)
    assert r["out.m_dot"] == pytest.approx(sum(m for _, _, m in STREAMS), rel=1e-12)
    led = r["__ledger__"]
    assert abs(led["energy_closure_rel"]) < 1e-10
    assert abs(led["mass_closure_rel"]) < 1e-12


def test_a_stalled_first_solve_also_moves_the_reference() -> None:
    """A wrong reference can stall a solve before it reaches the refused root
    (stress splitter seed 9, incompressible, fixed supply flow, the least
    demanding path as reference). The best iterate already shows the metered
    outlets flowing against their drop; the reference moves as at a root, and
    the second solve succeeds. The cold start holds the split since #1679 and
    no longer stalls, so the start is given: the outlets as open connections,
    every branch at the flow its own resistance takes."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "stress"))
    from networks import FAMILIES

    net, _ = FAMILIES["splitter"](9)
    outs = [e for e in net.elements.values() if isinstance(e, SplitterOutletElement)]
    need = {
        e.id: net.get_downstream_elements(e.to_node)[0]._seed_resistance(1.2, 1e5, 0.1)
        * e.fraction**2
        for e in outs
    }
    easiest = min(need, key=lambda k: need[k])
    for e in outs:
        e.reference = e.id == easiest
    s = NetworkSolver(net)
    s._build_x0()
    unsplit, _ = FAMILIES["splitter"](9)
    for e in outs:
        unsplit.elements[e.id] = LosslessConnectionElement(e.id, e.from_node, e.to_node)
    start = NetworkSolver(unsplit)
    x0 = start._build_x0()
    assert start.unknown_names == s.unknown_names
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s._in_reference_swap = True  # the plain solve, no swap: it stalls
        stalled = s.solve(x0=x0)
        s._in_reference_swap = False
        r = s.solve(x0=x0)
    assert not stalled["__converged__"]
    assert r["__success__"], r["__message__"]
    assert r["__reference_swaps__"]["sp"]["swapped_from"] == [net.elements[easiest].to_node]
