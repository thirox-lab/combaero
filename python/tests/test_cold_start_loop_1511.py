"""The cold start of a loop whose compressor no chain of fixed pressures
reaches (#1511), and the energy ledger of a closed loop.

#1451's loop: a tank holds the pressure of N1 -> compressor -> N2 -> channel
-> N3 -> orifice -> N1 through an orifice into N1, and N3 is cooled. The
resistance-network seed gave up on a compressor neither of whose ends a chain
fixes, so the start took the propagated flows, 7.2e-4 kg/s at every load,
whatever the compressor's pressure rise: the roots run 0.036 kg/s (-20 W) to
0.0053 kg/s (-130 W). Cooled at that flow the loop fell below 0 K at -150 W
and beyond, and the start could not be evaluated.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from test_recirculation_tear_1451 import _loop

import combaero as cb
from combaero.network import (
    CompressorElement,
    FlowNetwork,
    NetworkSolver,
    PlenumNode,
    PressureBoundary,
    TurbineElement,
)
from combaero.network.components import MassFlowBoundary, OrificeElement

_AIR = list(cb.mole_to_mass(cb.species.dry_air()))


@pytest.mark.parametrize("Q", [-20.0, -130.0, -160.0])
def test_the_start_drives_the_loop_by_its_compressor(Q: float) -> None:
    """The compressor is a pressure-ratio row of the seed's network: the
    start's loop flow is its rise against the loop's losses (0.0115 kg/s at
    the seed's 300 K), the tank feed carries none, and the start can be
    evaluated at every load (it could not from -150 W)."""
    s = NetworkSolver(_loop(Q))
    start = s._build_x0()  # noqa: SLF001
    x0 = dict(zip(s.unknown_names, start, strict=True))
    assert x0["c.m_dot"] == pytest.approx(x0["r.m_dot"], rel=1e-9)
    assert 3e-3 < x0["c.m_dot"] < 0.05
    assert abs(x0["et.m_dot"]) < 1e-9 * x0["c.m_dot"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        F = s._residuals(np.array(list(x0.values())))  # noqa: SLF001
    assert np.all(np.isfinite(F))


def test_a_closed_loop_root_is_not_refused_by_its_ledger() -> None:
    """With no stream crossing the boundary the ledger's energy scale fell to
    1 W while the cooler and the compressor each move 100 W: a root closing to
    1.7e-6 W (1.7e-8 of that) was refused as inconsistent. The scale now
    counts each heat and work term by its size."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(_loop(-100.0)).solve(timeout=60)
    assert r["__success__"], r["__message__"]
    led = r["__ledger__"]
    scale = abs(led["Q_given"]) + abs(led["W_shaft"])
    assert led["energy_closure"] != 0.0  # else the scale check below binds nothing
    assert led["energy_closure_rel"] == pytest.approx(
        led["energy_closure"] / scale, rel=1e-12, abs=0.0
    )


def _orf(eid: str, a: str, b: str, d: float = 0.05) -> OrificeElement:
    return OrificeElement(eid, a, b, diameter=d, Cd=0.8, correlation="fixed", in_pipe=False)


def _machine_between(machine: str, PR: float) -> FlowNetwork:
    """A compressor fed by a mass flow into 2 bar, or a turbine from 10 bar
    and 1400 K into a mass-flow sink: neither end of the machine is a pressure
    boundary, so the seed holds it as a ratio row (#1517 review)."""
    g = FlowNetwork()
    g.add_node(PlenumNode("a"))
    g.add_node(PlenumNode("b"))
    if machine == "compressor":
        g.add_node(MassFlowBoundary("in", m_dot=0.5, Tt=300.0, Y=_AIR))
        g.add_node(PressureBoundary("out", Pt=2e5, Tt=300.0, Y=_AIR))
        g.add_element(CompressorElement("m", "a", "b", PR, eta_poly=0.9))
    else:
        g.add_node(PressureBoundary("in", Pt=1e6, Tt=1400.0, Y=_AIR))
        g.add_node(MassFlowBoundary("out", m_dot=0.5, Tt=1400.0, Y=_AIR))
        g.add_element(TurbineElement("m", "a", "b", PR, eta_poly=0.9))
    g.add_element(_orf("o1", "in", "a"))
    g.add_element(_orf("o2", "b", "out"))
    return g


@pytest.mark.parametrize(("machine", "PR"), [("compressor", 10.0), ("turbine", 4.0)])
def test_a_loose_machine_keeps_its_ratio_in_the_seed(machine: str, PR: float) -> None:
    """The seed's start holds the machine's ratio, Pt_b = factor Pt_a, and
    starts near the root. Two ways it did not (#1517 review): the positivity
    floor (half the lowest boundary pressure) lifted a PR-10 compressor's
    inlet, starting F at 7.8e5 against main's 0.64, now 0.17; and a turbine
    left free to switch to a resistance (xi = 1 - 1/PR > 0) became a nearly
    lossless one, starting F at 6.1e5 against 0.1."""
    s = NetworkSolver(_machine_between(machine, PR))
    start = s._build_x0()  # noqa: SLF001
    x0 = dict(zip(s.unknown_names, start, strict=True))
    factor = PR if machine == "compressor" else 1.0 / PR
    assert x0["b.Pt"] == pytest.approx(factor * x0["a.Pt"], rel=1e-9)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        F = np.asarray(s._residuals(np.array(start, dtype=float)))  # noqa: SLF001
    assert np.linalg.norm(F) < 1.0


def test_the_seed_closes_a_loose_machine_chain_exactly() -> None:
    """#1163's Brayton network (intake -> compressor -> combustor with a fuel
    injector -> turbine -> nozzle): neither machine's end is a boundary, so
    the resistance seed supplies the flows. Its flows balance a node only to
    its rounding of pressure differences, which put the injector at -1.1e-8
    kg/s with no fuel and, on an x86 runner, the fuel-fixed stage's start
    1.7e-9 off its held fuel. Each loose machine, and each element leaving a
    pure source, takes its node's exact balance: the injector seeds at
    exactly 0 and the turbine at exactly the compressor's flow."""
    from test_start_is_history_free_1163 import BUILDS

    s = NetworkSolver(BUILDS["brayton"]())
    s._build_x0()  # noqa: SLF001
    seed = s._resistance_network_guess(s._infer_reference_state())  # noqa: SLF001
    assert seed is not None
    flows = seed[1]
    assert flows["inj"] == 0.0
    assert flows["turb"] == flows["comp"] + flows["inj"]
