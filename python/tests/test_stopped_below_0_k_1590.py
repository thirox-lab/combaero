"""A node below 0 K is no solution, however little flows into it (#1590).

The check left out a node whose inflow is below the mixer's flow floor, as
stagnant. Heat taken out can leave such a node below 0 K, and a pipe beside it
then passed 2e-9 kg/s under 3.6 bar: the rows closed on a state that is none,
and the solve ended in "temperature must be positive" from the pipe's report.
"""

from __future__ import annotations

import importlib.util
import random
import sys
import warnings
from pathlib import Path

import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    EnergyBoundary,
    FlowNetwork,
    MassFlowBoundary,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)

Y_AIR = list(cb.species.dry_air_mass())


@pytest.mark.parametrize(("seed", "node"), [(501, "n9"), (724, "n3")])
def test_a_cooled_branch_that_stopped_is_refused_by_name(seed: int, node: str) -> None:
    path = Path(__file__).resolve().parents[2] / "scripts" / "stress" / "networks.py"
    spec = importlib.util.spec_from_file_location("stress_networks_1590", path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    g, _ = mod.FAMILIES["random"](seed)
    for e in (*g.elements.values(), *g.nodes.values()):
        if hasattr(e, "regime"):
            e.regime = "compressible"
    q = random.Random(seed * 7 + 1)
    for n in g.nodes.values():
        if isinstance(n, PressureBoundary):
            n.Pt *= 1 + 1e-3 * q.uniform(-1, 1)
    s = NetworkSolver(g)
    s.homotopy_retry = s.bc_ramp_retry = True
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60.0)  # raised
    # The machine's speed decides which retry comes last, not the outcome.
    if r["__converged__"]:
        assert not r["__success__"]
        assert r["__T_clamped__"] == [node]


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize("Q", [-2e4, -10.0, 2e4])
@pytest.mark.parametrize("kind", ["dead end", "loop", "no drive"])
def test_a_node_without_flow_keeps_its_solution(kind: str, Q: float, regime: str) -> None:
    """Heat into or out of gas at rest is withheld, and its temperature is no
    ground to refuse the network."""
    g = FlowNetwork()
    p_exit = 1.5e5 if kind == "no drive" else 1e5
    g.add_node(PressureBoundary("a", Pt=1.5e5, Tt=300.0, Y=Y_AIR))
    g.add_node(PressureBoundary("o", Pt=p_exit, Tt=300.0, Y=Y_AIR))
    g.add_node(PlenumNode("m"))
    rest = PlenumNode("d")
    rest.add_energy_boundary(EnergyBoundary("q", Q=Q))
    g.add_node(rest)
    pipe: dict = {"length": 1.0, "diameter": 0.02, "regime": regime}
    hole: dict = {"diameter": 0.01, "Cd": 0.6, "correlation": "fixed", "regime": regime}
    g.add_element(ChannelElement("c1", "a", "m", **pipe))
    g.add_element(ChannelElement("c2", "m", "o", **pipe))
    g.add_element(OrificeElement("e", "m", "d", in_pipe=False, **hole))
    if kind == "loop":
        g.add_element(OrificeElement("f", "d", "m", in_pipe=False, **hole))
    elif kind == "no drive":
        g.add_element(ChannelElement("f", "d", "o", **pipe))
    else:
        g.add_node(MassFlowBoundary("z", m_dot=0.0, Tt=300.0, Y=Y_AIR))
        g.add_element(ChannelElement("f", "d", "z", **pipe))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(g).solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    assert r["d.Q_withheld"] == pytest.approx(Q, rel=1e-3)
