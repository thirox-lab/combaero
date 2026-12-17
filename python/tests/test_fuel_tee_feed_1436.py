"""A fuel controller whose combustor is fed and drained only through legacy
tees finds its oxidizer (#1436).

The fuel helpers read the combustor's inflows by element ``to_node`` and
``<id>.m_dot``. A ``TeeJunctionElement`` carries ``m_dot_com`` and
``m_dot_branch`` instead, reached by port (``flow_at_node``), and has two
sources, so:
- the oxidizer at the root was never found: the solve reported "gets no
  oxidizer flow at this root" and settled on a rich root (fuel 0.083 kg/s
  against 0.213 kg/s of air) through the fuel-fixed retry's fallback;
- with the air on the tee's branch leg, the source walk (``from_node`` only)
  found no oxidizer source and the start guess refused the network.

They now read the combustor's inflows as the propagation mixes them
(``_node_inflows``), and the source walk follows every source of an element.
The fuel-only path (the start's seeding) is left as it was: counting the
merging tee off it changed the start on premix and junction-merge networks and
lost converged points there (#1441 review).
"""

from __future__ import annotations

import math
import warnings
from typing import Any

import pytest

import combaero as cb
import combaero.network as cbn
from combaero.network import NetworkSolver

T_AIR = 650.0
TARGET = 1500.0


def _net(air_leg: str) -> cbn.FlowNetwork:
    """Air (5 bar, 650 K) and CH4 merge in a tee into the combustor, which a
    branching tee drains to two 4.2 bar outlets. ``air_leg`` is the merging
    tee's leg the air arrives on: "straight" or "branch"."""
    Y_air = list(cb.species.dry_air_mass())
    Y_f = list(cb.species.to_mass(cb.species.pure_species("CH4")))
    g = cbn.FlowNetwork()
    g.add_node(cbn.PressureBoundary("air", Pt=5e5, Tt=T_AIR, Y=Y_air))
    g.add_node(cbn.FuelBoundary("fuel", combustor="burner", Tt_target=TARGET, Tt=300.0, Y=Y_f))
    for n in ("airp", "fuelp", "s", "b"):
        g.add_node(cbn.PlenumNode(n))
    g.add_node(cbn.CombustorNode("burner", method="complete"))
    g.add_node(cbn.PressureBoundary("o1", Pt=4.2e5, Tt=300.0, Y=Y_air))
    g.add_node(cbn.PressureBoundary("o2", Pt=4.2e5, Tt=300.0, Y=Y_air))
    orifice = {"Cd": 0.8, "diameter": 0.03, "correlation": "fixed", "in_pipe": False}
    g.add_element(cbn.OrificeElement("a_in", "air", "airp", **orifice))
    g.add_element(cbn.LosslessConnectionElement("inj", "fuel", "fuelp"))
    tee = {"theta": math.radians(90.0), "F_C": 2e-3, "psi": 1.0}
    straight, branch = ("airp", "fuelp") if air_leg == "straight" else ("fuelp", "airp")
    g.add_element(
        cbn.TeeJunctionElement(
            id="tin", common_node="burner", straight_node=straight, branch_node=branch,
            tee_type="merging", **tee,
        )
    )  # fmt: skip
    g.add_element(
        cbn.TeeJunctionElement(
            id="tout", common_node="burner", straight_node="s", branch_node="b",
            tee_type="branching", **tee,
        )
    )  # fmt: skip
    g.add_element(cbn.OrificeElement("e1", "s", "o1", **orifice))
    g.add_element(cbn.OrificeElement("e2", "b", "o2", **orifice))
    return g


def _solve(air_leg: str) -> tuple[NetworkSolver, dict[str, Any]]:
    solver = NetworkSolver(_net(air_leg))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return solver, solver.solve(timeout=60.0)


@pytest.mark.parametrize("air_leg", ["straight", "branch"])
def test_tee_fed_combustor_burns_the_air_on_its_lean_root(air_leg: str) -> None:
    """The solve converges with nothing caught, and the oxidizer the
    controller reads at the root is the air stream: its flow is the air
    orifice's, at the air's 650 K. The root is lean (the default branch)."""
    solver, r = _solve(air_leg)
    msg = str(r.get("__message__"))
    assert r.get("__converged__"), msg
    assert "no oxidizer" not in msg, msg
    assert not r.get("__caught_exceptions__"), r.get("__caught_exceptions__")
    assert r["burner.Tt"] == pytest.approx(TARGET, rel=1e-6)
    x = r["__x_solution__"]
    streams, _ = solver._fuel_inflows(solver.network.nodes["fuel"], x, solver._last_solve_ctx)  # noqa: SLF001
    assert len(streams) == 1
    m_ox, T_ox, _ = streams[0]
    assert m_ox == pytest.approx(r["a_in.m_dot"], rel=1e-9)
    assert T_ox == pytest.approx(T_AIR, abs=1e-6)
    m_f = math.exp(r["fuel.ln_m_dot"])
    far_stoich = 1.0 / 17.12  # CH4 in dry air, by mass
    assert m_f / m_ox < far_stoich


@pytest.mark.parametrize("air_leg", ["straight", "branch"])
def test_air_on_either_tee_leg_is_an_oxidizer_source(air_leg: str) -> None:
    """The air boundary is an oxidizer source whichever leg of the merging tee
    it arrives on."""
    g = _net(air_leg)
    g.resolve_all_topology()
    solver = NetworkSolver(g)
    fuel = g.nodes["fuel"]
    assert [n.id for n in solver._fuel_oxidizer_sources(fuel)] == ["air"]  # noqa: SLF001


@pytest.mark.parametrize("dump_leg", ["straight", "branch"])
def test_fuel_bypass_through_either_tee_leg_is_refused(dump_leg: str) -> None:
    """A fuel line that splits in a branching tee, one leg to the combustor and
    one to an outlet, sends part of the fuel past it: refused before the solve
    whichever leg the bypass takes. The check followed only the tee's
    ``to_node`` (its straight leg), so a bypass on the branch leg solved to a
    rich root burning an oxidizer at 2259 K (#1441 review)."""
    Y_air = list(cb.species.dry_air_mass())
    Y_f = list(cb.species.to_mass(cb.species.pure_species("CH4")))
    g = cbn.FlowNetwork()
    g.add_node(cbn.PressureBoundary("air", Pt=5e5, Tt=T_AIR, Y=Y_air))
    g.add_node(cbn.FuelBoundary("fuel", combustor="burner", Tt_target=TARGET, Tt=300.0, Y=Y_f))
    for n in ("fuelp", "fs", "fb"):
        g.add_node(cbn.PlenumNode(n))
    g.add_node(cbn.CombustorNode("burner", method="complete"))
    g.add_node(cbn.PressureBoundary("dump", Pt=1e5, Tt=300.0, Y=Y_air))
    g.add_node(cbn.PressureBoundary("out", Pt=4.2e5, Tt=300.0, Y=Y_air))
    orifice = {"Cd": 0.8, "diameter": 0.03, "correlation": "fixed", "in_pipe": False}
    small = dict(orifice, diameter=0.01)
    g.add_element(cbn.OrificeElement("a_in", "air", "burner", **orifice))
    g.add_element(cbn.LosslessConnectionElement("inj", "fuel", "fuelp"))
    g.add_element(
        cbn.TeeJunctionElement(
            id="tf", common_node="fuelp", straight_node="fs", branch_node="fb",
            tee_type="branching", theta=math.radians(90.0), F_C=2e-3, psi=1.0,
        )
    )  # fmt: skip
    to_burner, to_dump = ("fs", "fb") if dump_leg == "branch" else ("fb", "fs")
    g.add_element(cbn.OrificeElement("i_c", to_burner, "burner", **small))
    g.add_element(cbn.OrificeElement("i_d", to_dump, "dump", **small))
    g.add_element(cbn.OrificeElement("e_out", "burner", "out", **orifice))
    with pytest.raises(ValueError, match="without passing 'burner'"):
        g.resolve_all_topology()
