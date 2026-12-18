"""A merge chamber with its side streams is a second-law control volume (#1480).

No element's own volume holds a merge chamber: side streams are booked out at
the chamber static, the main at the main face (#471, #1477), the outlet from
the mixed state. With weak side jets the impulse balance puts the face above
the jets' supply, and the chamber raised the total pressure of the flow
through it unrefused. Reproducer (#1478 review): side jets from 120,100 Pa
through 4 x 43 mm holes at 90 deg into a chamber between a gas duct from
120,130 Pa and a tail to 120,050 Pa, all at 600 K: the root has the duct
reversed and the face at 120,135.5 Pa, above the only inflow's 120,100 Pa;
side + chamber sigma_norm -1.8e-4. The chamber is now its own volume, its
side streams entering at their supply (the holes' own losses included).
"""

from __future__ import annotations

import warnings

import combaero as cb
from combaero.network import (
    ChannelElement,
    FlowNetwork,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PressureBoundary,
)

_Y = list(cb.mole_to_mass(cb.species.dry_air()))


def _pb(name: str, Pt: float) -> PressureBoundary:
    b = PressureBoundary(name)
    b.Pt, b.Tt, b.Y = Pt, 600.0, _Y
    return b


def _weak_jets(d: float, angle: float, p_gas: float, p_exit: float) -> FlowNetwork:
    g = FlowNetwork()
    g.add_node(_pb("side", 120_100.0))
    g.add_node(_pb("gas_in", p_gas))
    g.add_node(_pb("exit", p_exit))
    g.add_node(MomentumChamberNode("ch", main_inlet="duct"))
    g.add_element(ChannelElement("duct", "gas_in", "ch", length=0.2, diameter=0.08))
    g.add_element(ChannelElement("tail", "ch", "exit", length=0.2, diameter=0.08))
    for i in range(4):
        g.add_element(
            OrificeElement(
                f"sj{i}",
                "side",
                "ch",
                Cd=0.95,
                correlation="fixed",
                diameter=d,
                injection_angle_deg=angle,
            )
        )
    return g


def _solve(g: FlowNetwork) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return NetworkSolver(g).solve(timeout=60.0)


def test_a_chamber_raising_total_pressure_is_refused() -> None:
    """Reproducer A: refused at the chamber, every element passing its own
    volume (as on main only the reversed duct, wrongly booked, caught it)."""
    r = _solve(_weak_jets(0.043, 90.0, 120_130.0, 120_050.0))
    assert not r["__success__"]
    assert "ch" in r["__second_law_failures__"]
    v = r["__second_law__"]["ch"]
    assert v["group"] == "chamber:ch"
    assert v["sigma_norm_high"] < -1e-5


def test_strong_jets_into_a_chamber_pass() -> None:
    """Side jets from far above the face (2 bar into ~1.2 bar): the chamber's
    volume passes, the solve succeeds."""
    g = _weak_jets(0.005, 90.0, 120_130.0, 120_050.0)
    g.nodes["side"].Pt = 2.0e5
    r = _solve(g)
    assert r["__success__"], r["__message__"]
    assert r["__second_law__"]["ch"]["verdict"] == "pass"
