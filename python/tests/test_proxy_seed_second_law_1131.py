"""A warm-start proxy's root seeds the real solve whatever the checks say of
it (#1131).

The incompressible proxy is another model, solved only for a start. Its root
was kept only on ``__success__``, which includes the second law: on a
12-segment effusion liner with 90 deg holes into a merge chamber, both proxy
roots booked sigma_norm -1.19e-3 / -5.24e-4 at the incompressible gas duct
feeding the chamber, both were discarded, and the solve failed (LM stalled
at |F| 3.6e3), although the compressible root exists and passes. A
converged proxy root is now the start; the real root is judged as before.
"""

from __future__ import annotations

import warnings

import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    EffusionLiner,
    FlowNetwork,
    HoleCd,
    MomentumChamberNode,
    NetworkSolver,
    PressureBoundary,
)

pytestmark = pytest.mark.slow

_Y = list(cb.mole_to_mass(cb.species.dry_air()))


def _pb(name: str, Pt: float, Tt: float) -> PressureBoundary:
    b = PressureBoundary(name)
    b.Pt, b.Tt, b.Y = Pt, Tt, _Y
    return b


def _liner_into_chamber() -> FlowNetwork:
    """The issue's case a90|chamber|cout1.25|d3.27: coolant in at 2.5e5 Pa,
    600 K, out at 1.25e5 Pa; 3.27 mm holes at 90 deg, pitch 15.24 mm, into a
    merge chamber on a hot gas duct (1.203e5 -> 1.2e5 Pa, 1500 K)."""
    g = FlowNetwork()
    g.add_node(_pb("cin", 2.5e5, 600.0))
    g.add_node(_pb("cout", 1.25e5, 600.0))
    liner = EffusionLiner(
        "ln",
        n_segments=12,
        length=0.6,
        width=0.152,
        duct_height=0.03,
        hole_diameter=3.27e-3,
        wall_thickness=6.3e-3,
        pitch_x=15.24e-3,
        pitch_y=15.24e-3,
        angle_deg=90.0,
        hole_cd=HoleCd(),
    )
    g.add_node(_pb("gas_in", 1.2e5 + 300.0, 1500.0))
    g.add_node(_pb("exit", 1.2e5, 1500.0))
    g.add_node(MomentumChamberNode("ch", main_inlet="duct"))
    g.add_element(ChannelElement("duct", "gas_in", "ch", length=0.2, diameter=0.08))
    g.add_element(ChannelElement("tail", "ch", "exit", length=0.2, diameter=0.08))
    liner.add_to(g, "cin", "cout", "ch")
    return g


def test_a_proxy_root_the_second_law_refuses_still_seeds_the_solve() -> None:
    """The cold attempt stalls; the outlet-referenced proxy's root (refused
    at the duct on its own, incompressible, terms) seeds the compressible
    solve, whose root converges and passes the second law."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(_liner_into_chamber()).solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    assert not r.get("__second_law_failures__")
    assert "warm-start auto-retry" in str(r["__message__"])
