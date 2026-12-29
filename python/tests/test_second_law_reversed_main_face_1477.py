"""A reversed merge-chamber main inlet draws from the chamber's main face (#1477).

Coolant from a 12-segment effusion liner (1 mm holes at 90 deg) into a merge
chamber leaves both ways: through the tail and back through the declared main
inlet, the hot-gas duct. With the jets entering at 90 deg and the flow leaving
both ends, the impulse balance puts the stagnant main end above the tail's
static by about rho u^2: Pt 120,330 Pa at the main face against 120,289 Pa
mixed (the tail's), then. The reversed duct runs from the face to its boundary
(120,300 Pa then, 120,150 Pa here since #1650), a friction loss. The second law booked its upstream end at
the mixed Pt, read an 11 Pa gain (sigma_norm -9.4e-5) and refused the root;
forward flow was already booked at the face at the duct's downstream end
(#471).

The same booking refused #1131's warm-start proxy roots: with 3.27 mm holes
the outlet-referenced proxy's root runs the duct reversed (-1.4e-3 kg/s) and
read sigma_norm -1.19e-3 there, so both proxies were discarded and the solve
failed although its root exists.
"""

from __future__ import annotations

import math
import warnings

import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    CrossflowSegmentElement,
    EffusionLiner,
    FlowNetwork,
    HoleCd,
    MomentumChamberNode,
    NetworkSolver,
    PressureBoundary,
)

pytestmark = pytest.mark.slow

_Y = list(cb.mole_to_mass(cb.species.dry_air()))


#: The hot-gas feed [Pa]. 1.203e5 until #1650: the liner's bleeds regain more now,
#: its outlet takes more of the coolant, and the duct ran forward at that.
_PT_GAS = 1.2015e5


def _pb(name: str, Pt: float, Tt: float) -> PressureBoundary:
    b = PressureBoundary(name)
    b.Pt, b.Tt, b.Y = Pt, Tt, _Y
    return b


def _liner_into_chamber(
    d: float = 1.0e-3, pitch: float = 6.0e-3, Pt_gas: float = _PT_GAS
) -> FlowNetwork:
    """#1131's sweep cases a90|chamber|cout1.25|d1.00 (default) and d3.27."""
    g = FlowNetwork()
    g.add_node(_pb("cin", 2.5e5, 600.0))
    g.add_node(_pb("cout", 1.25e5, 600.0))
    liner = EffusionLiner(
        "ln",
        n_segments=12,
        length=0.6,
        width=0.152,
        duct_height=0.03,
        hole_diameter=d,
        wall_thickness=6.3e-3,
        pitch_x=pitch,
        pitch_y=pitch,
        angle_deg=90.0,
        hole_cd=HoleCd(),
    )
    g.add_node(_pb("gas_in", Pt_gas, 1500.0))
    g.add_node(_pb("exit", 1.2e5, 1500.0))
    g.add_node(MomentumChamberNode("ch", main_inlet="duct"))
    g.add_element(ChannelElement("duct", "gas_in", "ch", length=0.2, diameter=0.08))
    g.add_element(ChannelElement("tail", "ch", "exit", length=0.2, diameter=0.08))
    liner.add_to(g, "cin", "cout", "ch")
    return g


def test_a_reversed_main_inlet_is_booked_at_the_main_face() -> None:
    """The root (duct reversed) passes the second law at the duct: drawn
    from the face, its control volume loses total pressure."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(_liner_into_chamber()).solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    assert r["duct.m_dot"] < 0.0  # the main inlet runs reversed
    assert r["__second_law__"]["duct"]["verdict"] == "pass"
    # Booked from the face the solver hands the duct (its Pt at the chamber
    # end, duct.Pt_out) to gas_in: sigma_norm = ln(Pt_face / Pt_gas_in).
    expected = math.log(r["duct.Pt_out"] / _PT_GAS)
    assert r["__second_law__"]["duct"]["sigma_norm"] == pytest.approx(expected, rel=1e-6)


def test_a_proxy_root_with_a_reversed_main_seeds_the_solve(monkeypatch: pytest.MonkeyPatch) -> None:
    """#1131's path, on a neighbour of its liner (pitch 16 mm, the gas at
    its 120,300 Pa; 14 mm solves cold since #1634, at 18 mm the duct runs forward), started cold (a chain takes the proxy first since
    #1640): the cold attempt stalls, the outlet-referenced proxy's root (duct reversed) passes
    the second law and seeds the compressible solve, whose root passes too."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        monkeypatch.setattr(CrossflowSegmentElement, "prefers_warm_start", False)
        r = NetworkSolver(_liner_into_chamber(3.27e-3, 16.0e-3, 1.203e5)).solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    assert r["duct.m_dot"] < 0.0 and not r.get("__second_law_failures__")
    assert "warm-start auto-retry" in str(r["__message__"])


def test_the_1131_liner_with_a_reversed_main_solves() -> None:
    """#1131: with the duct reversed no proxy root is refused at the duct,
    and the solve ends at a root that passes. Before #1477 it failed (LM
    stalled at |F| 3.6e3, both proxies refused at the duct); then the cold
    attempt still stalled and the outlet-referenced proxy seeded it. With the
    holes on the main face's static (#1545) the cold attempt converges."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(_liner_into_chamber(3.27e-3, 15.24e-3)).solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    assert not r.get("__second_law_failures__")
    assert "refused by the second law" not in str(r["__message__"])
