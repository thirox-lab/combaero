"""A merge chamber with its side streams is a second-law control volume (#1480).

No element's own volume holds a merge chamber: side streams are booked out at
the chamber static, the main at the main face (#471, #1477), the outlet from
the mixed state. With weak side jets the impulse balance put the face above
the jets' supply, and the chamber raised the total pressure of the flow
through it unrefused. Reproducer: side jets from 120,100 Pa through 4 x 43 mm
holes at 30 deg into a chamber between a gas duct from 120,090 Pa and a tail
to 119,500 Pa, all at 600 K: the jets' impulse, reckoned down to the outlet's
static, lifts the chamber's total pressure; sigma_norm -4.8e-4. The chamber is now its own volume, its side streams entering at their supply (the
holes' own losses included).

The first reproducer (#1478 review) had the holes at 90 deg and the duct
reversed; its gain, -1.8e-4, was #1559's error, and it is a solution now. The
one above was #1562's, the impulse at the wrong static, and solves as well: the
test brings that error back, to see it caught.
"""

from __future__ import annotations

import warnings

import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    FlowNetwork,
    HeatLoss,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PressureBoundary,
    ThermalWall,
    WallLayer,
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


def test_a_chamber_raising_total_pressure_is_refused(monkeypatch: pytest.MonkeyPatch) -> None:
    """Refused at the chamber, every element passing its own volume."""
    monkeypatch.setattr(MomentumChamberNode, "_has_inclined_jets", lambda _: False)
    r = _solve(_weak_jets(0.043, 30.0, 120_090.0, 119_500.0))
    assert not r["__success__"]
    assert "ch" in r["__second_law_failures__"]
    v = r["__second_law__"]["ch"]
    assert v["group"] == "chamber:ch"
    assert v["sigma_norm_high"] < -1e-5


@pytest.mark.parametrize("p_gas", [120_130.0, 120_000.0])
@pytest.mark.parametrize("p_exit", [120_050.0, 119_000.0])
def test_wide_jets_across_the_main_stream_create_no_flow_work(p_exit: float, p_gas: float) -> None:
    """The first reproducer and its neighbours: with the chamber's head taken
    from the outlet flow (#1559) and the jets on the main face's static
    (#1545) none is refused. Of 480 such networks (20 to 60 mm holes at 90 and
    150 deg) 283 failed before, most of them here."""
    r = _solve(_weak_jets(0.043, 90.0, p_gas, p_exit))
    assert r["__success__"], r["__message__"]
    assert r["__second_law__"]["ch"]["sigma_norm_low"] > 0.0
    assert r["ch.P"] > p_exit


def test_strong_jets_into_a_chamber_pass() -> None:
    """Side jets from far above the face (2 bar into ~1.2 bar): the chamber's
    volume passes, the solve succeeds."""
    g = _weak_jets(0.005, 90.0, 120_130.0, 120_050.0)
    g.nodes["side"].Pt = 2.0e5
    r = _solve(g)
    assert r["__success__"], r["__message__"]
    assert r["__second_law__"]["ch"]["verdict"] == "pass"


def _walled_side_channel(T_ext: float) -> FlowNetwork:
    """A side channel with a wall (HeatLoss to T_ext) into the chamber: side
    125,000 Pa, gas 120,130 Pa, exit 119,000 Pa, 600 K."""
    g = FlowNetwork()
    g.add_node(_pb("side", 125_000.0))
    g.add_node(_pb("gas_in", 120_130.0))
    g.add_node(_pb("exit", 119_000.0))
    g.add_node(MomentumChamberNode("ch", main_inlet="duct"))
    g.add_element(ChannelElement("duct", "gas_in", "ch", length=0.2, diameter=0.08))
    g.add_element(ChannelElement("tail", "ch", "exit", length=0.2, diameter=0.08))
    g.add_element(ChannelElement("sc", "side", "ch", length=1.0, diameter=0.03))
    g.add_wall(
        ThermalWall(
            "w",
            "sc",
            None,
            side_b=HeatLoss(T_ext=T_ext, h=200.0),
            layers=[WallLayer(0.002, 20.0)],
        )
    )
    return g


@pytest.mark.parametrize("T_ext", [1500.0, 300.0])
def test_a_side_streams_wall_heat_counts_once(T_ext: float) -> None:
    """The solver deposits a side stream's wall heat on the chamber; booked
    in the side stream's own volume too, it counted twice (#1485 review:
    8.4 kW into the side channel refused this genuine root at -0.29; it
    passes at +0.035 counted once). Heated and cooled side both pass, and
    the cooled one is not lenient (0.029 counted once, 0.150 twice)."""
    r = _solve(_walled_side_channel(T_ext))
    assert r["__success__"], r["__message__"]
    assert abs(r["w.Q"]) > 1e3
    assert r["__second_law__"]["ch"]["verdict"] == "pass"
    assert r["__second_law__"]["ch"]["sigma_norm_high"] < 0.05
