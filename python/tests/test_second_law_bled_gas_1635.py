"""The second-law check takes bled gas over the total pressures it can have (#1635).

A duct that bleeds through its wall gives up its slow gas, and what stays has
a higher mean total pressure: Bassett's straight run gains half a velocity
head per unit of flow bled, for small bleeds. The check booked the bled gas at
the duct's mean total, so a duct whose bleeds gave more than friction took was
refused, from about half its flow bled, though the solve had converged.
"""

from __future__ import annotations

import math

import pytest

import combaero as cb
from combaero.network import (
    CrossflowSegmentElement,
    EffusionLiner,
    FlowNetwork,
    LosslessConnectionElement,
    MassFlowBoundary,
    MomentumChamberNode,
    NetworkSolver,
    PressureBoundary,
)
from combaero.network.second_law import SIGMA_TOL, _sigma, _Stream, _Volume

_AIR = list(cb.species.dry_air_mass())
_P = 101325.0
_W, _H, _D = 0.05, 7e-3, 7e-4
_N = 14


def _liner(P_out: float) -> FlowNetwork:
    """The issue's: 14 hole rows of 0.7 mm at 4.2 % porosity on a 7 mm duct,
    333 K coolant at 8.1 kPa over 1133 K gas, the duct's outlet at ``P_out``."""
    pitch = math.sqrt(math.pi / 4.0 * _D**2 / 0.042)
    A_hot = 0.02 * _W
    g = FlowNetwork()
    g.add_node(PressureBoundary("cold", Pt=_P + 8100.0, Tt=333.0, Y=_AIR))
    g.add_node(PressureBoundary("cold_out", Pt=_P + P_out, Tt=333.0, Y=_AIR))
    for i in range(_N):
        g.add_node(MomentumChamberNode(f"ch{i}", area=A_hot, Dh=0.02, main_inlet=f"feed{i}"))
        g.add_node(MassFlowBoundary(f"hot{i}", m_dot=17.0 * A_hot, Tt=1133.0, Y=_AIR))
        g.add_node(PressureBoundary(f"out{i}", Pt=_P, Tt=1133.0, Y=_AIR))
        g.add_element(LosslessConnectionElement(f"feed{i}", f"hot{i}", f"ch{i}"))
        g.add_element(LosslessConnectionElement(f"tail{i}", f"ch{i}", f"out{i}"))
    EffusionLiner(
        "ln",
        n_segments=_N,
        length=_N * pitch,
        width=_W,
        duct_height=_H,
        hole_diameter=_D,
        wall_thickness=8e-4,
        pitch_x=pitch,
        pitch_y=pitch,
        angle_deg=30.0,
        entry_K=0.0,
    ).add_to(g, "cold", "cold_out", [f"ch{i}" for i in range(_N)])
    return g


def _segments(g: FlowNetwork) -> list[CrossflowSegmentElement]:
    return [e for e in g.elements.values() if isinstance(e, CrossflowSegmentElement)]


@pytest.mark.parametrize(
    ("P_out", "bled_min"), [(7900.0, 0.45), (8000.0, 0.5), (8050.0, 0.54), (8090.0, 0.6)]
)
def test_a_duct_that_bleeds_most_of_its_flow_is_accepted(P_out: float, bled_min: float) -> None:
    """Refused at 8000 and 8090 Pa, and at 8050 Pa no attempt was accepted."""
    g = _liner(P_out)
    r = NetworkSolver(g).solve(timeout=60)
    assert r["__success__"], r["__message__"]
    flows = [r[f"{e.id}.m_dot"] for e in _segments(g)]
    assert 1.0 - flows[-1] / flows[0] > bled_min
    v = r["__second_law__"][_segments(g)[0].id]
    assert v["verdict"] == "pass"
    if P_out >= 8000.0:
        # The duct's own total pressure does rise: only the bled gas's loss
        # pays for it.
        assert v["sigma_norm"] < 0.0 < v["sigma_norm_high"]


def test_the_band_is_the_bled_gass_velocity_head() -> None:
    """The best end takes each bled stream at its station's static: it lies
    above the central value by sum m_i ln(Pt_duct / P_station) / m_in."""
    g = _liner(7500.0)
    s = NetworkSolver(g)
    r = s.solve(timeout=60)
    segs = _segments(g)
    v = r["__second_law__"][segs[0].id]
    stations = {e.to_node for e in segs[:-1]} | {e.from_node for e in segs[1:]}
    m_in = r[f"{segs[0].id}.m_dot"]
    lo = hi = 0.0
    for e in g.elements.values():
        if isinstance(e, CrossflowSegmentElement) or e.from_node not in stations:
            continue
        # At least the head at the thinner end of the duct flow, at most the
        # inlet's, both on the inlet's density.
        rho = cb.density(333.0, _P + 8000.0, list(cb.mass_to_mole(_AIR)))
        q = [(r[f"{k.id}.m_dot"] / (_W * _H)) ** 2 / (2.0 * rho) for k in segs]
        lo += r[f"{e.id}.m_dot"] * min(q) / (_P + 8100.0)
        hi += r[f"{e.id}.m_dot"] * max(q) / (_P + 7000.0)
    assert lo / m_in < v["sigma_norm_high"] - v["sigma_norm"] < 1.05 * hi / m_in
    assert v["sigma_norm_low"] == v["sigma_norm"]


def _one_station(kappa: float, bled: float) -> dict[str, float]:
    """A frictionless station, a share ``bled`` of its flow leaving: the
    straight run's total pressure moves by 2 (1 - q)(kappa - (1 + q) / 2)
    heads, q = 1 - bled (side_stream_momentum.h)."""
    head, q = 100.0, 1.0 - bled
    drop = 2.0 * (1.0 - q) * (kappa - (1.0 + q) / 2.0) * head
    return _sigma(
        _Volume(
            [_Stream(1.0, 333.0, _P + head, _AIR)],
            [
                _Stream(q, 333.0, _P + head - drop, _AIR),
                _Stream(bled, 333.0, _P + head, _AIR, Pt_least=_P),
            ],
        )
    )


@pytest.mark.parametrize("bled", [1e-3, 0.02, 0.1, 0.3])
def test_what_the_rest_gains_is_at_most_what_the_bled_gas_held(bled: float) -> None:
    """Bassett's recovery (kappa 0.75) is paid for by the bled gas's head at
    any bleed; one that leaves all its axial momentum in the duct (kappa 0)
    gives the rest two heads per unit bled, more than the gas held, and stays
    refused."""
    bassett = _one_station(cb.STATION_KAPPA_BLEED_BASSETT, bled)
    assert bassett["sigma_norm"] < 0.0 < bassett["sigma_norm_high"]
    assert _one_station(0.0, bled)["sigma_norm_high"] < -SIGMA_TOL
