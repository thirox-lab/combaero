"""A merge chamber's ducts as crossflow segments or as plain channels: the
second-law check gives both the same verdict (#1617).

A station node holds the duct's static pressure, and the ledger read it as the
total of the gas a segment brings the chamber. A chain that ends as a side
stream was booked out at the chamber's mixed total, not at the side static its
row drives against. Either refused right solutions.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    CrossflowSegmentElement,
    FlowNetwork,
    MomentumChamberNode,
    NetworkSolver,
    PlenumNode,
    PressureBoundary,
)
from combaero.network.second_law import SecondLawReport

_AIR = cb.species.dry_air_mass()
#: Main, side and outlet: length [m] and area [m^2].
_DUCTS = {"m": (0.1, 5e-4), "s": (0.1, 1.5e-4), "x": (0.05, 5e-4)}
#: Feed pressures of main and side, and the outlet's [Pa].
_FLOWS = {
    "forward": (1.03e5, 1.03e5, 1.0e5),
    "outlet reversed": (1.0e5, 1.0e5, 1.02e5),
    "main reversed": (1.0e5, 1.04e5, 1.0e5),
}


def _net(segments: str, P: tuple[float, float, float], regime: str) -> FlowNetwork:
    """``segments``: which of the ducts m, s and x are two crossflow segments."""
    g = FlowNetwork()
    for n, p in zip("MSX", P, strict=True):
        g.add_node(PressureBoundary(n, Pt=p, Tt=300.0, Y=_AIR))
    main = "m1" if "m" in segments else "m"
    g.add_node(MomentumChamberNode("C", main_inlet=main, regime=regime))
    for name, a, b in (("m", "M", "C"), ("s", "S", "C"), ("x", "C", "X")):
        length, area = _DUCTS[name]
        if name not in segments:
            d = float(np.sqrt(4.0 * area / np.pi))
            g.add_element(
                ChannelElement(name, a, b, length=length, diameter=d, roughness=0.0, regime=regime)
            )
            continue
        st = f"{name}_st"
        g.add_node(PlenumNode(st))
        for i, (u, v, kw) in enumerate(
            (
                (a, st, {"to_kappa": 0.0, "next_seg": f"{name}1"}),
                (st, b, {"from_kappa": 0.0, "prev_seg": f"{name}0"}),
            )
        ):
            g.add_element(
                CrossflowSegmentElement(
                    f"{name}{i}",
                    u,
                    v,
                    length=length / 2.0,
                    area=area,
                    roughness=0.0,
                    regime=regime,
                    **kw,
                )
            )
    return g


def _refused(solver: NetworkSolver, x: np.ndarray, sol: dict) -> set[str]:
    """The ducts and nodes the check refuses, a segment by its duct's name."""
    v = SecondLawReport(solver, x, sol).element_verdicts()
    return {k[0] for k, w in v.items() if w["verdict"] == "fail"}


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize("flow", list(_FLOWS))
def test_segments_at_a_merge_chamber_are_judged_as_channels(flow: str, regime: str) -> None:
    lifts = (0.0, 200.0, 1000.0, 4000.0)
    verdicts = {}
    for segments in ("", "x", "s", "sx", "m", "mx", "ms", "msx"):
        solver = NetworkSolver(_net(segments, _FLOWS[flow], regime))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = solver.solve(timeout=30.0)
        assert r["__success__"], (segments, r["__message__"])
        m_x = r["x1.m_dot" if "x" in segments else "x.m_dot"]
        assert (m_x < 0.0) == (flow == "outlet reversed")
        # A pressure gain the network does not have, made up at the chamber.
        verdicts[segments] = []
        for lift in lifts:
            x = np.array(solver._last_x)
            for name in ("C.P", "C.Pt"):
                x[solver._name_to_index[name]] += lift
            verdicts[segments].append(_refused(solver, x, r))
    channels = verdicts[""]
    assert channels[0] == set()
    assert channels[-1] >= {"C"}
    assert all(v == channels for v in verdicts.values()), verdicts
