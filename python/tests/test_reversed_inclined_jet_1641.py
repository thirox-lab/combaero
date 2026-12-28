"""A jet that runs backwards through an inclined hole points the other way (#1641).

``angle_deg`` is the holes' angle to the hot gas's flow, which they lean with.
Gas that flows back enters the coolant's duct along the same axis: against a
coolant that runs with the hot gas, along with one that runs against it. The
station gave it the outflowing jet's direction, and the second-law check booked
it without its momentum and refused the liner.
"""

from __future__ import annotations

import math

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian

import combaero as cb
from combaero.network import (
    ChannelElement,
    EffusionLiner,
    EffusionPlateElement,
    FlowNetwork,
    MomentumChamberNode,
    NetworkSolver,
    PressureBoundary,
)

_AIR = list(cb.species.dry_air_mass())
_WIDTH = 0.152


def _liner(gas: float, angle: float, height: float, direction: str = "with_coolant") -> FlowNetwork:
    """Four stations on a duct from 1.02 bar into a flowing chamber before
    1.01 bar, no entry loss; the gas side at ``gas`` [Pa]."""
    g = FlowNetwork()
    for nid, Pt in (("cold", 1.02e5), ("gas", gas), ("out", 1.01e5)):
        g.add_node(PressureBoundary(nid, Pt=Pt, Tt=600.0, Y=_AIR))
    g.add_node(MomentumChamberNode("end", area=height * _WIDTH))
    g.add_element(
        ChannelElement(
            "tail", "end", "out", length=0.02, diameter=math.sqrt(4.0 * height * _WIDTH / math.pi)
        )
    )
    EffusionLiner(
        "ln",
        n_segments=4,
        length=0.152,
        width=_WIDTH,
        duct_height=height,
        hole_diameter=3.27e-3,
        wall_thickness=6.3e-3,
        pitch_x=15.24e-3,
        pitch_y=15.24e-3,
        angle_deg=angle,
        entry_K=0.0,
        film_direction=direction,
    ).add_to(g, "cold", "end", "gas")
    return g


@pytest.mark.parametrize("height", [0.01, 0.02, 0.03])
@pytest.mark.parametrize("gas", [1.02e5, 1.05e5])
@pytest.mark.parametrize("direction", ["with_coolant", "against_coolant"])
def test_a_liner_whose_holes_flow_backwards_is_accepted(
    height: float, gas: float, direction: str
) -> None:
    """The issue's: at 30 deg all six were refused, at -6e-4 to -1.2e-2."""
    r = NetworkSolver(_liner(gas, 30.0, height, direction)).solve(timeout=60)
    assert r["__success__"], r["__message__"]
    assert all(r[f"ln__p{i}.m_dot"] < 0.0 for i in range(1, 5))
    assert r["__second_law__"]["ln__s0"]["verdict"] == "pass"


def test_the_jets_drive_the_duct_the_way_they_point() -> None:
    """Against the coolant they hold it back, along with it they pull it, and
    normal ones lie between."""
    inlet = {}
    for direction, angle in (
        ("with_coolant", 30.0),
        ("with_coolant", 90.0),
        ("against_coolant", 30.0),
    ):
        r = NetworkSolver(_liner(1.05e5, angle, 0.01, direction)).solve(timeout=60)
        assert r["__success__"], r["__message__"]
        inlet[direction, angle] = r["ln__s0.m_dot"]
    assert (
        inlet["with_coolant", 30.0] < inlet["with_coolant", 90.0] < inlet["against_coolant", 30.0]
    )
    assert inlet["with_coolant", 30.0] < 0.0 < inlet["against_coolant", 30.0]


@pytest.mark.parametrize("angle", [30.0, 60.0])
@pytest.mark.parametrize("direction", ["with_coolant", "against_coolant"])
def test_the_momentum_is_the_jets_own_turned_round(angle: float, direction: str) -> None:
    """J = m w cos(angle) with the kernel's jet, signed by the lean."""
    s = NetworkSolver(_liner(1.05e5, angle, 0.02, direction))
    r = s.solve(timeout=60)
    ctx = s._last_solve_ctx  # noqa: SLF001
    plate = s.network.elements["ln__p2"]
    state = s._get_node_state(  # noqa: SLF001
        s.network.nodes["gas"], np.asarray(r["__x_solution__"]), ctx
    )
    station = s._get_node_state(  # noqa: SLF001
        s.network.nodes[plate.from_node], np.asarray(r["__x_solution__"]), ctx
    )
    state.m_dot = -r["ln__p2.m_dot"]
    state._src_node = "gas"  # noqa: SLF001
    J, _ = plate.injection_momentum(state, station)
    jet = cb.jet_impulse(state.m_dot, state.Pt, state.Tt, station.P, state.X)
    sign = -1.0 if direction == "with_coolant" else 1.0
    assert jet.J > 0.0
    assert pytest.approx(sign * jet.J * math.cos(math.radians(angle)), rel=1e-12) == J


def test_blowing_holes_do_not_read_the_direction() -> None:
    """As declared the jets leave into the gas; the duct's side is Bassett's."""
    runs = [
        NetworkSolver(_liner(1.0e5, 30.0, 0.02, d)).solve(timeout=60)
        for d in ("with_coolant", "against_coolant")
    ]
    assert runs[0]["ln__p1.m_dot"] > 0.0
    # Not bit for bit: the start's trial points flow back.
    assert runs[0]["__x_solution__"] == pytest.approx(runs[1]["__x_solution__"], rel=1e-7)


@pytest.mark.parametrize("angle", [30.0, 60.0])
@pytest.mark.parametrize("direction", ["with_coolant", "against_coolant"])
def test_the_segments_rows_match_finite_differences(angle: float, direction: str) -> None:
    s = NetworkSolver(_liner(1.05e5, angle, 0.02, direction))
    x = np.asarray(s.solve(timeout=60)["__x_solution__"], dtype=float)
    _, J = s._residuals_and_jacobian(x)  # noqa: SLF001
    cols = np.maximum(np.abs(x), 1e-12)[None, :]
    Js, fds = J.toarray() * cols, fd_jacobian(s, x) * cols
    scale = np.maximum(np.max(np.abs(fds), axis=1, keepdims=True), 1e-300)
    assert float((np.abs(Js - fds) / scale).max()) < 1e-5


def test_an_unknown_direction_is_refused() -> None:
    with pytest.raises(ValueError, match="film_direction"):
        EffusionPlateElement(
            "p", "a", "b", hole_diameter=1e-3, wall_thickness=1e-3, pitch=4e-3,
            panel_area=1e-2, film_direction="sideways",
        )  # fmt: skip
