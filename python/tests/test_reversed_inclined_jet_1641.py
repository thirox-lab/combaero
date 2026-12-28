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
    CrossflowSegmentElement,
    EffusionLiner,
    EffusionPlateElement,
    FlowNetwork,
    HoleCd,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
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


@pytest.mark.parametrize("declared_in", [True, False])
def test_a_plain_orifice_turns_round_too(declared_in: bool) -> None:
    """A jet at 30 deg into a duct's station, from the end it is declared to
    leave: along the duct as declared, against it backwards."""
    g = FlowNetwork()
    for nid, Pt in (("in", 1.03e5), ("sup", 1.06e5), ("out", 1.0e5)):
        g.add_node(PressureBoundary(nid, Pt=Pt, Tt=300.0, Y=_AIR))
    g.add_node(PlenumNode("st"))
    g.add_element(
        CrossflowSegmentElement(
            "s0", "in", "st", length=0.02, area=2e-3, entry_K=0.0, to_kappa=0.0, next_seg="s1"
        )
    )
    g.add_element(
        CrossflowSegmentElement(
            "s1", "st", "out", length=0.02, area=2e-3, from_kappa=0.0, prev_seg="s0"
        )
    )
    ends = ("sup", "st") if declared_in else ("st", "sup")
    g.add_element(
        OrificeElement(
            "jet", *ends, Cd=0.7, diameter=0.02, correlation="fixed",
            injection_angle_deg=30.0, in_pipe=False,
        )
    )  # fmt: skip
    s = NetworkSolver(g)
    r = s.solve(timeout=60)
    assert r["__success__"], r["__message__"]
    station = s._get_node_state(  # noqa: SLF001
        g.nodes["st"],
        np.asarray(r["__x_solution__"]),
        s._last_solve_ctx,  # noqa: SLF001
    )
    J, _ = g.elements["s0"]._station_jets(g.nodes["st"], station)  # noqa: SLF001
    assert abs(J) > 1.0
    assert (J > 0.0) == declared_in


def _jet_and_bleed(
    gas: float, n_in: int, n_out: int, angle: float, out: float, low: float, mirror: bool = False
) -> FlowNetwork:
    """A row that flows back and one that bleeds at one station, almost no
    friction, the duct's head kept by a flowing chamber. ``mirror``: the same
    duct declared from its outlet to its inlet, so it runs backwards."""
    A = 2e-3
    g = FlowNetwork()
    for nid, Pt in (("in", 1.03e5), ("gas", gas), ("out", out), ("low", low)):
        g.add_node(PressureBoundary(nid, Pt=Pt, Tt=300.0, Y=_AIR))
    g.add_node(PlenumNode("st"))
    g.add_node(MomentumChamberNode("end", area=A))
    seg = {"length": 0.005, "area": A}
    first, last = ("end", "in") if mirror else ("in", "end")
    g.add_element(
        CrossflowSegmentElement("s0", first, "st", entry_K=0.0, to_kappa=0.75, next_seg="s1", **seg)
    )
    g.add_element(CrossflowSegmentElement("s1", "st", last, from_kappa=0.75, prev_seg="s0", **seg))
    g.add_element(
        ChannelElement(
            "tail",
            *(("out", "end") if mirror else ("end", "out")),
            length=0.01,
            diameter=math.sqrt(4.0 * A / math.pi),
        )
    )
    for eid, to, n in (("back", "gas", n_in), ("bleed", "low", n_out)):
        g.add_element(
            EffusionPlateElement(
                eid, "st", to, hole_diameter=3e-3, wall_thickness=3e-3, pitch=9e-3,
                panel_area=n * 9e-3**2, angle_deg=angle, crossflow_segments=("s0", "s1"),
                film_direction="with_coolant" if mirror else "against_coolant",
                hole_cd=HoleCd(correlation="McGreehanSchotsch", inclination="none"),
            )
        )  # fmt: skip
    return g


@pytest.mark.parametrize(
    "case",
    [
        (103042.04, 23, 32, 20.93, 101761.47, 96769.34),
        (103696.56, 20, 31, 25.21, 100755.36, 96788.86),
        (103087.96, 30, 71, 43.11, 100923.52, 96193.10),
        (102869.62, 57, 33, 22.42, 100134.33, 98260.91),
    ],
)
@pytest.mark.parametrize("mirror", [False, True])
def test_a_jet_and_a_bleed_at_one_station_balance(case: tuple, mirror: bool) -> None:
    """The bled gas's credit left the jet's momentum out: genuine roots were
    refused, at -4.4e-4 to -6.1e-4 (the review of #1645). With every stream of
    the station in the balance the duct sits just above zero."""
    r = NetworkSolver(_jet_and_bleed(*case, mirror=mirror)).solve(timeout=60)
    assert r["__success__"], r["__message__"]
    assert r["back.m_dot"] < 0.0 < r["bleed.m_dot"]
    assert (r["s0.m_dot"] < 0.0) == mirror
    v = r["__second_law__"]["s0"]
    assert v["sigma_norm"] < 0.0 < v["sigma_norm_high"] < 2e-4


def test_a_momentum_the_model_makes_too_large_does_not_pay_for_itself(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Twice the jet's momentum in the station's model: the duct gains total
    pressure no stream lost. The credit took the model's own J and passed it
    (the review of #1645); it reckons the jet from its supply."""
    own = CrossflowSegmentElement._station_jets  # noqa: SLF001

    def doubled(self, node, station):  # noqa: ANN001, ANN202
        J, dJ = own(self, node, station)
        return 2.0 * J, {k: 2.0 * v for k, v in dJ.items()}

    net = _jet_and_bleed(1.1e5, 40, 3, 25.0, 1.015e5, 1.0e5)
    assert NetworkSolver(net).solve(timeout=60)["__success__"]
    monkeypatch.setattr(CrossflowSegmentElement, "_station_jets", doubled)
    r = NetworkSolver(_jet_and_bleed(1.1e5, 40, 3, 25.0, 1.015e5, 1.0e5)).solve(timeout=60)
    assert not r["__success__"]
    assert "second law" in r["__message__"]


def test_a_tiny_bleed_beside_a_jet_needs_no_credit() -> None:
    """3.5 mg/s beside 43 g/s of jet that holds the duct back: the balance
    asks for no loss of it at all, and its exponential overflowed, which threw
    the converged solve away."""
    d = 0.25e-3
    g = _jet_and_bleed(1.05e5, 80, 1, 30.0, 1.0e5, 0.98e5)
    g.elements["back"].film_direction = "with_coolant"
    plate = EffusionPlateElement(
        "bleed", "st", "low", hole_diameter=d, wall_thickness=1e-3, pitch=5.0 * d,
        panel_area=(5.0 * d) ** 2, angle_deg=60.0, crossflow_segments=("s0", "s1"),
        hole_cd=HoleCd(correlation="McGreehanSchotsch", inclination="none"),
    )  # fmt: skip
    g.elements["bleed"] = plate
    r = NetworkSolver(g).solve(timeout=60)
    assert r["__success__"], r["__message__"]
    assert 0.0 < r["bleed.m_dot"] < 1e-5 < -r["back.m_dot"]
    v = r["__second_law__"]["s0"]
    assert v["sigma_norm_high"] == v["sigma_norm"]
