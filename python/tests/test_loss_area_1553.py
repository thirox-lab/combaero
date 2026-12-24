"""A pressure loss uses each area for what it was given (#1553).

The element wrote its own flow area into its correlation at every resolve. A
head loss given an area was computed with the neighbouring pipe's, and two
elements that shared a correlation with the area of the last one resolved.
"""

from __future__ import annotations

import math
import warnings

import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    ConstantFractionLoss,
    ConstantHeadLoss,
    FlowNetwork,
    LinearThetaHeadLoss,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    PressureLossElement,
    components,
)
from combaero.network.pressure_loss import PressureLossContext

Y_AIR = list(cb.species.dry_air_mass())
X_AIR = cb.mass_to_mole(Y_AIR)
OWN, PIPE = 1e-4, 0.05
DP = 5e3


def _pipe_area(D: float) -> float:
    return math.pi * D * D / 4.0


def _branch(
    g: FlowNetwork, i: int, loss: object, area: float | None, D: float = PIPE
) -> PressureLossElement:
    """1.05e5 Pa, a pipe, the loss, and the outlet b."""
    g.add_node(PressureBoundary(f"a{i}", Pt=1e5 + DP, Tt=300.0, Y=Y_AIR))
    g.add_node(PlenumNode(f"p{i}"))
    g.add_element(ChannelElement(f"c{i}", f"a{i}", f"p{i}", length=0.1, diameter=D))
    x = PressureLossElement(f"x{i}", f"p{i}", "b", loss, area=area)
    g.add_element(x)
    return x


def _net(
    loss: object, area: float | None = None, coupling: str = "total", D: float = PIPE
) -> FlowNetwork:
    g = FlowNetwork()
    g.add_node(PressureBoundary("b", Pt=1e5, Tt=300.0, Y=Y_AIR, coupling=coupling))
    _branch(g, 0, loss, area, D)
    return g


def _solve(g: FlowNetwork) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(g).solve()
    assert r["__success__"], r["__message__"]
    return r


def _heads(r: dict, area: float) -> float:
    """The loss between p0 and b in dynamic heads at ``area``."""
    rho = cb.density(300.0, r["p0.Pt"], X_AIR)
    return (r["p0.Pt"] - 1e5) * 2.0 * rho * area**2 / r["x0.m_dot"] ** 2


class _UserHead:
    """zeta 2 over an area of its own, or the element's."""

    def __init__(self, area: float | None = None) -> None:
        self.area = area

    def __call__(self, ctx: object) -> tuple[float, float]:
        A = self.area or ctx.area
        rho = cb.density(ctx.Tt_in, ctx.Pt_in, ctx.X_in)
        return 2.0 * ctx.mdot_total**2 / (2.0 * rho * A**2) / ctx.Pt_in, 0.0


LOSSES = {
    "constant": lambda area=None: ConstantHeadLoss(zeta=2.0, area=area),
    "theta": lambda area=None: LinearThetaHeadLoss(k=0.0, zeta0=2.0, area=area),
    "user": lambda area=None: _UserHead(area),
}


@pytest.mark.parametrize("kind", LOSSES)
@pytest.mark.parametrize(
    ("own", "given", "used"),
    [(OWN, None, OWN), (None, OWN, OWN), (OWN, 5e-4, OWN), (None, None, _pipe_area(PIPE))],
    ids=["correlation's", "element's", "both", "neighbour's"],
)
def test_the_loss_is_of_the_velocity_it_was_given(
    kind: str, own: float | None, given: float | None, used: float
) -> None:
    loss = LOSSES[kind](own)
    r = _solve(_net(loss, given))
    assert _heads(r, used) == pytest.approx(2.0, rel=1e-6)
    assert loss.area == own  # the caller's object stays as it was


@pytest.mark.parametrize(("given", "exit_area"), [(None, OWN), (5e-4, 5e-4)])
def test_the_exit_head_is_of_the_elements_area(given: float | None, exit_area: float) -> None:
    """Two heads at 1 cm^2, and one lost at the exit's own area."""
    r = _solve(_net(ConstantHeadLoss(zeta=2.0, area=OWN), given, coupling="auto"))
    assert _heads(r, OWN) == pytest.approx(2.0 + (OWN / exit_area) ** 2, rel=2e-2)


@pytest.mark.parametrize("kind", LOSSES)
def test_elements_can_share_a_correlation(kind: str) -> None:
    def pair(first: object, second: object) -> list[float]:
        g = _net(first)
        _branch(g, 1, second, None, D=0.02)
        r = _solve(g)
        return [r["x0.m_dot"], r["x1.m_dot"]]

    shared = LOSSES[kind]()
    one = pair(shared, shared)
    assert one == pytest.approx(pair(LOSSES[kind](), LOSSES[kind]()), rel=1e-9)
    assert one[0] > 5.0 * one[1]


def test_an_inherited_area_follows_its_pipe() -> None:
    g = _net(ConstantHeadLoss(zeta=2.0))
    _solve(g)
    c, small = g.elements["c0"], ChannelElement("s", "a", "b", length=0.1, diameter=0.02)
    c.diameter, c.Dh, c.area = small.diameter, small.Dh, small.area
    again = _solve(g)["x0.m_dot"]
    assert again == pytest.approx(_solve(_net(ConstantHeadLoss(zeta=2.0), D=0.02))["x0.m_dot"])
    # An area set since is the user's, at this solve and the next.
    g.elements["x0"].area = OWN
    for _ in range(2):
        assert _heads(_solve(g), OWN) == pytest.approx(2.0, rel=1e-6)


def test_the_correlations_area_set_between_two_solves_counts() -> None:
    loss = ConstantHeadLoss(zeta=2.0, area=OWN)
    g = _net(loss)
    _solve(g)
    loss.area = 3e-4
    assert _heads(_solve(g), 3e-4) == pytest.approx(2.0, rel=1e-6)
    assert g.elements["x0"].area == 3e-4


def test_by_hand_a_head_loss_needs_an_area() -> None:
    state = {"theta": 0.0, "mdot_total": 0.01, "Tt_in": 300.0, "Pt_in": 1e5, "X_in": X_AIR}
    want = ConstantHeadLoss(zeta=2.0, area=OWN)(PressureLossContext(**state))[0]
    assert want > 0.0
    assert ConstantHeadLoss(zeta=2.0)(PressureLossContext(**state, area=OWN))[0] == want
    with pytest.raises(ValueError, match="needs its velocity's area"):
        ConstantHeadLoss(zeta=2.0)(PressureLossContext(**state))


class _SameModel:
    """A caller's object that hands out one model, without an area, each time."""

    def __init__(self) -> None:
        self.model = cb.PressureLossModel(cb.PressureLossKind.Head, 0.0, 2.0, 0.0, 0.0)

    def pressure_loss_model(self) -> cb.PressureLossModel:
        return self.model


def test_a_callers_model_is_not_filled_in() -> None:
    loss = _SameModel()
    g = _net(loss)
    _branch(g, 1, loss, None, D=0.02)
    r = _solve(g)
    assert loss.model.area == 0.0
    assert r["x0.m_dot"] > 5.0 * r["x1.m_dot"]


def test_the_context_has_the_elements_area() -> None:
    seen: set[float] = set()

    class Law(_UserHead):
        def __call__(self, ctx: object) -> tuple[float, float]:
            seen.add(ctx.area)
            return super().__call__(ctx)

    _solve(_net(Law(OWN), 5e-4))
    assert seen == {5e-4}


def _losses(order: tuple[str, ...], areas: dict[str, float], hole: bool) -> FlowNetwork:
    """a, a hole or a pipe, and three losses in a row to b, added in ``order``."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=1.05e5, Tt=300.0, Y=Y_AIR))
    g.add_node(PressureBoundary("b", Pt=1e5, Tt=300.0, Y=Y_AIR))
    for n in ("p", "q", "r"):
        g.add_node(PlenumNode(n))
    ends = {"x": ("a", "p"), "l1": ("p", "q"), "l2": ("q", "r"), "l3": ("r", "b")}
    for name in order:
        if name != "x":
            loss = ConstantFractionLoss(xi=0.002)
            g.add_element(PressureLossElement(name, *ends[name], loss, area=areas.get(name)))
        elif hole:
            g.add_element(OrificeElement("x", "a", "p", Cd=0.6, diameter=0.3, correlation="fixed"))
        else:
            g.add_element(ChannelElement("x", "a", "p", length=0.1, diameter=PIPE))
    return g


ORDERS = [("x", "l1", "l2", "l3"), ("l3", "l2", "l1", "x"), ("l2", "x", "l3", "l1")]


@pytest.mark.parametrize("order", ORDERS)
def test_the_nominal_area_is_nobodys(order: tuple[str, ...]) -> None:
    """Handed to a neighbour it passed for a passage's, with an exit head."""
    g = _losses(order, {}, hole=True)
    r = _solve(g)
    for name in ("l1", "l2", "l3"):
        assert g.elements[name]._area_source == "default"
        assert g.elements[name]._exit_head_area() is None
    assert r["r.Pt"] * (1.0 - 0.002) == pytest.approx(1e5, rel=1e-9)  # no exit head


@pytest.mark.parametrize("order", ORDERS)
def test_a_network_resolves_as_if_new(order: tuple[str, ...]) -> None:
    """Losses that took their area from each other handed an old one back."""

    def found(g: FlowNetwork) -> dict[str, tuple[float, str]]:
        g.resolve_all_topology()
        return {n: (g.elements[n].area, g.elements[n]._area_source) for n in ("l1", "l2", "l3")}

    g = _losses(order, {}, hole=False)
    assert [a for a, _ in found(g).values()] == pytest.approx([_pipe_area(PIPE)] * 3)
    pipe, small = g.elements["x"], ChannelElement("s", "a", "b", length=0.1, diameter=0.02)
    pipe.diameter, pipe.Dh, pipe.area = small.diameter, small.Dh, small.area
    assert [a for a, _ in found(g).values()] == pytest.approx([_pipe_area(0.02)] * 3)
    g = _losses(order, {"l2": 1e-3}, hole=True)
    assert {a for a, _ in found(g).values()} == {1e-3}
    g.elements["l2"].area = None
    assert found(g) == found(_losses(order, {}, hole=True))


def test_an_area_given_its_inherited_value_is_given() -> None:
    g = _net(ConstantFractionLoss(xi=0.01), D=0.002)
    g.resolve_all_topology()
    x = g.elements["x0"]
    assert x.reversal_width() == components.FLOW_REVERSAL_M_SCALE
    x.area = x.area
    pinned = x.area
    assert x.reversal_width() == components.LOSS_REVERSAL_FLUX * pinned
    assert FlowNetwork.from_dict(g.to_dict()).elements["x0"]._area_source == "user"
    g.elements["c0"].diameter = 0.05
    g.resolve_all_topology()
    assert x.area == pinned


def test_the_nominal_area_is_warned_of_once() -> None:
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=1.05e5, Tt=300.0, Y=Y_AIR))
    g.add_node(PlenumNode("p"))
    g.add_node(PressureBoundary("b", Pt=1e5, Tt=300.0, Y=Y_AIR))
    g.add_element(OrificeElement("h", "a", "p", Cd=0.6, diameter=0.01, correlation="fixed"))
    g.add_element(PressureLossElement("x", "p", "b", ConstantHeadLoss(zeta=2.0)))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for _ in range(2):
            NetworkSolver(g).solve()
    assert sum("no flow area could be inferred" in str(w.message) for w in caught) == 1


def test_a_coefficients_section_is_not_a_neighbours_geometry() -> None:
    """A chamber before a loss takes the element's area, not its zeta's."""
    for given, want in ((None, "default"), (3e-3, "PressureLossElement 'x'")):
        g = FlowNetwork()
        g.add_node(PressureBoundary("a", Pt=1.05e5, Tt=300.0, Y=Y_AIR))
        g.add_node(MomentumChamberNode("m"))
        g.add_node(PressureBoundary("b", Pt=1e5, Tt=300.0, Y=Y_AIR))
        g.add_element(OrificeElement("h", "a", "m", Cd=0.6, diameter=0.01, correlation="fixed"))
        loss = ConstantHeadLoss(zeta=2.0, area=3e-3)
        g.add_element(PressureLossElement("x", "m", "b", loss, area=given))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            g.resolve_all_topology()
        assert g.nodes["m"]._area_source == want
        assert g.elements["x"]._area_source == ("user" if given else "correlation")


@pytest.mark.parametrize("bad", [0.0, -1e-4, math.nan])
def test_an_area_that_is_none_is_refused(bad: float) -> None:
    """The kernel returns no loss for one, without a word. Refused where the
    network is checked, so that the GUI's preview reports the rest."""
    for g in (_net(ConstantHeadLoss(zeta=2.0), bad), _net(ConstantHeadLoss(zeta=2.0, area=bad))):
        g.resolve_all_topology()
        assert "area must be positive" in g.elements["x0"]._geometry_error()
        with pytest.raises(ValueError, match="area must be positive"):
            NetworkSolver(g).solve()
    unresolved = PressureLossElement("x", "a", "b", ConstantHeadLoss(zeta=2.0))
    with pytest.raises(ValueError, match="needs a positive area"):
        unresolved._built_in_model()


@pytest.mark.parametrize("order", ORDERS)
def test_a_loss_with_its_coefficients_area_hands_on_the_pipes(order: tuple[str, ...]) -> None:
    g = _losses(order, {}, hole=False)
    g.elements["l1"].correlation = ConstantHeadLoss(zeta=0.5, area=2e-3)
    g.resolve_all_topology()
    assert g.elements["l1"].area == 2e-3
    for name in ("l2", "l3"):
        assert g.elements[name].area == pytest.approx(_pipe_area(PIPE))


def test_the_cold_start_reads_the_losss_own_area() -> None:
    def K(own: float | None, given: float | None) -> float:
        x = PressureLossElement("x", "a", "b", ConstantHeadLoss(zeta=2.0, area=own), area=given)
        return x._seed_resistance(1.2, 1e5, 0.01)

    assert K(OWN, 1.0) == pytest.approx(2.0 / (2.0 * 1.2 * OWN**2))
    assert K(None, OWN) == K(OWN, 1.0)
