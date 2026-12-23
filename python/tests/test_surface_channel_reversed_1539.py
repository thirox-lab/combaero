"""A ribbed or pin-fin channel reads the gas it carries, however drawn (#1539).

Its drop read the declared inlet's density and viscosity in both directions:
the outlet's in a reversed channel. With 700 K at one end and 300 K at the
other the same duct passed 53 % (ribs) and 68 % (pins) more when drawn against
its flow. The smooth channel follows its flow since #554.
"""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian

import combaero as cb
from combaero.network import (
    ChannelElement,
    ConvectiveSurface,
    FlowNetwork,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PinFinModel,
    PlenumNode,
    PressureBoundary,
    RibbedModel,
    SmoothModel,
)
from combaero.network.components import NetworkMixtureState

Y_AIR = list(cb.species.dry_air_mass())
MODELS = {"ribbed": RibbedModel, "pin_fin": PinFinModel}
ALL_MODELS = {**MODELS, "smooth": SmoothModel}


def _net(kind: str, regime: str, flip: bool, middle: str = "none") -> FlowNetwork:
    """``ch`` between a (700 K) and b (300 K), or, with a ``middle`` node,
    between a and it, beside a small orifice; the gas runs from a to b
    whichever way ``ch`` is drawn."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=2.2e5, Tt=700.0, Y=Y_AIR))
    g.add_node(PressureBoundary("b", Pt=2.0e5, Tt=300.0, Y=Y_AIR))
    end = "b"
    if middle != "none":
        end = "m"
        g.add_node(PlenumNode("m"))
        g.add_element(OrificeElement("o", "a", "m", Cd=0.7, diameter=0.002, correlation="fixed"))
        g.add_element(
            ChannelElement("tail", "m", "b", length=0.5, diameter=0.02, regime="incompressible")
        )
    ends = (end, "a") if flip else ("a", end)
    surface = ConvectiveSurface(area=0.01, model=ALL_MODELS[kind]())
    g.add_element(
        ChannelElement("ch", *ends, length=0.1, diameter=0.01, regime=regime, surface=surface)
    )
    return g


def _solve(g: FlowNetwork) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve()
    assert r["__success__"], r["__message__"]
    return s, r


@pytest.mark.parametrize("middle", ["none", "plenum"])
@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize("kind", sorted(MODELS))
def test_the_drawing_does_not_matter(kind: str, regime: str, middle: str) -> None:
    (_, fwd), (_, rev) = (_solve(_net(kind, regime, flip, middle)) for flip in (False, True))
    assert rev["ch.m_dot"] == pytest.approx(-fwd["ch.m_dot"], rel=2e-6)
    # The end the gas comes from reports the state its drop reads (#926).
    assert rev["ch.mach_out"] == pytest.approx(fwd["ch.mach_in"], rel=2e-6)


@pytest.mark.parametrize("middle", ["none", "plenum"])
@pytest.mark.parametrize("kind", sorted(MODELS))
def test_a_reversed_rows_partials_are_exact(kind: str, middle: str) -> None:
    s, r = _solve(_net(kind, "compressible", True, middle))
    names = s.unknown_names
    x = np.array([float(r[k]) for k in names])
    row = next(i for i, (owner, _) in enumerate(s._row_kinds(x)) if "ch" in owner)
    i_m = names.index("ch.m_dot")
    # The root, off it, and either side of zero flow, where the two ends' gas
    # hand over.
    for m in (x[i_m], 0.7 * x[i_m], -2e-4, -3e-5, 0.0, 3e-5, 2e-4):
        x[i_m] = m
        _, J = s._residuals_and_jacobian(x)
        J = np.asarray(J.toarray() if hasattr(J, "toarray") else J)[row]
        sc = np.maximum(np.abs(x), 1e-3)
        fd = fd_jacobian(s, x)[row]
        # In Pa: the drop is 2e4, the differences' own noise a few 1e-3.
        atol = 2e-6 * np.max(np.abs(J * sc)) + 1e-2
        np.testing.assert_allclose(J * sc, fd * sc, rtol=0.0, atol=atol)


@pytest.mark.parametrize("kind", sorted(MODELS))
def test_the_direction_switch_is_smooth_and_takes_no_flow_to_make(kind: str) -> None:
    """The drop and its slope vanish at zero flow, so the row needs no blend:
    at 0.1 g/s, the width of the smooth duct's, it reads one end's gas alone."""
    s = NetworkSolver(_net(kind, "compressible", False))
    s.network.resolve_all_topology()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s._build_x0()
    el = s.network.elements["ch"]

    def drop(m: float, T_out: float = 300.0) -> tuple[float, float]:
        a = NetworkMixtureState(P=2.2e5, Pt=2.2e5, Tt=700.0, m_dot=m, Y=Y_AIR)
        b = NetworkMixtureState(P=2.0e5, Pt=2.0e5, Tt=T_out, m_dot=m, Y=Y_AIR)
        res, jac = el.residuals(a, b)
        return a.Pt - b.Pt - res[0], -jac[0]["ch.m_dot"]

    assert drop(1e-4) == drop(1e-4, T_out=1500.0)
    assert drop(-1e-4) != drop(-1e-4, T_out=1500.0)
    typical = drop(1e-3)[1]
    for m in (1e-7, 0.0, -1e-7):
        dP, slope = drop(m)
        assert abs(dP) < 1e-3 and 0.0 <= slope < 5e-3 * typical


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize("kind", ["pin_fin", "ribbed", "smooth"])
def test_the_report_is_of_the_gas_the_duct_carries(kind: str, regime: str) -> None:
    """f, htc and the rest of the surface group, beside a plenum that also
    takes cold gas: reported at that plenum, a reversed channel's htc and T_aw
    were not those its wall reads (#1543), nor a pin bank's f its row's."""

    def net(flip: bool) -> FlowNetwork:
        g = _net(kind, regime, flip, "plenum")
        g.add_node(PressureBoundary("c", Pt=2.3e5, Tt=300.0, Y=Y_AIR))
        g.add_element(OrificeElement("j", "c", "m", Cd=0.7, diameter=0.008, correlation="fixed"))
        return g

    (_, fwd), (_, rev) = (_solve(net(flip)) for flip in (False, True))
    assert rev["ch.m_dot"] == pytest.approx(-fwd["ch.m_dot"], rel=1e-5)
    assert abs(fwd["m.Tt"] - 700.0) > 100.0
    for key in ("f", "htc", "T_aw", "Nu", "Re_surface", "f_surface", "surface_extrapolated"):
        assert rev[f"ch.{key}"] == pytest.approx(fwd[f"ch.{key}"], rel=1e-5), key


@pytest.mark.parametrize("field", ["e_D", "p_e"])
@pytest.mark.parametrize("value", [0.0, -0.1, math.nan, math.inf])
def test_ribs_of_no_size_are_refused(field: str, value: float) -> None:
    """e_D = p_e = 0, the defaults until #1541, gave a friction factor of
    1.6e7 and a converged flow ten thousand times too small."""
    with pytest.raises(ValueError, match=field):
        RibbedModel(**{field: value})


def test_the_default_rib_is_the_guis() -> None:
    from gui.backend.schemas import RibbedModelData

    ours, guis = RibbedModel(), RibbedModelData()
    assert (ours.e_D, ours.p_e) == (guis.e_D, guis.p_e)
    f, _ = cb.rib_channel_friction(
        cb.han_1988_orthogonal(), cb.RibGeometry(e_D=ours.e_D, p_e=ours.p_e, W_H=1.0), 3e4, 2
    )
    assert 0.05 < f < 0.3


@pytest.mark.parametrize("kind", sorted(MODELS))
def test_each_end_answers_for_itself(kind: str) -> None:
    """Reversed out of a reservoir into a moving chamber, the drop reads the
    duct's state at the reservoir; the drawn inlet's kind of node is not asked."""
    m, area = 0.02, math.pi * 0.01**2 / 4
    hot = NetworkMixtureState(P=2.6e5, Pt=2.6e5, Tt=600.0, m_dot=-m, Y=Y_AIR)
    far = NetworkMixtureState(P=2.0e5, Pt=2.1e5, Tt=300.0, m_dot=-m, Y=Y_AIR)
    el = ChannelElement(
        "ch",
        "c",
        "p",
        length=0.1,
        diameter=0.01,
        surface=ConvectiveSurface(area=0.01, model=MODELS[kind]()),
    )
    el._upstream_node, el._downstream_node = MomentumChamberNode("c", area=area), PlenumNode("p")
    feed = el._surface_rest_feed(hot, -m, area, forward=False)
    assert feed is not None and feed.P < 0.99 * hot.P
    assert el._surface_rest_feed(far, -m, area, forward=True) is None


def test_a_gui_file_with_ribs_of_no_height_names_its_channel() -> None:
    from gui.backend.graph_builder import _named_surface_model
    from gui.backend.schemas import RibbedModelData

    with pytest.raises(ValueError, match="surface of 'duct_7'.*e_D"):
        _named_surface_model(RibbedModelData(e_D=0.0), "duct_7")
