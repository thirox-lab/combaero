"""A surface's slopes at exactly zero flow are those of a vanishing one (#1633).

``channel_smooth`` skipped all its derivatives at zero velocity: dT_aw/dT read
0, though T_aw is the gas's own temperature there, dh/dT read 0 and dh/dY was
empty, though a laminar h = Nu k / D moves with k. h and T_aw were right.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    CombustorNode,
    ConvectiveSurface,
    FlowNetwork,
    ImpingementModel,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PinFinModel,
    PlenumNode,
    PressureBoundary,
    RibbedModel,
    SingleJetImpingementModel,
    SmoothModel,
    ThermalWall,
    WallLayer,
)
from combaero.network._eval_context import EvalContext

_X = list(cb.species.dry_air())
_Y = list(cb.species.dry_air_mass())
_D, _L = 0.01, 0.5
_A = math.pi / 4.0 * _D**2

_MODELS = {
    "gnielinski": SmoothModel(),
    "rough": SmoothModel(roughness=1e-4),
    "dittus_boelter": SmoothModel(correlation="dittus_boelter"),
    "sieder_tate": SmoothModel(correlation="sieder_tate"),
    "petukhov": SmoothModel(correlation="petukhov"),
    "ribbed": RibbedModel(e_D=0.06, p_e=10.0, W_H=1.0, alpha_deg=60.0),
    "pin_fins": PinFinModel(pin_diameter=0.003, S_D=2.5, X_D=2.5),
    "jets": ImpingementModel(d_jet=0.001, z_d=2.0, xn_d=5.0, yn_d=4.0),
    "single_jet": SingleJetImpingementModel(d_jet=0.003, R_D=6.0),
}
_SLOPES = ("dh_dT", "dT_aw_dmdot", "dT_aw_dT", "dT_aw_dP", "dh_dmdot", "dh_dY", "dT_aw_dY")
#: channel_smooth's own result carries these too.
_CHANNEL = ("dq_dmdot", "dq_dT", "dq_dT_hot", "ddP_dmdot", "ddP_dvelocity", "ddP_dT")


@pytest.mark.parametrize("name", _MODELS)
@pytest.mark.parametrize("area", [_A, 3.0 * _A])
def test_the_slopes_at_rest_are_the_limit(name: str, area: float) -> None:
    surface = ConvectiveSurface(area=0.01, model=_MODELS[name], f_multiplier=1.3)
    rest, small = (
        surface.htc_and_T(800.0, 2e5, _X, u, _D, _L, T_hot=1000.0, flow_area=area)
        for u in (0.0, 1e-15)
    )
    assert rest.h == pytest.approx(small.h, rel=1e-9)
    assert rest.dT_aw_dT == 1.0
    assert rest.dh_dT != 0.0
    assert len(rest.dh_dY) == len(_X)
    for k in _SLOPES + _CHANNEL:
        if not hasattr(small, k):
            assert k in _CHANNEL
            continue
        want = np.asarray(getattr(small, k), dtype=float)
        # An htc that starts quadratically has the flow slope 0 at rest.
        tol = 1e-5 if k == "dh_dmdot" and name in ("pin_fins", "single_jet", "jets") else 1e-9
        assert np.asarray(getattr(rest, k), dtype=float) == pytest.approx(
            want, rel=1e-6, abs=max(tol, 1e-9 * float(np.max(np.abs(want))))
        ), k


def test_the_pressure_drop_starts_laminar() -> None:
    """d(dP)/d(m_dot) at rest is Hagen-Poiseuille's, 32 mu L / (rho D^2 A)."""
    r = cb.channel_smooth(800.0, 2e5, _X, 0.0, _D, _L)
    rho, mu = cb.density(800.0, 2e5, _X), cb.viscosity(800.0, 2e5, _X)
    assert r.dP == 0.0
    assert r.ddP_dmdot == pytest.approx(32.0 * mu * _L / (rho * _D**2 * _A), rel=1e-12)


@pytest.mark.parametrize("kind", ["combustor", "chamber"])
def test_a_wall_on_a_node_at_rest_moves_with_its_gas(kind: str) -> None:
    """A wall between a node nothing flows through and a cooling channel: the
    coolant's temperature moves with the node's, here through the split of the
    two streams mixed ahead of it. It read 0.094 K/(kg/s) for 311."""
    g = FlowNetwork()
    boundaries = (
        ("hot", 2.02e5, 1200.0),
        ("mild", 2.02e5, 700.0),
        ("out", 2e5, 300.0),
        ("cold", 2.02e5, 500.0),
    )
    for nid, Pt, Tt in boundaries:
        g.add_node(PressureBoundary(nid, Pt=Pt, Tt=Tt, Y=_Y))
    g.add_node(PlenumNode("mix"))
    g.add_node(PlenumNode("cool"))
    kw = {"area": 3e-3, "Dh": 0.06, "surface": ConvectiveSurface(area=0.05)}
    g.add_node(
        CombustorNode("k", method="complete", **kw)
        if kind == "combustor"
        else MomentumChamberNode("k", **kw)
    )
    for eid, a, b in (
        ("h", "hot", "mix"),
        ("m", "mild", "mix"),
        ("by", "mix", "out"),
        ("in", "mix", "k"),
        ("ex", "k", "out"),
        ("c2", "cool", "out"),
    ):
        g.add_element(OrificeElement(eid, a, b, Cd=0.7, diameter=0.01, correlation="fixed"))
    g.add_element(
        ChannelElement(
            "c1", "cold", "cool", length=1.0, diameter=0.02,
            surface=ConvectiveSurface(area=math.pi * 0.02),
        )
    )  # fmt: skip
    g.add_wall(ThermalWall(id="w", element_a="k", element_b="c1", layers=[WallLayer(0.001, 20.0)]))
    s = NetworkSolver(g)
    x = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    idx = {n: i for i, n in enumerate(s.unknown_names)}
    flows = {"h": 0.01, "m": 0.01, "by": 0.02, "in": 0.0, "ex": 0.0, "c1": 0.01, "c2": 0.01}
    for eid, m in flows.items():
        x[idx[f"{eid}.m_dot"]] = m

    def T_cool(x: np.ndarray) -> float:
        ctx = EvalContext()
        s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
        return ctx.nodes["cool"].Tt

    relay = s._propagate_states(x, ctx=EvalContext())  # noqa: SLF001
    i, step = idx["h.m_dot"], 1e-6
    up, dn = x.copy(), x.copy()
    up[i] += step
    dn[i] -= step
    fd = (T_cool(up) - T_cool(dn)) / (2.0 * step)
    assert fd > 100.0
    assert relay["cool"][i]["T"] == pytest.approx(fd, rel=1e-5)
