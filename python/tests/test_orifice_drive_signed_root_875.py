"""An in-pipe orifice's consistent flow follows its drive (#875).

With a velocity of approach the orifice row solves m* = m_calc(m*, x), and
m_calc read |m| through the approach pipe's static pressure. An outer
iterate above the flux at which that static falls to the outlet pressure
gives m_calc < 0; the inner solve then followed the mirrored branch down to
the approach pipe's choke and stopped on a spurious reversed root tens of
times the true flow, where the row has no pressure column at all. A fixed Cd
0.98 at beta 0.95 (the liner-cooling example's exits, lumped by #874 as a
workaround and back in their pipes since) hit it and the coupled solve
stopped making progress; test_combustor_liner_cooling_coupled covers them.

On the mirrored side the slope of m_calc at |a| = m* is +x^2 with
x = C E beta^2 (the jet's effective area over the pipe's): it is the
fixed-point step's growth factor there, so the spurious root is only reached
for x > 1. Measured on the hot-exit network below: none at x = 0.999 from
iterates up to 1000x the root; from 27x at x = 1.001, 9.7x at x = 1.01, 3.2x
at x = 1.10 and 1.28x at x = 2.05 (Cd 0.98, beta 0.95).

Only what arrives in the pipe brings a head now (#1556): that side has no
root at all, where a guard used to look for the other one.
"""

import math
import warnings

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    FlowNetwork,
    MassFlowBoundary,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)
from combaero.network.components import NetworkMixtureState

T_HOT = 1758.0
P_HOT = 20.0 * 101325.0 * 0.98
D_PIPE = 0.30
DPT = 1000.0
Y_AIR = cb.mole_to_mass(cb.species.dry_air())


def _hot_exit(cd: float, beta: float, regime: str = "incompressible") -> FlowNetwork:
    """The liner example's hot side, without the wall: a 0.3 m annulus at
    25 m/s discharging through a fixed-Cd orifice in its pipe."""
    rho = cb.density(T_HOT, P_HOT, cb.species.dry_air())
    m_dot = rho * 25.0 * math.pi * D_PIPE**2 / 4.0
    net = FlowNetwork()
    net.add_node(MassFlowBoundary("hot_inlet", m_dot=m_dot, Tt=T_HOT, Y=Y_AIR))
    net.add_node(PlenumNode("hot_exit"))
    net.add_node(PressureBoundary("hot_outlet", Pt=P_HOT))
    net.add_element(
        ChannelElement(
            id="hot_channel",
            from_node="hot_inlet",
            to_node="hot_exit",
            length=0.35,
            diameter=D_PIPE,
            roughness=0.0,
        )
    )
    net.add_element(
        OrificeElement(
            id="orf",
            from_node="hot_exit",
            to_node="hot_outlet",
            Cd=cd,
            correlation="fixed",
            in_pipe=True,
            diameter=D_PIPE * beta,
            regime=regime,
        )
    )
    return net


def _orifice(cd: float, beta: float, regime: str = "incompressible") -> OrificeElement:
    net = _hot_exit(cd, beta, regime)
    net.resolve_all_topology()
    return net.elements["orf"]


def _row(e: OrificeElement, m_it: float, dpt: float = DPT) -> tuple[float, float]:
    """(m*, d(row)/d(upstream Pt)) at the outer iterate m_it."""
    up = NetworkMixtureState(Tt=T_HOT, P=P_HOT + dpt, Pt=P_HOT + dpt, Y=Y_AIR, m_dot=m_it)
    down = NetworkMixtureState(Tt=T_HOT, P=P_HOT, Pt=P_HOT, Y=Y_AIR, m_dot=0.0)
    r, j = e.residuals(up, down)
    return m_it - r[0], j[0].get("hot_exit.Pt", 0.0) + j[0].get("hot_exit.P", 0.0)


def test_reproducer_cd_098_beta_095_in_pipe_converges() -> None:
    """The #875 case: it stopped with 'not making good progress'."""
    net = _hot_exit(0.98, 0.95)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        sol = NetworkSolver(net).solve()
    assert sol["__success__"]
    assert not [w for w in caught if "did not converge" in str(w.message)]
    assert sol["orf.m_dot"] == pytest.approx(net.nodes["hot_inlet"].m_dot, rel=1e-9)


@pytest.mark.parametrize("regime", ["incompressible", "compressible"])
@pytest.mark.parametrize("ratio", [1.0, 1.2, 1.5, 2.0, 3.0])
def test_inner_root_has_the_sign_of_the_drive(regime: str, ratio: float) -> None:
    """From any iterate the row's m* is the forward root, and its pressure
    column is the true one (FD), not the choked branch's zero."""
    e = _orifice(0.98, 0.95, regime)
    root, _ = _row(e, 1e-3)
    assert root > 0.0
    m_star, d_an = _row(e, ratio * root)
    assert m_star == pytest.approx(root, rel=1e-9)
    h = 1e-2
    r0 = ratio * root - _row(e, ratio * root)[0]
    r1 = ratio * root - _row(e, ratio * root, DPT + h)[0]
    assert d_an == pytest.approx((r1 - r0) / h, rel=1e-4)
    assert d_an < -1e-3


@pytest.mark.parametrize("x", [0.99, 1.01, 2.05])
@pytest.mark.parametrize("beta", [0.85, 0.95])
def test_no_iterate_leads_to_a_flow_against_the_drive(beta: float, x: float) -> None:
    """Either side of C E beta^2 = 1, and at the liner's 2.05."""
    e = _orifice(x * math.sqrt(1.0 - beta**4) / beta**2, beta)
    root, _ = _row(e, 1e-3)
    assert root > 0.0
    for q in np.geomspace(0.1, 100.0, 120):
        for m in (q * root, -q * root):
            assert _row(e, m)[0] == pytest.approx(root, rel=1e-9)
