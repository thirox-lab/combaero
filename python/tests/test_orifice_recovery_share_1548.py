"""An orifice recovers the pressure of the jet its pipes beyond carry (#1548).

ISO 5167-2's permanent loss is for one flow through two pipes. Whether a jet
recovered was decided by the drawing: a single pipe wider than the bore at the
far node. An idle 25 mm pipe beside a vent put the whole recovery on, 28 %
more flow; a second pipe took it off; and where a growing bore reached the
pipe's diameter the flow fell by a fifth. The pipes beyond now carry a share r
of the jet away, by their own flows, and that share recovers.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian

import combaero as cb
from combaero import _solver_tools
from combaero.network import (
    ChannelElement,
    FlowNetwork,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)

Y_AIR = list(cb.species.dry_air_mass())


def _net(
    bore: float = 0.02,
    vent: float = 0.03,
    pipes: tuple[tuple[float, float], ...] = (),
    corr: str = "fixed",
    flip: bool = False,
    chamber: bool = False,
    regime: str = "compressible",
) -> FlowNetwork:
    """A 30 mm pipe -> q -> orifice -> v -> a hole of ``vent``, with ``pipes``
    of (diameter, length) beside it, drawn against the flow by ``flip``."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("a", Pt=2.0e5, Tt=400.0, Y=Y_AIR))
    g.add_node(PressureBoundary("o", Pt=1.7e5, Tt=300.0, Y=Y_AIR))
    g.add_node(PlenumNode("q"))
    v = MomentumChamberNode("v", area=2e-3, regime=regime) if chamber else PlenumNode("v")
    g.add_node(v)
    g.add_element(ChannelElement("e", "a", "q", length=0.3, diameter=0.03, regime=regime))
    Cd = 0.7 if corr == "fixed" else None
    x = OrificeElement(
        "x", "q", "v", Cd=Cd, diameter=bore, correlation=corr, plate_thickness=0.02, regime=regime
    )
    g.add_element(x)
    if vent > 0.0:
        hole = {"Cd": 0.7, "correlation": "fixed", "in_pipe": False, "regime": regime}
        g.add_element(OrificeElement("h", "v", "o", diameter=vent, **hole))
    for i, (D, L) in enumerate(pipes):
        ends = ("o", "v") if flip else ("v", "o")
        g.add_element(ChannelElement(f"t{i}", *ends, length=L, diameter=D, regime=regime))
    return g


def _solve(g: FlowNetwork) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(g).solve()
    assert r["__success__"], r["__message__"]
    return r


@pytest.mark.parametrize("corr", ["fixed", "ReaderHarrisGallagher", "IdelchikThick"])
@pytest.mark.parametrize("pipe", [(0.0005, 0.1), (0.025, 4000.0)], ids=["hairline", "idle"])
def test_a_pipe_that_carries_nothing_recovers_nothing(pipe: tuple[float, float], corr: str) -> None:
    r, plain = _solve(_net(pipes=(pipe,), corr=corr)), _solve(_net(corr=corr))
    assert 0.0 < r["x.pressure_recovery"] < 0.02
    assert plain["x.pressure_recovery"] == 0.0
    assert r["x.m_dot"] == pytest.approx(plain["x.m_dot"], rel=1e-2)


def test_the_recovery_is_the_pipes_share_of_the_jet() -> None:
    """One pipe, two, and the same drawn against the flow."""
    one = _solve(_net(pipes=((0.025, 0.1),)))
    assert one["x.pressure_recovery"] == pytest.approx(one["t0.m_dot"] / one["x.m_dot"], rel=1e-6)
    two = _solve(_net(pipes=((0.025, 0.1), (0.018, 0.1))))
    share = (two["t0.m_dot"] + two["t1.m_dot"]) / two["x.m_dot"]
    assert two["x.pressure_recovery"] == pytest.approx(share, rel=1e-6)
    assert share > one["x.pressure_recovery"] > 0.3
    flipped = _solve(_net(pipes=((0.025, 0.1), (0.018, 0.1)), flip=True))
    assert flipped["x.m_dot"] == pytest.approx(two["x.m_dot"], rel=1e-7)


def test_alone_the_pipe_beyond_recovers_the_whole_jet() -> None:
    """In line, and with a hairline vent beside it: ISO's plate, unchanged."""
    alone = _solve(_net(vent=0.0, pipes=((0.03, 0.3),)))
    assert alone["x.pressure_recovery"] == 1.0
    leak = _solve(_net(vent=1e-5, pipes=((0.03, 0.3),)))
    assert leak["x.m_dot"] == pytest.approx(alone["x.m_dot"], rel=1e-4)


@pytest.mark.parametrize("corr", ["fixed", "ReaderHarrisGallagher", "IdelchikThick"])
def test_the_flow_rises_through_the_pipe_beyonds_diameter(corr: str) -> None:
    """Only a pipe wider than the bore recovered: 19 to 22 % less flow at it."""
    bores = [0.013, 0.0149, 0.01499, 0.015, 0.01501, 0.0152, 0.017]
    m = np.array(
        [_solve(_net(d, vent=0.015, pipes=((0.015, 0.1),), corr=corr))["x.m_dot"] for d in bores]
    )
    assert np.all(np.diff(m) > 0.0)
    assert m[4] / m[2] - 1.0 < 5e-3


def test_the_loss_is_the_mass_average_of_the_two_shares() -> None:
    """r of the jet loses k dp, the rest dp and the approach head."""
    args = (1.95e5, 2.0e5, 1.8e5, 0.6, 0.7, False)
    p1, Pt, Pt_far = args[:3]
    k = cb.permanent_loss_ratio_and_dC(0.6, 0.7)[0]
    for r in (0.0, 0.3, 1.0):
        t = _solver_tools.orifice_tap_pressure_and_jacobian(*args, r)
        dp = p1 - t.p_tap
        assert Pt - Pt_far == pytest.approx(r * k * dp + (1.0 - r) * (dp + Pt - p1), rel=1e-12)
    whole = _solver_tools.orifice_tap_pressure_and_jacobian(*args)
    assert whole.p_tap == p1 - (Pt - Pt_far) / k
    assert _solver_tools.orifice_tap_pressure_and_jacobian(*args, 0.0).p_tap == pytest.approx(
        Pt_far, rel=1e-14
    )
    h = 1e-6
    up, dn = (_solver_tools.orifice_tap_pressure_and_jacobian(*args, 0.4 + s) for s in (h, -h))
    mid = _solver_tools.orifice_tap_pressure_and_jacobian(*args, 0.4)
    assert mid.d_dcarried == pytest.approx((up.p_tap - dn.p_tap) / (2 * h), rel=1e-7)
    with pytest.raises(ValueError, match="carried"):
        _solver_tools.orifice_tap_pressure_and_jacobian(*args, 1.5)


@pytest.mark.parametrize("vent", [0.03, 0.0], ids=["beside a vent", "pipes alone"])
@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
@pytest.mark.parametrize("corr", ["fixed", "ReaderHarrisGallagher", "IdelchikThick"])
def test_the_rows_partials_are_exact(corr: str, regime: str, vent: float) -> None:
    pipes = ((0.025, 0.1), (0.018, 0.1))
    g = _net(vent=vent, pipes=pipes, corr=corr, flip=True, chamber=True, regime=regime)
    s = NetworkSolver(g)
    s.network.resolve_all_topology()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s._build_x0()
    names = s.unknown_names
    row = next(i for i, (o, _) in enumerate(s._row_kinds(np.ones(len(names)))) if "x" in o)
    at = {"q.Pt": 1.95e5, "q.P": 1.95e5, "v.Pt": 1.8e5, "v.P": 1.785e5, "e.m_dot": 0.07}
    at |= {"h.m_dot": 0.03, "x.m_dot": 0.07}
    # Drawn out of o: they carry 0.6 and all of it away, one of them feeds v.
    for t0, t1 in ((-0.03, -0.012), (-0.06, -0.03), (-0.03, 0.01)):
        x = np.array([{**at, "t0.m_dot": t0, "t1.m_dot": t1}[n] for n in names])
        _, J = s._residuals_and_jacobian(x)
        J = np.asarray(J.toarray() if hasattr(J, "toarray") else J)[row]
        fd = fd_jacobian(s, x)[row]
        np.testing.assert_allclose(J * np.abs(x), fd * np.abs(x), atol=3e-7)
        if t1 > 0.0:
            assert J[names.index("t1.m_dot")] == 0.0
        assert J[names.index("t0.m_dot")] != 0.0 or t0 == -0.06


def test_the_flow_meets_the_lost_jets_as_the_pipe_beyond_runs_dry() -> None:
    """Into a chamber of 1.5 kPa dynamic head: nothing carried away, the jet
    expands to its static, however little less than nothing the pipe carries."""
    g = _net(pipes=((0.025, 0.1),), chamber=True)
    s = NetworkSolver(g)
    s.network.resolve_all_topology()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s._build_x0()
    names = s.unknown_names
    row = next(i for i, (o, _) in enumerate(s._row_kinds(np.ones(len(names)))) if "x" in o)
    at = {"q.Pt": 1.82e5, "q.P": 1.82e5, "v.Pt": 1.8e5, "v.P": 1.785e5, "e.m_dot": 0.05}
    at |= {"h.m_dot": 0.05, "x.m_dot": 0.05}

    def flow(t0: float) -> float:
        x = np.array([{**at, "t0.m_dot": t0}[n] for n in names])
        return 0.05 - float(s._residuals_and_jacobian(x)[0][row])

    dry = flow(-1e-3)
    assert flow(0.0) == dry
    assert flow(1e-9) == pytest.approx(dry, rel=1e-6)
    assert abs(flow(0.05) / dry - 1.0) > 0.05
