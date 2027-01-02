"""Gas that hardly flows or stands still between several walls (#1710).

It carries heat from wall to wall. By the h of the end it last came from, or by a
conductance that faded next to rest, the answer hung on the rounding of no flow.
"""

from __future__ import annotations

import numpy as np
import pytest
from _fd_jacobian import fd_jacobian, scaled_error

import combaero as cb
from combaero.network import (
    ChannelElement,
    ConvectiveSurface,
    FlowNetwork,
    HeatLoss,
    MassFlowBoundary,
    MomentumChamberNode,
    MultiPortChamberElement,
    NetworkMixtureState,
    NetworkSolver,
    PlenumNode,
    PressureBoundary,
    TeeJunctionElement,
    ThermalWall,
    WallLayer,
    _gas_mixing,
)
from combaero.network._eval_context import EvalContext

_AIR = cb.species.dry_air_mass()


def _duct(g: FlowNetwork, e: str, a: str, b: str, D: float, area: float | None = None) -> None:
    surface = {} if area is None else {"surface": ConvectiveSurface(area=area)}
    g.add_element(ChannelElement(e, a, b, length=0.5, diameter=D, **surface))


def _bridge(rows: int = 1, T_l: float = 300.0, T_r: float = 1100.0) -> FlowNetwork:
    """``rows`` ducts in a line, ends at one pressure and in gases of their own,
    between a hot duct and a cold one."""
    g = FlowNetwork()
    for k, T in (("h", 1500.0), ("c", 300.0)):
        g.add_node(MassFlowBoundary(f"{k}i", m_dot=1e-3, Tt=T, Y=_AIR))
        g.add_node(PressureBoundary(f"{k}o", Pt=1.0e5, Tt=300.0, Y=_AIR))
        _duct(g, k, f"{k}i", f"{k}o", 0.03, 0.02)
    ends = []
    for side, T in (("l", T_l), ("r", T_r)):
        g.add_node(PressureBoundary(f"s{side}", Pt=1.02e5, Tt=T, Y=_AIR))
        g.add_node(PlenumNode(side))
        g.add_node(PressureBoundary(f"o{side}", Pt=1.0e5, Tt=T, Y=_AIR))
        _duct(g, f"i{side}", f"s{side}", side, 0.01)
        _duct(g, f"e{side}", side, f"o{side}", 0.01)
        ends.append(side)
    line = ["h", *(f"b{i}" for i in range(rows)), "c"]
    for i in range(rows):
        g.add_node(PlenumNode(f"z{i}"))
        _duct(g, f"b{i}", "l", f"z{i}", 0.004, 0.005)
        _duct(g, f"t{i}", f"z{i}", "r", 0.004)
    for a, b in zip(line, line[1:], strict=False):
        g.add_wall(ThermalWall(f"{a}_{b}", a, b, layers=[WallLayer(1e-3, 20.0)], contact_area=5e-3))
    return g


@pytest.mark.parametrize("rows", [1, 2, 3])
def test_the_answer_does_not_depend_on_the_first_guess(rows: int) -> None:
    """The two branches differ in temperature only, so what crosses is next to
    nothing: between 1e-20 and 1e-10 kg/s, either way. With the fade at 1e-12 kg/s
    outlets differed by up to 880 K; by the h of the end it comes from by 78 K."""
    got = []
    for k in range(5):
        g = _bridge(rows, 700.0, 700.0)
        s = NetworkSolver(g)
        x = np.array(s._build_x0())  # noqa: SLF001
        x *= 1.0 + 1e-3 * (k > 0) * np.random.default_rng(k).normal(size=x.size)
        r = s.solve(x0=x if k else None, timeout=30.0)
        assert r["__success__"], r["__message__"]
        assert all(abs(r[f"b{i}.m_dot"]) < 1e-8 for i in range(rows))
        got.append((r["h.Tt_out"], r["c.Tt_out"]))
    assert np.ptp(got, axis=0).max() < 0.02
    assert got[0][0] < 1499.0 and got[0][1] > 301.0  # it does carry heat


def _at(s: NetworkSolver, m: float) -> np.ndarray:
    x = np.array(s._build_x0())  # noqa: SLF001
    for name, v in (("h", 1e-3), ("c", 1e-3), ("b0", m), ("t0", m)):
        x[s.unknown_names.index(f"{name}.m_dot")] = v
    return x


def test_the_heat_across_goes_through_rest_without_a_step() -> None:
    """300 K at one end and 1100 K at the other: the same heat at rest from either
    side, and little by little that of the gas that comes as it flows."""
    s = NetworkSolver(_bridge())

    def heat(m: float) -> float:
        ctx = EvalContext()
        s._propagate_states(_at(s, m), with_relay=False, ctx=ctx)  # noqa: SLF001
        return float(ctx.wall_results["h_b0"].Q)

    rest = heat(0.0)
    assert rest > 1.0
    for m in (1e-20, 1e-13, 1e-11):
        assert heat(m) == pytest.approx(rest, rel=1e-4)
        assert heat(-m) == pytest.approx(rest, rel=1e-4)
    flows = np.linspace(-1e-6, 1e-6, 81)
    q = np.array([heat(float(m)) for m in flows])
    assert np.abs(np.diff(q)).max() < 0.05 * rest


@pytest.mark.parametrize("m", [3e-9, -2e-8, 1e-7, -2.9e-7, 3.1e-7, 1e-6])
def test_the_slopes_as_it_comes_to_rest(m: float) -> None:
    s = NetworkSolver(_bridge(2))
    x = _at(s, m)
    x[s.unknown_names.index("b1.m_dot")] = -0.3 * m
    J = s._residuals_and_jacobian(x)[1].toarray()  # noqa: SLF001
    assert np.max(scaled_error(J, fd_jacobian(s, x), x)) < 1e-5


@pytest.mark.parametrize("rows", [2, 3])
def test_ducts_at_rest_side_by_side_count_by_what_flows_behind_them(rows: int) -> None:
    """300 K and 1100 K at their ends, each at rest from either: a neighbour at
    rest has the temperature of the end it last came from, and none of its own."""
    s = NetworkSolver(_bridge(rows))
    seen = []
    for way in np.ndindex(*(2,) * rows):
        x = _at(s, 0.0)
        for i, w in enumerate(way):
            for e in "bt":
                x[s.unknown_names.index(f"{e}{i}.m_dot")] = 1e-14 * (1.0 if w else -1.0)
        ctx = EvalContext()
        s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
        seen.append([float(ctx.wall_results[w].Q) for w in s.network.walls])
    assert seen[0][0] > 1.0
    assert np.ptp(seen, axis=0).max() < 1e-4 * seen[0][0]


@pytest.mark.parametrize("m", [4e-8, 1.2e-7])
def test_the_slopes_through_what_is_behind_its_walls(m: float) -> None:
    """The hot duct's inlet moves with its own flow, and the next duct is half at
    rest: the temperature the gas at rest is taken at moves with both."""
    g = _bridge(2)
    g.nodes["hi"].Tt = 600.0
    g.add_node(PlenumNode("hm"))
    hot = g.elements.pop("h")
    _duct(g, "warm", "hi", "hm", 0.03, 0.02)
    _duct(g, "h", "hm", "ho", 0.03, 0.02)
    assert hot.id == "h"
    g.add_node(PressureBoundary("gi", Pt=1.3e5, Tt=1800.0, Y=_AIR))
    g.add_node(PressureBoundary("go", Pt=1.0e5, Tt=300.0, Y=_AIR))
    _duct(g, "gas", "gi", "go", 0.03, 0.02)
    g.add_wall(ThermalWall("w", "gas", "warm", layers=[WallLayer(1e-3, 20.0)]))
    s = NetworkSolver(g)
    x = _at(s, m)
    for name, v in (("warm", 1e-3), ("gas", 0.05), ("b1", -0.4 * m), ("t1", -0.4 * m)):
        x[s.unknown_names.index(f"{name}.m_dot")] = v

    def T(z: np.ndarray) -> np.ndarray:
        ctx = EvalContext()
        s._propagate_states(z, with_relay=False, ctx=ctx)  # noqa: SLF001
        return np.array([float(ctx.rayleigh_exit[e][1]) for e in ("h", "c")])

    relay = s._propagate_states(x, with_relay=True, ctx=EvalContext())  # noqa: SLF001
    for name in ("warm", "b0", "b1", "h"):
        i = s.unknown_names.index(f"{name}.m_dot")
        step = np.zeros(x.size)
        step[i] = 1e-4 * abs(x[i])
        fd = (T(x + step) - T(x - step)) / (2.0 * step[i])
        # Each duct by itself: the hot one's slopes would hide the cold one's.
        for k, e in enumerate(("h", "c")):
            got = relay[f"__rayleigh_exit__{e}"].get(i, {"T": 0.0})["T"]
            assert got == pytest.approx(fd[k], rel=1e-3, abs=1e-6 / step[i]), (name, e)


def _pure(name: str) -> list[float]:
    Y = np.zeros(cb.num_species())
    Y[cb.species_index_from_name(name)] = 1.0
    return Y.tolist()


def _two_gases(rows: int = 1) -> FlowNetwork:
    """Methane at one end of the ducts at rest and CO2 at the other, each gas let in
    through a node of its own."""
    g = _bridge(rows, 700.0, 700.0)
    for side, gas in (("l", "CH4"), ("r", "CO2")):
        for n in (f"s{side}", f"o{side}"):
            g.nodes[n].Y = _pure(gas)
    return g


def _outlets(g: FlowNetwork, seed: int) -> tuple[float, float]:
    s = NetworkSolver(g)
    x = np.array(s._build_x0())  # noqa: SLF001
    x *= 1.0 + 1e-3 * np.random.default_rng(seed).normal(size=x.size)
    r = s.solve(x0=x, timeout=30.0)
    assert r["__success__"], r["__message__"]
    return r["h.Tt_out"], r["c.Tt_out"]


def test_gases_at_rest_mix(monkeypatch: pytest.MonkeyPatch) -> None:
    """What lies in a duct at rest is not the gas the last rounding brought, also
    past a node that is at rest itself: with pure steam there for the far end the
    outlets hung on the sign of 1e-20 kg/s."""
    g = _two_gases(2)
    s = NetworkSolver(g)

    def heats(way: tuple[int, ...]) -> list[float]:
        x = _at(s, 0.0)
        for i, w in enumerate(way):
            for e in "bt":
                x[s.unknown_names.index(f"{e}{i}.m_dot")] = 1e-20 * w
        ctx = EvalContext()
        s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
        return [float(ctx.wall_results[w].Q) for w in s.network.walls]

    seen = [heats(way) for way in ((1, 1), (1, -1), (-1, 1), (-1, -1), (0, 0))]
    assert np.ptp(seen, axis=0).max() < 1e-9 * seen[0][0]
    # By what flows in alone they are apart.
    monkeypatch.setattr(_gas_mixing.GasMixing, "in_duct", lambda *a: None)
    seen = [heats(way) for way in ((1, 1), (-1, -1))]
    assert np.ptp(seen, axis=0).max() > 1e-2 * seen[0][0]


def test_gases_that_mix_hold_over_what_the_solver_settles(monkeypatch: pytest.MonkeyPatch) -> None:
    """Flows come out to some 5e-9 kg/s: the gas must not change over less. By
    molecules alone it does."""

    def change() -> float:
        s = NetworkSolver(_two_gases())

        def heat(m: float) -> float:
            ctx = EvalContext()
            s._propagate_states(_at(s, m), with_relay=False, ctx=ctx)  # noqa: SLF001
            return float(ctx.wall_results["h_b0"].Q)

        return max(abs(heat(m) / heat(0.0) - 1.0) for m in (-5e-9, 5e-9))

    assert change() < 2e-3
    monkeypatch.setattr(_gas_mixing, "SETTLED_FLOW", 0.0)
    assert change() > 1e-2


@pytest.mark.parametrize("m", [0.0, 1e-9, -3e-8, 2e-7, -1e-6, 4e-6])
def test_the_slopes_where_gases_mix(m: float) -> None:
    """At rest those of the flow that starts."""
    s = NetworkSolver(_two_gases(2))
    x = _at(s, m)
    x[s.unknown_names.index("b1.m_dot")] = -0.3 * m
    x[s.unknown_names.index("t1.m_dot")] = -0.3 * m

    def T(z: np.ndarray) -> np.ndarray:
        ctx = EvalContext()
        s._propagate_states(z, with_relay=False, ctx=ctx)  # noqa: SLF001
        return np.array([float(ctx.rayleigh_exit[e][1]) for e in ("h", "c")])

    relay = s._propagate_states(x, with_relay=True, ctx=EvalContext())  # noqa: SLF001
    for name in ("b0", "t0", "b1", "t1"):
        i = s.unknown_names.index(f"{name}.m_dot")
        step = np.zeros(x.size)
        step[i] = max(1e-4 * abs(x[i]), 1e-10)
        fd = (T(x + step) - T(x - step)) / (2.0 * step[i])
        if m == 0.0:
            fd = (T(x + step) - T(x)) / step[i]
        for k, e in enumerate(("h", "c")):
            got = relay[f"__rayleigh_exit__{e}"].get(i, {"T": 0.0})["T"]
            assert got == pytest.approx(fd[k], rel=2e-3, abs=2e-7 / step[i]), (name, e)


def test_a_boundary_given_no_gas_has_air() -> None:
    named, left_out = _bridge(), _bridge()
    for n in ("sl", "ol", "sr", "or"):
        left_out.nodes[n].Y = None
    for g in (named, left_out):
        for n in g.nodes.values():
            if isinstance(n, MassFlowBoundary):
                n.Y = None
    a, b = (NetworkSolver(g).solve(timeout=30.0) for g in (named, left_out))
    assert a["__success__"] and b["__success__"]
    assert a["c.Tt_out"] == pytest.approx(b["c.Tt_out"], abs=1e-9)


def test_the_gas_of_a_dead_end_is_what_reaches_it() -> None:
    """A duct into a boundary without flow has the gas of its open end: none comes
    out of the other, whatever it is said to hold."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("open", Pt=1.0e5, Tt=300.0, Y=_AIR))
    g.add_node(MassFlowBoundary("end", m_dot=0.0, Tt=700.0, Y=_pure("CO2")))
    _duct(g, "d", "open", "end", 0.004, 0.005)
    s = NetworkSolver(g)
    x = np.zeros(len(s._build_x0()))  # noqa: SLF001
    got = s._mixing().in_duct("d", x, lambda n: _pure("CH4"))  # noqa: SLF001
    assert got is not None
    assert pytest.approx(np.asarray(_AIR), abs=1e-12) == got.Y


@pytest.mark.parametrize("kind", ["chamber", "tee"])
def test_the_gas_behind_a_junction_is_what_it_joins(kind: str) -> None:
    """1 part air and 4 parts methane, slowly: taken for a duct with one inlet, a
    chamber gave the wall behind it the wrong gas, h 1.6 instead of 8."""
    g = FlowNetwork()
    for n, m, Y in (("ai", 3e-6, _AIR), ("bi", 1.2e-5, _pure("CH4"))):
        g.add_node(MassFlowBoundary(n, m_dot=m, Tt=600.0, Y=Y))
    g.add_node(PressureBoundary("o", Pt=1.0e5, Tt=300.0, Y=_AIR))
    for n in "abc":
        g.add_node(MomentumChamberNode(n) if kind == "chamber" else PlenumNode(n))
    if kind == "chamber":
        g.add_element(
            MultiPortChamberElement(
                "j",
                inlet_nodes=["a", "b"],
                outlet_nodes=["c"],
                inlet_angles_deg=[0.0, 90.0],
                outlet_angles_deg=[0.0],
                flow_direction="merge",
            )
        )
    else:
        at = {"common_node": "c", "straight_node": "a", "branch_node": "b"}
        g.add_element(TeeJunctionElement("j", **at, theta=1.57, tee_type="merging"))
    for e, a, b, area in (("da", "ai", "a", None), ("db", "bi", "b", None), ("d", "c", "o", 0.03)):
        _duct(g, e, a, b, 0.1, area)
    g.add_wall(ThermalWall("w", "d", None, side_b=HeatLoss(T_ext=1200.0, h=1e3)))
    r = NetworkSolver(g).solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    Y = (0.2 * np.asarray(_AIR) + 0.8 * np.asarray(_pure("CH4"))).tolist()
    gas = NetworkMixtureState(1.0e5, 1.0e5, Tt=r["w.T_aw_a"], m_dot=1.5e-5, Y=Y)
    assert r["w.h_a"] == pytest.approx(g.elements["d"].htc_and_T(gas).h, rel=2e-3)


def test_gases_mix_up_to_where_it_no_longer_matters() -> None:
    """Past MOST_PE a duct's far gas is left out: next to none of it is left there."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("l", Pt=1.0e5, Tt=300.0, Y=_pure("CH4")))
    g.add_node(PressureBoundary("r", Pt=1.0e5, Tt=300.0, Y=_pure("CO2")))
    _duct(g, "d", "l", "r", 0.004, 0.005)
    s = NetworkSolver(g)
    x = np.zeros(len(s._build_x0()))  # noqa: SLF001
    mixing = s._mixing()  # noqa: SLF001
    i = s.unknown_names.index("d.m_dot")
    most = _gas_mixing.MOST_PE * mixing._ducts["d"].g  # noqa: SLF001

    def far(m: float) -> float | None:
        x[i] = m
        got = mixing.in_duct("d", x, lambda n: _AIR)
        return None if got is None else float(got.Y[cb.species_index_from_name("CO2")])

    assert far(0.0) == pytest.approx(0.5, abs=1e-12)
    assert far(1.000001 * most) is None
    assert 0.0 < far(0.999999 * most) < 1e-8


def _dead_leg() -> FlowNetwork:
    """Methane past a tee, whose branch leads to a closed end said to hold air,
    between a hot duct and a cold one."""
    g = FlowNetwork()
    g.add_node(MassFlowBoundary("ai", m_dot=5e-3, Tt=600.0, Y=_pure("CH4")))
    for n in "csb":
        g.add_node(PlenumNode(n))
    g.add_node(PressureBoundary("o", Pt=1.0e5, Tt=300.0, Y=_AIR))
    g.add_node(MassFlowBoundary("end", m_dot=0.0, Tt=300.0, Y=_AIR))
    at = {"common_node": "c", "straight_node": "s", "branch_node": "b"}
    g.add_element(TeeJunctionElement("tee", **at, theta=1.57, tee_type="branching"))
    for e, a, b, D, area in (
        ("da", "ai", "c", 0.05, None),
        ("ds", "s", "o", 0.05, None),
        ("leg", "b", "end", 0.02, 5e-3),
    ):
        _duct(g, e, a, b, D, area)
    for e, T in (("h", 1500.0), ("k", 300.0)):
        g.add_node(MassFlowBoundary(f"{e}i", m_dot=2e-3, Tt=T, Y=_AIR))
        g.add_node(PressureBoundary(f"{e}o", Pt=1.0e5, Tt=300.0, Y=_AIR))
        _duct(g, e, f"{e}i", f"{e}o", 0.03, 0.02)
    for a, b in (("h", "leg"), ("leg", "k")):
        g.add_wall(ThermalWall(f"{a}_{b}", a, b, layers=[WallLayer(1e-3, 20.0)], contact_area=5e-3))
    return g


def test_a_dead_leg_at_a_tee_has_the_gas_that_passes() -> None:
    """Its port's own gas hung on the rounding: 24.2 W across it, or 17.2 W."""
    s = NetworkSolver(_dead_leg())
    r = s.solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    x = np.array(r["__x_solution__"])
    ports = [s.unknown_names.index(n) for n in ("leg.m_dot", "tee.m_dot_branch")]
    Q = []
    for m in (1e-20, -1e-20, 1e-12, -1e-12):
        x[ports] = m
        ctx = EvalContext()
        s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001
        Q.append(float(ctx.wall_results["h_leg"].Q))
    assert np.ptp(Q) < 1e-6 * Q[0]
    gas = s._mixing().in_duct("leg", x, lambda n: _pure("CH4"))  # noqa: SLF001
    assert gas is not None
    assert gas.Y[cb.species_index_from_name("CH4")] == pytest.approx(1.0, abs=1e-9)


@pytest.mark.parametrize("m", [1e-7, -3e-7, 2e-6])
def test_the_slopes_of_the_gas_at_a_tee(m: float) -> None:
    s = NetworkSolver(_dead_leg())
    x = np.array(s._build_x0())  # noqa: SLF001
    flows = {"leg.m_dot": m, "da.m_dot": 4e-7, "ds.m_dot": 3e-7}
    flows |= {"tee.m_dot_com": 5e-7, "tee.m_dot_branch": -2e-7}
    for e, v in flows.items():
        x[s.unknown_names.index(e)] = v
    of = {"c": "CH4", "s": "CO2", "b": "AR"}
    mixing = s._mixing()  # noqa: SLF001

    def Y(z: np.ndarray) -> np.ndarray:
        got = mixing.in_duct("leg", z, lambda n: _pure(of.get(n, "N2")))
        assert got is not None
        return got.Y

    got = mixing.in_duct("leg", x, lambda n: _pure(of.get(n, "N2")))
    assert got is not None
    slopes = got.slopes(lambda n: {})
    for e, v in flows.items():
        i = s.unknown_names.index(e)
        step = np.zeros(x.size)
        step[i] = 1e-5 * abs(v)
        fd = (Y(x + step) - Y(x - step)) / (2.0 * step[i])
        assert np.asarray(slopes.get(i, np.zeros(fd.size))) == pytest.approx(
            fd, rel=1e-5, abs=1e-8 / abs(v)
        ), e


@pytest.mark.parametrize("fed_by", ["boundaries", "a second tee"])
def test_a_tee_without_ducts_at_its_ports_gives_its_own_gas(fed_by: str) -> None:
    """Its port flows are its own unknowns. By the ducts at its ports alone a leg at
    rest had half of each gas, or next to none of the one that passes."""
    g = FlowNetwork()
    for n, m, Y in (("s", 1e-3, _AIR), ("b", 4e-3, _pure("CH4"))):
        g.add_node(MassFlowBoundary(n, m_dot=m, Tt=600.0, Y=Y))
    g.add_node(PlenumNode("c"))
    at = {"common_node": "c", "straight_node": "s", "branch_node": "b"}
    g.add_element(TeeJunctionElement("tee", **at, theta=1.57, tee_type="merging"))
    node, part = "c", 0.8
    if fed_by == "a second tee":
        g.add_node(MassFlowBoundary("b2", m_dot=1e-3, Tt=600.0, Y=_AIR))
        g.add_node(PlenumNode("c2"))
        at = {"common_node": "c2", "straight_node": "c", "branch_node": "b2"}
        g.add_element(TeeJunctionElement("tee2", **at, theta=1.57, tee_type="merging"))
        node, part = "c2", 4.0 / 6.0
    g.add_node(PressureBoundary("o", Pt=1.0e5, Tt=300.0, Y=_AIR))
    g.add_node(MassFlowBoundary("end", m_dot=0.0, Tt=300.0, Y=_pure("CO2")))
    _duct(g, "out", node, "o", 0.05)
    _duct(g, "leg", node, "end", 0.02, 5e-3)
    s = NetworkSolver(g)
    r = s.solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    x = np.array(r["__x_solution__"])
    ctx = EvalContext()
    s._propagate_states(x, with_relay=False, ctx=ctx)  # noqa: SLF001

    def steady(n: str) -> list[float]:
        return ctx.nodes[n].Y if n in ctx.nodes else g.nodes[n].Y

    gas = s._mixing().in_duct("leg", x, steady)  # noqa: SLF001
    assert gas is not None
    assert gas.Y[cb.species_index_from_name("CH4")] == pytest.approx(part, abs=1e-6)


def test_a_balance_with_next_to_nothing_given_keeps_its_digits() -> None:
    """Three gases that exchange 1e-3 among themselves, with 1e-22 of two given ones:
    by the ratio of those, and its slope by one of them. A plain solver gives mass
    fractions in the thousands."""
    a, b = 1e-22, 3e-22
    W = 1e-3 * (np.ones((3, 3)) - np.eye(3))
    lack = np.array([a, 0.0, b])
    given = np.array([[a, 0.0], [0.0, 0.0], [0.0, b]])
    dW, dlack, dgiven = np.zeros((3, 3, 1)), np.zeros((3, 1)), np.zeros((3, 2, 1))
    dlack[0, 0] = dgiven[0, 0, 0] = 1.0
    found = _gas_mixing.balance(W, lack, given, dW, dlack, dgiven)
    assert found is not None
    y, dy = found
    assert y == pytest.approx(np.tile([0.25, 0.75], (3, 1)), rel=1e-12)
    slope = b / (a + b) ** 2
    assert dy[:, 0, 0] == pytest.approx(np.full(3, slope), rel=1e-9)
    assert dy[:, 1, 0] == pytest.approx(np.full(3, -slope), rel=1e-9)
    assert _gas_mixing.balance(W, 0 * lack, 0 * given, dW, dlack, dgiven) is None


def test_the_slopes_of_a_balance() -> None:
    rng = np.random.default_rng(4)
    W = rng.uniform(0.1, 1.0, (4, 4)) * (1.0 - np.eye(4))
    lack, given = rng.uniform(0.1, 1.0, 4), rng.uniform(0.1, 1.0, (4, 2))
    at = (W, lack, given)
    by = (
        rng.normal(size=(4, 4, 1)) * (1.0 - np.eye(4))[:, :, None],
        rng.normal(size=(4, 1)),
        rng.normal(size=(4, 2, 1)),
    )
    y, dy = _gas_mixing.balance(*at, *by)
    plain = np.linalg.solve(np.diag(W.sum(axis=1) + lack) - W, given)
    assert y == pytest.approx(plain, rel=1e-12)
    ends = [
        _gas_mixing.balance(*(a + h * d[..., 0] for a, d in zip(at, by, strict=True)), *by)[0]
        for h in (1e-6, -1e-6)
    ]
    assert dy[..., 0] == pytest.approx((ends[0] - ends[1]) / 2e-6, rel=1e-6, abs=1e-8)
