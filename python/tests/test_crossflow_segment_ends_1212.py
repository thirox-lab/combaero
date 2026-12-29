"""What a crossflow segment pays at an end with no station, in every row form.

Four defects of one kind. The heads at the ends were formed by the flow
regime, not by the form of the row: a compressible ribbed or pin-fin segment,
which runs the pressure-form row, had none (-47 to +30 %, #1212). A feed from a
moving chamber paid no head (+255 % forward, -28 % reversed, #1152), and a
reversed taper no area change (-37 %, #1153). An ``entry_K`` at a neighbour's
station charged the head twice (-27 %, #1154).

The two regimes are written independently of each other here, the mass-flow row
through its end states and the pressure-form row through terms, and must agree
to O(Ma^2).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

import combaero as cb
from combaero import _solver_tools
from combaero.network import (
    ChannelElement,
    ConvectiveSurface,
    CrossflowSegmentElement,
    FlowNetwork,
    ImpingementCrossflowElement,
    LosslessConnectionElement,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    RibbedModel,
)
from combaero.network.components import NetworkMixtureState, _moving_head, _moving_total_P

sys.path.insert(0, str(Path(__file__).parent))
from _fd_jacobian import fd_jacobian, scaled_error  # noqa: E402
from _station_balance import isentropic_flux  # noqa: E402

_AIR = cb.species.dry_air_mass()
_BLEED = cb.STATION_KAPPA_BLEED_BASSETT
_AREA = 5e-4
_ENDS = ("boundary", "plenum", "chamber")


def _seg(eid: str, a: str, b: str, regime: str, ribbed: bool, **kw: object) -> object:
    kw.setdefault("area", _AREA)
    e = CrossflowSegmentElement(eid, a, b, length=0.05, regime=regime, **kw)
    if ribbed:
        e.surface = ConvectiveSurface(area=0.01, model=RibbedModel(e_D=0.05, p_e=10.0, W_H=1.0))
    return e


def _net(
    ends: tuple[str, str],
    regime: str,
    *,
    station: str = "to",
    ribbed: bool = False,
    taper: float = 1.0,
    reverse: bool = False,
    dp: float = 500.0,
    entry_K: float | None = None,
) -> FlowNetwork:
    """Segment x and a neighbour between 1 bar + ``dp`` and 1 bar, a station
    at x's ``station`` end; ``ends``: what feeds the chain and what it runs
    into (a boundary, or a plenum or a momentum chamber before it). x tapers
    to ``taper`` of its area."""
    g = FlowNetwork()
    hi, lo = (1.0e5, 1.0e5 + dp) if reverse else (1.0e5 + dp, 1.0e5)
    g.add_node(PressureBoundary("P1", Pt=hi, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("P2", Pt=lo, Tt=300.0, Y=_AIR))
    g.add_node(PlenumNode("st"))
    names = []
    for kind, bc, name in ((ends[0], "P1", "A"), (ends[1], "P2", "B")):
        if kind == "boundary":
            names.append(bc)
            continue
        g.add_node(PlenumNode(name) if kind == "plenum" else MomentumChamberNode(name, area=_AREA))
        link = (bc, name) if name == "A" else (name, bc)
        g.add_element(LosslessConnectionElement(f"l{name}", *link))
        names.append(name)
    a, b = names
    x: dict = {"area_to": taper * _AREA} if taper != 1.0 else {}
    x |= {} if entry_K is None else {"entry_K": entry_K}
    if station == "to":
        g.add_element(_seg("x", a, "st", regime, ribbed, to_kappa=_BLEED, next_seg="s", **x))
        s = {"area": taper * _AREA, "from_kappa": _BLEED, "prev_seg": "x"}
        g.add_element(_seg("s", "st", b, regime, ribbed, **s))
    else:
        s = {"entry_K": 0.0, "to_kappa": _BLEED, "next_seg": "x"}
        g.add_element(_seg("s", a, "st", regime, ribbed, **s))
        g.add_element(_seg("x", "st", b, regime, ribbed, from_kappa=_BLEED, prev_seg="s", **x))
    return g


def _solve(g: FlowNetwork) -> tuple[NetworkSolver, dict, np.ndarray]:
    s = NetworkSolver(g)
    r = s.solve(timeout=30.0)
    assert r["__success__"], r["__message__"]
    return s, r, np.array(r["__x_solution__"])


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("taper", [1.0, 0.6])
@pytest.mark.parametrize("ribbed", [False, True])
@pytest.mark.parametrize("station", ["to", "from"])
@pytest.mark.parametrize("ends", [(a, b) for a in _ENDS for b in _ENDS])
def test_the_regimes_agree_whatever_the_ends(
    ends: tuple[str, str], station: str, ribbed: bool, taper: float, reverse: bool
) -> None:
    flows = {}
    for regime in ("incompressible", "compressible"):
        kw = {"station": station, "ribbed": ribbed, "taper": taper, "reverse": reverse}
        s, r, x = _solve(_net(ends, regime, **kw))
        flows[regime] = r["x.m_dot"]
        J = s._residuals_and_jacobian(x)[1].toarray()
        assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-6, regime
    assert (flows["compressible"] < 0.0) == reverse
    assert flows["incompressible"] == pytest.approx(flows["compressible"], rel=0.01)


def test_what_is_left_between_the_regimes_goes_with_the_mach_number_squared() -> None:
    """The widest gap of the grid: 3 % at 2 kPa, halved with the drive."""
    gap = []
    for dp in (2000.0, 1000.0, 500.0):
        m = [
            _solve(_net(("boundary", "chamber"), regime, taper=0.6, reverse=True, dp=dp))[1][
                "x.m_dot"
            ]
            for regime in ("incompressible", "compressible")
        ]
        gap.append(m[0] / m[1] - 1.0)
    assert gap[0] == pytest.approx(0.0296, rel=0.05)
    assert gap[1] / gap[0] == pytest.approx(0.5, abs=0.05)
    assert gap[2] / gap[1] == pytest.approx(0.5, abs=0.05)


@pytest.mark.parametrize("ribbed", [False, True])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("feed", _ENDS)
def test_an_entry_loss_is_charged_forward_only_at_every_feed(
    feed: str, reverse: bool, ribbed: bool
) -> None:
    kw = {"reverse": reverse, "ribbed": ribbed}
    m = {}
    for regime in ("incompressible", "compressible"):
        for K in (0.0, 0.5):
            _, r, _ = _solve(_net((feed, "boundary"), regime, entry_K=K, **kw))
            m[regime, K] = abs(r["x.m_dot"])
    for K in (0.0, 0.5):
        assert m["incompressible", K] == pytest.approx(m["compressible", K], rel=0.01)
    for regime in ("incompressible", "compressible"):
        if reverse:
            assert m[regime, 0.5] == pytest.approx(m[regime, 0.0], rel=1e-7)
        else:
            assert m[regime, 0.5] < 0.95 * m[regime, 0.0]


def test_entry_K_at_a_neighbours_station_is_refused() -> None:
    g = FlowNetwork()
    g.add_node(PressureBoundary("P1", Pt=1.02e5, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("P2", Pt=1.0e5, Tt=300.0, Y=_AIR))
    g.add_node(PlenumNode("st"))
    g.add_element(_seg("s0", "P1", "st", "compressible", False, to_kappa=_BLEED, next_seg="x"))
    g.add_element(_seg("x", "st", "P2", "compressible", False, entry_K=0.0))
    with pytest.raises(ValueError, match="'x': entry_K declares its from_node 'st' a reservoir"):
        NetworkSolver(g).solve()


def test_a_pressure_form_row_reports_no_duct_it_does_not_solve() -> None:
    """``M_in_duct`` and ``choked`` are the mass-flow row's Fanno duct."""
    for ribbed in (False, True):
        _, r, _ = _solve(_net(("boundary", "boundary"), "compressible", ribbed=ribbed))
        assert ("M_in_duct" in r["__element_diag__"]["x"]) != ribbed


@pytest.mark.parametrize("ribbed", [False, True])
@pytest.mark.parametrize("area_to", [3e-4, 8e-4])
@pytest.mark.parametrize("regime", ["incompressible", "compressible"])
def test_a_bare_taper_runs_the_same_both_ways(regime: str, area_to: float, ribbed: bool) -> None:
    """A segment with no station runs Pt to Pt: no area change of its own,
    whichever way the gas goes."""
    m = []
    for hi, lo in ((1.02e5, 1.0e5), (1.0e5, 1.02e5)):
        g = FlowNetwork()
        g.add_node(PressureBoundary("P1", Pt=hi, Tt=300.0, Y=_AIR))
        g.add_node(PressureBoundary("P2", Pt=lo, Tt=300.0, Y=_AIR))
        g.add_element(_seg("x", "P1", "P2", regime, ribbed, area_to=area_to))
        m.append(_solve(g)[1]["x.m_dot"])
    assert m[1] == pytest.approx(-m[0], rel=1e-9)


@pytest.mark.parametrize("ribbed", [False, True])
@pytest.mark.parametrize("reverse", [False, True])
def test_the_head_at_a_hot_merge_chamber_has_exact_slopes(reverse: bool, ribbed: bool) -> None:
    """The head is taken at the gas the segment carries: the chamber's mixed
    one forward, the far end's reversed. Its temperature and composition move
    with the merging flows."""
    g = FlowNetwork()
    far = 1.04e5 if reverse else 1.0e5
    fuel = 0.8 * np.array(_AIR) + 0.2 * np.array(cb.species.pure_species("CH4"))
    for n, P, T, Y in (
        ("M", 1.02e5, 300.0, _AIR),
        ("S", 1.05e5, 1500.0, list(fuel)),
        ("X", far, 700.0, _AIR),
    ):
        g.add_node(PressureBoundary(n, Pt=P, Tt=T, Y=Y))
    g.add_node(MomentumChamberNode("C", main_inlet="m", regime="incompressible"))
    g.add_node(PlenumNode("n"))
    d = float(np.sqrt(4.0 * _AREA / np.pi))
    g.add_element(ChannelElement("m", "M", "C", length=0.1, diameter=d, regime="incompressible"))
    g.add_element(OrificeElement("s", "S", "C", diameter=0.01, Cd=0.7, correlation="fixed"))
    g.add_element(_seg("x", "C", "n", "incompressible", ribbed, to_kappa=_BLEED, next_seg="y"))
    g.add_element(_seg("y", "n", "X", "incompressible", ribbed, from_kappa=_BLEED, prev_seg="x"))
    s = NetworkSolver(g)
    r = s.solve(timeout=30.0)
    assert r["__converged__"], r["__message__"]
    assert (r["x.m_dot"] < 0.0) == reverse
    x = np.array(r["__x_solution__"])
    J = s._residuals_and_jacobian(x)[1].toarray()
    assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-6
    # The gas the head reads, against the closed form.
    el = g.elements["x"]
    ctx = s._last_solve_ctx
    si, so = (s._get_node_state(g.nodes[n], x, ctx) for n in ("C", "n"))
    si.m_dot = so.m_dot = r["x.m_dot"]
    head = next(
        t for t in el._momentum_terms(si, so, s._network_flows(el, x)) if t[5] == "from_head"
    )
    gas = so if reverse else si
    rho = float(cb.density(float(gas.Tt), float(si.P), list(gas.X)))
    assert head[0].dP == pytest.approx(r["x.m_dot"] ** 2 / (2.0 * rho * _AREA**2), rel=1e-9)


def test_the_refusal_at_a_bypass_inlet_names_what_can_be_changed() -> None:
    """Its entry_K has a default, so it cannot be left out."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("P1", Pt=1.02e5, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("P2", Pt=1.0e5, Tt=300.0, Y=_AIR))
    g.add_node(PlenumNode("st"))
    g.add_element(_seg("s0", "P1", "st", "compressible", False, to_kappa=_BLEED, next_seg="by"))
    g.add_element(
        ImpingementCrossflowElement(
            "by", "st", "P2", length=0.02, height=0.01, span=0.05, bypass_inlet=True
        )
    )
    with pytest.raises(ValueError, match=r"Let 's0' end there without a station\.$"):
        NetworkSolver(g).solve()


@pytest.mark.parametrize("K", [0.0, 0.5])
@pytest.mark.parametrize("dp", [2.0e3, 2.0e4, 5.0e4])
@pytest.mark.parametrize("feed", _ENDS)
@pytest.mark.parametrize("reverse", [False, True])
def test_a_pressure_form_segment_pays_the_true_head(
    reverse: bool, feed: str, dp: float, K: float
) -> None:
    """Without friction the flow from rest to a static is the isentropic one,
    at any Mach number (0.17, 0.52 and 0.78 here). The compressible ribbed row paid
    the incompressible head at the static density, 9 % too much flow at Mach
    0.78 (#1650)."""
    if reverse and (K or feed == "chamber"):
        pytest.skip("no entry loss out of an exit node; a chamber's is the forward case")
    ends = ("boundary", feed) if reverse else (feed, "boundary")
    kw = {} if reverse else {"entry_K": K}
    g = _net(ends, "compressible", ribbed=True, reverse=reverse, dp=dp, **kw)
    for eid in ("x", "s"):
        g.elements[eid].surface.f_multiplier = 1e-9
    _, r, _ = _solve(g)
    want = _AREA * isentropic_flux(1.0e5 + dp, 300.0, 1.0e5, list(cb.species.dry_air()), K)
    assert abs(r["x.m_dot"]) == pytest.approx(want, rel=1e-6)


@pytest.mark.parametrize("K", [0.0, 0.5])
@pytest.mark.parametrize("m", [0.02, 0.1, 0.35])
def test_the_true_heads_slopes_meet_finite_differences(m: float, K: float) -> None:
    """In flow, static pressure, T0 and composition (hot wet gas at m / A up
    to Mach 1.3)."""
    Y = np.zeros(cb.num_species())
    for name, y in (("N2", 0.70), ("O2", 0.12), ("CO2", 0.10), ("H2O", 0.08)):
        Y[cb.species_index_from_name(name)] = y

    def head(m: float, P: float, T: float, Y: np.ndarray) -> object:
        gas = NetworkMixtureState(P, P, Tt=T, m_dot=m, Y=list(Y))
        return _moving_head(m, P, gas, _AREA, K, False)

    at = (m, 2.0e5, 900.0, Y)
    r = head(*at)
    assert r.dP > 0.0
    for i, got in enumerate((r.d_dm_a, r.d_dP, r.d_dT)):
        h = 1e-5 * at[i]
        up, down = ([v + s * h * (j == i) for j, v in enumerate(at[:3])] for s in (1, -1))
        fd = (head(*up, Y).dP - head(*down, Y).dP) / (2.0 * h)
        assert got == pytest.approx(fd, rel=1e-6), ("m", "P", "T0")[i]
    for k in np.flatnonzero(Y):
        e = np.zeros_like(Y)
        e[k] = 1e-5
        fd = (head(*at[:3], Y + e).dP - head(*at[:3], Y - e).dP) / 2.0e-5
        assert r.d_dY[k] == pytest.approx(fd, rel=1e-6, abs=1e-6 * r.dP), k


@pytest.mark.parametrize(
    ("feed", "PR"),
    [("boundary", 1.95), ("boundary", 3.0), ("chamber", 1.95), ("chamber", 3.0), ("chamber", 5.0)],
)
def test_a_pressure_form_segment_chokes(feed: str, PR: float) -> None:
    """Nearly without friction it passes the isentropic choked flow of its
    inlet's total pressure, and no more. The row had no limit to its flow:
    Mach 1.6 at a pressure ratio of 3 (#1650)."""
    g = _net((feed, "boundary"), "compressible", ribbed=True, dp=(PR - 1.0) * 1.0e5)
    for eid in ("x", "s"):
        g.elements[eid].surface.f_multiplier = 1e-2
    _, r, _ = _solve(g)
    X = list(cb.species.dry_air())
    choked = max(isentropic_flux(PR * 1.0e5, 300.0, p * PR * 1.0e5, X) for p in np.linspace(0.5, 0.56, 13))  # fmt: skip
    assert r["x.m_dot"] == pytest.approx(_AREA * choked, rel=5e-3)
    assert r["x.m_dot"] < _AREA * choked * (1.0 + 1e-4)
    d = r["__element_diag__"]["s"]
    assert d["choked"] == 1.0 and d["mach_out"] == 1.0
    # The slopes with ordinary friction: this close to Mach 1 (the station at
    # 1.0017 P*) a row bends within any step a difference can take.
    for eid in ("x", "s"):
        g.elements[eid].surface.f_multiplier = 0.5
    s, r, x = _solve(g)
    assert r["__element_diag__"]["s"]["choked"] == 1.0
    J = s._residuals_and_jacobian(x)[1].toarray()
    assert scaled_error(J, fd_jacobian(s, x), x).max() < 1e-6


def _fast_chain(
    PR: float, *, n: int = 3, d: float = 5e-4, length: float = 0.06, bleed: bool = True
) -> FlowNetwork:
    """The review of #1654: a smooth chain with a hole at every station."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("in", Pt=PR * 1.0e5, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("out", Pt=1.0e5, Tt=300.0, Y=_AIR))
    side = 0.5e5 if bleed else 1.02e5 * PR
    g.add_node(PressureBoundary("side", Pt=side, Tt=300.0, Y=_AIR))
    nodes = ["in", *(f"n{i}" for i in range(n)), "out"]
    for i in range(n):
        g.add_node(PlenumNode(f"n{i}"))
        ends = (f"n{i}", "side") if bleed else ("side", f"n{i}")
        g.add_element(OrificeElement(f"h{i}", *ends, Cd=0.7, correlation="fixed", diameter=d))
    for i in range(n + 1):
        k: dict = {"entry_K": 0.0} if i == 0 else {"from_kappa": _BLEED, "prev_seg": f"s{i - 1}"}
        if i < n:
            k |= {"to_kappa": _BLEED, "next_seg": f"s{i + 1}"}
        g.add_element(
            CrossflowSegmentElement(f"s{i}", nodes[i], nodes[i + 1], length=length, area=_AREA, **k)
        )
    return g


def _over_sonic(r: dict, n: int) -> list[float]:
    """Each station's static pressure over the sonic one of its flux."""
    out = []
    for i in range(n):
        flux = float(np.hypot(r[f"s{i}.m_dot"], r[f"s{i + 1}.m_dot"])) / 2**0.5 / _AREA
        out.append(r[f"n{i}.P"] / _solver_tools.sonic_static_pressure(300.0, flux, _AIR).P)
    return out


@pytest.mark.parametrize("bleed", [True, False])
@pytest.mark.parametrize("d", [5e-4, 2e-3])
@pytest.mark.parametrize("PR", [1.5, 1.9, 2.15, 2.4])
def test_a_fast_chain_ends_on_the_subsonic_side(PR: float, d: float, bleed: bool) -> None:
    """P + rho u^2 has a second, supersonic pressure, and chains from a ratio
    of 1.8 ended there with success: 78 kPa for 141, the holes' flow 45 % low."""
    _, r, x = _solve(_fast_chain(PR, d=d, bleed=bleed))
    assert min(_over_sonic(r, 3)) > 1.1
    P = [r[f"n{i}.P"] for i in range(3)]
    if bleed and d == 5e-4 and PR == 2.15:
        assert pytest.approx([141381.0, 135091.0, 126935.0], abs=2.0) == P
    # From below the sonic pressures, the same root or none.
    s = NetworkSolver(_fast_chain(PR, d=d, bleed=bleed))
    s._build_x0()
    low = x.copy()
    for i in range(3):
        for key in ("P", "Pt"):
            j = s._name_to_index.get(f"n{i}.{key}")
            if j is not None:
                low[j] *= 0.4
    again = s.solve(timeout=30.0, x0=low)
    if again["__success__"]:
        assert [again[f"n{i}.P"] for i in range(3)] == pytest.approx(P, rel=1e-6)


def test_a_duct_choked_at_a_bleed_is_refused_by_name() -> None:
    """Three holes of a fortieth of the duct: the first segment carries the
    most and reaches Mach 1 at its bleed at a ratio of 1.70. Beyond, no
    subsonic flow balances there."""
    kw = {"d": 2e-3, "length": 0.002}
    _, r, _ = _solve(_fast_chain(1.69, **kw))
    assert min(_over_sonic(r, 3)) > 1.0
    r = NetworkSolver(_fast_chain(1.9, **kw)).solve(timeout=30.0)
    assert not r["__success__"]
    assert "'n0'" in r["__message__"] and "past the sonic limit" in r["__message__"]


def test_the_stand_in_knows_that_a_duct_chokes() -> None:
    """The incompressible chain a compressible solve starts from: 9 % too much
    flow at a ratio of 2.15, its stations below their own sonic pressure."""
    g = _fast_chain(2.15, bleed=False)
    root = NetworkSolver(g).solve(timeout=30.0)
    s = NetworkSolver(g)
    s._build_x0()
    seed = s._outlet_ref_incompressible_seed()
    assert seed is not None
    at = {n: float(seed[i]) for n, i in s._name_to_index.items()}
    at |= {f"n{i}.P": at.get(f"n{i}.P", at.get(f"n{i}.Pt")) for i in range(3)}
    assert min(_over_sonic(at, 3)) > 1.02
    assert at["s0.m_dot"] == pytest.approx(root["s0.m_dot"], rel=0.05)
    assert not any("_stands_in" in e.__dict__ for e in g.elements.values())


@pytest.mark.parametrize("m", [0.3, -0.3])
def test_the_choked_ends_slopes_meet_finite_differences(m: float) -> None:
    """P* - P of the end the gas leaves by, either way, in the flow, that
    node's pressure, and the arriving gas's T0 and composition."""
    Y = np.array(_AIR, dtype=float)
    g = FlowNetwork()
    for n in ("a", "b"):
        g.add_node(PressureBoundary(n, Pt=1.0e5, Tt=300.0, Y=_AIR))
    g.add_node(PlenumNode("st"))
    pair = (("x", "a", "st"), ("s", "st", "b")) if m > 0.0 else (("s", "a", "st"), ("x", "st", "b"))
    for eid, p, q in pair:
        own = {"from_kappa": _BLEED, "prev_seg": pair[0][0]} if p == "st" else {"entry_K": 0.0}
        own |= {"to_kappa": _BLEED, "next_seg": pair[1][0]} if q == "st" else {}
        g.add_element(_seg(eid, p, q, "compressible", True, **own))
    g.resolve_all_topology()
    e = g.elements["s"]

    def term(m: float, P: float, T: float, Y: np.ndarray) -> tuple:
        out = NetworkMixtureState(P, P, Tt=400.0, m_dot=m, Y=_AIR)
        src = NetworkMixtureState(3.0e5, 3.0e5, Tt=T, m_dot=m, Y=list(Y))
        return e._choked_exit(*((src, out) if m > 0.0 else (out, src)), None)

    at = (m, 1.0e5, 700.0)
    t, node, *_ = term(*at, Y)
    assert node == ("b" if m > 0.0 else "a")
    assert np.sign(t.dP) == np.sign(m)
    got = (t.d_dm_a, t.d_dP, t.extra["st.Tt"])
    for i, slope in enumerate(got):
        h = 1e-6 * abs(at[i])
        up, down = ([v + s * h * (j == i) for j, v in enumerate(at)] for s in (1, -1))
        fd = (term(*up, Y)[0].dP - term(*down, Y)[0].dP) / (2.0 * h)
        assert slope == pytest.approx(fd, rel=1e-6), ("m", "P", "T0")[i]
    moved = np.zeros_like(Y)  # a change that keeps the sum, as the relay's do
    n2, o2 = (cb.species_index_from_name(s) for s in ("N2", "O2"))
    moved[n2], moved[o2] = 1e-5, -1e-5
    fd = (term(*at, Y + moved)[0].dP - term(*at, Y - moved)[0].dP) / 2.0
    slope = sum(t.extra.get(f"st.Y[{k}]", 0.0) * moved[k] for k in (n2, o2))
    assert slope == pytest.approx(fd, rel=1e-6)


@pytest.mark.parametrize("m", [0.2, 0.3, -0.3])
def test_a_duct_ends_total_pressure_has_its_own_slopes_past_mach_1(m: float) -> None:
    """Value and slopes of one closure on both sides (Mach 1 at 0.22 kg/s
    here); past it the slopes were the chamber's continuation, 5 to 65 % off."""
    at = (1.0e5, 300.0, m)

    def Pt(*v: float) -> float:
        return _moving_total_P(v[0], v[1], _AIR, v[2], _AREA).Pt

    t = _moving_total_P(*at[:2], _AIR, m, _AREA)
    for i, slope in enumerate((t.dP, t.dT0, t.dm)):
        h = 1e-6 * abs(at[i])
        up, down = ([v + s * h * (j == i) for j, v in enumerate(at)] for s in (1, -1))
        assert slope == pytest.approx((Pt(*up) - Pt(*down)) / (2.0 * h), rel=1e-6)
