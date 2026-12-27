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
from combaero.network import (
    ConvectiveSurface,
    CrossflowSegmentElement,
    FlowNetwork,
    LosslessConnectionElement,
    MomentumChamberNode,
    NetworkSolver,
    PlenumNode,
    PressureBoundary,
    RibbedModel,
)

sys.path.insert(0, str(Path(__file__).parent))
from _fd_jacobian import fd_jacobian, scaled_error  # noqa: E402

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
