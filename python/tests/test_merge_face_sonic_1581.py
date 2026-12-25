"""A merge chamber's main face up to Mach 1 (#1581, #1563).

The face was solved as a quadratic in its pressure at a fixed temperature,
which folds where gamma M^2 = 1. From Mach 0.80 it did not converge, a start
there ended the solve, and between 0.85 and 1 it reported a choked bound with
a pressure up to 19 % too high, on which solves converged.
"""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    FlowNetwork,
    LosslessConnectionElement,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
)

Y_AIR = list(cb.species.dry_air_mass())
X_AIR = list(cb.species.dry_air())
IX = cb.species_index_from_name


def _solve(g: FlowNetwork) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return NetworkSolver(g).solve()


def _narrow_chamber(P: float, side: float = 0.3) -> FlowNetwork:
    """A chamber of 0.4 of its 50 mm pipes' area, fed from a plenum straight
    and through an orifice of ``side`` of that area."""
    g = FlowNetwork()
    A = math.pi * 0.05**2 / 4.0
    for n, Pt in (("a", P), ("o", 1e5)):
        g.add_node(PressureBoundary(n, Pt=Pt, Tt=300.0, Y=Y_AIR))
    g.add_node(PlenumNode("q"))
    g.add_node(MomentumChamberNode("c", main_inlet="x", area=0.4 * A))
    g.add_element(ChannelElement("e", "a", "q", length=0.05, diameter=0.05))
    g.add_element(LosslessConnectionElement("x", "q", "c"))
    g.add_element(OrificeElement("s", "q", "c", Cd=0.6, area=side * A, correlation="fixed"))
    g.add_element(ChannelElement("t", "c", "o", length=0.2, diameter=0.05))
    return g


@pytest.mark.parametrize(
    ("P", "mach"),
    [(1.08e5, 0.42), (1.105e5, 0.50), (1.13e5, 0.57), (1.155e5, 0.64), (1.18e5, 0.72)]
    + [(1.205e5, 0.82), (1.22e5, 0.92)],
)
def test_it_starts_cold_up_to_its_sonic_flow(P: float, mach: float) -> None:
    r = _solve(_narrow_chamber(P))
    assert r["__success__"], r["__message__"]
    assert r["c.mach"] == pytest.approx(mach, abs=0.01)


@pytest.mark.parametrize("Pm", [0.9e5, 0.95e5, 1.0e5, 1.05e5])
@pytest.mark.parametrize("Ps", [1.02e5, 1.1e5, 1.8e5])
def test_a_main_drawn_backwards_does_not_end_on_the_choked_bound(Pm: float, Ps: float) -> None:
    """Issue 1563's network: 13 of 36 such pairs ended at a main flow several
    times the solution's."""
    g = FlowNetwork()
    for n, P in (("m", Pm), ("s", Ps), ("o", 1e5)):
        g.add_node(PressureBoundary(n, Pt=P, Tt=300.0, Y=Y_AIR))
    g.add_node(MomentumChamberNode("c", main_inlet="a"))
    g.add_element(ChannelElement("a", "m", "c", length=0.4, diameter=0.04))
    g.add_element(ChannelElement("b", "c", "o", length=0.4, diameter=0.04))
    g.add_element(LosslessConnectionElement("l", "s", "c"))
    r = _solve(g)
    assert r["__success__"], r["__message__"]
    assert not r["__supersonic_chambers__"]
    # The bound had the main at -0.37 to -0.45 kg/s at 1.02 to 1.1 bar.
    assert r["a.m_dot"] > (-0.2 if Ps < 1.5e5 else -0.45)


@pytest.mark.parametrize(
    ("Pm", "Ps", "length", "side"),
    [(0.85e5, 1.1e5, 0.05, False), (0.85e5, 1.6e5, 0.4, True), (0.9e5, 2.6e5, 2.0, False)],
)
def test_one_total_pressure_has_one_face(Pm: float, Ps: float, length: float, side: bool) -> None:
    """The bound's Pt rose again past Mach 1, a second state for one Pt, on
    which these ended and were refused. A main drawn backwards."""
    g = FlowNetwork()
    for n, P in (("m", Pm), ("s", Ps), ("o", 1e5)):
        g.add_node(PressureBoundary(n, Pt=P, Tt=300.0, Y=Y_AIR))
    g.add_node(MomentumChamberNode("c", main_inlet="a"))
    g.add_element(ChannelElement("a", "m", "c", length=length, diameter=0.04))
    g.add_element(ChannelElement("b", "c", "o", length=length, diameter=0.04))
    if side:
        g.add_element(ChannelElement("l", "s", "c", length=0.4, diameter=0.04))
    else:
        g.add_element(LosslessConnectionElement("l", "s", "c"))
    r = _solve(g)
    assert r["__success__"], r["__message__"]


def test_a_converged_choked_face_is_refused_by_name(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(MomentumChamberNode, "main_face_choked", lambda *_: True)
    r = _solve(_narrow_chamber(1.03e5))
    assert not r["__success__"]
    assert r["__supersonic_chambers__"] == ["c"]
    assert "main inlet's face of merge chamber(s) ['c'] choked" in r["__message__"]


@pytest.mark.parametrize("Pi", [1.25e5, 1.67e5, 2.4e5], ids=["choked", "Mach 0.94", "Mach 0.38"])
@pytest.mark.parametrize(("a", "b"), [("CH4", "N2"), ("CO2", "O2")])
def test_its_composition_partials(Pi: float, a: str, b: str) -> None:
    """In the main stream's gas, on both sides of Mach 1."""
    d = np.zeros(len(X_AIR))
    d[IX(a)], d[IX(b)] = 1.0, -1.0
    h = 1e-6
    base = np.array(Y_AIR)
    base[IX("CH4")] = 0.01
    base /= base.sum()

    def face(s: float) -> object:
        X = list(cb.mass_to_mole(list(base + s * h * d)))
        return cb.chamber_merge_face_state(0.2, 700.0, X, 0.0, Pi, 650.0, X_AIR, 0.0, 1.0e-3)

    lo, r, hi = face(-1.0), face(0.0), face(1.0)
    for field, grad in (("P_face", "dPf_dY_main"), ("Pt_face", "dPtf_dY_main")):
        fd = (getattr(hi, field) - getattr(lo, field)) / (2.0 * h)
        assert float(np.dot(getattr(r, grad), d)) == pytest.approx(fd, rel=1e-5, abs=0.5)
