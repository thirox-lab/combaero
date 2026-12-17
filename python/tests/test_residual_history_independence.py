"""The network residual is a function of x alone, not of what was evaluated
before it.

The state propagation repeats its passes while a state read ahead of the order
(a recirculation loop, a wall back-edge) still moves. Its first pass used to
read the PREVIOUS evaluation's states there. Where the passes settle, that
left a trace at about 1e-8 of a row. Where they do not (the rate test stops
them), F at the same x moved by up to 220 row scales (stress random 37, an
unsettled trial point; its combustor read 1449, 1726 or 1989 K depending on
the point evaluated before), or raised instead of returning. Each evaluation
now starts from the nodes' fallback states.

What remains is at round-off: the Fanno kernels' warm starts (about 1e-12 of
a row here, up to 4e-7 on a crossflow chain), a separate step.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    CompressorElement,
    ConvectiveSurface,
    EnergyBoundary,
    FlowNetwork,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    SmoothModel,
    ThermalWall,
    WallLayer,
)

_AIR = list(cb.mole_to_mass(cb.species.dry_air()))


def _compressor_loop() -> tuple[NetworkSolver, np.ndarray, np.ndarray]:
    """A closed coolant loop N1 -> compressor -> N2 -> channel -> N3 -> N1,
    cooled by a fixed 50 W, its pressure set by a tank on a dead-end orifice;
    a trial point with the tank flow leaving N1 and 0.01 kg/s round the loop,
    where the propagation does not settle (its fixed point repels the
    passes)."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("tank", Pt=2.0e5, Tt=300.0, Y=_AIR))
    for n in ("N1", "N2", "N3"):
        g.add_node(PlenumNode(n))
    g.add_element(OrificeElement("et", "tank", "N1", Cd=0.7, diameter=0.002, correlation="fixed"))
    g.add_element(CompressorElement("c", "N1", "N2", pressure_ratio=1.05, eta_is=0.8))
    g.add_element(ChannelElement("hx", "N2", "N3", length=2.0, diameter=0.02))
    g.add_element(OrificeElement("r", "N3", "N1", Cd=0.7, diameter=0.01, correlation="fixed"))
    g.nodes["N3"].add_energy_boundary(EnergyBoundary("cool", Q=-50.0))
    s = NetworkSolver(g)
    x0 = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    x = x0.copy()
    for name, v in {"et.m_dot": -1e-5, "c.m_dot": 1e-2, "hx.m_dot": 1e-2, "r.m_dot": 1e-2}.items():
        x[s.unknown_names.index(name)] = v
    return s, x0, x


def _F(s: NetworkSolver, x: np.ndarray) -> np.ndarray:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return np.asarray(s._residuals(x), dtype=float)  # noqa: SLF001


def _scaled_gap(s: NetworkSolver, a: np.ndarray, b: np.ndarray) -> float:
    scale = np.maximum(np.abs(a), np.abs(b))
    scale = np.maximum(scale, np.max(np.abs(a)) * 1e-12)
    return float(np.max(np.abs(a - b) / scale))


@pytest.mark.parametrize("before", ["nothing", "the same point", "another point"])
def test_the_residual_does_not_depend_on_the_evaluation_before(before: str) -> None:
    """F(x) on a fresh solver, and after evaluating x itself or the start x0
    first: the same to 1e-9 of each row (round-off measured: 2e-12). The
    loop's nodes were 380, 817 and 2647 K on three calls at the same x, and
    F(x) raised after F(x0)."""
    fresh, _, x = _compressor_loop()
    F_fresh = _F(fresh, x)
    s, x0, _ = _compressor_loop()
    if before == "the same point":
        _F(s, x)
    elif before == "another point":
        _F(s, x0)
    assert _scaled_gap(s, F_fresh, _F(s, x)) < 1e-9


def test_a_material_wall_keeps_its_declared_conductivity() -> None:
    """A k(T) layer (inconel 718) between a hot and a cold channel: solving
    leaves the layer's declared conductivity as it was. The wall's k(T) fixed
    point used to write each iterate onto the layer (15 became 20.83 after
    the start estimate alone), so the next evaluation started from it and the
    GUI exported the overwritten value."""
    layer = WallLayer(0.003, 15.0, material="inconel718")
    g = FlowNetwork()
    g.add_node(PressureBoundary("h_in", Pt=1.2e5, Tt=1600.0, Y=_AIR))
    g.add_node(PressureBoundary("h_out", Pt=1.0e5, Tt=1600.0, Y=_AIR))
    g.add_node(PressureBoundary("c_in", Pt=1.2e5, Tt=300.0, Y=_AIR))
    g.add_node(PressureBoundary("c_out", Pt=1.0e5, Tt=300.0, Y=_AIR))
    g.add_element(ChannelElement("hot", "h_in", "h_out", length=0.5, diameter=0.02))
    g.add_element(ChannelElement("cold", "c_in", "c_out", length=0.5, diameter=0.02))
    g.add_wall(ThermalWall("w", "hot", "cold", layers=[layer]))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(g).solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    assert layer.conductivity == 15.0


def _node_walled(material: str) -> FlowNetwork:
    """Hot gas through a momentum chamber walled (node side) to a cold
    channel, the wall a k(T) layer: the wall reads the chamber's flow, and
    its k(T) fixed point starts each call afresh."""
    g = FlowNetwork()
    g.add_node(PressureBoundary("hi", Pt=1.3e5, Tt=900.0))
    g.add_node(PressureBoundary("ho", Pt=1.0e5, Tt=300.0))
    g.add_node(
        MomentumChamberNode(
            "hn", area=None, surface=ConvectiveSurface(model=SmoothModel(), area=0.1)
        )
    )
    for eid, a, b in (("hin", "hi", "hn"), ("hout", "hn", "ho")):
        g.add_element(ChannelElement(eid, a, b, length=0.3, diameter=0.03, regime="compressible"))
    g.add_node(PressureBoundary("ci", Pt=1.3e5, Tt=300.0))
    g.add_node(PressureBoundary("co", Pt=1.0e5, Tt=300.0))
    g.add_element(
        ChannelElement(
            "cch", "ci", "co", length=3.0, diameter=0.1, regime="compressible",
            surface=ConvectiveSurface(model=SmoothModel()),
        )
    )  # fmt: skip
    g.add_wall(ThermalWall("w", "hn", "cch", layers=[WallLayer(0.001, 20.0, material=material)]))
    return g


def _cold_kernels(s: NetworkSolver) -> None:
    """Drop the Fanno kernels' warm starts (a separate carrier, #1460)."""
    for e in s.network.elements.values():
        for k in ("_last_G", "_last_M_exit"):
            e.__dict__.pop(k, None)


def test_a_node_side_material_wall_does_not_carry_history() -> None:
    """F at a perturbed point, fresh and after F at the start: bitwise the
    same once the Fanno warm starts are set aside. The wall read the
    chamber's flow left by the previous evaluation, and its k(T) fixed point
    started from the previous call's k."""
    fresh = NetworkSolver(_node_walled("inconel718"))
    x0 = np.array(fresh._build_x0(), dtype=float)  # noqa: SLF001
    x1 = x0.copy()
    for i, name in enumerate(fresh.unknown_names):
        x1[i] *= 1.07 if "m_dot" in name else 1.002
    _cold_kernels(fresh)
    F_fresh = _F(fresh, x1)
    s = NetworkSolver(_node_walled("inconel718"))
    s._build_x0()  # noqa: SLF001
    _cold_kernels(s)
    _F(s, x0)
    _cold_kernels(s)
    assert np.array_equal(F_fresh, _F(s, x1))
