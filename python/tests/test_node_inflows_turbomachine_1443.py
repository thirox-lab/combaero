"""A node's inflows carry a turbomachine's stream at its outlet stagnation Tt,
as the propagation mixes it (#1443).

``NetworkSolver._node_inflows`` took every stream at its source node's Tt. The
propagation mixes a compressor's stream at its outlet (``outlet_stagnation``),
so the solved states were right. But what reads the inflows was not:
- a compressor-fed combustor's fuel controller read its oxidizer at the
  compressor's inlet: 300 K against 470 K, ``Tt_without_fuel`` 300 K, and the
  fuel-fixed retry would have re-sized the fuel 13 % high;
- a compressor-fed node's reported ``Q_fraction`` was 87 W where its fraction
  EnergyBoundary applies 8,142 W.

The controller's oxidizer is the combustor's inflow less the fuel. A stream
from the fuel's own path (a fuel compressor, turbine or preheater on the
line) is left out whole (#1456 review: subtracting it at the boundary's Tt
put a fuel turbomachine's work into the oxidizer). Fuel arriving mixed with
air (a premix) is taken out at the boundary's Tt, exact through adiabatic
mixing.
"""

from __future__ import annotations

import math
import warnings

import pytest

import combaero as cb
import combaero.network as cbn
from combaero.network import NetworkSolver

_Y_AIR = list(cb.species.dry_air_mass())


def _compressor_into(node: cbn.NetworkNode, extra: list) -> cbn.FlowNetwork:
    """Air (1.5 bar, 300 K) -> orifice -> plenum -> compressor (PR 4, eta 0.85)
    -> ``node`` -> orifice -> 3 bar outlet."""
    g = cbn.FlowNetwork()
    g.add_node(cbn.PressureBoundary("air", Pt=1.5e5, Tt=300.0, Y=_Y_AIR))
    g.add_node(cbn.PlenumNode("airp"))
    g.add_node(node)
    g.add_node(cbn.PressureBoundary("out", Pt=3e5, Tt=300.0, Y=_Y_AIR))
    orifice = {"Cd": 0.8, "correlation": "fixed", "in_pipe": False}
    g.add_element(cbn.OrificeElement("a_in", "air", "airp", diameter=0.05, **orifice))
    g.add_element(cbn.CompressorElement("comp", "airp", node.id, pressure_ratio=4.0, eta_is=0.85))
    g.add_element(cbn.OrificeElement("e_out", node.id, "out", diameter=0.03, **orifice))
    for item in extra:
        (g.add_node if isinstance(item, cbn.NetworkNode) else g.add_element)(item)
    return g


def _solve(g: cbn.FlowNetwork) -> tuple[NetworkSolver, dict]:
    s = NetworkSolver(g)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = s.solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    return s, r


def test_fuel_controller_reads_the_compressor_outlet() -> None:
    """CH4 to 1600 K in a combustor fed by the compressor: the oxidizer the
    controller reads, and its Tt_without_fuel, are at the compressor's
    outlet Tt (470.05 K), not its inlet (300 K)."""
    Y_f = list(cb.species.to_mass(cb.species.pure_species("CH4")))
    fuel = cbn.FuelBoundary("fuel", combustor="burner", Tt_target=1600.0, Tt=300.0, Y=Y_f)
    inj = cbn.OrificeElement(
        "inj", "fuel", "burner", Cd=0.8, diameter=0.005, correlation="fixed", in_pipe=False
    )
    s, r = _solve(_compressor_into(cbn.CombustorNode("burner", method="complete"), [fuel, inj]))
    Tt_out = r["comp.Tt_out"]
    assert Tt_out == pytest.approx(470.05, abs=0.01)
    assert r["fuel.Tt_without_fuel"] == pytest.approx(Tt_out, rel=1e-12)
    streams, _ = s._fuel_inflows(s.network.nodes["fuel"], r["__x_solution__"], s._last_solve_ctx)  # noqa: SLF001
    assert len(streams) == 1
    assert streams[0][1] == pytest.approx(Tt_out, rel=1e-12)


def test_fraction_heat_reported_at_the_compressor_outlet() -> None:
    """A fraction of 0.1 of the sensible enthalpy the compressor delivers:
    the reported Q_fraction is 0.1 m (h(Tt_out) - h_ref)."""
    node = cbn.PlenumNode("hot")
    node.add_energy_boundary(cbn.EnergyBoundary("f", fraction=0.1))
    _, r = _solve(_compressor_into(node, []))
    X = cb.species.dry_air()
    expected = (
        0.1
        * r["comp.m_dot"]
        * (cb.h_mass(r["comp.Tt_out"], X) - cb.h_mass(cb.SENSIBLE_ENTHALPY_REF_T, X))
    )
    assert r["hot.Q_fraction"] == pytest.approx(expected, rel=1e-9)


def _direct_fuel_line(
    fuel: str, line: cbn.NetworkElement | None, Q: float = 0.0, **kw
) -> cbn.FlowNetwork:
    """Air (5 bar, 300 K) into the combustor
    the fuel (300 K) through
    ``line`` (fuel -> burner), or through a plenum with heat Q."""
    Y_f = list(cb.species.to_mass(cb.species.pure_species(fuel)))
    orifice = {"Cd": 0.8, "correlation": "fixed", "in_pipe": False}
    g = cbn.FlowNetwork()
    g.add_node(cbn.PressureBoundary("air", Pt=5e5, Tt=300.0, Y=_Y_AIR))
    g.add_node(cbn.FuelBoundary("fuel", combustor="burner", Tt=300.0, Y=Y_f, **kw))
    g.add_node(cbn.CombustorNode("burner", method="complete"))
    g.add_node(cbn.PressureBoundary("out", Pt=3e5, Tt=300.0, Y=_Y_AIR))
    g.add_element(cbn.OrificeElement("a_in", "air", "burner", diameter=0.03, **orifice))
    if line is not None:
        g.add_element(line)
    else:
        g.add_node(cbn.PlenumNode("fp"))
        g.nodes["fp"].add_energy_boundary(cbn.EnergyBoundary("q", Q=Q))
        g.add_element(cbn.OrificeElement("inj", "fuel", "fp", diameter=0.01, **orifice))
        g.add_element(cbn.OrificeElement("inj2", "fp", "burner", diameter=0.01, **orifice))
    g.add_element(cbn.OrificeElement("e_out", "burner", "out", diameter=0.03, **orifice))
    return g


@pytest.mark.parametrize(
    ("label", "make"),
    [
        (
            "H2 compressed (PR 10), rich",
            lambda: _direct_fuel_line(
                "H2", cbn.CompressorElement("ftm", "fuel", "burner", pressure_ratio=10.0, eta_is=0.85),
                Tt_target=1000.0, branch="rich",
            ),
        ),
        (
            "H2 expanded (PR 4), rich",
            lambda: _direct_fuel_line(
                "H2", cbn.TurbineElement("ftm", "fuel", "burner", pressure_ratio=4.0, eta_is=0.85),
                Tt_target=980.0, branch="rich", m_dot_guess=0.2,
            ),
        ),
        ("CH4 preheated by 5 kW", lambda: _direct_fuel_line("CH4", None, Q=5e3, Tt_target=1600.0)),
    ],
)  # fmt: skip
def test_work_or_heat_on_the_fuel_line_stays_with_the_fuel(label: str, make) -> None:
    """The oxidizer is the 300 K air whatever the fuel line does to the fuel.
    The first version of #1456 read 2396 K (the H2 compressor
    the rich root
    was then refused), crashed out of solve() (the H2 turbine), and main reads
    319.7 K behind the preheater."""
    _, r = _solve(make())
    assert r["fuel.Tt_without_fuel"] == pytest.approx(300.0, abs=1e-6), label


# Routes where a node holds fuel and air together, or fuel alone through a
# branching path (#1456 review round 2): the fuel-only nodes are decided from
# the streams at x. A list built from the topology dropped the air of a
# merging tee, an inline air injection and air recirculated into the fuel
# plenum (their roots refused), and missed rejoined fuel branches (a fuel
# compressor's work in the oxidizer again) and a branching tee's branch leg.
_O = {"Cd": 0.8, "correlation": "fixed", "in_pipe": False}
_TEE = {"theta": math.radians(90.0), "F_C": 2e-3, "psi": 1.0}


def _Yf(s: str) -> list[float]:
    return list(cb.species.to_mass(cb.species.pure_species(s)))


def _burner(
    g: cbn.FlowNetwork,
    fuel: str,
    target: float,
    branch: str = "lean",
    air: tuple = (5e5, 300.0),
    out: float = 3e5,
) -> None:
    g.add_node(cbn.PressureBoundary("air", Pt=air[0], Tt=air[1], Y=_Y_AIR))
    g.add_node(
        cbn.FuelBoundary(
            "fuel", combustor="burner", Tt_target=target, Tt=300.0, Y=_Yf(fuel), branch=branch
        )
    )
    g.add_node(cbn.CombustorNode("burner", method="complete"))
    g.add_node(cbn.PressureBoundary("out", Pt=out, Tt=300.0, Y=_Y_AIR))
    g.add_element(cbn.OrificeElement("e_out", "burner", "out", diameter=0.03, **_O))


def _merging_tee() -> cbn.FlowNetwork:
    g = cbn.FlowNetwork()
    _burner(g, "CH4", 1500.0, air=(5e5, 650.0), out=3.5e5)
    for n in ("airp", "fuelp", "mix"):
        g.add_node(cbn.PlenumNode(n))
    g.add_element(cbn.OrificeElement("a_in", "air", "airp", diameter=0.03, **_O))
    g.add_element(cbn.LosslessConnectionElement("inj", "fuel", "fuelp"))
    g.add_element(
        cbn.TeeJunctionElement(
            id="tin",
            common_node="mix",
            straight_node="airp",
            branch_node="fuelp",
            tee_type="merging",
            **_TEE,
        )
    )
    g.add_element(cbn.OrificeElement("m_b", "mix", "burner", diameter=0.04, **_O))
    return g


def _inline_air() -> cbn.FlowNetwork:
    g = cbn.FlowNetwork()
    _burner(g, "CH4", 1600.0)
    g.add_node(cbn.MassFlowBoundary("air_inj", m_dot=0.3, Tt=500.0, Y=_Y_AIR))
    g.add_element(cbn.OrificeElement("f1", "fuel", "air_inj", diameter=0.01, **_O))
    g.add_element(cbn.OrificeElement("f2", "air_inj", "burner", diameter=0.04, **_O))
    g.add_element(cbn.OrificeElement("a_in", "air", "burner", diameter=0.001, **_O))
    return g


def _recirculated_air() -> cbn.FlowNetwork:
    g = cbn.FlowNetwork()
    _burner(g, "CH4", 1600.0, air=(6e5, 500.0))
    for n in ("airp", "fp"):
        g.add_node(cbn.PlenumNode(n))
    g.add_element(cbn.OrificeElement("a_in", "air", "airp", diameter=0.04, **_O))
    g.add_element(cbn.OrificeElement("a_b", "airp", "burner", diameter=0.02, **_O))
    g.add_element(cbn.OrificeElement("f1", "fuel", "fp", diameter=0.01, **_O))
    g.add_element(cbn.OrificeElement("f_b", "fp", "burner", diameter=0.03, **_O))
    g.add_element(cbn.OrificeElement("cross", "fp", "airp", diameter=0.025, **_O))
    return g


def _rejoined_fuel() -> cbn.FlowNetwork:
    g = cbn.FlowNetwork()
    _burner(g, "H2", 1000.0, branch="rich")
    for n in ("fp1", "fp2", "fpm"):
        g.add_node(cbn.PlenumNode(n))
    g.add_element(cbn.OrificeElement("a_in", "air", "burner", diameter=0.03, **_O))
    for a, b in (("fuel", "fp1"), ("fuel", "fp2"), ("fp1", "fpm"), ("fp2", "fpm")):
        g.add_element(cbn.OrificeElement(f"{a}_{b}", a, b, diameter=0.02, **_O))
    g.add_element(cbn.CompressorElement("ftm", "fpm", "burner", pressure_ratio=10.0, eta_is=0.85))
    return g


def _branching_fuel_tee() -> cbn.FlowNetwork:
    g = cbn.FlowNetwork()
    _burner(g, "CH4", 1600.0)
    for n in ("fp1", "fp2"):
        g.add_node(cbn.PlenumNode(n))
    g.nodes["fp2"].add_energy_boundary(cbn.EnergyBoundary("q", Q=5e3))
    g.add_element(cbn.OrificeElement("a_in", "air", "burner", diameter=0.03, **_O))
    g.add_element(
        cbn.TeeJunctionElement(
            id="ftee",
            common_node="fuel",
            straight_node="fp1",
            branch_node="fp2",
            tee_type="branching",
            **_TEE,
        )
    )
    g.add_element(cbn.OrificeElement("inj1", "fp1", "burner", diameter=0.01, **_O))
    g.add_element(cbn.OrificeElement("inj2", "fp2", "burner", diameter=0.01, **_O))
    return g


@pytest.mark.parametrize(
    ("label", "make", "T_ox"),
    [
        ("air and fuel merge in a tee before the combustor", _merging_tee, 650.0),
        ("air injected inline on the fuel line", _inline_air, 500.0),
        ("air recirculated into the fuel plenum", _recirculated_air, 500.0),
        ("fuel branches rejoin before a fuel compressor", _rejoined_fuel, 300.0),
        ("a branching fuel tee with its branch leg heated", _branching_fuel_tee, 300.0),
    ],
)
def test_the_fuel_only_nodes_follow_the_streams(label: str, make, T_ox: float) -> None:
    _, r = _solve(make())
    assert r["fuel.Tt_without_fuel"] == pytest.approx(T_ox, abs=1e-6), label
