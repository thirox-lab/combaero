"""A node's static pressure is the iterate's own, at any level (#1427).

A 1 kPa floor in the solver's node states (#154) made every node below it
read 1 kPa while the Jacobian saw the unknown: two orifices in series failed
for any outlet below 500 Pa (reversed inlet flow, "not making good
progress"). At a fixed pressure ratio and a fixed Cd an ideal-gas orifice
passes a flow exactly proportional to the pressure level, so the solution
at 1 Pa is the one at 1 bar scaled by 1e-5.
"""

from __future__ import annotations

import warnings

import pytest
from test_lossless_loop_988 import _between, _orifice, _pb

from combaero.network import FlowNetwork, NetworkSolver, PlenumNode, PressureLossElement
from combaero.network.pressure_loss import ConstantFractionLoss


def _two_orifices(p0: float) -> FlowNetwork:
    g = FlowNetwork()
    g.add_node(_pb("in", 2.0 * p0))
    g.add_node(_pb("out", p0))
    g.add_node(PlenumNode("p1"))
    g.add_element(_orifice("o_in", "in", "p1"))
    g.add_element(_orifice("o_out", "p1", "out"))
    return g


def _solve(g: FlowNetwork) -> dict:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return NetworkSolver(g).solve()


@pytest.fixture(scope="module")
def at_one_bar() -> dict:
    r = _solve(_two_orifices(1e5))
    assert r["__success__"], r["__message__"]
    return r


@pytest.mark.parametrize("p0", [500.0, 200.0, 100.0, 1.0])
def test_two_orifices_in_series_scale_with_the_pressure_level(p0: float, at_one_bar: dict) -> None:
    """With the floor every one of these failed; the flow and the plenum
    pressure are the 1 bar solution scaled by p0 / 1e5."""
    r = _solve(_two_orifices(p0))
    assert r["__success__"], r["__message__"]
    scale = p0 / 1e5
    assert r["o_in.m_dot"] == pytest.approx(scale * at_one_bar["o_in.m_dot"], rel=1e-9)
    assert r["p1.P"] == pytest.approx(scale * at_one_bar["p1.P"], rel=1e-9)


def test_the_1427_network_solves_at_100_pa() -> None:
    """The issue's second half: a fraction loss (m_ref) beside a lossless
    link, outlet 100 Pa. It failed with no_progress; the loss element carries
    no flow at the root."""
    g = _between(("l", "p1", "p2"))
    g.add_element(
        PressureLossElement("pl", "p1", "p2", correlation=ConstantFractionLoss(0.003, 0.2))
    )
    g.nodes["out"].Pt = 100.0
    g.nodes["in"].Pt = 200.0
    r = _solve(g)
    assert r["__success__"], r["__message__"]
    assert abs(r["pl.m_dot"]) < 1e-2 * r["o_in.m_dot"]


def test_a_compressor_net_seeds_every_pressure_as_a_gas_state() -> None:
    """in (1 bar) -> orifice -> a -> compressor (PR 4) -> b -> orifice -> out
    (3 bar): the seed's per-element drop (1 bar) put plenum a at exactly 0 Pa,
    which only the former floor let the solve start from. The drop is taken
    as a fraction of the top boundary there: a = 1 bar (1 - 1/3)."""
    import test_turbomachine_elements_893 as tm

    from combaero.network.components import CompressorElement

    s = NetworkSolver(tm._between(CompressorElement, 4.0, 1e5, 288.15, 3e5, eta_is=0.85))
    s.network.validate()
    seed = s._build_x0()
    x0 = dict(zip(s.unknown_names, seed, strict=True))
    assert x0["a.P"] == pytest.approx(1e5 * (1.0 - 1.0 / 3.0), rel=1e-12)
    assert all(v > 0.0 for k, v in x0.items() if k.endswith((".P", ".Pt")))
