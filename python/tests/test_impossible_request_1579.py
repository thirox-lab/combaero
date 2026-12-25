"""A failed solve names what its network probably asks for in vain (#1579):
more heat out of a node than its gas holds, more flow through a momentum
chamber than is sonic there. An estimate, so it decides nothing.
"""

from __future__ import annotations

import importlib.util
import math
import warnings
from pathlib import Path
from typing import Any

import pytest

import combaero as cb
from combaero.network import (
    ChannelElement,
    EnergyBoundary,
    FlowNetwork,
    LosslessConnectionElement,
    MassFlowBoundary,
    MomentumChamberNode,
    NetworkSolver,
    OrificeElement,
    PlenumNode,
    PressureBoundary,
    SolveOutcome,
)
from combaero.network._impossible_request import heat_request, note, sonic_request

Y_AIR = list(cb.species.dry_air_mass())
X_AIR = list(cb.species.dry_air())


def _held(m: float, T: float = 300.0) -> float:
    """Heat the flow gives up down to 0 K [kW]: about 1.005 kJ/(kg K) T."""
    q = m * (cb.h_mass(T, X_AIR) - cb.h_mass(0.0, X_AIR)) / 1e3
    assert q == pytest.approx(1.005 * m * T, rel=0.01)
    return q


def _solve(net: FlowNetwork, **kw: Any) -> dict[str, Any]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return NetworkSolver(net).solve(**kw)


def _net(middle: PlenumNode, m_dot: float) -> FlowNetwork:
    """m_dot at 300 K through an orifice into ``middle``, freely out to 2 bar."""
    net = FlowNetwork()
    net.add_node(MassFlowBoundary("in", m_dot=m_dot, Tt=300.0, Y=Y_AIR))
    net.add_node(middle)
    net.add_node(PressureBoundary("out", Pt=2.0e5, Tt=300.0, Y=Y_AIR))
    kw: dict[str, Any] = {"diameter": 0.1, "Cd": 0.65, "correlation": "fixed"}
    net.add_element(OrificeElement("e", "in", middle.id, **kw))
    net.add_element(LosslessConnectionElement("f", middle.id, "out"))
    return net


def _cooled(kW: float) -> PlenumNode:
    p = PlenumNode("p")
    p.add_energy_boundary(EnergyBoundary("cooler", Q=-1e3 * kW))
    return p


def test_heat_at_a_node() -> None:
    air = [(0.01, 300.0, Y_AIR)]
    held = _held(0.01)
    r = heat_request("p", 5e3, air, Y_AIR, 0.01)
    assert r is not None and r["node"] == "p" and r["m_dot"] == 0.01
    assert r["Q_out_kW"] == 5.0 and r["Q_held_kW"] == pytest.approx(held, rel=1e-12)
    assert heat_request("p", 1.001e3 * held, air, Y_AIR, 0.01) is not None
    assert heat_request("p", 0.999e3 * held, air, Y_AIR, 0.01) is None
    # The larger of the two flows holds more.
    r = heat_request("p", 9e3, air, Y_AIR, 0.02)
    assert r is not None and r["Q_held_kW"] == pytest.approx(2.0 * held, rel=1e-12)
    r = heat_request("p", 5e3, air, Y_AIR, 1e-6)
    assert r is not None and r["Q_held_kW"] == pytest.approx(held, rel=1e-12)
    # Half of the sensible heat brought in by a fraction counts as held.
    r = heat_request("p", 9e3, air, Y_AIR, 0.01, fraction=0.5)
    ref = cb.h_mass(cb.SENSIBLE_ENTHALPY_REF_T, X_AIR)
    more = 0.5 * 0.01 * (cb.h_mass(300.0, X_AIR) - ref) / 1e3
    assert r is not None and r["Q_held_kW"] == pytest.approx(held + more, rel=1e-12)


def test_no_word_on_a_node_that_says_nothing() -> None:
    assert heat_request("p", 5e3, [], Y_AIR, 0.0) is None
    assert heat_request("p", 5e3, [(1e-12, 300.0, Y_AIR)], Y_AIR, 1e-12) is None
    assert heat_request("p", 5e3, [(math.nan, 300.0, Y_AIR)], Y_AIR, 0.01) is None
    # Frozen before it came: the node upstream is the one to name.
    assert heat_request("p", 5e3, [(0.01, -20.0, Y_AIR)], Y_AIR, 0.01) is None
    for Pt, Tt, m in ((-1e5, 300.0, 1.0), (2e5, 0.0, 1.0), (2e5, 300.0, math.nan)):
        assert sonic_request("c", 1e-4, Pt, Tt, Y_AIR, m, m) is None


def test_sonic_flow_of_a_chamber() -> None:
    # Air at 300 K: G* = 0.6847 Pt / sqrt(R T).
    m_sonic = 1e-4 * 0.6847 * 2e5 / math.sqrt(287.0 * 300.0)
    r = sonic_request("c", 1e-4, 2e5, 300.0, Y_AIR, 0.25, 0.3)
    assert r is not None and r["m_dot"] == 0.25
    assert r["m_sonic"] == pytest.approx(m_sonic, rel=2e-3)
    s = r["m_sonic"]
    assert sonic_request("c", 1e-4, 2e5, 300.0, Y_AIR, 0.99 * s, 0.99 * s) is None
    # Both the flow in and the flow out must be past it.
    assert sonic_request("c", 1e-4, 2e5, 300.0, Y_AIR, 0.9 * s, 9.0 * s) is None
    assert sonic_request("c", 1e-4, 2e5, 300.0, Y_AIR, 9.0 * s, 1.1 * s) is not None


def test_a_root_below_0_k_gets_the_numbers_and_no_second_telling() -> None:
    r = _solve(_net(_cooled(5.0), 0.01), auto_retry=False)
    assert not r["__success__"] and r["__T_clamped__"] == ["p"]
    (request,) = r["__impossible__"]
    assert request["kind"] == "heat" and request["node"] == "p"
    assert request["Q_held_kW"] == pytest.approx(_held(0.01), rel=1e-6)
    msg = r["__message__"]
    assert "more heat out than the stream holds as a gas" in msg and "probably" not in msg
    assert f"Node 'p': 5 kW out, {_held(0.01):.4g} kW held by its 0.01 kg/s." in msg


def _into_a_wide_pipe(regime: str) -> FlowNetwork:
    """4.5 bar through an orifice into a chamber of 10 cm2, and on through a
    pipe that hardly holds the gas back: the orifice passes more than the
    chamber can at the pressure the pipe leaves it."""
    net = FlowNetwork()
    net.add_node(PressureBoundary("in", Pt=4.5e5, Tt=300.0, Y=Y_AIR))
    net.add_node(MomentumChamberNode("c", area=1e-3, regime=regime))
    net.add_node(PressureBoundary("out", Pt=1e5, Tt=300.0, Y=Y_AIR))
    kw: dict[str, Any] = {"diameter": 0.03, "Cd": 0.7, "correlation": "fixed", "regime": regime}
    net.add_element(OrificeElement("e", "in", "c", **kw))
    net.add_element(ChannelElement("f", "c", "out", length=2.0, diameter=0.1, regime=regime))
    return net


@pytest.mark.parametrize("regime", ["compressible", "incompressible"])
def test_a_chamber_past_sonic(regime: str) -> None:
    r = _solve(_into_a_wide_pipe(regime), auto_retry=False)
    assert not r["__success__"]
    (request,) = r["__impossible__"]
    assert request["kind"] == "sonic" and request["m_dot"] > request["m_sonic"]
    msg = r["__message__"]
    if r["__supersonic_chambers__"]:  # told already
        assert "below the sonic limit of its area" in msg and "probably" not in msg
        assert f"Node 'c': {request['m_dot']:.4g} kg/s, sonic at" in msg
    else:
        assert "Node 'c' probably has to pass more than its sonic flow" in msg


def test_a_start_that_cannot_be_evaluated() -> None:
    """The start is read as far as it goes."""
    solver = NetworkSolver(_net(_cooled(50.0), 0.01))
    solver.network.resolve_all_topology()
    r = solver._failed_start_result(  # noqa: SLF001
        solver._build_x0(), ValueError("no gas"), "element 'f'"
    )
    assert [q["node"] for q in r["__impossible__"]] == ["p"]
    assert "Node 'p' probably loses more heat than its gas holds" in r["__message__"]


def test_another_failure_says_nothing_of_the_kind() -> None:
    """A target temperature without flow."""
    p = PlenumNode("p")
    p.add_energy_boundary(EnergyBoundary("target", Tt_target=500.0))
    r = _solve(_net(p, 0.0), auto_retry=False)
    assert not r["__success__"] and r["__heat_undetermined__"] == ["target"]
    assert r["__impossible__"] == [] and "probably" not in r["__message__"]


def test_a_solving_network_is_not_asked(monkeypatch: pytest.MonkeyPatch) -> None:
    def never(*_: Any, **__: Any) -> Any:
        raise AssertionError("asked")

    monkeypatch.setattr(NetworkSolver, "_impossible_requests", never)
    r = _solve(_net(_cooled(0.5), 0.05))
    assert r["__outcome__"] == SolveOutcome.CONVERGED and r["__impossible__"] == []


def test_the_note_tells_a_known_trouble_once() -> None:
    q = {"kind": "sonic", "node": "c", "m_dot": 2.0, "m_sonic": 1.0}
    assert note([q], {"c"}) == "Node 'c': 2 kg/s, sonic at 1 kg/s."
    assert "probably has to pass more" in note([q])


def test_the_stress_summary_counts_them(capsys: pytest.CaptureFixture[str]) -> None:
    path = Path(__file__).resolve().parents[2] / "scripts" / "stress" / "summarize.py"
    spec = importlib.util.spec_from_file_location("stress_summarize", path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    base = {"family": "random", "dt": 0.1, "converged": False, "success": False}
    kinds: list[list[str]] = [["heat"], ["heat", "sonic"], []]
    recs = [
        {**base, "seed": i, "impossible": [{"kind": k, "node": "n"} for k in ks]}
        for i, ks in enumerate(kinds)
    ]
    mod.summarize([*recs, {**base, "seed": 9, "converged": True, "success": True}])
    row = capsys.readouterr().out.split("impossible request")[1].splitlines()[2].split()
    assert row[:4] == ["random", "3", "2", "1"]
