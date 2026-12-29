"""#1631: a propagation pass reads a node ahead of deriving it only where the
network has a loop. An outlet boundary came before the node that feeds it, and
a hot duct's outlet before the gap nodes of the walls along the duct: almost
every evaluation took a second pass."""

from __future__ import annotations

import sys
from collections.abc import Callable
from pathlib import Path

import numpy as np
import pytest
import test_film_inf_wall_heat_1169 as film_inf
import test_liner_film_695 as liner_film
import test_slot_film_element as slot_film
from test_impingement_crossflow_channel_1624 import _starved_array

from combaero.network import FlowNetwork, HeatLoss, NetworkSolver, PressureBoundary, ThermalWall
from combaero.network._eval_context import EvalContext, _PassState

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "stress"))

from networks import FAMILIES  # noqa: E402

_AHEAD = "combaero.network.solver.NetworkSolver._propagate_pass"


def _passes(s: NetworkSolver, x: np.ndarray, monkeypatch: pytest.MonkeyPatch) -> list[set[str]]:
    """The nodes read ahead of their turn in each pass of one propagation."""
    out: list[set[str]] = []
    inner = NetworkSolver._propagate_pass

    def spy(self: NetworkSolver, *a: object, pass_state: _PassState, **k: object) -> dict:
        r = inner(self, *a, pass_state=pass_state, **k)
        out.append(set(pass_state.lagged_nodes))
        return r

    with monkeypatch.context() as m:
        m.setattr(_AHEAD, spy)
        s._propagate_states(x, ctx=EvalContext())
    return out


def _on_a_loop(s: NetworkSolver, x: np.ndarray) -> set[str]:
    """Nodes on a loop of streams and wall reads, one that reads itself through
    its own wall included, and the recirculation tears, whose readers take
    their unknown and may come first (#1451)."""
    streams = s._stream_sources(s._reversed_elements(x), s._reversed_junctions(x))
    reads = s._wall_reads(x) if s.network.walls else {}
    loop = s._loops({n: a | reads.get(n, set()) for n, a in streams.items()})
    numbers = list(loop.values())
    return (
        {n for n, i in loop.items() if numbers.count(i) > 1}
        | {n for n, r in reads.items() if n in r}
        | set(s._tear_index)
    )


def _points(s: NetworkSolver, seed: int) -> list[np.ndarray]:
    """The start, and three with every flow scaled by a random -1 to 1.5."""
    x0 = np.array(s._build_x0())
    flows = [i for i, n in enumerate(s.unknown_names) if n.endswith(".m_dot")]
    rng = np.random.default_rng(seed)
    out = [x0]
    for _ in range(3):
        x = x0.copy()
        x[flows] *= rng.uniform(-1.0, 1.5, len(flows))
        out.append(x)
    return out


@pytest.mark.parametrize("family", sorted(FAMILIES))
def test_only_a_loop_is_read_ahead(family: str, monkeypatch: pytest.MonkeyPatch) -> None:
    checked = 0
    for seed in range(20):
        try:
            s = NetworkSolver(FAMILIES[family](seed)[0])
            points = _points(s, seed)
        except ValueError:  # a draw meant to be refused
            continue
        for i, x in enumerate(points):
            try:
                first = _passes(s, x, monkeypatch)[0]
            except (ValueError, RuntimeError):  # a disturbed point that is no gas
                continue
            assert first <= _on_a_loop(s, x), (seed, i)
            checked += 1
    assert checked >= 20


def test_few_nodes_of_a_loop_are_read_ahead(monkeypatch: pytest.MonkeyPatch) -> None:
    """In a loop of wall reads the node that waits for the fewest goes first:
    118 nodes read ahead over these points, 144 in network order. Each costs the
    later passes a column. Counting only what a node still waits for matters in
    a gap run backwards: 66 against 95 with every read counted, and a solve
    there takes 9 to 18 % longer."""
    ahead = backwards = 0
    for seed in range(20):
        s = NetworkSolver(FAMILIES["impingement"](seed)[0])
        ahead += sum(len(_passes(s, x, monkeypatch)[0]) for x in _points(s, seed))
    s = NetworkSolver(_rows_apart(_gap_run_backwards()))
    for seed in range(10):
        backwards += sum(len(_passes(s, x, monkeypatch)[0]) for x in _points(s, seed)[1:])
    assert backwards < 80
    assert ahead < 131


def test_a_row_reads_only_gas_that_reaches_it() -> None:
    """The bypass where some of it arrives, the node beyond the exit where gas
    comes in there and reaches the row."""
    plate = _starved_array(0.02).elements["ia__p4"]
    plate._crossflow_sources, plate._gap_outlets = ["up"], ["down"]
    plate._bypass_segment, plate._bypass_node = "lead", "bypass"
    plate._exit_segment, plate._exit_node = "last", "exit"

    def read(up: float, lead: float, down: float, last: float) -> list[str]:
        flows = {"up": up, "lead": lead, "down": down, "last": last}
        return plate.network_temperature_inputs(1.0, flows)

    assert read(3.0, 2.0, 4.0, 5.0) == ["bypass"]
    assert read(-3.0, -2.0, 4.0, 5.0) == []
    assert read(3.0, 2.0, -4.0, -5.0) == ["bypass", "exit"]
    assert read(-3.0, -2.0, -4.0, 1.0) == []


def test_a_wall_reads_its_rows_bypass() -> None:
    s = NetworkSolver(_rows_apart(_starved_array(0.02)))
    x = np.array(s._build_x0())
    names = [f"ia__{e}.m_dot" for e in ("x0", "x1", "x2", "x3")]
    x[[s._name_to_index[n] for n in names]] = 1e-2
    x[s._name_to_index["ia__p4.m_dot"]] = 1e-3
    assert s._wall_reads(x)["ia__c4"] == {"supply", "ia__c3", "bypass"}


@pytest.mark.parametrize(
    "build",
    [
        film_inf._net,
        lambda: liner_film._net(liner_film._liner(), hot_mix=True, mixed_supply=True),
        slot_film._net,
        lambda: slot_film._net(mixed_supply=True),
    ],
    ids=["film", "liner", "slot", "slot, mixed supply"],
)
def test_films_too(build: Callable[[], FlowNetwork], monkeypatch: pytest.MonkeyPatch) -> None:
    s = NetworkSolver(build())
    for x in _points(s, 1):
        assert _passes(s, x, monkeypatch)[0] <= _on_a_loop(s, x)


def _rows_apart(g: FlowNetwork) -> FlowNetwork:
    """The array with each row's wall to 1200 K gas of its own: on one hot duct
    every row reads the gas behind all the others' walls (#1627)."""
    for wall in list(g.walls.values()):
        del g.walls[wall.id]
        plate = next(e for e in wall.endpoints if e != "hot")
        g.add_wall(
            ThermalWall(
                wall.id, plate, None, layers=wall.layers, side_b=HeatLoss(T_ext=1200.0, h=300.0)
            )
        )
    return g


def _gap_run_backwards() -> FlowNetwork:
    """Exit gas at 900 K runs up the gap and out through most of the holes."""
    g = _starved_array(None)
    for n, P, T in (("feed", 0.989e5, 300.0), ("bypass_in", 0.99e5, 300.0), ("exit", 1e5, 900.0)):
        assert isinstance(g.nodes[n], PressureBoundary)
        g.nodes[n].Pt, g.nodes[n].Tt = P, T
    return g


@pytest.mark.parametrize(
    ("build", "ahead", "passes"),
    [
        (lambda: _rows_apart(_starved_array(None)), set(), 1),  # every row blows
        (lambda: _rows_apart(_starved_array(0.002)), set(), 1),  # with a weak bypass
        # Reversed rows feed the supply that every row reads: one loop.
        (lambda: _rows_apart(_gap_run_backwards()), {"supply"}, 4),
    ],
    ids=["blowing", "bypass", "backwards"],
)
def test_an_array_with_walls(
    build: Callable[[], FlowNetwork],
    ahead: set[str],
    passes: int,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    s = NetworkSolver(build())
    r = s.solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    seen = _passes(s, np.array(r["__x_solution__"]), monkeypatch)
    assert seen[0] == ahead
    assert len(seen) <= passes


@pytest.mark.parametrize("bypass", [None, 0.002])
def test_rows_on_one_hot_duct_are_a_loop(
    bypass: float | None, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Each row's heat depends on the gas behind all the others' walls (#1627):
    read ahead, and settled in a few passes."""
    s = NetworkSolver(_starved_array(bypass))
    r = s.solve(timeout=60.0)
    assert r["__success__"], r["__message__"]
    x = np.array(r["__x_solution__"])
    seen = _passes(s, x, monkeypatch)
    assert seen[0] and seen[0] <= _on_a_loop(s, x)
    assert len(seen) <= 4


def test_the_states_do_not_depend_on_the_order(monkeypatch: pytest.MonkeyPatch) -> None:
    """The passes settle whatever the order: network order gives the same F."""
    s = NetworkSolver(_gap_run_backwards())
    x = np.array(s.solve(timeout=60.0)["__x_solution__"]) * 1.01
    F = s._residuals(x)
    monkeypatch.setattr(s, "_propagation_order", lambda *_: list(s.network.nodes))
    assert np.allclose(s._residuals(x), F, rtol=0.0, atol=1e-9 * np.abs(F).max())
