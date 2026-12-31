"""An impingement gap fed above its supply at one end (#1684).

The start guess charged a velocity head at every row of holes. That is what
jets cost that join the gap at rest; here the gap feeds the holes, and it
started at half its flow, with its pressure spread over all rows. In a band of
end pressures no solve got from there to the flow that runs the whole gap.
"""

from __future__ import annotations

import pytest
from test_gap_fed_at_both_ends_1610 import _array, _gap, _solve

import combaero as cb
import combaero.network.solver as solver_module
from combaero.network import (
    FlowNetwork,
    HoleCd,
    ImpingementArray,
    NetworkSolver,
    PressureBoundary,
)

_AIR = cb.species.dry_air_mass()


@pytest.mark.parametrize("ducts", [False, True])
@pytest.mark.parametrize(
    ("near", "friction"),
    [(2.3e5, 0.1), (2.5e5, 0.1), (2.7e5, 0.2), (3.1e5, 0.3), (3.3e5, 0.5), (3.9e5, 0.5)],
)
def test_the_issues_arrays_solve(near: float, friction: float, ducts: bool) -> None:
    r = _solve(_array(near, 1.0e5, ducts, friction))
    assert min(_gap(r)) > 0.0
    assert all(r[f"ia__p{i}.m_dot"] < 0.0 for i in range(1, 9))


def _long(near: float, far: float) -> FlowNetwork:
    """Sixteen rows, nearly no friction: the far end fails there as well."""
    g = FlowNetwork()
    for n, P in (("supply", 2.0e5), ("near", near), ("far", far)):
        g.add_node(PressureBoundary(n, Pt=P, Tt=420.0, Y=_AIR))
    ImpingementArray(
        "ia", n_rows=16, d_jet=1.6e-3, xn_d=3.31, yn_d=3.67, z_d=1.39, span=0.0354,
        plate_thickness=3.2e-3,
        hole_cd=HoleCd(correlation="fixed", Cd=0.7, exit_crossflow="none"),
    ).add_to(g, "supply", "far", bypass="near")  # fmt: skip
    for i in range(17):
        g.elements[f"ia__x{i}"].surface.f_multiplier = 0.085
    return g


@pytest.mark.parametrize(("near", "far"), [(2.24e5, 2.0e5), (2.0e5, 2.24e5)])
def test_either_end_of_a_long_gap(near: float, far: float) -> None:
    r = _solve(_long(near, far))
    gap = [r[f"ia__x{i}.m_dot"] for i in range(17)]
    assert all((m > 0.0) == (near > far) for m in gap)


def _guess(
    near: float | None, supply: float, far: float, T_near: float = 300.0, entry_K: float = 0.0
) -> tuple[dict, dict, FlowNetwork, float]:
    """(pressures, flows, the network, one head per flow squared) of the start."""
    g = FlowNetwork()
    ends = {"supply": supply, "far": far} | ({} if near is None else {"near": near})
    for n, P in ends.items():
        g.add_node(PressureBoundary(n, Pt=P, Tt=T_near if n == "near" else 300.0, Y=_AIR))
    ImpingementArray(
        "ia", n_rows=5, d_jet=2e-3, xn_d=5.0, yn_d=4.0, z_d=1.5, span=0.1, plate_thickness=2e-3,
        bypass_entry_K=entry_K,
        hole_cd=HoleCd(correlation="fixed", Cd=0.7, exit_crossflow="none"),
    ).add_to(g, "supply", "far", **({} if near is None else {"bypass": "near"}))  # fmt: skip
    s = NetworkSolver(g)
    g.resolve_all_topology()
    ref = s._infer_reference_state()  # noqa: SLF001
    p, m = s._resistance_network_guess(ref)  # noqa: SLF001
    x = g.elements["ia__x1"]
    P_ref = sum(ends.values()) / len(ends)
    rho = cb.density(ref["T"], P_ref, cb.mass_to_mole(ref["Y"]))
    return p | ends, m, g, 1.0 / (2.0 * rho * x.area**2)


@pytest.fixture
def _no_floor(monkeypatch: pytest.MonkeyPatch) -> None:
    """The start's conductances without the flow that keeps them finite at rest."""
    monkeypatch.setattr(solver_module, "SEED_MDOT_FLOOR", 1e-12)


def _friction(g: FlowNetwork, m: dict, head: float, rows: range) -> float:
    xs = [g.elements[f"ia__x{i}"] for i in rows]
    f = [0.02 * x.length / (x.Dh or x.diameter) for x in xs]
    return sum(k * head * m[x.id] ** 2 for k, x in zip(f, xs, strict=True))


@pytest.mark.usefixtures("_no_floor")
def test_jets_that_join_pay_two_heads_of_the_exit_flow() -> None:
    """P + G^2/rho is constant along a closed gap, whatever the rows bring."""
    p, m, g, head = _guess(None, 1.02e5, 1.0e5)
    drop = p["ia__c1"] - p["far"]
    paid = 2.0 * head * m["ia__x5"] ** 2
    assert drop - _friction(g, m, head, range(1, 6)) == pytest.approx(paid, rel=1e-4)
    assert paid > 0.2 * drop


@pytest.mark.usefixtures("_no_floor")
@pytest.mark.parametrize("backwards", [False, True])
def test_gas_that_leaves_pays_nothing(backwards: bool) -> None:
    """One head where the gap is entered from rest, then friction only."""
    ends = (1.0e5, 1.0e5, 1.04e5) if backwards else (1.04e5, 1.0e5, 1.0e5)
    p, m, g, head = _guess(*ends)
    fed, first, last, out = (
        ("far", "ia__c5", "ia__c1", "near") if backwards else ("near", "ia__c1", "ia__c5", "far")
    )
    inlet, outlet = (5, 0) if backwards else (0, 5)
    assert all((m[f"ia__x{i}"] < 0.0) == backwards for i in range(6))
    assert all(m[f"ia__p{i}"] < 0.0 for i in range(1, 6))
    enters = p[fed] - p[first] - _friction(g, m, head, range(inlet, inlet + 1))
    assert enters == pytest.approx(head * m[f"ia__x{inlet}"] ** 2, rel=1e-4)
    for a, b, rows in ((first, last, range(1, 5)), (last, out, range(outlet, outlet + 1))):
        assert p[a] - p[b] == pytest.approx(_friction(g, m, head, rows), rel=1e-4)


@pytest.mark.usefixtures("_no_floor")
def test_hot_gas_pays_for_its_own_density() -> None:
    p, m, g, head = _guess(1.04e5, 1.0e5, 1.0e5, T_near=1200.0)
    hotter = 1200.0 / NetworkSolver(g)._infer_reference_state()["T"]  # noqa: SLF001
    assert hotter > 1.5
    paid = head * m["ia__x0"] ** 2 + _friction(g, m, head, range(1))
    # Within what the start's passes over the temperatures leave (5 %).
    assert p["near"] - p["ia__c1"] == pytest.approx(hotter * paid, rel=0.05)


@pytest.mark.parametrize(
    ("near", "far", "friction"),
    [(1.6e5, 0.57e5, 0.1), (4.0e5, 0.57e5, 0.05), (2.2e5, 0.8e5, 0.05), (5.0e5, 0.8e5, 0.15)],
)
def test_the_start_settles(
    near: float, far: float, friction: float, monkeypatch: pytest.MonkeyPatch
) -> None:
    """With the outlet below the supply some rows blow and others drink. Damped
    alike all the way, the start went round in circles and was wherever its
    last step left it. Damped by 0.75 the second and third still do; damped
    after 125 steps the last one runs out."""

    def start(steps: int) -> list[float]:
        monkeypatch.setattr(solver_module, "SEED_MAX_ITER", steps)
        s = NetworkSolver(_array(near, far, friction=friction))
        s.network.resolve_all_topology()
        m = s._resistance_network_guess(s._infer_reference_state())[1]  # noqa: SLF001
        return [m[f"ia__x{i}"] for i in range(9)]

    assert start(200) == start(203)  # done before, so no step more


@pytest.mark.usefixtures("_no_floor")
def test_the_entry_loss_is_paid() -> None:
    p, m, g, head = _guess(1.04e5, 1.0e5, 1.0e5, entry_K=1.5)
    paid = p["near"] - p["ia__c1"] - _friction(g, m, head, range(1))
    assert paid == pytest.approx(2.5 * head * m["ia__x0"] ** 2, rel=1e-4)


@pytest.mark.usefixtures("_no_floor")
def test_where_the_flow_parts_nothing_arrives() -> None:
    """Supply above both ends: the segments on both sides of the parting pay for
    all they carry."""
    p, m, g, head = _guess(1.0e5, 1.05e5, 1.0e5)
    i = next(i for i in range(1, 6) if m[f"ia__x{i - 1}"] < 0.0 < m[f"ia__x{i}"])
    ends = [("near", 0), *((f"ia__c{j}", j) for j in range(1, 6)), ("far", 6)]
    for to, x in ((ends[i - 1][0], i - 1), (ends[i + 1][0], i)):
        paid = p[f"ia__c{i}"] - p[to] - _friction(g, m, head, range(x, x + 1))
        assert paid == pytest.approx(2.0 * head * m[f"ia__x{x}"] ** 2, rel=1e-4)


def test_a_gap_without_friction_starts_near_its_flow() -> None:
    """It got a share of the holes' resistance, and a quarter of its flow."""
    g = _array(1.3e5, 1.0e5, friction=0.0)
    s = NetworkSolver(g)
    x0 = s._build_x0()  # noqa: SLF001
    start = dict(zip(s.unknown_names, x0, strict=True))
    r = _solve(g)
    assert start["ia__x0.m_dot"] == pytest.approx(r["ia__x0.m_dot"], rel=0.3)
