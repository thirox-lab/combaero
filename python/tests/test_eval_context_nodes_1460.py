"""Node aggregates live in the evaluation context, not on the nodes (#1460 2c).

PlenumNode, MomentumChamberNode and CombustorNode used to write their
per-evaluation aggregates (``_total_m_dot``, ``_inflows``,
``_upstream_m_dot_jac``, a combustor's ``_T_burned`` / ``_T_unburned`` /
``_unburned_streams``) onto themselves; ``compute_derived_state`` now returns
them in a ``NodeDerived`` that the propagation keeps in the context. Pinned:
1. an evaluation writes no attribute on those nodes;
2. an override returning a bare (Tt, Y, mix) tuple on them is refused (it
   would drop the aggregates silently: a merge chamber would see no side
   streams, a combustor no unburned temperature);
3. after a failed solve with retries the last solve's context holds the
   aggregates at the returned ``__x_solution__``;
4. that context still deep-copies and pickles (#1164).
"""

from __future__ import annotations

import contextlib
import copy
import pickle
import sys
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from combaero.network import (
    CombustorNode,
    MomentumChamberNode,
    NetworkSolver,
    PlenumNode,
)
from combaero.network._eval_context import EvalContext

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "stress"))
from networks import FAMILIES  # noqa: E402

_NODE_TYPES = (PlenumNode, MomentumChamberNode, CombustorNode)


def _freeze(v: Any) -> Any:
    """Plain values by value, containers element-wise, other objects (the
    graph's elements a node holds) by identity."""
    if v is None or isinstance(v, (bool, int, float, str)):
        return v
    if isinstance(v, np.ndarray):
        return ("ndarray", v.tobytes(), v.shape)
    if isinstance(v, (list, tuple)):
        return (type(v).__name__, tuple(_freeze(x) for x in v))
    if isinstance(v, dict):
        return ("dict", tuple(sorted((str(k), _freeze(x)) for k, x in v.items())))
    return ("obj", id(v))


def _snapshot(net: Any) -> dict[str, dict[str, Any]]:
    return {
        nid: {k: _freeze(v) for k, v in vars(n).items()}
        for nid, n in net.nodes.items()
        if isinstance(n, _NODE_TYPES)
    }


@pytest.mark.parametrize(
    ("family", "seed"),
    [("fuel_controller", 0), ("ideal_nport", 0), ("tee3", 0), ("effusion", 0), ("random", 0)],
)
def test_an_evaluation_writes_no_node_aggregate(family: str, seed: int) -> None:
    net, _ = FAMILIES[family](seed)
    s = NetworkSolver(net)
    x0 = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    before = _snapshot(net)
    assert before, f"{family}/{seed} has no plenum, chamber or combustor"
    rng = np.random.default_rng(1460)
    for x in (x0, x0 * (1.0 + 1e-3 * rng.standard_normal(x0.size))):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with contextlib.suppress(ValueError, RuntimeError, ArithmeticError):
                s._residuals_and_jacobian(x)  # noqa: SLF001
    after = _snapshot(net)
    for nid, attrs in after.items():
        new = set(attrs) - set(before[nid])
        assert not new, (nid, sorted(new))
        for k, v in attrs.items():
            assert before[nid][k] == v, (nid, k)


class _TuplePlenum(PlenumNode):
    """A legacy override that returns the base result as a bare tuple."""

    def compute_derived_state(self, upstream_states: Any, **kw: Any) -> Any:
        T, Y, mix = super().compute_derived_state(upstream_states, **kw)
        return T, Y, mix


def test_a_bare_tuple_override_is_refused() -> None:
    net, _ = FAMILIES["effusion"](0)
    nid, old = next((k, n) for k, n in net.nodes.items() if type(n) is PlenumNode)
    new = _TuplePlenum(nid)
    new.__dict__.update(old.__dict__)
    net.nodes[nid] = new
    s = NetworkSolver(net)
    x0 = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    with pytest.raises(TypeError, match=rf"Node '{nid}' \(_TuplePlenum\).*plain tuple"):
        s._residuals_and_jacobian(x0, compute_jacobian=False)  # noqa: SLF001


@pytest.mark.parametrize(("family", "seed"), [("ejector", 1), ("tee3", 1)])
def test_failed_solve_context_holds_the_returned_points_aggregates(family: str, seed: int) -> None:
    net, _ = FAMILIES[family](seed)
    s = NetworkSolver(net)
    s.homotopy_retry = True
    s.bc_ramp_retry = True
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sol = s.solve(timeout=20.0)
    assert not sol["__success__"]
    x_ret = np.asarray(sol["__x_solution__"], dtype=float)
    fresh = EvalContext()
    s._propagate_states(x_ret, with_relay=False, ctx=fresh)  # noqa: SLF001
    last = s._last_solve_ctx  # noqa: SLF001
    checked = 0
    for nid, nd in fresh.nodes.items():
        if not isinstance(net.nodes[nid], _NODE_TYPES):
            continue
        got = last.nodes[nid]
        assert got.total_m_dot == nd.total_m_dot, (family, seed, nid)
        assert len(got.inflows) == len(nd.inflows), (family, seed, nid)
        checked += 1
    assert checked, f"{family}/{seed} has no plenum, chamber or combustor"


def test_the_last_solve_context_copies_and_pickles_with_a_combustor() -> None:
    net, _ = FAMILIES["fuel_controller"](0)
    s = NetworkSolver(net)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sol = s.solve(timeout=20.0)
    assert sol["__success__"], sol["__message__"]
    ctx = s._last_solve_ctx  # noqa: SLF001
    comb = next(nid for nid, n in net.nodes.items() if isinstance(n, CombustorNode))
    assert ctx.nodes[comb].T_burned is not None
    clone = pickle.loads(pickle.dumps(ctx))
    assert clone.nodes[comb].T_burned == ctx.nodes[comb].T_burned
    assert copy.deepcopy(ctx).nodes[comb].T_unburned == ctx.nodes[comb].T_unburned


def _liner_net(liner_cls: type) -> Any:
    """combustor_pressure_loss_example's network, the liner of ``liner_cls``."""
    import combaero as cb
    from combaero.network import (
        FlowNetwork,
        LinearThetaFractionLoss,
        LosslessConnectionElement,
        MassFlowBoundary,
        OrificeElement,
        PressureBoundary,
    )

    net = FlowNetwork()
    net.add_node(MassFlowBoundary("Inlet", m_dot=10.0, Tt=700.0, Y=list(cb.species.dry_air_mass())))
    net.add_node(
        MassFlowBoundary("Fuel", m_dot=0.5, Tt=300.0, Y=list(cb.species.pure_species("CH4")))
    )
    net.add_node(CombustorNode("MainBurner"))
    net.add_node(PlenumNode("PreOutlet"))
    net.add_node(PressureBoundary("Outlet", Pt=450000.0))
    net.add_element(LosslessConnectionElement("Air", from_node="Inlet", to_node="MainBurner"))
    net.add_element(LosslessConnectionElement("FuelLine", from_node="Fuel", to_node="MainBurner"))
    net.add_element(
        liner_cls(
            "Liner",
            from_node="MainBurner",
            to_node="PreOutlet",
            correlation=LinearThetaFractionLoss(k=0.005, xi0=0.03),
        )
    )
    net.add_element(
        OrificeElement(
            "Exit",
            from_node="PreOutlet",
            to_node="Outlet",
            Cd=0.8,
            correlation="fixed",
            diameter=0.356825,
        )
    )
    return net


def test_a_kwargs_forwarding_element_subclass_gets_no_eval_ctx() -> None:
    """eval_ctx goes to PressureLossElement only: a subclass of another
    element that forwards **kwargs to its base would hand the base a keyword
    it does not take (#1484 review: OrificeElement.residuals() got an
    unexpected keyword argument 'eval_ctx', and solve() aborted)."""
    net, _ = FAMILIES["series"](0)
    eid = next(iter(net.elements))
    base = type(net.elements[eid])

    class Fwd(base):  # type: ignore[valid-type, misc]
        residual_scale_kind = base.residual_scale_kind

        def residuals(self, state_in: Any, state_out: Any, **kw: Any) -> Any:
            return super().residuals(state_in, state_out, **kw)

        def diagnostics(self, state_in: Any, state_out: Any, **kw: Any) -> Any:
            return super().diagnostics(state_in, state_out, **kw)

    net.elements[eid].__class__ = Fwd
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = NetworkSolver(net).solve(timeout=30.0)
    assert r["__success__"], r["__message__"]


def test_a_theta_liner_subclass_must_take_eval_ctx() -> None:
    """A PressureLossElement subclass with a theta source reads the source's
    burned / unburned split from the context, so its residuals() must take
    eval_ctx (or **kwargs): one that does not is refused (theta would read 0
    otherwise); one that forwards **kwargs gets the base's theta."""
    from combaero.network import PressureLossElement

    class Plain(PressureLossElement):
        residual_scale_kind = PressureLossElement.residual_scale_kind

        def residuals(self, state_in: Any, state_out: Any) -> Any:
            return super().residuals(state_in, state_out)

    class Fwd(PressureLossElement):
        residual_scale_kind = PressureLossElement.residual_scale_kind

        def residuals(self, state_in: Any, state_out: Any, **kw: Any) -> Any:
            return super().residuals(state_in, state_out, **kw)

    with pytest.raises(
        TypeError, match=r"Element 'Liner' \(Plain\): residuals\(\) does not accept"
    ):
        NetworkSolver(_liner_net(Plain)).solve()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ref = NetworkSolver(_liner_net(PressureLossElement)).solve()
        got = NetworkSolver(_liner_net(Fwd)).solve()
    assert ref["__success__"] and got["__success__"]
    assert got["MainBurner.theta"] == ref["MainBurner.theta"]
    assert got["PreOutlet.Pt"] == ref["PreOutlet.Pt"]
