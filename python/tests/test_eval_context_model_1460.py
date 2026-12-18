"""No evaluation writes onto the model; the deferred Jacobian is the direct one
(#1460 step 2d).

An F/J evaluation used to leave its per-evaluation quantities on the model:
the node aggregates, the wall heat, the fuel flow (steps 2a-2c), and last the
wall-heated duct's own exit state (``ChannelElement._rayleigh_exit``) and the
composition directions every element was handed before its Jacobian was read
(``_composition_directions``). They live in the evaluation's ``EvalContext``
now. Pinned over every stress family, at the start point and at a perturbed
point: no node, element, wall, layer or boundary attribute changes, through
an eager F+J, a residual-only F and its deferred J; and that deferred J is
bitwise the direct one.

The ideal tee no longer keeps the port densities of the last point evaluated
for its post-solve energy check (``_last_port_rho``): the solver hands it the
ports' states at the root it checks. Still written: the Fanno kernels' warm
starts (step 4).
"""

from __future__ import annotations

import sys
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from combaero.network import NetworkSolver
from combaero.network.solver import _KERNEL_WARM_STARTS

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "stress"))
from networks import FAMILIES  # noqa: E402

#: Model attributes an evaluation may still write: the Fanno warm starts (step 4).
STILL_WRITTEN: frozenset[str] = frozenset(_KERNEL_WARM_STARTS)


def _model_objects(net: Any) -> list[tuple[str, Any]]:
    """Every node, element, wall, wall layer and energy boundary, once each."""
    out: list[tuple[str, Any]] = []
    seen: set[int] = set()

    def add(label: str, obj: Any) -> None:
        if id(obj) not in seen:
            seen.add(id(obj))
            out.append((label, obj))

    for nid, node in net.nodes.items():
        add(f"node {nid}", node)
        for eb in getattr(node, "energy_boundaries", None) or []:
            add(f"energy boundary on {nid}", eb)
    for eid, elem in net.elements.items():
        add(f"element {eid}", elem)
    walls = getattr(net, "walls", {}) or {}
    for wid, wall in walls.items() if isinstance(walls, dict) else enumerate(walls):
        add(f"wall {wid}", wall)
        for i, layer in enumerate(getattr(wall, "layers", None) or []):
            add(f"layer {i} of wall {wid}", layer)
    return out


def _freeze(val: Any, depth: int = 0) -> Any:
    """Numbers, strings and arrays by value, containers element-wise, any
    other object by identity (a reference swapped is a change too)."""
    if val is None or isinstance(val, (bool, int, float, complex, str, bytes)):
        return val
    if isinstance(val, np.ndarray):
        return ("arr", val.dtype.str, val.shape, val.tobytes())
    if isinstance(val, np.generic):
        return val.item()
    if depth < 5 and isinstance(val, (list, tuple)):
        return (type(val).__name__, tuple(_freeze(v, depth + 1) for v in val))
    if depth < 5 and isinstance(val, dict):
        return ("dict", tuple((repr(k), _freeze(v, depth + 1)) for k, v in val.items()))
    if depth < 5 and isinstance(val, (set, frozenset)):
        return ("set", frozenset(repr(_freeze(v, depth + 1)) for v in val))
    return ("id", id(val))


def _snapshot(net: Any) -> dict[tuple[str, str], Any]:
    return {
        (label, k): _freeze(v)
        for label, obj in _model_objects(net)
        for k, v in vars(obj).items()
        if k not in STILL_WRITTEN
    }


def _diff(a: dict[Any, Any], b: dict[Any, Any]) -> list[Any]:
    return sorted(k for k in a.keys() | b.keys() if a.get(k, "<absent>") != b.get(k, "<absent>"))


def _points(s: NetworkSolver) -> list[np.ndarray]:
    x0 = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    return [x0, x0 * (1.0 + 0.02 * np.sin(np.arange(len(x0), dtype=float) + 1.0))]


@pytest.mark.parametrize("family", sorted(FAMILIES))
def test_no_evaluation_writes_onto_the_model(family: str) -> None:
    net, _ = FAMILIES[family](0)
    s = NetworkSolver(net)
    points = _points(s)
    # The first evaluation resolves the topology (build-time caches); the
    # snapshot is taken after it.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s._residuals_and_jacobian(points[0])  # noqa: SLF001
    before = _snapshot(net)
    for x in points:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s._residuals_and_jacobian(x)  # noqa: SLF001
            assert _diff(before, _snapshot(net)) == [], "eager F+J"
            s._residuals_and_jacobian(x, compute_jacobian=False)  # noqa: SLF001
            assert _diff(before, _snapshot(net)) == [], "residual only"
            assert s._jacobian_at_last(x) is not None  # noqa: SLF001
            assert _diff(before, _snapshot(net)) == [], "deferred J"


def _clear_warm_starts(net: Any) -> None:
    """The Fanno kernels' warm starts move their roots at round-off (step 4):
    each evaluation below starts without them, so the two paths are compared
    from the same kernel state."""
    for el in net.elements.values():
        for attr in _KERNEL_WARM_STARTS:
            if attr in vars(el):
                delattr(el, attr)


@pytest.mark.parametrize("family", sorted(FAMILIES))
def test_the_deferred_jacobian_is_the_direct_one(family: str) -> None:
    """F with the Jacobian deferred, then assembled, is bitwise F and J
    evaluated together, at the start point and a perturbed one."""
    net, _ = FAMILIES[family](0)
    s = NetworkSolver(net)
    for x in _points(s):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            _clear_warm_starts(net)
            F_direct, J_direct = s._residuals_and_jacobian(x)  # noqa: SLF001
            _clear_warm_starts(net)
            F_res, _ = s._residuals_and_jacobian(x, compute_jacobian=False)  # noqa: SLF001
            J_def = s._jacobian_at_last(x)  # noqa: SLF001
        assert F_res.tobytes() == F_direct.tobytes()
        a, b = J_direct.tocsr(), J_def.tocsr()
        a.sort_indices()
        b.sort_indices()
        assert a.shape == b.shape
        assert a.indptr.tobytes() == b.indptr.tobytes()
        assert a.indices.tobytes() == b.indices.tobytes()
        assert a.data.tobytes() == b.data.tobytes()


def _impingement_with(cls: type) -> NetworkSolver:
    """The impingement family (seed 0, whose ducts read a Rayleigh exit) with
    its ChannelElements re-classed."""
    from combaero.network import ChannelElement

    net, _ = FAMILIES["impingement"](0)
    for el in net.elements.values():
        if type(el) is ChannelElement:
            el.__class__ = cls
    return NetworkSolver(net)


def test_a_channel_override_without_eval_ctx_is_refused() -> None:
    """Without the context it would read no Rayleigh exit (adiabatic) and no
    composition directions: refused at build, not solved silently wrong."""
    from combaero.network import ChannelElement

    class Legacy(ChannelElement):
        def residuals(self, state_in: Any, state_out: Any) -> Any:
            return super().residuals(state_in, state_out)

    with pytest.raises(TypeError, match=r"residuals\(\) does not accept 'eval_ctx'"):
        _impingement_with(Legacy)._build_x0()  # noqa: SLF001


def test_a_channel_override_forwarding_kwargs_is_bitwise_the_base() -> None:
    from combaero.network import ChannelElement

    class Forwarding(ChannelElement):
        def residuals(self, state_in: Any, state_out: Any, **kw: Any) -> Any:
            return super().residuals(state_in, state_out, **kw)

        def diagnostics(self, state_in: Any, state_out: Any, **kw: Any) -> Any:
            return super().diagnostics(state_in, state_out, **kw)

    net, _ = FAMILIES["impingement"](0)
    base = NetworkSolver(net)
    sub = _impingement_with(Forwarding)
    for s in (base, sub):
        _clear_warm_starts(s.network)
    x = np.array(base._build_x0(), dtype=float)  # noqa: SLF001
    assert np.array_equal(x, np.array(sub._build_x0(), dtype=float))  # noqa: SLF001
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _clear_warm_starts(base.network)
        Fa, Ja = base._residuals_and_jacobian(x)  # noqa: SLF001
        _clear_warm_starts(sub.network)
        Fb, Jb = sub._residuals_and_jacobian(x)  # noqa: SLF001
    assert Fa.tobytes() == Fb.tobytes()
    assert (Ja != Jb).nnz == 0


def _main_face_net() -> Any:
    """Air and CH4 mix in a plenum (its composition moves with the flows);
    channel 'oa' carries the mix into a momentum chamber as its main inlet,
    so its Jacobian is chained onto the chamber's main face (#743)."""
    import combaero as cb
    from combaero.network import (
        ChannelElement,
        FlowNetwork,
        MomentumChamberNode,
        PlenumNode,
        PressureBoundary,
    )

    n = len(cb.species.dry_air())
    y_fuel = [0.0] * n
    y_fuel[cb.species_index_from_name("CH4")] = 1.0
    g = FlowNetwork()
    g.add_node(PressureBoundary("ai", Pt=1.6e5, Tt=700.0))
    g.add_node(PressureBoundary("fi", Pt=1.6e5, Tt=300.0, Y=y_fuel))
    g.add_node(PressureBoundary("si", Pt=1.6e5, Tt=400.0))
    g.add_node(PressureBoundary("ho", Pt=1.0e5, Tt=300.0))
    g.add_node(PlenumNode("mx"))
    g.add_node(MomentumChamberNode("hn", Dh=0.02, main_inlet="oa"))
    for eid, a, b, d in (
        ("ca", "ai", "mx", 0.02),
        ("cf", "fi", "mx", 0.004),
        ("oa", "mx", "hn", 0.02),
        ("os", "si", "hn", 0.006),
        ("hout", "hn", "ho", 0.02),
    ):
        g.add_element(ChannelElement(eid, a, b, length=0.3, diameter=d, regime="compressible"))
    return g


@pytest.mark.parametrize("deferred", [False, True], ids=["eager", "deferred"])
def test_every_channel_jacobian_is_read_with_the_composition_directions(
    deferred: bool, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The solver sets the directions before any element Jacobian is read, on
    both paths -- including a main-face channel, whose Jacobian is chained
    onto the face (#1487 review: it was resolved before the directions were
    set, and took the per-species path at about 13 % more F+J time)."""
    from combaero.network import ChannelElement

    seen: list[tuple[str, bool]] = []
    base = ChannelElement._compressible_flow

    def spy(self: Any, *args: Any, **kw: Any) -> Any:
        if kw.get("derivatives", True):
            ctx = kw.get("eval_ctx")
            seen.append((self.id, ctx is not None and ctx.composition_directions is not None))
        return base(self, *args, **kw)

    monkeypatch.setattr(ChannelElement, "_compressible_flow", spy)
    s = NetworkSolver(_main_face_net())
    x = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if deferred:
            s._residuals_and_jacobian(x, compute_jacobian=False)  # noqa: SLF001
            assert s._jacobian_at_last(x) is not None  # noqa: SLF001
        else:
            s._residuals_and_jacobian(x)  # noqa: SLF001
    assert {eid for eid, _ in seen} == {"ca", "cf", "oa", "os", "hout"}
    assert [eid for eid, ok in seen if not ok] == []


def test_a_main_face_jacobian_assembled_twice_is_chained_once() -> None:
    """The deferred Jacobian chains a main-face element onto its face once:
    assembled twice at the same x it is the same, and the eager one (#1487
    round 2: chained on every assembly, the second differed by 98 %)."""
    s = NetworkSolver(_main_face_net())
    x = np.array(s._build_x0(), dtype=float)  # noqa: SLF001
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _clear_warm_starts(s.network)
        _, J_eager = s._residuals_and_jacobian(x)  # noqa: SLF001
        _clear_warm_starts(s.network)
        s._residuals_and_jacobian(x, compute_jacobian=False)  # noqa: SLF001
        J1 = s._jacobian_at_last(x)  # noqa: SLF001
        J2 = s._jacobian_at_last(x)  # noqa: SLF001
    assert (J1 != J2).nnz == 0
    assert (J_eager != J1).nnz == 0
