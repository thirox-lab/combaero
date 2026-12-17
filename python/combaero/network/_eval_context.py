"""Per-evaluation context for history-free network residual and Jacobian calls (#1460).

Every quantity derived during one ``NetworkSolver._residuals_and_jacobian(x)``
call lives in an ``EvalContext`` (and per-node ``NodeDerived`` records) rather
than being written onto model nodes, elements, walls, layers, boundaries or
``NetworkSolver`` attributes.
"""

from collections.abc import Iterator
from dataclasses import dataclass, field
from typing import Any


@dataclass
class NodeDerived:
    """Derived state and aggregates of one network node for one evaluation.

    Supports 3-tuple unpacking ``(Tt, Y, mix_res)`` and indexing ``[0..2]`` so
    callers of ``compute_derived_state`` keep working unchanged.
    """

    Tt: float
    Y: list[float]
    mix_res: Any = None
    # Node aggregates (PlenumNode, MomentumChamberNode, CombustorNode)
    total_m_dot: float = 0.0
    inflows: list[tuple] = field(default_factory=list)
    upstream_m_dot_jac: dict[str, float] = field(default_factory=dict)
    upstream_element_ids: list[str] = field(default_factory=list)
    # Combustor split (CombustorNode)
    T_unburned: float = 300.0
    T_burned: float = 300.0
    unburned_streams: list[tuple] = field(default_factory=list)

    def __iter__(self) -> Iterator[Any]:
        yield self.Tt
        yield self.Y
        yield self.mix_res

    def __len__(self) -> int:
        return 3

    def __getitem__(self, idx: int) -> Any:
        return (self.Tt, self.Y, self.mix_res)[idx]


@dataclass
class EvalContext:
    """All per-evaluation quantities for one residual/Jacobian evaluation."""

    nodes: dict[str, NodeDerived] = field(default_factory=dict)
    film_inf: dict[str, tuple[float, list[float]]] = field(default_factory=dict)
    rev_junctions: dict[str, Any] = field(default_factory=dict)
    rayleigh_exits: dict[str, tuple[str, float, str]] = field(default_factory=dict)
    wall_Q: dict[str, float] = field(default_factory=dict)
    target_Q: dict[str, float] = field(default_factory=dict)
    wall_results: dict[str, Any] = field(default_factory=dict)
    fuel_m_dot: dict[str, float] = field(default_factory=dict)
    composition_directions: dict[str, list[Any]] | None = None
    T_no_gas: set[str] = field(default_factory=set)
    pass_sources: dict[str, list[tuple[Any, Any]]] = field(default_factory=dict)
    boundary_arrivals: dict[tuple[str, str], tuple[float, list[float]]] = field(
        default_factory=dict
    )
    eval_where: str = ""
    # Post-solve report-only overlays (empty during residual/Jacobian evals)
    choked_bounded: dict[str, dict[str, float]] = field(default_factory=dict)
    port_rho: dict[str, list[float]] = field(default_factory=dict)
    report_T: dict[str, float] = field(default_factory=dict)


@dataclass
class _PassState:
    """Pass-local scratch used inside ``NetworkSolver._propagate_states``."""

    prev_nodes: dict[str, NodeDerived] = field(default_factory=dict)
    prev_film_inf: dict[str, tuple[float, list[float]]] = field(default_factory=dict)
    lagged_read: bool = False
    relay_borrowed: set[str] = field(default_factory=set)
