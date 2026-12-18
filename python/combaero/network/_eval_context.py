"""Per-evaluation context for NetworkSolver state propagation (#1460 step 2).

Holds the derived node states, undiluted film-gas states, reversed-junction
port map, wall coupling results, per-node wall and target-temperature heats,
pass-level diagnostics, and post-solve reporting overlays that ``NetworkSolver``
builds for one evaluation, instead of storing them as mutable attributes on
the solver or model objects. Remaining model-side carriers move here in later
PRs of #1460.
"""

from dataclasses import dataclass, field
from typing import Any


@dataclass
class NodeDerived:
    """Derived stagnation temperature and mass-fraction vector of one node."""

    Tt: float
    Y: list[float]


@dataclass
class EvalContext:
    """Per-evaluation propagation and post-solve reporting state for NetworkSolver."""

    nodes: dict[str, NodeDerived] = field(default_factory=dict)
    film_inf: dict[str, tuple[float, list[float]]] = field(default_factory=dict)
    rev_junctions: dict[str, Any] = field(default_factory=dict)
    T_no_gas: set[str] = field(default_factory=set)
    pass_sources: dict[str, list[tuple[Any, Any]]] = field(default_factory=dict)
    boundary_arrivals: dict[tuple[str, str], tuple[float, list[float]]] = field(
        default_factory=dict
    )
    wall_Q: dict[str, float] = field(default_factory=dict)
    target_Q: dict[str, float] = field(default_factory=dict)
    wall_results: dict[str, Any] = field(default_factory=dict)
    eval_where: str = ""
    # Post-solve reporting overlay (empty during residual/Jacobian evals)
    report_T: dict[str, float] = field(default_factory=dict)


@dataclass
class _PassState:
    """Pass-local scratch used inside ``NetworkSolver._propagate_states``."""

    prev_nodes: dict[str, NodeDerived] = field(default_factory=dict)
    prev_film_inf: dict[str, tuple[float, list[float]]] = field(default_factory=dict)
    lagged_read: bool = False
    relay_borrowed: set[str] = field(default_factory=set)
