"""Per-evaluation context for NetworkSolver state propagation (#1460 step 2).

Holds the derived node states, undiluted film-gas states, reversed-junction
port map, wall coupling results, per-node wall and target-temperature heats,
pass-level diagnostics, and post-solve reporting overlays that ``NetworkSolver``
builds for one evaluation, instead of storing them as mutable attributes on
the solver or model objects. Remaining model-side carriers move here in later
PRs of #1460.
"""

from collections.abc import Iterator
from dataclasses import dataclass, field
from typing import Any, NamedTuple


@dataclass
class NodeDerived:
    """Derived state and per-evaluation aggregates of one node (#1460).

    Pure Python (never holds C++ ``MixerResult``) so ``EvalContext`` stays
    picklable and deep-copyable (#1164).
    """

    Tt: float
    Y: list[float]
    total_m_dot: float | None = None
    inflows: list[tuple[Any, ...]] = field(default_factory=list)
    upstream_m_dot_jac: dict[str, float] = field(default_factory=dict)
    T_unburned: float | None = None
    T_burned: float | None = None
    unburned_streams: list[tuple[Any, ...]] = field(default_factory=list)
    #: A merge chamber whose outlet runs backwards (``_merge_throughflow``).
    outlet_reversed: bool = False


class _DerivedStateReturn:
    """3-tuple-unpackable return of ``compute_derived_state``: ``(Tt, Y, mix_res)``
    plus ``derived: NodeDerived`` without storing C++ ``mix_res`` on ``EvalContext``."""

    __slots__ = ("derived", "mix_res")

    def __init__(self, derived: NodeDerived, mix_res: Any = None) -> None:
        self.derived = derived
        self.mix_res = mix_res

    def __iter__(self) -> Iterator[Any]:
        yield self.derived.Tt
        yield self.derived.Y
        yield self.mix_res

    def __len__(self) -> int:
        return 3

    def __getitem__(self, idx: int) -> Any:
        return (self.derived.Tt, self.derived.Y, self.mix_res)[idx]


class Arrival(NamedTuple):
    """One stream the propagation mixed into a node, as the pass mixed it.

    ``m`` is the stream's flow [kg/s] into the node (a multi-source element's
    partial flow, a reversed element's -m_dot), ``Tt`` and ``Y`` its state as
    it arrives (a turbomachine's at its outlet), ``src`` the node it comes
    from (None for an inline MassFlowBoundary's own injection) and ``elem``
    the element that carries it (None for an injection). ``weight`` is its
    weight in the mix: ``m``, except a zero-flow feed's (#1500), which mixes
    in at a small weight below the node's other flow; 0 at every root, as
    its flow is."""

    m: float
    Tt: float
    Y: list[float]
    src: str | None
    elem: Any
    weight: float


@dataclass
class EvalContext:
    """Per-evaluation propagation and post-solve reporting state for NetworkSolver."""

    nodes: dict[str, NodeDerived] = field(default_factory=dict)
    film_inf: dict[str, tuple[float, list[float]]] = field(default_factory=dict)
    rev_junctions: dict[str, Any] = field(default_factory=dict)
    T_no_gas: set[str] = field(default_factory=set)
    #: What the last pass mixed into each node it derived from streams: one
    #: record, read by every consumer of a node's inflows (the fuel
    #: controller, the second law, the closed-loop check), so none re-traces
    #: the propagation's rules. Pure sources (no inflow) have no entry.
    arrivals: dict[str, list[Arrival]] = field(default_factory=dict)
    boundary_arrivals: dict[tuple[str, str], tuple[float, list[float]]] = field(
        default_factory=dict
    )
    wall_Q: dict[str, float] = field(default_factory=dict)
    #: The part of ``wall_Q`` a node is given as a wall's side itself, not
    #: through an element's stream: what it does not take up no side loses
    #: (#1644).
    wall_Q_own: dict[str, float] = field(default_factory=dict)
    #: The part of ``wall_Q`` a stream into the node was given by a wall it
    #: limits itself: the node takes up all of it (#1675).
    wall_Q_whole: dict[str, float] = field(default_factory=dict)
    #: What of ``wall_Q_whole`` it did not, next to no flow at all.
    wall_Q_late: dict[str, float] = field(default_factory=dict)
    #: {the walls of a set: the mean temperatures its streams settled at in this
    #: evaluation's last pass, and the inverse of that iteration's Jacobian}
    #: (#1712): where the next pass starts.
    wall_means: dict[tuple[str, ...], tuple[Any, Any]] = field(default_factory=dict)
    target_Q: dict[str, float] = field(default_factory=dict)
    wall_results: dict[str, Any] = field(default_factory=dict)
    #: A FuelBoundary's flow at this x, exp of its ln m_dot unknown (#1460).
    fuel_m_dot: dict[str, float] = field(default_factory=dict)
    #: A wall-heated duct's own exit state into a node that mixes (#672):
    #: element id -> (node the flow enters, exit Tt, node it comes from).
    #: Absent where no pass took the duct's flow into such a node (adiabatic).
    rayleigh_exit: dict[str, tuple[str, float, str]] = field(default_factory=dict)
    eval_where: str = ""
    #: False when the last propagation into this context stopped unsettled
    #: (the pass cap or the early stop): its states are the last pass's.
    propagation_settled: bool = True
    #: Is a fraction loss that jumps at zero flow written as the plain blend of
    #: its two directions, not through C++ loss_reversal? The same solutions,
    #: other steps (``NetworkSolver._solve_either_turn``).
    plain_loss_turn: bool = False
    # Post-solve reporting overlay (empty during residual/Jacobian evals)
    report_T: dict[str, float] = field(default_factory=dict)
    #: A converged root's choked-bounded junctions (#788): node id -> the
    #: reported static state (``NetworkSolver._choked_bounded_junction``).
    choked_bounded: dict[str, dict[str, float]] = field(default_factory=dict)


@dataclass
class _PassState:
    """Pass-local scratch used inside ``NetworkSolver._propagate_states``."""

    prev_nodes: dict[str, NodeDerived] = field(default_factory=dict)
    prev_film_inf: dict[str, tuple[float, list[float]]] = field(default_factory=dict)
    lagged_read: bool = False
    #: The nodes this pass read ahead of its order (their state or their
    #: relay); a tear among them lags in its composition only (#1451).
    lagged_nodes: set[str] = field(default_factory=set)
    #: The film gases (``FILM_INF_PREFIX`` keys) read ahead of the order.
    lagged_films: set[str] = field(default_factory=set)
    #: What a reader in progress has read ahead, nodes and films, where it asks
    #: (``_WallReader``): what it read stands until one of them is derived.
    reading: set[str] | None = None
    #: The relay package each lagged key hands its readers this pass
    #: (``LaggedLoop.seeds``), or None on a pass that is not seeded.
    seeds: dict[str, dict[int, dict]] | None = None
    #: The nodes of a loop that overshot, on a pass that forms their heat
    #: balance (``_propagate_states``, #1649): read lagged throughout, also
    #: after their own turn, and the walls' coefficients held in the relay.
    held: frozenset[str] = frozenset()
    #: The tears (#1451) this propagation reads from x: node id -> index of
    #: its Tt unknown. The solver's own, or none for a propagation at flows
    #: other than the solve's (the oxidizer's own path, #1459), whose loop
    #: temperature is not the unknown's and lags to its own fixed point.
    #: Required, so that no pass state is untorn by default.
    tears: dict[str, int] = field(kw_only=True)
    #: The mass-flow boundaries that deliver a mix at this evaluation, not
    #: their given state (``NetworkSolver._mixing_boundaries``): read ahead
    #: of the order they lag, as a node does (#1263).
    mixing: frozenset[str] = frozenset()

    def read_ahead(self, key: str, lagged: set[str]) -> None:
        """Note that ``key`` was read ahead of the order, into ``lagged``."""
        self.lagged_read = True
        lagged.add(key)
        if self.reading is not None:
            self.reading.add(key)
