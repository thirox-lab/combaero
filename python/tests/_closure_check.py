"""Global energy and node mass closure of a converged network solve (#481).

The network is the control volume. Enthalpy enters with every stream that
leaves a boundary and leaves with every stream that enters one, at the state
of the node the stream comes FROM -- by the sign of its flow, not the
element's declared direction. Heat enters through the user's
EnergyBoundaries (Q, and ``{node}.Q_fraction`` for 'fraction') and the shaft
work of compressors and turbines (``{elem}.dh``, #893), leaves
through walls that put heat on a boundary (``{node}.Q_wall_out``) and through
a wall's HeatLoss side to its external temperature (``{wall}.Q_loss``, #970),
and is not taken up where a node cannot absorb it (``{node}.Q_withheld``):

    sum_out m h + sum Q_wall_out + sum Q_loss + sum Q_withheld
        - sum_in m h - sum Q_user = 0

conftest.py runs this on every converged ``NetworkSolver.solve`` in the
suite, so every test network is also a conservation test.
"""

from __future__ import annotations

from typing import Any

import numpy as np

import combaero as cb
from combaero.network import CombustorNode, MassFlowBoundary, PressureBoundary


def _h(state: Any) -> float:
    return float(cb.h_mass(float(state.Tt), cb.mass_to_mole(list(state.Y))))


def _cpT(state: Any) -> float:
    """Sensible magnitude of a stream's enthalpy, the scale its balance is
    judged on: absolute h is near zero for air at ambient, whatever the flow."""
    return float(cb.cp_mass(float(state.Tt), cb.mass_to_mole(list(state.Y)))) * float(state.Tt)


def closure(solver: Any, result: dict) -> dict[str, float] | None:
    """Imbalances of a converged solve, or None where the check does not apply."""
    net = solver.network
    nodes = net.nodes
    # A MassFlowBoundary is an interior node with a stream of its own: a
    # supply at its given Tt and Y, a withdrawal (m_dot < 0) at the node's
    # state. Checked against what it was given, not against the state it
    # delivers: a source that dropped its own stream from its mix passed when
    # it was left out of the control volume (#1263). A sink that takes flow
    # out (elements into it only, m_dot >= 0) stays outside, as a
    # PressureBoundary does.
    injections = {
        n: o
        for n, o in nodes.items()
        if isinstance(o, MassFlowBoundary)
        and (net.get_downstream_elements(n) or float(o.m_dot) < 0.0)
    }
    bnd = {
        n
        for n, o in nodes.items()
        if isinstance(o, (PressureBoundary, MassFlowBoundary)) and n not in injections
    }
    for node in nodes.values():
        # A combustor's 'fraction' acts on its products' sensible enthalpy,
        # which the result does not report.
        if isinstance(node, CombustorNode) and any(
            getattr(eb, "fraction", 0.0) for eb in getattr(node, "energy_boundaries", []) or []
        ):
            return None

    x = np.asarray(result["__x_solution__"], dtype=float)
    idx = solver._unknown_indices
    two = solver._two_port_mdot_indices()
    from combaero.network._eval_context import EvalContext

    ctx = solver._last_solve_ctx or EvalContext()
    state = {n: solver._get_node_state(o, x, ctx) for n, o in nodes.items()}
    h = {n: _h(st) for n, st in state.items()}
    cpT = {n: _cpT(st) for n, st in state.items()}

    e_in = e_out = 0.0
    thermal = 0.0
    imbalance = dict.fromkeys(nodes, 0.0)
    for eid, e in net.elements.items():
        if eid in two:
            m = float(x[two[eid]])
            up, down = (e.from_node, e.to_node) if m >= 0.0 else (e.to_node, e.from_node)
            q = abs(m)
            if up in bnd:
                e_in += q * h[up]
                thermal += q * cpT[up]
            if down in bnd:
                h_leave = h[up]
                if getattr(e, "outlet_stagnation", None) is not None and m >= 0.0:
                    # through a compressor or turbine: at its outlet Tt (#893)
                    st = state[up]
                    Tt_out = float(e.outlet_stagnation(st)[0])
                    h_leave = float(cb.h_mass(Tt_out, cb.mass_to_mole(list(st.Y))))
                e_out += q * h_leave
                thermal += q * cpT[up]
            imbalance[down] += q
            imbalance[up] -= q
            continue
        ind = idx.get(eid, [])

        def flow(n: str, _e: Any = e, _ind: list[int] = ind) -> float:
            try:
                return float(_e.flow_at_node(n, x, _ind))
            except (IndexError, TypeError):
                return 0.0

        q_src = {n: flow(n) for n in e.all_source_nodes()}
        tot = sum(q_src.values())
        H = sum(q * h[n] for n, q in q_src.items())
        h_e = H / tot if abs(tot) > 1e-300 else 0.0
        for n, q in q_src.items():
            if n in bnd:
                e_in += q * h[n]
                thermal += abs(q) * cpT[n]
            imbalance[n] -= q
        for n in e.all_sink_nodes():
            q = flow(n)
            if n in bnd:
                e_out += q * h_e
            imbalance[n] += q

    for n, o in injections.items():
        # a FuelBoundary's flow is solved: the result's
        m_own = float(result.get(f"{n}.m_dot", o.m_dot))
        if not net.get_downstream_elements(n):
            m_own = -m_own  # a sink's m_dot counts out of the network
        Y = o.Y if o.Y is not None else list(cb.mole_to_mass(cb.species.dry_air()))
        X = cb.mass_to_mole(list(Y))
        h_own = float(cb.h_mass(float(o.Tt), X))
        cpT_own = float(cb.cp_mass(float(o.Tt), X)) * float(o.Tt)
        if m_own < 0.0:
            h_own, cpT_own = h[n], cpT[n]
        e_in += m_own * h_own
        thermal += abs(m_own) * cpT_own
        imbalance[n] += m_own

    q_terms = [
        float(result[eb.unknown_name]) if eb.is_target else float(eb.Q)
        for node in nodes.values()
        for eb in getattr(node, "energy_boundaries", []) or []
    ]
    q_terms += [v for k, v in result.items() if isinstance(k, str) and k.endswith(".Q_fraction")]
    # Shaft work into the flow (#893): m dh of each compressor and turbine.
    for eid, e in net.elements.items():
        if getattr(e, "outlet_stagnation", None) is not None and eid in two:
            q_terms.append(abs(float(x[two[eid]])) * float(result.get(f"{eid}.dh", 0.0)))
    q_user = sum(q_terms)
    q_wall_out = sum(
        v for k, v in result.items() if isinstance(k, str) and k.endswith(".Q_wall_out")
    )
    q_withheld = sum(
        v for k, v in result.items() if isinstance(k, str) and k.endswith(".Q_withheld")
    )
    q_loss = sum(float(result.get(f"{wid}.Q_loss", 0.0)) for wid in net.walls)
    mass = sum(abs(v) for n, v in imbalance.items() if n not in bnd)
    h_span = max((abs(v) for v in h.values()), default=0.0)
    # Each heat and work term by its size, as the solver's ledger (#1490,
    # #1511): a closed loop's cooler and compressor cancel in q_user, and a
    # 1e-7 tolerance on their 2 W net held a 2e-9 relative closure to account.
    q_abs = sum(abs(q) for q in q_terms) + abs(q_wall_out) + abs(q_withheld) + abs(q_loss)
    scale = max(abs(e_in), abs(e_out), q_abs, thermal, 1.0)
    return {
        "energy": e_out + q_wall_out + q_loss + q_withheld - e_in - q_user,
        "energy_tol": 1e-7 * scale + mass * (h_span + 1.0),
        "mass": mass,
        "scale": scale,
    }
