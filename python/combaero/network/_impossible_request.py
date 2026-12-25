"""What a failed solve's network probably asks for in vain (#1579).

Two requests no solver can meet: more heat out of a node than the gas passing
it holds, and more flow through a momentum chamber than the sonic flow of its
area. Read at the iterate a failed solve returns, so an estimate: the flow at
a solution, if there were one, may be another. It goes into the message and
never decides anything; some networks past either limit at one iterate solve
at another flow.
"""

from __future__ import annotations

import math
from collections.abc import Collection, Mapping, Sequence
from typing import Any

import combaero as cb


def heat_request(
    node_id: str,
    Q_out: float,
    inflows: Sequence[tuple[float, float, Sequence[float]]],
    Y_out: Sequence[float],
    m_out: float,
    fraction: float = 0.0,
) -> dict[str, Any] | None:
    """The request, if ``Q_out`` [W] is more than the gas gives up on its way
    to 0 K, where the solver stops calling it a gas (``EvalContext.T_no_gas``).

    ``inflows``: (m [kg/s], Tt [K], Y) each. At the leaving gas's composition,
    so a combustor's heat release counts. ``fraction`` is a heat loss given as
    a part of the sensible enthalpy (``EnergyBoundary.fraction``). An iterate's
    flows in and out differ: the larger counts, which holds more. By how much
    they differ says nothing: a node frozen by its cooling lets hardly
    anything through the orifice behind it."""
    m_in = sum(m for m, _, _ in inflows)
    if not (Q_out > 0.0 and m_out > 0.0 and cb.MIXER_HEAT_MDOT_FLOOR <= m_in < math.inf):
        return None
    if min(Tt for m, Tt, _ in inflows if m > 0.0) <= 0.0:
        return None  # frozen before it came here: that node is the one to name
    H_in = sum(m * cb.h_mass(Tt, list(cb.mass_to_mole(list(Y)))) for m, Tt, Y in inflows)
    X_out = list(cb.mass_to_mole(list(Y_out)))
    held = H_in - m_in * cb.h_mass(0.0, X_out)
    held += fraction * (H_in - m_in * cb.h_mass(cb.SENSIBLE_ENTHALPY_REF_T, X_out))
    m = max(m_in, m_out)
    held *= m / m_in
    if not 0.0 < held <= Q_out:
        return None
    return {
        "kind": "heat",
        "node": node_id,
        "Q_out_kW": Q_out / 1e3,
        "Q_held_kW": held / 1e3,
        "m_dot": m,
    }


def sonic_request(
    node_id: str,
    area: float,
    Pt: float,
    Tt: float,
    Y: Sequence[float],
    m_in: float,
    m_out: float,
) -> dict[str, Any] | None:
    """The request, if a momentum chamber's flow [kg/s] is more than the sonic
    one through its ``area`` at its total state. Of the flow in and out the
    smaller counts."""
    if not (area > 0.0 and Pt >= cb.P_FLOOR and Tt > 0.0):
        return None
    m_sonic = area * cb.fanno_sonic_mass_flux(Pt, Tt, list(cb.mass_to_mole(list(Y))))
    m = min(m_in, m_out)
    if not m_sonic < m < math.inf:
        return None
    return {"kind": "sonic", "node": node_id, "m_dot": m, "m_sonic": m_sonic}


def note(requests: Sequence[Mapping[str, Any]], named: Collection[str] = ()) -> str:
    """The requests in words; only the numbers for the nodes in ``named``,
    whose trouble the message has told already."""
    out = []
    for r in requests:
        if r["kind"] == "heat":
            what = "probably loses more heat than its gas holds"
            numbers = (
                f"{r['Q_out_kW']:.4g} kW out, {r['Q_held_kW']:.4g} kW held by its "
                f"{r['m_dot']:.4g} kg/s"
            )
        else:
            what = "probably has to pass more than its sonic flow"
            numbers = f"{r['m_dot']:.4g} kg/s, sonic at {r['m_sonic']:.4g} kg/s"
        out.append(f"Node '{r['node']}'{'' if r['node'] in named else ' ' + what}: {numbers}.")
    return " ".join(out)
