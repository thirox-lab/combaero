"""An orifice's flow at given node states, whichever way it runs."""

from __future__ import annotations

from typing import Any


def hole_flow(el: Any, si: Any, so: Any, flows: Any = None, cd: float | None = None) -> float:
    """The element's m_calc: the two directions' flows, each with its own Cd
    (or ``cd``), weighted by the hole's flow_weight as its row is."""
    w = el._hole_cd.flow_weight(si, so, flows)[0]
    m = 0.0
    for weight, reverse in ((w, False), (1.0 - w, True)):
        if weight > 0.0:
            c = el._effective_Cd(si, so, flows, reverse) if cd is None else cd
            m += weight * el._flow_and_partials(si, so, c, flows, reverse)[0]
    return m
