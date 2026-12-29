"""A crossflow station's momentum balance, solved apart from the elements'
kernel (#1650): for tests that need the duct's static beside a station."""

from __future__ import annotations

import math

import combaero as cb


def moving_density(P: float, Tt: float, G: float, X: list[float]) -> float:
    """rho [kg/m^3] of gas of total temperature ``Tt`` at static ``P`` moving
    at the mass flux ``G``: h(Tt) = h(T) + (G / rho)^2 / 2, by bisection."""
    h0 = cb.h_mass(Tt, X)
    lo, hi = 0.2 * Tt, Tt
    for _ in range(80):
        T = 0.5 * (lo + hi)
        if cb.h_mass(T, X) + 0.5 * (G / cb.density(T, P, X)) ** 2 > h0:
            hi = T
        else:
            lo = T
    return float(cb.density(0.5 * (lo + hi), P, X))


def end_static(
    m: float,
    m_other: float,
    P: float,
    Tt: float,
    X: list[float],
    area: float,
    side: float = 0.0,
    own_Tt: float | None = None,
    own_X: list[float] | None = None,
) -> float:
    """The duct's static where a segment of flow ``m`` meets a station at node
    static ``P``; ``m_other`` flows on its other side, ``side`` [N] is the
    axial momentum this end is given (half a jet's, less half a bleed's).
    ``own_Tt``, ``own_X``: the segment's gas there, where it is not the node's."""
    own = (Tt if own_Tt is None else own_Tt, X if own_X is None else own_X)

    def impulse(p: float, gas: tuple[float, list[float]], G2: float) -> float:
        return p + G2 / moving_density(p, gas[0], math.sqrt(G2), gas[1])

    target = impulse(P, (Tt, X), 0.5 * (m**2 + m_other**2) / area**2) - side / area
    lo, hi = 0.5 * P, 1.5 * P  # the subsonic root: the impulse rises with p
    for _ in range(200):
        p = 0.5 * (lo + hi)
        if impulse(p, own, (m / area) ** 2) > target:
            hi = p
        else:
            lo = p
    return 0.5 * (lo + hi)


def isentropic_flux(Pt: float, Tt: float, P: float, X: list[float], K: float = 0.0) -> float:
    """G [kg/(s m^2)] of gas from rest at (Pt, Tt) to the static ``P``, with K
    dynamic heads lost on the way."""
    R = 8.31446261815324 / (cb.mwmix(X) * 1e-3)
    s0 = cb.s_mass(Tt, X, Pt)

    def excess(G: float) -> float:
        """The total pressure that G needs, less Pt, as an entropy."""
        rho = moving_density(P, Tt, G, X)
        T = P / (rho * R)
        total = P * math.exp((cb.s_mass(Tt, X, P) - cb.s_mass(T, X, P)) / R)
        return s0 - cb.s_mass(Tt, X, total + K * G * G / (2.0 * rho))

    lo, hi = 0.0, 2.0 * P / math.sqrt(R * Tt)  # Mach 1 at 1.3 of it
    for _ in range(80):
        G = 0.5 * (lo + hi)
        if excess(G) > 0.0:
            hi = G
        else:
            lo = G
    return 0.5 * (lo + hi)
