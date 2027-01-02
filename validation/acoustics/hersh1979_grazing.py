"""The resistance that flow past a hole gives it, against Hersh & Walker (1979).

NASA CR-3177: resonators with one hole or a group of them in the wall of a wind
tunnel, driven by sound at their resonance, without flow through the holes. See
extractions/hersh_walker_1979.md.

Two questions, kept apart (docs/VALIDATION_POLICY.md):

- FIDELITY: ``cb.orifice_impedance_with_flow``, which has the authors' own fit to these
  data, their Eq. 54 (#1702).
- ACCURACY, cross-source: R = M / 2 per hole, for a stream without a boundary layer
  (Rice, as the report cites it), which was not built on these data: what combaero had.

A point counts where the flow sets the resistance and not the sound: the speed the
sound pressure alone would give the gas in the hole, sqrt(p / rho), at most 0.2 of the
flow's. A resonator's score is the median of calculated over measured.

    uv run python -m validation.acoustics.hersh1979_grazing
"""

from __future__ import annotations

import csv
import math
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from statistics import median

import combaero as cb

DATA = Path(__file__).parent / "data" / "hersh1979"
#: The tunnel wall's boundary layer [m], measured once, at 85.65 m/s (fig. 6).
DELTA = 7.62e-3
P_ATM = 101325.0
MOST_SOUND = 0.2
#: "misfit": a row's columns disagree; "blank": one is missing.
TRUSTED = ("sure", "cut")


@dataclass(frozen=True)
class Resonator:
    series: str
    model: int
    d: float  # [m]
    t: float  # [m]
    f: float  # [Hz]
    T: float  # [K]


@dataclass(frozen=True)
class Point:
    u: float  # free stream [m/s]
    level: float  # sound pressure level at the wall [dB]
    R: float  # measured, of the hole's area, over rho c


@dataclass(frozen=True)
class Score:
    resonator: Resonator
    n: int
    ratio: float  # median of calculated / measured


def _rows(name: str) -> list[dict[str, str]]:
    with open(DATA / name) as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def resonators() -> dict[tuple[str, int], Resonator]:
    out = {}
    for r in _rows("resonators.csv"):
        # Single 15 has no heading in the scan: room temperature.
        T = (float(r["air_F"] or 68.0) - 32.0) / 1.8 + 273.15
        d, t = (1e-3 * float(r[k]) for k in ("hole_mm", "thickness_mm"))
        q = Resonator(r["series"], int(r["model"]), d, t, float(r["f_Hz"]), T)
        out[q.series, q.model] = q
    return out


def points() -> dict[tuple[str, int], list[Point]]:
    """The trusted points of each resonator, with sound and flow in any proportion."""
    out: dict[tuple[str, int], list[Point]] = {}
    for r in _rows("grazing_flow.csv"):
        if r["trust"] in TRUSTED and r["resistance"] and r["speed_m_s"]:
            p = Point(*(float(r[k]) for k in ("speed_m_s", "level_dB", "resistance")))
            out.setdefault((r["series"], int(r["model"])), []).append(p)
    return out


def by_flow(q: Resonator, p: Point) -> bool:
    """Whether the flow sets the resistance, not the sound."""
    if p.u <= 0.0:
        return False
    rho = cb.density(q.T, P_ATM, cb.species.dry_air())
    amplitude = math.sqrt(2.0) * 20e-6 * 10.0 ** (p.level / 20.0)
    return math.sqrt(amplitude / (rho * p.u**2)) <= MOST_SOUND


def combaero_resistance(q: Resonator, p: Point) -> float:
    """``orifice_impedance_with_flow`` per hole: its R is that of the whole wall."""
    X = cb.species.dry_air()
    c, sigma = cb.speed_of_sound(q.T, X), 0.1
    rho = cb.density(q.T, P_ATM, X)
    Z = cb.orifice_impedance_with_flow(q.f, 0.0, p.u, q.d, q.t, sigma, 0.7, rho, c, DELTA)
    return sigma * Z.real


def no_layer_resistance(q: Resonator, p: Point) -> float:
    """That of a stream without a boundary layer, M / 2."""
    return 0.5 * p.u / cb.speed_of_sound(q.T, cb.species.dry_air())


def scores(series: str, law: Callable[[Resonator, Point], float]) -> list[Score]:
    known, out = resonators(), []
    for key, ps in sorted(points().items()):
        q = known[key]
        use = [p for p in ps if by_flow(q, p)]
        if q.series == series and use:
            out.append(Score(q, len(use), median(law(q, p) / p.R for p in use)))
    return out


def within(s: list[Score], band: float = 0.3) -> int:
    return sum(abs(q.ratio - 1.0) <= band for q in s)


def rms(s: list[Score]) -> float:
    return math.sqrt(sum((q.ratio - 1.0) ** 2 for q in s) / len(s))


def main() -> None:
    print("Resistance of a hole by flow past it, calculated over measured (Hersh & Walker 1979)")
    for series in ("single", "group", "thick"):
        ours, flat = scores(series, combaero_resistance), scores(series, no_layer_resistance)
        print(
            f"\n{series}: d [mm], points, combaero = Eq. 54 (the authors' fit), M/2 (cross-source)"
        )
        for a, b in zip(ours, flat, strict=True):
            print(
                f"  {a.resonator.model:3d} {1e3 * a.resonator.d:5.2f} {a.n:3d} {a.ratio:6.2f} {b.ratio:6.2f}"
            )
        for name, s in (("Eq. 54", ours), ("M/2", flat)):
            mid = median(q.ratio for q in s)
            print(
                f"  {name}: {within(s)} of {len(s)} within 30 %, median {mid:.2f}, rms miss {rms(s):.2f}"
            )


if __name__ == "__main__":
    main()
