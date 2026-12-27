"""BLIND prediction of the wall effectiveness of Emidio's effusion plates.

Emidio's hot multiperforated plates (PhD, Univ. Pau 1998) at the conditions
tabulated by Arroyo-Callejo (PhD 2016, tel-01434141, tables 7.1 and 7.2):
``conditions.csv``, prepared by the kitoki project, which holds the measured
values and has shown none of them. This file and ``prediction.csv`` are
committed before anyone here opens a measurement. The comparison is ACCURACY,
cross-source (docs/VALIDATION_POLICY.md): no closure of the element comes from
this rig, and nothing is fitted to it, before or after.

    eta = (T_hot - T_wall) / (T_hot - T_cold), T_hot and T_cold the inlets'

at the middle and the end of the perforated length, on both faces. The rig's
infrared camera saw the COLD face: that is the one to score.

THE NETWORK. One EffusionPlateElement per hole row, so that a row has a place;
its panel is one row pitch long. The hot gas runs through one momentum chamber
per row, each fed by the one before, so the coolant that leaves a row dilutes
the gas of the next:

    hot -> ch1 -> ch2 -> ... -> chN -> 1 atm
            ^      ^             ^
           row 1  row 2        row N   <- cold supply, 1 atm + dP

STATED ASSUMPTIONS, none printed for the rig: hot channel 20 d high, cold one
10 d, 30 d of approach (the thesis' own computations); air on both sides, no
radiation; the thesis' conductivity k(T) at each row's mean wall temperature,
through the thickness only; dP from the cold side's total pressure to the hot
side's static. The holes are driven by dP; the printed M is a check.

VARIANTS, each labelled, all committed together. ``default`` is what a user
gets with the element's defaults and is the prediction. ``best_judgement``
says beforehand which one we expect to be nearer, from two other rigs whose
unblown coefficient a duct correlation missed (CR-2648's flat plate, the cold
channel's crossflow in the hole Cd).

    uv run python -m validation.cooling.predictions.emidio1998.predict
"""

from __future__ import annotations

import csv
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import combaero as cb
from combaero.network import (
    EffusionLiner,
    EffusionPlateElement,
    FlowNetwork,
    LosslessConnectionElement,
    MassFlowBoundary,
    MomentumChamberNode,
    NetworkSolver,
    PressureBoundary,
)

HERE = Path(__file__).resolve().parent
P_HOT = 101325.0  # [Pa]
HOT_HEIGHT_OVER_D = 20.0
COLD_HEIGHT_OVER_D = 10.0
APPROACH_OVER_D = 30.0
HOLES_PER_ROW = 20  # the width; every result is per hole
AUGMENTATION_DLR = 1.5  # what the flat plate lacked on DLR's plates (1.4 to 1.6)
AIR = list(cb.species.dry_air_mass())


def conductivity(T: float) -> float:
    """The thesis' representative alloy [W/(m K)]."""
    return 7.9e-6 * T * T + 0.0066 * T + 8.6241


@dataclass(frozen=True)
class Variant:
    name: str
    flat_plate: bool = False  # the hot boundary layer starts 30 d upstream
    film: bool = False  # Baldauf 2002 per row, Sellers' superposition
    duct_fed: bool = False  # cold channel past the holes, McGreehan-Schotsch Cd
    static_drive: bool = False  # dP from the cold side's STATIC pressure
    augmentation: float = 1.0
    unmixed: bool = False  # every row sees the inlet's hot gas
    G_hot_alt: bool = False  # kitoki's inferred G_hot for AT5
    rows_rig: bool = False  # the rig's row count, where given


VARIANTS = (
    Variant("default"),
    Variant("best_judgement", flat_plate=True, duct_fed=True),
    Variant("flat_plate", flat_plate=True),
    Variant("film", film=True),
    Variant("duct_fed", duct_fed=True),
    Variant("duct_fed_static_drive", duct_fed=True, static_drive=True),
    Variant("unmixed_hot_gas", unmixed=True),
    Variant(
        "best_judgement_augmented", flat_plate=True, duct_fed=True, augmentation=AUGMENTATION_DLR
    ),
    Variant("default_G_hot_alt", G_hot_alt=True),
    Variant("best_judgement_G_hot_alt", flat_plate=True, duct_fed=True, G_hot_alt=True),
    Variant("default_rig_rows", rows_rig=True),
    Variant("best_judgement_rig_rows", flat_plate=True, duct_fed=True, rows_rig=True),
)


@dataclass(frozen=True)
class Row:
    """One hole row's result."""

    T_cold_face: float
    T_hot_face: float
    G_hole: float  # [kg/(m^2 s)] on the hole's cross-section
    Cd: float
    h_gas: float
    h_coolant: float
    T_gas: float
    second_law_ok: bool


def _network(
    c: dict[str, float], v: Variant, n: int, k: list[float], P_cold_out: float
) -> FlowNetwork:
    d, pitch = c["d"], c["pitch_p"]
    width = HOLES_PER_ROW * c["pitch_s"]
    A_hot = HOT_HEIGHT_OVER_D * d * width
    m_hot = (c["G_hot_alt"] if v.G_hot_alt else c["G_hot"]) * A_hot
    g = FlowNetwork()
    chambers = [f"ch{i}" for i in range(n)]
    for i, ch in enumerate(chambers):
        feed = f"feed{i}"
        # A wide channel: Dh = 2 H.
        Dh = 2.0 * HOT_HEIGHT_OVER_D * d
        g.add_node(MomentumChamberNode(ch, area=A_hot, Dh=Dh, main_inlet=feed))
        if i == 0 or v.unmixed:
            g.add_node(MassFlowBoundary(f"hot{i}", m_dot=m_hot, Tt=c["T_hot"], Y=AIR))
            g.add_element(LosslessConnectionElement(feed, f"hot{i}", ch))
        else:
            g.add_element(LosslessConnectionElement(feed, chambers[i - 1], ch))
        if i == n - 1 or v.unmixed:
            g.add_node(PressureBoundary(f"out{i}", Pt=P_HOT, Tt=c["T_hot"], Y=AIR))
            g.add_element(LosslessConnectionElement(f"tail{i}", ch, f"out{i}"))
    A_cold = COLD_HEIGHT_OVER_D * d * width
    if v.duct_fed:
        g.add_node(MassFlowBoundary("cold", m_dot=c["G_cold"] * A_cold, Tt=c["T_cold"], Y=AIR))
        g.add_node(PressureBoundary("cold_out", Pt=P_cold_out, Tt=c["T_cold"], Y=AIR))
        EffusionLiner(
            "ln",
            n_segments=n,
            length=n * pitch,
            width=width,
            duct_height=A_cold / width,
            hole_diameter=d,
            wall_thickness=c["thickness"],
            pitch_x=pitch,
            pitch_y=c["pitch_s"],
            angle_deg=c["alpha"],
            entry_K=0.0,  # "cold" is the channel itself, not a reservoir
            gas_augmentation=v.augmentation,
        ).add_to(g, "cold", "cold_out", chambers)
        plates = [g.elements[f"ln__p{i + 1}"] for i in range(n)]
    else:
        g.add_node(PressureBoundary("cold", Pt=P_HOT + c["dP"], Tt=c["T_cold"], Y=AIR))
        plates = []
        for i, ch in enumerate(chambers):
            plate = EffusionPlateElement(
                f"row{i}",
                "cold",
                ch,
                hole_diameter=d,
                wall_thickness=c["thickness"],
                pitch_x=pitch,
                pitch_y=c["pitch_s"],
                panel_length=pitch,
                panel_width=width,
                angle_deg=c["alpha"],
                gas_augmentation=v.augmentation,
            )
            g.add_element(plate)
            plates.append(plate)
    for i, plate in enumerate(plates):
        plate.wall_conductivity = k[i]
        if v.flat_plate:
            plate.gas_baseline = "flat_plate"
            plate.gas_start_length = APPROACH_OVER_D * d + i * pitch
    return g


def _solve(g: FlowNetwork, x0: Any = None) -> dict:
    r = NetworkSolver(g).solve(x0=x0, timeout=300.0)
    # A root the second-law check refuses is kept, and its rows are flagged.
    if not r["__converged__"]:
        raise RuntimeError(r["__message__"])
    return r


def predict(c: dict[str, float], v: Variant) -> list[Row] | None:
    """Every row's result, or None where the rig's row count is not given."""
    n = int(c["rows_rig"]) if v.rows_rig else int(c["rows_cfd"])
    if n == 0:
        return None
    d = c["d"]
    A_hole = HOLES_PER_ROW * math.pi * d * d / 4.0
    ids = [f"ln__p{i + 1}" if v.duct_fed else f"row{i}" for i in range(n)]
    k = [conductivity(0.5 * (c["T_hot"] + c["T_cold"]))] * n
    P_out = P_HOT + c["dP"]
    x0 = None  # each solve starts from the one before
    if v.duct_fed:
        # The outlet pressure that gives the channel's inlet the stated drive.
        # The wall is an output: its conductivity does not move the flow.
        target = P_HOT + c["dP"]
        if v.static_drive:
            rho = cb.density(c["T_cold"], target, cb.species.dry_air())
            target += c["G_cold"] ** 2 / (2.0 * rho)
        for _ in range(40):
            r = _solve(_network(c, v, n, k, P_out), x0)
            x0, miss = r["__x_solution__"], target - r["cold.Pt"]
            if abs(miss) < 0.1:
                break
            P_out += miss
        else:
            raise RuntimeError("no outlet pressure gives the drive")
    for _ in range(12):
        r = _solve(_network(c, v, n, k, P_out), x0)
        x0, diag = r["__x_solution__"], r["__element_diag__"]
        T_wall = [0.5 * (diag[i]["T_wall_hot"] + diag[i]["T_wall_cold"]) for i in ids]
        new = [conductivity(T) for T in T_wall]
        moved = max(abs(a - b) for a, b in zip(new, k, strict=True))
        k = new
        if moved < 1e-4:
            break
    out = []
    for i, eid in enumerate(ids):
        q = diag[eid]
        eta_film = 0.0
        T_cold_face, T_hot_face = q["T_wall_cold"], q["T_wall_hot"]
        if v.film:
            # The film of every row upstream, this one included, on this row.
            T_cold_face, T_hot_face, eta_film = _with_film(c, q, i + 1, T_wall[i])
        out.append(
            Row(
                T_cold_face,
                T_hot_face,
                q["m_dot"] / A_hole,
                q["Cd"],
                q["h_gas"],
                q["h_internal_plate_area"],
                q["T_gas"] - eta_film * (q["T_gas"] - c["T_cold"]),
                bool(r["__success__"]),
            )
        )
    return out


def _with_film(
    c: dict[str, float], q: dict[str, float], rows: int, T_wall: float
) -> tuple[float, float, float]:
    """(cold face, hot face, film effectiveness) of row ``rows`` under the film
    of rows 1..rows. A panel of one row counts its own film alone, so the
    superposed value is taken from the panel averages of n and n - 1 rows."""
    rho_g = cb.density(q["T_gas"], P_HOT, cb.species.dry_air())
    rho_c = cb.density(c["T_cold"], P_HOT, cb.species.dry_air())

    def total(n: int) -> float:
        if n == 0:
            return 0.0
        film = cb.effusion_panel_film_effectiveness(
            n,
            c["pitch_p"] / c["d"],
            c["pitch_s"] / c["d"],
            q["blowing_ratio"],
            rho_c / rho_g,
            c["alpha"],
            0.05,
        )
        return n * film.eta

    eta = total(rows) - total(rows - 1)
    T_aw = q["T_gas"] - eta * (q["T_gas"] - c["T_cold"])
    h_g, h_c = q["h_gas"], q["h_internal_plate_area"]
    R = c["thickness"] / conductivity(T_wall)
    flux = (T_aw - c["T_cold"]) / (1.0 / h_g + R + 1.0 / h_c)
    T_cold_face = c["T_cold"] + flux / h_c
    return T_cold_face, T_cold_face + flux * R, eta


def cases() -> list[tuple[str, dict[str, float]]]:
    with (HERE / "conditions.csv").open() as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    text = ("case", "plate", "condition")
    return [(r["case"], {k: float(x or 0.0) for k, x in r.items() if k not in text}) for r in rows]


def main() -> None:
    with (HERE / "prediction.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "variant",
                "case",
                "rows",
                "length_mm",
                "position",
                "row",
                "eta_cold_face",
                "eta_hot_face",
                "G_hole",
                "Cd",
                "M_from_G_hole",
                "h_gas",
                "h_coolant",
                "T_gas",
                "second_law_ok",
            ]
        )
        for v in VARIANTS:
            for name, c in cases():
                if v.G_hot_alt and c["G_hot_alt"] == c["G_hot"]:
                    continue
                rows = predict(c, v)
                if rows is None or (v.rows_rig and c["rows_rig"] == c["rows_cfd"]):
                    continue
                n, dT = len(rows), c["T_hot"] - c["T_cold"]
                G_hot = c["G_hot_alt"] if v.G_hot_alt else c["G_hot"]
                mid = [rows[(n - 1) // 2], rows[n // 2]]  # the same row twice if n is odd
                for place, at, label in (
                    ("middle", mid, f"{(n + 1) / 2:g}"),
                    ("end", [rows[-1]], f"{n}"),
                ):

                    def mean(field: str, at: list[Row] = at) -> float:
                        return sum(getattr(r, field) for r in at) / len(at)

                    w.writerow(
                        [
                            v.name,
                            name,
                            n,
                            f"{1e3 * n * c['pitch_p']:.1f}",
                            place,
                            label,
                            f"{(c['T_hot'] - mean('T_cold_face')) / dT:.4f}",
                            f"{(c['T_hot'] - mean('T_hot_face')) / dT:.4f}",
                            f"{mean('G_hole'):.2f}",
                            f"{mean('Cd'):.4f}",
                            f"{mean('G_hole') / G_hot:.3f}",
                            f"{mean('h_gas'):.1f}",
                            f"{mean('h_coolant'):.1f}",
                            f"{mean('T_gas'):.1f}",
                            "yes" if at[0].second_law_ok else "no",
                        ]
                    )


if __name__ == "__main__":
    main()
