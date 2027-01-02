# Extraction: Hersh & Walker (1979), holes with flow past them (NASA CR-3177)

**Status: IMPLEMENTED (Eq. 54, `grazing_resistance_hersh1979`), FIDELITY, scored by
`validation/acoustics/hersh1979_grazing.py` (#1702).** The data are in
`validation/acoustics/data/hersh1979/`: `grazing_flow.csv` (1,860 points) and
`resonators.csv` (41 resonators). The report is not in git.

## Source, pinned

> Hersh, A. S. and Walker, B. (1979). Effect of grazing flow on the acoustic
> impedance of Helmholtz resonators consisting of single and clustered
> orifices. NASA CR-3177 (NAS3-19745).
> Register: `validation/sources.yaml`, id `NASA-CR-3177`.

## What was measured

Resonators in the wall of a wind tunnel: one hole (0.91 to 7.11 mm, "single"),
a group of 4 to 64 holes of the same open area as one of 7.11 mm ("group"), one
hole of 1.78 mm in walls of 0.5 to 15.9 mm ("thick"). Each was driven by sound of
70 to 145 dB at its resonance, with air at 0 to 80 m/s along the wall and none
through the hole. Resistance and reactance are of the hole's area, over rho c; the
reactance includes the cavity's.

- **The `cd` column is the report's acoustic coefficient,** from two microphones.
  It is not a steady discharge coefficient and must not be scored as one.
- **The boundary layer was measured once:** 7.62 mm at 85.65 m/s. No data vary it.
- **Open area 0.2 to 5 %.** `orifice_impedance_with_flow` is stated for 5 to 30 %.
  The comparison is one hole's resistance, without what holes do to each other.

## How it was read

From the scan's text layer, 190 rows by eye, then every row against the page
images in a second, independent reading; every printed line is accounted for. The
authors' Eqs. 34, 39 and 40 give `cd` times |Z| within 2 % for 14 single holes.

`trust` keeps what was noticed: `sure` 1,796 rows; `misfit` 41, whose columns
disagree with each other although the scan is legible, probably misprints, left as
printed; `blank` 13; `cut` 10, speed printed without decimals. Scored are `sure`
and `cut`. **The scan lacks report pages 62 and 63:** single 14 is missing and
single 15 starts late.

## What it says

Counted are points where the flow sets the resistance and not the sound
(`MOST_SOUND`). Per resonator the median of calculated over measured:

| | within 30 % | median |
|---|---|---|
| M / 2 (combaero before #1702; cross-source), 15 single holes | 3 | 1.34 |
| M / 2, 20 groups | 3 | 1.63 |
| M / 2, 6 thick walls | 3 | 1.34 |
| Eq. 54, the authors' fit (combaero), single | 13 | 1.04 |
| Eq. 54, groups | 18 | 1.16 |
| Eq. 54, thick | 6 | 1.03 |

M / 2 is too high for nearly all, and more so the smaller the hole: a small hole
sits in the slow part of the boundary layer. Eq. 54,
`R / (rho c) = M / (1.87 + 0.17 delta / d)`, has that thickness delta in it. It is a
fit to the single holes, so its score is fidelity, no test of it elsewhere. M / 2 is Rice's
result for a stream without a boundary layer, as the report cites it (p. 25); at
delta = 0 Eq. 54 is 7 % above it.

- **The report means holes shorter than their diameter** (sec. 3.2, conclusion 2). In
  its thick walls calculated over measured falls with t/d: 1.18, 1.14, 1.07, 0.99,
  0.96 and 0.78 at 0.29, 0.57, 1.14, 2.28, 4.57 and 8.92.
- **Where sound sets the resistance too** the formula falls below: calculated over
  measured is 1.07, 0.90, 0.58 and 0.28 in the median for sqrt(p / rho) of 0.2 to 0.3,
  0.3 to 0.5, 0.5 to 1 and over 1 of the flow's speed.
- **delta is the edge of a 1/7-power profile** fitted to the speeds of Fig. 6.
- **Single 13 and 16 miss 30 %** (1.34, 1.38) because the report disagrees with
  itself: by the slopes of its Table I M / R is 2.47 and 1.77, by its tables of points
  2.99 and 2.83. They rest on 10 and 6 points.
- Group 1 is one hole of 7.11 mm, as single 15: 19 groups and a repeat.
