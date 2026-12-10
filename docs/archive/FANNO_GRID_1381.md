# The forward march's grid away from the choke (#1381, #1357)

> Superseded by `FANNO_FORWARD_GRID_1387.md`: one grid without the flux gate.

## Problem

The Fanno-Rayleigh forward march integrates w (or, since #1348, v = w -
w0) by RK4 on 32 steps of x_k = L (1 - t^3 exp(-alpha s^3)), t = 1 - k / N.
The t^3 map crowds nodes at the exit, and alpha adds a sonic-layer stretch
near choke. Away from choke that grading has no purpose, and it leaves the
inlet cells coarse: the first is 9 % of L.
- **#1381:** with the zero-flow offset gone (#1348), a G-dependent
  truncation was left on strongly cooled ducts, about 1e-7 Pt0 at 0.3-0.5 G*
  (F1-766, F1-1443).
- **#1357:** on strongly heated, long, low-Mach ducts the march was less
  accurate than the old theta march. The worst duct was 0.141 Pa off on an
  8.54 Pa drive.
- **Measured on #1361's F1 sample:** the largest mid-flux error is a
  heated duct, F1-296 (953 -> 1718 K, 1.8x): 1.3e-6 Pt0 at 0.7 G*, 2.8e-6 at
  0.9 G*.

## What the scans showed

- A uniform grid everywhere fixes mid flux: every strongly cooled duct
  <= 7e-9, F1-296 1.9e-8. But it loses the heated exit chokes' G*, whose
  onset is the forward march's own sonic exit (#1374): p95 1.1e-7 -> 3.5e-6.
- **Exponents p 1.5, 2 and 64 steps** trade between the two ends.
  - p 2 improves the heated exit chokes (p95 3.2e-8) but is a peak (1.5 and
    3 are worse), not a plateau.
  - 64 steps fixes both ends but doubles the cost of every march.
- **Gating by r = w_in / (gamma lam_L)** (the existing tau and alpha gates'
  proximity) fails for heated ducts: their r at G* reaches 26.6, overlapping
  other ducts' r at 0.5 G*. Friction's pull is only part of what drives a
  heated duct to M = 1.
- **A uniform away-grid is wrong for strongly cooled ducts.** #1373's duct,
  cooled 1500 -> 30 K, has a temperature scale Tt / |dTt/dx| of 0.02 L at
  its cold exit. With 32 uniform cells, its 2 Pa root moved to 5.7e-4 off
  LSODA; the t^3 grid had resolved that exit by accident.

## Formulation

The forward grid blends two grids:

    x_k = g xg_k + (1 - g) L u_k

- **xg_k:** the t^3 grid, unchanged (`rayleigh_node_x`).
- **u_k:** equidistributes the monitor 1/L + B |d ln Tt / dx|. With y = ln(Tt(u) / Tt0):

      M(u) = u + B (sqrt(y^2 + d^2) - d),  M(u_k) = (k / N) M(1)

  A cell spans at most 1/N of the duct and about 1/N of its log-temperature
  range, so nodes gather at a cooled duct's cold exit and a heated duct's
  cold inlet. d smooths |y| through the adiabatic duct.
- **g:** 1 near the onset, 0 away from it, a smootherstep in log r_h between Lo and Hi:

      r_h = w_in / Lambda,  Lambda = gamma lam_L + (gamma + 1)^2 / 2 ln+(Tt_exit / Tt0)

  Lambda integrates dw/dx on the sonic line (M = 1) over the duct.
  - Friction contributes gamma lam_L, the Fanno limit.
  - Rayleigh heating contributes its own term. For an ideal gas the bracket
    a_T + (R/a - a_T/gamma) reduces to R (gamma + 1) / (2 a), and T* = 2 Tt /
    (gamma + 1) at M = 1.
  - At an exit choke, w_in ~ Lambda.
  - Cooling is not counted: it pulls away from M = 1, and counting it made
    Lambda negative on throats.
  - ln+ is ln times smootherstep(ln / 0.01), which is exactly 0 on a cooled
    duct.

  Over #1361's F1 sample, r_h is at most 1.94 at G* (heated exits
  1.03-1.94, cooled exits <= 1.07, throats <= 0.27), and at least 2.57 at
  0.5 G*.

Near the onset g = 1, and every exit choke and throat keeps main's grid bit
for bit.

**Tangents.** g carries its dual through w_in, lam_L, gamma and Tt_exit /
Tt0. u_k carries d u_k / d ln(Tt_exit / Tt0), by implicit differentiation of
M(u_k) = (k / N) M(1). Each node's tangent is that of the blend.

**Cost.** One Newton solve per node and temperature ratio, cached per
thread: a call's marches share it. No extra marches.

## Alternatives

- **64 steps:** results in the table below; it doubles the cost of every
  march (#1379).
- **A gated exponent p(r) of the t^p map:** that was the first prototype. It
  fixed F1's mid flux but not #1373, because uniform is not the right
  away-grid.
- **Exponent 2 at the onset:** improves heated exit chokes 3x, but it is a
  peak in the scan (p 1.5 and 3 are worse). It is left as an observation on
  #1381.

## Evidence

### Scans

Metrics:
- (a) the worst |P_exit - LSODA| / Pt0 over 0.1-0.7 G* on eight F1 ducts (three heated or mild, five strongly cooled);
- (b) F1's 845 unchoked roots, p95 against LSODA;
- (c) #1361's harness G* on F1 exit chokes and throats;
- (d) #1373's roots.

| grid | (a) | (b) | (c) | (d) |
|---|---|---|---|---|
| main's t^3 (this PR's base) | 1.3e-6 | 1.9e-7 | heated exits p95 1.1e-7, max 1.5e-6 | 1e-4, 5.5e-5 |
| uniform everywhere | 1.9e-8 | 5.1e-8 | heated exits p95 3.5e-6 | - |
| exponent 2 everywhere | 3.4e-8 | 1.1e-7 | heated exits p95 3.2e-8, max 1.8e-7 | - |
| 64 steps, t^3 | 1.7e-8 | 4.6e-8 | heated p95 1.1e-8, throats 4.2e-9 | - |
| gate + uniform away | 1.85e-8 | 5.3e-8 | unchanged | 2 Pa root 5.7e-4 off |
| gate + monitor, B 0.25 / 0.5 / 1 / 2 / 3 / 4 / 8 (final source) | 1.4 / 1.1 / 1.3 / 1.2 / 1.5 / 1.8 / 1.6e-8 | 4.8-5.5e-8 | unchanged | 2 Pa root 0.84-1.02e-4 off in G at every B (uniform: 5.7e-4) |
| (Lo, Hi) (2, 4) / (2.5, 5) / (2.5, 8) / (2.5, 16), B 2 | 1.5e-8 x3 / 7.7e-8 (F1-296 at 0.7 G*) | 4.8-5.5e-8 / 7.2e-8 | unchanged | - |
| Lo 1, B 2 | 1.2e-8 | - | heated exits p95 6.2e-7, max 1.2e-6 | - |
| Lambda without the heating term | 1.2e-8 | - | heated exits p95 4.2e-6, max 6.0e-6 | - |
| d 1e-3 / 1e-2 / 0.1, B 2 | 1.2e-8 / 1.5e-8 / 3.5e-8 | 4.8 / 4.9 / 6.7e-8 | unchanged | - |

Shipped: B 2, (Lo, Hi) (2.5, 5), d 1e-3. Every F1 exit choke and throat is
main's grid bit for bit (F1 heats up to 1.8x; its onsets' r_h <= 1.94).

**Beyond F1's heating** (review round 1). On #1357's sample, 2.6-4x heated exit
onsets reach r_h 3.44, inside the blend. The 201 ducts heated more than 1.2x
(all exit chokes) were checked against LSODA, with G* and P_exit at 0.1-0.9 of
LSODA's G*. The heating term's weight c (gamma + 1)^2 / 2 trades the near-choke
gain against the G* of those chokes:

| c | P_exit p95 at 0.7 / 0.8 / 0.9 G* (t^3 grid: 2.3e-6 / 3.6e-6 / 6.4e-6) | exit-choke G* against LSODA (t^3: median 4.1e-8, max 1.24e-5, 24 above 2e-6) |
|---|---|---|
| 1 (shipped) | 8.0e-8 / 3.5e-7 / 2.5e-6 | median 4.1e-8, max 7.4e-6, 26 above 2e-6; 24 farther than t^3 |
| 1.5 | 9.5e-8 / 1.5e-6 / 5.1e-6 | max 1.24e-5, 23 above; 1 farther |
| 2 | 2.7e-7 / 2.8e-6 / 6.4e-6 | none farther |
| 3 | 2.1e-6 / 3.6e-6 / 6.4e-6 | none farther |

- At every c, the 0.1-0.5 G* rows are unchanged: p95 1.6e-9 .. 3.6e-8, against 3.8e-8 .. 9.9e-7 on t^3.
- A few points stay more than 2x worse than t^3. At c 1: 1 at 0.3 G*, 3 at 0.6 and 1 at 0.7, all at most 1.6e-7 Pt0, on 2-4x heated ducts. Near the choke at c 1: 4 at 0.8 and 5 at 0.9 G*.
- c 1 keeps the near-choke gain. The exit-choke G* change is a trade: its median stays the same, its maximum improves.

**Heat gate** (`kRayleighGridHeatGate`, 0.01), scanned 1e-5 .. 0.1:
- Duct: adiabatic, 1 MPa, 800 K, L/D 100. Swept through Tt_exit = Tt0 at r_h 2.7 (in the blend) and 12.6.
- The trapezoid residue of G against its slope is the same at every value, at most 6.5e-8 of a step. The grid tests pass.
- At 1, F1-298's heated exit choke fails. Nothing pins the lower side.

**d's lower side** is not pinned either. `test_low_drive_tangents_carry_the_zero_flow_trajectory[F1-441]` failing at d 1e-6 is not d:
- At that duct's 1e-4 Pt0 drive, G(Tt0) carries a smooth wave of about 5e-9 of G, with a period of about 2e-3 Tt0. Its source is not isolated.
- It is not round-off. The second differences and local fits sit at ~3e-11 of G on both builds.
- Main has the same kind of wave on F1-441's geometry at Tt_exit/Tt0 0.2 (4.7e-9) and 0.7 (9.3e-10). This grid moves it to 0.378, F1-441's own ratio (2.8e-9), and leaves 3e-11 / 5e-11 at 0.2 / 0.7.
- The test's Richardson steps (1e-4 .. 1e-5 Tt0) see its curvature, so the test reads 0.54 and 0.67 of its allowance, against 0.10 and 0.21 on main.
- The analytic dG/dTt0 is the exact derivative of the wavy G: a fit over +-1e-4 matches it to 5e-7.

### #1357's map

400 random ducts (Tt ratio 0.3-4, Pt0 1-30 bar, L/D 10-1000, D 1-100 mm,
haaland, dry air, seed 1357), at G / G_max = 0.001, 0.01, 0.1, 0.3, below
0.95 G*: 1540 points. Error is |P_exit - LSODA| / drive, median / p95 / max.

| | main (9baaa15c) | #1382 | this PR |
|---|---|---|---|
| points above 0.1 % of the drive | 228 | 0 | 0 |
| heated > 1.2x at 0.1 G_max | 1.3e-6 / 2.8e-4 / 8.9e-4 | 3.6e-8 / 1.2e-5 / 4.4e-5 | 4.1e-9 / 5.1e-7 / 1.5e-6 |
| heated at 0.3 G_max | 3.8e-7 / 5.7e-5 / 1.2e-4 | 6.0e-8 / 1.5e-5 / 4.9e-5 | 8.7e-9 / 6.1e-7 / 1.0e-5 |
| cooled < 0.8x at 0.1 G_max | 3.3e-7 / 3.7e-5 / 1.3e-3 | 1.9e-8 / 2.6e-6 / 7.0e-5 | 1.4e-8 / 6.0e-7 / 7.6e-6 |
| cooled at 0.3 G_max | 1.8e-8 / 5.6e-6 / 1.1e-4 | 2.7e-9 / 3.5e-6 / 1.0e-4 | 1.6e-9 / 4.3e-7 / 7.5e-6 |
| largest absolute error | 63.2 Pa | 15.8 Pa | 12.2 Pa (M-367, 0.915 G*, 4.3e-6 Pt0) |

- **Correction (review round 1).** This row first read 0.41 / 0.18 / 0.0042 Pa. The summary sorted its worst points by error over max(drive, 1e-30), so the 18 points with drive <= 0 sorted first.
- **#1357's own worst duct** (Pt0 11.9 bar, 405 -> 1306 K, L 8.98 m, D 30.1 mm, G 2.39): +0.1415 Pa on an 8.54 Pa drive on main; 0.0000 on #1382 and on this PR. It was #1348's zero-flow offset.
- **The heated tail** is below main's median at every flux. Its worst point is 4.6e-5 of its drive, at 0.001 G_max, where the drive is smallest and the reference's own error is not separated.
- **The cooled tail** at 0.001 and 0.01 G_max reaches 6.3e-4 and 1.9e-4 of its drive, the same as on #1382. Whether that is LSODA's error or the march's was not settled.

### Tangent check

monitor_grid's du_k / d ln(Tt_exit / Tt0) was checked against central
differences of the equidistribution solve itself (brentq at theta +- 1e-5):
3.5e-6 or better over Tt ratios 0.02-4 and nodes k = 1-31. The term moves G
only at truncation level (~1e-8 relative), below what a Richardson
difference of G resolves, so no G-level test binds it (dropping it passes).
The blend weight's tangent is bound: dropping it fails both in-blend tangent
cases.

## Tests

- `test_fanno_grid_gate_1381.py`:
  - mid-flux exit pressure against LSODA on F1-766, F1-1443 and F1-296 at
    0.3, 0.5 and 0.7 G*, bound 2e-8 Pt0. It fails at Hi 16 (F1-296 at 0.7
    G*, 7.7e-8).
  - two heated exit chokes' G* (F1-1430, F1-298) against LSODA's, bound
    1e-7 relative (2.6e-8 and 1.1e-8 now). It fails without Lambda's heating
    term (5.6e-6, 4.2e-6) and at Lo 1 (1.1e-6, 5.2e-7).
  - tangents (dG/dP, dG/dPt0, dG/dTt0, dG/dTt_exit) inside the blend,
    against Richardson. They fail without g's tangent.
- `test_fanno_zero_flow_1348.py`'s #1373 roots, restated against the
  march's accuracy (LSODA's exit pressure at the root within 1e-8 Pt0 of
  the drive). #1382 had bounded G at 2e-4 relative, twice its measured
  error rather than a derived bound. The 2 Pa root's G is bounded at 3e-4,
  between the B plateau (<= 1.02e-4) and B = 0 (5.7e-4); the 10 Pa root's
  at 1e-3, as it moves up to 2.8e-4 inside the plateau.
- d's edge (0.1) fails `test_low_drive_tangents_carry_the_zero_flow_trajectory[F1-441]`.
- u_k's tangent binds no test (see Tangent check).
