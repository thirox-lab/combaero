# The Fanno-Rayleigh forward grid, set by the end temperatures (#1387)

Replaces the flux-gated blend of `FANNO_GRID_1381.md`. The constants and their
scan are in the comment of `kFwdGridHeat` (`src/fanno_mach.cpp`); this record
holds the reasons, the alternatives and the dead ends.

## Problem

#1381 left two grids: a temperature monitor away from the choke and the old
t^3 map near it, blended by sonic proximity. Heated ducts near the choke
stayed on the t^3 map and kept its error: 2.8e-6 Pt0 at 0.9 G* on F1-296, and
choke fluxes up to 7.4e-6 off on ducts heated 2-4x.

The issue put that down to the sonic layer. Splitting the 201 heated ducts by
temperature showed a second cause. P_exit error / Pt0 at 0.9 G*, p95 on
#1381's grid:

| ducts | n | p95 |
|---|---|---|
| stay below 1000 K | 31 | 1.9e-8 |
| start above 1000 K | 76 | 4.0e-7 |
| cross 1000 K | 94 | 3.9e-6 |

cp/R is bridged over 950-1050 K (the C2 re-fit, #549). One cell of a strongly
heated duct can span that window, and RK4 then sees a cp whose higher
derivatives jump inside the step.

## Formulation

One equidistribution monitor in t = (1 - x / L)^(1/3), with four terms: length,
log-temperature change, sonic exit, and a smooth step at each entry of
`cp_breakpoints()`.

- **The exit's exponent is derived.** At a sonic exit w ~ xi + O(xi^1.5), so
  RK4 on cells graded xi = t^p leaves k^(1.5 p - 5) N^(-1.5 p) at the k-th
  cell. Fourth order needs p > 8/3. #1381's record notes that p = 2 scored
  better on heated chokes and called it a peak: at p = 2 the last cells
  dominate at order 3, and the score was a cancellation.
- **No flux gate.** With cells reserved for the exit at every flux, the grid
  does not need to know how close the choke is. This removes
  `kRayleighGridGateLo`, `kRayleighGridGateHi` and `kRayleighGridHeatGate`,
  and with them the blend's tangents and the trade in its heating weight.
- **No friction dependence.** Scaling the exit term with gamma f L / D (by 0.1
  to 100) changed nothing on the heated ducts; a fixed stretch does as well,
  also on F1's 1047 exit chokes. The grid is therefore a function of the two end
  temperatures: one solve per call, cached, and no G, Pt0 or composition
  tangent through the nodes.

## Alternatives

- **The monitor with the exit term but no breakpoint term** (J 0): 1.9e-6 /
  3.2e-6 at 0.9 G* (p95 / max), little better than #1381's 2.5e-6 / 7.1e-6.
  The choke could not be fixed by grading alone.
- **64 steps:** twice the cost of every march.
- **A node pinned to each end of the cp window:** the number of cells on
  either side would have to change with the inputs, a jump in G.

## What it does not do

**The wave of #1391 stays.** Where a cell straddles an end of the cp window,
its error moves with the end's place in the cell: ~1e-12 Pt0 in P_exit(Tt0),
on every grid tried. An early reading of this work, on one Tt0 and seven
temperature ratios, had it gone; over 24 pairs it only changes the ratios that
show it.

**Some chokes are farther from the reference than before,** inside the same
bound. Of F1's 1047 exit chokes, 49 are more than 2x nearer and 16 more than
2x farther (counting errors above 2e-8), the largest of them 1.3e-7. The
median and p95 are unchanged (3.0e-9, 3.3e-8). Throats keep theirs: their G*
is the backward march's.

**Deeply cooled exit chokes lose some** (found in review; fixed in #1395,
whose cause was not the grid but the march's variable, see
`FANNO_ZERO_FLOW_1348.md`). As #1387 left it: Below about
0.1 Tt0 at the exit, on long ducts at low Reynolds number, G* was already off
on #1381's grid and is farther off here: below 0.05 the median goes from
9.1e-4 to 1.2e-3 (22 ducts), and one duct at 0.076 from 1.5e-5 to 1.7e-4. The
temperature changes fastest in the last cells, and the breakpoint term takes
cells from them. Between 0.12 and 0.2 the new grid is nearer (3.6e-6 to
1.2e-7). No value in the constants' scan brings the first group back.

**Heated laminar exit chokes lose a little:** 119 ducts of 10-160 um bore, p95
4.8e-8 to 9.7e-8, max 1.1e-7 to 1.7e-7.

## Tests

`test_fanno_forward_grid_1387.py` replaces `test_fanno_grid_gate_1381.py`.
Each constant was changed on the final source and the tests rerun; the number
is how many of the 65 (with `test_fanno_zero_flow_1348.py`) then fail:

| change | fails | | change | fails |
|---|---|---|---|---|
| H 0 | 7 | | H 8 | 3 |
| E 1 | 6 | | E 16 | 9 |
| J 0 | 12 | | J 4 | 9 |
| c 0.0125 | 13 | | a 64 | 5 |
| d 0.1 | 1 | | nodes' Tt0 slope 0 | 4 |
| | | | nodes' Tt_exit slope 0 | 3 |

Nothing fails a wider c (0.2 scores 3-4x worse at 0.9 G*, inside the bounds).

`test_the_grid_last_step_is_the_converged_gauss_step` pins the count of
Gauss iterations in the last step. On the new grid its old duct no longer
told 1 iteration from 12 (2.4e-13), so it moved to one heated 3.9x (1.1e-9).

`test_low_drive_tangents_carry_the_zero_flow_trajectory` took its composition
differences at steps 1e-4 to 1e-5, where G's round-off at an 18 Pa drive is
the larger part; it failed on F1-441 with a correct tangent (1.1e-7 at steps
1e-2 to 1e-3). It now uses those steps, with the same allowance formula.
