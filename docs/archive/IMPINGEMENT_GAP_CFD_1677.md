# Holes along a narrow impingement gap: a CFD check (#1677)

**Question.** In three of the 42 arrays of NASA CR-3630 Table D.1 the network lets the first rows of a gap one
hole diameter high run backwards. Is that the hole law's doing, and how good is the law there?

**Answer.** The rows do run backwards at those gap pressures, and the law is right for them. Where the holes blow
into the gap it gives too much flow: 14 to 19 % in Cd by the report's own tests. Nothing was changed for it.

![Net flow of a hole against the pressure across it, CFD and two laws](figures/impingement_gap_cfd_curve.png)

*Steady RANS of three rows at seven outlet pressures. The laws use the stream's mass flux at the gap's inlet, up
to 4 % below that ahead of row 3; take ratios from the tables.*

## Setup

- Plate B(5,4,1): d 2.54 mm, pitch 5 d along and 4 d across, gap and plate 1 d. Half a pitch across, three rows.
- Stream 80 m/s (Mach 0.23), plenum 166 kPa and 305 K, air. Steady RANS, k-omega SST.
- Both sides, network and CFD, wrote down what they expected before results were exchanged.

| Control | CFD | Reference |
|---|---|---|
| friction factor of the gap without holes | 0.0215 to 0.0220 | 0.0215 (Haaland) |
| Cd of one hole into still air, inlet chamfer 0.02 d | 0.84 to 0.85 | 0.85 measured |
| the same, sharp edge | 0.74 to 0.76 | |

The report gives no edge radius; the chamfer is an assumption.

## Results

**Where the flow turns:** at a gap pressure 0.010 dynamic heads of the stream below the plenum's. Three grids
give 0.0095 to 0.0103, a second turbulence model 0.012, half the velocity 0.010. The network's first three rows
lie within 0.004 mean jets of the CFD's curve at their own pressures.

![Flow through the plane of the holes' axes](figures/impingement_gap_cfd_plane.png)

*Steady RANS, outlet pressure 0.45 dynamic heads below the plenum's. In row 2 the stream drives a vortex in the
hole: air goes up on one side and back down on the other.*

**Blowing into the gap,** Cd at the same jet to stream mass flux ratio (Gj/Gc):

| Gj/Gc | Measured (Table C.1) | CFD, three rows | Rogers & Hersh (1976) |
|---|---|---|---|
| 0.17 | 0.33 | 0.34 | 0.38 |
| 0.22 | 0.38 | 0.40 | 0.43 |
| 0.47 | 0.57 | 0.62 | 0.65 |

**One open row, as in the report's test,** instead of three:

| Gj/Gc | Measured | CFD, one row | Difference | Flow |
|---|---|---|---|---|
| 0.157 | 0.308 | 0.308 | 0 % | as above |
| 0.167 | 0.319 | 0.314 | -1.6 % | the report's: 153 m/s, plenum 121 kPa |
| 0.208 | 0.368 | 0.359 | -2.5 % | as above |
| 0.438 | 0.546 | 0.527 | -3.6 % | as above; a grid 1.5 times finer moves it by 0.3 % |
| 0.438 | 0.546 | 0.525 | -3.9 % | the report's: 121 m/s, plenum 116 kPa |

- **A single row is 0 to 4 % below the measurement,** whose uncertainty is 3 %.
- **The rows upstream explain the 4 to 9 % above it.** The third of three open rows has a Cd 7, 9 and about 13 % above a single row's, at 0.17, 0.22
  and 0.47 (the last extrapolated from 0.44). So a Cd from a one-row test may be low for rows behind others. This is
  CFD only, on one plate; why the effect is this large is open.
- The hole flow swings with the iterations of the steady solver; the last three rows are averages over 500 to 1500 of them.

Over all crossflow tests of the report the law's Cd is 1.16 times the measured one on B(5,4,1) and 1.19 on
B(5,8,1), both 1 d high, and 1.04 in gaps of 2 and 3 d. At a given pressure the error in flow is about twice
that in Cd. Below a ratio of 0.13 nothing is measured; the law gives about 1.5 times the CFD's flow there.

**Drawing from the gap:** the law is within 5 % of the CFD from 0.06 dynamic heads up, and up to 18 % low closer
to equal pressure. No measurement exists.

**Friction and momentum:** over the pitch of a full jet the friction factor is 0.027 on the target and 0.024 on
the plate, 0.022 ahead of the rows. The momentum factor is 1.025 ahead of the rows and 1.03 to 1.065 behind one;
the network has 1.

## Limits

- One plate, one gap height. With three rows, grid, model and velocity were varied up to 0.08 of a mean jet only;
  with one row, the grid and the flow at the strong jet.
- Steady RANS mixes a strong jet into a crossflow too slowly: the strongest jets are the least certain.
- In the run behind the 0.22 row the total hole flow wanders by about 1 %.

## Why the law stays

The report's own law (Table 4.1) lowers the Cd as its tests ask for, but on the 22 arrays it covers it does not
clearly improve the measured pressures: mean error of P/P0 0.0054 against 0.0066 on B(5,4,1), 0.0082 against
0.0052 on the other plates 1 d high, 0.0036 for both at 2 and 3 d. It can be selected for the plates it covers
(`HoleCd(exit_crossflow="florschuetz_metzger_su_1982")`). A term in the gap's height waits for evidence from
arrays.
