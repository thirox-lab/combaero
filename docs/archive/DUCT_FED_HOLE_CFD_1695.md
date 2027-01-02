# A hole fed from a moving duct: a CFD check (#1695)

**Question.** Air often reaches a hole from a duct it flows through. What does that cost the hole, by the
thickness of its wall and by the way it leans, and what of the duct's velocity does the jet keep?

**Answer.**
- **combaero's law holds for thin plates and is a third too high where the wall is as thick as the hole,** by
  this CFD and by measurement. Its crossflow term does not know the wall's thickness.
- **A wall one hole diameter thick takes all of the duct's velocity out of the jet.** The usual rule says it
  keeps all of it, and a thin plate's jet keeps 0.4 to 0.9.
- **A 30 deg hole against the stream passes a half to a third of what it passes with it.** That is a
  prediction; we hold no measurement.

Nothing was changed for it, and no CFD value became a constant.

![Discharge coefficient of holes fed from a moving duct, computed, measured and by combaero's law](figures/duct_fed_hole_cfd.png)

## Setup

- K = (P0 - p_out) / (P0 - p_duct), P0 and p_duct the duct's total and static pressure. Cd = flow /
  (pi d^2/4 x loss-free flux from P0 to p_out).
- Straight hole: d 8.36 mm, square edges, duct 31.75 mm deep at 39.6 m/s and 112 kPa (Kaddah's plate C1).
  Leaning hole: 30 deg, d 10 mm, length 6 d, channel 20 x 60 mm at Mach 0.3 (Gritsch et al. 1998).
- Steady RANS, k-omega SST, ideal gas, one hole between symmetry planes. Both sides wrote down what they
  expected before each step, and measured values were handed over after the runs.

## Straight holes, Cd

| t/d | K | CFD | measured | combaero's law |
|---|---|---|---|---|
| 0.19 | 1.2 | 0.106 | | 0.106 |
| | 1.5 | 0.233 | (0.19 to 0.33, other plates) | 0.205 |
| | 3.0 | 0.441 | 0.452 | 0.405 |
| | 5.6 | 0.531 | 0.563 | 0.506 |
| | 13.8 | 0.600 | 0.593 | 0.583 |
| | still air | 0.610 | 0.635 to 0.700, mean 0.665 | 0.603 |
| 1 | 1.5 | 0.233 | | 0.356 |
| | 3.0 | 0.455 | 0.435 (t/d 1.06) | 0.601 |
| | still air | 0.726 | 0.78 at K 41, still rising | 0.767 |
| 3 | 1.5 | 0.308 | 0.372 to 0.380 (t/d 2.83) | 0.384 |
| | 3.0 | 0.565 | 0.588 to 0.606 (t/d 2.83) | 0.634 |
| | still air | 0.784 | 0.83 to 0.86 (t/d 2.83) | 0.798 |

Measured: Kaddah (1964), Table 11, converted to this Cd; Rohde et al. (1969), NASA TN D-5467, Fig. 10 and, for t/d
2.83, Fig. 7(d) at duct Mach 0.06 to 0.23.

**Corrected 2027-01-02 (#807).** This record said that nothing is measured for t/d 3. Rohde's Fig. 7 has t/d 1.05 to
4.00; it was held and not read for this check. At t/d 3 it is the law that fits where the stream is strong, and the
CFD that is off: at K 1.5 the law is 2 % high and the CFD 18 % low, at K 3 the law 6 % high and the CFD 5 % low.

**The thick wall is measured further than the CFD goes.** The law against Rohde's whole curve, t/d 1.06, one hole of
1.56 mm, duct at Mach 0.14:

| K | 2.2 | 2.9 | 7.0 | 9.6 | 13 | 20 | 29 | 41 |
|---|---|---|---|---|---|---|---|---|
| measured Cd | 0.371 | 0.432 | 0.537 | 0.561 | 0.600 | 0.653 | 0.710 | 0.780 |
| law over measured | +43 % | +41 % | +36 % | +35 % | +29 % | +20 % | +12 % | +2 % |

Up to K 13 his thick wall passes what Kaddah's thin plate does. What a thick hole gains in still air, where the jet
comes back to its wall, the stream takes away.

**What the jet keeps of the duct's velocity** (its momentum along the duct over flow x duct velocity):

| t/d | K 1.5 | K 3.0 | K 5.6 | K 13.8 |
|---|---|---|---|---|
| 0.19 | 0.44 | 0.63 | 0.75 | 0.92 |
| 1 | -0.04 | -0.04 | | |
| 3 | -0.04 | -0.07 | | |

The thin plate's jet angle is within 3.3 deg of Kaddah's.

## The hole that leans 30 deg, Cd

| P0 / p_out | with the stream, CFD | measured (Figs. 4 / 6) | against the stream, CFD |
|---|---|---|---|
| 1.24 | 0.834 | 0.851 / 0.844 | 0.442 |
| 1.11 | 0.825 | 0.806 / 0.781 | 0.274 |

From 1.24 to 1.11 the measured Cd falls by 5 to 7 %, the computed one by 1 %.

## How far to trust it

- **With a stream the CFD is within 6 % of all three rigs up to t/d 1, and at t/d 3 and K 3.** At t/d 3 and K 1.5 it
  is 18 % low (see the correction above): its jet does not come back to the wall as the measured one does. Cases on a grid 1.5 times finer each way (K 5.6 on the
  thin plate, K 3 at t/d 1, both leans at 1.24) move by 0.4 % at most.
- **In still air it reads 8 % below Kaddah's table** and at least 7 % below Rohde. Kaddah's own figure of those points
  lies 0.03 to 0.07 below his table, about on the CFD. So ratios to the still-air Cd are uncertain by that much;
  compare values with a stream directly.
- **The edge is not the one reason.** With an inlet radius of 0.02 d the thin plate gives 0.666 in still air, as in the
  table, but 0.652 at K 13.8, 10 % above it.
- **A second turbulence model** (Spalart-Allmaras; Wilcox k-omega against the stream) moves four cases by 1.0 to
  2.8 %. That is a lower bound of the model's uncertainty. Wilcox's still-air runs were discarded: it made turbulence
  of the smooth inflow, and the jet no longer separated at the edge, though Cd looked right.
- **K 1.5 has one answer:** started from a strong jet and from a weak one the thin plate gives 0.2334. The spread of
  the rigs there (0.19 to 0.33) is not two states of the flow, as far as a steady run can show. In that region Cd
  climbs by 0.07 per 0.1 in K, so the pressure taps matter.
- t/d 1 in still air swings by 1.9 %; the mean is given.

## What may follow

- **#807:** the crossflow term needs the wall's thickness. Rohde's six thicknesses from t/d 0.51 to 4.00
  and Kaddah's thin plates are held. The error is largest near t/d 1 and small from t/d 2.83 on.
- **#813:** jets into a liner through walls of one hole diameter and more bring none of the annulus' velocity.
- **#1124:** the sign of the lean matters more than the wall's thickness. Gritsch, Schulz and Wittig (2001, J. Turbomach.
  123, 781) measured orientation and inclination; not held.
