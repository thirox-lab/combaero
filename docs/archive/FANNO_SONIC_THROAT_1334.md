# Fanno-Rayleigh throat from its sonic singular point (#1334)

## Problem

A cooled Fanno-Rayleigh duct can choke inside itself. Friction accelerates
the flow towards M = 1 and cooling decelerates it, so a subsonic flow can pass
through sonic once and then slow down again. Before this change the choked
flux of such a duct (`ChokeMode::kThroat` in `src/fanno_mach.cpp`) was the flux
at which the forward march's smoothed interior peak of zeta = (1 - M^2)^2,
`zeta_peak`, reached zero. That had two defects:

1. **A hidden difference.** The relation goes as (G* - G)^(2/3), with an
   infinite slope at the root, so it could not be differentiated implicitly.
   dG*/dPt0, dTt0 and dTt_exit, and the composition columns, were central
   differences of the re-solved choked flux with `ht = 1e-4`. On hotcold:10's
   cooled duct G* curves strongly (G'' ~ -0.08 /K), and the step's truncation
   error put 5e-5 into dG/dTt_exit. That was all of the 1.2e-6 Jacobian miss
   that #1334 reported.
2. **No root in narrow bands.** On that duct, between Tt_exit 573.16 and
   573.42 K, `zeta_peak` at Brent's returned flux ran from +1e-5 to +6e-5 and
   then from -7e-5 to -2e-6. Brent stopped on a jump, not on a root, and
   dG*/dTt_exit jumped by 3.5 to 8 %.

## Formulation

On the sonic line w = 0 the march's slope is N(x) = dw/dx(w = 0, Tt(x)), taken
from the same `rayleigh_dw_dx` the march integrates. Friction makes N
negative, which accelerates the flow, and cooling makes it positive. A
subsonic trajectory reaches M = 1 smoothly only where both the numerator of
d(M^2)/dx and 1 - M^2 vanish, so at a throat x* with N(x*) = 0: the
classical singular-point condition of generalized one-dimensional flow. Here it
follows from the march's own equation, dw/dx = -((1 - M^2)/M^4) d(M^2)/dx, in
which d(M^2)/dx carries 1/(1 - M^2); no source data enters. The choked
flux is the G for which the trajectory marched back from (x*, w = 0) meets the
isentropic inlet:

    Psi(G) = w_inlet(G; Pt0, Tt0) - w_back(0; x*(G)) = 0.

- **The backward march** is `back_w_inlet`'s fixed 32-step graded RK4, mapped
  onto [0, x*], with its friction length scaled by x*/L and evaluated at
  Tt(x*).
  - At x* = L, with Tt(x*) = Tt_exit, it is `back_w_inlet` bit for bit, so
    the throat meets the exit choke.
  - At x* = 0 it is empty: w_back = 0, so Psi = 0 at the inlet's sonic flux,
    and the throat meets the inlet choke.
- **x\*** is clipped to [0, L]:
  - 0 where N(0) >= 0, the inlet already decelerating at M = 1;
  - otherwise N's first rise through zero from the inlet: a 16-part scan of
    the whole duct, then Brent to 1e-15;
  - L where N < 0 throughout.
- **Choosing the choke mode.** Every candidate sonic point bounds the flux,
  because a subsonic trajectory must pass each of them. So the duct chokes at
  the smallest candidate's flux:
  - the exit, where N(L) < 0 at the exit relation's flux, and where that
    relation is still negative at the inlet's sonic flux G_max (otherwise
    even G_max passes the exit subsonic, and there is no root: a + - sonic
    line, a frictionless duct);
  - the throat at N's first rise, looked for at the exit's flux Ge where
    there is an exit candidate, and bracketed down from it. N depends on G
    through friction: in the laminar-turbulent blend the rise can be there at
    Ge and gone at G_max;
  - otherwise the sonic inlet, where N(0) >= 0.

  In the usual - + sonic line only one candidate exists, so the three modes
  meet where x* reaches an end. A throat whose flux lies within 1e-12 of the
  inlet's sonic flux, above the bracket's top end, is taken as the sonic
  inlet.
- **The forward march** (the unchoked root and the choke detection) is split
  at x* on a cooled duct with x* < L. It runs over [0, x*] on the forward grid
  mapped onto that segment (friction length scaled by x*/L at Tt(x*)), then
  over [x*, L] on the same grading, so x* is a node.
  - Near the choked flux the trajectory's minimum of w sits at x*. A single
    grid clustered towards L put the march's own sonic flux 4e-5 below to
    1.5e-4 above the backward march's choked flux. Where it was below, the
    unchoked root could not reach the choked flux, and G jumped by the gap
    against the drive at the onset of choking (up to 8.8e-5).
  - At x* = L it is the single grid bit for bit, and as x* -> L the second
    segment shrinks to nothing, so the grid is continuous there.
  - Heated and adiabatic ducts keep the single grid. Heating and friction
    both accelerate a sonic flow, so N < 0 throughout.
  - **The split is gated by sonic proximity.** It uses r = w_in / lam, the
    measure `rayleigh_grid_alpha_fwd` already uses, with lam the friction
    length at Tt_exit. The split point is L - (L - x*) phi(r), with
    phi = 1 for r <= 1, 0 for r >= 64, and a C1 smoothstep in log r between.
    - At a choke r is O(1): w_in ~ gamma lam at an exit choke, less at a
      throat. It measured 3.6e-5 to 0.32 at G* on 48 throats, so near the
      choke the node sits exactly at x*.
    - At low flux r grows as 1/G, and there a moving split node only shifts
      the 32-step march's own error. That error is 9 % of a 1 Pa drive at
      M = 2e-3, on main as well, against a 512-step march. Without the gate
      that made `test_petukhov_laminar_blend_1210`'s needed drive
      non-monotone, and a warm start on #1167's laminar fold (r ~ 7e3) found
      a root 7 % from the cold one. Above r = 64 the grid is the single one
      bit for bit.
    - The bounds were chosen in a window, then tested. 16 and 64 pass every
      Fanno test. An upper bound of 4 moves two of #1167's near-choke pinned
      roots (r 1.1-1.9); 256 moves its interior fold (r = 202). So the upper
      bound is set by the test suite, not by accuracy: nothing shows 64
      more accurate than 16.
    - The lower bound 1 lies above r at G* on 48 throats (at most 0.32) and
      on 80 varied ones (at most 0.51). It is not a bound in general:
      Gemini measured r = 2.18 at G* on a strongly cooled laminar argon throat
      (Pt0 5e4, Tt0 1800, Tt_exit 300, L 0.2, D 0.001, haaland), where the
      split node then sits off x*. There zeta_min at G* stayed positive and
      the onset did not jump. And with r < 1, the forward and backward grids'
      stretching still differ: on one dry-air throat (r = 0.995) the march
      sonics 8.7e-5 in zeta below G*, an onset jump of 8e-8.
- **Tangents.** x* moves as dx*/dp = -N_p / N_x, with N_x = (dN/dTt) dTt/dx at
  fixed dTt/dx. The marches are differentiated in Dual4, seeded in
  (G, Pt0, Tt0, Tt_exit), with x*, the grid and Tt(x*) moving together. This
  covers both the backward march from x* and the split forward grid. That
  makes them exact tangents of the discrete method, the same construction as
  `kExit` (#1276).
  - Composition directions add dx*/dv = -N_v / N_x, and mu's composition and
    temperature partials at Tt(x*) in the friction length (one helper,
    `throat_start_comp`, for both marches).
  - No differences are left in this kernel's throat branch.

## Alternatives considered

- **Keep `zeta_peak`, smaller step (`ht = 1e-6`).** This takes the hotcold row
  to about 2e-10. But it keeps a hidden difference, against CLAUDE.md's
  (f, J) rule, and it leaves the bands with no root. Rejected by the owner
  (2026-11-29, option A).
- **Differentiate `zeta_peak` implicitly.** Its (G* - G)^(2/3) shape gives an
  infinite slope at the root (1 to 36 % errors, the reason for the
  difference in the first place).
- **One relation for all three modes.** The throat relation with x* clipped
  covers the exit and inlet chokes too. `kExit` and `kInlet` keep their own
  relations so that they stay bit-identical. The clipped relation equals them
  at the joins by construction.
- **Ship the onset jump and document it.** The independent review found it,
  and the owner chose to split the forward march in this PR instead
  (2026-11-29).
- **Second segment clustered at x\*** (a mirror of the first). The onset is
  identical either way, because the minimum of w sits on the node at x*. On
  unchoked low-Mach roots, against the 512-step march, the mirror made 63 of
  147 moved roots worse, up to 2.3e-4 (main: 3.4e-5). Clustering towards L,
  as the single grid does, made 36 of 148 worse.
- **An ungated split** (round 1's first fix). It ran the full suite to two
  failures at very low flux, the needed-drive monotonicity and a warm/cold
  root pair on a laminar fold, described above.
- **Candidates tested at G_max** (round 1's min rule). Both round-2 reads
  broke it. The exit solve ran without a root below G_max and threw
  "brent: no sign change" on + - sonic lines and frictionless ducts, where
  main returned G_max. And the throat was looked for at G_max, so a band of
  the blend duct (Tt_exit 620.3-626 K) and Gemini's lobe-at-Ge duct took an
  exit flux 7e-5 and 3.8e-4 above what a subsonic flow carries, with G*
  jumping by 7e-5 at the band's edge.
- **Exit test from N(L) alone.** The first version took the exit choke
  wherever N(L) < 0, without scanning. The review found a rough micro-duct in
  the laminar-turbulent blend whose N goes - + -: its exit-choke flux, 646.62,
  is 1.5e-3 above what any subsonic flow carries. An LSODA integration of the
  same dw/dx at rtol 1e-11 puts the threshold between 645.640 and 645.645;
  this branch now gives 645.6434, and main 645.6422.

## Evidence

Measured on this branch against main b3f63ecc (#1346 included). #1349, merged
since, touches only the equilibrium kernel.

- **Ground truth: a 512-step reference.** Both formulations were rebuilt
  with 512 RK4 steps (RK4's error falls by about 6.5e4) and run on 1500
  random ducts (seed 1). Of these, 51 are throats by the 512-step new
  formulation.
  - The two formulations at 512 steps agree on G* to a median of 4.7e-10, at
    most 3.6e-8, so both converge to the same continuum flux.
  - At the shipped 32 steps, against that reference:

    | | G*: median / max | dG*/dTt_exit: median / max |
    |---|---|---|
    | before | 1.9e-6 / 1.5e-4 | 2.8e-3 / 100 % |
    | after | 3.5e-9 / 4.5e-8 | 3.3e-7 / 1.3e-6 |

    The 100 % comes from 4 ducts the old forward-march test called
    sonic-inlet chokes, with a slope of 0. There the march's node minimum
    stayed positive while its interpolated peak had already crossed zero.
    The split forward grid leaves these throat fluxes unchanged (4 of 52 move
    at rounding level only, at most 2e-14 in a tangent).
- **Tangents** against Richardson differences of the choked flux. Across the
  old rootless band they match to about 1e-9, within the references' own
  spread (bound 1e-8 plus twice the spread). The old throat case of
  `test_fanno_rayleigh_tangents_1276` goes from a 1e-4 bound to 1e-8. The
  independent review found the same on 40 random throats (4 friction models)
  to 1.5e-8 or better, and on composition directions to 1.2e-8 or better.
  - The unchoked root on the split grid matches Richardson differences of the
    solved G in Pt0, Tt0, Tt_exit and composition on 12 throat ducts at three
    drives above the onset, and on #1167's LAST duct at three drives inside
    the gate's fade (to 1e-7 within the differences' spread). dG/dP_target agrees to the differences' noise
    (about 2e-5, from the root's own tolerance).
- **Onset of choking** (48 sampled throats, P_target bisected to the onset):

  | | march's sonic flux vs G* | onset jumps above 1e-8 |
  |---|---|---|
  | single forward grid | -4.3e-5 .. +1.5e-4 | 20 (max 4.3e-5) |
  | split at x* | +4.6e-13 .. +5.6e-9 | 0 |

  At G* the forward march now stays just subsonic, with zeta from 9e-10 to
  2.2e-5.
- **Continuity in Tt_exit.** Integrating the analytic slope reproduces each
  step of G*(Tt_exit):
  - over 0.02 K steps through the old rootless band, to 6.7e-8 (main: 9.6e-3);
  - over 1.4-1.6 K steps from exit choke through throat to sonic inlet, to
    2e-6 (main: 1.7e-4 from a jump where its throat met its inlet test).
  - G* is continuous at both joins (to 1e-13 at exit/throat). Its slope is
    continuous only to the 32-step discretisation: dG/dTt_exit jumps by 2e-6
    relative at the hotcold exit/throat join, dG/dTt0 by 6e-6 on the long
    duct. In the continuum dPsi/dx* vanishes where N = 0, but the grid moving
    with x* leaves a residue. At the inlet join the 1e-12 fallback cuts
    dG/dTt_exit from -1.2e-5 to 0. (The first version of this record claimed
    the slope continuous; the review disproved it.)
- **Bit identity with main** (1500 random ducts, seed 1):
  - all 280 sonic-inlet and 313 exit chokes are identical;
  - 691 of 855 unchoked roots are identical. The other 164 are cooled ducts
    near enough to sonic for the gated split. They move by a median of
    7e-12 and at most 8.6e-6 in this sample (review round 2's seed-11 sample
    had one move of 1.4e-5, towards the reference). Against the 512-step
    march the median error of the moved roots falls from 1.0e-7 to 4.5e-8,
    and the maximum (2.0e-4, a root near an inlet-sonic fold) is the same as
    main's. 31 get worse, by a median of 1e-13 and at most 1.2e-6.
  - Without the gate 194 moved, up to 8.7e-5, and 36 of 148 got worse, up to
    9.2e-5; with the second segment clustered at x* instead, 63 of 147.
  - One pin of `test_fanno_rayleigh_fold_1167` moves: 0.97963 to 0.97964 of
    G*, towards the 512-step march's 0.979646.
- **Single throat.** Over 4000 random ducts (seed 7), all 2910 evaluations
  of the throat relation found exactly one sign change of N along the duct
  (257 samples each). The review's targeted search of rough micro-ducts in
  the laminar-turbulent blend found 5 with two or more sign changes in 74
  tries, so they exist outside random sampling. The min rule covers - + -
  and + -; later rises of N (- + - +) are not candidates.
- **Network level.** Jacobian sweep, hotcold family, seeds 0-11, against
  main: main prints one mismatch, `hotcold:5/v0/s0` column `hch.m_dot`, at
  2.4e-4 against the sweep's own difference estimate of 1.4e-9. The single-
  grid version of this branch removed it and left every other line
  identical.
  - #1334's own `hotcold:10/v1/s0` is no longer a mismatch on main: since
    #1346 the sweep files it as `unresolved` (1.0e-5, against its difference
    estimate of 2.9e-5), so the sweep cannot see this change there.
- **Falsified.** Each mutation was checked against the Fanno-Rayleigh tests:
  - Dropping dx*/dp fails all six tangent cases, the band and the
    composition test (R_G carries dx*/dG).
  - Dropping dx*/dv alone fails the composition test by 1.4e-6.
  - Restoring the forward-march inlet test fails the long duct's join at
    1.7e-4.
  - No split grid fails the onset test on the serghides duct (both exit
    kinds) and the subsonic-reachability test on the serghides and blend
    ducts. The hotcold duct happens not to jump on a single grid.
  - Holding x* fixed in the split forward grid's Dual4 march, or in its
    composition march, fails the split-grid tangent test.
  - Dropping the gate's dphi/dr fails the split-grid tangent test's two
    cases inside the fade.
  - Removing the gate fails `test_petukhov_laminar_blend_1210`'s monotone
    drive and a warm/cold case of `test_fanno_rayleigh_fold_1167`; its bounds
    are tested from both sides as listed above.
  - Restoring the exit shortcut in `throat_x` (L wherever N(L) < 0) fails the
    blend duct's reachability. Dropping the min rule (the exit choke
    whenever valid) fails it too.
  - Restoring the forward-march exit test changed nothing on random ducts,
    including 402 points within 0.05 K of each duct's exit/throat boundary.
    It does on the blend duct, so the earlier claim that it "changes
    nothing" holds only for a sonic line that rises once.
  - On main the new file fails 9 of the first 10 cases. The composition test
    passes there, because main's differenced tangent was within 5e-9 on that
    duct.

- **The choke-mode reproducers of both round-2 reads**, against LSODA at
  rtol 1e-11 on the kernel's dw/dx:
  - the 2.2 mm - + - duct (main throws) gives 31.540471 (LSODA 31.540471);
  - the lobe-at-Ge duct gives 157.697194 (LSODA 157.697198; main 157.757);
  - the blend duct at 620.5 K gives 644.005447 (LSODA 644.005453).
  - The + - and frictionless ducts give G_max, as main does.
  - G* is continuous across the blend's 620.2937 K edge.
- **Cost** (mean of 10 calls with derivatives, loaded machine):

  | duct | main | this change |
  |---|---|---|
  | hotcold throat choke | 102-105 ms | 88-89 ms |
  | long throat choke | 81 ms | 51-52 ms |
  | hotcold exit choke | 20 ms | 20-21 ms |
  | hotcold unchoked near onset | 43-45 ms | 68-69 ms |
  | hotcold unchoked, mid drive | 30 ms | 48-49 ms |

  The unchoked cost is the split: twice the steps, and a scan for x* (16
  slopes and Brent to 1e-15) in every march. The scan is skipped where the
  gate is off.

## Open

- **The split point jumps where N's interior bump crosses zero as G
  changes** (review round 2). x* then jumps between inside and L, and with
  the gate at phi = 1 the split point jumps too. On the blend duct at
  Tt_exit 631.23028 K, P_target 311319.10 Pa (static exit), E(G) jumps by
  0.26 Pa at the root. G stays continuous to 1.3e-7, but dG/dTt_exit reads
  -0.4645 against differences of -1.2788 within a ~1e-4 K window. Main has a
  smooth root there. Seen only on - + - micro-ducts in the laminar-turbulent
  blend; the owner decides after Gemini's design follow-up.

## Invariants

- The throat relation reduces to `kExit` at x* = L and to `kInlet` at x* = 0.
- The forward grid reduces to the single graded grid at x* = L and for
  r >= 64.
- The tangents are those of the discrete method, so they are as exact as
  `kExit`'s: no step and no tolerance.

## Not changed

- **`fanno_rayleigh_march`'s `zeta_peak`** stays as a diagnostic of the
  forward march (now on the split grid).
- **`d_ddir`** still serves the sub-floor sigma slopes (#1317).
- **N_x = 0** at a double root of N (an exact tangency of the sonic line)
  would divide by zero in dx*/dp. It needs an exact tangency, and none was
  seen.

## Tests

- `python/tests/test_fanno_sonic_throat_1334.py`: exact throat tangents,
  the old rootless band, composition, the joins, no jump at the onset,
  subsonic reachability of the choked flux, and the unchoked tangents on the
  split grid.
- `test_fanno_rayleigh.py::test_an_interior_throat`: the forward march now
  brackets the flux, instead of pinning `zeta_peak` = 0.
- `test_fanno_rayleigh_tangents_1276.py`: the throat case goes to 1e-8.
