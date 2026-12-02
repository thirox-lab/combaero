# Fanno-Rayleigh choke: bracket then refine, one backward march, one forward grid (#1334)

## Problem

A cooled Fanno-Rayleigh duct can choke inside itself. Friction accelerates
the flow toward M = 1 and cooling decelerates it, so a subsonic flow can pass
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
   #1334 reported.
2. **No root in narrow bands.** On that duct, between Tt_exit 573.16 and
   573.42 K, `zeta_peak` at Brent's returned flux ran from +1e-5 to +6e-5 and
   then from -7e-5 to -2e-6. Brent stopped on a jump, not on a root, and
   dG*/dTt_exit jumped by 3.5 to 8 %.

A first fix (PR #1360) took the throat from its sonic singular point. That
formulation held, but each review found another family of failures in how
the choke mode was chosen and how the duct was gridded (history below). The
owner closed it for a paper design (design v2, #1334), an acceptance harness
written first (#1361), and this kernel change.

## Definition

**G\* is the largest G whose inlet trajectory reaches the exit subsonic**: w > 0
at every x in [0, L), on the kernel's own dw/dx, w = 1/M^2 - 1 + ln M^2. Every
choke mode is a way to compute that supremum, and its tangents are those of
the constraint that binds there. The harness (#1361) measures the definition
directly, by bisection on an LSODA integration at rtol 1e-11, so it does not
depend on which candidate the kernel picks.

## Formulation

On the sonic line w = 0 the march's slope is N(x) = dw/dx(w = 0, Tt(x)), from
the same `rayleigh_dw_dx` the march integrates. Friction makes N negative
(accelerating a sonic flow), cooling positive. A subsonic trajectory reaches
M = 1 smoothly only at a rise of N through zero (a throat x\*, the classical
singular point of generalised one-dimensional flow), at the exit where
N(L) < 0, or at the inlet.

**A. The choke rule** (`choked_flux`): bracket, then refine.
1. **The forward edge.** G_fwd is the largest flux the forward march (C)
   carries subsonically, zeta_min above `kRayleighZetaFloor`: main's choke.
   It is found by Illinois regula falsi, bisecting after any step that did
   not halve the bracket, until the edge lies in an interval
   [edge_lo, edge_hi] no wider than 2h (`kRayleighForwardEdgeTol`). zeta_min
   falls almost as a step through the edge (+1e-3 to -0.25 within 1e-4 in
   log G on the trough), where plain Illinois took 61 marches on the trough,
   against 23 with the safeguard (73a3f498; the whole choke makes 19 forward
   marches there at 7bf54c61, round 4's count).
2. **Candidates inside [edge_lo - h, edge_hi + h] only**, h = 1e-5 in log G. Each
   is solved by Brent where its relation Psi = w_inlet(G) - w_back(0) changes
   sign inside the bracket:
   - the inlet, at G_max, where edge_lo is within 2h of it (a sonic inlet's
     zeta_min is below the floor within ~1e-10 of G_max), and never in a
     widened bracket, where the forward march fails at G_max;
   - the exit, where N(L) < 0 at its root;
   - every rise of N at either end of the bracket, on the part of the bracket
     where it exists. A rise at both ends is paired when it moves less than a
     scan spacing L / 32 between them. A rise at one end only ends or begins
     inside the bracket, where N's bump crosses zero: that end is bisected
     (to 1e-13 in log G) and the rise solved up to it.
3. **The smallest valid root binds**, and its relation gives the exact
   tangents (B).
4. **A forward edge too high.** A valid candidate whose relation is already
   negative at the bracket's lower end shows the inlet trajectory going sonic
   there, below a sonic start's: the forward march has missed a near-sonic dip
   narrower than its grid. The edge is then searched below on both tests
   together and bracketed again. Never triggered on the harness, F1 or the
   sweeps below; kept because nothing else catches a missed dip, and it
   costs nothing where it does not trigger.
5. **No root in any bracket** (h = 1e-5, then 1e-4, 1e-3): G_fwd, with the
   tangents of the candidate whose relation is nearest zero there; the exit
   counts only where N(L) < 0, as in 2. Never reached on the harness, F1 or
   1500 random micro-ducts (round 4).

Why a bracket. #1362 first implemented A as global candidate tracking: every
rise of N followed as a branch x_k(G) from G_max down, walked in steps of at
most 0.1 in log G, with rescans where a branch ended or a throat was rejected.
Three independent review rounds found 1, 2 and 2 confirmed bugs, and round 3
reopened round 2's fix. Every one sat where a sign change of N appears or
vanishes as a parameter moves: a rise leaving through x = L (the trough at
Tt_exit 424.9-425.3 K, L 0.0283 m), a + - pair existing only below G_max
(298.7 K), and F6-17-argon returning G_max (+57 %) over L 0.05899-0.06073 m
and roughness 2.47-2.55e-5. The walk also cost up to 30x main on F6 ducts.
Main never tracks a candidate and was right on all of those inputs within
6e-5. On grid C the forward edge is within 1.0e-6 of the reference on F1
(1.4e-7 on every input that broke tracking), so the candidates are needed
only inside a narrow bracket, where no rise moves far: each test is at one
flux, and nothing is followed. Prototyped first in Python on the kernel's
own marches (#1334, comments 7303023106 and 7306242444).

A fresh review of the bracket build (loose brief: bugs, discontinuities,
inefficiencies) found the rule skipping a rise that exists at one end of the
bracket only. Where the binding throat's bump died inside the bracket, G\*
fell to G_fwd: 2.6e-7 off and sawing by up to 9e-7 per mK on the trough at
Tt_exit 298.863-298.873 K, 5.4e-7 at 298.762-298.770 K (Pt0 120012 Pa), and
5.5e-7 on the blend duct at 625.552-625.557 K, against about 4e-9 elsewhere.
The record's "continuous to 2e-8" there rested on 0.05 K steps. Solved up
to the rise's end, those points are within 4.4e-9 (trough) and 6.2e-8
(blend), and their third differences fall from 9e-7 to 7e-10 of G. The same
review found G_max marched twice per call, validity (`crosses_sonic`)
computed inside every root solve's evaluation and discarded, and a bump of N
inside the first or last scan cell (its end sample the larger) missed by
`rising_zeros`; all three are fixed.

Review round 4 (7bf54c61) found no wrong G\*. Two branches it reasoned out
but could not reach on F1 or on 1500 random micro-ducts are guarded: step
5's contest admitted the exit where N(L) >= 0, which 2 never would; and an
exit seed within 2h of G_max made the seeded edge bracket [lg_exit + h,
hi0 - h] empty, now searched from G_est instead. Its cost finding (the exit
seed solved on throat ducts) is under Evidence and #1364.

Two mistakes of the first bracket build, both caught by
`TestF3Trough::test_hand_over`'s tangent check at Tt_exit 298.7 K (G\* there
was right, its difference in Pt0 at +1e-4 was not): the inlet counted as a
root once a widened bracket reached G_max (G_max returned, +2.1e-4), and a
rise just born at that flux moved 1.2e-3 L across the bracket, past a 1e-3 L
"same rise" test, and was skipped.
- **The rises are found** from 32 samples of N: sign changes, plus N's
  interior maxima between negative samples, refined until N >= 0 (or not). As
  a bump of N shrinks toward vanishing, its positive part narrows below any
  fixed scan while the bump itself stays wide.
- **Validity (design v2 A.5).** A candidate is not a bound if its own backward
  march crosses the sonic line before the inlet (`BackMarch::crosses_sonic`).
  - Marching upstream, w can fall toward zero only where N > 0. So a stretch
    of nodes at w <= 0, with the node on either side, counts as a crossing
    only if N >= 0 somewhere inside it. Elsewhere it is the march overshooting
    a near-sonic dip.
  - The two occur at similar depths. On the blend duct at 624-625.5 K the exit
    candidate's nodes reach -6e-4 inside N's bump: accurately marched in
    (x, 1/M^2 - 1), that trajectory ends on the sonic point at N's fall.
    Gemini's laminar trough's valid throat has nodes down to -1.3e-4 at
    x/L 0.114, where N = -0.21.
  - A bump narrower than the node spacing leaves the negative nodes
    themselves where N < 0. That is why the test reads stretches, not nodes.
- `choked_flux` returns {G, mode, x\*}, and the tangent code uses that x\*.

**B. One backward march** (`back_march`, templated over double, Dual4 and
the composition DualT<1>).
- The exit (b = L) keeps `rayleigh_node_x`, main's march bit for bit.
- A throat (0 < x\* < L) uses a two-ended grid of the same 32 steps:
  s = (1 - cos(pi u)) / 2, x = x\* (1 - (1 - s)^2 exp(-alpha s^2)), fine at the
  inlet and at x\*. Its first stage takes k1 = 0 exactly: N(x\*) = 0, and along
  x\*(p) so is its tangent, which keeps stage 2's 1/sqrt(w) out of the tangent.
- Across the last scan cell before the exit, (L - x\*) < L / 32, a throat's
  nodes fade C1 into the exit's one-ended map, which they equal at x\* = L
  (and k1 = N(x\*) = 0 is then the exit's first stage). A rise leaving the
  duct through x = L hands over to the exit, and without the fade G\* stepped
  by 1e-7 there (the trough at L 0.028227 m, 1.2e-8 at Tt_exit 424.91 K;
  #1362 review round 2).
- **The near-sonic stretch.** Where cooling nearly cancels friction at M = 1,
  N has an interior maximum N_max just below zero, and the zero of dw/dx sits
  at w ~ 1e-6 to 1e-5 there.
  - dw/dx rises steeply with w: on the blend duct at 626 K, from -1.15 at
    w = 0 to +3.9 at w = 1e-4. So the trajectories on either side of the
    binding one part within a fraction of the duct. The reference's w_min
    jumps from 7e-6 to 0 across 2e-11 of G on the trough, and the reference's
    x_s there names where G\* + 0 fails, not the binding candidate.
  - Neither 32 exit steps nor a throat's two-ended ones resolve that stretch.
    On the trough G\* was 2.4e-6 off and dG/dTt_exit had the wrong sign (bug
    4's sawtooth, which the two-ended grid alone did not remove). On the blend
    duct's exit chokes the trapezoid residue reached 1e-2 of a 0.1 K step.
  - The march is split at x_sp: the base map on [0, x_sp], and a two-ended
    segment on [x_sp, b].
    - x_sp lies on the level set N(x_L) = N_max - c lam_L / L just upstream
      of the maximum. Its tangent then needs first derivatives only: by the
      envelope theorem dN_max/dp = N_p(x_m), so
      dx_L/dp = (dN_max/dp - c dlam_L/dp / L - N_p(x_L)) / N_x(x_L).
      The maximum's own tangent would need N's second derivatives, and the
      kernel has no nested duals. As c -> 0 the level-set tangent tends to
      dx_m/dp.
    - c = 1e-5 sits on a plateau. Against LSODA, the trough's sweep reaches a
      worst residue of 2.6e-7, 2.8e-7 and 2.1e-7 of the step at c = 1e-4,
      1e-5 and 1e-6, and 2.0 at c = 1e-2. The blend's exit band reaches
      1.7-1.9e-7 at 1e-3 to 1e-5.
    - It engages by g = -N_max L / lam_L, the share of friction's pull at
      M = 1 that cooling leaves (about k/cv = 1.5 for friction alone): fully
      for g <= 0.05, not at all for g >= 0.5, C1 in log g between. The
      near-sonic ducts measured have g = 0.0015 to 0.14. The 9 of #1361's
      1044 exit chokes with any interior maximum have g >= 1.54. Heated ducts
      are never scanned.
    - The split also fades where it would otherwise appear or vanish, each
      factor C1 and measured in level depths D = c lam_L / L: as N(0) rises
      to the level (x_L reaching the inlet; (N_max - N(0)) / D over [1, 2]),
      as the maximum reaches b ((N_max - N(b)) / D over [0, 1]), and as a
      second maximum ties the largest (their margin over [0, 1]). An end
      fades only while N is monotone from it to the maximum: otherwise a
      minimum lies between, nothing can leave through that end, and a throat
      march's own end (N(x\*) = 0 above N_max) would kill the split on the
      trough. Each factor needs first derivatives only. The maximum is found from every local maximum
      of the 32 samples, the scan's two ends included where N's slope there
      points into the duct, so it moves continuously between samples and out
      through either end.
    - The first version found the maximum among interior samples only, and
      the split switched off while phi(g) was still open. #1362's review
      round 1 measured G jumping by 4.8e-7 across 2e-13 K on the blend duct
      at 706.5 K (maximum at x/L 0.984, g 0.32), the unchoked root by 1.1e-7
      across 3e-11 Pa, and on the trough at Tt0 958.3985 K (maximum at half a
      sample spacing from the inlet) G\* held on the relation's jump for
      5e-6 K with dG/dTt0 of the wrong sign. `TestNearSonicSplitEdges` pins
      the three.

**C. One forward grid** (`build_fwd_grid`, shared by the primal march, the
Dual4 march and the composition march).
- Heated or adiabatic ducts, ducts without friction, and
  r = w_in / (gamma lam_L) >= 64 keep the single graded grid without scanning
  (bit-identical to main).
- Otherwise phi(r) (1 for r <= 2, 0 for r >= 64, C1 in log r between) sets:
  - segment B, [x_sp, L], with x_sp = L - (L - x\*) phi, on lam_L (1 - x_sp / L).
    x\* blends N's rises inside (0, L) from the exit inward, X = x_k w_k +
    X (1 - w_k) from X = L, each weighted by its bump's height H_k:
    w_k = smoothstep(H_k / (1e-2 lam_L / L)) (#1363, below). A full bump ahead
    of the others gives its own x exactly;
  - on [0, x_sp], the backward march's resolution, faded in by phi. Segment A
    blends the single map toward the two-ended one by phi times the throat's
    weight above: the two-ended inlet clustering belongs to a throat, as in
    the backward march, so none without one (the exit march's base map is
    one-ended), and it fades out as x\* -> L. Segment M, two-ended,
    runs from the near-sonic split (itself pulled toward x_sp by phi) to x_sp.
- No split at x\* = 0. A cooled duct near choke with neither a throat nor a
  near-sonic stretch keeps the single grid.
- At phi -> 0 every added segment shrinks to nothing and A tends to the single
  map, so the grid is continuous where the gate opens.
- The gamma scaling is the owner's call (design v2 C). An argon throat
  (r = 1.3 at G\*, 2.18 unscaled) and strongly cooled laminar air throats sit
  at phi = 1. 64 is the suite's own bound: 16 to 64 pass, 4 and 256 move
  #1167's pins. It is the top of the passing range, not a plateau.

**Tangents.** Every grid point moves with the inputs:
- x\* as -N_p / N_x, and each rise's weight in the forward split through
  its bump's height, whose tangent is N_p at the fixed peak (envelope
  theorem);
- the near-sonic split as above;
- each grading through its friction length;
- the gates through dphi.

The marches are differentiated in Dual4, seeded in (G, Pt0, Tt0, Tt_exit),
and in DualT<1> along each composition direction. So the tangents are those of
the discrete method, as exact as `kExit`'s since #1276. No difference is left
in the choked flux or its tangents. (The sub-floor sigma slopes below a 1 Pa
drive are differenced as before, #1317.)

## Alternatives considered

- **Keep `zeta_peak` with a smaller step (`ht = 1e-6`).** That keeps a hidden
  difference and the rootless bands. The owner rejected it (2026-11-29).
- **#1360's mode choice:** candidates looked for at G_max, then at the exit's
  flux, first rise only. Four reads broke it:
  - an onset jump;
  - a wrong mode on a - + - line;
  - throws on + - and frictionless ducts;
  - + - + returning G_max;
  - the backward march overshooting w < 0 on its coarse inlet steps.

  The owner closed #1360 for design v2 (2026-11-30).
- **Validity from the node sign alone.** It rejected the trough's valid
  throat, whose nodes dip to -1.3e-4 where N < 0, and returned G_max there,
  2.4e-4 high. Counting only nodes where N >= 0 then missed the blend duct's
  invalid exit from 625.6 K, whose bump narrowed below the node spacing.
- **Including the throat's start in the stretch.** The start has N = 0 and
  read as a crossing, which rejected valid throats at 624.6-625.3 K.
- **Grid refinement for the near-sonic stretch.** Uniform 64, 128 and 256
  steps left trapezoid residues of 3.9e-3, 1.9e-3 and 3.8e-4 on the blend's
  late band. More steps help, but they do not reach the bound near the
  stretch.
- **A node pinned at the near-throat** (a crude split at N's rise, 12 + 20
  steps). Residues stayed around 5e-3.
- **A desingularised march** in (x, d = 1/M^2 - 1) against a pseudo-time, with
  dx/dtau = -d/(d + delta). It is smooth through sonic and the right
  reference for the capture question. As a fixed-step march it needs the
  tau-length solved per call and lingers near nodes and saddles, and it was
  not pursued.
- **Splitting at the maximum x_m itself** (32-step prototype: trough 3.8e-7,
  blend exit 5.6e-5). Its tangent needs N's second derivatives. The level set
  next to it does as well or better, with first derivatives only.
- **Adaptive refinement** (subdividing where w is small). Every change in the
  refinement pattern is a jump in G\* and in the tangent.

## Evidence

Measured with #1361's harness (LSODA reference at rtol 1e-11; bounds: G\* 2e-6,
tangents 1e-6 + 2 x spread with the spread <= 1e-4, onset jump 1e-6, sweep
residue 1e-6 of the step).

- **Slow tier** (`test_fanno_throat_harness_1334.py`): all pass but the open
  case below (a strict xfail). Main passed 28 of its first 55 and failed 23.
- **F1, 1500 random ducts (seed 1), against main 8e722d82:**

  | mode | ducts | G\*: identical to main | G\* error, median / max (main) |
  |---|---|---|---|
  | exit | 1047 | 1044 | 1.3e-8 / 1.0e-6 (same) |
  | inlet | 347 | 347 | exact |
  | throat | 106 | 0 | 1.0e-8 / 7.5e-8 (8.2e-7 / 1.5e-4) |

  - No F1 duct fails any metric. Main failed 49 of the 106 throats.
  - Three exit chokes move by at most 7e-9: F1-28, F1-744, F1-1138, where
    N(L) >= 0 at G_max hides the exit from main, which reaches them through
    another relation, 5e-9 away. Every other exit root is main's own solve
    (the forward edge's seed), so its bits are main's.
  - 93 of 845 unchoked roots move, by a median of 4.5e-12 and at most 7.9e-6.
    65 get closer to the reference, from 1.1e-5 to 2.8e-6 at best; 28 get
    worse, the worst from 9.8e-7 to 2.5e-6, all on throat-choking ducts.
- **Sweeps in Tt_exit:**
  - worst trapezoid residue of a 0.1 K step on the blend duct (bound 1e-6):
    throat band (618-625.1 K) 3.3e-7; the exit along the near-sonic stretch
    (625.8-629 K) 2.2e-7 (main: 1e-2); exit band (629-631.5 K) 2.6e-7;
  - hotcold's old rootless band: passes;
  - trough: 1.7e-7, G\* within 3.9e-9 (main 7.4e-2 and 3.8e-5).
- **Onsets:** + - + now 0 (9.2e-6 before the forward grid took the backward
  resolution), F6-16 2.6e-9 (1.3e-6).
- **Network Jacobian** (`_jacobian_sweep.py --families hotcold --seeds 0:12`,
  analytic against FD): main has one mismatch, 2.4e-4 in `hch`'s mass-flow row,
  column hch.m_dot, at hotcold:5/v0/s0; the new kernel has none (rerun at
  7bf54c61). Entries left as unresolved: 359 on main, 355 now.
- **Cost** (#1361's `--compare`, with derivatives, against main; one core,
  shared with other work, so about +-0.05x):

  | ducts | choked | unchoked |
  |---|---|---|
  | exit | 1.25x | 1.21x |
  | sonic inlet | 1.32x | 1.29x |
  | throat | 0.82x | 1.83x |

  - Most of the inlet ducts' extra is grid C's march (#1364): e48a7ba5, with
    the same grids, took 1.28x main on the same sonic inlets, timed
    alternately with main. (The 1.16x first recorded here was optimistic.)
  - The choke rule alone (`fanno_rayleigh_choked_mass_flux`, F1 medians):
    exit 6.0 -> 8.9 ms, sonic inlet 0.6 -> 1.9 ms, throat 11.9 -> 24.2 ms
    against main. A throat has no cheap seed, so its edge is searched from
    G_est (F1 throats: median 13 forward marches, max 21), and every cold
    unchoked solve computes the choke first, which is the throat ducts' 1.83x.
  - The exit seed is solved on throat ducts too, whose exit never binds
    (median 8 backward marches). Round 4 measured the choke without it on the
    47 of 106 F1 throats whose exit root lies more than 4e-5 in log G from
    G\*: a median 0.81x the time (down to 0.48x), G\* within 9e-15. Exit
    chokes need the seed, so the fix is a gate on it, not its removal: #1364.
  - Without the seeds, exit chokes cost 1.66x main.
  - Design v2 budgeted 1x choked and 1.25x unchoked: exit and inlet chokes
    and throat ducts' unchoked solves are over it.
- **Falsified** (each mutation rebuilt and run against the harness): see the
  table below.

| mutation | harness result |
|---|---|
| near-sonic split off | red: F3 trough sweep, F5 near-sonic exit sweep |
| near-sonic level c = 1e-2 | red: F3 trough sweep |
| validity stretch reaching the throat's start | red: F5 throat sweep (valid throats rejected) |
| forward two-ended blend off | red: F4 + - + (onset 9.2e-6) |
| forward near-sonic split off | not caught at the bounds: onset jumps on the trough and the blend's near-sonic exits grow from about 1e-8 to 2.2-3.6e-7 (bound 1e-6) |
| validity (A.5) off | not caught: G* identical on the blend's 624.5-625.3 K. With the near-sonic split the exit march no longer yields a shadow root below the throat's flux. Kept as the definition's guard. |
| rise detector without the maxima refinement | not caught: only the open case's band changes |
| a throat's first stage from rhs, not k1 = 0 | not caught (as Gemini measured: no tangent spike) |
| forward gate on w_in / lam_L, without gamma | not caught: the argon throats' onset holds with the two-ended blend |
| the split's maximum from interior samples only (b0b712d0) | red: the three scan-edge tests |
| scan ends refined whatever N's slope there | red: F3 trough, F5 throat band, hotcold |
| no end candidates | red: the three scan-edge tests |
| no fade as the maximum reaches b | red: the exit-edge test (blend, 709.18 K) |
| no monotone guard on the b fade | red: F3 trough (a throat march's own end kills the split) |
| no fade as x_L reaches the inlet | not caught: on the trough at that edge G moves by < 4e-12 either way. Kept so the split point stays continuous |
| no fade where two maxima tie | not caught: no family has two maxima within a level depth |
| no backward fade of a throat's grid into the exit's | red: trough at 424.95 K, the step test |
| forward segment A weighted by phi alone | red: trough at 424.95 K |
| bracket half-width h = 1e-4 | red: the exit-hand-over step test, trough at 298.7 K |
| bracket half-width h = 1e-6 | not caught by the slow tier (F1's worst exit edge sits 1.0e-6 from its root; not run on F1) |
| rises paired within 1e-3 L, not a scan spacing | red: trough at 298.7 K (a rise just born moves 1.2e-3 L across the bracket) |
| a rise at one end of the bracket skipped | red: `test_a_rise_dying_inside_the_bracket` (all three) |
| the inlet a candidate in widened brackets too | not caught once rises are paired: the first bracket always finds the root |
| no step 4 (a forward edge too high) | not caught: never triggered on the harness, F1 or the sweeps |

Ten of the twenty-four are not caught by the harness at its bounds. They are kept
for the reasons given; none of them changes a sampled result by more than its
row states.

## Open

- **N's interior bump vanishing** (design v2's open case). On the blend duct
  the rise binds until its bump vanishes near 625.5 K, then the exit binds.
  - In about 0.7 K around it (625.1-625.8 K), G\* is within 6.2e-8 of the
    reference and continuous (third differences at 1 mK steps 5e-8 of G, the
    hand-over's kink). The same holds on the trough where its rise near
    x/L 0.1 dies (298.86-298.87 K at Pt0 1.2e5, 298.76-298.77 K at
    120012 Pa): within 4.4e-9, and a trapezoid residue up to 1.5e-2 of a
    1 mK step at the vanishing point.
  - But its slope is not resolved to the bound. On the throat side the
    residue reaches 4-7e-6 of the step at 625.1-625.4 K, and 5.7e-4 at the
    switch: at the vanishing point N_x -> 0 at the rise, and dx\*/dp grows
    without bound. On the exit side, where N's maximum has only just gone
    below zero, it is 1e-6 to 6e-6 of a 0.05 K step up to 625.7 K, 5e-7 at
    625.75 K, then 4e-8.
  - `test_blend_where_the_bump_vanishes` pins it as a strict xfail.
- **Fixed by #1363: the forward split point jumped where N's first rise
  vanished** ((c) of design v2). The unchoked root moved by the difference
  between the two grids' discretisations: on the trough, 8 kPa above the
  choking onset, at P 80 kPa and Tt_exit 300.1454 K, G stepped by 2.1e-6 of
  itself (4.5e-7 at P 76 kPa, 298.8821 K). Before the step the rise sped up as
  1 / sqrt(H) while its bump closed, and the slope's trapezoid residue
  reached 0.45 and 0.64 of a 0.02 K step. Splitting at the binding x\*
  instead (the bracket proposal's step 5) would only move the jump to where
  the binding candidate switches.
  - Now each rise weighs into the split by its bump's height (C above). The
    weight's width was scanned from 1e-5 to 1e-1 lam_L / L on both sweeps:
    the residue falls from 0.5 (1e-5, as before) through 6e-2 (1e-4) and
    2e-3 (1e-3) to the march's own floor, 1.5e-7 and 3.3e-6 of the step,
    from 3e-3 up and flat to 1e-1. 1e-2 sits inside that plateau.
  - At 1e-2, F1 keeps every G\* bit for bit and moves 2 of 55 unchoked throat
    roots, by less than 1e-9 of their error; 1e-1 moves 6 G\* in their last
    digits and 12 roots within +-1e-7. Families F2-F7 are unchanged between
    1e-3 and 1e-2.
  - On the trough the faded split is also the more accurate: the split at the
    first bump (H <= 0.15, against N(L) ~ 180) left the unchoked root 2.2e-6 to
    3.5e-6 below the LSODA reference; the faded one is within 5e-8.
  - Onsets where the binding bump is low (the trough at 296-298.87 K, the
    blend duct at 620-625.5 K) stay at or below 3.8e-9 (bound 1e-6). The
    forward split at x\* (0 to 6e-9 at 48 throats, against 4e-5 to 1.5e-4
    without it) matters where the throat is tall; a low bump's trajectory
    hardly dips there.
  - A bump's peak is found by walking up from its rise a scan cell at a time,
    stopping at full weight. Samples spread over [rise, next rise] stepped
    over the trough's narrow first bump and settled on the next rise, whose
    zero weight jumped the split (first build, caught by the sweep).
  - Tests: `test_fanno_split_fade_1363.py`, both points, red on the old split
    (second differences 2.1e-6 and 4.6e-7, residues 0.45 and 0.67).
- **A throat march's RK stages straddle w = 0** (#1365). dw/dx goes as
  N + c sqrt(w) above the sonic line (1/M^2 - 1 ~ sqrt(2 w)) and is clamped at
  M = 1 for w <= 0. Marching back from x\*, the first stages alternate in sign
  around w = 0 with growing amplitude (+4.5e-15, -5.5e-14, ..., -5.2e-10,
  +3.0e-10 on the trough at Pt0 120012 Pa, Tt_exit 298.7 K). Where one of
  them crosses zero as a parameter moves, the relation takes the sqrt corner:
  G\* stays continuous (a ripple of about 2e-12 relative), but its slope
  bends within a fraction of a mK, by up to 6e-4 relative (trapezoid residue
  1.6e-4 of a 0.5 mK step at 298.6985 K, stage 57 crossing). It has been in B
  since b0b712d0, and the reference is smooth there. Measured since (#1365):
  the march is stiff there (RK4's h lambda down to -390 near x\*), and on the
  trough the corners run to the inlet, so a start on the separatrix alone
  would not remove them. F1's throats show no bend (22 of 106 touch w <= 0
  once, near the start). Parked by the owner; a fix needs an L-stable
  integrator.

- **Suspicions from the fresh review, not reproduced:**
  - `find_manifold`'s level walk steps by a sample spacing and can step
    over a narrow dip between two maxima that tie within a level depth
    (1e-5 lam_L / L);
  - the inlet and b-end fades of the near-sonic split apply only while N's
    slope at that end points at the maximum, so a sign flip of that slope
    while N(end) is within a level depth of N_max switches the factor to 1.
  Both need a near-tie of about 1e-5 lam_L / L.

## Invariants

- At x\* = L the throat march is the exit's, and the exit's is main's bit for
  bit wherever the near-sonic split does not engage.
- The forward grid is the single graded grid for heated and adiabatic ducts,
  for r >= 64, and for cooled ducts near choke with neither a throat nor a
  near-sonic stretch.
- The tangents are those of the discrete method: no step and no tolerance.
- Every switch of the grid (a gate, the split's appearance or vanishing)
  happens where its fade is zero, so G is continuous across it.

## Not changed

- **`fanno_rayleigh_march`'s `zeta_peak`** stays as a diagnostic of the forward
  march.
- **`d_ddir`** still serves the sub-floor sigma slopes (#1317).
- **N_x = 0** at a double root of N divides by zero in dx\*/dp. This is the
  open case's limit and was not seen at a sampled point.

## Tests

- `python/tests/test_fanno_throat_harness_1334.py` (slow), the acceptance
  harness of #1361. The families are:
  - F1 sample;
  - F2 multiple crossings;
  - F3 trough;
  - F4 ends of the sonic line;
  - F5 sweeps;
  - F6 laminar and argon throats;
  - F7 #1167, #1210 and #1334's own ducts;
  - the near-sonic split's edges (#1362 review round 1);
  - the trough's hand-overs (#1362 review round 2).
- `python/tests/test_fanno_sonic_throat_1334.py`, #1360's tests:
  - exact throat tangents;
  - the old rootless band;
  - composition;
  - the joins;
  - no jump at the onset;
  - subsonic reachability;
  - the unchoked tangents on the split grid.
- `test_fanno_rayleigh.py::test_an_interior_throat` and
  `test_fanno_rayleigh_tangents_1276.py`'s throat case (bound 1e-8).
