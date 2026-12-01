# Fanno-Rayleigh choke: every candidate, one backward march, one forward grid (#1334)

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

**A. The choke rule** (`choked_flux`).
- Start from the inlet's sonic flux G_max (kInlet).
- **The exit** (kExit) is a candidate where N(L) < 0 at the current bound and
  its relation Psi = w_inlet(G) - w_back(0) is negative there. Its root is
  unique, so it is solved once.
- **Every rise of N** (kThroat) found at the scanned fluxes is a candidate,
  with Psi_k = w_inlet(G) - w_back(0; x_k(G)) on its own branch x_k(G).
  - The branch is followed from the nearest flux at which it is known: a
    step that moves the rise by more than a scan spacing is halved until it
    does not. A continuous branch passes; a jump to another rise does not
    shrink, and reads as the branch's end.
  - It is walked down from the bound in steps of at most 0.1 in log G, halved
    while the rise moves fast, and the first sign change of Psi_k is solved.
    That is the branch's largest root, the one that bounds G\*. A single
    long Brent bracket found a lower root on F6-17-argon's branch (15 %
    low), and its ends could straddle a stretch with no rise at all.
  - A branch can end as G moves, where its rise vanishes or leaves the duct.
    That end is bisected, and the root is taken only if Psi_k changes sign
    before it. Another rise can begin where one ends (F6-17-argon's moves
    upstream from x/L 0.88 to 0.72), so the end's flux is scanned.
  - A rise leaving the duct through x = L hands over to the exit, which is
    then tried just past the branch's end, without the N(L) < 0 check there:
    at that end N(L) is zero within rounding, and the rise flickers in and
    out of the scan. N(L) >= 0 at G_max hid the exit on strongly cooled long
    ducts (#1361's F1-28, F1-744, F1-1138, where N reaches -0.01 lam_L / L
    at the exit).
  - #1362's review round 2 found the trough choking at G_max (+2.4e-2) or
    on another rise's branch (-0.11, -0.26) where a rise leaves through
    x = L (Tt_exit 424.9-425.3 K, L 0.0283 m), and at G_max (+2.1e-4) where
    a + - pair near the inlet exists only below G_max (Tt_exit 298.7 K).
    `TestF3Trough::test_hand_over` pins them.
- **The rises are found** from 32 samples of N: sign changes, plus N's
  interior maxima between negative samples, refined until N >= 0 (or not). As
  a bump of N shrinks toward vanishing, its positive part narrows below any
  fixed scan while the bump itself stays wide.
- **The scanned fluxes** are G_max, every lower bound found, the flux of a
  rejected exit or throat, near which its trajectory came close to sonic,
  and the end of every branch. N depends on
  G through friction, so a rise can exist only below the current bound
  (#1360 review round 2).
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
  - segment B, [x_sp, L], with x_sp = L - (L - x\*) phi and x\* N's first rise
    inside (0, L), on lam_L (1 - x_sp / L);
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
- x\* as -N_p / N_x;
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

- **Slow tier** (`test_fanno_throat_harness_1334.py`): 54 of 55 pass. Main
  passed 28 and failed 23. The one left is the open case below.
- **F1, 1500 random ducts (seed 1), against main 8e722d82:**

  | mode | ducts | G\*: identical to main | G\* error, median / max (main) |
  |---|---|---|---|
  | exit | 1047 | 1044 | 1.3e-8 / 1.0e-6 (same) |
  | inlet | 347 | 347 | exact |
  | throat | 106 | 0 | 1.0e-8 / 7.6e-8 (8.2e-7 / 1.5e-4) |

  - No F1 duct fails any metric. Main failed 49 of the 106 throats.
  - Three exit chokes move by at most 7e-9: F1-28, F1-744, F1-1138, now
    reached through the exit tried at a throat branch's end. Main reached
    them through another relation, 5e-9 away, so its bits cannot be kept.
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
  column hch.m_dot, at hotcold:5/v0/s0; the new kernel has none. Entries
  left as unresolved round-off: 359 on main, 356 now.
- **Cost** (#1361's `--compare`, with derivatives, against main):
  - choked: throat 0.63x, exit 1.04x, sonic inlet 1.16x;
  - unchoked: 1.03x (exit-type ducts) to 1.20x (throat ducts).

  Measured on one idle core; runs under load spread by about 0.05x.
  Design v2 budgeted 1x choked and 1.25x unchoked: the choked exit and sonic
  inlet are over it. The extra comes from the
  candidate scan, which sets the rises at each bound, and from the near-sonic
  scan in cooled backward marches.
- **Falsified** (each mutation rebuilt and run against the harness): see the
  table below.

| mutation | harness result |
|---|---|
| near-sonic split off | red: F3 trough sweep, F5 near-sonic exit sweep |
| near-sonic level c = 1e-2 | red: F3 trough sweep |
| validity stretch reaching the throat's start | red: F5 throat sweep (valid throats rejected) |
| rejected exit's flux not scanned | red: F5 throat sweep; F2 blend-620.5, blend-623, lobe-at-Ge |
| forward two-ended blend off | red: F4 + - + (onset 9.2e-6) |
| forward near-sonic split off | not caught at the bounds: onset jumps on the trough and the blend's near-sonic exits grow from about 1e-8 to 2.2-3.6e-7 (bound 1e-6) |
| validity (A.5) off | not caught: G* identical on the blend's 624.5-625.3 K. With the near-sonic split the exit march no longer yields a shadow root below the throat's flux. Kept as the definition's guard. |
| no rescan below a lowered bound | not caught: no family needs a second pass |
| rise detector without the maxima refinement | not caught: only the open case's band changes |
| branch followed as the first rise, not the nearest | not caught |
| a throat's first stage from rhs, not k1 = 0 | not caught (as Gemini measured: no tangent spike) |
| forward gate on w_in / lam_L, without gamma | not caught: the argon throats' onset holds with the two-ended blend |
| the split's maximum from interior samples only (b0b712d0) | red: the three scan-edge tests |
| scan ends refined whatever N's slope there | red: F3 trough, F5 throat band, hotcold |
| no end candidates | red: the three scan-edge tests |
| no fade as the maximum reaches b | red: the exit-edge test (blend, 709.18 K) |
| no monotone guard on the b fade | red: F3 trough (a throat march's own end kills the split) |
| no fade as x_L reaches the inlet | not caught: on the trough at that edge G moves by < 4e-12 either way. Kept so the split point stays continuous |
| no fade where two maxima tie | not caught: no family has two maxima within a level depth |
| no rescan at a rejected throat's flux | red: trough at Tt_exit 298.7 K |
| throat branches solved in one long bracket (step 10) | red: trough hand-over at 424.95 and 425.0 K, and the step test |
| no rescan at a branch's end | red: F6-17-argon |
| the exit at a branch's end keeps the N(L) < 0 check | red: trough hand-over at 424.95, 425.0 K and L 0.02835 m, and the step test |
| no backward fade of a throat's grid into the exit's | red: trough at 424.95 K, the step test |
| forward segment A weighted by phi alone | red: trough at 424.95 K |
| the branch follower accepts any nearest rise | not caught: the bounded walk keeps every case on its branch. Kept against a jump within one step |

Nine of the twenty-six are not caught by the harness at its bounds. They are kept
for the reasons given; none of them changes a sampled result by more than its
row states.

## Open

- **N's interior bump vanishing** (design v2's open case). On the blend duct
  the rise binds until its bump vanishes near 625.5 K, then the exit binds.
  - In about 0.7 K around it (625.1-625.8 K), G\* is continuous to 2e-8
    (the throat's discretisation against the exit's).
  - But its slope is not resolved to the bound. On the throat side the
    residue reaches 4-7e-6 of the step at 625.1-625.4 K, and 5.7e-4 at the
    switch: at the vanishing point N_x -> 0 at the rise, and dx\*/dp grows
    without bound. On the exit side, where N's maximum has only just gone
    below zero, it is 1e-6 to 6e-6 of a 0.05 K step up to 625.7 K, 5e-7 at
    625.75 K, then 4e-8.
  - `test_blend_where_the_bump_vanishes` pins it as a strict xfail.
- **The forward split point jumps where N's interior bump crosses zero as G
  changes** ((c) of design v2, documented by the owner's call). It was seen
  only on - + - micro-ducts in the laminar-turbulent blend, in a 0.26 Pa band
  of drive, with G continuous to 1.3e-7. A follow-up issue holds it, with the
  bump-height fade psi(h) as the clean fix.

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
