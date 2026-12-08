# Fanno-Rayleigh choke: bracket then refine, one backward march, a forward march in tau (#1334, #1363)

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

**C. The forward march near the choke: a march in Sundman time** (#1363,
#1367; `tau_march`, shared by the primal, Dual4 and composition marches). It
replaced a split forward grid, which the next paragraph records.
- Only a cooled duct needs it. Heated or adiabatic ducts, ducts without
  friction, and r = w_in / (gamma lam_L) >= 64 keep main's single 32-step
  graded grid, bit for bit. Cooling is what makes N rise and fall inside the
  duct, so it is what puts a throat or a near-sonic stretch anywhere other
  than the exit, and what any fixed grid has to find. Every bug in this
  record sits on a cooled duct.
- The march runs in tau on (u, sigma), u = x / L and sigma = +-sqrt(2 w)
  (+ subsonic): du/dtau = sigma q, dsigma/dtau = q L dw/dx, q = 1 / (sqrt(2)
  (p + kappa)), p = (sigma^4 / 4 + delta^4)^(1/4), over a fixed 128 RK4 steps.
  Away from sonic sigma q = p / (p + kappa), tau's speed in w. Its length T
  solves u(T) = 1 by a secant to |u_N - 1| <= 1e-6, and a last step lands on
  u = 1. So the steps crowd wherever w is small, wherever that is, and no node
  sits at a feature of N: nothing appears or vanishes as an input moves. The
  first version marched w itself, with g = s / (s + kappa); #1372 moved it to
  sigma (below).
  - kappa is the sqrt(w) coefficient of L dw/dx near sonic in closed form from
    the duct's ends (friction and cooling both feed it), times 0.3.
  - The scans (128 steps, kappa, delta 1e-2, the end tolerance, the cap) are
    in the constants' comments in `src/fanno_mach.cpp` and in the evidence
    below.
  - The secant starts from a predicted T, the integral of 1 + kappa / s(w)
    along main's grid: a pure function of the inputs, so the solve stays
    history-free, with 27-46 % fewer RK4 steps.
  - Its tangents include T's own: dE/dp = E_p + E_T T\*_p, through the same
    Dual4 and DualT<1> seeds.
- The weight phi(r) smootherstep(eta / 0.02), eta = ln(Tt0 / Tt_exit) /
  (gamma lam_L), blends w_exit and min w between main's grid (0) and tau's
  (1); phi(r) is 1 for r <= 2, 0 for r >= 64, C1 in log r between. Every F1
  throat choke has phi = 1; 69 of 501 cooled exit chokes blend.
- The minimum of w over the march is over the nodes before the last and the
  finished end. When u_N > 1 the finish steps back, and node N lies past the
  exit: counting it put w_min off by up to 2.8e-5 (1.1e-5 at |w| < 0.05).
- **The search runs on main's grid, and tau only re-solves its answer (the
  polish).** A tau probe costs at least 4x a main one (128 steps against 32,
  and about two marches for T), and 85-100 of a cold cooled solve's ~100
  probes only bracket. So the whole search (warm bracket, choke, first fall)
  runs on main's grid, and the root is re-solved on tau in a bracket of
  +-1e-4 in log G around it, widened 8x up to the warm bracket's 0.05. Main's
  and tau's roots differ by at most 1e-5 on #1361's harness.
  - Where tau's march chokes inside the bracket, its top is cut back to tau's
    subsonic end, as the cold scan cuts it. No fall below a cut top: the duct
    chokes, at tau's own G\*, whose edge search is seeded with main's.
  - A choke of main's with a clear excess at the top of its subsonic range
    (above 0.2 Pt0, `kRayleighChokedMargin`) skips the bracket and only
    re-solves G\* on tau. Main's and tau's excesses there differ in sign only
    below 1.6e-4 Pt0; the scan over the margin is in the evidence below.
  - Where no bracket settles it (never on the harness) the search runs again
    on tau. A duct whose tau weight is 0 at the root is not polished.
  - On #1361's named ducts G is the full tau march's to 1e-13 and its
    tangents to 5e-11.

**The march in sigma** (#1372, after review round 1). The C++ tests caught
three defects of the march in w that #1361's harness and the Python suite
missed:
1. **Stages past w = 0.** dw/dx ~ N + c sqrt(w) has an infinite slope at
   w = 0+, so no continuation in w is C1, and an RK4 stage that stepped past
   w = 0 read a clamp. On #1337's cooled choke edge the exit pressure
   scattered 3.3e-7 about a smooth fit and dE/dG was 2.2e-3 off its analytic
   value. In sigma, M^2(sigma) is analytic through M = 1 (d = 1/M^2 - 1 solves
   d - ln(1 + d) = sigma^2 / 2 with sigma's sign): scatter 4.4e-12, dE/dG to
   9e-8.
2. **The fold peak** (#1167): the polish did not run the cold scan's
   both-positive test (#1206), so it missed a fall between two positive
   excesses. It now runs `first_fall` where tau chokes inside the bracket
   and main's root was unchoked.
3. **The exit-choke ordering** (#1161): the forward march stays subsonic a
   few 1e-9 above the backward march's G\*, so the polish found unchoked
   roots above G\*, and the static choking drive sat 72.7 Pa past the sonic
   drive. A polished root near the onset (zeta_min < 1e-4) with a positive
   excess at G\* is now the choke at G\* (the settle rule). G\* from the
   forward march itself is #1374.

How the march ends:
- du/dtau is odd in sigma, so a trajectory that reaches the sonic line turns
  back in u there, as x(sigma) does. The march is choked where it reaches
  sigma = 0 within its last step at u < 1; T then moves to the root of
  sigma_N(T) = 0 and the finish solves sigma = 0, and the end carries the
  choke indicator w = L dw/dx(sigma = 0) (1 - u_c). At an exit choke it
  tends to 0 from both sides, so zeta_min is continuous through the onset
  (~7e-9 on #1161's cooled static duct). At a throat it is not: near the
  saddle the fixed-step march cannot follow the separatrix and ends on the
  sonic line well before x\*, so zeta_min jumps at tau's own onset
  (1.6e-6 .. 6e-3 over 17 throat ducts, review round 2); a throat's G\* is
  the backward march's. A crossing at a longer T only proposes the choke:
  whether a march crosses near a throat depends on its step.
- The unchoked finish starts from the root of u's quadratic model and runs
  Newton on the model's slope, which stays away from 0 where u nears its
  maximum (the slope at the end did not: a 1307 duct's finish diverged). No
  real root: u turns back before 1, the choked end is taken. Both finishes
  are held within one march step.
- At a throat's saddle (dsigma/dtau ~ 0) u_N(T) can jump: a shorter T ends
  short of u = 1, a longer one overshoots. The T solve stops once its bracket
  is narrower than the end tolerance (|du/dtau| <= 1, so a continuous u_N
  would already have met it) and finishes from the best end.

Also in #1372: `fanno_rayleigh_choked_alternative`'s verdict reads main's
single grid, as the search's Fc does, and the cold scan's subsonic-end
search bisects when its bracket has not halved over two steps (a step-like
zeta took ~40 iterations). The pins of #1206 and #1167 now hold LSODA values:
the issues' digits were main's 32-step grid's, 3.5e-7 .. 4.2e-6 and
1.6e-5 .. 3.3e-5 off. Gemini, briefed without the design, proposed the same
coordinate and found five bugs in the prototype (a branch flip that lost the
end, an early stop at a subsonic throat, the T partial of the choked end, the
inlet choke's continuity, the indicator's evaluation point). A sixth, the
quadratic model's own slope vanishing near u's maximum, was first dismissed
and then threw on F6-17 (u = 1.557); the one-step clamp is its fix.

**The split forward grid it replaced** (`build_fwd_grid`, #1362). It put the
backward march's resolution into the forward march near the choke: a segment
from N's first rise x\* (or later the choke's binding throat) to the exit, a
two-ended segment at the near-sonic split, both faded in by phi. Each
topology event of N stepped G: a bump closing (the trough at P 80 kPa,
Tt_exit 300.1454 K: 2.1e-6 of G), a rise leaving through the inlet (#1367,
NaN tangents), the binding throat switching (P 76 kPa, 298.8725 K). Fading
each event (draft #1366) moved the jump to the next one. The march in tau has
no such events.

**Tangents.** Every grid point moves with the inputs:
- x\* as -N_p / N_x (the backward throat march);
- the near-sonic split as above;
- each grading through its friction length;
- the tau march's length T through T\*_p;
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
  not pursued for the backward march. The forward march took it up after the
  split grid's jumps (#1363, section C), with g = s / (s + kappa) on w and
  the length solved per call; the cost of that solve is why the search runs
  on main's grid and tau only polishes.
- **Fading each of the split grid's events** (draft #1366): a fade by the gap
  between two candidates' roots left a jump of 3.6 of the step where the
  binding throat switched (P 76 kPa, 298.8725 K), and each fixed event moved
  the jump to the next.
- **For the tau march's cost:** fewer steps (no delta plateau below 128); a
  looser end tolerance (near-sonic exits blow up: w_exit -1.77 at 1e-4, and
  even at w_exit >= 1 a 2.5e-7 error at 1e-3); gating tau by the single
  grid's min w (the grids differ by 2e-5 relative even at w_min > 1, which
  would rebuild #1366's band). The polish, which cuts the number of tau
  probes, is what worked.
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
The rows on the forward grid (the two-ended blend, the forward near-sonic
split, the gamma gate, segment A) are history: #1363 replaced that grid with
the tau march.

**The tau march and the polish (#1363).** Same harness and bounds.
- **F1** (1500 ducts): no failures (main 8e722d82: 37). Chokes as above: exit
  1044 of 1047 and sonic inlets bit-identical to that main, throats 1.0e-8 /
  7.5e-8 (median / max). Of 845 unchoked roots 429 move: 399 get closer to the
  reference (median error of those that move 6.5e-9 -> 9.9e-11, the worst,
  F1-372, 2.0e-4 -> 3.0e-9), 30 get worse by at most 1.7e-9. Against the split
  grid (#1362) 10 get worse by more than 1e-8, all at drives below 5 % of Pt0
  (the harness's low-flux notes), the worst F1-1051 from 2.8e-6 to 9.5e-6
  (main 1.1e-5); the full tau march without the polish gives the same.
- **F2-F7:** the split grid's pass/fail, the open case (the blend at 625 K)
  the only failure.
- **The polish against the full tau march** on #1361's named ducts (trough at
  295 and 300 K, hotcold, long, blend; cold and warm): G to 1.3e-13, tangents
  to 1.8e-11.
- **Scans** (in the constants' comments): the choke margin is flat in every
  result from 2e-4 to 0.5 Pt0, and below it the onset jumps grow (F6-17 2.0e-7
  at 1e-4, F6-20 1.06e-6 at 0); the polish bracket changes no result from
  1e-7 to 5e-2 and is cheapest over 1e-6 .. 1e-5, but is held at 1e-4 (Open).
  The march's own constants (review round 1, the march in w; superseded by
  the sigma scans below), on F2-F7, F1 and the fanno, rayleigh and channel
  tests:
  - kappa 1e-3 .. 10: the harness's bounds hold throughout and no choked G
    moves (G\* is the backward march's); the onset jumps set the edges
    (serghides 1.4e-9 at 0.01 against 1e-9; F6-17 1.35e-7 at 1 against
    1e-7). 0.1 is the least of F6-17's jump (3.3e-8 against 7.4e-8 at 0.03
    and 4.9e-8 at 0.3) and of F2-F7's median unchoked error. At 0.03 and 0.3
    a near-onset dG/dP of the trough (-4.9e-8 at P 73480.7 Pa) fails its
    Richardson reference by 1.2x and 1.7x the allowance, but G there scatters
    by 5e-14 about a smooth cubic and a 10 Pa fit agrees with the analytic
    tangent to 5e-6 at every kappa: reference noise, as in #1371.
  - delta 1e-4 and 1e-1: the serghides onset pin fails (1.7e-9, 1.2e-8), and
    1e-4 throws in static_T on #1337's laminar duct.
  - cool gate 1e-3 .. 0.1: every test passes, F2-F7 bit-identical, F1 within
    2.7e-8; 0.5 takes tau off throat ducts (13 tests fail, F6-17's onset
    7.6e-6).
  - T-solve cap: at most 39 secant marches are used (F1 18); a cap of 8
    leaves 6949 solves short and moves no harness result by more than
    1.3e-9. Overshoot 1.05 .. 2: no result moves.
- **Falsified:**

  | mutation | result |
  |---|---|
  | no polish (main's grid's root) | red: F1-372's unchoked root 2.0e-4 off (bound 2e-6) |
  | no T\*_p term in the tangents | red: dG/dTt_exit 6.6e-5 off on the trough at 76 kPa (1.0e-7 with it) |
  | no T\*_p term in the composition march | red: dG along O2 -> N2 1.2e-4 off on the trough at 76 kPa (3.0e-8 with it); every other dG_ddir test passed without it |
  | kappa 0.01 / 1 (march in w) | red: the serghides onset jump 1.4e-9 (bound 1e-9) / F6-17's 1.35e-7 (bound 1e-7) |
  | kappa 0.05 / 3 (sigma) | red: #1337's cooled choke edge dG/dP 2.1e-5 off (bound 1e-5) / #1276's cooled colebrook dG/dTt0 1.55e-8 (bound 1e-8) |
  | 64 steps (sigma) | red: #1161's static choking drive 10.1 Pa below the sonic drive (bound 10 Pa) |
  | choke margin 1e-4 / 1e-5 (march in w) | red: F6-17's onset jump 2.0e-7 (bound 1e-7); and long's 3.2e-8 (1e-8) |
  | choke margin 1e-4 / 0 (sigma) | red: F6-17's onset jump 1.2e-7 / 9.4e-7 (bound 1e-7); at 0 long's 4.4e-8 and F6-20's harness bound |
  | no settle rule (onset check 0 or 1e-8) | red: #1161's static choking drive 42-45 Pa above the sonic drive (bound 0.1 Pa) |
  | no both-positive test in the polish | red: #1167's fold, FluxRises (the CI failure that started #1372's sigma round) |
  | `choked_alternative` on tau's march | red: #1307's InsideTheBand |
  | cool gate 0.5 (sigma) | red: four of #1361's F2/F4 ducts fail their bounds (slow tier) |
  | the T solve's two stops | not caught, by design: results move by at most 2.4e-9; no solve runs to the cap (168 did) |
  | no choked T refinement (review round 2) | red: `test_the_blend_tangents_near_the_onset`, dG/dP 69.5 times its difference allowance at 1e-3 of the drive above the onset (bound 0.25; 0.023 at the head) |
  | the refinement's lower bracket at an accepted T past its crossing (review round 3) | red at kappa 0.3 (the same test, 0.30); not caught at 0.25 (0.054 against 0.019). No root is affected either way |
  | kappa 0.15 / 0.1 (review round 2) | red: `test_the_blend_onset_is_continuous`, the blend duct's onset jump 8.4e-7 / 2.2e-6 (bound 5e-7; 3.1e-7 at 0.2, 1.2e-7 at 0.25) |
  | kappa 0.35 | red: the serghides onset jump 1.03e-9 (bound 1e-9; 9.8e-15 at 0.25, 4.4e-10 at 0.3) |
  | end tolerance 1e-6 (review round 2) | red: `test_the_blend_tangents_near_the_onset`, 0.64 (bound 0.25) |
  | settle threshold 1e-4 (review round 2) | red: `test_the_settle_rule_holds_plus_minus_plus_at_its_onset`, onset jump 2.4e-7 (bound 1e-9; below 1e-14 at the head) |
  | w_min over all N + 1 nodes (the old count) | not caught: F1 bit-identical, F2-F7 two near-onset tangents by 1e-9. Kept: the old value was wrong, by up to 1.1e-5 near sonic |
  | polish bracket 1e-7 .. 5e-2 | not caught, by design: no result moves, only the cost |

- **Cost** (#1361's `--compare` with derivatives, two harness runs sharing two
  cores, about +-0.05x):

  | ducts | choked vs #1362 | unchoked vs #1362 | choked vs 8e722d82 | unchoked vs 8e722d82 |
  |---|---|---|---|---|
  | exit | 1.08x | 1.06x | 1.25x | 1.20x |
  | sonic inlet | 0.88x | 1.04x | 1.07x | 1.19x |
  | throat | 0.70x | 0.78x | 0.54x | 1.35x |

  The full tau march, searching on tau throughout (pre-polish F1 run with the
  T predictor), cost 1.21x / 1.15x on exit ducts, 4.6x / 3.4x on sonic-inlet
  ducts and 3.3x / 3.4x on throat ducts (choked / unchoked, against #1362): a
  tau probe costs at least 4x a single-grid one, and 85-100 of a cold cooled
  solve's ~100 probes only bracket.


**The march in sigma (#1372).** Same harness and bounds, plus the C++ tests.
- **The three defects:** #1337's cooled choke edge, E's scatter about a
  smooth fit 3.3e-7 -> 3.8e-12 and dE/dG against the analytic tangent
  2.2e-3 -> 9.1e-8; #1167's fold and #1161's static choking drive pass.
- **#1363's reproducers:** second differences of G 1.05e-11 and 1.01e-11,
  trapezoid residues 1.3e-7 and 2.8e-6, the binding-throat switch 2.5e-6
  (6.8e-6 in w), the 85 kPa inlet point 5.9e-8. F6-17's onset jump 1.8e-15
  (3.3e-8 in w).
- **F1** (1500 ducts): no failures; every choked G\* as in w (G\* is the
  backward march's). Against main 8e722d82, 429 of 845 unchoked roots move,
  398 closer (F1-372 2.0e-4 -> 1.1e-8); of the 31 worse one by more than
  1e-9 (F1-923, 1.7e-8 at kappa 0.25, 1.0e-8 at 0.3; w: 1.7e-9).
  RK4 on sigma is less accurate than on w where 0.1 < sigma < 2 (the same
  ODE; w is nearly linear in x there): at kappa 0.1, 4 roots ended worse by
  up to 8.8e-8 (F1-923), and marching w inside the same code gave F1-923
  3.5e-9 and F1-495 2.3e-9 again. A larger kappa crowds the steps over that
  band (0.25: 1 root, 1.7e-8; 0.3: 1 root, 1.0e-8). A hybrid state z = sigma sqrt(1 + sigma^2 /
  a^2) does not help: an a small enough to march w there (3e-3) breaks
  #1337's edge again (scatter 2.2e-5), and from a = 0.1 up it is sigma.
- **Review round 2** (an independent reviewer, at kappa 0.1, end tolerance
  1e-6):
  - On the weak-cooling blend (5e5 Pa, 600 K -> 592 K / 597 K, 1 m, 20 mm,
    0 < phi < 1), dG/dP near the onset was 3.7e-2 off: a choked march was
    accepted anywhere within one step of its crossing, but its T tangent
    assumed T at the root of sigma_N(T) = 0. T now moves on to that root.
    The same duct's onset jump was 1.43e-6 (bound 1e-6; w: 1.65e-8): tau
    resolved its near-sonic exit poorly. kappa 0.3 and end tolerance 1e-8
    bring the jump to 5.0e-8 and 7.0e-9 and dG/dP within the difference
    reference (1e-9 at 1e-2 of the drive above the onset).
  - The settle rule's threshold (zeta_min 1e-4) missed plus-minus-plus's
    root above G\* (zeta_min 2.9e-4, onset jump 2.4e-7, as in w). Over
    F1-F7, 425 polished roots fall above G\*, with zeta_min at most 3.0e-4;
    the threshold is now 1e-2 (jump 2.5e-15).
  - Two claims were wrong: zeta_min is continuous through the onset only at
    an exit choke (above), and the 1161 static-drive bound's resolution is
    the polish's root tolerance (1e-13 in log G, up to ~2e-3 Pa at the
    choke), not the T solve's start, which has no history.
- **Review round 3** (at kappa 0.3, end tolerance 1e-8): round 2's
  reproducers meet their bounds, and no root was found wrong (95 tau-choked
  roots over the blend band, Pt0 2e5 .. 1e6, L 0.5 .. 2, all refined to
  sigma_N ~ 1.4e-9).
  - The choked T refinement did nothing when the accepted march had already
    crossed (sigma_N < 0): its lower bracket started at the accepted T, so
    the bracket closed at once (439 of 5137 refinements, all at probes, none
    at a root; sigma_N stayed at up to -5e-2). The lower bracket is now the
    solve's T_lo there. The blend duct's onset moves by 0.073 Pa and its
    dG/dP at 1e-3 of the drive goes from 0.30 to 0.04 of its allowance.
  - None of round 2's constants had a test (its "red" rows were probe
    results): the blend duct and plus-minus-plus now have three in
    `test_fanno_tau_march_1363.py` (the table below).
  - CI's examples smoke job timed out on 3e87cec3: `hylton1983_c3x_vane.py`
    took 219 s on main, 346 s in w (9dcd5cc3), 457 s at 6aea8d96 and more
    than its 600 s limit at 3e87cec3. Locally (two runs sharing the machine)
    w takes 233 s and 3e87cec3 525 s. Without the refinement it took 332 s,
    with the settle threshold at 1e-4 454 s. 39 % of refinements never met
    sigma_N = 0: their march reached u = 1 first, and the refinement bisected
    onto the u = 1 boundary (22-31 marches each, 94 % of all refinement
    marches). Such a march now hands T to u_N(T) = 1 (Newton in T, converged
    in T: converging in u left dG/dP 1.3 times its allowance), and a
    refinement takes 3.9 marches on average instead of 10.7: 430 s. The
    remaining refinement marches all fall inside the settle check's forward
    G\* searches: at a settle threshold of 1e-3 the run takes 369 s with or
    without the refinement (1110 G\* searches at 1e-2, 429 at 1e-3).
  - The kappa comment claimed the blend duct's dG/dP met its reference only
    from 0.3; it meets it from 0.15. kappa is now 0.25 (the owner's choice):
    0.3 sat 2.3x below the serghides onset jump's bound, just past a cliff
    (9.8e-15 at 0.25, 4.4e-10 at 0.3, 1.03e-9 at 0.35), for F1 accuracy
    worth 1e-8 against a bound of 2e-6. At 0.25: the blend onset jump
    1.2e-7 (8.4x below the harness bound), its dG/dP at most 0.023 of the
    allowance, F1 without failures and one root worse than main by more than
    1e-9 (F1-923, 1.7e-8), F2-F7 as at 0.3 (the blend band the only
    failure), ctest 75 of 75, the example 391 s.
- **F2-F7:** the march in w's pass/fail (the blend band the only failure);
  median unchoked error 6.8e-11.
- **The constants in sigma** (on F2-F7 and ctest; kappa also on F1; numbers
  in the constants' comments): 128 steps (64 fails #1161's drive by 0.1 Pa);
  kappa 0.25, at least 8x inside both onset-jump edges (the blend duct
  fails at 0.15, serghides at 0.35; #1337's edge fails at 0.05); the end tolerance 1e-8 (1e-6 leaves the blend
  duct's dG/dP at 0.64 of its allowance, against 0.045); delta flat 1e-5 .. 3e-2 (nothing pins it); the cool
  gate bit-identical 1e-3 .. 0.1 (0.5 fails four harness ducts); the settle
  threshold 1e-2 (1e-4 misses plus-minus-plus, 1e-8 fails #1161); the
  margin and polish bracket as before. The T solve's cap is never reached
  (it was on 168 solves at a saddle before its two stops).
- **Cost** per call against the march in w: F1 1.00-1.08x; F2-F7 1.01-1.11x
  except unchoked solves on throat ducts, 2.48x (near-onset roots: the
  choked T refinement, the 1e-8 end tolerance, tau's G* for the settle
  check). One machine, runs at different times, about +-0.05x.
- **Network Jacobian** (hotcold seeds 0-12): on the march in sigma at
  kappa 0.1, 52 cases and 1748 points, no mismatch.
- **Tests on the head:** ctest 75 of 75; fanno, rayleigh and channel
  selection 1126 passed, 2 xfailed.

## Open

- **A throat's G\* is still the backward march's** (#1374 moved exit chokes
  only; see "Exit chokes from the forward onset" below). The settle rule
  stays for throats: over the harness's onset bisections it fires 453 times,
  in 18 throat ducts and no exit choke, moving roots by 4e-12 .. 7e-8 in
  log G. A throat's forward indicator has no C1 root (it goes as the saddle's
  sqrt or (G\* - G)^(2/3), floors near 1e-10 of G and jumps at the onset), so
  neither its onset's tangent nor one from the backward relation with the
  two roots' offset held fixed is exact (that offset drifts: 2.5e-8 / K on
  F6-0, against a slope of 1e-3 / K).
- **Near-onset roughness under tau.** Within ~1e-3 of the drive above the
  onset on the blend duct, G(P) under tau is rougher than on main's grid
  (Richardson spreads 4e-5 .. 1e-2 against 1e-6), so tangents there are
  checked only to that spread. Part of it is a kink, not noise (review
  round 3): where tau's root march switches from choked to unchoked (592 K,
  3.1e-4 of the drive above the onset) G is continuous to 2.8e-11, but dG/dP
  goes from -4.8e-7 to -9.7e-7 within 1e-3 Pa past the switch, as the
  differences confirm (plausibly F_T T\*_p with u_T = sigma q -> 0). A
  Tt_exit sweep there leaves a trapezoid residue of 1.27e-6 of a 0.01 K
  step (harness bound 1e-6; 1e-9 elsewhere).
  - Mechanism: the blend's `w_exit = phi w_tau + (1 - phi) w_grid` carries
    tau's switch from its unchoked end to its choked indicator while the
    grid's term, and so the blended flow, is still unchoked. At phi = 1 the
    same switch is the onset itself.
  - Over P from 1e-5 to 3e-3 of the drive above the onset (0.59 Pa steps),
    the peak trapezoid residue of dG/dP is, at 592 K / 597 K: main before
    the tau march 7.6e-6 / 1.3e-5, the march in w 1.5e-4 / 1.5e-4, sigma at
    kappa 0.3 1.2e-2 / 1.6e-3, at 0.25 2.3e-4 / 3.1e-3 (medians 1.3e-6 ..
    2.4e-6 in all four).
  - The owner merged #1372 with it documented; #1375 owns it.
    `test_the_blend_has_no_kink_above_its_onset` is its strict xfail
    (bound 3e-5).
  - Re-measured on #1374: kappa's floor moves the corner but does not remove
    it. Full-sweep peaks (592 K / 597 K): floor 0.1 8.9e-3 / 1.9e-3, 0.2
    1.7e-3 / 3.0e-4, 0.3 (shipped) 4.1e-4 / 1.5e-4, at drive fractions
    6.39e-5 / 4.11e-4, where the test's windows now sit. The forward exit
    G\* leaves it alone: the corner is tau's own switch inside the blended
    branch, below the blend's onset.
  - Fixed by #1375, which found that reading wrong for the corners left
    after #1374: see "The blend's corners (#1375)" below. Full-sweep peaks
    now 1.7e-5 / 1.9e-5.
- **The C3X vane example's time.** `hylton1983_c3x_vane.py` takes 377 s
  and 627 s on CI for the same commit (main 169-219 s, the march in w
  346 s); 3e87cec3 timed out at 600 s, and so did e6b9299e in the merge
  queue, in both Examples Smoke and Dependency Floors. Normalised by the
  other examples' time on the same runner (1.3-1.4x main's), it is 2.2-2.4x
  main per run; locally 2.0x, with the same two solver handovers (hybr
  plateau, LM crawl) as main at proportional times, so the cost is per
  evaluation, not a new solver path. The owner chose to raise its limit to
  1200 s (about 2x the slowest run, main's margin at 600 s) rather than move
  the settle threshold to fit the limit. #1374 removes the settle rule's
  forward G\* searches for exit-type ducts: locally 419 s against 0084cfe5's
  453 s. The limit stays at 1200 s until CI shows the new times.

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
- **The tau march's end tolerance steps E** (#1363). The finished end moves
  with T through the steps' spacing, so each change in the secant's iteration
  count steps the exit pressure: by 3.1e-9 of E on the trough at 80 kPa at the
  shipped 1e-6, down to the rounding floor (9.3e-13) at 1e-10. Tighter costs
  tau marches (F2-F7: +14 % at 1e-8, +128 % at 1e-10, where secants stall near
  the floor). No harness bound sees it; a Newton solve to a pressure
  tolerance below 3e-9 of P could.
- **The polish bracket sits above its cost plateau** (1e-4; 1e-6 .. 1e-5 is
  6-24 % cheaper in tau marches, same results). Moving the roots' last digits
  flips two tangent tests whose difference references are noisier than their
  bounds: test_fanno_rayleigh_tangents_1276's cooled case (its reference
  spreads 1.7e-8 over roots 5e-14 apart, on main too, bound 1e-8) and
  test_fanno_sonic_throat_1334's fade case (the middle of three steps off by
  1.4e-7, bound 1.2e-7; the analytic tangent agrees with the other two to
  1e-9). Those references need fixing before the bracket can move (#1371).
- **A throat march's RK stages straddle w = 0** (#1365). dw/dx goes as
  N + c sqrt(w) above the sonic line (1/M^2 - 1 ~ sqrt(2 w)) and is clamped at
  M = 1 for w <= 0. Marching back from x\*, the first stages alternate in sign
  around w = 0 with growing amplitude (+4.5e-15, -5.5e-14, ..., -5.2e-10,
  +3.0e-10 on the trough at Pt0 120012 Pa, Tt_exit 298.7 K). Where one of
  them crosses zero as a parameter moves, the relation takes the sqrt corner:
  G\* stays continuous (a ripple of about 2e-12 relative), but its slope
  bends within a fraction of a mK, by up to 6e-4 relative (trapezoid residue
  1.6e-4 of a 0.5 mK step at 298.6985 K, stage 57 crossing). It has been in B
  since b0b712d0, and the reference is smooth there. A fix would start the
  march on the separatrix's local expansion instead of at w = 0.

- **Suspicions from the fresh review, not reproduced:**
  - `find_manifold`'s level walk steps by a sample spacing and can step
    over a narrow dip between two maxima that tie within a level depth
    (1e-5 lam_L / L);
  - the inlet and b-end fades of the near-sonic split apply only while N's
    slope at that end points at the maximum, so a sign flip of that slope
    while N(end) is within a level depth of N_max switches the factor to 1.
  Both need a near-tie of about 1e-5 lam_L / L.

## Exit chokes from the forward onset (#1374)

**Problem.** An exit choke's G\* came from the backward exit march, the less
accurate of the two marches that decide the choke (on #1161's cooled static
duct 6.05e-9 below LSODA's G\*, the forward march's onset 2.5e-9). The forward
march stayed subsonic up to 3.5e-9 above G\*, and #1372's settle rule read a
polished root there as the choke at G\*: the less accurate number decided, and
a 72.7 Pa band of drive read choked though the forward march carried it.

**Formulation.**
- `choked_flux` still finds the exit's backward root lg_b and checks it as
  before (N(L) < 0, no sonic crossing). `exit_onset` then brackets the forward
  march's onset near it, outward from 1e-7 in log G, and closes the bracket
  by Illinois to 2e-14 (kRayleighExitOnsetTol), then by bisection to
  adjacent doubles. G\* must be the floor edge itself: stopping at 2e-14 left
  it 1.2e-14 below on MSVC, where an unchoked root lay past G\* and #1161's
  static choking drive missed its bound (PR #1378's Windows CI). At an
  exit choke zeta_min is the blended exit w, linear through the onset (33 per
  unit relative G on both sides on #1161's duct, 1e-13 apart at it).
- The bracket is at zeta_min = kRayleighZetaFloor (1e-10), the level below
  which every unchoked search reads a flux as choked, so the unchoked branch
  ends at G\*. W's tangent is taken past the zero crossing, where tau's march
  chokes: as far past it, by the bracket's secant, as it lies past G\*,
  confirmed by one march. Bracketing at 0 put G\* 0.19 Pa of drive past the
  branch's end on #1161's duct.
- Cost. A march near the onset costs 13-21 ms on #1161's duct (3 ms away
  from it), so the onset costs ~10 of them. Closing both brackets to adjacent
  doubles by Illinois alone (its secant steps stall at the floor's plateau)
  took choked_flux from main's 7 ms to 343 ms, and the C3X vane example from
  453 s to 1440 s locally. Three things bring it back: Illinois to 2e-14 and
  bisection after, a per-thread cache of the last four choked fluxes (the settle
  check and the choke ask for the same G\*), and running the settle check
  only where a throat can bind or the exit gate is not fully open. The C3X
  example now runs in 419 s, against main's 453 s on the same machine,
  with identical output.
- The search's probes on main's grid (`single_only`) keep the backward root:
  their choke only brackets. The grid's onset lies below tau's, and taking it
  there made a cooled duct read choked with a clear excess, skipping the
  polish's bracket, within 0.2 Pa below the onset: the reported choke
  flickered while G stayed at G\*.
- G\* = lg_b + chi (lg_f - lg_b) in log G, chi = smoothstep(g_L / 2e-2) (1 -
  phi_split), g_L = -N(L) L / lam_L (`exit_gate`, kRayleighExitGate), phi_split
  the backward march's near-sonic split weight at b = L
  (`manifold_split_weight`, the same gate and fades). Away from a throat's
  handover and from a near-sonic stretch chi = 1 and G\* is the onset. Along a
  near-sonic stretch (N's interior maximum just below zero) the binding
  trajectory runs at w ~ 1e-6 past a near-saddle, and W's tangent degrades as
  at a throat: without the split factor every 0.1 K step of the blend duct's
  F5 near-sonic sweep (625.8-629 K) left a trapezoid residue of 8e-6 ..
  1.4e-5 (bound 1e-6), with it 2.2e-7. None of F1's sampled exit chokes
  engages the split.
- Tangents: d ln G\* = (1 - chi) d ln G_b + chi d ln G_f + (lg_f - lg_b) dchi.
  G_b's from Psi = inlet_w - back_w_inlet at G_b, G_f's from W = the
  forward march's exit w (`march_w_exit_dual`, `march_w_comp` for composition)
  at the bracket's choked end, chi's through N(L) and lam_L. All exact.
- Edge cases: with no friction (lam_L = 0) the gate is 1 (g_L = +inf, no
  split; dividing by lam_L made every tangent NaN, review of #1378), and
  where no choked point is found for W's tangent G\* stays the backward root,
  value and tangent alike.
- Heated and adiabatic ducts (tau's weight 0) get the single grid's own onset,
  so their unchoked search ends at the same march's onset too.
- tau's kappa gets a floor: kappa = sqrt(kappa_0^2 + 0.3^2)
  (kRayleighTauKappaMin).

**Alternatives and dead ends.**
- *Throats from the forward onset as well.* The onset is the more accurate G\*
  there (182 of 183 throats closer to LSODA, F4's 2.4e-7 -> 3e-11) and as
  smooth along Tt_exit as the backward G\* (second differences equal). But its
  indicator has no C1 root: on the blend, F6-0, plus-minus-plus and hotcold
  zeta_min falls as sqrt(G\* - G) to ~1e-10 of G, floors at 1e-7 .. 1.5e-5 and
  jumps to -5e-5 .. -6e-3; near the exit (the trough at L 0.02822 m) it goes
  as (G\* - G)^(2/3). The backward relation's tangent with the offset held
  fixed misses the offset's drift: 2.5e-5 of dG/dTt_exit on F6-0, 1.3e-5 of
  dG/dTt0 on the trough. All 453 settle firings are at throats.
- *Blending the throat toward the forward onset by throat_weight* (instead of
  the exit gate). G\* was continuous, but the tangents missed the offset's
  derivative by up to 13x their allowance (excess 6 .. 13 on Tt0).
- *Raising the multiplier kRayleighTauKappa to 1* fixed the weak-cooling exits
  (F1-607 1.35e-6 -> 5.2e-9) but put the serghides throat's onset 1.45e-8 below
  its backward G\* (bound 1e-9): a throat's G\* stays backward, so that edge
  stays. The weak exits' kappa was 15 .. 70x the serghides duct's smaller
  (0.018 .. 0.08 against 1.31), hence the absolute floor.
- *W's tangent at G\*.* In the gate's band G\* lies off W's root by (1 - chi)
  dlg, and near a handover W is not linear on that scale: dG/dTt0 4e-6 off.
- *W's tangent at the onset's subsonic end.* There u's maximum reaches 1 as
  sigma -> 0, a double root of the unchoked finish's quadratic; on the long
  duct at 479.896 K its discriminant fell below zero, the dual kept a stale
  end (w 0.52) and dG/dTt_exit came out exactly 0. The choked end sits on
  sigma_N(T) = 0 with dsigma/dtau = N(L) < 0.

**Evidence** (#1361's harness, against LSODA at rtol 1e-11; main = 0084cfe5).
- G\* on F1's 501 cooled exit chokes: median 1.3e-8 -> 2.4e-10, p95 7.6e-8 ->
  1.3e-8, max 3.8e-7 -> 3.5e-8; one case worse than main by more than 1 %
  (F1-768, 7.6e-9 -> 8.2e-9). Heated exits (546): max unchanged at 1.0e-6
  (F1-286), each within 2.2e-8 of main, 278 worse and 268 better.
  Throats and sonic inlets unchanged.
- #1161's duct: G\* 1.8e-11 from LSODA, equal to the forward onset to
  rounding.
- Onset jumps: 60 random cooled F1 exits median 1.1e-14, max 7.6e-13; the 13
  with g_L < 0.1 median 2.7e-15, max 3.9e-9 (F1-28, g_L 1.26e-2, inside the
  gate: main's jump there 1.27e-8). Blend duct 592 K 5.9e-12 (1.2e-7 before).
  #1161's static choking drive is the drive at the march's subsonic end, to
  the test's bisection (its gtest bounds 0.1 Pa and 1e-8 of P_exit).
- F1's 845 unchoked roots against a #1372-equivalent build (backward exit G\*,
  no floor): the worst worsening 5.1e-10, median 5.9e-10 -> 5.6e-10. The
  floor moves most roots of cooled ducts slightly. Two pre-existing misses at
  small drives (F1-1051 9.5e-6, F1-441 1.6e-6) are #1348's offset.
- The throat-to-exit handover on the trough swept in L: second difference over
  the step 2.98e-5 (main's), 1.8e-3 without the gate.

**Constants** (each scan is in its comment in `fanno_mach.cpp`):
- kRayleighTauKappaMin = 0.3: cooled F1 exits' max error 9.0e-7 (none), 6.6e-8
  (0.1), 3.5e-8 from 0.2 to 0.5; tests pass from 0 to 0.4, at 0.5 a
  noise-level composition tangent fails.
- kRayleighExitGate = 2e-2: worst gate-band tangent on the trough 8.2e-7 at
  3e-3, 1.8-2.3e-7 from 1e-2 to 1e-1, the latter at the handover itself as on
  main.

## The blend's corners (#1375)

**Problem.** After #1374, #1375's full sweep (1500 drives from 1e-5 to 3e-3 of
the drive above the onset, 0.59 Pa apart) still peaked at a trapezoid residue
of 4.1e-4 (592 K) and 1.5e-4 (597 K) of the slope, against a bound of 3e-5
(2.3x main's worst before the tau march). The issue read both as tau's switch
from its unchoked end to its choked indicator inside the blend. At both peaks
tau's root march is unchoked (its exit w ~ +2.6e-8 and +5e-7), so neither is
that switch. They have two causes.

**597 K: the root's own tolerance.** The polish solves for G by Brent in
log G to rel_tol 1e-13 of |log G|, about 3.3e-13, and returned b, either end
of its last bracket. Here that is 2.1e-10 of G, or 1.6e-4 Pa of drive: the
roots' exit pressure missed the drive by +-1.6e-4 Pa, with the sign flipping
from one drive to the next, a residue of +-5e-4 against a slope step of
3.7e-7 per drive step. The march itself is smooth to ~1e-5 Pa. Brent now
returns the secant root of its last sign-change bracket (`secant_end`, on the
polish's and the settle rule's 1e-13 G roots): residuals 8.5e-6 Pa at most.
The secant root is a G the march never saw, so the call marches it once more
(review: 84 -> 85 marches on a cold blend solve). The warm root keeps b: its
residual on the 597 K peak is 7.6e-6 Pa either way (24 warm solves seeded
3e-6 .. 3e-4 off the cold root), and the extra march cost 9-16 % per warm
call with derivatives (heated 3.9 -> 3.3 ms, cooled 47.6 -> 43.5 ms without it). Closing the bracket to adjacent doubles instead (as
`solve_fall` does) costs Brent's last few iterations below the march's noise.

**592 K: the grid's last stage.** In the blend tau keeps the flow subsonic
while main's grid is past sonic: the onset sits where phi w_tau + (1 - phi)
w_grid reaches the floor, at w_grid ~ -phi times their gap (-1.6e-8 here,
phi 0.59, tau's w +1.1e-8). The grid is stretched so that a near-sonic exit's last step
(2.3e-5 of L here) runs w from ~1.4 h |N| to ~0, and RK4's fourth stage, at
the step's end, lands within ~3e-9 of the exit w. dw/dx goes as N + c
sqrt(2 w), clamped at M = 1 for w <= 0, so where that stage's argument
crosses 0 the exit w has a square-root cusp in G: P_exit(G) steps its slope
by 3.5 % within 5e-9 of G. On a duct marched by the grid alone the crossing
(exit w ~ -3e-9) lies past the onset, where nothing reads it; this is why
main never showed it.

**Formulation.** The grid's last step is two-stage Gauss-Legendre (order 4,
like RK4), whose stages lie at 0.21 h and 0.79 h, where w is still ~0.2 of
its value at the step's start: they reach w = 0 only at an exit w of about
-0.27 of that (-8.6e-6 here), deep past any onset. The stage equations are
solved by a fixed four functional iterations from k1, so the step stays a
smooth map of the inputs; each iteration cuts the exit's error by ~1e-4
here (2.6e-7, 3.4e-11, 3.3e-15 after 0, 1, 2). The same step runs in the Dual4 and composition
tangent passes. It applies to every duct, not only the blend: limiting it to
0 < phi < 1 would step w at phi = 0.

**Alternatives.**
- An inverse last step, x(d) with dx/dd = d / ((1 + d) dw/dx) and d = 1/M^2
  - 1, choked where x(0) <= L with w continued as N (L - x_c): smooth through
  sonic, and C1 at its own switch to the truncation error. But it is singular
  wherever dw/dx -> 0 in the last step, so it needs a gate back to the
  forward step, and the forward step's own error near sonic (the stage at
  the end) would then show as a step at the gate.
- A regularised sqrt(w) near 0 in the grid's right-hand side: spreads the
  cusp over its width, but the width would be chosen against the sweep's own
  step, and it changes the grid's physics near sonic on every duct.
- Handing the blend over to tau as the grid nears sonic: at small phi the
  cusp still lies above the onset with weight ~1 whenever phi exceeds the
  crossing's offset over the tau-grid gap (~0.1 here), and the hand-over
  cannot vanish at phi = 0 without leaving that range.

**Evidence.**
- Full sweep (592 K / 597 K): 4.1e-4 / 1.5e-4 -> 1.7e-5 / 1.9e-5 against the
  mean slope of all 1500 drives (1.8e-5 / 2.0e-5 against the test's
  every-100th mean, independent review), medians 1.8e-6 / 1.7e-6 unchanged; the top five on each duct lie 1.4e-5 .. 1.9e-5,
  scattered over the sweep. The secant root alone: 4.1e-4 / 1.8e-5.
- kRayleighGaussIters, on 38 near-sonic exits (F2, F4, F6 and the two blend
  ducts at 0.99 .. 0.99999 of G\*), P_exit against 12 iterations: 0
  iterations 2.6e-7, 1 3.4e-11, 2 3.3e-15, 3 to 8 identical.
- Falsified: without the secant root the root-residual test (8 drives) and
  both kink windows fail; with RK4 as the last step the 592 K window and the
  Gauss plateau pin fail; with one iteration the pin fails.
- #1361's harness against #1378: 635 of 1225 exit-choke and throat G\* move,
  by at most 7.3e-10 (543 closer); 638 of 845 unchoked roots by at most
  1.6e-10 (worst worsening 1.9e-11); no choke flips; onset jumps unchanged.
- C3X example: 458 s against #1378's 419 s (+9.3 %, two alternating runs
  each, one core; 0.12.0 152 s). Two parts, separated by recording each
  build's kernel calls and replaying them on both:
  - Per call +4.4 %: #1378's 8474 calls on both builds, a fixed 1500-call
    sample alternated four times, 84.5 s against 80.95 s of CPU (spread
    0.15 s). The Gauss step's four iterations evaluate dw/dx 8 times where
    RK4's last three stages did 3, +5 of ~129 per march; the polish's
    secant root adds one march per cold solve.
  - The network solve takes 8892 calls against 8474 (+4.9 %), with every
    printed result identical: the solve's path moves with 1e-10 changes of G.
  An earlier reading, "the same cost per call", compared per-class averages
  over different call mixes and was wrong (independent review). The warm
  root's secant cost 9-16 % per warm call with derivatives and did nothing
  for the residual, so it was dropped.

## Invariants

- At x\* = L the throat march is the exit's, and the exit's is main's bit for
  bit wherever the near-sonic split does not engage.
- The forward march is main's single graded grid, bit for bit, for heated and
  adiabatic ducts, for r >= 64, and wherever tau's weight is 0; the search's
  probes always run on it, and only the root is re-solved on tau.
- The tau march has no node at a feature of N, so no input moves one into or
  out of existence.
- The tangents are those of the discrete method: no step and no tolerance.
  The tau march's length is the one exception: T is solved to |u_N - 1| <=
  1e-6, and the tangents are those at that T (Open).
- Every switch of the grid (a gate, the backward split's appearance or
  vanishing, the polish skipped where tau's weight is 0) happens where its
  fade is zero, so G is continuous across it.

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
- `python/tests/test_fanno_tau_march_1363.py` (slow): the forward march's
  continuity where main's split jumped (#1363, #1367's inlet), the T\*_p
  term in the Dual4 and composition tangents (trough at 76 kPa), the tangents
  on F6-17, the polish (F1-372), and the choke gate's margin (the onset jumps
  of F6-17 and long, which leave their plateau below a margin of 2e-4; F6-17's
  also bounds kappa from above and the cool gate), and #1375's blend: no
  corner in G(P) above the onset at 592 K and 597 K, the polish root's own
  exit pressure against its drive, and the grid's last step pinned to the
  converged Gauss-Legendre step (kRayleighGaussIters' plateau).
- `python/tests/test_fanno_inlet_grading_nan_1367.py`: finite tangents where
  the sonic rise leaves through the inlet.
- `test_fanno_rayleigh.py::test_an_interior_throat` and
  `test_fanno_rayleigh_tangents_1276.py`'s throat case (bound 1e-8).
