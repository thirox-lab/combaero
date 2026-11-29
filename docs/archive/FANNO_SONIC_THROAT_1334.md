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
   then from -7e-5 to -2e-6. Brent stopped on a jump, not on a root, and dG*/dTt_exit jumped by 3.5 to 8 %.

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
  - L where N(L) < 0, the exit still accelerating at M = 1;
  - 0 where N(0) >= 0, the inlet already decelerating;
  - otherwise N's first rise through zero from the inlet: a 16-part scan, then
    Brent to 1e-15.
- **Choosing the choke mode.** The same sonic-line test picks it, so the three
  cases meet where x* reaches an end:
  - `kInlet` where N(0; G_sonic) >= 0, in place of the forward march staying
    subsonic at G_sonic;
  - `kExit` where N(L; G_exit) < 0, in place of the forward march not peaking
    inside.

  A throat whose flux lies within 1e-12 of the inlet's sonic flux, above the
  bracket's top end, is taken as the sonic inlet.
- **Tangents.** x* moves as dx*/dp = -N_p / N_x, with N_x = (dN/dTt) dTt/dx at
  fixed dTt/dx. The backward march is then differentiated in Dual4, seeded in
  (G, Pt0, Tt0, Tt_exit), with x*, its grid and Tt(x*) moving together. That
  makes them exact tangents of the discrete method, the same construction as
  `kExit` (#1276).
  - Composition directions add dx*/dv = -N_v / N_x, and mu's composition and
    temperature partials at Tt(x*) in the friction length.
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

## Evidence

All measured on the change's own build, against main e20251b6 + #1346 (b3f63ecc).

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
- **Tangents** against Richardson differences of the choked flux. Across the
  old rootless band they match to about 1e-9, within the references' own
  spread (bound 1e-8 plus twice the spread). The old throat case of
  `test_fanno_rayleigh_tangents_1276` goes from a 1e-4 bound to 1e-8.
- **Continuity.** Integrating the analytic slope reproduces each step of
  G*(Tt_exit):
  - over 0.02 K steps through the old rootless band, to 6.7e-8 (main: 9.6e-3);
  - over 1.4-1.6 K steps from exit choke through throat to sonic inlet, to
    2e-6 (main: 1.7e-4 from a jump where its throat met its inlet test).
  - Local refinement at the joins: the error at the exit/throat join falls as
    h^3. At the throat/inlet join G* and its slope are continuous, and the
    slope runs linearly to 0.
- **Bit identity with main** (1500 random ducts, seed 1):
  - all 280 sonic-inlet and 313 exit chokes are identical;
  - 815 of 855 unchoked roots are identical. The other 40 move by at most
    1.7e-10, because a cooled duct's fold scan places its brackets from the
    choked flux, which moved.
- **Single throat.** Over 4000 random ducts (seed 7), all 2910 evaluations
  of the throat relation found exactly one sign change of N along the duct
  (257 samples each). "First rise through zero" is therefore never
  ambiguous there. A duct with two would get the inlet-side throat.
- **The #1334 reproducer, network level.** On main after #1346 the Jacobian
  sweep no longer prints `hotcold:10/v1/s0` as a mismatch. It files that
  column as `unresolved` (1.0e-5, with the sweep's own difference estimate at
  2.9e-5), so the sweep cannot see this change: its hotcold:10 output is
  identical on main and on this branch. The kernel-level error is still on
  main, which fails all six tangent cases above.
- **Falsified.** Each mutation was checked against the new tests:
  - Dropping dx*/dp fails all six tangent cases, the band and the
    composition test (R_G carries dx*/dG).
  - Dropping dx*/dv alone fails the composition test by 1.4e-6.
  - Restoring the forward-march inlet test fails the long duct's join at
    1.7e-4.
  - Restoring the forward-march exit test changes nothing: no sample
    distinguishes it, including 402 points within 0.05 K of each duct's
    exit/throat boundary. It is kept for consistency with the throat's own
    test, and because it costs one slope evaluation instead of a march.
  - On main the new file fails 9 of 10 cases. The composition test passes
    there, because main's differenced tangent was within 5e-9 on that duct.

## Invariants

- The throat relation reduces to `kExit` at x* = L and to `kInlet` at x* = 0.
- The tangents are those of the discrete method, so they are as exact as
  `kExit`'s: no step and no tolerance.

## Not changed

- **`fanno_rayleigh_march`'s `zeta_peak`** stays as a diagnostic of the
  forward march. At the new choked flux it is 0 only to that march's own
  sonic error: |zeta_peak| from 8.7e-6 to 9.6e-4 on the ducts inspected.
- **`d_ddir`** still serves the sub-floor sigma slopes (#1317).

## Tests

- `python/tests/test_fanno_sonic_throat_1334.py`
- `test_fanno_rayleigh.py::test_an_interior_throat`: the forward march now
  brackets the flux, instead of pinning `zeta_peak` = 0.
- `test_fanno_rayleigh_tangents_1276.py`: the throat case goes to 1e-8.
