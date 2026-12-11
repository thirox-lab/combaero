# The Fanno-Rayleigh march at vanishing flow (#1348, #1205, #1373)

## Problem

At zero flow the duct is at rest: P = Pt0 and the drive it needs,
Pt0 - P_exit, must vanish with G. On strongly heated or cooled ducts the
kernel's did not. It tended to a constant of either sign, the same at
1e-9 and 1e-2 of G*, so a relative error in the exit pressure and not a flow
effect:

- #1205: 1005 random cooled ducts (rsweep's generator, seed 41), median
  |offset| 4.7e-7 Pt0 at Tt_exit/Tt0 0.2-0.3 (max 2.0e-6), 2.4e-8 at
  0.3-0.5, 7.9e-10 at 0.5-0.7; 39 ducts above 1 Pa.
- #1348: F1-1051 +1.55e-7 Pt0 and F1-441 -5.19e-7, flat from zero flow to
  ~0.1 G*; their unchoked roots at small drives off by 9.5e-6 and 1.6e-6
  (the harness's G bound is 2e-6). The #1221 kR4823 duct sat 0.23 Pa low.
- #1373: a 5 bar duct cooled 1500 -> 30 K needed 1.79 Pa (3.6e-6 Pt0) at
  zero flow. Below that drive the excess was negative at every small flux,
  the cold scan probed toward G = 0, and static_T threw on a NaN; at 2 Pa
  the flux was 0.0704 against LSODA's 0.7558.

## Cause

Truncation, not round-off or the inversions. The march's state is
w = 1/M^2 - 1 + ln M^2. As G -> 0, 1/M^2 -> q(x) = Pt0^2 a^2(Tt) / (G R Tt)^2,
so w carries a factor 1/Tt(x) (times gamma's drift), and dw/dx goes to
(q - 1)(a^2_T / a^2 - 2 / Tt) dTt/dx: a rational function of x. RK4 on
32 steps graded toward the exit (the first ~9 % of L) integrates it to
~1e-6 relative over a fivefold cooling. The exit relation turns w's relative
error into half of it in P_exit, whatever G. Doubling the steps to 64 took
F1-1051 and F1-441 to -1.3e-8 and +3.5e-9 Pt0 (12x and 150x).

## Formulation

*The difference below was replaced by a ratio in #1395; see the last section.*

The forward marches (the primal march_zeta, the Dual4 tangent pass and the
composition pass) carry v = w - w0(x), with w0 = q - 1 - ln q the
zero-flow trajectory:

    dv/dx = dw/dx(w0 + v, x) - dw0/dx(x),  dw0/dx = (q - 1)(a^2_T/a^2 - 2/Tt) dTt/dx

The ODE, grid and stages are the same; only the variable RK4 integrates
differs. Its zero-flow part is now exact, and the rest (friction and the
O(M^2) corrections) is O(1) against w's O(1/M^2), so its truncation enters
P_exit multiplied by M^2 and vanishes with the flow. w0 uses the gas's own
a^2(T) and R, so it is exact for any composition; it moves with
(G, Pt0, Tt0, Tt_exit) in the Dual4 pass and with composition in the
composition pass, both through their existing lifts (sound_speed_sq_t,
gas_constant_t). No constant was introduced. Nodes, the Hermite minimum
and zeta_min still read w = w0 + v.

The backward marches (exit chokes, throats) are unchanged: they start on the
sonic line, where the zero-flow limit is irrelevant.

## Alternatives

- 64 steps: 12-150x smaller, not zero, and twice the cost of every march
  (#1379).
- Subtracting the zero-flow march's own exit-pressure error at each call:
  one more march per call, and it corrects P_exit, not w, so zeta_min and
  the tangents would keep the error.
- An ideal-gas w0 (gamma frozen): leaves the gamma(T) drift, ~5 % of the
  offset, and still does not vanish with G.
- The frictionless Rayleigh solution as the reference (also exact at O(M^2)):
  a 2x2 Newton solve per stage, and it does not exist past thermal choking.

## A latent polish defect the change exposed

On test_fanno_sonic_throat_1334's serghides throat duct the unchoked root
jumped by 3.9e-9 at the onset of choking (bound 1e-9; 2.9e-10 before).
The search runs on main's single grid and the polish re-solves on tau.
Where main read choked and both ends of the polish's bracket were positive,
the polish returned choked without reading tau's excess at G*. At a throat,
G* (the backward march) lies below tau's sonic flux (5.5e-10 in G here) and
tau's P_exit rises again between them (1.25 Pa here), so both ends can be
positive while the excess at G* is negative: an unchoked root below G* that
the polish missed. Whether main reads choked there depends on its grid's
error at G*: -712 Pa on main (unchoked, so the case never arose), +92 Pa
with the new march. The polish now reads tau's excess at G* in that case
(where tau is subsonic there, a throat) and solves below G* when it is not
positive, the settle rule's definition of the choking drive. At a sonic
inlet tau is choked at G* and the case keeps its verdict (rsweep (2, 800)).

The first version read G* only where main read choked. GCC (CI's ubuntu
job, reproduced on aarch64) showed the same window at an exit choke with
main unchoked. There G* is the floor edge to adjacent doubles, but the cut
top (`subsonic_end`) only to 1e-12 in log G. On #1161's cooled static duct
(Pt0 1 MPa, 1200 -> 824 K) the cut top sat 7.1e-13 below G*, with an excess
of +0.022 Pa there and -0.225 Pa at G*. The duct read choked from 0.225 Pa
below its sonic drive, and the choking drive by bisection sat 0.225 Pa low
(bound 3.8e-3 Pa); the macOS build passed. The fix reads
G* whenever no fall is found, whatever main read.
test_fanno_rayleigh_cold_scan_1161's choke-edge tests pin it on GCC.

## Evidence

- #1205's 1005 cooled ducts: median |offset| 6.8e-13 .. 1.0e-12 Pt0 in every
  Tt_exit/Tt0 band, max 2.3e-10; none above 1 Pa.
- F1-1051, F1-441 at 1e-4 .. 1e-2 G*: 3e-11 .. 9e-11 Pt0 off LSODA.
- #1373: drives 1e-3 .. 1.5 Pa solve; at 1e-3 Pa the flux is the laminar
  limit (drive / 2.958678); roots 0.75573 and 14.4945 at 2 and 10 Pa
  against LSODA's 0.755803 and 14.4953. LSODA's own floor there is ~1.6e-4
  Pa: its drive / G swings from -12.9 to 1.38 between G = 1e-5 and 1e-4
  while the kernel's is 2.95868 at both.
- rsweep (2, 800), #1205's follow-up: its needed drive peaks at 0.028 Pa,
  so 1.4695 Pa chokes it (a sonic inlet); main threw there.
- Folds: the straddle duct's peak 2.150901 Pa against LSODA's 2.150886
  (2.15199 before), the interior duct's laminar peaks 19.443 / 13.751 Pa
  against 19.444 / 13.751 (19.7 / 14.0 before), the near-peak dip duct's
  roots 1e-6 from LSODA (6e-6 .. 1e-5 before). The pins moved to the new
  kernel's values, LSODA's in their comments: they are regression pins. Some
  bands exclude LSODA's value (the interior duct's 100 Pa root 0.1226909
  against 0.1226588, band 1e-5; #1381's mid-flux truncation, which the 0.4 Pa
  fold amplifies).
- #868's unphysical exit temperature (2.1e5 K, 132x heating): the old
  march collapsed (P_exit = 6830 G at any G) and the choke search found no
  sign change; now G* 17.22 against LSODA's 17.80, and at 5e4 K the root is
  36.588 against 36.592 (22.4 before). G* is pinned at the kernel's 17.2223:
  the 3.2 % gap at this unphysical heating is not investigated (#1381).
- F1's 845 unchoked roots against LSODA (main's venv against this build):
  median 8.9e-10 -> 3.6e-10, p95 1.2e-6 -> 1.9e-7, max 4.4e-4 -> 1.3e-4;
  596 closer, 226 worse, no choke flips. The worst worsenings are #1381's
  (F1-766 1.5e-8 -> 1.0e-5, F1-1443 4.9e-6 -> 8.0e-6).
- #1361's harness G* against LSODA: cooled exits (501) and throats (177)
  unchanged; heated exits (546) median 1.1e-8 -> 9.1e-9, p95 9.4e-8 ->
  1.1e-7, max 1.0e-6 -> 1.5e-6 (F1-296; bound 2e-6). The exit choke's G* is
  the forward march's onset (#1374), so the bulk truncation of #1381 reaches
  it: 291 rows worse, 16 by more than 1e-7, all heated 1.6-1.8x.
- Serghides onset jump: 7.7e-11 (main 3.7e-11; 3.9e-9 with the new march
  and the old polish).
- Cost: #1378's recorded C3X kernel calls replayed (1500-call sample,
  four alternations, one core) 80.0 s against main's 81.0 s of CPU; the
  C3X example 417.7 s against 419.4 s, printed output identical.

## A gate that was not taken

The heated exits' worsening suggested subtracting w0 only where it is large:
s(w0) = w0 - c ln(1 + w0 / c), the full w0 at low Mach and ~w0^2 / (2c)
near sonic. Scan of c (harness heated exits p95 / max; F1 unchoked median /
p95; F1-441's error at 0.1 G*):

| c | heated exits | F1 unchoked | F1-441 at 0.1 G* |
|---|---|---|---|
| main | 9.4e-8 / 1.0e-6 | 8.9e-10 / 1.19e-6 | -5.3e-7 |
| 0 (this) | 1.1e-7 / 1.5e-6 | 3.6e-10 / 1.93e-7 | -4.2e-9 |
| 1 | 1.1e-7 / 1.5e-6 | 3.7e-10 / 1.81e-7 | -5.6e-9 |
| 3 | 9.8e-8 / 1.3e-6 | 4.1e-10 / 1.80e-7 | -8.3e-9 |
| 10 | 9.5e-8 / 1.2e-6 | 5.6e-10 / 2.07e-7 | -1.8e-8 |
| 30 | 8.9e-8 / 1.1e-6 | 7.2e-10 / 2.56e-7 | -4.2e-8 |
| 100 | 9.1e-8 / 1.0e-6 | 9.3e-10 / 3.07e-7 | -1.1e-7 |

The zero-flow offset vanishes at every c (1005 ducts, max 6.4e-11 Pt0). The
two other columns trade monotonically, with no plateau, so any c > 0 would be
tuned against the score. The march keeps the full w0. Both columns are
#1381's bulk truncation, which a gate only moves between flux ranges.

## Not fixed

A second, G-dependent truncation remains at mid flux on strongly cooled
ducts: ~1e-7 Pt0 at 0.3-0.5 G* on F1-766 (1039 -> 465 K), 12x smaller at
64 steps. The old offset happened to cancel part of it at F1-766's root
(0.18 G*), so that root got worse (1.5e-8 -> 1.0e-5 in G). It is the grid's
truncation of the O(M^2) part, #1381.

## Tests

- python/tests/test_fanno_zero_flow_1348.py: the offset against LSODA
  (F1-1051, F1-441), the laminar limit and roots on #1373's duct, #1373's
  small drives, rsweep (2, 800), and low-drive tangents (Dual4 and
  composition). On main 12 of 13 fail; dropping w0's G-tangent in the Dual4
  pass fails 5 tangent tests, its composition tangent 8.
- test_fanno_sonic_throat_1334's onset jump pins the polish fix at a throat
  (3.9e-9 without it); test_fanno_rayleigh_cold_scan_1161's choke-edge tests
  pin it at a static exit on GCC.

## The ratio that replaced the difference (#1395)

**What was wrong.** On a duct cooled to a few per cent of Tt0, w0 grows by
Tt0 / Tt_exit toward the exit while w falls to 0 at the choke. v = w - w0 is
then a difference of two large numbers: 4e5 against a w of order 1 on the
duct below cooled to 35 K. RK4's relative error on w0 landed on w. Exit
chokes below 0.12 Tt0 had G* up to 1.6e-3 off, and the gate scan above could not
show it: none of its ducts was cooled that far, and an additive fade only moves
the error between flux ranges.

**The change.** The marches carry y = (w + c) / (w0 + c), c = 1:

    dy/dx = (dw/dx - y dw0/dx) / (w0 + c)

y is 1 at zero flow, so the offset this record is about stays exact. Near the
choke dw0/dx is weighted by y and leaves with w. The scan of c is in the
comment of `kZeroFlowOffset`: flat from 0 to 1e3, and the difference's error
returns from 1e4, since the ratio tends to the difference as c grows.

**How it was found.** Refining one of the 32 cells at a time on the two
reproducers put the error in the cells between 180 and 40 K, where w is small
and w0 is not. No choice of grid constants reaches it.

Choke flux against LSODA, 103 exit chokes of 240 random cooled ducts (p95):

| Tt_exit / Tt0 | difference | ratio |
|---|---|---|
| < 0.05 | 1.4e-3 | 1.6e-6 |
| 0.05-0.12 | 1.7e-4 | 6.2e-7 |
| 0.12-0.3 | 3.0e-6 | 1.8e-7 |
| 0.3-1 | 6.6e-8 | 6.9e-8 |

The tau march had its own error on such ducts: its steps were too long at the
cold end. #1396 slows its clock there; the scan is in the comment of
`kRayleighTauHeat`.
