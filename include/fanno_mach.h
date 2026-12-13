#pragma once

#include <string>
#include <vector>

#include "flow_drive_floor.h"

namespace combaero {

// Fanno flow integrated in Mach number.
//
// Adiabatic, constant-area duct flow with wall friction. At a fixed mass flux
// G = m_dot / A and stagnation temperature Tt (h0 = h(Tt), conserved), the
// state at a station is ALGEBRAIC in its Mach number M:
//
//   energy      h(T) + M^2 a(T)^2 / 2 = h0      -> T(M)
//   kinematics  u = M a(T),  rho = G / u,  P = rho R T
//
// so the only differential relation left is momentum,
//
//   dP + G du = -(f / 2D) G u dx   ->   dx/dM = -(P' + G u') 2D / (f G u),
//
// and f depends on the station only through Re = G D / mu(T(M)). The length
// between two Mach numbers is therefore a plain integral. Unlike marching in
// x, which runs into the 1 / (1 - M^2) singularity at sonic, dx/dM is finite
// and smooth everywhere and goes to zero at M = 1: the choking length
// L* = integral up to M = 1 is exact, with no cutoff Mach, no gradient floor
// and no step control. Thermally perfect gas (cp(T)), frozen composition.

struct FannoMachState {
  double M = 0.0;    // Mach number [-]
  double T = 0.0;    // static temperature [K]
  double P = 0.0;    // static pressure [Pa]
  double rho = 0.0;  // density [kg/m^3]
  double u = 0.0;    // velocity [m/s]
  double a = 0.0;    // speed of sound [m/s]
};

struct FannoDuctResult {
  bool choked = false;   // L >= L*: the duct cannot pass G subsonically
  double G = 0.0;        // mass flux [kg/(m^2 s)]
  double L_star = 0.0;   // inlet to sonic [m]
  FannoMachState inlet;  // static state at the inlet face
  FannoMachState exit;   // static state at L (at L* when choked)
  double Pt_exit = 0.0;  // stagnation pressure at the exit station [Pa]
};

// Relative tolerance of the Mach and flux roots. The length quadrature is a
// fixed rule (see fanno_mach.cpp), accurate to ~1e-10 at constant f and to the
// ~1e-8 floor that kinks in mu(T) set once f depends on Re.
constexpr double kFannoMachRelTol = 1e-10;

// Differenced composition derivatives (fanno_mach.cpp d_ddir; dG_ddir itself
// is exact since #1311/#1310, the throat-choked Rayleigh branch since #1334,
// but the sub-floor sigma slopes, #1317, still difference): the step along a
// direction v, as a mass-fraction change of its largest component.
constexpr double kFannoDirStep = 1e-5;
// A component of v at or below this fraction of its largest is round-off (an
// orthonormal basis of a node's dY/dx carries ~1e-16 of noise). Where it would
// take a fraction below zero it is dropped from the step, so it cannot switch
// the stencil from central to one-sided (#1199).
constexpr double kFannoDirRoundoff = 1e-12;

// Station state at Mach M for mass flux G and stagnation temperature Tt.
// P is rho R T with rho = G / u; at M = 0 the flow is at rest (u = 0) and P is
// undefined, so 0 < M <= 1 is required.
FannoMachState fanno_state_at_mach(double G, double Tt, double M,
                                   const std::vector<double>& X);

// dx/dM at Mach M [m]. friction_model is any friction_and_jacobian tag, or
// "fixed" for a constant Darcy f = f_multiplier.
double fanno_dx_dmach(double G, double Tt, double M,
                      const std::vector<double>& X, double D,
                      double roughness, const std::string& friction_model,
                      double f_multiplier = 1.0);

// Duct length [m] over which the flow goes from M1 to M2 (0 < M1 <= M2 <= 1).
double fanno_length_between(double G, double Tt, double M1, double M2,
                            const std::vector<double>& X, double D,
                            double roughness, const std::string& friction_model,
                            double f_multiplier = 1.0);

// Subsonic Mach number at which a stagnation state (Pt, Tt) accelerated
// isentropically carries mass flux G. Returns 1 when G is at or above the
// sonic flux (the inlet itself chokes).
double fanno_inlet_mach(double Pt, double Tt, double G,
                        const std::vector<double>& X);

// Sonic (maximum) isentropic mass flux of the stagnation state [kg/(m^2 s)].
double fanno_sonic_mass_flux(double Pt, double Tt, const std::vector<double>& X);

// Duct of length L fed isentropically from (Pt, Tt) at mass flux G.
FannoDuctResult fanno_duct(double Pt, double Tt, double G,
                           const std::vector<double>& X, double L, double D,
                           double roughness, const std::string& friction_model,
                           double f_multiplier = 1.0);

// The mass flux at which a duct of length L chokes exactly at its exit
// (L* = L), fed isentropically from (Pt, Tt) [kg/(m^2 s)].
double fanno_choked_mass_flux(double Pt, double Tt,
                              const std::vector<double>& X, double L, double D,
                              double roughness,
                              const std::string& friction_model,
                              double f_multiplier = 1.0);

// Mass flux a duct passes from a stagnation state (Pt0, Tt0) against a
// downstream pressure, with its derivatives. The physical inverse of
// fanno_duct, and the form a network residual wants: it rises monotonically
// as P_target falls and SATURATES at the choked flux once the exit chokes,
// so it exists for every P_target (no infeasible region, no barrier).
//
// exit_total selects what P_target is matched against:
//   true  -- the exit STAGNATION pressure (the exit dynamic head is recovered
//            downstream: a diffuser, or a node that carries its own Pt);
//   false -- the exit STATIC pressure (the head is lost in a sudden expansion).
// The network's ChannelElement passes false only where the flow discharges
// into a PressureBoundary whose exit_head_lost is true (an outflow under
// coupling "auto", or "static"). Into a PlenumNode or CombustorNode it passes
// true: those nodes are at rest (Pt = P), so the duct's exit head is
// recovered there, not lost (see "Drive conventions" in docs/API_PYTHON.md).
//
// Below kFannoFlowDriveFloor of drive (Pt0 - P_target):
//   - out.choked is always false below the floor (G < at.G and dG/dP_target < 0).
//   - For every registered viscous friction model with f_multiplier > 0, the
//     duct solves the low-Mach viscous/inertial momentum balance directly in
//     drive (using a C1 unconditionally-monotone continuation for negative
//     cooling acceleration so it never folds or loses Pt0 - P precision,
//     recovering Hagen-Poiseuille as drive -> 0 whenever the incompressible
//     pressure drop at the floor flux satisfies dp_inc(at.G) / floor >=
//     kFannoLowMachDropHi, #1216) and hands off C1 to the compressible kernel
//     at kFannoFlowDriveFloor via a shape-preserving rational cubic
//     y(u) = P(u) / Q(u) on u = low.G / low_1.G (strictly monotone and bounded
//     in [0, at.G] for all r = low_1.G / at.G > 0 and s >= 0, with floor-slope
//     derivatives ds/dtheta via internal central FDs so value and partials
//     hand off continuously at drive = kFannoFlowDriveFloor away from
//     pre-existing compressible branch flips such as #1307).
//     When vanishing length (L -> 0) or f_multiplier -> 0 chokes the duct well
//     below kFannoFlowDriveFloor, the incompressible floor drop fraction
//     chi = dp_inc(at.G) / kFannoFlowDriveFloor falls below the exact Fanno
//     sonic limit (2 / (gamma + 1))^((gamma + 1) / (gamma - 1)) in [0.316, 0.368]
//     (0.3349 for air, gamma = 1.4). Across the chosen binary octave inside that
//     derived bound [kFannoLowMachDropLo = 0.125, kFannoLowMachDropHi = 0.25],
//     a C2 quintic smoothstep blends smoothly into the odd cubic of
//     flow_drive_floor.h so sub-floor choked ducts do not compress their entire
//     ramp into a stiff boundary layer and L -> 0 / f_multiplier -> 0 stay regular.
//     On viscous models, when friction is switched off by the user
//     (f_multiplier -> 0+), the laminar boundary-layer width collapses below
//     float64 resolution and the zero-drive slope diverges as 1 / f_multiplier.
//     A second C2 quintic smoothstep gated on f_multiplier alone across
//     [kFannoLowMachFmultLo, kFannoLowMachFmultHi] blends viscous ducts smoothly
//     onto the same 1 Pa odd cubic so f_multiplier -> 0+ stays regular and
//     agrees with f_multiplier = 0 below the floor (#1385). Because the gate is
//     on f_multiplier alone (not geometry), physical short ducts and ordinary
//     tuners (f_multiplier >= kFannoLowMachFmultHi) stay on the #1216 low-Mach
//     closure bit-for-bit. apply_sub_floor_blend is shared with
//     fanno_rayleigh_channel_flow, which therefore has the same f_multiplier
//     gate below the 1 Pa floor and is unchanged for f_multiplier >=
//     kFannoLowMachFmultHi.
//   - For fixed/frictionless ducts (model == "fixed" or f_multiplier <= 0,
//     where the laminar slope is infinite at zero drive), the flux is blended
//     C1 into the odd cubic of flow_drive_floor.h.
//     Note: pure isentropic flow down to drive = 0 has infinite zero-drive slope
//     and cannot satisfy the #1209/#1216 single-floor finite-slope contract at
//     kFannoFlowDriveFloor = 1 Pa, so f = 0 and viscous f -> 0+ meet on the
//     1 Pa odd cubic below the floor.
// At or below zero drive the flux is 0 (the caller reverses the duct for
// reversed flow), and at exactly zero drive its partials are the branch's
// finite slope there (#1209). M_in and M_exit are the flow's at G there too
// (#1017): M_in from the isentropic inlet at G, M_exit at the floor's
// exit-to-inlet ratio. M_exit_root is the exit Mach of the root actually
// solved -- the floor's below it, M_exit otherwise -- the warm start to pass
// back as M_exit_guess.
struct FannoChannelFlow {
  double G = 0.0;              // mass flux [kg/(m^2 s)], >= 0
  bool choked = false;         // exit at sonic, flux independent of P_target
  double M_in = 0.0;           // inlet Mach
  double M_exit = 0.0;         // exit Mach (1 when choked)
  double M_exit_root = 0.0;    // exit Mach of the solved root (warm start)
  double dG_dPt0 = 0.0;        // [kg/(m^2 s Pa)]
  double dG_dTt0 = 0.0;        // [kg/(m^2 s K)]
  double dG_dP_target = 0.0;   // [kg/(m^2 s Pa)], 0 when choked
  double dG_dTt_exit = 0.0;    // [kg/(m^2 s K)]; 0 from the adiabatic kernel
  // dG/ds [kg/(m^2 s)] along each of dY_directions (Y -> Y + s v, X
  // renormalised); empty when none are passed. Chained by a network element
  // through an orthonormal basis of its feeding node's dY/dx; exact (forward
  // mode along v, #1311/#1310) and linear in v, so a unit vector e_k gives
  // dG/dY_k at fixed others.
  std::vector<double> dG_ddir;
};

// Drive [Pa] below which the compressible Fanno kernels hand off to the
// low-Mach viscous closure (#1216) or odd-cubic floor (flow_drive_floor.h).
constexpr double kFannoFlowDriveFloor = 1.0;

// C2 smoothstep window on chi = dp_inc(at.G) / kFannoFlowDriveFloor, the ratio
// of the incompressible pressure drop required to pass the floor flux at.G to
// the 1 Pa drive floor:
//   - For any unchoked Fanno duct of a real gas (gamma in [1, 5/3]), the exact
//     sonic-limit ratio is (2 / (gamma + 1))^((gamma + 1) / (gamma - 1)) in
//     [0.316, 0.368] (0.3349 for air, gamma = 1.4).
//   - The binary octave [0.125, 0.25] is a chosen window strictly inside that
//     derived sonic bound (upper edge 0.25 < 0.316 so every unchoked real-gas
//     duct and Rayleigh-cooled duct choked by negative acceleration takes
//     weight = 1, recovering exact Hagen-Poiseuille as drive -> 0; lower edge
//     0.125 puts deeply sub-floor choked ducts such as L = 1 um bleed segments,
//     L = 1 nm bypass lead-ins, or f_multiplier -> 0 on weight = 0, pure odd
//     cubic, preventing a stiff sub-floor choking boundary layer).
constexpr double kFannoLowMachDropLo = 0.125;
constexpr double kFannoLowMachDropHi = 0.25;

// C2 smoothstep window on f_multiplier alone below kFannoFlowDriveFloor (#1385):
//   - Gating on f_multiplier alone (a user switch, never geometry) separates
//     "friction switched off" (f_multiplier -> 0+) from physical short ducts
//     (L/D = 1e-4 .. 1e-2) and ordinary friction tuners (f_multiplier = 1e-3 .. 1).
//   - Shared by fanno_channel_flow and fanno_rayleigh_channel_flow through
//     apply_sub_floor_blend: for f_multiplier >= kFannoLowMachFmultHi the
//     sub-floor weight is identically 1.0 (bit-identical to main's #1216
//     closure); for f_multiplier <= kFannoLowMachFmultLo it is 0.0 (pure 1 Pa
//     odd cubic, agreeing with f_multiplier = 0).
//   - Scan of 1-decade windows [Lo, 10*Lo] across [1e-10, 1e-2]:
//       * Metric (a), f = 0 vs f -> 0+ at f_multiplier = 1e-8 across haaland,
//         serghides, colebrook, petukhov (adiabatic drive = 0..0.9 Pa) and
//         Rayleigh (drive = 0.05 Pa, static and heated total exit):
//           - [1e-10, 1e-9] and [1e-9, 1e-8] fail (+48.7% G adiabatic, +258% G
//             Rayleigh, 2.02e7x zero-drive slope).
//           - Lo >= 1e-8 agrees with f = 0 to <= 2.0e-8 (adiabatic) and
//             <= 4.9e-8 (Rayleigh) in G and dG/dP.
//       * Metric (b), bit-identity with main on short ducts (L/D = 1e-4..1e-2)
//         and tuners (f_multiplier = 1e-3..1):
//           - Hi <= 1e-3 is bit-identical to main on all sampled tuners and
//             short ducts (away from the independent small-friction delta band).
//           - [1e-3, 1e-2] fails (-33% G at f_multiplier = 1e-3, drive = 0.3 Pa).
//     Valid plateau: f_multiplier in [1e-8, 1e-3] (1-decade windows [1e-8, 1e-7]
//     through [1e-4, 1e-3]). Shipped [1e-7, 1e-6] sits 10x above the 1e-8 limit
//     and 1000x below realistic tuners (1e-3).
constexpr double kFannoLowMachFmultLo = 1.0e-7;
constexpr double kFannoLowMachFmultHi = 1.0e-6;

// C2 smoothstep window on delta_est, the dimensionless friction entropy rise
// proxy ln(Pt0 / Pt_exit) ~ (dh / (R T)) * f * (L / D), blending the adiabatic
// small-friction entropy solver into the Mach-quadrature Fanno solver (#1385):
//   - Scan across delta_est in [1e-16, 1e-5] over Pt0 = 2e5..1e8 Pa, drive =
//     1..1.5e5 Pa (including P* + 0.001 Pa and choked), L/D = 1e-2..1e4, both
//     exits, and fixed/viscous models:
//       * [1e-16, 1e-15]: raw_flow_fanno throws fanno_length_between (4/5 tests
//         fail; Mi > Me by round-off at P* + 100 Pa: 1.95e-14).
//       * [1e-14, 1e-13]: fanno_choked_mass_flux clamps to G_max.
//       * [1e-13, 1e-12] and [1e-12, 1e-11]: in-window FD noise exceeds 5e-5
//         (direction FD up to 1.2e-4).
//       * [1e-11, 1e-10] through [1e-8, 1e-7]: both solvers agree cleanly
//         (<= 3e-12 in G at 300 Pa..choked, <= 3e-10 at 2 Pa, <= 1.9e-8 at
//         Pt0 = 1e7, L/D = 0.01, drive = 1..1.5 Pa within ~10 ULP of P).
//       * [1e-6, 1e-5]: small_friction_flow O(lam * delta) truncation fails
//         forward fanno_duct consistency near sonic (exit.P off 1.26 Pa,
//         dG/dP * dP/dG_fwd = 0.53).
//     Shipped [1e-11, 1e-10] sits at the conservative lower end of the plateau.
constexpr double kFannoSmallFricLo = 1.0e-11;
constexpr double kFannoSmallFricHi = 1.0e-10;

// Internal finite-difference steps for floor log-slope derivatives
// d(sigma)/dtheta at drive = kFannoFlowDriveFloor (owner-approved exception in
// #1303; #1317 replaces this with exact nested-dual second-order forward mode
// once #1304's DualN<4> tangents land):
//   - sigma = clamp(-dG/dP_target * floor / G, 0, kDriveFloorSigmaMax) uses the
//     exact drive derivative at 1 Pa so dG/dP_target stays C1 across the floor.
//     A two-point value-based secant above the floor breaks C1 at 1 Pa (or
//     reintroduces Pt0 - P cancellation at small steps) and doubles residual
//     solves; a value-only blend (s = 1) breaks C1 whenever sigma(1+) !=
//     sigma_low (choked or cooled ducts).
//   - Because d(sigma)/dtheta is therefore a mixed second partial and the
//     compressible kernel has no second-order path yet, it is differenced
//     internally in C++:
//     * kFannoFloorSigmaDriveStep: 4-point O(h^4) central-difference step
//       fraction around kFannoFlowDriveFloor for Schwarz mixed partials
//       d/dtheta (dG/ddrive) = d/ddrive (dG/dtheta). For ~2e-6 relative
//       derivative noise in Pt0/Tt0/Tt_exit and O(10^2) fifth-derivative
//       curvature near cooling/transition bends, h4* ~ (15/4 * eps / M5)^(1/5)
//       ~ 0.03 cancels O(h^2) curvature without amplifying root-rounding noise.
//     * kFannoFloorSigmaDirScale: multiplier on kFannoDirStep (1e-5 -> 1e-3)
//       for direct directional differentiation of sigma(X) without raw_flow
//       d_ddir noise.
constexpr double kFannoFloorSigmaDriveStep = 0.03;
constexpr double kFannoFloorSigmaDirScale = 100.0;

FannoChannelFlow fanno_channel_flow(double Pt0, double Tt0, const std::vector<double>& X,
                                    double P_target, bool exit_total, double L, double D,
                                    double roughness, const std::string& friction_model,
                                    double f_multiplier = 1.0,
                                    // Previous exit Mach, if any: a warm start
                                    // for the root (the result does not depend
                                    // on it, only the cost).
                                    double M_exit_guess = -1.0,
                                    // Mass-fraction directions for dG_ddir
                                    // (about two length integrals each).
                                    const std::vector<std::vector<double>>& dY_directions = {},
                                    // false: G, choked and the Mach numbers
                                    // only -- the derivative fields are not
                                    // computed (a residual-only evaluation).
                                    bool with_derivatives = true);

// ---------------------------------------------------------------------------
// Fanno-Rayleigh: friction AND heat transfer (#551)
//
// The same constant-area duct with its stagnation temperature changing from
// Tt0 at the inlet to Tt_exit at the exit, linearly in x (a uniform wall heat
// flux per unit length). With Tt(x) the station state is still algebraic in
// (M, Tt), and momentum dP + G du = -(f / 2D) G u dx gives, for a thermally
// perfect gas (cp(T)), exactly
//
//   P_M  + G u_M  = -G a cv (1 - M^2) / (k M^2),   k = cp(T) + M^2 a da/dT
//   P_Tt + G u_Tt =  G T_Tt [R / u + M (da/dT) (1 - 1 / (gamma M^2))],
//                    T_Tt = cp(Tt) / k
//
// so  dM/dx = k M^2 [f u / 2D + C dTt/dx] / (a cv (1 - M^2)),  C the bracket
// above times T_Tt. Heat moves M either way (cooling can stall it), so x is
// the independent variable, and the state marched is zeta = (1 - M^2)^2:
//
//   dzeta/dx = -4 k M^3 [f u / 2D + C dTt/dx] / (a cv),
//
// regular at M = 1. The flow chokes where zeta reaches 0 (friction or thermal
// choking, at the exit or at an interior throat). At Tt_exit = Tt0 it is the
// Fanno flow above, to the march's accuracy (~1e-9, not bit-exact).
//
// The flux is the root on the branch continuous from zero flow (the first
// fall of the exit-pressure excess as G rises), and 0 at or below zero
// drive. A cooled duct's Rayleigh total-pressure gain can outgrow its
// friction: with Reynolds-analogy heat transfer (NTU ~ f L / 2D) it stays
// below half the friction loss, but a SHORT duct with entrance-enhanced heat
// transfer and fully developed friction breaks that (an impingement
// crossflow segment, L/D 1.3: gain 0.019 velocity heads against friction
// 0.015-0.025). At a fixed Tt_exit such a duct's exit Pt rises with its flow,
// no flow matches a pressure drop, and the duct is reported choked at its
// choke flux. Developing-flow friction is the consistent closure for it.
// Where the needed drive peaks and turns back down (a cooled duct at a
// laminar friction range or near the choke), G rises continuously with the
// drive up to the peak and then jumps to the next branch or to the choke.
// That jump is a saddle-node of the model, not of the root choice (#1307):
// below the peak the duct has two subsonic roots (the rising branch's, stable
// between fixed pressures, and the falling branch's) and, where the exit
// pressure at the choke reaches the target, choked flow too. As Tt_exit or L
// moves the peak below the drive, the subsonic roots merge and vanish; no
// continuous choice removes the jump ("prefer choked" would choke every gently
// cooled duct at low drive). The kernel's root is the START-UP CONVENTION: the
// state a slow ramp from rest reaches. A steady solve has no history, so the
// other state is not less likely, only not the start-up one;
// fanno_rayleigh_choked_alternative below reports it. On the issue's duct
// (Pt0 1e5 Pa, Tt0 400 K, L = D = 1 cm, exit total) the fold is at drives of
// a few Pa, the order of the cooling's Pt gain: 7.9x in G at 1.5 Pa, 2.5x at
// 10 Pa. Below the 1 Pa drive floor the closure blends from the floor's state
// (#1216) and inherits its jump. Known limit of the scan: a fold below the cold
// scan's start (e^-7 Gc) is not seen (#1207; one drive in 23020 of a random
// sweep).
// The cold scan (G_guess <= 0) searches a cooled duct's flux brackets for that
// first fall, those whose ends are both positive (#1167, walked in halves
// near the drive, #1206) and those whose ends straddle zero (#1190), halving
// again where its cubic cannot rule out a fold (#1392). G_guess warm-starts the
// root. On a cooled duct only a root within 0.1 % of the guess is taken warm
// (#1227), and it is checked by the same scan run up to the warm bracket's
// lower end (#1191), so a guess near a LATER fall (the needed drive rising
// again after a fold's valley) returns the first fall. The two scans place
// their brackets differently (from the choke, from the warm bracket); they
// agree on random cooled-duct sweeps except within ~1e-5 of a fold's peak
// drive (the root's rounding). A cooled warm
// bracket with an end whose excess is within the march's rounding noise of
// zero (1e-13 Pt0) has no sign there and goes the cold way (#1221).

struct FannoRayleighMarch {
  double M_in = 0.0;       // inlet Mach
  double M_exit = 0.0;     // exit Mach (1 where zeta <= 0)
  double zeta_min = 1.0;   // smallest (1 - M^2)^2 along the duct; <= 0: choked
  // zeta at the smoothed interior peak (= zeta_min without one). A diagnostic
  // of this forward march: the throat's choke relation is the sonic singular
  // point since #1334.
  double zeta_peak = 1.0;
  double P_exit = 0.0;     // exit static pressure [Pa]
  double Pt_exit = 0.0;    // exit stagnation pressure [Pa]
  double T_exit = 0.0;     // exit static temperature [K]
};

// March a duct at mass flux G from an isentropic inlet at (Pt0, Tt0) with the
// stagnation temperature rising linearly to Tt_exit.
FannoRayleighMarch fanno_rayleigh_march(double G, double Pt0, double Tt0, double Tt_exit,
                                        const std::vector<double>& X, double L, double D,
                                        double roughness, const std::string& friction_model,
                                        double f_multiplier = 1.0);

// The mass flux at which the heated (or cooled) duct chokes [kg/(m^2 s)].
double fanno_rayleigh_choked_mass_flux(double Pt0, double Tt0, double Tt_exit,
                                       const std::vector<double>& X, double L, double D,
                                       double roughness, const std::string& friction_model,
                                       double f_multiplier = 1.0);

// Choked flow as the other admissible state at a drive (#1307). A cooled
// duct's needed drive can rise from zero flow to a peak and fall back (the
// Rayleigh Pt gain), so at one drive it can have a subsonic root AND choked
// flow: the duct is bistable (a saddle-node fold, not a selection rule).
// fanno_rayleigh_channel_flow returns the start-up root, the first stable
// one reached by a slow ramp from rest (see above); this says whether choked
// flow would also hold. Choked flow is admissible when the exit pressure at
// the choked flux (static, or total if exit_total) is at or above P_target:
// the exit is then under-expanded against it, read as the channel flow's
// polish reads it (tau's march at G*, main's grid where tau is choked there).
// One choke solve and one or two marches,
// about the cost of a cold call; meant for reporting a solution, not for a
// residual. The verdict is exact for the boundary values given (Tt_exit
// held): in a network the end states move with the flow, so it says nothing
// about whether the network has a choked solution. With no forward drive
// (Pt0 <= P_target) it is not admissible, G 0 and exit_margin NaN. Below
// kFannoFlowDriveFloor the channel flow's G is the low-Mach blend, not a
// root, so a subsonic G compared with this one is only a root above it.
//
// pressure_gain (#1406): with no forward drive, whether forward flow exists
// all the same. With Tt_exit held below Tt0, cooling raises the total
// pressure (Rayleigh), and on a strongly cooled duct the exit pressure at a
// forward flux can rise above Pt0 (up to 1.25 Pt0 on #1406's ducts). The
// channel flow returns no flow there, by decision: that branch has
// dG/dP_target > 0, a negative resistance, statically unstable between two
// plenums. This flag names the regime: true where P_target >= Pt0 and some
// forward flux up to G* has an exit pressure (total if exit_total, else
// static) at or above P_target. Always false with a forward drive, and for
// Tt_exit >= Tt0 (heat and friction only lower the total pressure).
struct FannoChokedAlternative {
  bool admissible = false;   // exit pressure at the choked flux >= P_target
  double G = 0.0;            // choked mass flux [kg/(m^2 s)]
  double exit_margin = 0.0;  // that exit pressure minus P_target [Pa]; NaN if not evaluated
  bool pressure_gain = false;  // no forward drive, yet a forward flow reaches P_target (#1406)
};

FannoChokedAlternative fanno_rayleigh_choked_alternative(
    double Pt0, double Tt0, double Tt_exit, const std::vector<double>& X, double P_target,
    bool exit_total, double L, double D, double roughness, const std::string& friction_model,
    double f_multiplier = 1.0);

// fanno_channel_flow with heat: same contract and fields, plus dG_dTt_exit.
// G_guess (the previous flux, if any) only warm-starts the root (see the
// cooled-duct check above).
FannoChannelFlow fanno_rayleigh_channel_flow(
    double Pt0, double Tt0, double Tt_exit, const std::vector<double>& X, double P_target,
    bool exit_total, double L, double D, double roughness, const std::string& friction_model,
    double f_multiplier = 1.0, double G_guess = -1.0,
    const std::vector<std::vector<double>>& dY_directions = {}, bool with_derivatives = true);

}  // namespace combaero
