#pragma once

// Momentum of side streams joining a channel, compressible (#465, #471).
//
// A stream that enters a channel brings mass, and only the streamwise part of
// its momentum. The channel flow must make up the rest, which costs static
// pressure. Over one injection station of constant cross-section A, flow m_a
// arriving and m_b leaving, the impulse balance is exact for compressible
// flow:
//
//   P_a A + m_a u_a + J = P_b A + m_b u_b,    u = m / (rho A)
//
// with J the side streams' streamwise momentum (zero for normal injection).
// Density is each station's own (static P, T); nothing here assumes it
// constant. At low Mach it reduces to Florschuetz, Truman and Metzger's
// (1981) P + G^2/rho = const.

#include <vector>

namespace combaero {

// ---------------------------------------------------------------
// One station, half at a time: merge AND bleed (#471)
// ---------------------------------------------------------------
//
// A station is a node where a side stream joins (merge) or leaves (bleed) a
// channel of cross-section A. m_a and m_b are the channel flows on its two
// sides, signed along the channel's geometric direction (m_a on the a side,
// flowing towards b when positive); the side streams take m_a - m_b, and
// m_leaving is the sum of those that LEAVE. With streams of both kinds, m_in
// and m_out their sums (>= 0), it is
//
//   m_leaving = max(m_a - m_b, 0) + min(m_in, m_out)
//
// which is m_out wherever the mass balance holds, and with one kind (m_in or
// m_out 0, the defaults) the channel's own difference.
// With a leaving stream's AXIAL velocity written as u_s = kappa * u_in,
// u_in the mass-weighted mean signed velocity of the streams ARRIVING along
// the channel, momentum over the station gives the static-pressure DROP
//
//   dP = P_a - P_b = (m_b^2 - m_a^2 + kappa m_leaving M_in / A_in) / (rho A^2)
//
//   A_in = max(m_a, 0) + max(-m_b, 0)       (the arriving mass flow)
//   M_in = max(m_a, 0)^2 - max(-m_b, 0)^2   (its signed momentum, x rho A)
//   M_in / A_in = max(m_a, 0) - max(-m_b, 0),  0 when nothing arrives
//
// at the station node's own density (#1178). By case, for one side stream
// that leaves:
//
//   forward  (m_a, m_b >= 0)   kappa (m_a - m_b) m_a: u_s = kappa u_a, Bassett's
//   reversed (m_a, m_b <= 0)   kappa (m_a - m_b) m_b: the mirror, m_b arrives
//   meeting  (m_a > 0 > m_b)   kappa (m_a^2 - m_b^2): the arriving streams'
//                              mass-weighted mean. Bassett's data are for a
//                              DIVIDING flow; a meeting bleed is extrapolated
//   leaving  (m_a < 0 < m_b)   0: nothing arrives (a side stream feeds both)
//
// so the drop is mirror symmetric, dP(m_a, m_b) = -dP(-m_b, -m_a), for every
// kappa, and C0 across every sign change (its slope jumps at m_a = 0 and at
// m_b = 0 when kappa != 0). Before #1178 the term was kappa m_a (m_a - m_b)
// for every sign: in reversed flow it followed the LEAVING stream, kappa
// (m_a - m_b)^2 / (rho A^2) more static rise along the flow. The momentum flux
// m u = m^2/(rho A) is positive whichever way the gas moves, so the m^2 terms
// hold for reversed flow and for a station the flow leaves both ways (#815).
// An m|m| form, used until #815, flipped the sign of the drop for reversed
// flow: a merge in a reversed chain RAISED the static pressure along the flow,
// and a split station had no physical root.
//
// A side stream that enters brings none of the channel's axial momentum, whatever the kappa
// (#1184): Florschuetz's P + G^2/rho = const, the #465 impingement term. So a
// hole that turns round takes the other coefficient with it. Until #1184 the
// station kept its own: gas entering a bleed station pushed the channel flow
// along, and gas leaving an impingement gap (kappa = 0) left its momentum in
// it, whose total pressure then rose along the flow. C0 where a side stream
// turns round (its slope jumps by kappa s). A smooth onset over a fraction 1e-4 to 3e-2 of the
// arriving flow was scanned on 540 rigs, arrays, liners and bleed chains: 497
// to 499 solved, 498 without it, within 5 % of the evaluations. Not worth a
// constant.
//
// Every side stream counts by what it does: with a jet and a bleed at one node
// the net flow m_a - m_b hides
// the momentum the bleed takes, 16 to 20 % of the dynamic head at 12 % of the
// flow in and out (#1609). The bleed draws from the arriving flow, as if it
// lay ahead of the jet.
//
//   kappa = 0     a stream that leaves without axial momentum.
//   kappa = 0.75  bleed through the wall: Bassett, Winterbone & Pearson (2001)
//                 separating straight-run coefficient K2/K5, Eq. (15),
//                 K = q^2 - 1.5 q + 0.5 (q = m_b/m_a), theta- and
//                 psi-independent, rated excellent against their data. The
//                 station reproduces it for EVERY q exactly at kappa = 0.75:
//                 (Pt_a - Pt_b)/(rho u_a^2 / 2) = 2(1-q)(kappa - (1+q)/2).
//
// A network segment between two stations carries HALF of each, so every node
// sits at the middle of its station (the centred scheme of #465). This drop
// has both flows at the node's own density: exact incompressible, and too
// small by about gamma M^2 where the gas is not, however fine the chain (3.9 %
// at Mach 0.21, #1650). The segments therefore take from it only what jets and
// bleeds carry (kappa's part) and close each end by chamber_merge_face_state,
// every density at its own static pressure.
//
// The node's own momentum flux is the mean of its two ends', (m_a^2 + m_b^2) / 2.
// Where the gas parts, m_a < 0 < m_b, that left each stream a dynamic head that
// nobody had paid, and it is (m_a^2 + m_b^2 + m_a m_b) / 2 instead (#1655): the
// one value for which the two streams' total pressure, by flow in the mean, is
// the node's static (equal sections, low Mach number). So a side stream that
// parts leaves without a loss of its own, as gas from a reservoir does. The same
// value comes from the trapezoid rule on either side of the point where the gas
// stands still. Compressible it loses 0.35 M^2 of a head, incompressible it
// gains 0.7 M^2. Continuous where one flow stops, with a corner in that flow.
// Bassett, Winterbone & Pearson's (2001) measured branch-to-leg loss K4 (Fig. 8,
// 90 degrees, equal areas; eight points between a quarter and three quarters of
// the flow), the feed's own head lost at the node: 0.148 RMS and +0.04 in the
// mean, 0.209 and -0.17 before. Cross-source accuracy. A sharp tee loses more:
// Idelchik's diagram 7-29 adds 0.3 (welded) or 1.5 (threaded) heads of a leg.
// Where the streams meet, m_a > 0 > m_b, the mean of the ends stays: by flow they
// lose |m_a m_b| / (2 rho A^2) in the mean, never gain.
constexpr double STATION_KAPPA_MERGE_NORMAL = 0.0;
constexpr double STATION_KAPPA_BLEED_BASSETT = 0.75;

struct StationHalfDrop {
  double dP = 0.0;      // half the station's static-pressure drop [Pa]
  double d_dm_a = 0.0;  // [Pa/(kg/s)]
  double d_dm_b = 0.0;  // [Pa/(kg/s)]
  double d_dP = 0.0;    // d/d(station static P) [-]
  double d_dT = 0.0;    // d/d(station T) [Pa/K]
  double d_dm_in = 0.0;   // d/d(m_in) [Pa/(kg/s)]
  double d_dm_out = 0.0;  // d/d(m_out) [Pa/(kg/s)]
  // d/d(mass fractions Y_k) of the gas at fixed (P, T) [Pa per unit mass
  // fraction], one entry per species (#1146). The drop is ~ 1/rho, and
  // rho = P MW / (R_u T), so d/dX_j = -dP W_j / MW, mapped onto the solver's
  // mass fractions by mole_gradient_to_mass. Zero (all entries) where the
  // drop is.
  std::vector<double> d_dY;
};

// The flow m >= 0 whose impulse m^2 / (rho A^2) over the node's static is the
// station's: from the signed flows at its from- and its to-side.
struct StationImpulseFlow {
  double m = 0.0;       // [kg/s]
  double d_dm_a = 0.0;  // [-]
  double d_dm_b = 0.0;  // [-]
};

StationImpulseFlow station_impulse_flow(double m_a, double m_b);

StationHalfDrop station_half_drop(double m_a, double m_b, double P, double T,
                                  const std::vector<double>& X, double area,
                                  double kappa, double m_in = 0.0, double m_out = 0.0);

// Entry from a reservoir (Pt) into a duct, static at the entry node:
//   dP = (1 + K_in) max(m, 0)^2 / (2 rho A^2)
// the dynamic head plus the entry loss (K_in = 0.5 sharp, ~0 well rounded).
// Reversed (m < 0) the duct discharges INTO the reservoir: static continuity,
// the dynamic head lost, the segment's own convention at an exit into a
// plenum. So 0, not the mirrored m|m| that charged the outflow (1 + K_in)
// dynamic heads of static drop (#705). C1 through m = 0.
// Area change over a duct segment between two static ends (#812), Bernoulli:
//   dP = P_from - P_to = m^2 / (2 rho) (1 / A_to^2 - 1 / A_from^2)
// even in m (lossless; friction is the segment's own), at the density of the
// gas the segment carries. Zero, with zero partials, for A_from == A_to.
// Derivative in d_dm_a.
StationHalfDrop segment_area_change_drop(double m, double P, double T,
                                         const std::vector<double>& X, double area_from,
                                         double area_to);

StationHalfDrop channel_entry_drop(double m, double P, double T,
                                   const std::vector<double>& X, double area,
                                   double K_in);

// The same entry with the gas's own compressible states (#1650): what it needs
// to stand at static P moving at m >= 0, from rest at stagnation temperature
// Tt, plus K_in dynamic heads lost,
//   dP = Pt(P, Tt, m / A) - P + K_in m^2 / (2 rho A^2),
// rho at the moving static state, Pt by entropy (chamber_static_state). At
// Mach M it is above channel_entry_drop's head by about M^2 / 4 of it. Rises
// with m at any Mach number: past Mach 1 it is the state's own Pt, not the
// chamber closure's continuation, so one drive has one flow. Zero at m <= 0,
// C1 there. Partials analytic, d_dT by Tt.
StationHalfDrop channel_entry_head(double m, double P, double Tt,
                                   const std::vector<double>& X, double area,
                                   double K_in);

// Friction in a duct of constant section, from the static P at the end the gas
// leaves by back to the one it enters by (#1659), compressible and adiabatic:
// rho dP + G^2 dln(rho^-1) = -(f / 2D) G^2 dx integrates to
//   int_P^(P + dP) rho dp - G^2 ln(rho_in / rho_out) = phi,
//   phi = int (f / 2D) G^2 dx   [kg^2 / (m^4 s^2)],
// rho(p) the moving gas's at stagnation temperature Tt. phi holds the friction
// alone, dP what the gas gains in speed too: friction's own acceleration, which
// a drop phi / rho leaves out (18 % too much flow at Mach 1 for f L / D 1.3).
// The Fanno line for any friction that goes as G^2 / rho with a factor the
// density leaves alone (a rib or pin correlation's). Unique and smooth for P at or
// above the flow's sonic pressure, where a duct's exit is; dP rises as sqrt(phi)
// from there. The integral by 8-point Gauss, a panel per factor 2 in p.
// Partials analytic; d_dm at a fixed phi. m >= 0, along the duct; a P below the
// sonic pressure is not refused, but no duct has such an exit.
struct FrictionRise {
  double dP = 0.0;      // P_in - P_out, both static [Pa]
  double d_dm = 0.0;    // [Pa/(kg/s)]
  double d_dP = 0.0;    // d/d(P_out) [-]
  double d_dT = 0.0;    // d/d(Tt) [Pa/K]
  double d_dphi = 0.0;  // [m^3/kg]
  std::vector<double> d_dY;  // [Pa per unit mass fraction]
};

FrictionRise duct_friction_rise(double m, double P, double Tt, const std::vector<double>& X,
                                double area, double phi);

// The same duct with wall heat in its momentum (#1665) and a section that
// changes along it (#1678): stagnation temperature Tt_in and section area_in
// where the gas enters, Tt_out and area_out where it leaves, both linear between
// as the smooth duct's kernel has the temperature (fanno_rayleigh_channel_flow).
// From the outlet's static P back, at each of phi.size() stations the friction
// there, at one Tt and section (duct_friction_rise), and between two of them the
// heat as a jump at constant impulse (chamber_merge_face_state), with half the
// change of section, at constant total pressure, on either side of it. phi[k]:
// the whole duct's phi with the friction factor and the section at station k,
// duct_march_station(k, phi.size() - 1) of the way, 1 (the outlet) at k = 0 and 0
// at the last. From its two ends' alone, linear between, the friction of 300
// ducts heated or cooled between 280 and 1800 K was up to 11 % off, where Re
// passes the transition; station by station 0.4 % (#1652).
// Tt_in == Tt_out in one section is duct_friction_rise at their mean.
//
// A heated flow is fastest at the outlet. A cooled one can be sonic ahead of it,
// where cooling slows the gas more than friction speeds it up; further up it has
// no subsonic state. Where a cell's friction does not make up for what its heat
// took too much, the static is held at the sonic one, the pressure left
// over is lost there, and ``choked`` says so. It takes more heat than a wall of
// that friction gives (Reynolds analogy): 1 of 120 random cooled ducts within it.
//
// Along a widening duct the section counts less and less against the friction
// (1 / A against 1 / D), so the Mach number falls first and rises later: it can be
// sonic at either end, never between, unless it is cooled. Where the inlet is the
// faster end, a march from a lower pressure comes to Mach 1 before it. The static
// is then held, and the friction of a cell counts only by what it has over what
// the section and the heat took too much. So the inlet's total pressure is the
// throat's own, and the pressure needed is continuous in the flow and rises with
// it on both sides of the choke (but for ducts cooled beyond the analogy).
struct MarchRise {
  double dP = 0.0;         // P_in - P_out, both static [Pa]
  double dP_section = 0.0; // the part of it the changing section takes [Pa]
  double d_dm = 0.0;       // [Pa/(kg/s)]
  double d_dP = 0.0;       // d/d(P_out) [-]
  double d_dT_in = 0.0;    // [Pa/K]
  double d_dT_out = 0.0;   // [Pa/K]
  std::vector<double> d_dphi;  // by phi[k] [m^3/kg]
  std::vector<double> d_dY;  // [Pa per unit mass fraction]
  bool choked = false;     // ahead of the outlet, or at a widening duct's inlet
};

// Error of the flow against 200 steps, in %, by steps; random ducts of f L / 2D
// 0.1 to 50 at pressure ratios 1.02 to 8, heat within the Reynolds analogy:
//   steps              4       8       16      32
//   heated,  max of 120  0.15    0.044   0.012   0.003
//   cooled,  max of 118  0.16    0.058   0.015   0.004
// Second order, no plateau: 8 is where the largest is a tenth of a percent, at
// 1 ms a call. Near the analogy a few are worse, 5 of 130 by more than 0.5 %, the
// worst by 1.6 %: friction and cooling almost balance there. Sonic inside, cooled at or past the analogy (1 of 119 in it), it is
// first order: up to 3 % at 8, and the inlet's static then 17 to 19 % off.
// Tapers of area 0.5 to 2 (#1678), against one-dimensional flow integrated on its
// own: 300 random ones of L/D 2 to 80, median 0.03 %, largest 0.64 % at 8 steps.
constexpr int DUCT_MARCH_CELLS = 8;

// Station k of cells + 1, 1 at the outlet (k = 0) to 0 at the inlet. Fine at both
// ends, r^2 (3 - 2 r) of the way back at r = k / cells: next to Mach 1 the static
// leaves P* as the root of the distance, and that is at the outlet of a heated
// duct and can be at the inlet of a cooled one.
double duct_march_station(int k, int cells);

MarchRise duct_march_rise(double m, double P, double Tt_in, double Tt_out,
                          const std::vector<double>& X, double area_in, double area_out,
                          const std::vector<double>& phi);

// ---------------------------------------------------------------
// Merge chamber: main inlet + side streams -> one outlet (#471)
// ---------------------------------------------------------------
//
// Constant-area control volume of area A, axis = the outlet direction. The
// chamber node carries the outlet state: static P and the STAGNATION T (#578);
// the outlet's static T comes from chamber_static_state, as in the chamber's
// own closure (#576). The main stream arrives along the axis at the MAIN FACE
// with stagnation Tt_main; the face's static (P_f, T_f) solve
//
//   P_f + m_main^2 R T_f / (P_f A^2) = P + m_out^2 / (rho A^2) - J / A
//   h(Tt_main) = h(T_f) + u_f^2 / 2,   u_f = m_main R T_f / (P_f A)
//
// for P_f on its SUBSONIC root, up to Mach 1 (#1581), with analytic
// sensitivities from the implicit function theorem.
// Pt_face = P_f exp((s(Tt_main) - s(T_f)) / R), the same entropy-based closure
// as the chamber itself (#357). No
// loss coefficient: the stagnation-pressure loss of mixing follows from
// momentum; transverse momentum is reacted by the walls. With no side streams
// (m_out = m_main, J = 0, Tt = Tt_main) the face IS the chamber.
//
// When the impulse cannot be carried subsonically (the main stream would
// have to choke at the face) `choked` is set and the result is a bound that
// goes on from the state at Mach 1, not a solution: P_f stays the part of the
// impulse it is there, 1 / (1 + gamma*), and Pt_f falls on along its slope
// there, Pt* / P*, so one Pt never has two impulses. The solver refuses a
// converged one (#1563).
//
// Pt_f is as smooth as the impulse: d ln Pt_f = (dPi - u_f dG) / P_f at fixed
// Tt_main and gas, Pi the impulse per area. P_f leaves Mach 1 as a square root.
struct MergeFaceState {
  double P_face = 0.0;   // [Pa]
  double Pt_face = 0.0;  // [Pa]
  double M_face = 0.0;   // [-]; choked: the least impulse at Mach 1 over the one there is
  bool choked = false;
  bool outlet_past_sonic = false;  // P below the outlet's sonic one (outlet_subsonic)
  // d/d(m_main, m_out, J, P, Tt, Tt_main), all analytic; the dT/dT_main
  // field suffixes name the stagnation temperatures Tt and Tt_main (implicit function
  // theorem through the static-state solves, #578).
  double dPf_dm_main = 0.0, dPf_dm_out = 0.0, dPf_dJ = 0.0;
  double dPf_dP = 0.0, dPf_dT = 0.0, dPf_dT_main = 0.0;
  double dPtf_dm_main = 0.0, dPtf_dm_out = 0.0, dPtf_dJ = 0.0;
  double dPtf_dP = 0.0, dPtf_dT = 0.0, dPtf_dT_main = 0.0;
  // Gradients in the MASS fractions of the chamber (outlet) gas and of the
  // main stream (#743), one entry per species.
  std::vector<double> dPf_dY, dPf_dY_main, dPtf_dY, dPtf_dY_main;
};

//
// incompressible (#588): the low-Mach limit. Both densities are taken at the
// chamber pressure and the stagnation temperatures (rho = P / (R Tt)), so the
// impulse is linear in P_f and there is no root to choose and nothing to
// choke:
//   P_f  = P + m_out^2 / (rho A^2) - J / A - m_main^2 / (rho_main A^2)
//   Pt_f = P_f + m_main^2 / (2 rho_main A^2)
//
// outlet_subsonic: for an outlet whose static P alone is known, a crossflow
// station (#1650). A chamber's P answers to its own closure; a station's enters
// only here, and P + rho u^2 has the same value at a second, supersonic P: at
// fixed Tt and G its slope is d(P + rho u^2) = -rho T ds, zero at Mach 1. Fast
// chains ended there with success. Below the sonic P* the impulse is therefore
// continued as P (1 + gamma*): the static keeps the part of it that it has at
// Mach 1, as in the choked face, so one balance has one P. The two undo each
// other: with one flow and one gas P_f = P through Mach 1, slope 1. (Mirrored
// about P*, as the chamber's closure, the impulse is flat there and the face
// choked: P_f stood still while P fell, and a third of the fast chains with a
// solution did not solve.) Its slope steps at P*. A root below
// (`outlet_past_sonic`) is no solution: the station cannot carry its flow.
MergeFaceState chamber_merge_face_state(double m_main, double Tt_main,
                                        const std::vector<double>& X_main,
                                        double m_out, double P, double Tt,
                                        const std::vector<double>& X,
                                        double side_momentum, double area,
                                        bool incompressible = false,
                                        bool outlet_subsonic = false);

// Streamwise impulse of a jet discharged from stagnation (Pt, Tt) into static
// P, per unit cos(theta): J = m w.
//   unchoked: w = u_is, the isentropic velocity to P (variable cp);
//   choked (P < P*): w = u* + (P* - P) / (rho* u*), the sonic jet's momentum
//                    plus its pressure thrust on the vena-contracta area.
// Cd does not enter: it sets the area, not the jet velocity. w is C1 across
// choking. P >= Pt gives w = 0 (no outflow to carry momentum). The partials
// are analytic on the variable-cp isentrope (#816; they were central
// differences, about 1% off once choked).
struct JetImpulse {
  double J = 0.0;       // [N]
  double dJ_dm = 0.0;   // = w [m/s]
  double dJ_dPt = 0.0, dJ_dTt = 0.0, dJ_dP = 0.0;
  // d/d(mass fractions Y_k) of the jet's gas at fixed (Pt, Tt, P) [N per
  // unit mass fraction], one per species, both branches analytic (#1146).
  std::vector<double> dJ_dY;
  bool choked = false;
};

JetImpulse jet_impulse(double m, double Pt, double Tt, double P,
                       const std::vector<double>& X);

// ---------------------------------------------------------------
// Supply-side crossflow ratio of a duct-fed hole (#471)
// ---------------------------------------------------------------
//
// McGreehan & Schotsch (1988) correlate a hole fed from a duct on U1/Vi:
//   U1 : the duct's tangential (approach) velocity at the hole,
//        (m_a + m_b) / (2 rho A) -- the mean of the flows arriving at and
//        leaving the hole's station, the same mean the bleed station uses;
//   Vi : the IDEAL jet velocity built from the duct's STATIC state (their
//        caution, extraction item 22: "not the total pressure based on the
//        tangential velocity") -- the isentropic velocity from (P, T) to the
//        discharge static P_down, jet_impulse's w with the static state as
//        its stagnation.
// Vi is held above VI_FLOOR (sqrt(Vi^2 + floor^2)) so a vanishing drive gives
// a large, finite ratio rather than a division by zero; the correlation's own
// regularisation handles U1/Vi -> 0.
constexpr double CROSSFLOW_VI_FLOOR = 0.1;  // [m/s]

struct CrossflowRatio {
  double U1_over_Vi = 0.0;
  double U1 = 0.0, Vi = 0.0;  // [m/s]
  double d_dm_a = 0.0, d_dm_b = 0.0;   // [1/(kg/s)]
  double d_dP = 0.0, d_dT = 0.0;       // duct station static P [1/Pa], T [1/K]
  double d_dP_down = 0.0;              // discharge static [1/Pa]
  // d/d(mass fractions) of the duct's gas at fixed (P, T), one per species.
  std::vector<double> d_dY;
};

CrossflowRatio crossflow_velocity_ratio(double m_a, double m_b, double P,
                                        double T, const std::vector<double>& X,
                                        double P_down, double area);

}  // namespace combaero
