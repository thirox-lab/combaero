#ifndef HEAT_TRANSFER_H
#define HEAT_TRANSFER_H

#include <array>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "correlation_status.h"

// -------------------------------------------------------------
// Heat Transfer Correlations for Forced Convection
// -------------------------------------------------------------
// All Nusselt correlations return Nu [-], from which:
//   h = Nu * k / L   [W/(m^2*K)]
// where k is thermal conductivity [W/(m*K)] and L is characteristic length [m].
//
// For channel flow: L = D (diameter)
// For flat plate: L = x (distance from leading edge) or plate length
//
// References:
// - Dittus-Boelter (1930): Univ. California Publ. Eng., 2, 443
// - Gnielinski (1976): Int. Chem. Eng., 16, 359
// - Sieder-Tate (1936): Ind. Eng. Chem., 28, 1429
// - Petukhov (1970): Advances in Heat Transfer, 6, 503

// -------------------------------------------------------------
// Internal Flow (Channel/Duct)
// -------------------------------------------------------------

// Dittus-Boelter correlation (1930)
// Nu = 0.023 * Re^0.8 * Pr^n
// where n = 0.4 for heating (fluid being heated)
//       n = 0.3 for cooling (fluid being cooled)
//
// Valid for:
//   - Fully developed turbulent flow
//   - Re > 10,000
//   - 0.6 < Pr < 160
//   - L/D > 10 (entrance effects negligible)
//
namespace combaero {

namespace dittus_boelter {
constexpr double coeff_outer = 0.023;
constexpr double coeff_reynolds_exp = 0.8;
constexpr double coeff_prandtl_heating_exp = 0.4;
constexpr double coeff_prandtl_cooling_exp = 0.3;
} // namespace dittus_boelter
// Parameters:
//   Re      : Reynolds number [-]
//   Pr      : Prandtl number [-]
//   heating : true if fluid is being heated, false if cooled
//   status  : if non-null, set to Extrapolated when Re or Pr is outside the
//             validated range; no warning is emitted in that case
double nusselt_dittus_boelter(double Re, double Pr, bool heating = true,
                              CorrelationStatus *status = nullptr);

// Gnielinski correlation (1976)
// Nu = (f/8) * (Re - 1000) * Pr / (1 + 12.7 * sqrt(f/8) * (Pr^(2/3) - 1))
//
// More accurate than Dittus-Boelter, especially in transition region.
// Valid for:
//   - 2300 < Re < 5x10^6
//   - 0.5 < Pr < 2000
//
// Parameters:
//   Re     : Reynolds number [-]
//   Pr     : Prandtl number [-]
//   f      : Darcy friction factor [-] (use friction_colebrook or similar)
//   status : if non-null, set to Extrapolated when Re or Pr is outside the
//            validated range; no warning is emitted in that case.
//            Below Re=2300 a C1-smooth Hermite blend to laminar Nu is used
//            (the raw formula goes negative at Re<1000).
namespace gnielinski {
constexpr double coeff_prandtl_factor = 12.7;  // 12.7 * sqrt(f/8) * (Pr^(2/3) - 1)
constexpr double coeff_re_offset      = 1000.0; // (Re - 1000) in numerator
// C1 Hermite blend to laminar Nu between these two Re (the raw formula goes
// negative below Re 1000); constant laminar Nu below the lower one.
constexpr double blend_re_laminar     = 1000.0;
constexpr double blend_re_turbulent   = 2300.0;
} // namespace gnielinski
double nusselt_gnielinski(double Re, double Pr, double f,
                          CorrelationStatus *status = nullptr);

// Gnielinski with automatic friction factor (smooth pipe)
// Uses Petukhov friction correlation: f = (0.790*ln(Re) - 1.64)^(-2), held
// below Re 3000 by the C1 friction_petukhov_clamped (friction.h).
double nusselt_gnielinski(double Re, double Pr,
                          CorrelationStatus *status = nullptr);

// Gnielinski's value and its EXACT Re- and Pr-derivatives, for solver Jacobians. Pure
// arithmetic -- no warnings, no status. `df_dRe` is the slope of the friction
// passed in: 0 for a fixed f (the three-argument form), the clamped-Petukhov
// slope for the smooth-pipe form. Re <= blend_re_laminar returns the laminar
// value with zero slope, as nusselt_gnielinski does.
struct NuAndDerivative {
  double Nu = 0.0;
  double dNu_dRe = 0.0;
  double dNu_dPr = 0.0;  // at fixed Re and f
};
NuAndDerivative nusselt_gnielinski_with_derivative(double Re, double Pr,
                                                   double f,
                                                   double df_dRe = 0.0);
// Smooth-pipe form: friction_petukhov_clamped(Re) and its slope.
NuAndDerivative nusselt_gnielinski_smooth_with_derivative(double Re,
                                                          double Pr);

// -------------------------------------------------------------
// Channel regime transitions (#448)
// -------------------------------------------------------------
// The channel paths (nusselt_circular_channel, htc_circular_channel,
// channel_smooth) used to switch regime with hard ifs, so Nu jumped +78% and
// f +64% at Re 2300, and rough-pipe friction up to +18% at Re 4000. Each
// switch is now a C1 smoothstep in Re over a band, and each regime is EXACT
// outside its band:
//
//   laminar   -> turbulent : [laminar_end, turbulent_start] = [2300, 3000]
//                            (2300 is the classical transition; 3000 is the
//                            bottom of Petukhov's stated validity)
//   smooth    -> rough     : [turbulent_start, rough_full]  = [3000, 4000]
//                            (Colebrook from 4000, as before)
//
// Laminar Nu and f stay exact below 2300, turbulent above 3000 (smooth) or
// 4000 (rough): only the bands, where no correlation claims validity, move.
namespace channel_transition {
constexpr double laminar_end = 2300.0;
constexpr double turbulent_start = 3000.0;
constexpr double rough_full = 4000.0;
}  // namespace channel_transition

// Turbulent-only Nusselt correlations (Dittus-Boelter, Sieder-Tate, Petukhov)
// claim Re >= 1e4. Between laminar_end and 1e4 the channel paths use the
// transition interpolation of the VDI Heat Atlas (Gnielinski, G1 sec. 4.2):
//   Nu = (1 - g) Nu_lam + g Nu_turb(1e4),  g = (Re - 2300) / (1e4 - 2300),
// linear in Re, exact at both ends (they threw there before, #481). Gnielinski
// keeps its own transition above.
namespace vdi_transition {
constexpr double re_laminar = channel_transition::laminar_end;
constexpr double re_turbulent = 1.0e4;
}  // namespace vdi_transition

struct FrictionAndDerivative {
  double f = 0.0;       // Darcy friction factor
  double df_dRe = 0.0;  // exact
};
// Turbulent Darcy friction: clamped Petukhov for a smooth wall; for e_D > 0
// blended C1 into Colebrook over [turbulent_start, rough_full].
FrictionAndDerivative friction_turbulent_and_derivative(double Re, double e_D);
// Channel Darcy friction across all Re > 0: 64/Re, blended C1 into
// friction_turbulent_and_derivative over [laminar_end, turbulent_start].
// Re <= 0 returns 0 (no flow).
FrictionAndDerivative friction_channel_and_derivative(double Re, double e_D);
// Channel Nu for the gnielinski branch: Nu_laminar below laminar_end,
// Gnielinski at friction (f_turb, df_turb_dRe) above turbulent_start, C1
// between. f_turb is the TURBULENT friction (multiplier applied), never the
// laminar-blended one.
NuAndDerivative nusselt_channel_gnielinski_and_derivative(
    double Re, double Pr, double f_turb, double df_turb_dRe, double Nu_laminar);

// Sieder-Tate correlation (1936)
// Nu = 0.027 * Re^0.8 * Pr^(1/3) * (mu_bulk / mu_wall)^0.14
//
// Accounts for viscosity variation between bulk and wall temperatures.
// Valid for:
//   - Re > 10,000
//   - 0.7 < Pr < 16,700
//   - L/D > 10
//
// Parameters:
//   Re       : Reynolds number at bulk temperature [-]
//   Pr       : Prandtl number at bulk temperature [-]
//   mu_ratio : mu_bulk / mu_wall [-] (typically 0.5-2.0)
//   status   : if non-null, set to Extrapolated when Re or Pr is outside the
//              validated range; no warning is emitted in that case
namespace sieder_tate {
constexpr double coeff_outer       = 0.027;
constexpr double coeff_reynolds_exp = 0.8;
constexpr double coeff_prandtl_exp  = 1.0 / 3.0;
constexpr double coeff_viscosity_exp = 0.14;
} // namespace sieder_tate
double nusselt_sieder_tate(double Re, double Pr, double mu_ratio = 1.0,
                           CorrelationStatus *status = nullptr);

// Petukhov heat transfer correlation (1970)
// Nu = (f/8) * Re * Pr / (coeff_offset + 12.7 * sqrt(f/8) * (Pr^(2/3) - 1))
//
// Basis for Gnielinski; valid for fully turbulent flow.
namespace petukhov_ht {
constexpr double coeff_offset        = 1.07;  // denominator offset (vs Gnielinski's 1.0)
constexpr double coeff_prandtl_factor = 12.7; // same Prandtl correction as Gnielinski
} // namespace petukhov_ht
// Valid for:
//   - 10^4 < Re < 5x10^6
//   - 0.5 < Pr < 2000
//
// Parameters:
//   Re     : Reynolds number [-]
//   Pr     : Prandtl number [-]
//   f      : Darcy friction factor [-]
//   status : if non-null, set to Extrapolated when Re or Pr is outside the
//            validated range; no warning is emitted in that case
double nusselt_petukhov(double Re, double Pr, double f,
                        CorrelationStatus *status = nullptr);

// Petukhov's value and its exact partials, each at the others held, for solver
// Jacobians. Pure arithmetic -- no warnings, no status; f > 0.
struct NuPetukhovPartials {
  double Nu = 0.0;
  double dNu_dRe = 0.0;
  double dNu_dPr = 0.0;
  double dNu_df = 0.0;
};
NuPetukhovPartials nusselt_petukhov_with_partials(double Re, double Pr, double f);

// Petukhov with automatic friction factor (smooth pipe)
double nusselt_petukhov(double Re, double Pr,
                        CorrelationStatus *status = nullptr);

// -------------------------------------------------------------
// Laminar Flow (for completeness)
// -------------------------------------------------------------

// Fully developed laminar flow in circular channel
// Nu = 3.66 (constant wall temperature)
// Nu = 4.36 (constant heat flux)
constexpr double NU_LAMINAR_CONST_T = 3.66;
constexpr double NU_LAMINAR_CONST_Q = 4.36;

// -------------------------------------------------------------
// Helper Functions
// -------------------------------------------------------------

// Heat transfer coefficient from Nusselt number
// h = Nu * k / L  [W/(m^2*K)]
//
// Parameters:
//   Nu : Nusselt number [-]
//   k  : thermal conductivity [W/(m*K)]
//   L  : characteristic length [m] (diameter for channel flow)
double htc_from_nusselt(double Nu, double k, double L);

// -------------------------------------------------------------
// Overall Heat Transfer Coefficient (Thermal Resistance Networks)
// -------------------------------------------------------------

// Overall HTC from individual resistances (per unit area)
// 1/U = 1/h1 + 1/h2 + ... + t1/k1 + t2/k2 + ...
//
// For a typical tube heat exchanger:
//   1/U = 1/h_inner + t_wall/k_wall + 1/h_outer + R_fouling
//
// Parameters:
//   h_values : vector of convective HTCs [W/(m^2*K)]
//   t_over_k : vector of thickness/conductivity ratios [m / W/(m*K) = m^2*K/W]
// Returns: overall HTC [W/(m^2*K)]
double overall_htc(const std::vector<double> &h_values,
                   const std::vector<double> &t_over_k = {});

// Convenience: overall HTC for wall with inner/outer convection and single
// layer 1/U = 1/h_inner + t_wall/k_wall + 1/h_outer
double overall_htc_wall(double h_inner, double h_outer, double t_wall,
                        double k_wall, double R_fouling = 0.0);

// Multi-layer wall: h_in, [t1/k1, t2/k2, ...], h_out
// 1/U = 1/h_inner + Sigma(t_i/k_i) + 1/h_outer
//
// Example: insulated channel with steel + insulation
//   overall_htc_wall(500, 10, {0.003/50, 0.05/0.04})
//   = h_in=500, h_out=10, steel 3mm @ k=50, insulation 50mm @ k=0.04
double overall_htc_wall(double h_inner, double h_outer,
                        const std::vector<double> &t_over_k_layers);

// With additional fouling resistance (R_f in m^2*K/W)
double overall_htc_wall(double h_inner, double h_outer,
                        const std::vector<double> &t_over_k_layers,
                        double R_fouling);

// Legacy alias for single-layer wall

// Thermal resistance from HTC and area
// R = 1 / (h * A)  [K/W]
double thermal_resistance(double h, double A);

// Thermal resistance for conduction through wall
// R = t / (k * A)  [K/W]
double thermal_resistance_wall(double thickness, double k, double A);

// -------------------------------------------------------------
// Log Mean Temperature Difference (LMTD)
// -------------------------------------------------------------

// LMTD for heat exchangers
// LMTD = (Delta_T1 - Delta_T2) / ln(Delta_T1 / Delta_T2)
//
// For counter-flow:
//   Delta_T1 = T_hot_in - T_cold_out
//   Delta_T2 = T_hot_out - T_cold_in
//
// For parallel-flow:
//   Delta_T1 = T_hot_in - T_cold_in
//   Delta_T2 = T_hot_out - T_cold_out
//
// Parameters:
//   dT1 : temperature difference at one end [K]
//   dT2 : temperature difference at other end [K]
// Returns: log mean temperature difference [K]
//
// Note: If dT1 ~= dT2, returns arithmetic mean to avoid 0/0.
double lmtd(double dT1, double dT2);

// LMTD for counter-flow heat exchanger (convenience function)
// Parameters:
//   T_hot_in   : hot fluid inlet temperature [K]
//   T_hot_out  : hot fluid outlet temperature [K]
//   T_cold_in  : cold fluid inlet temperature [K]
//   T_cold_out : cold fluid outlet temperature [K]
double lmtd_counterflow(double T_hot_in, double T_hot_out, double T_cold_in,
                        double T_cold_out);

// LMTD for parallel-flow heat exchanger (convenience function)
double lmtd_parallelflow(double T_hot_in, double T_hot_out, double T_cold_in,
                         double T_cold_out);

// -------------------------------------------------------------
// Heat Transfer Rate and Heat Flux
// -------------------------------------------------------------

// Heat transfer rate Q = U * A * Delta_T  [W]
// U  : overall heat transfer coefficient [W/(m^2*K)]
// A  : heat transfer area [m^2]
// dT : temperature difference [K]
inline double heat_rate(double U, double A, double dT) { return U * A * dT; }

// Heat flux q = U * Delta_T  [W/m^2]
// (heat rate per unit area)
inline double heat_flux(double U, double dT) { return U * dT; }

// Required area for given heat rate
// A = Q / (U * Delta_T)  [m^2]
inline double heat_transfer_area(double Q, double U, double dT) {
  return Q / (U * dT);
}

// Temperature difference for given heat rate
// Delta_T = Q / (U * A)  [K]
inline double heat_transfer_dT(double Q, double U, double A) {
  return Q / (U * A);
}

// -------------------------------------------------------------
// Temperature Profile Through Wall
// -------------------------------------------------------------

// Temperature profile through a multi-layer wall
// Returns N+1 wall-surface temperatures (not bulk fluid temperatures):
//   [T_wall_hot_surface, T_layer1_2, T_layer2_3, ..., T_wall_cold_surface]
// where N = number of conductive layers.
//
// Note: T_wall_hot_surface = T_hot - q/h_hot  (hot wall surface, inside
// boundary layer)
//       T_wall_cold_surface = last element     (cold wall surface, inside
//       boundary layer) To recover cold bulk: T_cold_bulk = T_wall_cold_surface
//       - q/h_cold
//
// Parameters:
//   T_hot      : hot-side bulk fluid temperature [K]
//   T_cold     : cold-side bulk fluid temperature [K]
//   h_hot      : hot-side convective HTC [W/(m^2*K)]
//   h_cold     : cold-side convective HTC [W/(m^2*K)]
//   t_over_k   : vector of thickness/conductivity for each layer [m^2*K/W]
//   q          : (output) heat flux through wall [W/m^2]
//
// The heat flux is constant through all layers (steady state).
std::vector<double>
wall_temperature_profile(double T_hot, double T_cold, double h_hot,
                         double h_cold, const std::vector<double> &t_over_k,
                         double R_fouling, double &q);

std::vector<double>
wall_temperature_profile(double T_hot, double T_cold, double h_hot,
                         double h_cold, const std::vector<double> &t_over_k,
                         double R_fouling = 0.0);

// Single-layer wall convenience function
// Returns: {T_hot_surface, T_cold_surface}
inline std::vector<double> wall_temperature_profile(double T_hot, double T_cold,
                                                    double h_hot, double h_cold,
                                                    double t_wall,
                                                    double k_wall,
                                                    double R_fouling = 0.0) {
  return wall_temperature_profile(T_hot, T_cold, h_hot, h_cold,
                                  std::vector<double>{t_wall / k_wall}, R_fouling);
}

// -------------------------------------------------------------
// Heat Flux from Measured Temperature
// -------------------------------------------------------------
//
// Solve for heat flux given a measured temperature at a known location.
// Useful for inferring heat transfer from thermocouple measurements.
//
// Edge indexing (for N conductive layers):
//   Edge 0: hot-side wall surface (after convective boundary layer)
//   Edge 1: interface between layer 0 and layer 1
//   Edge 2: interface between layer 1 and layer 2
//   ...
//   Edge N: cold-side wall surface (before convective boundary layer)
//
// Example: 2-layer wall (steel + insulation)
//   Edge 0: steel hot surface
//   Edge 1: steel-insulation interface
//   Edge 2: insulation cold surface

// Heat flux from temperature measured at a wall edge
// Parameters:
//   T_measured : measured temperature at the edge [K]
//   edge_idx   : edge index (0 = hot surface, N = cold surface)
//   T_hot      : hot-side bulk fluid temperature [K]
//   T_cold     : cold-side bulk fluid temperature [K]
//   h_hot      : hot-side convective HTC [W/(m^2*K)]
//   h_cold     : cold-side convective HTC [W/(m^2*K)]
//   t_over_k   : vector of thickness/conductivity for each layer [m^2*K/W]
//
// Returns: heat flux q [W/m^2]
double heat_flux_from_T_at_edge(double T_measured, std::size_t edge_idx,
                                double T_hot, double T_cold, double h_hot,
                                double h_cold,
                                const std::vector<double> &t_over_k);

// Heat flux from temperature measured at a depth from hot surface
// Parameters:
//   T_measured     : measured temperature [K]
//   depth_from_hot : depth from hot surface into wall [m]
//   T_hot, T_cold  : bulk fluid temperatures [K]
//   h_hot, h_cold  : convective HTCs [W/(m^2*K)]
//   thicknesses    : vector of layer thicknesses [m]
//   conductivities : vector of layer thermal conductivities [W/(m*K)]
//
// Returns: heat flux q [W/m^2]
// Throws if depth is outside the wall or negative
double heat_flux_from_T_at_depth(double T_measured, double depth_from_hot,
                                 double T_hot, double T_cold, double h_hot,
                                 double h_cold,
                                 const std::vector<double> &thicknesses,
                                 const std::vector<double> &conductivities);

// Infer unknown bulk temperature from measured edge temperature and heat flux
// Useful when you know q (e.g., from power input) and measure a surface T
//
// Parameters:
//   T_measured : measured temperature at edge [K]
//   edge_idx   : edge index
//   q          : known heat flux [W/m^2] (positive = hot to cold)
//   h_hot      : hot-side HTC [W/(m^2*K)]
//   h_cold     : cold-side HTC [W/(m^2*K)]
//   t_over_k   : layer resistances [m^2*K/W]
//   solve_for  : "hot" or "cold" - which bulk temperature to solve for
//
// Returns: inferred bulk fluid temperature [K]
double bulk_T_from_edge_T_and_q(double T_measured, std::size_t edge_idx,
                                double q, double h_hot, double h_cold,
                                const std::vector<double> &t_over_k,
                                const std::string &solve_for);

// -------------------------------------------------------------
// Temperature Sensitivity (for risk assessment)
// -------------------------------------------------------------
//
// Partial derivatives of edge temperatures with respect to bulk temperatures.
// Useful for:
//   - Risk assessment: "If T_hot increases by 50K, how much does the
//     steel-ceramic interface temperature increase?"
//   - Uncertainty propagation
//   - Control system design
//
// For steady-state 1D conduction:
//   T_edge = T_hot - q * R_hot_to_edge
//          = T_hot - (T_hot - T_cold) / R_total * R_hot_to_edge
//          = T_hot * (1 - R_hot_to_edge/R_total) + T_cold *
//          (R_hot_to_edge/R_total)
//
// Therefore:
//   dT_edge/dT_hot  = R_edge_to_cold / R_total  (always positive, <=1)
//   dT_edge/dT_cold = R_hot_to_edge / R_total   (always positive, <=1)
//   Sum = 1 (as expected for linear interpolation)

// Sensitivity of edge temperature to hot-side bulk temperature change
// Returns: dT_edge/dT_hot [-] (dimensionless, 0 to 1)
double dT_edge_dT_hot(std::size_t edge_idx, double h_hot, double h_cold,
                      const std::vector<double> &t_over_k);

// Sensitivity of edge temperature to cold-side bulk temperature change
// Returns: dT_edge/dT_cold [-] (dimensionless, 0 to 1)
double dT_edge_dT_cold(std::size_t edge_idx, double h_hot, double h_cold,
                       const std::vector<double> &t_over_k);

// Both sensitivities at once (more efficient)
// Returns: {dT_edge/dT_hot, dT_edge/dT_cold}
std::pair<double, double> dT_edge_dT_bulk(std::size_t edge_idx, double h_hot,
                                          double h_cold,
                                          const std::vector<double> &t_over_k);

// Sensitivity of edge temperature to heat flux change
// Returns: dT_edge/dq [K*m^2/W] (negative for edges closer to hot side)
// Useful for: "If heat flux increases by 100 W/m^2, how does edge T change?"
double dT_edge_dq(std::size_t edge_idx, double h_hot,
                  const std::vector<double> &t_over_k);

// -------------------------------------------------------------
// NTU-Effectiveness Method
// -------------------------------------------------------------

// Number of Transfer Units
// NTU = U * A / C_min
// C_min : minimum heat capacity rate [W/K]
inline double ntu(double U, double A, double C_min) { return U * A / C_min; }

// Heat capacity rate ratio
// C_r = C_min / C_max
inline double capacity_ratio(double C_min, double C_max) {
  return C_min / C_max;
}

// Effectiveness for counter-flow heat exchanger
// eps = (1 - exp(-NTU*(1-C_r))) / (1 - C_r*exp(-NTU*(1-C_r)))
// For C_r = 1: eps = NTU / (1 + NTU)
double effectiveness_counterflow(double NTU, double C_r);

// Effectiveness for parallel-flow heat exchanger
// eps = (1 - exp(-NTU*(1+C_r))) / (1 + C_r)
double effectiveness_parallelflow(double NTU, double C_r);

// Actual heat transfer from effectiveness
// Q = eps * C_min * (T_hot_in - T_cold_in)
inline double heat_rate_from_effectiveness(double epsilon, double C_min,
                                           double T_hot_in, double T_cold_in) {
  return epsilon * C_min * (T_hot_in - T_cold_in);
}

// -------------------------------------------------------------
// State-based convenience functions
// -------------------------------------------------------------

struct State; // Forward declaration

// Nusselt number for circular channel flow using State
// Automatically computes Re, Pr from state and velocity/diameter
double nusselt_circular_channel(const State &s, double velocity, double diameter,
                                bool heating = true, double roughness = 0.0);


// Heat transfer coefficient for circular channel flow [W/(m^2*K)]
double htc_circular_channel(const State &s, double velocity, double diameter,
                            bool heating = true, double roughness = 0.0);


// Composite function: compute HTC, Nu, and Re from thermodynamic state
// Returns: tuple (h [W/(m^2*K)], Nu [-], Re [-])
//
// Parameters:
//   T           : bulk static temperature [K]
//                 Re and Pr are always evaluated at static T (correct).
//                 For the heat flux driving temperature:
//                   M < 0.3 : pass T_static as T_hot to cooled_wall_heat_flux()
//                   M > 0.3 : pass T_adiabatic_wall() from stagnation.h instead
//                             (T_aw is between T_static and Tt; using Tt
//                             overcorrects since recovery factor r < 1)
//   P           : pressure [Pa]
//   X           : mole fractions [mol/mol]
//   velocity    : flow velocity [m/s]
//   diameter    : channel diameter [m]
//   correlation : "gnielinski" (default), "dittus_boelter", "sieder_tate",
//   "petukhov" heating     : true for heating, false for cooling (affects
//   Dittus-Boelter) mu_ratio    : mu_bulk / mu_wall for Sieder-Tate viscosity
//   correction (default: 1.0) roughness   : absolute roughness [m] (default:
//   0.0 = smooth channel)
//
// Automatically computes: rho, mu, k, Pr, Re from (T, P, X)
// Selects appropriate correlation and handles laminar flow (Re < 2300)
// Selects appropriate correlation and handles laminar flow (Re < 2300)
std::tuple<double, double, double>
htc_circular_channel(double T, double P, const std::vector<double> &X,
                     double velocity, double diameter,
                     const std::string &correlation = "gnielinski",
                     bool heating = true, double mu_ratio = 1.0,
                     double roughness = 0.0);


// -------------------------------------------------------------
// Combined convective heat transfer + pressure loss result
// -------------------------------------------------------------
//
// Returned by all channel_* functions below.
// All properties are evaluated from (T, P, X) in a single pass.
//
// T_aw is always computed continuously for all M:
//   T_aw = T_static + r * v^2 / (2 * cp)
//   r = Pr^(1/3) turbulent, Pr^(1/2) laminar
//   At v=0: T_aw = T_static exactly (no discontinuity, no threshold).
//   This keeps the Jacobian smooth for network solvers.
//
// q is nan when T_wall is not supplied (flow-only or unknown wall T).
//
// f meaning depends on geometry:
//   smooth / ribbed / dimpled : Darcy friction factor [-]
//   pin_fin                   : pin-array friction coefficient [-]
//                               (dP = N_rows * f * rho*v_max^2/2)
//   impingement               : jet-plate loss coefficient [-]
//                               (dP = f * rho*v_jet^2/2)
struct ChannelResult {
  double h;  // convective HTC [W/(m^2*K)]
  double Nu; // Nusselt number [-]
  double
      Re; // Reynolds number [-]  (hydraulic D or pin D depending on geometry)
  double Pr;   // Prandtl number [-]
  double f;    // friction / loss coefficient [-]  (see note above)
  double dP;   // pressure drop [Pa]
  double M;    // Mach number [-]  (computed internally from v/a(T,X))
  double T_aw; // adiabatic wall temperature [K]  (always computed, see above)
  double q;    // heat flux [W/m^2]  (nan if T_wall not supplied)

  // Jacobians -- derivatives w.r.t. mass flow rate and temperature
  // These enable network solver coupling with analytical gradients
  double dh_dmdot = 0.0;     // dh/dm_dot  [W/(m^2*K*kg/s)]
  double dh_dT = 0.0;        // dh/dT  [W/(m^2*K^2)]
  double ddP_dmdot = 0.0;    // d(dP)/dm_dot [Pa*s/kg]
  // d(dP)/d(velocity) [Pa*s/m]. Prefer this over ddP_dmdot when chaining
  // from a caller's own mass flow: ddP_dmdot is taken w.r.t. the mass flow
  // through THIS correlation's internal flow area (the pin-array minimum
  // section, the jet holes), which is not the caller's element area. A
  // caller that chains ddP_dmdot directly is wrong by the area ratio --
  // 45x for a 25 mm channel over a 3 mm pin array. Velocity is the
  // quantity the caller actually passes in, so it needs no such factor.
  double ddP_dvelocity = 0.0;
  double ddP_dT = 0.0;       // d(dP)/dT [Pa/K]
  double dT_aw_dmdot = 0.0;  // dT_aw/dm_dot [K*s/kg]
  double dT_aw_dT = 0.0;     // dT_aw/dT [-] (~=1 at low Mach)
  // dT_aw/dP [K/Pa] at fixed mass flow and T: the dynamic rise r v^2/(2 cp)
  // with v = mdot/(rho A), rho ~ P, so -2 (T_aw - T)/P. h does not move with
  // P at fixed mdot (Re, Pr, k do not). The wall relay's pressure column (#496).
  double dT_aw_dP = 0.0;
  double dq_dmdot = 0.0;     // dq/dm_dot  [W*s/(m^2*kg)]
  double dq_dT = 0.0;        // dq/dT  [W/(m^2*K)]
  double dq_dT_hot = 0.0;   // dq/dT_hot [W/(m^2*K)]  (= -h when T_hot finite)
  // Gradients in the MASS fractions at fixed mdot, T and P (#717): the
  // transport properties, cp, rho and the recovery factor move with the
  // composition. Filled by channel_smooth; EMPTY for a correlation that does
  // not provide them (read as zero).
  std::vector<double> dh_dY{};     // [W/(m^2*K)] per species
  std::vector<double> dT_aw_dY{};  // [K] per species
};

// -------------------------------------------------------------
// WallCouplingResult -- heat transfer through a wall between two elements
// -------------------------------------------------------------

struct WallCouplingResult {
  double Q = 0.0;            // heat transfer rate [W] (positive A->B)
  double T_hot = 0.0;       // wall temperature [K] (hot-side surface)
  double dQ_dh_a = 0.0;      // dQ/dh_a [W*m^2*K/W]
  double dQ_dh_b = 0.0;      // dQ/dh_b [W*m^2*K/W]
  double dQ_dT_aw_a = 0.0;   // dQ/dT_aw_a [W/K]
  double dQ_dT_aw_b = 0.0;   // dQ/dT_aw_b [W/K]
  // wall_exchange_and_jacobian only (0 for the linear coupling):
  double dQ_dC_a = 0.0;      // dQ/dC_a [K]
  double dQ_dC_b = 0.0;      // dQ/dC_b [K]
  double UA = 0.0;           // overall conductance [W/K]
  double effectiveness = 0.0;  // Q / (C_min dT) [-] (0 when C_min dT = 0)
  double dUA_dh_a = 0.0;       // dUA/dh_a [m^2]
  double dUA_dh_b = 0.0;       // dUA/dh_b [m^2]
  double dUA_dR_wall = 0.0;    // dUA/d(t/k) [W^2/(m^2*K^2)]
  // dQ/d(t/k) of any one layer, = dQ/dR_fouling [W^2/(m^2*K)] (#932): Q moves
  // with the layers' resistances only through their sum. A caller whose t/k
  // depends on temperature (k(T)) chains it through this.
  double dQ_dR_wall = 0.0;
};

// Wall coupling uses h as given at or above this [W/(m^2 K)]; below it a C1,
// positive rational floor knee^2/(2 knee - h) (a correlation driven past its range can return
// h <= 0 at a solver iterate). Physical gas-side h is >= ~1 W/(m^2 K).
constexpr double WALL_HTC_KNEE = 1e-2;

// Compute heat transfer and Jacobians for wall coupling between two elements
//
// Parameters:
//   h_a, h_b    : convective HTCs on sides A and B [W/(m^2*K)]
//   T_aw_a, T_aw_b : adiabatic wall temperatures on sides A and B [K]
//   t_over_k    : wall_thickness / wall_conductivity [m^2*K/W]
//   A           : effective heat transfer area [m^2]
//
// Returns:
//   WallCouplingResult with Q (positive = A->B) and analytical Jacobians
//
// Uses overall_htc_wall(h_a, h_b, t_over_k) internally.
// Derivatives are analytical since U = 1 / (1/h_a + t/k + 1/h_b).
WallCouplingResult wall_coupling_and_jacobian(
    double h_a, double T_aw_a,
    double h_b, double T_aw_b,
    double t_over_k,
    double A);

// Multi-layer wall coupling
// Parameters:
//   t_over_k_layers : thicknesses / conductivities for each layer [m^2*K/W]
//   R_fouling : additional fouling resistance [m^2*K/W]
WallCouplingResult wall_coupling_and_jacobian(
    double h_a, double T_aw_a,
    double h_b, double T_aw_b,
    const std::vector<double> &t_over_k_layers,
    double A,
    double R_fouling = 0.0);

// Heat two streams exchange through a wall (#627): the epsilon-NTU integral
// of C_a dT_a/dx = -U'(T_a - T_b) (and B's mirror) along the wall, at
// constant U and cp, Q = eps(NTU, C_r) C_min (T_aw_a - T_aw_b) with T_aw at
// each stream's INLET. The linear wall_coupling_and_jacobian is its small-NTU
// limit; it moved more heat than the streams hold at NTU of order 1 and kept
// a finite Q as one stream stopped, so an outlet crossed the other's inlet.
//   C_a, C_b   : capacity rates |m| cp [W/K], >= 0; +inf for a side that is
//                a node (well mixed: a reservoir at its T, C_r = 0).
//   counterflow: the two streams run opposite ways along the wall; else
//                parallel. The caller derives it from the flow signs and the
//                wall's declared orientation, so it flips as a flow reverses
//                -- continuously, since a reversing flow passes C = 0, where
//                Q = 0 and both forms meet.
// Both forms are written symmetric in A and B, without min/max, and stay
// finite at C = 0 (Q -> C dT), C = inf and C_a = C_b:
//   parallel     Q = dT UA g(UA (1/C_a + 1/C_b))
//   counterflow  Q = dT G / (1 + G / C_max),  G = UA g(UA (1/C_min - 1/C_max))
// with g(x) = (1 - e^-x) / x. Derivatives analytic; Q and its T_aw, h
// derivatives are the linear coupling's at NTU -> 0.
WallCouplingResult wall_exchange_and_jacobian(
    double h_a, double T_aw_a, double C_a,
    double h_b, double T_aw_b, double C_b,
    const std::vector<double> &t_over_k_layers,
    double A,
    double R_fouling,
    bool counterflow);

// Walls that share streams (#1627, #1707): all their heat from the streams'
// own equations along the walls (wall_streams.h), exact at constant UA and cp;
// one wall alone is epsilon-NTU. What one wall gives the gas another takes from
// it, so no stream passes the temperatures around it. A shared stream's cp is the
// secant between its inlet and its own outlet: the heat it takes up is then its
// enthalpy's rise, and the bound holds for cp(T) too.
//
// Several walls of one impingement plate (gap_a, gap_b) do not share a stream:
// their C is each wall's own view of the gap's gas, from the jets' temperature it
// is driven by to the gas's it can heat (or cool) no further than its far side.
// Walls that heat split the gap by what each can pass,
//   |dT| d C / (C + d),
// and those that cool likewise: a wall that passes nothing takes nothing.

// Most transfer units of a stream in a set of several walls, all of its walls
// together, for the heats: 400 random sets with gases next to rest no longer
// change from 1e11 on (3e-2 of the largest heat at 1e9).
constexpr double kWallSetMaxNtu = 1e13;
// And for their slopes, which no longer change next to rest, while rounding takes
// its size of the 1e16 a double holds. Slopes by the C of a gas at rest, worst of
// 300 random sets against 1e10: 6e-5 (1e7), 9e-6 (1e8), 8e-6 (1e9), 8e-5 (1e11).
constexpr double kWallSetSlopeNtu = 1e9;
// Gases that all but rest and see only each other are solved at this NTU at least:
// next to rest they come to one temperature by the ratio of their flows alone, and
// its rounding grows with the NTU, where walls in both arrangements close a ring with
// its square (11 K at 1e-16 kg/s). Of some 350 random groups of 2 to 5 streams at
// 1e-22 to 1e-8 kg/s, those whose temperatures are over 0.1 K off an independent
// solution: 207 at 1e3, 41 at 1e4, 12 at 1e5, 18 at 1e6, 55 at 1e7. Their heats are
// right to 4e-6 at all of these down to 1e-11 kg/s.
constexpr double kWallSetClosedNtu = 1e5;
// A node that takes up no more than this share of a wall's heat holds no gas at its
// temperature: gases beside it see only each other. Worst temperature of such groups
// over shares of 1e-4 to 1e-20, at 1e-13 and 1e-15 kg/s: 6 and 200 K at 1e-12, 0.3 and
// 1 K at 1e-15 and 1e-18. Below 1e-16 kg/s none helps.
constexpr double kWallSetLeastShare = 1e-15;
// The outlets and their cp settle each other, to this part of C: the heats are at
// rounding from 1e-11 down. Each pass leaves a tenth to a fifth for air, more for
// steam or methane over a wide range (31 passes at most in 1,200 random sets of
// 200 to 3500 K). A rise below some 3 K has a cp no better than this to settle.
constexpr double kWallSetCpTol = 1e-11;
constexpr int kWallSetCpPasses = 60;
// Or to where a pass below this no longer brings them closer: gases that all but
// rest exchange so much more than they carry that their common temperature has a
// rounding of 1e-9 (every pass was used, 0.6 ms for three of them).
constexpr double kWallSetCpNoise = 1e-6;

struct WallOnStreams {
  int stream_a = -1;  // the streams this wall shares with others in the set, by
  int stream_b = -1;  // number from 0; -1: its own stream, or a reservoir
  double UA = 0.0;    // [W/K]
  double C_a = 0.0;   // capacity rates [W/K], +inf: a reservoir. Of a shared
  double C_b = 0.0;   // stream only what a gap on the other side sees of it
  double dT = 0.0;    // T_aw_a - T_aw_b at the inlets [K]
  bool counterflow = false;
  double share = 1.0;  // of Q that goes into the streams: below 1 where a node
                       // on the far side takes up no more [-]
  int gap_a = -1;  // the plate's gap that washes this side and other walls, by
  int gap_b = -1;  // number from 0; its C is the wall's own view of that gas
};

// A shared stream's gas.
struct SharedStream {
  double m = 0.0;         // [kg/s], >= 0
  double T_in = 0.0;      // [K]
  std::vector<double> X;  // [mol/mol]; empty: a fluid of constant cp
  double cp = 0.0;        // [J/(kg*K)], that one's
};

// Slopes of a set's results, a row each, by wall j's UA, C_a and C_b [W/K], dT
// [K] and share, and by the capacity rate m cp(T_in, T_out) [W/K] of shared stream
// s, by whatever moves it but the rise.
struct WallSetSlopes {
  std::vector<std::vector<double>> dUA, dC_a, dC_b, ddT, dshare, dC;
};

struct WallSetResult {
  std::vector<double> Q;  // per wall [W], positive A->B
  // Per shared stream: its outlet and its mean along the walls [K], and the heat it
  // takes up [W]: that of its walls, without the rounding of their difference.
  std::vector<double> T_out, T_mean, heat;
  std::vector<double> dC_dT_in;  // of its capacity rate at a fixed rise [W/K^2]
  WallSetSlopes dQ, dT_mean, dheat;  // T_mean's at a fixed T_in
};

WallSetResult wall_set_exchange_and_jacobian(const std::vector<WallOnStreams> &walls,
                                             const std::vector<SharedStream> &streams,
                                             bool slopes = true);  // else without the slopes

// The total derivatives of a k(T) wall's conductive resistance R_wall =
// sum_i r_i (r_i = t_i/k_i) at the fixed point r_i = g_i(T_i(r, p),
// T_{i+1}(r, p)) (#932, #1201): each layer's resistance evaluated over its
// two face temperatures T_i (side A) and T_{i+1} (side B) in
// wall_temperature_profile(T_hot, T_cold, h_hot, h_cold, r, R_fouling),
// p = (T_hot, T_cold, h_hot, h_cold). Implicit differentiation:
//   (I - (G_a dT_a/dr + G_b dT_b/dr)) dr/dp = G_a dT_a/dp + G_b dT_b/dp,
// with G_a = diag(dg_i/dT_i), G_b = diag(dg_i/dT_{i+1}), and the profile's
// derivatives analytic (q = (T_hot - T_cold) / R_total, T_i = T_hot - q a_i,
// a_i = 1/h_hot + sum_{j<i} r_j, a_{i+1} = a_i + r_i).
//   t_over_k : the converged r_i [m^2*K/W]
//   dr_dT_a  : dg_i/dT_i [m^2/W], e.g. -t_i (dk_mean_i/dT_i) / k_mean_i^2;
//              0 for a constant-k layer
//   dr_dT_b  : dg_i/dT_{i+1} [m^2/W]; 0 for a constant-k layer
// Returns d(R_wall)/d(T_hot, T_cold, h_hot, h_cold) [m^2/W, m^2/W,
// m^4*K^2/W^2, m^4*K^2/W^2]. All zero when every dr_dT_a and dr_dT_b is 0.
// Throws as wall_temperature_profile does, or when the fixed-point matrix is
// singular (no isolated fixed point).
std::array<double, 4> wall_resistance_fixed_point_derivatives(
    double T_hot, double T_cold, double h_hot, double h_cold,
    const std::vector<double> &t_over_k, double R_fouling,
    const std::vector<double> &dr_dT_a,
    const std::vector<double> &dr_dT_b);

// -------------------------------------------------------------
// High-level channel functions -- each returns a ChannelResult
// -------------------------------------------------------------
//
// All functions:
//   - evaluate fluid properties (rho, mu, k, Pr, cp) once from (T, P, X)
//   - compute M = v / a(T, X) internally
//   - compute T_aw = T_static + r*v^2/(2*cp) continuously
//   - set q = h*(T_aw - T_wall) if T_wall is finite, else q = nan
//
// User contract: choose the model that matches the geometry.
// Do not mix models (e.g. do not apply rib multipliers to a smooth result).

// Smooth pipe or duct (Gnielinski / Dittus-Boelter / Sieder-Tate / Petukhov)
//
// Parameters:
//   T, P, X    : bulk static thermodynamic state
//   velocity   : bulk velocity [m/s]
//   diameter   : hydraulic diameter [m]
//   length     : channel length [m]  (for dP)
//   T_wall     : wall temperature [K]  (pass NaN to skip q computation)
//   correlation: "gnielinski" (default), "dittus_boelter", "sieder_tate",
//   "petukhov" heating    : true = fluid is heated (affects Dittus-Boelter
//   exponent) mu_ratio   : mu_bulk / mu_wall for Sieder-Tate (default 1.0)
//   roughness  : absolute wall roughness [m]  (default 0.0 = smooth)
//   Nu_multiplier : empirical correction factor on Nu (default 1.0)
//   f_multiplier  : empirical correction factor on f (default 1.0)
//   flow_area  : the channel's flow cross-section [m^2] that velocity was
//                taken on; NaN (default) = pi D^2/4. Only the mass-flow
//                derivatives use it (dh/dmdot, ddP/dmdot, dT_aw/dmdot): for a
//                non-circular channel with a separate Dh, pi Dh^2/4 is off by
//                (Dh/D)^2 (#463). Values come from velocity and D.
ChannelResult
channel_smooth(double T, double P, const std::vector<double> &X,
               double velocity, double diameter, double length,
               double T_hot = std::numeric_limits<double>::quiet_NaN(),
               const std::string &correlation = "gnielinski",
               bool heating = true, double mu_ratio = 1.0,
               double roughness = 0.0,
               double Nu_multiplier = 1.0, double f_multiplier = 1.0,
               double flow_area = std::numeric_limits<double>::quiet_NaN());

} // namespace combaero

#endif // HEAT_TRANSFER_H
