#include "../include/heat_transfer.h"
#include "../include/cooling_correlations.h" // rib_*, dimple_*, pin_fin_*, impingement_*
#include "../include/composition.h"   // mwmix, mole_gradient_to_mass
#include "../include/correlation_status.h"
#include "../include/friction.h"       // friction_petukhov, friction_colebrook
#include "../include/math_constants.h" // M_PI cross-platform
#include "../include/solver_interface.h" // density_and_jacobians, viscosity_and_jacobians
#include "../include/stagnation.h"     // T_adiabatic_wall
#include "../include/state.h"
#include "../include/thermo.h"    // density, cp_mass, speed_of_sound
#include "../include/transport.h" // viscosity, thermal_conductivity, prandtl
#include "../include/input_validation.h"
#include "../include/wall_streams.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>



namespace combaero {

// -------------------------------------------------------------
// Internal Flow Correlations
// -------------------------------------------------------------

double nusselt_dittus_boelter(double Re, double Pr, bool heating,
                              combaero::CorrelationStatus *status) {
  bool extrapolated = false;
  if (Re < 10000.0) {
    extrapolated = true;
    if (!status) {
      combaero::warn("nusselt_dittus_boelter: Re = " + std::to_string(Re) +
                     " is below validated range [10000, inf]."
                     " Extrapolating power-law correlation; check results.");
    }
  }
  if (Pr < 0.6 || Pr > 160.0) {
    extrapolated = true;
    if (!status) {
      combaero::warn("nusselt_dittus_boelter: Pr = " + std::to_string(Pr) +
                     " is outside validated range [0.6, 160]."
                     " Extrapolating; check results.");
    }
  }
  if (status) {
    *status = extrapolated ? combaero::CorrelationStatus::Extrapolated
                           : combaero::CorrelationStatus::Valid;
  }
  double n = heating ? dittus_boelter::coeff_prandtl_heating_exp
                     : dittus_boelter::coeff_prandtl_cooling_exp;
  return dittus_boelter::coeff_outer *
         std::pow(Re, dittus_boelter::coeff_reynolds_exp) * std::pow(Pr, n);
}

double nusselt_gnielinski(double Re, double Pr, double f,
                          combaero::CorrelationStatus *status) {
  if (!validation::is_finite_positive(f)) {
    throw std::invalid_argument(
        "nusselt_gnielinski: friction factor must be positive");
  }

  bool extrapolated = false;

  if (Re > 5.0e6) {
    extrapolated = true;
    if (!status) {
      combaero::warn("nusselt_gnielinski: Re = " + std::to_string(Re) +
                     " is above validated range [2300, 5e6]."
                     " Extrapolating; check results.");
    }
  }
  if (Pr < 0.5 || Pr > 2000.0) {
    extrapolated = true;
    if (!status) {
      combaero::warn("nusselt_gnielinski: Pr = " + std::to_string(Pr) +
                     " is outside validated range [0.5, 2000]."
                     " Extrapolating; check results.");
    }
  }
  if (status) {
    *status = extrapolated ? combaero::CorrelationStatus::Extrapolated
                           : combaero::CorrelationStatus::Valid;
  }

  double f8 = f / 8.0;
  double sqrt_f8 = std::sqrt(f8);
  double Pr_23 = std::pow(Pr, 2.0 / 3.0);
  double denom = 1.0 + gnielinski::coeff_prandtl_factor * sqrt_f8 * (Pr_23 - 1.0);

  if (Re >= gnielinski::blend_re_turbulent) {
    return f8 * (Re - gnielinski::coeff_re_offset) * Pr / denom;
  }

  // Below Re=2300 the raw Gnielinski formula goes negative at Re<1000.
  // Use a C1-smooth cubic Hermite blend between Re=1000 (laminar Nu) and
  // Re=2300 (Gnielinski value + slope), so the Jacobian is continuous.
  if (status && *status == combaero::CorrelationStatus::Valid) {
    *status = combaero::CorrelationStatus::Extrapolated;
  }
  if (!status) {
    combaero::warn("nusselt_gnielinski: Re = " + std::to_string(Re) +
                   " is below validated range [2300, 5e6]."
                   " Using C1 Hermite blend to laminar Nu; check results.");
  }

  // Anchor points for the Hermite cubic
  constexpr double Re0 = gnielinski::blend_re_laminar;   // lower anchor: laminar Nu
  constexpr double Re1 = gnielinski::blend_re_turbulent; // upper anchor: Gnielinski
  const double Nu0 = NU_LAMINAR_CONST_T; // 3.66
  const double dNu0 = 0.0;               // laminar: flat w.r.t. Re
  const double Nu1 = f8 * (Re1 - gnielinski::coeff_re_offset) * Pr / denom;
  const double dNu1 = f8 * Pr / denom; // d(Nu)/d(Re) at Re1

  // Normalised coordinate t in [0, 1]
  double h = Re1 - Re0;
  double t = (Re - Re0) / h;
  t = std::max(0.0, std::min(1.0, t)); // clamp outside [Re0, Re1]

  // Cubic Hermite basis
  double t2 = t * t;
  double t3 = t2 * t;
  double h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
  double h10 = t3 - 2.0 * t2 + t;
  double h01 = -2.0 * t3 + 3.0 * t2;
  double h11 = t3 - t2;

  return h00 * Nu0 + h10 * h * dNu0 + h01 * Nu1 + h11 * h * dNu1;
}

double nusselt_gnielinski(double Re, double Pr,
                          combaero::CorrelationStatus *status) {
  return nusselt_gnielinski(Re, Pr, friction_petukhov_clamped(Re), status);
}

NuAndDerivative nusselt_gnielinski_with_derivative(double Re, double Pr,
                                                   double f, double df_dRe) {
  using namespace gnielinski;
  if (Re <= blend_re_laminar) {
    return {NU_LAMINAR_CONST_T, 0.0};
  }
  const double f8 = f / 8.0;
  const double sqrt_f8 = std::sqrt(f8);
  const double pr_term = std::pow(Pr, 2.0 / 3.0) - 1.0;
  const double denom = 1.0 + coeff_prandtl_factor * sqrt_f8 * pr_term;
  // q = f8 / denom carries all the friction dependence; dq/df for the
  // chain rule through a Re-dependent f.
  const double q = f8 / denom;
  const double ddenom_df = coeff_prandtl_factor * pr_term / (16.0 * sqrt_f8);
  const double dq_df = (denom / 8.0 - f8 * ddenom_df) / (denom * denom);
  // d(q Pr)/dPr; the correlation is linear in q Pr at a given Re.
  const double ddenom_dPr = coeff_prandtl_factor * sqrt_f8 * (2.0 / 3.0) * (pr_term + 1.0) / Pr;
  const double dqPr_dPr = q * (1.0 - Pr * ddenom_dPr / denom);

  if (Re >= blend_re_turbulent) {
    const double nu = q * (Re - coeff_re_offset) * Pr;
    const double dnu = q * Pr + (Re - coeff_re_offset) * Pr * dq_df * df_dRe;
    return {nu, dnu, (Re - coeff_re_offset) * dqPr_dPr};
  }
  // C1 Hermite blend to laminar, as in nusselt_gnielinski; the turbulent
  // anchors depend on f, so a Re-dependent f moves them too.
  const double h = blend_re_turbulent - blend_re_laminar;
  const double nu1 = q * (blend_re_turbulent - coeff_re_offset) * Pr;
  const double dnu1 = q * Pr;
  const double dnu1_df = (blend_re_turbulent - coeff_re_offset) * Pr * dq_df;
  const double ddnu1_df = Pr * dq_df;
  const double t = (Re - blend_re_laminar) / h;
  const double t2 = t * t;
  const double t3 = t2 * t;
  const double h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
  const double h01 = -2.0 * t3 + 3.0 * t2;
  const double h11 = t3 - t2;
  const double nu = h00 * NU_LAMINAR_CONST_T + h01 * nu1 + h11 * h * dnu1;
  const double dnu_dt = (6.0 * t2 - 6.0 * t) * NU_LAMINAR_CONST_T +
                        (-6.0 * t2 + 6.0 * t) * nu1 +
                        (3.0 * t2 - 2.0 * t) * h * dnu1;
  const double dnu = dnu_dt / h +
                     (h01 * dnu1_df + h11 * h * ddnu1_df) * df_dRe;
  const double dnu_dPr =
      (h01 * (blend_re_turbulent - coeff_re_offset) + h11 * h) * dqPr_dPr;
  return {nu, dnu, dnu_dPr};
}

NuAndDerivative nusselt_gnielinski_smooth_with_derivative(double Re,
                                                          double Pr) {
  return nusselt_gnielinski_with_derivative(
      Re, Pr, friction_petukhov_clamped(Re), friction_petukhov_clamped_dRe(Re));
}

namespace {

// C1 smoothstep weight over [lo, hi] in Re: 0 below, 1 above, zero slope at
// both ends.
struct Weight {
  double w;
  double dw;
};

Weight smoothstep(double Re, double lo, double hi) {
  if (Re <= lo) {
    return {0.0, 0.0};
  }
  if (Re >= hi) {
    return {1.0, 0.0};
  }
  const double s = (Re - lo) / (hi - lo);
  return {s * s * (3.0 - 2.0 * s), 6.0 * s * (1.0 - s) / (hi - lo)};
}

}  // namespace

FrictionAndDerivative friction_turbulent_and_derivative(double Re, double e_D) {
  const FrictionAndDerivative smooth{friction_petukhov_clamped(Re),
                                     friction_petukhov_clamped_dRe(Re)};
  if (!(e_D > 0.0)) {
    return smooth;
  }
  const Weight w = smoothstep(Re, channel_transition::turbulent_start,
                              channel_transition::rough_full);
  if (w.w == 0.0) {
    return smooth;
  }
  const FrictionAndDerivative rough{friction_colebrook(Re, e_D),
                                    friction_colebrook_dRe(Re, e_D)};
  if (w.w == 1.0) {
    return rough;
  }
  return {w.w * rough.f + (1.0 - w.w) * smooth.f,
          w.dw * (rough.f - smooth.f) + w.w * rough.df_dRe +
              (1.0 - w.w) * smooth.df_dRe};
}

FrictionAndDerivative friction_channel_and_derivative(double Re, double e_D) {
  if (!(Re > 0.0)) {
    return {0.0, 0.0};
  }
  const FrictionAndDerivative lam{64.0 / Re, -64.0 / (Re * Re)};
  const Weight w = smoothstep(Re, channel_transition::laminar_end,
                              channel_transition::turbulent_start);
  if (w.w == 0.0) {
    return lam;
  }
  const FrictionAndDerivative turb = friction_turbulent_and_derivative(Re, e_D);
  if (w.w == 1.0) {
    return turb;
  }
  return {w.w * turb.f + (1.0 - w.w) * lam.f,
          w.dw * (turb.f - lam.f) + w.w * turb.df_dRe + (1.0 - w.w) * lam.df_dRe};
}

NuAndDerivative nusselt_channel_gnielinski_and_derivative(
    double Re, double Pr, double f_turb, double df_turb_dRe, double Nu_laminar) {
  const Weight w = smoothstep(Re, channel_transition::laminar_end,
                              channel_transition::turbulent_start);
  if (w.w == 0.0) {
    return {Nu_laminar, 0.0};
  }
  const NuAndDerivative turb =
      nusselt_gnielinski_with_derivative(Re, Pr, f_turb, df_turb_dRe);
  if (w.w == 1.0) {
    return turb;
  }
  return {w.w * turb.Nu + (1.0 - w.w) * Nu_laminar,
          w.dw * (turb.Nu - Nu_laminar) + w.w * turb.dNu_dRe, w.w * turb.dNu_dPr};
}

double nusselt_sieder_tate(double Re, double Pr, double mu_ratio,
                           combaero::CorrelationStatus *status) {
  if (!validation::is_finite_positive(mu_ratio)) {
    throw std::invalid_argument(
        "nusselt_sieder_tate: mu_ratio must be positive");
  }
  bool extrapolated = false;
  if (Re < 10000.0) {
    extrapolated = true;
    if (!status) {
      combaero::warn("nusselt_sieder_tate: Re = " + std::to_string(Re) +
                     " is below validated range [10000, inf]."
                     " Extrapolating power-law correlation; check results.");
    }
  }
  if (Pr < 0.7 || Pr > 16700.0) {
    extrapolated = true;
    if (!status) {
      combaero::warn("nusselt_sieder_tate: Pr = " + std::to_string(Pr) +
                     " is outside validated range [0.7, 16700]."
                     " Extrapolating; check results.");
    }
  }
  if (status) {
    *status = extrapolated ? combaero::CorrelationStatus::Extrapolated
                           : combaero::CorrelationStatus::Valid;
  }
  return sieder_tate::coeff_outer
         * std::pow(Re, sieder_tate::coeff_reynolds_exp)
         * std::pow(Pr, sieder_tate::coeff_prandtl_exp)
         * std::pow(mu_ratio, sieder_tate::coeff_viscosity_exp);
}

double nusselt_petukhov(double Re, double Pr, double f,
                        combaero::CorrelationStatus *status) {
  if (!validation::is_finite_positive(f)) {
    throw std::invalid_argument(
        "nusselt_petukhov: friction factor must be positive");
  }
  bool extrapolated = false;
  if (Re < 1.0e4 || Re > 5.0e6) {
    extrapolated = true;
    if (!status) {
      combaero::warn("nusselt_petukhov: Re = " + std::to_string(Re) +
                     " is outside validated range [1e4, 5e6]."
                     " Extrapolating; check results.");
    }
  }
  if (Pr < 0.5 || Pr > 2000.0) {
    extrapolated = true;
    if (!status) {
      combaero::warn("nusselt_petukhov: Pr = " + std::to_string(Pr) +
                     " is outside validated range [0.5, 2000]."
                     " Extrapolating; check results.");
    }
  }
  if (status) {
    *status = extrapolated ? combaero::CorrelationStatus::Extrapolated
                           : combaero::CorrelationStatus::Valid;
  }
  return nusselt_petukhov_with_partials(Re, Pr, f).Nu;
}

NuPetukhovPartials nusselt_petukhov_with_partials(double Re, double Pr, double f) {
  const double f8 = f / 8.0;
  const double sqrt_f8 = std::sqrt(f8);
  const double Pr_23 = std::pow(Pr, 2.0 / 3.0);
  const double b = petukhov_ht::coeff_prandtl_factor;
  const double denom = petukhov_ht::coeff_offset + b * sqrt_f8 * (Pr_23 - 1.0);
  const double dNu_dRe = f8 * Pr / denom;  // Nu is linear in Re at fixed f
  NuPetukhovPartials out;
  out.Nu = f8 * Re * Pr / denom;
  out.dNu_dRe = dNu_dRe;
  const double ddenom_dPr = b * sqrt_f8 * (2.0 / 3.0) * Pr_23 / Pr;
  out.dNu_dPr = Re * dNu_dRe * (1.0 / Pr - ddenom_dPr / denom);
  const double ddenom_df = b * (Pr_23 - 1.0) / (16.0 * sqrt_f8);
  out.dNu_df = Re * dNu_dRe * (1.0 / f - ddenom_df / denom);
  return out;
}

double nusselt_petukhov(double Re, double Pr,
                        combaero::CorrelationStatus *status) {
  double f =
      friction_petukhov_clamped(Re); // avoid log(0) in Petukhov
  return nusselt_petukhov(Re, Pr, f, status);
}

// -------------------------------------------------------------
// Helper Functions
// -------------------------------------------------------------

double htc_from_nusselt(double Nu, double k, double L) {
  if (!validation::is_finite_positive(L)) {
    throw std::invalid_argument(
        "htc_from_nusselt: characteristic length must be positive");
  }
  if (!validation::is_finite_positive(k)) {
    throw std::invalid_argument(
        "htc_from_nusselt: thermal conductivity must be positive");
  }
  return Nu * k / L;
}

// -------------------------------------------------------------
// Overall Heat Transfer Coefficient
// -------------------------------------------------------------

double overall_htc(const std::vector<double> &h_values,
                   const std::vector<double> &t_over_k) {
  if (h_values.empty()) {
    throw std::invalid_argument("overall_htc: at least one h value required");
  }

  double R_total = 0.0;

  // Add convective resistances: 1/h
  for (double h : h_values) {
    if (!(h > 0.0)) {
      throw std::invalid_argument("overall_htc: h values must be positive");
    }
    R_total += 1.0 / h;
  }

  // Add conductive resistances: t/k
  for (double tk : t_over_k) {
    if (!validation::is_finite_nonnegative(tk)) {
      throw std::invalid_argument(
          "overall_htc: t/k values must be non-negative");
    }
    R_total += tk;
  }

  return 1.0 / R_total;
}

double overall_htc_wall(double h_inner, double h_outer, double t_wall,
                        double k_wall, double R_fouling) {
  if (!validation::is_finite_positive(k_wall)) {
    throw std::invalid_argument("overall_htc_wall: k_wall must be positive");
  }
  return overall_htc_wall(h_inner, h_outer, std::vector<double>{t_wall / k_wall}, R_fouling);
}

double overall_htc_wall(double h_inner, double h_outer,
                        const std::vector<double> &t_over_k_layers) {
  return overall_htc({h_inner, h_outer}, t_over_k_layers);
}

double overall_htc_wall(double h_inner, double h_outer,
                        const std::vector<double> &t_over_k_layers,
                        double R_fouling) {
  if (!validation::is_finite_nonnegative(R_fouling)) {
    throw std::invalid_argument(
        "overall_htc_wall: R_fouling must be non-negative");
  }
  // Append fouling resistance to layers
  std::vector<double> all_resistances = t_over_k_layers;
  all_resistances.push_back(R_fouling);
  return overall_htc({h_inner, h_outer}, all_resistances);
}

double thermal_resistance(double h, double A) {
  if (!(h > 0.0) || !validation::is_finite_positive(A)) {
    throw std::invalid_argument("thermal_resistance: h and A must be positive");
  }
  return 1.0 / (h * A);
}

double thermal_resistance_wall(double thickness, double k, double A) {
  if (!validation::is_finite_nonnegative(thickness) || !validation::is_finite_positive(k) || !validation::is_finite_positive(A)) {
    throw std::invalid_argument("thermal_resistance_wall: invalid parameters");
  }
  return thickness / (k * A);
}

// -------------------------------------------------------------
// Log Mean Temperature Difference (LMTD)
// -------------------------------------------------------------

double lmtd(double dT1, double dT2) {
  if (!validation::is_finite_positive(dT1) || !validation::is_finite_positive(dT2)) {
    throw std::invalid_argument(
        "lmtd: temperature differences must be positive");
  }

  // If dT1 ~= dT2, use arithmetic mean to avoid 0/0
  double ratio = dT1 / dT2;
  if (std::abs(ratio - 1.0) < 1e-6) {
    return (dT1 + dT2) / 2.0;
  }

  return (dT1 - dT2) / std::log(ratio);
}

double lmtd_counterflow(double T_hot_in, double T_hot_out, double T_cold_in,
                        double T_cold_out) {
  double dT1 = T_hot_in - T_cold_out;
  double dT2 = T_hot_out - T_cold_in;
  return lmtd(dT1, dT2);
}

double lmtd_parallelflow(double T_hot_in, double T_hot_out, double T_cold_in,
                         double T_cold_out) {
  double dT1 = T_hot_in - T_cold_in;
  double dT2 = T_hot_out - T_cold_out;
  return lmtd(dT1, dT2);
}

// -------------------------------------------------------------
// Temperature Profile Through Wall
// -------------------------------------------------------------

std::vector<double>
wall_temperature_profile(double T_hot, double T_cold, double h_hot,
                         double h_cold, const std::vector<double> &t_over_k,
                         double R_fouling, double &q) {

  if (!(h_hot > 0.0) || !(h_cold > 0.0)) {
    throw std::invalid_argument(
        "wall_temperature_profile: HTCs must be positive");
  }

  // Total thermal resistance per unit area [m^2*K/W]
  double R_total = 1.0 / h_hot + 1.0 / h_cold + R_fouling;
  for (double r : t_over_k) {
    if (!validation::is_finite_nonnegative(r)) {
      throw std::invalid_argument(
          "wall_temperature_profile: t/k values must be non-negative");
    }
    R_total += r;
  }

  // Heat flux (constant through all layers)
  q = (T_hot - T_cold) / R_total;

  // Build temperature profile
  // Start from hot side, subtract temperature drops
  std::vector<double> temps;
  temps.reserve(t_over_k.size() + 1);

  // Hot surface temperature (after convective resistance)
  double T = T_hot - q / h_hot;
  temps.push_back(T);

  // Temperature at each layer interface
  for (double r : t_over_k) {
    T -= q * r;
    temps.push_back(T);
  }

  return temps;
}

std::vector<double>
wall_temperature_profile(double T_hot, double T_cold, double h_hot,
                         double h_cold, const std::vector<double> &t_over_k,
                         double R_fouling) {
  double q_unused;
  return wall_temperature_profile(T_hot, T_cold, h_hot, h_cold, t_over_k,
                                  R_fouling, q_unused);
}

// -------------------------------------------------------------
// Heat Flux from Measured Temperature
// -------------------------------------------------------------

double heat_flux_from_T_at_edge(double T_measured, std::size_t edge_idx,
                                double T_hot, double T_cold, double h_hot,
                                double h_cold,
                                const std::vector<double> &t_over_k) {

  std::size_t n_layers = t_over_k.size();
  if (edge_idx > n_layers) {
    throw std::invalid_argument(
        "heat_flux_from_T_at_edge: edge_idx out of range (max = " +
        std::to_string(n_layers) + ")");
  }

  if (!(h_hot > 0.0) || !(h_cold > 0.0)) {
    throw std::invalid_argument(
        "heat_flux_from_T_at_edge: HTCs must be positive");
  }

  // Thermal resistance from hot bulk to edge
  double R_hot_to_edge = 1.0 / h_hot; // convective resistance
  for (std::size_t i = 0; i < edge_idx; ++i) {
    R_hot_to_edge += t_over_k[i];
  }

  // Thermal resistance from edge to cold bulk
  double R_edge_to_cold = 0.0;
  for (std::size_t i = edge_idx; i < n_layers; ++i) {
    R_edge_to_cold += t_over_k[i];
  }
  R_edge_to_cold += 1.0 / h_cold; // convective resistance

  // Heat flux: q = (T_hot - T_measured) / R_hot_to_edge
  //          = (T_measured - T_cold) / R_edge_to_cold
  // Both should give same q in steady state
  // Use the side with larger resistance for better numerical stability
  if (R_hot_to_edge >= R_edge_to_cold) {
    return (T_hot - T_measured) / R_hot_to_edge;
  } else {
    return (T_measured - T_cold) / R_edge_to_cold;
  }
}

double heat_flux_from_T_at_depth(double T_measured, double depth_from_hot,
                                 double T_hot, [[maybe_unused]] double T_cold,
                                 double h_hot, double h_cold,
                                 const std::vector<double> &thicknesses,
                                 const std::vector<double> &conductivities) {

  if (thicknesses.size() != conductivities.size()) {
    throw std::invalid_argument("heat_flux_from_T_at_depth: thicknesses and "
                                "conductivities must have same size");
  }
  if (!validation::is_finite_nonnegative(depth_from_hot)) {
    throw std::invalid_argument(
        "heat_flux_from_T_at_depth: depth must be non-negative");
  }
  if (!(h_hot > 0.0) || !(h_cold > 0.0)) {
    throw std::invalid_argument(
        "heat_flux_from_T_at_depth: HTCs must be positive");
  }

  // Calculate total wall thickness
  double total_thickness = 0.0;
  for (double t : thicknesses) {
    total_thickness += t;
  }

  if (depth_from_hot > total_thickness) {
    throw std::invalid_argument(
        "heat_flux_from_T_at_depth: depth exceeds total wall thickness (" +
        std::to_string(total_thickness) + " m)");
  }

  // Find which layer the depth is in and compute resistance to that point
  double R_hot_to_point = 1.0 / h_hot; // convective resistance
  double cumulative_depth = 0.0;

  for (std::size_t i = 0; i < thicknesses.size(); ++i) {
    double layer_end = cumulative_depth + thicknesses[i];

    if (depth_from_hot <= layer_end) {
      // Point is in this layer
      double depth_in_layer = depth_from_hot - cumulative_depth;
      R_hot_to_point += depth_in_layer / conductivities[i];
      break;
    } else {
      // Point is past this layer
      R_hot_to_point += thicknesses[i] / conductivities[i];
      cumulative_depth = layer_end;
    }
  }

  // q = (T_hot - T_measured) / R_hot_to_point
  return (T_hot - T_measured) / R_hot_to_point;
}

double bulk_T_from_edge_T_and_q(double T_measured, std::size_t edge_idx,
                                double q, double h_hot, double h_cold,
                                const std::vector<double> &t_over_k,
                                const std::string &solve_for) {

  std::size_t n_layers = t_over_k.size();
  if (edge_idx > n_layers) {
    throw std::invalid_argument(
        "bulk_T_from_edge_T_and_q: edge_idx out of range (max = " +
        std::to_string(n_layers) + ")");
  }

  if (!(h_hot > 0.0) || !(h_cold > 0.0)) {
    throw std::invalid_argument(
        "bulk_T_from_edge_T_and_q: HTCs must be positive");
  }

  if (solve_for == "hot") {
    // T_hot = T_measured + q * R_hot_to_edge
    double R_hot_to_edge = 1.0 / h_hot;
    for (std::size_t i = 0; i < edge_idx; ++i) {
      R_hot_to_edge += t_over_k[i];
    }
    return T_measured + q * R_hot_to_edge;
  } else if (solve_for == "cold") {
    // T_cold = T_measured - q * R_edge_to_cold
    double R_edge_to_cold = 0.0;
    for (std::size_t i = edge_idx; i < n_layers; ++i) {
      R_edge_to_cold += t_over_k[i];
    }
    R_edge_to_cold += 1.0 / h_cold;
    return T_measured - q * R_edge_to_cold;
  } else {
    throw std::invalid_argument(
        "bulk_T_from_edge_T_and_q: solve_for must be 'hot' or 'cold'");
  }
}

// -------------------------------------------------------------
// Temperature Sensitivity
// -------------------------------------------------------------

std::pair<double, double> dT_edge_dT_bulk(std::size_t edge_idx, double h_hot,
                                          double h_cold,
                                          const std::vector<double> &t_over_k) {

  std::size_t n_layers = t_over_k.size();
  if (edge_idx > n_layers) {
    throw std::invalid_argument(
        "dT_edge_dT_bulk: edge_idx out of range (max = " +
        std::to_string(n_layers) + ")");
  }

  if (!(h_hot > 0.0) || !(h_cold > 0.0)) {
    throw std::invalid_argument("dT_edge_dT_bulk: HTCs must be positive");
  }

  // Total thermal resistance
  double R_total = 1.0 / h_hot + 1.0 / h_cold;
  for (double r : t_over_k) {
    R_total += r;
  }

  // Resistance from hot bulk to edge
  double R_hot_to_edge = 1.0 / h_hot;
  for (std::size_t i = 0; i < edge_idx; ++i) {
    R_hot_to_edge += t_over_k[i];
  }

  // Resistance from edge to cold bulk
  double R_edge_to_cold = R_total - R_hot_to_edge;

  // Sensitivities
  // T_edge = T_hot * (R_edge_to_cold / R_total) + T_cold * (R_hot_to_edge /
  // R_total)
  double dT_dT_hot = R_edge_to_cold / R_total;
  double dT_dT_cold = R_hot_to_edge / R_total;

  return {dT_dT_hot, dT_dT_cold};
}

double dT_edge_dT_hot(std::size_t edge_idx, double h_hot, double h_cold,
                      const std::vector<double> &t_over_k) {
  return dT_edge_dT_bulk(edge_idx, h_hot, h_cold, t_over_k).first;
}

double dT_edge_dT_cold(std::size_t edge_idx, double h_hot, double h_cold,
                       const std::vector<double> &t_over_k) {
  return dT_edge_dT_bulk(edge_idx, h_hot, h_cold, t_over_k).second;
}

double dT_edge_dq(std::size_t edge_idx, double h_hot,
                  const std::vector<double> &t_over_k) {

  std::size_t n_layers = t_over_k.size();
  if (edge_idx > n_layers) {
    throw std::invalid_argument("dT_edge_dq: edge_idx out of range (max = " +
                                std::to_string(n_layers) + ")");
  }

  if (!(h_hot > 0.0)) {
    throw std::invalid_argument("dT_edge_dq: h_hot must be positive");
  }

  // T_edge = T_hot - q * R_hot_to_edge
  // dT_edge/dq = -R_hot_to_edge
  double R_hot_to_edge = 1.0 / h_hot;
  for (std::size_t i = 0; i < edge_idx; ++i) {
    R_hot_to_edge += t_over_k[i];
  }

  return -R_hot_to_edge;
}

// -------------------------------------------------------------
// NTU-Effectiveness Method
// -------------------------------------------------------------

double effectiveness_counterflow(double NTU, double C_r) {
  if (!(NTU >= 0.0)) {
    throw std::invalid_argument(
        "effectiveness_counterflow: NTU must be non-negative");
  }
  if (!validation::is_finite_nonnegative(C_r) || C_r > 1) {
    throw std::invalid_argument(
        "effectiveness_counterflow: C_r must be in [0, 1]");
  }

  // Special case: C_r = 1 (balanced heat exchanger)
  if (std::abs(C_r - 1.0) < 1e-10) {
    return NTU / (1.0 + NTU);
  }

  // Special case: C_r = 0 (one fluid has infinite capacity, e.g.,
  // condenser/evaporator)
  if (C_r < 1e-10) {
    return 1.0 - std::exp(-NTU);
  }

  // General case
  double exp_term = std::exp(-NTU * (1.0 - C_r));
  return (1.0 - exp_term) / (1.0 - C_r * exp_term);
}

double effectiveness_parallelflow(double NTU, double C_r) {
  if (!(NTU >= 0.0)) {
    throw std::invalid_argument(
        "effectiveness_parallelflow: NTU must be non-negative");
  }
  if (!validation::is_finite_nonnegative(C_r) || C_r > 1) {
    throw std::invalid_argument(
        "effectiveness_parallelflow: C_r must be in [0, 1]");
  }

  // Special case: C_r = 0
  if (C_r < 1e-10) {
    return 1.0 - std::exp(-NTU);
  }

  // General case
  return (1.0 - std::exp(-NTU * (1.0 + C_r))) / (1.0 + C_r);
}

// -------------------------------------------------------------
// State-based convenience functions
// -------------------------------------------------------------

// VDI Heat Atlas transition (vdi_transition, heat_transfer.h) for a
// turbulent-only correlation nu_turb(Re): laminar Nu below 2300, the linear
// interpolation to nu_turb(1e4) up to 1e4, nu_turb above.
template <class Fn>
static double vdi_transition_blend(double Re, bool heating, Fn &&nu_turb) {
  const double Nu_lam = heating ? NU_LAMINAR_CONST_T : NU_LAMINAR_CONST_Q;
  if (Re < vdi_transition::re_laminar) {
    return Nu_lam;
  }
  if (Re >= vdi_transition::re_turbulent) {
    return nu_turb(Re);
  }
  const double g = (Re - vdi_transition::re_laminar) /
                   (vdi_transition::re_turbulent - vdi_transition::re_laminar);
  return (1.0 - g) * Nu_lam + g * nu_turb(vdi_transition::re_turbulent);
}

double nusselt_circular_channel(const State &s, double velocity, double diameter,
                                bool heating, double roughness) {
    if (!validation::is_finite_positive(velocity)) {
        throw std::invalid_argument("nusselt_circular_channel: velocity must be positive");
    }
    if (!validation::is_finite_positive(diameter)) {
        throw std::invalid_argument("nusselt_circular_channel: diameter must be positive");
    }

  // Re = rho * V * D / mu
  double rho = s.rho();
  double mu = s.mu();
  double Re = rho * velocity * diameter / mu;
  double Pr = s.Pr();

  // Laminar below 2300, Gnielinski above 3000, C1 between (#448).
  const double Nu_lam = heating ? NU_LAMINAR_CONST_T : NU_LAMINAR_CONST_Q;
  const auto ft = friction_turbulent_and_derivative(Re, roughness / diameter);
  return nusselt_channel_gnielinski_and_derivative(Re, Pr, ft.f, ft.df_dRe,
                                                    Nu_lam)
      .Nu;
}

double htc_circular_channel(const State &s, double velocity, double diameter,
                            bool heating, double roughness) {
    double Nu = nusselt_circular_channel(s, velocity, diameter, heating, roughness);
    double k = s.k();
    return htc_from_nusselt(Nu, k, diameter);
}

std::tuple<double, double, double>
htc_circular_channel(double T, double P, const std::vector<double> &X,
                     double velocity, double diameter,
                     const std::string &correlation, bool heating,
                     double mu_ratio, double roughness) {
    if (!validation::is_finite_positive(velocity)) {
        throw std::invalid_argument("htc_circular_channel: velocity must be positive");
    }
    if (!validation::is_finite_positive(diameter)) {
        throw std::invalid_argument("htc_circular_channel: diameter must be positive");
    }
    if (!validation::is_finite_positive(T)) {
        throw std::invalid_argument("htc_circular_channel: temperature must be positive");
    }
    if (!validation::is_finite_positive(P)) {
        throw std::invalid_argument("htc_circular_channel: pressure must be positive");
    }

  // Compute thermodynamic and transport properties
  double rho = density(T, P, X);
  double mu = viscosity(T, P, X);
  double k = thermal_conductivity(T, P, X);
  [[maybe_unused]] double cp = cp_mass(T, X);
  double Pr = prandtl(T, P, X);

  // Reynolds number
  double Re = rho * velocity * diameter / mu;

  // Select correlation and compute Nusselt number
  double Nu;

  if (correlation == "gnielinski") {
    // Laminar below 2300, Gnielinski above 3000, C1 between (#448).
    const double Nu_lam = heating ? NU_LAMINAR_CONST_T : NU_LAMINAR_CONST_Q;
    const auto ft = friction_turbulent_and_derivative(Re, roughness / diameter);
    Nu = nusselt_channel_gnielinski_and_derivative(Re, Pr, ft.f, ft.df_dRe,
                                                    Nu_lam)
             .Nu;
  } else if (correlation == "dittus_boelter") {
    // Dittus-Boelter: Re > 10000, 0.6 < Pr < 160
    Nu = vdi_transition_blend(Re, heating, [&](double Re_t) {
      return nusselt_dittus_boelter(Re_t, Pr, heating);
    });
  } else if (correlation == "sieder_tate") {
    // Sieder-Tate: Re > 10000, 0.7 < Pr < 16700
    Nu = vdi_transition_blend(Re, heating, [&](double Re_t) {
      return nusselt_sieder_tate(Re_t, Pr, mu_ratio);
    });
  } else if (correlation == "petukhov") {
    // Petukhov: 1e4 < Re < 5e6, 0.5 < Pr < 2000
    Nu = vdi_transition_blend(Re, heating, [&](double Re_t) {
      return nusselt_petukhov(Re_t, Pr, friction_petukhov(Re_t));
    });
  } else {
    throw std::invalid_argument("htc_circular_channel: unknown correlation '" +
                                correlation + "'. " +
                                "Valid options: 'gnielinski', "
                                "'dittus_boelter', 'sieder_tate', 'petukhov'");
  }

  // Heat transfer coefficient
  double h = htc_from_nusselt(Nu, k, diameter);

  return std::make_tuple(h, Nu, Re);
}

// -------------------------------------------------------------
// Internal helper: build ChannelResult from common fields
// -------------------------------------------------------------

static ChannelResult make_channel_result(double h, double Nu, double Re,
                                         double Pr, double f, double dP,
                                         double M, double T_aw, double T_hot) {
  double q = std::numeric_limits<double>::quiet_NaN();
  if (std::isfinite(T_hot)) {
    q = h * (T_aw - T_hot);
  }
  return ChannelResult{h, Nu, Re, Pr, f, dP, M, T_aw, q};
}


// -------------------------------------------------------------
// channel_smooth
// -------------------------------------------------------------

ChannelResult
channel_smooth(double T, double P, const std::vector<double> &X,
               double velocity, double diameter, double length,
               double T_hot, const std::string &correlation,
                             bool heating, double mu_ratio, double roughness,
                             double Nu_multiplier, double f_multiplier,
                             double flow_area) {
  // Use absolute velocity: Re, Nu, f, and dP are sign-independent.
  // Negative velocity can arise from reversed flow during Newton iteration
  // or from negative mass-flow boundary conditions.
  velocity = std::abs(velocity);
  if (!validation::is_finite_positive(diameter)) {
    throw std::invalid_argument("channel_smooth: diameter must be positive");
  }
  if (!validation::is_finite_nonnegative(length)) {
    throw std::invalid_argument("channel_smooth: length must be non-negative");
  }

  // Fluid properties and their derivatives
  auto [rho, drho_dT, drho_dP] = solver::density_and_jacobians(T, P, X);
  auto [mu, dmu_dT, dmu_dP] = solver::viscosity_and_jacobians(T, P, X);
  double k = thermal_conductivity(T, P, X);
  double Pr = prandtl(T, P, X);

  // Reynolds number
  double Re = (velocity > 0.0) ? rho * velocity * diameter / mu : 0.0;

  // Friction factor: 64/Re below 2300, turbulent above 3000, C1 between;
  // rough walls blend Petukhov into Colebrook over 3000-4000 (#448).
  const double e_D = roughness / diameter;
  const FrictionAndDerivative f_chan = friction_channel_and_derivative(Re, e_D);
  // f_multiplier applies to every friction the correlations see, so the
  // Gnielinski/Petukhov Nu and its derivative use the multiplied value.
  double f = f_chan.f * f_multiplier;

  // Nusselt number
  const double Nu_lam = heating ? NU_LAMINAR_CONST_T : NU_LAMINAR_CONST_Q;
  FrictionAndDerivative f_turb{};
  NuAndDerivative nu_gn{};
  double Nu;
  // Turbulent-only correlations: d(Nu)/dRe and d(Nu)/dPr before Nu_multiplier.
  double dNu_dRe_raw = 0.0;
  double dNu_dPr_raw = 0.0;
  if (correlation == "gnielinski") {
    // Gnielinski sees the TURBULENT friction, never the laminar-blended one.
    f_turb = friction_turbulent_and_derivative(Re, e_D);
    f_turb.f *= f_multiplier;
    f_turb.df_dRe *= f_multiplier;
    nu_gn = nusselt_channel_gnielinski_and_derivative(Re, Pr, f_turb.f,
                                                      f_turb.df_dRe, Nu_lam);
    Nu = nu_gn.Nu;
  } else if (correlation == "dittus_boelter" || correlation == "sieder_tate" ||
             correlation == "petukhov") {
    // Turbulent-only (Re >= 1e4): exact there; laminar below 2300; the VDI
    // Heat Atlas interpolation between (vdi_transition, heat_transfer.h).
    // Each partial is taken at Re_t = max(Re, 1e4), where the correlation is
    // evaluated.
    struct Turb {
      double Nu, dRe, dPr;
    };
    auto turb = [&](double Re_t) -> Turb {
      if (correlation == "dittus_boelter") {
        const double n = heating ? 0.4 : 0.3;
        const double v = nusselt_dittus_boelter(Re_t, Pr, heating);
        return {v, 0.8 * v / Re_t, n * v / Pr};
      }
      if (correlation == "sieder_tate") {
        const double v = nusselt_sieder_tate(Re_t, Pr, mu_ratio);
        return {v, 0.8 * v / Re_t, v / (3.0 * Pr)};
      }
      // Petukhov with the channel friction it sees (f_multiplier included).
      const FrictionAndDerivative fc = friction_channel_and_derivative(Re_t, e_D);
      const double f_t = fc.f * f_multiplier;
      const double v = nusselt_petukhov(Re_t, Pr, f_t);  // warns out of range
      const NuPetukhovPartials p = nusselt_petukhov_with_partials(Re_t, Pr, f_t);
      return {v, p.dNu_dRe + p.dNu_df * fc.df_dRe * f_multiplier, p.dNu_dPr};
    };
    if (Re < vdi_transition::re_laminar) {
      Nu = Nu_lam;
    } else if (Re < vdi_transition::re_turbulent) {
      const Turb t = turb(vdi_transition::re_turbulent);
      const double span = vdi_transition::re_turbulent - vdi_transition::re_laminar;
      const double g = (Re - vdi_transition::re_laminar) / span;
      Nu = (1.0 - g) * Nu_lam + g * t.Nu;
      dNu_dRe_raw = (t.Nu - Nu_lam) / span;
      dNu_dPr_raw = g * t.dPr;
    } else {
      const Turb t = turb(Re);
      Nu = t.Nu;
      dNu_dRe_raw = t.dRe;
      dNu_dPr_raw = t.dPr;
    }
  } else {
    throw std::invalid_argument("channel_smooth: unknown correlation '" +
                                correlation + "'");
  }

  // Apply Nu multiplier
  Nu *= Nu_multiplier;

  double h = htc_from_nusselt(Nu, k, diameter);
  double dP = (velocity > 0.0)
                  ? f * (length / diameter) * (rho * velocity * velocity / 2.0)
                  : 0.0;

  // Mach number and T_aw -- always continuous
  double a = speed_of_sound(T, X);
  double M = (a > 0.0) ? velocity / a : 0.0;
  const bool turbulent_flow = true;
  double T_aw = T_adiabatic_wall(T, velocity, T, P, X, turbulent_flow);

  // Compute Jacobians
  // Note: For network solver, mdot is the independent variable, not velocity
  // velocity = mdot / (rho * A_cross), where A_cross = pi/4 * D^2
  // We compute derivatives w.r.t. mdot and T

  ChannelResult result = make_channel_result(h, Nu, Re, Pr, f, dP, M, T_aw, T_hot);

  // At rest too: h (laminar) and T_aw = T move with the gas's state there as
  // at any small flow (#1633). They were left at 0, dT_aw/dT included.
  {
    // The flow area velocity was taken on: the caller's when given (a
    // non-circular channel), else circular (#463).
    double A_cross = (std::isfinite(flow_area) && flow_area > 0.0)
                         ? flow_area
                         : M_PI / 4.0 * diameter * diameter;
    double mdot = rho * velocity * A_cross;

    // k(T), and Pr = cp mu / k
    const TransportDerivatives tr = transport_and_dT(T, P, X);
    const double dk_dT = tr.dk_dT;
    const double dlncp_dT = dcp_dT(T, X) / cp(T, X);
    const double dPr_dT = Pr * (dlncp_dT + tr.dmu_dT / tr.mu - tr.dk_dT / tr.k);

    // Chain rule: dRe/dmdot and dRe/dT
    // Re = rho * v * D / mu = mdot * D / (A_cross * mu)
    // At constant mdot: dRe/dT = -Re * dmu/dT / mu (no rho dependence)
    double dRe_dmdot = diameter / (A_cross * mu);
    double dRe_dT = -Re * dmu_dT / mu;

    // Get Nu and f derivatives w.r.t. Re and Pr (these depend on correlation)
    double dNu_dRe = 0.0;
    double dNu_dPr = 0.0;
    double df_dRe = 0.0;

    // Friction derivative: exact in every regime and band (#448) -- the
    // previous Petukhov formula ignored the Re 3000 clamp and Colebrook used
    // a central difference.
    df_dRe = f_chan.df_dRe * f_multiplier;

    if (correlation == "gnielinski") {
      // Exact total derivative through the laminar/turbulent blend and the
      // friction chain (previously a central difference whose stencil used
      // the unclamped Petukhov friction).
      dNu_dRe = nu_gn.dNu_dRe * Nu_multiplier;
      dNu_dPr = nu_gn.dNu_dPr * Nu_multiplier;
    } else {
      // Turbulent-only correlations: partials from the value section (the
      // VDI transition's are exact; laminar's are zero).
      dNu_dRe = dNu_dRe_raw * Nu_multiplier;
      dNu_dPr = dNu_dPr_raw * Nu_multiplier;
    }

    // dh/dmdot = (dh/dNu) * (dNu/dRe) * (dRe/dmdot) = (k/D) * dNu/dRe * dRe/dmdot
    result.dh_dmdot = (k / diameter) * dNu_dRe * dRe_dmdot;

    // dh/dT: Full chain rule h = Nu(Re, Pr) * k(T) / D
    // dh/dT = (1/D) * [k * (dNu/dRe * dRe/dT + dNu/dPr * dPr/dT) + Nu * dk/dT]
    result.dh_dT = (1.0 / diameter) * (k * (dNu_dRe * dRe_dT + dNu_dPr * dPr_dT) + Nu * dk_dT);

    // ddP/dmdot: dP = f * (L/D) * (rho * v^2 / 2)
    // v = mdot / (rho * A), so v^2 = mdot^2 / (rho^2 * A^2)
    // dP = f * (L/D) * mdot^2 / (2 * rho * A^2)
    // d(dP)/dmdot = (df/dRe * dRe/dmdot) * (L/D) * mdot^2/(2*rho*A^2) + f*(L/D)*mdot/(rho*A^2)
    double dP_factor = (length / diameter) / (2.0 * rho * A_cross * A_cross);
    // At rest f = 64/Re is singular and dP = (f Re) mu mdot (L/D) / (2 rho A D)
    // with f Re = 64: the one-sided slope, as the stream starts.
    result.ddP_dmdot =
        Re > 0.0 ? df_dRe * dRe_dmdot * dP_factor * mdot * mdot
                       + f * (length / diameter) * mdot / (rho * A_cross * A_cross)
                 : 64.0 * f_multiplier * dP_factor * mu * A_cross / diameter;
    // mdot = rho * velocity * A_cross at fixed rho, so d(mdot)/d(velocity) = rho * A_cross
    result.ddP_dvelocity = result.ddP_dmdot * rho * A_cross;

    // d(dP)/dT: includes df/dT and drho/dT terms
    // dP = f * (L/D) * mdot^2 / (2*rho*A^2), so d(dP)/dT has df/dT and d(1/rho)/dT = -drho/dT/rho^2
    result.ddP_dT = df_dRe * dRe_dT * dP_factor * mdot * mdot
                  - f * (length / diameter) * velocity * velocity / 2.0 * drho_dT;

    // dq/dmdot and dq/dT: q = h * (T_aw - T_hot)
    // Full product rule: dq/dx = dh/dx * (T_aw - T_hot) + h * dT_aw/dx
    // T_aw derivatives -- always computed so Python relay can use them
    // T_aw = T + r * v^2 / (2*cp), where v = mdot/(rho*A), r = Pr^(1/3)
    double cp_mass_val = cp_mass(T, X);
    double r = std::cbrt(Pr);

    // dT_aw/dmdot = r * v / (cp * rho * A)
    result.dT_aw_dmdot = r * velocity / (cp_mass_val * rho * A_cross);

    // At fixed mdot v ~ 1/rho, so T_aw - T ~ Pr^(1/3) / (rho^2 cp).
    result.dT_aw_dT =
        1.0 + (T_aw - T) * (dPr_dT / (3.0 * Pr) - 2.0 * drho_dT / rho - dlncp_dT);
    // At fixed mdot, v ~ 1/rho ~ 1/P (ideal gas): T_aw - T ~ 1/P^2 (#496).
    result.dT_aw_dP = (P > 0.0) ? -2.0 * (T_aw - T) / P : 0.0;

    // Composition (#717), at fixed mdot, T and P. Re = mdot D/(A mu) moves
    // with mu alone; Pr = cp mu/k; h = Nu k/D; T_aw - T = r v^2/(2 cp) with
    // r = Pr^(1/3) and v = mdot/(rho A), rho ~ MW. Mole-fraction partials
    // (cp and MW taken linear in X), then mapped to mass fractions.
    {
      const auto tx = transport_and_dX(T, P, X);
      const std::size_t n = X.size();
      const double MW = mwmix(X) / 1000.0;  // kg/mol
      const double rise = T_aw - T;
      std::vector<double> dh_dX(n, 0.0);
      std::vector<double> dTaw_dX(n, 0.0);
      for (std::size_t j = 0; j < n; ++j) {
        const double W = species_molar_mass(j) / 1000.0;
        const double dcp = (cp_species(j, T) - cp_mass_val * W) / MW;
        const double dRe = -Re * tx.dmu_dX[j] / mu;
        const double dPr = Pr * (dcp / cp_mass_val + tx.dmu_dX[j] / mu - tx.dk_dX[j] / k);
        dh_dX[j] = (k * (dNu_dRe * dRe + dNu_dPr * dPr) + Nu * tx.dk_dX[j]) / diameter;
        dTaw_dX[j] = rise * (dPr / (3.0 * Pr) - 2.0 * W / MW - dcp / cp_mass_val);
      }
      result.dh_dY = mole_gradient_to_mass(X, dh_dX);
      result.dT_aw_dY = mole_gradient_to_mass(X, dTaw_dX);
    }

    if (std::isfinite(T_hot)) {
      double dT_diff = result.T_aw - T_hot;
      result.dq_dmdot = result.dh_dmdot * dT_diff + h * result.dT_aw_dmdot;
      result.dq_dT = result.dh_dT * dT_diff + h * result.dT_aw_dT;
      result.dq_dT_hot = -h;
    }
  }

  return result;
}

// -------------------------------------------------------------
// wall_coupling_and_jacobian
// -------------------------------------------------------------

WallCouplingResult wall_coupling_and_jacobian(
    double h_a, double T_aw_a,
    double h_b, double T_aw_b,
    double t_over_k,
    double A) {
  return wall_coupling_and_jacobian(h_a, T_aw_a, h_b, T_aw_b,
                                    std::vector<double>{t_over_k}, A, 0.0);
}

namespace {
// h above WALL_HTC_KNEE as is; below it knee^2 / (2 knee - h): C1 at the
// knee, monotone, strictly positive and decaying only like 1/|h| (an
// exponential tail underflows to 0 within a few knees and makes R infinite),
// so an iterate whose correlation went to h <= 0 still sees a finite wall
// and a derivative of the h actually used (#481).
std::pair<double, double> floored_htc(double h) {
  if (h >= WALL_HTC_KNEE) {
    return {h, 1.0};
  }
  const double k = WALL_HTC_KNEE;
  const double d = 2.0 * k - h;
  return {k * k / d, k * k / (d * d)};
}
}  // namespace

WallCouplingResult wall_coupling_and_jacobian(
    double h_a, double T_aw_a,
    double h_b, double T_aw_b,
    const std::vector<double> &t_over_k_layers,
    double A,
    double R_fouling) {
  WallCouplingResult result;

  // Total conductive resistance
  double R_wall = R_fouling;
  for (double tk : t_over_k_layers) {
    R_wall += tk;
  }

  const auto [ha, dha] = floored_htc(h_a);
  const auto [hb, dhb] = floored_htc(h_b);
  const double R_a = 1.0 / ha;
  const double R_b = 1.0 / hb;
  double R_total = R_a + R_wall + R_b;
  double U = 1.0 / R_total;

  // Heat transfer rate: Q = U * A * (T_aw_a - T_aw_b)
  double dT = T_aw_a - T_aw_b;
  result.Q = U * A * dT;

  // T_hot on side A (surface temperature)
  result.T_hot = T_aw_a - dT * (R_a / R_total);

  // dQ/dh = A dT dU/dh, dU/dh_a = (R_a / R_total)^2 at the floored h, times
  // the floor's own slope.
  const double factor_a = R_a / R_total;
  const double factor_b = R_b / R_total;
  result.dQ_dT_aw_a = U * A;

  result.dQ_dh_a = (factor_a * factor_a) * A * dT * dha;
  result.dQ_dh_b = (factor_b * factor_b) * A * dT * dhb;

  result.dQ_dT_aw_b = -U * A;
  // dQ/dR_wall = -A dT / R_total^2.
  result.dQ_dR_wall = -U * U * A * dT;

  return result;
}

namespace {
// g(x) = (1 - e^-x) / x and its slope as g', x g' and x^2 g' (x >= 0): the
// last two stay finite as x -> inf (0 and -1) where g' alone underflows.
struct ExchangeG {
  double g;
  double gp;
  double xgp;
  double x2gp;
};

ExchangeG exchange_g(double x) {
  if (!std::isfinite(x)) {
    return {0.0, 0.0, 0.0, -1.0};
  }
  if (x < 1e-4) {
    const double g = 1.0 - x / 2.0 + x * x / 6.0;
    const double gp = -0.5 + x / 3.0 - x * x / 8.0;
    return {g, gp, x * gp, x * x * gp};
  }
  const double em = std::exp(-x);
  const double g = -std::expm1(-x) / x;
  return {g, (em - g) / x, em - g, x * (em - g)};
}

// (UA w)^2 g'(x) with x = UA D, w <= ... any inverse capacity: directly where
// x is small (D may vanish), as (w / D)^2 x^2 g'(x) where it is not (g' may
// underflow).
double scaled_gp(double UA, double w, double D, const ExchangeG& gv, double x) {
  if (x < 1.0) {
    const double t = UA * w;
    return t * t * gv.gp;
  }
  const double r = w / D;
  return r * r * gv.x2gp;
}

// K = Q / dT [W/K] and its partials in UA, C_a, C_b.
struct ExchangeK {
  double K;
  double dK_dUA;
  double dK_dCa;
  double dK_dCb;
};

ExchangeK exchange_conductance(double UA, double C_a, double C_b, bool counterflow) {
  if (!(UA > 0.0)) {
    return {0.0, 1.0, 0.0, 0.0};
  }
  // A stream that does not flow takes no heat: Q -> C dT as C -> 0. With
  // both stopped K(C_a, 0) = K(0, C_b) = 0 for any C, so both partials are
  // 0 (#1245); 0.5 each was the slope along C_a = C_b, not a partial.
  if (C_a <= 0.0 && C_b <= 0.0) {
    return {0.0, 0.0, 0.0, 0.0};
  }
  if (C_a <= 0.0) {
    return {0.0, 0.0, 1.0, 0.0};
  }
  if (C_b <= 0.0) {
    return {0.0, 0.0, 0.0, 1.0};
  }
  const double w_a = std::isinf(C_a) ? 0.0 : 1.0 / C_a;
  const double w_b = std::isinf(C_b) ? 0.0 : 1.0 / C_b;
  if (w_a == 0.0 && w_b == 0.0) {
    return {UA, 1.0, 0.0, 0.0};  // two reservoirs: NTU = 0
  }
  if (!counterflow) {
    const double S = w_a + w_b;
    const double x = UA * S;
    const ExchangeG gv = exchange_g(x);
    const double fa = w_a / S;
    const double fb = w_b / S;
    return {UA * gv.g, gv.g + gv.xgp, -fa * fa * gv.x2gp, -fb * fb * gv.x2gp};
  }
  // Counterflow, symmetric in A and B: evaluated with w_hi >= w_lo (the
  // smaller capacity rate on 'hi') so that x >= 0.
  const bool a_hi = w_a >= w_b;
  const double w_hi = a_hi ? w_a : w_b;
  const double w_lo = a_hi ? w_b : w_a;
  const double D = w_hi - w_lo;
  const double x = UA * D;
  const ExchangeG gv = exchange_g(x);
  const double G = UA * gv.g;
  const double den = 1.0 + G * w_lo;
  const double K = G / den;
  const double dK_dG = 1.0 / (den * den);
  const double dK_dUA = dK_dG * (gv.g + gv.xgp);
  const double dK_dC_hi = -dK_dG * scaled_gp(UA, w_hi, D, gv, x);
  const double Gw = G * w_lo;
  const double dK_dC_lo = dK_dG * scaled_gp(UA, w_lo, D, gv, x) + Gw * Gw * dK_dG;
  return {K, dK_dUA, a_hi ? dK_dC_hi : dK_dC_lo, a_hi ? dK_dC_lo : dK_dC_hi};
}
}  // namespace

WallCouplingResult wall_exchange_and_jacobian(
    double h_a, double T_aw_a, double C_a,
    double h_b, double T_aw_b, double C_b,
    const std::vector<double> &t_over_k_layers,
    double A,
    double R_fouling,
    bool counterflow) {
  // UA and its h derivatives: the linear coupling at a unit difference.
  const WallCouplingResult unit =
      wall_coupling_and_jacobian(h_a, 1.0, h_b, 0.0, t_over_k_layers, A, R_fouling);
  const double UA = unit.Q;
  // The surface temperature as the linear coupling places it at the inlets.
  WallCouplingResult result =
      wall_coupling_and_jacobian(h_a, T_aw_a, h_b, T_aw_b, t_over_k_layers, A, R_fouling);

  const ExchangeK k = exchange_conductance(UA, C_a, C_b, counterflow);
  const double dT = T_aw_a - T_aw_b;
  result.Q = k.K * dT;
  result.dQ_dT_aw_a = k.K;
  result.dQ_dT_aw_b = -k.K;
  result.dQ_dh_a = dT * k.dK_dUA * unit.dQ_dh_a;
  result.dQ_dh_b = dT * k.dK_dUA * unit.dQ_dh_b;
  result.dQ_dC_a = dT * k.dK_dCa;
  result.dQ_dC_b = dT * k.dK_dCb;
  result.dQ_dR_wall = dT * k.dK_dUA * unit.dQ_dR_wall;
  result.UA = UA;
  result.dUA_dh_a = unit.dQ_dh_a;
  result.dUA_dh_b = unit.dQ_dh_b;
  result.dUA_dR_wall = unit.dQ_dR_wall;
  const double C_min = std::min(C_a, C_b);
  result.effectiveness = (C_min > 0.0 && std::isfinite(C_min)) ? k.K / C_min : 0.0;
  return result;
}

namespace {
// A value with its partials in every input of a set of walls (as many as there
// are walls: DualN has a fixed number).
struct SetDual {
  double v = 0.0;
  std::vector<double> d;

  explicit SetDual(std::size_t n, double value = 0.0) : v(value), d(n, 0.0) {}
  // this += f x
  void add(double f, const SetDual &x) {
    v += f * x.v;
    slope(f, x);
  }
  // d(this) += f dx
  void slope(double f, const SetDual &x) {
    for (std::size_t i = 0; f != 0.0 && i < d.size(); ++i) {
      d[i] += f * x.d[i];
    }
  }
};
}  // namespace

WallSetResult wall_set_exchange_and_jacobian(const std::vector<WallOnStreams> &walls,
                                             const std::vector<SharedStream> &gases,
                                             bool slopes) {
  const std::size_t n = walls.size();
  const std::size_t inputs = 5 * n;  // UA, C_a, C_b, dT, share of each wall
  const std::size_t streams = gases.size();
  double UA_max = 0.0;
  for (const auto &w : walls) {
    if (std::max(w.stream_a, w.stream_b) >= static_cast<int>(streams)) {
      throw std::invalid_argument("wall_set_exchange_and_jacobian: a shared stream without its gas");
    }
    UA_max = std::max(UA_max, w.UA);
  }
  // A stream at rest: every rate that vanishes with it does so in the same
  // proportion, and only the ratios count. Below all rounding of the heat.
  const double rest = 1e-30 * (UA_max > 0.0 ? UA_max : 1.0);
  const auto input = [&](std::size_t j, std::size_t k, double v) {
    SetDual x(inputs, v);
    x.d[5 * j + k] = 1.0;
    return x;
  };

  // Where a set of streams is at rest with nothing that flows behind any of
  // their walls, no heat passes, whichever one starts (#1245). A wall that
  // conducts nothing leads to nothing.
  const auto flows = [&](int S, double C) {
    return S >= 0 ? gases[static_cast<std::size_t>(S)].m > 0.0 : C > 0.0;
  };
  std::vector<bool> warm(streams, false);
  std::vector<bool> still(n, true);
  for (bool more = true; more;) {
    more = false;
    for (std::size_t j = 0; j < n; ++j) {
      const auto &w = walls[j];
      const auto is_warm = [&](int S) { return S >= 0 && warm[static_cast<std::size_t>(S)]; };
      if (still[j] && w.UA > 0.0 && w.share > 0.0 &&
          (flows(w.stream_a, w.C_a) || flows(w.stream_b, w.C_b) ||
                       is_warm(w.stream_a) || is_warm(w.stream_b))) {
        still[j] = false;
        more = true;
        for (const int S : {w.stream_a, w.stream_b}) {
          if (S >= 0) {
            warm[static_cast<std::size_t>(S)] = true;
          }
        }
      }
    }
  }

  std::vector<std::array<SetDual, 2>> rates;
  for (std::size_t j = 0; j < n; ++j) {
    rates.push_back({input(j, 1, std::max(walls[j].C_a, rest)),
                     input(j, 2, std::max(walls[j].C_b, rest))});
  }
  // The walls of one gap: what each can pass, and the C that goes with it.
  std::vector<std::array<SetDual, 2>> asks(n, {SetDual(inputs), SetDual(inputs)});
  const auto gap_of = [&](std::size_t j, std::size_t s) {
    return s == 0 ? walls[j].gap_a : walls[j].gap_b;
  };
  for (std::size_t j = 0; j < n; ++j) {
    for (std::size_t s = 0; s < 2; ++s) {
      if (gap_of(j, s) < 0 || still[j] || walls[j].dT == 0.0) {
        continue;
      }
      const auto &w = walls[j];
      const SetDual &C = rates[j][s];
      const SetDual &far = rates[j][1 - s];
      const ExchangeK k = exchange_conductance(
          std::max(w.UA, rest), std::numeric_limits<double>::infinity(), far.v, false);
      SetDual d(inputs, w.share * k.K);
      d.d[5 * j] += w.share * k.dK_dUA;
      d.slope(w.share * k.dK_dCb, far);
      d.d[5 * j + 4] += k.K;
      // d C / (C + d), C possibly infinite
      const double f = 1.0 / (1.0 + d.v / C.v);
      const double g = d.v / (C.v + d.v);
      SetDual &ask = asks[j][s];
      const double T = std::abs(w.dT);
      ask.v = T * d.v * f;
      ask.slope(T * f * f, d);
      ask.slope(std::isinf(C.v) ? 0.0 : T * g * g, C);
      ask.d[5 * j + 3] += std::copysign(d.v * f, w.dT);
    }
  }
  const auto raw = rates;
  for (std::size_t j = 0; j < n; ++j) {
    for (std::size_t s = 0; s < 2; ++s) {
      if (!(asks[j][s].v > 0.0) || std::isinf(raw[j][s].v)) {
        continue;
      }
      // Q > 0 leaves side a: a wall heats the gap on its side b.
      const bool heats = (walls[j].dT > 0.0) == (s == 1);
      SetDual all = asks[j][s];
      bool alone = true;
      for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t q = 0; q < 2; ++q) {
          if (i != j && gap_of(i, q) == gap_of(j, s) && asks[i][q].v > 0.0 &&
              (walls[i].dT > 0.0) == (heats == (q == 1))) {
            all.add(1.0, asks[i][q]);
            alone = false;
          }
        }
      }
      if (!alone) {
        const double part = asks[j][s].v / all.v;
        SetDual C(inputs, raw[j][s].v * part);
        C.slope(part, raw[j][s]);
        C.slope(raw[j][s].v / all.v, asks[j][s]);
        C.slope(-raw[j][s].v * part / all.v, all);
        rates[j][s] = std::move(C);
      }
    }
  }

  // Each wall against its streams: those it shares, and any finite one of its
  // own.
  std::vector<StreamWall> along(n);
  std::size_t count = streams;
  const auto number = [&](std::size_t j, std::size_t s) -> int & {
    return s == 0 ? along[j].a : along[j].b;
  };
  const auto rate = [&](std::size_t j, std::size_t s) -> double & {
    return s == 0 ? along[j].rate_a : along[j].rate_b;
  };
  const auto each_side = [&](const auto &f) {
    for (std::size_t j = 0; j < n; ++j) {
      for (std::size_t s = 0; s < 2; ++s) {
        if (number(j, s) >= 0) {
          f(j, s, static_cast<std::size_t>(number(j, s)));
        }
      }
    }
  };
  std::vector<double> C(streams, 0.0);
  for (std::size_t j = 0; j < n; ++j) {
    along[j].counterflow = walls[j].counterflow;
    along[j].dT = walls[j].dT;
    for (std::size_t s = 0; s < 2 && !still[j]; ++s) {
      const int shared = s == 0 ? walls[j].stream_a : walls[j].stream_b;
      if (shared >= 0) {
        number(j, s) = shared;
      } else if (!std::isinf(rates[j][s].v)) {
        number(j, s) = static_cast<int>(count++);
        C.push_back(rates[j][s].v);
      }
    }
  }
  std::vector<int> washes(count, 0);
  each_side([&](std::size_t, std::size_t, std::size_t i) { ++washes[i]; });
  // (None for the streams of a wall that is the only one of both.)
  std::vector<double> least(count, 0.0);
  each_side([&](std::size_t j, std::size_t s, std::size_t i) {
    const int far = number(j, 1 - s);
    const bool alone = washes[i] == 1 && (far < 0 || washes[static_cast<std::size_t>(far)] == 1);
    least[i] += alone ? 0.0 : walls[j].share * walls[j].UA;
  });

  // The streams that walls join, by the first of each group, and whether a fixed
  // temperature is among what they see.
  std::vector<std::size_t> group(count);
  std::iota(group.begin(), group.end(), std::size_t{0});
  std::vector<bool> held(count, false);
  const auto acts = [&](std::size_t j) { return walls[j].share * walls[j].UA > 0.0; };
  for (std::size_t j = 0; j < n; ++j) {
    if (along[j].a >= 0 && along[j].b >= 0 && acts(j)) {
      const std::size_t a = group[static_cast<std::size_t>(along[j].a)];
      const std::size_t b = group[static_cast<std::size_t>(along[j].b)];
      std::replace(group.begin(), group.end(), std::max(a, b), std::min(a, b));
    }
  }
  each_side([&](std::size_t j, std::size_t s, std::size_t i) {
    if (number(j, 1 - s) < 0 && !still[j] && acts(j) && walls[j].share > kWallSetLeastShare) {
      held[group[i]] = true;
    }
  });

  WallSetResult out;
  out.T_out.resize(streams);
  out.dC_dT_in.assign(streams, 0.0);
  std::vector<double> dC_drise(count, 0.0);
  const auto capacity = [&](std::size_t i, double rise) {
    const SharedStream &gas = gases[i];
    out.T_out[i] = gas.T_in + rise;
    if (gas.X.empty()) {
      return std::max(gas.m * gas.cp, rest);
    }
    const auto [cp, by_in, by_out] = cp_secant_mass_and_jacobian(gas.T_in, out.T_out[i], gas.X);
    out.dC_dT_in[i] = gas.m * (by_in + by_out);
    dC_drise[i] = gas.m * by_out;
    return std::max(gas.m * cp, rest);
  };
  for (std::size_t i = 0; i < streams; ++i) {
    C[i] = capacity(i, 0.0);
  }
  // A stream next to rest is solved at a least C. Where all of a group are, and see
  // each other only, they come to one temperature, by the ratio of their C's alone:
  // all are raised alike, by ``up``, since its rounding grows with their NTU.
  std::vector<double> C_used(count);
  std::vector<double> up(count);
  const auto solve = [&](bool with_slopes, double most_ntu) {
    std::vector<double> ntu(count, std::numeric_limits<double>::infinity());
    for (std::size_t i = 0; i < count; ++i) {
      double &least_ntu = ntu[group[i]];
      least_ntu = std::min(least_ntu, held[group[i]] ? 0.0 : least[i] / C[i]);
    }
    for (std::size_t i = 0; i < count; ++i) {
      up[i] = std::max(1.0, ntu[group[i]] / kWallSetClosedNtu);
      C_used[i] = std::max(C[i] * up[i], least[i] / most_ntu);
    }
    each_side([&](std::size_t j, std::size_t s, std::size_t i) {
      rate(j, s) = walls[j].share * walls[j].UA / C_used[i];
    });
    return stream_wall_drives(count, along, with_slopes);
  };
  double last = std::numeric_limits<double>::infinity();
  // By how much the streams of a wall are: 1 between two fixed temperatures.
  const auto raised = [&](std::size_t j) {
    const int i = std::max(number(j, 0), number(j, 1));
    return i < 0 ? 1.0 : up[static_cast<std::size_t>(i)];
  };
  for (int pass = 0; pass < kWallSetCpPasses; ++pass) {
    const StreamWallDrives now = solve(false, kWallSetMaxNtu);
    double moved = 0.0;
    for (std::size_t i = 0; i < streams; ++i) {
      const double next = capacity(i, now.rise[i]);
      moved = std::max(moved, std::abs(next - C[i]) / next);
      C[i] = next;
    }
    if (moved < kWallSetCpTol || (moved < kWallSetCpNoise && moved >= last)) {
      break;
    }
    last = moved;
  }
  const StreamWallDrives heats = solve(false, kWallSetMaxNtu);

  // A stream's only wall has the heat that stream takes up: exact however large
  // the wall, where the small difference of two temperatures is not. Of two such
  // streams the one that changes more.
  std::vector<int> by_rise(n, -1);
  each_side([&](std::size_t j, std::size_t s, std::size_t i) {
    if (washes[i] == 1 && walls[j].share > 0.0 &&
        (by_rise[j] < 0 || rate(j, s) > rate(j, 1 - s))) {
      by_rise[j] = static_cast<int>(s);
    }
  });
  const auto side_sign = [](int side) { return side == 0 ? -1.0 : 1.0; };
  out.Q.assign(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    if (still[i]) {
      continue;
    }
    if (by_rise[i] < 0) {
      out.Q[i] = walls[i].UA * heats.drive[i] / raised(i);
    } else {
      const auto k = static_cast<std::size_t>(number(i, static_cast<std::size_t>(by_rise[i])));
      out.Q[i] = side_sign(by_rise[i]) * C[k] * heats.rise[k] / walls[i].share;
    }
  }
  out.T_mean.resize(streams);
  out.heat.resize(streams);
  for (std::size_t i = 0; i < streams; ++i) {
    out.T_mean[i] = gases[i].T_in + heats.mean[i];
    out.heat[i] = C[i] * heats.rise[i];
  }
  if (!slopes) {
    return out;
  }
  // Their slopes at a larger one: next to rest they no longer change, and what the
  // rounding takes of them grows with the NTU.
  const StreamWallDrives means = solve(true, kWallSetSlopeNtu);

  // Slopes of the heats and the rises by the C's and by each wall's UA, dT and
  // share, the C's as they are; rate = share UA / C.
  const auto table = [](std::size_t rows, std::size_t cols) {
    return std::vector<std::vector<double>>(rows, std::vector<double>(cols));
  };
  auto Q_C = table(n, count);
  auto Q_p = table(n, 3 * n);
  auto rise_C = table(count, count);
  auto rise_p = table(count, 3 * n);
  const auto chain = [&](const auto &by_dT, const auto &by_a, const auto &by_b, double f,
                         std::vector<double> &to_C, std::vector<double> &to_p) {
    each_side([&](std::size_t j, std::size_t s, std::size_t k) {
      const double by = f * (s == 0 ? by_a : by_b)[j] * up[k] / C_used[k];
      to_C[k] -= by * rate(j, s);
      to_p[3 * j] += by * walls[j].share / up[k];
      to_p[3 * j + 2] += by * walls[j].UA / up[k];
    });
    for (std::size_t j = 0; j < n; ++j) {
      to_p[3 * j + 1] += f * by_dT[j];
    }
  };
  for (std::size_t i = 0; i < count; ++i) {
    chain(means.rise_by_dT[i], means.rise_by_rate_a[i], means.rise_by_rate_b[i], 1.0, rise_C[i],
          rise_p[i]);
  }
  for (std::size_t i = 0; i < n; ++i) {
    if (still[i]) {
      continue;
    }
    if (by_rise[i] < 0) {
      const double down = 1.0 / raised(i);
      chain(means.by_dT[i], means.by_rate_a[i], means.by_rate_b[i], walls[i].UA * down, Q_C[i],
            Q_p[i]);
      Q_p[i][3 * i] += means.drive[i] * down;
    } else {
      const auto k = static_cast<std::size_t>(number(i, static_cast<std::size_t>(by_rise[i])));
      const double f = side_sign(by_rise[i]) * C[k] / walls[i].share;
      chain(means.rise_by_dT[k], means.rise_by_rate_a[k], means.rise_by_rate_b[k], f, Q_C[i],
            Q_p[i]);
      Q_C[i][k] += side_sign(by_rise[i]) * means.rise[k] / walls[i].share;
      Q_p[i][3 * i + 2] -= out.Q[i] / walls[i].share;
    }
  }
  // dC = (1 - E rise_C)^-1 (its own + E rise_p dp), E = dC/drise: what moves a
  // rise moves the cp to it. Diagonally dominant, by elimination in place.
  auto lhs = table(count, count);
  auto dC = table(count, count);
  for (std::size_t i = 0; i < count; ++i) {
    dC[i][i] = 1.0;
    for (std::size_t k = 0; k < count; ++k) {
      lhs[i][k] = (i == k ? 1.0 : 0.0) - dC_drise[i] * rise_C[i][k];
    }
  }
  for (std::size_t k = 0; k < count; ++k) {
    const double pivot = lhs[k][k];
    for (std::size_t c = 0; c < count; ++c) {
      lhs[k][c] /= pivot;
      dC[k][c] /= pivot;
    }
    for (std::size_t i = 0; i < count; ++i) {
      const double f = lhs[i][k];
      for (std::size_t c = 0; c < count && i != k && f != 0.0; ++c) {
        lhs[i][c] -= f * lhs[k][c];
        dC[i][c] -= f * dC[k][c];
      }
    }
  }

  // A quantity's slopes by every input, from those at fixed C's.
  const auto assemble = [&](const std::vector<std::vector<double>> &by_C_fixed,
                            const std::vector<std::vector<double>> &by_p) {
    const std::size_t rows = by_p.size();
    WallSetSlopes d{table(rows, n), table(rows, n), table(rows, n),
                    table(rows, n), table(rows, n), table(rows, streams)};
    const std::array<std::vector<std::vector<double>> *, 5> parts = {&d.dUA, &d.dC_a, &d.dC_b,
                                                                     &d.ddT, &d.dshare};
    for (std::size_t i = 0; i < rows; ++i) {
      std::vector<double> by_C(count, 0.0);
      for (std::size_t k = 0; k < count; ++k) {
        for (std::size_t c = 0; c < count; ++c) {
          by_C[c] += by_C_fixed[i][k] * dC[k][c];
        }
      }
      for (std::size_t j = 0; j < n; ++j) {
        const std::array<std::size_t, 3> part = {0, 3, 4};  // UA, dT, share
        for (std::size_t q = 0; q < 3; ++q) {
          double x = by_p[i][3 * j + q];
          for (std::size_t k = 0; k < streams; ++k) {
            x += by_C[k] * dC_drise[k] * rise_p[k][3 * j + q];
          }
          (*parts[part[q]])[i][j] += x;
        }
      }
      std::copy_n(by_C.begin(), streams, d.dC[i].begin());
      each_side([&](std::size_t j, std::size_t s, std::size_t k) {
        for (std::size_t x = 0; k >= streams && x < inputs; ++x) {
          (*parts[x % 5])[i][x / 5] += by_C[k] * rates[j][s].d[x];
        }
      });
    }
    return d;
  };
  out.dQ = assemble(Q_C, Q_p);
  auto mean_C = table(streams, count);
  auto mean_p = table(streams, 3 * n);
  auto heat_C = table(streams, count);
  auto heat_p = table(streams, 3 * n);
  for (std::size_t i = 0; i < streams; ++i) {
    chain(means.mean_by_dT[i], means.mean_by_rate_a[i], means.mean_by_rate_b[i], 1.0, mean_C[i],
          mean_p[i]);
    chain(means.rise_by_dT[i], means.rise_by_rate_a[i], means.rise_by_rate_b[i], C[i], heat_C[i],
          heat_p[i]);
    heat_C[i][i] += means.rise[i];
  }
  out.dT_mean = assemble(mean_C, mean_p);
  out.dheat = assemble(heat_C, heat_p);
  return out;
}

std::array<double, 4> wall_resistance_fixed_point_derivatives(
    double T_hot, double T_cold, double h_hot, double h_cold,
    const std::vector<double> &t_over_k, double R_fouling,
    const std::vector<double> &dr_dT_a,
    const std::vector<double> &dr_dT_b) {
  const std::size_t n = t_over_k.size();
  if (dr_dT_a.size() != n || dr_dT_b.size() != n) {
    throw std::invalid_argument(
        "wall_resistance_fixed_point_derivatives: dr_dT_a and dr_dT_b need one entry per layer");
  }
  std::array<double, 4> out{0.0, 0.0, 0.0, 0.0};
  const auto is_zero = [](double g) { return g == 0.0; };
  if (std::all_of(dr_dT_a.begin(), dr_dT_a.end(), is_zero) &&
      std::all_of(dr_dT_b.begin(), dr_dT_b.end(), is_zero)) {
    return out;
  }
  double q = 0.0;
  // Validates the inputs and gives q exactly as the caller's profile.
  (void)wall_temperature_profile(T_hot, T_cold, h_hot, h_cold, t_over_k, R_fouling, q);
  double R_total = 1.0 / h_hot + 1.0 / h_cold + R_fouling;
  for (double r : t_over_k) {
    R_total += r;
  }
  // r_a[i]: resistance from the hot fluid to layer i's side-A face T_i;
  // layer i's side-B face T_{i+1} sits at r_a[i] + t_over_k[i].
  std::vector<double> r_a(n);
  double acc = 1.0 / h_hot;
  for (std::size_t i = 0; i < n; ++i) {
    r_a[i] = acc;
    acc += t_over_k[i];
  }
  // Augmented system [I - J_r | J_p], where
  //   dr_i = ga_i dT_i + gb_i dT_{i+1},
  //   dT_k = dT_hot - q (sum_{j<k} dr_j) - a_k dq,
  //   dq = (dT_hot - dT_cold)/R_total
  //        - (q/R_total)(sum_j dr_j - dh_hot/h_hot^2 - dh_cold/h_cold^2).
  const std::size_t cols = n + 4;
  std::vector<double> a(n * cols, 0.0);
  const double hh2 = h_hot * h_hot;
  const double hc2 = h_cold * h_cold;
  for (std::size_t i = 0; i < n; ++i) {
    const double ga = dr_dT_a[i];
    const double gb = dr_dT_b[i];
    const double g = ga + gb;
    const double w = ga * r_a[i] + gb * (r_a[i] + t_over_k[i]);
    const double wf = w / R_total;
    double *row = &a[i * cols];
    for (std::size_t j = 0; j < n; ++j) {
      const double dg = j < i ? g : (j == i ? gb : 0.0);
      const double J_ij = -q * dg + q * wf;  // dq/dr_j = -q / R_total
      row[j] = (i == j ? 1.0 : 0.0) - J_ij;
    }
    row[n + 0] = g - wf;                           // ga dT_i/dT_hot + gb dT_{i+1}/dT_hot
    row[n + 1] = wf;                               // ga dT_i/dT_cold + gb dT_{i+1}/dT_cold
    row[n + 2] = (q / hh2) * (g - wf);             // wrt h_hot
    row[n + 3] = (-q / hc2) * wf;                  // wrt h_cold
  }
  // Gaussian elimination with partial pivoting (n is the layer count).
  for (std::size_t k = 0; k < n; ++k) {
    std::size_t piv = k;
    for (std::size_t i = k + 1; i < n; ++i) {
      if (std::abs(a[i * cols + k]) > std::abs(a[piv * cols + k])) {
        piv = i;
      }
    }
    if (!(std::abs(a[piv * cols + k]) > 0.0) || !std::isfinite(a[piv * cols + k])) {
      throw std::runtime_error(
          "wall_resistance_fixed_point_derivatives: the k(T) fixed point is not isolated");
    }
    if (piv != k) {
      for (std::size_t j = 0; j < cols; ++j) {
        std::swap(a[k * cols + j], a[piv * cols + j]);
      }
    }
    for (std::size_t i = k + 1; i < n; ++i) {
      const double m = a[i * cols + k] / a[k * cols + k];
      for (std::size_t j = k; j < cols; ++j) {
        a[i * cols + j] -= m * a[k * cols + j];
      }
    }
  }
  for (std::size_t col = 0; col < 4; ++col) {
    std::vector<double> x(n);
    for (std::size_t ii = n; ii-- > 0;) {
      double v = a[ii * cols + n + col];
      for (std::size_t j = ii + 1; j < n; ++j) {
        v -= a[ii * cols + j] * x[j];
      }
      x[ii] = v / a[ii * cols + ii];
    }
    double sum = 0.0;
    for (double v : x) {
      sum += v;
    }
    out[col] = sum;
  }
  return out;
}

} // namespace combaero
