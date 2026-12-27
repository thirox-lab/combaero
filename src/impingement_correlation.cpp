#include "impingement_correlation.h"
#include "heat_transfer.h"

#include "input_validation.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "math_constants.h"

namespace combaero {
namespace cooling {

namespace {

// Smooth floor so a power-law argument stays positive and finite even when a
// solver momentarily probes a zero, negative or reversed-flow input --
// mirrors EPLUS_FLOOR/ep_safe in rib_correlation.cpp. Both floors below are
// tiny relative to the correlations' real operating scales (Re_j ~ 1e3-1e5,
// z/d*Gc/Gj ~ 0-2.4), so they only matter in states that are already far
// outside any physical operating point.
constexpr double RE_FLOOR = 1.0;
constexpr double CROSSFLOW_ARG_FLOOR = 1e-3;

double smooth_magnitude(double x, double floor_value) {
  return std::sqrt(x * x + floor_value * floor_value);
}

// value^exponent, guarded the same way rib_correlation.cpp's power_term
// guards its ratio: a non-positive or non-finite base contributes a neutral
// 1.0 rather than NaN.
double guarded_power(double value, double exponent) {
  if (exponent == 0.0) {
    return 1.0;
  }
  if (!(value > 0.0) || !std::isfinite(value)) {
    return 1.0;
  }
  return std::pow(value, exponent);
}

double geometric_power_fit(const JetArrayGeometricFit &fit, double xn_d,
                           double yn_d, double z_d) {
  return fit.C * guarded_power(xn_d, fit.nx) * guarded_power(yn_d, fit.ny) *
         guarded_power(z_d, fit.nz);
}

bool outside(const ImpingementRange &r, double v) {
  if (!r.bounded()) {
    return r.lo > 0.0 && v < r.lo * (1.0 - ImpingementRange::rel_tol);
  }
  return v < r.lo * (1.0 - ImpingementRange::rel_tol) || v > r.hi * (1.0 + ImpingementRange::rel_tol);
}

// beta = C_D * sqrt(2) * (pi/4) / [(yn/d)(z/d)], Florschuetz's own flow
// distribution parameter, introduced following their Eq. (7).
double crossflow_beta(double yn_d, double z_d, double C_D) {
  const double denom = yn_d * z_d;
  if (!(denom > 0.0) || !std::isfinite(denom) || !(C_D > 0.0)) {
    return 0.0;
  }
  return C_D * M_SQRT2 * (M_PI / 4.0) / denom;
}

// d(Re_safe^p)/d(Re) * (numerator/denominator), expressed as a factor on the
// already-computed Nu: Nu itself is (numerator/denominator) * Re_safe^p, so
// d(Nu)/d(Re) = Nu * p * Re / Re_safe^2 -- both single-jet and jet-array
// share this exact shape once the non-Re terms are held fixed, since
// Re_safe = sqrt(Re^2 + floor^2) and d(Re_safe)/d(Re) = Re/Re_safe.
double re_derivative_factor(double Nu, double exponent, double Re,
                            double Re_safe) {
  if (Re_safe == 0.0) {
    return 0.0;
  }
  return Nu * exponent * Re / (Re_safe * Re_safe);
}

void validate_fit(const JetArrayGeometricFit &fit, const char *name) {
  if (!std::isfinite(fit.C) || !std::isfinite(fit.nx) ||
      !std::isfinite(fit.ny) || !std::isfinite(fit.nz)) {
    throw std::invalid_argument(std::string("validate_jet_array_set: ") +
                                name + " has a non-finite field");
  }
}

}  // namespace

SingleJetImpingementSet goldstein_1986_single_jet() {
  SingleJetImpingementSet s;
  s.name = "goldstein_1986_single_jet";
  s.source = "Goldstein, Behbahani and Heppelmann (1986), IJHMT 29(8), 1227, "
             "via Han, Dutta & Ekkad (2012) 2nd ed. Eq. 4.1";
  s.A = 24.0;
  s.B = 533.0;
  s.C = 44.0;
  s.Re_exponent = 0.76;
  s.n_const_heat_flux = 1.285;
  s.n_const_wall_temp = 1.394;
  return s;
}

double single_jet_impingement_nu(const SingleJetImpingementSet &set,
                                 ImpingementThermalBC bc, double Re,
                                 double L_D, double R_D) {
  const double n = (bc == ImpingementThermalBC::ConstantHeatFlux)
                       ? set.n_const_heat_flux
                       : set.n_const_wall_temp;
  const double Re_safe = smooth_magnitude(Re, RE_FLOOR);
  const double numerator = set.A - std::abs(L_D - 7.75);
  const double denominator = set.B + set.C * guarded_power(R_D, n);
  return std::pow(Re_safe, set.Re_exponent) * numerator / denominator;
}

SingleJetImpingementResult single_jet_impingement(
    const SingleJetImpingementSet &set, ImpingementThermalBC bc, double Re,
    double L_D, double R_D) {
  SingleJetImpingementResult out;
  const double Re_safe = smooth_magnitude(Re, RE_FLOOR);
  out.Nu = single_jet_impingement_nu(set, bc, Re, L_D, R_D);
  out.dNu_dRe = re_derivative_factor(out.Nu, set.Re_exponent, Re, Re_safe);
  return out;
}

JetArrayCorrelationSet florschuetz_1981_inline() {
  JetArrayCorrelationSet s;
  s.name = "florschuetz_1981_inline";
  s.source = "Florschuetz, Truman and Metzger (1981), ASME J. Heat Transfer "
             "103, 337-342, Eq. (10a)/(10b)/Table 2, inline pattern, via "
             "Han, Dutta & Ekkad (2012) 2nd ed. Eq. 4.9/Table 4.1";
  s.validity_source =
      "Florschuetz, Truman and Metzger (1981), p. 337 -- NOT Han's "
      "reprinted Table 4.1 validity box, which is a misprint (see "
      "han_impingement.md item 19/I1)";
  s.pattern = JetHolePattern::Inline;

  s.A_fit = {1.18, -0.944, -0.642, 0.169};
  s.m_fit = {0.612, 0.059, 0.032, -0.022};
  s.B_fit = {0.437, -0.095, -0.219, 0.275};
  s.n_fit = {0.092, -0.005, 0.599, 1.04};

  s.valid_Re_j = {2500.0, 70000.0};
  s.valid_Gc_Gj = {0.0, 0.8};
  s.valid_xn_d = {5.0, 15.0};
  s.valid_yn_d = {4.0, 8.0};
  s.valid_z_d = {1.0, 3.0};
  s.valid_aspect_ratio = {0.625, 3.75};
  s.standard_error = 0.056;
  return s;
}

JetArrayCorrelationSet florschuetz_1981_staggered() {
  JetArrayCorrelationSet s;
  s.name = "florschuetz_1981_staggered";
  s.source = "Florschuetz, Truman and Metzger (1981), ASME J. Heat Transfer "
             "103, 337-342, Eq. (10a)/(10b)/Table 2, staggered pattern, via "
             "Han, Dutta & Ekkad (2012) 2nd ed. Eq. 4.9/Table 4.1";
  s.validity_source =
      "Florschuetz, Truman and Metzger (1981), p. 337 -- NOT Han's "
      "reprinted Table 4.1 validity box, which is a misprint (see "
      "han_impingement.md item 19/I1)";
  s.pattern = JetHolePattern::Staggered;

  s.A_fit = {1.87, -0.771, -0.999, -0.257};
  s.m_fit = {0.571, 0.028, 0.092, 0.039};
  s.B_fit = {1.03, -0.243, -0.307, 0.059};
  s.n_fit = {0.442, 0.098, -0.003, 0.304};

  s.valid_Re_j = {2500.0, 70000.0};
  s.valid_Gc_Gj = {0.0, 0.8};
  // Staggered's own tighter xn/d bound (5-10, vs inline's 5-15) -- item 20.
  s.valid_xn_d = {5.0, 10.0};
  s.valid_yn_d = {4.0, 8.0};
  s.valid_z_d = {1.0, 3.0};
  s.valid_aspect_ratio = {0.625, 3.75};
  s.standard_error = 0.061;
  return s;
}

JetArrayImpingementResult jet_array_impingement_nu(
    const JetArrayCorrelationSet &set, double Re_j, double Gc_Gj, double Pr,
    double xn_d, double yn_d, double z_d) {
  JetArrayImpingementResult out;

  const double A = geometric_power_fit(set.A_fit, xn_d, yn_d, z_d);
  const double m = geometric_power_fit(set.m_fit, xn_d, yn_d, z_d);
  const double B = geometric_power_fit(set.B_fit, xn_d, yn_d, z_d);
  const double n = geometric_power_fit(set.n_fit, xn_d, yn_d, z_d);

  const double Re_j_safe = smooth_magnitude(Re_j, RE_FLOOR);
  const double Re_term = std::pow(Re_j_safe, m);

  // z/d*Gc/Gj is a magnitude by construction (z/d > 0, Gc/Gj a ratio of two
  // mass fluxes) but floored the same way in case a solver probes a
  // momentarily negative Gc/Gj under reversed or transient flow -- see
  // RE_FLOOR's comment above.
  const double crossflow_arg = z_d * Gc_Gj;
  const double crossflow_safe = smooth_magnitude(crossflow_arg, CROSSFLOW_ARG_FLOOR);
  const double bracket = 1.0 - B * std::pow(crossflow_safe, n);

  const bool has_Pr = Pr > 0.0 && std::isfinite(Pr);
  const double Pr_term = has_Pr ? std::cbrt(Pr) : 1.0;

  out.Nu = A * Re_term * bracket * Pr_term;
  out.dNu_dRe_j = re_derivative_factor(out.Nu, m, Re_j, Re_j_safe);
  out.dNu_dPr = has_Pr ? out.Nu / (3.0 * Pr) : 0.0;
  // d(bracket)/d(Gc_Gj) = -B n s^(n-1) ds/dGc_Gj, ds/dGc_Gj = z_d^2 Gc_Gj / s.
  out.dNu_dGc_Gj = A * Re_term * Pr_term * (-B * n * std::pow(crossflow_safe, n - 1.0)) *
                   (z_d * crossflow_arg / crossflow_safe);
  out.extrapolated = outside(set.valid_Re_j, std::abs(Re_j)) ||
                     outside(set.valid_Gc_Gj, Gc_Gj) ||
                     outside(set.valid_xn_d, xn_d) ||
                     outside(set.valid_yn_d, yn_d) ||
                     outside(set.valid_z_d, z_d) ||
                     outside(set.valid_aspect_ratio, xn_d / yn_d);
  return out;
}

double crossflow_to_jet_ratio_at_x(double yn_d, double z_d, double C_D,
                                   double x_over_xn) {
  // The "return 0" guards below keep their meaning for finite input; NaN
  // and inf used to land in them too (#769).
  if (!validation::is_finite(yn_d) || !validation::is_finite(z_d) ||
      !validation::is_finite(C_D) || !validation::is_finite(x_over_xn)) {
    throw std::invalid_argument(
        "crossflow_to_jet_ratio_at_x: yn_d, z_d, C_D and x/xn must be finite");
  }
  const double beta = crossflow_beta(yn_d, z_d, C_D);
  if (!(C_D > 0.0) || !std::isfinite(C_D)) {
    return 0.0;
  }
  const double denom = M_SQRT2 * C_D * std::cosh(beta * x_over_xn);
  if (!(denom > 0.0) || !std::isfinite(denom)) {
    return 0.0;
  }
  return std::sinh(beta * (x_over_xn - 0.5)) / denom;
}

double crossflow_to_jet_ratio_at_row(double yn_d, double z_d, double C_D,
                                     int row) {
  return crossflow_to_jet_ratio_at_x(yn_d, z_d, C_D,
                                     static_cast<double>(row) - 0.5);
}

double jet_row_gc_gj_per_flow_ratio(double yn_d, double z_d) {
  return (M_PI / 4.0) / (yn_d * z_d);
}

JetRowHeatTransfer jet_row_heat_transfer(const JetArrayCorrelationSet &set,
                                         const JetRowGeometry &geom,
                                         double m_jet, double m_crossflow,
                                         double mu, double k, double Pr) {
  if (!(geom.d > 0.0) || !(geom.n_holes > 0.0) || !(mu > 0.0)) {
    throw std::invalid_argument(
        "jet_row_heat_transfer: d, n_holes and mu must be positive");
  }
  JetRowHeatTransfer out;
  const double c = jet_row_gc_gj_per_flow_ratio(geom.yn_d, geom.z_d);
  const double dRe_dm = 4.0 / (geom.n_holes * M_PI * geom.d * mu);
  out.Re_j = dRe_dm * m_jet;
  const bool has_jet = m_jet != 0.0;
  out.Gc_Gj = has_jet ? c * m_crossflow / m_jet : 0.0;

  // The jets, Florschuetz's product where it is positive. A row that draws
  // gas from the channel does not impinge. Re_j / (its floored magnitude)
  // takes RE_FLOOR's remainder to 0 at no flow, so the part ends there
  // continuously; it is 1 to 1e-7 at the correlation's lowest Re_j.
  const auto jet = jet_array_impingement_nu(set, out.Re_j, out.Gc_Gj, Pr,
                                            geom.xn_d, geom.yn_d, geom.z_d);
  out.extrapolated = jet.extrapolated;
  double Nu_j = 0.0, dNu_j_dm = 0.0, dNu_j_dmc = 0.0;
  double dNu_j_dRe = 0.0, dNu_j_dPr = 0.0;  // at fixed Gc/Gj
  if (m_jet > 0.0 && jet.Nu > 0.0) {
    const double Re_s = smooth_magnitude(out.Re_j, RE_FLOOR);
    const double w = out.Re_j / Re_s;
    Nu_j = w * jet.Nu;
    dNu_j_dRe =
        w * jet.dNu_dRe_j + jet.Nu * RE_FLOOR * RE_FLOOR / (Re_s * Re_s * Re_s);
    dNu_j_dPr = w * jet.dNu_dPr;
    // Re_j is linear in m_jet; Gc/Gj = c m_c / m_jet.
    dNu_j_dm = dNu_j_dRe * dRe_dm - w * jet.dNu_dGc_Gj * out.Gc_Gj / m_jet;
    dNu_j_dmc = w * jet.dNu_dGc_Gj * c / m_jet;
  }

  // The crossflow, a smooth channel of height z: Re_c = Gc 2 z / mu with Gc
  // on the section z (n yn d), and Nu on the hole diameter.
  const double dRe_c_dm = 2.0 / (geom.n_holes * geom.yn_d * geom.d * mu);
  const double Re_c = dRe_c_dm * std::abs(m_crossflow);
  const auto f = friction_turbulent_and_derivative(Re_c, 0.0);
  const auto channel = nusselt_channel_gnielinski_and_derivative(Re_c, Pr, f.f, f.df_dRe,
                                                                 NU_LAMINAR_CONST_Q);
  const double to_d = 1.0 / (2.0 * geom.z_d);
  const double Nu_c = channel.Nu * to_d;
  const double dNu_c_dmc =
      std::copysign(channel.dNu_dRe * dRe_c_dm * to_d, m_crossflow);

  const double p = JET_ROW_BLEND_EXPONENT;
  out.Nu = std::pow(std::pow(Nu_j, p) + std::pow(Nu_c, p), 1.0 / p);
  const double g_j = std::pow(Nu_j / out.Nu, p - 1.0);
  const double g_c = std::pow(Nu_c / out.Nu, p - 1.0);
  const double scale = k / geom.d;
  out.h = out.Nu * scale;
  out.dh_dm_jet = scale * g_j * dNu_j_dm;
  out.dh_dm_crossflow = scale * (g_j * dNu_j_dmc + g_c * dNu_c_dmc);
  // Both Reynolds numbers go as 1 / mu; Gc/Gj reads no property.
  out.dh_dmu =
      -scale / mu * (g_j * dNu_j_dRe * out.Re_j + g_c * channel.dNu_dRe * to_d * Re_c);
  out.dh_dk = out.Nu / geom.d;
  out.dh_dPr = scale * (g_j * dNu_j_dPr + g_c * channel.dNu_dPr * to_d);
  // eta_r: a row without jets is crossflow-controlled. It runs to 1 as the
  // jets starve and stays there reversed, where no supply gas enters the gap.
  // The signed ratio sent a reversed jet to eta_r = 0 (T_aw = T_j), a jump of
  // the whole bypass share across zero jet flow, unflagged (CR-3630 D.2,
  // B(5,4,1) at mc/mj 0.5 and 1.0: the first rows starve); its magnitude let
  // supply gas back in as the reversed flow grew (#1624).
  // No crossflow approaching (or one leaving): the jets set the temperature.
  // Capped where m_jet -> 0 overflows the ratio, long past where eta_r is 1.
  const double gc_eta = m_jet > 0.0 && m_crossflow > 0.0
                            ? std::min(c * m_crossflow / m_jet,
                                       std::numeric_limits<double>::max())
                            : 0.0;
  if (!(m_jet > 0.0) && m_crossflow > 0.0) {
    out.eta_r = 1.0;  // the closure's Gc/Gj -> infinity limit, zero slope
    out.eta_r_extrapolated = true;
    return out;
  }
  const auto eta = impingement_eta_r(gc_eta, geom.xn_d, geom.yn_d, geom.z_d);
  out.eta_r = eta.eta;
  out.eta_r_extrapolated = eta.extrapolated;
  if (gc_eta > 0.0) {
    // d(c m_c / m_jet)/dm_jet = -gc_eta / m_jet.
    out.deta_r_dm_jet = -eta.deta_dGc_Gj * gc_eta / m_jet;
    out.deta_r_dm_crossflow = eta.deta_dGc_Gj * c / m_jet;
  }
  return out;
}

ImpingementEtaR impingement_eta_r(double Gc_Gj, double xn_d, double yn_d,
                                  double z_d) {
  if (!(z_d > 0.0) || !std::isfinite(z_d) || !std::isfinite(Gc_Gj)) {
    throw std::invalid_argument(
        "impingement_eta_r: z_d must be positive and Gc_Gj finite");
  }
  // xn_d and yn_d only set the extrapolation flag, which NaN cleared (#769).
  if (!validation::is_finite(xn_d) || !validation::is_finite(yn_d)) {
    throw std::invalid_argument("impingement_eta_r: xn_d and yn_d must be finite");
  }
  using R = ImpingementEtaRRange;
  const auto outside = [](double v, double lo, double hi) {
    return v < lo * (1.0 - R::rel_tol) || v > hi * (1.0 + R::rel_tol);
  };
  ImpingementEtaR out;
  out.extrapolated = outside(xn_d, R::xn_d_min, R::xn_d_max) ||
                     outside(yn_d, R::yn_d_min, R::yn_d_max) ||
                     outside(z_d, R::z_d_min, R::z_d_max) ||
                     Gc_Gj > R::Gc_Gj_max * (1.0 + R::rel_tol);
  if (!(Gc_Gj > 0.0)) {
    return out;  // no crossflow approaching: the jets set the temperature
  }
  const double n = FLORSCHUETZ_SU_1985_ETA_N;
  const double X =
      FLORSCHUETZ_SU_1985_ETA_A * Gc_Gj * std::pow(z_d, FLORSCHUETZ_SU_1985_ETA_R);
  const double Xn = std::pow(X, n);
  const double denom = 1.0 + Xn;
  // d/dG [X^n/(1+X^n)] = n X^n / (G (1+X^n)^2), X proportional to G. The
  // limit, 1 and flat, where the square overflows.
  const bool finite = std::isfinite(denom * denom);
  out.eta = finite ? Xn / denom : 1.0;
  out.deta_dGc_Gj = finite ? n * Xn / (Gc_Gj * denom * denom) : 0.0;
  return out;
}

void validate_single_jet_set(const SingleJetImpingementSet &set) {
  if (!(set.A > 0.0) || !std::isfinite(set.A)) {
    throw std::invalid_argument("validate_single_jet_set: A must be positive");
  }
  if (!(set.B > 0.0) || !std::isfinite(set.B)) {
    throw std::invalid_argument("validate_single_jet_set: B must be positive");
  }
  if (!(set.C >= 0.0) || !std::isfinite(set.C)) {
    throw std::invalid_argument(
        "validate_single_jet_set: C must be non-negative");
  }
  if (!std::isfinite(set.Re_exponent)) {
    throw std::invalid_argument(
        "validate_single_jet_set: Re_exponent must be finite");
  }
  if (!std::isfinite(set.n_const_heat_flux)) {
    throw std::invalid_argument(
        "validate_single_jet_set: n_const_heat_flux must be finite");
  }
  if (!std::isfinite(set.n_const_wall_temp)) {
    throw std::invalid_argument(
        "validate_single_jet_set: n_const_wall_temp must be finite");
  }
}

void validate_jet_array_set(const JetArrayCorrelationSet &set) {
  validate_fit(set.A_fit, "A_fit");
  validate_fit(set.m_fit, "m_fit");
  validate_fit(set.B_fit, "B_fit");
  validate_fit(set.n_fit, "n_fit");
}

}  // namespace cooling
}  // namespace combaero
