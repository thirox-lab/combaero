#include "side_stream_momentum.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "composition.h"
#include "compressible.h"
#include "inner_solve.h"
#include "input_validation.h"
#include "solver_interface.h"
#include "stagnation.h"
#include "thermo.h"

namespace combaero {

namespace {
// The impulse P + rho u^2 of a mass flux has its least value over P at Mach 1,
// so the face pressure leaves it as a square root and its slopes have no bound
// there (those of Pt have one). They are held at what they are where the
// impulse's slope in P is this, about Mach 1 - 1e-4: a Newton step stays
// finite, and the state itself is exact up to Mach 1. Any value from
// 1e-2 to 1e-6 does: 577 of 1100 random merge networks solve at 1e-2, 1e-3,
// 1e-4 and 1e-6, and all of 432 whose main inlet may run backwards.
constexpr double MERGE_IMPULSE_SLOPE_MIN = 1e-4;

// Below this impulse, in units of G sqrt(R Tt), a face may be past Mach 1: its
// value there is sqrt(2 (1 + gamma) / gamma) at a constant gamma, 1.79 to 2.
constexpr double MERGE_IMPULSE_NEAR_SONIC = 2.2;

// The sonic state of stagnation temperature Tt: static P over the impulse
// P + rho u^2, 1 / (1 + gamma*); the speed a*, which is rho u^2 over the mass
// flux; and Pt / P. Partials by Tt and by the mole fractions.
struct SonicFace {
  double T, part, a, ratio;
  double dpart_dTt, da_dTt, dratio_dTt;
  std::vector<double> dpart_dX, da_dX, dratio_dX;
};

SonicFace sonic_face(double Tt, const std::vector<double>& X) {
  const SonicStaticState son = sonic_static_state(Tt, 1.0, X);
  const double T = son.T;
  const double R = specific_gas_constant(X);
  const double MW = mwmix(X) / 1000.0;  // kg/mol
  const double Ru = R * MW;
  const double c = cp_mass(T, X);
  const double cv = c - R;
  const double gamma = c / cv;
  const double dgamma_dT = -R * dcp_dT(T, X) / MW / (cv * cv);
  SonicFace out;
  out.T = T;
  out.part = 1.0 / (1.0 + gamma);
  out.a = std::sqrt(gamma * R * T);
  const std::size_t n = X.size();
  double dH = 0.0;  // h(Tt) - h(T*) [J/kg]
  double lnr = 0.0; // (s(Tt) - s(T*)) / R
  for (std::size_t j = 0; j < n; ++j) {
    dH += X[j] * (h_species(j, Tt) - h_species(j, T)) / MW;
    lnr += X[j] * (s_species(j, Tt) - s_species(j, T)) / Ru;
  }
  out.ratio = std::exp(lnr);
  // The chain from (gamma, T*, R) to the three.
  auto dpart = [&](double dg) { return -out.part * out.part * dg; };
  auto da = [&](double dg, double dT, double dlnR) {
    return 0.5 * out.a * (dg / gamma + dT / T + dlnR);
  };
  const double dg_dTt = dgamma_dT * son.dT_dTt;
  out.dpart_dTt = dpart(dg_dTt);
  out.da_dTt = da(dg_dTt, son.dT_dTt, 0.0);
  out.dratio_dTt = out.ratio * (cp_mass(Tt, X) / Tt - c / T * son.dT_dTt) / R;
  // T* from h(Tt) - h(T*) = gamma R T* / 2 (sonic_static_state).
  const double F_T = -c - 0.5 * R * (gamma + T * dgamma_dT);
  out.dpart_dX.resize(n);
  out.da_dX.resize(n);
  out.dratio_dX.resize(n);
  for (std::size_t j = 0; j < n; ++j) {
    const double W = species_molar_mass(j) / 1000.0;
    const double dg_X = -Ru * cp_species(j, T) / (cv * cv * MW * MW);
    const double F_X = (h_species(j, Tt) - h_species(j, T) - dH * W) / MW -
                       0.5 * T * R * (dg_X - gamma * W / MW);
    const double dT = -F_X / F_T;
    const double dg = dg_X + dgamma_dT * dT;
    out.dpart_dX[j] = dpart(dg);
    out.da_dX[j] = da(dg, dT, -W / MW);
    out.dratio_dX[j] =
        out.ratio * ((s_species(j, Tt) - s_species(j, T)) / Ru - c / (R * T) * dT);
  }
  return out;
}

// d(dP)/dY_k of a drop dP ~ 1/rho at fixed (P, T) (#1146): rho = P MW /
// (R_u T), so d(dP)/dX_j = -dP W_j / MW, mapped onto the mass fractions.
std::vector<double> inverse_density_drop_dY(double dP, const std::vector<double>& X) {
  const double MW = mwmix(X);
  std::vector<double> g(X.size(), 0.0);
  for (std::size_t j = 0; j < X.size(); ++j) {
    g[j] = -dP * species_molar_mass(j) / MW;
  }
  return mole_gradient_to_mass(X, g);
}
}  // namespace

StationHalfDrop station_half_drop(double m_a, double m_b, double P, double T,
                                  const std::vector<double>& X, double area,
                                  double kappa, double m_in, double m_out) {
  if (!(area > 0.0) || !(P > 0.0) || !(T > 0.0)) {
    throw std::invalid_argument("station_half_drop: area, P and T must be positive");
  }
  auto [rho, drho_dT, drho_dP] = solver::density_and_jacobians(T, P, X);
  const double k = 0.5 / (rho * area * area);
  // Momentum flux m u = m^2 / (rho A) is positive whichever way the gas
  // moves: m^2, not m|m| (#815; m|m| flipped the drop for reversed flow).
  // The side stream's axial velocity follows the ARRIVING flow (#1178):
  // s = M_in / A_in = max(m_a, 0) - max(-m_b, 0), the mass-weighted mean
  // signed velocity of the streams arriving along the channel, times rho A
  // (M_in = max(m_a,0)^2 - max(-m_b,0)^2 and A_in = max(m_a,0) + max(-m_b,0)
  // share the factor A_in; s = 0 when nothing arrives). Forward s = m_a.
  // C0 across m_a = 0 and m_b = 0. Exactly at a joint the partials are the
  // right-sided ones (the flow at +0) for both flows, so a segment flow that
  // is m_b at one station and m_a at the next reads one side at both.
  const double s = std::max(m_a, 0.0) - std::max(-m_b, 0.0);
  const double ds_da = m_a >= 0.0 ? 1.0 : 0.0;
  const double ds_db = m_b < 0.0 ? 1.0 : 0.0;
  // Only side streams that LEAVE take the channel's axial momentum with them;
  // those that enter have none of it (#1184). What leaves is the net side
  // flow and, where streams enter too, the part that hides behind them
  // (#1609). C0 at m_a = m_b, whose partials are the entering side's.
  const double kappa_net = m_a > m_b ? kappa : 0.0;
  // Written so that forward flow (s = m_a, ds_da = 1, ds_db = 0) evaluates the
  // same operations as the m_a form it replaces, bit for bit.
  const double f = m_b * m_b - m_a * m_a + kappa_net * s * (m_a - m_b);
  StationHalfDrop out;
  out.dP = f * k;
  out.d_dm_a = (-2.0 * m_a + kappa_net * ((s + ds_da * m_a) - ds_da * m_b)) * k;
  out.d_dm_b = (2.0 * m_b + kappa_net * (ds_db * (m_a - m_b) - s)) * k;
  if (m_in > 0.0 && m_out > 0.0) {
    const double hidden = std::min(m_in, m_out);
    out.dP += kappa * s * hidden * k;
    out.d_dm_a += kappa * ds_da * hidden * k;
    out.d_dm_b += kappa * ds_db * hidden * k;
    (m_in < m_out ? out.d_dm_in : out.d_dm_out) = kappa * s * k;
  }
  const double d_drho = -out.dP / rho;
  out.d_dP = d_drho * drho_dP;
  out.d_dT = d_drho * drho_dT;
  out.d_dY = inverse_density_drop_dY(out.dP, X);
  return out;
}

StationImpulseFlow station_impulse_flow(double m_a, double m_b) {
  const double part = m_a < 0.0 && m_b > 0.0 ? 1.0 : 0.0;
  StationImpulseFlow out;
  out.m = std::sqrt(0.5 * (m_a * m_a + m_b * m_b + part * m_a * m_b));
  if (out.m > 0.0) {
    out.d_dm_a = 0.5 * (m_a + 0.5 * part * m_b) / out.m;
    out.d_dm_b = 0.5 * (m_b + 0.5 * part * m_a) / out.m;
  }
  return out;
}

StationHalfDrop segment_area_change_drop(double m, double P, double T,
                                         const std::vector<double>& X, double area_from,
                                         double area_to) {
  if (!(area_from > 0.0) || !(area_to > 0.0) || !(P > 0.0) || !(T > 0.0)) {
    throw std::invalid_argument(
        "segment_area_change_drop: areas, P and T must be positive");
  }
  StationHalfDrop out;
  if (area_from == area_to) {
    out.d_dY.assign(X.size(), 0.0);
    return out;
  }
  auto [rho, drho_dT, drho_dP] = solver::density_and_jacobians(T, P, X);
  const double c = 0.5 * (1.0 / (area_to * area_to) - 1.0 / (area_from * area_from)) / rho;
  out.dP = m * m * c;
  out.d_dm_a = 2.0 * m * c;
  const double d_drho = -out.dP / rho;
  out.d_dP = d_drho * drho_dP;
  out.d_dT = d_drho * drho_dT;
  out.d_dY = inverse_density_drop_dY(out.dP, X);
  return out;
}

StationHalfDrop channel_entry_drop(double m, double P, double T,
                                   const std::vector<double>& X, double area,
                                   double K_in) {
  if (!(area > 0.0) || !(P > 0.0) || !(T > 0.0)) {
    throw std::invalid_argument("channel_entry_drop: area, P and T must be positive");
  }
  auto [rho, drho_dT, drho_dP] = solver::density_and_jacobians(T, P, X);
  const double k = 0.5 * (1.0 + K_in) / (rho * area * area);
  // Only an entering flow accelerates out of the reservoir; a reversed one
  // discharges into it at static continuity (see the header).
  const double m_in = std::max(m, 0.0);
  StationHalfDrop out;
  out.dP = m_in * m_in * k;
  out.d_dm_a = 2.0 * m_in * k;  // the entering flow is "m_a"
  const double d_drho = -out.dP / rho;
  out.d_dP = d_drho * drho_dP;
  out.d_dT = d_drho * drho_dT;
  out.d_dY = inverse_density_drop_dY(out.dP, X);
  return out;
}

StationHalfDrop channel_entry_head(double m, double P, double Tt,
                                   const std::vector<double>& X, double area,
                                   double K_in) {
  if (Tt < thermo::T_FLOOR) {  // a probe's, below 0 K too (#1590)
    StationHalfDrop at = channel_entry_head(m, P, thermo::T_FLOOR, X, area, K_in);
    at.d_dT = 0.0;
    return at;
  }
  if (!(area > 0.0) || !(P > 0.0) || std::isnan(Tt)) {
    throw std::invalid_argument("channel_entry_head: area and P must be positive, Tt a number");
  }
  StationHalfDrop out;
  if (!(m > 0.0)) {
    out.d_dY.assign(X.size(), 0.0);
    return out;
  }
  const double G = m / area;
  const ChamberStaticState st = chamber_static_state(Tt, P, G, X);
  const ChamberStaticStateDX sx = chamber_static_state_dX(Tt, P, G, X);
  const double Pt = P * std::exp(st.lnPtP);
  // K_in dynamic heads, G^2 / (2 rho) = G^2 R T / (2 P).
  const double loss = 0.5 * K_in * G * G * specific_gas_constant(X) * st.T / P;
  out.dP = P * std::expm1(st.lnPtP) + loss;
  out.d_dm_a = (Pt * st.dln_dG + loss * (2.0 / G + st.dT_dG / st.T)) / area;
  out.d_dP = std::expm1(st.lnPtP) + Pt * st.dln_dP + loss * (st.dT_dP / st.T - 1.0 / P);
  out.d_dT = Pt * st.dln_dTt + loss * st.dT_dTt / st.T;
  const double MW = mwmix(X) / 1000.0;
  std::vector<double> g(X.size());
  for (std::size_t j = 0; j < X.size(); ++j) {
    g[j] = Pt * sx.dlnPtP_dX[j] +
           loss * (sx.dT_dX[j] / st.T - species_molar_mass(j) / 1000.0 / MW);
  }
  out.d_dY = mole_gradient_to_mass(X, g);
  return out;
}

namespace {

// rho of the gas moving at mass flux G and stagnation temperature Tt.
struct MovingDensity {
  double rho;
  ChamberStaticState st;
};

MovingDensity moving_density(double Tt, double P, double G, const std::vector<double>& X,
                             double R) {
  const ChamberStaticState st = chamber_static_state(Tt, P, G, X);
  return {P / (R * st.T), st};
}

// int_a^b f(p) dp for a smooth f that rises like p: 8-point Gauss-Legendre on
// panels that at most double p.
template <typename F>
void gauss_over_pressure(double a, double b, F&& add) {
  constexpr std::array<double, 4> x = {0.1834346424956498, 0.5255324099163290,
                                       0.7966664774136267, 0.9602898564975363};
  constexpr std::array<double, 4> w = {0.3626837833783620, 0.3137066458778873,
                                       0.2223810344533745, 0.1012285362903763};
  const int panels = std::max(1, static_cast<int>(std::ceil(std::log2(b / a))));
  const double ratio = std::pow(b / a, 1.0 / panels);
  double lo = a;
  for (int k = 0; k < panels; ++k) {
    // One panel: b - a as given, not from a power of b / a.
    const double hi = k + 1 == panels ? b : lo * ratio;
    const double mid = 0.5 * (lo + hi);
    const double half = 0.5 * (hi - lo);
    for (std::size_t i = 0; i < x.size(); ++i) {
      add(mid - half * x[i], half * w[i]);
      add(mid + half * x[i], half * w[i]);
    }
    lo = hi;
  }
}

}  // namespace

FrictionRise duct_friction_rise(double m, double P, double Tt, const std::vector<double>& X,
                                double area, double phi) {
  if (Tt < thermo::T_FLOOR) {
    FrictionRise at = duct_friction_rise(m, P, thermo::T_FLOOR, X, area, phi);
    at.d_dT = 0.0;
    return at;
  }
  if (!(area > 0.0) || !(P > 0.0) || std::isnan(Tt) || !(phi >= 0.0) || !(m >= 0.0)) {
    throw std::invalid_argument(
        "duct_friction_rise: area and P must be positive, m and phi not negative, Tt a number");
  }
  const double G = m / area;
  const double R = specific_gas_constant(X);
  const MovingDensity out_end = moving_density(Tt, P, G, X, R);
  // g = d(phi)/d(P_in) = rho - G^2 dln(rho)/dP: 0 at Mach 1.
  const auto slope = [&](const MovingDensity& at, double p) {
    return at.rho - G * G * (1.0 / p - at.st.dT_dP / at.st.T);
  };
  if (phi == 0.0) {
    // Nothing, at Mach 1 too, where the slopes below are 0 / 0.
    FrictionRise none;
    none.d_dphi = 1.0 / std::max(slope(out_end, P), 1e-6 * out_end.rho);
    none.d_dY.assign(X.size(), 0.0);
    return none;
  }
  // From above: rho >= p / (R Tt) and T_in >= T_out, so the isothermal rise
  // P_in^2 = P^2 + 2 R Tt (phi + G^2 ln(P_in / P)) is no smaller than the
  // root, and phi(P_in) is convex: Newton comes down to it.
  double P_in = std::sqrt(P * P + 2.0 * R * Tt * phi);
  for (int i = 0; i < 60; ++i) {
    const double next = std::sqrt(P * P + 2.0 * R * Tt * (phi + G * G * std::log(P_in / P)));
    const bool done = next - P_in <= 1e-3 * P_in;
    P_in = next;
    if (done) {
      break;
    }
  }
  P_in = std::max(P_in, P);
  FrictionRise out;
  double rise = P_in - P;
  MovingDensity in_end = out_end;
  for (int i = 0; i < 60; ++i) {
    P_in = P + rise;
    in_end = moving_density(Tt, P_in, G, X, R);
    double sum = 0.0;
    gauss_over_pressure(P, P_in, [&](double p, double w) {
      sum += w * moving_density(Tt, p, G, X, R).rho;
    });
    const double miss = sum - G * G * std::log(in_end.rho / out_end.rho) - phi;
    const double g = slope(in_end, P_in);
    if (!(g > 0.0) || !(rise > 0.0)) {
      break;
    }
    const double step = miss / g;
    rise = std::max(rise - step, 0.0);
    if (std::abs(step) <= 1e-13 * P_in) {
      break;
    }
  }
  P_in = P + rise;
  in_end = moving_density(Tt, P_in, G, X, R);
  out.dP = rise;

  // phi(P_in, P, m, Tt, X) held: dP_in/dz = -(d phi/dz) / g_in.
  const std::size_t n = X.size();
  const double ln_ratio = std::log(in_end.rho / out_end.rho);
  double by_G = -2.0 * G * ln_ratio;
  double by_T = 0.0;
  std::vector<double> by_X(n, 0.0);
  const double MW = mwmix(X) / 1000.0;
  // d ln(rho) by G, Tt and X_j at fixed p, times c.
  const auto add_dlnrho = [&](const ChamberStaticState& st, double p, double c) {
    const ChamberStaticStateDX sx = chamber_static_state_dX(Tt, p, G, X);
    by_G -= c * st.dT_dG / st.T;
    by_T -= c * st.dT_dTt / st.T;
    for (std::size_t j = 0; j < n; ++j) {
      by_X[j] += c * (species_molar_mass(j) / 1000.0 / MW - sx.dT_dX[j] / st.T);
    }
  };
  if (rise > 0.0) {
    gauss_over_pressure(P, P_in, [&](double p, double w) {
      const MovingDensity at = moving_density(Tt, p, G, X, R);
      add_dlnrho(at.st, p, w * at.rho);
    });
  }
  add_dlnrho(in_end.st, P_in, -G * G);
  add_dlnrho(out_end.st, P, G * G);
  const double g_in = std::max(slope(in_end, P_in), 1e-6 * in_end.rho);
  const double g_out = slope(out_end, P);
  out.d_dphi = 1.0 / g_in;
  out.d_dP = g_out / g_in - 1.0;
  out.d_dm = -by_G / g_in / area;
  out.d_dT = -by_T / g_in;
  for (double& d : by_X) {
    d /= -g_in;
  }
  out.d_dY = mole_gradient_to_mass(X, by_X);
  return out;
}

double duct_march_station(int k, int cells) {
  if (cells < 1 || k < 0 || k > cells) {
    throw std::invalid_argument("duct_march_station: k from 0 to cells, cells at least 1");
  }
  const double r = static_cast<double>(k) / cells;
  return 1.0 - r * r * (3.0 - 2.0 * r);
}

MarchRise duct_march_rise(double m, double P, double Tt_in, double Tt_out,
                          const std::vector<double>& X, double area_in, double area_out,
                          const std::vector<double>& phi) {
  if (std::min(Tt_in, Tt_out) < thermo::T_FLOOR) {
    const double T_in = std::max(Tt_in, thermo::T_FLOOR);
    const double T_out = std::max(Tt_out, thermo::T_FLOOR);
    MarchRise at = duct_march_rise(m, P, T_in, T_out, X, area_in, area_out, phi);
    at.d_dT_in *= T_in == Tt_in ? 1.0 : 0.0;
    at.d_dT_out *= T_out == Tt_out ? 1.0 : 0.0;
    return at;
  }
  if (!(std::min(area_in, area_out) > 0.0) || !(P > 0.0) || std::isnan(Tt_in + Tt_out) ||
      !(m >= 0.0) || phi.size() < 2 ||
      !std::all_of(phi.begin(), phi.end(), [](double f) { return f >= 0.0; })) {
    throw std::invalid_argument(
        "duct_march_rise: areas and P must be positive, m and phi not negative, both Tt numbers, "
        "phi at two stations at least");
  }
  const std::size_t stations = phi.size();
  const int cells = static_cast<int>(stations) - 1;
  // Station k stands for half of the cell on either side.
  const auto edge = [&](int k) { return duct_march_station(k, cells); };
  const auto share = [&](int k) {
    return 0.5 * (edge(std::max(k - 1, 0)) - edge(std::min(k + 1, cells)));
  };
  MarchRise out;
  out.d_dphi.assign(stations, 0.0);
  const std::size_t n = X.size();
  const bool tapers = area_in != area_out;
  if (m == 0.0) {
    // No flux: P_in^2 = P^2 + 2 R sum(Tt phi), each station at its own Tt.
    const double R = specific_gas_constant(X);
    double sum = 0.0;
    double by_in = 0.0;
    double by_out = 0.0;
    for (int k = 0; k <= cells; ++k) {
      const double part = share(k) * phi[static_cast<std::size_t>(k)];
      sum += part * (Tt_in + edge(k) * (Tt_out - Tt_in));
      by_in += part * (1.0 - edge(k));
      by_out += part * edge(k);
    }
    const double P_in = std::sqrt(P * P + 2.0 * R * sum);
    out.dP = 2.0 * R * sum / (P_in + P);
    out.d_dP = P / P_in - 1.0;
    out.d_dT_in = R * by_in / P_in;
    out.d_dT_out = R * by_out / P_in;
    for (int k = 0; k <= cells; ++k) {
      out.d_dphi[static_cast<std::size_t>(k)] =
          share(k) * R * (Tt_in + edge(k) * (Tt_out - Tt_in)) / P_in;
    }
    const double MW = mwmix(X) / 1000.0;
    std::vector<double> by_X(n);
    for (std::size_t j = 0; j < n; ++j) {
      by_X[j] = -R * sum / P_in * species_molar_mass(j) / 1000.0 / MW;
    }
    out.d_dY = mole_gradient_to_mass(X, by_X);
    return out;
  }
  // One friction at the mean phi, where nothing else changes on the way.
  const bool plain = Tt_in == Tt_out && !tapers;
  if (plain) {
    double mean = 0.0;
    for (int k = 0; k <= cells; ++k) {
      mean += share(k) * phi[static_cast<std::size_t>(k)];
    }
    const FrictionRise r = duct_friction_rise(m, P, Tt_out, X, area_out, mean);
    out.dP = r.dP;
    out.d_dm = r.d_dm;
    out.d_dP = r.d_dP;
    for (int k = 0; k <= cells; ++k) {
      out.d_dphi[static_cast<std::size_t>(k)] = share(k) * r.d_dphi;
    }
    out.d_dY = r.d_dY;  // by Tt at either end: from the march below
  }
  // A pressure on its way up, with its slopes by m, P, Tt_in, Tt_out, phi[k], Y.
  struct Traced {
    double v;
    std::vector<double> d;
  };
  const std::size_t of_phi = 4;
  const std::size_t of_Y = of_phi + stations;
  // k times the slopes of ``from``, plus those of a step in the gas of ``at``.
  const auto step = [&](double v, const Traced& from, double k, double by_m, double by_T,
                        double at, const std::vector<double>& by_Y) {
    Traced to{v, from.d};
    for (double& d : to.d) {
      d *= k;
    }
    to.d[0] += by_m;
    to.d[2] += by_T * (1.0 - at);
    to.d[3] += by_T * at;
    for (std::size_t q = 0; q < n; ++q) {
      to.d[of_Y + q] += by_Y[q];
    }
    return to;
  };
  // a v + b w, its slopes with them.
  const auto sum = [](const Traced& v, double a, const Traced& w, double b) {
    Traced to = v;
    to.v = a * v.v + b * w.v;
    for (std::size_t q = 0; q < to.d.size(); ++q) {
      to.d[q] = a * v.d[q] + b * w.d[q];
    }
    return to;
  };
  const auto less = [&](const Traced& v, const Traced& w) { return sum(v, 1.0, w, -1.0); };
  const auto times = [&](const Traced& v, const Traced& w) {
    Traced to = sum(v, w.v, w, v.v);
    to.v = v.v * w.v;
    return to;
  };
  const auto over = [&](const Traced& v, const Traced& w) {
    Traced to = sum(v, 1.0 / w.v, w, -v.v / (w.v * w.v));
    to.v = v.v / w.v;
    return to;
  };
  const Traced zero{0.0, std::vector<double>(of_Y + n, 0.0)};
  Traced p = zero;  // the static
  p.v = P;
  p.d[1] = 1.0;
  double x = 1.0;          // where it is, from the inlet (0) to the outlet (1)
  double area = area_out;  // the section it is in
  const auto Tt_at = [&](double at) { return Tt_in + at * (Tt_out - Tt_in); };
  const auto area_at = [&](double at) { return area_in + at * (area_out - area_in); };
  const std::vector<double> Y = mole_to_mass(X);
  const auto sonic = [&](double at) {
    const solver::SonicStatic son = solver::sonic_static_pressure(Tt_at(at), m / area, Y);
    return step(son.P, zero, 0.0, son.dP_dG / area, son.dP_dTt, at, son.dP_dY);
  };
  const auto total = [&]() {
    const StationHalfDrop head = channel_entry_head(m, p.v, Tt_at(x), X, area, 0.0);
    return step(p.v + head.dP, p, 1.0 + head.d_dP, head.d_dm_a, head.d_dT, x, head.d_dY);
  };
  // What the duct has too little in total pressure where its static is held at
  // the sonic one, until the next friction (``rub``) makes up for it.
  Traced lack = zero;
  // The subsonic static of the total pressure Pt here, or the sonic one.
  const auto come_to = [&](const Traced& Pt) {
    const solver::ApproachStatic to =
        solver::approach_static_pressure(Pt.v, Tt_at(x), m / area, Y, false);
    if (to.choked) {
      p = sonic(x);
      lack = less(total(), Pt);
      return;
    }
    p = step(to.P, Pt, to.dP_dPt, to.dP_dG / area, to.dP_dTt, x, to.dP_dY);
    lack = zero;
  };
  // P + G^2 / rho here.
  const auto impulse = [&]() {
    const double G = m / area;
    const double R = specific_gas_constant(X);
    const ChamberStaticState at = chamber_static_state(Tt_at(x), p.v, G, X);
    const ChamberStaticStateDX by = chamber_static_state_dX(Tt_at(x), p.v, G, X);
    const double c = G * G * R / p.v;
    const double MW = mwmix(X) / 1000.0;
    std::vector<double> by_X(n);
    for (std::size_t j = 0; j < n; ++j) {
      by_X[j] = c * (by.dT_dX[j] - at.T * species_molar_mass(j) / 1000.0 / MW);
    }
    return step(p.v + c * at.T, p, 1.0 + c * (at.dT_dP - at.T / p.v),
                (2.0 * G * R / p.v * at.T + c * at.dT_dG) / area, c * at.dT_dTt, x,
                mole_gradient_to_mass(X, by_X));
  };
  const auto heat_to = [&](double x_up) {
    // At one impulse, less what it lacks: at one Tt and flux a total pressure
    // moves it by P / Pt as much, rho Tt ds = -dPt / rho_t.
    const bool lacks = lack.v > 0.0;
    const Traced short_of = lacks ? times(lack, over(p, total())) : zero;
    const MergeFaceState f = chamber_merge_face_state(m, Tt_at(x_up), X, m, p.v, Tt_at(x), X,
                                                      short_of.v * area, area, false, true);
    if (f.choked) {
      const Traced had = less(impulse(), short_of);
      x = x_up;
      p = sonic(x);
      lack = times(less(impulse(), had), over(total(), p));
      return;
    }
    const double by_side = f.dPf_dJ * area;
    p = step(f.P_face, p, f.dPf_dP, f.dPf_dm_main, f.dPf_dT_main, x_up, f.dPf_dY_main);
    p = step(p.v, p, 1.0, f.dPf_dm_out, f.dPf_dT, x, f.dPf_dY);
    if (lacks) {
      p = sum(p, 1.0, short_of, by_side);
      p.v = f.P_face;
      lack = zero;
    }
    x = x_up;
  };
  // At one total pressure and temperature.
  const auto section_to = [&](double x_up) {
    const double before = p.v;
    const Traced Pt = less(total(), lack);
    area = area_at(x_up);
    come_to(Pt);
    out.dP_section += p.v - before;
  };
  const auto rub = [&](int k, double part) {
    const std::size_t at = static_cast<std::size_t>(k);
    const FrictionRise r = duct_friction_rise(m, p.v, Tt_at(x), X, area, phi[at] * part);
    p = step(p.v + r.dP, p, 1.0 + r.d_dP, r.d_dm, r.d_dT, x, r.d_dY);
    p.d[of_phi + at] += r.d_dphi * part;
  };
  // Friction first: next to a sonic outlet a jump back to hotter gas, or to a
  // narrower section, passes Mach 1 before any friction has slowed it, a choke
  // that is not there.
  for (int k = 0; k <= cells; ++k) {
    if (k > 0) {
      // The section half on either side of the heat: second order together.
      if (tapers) {
        section_to(0.5 * (x + edge(k)));
      }
      heat_to(edge(k));
      if (tapers) {
        section_to(edge(k));
      }
    }
    if (!(lack.v > 0.0)) {
      rub(k, share(k));
      continue;
    }
    // The friction of the cell just passed makes up for what the section and the
    // heat took too much, or the static stays the sonic one: no subsonic state
    // here, and the pressure left over is lost.
    rub(k, 0.5 * (edge(k - 1) - edge(k)));
    come_to(less(total(), lack));
    if (lack.v > 0.0) {
      out.choked = true;
      lack = zero;
    }
    if (k < cells) {
      rub(k, 0.5 * (edge(k) - edge(k + 1)));
    }
  }
  const auto phi_slopes = p.d.begin() + static_cast<std::ptrdiff_t>(of_phi);
  const auto Y_slopes = p.d.begin() + static_cast<std::ptrdiff_t>(of_Y);
  out.d_dT_in = p.d[2];
  out.d_dT_out = p.d[3];
  out.d_dphi.assign(phi_slopes, Y_slopes);
  if (plain) {
    return out;  // its value is duct_friction_rise's, above
  }
  out.dP = p.v - P;
  out.d_dm = p.d[0];
  out.d_dP = p.d[1] - 1.0;
  out.d_dY.assign(Y_slopes, p.d.end());
  return out;
}

MergeFaceState chamber_merge_face_state(double m_main, double Tt_main,
                                        const std::vector<double>& X_main,
                                        double m_out, double P, double Tt,
                                        const std::vector<double>& X,
                                        double side_momentum, double area,
                                        bool incompressible,
                                        bool outlet_subsonic) {
  if (!(area > 0.0) || !(P > 0.0) || !(Tt > 0.0) || !(Tt_main > 0.0)) {
    throw std::invalid_argument(
        "chamber_merge_face_state: area, P, Tt and Tt_main must be positive");
  }

  if (incompressible) {
    // Low-Mach limit (#588): rho = P / (R Tt) for both streams, at the
    // chamber pressure. Linear in P_f; every sensitivity is closed form.
    MergeFaceState out;
    const double R = specific_gas_constant(X);
    const double Rm = specific_gas_constant(X_main);
    const double A2 = area * area;
    const double a = m_main * m_main / A2;  // main impulse factor
    const double b = m_out * m_out / A2;    // outlet impulse factor
    const double vm = Rm * Tt_main / P;     // 1 / rho_main
    const double vo = R * Tt / P;           // 1 / rho
    out.P_face = P + b * vo - side_momentum / area - a * vm;
    out.Pt_face = out.P_face + 0.5 * a * vm;
    out.M_face = std::abs(m_main) * vm / area / speed_of_sound(Tt_main, X_main);
    out.choked = false;
    out.dPf_dm_main = -2.0 * m_main * vm / A2;
    out.dPf_dm_out = 2.0 * m_out * vo / A2;
    out.dPf_dJ = -1.0 / area;
    out.dPf_dP = 1.0 - b * vo / P + a * vm / P;
    out.dPf_dT = b * R / P;
    out.dPf_dT_main = -a * Rm / P;
    out.dPtf_dm_main = -m_main * vm / A2;
    out.dPtf_dm_out = out.dPf_dm_out;
    out.dPtf_dJ = out.dPf_dJ;
    out.dPtf_dP = 1.0 - b * vo / P + 0.5 * a * vm / P;
    out.dPtf_dT = out.dPf_dT;
    out.dPtf_dT_main = -0.5 * a * Rm / P;
    // Composition: R = R_u / MW in both specific volumes, dR/dX_j = -R W_j / MW.
    {
      const std::size_t n = X.size();
      const double MW = mwmix(X) / 1000.0;
      const double MWm = mwmix(X_main) / 1000.0;
      std::vector<double> gPf(n), gPfm(n), gPtm(n);
      for (std::size_t j = 0; j < n; ++j) {
        const double W = species_molar_mass(j) / 1000.0;
        gPf[j] = -b * vo * W / MW;
        gPfm[j] = a * vm * W / MWm;
        gPtm[j] = 0.5 * a * vm * W / MWm;
      }
      out.dPf_dY = mole_gradient_to_mass(X, gPf);
      out.dPtf_dY = out.dPf_dY;
      out.dPf_dY_main = mole_gradient_to_mass(X_main, gPfm);
      out.dPtf_dY_main = mole_gradient_to_mass(X_main, gPtm);
    }
    return out;
  }
  const double A = area;
  const double J = side_momentum;

  // Chamber (outlet) side: static T from the chamber's stagnation Tt and the
  // outlet mass flux (#578), the same solve as the chamber's own closure.
  const double R = specific_gas_constant(X);
  const double s_out = m_out >= 0.0 ? 1.0 : -1.0;
  const ChamberStaticState cs = chamber_static_state(Tt, P, std::abs(m_out) / A, X);
  // Outlet momentum flux per area, m|m| / (rho A^2) = m|m| R Ts / (P A^2).
  const double q = m_out * std::abs(m_out) * R * cs.T / (P * A * A);
  double Pi = P + q - J / A;
  double dPi_dP = 1.0 + q * (cs.dT_dP / cs.T - 1.0 / P);
  double dPi_dmout =
      2.0 * std::abs(m_out) * R * cs.T / (P * A * A) + q * (cs.dT_dG * s_out / A) / cs.T;
  double dPi_dTt = q * cs.dT_dTt / cs.T;
  const double dPi_dJ = -1.0 / A;
  const bool past = outlet_subsonic && cs.M > 1.0;
  SonicFace son;  // of the outlet's gas, past its Mach 1
  if (past) {
    // The static keeps the part of the impulse it has at Mach 1, as the
    // choked face below: Pi = P / part, whatever the flux.
    son = sonic_face(Tt, X);
    Pi = P / son.part - J / A;
    dPi_dP = 1.0 / son.part;
    dPi_dmout = 0.0;
    dPi_dTt = -P / (son.part * son.part) * son.dpart_dTt;
  }

  // Main face: static (P_f, T_f) from the impulse and the main stream's
  // stagnation Tt_main (#578; T_main was read as static before):
  //   F1 = P_f + c T_f / P_f - Pi = 0,   c = m_main^2 R_m / A^2
  //   F2 = T_f - Ts(Tt_main, P_f, |m_main| / A) = 0
  // Along F2 the impulse P_f + c T_f / P_f falls with P_f down to Mach 1 and
  // rises again below, so a Pi above its value there has one subsonic root.
  // Newton from P_f = Pi, right of the root on a convex branch, falls onto it;
  // the sonic pressure bounds a step. (A fixed point in T_f on the quadratic
  // F1, used until #1581, folds where gamma M^2 = 1: it did not converge from
  // Mach 0.8 and called a face between Mach 0.85 and 1 choked.)
  const double Rm = specific_gas_constant(X_main);
  const double c = m_main * m_main * Rm / (A * A);
  const double Gm = std::abs(m_main) / A;
  // Only a face that may be near Mach 1 needs the sonic state.
  const bool near = Pi <= MERGE_IMPULSE_NEAR_SONIC * Gm * std::sqrt(Rm * Tt_main);
  const SonicFace sonic = near ? sonic_face(Tt_main, X_main) : SonicFace{};
  // At Mach 1 rho u^2 = G a* and P = G a* part / (1 - part).
  const double Pi_sonic = near ? Gm * sonic.a / (1.0 - sonic.part) : 0.0;
  const bool choked = near && !(Pi > Pi_sonic);
  double P_f = Pi;
  ChamberStaticState fs{};
  double F1_Pf = 1.0;  // dF1/dP_f along F2
  if (choked) {
    // No subsonic root. P_f stays the part of the impulse it is at Mach 1.
    // Pt_f goes on along its own slope there: taken from the supersonic state
    // at P_f it rises again as the impulse falls, and the second Pi of a Pt
    // was a root that solves ended on.
    P_f = sonic.part * Pi;
  } else {
    double lo = sonic.part * Pi_sonic;
    for (int it = 0;; ++it) {
      fs = chamber_static_state(Tt_main, P_f, Gm, X_main);
      const double F1 = P_f + c * fs.T / P_f - Pi;
      F1_Pf = 1.0 + c / P_f * (fs.dT_dP - fs.T / P_f);
      double next = P_f - F1 / F1_Pf;
      if (!(F1_Pf > 0.0 && next > lo)) {
        next = 0.5 * (lo + P_f);
      }
      const double step = next - P_f;
      // It falls onto the root, so a step up is rounding: next to Mach 1 that
      // of the balance over a slope of almost 0.
      if (step >= 0.0) {
        break;
      }
      P_f = next;
      if (step >= -1e-14 * Pi) {
        break;
      }
      if (it + 1 == inner_solve::kMergeFaceMaxIter) {
        if (inner_solve::cap_exit_is_root(step, Pi)) {
          break;
        }
        inner_solve::throw_no_convergence("merge face state (side_stream_momentum)",
                                          inner_solve::kMergeFaceMaxIter, "P step [Pa]", step);
      }
    }
    fs = chamber_static_state(Tt_main, P_f, Gm, X_main);
    F1_Pf = std::max(1.0 + c / P_f * (fs.dT_dP - fs.T / P_f), MERGE_IMPULSE_SLOPE_MIN);
  }
  const double T_f = choked ? sonic.T : fs.T;
  MergeFaceState out;
  out.P_face = P_f;
  out.choked = choked;
  out.outlet_past_sonic = past;
  const double u_f = choked ? sonic.a : Gm * Rm * T_f / P_f;
  out.M_face = choked ? Pi_sonic / Pi : u_f / speed_of_sound(T_f, X_main);
  // Pt_f = P_f exp((s(Tt_main) - s(T_f)) / R_m), consistent with the main
  // stream's own stagnation state; the entropy difference is the integrated
  // one from the static-state solve (no cancellation, #579).
  const double ratio = choked ? sonic.ratio : std::exp(fs.lnPtP);
  const double Pt_f = choked ? ratio * (Pi - Gm * sonic.a) : P_f * ratio;
  out.Pt_face = Pt_f;

  // Sensitivities of P_f by the implicit function theorem on F1 along F2.
  // Those of Pt_f need no slope of the impulse: with T ds = dh - dP / rho along
  // the adiabat, d ln Pt_f = (dPi - u_f dGm) / P_f at fixed Tt_main and gas.
  // So they are finite at Mach 1, where the choked bound goes on along them.
  const double dPf_dPi = choked ? sonic.part : 1.0 / F1_Pf;
  const double dPt_dPi = ratio;
  // m_main: through c and through the face mass flux Gm.
  const double sgn_m = m_main >= 0.0 ? 1.0 : -1.0;
  if (!choked) {
    const double dc_dmm = 2.0 * m_main * Rm / (A * A);
    out.dPf_dm_main = -(T_f * dc_dmm + c * fs.dT_dG * sgn_m / A) / P_f / F1_Pf;
  }
  out.dPtf_dm_main = -ratio * u_f * sgn_m / A;
  if (choked) {
    out.dPf_dT_main = sonic.dpart_dTt * Pi;
    out.dPtf_dT_main =
        sonic.dratio_dTt * (Pi - Gm * sonic.a) - ratio * Gm * sonic.da_dTt;
  } else {
    out.dPf_dT_main = -c / P_f * fs.dT_dTt / F1_Pf;
    out.dPtf_dT_main = Pt_f * cp_mass(Tt_main, X_main) / Rm * (1.0 / Tt_main - 1.0 / T_f);
  }

  // Inputs that reach the face only through Pi.
  auto through_Pi = [&](double dPi_dx, double& dPf_out, double& dPt_out) {
    dPf_out = dPf_dPi * dPi_dx;
    dPt_out = dPt_dPi * dPi_dx;
  };
  through_Pi(dPi_dP, out.dPf_dP, out.dPtf_dP);
  through_Pi(dPi_dmout, out.dPf_dm_out, out.dPtf_dm_out);
  through_Pi(dPi_dJ, out.dPf_dJ, out.dPtf_dJ);
  through_Pi(dPi_dTt, out.dPf_dT, out.dPtf_dT);

  // Composition (#743). Outlet gas X: through Pi (R and the outlet static T
  // in q). Main X: through c = m_main^2 R_m / A^2 (F1), the face static T
  // (F2) and the entropy difference in Pt_f.
  {
    const std::size_t n = X.size();
    const double MW = mwmix(X) / 1000.0;
    const double MWm = mwmix(X_main) / 1000.0;
    const double Ru = Rm * MWm;
    const ChamberStaticStateDX cx = chamber_static_state_dX(Tt, P, std::abs(m_out) / A, X);
    std::vector<double> gPf(n), gPt(n), gPfm(n), gPtm(n);
    for (std::size_t j = 0; j < n; ++j) {
      double dPi_dX = q * (-species_molar_mass(j) / 1000.0 / MW + cx.dT_dX[j] / cs.T);
      if (past) {
        dPi_dX = -P / (son.part * son.part) * son.dpart_dX[j];
      }
      through_Pi(dPi_dX, gPf[j], gPt[j]);
    }
    if (choked) {
      for (std::size_t j = 0; j < n; ++j) {
        gPfm[j] = sonic.dpart_dX[j] * Pi;
        gPtm[j] = sonic.dratio_dX[j] * (Pi - Gm * sonic.a) - ratio * Gm * sonic.da_dX[j];
      }
    } else {
      const ChamberStaticStateDX fx = chamber_static_state_dX(Tt_main, P_f, Gm, X_main);
      double dH = 0.0;  // h(Tt_main) - h(T_f) [J/kg]
      for (std::size_t j = 0; j < n; ++j) {
        dH += X_main[j] * (h_species(j, Tt_main) - h_species(j, T_f)) / MWm;
      }
      for (std::size_t j = 0; j < n; ++j) {
        const double W = species_molar_mass(j) / 1000.0;
        gPfm[j] = -(-T_f * c * W / MWm + c * fx.dT_dX[j]) / P_f / F1_Pf;
        const double dh = (h_species(j, Tt_main) - h_species(j, T_f) - dH * W) / MWm;
        const double ds = (s_species(j, Tt_main) - s_species(j, T_f)) / Ru;
        gPtm[j] = Pt_f * (ds - dh / (Rm * T_f));
      }
    }
    out.dPf_dY = mole_gradient_to_mass(X, gPf);
    out.dPtf_dY = mole_gradient_to_mass(X, gPt);
    out.dPf_dY_main = mole_gradient_to_mass(X_main, gPfm);
    out.dPtf_dY_main = mole_gradient_to_mass(X_main, gPtm);
  }
  return out;
}

namespace {
// w(Pt, Tt, P) and its partials, analytic (#816). The gas is ideal with
// cp(T): along the isentrope s0(T) - R ln P = s0(Tt) - R ln Pt, so
//   (cp(T)/T) dT = (cp(Tt)/Tt) dTt - R dPt/Pt + R dP/P   (mass-specific).
struct JetW {
  double w = 0.0;
  bool choked = false;
  double dw_dPt = 0.0, dw_dTt = 0.0, dw_dP = 0.0;
  // d/dX_j at fixed (Pt, Tt, P), on the extension of the mixture properties
  // linear in X (h, s0, cp molar) with MW = sum X W (#1146). Empty: no jet.
  std::vector<double> dw_dX;
};

JetW jet_w(double Pt, double Tt, double P, const std::vector<double>& X) {
  JetW out;
  if (!(Pt > 0.0) || !(Tt > 0.0) || !(P > 0.0) || P >= Pt) {
    return out;
  }
  const double R = specific_gas_constant(X);
  const double cp_t = cp_mass(Tt, X);
  // The sonic state ON the isentrope: T* from h(Tt) - h(T*) = a(T*)^2 / 2 (a
  // smooth Newton solve), P* = Pt exp((s0(T*) - s0(Tt)) / R). The golden-
  // section mass-flux maximum (critical_pressure_ratio) locates the same
  // point only to ~1e-8 of Pt on a flat peak, noise the choked w carried.
  const double T_star = T_from_stagnation(Tt, 1.0, X);
  const double P_star =
      Pt * std::exp((s_mass(T_star, X, Pt) - s_mass(Tt, X, Pt)) / R);
  if (P >= P_star) {
    const double M = mach_from_pressure_ratio(Tt, Pt, P, X);
    const double Ts = T_from_stagnation(Tt, M, X);
    out.w = M * speed_of_sound(Ts, X);
    if (!(out.w > 0.0)) {
      return out;
    }
    // w^2 = 2 (h(Tt) - h(Ts)): dw = (cp(Tt) dTt - cp(Ts) dTs) / w, with dTs
    // from the isentrope: dTs = (Ts/cp(Ts)) ((cp(Tt)/Tt) dTt - R dPt/Pt +
    // R dP/P), so cp(Ts) dTs = Ts (...).
    out.dw_dTt = (cp_t - Ts * cp_t / Tt) / out.w;
    out.dw_dPt = Ts * R / Pt / out.w;
    out.dw_dP = -Ts * R / P / out.w;
    // Composition (#1146), molar: the isentrope sum X_j (s0_j(Ts) - s0_j(Tt))
    // = R_u ln(P / Pt) moves Ts by dTs/dX_j = -(s0_j(Ts) - s0_j(Tt)) Ts / c(Ts);
    // w^2 / 2 = (H(Tt) - H(Ts)) / MW with H = sum X_j h_j.
    {
      const std::size_t n = X.size();
      const double MW = mwmix(X);
      const double MWkg = MW / 1000.0;
      const double c_s = cp(Ts, X);
      const double half_w2 = 0.5 * out.w * out.w;
      out.dw_dX.assign(n, 0.0);
      for (std::size_t j = 0; j < n; ++j) {
        const double dTs = -(s_species(j, Ts) - s_species(j, Tt)) * Ts / c_s;
        const double dq = (h_species(j, Tt) - h_species(j, Ts) - c_s * dTs) / MWkg -
                          half_w2 * species_molar_mass(j) / MW;
        out.dw_dX[j] = dq / out.w;
      }
    }
    return out;
  }
  // Sonic: h(Tt) - h(T*) = a(T*)^2 / 2 fixes T*(Tt); P* = Pt exp(-(s0(Tt) -
  // s0(T*))/R) from the isentrope; w = u* + (P* - P) / (rho* u*).
  out.choked = true;
  const double u_star = speed_of_sound(T_star, X);
  const double rho_star = density(T_star, P_star, X);
  out.w = u_star + (P_star - P) / (rho_star * u_star);
  // d(a^2)/dT = R (gamma + T dgamma/dT), gamma = c/(c - R_mol) on molar cp c.
  const double c = cp(T_star, X);
  const double gamma = c / (c - thermo::R_GAS);
  const double dgamma_dT = -thermo::R_GAS * dcp_dT(T_star, X) / ((c - thermo::R_GAS) * (c - thermo::R_GAS));
  const double da2_dT = R * (gamma + T_star * dgamma_dT);
  const double cp_s = cp_mass(T_star, X);
  const double dTs_dTt = cp_t / (cp_s + 0.5 * da2_dT);
  const double du_dTt = da2_dT / (2.0 * u_star) * dTs_dTt;
  // ln P* = ln Pt + (s0(T*) - s0(Tt)) / R.
  const double dlnPs_dTt = (cp_s / T_star * dTs_dTt - cp_t / Tt) / R;
  // w = u* + (P* - P) K, K = R T* / (P* u*) = 1 / (rho* u*).
  const double K = R * T_star / (P_star * u_star);
  const double dPs_dTt = P_star * dlnPs_dTt;
  const double dK_dTt = K * (dTs_dTt / T_star - dlnPs_dTt - du_dTt / u_star);
  out.dw_dP = -K;
  out.dw_dPt = K * P / Pt;  // P* ~ Pt at fixed Tt: d((P* - P) K)/dPt = K P / Pt
  out.dw_dTt = du_dTt + dPs_dTt * K + (P_star - P) * dK_dTt;
  // Composition (#1146), each step at fixed (Pt, Tt, P): T* from
  // E = (H(Tt) - H(T*)) / MW - a^2(T*) / 2 = 0, a^2 = gamma R T,
  // gamma = c / (c - R_u), R = R_u / MW; then ln P*, u*, K as above.
  {
    const std::size_t n = X.size();
    const double MW = mwmix(X);
    const double MWkg = MW / 1000.0;
    const double dH = h(Tt, X) - h(T_star, X);  // [J/mol]
    const double dE_dTs = cp_s + 0.5 * da2_dT;   // -dE/dT*
    out.dw_dX.assign(n, 0.0);
    for (std::size_t j = 0; j < n; ++j) {
      const double Wj = species_molar_mass(j);
      const double cj = cp_species(j, T_star);
      const double dgamma = -thermo::R_GAS * cj / ((c - thermo::R_GAS) * (c - thermo::R_GAS));
      const double da2 = T_star * (dgamma * R - gamma * R * Wj / MW);
      const double dE = (h_species(j, Tt) - h_species(j, T_star)) / MWkg -
                        dH / MWkg * Wj / MW - 0.5 * da2;
      const double dTs = dE / dE_dTs;
      const double dlnPs =
          (s_species(j, T_star) - s_species(j, Tt) + c / T_star * dTs) / thermo::R_GAS;
      const double du = (da2 + da2_dT * dTs) / (2.0 * u_star);
      const double dlnK = -Wj / MW + dTs / T_star - dlnPs - du / u_star;
      out.dw_dX[j] = du + P_star * dlnPs * K + (P_star - P) * K * dlnK;
    }
  }
  return out;
}
}  // namespace

JetImpulse jet_impulse(double m, double Pt, double Tt, double P,
                       const std::vector<double>& X) {
  // jet_w's "no jet" branch is for finite states; NaN used to answer J = 0.
  if (!validation::is_finite(m) || !validation::is_finite(Pt) || !validation::is_finite(Tt) ||
      !validation::is_finite(P)) {
    throw std::invalid_argument("jet_impulse: m, Pt, Tt and P must be finite");
  }
  const JetW base = jet_w(Pt, Tt, P, X);
  JetImpulse out;
  out.J = m * base.w;
  out.dJ_dm = base.w;
  out.choked = base.choked;
  out.dJ_dPt = m * base.dw_dPt;
  out.dJ_dTt = m * base.dw_dTt;
  out.dJ_dP = m * base.dw_dP;
  if (base.dw_dX.empty()) {
    out.dJ_dY.assign(X.size(), 0.0);
  } else {
    out.dJ_dY = mole_gradient_to_mass(X, base.dw_dX);
    for (double& d : out.dJ_dY) {
      d *= m;
    }
  }
  return out;
}

CrossflowRatio crossflow_velocity_ratio(double m_a, double m_b, double P,
                                        double T, const std::vector<double>& X,
                                        double P_down, double area) {
  if (!(area > 0.0) || !(P > 0.0) || !(T > 0.0)) {
    throw std::invalid_argument(
        "crossflow_velocity_ratio: area, P and T must be positive");
  }
  auto [rho, drho_dT, drho_dP] = solver::density_and_jacobians(T, P, X);
  const double m_mean = 0.5 * (m_a + m_b);
  const double sgn = m_mean >= 0.0 ? 1.0 : -1.0;
  const double U1 = std::abs(m_mean) / (rho * area);
  // Unit-flow jet impulse: J = w, the isentropic velocity from (P, T) to P_down.
  const JetImpulse jet = jet_impulse(1.0, P, T, P_down, X);
  const double Vi = std::sqrt(jet.J * jet.J + CROSSFLOW_VI_FLOOR * CROSSFLOW_VI_FLOOR);
  const double dVi_dw = Vi > 0.0 ? jet.J / Vi : 0.0;

  CrossflowRatio out;
  out.U1 = U1;
  out.Vi = Vi;
  out.U1_over_Vi = U1 / Vi;
  const double dU1_dm = 0.5 * sgn / (rho * area);
  out.d_dm_a = dU1_dm / Vi;
  out.d_dm_b = dU1_dm / Vi;
  const double dU1_drho = -U1 / rho;
  const double r_over_Vi = out.U1_over_Vi / Vi;
  out.d_dP = dU1_drho * drho_dP / Vi - r_over_Vi * dVi_dw * jet.dJ_dPt;
  out.d_dT = dU1_drho * drho_dT / Vi - r_over_Vi * dVi_dw * jet.dJ_dTt;
  out.d_dP_down = -r_over_Vi * dVi_dw * jet.dJ_dP;
  // The gas: U1 ~ 1 / rho, and the jet's own isentrope.
  out.d_dY = inverse_density_drop_dY(U1, X);
  for (std::size_t k = 0; k < out.d_dY.size(); ++k) {
    out.d_dY[k] = out.d_dY[k] / Vi - r_over_Vi * dVi_dw * jet.dJ_dY[k];
  }
  return out;
}

}  // namespace combaero
