#include "../include/fanno_mach.h"

#include "../include/composition.h"
#include "../include/dual_number.h"
#include "../include/friction.h"
#include "../include/inner_solve.h"
#include "../include/input_validation.h"
#include "../include/math_constants.h"
#include "../include/solver_interface.h"
#include "../include/stagnation.h"
#include "../include/thermo.h"
#include "../include/transport.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

namespace combaero {

namespace {

double sound_speed_sq(double T, const std::vector<double>& X) {
  return isentropic_expansion_coefficient(T, X) * specific_gas_constant(X) * T;
}

// d(a^2)/dT analytically: a^2 = gamma R T, gamma = cp/cv with cv = cp - R_u
// (molar), so dgamma/dT = -R_u cp' / cv^2. Exact, so the length integrand
// carries no finite-difference noise and the quadrature can meet its
// tolerance.
double sound_speed_sq_dT(double T, const std::vector<double>& X) {
  const double cp_mol = cp(T, X);
  const double cv_mol = cp_mol - thermo::R_GAS;
  const double gamma = cp_mol / cv_mol;
  const double dgamma = -thermo::R_GAS * dcp_dT(T, X) / (cv_mol * cv_mol);
  return specific_gas_constant(X) * (gamma + T * dgamma);
}

// d^2(a^2)/dT^2 analytically, for the Rayleigh RK4 discrete tangent (#1276).
double sound_speed_sq_d2T(double T, const std::vector<double>& X) {
  const double cp_mol = cp(T, X);
  const double cv_mol = cp_mol - thermo::R_GAS;
  const double dcp = dcp_dT(T, X);
  const double d2cp = d2cp_dT2(T, X);
  const double inv_cv2 = 1.0 / (cv_mol * cv_mol);
  const double dgamma = -thermo::R_GAS * dcp * inv_cv2;
  const double d2gamma = -thermo::R_GAS * (d2cp * cv_mol - 2.0 * dcp * dcp) * (inv_cv2 / cv_mol);
  return specific_gas_constant(X) * (2.0 * dgamma + T * d2gamma);
}

// The mixture's constants, read once where several properties are.
struct GasConstants {
  double mw;  // molar mass [kg/mol]
  double R;   // specific gas constant [J/(kg K)]
};

GasConstants gas_constants(const std::vector<double>& X) {
  return {mwmix(X) / 1000.0, specific_gas_constant(X)};
}

// a^2 and d(a^2)/dT from the molar cp and its slope at T: sound_speed_sq and
// sound_speed_sq_dT to the bit, without reading cp again.
double sound_speed_sq(double T, double cp_mol, const GasConstants& g) {
  return cp_mol / (cp_mol - thermo::R_GAS) * g.R * T;
}

double sound_speed_sq_dT(double T, double cp_mol, double dcp_mol, const GasConstants& g) {
  const double cv_mol = cp_mol - thermo::R_GAS;
  const double gamma = cp_mol / cv_mol;
  const double dgamma = -thermo::R_GAS * dcp_mol / (cv_mol * cv_mol);
  return g.R * (gamma + T * dgamma);
}

// Static temperature at Mach M from the stagnation temperature:
// h(T) + M^2 a(T)^2 / 2 = h(Tt). F(T) rises with T, F(Tt) >= 0, so a
// safeguarded Newton on a bracket [T_lo, Tt] with F(T_lo) < 0 cannot leave
// the physical branch. h0 = h(Tt) [J/kg].
double static_T(double Tt, double M, const std::vector<double>& X, double T_guess,
                const GasConstants& g, double h0) {
  if (M <= 0.0) {
    return Tt;
  }
  auto F_at = [&](double T, const CpSlopeEnthalpy& m) {
    const double a2 = sound_speed_sq(T, m.cp, g);
    return m.h / g.mw + 0.5 * M * M * a2 - h0;
  };
  auto F = [&](double T) { return F_at(T, cp_dcp_h(T, X)); };
  // The bracket must hold the root: F(lo) < 0 <= F(hi). The usual floor,
  // max(20 K, 0.05 Tt), does not wherever the static T lies below it: a
  // stagnation T of 20 K or less (the floor at or above Tt), Tt up to ~24 K
  // near M 1, or M > 1 at any Tt (M 3 at 50 K). There the safeguarded Newton
  // returned the floor itself as the root, with no flag (#1305: a duct cooled
  // 450 -> 9.7 K gave a static T above Tt and a warm-started solve a
  // non-root). The ideal gas holds to 0 K (#626) and F(0+) = h(0) - h(Tt) < 0,
  // so lowering the floor always finds the sign change; where the usual floor
  // already holds it, nothing changes.
  constexpr double kFloorT = 20.0;       // [K]
  constexpr double kFloorFraction = 0.05;  // of Tt; also the lowering factor
  constexpr int kMaxLower = 20;          // 0.05^20 Tt ~ 1e-26 Tt
  constexpr int kMaxIter = 100;
  const double floor_T = std::max(kFloorT, kFloorFraction * Tt);
  // Ideal-gas guess at constant gamma (or the caller's, from a neighbouring
  // station), then Newton with the bracket. The root does not depend on the
  // start, to the 1e-14 the loop converges to.
  auto start = [&](double lo, double hi) {
    if (T_guess > lo && T_guess < hi) {
      return T_guess;
    }
    const double gamma = isentropic_expansion_coefficient(Tt, X);
    return Tt / (1.0 + 0.5 * (gamma - 1.0) * M * M);
  };
  // F(floor) is read only once an iterate needs it (a duct solve makes ~10^4 of
  // these, and it costs an evaluation each): an iterate above the floor with F <=
  // 0 proves the floor, since F rises. Where the floor does not hold the root,
  // the floor is lowered first and Newton starts over.
  double lo = floor_T;
  double hi = Tt;
  bool floor_holds = false;
  auto check_floor = [&] {
    for (int k = 0; !(F(lo) < 0.0); ++k) {
      if (k == kMaxLower) {
        inner_solve::throw_no_convergence("fanno static_T bracket", kMaxLower,
                                          "h residual [J/kg]", F(lo));
      }
      hi = std::min(hi, lo);
      lo *= kFloorFraction;
    }
    floor_holds = true;
  };
  double T = start(lo, hi);
  if (!(T > lo)) {
    check_floor();
    T = start(lo, hi);
  }
  for (int it = 0; it < kMaxIter; ++it) {
    const CpSlopeEnthalpy m = cp_dcp_h(T, X);
    const double f = F_at(T, m);
    if (f > 0.0) {
      hi = T;
    } else {
      floor_holds = floor_holds || f <= 0.0;
      lo = T;
    }
    const double fp =
        m.cp / g.mw + 0.5 * M * M * sound_speed_sq_dT(T, m.cp, m.dcp, g);
    // Without a positive slope (or with a NaN) no step: bisected below.
    double T_new = (fp > 0.0) ? T - f / fp : std::numeric_limits<double>::quiet_NaN();
    // A converged step is taken before the bracket test: at the root itself f
    // is 0 or rounds to either sign, the bracket's end has just moved onto T,
    // and the step (to T or a rounding past it) fails T_new > lo or < hi. It
    // was then bisected from the far end down to the tolerance, 30-50
    // iterations instead of none: 70 % of the iterations on #1379's C3X sample.
    if (std::abs(T_new - T) <= 1e-14 * T) {
      return T_new;
    }
    if (!(T_new > lo && T_new < hi)) {
      if (!floor_holds) {
        lo = floor_T;
        check_floor();
        if (lo < floor_T) {
          T = start(lo, hi);
          it = -1;
          continue;
        }
      }
      T_new = 0.5 * (lo + hi);
    }
    if (std::abs(T_new - T) <= 1e-14 * T) {
      return T_new;
    }
    T = T_new;
  }
  // A cap exit is a root only if the bracket has closed onto it (#868).
  if (inner_solve::cap_exit_is_root(hi - lo, T)) {
    return T;
  }
  inner_solve::throw_no_convergence("fanno static_T", kMaxIter, "h residual [J/kg]", F(T));
}

double static_T(double Tt, double M, const std::vector<double>& X, double T_guess = -1.0) {
  const GasConstants g = gas_constants(X);
  return static_T(Tt, M, X, T_guess, g, h(Tt, X) / g.mw);
}

double friction(double Re, double e_D, const std::string& model, double f_mult) {
  if (model == "fixed") {
    return f_mult;
  }
  return std::get<0>(solver::friction_and_jacobian(model, Re, e_D).result) * f_mult;
}

// Composite 12-point Gauss-Legendre on kFannoPanels geometric panels. A FIXED
// rule, not an adaptive one: the length is then a smooth function of G and the
// Mach limits, so differences of it (the network Jacobians) carry no noise from
// a refinement pattern that switches as the arguments move. Measured against a
// 64-panel reference over inlet Mach 0.01-0.99: <= 2e-10 at constant f; with a
// Re-dependent f the floor is ~1e-8, set by kinks in mu(T), not by the rule.
constexpr int kFannoPanels = 4;
constexpr std::array<double, 6> kGlX = {0.12523340851146894, 0.3678314989981802,
                                        0.5873179542866175,  0.7699026741943047,
                                        0.9041172563704748,  0.9815606342467192};
constexpr std::array<double, 6> kGlW = {0.24914704581340297, 0.2334925365383549,
                                        0.2031674267230659,  0.16007832854334636,
                                        0.10693932599531876, 0.04717533638651128};

template <typename Fn>
double composite_gl(const Fn& f, double a, double b) {
  // Geometric panel edges: the interval in s = 1/M^2 spans orders of magnitude
  // at low Mach.
  const double ratio = std::pow(b / a, 1.0 / kFannoPanels);
  double total = 0.0;
  double lo = a;
  for (int k = 0; k < kFannoPanels; ++k) {
    const double hi = (k == kFannoPanels - 1) ? b : lo * ratio;
    const double c = 0.5 * (lo + hi);
    const double h = 0.5 * (hi - lo);
    double acc = 0.0;
    for (std::size_t j = 0; j < kGlX.size(); ++j) {
      acc += kGlW[j] * (f(c - h * kGlX[j]) + f(c + h * kGlX[j]));
    }
    total += acc * h;
    lo = hi;
  }
  return total;
}

// Brent's method for a sign change of fn on [a, b]. Without one there is no
// root to converge to and it throws: the bracket searches before each call
// stop at a budget (60 e-folds of flux, for example), and an interval they
// leave unbracketed used to return a point of it as the root (#868).
// secant_end: return the secant root of the final sign-change bracket [b, c]
// instead of b, its end with the smaller |f|. Either end can be the one left
// at the tolerance, so a root stopped at rel_tol carries up to rel_tol |b| of
// noise from one input to the next; the secant's error is second order in
// the bracket's width (#1375). The secant root is a point fn never saw, so a
// caller that needs fn's state there pays one more evaluation.
template <typename Fn>
double brent(const Fn& fn, double a, double b, double fa, double fb, double rel_tol,
             bool secant_end = false) {
  if (fa != 0.0 && fb != 0.0 && (fa > 0.0) == (fb > 0.0)) {
    char buf[160];
    std::snprintf(buf, sizeof buf,
                  "fanno (Mach) brent: no sign change on [%.6e, %.6e] (f = %.6e, %.6e)", a, b,
                  fa, fb);
    throw std::runtime_error(buf);
  }
  double c = a, fc = fa, d = b - a, e = d;
  for (int it = 0; it < 200; ++it) {
    if ((fb > 0.0) == (fc > 0.0)) {
      c = a;
      fc = fa;
      d = e = b - a;
    }
    if (std::abs(fc) < std::abs(fb)) {
      a = b;
      b = c;
      c = a;
      fa = fb;
      fb = fc;
      fc = fa;
    }
    const double tol = 2.0 * 1e-16 * std::abs(b) + 0.5 * rel_tol * std::abs(b);
    const double m = 0.5 * (c - b);
    if (std::abs(m) <= tol || fb == 0.0) {
      if (secant_end && fb != 0.0 && fc != fb && (fc > 0.0) != (fb > 0.0)) {
        return b - fb * (c - b) / (fc - fb);
      }
      return b;
    }
    if (std::abs(e) >= tol && std::abs(fa) > std::abs(fb)) {
      double p, q, r;
      const double s = fb / fa;
      if (a == c) {
        p = 2.0 * m * s;
        q = 1.0 - s;
      } else {
        q = fa / fc;
        r = fb / fc;
        p = s * (2.0 * m * q * (q - r) - (b - a) * (r - 1.0));
        q = (q - 1.0) * (r - 1.0) * (s - 1.0);
      }
      if (p > 0.0) {
        q = -q;
      } else {
        p = -p;
      }
      if (2.0 * p < std::min(3.0 * m * q - std::abs(tol * q), std::abs(e * q))) {
        e = d;
        d = p / q;
      } else {
        d = m;
        e = m;
      }
    } else {
      d = m;
      e = m;
    }
    a = b;
    fa = fb;
    b += (std::abs(d) > tol) ? d : (m > 0.0 ? tol : -tol);
    fb = fn(b);
  }
  return b;
}

// Isentropic static pressure at T from the stagnation state: for an ideal gas
// at fixed composition s(T, P) = s(T, Pref) - R ln(P / Pref), so equal entropy
// gives P in closed form.
double isentropic_P(double Pt, double Tt, double T, const std::vector<double>& X) {
  const double R = specific_gas_constant(X);
  return Pt * std::exp((s_mass(T, X, 101325.0) - s_mass(Tt, X, 101325.0)) / R);
}

double isentropic_flux(double Pt, double Tt, double M, const std::vector<double>& X) {
  if (M <= 0.0) {
    return 0.0;
  }
  const double T = static_T(Tt, M, X);
  const double P = isentropic_P(Pt, Tt, T, X);
  return density(T, P, X) * M * std::sqrt(sound_speed_sq(T, X));
}

// d flux/dM and d flux/dTt (Pt, X fixed), exact. With s = s(T) - R ln P:
//   energy      dT  = (cp(Tt) dTt - M a^2 dM) / (cp(T) + M^2/2 da^2/dT)
//   isentropic  d ln P = cp(T)/(R T) dT - cp(Tt)/(R Tt) dTt
//   d ln rho = d ln P - dT/T,  d ln u = dM/M + (da^2/dT)/(2 a^2) dT.
// Differenced instead, these carried ~3e-8 rounding (flux good to ~3e-15,
// step 1e-7), which the low-drive cancellation in raw_flow amplifies ~1e5.
struct FluxSlopes {
  double dM = 0.0;
  double dTt = 0.0;
};

FluxSlopes isentropic_flux_slopes(double Pt, double Tt, double M, const std::vector<double>& X) {
  const double T = static_T(Tt, M, X);
  const double R = specific_gas_constant(X);
  const double a2 = sound_speed_sq(T, X);
  const double da2 = sound_speed_sq_dT(T, X);
  const double cpT = cp_mass(T, X);
  const double cpTt = cp_mass(Tt, X);
  const double den = cpT + 0.5 * M * M * da2;
  const double flux = isentropic_flux(Pt, Tt, M, X);
  const double dT_dM = -M * a2 / den;
  const double dT_dTt = cpTt / den;
  // d ln flux = (cp/R - 1)/T dT + dM/M + da2/(2 a2) dT - cp(Tt)/(R Tt) dTt
  const double per_dT = (cpT / R - 1.0) / T + 0.5 * da2 / a2;
  FluxSlopes s;
  s.dM = flux * (per_dT * dT_dM + 1.0 / M);
  s.dTt = flux * (per_dT * dT_dTt - cpTt / (R * Tt));
  return s;
}

void check_duct(double L, double D) {
  if (!validation::is_finite_positive(L) || !validation::is_finite_positive(D)) {
    throw std::invalid_argument("fanno (Mach): L and D must be positive and finite");
  }
}

// NaN or inf roughness or f_multiplier used to vanish inside the root
// finders and return a plausible flux (#769). Finite values keep their
// existing meaning (f_multiplier = 0 with "fixed" is frictionless).
void check_friction(double roughness, double f_multiplier) {
  if (!validation::is_finite(roughness) || !validation::is_finite(f_multiplier)) {
    throw std::invalid_argument("fanno (Mach): roughness and f_multiplier must be finite");
  }
}

}  // namespace

FannoMachState fanno_state_at_mach(double G, double Tt, double M,
                                   const std::vector<double>& X) {
  if (!(M > 0.0) || !(G > 0.0) || !(Tt > 0.0)) {
    throw std::invalid_argument("fanno_state_at_mach: G, Tt and M must be positive");
  }
  FannoMachState s;
  s.M = M;
  s.T = static_T(Tt, M, X);
  s.a = std::sqrt(sound_speed_sq(s.T, X));
  s.u = M * s.a;
  s.rho = G / s.u;
  s.P = s.rho * specific_gas_constant(X) * s.T;
  return s;
}

double fanno_dx_dmach(double G, double Tt, double M, const std::vector<double>& X,
                      double D, double roughness, const std::string& friction_model,
                      double f_multiplier) {
  if (!validation::is_finite(D)) {
    throw std::invalid_argument("fanno_dx_dmach: D must be finite");
  }
  check_friction(roughness, f_multiplier);
  const FannoMachState s = fanno_state_at_mach(G, Tt, M, X);
  const double R = specific_gas_constant(X);
  const double a2 = s.a * s.a;
  const double da2_dT = sound_speed_sq_dT(s.T, X);
  // Energy h(T) + M^2 a^2 / 2 = h0, differentiated at fixed h0.
  const double dT_dM = -M * a2 / (cp_mass(s.T, X) + 0.5 * M * M * da2_dT);
  const double du_dM = s.a + M * da2_dT / (2.0 * s.a) * dT_dM;
  const double drho_dM = -G * du_dM / (s.u * s.u);
  const double dP_dM = R * (drho_dM * s.T + s.rho * dT_dM);
  const double Re = G * D / viscosity(s.T, s.P, X);
  const double f = friction(Re, roughness / D, friction_model, f_multiplier);
  return -(dP_dM + G * du_dM) * 2.0 * D / (f * G * s.u);
}

double fanno_length_between(double G, double Tt, double M1, double M2,
                            const std::vector<double>& X, double D, double roughness,
                            const std::string& friction_model, double f_multiplier) {
  if (!(M1 > 0.0) || !(M2 >= M1) || !(M2 <= 1.0)) {
    throw std::invalid_argument("fanno_length_between: need 0 < M1 <= M2 <= 1");
  }
  if (!validation::is_finite(D)) {
    throw std::invalid_argument("fanno_length_between: D must be finite");
  }
  check_friction(roughness, f_multiplier);
  if (M2 == M1) {
    return 0.0;
  }
  // In s = 1/M^2, dx/ds = (M^3 / 2) dx/dM up to sign: bounded at low Mach,
  // where dx/dM itself grows as 1/M^3.
  auto integrand = [&](double s) {
    const double M = 1.0 / std::sqrt(s);
    return 0.5 * M * M * M *
           fanno_dx_dmach(G, Tt, M, X, D, roughness, friction_model, f_multiplier);
  };
  return composite_gl(integrand, 1.0 / (M2 * M2), 1.0 / (M1 * M1));
}

double fanno_sonic_mass_flux(double Pt, double Tt, const std::vector<double>& X) {
  return isentropic_flux(Pt, Tt, 1.0, X);
}

double fanno_inlet_mach(double Pt, double Tt, double G, const std::vector<double>& X) {
  if (G <= 0.0) {
    return 0.0;
  }
  const double G_max = fanno_sonic_mass_flux(Pt, Tt, X);
  if (G >= G_max) {
    return 1.0;
  }
  // Newton on the isentropic flux, which rises monotonically to G_max at
  // M = 1, kept inside the bracket [lo, hi] (bisection when a step leaves it).
  // Starts from the low-Mach limit G ~ G_max M (rho and a near stagnation).
  auto fn = [&](double M) { return isentropic_flux(Pt, Tt, M, X) - G; };
  double lo = 0.0, hi = 1.0;
  double M = std::min(G / G_max, 0.9);
  constexpr int kMaxIter = 60;
  for (int it = 0; it < kMaxIter; ++it) {
    const double f = fn(M);
    if (f > 0.0) {
      hi = M;
    } else {
      lo = M;
    }
    // The exact d flux/dM (#868 R8). The finite-difference stencil it
    // replaces carried ~1e-8 relative rounding, and below M = h it crossed
    // M = 0, read half the slope, and Newton 2-cycled.
    const double fp = isentropic_flux_slopes(Pt, Tt, M, X).dM;
    double M_new = (fp > 0.0) ? M - f / fp : 0.5 * (lo + hi);
    // A converged step is taken before the bracket test, as in static_T: at
    // the root the bracket's end has just moved onto M and the step fails it.
    if (std::abs(M_new - M) <= 1e-15 * M + 1e-300) {
      return M_new;
    }
    if (!(M_new > lo && M_new < hi)) {
      M_new = 0.5 * (lo + hi);
    }
    if (std::abs(M_new - M) <= 1e-15 * M + 1e-300) {
      return M_new;
    }
    M = M_new;
  }
  // A cap exit is a root only if the bracket has closed onto it (#868).
  if (inner_solve::cap_exit_is_root(hi - lo, M)) {
    return M;
  }
  inner_solve::throw_no_convergence("fanno_inlet_mach", kMaxIter, "relative flux residual",
                                    fn(M) / G);
}

FannoDuctResult fanno_duct(double Pt, double Tt, double G, const std::vector<double>& X,
                           double L, double D, double roughness,
                           const std::string& friction_model, double f_multiplier) {
  check_duct(L, D);
  check_friction(roughness, f_multiplier);
  if (!(G > 0.0)) {
    throw std::invalid_argument("fanno_duct: G must be positive");
  }
  FannoDuctResult out;
  out.G = G;
  const double M_in = fanno_inlet_mach(Pt, Tt, G, X);
  out.inlet = fanno_state_at_mach(G, Tt, M_in, X);
  if (M_in >= 1.0) {
    out.choked = true;
    out.L_star = 0.0;
    out.exit = out.inlet;
    out.Pt_exit = Pt_from_static(out.exit.P, out.exit.T, 1.0, X);
    return out;
  }
  out.L_star = fanno_length_between(G, Tt, M_in, 1.0, X, D, roughness, friction_model,
                                    f_multiplier);
  double M_exit = 1.0;
  if (out.L_star <= L) {
    out.choked = out.L_star < L;
  } else {
    // Exit Mach: the length from M_in reaches L. Newton on the cumulative
    // length, whose slope is dx/dM exactly, inside a bracket.
    auto length_to = [&](double Me) {
      return fanno_length_between(G, Tt, M_in, Me, X, D, roughness, friction_model,
                                  f_multiplier) -
             L;
    };
    M_exit = brent(length_to, M_in, 1.0, -L, out.L_star - L, kFannoMachRelTol);
  }
  out.exit = fanno_state_at_mach(G, Tt, M_exit, X);
  out.Pt_exit = Pt_from_static(out.exit.P, out.exit.T, M_exit, X, 1e-13, 100);
  return out;
}

namespace {

// Physics-derived choked mass-flux scale for bracketing fanno_choked_mass_flux
// and Rayleigh choked_flux (#1337).
//
// In the high-friction (low-inlet-Mach) limit, momentum balance
//   P dP ~ -(f / 2D) G^2 R T dx
// integrated from P(0) = Pt0 to sonic exit P* << Pt0 gives:
//   - Constant / turbulent f: G_turb = Pt0 / sqrt(R T_hi (f_hi L / D + 1)),
//     which also tracks frictionless thermal choking (f = 0 -> Pt0 / sqrt(R T_hi)).
//   - Laminar f = f_mult * (f Re)_0 * mu / (G D):
//     G_lam = Pt0^2 D^2 / (f_mult * (f Re)_0 * mu(T_hi) * R * T_hi * L).
// Taking min(G_turb, G_lam) tracks both turbulent and long-laminar ducts over
// all (L, D, Pt0, Tt) without an arbitrary e-fold cap.
double choked_flux_scale(double Pt0, double Tt0, double Tt_exit, const std::vector<double>& X,
                         double L, double D, double rough, const std::string& model, double fmult,
                         double G_max) {
  const double R = specific_gas_constant(X);
  const double T_hi = std::max(Tt0, Tt_exit);
  double f_hi = 0.0;
  double mu_hi = 0.0;
  if (model == "fixed") {
    f_hi = std::max(fmult, 0.0);
  } else if (fmult > 0.0) {
    mu_hi = viscosity(T_hi, Pt0, X);
    f_hi = friction(G_max * D / mu_hi, rough / D, model, fmult);
  }
  double G_est = Pt0 / std::sqrt(R * T_hi * (f_hi * L / D + 1.0));
  if (model != "fixed" && fmult > 0.0) {
    const double G_lam =
        (Pt0 * Pt0 * D * D) / (fmult * laminar_friction::f_re * mu_hi * R * T_hi * L);
    G_est = std::min(G_est, G_lam);
  }
  return G_est;
}

}  // namespace

double fanno_choked_mass_flux(double Pt, double Tt, const std::vector<double>& X,
                              double L, double D, double roughness,
                              const std::string& friction_model, double f_multiplier) {
  check_duct(L, D);
  check_friction(roughness, f_multiplier);
  const double G_max = fanno_sonic_mass_flux(Pt, Tt, X);
  // L*(G) falls monotonically from infinity (G -> 0) to 0 (G -> G_max).
  auto excess = [&](double logG) {
    const double G = std::exp(logG);
    const double M_in = fanno_inlet_mach(Pt, Tt, G, X);
    if (M_in >= 1.0) {
      return -L;
    }
    return fanno_length_between(G, Tt, M_in, 1.0, X, D, roughness, friction_model,
                                f_multiplier) -
           L;
  };
  double hi = std::log(G_max * (1.0 - 1e-12));
  double f_hi = excess(hi);
  if (f_hi >= 0.0) {
    return G_max;
  }
  // Lowest log(G) at which 1 / M_in^2 ~ (G_max / G)^2 stays finite in double.
  const double log_G_min = std::log(G_max) + 0.5 * std::log(std::numeric_limits<double>::min());
  const double G_est =
      choked_flux_scale(Pt, Tt, Tt, X, L, D, roughness, friction_model, f_multiplier, G_max);
  double lo = std::clamp(std::log(G_est) - 1.0, log_G_min, hi - 1.0);
  double f_lo = excess(lo);
  double step = 2.0;
  while (f_lo <= 0.0 && lo > log_G_min) {
    hi = lo;
    f_hi = f_lo;
    lo = std::max(lo - step, log_G_min);
    f_lo = excess(lo);
    step *= 2.0;
  }
  return std::exp(brent(excess, lo, hi, f_lo, f_hi, 1e-14));
}

namespace {

// Exit pressure per unit mass flux: at fixed (M, Tt) the station state's P is
// G R T / (M a), linear in G, and so is its stagnation pressure (P times the
// isentropic ratio, which depends on T and M only). So for a target pressure
// the flux at any exit Mach is explicit: G = P_target / exit_per_flux(M).
double exit_per_flux(double Me, double Tt, const std::vector<double>& X, bool exit_total) {
  const FannoMachState s = fanno_state_at_mach(1.0, Tt, Me, X);
  if (!exit_total) {
    return s.P;
  }
  const double R = specific_gas_constant(X);
  return s.P * std::exp((s_mass(Tt, X, 101325.0) - s_mass(s.T, X, 101325.0)) / R);
}

// d exit_per_flux/dM and d/dTt, exact (same energy relation as
// isentropic_flux_slopes): ln phi = ln(R T) - ln M - ln(a^2)/2, times the
// isentropic ratio exp((s(Tt) - s(T))/R) for the exit stagnation pressure.
// Differenced, these left ~1e-10 noise, which the low-drive cancellation in
// raw_flow amplified into the drive-floor exponent sigma -- 1e-5 noise in G
// below the floor.
struct PhiSlopes {
  double dM = 0.0;
  double dTt = 0.0;
};

PhiSlopes exit_per_flux_slopes(double Me, double Tt, const std::vector<double>& X,
                               bool exit_total) {
  const double phi = exit_per_flux(Me, Tt, X, exit_total);
  const double T = static_T(Tt, Me, X);
  const double R = specific_gas_constant(X);
  const double a2 = sound_speed_sq(T, X);
  const double da2 = sound_speed_sq_dT(T, X);
  const double cpT = cp_mass(T, X);
  const double cpTt = cp_mass(Tt, X);
  const double den = cpT + 0.5 * Me * Me * da2;
  const double dT_dM = -Me * a2 / den;
  const double dT_dTt = cpTt / den;
  double per_dT = 1.0 / T - 0.5 * da2 / a2;
  double per_dTt = 0.0;
  if (exit_total) {
    per_dT -= cpT / (R * T);
    per_dTt = cpTt / (R * Tt);
  }
  PhiSlopes s;
  s.dM = phi * (per_dT * dT_dM - 1.0 / Me);
  s.dTt = phi * (per_dT * dT_dTt + per_dTt);
  return s;
}

// ---------------------------------------------------------------------------
// Exact tangents of the Fanno pieces at fixed Mach limits (#1311, #1310).
//
// raw_flow's implicit derivatives combine the pieces below (the exit pressure
// per unit flux, the isentropic inlet flux, the length between two Mach
// numbers) in sums that cancel to drive / P at low drive (5e-6 at 1 Pa on
// 2 bar), twice for a composition direction. Differenced, each piece carried
// ~1e-8 relative error, which the cancellation amplified to 1-3 % in dG/dY
// near the 1 Pa floor (#1311), whatever the step: a larger one trades
// round-off for truncation. Forward mode carries round-off only.
//
// Slots: a DualN<N> whose slot i is a state seed (G, Tt0) has comp[i] = 0; a
// composition slot has comp[i] = 1 and takes the X partials along dX. A
// direction v in the mass fractions moves the mole fractions by
//   dX_i = MW (v_i / W_i - X_i sum_k v_k / W_k),
// the step mass_to_mole(Y + t v) takes (it keeps sum X = 1). The mixture's
// molar cp, h, dcp/dT, d2cp/dT2 and MW are linear in X, so each one's
// derivative along dX is the same sum with dX in place of X. For an absent
// species it is the one-sided derivative as the species enters, the limit
// d_ddir's one-sided stencils approximated.
// ---------------------------------------------------------------------------

template <int N>
using DualT = solver::DualN<N>;

template <int N>
struct MixTangent {
  const std::vector<double>* X = nullptr;
  std::vector<double> dX;   // along the composition slot's direction (empty: none)
  double mw = 0.0;          // [g/mol]
  double mw_v = 0.0;        // d MW along dX
  std::array<double, N> comp{};

  bool has_comp() const { return !dX.empty(); }
};

template <int N>
MixTangent<N> mix_tangent(const std::vector<double>& X, const std::vector<double>* v, int slot) {
  MixTangent<N> m;
  m.X = &X;
  m.mw = mwmix(X);
  if (v == nullptr) {
    return m;
  }
  if (v->size() != X.size()) {
    throw std::invalid_argument("fanno_channel_flow: a dY direction has the wrong length");
  }
  double s = 0.0;
  for (std::size_t k = 0; k < X.size(); ++k) {
    s += (*v)[k] / species_molar_mass(k);
  }
  m.dX.assign(X.size(), 0.0);
  for (std::size_t k = 0; k < X.size(); ++k) {
    m.dX[k] = m.mw * ((*v)[k] / species_molar_mass(k) - X[k] * s);
  }
  m.mw_v = mwmix(m.dX);
  m.comp[slot] = 1.0;
  return m;
}

// val with slope d_dT along T and d_dv along the composition slot.
template <int N>
DualT<N> lift_tx(double val, double d_dT, const DualT<N>& T, double d_dv, const MixTangent<N>& m) {
  DualT<N> r;
  r.v = val;
  for (int i = 0; i < N; ++i) {
    r.d[i] = d_dT * T.d[i] + d_dv * m.comp[i];
  }
  return r;
}

template <int N>
DualT<N> gas_constant_t(const MixTangent<N>& m) {
  const double R = specific_gas_constant(*m.X);
  return lift_tx(R, 0.0, DualT<N>::constant(0.0), m.has_comp() ? -R * m.mw_v / m.mw : 0.0, m);
}

// Molar cp [J/(mol K)] and its T-slope, each with its composition partial.
template <int N>
DualT<N> cp_molar_t(const DualT<N>& T, const MixTangent<N>& m) {
  return lift_tx(cp(T.v, *m.X), dcp_dT(T.v, *m.X), T, m.has_comp() ? cp(T.v, m.dX) : 0.0, m);
}

template <int N>
DualT<N> dcp_molar_dT_t(const DualT<N>& T, const MixTangent<N>& m) {
  return lift_tx(dcp_dT(T.v, *m.X), d2cp_dT2(T.v, *m.X), T,
                 m.has_comp() ? dcp_dT(T.v, m.dX) : 0.0, m);
}

// A mass-based property from its molar one: q / MW * 1000.
template <int N>
DualT<N> per_mass_t(const DualT<N>& q_molar, const MixTangent<N>& m) {
  DualT<N> r = q_molar * (1000.0 / m.mw);
  if (m.has_comp()) {
    for (int i = 0; i < N; ++i) {
      r.d[i] -= r.v * (m.mw_v / m.mw) * m.comp[i];
    }
  }
  return r;
}

template <int N>
DualT<N> h_mass_t(const DualT<N>& T, const MixTangent<N>& m) {
  const DualT<N> h_mol =
      lift_tx(h(T.v, *m.X), cp(T.v, *m.X), T, m.has_comp() ? h(T.v, m.dX) : 0.0, m);
  return per_mass_t(h_mol, m);
}

template <int N>
DualT<N> cp_mass_t(const DualT<N>& T, const MixTangent<N>& m) {
  return per_mass_t(cp_molar_t(T, m), m);
}

// a^2 = gamma R T and d(a^2)/dT = R (gamma + T dgamma/dT), gamma = cp/(cp - R_u).
template <int N>
DualT<N> sound_speed_sq_t(const DualT<N>& T, const MixTangent<N>& m) {
  const DualT<N> c = cp_molar_t(T, m);
  return c / (c - thermo::R_GAS) * gas_constant_t(m) * T;
}

template <int N>
DualT<N> sound_speed_sq_dT_t(const DualT<N>& T, const MixTangent<N>& m) {
  const DualT<N> c = cp_molar_t(T, m);
  const DualT<N> cv = c - thermo::R_GAS;
  const DualT<N> dgamma = -thermo::R_GAS * dcp_molar_dT_t(T, m) / (cv * cv);
  return gas_constant_t(m) * (c / cv + T * dgamma);
}

// (s(T1) - s(T2)) / R at fixed composition and pressure: the mixing terms
// cancel, so it is sum_k X_k (s_k(T1) - s_k(T2)) / R_u, linear in X.
template <int N>
DualT<N> entropy_rise_over_R_t(const DualT<N>& T1, const DualT<N>& T2, const MixTangent<N>& m) {
  const std::vector<double>& X = *m.X;
  const double val =
      (s_mass(T1.v, X, 101325.0) - s_mass(T2.v, X, 101325.0)) / specific_gas_constant(X);
  double dv = 0.0;
  if (m.has_comp()) {
    for (std::size_t k = 0; k < X.size(); ++k) {
      if (m.dX[k] != 0.0) {
        dv += m.dX[k] * (s_species(k, T1.v) - s_species(k, T2.v));
      }
    }
    dv /= thermo::R_GAS;
  }
  DualT<N> r;
  r.v = val;
  const double s1 = cp(T1.v, X) / (thermo::R_GAS * T1.v);
  const double s2 = cp(T2.v, X) / (thermo::R_GAS * T2.v);
  for (int i = 0; i < N; ++i) {
    r.d[i] = s1 * T1.d[i] - s2 * T2.d[i] + dv * m.comp[i];
  }
  return r;
}

// static_T with its tangent: h(T) + M^2 a^2(T) / 2 = h(Tt), differentiated
// implicitly. The value is static_T's own.
template <int N>
DualT<N> static_T_t(const DualT<N>& Tt, const DualT<N>& M, const MixTangent<N>& m) {
  const std::vector<double>& X = *m.X;
  const double T_v = static_T(Tt.v, M.v, X);
  const DualT<N> T0 = DualT<N>::constant(T_v);
  // F at the root with T held: its tangent is everything but the T term.
  const DualT<N> F = h_mass_t(T0, m) + 0.5 * M * M * sound_speed_sq_t(T0, m) - h_mass_t(Tt, m);
  const double F_T = cp_mass(T_v, X) + 0.5 * M.v * M.v * sound_speed_sq_dT(T_v, X);
  DualT<N> T;
  T.v = T_v;
  for (int i = 0; i < N; ++i) {
    T.d[i] = -F.d[i] / F_T;
  }
  return T;
}

template <int N>
DualT<N> exit_per_flux_t(const DualT<N>& Me, const DualT<N>& Tt, const MixTangent<N>& m,
                         bool exit_total) {
  const DualT<N> T = static_T_t(Tt, Me, m);
  const DualT<N> u = Me * solver::dsqrt(sound_speed_sq_t(T, m));
  const DualT<N> P = gas_constant_t(m) * T / u;
  if (!exit_total) {
    return P;
  }
  return P * solver::dexp(entropy_rise_over_R_t(Tt, T, m));
}

template <int N>
DualT<N> isentropic_flux_t(double Pt, const DualT<N>& Tt, const DualT<N>& M,
                           const MixTangent<N>& m) {
  const DualT<N> T = static_T_t(Tt, M, m);
  const DualT<N> P = Pt * solver::dexp(entropy_rise_over_R_t(T, Tt, m));
  return P / (gas_constant_t(m) * T) * M * solver::dsqrt(sound_speed_sq_t(T, m));
}

// fanno_dx_dmach at a fixed M, with tangents in G, Tt and composition.
template <int N>
DualT<N> fanno_dx_dmach_t(const DualT<N>& G, const DualT<N>& Tt, double M,
                          const MixTangent<N>& m, double D, double roughness,
                          const std::string& friction_model, double f_multiplier) {
  const DualT<N> Md = DualT<N>::constant(M);
  const DualT<N> R = gas_constant_t(m);
  const DualT<N> T = static_T_t(Tt, Md, m);
  const DualT<N> a2 = sound_speed_sq_t(T, m);
  const DualT<N> a = solver::dsqrt(a2);
  const DualT<N> u = M * a;
  const DualT<N> rho = G / u;
  const DualT<N> P = rho * R * T;
  const DualT<N> da2_dT = sound_speed_sq_dT_t(T, m);
  const DualT<N> dT_dM = -M * a2 / (cp_mass_t(T, m) + 0.5 * M * M * da2_dT);
  const DualT<N> du_dM = a + M * da2_dT / (2.0 * a) * dT_dM;
  const DualT<N> drho_dM = -G * du_dM / (u * u);
  const DualT<N> dP_dM = R * (drho_dM * T + rho * dT_dM);
  DualT<N> f = DualT<N>::constant(f_multiplier);
  if (friction_model != "fixed") {
    const TransportDerivatives tr = transport_and_dT(T.v, P.v, *m.X);
    double dmu_dv = 0.0;
    if (m.has_comp()) {
      const std::vector<double> g = viscosity_dX(T.v, P.v, *m.X);
      for (std::size_t k = 0; k < g.size(); ++k) {
        dmu_dv += g[k] * m.dX[k];
      }
    }
    const DualT<N> mu = lift_tx(tr.mu, tr.dmu_dT, T, dmu_dv, m);
    const DualT<N> Re = G * D / mu;
    const auto [f0, df_dRe] =
        solver::friction_and_jacobian(friction_model, Re.v, roughness / D).result;
    f.v = f0 * f_multiplier;
    for (int i = 0; i < N; ++i) {
      f.d[i] = df_dRe * f_multiplier * Re.d[i];
    }
  }
  return -(dP_dM + G * du_dM) * 2.0 * D / (f * G * u);
}

// fanno_length_between at fixed Mach limits: the same fixed rule applied to
// the integrand's tangent is the exact tangent of the rule's sum.
template <int N>
DualT<N> fanno_length_between_t(const DualT<N>& G, const DualT<N>& Tt, double M1, double M2,
                                const MixTangent<N>& m, double D, double roughness,
                                const std::string& friction_model, double f_multiplier) {
  // The value function's checks, so the tangent refuses what it refuses: a
  // frictionless duct whose inlet Mach passes the exit's by round-off threw
  // there and must not divide by f = 0 here (#1354 review).
  if (!(M1 > 0.0) || !(M2 >= M1) || !(M2 <= 1.0)) {
    throw std::invalid_argument("fanno_length_between: need 0 < M1 <= M2 <= 1");
  }
  if (!validation::is_finite(D)) {
    throw std::invalid_argument("fanno_length_between: D must be finite");
  }
  check_friction(roughness, f_multiplier);
  if (M2 == M1) {
    return DualT<N>::constant(0.0);
  }
  const double a = 1.0 / (M2 * M2);
  const double b = 1.0 / (M1 * M1);
  const double ratio = std::pow(b / a, 1.0 / kFannoPanels);
  DualT<N> total = DualT<N>::constant(0.0);
  double lo = a;
  for (int k = 0; k < kFannoPanels; ++k) {
    const double hi = (k == kFannoPanels - 1) ? b : lo * ratio;
    const double c = 0.5 * (lo + hi);
    const double hw = 0.5 * (hi - lo);
    DualT<N> acc = DualT<N>::constant(0.0);
    for (std::size_t j = 0; j < kGlX.size(); ++j) {
      for (const double s : {c - hw * kGlX[j], c + hw * kGlX[j]}) {
        const double M = 1.0 / std::sqrt(s);
        acc = acc + kGlW[j] * 0.5 * M * M * M *
                        fanno_dx_dmach_t(G, Tt, M, m, D, roughness, friction_model,
                                         f_multiplier);
      }
    }
    total = total + acc * hw;
    lo = hi;
  }
  return total;
}

struct FlowProblem {
  double Pt0, Tt0, P, L, D, rough, fmult;
  const std::vector<double>* X;
  const std::string* model;
  bool exit_total;
  double Me_guess;
  const std::vector<std::vector<double>>* dirs;
  bool with_derivatives;
};

// Length the flux G(Me) = P / exit_per_flux(Me) needs to reach exit Mach Me,
// less L. Falls monotonically with Me: positive for a slow exit (a long duct
// would be needed), negative once G passes the choked flux. A flux the inlet
// cannot supply (sonic inlet) needs no length at all: -L.
double psi(double Me, double P, double Pt0, double Tt0, const FlowProblem& pb) {
  const std::vector<double>& X = *pb.X;
  const double G = P / exit_per_flux(Me, Tt0, X, pb.exit_total);
  if (G >= fanno_sonic_mass_flux(Pt0, Tt0, X)) {
    return -pb.L;
  }
  const double Mi = fanno_inlet_mach(Pt0, Tt0, G, X);
  if (Mi >= Me) {
    return -pb.L;
  }
  return fanno_length_between(G, Tt0, Mi, Me, X, pb.D, pb.rough, *pb.model, pb.fmult) - pb.L;
}

// d g(X)/ds along each direction v in mass-fraction space, Y -> Y + s v (X
// renormalised). An element chains it with the solver's relay: the feeding
// node's dY/dx all lie in the span of the directions it passes (an
// orthonormal basis, usually ONE vector for two mixing streams), so the
// projected gradient sum_i (dg/dv_i) v_i reproduces dg/dY . dY/dx exactly at
// a fraction of a per-species gradient's cost. A unit vector e_k gives the
// per-species partial with the other mass fractions fixed.
//
// Central differences of a smooth function at fixed (G or Me), the largest
// component of the step kFannoDirStep (times step_scale, which a caller near a
// singularity shrinks). Where the central step would take a fraction below
// zero (a species absent or at trace level here but carried by an inflow), a
// one-sided second-order difference, O(h^2) like the central one, at half
// the step where the doubled step is infeasible too. Where neither side is
// feasible (two absent or trace species with opposite-sign components), the
// direction is split into its blocking species and the rest, each of which
// has a feasible stencil, and the parts are summed (dg/dv is linear in v).
//
// A component at or below kFannoDirRoundoff of the largest that would take its
// fraction below zero is dropped from the step first: it contributes nothing
// measurable to the derivative, but kept, its sign alone chose the stencil. A
// -2.2e-20 on an absent species switched a duct's dG/dv to one-sided O(h)
// and moved J by 2.3e-5 relative (#1199).
template <class Fn>
std::vector<double> d_ddir(const std::vector<double>& X,
                           const std::vector<std::vector<double>>& dirs, Fn&& g,
                           double step_scale = 1.0) {
  const std::vector<double> Y = mole_to_mass(X);
  std::vector<double> out(dirs.size(), 0.0);
  // g at X itself, for the one-sided stencils: once per call, if at all.
  bool have_g0 = false;
  double g0 = 0.0;
  auto g_at_x = [&]() {
    if (!have_g0) {
      g0 = g(X);
      have_g0 = true;
    }
    return g0;
  };
  auto at = [&](const std::vector<double>& v, double s) {
    std::vector<double> Ys = Y;
    for (std::size_t k = 0; k < Y.size(); ++k) {
      Ys[k] += s * v[k];
    }
    return g(mass_to_mole(Ys));
  };
  auto feasible = [&](const std::vector<double>& v, double s) {
    for (std::size_t k = 0; k < Y.size(); ++k) {
      if (Y[k] + s * v[k] < 0.0) {
        return false;
      }
    }
    return true;
  };
  std::vector<double> v;
  for (std::size_t i = 0; i < dirs.size(); ++i) {
    v = dirs[i];
    if (v.size() != Y.size()) {
      throw std::invalid_argument("fanno_channel_flow: a dY direction has the wrong length");
    }
    double vmax = 0.0;
    for (double vk : v) {
      vmax = std::max(vmax, std::abs(vk));
    }
    if (!(vmax > 0.0)) {
      continue;
    }
    const double h = step_scale * kFannoDirStep / vmax;
    for (std::size_t k = 0; k < Y.size(); ++k) {
      if (std::abs(v[k]) <= kFannoDirRoundoff * vmax && Y[k] - h * std::abs(v[k]) < 0.0) {
        v[k] = 0.0;
      }
    }
    if (feasible(v, h) && feasible(v, -h)) {
      out[i] = (at(v, h) - at(v, -h)) / (2.0 * h);
      continue;
    }
    // One-sided towards the feasible side s = +-h, second order:
    // (-3 g(0) + 4 g(s) - g(2s)) / (2s). Where 2s is infeasible too (a trace
    // species blocks it), the same stencil at half the step, which needs only
    // s: the feasible set {t : Y + t v >= 0} is an interval holding 0, so s/2
    // is feasible with s. A first-order fallback here put a 1.2e-5 jump into
    // dG/dv as the trace fraction crossed 2h|v_k|.
    bool done = false;
    for (const double s : {h, -h}) {
      if (!feasible(v, s)) {
        continue;
      }
      const double t = feasible(v, 2.0 * s) ? s : 0.5 * s;
      out[i] = (-3.0 * g_at_x() + 4.0 * at(v, t) - at(v, 2.0 * t)) / (2.0 * t);
      done = true;
      break;
    }
    if (done) {
      continue;
    }
    // Neither side feasible: v has opposite-sign components on two species
    // that are absent or below h|v_k| (#1203). It returned 0 here, a J entry
    // of 0 where the true dG/dv was 58-66. dg/dv is linear in v, so split it:
    // v = sum_b v_b e_b + w, with b each species that blocks a step of 2h
    // either way and w the rest. A unit vector e_b is feasible on its
    // positive side. w has no component blocked at h, but is stepped at its
    // own (larger) h, where another component can block it; the recursion
    // splits that too, and each level drops at least one component of w.
    //
    // Only for a state on the simplex. A negative fraction (here only from a
    // direct kernel call; the network clamps Y to [0, 1]) blocks every
    // direction, so no split shrinks and it would recurse forever: such a
    // direction keeps the 0 it had.
    bool on_simplex = true;
    for (const double yk : Y) {
      on_simplex = on_simplex && yk >= 0.0;
    }
    if (!on_simplex) {
      continue;
    }
    std::vector<std::vector<double>> parts;
    std::vector<double> coeff;
    std::vector<double> w = v;
    for (std::size_t k = 0; k < Y.size(); ++k) {
      if (v[k] != 0.0 && Y[k] < 2.0 * h * std::abs(v[k])) {
        std::vector<double> e(Y.size(), 0.0);
        e[k] = 1.0;
        parts.push_back(std::move(e));
        coeff.push_back(v[k]);
        w[k] = 0.0;
      }
    }
    parts.push_back(w);
    coeff.push_back(1.0);
    const std::vector<double> sub = d_ddir(X, parts, g, step_scale);
    double sum = 0.0;
    for (std::size_t p = 0; p < sub.size(); ++p) {
      sum += coeff[p] * sub[p];
    }
    out[i] = sum;
  }
  return out;
}

// Composite 12-point Gauss-Legendre over s in [0, dT] (t = Tt0 - s), split at
// every point where cp is not smooth (cp_breakpoints). Parameterising by the
// drop s from Tt0 keeps full precision in dT when dT << Tt0 (e.g. 1 Pa on
// 1000 bar), avoiding Tt0 - (Tt0 - dT) cancellation.
template <typename Fn>
double gl12_split_down(const Fn& f, double Tt0, double dT) {
  auto seg = [&](double lo, double hi) {
    const double c = 0.5 * (lo + hi);
    const double h = 0.5 * (hi - lo);
    double acc = 0.0;
    for (std::size_t j = 0; j < kGlX.size(); ++j) {
      acc += kGlW[j] * (f(c - h * kGlX[j]) + f(c + h * kGlX[j]));
    }
    return acc * h;
  };
  const std::vector<double>& bps = cp_breakpoints();
  double s_lo = 0.0;
  double total = 0.0;
  for (std::size_t i = bps.size(); i > 0; --i) {
    const double bp = bps[i - 1];
    if (bp >= Tt0) {
      continue;
    }
    const double s_bp = Tt0 - bp;
    if (s_bp >= dT) {
      break;
    }
    if (s_bp > s_lo) {
      total += seg(s_lo, s_bp);
      s_lo = s_bp;
    }
  }
  total += seg(s_lo, dT);
  return total;
}

// Small-friction and frictionless adiabatic solver (f_multiplier >= 0 with
// small dimensionless friction entropy rise delta = (dh / (R T)) * f * L / D,
// #1355, #1385).
//
// Along an adiabatic constant-area duct, entropy rises by
//   ds / R = (gamma M^2 / 2) f dx / D = (dh / (R T)) f dx / D.
// When delta << 1 (including exact f_multiplier == 0), Mach and temperature
// vary along the duct by O(delta), so evaluating the friction entropy rise at
// the exit state gives:
//   - Choked (ds_target >= ds* + delta* for static exit, or ds_target >= delta*
//     for total exit): G_c = G_sonic * exp(-delta*) with delta* = (gamma* / 2)
//     f(Re*) L / D (relative error O(delta^(3/2)); exact at f = 0).
//   - Unchoked static exit: solves ds(dT) + (dh(dT) / (R T)) f(Re) L / D =
//     ds_target directly in the temperature drop dT = Tt0 - T via
//     gl12_split_down (relative error O(lam * delta); exact at f = 0),
//     avoiding both Pt0 - P and M_exit - M_in cancellation.
// All partials are exact analytic implicit derivatives with no finite
// differences.
FannoChannelFlow small_friction_flow(const FlowProblem& pb) {
  const std::vector<double>& X = *pb.X;
  const std::string& model = *pb.model;
  const bool fixed_model = (model == "fixed");
  const double e_D = pb.rough / pb.D;
  if (!fixed_model) {
    // Unknown friction tags must still throw even when f_multiplier == 0 (#1213).
    (void)solver::friction_and_jacobian(model, 1.0, e_D);
  }
  FannoChannelFlow out;
  auto cp_over_RT_s = [&](double s) {
    const double t = pb.Tt0 - s;
    return cp(t, X) / (thermo::R_GAS * t);
  };
  const double R = specific_gas_constant(X);
  const double mw = mwmix(X);
  const double inv_mw = 1000.0 / mw;
  const double L_D = pb.L / pb.D;
  const double T_star = static_T(pb.Tt0, 1.0, X);
  const double dT_star = pb.Tt0 - T_star;
  const double ds_star = gl12_split_down(cp_over_RT_s, pb.Tt0, dT_star);
  const double ds_target = !(pb.P > 0.0)
                               ? std::numeric_limits<double>::infinity()
                               : ((pb.P <= 0.5 * pb.Pt0) ? std::log(pb.Pt0 / pb.P)
                                                         : -std::log1p(-(pb.Pt0 - pb.P) / pb.Pt0));

  // Sonic friction entropy rise delta* = (gamma* / 2) f(Re*) L / D and choked
  // flux G_c = G_sonic * exp(-delta*).
  const double G_sonic = fanno_sonic_mass_flux(pb.Pt0, pb.Tt0, X);
  const double cp_star_mol = cp(T_star, X);
  const double gamma_star = cp_star_mol / (cp_star_mol - thermo::R_GAS);
  double delta_star = 0.0;
  double G_c = G_sonic;
  double beta_star = 0.0;
  if (pb.fmult > 0.0) {
    if (fixed_model) {
      delta_star = 0.5 * gamma_star * pb.fmult * L_D;
      G_c = G_sonic * std::exp(-delta_star);
    } else {
      const double mu_star = viscosity(T_star, pb.Pt0, X);
      for (int it = 0; it < 12; ++it) {
        const double Re = G_c * pb.D / mu_star;
        const auto [f0, df_dRe] = solver::friction_and_jacobian(model, Re, e_D).result;
        delta_star = 0.5 * gamma_star * (pb.fmult * f0) * L_D;
        beta_star = (f0 > 0.0) ? (Re * df_dRe / f0) : 0.0;
        const double G_next = G_sonic * std::exp(-delta_star);
        if (std::abs(G_next - G_c) <= 1e-15 * G_c) {
          G_c = G_next;
          break;
        }
        G_c = G_next;
      }
    }
  }

  if (pb.exit_total || ds_target >= ds_star + delta_star) {
    out.choked = true;
    out.M_exit = 1.0;
    out.G = G_c;
    out.M_in = (pb.fmult == 0.0) ? 1.0 : std::min(1.0, fanno_inlet_mach(pb.Pt0, pb.Tt0, G_c, X));
    if (!pb.with_derivatives) {
      return out;
    }
    const double denom = 1.0 + delta_star * beta_star;
    out.dG_dP_target = 0.0;
    out.dG_dPt0 = G_c / (pb.Pt0 * denom);
    const double dln_Gsonic_dTt0 = isentropic_flux_slopes(pb.Pt0, pb.Tt0, 1.0, X).dTt / G_sonic;
    double d_delta_dTt0 = 0.0;
    if (pb.fmult > 0.0) {
      const MixTangent<1> m0 = mix_tangent<1>(X, nullptr, 0);
      const DualT<1> T_s = static_T_t(DualT<1>::seed(pb.Tt0, 0), DualT<1>::constant(1.0), m0);
      const DualT<1> cp_s = cp_molar_t(T_s, m0);
      const DualT<1> gam_s = cp_s / (cp_s - thermo::R_GAS);
      if (fixed_model) {
        d_delta_dTt0 = 0.5 * gam_s.d[0] * pb.fmult * L_D;
      } else {
        const TransportDerivatives tr = transport_and_dT(T_star, pb.Pt0, X);
        const double dln_mu = (tr.dmu_dT / tr.mu) * T_s.d[0];
        d_delta_dTt0 = delta_star * (gam_s.d[0] / gam_s.v - beta_star * dln_mu);
      }
    }
    out.dG_dTt0 = G_c * (dln_Gsonic_dTt0 - d_delta_dTt0) / denom;
    if (!pb.dirs->empty()) {
      out.dG_ddir.assign(pb.dirs->size(), 0.0);
      TransportDerivatives tr_star;
      std::vector<double> g_mu_star;
      if (pb.fmult > 0.0 && !fixed_model) {
        tr_star = transport_and_dT(T_star, pb.Pt0, X);
        g_mu_star = viscosity_dX(T_star, pb.Pt0, X);
      }
      for (std::size_t i = 0; i < pb.dirs->size(); ++i) {
        const MixTangent<1> mv = mix_tangent<1>(X, &(*pb.dirs)[i], 0);
        const double dln_Gsonic_dv =
            isentropic_flux_t(pb.Pt0, DualT<1>::constant(pb.Tt0), DualT<1>::constant(1.0), mv)
                .d[0] /
            G_sonic;
        double d_delta_dv = 0.0;
        if (pb.fmult > 0.0) {
          const DualT<1> T_s = static_T_t(DualT<1>::constant(pb.Tt0), DualT<1>::constant(1.0), mv);
          const DualT<1> cp_s = cp_molar_t(T_s, mv);
          const DualT<1> gam_s = cp_s / (cp_s - thermo::R_GAS);
          if (fixed_model) {
            d_delta_dv = 0.5 * gam_s.d[0] * pb.fmult * L_D;
          } else {
            double dmu_dX = 0.0;
            for (std::size_t k = 0; k < g_mu_star.size(); ++k) {
              dmu_dX += g_mu_star[k] * mv.dX[k];
            }
            const double dln_mu = (tr_star.dmu_dT * T_s.d[0] + dmu_dX) / tr_star.mu;
            d_delta_dv = delta_star * (gam_s.d[0] / gam_s.v - beta_star * dln_mu);
          }
        }
        out.dG_ddir[i] = G_c * (dln_Gsonic_dv - d_delta_dv) / denom;
      }
    }
    return out;
  }

  // Unchoked static exit: solve ds(dT) + (dh(dT) / (R T)) * f(Re) * L / D = ds_target.
  struct StateEval {
    double T = 0.0;
    double ds = 0.0;
    double I_h = 0.0;
    double dh = 0.0;
    double u = 0.0;
    double G = 0.0;
    double cpT = 0.0;
    double mu = 0.0;
    double dmu_dT = 0.0;
    double beta = 0.0;
    double delta = 0.0;
    double dlnG_ddT = 0.0;
    double ddelta_ddT = 0.0;
    double F = 0.0;
    double F_dT = 0.0;
  };
  auto cp_s = [&](double s) { return cp(pb.Tt0 - s, X); };
  auto eval_state = [&](double dT) -> StateEval {
    StateEval st;
    st.T = pb.Tt0 - dT;
    st.ds = gl12_split_down(cp_over_RT_s, pb.Tt0, dT);
    st.cpT = cp_mass(st.T, X);
    if (pb.fmult == 0.0) {
      st.F = st.ds - ds_target;
      st.F_dT = st.cpT / (R * st.T);
      return st;
    }
    st.I_h = gl12_split_down(cp_s, pb.Tt0, dT);
    st.dh = inv_mw * st.I_h;
    st.u = std::sqrt(2.0 * st.dh);
    st.G = (pb.P / (R * st.T)) * st.u;
    double f_val = pb.fmult;
    if (!fixed_model) {
      const TransportDerivatives tr = transport_and_dT(st.T, pb.P, X);
      st.mu = tr.mu;
      st.dmu_dT = tr.dmu_dT;
      const double Re = st.G * pb.D / st.mu;
      const auto [f0, df_dRe] = solver::friction_and_jacobian(model, Re, e_D).result;
      f_val = pb.fmult * f0;
      st.beta = (f0 > 0.0) ? (Re * df_dRe / f0) : 0.0;
    }
    const double q = st.I_h / (thermo::R_GAS * st.T);
    st.delta = q * f_val * L_D;
    st.dlnG_ddT = 1.0 / st.T + st.cpT / (2.0 * st.dh);
    const double dln_mu_dT = (!fixed_model && st.mu > 0.0) ? (st.dmu_dT / st.mu) : 0.0;
    st.ddelta_ddT =
        st.delta * (st.cpT / st.dh + 1.0 / st.T + st.beta * (st.dlnG_ddT + dln_mu_dT));
    st.F = st.ds + st.delta - ds_target;
    st.F_dT = st.cpT / (R * st.T) + st.ddelta_ddT;
    return st;
  };

  double lo = 0.0;
  double hi = dT_star;
  double dT = -pb.Tt0 * std::expm1(-thermo::R_GAS / cp(pb.Tt0, X) * ds_target);
  if (!(dT > lo && dT < hi)) {
    dT = 0.5 * (lo + hi);
  }
  constexpr int kMaxIter = 60;
  bool converged = false;
  for (int it = 0; it < kMaxIter; ++it) {
    const StateEval st = eval_state(dT);
    if (st.F == 0.0) {
      converged = true;
      break;
    }
    if (st.F > 0.0) {
      hi = dT;
    } else {
      lo = dT;
    }
    double dT_new = (st.F_dT > 0.0) ? dT - st.F / st.F_dT : 0.5 * (lo + hi);
    if (!(dT_new > lo && dT_new < hi)) {
      dT_new = 0.5 * (lo + hi);
    }
    if (std::abs(dT_new - dT) <= 1e-14 * dT || hi - lo <= 1e-14 * dT) {
      dT = dT_new;
      converged = true;
      break;
    }
    dT = dT_new;
  }
  if (!converged && !inner_solve::cap_exit_is_root(hi - lo, dT)) {
    inner_solve::throw_no_convergence("fanno small_friction", kMaxIter, "dT bracket [K]", hi - lo);
  }

  const StateEval st = eval_state(dT);
  const double T = st.T;
  const double I_h = (pb.fmult == 0.0) ? gl12_split_down(cp_s, pb.Tt0, dT) : st.I_h;
  const double dh = inv_mw * I_h;
  const double u = std::sqrt(2.0 * dh);
  const double a = std::sqrt(sound_speed_sq(T, X));
  const double M = std::min(u / a, 1.0);
  const double G = pb.P / (R * T) * u;
  out.choked = false;
  out.G = G;
  out.M_exit = M;
  if (pb.fmult == 0.0) {
    out.M_in = M;
  } else {
    const double gam_T = isentropic_expansion_coefficient(T, X);
    const double b = std::max(0.0, 1.0 - M * M);
    const double c_m = st.delta * (1.0 + 0.5 * (gam_T - 1.0) * M * M);
    const double dM_rel =
        (c_m > 0.0) ? (2.0 * c_m / (b + std::sqrt(b * b + 4.0 * M * M * c_m))) : 0.0;
    out.M_in = M * std::max(0.0, 1.0 - dM_rel);
  }
  if (!pb.with_derivatives) {
    return out;
  }

  const double cpT = st.cpT;
  const double one_m_M2 = std::max(0.0, 1.0 - M * M);
  if (pb.fmult == 0.0) {
    const double cpTt = cp_mass(pb.Tt0, X);
    out.dG_dP_target = -one_m_M2 / u;
    out.dG_dPt0 = (G - pb.P * out.dG_dP_target) / pb.Pt0;
    out.dG_dTt0 = G * (cpTt / pb.Tt0) * (dT / (2.0 * dh) - 1.0 / cpT);
    if (!pb.dirs->empty()) {
      const std::vector<std::vector<double>>& dirs = *pb.dirs;
      out.dG_ddir.assign(dirs.size(), 0.0);
      for (std::size_t i = 0; i < dirs.size(); ++i) {
        const MixTangent<1> m = mix_tangent<1>(X, &dirs[i], 0);
        const double I_sv = gl12_split_down(
            [&](double s) {
              const double t = pb.Tt0 - s;
              return cp(t, m.dX) / (thermo::R_GAS * t);
            },
            pb.Tt0, dT);
        const double T_v = (R * T / cpT) * I_sv;
        const double u_uv = inv_mw * gl12_split_down(
                                         [&](double s) {
                                           const double t = pb.Tt0 - s;
                                           return ((dT - s) / t) * cp(t, m.dX);
                                         },
                                         pb.Tt0, dT) -
                            (m.mw_v / m.mw) * dh;
        out.dG_ddir[i] = G * (m.mw_v / m.mw - T_v / T + u_uv / (2.0 * dh));
      }
    }
    return out;
  }

  // Exact analytic implicit derivatives of F(dT; P, Pt0, Tt0, X) = 0.
  const double dln_mu_dT = (!fixed_model && st.mu > 0.0) ? (st.dmu_dT / st.mu) : 0.0;
  const double num_P =
      -cpT * one_m_M2 / (2.0 * dh) + st.delta * (cpT / dh + 1.0 / T + st.beta * dln_mu_dT);
  out.dG_dP_target = (G / (pb.P * st.F_dT)) * num_P;
  const double G_dT = G * st.dlnG_ddT;
  out.dG_dPt0 = G_dT / (pb.Pt0 * st.F_dT);

  const double dIh_dTt0 = gl12_split_down([&](double s) { return dcp_dT(pb.Tt0 - s, X); }, pb.Tt0,
                                          dT);
  const double dds_dTt0 = gl12_split_down(
      [&](double s) {
        const double t = pb.Tt0 - s;
        return (dcp_dT(t, X) * t - cp(t, X)) / (thermo::R_GAS * t * t);
      },
      pb.Tt0, dT);
  const double dlnG_dTt0 = -1.0 / T + dIh_dTt0 / (2.0 * I_h);
  const double ddelta_dTt0 =
      st.delta * (dIh_dTt0 / I_h - 1.0 / T + st.beta * (dlnG_dTt0 - dln_mu_dT));
  out.dG_dTt0 = G * dlnG_dTt0 - G_dT * ((dds_dTt0 + ddelta_dTt0) / st.F_dT);

  if (!pb.dirs->empty()) {
    const std::vector<std::vector<double>>& dirs = *pb.dirs;
    out.dG_ddir.assign(dirs.size(), 0.0);
    std::vector<double> g_mu;
    if (st.beta != 0.0) {
      g_mu = viscosity_dX(T, pb.P, X);
    }
    for (std::size_t i = 0; i < dirs.size(); ++i) {
      const MixTangent<1> m = mix_tangent<1>(X, &dirs[i], 0);
      const double I_sv = gl12_split_down(
          [&](double s) {
            const double t = pb.Tt0 - s;
            return cp(t, m.dX) / (thermo::R_GAS * t);
          },
          pb.Tt0, dT);
      const double I_hv = gl12_split_down([&](double s) { return cp(pb.Tt0 - s, m.dX); }, pb.Tt0,
                                          dT);
      // Cancellation-free combination I_hv - R_u T I_sv = int_0^{dT} ((dT - s)/t) cp(t, dX) ds.
      const double I_uv = gl12_split_down(
          [&](double s) {
            const double t = pb.Tt0 - s;
            return ((dT - s) / t) * cp(t, m.dX);
          },
          pb.Tt0, dT);
      const double dlnG_dv = 0.5 * (m.mw_v / m.mw) + I_hv / (2.0 * I_h);
      double dln_mu_dv = 0.0;
      if (st.beta != 0.0) {
        double dmu_v = 0.0;
        for (std::size_t k = 0; k < g_mu.size(); ++k) {
          dmu_v += g_mu[k] * m.dX[k];
        }
        dln_mu_dv = dmu_v / st.mu;
      }
      const double ddelta_dv = st.delta * (I_hv / I_h + st.beta * (dlnG_dv - dln_mu_dv));
      const double bracket = 0.5 * (m.mw_v / m.mw) * st.F_dT +
                             (cpT / (R * T)) * (I_uv / (2.0 * I_h)) - I_sv / T +
                             (I_hv / (2.0 * I_h)) * st.ddelta_ddT - st.dlnG_ddT * ddelta_dv;
      out.dG_ddir[i] = (G / st.F_dT) * bracket;
    }
  }
  return out;
}

// Smooth friction-entropy-rise proxy delta_est and its analytic partials for
// blending small_friction_flow into raw_flow_fanno across
// [kFannoSmallFricLo, kFannoSmallFricHi] (#1385).
struct SmallFricProxy {
  double delta = 0.0;
  double dP = 0.0;
  double dPt0 = 0.0;
  double dTt0 = 0.0;
  std::vector<double> ddir;
};

SmallFricProxy eval_small_fric_proxy(const FlowProblem& pb, bool need_derivs) {
  SmallFricProxy pr;
  const std::vector<double>& X = *pb.X;
  const double L_D = pb.L / pb.D;
  const bool fixed_model = (*pb.model == "fixed");
  double s_cap = 1.0;
  double dln_s_dP = 0.0;
  double dln_s_dPt0 = 0.0;
  if (!pb.exit_total && pb.P > 0.0) {
    const double ds_t = (pb.P <= 0.5 * pb.Pt0) ? std::log(pb.Pt0 / pb.P)
                                               : -std::log1p(-(pb.Pt0 - pb.P) / pb.Pt0);
    s_cap = ds_t / (1.0 + ds_t);
    if (need_derivs && ds_t > 0.0) {
      const double fac = 1.0 / (ds_t * (1.0 + ds_t));
      dln_s_dP = -fac / pb.P;
      dln_s_dPt0 = fac / pb.Pt0;
    }
  }
  if (fixed_model) {
    pr.delta = pb.fmult * L_D * s_cap;
    if (need_derivs) {
      pr.dP = pr.delta * dln_s_dP;
      pr.dPt0 = pr.delta * dln_s_dPt0;
      pr.ddir.assign(pb.dirs->size(), 0.0);
    }
    return pr;
  }
  const double R = specific_gas_constant(X);
  const double G_est = pb.Pt0 * std::sqrt(2.0 * s_cap / (R * pb.Tt0));
  double mu0 = 0.0;
  double dmu_dT = 0.0;
  if (need_derivs) {
    const TransportDerivatives tr = transport_and_dT(pb.Tt0, pb.Pt0, X);
    mu0 = tr.mu;
    dmu_dT = tr.dmu_dT;
  } else {
    mu0 = viscosity(pb.Tt0, pb.Pt0, X);
  }
  const double Re_est = G_est * pb.D / mu0;
  const auto [f0, df_dRe] =
      solver::friction_and_jacobian(*pb.model, Re_est, pb.rough / pb.D).result;
  pr.delta = pb.fmult * f0 * L_D * s_cap;
  if (!need_derivs) {
    return pr;
  }
  const double beta = (f0 > 0.0) ? (Re_est * df_dRe / f0) : 0.0;
  pr.dP = pr.delta * (1.0 + 0.5 * beta) * dln_s_dP;
  pr.dPt0 = pr.delta * (beta / pb.Pt0 + (1.0 + 0.5 * beta) * dln_s_dPt0);
  pr.dTt0 = -pr.delta * beta * (0.5 / pb.Tt0 + dmu_dT / mu0);
  pr.ddir.assign(pb.dirs->size(), 0.0);
  if (!pb.dirs->empty() && beta != 0.0) {
    const std::vector<double> g_mu = viscosity_dX(pb.Tt0, pb.Pt0, X);
    for (std::size_t i = 0; i < pb.dirs->size(); ++i) {
      const MixTangent<1> m = mix_tangent<1>(X, &(*pb.dirs)[i], 0);
      double dmu_v = 0.0;
      for (std::size_t k = 0; k < g_mu.size(); ++k) {
        dmu_v += g_mu[k] * m.dX[k];
      }
      pr.ddir[i] = pr.delta * beta * (0.5 * (m.mw_v / m.mw) - dmu_v / mu0);
    }
  }
  return pr;
}

// Forward declaration of the Mach-quadrature raw Fanno solver.
FannoChannelFlow raw_flow_fanno(const FlowProblem& pb);

// The raw (unregularised) solve at drive Pt0 - P > 0.
FannoChannelFlow raw_flow(const FlowProblem& pb) {
  if (pb.fmult == 0.0) {
    return small_friction_flow(pb);
  }
  if (pb.fmult > 0.0) {
    const double ds_t = !(pb.P > 0.0)
                            ? std::numeric_limits<double>::infinity()
                            : ((pb.P <= 0.5 * pb.Pt0) ? std::log(pb.Pt0 / pb.P)
                                                      : -std::log1p(-(pb.Pt0 - pb.P) / pb.Pt0));
    const double s_cap = (pb.exit_total || !(pb.P > 0.0)) ? 1.0 : (ds_t / (1.0 + ds_t));
    // Fast skip for normal ducts: base Darcy f > 1e-4 for all physical Re, so
    // fmult * (L/D) * s_cap >= 1e5 * kFannoSmallFricHi implies delta_est >> kHi.
    const double fast_gate = (*pb.model == "fixed") ? kFannoSmallFricHi : (1.0e5 * kFannoSmallFricHi);
    if (pb.fmult * (pb.L / pb.D) * s_cap < fast_gate) {
      const SmallFricProxy pr0 = eval_small_fric_proxy(pb, false);
      // On total-pressure exits, small_friction_flow handles the choked regime;
      // an unchoked total-pressure exit (ds_t < 2 * delta_est, only reachable at
      // extreme Pt0 > 5e9 Pa at 1 Pa drive) stays on raw_flow_fanno.
      if (!pb.exit_total || ds_t >= 2.0 * pr0.delta) {
        if (pr0.delta <= kFannoSmallFricLo) {
          return small_friction_flow(pb);
        }
        if (pr0.delta < kFannoSmallFricHi) {
          const double span = kFannoSmallFricHi - kFannoSmallFricLo;
          const double xi = (pr0.delta - kFannoSmallFricLo) / span;
          const double xi2 = xi * xi;
          const double one_m_xi = 1.0 - xi;
          const double w = xi2 * xi * (10.0 + xi * (-15.0 + 6.0 * xi));
          const double dw_ddelta = 30.0 * xi2 * one_m_xi * one_m_xi / span;
          const FannoChannelFlow r_sf = small_friction_flow(pb);
          const FannoChannelFlow r_fa = raw_flow_fanno(pb);
          FannoChannelFlow out;
          out.choked = r_sf.choked && r_fa.choked;
          out.G = w * r_fa.G + (1.0 - w) * r_sf.G;
          out.M_in = w * r_fa.M_in + (1.0 - w) * r_sf.M_in;
          out.M_exit = w * r_fa.M_exit + (1.0 - w) * r_sf.M_exit;
          if (!pb.with_derivatives) {
            return out;
          }
          const SmallFricProxy pr = eval_small_fric_proxy(pb, true);
          const double dG = r_fa.G - r_sf.G;
          out.dG_dP_target =
              w * r_fa.dG_dP_target + (1.0 - w) * r_sf.dG_dP_target + dw_ddelta * pr.dP * dG;
          out.dG_dPt0 = w * r_fa.dG_dPt0 + (1.0 - w) * r_sf.dG_dPt0 + dw_ddelta * pr.dPt0 * dG;
          out.dG_dTt0 = w * r_fa.dG_dTt0 + (1.0 - w) * r_sf.dG_dTt0 + dw_ddelta * pr.dTt0 * dG;
          out.dG_ddir.assign(pb.dirs->size(), 0.0);
          for (std::size_t i = 0; i < pb.dirs->size(); ++i) {
            out.dG_ddir[i] = w * r_fa.dG_ddir[i] + (1.0 - w) * r_sf.dG_ddir[i] +
                             dw_ddelta * pr.ddir[i] * dG;
          }
          return out;
        }
      }
    }
  }
  return raw_flow_fanno(pb);
}

FannoChannelFlow raw_flow_fanno(const FlowProblem& pb) {
  const std::vector<double>& X = *pb.X;
  FannoChannelFlow out;
  // A back pressure at or below zero (a solver probe; vacuum at best) chokes
  // any duct: the choked branch, which P_target -> 0+ already reaches. psi
  // itself would build a non-positive flux there.
  const double choked_test = (pb.P > 0.0) ? psi(1.0, pb.P, pb.Pt0, pb.Tt0, pb) : 0.0;
  if (choked_test >= 0.0) {
    // Choked: even a sonic exit at this back pressure would need more duct
    // than there is, so the exit sits at sonic above P and the flux is the
    // choked one, set by the inlet state alone.
    out.choked = true;
    out.M_exit = 1.0;
    out.G = fanno_choked_mass_flux(pb.Pt0, pb.Tt0, X, pb.L, pb.D, pb.rough, *pb.model, pb.fmult);
    out.M_in = fanno_inlet_mach(pb.Pt0, pb.Tt0, out.G, X);
    if (!pb.with_derivatives) {
      return out;
    }
    out.dG_dP_target = 0.0;
    const double G = out.G;
    const double Mi = out.M_in;
    const FluxSlopes fs = isentropic_flux_slopes(pb.Pt0, pb.Tt0, Mi, X);
    if (!(Mi < 1.0) || !(fs.dM > 0.0)) {
      // The duct is too short to hold any friction at all: the flux is the
      // sonic one of the inlet state, G_max(Pt0, Tt0, Y).
      out.dG_dPt0 = G / pb.Pt0;
      out.dG_dTt0 = isentropic_flux_slopes(pb.Pt0, pb.Tt0, 1.0, X).dTt;
      if (!pb.dirs->empty()) {
        out.dG_ddir.assign(pb.dirs->size(), 0.0);
        for (std::size_t i = 0; i < pb.dirs->size(); ++i) {
          out.dG_ddir[i] = isentropic_flux_t(pb.Pt0, DualT<1>::constant(pb.Tt0),
                                             DualT<1>::constant(1.0),
                                             mix_tangent<1>(X, &(*pb.dirs)[i], 0))
                               .d[0];
        }
      }
      return out;
    }
    // Lam = L*(G; Pt0, Tt0, Y) - L = 0, differentiated implicitly the same way
    // as the unchoked psi below (Leibniz): the inlet limit M_in(G, Pt0, Tt0, Y)
    // of the length to sonic is taken exactly, -dx/dM(M_in) dM_in/d(.), with
    // dM_in/d(.) from the isentropic inlet flux(Pt0, Tt0, M_in, Y) = G, and
    // the length at FIXED limits carries its own exact tangent (in G, Tt0, Y).
    //
    // Differencing L* through a re-solved M_in instead (#1019) broke on a
    // short duct: there the choked flux sits within ~1e-6 of the sonic one
    // (1 - M_in ~ sqrt(f L / D)), so a 1e-6 step in G, Tt0 or Y took the
    // stencil past sonic, where M_in clamps to 1 and L* to 0. At L = 1 um
    // dG/dTt0 came out 17% high and dG/dY up to 65%.
    const std::string& model = *pb.model;
    const double dx_Mi = fanno_dx_dmach(G, pb.Tt0, Mi, X, pb.D, pb.rough, model, pb.fmult);
    // flux is proportional to Pt0 at fixed (Tt0, M), so flux_Pt = G / Pt0.
    const double dMi_dG = 1.0 / fs.dM;
    const double dMi_dPt = -(G / pb.Pt0) / fs.dM;
    const double dMi_dT = -fs.dTt / fs.dM;
    // The length at fixed limits, exact in G and Tt0 (#1311).
    const MixTangent<2> mix_s = mix_tangent<2>(X, nullptr, 0);
    const DualT<2> ell_s =
        fanno_length_between_t(DualT<2>::seed(G, 0), DualT<2>::seed(pb.Tt0, 1), Mi, 1.0, mix_s,
                               pb.D, pb.rough, model, pb.fmult);
    const double Lam_G = ell_s.d[0] - dx_Mi * dMi_dG;
    const double Lam_T = ell_s.d[1] - dx_Mi * dMi_dT;
    const double Lam_Pt = -dx_Mi * dMi_dPt;
    out.dG_dPt0 = -Lam_Pt / Lam_G;
    out.dG_dTt0 = -Lam_T / Lam_G;
    if (pb.dirs->empty()) {
      return out;
    }
    // Along each direction v: Lam_v = ell_v + dx/dM(M_in) flux_v / flux_M.
    const std::vector<std::vector<double>>& dirs = *pb.dirs;
    out.dG_ddir.assign(dirs.size(), 0.0);
    for (std::size_t i = 0; i < dirs.size(); ++i) {
      const MixTangent<1> mix_v = mix_tangent<1>(X, &dirs[i], 0);
      const DualT<1> Tt0_c = DualT<1>::constant(pb.Tt0);
      const double ell_v = fanno_length_between_t(DualT<1>::constant(G), Tt0_c, Mi, 1.0, mix_v,
                                                  pb.D, pb.rough, model, pb.fmult)
                               .d[0];
      const double flux_v =
          isentropic_flux_t(pb.Pt0, Tt0_c, DualT<1>::constant(Mi), mix_v).d[0];
      out.dG_ddir[i] = -(ell_v + dx_Mi * flux_v / fs.dM) / Lam_G;
    }
    return out;
  }
  // Unchoked: the exit Mach is the root of psi, which falls monotonically in
  // Me. A caller's guess (the previous solve) gives a tight bracket, widened
  // geometrically until it holds a sign change; without one the bracket is
  // grown down from Me = 1 by halving.
  //
  // IEEE-754 machine-range guard for the cold halving loop (#1242):
  // fanno_length_between integrates in s = 1 / M^2 up to 1 / M_in^2, and at
  // low Mach M_in ~ Me * (P / Pt0), so 1 / M_in^2 <= DBL_MAX requires
  // Me >= (Pt0 / P) / sqrt(DBL_MAX). Keeping the warm-start loop identical to
  // main preserves bit-identity on every ordinary duct (Me > 2^-20, cold and
  // warm); only the cold halving loop extends below 1e-6 down to kMachMin.
  const double inv_sqrt_max = 1.0 / std::sqrt(std::numeric_limits<double>::max());
  const double kMachMin = (pb.P > 0.0) ? std::max((pb.Pt0 / pb.P) * inv_sqrt_max, inv_sqrt_max)
                                       : inv_sqrt_max;
  auto f = [&](double Me) { return psi(Me, pb.P, pb.Pt0, pb.Tt0, pb); };
  double lo = 0.0, hi = 0.0, f_lo = 0.0, f_hi = 0.0;
  bool bracketed = false;
  if (pb.Me_guess > 0.0 && pb.Me_guess < 1.0) {
    double w = 0.01;
    lo = pb.Me_guess * (1.0 - w);
    hi = std::min(1.0, pb.Me_guess * (1.0 + w));
    f_lo = f(lo);
    f_hi = f(hi);
    while ((f_lo <= 0.0 || f_hi > 0.0) && w < 1.0) {
      w *= 8.0;
      if (f_lo <= 0.0) {
        hi = lo;
        f_hi = f_lo;
        lo = std::max(pb.Me_guess * (1.0 - w), 1e-6);
        f_lo = f(lo);
      } else {
        lo = hi;
        f_lo = f_hi;
        hi = std::min(1.0, pb.Me_guess * (1.0 + w));
        f_hi = f(hi);
      }
    }
    bracketed = f_lo > 0.0 && f_hi <= 0.0;
  }
  // No guess, or a guess the widening could not bracket: it stops at about
  // 3.6x the guess, so a root above that was never enclosed and Brent ran on
  // an interval without a sign change. A short duct warm-started at M 0.01
  // then returned the same flux for every drive (#585).
  if (!bracketed) {
    hi = 1.0;
    f_hi = choked_test;
    lo = 0.5;
    f_lo = f(lo);
  }
  while (f_lo <= 0.0 && lo > kMachMin) {
    hi = lo;
    f_hi = f_lo;
    lo = std::max(lo * 0.5, kMachMin);
    f_lo = f(lo);
  }
  const double Me = brent(f, lo, hi, f_lo, f_hi, 1e-13);
  const double phi = exit_per_flux(Me, pb.Tt0, X, pb.exit_total);
  out.M_exit = Me;
  out.G = pb.P / phi;
  out.M_in = fanno_inlet_mach(pb.Pt0, pb.Tt0, out.G, X);
  if (!pb.with_derivatives) {
    return out;
  }
  // psi(Me; P, Pt0, Tt0) = 0, differentiated implicitly. Its slope in Me stays
  // finite at sonic -- dx/dM -> 0 there, but G(Me) still moves -- so this is
  // well conditioned right up to the choke, where it meets the choked branch.
  //
  // psi(Me, P) = Lam(G, Me) with G = P / phi(Me, Tt0) and
  // Lam = (length from M_in(G, Pt0, Tt0, Y) to Me) - L. Leibniz: the limits
  // are taken exactly -- d Lam/d Me = dx/dM at Me, and every parameter that
  // moves M_in contributes -dx/dM(M_in) dM_in/d(.), with dM_in/d(.) from the
  // isentropic inlet flux(Pt0, Tt0, M_in, Y) = G -- and only the length at
  // FIXED limits carries its own exact tangent (in G, Tt0, Y), with the smooth
  // inlet flux.
  //
  // Differencing the length through a re-solved M_in instead is ill
  // conditioned at low drive: (Me - M_in)/Me ~ drive/P, 7e-6 at 1.5 Pa on
  // 2 bar, which amplifies the inlet solve's ~1e-15 noise to ~4e-10 in the
  // length. A 1e-6 step then left 4e-4 noise in Lam_G -- a 5e-4 jump in G
  // below the drive floor, through sigma -- and several % in dG/dY, where
  // two O(G) terms cancel to 0.4% of G at low Mach.
  const double G = out.G;
  const double Mi = out.M_in;
  const std::string& model = *pb.model;
  const double dx_Mi = fanno_dx_dmach(G, pb.Tt0, Mi, X, pb.D, pb.rough, model, pb.fmult);
  const FluxSlopes fs = isentropic_flux_slopes(pb.Pt0, pb.Tt0, Mi, X);
  const double flux_M = fs.dM;
  const double flux_T = fs.dTt;
  // flux is proportional to Pt0 at fixed (Tt0, M), so flux_Pt = G / Pt0.
  const double dMi_dG = 1.0 / flux_M;
  const double dMi_dPt = -(G / pb.Pt0) / flux_M;
  const double dMi_dT = -flux_T / flux_M;
  // The length at fixed limits, with exact tangents in G and Tt0 (#1311;
  // central differences at 1e-6 until then).
  const MixTangent<2> mix_s = mix_tangent<2>(X, nullptr, 0);
  const DualT<2> ell_s =
      fanno_length_between_t(DualT<2>::seed(G, 0), DualT<2>::seed(pb.Tt0, 1), Mi, Me, mix_s,
                             pb.D, pb.rough, model, pb.fmult);
  const double Lam_G = ell_s.d[0] - dx_Mi * dMi_dG;
  const double Lam_T = ell_s.d[1] - dx_Mi * dMi_dT;
  const double Lam_Pt = -dx_Mi * dMi_dPt;
  const double Lam_Me = fanno_dx_dmach(G, pb.Tt0, Me, X, pb.D, pb.rough, model, pb.fmult);
  // G = P / phi(Me, Tt0)
  const PhiSlopes ps = exit_per_flux_slopes(Me, pb.Tt0, X, pb.exit_total);
  const double phi_M = ps.dM;
  const double phi_T = ps.dTt;
  const double G_P = 1.0 / phi;
  const double G_M = -pb.P * phi_M / (phi * phi);
  const double G_T = -pb.P * phi_T / (phi * phi);
  const double psi_M = Lam_G * G_M + Lam_Me;
  const double psi_P = Lam_G * G_P;
  const double psi_Pt = Lam_Pt;
  const double psi_T = Lam_G * G_T + Lam_T;
  const double dMe_dP = -psi_P / psi_M;
  const double dMe_dPt = -psi_Pt / psi_M;
  const double dMe_dT = -psi_T / psi_M;
  out.dG_dP_target = G_P + G_M * dMe_dP;
  out.dG_dPt0 = G_M * dMe_dPt;
  out.dG_dTt0 = G_T + G_M * dMe_dT;
  if (pb.dirs->empty()) {
    return out;
  }
  // Composition, the same way along each direction v: psi_v = Lam_G G_v +
  // Lam_v at fixed Me, with G_v = -P phi_v / phi^2 and
  // Lam_v = ell_v - dx/dM(M_in) dM_in/dv.
  // Each piece's tangent along v is exact (#1311): d_ddir's differences of
  // them, amplified by the cancellation above, left 1-3 % in dG/dY near the
  // 1 Pa floor.
  const std::vector<std::vector<double>>& dirs = *pb.dirs;
  out.dG_ddir.assign(dirs.size(), 0.0);
  for (std::size_t i = 0; i < dirs.size(); ++i) {
    const MixTangent<1> mix_v = mix_tangent<1>(X, &dirs[i], 0);
    const DualT<1> Me_c = DualT<1>::constant(Me);
    const DualT<1> Tt0_c = DualT<1>::constant(pb.Tt0);
    const double phi_v = exit_per_flux_t(Me_c, Tt0_c, mix_v, pb.exit_total).d[0];
    const double ell_v = fanno_length_between_t(DualT<1>::constant(G), Tt0_c, Mi, Me, mix_v,
                                                pb.D, pb.rough, model, pb.fmult)
                             .d[0];
    const double flux_v =
        isentropic_flux_t(pb.Pt0, Tt0_c, DualT<1>::constant(Mi), mix_v).d[0];
    const double G_v = -pb.P * phi_v / (phi * phi);
    const double psi_v = Lam_G * G_v + ell_v + dx_Mi * flux_v / flux_M;
    out.dG_ddir[i] = G_v - G_M * psi_v / psi_M;
  }
  return out;
}

// Below the drive floor the flux is the floor's scaled by h, but the end
// states were the floor's: M_in and M_exit at G0, up to 80x the flow's own at
// a sub-Pa drive (#1017), which the second-law heat band and the diagnostics
// read. Re-evaluate them at the blended flux: M_in from the isentropic inlet
// at G, M_exit at the floor's exit-to-inlet ratio (at low Mach M scales with
// G at a fixed stagnation state; the ratio moves by ~drive / P). G and its
// partials are untouched, so the residual and its Jacobian are too.
void blend_end_states(FannoChannelFlow& out, const FannoChannelFlow& at, double Pt0, double Tt0,
                      const std::vector<double>& X) {
  out.M_exit_root = at.M_exit;
  if (!(out.G > 0.0) || !(at.M_in > 0.0)) {
    out.M_in = 0.0;
    out.M_exit = 0.0;
    return;
  }
  const double Mi = fanno_inlet_mach(Pt0, Tt0, out.G, X);
  out.M_exit = std::min(1.0, at.M_exit * (Mi / at.M_in));
  out.M_in = Mi;
}

// Low-Mach viscous/inertial duct closure below kFannoFlowDriveFloor (#1216).
// Solves Delta P_inc(G) = drive directly in drive (no Pt0 - P cancellation),
// using friction_f_re_and_jacobian (no laminar re_floor), so G -> Hagen-
// Poiseuille (1 - w(0)) as drive -> 0 across all L/D and pressures.
// d(dp)/dv at fixed G of the low-Mach drop below, dp = F + A (or the
// subsonic-cap form F sqrt(F / (F - 2 A)) where A < 0), along a mass-fraction
// direction v, exact (#1311; d_ddir's difference until then). Composition
// enters only through R, in both prefactors (c_acc and fric_pref are each
// proportional to R), and through each node's mu: with Re = G D / mu,
// d(mu F_Re(Re))/dmu = F_Re - Re F_Re'.
// Returns d(dp)/dv at fixed G.
double low_mach_drop_ddir(double G, double c_acc, double fric_pref, int n_nodes, const double* w_gl,
                          const double* Tt_n, const double* mu_n, const std::string& model,
                          double e_D, double D, double Pt0, const std::vector<double>& X,
                          const std::vector<double>& v) {
  const MixTangent<1> m = mix_tangent<1>(X, &v, 0);
  const double R_rel = -m.mw_v / m.mw;  // dR/dv / R
  double I_fric = 0.0;
  double I_fric_v = 0.0;
  for (int i = 0; i < n_nodes; ++i) {
    const std::vector<double> g = viscosity_dX(Tt_n[i], Pt0, X);
    double dmu_v = 0.0;
    for (std::size_t k = 0; k < g.size(); ++k) {
      dmu_v += g[k] * m.dX[k];
    }
    const double Re = G * D / mu_n[i];
    const auto [F_Re, dF_dRe] = solver::friction_f_re_and_jacobian(model, Re, e_D);
    I_fric += w_gl[i] * mu_n[i] * Tt_n[i] * F_Re;
    I_fric_v += w_gl[i] * Tt_n[i] * (F_Re - Re * dF_dRe) * dmu_v;
  }
  const double F = fric_pref * G * I_fric;
  const double F_v = F * R_rel + fric_pref * G * I_fric_v;
  const double A = c_acc * G * G;
  const double A_v = A * R_rel;
  if (A >= 0.0 || !(F > 0.0)) {
    return F_v + A_v;
  }
  const double den = F - 2.0 * A;
  const double sq = std::sqrt(F / den);
  return sq * (F - 3.0 * A) / den * F_v + sq * F / den * A_v;
}

struct LowMachSolution {
  bool valid = false;
  double G = 0.0;
  double dG_ddrive = 0.0;
  double dG_dPt0_fixed_drive = 0.0;
  double dG_dTt0 = 0.0;
  double dG_dTt_exit = 0.0;
  std::vector<double> dG_ddir;
};

LowMachSolution low_mach_duct_flow(double Pt0, double Tt0, double Tt_exit,
                                   const std::vector<double>& X, double drive, bool exit_total,
                                   double L, double D, double rough, const std::string& model,
                                   double fmult, const std::vector<std::vector<double>>& dirs,
                                   bool with_derivatives, bool tied_Tt) {
  LowMachSolution sol;
  if (model == "fixed" || !(fmult > 0.0)) {
    return sol;
  }
  const double e_D = rough / D;
  const auto [f_re_0, df_re_0] = solver::friction_f_re_and_jacobian(model, 0.0, e_D);
  (void)df_re_0;
  if (!(f_re_0 > 0.0)) {
    return sol;  // unknown friction tag
  }

  const double R = specific_gas_constant(X);
  const bool uniform_T = (Tt_exit == Tt0);
  const double c_acc = (R / Pt0) * ((exit_total ? 0.5 : 1.0) * Tt_exit - 0.5 * Tt0);
  const double fric_pref = fmult * L * R / (2.0 * Pt0 * D * D);

  // Precompute station temperatures and viscosities once (1 node at uniform
  // Tt_exit == Tt0 with xi = 0.5 matching the exact integral of xi and 1 - xi
  // over [0, 1]; 12 Gauss-Legendre nodes on [0, 1] otherwise).
  constexpr int kGlNodes = 12;
  const int n_nodes = uniform_T ? 1 : kGlNodes;
  std::array<double, kGlNodes> xi{};
  std::array<double, kGlNodes> w_gl{};
  std::array<double, kGlNodes> Tt_n{};
  std::array<double, kGlNodes> mu_n{};
  std::array<double, kGlNodes> dmu_n{};
  if (uniform_T) {
    xi[0] = 0.5;
    w_gl[0] = 1.0;
    Tt_n[0] = Tt0;
    if (with_derivatives) {
      const TransportDerivatives tr = transport_and_dT(Tt0, Pt0, X);
      mu_n[0] = tr.mu;
      dmu_n[0] = tr.dmu_dT;
    } else {
      mu_n[0] = viscosity(Tt0, Pt0, X);
    }
  } else {
    for (std::size_t j = 0; j < kGlX.size(); ++j) {
      const double x_minus = 0.5 * (1.0 - kGlX[j]);
      const double x_plus = 0.5 * (1.0 + kGlX[j]);
      const double wt = 0.5 * kGlW[j];
      const int i0 = static_cast<int>(2 * j);
      const int i1 = i0 + 1;
      xi[i0] = x_minus;
      w_gl[i0] = wt;
      xi[i1] = x_plus;
      w_gl[i1] = wt;
    }
    for (int i = 0; i < n_nodes; ++i) {
      Tt_n[i] = (1.0 - xi[i]) * Tt0 + xi[i] * Tt_exit;
      if (with_derivatives) {
        const TransportDerivatives tr = transport_and_dT(Tt_n[i], Pt0, X);
        mu_n[i] = tr.mu;
        dmu_n[i] = tr.dmu_dT;
      } else {
        mu_n[i] = viscosity(Tt_n[i], Pt0, X);
      }
    }
  }

  // Combine friction drop F >= 0 and acceleration A = c_acc * G^2.
  // For A >= 0 (adiabatic, heated, or mildly cooled static exit), dp = F + A.
  // For A < 0 (cooling with Rayleigh gain), use the C1 unconditionally-monotone
  // continuation dp = F * sqrt(F / (F - 2 A)): matches F + A in value, first
  // derivatives in F and A, and O(A^2 / F) across A = 0; homogeneous of degree
  // 1 in 1/Pt0; strictly increasing for all G >= 0 since 3 G F' - 2 F > 0
  // across all Re >= 0, so a unique positive root always exists with no fold.
  struct DpEval {
    double dp = 0.0;
    double ddp_dG = 0.0;
    double wF = 1.0;
    double wA = 1.0;
  };
  auto eval_dp = [&](double G) -> DpEval {
    double I_fric = 0.0;
    double I_fric_G = 0.0;
    for (int i = 0; i < n_nodes; ++i) {
      const double Re = G * D / mu_n[i];
      const auto [F_Re, dF_dRe] = solver::friction_f_re_and_jacobian(model, Re, e_D);
      const double coeff = w_gl[i] * mu_n[i] * Tt_n[i];
      I_fric += coeff * F_Re;
      I_fric_G += coeff * (F_Re + Re * dF_dRe);
    }
    const double F = fric_pref * G * I_fric;
    const double F_G = fric_pref * I_fric_G;
    const double A = c_acc * G * G;
    const double A_G = 2.0 * c_acc * G;
    DpEval ev;
    if (A >= 0.0 || !(F > 0.0)) {
      ev.dp = F + A;
      ev.ddp_dG = F_G + A_G;
      ev.wF = 1.0;
      ev.wA = 1.0;
    } else {
      const double den = F - 2.0 * A;
      const double s = std::sqrt(F / den);
      ev.dp = F * s;
      ev.wF = s * (F - 3.0 * A) / den;
      ev.wA = s * F / den;
      ev.ddp_dG = ev.wF * F_G + ev.wA * A_G;
    }
    return ev;
  };

  double G = 0.0;
  DpEval ev_root = eval_dp(0.0);
  if (!(ev_root.ddp_dG > 0.0)) {
    return sol;
  }

  if (drive > 0.0) {
    const double R0 = ev_root.ddp_dG;
    double lo = 0.0;
    double hi = 0.0;
    const double G0 = (c_acc > 0.0)
                          ? (2.0 * drive) / (R0 + std::sqrt(R0 * R0 + 4.0 * c_acc * drive))
                          : drive / R0;
    double g_cur = G0;
    DpEval cur = eval_dp(g_cur);
    if (cur.dp < drive) {
      lo = g_cur;
      hi = g_cur;
      for (int k = 0; k < 100 && cur.dp < drive; ++k) {
        lo = hi;
        hi *= 2.0;
        cur = eval_dp(hi);
      }
      if (cur.dp < drive) {
        return sol;
      }
    } else {
      hi = g_cur;
    }
    G = (lo > 0.0) ? 0.5 * (lo + hi) : g_cur;

    bool converged = false;
    for (int it = 0; it < 80; ++it) {
      const DpEval ev = eval_dp(G);
      const double f = ev.dp - drive;
      if (!(ev.ddp_dG > 0.0)) {
        return sol;
      }
      if (std::abs(f) <= 1e-15 * drive) {
        ev_root = ev;
        converged = true;
        break;
      }
      if (f > 0.0) {
        hi = G;
      } else {
        lo = G;
      }
      double G_new = G - f / ev.ddp_dG;
      if (std::abs(G_new - G) <= 1e-14 * std::abs(G_new) + 1e-300) {
        G = G_new;
        ev_root = eval_dp(G);
        converged = true;
        break;
      }
      if (!(G_new > lo && G_new < hi)) {
        G_new = 0.5 * (lo + hi);
      }
      G = G_new;
    }
    if (!converged || !(ev_root.ddp_dG > 0.0)) {
      return sol;
    }
  }

  const double ddp_dG = ev_root.ddp_dG;
  sol.valid = true;
  sol.G = G;
  sol.dG_ddrive = 1.0 / ddp_dG;
  if (!with_derivatives) {
    return sol;
  }

  // Both F and A (and F * sqrt(F / (F - 2 A))) are homogeneous of degree 1 in
  // 1/Pt0, so d(dp)/dPt0 at fixed G is always -drive / Pt0.
  sol.dG_dPt0_fixed_drive = (G > 0.0) ? (drive / (Pt0 * ddp_dG)) : 0.0;
  if (G > 0.0) {
    const double dA_dTt0 = (-0.5 * R / Pt0) * G * G;
    const double dA_dTt_exit = ((exit_total ? 0.5 : 1.0) * R / Pt0) * G * G;
    double dF_dTt0 = 0.0;
    double dF_dTt_exit = 0.0;
    for (int i = 0; i < n_nodes; ++i) {
      const double Re = G * D / mu_n[i];
      const auto [F_Re, dF_dRe] = solver::friction_f_re_and_jacobian(model, Re, e_D);
      const double dterm_dTt = mu_n[i] * F_Re + Tt_n[i] * (F_Re - Re * dF_dRe) * dmu_n[i];
      const double dnode = fric_pref * G * w_gl[i] * dterm_dTt;
      dF_dTt0 += dnode * (1.0 - xi[i]);
      dF_dTt_exit += dnode * xi[i];
    }
    const double ddp_dTt0 = ev_root.wA * dA_dTt0 + ev_root.wF * dF_dTt0;
    const double ddp_dTt_exit = ev_root.wA * dA_dTt_exit + ev_root.wF * dF_dTt_exit;
    if (tied_Tt) {
      // Combine both ends into Tt0 only for fanno_channel_flow (Tt_exit tied
      // to Tt0); fanno_rayleigh_channel_flow treats Tt0 and Tt_exit as
      // independent arguments even when Tt_exit == Tt0.
      sol.dG_dTt0 = -(ddp_dTt0 + ddp_dTt_exit) / ddp_dG;
      sol.dG_dTt_exit = 0.0;
    } else {
      sol.dG_dTt0 = -ddp_dTt0 / ddp_dG;
      sol.dG_dTt_exit = -ddp_dTt_exit / ddp_dG;
    }
  }

  if (!dirs.empty()) {
    sol.dG_ddir.assign(dirs.size(), 0.0);
    if (G > 0.0) {
      for (std::size_t i = 0; i < dirs.size(); ++i) {
        sol.dG_ddir[i] = -low_mach_drop_ddir(G, c_acc, fric_pref, n_nodes, w_gl.data(),
                                             Tt_n.data(), mu_n.data(), model, e_D, D, Pt0, X,
                                             dirs[i]) /
                         ddp_dG;
      }
    }
  }
  return sol;
}

// Floor log-slope derivatives d(sigma)/dtheta at drive = kFannoFlowDriveFloor
// (where sigma = clamp(-at.dG_dP_target * floor / at.G, 0, kDriveFloorSigmaMax)).
//
// Design rationale (owner-approved FD exception in #1303; follow-up #1317):
//   - We keep the exact drive-derivative sigma rather than a value-based secant
//     or s = 1 blend so dG/dP_target is strictly C1 at drive = 1 Pa with a
//     single compressible solve on residual-only calls (a secant above 1 Pa
//     introduces a slope jump at 1 Pa or re-triggers Pt0 - P cancellation and
//     doubles residual cost; s = 1 breaks C1 on choked and cooled ducts).
//   - Because sigma is built from a first derivative of G, d(sigma)/dtheta is
//     a mixed second partial and the compressible kernel has no second-order
//     path yet. Internal C++ FD is therefore used here as an owner-approved
//     exception until #1317 replaces it with exact nested-dual second-order
//     forward mode on top of #1304's DualN<4> tangents:
//       * Pt0, Tt0, Tt_exit: Schwarz mixed-partial identity
//         d/dtheta (dG/ddrive) = d/ddrive (dG/dtheta) via 4-point O(h^4)
//         central difference in drive around floor (falling back to 2-point
//         central, then 1-sided O(h) near choke/fold boundaries), using
//         warm-started kernel evaluations with dirs empty.
//       * Composition directions: direct d_ddir(X, dirs, sigma(X)) at step
//         kFannoFloorSigmaDirScale * kFannoDirStep (1e-3), avoiding the
//         low-Mach d_ddir cancellation jitter that Schwarz differentiation
//         would amplify.
struct SigmaDerivs {
  double dPt0_fixed = 0.0;
  double dTt0 = 0.0;
  double dTt_exit = 0.0;
  std::vector<double> ddir;
};

template <typename EvalAtDrive, typename EvalAtX>
SigmaDerivs compute_floor_sigma_derivs(const FannoChannelFlow& at, const EvalAtDrive& eval_at_drive,
                                       const EvalAtX& eval_at_X, const std::vector<double>& X,
                                       const std::vector<std::vector<double>>& dirs) {
  SigmaDerivs sd;
  sd.ddir.assign(dirs.size(), 0.0);
  if (!(at.G > 0.0) || at.choked) {
    return sd;
  }
  const double floor = kFannoFlowDriveFloor;
  const double sigma_raw = -at.dG_dP_target * floor / at.G;
  if (!(sigma_raw > 0.0 && sigma_raw < kDriveFloorSigmaMax)) {
    return sd;
  }
  const double hp = kFannoFloorSigmaDriveStep * floor;
  auto valid_nbr = [&](const FannoChannelFlow& r) {
    return !r.choked && r.G > 0.0 && std::abs(r.G - at.G) < 0.25 * at.G;
  };
  const FannoChannelFlow at_p1 = eval_at_drive(floor + hp);
  const FannoChannelFlow at_m1 = eval_at_drive(floor - hp);
  const bool ok_p1 = valid_nbr(at_p1);
  const bool ok_m1 = valid_nbr(at_m1);
  FannoChannelFlow at_p2;
  FannoChannelFlow at_m2;
  bool ok_4pt = false;
  if (ok_p1 && ok_m1) {
    at_p2 = eval_at_drive(floor + 2.0 * hp);
    at_m2 = eval_at_drive(floor - 2.0 * hp);
    ok_4pt = valid_nbr(at_p2) && valid_nbr(at_m2);
  }
  if (ok_p1 || ok_m1) {
    auto dsig = [&](double d0, double dp1, double dm1, double dp2, double dm2) {
      double dg1_dth = 0.0;
      if (ok_4pt) {
        dg1_dth = (8.0 * (dp1 - dm1) - (dp2 - dm2)) / (12.0 * hp);
      } else if (ok_p1 && ok_m1) {
        dg1_dth = (dp1 - dm1) / (2.0 * hp);
      } else if (ok_p1) {
        dg1_dth = (dp1 - d0) / hp;
      } else {
        dg1_dth = (d0 - dm1) / hp;
      }
      return (floor / at.G) * dg1_dth - sigma_raw * (d0 / at.G);
    };
    sd.dPt0_fixed = dsig(at.dG_dPt0 + at.dG_dP_target, at_p1.dG_dPt0 + at_p1.dG_dP_target,
                         at_m1.dG_dPt0 + at_m1.dG_dP_target, at_p2.dG_dPt0 + at_p2.dG_dP_target,
                         at_m2.dG_dPt0 + at_m2.dG_dP_target);
    sd.dTt0 = dsig(at.dG_dTt0, at_p1.dG_dTt0, at_m1.dG_dTt0, at_p2.dG_dTt0, at_m2.dG_dTt0);
    sd.dTt_exit =
        dsig(at.dG_dTt_exit, at_p1.dG_dTt_exit, at_m1.dG_dTt_exit, at_p2.dG_dTt_exit,
             at_m2.dG_dTt_exit);
  }
  if (!dirs.empty()) {
    sd.ddir = d_ddir(
        X, dirs,
        [&](const std::vector<double>& Xk) {
          const FannoChannelFlow r = eval_at_X(Xk);
          if (r.choked || !(r.G > 0.0)) {
            return sigma_raw;
          }
          return std::clamp(-r.dG_dP_target * floor / r.G, 0.0, kDriveFloorSigmaMax);
        },
        kFannoFloorSigmaDirScale);
  }
  return sd;
}

// Evaluate dp_inc(G) with analytical partials at a given mass flux G (used
// for chi = dp_inc(at.G) / floor in the sub-floor smoothstep).
struct LowMachDpAtG {
  bool valid = false;
  double dp = 0.0;
  double ddp_dG = 0.0;
  double ddp_dTt0 = 0.0;
  double ddp_dTt_exit = 0.0;
  std::vector<double> ddp_ddir;
};

LowMachDpAtG low_mach_dp_at_G(double Pt0, double Tt0, double Tt_exit, const std::vector<double>& X,
                              double G, bool exit_total, double L, double D, double rough,
                              const std::string& model, double fmult,
                              const std::vector<std::vector<double>>& dirs, bool with_derivatives,
                              bool tied_Tt) {
  LowMachDpAtG out;
  if (model == "fixed" || !(fmult > 0.0) || !(G > 0.0)) {
    return out;
  }
  const double e_D = rough / D;
  const auto [f_re_0, df_re_0] = solver::friction_f_re_and_jacobian(model, 0.0, e_D);
  (void)df_re_0;
  if (!(f_re_0 > 0.0)) {
    return out;
  }
  const double R = specific_gas_constant(X);
  const bool uniform_T = (Tt_exit == Tt0);
  const double c_acc = (R / Pt0) * ((exit_total ? 0.5 : 1.0) * Tt_exit - 0.5 * Tt0);
  const double fric_pref = fmult * L * R / (2.0 * Pt0 * D * D);

  constexpr int kGlNodes = 12;
  const int n_nodes = uniform_T ? 1 : kGlNodes;
  std::array<double, kGlNodes> xi{};
  std::array<double, kGlNodes> w_gl{};
  std::array<double, kGlNodes> Tt_n{};
  std::array<double, kGlNodes> mu_n{};
  std::array<double, kGlNodes> dmu_n{};
  if (uniform_T) {
    xi[0] = 0.5;
    w_gl[0] = 1.0;
    Tt_n[0] = Tt0;
    if (with_derivatives) {
      const TransportDerivatives tr = transport_and_dT(Tt0, Pt0, X);
      mu_n[0] = tr.mu;
      dmu_n[0] = tr.dmu_dT;
    } else {
      mu_n[0] = viscosity(Tt0, Pt0, X);
    }
  } else {
    for (std::size_t j = 0; j < kGlX.size(); ++j) {
      const double x_minus = 0.5 * (1.0 - kGlX[j]);
      const double x_plus = 0.5 * (1.0 + kGlX[j]);
      const double wt = 0.5 * kGlW[j];
      const int i0 = static_cast<int>(2 * j);
      const int i1 = i0 + 1;
      xi[i0] = x_minus;
      w_gl[i0] = wt;
      xi[i1] = x_plus;
      w_gl[i1] = wt;
    }
    for (int i = 0; i < n_nodes; ++i) {
      Tt_n[i] = (1.0 - xi[i]) * Tt0 + xi[i] * Tt_exit;
      if (with_derivatives) {
        const TransportDerivatives tr = transport_and_dT(Tt_n[i], Pt0, X);
        mu_n[i] = tr.mu;
        dmu_n[i] = tr.dmu_dT;
      } else {
        mu_n[i] = viscosity(Tt_n[i], Pt0, X);
      }
    }
  }

  double I_fric = 0.0;
  double I_fric_G = 0.0;
  for (int i = 0; i < n_nodes; ++i) {
    const double Re = G * D / mu_n[i];
    const auto [F_Re, dF_dRe] = solver::friction_f_re_and_jacobian(model, Re, e_D);
    const double coeff = w_gl[i] * mu_n[i] * Tt_n[i];
    I_fric += coeff * F_Re;
    I_fric_G += coeff * (F_Re + Re * dF_dRe);
  }
  const double F = fric_pref * G * I_fric;
  const double F_G = fric_pref * I_fric_G;
  const double A = c_acc * G * G;
  const double A_G = 2.0 * c_acc * G;
  double wF = 1.0;
  double wA = 1.0;
  if (A >= 0.0 || !(F > 0.0)) {
    out.dp = F + A;
    out.ddp_dG = F_G + A_G;
  } else {
    const double den = F - 2.0 * A;
    const double s = std::sqrt(F / den);
    out.dp = F * s;
    wF = s * (F - 3.0 * A) / den;
    wA = s * F / den;
    out.ddp_dG = wF * F_G + wA * A_G;
  }
  out.valid = true;
  if (!with_derivatives) {
    return out;
  }
  const double dA_dTt0 = (-0.5 * R / Pt0) * G * G;
  const double dA_dTt_exit = ((exit_total ? 0.5 : 1.0) * R / Pt0) * G * G;
  double dF_dTt0 = 0.0;
  double dF_dTt_exit = 0.0;
  for (int i = 0; i < n_nodes; ++i) {
    const double Re = G * D / mu_n[i];
    const auto [F_Re, dF_dRe] = solver::friction_f_re_and_jacobian(model, Re, e_D);
    const double dterm_dTt = mu_n[i] * F_Re + Tt_n[i] * (F_Re - Re * dF_dRe) * dmu_n[i];
    const double dnode = fric_pref * G * w_gl[i] * dterm_dTt;
    dF_dTt0 += dnode * (1.0 - xi[i]);
    dF_dTt_exit += dnode * xi[i];
  }
  const double ddp_dTt0 = wA * dA_dTt0 + wF * dF_dTt0;
  const double ddp_dTt_exit = wA * dA_dTt_exit + wF * dF_dTt_exit;
  if (tied_Tt) {
    out.ddp_dTt0 = ddp_dTt0 + ddp_dTt_exit;
    out.ddp_dTt_exit = 0.0;
  } else {
    out.ddp_dTt0 = ddp_dTt0;
    out.ddp_dTt_exit = ddp_dTt_exit;
  }
  if (!dirs.empty()) {
    out.ddp_ddir.assign(dirs.size(), 0.0);
    for (std::size_t i = 0; i < dirs.size(); ++i) {
      out.ddp_ddir[i] = low_mach_drop_ddir(G, c_acc, fric_pref, n_nodes, w_gl.data(), Tt_n.data(),
                                           mu_n.data(), model, e_D, D, Pt0, X, dirs[i]);
    }
  }
  return out;
}

// Sub-floor blend for both fanno_channel_flow (tied_Tt = true) and
// fanno_rayleigh_channel_flow (tied_Tt = false) below kFannoFlowDriveFloor
// (#1216).
//
// For every registered viscous friction model with f_multiplier > 0, maps the
// normalized low-Mach flux u = low.G / low_1.G in [0, 1] through the
// shape-preserving C1 rational cubic:
//   P(u) = u^3 + (r + s) u^2 v + r u v^2,   v = 1 - u,
//   Q(u) = P(u) + v (v + s u),
//   y(u) = P(u) / Q(u),
//   G_visc = at.G * y(u),
//   r     = low_1.G / at.G > 0,
//   s     = sigma / sigma_low >= 0,
//   sigma = clamp(-at.dG_dP_target * floor / at.G, 0, kDriveFloorSigmaMax),
//   sigma_low = low_1.dG_ddrive * floor / low_1.G > 0.
// Properties (verified symbolically):
//   - y(0) = 0, y'(0) = r  => G_visc(drive) = low.G + O(drive^2) (exact Hagen-
//     Poiseuille as drive -> 0, even when the 1 Pa floor state chokes).
//   - y(1) = 1, y'(1) = s, dy/dr(1) = dy/ds(1) = 0  => G_visc and all five
//     partials match the compressible kernel continuously at drive = floor.
//   - dy/du = (r v^4 + 2(r+s) u v^3 + (r+s^2+s+3) u^2 v^2 + 2(s+1) u^3 v
//             + s u^4) / Q^2 > 0 for all u in [0, 1), r > 0, s >= 0
//     => strictly monotone with 0 <= G_visc <= at.G unconditionally.
//   - dy/dr = u v (Q - P) / Q^2,  dy/ds = u v (u (Q - P) - P) / Q^2.
//   - Retaining ds/dtheta via Schwartz mixed partials (and dh/dsigma on the
//     odd-cubic branch) keeps all five partials exact in the blend interior
//     (0, floor), including cooled exit_total Rayleigh ducts.
//
// When vanishing length (L -> 0) or f_multiplier -> 0 chokes the duct well
// below kFannoFlowDriveFloor, chi = dp_inc(at.G) / floor drops below the exact
// Fanno sonic limit (2 / (gamma + 1))^((gamma + 1) / (gamma - 1)) in
// [0.316, 0.368] (0.3349 for gamma = 1.4). Across the binary octave
// chi in [kFannoLowMachDropLo = 0.125, kFannoLowMachDropHi = 0.25], a C2
// quintic smoothstep w(chi) blends G_visc smoothly into the odd cubic
// G_cub = at.G * h(t, sigma).
FannoChannelFlow apply_sub_floor_blend(const FannoChannelFlow& at, const SigmaDerivs& sig_d,
                                       double Pt0, double Tt0, double Tt_exit,
                                       const std::vector<double>& X, double drive, bool exit_total,
                                       double L, double D, double rough, const std::string& model,
                                       double fmult, const std::vector<std::vector<double>>& dirs,
                                       bool with_derivatives, bool tied_Tt) {
  const double floor = kFannoFlowDriveFloor;
  const double t = drive / floor;
  const double sigma =
      (at.G > 0.0) ? std::clamp(-at.dG_dP_target * floor / at.G, 0.0, kDriveFloorSigmaMax) : 0.5;
  const DriveFloorCubic cubic = drive_floor_cubic(t, sigma);
  const double h = cubic.h;
  const double dh = cubic.dh;
  const double dh_dsigma = 0.5 * t * (t * t - 1.0);
  const bool have_sig_d = with_derivatives && drive > 0.0 && sig_d.ddir.size() == dirs.size();

  if (at.G > 0.0 && model != "fixed" && fmult > kFannoLowMachFmultLo) {
    const LowMachDpAtG dp_at = low_mach_dp_at_G(Pt0, Tt0, Tt_exit, X, at.G, exit_total, L, D, rough,
                                                model, fmult, dirs, with_derivatives, tied_Tt);
    const double chi = dp_at.valid ? (dp_at.dp / floor) : 0.0;
    if (dp_at.valid && chi > kFannoLowMachDropLo) {
      const LowMachSolution low_1 =
          low_mach_duct_flow(Pt0, Tt0, Tt_exit, X, floor, exit_total, L, D, rough, model, fmult,
                             dirs, with_derivatives, tied_Tt);
      if (low_1.valid && low_1.G > 0.0 && low_1.dG_ddrive > 0.0) {
        const LowMachSolution low =
            low_mach_duct_flow(Pt0, Tt0, Tt_exit, X, drive, exit_total, L, D, rough, model, fmult,
                               dirs, with_derivatives, tied_Tt);
        if (low.valid) {
          double w_chi = 1.0;
          double dw_chi_dchi = 0.0;
          if (chi < kFannoLowMachDropHi) {
            const double span = kFannoLowMachDropHi - kFannoLowMachDropLo;
            const double xi = (chi - kFannoLowMachDropLo) / span;
            const double xi2 = xi * xi;
            const double one_m_xi = 1.0 - xi;
            w_chi = xi2 * xi * (10.0 + xi * (-15.0 + 6.0 * xi));
            dw_chi_dchi = 30.0 * xi2 * one_m_xi * one_m_xi / span;
          }
          double w_f = 1.0;
          if (fmult < kFannoLowMachFmultHi) {
            const double span = kFannoLowMachFmultHi - kFannoLowMachFmultLo;
            const double xi = (fmult - kFannoLowMachFmultLo) / span;
            const double xi2 = xi * xi;
            w_f = xi2 * xi * (10.0 + xi * (-15.0 + 6.0 * xi));
          }
          const double w = w_chi * w_f;
          const double dw_dchi = dw_chi_dchi * w_f;

          const double r = low_1.G / at.G;
          const double u = std::clamp(low.G / low_1.G, 0.0, 1.0);
          const double v = 1.0 - u;
          const double sigma_low = low_1.dG_ddrive * floor / low_1.G;
          const double s = sigma / sigma_low;
          const double u2 = u * u;
          const double v2 = v * v;
          const double P = u * (u2 + (r + s) * u * v + r * v2);
          const double Q_m_P = v * (v + s * u);
          const double Q = P + Q_m_P;
          const double inv_Q = 1.0 / Q;
          const double y = P * inv_Q;

          const double G_visc = at.G * y;
          const double G_cub = at.G * h;

          FannoChannelFlow out = at;
          out.choked = false;
          out.G = w * G_visc + (1.0 - w) * G_cub;
          blend_end_states(out, at, Pt0, Tt0, X);
          if (drive == 0.0) {
            out.M_exit_root = 0.0;
          }
          if (!with_derivatives) {
            out.dG_dPt0 = 0.0;
            out.dG_dTt0 = 0.0;
            out.dG_dP_target = 0.0;
            out.dG_dTt_exit = 0.0;
            out.dG_ddir.clear();
            return out;
          }
          const double num_du = r * v2 * v2 + 2.0 * (r + s) * u * v2 * v +
                                (r + s * s + s + 3.0) * u2 * v2 + 2.0 * (s + 1.0) * u2 * u * v +
                                s * u2 * u2;
          const double dy_du = (num_du * inv_Q) * inv_Q;
          const double dy_dr = ((u * v * Q_m_P) * inv_Q) * inv_Q;
          const double dy_ds = ((u * v * (u * Q_m_P - P)) * inv_Q) * inv_Q;
          const double dG_visc_ddrive = at.G * dy_du * (low.dG_ddrive / low_1.G);
          const double dG_cub_ddrive = at.G * dh / floor;
          const double dG_ddrive = w * dG_visc_ddrive + (1.0 - w) * dG_cub_ddrive;

          // Compute d(sigma_low)/dtheta via 2-point central Schwarz mixed
          // partials on low_mach_duct_flow at floor +- 1e-4 Pa (only needed
          // when dy_ds != 0 and sigma > 0; part of the owner-approved #1303
          // internal-FD exception, tracked for exact second-order replacement
          // in #1317).
          SigmaDerivs sig_low_d;
          sig_low_d.ddir.assign(dirs.size(), 0.0);
          if (drive > 0.0 && sigma > 0.0) {
            const double hp_low = 1e-4 * floor;
            const LowMachSolution lp = low_mach_duct_flow(Pt0, Tt0, Tt_exit, X, floor + hp_low,
                                                          exit_total, L, D, rough, model, fmult,
                                                          dirs, true, tied_Tt);
            const LowMachSolution lm = low_mach_duct_flow(Pt0, Tt0, Tt_exit, X, floor - hp_low,
                                                          exit_total, L, D, rough, model, fmult,
                                                          dirs, true, tied_Tt);
            if (lp.valid && lm.valid) {
              auto dsig_l = [&](double d0, double dp_v, double dm_v) {
                const double dg1_dth = (dp_v - dm_v) / (2.0 * hp_low);
                return (floor / low_1.G) * dg1_dth - sigma_low * (d0 / low_1.G);
              };
              sig_low_d.dPt0_fixed = dsig_l(low_1.dG_dPt0_fixed_drive, lp.dG_dPt0_fixed_drive,
                                            lm.dG_dPt0_fixed_drive);
              sig_low_d.dTt0 = dsig_l(low_1.dG_dTt0, lp.dG_dTt0, lm.dG_dTt0);
              sig_low_d.dTt_exit = dsig_l(low_1.dG_dTt_exit, lp.dG_dTt_exit, lm.dG_dTt_exit);
              for (std::size_t i = 0; i < dirs.size(); ++i) {
                sig_low_d.ddir[i] = dsig_l(low_1.dG_ddir[i], lp.dG_ddir[i], lm.dG_ddir[i]);
              }
            }
          }

          auto chain_param = [&](double dG_inc, double dG_inc_1, double dG_comp_1, double dsig_c,
                                 double dsig_l, double ddp_at_dtheta, bool is_Pt0) {
            const double du = (dG_inc - u * dG_inc_1) / low_1.G;
            const double dr = (dG_inc_1 - r * dG_comp_1) / at.G;
            const double ds = (dsig_c - s * dsig_l) / sigma_low;
            const double dG_visc =
                dG_comp_1 * y + at.G * (dy_du * du + dy_dr * dr + dy_ds * ds);
            const double dG_cub = h * dG_comp_1 + at.G * dh_dsigma * dsig_c;
            double dchi = 0.0;
            if (dw_dchi != 0.0) {
              dchi = (dp_at.ddp_dG * dG_comp_1 + ddp_at_dtheta) / floor -
                     (is_Pt0 ? (chi / Pt0) : 0.0);
            }
            return w * dG_visc + (1.0 - w) * dG_cub + dw_dchi * dchi * (G_visc - G_cub);
          };
          out.dG_dP_target = -dG_ddrive;
          const double dG_dPt0_fixed = chain_param(
              low.dG_dPt0_fixed_drive, low_1.dG_dPt0_fixed_drive, at.dG_dPt0 + at.dG_dP_target,
              have_sig_d ? sig_d.dPt0_fixed : 0.0, sig_low_d.dPt0_fixed, 0.0, true);
          out.dG_dPt0 = dG_ddrive + dG_dPt0_fixed;
          out.dG_dTt0 = chain_param(low.dG_dTt0, low_1.dG_dTt0, at.dG_dTt0,
                                    have_sig_d ? sig_d.dTt0 : 0.0, sig_low_d.dTt0, dp_at.ddp_dTt0,
                                    false);
          out.dG_dTt_exit =
              chain_param(low.dG_dTt_exit, low_1.dG_dTt_exit, at.dG_dTt_exit,
                          have_sig_d ? sig_d.dTt_exit : 0.0, sig_low_d.dTt_exit, dp_at.ddp_dTt_exit,
                          false);
          out.dG_ddir.assign(dirs.size(), 0.0);
          for (std::size_t i = 0; i < dirs.size(); ++i) {
            out.dG_ddir[i] = chain_param(low.dG_ddir[i], low_1.dG_ddir[i], at.dG_ddir[i],
                                         have_sig_d ? sig_d.ddir[i] : 0.0, sig_low_d.ddir[i],
                                         dp_at.ddp_ddir[i], false);
          }
          return out;
        }
      }
    }
  }

  // Fallback: odd cubic matching value and slope at the floor (fixed/
  // frictionless ducts or ducts already choked deep below the 1 Pa floor
  // with dp_inc(at.G) / floor <= kFannoLowMachDropLo).
  FannoChannelFlow out = at;
  out.choked = false;
  out.G = at.G * h;
  blend_end_states(out, at, Pt0, Tt0, X);
  if (drive == 0.0) {
    out.M_exit_root = 0.0;  // no root at zero flow: no warm start, as before #1209
  }
  out.dG_dP_target = -at.G * dh / floor;
  out.dG_dPt0 = at.G * dh / floor + h * (at.dG_dPt0 + at.dG_dP_target) +
                (have_sig_d ? at.G * dh_dsigma * sig_d.dPt0_fixed : 0.0);
  out.dG_dTt0 = h * at.dG_dTt0 + (have_sig_d ? at.G * dh_dsigma * sig_d.dTt0 : 0.0);
  out.dG_dTt_exit = h * at.dG_dTt_exit + (have_sig_d ? at.G * dh_dsigma * sig_d.dTt_exit : 0.0);
  for (std::size_t i = 0; i < out.dG_ddir.size(); ++i) {
    out.dG_ddir[i] =
        h * out.dG_ddir[i] + (have_sig_d ? at.G * dh_dsigma * sig_d.ddir[i] : 0.0);
  }
  return out;
}

}  // namespace

FannoChannelFlow fanno_channel_flow(double Pt0, double Tt0, const std::vector<double>& X,
                                    double P_target, bool exit_total, double L, double D,
                                    double roughness, const std::string& friction_model,
                                    double f_multiplier, double M_exit_guess,
                                    const std::vector<std::vector<double>>& dY_directions,
                                    bool with_derivatives) {
  check_duct(L, D);
  check_friction(roughness, f_multiplier);
  FannoChannelFlow out;
  const double drive = Pt0 - P_target;
  static const std::vector<std::vector<double>> kNoDirections;
  const std::vector<std::vector<double>>& dirs = with_derivatives ? dY_directions : kNoDirections;
  // The no-flow branch is for finite states; NaN used to answer G = 0 (#769).
  if (!validation::is_finite(Pt0) || !validation::is_finite(Tt0) ||
      !validation::is_finite(P_target)) {
    throw std::invalid_argument("fanno_channel_flow: Pt0, Tt0 and P_target must be finite");
  }
  // No flow at or below zero drive (the caller reverses the duct for reversed
  // flow). At exactly zero drive the flux's slope is finite (#1209, #1216):
  // only the derivatives need the floor's flow.
  if (!(drive >= 0.0) || !(Pt0 > 0.0) || !(Tt0 > 0.0) || (drive == 0.0 && !with_derivatives)) {
    out.dG_ddir.assign(dirs.size(), 0.0);
    return out;
  }
  FlowProblem pb{Pt0, Tt0, P_target, L, D, roughness, f_multiplier, &X, &friction_model, exit_total,
                 M_exit_guess, &dirs, with_derivatives};
  if (drive >= kFannoFlowDriveFloor) {
    FannoChannelFlow raw = raw_flow(pb);
    raw.M_exit_root = raw.M_exit;
    return raw;
  }
  // Below the floor: evaluate the compressible kernel at kFannoFlowDriveFloor
  // (with derivatives for the C1 handoff slope) and blend smoothly to zero.
  pb.P = Pt0 - kFannoFlowDriveFloor;
  pb.with_derivatives = true;
  const FannoChannelFlow at = raw_flow(pb);
  SigmaDerivs sig_d;
  if (with_derivatives && drive > 0.0) {
    sig_d = compute_floor_sigma_derivs(
        at,
        [&](double d_eval) {
          FlowProblem pb_d = pb;
          pb_d.P = Pt0 - d_eval;
          pb_d.Me_guess = at.M_exit;
          pb_d.dirs = &kNoDirections;
          return raw_flow(pb_d);
        },
        [&](const std::vector<double>& Xk) {
          FlowProblem pb_x = pb;
          pb_x.X = &Xk;
          pb_x.Me_guess = at.M_exit;
          pb_x.dirs = &kNoDirections;
          return raw_flow(pb_x);
        },
        X, dirs);
  }
  return apply_sub_floor_blend(at, sig_d, Pt0, Tt0, Tt0, X, drive, exit_total, L, D, roughness,
                               friction_model, f_multiplier, dirs, with_derivatives, true);
}

// ---------------------------------------------------------------------------
// Fanno-Rayleigh (#551). See fanno_mach.h for the relations.
// ---------------------------------------------------------------------------

namespace {

// Fixed RK4 march on a smooth mesh, its step count FIXED, so Dual4
// differentiates the grid and ODE stages exactly.
//   - Backward sonic march (back_w_inlet), graded toward the exit (#1337):
//       x_i = L (1 - t_i^p * exp(-alpha * (1 - t_i)^p)),  t_i = 1 - i / N,
//       N = kRayleighBackSteps,
//       alpha = ln(1 + lam),  lam = f_ref L / D.
//     The exit is sonic (w_exit = 0), so alpha scales exit steps as
//     (D / f) / N^p to resolve the O(D / f) sonic acceleration layer on
//     arbitrarily long laminar ducts.
//   - Forward march (march_zeta): fwd_grid, set by the end temperatures.
//
// The state marched is the Fanno-regular coordinate w = 1/M^2 - 1 + ln(M^2) >= 0:
// near M = 1, w ~ (1 - M^2)^2 / 2 = zeta / 2 (regular at sonic); at low Mach
// w ~ 1/M^2, linear in x for Fanno friction across arbitrary f L / D, carrying
// full relative precision at low Mach and removing the theta Riccati blow-up.
constexpr int kRayleighSteps = 32;
// Cells per segment of the backward marches (back_march: the exit's RK4 and a
// throat's Radau IIA), which set G* where a throat binds (#1365). At 32 (the
// forward grid's count, which it shared before) the throat root ran 0.8e-7 ..
// 1.7e-7 above LSODA on cold throats: the march's error collects where the
// trajectory crosses narrow, smooth features of dw/dx (the thermo bridge's
// 950-1050 K window, the friction blend at Re 2300 +- 400), and the forward
// onset, which converges onto LSODA, then lay below G*: G stepped as P_target
// crossed the onset. Scan, G* against LSODA on #1396's and #1398's 540 ducts
// (230 throats: median / 95th percentile; all: 95th percentile) and the onset
// jumps on #1418's 39 cold throats whose G* lay above the forward onset
// (max / median):
//   32: 1.8e-8 / 9.3e-7; 7.1e-7; 2.2e-7 / 8.8e-9
//   48: 3.2e-9 / 3.5e-7; 2.9e-7; 2.2e-7 / 2.5e-9
//   64: 9.9e-10 / 1.0e-7; 1.0e-7; 9.0e-8 / 1.5e-9
//   96: 2.9e-10 / 1.6e-8; 4.4e-8; 8.9e-8 / 2.2e-9
//  128: 1.1e-10 / 5.0e-9; 4.4e-8; 8.9e-8 / 2.5e-9
// The jumps level off from 64 (what remains is the forward tau march's own
// onset error, about +-4e-8 at kRayleighTauSteps), and the 95th percentile
// over all ducts reaches its floor at 96 (the exit chokes', which do not move
// with the count); the throats' keeps falling as a fourth-order march's
// should. 96 is the first count with the throats' 95th percentile below the
// jumps' floor. Smart node placement at 32 cells
// was tried and dropped: no placement reached 1e-8 even when it knew the
// features exactly, and mixed placements were erratic (up to 5e-6). Cost on
// one thread, two repeats within 0.3 %: the hylton1983 C3X example 83.0 s at
// 32, 86.3 s at 64, 94.3 s at 96 (same output); G* and the unchoked G on
// #1396/#1398's 540 ducts 78.7 s, 79.6 s, 81.7 s. Bound by
// test_fanno_back_cells_1365 (C-83's G*: 1.1e-8 off LSODA at 96, 3.9e-8 at 64,
// 1.7e-7 at 32).
constexpr int kRayleighBackSteps = 96;
constexpr double kRayleighGrading = 3.0;
// The forward grid (#1387, after #1381 and #1357) depends on the duct's two
// end temperatures only. In t = (1 - x / L)^(1/3) its nodes divide equally
//   M = (1 - t^3)                                          length
//     + H (sqrt(y^2 + d^2) - d), y = ln(Tt / Tt0)          temperature
//     + E (1 - ln(1 + a t) / ln(1 + a))                    sonic exit
//     + J sum_b |S_b(Tt) - S_b(Tt0)|                       cp's breakpoints
// with S_b(T) = tanh((T - T_b) / (c T_b)) / 2 at each cp_breakpoints() T_b.
//
// Exit term: at a sonic exit w ~ xi + O(xi^1.5), xi = 1 - x / L. RK4's error
// on cells graded xi = t^p goes as k^(1.5 p - 5) N^(-1.5 p) at the k-th cell
// from the exit, so fourth order needs p > 8/3: p = 3, the variable t. The
// logarithm is t^3 grading for a t < 1 and equal cells per decade of xi above.
//
// Breakpoint term: cp/R is bridged over 950 .. 1050 K (C2, its higher
// derivatives jump at both ends), a window one cell of a strongly heated
// duct can span. Ducts that cross it held nearly all of the error left on
// #1381's grid: at 0.9 G* p95 3.9e-6 Pt0 over 94 heated ducts that cross it,
// 1.9e-8 over 31 that stay below. Where a cell straddles one of the window's
// ends its error still moves with its place: a wave of the exit pressure in
// Tt0 of ~1e-12 Pt0, on every grid tried (#1391). The grid follows Tt; the
// static T that cp is read at lags it by up to 17 % near M = 1, which the
// scans below include.
//
// Scans, one constant at a time from the values here. Metrics, against LSODA
// (rtol 1e-11): P_exit / Pt0 at 0.9 G* and the exit chokes' G*, both p95 / max
// over 201 ducts heated 1.2-4x (#1357's sample); G* over #1361's 1047 F1 exit
// chokes, max; worst |P_exit| / Pt0 at 0.1-0.7 G* on eight F1 ducts. #1381's grid:
// 2.5e-6 / 7.1e-6, 4.5e-6 / 7.4e-6, 1.5e-6, 1.2e-8.
//             P_exit, 0.9 G*      G*, heated          G*, F1   mid flux
//   here      4.5e-8 / 6.7e-8     1.6e-7 / 3.0e-7     1.3e-7   5.5e-9
//   H 0       6.5e-7 / 1.8e-6     5.9e-7 / 1.6e-6     1.0e-7   4.0e-9
//   H 1       8.1e-8 / 1.4e-7     1.7e-7 / 2.5e-7     1.2e-7   4.7e-9
//   H 4       3.6e-8 / 6.9e-8     2.5e-7 / 6.3e-7     1.5e-7   5.1e-9
//   H 8       4.3e-8 / 5.5e-8     5.9e-7 / 1.8e-6     2.4e-7   5.3e-9
//   E 1       1.8e-8 / 3.6e-8     2.0e-6 / 5.3e-6     1.5e-6   1.8e-9
//   E 2       2.2e-8 / 3.4e-8     5.0e-7 / 1.2e-6     3.9e-7   2.4e-9
//   E 8       1.0e-7 / 2.1e-7     1.3e-7 / 2.3e-7     6.4e-8   1.8e-8
//   E 16      2.4e-7 / 5.5e-7     2.0e-7 / 4.5e-7     1.0e-7   8.6e-8
//   J 0       1.9e-6 / 3.2e-6     1.3e-6 / 2.1e-6     1.6e-7   3.6e-8
//   J 0.5     9.1e-8 / 2.0e-7     1.3e-7 / 2.2e-7     7.5e-8   2.2e-8
//   J 2       6.5e-8 / 1.1e-7     3.4e-7 / 5.8e-7     3.0e-7   7.3e-10
//   J 4       2.1e-7 / 3.4e-7     1.1e-6 / 1.6e-6     1.1e-6   2.1e-9
//   c 0.0125  4.6e-7 / 8.4e-7     4.3e-7 / 8.1e-7     3.2e-7   3.8e-8
//   c 0.025   8.8e-8 / 1.7e-7     1.9e-7 / 3.2e-7     1.3e-7   1.1e-8
//   c 0.1     5.8e-8 / 9.6e-8     1.6e-7 / 2.7e-7     1.2e-7   1.3e-8
//   c 0.2     1.4e-7 / 2.5e-7     1.8e-7 / 2.9e-7     1.1e-7   1.8e-8
//   a 0.5     2.8e-8 / 6.5e-8     2.3e-7 / 6.6e-7     1.9e-7   7.0e-9
//   a 8       4.5e-8 / 7.5e-8     1.9e-7 / 2.8e-7     1.5e-7   5.9e-9
//   a 64      5.4e-8 / 1.3e-7     4.6e-7 / 6.5e-7     4.2e-7   3.7e-9
// E and J trade the choke against mid flux (the cells each gets); the others
// are flat about their values. The rows were run on the difference w - w0;
// with the ratio that replaced it (kZeroFlowOffset, #1395) the first pair here
// is 2.3e-8 / 6.3e-8 and the others are as listed. d is flat 1e-5 .. 1e-2; 0.1 takes the first pair to
// 7.4e-8 / 3.4e-7. Every row keeps #1373's 2 Pa root within 1.03e-4 of
// LSODA's G. test_fanno_forward_grid_1387 fails at H 0 and 8, E 1 and 16,
// J 0 and 4, c 0.0125, a 64 and d 0.1.
constexpr double kFwdGridHeat = 2.0;         // H
constexpr double kFwdGridHeatSmooth = 1e-3;  // d
constexpr double kFwdGridExit = 4.0;         // E
constexpr double kFwdGridExitStretch = 4.0;  // a
constexpr double kFwdGridJoin = 1.0;         // J
constexpr double kFwdGridJoinWidth = 0.05;   // c, the bridges' half width
// Width in log G to which the cold scan locates the largest flux the march
// carries subsonically (rayleigh_raw_flow, #1161): well inside the gap
// between the march's own sonic point and the choke relation's flux (~3e-7
// on main's 32-step grid, a few 1e-9 on tau's, #1374).
constexpr double kRayleighSubsonicEndTol = 1e-12;
// subsonic_end bisects for good once this many steps in a row have not halved
// its bracket (#1379). zeta_min is a step at the subsonic edge next to a
// throat's choke (+2.7e-5 below, -6.4e-3 above on #1379's duct A), where
// Illinois gains nothing and alternating it with bisection took 62-87 marches
// per search, ~40 % of a near-throat call; next to an exit choke it is smooth
// and Illinois's first steps often do not halve either. Scanned 2, 3, 4, 5, 6,
// 8 and never (main), CPU time on one core: #1379's ducts A-C 0.31-0.38 s per
// call at 2-5 (0.75, 0.68, 0.79 on main), 0.35-0.51 at 6, 0.39-0.46 at 8;
// #1396/#1398's 2528 cooled near-choke points 118, 123, 124, 126, 145, 148 s
// (184); the C3X replay sample 35.5 s at 2, 26.8 at 3, 25.8-26.2 from 4 (26.0),
// bit for bit main's from 5 on. 5 is the end of the plateau that keeps the
// replay unchanged. Roots are the same to 1.3e-14 at every count (one cooled
// to 0.0014 Tt0 changed root class at 4 inside its own onset band); no test
// pins the count, which changes only the cost.
constexpr int kRayleighSubsonicEndPoor = 5;
// A flux counts as carried subsonically while the march's zeta_min exceeds
// this (rayleigh_raw_flow, #1161). On a static-pressure exit the fluxes this
// excludes (within ~1e-10 of the march's sonic flux) span 0.1-8 Pa of drive
// below the choke (1e-6 to 5e-6 of it), now reported choked; on a
// total-pressure exit at most 1e-5 Pa. G there is within 3e-7 of Gc either way.
constexpr double kRayleighZetaFloor = 1e-10;
// zeta_min below which a polished root is checked against G* (settle in
// rayleigh_raw_flow): tau's march can stay subsonic a little above a
// throat's backward G* (#1365), and a root there is the choke at G*. An exit
// choke's G* is tau's own onset since #1374, so no root lies above it there
// (in kRayleighExitGate's band G* falls short of the onset by at most its
// offset from the backward root), and the check runs only where a throat can
// bind (N rises through zero at the root) or that gate is not fully open. The
// check costs tau's own G* search, so it runs only near the onset. Over
// #1361's F1-F7 and review round 2's ducts, 425 polished roots fall above
// G* (up to 6.7e-8 in log G); their zeta_min is at most 3.0e-4
// (plus-minus-plus; zeta ~ sqrt(dG) near the onset). A threshold of 1e-4
// missed it (onset jump 2.4e-7; below 1e-14 checked, test_fanno_tau_march_1363);
// 1e-2 is 33x above the largest, about 1000x in dG. Scanned 0, 1e-8, 1e-6,
// 1e-4, 1e-2 on F2-F7 and the C++ tests (#1372): at 1e-8 and 0 #1161's
// static choking drive is 42-45 Pa off (bound 0.1 Pa).
constexpr double kRayleighSettleZeta = 1e-2;
// A cooled duct's excess can fall through zero and rise again inside one
// ln-2 bracket of the cold scan (#1167; see rayleigh_raw_flow). Its slope at
// a bracket end is a backward difference over this step in log G (0.1% of
// the flux: far above the march's rounding, small against a bracket); a
// minimum is searched to kRayleighDipTol (plus 1.5e-8 relative) in its
// coordinate. The last bracket, which ends at the march's sonic flux, is
// sampled at fluxes 4^-j of that end below it, j = First..Last (6% down to
// 2e-10 of the flux).
constexpr double kRayleighSlopeStep = 1e-3;
// A scan of a narrow range (the polish's, 2e-4 to 0.1 wide in log G) takes its
// slopes over 1 / kRayleighSlopeParts of it instead: over 1e-3 they reach past
// the range, and its halving ran on to the last level (#1397). Scan on 1085
// cooled ducts, mean ms per call and the slowest: 53.7 and 2.1 s at 1e-3; 52.5,
// 51.5, 50.6, 49.9, 49.9, 49.7 at 2, 4, 16, 64, 256, 1024 parts, 0.9 s at 16
// and 0.3 s from 64; 49.2 without a scan. The roots are the same to 5e-11 at
// all of them, so no test pins it.
constexpr double kRayleighSlopeParts = 64.0;
constexpr double kRayleighDipTol = 1e-10;
// A dip of the search's grid whose minimum stays above zero by less than this
// (times Pt0) is minimised again on the tau march after the search, and a fall
// there sends the search to tau (#1402): the grid's peak of a fold in the
// needed drive can lie up to 1.4e-7 Pt0 below tau's, and for a drive between
// the two the grid sees no first fall. Dips in log G and in the last bracket's
// u are both kept. Scan on the 2824 drives of #1397's fold set and the tests'
// drives 1e-8 to 1e-10 Pt0 below tau's own peak: the set's 4 later-fall
// results move to the first fall, 2 of them at 1e-8, 3 at 3e-8, all from 1e-7;
// the tests' last-bracket and syngas ducts pass from 1e-7, the H2/N2 duct from
// 1.5e-7; no other result changes, up to 1e-4. Mean ms per call on the set's
// fold drives 16.47 without, 16.68, 16.67, 16.84 and 17.30 at 1e-7, 1e-6, 1e-5
// and 1e-4; its ordinary cooled ducts unchanged (15.6-15.7). A hit costs a tau
// search (75 against 31 ms on #1402's duct).
constexpr double kRayleighNearMiss = 1e-6;
constexpr int kRayleighEndGridFirst = 2;
constexpr int kRayleighEndGridLast = 16;
// The polish's bracket (kRayleighPolishBracket) widens only while its half-width
// in log G is below this: a wider one could hold a cooled duct's later fall.
constexpr double kRayleighPolishTurnSpan = 0.05;
// Half-width of a warm bracket, as a fraction of the guess. On a cooled duct it
// is the only one tried (#1227): a fold that fits inside the bracket is seen by
// no scan, and widening it 8x to 0.8 % and 6.4 % let Brent take the later fall.
// Every cooled warm call scans all fluxes below its bracket anyway, so the cold
// scan costs little more. Scan of the widest bracket allowed (0.1, 0.8, 6.4 %)
// on 814 drives in fold bands, guesses up to 4 % off: 0, 0, 9 wrong of 6512.
// Ducts tuned to it break 0.8 % as well (128 of 280 calls). Cost on 218 random
// cooled ducts: the same for a guess within 0.1 %, 54 against 46-50 ms per call
// beyond.
constexpr double kRayleighWarmBracket = 1e-3;
// Half-width in log G of the first polish bracket around main's root
// (rayleigh_raw_flow), widened 8x while it does not hold tau's; main's root is
// within 1e-5 of tau's on #1361's harness. Scan (margin 0.2): G, tangents and
// onset jumps are the same from 1e-7 to 5e-2 (G to 2.5e-12, near-onset dG/dP
// to 1.5e-8), so only the cost moves: tau marches on F2-F7 268k, 253k, 244k,
// 261k, 321k, 376k at 1e-7, 1e-6, 3e-6, 1e-5, 1e-4, 1e-3, and on F1 46.2k,
// 46.9k, 45.1k, 49.1k, 53.1k at 1e-6 .. 1e-3. Flat over 1e-6 .. 1e-5: a
// narrower first bracket misses more often and widens, a wider one costs
// Brent and the edge bisection more. No result pins it, so no test does.
// 1e-4 is held above that plateau because 3e-6 moves the roots' last digits
// and flips two tangent tests whose difference references are noisier than
// their bounds (1.7e-8 against 1e-8 in test_fanno_rayleigh_tangents_1276's
// cooled case, on main too; 1.4e-7 against 1.2e-7 in
// test_fanno_sonic_throat_1334's fade case; #1371), not because a tangent is
// off. In sigma (#1372, scanned at kappa 0.2) the same holds: at 1e-6,
// 1e-4, 1e-3 F2-F7 agrees to 3.7e-9 at tau marches 744k, 932k, 1.25M, and
// at 1e-6 and 3e-6 the fade case's composition tangent is 2.6e-7 off its
// reference (allowance 1.4e-7).
constexpr double kRayleighPolishBracket = 1e-4;
// Main's choke counts as clear of the onset where its excess at the top of
// its subsonic range is above this fraction of Pt0: the polish then only
// re-solves G* on tau. Main's and tau's signs there differ only below
// 1.6e-4 Pt0 (107 onset calls on #1361's F2-F7). Scan on F2-F7 (margins 0,
// 1e-5, 1e-4, 2e-4, 1e-3, 1e-2, 5e-2, 0.1, 0.2, 0.5 against no gate): G,
// tangents and onset jumps are the ungated polish's from 2e-4 up; at 1e-4
// F6-17's onset jump is 2.0e-7 (3.3e-8 on the plateau), at 0 F6-20's 1.06e-6.
// In sigma (#1372, scanned at kappa 0.2; margins 0, 1e-4, 2e-4, 0.2, 0.5):
// F6-17's jump 9.4e-7, 1.2e-7, then 8.9e-16 from 2e-4 up (the settle rule
// takes the rest), long's 4.4e-8 at 0 and 0 above; at 0 F6-20 fails #1361's
// bound; F2-F7 is the same from 1e-4 up, tau marches 885k at 2e-4, 932k at
// 0.2, 989k at 0.5.
// Above 2e-4 only the cost moves (tau marches 311k at 2e-4, 321k at 0.2,
// 357k at 0.5, 478k ungated). 0.2 is above the largest gap between main's and
// tau's excesses at the same flux (0.088 Pt0, both positive): a duct off the
// harness would have to differ from main by more than any harness duct does
// before the gate could take a choke tau does not have. Pinned by
// test_fanno_tau_march_1363 (the onset jumps of F6-17 and long).
constexpr double kRayleighChokedMargin = 0.2;
// The march's exit pressure rounds. Over 21 fluxes 1e-9 apart in log G (1e-4
// of the distance to the choke nearer it), its scatter about a quartic, the
// same at a tenth of that spacing (so not truncation), is at most 7e-14 Pt0
// plus 6.2e-14 of the local slope |dE/dlog G| (7749 samples of the rsweep
// and #1225 review generators, 1e-4 Gc to 3e-8 below the choke): 2e-14 Pt0
// typical and up to 6.6e-14 Pt0 below 0.5 Gc and on the fold dips of #1221,
// growing with the slope toward the choke (to 1.7e-9 Pt0 within 1e-6 of it).
// An excess within kRayleighExcessNoise Pt0 of zero has no sign to read, so a
// cooled duct's warm bracket is taken only where both its ends are clear of
// it (#1221). The slope term exceeds the constant only within ~1e-13 in log G
// of a crossing; exact placements there, near the choke, found no miss.
constexpr double kRayleighExcessNoise = 1e-13;
// The Hermite test's derivative quadratic is treated as linear when its t^2
// coefficient is below this fraction of the others (rounding, not a turn).
constexpr double kRayleighHermiteDegenerate = 1e-14;
// The minimiser starts at the cubic's minimum, kept this fraction of the
// window away from its ends.
constexpr double kRayleighDipStartMargin = 0.05;
// Iteration cap of the minimiser (it converges in ~20-40).
constexpr int kRayleighDipMaxIter = 200;
// A cooled bracket that can hold a fall and rise of the excess is halved, and
// each half given the Hermite test (#1190, #1206). A half is halved again where
// its cubic cannot rule such a fold out (#1392). Halving once and trusting the
// cubics stepped over folds shallower than their error, and more equal parts
// only moved which ones (3 and 4 parts missed as many, 8 cost +37 % per cold
// call).
//
// The error is read at the parent's middle. On [0, 1] the parent's cubic is off
// by t^2 (1 - t)^2 (c0 + c1 (t - 1/2) + ...): the excess there gives the even
// part, its largest value c0 / 16, and the slope there the odd part, whose
// largest value is kRayleighFoldOdd c1 / 16. Both are needed: where the error
// changes sign at the middle, the even part alone put a half's error at 0.01 Pa
// that was 6.2 Pa, and its fold was skipped. The sum of the two bounds these two
// terms, not the higher ones; a half's error is 1/16 of it (fourth order), and
// within kRayleighFoldSafety times that the half's cubic must not reach zero
// without clearly falling.
//
// Scan: first falls missed against a reference that uses the march alone, over
// 2336 drives in the fold bands of cooled ducts (folds from 4e-5 of the drive
// deep, seven gases, four friction models), each with the bracket grid
// shifted to ten phases:
//   safety            0     4    8   16   32   128
//   sum             1331   167   21    0    0    0
//   even part only                   75
//   ms per call           54.2 54.3 54.6 54.8  55.7
// Safety 0, halving once, costs 3 % less than 32.
// (two more drives, within 1e-7 Pt0 of their fold's peak, missed at every value:
// the polish, fixed in #1397.) Depth: 4 misses 26 drives of 73 on the worst ducts, 5 to
// 20 none; it is only a stop. test_fanno_rayleigh_shallow_fold_1392 fails at a
// safety of 4, a depth of 4 and without the odd part.
constexpr double kRayleighFoldSafety = 32.0;
constexpr int kRayleighFoldDepth = 8;
// max of 16 t^2 (1 - t)^2 (t - 1/2) on [0, 1]: 0.16 sqrt(0.8) at t = 1/2 +
// sqrt(0.05).
constexpr double kRayleighFoldOdd = 0.14310835055998652;
// Intervals at whose ends a half's cubic is read for that test. 2 to 64 give the
// same results and cost on the scan above, so no test pins it.
constexpr int kRayleighFoldSamples = 8;
// The slope of the even error's form 16 t^2 (1 - t)^2 is at most this (16 / (3
// sqrt 3)) times its largest value; the odd form's reaches 7.0 times its own
// (1 / kRayleighFoldOdd, at the middle), which kRayleighFoldSafety covers.
constexpr double kRayleighFoldErrorSlope = 3.0792014356780038;
// A cooled interior bracket whose ends are both positive and whose Hermite
// test shows no turn is walked in the same halves (#1206): a dip of the
// excess below zero narrower than the bracket, near one end of it, leaves the
// ends' values and slopes looking monotone. The gate is a cost filter, not a
// bound: the walk is skipped while |N| (N = drive - F, the needed drive)
// stays below kRayleighBothGate of the drive at both ends. Where N is
// non-negative and rises at most as G^2 (turbulent friction) over a ln-2
// bracket it grows at most 4x, so it cannot reach the drive inside one from
// below a quarter of it. A duct with a second fold after a negative valley
// breaks that (N rises from below zero through the dip): there the walk is
// skipped and the whole bracket's Hermite test is what catches the dip.
// Measured on the dense needed-drive grids of 6000 rsweep ducts (about 70 %
// cooled): of the 27173 (fold, drive) pairs whose dip is narrower than a
// bracket, every bracket that holds the dip has max |N| at its ends >= 0.74
// of the drive. The #1225 review's strongly cooled generator has 101 pairs
// below 0.25 (down to 5e-4 of the drive) in 21 of 800 ducts; their dips are
// wide enough for the whole-bracket test, and gate 0 gives the same results
// there (0 misses over 31794 warm calls). Over 9200 cooled cold and
// 149k warm calls of those ducts (and 6400 more calls placed in their
// fold bands) the walk costs +4.3-4.7 marches per cooled cold call (+8-9
// %, from 51-53); walking every both-positive bracket (gate 0, +19-20) or in
// four parts (+10-11) finds no more first falls.
constexpr double kRayleighBothGate = 0.25;

// Brent's minimiser (golden section with parabolic steps) of fn on (a, b)
// from x0 inside it, stopped as soon as fn reads <= 0: returns that point,
// or NaN if the minimum it converges to (to abs_tol + 1.5e-8 |x|) stays
// positive.
template <typename Fn>
double brent_min_to_zero(const Fn& fn, double a, double b, double x0, double abs_tol) {
  constexpr double kCGold = 0.3819660112501051;  // (3 - sqrt(5)) / 2
  constexpr double kSqrtEps = 1.5e-8;
  double x = (x0 > a && x0 < b) ? x0 : a + kCGold * (b - a);
  double fx = fn(x);
  if (fx <= 0.0) {
    return x;
  }
  double w = x, v = x, fw = fx, fv = fx;
  double d = 0.0, e = 0.0;
  for (int it = 0; it < kRayleighDipMaxIter; ++it) {
    const double xm = 0.5 * (a + b);
    const double tol1 = abs_tol + kSqrtEps * std::abs(x);
    const double tol2 = 2.0 * tol1;
    if (std::abs(x - xm) <= tol2 - 0.5 * (b - a)) {
      break;
    }
    bool golden = true;
    if (std::abs(e) > tol1) {
      const double r = (x - w) * (fx - fv);
      double q = (x - v) * (fx - fw);
      double p = (x - v) * q - (x - w) * r;
      q = 2.0 * (q - r);
      if (q > 0.0) {
        p = -p;
      } else {
        q = -q;
      }
      const double e_prev = e;
      e = d;
      if (std::abs(p) < std::abs(0.5 * q * e_prev) && p > q * (a - x) && p < q * (b - x)) {
        d = p / q;
        const double u = x + d;
        if (u - a < tol2 || b - u < tol2) {
          d = (xm >= x) ? tol1 : -tol1;
        }
        golden = false;
      }
    }
    if (golden) {
      e = (x >= xm) ? a - x : b - x;
      d = kCGold * e;
    }
    const double u = (std::abs(d) >= tol1) ? x + d : x + ((d >= 0.0) ? tol1 : -tol1);
    const double fu = fn(u);
    if (fu <= 0.0) {
      return u;
    }
    if (fu <= fx) {
      if (u >= x) {
        a = x;
      } else {
        b = x;
      }
      v = w;
      fv = fw;
      w = x;
      fw = fx;
      x = u;
      fx = fu;
    } else {
      if (u < x) {
        a = u;
      } else {
        b = u;
      }
      if (fu <= fw || w == x) {
        v = w;
        fv = fw;
        w = u;
        fw = fu;
      } else if (fu <= fv || v == x || v == w) {
        v = u;
        fv = fu;
      }
    }
  }
  return std::nan("");
}

struct RayleighDuct {
  double G, Tt0, Tt_exit, L, D, rough, fmult;
  const std::vector<double>* X;
  const std::string* model;
  // The march's last static T: the next stage's Newton start (a cost, not a
  // result: see static_T).
  mutable double T_hint = -1.0;
};

// Forward-mode discrete tangent of the fixed 32-step RK4 march (#1276).
// Single DualN<4> instantiation across the unchoked, kExit and kThroat paths:
//   seed 0: G,  seed 1: Pt0,  seed 2: Tt0,  seed 3: Tt_exit.
using Dual4 = solver::DualN<4>;

Dual4 lift_dual(double val, double slope, const Dual4& arg) {
  Dual4 r;
  r.v = val;
  for (int i = 0; i < 4; ++i) {
    r.d[i] = slope * arg.d[i];
  }
  return r;
}

// The value, a lift and a constant over double and DualN<N>, so one march
// serves the primal, the Dual4 tangent and the composition tangent (#1334).
inline double val_of(double x) { return x; }
template <int N>
double val_of(const solver::DualN<N>& x) {
  return x.v;
}
inline double lift_any(double val, double, double) { return val; }
template <int N>
solver::DualN<N> lift_any(double val, double slope, const solver::DualN<N>& arg) {
  solver::DualN<N> r = solver::DualN<N>::constant(val);
  for (int i = 0; i < N; ++i) {
    r.d[i] = slope * arg.d[i];
  }
  return r;
}
template <typename S>
S const_of(double v) {
  if constexpr (std::is_same_v<S, double>) {
    return v;
  } else {
    return S::constant(v);
  }
}

// Fanno-regular Mach coordinate w(M^2) = 1/M^2 - 1 + ln(M^2) >= 0 (#1337).
// Near M = 1 (eps = 1 - M^2 -> 0+): w = eps^2/2 + 2 eps^3/3 + 3 eps^4/4 + ...
// (~ zeta / 2), regular at sonic; at low Mach w ~ 1/M^2, linear in x for Fanno
// flow across arbitrary f L / D (removing the Riccati blow-up that caused
// backward theta-RK4 to overshoot below zero on long laminar ducts).
double w_of_mach2(double M2) {
  const double eps = 1.0 - M2;
  if (!(eps > 0.0)) {
    return 0.0;
  }
  if (eps < 1e-4) {
    return eps * eps *
           (0.5 + eps * (2.0 / 3.0 + eps * (0.75 + eps * (0.8 + eps * (5.0 / 6.0)))));
  }
  return eps / M2 + std::log(M2);
}

// Solve d - ln(1 + d) = w for d = 1/M^2 - 1 > 0 (w > 0). Convex and monotone
// for d > 0: Newton converges to machine precision in 2-5 iterations across all
// positive doubles without cancellation as w -> 0+ or w -> infinity.
double d_of_w(double w) {
  double dv = 0.0;
  if (w < 1e-4) {
    const double s = std::sqrt(2.0 * w);
    dv = s * (1.0 + s * (1.0 / 3.0 + s / 36.0));
  } else {
    dv = w + std::log(w + 1.0 + std::log(w + 2.0));
  }
  for (int it = 0; it < 12; ++it) {
    const double fv =
        (dv < 1e-3)
            ? (dv * dv * (0.5 - dv * (1.0 / 3.0 - dv * (0.25 - dv * (0.2 - dv / 6.0)))) - w)
            : (dv - std::log1p(dv) - w);
    const double fp = dv / (1.0 + dv);
    const double step = fv / fp;
    dv -= step;
    if (std::abs(step) <= 1e-15 * dv) {
      break;
    }
  }
  return dv;
}

// M^2 from w; w <= 0 (a probe past sonic) is evaluated at M = 1, so the march
// -- and the choke test -- continue smoothly through it.
double mach2_of_w(double w) {
  if (!(w > 0.0)) {
    return 1.0;
  }
  return 1.0 / (1.0 + d_of_w(w));
}

// M^2(w) with exact derivative d(M^2)/dw = -1 / (d (1 + d)), where d = 1/M^2 - 1.
// For w <= 0 (including the sonic start w = Dual4::constant(0.0) of
// back_w_inlet_dual), returns Dual4::constant(1.0) without 0 * inf = NaN.
Dual4 mach2_of_w_dual(const Dual4& w) {
  if (!(w.v > 0.0)) {
    return Dual4::constant(1.0);
  }
  const double dv = d_of_w(w.v);
  const double inv_M2 = 1.0 + dv;
  return lift_dual(1.0 / inv_M2, -1.0 / (dv * inv_M2), w);
}

// zeta = (1 - M^2)^2 = (d / (1 + d))^2 for w > 0, extended C1 across w = 0 as
// 2 w for w <= 0 (matching zeta(0+) = 0 and dzeta/dw(0+) = 2).
double zeta_of_w(double w) {
  if (!(w > 0.0)) {
    return 2.0 * w;
  }
  const double dv = d_of_w(w);
  const double r = dv / (1.0 + dv);
  return r * r;
}

// The signed sonic coordinate sigma = +-sqrt(2 w): + subsonic, - supersonic
// (#1363). M^2 is analytic in sigma through M = 1, where it is not in w
// (1/M^2 - 1 ~ sqrt(2 w)), so dw/dx is smooth in sigma across the sonic line.
// d = 1/M^2 - 1 solves d - ln(1 + d) = sigma^2 / 2 with the sign of sigma;
// near 0, d = sigma + sigma^2/3 + sigma^3/36 - sigma^4/270 + ...
double d_of_sigma(double sg) {
  if (sg > 0.0) {
    return d_of_w(0.5 * sg * sg);
  }
  if (!(sg < 0.0)) {
    return 0.0;
  }
  const double wp = 0.5 * sg * sg;
  double dv = (sg > -1e-2) ? sg * (1.0 + sg * (1.0 / 3.0 + sg * (1.0 / 36.0 - sg / 270.0)))
                           : -1.0 + std::exp(-1.0 - wp);
  if (!(dv > -1.0 && dv < 0.0)) {
    dv = -1.0 + std::exp(-1.0 - wp);
  }
  for (int it = 0; it < 60; ++it) {
    const double fv =
        (dv > -1e-3)
            ? (dv * dv * (0.5 - dv * (1.0 / 3.0 - dv * (0.25 - dv * (0.2 - dv / 6.0)))) - wp)
            : (dv - std::log1p(dv) - wp);
    const double fp = dv / (1.0 + dv);
    double nd = dv - fv / fp;
    if (!(nd > -1.0)) {
      nd = 0.5 * (dv - 1.0);
    }
    if (!(nd < 0.0)) {
      nd = 0.5 * dv;
    }
    const double step = dv - nd;
    dv = nd;
    if (std::abs(step) <= 1e-15 * std::abs(dv)) {
      break;
    }
  }
  return dv;
}

// (M^2, 1/M^2) at sigma with their tangents: dd/dsigma = (1 + d) sigma / d.
template <typename S>
std::pair<S, S> mach2_of_sigma(const S& sg) {
  const double sv = val_of(sg);
  const double dv = d_of_sigma(sv);
  const double ratio = (dv != 0.0) ? sv / dv : 1.0;
  const double inv_v = 1.0 + dv;
  return {lift_any(1.0 / inv_v, -ratio / inv_v, sg), lift_any(inv_v, inv_v * ratio, sg)};
}

// Dimensionless friction length lam = f_ref L / D evaluated at exit stagnation
// temperature (ideal-gas viscosity is pressure-independent; Pt0 is passed for
// consistency with choked_flux_scale).
template <typename Scalar>
Scalar rayleigh_friction_length(const RayleighDuct& d, const Scalar& G_val, const Scalar& Tte_val,
                                double Pt0) {
  constexpr bool kIsDual = !std::is_same_v<Scalar, double>;
  if (*d.model == "fixed") {
    const double lam = std::max(d.fmult, 0.0) * d.L / d.D;
    if constexpr (kIsDual) {
      return Dual4::constant(lam);
    } else {
      return lam;
    }
  }
  if (!(d.fmult > 0.0)) {
    if constexpr (kIsDual) {
      return Dual4::constant(0.0);
    } else {
      return 0.0;
    }
  }
  const std::vector<double>& X = *d.X;
  if constexpr (kIsDual) {
    const TransportDerivatives tr = transport_and_dT(Tte_val.v, Pt0, X);
    const Dual4 mu = lift_dual(tr.mu, tr.dmu_dT, Tte_val);
    const Dual4 Re = G_val * d.D / mu;
    const auto [f0, df_dRe] = solver::friction_and_jacobian(*d.model, Re.v, d.rough / d.D).result;
    const Dual4 f_ref = lift_dual(f0 * d.fmult, df_dRe * d.fmult, Re);
    return f_ref * (d.L / d.D);
  } else {
    const double mu = viscosity(Tte_val, Pt0, X);
    const double f_ref = friction(G_val * d.D / mu, d.rough / d.D, *d.model, d.fmult);
    return f_ref * d.L / d.D;
  }
}

// Backward-march stretching exponent (sonic exit, w_exit = 0):
//   alpha = ln(1 + f_ref L / D).
template <typename Scalar>
Scalar rayleigh_grid_alpha_back(const RayleighDuct& d, const Scalar& G_val, const Scalar& Tte_val,
                                double Pt0) {
  constexpr bool kIsDual = !std::is_same_v<Scalar, double>;
  const Scalar lam = rayleigh_friction_length<Scalar>(d, G_val, Tte_val, Pt0);
  if constexpr (kIsDual) {
    return lift_dual(std::log1p(lam.v), 1.0 / (1.0 + lam.v), lam);
  } else {
    return std::log1p(lam);
  }
}

template <typename Scalar>
Scalar rayleigh_node_x(int i, double L, const Scalar& alpha) {
  constexpr bool kIsDual = !std::is_same_v<Scalar, double>;
  const double t = 1.0 - static_cast<double>(i) / kRayleighBackSteps;
  const double s = 1.0 - t;
  const double tp = std::pow(t, kRayleighGrading);
  const double sp = std::pow(s, kRayleighGrading);
  if constexpr (kIsDual) {
    const double e = std::exp(-alpha.v * sp);
    const Scalar frac = lift_any(tp * e, -tp * sp * e, alpha);
    return L * (1.0 - frac);
  } else {
    return L * (1.0 - tp * std::exp(-alpha * sp));
  }
}

// Node i of the backward march's two-ended grid on [0, xs] (design v2 B):
// s = (1 - cos(pi u)) / 2, x = xs (1 - (1 - s)^2 exp(-alpha s^2)), fine at
// both the inlet and the throat. The one-ended rayleigh_node_x mapped onto
// [0, xs] left its coarsest steps at the inlet, where a cooled duct's
// trajectory can dip near w = 0: RK4 stages overshot the sonic clamp there
// and G* sawtoothed by up to 1e-4 against LSODA (#1360, Gemini's bug 4).
template <typename S>
S two_ended_node(int i, const S& a, const S& b, const S& alpha) {
  const double u = static_cast<double>(i) / kRayleighBackSteps;
  const double s = 0.5 * (1.0 - std::cos(M_PI * u));
  const double q = (1.0 - s) * (1.0 - s);
  const double s2 = s * s;
  const double e = std::exp(-val_of(alpha) * s2);
  return a + (b - a) * (1.0 - lift_any(q * e, -s2 * q * e, alpha));
}

// rayleigh_node_x on [0, len] with len in the caller's scalar.
template <typename S>
S one_ended_node(int i, const S& len, const S& alpha) {
  const double t = 1.0 - static_cast<double>(i) / kRayleighBackSteps;
  const double s = 1.0 - t;
  const double tp = std::pow(t, kRayleighGrading);
  const double sp = std::pow(s, kRayleighGrading);
  const double e = std::exp(-val_of(alpha) * sp);
  return len * (1.0 - lift_any(tp * e, -tp * sp * e, alpha));
}

// Single-source dw/dx = -((1 - M^2) / M^4) d(M^2)/dx templated over Scalar
// (double for primal marches, Dual4 for exact forward-mode discrete tangents).
// Both (1 - M^2) and M^4 cancel identically, leaving
//   dw/dx = -(2 k / (a cv)) [f a / (2 D) + (C / M) dTt/dx],
// whose friction term is -(k / cv) (f / D) -- O(1) across all subsonic Mach.
// dw/dx at a given (M^2, 1/M^2), the march's right-hand side for both of
// its Mach coordinates (w and sigma).
template <typename Scalar>
Scalar rayleigh_dw_dx_m2(const Scalar& M2, const Scalar& inv_M2, const Scalar& Tt,
                         const Scalar& dTt_dx, const Scalar& G_val, const RayleighDuct& d) {
  constexpr bool kIsDual = !std::is_same_v<Scalar, double>;
  const std::vector<double>& X = *d.X;
  auto val_of = [](const Scalar& x) -> double {
    if constexpr (kIsDual) {
      return x.v;
    } else {
      return x;
    }
  };
  auto sqrt_of = [](const Scalar& x) -> Scalar {
    if constexpr (kIsDual) {
      return solver::dsqrt(x);
    } else {
      return std::sqrt(x);
    }
  };

  const Scalar M = sqrt_of(M2);
  const GasConstants gas = gas_constants(X);
  const double T_v =
      static_T(val_of(Tt), val_of(M), X, d.T_hint, gas, h(val_of(Tt), X) / gas.mw);
  d.T_hint = T_v;

  const double R = gas.R;
  const auto [cp_mol, dcp_mol, h_unread] = cp_dcp_h(T_v, X, false);
  (void)h_unread;
  const double cpT_v = cp_mol / gas.mw;
  const double cpTt_v = cp(val_of(Tt), X) / gas.mw;
  const double a2_v = sound_speed_sq(T_v, cp_mol, gas);
  const double da2_v = sound_speed_sq_dT(T_v, cp_mol, dcp_mol, gas);

  Scalar T, a2, da2, cpT, cpTt;
  if constexpr (kIsDual) {
    const double inv_mw = 1000.0 / mwmix(X);
    const double dcpT_v = dcp_mol * inv_mw;
    const double dcpTt_v = dcp_dT(Tt.v, X) * inv_mw;
    const double d2a2_v = sound_speed_sq_d2T(T_v, X);
    // Implicit derivative of h(T) + 0.5 * M^2 * a^2(T) - h(Tt) = 0.
    const double k_v = cpT_v + 0.5 * M2.v * da2_v;
    T.v = T_v;
    for (int i = 0; i < 4; ++i) {
      T.d[i] = (cpTt_v * Tt.d[i] - 0.5 * a2_v * M2.d[i]) / k_v;
    }
    a2 = lift_dual(a2_v, da2_v, T);
    da2 = lift_dual(da2_v, d2a2_v, T);
    cpT = lift_dual(cpT_v, dcpT_v, T);
    cpTt = lift_dual(cpTt_v, dcpTt_v, Tt);
  } else {
    T = T_v;
    a2 = a2_v;
    da2 = da2_v;
    cpT = cpT_v;
    cpTt = cpTt_v;
  }

  const Scalar a = sqrt_of(a2);
  const Scalar a_T = 0.5 * da2 / a;
  const Scalar cv = cpT - R;
  const Scalar k = cpT + 0.5 * M2 * da2;
  const Scalar u = M * a;

  Scalar f;
  if constexpr (kIsDual) {
    f = Dual4::constant(d.fmult);
  } else {
    f = d.fmult;
  }
  if (*d.model != "fixed") {
    const double P_v = d.G * R * T_v / val_of(u);
    if constexpr (kIsDual) {
      const TransportDerivatives tr = transport_and_dT(T_v, P_v, X);
      const Dual4 mu = lift_dual(tr.mu, tr.dmu_dT, T);
      const Dual4 Re = G_val * d.D / mu;
      const auto [f0, df_dRe] = solver::friction_and_jacobian(*d.model, Re.v, d.rough / d.D).result;
      f = lift_dual(f0 * d.fmult, df_dRe * d.fmult, Re);
    } else {
      f = friction(G_val * d.D / viscosity(T_v, P_v, X), d.rough / d.D, *d.model, d.fmult);
    }
  }

  const Scalar gamma = cpT / cv;
  const Scalar fric = f * a / (2.0 * d.D);
  const Scalar heat = (cpTt / k) * (a_T + inv_M2 * (R / a - a_T / gamma)) * dTt_dx;
  return -(2.0 * k / (a * cv)) * (fric + heat);
}

template <typename Scalar>
Scalar rayleigh_dw_dx_impl(const Scalar& w, const Scalar& Tt, const Scalar& dTt_dx,
                           const Scalar& G_val, const RayleighDuct& d) {
  constexpr bool kIsDual = !std::is_same_v<Scalar, double>;
  Scalar M2, inv_M2;
  if constexpr (kIsDual) {
    if (w.v > 0.0) {
      const double dv = d_of_w(w.v);
      const double inv_v = 1.0 + dv;
      inv_M2 = lift_dual(inv_v, inv_v / dv, w);
      M2 = lift_dual(1.0 / inv_v, -1.0 / (dv * inv_v), w);
    } else {
      inv_M2 = Dual4::constant(1.0);
      M2 = Dual4::constant(1.0);
    }
  } else {
    if (w > 0.0) {
      inv_M2 = 1.0 + d_of_w(w);
      M2 = 1.0 / inv_M2;
    } else {
      inv_M2 = 1.0;
      M2 = 1.0;
    }
  }
  return rayleigh_dw_dx_m2<Scalar>(M2, inv_M2, Tt, dTt_dx, G_val, d);
}

// dw/dx at (w, Tt).
double rayleigh_dw_dx(double w, double Tt, double dTt_dx, const RayleighDuct& d) {
  return rayleigh_dw_dx_impl<double>(w, Tt, dTt_dx, d.G, d);
}

// N at x on the sonic line.
double sonic_slope(const RayleighDuct& d, double x) {
  const double dTt_dx = (d.Tt_exit - d.Tt0) / d.L;
  return rayleigh_dw_dx(0.0, d.Tt0 + dTt_dx * x, dTt_dx, d);
}

// Equal parts of [0, L] in which the candidate scan samples the sonic line
// (design v2 A; #1360's 16 missed a + lobe 2/16 L wide, Gemini's follow-up).
constexpr int kRayleighCandidateScan = 32;

// The rising zeros of the sonic line N(x) (from < 0 to >= 0) inside (0, L):
// every point at which a subsonic trajectory can pass M = 1 smoothly, a
// throat candidate (design v2 A). Sign changes of the scan, plus N's interior
// maxima between negative samples, refined by Brent's minimiser until N >= 0
// (or not): as a bump of N shrinks toward vanishing, its positive part
// narrows below any fixed scan while the bump itself stays wide. On the blend
// duct at 626.5-627 K the reference still chokes inside while the 32 samples
// at G* are all negative.
double sonic_slope_dx(const RayleighDuct& d, double x);

std::vector<double> rising_zeros(const RayleighDuct& d) {
  std::array<double, kRayleighCandidateScan + 1> xg{};
  std::array<double, kRayleighCandidateScan + 1> Ng{};
  for (int j = 0; j <= kRayleighCandidateScan; ++j) {
    xg[j] = (j == kRayleighCandidateScan) ? d.L : d.L * j / kRayleighCandidateScan;
    Ng[j] = sonic_slope(d, xg[j]);
  }
  auto N = [&](double x) { return sonic_slope(d, x); };
  std::vector<double> out;
  for (int j = 0; j < kRayleighCandidateScan; ++j) {
    if (Ng[j] < 0.0 && Ng[j + 1] >= 0.0) {
      out.push_back(brent(N, xg[j], xg[j + 1], Ng[j], Ng[j + 1], 1e-15));
    }
  }
  // A sample maximum between negative samples, the ends included where N's
  // slope there points into the duct (as in find_manifold): a bump whose
  // positive part lies inside the first or last cell, its end sample the
  // larger, has no interior sample maximum.
  for (int j = 0; j <= kRayleighCandidateScan; ++j) {
    const int a = std::max(j - 1, 0);
    const int b = std::min(j + 1, kRayleighCandidateScan);
    if (!(Ng[j] < 0.0 && Ng[j] >= Ng[a] && Ng[j] >= Ng[b])) {
      continue;
    }
    if ((j == 0 && !(sonic_slope_dx(d, 0.0) > 0.0)) ||
        (j == kRayleighCandidateScan && !(sonic_slope_dx(d, d.L) < 0.0))) {
      continue;
    }
    const double x_pos =
        brent_min_to_zero([&](double x) { return -N(x); }, xg[a], xg[b], xg[j], 1e-15 * d.L);
    // N at x_pos is re-read: a maximum within rounding of zero is no rise.
    const double N_pos = std::isfinite(x_pos) ? N(x_pos) : -1.0;
    if (N_pos >= 0.0) {
      // The rise: from the lower neighbour, or from the inlet sample itself.
      const int r = (j == 0) ? 0 : j - 1;
      out.push_back(brent(N, xg[r], x_pos, Ng[r], N_pos, 1e-15));
    }
  }
  std::sort(out.begin(), out.end());
  return out;
}

// The rising zero nearest x_ref at this flux, NaN where there is none: a
// throat candidate's own sonic point, followed as G moves.
double track_zero(const RayleighDuct& d, double x_ref) {
  double best = std::nan("");
  for (const double x : rising_zeros(d)) {
    if (!(std::abs(x - x_ref) >= std::abs(best - x_ref))) {
      best = x;
    }
  }
  return best;
}

struct MarchEnd {
  double M_in = 0.0;
  double w_exit = 0.0;
  double zeta_min = 1.0;    // zeta_of_w(min(w)): <= 0 once the duct chokes
  bool max_inside = false;  // min(w) (max Mach) at a node before the exit
  // zeta at the C1 cubic Hermite minimum around an inside peak: the throat's
  // choke relation. The node minimum itself jumps as the peak moves between
  // nodes, which put 0.6-36% into its derivatives.
  double zeta_peak = 1.0;
};

// Node storage for one march: the backward march's two segments at most (the
// near-sonic split below); the forward march uses one.
constexpr int kRayleighMaxNodes = 2 * std::max(kRayleighSteps, kRayleighBackSteps) + 1;

// How near sonic the forward march can come, for tau's weight below.
// r = w_in / (gamma lam), with lam the friction length at Tt_exit and gamma
// the gas's there: at an exit choke w_in ~ gamma lam (the Fanno limit), so r
// is O(1) there and smaller at a throat. It grows as 1/G at low flux, where a change of grid
// only shifts the 32-step march's own error (9 % of a 1 Pa drive at
// M = 2e-3), and that made the needed drive non-monotone in G. So the weight
// is 1 for r <= Lo, 0 for r >= Hi (main's single grid bit for bit), C1 in
// log r between. Kept from the split grid tau replaces (#1362, design v2 C):
// Lo = 2 keeps an argon throat (r = 1.3 at G*, 2.18 unscaled) and strongly
// cooled laminar air throats fully on; Hi = 64 stays below #1167's interior
// fold (r = 202 unscaled) and is the suite's own bound there (16-64 pass, 4
// and 256 moved #1167's pins).
constexpr double kRayleighSplitGateLo = 2.0;
constexpr double kRayleighSplitGateHi = 64.0;

// Near the choke the forward march runs in a pseudo-time tau (#1363) on the
// state (u, sigma), u = x / L, sigma = +-sqrt(2 w) (+ subsonic; #1372):
//   du/dtau = sigma q,  dsigma/dtau = q L dw/dx,  q = theta(u) / (sqrt(2) (p + kappa)),
//   p = (sigma^4 / 4 + delta^4)^(1/4),
// on kRayleighTauSteps fixed RK4 steps over [0, T], T solved from u(T) = 1.
// Uniform tau steps cluster in x wherever w nears 0 (a throat, a near-sonic
// stretch, a sonic end) without locating any of them, so the nodes move
// smoothly with the inputs and so do G and its tangents. The split grid this
// replaces put a node at N's first rise or the choke's binding throat, and
// each topology event of N (a bump closing, a rise leaving through the inlet,
// the binding throat switching) stepped G (#1363, #1366, #1367). Away from
// sonic sigma q = p / (p + kappa), tau's speed in w. Why sigma and not w:
// M^2(sigma) is analytic through M = 1, M^2(w) is not (dw/dx ~ N + c sqrt(w)
// has an infinite slope at w = 0+, and a stage that stepped past w = 0 read
// a clamp: on #1337's cooled choke edge E scattered 3.3e-7 about a smooth fit
// and dE/dG was 2.2e-3 off its analytic value, against 4.4e-12 and 9e-8 in
// sigma). du/dtau is odd in sigma, so a trajectory that reaches the sonic
// line turns back in u there, as x(sigma) does, and the march can end on
// the sonic line (tau_finish).
// kappa is the sqrt(w) coefficient of L dw/dx near sonic, in closed form from
// the duct's ends (friction gamma (gamma - 1) / sqrt(2) |(lam_0, lam_L)|,
// cooling sqrt(2) (gamma + 1) / gamma (Tt0 - Tt_exit) / Tt_exit), times
// kRayleighTauKappa (a kappa from the cooling ratio alone failed 209 of F1's
// 501 cooled exit chokes: friction feeds the sqrt(w) term too). delta only
// smooths p across sigma = 0; q stays finite there through kappa.
// Scanned in sigma on #1361's F2-F7 (58 unchoked roots against LSODA) and
// the C++ tests; no choked G moves with any of them (G* is the backward
// march's):
// - steps: median unchoked error 1.0e-9, 6.8e-11, 8.1e-12 at 64, 128, 256;
//   at 64 test_fanno_rayleigh_cold_scan_1161's static choking drive falls
//   10.1 Pa below the sonic drive (bound 10), and 256 costs 1.4x the time.
// - kappa 0.01 .. 3: test_fanno_choke_bracket_1337's cooled choke edge (the
//   analytic dG/dP against the march's own E) is 1.7e-4, 3.0e-4, 2.1e-5 off
//   at 0.01, 0.03, 0.05 (bound 1e-5) and ~9e-8 from 0.07 to 3; at 3
//   test_fanno_rayleigh_tangents_1276's cooled colebrook dG/dTt0 is 1.55e-8
//   off its difference reference (bound 1e-8). Between, the median unchoked
//   error grows from 6.6e-11 (0.07) through 6.8e-11 (0.1), 1.2e-10 (0.2)
//   to 4.1e-10 (1). test_fanno_sonic_throat_1334's serghides onset jump is
//   ~1e-15 up to 0.2, 4.4e-10 at 0.3 and 1.8e-9 at 0.4 (bound 1e-9): with
//   a larger kappa the forward march chokes below the backward march's G*
//   by that much (#1374). On F1 (845 unchoked roots) the march in sigma is
//   less accurate than the one in w where 0.1 < sigma < 2 (the same ODE; RK4
//   on sqrt(w) instead of w, which is nearly linear in x there): 4 roots end
//   worse than main by more than 1e-9, at most 8.8e-8 (F1-923, harness bound
//   2e-6), against 2 (3.0e-8) at 0.2, 1 (1.7e-8) at 0.25, 1 (1.0e-8) at
//   0.3 and 1 (1.7e-9, as the march in w) at 0.5. The same crowding
//   resolves a near-sonic exit in the weak-cooling blend (review round 2:
//   5e5 Pa, 600 K -> 592 K, 1 m, 20 mm): its onset jump is 2.2e-6 at 0.1
//   (harness bound 1e-6), 8.4e-7 at 0.15, 3.1e-7 at 0.2, 1.2e-7 at 0.25 and
//   5.0e-8 at 0.3 (test_fanno_tau_march_1363 bounds it at 5e-7); with the
//   choked T refinement its dG/dP near the onset meets the difference
//   reference at every kappa from 0.15 to 0.3 (review round 3). 0.25 keeps
//   both edges at least 8x away: the serghides jump is a cliff between 0.25
//   (9.8e-15) and 0.3 (4.4e-10, 2.3x below its bound), and the blend jump is
//   8.4x below the harness bound. F1's accuracy alone would favour 0.3, by
//   1e-8 against a bound of 2e-6. 0.2 .. 0.4 pass the C++ tests and F2-F7
//   alike. #1374's forward exit G* leaves the serghides edge in place: that
//   duct chokes at a throat, whose G* stays the backward march's (kappa 1
//   for all ducts: its onset jump 1.45e-8). The weak-cooling exits are served
//   by kRayleighTauKappaMin instead.
// - delta 1e-5 .. 1e-1: every test passes; results stay within 9e-9 of each
//   other up to 3e-3, 3.7e-7 at 3e-2 (a near-onset tangent, inside its
//   difference reference's spread), and at 1e-1 lobe-at-Ge's near-sonic root
//   moves from 1.8e-12 to 1.0e-10 off LSODA. No test pins it; 1e-2 is the
//   cheapest (tau marches 894k against 0.93M .. 1.03M elsewhere).
constexpr int kRayleighTauSteps = 128;
constexpr double kRayleighTauKappa = 0.25;
// kappa's floor (#1374), kappa = sqrt(kappa_0^2 + kRayleighTauKappaMin^2):
// kappa_0 = kRayleighTauKappa (friction + cooling) is small on a short, weakly
// cooled duct (0.018 on F1-607: L/D 9, 3.7 K, against 1.31 on the serghides
// throat that bounds kRayleighTauKappa), where the crowding leaves the bulk
// under-resolved: tau's exit onset there was 1.35e-6 below LSODA's G* (the
// single grid 6e-10). Harmless while the backward march set G*; the forward
// onset (choked_flux, exit_onset) carries it into G*. Scan at the multiplier
// 0.25, cooled F1 exit chokes against LSODA (max / median): no floor 9.0e-7 /
// 5.7e-10, 0.1 6.6e-8 / 4.6e-10, 0.2 3.5e-8 / 3.4e-10, 0.3 3.5e-8 / 2.4e-10,
// 0.5 3.5e-8 / 1.8e-10 (the 3.5e-8 are long ducts, L/D ~400, flat in the floor
// and at main's backward 4e-8). F1-414 (L/D 33, 52 K): 1.7e-7, 6.6e-8,
// 1.2e-8, 2.6e-9, 3.2e-10. The fanno/rayleigh tests pass from 0 to 0.4; at
// 0.5 the split grid's composition tangent (fade-mid) is 3.2e-7 off its
// Richardson reference (bound 1e-7 + 2 spread, spread 4.6e-8), a noise-level
// edge (2.5e-7 at 0.4 passes on its spread). 0.3 sits 1.5x above the
// accuracy edge and 1.7x below that one. A smooth floor: max() would put a
// kink into G where kappa_0 crosses it. The throats' G* (backward) and the
// thrown-out multiplier scan (kappa 1 for all: the serghides throat's onset
// jump 1.45e-8, bound 1e-9) are why the floor is absolute.
constexpr double kRayleighTauKappaMin = 0.3;
constexpr double kRayleighTauDelta = 1e-2;
// The march is tau's where the split gate is open and the duct is cooled
// enough to have a throat or near-sonic stretch; elsewhere main's single
// 32-step grid, bit for bit; between, w_exit and min w blend by the weight
// phi(r) smootherstep(eta / kRayleighCoolGate), eta = ln(Tt0 / Tt_exit) /
// (gamma lam_L). Every F1 throat choke has eta >= 0.24 and r <= 0.27 (phi = 1
// there); 69 of 501 exit chokes blend. Scanned in sigma (#1372) over
// 1e-3 .. 0.5: at 1e-3 and 0.1 F2-F7 and the C++ tests are bit for bit
// those at 0.02 (tau and main's grid agree where cooling is that weak; the
// w march's scan also left F1 within 2.7e-8). At 0.5 the gate starts to
// take tau off throat ducts (F1's throats have eta >= 0.24): the median
// unchoked error on F2-F7 goes from 6.8e-11 to 2.8e-8, and lobe-at-Ge,
// mpm-2.2mm, F2-1246 and plus-minus-plus fail #1361's bounds, which
// test_fanno_throat_harness_1334 (slow tier) runs. No result pins the lower
// side, so 0.02 is only inside the plateau.
constexpr double kRayleighCoolGate = 0.02;
// |u_N - 1| (|sigma_N| on a choked march) to which T is solved before the
// finish step. The finished end still moves with T through the steps'
// spacing (F_T), and its tangent takes T*_p from the root, so T must sit at
// the root to the resolution the tangents need. Near a sonic exit u_N(T) is
// flat (du/dtau = sigma q -> 0), so |u_N - 1| <= tol leaves T loose by
// tol / (sigma q): on the blend duct of review round 2 (see kappa) dG/dP near
// the onset uses 0.64 of its difference allowance at 1e-6 against 0.045 at
// 1e-8 (test_fanno_tau_march_1363 bounds it at 0.25); its onset jump does not
// move (5.0e-8). 1e-10 improves nothing. In the march in w each change in
// the secant's iteration count stepped E on the trough at 80 kPa by 3.1e-9
// of E at 1e-6, 3.0e-11 at 1e-8. In sigma, F2-F7 and the C++ tests do not
// move between 1e-6, 1e-8 and 1e-10 (within 3.2e-9); tau marches 1.12M,
// 1.28M, 1.70M. Where the iteration count changed, the finished end stepped
// by F_T times T's residual (7.3e-8 Pt0 on #1388's 9.7 K duct; gone at
// 1e-10); tau_solve's secant onto the root leaves 5e-11 Pt0 at 1e-8 with no
// extra march (test_fanno_tau_end_step_1388).
constexpr double kRayleighTauEndTol = 1e-8;
// Cap on the T solve's marches. In sigma (#1372), with the solve's two
// stops (a bracket narrower than the end tolerance; bisection where |r| has
// not halved over two evaluations), F2-F7's longest solve takes 38 (45 at
// kappa 0.2; before the stops 168 solves ran to 60 at a throat's saddle).
// At a cap of 20 and 10, 14k and 41k solves stop short and no result moves
// by more than 2.6e-9 (the best T so far and the finish step carry it), so
// no result pins it; 60 leaves the margin.
constexpr int kRayleighTauMaxIter = 60;
// Scanned in sigma 1.05 .. 2 on F2-F7 and the C++ tests: results the same
// (one near-onset tangent by 2.5e-10 at 1.05), marches within 1 %; no result
// pins it. The cap on Tt below it is what #1305's test pins.
constexpr double kRayleighTauOvershoot = 1.2;
// Most the T solve grows T in one step while no march has passed the end:
// the fallback's growth and, since #1379, the cap on a secant or Newton step
// from a saddle, where the slope is ~0. Scanned on #1379's near-throat ducts
// A-C and 1000 random cold ducts (dry air, Tt_exit 0.1-3 Tt0, haaland,
// colebrook and petukhov), counting tau marches: A-C 341/483/522 at 1.5,
// 356/533/522 at 2, 364/554/522 at 3, 373/634/522 at 4 and 389/536/519
// uncapped (main 526/651/600); random 189.5k at 1.25, 189.2k at 1.5,
// 189.5k at 2, 191.3k at 3, 192.8k uncapped (main 193.7k). Flat from 1.25
// to 2; 2 keeps the fallback's growth as it was. Results move by at most
// 3.6e-15 at every value, so no test can pin it; the scan is its record.
constexpr double kRayleighTauGrowth = 2.0;

// gamma = cp / (cp - R) of the gas at T (molar cp), with its T and
// composition partials.
template <int N>
DualT<N> gamma_t(const DualT<N>& T, const MixTangent<N>& m) {
  const DualT<N> cpm = cp_molar_t(T, m);
  return cpm / (cpm - thermo::R_GAS);
}

// phi(r) in [0, 1] and dphi/dr.
std::pair<double, double> split_gate_value(double r) {
  if (!(r > kRayleighSplitGateLo)) {
    return {1.0, 0.0};
  }
  if (!(r < kRayleighSplitGateHi)) {
    return {0.0, 0.0};
  }
  const double span = std::log(kRayleighSplitGateHi / kRayleighSplitGateLo);
  const double u = std::log(r / kRayleighSplitGateLo) / span;
  return {1.0 - u * u * (3.0 - 2.0 * u), -6.0 * u * (1.0 - u) / (span * r)};
}

double split_gate(double r) { return split_gate_value(r).first; }

template <int N>
solver::DualN<N> split_gate(const solver::DualN<N>& r) {
  const auto [phi, slope] = split_gate_value(r.v);
  solver::DualN<N> out = solver::DualN<N>::constant(phi);
  for (int k = 0; k < N; ++k) {
    out.d[k] = slope * r.d[k];
  }
  return out;
}

// C2 smootherstep on [0, 1], clamped, with its slope.
std::pair<double, double> smootherstep_value(double u) {
  if (!(u > 0.0)) {
    return {0.0, 0.0};
  }
  if (!(u < 1.0)) {
    return {1.0, 0.0};
  }
  return {u * u * u * (10.0 - u * (15.0 - 6.0 * u)), 30.0 * u * u * (1.0 - u) * (1.0 - u)};
}

template <typename S>
S smootherstep(const S& u) {
  const auto [v, slope] = smootherstep_value(val_of(u));
  return lift_any(v, slope, u);
}

inline double log_of(double x) { return std::log(x); }
template <int N>
solver::DualN<N> log_of(const solver::DualN<N>& x) {
  return solver::dlog(x);
}
inline double exp_of(double x) { return std::exp(x); }
template <int N>
solver::DualN<N> exp_of(const solver::DualN<N>& x) {
  return solver::dexp(x);
}
inline double sqrt_s(double x) { return std::sqrt(x); }
template <int N>
solver::DualN<N> sqrt_s(const solver::DualN<N>& x) {
  return solver::dsqrt(x);
}

// The forward grid's nodes u_k = x_k / L (kFwdGridHeat) for a duct heated or
// cooled from Tt0 to Tte, with their slopes in both. In t = (1 - u)^(1/3) the
// monitor
//   M = 1 - t^3 + H (sqrt(y^2 + d^2) - d) + E (1 - ln(1 + a t) / ln(1 + a))
//       + J sum_b |S_b(Tt(u)) - S_b(Tt0)|,
// y = ln(Tt(u) / Tt0), S_b(T) = tanh((T - T_b) / (c T_b)) / 2, is smooth and
// falls monotonically from M(1) at the exit (t = 0) to 0 at the inlet, so
// M(t_k) = (k / N) M(1) has one root, found by Newton from the node before it
// inside its bracket. Slopes by implicit differentiation. The grid depends on
// the two temperatures alone, so one solve serves every march of a call:
// cached per thread on them and on the thermo model (its T_b). At Tt_exit = Tt0
// beside a breakpoint the nodes' slopes change sign (|S_b - S_b(Tt0)| has a
// corner there); G and its tangents do not show it.
struct FwdGrid {
  double Tt0 = std::numeric_limits<double>::quiet_NaN();
  double Tte = 0.0;
  const std::vector<double>* breaks = nullptr;
  std::array<double, kRayleighSteps + 1> u{};
  std::array<double, kRayleighSteps + 1> du_dTt0{};
  std::array<double, kRayleighSteps + 1> du_dTte{};
};

const FwdGrid& fwd_grid(double Tt0, double Tte) {
  thread_local FwdGrid g;
  const std::vector<double>& breaks = cp_breakpoints();
  if (g.Tt0 == Tt0 && g.Tte == Tte && g.breaks == &breaks) {
    return g;
  }
  g.Tt0 = Tt0;
  g.Tte = Tte;
  g.breaks = &breaks;
  constexpr double kFar = 20.0;  // tanh is +-1 to rounding beyond
  const double T_lo = std::min(Tt0, Tte), T_hi = std::max(Tt0, Tte);
  thread_local std::vector<double> near;
  near.clear();
  for (const double b : breaks) {
    const double far = kFar * kFwdGridJoinWidth * b;
    if (T_lo < b + far && T_hi > b - far) {
      near.push_back(b);
    }
  }
  const double sg = Tte < Tt0 ? -1.0 : 1.0;
  const double la = std::log1p(kFwdGridExitStretch);
  struct Eval {
    double m, m_t, m_0, m_e;  // M and its partials in t, Tt0, Tte
  };
  auto eval = [&](double t) {
    const double v = t * t * t, u = 1.0 - v;
    const double T = Tt0 + (Tte - Tt0) * u;
    const double y = std::log1p((Tte - Tt0) / Tt0 * u);
    const double h = std::sqrt(y * y + kFwdGridHeatSmooth * kFwdGridHeatSmooth);
    const double m_y = kFwdGridHeat * y / h;
    double m = u + kFwdGridHeat * (h - kFwdGridHeatSmooth) +
               kFwdGridExit * (1.0 - std::log1p(kFwdGridExitStretch * t) / la);
    double m_T = m_y / T;  // at fixed Tt0
    double m_0 = -m_y / Tt0;
    for (const double b : near) {
      const double w = kFwdGridJoinWidth * b;
      const double th = std::tanh((T - b) / w), th0 = std::tanh((Tt0 - b) / w);
      m += 0.5 * kFwdGridJoin * sg * (th - th0);
      m_T += 0.5 * kFwdGridJoin * sg * (1.0 - th * th) / w;
      m_0 -= 0.5 * kFwdGridJoin * sg * (1.0 - th0 * th0) / w;
    }
    const double m_t = -3.0 * t * t * (1.0 + m_T * (Tte - Tt0)) -
                       kFwdGridExit * kFwdGridExitStretch / ((1.0 + kFwdGridExitStretch * t) * la);
    return Eval{m, m_t, m_0 + m_T * v, m_T * u};
  };
  const Eval end = eval(0.0);
  g.u[0] = 0.0;
  g.u[kRayleighSteps] = 1.0;
  double t = 1.0;
  Eval m = eval(t);
  for (int k = 1; k < kRayleighSteps; ++k) {
    const double frac = static_cast<double>(k) / kRayleighSteps;
    double lo = 0.0, hi = t;
    for (int it = 0; it < 60; ++it) {
      const double f = m.m - frac * end.m;
      (f < 0.0 ? hi : lo) = t;
      double next = t - f / m.m_t;
      // Read before the bracket guard: t is itself an end of the bracket, so
      // a converged step would be thrown to the middle and start over.
      const bool done = std::abs(next - t) <= 1e-15;
      if (!done && !(next > lo && next < hi)) {
        next = 0.5 * (lo + hi);
      }
      t = next;
      m = eval(t);
      if (done) {
        break;
      }
    }
    g.u[k] = 1.0 - t * t * t;
    const double u_m = -3.0 * t * t / m.m_t;
    g.du_dTt0[k] = u_m * (frac * end.m_0 - m.m_0);
    g.du_dTte[k] = u_m * (frac * end.m_e - m.m_e);
  }
  return g;
}

// tau's weight in the forward march: phi(r) smootherstep(eta / kRayleighCoolGate),
// eta = ln(Tt0 / Tt_exit) / (gamma lam_L); 0 on a heated or adiabatic duct, so
// the march is main's single grid there bit for bit.
template <typename S>
S tau_weight(const RayleighDuct& d, const S& w_in, const S& lam_L, const S& gamma,
             const S& ln_cool) {
  if (!(d.Tt_exit < d.Tt0) || !(val_of(lam_L) > 0.0)) {
    return const_of<S>(0.0);
  }
  const S r = w_in / (gamma * lam_L);
  if (!(val_of(r) < kRayleighSplitGateHi)) {
    return const_of<S>(0.0);
  }
  return split_gate(r) * smootherstep(ln_cool / (gamma * lam_L) / kRayleighCoolGate);
}

// kappa: kRayleighTauKappa times L's sqrt(w) coefficient of dw/dx near sonic.
template <typename S>
S tau_kappa(const S& gamma, const S& lam_0, const S& lam_L, const S& Tt0, const S& Tt_exit) {
  constexpr double kSqrt2 = 1.4142135623730951;
  const S fric = gamma * (gamma - 1.0) / kSqrt2 * sqrt_s(lam_0 * lam_0 + lam_L * lam_L);
  const S cool = kSqrt2 * (gamma + 1.0) / gamma * (Tt0 - Tt_exit) / Tt_exit;
  const S k = kRayleighTauKappa * (fric + cool);
  return sqrt_s(k * k + kRayleighTauKappaMin * kRayleighTauKappaMin);
}

// How far past the exit a stage may probe before T counts as too long:
// kRayleighTauOvershoot, less where Tt(x) extrapolated linearly would fall
// below half of Tt_exit (#1305's duct, cooled from 450 K to 9.7 K, reached
// Tt < 0 at u = 1.2 and threw in static_T).
inline double tau_overshoot(const RayleighDuct& d) {
  if (!(d.Tt_exit < d.Tt0)) {
    return kRayleighTauOvershoot;
  }
  return std::min(kRayleighTauOvershoot, 1.0 + 0.5 * d.Tt_exit / (d.Tt0 - d.Tt_exit));
}

// tau_overshoot in the caller's scalar, for the tangent of a T stopped at it.
template <typename S>
S tau_overshoot_t(const S& Tt0, const S& Tt_exit) {
  if (!(val_of(Tt_exit) < val_of(Tt0))) {
    return const_of<S>(kRayleighTauOvershoot);
  }
  const S u = 1.0 + 0.5 * Tt_exit / (Tt0 - Tt_exit);
  return val_of(u) < kRayleighTauOvershoot ? u : const_of<S>(kRayleighTauOvershoot);
}

template <typename S>
struct TauEnd {
  // The march's state is (u, sigma). s_min_inner: min sigma over the nodes
  // before the last, which lies past the end when the finish steps back.
  S u, s, s_min, s_min_inner;
  // The finished end: w at u = 1 (unchoked), or where sigma reaches 0
  // (choked) the continued w = L dw/dx (1 - u_c) <= 0; w_min likewise.
  S w, w_min;
  int i_min = 0;
  int i_min_inner = 0;
  // T too long: a stage passed u = tau_overshoot(d), a node before the last
  // passed u = 1, or a node before the last crossed sigma = 0. tau_cross is
  // then where that happened on this march, the next T to try.
  bool overshoot = false;
  double tau_cross = -1.0;
  // du/dtau where u passed 1 (an unchoked overshoot); 0 where unknown.
  double g_cross = 0.0;
  // The overshoot is sigma's crossing at u < 1: the trajectory chokes.
  bool sonic = false;
  double h_step = 0.0;  // the march's tau step
  // Where T stops at an edge (tau_carry): a refused march records the stage
  // that passed u_max (step i, stage k = 1..3 for the RK4 stages b, c, d), and
  // a replay asked for that stage returns its u.
  S u_stage{};
  bool by_stage = false;
  int stage_i = -1;
  int stage_k = 0;
};

// w = sigma |sigma| / 2: C1, the sign of sigma.
template <typename S>
S w_of_sigma(const S& sg) {
  return (val_of(sg) < 0.0) ? -0.5 * sg * sg : 0.5 * sg * sg;
}

constexpr double kSqrt2Tau = 1.4142135623730951;
// A stage below sigma = -kRayleighTauProbe (M^2 ~ 2.5 at 1) marks T too
// long: a march that runs to u = 1 passes the sonic line at most within its
// last step. Scanned in sigma 0.3 .. 3 on F2-F7 and the C++ tests: results
// within 3.5e-15, marches within 0.4 %; no result pins it.
constexpr double kRayleighTauProbe = 1.0;

// tau's right-hand side in (u, sigma): du/dtau = sigma q, dsigma/dtau =
// q L dw/dx, q = theta / (sqrt(2) (p + kappa)), p = (sigma^4 / 4 + delta^4)^(1/4)
// = (w^2 + delta^4)^(1/4). Away from sonic sigma q = p / (p + kappa), tau's
// speed in w; near it du/dtau is odd in sigma, so the march is smooth
// through the sonic line and a trajectory that reaches it turns back in u
// there, as x(sigma) does (dx/dsigma = sigma / (dw/dx) = 0 at M = 1).
//
// Away from sonic that speed is nearly even in x, and the last steps of a duct
// cooled to a few per cent of Tt0 each span up to a quarter of the local Tt:
// P_exit was up to 8e-3 Pt0 off there (#1396). theta slows the clock where Tt
// changes fast: with s = |dTt/du| / Tt, theta = 1 / sqrt(1 + (H s)^2), so the
// steps follow x for H s << 1 and ln Tt for H s >> 1. The square keeps it off
// mildly cooled ducts: theta = 1 / (1 + H s) scores the same on the cold ones,
// but takes steps from a near-sonic stretch upstream (the tangents of the trough
// duct's choke, test_fanno_forward_gstar_1374, 1.8e-7 off at H 1; 1e-8 allowed).
// Scan against LSODA. P_exit at 0.9 G*, largest error / Pt0, on 240 ducts
// cooled to 0.03-1 Tt0, by Tt_exit / Tt0; and those tangents:
//   H       < 0.05   0.05-0.08   0.08-0.12   0.12-0.2   tangents
//   0       3e-3     2e-4        2e-5        8e-7       1e-9
//   0.1     8e-5     1e-5        3e-6        3e-7       2e-9
//   0.2     9e-6     2e-6        6e-7        9e-8       2e-9
//   0.3     3e-6     6e-7        2e-7        4e-8       2e-9
//   0.4     1e-6     3e-7        1e-7        4e-8       2e-9
//   0.5     8e-7     2e-7        7e-8        2e-8       2e-8
//   0.7     4e-7     1e-7        4e-8        2e-8       9e-8
//   1       3e-7     7e-8        3e-8        2e-8       4e-7
// P_exit keeps gaining with H, the tangents are flat up to 0.4: 0.3 lies
// between. Above 0.2 Tt0 the largest error is 1e-7 at any H, and the cost does
// not change. test_fanno_tau_clock_1396 fails at 0.1 and passes from 0.2, the
// tangents' test fails from 0.5.
constexpr double kRayleighTauHeat = 0.3;
// H on a deeply cooled duct (#1400), kRayleighTauHeatDeep below
// kRayleighTauDeepLo of Tt0 at the exit, kRayleighTauHeat above
// kRayleighTauDeepHi (tau_clock). Next to a throat's choke the march spends
// its fixed steps at the throat's saddle (their share grows as ln(1 / (1 -
// G / G*))), and the cold end behind it gets the rest: on #1400's argon duct
// (0.097 Tt0) P_exit was 0.71 Pa high 1e-5 below G* and 4.1 Pa at G*, against
// LSODA's fall of 2.44 Pa between the two, so the march fell to the target
// and rose again before the choke. The error is RK4's (16x per doubling of
// kRayleighTauSteps), and it lives in the cold end (1e-5 below G*: 24 Pa at
// H 0, 0.05 at H 1). Doubling the steps fixes it too, at +57 % per call on the
// C3X replay; H costs nothing. The trough duct of test_fanno_forward_gstar_1374 (0.3 Tt0) caps H
// at 0.4 (its band tangent is 3.6e-7 off at H 1, 1e-8 allowed), and above
// 0.2 Tt0 H moves P_exit by less than 1e-7 Pt0 (the table above), so H rises
// only below that. Scan against LSODA, largest P_exit error / Pt0 on #1398's
// 300 ducts cooled to 0.001-0.08 Tt0, 1e-4 below G*, by Tt_exit / Tt0:
//   H_deep  < 0.005   0.005-0.02   0.02-0.08
//   0.3     5.9e-2    3.7e-2       1.7e-3
//   0.5     3.3e-2    9.6e-3       3.6e-4
//   1       8.4e-3    2.2e-3       9.4e-5
//   1.5     5.7e-3    1.4e-3       1.7e-4
//   2       4.8e-3    1.1e-3       3.2e-4
//   3       4.2e-3    1.2e-3       4.2e-4
// Every bin keeps gaining up to 3 (at 1e-3 and 1e-2 below G* as well) but
// 0.02-0.08 at 1e-4, best at 1 and 3.4x worse at 2; 1 keeps that bin at its
// best and the others within 2x of theirs. On the 240 ducts above, at 0.99 G*
// below 0.05 Tt0, 1.1e-5 becomes 1.0e-6. The tangents against differences
// (48 of those ducts 1e-3 below G*, 42 at 0.1-0.25 Tt0 at 0.99 G*) exceed 2
// spreads by at most 1.1e-7 of themselves (4.0e-7 with H 0.3); the troughs'
// at 0.15-0.3 Tt0 stay within their spread at H_deep 1 and 2.
// test_fanno_tau_deep_clock_1400 fails at 0.6 (argon P_exit 1e-5 below G*,
// bound 0.1 Pa: 0.12) and passes from 0.7 (0.09; 0.05 at 1); no test pins
// the upper side. The edges: any Lo in 0.1-0.15 and Hi in 0.15-0.5
// give the same results within 6e-8 Pt0; at Hi 0.6 the trough's band tangent
// is 1.5e-8 off (1e-8 allowed), at Lo 0.03 the argon test fails (0.19 Pa),
// at 0.05 it passes (0.095). Heated ducts and the C3X replay (no duct below
// 0.2 Tt0) are bit for bit unchanged.
constexpr double kRayleighTauHeatDeep = 1.0;
constexpr double kRayleighTauDeepHi = 0.2;
constexpr double kRayleighTauDeepLo = 0.1;

// tau_carry's RK4 steps in ln Tt. Scanned on dry-air ducts cooled from 1800 K
// to 4, 6 and 14 K (P_exit at 0.999-0.99999 of G*, where the carry covers up to
// 3 % of the duct, against LSODA): 1 step moves P_exit by up to 2 % of its
// error, 2 to 64 steps agree to three or four digits; the error left (up to
// 8e-2 Pt0) is the march's before the carry. The tangents match differences
// at any count. The plateau thus starts at 1 step and the scan does not pick
// 16; it is a margin, run only on a carried root (below about 0.005 Tt0).
// test_fanno_tau_clock_1396 fails without the carry; no count from 1 to 64
// fails a test.
constexpr int kRayleighTauCarry = 16;

// The inputs tau's speed depends on besides the state. Build it only by
// tau_clock: TauClock{kappa, rho} would compile with a = 0, a clock with no
// heat term.
template <typename S>
struct TauClock {
  S kappa;
  S rho;  // 1 - Tt_exit / Tt0, so that Tt / Tt0 = 1 - rho u
  S a;    // H rho, theta's scale (tau_clock)

  S theta(const S& u) const {
    const S t = 1.0 - rho * u;
    return t / sqrt_s(t * t + a * a);
  }
  // d ln(theta) / du
  S dln_theta(const S& u) const {
    const S t = 1.0 - rho * u;
    return -1.0 * rho * a * a / (t * (t * t + a * a));
  }
};

// H is kRayleighTauHeat for Tt_exit / Tt0 above kRayleighTauDeepHi (and on any
// heated duct) and kRayleighTauHeatDeep below kRayleighTauDeepLo, smootherstep
// in ln(Tt_exit / Tt0) between.
template <typename S>
TauClock<S> tau_clock(const S& kappa, const S& rho) {
  const S z = (std::log(kRayleighTauDeepHi) - log_of(1.0 - rho)) /
              std::log(kRayleighTauDeepHi / kRayleighTauDeepLo);
  const S H = kRayleighTauHeat + (kRayleighTauHeatDeep - kRayleighTauHeat) * smootherstep(z);
  return {kappa, rho, H * rho};
}

template <typename S, typename DwDx>
void tau_rhs(const S& u, const S& sg, const TauClock<S>& ck, double L, const DwDx& dw_dx, S& du,
             S& ds) {
  const double d4 = std::pow(kRayleighTauDelta, 4);
  const S s2 = sg * sg;
  const S p = sqrt_s(sqrt_s(0.25 * s2 * s2 + d4));
  const S q = ck.theta(u) / (kSqrt2Tau * (p + ck.kappa));
  du = sg * q;
  ds = q * L * dw_dx(sg, u * L);
}

// The tau march over [0, T] from (u, sigma) = (0, sqrt(2 w_in)); dw_dx(sigma,
// x) is the kernel's dw/dx at sigma and x = L u in the caller's scalar.
template <typename S, typename DwDx>
TauEnd<S> tau_march(const S& w_in, const TauClock<S>& ck, const S& T, const RayleighDuct& d,
                     const DwDx& dw_dx, bool replay = false, int edge_i = -1, int edge_k = 0) {
  const double L = d.L;
  const double u_max = tau_overshoot(d);
  const S s_in = sqrt_s(2.0 * w_in);
  TauEnd<S> e{const_of<S>(0.0), s_in, s_in, s_in, w_in, w_in};
  // A replay at a T the primal solve accepted takes the same steps without its
  // tests: in its own arithmetic a stage at the edge can round past u_max, and
  // a march refused there left (u, sigma) at the inlet. Such a stage is used as
  // it is (Tt there is still about half of Tt_exit): held at u_max, it lost its
  // tangent, and at an edge T's (#1398 round 3: F_T of the wrong sign).
  auto rhs = [&](const S& u, const S& sg, S& du, S& ds) {
    tau_rhs(u, sg, ck, L, dw_dx, du, ds);
  };
  const S h = T / static_cast<double>(kRayleighTauSteps);
  S u = e.u;
  S sg = s_in;
  const double hv = val_of(h);
  e.h_step = hv;
  // A stage overshot in step i: u crosses 1 at about tau_i + (1 - u_i) / g_i.
  auto cross = [&](int i, int k, const S& ui, const S& gi) {
    e.overshoot = true;
    e.by_stage = true;
    e.stage_i = i;
    e.stage_k = k;
    const double gap = 1.0 - val_of(ui);
    e.tau_cross = i * hv + ((gap > 0.0 && val_of(gi) > 0.0) ? std::min(gap / val_of(gi), hv) : 0.0);
    e.g_cross = std::max(val_of(gi), 0.0);
    return e;
  };
  // A stage deep past sonic in step i: sigma crossed inside it.
  auto probe = [&](int i) {
    e.overshoot = true;
    e.tau_cross = (i + 0.5) * hv;
    return e;
  };
  for (int i = 0; i < kRayleighTauSteps; ++i) {
    S u1, s1, u2, s2, u3, s3, u4, s4;
    // A stage deep on the supersonic branch (sigma < -kRayleighTauProbe)
    // only comes from a T far too long.
    rhs(u, sg, u1, s1);
    const S ub = u + 0.5 * h * u1;
    const S sb = sg + 0.5 * h * s1;
    if (!replay && !(val_of(ub) < u_max)) {
      return cross(i, 1, u, u1);
    }
    if (i == edge_i && edge_k == 1) {
      e.u_stage = ub;
    }
    if (!replay && !(val_of(sb) > -kRayleighTauProbe)) {
      return probe(i);
    }
    rhs(ub, sb, u2, s2);
    const S uc = u + 0.5 * h * u2;
    const S sc = sg + 0.5 * h * s2;
    if (!replay && !(val_of(uc) < u_max)) {
      return cross(i, 2, u, u1);
    }
    if (i == edge_i && edge_k == 2) {
      e.u_stage = uc;
    }
    if (!replay && !(val_of(sc) > -kRayleighTauProbe)) {
      return probe(i);
    }
    rhs(uc, sc, u3, s3);
    const S ud = u + h * u3;
    const S sd = sg + h * s3;
    if (!replay && !(val_of(ud) < u_max)) {
      return cross(i, 3, u, u1);
    }
    if (i == edge_i && edge_k == 3) {
      e.u_stage = ud;
    }
    if (!replay && !(val_of(sd) > -kRayleighTauProbe)) {
      return probe(i);
    }
    rhs(ud, sd, u4, s4);
    const double u_prev = val_of(u);
    const double s_prev = val_of(sg);
    u = u + (h / 6.0) * (u1 + 2.0 * u2 + 2.0 * u3 + u4);
    sg = sg + (h / 6.0) * (s1 + 2.0 * s2 + 2.0 * s3 + s4);
    if (i + 1 == kRayleighTauSteps) {
      e.s_min_inner = e.s_min;
      e.i_min_inner = e.i_min;
    }
    if (val_of(sg) < val_of(e.s_min)) {
      e.s_min = sg;
      e.i_min = i + 1;
    }
    if (!replay && i + 1 < kRayleighTauSteps && !(val_of(sg) > 0.0)) {
      const double frac = s_prev / (s_prev - val_of(sg));
      e.overshoot = true;
      e.sonic = u_prev + frac * (val_of(u) - u_prev) < 1.0;
      e.tau_cross = e.sonic ? (i + frac) * hv
                            : (i + (1.0 - u_prev) / (val_of(u) - u_prev)) * hv;
      return e;
    }
    if (!replay && i + 1 < kRayleighTauSteps && !(val_of(u) < 1.0)) {
      e.overshoot = true;
      e.tau_cross = (i + (1.0 - u_prev) / (val_of(u) - u_prev)) * hv;
      e.g_cross = (val_of(u) - u_prev) / hv;
      return e;
    }
  }
  e.u = u;
  e.s = sg;
  return e;
}

// Carries an unchoked march that stopped short of u = 1 on to the exit; true
// where it did.
//
// Next to a throat's choke on a duct cooled below about 0.01 Tt0, a march
// spends most of its steps at the throat and has few left for the cold end
// behind it. Every T past some value then has a stage beyond tau_overshoot, so
// T's solve stops at that edge with u_N up to 3 % short. The rest is marched
// in x, sigma's own ODE dsigma/dx = dw/dx / sigma (subsonic, sigma > 0), on
// kRayleighTauCarry RK4 steps even in ln Tt (in x on a heated duct) from u_N
// to the exit: a fixed map of (u_N, sigma_N), smooth in the inputs, that ends
// on u = 1 exactly. A stage at sigma <= 0 means the rest chokes; the caller then
// finishes as before. An adaptive carry in tau, which refined its steps where
// they passed the exit, put a sawtooth into G(P) as its step count changed
// (local dG/dP between -1.2e-5 and -6.7e-5 every few Pa about LSODA's -5e-5).
template <typename S, typename DwDx>
bool tau_carry(TauEnd<S>& e, const TauClock<S>& ck, const RayleighDuct& d, const DwDx& dw_dx) {
  if (!(1.0 - val_of(e.u) > kRayleighTauEndTol) || !(val_of(e.s) > 0.0)) {
    return false;
  }
  const bool cooled = val_of(ck.rho) > 0.0;
  // u(z), z in [0, 1], and du/dz: even in ln t (t = 1 - rho u = Tt / Tt0)
  // where cooled, else even in u.
  const S t_N = 1.0 - ck.rho * e.u;
  const S t_E = 1.0 - ck.rho;
  const S ln_N = cooled ? log_of(t_N) : const_of<S>(0.0);
  const S ln_span = cooled ? log_of(t_E) - ln_N : const_of<S>(0.0);
  const S u_N = e.u;
  auto u_at = [&](double z, S& du_dz) {
    if (cooled) {
      const S t = exp_of(ln_N + z * ln_span);
      du_dz = -1.0 * ln_span * t / ck.rho;
      return (1.0 - t) / ck.rho;
    }
    du_dz = 1.0 - u_N;
    return u_N + z * (1.0 - u_N);
  };
  auto rhs = [&](double z, const S& sg, S& ds) {
    if (!(val_of(sg) > 0.0)) {
      return false;
    }
    S du_dz;
    const S u = u_at(z, du_dz);
    ds = d.L * dw_dx(sg, u * d.L) / sg * du_dz;
    return true;
  };
  const double h = 1.0 / kRayleighTauCarry;
  S sg = e.s;
  S s_min = e.s_min;
  for (int k = 0; k < kRayleighTauCarry; ++k) {
    const double z = k * h;
    S k1, k2, k3, k4;
    if (!rhs(z, sg, k1) || !rhs(z + 0.5 * h, sg + 0.5 * h * k1, k2) ||
        !rhs(z + 0.5 * h, sg + 0.5 * h * k2, k3) || !rhs(z + h, sg + h * k3, k4)) {
      return false;
    }
    sg = sg + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    if (!(val_of(sg) > 0.0)) {
      return false;
    }
    if (val_of(sg) < val_of(s_min)) {
      s_min = sg;
    }
  }
  if (val_of(s_min) < val_of(e.s_min)) {
    e.s_min = s_min;
    e.i_min = kRayleighTauSteps;
  }
  e.u = const_of<S>(1.0);
  e.s = sg;
  return true;
}

// The step that ends the march exactly: one RK4 step in tau from (u_N,
// sigma_N) whose length h solves u_N + du(h) = 1 (unchoked) or sigma_N +
// dsigma(h) = 0 (choked), by a fixed three Newton steps (a smooth map of the
// inputs, no stopping test), each held within one march step. Unchoked, h
// starts from the root of u's quadratic model and Newton runs on the model's
// slope, which stays away from 0 where u nears its maximum; no real root
// means u turns back before 1 and the caller takes the choked end. Choked,
// Newton runs on dsigma/dtau at the current end. With the end enforced
// here, T only has to put the end within kRayleighTauEndTol: the end then
// depends on T through the truncation error alone (F_T), and tau_solve
// carries it onto the root from its last two evaluations, so where T's own
// solve stops leaves G no step at first order (#1388). Returns false where
// no unchoked end exists.
template <typename S, typename DwDx>
bool tau_finish(TauEnd<S>& e, const TauClock<S>& ck, const RayleighDuct& d, const DwDx& dw_dx,
                bool choked) {
  const double L = d.L;
  // A stage is held at tau_overshoot, as the march's are: a choked finish past
  // the exit, or an unchoked one that tau_carry could not bring within a step,
  // probed past Tt = 0 on a duct cooled below ~0.01 Tt0 and static_T threw
  // (dry air 1800 K -> 14 K, 1e5 Pa, 0.1 m, 2 mm).
  const double u_max = tau_overshoot(d);
  auto cap = [&](const S& u) { return val_of(u) < u_max ? u : const_of<S>(u_max); };
  auto step = [&](const S& h, S& du, S& ds) {
    S u1, s1, u2, s2, u3, s3, u4, s4;
    tau_rhs(e.u, e.s, ck, L, dw_dx, u1, s1);
    tau_rhs(cap(e.u + 0.5 * h * u1), e.s + 0.5 * h * s1, ck, L, dw_dx, u2, s2);
    tau_rhs(cap(e.u + 0.5 * h * u2), e.s + 0.5 * h * s2, ck, L, dw_dx, u3, s3);
    tau_rhs(cap(e.u + h * u3), e.s + h * s3, ck, L, dw_dx, u4, s4);
    du = (h / 6.0) * (u1 + 2.0 * u2 + 2.0 * u3 + u4);
    ds = (h / 6.0) * (s1 + 2.0 * s2 + 2.0 * s3 + s4);
  };
  S g0, ds0;
  tau_rhs(e.u, e.s, ck, L, dw_dx, g0, ds0);
  S h, du, ds;
  // The end lies within one march step of the last node; a Newton step
  // whose slope nearly vanishes (dsigma/dtau at a throat's saddle, the
  // quadratic's slope at u's maximum) is held there.
  auto clamp_h = [&](S& hh) {
    if (std::abs(val_of(hh)) > e.h_step) {
      hh = const_of<S>(std::copysign(e.h_step, val_of(hh)));
    }
  };
  if (choked) {
    // Newton on sigma(h) = 0 with the slope at the current end.
    h = -e.s / ds0;
    clamp_h(h);
    for (int k = 0; k < 3; ++k) {
      step(h, du, ds);
      S g_end, ds_end;
      tau_rhs(cap(e.u + du), e.s + ds, ck, L, dw_dx, g_end, ds_end);
      h = h - (e.s + ds) / ds_end;
      clamp_h(h);
    }
  } else {
    // u(h) ~ u_N + g0 h + g1 h^2 / 2 with g1 = d(sigma q)/dtau = (q + sigma
    // q') dsigma/dtau + g0^2 d(ln theta)/du, q' from p' = sigma^3 / (4 p^3): near the end u is
    // close to its maximum where the trajectory nears sonic, and g0 -> 0.
    // No real root: u never reaches 1 on this side, the march chokes.
    const double d4 = std::pow(kRayleighTauDelta, 4);
    const S s2 = e.s * e.s;
    const S p = sqrt_s(sqrt_s(0.25 * s2 * s2 + d4));
    const S theta = ck.theta(e.u);
    const S q = theta / (kSqrt2Tau * (p + ck.kappa));
    const S dp = s2 * e.s / (4.0 * p * p * p);
    const S g1 = (q - e.s * kSqrt2Tau * q * q * dp / theta) * ds0 + g0 * g0 * ck.dln_theta(e.u);
    const S gap = 1.0 - e.u;
    const S disc = g0 * g0 + 2.0 * g1 * gap;
    // The root nearest the node: on the rising side of u's maximum, also
    // from a node past it (sigma_N < 0, g0 < 0, stepping back).
    if (!(val_of(disc) > 0.0) || !(val_of(g0) + std::sqrt(val_of(disc)) > 0.0)) {
      return false;
    }
    h = 2.0 * gap / (g0 + sqrt_s(disc));
    clamp_h(h);
    for (int k = 0; k < 3; ++k) {
      step(h, du, ds);
      h = h - (e.u + du - 1.0) / (g0 + g1 * h);
      clamp_h(h);
    }
  }
  step(h, du, ds);
  e.u = e.u + du;
  e.s = e.s + ds;
  // A finish step back replaces the last node, which lies past the end: min
  // sigma over the nodes before it and the end. Both agree at h = 0.
  if (val_of(h) < 0.0) {
    e.s_min = e.s_min_inner;
    e.i_min = e.i_min_inner;
  }
  if (val_of(e.s) < val_of(e.s_min)) {
    e.s_min = e.s;
    e.i_min = kRayleighTauSteps;
  }
  if (choked) {
    // The choke indicator: w continued past the sonic point with its slope
    // there, to the exit. It -> 0 as x_c -> L, so at an exit choke zeta_min
    // is continuous through the onset (~7e-9 on #1161's cooled static duct).
    // At a throat it is not: near the saddle the fixed-step march cannot
    // follow the separatrix and ends on the sonic line well before x*, so
    // zeta_min jumps at tau's own onset (1.6e-6 .. 6e-3 over 17 throat
    // ducts). A throat's G* is the backward march's (#1374, #1365).
    e.w = L * dw_dx(const_of<S>(0.0), e.u * L) * (1.0 - e.u);
    e.w_min = e.w;
    e.i_min = kRayleighTauSteps;
  } else {
    e.w = w_of_sigma(e.s);
    e.w_min = w_of_sigma(e.s_min);
  }
  return true;
}

struct TauSolve {
  double T = 1.0;
  double w_exit = 0.0;
  double w_min = 0.0;
  int i_min = 0;
  bool choked = false;  // the march ends on sigma = 0 before u = 1
  // w_exit's shift from the finished end at T onto the root (#1388): the
  // tangent passes re-march at T and add it to their value.
  double w_shift = 0.0;
  // The end was carried on past T's march (tau_carry). edge: T stopped where a
  // longer march has a stage past u_max, and the tangent passes take T's
  // tangent from that edge, max stage u = u_max(Tt0, Tt_exit), as they take it
  // from u_N = 1 elsewhere; otherwise T is held fixed.
  bool carried = false;
  bool edge = false;
  int edge_i = -1;
  int edge_k = 0;
};

// The two evaluations of one branch's residual (u_N - 1 unchoked, sigma_N
// choked) nearest its root, for the end's extrapolation onto the root.
struct TauNear {
  TauEnd<double> e[2];
  double T[2] = {0.0, 0.0};
  double r[2] = {0.0, 0.0};
  int n = 0;
  void note(const TauEnd<double>& end, double t, double res) {
    if (n > 0 && t == T[0]) {
      return;
    }
    if (n == 0 || std::abs(res) < std::abs(r[0])) {
      e[1] = e[0];
      T[1] = T[0];
      r[1] = r[0];
      e[0] = end;
      T[0] = t;
      r[0] = res;
      n = std::min(n + 1, 2);
    } else if (n == 1 || (t != T[1] && std::abs(res) < std::abs(r[1]))) {
      e[1] = end;
      T[1] = t;
      r[1] = res;
      n = 2;
    }
  }
};

// The last solve, reused where the same inputs come again (the tangent
// passes at the root, each composition direction): a pure cache, keyed on
// every input of the march. A hint (the last T as the next start) made the
// result depend on the call before: u_N(T) = 1 has more than one root once a
// probe goes supersonic, and a start from such a probe found another one
// (the blend duct at P = 1e-3 Pt0 reported unchoked 4e-8 below G*).
struct TauCacheEntry {
  bool valid = false;
  double w_in = 0.0, kappa = 0.0, G = 0.0, Tt0 = 0.0, Tt_exit = 0.0, L = 0.0, D = 0.0,
         rough = 0.0, fmult = 0.0;
  std::string model;
  std::vector<double> X;
  TauSolve ts;
  bool has_partials = false;
  double F_T = 0.0, u_T = 0.0;

  bool matches(const RayleighDuct& d, double w, double k) const {
    return valid && w == w_in && k == kappa && d.G == G && d.Tt0 == Tt0 &&
           d.Tt_exit == Tt_exit && d.L == L && d.D == D && d.rough == rough &&
           d.fmult == fmult && *d.model == model && *d.X == X;
  }
  void store(const RayleighDuct& d, double w, double k, const TauSolve& s) {
    valid = true;
    w_in = w;
    kappa = k;
    G = d.G;
    Tt0 = d.Tt0;
    Tt_exit = d.Tt_exit;
    L = d.L;
    D = d.D;
    rough = d.rough;
    fmult = d.fmult;
    model = *d.model;
    X = *d.X;
    ts = s;
    has_partials = false;
  }
};
// A few recent solves: the channel solve's own march memo can serve the root's
// march, so the solve last stored need not be the root's.
struct TauCache {
  std::array<TauCacheEntry, 8> e{};
  std::size_t next = 0;
  TauCacheEntry* find(const RayleighDuct& d, double w, double k) {
    for (auto& x : e) {
      if (x.matches(d, w, k)) {
        return &x;
      }
    }
    return nullptr;
  }
  void store(const RayleighDuct& d, double w, double k, const TauSolve& s) {
    e[next % e.size()].store(d, w, k, s);
    ++next;
  }
};
thread_local TauCache tau_cache;

// T from the march's end on double marches: the root of u_N(T) = 1 by a
// secant from T_start (tau_predict), its first step from the continuum
// slope (the march is autonomous in tau), bracketed from below by T = 0 and
// from above by any T that overshoots (tau_cross, where the overshoot
// happened, is the next T). The march ends choked instead where it reaches
// sigma = 0 within its last step at u < 1. Returns T with the finished
// march's end.
template <typename DwDx>
TauSolve tau_solve(const RayleighDuct& d, double w_in, double kappa, const DwDx& dw_dx,
                   double T_start = 1.0) {
  if (const TauCacheEntry* c = tau_cache.find(d, w_in, kappa)) {
    return c->ts;
  }
  const double L = d.L;
  const TauClock<double> ck = tau_clock(kappa, 1.0 - d.Tt_exit / d.Tt0);
  // u_N <= 1 at T <= 1 (du/dtau <= 1), but sigma can reach 0 sooner.
  double T = (std::isfinite(T_start) && T_start > 0.0) ? T_start : 1.0;
  double T_lo = 0.0;
  double T_hi = std::numeric_limits<double>::infinity();
  double T_prev = -1.0;
  double r_prev = 0.0;
  const double s_in = std::sqrt(2.0 * w_in);
  // A sonic inlet (G past the isentropic limit) chokes at u = 0.
  auto inlet_choke = [&]() {
    TauSolve out;
    out.T = 0.0;
    out.w_exit = L * std::min(dw_dx(0.0, 0.0), 0.0);
    out.w_min = out.w_exit;
    out.i_min = kRayleighTauSteps;
    out.choked = true;
    tau_cache.store(d, w_in, kappa, out);
    return out;
  };
  if (!(s_in > 0.0)) {
    return inlet_choke();
  }
  TauEnd<double> best{0.0, s_in, s_in, s_in, w_in, w_in};
  double T_best = T;
  double r_best = std::numeric_limits<double>::infinity();
  // Which end comes first. The unchoked end solves u_N(T) = 1, a
  // continuous residual. A crossing of sigma = 0 at u < 1 proposes the
  // choked end at the crossing's tau, but only proposes it: whether a
  // march crosses near a sonic throat depends on its step (a longer T dips
  // through a throat that a shorter one passes). A march is choked only
  // where it ends within one step of its own crossing (already crossed in
  // its last step, or sigma_N + h dsigma/dtau <= 0 ahead), and the finish
  // solves sigma = 0 inside that step.
  bool choked_best = false;
  // |r| one and two evaluations back: where it has not halved over two, the
  // secant is creeping along a flat u_N (a march lingering at a saddle) and
  // the solve bisects instead, as the cold scan's subsonic_end does.
  double r_1 = std::numeric_limits<double>::infinity();
  double r_2 = r_1;
  TauNear near_u;
  TauNear near_s;
  bool hi_by_stage = false;
  int hi_i = -1;
  int hi_k = 0;
  // Residuals at the bracket ends (#1379). An overshooting march stops where
  // u passes 1 and has no u_N; continued at its slope there it would end at
  // u_N - 1 ~ g_cross (T - tau_cross), which brackets the root from above
  // for a false-position step. tau_cross alone is no root estimate: the
  // clock maps tau to x = L tau / T, so a longer march crosses earlier
  // (#1379's duct A: crossings at 52.4 for a root at 55.7, the solve
  // alternating between them for 12 marches).
  double r_lo = std::numeric_limits<double>::quiet_NaN();
  double r_hi = std::numeric_limits<double>::quiet_NaN();
  for (int it = 0; it < kRayleighTauMaxIter; ++it) {
    // |du/dtau| = |sigma q| <= 1, so a continuous u_N(T) cannot miss u = 1 by
    // more than kRayleighTauEndTol at both ends of a bracket that narrow: u_N
    // jumps inside it (a march that ends at a throat's saddle, where
    // dsigma/dtau ~ 0, neither reaches u = 1 nor crosses sigma = 0 in its
    // last step), and bisecting on only closes in on the jump.
    if (!(T_hi - T_lo > kRayleighTauEndTol)) {
      break;
    }
    const TauEnd<double> e = tau_march<double>(w_in, ck, T, d, dw_dx);
    if (e.overshoot) {
      hi_by_stage = e.by_stage;
      hi_i = e.stage_i;
      hi_k = e.stage_k;
      T_hi = T;
      r_hi = (e.g_cross > 0.0 && e.tau_cross < T) ? e.g_cross * (T - e.tau_cross)
                                                 : std::numeric_limits<double>::quiet_NaN();
      double T_fp = -1.0;
      if (r_hi > 0.0 && r_lo < 0.0) {
        T_fp = T_lo - r_lo * (T_hi - T_lo) / (r_hi - r_lo);
      }
      if (T_fp > T_lo && T_fp < T_hi) {
        T = T_fp;
      } else {
        T = (e.tau_cross > T_lo && e.tau_cross < T_hi) ? e.tau_cross : 0.5 * (T_lo + T_hi);
      }
      T_prev = -1.0;
      continue;
    }
    if (e.u < 1.0) {
      double g, ds;
      tau_rhs(e.u, e.s, ck, L, dw_dx, g, ds);
      if (!(e.s + e.h_step * std::min(ds, 0.0) > 0.0)) {
        best = e;
        T_best = T;
        r_best = 0.0;
        choked_best = true;
        near_s.note(e, T, e.s);
        break;
      }
    }
    const double r = e.u - 1.0;
    near_u.note(e, T, r);
    if (std::abs(r) < r_best) {
      best = e;
      T_best = T;
      r_best = std::abs(r);
    }
    if (std::abs(r) <= kRayleighTauEndTol) {
      break;
    }
    if (r < 0.0) {
      T_lo = T;
      r_lo = r;
    } else {
      T_hi = T;
      r_hi = r;
    }
    const bool creeping = std::abs(r) > 0.5 * r_2;
    r_2 = r_1;
    r_1 = std::abs(r);
    double slope;
    if (T_prev > 0.0 && r != r_prev) {
      slope = (r - r_prev) / (T - T_prev);
    } else if (r < 0.0 && r_hi > 0.0 && std::isfinite(T_hi)) {
      slope = (r_hi - r) / (T_hi - T);
    } else {
      double g, ds;
      tau_rhs(e.u, e.s, ck, L, dw_dx, g, ds);
      slope = g;
    }
    double T_next = (slope > 0.0 && !creeping) ? T - r / slope : -1.0;
    // Near a sonic exit u_N(T) meets 1 almost tangentially: sigma falls nearly
    // linearly in tau, so 1 - u ~ sigma^2 / (2 |dsigma/dtau| / q) and a secant
    // (or the continuum slope) only halves the gap each march (5-9 marches on
    // the C3X example's exit chokes, 46 % of its tau steps in solves of 10 or
    // more). The march is autonomous in tau, so its end carries the next two
    // Taylor terms of u: du/dtau = g = sigma q and d2u/dtau2 ~ q dsigma/dtau
    // (q varies slowly against sigma there). The step solves
    // u + g D + a D^2 = 1, a = q dsigma/dtau / 2 < 0, for the root nearest
    // D = 0, written to cancel nothing as r -> 0. Where it has no real root
    // (the end lingers at a saddle, sigma turning back up) the secant stands,
    // as it does while the solve creeps, and the bracket guard below applies.
    if (!creeping && e.s > 0.0) {
      double g, ds;
      tau_rhs(e.u, e.s, ck, L, dw_dx, g, ds);
      const double a = 0.5 * (g / e.s) * ds;
      const double disc = g * g - 4.0 * a * r;
      if (g > 0.0 && a < 0.0 && disc >= 0.0) {
        T_next = T - 2.0 * r / (g + std::sqrt(disc));
      }
    }
    if (!std::isfinite(T_hi)) {
      // No march has gone past the end yet: from a saddle, where the slope
      // is ~0, the step went to 230 times the root (#1379's duct A: T =
      // 12,733 for a root at 55.7, then eight halvings back).
      T_next = std::min(T_next, kRayleighTauGrowth * std::max(T_lo, T));
    }
    if (!(T_next > T_lo && T_next < T_hi)) {
      T_next = std::isfinite(T_hi) ? 0.5 * (T_lo + T_hi) : kRayleighTauGrowth * std::max(T_lo, T);
    }
    T_prev = T;
    r_prev = r;
    T = T_next;
  }
  // A choked march is accepted anywhere within one step of its crossing; T
  // then moves on to the root of sigma_N(T) = 0, as it does to u_N(T) = 1
  // unchoked, so that T*_p = -sigma_p / sigma_T in tau_T_partials is T's own
  // tangent (an accepted T itself followed the secant's history, not the
  // inputs: dG/dP 3.7e-2 off in the weak-cooling blend). Bracketed from below
  // by the accepted T while its sigma_N > 0, else by the solve's T_lo (no march
  // there crossed: review round 3, where the bracket closed on an accepted T
  // past its crossing and left sigma_N at -5e-2), and from above by any march
  // that crossed before its end; dsigma_N/dT is dsigma/dtau at the end
  // (autonomous). A march that reaches u = 1 first hands T to u_N(T) = 1.
  if (choked_best) {
    double Tc_lo = best.s > 0.0 ? T_best : T_lo;
    double Tc_hi = T_hi;
    double Tc = T_best;
    TauEnd<double> ec = best;
    bool unchoked_first = false;
    for (int it = 0; it < kRayleighTauMaxIter && std::abs(ec.s) > kRayleighTauEndTol; ++it) {
      double g, ds;
      tau_rhs(ec.u, ec.s, ck, L, dw_dx, g, ds);
      if (ec.s > 0.0) {
        Tc_lo = std::max(Tc_lo, Tc);
      } else {
        Tc_hi = std::min(Tc_hi, Tc);
      }
      double T_next = (ds < 0.0) ? Tc - ec.s / ds : -1.0;
      if (!(T_next > Tc_lo && T_next < Tc_hi)) {
        T_next = std::isfinite(Tc_hi) ? 0.5 * (Tc_lo + Tc_hi) : Tc_lo + best.h_step;
      }
      if (!(Tc_hi - Tc_lo > kRayleighTauEndTol)) {
        break;
      }
      const TauEnd<double> e = tau_march<double>(w_in, ck, T_next, d, dw_dx);
      if (e.overshoot) {
        Tc_hi = T_next;
        continue;
      }
      if (!(e.u < 1.0)) {
        // u reaches 1 at T_next while sigma_N(Tc_lo) > 0: the unchoked end
        // comes first. T solves u_N(T) = 1 on [Tc_lo, T_next] instead (du/dtau
        // = sigma q at the end), as the main solve would have; bisecting onto
        // the u = 1 boundary in sigma took 22-31 marches (on the C3X vane
        // example 39 % of refinements and 94 % of their marches).
        double a = Tc_lo;
        double b = T_next;
        double Tu = T_next;
        TauEnd<double> eu = e;
        near_u.note(e, T_next, e.u - 1.0);
        // Converged in T (Newton step below the end tolerance), not in u:
        // near a sonic exit u_N(T) is flat, and |u_N - 1| <= tol would leave
        // T loose by tol / (sigma q) (dG/dP 1.3 times its difference
        // allowance on the blend duct).
        for (int k = 0; k < kRayleighTauMaxIter && b - a > kRayleighTauEndTol; ++k) {
          double gu, dsu;
          tau_rhs(eu.u, eu.s, ck, L, dw_dx, gu, dsu);
          if (!(std::abs(eu.u - 1.0) > kRayleighTauEndTol * gu)) {
            break;
          }
          double Tn = (gu > 0.0) ? Tu - (eu.u - 1.0) / gu : -1.0;
          if (!(Tn > a && Tn < b)) {
            Tn = 0.5 * (a + b);
          }
          const TauEnd<double> e2 = tau_march<double>(w_in, ck, Tn, d, dw_dx);
          if (!e2.overshoot) {
            near_u.note(e2, Tn, e2.u - 1.0);
          }
          if (e2.overshoot || !(e2.u < 1.0)) {
            b = Tn;
          } else {
            a = Tn;
          }
          if (!e2.overshoot && std::abs(e2.u - 1.0) < std::abs(eu.u - 1.0)) {
            eu = e2;
            Tu = Tn;
          }
        }
        ec = eu;
        Tc = Tu;
        unchoked_first = true;
        break;
      }
      near_s.note(e, T_next, e.s);
      if (std::abs(e.s) < std::abs(ec.s)) {
        ec = e;
        Tc = T_next;
      } else if (e.s > 0.0) {
        Tc_lo = T_next;
      } else {
        Tc_hi = T_next;
      }
    }
    best = ec;
    T_best = Tc;
    choked_best = !unchoked_first;
  }
  // The end that comes first: a choked finish that lands past u = 1, or an
  // unchoked one past sigma = 0, belongs to the other branch.
  if (!std::isfinite(r_best)) {
    return inlet_choke();
  }
  TauEnd<double> fin = best;
  bool carried = !choked_best && tau_carry(fin, ck, d, dw_dx);
  bool edge = carried && hi_by_stage;
  const bool ok = tau_finish(fin, ck, d, dw_dx, choked_best);
  if (!ok || (choked_best ? fin.u > 1.0 : fin.s < 0.0)) {
    TauEnd<double> other = best;
    const bool other_carried = choked_best && tau_carry(other, ck, d, dw_dx);
    if (tau_finish(other, ck, d, dw_dx, !choked_best) || !ok) {
      choked_best = !choked_best;
      fin = other;
      carried = other_carried;
      edge = false;
    }
  }
  TauSolve out;
  out.T = T_best;
  out.w_exit = fin.w;
  out.w_min = fin.w_min;
  out.i_min = fin.i_min;
  out.choked = choked_best;
  out.carried = carried;
  out.edge = edge;
  out.edge_i = edge ? hi_i : -1;
  out.edge_k = edge ? hi_k : 0;
  // The solve stops anywhere within kRayleighTauEndTol of the root, and the
  // finished end still moves with T through the steps' spacing (F_T), so
  // where the solve's iteration count changes the end stepped (7.3e-8 Pt0
  // on #1388's 9.7 K duct). The end is carried onto the root along the
  // secant through the finished ends of the two evaluations nearest it:
  // w(T*) = w_b - r_b (w_b - w_2) / (r_b - r_2), which leaves the stop's
  // trace at second order (r_b r_2) with no extra march. Its tangent is
  // the one the passes already take, F_p - F_T u_p / u_T: the derivative of
  // the first-order correction at fixed T.
  //
  // The second evaluation must lie within one of its own march steps of the
  // best: its finish moves at most h_step (clamp_h), and from further away it
  // ends short of the exit, so the secant carries a first-order error instead
  // (#1428 review: a solve that converged in one jump from r = -7e-3 shifted
  // P_exit by 5e-9 Pt0). Where it does not, one more march at the best end's
  // Newton point T_b - r_b / (dr/dtau) gives a second evaluation next to the
  // root.
  const TauNear& nr = choked_best ? near_s : near_u;
  const double r_b = choked_best ? best.s : best.u - 1.0;
  TauEnd<double> e2{};
  double r2 = 0.0;
  bool have2 = false;
  if (!carried && r_b != 0.0 && std::abs(r_b) <= kRayleighTauEndTol) {
    if (nr.n == 2 && nr.T[0] == T_best && nr.T[1] != T_best && nr.r[1] != r_b &&
        std::abs(nr.T[1] - T_best) <= nr.e[1].h_step) {
      e2 = nr.e[1];
      r2 = nr.r[1];
      have2 = true;
    } else {
      double g, ds;
      tau_rhs(best.u, best.s, ck, L, dw_dx, g, ds);
      const double slope = choked_best ? ds : g;
      const double T2 = T_best - r_b / slope;
      // The same one-step rule: a slope too flat for Newton to land next to
      // the root (a choked end at a throat's saddle) gets no shift.
      if (std::isfinite(T2) && T2 > 0.0 && T2 != T_best &&
          std::abs(T2 - T_best) <= best.h_step) {
        e2 = tau_march<double>(w_in, ck, T2, d, dw_dx);
        r2 = choked_best ? e2.s : e2.u - 1.0;
        have2 = !e2.overshoot && r2 != r_b;
      }
    }
  }
  if (have2) {
    TauEnd<double> fin2 = e2;
    const bool ok2 = tau_finish(fin2, ck, d, dw_dx, choked_best);
    if (ok2 && (choked_best ? !(fin2.u > 1.0) : !(fin2.s < 0.0))) {
      const double shift = -r_b * (fin.w - fin2.w) / (r_b - r2);
      out.w_exit = fin.w + shift;
      out.w_shift = shift;
      if (fin.i_min == kRayleighTauSteps) {
        out.w_min = out.w_exit;
      }
    }
  }
  tau_cache.store(d, w_in, kappa, out);
  return out;
}

// The total tangent of the finished end w_exit = F(p, T*(p)), T* the root of
// the unfinished end u_N(T) = 1 (sigma_N(T) = 0 where the march is choked;
// u below stands for whichever): F_p (the caller's pass at fixed T,
// finished) plus F_T T*_p, T*_p = -u_p / u_T, F_T and u_T from one DualT<1>
// pass seeded on T. The finish step pins the end, but the spacing of the N steps still
// moves with T, and T with the inputs (dropping this term left dG/dTt_exit
// 6.6e-5 off on the trough at 76 kPa, 298.88 K, against 1e-7 with it).
// Returns (F_T, u_T), cached with the
// solve they belong to.
template <typename DwDx1>
std::pair<double, double> tau_T_partials(const RayleighDuct& d, double w_in, double kappa,
                                         double T, bool choked, const DwDx1& dw_dx1,
                                         bool edge = false, int edge_i = -1, int edge_k = 0) {
  TauCacheEntry* c = tau_cache.find(d, w_in, kappa);
  const bool same =
      c != nullptr && c->ts.T == T && c->ts.choked == choked && c->ts.edge == edge;
  if (same && c->has_partials) {
    return {c->F_T, c->u_T};
  }
  const TauClock<DualT<1>> ck =
      tau_clock(DualT<1>::constant(kappa), DualT<1>::constant(1.0 - d.Tt_exit / d.Tt0));
  TauEnd<DualT<1>> e = tau_march<DualT<1>>(DualT<1>::constant(w_in), ck, DualT<1>::seed(T, 0), d,
                                           dw_dx1, true, edge_i, edge_k);
  // The end condition's T partial: u_N = 1, or sigma_N = 0 where choked, or
  // at an edge the largest stage's u = u_max (the end then carried on).
  const double u_T = edge ? e.u_stage.d[0] : (choked ? e.s.d[0] : e.u.d[0]);
  if (edge) {
    tau_carry(e, ck, d, dw_dx1);
  }
  tau_finish(e, ck, d, dw_dx1, choked);
  if (same) {
    c->has_partials = true;
    c->F_T = e.w.d[0];
    c->u_T = u_T;
  }
  return {e.w.d[0], u_T};
}

// main's single forward grid, fwd_grid's nodes with the tangents of the
// caller's temperatures.
template <typename S>
void single_fwd_grid(std::array<S, kRayleighMaxNodes>& xn, double L, const S& Tt0,
                     const S& Tte) {
  const FwdGrid& g = fwd_grid(val_of(Tt0), val_of(Tte));
  for (int k = 0; k <= kRayleighSteps; ++k) {
    xn[k] = L * (lift_any(g.u[k], g.du_dTt0[k], Tt0) + lift_any(0.0, g.du_dTte[k], Tte));
  }
}

// The forward grid's last step, onto the exit, is two-stage Gauss-Legendre
// (order 4, as RK4), whose stages sit inside the step (#1375). The grid is
// stretched so that a near-sonic exit's last step runs w from ~1.4 h |N|
// down to ~0, and RK4's fourth stage, at the step's end, then lands within
// ~3e-9 of the exit's w. dw/dx goes as N + c sqrt(2 w) (clamped at M = 1
// below w = 0), so where that stage crosses w = 0 the exit w has a sqrt
// cusp in the inputs. On a duct marched by the grid alone that happens past
// its onset (exit w ~ -3e-9), where nothing reads it; in the blend band tau
// keeps the flow subsonic until the grid's w reaches -phi times their gap
// (-1.6e-8 at #1375's 592 K duct's onset, phi 0.59), so the cusp lands in G(P): a
// 3.5 % step of dP_exit/dG and a trapezoid residue of 4.1e-4 of the slope.
// Gauss-Legendre's stages sit at 0.21 h and 0.79 h, where w is still ~0.2
// of its value at the step's start: they reach w = 0 only at an exit w of
// about -0.27 of that (-8.6e-6 there), deep past any onset.
// The stage equations are solved by kRayleighGaussIters functional
// iterations from k1, a fixed count (a smooth map of the inputs, no stopping
// test). Each cuts the exit's error by ~1e-4 at blend-597's near-sonic exit.
// Scanned on #1361's F2/F4/F6 ducts and the two blend ducts at 0.99 ..
// 0.99999 of G* (38 near-sonic exits), P_exit against 12 iterations: 0
// iterations (explicit Euler) 2.6e-7, 1 3.4e-11, 2 3.3e-15, 3 to 8
// identical; one above the first identical count. On #1387's grid, over
// nine exit chokes at the same fractions (six heated 1.7-3.9x): 0 2.7e-6,
// 1 1.3e-9, 2 5.2e-13, 3 and 4 identical.
constexpr int kRayleighGaussIters = 4;
template <typename S, typename Rhs>
S gauss_last_step(const S& w, const S& x0, const S& h, const S& k1, const Rhs& rhs) {
  constexpr double kS3 = 0.28867513459481287;  // sqrt(3) / 6
  S K1 = k1;
  S K2 = k1;
  for (int it = 0; it < kRayleighGaussIters; ++it) {
    const S n1 = rhs(w + h * (0.25 * K1 + (0.25 - kS3) * K2), x0 + (0.5 - kS3) * h);
    const S n2 = rhs(w + h * ((0.25 + kS3) * K1 + 0.25 * K2), x0 + (0.5 + kS3) * h);
    K1 = n1;
    K2 = n2;
  }
  return w + 0.5 * h * (K1 + K2);
}

// The near-sonic stretch (#1334). Where cooling nearly cancels friction at
// M = 1, N has an interior maximum N_max just below zero, and the zero of
// dw/dx sits at w ~ 1e-6 to 1e-5 there: the trajectory that binds runs along
// it. dw/dx rises steeply with w (on the blend duct at 626 K from -1.15 at
// w = 0 to +3.9 at w = 1e-4), so the trajectories either side of it part
// within a fraction of the duct; the reference's w_min jumps from 7e-6 to 0
// across 2e-11 of G on the trough. At 32 cells per segment neither the
// exit's march nor a throat's two-ended one resolved that stretch: G*
// rippled (the blend duct's exit chokes at 625.6-628.7 K: trapezoid residues
// to 1e-2 of a 0.1 K step; the trough's throat: G* to 2.4e-6 and dG/dTt_exit
// of the wrong sign). Splitting the march next to the maximum and clustering both
// segments there takes those to 1.7e-7 and 2.6e-7 of the step at the same
// 32 steps per segment (a 32-step prototype against LSODA, #1361's F5 and F3
// sweeps). The split sits on the level set N(x_L) = N_max - c lam_L / L just
// upstream of the maximum: its tangent then needs first derivatives only
// (by the envelope theorem dN_max/dp = N_p(x_m)), where the maximum's own
// needs N's second; as c -> 0 it tends to dx_m/dp. c from 1e-4 to 1e-6 all
// leave 1.7-2.8e-7 on both sweeps, 1e-2 leaves 2 on the trough: 1e-5.
// With the backward marches at 96 cells (#1365) the stretch is resolved
// further from the maximum: worst trapezoid residue on F5's near-sonic sweep
// 2.2e-7 for every c from 1e-6 to 1e-2, 2.4e-7 at 3e-2, 8.4e-6 at 0.1 and
// 4.9e-4 at 0.3 (the trough's sweeps 1.6e-7 throughout). Bound by
// test_fanno_throat_harness_1334's F5 near-sonic sweep, which fails at 0.1
// (at 1e-2 on the 32-cell march).
// The split engages by g = -N_max L / lam_L, the share of friction's pull at
// M = 1 that cooling leaves (about k/cv = 1.5 for friction alone): fully for
// g <= Lo, not at all for g >= Hi, C1 in log g between. The near-sonic ducts
// measured have g = 0.0015-0.14 (the trough, the blend duct at 626-660 K);
// the 9 of #1361's 1044 sampled exit chokes with an interior maximum at all
// have g >= 1.54, so every sampled exit choke keeps main's march bit for bit.
constexpr int kRayleighManifoldScan = 32;
constexpr double kRayleighManifoldLevel = 1e-5;
constexpr double kRayleighManifoldGateLo = 0.05;
constexpr double kRayleighManifoldGateHi = 0.5;

struct ManifoldSplit {
  bool present = false;
  double x_m = 0.0;
  double x_L = 0.0;
  // The next largest maximum (-1: none), for the fade where the two tie.
  double x_m2 = -1.0;
};

// The split's position fades, all in level depths D = c lam_L / L, so it
// reaches zero wherever the split would otherwise appear or vanish (#1362
// review): e_0 = (N_max - N(0)) / D over [1, 2] (x_L reaches the inlet at
// e_0 = 1), e_b = (N_max - N(b)) / D over [0, 1] (the maximum reaches b),
// each while N is monotone between that end and the maximum, and the margin
// over the next maximum over [0, 1] (the largest changes).
constexpr double kRayleighManifoldFadeInlet = 1.0;

// C1 smoothstep: 0 at u <= 0, 1 at u >= 1, with its slope.
std::pair<double, double> smoothstep_value(double u) {
  if (!(u > 0.0)) {
    return {0.0, 0.0};
  }
  if (!(u < 1.0)) {
    return {1.0, 0.0};
  }
  return {u * u * (3.0 - 2.0 * u), 6.0 * u * (1.0 - u)};
}

template <typename S>
S smoothstep(const S& u) {
  const auto [v, slope] = smoothstep_value(val_of(u));
  return lift_any(v, slope, u);
}

// phi(g) in [0, 1] and dphi/dg: 1 at g <= Lo (and for a bump, g <= 0), 0 at
// g >= Hi.
std::pair<double, double> manifold_gate_value(double g) {
  if (!(g > kRayleighManifoldGateLo)) {
    return {1.0, 0.0};
  }
  if (!(g < kRayleighManifoldGateHi)) {
    return {0.0, 0.0};
  }
  const double span = std::log(kRayleighManifoldGateHi / kRayleighManifoldGateLo);
  const double u = std::log(g / kRayleighManifoldGateLo) / span;
  return {1.0 - u * u * (3.0 - 2.0 * u), -6.0 * u * (1.0 - u) / (span * g)};
}

template <typename S>
S manifold_gate(const S& g) {
  const auto [phi, slope] = manifold_gate_value(val_of(g));
  return lift_any(phi, slope, g);
}

// The maximum of f on [a, b] by golden-section search, to tol.
template <typename Fn>
std::pair<double, double> golden_max(const Fn& f, double a, double b, double tol) {
  constexpr double kInvPhi = 0.6180339887498949;
  double c = b - kInvPhi * (b - a);
  double e = a + kInvPhi * (b - a);
  double fc = f(c);
  double fe = f(e);
  while (b - a > tol) {
    if (fc >= fe) {
      b = e;
      e = c;
      fe = fc;
      c = b - kInvPhi * (b - a);
      fc = f(c);
    } else {
      a = c;
      c = e;
      fc = fe;
      e = a + kInvPhi * (b - a);
      fe = f(e);
    }
  }
  return (fc >= fe) ? std::pair<double, double>{c, fc} : std::pair<double, double>{e, fe};
}

// dN/dx at x (N = dw/dx at w = 0 depends on x through Tt(x)).
double sonic_slope_dx(const RayleighDuct& d, double x) {
  const double dTt_dx = (d.Tt_exit - d.Tt0) / d.L;
  return rayleigh_dw_dx_impl<Dual4>(Dual4::constant(0.0), Dual4::seed(d.Tt0 + dTt_dx * x, 2),
                                    Dual4::constant(dTt_dx), Dual4::constant(d.G), d)
             .d[2] *
         dTt_dx;
}

// The near-sonic stretch of a backward march over [0, b], if it engages: N's
// largest interior maximum and the level point x_L upstream of it.
ManifoldSplit find_manifold(const RayleighDuct& d, double Pt0, double b) {
  if (!(d.Tt_exit < d.Tt0) || !(b > 0.0)) {
    return {};
  }
  const double lam_L = rayleigh_friction_length<double>(d, d.G, d.Tt_exit, Pt0);
  if (!(lam_L > 0.0)) {
    return {};
  }
  auto N = [&](double x) { return sonic_slope(d, x); };
  std::array<double, kRayleighManifoldScan + 1> Ng{};
  for (int j = 0; j <= kRayleighManifoldScan; ++j) {
    Ng[j] = N(b * j / kRayleighManifoldScan);
  }
  // Every local maximum of the samples, the ends included, refined on its
  // bracket. An end counts only where N's slope there points into the duct,
  // so the maximum moves continuously from a sample to its neighbour and
  // out through either end; a monotone N costs one slope.
  const double h = b / kRayleighManifoldScan;
  double x_m = -1.0;
  double N_max = -std::numeric_limits<double>::infinity();
  double x_m2 = -1.0;
  double N_max2 = -std::numeric_limits<double>::infinity();
  for (int j = 0; j <= kRayleighManifoldScan; ++j) {
    const bool up = (j == 0) || Ng[j] >= Ng[j - 1];
    const bool down = (j == kRayleighManifoldScan) || Ng[j] >= Ng[j + 1];
    if (!up || !down) {
      continue;
    }
    if (j == 0 && !(sonic_slope_dx(d, 0.0) > 0.0)) {
      continue;
    }
    if (j == kRayleighManifoldScan && !(sonic_slope_dx(d, b) < 0.0)) {
      continue;
    }
    const auto [xj, Nj] =
        golden_max(N, h * std::max(j - 1, 0), std::min(h * (j + 1), b), 1e-13 * b);
    if (Nj > N_max) {
      x_m2 = x_m;
      N_max2 = N_max;
      x_m = xj;
      N_max = Nj;
    } else if (Nj > N_max2) {
      x_m2 = xj;
      N_max2 = Nj;
    }
  }
  if (x_m < 0.0) {
    return {};
  }
  if (!(-N_max * d.L / lam_L < kRayleighManifoldGateHi)) {
    return {};
  }
  if (x_m2 >= 0.0 && !(N_max - N_max2 < kRayleighManifoldLevel * lam_L / d.L)) {
    x_m2 = -1.0;
  }
  const double target = N_max - kRayleighManifoldLevel * lam_L / d.L;
  double lo = x_m;
  double f_lo = N_max - target;
  while (f_lo > 0.0 && lo > 0.0) {
    lo = std::max(lo - h, 0.0);
    f_lo = N(lo) - target;
  }
  if (f_lo > 0.0) {
    return {};
  }
  const double x_L =
      brent([&](double x) { return N(x) - target; }, lo, x_m, f_lo, N_max - target, 1e-15);
  if (!(x_L > 0.0)) {
    return {};
  }
  return ManifoldSplit{true, x_m, x_L, x_m2};
}

// The split point of a march over [0, b] at its near-sonic stretch, in the
// caller's scalar: on the level set x_L, moved toward b by the gate phi(g),
// and b itself where none engages. lam_L is the friction length at Tt_exit,
// N_fixed(x) N at a fixed x with its partials there. The level set's tangent
// is dx_L/dp = (dN_max/dp - c dlam_L/dp / L - N_p(x_L)) / N_x(x_L).
// The split's weight in [0, 1] on [0, b]: manifold_gate(g) with its fades.
// 0 where no maximum is present. Also the measure of a near-sonic stretch
// for the exit's forward onset (exit_gate, #1374).
template <typename S, typename NFixed>
S manifold_split_weight(const RayleighDuct& d, const ManifoldSplit& ms, const S& b,
                        const S& lam_L, const NFixed& N_fixed) {
  if (!ms.present) {
    return const_of<S>(0.0);
  }
  const double L = d.L;
  const S Nm = N_fixed(ms.x_m);
  const S D = kRayleighManifoldLevel * lam_L / L;
  S phi = manifold_gate(-Nm * L / lam_L);
  // N at the moving end b: its partials there plus N_x db/dp.
  const double bv = val_of(b);
  const S N_b = N_fixed(bv) + sonic_slope_dx(d, bv) * (b - const_of<S>(bv));
  // An end fades only while N runs monotonically from it to the maximum (N's
  // slope there pointing at x_m): only then can the maximum or x_L leave
  // through it. Otherwise a minimum lies between, and the level set holds.
  if (sonic_slope_dx(d, 0.0) > 0.0) {
    phi = phi * smoothstep((Nm - N_fixed(0.0)) / D - kRayleighManifoldFadeInlet);
  }
  if (sonic_slope_dx(d, bv) < 0.0) {
    phi = phi * smoothstep((Nm - N_b) / D);
  }
  if (ms.x_m2 >= 0.0) {
    phi = phi * smoothstep((Nm - N_fixed(ms.x_m2)) / D);
  }
  return phi;
}

template <typename S, typename NFixed>
S manifold_split_point(const RayleighDuct& d, double Pt0, const S& b, const S& lam_L,
                       const NFixed& N_fixed) {
  const ManifoldSplit ms = find_manifold(d, Pt0, val_of(b));
  if (!ms.present) {
    return b;
  }
  const double L = d.L;
  const S Nm = N_fixed(ms.x_m);
  const S res = Nm - kRayleighManifoldLevel * lam_L / L - N_fixed(ms.x_L);
  const S x_L = const_of<S>(ms.x_L) + (res - const_of<S>(val_of(res))) / sonic_slope_dx(d, ms.x_L);
  const S phi = manifold_split_weight(d, ms, b, lam_L, N_fixed);
  return (val_of(phi) > 0.0) ? b - (b - x_L) * phi : b;
}

// A throat's weight in the grids: 1 for x* up to the last scan cell before
// the exit, falling C1 to 0 at x* = L. A rise leaving the duct through x = L
// hands over to the exit, whose march is one-ended; both marches fade a
// throat's two-ended inlet clustering out across that cell, so the throat's
// grid becomes the exit's as x* -> L and G* does not step where the exit
// takes over (#1362 review round 2: 1e-7 of G on the trough at L 0.028227 m).
template <typename S>
S throat_weight(const S& xs, double L) {
  const double cell = L / kRayleighCandidateScan;
  return 1.0 - smoothstep((xs - (L - cell)) / cell);
}

template <int N>
DualT<N> rayleigh_dw_dx_t(const DualT<N>& w, const DualT<N>& Tt, double dTt_dx, double G,
                          const RayleighDuct& d, const MixTangent<N>& m);
template <int N>
DualT<N> rayleigh_dw_dx_t_m2(const DualT<N>& M2, const DualT<N>& inv_M2, const DualT<N>& Tt,
                             double dTt_dx, double G, const RayleighDuct& d,
                             const MixTangent<N>& m);

// The primal march's inputs in double: w_in, the gas's gamma and the
// friction length at Tt_exit, tau's weight and kappa (kappa only where the
// weight is open). The tangent passes take T from tau_solve on exactly these
// values, so they hit the primal's cache entry whatever was called between.
struct TauInputs {
  double M_in = 0.0, w_in = 0.0, gamma = 0.0, lam_L = 0.0, phi = 0.0, kappa = 0.0;
};

TauInputs tau_inputs(const RayleighDuct& d, double Pt0) {
  TauInputs ti;
  ti.M_in = fanno_inlet_mach(Pt0, d.Tt0, d.G, *d.X);
  ti.w_in = w_of_mach2(ti.M_in * ti.M_in);
  const double cp_e = cp(d.Tt_exit, *d.X);
  ti.gamma = cp_e / (cp_e - thermo::R_GAS);
  ti.lam_L = rayleigh_friction_length<double>(d, d.G, d.Tt_exit, Pt0);
  ti.phi = tau_weight<double>(d, ti.w_in, ti.lam_L, ti.gamma, std::log(d.Tt0 / d.Tt_exit));
  if (ti.phi > 0.0) {
    const double lam_0 = rayleigh_friction_length<double>(d, d.G, d.Tt0, Pt0);
    ti.kappa = tau_kappa<double>(ti.gamma, lam_0, ti.lam_L, d.Tt0, d.Tt_exit);
  }
  return ti;
}

// The secant's first T: T = int_0^1 du / g(w(u)) = int_0^1 (1 + kappa / s(w)) du
// along main's single 32-step grid, w linear between its nodes, 4-point Gauss
// per interval. A pure function of the inputs, like T = 1 it replaces, so the
// solve stays history-free; on F1's subsonic probes 95 % land within one tau
// step of the solved T, and the solve takes 27-46 % fewer RK4 steps on
// #1361's named ducts. Where the single grid goes sonic (w clamped at 0 here)
// it only predicts worse, and the secant's brackets still hold.
double tau_predict(const RayleighDuct& d, const TauInputs& ti) {
  const double dTt_dx = (d.Tt_exit - d.Tt0) / d.L;
  std::array<double, kRayleighMaxNodes> xq{};
  single_fwd_grid<double>(xq, d.L, d.Tt0, d.Tt_exit);
  double wq = ti.w_in, Tp = 0.0;
  const TauClock<double> ck = tau_clock(ti.kappa, 1.0 - d.Tt_exit / d.Tt0);
  const double d4 = std::pow(kRayleighTauDelta, 4);
  static const double gx[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563,
                               0.8611363115940526};
  static const double gw[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461,
                               0.3478548451374538};
  auto Tt_q = [&](double x) { return d.Tt0 + dTt_dx * x; };
  for (int i = 0; i < kRayleighSteps; ++i) {
    const double x0 = xq[i], x1 = xq[i + 1], hh = x1 - x0;
    const double k1 = rayleigh_dw_dx(wq, Tt_q(x0), dTt_dx, d);
    const double k2 = rayleigh_dw_dx(wq + 0.5 * hh * k1, Tt_q(x0 + 0.5 * hh), dTt_dx, d);
    const double k3 = rayleigh_dw_dx(wq + 0.5 * hh * k2, Tt_q(x0 + 0.5 * hh), dTt_dx, d);
    const double k4 = rayleigh_dw_dx(wq + hh * k3, Tt_q(x1), dTt_dx, d);
    const double w1 = wq + hh / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    for (int q = 0; q < 4; ++q) {
      const double t = 0.5 * (1.0 + gx[q]);
      const double wt = std::max(0.0, wq + t * (w1 - wq));
      const double ss = std::sqrt(std::sqrt(wt * wt + d4));
      const double sg = std::max(std::sqrt(2.0 * wt), kSqrt2Tau * kRayleighTauDelta);
      Tp += 0.5 * gw[q] * (hh / d.L) * (kSqrt2Tau * (ss + ti.kappa) / sg) /
            ck.theta((x0 + t * hh) / d.L);
    }
    wq = w1;
  }
  return Tp;
}

// tau_solve on the primal's inputs, with the kernel's dw/dx in double.
TauSolve tau_solve_primal(const RayleighDuct& d, const TauInputs& ti) {
  const double dTt_dx = (d.Tt_exit - d.Tt0) / d.L;
  const double T_start =
      tau_cache.find(d, ti.w_in, ti.kappa) != nullptr ? 1.0 : tau_predict(d, ti);
  return tau_solve(
      d, ti.w_in, ti.kappa,
      [&](double sg, double x) {
        const auto [M2, inv_M2] = mach2_of_sigma<double>(sg);
        return rayleigh_dw_dx_m2<double>(M2, inv_M2, d.Tt0 + dTt_dx * x, dTt_dx, d.G, d);
      },
      T_start);
}

// (F_T, u_T) of tau_T_partials at the primal's inputs and T.
std::pair<double, double> tau_T_partials_primal(const RayleighDuct& d, const TauInputs& ti,
                                                double T, bool choked, bool edge = false,
                                                int edge_i = -1, int edge_k = 0) {
  const double dTt_dx = (d.Tt_exit - d.Tt0) / d.L;
  const MixTangent<1> m0 = mix_tangent<1>(*d.X, nullptr, 0);
  return tau_T_partials(d, ti.w_in, ti.kappa, T, choked,
                        [&](const DualT<1>& sg, const DualT<1>& x) {
                          const auto [M2, inv_M2] = mach2_of_sigma<DualT<1>>(sg);
                          return rayleigh_dw_dx_t_m2<1>(M2, inv_M2, d.Tt0 + dTt_dx * x, dTt_dx,
                                                        d.G, d, m0);
                        },
                        edge, edge_i, edge_k);
}

// The zero-flow trajectory (#1348, #1205). As G -> 0 the flow is at rest: P
// = Pt0 and T = Tt(x), so 1/M^2 = q(x) = Pt0^2 a^2(Tt) / (G^2 R^2 Tt^2) and
// w = q - 1 - ln q. The march's own dw/dx goes to dw0/dx = (q - 1)
// (a^2_T / a^2 - 2 / Tt) dTt/dx there, a rational function of x that RK4 on
// 32 graded steps integrates only to ~1e-6 relative over a fivefold cooling.
// The exit relation turns w's relative error into half of it in P_exit, a
// drive Pt0 - P_exit that stays at that fraction of Pt0 as G -> 0 instead of
// vanishing (F1-1051 +1.6e-7 Pt0, F1-441 -5.2e-7, #1205's 1027 cooled ducts
// a median 6.2e-7 at Tt_exit/Tt0 0.2-0.3; 64 steps took the first two to
// 1.3e-8 and 3.5e-9, so it is truncation). The forward marches therefore
// carry the ratio y = (w + c) / (w0 + c), which is 1 at zero flow whatever c:
//   dy/dx = (dw/dx - y dw0/dx) / (w0 + c).
// Same ODE, same grid and stages; only the variable RK4 sees differs.
//
// The ratio, not the difference w - w0 that #1348 took (#1395): w0 grows by
// Tt0 / Tt_exit along a cooled duct while w falls to 0 at the choke, so the
// difference carried w0's truncation error onto a w thousands of times
// smaller (G* up to 1.6e-3 off below 0.05 Tt0). In the ratio dw0/dx comes
// weighted by y, and leaves with w.
//
// c keeps the divisor positive: w0 >= 0 for any q, and touches 0 at q = 1,
// which only a heated duct's probes far above the choke reach. With c = 1
// the state is 1/M^2 + ln M^2. Scan against LSODA, p95 / max: G* of 103 exit
// chokes cooled to 0.03-1 Tt0, and P_exit / Pt0 at 0.9 G* on kFwdGridHeat's
// 201 heated ducts (G* there and on F1's 1047 exit chokes does not move):
//   difference   1.3e-4 / 1.6e-3   4.5e-8 / 6.7e-8
//   c 0, 1       3.3e-7 / 1.9e-6   2.3e-8 / 6.3e-8
//   c 10         3.3e-7 / 1.9e-6   2.5e-8 / 6.1e-8
//   c 1e3        3.3e-7 / 1.9e-6   4.2e-8 / 6.7e-8
//   c 1e5        1.9e-6 / 3.7e-4   4.5e-8 / 6.7e-8
// As c grows the ratio turns into the difference; test_fanno_cooled_choke_1395
// fails from 1e4.
constexpr double kZeroFlowOffset = 1.0;

template <typename S>
struct ZeroFlowW {
  S w0;
  S dw0;

  // y of w, w of y, and dy/dx of dw/dx.
  S y_of(const S& w) const { return (w + kZeroFlowOffset) / (w0 + kZeroFlowOffset); }
  S w_of(const S& y) const { return y * (w0 + kZeroFlowOffset) - kZeroFlowOffset; }
  S dy_of(const S& dw, const S& y) const { return (dw - y * dw0) / (w0 + kZeroFlowOffset); }
};

inline double log1p_any(double x) { return std::log1p(x); }
template <int N>
solver::DualN<N> log1p_any(const solver::DualN<N>& x) {
  return solver::dlog1p(x);
}

// w0 and dw0/dx from the gas's R, a^2(Tt) and d(a^2)/dT at Tt, in the
// caller's scalar.
template <typename S>
ZeroFlowW<S> zero_flow_w(const S& Tt, const S& dTt_dx, const S& G, const S& Pt0, const S& R,
                         const S& a2, const S& a2T) {
  // Pt0 / (G R Tt) first: squaring each side first under- or overflows at
  // extreme scales (Pt0 1e-170 gave 0 / 0).
  const S r = Pt0 / (G * R * Tt);
  const S dq = r * r * a2 - 1.0;
  return {dq - log1p_any(dq), dq * (a2T / a2 - 2.0 / Tt) * dTt_dx};
}

ZeroFlowW<double> zero_flow_w(double Tt, double dTt_dx, double G, double Pt0,
                              const std::vector<double>& X) {
  return zero_flow_w<double>(Tt, dTt_dx, G, Pt0, specific_gas_constant(X), sound_speed_sq(Tt, X),
                             sound_speed_sq_dT(Tt, X));
}

// In Dual4 over (G, Pt0, Tt0, Tt_exit), at fixed composition.
ZeroFlowW<Dual4> zero_flow_w(const Dual4& Tt, const Dual4& dTt_dx, const Dual4& G,
                             const Dual4& Pt0, const std::vector<double>& X) {
  const double a2T = sound_speed_sq_dT(Tt.v, X);
  return zero_flow_w<Dual4>(Tt, dTt_dx, G, Pt0, Dual4::constant(specific_gas_constant(X)),
                            lift_dual(sound_speed_sq(Tt.v, X), a2T, Tt),
                            lift_dual(a2T, sound_speed_sq_d2T(Tt.v, X), Tt));
}

// Along a composition direction, at fixed (G, Pt0, Tt0, Tt_exit).
ZeroFlowW<DualT<1>> zero_flow_w(const DualT<1>& Tt, double dTt_dx, double G, double Pt0,
                                const MixTangent<1>& m) {
  return zero_flow_w<DualT<1>>(Tt, DualT<1>::constant(dTt_dx), DualT<1>::constant(G),
                               DualT<1>::constant(Pt0), gas_constant_t<1>(m),
                               sound_speed_sq_t<1>(Tt, m), sound_speed_sq_dT_t<1>(Tt, m));
}

// The forward march (#1363): main's single grid where tau's weight is 0, the
// tau march where it is 1, and w_exit and min w blended by it between.
// single_only: main's single grid wherever, the search's probes
// (rayleigh_raw_flow's polish).
MarchEnd march_zeta(const RayleighDuct& d, double Pt0, bool single_only = false) {
  MarchEnd out;
  const TauInputs ti = tau_inputs(d, Pt0);
  out.M_in = ti.M_in;
  const double w_in = ti.w_in;
  const double dTt_dx = (d.Tt_exit - d.Tt0) / d.L;
  const double phi = single_only ? 0.0 : ti.phi;
  TauSolve ts;
  if (phi > 0.0) {
    ts = tau_solve_primal(d, ti);
    if (phi >= 1.0) {
      out.w_exit = ts.w_exit;
      out.zeta_min = zeta_of_w(ts.w_min);
      out.max_inside = ts.i_min < kRayleighTauSteps;
      out.zeta_peak = out.zeta_min;
      return out;
    }
  }
  double w = w_in;
  double wmin = w;
  int imin = 0;
  std::array<double, kRayleighMaxNodes> ws{};
  std::array<double, kRayleighMaxNodes> dws{};
  std::array<double, kRayleighMaxNodes> xn{};
  ws[0] = w;
  single_fwd_grid<double>(xn, d.L, d.Tt0, d.Tt_exit);
  const int n = kRayleighSteps;
  auto Tt_at = [&](double x) { return d.Tt0 + dTt_dx * x; };
  // RK4 on y (zero_flow_w); nodes and slopes stay in w.
  auto z_at = [&](double x) { return zero_flow_w(Tt_at(x), dTt_dx, d.G, Pt0, *d.X); };
  auto rhs_y = [&](double y, double x, const ZeroFlowW<double>& z) {
    return z.dy_of(rayleigh_dw_dx(z.w_of(y), Tt_at(x), dTt_dx, d), y);
  };
  ZeroFlowW<double> z0 = z_at(xn[0]);
  double y = z0.y_of(w);
  for (int i = 0; i < n; ++i) {
    const double x0 = xn[i];
    const double x1 = xn[i + 1];
    const double h = x1 - x0;
    const ZeroFlowW<double> z1 = z_at(x1);
    dws[i] = rayleigh_dw_dx(w, Tt_at(x0), dTt_dx, d);
    const double k1 = z0.dy_of(dws[i], y);
    if (i + 1 == n) {
      y = gauss_last_step<double>(y, x0, h, k1,
                                  [&](double yy, double xx) { return rhs_y(yy, xx, z_at(xx)); });
    } else {
      const ZeroFlowW<double> zm = z_at(x0 + 0.5 * h);
      const double k2 = rhs_y(y + 0.5 * h * k1, x0 + 0.5 * h, zm);
      const double k3 = rhs_y(y + 0.5 * h * k2, x0 + 0.5 * h, zm);
      const double k4 = rhs_y(y + h * k3, x1, z1);
      y += h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    }
    w = z1.w_of(y);
    z0 = z1;
    ws[i + 1] = w;
    if (w < wmin) {
      wmin = w;
      imin = i + 1;
    }
  }
  if (phi > 0.0) {
    out.w_exit = phi * ts.w_exit + (1.0 - phi) * w;
    out.zeta_min = zeta_of_w(phi * ts.w_min + (1.0 - phi) * wmin);
    out.max_inside = ts.i_min < kRayleighTauSteps || imin < n;
    out.zeta_peak = out.zeta_min;
    return out;
  }
  out.w_exit = w;
  out.zeta_min = zeta_of_w(wmin);
  out.max_inside = imin < n;
  out.zeta_peak = out.zeta_min;
  if (out.max_inside) {
    // Cubic Hermite minimum on the interval bracketing dw/dx = 0 around imin:
    // fourth-order accurate and C1 across node crossings (by the envelope
    // theorem, matching value and first derivatives when dw/dx = 0 at a node),
    // avoiding 3-node Lagrange stencil jumps when imin shifts.
    dws[n] = rayleigh_dw_dx(w, d.Tt_exit, dTt_dx, d);
    int k = -1;
    if (imin > 0 && dws[imin - 1] <= 0.0 && dws[imin] >= 0.0) {
      k = imin - 1;
    } else if (dws[imin] <= 0.0 && dws[imin + 1] >= 0.0) {
      k = imin;
    }
    if (k >= 0) {
      const double h = xn[k + 1] - xn[k];
      const double y0 = ws[k], y1 = ws[k + 1];
      const double s0 = dws[k], s1 = dws[k + 1];
      const double a = 6.0 * (y0 - y1) + 3.0 * h * (s0 + s1);
      const double b = -6.0 * (y0 - y1) - 4.0 * h * s0 - 2.0 * h * s1;
      const double c = h * s0;
      const double disc = std::max(0.0, b * b - 4.0 * a * c);
      const double r = std::sqrt(disc);
      const double denom = b + r;
      const double t =
          (b >= 0.0) ? ((denom > 0.0) ? (-2.0 * c / denom) : 0.0) : ((-b + r) / (2.0 * a));
      const double tc = std::clamp(t, 0.0, 1.0);
      const double yv = y0 + tc * (h * s0 + tc * ((3.0 * (y1 - y0) - h * (2.0 * s0 + s1)) +
                                                  tc * (2.0 * (y0 - y1) + h * (s0 + s1))));
      out.zeta_peak = zeta_of_w(yv);
    }
  }
  return out;
}

double exit_mach(const MarchEnd& m) { return std::sqrt(mach2_of_w(m.w_exit)); }

// Exit pressure (static, or stagnation if exit_total) of the march at G.
double rayleigh_exit_pressure(const RayleighDuct& d, const MarchEnd& m, bool exit_total) {
  return d.G * exit_per_flux(exit_mach(m), d.Tt_exit, *d.X, exit_total);
}

struct RayleighProblem {
  double Pt0, Tt0, Tt_exit, P, L, D, rough, fmult;
  const std::vector<double>* X;
  const std::string* model;
  bool exit_total;
  double G_guess;
  const std::vector<std::vector<double>>* dirs;
  bool with_derivatives;

  RayleighDuct duct(double G, double Tt0x, double Tt_ex, const std::vector<double>* Xx) const {
    return RayleighDuct{G, Tt0x, Tt_ex, L, D, rough, fmult, Xx, model};
  }
};

// w at the inlet of the trajectory that is sonic exactly at the exit, marched
// BACKWARD from w = 0 (M = 1) at x = L. Going upstream w only rises (dw/dx < 0
// at a reachable sonic exit), smoothly and linearly in x for Fanno friction
// across arbitrary f L / D (#1337), so no stage ever leaves the subsonic
// branch or overshoots M = 0.
// The backward march from a sonic start (w = 0) at xs to the inlet (see
// back_march): RK4 from the exit, Radau IIA from a throat (#1365).
// crosses_sonic: the trajectory crosses the sonic line before the inlet, so
// the start is not a choke an inlet flow can reach (design v2 A.5). Marching
// upstream, w can fall toward zero only where N = dw/dx(w = 0) > 0: where
// N < 0 the flow accelerates at M = 1, and upstream of that point w rises. So
// a stretch of nodes at w <= 0 (with the node on either side, between which
// the march crossed) counts only where N >= 0 somewhere inside it; elsewhere
// it is the march's overshoot past a near-sonic dip. A bump of N narrower
// than the nodes' spacing (the blend duct from 625.6 K) leaves the nodes
// themselves where N < 0, hence the stretch. Both occur at similar depths:
//   - the blend duct's exit candidate at 624-626.5 K (the reference chokes at
//     N's rise): nodes to -6e-4 inside N's bump; accurately marched, the
//     trajectory ends on the sonic point at N's fall (x/L 0.71);
//   - the laminar trough's throat (L 0.01624-0.01625 m): nodes to -1.3e-4 at
//     x/L 0.114, where N = -0.21, with G* 5e-7 from the reference.
// Only computed in double (the choke rule); the tangent marches skip it.
// Whether N >= 0 somewhere on [a, b]: nine samples, then Brent's minimiser
// of -N from the largest, stopped as soon as N >= 0.
template <typename Fn>
bool n_reaches_zero(const Fn& N, double a, double b) {
  constexpr int kSamples = 8;
  double x_best = a;
  double N_best = -std::numeric_limits<double>::infinity();
  for (int k = 0; k <= kSamples; ++k) {
    const double x = a + (b - a) * k / kSamples;
    const double n = N(x);
    if (n >= 0.0) {
      return true;
    }
    if (n > N_best) {
      N_best = n;
      x_best = x;
    }
  }
  const double lo = std::max(a, x_best - (b - a) / kSamples);
  const double hi = std::min(b, x_best + (b - a) / kSamples);
  return std::isfinite(
      brent_min_to_zero([&](double x) { return -N(x); }, lo, hi, x_best, 1e-15 * std::abs(b)));
}

template <typename S>
struct BackMarch {
  S w_in;
  bool crosses_sonic;
};

template <int N>
DualT<N> rayleigh_dw_dx_t_m2(const DualT<N>& M2, const DualT<N>& inv_M2, const DualT<N>& Tt,
                             double dTt_dx, double G, const RayleighDuct& d,
                             const MixTangent<N>& m);

// A throat's backward march is stiff next to the sonic line (#1365): near
// the saddle dw/dx ~ N_x (x - x*) + c sqrt(2 w), so its eigenvalue in w is
// c / (2 sqrt(2 w)), unbounded as w -> 0, and on the two-ended grid's first
// steps h lambda reached -390 (RK4 is stable to -2.78). RK4's stages then
// alternated across w = 0 with growing amplitude, each crossing taking the
// sqrt corner, which bent dG*/dp in sub-mK windows. The march takes Radau
// IIA (L-stable) instead: no stage sits at the cell's start,
// so none samples the saddle itself, and the stage equations are solved in
// the signed sonic coordinate sigma (w = sigma |sigma| / 2), in which dw/dx
// is smooth through M = 1, so no stage meets a corner either. The tangent of
// a cell is the implicit function theorem's: the stage residuals' partials
// at the converged sigma, through the stage Jacobian, first derivatives only.
// Three-stage Radau IIA (order 5, as RK4 needs: two stages, order 3, left
// G* 1.2e-9 above the forward march's onset on #1334's hotcold throats).
constexpr int kRadauStages = 3;
struct RadauTableau {
  std::array<double, kRadauStages> c;
  std::array<std::array<double, kRadauStages>, kRadauStages> a;
};
inline const RadauTableau& radau_tableau() {
  static const RadauTableau t = [] {
    const double r6 = std::sqrt(6.0);
    RadauTableau u{};
    u.c = {(4.0 - r6) / 10.0, (4.0 + r6) / 10.0, 1.0};
    u.a[0] = {(88.0 - 7.0 * r6) / 360.0, (296.0 - 169.0 * r6) / 1800.0, (-2.0 + 3.0 * r6) / 225.0};
    u.a[1] = {(296.0 + 169.0 * r6) / 1800.0, (88.0 + 7.0 * r6) / 360.0, (-2.0 - 3.0 * r6) / 225.0};
    u.a[2] = {(16.0 - r6) / 36.0, (16.0 + r6) / 36.0, 1.0 / 9.0};
    return u;
  }();
  return t;
}
// Newton on the stage sigmas stops once its step is below kRadauNewtonTol of
// the largest stage |sigma|, or once the step stops halving (the residual's
// rounding floor: next to the saddle dw/dx is a cancellation of terms far
// larger than itself) while below kRadauStallTol of it. Scanned on #1365's
// reproducer (0.1 mK sweep through 298.698-298.6995 K) and #1334's hotcold
// and long throats, against 1e-14:
//   NewtonTol 1e-8 .. 1e-16: G* and its tangents within 2.4e-14, residue
//     unchanged (2.6e-6); iterations 78.6k (1e-8), 86.1k (1e-10), 111k
//     (1e-14), 131k (1e-16): flat, so the cheaper end of the plateau.
//   StallTol: on the trough at 298.6985 K, Pt0 120018-120019.7 Pa at 0.01 Pa
//     plus a 25 x 9 grid around it, 1 .. 1e-2: no cell fails, G within
//     1.5e-14; 1e-3: 3 cells fail (non-binding candidates); 1e-4: 521 fail
//     and G* is off by up to 9.5e-6 (PR #1418 review: a near-double zero of
//     N puts the first cell's stages at ~1e-13, where dw/dx is at its
//     rounding quantum and Newton cycles at 1.5e-4 .. 7.4e-4 of their size);
//     1e-8: the reproducer's slope is off by 1e-2. 1e-1: inside the plateau.
//   NewtonMax: at most 15 iterations used where Newton converges; a cycle
//     never ends, which the stall test, not the cap, must catch.
constexpr double kRadauNewtonTol = 1e-10;
constexpr int kRadauNewtonMax = 40;
constexpr double kRadauStallTol = 1e-1;
using RadauVec = std::array<double, kRadauStages>;
using RadauMat = std::array<RadauVec, kRadauStages>;

// x = M^-1 b by Gaussian elimination with partial pivoting (small, dense).
inline RadauVec radau_solve(RadauMat M, RadauVec b) {
  for (int k = 0; k < kRadauStages; ++k) {
    int p = k;
    for (int i = k + 1; i < kRadauStages; ++i) {
      if (std::abs(M[i][k]) > std::abs(M[p][k])) {
        p = i;
      }
    }
    std::swap(M[k], M[p]);
    std::swap(b[k], b[p]);
    for (int i = k + 1; i < kRadauStages; ++i) {
      const double f = M[i][k] / M[k][k];
      for (int j = k; j < kRadauStages; ++j) {
        M[i][j] -= f * M[k][j];
      }
      b[i] -= f * b[k];
    }
  }
  RadauVec x{};
  for (int k = kRadauStages - 1; k >= 0; --k) {
    double s = b[k];
    for (int j = k + 1; j < kRadauStages; ++j) {
      s -= M[k][j] * x[j];
    }
    x[k] = s / M[k][k];
  }
  return x;
}

struct RadauThroat {
  const RayleighDuct& d;
  MixTangent<1> m;
  double dTt_dx;

  explicit RadauThroat(const RayleighDuct& duct)
      : d(duct), m(mix_tangent<1>(*duct.X, nullptr, 0)),
        dTt_dx((duct.Tt_exit - duct.Tt0) / duct.L) {}

  double Tt(double x) const { return d.Tt0 + dTt_dx * x; }
  static double sigma_of(double w) {
    return (w >= 0.0) ? std::sqrt(2.0 * w) : -std::sqrt(-2.0 * w);
  }
  // dw/dx at (sigma, x) and its slope in sigma.
  std::pair<double, double> F(double sg, double x) const {
    DualT<1> s = DualT<1>::constant(sg);
    s.d[0] = 1.0;
    const auto [M2, inv_M2] = mach2_of_sigma<DualT<1>>(s);
    const DualT<1> f =
        rayleigh_dw_dx_t_m2<1>(M2, inv_M2, DualT<1>::constant(Tt(x)), dTt_dx, d.G, d, m);
    return {f.v, f.d[0]};
  }
  // N_x = dN/dx at the sonic line.
  double N_x(double x) const {
    DualT<1> t = DualT<1>::constant(Tt(x));
    t.d[0] = dTt_dx;
    const auto [M2, inv_M2] = mach2_of_sigma<DualT<1>>(DualT<1>::constant(0.0));
    return rayleigh_dw_dx_t_m2<1>(M2, inv_M2, t, dTt_dx, d.G, d, m).d[0];
  }
  // The separatrix's slope at the saddle: with sigma = m (x* - x),
  // sigma dsigma/dx = N_x (x - x*) + F_sigma sigma gives
  // m^2 + F_sigma m - N_x = 0; the subsonic branch upstream is its positive
  // root. Newton's start in the first cell only: the stage equations fix it.
  double saddle_slope(double xs) const {
    const double c = F(0.0, xs).second;
    const double disc = c * c + 4.0 * N_x(xs);
    return (disc > 0.0) ? 0.5 * (-c + std::sqrt(disc)) : 0.0;
  }
};

// One Radau IIA cell from (x0, w0) over h; sg: Newton's start for the
// stage sigmas. Returns w at x0 + h (the last stage: stiffly accurate).
template <typename S, typename RhsSig, typename TtAt>
S radau_throat_cell(const RadauThroat& rt, const S& w0, const S& x0, const S& h, RadauVec sg,
                    const RhsSig& rhs_sig, const TtAt& Tt_at) {
  const RadauTableau& tb = radau_tableau();
  const double w0v = val_of(w0);
  const double x0v = val_of(x0);
  const double hv = val_of(h);
  RadauVec xs{};
  for (int i = 0; i < kRadauStages; ++i) {
    xs[i] = x0v + tb.c[i] * hv;
  }
  RadauMat J{};
  auto jacobian = [&](const RadauVec& fs) {
    for (int i = 0; i < kRadauStages; ++i) {
      for (int j = 0; j < kRadauStages; ++j) {
        J[i][j] = -hv * tb.a[i][j] * fs[j];
      }
      J[i][i] += std::abs(sg[i]);
    }
  };
  bool converged = false;
  double step_prev = std::numeric_limits<double>::infinity();
  for (int it = 0; it < kRadauNewtonMax; ++it) {
    RadauVec f{}, fs{}, R{};
    for (int j = 0; j < kRadauStages; ++j) {
      std::tie(f[j], fs[j]) = rt.F(sg[j], xs[j]);
    }
    for (int i = 0; i < kRadauStages; ++i) {
      double acc = 0.0;
      for (int j = 0; j < kRadauStages; ++j) {
        acc += tb.a[i][j] * f[j];
      }
      R[i] = 0.5 * sg[i] * std::abs(sg[i]) - w0v - hv * acc;
    }
    jacobian(fs);
    const RadauVec dl = radau_solve(J, R);
    double step = 0.0;
    double size = 0.0;
    for (int i = 0; i < kRadauStages; ++i) {
      step = std::max(step, std::abs(dl[i]));
      size = std::max(size, std::abs(sg[i]));
    }
    // Stalled on the residual's rounding floor (next to the saddle dw/dx is
    // a cancellation of terms far larger than itself): the step stops
    // halving; keep the iterate before it.
    if (step > 0.5 * step_prev && step <= kRadauStallTol * size) {
      converged = true;
      break;
    }
    for (int i = 0; i < kRadauStages; ++i) {
      sg[i] -= dl[i];
    }
    if (step <= kRadauNewtonTol * size) {
      converged = true;
      break;
    }
    step_prev = step;
  }
  if (!converged) {
    return const_of<S>(std::numeric_limits<double>::quiet_NaN());
  }
  constexpr int kLast = kRadauStages - 1;
  const double w1v = 0.5 * sg[kLast] * std::abs(sg[kLast]);
  if constexpr (std::is_same_v<S, double>) {
    return w1v;
  } else {
    // dsigma = -J^-1 R_p at the converged stages: row kLast of J^-1, from
    // J^T y = e_kLast.
    RadauVec fs{};
    for (int j = 0; j < kRadauStages; ++j) {
      fs[j] = rt.F(sg[j], xs[j]).second;
    }
    jacobian(fs);
    RadauMat JT{};
    for (int i = 0; i < kRadauStages; ++i) {
      for (int j = 0; j < kRadauStages; ++j) {
        JT[i][j] = J[j][i];
      }
    }
    RadauVec e{};
    e[kLast] = 1.0;
    const RadauVec y = radau_solve(JT, e);
    std::array<S, kRadauStages> fS;
    for (int j = 0; j < kRadauStages; ++j) {
      fS[j] = rhs_sig(const_of<S>(sg[j]), Tt_at(x0 + tb.c[j] * h));
    }
    S dsg = const_of<S>(0.0);
    for (int i = 0; i < kRadauStages; ++i) {
      S acc = const_of<S>(0.0);
      for (int j = 0; j < kRadauStages; ++j) {
        acc = acc + tb.a[i][j] * fS[j];
      }
      const S Ri = -1.0 * w0 - h * acc;
      dsg = dsg - y[i] * (Ri - val_of(Ri));
    }
    return w1v + std::abs(sg[kLast]) * dsg;
  }
}

// The backward march from a sonic start (w = 0) at b to the inlet, over
// double or DualN: one code path for the primal, the Dual4 tangent and the
// composition tangent (design v2 B). b = L is the exit choke, by RK4 on
// rayleigh_node_x (back_w_inlet); 0 < b < L is a throat,
// by Radau IIA (radau_throat_cell) on the two-ended grid, its start moving
// with x*(p) (dx*/dp = -N_p / N_x). A near-sonic stretch splits it at x_sp:
// the base map on [0, x_sp], a two-ended segment on [x_sp, b].
// The caller's scalar supplies: rhs(w, Tt) and Tt_at(x); lam_b and lam_L, the
// friction lengths at the start and at Tt_exit; lam_T(Tt), the friction
// length at Tt; N_fixed(x), N at a fixed point x with its partials there.
// crosses_sonic: the trajectory crosses the sonic line before the inlet, so
// the start is not a choke an inlet flow can reach (design v2 A.5). Marching
// upstream, w can fall toward zero only where N = dw/dx(w = 0) > 0: where
// N < 0 the flow accelerates at M = 1, and upstream of that point w rises. So
// a stretch of nodes at w <= 0 (with the node on either side, between which
// the march crossed) counts only where N >= 0 somewhere inside it; elsewhere
// it is the march's overshoot past a near-sonic dip. A bump of N narrower
// than the nodes' spacing leaves the nodes themselves where N < 0, hence the
// stretch. Both occur at similar depths:
//   - the blend duct's exit candidate at 624-625.5 K (N's rise binds): nodes
//     to -6e-4 inside N's bump; accurately marched, the trajectory ends on
//     the sonic point at N's fall (x/L 0.71);
//   - the laminar trough's throat (L 0.01624-0.01625 m): nodes to -1.3e-4 at
//     x/L 0.114, where N = -0.21, with G* 5e-7 from the reference.
// Only computed in double (the choke rule); the tangent marches skip it.
// Depth in w a backward march's dip must pass below the sonic line to count
// as crossing it (back_march's validity test). Where two throats bind at the
// same flux, the trajectory from one meets the other's saddle at w = 0; at
// 96 cells the march then dips to -1.3e-11 (the trough, P 76 kPa, Tt_exit
// 298.8702 K) and read as a crossing, the choke search fell back to the
// forward edge and returned choked at 5e-7 from LSODA's unchoked root. Scan of
// this value (the Fanno throat tests and the 540 ducts of #1396/#1398, G* and
// unchoked G): 0 .. 1e-11 fail that point; 1e-10 .. 1e-1 pass and move no
// result. With the test turned off (1e30) the whole Python suite passes, and
// G* through that binding switch (298.80 .. 298.95 K) stays within 4.6e-13 of
// LSODA at every value: at 96 cells no case found needs the test. Dips
// logged over the Fanno, Rayleigh and channel tests: on that trough, whose
// probes near the co-binding flux dip continuously, 6e-14 .. 7e-4; on every
// other duct 4.8e-7 .. 7.4e-3 (1629 of 1642 deeper than 1e-4). 1e-8 sits three
// decades above the touch and well under any other duct's dip. Bound from
// below by test_fanno_tau_march_1363 (binding-switch-76kPa); nothing measured
// binds it from above.
constexpr double kRayleighSonicTouch = 1e-8;

template <typename S, typename Rhs, typename RhsSig, typename TtAt, typename LamT, typename NFixed>
BackMarch<S> back_march(const RayleighDuct& d, double Pt0, const S& b, bool throat, const S& lam_b,
                        const S& lam_L, const Rhs& rhs, const RhsSig& rhs_sig, const TtAt& Tt_at,
                        const LamT& lam_T, const NFixed& N_fixed, bool validity = true) {
  const double L = d.L;
  const S alpha_b = throat ? lift_any(std::log1p(val_of(lam_b) * val_of(b) / L),
                                      1.0 / (1.0 + val_of(lam_b) * val_of(b) / L), lam_b * b / L)
                           : lift_any(std::log1p(val_of(lam_b)), 1.0 / (1.0 + val_of(lam_b)), lam_b);
  const S x_sp = manifold_split_point(d, Pt0, b, lam_L, N_fixed);
  const bool split = val_of(x_sp) < val_of(b);
  const int n = split ? 2 * kRayleighBackSteps : kRayleighBackSteps;
  std::array<S, kRayleighMaxNodes> xn{};
  // A throat near the exit fades toward the exit's one-ended map (psi = 1 at
  // x* = L, where one_ended_node is rayleigh_node_x).
  const S psi = throat ? 1.0 - throat_weight(b, L) : const_of<S>(0.0);
  const bool fade = val_of(psi) > 0.0;
  if (!split) {
    for (int i = 0; i <= n; ++i) {
      if (!throat) {
        xn[i] = rayleigh_node_x<S>(i, L, alpha_b);
      } else {
        xn[i] = two_ended_node<S>(i, const_of<S>(0.0), b, alpha_b);
        if (fade) {
          xn[i] = xn[i] + (one_ended_node<S>(i, b, alpha_b) - xn[i]) * psi;
        }
      }
    }
  } else {
    const S lam_sp = lam_T(Tt_at(x_sp)) * x_sp / L;
    const S alpha_a = lift_any(std::log1p(val_of(lam_sp)), 1.0 / (1.0 + val_of(lam_sp)), lam_sp);
    const S lam_2 = lam_b * (b - x_sp) / L;
    const S alpha_2 = lift_any(std::log1p(val_of(lam_2)), 1.0 / (1.0 + val_of(lam_2)), lam_2);
    for (int i = 0; i <= kRayleighBackSteps; ++i) {
      xn[i] = throat ? two_ended_node<S>(i, const_of<S>(0.0), x_sp, alpha_a)
                     : one_ended_node<S>(i, x_sp, alpha_a);
      if (fade) {
        xn[i] = xn[i] + (one_ended_node<S>(i, x_sp, alpha_a) - xn[i]) * psi;
      }
      xn[kRayleighBackSteps + i] = two_ended_node<S>(i, x_sp, b, alpha_2);
    }
  }
  std::array<double, kRayleighMaxNodes> wv{};
  wv[n] = 1.0;  // the start itself is sonic by construction
  // A throat marches by Radau IIA; the exit by RK4 (kRayleighBackSteps cells
  // per segment for both).
  // Across the fade cell, where a throat's grid becomes the exit's, so does
  // its march: w_in = psi RK4 + (1 - psi) Radau, nodes alike, so G* does not
  // step where the exit takes over.
  S w_radau = const_of<S>(0.0);
  std::array<double, kRayleighMaxNodes> wv_radau{};
  if (throat) {
    RadauThroat rt(d);
    const RadauTableau& tb = radau_tableau();
    double sg_prev = 0.0;
    double h_prev = 0.0;
    for (int i = n; i > 0; --i) {
      const S& x0 = xn[i];
      const S h = xn[i - 1] - x0;
      const double sg0 = rt.sigma_of(val_of(w_radau));
      const double slope =
          (i == n) ? -rt.saddle_slope(val_of(x0)) : (sg0 - sg_prev) / h_prev;
      RadauVec sg{};
      for (int j = 0; j < kRadauStages; ++j) {
        sg[j] = sg0 + slope * tb.c[j] * val_of(h);
      }
      w_radau = radau_throat_cell<S>(rt, w_radau, x0, h, sg, rhs_sig, Tt_at);
      sg_prev = sg0;
      h_prev = val_of(h);
      wv_radau[i - 1] = val_of(w_radau);
    }
  }
  S w = const_of<S>(0.0);
  if (!throat || fade) {
    for (int i = n; i > 0; --i) {
      const S& x0 = xn[i];
      const S& x1 = xn[i - 1];
      const S h = x1 - x0;
      const S k1 = (throat && i == n) ? const_of<S>(0.0) : rhs(w, Tt_at(x0));
      const S k2 = rhs(w + 0.5 * h * k1, Tt_at(x0 + 0.5 * h));
      const S k3 = rhs(w + 0.5 * h * k2, Tt_at(x0 + 0.5 * h));
      const S k4 = rhs(w + h * k3, Tt_at(x1));
      w = w + h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
      wv[i - 1] = val_of(w);
    }
  }
  if (throat) {
    if (fade) {
      const double pv = val_of(psi);
      w = psi * w + (1.0 - psi) * w_radau;
      for (int i = 0; i < n; ++i) {
        wv[i] = pv * wv[i] + (1.0 - pv) * wv_radau[i];
      }
    } else {
      w = w_radau;
      for (int i = 0; i < n; ++i) {
        wv[i] = wv_radau[i];
      }
    }
  }
  bool crosses = false;
  if constexpr (std::is_same_v<S, double>) {
    // A Radau cell whose Newton failed (NaN) gives no trajectory from this
    // start: never a valid choke candidate.
    if (std::isnan(w)) {
      return {w, true};
    }
    if (!validity) {
      return {w, crosses};
    }
    auto N = [&](double x) { return rhs(0.0, Tt_at(x)); };
    for (int i = n - 1; i >= 0 && !crosses; --i) {
      if (!(wv[i] <= 0.0)) {
        continue;
      }
      int j = i;  // the run of nodes at w <= 0 from i upstream
      while (j > 0 && wv[j - 1] <= 0.0) {
        --j;
      }
      // A touch is not a crossing: where two throats bind at the same flux,
      // the trajectory from one meets the other's saddle at w = 0, and the
      // march's own error puts nodes a hair below it.
      double w_lo = 0.0;
      for (int k = j; k <= i; ++k) {
        w_lo = std::min(w_lo, wv[k]);
      }
      // The start itself (N = 0 at a throat) is not part of the stretch.
      crosses = w_lo < -kRayleighSonicTouch &&
                n_reaches_zero(N, xn[std::max(j - 1, 0)], xn[std::min(i + 1, n - 1)]);
      i = j;
    }
  }
  return {w, crosses};
}

// The exit choke's backward march (b = L). validity: compute crosses_sonic
// (a root solve's evaluations do not read it).
BackMarch<double> back_exit(const RayleighDuct& d, double Pt0, bool validity = true) {
  const double dTt_dx = (d.Tt_exit - d.Tt0) / d.L;
  const double lam_L = rayleigh_friction_length<double>(d, d.G, d.Tt_exit, Pt0);
  return back_march<double>(
      d, Pt0, d.L, false, lam_L, lam_L,
      [&](double w, double Tt) { return rayleigh_dw_dx(w, Tt, dTt_dx, d); },
      [&](double sg, double Tt) {
        const auto [M2, inv_M2] = mach2_of_sigma<double>(sg);
        return rayleigh_dw_dx_m2<double>(M2, inv_M2, Tt, dTt_dx, d.G, d);
      },
      [&](double x) { return d.Tt0 + dTt_dx * x; },
      [&](double Tt) { return rayleigh_friction_length<double>(d, d.G, Tt, Pt0); },
      [&](double x) { return sonic_slope(d, x); }, validity);
}

double back_w_inlet(const RayleighDuct& d, double Pt0) { return back_exit(d, Pt0, false).w_in; }

double inlet_w(double Pt0, double Tt0, double G, const std::vector<double>& X) {
  const double M = fanno_inlet_mach(Pt0, Tt0, G, X);
  return w_of_mach2(M * M);
}

// w_inlet(G, Pt0, Tt0) with exact implicit derivatives from
// isentropic_flux(Pt0, Tt0, M_in, X) = G.
Dual4 inlet_w_dual(double Pt0, double Tt0, double G, const std::vector<double>& X) {
  const double M = fanno_inlet_mach(Pt0, Tt0, G, X);
  const double M2 = M * M;
  Dual4 out;
  out.v = w_of_mach2(M2);
  if (M <= 0.0 || M >= 1.0) {
    return out;
  }
  const FluxSlopes fs = isentropic_flux_slopes(Pt0, Tt0, M, X);
  // dw/dM = dw/d(M^2) * 2M = -2 (1 - M^2) / M^3
  const double dw_dM = -2.0 * (1.0 - M2) / (M2 * M);
  const double scale = dw_dM / fs.dM;
  out.d[0] = scale;
  out.d[1] = -scale * (G / Pt0);
  out.d[2] = -scale * fs.dTt;
  out.d[3] = 0.0;
  return out;
}

// Exact tangent of rayleigh_dw_dx with respect to (G, Pt0, Tt0, Tt_exit).
Dual4 rayleigh_dw_dx_dual(const Dual4& w, const Dual4& Tt, const Dual4& dTt_dx,
                          const Dual4& G_dual, const RayleighDuct& d) {
  return rayleigh_dw_dx_impl<Dual4>(w, Tt, dTt_dx, G_dual, d);
}

// x* with its tangent in (G, Pt0, Tt0, Tt_exit): constant at a clipped end,
// else -N_p / N_x, N_x = dN/dTt dTt/dx at fixed dTt/dx.
Dual4 throat_x_dual(const RayleighDuct& d, double xs) {
  if (!(xs > 0.0 && xs < d.L)) {
    return Dual4::constant(xs);
  }
  const double dTt_dx = (d.Tt_exit - d.Tt0) / d.L;
  const double Tt_s = d.Tt0 + dTt_dx * xs;
  const Dual4 G_dual = Dual4::seed(d.G, 0);
  const Dual4 Tt0_dual = Dual4::seed(d.Tt0, 2);
  const Dual4 Tte_dual = Dual4::seed(d.Tt_exit, 3);
  const Dual4 dTt_dx_dual = (Tte_dual - Tt0_dual) / d.L;
  const Dual4 N_p = rayleigh_dw_dx_dual(Dual4::constant(0.0), Tt0_dual + dTt_dx_dual * xs,
                                        dTt_dx_dual, G_dual, d);
  const double N_Tt = rayleigh_dw_dx_dual(Dual4::constant(0.0), Dual4::seed(Tt_s, 2),
                                          Dual4::constant(dTt_dx), Dual4::constant(d.G), d)
                          .d[2];
  const double N_x = N_Tt * dTt_dx;
  Dual4 out = Dual4::constant(xs);
  for (int i = 0; i < 4; ++i) {
    out.d[i] = -N_p.d[i] / N_x;
  }
  return out;
}

// Forward march in Dual4 returning exit w with exact partials in
// (G, Pt0, Tt0, Tt_exit) for the unchoked discrete tangent (#1276), on
// march_zeta's march. The tau march runs at march_zeta's T, held fixed, and
// is finished onto u = 1; T itself moves with the inputs through its end
// condition u_N(T) = 1, which adds F_T T*_p (tau_T_partials, #1363).
Dual4 march_w_exit_dual(const RayleighDuct& d, double Pt0) {
  const Dual4 G_dual = Dual4::seed(d.G, 0);
  const Dual4 Tt0_dual = Dual4::seed(d.Tt0, 2);
  const Dual4 Tte_dual = Dual4::seed(d.Tt_exit, 3);
  const Dual4 dTt_dx = (Tte_dual - Tt0_dual) / d.L;
  auto Tt_at = [&](const Dual4& x) { return Tt0_dual + dTt_dx * x; };
  auto rhs = [&](const Dual4& w, const Dual4& x) {
    return rayleigh_dw_dx_dual(w, Tt_at(x), dTt_dx, G_dual, d);
  };

  const Dual4 w_in = inlet_w_dual(Pt0, d.Tt0, d.G, *d.X);
  const Dual4 lam_L = rayleigh_friction_length<Dual4>(d, G_dual, Tte_dual, Pt0);
  const Dual4 gamma = gamma_t<4>(Tte_dual, mix_tangent<4>(*d.X, nullptr, 0));
  const Dual4 phi = tau_weight<Dual4>(d, w_in, lam_L, gamma, solver::dlog(Tt0_dual / Tte_dual));
  Dual4 w_tau = w_in;
  if (phi.v > 0.0) {
    const Dual4 lam_0 = rayleigh_friction_length<Dual4>(d, G_dual, Tt0_dual, Pt0);
    const Dual4 kappa = tau_kappa<Dual4>(gamma, lam_0, lam_L, Tt0_dual, Tte_dual);
    const TauInputs ti = tau_inputs(d, Pt0);
    const TauSolve ts = tau_solve_primal(d, ti);
    auto rhs_s = [&](const Dual4& sg, const Dual4& x) {
      const auto [M2, inv_M2] = mach2_of_sigma<Dual4>(sg);
      return rayleigh_dw_dx_m2<Dual4>(M2, inv_M2, Tt_at(x), dTt_dx, G_dual, d);
    };
    const TauClock<Dual4> ck = tau_clock<Dual4>(kappa, 1.0 - Tte_dual / Tt0_dual);
    TauEnd<Dual4> e =
        tau_march<Dual4>(w_in, ck, Dual4::constant(ts.T), d, rhs_s, true, ts.edge_i, ts.edge_k);
    const Dual4 u_N = ts.choked ? e.s : e.u;
    // At an edge T's condition is the largest stage at u_max, which moves
    // with Tt0 and Tt_exit.
    const Dual4 g_N = e.u_stage - tau_overshoot_t<Dual4>(Tt0_dual, Tte_dual);
    if (ts.carried) {
      tau_carry(e, ck, d, rhs_s);
    }
    tau_finish(e, ck, d, rhs_s, ts.choked);
    w_tau = e.w;
    w_tau.v += ts.w_shift;
    if (!ts.carried || ts.edge) {
      const auto [F_T, u_T] = tau_T_partials_primal(d, ti, ts.T, ts.choked, ts.edge, ts.edge_i, ts.edge_k);
      const Dual4& c_N = ts.edge ? g_N : u_N;
      for (int i = 0; i < 4; ++i) {
        w_tau.d[i] -= F_T * c_N.d[i] / u_T;
      }
    }
    if (phi.v >= 1.0) {
      return w_tau;
    }
  }
  std::array<Dual4, kRayleighMaxNodes> xn{};
  single_fwd_grid<Dual4>(xn, d.L, Tt0_dual, Tte_dual);
  // march_zeta's RK4 on y, w0 moving with (G, Pt0, Tt0, Tt_exit).
  const Dual4 Pt0_dual = Dual4::seed(Pt0, 1);
  auto z_at = [&](const Dual4& x) { return zero_flow_w(Tt_at(x), dTt_dx, G_dual, Pt0_dual, *d.X); };
  auto rhs_y = [&](const Dual4& y, const Dual4& x, const ZeroFlowW<Dual4>& z) {
    return z.dy_of(rhs(z.w_of(y), x), y);
  };
  ZeroFlowW<Dual4> z0 = z_at(xn[0]);
  Dual4 y = z0.y_of(w_in);
  for (int i = 0; i < kRayleighSteps; ++i) {
    const Dual4& x0 = xn[i];
    const Dual4& x1 = xn[i + 1];
    const Dual4 h = x1 - x0;
    const ZeroFlowW<Dual4> z1 = z_at(x1);
    const Dual4 k1 = rhs_y(y, x0, z0);
    if (i + 1 == kRayleighSteps) {
      y = gauss_last_step<Dual4>(y, x0, h, k1, [&](const Dual4& yy, const Dual4& xx) {
        return rhs_y(yy, xx, z_at(xx));
      });
      z0 = z1;
      break;
    }
    const ZeroFlowW<Dual4> zm = z_at(x0 + 0.5 * h);
    const Dual4 k2 = rhs_y(y + 0.5 * h * k1, x0 + 0.5 * h, zm);
    const Dual4 k3 = rhs_y(y + 0.5 * h * k2, x0 + 0.5 * h, zm);
    const Dual4 k4 = rhs_y(y + h * k3, x1, z1);
    y = y + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    z0 = z1;
  }
  const Dual4 w = z0.w_of(y);
  if (phi.v > 0.0) {
    return phi * w_tau + (1.0 - phi) * w;
  }
  return w;
}

Dual4 back_w_inlet_dual(const RayleighDuct& d, double Pt0) {
  const Dual4 G_dual = Dual4::seed(d.G, 0);
  const Dual4 Tt0_dual = Dual4::seed(d.Tt0, 2);
  const Dual4 Tte_dual = Dual4::seed(d.Tt_exit, 3);
  const Dual4 dTt_dx = (Tte_dual - Tt0_dual) / d.L;
  const Dual4 lam_L = rayleigh_friction_length<Dual4>(d, G_dual, Tte_dual, Pt0);
  return back_march<Dual4>(
             d, Pt0, Dual4::constant(d.L), false, lam_L, lam_L,
             [&](const Dual4& w, const Dual4& Tt) {
               return rayleigh_dw_dx_dual(w, Tt, dTt_dx, G_dual, d);
             },
             [&](const Dual4& sg, const Dual4& Tt) {
               const auto [M2, inv_M2] = mach2_of_sigma<Dual4>(sg);
               return rayleigh_dw_dx_m2<Dual4>(M2, inv_M2, Tt, dTt_dx, G_dual, d);
             },
             [&](const Dual4& x) { return Tt0_dual + dTt_dx * x; },
             [&](const Dual4& Tt) { return rayleigh_friction_length<Dual4>(d, G_dual, Tt, Pt0); },
             [&](double x) {
               return rayleigh_dw_dx_dual(Dual4::constant(0.0), Tt0_dual + dTt_dx * x, dTt_dx,
                                          G_dual, d);
             })
      .w_in;
}

Dual4 rayleigh_exit_pressure_dual(const RayleighDuct& d, const Dual4& w_exit, bool exit_total) {
  const Dual4 G_dual = Dual4::seed(d.G, 0);
  const Dual4 Me2 = mach2_of_w_dual(w_exit);
  const Dual4 Me = solver::dsqrt(Me2);
  const double phi_v = exit_per_flux(Me.v, d.Tt_exit, *d.X, exit_total);
  const PhiSlopes ps = exit_per_flux_slopes(Me.v, d.Tt_exit, *d.X, exit_total);
  Dual4 phi;
  phi.v = phi_v;
  for (int i = 0; i < 4; ++i) {
    phi.d[i] = ps.dM * Me.d[i];
  }
  phi.d[3] += ps.dTt;
  return G_dual * phi;
}

// Composition tangents of the march (#1310), on the mixture primitives of
// #1311: the same fixed RK4 grid in w (#1337), one pass per direction v at
// fixed (G, Pt0, Tt0, Tt_exit), so the tangent of the discrete march is
// exact. The grid's stretching moves with composition too: through the
// friction length (mu at Tt_exit) and, forward, the inlet w. They replace
// d_ddir's step-cut differences of the relation, whose cancellation in
// E(G; X) left up to 12 % in dG/dY near the 1 Pa floor.

// M^2 and 1/M^2 from w with their tangents: d(M^2)/dw = -1 / (d (1 + d)) and
// d(1/M^2)/dw = (1 + d) / d, d = 1/M^2 - 1; w <= 0 (a probe past sonic) is
// sonic, constant, as in rayleigh_dw_dx_impl.
template <int N>
std::pair<DualT<N>, DualT<N>> mach2_of_w_t(const DualT<N>& w) {
  if (!(w.v > 0.0)) {
    return {DualT<N>::constant(1.0), DualT<N>::constant(1.0)};
  }
  const double dv = d_of_w(w.v);
  const double inv_v = 1.0 + dv;
  DualT<N> M2 = DualT<N>::constant(1.0 / inv_v);
  DualT<N> inv = DualT<N>::constant(inv_v);
  for (int i = 0; i < N; ++i) {
    M2.d[i] = -w.d[i] / (dv * inv_v);
    inv.d[i] = w.d[i] * inv_v / dv;
  }
  return {M2, inv};
}

template <int N>
DualT<N> rayleigh_dw_dx_t_m2(const DualT<N>& M2, const DualT<N>& inv_M2, const DualT<N>& Tt,
                             double dTt_dx, double G, const RayleighDuct& d,
                             const MixTangent<N>& m) {
  const DualT<N> M = solver::dsqrt(M2);
  const DualT<N> T = static_T_t(Tt, M, m);
  const DualT<N> R = gas_constant_t(m);
  const DualT<N> cpT = cp_mass_t(T, m);
  const DualT<N> cpTt = cp_mass_t(Tt, m);
  const DualT<N> a2 = sound_speed_sq_t(T, m);
  const DualT<N> da2 = sound_speed_sq_dT_t(T, m);
  const DualT<N> a = solver::dsqrt(a2);
  const DualT<N> a_T = 0.5 * da2 / a;
  const DualT<N> cv = cpT - R;
  const DualT<N> k = cpT + 0.5 * M2 * da2;
  const DualT<N> u = M * a;
  DualT<N> f = DualT<N>::constant(d.fmult);
  if (*d.model != "fixed") {
    const double P_v = G * R.v * T.v / u.v;
    const TransportDerivatives tr = transport_and_dT(T.v, P_v, *m.X);
    double dmu_dv = 0.0;
    if (m.has_comp()) {
      const std::vector<double> g = viscosity_dX(T.v, P_v, *m.X);
      for (std::size_t j = 0; j < g.size(); ++j) {
        dmu_dv += g[j] * m.dX[j];
      }
    }
    const DualT<N> mu = lift_tx(tr.mu, tr.dmu_dT, T, dmu_dv, m);
    const DualT<N> Re = G * d.D / mu;
    const auto [f0, df_dRe] = solver::friction_and_jacobian(*d.model, Re.v, d.rough / d.D).result;
    f.v = f0 * d.fmult;
    for (int i = 0; i < N; ++i) {
      f.d[i] = df_dRe * d.fmult * Re.d[i];
    }
  }
  const DualT<N> gamma = cpT / cv;
  const DualT<N> fric = f * a / (2.0 * d.D);
  const DualT<N> heat = (cpTt / k) * (a_T + inv_M2 * (R / a - a_T / gamma)) * dTt_dx;
  return -(2.0 * k / (a * cv)) * (fric + heat);
}

template <int N>
DualT<N> rayleigh_dw_dx_t(const DualT<N>& w, const DualT<N>& Tt, double dTt_dx, double G,
                          const RayleighDuct& d, const MixTangent<N>& m) {
  const auto [M2, inv_M2] = mach2_of_w_t(w);
  return rayleigh_dw_dx_t_m2<N>(M2, inv_M2, Tt, dTt_dx, G, d, m);
}

// rayleigh_friction_length along v: f_ref(Re at Tt_exit) L / D, with mu's
// composition partial; the same Pt0 and Tt_exit as the primal.
DualT<1> rayleigh_friction_length_comp(const RayleighDuct& d, double Pt0, const MixTangent<1>& m) {
  if (*d.model == "fixed") {
    return DualT<1>::constant(std::max(d.fmult, 0.0) * d.L / d.D);
  }
  if (!(d.fmult > 0.0)) {
    return DualT<1>::constant(0.0);
  }
  const std::vector<double>& X = *m.X;
  const double mu_v = viscosity(d.Tt_exit, Pt0, X);
  double dmu_dv = 0.0;
  const std::vector<double> g = viscosity_dX(d.Tt_exit, Pt0, X);
  for (std::size_t j = 0; j < g.size(); ++j) {
    dmu_dv += g[j] * m.dX[j];
  }
  const double Re = d.G * d.D / mu_v;
  const auto [f0, df_dRe] = solver::friction_and_jacobian(*d.model, Re, d.rough / d.D).result;
  DualT<1> lam = DualT<1>::constant(f0 * d.fmult * d.L / d.D);
  lam.d[0] = df_dRe * d.fmult * (-Re * dmu_dv / mu_v) * d.L / d.D;
  return lam;
}



// w_in along v: isentropic_flux(Pt0, Tt0, M_in, X) = G at fixed G, so
// dM_in/dv = -flux_v / flux_M, and dw/dM = -2 (1 - M^2) / M^3.
DualT<1> inlet_w_comp(double Pt0, double Tt0, double G, const MixTangent<1>& m) {
  const std::vector<double>& X = *m.X;
  const double M = fanno_inlet_mach(Pt0, Tt0, G, X);
  const double M2 = M * M;
  DualT<1> out = DualT<1>::constant(w_of_mach2(M2));
  if (M <= 0.0 || M >= 1.0) {
    return out;
  }
  const double flux_v =
      isentropic_flux_t(Pt0, DualT<1>::constant(Tt0), DualT<1>::constant(M), m).d[0];
  const double dw_dM = -2.0 * (1.0 - M2) / (M2 * M);
  out.d[0] = -dw_dM * flux_v / isentropic_flux_slopes(Pt0, Tt0, M, X).dM;
  return out;
}

// x* along a composition direction: -N_v / N_x inside the duct, constant at
// a clipped end.
DualT<1> throat_x_comp(const RayleighDuct& d, const MixTangent<1>& m, double xs) {
  const double dTt_dx = (d.Tt_exit - d.Tt0) / d.L;
  DualT<1> x_s = DualT<1>::constant(xs);
  if (xs > 0.0 && xs < d.L) {
    const double Tt_s = d.Tt0 + dTt_dx * xs;
    const double N_v =
        rayleigh_dw_dx_t(DualT<1>::constant(0.0), DualT<1>::constant(Tt_s), dTt_dx, d.G, d, m)
            .d[0];
    const double N_Tt = rayleigh_dw_dx_dual(Dual4::constant(0.0), Dual4::seed(Tt_s, 2),
                                            Dual4::constant(dTt_dx), Dual4::constant(d.G), d)
                            .d[2];
    x_s.d[0] = -N_v / (N_Tt * dTt_dx);
  }
  return x_s;
}

// The friction length f(Re at Tt) L / D along v, with mu's composition and
// temperature partials.
DualT<1> friction_length_at_comp(const RayleighDuct& d, double Pt0, const MixTangent<1>& m,
                                 const DualT<1>& Tt_s) {
  DualT<1> lam = DualT<1>::constant(0.0);
  if (*d.model == "fixed") {
    lam = DualT<1>::constant(std::max(d.fmult, 0.0) * d.L / d.D);
  } else if (d.fmult > 0.0) {
    const std::vector<double>& X = *m.X;
    const TransportDerivatives tr = transport_and_dT(Tt_s.v, Pt0, X);
    double dmu_dv = 0.0;
    const std::vector<double> g = viscosity_dX(Tt_s.v, Pt0, X);
    for (std::size_t j = 0; j < g.size(); ++j) {
      dmu_dv += g[j] * m.dX[j];
    }
    const DualT<1> mu = lift_tx(tr.mu, tr.dmu_dT, Tt_s, dmu_dv, m);
    const DualT<1> Re = d.G * d.D / mu;
    const auto [f0, df_dRe] = solver::friction_and_jacobian(*d.model, Re.v, d.rough / d.D).result;
    lam = DualT<1>::constant(f0 * d.fmult * d.L / d.D);
    lam.d[0] = df_dRe * d.fmult * Re.d[0] * d.L / d.D;
  }
  return lam;
}



// The RK4 march along v, forward from the inlet (tau's march blended with
// main's single grid, as march_zeta) or backward from a sonic exit
// (back_w_inlet's grid).
DualT<1> march_w_comp(const RayleighDuct& d, double Pt0, const MixTangent<1>& m, bool backward) {
  const double dTt_dx = (d.Tt_exit - d.Tt0) / d.L;
  auto rhs = [&](const DualT<1>& wv, const DualT<1>& Tt) {
    return rayleigh_dw_dx_t(wv, Tt, dTt_dx, d.G, d, m);
  };
  auto Tt_at = [&](const DualT<1>& x) { return d.Tt0 + dTt_dx * x; };
  const DualT<1> lam_L = rayleigh_friction_length_comp(d, Pt0, m);
  if (backward) {
    return back_march<DualT<1>>(
               d, Pt0, DualT<1>::constant(d.L), false, lam_L, lam_L, rhs,
               [&](const DualT<1>& sg, const DualT<1>& Tt) {
                 const auto [M2, inv_M2] = mach2_of_sigma<DualT<1>>(sg);
                 return rayleigh_dw_dx_t_m2<1>(M2, inv_M2, Tt, dTt_dx, d.G, d, m);
               },
               Tt_at,
               [&](const DualT<1>& Tt) { return friction_length_at_comp(d, Pt0, m, Tt); },
               [&](double x) {
                 return rhs(DualT<1>::constant(0.0), DualT<1>::constant(d.Tt0 + dTt_dx * x));
               })
        .w_in;
  }
  const DualT<1> w_in = inlet_w_comp(Pt0, d.Tt0, d.G, m);
  const DualT<1> gamma = gamma_t<1>(DualT<1>::constant(d.Tt_exit), m);
  const DualT<1> phi = tau_weight<DualT<1>>(d, w_in, lam_L, gamma,
                                            DualT<1>::constant(std::log(d.Tt0 / d.Tt_exit)));
  DualT<1> w_tau = w_in;
  if (phi.v > 0.0) {
    const DualT<1> lam_0 = friction_length_at_comp(d, Pt0, m, DualT<1>::constant(d.Tt0));
    const DualT<1> kappa = tau_kappa<DualT<1>>(gamma, lam_0, lam_L, DualT<1>::constant(d.Tt0),
                                               DualT<1>::constant(d.Tt_exit));
    const TauInputs ti = tau_inputs(d, Pt0);
    const TauSolve ts = tau_solve_primal(d, ti);
    auto rhs_x = [&](const DualT<1>& sg, const DualT<1>& x) {
      const auto [M2, inv_M2] = mach2_of_sigma<DualT<1>>(sg);
      return rayleigh_dw_dx_t_m2<1>(M2, inv_M2, Tt_at(x), dTt_dx, d.G, d, m);
    };
    const TauClock<DualT<1>> ck =
        tau_clock<DualT<1>>(kappa, DualT<1>::constant(1.0 - d.Tt_exit / d.Tt0));
    TauEnd<DualT<1>> e =
        tau_march<DualT<1>>(w_in, ck, DualT<1>::constant(ts.T), d, rhs_x, true, ts.edge_i,
                            ts.edge_k);
    // u_max does not move with composition.
    const double u_v = ts.edge ? e.u_stage.d[0] : (ts.choked ? e.s.d[0] : e.u.d[0]);
    if (ts.carried) {
      tau_carry(e, ck, d, rhs_x);
    }
    tau_finish(e, ck, d, rhs_x, ts.choked);
    w_tau = e.w;
    w_tau.v += ts.w_shift;
    // T's own pass carries T in the dual slot, so no composition direction.
    if (!ts.carried || ts.edge) {
      const auto [F_T, u_T] = tau_T_partials_primal(d, ti, ts.T, ts.choked, ts.edge, ts.edge_i, ts.edge_k);
      w_tau.d[0] -= F_T * u_v / u_T;
    }
    if (phi.v >= 1.0) {
      return w_tau;
    }
  }
  std::array<DualT<1>, kRayleighMaxNodes> xn{};
  single_fwd_grid<DualT<1>>(xn, d.L, DualT<1>::constant(d.Tt0),
                            DualT<1>::constant(d.Tt_exit));
  // march_zeta's RK4 on y, w0 moving with composition.
  auto z_at = [&](const DualT<1>& x) { return zero_flow_w(Tt_at(x), dTt_dx, d.G, Pt0, m); };
  auto rhs_y = [&](const DualT<1>& y, const DualT<1>& x, const ZeroFlowW<DualT<1>>& z) {
    return z.dy_of(rhs(z.w_of(y), Tt_at(x)), y);
  };
  ZeroFlowW<DualT<1>> z0 = z_at(xn[0]);
  DualT<1> y = z0.y_of(w_in);
  for (int i = 0; i < kRayleighSteps; ++i) {
    const DualT<1> h = xn[i + 1] - xn[i];
    const ZeroFlowW<DualT<1>> z1 = z_at(xn[i + 1]);
    const DualT<1> k1 = rhs_y(y, xn[i], z0);
    if (i + 1 == kRayleighSteps) {
      y = gauss_last_step<DualT<1>>(
          y, xn[i], h, k1,
          [&](const DualT<1>& yy, const DualT<1>& xx) { return rhs_y(yy, xx, z_at(xx)); });
      z0 = z1;
      break;
    }
    const DualT<1> xm = xn[i] + 0.5 * h;
    const ZeroFlowW<DualT<1>> zm = z_at(xm);
    const DualT<1> k2 = rhs_y(y + 0.5 * h * k1, xm, zm);
    const DualT<1> k3 = rhs_y(y + 0.5 * h * k2, xm, zm);
    const DualT<1> k4 = rhs_y(y + h * k3, xn[i + 1], z1);
    y = y + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    z0 = z1;
  }
  const DualT<1> w = z0.w_of(y);
  if (phi.v > 0.0) {
    return phi * w_tau + (1.0 - phi) * w;
  }
  return w;
}

// d(relation)/dv at fixed G: the exit pressure G phi(M_exit, Tt_exit)
// unchoked; for an exit choke Psi = w_inlet - w_back(0), as rel_dual.
double rayleigh_relation_ddir(const RayleighDuct& d, double Pt0, bool exit_choked,
                              bool exit_total, const std::vector<double>& v) {
  const MixTangent<1> m = mix_tangent<1>(*d.X, &v, 0);
  if (exit_choked) {
    return inlet_w_comp(Pt0, d.Tt0, d.G, m).d[0] - march_w_comp(d, Pt0, m, true).d[0];
  }
  const DualT<1> w_exit = march_w_comp(d, Pt0, m, false);
  const DualT<1> Me = solver::dsqrt(mach2_of_w_t(w_exit).first);
  return d.G * exit_per_flux_t(Me, DualT<1>::constant(d.Tt_exit), m, exit_total).d[0];
}

// The throat of a cooled duct (#1334) is its sonic singular point. On the
// sonic line w = 0 the march's slope is N(x) = dw/dx(0, Tt(x)): friction
// accelerates the flow there (N < 0) and cooling decelerates it (N > 0). A
// subsonic flow reaches M = 1 smoothly only where N(x*) = 0, so the choked
// flux is the one whose trajectory, marched back from (x*, w = 0) on the
// backward grid mapped onto [0, x*], meets the inlet's w:
//   Psi(G) = w_inlet(G) - w_back(0; x*(G)) = 0.
// x* is clipped to [0, L]: at x* = L (N(L) < 0) this is kExit's relation, at
// x* = 0 (N(0) >= 0) kInlet's sonic inlet, so the throat joins both. Its
// tangents are exact: dx*/dp = -N_p / N_x moves the march's start and grid.
// It replaces the forward march's smoothed peak (zeta_peak), a relation
// going as (G* - G)^(2/3) whose G* was differenced (ht = 1e-4: 5e-5 off in
// dG/dTt_exit) and which had no root in narrow Tt_exit bands (Brent stopped
// on a jump; the slope jumped by up to 8 %).

// The trajectory marched back from (xs, w = 0) to the inlet: at 0 < xs < L
// on the two-ended grid over [0, xs], its friction length taken at Tt(xs) and
// scaled by xs / L; at xs = L the exit's march, back_w_inlet bit for bit.
BackMarch<double> back_from(const RayleighDuct& d, double Pt0, double xs, bool validity = true) {
  if (!(xs < d.L)) {
    return back_exit(d, Pt0, validity);
  }
  if (!(xs > 0.0)) {
    return {0.0, false};
  }
  const double dTt_dx = (d.Tt_exit - d.Tt0) / d.L;
  const double Tt_s = d.Tt0 + dTt_dx * xs;
  return back_march<double>(
      d, Pt0, xs, true, rayleigh_friction_length<double>(d, d.G, Tt_s, Pt0),
      rayleigh_friction_length<double>(d, d.G, d.Tt_exit, Pt0),
      [&](double w, double Tt) { return rayleigh_dw_dx(w, Tt, dTt_dx, d); },
      [&](double sg, double Tt) {
        const auto [M2, inv_M2] = mach2_of_sigma<double>(sg);
        return rayleigh_dw_dx_m2<double>(M2, inv_M2, Tt, dTt_dx, d.G, d);
      },
      [&](double x) { return d.Tt0 + dTt_dx * x; },
      [&](double Tt) { return rayleigh_friction_length<double>(d, d.G, Tt, Pt0); },
      [&](double x) { return sonic_slope(d, x); }, validity);
}

// back_w_from in Dual4, with the start xs moving as throat_x_dual.
Dual4 back_w_from_dual(const RayleighDuct& d, double Pt0, const Dual4& xs) {
  if (!(xs.v > 0.0)) {
    return Dual4::constant(0.0);
  }
  const Dual4 G_dual = Dual4::seed(d.G, 0);
  const Dual4 Tt0_dual = Dual4::seed(d.Tt0, 2);
  const Dual4 Tte_dual = Dual4::seed(d.Tt_exit, 3);
  const Dual4 dTt_dx = (Tte_dual - Tt0_dual) / d.L;
  const bool throat = xs.v < d.L;
  const Dual4 Tt_s = throat ? Tt0_dual + dTt_dx * xs : Tte_dual;
  const Dual4 lam_L = rayleigh_friction_length<Dual4>(d, G_dual, Tte_dual, Pt0);
  return back_march<Dual4>(
             d, Pt0, xs, throat, rayleigh_friction_length<Dual4>(d, G_dual, Tt_s, Pt0), lam_L,
             [&](const Dual4& w, const Dual4& Tt) {
               return rayleigh_dw_dx_dual(w, Tt, dTt_dx, G_dual, d);
             },
             [&](const Dual4& sg, const Dual4& Tt) {
               const auto [M2, inv_M2] = mach2_of_sigma<Dual4>(sg);
               return rayleigh_dw_dx_m2<Dual4>(M2, inv_M2, Tt, dTt_dx, G_dual, d);
             },
             [&](const Dual4& x) { return Tt0_dual + dTt_dx * x; },
             [&](const Dual4& Tt) { return rayleigh_friction_length<Dual4>(d, G_dual, Tt, Pt0); },
             [&](double x) {
               return rayleigh_dw_dx_dual(Dual4::constant(0.0), Tt0_dual + dTt_dx * x, dTt_dx,
                                          G_dual, d);
             })
      .w_in;
}

// The throat relation along a composition direction v at fixed (G, Pt0, Tt0,
// Tt_exit): x* moves by -N_v / N_x, and the backward march along v starts
// there, its friction length taking mu's composition and temperature partials
// at Tt(x*).
double throat_relation_ddir(const RayleighDuct& d, double Pt0, double xs,
                            const std::vector<double>& v) {
  const MixTangent<1> m = mix_tangent<1>(*d.X, &v, 0);
  const double w_in_v = inlet_w_comp(Pt0, d.Tt0, d.G, m).d[0];
  if (!(xs > 0.0)) {
    return w_in_v;
  }
  const double dTt_dx = (d.Tt_exit - d.Tt0) / d.L;
  const bool throat = xs < d.L;
  const DualT<1> x_s = throat_x_comp(d, m, xs);
  const DualT<1> Tt_s = throat ? d.Tt0 + dTt_dx * x_s : DualT<1>::constant(d.Tt_exit);
  const DualT<1> w =
      back_march<DualT<1>>(
          d, Pt0, x_s, throat, friction_length_at_comp(d, Pt0, m, Tt_s),
          rayleigh_friction_length_comp(d, Pt0, m),
          [&](const DualT<1>& wv, const DualT<1>& Tt) {
            return rayleigh_dw_dx_t(wv, Tt, dTt_dx, d.G, d, m);
          },
          [&](const DualT<1>& sg, const DualT<1>& Tt) {
            const auto [M2, inv_M2] = mach2_of_sigma<DualT<1>>(sg);
            return rayleigh_dw_dx_t_m2<1>(M2, inv_M2, Tt, dTt_dx, d.G, d, m);
          },
          [&](const DualT<1>& x) { return d.Tt0 + dTt_dx * x; },
          [&](const DualT<1>& Tt) { return friction_length_at_comp(d, Pt0, m, Tt); },
          [&](double x) {
            return rayleigh_dw_dx_t(DualT<1>::constant(0.0),
                                    DualT<1>::constant(d.Tt0 + dTt_dx * x), dTt_dx, d.G, d, m);
          })
          .w_in;
  return w_in_v - w.d[0];
}

// Where the duct chokes, which sets the relation that defines the choked flux:
//   kInlet   G is the inlet's own sonic flux (cooling keeps a sonic inlet
//            subsonic downstream)
//   kExit    Psi = w_inlet(G) - w_back(0) = 0: sonic exactly at L
//   kThroat  the same, marched back from the sonic singular point x* inside
//            the duct (throat_relation)
enum class ChokeMode : std::uint8_t { kInlet, kExit, kThroat };

struct Choke {
  double G = 0.0;
  ChokeMode mode = ChokeMode::kExit;
  double xs = 0.0;  // its sonic point: 0 (inlet), L (exit) or the throat x*
  // An exit choke (#1374): dlg = lg_f - lg_b, the forward onset's offset
  // from the exit's backward root (G* = lg_b + exit_gate dlg in log G), and
  // the first log G past the forward onset, where W's tangent is taken.
  double dlg = 0.0;
  double lg_onset_choked = std::nan("");
};

// The exit's forward weight (#1374): smoothstep(g_L / kRayleighExitGate),
// g_L = -N(L) L / lam_L, the share of friction's pull at the sonic exit that
// cooling leaves (the manifold split's g, about 1.5 for friction alone). 0
// where a throat leaves through the exit (N(L) = 0), so G* there is the
// exit's backward root, continuous with the throat's (also backward); 1 a
// gate width away, the forward march's onset. Without it G* stepped by the
// two roots' offset where the exit takes over (4.2e-8 of G on the trough at
// L 0.028225 m), and the forward onset's tangent loses accuracy as the exit
// nears a saddle (3e-7 .. 8e-7 at g_L 3e-3 .. 7e-5, 6e-9 from 8e-3). Gate
// scan, the trough over L 0.0282268 .. 0.0285 (10 points, worst tangent
// against Richardson): 3e-3 8.2e-7, 1e-2 1.8e-7, 2e-2 2.2e-7, 1e-1 2.3e-7;
// the 2e-7 sit at the handover itself, as main's backward (2.4e-7 at L
// 0.0282268). Only 3 of F1's 501 cooled exits have g_L below 2e-2 (13 below
// 0.1; heated >= 1.5). The scan above ran on the 32-cell backward march; at
// kRayleighBackSteps = 96 (#1365) the backward tangent no longer limits it,
// and the same metric (worst / at the handover, L 0.028227) reads: off
// 1.6e-4 / 1.6e-4, 1e-4 1.8e-6 / 1.3e-5, 1e-3 6.4e-8 / 9.0e-8, 3e-3
// 6.3e-9 / 1.2e-8, 1e-2 3.7e-9 / 3.8e-9, 2e-2 4.0e-9 / 3.1e-9, 1e-1
// 4.1e-9 / 2.7e-9: flat from 1e-2. Bound by test_fanno_forward_gstar_1374's
// handover (1e-8, fails at 3e-3) and the F3 trough's takeover step (fails
// with the gate off).
constexpr double kRayleighExitGate = 2e-2;
// Width in log G at which exit_onset's Illinois hands over to bisection,
// which then closes G*'s bracket to adjacent doubles. G* must be the floor
// edge itself: the unchoked branch carries roots up to it, and on exit ducts
// no settle check catches one past G*. Stopping at 2e-14 left G* 1.2e-14
// below the edge on MSVC (1.8e-15 on clang), an unchoked root 7e-15 above
// G* and #1161's static choking drive 4.0e-3 Pa past the sonic drive (bound
// 1e-8 P_exit = 3.8e-3 Pa; the drive moves ~3e11 Pa per unit log G there).
// The bisection costs ~5 marches; Illinois all the way took ~40 (secant
// steps stall at the floor's 1e-13 plateau), choked_flux 343 ms against
// main's 7 ms on that duct.
constexpr double kRayleighExitOnsetTol = 2e-14;
// Times 1 - the near-sonic split's weight at b = L: along a near-sonic
// stretch (N's interior maximum just below zero) the binding trajectory runs
// at w ~ 1e-6 past a near-saddle, and W's tangent degrades as at a throat
// (the blend duct's F5 near-sonic sweep, 625.8-629 K: every 0.1 K step's
// trapezoid residue 8e-6 .. 1.4e-5, bound 1e-6). The backward march resolves
// that stretch by its split; where the split engages, G* is its root.
template <typename S, typename NFixed>
S exit_gate_of(const RayleighDuct& d, double Pt0, const S& N_L, const S& lam_L,
               const NFixed& N_fixed) {
  // No friction (f_multiplier 0): g_L is +inf at an exit choke and there is no
  // split. Dividing by lam_L = 0 left the dual parts NaN (0 * NaN through the
  // clamped smoothstep): every tangent of a frictionless heated exit choke was
  // NaN (review of #1378).
  if (!(val_of(lam_L) > 0.0)) {
    return const_of<S>(1.0);
  }
  const S split = manifold_split_weight(d, find_manifold(d, Pt0, d.L), const_of<S>(d.L), lam_L,
                                        N_fixed);
  return smoothstep(-N_L * d.L / lam_L / kRayleighExitGate) * (1.0 - split);
}
double exit_gate(const RayleighDuct& d, double Pt0) {
  return exit_gate_of(d, Pt0, sonic_slope(d, d.L), tau_inputs(d, Pt0).lam_L,
                      [&](double x) { return sonic_slope(d, x); });
}

// Half-width in log G of the bracket around the forward march's edge in which
// the candidates are solved (#1334 comment 7302987631). The forward march's
// edge sits within 1.0e-6 of the reference G* on #1361's F1 (exit chokes;
// throats 5.7e-8) and within 1.4e-7 on every input that broke global
// candidate tracking (#1362 reviews); 1e-5 keeps a margin of ten over the
// worst. Inside it a rise of N moves by about 1e-5 dx*/dlogG, so each
// candidate is solved locally: no branch to follow.
constexpr double kRayleighChokeBracket = 1e-5;
// The forward edge is located to an interval [a, b] no wider than two
// brackets, and the candidates are solved on [a - h, b + h], which holds
// [edge - h, edge + h] wherever the edge is inside it (at most 4h wide). A
// seed (G_max, the exit's root) confirms such an interval with two marches;
// zeta_min falls almost as a step through the edge (+1e-3 to -0.25 within
// 1e-4 in log G on the trough), so each further halving would cost a march.
constexpr double kRayleighForwardEdgeTol = 2.0 * kRayleighChokeBracket * (1.0 + 1e-9);
// Width in log G to which the end of a rise inside a bracket is bisected.
constexpr double kRayleighRiseEndTol = 1e-13;
// Bracket half-widths tried in turn when no candidate's root lies inside the
// last: never needed on the harness (#1334 comment 7306242444).
constexpr std::array<double, 3> kRayleighChokeBrackets{kRayleighChokeBracket, 1e-4, 1e-3};

// Passes of the bracket: each one a candidate shows the forward edge too high
// lowers the edge. One suffices on the harness (#1334).
constexpr int kRayleighEdgePasses = 8;

// The choked flux (design v2 A, bracket then refine): G* is the largest G
// whose inlet trajectory reaches the exit subsonic.
//   1. Bracket: G_fwd, the largest flux the forward march carries
//      subsonically (zeta_min above kRayleighZetaFloor), by Illinois regula
//      falsi. Main's choke; it never tracks a candidate.
//   2. Candidates inside [G_fwd e^-h, G_fwd e^h] only: the inlet (G_max, when
//      inside), the exit (N(L) < 0 at its root) and every rising zero of N
//      at either end of the bracket, each solved by Brent where its relation
//      Psi = w_inlet(G) - w_back(0) changes sign there.
//   3. The smallest valid root binds (A.5: its backward march does not cross
//      the sonic line), and its relation gives the exact tangents.
//   4. A valid candidate whose relation is already negative at the bracket's
//      lower end shows the inlet trajectory going sonic there: the forward
//      march missed a near-sonic dip narrower than its grid (the trough at
//      Tt_exit 298.7 K, Pt0 +1e-4: G_fwd = G_max, 2.1e-4 above G*). The edge
//      is then searched below on both tests together, and bracketed again.
//   5. No root inside any bracket: G_fwd, with the tangents of the candidate
//      whose relation is nearest zero there.
// Global candidate tracking (follow each rise over G from G_max down) was
// wrong where a rise appears or vanishes as a parameter moves, and up to 30x
// main's cost on F6 ducts (#1362 review rounds 1-3); the bracket needs
// neither, since every test is at one flux.
// lg_seed: log G of a choke found on main's single grid (rayleigh_raw_flow's
// polish), which seeds the edge in place of the exit's root; single_only:
// the edge on main's single grid.
Choke choked_flux_solve(const RayleighProblem& pb, double Pt0, double Tt0, double Tt_ex,
                        const std::vector<double>& X, double lg_seed, bool single_only) {
  const double G_max = fanno_sonic_mass_flux(Pt0, Tt0, X);
  const double hi0 = std::log(G_max * (1.0 - 1e-12));
  auto duct_at = [&](double logG) { return pb.duct(std::exp(logG), Tt0, Tt_ex, &X); };
  // Lowest log(G) at which 1 / M_in^2 ~ (G_max / G)^2 stays finite in double.
  const double log_G_min = std::log(G_max) + 0.5 * std::log(std::numeric_limits<double>::min());
  auto zeta = [&](double lg) {
    return march_zeta(duct_at(lg), Pt0, single_only).zeta_min - kRayleighZetaFloor;
  };
  auto psi_exit = [&](double lg) {
    const RayleighDuct de = duct_at(lg);
    return inlet_w(Pt0, Tt0, de.G, X) - back_w_inlet(de, Pt0);
  };
  // The forward march's exit onset near lg_b, the exit's backward root
  // (#1374). At an exit choke zeta_min is the blended exit w, C1 and linear
  // through the onset (on #1161's cooled static duct 33 per unit relative G on
  // both sides, 1e-13 apart at it).
  // - G* is the lower end of a bracket of zeta_min = kRayleighZetaFloor, the
  //   level below which every unchoked search reads a flux as choked, so the
  //   unchoked branch ends at G* (at zeta_min > 0 instead, G* sat 0.19 Pa of
  //   drive past the branch's end on #1161's duct). The bracket grows from
  //   1e-7 (the roots' offset is below 1e-6 on F1; none within 1e-2 keeps the
  //   backward root) and closes by Illinois, bisecting when a step fails to
  //   halve it, to kRayleighExitOnsetTol.
  // - W's tangent point (rayleigh_raw_flow) is a flux at which tau's march
  //   chokes, just past zeta_min = 0: as far past that root, by the bracket's
  //   secant, as the root lies past G*, widened until zeta_min <= 0.
  auto zeta0 = [&](double lg) { return march_zeta(duct_at(lg), Pt0, single_only).zeta_min; };
  auto level_root = [&](double lg_c, double level, double r)
      -> std::pair<std::pair<double, double>, std::pair<double, double>> {
    auto z = [&](double lg) { return zeta0(lg) - level; };
    double a = lg_c - r;
    double b = std::min(lg_c + r, hi0);
    double za = z(a);
    double zb = z(b);
    while (!(za > 0.0) && r < 1e-2) {
      b = a;
      zb = za;
      r *= 4.0;
      a = lg_c - r;
      za = z(a);
    }
    while (zb > 0.0 && b < hi0 && r < 1e-2) {
      a = b;
      za = zb;
      r *= 4.0;
      b = std::min(lg_c + r, hi0);
      zb = z(b);
    }
    if (!(za > 0.0) || zb > 0.0) {
      return {{std::nan(""), std::nan("")}, {0.0, 0.0}};
    }
    int side = 0;
    double width = b - a;
    for (int it = 0; it < 200 && b - a > kRayleighExitOnsetTol; ++it) {
      double c = b - zb * (b - a) / (zb - za);
      if (!(c > a && c < b) || b - a > 0.5 * width) {
        c = 0.5 * (a + b);
      }
      if (!(c > a && c < b)) {
        break;
      }
      width = b - a;
      const double zc = z(c);
      if (zc > 0.0) {
        a = c;
        za = zc;
        if (side == -1) {
          zb *= 0.5;
        }
        side = -1;
      } else {
        b = c;
        zb = zc;
        if (side == 1) {
          za *= 0.5;
        }
        side = 1;
      }
    }
    // Bisection to adjacent doubles (kRayleighExitOnsetTol).
    for (int it = 0; it < 64; ++it) {
      const double c = 0.5 * (a + b);
      if (!(c > a && c < b)) {
        break;
      }
      const double zc = z(c);
      if (zc > 0.0) {
        a = c;
        za = zc;
      } else {
        b = c;
        zb = zc;
      }
    }
    return {{a, b}, {za, zb}};
  };
  // {G*'s log G at the floor, a log G where tau's march chokes}, or {lg_b, NaN}.
  auto exit_onset = [&](double lg_b) -> std::pair<double, double> {
    const auto [ab, zab] = level_root(lg_b, kRayleighZetaFloor, 1e-7);
    const auto [a, b] = ab;
    if (std::isnan(a)) {
      return {lg_b, std::nan("")};
    }
    const auto [za, zb] = zab;
    // zeta_min = za + floor at a, falling by (za - zb) / (b - a) per unit log G.
    const double slope = (za - zb) / (b - a);
    double step = 2.0 * (za + kRayleighZetaFloor) / slope;
    if (!(step > kRayleighExitOnsetTol)) {
      step = kRayleighExitOnsetTol;
    }
    for (int k = 0; k < 8; ++k) {
      const double lg_t = std::min(a + step, hi0);
      if (!(zeta0(lg_t) > 0.0)) {
        return {a, lg_t};
      }
      step *= 4.0;
    }
    // No choked point for W's tangent: the backward root, value and tangent
    // alike (with a's offset kept, the tangent would miss chi dlg's terms).
    return {lg_b, std::nan("")};
  };
  // A throat candidate's relation: the rise nearest x0 at this flux.
  auto psi_throat = [&](double lg, double x0) {
    const RayleighDuct dt = duct_at(lg);
    const double x = track_zero(dt, x0);
    return std::isnan(x) ? x : inlet_w(Pt0, Tt0, dt.G, X) - back_from(dt, Pt0, x, false).w_in;
  };
  // A valid candidate at lg whose relation is negative: the inlet trajectory
  // passes below a sonic start's, so it goes sonic before reaching it.
  auto sonic_shown = [&](double lg) {
    const RayleighDuct d = duct_at(lg);
    const double wi = inlet_w(Pt0, Tt0, d.G, X);
    if (sonic_slope(d, pb.L) < 0.0) {
      const BackMarch<double> be = back_exit(d, Pt0);
      if (wi - be.w_in < 0.0 && !be.crosses_sonic) {
        return true;
      }
    }
    for (const double x : rising_zeros(d)) {
      const BackMarch<double> bt = back_from(d, Pt0, x);
      if (wi - bt.w_in < 0.0 && !bt.crosses_sonic) {
        return true;
      }
    }
    return false;
  };

  const double G_est =
      choked_flux_scale(Pt0, Tt0, Tt_ex, X, pb.L, pb.D, pb.rough, *pb.model, pb.fmult, G_max);
  // 1. The forward edge. Seeded where it usually is, within the bracket of
  // G_max (a sonic inlet) or of the exit's root: two to four marches
  // confirm it there, against about 13-21 from G_est (exit chokes cost 1.66x
  // main without the seeds, F1).
  double lg_fwd = hi0;
  double lg_exit = std::nan("");  // the exit's root, where solved as a seed
  double edge_lo = hi0;  // the edge lies in [edge_lo, edge_hi]
  double edge_hi = hi0;
  double zb = zeta(hi0);
  if (!(zb > 0.0)) {
    double b = hi0;
    double a = std::nan("");
    double za = 0.0;
    const double h = kRayleighChokeBracket;
    const double z = zeta(hi0 - h);
    // The exit relation's root below hi0, as main solves it (bit for bit): a
    // seed for the forward edge, and the exit's root where it binds. Not where
    // the inlet seed holds: a sonic inlet's relation is negative at G_max
    // whatever binds.
    if (!(z > 0.0)) {
      const double f_top = psi_exit(hi0);
      if (f_top < 0.0) {
        double hi = hi0;
        double f_hi = f_top;
        double lo = std::clamp(std::log(G_est) - 1.0, log_G_min, hi - 1.0);
        double f_lo = psi_exit(lo);
        double step = 2.0;
        while (f_lo <= 0.0 && lo > log_G_min) {
          hi = lo;
          f_hi = f_lo;
          lo = std::max(lo - step, log_G_min);
          f_lo = psi_exit(lo);
          step *= 2.0;
        }
        if (f_lo > 0.0) {
          lg_exit = brent(psi_exit, lo, hi, f_lo, f_hi, 1e-14);
        }
      }
    }
    if (z > 0.0) {
      a = hi0 - h;
      za = z;
    } else if (const double lg_s = std::isfinite(lg_seed) ? lg_seed : lg_exit;
               std::isfinite(lg_s) && lg_s + 2.0 * h < hi0) {
      b = hi0 - h;
      zb = z;
      // Each end that misses still narrows the search.
      const double z_up = zeta(lg_s + h);
      if (z_up > 0.0) {
        a = lg_s + h;
        za = z_up;
      } else {
        b = lg_s + h;
        zb = z_up;
        const double z_dn = zeta(lg_s - h);
        if (z_dn > 0.0) {
          a = lg_s - h;
          za = z_dn;
        } else {
          b = lg_s - h;
          zb = z_dn;
        }
      }
    } else {
      b = hi0 - h;
      zb = z;
    }
    if (std::isnan(a)) {
      a = std::clamp(std::log(G_est), log_G_min, b - kRayleighChokeBracket);
      za = zeta(a);
    }
    double step = 1.0;
    while (!(za > 0.0) && a > log_G_min) {
      b = a;
      zb = za;
      a = std::max(a - step, log_G_min);
      za = zeta(a);
      step *= 2.0;
    }
    if (!(za > 0.0)) {
      return Choke{std::exp(a), ChokeMode::kExit, pb.L};
    }
    // Illinois regula falsi, bisecting after any step that did not halve the
    // bracket: zeta_min falls almost as a step through the edge, where the
    // secant point keeps landing beside the subsonic end (61 marches on the
    // trough without the safeguard, against 23).
    int side = 0;
    double width = b - a;
    for (int it = 0; it < 100 && b - a > kRayleighForwardEdgeTol; ++it) {
      double c = b - zb * (b - a) / (zb - za);
      if (!(c > a && c < b) || b - a > 0.5 * width) {
        c = 0.5 * (a + b);
      }
      width = b - a;
      const double zc = zeta(c);
      if (zc > 0.0) {
        a = c;
        za = zc;
        if (side == -1) {
          zb *= 0.5;
        }
        side = -1;
      } else {
        b = c;
        zb = zc;
        if (side == 1) {
          za *= 0.5;
        }
        side = 1;
      }
    }
    edge_lo = a;
    edge_hi = b;
    lg_fwd = 0.5 * (a + b);
  }

  for (int pass = 0; pass < kRayleighEdgePasses; ++pass) {
    bool too_high = false;  // step 4
    double lo = edge_lo;
    for (const double h : kRayleighChokeBrackets) {
      lo = edge_lo - h;
      const double hi = std::min(edge_hi + h, hi0);
      Choke best{G_max, ChokeMode::kInlet, 0.0};
      // The inlet, where the forward edge is G_max itself (a sonic inlet's
      // zeta_min is below kRayleighZetaFloor within ~1e-10 of G_max). Not
      // in a widened bracket: the forward march fails at G_max there.
      bool found = hi0 - edge_lo <= kRayleighForwardEdgeTol;
      auto take = [&](double lg, ChokeMode mode, double xs, double dlg = 0.0,
                      double lg_onset_choked = std::nan("")) {
        if (!found || lg < std::log(best.G)) {
          best = Choke{std::exp(lg), mode, xs, dlg, lg_onset_choked};
          found = true;
        }
      };
      // 2a. The exit, where a sonic exit accelerates (N(L) < 0) at either end.
      const RayleighDuct d_lo = duct_at(lo);
      const bool exit_lo = sonic_slope(d_lo, pb.L) < 0.0;
      const bool exit_any = exit_lo || sonic_slope(duct_at(hi), pb.L) < 0.0;
      // The exit relation has one root: where main's root (the seed) lies in
      // the bracket, the signs at its ends are known without marching there.
      const bool seeded = lg_exit > lo && lg_exit < hi;
      const double fe_lo = seeded ? 1.0 : exit_any ? psi_exit(lo) : 1.0;
      const double fe_hi = seeded ? -1.0 : exit_any ? psi_exit(hi) : 1.0;
      if (fe_lo > 0.0 && fe_hi < 0.0) {
        const double lg = seeded ? lg_exit : brent(psi_exit, lo, hi, fe_lo, fe_hi, 1e-15);
        const RayleighDuct de = duct_at(lg);
        if (sonic_slope(de, pb.L) < 0.0 && !back_exit(de, Pt0).crosses_sonic) {
          // The search's probes (single_only) keep the backward root: their
          // choke only brackets, and the grid's own onset sits below tau's,
          // so a cooled duct read choked there skipped the polish's bracket
          // within 0.2 Pa of drive below the onset (#1161's duct), the
          // reported choke flickering while G stayed at G*.
          if (single_only) {
            take(lg, ChokeMode::kExit, pb.L);
          } else {
            const auto [lg_on, lg_on_b] = exit_onset(lg);
            const double dlg = lg_on - lg;
            take(lg + exit_gate(de, Pt0) * dlg, ChokeMode::kExit, pb.L, dlg, lg_on_b);
          }
        }
      } else if (!(fe_lo > 0.0) && exit_lo && !back_exit(d_lo, Pt0).crosses_sonic) {
        too_high = true;
        break;
      }
      // 2b. Every rise at either end of the bracket, solved on the part of it
      // where the rise exists. A rise at both ends is paired when it moves
      // less than a scan spacing between them (a rise just born moves fast:
      // 1.2e-3 L over 2e-5 in log G on the trough at Tt_exit 298.7 K). A rise
      // at one end only ends or begins inside the bracket, where N's bump
      // crosses zero (the open case): its end is bisected, and it is solved
      // up to there. Skipping it dropped the binding throat, and G* fell to
      // G_fwd, 2.6e-7 off and sawing (the trough at Tt_exit 298.863-298.873
      // K; the blend duct at 625.552-625.557 K; #1362's fresh review).
      const double dx_max = pb.L / kRayleighCandidateScan;
      const std::vector<double> rises_lo = rising_zeros(d_lo);
      const std::vector<double> rises_hi = rising_zeros(duct_at(hi));
      auto nearest = [&](const std::vector<double>& v, double x) {
        double best_x = std::nan("");
        for (const double y : v) {
          if (std::abs(y - x) <= dx_max && !(std::abs(y - x) >= std::abs(best_x - x))) {
            best_x = y;
          }
        }
        return best_x;
      };
      // Where a rise known at (a, x_a) and absent at b stops existing: the
      // last flux at which it does, to kRayleighRiseEndTol, and the rise there.
      auto rise_end = [&](double a, double x_a, double b) {
        while (std::abs(b - a) > kRayleighRiseEndTol) {
          const double c = 0.5 * (a + b);
          const double x_c = track_zero(duct_at(c), x_a);
          if (std::abs(x_c - x_a) <= dx_max) {
            a = c;
            x_a = x_c;
          } else {
            b = c;
          }
        }
        return std::pair<double, double>{a, x_a};
      };
      std::vector<std::pair<double, double>> pairs;  // (x at the lower end, x at the upper)
      for (const double x : rises_lo) {
        pairs.emplace_back(x, nearest(rises_hi, x));
      }
      for (const double x : rises_hi) {
        if (std::isnan(nearest(rises_lo, x))) {
          pairs.emplace_back(std::nan(""), x);
        }
      }
      for (const auto& [x_lo, x_hi] : pairs) {
        double a = lo;
        double b = hi;
        double x_a = x_lo;
        double x_b = x_hi;
        if (std::isnan(x_b)) {
          std::tie(b, x_b) = rise_end(lo, x_a, hi);
        } else if (std::isnan(x_a)) {
          std::tie(a, x_a) = rise_end(hi, x_b, lo);
        }
        const RayleighDuct d_a = duct_at(a);
        const BackMarch<double> bm_a = back_from(d_a, Pt0, x_a, a == lo);
        const double f_a = inlet_w(Pt0, Tt0, d_a.G, X) - bm_a.w_in;
        if (!(f_a > 0.0)) {
          if (a == lo && !bm_a.crosses_sonic) {
            too_high = true;
            break;
          }
          continue;
        }
        // The rise followed across [a, b] from its two ends.
        auto x_ref = [&](double lg) { return x_a + (x_b - x_a) * (lg - a) / (b - a); };
        auto f = [&](double lg) { return psi_throat(lg, x_ref(lg)); };
        const double f_b = f(b);
        if (!(f_b < 0.0)) {
          continue;
        }
        const double lg = brent(f, a, b, f_a, f_b, 1e-15);
        const RayleighDuct dt = duct_at(lg);
        const double xs = track_zero(dt, x_ref(lg));
        if (!std::isnan(xs) && !back_from(dt, Pt0, xs).crosses_sonic) {
          take(lg, ChokeMode::kThroat, xs);
        }
      }
      if (too_high) {
        break;
      }
      if (found) {
        return best;
      }
    }
    if (!too_high) {
      break;
    }
    // 4. Below lo, on both tests: walked down in doubling steps to a flux
    // they pass, then bisected.
    auto passes = [&](double lg) { return zeta(lg) > 0.0 && !sonic_shown(lg); };
    double b = lo;
    double a = lo - kRayleighChokeBracket;
    double step = kRayleighChokeBracket;
    while (!passes(a) && a > log_G_min) {
      b = a;
      step *= 2.0;
      a = std::max(a - step, log_G_min);
    }
    while (b - a > kRayleighForwardEdgeTol) {
      const double c = 0.5 * (a + b);
      if (passes(c)) {
        a = c;
      } else {
        b = c;
      }
    }
    edge_lo = a;
    edge_hi = b;
    lg_fwd = 0.5 * (a + b);
  }
  // 5. No root near the edge: G_fwd, with the tangents of the candidate whose
  // relation is nearest zero there. The exit counts only where N(L) < 0, as
  // in 2a; with no candidate at all it keeps the exit's tangents, as main.
  const RayleighDuct d_fwd = duct_at(lg_fwd);
  Choke best{std::exp(lg_fwd), ChokeMode::kExit, pb.L};
  double nearest = sonic_slope(d_fwd, pb.L) < 0.0 ? std::abs(psi_exit(lg_fwd))
                                                  : std::numeric_limits<double>::infinity();
  for (const double x : rising_zeros(d_fwd)) {
    const double p = std::abs(psi_throat(lg_fwd, x));
    if (p < nearest) {
      nearest = p;
      best = Choke{std::exp(lg_fwd), ChokeMode::kThroat, x};
    }
  }
  return best;
}

// The last few choked fluxes, reused where the same inputs come again within a
// solve (the polish's settle check and its choke ask for the same G*; the
// forward onset costs ~10 marches near it, 13-21 ms each on #1161's duct): a
// pure cache, keyed on every input, as tau_cache.
struct ChokeCacheEntry {
  bool valid = false;
  double Pt0 = 0.0, Tt0 = 0.0, Tt_ex = 0.0, L = 0.0, D = 0.0, rough = 0.0, fmult = 0.0;
  double lg_seed = 0.0;
  bool seeded = false, single_only = false;
  std::string model;
  std::vector<double> X;
  Choke ck;
};
struct ChokeCache {
  std::array<ChokeCacheEntry, 4> e{};
  std::size_t next = 0;
};
thread_local ChokeCache choke_cache;

Choke choked_flux(const RayleighProblem& pb, double Pt0, double Tt0, double Tt_ex,
                  const std::vector<double>& X, double lg_seed = std::nan(""),
                  bool single_only = false) {
  const bool seeded = !std::isnan(lg_seed);
  for (const ChokeCacheEntry& c : choke_cache.e) {
    if (c.valid && c.Pt0 == Pt0 && c.Tt0 == Tt0 && c.Tt_ex == Tt_ex && c.L == pb.L &&
        c.D == pb.D && c.rough == pb.rough && c.fmult == pb.fmult && c.seeded == seeded &&
        (!seeded || c.lg_seed == lg_seed) && c.single_only == single_only &&
        c.model == *pb.model && c.X == X) {
      return c.ck;
    }
  }
  const Choke ck = choked_flux_solve(pb, Pt0, Tt0, Tt_ex, X, lg_seed, single_only);
  ChokeCacheEntry& c = choke_cache.e[choke_cache.next++ % choke_cache.e.size()];
  c = ChokeCacheEntry{true, Pt0, Tt0, Tt_ex, pb.L, pb.D, pb.rough, pb.fmult, seeded ? lg_seed : 0.0,
                      seeded, single_only, *pb.model, X, ck};
  return ck;
}

FannoChannelFlow rayleigh_raw_flow(const RayleighProblem& pb) {
  const std::vector<double>& X = *pb.X;
  FannoChannelFlow out;
  // H(log G): the exit-pressure excess while the duct carries G subsonically,
  // and -Pt0 (1e-12 - zeta_min) once it chokes, so a sign change brackets
  // the unchoked root or the choke itself.
  // The last few marches, by flux: the subsonic checks and the final state
  // re-read fluxes F has just marched (a pure cache: same G, same march).
  // Main's single grid alone (march_zeta's single_only) while the search runs;
  // the tau march for the polish after it.
  bool single_only = false;
  std::array<std::pair<double, MarchEnd>, 4> memo{};
  std::size_t memo_n = 0;
  auto march_at = [&](double G) {
    for (std::size_t i = 0; i < std::min(memo_n, memo.size()); ++i) {
      if (memo[i].first == G) {
        return memo[i].second;
      }
    }
    const MarchEnd m = march_zeta(pb.duct(G, pb.Tt0, pb.Tt_exit, &X), pb.Pt0, single_only);
    memo[memo_n % memo.size()] = {G, m};
    ++memo_n;
    return m;
  };
  auto F = [&](double logG) {
    const double G = std::exp(logG);
    const MarchEnd m = march_at(G);
    if (m.zeta_min <= 0.0) {
      return pb.Pt0 * (m.zeta_min - 1e-12);
    }
    return rayleigh_exit_pressure(pb.duct(G, pb.Tt0, pb.Tt_exit, &X), m, pb.exit_total) - pb.P;
  };
  // The largest log G in (lo, hi) the march carries subsonically (zeta_min
  // above kRayleighZetaFloor), given it does at lo and not at hi: Illinois
  // regula falsi on zeta_min, to kRayleighSubsonicEndTol in log G. zeta_min
  // is close to linear in G there (slope ~ -12 to -35 per unit relative
  // flux), so it converges in a few marches; Illinois keeps the far end from
  // pinning a plain regula falsi, and a step outside the bracket bisects.
  // Returns the subsonic end, so the caller's F is the exit-pressure excess.
  auto subsonic_end = [&](double a, double b) {
    double za = march_at(std::exp(a)).zeta_min - kRayleighZetaFloor;
    double zb = march_at(std::exp(b)).zeta_min - kRayleighZetaFloor;
    int side = 0;
    // zeta_min can fall almost as a step (a near-sonic stretch, where the
    // trajectories either side of the edge part within the duct), and on a
    // lopsided step Illinois shrinks the bracket slower than bisection: 55-68
    // marches per call on #1361's lobe-at-Ge under tau's march. Where two
    // steps have not halved the bracket, the next one bisects.
    double width_2 = std::numeric_limits<double>::infinity(), width_1 = width_2;
    // At a step (kRayleighSubsonicEndPoor) the search bisects for good.
    int poor = 0;
    bool bisect = false;
    for (int it = 0; it < 100 && b - a > kRayleighSubsonicEndTol; ++it) {
      double c = b - zb * (b - a) / (zb - za);
      poor = (b - a > 0.5 * width_1) ? poor + 1 : 0;
      bisect = bisect || poor >= kRayleighSubsonicEndPoor;
      if (bisect || !(c > a && c < b) || b - a > 0.5 * width_2) {
        c = 0.5 * (a + b);
      }
      width_2 = width_1;
      width_1 = b - a;
      const double zc = march_at(std::exp(c)).zeta_min - kRayleighZetaFloor;
      if (zc > 0.0) {
        a = c;
        za = zc;
        if (side == -1) {
          zb *= 0.5;
        }
        side = -1;
      } else {
        b = c;
        zb = zc;
        if (side == 1) {
          za *= 0.5;
        }
        side = 1;
      }
    }
    return a;
  };
  const double G_max = fanno_sonic_mass_flux(pb.Pt0, pb.Tt0, X);
  bool choked = false;
  ChokeMode mode = ChokeMode::kExit;
  double xs_choke = pb.L;  // the choke's sonic point (Choke::xs)
  double dlg_choke = 0.0;  // Choke::dlg
  double lg_onset_choked = std::nan("");  // Choke::lg_onset_choked
  double G = 0.0;
  bool done = false;
  // Grid dips whose minimum stayed positive but within kRayleighNearMiss Pt0
  // of zero (#1402): the minimiser's window [a, b] and its minimum x0, in log
  // G, or in u = log(G_end - G) where G_end > 0 (the last bracket, next to the
  // march's sonic flux); lg is the minimum's log G, f its value, and [lo, hi]
  // the window in log G.
  struct NearMiss {
    double lg, a, b, x0, G_end, f, lo, hi;
  };
  std::array<NearMiss, 8> near{};
  std::size_t near_n = 0;
  // The fold search of a cooled duct (#1167, #1190, #1191).
  const bool may_turn = pb.Tt_exit < pb.Tt0;
  // The root on the branch continuous from zero flow: the FIRST fall of
  // the excess through zero, scanned up from low flux. The excess need not
  // be monotone: near choke a cooled duct's Rayleigh gain can outgrow its
  // friction (a short duct, entrance-enhanced heat transfer and fully
  // developed f: 0.76 of it on a 1.27-diameter impingement crossflow
  // segment), so it rises again toward the choke. Taking the choke whenever
  // the excess was still positive there, or the root nearest the choke,
  // jumped that duct to its sonic flux at a few Pa of drive. Only with no
  // fall below the choke does the duct choke.
  // A fall and rise of the excess inside one ln-2 bracket (a cooled duct
  // whose needed drive peaks and turns back) leaves both of its ends
  // positive: testing the ends alone read such a duct choked while a warm
  // start found its first crossing (#1167). Only cooling can turn the
  // excess back up (a Rayleigh gain), so on a cooled duct a bracket with
  // both ends positive is also searched: an interior one where the cubic
  // Hermite interpolant of its ends' values and slopes (kRayleighSlopeStep)
  // has an interior minimum, the last one (ending at the march's sonic
  // flux) at fluxes 4^-j of that end below it. Brent's minimiser looks for
  // a point at or below zero near each minimum, and the first fall is then
  // bracketed below that point. A cooled bracket whose ends straddle zero
  // is walked in halves with the same test (#1190),
  // and solved in the first part that holds a fall. An interior cooled
  // bracket with both ends positive and no minimum is walked the same way
  // where the needed drive at an end reaches kRayleighBothGate of the drive
  // (#1206). Heated and adiabatic ducts, and a cooled bracket with no
  // minimum below that gate, scan exactly as before. A half whose
  // cubic is not accurate enough to rule out a fold is halved again (#1392).
  // first_fall(top) scans log G up to top, in ln-2 brackets from top - 7, and
  // returns the bracket of the first fall below top (or the root, where a
  // straddle split already solved it). The cold call scans up to the choke;
  // a cooled warm call scans below its bracket (#1191).
  struct FirstFall {
    bool found = false;
    bool past_subsonic = false;  // no fall up to the march's sonic flux
    double lo = 0.0, f_lo = 0.0, hi = 0.0, f_hi = 0.0;
    double root = std::nan("");  // log G of the root, where already solved
  };
  const double log_G_min = std::log(G_max) + 0.5 * std::log(std::numeric_limits<double>::min());
  auto first_fall = [&](double top, double start = std::nan("")) {
    double lo = std::isfinite(start) ? start : std::max(top - 7.0, log_G_min);
    double f_lo = F(lo);
    double step = 7.0;
    while (f_lo <= 0.0 && lo > log_G_min) {
      lo = std::max(lo - step, log_G_min);
      f_lo = F(lo);
      step *= 2.0;
    }
    if (f_lo <= 0.0) {
      throw std::runtime_error("fanno-rayleigh (first_fall): no sign change");
    }
    // A fall counts only at a flux the march carries subsonically: at the
    // choke itself the march's own error can read as choked, and F encodes
    // that as negative too (it put Brent onto the choke, reported unchoked).
    // A bracket whose upper end the march reads as choked is cut back to the
    // largest flux it still carries subsonically, and the fall is tested
    // there: the march sonics ~3e-7 below the choke relation's flux, so the
    // last bracket's end at the choke always reads choked, and breaking there
    // skipped every root above its lower end, ~0.93 Gc (#1161).
    // With the excess still positive there, no subsonic flux matches the
    // drive, and the duct is choked even where the excess at Gc itself reads
    // negative: a static exit's E(G) is steep enough that the gap between
    // the two (with kRayleighZetaFloor) leaves a band of 0.1-8 Pa of drive
    // below the choke.
    bool found = false;
    double root = std::nan("");  // log G of the root, where already solved
    bool past_subsonic = false;
    // Slopes are dF/dlog G.
    const double slope_step = std::isfinite(start)
                          ? std::min(kRayleighSlopeStep, (top - start) / kRayleighSlopeParts)
                          : kRayleighSlopeStep;
    auto slope = [&](double x, double fx) {
      return (fx - F(x - slope_step)) / slope_step;
    };
    // A point at or below zero, by minimising F over [a, b] of log G from
    // x0 inside it, or NaN: the first fall then lies between a and it.
    // brent_min_to_zero of f (F in log G, or in u where G_end > 0); on the
    // grid a minimum that stays within kRayleighNearMiss Pt0 above zero is
    // kept for the check on tau after the search (#1402).
    auto min_to_zero = [&](const auto& f, double a, double b, double x0, double G_end) {
      if (!single_only) {
        return brent_min_to_zero(f, a, b, x0, kRayleighDipTol);
      }
      double t_min = std::nan(""), f_min = std::numeric_limits<double>::infinity();
      auto ft = [&](double t) {
        const double v = f(t);
        if (v < f_min) {
          f_min = v;
          t_min = t;
        }
        return v;
      };
      const double t = brent_min_to_zero(ft, a, b, x0, kRayleighDipTol);
      if (std::isnan(t) && f_min < kRayleighNearMiss * pb.Pt0) {
        const bool in_u = G_end > 0.0;
        auto lg_of = [&](double v) { return in_u ? std::log(G_end - std::exp(v)) : v; };
        const NearMiss n{lg_of(t_min), a, b, t_min, G_end, f_min,
                         in_u ? lg_of(b) : a, in_u ? lg_of(a) : b};
        // A dip the walk's halves minimise again is one near-miss, kept at its
        // lowest value: a minimum inside another's window is the same dip.
        std::size_t k = 0;
        while (k < near_n && !((n.lg >= near[k].lo && n.lg <= near[k].hi) ||
                               (near[k].lg >= n.lo && near[k].lg <= n.hi))) {
          ++k;
        }
        if (k < near_n) {
          if (n.f < near[k].f) {
            near[k] = n;
          }
        } else if (near_n < near.size()) {
          near[near_n++] = n;
        }
      }
      return t;
    };
    auto dip_in = [&](double a, double b, double x0) { return min_to_zero(F, a, b, x0, 0.0); };
    // Whether a both-positive bracket is walked (kRayleighBothGate, #1206).
    const double drive = pb.Pt0 - pb.P;
    auto walk_both = [&](double fa, double fb) {
      return std::max(std::abs(drive - fa), std::abs(drive - fb)) >= kRayleighBothGate * drive;
    };
    double s_lo = std::nan("");  // slope at lo, NaN not yet read
    double x_prev = std::nan(""), f_prev = 0.0;  // the scan point before lo
    double hi = lo, f_hi = f_lo;
    // The Hermite test of [lo, hi] (#1167): the cubic interpolant of its
    // ends' values and slopes (s_lo read here if not yet, then s_hi, which
    // it returns through its argument). Where the cubic has an interior
    // minimum, F is minimised over [lo, the cubic's next maximum, or hi]: a
    // point at or below zero there, or NaN.
    auto hermite_dip = [&](double& s_hi, bool s_hi_known = false) {
      if (std::isnan(s_lo)) {
        s_lo = slope(lo, f_lo);
      }
      if (!s_hi_known) {
        s_hi = slope(hi, f_hi);
      }
      const double H = hi - lo;
      const double qa = 6.0 * (f_lo - f_hi) + 3.0 * H * (s_lo + s_hi);
      const double qb = -6.0 * (f_lo - f_hi) - 4.0 * H * s_lo - 2.0 * H * s_hi;
      const double qc = H * s_lo;
      double t_min = std::nan(""), t_max = 1.0;
      if (std::abs(qa) > kRayleighHermiteDegenerate * (std::abs(qb) + std::abs(qc))) {
        const double disc = qb * qb - 4.0 * qa * qc;
        if (disc > 0.0) {
          const double r = std::sqrt(disc);
          const double t1 = (-qb - r) / (2.0 * qa), t2 = (-qb + r) / (2.0 * qa);
          for (const double t : {t1, t2}) {
            if (t > 0.0 && t < 1.0) {
              if (2.0 * qa * t + qb > 0.0) {
                t_min = t;
              }
            }
          }
          for (const double t : {t1, t2}) {
            if (t > 0.0 && t < 1.0 && 2.0 * qa * t + qb < 0.0 && t > t_min) {
              t_max = t;
            }
          }
        }
      } else if (qb > 0.0 && -qc / qb > 0.0 && -qc / qb < 1.0) {
        t_min = -qc / qb;
      }
      if (!std::isfinite(t_min)) {
        return std::nan("");
      }
      const double b = lo + t_max * H;
      const double x0 = lo + std::clamp(t_min, kRayleighDipStartMargin * t_max,
                                        (1.0 - kRayleighDipStartMargin) * t_max) *
                                 H;
      double x = dip_in(lo, b, x0);
      // s_lo is a backward difference over slope_step, so a minimum inside
      // that step just behind lo reads as a fall at lo, and the window above
      // starts past it (#1404). Where F is back above f_lo a step above lo,
      // [lo - slope_step, lo + slope_step] holds a turn and is searched too.
      // F(lo - slope_step) = f_lo - slope_step s_lo > f_lo > 0, so a point
      // found there is bracketed from lo - slope_step.
      if (std::isnan(x) && s_lo < 0.0) {
        const double r = std::min(lo + slope_step, hi);
        if (F(r) > f_lo) {
          x = dip_in(lo - slope_step, r, lo);
          if (std::isfinite(x)) {
            lo -= slope_step;
            f_lo = F(lo);
            s_lo = slope(lo, f_lo);
          }
        }
      }
      return x;
    };
    // Whether F can fall to zero and turn back inside [a, b] where its cubic
    // Hermite interpolant is off by at most eps (a quartic's error, 16 eps
    // t^2 (1 - t)^2, of slope kRayleighFoldErrorSlope eps): somewhere between the
    // first point where the cubic is within eps of zero or below and the last
    // where it is within eps of zero or above, it does not clearly fall.
    auto may_fold = [&](double a, double fa, double sa, double b, double fb, double sb,
                        double eps) {
      const double H = b - a;
      const double d2 = 3.0 * (fb - fa) - H * (2.0 * sa + sb);
      const double d3 = 2.0 * (fa - fb) + H * (sa + sb);
      constexpr int n = kRayleighFoldSamples;
      int first = n + 1, last = -1;
      std::array<double, n + 1> ds{};
      for (int k = 0; k <= n; ++k) {
        const double t = static_cast<double>(k) / n;
        const double h = fa + t * (H * sa + t * (d2 + t * d3));
        ds[k] = H * sa + t * (2.0 * d2 + 3.0 * t * d3);
        if (h <= eps) {
          first = std::min(first, k);
        }
        if (h >= -eps) {
          last = k;
        }
      }
      for (int k = first; k <= last; ++k) {
        if (ds[k] >= -kRayleighFoldErrorSlope * eps) {
          return true;
        }
      }
      return false;
    };
    // The walk of a cooled bracket [a, b], F(a) > 0: halved, and each half
    // given the Hermite test; a half whose cubic cannot rule out a fold
    // (may_fold, with the error the parent's shows at its middle in value and
    // slope, / 16 for the half) is halved again (#1392). Returns whether the first fall was
    // bracketed, in lo .. f_hi.
    std::function<bool(double, double, double, double, double, double, int)> walk_part;
    walk_part = [&](double a, double fa, double sa, double b, double fb, double sb, int depth) {
      const double m = 0.5 * (a + b);
      const double fm = F(m);
      const double sm = slope(m, fm);
      const double H = b - a;
      const double even = std::abs(fm - (0.5 * (fa + fb) + 0.125 * H * (sa - sb)));
      const double odd =
          kRayleighFoldOdd * std::abs(H * sm - (1.5 * (fb - fa) - 0.25 * H * (sa + sb)));
      const double eps = kRayleighFoldSafety * (even + odd) / 16.0;
      auto half = [&](double x0, double f0, double s0, double x1, double f1, double s1) {
        lo = x0;
        f_lo = f0;
        s_lo = s0;
        hi = x1;
        f_hi = f1;
        double s = s1;
        const double x = hermite_dip(s, true);
        if (std::isfinite(x)) {
          // hermite_dip may have moved lo behind x0 (a turn inside s0's step).
          x0 = lo;
          f0 = f_lo;
          s0 = s_lo;
          // The point found can lie past a first fall and a rise: it ends a
          // bracket that is tested like any other. Without this 68 of the 23360
          // calls of kRayleighFoldSafety's scan miss, all on shifted grids; no
          // duct was found that needs it on this one, so no test pins it.
          x1 = hi = x;
          f1 = f_hi = F(x);
          s1 = slope(x1, f1);
        }
        if (depth < kRayleighFoldDepth && may_fold(x0, f0, s0, x1, f1, s1, eps)) {
          return walk_part(x0, f0, s0, x1, f1, s1, depth + 1);
        }
        return f1 <= 0.0;
      };
      return half(a, fa, sa, m, fm, sm) || half(m, fm, sm, b, fb, sb);
    };
    while (hi < top) {
      x_prev = (hi > lo) ? lo : std::nan("");
      f_prev = f_lo;
      lo = hi;
      f_lo = f_hi;
      hi = std::min(top, lo + std::log(2.0));
      const bool cut = !(march_at(std::exp(hi)).zeta_min > kRayleighZetaFloor);
      if (cut) {
        hi = subsonic_end(lo, hi);
      }
      f_hi = F(hi);
      if (f_lo > 0.0 && f_hi <= 0.0) {
        found = true;
        if (may_turn) {
          // A cooled bracket whose ends straddle zero can still hold a
          // fall, a rise and a later fall, and Brent may take the later
          // one (#1190). Its ends' slopes alone miss such a turn wherever
          // the fold sits near an end, so the bracket is walked in halves
          // (walk_part) with the same Hermite test on each: the first part
          // that straddles zero, or a point at or below zero at a part's
          // minimum, ends the bracket. On the last
          // bracket (cut == true), a near-choke fold sits 1e-4 to 1e-2 below
          // hi, so also walk the 4^-j end grid if the root lands in the final
          // part. Its first fall is the bracket's (F(lo) > 0), with fewer
          // crossings after it. The whole bracket's root is kept where that
          // part holds it, so a bracket with no turn returns the same root.
          const double whole = brent(F, lo, hi, f_lo, f_hi, 0.0);
          const double end = hi, f_end = f_hi;
          const double lo0 = lo;
          if (std::isnan(s_lo)) {
            s_lo = slope(lo, f_lo);
          }
          const double s_a = s_lo;
          walk_part(lo0, f_lo, s_a, end, f_end, slope(end, f_end), 1);
          const bool split_hit = hi < end;
          if (cut && !split_hit) {
            const double G_end = std::exp(end);
            auto x_of_u = [&](double u) { return std::log(G_end - std::exp(u)); };
            auto Fu = [&](double u) { return F(x_of_u(u)); };
            double xa = lo0, fa = F(lo0);
            double xb = lo, fb = f_lo;
            bool have_a = (xb > xa) && fa > 0.0;
            for (int j = kRayleighEndGridFirst; j <= kRayleighEndGridLast + 1; ++j) {
              const double xc =
                  (j > kRayleighEndGridLast) ? end : end + std::log1p(-std::pow(4.0, -j));
              if (!(xc > xb)) {
                continue;
              }
              const double fc = (j > kRayleighEndGridLast) ? f_end : F(xc);
              if (fc <= 0.0) {
                lo = xb;
                f_lo = fb;
                hi = xc;
                f_hi = fc;
                break;
              }
              if (have_a && fb < fa && fb <= fc) {
                const double ua = std::log(G_end - std::exp(xa));
                const double uc = (j > kRayleighEndGridLast)
                                      ? std::log(G_end) - (kRayleighEndGridLast + 1) * std::log(4.0)
                                      : std::log(G_end - std::exp(xc));
                const double ub = std::log(G_end - std::exp(xb));
                const double u = min_to_zero(Fu, uc, ua, ub, G_end);
                if (std::isfinite(u)) {
                  lo = xa;
                  f_lo = fa;
                  hi = x_of_u(u);
                  f_hi = F(hi);
                  break;
                }
              }
              xa = xb;
              fa = fb;
              xb = xc;
              fb = fc;
              have_a = true;
            }
          }
          if (whole >= lo && whole <= hi) {
            root = whole;
          }
        }
        break;
      }
      if (!(may_turn && f_lo > 0.0 && f_hi > 0.0)) {
        s_lo = std::nan("");
        if (cut) {
          past_subsonic = f_hi > 0.0;
          break;
        }
        continue;
      }
      if (cut) {
        // The last bracket ends at the march's sonic flux, where the excess
        // varies on the scale of the distance to it, not of log G: a fold
        // there sits 1e-4 to 1e-2 of the flux below the end (the issue's
        // ducts). Sample at fluxes 4^-j of the end below it, in order, and
        // search each sampled minimum in u = log(G_end - G).
        const double G_end = std::exp(hi);
        auto x_of_u = [&](double u) { return std::log(G_end - std::exp(u)); };
        auto Fu = [&](double u) { return F(x_of_u(u)); };
        double xa = x_prev, fa = f_prev;  // two points back
        double xb = lo, fb = f_lo;        // one point back
        bool have_a = std::isfinite(xa) && fa > 0.0;
        for (int j = kRayleighEndGridFirst; j <= kRayleighEndGridLast + 1 && !found; ++j) {
          const double xc =
              (j > kRayleighEndGridLast) ? hi : hi + std::log1p(-std::pow(4.0, -j));
          if (!(xc > xb)) {
            continue;
          }
          const double fc = (j > kRayleighEndGridLast) ? f_hi : F(xc);
          if (fc <= 0.0) {
            lo = xb;
            f_lo = fb;
            hi = xc;
            f_hi = fc;
            found = true;
            break;
          }
          if (have_a && fb < fa && fb <= fc) {
            // At the end itself (xc = hi) u is -inf: bound the window at the
            // next grid distance, 4^-(Last+1) of the end, instead.
            const double ua = std::log(G_end - std::exp(xa));
            const double uc = (j > kRayleighEndGridLast)
                                  ? std::log(G_end) - (kRayleighEndGridLast + 1) * std::log(4.0)
                                  : std::log(G_end - std::exp(xc));
            const double ub = std::log(G_end - std::exp(xb));
            const double u = min_to_zero(Fu, uc, ua, ub, G_end);
            if (std::isfinite(u)) {
              lo = xa;
              f_lo = fa;
              hi = x_of_u(u);
              f_hi = F(hi);
              found = true;
              break;
            }
          }
          xa = xb;
          fa = fb;
          xb = xc;
          fb = fc;
          have_a = true;
        }
        if (!found) {
          past_subsonic = true;
        }
        break;
      }
      // An interior bracket: the cubic Hermite interpolant of the ends'
      // values and slopes. An interior minimum of it (one turn, or a fall,
      // rise and fall) is searched, over [lo, the cubic's next maximum].
      double s_hi = 0.0;
      const double x = hermite_dip(s_hi);
      if (std::isfinite(x)) {
        hi = x;
        f_hi = F(x);
        found = walk_part(lo, f_lo, s_lo, hi, f_hi, slope(hi, f_hi), 1);
        break;
      }
      if (walk_both(f_lo, f_hi)) {
        // The cubic of the whole bracket shows no turn, but a dip narrower
        // than it near one end can hide from its ends' slopes (#1206): walk
        // it in halves with the same test (walk_part). A part
        // end at or below zero, or a point at or below zero at a part's
        // minimum, ends the bracket below it; otherwise the scan goes on from
        // the whole bracket's end as before, so a bracket with no dip is
        // scanned to the same root.
        const double lo0 = lo, f_lo0 = f_lo;
        const double end = hi, f_end = f_hi, s_end = s_hi;
        found = walk_part(lo0, f_lo0, s_lo, end, f_end, s_end, 1);
        if (found) {
          break;
        }
        lo = lo0;
        f_lo = f_lo0;
        hi = end;
        f_hi = f_end;
      }
      s_lo = s_hi;
    }
    FirstFall out_ff;
    out_ff.found = found;
    out_ff.past_subsonic = past_subsonic;
    out_ff.lo = lo;
    out_ff.f_lo = f_lo;
    out_ff.hi = hi;
    out_ff.f_hi = f_hi;
    out_ff.root = root;
    return out_ff;
  };
  auto solve_fall = [&](const FirstFall& ff) {
    return std::exp(std::isfinite(ff.root) ? ff.root
                                           : brent(F, ff.lo, ff.hi, ff.f_lo, ff.f_hi, 0.0));
  };
  // The excess at the top of the search's subsonic range where it reads
  // choked: how clearly the duct chokes (kRayleighChokedMargin).
  double f_top = std::nan("");
  // The search: warm bracket, else the choke and the first fall below it.
  auto search = [&]() {
    choked = false;
    mode = ChokeMode::kExit;
    xs_choke = pb.L;
    dlg_choke = 0.0;
    lg_onset_choked = std::nan("");
    G = 0.0;
    done = false;
    f_top = std::nan("");
    // A warm start: a tight bracket around the previous flux, widened. A
    // Newton iterate's flux is usually within 0.1% of the last one. On a
    // cooled duct, whose excess can turn, the bracket is not widened
    // (kRayleighWarmBracket): a wider one could hold a fall, a rise and a later
    // fall, and Brent could take the later one (#1167, #1227); the cold scan,
    // which looks for the first, decides those.
    if (pb.G_guess > 0.0 && pb.G_guess < G_max && pb.P > 0.0) {
      double w = kRayleighWarmBracket;
      double lo = std::log(pb.G_guess * (1.0 - w));
      double hi = std::log(std::min(G_max * (1.0 - 1e-12), pb.G_guess * (1.0 + w)));
      double f_lo = F(lo), f_hi = F(hi);
      while (!may_turn && (f_lo <= 0.0 || f_hi > 0.0) && w < 1.0) {
        w *= 8.0;
        if (f_lo <= 0.0) {
          hi = lo;
          f_hi = f_lo;
          lo = std::log(pb.G_guess * std::max(1.0 - w, 1e-6));
          f_lo = F(lo);
        } else {
          lo = hi;
          f_lo = f_hi;
          hi = std::log(std::min(G_max * (1.0 - 1e-12), pb.G_guess * (1.0 + w)));
          f_hi = F(hi);
        }
      }
      // Only a bracket whose upper end is itself unchoked holds a plain root;
      // one that straddles the choke goes the cold way below. On a cooled duct
      // an end whose excess is within the march's noise of zero (both crossings
      // of a fold's dip are roots there) has no sign, and Brent converged on a
      // noise crossing next to it: a warm bracket ending on the dip's rising
      // crossing returned that crossing (#1221). Such a bracket goes the cold
      // way too.
      const double noise = kRayleighExcessNoise * pb.Pt0;
      const bool ends_clear = !may_turn || (f_lo > noise && f_hi < -noise);
      if (f_lo > 0.0 && f_hi <= 0.0 && ends_clear &&
          march_at(std::exp(hi)).zeta_min > kRayleighZetaFloor) {
        // A cooled duct's excess can fall, rise and fall again, and a guess
        // just above a later fall brackets that one (#1191): the warm root then
        // depended on the solver's history. Its root is checked against the
        // cold one by the cold scan itself, run up to the bracket's lower end:
        // a fall below it is the first fall, and the root. Its brackets are
        // placed from lo, not from the choke; both scans walk their brackets
        // in parts (#1190, #1206), so a fold that hides between one scan's
        // bracket ends is not left to the other's, and the check matches the
        // cold root to the root's rounding, which within ~1e-5 of a fold's
        // peak drive is up to 1e-3 (and the derivatives' noise below ~1 Pa).
        // Without a fall below it the warm bracket holds the first fall.
        if (may_turn) {
          const FirstFall ff = first_fall(lo);
          if (ff.found) {
            G = solve_fall(ff);
            done = true;
          }
        }
        if (!done) {
          // b, not the secant root (#1375's polish): a warm root's +-3e-13
          // of log G is below Newton's resolution of the network, and the
          // secant root's extra march cost 9-16 % per warm call.
          G = std::exp(brent(F, lo, hi, f_lo, f_hi, 1e-13));
          done = true;
        }
      }
    }
    if (!done) {
      const Choke ck = choked_flux(pb, pb.Pt0, pb.Tt0, pb.Tt_exit, X, std::nan(""), single_only);
      mode = ck.mode;
      xs_choke = ck.xs;
      dlg_choke = ck.dlg;
      lg_onset_choked = ck.lg_onset_choked;
      const double Gc = ck.G;
      const MarchEnd mc = march_at(Gc);
      const double Fc =
          (pb.P > 0.0)
              ? rayleigh_exit_pressure(pb.duct(Gc, pb.Tt0, pb.Tt_exit, &X), mc, pb.exit_total) - pb.P
              : 1.0;
      const FirstFall ff = first_fall(std::log(Gc));
      if (ff.found) {
        G = solve_fall(ff);
      } else {
        choked = Fc >= 0.0 || pb.P <= 0.0 || ff.past_subsonic;
        G = Gc;
        f_top = ff.past_subsonic ? ff.f_hi : Fc;
      }
    }
  };
  // The polish: tau's root in [lg0 - h, lg0 + h] around main's (h from
  // kRayleighPolishBracket, widened 8x up to kRayleighPolishTurnSpan: a
  // wider one could hold a later fall of a cooled duct), the top
  // cut back to tau's subsonic end where tau's march chokes there, as
  // first_fall cuts. No fall below a cut top: choked, at tau's G*. Main's
  // choke with a clear excess (f_top_main above kRayleighChokedMargin Pt0)
  // skips the bracket. Returns false where no bracket settles it (never on
  // #1361's harness): the caller then searches again on tau.
  auto polish = [&](double f_top_main) {
    const double cap = std::log(G_max * (1.0 - 1e-12));
    const double lg0 = std::log(G);
    auto tau_choke = [&]() {
      const Choke ck = choked_flux(pb, pb.Pt0, pb.Tt0, pb.Tt_exit, X, lg0);
      G = ck.G;
      mode = ck.mode;
      xs_choke = ck.xs;
      dlg_choke = ck.dlg;
      lg_onset_choked = ck.lg_onset_choked;
      choked = true;
      return true;
    };
    if (choked && (pb.P <= 0.0 || f_top_main > kRayleighChokedMargin * pb.Pt0)) {
      return tau_choke();
    }
    const bool main_choked = choked;
    // An unchoked root: the search's scan ends at the choke relation's G*
    // (first_fall(log Gc)), but at a throat, whose G* is the backward march's
    // (#1365), tau's march can stay subsonic a little past it (1e-11 .. 7e-8
    // in log G over #1361's F1-F7), and the polish's bracket is not capped
    // there. A root past G* is the choke at G*, so the unchoked branch ends
    // at G* and the choking drive is the exit pressure there. An exit choke's
    // G* is tau's own onset (#1374, choked_flux's exit_onset), so none of its
    // roots lies past it. Read by the excess at G*, not by G > G*: there the
    // root's rounding (1e-13 in log G) is ~2e-3 Pa of a static exit's drive.
    // G* (tau's own edge search) is computed only for a root near the onset
    // (kRayleighSettleZeta).
    // Only where a throat can bind or the exit's gate is not fully open: an
    // exit choke's G* is otherwise the floor edge of this very march, and no
    // unchoked root of it lies above (#1374; the check's forward onset costs
    // ~10 marches near the onset).
    auto may_settle = [&](double lg) {
      const RayleighDuct d = pb.duct(std::exp(lg), pb.Tt0, pb.Tt_exit, &X);
      return !rising_zeros(d).empty() || exit_gate(d, pb.Pt0) < 1.0;
    };
    auto settle = [&](double lo, double f_lo, double lg) {
      if (march_at(std::exp(lg)).zeta_min < kRayleighSettleZeta && may_settle(lg)) {
        const double lc = std::log(choked_flux(pb, pb.Pt0, pb.Tt0, pb.Tt_exit, X, lg0).G);
        if (lg > lc) {
          const double f_c = F(lc);
          if (f_c > 0.0) {
            return tau_choke();
          }
          lg = brent(F, lo, lc, f_lo, f_c, 1e-13, true);
        }
      }
      G = std::exp(lg);
      choked = false;
      return true;
    };
    for (double h = kRayleighPolishBracket;; h *= 8.0) {
      const double lo = lg0 - h;
      double hi = std::min(lg0 + h, cap);
      const double f_lo = F(lo);
      if (f_lo > 0.0) {
        const double top = hi;
        const bool cut = !(march_at(std::exp(hi)).zeta_min > kRayleighZetaFloor);
        if (cut) {
          hi = subsonic_end(lo, hi);
        }
        const double f_hi = F(hi);
        // Near a fold's peak tau's first fall lies further from main's root than
        // the first bracket, and a widened one can hold the fold's rise and its
        // later fall: solved as it stood, it returned the later one (#1397, up
        // to 1.9 % too much flux, as #1227's warm brackets), so it is scanned.
        // A drive between main's own peak and tau's (within 3.2e-8 Pt0 on 619
        // ducts, 1.4e-7 on #1402's) has no first fall on main: its dip is
        // checked on tau before the polish (kRayleighNearMiss).
        const bool widened = h > kRayleighPolishBracket && !main_choked;
        if (f_hi <= 0.0 && !widened) {
          return settle(lo, f_lo, brent(F, lo, hi, f_lo, f_hi, 1e-13, true));
        }
        if (widened && !cut) {
          const FirstFall ff = first_fall(top, lo);
          if (ff.found) {
            return settle(ff.lo, ff.f_lo, std::log(solve_fall(ff)));
          }
        }
        if (cut) {
          // Both ends positive up to tau's sonic flux: a fold's root pair can
          // lie between them (#1167's kLast within 0.26 Pa of tau's peak
          // drive read choked). The cold scan's test of its last bracket
          // (#1206) decides, from lo. Only around main's unchoked root: where
          // main read choked the bracket sits at main's G*, not at a fold.
          const FirstFall ff = main_choked ? FirstFall{} : first_fall(top, lo);
          if (ff.found) {
            return settle(ff.lo, ff.f_lo, std::log(solve_fall(ff)));
          }
          // No fall up to the cut top, but the choking drive is tau's exit
          // pressure at G* (settle's rule), and the cut top is not G*:
          // - at a throat G* lies below tau's sonic flux (5.5e-10 in G on
          //   test_fanno_sonic_throat_1334's serghides duct), and P_exit rises
          //   again between them (by 1.25 Pa there), so both ends can be
          //   positive while the excess at G* is not. Main's grid reads that
          //   duct choked or not by its own error at G* (-712 Pa before
          //   #1348, +92 Pa after); without this the onset moved with it (G
          //   jumped by 3.9e-9);
          // - at an exit choke G* is the floor edge to adjacent doubles
          //   (kRayleighExitOnsetTol), the cut top only to
          //   kRayleighSubsonicEndTol (1e-12 in log G, ~0.3 Pa of a static
          //   exit's drive). A root in between read choked: on GCC #1161's
          //   cooled static duct (Tt0 1200 K) cut 7.1e-13 below G*, its
          //   excess +0.022 Pa there and -0.225 Pa at G*, so it read choked
          //   up to 0.225 Pa below its sonic drive (main's search unchoked).
          // The root then lies below G*. Only where tau's march is still
          // subsonic at G* (at a sonic inlet it is choked there, and F is the
          // choke indicator).
          const double lc = std::log(choked_flux(pb, pb.Pt0, pb.Tt0, pb.Tt_exit, X, lg0).G);
          if (lc > lo && march_at(std::exp(lc)).zeta_min > kRayleighZetaFloor) {
            const double f_c = F(lc);
            if (f_c <= 0.0) {
              G = std::exp(brent(F, lo, lc, f_lo, f_c, 1e-13, true));
              choked = false;
              return true;
            }
          }
          return tau_choke();
        }
      }
      if (h >= kRayleighPolishTurnSpan) {
        return false;
      }
    }
  };
  // The search runs on main's single grid, and only its answer is re-solved
  // on the tau march (the polish): tau costs ~4x main per flux (128 steps
  // against 32, ~2 marches for T), and 85-100 of a cold cooled solve's ~100
  // fluxes are scan, fold and edge probes that only bracket. With the polish
  // the root is tau's, found in a bracket around main's root (main and tau
  // roots differ by <= 1e-5 on #1361's harness); where tau's march chokes
  // inside that bracket the duct chokes, at tau's own G*. On #1361's named
  // ducts G is full tau's to 1e-13 and its tangents to 5e-11.
  single_only = pb.Tt_exit < pb.Tt0;
  near_n = 0;
  search();
  if (single_only) {
    single_only = false;
    memo_n = 0;
    // A grid dip that came within the grid's error of zero below the root
    // may fall on tau (#1402): each one, from the lowest flux, is minimised
    // again on tau in its own coordinate, and a fall sends the whole search to
    // tau. Where tau's weight is 0 its march is the grid's, and the dip is
    // skipped. An insertion sort: at most near.size() entries, and GCC's -O3
    // -Warray-bounds misreads std::sort's introsort on a fixed array's prefix.
    for (std::size_t i = 1; i < near_n; ++i) {
      const NearMiss key = near[i];
      std::size_t j = i;
      for (; j > 0 && key.lg < near[j - 1].lg; --j) {
        near[j] = near[j - 1];
      }
      near[j] = key;
    }
    bool tau_falls = false;
    for (std::size_t i = 0; i < near_n && !tau_falls && near[i].lg < std::log(G); ++i) {
      const NearMiss& n = near[i];
      if (!(tau_inputs(pb.duct(std::exp(n.lg), pb.Tt0, pb.Tt_exit, &X), pb.Pt0).phi > 0.0)) {
        continue;
      }
      if (n.G_end > 0.0) {
        auto Fu = [&](double u) { return F(std::log(n.G_end - std::exp(u))); };
        tau_falls = std::isfinite(brent_min_to_zero(Fu, n.a, n.b, n.x0, kRayleighDipTol));
      } else {
        tau_falls = std::isfinite(brent_min_to_zero(F, n.a, n.b, n.x0, kRayleighDipTol));
      }
    }
    near_n = 0;
    if (tau_falls) {
      search();
    } else if (tau_inputs(pb.duct(G, pb.Tt0, pb.Tt_exit, &X), pb.Pt0).phi > 0.0 && !polish(f_top)) {
      search();
    }
  }
  const MarchEnd m = march_at(G);
  out.G = G;
  out.choked = choked;
  out.M_in = m.M_in;
  out.M_exit = choked ? 1.0 : exit_mach(m);
  if (!pb.with_derivatives) {
    return out;
  }
  // Exact discrete tangents through the fixed-step marches (#1276) via
  // DualN<4> seeded in (G, Pt0, Tt0, Tt_exit), replacing the internal
  // Richardson/central finite differences:
  //   unchoked  E(G; Pt0, Tt0, Tt_exit, Y) - P_target = 0 (one forward dual march)
  //   kInlet    G = fanno_sonic_mass_flux(Pt0, Tt0, Y) (analytic, zero marches)
  //   kExit     Psi = inlet_w - back_w_inlet = 0 (one backward dual march)
  //   kThroat   Psi from the sonic singular point x* (one backward dual march
  //             from x*, which moves as -N_p / N_x; #1334).
  if (choked && mode == ChokeMode::kInlet) {
    out.dG_dPt0 = G / pb.Pt0;
    out.dG_dTt0 = isentropic_flux_slopes(pb.Pt0, pb.Tt0, 1.0, X).dTt;
    out.dG_dTt_exit = 0.0;
    out.dG_dP_target = 0.0;
    if (!pb.dirs->empty()) {
      out.dG_ddir.assign(pb.dirs->size(), 0.0);
      for (std::size_t i = 0; i < pb.dirs->size(); ++i) {
        out.dG_ddir[i] = isentropic_flux_t(pb.Pt0, DualT<1>::constant(pb.Tt0),
                                           DualT<1>::constant(1.0),
                                           mix_tangent<1>(X, &(*pb.dirs)[i], 0))
                             .d[0];
      }
    }
    return out;
  }

  const RayleighDuct d_root = pb.duct(G, pb.Tt0, pb.Tt_exit, &X);
  const bool throat = choked && mode == ChokeMode::kThroat;
  // An exit choke (#1374), ln G* = lg_b + chi dlg: each root's relation at
  // that root, G_b = G* e^(-chi dlg) and G_f = G* e^((1 - chi) dlg). W is not
  // linear on that scale near a throat's handover: taken at G* instead of
  // G_f, dG/dTt0 was 4e-6 of itself off on the trough at L 0.0283 m.
  // No forward onset found (exit_onset kept the backward root, or step 5's
  // G_fwd): the backward relation alone, as before #1374.
  const bool exit_choke = choked && !throat && mode == ChokeMode::kExit &&
                          std::isfinite(lg_onset_choked);
  const double chi_v0 = exit_choke ? exit_gate(d_root, pb.Pt0) : 0.0;
  const double G_b = exit_choke ? G * std::exp(-chi_v0 * dlg_choke) : G;
  // W at the onset's choked end: its unchoked end is degenerate there (u's
  // maximum reaches 1 as sigma -> 0, the finish's quadratic has a double
  // root; a negative discriminant left a stale end, dG/dTt_exit = 0 on the
  // long duct at 479.9 K), the choked end sits on sigma_N(T) = 0 with
  // dsigma/dtau = N(L) < 0. W is C1 through the onset.
  const double G_f = exit_choke ? std::exp(lg_onset_choked) : G;
  const RayleighDuct d_b = pb.duct(G_b, pb.Tt0, pb.Tt_exit, &X);
  const RayleighDuct d_f = pb.duct(G_f, pb.Tt0, pb.Tt_exit, &X);
  const double xs = throat ? xs_choke : pb.L;
  Dual4 rel_dual;
  if (throat) {
    // Psi = inlet_w(Pt0, Tt0, G) - back_w_from(x*(G, Tt0, Tt_exit)) = 0.
    rel_dual = inlet_w_dual(pb.Pt0, pb.Tt0, G, X) -
               back_w_from_dual(d_root, pb.Pt0, throat_x_dual(d_root, xs));
  } else if (choked) {
    // ChokeMode::kExit (#1374): ln G* = lg_b + chi dlg, lg_b the backward
    // root of Psi = inlet_w - back_w_inlet, lg_b + dlg the forward onset, the
    // root of the march's exit w W, chi = exit_gate. Each root's tangent is
    // exact; dlg's is their difference, chi's through N(L) and lam_L.
    rel_dual = inlet_w_dual(pb.Pt0, pb.Tt0, G_b, X) - back_w_inlet_dual(d_b, pb.Pt0);
  } else {
    const Dual4 w_exit = march_w_exit_dual(d_root, pb.Pt0);
    rel_dual = rayleigh_exit_pressure_dual(d_root, w_exit, pb.exit_total);
  }
  const double R_G = rel_dual.d[0];
  Dual4 W;    // the forward march's exit w, the forward onset's relation
  Dual4 chi;  // exit_gate
  if (exit_choke) {
    W = march_w_exit_dual(d_f, pb.Pt0);
    const Dual4 G_dual = Dual4::seed(G_b, 0);
    const Dual4 Tt0_dual = Dual4::seed(pb.Tt0, 2);
    const Dual4 Tte_dual = Dual4::seed(pb.Tt_exit, 3);
    const Dual4 N_L = rayleigh_dw_dx_dual(Dual4::constant(0.0), Tte_dual,
                                          (Tte_dual - Tt0_dual) / pb.L, G_dual, d_b);
    const Dual4 dTt_dx_dual = (Tte_dual - Tt0_dual) / pb.L;
    chi = exit_gate_of(d_b, pb.Pt0, N_L,
                       rayleigh_friction_length<Dual4>(d_b, G_dual, Tte_dual, pb.Pt0),
                       [&](double x) {
                         return rayleigh_dw_dx_dual(Dual4::constant(0.0),
                                                    Tt0_dual + dTt_dx_dual * x, dTt_dx_dual,
                                                    G_dual, d_b);
                       });
  }
  // d ln G* = (1 - chi) d ln G_b + chi d ln G_f + dlg dchi, dchi through G_b.
  auto exit_blend = [&](double dG_b, double dG_f, double chi_p) {
    if (!exit_choke) {
      return dG_b;
    }
    return (1.0 - chi.v) * dG_b + chi.v * dG_f + G * dlg_choke * (chi_p + chi.d[0] * dG_b);
  };
  out.dG_dPt0 = exit_blend(-rel_dual.d[1] / R_G, exit_choke ? -W.d[1] / W.d[0] : 0.0, chi.d[1]);
  out.dG_dTt0 = exit_blend(-rel_dual.d[2] / R_G, exit_choke ? -W.d[2] / W.d[0] : 0.0, chi.d[2]);
  out.dG_dTt_exit =
      exit_blend(-rel_dual.d[3] / R_G, exit_choke ? -W.d[3] / W.d[0] : 0.0, chi.d[3]);
  out.dG_dP_target = choked ? 0.0 : 1.0 / R_G;
  if (pb.dirs->empty()) {
    return out;
  }

  // Composition directions: the exact tangent of the relation at fixed G
  // along v (#1310), over the exact discrete tangent R_G.
  out.dG_ddir.assign(pb.dirs->size(), 0.0);
  for (std::size_t i = 0; i < pb.dirs->size(); ++i) {
    const double R_v =
        throat ? throat_relation_ddir(d_root, pb.Pt0, xs, (*pb.dirs)[i])
               : rayleigh_relation_ddir(d_b, pb.Pt0, choked, pb.exit_total, (*pb.dirs)[i]);
    double dG_f = 0.0;
    double chi_v = 0.0;
    if (exit_choke) {
      const MixTangent<1> m_v = mix_tangent<1>(X, &(*pb.dirs)[i], 0);
      dG_f = -march_w_comp(d_f, pb.Pt0, m_v, false).d[0] / W.d[0];
      const double dTt_dx = (pb.Tt_exit - pb.Tt0) / pb.L;
      const DualT<1> N_L = rayleigh_dw_dx_t(DualT<1>::constant(0.0),
                                            DualT<1>::constant(pb.Tt_exit), dTt_dx, G_b, d_b, m_v);
      chi_v = exit_gate_of(d_b, pb.Pt0, N_L, rayleigh_friction_length_comp(d_b, pb.Pt0, m_v),
                           [&](double x) {
                             return rayleigh_dw_dx_t(DualT<1>::constant(0.0),
                                                     DualT<1>::constant(pb.Tt0 + dTt_dx * x),
                                                     dTt_dx, G_b, d_b, m_v);
                           })
                  .d[0];
    }
    out.dG_ddir[i] = exit_blend(-R_v / R_G, dG_f, chi_v);
  }
  return out;
}

}  // namespace

FannoRayleighMarch fanno_rayleigh_march(double G, double Pt0, double Tt0, double Tt_exit,
                                        const std::vector<double>& X, double L, double D,
                                        double roughness, const std::string& friction_model,
                                        double f_multiplier) {
  check_duct(L, D);
  check_friction(roughness, f_multiplier);
  if (!validation::is_finite_positive(G) || !validation::is_finite_positive(Pt0) ||
      !validation::is_finite_positive(Tt0) || !validation::is_finite_positive(Tt_exit)) {
    throw std::invalid_argument("fanno_rayleigh_march: G, Pt0, Tt0 and Tt_exit must be positive");
  }
  const RayleighDuct d{G, Tt0, Tt_exit, L, D, roughness, f_multiplier, &X, &friction_model};
  const MarchEnd m = march_zeta(d, Pt0);
  FannoRayleighMarch out;
  out.M_in = m.M_in;
  out.zeta_min = m.zeta_min;
  out.zeta_peak = m.zeta_peak;
  out.M_exit = exit_mach(m);
  const FannoMachState s = fanno_state_at_mach(G, Tt_exit, out.M_exit, X);
  out.P_exit = s.P;
  out.T_exit = s.T;
  out.Pt_exit = G * exit_per_flux(out.M_exit, Tt_exit, X, true);
  return out;
}

double fanno_rayleigh_choked_mass_flux(double Pt0, double Tt0, double Tt_exit,
                                       const std::vector<double>& X, double L, double D,
                                       double roughness, const std::string& friction_model,
                                       double f_multiplier) {
  check_duct(L, D);
  check_friction(roughness, f_multiplier);
  if (!validation::is_finite(Pt0) || !validation::is_finite(Tt0) ||
      !validation::is_finite(Tt_exit)) {
    throw std::invalid_argument(
        "fanno_rayleigh_choked_mass_flux: Pt0, Tt0 and Tt_exit must be finite");
  }
  static const std::vector<std::vector<double>> kNone;
  const RayleighProblem pb{Pt0, Tt0, Tt_exit, 0.0, L, D, roughness, f_multiplier, &X,
                           &friction_model, false, -1.0, &kNone, false};
  return choked_flux(pb, Pt0, Tt0, Tt_exit, X).G;
}

namespace {

// The three constants below were scanned on the 350 regime cases (duct and
// exit kind) of #1398's and #1396's LSODA duct sets whose exit pressure
// reaches Pt0. The truth was the largest reading of the march on a q = k/1000
// grid plus 1 - 4^-j to j = 20; the metric, flags missed at P_target = that
// peak (1 - delta), delta 1e-3 .. 1e-9.
//
// Forward fluxes q G*, q = k / kRayleighPressureGainScan, at which
// rayleigh_pressure_gain reads the exit pressure, before it closes in on G*
// and refines the largest reading. P_exit(G) is smooth; on these ducts it has
// at most one interior maximum (19 of 350), and most rise into G*. Scan: 2
// misses an interior peak at 0.68 G* (#1396's C106); 4 .. 128 miss none.
constexpr int kRayleighPressureGainScan = 16;
// Readings at q = 1 - 4^-j, j = 3 .. kRayleighPressureGainApproach, below G*.
// At a sonic inlet the exit pressure rises to its supremum as G -> G*, while
// the reading at G* itself is the choked state: 0.047 Pt0 on #1398's V73,
// whose forward roots reach 1.108 Pt0 at 0.9999 G*. Scan: 3 misses 2 cases
// at 1e-3 and 64 at 1e-9, 5 misses C49 (LSODA's 1.0445 Pt0); 6 .. 16 miss none.
constexpr int kRayleighPressureGainApproach = 13;
// Golden-section steps between the largest reading's neighbours: the bracket
// shrinks by 0.618^40 = 4e-9. Scan: 10 misses 2 cases at 1e-7 and 98 at
// 1e-9; 20 .. 60 miss none.
constexpr int kRayleighPressureGainRefine = 40;

// Whether some forward flux 0 < G <= G* has an exit pressure at or above
// pb.P (#1406), for P_target >= Pt0. Cooling raises the total pressure
// (Rayleigh: dPt/Pt = -gamma M^2 / 2 dTt/Tt), so with Tt_exit < Tt0 the exit
// pressure can end above Pt0; friction and heat only lower it, so it cannot
// with Tt_exit >= Tt0. As G -> 0 the exit pressure tends to Pt0 (every term
// goes as G^2), so a forward flux reaching P_target >= Pt0 is a root of the
// forward relation: the regime exists exactly where the readings reach it.
template <typename ExitPressure>
bool rayleigh_pressure_gain(const RayleighProblem& pb, double Pt0, double Tt0, double Tt_exit,
                            const std::vector<double>& X, const ExitPressure& exit_pressure_at) {
  if (!(Tt_exit < Tt0)) {
    return false;
  }
  const double G_star = choked_flux(pb, Pt0, Tt0, Tt_exit, X).G;
  const double P_target = pb.P;
  constexpr double kChoked = -std::numeric_limits<double>::infinity();
  // Below G*, a flux counts only where tau's march carries it subsonically,
  // as the channel flow counts it (kRayleighZetaFloor). Reading main's grid
  // past tau's floor as well (next to a sonic inlet) steered the refinement:
  // of #1406's 350 regime cases, 72 missed a P_target 1e-9 below the peak of
  // tau's readings and 4 flagged one 1e-6 above it.
  auto subsonic_exit_pressure = [&](double G) {
    const RayleighDuct d = pb.duct(G, Tt0, Tt_exit, &X);
    const MarchEnd tau = march_zeta(d, Pt0);
    return tau.zeta_min > kRayleighZetaFloor ? rayleigh_exit_pressure(d, tau, pb.exit_total)
                                             : kChoked;
  };
  // (q, exit pressure), q ascending; the last is G* itself.
  std::vector<std::pair<double, double>> qp;
  qp.reserve(kRayleighPressureGainScan + kRayleighPressureGainApproach);
  auto read = [&](double q) {
    const double p = q < 1.0 ? subsonic_exit_pressure(q * G_star) : exit_pressure_at(G_star);
    qp.emplace_back(q, p);
    return p >= P_target;
  };
  for (int k = 1; k < kRayleighPressureGainScan; ++k) {
    if (read(static_cast<double>(k) / kRayleighPressureGainScan)) {
      return true;
    }
  }
  double gap = 1.0 / 64.0;  // 4^-3
  for (int j = 3; j <= kRayleighPressureGainApproach; ++j, gap *= 0.25) {
    // Ascending and distinct: a repeated q left the largest reading's upper
    // neighbour equal to itself, and the refinement searched below it only.
    if (1.0 - gap <= qp.back().first) {
      continue;
    }
    if (read(1.0 - gap)) {
      return true;
    }
  }
  if (read(1.0)) {
    return true;
  }
  std::size_t i = 0;
  for (std::size_t k = 1; k < qp.size(); ++k) {
    if (qp[k].second > qp[i].second) {
      i = k;
    }
  }
  if (i == 0 || i + 1 == qp.size()) {
    return false;  // the largest reading at an end: no interior maximum
  }
  // Golden section between the largest reading's neighbours.
  const double r = 0.5 * (std::sqrt(5.0) - 1.0);
  double a = qp[i - 1].first;
  double b = qp[i + 1].first;
  double c = b - r * (b - a);
  double e = a + r * (b - a);
  double pc = subsonic_exit_pressure(c * G_star);
  double pe = subsonic_exit_pressure(e * G_star);
  for (int it = 0; it < kRayleighPressureGainRefine; ++it) {
    if (pc >= P_target || pe >= P_target) {
      return true;
    }
    // A choked reading lies above every subsonic flux: search below it.
    if (pc > pe || pe == kChoked) {
      b = e;
      e = c;
      pe = pc;
      c = b - r * (b - a);
      pc = subsonic_exit_pressure(c * G_star);
    } else {
      a = c;
      c = e;
      pc = pe;
      e = a + r * (b - a);
      pe = subsonic_exit_pressure(e * G_star);
    }
  }
  return pc >= P_target || pe >= P_target;
}

}  // namespace

FannoChokedAlternative fanno_rayleigh_choked_alternative(
    double Pt0, double Tt0, double Tt_exit, const std::vector<double>& X, double P_target,
    bool exit_total, double L, double D, double roughness, const std::string& friction_model,
    double f_multiplier) {
  check_duct(L, D);
  check_friction(roughness, f_multiplier);
  if (!validation::is_finite_positive(Pt0) || !validation::is_finite_positive(Tt0) ||
      !validation::is_finite_positive(Tt_exit) || !validation::is_finite(P_target)) {
    throw std::invalid_argument(
        "fanno_rayleigh_choked_alternative: Pt0, Tt0 and Tt_exit must be positive, P_target "
        "finite");
  }
  FannoChokedAlternative out;
  static const std::vector<std::vector<double>> kNone;
  const RayleighProblem pb{Pt0, Tt0, Tt_exit, P_target, L, D, roughness, f_multiplier, &X,
                           &friction_model, exit_total, -1.0, &kNone, false};
  // The exit pressure a forward flux G reaches, read as the polish reads it
  // (see below): tau's march, or main's grid where tau is choked.
  auto exit_pressure_at = [&](double G) {
    const RayleighDuct d = pb.duct(G, Tt0, Tt_exit, &X);
    const MarchEnd tau = march_zeta(d, Pt0);
    return rayleigh_exit_pressure(
        d, tau.zeta_min > kRayleighZetaFloor ? tau : march_zeta(d, Pt0, true), exit_total);
  };
  if (!(Pt0 > P_target)) {
    // No forward drive: fanno_rayleigh_channel_flow returns no flow, and no
    // forward choked state is compared against (admissible, G, exit_margin
    // not evaluated). pressure_gain (#1406): does a forward flux reach
    // P_target all the same?
    out.exit_margin = std::numeric_limits<double>::quiet_NaN();
    out.pressure_gain = rayleigh_pressure_gain(pb, Pt0, Tt0, Tt_exit, X, exit_pressure_at);
    return out;
  }
  // The exit pressure at the choke that rayleigh_raw_flow's polish reads (its
  // settle rule), so "admissible" is the kernel's own verdict: tau's march at
  // G* where tau is still subsonic there (a throat, whose G* lies below tau's
  // sonic flux, or an exit choke, whose G* is tau's own floor edge). Main's
  // single grid answered before, and differed from tau by its truncation at
  // G*: on test_fanno_sonic_throat_1334's serghides duct -712 Pa before
  // #1348 and +81 Pa after, so choked read admissible up to 81 Pa above a
  // drive the channel flow solved unchoked (#1382 review). Where tau is
  // choked at G* (a sonic inlet) its exit is the sonic line, and main's
  // grid, which the cold path's choke test (Fc) reads, decides.
  out.G = choked_flux(pb, Pt0, Tt0, Tt_exit, X).G;
  out.exit_margin = exit_pressure_at(out.G) - P_target;
  out.admissible = out.exit_margin >= 0.0;
  return out;
}

FannoChannelFlow fanno_rayleigh_channel_flow(
    double Pt0, double Tt0, double Tt_exit, const std::vector<double>& X, double P_target,
    bool exit_total, double L, double D, double roughness, const std::string& friction_model,
    double f_multiplier, double G_guess, const std::vector<std::vector<double>>& dY_directions,
    bool with_derivatives) {
  check_duct(L, D);
  check_friction(roughness, f_multiplier);
  FannoChannelFlow out;
  const double drive = Pt0 - P_target;
  static const std::vector<std::vector<double>> kNoDirections;
  const std::vector<std::vector<double>>& dirs = with_derivatives ? dY_directions : kNoDirections;
  if (!validation::is_finite(Pt0) || !validation::is_finite(Tt0) ||
      !validation::is_finite(Tt_exit) || !validation::is_finite(P_target)) {
    throw std::invalid_argument(
        "fanno_rayleigh_channel_flow: Pt0, Tt0, Tt_exit and P_target must be finite");
  }
  // As fanno_channel_flow: at exactly zero drive, the cubic's slope (#1209).
  if (!(drive >= 0.0) || !(Pt0 > 0.0) || !(Tt0 > 0.0) || !(Tt_exit > 0.0) ||
      (drive == 0.0 && !with_derivatives)) {
    out.dG_ddir.assign(dirs.size(), 0.0);
    return out;
  }
  RayleighProblem pb{Pt0, Tt0, Tt_exit, P_target, L, D, roughness, f_multiplier, &X,
                     &friction_model, exit_total, G_guess, &dirs, with_derivatives};
  if (drive >= kFannoFlowDriveFloor) {
    FannoChannelFlow raw = rayleigh_raw_flow(pb);
    raw.M_exit_root = raw.M_exit;
    return raw;
  }
  // Below the floor: same C1 low-Mach closure (or odd-cubic fallback) as
  // fanno_channel_flow (#1216).
  pb.P = Pt0 - kFannoFlowDriveFloor;
  pb.with_derivatives = true;
  const FannoChannelFlow at = rayleigh_raw_flow(pb);
  SigmaDerivs sig_d;
  if (with_derivatives && drive > 0.0) {
    sig_d = compute_floor_sigma_derivs(
        at,
        [&](double d_eval) {
          RayleighProblem pb_d = pb;
          pb_d.P = Pt0 - d_eval;
          pb_d.G_guess = at.G;
          pb_d.dirs = &kNoDirections;
          return rayleigh_raw_flow(pb_d);
        },
        [&](const std::vector<double>& Xk) {
          RayleighProblem pb_x = pb;
          pb_x.X = &Xk;
          pb_x.G_guess = at.G;
          pb_x.dirs = &kNoDirections;
          return rayleigh_raw_flow(pb_x);
        },
        X, dirs);
  }
  return apply_sub_floor_blend(at, sig_d, Pt0, Tt0, Tt_exit, X, drive, exit_total, L, D, roughness,
                               friction_model, f_multiplier, dirs, with_derivatives, false);
}

}  // namespace combaero
