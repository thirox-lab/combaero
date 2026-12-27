// Integral-mean material conductivity over a layer's temperature span (#1201):
// exact closed-form integral per table interval and on the #882 envelope /
// linear continuation, analytic face partial derivatives, and asymmetric
// wall_resistance_fixed_point_derivatives.

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "heat_transfer.h"
#include "materials.h"

using combaero::wall_resistance_fixed_point_derivatives;
using combaero::wall_temperature_profile;
namespace mat = combaero::materials;

namespace {

// Composite Simpson quadrature of material_conductivity over [a, b] on a fine
// grid as an independent numerical check of the closed-form integral.
double simpson_integral(const std::string& name, double a, double b, bool extrapolate, int n) {
  const double h = (b - a) / static_cast<double>(n);
  double sum = mat::material_conductivity(name, a, extrapolate) +
               mat::material_conductivity(name, b, extrapolate);
  for (int i = 1; i < n; ++i) {
    const double t = a + h * static_cast<double>(i);
    sum += (i % 2 == 0 ? 2.0 : 4.0) * mat::material_conductivity(name, t, extrapolate);
  }
  return sum * h / 3.0;
}

}  // namespace

TEST(MaterialConductivityMean, MatchesQuadratureAndCentralDifferences) {
  for (const std::string& name : mat::list_materials()) {
    const auto& m = mat::get_material(name);
    const double env_lo = mat::envelope_T_min(m);
    const double env_hi = mat::envelope_T_max(m);
    const std::vector<std::pair<double, double>> spans = {
        {m.T_min + 10.0, m.T_max - 10.0},
        {m.T_min + 20.0, m.T_min + 20.0 + 1e-8},
        {0.5 * (m.T_min + m.T_max), 0.5 * (m.T_min + m.T_max)},
        {std::max(30.0, env_lo - 40.0), m.T_min + 30.0},
        {m.T_max - 30.0, env_hi + 120.0},
        {std::max(30.0, env_lo - 40.0), env_hi + 120.0},
        {m.T_min - 20.0, m.T_min - 60.0},
        {m.T_max + 20.0, m.T_max + 60.0},
    };
    for (bool extrapolate : {false, true}) {
      for (const auto& sp : spans) {
        const double T1 = sp.first;
        const double T2 = sp.second;
        if (!(T1 > 0.0 && T2 > 0.0)) {
          continue;
        }
        try {
          (void)mat::material_conductivity(name, T1, extrapolate);
          (void)mat::material_conductivity(name, T2, extrapolate);
        } catch (const std::invalid_argument&) {
          EXPECT_THROW(mat::material_conductivity_mean(name, T1, T2, extrapolate),
                       std::invalid_argument);
          continue;
        }

        const auto fwd = mat::material_conductivity_mean(name, T1, T2, extrapolate);
        const auto rev = mat::material_conductivity_mean(name, T2, T1, extrapolate);
        EXPECT_NEAR(fwd.k, rev.k, 1e-13 * std::abs(fwd.k)) << name;
        EXPECT_NEAR(fwd.dk_dT1, rev.dk_dT2, 1e-12 * std::abs(fwd.dk_dT1) + 1e-12) << name;
        EXPECT_NEAR(fwd.dk_dT2, rev.dk_dT1, 1e-12 * std::abs(fwd.dk_dT2) + 1e-12) << name;

        if (T1 == T2) {
          const auto kd = mat::material_conductivity_and_slope(name, T1, extrapolate);
          EXPECT_EQ(fwd.k, kd.k) << name << " " << T1;
          EXPECT_NEAR(fwd.dk_dT1, 0.5 * kd.dk_dT, 1e-14) << name << " " << T1;
          EXPECT_NEAR(fwd.dk_dT2, 0.5 * kd.dk_dT, 1e-14) << name << " " << T1;
          continue;
        }

        const double lo = std::min(T1, T2);
        const double hi = std::max(T1, T2);
        const double ref = simpson_integral(name, lo, hi, extrapolate, 2000) / (hi - lo);
        EXPECT_NEAR(fwd.k, ref, 1e-5 * std::abs(ref) + 1e-8)
            << name << " [" << T1 << ", " << T2 << "] extrap=" << extrapolate;

        // Analytic partials against central differences (away from T1 == T2 tiny spans).
        if (hi - lo > 1e-3) {
          const double h = 1e-4;
          try {
            const double fd1 =
                (mat::material_conductivity_mean(name, T1 + h, T2, extrapolate).k -
                 mat::material_conductivity_mean(name, T1 - h, T2, extrapolate).k) /
                (2.0 * h);
            const double fd2 =
                (mat::material_conductivity_mean(name, T1, T2 + h, extrapolate).k -
                 mat::material_conductivity_mean(name, T1, T2 - h, extrapolate).k) /
                (2.0 * h);
            EXPECT_NEAR(fwd.dk_dT1, fd1, 1e-5 * std::abs(fd1) + 1e-7)
                << name << " dT1 [" << T1 << ", " << T2 << "]";
            EXPECT_NEAR(fwd.dk_dT2, fd2, 1e-5 * std::abs(fd2) + 1e-7)
                << name << " dT2 [" << T1 << ", " << T2 << "]";
          } catch (const std::invalid_argument&) {
            // Near k == 0 continuation boundary.
          }
        }
      }
    }
  }
}

TEST(MaterialConductivityMean, RefusesInvalidInputs) {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  EXPECT_THROW(mat::material_conductivity_mean("alumina", nan, 500.0), std::invalid_argument);
  EXPECT_THROW(mat::material_conductivity_mean("alumina", 500.0, inf), std::invalid_argument);
  EXPECT_THROW(mat::material_conductivity_mean("alumina", 0.0, 500.0), std::invalid_argument);
  EXPECT_THROW(mat::material_conductivity_mean("alumina", 500.0, -10.0), std::invalid_argument);
  EXPECT_THROW(mat::material_conductivity_mean("no_such_material", 500.0, 600.0),
               std::invalid_argument);
}

TEST(WallKT1201, AsymmetricFaceDerivativesMatchCentralDifferences) {
  const std::vector<std::string> mats = {"alumina", "haynes230", "copper"};
  const std::vector<double> thick = {4e-3, 5e-3, 6e-3};
  constexpr double kRf = 1e-4;
  const std::array<double, 4> p = {1950.0, 220.0, 4000.0, 15000.0};

  auto solve_fp = [&](const std::array<double, 4>& par) {
    std::vector<double> r(3, 1e-4);
    for (int it = 0; it < 200; ++it) {
      const auto prof = wall_temperature_profile(par[0], par[1], par[2], par[3], r, kRf);
      std::vector<double> next(3);
      double ch = 0.0;
      for (std::size_t i = 0; i < 3; ++i) {
        const auto km = mat::material_conductivity_mean(mats[i], prof[i], prof[i + 1], false);
        next[i] = thick[i] / km.k;
        ch = std::max(ch, std::abs(next[i] - r[i]) / std::max(std::abs(r[i]), 1e-300));
      }
      r = next;
      if (ch < 1e-14) {
        break;
      }
    }
    return r;
  };

  const auto r = solve_fp(p);
  const auto prof = wall_temperature_profile(p[0], p[1], p[2], p[3], r, kRf);
  std::vector<double> dr_a(3);
  std::vector<double> dr_b(3);
  for (std::size_t i = 0; i < 3; ++i) {
    const auto km = mat::material_conductivity_mean(mats[i], prof[i], prof[i + 1], false);
    const double s = -thick[i] / (km.k * km.k);
    dr_a[i] = s * km.dk_dT1;
    dr_b[i] = s * km.dk_dT2;
  }
  // Confirm the alumina layer genuinely has asymmetric face derivatives.
  EXPECT_GT(std::abs(dr_a[0] - dr_b[0]), 0.2 * std::max(std::abs(dr_a[0]), std::abs(dr_b[0])));

  const auto got =
      wall_resistance_fixed_point_derivatives(p[0], p[1], p[2], p[3], r, kRf, dr_a, dr_b);
  auto sum_vec = [](const std::vector<double>& v) {
    double s = 0.0;
    for (double x : v) {
      s += x;
    }
    return s;
  };
  for (std::size_t j = 0; j < 4; ++j) {
    const double e = 1e-6 * p[j];
    auto hi = p;
    auto lo = p;
    hi[j] += e;
    lo[j] -= e;
    const double fd = (sum_vec(solve_fp(hi)) - sum_vec(solve_fp(lo))) / (2.0 * e);
    EXPECT_NEAR(got[j], fd, 1e-6 * std::abs(fd)) << j;
  }
}
