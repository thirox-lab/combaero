// Regression tests for #1355: frictionless adiabatic fanno_channel_flow
// (f_multiplier == 0 with "fixed" or any registered friction model).
//
// With f = 0 the duct is isentropic (M_in = M_exit, Pt_exit = Pt0):
//   - exit_total == false: isentropic nozzle flux at P_target, choking at G*.
//   - exit_total == true: choked at G* for every drive >= kFannoFlowDriveFloor
//     (matching the f -> 0+ limit), blended smoothly by the odd cubic below.
// All partials are analytic and verified against central differences.

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

#include "composition.h"
#include "compressible.h"
#include "fanno_mach.h"
#include "thermo.h"

using namespace combaero;

namespace {

std::vector<double> air_X() {
  std::vector<double> X(num_species(), 0.0);
  X[species_index_from_name("N2")] = 0.78084;
  X[species_index_from_name("O2")] = 0.20946;
  X[species_index_from_name("AR")] = 0.00934;
  X[species_index_from_name("CO2")] = 0.00036;
  return X;
}

std::vector<double> dir_o2_n2() {
  std::vector<double> v(num_species(), 0.0);
  v[species_index_from_name("O2")] = 0.5;
  v[species_index_from_name("N2")] = -0.5;
  return v;
}

std::vector<double> dir_ch4() {
  std::vector<double> v(num_species(), 0.0);
  v[species_index_from_name("CH4")] = 1.0;
  return v;
}

std::vector<double> shift_X(const std::vector<double>& Y, const std::vector<double>& v, double s) {
  std::vector<double> Ys(Y.size(), 0.0);
  for (std::size_t k = 0; k < Y.size(); ++k) {
    Ys[k] = Y[k] + s * v[k];
  }
  return mass_to_mole(Ys);
}

}  // namespace

TEST(FannoFrictionless1355, ReproducerTableEvaluatesAndMatchesIsentropicFlux) {
  const std::vector<double> X = air_X();
  constexpr double Pt0 = 2.0e5;
  constexpr double Tt0 = 400.0;
  constexpr double L = 0.5;
  constexpr double D = 0.01;
  const double G_star = fanno_sonic_mass_flux(Pt0, Tt0, X);

  for (const double drive : {0.0, 0.5, 1.0, 300.0, 3.0e4, 1.5e5}) {
    const double P = Pt0 - drive;
    const FannoChannelFlow r0 =
        fanno_channel_flow(Pt0, Tt0, X, P, false, L, D, 0.0, "fixed", 0.0, -1.0, {}, false);
    const FannoChannelFlow r1 = fanno_channel_flow(
        Pt0, Tt0, X, P, false, L, D, 0.0, "fixed", 0.0, -1.0, {dir_o2_n2(), dir_ch4()}, true);
    const FannoChannelFlow rh = fanno_channel_flow(
        Pt0, Tt0, X, P, false, L, D, 0.0, "haaland", 0.0, -1.0, {dir_o2_n2(), dir_ch4()}, true);

    EXPECT_DOUBLE_EQ(r0.G, r1.G) << "drive=" << drive;
    EXPECT_DOUBLE_EQ(r1.G, rh.G) << "drive=" << drive;
    EXPECT_EQ(r0.choked, r1.choked) << "drive=" << drive;
    EXPECT_EQ(r1.choked, rh.choked) << "drive=" << drive;
    EXPECT_DOUBLE_EQ(r1.M_in, r1.M_exit) << "drive=" << drive;
    EXPECT_DOUBLE_EQ(r1.dG_dTt_exit, 0.0) << "drive=" << drive;
    EXPECT_TRUE(std::isfinite(r1.dG_dP_target)) << "drive=" << drive;
    EXPECT_TRUE(std::isfinite(r1.dG_dPt0)) << "drive=" << drive;
    EXPECT_TRUE(std::isfinite(r1.dG_dTt0)) << "drive=" << drive;
    ASSERT_EQ(r1.dG_ddir.size(), 2u);
    EXPECT_TRUE(std::isfinite(r1.dG_ddir[0])) << "drive=" << drive;
    EXPECT_TRUE(std::isfinite(r1.dG_ddir[1])) << "drive=" << drive;

    if (drive == 0.0) {
      EXPECT_FALSE(r1.choked);
      EXPECT_DOUBLE_EQ(r1.G, 0.0);
      EXPECT_LT(r1.dG_dP_target, 0.0);
      EXPECT_DOUBLE_EQ(r1.dG_dPt0, -r1.dG_dP_target);
    } else if (drive < kFannoFlowDriveFloor) {
      EXPECT_FALSE(r1.choked);
      EXPECT_GT(r1.G, 0.0);
      EXPECT_LT(r1.dG_dP_target, 0.0);
    } else if (drive < 1.0e5) {
      EXPECT_FALSE(r1.choked);
      const double G_iso = mass_flux_isentropic(Tt0, Pt0, P, X);
      EXPECT_NEAR(r1.G / G_iso, 1.0, 1e-8) << "drive=" << drive;
      EXPECT_DOUBLE_EQ(r1.M_exit_root, r1.M_exit);
    } else {
      EXPECT_TRUE(r1.choked);
      EXPECT_DOUBLE_EQ(r1.G, G_star);
      EXPECT_DOUBLE_EQ(r1.M_in, 1.0);
      EXPECT_DOUBLE_EQ(r1.M_exit, 1.0);
      EXPECT_DOUBLE_EQ(r1.dG_dP_target, 0.0);
    }
  }

  // Unknown friction model must still throw even with f_multiplier == 0.
  EXPECT_THROW(
      fanno_channel_flow(Pt0, Tt0, X, Pt0 - 300.0, false, L, D, 0.0, "unknown_model", 0.0),
      std::invalid_argument);
  // Wrong-length composition direction must throw on both branches.
  const std::vector<double> bad_dir(3, 0.0);
  EXPECT_THROW(
      fanno_channel_flow(Pt0, Tt0, X, Pt0 - 300.0, false, L, D, 0.0, "fixed", 0.0, -1.0,
                         {bad_dir}, true),
      std::invalid_argument);
  EXPECT_THROW(
      fanno_channel_flow(Pt0, Tt0, X, Pt0 - 1.5e5, false, L, D, 0.0, "fixed", 0.0, -1.0,
                         {bad_dir}, true),
      std::invalid_argument);
}

TEST(FannoFrictionless1355, TotalExitChokesAtSonicFluxAndBlendsSubFloor) {
  const std::vector<double> X = air_X();
  constexpr double Pt0 = 2.0e5;
  constexpr double Tt0 = 400.0;
  const double G_star = fanno_sonic_mass_flux(Pt0, Tt0, X);

  for (const double drive : {1.0, 300.0, 3.0e4}) {
    const FannoChannelFlow r = fanno_channel_flow(
        Pt0, Tt0, X, Pt0 - drive, true, 0.5, 0.01, 0.0, "fixed", 0.0, -1.0, {dir_o2_n2()}, true);
    EXPECT_TRUE(r.choked) << "drive=" << drive;
    EXPECT_DOUBLE_EQ(r.G, G_star) << "drive=" << drive;
    EXPECT_DOUBLE_EQ(r.dG_dP_target, 0.0);
    EXPECT_NEAR(r.dG_dPt0, G_star / Pt0, 1e-15 * G_star / Pt0);
  }

  // Sub-floor odd cubic with sigma = 0: h(t) = 0.5 * t * (3 - t^2).
  const double drive = 0.5;
  const double t = drive / kFannoFlowDriveFloor;
  const FannoChannelFlow sub = fanno_channel_flow(
      Pt0, Tt0, X, Pt0 - drive, true, 0.5, 0.01, 0.0, "fixed", 0.0, -1.0, {dir_o2_n2()}, true);
  EXPECT_FALSE(sub.choked);
  EXPECT_NEAR(sub.G, G_star * 0.5 * t * (3.0 - t * t), 1e-12 * G_star);
  EXPECT_LT(sub.dG_dP_target, 0.0);
}

TEST(FannoFrictionless1355, AnalyticPartialsMatchCentralDifferences) {
  const std::vector<double> X = air_X();
  const std::vector<double> Y = mole_to_mass(X);
  const std::vector<double> v_swap = dir_o2_n2();
  const std::vector<double> v_absent = dir_ch4();

  struct Case {
    const char* name;
    double Pt0, Tt0, P;
    bool exit_total;
    std::string model;
    double rel_tol;
  };
  const Case cases[] = {
      {"stat_subfloor", 2.0e5, 400.0, 2.0e5 - 0.5, false, "fixed", 5e-5},
      {"stat_near_floor", 2.0e5, 400.0, 2.0e5 - 1.001, false, "fixed", 5e-5},
      {"stat_300Pa", 2.0e5, 400.0, 2.0e5 - 300.0, false, "fixed", 1e-6},
      {"stat_30kPa", 2.0e5, 400.0, 2.0e5 - 3.0e4, false, "fixed", 1e-6},
      {"stat_choked", 2.0e5, 400.0, 2.0e5 - 1.5e5, false, "fixed", 1e-6},
      {"stat_neg_P", 2.0e5, 400.0, -100.0, false, "fixed", 1e-6},
      {"stat_1e8_1Pa", 1.0e8, 400.0, 1.0e8 - 1.01, false, "fixed", 5e-5},
      {"stat_3000K", 2.0e5, 3000.0, 1.5e5, false, "fixed", 1e-6},
      {"stat_50K", 2.0e5, 50.0, 1.5e5, false, "fixed", 1e-6},
      {"stat_haaland_0", 2.0e5, 400.0, 2.0e5 - 300.0, false, "haaland", 1e-6},
      {"tot_subfloor", 2.0e5, 400.0, 2.0e5 - 0.5, true, "fixed", 5e-5},
      {"tot_choked", 2.0e5, 400.0, 2.0e5 - 300.0, true, "fixed", 1e-6},
  };

  for (const auto& c : cases) {
    const FannoChannelFlow r = fanno_channel_flow(
        c.Pt0, c.Tt0, X, c.P, c.exit_total, 0.5, 0.01, 0.0, c.model, 0.0, -1.0,
        {v_swap, v_absent}, true);
    auto G_at = [&](double Pt0, double Tt0, double P, const std::vector<double>& Xv) {
      return fanno_channel_flow(Pt0, Tt0, Xv, P, c.exit_total, 0.5, 0.01, 0.0, c.model, 0.0,
                                -1.0, {}, false)
          .G;
    };
    const double drive = c.Pt0 - c.P;
    const double hP = std::max(1e-4 * (c.P > 0.0 ? std::min(drive, c.P) : c.Pt0), 1e-6);
    const double hT = 1e-5 * c.Tt0;
    const double hY = 1e-5;

    const double fd_P = (G_at(c.Pt0, c.Tt0, c.P + hP, X) - G_at(c.Pt0, c.Tt0, c.P - hP, X)) /
                        (2.0 * hP);
    const double fd_Pt0 =
        (G_at(c.Pt0 + hP, c.Tt0, c.P, X) - G_at(c.Pt0 - hP, c.Tt0, c.P, X)) / (2.0 * hP);
    const double fd_Tt0 =
        (G_at(c.Pt0, c.Tt0 + hT, c.P, X) - G_at(c.Pt0, c.Tt0 - hT, c.P, X)) / (2.0 * hT);
    const double fd_swap =
        (G_at(c.Pt0, c.Tt0, c.P, shift_X(Y, v_swap, hY)) -
         G_at(c.Pt0, c.Tt0, c.P, shift_X(Y, v_swap, -hY))) /
        (2.0 * hY);
    const double fd_absent =
        (-3.0 * r.G + 4.0 * G_at(c.Pt0, c.Tt0, c.P, shift_X(Y, v_absent, hY)) -
         G_at(c.Pt0, c.Tt0, c.P, shift_X(Y, v_absent, 2.0 * hY))) /
        (2.0 * hY);

    if (r.choked) {
      EXPECT_DOUBLE_EQ(r.dG_dP_target, 0.0) << c.name;
    } else {
      EXPECT_NEAR(r.dG_dP_target, fd_P, c.rel_tol * std::abs(fd_P)) << c.name;
    }
    EXPECT_NEAR(r.dG_dPt0, fd_Pt0, c.rel_tol * std::abs(fd_Pt0)) << c.name;
    EXPECT_NEAR(r.dG_dTt0, fd_Tt0, c.rel_tol * std::abs(fd_Tt0)) << c.name;
    EXPECT_NEAR(r.dG_ddir[0], fd_swap, c.rel_tol * std::abs(fd_swap)) << c.name;
    EXPECT_NEAR(r.dG_ddir[1], fd_absent, c.rel_tol * std::abs(fd_absent)) << c.name;
  }
}

TEST(FannoFrictionless1355, C1ContinuityAcrossFloorAndChoke) {
  const std::vector<double> X = air_X();
  constexpr double Pt0 = 2.0e5;
  constexpr double Tt0 = 400.0;
  const std::vector<std::vector<double>> dirs = {dir_o2_n2()};

  // Across drive = kFannoFlowDriveFloor = 1 Pa.
  constexpr double eps = 1e-6;
  const FannoChannelFlow rm = fanno_channel_flow(
      Pt0, Tt0, X, Pt0 - (kFannoFlowDriveFloor - eps), false, 0.5, 0.01, 0.0, "fixed", 0.0, -1.0,
      dirs, true);
  const FannoChannelFlow rp = fanno_channel_flow(
      Pt0, Tt0, X, Pt0 - (kFannoFlowDriveFloor + eps), false, 0.5, 0.01, 0.0, "fixed", 0.0, -1.0,
      dirs, true);
  EXPECT_NEAR(rp.G / rm.G, 1.0, 1e-5);
  EXPECT_NEAR(rp.dG_dP_target / rm.dG_dP_target, 1.0, 1e-5);
  EXPECT_NEAR(rp.dG_dPt0 / rm.dG_dPt0, 1.0, 1e-5);
  EXPECT_NEAR(rp.dG_dTt0 / rm.dG_dTt0, 1.0, 1e-5);
  EXPECT_NEAR(rp.dG_ddir[0] / rm.dG_ddir[0], 1.0, 1e-5);

  // Across the sonic choke pressure P* (C1: G, dG/dP -> 0, dG/dPt0, dG/dTt0, dG/dY continuous).
  const double Pc_est = critical_pressure_ratio(Tt0, Pt0, X) * Pt0;
  double a = Pc_est * 0.999;
  double b = Pc_est * 1.001;
  for (int it = 0; it < 60; ++it) {
    const double mid = 0.5 * (a + b);
    if (fanno_channel_flow(Pt0, Tt0, X, mid, false, 0.5, 0.01, 0.0, "fixed", 0.0, -1.0, {},
                           false)
            .choked) {
      a = mid;
    } else {
      b = mid;
    }
  }
  const double P_star = 0.5 * (a + b);
  const FannoChannelFlow rc = fanno_channel_flow(
      Pt0, Tt0, X, P_star * (1.0 - 1e-10), false, 0.5, 0.01, 0.0, "fixed", 0.0, -1.0, dirs, true);
  const FannoChannelFlow ru = fanno_channel_flow(
      Pt0, Tt0, X, P_star * (1.0 + 1e-10), false, 0.5, 0.01, 0.0, "fixed", 0.0, -1.0, dirs, true);
  EXPECT_TRUE(rc.choked);
  EXPECT_FALSE(ru.choked);
  EXPECT_NEAR(ru.G / rc.G, 1.0, 1e-12);
  EXPECT_NEAR(ru.dG_dP_target, 0.0, 1e-6);
  EXPECT_NEAR(ru.dG_dPt0 / rc.dG_dPt0, 1.0, 1e-6);
  EXPECT_NEAR(ru.dG_dTt0 / rc.dG_dTt0, 1.0, 1e-6);
  EXPECT_NEAR(ru.dG_ddir[0] / rc.dG_ddir[0], 1.0, 1e-6);
}

TEST(FannoFrictionless1355, MatchesVanishingFrictionLimit) {
  const std::vector<double> X = air_X();
  constexpr double Pt0 = 2.0e5;
  constexpr double Tt0 = 400.0;
  const std::vector<std::vector<double>> dirs = {dir_o2_n2()};

  for (const double drive : {0.5, 1.0, 300.0, 3.0e4, 1.5e5}) {
    const FannoChannelFlow r0 = fanno_channel_flow(
        Pt0, Tt0, X, Pt0 - drive, false, 0.5, 0.01, 0.0, "fixed", 0.0, -1.0, dirs, true);
    const FannoChannelFlow r8 = fanno_channel_flow(
        Pt0, Tt0, X, Pt0 - drive, false, 0.5, 0.01, 0.0, "fixed", 1e-8, -1.0, dirs, true);
    EXPECT_NEAR(r0.G / r8.G, 1.0, 1e-6) << "drive=" << drive;
    if (!r0.choked) {
      EXPECT_NEAR(r0.dG_dP_target / r8.dG_dP_target, 1.0, 1e-6) << "drive=" << drive;
    }
    EXPECT_NEAR(r0.dG_dPt0 / r8.dG_dPt0, 1.0, 1e-6) << "drive=" << drive;
    EXPECT_NEAR(r0.dG_dTt0 / r8.dG_dTt0, 1.0, 1e-6) << "drive=" << drive;
    EXPECT_NEAR(r0.dG_ddir[0] / r8.dG_ddir[0], 1.0, 1e-5) << "drive=" << drive;
  }
}
