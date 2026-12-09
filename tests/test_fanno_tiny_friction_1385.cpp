// Regression tests for #1385:
//   1. Tiny positive f_multiplier in adiabatic fanno_channel_flow (both fixed
//      and viscous models, both static and total exits, with and without
//      derivatives) evaluates continuously in G and every partial without
//      throwing fanno_length_between: need 0 < M1 <= M2 <= 1.
//   2. Below the 1 Pa drive floor, static-exit viscous models blend smoothly
//      into the 1 Pa odd cubic via chi_F = F(at.G) / floor in
//      [kFannoLowMachFricLo, kFannoLowMachFricHi], so f_multiplier -> 0+ agrees
//      with f_multiplier == 0 and keeps a finite zero-drive slope.
//   3. Plateau tests fail if either smoothstep window leaves its valid plateau.

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include "composition.h"
#include "fanno_mach.h"
#include "thermo.h"
#include "transport.h"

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

TEST(FannoTinyFriction1385, IssueReproducersEvaluateAcrossTinyMultipliers) {
  const std::vector<double> X = air_X();
  const std::vector<std::vector<double>> dirs = {dir_o2_n2(), dir_ch4()};
  constexpr double Pt0 = 2.0e5;
  constexpr double Tt0 = 400.0;
  constexpr double L = 0.5;
  constexpr double D = 0.01;

  // Issue #1385 reproducer 1: fixed at drive = 2 Pa and haaland at drive = 0.5 Pa.
  const double multipliers[] = {0.0, 1e-308, 1e-18, 1e-16, 1e-14, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4};
  for (const double fm : multipliers) {
    for (const bool exit_total : {false, true}) {
      for (const std::string& model : {"fixed", "haaland", "serghides", "colebrook", "petukhov"}) {
        for (const double drive : {0.0, 0.3, 0.5, 1.0, 2.0, 300.0, 3.0e4, 1.5e5}) {
          const double P = Pt0 - drive;
          const FannoChannelFlow r0 = fanno_channel_flow(Pt0, Tt0, X, P, exit_total, L, D, 0.0,
                                                         model, fm, -1.0, {}, false);
          const FannoChannelFlow r1 = fanno_channel_flow(Pt0, Tt0, X, P, exit_total, L, D, 0.0,
                                                         model, fm, -1.0, dirs, true);
          EXPECT_DOUBLE_EQ(r0.G, r1.G)
              << "model=" << model << " fm=" << fm << " drive=" << drive << " tot=" << exit_total;
          EXPECT_EQ(r0.choked, r1.choked);
          EXPECT_TRUE(std::isfinite(r1.G));
          EXPECT_TRUE(std::isfinite(r1.dG_dP_target));
          EXPECT_TRUE(std::isfinite(r1.dG_dPt0));
          EXPECT_TRUE(std::isfinite(r1.dG_dTt0));
          ASSERT_EQ(r1.dG_ddir.size(), 2u);
          EXPECT_TRUE(std::isfinite(r1.dG_ddir[0]));
          EXPECT_TRUE(std::isfinite(r1.dG_ddir[1]));
          if (drive > 0.0) {
            EXPECT_GT(r1.G, 0.0);
          } else {
            EXPECT_DOUBLE_EQ(r1.G, 0.0);
            EXPECT_LT(r1.dG_dP_target, 0.0);
          }
        }
      }
    }
  }
}

TEST(FannoTinyFriction1385, SubFloorViscousMatchesZeroFrictionLimit) {
  // Issue #1385 reproducer 2: below the 1 Pa floor, haaland at f -> 0+ (1e-8,
  // 1e-10, 1e-12, 1e-308) must match f = 0 on the 1 Pa odd cubic, and the
  // zero-drive slope stays finite and regular as f -> 0+.
  const std::vector<double> X = air_X();
  const std::vector<std::vector<double>> dirs = {dir_o2_n2()};
  constexpr double Pt0 = 2.0e5;
  constexpr double Tt0 = 400.0;
  constexpr double L = 0.5;
  constexpr double D = 0.01;

  for (const std::string& model : {"haaland", "serghides", "colebrook", "petukhov"}) {
    for (const double drive : {0.0, 0.05, 0.3, 0.5, 0.9}) {
      const double P = Pt0 - drive;
      const FannoChannelFlow r0 =
          fanno_channel_flow(Pt0, Tt0, X, P, false, L, D, 0.0, model, 0.0, -1.0, dirs, true);
      for (const double fm : {1e-8, 1e-10, 1e-12, 1e-308}) {
        const FannoChannelFlow rf =
            fanno_channel_flow(Pt0, Tt0, X, P, false, L, D, 0.0, model, fm, -1.0, dirs, true);
        if (drive > 0.0) {
          EXPECT_NEAR(rf.G / r0.G, 1.0, 1e-6)
              << "model=" << model << " drive=" << drive << " fm=" << fm;
          EXPECT_NEAR(rf.dG_dTt0 / r0.dG_dTt0, 1.0, 1e-5);
          EXPECT_NEAR(rf.dG_ddir[0] / r0.dG_ddir[0], 1.0, 1e-5);
        }
        EXPECT_NEAR(rf.dG_dP_target / r0.dG_dP_target, 1.0, 1e-6)
            << "model=" << model << " drive=" << drive << " fm=" << fm;
        EXPECT_NEAR(rf.dG_dPt0 / r0.dG_dPt0, 1.0, 1e-6);
      }
    }
  }
}

TEST(FannoTinyFriction1385, AnalyticPartialsMatchCentralDifferencesAcrossBlendBands) {
  const std::vector<double> X = air_X();
  const std::vector<double> Y = mole_to_mass(X);
  const std::vector<double> v_swap = dir_o2_n2();
  const std::vector<double> v_abs = dir_ch4();

  struct Case {
    const char* name;
    double Pt0;
    double Tt0;
    double drive;
    bool exit_total;
    double L;
    double D;
    const char* model;
    double fm;
    double tol;
  };
  const std::vector<Case> cases = {
      // Pure small_friction_flow (delta_est <= kFannoSmallFricLo)
      {"sf_fixed_2Pa_1e-12", 2e5, 400.0, 2.0, false, 0.5, 0.01, "fixed", 1e-12, 5e-6},
      {"sf_haaland_2Pa_1e-10", 2e5, 400.0, 2.0, false, 0.5, 0.01, "haaland", 1e-10, 5e-6},
      {"sf_haaland_300Pa_1e-12", 2e5, 400.0, 300.0, false, 0.5, 0.01, "haaland", 1e-12, 1e-6},
      {"sf_fixed_choked_1e-14", 2e5, 400.0, 1.5e5, false, 0.5, 0.01, "fixed", 1e-14, 1e-6},
      {"sf_haaland_total_1e-12", 2e5, 400.0, 300.0, true, 0.5, 0.01, "haaland", 1e-12, 1e-6},
      {"sf_1e8_fixed_1e-8", 1e8, 400.0, 1.01, false, 0.5, 0.01, "fixed", 1e-8, 5e-6},
      {"sf_1e8_haaland_1e-6", 1e8, 400.0, 1.01, false, 0.5, 0.01, "haaland", 1e-6, 5e-6},
      // Strictly inside [kFannoSmallFricLo, kFannoSmallFricHi] C2 blend band
      {"blend_fixed_2Pa_1e-7", 2e5, 400.0, 2.0, false, 0.5, 0.01, "fixed", 1e-7, 5e-5},
      {"blend_fixed_300Pa_7e-10", 2e5, 400.0, 300.0, false, 0.5, 0.01, "fixed", 7e-10, 1e-5},
      {"blend_fixed_3e4Pa_7e-12", 2e5, 400.0, 3.0e4, false, 0.5, 0.01, "fixed", 7e-12, 1e-5},
      {"blend_haaland_2Pa_2e-6", 2e5, 400.0, 2.0, false, 0.5, 0.01, "haaland", 2e-6, 5e-5},
      {"blend_haaland_300Pa_2.5e-8", 2e5, 400.0, 300.0, false, 0.5, 0.01, "haaland", 2.5e-8, 1e-5},
      {"blend_haaland_total_6e-11", 2e5, 400.0, 300.0, true, 0.5, 0.01, "haaland", 6e-11, 1e-5},
      // Strictly inside [kFannoLowMachFricLo, kFannoLowMachFricHi] sub-floor band
      // (haaland at 2e5, 400 K, L/D = 50: fm = 1e-5 gives chi_F ~ 3.6e-5)
      {"sub_chiF_mid_0.3Pa", 2e5, 400.0, 0.3, false, 0.5, 0.01, "haaland", 1e-5, 5e-5},
      {"sub_chiF_mid_0.5Pa", 2e5, 400.0, 0.5, false, 0.5, 0.01, "haaland", 1e-5, 5e-5},
      {"sub_chiF_below_0.3Pa", 2e5, 400.0, 0.3, false, 0.5, 0.01, "haaland", 1e-8, 2e-5},
  };

  for (const Case& c : cases) {
    const double P = c.Pt0 - c.drive;
    auto eval_G = [&](double p0, double t0, const std::vector<double>& xk, double pb) {
      return fanno_channel_flow(p0, t0, xk, pb, c.exit_total, c.L, c.D, 0.0, c.model, c.fm, -1.0,
                                {}, false)
          .G;
    };
    const FannoChannelFlow r =
        fanno_channel_flow(c.Pt0, c.Tt0, X, P, c.exit_total, c.L, c.D, 0.0, c.model, c.fm, -1.0,
                           {v_swap, v_abs}, true);

    double hP = std::min(1e-4 * c.drive, 1e-4 * P);
    if (c.drive < kFannoFlowDriveFloor) {
      hP = std::min(hP, 0.1 * std::min(c.drive, kFannoFlowDriveFloor - c.drive));
    } else if (c.drive < 1.1 * kFannoFlowDriveFloor) {
      hP = std::min(hP, 0.1 * (c.drive - kFannoFlowDriveFloor));
    }
    const double hT = (c.drive < kFannoFlowDriveFloor) ? (1e-3 * c.Tt0) : (1e-4 * c.Tt0);
    const double hY = (c.drive < kFannoFlowDriveFloor) ? 1e-3 : 1e-4;

    const double fd_P = (eval_G(c.Pt0, c.Tt0, X, P + hP) - eval_G(c.Pt0, c.Tt0, X, P - hP)) /
                        (2.0 * hP);
    const double fd_Pt = (eval_G(c.Pt0 + hP, c.Tt0, X, P) - eval_G(c.Pt0 - hP, c.Tt0, X, P)) /
                         (2.0 * hP);
    const double fd_Tt = (eval_G(c.Pt0, c.Tt0 + hT, X, P) - eval_G(c.Pt0, c.Tt0 - hT, X, P)) /
                         (2.0 * hT);
    const double fd_Ys = (eval_G(c.Pt0, c.Tt0, shift_X(Y, v_swap, hY), P) -
                          eval_G(c.Pt0, c.Tt0, shift_X(Y, v_swap, -hY), P)) /
                         (2.0 * hY);
    const double fd_Ya = (-3.0 * eval_G(c.Pt0, c.Tt0, X, P) +
                          4.0 * eval_G(c.Pt0, c.Tt0, shift_X(Y, v_abs, hY), P) -
                          eval_G(c.Pt0, c.Tt0, shift_X(Y, v_abs, 2.0 * hY), P)) /
                         (2.0 * hY);

    if (r.choked) {
      EXPECT_DOUBLE_EQ(r.dG_dP_target, 0.0) << c.name;
    } else {
      EXPECT_NEAR(r.dG_dP_target / fd_P, 1.0, c.tol) << c.name;
    }
    EXPECT_NEAR(r.dG_dPt0 / fd_Pt, 1.0, c.tol) << c.name;
    EXPECT_NEAR(r.dG_dTt0 / fd_Tt, 1.0, c.tol) << c.name;
    EXPECT_NEAR(r.dG_ddir[0] / fd_Ys, 1.0, c.tol) << c.name;
    EXPECT_NEAR(r.dG_ddir[1] / fd_Ya, 1.0, c.tol) << c.name;
  }
}

TEST(FannoTinyFriction1385, SmallFrictionWindowBoundAndContinuous) {
  // Pins [kFannoSmallFricLo = 1e-11, kFannoSmallFricHi = 1e-10] inside its
  // valid plateau:
  //   1. Fails if kLo moves below ~1e-13: P* + 100 Pa at fm = 1e-15 throws in
  //      raw_flow_fanno and choked 1.5e5 Pa at fm = 1e-14 clamps to G_max.
  //   2. Fails if kHi moves above ~1e-7: P* + 1 Pa at fm = 1e-8 (delta ~ 2e-7)
  //      must stay on exact Fanno (small_friction_flow's dG/dP errs > 1% there).
  //   3. Smooth sweep in P_target across the blend band has small trapezoid
  //      residue (no jump in G or dG/dP).
  const std::vector<double> X = air_X();
  constexpr double Pt0 = 2.0e5;
  constexpr double Tt0 = 400.0;
  constexpr double L = 0.5;
  constexpr double D = 0.01;
  const double G_star = fanno_sonic_mass_flux(Pt0, Tt0, X);

  // Lower-edge binding: choked at fm = 1e-14 tracks G* * exp(-delta*) rather
  // than clamping prematurely to G*, and P* + 100 Pa at fm = 1e-15 evaluates.
  const FannoChannelFlow r_chk =
      fanno_channel_flow(Pt0, Tt0, X, Pt0 - 1.5e5, false, L, D, 0.0, "fixed", 1e-14);
  const double rel_drop = (G_star - r_chk.G) / G_star;
  EXPECT_GT(rel_drop, 3.0e-13);
  EXPECT_LT(rel_drop, 4.0e-13);

  const double P_star = 105687.549483;
  const FannoChannelFlow r_near_lo =
      fanno_channel_flow(Pt0, Tt0, X, P_star + 100.0, false, L, D, 0.0, "fixed", 1e-15);
  EXPECT_FALSE(r_near_lo.choked);
  EXPECT_TRUE(std::isfinite(r_near_lo.dG_dP_target));

  // Upper-edge binding: P* + 1 Pa at fm = 1e-8 (delta_est ~ 2e-7 > kHi) must
  // match the independent forward fanno_duct exit pressure and inverse slope
  // (fails if kHi is raised into >= 1e-6, where small_friction_flow's dG/dP
  // errs by 3.5% and exit.P misses P_hi by ~0.04 Pa).
  const double P_hi = P_star + 1.0;
  const FannoChannelFlow r_hi =
      fanno_channel_flow(Pt0, Tt0, X, P_hi, false, L, D, 0.0, "fixed", 1e-8);
  const FannoDuctResult fwd =
      fanno_duct(Pt0, Tt0, r_hi.G, X, L, D, 0.0, "fixed", 1e-8);
  EXPECT_FALSE(fwd.choked);
  EXPECT_NEAR(fwd.exit.P, P_hi, 1e-3);
  const double hG = 1e-11 * r_hi.G;
  const double dP_dG_fwd =
      (fanno_duct(Pt0, Tt0, r_hi.G + hG, X, L, D, 0.0, "fixed", 1e-8).exit.P -
       fanno_duct(Pt0, Tt0, r_hi.G - hG, X, L, D, 0.0, "fixed", 1e-8).exit.P) /
      (2.0 * hG);
  EXPECT_NEAR(r_hi.dG_dP_target * dP_dG_fwd, 1.0, 2e-3);

  // Continuity in P_target across the blend band at fixed fm = 1e-7 ("fixed")
  // and fm = 2e-6 ("haaland"): trapezoid residue stays near the smooth floor.
  for (const auto& [model, fm] : std::vector<std::pair<std::string, double>>{
           {"fixed", 1e-7}, {"haaland", 2e-6}}) {
    double prev_P = 0.0;
    FannoChannelFlow prev_r;
    double max_res = 0.0;
    for (int k = 0; k < 200; ++k) {
      const double drive = 1.01 * std::pow(50.0 / 1.01, static_cast<double>(k) / 199.0);
      const double P = Pt0 - drive;
      const FannoChannelFlow r =
          fanno_channel_flow(Pt0, Tt0, X, P, false, L, D, 0.0, model, fm);
      if (k > 0) {
        const double trap = 0.5 * (r.dG_dP_target + prev_r.dG_dP_target) * (P - prev_P);
        const double res = std::abs((r.G - prev_r.G) - trap) / std::abs(r.G - prev_r.G);
        max_res = std::max(max_res, res);
      }
      prev_P = P;
      prev_r = r;
    }
    EXPECT_LT(max_res, 1e-4) << "model=" << model;
  }
}

TEST(FannoTinyFriction1385, SubFloorFricWindowBoundAndContinuous) {
  // Pins [kFannoLowMachFricLo = 1e-5, kFannoLowMachFricHi = 1e-4] inside its
  // valid plateau [1e-5, 1e-3]:
  //   1. Below kLo (fm = 1e-6 -> chi_F ~ 3.6e-6): pure odd cubic matching f = 0.
  //   2. Inside (kLo, kHi) (fm = 1e-5 -> chi_F ~ 3.6e-5): strictly between odd
  //      cubic and viscous low-Mach closure.
  //   3. Above kHi (short real duct L/D = 0.01, fm = 1.0, Pt0 = 1e5 Pa ->
  //      chi_F ~ 6.7e-4): recovers Hagen-Poiseuille as drive -> 0.
  //   4. Smooth sweep across [kLo, kHi] has no jump > 5% of at.G (fails if
  //      replaced by a hard switch, which jumps ~18% of at.G).
  const std::vector<double> X = air_X();
  constexpr double Pt0 = 2.0e5;
  constexpr double Tt0 = 400.0;
  constexpr double L = 0.5;
  constexpr double D = 0.01;
  const double P_sub = Pt0 - 0.3;

  const FannoChannelFlow r0 =
      fanno_channel_flow(Pt0, Tt0, X, P_sub, false, L, D, 0.0, "haaland", 0.0);
  const FannoChannelFlow r_lo =
      fanno_channel_flow(Pt0, Tt0, X, P_sub, false, L, D, 0.0, "haaland", 1e-6);
  const FannoChannelFlow r_mid =
      fanno_channel_flow(Pt0, Tt0, X, P_sub, false, L, D, 0.0, "haaland", 1e-5);
  const FannoChannelFlow r_hi =
      fanno_channel_flow(Pt0, Tt0, X, P_sub, false, L, D, 0.0, "haaland", 1e-4);

  EXPECT_NEAR(r_lo.G / r0.G, 1.0, 1e-5);
  EXPECT_GT(r_mid.G, r0.G + 0.05 * (r_hi.G - r0.G));
  EXPECT_LT(r_mid.G, r_hi.G - 0.05 * (r_hi.G - r0.G));

  // Continuity sweep across chi_F in [3.6e-6, 3.6e-4]: 5% steps in fm.
  const FannoChannelFlow at =
      fanno_channel_flow(Pt0, Tt0, X, Pt0 - kFannoFlowDriveFloor, false, L, D, 0.0, "haaland", 0.0);
  double prev_G = r_lo.G;
  for (int k = 1; k <= 95; ++k) {
    const double fm_k = 1e-6 * std::pow(1.05, k);
    const double G_k =
        fanno_channel_flow(Pt0, Tt0, X, P_sub, false, L, D, 0.0, "haaland", fm_k, -1.0, {}, false)
            .G;
    EXPECT_LT(std::abs(G_k - prev_G), 0.05 * at.G) << "jump at fm=" << fm_k;
    prev_G = G_k;
  }

  // Short real duct (L/D = 0.01, fm = 1.0, Pt0 = 1e5 Pa, chi_F ~ 6.7e-4 > kHi):
  // still recovers Hagen-Poiseuille at creeping drive (fails if kHi > 6.7e-4).
  constexpr double P_hp = 1.0e5;
  constexpr double T_hp = 300.0;
  constexpr double D_hp = 0.01;
  constexpr double L_hp = 1.0e-4;
  const double dp_req = 1.0e-10;
  const double Pb_hp = P_hp - dp_req;
  const double dp_actual = P_hp - Pb_hp;
  const double rho = density(T_hp, P_hp, X);
  const double mu = viscosity(T_hp, P_hp, X);
  const double g_hp = dp_actual * rho * D_hp * D_hp / (32.0 * mu * L_hp);
  const FannoChannelFlow r_hp =
      fanno_channel_flow(P_hp, T_hp, X, Pb_hp, false, L_hp, D_hp, 0.0, "haaland", 1.0);
  EXPECT_NEAR(r_hp.G / g_hp, 1.0, 2e-3);
}
