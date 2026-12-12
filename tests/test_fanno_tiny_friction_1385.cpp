// Regression tests for #1385:
//   1. Tiny positive f_multiplier in adiabatic fanno_channel_flow (both fixed
//      and viscous models, both static and total exits, with and without
//      derivatives) evaluates continuously in G and every partial without
//      throwing fanno_length_between: need 0 < M1 <= M2 <= 1.
//   2. Below the 1 Pa drive floor, the shared apply_sub_floor_blend gates
//      viscous models on f_multiplier alone across [kFannoLowMachFmultLo = 1e-7,
//      kFannoLowMachFmultHi = 1e-6], so f_multiplier -> 0+ agrees with
//      f_multiplier == 0 on the 1 Pa odd cubic (in both fanno_channel_flow and
//      fanno_rayleigh_channel_flow) while physical short ducts and ordinary
//      tuners (f_multiplier >= 1e-6) stay on main's #1216 closure bit-for-bit.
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
  X[species_index_from_name("N2")] = 0.7808;
  X[species_index_from_name("O2")] = 0.2095;
  X[species_index_from_name("AR")] = 0.0093;
  X[species_index_from_name("CO2")] = 0.0004;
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
      for (const char* model : {"fixed", "haaland", "serghides", "colebrook", "petukhov"}) {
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

  for (const char* model : {"haaland", "serghides", "colebrook", "petukhov"}) {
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
      {"blend_fixed_choked_1.5e-12", 2e5, 400.0, 1.0e5, false, 0.5, 0.01, "fixed", 1.5e-12, 1e-5},
      {"blend_haaland_2Pa_2e-6", 2e5, 400.0, 2.0, false, 0.5, 0.01, "haaland", 2e-6, 5e-5},
      {"blend_haaland_300Pa_2.5e-8", 2e5, 400.0, 300.0, false, 0.5, 0.01, "haaland", 2.5e-8, 1e-5},
      {"blend_haaland_total_6e-11", 2e5, 400.0, 300.0, true, 0.5, 0.01, "haaland", 6e-11, 1e-5},
      // Strictly inside [kFannoLowMachFmultLo, kFannoLowMachFmultHi] sub-floor band
      {"sub_fmult_mid_0.3Pa", 2e5, 400.0, 0.3, false, 0.5, 0.01, "haaland", 5e-7, 5e-5},
      {"sub_fmult_mid_0.5Pa", 2e5, 400.0, 0.5, false, 0.5, 0.01, "haaland", 5e-7, 5e-5},
      {"sub_fmult_below_0.3Pa", 2e5, 400.0, 0.3, false, 0.5, 0.01, "haaland", 1e-8, 2e-5},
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
      // Inside [kFannoSmallFricLo, kFannoSmallFricHi] on static exits, the blend
      // weight's P_target dependence contributes dw_ddelta * pr.dP * (r_fa.G -
      // r_sf.G) ~ 1e-20 .. 2e-16 kg/(m^2 s Pa) even when both branches are
      // choked. Bound in the derivative's own units (G / Pt0) rather than == 0.
      EXPECT_NEAR(r.dG_dP_target, 0.0, 1e-12 * r.G / c.Pt0) << c.name;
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

  const double P_star = fanno_state_at_mach(G_star, Tt0, 1.0, X).P;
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
  const FannoDuctResult fwd = fanno_duct(Pt0, Tt0, r_hi.G, X, L, D, 0.0, "fixed", 1e-8);
  EXPECT_FALSE(fwd.choked);
  EXPECT_NEAR(fwd.exit.P, P_hi, 1e-3);
  const double hG = 3e-12 * r_hi.G;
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
      const FannoChannelFlow r = fanno_channel_flow(Pt0, Tt0, X, P, false, L, D, 0.0, model, fm);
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

TEST(FannoTinyFriction1385, SubFloorFmultWindowBoundAndContinuous) {
  // Pins [kFannoLowMachFmultLo = 1e-7, kFannoLowMachFmultHi = 1e-6] inside its
  // valid plateau [1e-8, 1e-3]:
  //   1. Lower plateau edge (fails if window moves below 1e-8, e.g. [1e-9,
  //      1e-8]): fm = 1e-8 at 0.3 Pa and 0 Pa matches f = 0 on the odd cubic.
  //   2. Upper plateau edge (fails if window moves above 1e-3, e.g. [1e-3,
  //      1e-2]): fm = 1e-3 tuner stays bit-identical to main (2badef32).
  //   3. Inside [1e-7, 1e-6] (fm = 5e-7): strictly between odd cubic and
  //      low-Mach closure; 5%-step sweep across [1e-7, 1e-6] has no jump.
  const std::vector<double> X = air_X();
  constexpr double Pt0 = 2.0e5;
  constexpr double Tt0 = 400.0;
  constexpr double L = 0.5;
  constexpr double D = 0.01;
  const double P_sub = Pt0 - 0.3;

  const FannoChannelFlow r0 =
      fanno_channel_flow(Pt0, Tt0, X, P_sub, false, L, D, 0.0, "haaland", 0.0);
  const FannoChannelFlow r_lo =
      fanno_channel_flow(Pt0, Tt0, X, P_sub, false, L, D, 0.0, "haaland", 1e-8);
  const FannoChannelFlow r_mid =
      fanno_channel_flow(Pt0, Tt0, X, P_sub, false, L, D, 0.0, "haaland", 5e-7);
  const FannoChannelFlow r_hi =
      fanno_channel_flow(Pt0, Tt0, X, P_sub, false, L, D, 0.0, "haaland", 1e-6);

  EXPECT_NEAR(r_lo.G / r0.G, 1.0, 1e-6);
  EXPECT_GT(r_mid.G, r0.G + 0.05 * (r_hi.G - r0.G));
  EXPECT_LT(r_mid.G, r_hi.G - 0.05 * (r_hi.G - r0.G));

  // Continuity sweep across [1e-7, 1e-6]: 5% steps in f_multiplier.
  const FannoChannelFlow at =
      fanno_channel_flow(Pt0, Tt0, X, Pt0 - kFannoFlowDriveFloor, false, L, D, 0.0, "haaland", 0.0);
  double prev_G =
      fanno_channel_flow(Pt0, Tt0, X, P_sub, false, L, D, 0.0, "haaland", 1e-7, -1.0, {}, false).G;
  for (int k = 1; k <= 50; ++k) {
    const double fm_k = 1e-7 * std::pow(1.05, k);
    const double G_k =
        fanno_channel_flow(Pt0, Tt0, X, P_sub, false, L, D, 0.0, "haaland", fm_k, -1.0, {}, false)
            .G;
    EXPECT_LT(std::abs(G_k - prev_G), 0.05 * at.G) << "jump at fm=" << fm_k;
    prev_G = G_k;
  }

  // Upper plateau edge: fm = 1e-3 tuner matches main (2badef32) bit-for-bit on
  // the same platform (1e-7 rel tol accommodates <= 6.6e-9 cross-platform
  // libm/FMA differences at the 1 Pa floor across macOS/Linux/Windows CI).
  struct TunerPin {
    const char* model;
    double G;
    double dG_dP;
  };
  const TunerPin tuner_pins[] = {
      {"haaland", 1.0186317780534335, -1.7038567098724076},
      {"colebrook", 1.018631799054186, -1.7038567819692318},
      {"serghides", 1.0186317990393436, -1.7038567818191788},
      {"petukhov", 1.0186317668088642, -1.7038566650727036},
  };
  for (const TunerPin& pin : tuner_pins) {
    const FannoChannelFlow rt =
        fanno_channel_flow(Pt0, Tt0, X, P_sub, false, L, D, 0.0, pin.model, 1e-3);
    EXPECT_NEAR(rt.G, pin.G, 1.0e-7 * pin.G) << pin.model;
    EXPECT_NEAR(rt.dG_dP_target, pin.dG_dP, 1.0e-7 * std::abs(pin.dG_dP)) << pin.model;
  }
}

TEST(FannoTinyFriction1385, ShortDuctsAndTunersMatchMain) {
  // Pins PR #1386 round-1 review reproducers against main (2badef32). Under
  // the old chi_F gate these dropped by -87.5% and -63%.
  const std::vector<double> X = air_X();

  // Reproducer 1: colebrook short duct (L/D = 1e-4, fm = 1, drive = 0.01 Pa).
  // apply_sub_floor_blend takes w_f = 1.0 bit-identically; the 1.1e-11 relative
  // difference from main's 0.15239849353147353 on macOS is solely from
  // raw_flow(1 Pa) entering [kFannoSmallFricLo, kFannoSmallFricHi] (delta_est =
  // 1.9e-11). 1e-7 rel tol accommodates cross-platform libm differences.
  const FannoChannelFlow r_cb =
      fanno_channel_flow(1.0e5, 300.0, X, 1.0e5 - 0.01, false, 1.0e-4, 1.0, 0.0, "colebrook", 1.0);
  EXPECT_NEAR(r_cb.G, 0.15239849353147353, 1.0e-7 * 0.15239849353147353);
  EXPECT_NEAR(r_cb.dG_dP_target, -7.619922089529433, 1.0e-7 * 7.619922089529433);

  // Reproducer 2: haaland tuned short duct (L/D = 1e-2, fm = 0.1, drive =
  // 0.05 Pa). Bit-identical to main (2badef32) on the same platform; 1e-7 rel
  // tol allows <= 6.6e-9 cross-platform libm/FMA rounding across CI runners.
  const FannoChannelFlow r_hl =
      fanno_channel_flow(1.0e5, 350.0, X, 1.0e5 - 0.05, false, 1.0e-3, 0.1, 0.0, "haaland", 0.1);
  EXPECT_NEAR(r_hl.G, 0.31548837013185654, 1.0e-7 * 0.31548837013185654);
  EXPECT_NEAR(r_hl.dG_dP_target, -3.1549435568244246, 1.0e-7 * 3.1549435568244246);
  EXPECT_NEAR(r_hl.dG_dPt0, 3.1549451343034387, 1.0e-7 * 3.1549451343034387);
  EXPECT_NEAR(r_hl.dG_dTt0, -0.00045072012287490594, 1.0e-7 * 0.00045072012287490594);

  // Short real duct (L/D = 0.01, fm = 1.0, Pt0 = 1e5 Pa): recovers
  // Hagen-Poiseuille at creeping drive.
  constexpr double P_hp = 1.0e5;
  constexpr double T_hp = 300.0;
  constexpr double D_hp = 0.01;
  constexpr double L_hp = 1.0e-4;
  const double Pb_hp = P_hp - 1.0e-10;
  const double dp_actual = P_hp - Pb_hp;
  const double rho = density(T_hp, P_hp, X);
  const double mu = viscosity(T_hp, P_hp, X);
  const double g_hp = dp_actual * rho * D_hp * D_hp / (32.0 * mu * L_hp);
  const FannoChannelFlow r_hp =
      fanno_channel_flow(P_hp, T_hp, X, Pb_hp, false, L_hp, D_hp, 0.0, "haaland", 1.0);
  EXPECT_NEAR(r_hp.G / g_hp, 1.0, 2e-3);
}

TEST(FannoTinyFriction1385, RayleighSubFloorMatchesZeroAtTinyFmultAndMainOnShortDuct) {
  // apply_sub_floor_blend is shared with fanno_rayleigh_channel_flow:
  //   1. At fm = 1e-8 (below kFannoLowMachFmultLo = 1e-7), Rayleigh at 0.05 Pa
  //      matches f_multiplier = 0 on the 1 Pa odd cubic (static and heated
  //      total exit).
  //   2. Inside [kFannoLowMachFmultLo, kFannoLowMachFmultHi] (fm = 5e-7),
  //      Rayleigh analytic partials match central differences.
  //   3. On a short Rayleigh duct (L = 1e-5, D = 0.01, fm = 1.0, drive = 0.05
  //      Pa) and on a tuner (fm = 1e-3), Rayleigh is bit-identical to main
  //      (b0c81d15).
  const std::vector<double> X = air_X();
  const std::vector<double> Y = mole_to_mass(X);
  const std::vector<double> v_swap = dir_o2_n2();
  constexpr double Pt0 = 2.0e5;
  constexpr double Tt0 = 400.0;
  constexpr double drive = 0.05;
  const double P = Pt0 - drive;

  for (const std::pair<double, bool>& cfg :
       std::vector<std::pair<double, bool>>{{400.0, false}, {500.0, true}}) {
    const double Tt_exit = cfg.first;
    const bool exit_total = cfg.second;
    const FannoChannelFlow r0 = fanno_rayleigh_channel_flow(
        Pt0, Tt0, Tt_exit, X, P, exit_total, 0.5, 0.01, 0.0, "haaland", 0.0, -1.0, {v_swap}, true);
    const FannoChannelFlow rf = fanno_rayleigh_channel_flow(
        Pt0, Tt0, Tt_exit, X, P, exit_total, 0.5, 0.01, 0.0, "haaland", 1e-8, -1.0, {v_swap}, true);
    EXPECT_NEAR(rf.G / r0.G, 1.0, 1e-6) << "Tt_exit=" << Tt_exit << " tot=" << exit_total;
    EXPECT_NEAR(rf.dG_dP_target / r0.dG_dP_target, 1.0, 1e-6);
    EXPECT_NEAR(rf.dG_dPt0 / r0.dG_dPt0, 1.0, 1e-6);
    EXPECT_NEAR(rf.dG_dTt0 / r0.dG_dTt0, 1.0, 1e-5);
    EXPECT_NEAR(rf.dG_dTt_exit / r0.dG_dTt_exit, 1.0, 1e-5);
    EXPECT_NEAR(rf.dG_ddir[0] / r0.dG_ddir[0], 1.0, 1e-5);

    // In-window central-FD check at fm = 5e-7.
    const FannoChannelFlow rm = fanno_rayleigh_channel_flow(
        Pt0, Tt0, Tt_exit, X, P, exit_total, 0.5, 0.01, 0.0, "haaland", 5e-7, -1.0, {v_swap}, true);
    auto eval_G = [&](double p0, double t0, double te, const std::vector<double>& xk, double pb) {
      return fanno_rayleigh_channel_flow(p0, t0, te, xk, pb, exit_total, 0.5, 0.01, 0.0, "haaland",
                                         5e-7, -1.0, {}, false)
          .G;
    };
    const double hP = 1e-4 * drive;
    const double hT = 1e-3 * Tt0;
    const double hY = 1e-3;
    const double fd_P =
        (eval_G(Pt0, Tt0, Tt_exit, X, P + hP) - eval_G(Pt0, Tt0, Tt_exit, X, P - hP)) / (2.0 * hP);
    const double fd_Pt =
        (eval_G(Pt0 + hP, Tt0, Tt_exit, X, P) - eval_G(Pt0 - hP, Tt0, Tt_exit, X, P)) / (2.0 * hP);
    const double fd_Tt0 =
        (eval_G(Pt0, Tt0 + hT, Tt_exit, X, P) - eval_G(Pt0, Tt0 - hT, Tt_exit, X, P)) / (2.0 * hT);
    const double fd_Tte =
        (eval_G(Pt0, Tt0, Tt_exit + hT, X, P) - eval_G(Pt0, Tt0, Tt_exit - hT, X, P)) / (2.0 * hT);
    const double fd_Y = (eval_G(Pt0, Tt0, Tt_exit, shift_X(Y, v_swap, hY), P) -
                         eval_G(Pt0, Tt0, Tt_exit, shift_X(Y, v_swap, -hY), P)) /
                        (2.0 * hY);
    EXPECT_NEAR(rm.dG_dP_target / fd_P, 1.0, 5e-5);
    EXPECT_NEAR(rm.dG_dPt0 / fd_Pt, 1.0, 5e-5);
    EXPECT_NEAR(rm.dG_dTt0 / fd_Tt0, 1.0, 5e-5);
    EXPECT_NEAR(rm.dG_dTt_exit / fd_Tte, 1.0, 5e-5);
    EXPECT_NEAR(rm.dG_ddir[0] / fd_Y, 1.0, 5e-5);
  }

  // Short Rayleigh ducts (L = 1e-5, D = 0.01, fm = 1.0, drive = 0.05 Pa):
  // bit-identical to main (b0c81d15) on the same platform (1e-7 rel tol for
  // <= 6.6e-9 cross-platform libm/FMA differences at the 1 Pa floor). Under the
  // old chi_F gate these dropped by -6.1%.
  const FannoChannelFlow r_short_400 = fanno_rayleigh_channel_flow(
      Pt0, Tt0, 400.0, X, P, false, 1.0e-5, 0.01, 0.0, "haaland", 1.0);
  EXPECT_NEAR(r_short_400.G, 0.41728725038958187, 1.0e-7 * 0.41728725038958187);
  EXPECT_NEAR(r_short_400.dG_dP_target, -4.1736092385143015, 1.0e-7 * 4.1736092385143015);
  EXPECT_NEAR(r_short_400.dG_dPt0, 4.173610281919011, 1.0e-7 * 4.173610281919011);
  EXPECT_NEAR(r_short_400.dG_dTt0, 0.0005213584822724647, 1.0e-7 * 0.0005213584822724647);
  EXPECT_NEAR(r_short_400.dG_dTt_exit, -0.0010431925199244439, 1.0e-7 * 0.0010431925199244439);

  const FannoChannelFlow r_short_500 = fanno_rayleigh_channel_flow(
      Pt0, Tt0, 500.0, X, P, true, 1.0e-5, 0.01, 0.0, "haaland", 1.0);
  EXPECT_NEAR(r_short_500.G, 0.8343551264147929, 1.0e-7 * 0.8343551264147929);
  EXPECT_NEAR(r_short_500.dG_dP_target, -8.347137644792305, 1.0e-7 * 8.347137644792305);
  EXPECT_NEAR(r_short_500.dG_dPt0, 8.347139731613575, 1.0e-7 * 8.347139731613575);
  EXPECT_NEAR(r_short_500.dG_dTt0, 0.004169238708288766, 1.0e-7 * 0.004169238708288766);
  EXPECT_NEAR(r_short_500.dG_dTt_exit, -0.004170618081534295, 1.0e-7 * 0.004170618081534295);

  // Tuned Rayleigh duct (fm = 1e-3): bit-identical to main (b0c81d15).
  const FannoChannelFlow r_tuner_400 =
      fanno_rayleigh_channel_flow(Pt0, Tt0, 400.0, X, P, false, 0.5, 0.01, 0.0, "haaland", 1e-3);
  EXPECT_NEAR(r_tuner_400.G, 0.41368122897133325, 1.0e-7 * 0.41368122897133325);
  EXPECT_NEAR(r_tuner_400.dG_dP_target, -4.17344592202545, 1.0e-7 * 4.17344592202545);
}
