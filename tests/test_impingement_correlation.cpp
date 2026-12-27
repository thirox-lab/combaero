#include <gtest/gtest.h>

#include <cmath>

#include "heat_transfer.h"
#include "impingement_correlation.h"
#include "math_constants.h"

using combaero::cooling::crossflow_to_jet_ratio_at_row;
using combaero::cooling::crossflow_to_jet_ratio_at_x;
using combaero::cooling::florschuetz_1981_inline;
using combaero::cooling::florschuetz_1981_staggered;
using combaero::cooling::FLORSCHUETZ_1981_DEFAULT_CD;
using combaero::cooling::goldstein_1986_single_jet;
using combaero::cooling::ImpingementThermalBC;
using combaero::cooling::jet_array_impingement_nu;
using combaero::cooling::JetArrayCorrelationSet;
using combaero::cooling::single_jet_impingement;
using combaero::cooling::single_jet_impingement_nu;
using combaero::cooling::validate_jet_array_set;
using combaero::cooling::validate_single_jet_set;

// -----------------------------------------------------------------
// Single jet (Goldstein, Behbahani and Heppelmann, 1986)
// -----------------------------------------------------------------

// The numbers below are the closed-form check point recorded in the
// CONFIRMED extraction at validation/cooling/extractions/han_impingement.md,
// item 4. They come from the document, not from this implementation, so
// this test can fail.
TEST(SingleJetImpingementTest, ReproducesTheConfirmedCheckPoint) {
  const auto set = goldstein_1986_single_jet();

  // Han's book states these as rounded integers (60, 56); the tolerance
  // matches that rounding precision, not the implementation.
  const double Nu_const_q = single_jet_impingement_nu(
      set, ImpingementThermalBC::ConstantHeatFlux, 25000.0, 7.75, 5.0);
  EXPECT_NEAR(Nu_const_q, 60.0, 0.5);

  const double Nu_const_Tw = single_jet_impingement_nu(
      set, ImpingementThermalBC::ConstantWallTemperature, 25000.0, 7.75, 5.0);
  EXPECT_NEAR(Nu_const_Tw, 56.0, 0.5);
}

// Falsification: swapping which exponent (0.76 vs n) applies to Re vs R/D
// misses the check point by two orders of magnitude -- this was a real bug
// caught while writing this test, not a hypothetical one. Pin the direction
// explicitly so a regression is loud rather than silently wrong.
TEST(SingleJetImpingementTest, ReExponentIsFixedNotTheBoundaryConditionOne) {
  auto set = goldstein_1986_single_jet();
  const double Re_exponent = set.Re_exponent;
  const double n = set.n_const_heat_flux;
  ASSERT_NE(Re_exponent, n);

  set.Re_exponent = n;  // deliberately wrong
  set.n_const_heat_flux = Re_exponent;
  const double wrong = single_jet_impingement_nu(
      set, ImpingementThermalBC::ConstantHeatFlux, 25000.0, 7.75, 5.0);
  EXPECT_GT(std::abs(wrong - 60.0), 100.0);
}

// Eq. 4.1's optimum is structural, not a separately fitted fact: A itself IS
// the numerator's value at L/D=7.75, for any R/D or Re.
TEST(SingleJetImpingementTest, OptimumSpacingIsExactlyWhereTheAbsTermIsZero) {
  const auto set = goldstein_1986_single_jet();
  const double at_optimum = single_jet_impingement_nu(
      set, ImpingementThermalBC::ConstantHeatFlux, 10000.0, 7.75, 3.0);
  const double away_from_optimum = single_jet_impingement_nu(
      set, ImpingementThermalBC::ConstantHeatFlux, 10000.0, 4.0, 3.0);
  EXPECT_GT(at_optimum, away_from_optimum);
}

TEST(SingleJetImpingementTest, ValidateAcceptsThePublishedSet) {
  EXPECT_NO_THROW(validate_single_jet_set(goldstein_1986_single_jet()));
}

TEST(SingleJetImpingementTest, ValidateRejectsNonPositiveA) {
  auto set = goldstein_1986_single_jet();
  set.A = 0.0;
  EXPECT_THROW(validate_single_jet_set(set), std::invalid_argument);
}

TEST(SingleJetImpingementTest, StaysFiniteForReversedFlow) {
  const auto set = goldstein_1986_single_jet();
  const double Nu = single_jet_impingement_nu(
      set, ImpingementThermalBC::ConstantHeatFlux, -25000.0, 7.75, 5.0);
  EXPECT_TRUE(std::isfinite(Nu));
}

// Falsify the analytic derivative against a central finite difference, per
// the model-provenance discipline: never let a hand-derived formula stand
// unconfirmed by an independent check.
TEST(SingleJetImpingementTest, DerivativeMatchesFiniteDifference) {
  const auto set = goldstein_1986_single_jet();
  const double Re = 25000.0, L_D = 6.0, R_D = 4.0;
  const double h = 1.0;

  const auto result =
      single_jet_impingement(set, ImpingementThermalBC::ConstantHeatFlux, Re,
                             L_D, R_D);
  const double plus = single_jet_impingement_nu(
      set, ImpingementThermalBC::ConstantHeatFlux, Re + h, L_D, R_D);
  const double minus = single_jet_impingement_nu(
      set, ImpingementThermalBC::ConstantHeatFlux, Re - h, L_D, R_D);
  const double fd = (plus - minus) / (2.0 * h);

  EXPECT_NEAR(result.dNu_dRe, fd, std::abs(fd) * 1e-4 + 1e-8);
}

// -----------------------------------------------------------------
// Jet array with crossflow (Florschuetz, Truman and Metzger, 1981)
// -----------------------------------------------------------------

TEST(JetArrayCorrelationTest, TableCoefficientsMatchTheConfirmedExtraction) {
  const auto inl = florschuetz_1981_inline();
  EXPECT_DOUBLE_EQ(inl.A_fit.C, 1.18);
  EXPECT_DOUBLE_EQ(inl.A_fit.nx, -0.944);
  EXPECT_DOUBLE_EQ(inl.n_fit.nz, 1.04);

  const auto stg = florschuetz_1981_staggered();
  EXPECT_DOUBLE_EQ(stg.A_fit.C, 1.87);
  EXPECT_DOUBLE_EQ(stg.B_fit.nz, 0.059);
}

// Table 1's own worked geometry: (xn/d, yn/d, z/d) = (5, 4, 1), a real tested
// configuration from the primary paper. This pins the four power-law fits
// evaluating to a finite, positive Nu at a real operating point rather than
// merely "compiles".
TEST(JetArrayCorrelationTest, EvaluatesAtARealTestedGeometry) {
  const auto set = florschuetz_1981_inline();
  const auto result =
      jet_array_impingement_nu(set, 10000.0, 0.3, 0.7, 5.0, 4.0, 1.0);
  EXPECT_GT(result.Nu, 0.0);
  EXPECT_TRUE(std::isfinite(result.Nu));
  EXPECT_FALSE(result.extrapolated);
}

// Increasing crossflow at fixed Re_j and geometry must decrease Nu -- this is
// the whole physical point of the bracket term, stated throughout the source
// (jets degrade as spent air from upstream rows accumulates).
TEST(JetArrayCorrelationTest, MoreCrossflowDegradesNu) {
  const auto set = florschuetz_1981_inline();
  const auto low_crossflow =
      jet_array_impingement_nu(set, 10000.0, 0.1, 0.7, 5.0, 8.0, 1.0);
  const auto high_crossflow =
      jet_array_impingement_nu(set, 10000.0, 0.6, 0.7, 5.0, 8.0, 1.0);
  EXPECT_LT(high_crossflow.Nu, low_crossflow.Nu);
}

TEST(JetArrayCorrelationTest, FlagsExtrapolationOutsideValidity) {
  const auto set = florschuetz_1981_inline();
  const auto inside =
      jet_array_impingement_nu(set, 10000.0, 0.3, 0.7, 10.0, 6.0, 2.0);
  EXPECT_FALSE(inside.extrapolated);

  const auto outside_re =
      jet_array_impingement_nu(set, 1000.0, 0.3, 0.7, 10.0, 6.0, 2.0);
  EXPECT_TRUE(outside_re.extrapolated);
}

// Staggered's xn/d bound is genuinely tighter than inline's (5-10 vs 5-15) --
// this is a stated fact from the primary paper, not a smoothed-over detail.
TEST(JetArrayCorrelationTest, StaggeredHasATighterXnDBoundThanInline) {
  const auto inl = florschuetz_1981_inline();
  const auto stg = florschuetz_1981_staggered();
  EXPECT_DOUBLE_EQ(inl.valid_xn_d.hi, 15.0);
  EXPECT_DOUBLE_EQ(stg.valid_xn_d.hi, 10.0);
}

TEST(JetArrayCorrelationTest, ValidateAcceptsBothPublishedSets) {
  EXPECT_NO_THROW(validate_jet_array_set(florschuetz_1981_inline()));
  EXPECT_NO_THROW(validate_jet_array_set(florschuetz_1981_staggered()));
}

TEST(JetArrayCorrelationTest, ValidateRejectsNonFiniteFit) {
  auto set = florschuetz_1981_inline();
  set.m_fit.nx = std::nan("");
  EXPECT_THROW(validate_jet_array_set(set), std::invalid_argument);
}

TEST(JetArrayCorrelationTest, DerivativeMatchesFiniteDifference) {
  const auto set = florschuetz_1981_inline();
  const double Re_j = 10000.0, Gc_Gj = 0.3, Pr = 0.7;
  const double xn_d = 10.0, yn_d = 6.0, z_d = 2.0;
  const double h = 1.0;

  const auto result =
      jet_array_impingement_nu(set, Re_j, Gc_Gj, Pr, xn_d, yn_d, z_d);
  const double plus =
      jet_array_impingement_nu(set, Re_j + h, Gc_Gj, Pr, xn_d, yn_d, z_d).Nu;
  const double minus =
      jet_array_impingement_nu(set, Re_j - h, Gc_Gj, Pr, xn_d, yn_d, z_d).Nu;
  const double fd = (plus - minus) / (2.0 * h);

  EXPECT_NEAR(result.dNu_dRe_j, fd, std::abs(fd) * 1e-4 + 1e-8);
}

TEST(JetArrayCorrelationTest, StaysFiniteForReversedFlowAndOutOfRangeGcGj) {
  const auto set = florschuetz_1981_inline();
  const auto reversed =
      jet_array_impingement_nu(set, -10000.0, 0.3, 0.7, 10.0, 6.0, 2.0);
  EXPECT_TRUE(std::isfinite(reversed.Nu));

  const auto negative_crossflow =
      jet_array_impingement_nu(set, 10000.0, -0.3, 0.7, 10.0, 6.0, 2.0);
  EXPECT_TRUE(std::isfinite(negative_crossflow.Nu));
}

// -----------------------------------------------------------------
// Crossflow-to-jet ratio (Florschuetz Eq. 8)
// -----------------------------------------------------------------

// Nu1's own definition (Florschuetz nomenclature, item 21): Gc/Gj = 0 at the
// FIRST spanwise row, for any geometry or discharge coefficient.
TEST(CrossflowRatioTest, IsExactlyZeroAtTheFirstRow) {
  EXPECT_DOUBLE_EQ(crossflow_to_jet_ratio_at_row(8.0, 2.0, 0.79, 1), 0.0);
  EXPECT_DOUBLE_EQ(crossflow_to_jet_ratio_at_row(4.0, 1.0, 0.65, 1), 0.0);
}

// The paper states the crossflow ratio increases monotonically upstream to
// downstream for the tested geometries -- verify row 10 exceeds row 1 (which
// is exactly zero) for a representative array.
TEST(CrossflowRatioTest, IncreasesFromUpstreamToDownstreamRow) {
  const double row1 =
      crossflow_to_jet_ratio_at_row(8.0, 2.0, FLORSCHUETZ_1981_DEFAULT_CD, 1);
  const double row10 = crossflow_to_jet_ratio_at_row(
      8.0, 2.0, FLORSCHUETZ_1981_DEFAULT_CD, 10);
  EXPECT_GT(row10, row1);
}

// Stated explicitly by the paper: "the flow distribution is independent of
// the streamwise hole spacing and hole pattern, depending... only on the
// geometric parameter (yn/d)(z/d)". crossflow_to_jet_ratio takes no xn_d
// argument at all -- this test pins that the SAME (yn/d)(z/d) product gives
// the same ratio even though xn/d is not passed, i.e. the physical
// invariant the source states is what the function's signature encodes.
TEST(CrossflowRatioTest, DependsOnlyOnYnDTimesZD) {
  // (yn/d, z/d) = (8, 2) has the same product as (4, 4) and (16, 1).
  const double a = crossflow_to_jet_ratio_at_row(8.0, 2.0, 0.79, 6);
  const double b = crossflow_to_jet_ratio_at_row(4.0, 4.0, 0.79, 6);
  const double c = crossflow_to_jet_ratio_at_row(16.0, 1.0, 0.79, 6);
  EXPECT_NEAR(a, b, 1e-12);
  EXPECT_NEAR(a, c, 1e-12);
}

TEST(CrossflowRatioTest, RowConvenienceMatchesTheContinuousForm) {
  const double from_row =
      crossflow_to_jet_ratio_at_row(8.0, 2.0, 0.79, 4);
  const double from_x = crossflow_to_jet_ratio_at_x(8.0, 2.0, 0.79, 3.5);
  EXPECT_DOUBLE_EQ(from_row, from_x);
}

TEST(CrossflowRatioTest, StaysFiniteForDegenerateGeometry) {
  EXPECT_TRUE(std::isfinite(crossflow_to_jet_ratio_at_row(0.0, 0.0, 0.79, 5)));
  EXPECT_TRUE(std::isfinite(crossflow_to_jet_ratio_at_row(8.0, 2.0, 0.0, 5)));
}

// d(Nu)/d(Gc_Gj) for network-supplied crossflow (#465): analytic against
// central differences across the validity range and down to Gc/Gj = 0, where
// the bracket's exponent n < 1 would be singular without the smoothing.
TEST(JetArrayImpingement, AnalyticGcGjDerivativeMatchesFiniteDifference) {
  for (const auto &set : {florschuetz_1981_inline(), florschuetz_1981_staggered()}) {
    for (double G : {0.0, 1e-4, 0.05, 0.3, 0.6, 0.8}) {
      for (double z_d : {1.0, 3.0}) {
        const auto r = jet_array_impingement_nu(set, 2.0e4, G, 0.7, 8.0, 6.0, z_d);
        const double h = 1e-6;
        const double fd = (jet_array_impingement_nu(set, 2.0e4, G + h, 0.7, 8.0, 6.0, z_d).Nu -
                           jet_array_impingement_nu(set, 2.0e4, G - h, 0.7, 8.0, 6.0, z_d).Nu) /
                          (2.0 * h);
        EXPECT_NEAR(r.dNu_dGc_Gj, fd, std::abs(fd) * 1e-5 + 1e-6) << G << " " << z_d;
        EXPECT_TRUE(std::isfinite(r.dNu_dGc_Gj));
        if (G > 0.01) {
          EXPECT_LT(r.dNu_dGc_Gj, 0.0) << "crossflow degrades Nu";
        }
      }
    }
  }
}

// jet_row_heat_transfer (#465): the network row core. It must blend the jet
// correlation at the row's own Re_j and Gc/Gj with the crossflow's channel
// flow (#1624), and its two flow derivatives must match central differences,
// including the Gc/Gj ~ 1/m_jet term.
TEST(JetRowHeatTransfer, BlendsTheJetsWithTheCrossflowsChannelFlow) {
  combaero::cooling::JetRowGeometry g;
  g.d = 0.00254;
  g.xn_d = 5.0;
  g.yn_d = 4.0;
  g.z_d = 2.0;
  g.n_holes = 12.0;
  const double mu = 1.85e-5, k = 0.026, Pr = 0.71;
  const auto set = florschuetz_1981_inline();
  const auto r = combaero::cooling::jet_row_heat_transfer(set, g, 0.004, 0.012, mu, k, Pr);
  const double Re = 4.0 * 0.004 / (12.0 * M_PI * g.d * mu);
  const double G = (M_PI / 4.0) / (4.0 * 2.0) * 0.012 / 0.004;
  EXPECT_NEAR(r.Re_j, Re, Re * 1e-12);
  EXPECT_NEAR(r.Gc_Gj, G, G * 1e-12);
  const double nu_j = jet_array_impingement_nu(set, Re, G, Pr, 5.0, 4.0, 2.0).Nu;
  // Gc on the section z (n yn d), Dh = 2 z.
  const double Re_c = 0.012 / (12.0 * 4.0 * 2.0 * g.d * g.d) * 2.0 * 2.0 * g.d / mu;
  EXPECT_GT(Re_c, 1e4);
  const double nu_c = combaero::nusselt_gnielinski(Re_c, Pr) / (2.0 * 2.0);
  const double nu = std::pow(std::pow(nu_j, 4.0) + std::pow(nu_c, 4.0), 0.25);
  EXPECT_NEAR(r.Nu, nu, nu * 1e-6);
  EXPECT_NEAR(r.h, r.Nu * k / g.d, r.h * 1e-12);
}

TEST(JetRowHeatTransfer, FlowDerivativesMatchCentralDifferences) {
  combaero::cooling::JetRowGeometry g;
  g.d = 0.00254;
  g.xn_d = 10.0;
  g.yn_d = 8.0;
  g.z_d = 1.0;
  g.n_holes = 20.0;
  const double mu = 1.85e-5, k = 0.026, Pr = 0.71;
  for (const auto &set : {florschuetz_1981_inline(), florschuetz_1981_staggered()}) {
    for (double mc : {0.0, 0.002, 0.02}) {
      const double mj = 0.005, e = 1e-8;
      const auto r = combaero::cooling::jet_row_heat_transfer(set, g, mj, mc, mu, k, Pr);
      auto h = [&](double a, double b) {
        return combaero::cooling::jet_row_heat_transfer(set, g, a, b, mu, k, Pr).h;
      };
      const double fd_j = (h(mj + e, mc) - h(mj - e, mc)) / (2 * e);
      const double fd_c = (h(mj, mc + e) - h(mj, mc - e)) / (2 * e);
      EXPECT_NEAR(r.dh_dm_jet, fd_j, std::abs(fd_j) * 1e-5 + 1e-6) << mc;
      EXPECT_NEAR(r.dh_dm_crossflow, fd_c, std::abs(fd_c) * 1e-5 + 1e-6) << mc;
    }
  }
}

// #1631: h by the properties at fixed flows, for blowing, starved and reversed
// rows; the caller chains them to the supply's temperature and composition.
TEST(JetRowHeatTransfer, PropertySlopesMatchDifferences) {
  combaero::cooling::JetRowGeometry g;
  g.d = 0.00254;
  g.xn_d = 5.0;
  g.yn_d = 4.0;
  g.z_d = 2.0;
  g.n_holes = 12.0;
  const auto set = florschuetz_1981_inline();
  const double mu = 1.85e-5, k = 0.026, Pr = 0.71;
  auto h = [&](double mj, double mc, double a, double b, double c) {
    return combaero::cooling::jet_row_heat_transfer(set, g, mj, mc, a, b, c).h;
  };
  for (double mj : {4e-3, 1e-5, 0.0, -3e-3}) {
    for (double mc : {0.0, 1e-4, 8e-3, -8e-3}) {
      const auto r = combaero::cooling::jet_row_heat_transfer(set, g, mj, mc, mu, k, Pr);
      const double e = 1e-5;
      const double by_mu =
          (h(mj, mc, mu * (1 + e), k, Pr) - h(mj, mc, mu * (1 - e), k, Pr)) / (2 * e);
      const double by_k =
          (h(mj, mc, mu, k * (1 + e), Pr) - h(mj, mc, mu, k * (1 - e), Pr)) / (2 * e);
      const double by_Pr =
          (h(mj, mc, mu, k, Pr * (1 + e)) - h(mj, mc, mu, k, Pr * (1 - e))) / (2 * e);
      EXPECT_NEAR(r.dh_dmu * mu, by_mu, 1e-7 * r.h) << mj << " " << mc;
      EXPECT_NEAR(r.dh_dk * k, by_k, 1e-7 * r.h) << mj << " " << mc;
      EXPECT_NEAR(r.dh_dPr * Pr, by_Pr, 1e-7 * r.h) << mj << " " << mc;
    }
  }
}

TEST(JetRowHeatTransfer, NoJetFlowMeansNoCrossflowRatio) {
  combaero::cooling::JetRowGeometry g;
  g.d = 0.00254;
  g.xn_d = 5.0;
  g.yn_d = 4.0;
  g.z_d = 2.0;
  g.n_holes = 12.0;
  const auto r = combaero::cooling::jet_row_heat_transfer(florschuetz_1981_inline(), g, 0.0,
                                                          0.01, 1.85e-5, 0.026, 0.71);
  EXPECT_EQ(r.Gc_Gj, 0.0);
  EXPECT_GT(r.h, 0.0);
  EXPECT_EQ(r.dh_dm_jet, 0.0);
  EXPECT_GT(r.dh_dm_crossflow, 0.0);
  g.n_holes = 0.0;
  EXPECT_THROW(combaero::cooling::jet_row_heat_transfer(florschuetz_1981_inline(), g, 0.01,
                                                        0.0, 1.85e-5, 0.026, 0.71),
               std::invalid_argument);
}

TEST(JetRowHeatTransfer, IsPositiveAndContinuousThroughDeadAndReversedJets) {
  // Before #1624: -26,105 W/(m^2 K) at 1.01e-12 kg/s and +2.2 at 0.99e-12.
  combaero::cooling::JetRowGeometry g;
  g.d = 0.00254;
  g.xn_d = 5.0;
  g.yn_d = 4.0;
  g.z_d = 3.0;
  g.n_holes = 18.0;
  const auto set = florschuetz_1981_inline();
  for (double mc : {-0.02, 0.0, 1e-3, 0.02}) {
    auto h = [&](double mj) {
      return combaero::cooling::jet_row_heat_transfer(set, g, mj, mc, 1.85e-5, 0.026, 0.71).h;
    };
    const double dead = h(0.0);
    EXPECT_GT(dead, 0.0);
    // Drawing gas out of the channel is no impingement.
    EXPECT_EQ(h(-1e-3), dead);
    for (double mj : {5e-324, 1e-300, 0.99e-12, 1.01e-12, 1e-9}) {
      EXPECT_NEAR(h(mj), dead, dead * 1e-9) << mc << " " << mj;
    }
    for (double mj = 1e-7; mj < 0.1; mj *= 1.5) EXPECT_GE(h(mj), dead * (1.0 - 1e-12));
  }
}

TEST(JetRowHeatTransfer, TheChannelReadsTheCrossflowsMagnitude) {
  combaero::cooling::JetRowGeometry g;
  g.d = 0.00254;
  g.xn_d = 5.0;
  g.yn_d = 4.0;
  g.z_d = 3.0;
  g.n_holes = 18.0;
  const double mu = 1.85e-5, k = 0.026, Pr = 0.71;
  auto row = [&](double mj, double mc) {
    return combaero::cooling::jet_row_heat_transfer(florschuetz_1981_inline(), g, mj, mc, mu, k,
                                                    Pr);
  };
  // No jets: laminar at a small crossflow, 4.36 on Dh = 2 z; the same either way.
  EXPECT_NEAR(row(0.0, 1e-4).Nu, 4.36 / (2.0 * g.z_d), 1e-12);
  EXPECT_EQ(row(0.0, -0.02).h, row(0.0, 0.02).h);
  EXPECT_LT(row(0.0, -0.02).dh_dm_crossflow, 0.0);
  EXPECT_EQ(row(0.0, -0.02).dh_dm_crossflow, -row(0.0, 0.02).dh_dm_crossflow);
  // At Re_j of a few the floor's weight still moves: its slope counts.
  const double mj = 3.0 * g.n_holes * M_PI * g.d * mu / 4.0, e = mj * 1e-5;
  const double fd = (row(mj + e, 0.0).h - row(mj - e, 0.0).h) / (2.0 * e);
  EXPECT_NEAR(row(mj, 0.0).dh_dm_jet, fd, std::abs(fd) * 1e-6);
}

TEST(JetRowHeatTransfer, EtaRRunsToItsLimitAsTheJetVanishes) {
  using combaero::cooling::impingement_eta_r;
  for (double G : {1e12, 1e150, 1e300, 1.7e308}) {
    const auto e = impingement_eta_r(G, 5.0, 4.0, 3.0);
    EXPECT_NEAR(e.eta, 1.0, 1e-15) << G;
    EXPECT_TRUE(std::isfinite(e.deta_dGc_Gj)) << G;
  }
  EXPECT_LT(impingement_eta_r(1e2, 5.0, 4.0, 3.0).eta, 1.0 - 1e-4);
}

// impingement_eta_r (#467): the closure fitted to CR-3936 Appendix A.
TEST(ImpingementEtaR, RunsFromTheJetsToTheCrossflow) {
  using combaero::cooling::impingement_eta_r;
  EXPECT_EQ(impingement_eta_r(0.0, 5.0, 4.0, 2.0).eta, 0.0);
  EXPECT_EQ(impingement_eta_r(-0.3, 5.0, 4.0, 2.0).eta, 0.0);
  EXPECT_GT(impingement_eta_r(1e3, 5.0, 4.0, 2.0).eta, 0.999);
  double prev = 0.0;
  for (double G = 0.05; G < 5.0; G += 0.05) {
    const double e = impingement_eta_r(G, 5.0, 4.0, 2.0).eta;
    EXPECT_GT(e, prev) << G;
    EXPECT_LT(e, 1.0) << G;
    prev = e;
  }
  // A taller channel reaches the crossflow sooner (CR-3936 conclusion 3):
  // eta_r = 0.9 near Gc/Gj 2.4 at z/d 1 and 0.75 at z/d 3.
  EXPECT_NEAR(impingement_eta_r(2.44, 5.0, 4.0, 1.0).eta, 0.9, 0.005);
  EXPECT_NEAR(impingement_eta_r(0.75, 5.0, 4.0, 3.0).eta, 0.9, 0.005);
}

TEST(ImpingementEtaR, SlopeMatchesCentralDifferencesAndIsC1AtZero) {
  using combaero::cooling::impingement_eta_r;
  for (double z : {1.0, 2.0, 3.0}) {
    for (double G : {0.05, 0.3, 1.0, 3.0}) {
      const double e = 1e-7;
      const double fd = (impingement_eta_r(G + e, 10.0, 8.0, z).eta -
                         impingement_eta_r(G - e, 10.0, 8.0, z).eta) /
                        (2 * e);
      EXPECT_NEAR(impingement_eta_r(G, 10.0, 8.0, z).deta_dGc_Gj, fd,
                  std::abs(fd) * 1e-6)
          << z << " " << G;
    }
  }
  // n > 1: value and slope both vanish into Gc/Gj = 0 from above, the
  // slope as G^(n-1) (slowly: n - 1 = 0.368), so the closure is C1 there.
  const auto slope = [](double G) {
    return impingement_eta_r(G, 5.0, 4.0, 2.0).deta_dGc_Gj;
  };
  const double n = combaero::cooling::FLORSCHUETZ_SU_1985_ETA_N;
  EXPECT_NEAR(slope(1e-12) / slope(1e-9), std::pow(1e-3, n - 1.0), 1e-9);
  EXPECT_LT(slope(1e-12), 1e-3);
  EXPECT_EQ(slope(0.0), 0.0);
}

TEST(ImpingementEtaR, FlagsOutsideTheInlineData) {
  using combaero::cooling::impingement_eta_r;
  EXPECT_FALSE(impingement_eta_r(1.0, 5.0, 4.0, 1.0).extrapolated);
  EXPECT_FALSE(impingement_eta_r(4.4, 10.0, 8.0, 3.0).extrapolated);
  EXPECT_TRUE(impingement_eta_r(1.0, 5.0, 4.0, 4.0).extrapolated);
  EXPECT_TRUE(impingement_eta_r(1.0, 15.0, 4.0, 2.0).extrapolated);
  EXPECT_TRUE(impingement_eta_r(1.0, 5.0, 12.0, 2.0).extrapolated);
  EXPECT_TRUE(impingement_eta_r(6.0, 5.0, 4.0, 2.0).extrapolated);
}

TEST(JetRowHeatTransfer, EtaRFlowDerivativesMatchCentralDifferences) {
  combaero::cooling::JetRowGeometry g;
  g.d = 0.00254;
  g.xn_d = 5.0;
  g.yn_d = 4.0;
  g.z_d = 2.0;
  g.n_holes = 12.0;
  const double mu = 1.85e-5, k = 0.026, Pr = 0.71;
  const auto set = florschuetz_1981_inline();
  for (double mc : {0.002, 0.02}) {
    const double mj = 0.005, e = 1e-9;
    const auto r = combaero::cooling::jet_row_heat_transfer(set, g, mj, mc, mu, k, Pr);
    EXPECT_NEAR(r.eta_r,
                combaero::cooling::impingement_eta_r(r.Gc_Gj, 5.0, 4.0, 2.0).eta,
                1e-15);
    auto eta = [&](double a, double b) {
      return combaero::cooling::jet_row_heat_transfer(set, g, a, b, mu, k, Pr).eta_r;
    };
    const double fd_j = (eta(mj + e, mc) - eta(mj - e, mc)) / (2 * e);
    const double fd_c = (eta(mj, mc + e) - eta(mj, mc - e)) / (2 * e);
    EXPECT_NEAR(r.deta_r_dm_jet, fd_j, std::abs(fd_j) * 1e-5) << mc;
    EXPECT_NEAR(r.deta_r_dm_crossflow, fd_c, std::abs(fd_c) * 1e-5) << mc;
    EXPECT_LT(r.deta_r_dm_jet, 0.0);
    EXPECT_GT(r.deta_r_dm_crossflow, 0.0);
  }
}

TEST(JetRowHeatTransfer, AStarvedOrReversedJetIsCrossflowControlled) {
  // eta_r -> 1 as the jet starves, and stays 1 reversed, where no supply gas
  // enters the gap (the signed Gc/Gj sent it to 0, its magnitude let it fall
  // as the reversed flow grew, #1624); flagged, partials match differences.
  combaero::cooling::JetRowGeometry g;
  g.d = 0.00254;
  g.xn_d = 5.0;
  g.yn_d = 4.0;
  g.z_d = 1.0;
  g.n_holes = 18.0;
  const double mu = 1.85e-5, k = 0.026, Pr = 0.71, mc = 0.01;
  const auto set = florschuetz_1981_inline();
  auto row = [&](double mj, double m_c) {
    return combaero::cooling::jet_row_heat_transfer(set, g, mj, m_c, mu, k, Pr);
  };
  for (double mj : {1e-4, -1e-4}) {
    const auto r = row(mj, mc);
    EXPECT_GT(r.eta_r, 0.99) << mj;
    EXPECT_TRUE(r.eta_r_extrapolated) << mj;
    const double e = 1e-10;
    const double fd_j = (row(mj + e, mc).eta_r - row(mj - e, mc).eta_r) / (2 * e);
    const double fd_c = (row(mj, mc + e).eta_r - row(mj, mc - e).eta_r) / (2 * e);
    EXPECT_NEAR(r.deta_r_dm_jet, fd_j, std::abs(fd_j) * 1e-5) << mj;
    EXPECT_NEAR(r.deta_r_dm_crossflow, fd_c, std::abs(fd_c) * 1e-5) << mj;
  }
  for (double mj : {0.0, -1e-300, -1e-4, -0.01}) {
    EXPECT_EQ(row(mj, mc).eta_r, 1.0) << mj;
    EXPECT_EQ(row(mj, mc).deta_r_dm_jet, 0.0) << mj;
  }
  EXPECT_TRUE(row(0.0, mc).eta_r_extrapolated);
  // No crossflow approaching (or a reversed one): the jets set it.
  EXPECT_EQ(row(-1e-4, 0.0).eta_r, 0.0);
  EXPECT_EQ(row(1e-3, -mc).eta_r, 0.0);
}
