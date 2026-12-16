#include "../include/composition.h"
#include "../include/solver_interface.h"
#include "../include/thermo.h"
#include "../include/thermo_transport_data.h"

#include <cmath>
#include <cstddef>
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace combaero;

namespace {

int failures = 0;

void check(bool cond, const char* msg) {
  if (!cond) {
    std::cerr << "FAIL: " << msg << "\n";
    ++failures;
  }
}

std::vector<double> make_base_Y() {
  std::vector<double> Y(num_species(), 0.0);
  Y[species_index_from_name("N2")] = 0.74;
  Y[species_index_from_name("O2")] = 0.22;
  Y[species_index_from_name("H2O")] = 0.02;
  Y[species_index_from_name("CH4")] = 0.015;
  Y[species_index_from_name("AR")] = 0.005;
  return Y;
}

void test_helpers_bit_identical_on_simplex() {
  const std::vector<double> Y = make_base_Y();
  const std::vector<double> X = mass_to_mole(normalize_fractions(Y));
  std::vector<double> g_X(X.size(), 0.0);
  for (std::size_t i = 0; i < X.size(); ++i) {
    g_X[i] = 1.0 + 0.1 * static_cast<double>(i);
  }
  const std::vector<double> simplex = mole_gradient_to_mass(X, g_X);
  const std::vector<double> raw_direct = mole_gradient_to_raw_mass(Y, X, g_X);
  const std::vector<double> raw_scaled = scale_simplex_gradient_to_raw_mass(Y, simplex);
  for (std::size_t i = 0; i < X.size(); ++i) {
    check(raw_direct[i] == simplex[i], "mole_gradient_to_raw_mass bit-identical at S=1");
    check(raw_scaled[i] == simplex[i], "scale_simplex_gradient_to_raw_mass bit-identical at S=1");
  }
}

void test_helpers_off_simplex_and_clamped_negative() {
  const std::vector<double> Y0 = make_base_Y();
  const std::size_t k_co2 = species_index_from_name("CO2");
  for (double S : {0.7, 1.3}) {
    std::vector<double> Y(Y0.size(), 0.0);
    for (std::size_t i = 0; i < Y.size(); ++i) {
      Y[i] = S * Y0[i];
    }
    Y[k_co2] = -0.02;
    const std::vector<double> X = mass_to_mole(normalize_fractions(Y));
    std::vector<double> g_X(X.size(), 0.0);
    for (std::size_t i = 0; i < X.size(); ++i) {
      g_X[i] = 2.5 - 0.05 * static_cast<double>(i);
    }
    const std::vector<double> simplex = mole_gradient_to_mass(X, g_X);
    const std::vector<double> raw_direct = mole_gradient_to_raw_mass(Y, X, g_X);
    const std::vector<double> raw_scaled = scale_simplex_gradient_to_raw_mass(Y, simplex);
    for (std::size_t i = 0; i < X.size(); ++i) {
      const double expected = (i == k_co2) ? 0.0 : simplex[i] / S;
      check(std::abs(raw_direct[i] - expected) <= 1e-14 * (1.0 + std::abs(expected)),
            "mole_gradient_to_raw_mass scales by 1/S and zeros negative entry");
      check(std::abs(raw_scaled[i] - expected) <= 1e-14 * (1.0 + std::abs(expected)),
            "scale_simplex_gradient_to_raw_mass scales by 1/S and zeros negative entry");
    }
  }
}

void test_helpers_below_normalize_min_sum() {
  // Mixed-sign vector below kNormalizeMinSum with raw_sum == 0 and u_sum > 0:
  // normalize_fractions returns raw Y unchanged; mass_to_mole divides by u_sum.
  const std::size_t n = num_species();
  const std::size_t i_h2 = species_index_from_name("H2");
  const std::size_t i_n2 = species_index_from_name("N2");
  std::vector<double> Y(n, 0.0);
  Y[i_h2] = 1.0e-12;
  Y[i_n2] = -1.0e-12;
  const std::vector<double> X = mass_to_mole(normalize_fractions(Y));
  std::vector<double> g_X(n, 0.0);
  g_X[i_h2] = 3.0;
  g_X[i_n2] = -1.0;
  const std::vector<double> raw_direct = mole_gradient_to_raw_mass(Y, X, g_X);
  for (double v : raw_direct) {
    check(std::isfinite(v), "mole_gradient_to_raw_mass finite when raw_sum==0 and u_sum>0");
  }
  // Check against finite difference of sum_i X_i * g_X[i] in raw Y[i_h2].
  auto eval = [&](const std::vector<double>& Yv) {
    const std::vector<double> Xv = mass_to_mole(normalize_fractions(Yv));
    double s = 0.0;
    for (std::size_t i = 0; i < n; ++i) s += Xv[i] * g_X[i];
    return s;
  };
  const double h = 1.0e-18;
  std::vector<double> Yp = Y, Ym = Y;
  Yp[i_h2] += h;
  Ym[i_h2] -= h;
  const double fd = (eval(Yp) - eval(Ym)) / (2.0 * h);
  check(std::abs(raw_direct[i_h2] - fd) / std::abs(fd) < 1e-6,
        "mole_gradient_to_raw_mass matches FD below kNormalizeMinSum at raw_sum==0");
}

void test_orifice_and_mixer_cpp_fd() {
  const std::vector<double> Y0 = make_base_Y();
  const std::size_t i_n2 = species_index_from_name("N2");
  const double h = 1.0e-6;
  for (double S : {0.7, 1.0, 1.3}) {
    std::vector<double> Y(Y0.size(), 0.0);
    for (std::size_t i = 0; i < Y.size(); ++i) Y[i] = S * Y0[i];
    const auto r = solver::orifice_residuals_and_jacobian(
        0.01, 1.2e5, 1.2e5, 300.0, Y, 1.0e5, 0.6, 1.0e-4, 0.0, -1.0);
    std::vector<double> Yp = Y, Ym = Y;
    Yp[i_n2] += h;
    Ym[i_n2] -= h;
    const double fp = solver::orifice_residuals_and_jacobian(
                          0.01, 1.2e5, 1.2e5, 300.0, Yp, 1.0e5, 0.6, 1.0e-4, 0.0, -1.0)
                          .m_dot_calc;
    const double fm = solver::orifice_residuals_and_jacobian(
                          0.01, 1.2e5, 1.2e5, 300.0, Ym, 1.0e5, 0.6, 1.0e-4, 0.0, -1.0)
                          .m_dot_calc;
    const double fd = (fp - fm) / (2.0 * h);
    check(std::abs(r.d_mdot_dY_up[i_n2] - fd) / std::abs(fd) < 1e-6,
          "orifice d_mdot_dY_up[N2] matches raw-Y FD");
  }

  // Mixer with asymmetric stream sums (0.5 and 1.0)
  std::vector<double> Y1(num_species(), 0.0);
  Y1[species_index_from_name("H2")] = 0.05;
  Y1[species_index_from_name("N2")] = 0.45;
  const std::vector<double> Y2 = Y0;
  auto eval_mix = [&](double m1) {
    std::vector<solver::Stream> st(2);
    st[0] = {m1, 350.0, 1.5e5, Y1};
    st[1] = {0.05, 300.0, 1.5e5, Y2};
    return solver::mixer_from_streams_and_jacobians(st, 500.0, 0.1);
  };
  const auto r0 = eval_mix(0.02);
  const double hm = 1.0e-7;
  const auto rp = eval_mix(0.02 + hm);
  const auto rm = eval_mix(0.02 - hm);
  const double dT_fd = (rp.Tt_mix - rm.Tt_mix) / (2.0 * hm);
  check(std::abs(r0.dTt_mix_d_stream[0].d_mdot - dT_fd) / std::abs(dT_fd) < 1e-6,
        "mixer dTt_mix/dm1 matches FD at S1=0.5");
  const double dY_fd = (rp.Y_mix[i_n2] - rm.Y_mix[i_n2]) / (2.0 * hm);
  check(std::abs(r0.dY_mix_d_stream[i_n2][0].d_mdot - dY_fd) < 1e-6,
        "mixer dY_mix[N2]/dm1 matches FD at S1=0.5");
}

}  // namespace

int main() {
  test_helpers_bit_identical_on_simplex();
  test_helpers_off_simplex_and_clamped_negative();
  test_helpers_below_normalize_min_sum();
  test_orifice_and_mixer_cpp_fd();
  if (failures > 0) {
    std::cerr << failures << " check(s) failed\n";
    return 1;
  }
  std::cout << "All raw-Y Jacobian C++ checks passed.\n";
  return 0;
}
