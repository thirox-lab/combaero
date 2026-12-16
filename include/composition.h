#pragma once

#include <vector>

namespace combaero {

// Minimum positive fraction sum for normalize_fractions to clamp and rescale.
// Below this threshold normalize_fractions returns the input unchanged.
inline constexpr double kNormalizeMinSum = 1.0e-10;

// Normalize a vector of fractions to sum to 1.0.
// Returns all zeros with a warning if input contains all zeros.
std::vector<double> normalize_fractions(const std::vector<double>& fractions);

// Convert mole fractions X_k to mass fractions Y_k.
std::vector<double> mole_to_mass(const std::vector<double>& X);

// Convert mass fractions Y_k to mole fractions X_k.
std::vector<double> mass_to_mole(const std::vector<double>& Y);

// Convert mole fractions to dry fractions (remove water vapor and normalize).
std::vector<double> convert_to_dry_fractions(const std::vector<double>& mole_fractions);

// Calculate mixture molecular weight [g/mol].
double mwmix(const std::vector<double>& X);

// A gradient in the mole fractions, g_X[k] = dg/dX_k, as the gradient in the
// mass fractions at the mixture X (#717). The step keeps sum X = 1:
//   dX_i/dY_k = (delta_ik - X_i) MW / W_k,
// so dg/dY_k = (g_X[k] - sum_i X_i g_X[i]) MW / W_k. Any extension of g off
// the simplex gives the same result (its normal component cancels).
std::vector<double> mole_gradient_to_mass(const std::vector<double>& X,
                                          const std::vector<double>& g_X);

// Map an along-simplex mass-fraction gradient g_Y (computed at the normalised
// state X = mass_to_mole(normalize_fractions(Y)), e.g. from
// mole_gradient_to_mass or specific_gas_constant_dY) to the gradient in the
// raw mass fractions Y the kernel received (#1356). When S = sum max(Y_k, 0)
// >= kNormalizeMinSum, negative entries are clamped to 0 (slope 0) and
// non-negative entries are divided by S. Below kNormalizeMinSum
// normalize_fractions passes Y through unclamped while mass_to_mole still
// divides by sum Y_k / W_k, so every entry is divided by sum(Y) (or 0 when
// sum(Y) == 0).
std::vector<double> scale_simplex_gradient_to_raw_mass(
    const std::vector<double>& Y, const std::vector<double>& g_Y);

// Convert a mole-fraction gradient g_X = dg/dX directly to the gradient in the
// raw mass fractions Y passed through mass_to_mole(normalize_fractions(Y))
// (#1356). Equivalent to scale_simplex_gradient_to_raw_mass(Y,
// mole_gradient_to_mass(X, g_X)) above kNormalizeMinSum, and uses
// U = sum Y_k / W_k directly below it so mixed-sign inputs with sum(Y) == 0
// never divide by zero.
std::vector<double> mole_gradient_to_raw_mass(const std::vector<double>& Y,
                                              const std::vector<double>& X,
                                              const std::vector<double>& g_X);

} // namespace combaero
