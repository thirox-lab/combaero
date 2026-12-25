#pragma once

// Exit handling shared by the kernels' iterative inner solves (#868): a loop
// that reaches its iteration cap without meeting its tolerance reports it
// instead of returning the last iterate as if it were a root.

#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>

namespace combaero::inner_solve {

// A loop that reaches its cap still returns its last iterate when the last
// step (or its bracket) is within this fraction of the iterate: a tolerance
// set at 1e-13..1e-15 can cycle in the last bits of a root it has found
// (the former Jobson expansibility fixed point did, at 3e-14). A wider exit is not
// a root and throws.
constexpr double kCapAcceptRel = 1e-10;

// Iteration budgets of the solves that report a cap exit through this header
// (the audit table, docs/archive/AUDIT_868_INNER_SOLVES.md, lists them all).
// Values unchanged from the literals they replace.
constexpr int kStaticStateMaxIter = 100;          // chamber_ / sonic_static_state
constexpr int kDuctStaticStateMaxIter = 100;      // duct_static_state, Newton in ln P
constexpr int kMergeFaceMaxIter = 100;            // side-stream merge face, Newton in P
constexpr int kCrossflowCdMaxIter = 100;          // crossflow Cd, falling branch
constexpr int kAreaChangeMaxIter = 200;           // area_change Mach / flux solves
constexpr int kJobsonExpansibilityMaxIter = 200;  // Jobson expansibility, rtsafe (#957)
// Its relative step tolerance (#868 R11; kept for the bracketed Newton that
// replaced the fixed point in #957).
constexpr double kJobsonExpansibilityRelTol = 1e-13;
constexpr int kWgsExtentMaxIter = 100;            // WGS extent, rtsafe (#927)
constexpr int kAdiabaticMaxIter = 100;            // equilibrium adiabatic T, bracket + Brent
constexpr int kReformingExtentMaxIter = 200;      // single-reaction reforming extent

// True when a cap exit is a root to rounding: last step or bracket width
// within kCapAcceptRel of the iterate's magnitude (false for a NaN).
inline bool cap_exit_is_root(double last_step, double x) {
  return std::abs(last_step) <= kCapAcceptRel * std::abs(x);
}

// std::runtime_error naming the solve and its last residual (or step).
// Iterations is any integer type (the budgets are int or std::size_t).
template <class N>
[[noreturn]] void throw_no_convergence(const char* fn, N iterations, const char* what,
                                       double value) {
  char buf[64];
  std::snprintf(buf, sizeof buf, "%.6e", value);
  throw std::runtime_error(std::string(fn) + ": no convergence in " +
                           std::to_string(iterations) + " iterations (last " + what + " = " +
                           buf + ")");
}

}  // namespace combaero::inner_solve
