// Compressible isentropic flow for ideal gas with variable cp(T).
// Solves isentropic relations numerically using Newton iteration.

#include "compressible.h"
#include "fanno_mach.h"
#include "stagnation.h"
#include "thermo.h"
#include "friction.h"
#include "transport.h"
#include "math_constants.h"  // MSVC compatibility for M_PI
#include "input_validation.h"
#include "inner_solve.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>


namespace combaero {
using thermo::R_GAS;

namespace {

// Solve for temperature at pressure P such that s(T, P) = s0 (isentropic)
// Uses Newton iteration with ds/dT = cp/T
double solve_T_isentropic(double P, double s0, double T_init,
                          const std::vector<double>& X,
                          double tol, std::size_t max_iter) {
    double T = T_init;

    // No floor and no upper bound: the gas is ideal to 0 K (#626) and s falls
    // to -inf there as cp ln T, so every P > 0 has a root T > 0, and a root
    // below the former 10 K floor is returned as such (#935; the floor
    // returned 10 K, not a root, below P/Pt ~ 1e-5). Steps are limited to half
    // of T, so T stays positive. A step that would land below T_LOG_STEP is
    // taken in ln T instead (dlnT = -F / (T dF/dT) = -F / cp): s is nearly
    // linear in ln T there, so the root at P/Pt = 1e-9 (~1 K) or 1e-100 is
    // reached in a few steps, not one halving per iteration. Above it the
    // iterates are the T Newton's, unchanged. The earlier floor was 200 K, the
    // end of the NASA-9 data: an expansion from Tt <= 200 K then could not
    // cool, dh <= 0, and the orifice kernel returned zero flow under any drive
    // (#552). A 6000 K cap held every static T of a hotter stream there, so an
    // orifice read a 6872 K plenum's density at 6000 K and passed 3.6x its
    // flow (#626).
    constexpr double T_LOG = thermo::T_LOG_STEP;

    double F = 0.0;
    for (std::size_t it = 0; it < max_iter; ++it) {
        double s_curr = s_mass(T, X, P);
        F = s_curr - s0;

        // ds/dT at constant P = cp_mass/T
        const double cp_curr = cp_mass(T, X);
        double dF = cp_curr / T;

        if (std::abs(dF) < 1e-30) break;

        double dT = -F / dF;

        // Limit step size to avoid overshooting
        double max_step = 0.5 * T;
        if (std::abs(dT) > max_step) {
            dT = (dT > 0) ? max_step : -max_step;
        }

        if (T + dT < T_LOG) {
            const double T_new = T * std::exp(-F / cp_curr);
            dT = T_new - T;
            T = T_new;
        } else {
            T += dT;
        }

        // Relative below 1 K (2T <= 1 + T there): an absolute 1e-8 K step is
        // no tolerance at a 1e-6 K root.
        if (std::abs(dT) < tol * std::min(1.0 + T, 2.0 * T)) {
            return T;
        }
    }
    inner_solve::throw_no_convergence("solve_T_isentropic", max_iter, "s residual [J/(kg K)]",
                                      F);
}

// Compute mass flux G = rho * v for isentropic expansion from (Tt, Pt) to P
// Returns G in kg/(m^2*s)
double compute_mass_flux(double Tt, double Pt, double P, double s0, double h0,
                         const std::vector<double>& X,
                         double tol, std::size_t max_iter) {
    if (P >= Pt) return 0.0;

    double T = solve_T_isentropic(P, s0, Tt, X, tol, max_iter);

    double h_curr = h_mass(T, X);
    double dh = h0 - h_curr;

    if (dh <= 0.0) return 0.0;

    double v = std::sqrt(2.0 * dh);
    double rho_curr = density(T, P, X);

    return rho_curr * v;
}

// Golden section search to find pressure that maximizes mass flux (critical point)
double find_critical_pressure(double Tt, double Pt, double s0, double h0,
                              const std::vector<double>& X,
                              double tol, std::size_t max_iter) {
    // Golden-section MAXIMISATION of the isentropic mass flux G(P). The
    // critical (sonic) pressure is where G peaks. Interior points lo < hi,
    // kept in that order: if G(lo) > G(hi) the peak lies below hi, else above
    // lo. (The previous version kept them the other way round while updating
    // as if lo < hi, so it shrank onto a fixed point near 0.5636 Pt whatever
    // the gas or temperature -- 6% high for air, and the choked mass flux
    // 0.1-0.3% low. See #471.)
    const double r = 0.5 * (std::sqrt(5.0) - 1.0);  // 0.618...

    // For an ideal gas P*/Pt ~ 0.528 at gamma = 1.4; bracket generously.
    double a = 0.3 * Pt;
    double b = 0.99 * Pt;

    double lo = b - r * (b - a);
    double hi = a + r * (b - a);
    double f_lo = compute_mass_flux(Tt, Pt, lo, s0, h0, X, tol, max_iter);
    double f_hi = compute_mass_flux(Tt, Pt, hi, s0, h0, X, tol, max_iter);

    // Each step shrinks the bracket by 0.618; 200 steps reach any tol.
    const std::size_t n_steps = std::max<std::size_t>(max_iter, 200);
    for (std::size_t it = 0; it < n_steps; ++it) {
        if (std::abs(b - a) < tol * (1.0 + std::abs(a) + std::abs(b))) break;
        if (f_lo > f_hi) {
            b = hi;
            hi = lo;
            f_hi = f_lo;
            lo = b - r * (b - a);
            f_lo = compute_mass_flux(Tt, Pt, lo, s0, h0, X, tol, max_iter);
        } else {
            a = lo;
            lo = hi;
            f_lo = f_hi;
            hi = a + r * (b - a);
            f_hi = compute_mass_flux(Tt, Pt, hi, s0, h0, X, tol, max_iter);
        }
    }

    return 0.5 * (a + b);
}

}  // anonymous namespace

// -------------------------------------------------------------
// Forward problem: nozzle flow
// -------------------------------------------------------------

CompressibleFlowSolution nozzle_flow(
    double Tt, double Pt, double P_back, double A_eff,
    const std::vector<double>& X,
    double tol, std::size_t max_iter) {

    Tt = std::max(Tt, thermo::T_FLOOR);  // a probe's input floor
    Pt = std::max(Pt, thermo::P_FLOOR);
    P_back = std::max(P_back, thermo::P_FLOOR);
    if (!validation::is_finite_positive(A_eff)) {
        throw std::invalid_argument("nozzle_flow: A_eff must be positive");
    }

    CompressibleFlowSolution sol;

    // Set up stagnation state
    sol.stagnation.T = Tt;
    sol.stagnation.P = Pt;
    sol.stagnation.set_X(X);

    double h0 = sol.stagnation.h();
    double s0 = sol.stagnation.s();

    // Find critical pressure (where mass flux is maximum)
    double P_crit = find_critical_pressure(Tt, Pt, s0, h0, X, tol, max_iter);
    [[maybe_unused]] double G_crit = compute_mass_flux(Tt, Pt, P_crit, s0, h0, X, tol, max_iter);

    double P_outlet;
    if (P_back <= P_crit) {
        // Choked flow: outlet is at critical conditions
        P_outlet = P_crit;
        sol.choked = true;
    } else {
        // Subsonic flow: outlet is at back pressure
        P_outlet = P_back;
        sol.choked = false;
    }

    // Compute outlet state
    double T_outlet = solve_T_isentropic(P_outlet, s0, Tt, X, tol, max_iter);
    sol.outlet.T = T_outlet;
    sol.outlet.P = P_outlet;
    sol.outlet.set_X(X);

    double h_outlet = sol.outlet.h();
    double dh = h0 - h_outlet;

    sol.v = (dh > 0.0) ? std::sqrt(2.0 * dh) : 0.0;

    double a_outlet = sol.outlet.a();
    sol.M = (a_outlet > 0.0) ? sol.v / a_outlet : 0.0;

    double rho_outlet = sol.outlet.rho();
    double G_outlet = rho_outlet * sol.v;

    sol.mdot = A_eff * G_outlet;

    return sol;
}

// -------------------------------------------------------------
// Inverse problems
// -------------------------------------------------------------

double solve_A_eff_from_mdot(
    double Tt, double Pt, double P_back, double mdot_target,
    const std::vector<double>& X,
    double tol, std::size_t max_iter) {

    // The inverse problems are user-facing (no network iterate calls them), so
    // invalid input is refused rather than clamped: a clamped Tt or Pt used
    // to return an area for a stagnation state nobody asked about.
    if (!(Tt > 0.0) || !(Pt > 0.0) || !(P_back > 0.0)) {
        throw std::invalid_argument("solve_A_eff_from_mdot: Tt, Pt and P_back must be positive");
    }
    if (!(mdot_target > 0.0)) {
        throw std::invalid_argument("solve_A_eff_from_mdot: mdot_target must be positive");
    }

    // Compute mass flux at operating conditions
    State stag;
    stag.T = Tt;
    stag.P = Pt;
    stag.set_X(X);
    double h0 = stag.h();
    double s0 = stag.s();

    // Find critical conditions
    double P_crit = find_critical_pressure(Tt, Pt, s0, h0, X, tol, max_iter);
    [[maybe_unused]] double G_crit = compute_mass_flux(Tt, Pt, P_crit, s0, h0, X, tol, max_iter);

    double P_outlet = (P_back <= P_crit) ? P_crit : P_back;
    double G_outlet = compute_mass_flux(Tt, Pt, P_outlet, s0, h0, X, tol, max_iter);

    if (!validation::is_finite_positive(G_outlet)) {
        throw std::runtime_error("solve_A_eff_from_mdot: zero mass flux at operating conditions");
    }

    return mdot_target / G_outlet;
}

double solve_P_back_from_mdot(
    double Tt, double Pt, double A_eff, double mdot_target,
    const std::vector<double>& X,
    double tol, std::size_t max_iter) {

    if (!(Tt > 0.0) || !(Pt > 0.0)) {
        throw std::invalid_argument("solve_P_back_from_mdot: Tt and Pt must be positive");
    }
    if (!(mdot_target > 0.0)) {
        throw std::invalid_argument("solve_P_back_from_mdot: mdot_target must be positive");
    }
    if (!validation::is_finite_positive(A_eff)) {
        throw std::invalid_argument("solve_P_back_from_mdot: A_eff must be positive");
    }

    State stag;
    stag.T = Tt;
    stag.P = Pt;
    stag.set_X(X);
    double h0 = stag.h();
    double s0 = stag.s();

    // Find critical conditions
    double P_crit = find_critical_pressure(Tt, Pt, s0, h0, X, tol, max_iter);
    double G_crit = compute_mass_flux(Tt, Pt, P_crit, s0, h0, X, tol, max_iter);
    double mdot_choked = A_eff * G_crit;

    if (mdot_target > mdot_choked * (1.0 + tol)) {
        throw std::runtime_error("solve_P_back_from_mdot: mdot_target exceeds choked mass flow");
    }

    // If essentially choked, return critical pressure
    if (mdot_target >= mdot_choked * (1.0 - tol)) {
        return P_crit;
    }

    // Bisection search for P_back in [P_crit, Pt]
    double G_target = mdot_target / A_eff;
    double P_lo = P_crit;
    double P_hi = Pt;

    // The width is measured against the DRIVE Pt - P, not against P: at a
    // small flow G ~ sqrt(Pt - P), so a P good to tol * P was a flow off by
    // 73% at 1e-4 of the choked flux and 1e-4 at 1e-2 of it. Each step halves
    // the bracket, so the budget is not max_iter (sized for Newton loops).
    const std::size_t n_bisect = std::max<std::size_t>(max_iter, 200);
    for (std::size_t it = 0; it < n_bisect; ++it) {
        double P_mid = 0.5 * (P_lo + P_hi);
        double G_mid = compute_mass_flux(Tt, Pt, P_mid, s0, h0, X, tol, max_iter);

        if (std::abs(G_mid - G_target) < tol * G_target) {
            return P_mid;
        }

        // Mass flux decreases as P increases toward Pt
        if (G_mid > G_target) {
            P_lo = P_mid;
        } else {
            P_hi = P_mid;
        }

        if ((P_hi - P_lo) < tol * (Pt - P_hi)) {
            return 0.5 * (P_lo + P_hi);
        }
    }

    return 0.5 * (P_lo + P_hi);
}

double solve_Pt_from_mdot(
    double Tt, double P_back, double A_eff, double mdot_target,
    const std::vector<double>& X,
    double tol, std::size_t max_iter) {

    if (!(Tt > 0.0) || !(P_back > 0.0)) {
        throw std::invalid_argument("solve_Pt_from_mdot: Tt and P_back must be positive");
    }
    if (!(A_eff > 0.0)) {
        throw std::invalid_argument("solve_Pt_from_mdot: A_eff must be positive");
    }
    if (!(mdot_target > 0.0)) {
        throw std::invalid_argument("solve_Pt_from_mdot: mdot_target must be positive");
    }

    // Bisection on Pt in (P_back, Pt_hi]. The flow is zero at Pt = P_back
    // and rises monotonically with Pt, so P_back itself is the lower end. It
    // was 1.001 P_back, above the root of any flow smaller than the one a
    // 0.1% drive passes: such a target returned 1.001 P_back silently (+116%
    // flow at 1e-3 kg/s through 2 cm^2 at 1 bar).
    double Pt_lo = P_back;
    double Pt_hi = P_back * 1000.0;  // Start with large upper bound

    // Expand upper bound if needed. Above choke the flow is linear in Pt, so
    // twelve decades bracket any finite target; failing that, refuse.
    bool bracketed = false;
    for (int expand = 0; expand < 12; ++expand) {
        auto sol = nozzle_flow(Tt, Pt_hi, P_back, A_eff, X, tol, max_iter);
        if (sol.mdot >= mdot_target) {
            bracketed = true;
            break;
        }
        Pt_lo = Pt_hi;
        Pt_hi *= 10.0;
    }
    if (!bracketed) {
        throw std::runtime_error("solve_Pt_from_mdot: no stagnation pressure reaches mdot_target");
    }

    // Bisection. The width is measured against the drive Pt - P_back (at a
    // small flow mdot ~ sqrt(Pt - P_back)), and the budget is not max_iter,
    // which is sized for the Newton loops inside nozzle_flow.
    const std::size_t n_bisect = std::max<std::size_t>(max_iter, 200);
    for (std::size_t it = 0; it < n_bisect; ++it) {
        double Pt_mid = 0.5 * (Pt_lo + Pt_hi);
        auto sol = nozzle_flow(Tt, Pt_mid, P_back, A_eff, X, tol, max_iter);

        if (std::abs(sol.mdot - mdot_target) < tol * mdot_target) {
            return Pt_mid;
        }

        if (sol.mdot < mdot_target) {
            Pt_lo = Pt_mid;
        } else {
            Pt_hi = Pt_mid;
        }

        if ((Pt_hi - Pt_lo) < tol * (Pt_lo - P_back)) {
            return 0.5 * (Pt_lo + Pt_hi);
        }
    }

    return 0.5 * (Pt_lo + Pt_hi);
}

// -------------------------------------------------------------
// Utility functions
// -------------------------------------------------------------

double critical_pressure_ratio(
    double Tt, double Pt, const std::vector<double>& X,
    double tol, std::size_t max_iter) {

    State stag;
    stag.T = Tt;
    stag.P = Pt;
    stag.set_X(X);
    double h0 = stag.h();
    double s0 = stag.s();

    double P_crit = find_critical_pressure(Tt, Pt, s0, h0, X, tol, max_iter);
    return P_crit / Pt;
}

double mach_from_pressure_ratio(
    double Tt, double Pt, double P,
    const std::vector<double>& X,
    double tol, std::size_t max_iter) {

    if (P >= Pt) return 0.0;

    State stag;
    stag.T = Tt;
    stag.P = Pt;
    stag.set_X(X);
    double h0 = stag.h();
    double s0 = stag.s();

    double T = solve_T_isentropic(P, s0, Tt, X, tol, max_iter);

    double h_curr = h_mass(T, X);
    double dh = h0 - h_curr;

    if (dh <= 0.0) return 0.0;

    double v = std::sqrt(2.0 * dh);
    double a_curr = speed_of_sound(T, X);

    return (a_curr > 0.0) ? v / a_curr : 0.0;
}

double mass_flux_isentropic(
    double Tt, double Pt, double P,
    const std::vector<double>& X,
    double tol, std::size_t max_iter) {

    State stag;
    stag.T = Tt;
    stag.P = Pt;
    stag.set_X(X);
    double h0 = stag.h();
    double s0 = stag.s();

    return compute_mass_flux(Tt, Pt, P, s0, h0, X, tol, max_iter);
}

// -------------------------------------------------------------
// Fanno flow implementation
// -------------------------------------------------------------

namespace {

// Solve for T given P such that h(T) + u^2/2 = h0, with u from mass conservation.
// Returns T, and sets u_out and rho_out.
double solve_T_from_energy(
    double P, double h0_mass, double mdot, double A,
    const std::vector<double>& X, double mw_kg,  // mw in kg/mol
    double T_guess,
    double& u_out, double& rho_out,
    double tol = 1e-8, std::size_t max_iter = 50)
{
    // No floor (#935): F rises in T (u grows with T at fixed P) to F(0) =
    // h(0 K) - h0, so for h0 above h(0 K) the root is positive and the steps,
    // at most 0.3 T, keep the iterate positive. For h0 below h(0 K) there is
    // no root and the loop throws on its cap (the 10 K floor returned 10 K).
    double T = T_guess;
    double mw_g = mw_kg * 1000.0;  // g/mol for enthalpy conversion

    bool converged = false;
    double F = 0.0;
    for (std::size_t iter = 0; iter < max_iter; ++iter) {
        // Density from ideal gas: rho = P * mw / (R * T), mw in kg/mol
        double rho = std::max(P, thermo::P_FLOOR) * mw_kg / (R_GAS * T);

        // Velocity from mass conservation: u = mdot / (rho * A)
        double u = mdot / (rho * A);

        // Specific enthalpy [J/kg]
        // h() returns J/mol, mw_g in g/mol
        // h_mass = h_mol / mw_g * 1000 = J/mol / (g/mol) * 1000 = J/g * 1000 = J/kg
        double h_mol = h(T, X);  // J/mol
        double h_mass = h_mol / mw_g * 1000.0;  // J/kg

        // Energy equation residual: h + u^2/2 - h0 = 0
        F = h_mass + 0.5 * u * u - h0_mass;

        // Derivative: dF/dT = dh/dT + u * du/dT
        // dh/dT = cp (mass basis)
        // du/dT = d(mdot/(rho*A))/dT = mdot/A * d(1/rho)/dT
        //       = mdot/A * d(R*T/(P*mw_kg))/dT = mdot*R/(A*P*mw_kg) = u/T
        double cp_mol = cp(T, X);  // J/(mol*K)
        double cp_mass = cp_mol / mw_g * 1000.0;  // J/(kg*K)
        double du_dT = u / T;
        double dF = cp_mass + u * du_dT;

        if (std::abs(dF) < 1e-30) break;

        double dT = -F / dF;

        // Limit step size
        double max_step = 0.3 * T;
        if (std::abs(dT) > max_step) {
            dT = (dT > 0) ? max_step : -max_step;
        }

        T += dT;

        // Absolute below 1 K (h's rounding, see Tt_from_static_v).
        if (std::abs(dT) < tol * std::max(T, 1.0)) {
            converged = true;
            break;
        }
    }
    if (!converged) {
        inner_solve::throw_no_convergence("fanno_channel (solve_T_from_energy)", max_iter,
                                          "h residual [J/kg]", F);
    }

    // Final values
    rho_out = std::max(P, thermo::P_FLOOR) * mw_kg / (R_GAS * T);
    u_out = mdot / (rho_out * A);

    return T;
}

// Fanno static-pressure gradient.
//
//   dP/dx = -(f / 2D) * rho * u^2 * (1 + (g-1) M^2) / (1 - M^2)
//
// This was the leading factor alone, i.e. plain Darcy-Weisbach. Without the
// compressibility group the march integrates an INCOMPRESSIBLE drop under a
// Fanno name: there is no 1/(1 - M^2) singularity, so the flow never chokes
// however long the duct. Marched over its own fanno_max_length, which is where
// M must reach 1 by definition, it reached M = 0.37 / 0.55 / 0.72 from inlet
// Mach 0.3 / 0.5 / 0.7 and reported choked = false every time (issue #362).
//
// The Mach number is taken from the local state rather than passed in, so the
// call sites keep their signature; a is evaluated on the same (T, X) the
// caller used for rho.
//
// Guarded at M -> 1: the gradient is genuinely singular there, and the march's
// own choke detection is what should stop it, not an infinity propagating
// through RK4.
double dpdx_fanno(double rho, double u, double f, double D,
                  double T, const std::vector<double>& X) {
    const double a = speed_of_sound(T, X);
    const double M2 = (a > 1e-9) ? (u * u) / (a * a) : 0.0;
    const double g = isentropic_expansion_coefficient(T, X);
    const double denom = std::max(1.0 - M2, kFannoGradientFloor);
    const double compressibility = (1.0 + (g - 1.0) * M2) / denom;
    return -f / (2.0 * D) * rho * u * u * compressibility;
}

}  // namespace

FannoSolution fanno_channel(
    double T_in, double P_in, double u_in,
    double L, double D, double f,
    const std::vector<double>& X,
    std::size_t n_steps,
    bool store_profile)
{
    // Validate inputs
    // Robustness clamping
    T_in = std::max(T_in, thermo::T_FLOOR);  // a probe's input floor
    P_in = std::max(P_in, thermo::P_FLOOR);

    if (!validation::is_finite_positive(L)) {
        throw std::invalid_argument("fanno_channel: L must be positive");
    }
    if (!validation::is_finite_positive(D)) {
        throw std::invalid_argument("fanno_channel: D must be positive");
    }
    if (!validation::is_finite_nonnegative(f)) {
        throw std::invalid_argument("fanno_channel: f must be non-negative");
    }
    if (n_steps == 0) {
        throw std::invalid_argument("fanno_channel: n_steps must be positive");
    }

    FannoSolution sol;
    sol.L = L;
    sol.D = D;
    sol.f = f;

    // Inlet state
    sol.inlet.T = T_in;
    sol.inlet.P = P_in;
    sol.inlet.set_X(X);
    double mw_g = sol.inlet.mw();  // g/mol
    double mw_kg = mw_g / 1000.0;  // kg/mol
    double A = M_PI * D * D / 4.0;  // m^2

    // Inlet density and mass flow
    double rho_in = sol.inlet.rho();
    sol.mdot = rho_in * u_in * A;

    // Inlet Reynolds number (post-hoc, always populated)
    sol.Re_in = reynolds(T_in, P_in, X, u_in, D);
    sol.f_avg = f;  // constant-f overload: f_avg == f

    // Stagnation enthalpy (conserved): h0 = h + u^2/2
    double h_in_mol = h(T_in, X);  // J/mol
    double h_in_mass = h_in_mol / mw_g * 1000.0;  // J/kg
    sol.h0 = h_in_mass + 0.5 * u_in * u_in;

    // Check inlet Mach number
    double a_in = sol.inlet.a();
    double M_in = u_in / a_in;
    if (M_in >= 1.0) {
        throw std::invalid_argument("fanno_channel: inlet flow is supersonic (M >= 1), not supported");
    }

    // Store inlet profile point
    if (store_profile) {
        FannoStation st;
        st.x  = 0.0;
        st.P  = P_in;
        st.T  = T_in;
        st.rho = rho_in;
        st.u  = u_in;
        st.M  = M_in;
        st.h  = h_in_mass;
        st.s  = sol.inlet.s();  // J/(kg*K)
        st.f  = f;
        st.Re = sol.Re_in;
        sol.profile.push_back(st);
    }

    // Integration using RK4 with an adaptive step. n_steps sets the NOMINAL
    // step; it is halved whenever a trial step would close more than
    // kFannoApproachFraction of the remaining distance to sonic. Same control
    // as the rough overload and for the same reason: the gradient is singular
    // at M = 1, so a fixed step ample over most of a duct is useless in the
    // last part of one that chokes. See issue #363.
    const double dx_nominal = L / static_cast<double>(n_steps);
    const double dx_min = dx_nominal * kFannoMinStepFraction;
    double dx = dx_nominal;
    double x = 0.0;
    double P = P_in;
    double T = T_in;
    double rho = rho_in;
    double u = u_in;
    double M_prev = M_in;

    // L_choke is interpolated within the breaking step below. Snapping it
    // to the march grid makes any closure built on it (e.g. the network
    // choke barrier) a staircase in m_dot whose jumps can leave residuals
    // rootless near choke onset.
    for (std::size_t step = 0; step < kFannoMaxSteps && x < L - 1e-14; ++step) {
        if (x + dx > L) {
            dx = L - x;
        }
        // RK4 integration of dp/dx
        // k1
        double k1 = dpdx_fanno(rho, u, f, D, T, X);

        // k2: evaluate at x + dx/2, P + k1*dx/2
        double P2 = P + 0.5 * k1 * dx;
        if (P2 <= 0.0) { sol.choked = true; sol.L_choke = x + 0.5 * dx * P / (P - P2); break; }
        [[maybe_unused]] double T2, u2, rho2;
        T2 = solve_T_from_energy(P2, sol.h0, sol.mdot, A, X, mw_kg, T, u2, rho2);
        double k2 = dpdx_fanno(rho2, u2, f, D, T2, X);

        // k3: evaluate at x + dx/2, P + k2*dx/2
        double P3 = P + 0.5 * k2 * dx;
        if (P3 <= 0.0) { sol.choked = true; sol.L_choke = x + 0.5 * dx * P / (P - P3); break; }
        [[maybe_unused]] double T3, u3, rho3;
        T3 = solve_T_from_energy(P3, sol.h0, sol.mdot, A, X, mw_kg, T, u3, rho3);
        double k3 = dpdx_fanno(rho3, u3, f, D, T3, X);

        // k4: evaluate at x + dx, P + k3*dx
        double P4 = P + k3 * dx;
        if (P4 <= 0.0) { sol.choked = true; sol.L_choke = x + dx * P / (P - P4); break; }
        [[maybe_unused]] double T4, u4, rho4;
        T4 = solve_T_from_energy(P4, sol.h0, sol.mdot, A, X, mw_kg, T, u4, rho4);
        double k4 = dpdx_fanno(rho4, u4, f, D, T4, X);

        // Update P
        double P_new = P + dx * (k1 + 2.0*k2 + 2.0*k3 + k4) / 6.0;

        if (P_new <= 0.0) {
            sol.choked = true;
            sol.L_choke = x + dx * P / (P - P_new);
            break;
        }

        // Update state. Keep the pre-step values: if this step is the one
        // that chokes, the outlet has to be interpolated back to the choke
        // station alongside L_choke (see the choke block below).
        const double P_prev = P;
        const double T_prev = T;
        x += dx;
        P = P_new;
        T = solve_T_from_energy(P, sol.h0, sol.mdot, A, X, mw_kg, T, u, rho);

        // Check for choking (M approaching 1)
        State current;
        current.T = T;
        current.P = P;
        current.set_X(X);
        double a = current.a();
        double M = u / a;

        // Step control on (1 - M^2), the quantity the gradient is singular in.
        const double gap_prev = std::max(1.0 - M_prev * M_prev, 0.0);
        const double gap_now = std::max(1.0 - M * M, 0.0);
        if (dx > dx_min && gap_prev > 0.0 &&
            gap_prev - gap_now > kFannoApproachFraction * gap_prev) {
            P = P_prev;
            T = T_prev;
            solve_T_from_energy(P, sol.h0, sol.mdot, A, X, mw_kg, T, u, rho);
            x -= dx;
            dx *= 0.5;
            continue;
        }

        if (M >= kFannoChokeMach) {
            sol.choked = true;
            double frac = 1.0;
            if (M - M_prev > 1e-12) {
                frac = (kFannoChokeMach - M_prev) / (M - M_prev);
            }
            const double w = std::clamp(frac, 0.0, 1.0);
            sol.L_choke = x - dx * (1.0 - w);
            // The outlet must land on the same station as L_choke. Leaving it
            // at the overshooting step boundary snaps it to the march grid,
            // and a caller differencing P - outlet.P then sees a staircase in
            // m_dot -- the very thing interpolating L_choke avoids. Measured
            // on the network's compressible channel residual: a 22% sawtooth
            // in d(dP)/d(m_dot), which the Jacobian's 1e-6 relative FD step
            // samples at random. See issue #352's sibling in #356.
            P = P_prev + w * (P - P_prev);
            T = T_prev + w * (T - T_prev);
            x = sol.L_choke;
            break;
        }
        M_prev = M;

        // Store profile point
        if (store_profile) {
            FannoStation st;
            st.x   = x;
            st.P   = P;
            st.T   = T;
            st.rho = rho;
            st.u   = u;
            st.M   = M;
            st.h   = h(T, X) / mw_g * 1000.0;
            st.s   = current.s();
            st.f   = f;
            st.Re  = rho * u * D / current.mu();  // mu at the station static T
            sol.profile.push_back(st);
        }

        // Relax back toward the nominal step once clear of the singularity.
        if (gap_now > 0.5 && dx < dx_nominal) {
            dx = std::min(dx * 2.0, dx_nominal);
        }
    }

    if (!sol.choked && x < L - 1e-14) {
        throw std::runtime_error("fanno_channel: the march stopped at x = " +
                                 std::to_string(x) + " m of L = " + std::to_string(L) +
                                 " m (step budget kFannoMaxSteps exhausted)");
    }
    // Set outlet state
    sol.outlet.T = T;
    sol.outlet.P = P;
    sol.outlet.set_X(X);

    return sol;
}

FannoSolution fanno_channel(
    const State& inlet, double u_in,
    double L, double D, double f,
    std::size_t n_steps,
    bool store_profile)
{
    return fanno_channel(inlet.T, inlet.P, u_in, L, D, f, inlet.X, n_steps, store_profile);
}

// Helper: compute local friction factor from local state
static double local_friction(double T, double P, double u, double D,
                             double roughness, const std::vector<double>& X,
                             const std::string& correlation, double f_multiplier)
{
    State s;
    s.T = T; s.P = P; s.set_X(X);
    const double Re_local = s.rho() * u * D / s.mu();
    const double e_D = (D > 0.0) ? roughness / D : 0.0;
    double f = 0.0;
    if (correlation == "haaland")   f = friction_haaland(Re_local, e_D);
    else if (correlation == "serghides") f = friction_serghides(Re_local, e_D);
    else if (correlation == "colebrook") f = friction_colebrook(Re_local, e_D);
    else throw std::invalid_argument(
        "fanno_channel_rough: unknown correlation '" + correlation + "'. "
        "Valid options: 'haaland', 'serghides', 'colebrook'");
    return f * f_multiplier;
}

FannoSolution fanno_channel_rough(
    double T_in, double P_in, double u_in,
    double L, double D, double roughness,
    const std::vector<double>& X,
    const std::string& correlation,
    double f_multiplier,
    std::size_t n_steps,
    bool store_profile)
{
    // Robustness clamping
    T_in = std::max(T_in, thermo::T_FLOOR);  // a probe's input floor
    P_in = std::max(P_in, thermo::P_FLOOR);

    if (!validation::is_finite_positive(L))
        throw std::invalid_argument("fanno_channel_rough: L must be positive");
    if (!validation::is_finite_positive(D))
        throw std::invalid_argument("fanno_channel_rough: D must be positive");
    if (!validation::is_finite_nonnegative(roughness))
        throw std::invalid_argument("fanno_channel_rough: roughness must be non-negative");
    if (n_steps == 0)
        throw std::invalid_argument("fanno_channel_rough: n_steps must be positive");

    FannoSolution sol;
    sol.L = L;
    sol.D = D;
    sol.f = 0.0;  // not a constant-f solve; f_avg set at end

    // Inlet state
    sol.inlet.T = T_in;
    sol.inlet.P = P_in;
    sol.inlet.set_X(X);
    const double mw_g  = sol.inlet.mw();       // g/mol
    const double mw_kg = mw_g / 1000.0;        // kg/mol
    const double A     = M_PI * D * D / 4.0;   // m^2

    const double rho_in = sol.inlet.rho();
    sol.mdot = rho_in * u_in * A;

    const double h_in_mol  = h(T_in, X);
    const double h_in_mass = h_in_mol / mw_g * 1000.0;
    sol.h0 = h_in_mass + 0.5 * u_in * u_in;

    const double a_in = sol.inlet.a();
    const double M_in = u_in / a_in;

    if (M_in >= 1.0) {
        // Relaxing this to allow solver recovery during iteration.
        // Return a choked result starting from nearly sonic conditions.
        sol.choked = true;
        sol.outlet = sol.inlet;
        sol.outlet.set_TP(sol.inlet.T, sol.inlet.P); // effectively stalled
        return sol;
    }

    sol.Re_in = reynolds(T_in, P_in, X, u_in, D);

    // Compute inlet friction factor
    const double f_in = local_friction(T_in, P_in, u_in, D, roughness, X, correlation, f_multiplier);

    if (store_profile) {
        FannoStation st;
        st.x   = 0.0;
        st.P   = P_in;
        st.T   = T_in;
        st.rho = rho_in;
        st.u   = u_in;
        st.M   = M_in;
        st.h   = h_in_mass;
        st.s   = sol.inlet.s();
        st.f   = f_in;
        st.Re  = sol.Re_in;
        sol.profile.push_back(st);
    }

    // Adaptive step. n_steps sets the NOMINAL step; the march halves it
    // whenever a trial step would close more than kFannoApproachFraction of
    // the remaining distance to sonic. The gradient is singular at M = 1, so a
    // fixed step that is ample over most of a duct is useless in the last part
    // of one that chokes -- and refining everywhere would charge every duct
    // for a case most never reach. See issue #363.
    const double dx_nominal = L / static_cast<double>(n_steps);
    const double dx_min = dx_nominal * kFannoMinStepFraction;
    double dx  = dx_nominal;
    double x   = 0.0;
    double P   = P_in;
    double T   = T_in;
    double rho = rho_in;
    double u   = u_in;
    double f_weighted = 0.0;  // length-weighted, since steps now vary
    double f_len = 0.0;
    double M_prev = M_in;

    // L_choke is interpolated within the breaking step below (see the
    // constant-f overload for why grid-snapped L_choke is harmful).
    for (std::size_t step = 0; step < kFannoMaxSteps && x < L - 1e-14; ++step) {
        if (x + dx > L) {
            dx = L - x;
        }
        // k1: local f at current state
        const double f1 = local_friction(T, P, u, D, roughness, X, correlation, f_multiplier);
        const double k1 = dpdx_fanno(rho, u, f1, D, T, X);

        // k2
        const double P2 = P + 0.5 * k1 * dx;
        if (P2 <= 0.0) { sol.choked = true; sol.L_choke = x + 0.5 * dx * P / (P - P2); break; }
        double T2, u2, rho2;
        T2 = solve_T_from_energy(P2, sol.h0, sol.mdot, A, X, mw_kg, T, u2, rho2);
        const double f2 = local_friction(T2, P2, u2, D, roughness, X, correlation, f_multiplier);
        const double k2 = dpdx_fanno(rho2, u2, f2, D, T2, X);

        // k3
        const double P3 = P + 0.5 * k2 * dx;
        if (P3 <= 0.0) { sol.choked = true; sol.L_choke = x + 0.5 * dx * P / (P - P3); break; }
        double T3, u3, rho3;
        T3 = solve_T_from_energy(P3, sol.h0, sol.mdot, A, X, mw_kg, T, u3, rho3);
        const double f3 = local_friction(T3, P3, u3, D, roughness, X, correlation, f_multiplier);
        const double k3 = dpdx_fanno(rho3, u3, f3, D, T3, X);

        // k4
        const double P4 = P + k3 * dx;
        if (P4 <= 0.0) { sol.choked = true; sol.L_choke = x + dx * P / (P - P4); break; }
        double T4, u4, rho4;
        T4 = solve_T_from_energy(P4, sol.h0, sol.mdot, A, X, mw_kg, T, u4, rho4);
        const double f4 = local_friction(T4, P4, u4, D, roughness, X, correlation, f_multiplier);
        const double k4 = dpdx_fanno(rho4, u4, f4, D, T4, X);

        const double P_new = P + dx * (k1 + 2.0*k2 + 2.0*k3 + k4) / 6.0;
        if (P_new <= 0.0) { sol.choked = true; sol.L_choke = x + dx * P / (P - P_new); break; }

        // Keep the pre-step values: if this step is the one that chokes, the
        // outlet has to be interpolated back to the choke station alongside
        // L_choke (see the choke block below).
        const double P_prev = P;
        const double T_prev = T;
        x += dx;
        P = P_new;
        T = solve_T_from_energy(P, sol.h0, sol.mdot, A, X, mw_kg, T, u, rho);

        // RK4-weighted local f for this step, length-weighted into the mean.
        const double f_step = (f1 + 2.0*f2 + 2.0*f3 + f4) / 6.0;

        State current;
        current.T = T; current.P = P; current.set_X(X);
        const double a = current.a();
        const double M = u / a;

        // Step control: reject and refine when this step closed too much of
        // the remaining distance to sonic. Measured on (1 - M^2), which is the
        // quantity the gradient is singular in.
        const double gap_prev = std::max(1.0 - M_prev * M_prev, 0.0);
        const double gap_now = std::max(1.0 - M * M, 0.0);
        if (dx > dx_min && gap_prev > 0.0 &&
            gap_prev - gap_now > kFannoApproachFraction * gap_prev) {
            // Undo and retry at half the step.
            P = P_prev;
            T = T_prev;
            solve_T_from_energy(P, sol.h0, sol.mdot, A, X, mw_kg, T, u, rho);
            x -= dx;
            dx *= 0.5;
            continue;
        }

        f_weighted += f_step * dx;
        f_len += dx;

        if (M >= kFannoChokeMach) {
            sol.choked = true;
            double frac = 1.0;
            if (M - M_prev > 1e-12) {
                frac = (kFannoChokeMach - M_prev) / (M - M_prev);
            }
            const double w = std::clamp(frac, 0.0, 1.0);
            sol.L_choke = x - dx * (1.0 - w);
            // Same reason as the constant-f march above: the outlet has to
            // land on the choke station, not the overshooting step boundary.
            // This is the variant the network's compressible channel residual
            // calls, so the staircase landed straight in Newton's Jacobian.
            P = P_prev + w * (P - P_prev);
            T = T_prev + w * (T - T_prev);
            x = sol.L_choke;
            break;
        }
        M_prev = M;

        if (store_profile) {
            FannoStation st;
            st.x   = x;
            st.P   = P;
            st.T   = T;
            st.rho = rho;
            st.u   = u;
            st.M   = M;
            st.h   = h(T, X) / mw_g * 1000.0;
            st.s   = current.s();
            st.f   = local_friction(T, P, u, D, roughness, X, correlation, f_multiplier);
            st.Re  = rho * u * D / current.mu();
            sol.profile.push_back(st);
        }

        // Relax back toward the nominal step once clear of the singularity,
        // so a duct that merely passes through a fast region does not finish
        // it at the refined step.
        if (gap_now > 0.5 && dx < dx_nominal) {
            dx = std::min(dx * 2.0, dx_nominal);
        }
    }
    if (!sol.choked && x < L - 1e-14) {
        throw std::runtime_error("fanno_channel_rough: the march stopped at x = " +
                                 std::to_string(x) + " m of L = " + std::to_string(L) +
                                 " m (step budget kFannoMaxSteps exhausted)");
    }

    sol.outlet.T = T;
    sol.outlet.P = P;
    sol.outlet.set_X(X);

    // Length-weighted mean: steps vary now, so a count-weighted average would
    // over-represent the refined steps near choking.
    sol.f_avg = (f_len > 0.0) ? f_weighted / f_len : f_in;

    return sol;
}

FannoSolution fanno_channel_rough(
    const State& inlet, double u_in,
    double L, double D, double roughness,
    const std::string& correlation,
    double f_multiplier,
    std::size_t n_steps,
    bool store_profile)
{
    return fanno_channel_rough(inlet.T, inlet.P, u_in, L, D, roughness,
                               inlet.X, correlation, f_multiplier, n_steps, store_profile);
}

double fanno_max_length(
    double T_in, double P_in, double u_in,
    double D, double f,
    const std::vector<double>& X,
    [[maybe_unused]] double tol, [[maybe_unused]] std::size_t max_iter)
{
    if (!(T_in > 0.0) || !(P_in > 0.0)) {
        throw std::invalid_argument("fanno_max_length: T_in and P_in must be positive");
    }
    if (!(u_in > 0.0)) {
        throw std::invalid_argument("fanno_max_length: u_in must be positive (L* is infinite at rest)");
    }
    if (!(D > 0.0)) {
        throw std::invalid_argument("fanno_max_length: D must be positive");
    }
    if (!(f > 0.0)) {
        throw std::invalid_argument("fanno_max_length: f must be positive (L* is infinite without friction)");
    }

    const double M_in = mach_number(u_in, T_in, X);
    if (M_in >= 1.0) {
        return 0.0;  // Already choked
    }

    // L* by the Mach quadrature of fanno_mach.h, at the inlet's mass flux and
    // stagnation temperature: the same adiabatic, constant-Darcy-f,
    // thermally perfect Fanno flow fanno_channel marches, integrated in M up
    // to M = 1 exactly. This used to bisect fanno_channel on "choked or
    // M_out > 0.99"; the march itself declares choking at kFannoChokeMach, so
    // the answer was the length to M ~ 0.99, short of L* by a (1 - M)^2-like
    // tail: -0.8% at M_in = 0.9 and -24.5% at M_in = 0.98 (Ar, against the
    // closed form). tol and max_iter are kept for the signature only.
    const double G = density(T_in, P_in, X) * u_in;
    const double Tt = Tt_from_static_v(T_in, u_in, X);
    return fanno_length_between(G, Tt, M_in, 1.0, X, D, 0.0, "fixed", f);
}

// -------------------------------------------------------------
// Quasi-1D nozzle flow implementation
// -------------------------------------------------------------

namespace {

// Find throat (minimum area) location
double find_throat_x(const AreaFunction& area_func, double x_start, double x_end,
                     std::size_t n_search = 1000) {
    double dx = (x_end - x_start) / static_cast<double>(n_search);
    double x_min = x_start;
    double A_min = area_func(x_start);

    for (double x = x_start + dx; x <= x_end; x += dx) {
        double A = area_func(x);
        if (A < A_min) {
            A_min = A;
            x_min = x;
        }
    }
    return x_min;
}

// Linear interpolation for area from (x, A) pairs
double interpolate_area(const std::vector<std::pair<double, double>>& profile, double x) {
    if (profile.empty()) return 0.0;
    if (profile.size() == 1) return profile[0].second;

    // Find bracketing points
    if (x <= profile.front().first) return profile.front().second;
    if (x >= profile.back().first) return profile.back().second;

    for (std::size_t i = 0; i + 1 < profile.size(); ++i) {
        if (x >= profile[i].first && x <= profile[i + 1].first) {
            double t = (x - profile[i].first) / (profile[i + 1].first - profile[i].first);
            return profile[i].second + t * (profile[i + 1].second - profile[i].second);
        }
    }
    return profile.back().second;
}

// Evaluate polynomial A(x) = a0 + a1*x + a2*x^2 + ...
double eval_poly_area(const std::vector<double>& coeffs, double x) {
    double result = 0.0;
    double x_pow = 1.0;
    for (double c : coeffs) {
        result += c * x_pow;
        x_pow *= x;
    }
    return result;
}

// Cosine interpolation for smooth C-D nozzle
double cd_nozzle_area(double x, double A_inlet, double A_throat, double A_exit,
                      double x_throat, double x_exit) {
    if (x <= 0.0) return A_inlet;
    if (x >= x_exit) return A_exit;

    if (x <= x_throat) {
        // Converging section: smooth from A_inlet to A_throat
        double t = x / x_throat;
        double s = 0.5 * (1.0 - std::cos(M_PI * t));  // 0 to 1 smoothly
        return A_inlet + s * (A_throat - A_inlet);
    } else {
        // Diverging section: smooth from A_throat to A_exit
        double t = (x - x_throat) / (x_exit - x_throat);
        double s = 0.5 * (1.0 - std::cos(M_PI * t));
        return A_throat + s * (A_exit - A_throat);
    }
}

}  // namespace

NozzleSolution nozzle_quasi1d(
    double Tt, double Pt, double P_exit,
    const AreaFunction& area_func,
    double x_start, double x_end,
    const std::vector<double>& X,
    std::size_t n_stations,
    double tol, std::size_t max_iter)
{
    // Validate inputs
    if (!validation::is_finite_positive(Tt)) {
        throw std::invalid_argument("nozzle_quasi1d: Tt must be positive");
    }
    if (!validation::is_finite_positive(Pt)) {
        throw std::invalid_argument("nozzle_quasi1d: Pt must be positive");
    }
    if (!(P_exit < Pt)) {
        throw std::invalid_argument("nozzle_quasi1d: P_exit must be less than Pt");
    }
    // Clamp near-zero P_exit (e.g. vacuum) to a small positive floor so the
    // isentropic marcher can compute a finite Mach number.  The floor is
    // 1e-6 * Pt which corresponds to M >> 1 and is well outside the range of
    // any real nozzle; callers should pass a physically meaningful P_exit.
    if (P_exit <= 0.0) {
        P_exit = 1.0e-6 * Pt;
    }
    if (n_stations < 2) {
        throw std::invalid_argument("nozzle_quasi1d: n_stations must be >= 2");
    }

    NozzleSolution sol;
    sol.Tt = Tt;
    sol.Pt = Pt;

    // Stagnation state
    State stag;
    stag.T = Tt;
    stag.P = Pt;
    stag.set_X(X);
    double mw_g = stag.mw();  // g/mol
    double mw_kg = mw_g / 1000.0;  // kg/mol

    // Stagnation enthalpy [J/kg]
    sol.h0 = stag.h();

    // Find throat location
    double x_throat = find_throat_x(area_func, x_start, x_end);
    sol.x_throat = x_throat;
    sol.A_throat = area_func(x_throat);

    // Determine if flow is choked by checking critical pressure ratio
    double P_crit_ratio = critical_pressure_ratio(Tt, Pt, X, tol, max_iter);
    double P_crit = P_crit_ratio * Pt;
    sol.choked = (P_exit <= P_crit);

    // Compute mass flow rate
    // For choked flow: mdot determined by throat conditions
    // For subsonic: mdot determined by exit conditions
    [[maybe_unused]] double A_inlet = area_func(x_start);
    double A_exit = area_func(x_end);

    if (sol.choked) {
        // Choked: mass flux at throat is maximum
        double G_throat = mass_flux_isentropic(Tt, Pt, P_crit, X, tol, max_iter);
        sol.mdot = G_throat * sol.A_throat;
    } else {
        // Subsonic throughout: use exit conditions
        double G_exit = mass_flux_isentropic(Tt, Pt, P_exit, X, tol, max_iter);
        sol.mdot = G_exit * A_exit;
    }

    // March along nozzle
    double dx = (x_end - x_start) / static_cast<double>(n_stations - 1);

    // Precompute ideal-gas (constant gamma) solution to get correct branch
    // This gives M_IG(x) that is intrinsically on the correct branch
    double gamma = stag.gamma();  // Use gamma at stagnation
    double A_star = sol.A_throat;
    double gp1 = gamma + 1.0;
    double gm1 = gamma - 1.0;
    double exp_val = gp1 / (2.0 * gm1);

    // For subsonic flow, compute effective A* from exit conditions
    // A/A* = (1/M) * [(2/(gamma+1)) * (1 + (gamma-1)/2 * M^2)]^((gamma+1)/(2*(gamma-1)))
    double A_star_eff = A_star;
    if (!sol.choked) {
        // For subsonic flow, find M_exit from pressure ratio, then compute A*_eff
        double P_ratio = P_exit / Pt;
        // P/Pt = (1 + (gamma-1)/2 * M^2)^(-gamma/(gamma-1))
        // Solve for M_exit
        double M_exit = std::sqrt(2.0 / gm1 * (std::pow(P_ratio, -gm1 / gamma) - 1.0));
        if (M_exit > 0.99) M_exit = 0.99;  // Keep subsonic
        // A_exit / A*_eff = f(M_exit)
        double term_exit = 1.0 + 0.5 * gm1 * M_exit * M_exit;
        double A_ratio_exit = (1.0 / M_exit) * std::pow(2.0 / gp1 * term_exit, exp_val);
        A_star_eff = A_exit / A_ratio_exit;
    }

    // Precompute ideal-gas Mach profile
    std::vector<double> M_ideal(n_stations);
    for (std::size_t i = 0; i < n_stations; ++i) {
        double x = x_start + static_cast<double>(i) * dx;
        double A = area_func(x);
        double A_ratio = A / A_star_eff;

        // Solve area-Mach relation using Newton iteration
        bool want_supersonic = sol.choked && (x > x_throat);
        double M = want_supersonic ? 2.0 : 0.3;  // Initial guess

        for (int iter = 0; iter < 50; ++iter) {
            double M2 = M * M;
            double term = 1.0 + 0.5 * gm1 * M2;
            double A_ratio_calc = (1.0 / M) * std::pow(2.0 / gp1 * term, exp_val);
            double f = A_ratio_calc - A_ratio;

            // Derivative: d(A/A*)/dM
            double dterm_dM = gm1 * M;
            double dA_dM = -A_ratio_calc / M + (1.0 / M) * exp_val * std::pow(2.0 / gp1 * term, exp_val - 1.0) * (2.0 / gp1) * dterm_dM;

            if (std::abs(dA_dM) < 1e-30) break;
            double dM = -f / dA_dM;

            // Limit step and keep M positive
            double max_step = want_supersonic ? 0.5 * M : 0.3 * M;
            if (std::abs(dM) > max_step) dM = (dM > 0) ? max_step : -max_step;
            M += dM;
            if (M < 0.001) M = 0.001;
            if (!want_supersonic && M > 0.999) M = 0.999;  // Keep subsonic
            if (M > 10.0) M = 10.0;

            if (std::abs(f) < 1e-10) break;
        }
        M_ideal[i] = M;
    }

    // Stagnation entropy for isentropic solver
    double s0 = stag.s();

    sol.profile.reserve(n_stations);

    for (std::size_t i = 0; i < n_stations; ++i) {
        double x = x_start + static_cast<double>(i) * dx;
        double A = area_func(x);

        // Use ideal-gas Mach to determine branch and as constraint
        double M_guess = M_ideal[i];

        // Compute initial guess for T and P from ideal-gas relations
        // T/Tt = 1 / (1 + (gamma-1)/2 * M^2)
        // P/Pt = (T/Tt)^(gamma/(gamma-1))
        double T_ratio = 1.0 / (1.0 + 0.5 * gm1 * M_guess * M_guess);
        double T_guess = Tt * T_ratio;
        double P_guess = Pt * std::pow(T_ratio, gamma / gm1);

        // Solve (T, P) using Newton iteration with constraints:
        //   1. Isentropic: s(T, P) = s0
        //   2. Energy with fixed M: h(T) + 0.5*(M_guess*a(T,P))^2 = h0
        // This keeps sub/sup branches cleanly separated
        double T = T_guess;
        double P = P_guess;

        for (std::size_t iter = 0; iter < max_iter; ++iter) {
            // Current thermodynamic state (mass basis)
            double h_mass_val = h_mass(T, X);
            double cp_mass_val = cp_mass(T, X);
            double cv_mass_val = cv_mass(T, X);
            double gamma_local = cp_mass_val / cv_mass_val;
            double R_specific = R_GAS / mw_kg;  // J/(kg*K)

            // Speed of sound: a^2 = gamma * R_specific * T
            double a2 = gamma_local * R_specific * T;
            double a = std::sqrt(a2);

            // Velocity from M_guess: u = M_guess * a
            double u = M_guess * a;

            // Kinetic energy per unit mass [J/kg]
            double ke_mass = 0.5 * u * u;

            // Entropy (mass basis)
            double s_curr = s_mass(T, X, P);

            // Residuals (all mass basis)
            double f1 = s_curr - s0;  // Entropy error [J/(kg*K)]
            double f2 = h_mass_val + ke_mass - sol.h0;  // Energy error [J/kg]

            if (std::abs(f1) < tol * std::abs(s0) && std::abs(f2) < tol * sol.h0) break;

            // Jacobian: df/d(T, P)
            // df1/dT = cp_mass/T, df1/dP = -R_specific/P
            double df1_dT = cp_mass_val / T;
            double df1_dP = -R_specific / P;

            // df2/dT = dh_mass/dT + d(ke_mass)/dT
            // dh_mass/dT = cp_mass
            // d(ke_mass)/dT = u * du/dT = u * M_guess * da/dT
            // da/dT = a / (2*T) * (1 + T/gamma * dgamma/dT) ~= a / (2*T) for slowly varying gamma
            double da_dT = a / (2.0 * T);
            double du_dT = M_guess * da_dT;
            double df2_dT = cp_mass_val + u * du_dT;

            // df2/dP = 0 (h and a don't depend on P for ideal gas)
            [[maybe_unused]] double df2_dP = 0.0;

            // Solve 2x2 system: J * [dT, dP]^T = -[f1, f2]^T
            // Since df2_dP ~= 0, solve sequentially:
            // dT = -f2 / df2_dT (from energy)
            // dP from entropy: df1_dT * dT + df1_dP * dP = -f1
            double dT = (std::abs(df2_dT) > 1e-30) ? -f2 / df2_dT : 0.0;
            double dP = (std::abs(df1_dP) > 1e-30) ? (-f1 - df1_dT * dT) / df1_dP : 0.0;

            // Limit step size
            if (std::abs(dT) > 0.1 * T) dT = (dT > 0) ? 0.1 * T : -0.1 * T;
            if (std::abs(dP) > 0.2 * P) dP = (dP > 0) ? 0.2 * P : -0.2 * P;

            T += dT;
            P += dP;

            // Keep in range: positive (the gas is ideal to 0 K) and below Tt
            T = std::clamp(T, thermo::T_FLOOR, Tt);
            P = std::clamp(P, 100.0, Pt);
        }

        // Final state computation
        double cp_mol = cp(T, X);
        double cv_mol = cv(T, X);
        double gamma_local = cp_mol / cv_mol;
        double a = std::sqrt(gamma_local * R_GAS * T / mw_kg);
        double u = M_guess * a;
        double rho = std::max(P, thermo::P_FLOOR) * mw_kg / (R_GAS * T);

        // Store state and compute final Mach
        State st;
        st.T = T;
        st.P = P;
        st.set_X(X);
        double M = M_guess;  // M is fixed by the ideal-gas solution

        // Store station
        NozzleStation station;
        station.x = x;
        station.A = A;
        station.P = P;
        station.T = T;
        station.rho = rho;
        station.u = u;
        station.M = M;
        station.h = h(T, X) / mw_g * 1000.0;
        sol.profile.push_back(station);

        // Store inlet/outlet
        if (i == 0) {
            sol.inlet = st;
        }
        if (i == n_stations - 1) {
            sol.outlet = st;
        }
    }

    // Update mdot from actual computed profile (use throat or average)
    if (!sol.profile.empty()) {
        // Find station closest to throat and use its mass flux
        double min_dist = std::abs(sol.profile[0].x - x_throat);
        std::size_t throat_idx = 0;
        for (std::size_t i = 1; i < sol.profile.size(); ++i) {
            double dist = std::abs(sol.profile[i].x - x_throat);
            if (dist < min_dist) {
                min_dist = dist;
                throat_idx = i;
            }
        }
        const auto& throat_st = sol.profile[throat_idx];
        sol.mdot = throat_st.rho * throat_st.u * throat_st.A;
    }

    return sol;
}

NozzleSolution nozzle_quasi1d(
    double Tt, double Pt, double P_exit,
    const std::vector<std::pair<double, double>>& area_profile,
    const std::vector<double>& X,
    std::size_t n_stations,
    double tol, std::size_t max_iter)
{
    if (area_profile.size() < 2) {
        throw std::invalid_argument("nozzle_quasi1d: area_profile must have at least 2 points");
    }

    double x_start = area_profile.front().first;
    double x_end = area_profile.back().first;

    auto area_func = [&area_profile](double x) {
        return interpolate_area(area_profile, x);
    };

    return nozzle_quasi1d(Tt, Pt, P_exit, area_func, x_start, x_end, X, n_stations, tol, max_iter);
}

NozzleSolution nozzle_quasi1d_poly(
    double Tt, double Pt, double P_exit,
    const std::vector<double>& area_coeffs,
    double x_start, double x_end,
    const std::vector<double>& X,
    std::size_t n_stations,
    double tol, std::size_t max_iter)
{
    if (area_coeffs.empty()) {
        throw std::invalid_argument("nozzle_quasi1d_poly: area_coeffs must not be empty");
    }

    auto area_func = [&area_coeffs](double x) {
        return eval_poly_area(area_coeffs, x);
    };

    return nozzle_quasi1d(Tt, Pt, P_exit, area_func, x_start, x_end, X, n_stations, tol, max_iter);
}

NozzleSolution nozzle_cd(
    double Tt, double Pt, double P_exit,
    double A_inlet, double A_throat, double A_exit,
    double x_throat, double x_exit,
    const std::vector<double>& X,
    std::size_t n_stations,
    double tol, std::size_t max_iter)
{
    if (!validation::is_finite_positive(A_inlet) || !validation::is_finite_positive(A_throat) || !validation::is_finite_positive(A_exit)) {
        throw std::invalid_argument("nozzle_cd: all areas must be positive");
    }
    if (A_throat >= A_inlet || A_throat >= A_exit) {
        throw std::invalid_argument("nozzle_cd: A_throat must be smaller than A_inlet and A_exit");
    }
    if (!validation::is_finite_positive(x_throat) || !(x_exit > x_throat) || !validation::is_finite(x_exit)) {
        throw std::invalid_argument("nozzle_cd: must have 0 < x_throat < x_exit");
    }

    auto area_func = [=](double x) {
        return cd_nozzle_area(x, A_inlet, A_throat, A_exit, x_throat, x_exit);
    };

    return nozzle_quasi1d(Tt, Pt, P_exit, area_func, 0.0, x_exit, X, n_stations, tol, max_iter);
}

// -------------------------------------------------------------
// Rocket nozzle thrust
// -------------------------------------------------------------

constexpr double G0 = 9.80665;  // Standard gravity [m/s^2]

ThrustResult nozzle_thrust(const NozzleSolution& sol, double P_amb)
{
    ThrustResult result;

    if (sol.profile.empty()) {
        throw std::invalid_argument("nozzle_thrust: empty nozzle solution");
    }

    // Get exit conditions from last station
    const NozzleStation& exit = sol.profile.back();

    result.mdot = sol.mdot;
    result.u_exit = exit.u;
    result.P_exit = exit.P;

    // Exit area
    double A_exit = exit.A;

    // Thrust: F = mdot * u_e + (P_e - P_amb) * A_e
    double momentum_thrust = sol.mdot * exit.u;
    double pressure_thrust = (exit.P - P_amb) * A_exit;
    result.thrust = momentum_thrust + pressure_thrust;

    // Specific impulse: Isp = F / (mdot * g0)
    if (sol.mdot > 0.0) {
        result.specific_impulse = result.thrust / (sol.mdot * G0);
    }

    // Thrust coefficient: C_F = F / (Pt * A_throat)
    if (sol.Pt > 0.0 && sol.A_throat > 0.0) {
        result.thrust_coefficient = result.thrust / (sol.Pt * sol.A_throat);
    }

    return result;
}

ThrustResult nozzle_thrust(
    double Tt, double Pt, double P_design, double P_amb,
    double A_inlet, double A_throat, double A_exit,
    double x_throat, double x_exit,
    const std::vector<double>& X,
    std::size_t n_stations,
    double tol, std::size_t max_iter)
{
    // P_design drives the nozzle Mach profile (must be > 0).
    // P_amb is used only in the thrust equation and may be 0 for vacuum.
    NozzleSolution sol = nozzle_cd(Tt, Pt, P_design, A_inlet, A_throat, A_exit,
                                    x_throat, x_exit, X, n_stations, tol, max_iter);
    return nozzle_thrust(sol, P_amb);
}
} // namespace combaero
