#ifndef COMPRESSIBLE_H
#define COMPRESSIBLE_H

#include "state.h"
#include <vector>
#include <cstddef>
#include <functional>
#include <string>
#include <utility>

// -------------------------------------------------------------
// Compressible flow for ideal gas with variable cp(T)
// -------------------------------------------------------------
// Uses ideal gas equation of state (PV = nRT) with temperature-dependent
// thermodynamic properties (cp, h, s) from NASA polynomial fits.
// This is sometimes called "thermally perfect" gas modeling.
//
// Includes:
// - Isentropic nozzle flow (solved numerically since gamma varies with T)
// - Quasi-1D nozzle flow with variable area A(x)
// - Fanno flow (adiabatic channel flow with friction)

// -------------------------------------------------------------
// Compressible flow solution
// -------------------------------------------------------------

namespace combaero {

// Result of a compressible flow calculation
struct CompressibleFlowSolution {
    // Stagnation state at (Tt, Pt). This is the one place in CombAero where
    // a State struct holds total rather than static conditions.
    // stagnation.h() returns h(Tt) = stagnation enthalpy [J/kg].
    State stagnation;    // Stagnation state (Tt, Pt, h0, s0, ...)
    State outlet;        // Outlet static state (T, P, rho, h, s, a)
                         // For heat transfer at high Mach: use T_adiabatic_wall()
                         // from stagnation.h, not outlet.T, as the hot-side
                         // driving temperature in htc_circular_channel() /
                         // cooled_wall_heat_flux()
    double v = 0.0;      // Outlet velocity [m/s]
    double M = 0.0;      // Outlet Mach number [-]
    double mdot = 0.0;   // Mass flow rate [kg/s]
    bool choked = false; // True if flow is choked (M = 1 at throat)
};

// -------------------------------------------------------------
// Forward problem: given geometry and pressures, find mass flow
// -------------------------------------------------------------

// Isentropic nozzle flow: given stagnation conditions, back pressure, and
// effective flow area (A * Cd), compute mass flow and outlet state.
//
// Tt      : stagnation temperature [K]
// Pt      : stagnation pressure [Pa]
// P_back  : back pressure [Pa]
// A_eff   : effective flow area [m^2] (= A * Cd)
// X       : mole fractions
// tol     : convergence tolerance (default: 1e-8)
// max_iter: maximum iterations (default: 50)
//
// Returns CompressibleFlowSolution with outlet state at throat/exit.
// If P_back <= P_critical, flow is choked and outlet is at sonic conditions.
CompressibleFlowSolution nozzle_flow(
    double Tt, double Pt, double P_back, double A_eff,
    const std::vector<double>& X,
    double tol = 1e-8, std::size_t max_iter = 50);

// -------------------------------------------------------------
// Inverse problems: solve for unknown given mass flow
// -------------------------------------------------------------

// Find effective area for given mass flow rate (any mdot_target > 0 is
// reachable: above choke the area just carries the choked flux).
// Throws std::invalid_argument for non-positive Tt, Pt, P_back or
// mdot_target, std::runtime_error when P_back >= Pt (no forward flow).
double solve_A_eff_from_mdot(
    double Tt, double Pt, double P_back, double mdot_target,
    const std::vector<double>& X,
    double tol = 1e-8, std::size_t max_iter = 50);

// Find back pressure for given mass flow rate.
// Returns the subsonic solution (P_back > P_critical), P_critical itself at
// the choked flow. Throws std::runtime_error if mdot_target exceeds the
// choked mass flow, std::invalid_argument for non-positive Tt, Pt, A_eff or
// mdot_target.
double solve_P_back_from_mdot(
    double Tt, double Pt, double A_eff, double mdot_target,
    const std::vector<double>& X,
    double tol = 1e-8, std::size_t max_iter = 50);

// Find stagnation pressure for given mass flow rate (root in (P_back, inf)).
// Throws std::invalid_argument for non-positive Tt, P_back, A_eff or
// mdot_target, std::runtime_error if no Pt up to 1e14 P_back reaches it.
double solve_Pt_from_mdot(
    double Tt, double P_back, double A_eff, double mdot_target,
    const std::vector<double>& X,
    double tol = 1e-8, std::size_t max_iter = 50);

// -------------------------------------------------------------
// Utility functions
// -------------------------------------------------------------

// Compute critical (sonic) pressure ratio P*/Pt for given stagnation state.
// Uses isentropic expansion to find where M = 1.
double critical_pressure_ratio(
    double Tt, double Pt, const std::vector<double>& X,
    double tol = 1e-8, std::size_t max_iter = 50);

// Compute Mach number from pressure ratio P/Pt (isentropic).
double mach_from_pressure_ratio(
    double Tt, double Pt, double P,
    const std::vector<double>& X,
    double tol = 1e-8, std::size_t max_iter = 50);

// Compute mass flux G = rho * v [kg/(m^2*s)] at given pressure for isentropic
// expansion from stagnation conditions.
double mass_flux_isentropic(
    double Tt, double Pt, double P,
    const std::vector<double>& X,
    double tol = 1e-8, std::size_t max_iter = 50);

// -------------------------------------------------------------
// Quasi-1D nozzle flow with variable area A(x)
// -------------------------------------------------------------
// Solves quasi-1D compressible flow through a nozzle with area variation:
//   - Mass: mdot = rho * u * A(x) = const
//   - Energy: h + u^2/2 = h0 (adiabatic)
//   - Momentum: dp/dx + rho*u*du/dx = 0 (frictionless) or with loss model
//
// Marches along x, solving 2x2 nonlinear system (T, P) at each station
// using Newton iteration with analytic derivatives from thermo backend.

// Function type for area distribution A(x)
// x: axial position [m], returns area [m^2]
using AreaFunction = std::function<double(double)>;

// Station data for quasi-1D nozzle flow
struct NozzleStation {
    double x = 0.0;      // Axial position [m]
    double A = 0.0;      // Area [m^2]
    double P = 0.0;      // Static pressure [Pa]
    double T = 0.0;      // Static temperature [K]
    double rho = 0.0;    // Density [kg/m^3]
    double u = 0.0;      // Velocity [m/s]
    double M = 0.0;      // Mach number [-]
    double h = 0.0;      // Specific enthalpy [J/kg]
};

// Result of quasi-1D nozzle calculation
struct NozzleSolution {
    State inlet;                         // Inlet thermodynamic state
    State outlet;                        // Outlet thermodynamic state
    double mdot = 0.0;                   // Mass flow rate [kg/s]
    double h0 = 0.0;                     // Stagnation enthalpy [J/kg]
    double Tt = 0.0;                     // Stagnation temperature [K]
    double Pt = 0.0;                     // Stagnation pressure [Pa]
    bool choked = false;                 // True if throat is sonic
    double x_throat = 0.0;               // Throat position [m]
    double A_throat = 0.0;               // Throat area [m^2]
    std::vector<NozzleStation> profile;  // Axial profile
};

// Solve quasi-1D nozzle flow with given area distribution.
//
// Inputs:
//   Tt, Pt    : Stagnation conditions [K, Pa]
//   P_exit    : Exit static pressure [Pa] (determines if subsonic/supersonic)
//   area_func : Function A(x) returning area [m^2] at position x [m]
//   x_start   : Start position [m]
//   x_end     : End position [m]
//   X         : Mole fractions [-]
//   n_stations: Number of axial stations (default: 100)
//
// Returns NozzleSolution with axial profile.
// For subsonic flow throughout, P decreases then increases.
// For choked flow, throat is sonic (M=1) at minimum area.
NozzleSolution nozzle_quasi1d(
    double Tt, double Pt, double P_exit,
    const AreaFunction& area_func,
    double x_start, double x_end,
    const std::vector<double>& X,
    std::size_t n_stations = 100,
    double tol = 1e-8, std::size_t max_iter = 50);

// Convenience: solve with area given as vector of (x, A) pairs
// Linearly interpolates between points.
NozzleSolution nozzle_quasi1d(
    double Tt, double Pt, double P_exit,
    const std::vector<std::pair<double, double>>& area_profile,  // (x, A) pairs
    const std::vector<double>& X,
    std::size_t n_stations = 100,
    double tol = 1e-8, std::size_t max_iter = 50);

// Convenience: solve with polynomial area distribution
// A(x) = a0 + a1*x + a2*x^2 + ...
NozzleSolution nozzle_quasi1d_poly(
    double Tt, double Pt, double P_exit,
    const std::vector<double>& area_coeffs,  // Polynomial coefficients [a0, a1, a2, ...]
    double x_start, double x_end,
    const std::vector<double>& X,
    std::size_t n_stations = 100,
    double tol = 1e-8, std::size_t max_iter = 50);

// Convenience: solve for converging-diverging nozzle with given geometry
// A(x) = A_inlet at x=0, A_throat at x=x_throat, A_exit at x=x_exit
// Uses smooth cosine interpolation between sections.
NozzleSolution nozzle_cd(
    double Tt, double Pt, double P_exit,
    double A_inlet, double A_throat, double A_exit,
    double x_throat, double x_exit,
    const std::vector<double>& X,
    std::size_t n_stations = 100,
    double tol = 1e-8, std::size_t max_iter = 50);

// -------------------------------------------------------------
// Fanno flow: adiabatic pipe flow with friction
// -------------------------------------------------------------
// Solves compressible pipe flow with wall friction, conserving:
//   - Mass: rho * u * A = const = mdot
//   - Energy: h + u^2/2 = h0 (adiabatic, no work)
//   - Momentum: dp/dx = -f/(2D) * rho * u^2 (friction loss)
//
// Integration via RK4 on p(x), solving for T from energy at each step.

// Mach number at which the Fanno march declares in-channel choking.
// Slightly below 1 so the RK4 step stays finite near the sonic
// singularity (dP/dx -> -inf as M -> 1).
constexpr double kFannoChokeMach = 0.999;

// Floor on (1 - M^2) in the Fanno gradient. The gradient is genuinely singular
// at M = 1; the march's choke detection is what should stop the integration,
// so this only keeps an infinity out of the RK4 stages on the way there.
// 1 - 0.999^2 = 2.0e-3, so this sits an order below the choke threshold.
constexpr double kFannoGradientFloor = 2.0e-4;

// Adaptive-march controls (issue #363).
//
// The Fanno gradient is singular at M = 1, so a step that is fine over most of
// a duct is useless in the last part of one that approaches sonic. A uniform
// increase in step count pays for that everywhere; most ducts never go near
// M = 1. Instead the step is halved whenever a trial step would close more
// than kFannoApproachFraction of the remaining distance to sonic, measured on
// (1 - M^2) because that is the quantity the singularity is in.
//
// Measured on a choked band before this: the worst consecutive-slope jump ran
// 988% at 100 fixed steps and only reached 0.8% at 25600.
constexpr double kFannoApproachFraction = 0.25;
// Floor on refinement, relative to the nominal step. Prevents a genuinely
// sonic state from refining without bound; the choke detection stops the
// march there instead.
constexpr double kFannoMinStepFraction = 1.0 / 8192.0;
// Hard cap on accepted steps, so a pathological state cannot spin.
constexpr std::size_t kFannoMaxSteps = 200000;

// Result of Fanno flow calculation at a single station
struct FannoStation {
    double x   = 0.0;    // Position along channel [m]
    double P   = 0.0;    // Static pressure [Pa]
    double T   = 0.0;    // Static temperature [K]
    double rho = 0.0;    // Density [kg/m^3]
    double u   = 0.0;    // Velocity [m/s]
    double M   = 0.0;    // Mach number [-]
    double h   = 0.0;    // Specific enthalpy [J/kg]
    double s   = 0.0;    // Specific entropy [J/(kg*K)]
    double f   = 0.0;    // Local Darcy friction factor [-]
    double Re  = 0.0;    // Local Reynolds number [-]
};

// Result of Fanno flow channel segment calculation
struct FannoSolution {
    State inlet;                        // Inlet thermodynamic state
    State outlet;                       // Outlet thermodynamic state
    double mdot    = 0.0;               // Mass flow rate [kg/s]
    double h0      = 0.0;               // Stagnation enthalpy [J/kg]
    double L       = 0.0;               // Channel length [m]
    double D       = 0.0;               // Channel diameter [m]
    double f       = 0.0;               // Darcy friction factor (constant-f overload) [-]
    double f_avg   = 0.0;               // Average Darcy friction factor over channel [-]
    double Re_in   = 0.0;               // Inlet Reynolds number [-]
    bool choked    = false;             // True if flow reached M=1
    double L_choke = 0.0;               // Length to choking (if choked) [m]
    std::vector<FannoStation> profile;  // Axial profile (optional)
};

// Solve Fanno flow through a channel segment.
//
// Inputs:
//   T_in    : Inlet static temperature [K]
//   P_in    : Inlet static pressure [Pa]
//   u_in    : Inlet velocity [m/s]
//   L       : Channel length [m]
//   D       : Channel diameter [m]
//   f       : Darcy friction factor [-] (constant along channel)
//   X       : Mole fractions [-]
//   n_steps : Number of integration steps (default: 100)
//   store_profile : If true, store axial profile in solution
//
// Returns FannoSolution with outlet conditions.
// If flow chokes (M->1) before reaching L, integration stops and choked=true.
FannoSolution fanno_channel(
    double T_in, double P_in, double u_in,
    double L, double D, double f,
    const std::vector<double>& X,
    std::size_t n_steps = 100,
    bool store_profile = false);


// Convenience: solve given inlet State and velocity
FannoSolution fanno_channel(
    const State& inlet, double u_in,
    double L, double D, double f,
    std::size_t n_steps = 100,
    bool store_profile = false);


// Solve Fanno flow with roughness-based variable friction factor.
//
// At each RK4 stage, the local friction factor is recomputed from the
// local Reynolds number and wall roughness using the specified correlation.
// This is more physical than a constant f when Re varies significantly
// along the channel (e.g., large temperature or density changes).
//
// Inputs:
//   T_in        : Inlet static temperature [K]
//   P_in        : Inlet static pressure [Pa]
//   u_in        : Inlet velocity [m/s]
//   L           : Channel length [m]
//   D           : Channel diameter [m]
//   roughness   : Absolute wall roughness [m]
//   X           : Mole fractions [-]
//   correlation : Friction correlation (default: "haaland")
//                 Options: "haaland", "serghides", "colebrook"
//   n_steps     : Number of integration steps (default: 100)
//   store_profile : If true, store axial profile in solution
//
// Returns FannoSolution with f_avg and Re_in populated.
FannoSolution fanno_channel_rough(
    double T_in, double P_in, double u_in,
    double L, double D, double roughness,
    const std::vector<double>& X,
    const std::string& correlation = "haaland",
    double f_multiplier = 1.0,
    std::size_t n_steps = 100,
    bool store_profile = false);


// Convenience: solve given inlet State and velocity (roughness-based)
FannoSolution fanno_channel_rough(
    const State& inlet, double u_in,
    double L, double D, double roughness,
    const std::string& correlation = "haaland",
    double f_multiplier = 1.0,
    std::size_t n_steps = 100,
    bool store_profile = false);


// Compute maximum channel length before choking (L*) for the given inlet STATIC
// state (T_in, P_in) and velocity u_in.
// Returns the length at which M reaches 1.0 (constant Darcy f, adiabatic,
// thermally perfect), integrated in Mach by fanno_length_between
// (fanno_mach.h); 0 for a sonic or supersonic inlet. tol and max_iter are
// unused (kept for the signature). Throws std::invalid_argument for
// non-positive T_in, P_in, u_in, D or f (L* is infinite at u_in = 0 or f = 0).
double fanno_max_length(
    double T_in, double P_in, double u_in,
    double D, double f,
    const std::vector<double>& X,
    double tol = 1e-6, std::size_t max_iter = 100);

// -------------------------------------------------------------
// Rocket nozzle thrust
// -------------------------------------------------------------

// Thrust calculation result
struct ThrustResult {
    double thrust = 0.0;              // Thrust force [N]
    double specific_impulse = 0.0;    // Specific impulse Isp [s]
    double thrust_coefficient = 0.0;  // Thrust coefficient C_F [-]
    double mdot = 0.0;                // Mass flow rate [kg/s]
    double u_exit = 0.0;              // Exit velocity [m/s]
    double P_exit = 0.0;              // Exit pressure [Pa]
};

// Calculate rocket nozzle thrust from nozzle solution and ambient pressure.
//
// F = mdot * u_e + (P_e - P_amb) * A_e
// Isp = F / (mdot * g0)
// C_F = F / (Pt * A_throat)
//
// Inputs:
//   sol   : NozzleSolution from nozzle_cd() or similar
//   P_amb : Ambient pressure [Pa] (e.g., 101325 for sea level, 0 for vacuum)
//
// Returns ThrustResult with thrust, Isp, and thrust coefficient.
ThrustResult nozzle_thrust(const NozzleSolution& sol, double P_amb);

// Convenience: calculate thrust directly from nozzle parameters.
//
// P_design is the nozzle exit design pressure used to compute the Mach profile
// (must be > 0; use the nozzle exit pressure at the operating point).
// P_amb is the ambient pressure used for the thrust equation (may be 0 for vacuum).
// For a design-point calculation pass P_design == P_amb.
ThrustResult nozzle_thrust(
    double Tt, double Pt, double P_design, double P_amb,
    double A_inlet, double A_throat, double A_exit,
    double x_throat, double x_exit,
    const std::vector<double>& X,
    std::size_t n_stations = 100,
    double tol = 1e-8, std::size_t max_iter = 50);

} // namespace combaero

#endif // COMPRESSIBLE_H
