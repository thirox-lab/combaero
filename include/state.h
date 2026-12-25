#ifndef STATE_H
#define STATE_H

#include <cstdint>
#include <string>
#include <tuple>
#include <vector>
#include "composition.h"

// NOTE: Individual property getters (mu, k, Pr, ...) recompute on every call
// and are intended for one-off queries.  In solver inner loops, use the bundle
// types (TransportState, ThermoState, CompleteState) which compute all
// properties in a single pass.

// Thermodynamic state of a gas mixture at STATIC conditions (T, P).
// All property getters (h, cp, s, rho, a, ...) are evaluated at the
// given static temperature T and static pressure P.
//
// Exception: CompressibleFlowSolution::stagnation holds a State at
// stagnation conditions (Tt, Pt) -- the only deliberate use of State
// to carry total rather than static values.
//
// For the network solver, use MixtureState (NETWORK_ROADMAP.md) which
// carries both static (T, P) and total (Tt, Pt) explicitly.
namespace combaero {
struct State {
  double T = 298.15;     // Temperature [K]
  double P = 101325.0;   // Pressure [Pa]

  // X and Y describe the same composition and must stay consistent. Only
  // set_X()/set_Y() maintain that: they normalise and derive the other one.
  // Assigning either member directly leaves the other stale or empty.
  //
  // Nothing about the state will look wrong if you do: every property getter
  // below (h, cp, rho, mw, mu, gamma, ...) reads X, so a state with an empty
  // Y computes every property correctly. Y is read when mixing, so the
  // mistake surfaces far from where it was made -- see issue #352, and
  // mix()'s size check in state.cpp.
  std::vector<double> X; // Mole fractions [-]  -- set via set_X()
  std::vector<double> Y; // Mass fractions [-]  -- set via set_Y()

  // Property getters (implemented in state.cpp)
  double mw() const;
  double cp() const;
  double h() const;
  double s() const;
  double cv() const;
  double u() const;
  double rho() const;
  double R() const;
  double gamma() const;
  double a() const;

  // Transport properties (recomputed on each call)
  double mu() const;    // Dynamic viscosity [Pa*s]
  double k() const;     // Thermal conductivity [W/(m*K)]
  double nu() const;    // Kinematic viscosity [m^2/s]
  double Pr() const;    // Prandtl number [-]
  double alpha() const; // Thermal diffusivity [m^2/s]

  // Convenience setters (return *this for chaining)
  State &set_T(double T_new) {
    T = T_new;
    return *this;
  }
  State &set_P(double P_new) {
    P = P_new;
    return *this;
  }
  State &set_X(const std::vector<double> &X_new) {
    // Normalize mole fractions first
    X = combaero::normalize_fractions(X_new);
    // Calculate mass fractions from normalized mole fractions
    Y = combaero::mole_to_mass(X);
    return *this;
  }

  State &set_Y(const std::vector<double> &Y_new) {
    // Normalize mass fractions first
    Y = combaero::normalize_fractions(Y_new);
    // Calculate mole fractions from normalized mass fractions
    X = combaero::mass_to_mole(Y);
    return *this;
  }

  // Joint Setters
  State &set_TPX(double T_new, double P_new, const std::vector<double> &X_new);
  State &set_TPY(double T_new, double P_new, const std::vector<double> &Y_new);
  State &set_TP(double T_new, double P_new);
  State &set_DP_mass(double rho_new, double P_new);
  State &set_HP_mass(double h_new, double P_new);
  State &set_SP_mass(double s_new, double P_new);
  State &set_UV_mass(double u_new, double v_new);
  State &set_SV_mass(double s_new, double v_new);
  State &set_PV_mass(double P_new, double v_new);
  State &set_UP_mass(double u_new, double P_new);
  State &set_VH_mass(double v_new, double h_new);
  State &set_SH_mass(double s_new, double h_new);

  // Joint Getters
  std::tuple<double, double, std::vector<double>> TPX() const;
  std::tuple<double, double, std::vector<double>> TPY() const;
  std::tuple<double, double> TP() const;
  std::tuple<double, double> DP_mass() const;
  std::tuple<double, double> HP_mass() const;
  std::tuple<double, double> SP_mass() const;
  std::tuple<double, double> UV_mass() const;
  std::tuple<double, double> SV_mass() const;
  std::tuple<double, double> PV_mass() const;
  std::tuple<double, double> UP_mass() const;
  std::tuple<double, double> VH_mass() const;
  std::tuple<double, double> SH_mass() const;

  // I/O
  void print() const;
};

// High-level thermodynamic state for network nodes.
// Carries both static (P, T) and total (Pt, Tt) conditions,
// along with mass flow and composition.
struct MixtureState {
  double P = 101325.0;       // Static pressure [Pa]
  double Pt = 101325.0;      // Total pressure [Pa]
  double T = 298.15;         // Static temperature [K]
  double Tt = 298.15;        // Total temperature [K]
  double m_dot = 0.0;        // Mass flow rate [kg/s]
  std::vector<double> X;     // Mole fractions [-]
  std::vector<double> Y;     // Mass fractions [-]

  // Returns a standard State object at static conditions
  State static_state() const {
    State s;
    s.set_TPX(T, P, X);
    return s;
  }

  // Returns a standard State object at stagnation conditions
  State total_state() const {
    State s;
    s.set_TPX(Tt, Pt, X);
    return s;
  }
};

// A stream is a state with a mass flow rate
struct Stream {
  State state;
  double mdot = 0.0; // Mass flow rate [kg/s]

  // Convenience accessors
  double T() const { return state.T; }
  double P() const { return state.P; }
  const std::vector<double> &X() const { return state.X; }
  const std::vector<double> &Y() const { return state.Y; }

  // Property getters (delegate to state)
  double mw() const { return state.mw(); }
  double cp() const { return state.cp(); }
  double h() const { return state.h(); }
  double s() const { return state.s(); }
  double rho() const { return state.rho(); }

  // Setters
  Stream &set_T(double T_new) {
    state.T = T_new;
    return *this;
  }
  Stream &set_P(double P_new) {
    state.P = P_new;
    return *this;
  }
  Stream &set_X(const std::vector<double> &X_new) {
    state.set_X(X_new);
    return *this;
  }
  Stream &set_Y(const std::vector<double> &Y_new) {
    state.set_Y(Y_new);
    return *this;
  }
  Stream &set_mdot(double mdot_new) {
    mdot = mdot_new;
    return *this;
  }
};

// -------------------------------------------------------------
// Stream mixing
// -------------------------------------------------------------

// Mix multiple streams, solving mass and enthalpy balance
// P_out: output pressure (default -1 means use minimum inlet pressure)
Stream mix(const std::vector<Stream> &streams, double P_out = -1.0,
           double delta_h = 0.0);

// -------------------------------------------------------------
// Transport State Bundle
// -------------------------------------------------------------

// Bundle of transport properties for a gas mixture
// All properties computed from (T, P, X) in a single call
struct TransportState {
  double T;     // Temperature [K] (input, echoed back)
  double P;     // Pressure [Pa] (input, echoed back)
  double rho;   // Density [kg/m^3]
  double mu;    // Dynamic viscosity [Pa*s]
  double k;     // Thermal conductivity [W/(m*K)]
  double nu;    // Kinematic viscosity [m^2/s]
  double alpha; // Thermal diffusivity [m^2/s]
  double Pr;    // Prandtl number [-]
  double cp;    // Specific heat at constant pressure [J/(kg*K)]
  double cv;    // Specific heat at constant volume [J/(kg*K)]
  double gamma; // Heat capacity ratio cp/cv [-]
  double a;     // Speed of sound [m/s]
};

// -------------------------------------------------------------
// Thermo State Bundles
// -------------------------------------------------------------

// Bundle of thermodynamic properties for a gas mixture
// All properties computed from (T, P, X) in a single call
struct ThermoState {
  double T;        // Temperature [K] (input, echoed back)
  double P;        // Pressure [Pa] (input, echoed back)
  double rho;      // Density [kg/m^3]
  double cp;       // Specific heat at constant pressure [J/(kg*K)]
  double cv;       // Specific heat at constant volume [J/(kg*K)]
  double h;        // Specific enthalpy [J/kg]
  double s;        // Specific entropy [J/(kg*K)]
  double u;        // Specific internal energy [J/kg]
  double gamma;    // Isentropic expansion coefficient [-]
  double a;        // Speed of sound [m/s]
  double cp_mole;  // Molar cp [J/(mol*K)]
  double cv_mole;  // Molar cv [J/(mol*K)]
  double h_mole;   // Molar enthalpy [J/mol]
  double s_mole;   // Molar entropy [J/(mol*K)]
  double u_mole;   // Molar internal energy [J/mol]
  double mw;       // Molecular weight [g/mol]
};

// AirProperties is an alias for TransportState.
// air_properties(T, P, humidity) returns a TransportState with all fields
// populated.
using AirProperties = TransportState;

// -------------------------------------------------------------
// Equilibrium Result Bundle
// -------------------------------------------------------------

// Result of any equilibrium solve -- carries the final state plus diagnostics.
// Designed to be network-node-friendly: converged flag propagates through a
// network without silently passing bad values.
struct EquilibriumResult {
  State state;    // Equilibrium T, P, X
  double T_in;    // Input temperature [K]
  double delta_T; // state.T - T_in [K] (negative = endothermic)
  bool converged; // Solver convergence flag
};

// -------------------------------------------------------------
// Combustion Method
// -------------------------------------------------------------

// Selects the product model used by combustion_state /
// combustion_state_from_streams.
//   Complete    : complete combustion to CO2 + H2O (fast, default)
//   Equilibrium : PARTIAL equilibrium -- complete combustion followed by
//                 reforming + water-gas shift among CO, H2, CO2, H2O and the
//                 fuel (slower).
//
// DECISION: "Equilibrium" is partial by design. The species set has no O, OH,
// H or NO, so there is no dissociation. Lean it equals Complete (within 0.5 K,
// CH4/air at 600 K, 20 bar); rich it is cooler (-56 K at phi 1.1, -292 K at
// phi 1.6) because the leftover fuel reforms to CO + H2. Near stoichiometric
// it is hotter than full Gibbs equilibrium, which dissociates (Cantera
// GRI-3.0 HP, CH4/air 700 K, 2 bar: +17 K at phi 0.6, +188 K at phi 1.0,
// +22 K at phi 1.3; #718), and T does not depend on P. A real
// combustor rarely reaches full equilibrium in its residence time, least of
// all for NO: its NO stays far below equilibrium, and equilibrium NO
// formation is endothermic, so including it would remove heat the real
// flame keeps. This is usually the closer of the two. A full-Gibbs option
// would be a third value here, not a change to this one.
enum class CombustionMethod {
  Complete,
  Equilibrium,
};

// Bundle of thermodynamic and transport properties for a gas mixture
// Combines ThermoState + TransportState in a single call
struct CompleteState {
  ThermoState thermo;       // All thermodynamic properties
  TransportState transport; // All transport properties
};

// -------------------------------------------------------------
// Combustion State Bundle
// -------------------------------------------------------------

// Bundle of combustion properties with nested CompleteState objects
struct CombustionState {
  double phi;              // Equivalence ratio [-]
  std::string fuel_name;   // Optional fuel label (e.g., "CH4", "Natural Gas")
  CombustionMethod method; // Product model used (Complete or Equilibrium)
  CompleteState reactants; // Reactant state (all thermo + transport properties)
  CompleteState products;  // Product state (all thermo + transport properties)
  double mixture_fraction; // Bilger mixture fraction [-]
  double fuel_burn_fraction; // Fraction of fuel burned [0-1]
};
} // namespace combaero

#endif // STATE_H
