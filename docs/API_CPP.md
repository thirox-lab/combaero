# CombAero C++ API Reference

This document provides the technical reference for the CombAero C++ library. For Python usage, see [API_PYTHON.md](API_PYTHON.md).

> [!NOTE]
> **Namespaces**: Most public headers live in `namespace combaero`. Exceptions are noted in each section: `friction.h` and `orifice.h` declare their top-level symbols in the global namespace (with sub-namespaces such as `orifice::`); `input_validation.h` uses `combaero::validation`; `inner_solve.h` uses `combaero::inner_solve`; `units.h` uses `combaero::units`; `materials.h` uses `combaero::materials`; `rib_correlation.h`, `rib_ratio_correlation.h`, `pin_fin_correlation.h`, `impingement_correlation.h`, and `cooling_correlations.h` use `combaero::cooling`; and `solver_interface.h`, `mpce_junction.h`, `ideal_junction.h`, `ejector.h`, and `vatistas.h` use `combaero::solver`.

## Table of Contents
- [Input validation (input_validation.h)](#input-validation-input_validationh)
- [Thermodynamics (thermo.h)](#thermodynamics-thermoh)
- [Transport Properties (transport.h)](#transport-properties-transporth)
- [Combustion (combustion.h)](#combustion-combustionh)
- [Chemical Equilibrium (equilibrium.h)](#chemical-equilibrium-equilibriumh)
- [Stagnation / Static Conversions (stagnation.h)](#stagnation--static-conversions-stagnationh)
- [Compressible Flow (compressible.h)](#compressible-flow-compressibleh)
- [Incompressible Flow (incompressible.h)](#incompressible-flow-incompressibleh)
- [Area Change (area_change.h)](#area-change-area_changeh)
- [Friction Factor Correlations (friction.h)](#friction-factor-correlations-frictionh)
- [Heat Transfer Correlations (heat_transfer.h)](#heat-transfer-correlations-heat_transferh)
  - [Nusselt Numbers](#nusselt-numbers)
  - [Overall Heat Transfer](#overall-heat-transfer)
  - [Channel Flow Models](#channel-flow-models)
  - [Wall Coupling](#wall-coupling)
  - [Liner Radiation](#liner-radiation-liner_radiationh-793)
  - [Data Structures](#data-structures)
- [Geometry Utilities (geometry.h)](#geometry-utilities-geometryh)
- [Orifice Flow (orifice.h)](#orifice-flow-orificeh)
- [Acoustics (acoustics.h)](#acoustics-acousticsh)
- [Humid Air (humidair.h)](#humid-air-humidairh)
- [Network Solver Interface (solver_interface.h)](#network-solver-interface-solver_interfaceh)
  - [Tee Junction Components](#tee-junction-components-tee_junctionh--solver_interfaceh)

---

## Input validation (input_validation.h)

A domain check written `if (x <= 0) throw` lets NaN through, because every
comparison with NaN is false. Public functions check input with the NaN-safe
predicates below, which NaN and +/-inf fail, and keep the exception type they
already threw (#769):

```cpp
namespace combaero::validation {
bool is_finite(double x);
bool is_finite_positive(double x);                    // finite, x > 0
bool is_finite_nonnegative(double x);                 // finite, x >= 0
bool is_finite_in_range(double x, double lo, double hi);  // finite, lo <= x <= hi

// Throw E(message) when the predicate fails; E defaults to std::invalid_argument.
template <class E = std::invalid_argument> void require_finite(double x, const char* message);
template <class E = std::invalid_argument> void require_finite_positive(double x, const char* message);
template <class E = std::invalid_argument> void require_finite_nonnegative(double x, const char* message);
template <class E = std::invalid_argument>
void require_finite_in_range(double x, double lo, double hi, const char* message);
}
```

Where +inf is a physical limit rather than bad input (NTU, a film coefficient
h, YSZ aging hours) the check refuses NaN only.

A clamp, a root finder or a "no correction" branch can also turn NaN into a
plausible number without any comparison in sight (`std::max(NaN, x)` is `x`
for one argument order). Such arguments refuse non-finite values too, while
finite values keep their existing meaning: `velocity_of_approach_factor` is
still 1 for a finite beta outside (0, 1), `D_h <= 0` still selects the
equivalent-circle diameter in the area-change closures, `m_ref <= 0` still
switches the combustor low-flow ramp off. The same holds for the "neutral
answer" branches (no fin model in `pin_fin_array_efficiency`, Gc/Gj = 0 in
`crossflow_to_jet_ratio_at_x`, Y = 1 for gamma <= 1 in the McGreehan-Schotsch
expansion factors, zero flow in the channel, area-change, jet-impulse,
crossflow-Cd and orifice kernels): finite input keeps them, NaN and inf are
refused. Solver-iterate arguments are refused only when non-finite; their
negative or zero values keep the kernels' no-flow and floor branches.

### Correlation Status and Warnings (correlation_status.h)
```cpp
namespace combaero {
enum class CorrelationStatus : uint8_t { Valid = 0, Extrapolated = 1 };
using WarningHandler = std::function<void(const std::string&)>;

void set_warning_handler(WarningHandler fn);  // empty function suppresses warnings
WarningHandler get_warning_handler();
void warn(const std::string& msg);
bool is_well_behaved(double v, double lo = 1e-12, double hi = 1e15);
}
```

---

## Thermodynamics (thermo.h)

> [!NOTE]
> **Base Units**: Temperature [K], Pressure [Pa], Mass [kg], Energy [J], Power [W].
> Compositions are `std::vector<double>` of mole fractions (sum to 1.0) unless explicitly marked as `_mass` (mass fractions).

### Composition Utilities (composition.h)
```cpp
// Mass/Mole fraction conversions
double mwmix(const std::vector<double>& X);
std::vector<double> mole_to_mass(const std::vector<double>& X);
std::vector<double> mass_to_mole(const std::vector<double>& Y);
std::vector<double> normalize_fractions(const std::vector<double>& fractions);  // negatives -> 0, then sum to 1; absent species stay 0
std::vector<double> convert_to_dry_fractions(const std::vector<double>& mole_fractions);
```

### Species and Mixture Metadata (thermo.h)
```cpp
namespace thermo {
constexpr double R_GAS = 8.31446261815324;   // [J/(mol*K)]
constexpr double BOLTZMANN = 1.380649e-23;   // [J/K]
constexpr double AVOGADRO = 6.02214076e23;   // [1/mol]
}

// Get species metadata
std::string species_name(std::size_t idx);
std::size_t species_index_from_name(const std::string& name);
double species_molar_mass(std::size_t idx);
double species_molar_mass_from_name(const std::string& name);
std::size_t num_species();
double J_per_mol_to_J_per_kg(double value, double molar_mass);

// common_names.h: canonical formula <-> human-readable name (throws std::out_of_range if unknown)
extern const std::unordered_map<std::string, std::string> formula_to_name;  // inline const
extern const std::unordered_map<std::string, std::string> name_to_formula;  // inline const
std::string common_name(const std::string& formula);  // e.g., "CH4" -> "Methane"
std::string formula(const std::string& name);         // e.g., "Methane" -> "CH4"
```

### Thermodynamic Properties (Molar Basis)
```cpp
// Dimensionless per-species NASA-9 evaluations (with low/high tails)
double cp_R(std::size_t species_idx, double T);
double h_RT(std::size_t species_idx, double T);
double s_R(std::size_t species_idx, double T);
double g_over_RT(std::size_t species_idx, double T);

// Per-species dimensional properties (s_species at P_ref = 101325 Pa)
double cp_species(std::size_t species_idx, double T);  // [J/(mol*K)]
double h_species(std::size_t species_idx, double T);   // [J/mol]
double s_species(std::size_t species_idx, double T);   // [J/(mol*K)]

double cp(double T, const std::vector<double>& X);
double cv(double T, const std::vector<double>& X);
double h(double T, const std::vector<double>& X);
double u(double T, const std::vector<double>& X);
double s(double T, const std::vector<double>& X, double P, double P_ref = 101325.0);
double molar_volume(double T, double P);               // [m^3/mol]
double specific_gas_constant(const std::vector<double>& X);  // [J/(kg*K)]
```

### Thermodynamic Properties (Mass Basis)
```cpp
double cp_mass(double T, const std::vector<double>& X);
// Secant cp over [T1, T2] and its partials in T1, T2 (cp(T1) as T2 -> T1):
// the variable-property capacity rate of an epsilon-NTU wall exchange (#627).
std::tuple<double, double, double> cp_secant_mass_and_jacobian(
    double T1, double T2, const std::vector<double>& X);
// Its gradient in the MASS fractions, per species: a wall side's capacity
// rate moves with its composition (#717).
std::vector<double> cp_secant_mass_dY(double T1, double T2, const std::vector<double>& X);
// Gradients in the MASS fractions of R = R_GAS / MW and of gamma = cp / cv,
// with gamma's dT: an element taking a node's R and gamma as inputs chains them
// onto its composition (#1231).
std::vector<double> specific_gas_constant_dY(const std::vector<double>& X);
std::pair<double, std::vector<double>> isentropic_expansion_coefficient_dT_dY(
    double T, const std::vector<double>& X);
double cv_mass(double T, const std::vector<double>& X);
double h_mass(double T, const std::vector<double>& X);
double u_mass(double T, const std::vector<double>& X);
double s_mass(double T, const std::vector<double>& X, double P, double P_ref = 101325.0);
double density(double T, double P, const std::vector<double>& X);
double speed_of_sound(double T, const std::vector<double>& X);
double isentropic_expansion_coefficient(double T, const std::vector<double>& X);
```

### Inverse Solvers
```cpp
double calc_T_from_h(double h_target, const std::vector<double>& X, double T_guess = 300.0, double tol = 1.0e-6, std::size_t max_iter = 50);
double calc_T_from_s(double s_target, double P, const std::vector<double>& X, double T_guess = 300.0, double tol = 1.0e-6, std::size_t max_iter = 50);
double calc_T_from_cp(double cp_target, const std::vector<double>& X, double T_guess = 300.0, double tol = 1.0e-6, std::size_t max_iter = 50);
struct CpRoot { double T; double dT_dcp; bool double_root; };
std::vector<CpRoot> calc_T_from_cp_roots(double cp_target, const std::vector<double>& X, double T_min = thermo::CP_INVERSE_T_MIN, double T_max = thermo::CP_INVERSE_T_MAX, double tol = 1.0e-6, std::size_t max_iter = 50);
double calc_T_from_u(double u_target, const std::vector<double>& X, double T_guess = 300.0, double tol = 1.0e-6, std::size_t max_iter = 50);
double calc_T_from_h_mass(double h_mass_target, const std::vector<double>& X, double T_guess = 300.0, double tol = 1.0e-6, std::size_t max_iter = 50);
double calc_T_from_s_mass(double s_mass_target, double P, const std::vector<double>& X, double T_guess = 300.0, double tol = 1.0e-6, std::size_t max_iter = 50);
double calc_T_from_u_mass(double u_mass_target, const std::vector<double>& X, double T_guess = 300.0, double tol = 1.0e-6, std::size_t max_iter = 50);
double calc_T_from_sv_mass(double s_mass_target, double v_mass_target, const std::vector<double>& X, double T_guess = 300.0, double tol = 1.0e-6, std::size_t max_iter = 50);
double calc_T_from_sh_mass(double s_mass_target, double h_mass_target, const std::vector<double>& X, double T_guess = 300.0, double tol = 1.0e-6, std::size_t max_iter = 50);
```

h, s, u and the sv form are strictly increasing in T at every T (the thermo
tails below keep cp > 0), so each inverse has one root: safeguarded Newton
(factor-4 steps until bracketed, bisection when a step leaves the bracket,
converged only on a Newton step). They throw `std::runtime_error` when they do
not converge -- a target no positive T reaches -- rather than return the last
iterate (#606). cp is not monotone, so `calc_T_from_cp` returns the root
nearest `T_guess` in [`thermo::CP_INVERSE_T_MIN`, `thermo::CP_INVERSE_T_MAX`]
= [1, 6000] K: an outward scan from the guess (clamped into the range), each
step on the side whose next node is nearer the guess, then bracketed Newton on
the first sign change (#868 R6). Nodes are `thermo::CP_INVERSE_SCAN_STEP` =
10 K apart down to `thermo::CP_INVERSE_LOG_SCAN_T` = 100 K and 10 % of T below
it, and the downward scan steps onto `thermo::CP_INVERSE_T_DATA` = 200 K, so
a guess in [200, 6000] K and a target with no root below 200 K give the result
of the former [200, 6000] K range bit for bit. Above 6000 K the high tail
levels cp off at a constant that is not physics. Below 200 K the low tail is
the ideal gas to 0 K, but cp - cp(0 K) ~ T^3, so the root's condition number
grows as 1/T^3: at 1 K, CO's T is fixed to ~5e-7 relative, at 0.1 K only to
~5e-4 (see the constants' comment in `thermo.h`). No root in the range, or no
convergence in `max_iter`, throws `std::runtime_error`; a non-finite or
non-positive `cp_target`, `T_guess` or `tol` throws `std::invalid_argument`.

`calc_T_from_cp_roots` is the opt-in alternative: every root in
[`T_min`, `T_max`] (within [1, 6000] K), sorted, empty when there is none
(#963). It needs no guess, so it also finds the pairs closer than a scan step
that `calc_T_from_cp` misses (O2's cp(127 K), again at 120.8 K). dcp/dT is
evaluated on the same scan nodes (from `T_min` up); each sign change is
bisected to the last bit, a cp extremum, and where |dcp/dT| has a local
minimum on the nodes without a sign change, a golden-section search
(`thermo::CP_ROOTS_DIP_ITER` steps) looks for an extremum pair inside one step.
Between neighbouring nodes and extrema cp is then monotone, and each sign
change of cp - target is one root, polished as in `calc_T_from_cp`. Each
`CpRoot` carries `dT_dcp` = 1 / (dcp/dT) at the root. An extremum whose cp is
within `thermo::CP_ROOTS_DOUBLE_REL` = 1e-13 of the target is returned once
as a double root (`double_root`, `dT_dcp` NaN). Not covered: three or more
extrema within two steps. A non-finite or non-positive `cp_target` or `tol`,
or a range outside [1, 6000] K or with `T_min >= T_max`, throws
`std::invalid_argument`; cp equal to the target at consecutive scan points
(argon's exactly constant cp up to ~950 K: the roots are not isolated) throws
`std::domain_error`; no convergence in `max_iter` throws `std::runtime_error`.

### Species Thermo Beyond the Data (#606)
Every species' NASA-9 data starts at 200 K and ends at 20 000 K (N2, O2, AR,
CO2, CO, H2) or 6000 K (H2O, NH3, CH4, the alkanes): CEA's own ranges. Past
either end, under both thermo models, cp/R leaves the end interval C2 (value,
slope and curvature matched) and levels off; h and s are its exact integrals.

- **Below the data the gas is ideal down to 0 K** (#626): over the whole
  [0, 200 K] a quintic fades cp/R to the rigid-rotor value at 0 K,
  translation plus fully excited rotation (`thermo::CP_R_RIGID_ATOM` 5/2,
  `_LINEAR` 7/2, `_NONLINEAR` 4), as the vibrations freeze out. H2 goes to
  5/2: its rotation freezes inside the fade (Theta_rot = 85 K). The heavy
  alkanes fall monotonically (n-heptane 15.4 -> 4); a near-rigid species
  carries NASA-9's slope at 200 K up to 0.1 past either end (CH4 dips to 3.95
  at 120 K). h(0 K) is finite, so an enthalpy below it is reached by no T: the
  inverses throw. Not modelled: condensation.
- **Above the data** the quartic levels off after `thermo::TAIL_FRACTION_HIGH`
  (0.1) T_hi at the constant it reaches. Solver plumbing, not physics: no
  dissociation.

s_R is exact at every T > 0 (s -> -inf as cp ln T at 0 K) and holds its value
only below `thermo::S_R_T_MIN` (1e-300 K, below any root a solve can reach), so a
non-positive probe T stays finite. h_RT and g_over_RT hold below
`thermo::T_FLOOR` (10 K) (1/T; the equilibrium floors its T there) (#935).

### Complete State Functions
```cpp
// state.h: static thermodynamic state (set_X / set_Y keep X and Y in sync).
// All scalar property getters (cp, h, s, cv, u, R) are on a MASS basis.
struct State {
    double T = 298.15;     // [K]
    double P = 101325.0;   // [Pa]
    std::vector<double> X; // Mole fractions [-] (use set_X)
    std::vector<double> Y; // Mass fractions [-] (use set_Y)

    double mw() const;  double cp() const;  double h() const;   double s() const;
    double cv() const;  double u() const;   double rho() const; double R() const;
    double gamma() const; double a() const;
    double mu() const;  double k() const;   double nu() const;  double Pr() const; double alpha() const;

    State& set_T(double T_new);  State& set_P(double P_new);
    State& set_X(const std::vector<double>& X_new);
    State& set_Y(const std::vector<double>& Y_new);
    // Joint setters: set_TPX, set_TPY, set_TP, set_DP_mass, set_HP_mass,
    //   set_SP_mass, set_UV_mass, set_SV_mass, set_PV_mass, set_UP_mass,
    //   set_VH_mass, set_SH_mass
    // Joint getters: TPX, TPY, TP, DP_mass, HP_mass, SP_mass, UV_mass,
    //   SV_mass, PV_mass, UP_mass, VH_mass, SH_mass
    void print() const;
};

struct MixtureState {
    double P = 101325.0, Pt = 101325.0, T = 298.15, Tt = 298.15, m_dot = 0.0;
    std::vector<double> X, Y;
    State static_state() const;
    State total_state() const;
};

struct Stream {
    State state;
    double mdot = 0.0;  // [kg/s]
    // Accessors: T(), P(), X(), Y(), mw(), cp(), h(), s(), rho()
    // Fluent setters: set_T, set_P, set_X, set_Y, set_mdot
};
// Mix streams by mass and enthalpy balance; P_out < 0 uses minimum inlet P.
Stream mix(const std::vector<Stream>& streams, double P_out = -1.0, double delta_h = 0.0);

struct TransportState {
    double T, P, rho, mu, k, nu, alpha, Pr, cp, cv, gamma, a;
};
using AirProperties = TransportState;

struct ThermoState {
    double T, P, rho, cp, cv, h, s, u, gamma, a;
    double cp_mole, cv_mole, h_mole, s_mole, u_mole, mw;
};
struct CompleteState {
    ThermoState thermo;
    TransportState transport;
};
struct EquilibriumResult {
    State state;
    double T_in;
    double delta_T;
    bool converged;
};
enum class CombustionMethod { Complete, Equilibrium };
struct CombustionState {
    double phi;
    std::string fuel_name;
    CombustionMethod method;
    CompleteState reactants;
    CompleteState products;
    double mixture_fraction;
    double fuel_burn_fraction;
};

AirProperties air_properties(double T, double P, double humidity = 0.0);
ThermoState thermo_state(double T, double P, const std::vector<double>& X, double P_ref = 101325.0);
CompleteState complete_state(double T, double P, const std::vector<double>& X, double P_ref = 101325.0);

// utils.h: print a formatted summary table of mixture properties to stdout
void print_mixture_properties(double T, double P, const std::vector<double>& X);

// units.h: runtime lookup of function input/output unit metadata (units_data.h)
namespace units {
struct UnitInfo { std::string_view input; std::string_view output; };
std::optional<UnitInfo> get_units(std::string_view name);
std::string_view input_units(std::string_view name);
std::string_view output_units(std::string_view name);
bool has_units(std::string_view name);
constexpr const Entry* begin();
constexpr const Entry* end();
}
```

### Derivatives
```cpp
// Molar basis: dh/dT = cp [J/(mol*K)], ds/dT = cp/T [J/(mol*K^2)], dcp/dT [J/(mol*K^2)],
// d^2cp/dT^2 [J/(mol*K^3)].
double dh_dT(double T, const std::vector<double>& X);
double ds_dT(double T, const std::vector<double>& X);
double dcp_dT(double T, const std::vector<double>& X);
double d2cp_dT2(double T, const std::vector<double>& X);
// cp, dcp/dT and h [J/mol] (0 without with_h) in one read, equal to the three calls.
CpSlopeEnthalpy cp_dcp_h(double T, const std::vector<double>& X, bool with_h = true);
double dg_over_RT_dT(double T, const std::vector<double>& X);
```

> [!NOTE]
> Under the default `ThermoModel::NASA9_C2` (see `set_thermo_model` below), the
> NASA-9 interval joins at 1000 K and 6000 K are bridged C2-smoothly so `cp`,
> `dcp/dT`, and `d2cp/dT2` are continuous there. Only when `ThermoModel::NASA9`
> is selected explicitly are the raw unblended NASA-9 polynomials evaluated,
> where `dcp/dT` jumps at 1000 K (1-4% for most species, 20% for H2) and up to
> 93% at 6000 K.

### State-Based Overloads
```cpp
double mwmix(const State& s);
double cp(const State& s);
double h(const State& s);
double s(const State& s);
double cv(const State& s);
double u(const State& s);
double density(const State& s);
double specific_gas_constant(const State& s);
double isentropic_expansion_coefficient(const State& s);
double speed_of_sound(const State& s);
```

---

## Transport Properties (transport.h)

> [!NOTE]
> All transport properties are evaluated at the local (T, P) state.
> **Units**: Viscosity [Pa·s], Conductivity [W/(m·K)], Diffusivity [m²/s].

```cpp
double viscosity(double T, double P, const std::vector<double>& X);
double thermal_conductivity(double T, double P, const std::vector<double>& X);
double prandtl(double T, double P, const std::vector<double>& X);
double kinematic_viscosity(double T, double P, const std::vector<double>& X);
double thermal_diffusivity(double T, double P, const std::vector<double>& X);
double reynolds(double T, double P, const std::vector<double>& X, double V, double L);
double peclet(double T, double P, const std::vector<double>& X, double V, double L);
double reynolds_from_state(double rho, double v, double L, double mu);
TransportState transport_state(double T, double P, const std::vector<double>& X);

constexpr double CV_VIB_SMOOTH_HALF_WIDTH = 0.002;

// Viscosity and conductivity with analytic d/dT (chain through the collision
// integral interpolation, the modified Eucken factors and both mixing rules).
struct TransportDerivatives { double mu, dmu_dT, k, dk_dT; };
TransportDerivatives transport_and_dT(double T, double P, const std::vector<double>& X);

// d mu_mix / dX_k at fixed T, analytic (Wilke), per species, X unnormalised
// (chain with a dX/dY that keeps sum X = 1); one-sided for an absent species.
std::vector<double> viscosity_dX(double T, double P, const std::vector<double>& X);

// mu and k with their mole-fraction gradients at fixed T (#717), same X
// convention; k_mix is the mean of the series and parallel bounds.
struct TransportDerivativesX { double mu, k; std::vector<double> dmu_dX, dk_dX; };
TransportDerivativesX transport_and_dX(double T, double P, const std::vector<double>& X);

// composition.h: a mole-fraction gradient as a mass-fraction gradient at X,
// dg/dY_k = (g_X[k] - sum_i X_i g_X[i]) MW / W_k (the step keeps sum X = 1).
std::vector<double> mole_gradient_to_mass(const std::vector<double>& X,
                                          const std::vector<double>& g_X);

// composition.h: map an along-simplex mass-fraction gradient g_Y (or a
// mole-fraction gradient g_X) to the gradient in the raw mass fractions Y
// passed through mass_to_mole(normalize_fractions(Y)) (#1356): divides by
// S = sum max(Y_k, 0) and zeros clamped negative entries when S >=
// kNormalizeMinSum (1e-10), or divides by the unclamped raw sum below it.
inline constexpr double kNormalizeMinSum = 1.0e-10;
std::vector<double> scale_simplex_gradient_to_raw_mass(
    const std::vector<double>& Y, const std::vector<double>& g_Y);
std::vector<double> mole_gradient_to_raw_mass(const std::vector<double>& Y,
                                              const std::vector<double>& X,
                                              const std::vector<double>& g_X);

// Omega*(2,2) and dOmega*/dT* (C2 quintic Hermite, see Transport Model below).
double omega22(double T_star, double delta_star);
struct Omega22Result { double omega, domega_dTstar; };
Omega22Result omega22_and_derivative(double T_star, double delta_star);

// thermo.h: d(cp/R)/dT [1/K] and d^2(cp/R)/dT^2 [1/K^2] of one species.
double dcp_R_dT(std::size_t species_idx, double T);
double d2cp_R_dT2(std::size_t species_idx, double T);

// thermo.h: which species thermo every property evaluates (#549).
// NASA9: the published NASA-9 polynomials, C0 in cp at the interval
// joins (1000 K; 6000 K for N2, O2, AR, CO2, CO, H2) but not C1 (dcp/dT jumps
// 1-4 % at 1000 K, H2 20 %, and up to 93 % at 6000 K).
// NASA9_C2: each join bridged inside |T - T_join| < 0.05 T_join by a degree-7
// cp/R, C2 with NASA-9 at both window edges, its h and s rises across the
// window equal to NASA-9's. Identical to NASA-9 outside the windows; inside,
// cp within 1e-4 at 1000 K (5e-4 at 6000 K), h within 1e-5 cp T, s within
// 3e-5 R. The bridges are generated (thermo_data_generator/generate_c2_refit.py
// -> include/thermo_c2_refit_data.h). NASA9_C2 is the default (#549). Process-wide.
enum class ThermoModel { NASA9, NASA9_C2 };
void set_thermo_model(ThermoModel model);
ThermoModel thermo_model();
// The active model's non-smooth temperatures: each species' data ends, the
// high tail's fade end, and the NASA-9 joins (NASA9) or each C2 bridge's
// T_join -+ half_width (NASA9_C2). Sorted, unique, built once per model and
// selected by thermo_model() at each call. The static-state quadrature splits
// its Gauss-Legendre rule there (#1255).
const std::vector<double>& cp_breakpoints();
```

### Transport Model

Viscosity uses Chapman-Enskog kinetic theory with the Omega*(2,2) collision
integral from `include/collision_integral_data.h` (41 T* x 8 delta*, generated
by `thermo_data_generator/collision_integrals.py`), interpolated by quintic
Hermite in (ln T*, ln Omega*) with TABULATED node slopes and curvatures -- C2
in T, so dmu/dT and dk/dT are analytic and themselves continuously
differentiable (#611; the C1 cubic Hermite of #485 stepped d2mu/dT2 by
0.1-10% at every node) -- and linearly in delta* (constant per species). Mixture viscosity uses the Wilke mixing rule.

- **delta* = 0** (Lennard-Jones): values, slopes and curvatures from quadrature of the
  classical collision integrals; agrees with Kim & Monroe (2014) to <= 1e-4
  from T* = 0.3 to 400, between nodes included. The Monchick-Mason column it
  replaces was off by up to 0.6% at the nodes, and linear interpolation in raw
  T* added up to 2.7% between them (#485).
- **delta* > 0** (Stockmayer, polar species H2O, NH3, CO): Monchick-Mason
  values scaled by the delta* = 0 column's exact/tabulated ratio, slopes
  and curvatures from a natural cubic spline (so the interpolant is that
  spline). No exact polar reference is computed.
- Outside T* 0.1-400: continued linearly in (ln T*, ln Omega*) with the end
  slope; the end curvature is set to zero, so the join is C2.

Thermal conductivity uses the Mason-Monchick modified Eucken formula with
Parker Z_rot temperature correction, matching the Cantera GasTransport model.
Its vibrational heat capacity cv_vib = max(0, cp/R - 5/2 - cv_rot/R) is
clamped by a C2 smooth positive part, exact outside |x| < 0.002
(`CV_VIB_SMOOTH_HALF_WIDTH`, in units of R); the hard clamp stepped dk/dT by
up to 4% (H2 355 K, CH4 178 K, O2 189 K; #611).

Species transport parameters are stored in `transport_props` (thermo_transport_data.h):

```cpp
struct Transport_Props {
    MolecularGeometry geometry;  // Atom, Linear, or Nonlinear
    double well_depth;           // epsilon/k_B [K]
    double diameter;             // sigma [Ang]
    double polarizability;       // alpha [Ang^3]; 0.0 for non-polar
    double dipole_moment;        // mu [Debye]; 0.0 for non-polar
    double z_rot;                // rotational relaxation collision number [-]
};
```

---

## Combustion (combustion.h)

> [!NOTE]
> Complete combustion: every C/H fuel burns to CO2 + H2O(g) (fuel N to N2),
> no dissociation. Rich, all fuels burn the same fraction f = X_O2 / n_req
> (= 1/phi) and the rest passes through unburnt; no CO or H2 is formed (use
> `combustion_equilibrium` for that). `include/combustion.h` is the full list.
>
> Smoothing (`smooth_phi0`, `smooth_phi1`, k0 = k1 = 20000): `smooth_phi1`
> replaces min(1, r) with a softmin about 1/k1 wide at phi = 1;
> `smooth_phi0` replaces the O2 demand a with
> n_req = [ln(1 + e^(k0 a)) - ln2 sech(k0 a)] / k0, a transition about 1/k0
> wide at zero fuel: n_req(0) = 0, half the fuel burns as phi -> 0, and
> n_req = a to round-off once k0 a > ~40, so T_ad matches the unsmoothed
> value there (#1037; the softplus before it left ln2/k0 = 3.5e-5 mol O2 per
> mol unburnt at every phi, -0.3 to -0.6 K on T_ad).

### Stoichiometry & Equivalence Ratio
```cpp
constexpr double COMPLETE_COMBUSTION_NO_FUEL_TOL = 1.0e-12;

double oxygen_required_per_mol_fuel(std::size_t fuel_index);   // mol O2/mol, x + y/4 - z/2 (>= 0)
double oxygen_required_per_kg_fuel(std::size_t fuel_index);    // kg O2/kg
double oxygen_required_per_mol_mixture(const std::vector<double>& X);
double oxygen_required_per_kg_mixture(const std::vector<double>& X);
double dryair_required_per_mol_fuel(std::size_t fuel_index);
double dryair_required_per_kg_fuel(std::size_t fuel_index);
double dryair_required_per_mol_mixture(const std::vector<double>& X);
double dryair_required_per_kg_mixture(const std::vector<double>& X);

// Elemental phi = (2 n_C + n_H / 2) / n_O over ALL atoms of the mixture
// (CO2/H2O count, so a burnt mixture keeps its phi; dry air reads 0.0019 from
// its CO2). 0 without C/H; 1e9 without O.
double equivalence_ratio(const std::vector<double>& X);
double equivalence_ratio_mass(const std::vector<double>& Y);

// Two-stream phi = (F/O) / (F/O)_st, (F/O)_st from the fuel stream's O2 demand
// and the oxidizer stream's O2 (O2 in the fuel stream, fuel in the oxidizer
// stream are not counted).
double equivalence_ratio_mole(const std::vector<double>& X_mix,
                              const std::vector<double>& X_fuel,
                              const std::vector<double>& X_ox);
double equivalence_ratio_mass(const std::vector<double>& Y_mix,
                              const std::vector<double>& Y_fuel,
                              const std::vector<double>& Y_ox);
std::vector<double> set_equivalence_ratio_mole(double phi, const std::vector<double>& X_fuel,
                                               const std::vector<double>& X_ox);  // phi > 0, finite
std::vector<double> set_equivalence_ratio_mass(double phi, const std::vector<double>& Y_fuel,
                                               const std::vector<double>& Y_ox);

// Bilger mixture fraction (two-stream, mass basis)
double bilger_beta(const std::vector<double>& Y);
double bilger_mixture_fraction(const std::vector<double>& Y, const std::vector<double>& Y_F,
                               const std::vector<double>& Y_O);   // clamped to [0, 1]
double bilger_mixture_fraction_from_moles(const std::vector<double>& X,
                                          const std::vector<double>& X_F,
                                          const std::vector<double>& X_O);
double bilger_stoich_mixture_fraction_mass(const std::vector<double>& Y_F,
                                           const std::vector<double>& Y_O);
double bilger_Z_from_equivalence_ratio_mass(double phi, const std::vector<double>& Y_F,
                                            const std::vector<double>& Y_O);
double equivalence_ratio_from_bilger_Z_mass(double Z, const std::vector<double>& Y_F,
                                            const std::vector<double>& Y_O);

// LHV, H2O as vapour [J/mol fuel mixture], [J/kg fuel mixture]
double fuel_lhv_molar(const std::vector<double>& X_fuel, const double reference_temperature = 298.15);
double fuel_lhv_mass(const std::vector<double>& X_fuel, const double reference_temperature = 298.15);
```

### Complete Combustion Solvers
```cpp
// T, P finite and > 0, X finite (std::invalid_argument otherwise).
State complete_combustion(const State& in, bool smooth_phi0 = false, bool smooth_phi1 = false,
                          double k0 = SMOOTHING_K_PHI0, double k1 = SMOOTHING_K_PHI1);
State complete_combustion_isothermal(const State& in, bool smooth_phi0 = false,
                                     bool smooth_phi1 = false, double k0 = SMOOTHING_K_PHI0,
                                     double k1 = SMOOTHING_K_PHI1);
std::vector<double> complete_combustion_to_CO2_H2O(const std::vector<double>& X,
                                                   bool smooth_phi0 = false, bool smooth_phi1 = false,
                                                   double k0 = SMOOTHING_K_PHI0,
                                                   double k1 = SMOOTHING_K_PHI1);
// ... and an overload with `double& fuel_burn_fraction` after X.

// The same products with the analytic Jacobian dX_b/dX (#716): one
// implementation with the value. Smoothed, the phi = 1 softmin applies at
// every r and the O2 left is X_O2 - f n_req, so the band conserves atoms.
struct CompleteCombustionJacobian { std::vector<double> X_b; std::vector<std::vector<double>> dXb_dX; };
CompleteCombustionJacobian complete_combustion_products_and_jacobian(
    const std::vector<double>& X, bool smooth_phi0 = true, bool smooth_phi1 = true,
    double k0 = SMOOTHING_K_PHI0, double k1 = SMOOTHING_K_PHI1);
```

### Streams and CombustionState
```cpp
Stream set_fuel_stream_for_phi(double phi, const Stream& fuel, const Stream& oxidizer);
// Brent inverse solvers on complete combustion (targets finite; out-of-range -> invalid_argument):
Stream set_fuel_stream_for_Tad(double T_ad_target, const Stream& fuel, const Stream& oxidizer,
                               double tol = 1.0, std::size_t max_iter = 100,
                               bool lean = true, double phi_max = 10.0);
Stream set_fuel_stream_for_O2(double X_O2_target, const Stream& fuel, const Stream& oxidizer,
                              double tol = 1e-6, std::size_t max_iter = 100);
Stream set_fuel_stream_for_O2_dry(double X_O2_dry_target, const Stream& fuel, const Stream& oxidizer,
                                  double tol = 1e-6, std::size_t max_iter = 100);
Stream set_fuel_stream_for_CO2(double X_CO2_target, const Stream& fuel, const Stream& oxidizer,
                               double tol = 1e-6, std::size_t max_iter = 100);
Stream set_fuel_stream_for_CO2_dry(double X_CO2_dry_target, const Stream& fuel, const Stream& oxidizer,
                                   double tol = 1e-6, std::size_t max_iter = 100);
Stream set_oxidizer_stream_for_Tad(double T_ad_target, const Stream& fuel, const Stream& oxidizer,
                                   double tol = 1.0, std::size_t max_iter = 100,
                                   bool lean = true, double phi_max = 10.0);
Stream set_oxidizer_stream_for_O2(double X_O2_target, const Stream& fuel, const Stream& oxidizer,
                                  double tol = 1e-6, std::size_t max_iter = 100);
Stream set_oxidizer_stream_for_O2_dry(double X_O2_dry_target, const Stream& fuel, const Stream& oxidizer,
                                      double tol = 1e-6, std::size_t max_iter = 100);
Stream set_oxidizer_stream_for_CO2(double X_CO2_target, const Stream& fuel, const Stream& oxidizer,
                                   double tol = 1e-6, std::size_t max_iter = 100);
Stream set_oxidizer_stream_for_CO2_dry(double X_CO2_dry_target, const Stream& fuel, const Stream& oxidizer,
                                       double tol = 1e-6, std::size_t max_iter = 100);

// Products at T_ad; fuel_burn_fraction = min(1, 1/phi) for Complete.
// _from_streams: T and P of mix({fuel, ox}) (the lowest inlet P), phi from the mass flows.
CombustionState combustion_state(const std::vector<double>& X_fuel, const std::vector<double>& X_ox,
                                 double phi, double T_reactants, double P,
                                 const std::string& fuel_name = "",
                                 CombustionMethod method = CombustionMethod::Complete,
                                 bool smooth_phi0 = false, bool smooth_phi1 = false,
                                 double k0 = SMOOTHING_K_PHI0, double k1 = SMOOTHING_K_PHI1);
CombustionState combustion_state_from_streams(const Stream& fuel_stream, const Stream& ox_stream,
                                              const std::string& fuel_name = "",
                                              CombustionMethod method = CombustionMethod::Complete,
                                              bool smooth_phi0 = false, bool smooth_phi1 = false,
                                              double k0 = SMOOTHING_K_PHI0,
                                              double k1 = SMOOTHING_K_PHI1);
// Both also take a PressureLossCorrelation after `method`: P_out = P (1 - xi(ctx)).

struct PressureLossContext {
    const State& state_in;                  // inlet T, P, X
    double phi, T_ad;
    const std::vector<double>& X_products;
    const std::vector<double>& Y_products;
    double theta;                           // T_ad / T_in - 1
    double mdot_fuel, mdot_air, mdot_total; // 0 in the phi-based call
};
// mdot_total: the arriving streams' total, the flow the combustor mixes and
// burns (#1239); a leaving stream is not in it.

using PressureLossCorrelation = std::function<std::tuple<double, double>(const PressureLossContext &)>;
```

---

## Combustor Pressure Loss (combustor_loss.h)

The built-in combustor losses as a fraction of the inlet total pressure,
`Pt_out = Pt_in (1 - xi)`, with every partial (#718). The Python classes in
`combaero.network.pressure_loss` call these, and `PressureLossElement` builds
its Jacobian from the partials.

```cpp
struct CombustorLossResult {
    double xi, dxi_dtheta, dxi_dmdot, dxi_dTt_in, dxi_dPt_in;
    std::vector<double> dxi_dY;  // per inlet mass fraction; empty for the fraction family
};
// xi = (k theta + xi0) g(|mdot|/m_ref), g = 1 - (1 - r^2)^3 below r = 1; m_ref <= 0: g = 1
CombustorLossResult combustor_fraction_loss(double theta, double mdot, double k,
                                            double xi0, double m_ref);
// xi = (k theta + zeta0) mdot^2 R Tt_in / (2 area^2 Pt_in^2 MW(Y_in)): Lefebvre's pressure-loss
// factor, total-total at low Mach (the dynamic head at the inlet stagnation state, over Pt_in)
CombustorLossResult combustor_head_loss(double theta, double mdot, double Tt_in, double Pt_in,
                                        const std::vector<double>& Y_in,
                                        double k, double zeta0, double area);
```

`pressure_loss_compose` is the composition point of `PressureLossElement`'s
loss models (#725): one call returns xi and every partial for any built-in
model, over the two kernels above. The model's own inputs are a generic vector
`x` (`x[PRESSURE_LOSS_INPUT_THETA]` = theta), so a model that reads more (a
loss map over theta and fuel splits) is another kind, not a new field on every
caller. The element forms the residual and maps the partials onto unknowns.

```cpp
constexpr std::size_t PRESSURE_LOSS_INPUT_THETA = 0;
enum class PressureLossKind { Fraction, Head };  // combustor_fraction_loss / combustor_head_loss
struct PressureLossModel { PressureLossKind kind; double k, base, m_ref, area; };  // base: xi0 or zeta0
struct PressureLossInputs {
    double mdot, Tt_in, Pt_in;
    std::vector<double> Y_in;  // mass fractions the state partials are by
    std::vector<double> X_in;  // mole fractions the value (and dxi_dx) reads; empty: Y_in
    std::vector<double> x;     // model inputs, theta first
};
struct PressureLossResult {
    double xi, dxi_dmdot, dxi_dTt_in, dxi_dPt_in;
    std::vector<double> dxi_dY, dxi_dx;  // dxi_dx: the size of x
};
// k = 0: theta not read (x may be empty); Fraction with m_ref <= 0: mdot not read.
// Throws std::invalid_argument for k != 0 with an empty x.
PressureLossResult pressure_loss_compose(const PressureLossModel& model,
                                         const PressureLossInputs& inputs);
```

`loss_reversal` is the zero-flow turn of a loss that holds at any flow (#1578):
the curve `ratio = tanh(m / (2 width))`, ratio the drop over the full loss, as a
function of `drop_ratio + mdot / step`. `step` moves no root. A row
`drop_ratio - loss_reversal(drop_ratio, mdot, width, step).ratio = 0` has the curve's
roots and slopes in both unknowns on both sides of the turn.

```cpp
struct LossReversal { double ratio, dratio, dmdot; };  // -, d/d drop_ratio, d/d mdot
LossReversal loss_reversal(double drop_ratio, double mdot, double width, double step);  // width, step [kg/s] > 0
```

---

## Chemical Equilibrium (equilibrium.h)

> **Scope: a partial equilibrium, by design.** The equilibrium starts from
> complete combustion and then equilibrates steam reforming of each
> hydrocarbon (both ways: methanation forms them from CO and H2), the
> water-gas shift and NH3 synthesis and decomposition 2 NH3 = N2 + 3 H2
> (#759, #1314, #1241). Its products are CO2, H2O, CO, H2, the hydrocarbons,
> NH3, N2 and the inert Ar. There is no dissociation (no O, H, OH), no
> oxidised nitrogen (no NO, NO2 or N2O, so there is no NOx and no thermal-NO
> heat release) and no soot. Within that set it is the full equilibrium:
> where the burned state holds a reducing species (H2, CO, a hydrocarbon or
> NH3), reforming runs wherever carbon and hydrogen are present and NH3
> synthesis wherever nitrogen and hydrogen are, at any amount, so nothing
> switches as a trace goes to zero. A burned state with none (a complete
> lean burn, a fuel-free mix) is left as it is, as in 0.12.0 bit for bit.
> Against Cantera on the same species and data, rich states without O2
> dissociation match to 1e-3 K (H2/CO at phi 14 and 32.7 bar: 1223.855 K,
> 5 % CH4, where 0.12.0's 1e-10 cut gave 903.4 K). Up to 0.12.0 reforming
> and NH3 decomposition ran only above 1e-10 of the burned state
> (`EQUILIBRIUM_HC_MIN_FRACTION`, `EQUILIBRIUM_NH3_MIN_FRACTION`, removed).
> Equilibrium amounts below the normal double range (n-heptane at about
> 1e-391 beside a 1e-15 fuel trace in warm air) are held at exactly 0, their
> reaction run to completion (#1241). For dissociation, NOx or soot, use
> Cantera.
>
> **Adding a species does not extend the equilibrium.** The reaction set is
> written for the current species table. A species added to it (NO, NO2, OH, ...)
> would sit in the mixture at its fed amount, uncounted by any reaction, and its
> Jacobian would be zero. `python/tests/test_equilibrium_scope.py` pins the
> species table so the addition fails until this is decided.

```cpp
// Combustion equilibrium (adiabatic): complete combustion with the phi = 1
// softmin always on (#1048; T is C1 through stoichiometric), then reforming + WGS
EquilibriumResult combustion_equilibrium(const State& reactants, bool smooth_phi0 = true,
                                         double k0 = SMOOTHING_K_PHI0);

// With analytic derivatives (#716): one implicit-function solve on the joint
// extents (reforming per hydrocarbon, WGS, NH3 decomposition; #759, #1314)
// and the adiabatic root; a
// reaction with an absent species keeps a zero derivative. Throws
// std::runtime_error where the equilibrium does not converge (#1262).
struct EquilibriumJacobian {
    State state; double dT_dT_in, dT_dP; std::vector<double> dT_dX;
    std::vector<std::vector<double>> dXout_dX; std::vector<double> dXout_dT_in, dXout_dP;
};
// dX_dir (#1241): where the burned state lacks a species an arriving reactant
// feeds (fuel reaching a fuel-free mix, air reaching a fuel-only one, carbon
// reaching a carbon-free burn), T has a one-sided slope along each direction
// but, in dry air, no matrix holds them (the slopes along two fuels do not
// add). Given dX_dir, the trace states taking that limit are seeded along it,
// and dT_dX . dX_dir is its slope; elsewhere dX_dir changes nothing. The
// combustor kernel passes each zero-flow stream's mixing direction. The
// limit is taken by stepping the trace down by 100 until the derivatives
// settle (REFORMING_JACOBIAN_LIMIT_RTOL, 1e-8). Except NH3 synthesis switched
// on by N2 fed into a nitrogen-free state, alone (#1475) or with another
// reaction (#1492): NH3 forms as sqrt(n_N2) there, its limit is far off any
// real step, and the slope is taken at a practical trace of N2 instead
// (REFORMING_NH3_PRACTICAL_TRACE, 3e-9 of the total).
EquilibriumJacobian combustion_equilibrium_and_jacobian(const State& reactants, bool smooth_phi0 = true,
                                                        double k0 = SMOOTHING_K_PHI0,
                                                        const std::vector<double>* dX_dir = nullptr);

// Shift and reforming reactions
EquilibriumResult wgs_equilibrium(const State& in);
EquilibriumResult wgs_equilibrium_adiabatic(const State& in);
EquilibriumResult reforming_equilibrium(const State& in);
EquilibriumResult reforming_equilibrium_adiabatic(const State& in);
```

---

## Stagnation / Static Conversions (stagnation.h)

```cpp
double h0_from_static(double h_static_J_per_kg, double v);
double v_from_h0(double h0, double h_static_J_per_kg);
double mach_number(double v, double T, const std::vector<double>& X);

double Tt_from_static(double T, double M, const std::vector<double>& X,
                      double tol = 1e-8, std::size_t max_iter = 50);
double Tt_from_static_v(double T, double v, const std::vector<double>& X,
                        double tol = 1e-8, std::size_t max_iter = 50);
double Pt_from_static(double P, double T, double M, const std::vector<double>& X,
                      double tol = 1e-8, std::size_t max_iter = 50);
double T_from_stagnation(double Tt, double M, const std::vector<double>& X,
                         double tol = 1e-8, std::size_t max_iter = 50);
double P_from_stagnation(double Pt, double Tt, double M, const std::vector<double>& X,
                         double tol = 1e-8, std::size_t max_iter = 50);
// Removed in 0.9.0 (#782): the T0_from_static, T0_from_static_v,
// P0_from_static forwarders (use the Tt/Pt names above), solve_P0_from_mdot
// (compressible.h; use solve_Pt_from_mdot) and T0_/P0_from_static_and_jacobian_M
// (solver_interface.h; use Tt_/Pt_from_static_and_jacobian_M).

double T_adiabatic_wall(double T_static, double v, double T, double P,
                        const std::vector<double>& X, bool turbulent = true);
double T_adiabatic_wall_mach(double T_static, double M, double T, double P,
                             const std::vector<double>& X, bool turbulent = true);
double recovery_factor(double Pr, bool turbulent = true);

double bulk_velocity(double m_dot, double rho, double area);
double kinetic_energy(double v);

std::tuple<double, double> stagnation_from_static(
    double T, double P, double v,
    const std::vector<double>& X,
    double tol = 1e-8, std::size_t max_iter = 50);

// Static state of a duct station from stagnation Tt, static P and mass flux
// G = |m_dot|/A (#576): T from h(Tt) = h(T) + (G R T / P)^2 / 2 (unique root),
// lnPtP = ln(Pt/P) = (s(Tt) - s(T))/R, Mach, and partials in Tt, P and G.
struct ChamberStaticState {
    double T, dT_dTt, dT_dP, dT_dG;
    double lnPtP, dln_dTt, dln_dP, dln_dG;
    double M;
};
ChamberStaticState chamber_static_state(double Tt, double P, double G,
                                        const std::vector<double>& X);
// Its mole-fraction gradients at fixed Tt, P, G (#743): dT_dX, dlnPtP_dX
// (map with mole_gradient_to_mass). Implicit function theorem on the energy
// balance; closed-form species h, s and R.
struct ChamberStaticStateDX { std::vector<double> dT_dX, dlnPtP_dX; };
ChamberStaticStateDX chamber_static_state_dX(double Tt, double P, double G,
                                            const std::vector<double>& X);

// The SONIC static state of flux G at stagnation Tt (#637): T* from
// h(Tt) - h(T*) = a*^2 / 2, P* = G sqrt(R T* / gamma*), with dT*/dTt,
// dP*/dTt and dP*/dG. A chamber discharging into a reservoir cannot sit
// below P*.
struct SonicStaticState { double T, P, dT_dTt, dP_dTt, dP_dG; };
SonicStaticState sonic_static_state(double Tt, double G, const std::vector<double>& X);

// Static state at a duct inlet fed from stagnation (Tt, Pt) at mass flux G
// (#636): chamber_static_state at the static P whose isentropic stagnation
// pressure is Pt (bracketed Newton on the subsonic branch [P*, Pt]). Above
// the choked flux: the sonic state, choked = true, no G dependence. Tt and Pt
// are floored at thermo::T_FLOOR / thermo::P_FLOOR (partials 0 there). The
// network's duct heat transfer is evaluated at this state, not at the feed
// node's (stagnation) T.
struct DuctStaticState {
    double T, P, rho, M;
    double dT_dTt, dT_dPt, dT_dG;
    double dP_dTt, dP_dPt, dP_dG;
    double drho_dTt, drho_dPt, drho_dG;
    bool choked;
    // The mass flux the state was evaluated at, and its partials: G itself
    // (dGeff_dG = 1) from duct_static_state; the bent flux from
    // duct_htc_static_state.
    double G_eff, dGeff_dTt, dGeff_dPt, dGeff_dG;
};
DuctStaticState duct_static_state(double Tt, double Pt, double G,
                                  const std::vector<double>& X);

// Near-sonic smooth bend on G_eff for duct heat-transfer evaluation (#551):
// identical to duct_static_state below (1 - 2*kDuctHtcSonicMargin) * G*,
// bending C1 onto (1 - kDuctHtcSonicMargin) * G* above it.
constexpr double kDuctHtcSonicMargin = 1e-3;
DuctStaticState duct_htc_static_state(double Tt, double Pt, double G,
                                      const std::vector<double>& X);

// duct_htc_static_state's mass-fraction gradients at fixed Tt, Pt, G (#717):
// the implicit energy/entropy balances, plus the near-choke bent flux.
struct DuctStaticStateDY { std::vector<double> dT_dY, dP_dY, drho_dY, dGeff_dY; };
DuctStaticStateDY duct_htc_static_state_dY(double Tt, double Pt, double G,
                                           const std::vector<double>& X,
                                           const DuctStaticState& state);  // the solved htc state
```

---

## Compressible Flow (compressible.h)

> [!IMPORTANT]
> All compressible solvers assume **ideal-gas** behavior with variable properties (gamma and Cp are recalculated at each state).
> **Choking**: Functions return a `choked` flag. If true, the mass flow is limited by the sonic condition at the throat.

### Results Structs
```cpp
struct CompressibleFlowSolution {
    State stagnation;
    State outlet;
    double v;
    double M;
    double mdot;
    bool choked;
};

struct FannoStation {
    double x, P, T, rho, u, M, h, s, f, Re;
};

struct FannoSolution {
    State inlet, outlet;
    double mdot, h0, L, D, f, f_avg, Re_in;
    bool choked;
    double L_choke;
    std::vector<FannoStation> profile;
};
```

### Solvers
```cpp
// The isentropic static T goes to its root however small (#935; it was held
// at thermo::T_FLOOR = 10 K, not a root, below P/Pt ~ 1e-5, and before that at
// 200 K, which zeroed the flow from a stagnation state at or below 200 K, #552)
// and has no upper bound (a 6000 K cap read a hotter stream's density at
// 6000 K, #626); likewise the stagnation conversions (stagnation.h). Below
// thermo::T_LOG_STEP the Newton steps in ln T.
CompressibleFlowSolution nozzle_flow(double Tt, double Pt, double P_back,
                                     double A_eff, const std::vector<double>& X,
                                     double tol = 1e-8, std::size_t max_iter = 50);

FannoSolution fanno_channel(double T_in, double P_in, double u_in, double L, double D,
                          double f, const std::vector<double>& X,
                          std::size_t n_steps = 100, bool store_profile = false);

FannoSolution fanno_channel(const State& inlet, double u_in, double L, double D,
                          double f, std::size_t n_steps = 100, bool store_profile = false);

FannoSolution fanno_channel_rough(double T_in, double P_in, double u_in, double L, double D,
                                double roughness, const std::vector<double>& X,
                                const std::string& correlation = "haaland",
                                double f_multiplier = 1.0,
                                std::size_t n_steps = 100, bool store_profile = false);

FannoSolution fanno_channel_rough(const State& inlet, double u_in, double L, double D,
                                double roughness, const std::string& correlation = "haaland",
                                double f_multiplier = 1.0,
                                std::size_t n_steps = 100, bool store_profile = false);
```

### Quasi-1D Nozzle Flow
```cpp
// Area function type: A(x) returning area [m²] at position x [m]
using AreaFunction = std::function<double(double)>;

struct NozzleStation {
    double x, A, P, T, rho, u, M, h;
};

struct NozzleSolution {
    State inlet, outlet;
    double mdot, h0, Tt, Pt;
    bool choked;
    double x_throat, A_throat;
    std::vector<NozzleStation> profile;
};

NozzleSolution nozzle_quasi1d(double Tt, double Pt, double P_exit,
                             const AreaFunction& area_func,
                             double x_start, double x_end,
                             const std::vector<double>& X,
                             std::size_t n_stations = 100,
                             double tol = 1e-8, std::size_t max_iter = 50);

NozzleSolution nozzle_quasi1d(double Tt, double Pt, double P_exit,
                             const std::vector<std::pair<double, double>>& area_profile,
                             const std::vector<double>& X,
                             std::size_t n_stations = 100,
                             double tol = 1e-8, std::size_t max_iter = 50);

NozzleSolution nozzle_quasi1d_poly(double Tt, double Pt, double P_exit,
                                  const std::vector<double>& area_coeffs,
                                  double x_start, double x_end,
                                  const std::vector<double>& X,
                                  std::size_t n_stations = 100,
                                  double tol = 1e-8, std::size_t max_iter = 50);

NozzleSolution nozzle_cd(double Tt, double Pt, double P_exit,
                         double A_inlet, double A_throat, double A_exit,
                         double x_throat, double x_exit,
                         const std::vector<double>& X,
                         std::size_t n_stations = 100,
                         double tol = 1e-8, std::size_t max_iter = 50);
```

### Inverse Solvers
```cpp
double solve_A_eff_from_mdot(double Tt, double Pt, double P_back, double mdot_target,
                             const std::vector<double>& X,
                             double tol = 1e-8, std::size_t max_iter = 50);

double solve_P_back_from_mdot(double Tt, double Pt, double A_eff, double mdot_target,
                             const std::vector<double>& X,
                             double tol = 1e-8, std::size_t max_iter = 50);

double solve_Pt_from_mdot(double Tt, double P_back, double A_eff, double mdot_target,
                         const std::vector<double>& X,
                         double tol = 1e-8, std::size_t max_iter = 50);
```

### Utility Functions
```cpp
double critical_pressure_ratio(double Tt, double Pt, const std::vector<double>& X,
                               double tol = 1e-8, std::size_t max_iter = 50);

double mach_from_pressure_ratio(double Tt, double Pt, double P,
                               const std::vector<double>& X,
                               double tol = 1e-8, std::size_t max_iter = 50);

double mass_flux_isentropic(double Tt, double Pt, double P,
                             const std::vector<double>& X,
                             double tol = 1e-8, std::size_t max_iter = 50);

double fanno_max_length(double T_in, double P_in, double u_in,
                       double D, double f, const std::vector<double>& X,
                       double tol = 1e-6, std::size_t max_iter = 100);
```

Inner solves that reach their iteration cap without converging throw
`std::runtime_error` naming the function and the last residual, rather than
return the last iterate (#868): the isentropic and Fanno-march static-T
Newtons, the Fanno marches themselves (step budget), `Tt_from_static_v`,
`T_from_stagnation`, `chamber_static_state`, `sonic_static_state`, the merge
face fixed point, `friction_colebrook`, and the bracketed solves (Fanno
`static_T`, `fanno_inlet_mach`, area-change, `pipe_equivalent_c`,
`jobson_expansibility`) unless their bracket or last step has closed to
`inner_solve::kCapAcceptRel` (1e-10, `inner_solve.h`). The static-T solves have
no floor: a root below the former 10 K `T_FLOOR` is returned as such (#935). The Fanno-Mach `brent`
throws when called without a sign change. Audit and the solves left as they
are: `docs/archive/AUDIT_868_INNER_SOLVES.md`.

The inverse solvers refuse non-positive inputs (`std::invalid_argument`);
`solve_P_back_from_mdot` throws `std::runtime_error` above the choked flow and
`solve_A_eff_from_mdot` when `P_back >= Pt`. `fanno_max_length` is
`fanno_length_between(G, Tt, M_in, 1, X, D, 0, "fixed", f)` at the inlet flux
and stagnation temperature (`tol`, `max_iter` unused) and throws for
`u_in <= 0` or `f <= 0`.

### Fanno flow integrated in Mach number (`fanno_mach.h`)

At fixed mass flux G and stagnation temperature Tt the station state is
algebraic in M (energy `h(T) + M^2 a^2/2 = h(Tt)`; `u = M a`, `rho = G/u`,
`P = rho R T`), so momentum leaves one smooth integral,
`dx/dM = -(P' + G u') 2D / (f G u)`, which is 0 at M = 1. L* is exact (no
cutoff Mach, no gradient floor); the integral is a fixed 4-panel x 12-point
Gauss-Legendre rule in `s = 1/M^2`, smooth in its arguments.

```cpp
FannoMachState fanno_state_at_mach(double G, double Tt, double M, const std::vector<double>& X);
double fanno_dx_dmach(double G, double Tt, double M, const std::vector<double>& X, double D,
                      double roughness, const std::string& friction_model,
                      double f_multiplier = 1.0);  // "fixed": constant Darcy f = f_multiplier
double fanno_length_between(double G, double Tt, double M1, double M2,
                            const std::vector<double>& X, double D, double roughness,
                            const std::string& friction_model, double f_multiplier = 1.0);  // [m]
double fanno_inlet_mach(double Pt, double Tt, double G, const std::vector<double>& X);
double fanno_sonic_mass_flux(double Pt, double Tt, const std::vector<double>& X);
FannoDuctResult fanno_duct(double Pt, double Tt, double G, const std::vector<double>& X,
                           double L, double D, double roughness,
                           const std::string& friction_model, double f_multiplier = 1.0);
double fanno_choked_mass_flux(double Pt, double Tt, const std::vector<double>& X, double L,
                              double D, double roughness, const std::string& friction_model,
                              double f_multiplier = 1.0);  // G with L* = L

// Mass flux from (Pt0, Tt0) against P_target -- the duct's exit stagnation
// pressure if exit_total, else its exit static -- with dG/dPt0, dG/dTt0,
// dG/dP_target. Monotone in P_target, saturating exactly at the choked flux
// (choked = true, dG/dP_target = 0); 0 at or below zero drive. Below
// kFannoFlowDriveFloor = 1 Pa, out.choked is always false (G < at.G and
// dG/dP_target < 0). Registered viscous friction models solve the low-Mach
// viscous/inertial balance directly in drive (recovering exact Hagen-Poiseuille
// as drive -> 0 whenever chi = dp_inc(at.G) / kFannoFlowDriveFloor >=
// kFannoLowMachDropHi = 0.25, which holds for every unchoked real-gas duct
// since the Fanno sonic limit (2/(gamma+1))^((gamma+1)/(gamma-1)) >= 0.316)
// and hand off C1 to the floor state via a shape-preserving rational cubic
// (#1216), blending smoothly across a chosen binary octave inside the derived
// sonic bound (chi in [kFannoLowMachDropLo = 0.125, kFannoLowMachDropHi = 0.25])
// into the odd cubic of flow_drive_floor.h when vanishing length (L -> 0) or
// f_multiplier -> 0 chokes the duct deep below 1 Pa, and across
// f_multiplier in [kFannoLowMachFmultLo = 1e-7, kFannoLowMachFmultHi = 1e-6]
// (a user-switch gate shared with fanno_rayleigh_channel_flow via
// apply_sub_floor_blend) so f_multiplier -> 0+ agrees with f_multiplier = 0 on
// the 1 Pa odd cubic while physical short ducts and tuners (f_multiplier >=
// 1e-6) stay on #1216's low-Mach closure bit-for-bit (#1385); fixed/frictionless
// ducts use the odd cubic directly.
// Above the floor, tiny friction (delta_est in
// [kFannoSmallFricLo = 1e-11, kFannoSmallFricHi = 1e-10]) blends C2-smoothly
// into a cancellation-free adiabatic entropy solver in dT = Tt0 - T (#1355, #1385).
// At exactly zero drive G = 0 with the branch's finite slope in dG/dP_target
// and dG/dPt0 (#1209), where M_in and M_exit are re-evaluated at the blended G
// (#1017) and M_exit_root keeps the floor root's exit Mach (the warm start for
// M_exit_guess). Unchoked it solves for
// the exit Mach (P_exit is linear in G at fixed M, so G(M_exit) is explicit)
// and differentiates implicitly, well conditioned up to the choke.
// dY_directions: mass-fraction directions v; dG_ddir returns dG/ds along each
// (Y -> Y + s v, X renormalised), exact: forward mode along v through the
// mixture's cp, h, MW and viscosity, about one length integral per direction
// (#1311; the Fanno-Rayleigh kernel's march likewise, #1310). Linear in v, and
// for an absent species the one-sided derivative as it enters. A
// unit vector e_k gives dG/dY_k at fixed others. ChannelElement passes an
// orthonormal basis of its feeding node's dY/dx -- usually one vector -- and
// projects back onto "{node}.Y[k]" keys. with_derivatives = false computes G,
// choked and the Mach numbers only (a residual-only evaluation).
FannoChannelFlow fanno_channel_flow(double Pt0, double Tt0, const std::vector<double>& X,
                                    double P_target, bool exit_total, double L, double D,
                                    double roughness, const std::string& friction_model,
                                    double f_multiplier = 1.0, double M_exit_guess = -1.0,
                                    const std::vector<std::vector<double>>& dY_directions = {},
                                    bool with_derivatives = true);
```

### Fanno-Rayleigh: friction and heat (`fanno_mach.h`, #551)

The same duct with Tt rising linearly from `Tt0` to `Tt_exit`. Exactly, for a
thermally perfect gas, `P_M + G u_M = -G a cv (1 - M^2) / (k M^2)` with
`k = cp(T) + M^2 a da/dT`, so momentum gives `dM/dx` with a heat term; heat
moves M either way, so the march is in x, of `theta = M^2 - M^4/2`
(`(1 - zeta)/2`, `zeta = (1 - M^2)^2`), regular at sonic and full relative
precision at low Mach. Fixed RK4, 32 steps on a grid set by the two end
temperatures (`docs/archive/FANNO_FORWARD_GRID_1387.md`).

The choked flux is set by where the duct goes sonic: at its **exit** (a
backward march from M = 1 at L meets the isentropic inlet -- smooth), at an
interior **throat**, or at its **inlet**: the largest flux whose inlet
trajectory reaches the exit subsonic. Every reachable sonic point is a
candidate (the exit, each rise of the sonic-line slope through zero, the
inlet), and the duct chokes at the smallest valid one. A throat is marched
back from its sonic singular point x* on a grid fine at both ends, and a
near-sonic stretch of the trajectory gets its own segment. The derivatives
are exact in every mode (#1334; record in
docs/archive/FANNO_SONIC_THROAT_1334.md). Checked against the
Fanno kernel at zero heat (<= 1e-7 in G) and Rayleigh algebra at zero
friction (<= 1e-8 in exit Mach). A call with derivatives takes a median
20-40 ms on exit and sonic-inlet ducts and 60-115 ms on interior-throat ducts
(the harness's F1 draw, on a loaded machine; ratios against main are in the
record).

**Root choice: the start-up convention (#1307).** Cooling raises the duct's
Pt, so its needed drive can rise from zero flow to a peak and fall back. Below
that peak a cooled duct has a subsonic root, and where the exit pressure at
the choked flux reaches the target, choked flow as well: it is **bistable**.
The jump to the choke as `Tt_exit` or `L` moves the peak below the drive is a
saddle-node of the model (the two subsonic roots merge and vanish), so no
continuous root choice removes it. `fanno_rayleigh_channel_flow` returns the
first stable root from zero flow: the state a slow ramp from rest reaches. A
steady solve has no history, so the other state is not less likely, only not
the start-up one. `fanno_rayleigh_choked_alternative` says whether choked flow
also holds against `P_target` (`admissible`: the exit pressure at the choked
flux, total if `exit_total`, is at or above it; `exit_margin` is that pressure
minus `P_target`; with no forward drive, not admissible, `G` 0 and
`exit_margin` NaN). With no forward drive, `pressure_gain` says whether a
forward flow reaches `P_target` all the same (#1406): with `Tt_exit` held
below `Tt0` cooling raises the total pressure, and on a strongly cooled duct
the exit pressure at a forward flux can end above `Pt0` (up to 1.25 `Pt0`).
The channel flow returns no flow there by decision: that branch has
dG/dP_target > 0, a negative resistance, statically unstable between two
plenums. The verdict is exact for the boundary values given, with
`Tt_exit` held. In a network the end states move with the flow, so it does not
say whether the network has a choked solution (#1338). It costs one choke
solve and one march, so it is for reporting a solution, never a residual. On Pt0 1e5 Pa, Tt0 400 K, L = D = 1 cm
the fold sits at drives of a few Pa (a 7.9x jump in G at 1.5 Pa, 2.5x at
10 Pa). Choosing between the states from the network's stability is out of
scope. Known limit of the same scan: a fold below the cold scan's starting
flux, e^-7 Gc, is not seen (#1207).

```cpp
FannoRayleighMarch fanno_rayleigh_march(double G, double Pt0, double Tt0, double Tt_exit,
                                        const std::vector<double>& X, double L, double D,
                                        double roughness, const std::string& friction_model,
                                        double f_multiplier = 1.0);
// {M_in, M_exit, zeta_min (<= 0: choked), zeta_peak, P_exit, Pt_exit, T_exit}
double fanno_rayleigh_choked_mass_flux(double Pt0, double Tt0, double Tt_exit,
                                       const std::vector<double>& X, double L, double D,
                                       double roughness, const std::string& friction_model,
                                       double f_multiplier = 1.0);
// {admissible, G (choked flux), exit_margin [Pa], pressure_gain}: whether choked flow also
// holds (#1307); with no forward drive, whether a forward flow reaches P_target (#1406).
FannoChokedAlternative fanno_rayleigh_choked_alternative(double Pt0, double Tt0, double Tt_exit,
                                                         const std::vector<double>& X,
                                                         double P_target, bool exit_total,
                                                         double L, double D, double roughness,
                                                         const std::string& friction_model,
                                                         double f_multiplier = 1.0);
// fanno_channel_flow's contract plus dG_dTt_exit; G_guess warm-starts the root.
FannoChannelFlow fanno_rayleigh_channel_flow(double Pt0, double Tt0, double Tt_exit,
                                             const std::vector<double>& X, double P_target,
                                             bool exit_total, double L, double D,
                                             double roughness, const std::string& friction_model,
                                             double f_multiplier = 1.0, double G_guess = -1.0,
                                             const std::vector<std::vector<double>>& dY_directions = {},
                                             bool with_derivatives = true);
```

The flux is the root on the branch continuous from zero flow, 0 at or below
zero drive. Limit: a cooled duct's Rayleigh gain can outgrow its friction --
not under Reynolds analogy (NTU ~ f L/2D keeps it below half), but in a short
duct with entrance-enhanced heat transfer and fully developed friction (an
impingement crossflow segment, L/D 1.3). At a fixed Tt_exit its exit Pt then
rises with flow and no flow matches a pressure drop; developing-flow friction
is the consistent closure.

The root is the FIRST fall of the exit-pressure excess as G rises from zero.
Where a cooled duct's needed drive peaks and turns back down (at a laminar
friction range or near the choke), G rises continuously with the drive up to
the peak and then jumps to the next branch or to the choked flux (#1161,
#1167). Limits:
- The cold scan (G_guess <= 0) searches a cooled duct's brackets of flux for
  the first fall: a bracket whose ends are both positive by the Hermite test
  of its ends' values and slopes (#1167), and a bracket whose ends straddle
  zero by the same test on each of its two halves in log G, solved in
  the first half that holds a fall (#1190). A both-positive bracket whose
  test shows no turn is walked in the same two halves wherever the needed
  drive at one of its ends reaches a quarter of the drive (#1206): a dip
  narrower than the bracket near one end hides from its ends' slopes. The
  scan reads the cubic's error at each bracket's middle, in value and slope,
  and halves again wherever a fold could hide within 32 times it (#1392). Not
  seen: a fold the cubic's two leading error terms do not show (none in 23360
  calls in fold bands, dips down to 4e-5 of the drive), and near the choke two
  turns within one gap of the 4^-j grid (up to a factor of 8 for the first
  gap). The search's grid places a fold's peak up to 1.4e-7 Pt0 below the final
  march's, so for a drive between the two its dip stays just above zero; a dip
  within 1e-6 Pt0 of zero is minimised again on the final march, and a fall
  there sends the search to it (#1402).
- G_guess warm-starts the root. On a cooled duct only a root within 0.1 % of
  the guess is taken warm; any other guess goes the cold way (#1227), since a
  wider bracket could hold a whole fold and the solve took its later fall. The
  warm root is checked by the same scan, run from low flux up to the warm
  bracket's lower end (#1191): a fall below it is the first fall and is
  returned instead, so a guess near a later fall does not keep it. With the
  check a cooled warm call costs 82 to 90 % of a cold one. Heated and adiabatic
  ducts cannot turn: they widen the bracket and skip the check. The two scans
  place their brackets differently (from the choke, from the warm bracket); with
  both walking their brackets in halves (#1206), warm and cold agree on all 149k
  scored cooled warm calls of four random 1500-duct sweeps. Within ~1e-5 of a fold's peak drive the excess is
  flat and the two can still land up to 1e-3 apart on the same dip. A cooled
  warm bracket whose end has an excess within 1e-13 Pt0 of zero (the march's
  rounding noise, which grows toward the choke) goes the cold way: its sign
  there is noise, and a bracket ending on a dip's rising crossing returned
  that crossing, up to the dip's width (5 %) above the first fall (#1221).
  A fold that lies
  whole inside the 0.2 % wide warm bracket is not seen; its falls are that
  close together. Below about 1 Pa of drive a fixed warm root
  matches the cold one only to the root's derivative noise (up to 4e-4).

### Rocket Nozzle Thrust
```cpp
struct ThrustResult {
    double thrust;
    double specific_impulse;
    double thrust_coefficient;
    double mdot;
    double u_exit;
    double P_exit;
};

ThrustResult nozzle_thrust(const NozzleSolution& sol, double P_amb);

ThrustResult nozzle_thrust(double Tt, double Pt, double P_design, double P_amb,
                           double A_inlet, double A_throat, double A_exit,
                           double x_throat, double x_exit,
                           const std::vector<double>& X,
                           std::size_t n_stations = 100,
                           double tol = 1e-8, std::size_t max_iter = 50);
```

### Turbomachinery Compression and Expansion (`turbomachinery.h`)
```cpp
// Variable-cp ideal-gas compression (expansion = false, PR = P2/P1 >= 1) or
// expansion (expansion = true, PR = P1/P2 >= 1) at polytropic (polytropic = true)
// or isentropic (polytropic = false) efficiency eta in (0, 1]. Frozen composition.
struct TurbomachinePath {
    double T2, dh, eta_poly, eta_is, T2s;
    double dT2_dT1, dT2_dPR, dT2_deta;
    std::vector<double> dT2_dY;
    double ddh_dT1, ddh_dPR, ddh_deta;
    std::vector<double> ddh_dY;
};

TurbomachinePath turbomachine_path(double T1, const std::vector<double>& X, double PR,
                                   double eta, bool polytropic, bool expansion);
```

---

## Incompressible Flow (incompressible.h)

```cpp
// Layer 1: scalar primitives (constant density)
double bernoulli_P2(double P1, double v1, double v2, double rho,
                    double dz = 0.0, double g = 9.80665);
double bernoulli_v2(double P1, double P2, double v1, double rho,
                    double dz = 0.0, double g = 9.80665);

double orifice_mdot(double P1, double P2, double A, double Cd, double rho);
double orifice_Q(double P1, double P2, double A, double Cd, double rho);
double orifice_velocity(double P1, double P2, double rho);
double orifice_area(double mdot, double P1, double P2, double Cd, double rho);
double orifice_dP(double mdot, double A, double Cd, double rho);

double channel_dP(double v, double L, double D, double f, double rho);
double channel_dP_mdot(double mdot, double L, double D, double f, double rho);
double channel_velocity(double mdot, double D, double rho);
double channel_mdot(double v, double D, double rho);

double dynamic_pressure(double v, double rho);
double velocity_from_q(double q, double rho);
double pressure_loss(double v, double rho, double zeta);
double velocity_from_pressure_loss(double dP, double rho, double zeta);
double zeta_from_Cd(double Cd);   // 1 / Cd^2 (throat area reference)
double Cd_from_zeta(double zeta); // 1 / sqrt(zeta)

// Layer 2: thermo-aware high-level API
struct IncompressibleStation { double x, P, T, rho, v, M, h; };
struct IncompressibleFlowSolution {
    State inlet, outlet;
    double mdot, v, dP, Re, rho, f;
    std::vector<IncompressibleStation> profile;
};
using IncompressibleCdFn = std::function<double(double T, double P, const std::vector<double>& X, double Re)>;
using IncompressibleKLossFn = std::function<double(double T, double P, const std::vector<double>& X, double Re)>;

IncompressibleFlowSolution orifice_flow_thermo(double T, double P, const std::vector<double>& X,
                                               double P_back, double A, double Cd = 1.0);
IncompressibleFlowSolution orifice_flow_thermo(double T, double P, const std::vector<double>& X,
                                               double P_back, double A, const IncompressibleCdFn& cd_fn);
IncompressibleFlowSolution channel_flow(double T, double P, const std::vector<double>& X,
                                        double u, double L, double D, double f,
                                        std::size_t n_steps = 100, bool store_profile = false);
IncompressibleFlowSolution channel_flow_rough(double T, double P, const std::vector<double>& X,
                                              double u, double L, double D, double roughness = 0.0,
                                              const std::string& correlation = "haaland",
                                              std::size_t n_steps = 100, bool store_profile = false);
IncompressibleFlowSolution channel_flow_rough(double T, double P, const std::vector<double>& X,
                                              double u, double L, double D, double roughness,
                                              const std::string& correlation,
                                              const IncompressibleKLossFn& k_loss_fn,
                                              std::size_t n_steps = 10, bool store_profile = false);
std::tuple<double, double, double> channel_pressure_drop(double T, double P, const std::vector<double>& X,
                                                         double v, double D, double L,
                                                         double roughness = 0.0,
                                                         const std::string& correlation = "haaland");
```

---

## Area Change (area_change.h)

Sudden and conical expansions and contractions (#731). The closures are
Idelchik's (1966; diagrams 4-1, 3-6/3-7, 3-9, 3-10, 5-2, transcribed in
`validation/area_change/`), every zeta on the small section's dynamic head
and Re there; n is the small area over the large one. Mach enters through the
control volume the closures come from: an expansion is the compressible
Borda-Carnot step times the table's ratio to it, a contraction a vena
contracta (Cc = 1 / (1 + sqrt(zeta_c))) re-expanding by the same step. The
header documents the interpolation, its monotonicity regularisation and the
drive floor; the measurements are in `python/tests/test_area_change.py`.

```cpp
struct ZetaAndSlope { double zeta, dzeta_dRe; };
ZetaAndSlope sudden_expansion_zeta(double Re, double area_ratio);  // 4-1, C1 in Re
ZetaAndSlope sudden_contraction_zeta(double Re, double area_ratio);  // 3-10, 3-9, C1 in Re
double conical_diffuser_zeta(double full_angle_deg, double area_ratio);  // 5-2
double conical_nozzle_zeta(double full_angle_deg, double length_over_D,
                           double area_ratio);                // 3-7 with 3-6

struct BordaCarnotStep { double M2, pt_ratio, dpt_dM1, dpt_dgamma; };
BordaCarnotStep compressible_borda_carnot(double M1, double area_ratio, double gamma);

// Loss at a given flow (diagnostics), fed from the stagnation state upstream.
struct AreaChangeLoss { double dPt, zeta, mach, Re; bool expansion, choked; };
AreaChangeLoss area_change_loss(double m_dot_abs, double Pt0, double Tt0,
                                const std::vector<double>& Y, double F_in, double F_out,
                                const std::string& model, double length, double D_h,
                                bool incompressible);

// Flow at a given drive Pt0 - Pt_target (odd in it), saturating at the sonic
// flow, with analytic partials (dm_dY per species).
struct AreaChangeFlow {
    double m_dot; bool choked; double mach, Re, zeta;
    double dm_dPt0, dm_dTt0, dm_dPt_target;
    std::vector<double> dm_dY;
};
AreaChangeFlow area_change_flow(double Pt0, double Tt0, const std::vector<double>& Y,
                                double Pt_target, double F_in, double F_out,
                                const std::string& model, double length, double D_h,
                                bool incompressible, bool with_derivatives = true,
                                bool exit_head_lost = false);

// The network element's flow from node a (face F_a) to node b: each direction
// fed from its own upstream node, the two blended C1 through zero drive.
// exit_head_lost_b / exit_head_lost_a apply static exit coupling (#1128).
struct AreaChangeElementFlow {
    double m_dot; bool choked; double mach, Re, zeta;
    double dm_dPt_a, dm_dTt_a, dm_dPt_b, dm_dTt_b;
    std::vector<double> dm_dY_a, dm_dY_b;
};
AreaChangeElementFlow area_change_element_flow(
    double Pt_a, double Tt_a, const std::vector<double>& Y_a,
    double Pt_b, double Tt_b, const std::vector<double>& Y_b,
    double F_a, double F_b, const std::string& model, double length, double D_h,
    bool incompressible, bool with_derivatives = true,
    bool exit_head_lost_b = false, bool exit_head_lost_a = false);

// Incompressible kernels at a given density (standalone): dP and its partials.
struct AreaChangeResult { double dP, dS_dm, dS_drho, dS_dmu; };
AreaChangeResult sharp_area_change(double m_dot, double rho, double mu, double F0, double F1,
                                   double m_scale = 0.0, double D_h = 0.0);
AreaChangeResult conical_area_change(double m_dot, double rho, double mu, double F0, double F1,
                                     double length, double m_scale = 0.0);
```

---

## Friction Factor Correlations (friction.h)

The functions in `friction.h` are declared in the **global namespace** (with
correlation constants in `haaland::`, `serghides::`, `laminar_friction::`, and
`petukhov::`).

```cpp
double friction_haaland(double Re, double e_D);
double friction_serghides(double Re, double e_D);
double friction_colebrook(double Re, double e_D, double tol = 1e-10, int max_iter = 20);
double friction_petukhov(double Re);
// Petukhov held below Re 3000 by a C1 soft-max over Re 2500-3500 (#446);
// used by every smooth-pipe Gnielinski / Petukhov heat-transfer path.
double friction_petukhov_clamped(double Re);
double friction_petukhov_clamped_dRe(double Re);
double friction_colebrook_dRe(double Re, double e_D);  // exact implicit d/dRe

// Channel roughness database [m] (material names case-insensitive)
double channel_roughness(const std::string& material);
std::unordered_map<std::string, double> standard_channel_roughness();
```

The functions above are the turbulent fits on their own. The network kernels
`solver::friction_and_jacobian(model, Re, e_D)` ("haaland", "serghides",
"colebrook", "petukhov"; any other tag throws `std::invalid_argument`, #1213) blend them with Hagen-Poiseuille, `f = (1 - w) 64/Re + w f_turb`
with `w = (1 + tanh((Re - 2300)/400))/2` (`laminar_friction` in friction.h).
The laminar branch carries its own floor of Re 1e-6, so a channel's drop stays
linear in its flow down to essentially zero flow.

```cpp
// lim_{Re -> 0} f Re: f_re (1 - w(0)) for the blend (63.99935), and per model
// (Registry::friction_f_re_at_zero): the blend's for haaland / serghides /
// colebrook / petukhov. Unknown tag: invalid_argument.
double solver::laminar_blend_f_re_at_zero();
double solver::friction_f_re_at_zero(const std::string& tag);

// Smooth f(Re) * Re and d(f * Re)/dRe without the laminar re_floor (#1216):
// finite and cancellation-free for all Re >= 0, equal to friction_f_re_at_zero
// at Re = 0. Dispatched through Registry::get_friction_f_re_model.
// Unknown tag: invalid_argument.
std::tuple<double, double> solver::friction_f_re_and_jacobian_haaland(double Re, double e_D);
std::tuple<double, double> solver::friction_f_re_and_jacobian_serghides(double Re, double e_D);
std::tuple<double, double> solver::friction_f_re_and_jacobian_colebrook(double Re, double e_D);
std::tuple<double, double> solver::friction_f_re_and_jacobian_petukhov(double Re);
std::tuple<double, double> solver::friction_f_re_and_jacobian(const std::string& tag,
                                                              double Re, double e_D);
```

`channel_residuals_and_jacobian` forms its drop with this product,
`m F(Re) mu L / (2 rho A D^2)`, so value and slope are laminar down to zero
flow (Hagen-Poiseuille's `32 mu L / (rho A D^2)`; #1156, #1550).

```cpp
// registry.h (namespace combaero): singleton registry backing friction model dispatch
class Registry {
public:
    using FrictionFunc = std::function<solver::CorrelationResult<std::tuple<double, double>>(double Re, double e_D)>;
    using FrictionFReFunc = std::function<std::tuple<double, double>(double Re, double e_D)>;
    static Registry& get();
    FrictionFunc get_friction_model(const std::string& name) const;
    FrictionFReFunc get_friction_f_re_model(const std::string& name) const;
    bool has_friction_model(const std::string& name) const;
    double friction_f_re_at_zero(const std::string& name) const;
    std::vector<std::string> available_friction_models() const;
};
```

---

## Heat Transfer Correlations (heat_transfer.h)

> [!NOTE]
> **Units**: HTC [W/(m²·K)], q [W/m²].
> **Jacobians**: High-performance solver components return `dh/dmdot` and other derivatives essential for coupled fluid-thermal networks.

### Nusselt Numbers
```cpp
double nusselt_dittus_boelter(double Re, double Pr, bool heating = true,
                              CorrelationStatus* status = nullptr);
double nusselt_gnielinski(double Re, double Pr,
                          CorrelationStatus* status = nullptr);
double nusselt_gnielinski(double Re, double Pr, double f,
                          CorrelationStatus* status = nullptr);
// Value and EXACT Re-derivative (no warnings); df_dRe = slope of the f passed.
NuAndDerivative nusselt_gnielinski_with_derivative(double Re, double Pr,
                                                   double f, double df_dRe = 0.0);
NuAndDerivative nusselt_gnielinski_smooth_with_derivative(double Re, double Pr);
// Petukhov's value and exact partials by Re, Pr and f, each at the others held.
NuPetukhovPartials nusselt_petukhov_with_partials(double Re, double Pr, double f);

// Channel regime transitions (#448): every switch is a C1 smoothstep, each
// regime EXACT outside its band. channel_smooth, nusselt_circular_channel and
// htc_circular_channel (gnielinski branch) use these, so neither the value nor
// the Jacobian steps at Re 2300 or 4000.
//   laminar -> turbulent  Re 2300-3000   f: 64/Re -> turbulent; Nu: 3.66/4.36 -> Gnielinski
//   smooth  -> rough      Re 3000-4000   f: clamped Petukhov -> Colebrook (e_D > 0)
// Turbulent-only Nu (dittus_boelter, sieder_tate, petukhov; Re >= 1e4) in
// channel_smooth and htc_circular_channel: the VDI Heat Atlas transition
// (vdi_transition) -- linear in Re from laminar Nu at 2300 to the correlation
// at 1e4, exact derivatives; they threw in that band (#481).
FrictionAndDerivative friction_channel_and_derivative(double Re, double e_D);   // Darcy, exact df/dRe
FrictionAndDerivative friction_turbulent_and_derivative(double Re, double e_D);
NuAndDerivative nusselt_channel_gnielinski_and_derivative(
    double Re, double Pr, double f_turb, double df_turb_dRe, double Nu_laminar);
double friction_colebrook_dRe(double Re, double e_D);  // implicit, exact (friction.h, global namespace)
double nusselt_sieder_tate(double Re, double Pr, double mu_ratio = 1.0,
                           CorrelationStatus* status = nullptr);
double nusselt_petukhov(double Re, double Pr, double f,
                        CorrelationStatus* status = nullptr);
double nusselt_petukhov(double Re, double Pr,
                        CorrelationStatus* status = nullptr);

constexpr double NU_LAMINAR_CONST_T = 3.66;
constexpr double NU_LAMINAR_CONST_Q = 4.36;
double htc_from_nusselt(double Nu, double k, double L);  // Nu * k / L [W/(m^2*K)]

// State-based circular-channel helpers
double nusselt_circular_channel(const State& s, double velocity, double diameter,
                                bool heating = true, double roughness = 0.0);
double htc_circular_channel(const State& s, double velocity, double diameter,
                            bool heating = true, double roughness = 0.0);
// Returns (h [W/(m^2*K)], Nu [-], Re [-])
std::tuple<double, double, double> htc_circular_channel(
    double T, double P, const std::vector<double>& X, double velocity, double diameter,
    const std::string& correlation = "gnielinski", bool heating = true,
    double mu_ratio = 1.0, double roughness = 0.0);
```

### Overall Heat Transfer
```cpp
double overall_htc(const std::vector<double>& h_values,
                   const std::vector<double>& t_over_k = {});
double overall_htc_wall(double h_inner, double h_outer, double t_wall,
                        double k_wall, double R_fouling = 0.0);
double overall_htc_wall(double h_inner, double h_outer,
                        const std::vector<double>& t_over_k_layers);
double overall_htc_wall(double h_inner, double h_outer,
                        const std::vector<double>& t_over_k_layers, double R_fouling);

double thermal_resistance(double h, double A);                  // 1 / (h A) [K/W]
double thermal_resistance_wall(double thickness, double k, double A);  // t / (k A) [K/W]

double lmtd(double dT1, double dT2);
double lmtd_counterflow(double T_hot_in, double T_hot_out, double T_cold_in, double T_cold_out);
double lmtd_parallelflow(double T_hot_in, double T_hot_out, double T_cold_in, double T_cold_out);

double heat_rate(double U, double A, double dT);                // U A dT [W]
double heat_flux(double U, double dT);                          // U dT [W/m^2]
double heat_transfer_area(double Q, double U, double dT);       // Q / (U dT) [m^2]
double heat_transfer_dT(double Q, double U, double A);          // Q / (U A) [K]

// 1-D multi-layer wall temperature profile, inverse heat-flux and edge sensitivities
std::vector<double> wall_temperature_profile(double T_hot, double T_cold, double h_hot,
                                             double h_cold, const std::vector<double>& t_over_k,
                                             double R_fouling, double& q);
std::vector<double> wall_temperature_profile(double T_hot, double T_cold, double h_hot,
                                             double h_cold, const std::vector<double>& t_over_k,
                                             double R_fouling = 0.0);
std::vector<double> wall_temperature_profile(double T_hot, double T_cold, double h_hot,
                                             double h_cold, double t_wall, double k_wall,
                                             double R_fouling = 0.0);
double heat_flux_from_T_at_edge(double T_measured, std::size_t edge_idx,
                                double T_hot, double T_cold, double h_hot, double h_cold,
                                const std::vector<double>& t_over_k);
double heat_flux_from_T_at_depth(double T_measured, double depth_from_hot,
                                 double T_hot, double T_cold, double h_hot, double h_cold,
                                 const std::vector<double>& thicknesses,
                                 const std::vector<double>& conductivities);
double bulk_T_from_edge_T_and_q(double T_measured, std::size_t edge_idx, double q,
                                double h_hot, double h_cold,
                                const std::vector<double>& t_over_k,
                                const std::string& solve_for);  // "hot" or "cold"
double dT_edge_dT_hot(std::size_t edge_idx, double h_hot, double h_cold,
                      const std::vector<double>& t_over_k);
double dT_edge_dT_cold(std::size_t edge_idx, double h_hot, double h_cold,
                       const std::vector<double>& t_over_k);
std::pair<double, double> dT_edge_dT_bulk(std::size_t edge_idx, double h_hot, double h_cold,
                                          const std::vector<double>& t_over_k);
double dT_edge_dq(std::size_t edge_idx, double h_hot, const std::vector<double>& t_over_k);

// NTU-effectiveness helpers
double ntu(double U, double A, double C_min);
double capacity_ratio(double C_min, double C_max);
double effectiveness_counterflow(double NTU, double C_r);
double effectiveness_parallelflow(double NTU, double C_r);
double heat_rate_from_effectiveness(double epsilon, double C_min,
                                    double T_hot_in, double T_cold_in);
```

### Channel Flow Models
```cpp
// Smooth channel
ChannelResult channel_smooth(double T, double P, const std::vector<double>& X,
                              double velocity, double diameter, double length,
                              double T_hot = std::numeric_limits<double>::quiet_NaN(),
                              const std::string& correlation = "gnielinski",
                              bool heating = true, double mu_ratio = 1.0,
                              double roughness = 0.0,
                              double Nu_multiplier = 1.0, double f_multiplier = 1.0,
                              double flow_area = std::numeric_limits<double>::quiet_NaN());  // NaN: pi D^2/4; used by the mdot derivatives (#463)

// Parametrised rib correlations -- rib_correlation.h (namespace combaero::cooling)
//
//   R = C_R * (e/D / nD)^a * (p/e / nP)^b * (W/H / nW)^c * (alpha/90)^d
//   G = C_G * (same geometry terms) * (e+)^n
//
// R carries no e+ term by construction, so f is independent of Reynolds
// number and df/d(mdot) is identically zero for this family.
//
// han_park_1988_angled uses two shapes the plain power law above cannot
// express: R is a quadratic in alpha (Eq. 4.17), and G's alpha/p_e
// exponents switch on channel shape, square vs rectangular (Eq. 4.18).
// Both are genuine discontinuities the source states -- up to 62.5% in R
// at alpha=90, W/H=4; up to 27% in G at W/H=1 -- and neither is smoothed,
// since no smooth transition is stated. See
// validation/cooling/extractions/han_ribbed.md, decision D5, and
// RibCorrelationSet::RAlphaShape / GShapeModel in rib_correlation.h.
//
// han_1989_narrow_channel (Eq. 4.19, W/H < 1) adds two more shapes. R has
// NO PRINTED EQUATION in this source -- only a drawn figure line -- so its
// quadratic-in-alpha coefficients (QuadraticAlphaTwoBand, one per W/H
// sub-band) are this project's OWN FIT to that line, not an extraction;
// provenance is Fitted. G (NarrowChannelAlphaSwitch) IS text-extracted: a
// hard ~20% switch in its leading constant at alpha == 90 deg, plus a
// further W/H correction to both the constant and the e+ exponent itself
// below W/H = 1/2. See han_ribbed.md item 40 and decision D6.
//
// Rib SHAPE is part of a set (#434): continuous-angled, V, crossed and
// Lambda ribs at the same alpha are different geometries, and a set refuses
// a series of another shape rather than aliasing onto it. Unspecified (the
// default for a user-built set) binds nothing.
enum class RibShape { Unspecified, Transverse, Parallel, Crossed, V, Lambda };
// set.shape; set.C_Gbar / set.Gbar_eplus_exponent carry a source's OWN
// printed four-wall G_bar (0 = not printed -> RibResult::has_G_bar false,
// callers fall back to Han's G_bar = 1.2 G).
//
// Named sets, selected explicitly -- there is no auto-switching between
// them, since they cover disjoint regimes rather than one being an update
// of the other:
RibCorrelationSet han_1988_orthogonal();       // 90 deg, Re 10e3-60e3
RibCorrelationSet rallabandi_2009_high_re();   // 45 deg sharp ribs, Re 30e3-400e3
RibCorrelationSet han_park_1988_angled();      // 30-90 deg, W/H 1-4, Re 10e3-60e3
RibCorrelationSet han_1989_narrow_channel();   // 30-90 deg, W/H 1/4-1, Re 10e3-60e3
// Han, Zhang & Lee (1991) Table 2: Transverse at 90; Parallel, Crossed, V,
// Lambda at 45 or 60. One rig (square, e/D 0.0625, P/e 10); anything else
// throws. Prints its own G_bar per configuration.
RibCorrelationSet han_zhang_lee_1991(RibShape shape, double alpha_deg);
void validate_rib_set(const RibCorrelationSet& set);   // throws on a bad set

// Accuracy carries WHERE IT CAME FROM, because only an author's own claim
// may be used as the band a model is judged against. A figure this project
// measured is that model's own error, and scoring a model inside its own
// error answers nothing (#389).
enum class AccuracyProvenance { Unstated, Stated, Measured };
struct StatedAccuracy {
  double value = NaN;                 // NaN unless provenance says otherwise
  AccuracyProvenance provenance = AccuracyProvenance::Unstated;
  bool usable_as_band() const;        // true only for Stated
  static StatedAccuracy stated(double v);
  static StatedAccuracy measured(double v);
  static StatedAccuracy unstated();
};
// set.accuracy_R / set.accuracy_G are StatedAccuracy. Of the five shipped
// sets only han_1988_orthogonal's are Stated (Han's "95% within 6%/8%");
// han_park_1988_angled's and han_1989_narrow_channel's were measured
// through evaluate_rib itself, and rallabandi_2009_high_re's accuracy_R and
// han_zhang_lee_1991's accuracy_R / accuracy_G are Unstated.
RibResult evaluate_rib(const RibCorrelationSet& set,
                       const RibGeometry& geom, double Re);
// evaluate_rib never throws: Re may be negative or zero and the guards are
// smooth through both, because the solver probes states that are not physical.
// RibResult::f is Han's FOUR-SIDED, FANNING factor (#1106).

// Channel friction with some walls ribbed (#1106): Han's area weighting (Han
// and Park 1988 Eq. 6) run forwards, in Darcy form for dP = f_D (L/D) rho V^2/2.
//   f_D = 4 [phi f + (1 - phi) f_s(Re)],  f_s = 0.046 Re^-0.2 (Eq. 8)
// n = 2 gives exactly Han's measured two-wall passage fbar (x4).
inline constexpr double HAN_SMOOTH_FANNING_COEF = 0.046;
inline constexpr double HAN_SMOOTH_FANNING_RE_EXP = -0.2;
inline constexpr double DARCY_PER_FANNING = 4.0;
double rib_ribbed_wall_fraction(double W_H, int n_ribbed_walls);
// W/(W+H) for 2, W/(2(W+H)) for 1, 1 for 4; anything else throws.
std::tuple<double, double> rib_channel_friction(const RibCorrelationSet& set,
                                                const RibGeometry& geom,
                                                double Re, int n_ribbed_walls);
// (f_D, df_D/dRe); even in Re, |Re| smoothly floored at 1 for f_s.

// Ratio-form rib sets -- rib_ratio_correlation.h (#444). Nu/Nu0 and f/f0 as
// multipliers on the baseline the SOURCE fitted to, beside the R/G sets, for
// sources that publish ratios (and so that their data is not forced through
// the law-of-the-wall similarity R/G assumes).
//
//   in range:    Nu = r(Re, geom) * Nu0_source        (reproduces the paper)
//   below floor: C1 blend in ln Re over [Re_floor/2, Re_floor] to
//                k * Nu0_ext, k matching the value at Re_floor;
//                Nu0_ext = smooth-pipe Gnielinski by default (laminar 3.66
//                limit at Re -> 0), the source baseline, or a user power law.
//   friction:    ratio held at its floor value below the range.
//
// Never divides by Nu0; Re enters as sqrt(Re^2 + 1) so Nu, f are even and
// their analytic derivatives odd and finite through Re = 0.
struct RatioBaseline { double coeff, re_exponent, pr_exponent; };  // c Re^m Pr^n
enum class RatioBelowFloor { Gnielinski, SourceBaseline, User };
struct RibRatioOptions { RatioBelowFloor below_floor; RatioBaseline user_Nu0; };
RibRatioResult evaluate_rib_ratio(const RibRatioSet& set, const RibGeometry& geom,
                                  double Re, double Pr,
                                  const RibRatioOptions& options = {});
// -> Nu, dNu_dRe, f, df_dRe, ratio_Nu, ratio_f, below_floor, extrapolated
void validate_rib_ratio_set(const RibRatioSet& set);
void validate_rib_ratio_options(const RibRatioOptions& options);
// set.Re_floor_f: friction's own floor (0 = Re_floor), for sources that
// measured f over a different Re range than Nu.
RibRatioSet taslim_spring_1987(double aspect_ratio_taslim, double e_D);
// Taslim & Spring (1987), two ribbed walls, transverse, p/e 10. Seven tested
// configurations: AR 0.5 (e/D 0.125, 0.250), 1.0 (0.083, 0.167), 3.5 (0.053,
// 0.107, 0.161); any other throws. Taslim's AR is height/width: W/H = 1/AR.
// Nu/Nu_DB = C (Re/1e4)^-0.2 (fig. 9), f Fanning passage-average constant
// (fig. 11). Provenance Fitted; accuracy Unstated.

// Enhanced surfaces removed in 0.7.0 for unprovenanced correlations (issue
// #339). Ribbed (above), pin-fin (below), and impingement (below) are
// re-added on provenanced correlations and wired into the GUI and network
// solver. Dimpled remains removed (#336).
```

### Pin-Fin Correlations
```cpp
// pin_fin_correlation.h (#335, namespace combaero::cooling). Sets carry each
// source's own form and basis; evaluators take and return one canonical basis:
//   Re_D = mdot D / (mu A_min),  Nu_D = h D / k,  f = dP / (2 rho Vmax^2 N)
// Heat transfer and friction are separate sets. Outside a set's box the
// result is flagged `extrapolated`, never refused; evaluators never throw.
enum class PinArrangement { Staggered, Inline };
enum class PinNuSurface { Total, Endwall, Pin };
enum class PinReBasis { DiameterVmax, VanFossenDprime };
enum class PinFrictionBasis { PerRowVmax, PerRowGapVmax, PerRowHalfHeadVmax };
struct PinFinGeometry { double S_D, X_D, H_D; int N_rows; PinArrangement arrangement; };

// Exact converters (Armstrong & Winstanley 1988, Eqs 8, 10, 13): D'/D, A'/A_min,
// D_h/D, A_min/A_frontal (min of transverse and staggered diagonal gap), and
// per-wall area fractions with pins to mid-height.
double pin_fin_min_gap_D(const PinFinGeometry& g);
double pin_fin_amin_over_afrontal(const PinFinGeometry& g);
double pin_fin_dprime_over_D(const PinFinGeometry& g);
double pin_fin_aprime_over_amin(const PinFinGeometry& g);
double pin_fin_dh_over_D(const PinFinGeometry& g);
PinFinAreaFractions pin_fin_area_fractions(const PinFinGeometry& g);
// eta_fin = tanh(mL)/(mL), L = H/2, m = sqrt(4h/(k D)); eta_t and d/dh analytic.
PinFinEfficiency pin_fin_array_efficiency(double h, double k_pin, double D,
                                          double H, double A_f_over_A_t);

PinFinNuResult evaluate_pin_fin_nu(const PinFinNuSet& set, const PinFinGeometry& geom,
                                   double Re_D, double Pr);  // Nu, dNu_dRe, dNu_dPr
PinFinFrictionResult evaluate_pin_fin_friction(const PinFinFrictionSet& set,
                                               const PinFinGeometry& geom,
                                               double Re_D);        // f, df_dRe
PinFinModifierResult evaluate_pin_fin_modifier(const PinFinRatioModifier& mod,
                                               const PinFinGeometry& geom, double Re_D);
void validate_pin_fin_geometry(const PinFinGeometry& geom);
void validate_pin_fin_nu_set(const PinFinNuSet& set);
void validate_pin_fin_friction_set(const PinFinFrictionSet& set);
void validate_pin_fin_modifier(const PinFinRatioModifier& mod);

PinFinNuSet metzger_1986_staggered_nu();             // default Nu
PinFinFrictionSet metzger_1982_staggered_friction(); // default f, C1 blend at 1e4
PinFinNuSet vanfossen_1982_staggered_nu();           // D' basis
PinFinFrictionSet damerow_1972_staggered_friction(); // per (N-1) rows, wide S/D
PinFinNuSet chyu_1998_nu(PinArrangement arrangement, PinNuSurface surface);
PinFinRatioModifier chyu_1998_inline_over_staggered(); // has_f = false
PinFinNuSet chyu_1990_nu(PinArrangement arrangement, bool fillet);          // Table 2, pin surface
PinFinFrictionSet chyu_1990_friction(PinArrangement arrangement, bool fillet); // Fig. 6, Fitted,
// basis PerRowHalfHeadVmax (f = 2 dP/(rho Vmax^2 N), 4x canonical); the only
// inline friction source in hand.
PinFinRatioModifier chyu_1990_fillet_over_straight(PinArrangement arrangement);
```

### Jet Impingement Correlations
```cpp
// impingement_correlation.h (namespace combaero::cooling) -- two independent regimes, matching
// han_impingement.md's own split, wired into ImpingementModel /
// SingleJetImpingementModel (components.py). Converting an array's
// total/mean mass flow into a per-row local Re_j (Florschuetz's own Eq. 7)
// is deliberately NOT implemented here -- ImpingementModel recovers each
// row's own mass flow from its own ConvectiveSurface.area instead, leaving
// row-to-row flow distribution to whoever assembles the chain of elements.

// Single jet (Goldstein, Behbahani and Heppelmann, 1986):
//   Nu_bar = Re^0.76 * (A - |L/D - 7.75|) / (B + C*(R/D)^n)
// n switches with the boundary condition the correlation was fitted under.
enum class ImpingementThermalBC { ConstantHeatFlux, ConstantWallTemperature };
SingleJetImpingementSet goldstein_1986_single_jet();
void validate_single_jet_set(const SingleJetImpingementSet& set);
double single_jet_impingement_nu(const SingleJetImpingementSet& set,
                                 ImpingementThermalBC bc, double Re,
                                 double L_D, double R_D);
// Same formula, plus an analytic d(Nu)/d(Re) -- for a network element's
// wall-coupling Jacobian, per the project's (f, J) rule.
SingleJetImpingementResult single_jet_impingement(
    const SingleJetImpingementSet& set, ImpingementThermalBC bc, double Re,
    double L_D, double R_D);

// Jet array with crossflow (Florschuetz, Truman and Metzger, 1981):
//   Nu = A * Re_j^m * {1 - B*[(z/d)(Gc/Gj)]^n} * Pr^(1/3)
// A, m, B, n are each C*(xn/d)^nx*(yn/d)^ny*(z/d)^nz (Table 4.1). Re_j and
// Gc/Gj are the ROW's own local values, not an array mean.
// JetArrayImpingementResult::dNu_dRe_j is analytic, holding Gc/Gj and
// geometry fixed -- Gc/Gj never depends on Re_j or mdot, only on geometry.
enum class JetHolePattern { Inline, Staggered };
JetArrayCorrelationSet florschuetz_1981_inline();
JetArrayCorrelationSet florschuetz_1981_staggered();
void validate_jet_array_set(const JetArrayCorrelationSet& set);
JetArrayImpingementResult jet_array_impingement_nu(
    const JetArrayCorrelationSet& set, double Re_j, double Gc_Gj, double Pr,
    double xn_d, double yn_d, double z_d);

// Crossflow-to-jet mass flux ratio, Florschuetz's own closed form (Eq. 8),
// depending on (yn/d)(z/d) only -- not xn/d, per the source. C_D is the
// jet-plate discharge coefficient (FLORSCHUETZ_1981_DEFAULT_CD = 0.79
// absent a measured value; combaero has no correlation of its own for a
// jet-plate array yet -- see #375, distinct from orifice.h's pipe-metering
// Cd family, which does not apply to this geometry).
constexpr double FLORSCHUETZ_1981_DEFAULT_CD = 0.79;
double crossflow_to_jet_ratio_at_x(double yn_d, double z_d, double C_D,
                                   double x_over_xn);
double crossflow_to_jet_ratio_at_row(double yn_d, double z_d, double C_D,
                                     int row);  // row 1 is exactly 0
// Incompressible; measured range channel P/P0 >= 0.72 (NASA CR-3630 Table D.1:
// RMS 3.4% there, as a compressible chain without friction). Below ~0.7: extrapolation (#474).

// One row from NETWORK flows (#465): the generic core of a jet-plate row.
// Gc/Gj = (m_crossflow/m_jet)(pi/4)/((yn/d)(z/d)), Re_j = 4 m_jet/(n pi d mu).
// Which flows count as crossflow is the caller's configuration.
// Nu = (max(Nu_jet, 0)^4 + Nu_channel^4)^(1/4) (#1624): the jet correlation, and the
// crossflow as a smooth channel of height z (Gnielinski at Dh = 2 z). Positive and
// continuous for every pair of flows; a row with reversed flow has no jets.
struct JetRowGeometry { double d, xn_d, yn_d, z_d, n_holes; };
struct JetRowHeatTransfer {
    double h, Nu, Re_j, Gc_Gj;
    double dh_dm_jet;        // analytic, includes the Gc/Gj ~ 1/m_jet term
    double dh_dm_crossflow;  // analytic
    double dh_dmu, dh_dk, dh_dPr;  // by the properties at fixed flows
    bool extrapolated;
    double eta_r;                // impingement_eta_r at this Gc/Gj
    double deta_r_dm_jet, deta_r_dm_crossflow;  // analytic, through Gc/Gj
    bool eta_r_extrapolated;
};
double jet_row_gc_gj_per_flow_ratio(double yn_d, double z_d);
JetRowHeatTransfer jet_row_heat_transfer(const JetArrayCorrelationSet& set,
                                         const JetRowGeometry& geom,
                                         double m_jet, double m_crossflow,
                                         double mu, double k, double Pr);

// Crossflow temperature influence factor (#467), CR-3936 Eq. 2.11:
// eta_r = (T_ref,r - T_j)/(T_m,n - T_j). FITTED (the source publishes no
// correlation) to its Appendix A, 39 inline tests:
//   eta_r = X^n/(1+X^n), X = a (Gc/Gj)(z/d)^r
// RMSE 0.079 in-sample, 0.083 leave-one-geometry-out. 0 at Gc/Gj <= 0 (C1:
// n > 1), -> 1 as the crossflow dominates. extrapolated: xn/d outside 5-10,
// yn/d 4-8, z/d 1-3, or Gc/Gj > 4.44 (rel_tol 5e-3). Staggered arrays and
// the source's eta_r > 1 are outside the form.
constexpr double FLORSCHUETZ_SU_1985_ETA_A = 2.042;
constexpr double FLORSCHUETZ_SU_1985_ETA_R = 1.073;
constexpr double FLORSCHUETZ_SU_1985_ETA_N = 1.368;
struct ImpingementEtaR { double eta, deta_dGc_Gj; bool extrapolated; };
ImpingementEtaR impingement_eta_r(double Gc_Gj, double xn_d, double yn_d,
                                  double z_d);
```

### Side-Stream Momentum (`side_stream_momentum.h`)
```cpp
// Exact (compressible) impulse of streams joining a channel; each station at
// the density of its own static (P, T, X). Derivatives w.r.t. the solver's
// variables, densities through density_and_jacobians.

// One side-stream station, half at a time (#465, #471). m_a, m_b: the signed
// channel flows on its from- and to-side; the side stream's axial velocity is
// kappa times the arriving streams' mass-weighted mean velocity (#1178):
//   dP = (m_b^2 - m_a^2 + kappa m_leaving s) / (rho A^2),  s = max(m_a,0) - max(-m_b,0)
//   m_leaving = max(m_a - m_b, 0) + min(m_in, m_out): the side flows that LEAVE.
// m_in, m_out: the sums that enter and that leave (>= 0), where a station has
// both (#1609); 0 with one kind.
// (m^2: any flow direction, #815; s = m_a forward, m_b reversed, m_a + m_b
// where the flows meet, 0 when nothing arrives; C0 at each sign change)
// kappa is a LEAVING side stream's: 0.75 for a bleed, Bassett et
// al. (2001) K2/K5 Eq. 15 exactly. One that enters brings none, whatever the
// kappa (merge, Florschuetz; #1184). A segment carries half of the
// station at each end, each at its node's density.
constexpr double STATION_KAPPA_MERGE_NORMAL = 0.0;
constexpr double STATION_KAPPA_BLEED_BASSETT = 0.75;
// d_dY: d/d(mass fractions) of the gas at fixed (P, T), one per species (#1146).
struct StationHalfDrop { double dP, d_dm_a, d_dm_b, d_dP, d_dT, d_dm_in, d_dm_out;
                         std::vector<double> d_dY; };
// Both flows at the node's density: exact incompressible. The segments close
// their ends by chamber_merge_face_state (#1650).
StationHalfDrop station_half_drop(double m_a, double m_b, double P, double T,
                                  const std::vector<double>& X, double area, double kappa,
                                  double m_in = 0.0, double m_out = 0.0);
// The flow whose impulse m^2 / (rho A^2) over the node's static is a station's
// mean: m^2 = (m_a^2 + m_b^2) / 2, plus m_a m_b / 2 where the gas parts,
// m_a < 0 < m_b (#1655).
struct StationImpulseFlow { double m, d_dm_a, d_dm_b; };
StationImpulseFlow station_impulse_flow(double m_a, double m_b);
// Area change over a segment between two static ends (#812), Bernoulli, even in m:
//   m^2 / (2 rho) (1/A_to^2 - 1/A_from^2); zero for equal areas.
StationHalfDrop segment_area_change_drop(double m, double P, double T,
                                         const std::vector<double>& X, double area_from,
                                         double area_to);
// Reservoir entry into a duct: (1 + K_in) max(m, 0)^2 / (2 rho A^2);
// 0 for reversed flow (m < 0, outflow into a reservoir), C1 through m = 0.
StationHalfDrop channel_entry_drop(double m, double P, double T,
                                   const std::vector<double>& X, double area, double K_in);
// The same with the gas's compressible states (#1650): Pt - P at static P and
// stagnation temperature Tt, plus K_in heads lost; exact at any Mach number.
StationHalfDrop channel_entry_head(double m, double P, double Tt,
                                   const std::vector<double>& X, double area, double K_in);
// Friction in a duct of constant section, static to static, solved from the
// outlet (#1659): int rho dp - G^2 ln(rho_in / rho_out) = phi =
// int (f / 2D) G^2 dx at stagnation temperature Tt. Fanno, for any factor f.
struct FrictionRise { double dP, d_dm, d_dP, d_dT, d_dphi; std::vector<double> d_dY; };
FrictionRise duct_friction_rise(double m, double P, double Tt, const std::vector<double>& X,
                                double area, double phi);
// The same with wall heat in the momentum (#1665) and a changing section (#1678):
// stagnation temperature and section linear from the inlet's to the outlet's,
// phi[k] the whole duct's phi with the friction factor and the section at
// duct_march_station(k, phi.size() - 1) of the way, the outlet (1) first (#1652).
// DUCT_MARCH_CELLS (8) + 1 stations are what the ducts use. dP_section: the part
// of dP the section takes. choked: sonic ahead of the outlet (a cooled duct) or
// at the inlet of a widening one.
struct MarchRise { double dP, dP_section, d_dm, d_dP, d_dT_in, d_dT_out;
                   std::vector<double> d_dphi, d_dY; bool choked; };
double duct_march_station(int k, int cells);
MarchRise duct_march_rise(double m, double P, double Tt_in, double Tt_out,
                          const std::vector<double>& X, double area_in, double area_out,
                          const std::vector<double>& phi);

// Supply-side crossflow ratio of a duct-fed hole (McGreehan-Schotsch U1/Vi):
// U1 = (m_a + m_b)/(2 rho A) at the station, Vi = isentropic velocity from
// the duct's STATIC (P, T) to P_down (floored at CROSSFLOW_VI_FLOOR).
struct CrossflowRatio { double U1_over_Vi, U1, Vi, d_dm_a, d_dm_b, d_dP, d_dT, d_dP_down;
                        std::vector<double> d_dY; };
CrossflowRatio crossflow_velocity_ratio(double m_a, double m_b, double P, double T,
                                        const std::vector<double>& X, double P_down,
                                        double area);

// Wall-hole Cd under a grazing crossflow (#800, crossflow_cd.h), in
// q = G_ideal / G_c (ideal hole over crossflow mass velocity), resolved so
// Cd does not read the hole's own flow. Rogers & Hersh (1976) CR-2681:
// 0.97 (Gj/Gc)^0.534 injecting, 0.80 (Gj/Gc)^0.47 suction, joined C1 to Cd0
// over +/-ROGERS_HERSH_1976_CAP_BAND. Florschuetz, Metzger & Su (1982)
// CR-3630 Table 4.1 / Eq. 4.2 for the plates it covers (throws otherwise),
// its pieces made continuous within the printed digits.
constexpr double ROGERS_HERSH_1976_CAP_BAND = 0.1;
constexpr double ROGERS_HERSH_1976_INJECTION_A = 0.97, ROGERS_HERSH_1976_INJECTION_B = 0.534;
constexpr double ROGERS_HERSH_1976_SUCTION_A = 0.80, ROGERS_HERSH_1976_SUCTION_B = 0.47;
constexpr double FLORSCHUETZ_METZGER_SU_1982_CAP_BAND = 0.1;
constexpr double FLORSCHUETZ_METZGER_SU_1982_ZETA_C = 1.06, FLORSCHUETZ_METZGER_SU_1982_ZETA_X0 = 0.806,
                 FLORSCHUETZ_METZGER_SU_1982_ZETA_N = 0.602;
struct CrossflowCd { double Cd, dCd_dG_ideal, dCd_dG_c, dCd_dCd0; bool capped; };  // dCd_dCd0: Rogers & Hersh only
CrossflowCd rogers_hersh_1976_cd(double Cd0, double G_ideal, double G_c, bool suction);
// CR-2681's envelope by variable and branch (INFO, never a selector):
// Vi/V_inf 0.004-0.5 (Fig. 11); L/D 0.12-2.0 injecting (0.6-1.0 above
// Vi/V_inf 0.35, where the L/D independence is unconfirmed), 0.6-1.0 for
// suction (Sect. 5.2.3: the L/D effect is considerable; Fig. 11 is L/D 1);
// V_inf 24-85 m/s. Constants ROGERS_HERSH_1976_*.
struct RogersHersh1976Envelope { bool velocity_ratio, l_over_d, grazing_velocity; bool in_range() const; };
RogersHersh1976Envelope rogers_hersh_1976_envelope(double Vi_over_V_inf, double L_over_D,
                                                   double V_inf, bool suction);
bool florschuetz_metzger_su_1982_has_plate(double xn_d, double yn_d, double z_d);
CrossflowCd florschuetz_metzger_su_1982_cd(double xn_d, double yn_d, double z_d,
                                           double G_ideal, double G_c);

// EXIT (external) crossflow on a film-cooling hole (#1074, crossflow_cd.h):
// Rowbury, Oldfield & Lock (2001) Eqs. 7-8, an additive outlet loss on the
// no-crossflow Cd0, 1/Cd^2 = 1/Cd0^2 + A k_perp^-B - C, k_perp = rho_h u_h
// u_h,perp / (rho_m u_m^2) on the hole's ACTUAL flow, u_h,perp/u_h =
// 1/sqrt(cot^2 theta + 1 + tan^2 alpha) (Fig. 3, alpha from the surface
// normal; Table 1 settles it), rho_h the isentropic exit-plane density.
// A, B, C: Table 2 per set at (theta, alpha). Held below
// rowbury_2001_k_floor (Cd -> 0 and, for B > 1, no root of the hole's flow
// below it). Beyond rowbury_2001_k_fit_max(set) = max(tier 1: the k_perp the
// set's Table 1 rows provably reach, rowbury_2001_k_data_max; tier 2: the
// largest the authors applied it at) -- 4.7 / 4.3 / 3.8 (suction, tier 2,
// Fig. 9; data 0.58) / 0.13 / 0.054, combaero's choice -- the
// offset C fades (w = 1/(1 + (ln(k/k_fit)/FADE_WIDTH)^2), C1), so Cd -> Cd0 as
// k -> inf. Table 1's angle span is a flag, not a refusal. Cd > 1 can occur
// with the leading-edge set at Cd0 near 1 (not capped).
enum class Rowbury2001Set { CylindricalPressureSurface, CylindricalLeadingEdge,
                            CylindricalSuctionSurface, FanShapedPressureSurface,
                            FanShapedSuctionSurface };
constexpr double ROWBURY_2001_K_PERP_MIN = 0.01, ROWBURY_2001_FADE_WIDTH = 1.0,
                 ROWBURY_2001_UNIQUE_MARGIN = 0.5;
double rowbury_2001_k_fit_max(Rowbury2001Set set);   // max(k_data, k_applied)
double rowbury_2001_k_data_max(Rowbury2001Set set);  // tier 1 alone
struct Rowbury2001Coefficients { double A, B, C; };
Rowbury2001Coefficients rowbury_2001_coefficients(Rowbury2001Set set, double theta_deg,
                                                  double alpha_deg);  // throws A, B <= 0
double rowbury_2001_k_floor(Rowbury2001Set set, double theta_deg, double alpha_deg);
bool rowbury_2001_in_range(Rowbury2001Set set, double theta_deg, double alpha_deg);
struct Rowbury2001Cd { double Cd, dCd_dCd0, dCd_dk, delta, k_used; bool held, faded; };
Rowbury2001Cd rowbury_2001_exit_crossflow_cd(double Cd0, double k_perp, Rowbury2001Set set,
                                             double theta_deg, double alpha_deg);
struct Rowbury2001KPerp { double k, dk_dG, dk_drho_h, dk_dq_m; };
Rowbury2001KPerp rowbury_2001_k_perp(double G_h, double rho_h, double rho_m_u_m2,
                                     double theta_deg, double alpha_deg);
// Isentropic expansion (Pt, Tt) -> P, variable cp; analytic partials,
// drho_dY over mass fractions.
struct Rowbury2001ExitDensity { double rho, T, drho_dPt, drho_dTt, drho_dP;
                                std::vector<double> drho_dY; };
Rowbury2001ExitDensity rowbury_2001_exit_density(double Pt, double Tt, double P,
                                                 const std::vector<double>& X);

// The hole-Cd chain in one call (hole_cd.h): the composition point of the
// network's hole elements (python/combaero/network/hole_cd.py resolves the
// options, gathers the inputs and maps the partials onto unknown names).
// Terms, each the kernel's above: 1. base Cd0 -- Fixed (clamped into
// [HOLE_CD_FIXED_MIN, 1]), Metering (metering_cd_and_dRe at Re_D) or
// Discharge (the correlation at the hole Re and the inlet U1/Vi, inclination
// inside DischargeHoleGeometry; dCd/dRe 0 below discharge_cd_re_floor unless
// continue_re_floor); 2. the opt-in exit crossflow (Rowbury) on Cd0, off at
// rho_m_u_m2 <= 0; 3. the impingement jet law, which replaces the hole's Cd
// where it acts (its own partials, plus the hole's scaled by dCd/dCd0 in
// Rogers & Hersh's cap band, #1248; Rogers & Hersh capped: the hole's hold). Partials analytic, by input.
constexpr double HOLE_CD_FIXED_MIN = 1e-4;
enum class HoleCdBase { Fixed, Metering, Discharge };
enum class HoleCdJetCrossflow { Off, RogersHersh1976, FlorschuetzMetzgerSu1982 };
struct HoleCdModel { HoleCdBase base; double fixed_cd; MeteringCdCorrelation metering;
                     DischargeCdCorrelation discharge; bool continue_re_floor;
                     bool exit_crossflow; Rowbury2001Set exit_set;
                     double exit_theta_deg, exit_alpha_deg;
                     HoleCdJetCrossflow jet; double xn_d, yn_d, z_d; };
struct HoleCdInputs { double Re, U1_over_Vi, Re_D, G_h, rho_h, rho_m_u_m2, G_ideal, G_c;
                      bool suction; };
struct HoleCdResult {
    double Cd, dCd_dRe, dCd_dU1_over_Vi, dCd_dRe_D, dCd_dG_h, dCd_drho_h,
           dCd_drho_m_u_m2, dCd_dG_ideal, dCd_dG_c;
    double cd_base, cd_hole, dcd_base_dRe, dcd_base_dU1_over_Vi, dcd_base_dRe_D,
           inclination_dzeta;  // per term
    bool re_held, exit_active; double exit_ratio;
    Rowbury2001KPerp k_perp; Rowbury2001Cd exit;
    double exit_k_floor, exit_k_tier;  // tier 0 data, 0.5 authors' use, 1 faded
    bool exit_floor_above_fit, exit_in_range, jet_acts, jet_partials, jet_capped;
};
HoleCdResult hole_cd_compose(const HoleCdModel& model, const DischargeHoleGeometry& hole,
                             const OrificeGeometry& orifice, const HoleCdInputs& inputs);

// The supply drive of a duct-fed hole (#1087): the pressure its ideal flow is
// taken from. Total (the rule, the default): the duct's stagnation pressure,
// the closure's -residual (P + q; past the sonic static its bounded
// continuation), q at the mean duct flow m_dot through `area`. Static: the
// station static P (the pre-0.12 drive). Analytic partials of P_drive by P,
// Tt, m_dot (signed) and Y.
enum class HoleSupplyDrive { Static, Total };
struct HoleSupplyDriveResult { double P_drive, q_dyn, dP_dP, dP_dTt, dP_dm_dot;
                               std::vector<double> dP_dY; };
HoleSupplyDriveResult hole_supply_drive(HoleSupplyDrive drive, double P, double Tt,
                                        const std::vector<double>& Y, double m_dot,
                                        double area, bool incompressible = false);
// The supply-head recovery conversion (HoleCd.supply_recovery): a hole Cd
// referenced to the partly recovered drive Pf = P1 + f q1 (q1 = Pt1 - P1, f
// in [0, 1] the recovered fraction of the supply head) onto the total drive
// (the rule: holes run from the upstream total to the downstream static):
// Cd_T / Cd_base = m_id(Pf, Tf -> P2) / m_id(Pt1, Tt1 -> P2), both ideal
// flows from orifice_compressible_residuals_and_jacobian (Cd 1, beta 0);
// (P1, T1) the supply's static state, Tf = T1 (Tt1/T1)^s, s = ln(Pf/P1) /
// ln(Pt1/P1), the isentropic T at Pf through the static and stagnation
// states (both ends exact: f = 0 is the static-referenced conversion bit for
// bit, f = 1 is ratio 1). incompressible: sqrt((Pf - P2)/(Pt1 - P2)) (T1,
// Tt1 and Y do not enter). 0 where Pf <= P2; f outside [0, 1] throws.
// Analytic partials, d/df included. hole_static_to_total_cd_ratio is its
// f = 0 case. Pf, Tf: the plenum-fed-equivalent state the base Cd is
// referenced to (Tf = T1 at f = 0), with Tf's partials, set even where the
// ratio is 0: an impingement row's jet law takes its ideal density there (C2).
struct HoleDriveCdRatio { double ratio, d_dP1, d_dT1, d_dPt1, d_dTt1, d_dP2, d_df;
                          std::vector<double> d_dY;
                          double Pf, Tf, dTf_dP1, dTf_dT1, dTf_dPt1, dTf_dTt1, dTf_df; };
HoleDriveCdRatio hole_supply_recovery_cd_ratio(double P1, double T1, double Pt1, double Tt1,
                                               double P2, const std::vector<double>& Y,
                                               double f, bool incompressible = false);
HoleDriveCdRatio hole_static_to_total_cd_ratio(double P1, double T1, double Pt1, double Tt1,
                                               double P2, const std::vector<double>& Y,
                                               bool incompressible = false);

// Merge chamber (#471): the main-inlet face from the impulse balance
//   P_f + m_main^2 R T_f / (P_f A^2) = P + m_out^2/(rho A^2) - J/A
// with Tt and Tt_main STAGNATION temperatures (#578): the face's static T_f
// solves h(Tt_main) = h(T_f) + u_f^2/2, the outlet's comes from
// chamber_static_state. Subsonic root; Pt_face = P_f exp((s(Tt_main) -
// s(T_f))/R). Sensitivities analytic (the dT/dT_main field suffixes are
// with respect to Tt/Tt_main). `choked` flags a face that cannot carry the
// impulse subsonically.
struct MergeFaceState {
    double P_face, Pt_face, M_face; bool choked;
    double dPf_dm_main, dPf_dm_out, dPf_dJ, dPf_dP, dPf_dT, dPf_dT_main;
    double dPtf_dm_main, dPtf_dm_out, dPtf_dJ, dPtf_dP, dPtf_dT, dPtf_dT_main;
    // Mass-fraction gradients of the chamber gas and the main stream (#743).
    std::vector<double> dPf_dY, dPf_dY_main, dPtf_dY, dPtf_dY_main;
};
// incompressible (#588): the low-Mach limit, densities at the chamber P and
// the stagnation temperatures; linear in P_face, nothing to choke.
MergeFaceState chamber_merge_face_state(
    double m_main, double Tt_main, const std::vector<double>& X_main,
    double m_out, double P, double Tt, const std::vector<double>& X,
    double side_momentum, double area, bool incompressible = false);

// Streamwise jet impulse per unit cos(theta), J = m w: isentropic velocity to
// P (variable cp), or choked: w = u* + (P* - P)/(rho* u*), the sonic point
// on the isentrope at M = 1. Partials analytic (#816). C1 across choking;
// Cd does not enter.
// dJ_dY: d/d(mass fractions) of the jet's gas at fixed (Pt, Tt, P), one per species (#1146).
struct JetImpulse { double J, dJ_dm, dJ_dPt, dJ_dTt, dJ_dP; std::vector<double> dJ_dY; bool choked; };
JetImpulse jet_impulse(double m, double Pt, double Tt, double P,
                       const std::vector<double>& X);
```

```cpp
// ejector.h (namespace combaero::solver; default constants in global namespace ejector)
//
// Every ejector function throws std::invalid_argument for non-finite input and
// out-of-domain parameters (gamma > 1, r_gas > 0, efficiencies in (0, 1],
// recovery in (0, 1] (above 1: a gain beyond lossless mixing), 1 < A_p1/A_t
// <= A_3/A_t, positive areas, A_exit >= A_throat,
// losses and eps_frac >= 0, blend windows lo < hi); the standalone closures
// also need a finite, positive supply state. The two whole-element residual
// functions check their Newton iterates for finiteness only (#769).
struct EjectorGeometry { double area_ratio_nozzle; double area_ratio_mix; };

// Standalone supersonic / jet-pump closures (value-only and Jacobian variants):
double ejector_area_over_astar(double mach, double gamma);
double ejector_mach_from_area_ratio_supersonic(double area_ratio, double gamma);
double ejector_q_lambda(double lam, double gamma);
double ejector_choked_mass_flow(double Pt, double Tt, double area_throat,
                                double gamma, double r_gas, double eta);
std::tuple<double, double, double> ejector_choked_mass_flow_and_jacobian(
    double Pt, double Tt, double area_throat, double gamma, double r_gas, double eta);
double ejector_cd_nozzle_mass_flow(double Pt, double Tt, double p_static_down,
                                   double area_throat, double area_exit,
                                   double gamma, double r_gas, double eta, double eps_frac);
EjectorCDNozzleJacobian ejector_cd_nozzle_mass_flow_and_jacobian(
    double Pt, double Tt, double p_static_down, double area_throat, double area_exit,
    double gamma, double r_gas, double eta, double eps_frac);
EjectorCDExitStaticJacobian ejector_cd_nozzle_exit_static_and_jacobian(
    double m_dot, double Pt, double Tt, double area_throat, double area_exit,
    double gamma, double r_gas, double eta, double eps_frac);
EjectorEntrainmentResult ejector_entrainment_ratio(double p_g, double t_g, double p_e,
                                                   double t_e, const EjectorGeometry& geom,
                                                   double gamma);
EjectorEntrainmentJacobian ejector_entrainment_ratio_and_jacobian(
    double p_g, double t_g, double p_e, double t_e, const EjectorGeometry& geom, double gamma);
EjectorCriticalPressureResult ejector_critical_back_pressure(
    double p_g, double t_g, double p_e, double t_e, const EjectorGeometry& geom,
    double gamma, double r_gas, double recovery_efficiency);
EjectorCriticalPressureJacobian ejector_critical_back_pressure_and_jacobian(
    double p_g, double t_g, double p_e, double t_e, const EjectorGeometry& geom,
    double gamma, double r_gas, double recovery_efficiency);
EjectorCriticalPressureJacobian ejector_dead_head_back_pressure_and_jacobian(
    double p_g, double t_g, double p_e, double t_e, const EjectorGeometry& geom,
    double gamma, double r_gas, double recovery_efficiency);
EjectorJetPumpDischargeJacobian ejector_jetpump_discharge_and_jacobian(
    double p_g, double t_g, double p_e, double t_e, double p_py, double omega,
    double gamma, double recovery_efficiency, double eta_primary = 1.0,
    double eta_secondary = 1.0);

// Flag and clamp (#945): the two bisections return their bracket end for a
// target outside the bracket and say so. The nozzle-exit Mach (bracket
// M in [1, 50]) by ejector_nozzle_exit_mach and the element result's
// nozzle_exit_mach_out_of_range; the C-D nozzle exit-static inverse
// (P_py in [P*, Pt (1 - 1e-12)]) by EjectorCDExitStaticJacobian::out_of_range,
// with the clamped function's partials (0, k, 0). -1 below, +1 above, 0 in.
struct EjectorNozzleExitMach { double mach; int out_of_range; };
EjectorNozzleExitMach ejector_nozzle_exit_mach(double area_ratio, double gamma);
//
// Ejector operating anchors (P_c*, P_b0): the end of the critical plateau and
// the far end of the subcritical droop. Two closure families, selected as a
// pair by ejector_element_residuals_and_jacobian's anchor_closure argument:
enum class EjectorAnchorClosure : int { kracik_dvorak = 0, huang1999 = 1 };
// huang1999: P_c* by Huang 1999's printed chain (phi_m mixing, Eq. 19; normal
// shock; isentropic diffuser), C2 through a sonic mixed flow; and P_b0 by the
// sudden expansion over A_3 (zero secondary flow, closed-form subsonic exit).
// Both (value, d/d{p_g, t_g, p_e, t_e}); value.p_c_pa carries the anchor.
double ejector_huang_mixing_coefficient(double area_ratio_mix);
EjectorCriticalPressureJacobian ejector_huang_critical_back_pressure_and_jacobian(
    double p_g, double t_g, double p_e, double t_e, const EjectorGeometry& geom,
    double gamma, double r_gas, double recovery_efficiency);
EjectorCriticalPressureJacobian ejector_sudden_expansion_dead_head_and_jacobian(
    double p_g, double t_g, double p_e, double t_e, const EjectorGeometry& geom,
    double gamma, double r_gas, double recovery_efficiency);
// The whole element (4 rows, Jacobian over its nine unknowns) takes the pair
// as its last argument, default huang1999. Beside `jacobian[4][9]` it returns
// each row's partials in the gas, `d_dgamma[4]` and `d_dr_gas[4]`: gamma and
// r_gas are the secondary port gas's, which moves with the flows, and the
// EjectorElement chains them onto that node's T0 and composition (#1246).
EjectorElementResidualJacobian ejector_element_residuals_and_jacobian(
    double mp, double ms, double mdot_out, double p_g, double t_g, double p_e,
    double t_e, double p_out, double p_py, const EjectorGeometry& geom,
    double area_throat, double area_nozzle_exit, double area_secondary,
    double gamma, double r_gas, double eta_primary, double eta_secondary,
    double recovery_efficiency, double eps_frac, double s_choke_lo,
    double s_choke_hi, double s_sub_lo, double s_sub_hi,
    EjectorAnchorClosure anchor_closure = EjectorAnchorClosure::huang1999);
```

```cpp
// Incompressible jet pump (#588), the ejector's low-Mach limit: Sanger 1968
// (NASA TN D-4445 App. B) with each stream at its own specific volume v = 1/rho.
// Rows R0..R3 (nozzle, suction, mass, outlet) and their Jacobian over
// (mp, ms, mo, Pt_p, v_p, Pt_s, v_s, Pt_o, p3); p4, q4 at the mixing-duct exit.
EjectorJetPumpIncompressibleResult ejector_jetpump_incompressible_residuals_and_jacobian(
    double mp, double ms, double mo, double pt_p, double v_p, double pt_s,
    double v_s, double pt_o, double p3, double area_nozzle_exit,
    double area_secondary, double area_mixing, double k_nozzle,
    double k_suction, double k_throat, double k_diffuser, double recovery);
```

### Wall Coupling
```cpp
WallCouplingResult wall_coupling_and_jacobian(
    double h_a, double T_aw_a, double h_b, double T_aw_b,
    double t_over_k,   // wall_thickness / wall_conductivity [m²·K/W]
    double A           // contact area [m²]
);
WallCouplingResult wall_coupling_and_jacobian(
    double h_a, double T_aw_a, double h_b, double T_aw_b,
    const std::vector<double>& t_over_k_layers, double A,
    double R_fouling = 0.0);
// h is used as given at or above WALL_HTC_KNEE = 1e-2 W/(m^2 K); below it the
// C1, strictly positive floor knee^2/(2 knee - h), so a correlation driven to
// h <= 0 at a solver iterate still gives a finite wall. dQ/dh is the slope of
// the floored value.

// What the network uses (#627): the heat two streams exchange, the
// epsilon-NTU integral along the wall, Q = eps(NTU, C_r) C_min (T_aw_a -
// T_aw_b) at the inlets. The linear form above is its NTU -> 0 limit.
// C = |m| cp [W/K]; +inf for a node side (a reservoir). counterflow follows
// from the flow signs and ThermalWall.orientation. Finite at C = 0
// (Q -> C dT), C = inf and C_a = C_b; adds dQ_dC_a, dQ_dC_b, UA and
// effectiveness to the result.
WallCouplingResult wall_exchange_and_jacobian(
    double h_a, double T_aw_a, double C_a,
    double h_b, double T_aw_b, double C_b,
    const std::vector<double>& t_over_k_layers, double A,
    double R_fouling, bool counterflow);

// Walls that share streams (#1627, #1707): all their heat from the streams' own
// equations along the walls, exact at constant UA and cp. h and k(T) of the walls
// are the caller's; the solver takes them at T_mean (#1712). wall_streams.h has the
// equations and the method, heat_transfer.h the limits.
struct WallOnStreams {
    int stream_a, stream_b;  // shared streams by number from 0; -1: not shared
    double UA, C_a, C_b;     // [W/K], C = +inf for a reservoir; a shared stream's
                             // is its gas's (below)
    double dT;               // T_aw_a - T_aw_b at the inlets [K]
    bool counterflow;
    double share;            // of Q that goes into the streams [-]
    int gap_a, gap_b;        // impingement gaps it shares with other walls of the plate; -1: none
};
struct SharedStream {        // cp the secant between its inlet and its own outlet
    double m;                // [kg/s]
    double T_in;             // [K]
    std::vector<double> X;   // [mol/mol]; empty: a fluid of constant cp
    double cp;               // [J/(kg*K)], that one's
};
struct WallSetSlopes {       // [i][j]: result i by wall j's input
    std::vector<std::vector<double>> dUA, dC_a, dC_b, ddT, dshare;
    std::vector<std::vector<double>> dC;     // [i][s]: by stream s's capacity rate
};
struct WallSetResult {
    std::vector<double> Q;   // per wall [W], positive A->B
    // per shared stream: outlet and mean along the walls [K], heat taken up [W]
    std::vector<double> T_out, T_mean, heat;
    std::vector<double> dC_dT_in;            // per shared stream [W/K^2]
    WallSetSlopes dQ, dT_mean, dheat;        // T_mean's at a fixed T_in
};
WallSetResult wall_set_exchange_and_jacobian(const std::vector<WallOnStreams>& walls,
                                             const std::vector<SharedStream>& streams,
                                             bool slopes = true);
// Both forms also give dQ_dR_wall = dQ/d(t/k) of any one layer (#932).

// A k(T) wall (#932, #1201): each layer's t/k evaluated over its two face
// temperatures (T_i, T_{i+1}) in wall_temperature_profile, iterated to a
// fixed point by the caller. The total derivatives of R_wall = sum t/k
// through that fixed point, by implicit differentiation, with dr_dT_a =
// d(t/k)_i/dT_i and dr_dT_b = d(t/k)_i/dT_{i+1} (0 for a constant k):
std::array<double, 4> wall_resistance_fixed_point_derivatives(
    double T_hot, double T_cold, double h_hot, double h_cold,
    const std::vector<double>& t_over_k, double R_fouling,
    const std::vector<double>& dr_dT_a,
    const std::vector<double>& dr_dT_b);  // dR_wall/d(T_hot, T_cold, h_hot, h_cold)

// materials.h (namespace combaero::materials): k(T) database and envelope helpers
namespace materials {
struct ConductivityAndSlope { double k; double dk_dT; };
struct ConductivityMeanAndDerivatives { double k; double dk_dT1; double dk_dT2; };
struct ThermalMaterial {
    std::string name;
    std::function<ConductivityAndSlope(double)> kd_func;
    double T_min, T_max;
    std::string source, notes;
    double T_solidus;
    std::string solidus_source;
    bool hot_cap_at_data_end;
};
const ThermalMaterial& get_material(const std::string& name);
std::vector<std::string> list_materials();
// k [W/(m*K)] and its analytic dk/dT on every path (data, #882 envelope fade
// when extrapolate = false, linear continuation when extrapolate = true).
double material_conductivity(const std::string& name, double T, bool extrapolate);
ConductivityAndSlope material_conductivity_and_slope(
    const std::string& name, double T, bool extrapolate);
// Integral-mean k over [T1, T2] [W/(m*K)] and its exact partial derivatives
// wrt T1 and T2 [W/(m*K^2)] (#1201): (theta(T1) - theta(T2)) / (T1 - T2),
// closed form per table interval and on the #882 envelope / continuation.
ConductivityMeanAndDerivatives material_conductivity_mean(
    const std::string& name, double T1, double T2, bool extrapolate = false);
double envelope_T_min(const ThermalMaterial& mat);
double envelope_T_max(const ThermalMaterial& mat);
bool material_in_range(const std::string& name, double T);
void validate_temperature(const std::string& material_name, double T, double T_min, double T_max);

// Direct k(T) functions [W/(m*K)] (strictly inside each material's sourced range):
double k_inconel718(double T);         double k_inconel625(double T);
double k_haynes230(double T);          double k_hastelloy_x(double T);
double k_haynes188(double T);          double k_haynes263(double T);
double k_haynes25(double T);           double k_nimonic75(double T);
double k_copper(double T);             double k_alumina(double T);
double k_x22crmov12_1(double T);       double k_bondcoat_nicocraly(double T);
double k_stainless_steel_316(double T); double k_stainless_steel_310(double T);
double k_stainless_steel_304(double T);
double k_tbc_ysz(double T, double hours = 0.0, bool is_ebpvd = false);
}
```

### Slot Film-Side h (`slot_film_htc.h`, #962)

The heat transfer coefficient under a 2-D slot film, on the adiabatic-wall
temperature. Default: Seban (1960) Fig. 12 as DRAWN, `St_s = 0.135 Re_s^-0.3
(x/s)^-0.3` (curve B; Eq. 13 prints 0.10) and `0.40 Re_s^-0.3 (x/s)^-0.6`
(curve C; printed 0.41), C1-blended over +-0.1 decade at their x/s-37
crossing. Named option: Ballal & Lefebvre (1973) Eq. 6 = Lefebvre & Ballal
Eq. 8.44, `Nu_x = 0.10 Re_s^0.8 (x/s)^0.44`. The constants live in
`namespace seban1960` / `namespace ballal_lefebvre1973`, the validity box
included. The header comment gives the derivation and the misprint
evidence.

```cpp
#include "slot_film_htc.h"

// Span means over [x_start, x_end] / s, the in-box part (x/s <= 300 / 50)
SlotFilmStanton slot_film_stanton_seban_1960(double x_start_over_s,
    double x_end_over_s, double Re_s, double C_near = seban1960::C_near,
    double C_far = seban1960::C_far);   // St, dSt_dRe, fraction_in_box, branch, flags
SlotFilmNusselt slot_film_nusselt_ballal_lefebvre_1973(double x_start_over_s,
    double x_end_over_s, double Re_s);  // Nu_s = h s / k_s, dNu_dRe, ...

// A wall side's h: h_duct + w(M) f_x (h_film - h_duct), slot-fluid properties
// at (T_s, P_s, X_s), G_s = m_s / A_slot, M = G_s / G_gas. Hands back to the
// duct below M_handback (1.0 / 1.3, C1 over SLOT_FILM_HTC_HANDBACK_BAND = 0.1)
// and past x/s max.
SlotFilmHtc slot_film_htc_seban_1960(double x_start, double x_end, double s,
    double G_s, double M, double h_duct, double T_s, double P_s,
    const std::vector<double>& X_s);
SlotFilmHtc slot_film_htc_ballal_lefebvre_1973(double x_start, double x_end, double s,
    double G_s, double M, double h_duct, double T_s, double P_s,
    const std::vector<double>& X_s);
// SlotFilmHtc: h, dh_dG_s, dh_dT_s, dh_dM, dh_dh_duct (analytic), h_film,
// Re_s, fraction_in_box, weight_M, branch, x_in_box, Re_in_box, M_in_box
```

### Liner Radiation (`liner_radiation.h`, #793)

Lefebvre & Ballal (2010) Ch. 8: gray, lumped liner radiation. The header's
comment block holds the equations, the book's errata (Eq. 8.9 prints
"2 - exp") and the alternatives that are not shipped (L Eqs. 8.12-8.14;
beam length 3.6 V/A). Each kernel returns its value with analytic partials.

```cpp
// Constants: STEFAN_BOLTZMANN (CODATA 2018), REEVES_EMISSIVITY_COEFF = 290
// [kPa^-1 m^-0.5 K^1.5], LUMINOSITY_HYDROGEN_COEFF = 336,
// BEAM_LENGTH_COEFF_LEFEBVRE = 3.4, BEAM_LENGTH_COEFF_HOWELL = 3.6.

// Eq. 8.11: eps_g = 1 - exp[-290 (P/1000) L (q l_b)^0.5 Tg^-1.5], P in Pa.
GasEmissivityResult gas_emissivity_luminous(double T_g, double P, double q,
                                            double l_b, double L = 1.0);
// {eps, deps_dT, deps_dP, deps_dq, deps_dl_b, deps_dL}

std::tuple<double, double> luminosity_factor_hydrogen(double H_mass_percent);
// Eq. 8.15: (L = 336/H^2, dL/dH)

// Eq. 8.7: R1 = 0.5 sigma (1 + eps_w) eps_g Tg^1.5 (Tg^2.5 - Tw^2.5)
LinerGasRadiationResult liner_gas_radiation(double T_g, double T_w,
                                            double eps_g, double eps_w);
// {R1, dR1_dT_g (fixed eps_g), dR1_dT_w, dR1_deps_g, dR1_deps_w}

// Eq. 8.17 per unit liner area: (R2, dR2/dT_w, dR2/dT_c)
std::tuple<double, double, double> liner_casing_radiation(
    double T_w, double T_c, double eps_w, double eps_c, double area_ratio);
double liner_casing_exchange_factor(double eps_w, double eps_c, double area_ratio);

double mean_beam_length(double volume, double area,
                        double coeff = BEAM_LENGTH_COEFF_LEFEBVRE);  // Eq. 8.10

// q = m(C + H atoms) / m(rest), and dq/dY: the same for reactants and products.
std::tuple<double, std::vector<double>> elemental_fuel_air_ratio(
    const std::vector<double>& Y);

// A wall's local balance with radiation on a face (kind 0 none, 1 gas
// Eq. 8.7 with k = 0.5 sigma (1 + eps_w) eps_g, 2 surface Eq. 8.17 with k the
// exchange factor): Newton on the two surface temperatures, folded into
// effective sides H = h + h_r, T* = (h T_aw + h_r T_src) / H, where h_r is
// the radiation written exactly as a conductance (a divided difference,
// finite at T_s = T_src). Total derivatives by implicit differentiation
// (DualN) in [T_aw_a, h_a, T_aw_b, h_b, R_wall, T_src_a, k_a, T_src_b, k_b].
WallRadiationSides wall_radiation_sides(
    double T_aw_a, double h_a, double T_aw_b, double h_b, double R_wall,
    int kind_a, double T_src_a, double k_a,
    int kind_b, double T_src_b, double k_b);

// The face of a wall whose other side is adiabatic (#970): its own balance
// h (T_aw - T_s) + h_r(T_s) (T_src - T_s) = 0, h_r as above. Kind 0 (or
// k = 0): T_s = T_aw exactly. The left side falls strictly with T_s, so the
// root is unique, between T_aw and T_src (bracketed Newton). Returns T_s,
// h_r, q_rad = h_r (T_src - T_s) [W/m^2] and dT_s/d[T_aw, h, T_src, k]
// (implicit differentiation, DualN).
WallAdiabaticFace wall_adiabatic_face(
    double T_aw, double h, int kind, double T_src, double k);
```

### Pressure-Dependent WSGG Emissivity (`wsgg_bordbar2021.h`, #1071)

Bordbar et al. (2021), Int. J. Heat Mass Transfer 173, 121207 (CC BY 4.0):
non-luminous H2O-CO2, 300-3000 K, Mr = x_H2O/x_CO2 0.1-4, ten pressure sets
0.1-80 atm. The header's comment block holds Eqs. 7-11, the interpolation
between the sets and the clamps; the constants are Appendix A's, in
`wsgg_bordbar2021_data.h`.

```cpp
// Constants: WSGG_BORDBAR2021_T_REF = 1500 K, _T_MIN/_T_MAX = 300/3000 K,
// _MR_MIN/_MR_MAX = 0.1/4, WSGG_PA_PER_ATM = 101325.

// One tabulated set's gray gases (Eqs. 8, 10, 11): a[4] [-], kappa[4] [1/(atm m)].
// Unclamped: throws outside the fitted range or off a tabulated pressure.
WsggGrayGases wsgg_bordbar2021_gray_gases(double p_set_atm, double T, double Mr);

// eps across the sets (linear in ln P, each set at the actual path), clamped.
WsggEmissivityResult gas_emissivity_bordbar2021(double T_g, double P,
                                                double x_h2o, double x_co2,
                                                double l_b);
// {eps, deps_dT, deps_dP, deps_dx_h2o, deps_dx_co2, deps_dl_b}

// The same from mass fractions: {eps, deps_dT, deps_dP, deps_dl_b, deps_dY}.
WsggMixtureEmissivityResult gas_emissivity_bordbar2021_mixture(
    double T_g, double P, const std::vector<double>& Y, double l_b);
```

### Data Structures
```cpp
struct ChannelResult {
    // Primary outputs
    double h;              // Heat transfer coefficient [W/(m²·K)]
    double Nu;             // Nusselt number [-]
    double Re;             // Reynolds number [-]
    double Pr;             // Prandtl number [-]
    double f;              // Friction factor [-]
    double dP;             // Pressure drop [Pa]
    double M;              // Mach number [-]
    double T_aw;           // Adiabatic wall temperature [K]
    double q;              // Heat flux [W/m²] (nan if T_hot not supplied)

    // Jacobians
    double dh_dmdot;       // dh/dmdot [W/(m²·K·kg/s)]
    double dh_dT;          // dh/dT [W/(m²·K²)]
    double ddP_dmdot;      // d(dP)/dmdot [Pa·s/kg]
    double ddP_dvelocity;  // d(dP)/d(velocity) [Pa·s/m] - chain from this, not
                           // ddP_dmdot, which uses the correlation's own flow area
    double ddP_dT;         // d(dP)/dT [Pa/K]
    double dT_aw_dmdot;    // dT_aw/dmdot [K·s/kg]
    double dT_aw_dT;       // dT_aw/dT [-] (approx 1 at low Mach)
    double dT_aw_dP;       // dT_aw/dP [K/Pa] at fixed mdot, T (#496)
    double dq_dmdot;       // dq/dmdot [W·s/(m²·kg)]
    double dq_dT;          // dq/dT [W/(m²·K)]
    double dq_dT_hot;     // dq/dT_hot [W/(m²·K)]
    // Mass-fraction gradients at fixed mdot, T, P (#717); channel_smooth
    // fills them, other correlations leave them empty (read as zero).
    std::vector<double> dh_dY, dT_aw_dY;
};

struct WallCouplingResult {
    double Q;              // Heat transfer rate [W] (positive A -> B)
    double T_hot;          // Hot-side wall surface temperature [K]
    double dQ_dh_a;        // ∂Q/∂h_a [m²·K]
    double dQ_dh_b;        // ∂Q/∂h_b [m²·K]
    double dQ_dT_aw_a;     // ∂Q/∂T_aw_a [W/K]
    double dQ_dT_aw_b;     // ∂Q/∂T_aw_b [W/K]
    double dQ_dC_a;        // ∂Q/∂C_a [K] (wall_exchange_and_jacobian only)
    double dQ_dC_b;        // ∂Q/∂C_b [K] (wall_exchange_and_jacobian only)
    double UA;             // Overall conductance [W/K] (wall_exchange_and_jacobian only)
    double effectiveness;  // Q / (C_min dT) [-] (wall_exchange_and_jacobian only)
    double dQ_dR_wall;     // ∂Q/∂(t/k) = ∂Q/∂R_fouling [W²/(m²·K)]
    // wall_exchange_and_jacobian only
    double dUA_dh_a, dUA_dh_b;                // [m²]
    double dUA_dR_wall;                       // [W²/(m²·K²)]
};
```

---

## Geometry Utilities (geometry.h)

```cpp
double hydraulic_diameter(double A, double P_wetted);         // 4 A / P
double hydraulic_diameter_rect(double a, double b);            // 2ab / (a + b)
double hydraulic_diameter_annulus(double D_outer, double D_inner);  // Do - Di
double circular_area(double D);
double annular_area(double D_outer, double D_inner);           // pi (Do^2 - Di^2) / 4
double cylinder_volume(double D, double L);
// Every free function and non-inline struct method throws std::invalid_argument
// unless D_outer > D_inner >= 0 and every size it uses is finite and positive
// (NaN and inf included, #769); the inline Annulus::radius_inner() and
// radius_outer() return D_inner / 2.0 and D_outer / 2.0 without validation.

struct Tube { double L, D; area(); volume(); perimeter(); };
struct Annulus {
    double L, D_inner, D_outer;   // diameters [m]
    int n_azimuthal_max = 5;      // acoustic solvers
    D_mean(); gap();              // gap = (Do - Di) / 2, half the hydraulic diameter
    area(); volume(); circumference();  // circumference = pi D_mean
    radius_inner(); radius_outer();
};
struct CanAnnularFlowGeometry {   // primary zone + transition + annulus
    double L, D_inner, D_outer, L_primary, D_primary, L_transition;
    // Annulus helpers plus area_primary, volume_primary, volume_transition,
    // volume_total, length_total
};

double residence_time(double V, double Q);
double residence_time_mdot(double V, double mdot, double rho);
// overloads for Tube, Annulus, CanAnnularFlowGeometry; space_velocity(Q, V)
```

`channel_roughness` lives in friction.h.

---

## Orifice Flow (orifice.h)

Top-level types and functions in `orifice.h` are declared in the **global
namespace** (with correlation sub-namespaces under `orifice::`).

### Geometry and State
```cpp
enum class OrificeType {
    SharpThinPlate, ThickPlate, RoundedEntry, Conical, QuarterCircle, UserDefined
};

// Pressure taps (ISO 5167-2:2003 5.3.2.1). A measurement choice: it fixes
// what C is referenced to, not what the plate does to the flow.
enum class OrificeTap { Corner, D_D2, Flange };

struct OrificeGeometry {
    double d, D;
    OrificeTap tap = OrificeTap::Flange;
    double t, r, bevel;

    double beta() const;          // Diameter ratio d/D [-]
    double area() const;          // Orifice area [m²]
    double t_over_d() const;      // Thickness ratio t/d [-]
    double r_over_d() const;      // Radius ratio r/d [-]
    bool is_valid() const;
};

struct OrificeState {
    double Re_D, dP, rho, mu;

    double Re_d(double beta) const;  // Orifice Reynolds number (based on d)
};
```

### Cd Correlations
```cpp
// NORMED measurement orifice: a standardised plate in a pipe, Cd referenced
// to the TAPPING differential, every member a function of beta = d/D.
enum class MeteringCdCorrelation {
    ReaderHarrisGallagher,          // ISO 5167-2:2003
    Constant, UserFunction
};
// Stolz (ISO 5167:1980) and Cd_Stolz were removed in 0.9.0 (#876): ISO
// replaced it with Reader-Harris/Gallagher (ISO 5167-1:1991/Amd 1:1998,
// ISO 5167-2:2003). Use ReaderHarrisGallagher / Cd_ReaderHarrisGallagher.

// Reader-Harris/Gallagher at geom.tap, with the small-pipe term below 71.12 mm.
double Cd_sharp_thin_plate(const OrificeGeometry& geom, const OrificeState& state);
// (Cd, dCd/dRe_D), analytic; held below ISO's lower Re_D bound (below).
// The network orifice's flow column uses it (dRe_D/dm = Re_D/|m|).
std::tuple<double, double> Cd_sharp_thin_plate_and_dRe(const OrificeGeometry& geom,
                                                       const OrificeState& state);
// (Cd, dCd/dRe_D) of ReaderHarrisGallagher at geom.tap; the network
// element's only metering entry point. Constant/UserFunction throw. RHG below
// Re_b = metering_cd_re_min is HELD (#873, 0.8.0), entered C1 in ln Re_D over
// orifice::metering_hold::blend_ln_re = 0.1 just below Re_b (the slope ramps
// linearly to 0); at Re_D >= Re_b nothing changed. The form and its
// derivative are in include/orifice.h. A 1.5 cap stays for flange taps below
// D ~32 mm.
std::tuple<double, double> metering_cd_and_dRe(MeteringCdCorrelation id,
                                               const OrificeGeometry& geom, double Re_D);
// RHG's lower Re_D bound, ISO 5167-2:2003 5.3.1 (5000, 16000 b^2 above
// beta 0.56, flange max(5000, 170 b^2 D[mm])). Throws std::invalid_argument
// for every other correlation (Constant/UserFunction carry no formula).
double metering_cd_re_min(MeteringCdCorrelation id, const OrificeGeometry& geom);
// ISO 5167-2:2003 5.3.1 range (Reader-Harris/Gallagher); Constant and
// UserFunction return true.
bool metering_cd_in_range(MeteringCdCorrelation id, const OrificeGeometry& geom,
                          double Re_D);
// ISO 5167-2:2003 5.4.1: permanent loss / tapping differential of a plate
// between equal pipes, k = [s - C b^2] / [s + C b^2], s = sqrt(1 - b^4 (1 - C^2)),
// and dk/dC. Derived for vena-contracta (D-D/2) taps. Throws outside
// 0 < beta < 1 or C <= 0.
std::tuple<double, double> permanent_loss_ratio_and_dC(double beta, double C);
// Loss of an orifice's jet over its tapping differential, any pipes before and
// behind (#1556): the parts r_i of the jet they carry away expand from the
// vena contracta to b_i = F0/F2 of the hole's velocity,
//   k = sum r_i (s - C b_i)^2 / (1 - beta^4),  s = sqrt(1 - beta^4 (1 - C^2)).
// JetBehind holds the sums of r_i (carried), r_i b_i (momentum) and r_i b_i^2
// (energy). One pipe of the approach's size: ISO 5167-2's k above; beta = 0:
// Idelchik (1966) Eq. 3-8. OrificeLossRatio: k and its derivatives in C, beta
// and the three. Throws outside 0 <= beta < 1, C > 0 and
// 0 <= energy <= momentum <= carried <= 1.
OrificeLossRatio orifice_loss_ratio(double beta, double C, const JetBehind& jet);
// (Cd, dCd/dD) of metering_cd_and_dRe's Cd at fixed bore and Re_D: for a pipe
// that moves with the flows (#1530).
std::tuple<double, double> metering_cd_and_dD(MeteringCdCorrelation id,
                                              const OrificeGeometry& geom, double Re_D);
// ISO 5167-1 velocity-of-approach factor E = 1 / sqrt(1 - beta^4); 1 outside
// 0 < beta < 1 (no approach pipe, or bore >= pipe).
double velocity_of_approach_factor(double beta);

// Jobson (1955), Proc. IMechE 169, 767: compressible contraction of a
// sharp-edged orifice from its incompressible Ci (#854). Force defect with the
// approach-velocity extension, f = 1/Ci - 1/(2 Ci^2) - Cv b^2 + Cv^2 b^4 / 2
// (Eq. 5 at beta = 0). Constants in orifice::jobson1955 (Ci 0.5-0.7, beta
// <= 0.75: a diagnostic range) and orifice::iso5167_expansibility (Eq. 5).
double jobson_force_defect(double Ci, double beta = 0.0, double Cv = 1.0);
// Ci of an orifice whose incompressible flow is Cd E A sqrt(2 rho1 dp):
// Cv Ci / sqrt(1 - (Cv Ci)^2 beta^4) = Cd E.
double jobson_ci_from_cd(double Cd, double beta = 0.0, double Cv = 1.0);
// The paper's C(r), reservoir-fed: Eq. (11) for r >= r_c, Eq. (15) below.
double jobson_contraction_coefficient(double r, double Ci, double n);
// mdot / mdot_inc at the same upstream static state, r = p2/p1, the beta
// extension solved to consistency (bracketed Newton, unique root, any r in
// (0, 1], #957): comparable with ISO 5167-2 Eq. (5).
double jobson_expansibility(double r, double beta, double Ci, double n);

// Fixed Cd from an explicit value. make_correlation(MeteringCdCorrelation::Constant)
// can only return the default, so this is how a chosen constant is pinned.
std::unique_ptr<OrificeCorrelationBase> make_correlation(MeteringCdCorrelation id);
std::unique_ptr<OrificeCorrelationBase> make_constant_correlation(double Cd);
using CdFunction = std::function<double(const OrificeGeometry&, const OrificeState&)>;
std::unique_ptr<OrificeCorrelationBase> make_user_correlation(
    CdFunction fn, const std::string& name = "UserDefined");
std::unique_ptr<OrificeCorrelationBase> make_tabulated_correlation(
    const std::vector<double>& beta_values, const std::vector<double>& Re_values,
    const std::vector<std::vector<double>>& Cd_table,
    const std::string& name = "Tabulated");

namespace orifice {
std::tuple<double, double> tap_positions(OrificeTap tap, double D);
double Cd_ReaderHarrisGallagher(double beta, double Re_D, double D,
                                OrificeTap tap = OrificeTap::Flange);
double K_from_Cd(double Cd, double beta);
double Cd_from_K(double K, double beta);
}

// Orifice flow calculations, Cd-Re solver, and utilities
double orifice_mdot(const OrificeGeometry& geom, double Cd, double dP,
                    double rho, double epsilon = 1.0);
double orifice_dP(const OrificeGeometry& geom, double Cd, double mdot,
                  double rho, double epsilon = 1.0);
double orifice_Cd_from_measurement(const OrificeGeometry& geom,
                                   double mdot, double dP, double rho);
double solve_orifice_mdot(
    const OrificeGeometry& geom, double dP, double rho, double mu,
    double P_upstream = 101325.0, double kappa = 0.0,
    MeteringCdCorrelation correlation = MeteringCdCorrelation::ReaderHarrisGallagher,
    double tol = 1e-6, int max_iter = 20);

struct OrificeFlowResult {
    double mdot, v, Re_D, Re_d, Cd, epsilon, rho_corrected;
};
OrificeFlowResult orifice_flow(
    const OrificeGeometry& geom, double dP, double T, double P, double mu,
    double Z = 1.0, const std::vector<double>& X = {}, double kappa = 0.0,
    MeteringCdCorrelation correlation = MeteringCdCorrelation::ReaderHarrisGallagher);

double orifice_velocity_from_mdot(double mdot, double rho, double d, double Z = 1.0);
double orifice_area_from_beta(double D, double beta);
double beta_from_diameters(double d, double D);
double orifice_Re_d_from_mdot(double mdot, double d, double mu);
double expansibility_factor(double beta, double dP, double P_upstream, double kappa);
```

### Discharge holes: a separate selector

A hole in a wall that dumps coolant out of its circuit is not a metering
orifice: there is no pipe to form `beta` with, and `Cd` depends on `L/d`,
`r/d` and the approach crossflow instead. It gets its own selector and its own
geometry/state pair.

```cpp
enum class DischargeCdCorrelation {
    McGreehanSchotsch1988,   // cooling hole with inlet crossflow
    Idelchik1966Sharp,       // diagram 4-17, Re 25..1e6
    Idelchik1966Thick,       // diagram 4-18a, deep hole
    Idelchik1966Beveled,     // diagram 4-18b
    Idelchik1966Rounded,     // diagram 4-18c
    Lichtarowicz1965,        // long orifice, l/d 2-10, Re >= 10 (Eq. 12 fitted to 2e4)
    Constant
};

struct DischargeHoleGeometry {
    double d, L, r, bevel;   // [m]; no pipe diameter, by design
    double inclination_deg = 90.0;  // hole axis to wall [deg]; < 90 opts in
                                    // to Idelchik diagram 3-2 (Thick only)
    double L_over_d() const;
    double r_over_d() const;
    double bevel_over_d() const;
    double area() const;
    bool is_inclined() const;  // inclination_deg < 90
    bool is_valid() const;
};

// Idelchik diagram 3-2's inclined-inlet increment over the normal sharp
// inlet: 0.3 cos(delta) + 0.2 cos^2(delta), exactly 0 at 90 deg. Geometry
// only; throws outside 0 < delta <= 90.
double discharge_inclination_dzeta(double inclination_deg);

struct DischargeHoleState {
    double Re;            // based on the hole diameter
    double U1_over_Vi;    // INLET tangential velocity ratio; 0 for a plenum
};

class DischargeCorrelationBase {
public:
    virtual double Cd(const DischargeHoleGeometry&, const DischargeHoleState&) const = 0;
    // (Cd, dCd/dRe, dCd/d(U1_over_Vi)), analytic
    virtual std::tuple<double, double, double> Cd_and_derivatives(
        const DischargeHoleGeometry&, const DischargeHoleState&) const = 0;
    virtual std::string name() const = 0;
};

std::unique_ptr<DischargeCorrelationBase> make_discharge_correlation(DischargeCdCorrelation id);
std::unique_ptr<DischargeCorrelationBase> make_constant_discharge_correlation(double Cd);

// Which input lies outside the source's own range, by variable: INFO to
// report beside the result, never a selector and never a warning (Cd is
// still returned, held or continued). re / l_over_d / edge (bevel or r/d
// table; an inclined hole on a correlation that refuses it). Thick beyond l/d
// 4 (Beveled and Rounded: the bore behind the edge; below Re 1e5 also a bore
// under l/d 1), McGreehan-Schotsch beyond l/d 10 (mcgreehan_schotsch::l_over_d_max) or
// below Re 1e4, Lichtarowicz below Re 10, above 1e5 (the end of its data;
// 2e4-1e5 is Eq. 7, in range) or outside l/d 2-10.
struct DischargeCdEnvelope {
    bool re = false, l_over_d = false, edge = false;
    bool in_range() const;
};
DischargeCdEnvelope discharge_cd_envelope(DischargeCdCorrelation id,
                                          const DischargeHoleGeometry& hole,
                                          const DischargeHoleState& flow);
// discharge_cd_envelope(...).in_range()
bool discharge_cd_in_range(DischargeCdCorrelation id,
                           const DischargeHoleGeometry& hole,
                           const DischargeHoleState& flow);

// Re below which the Cd VALUE is held (Re clamped up to it): its true dCd/dRe
// is 0 there. Cd_and_derivatives continues the slope below it for
// McGreehan-Schotsch and Idelchik (a Newton aid); a sensitivity built on the
// held value takes the zero. 0 for Constant.
double discharge_cd_re_floor(DischargeCdCorrelation id);

// The hole as an orifice in a straight pipe (Idelchik 4-13..4-16): permanent
// loss on the PIPE velocity head, and the factor R with C_pipe = Cd_wall R
// that gives it through ISO 5167-2's recovery relation (R -> 1 as beta -> 0).
// Geometry only; R = 1 outside 0 < beta < 1 and for Constant. The second form
// takes a pipe before the hole (beta, 0 for none) and behind it (momentum =
// F0/F2, or JetBehind's for several pipes; 0 for none) apart: the loss of
// Idelchik Eq. 4-18 and 4-20 through orifice_loss_ratio (#1556).
double discharge_pipe_zeta(DischargeCdCorrelation id, const DischargeHoleGeometry& hole,
                           double beta);
double discharge_pipe_cd_ratio(DischargeCdCorrelation id, const DischargeHoleGeometry& hole,
                               double beta);
PipeCdRatio discharge_pipe_cd_ratio_and_derivatives(  // R, d_dbeta, d_dmomentum
    DischargeCdCorrelation id, const DischargeHoleGeometry& hole, double beta,
    double momentum);
```

For the Idelchik members `zeta` is referenced to the hole velocity and carries
the full permanent loss, so `Cd = 1/sqrt(zeta)` exactly.

**A beveled or rounded inlet and a long hole (#1537).** Diagrams 4-18b and c are
thin walls. With `L` beyond the bevel or radius the rest is a straight bore, by
Eq. 4-20: `zeta = zeta' + 1 + 2 sqrt(zeta') tau(l)/tau(0) + lambda l/d`, `zeta'`
from the edge's table and `tau(l)` from 4-18a. Below Re 1e5 the low-Re form of
Eq. 4-21 comes in with the bore, by the weight `1 - tau(l)/tau(0)`: the thin
diagrams state no Re and are held. The loss beyond the discharge head,
`zeta - 1`, keeps its high-Re ratio to the sharp hole's. The composition is ours. Without a bore it is
4-18b, c; a vanishing edge gives 4-18a's Cd within 1 % at Re 1e6 and, from l/d 1
on, within 2.3 % down to Re 1e3. McGreehan-Schotsch agrees within 5.1 % at Re 1e6
and 7.1 % at 1e3 to 1e5 (r/d 0 to 0.2, l/d 0 to 4). A bore under l/d 1 below Re
1e5 is reported as extrapolated in Re.

**Inclined holes, opt-in.** By default a hole's angle enters only through
its length `L = t/sin(angle)`. `inclination_deg < 90` adds diagram 3-2's
inclined-inlet loss to `Idelchik1966Thick`'s inlet coefficient zeta' (Eq.
4-20 builds the wall hole as zeta' + 1 + tau + zeta_fr with zeta' from
diagrams 3-1..3-3; 4-18a's table has the normal sharp inlet's 0.5 in it), so
zeta' gains `discharge_inclination_dzeta`; tau keeps its normal-hole value
(our composition). It inherits zeta''s low-Re scaling (4-18a item 2), so
`dCd/dRe` stays analytic. Every other correlation, and `discharge_pipe_zeta`
on them, throws for an inclined hole; `discharge_cd_in_range` also needs
diagram 3-2's Re > 1e4 and `l/d >= orifice::idelchik::inclination_l_over_d_min`
(2, where 4-18a's zeta' has plateaued: the inlet jet has reattached). The
in-pipe loss takes the same inlet coefficient. Constants:
`orifice::idelchik::inclination_*`. See
`validation/cooling/extractions/idelchik_1966_wall_orifice.md` for the tables,
the cross-source agreement with McGreehan-Schotsch, and why the in-a-pipe
diagrams are a different conversion.

### Plenum-to-plenum holes: McGreehan and Schotsch (1988)

A different configuration from the ISO 5167 family above -- a cooling transfer
hole or jet-plate hole, not a metering orifice in a pipe run. ASME J.
Turbomachinery 110(2), 213-217, Eqs. (8)-(17). Each stage is exposed
separately so a check binds to one equation rather than the whole chain.

```cpp
namespace orifice::mcgreehan_schotsch {
double reynolds_baseline(double Re);                 // Eq. (8)
double nozzle_baseline(double Re);                   // Eq. (9)
double corner_factor(double r_over_d);               // Eq. (12), f
double length_factor(double L_over_d);               // Eq. (14), g
double cd_with_corner(double Re, double r_over_d);   // Eq. (11)
double cd_with_corner_and_length(double Re, double r_over_d,
                                 double L_over_d);   // Eqs. (13), (15), (16)
double cd(double Re, double r_over_d, double L_over_d, double U1_over_Vi,
          double eps = rv_smooth_eps);               // Eq. (17)
double cd_with_crossflow(double cd_base, double U1_over_Vi,
                         double eps = rv_smooth_eps);  // Eq. (17) alone

// Solver-facing form: (Cd, dCd/dRe, dCd/d(U1/Vi)). r/d and L/d are geometry
// and carry no partials. Two numerical treatments, both stated in the header:
// the crossflow input is regularised by rv_smooth_eps (Eq. (17) is unbounded
// in slope at U1/Vi = 0, which is the default), and below re_min the value
// stays floored while the derivative is continued from the floor.
std::tuple<double, double, double> cd_and_derivatives(double Re,
                                                      double r_over_d,
                                                      double L_over_d,
                                                      double U1_over_Vi);

// Adiabatic expansion factor, for the INCOMPRESSIBLE form only.
// regime='compressible' already solves the isentropic nozzle exactly via
// nozzle_flow; Eq. (5) reproduces that to 0.008%, so using both double-counts.
double critical_pressure_ratio(double gamma);
double expansion_orifice(double S, double gamma);                 // Eq. (4)
double expansion_nozzle(double S, double gamma);                  // Eq. (5)
double expansion_blend_weight(double cd, double eps = x_smooth_eps);  // Eq. (7)
double expansion_factor(double cd, double S, double gamma,
                        double eps = x_smooth_eps);               // Eq. (6)
}

// The full chain
double orifice::Cd_McGreehanSchotsch(double Re, double r_over_d,
                                     double L_over_d, double U1_over_Vi,
                                     double eps = mcgreehan_schotsch::rv_smooth_eps);
```

`U1_over_Vi` is the INLET (approach, supply-side) tangential velocity ratio,
0 for a plenum-fed plate. It is not a discharge-side crossflow ratio; see the
header and `validation/cooling/extractions/orifice_discharge_coefficient.md`.
`Cd` is not monotonic in it, and is held constant below `Re = 1e4`, its stated
validity floor -- both deliberate, both from the source.

### Film cooling: Baldauf et al. (2002)

All film-cooling, effusion, and flat-plate functions below live in
`cooling_correlations.h` under `namespace combaero::cooling`, alongside these
general cooling helpers:

```cpp
// Webb & Eckert (1972) thermal-hydraulic performance factor: (Nu/Nu0)/(f/f0)^(1/3)
double thermal_performance_factor(double Nu_ratio, double f_ratio);
// T_aw = T_hot - eta * (T_hot - T_coolant)
double adiabatic_wall_temperature(double T_hot, double T_coolant, double eta);
// Single-layer film/effusion-cooled wall heat flux q = U * (T_aw - T_coolant) [W/m^2]
double cooled_wall_heat_flux(double T_hot, double T_coolant,
                             double h_hot, double h_coolant, double eta,
                             double t_wall, double k_wall);
```

Laterally averaged adiabatic film-cooling effectiveness downstream of one row
of **cylindrical**, streamwise-inclined holes. Valid from the ejection point
rather than only far downstream, and it carries the **adjacent jet
interaction** -- the lateral hole-spacing effect driving jet lift-off -- as a
correlated parameter rather than an excluded case.

```cpp
// eta = (T_G - T_AW)/(T_G - T_C), the same convention as
// adiabatic_wall_temperature(), so the two compose directly.
double film_effectiveness_baldauf_2002(
    double x_over_D, double M, double P, double alpha_deg, double s_over_D,
    double Tu, CorrelationStatus *status = nullptr,
    double b_0_override = std::numeric_limits<double>::quiet_NaN());

// Solver-facing (f, J): (eta, d eta/dM, d eta/dP), analytic via dual numbers.
std::tuple<double, double, double>
film_effectiveness_baldauf_2002_and_derivatives(
    double x_over_D, double M, double P, double alpha_deg, double s_over_D,
    double Tu, CorrelationStatus *status = nullptr,
    double b_0_override = std::numeric_limits<double>::quiet_NaN());
```

`b_0_override` replaces Eq. (31)'s `b_0`; NaN (the default) uses Eq. (31) as
printed. It exists so the paper's Table 4 reading can be *tested* -- the
library offers no second formula because the paper contains none. **The
discrepancy is governed by `x/D`, not by `M`**: `b_0` reaches the model only
through `b_1 = b_0 / (1 + M^-3)` (Eq. 32), the descending-branch gradient, so
it is under 1% at every `M` for `x/D <= 20` and reaches -28% by `x/D = 400`
(worst over the envelope, -75%). At effusion row spacings no effusion dataset
can arbitrate it.

Stated envelope (`baldauf2002::`): `M` 0.2-2.5, `P` 1.2-1.8, `s/D` 2-5,
`alpha` 30-90 deg, `Tu` 0.0035-0.075. The paper's own RMS deviation is 5.5%.

**Reported, not enforced.** Outside the envelope both functions still answer,
finitely and with an unchanged value -- a network solve transits odd states
during Newton iteration, and refusing there would break convergence rather
than protect anyone. They now say so, following
`nusselt_dittus_boelter`'s contract: pass a `CorrelationStatus*` to take the
flag silently, or leave it null to get a warning per out-of-range input
through the global warning handler.

`alpha_deg` is the ejection angle to the **surface** and is converted
internally; the paper's trigonometry is in radians. That is not an
assumption -- seven of its Table 4 coefficients reproduce on radians and fail
on degrees by 10-30%.

**Eq. (31) is implemented as printed and contradicts the paper's own
Table 4** by 36% in `b_0` (impact governed by `x/D` as noted above). See
`validation/cooling/extractions/baldauf_2002_film_effectiveness.md`.

### Film cooling: Colban, Thole and Bogard (2011), shaped holes

Laterally averaged adiabatic effectiveness downstream of one row of
**shaped** (fan or laidback fan) holes, Eq. (19):

```cpp
// eta = 1 / (P/t + C1 M^C2 xi^C3),  xi = (4/pi)(x/D)(P/D)/(M AR)
double film_effectiveness_colban_2011(
    double x_over_D, double M, double area_ratio, double P_over_D,
    double t_over_P, double alpha_deg, double density_ratio,
    CorrelationStatus *status = nullptr);

// Solver-facing (f, J): (eta, d eta/dM), closed form.
std::tuple<double, double> film_effectiveness_colban_2011_and_derivatives(
    double x_over_D, double M, double area_ratio, double P_over_D,
    double t_over_P, double alpha_deg, double density_ratio,
    CorrelationStatus *status = nullptr);
```

`D` is the metering diameter, `M` the metering-section blowing ratio,
`area_ratio = A_exit/A_inlet`, `t_over_P` breakout width over pitch. At
`x/D = 0` it returns `t/P`, Eq. (12)'s mixing limit, built into the form.
Coefficients and limits live in `colban2011::` (Table 3, Table 4, and the
fitted spans of Table 1). `alpha_deg` and `density_ratio` are range-checked
only: the fit never varied them (30 deg, DR 1.7-2.0), which is why they are
absent from the equation, not because they do not matter. Same
reported-not-enforced contract as Baldauf. See
`validation/cooling/extractions/colban_2011_shaped_film.md`.

### Film cooling: Marek and Tacina (1975), 2-D slot

Effectiveness downstream of a continuous **slot** (a liner's cooling ring),
Juhasz-Marek mixing with the mixing coefficient from the free-stream
turbulence, NASA TN D-7958 Eqs. (4) and (5):

```cpp
// eta = 1 / (1 + C_m x/(M S)),  C_m = 0.25 Tu (x C_m_multiplier), Tu a fraction
double slot_film_effectiveness_marek_tacina_1975(
    double x_over_S, double M, double Tu, double C_m_multiplier = 1.0,
    CorrelationStatus *status = nullptr);

// Solver-facing (f, J): (eta, d eta/dM), closed form.
std::tuple<double, double> slot_film_effectiveness_marek_tacina_1975_and_derivatives(
    double x_over_S, double M, double Tu, double C_m_multiplier = 1.0,
    CorrelationStatus *status = nullptr);
```

`S` is the slot height, `M = rho_s U_s/(rho_H U_H)`, `Tu` the axial
free-stream turbulence as a FRACTION (0.14 = 14%; the report writes Eq. 5
as 0.25 Tu/100 with Tu in percent, the same line; above 1 throws, #773).
`C_m_multiplier` is the user's
rig-matching factor (Eq. 5's band is 0.4-1.6 of the line); the harness never
scores it. Eq. (4) has no cp ratio, unlike Juhasz-Marek (1971). The run's
span (Tu 0.07-0.35, M 0.41-1.87, x/S up to 33.8) and the authors' +-0.04 eta
measurement band live in `marek_tacina1975::`. See
`validation/cooling/extractions/marek_tacina_1975_d7958.md`.

### Effusion plate internal heat transfer

Andrews 86-GT-225. A coolant hole cools its wall in two places and the
paper's point is that the approach dominates at the Reynolds numbers
effusion runs at.

```cpp
// Mills' entry-length factor, Eqs. (13) and (14). Two curve fits meeting
// at L/D = 2; decays to 1 as the hole lengthens.
double mills_entry_length_factor(double L_over_D);

// Sparrow's hole approach, Eq. (18): 0.881 Re^0.476 Pr^(1/3) X/(pi L)
double effusion_approach_nusselt(double Re, double Pr, double X_over_L);

// Mills' short-hole throat, Eq. (12): 0.023 Re^0.8 Pr^(1/3) R_Nu
double effusion_throat_nusselt(double Re, double Pr, double L_over_D);

// Eq. (19): the two summed.
double effusion_internal_nusselt(double Re, double Pr, double X_over_L,
                                 double L_over_D);
```

`Re` is on the **hole diameter**, and every `Nu` is referenced to the
**hole internal area** `pi D L` -- which is what makes the two summable.
For the coefficient per unit **plate** area that an effusion element needs:

```
h_plate = Nu * k / D * A_h / A,   A_h = pi D L,  A = X^2 - pi D^2 / 4
```

That factor is 3.46 for Andrews' plate C, so it is not optional. The
conversion is left to the caller because it needs only geometry.

Scored against Andrews' own Fig. 8 at **-9.9% bias, 11.6% RMSE** (-13.5% /
14.7% while air's viscosity was 11.8% low, #485), labelled
**accuracy**: the correlations are the 1986 paper and the data the 1988
one, and same lab plus different study is cross-source. See
`validation/cooling/extractions/andrews_effusion_internal_h.md`.

### Turbulent flat plate (`cooling_correlations.h`)

The unblown reference of the Stanford full-coverage data: NASA CR-2648's
`St_o Pr^0.4 = 0.0295 Re_x^-0.2` (constants in `cooling::crawford1976`).

```cpp
// Local: (Nu_x, dNu_x/dRe_x), Nu_x = 0.0295 Re_x^0.8 Pr^0.6.
std::tuple<double, double> flat_plate_turbulent_nusselt_and_derivative(
    double Re_x, double Pr, CorrelationStatus* status = nullptr);

// Averaged over x in [x0, x0 + L], on L:
//   Nu_L = (0.0295/0.8) Pr^0.6 Re_L^0.8 [(1 + s)^0.8 - s^0.8],  s = x0/L
struct FlatPlatePanelNusselt { double Nu, dNu_dRe_L, Re_x_start, Re_x_end; bool extrapolated; };
FlatPlatePanelNusselt flat_plate_turbulent_panel_nusselt(double Re_L, double Pr,
                                                         double x_start_over_L);
std::tuple<double, double> flat_plate_turbulent_panel_nusselt_and_derivative(
    double Re_L, double Pr, double x_start_over_L, CorrelationStatus* status = nullptr);
```

Outside the data's Re_x 1.5e5-5e6 the status (or `extrapolated`) says so and
the value is still returned; no warning is printed. `EffusionPlateElement`'s
`gas_baseline="flat_plate"` is the network use.

### Multi-row film superposition

```cpp
// Sellers, Gao Eq. (1):  eta = 1 - prod_i (1 - eta_i)
double film_superposition_sellers(const std::vector<double>& eta_rows);

// Gao Eq. (7): Sellers with a per-row mainstream temperature correction.
// alpha_between_rows has n-1 entries; all ones reproduces Sellers exactly.
double film_superposition_corrected(const std::vector<double>& eta_rows,
                                    const std::vector<double>& alpha_between_rows);

// (eta, d eta / d eta_i) for each of the two above. Built from explicit
// partial products rather than dividing the total, so a fully effective row
// (eta_j = 1) gives 0, not NaN.
std::pair<double, std::vector<double>> film_superposition_sellers_and_gradient(
    const std::vector<double>& eta_rows);
std::pair<double, std::vector<double>> film_superposition_corrected_and_gradient(
    const std::vector<double>& eta_rows,
    const std::vector<double>& alpha_between_rows);

// Panel-averaged effusion film (#471): Baldauf per row, Sellers-superposed,
// averaged over the rows -- (1/N) sum_n Sellers{eta(j pitch_x/D), j=1..n}.
// The alternative closure Andrews 88-GT-290 refuses offered alone; select it
// explicitly. extrapolated flags Baldauf's envelope.
struct EffusionPanelFilm { double eta; bool extrapolated; };
EffusionPanelFilm effusion_panel_film_effectiveness(int n_rows, double pitch_x_over_D,
                                                    double s_over_D, double M,
                                                    double density_ratio,
                                                    double alpha_deg, double Tu);

// Film a DOWNSTREAM wall sees (#386): n_rows rows Sellers-superposed, averaged
// over [x_start, x_end] measured from the last row (in D); x_start == x_end is
// the point value. Fixed composite Gauss-Legendre in ln(1 + x/D); exact
// derivatives. Read by ThermalWall(film=...).
struct FilmSpanAverage { double eta, deta_dM, deta_dP; bool extrapolated; };
FilmSpanAverage film_span_average_baldauf_2002(int n_rows, double row_pitch_over_D,
                                               double x_start_over_D, double x_end_over_D,
                                               double M, double density_ratio,
                                               double alpha_deg, double s_over_D, double Tu);
FilmSpanAverage film_span_average_colban_2011(int n_rows, double row_pitch_over_D,
                                              double x_start_over_D, double x_end_over_D,
                                              double M, double area_ratio, double P_over_D,
                                              double t_over_P, double alpha_deg,
                                              double density_ratio);  // deta_dP = 0
// One 2-D slot, Marek & Tacina (1975); x from the slot lip in slot heights.
FilmSpanAverage slot_film_span_average_marek_tacina_1975(double x_start_over_S,
                                                         double x_end_over_S, double M,
                                                         double Tu,
                                                         double C_m_multiplier = 1.0);  // deta_dP = 0

// Rows in GROUPS (an effusion liner's panels, #695), upstream first, each at
// its own M, density ratio and coolant temperature, layered row by row:
// T_aw,bar = T_ref (1 - eta) + sum_g weight[g] T_c,g, sum_g weight[g] = eta
// (Sellers when the T_c,g are equal). d_weight_dM[g][h] = d weight[g]/d M_h.
struct FilmSpanAverageGroups {
  double eta;
  std::vector<double> weight, deta_dM, deta_dP;
  std::vector<std::vector<double>> d_weight_dM, d_weight_dP;
  bool extrapolated;
};
FilmSpanAverageGroups film_span_average_baldauf_2002_groups(
    const std::vector<int>& n_rows, double row_pitch_over_D, double x_start_over_D,
    double x_end_over_D, const std::vector<double>& M,
    const std::vector<double>& density_ratio, double alpha_deg, double s_over_D,
    double Tu);

// Gao Eq. (5): the published FORM of alpha. a and b are REQUIRED -- the
// published values 12 and 0.9465 (gao_a_case1/b_case1) do not transfer:
// alpha >= b for every r, so they cannot reach the 0.69-0.85 a tighter
// plate needs.
double mainstream_temperature_correction(double mass_flow_ratio, double a, double b);

double equivalent_slot_width(double hole_area, double pitch);           // Eq. (9)
double equivalent_blowing_ratio(double M_baseline, double area_baseline,
                                double area_equivalent);                // Eq. (10)
```

**Sellers overestimates, and worsens with row count** -- Gao's measurement,
and the reason effusion cannot simply reuse a few-row film model. `alpha` is
the correction: an energy balance on mainstream entrained at each injection
(Gao Eqs. 3-4), bounded in [0,1], equal to 1 for uncorrected Sellers. See
`validation/cooling/extractions/film_superposition.md`.

---

## Acoustics (acoustics.h)

```cpp
inline constexpr double kEndCorrectionFlangedBothFaces = 0.85;  // [-], per d
enum class BoundaryCondition { Open, Closed };
struct AcousticMode {
    int n_axial, n_azimuthal;
    double frequency;  // [Hz]
    std::string label() const;  // e.g., "1L", "1T", "1L1T"
};

std::vector<AcousticMode> tube_axial_modes(const Tube& tube, double c,
                                           BoundaryCondition upstream,
                                           BoundaryCondition downstream,
                                           int n_max = 5);
std::vector<AcousticMode> annulus_axial_modes(const Annulus& annulus, double c,
                                              BoundaryCondition upstream,
                                              BoundaryCondition downstream,
                                              int n_max = 5);
std::vector<AcousticMode> annulus_azimuthal_modes(const Annulus& annulus, double c,
                                                  int m_max = 4);
std::vector<AcousticMode> annulus_modes(const Annulus& annulus, double c,
                                        BoundaryCondition upstream,
                                        BoundaryCondition downstream,
                                        int n_max = 5, int m_max = 4);

std::vector<AcousticMode> modes_in_range(const std::vector<AcousticMode>& modes,
                                         double f_min, double f_max);
const AcousticMode* closest_mode(const std::vector<AcousticMode>& modes, double f_target);
double min_mode_separation(const std::vector<AcousticMode>& modes);

// Mean-flow convective shift for axial modes (valid for M < 0.3)
double axial_mode_upstream(double f0, double M);
double axial_mode_downstream(double f0, double M);
std::pair<double, double> axial_mode_split(double f0, double M);

struct AcousticProperties {
    double wavelength, frequency, impedance, particle_velocity, spl;
};
AcousticProperties acoustic_properties(double f, double rho, double c,
                                       double p_rms = 20e-6, double p_ref = 20e-6);

double wavelength(double f, double c);
double frequency_from_wavelength(double lambda, double c);
double acoustic_impedance(double rho, double c);
double sound_pressure_level(double p_rms, double p_ref = 20e-6);
double particle_velocity(double p, double rho, double c);

double helmholtz_frequency(double V, double A_neck, double L_neck, double c,
                           double end_correction = kEndCorrectionFlangedBothFaces);
double strouhal(double f, double L, double u);
double frequency_from_strouhal(double St, double L, double u);
double quarter_wave_frequency(double L, double c);
double half_wave_frequency(double L, double c);
bool is_whistling_risk(double freq, double u_bias, double d_orifice);

// Viscothermal boundary layers & quality factor screening estimates
double stokes_layer(double nu, double f);
double thermal_layer(double alpha, double f);
double effective_viscothermal_layer(double delta_nu, double delta_kappa, double gamma);
double helmholtz_Q(double V, double A_neck, double L_neck,
                   double nu, double alpha, double gamma, double f);
double tube_Q(double L, double D, double nu, double alpha, double gamma, double f);
double damping_ratio(double Q);
double bandwidth(double f0, double Q);

// Transfer Matrix Method (TMM) and perforated acoustic liners
struct TransferMatrix {
    std::complex<double> T11, T12, T21, T22;
    TransferMatrix operator*(const TransferMatrix& other) const;
};
struct AcousticMedium { double rho, c; };
struct LinerOrificeGeometry { double d_orifice, l_orifice, porosity, Cd; };
struct LinerFlowState { double u_bias, u_grazing, boundary_layer; };  // the last needed with u_grazing
struct LinerCavity { double depth; };

double absorption_from_impedance_norm(const std::complex<double>& z_norm);
std::complex<double> liner_sdof_impedance_norm(double freq, const LinerOrificeGeometry& orifice,
                                               const LinerCavity& cavity,
                                               const LinerFlowState& flow,
                                               const AcousticMedium& medium);
double liner_sdof_absorption(double freq, const LinerOrificeGeometry& orifice,
                             const LinerCavity& cavity, const LinerFlowState& flow,
                             const AcousticMedium& medium);
std::vector<double> sweep_liner_sdof_absorption(const std::vector<double>& freqs,
                                                const LinerOrificeGeometry& orifice,
                                                const LinerCavity& cavity,
                                                const LinerFlowState& flow,
                                                const AcousticMedium& medium);
std::complex<double> liner_2dof_serial_impedance_norm(double freq,
                                                      const LinerOrificeGeometry& face_orifice,
                                                      const LinerOrificeGeometry& septum_orifice,
                                                      double depth_1, double depth_2,
                                                      const LinerFlowState& face_flow,
                                                      const LinerFlowState& septum_flow,
                                                      const AcousticMedium& medium);
double liner_2dof_serial_absorption(double freq, const LinerOrificeGeometry& face_orifice,
                                    const LinerOrificeGeometry& septum_orifice,
                                    double depth_1, double depth_2,
                                    const LinerFlowState& face_flow,
                                    const LinerFlowState& septum_flow,
                                    const AcousticMedium& medium);
std::vector<double> sweep_liner_2dof_serial_absorption(const std::vector<double>& freqs,
                                                       const LinerOrificeGeometry& face_orifice,
                                                       const LinerOrificeGeometry& septum_orifice,
                                                       double depth_1, double depth_2,
                                                       const LinerFlowState& face_flow,
                                                       const LinerFlowState& septum_flow,
                                                       const AcousticMedium& medium);
struct GrazingResistance { double R, delta_over_d; bool delta_over_d_extrapolated, mach_extrapolated, l_over_d_extrapolated; };
// M / (1.87 + 0.17 delta/d) per hole, NASA CR-3177 Eq. 54 (#1702)
GrazingResistance grazing_resistance_hersh1979(double M_grazing, double boundary_layer,
                                               double d_orifice, double l_orifice);
// C++ callers: with nine arguments, or LinerFlowState{u_bias, u_grazing}, it compiles as
// before and throws at run time where u_grazing is not 0.
std::complex<double> orifice_impedance_with_flow(double freq, double u_bias, double u_grazing,
                                                 double d_orifice, double l_orifice,
                                                 double porosity, double Cd, double rho, double c,
                                                 double boundary_layer = NaN);  // [m], needed with u_grazing
TransferMatrix quarter_wave_resonator_tmm(double freq, double L_tube, double A_duct, double A_tube,
                                          double d_orifice, double l_orifice, double porosity,
                                          double Cd, double u_bias, double u_grazing,
                                          double rho, double c, double boundary_layer = NaN);
```

### Can-annular and annular-duct modes (acoustics.h, can_annular_solvers.h)

```cpp
struct CanAnnularGeometry { int n_cans; double length_can, area_can, radius_plenum, area_plenum; };
struct BlochMode { int m_azimuthal; double frequency; int n_cans; std::string symmetry_type() const; };
CanAnnularGeometry to_acoustic_geometry(const CanAnnularFlowGeometry& flow_geom, int n_cans,
                                        double L_can, double D_can);

// Bloch-Floquet: per m = 0..N/2, roots of the junction volume-flow balance
// (can + two plenum sectors). Default method: magnitude minimization + Muller.
std::vector<BlochMode> can_annular_eigenmodes(const CanAnnularGeometry& geom, double c_can,
    double c_plenum, double rho_can, double rho_plenum, double f_max = 2000.0,
    BoundaryCondition bc_can_top = BoundaryCondition::Closed);
enum class CanAnnularSolverMethod { MagnitudeMinimization, ArgumentPrinciple };
std::vector<BlochMode> can_annular_eigenmodes_with_method(
    const CanAnnularGeometry& geom, double c_can, double c_plenum,
    double rho_can, double rho_plenum, double f_max, BoundaryCondition bc_can_top,
    CanAnnularSolverMethod method = CanAnnularSolverMethod::MagnitudeMinimization);  // C++ only
std::vector<BlochMode> solve_magnitude_minimization(
    const CanAnnularGeometry& geom, double c_can, double c_plenum,
    double rho_can, double rho_plenum, double f_max, BoundaryCondition bc_can_top);  // C++ only
std::vector<BlochMode> solve_argument_principle(
    const CanAnnularGeometry& geom, double c_can, double c_plenum,
    double rho_can, double rho_plenum, double f_max, BoundaryCondition bc_can_top);  // C++ only

// Uniform thin annular duct, rigid at x = 0, bc_ends at x = L (Open = closed-open).
// Rigid ends include the axially uniform n_axial = 0 mode for m >= 1. f_max exclusive.
struct AnnularMode { int m_azimuthal, n_axial; double frequency; std::string mode_type() const; };
std::vector<AnnularMode> annular_duct_eigenmodes(const Annulus& geom, double c, double rho,
    double f_max, BoundaryCondition bc_ends = BoundaryCondition::Closed);
std::vector<AnnularMode> annular_duct_modes_analytical(const Annulus& geom, double c,
    double f_max, BoundaryCondition bc_ends = BoundaryCondition::Closed);
using AnnularDuctGeometry [[deprecated]] = Annulus;  // since v0.2.0, no removal version set
```

---

## Humid Air (humidair.h)

```cpp
extern const std::unordered_map<std::string, double> dry_air_composition;
std::vector<double> dry_air();

double saturation_vapor_pressure(double T);
double vapor_pressure(double T, double RH);
double humidity_ratio(double T, double P, double RH);
double water_vapor_mole_fraction(double T, double P, double RH);
std::vector<double> humid_air_composition(double T, double P, double RH);
double dewpoint(double T, double P, double RH);  // RH in (0, 1]; RH = 1 -> T; RH > 1, RH <= 0 or non-finite throw invalid_argument
double relative_humidity_from_dewpoint(double T, double Tdp, double P);
double wet_bulb_temperature(double T, double P, double RH);
double humid_air_enthalpy(double T, double P, double RH);        // ASHRAE psychrometric [J/kg dry air]
double humid_air_enthalpy_nasa9(double T, double P, double RH);  // NASA-9 datum [J/kg dry air]
double humid_air_density(double T, double P, double RH);

struct HumidAir {
    State state;      // public member
    double rh = 0.0;  // RH used at the last set_*; not updated if state.T/P change
    HumidAir& set_TP_RH(double T, double P, double RH);
    HumidAir& set_TP_dewpoint(double T, double P, double Tdp);
    HumidAir& set_TP_omega(double T, double P, double w);
    double RH() const;
    double dewpoint() const;
    double wet_bulb() const;
    double humidity_ratio() const;
    double h_mass() const;   // ASHRAE psychrometric, J/kg dry air
    std::tuple<double, double, double> TP_RH() const;
    std::tuple<double, double, double> TP_dewpoint() const;
};
```

Saturation pressure is Huang (2018), over ice at T <= 273.15 K (RH below
0 C is relative to ice), accepted on 163.15-383.15 K. Mixing is ideal-gas
with no enhancement factor: humidity ratio is ~0.5% low against ASHRAE
RP-1485 at 1 atm, ~2% at 5 bar and ~13% at 30 bar on cold saturated air;
density and `humid_air_enthalpy` are ideal-gas as well.
`humid_air_enthalpy_nasa9` is on the NASA-9 datum (elements at 298.15 K),
not the psychrometric one.

---

## Network Solver Interface (solver_interface.h)

Fast-path native interface for network solvers with combined residual and Jacobian evaluations.
All symbols in `solver_interface.h`, `mpce_junction.h`, `ideal_junction.h`, `ejector.h`,
and `vatistas.h` live in `namespace combaero::solver` (unless noted otherwise).

### Result Types
```cpp
enum class CorrelationValidity : std::uint8_t { VALID, EXTRAPOLATED, INVALID };

template <typename T> struct CorrelationResult {
    T result;
    CorrelationValidity status;
    std::string message;
};

struct Stream {
    double m_dot;
    double Tt;  // total temperature [K] (T before #782)
    double Pt;  // total pressure [Pa] (P_total before #782)
    std::vector<double> Y;
};

struct StreamJacobian {
    double d_mdot;
    double d_Tt;
    double d_Pt;
    std::vector<double> d_Y;
};

struct OrificeResult {
    double m_dot_calc;
    double d_mdot_dP_total_up;
    double d_mdot_dP_static_down;
    double d_mdot_dP_static_up;
    double d_mdot_dP_rho_ref;
    double d_mdot_dTt_up;
    std::vector<double> d_mdot_dY_up;
    double d_mdot_dbeta;
};

struct ChannelResult {
    double dP_calc;
    double d_dP_d_mdot;
    double d_dP_dP_static_up;
    double d_dP_dTt_up;
    std::vector<double> d_dP_dY_up;
};

// The mixed TOTAL state (#782 names; T_mix/P_total_mix before 0.8): Tt_mix
// from the h(Tt) balance, Pt_mix the mass-averaged total pressure. The
// combustor wrappers return the same struct.
struct MixerResult {
    double Tt_mix;
    double Pt_mix;
    std::vector<double> Y_mix;
    double dTt_mix_d_delta_h;
    double dTt_mix_dQ;  // = dTt_mix_d_delta_h * phi (mixer_heat_per_unit_flow)
    std::vector<StreamJacobian> dTt_mix_d_stream;
    std::vector<StreamJacobian> dPt_mix_d_stream;
    std::vector<std::vector<StreamJacobian>> dY_mix_d_stream;
};
```

### Incompressible Flow Components
```cpp
// Scalar primitives:
// (mdot, d_mdot_d_dP, d_mdot_d_rho)
std::tuple<double, double, double> orifice_mdot_and_jacobian(
    double dP, double rho, double Cd, double area, double beta);
// (dP, d_dP_d_v)
std::tuple<double, double> pressure_loss_and_jacobian(double v, double rho, double K);
// (P_in - P_out, d_res_dP_out)
std::tuple<double, double> lossless_pressure_and_jacobian(double P_in, double P_out);

// With a velocity of approach (0 < beta < 1, approach_from_static) the drive
// is P_static_up - P_static_down: E = 1/sqrt(1 - beta^4) already carries the
// approach head. Without one it is P_total_up - P_static_down. Both kernels
// follow the rule. Every orifice result carries d_mdot_dbeta, at fixed
// pressures (#1530).
inline bool approach_from_static(double beta);

// Orifice flow with discharge coefficient. Density at P_static_up, or at
// P_rho_ref when > 0 (its derivative is then d_mdot_dP_rho_ref). Composition
// columns analytic through rho = P MW / (R_u T) (#964).
OrificeResult orifice_residuals_and_jacobian(
    double m_dot, double P_total_up, double P_static_up, double Tt_up,
    const std::vector<double>& Y_up, double P_static_down, double Cd,
    double area, double beta, double P_rho_ref = -1.0);

// d(rho)/dY_k [kg/m^3] at fixed (T, P), analytic (ideal gas chained to the
// mass fractions; X the state's mole fractions), at the same T >= 10 K and
// P >= 1 Pa leaky floors as density_and_jacobians (#1619).
std::vector<double> density_mass_gradient(double T, double P, const std::vector<double>& X);

// d(mu)/dY_k [Pa*s] at fixed (T, P), analytic (Wilke's rule chained to the
// mass fractions; X the state's mole fractions): the composition column of a
// Reynolds-dependent orifice Cd, Re ~ 1 / mu (#964).
std::vector<double> viscosity_mass_gradient(double T, double P, const std::vector<double>& X);

// (d(mu)/dY_k [Pa*s], d(k)/dY_k [W/(m*K)]) at fixed (T, P), analytic
// (transport_and_dX chained to the mass fractions), at the same T >= 10 K
// leaky floor as viscosity_and_jacobians (#1619).
std::pair<std::vector<double>, std::vector<double>>
transport_mass_gradients(double T, double P, const std::vector<double>& X);

// dh/dT and dh/dY of a heat transfer coefficient at fixed flow and P, from its
// slopes by mu, k and Pr
double htc_dT_from_properties(double T, double P, const std::vector<double>& X,
                              double dh_dmu, double dh_dk, double dh_dPr);
std::vector<double> htc_dY_from_properties(double T, double P, const std::vector<double>& X,
                                           double dh_dmu, double dh_dk, double dh_dPr);

// Channel flow with Darcy friction; exit_head_lost adds the exit dynamic
// head m|m| / (2 rho A^2), dissipated at a stagnant sink (#588). D sets the
// flow area, Dh the friction of a duct that is not round (0: D's, #1671)
ChannelResult channel_residuals_and_jacobian(
    double m_dot, double P_total_up, double P_static_up, double Tt_up,
    const std::vector<double>& Y_up, double P_static_down, double L, double D,
    double roughness, const std::string& friction_model,
    double f_multiplier = 1.0, bool exit_head_lost = false, double Dh = 0.0);
```

### Momentum Chamber Closure
```cpp
// Pt = Pt_cl(P, Tt, |m_dot| / A), the isentropic stagnation pressure of the
// static state solved from h(Tt) = h(T) + v^2 / 2 (#357, #576); the low-Mach
// Pt = P + G^2 / (2 rho) when incompressible (#588). Residual Pt - Pt_cl with
// analytic partials in P, Pt, m_dot, Tt and Y, plus the static state
// (T_static, M, rho_static, q_dyn) and its partials.
//
// One root per Pt (#788): below the sonic static pressure P* of the flux the
// compressible closure is continued by its mirror image about its minimum,
// 2 Pt* - Pt_cl(P), monotone in P and C1 through P*. `bounded` is true there
// (Pt < Pt* at the root: the area cannot carry the flux at that Pt), with
// P_sonic = P*, Pt_sonic = Pt* [Pa] (zero otherwise); the static-state
// fields stay the closure's at P.
struct MomentumChamberResult {
    double residual, d_res_dP, d_res_dP_total, d_res_dmdot, d_res_dT;
    std::vector<double> d_res_dY;
    double T_static, M, dT_static_dP, dT_static_dT, dT_static_dmdot;
    std::vector<double> dT_static_dY;
    double q_dyn, rho_static, drho_dP, drho_dT, drho_dmdot;
    std::vector<double> drho_dY;
    bool bounded;
    double P_sonic, Pt_sonic;
};
MomentumChamberResult momentum_chamber_residual_and_jacobian(
    double P, double Pt, double m_dot, double Tt,
    const std::vector<double>& Y, double area, bool incompressible = false);
```

### Compressible Flow Components
```cpp
// Compressible orifice flow using isentropic nozzle model. Below
// kJetDriveFloor (1e-3 Pa, flow_drive_floor.h) of drive the flow is the floor's
// times an odd cubic in drive / floor with the jet exponent 1/2 (#1256),
// continuous at the floor with a slope step there (4e-7 at 1 bar, 6.1e-5 at
// 100 bar): finite slope at zero drive, no round-off staircase below the
// floor, exact partials.
// orifice_compressible_residuals_and_jacobian and Jobson's model (below) carry
// the same floor; ISO 5167 and the incompressible orifice regularise at 1 Pa
// already (orifice_mdot_and_jacobian).
std::tuple<double, double, double, double> orifice_compressible_mdot_and_jacobian(
    double Tt, double Pt, double P_back, const std::vector<double>& X,
    double Cd, double area, double beta);

// Full compressible orifice evaluation for network solver. Tt_up is the
// upstream stagnation temperature. The nozzle expands from the state
// approach_from_static picks: (Tt_up, P_total_up) without E; with E the
// upstream static state, P_static_up at the isentrope's temperature through
// (Tt_up, P_total_up). Composition columns analytic (#964): the nozzle's
// isentrope at fixed (T0, P0, Pb) -- choked, at fixed P* by the envelope
// theorem -- plus the approach static temperature's on its isentrope.
OrificeResult orifice_compressible_residuals_and_jacobian(
    double m_dot, double P_total_up, double P_static_up, double Tt_up,
    const std::vector<double>& Y_up, double P_static_down, double Cd,
    double area, double beta);

// Opt-in compressible orifice models (#854). OrificeResult's columns plus
// d_mdot_dCd (Jobson is not linear in Cd), Ci, contraction (Jobson's C),
// expansibility (mdot / Cd E A sqrt(2 rho1 dp)), choked and in_range (a flag).
// Analytic (Pt, P1, Tt, Pb, Cd) columns by DualN, and composition through
// n = gamma(Tt_up) and R as two more DualN directions (#964). Jet polytropic,
// n = gamma(Tt_up).
struct OrificeModelResult : OrificeResult { /* d_mdot_dCd, Ci, contraction,
    expansibility, choked, in_range */ };
// Jobson (1955) with the approach-velocity extension, sub- and supercritical
// (Eq. 15 with the same V1 term), C1 through r_c. include/orifice_jobson.h
// holds the one templated body the library functions above share.
OrificeModelResult orifice_jobson_residuals_and_jacobian(
    double m_dot, double P_total_up, double P_static_up, double Tt_up,
    const std::vector<double>& Y_up, double P_static_down, double Cd, double area,
    double beta, double Cv = 1.0);
// ISO 5167-2:2003 Eq. (1) with Eq. (5); in_range false below p2/p1 = 0.75,
// where Eq. (5) is extrapolated (it has no choke).
OrificeModelResult orifice_iso5167_residuals_and_jacobian(
    double m_dot, double P_total_up, double P_static_up, double Tt_up,
    const std::vector<double>& Y_up, double P_static_down, double Cd, double area,
    double beta);

// The sonic static pressure P* = G sqrt(R T* / gamma*) of a chamber at
// stagnation Tt and mass flux G (#637), T* from h(Tt) - h(T*) = a*^2 / 2: the
// floor of a junction port's chamber discharging into a pressure boundary.
struct SonicStatic { double P, T, dP_dTt, dP_dG; std::vector<double> dP_dY; };
SonicStatic sonic_static_pressure(double Tt, double G, const std::vector<double>& Y);

// The static pressure of an orifice's (or incompressible channel's) approach
// pipe (#651): the flow at mass flux G from stagnation (Pt, Tt), with its
// derivatives. Compressible: duct_static_state. Incompressible: the
// momentum chamber's low-Mach closure Pt = P + G^2 R Tt / (2 P), root
// [Pt + sqrt(Pt^2 - 2 G^2 R Tt)] / 2; past its maximum flux P = Pt / 2, choked.
// dP_dY analytic (#964), subsonic and past the sonic limit.
struct ApproachStatic { double P, dP_dPt, dP_dTt, dP_dG; std::vector<double> dP_dY; bool choked; };
ApproachStatic approach_static_pressure(double Pt, double Tt, double G,
                                        const std::vector<double>& Y,
                                        bool incompressible);

// Exit stagnation pressure Pt_exit of a stream at (Tt, G, Y) discharging into
// static pressure P_static (#1128). Subsonic: chamber_static_state at P_static.
// Choked (P_static < P*): sonic Pt*(Tt, G, X), C1 across M = 1 by the envelope
// theorem. Incompressible: Pt = P_static + G^2 R Tt / (2 P_static). All
// derivatives analytic.
struct DischargeTotal { double Pt, dPt_dP, dPt_dTt, dPt_dG; std::vector<double> dPt_dY; bool choked; };
DischargeTotal discharge_total_pressure(double P_static, double Tt, double G,
                                        const std::vector<double>& Y,
                                        bool incompressible = false);

// An orifice whose jet a pipe carries away (#645, #1556): the tap pressure the
// kernels expand to, from the recovered (stagnation) drop between the nodes,
//   Pt_up - Pt_down = [k + (1 - r)] dp + (1 - r) (Pt_up - P_static_up),
//   p_tap = P_static_up - dp,
// k of orifice_loss_ratio for (carried = r, momentum, energy), with its
// derivatives (d_dP_total_up/down are d/dPt_up and d/dPt_down; d_dC, d_dbeta,
// d_dcarried, d_dmomentum, d_denergy). (1, beta^2, beta^4) is ISO's plate
// between two pipes of one size; without an approach pipe beta is 0 and
// P_static_up the source's Pt. Compressible, floored at
// ORIFICE_TAP_PRESSURE_FLOOR * P_static_up (0.1, below any critical ratio);
// in_range is p_tap / P_static_up >= ORIFICE_RECOVERY_MIN_PRESSURE_RATIO (0.75).
inline constexpr double ORIFICE_TAP_PRESSURE_FLOOR = 0.1;
inline constexpr double ORIFICE_RECOVERY_MIN_PRESSURE_RATIO = 0.75;
struct OrificeTapPressure {
    double p_tap, loss_ratio;
    double d_dP_static_up, d_dP_total_up, d_dP_total_down;
    double d_dC, d_dbeta, d_dcarried, d_dmomentum, d_denergy;
    bool floored, in_range;
};
OrificeTapPressure orifice_tap_pressure_and_jacobian(double P_static_up,
                                                     double Pt_up,
                                                     double Pt_down,
                                                     double beta, double C,
                                                     bool compressible,
                                                     double carried,
                                                     double momentum,
                                                     double energy);

// Scalar (f, J) heat-transfer, friction, property, stagnation, and combustion kernels
CorrelationResult<std::tuple<double, double>> nusselt_and_jacobian_dittus_boelter(double Re, double Pr, bool heating = true);
CorrelationResult<std::tuple<double, double>> nusselt_and_jacobian_gnielinski(double Re, double Pr, double f);
CorrelationResult<std::tuple<double, double>> nusselt_and_jacobian_sieder_tate(double Re, double Pr, double mu_ratio);
CorrelationResult<std::tuple<double, double>> nusselt_and_jacobian_petukhov(double Re, double Pr, double f);

CorrelationResult<std::tuple<double, double>> friction_and_jacobian_haaland(double Re, double e_D);
CorrelationResult<std::tuple<double, double>> friction_and_jacobian_serghides(double Re, double e_D);
CorrelationResult<std::tuple<double, double>> friction_and_jacobian_colebrook(double Re, double e_D);
CorrelationResult<std::tuple<double, double>> friction_and_jacobian_petukhov(double Re);
CorrelationResult<std::tuple<double, double>> friction_and_jacobian(const std::string& tag, double Re, double e_D);

std::tuple<double, double, double> density_and_jacobians(double T, double P, const std::vector<double>& X);
std::tuple<double, double> enthalpy_and_jacobian(double T, const std::vector<double>& X);
std::tuple<double, double, double> viscosity_and_jacobians(double T, double P, const std::vector<double>& X);

std::tuple<double, double> mach_number_and_jacobian_v(double v, double T, const std::vector<double>& X);
std::tuple<double, double> T_adiabatic_wall_and_jacobian_v(double T_static, double v, double T, double P,
                                                           const std::vector<double>& X, bool turbulent = true);
std::tuple<double, double> Tt_from_static_and_jacobian_M(double T, double M, const std::vector<double>& X);
std::tuple<double, double> Pt_from_static_and_jacobian_M(double P, double T, double M,
                                                         const std::vector<double>& X,
                                                         double tol = 1e-8, std::size_t max_iter = 50);

// (T_ad, dT_ad/dT_in, X_products) and (T_ad, dT_ad/dT_in, dT_ad/dP, X_products)
std::tuple<double, double, std::vector<double>> adiabatic_T_complete_and_jacobian_T(
    double T_in, double P, const std::vector<double>& X_in);
std::tuple<double, double, double, std::vector<double>> adiabatic_T_equilibrium_and_jacobians(
    double T_in, double P, const std::vector<double>& X_in);

// The compressible channel's network residual is m - m_calc with m_calc from
// fanno_channel_flow (fanno_mach.h): mass flow a duct passes from its feeding
// node's stagnation state against the other node's pressure, saturating at
// the choked flux, with derivatives. See "Fanno flow integrated in Mach number".
```

### Tee Junction Components (tee_junction.h + solver_interface.h)

Constants, K-coefficients, and blend helpers in `tee_junction.h` are in
`namespace combaero`; the solver structs and residual/Jacobian functions in
`solver_interface.h` are in `namespace combaero::solver`.

```cpp
// Constants (tee_junction.h, namespace combaero)
constexpr double TEE_Q_LO     = 0.0;        // lower bound of validated flow ratio
constexpr double TEE_Q_HI     = 1.0;        // upper bound of validated flow ratio
constexpr double TEE_PSI_MIN  = 0.05;       // minimum area ratio psi = F_C / F_B (A_com / A_branch)
constexpr double TEE_THETA_MAX = M_PI / 2;  // maximum branch angle

// Validity check (non-throwing)
struct TeeInputStatus {
    bool q_in_range;
    bool psi_valid;
    bool theta_valid;
    bool valid() const;
    CorrelationStatus status() const;
};
TeeInputStatus tee_check_inputs(double q, double psi, double theta);

// Raw K-coefficient functions (Bassett 2001, Table 2 + Eq 33/34 angle corrections).
// Pure math, no input guards. K5 (also Bassett's K2) is psi/theta-independent per Eq 15.
double K1(double q, double psi, double theta);
double K3(double q, double psi, double theta);
double K4(double q, double psi, double theta);
double K5(double q);                                   // = q^2 - 1.5*q + 0.5 (type 2/5 straight-through)
double K6(double q, double psi, double theta);
double K7(double q, double psi, double theta);
double K8(double q, double psi, double theta);
double K9(double q, double psi, double theta);
double K10(double q, double psi, double theta);
double K11(double q, double psi, double theta);
double K12(double q, double psi, double theta);
// Analytic q-derivatives for each.
double dK1_dq(double q, double psi, double theta);
double dK3_dq(double q, double psi, double theta);
double dK4_dq(double q, double psi, double theta);
double dK5_dq(double q);
double dK6_dq(double q, double psi, double theta);
double dK7_dq(double q, double psi, double theta);
double dK8_dq(double q, double psi, double theta);
double dK9_dq(double q, double psi, double theta);
double dK10_dq(double q, double psi, double theta);
double dK11_dq(double q, double psi, double theta);
double dK12_dq(double q, double psi, double theta);

// Smooth blend helpers
double soft_lower(double x, double lo);              // smooth max(x, lo)
double blend_weight(double r, double k = 30.0);      // 0.5*(1+tanh(k*r))
double blend_weight_deriv(double r, double k = 30.0); // d(blend_weight)/dr

// Blended K functions (safe for any real inputs, never NaN)
double merging_tee_K_straight(double q, double psi, double theta, double blend_k = 30.0);
double merging_tee_K_branch(double q, double psi, double theta, double blend_k = 30.0);
double branching_tee_K_straight(double q, double psi, double theta, double blend_k = 30.0);
double branching_tee_K_branch(double q, double psi, double theta, double blend_k = 30.0);

// Helper utilities
double tee_flow_ratio(double m_dot_branch, double m_dot_com);
bool   tee_topology_valid(double q, double epsilon = 0.05);

// Solver result struct (solver_interface.h, namespace combaero::solver)
struct TeeJunctionResult {
    double R_straight, R_branch;
    double dR_straight_d_mdot_com, dR_straight_d_mdot_branch;
    double dR_straight_dP_static_com, dR_straight_dT_com;
    std::vector<double> dR_straight_dY_com;
    double dR_branch_d_mdot_com, dR_branch_d_mdot_branch;
    double dR_branch_dP_static_com, dR_branch_dT_com;
    std::vector<double> dR_branch_dY_com;
    double K_straight, K_branch, q, blend_w;
    bool topology_valid;
    CorrelationValidity status;
};

// Solver interface (namespace combaero::solver)
TeeJunctionResult merging_tee_residuals_and_jacobian(
    double m_dot_com, double m_dot_branch,
    double dP0_straight, double dP0_branch,
    double P_static_com, double T_com, const std::vector<double>& Y_com,
    double theta, double psi, double F_C, double blend_k = 30.0);

TeeJunctionResult branching_tee_residuals_and_jacobian(
    double m_dot_com, double m_dot_branch,
    double dP0_straight, double dP0_branch,
    double P_static_com, double T_com, const std::vector<double>& Y_com,
    double theta, double psi, double F_C, double blend_k = 30.0);

// Compressible Unified0D tee junction (Mynard & Valen-Sendstad 2015, solver_interface.h)
struct BranchInput {
    double P_static, Pt, T, m_dot, A, theta, gamma_eff, R_gas;  // m_dot > 0 = supplier
};
struct CompressibleTeeResult {
    double R_0, R_1;
    // Plus dR{0|1}_d{Pt|P|T}_{com|str|bra}, dR{0|1}_dmdot_{com|branch},
    // dR{0|1}_dRgas_{com|str|bra}, and dR{0|1}_dgamma_{com|str|bra}.
};
CompressibleTeeResult compressible_branching_tee_rj(const BranchInput& com,
                                                    const BranchInput& str,
                                                    const BranchInput& bra);
CompressibleTeeResult compressible_merging_tee_rj(const BranchInput& com,
                                                  const BranchInput& str,
                                                  const BranchInput& bra);
```

Port convention: `MergingTee`: `MAIN_INLET=A`, `BRANCH=B` (inflow), `MAIN_OUTLET=C` (common);
`BranchingTee`: `MAIN_OUTLET=A`, `BRANCH=B` (outflow), `MAIN_INLET=C` (common).
`m_dot_com` = common-port mass flow, `m_dot_branch` = branch mass flow, `F_C` =
cross-sectional area [m^2] at the common port, `psi` = `F_C / F_B` (`A_com / A_branch`),
`theta` = branch angle [rad].

Residual sign convention: `R_straight = dP0_straight - K_straight * q_dyn`,
`R_branch = dP0_branch - K_branch * q_dyn`.

### Momentum-CV Junction: whole-element (f, J)

Backs `MultiPortChamberElement`. Unlike the tee functions above, this returns the whole
element's residual vector and its full Jacobian from one seeded evaluation --
forward-mode dual numbers over every unknown, so there is no separate
derivation to keep in sync (`include/mpce_junction.h`).

```cpp
struct MpceGeometry {
    std::array<double, 3> area, theta_rad, port_sign;
    double joining_etransfer_alpha, eta_scale;
    std::array<double, 3> gamma{};  // per-port cp/cv; zeros fall back to incompressible head
};

struct MpceResidualJacobian {
    std::array<double, 4> residual;                    // 3 port rows + mass
    std::array<std::array<double, 10>, 4> jacobian;    // [row][seed]
    bool valid;                                        // false: not a junction
    int common_port;
    double k_term_sign;
    std::array<double, 3> k_per_port;
};

MpceResidualJacobian mpce_residuals_and_jacobian(
    const std::array<double, 3>& p_static, const std::array<double, 3>& p_total,
    const std::array<double, 3>& rho,      const std::array<double, 3>& drho_dp,
    const std::array<double, 3>& outer_mdot, double pt_jct,
    const MpceGeometry& geom);
```

Seed order, matching the Jacobian's columns:

| columns | unknown |
|---|---|
| 0-2 | `p_static[i]` |
| 3-5 | `p_total[i]` |
| 6-8 | `outer_mdot[i]` |
| 9 | `pt_jct` |

`outer_mdot` is the CONNECTING element's mass flow, not the junction-convention
one; `geom.port_sign` maps between them, so the Jacobian arrives already
expressed in the solver's own unknowns.

**Physics only.** The kernel does not own the degenerate-state guards or the
wrong-direction soft barrier -- those are solver policy and live in
`MultiPortChamberElement`. It reports `valid = false` for a flow pattern that is not a
junction in any regime rather than guessing.

**Thermodynamics stays at the call site**: pass `rho` and `drho/dP` per port.
A Jacobian is first order, so seeding `rho + (drho/dP)(P - P_val)` is exact.
For combaero's mixtures `drho/dP = rho/P` holds to 1e-11.

### Ideal Momentum Junction: whole-element (f, J)

A parameter-free junction closure (#517), parallel to the Mynard closure above, not
a replacement: a baseline for configurations no tuned closure covers. Nothing in it
is fitted (`include/ideal_junction.h`).

```cpp
struct IdealJunctionGeometry {
    std::vector<double> area, axis_rad, port_sign;  // axis_rad: OUTWARD port axis
    std::vector<double> loss_factor;  // receiver loss factor f_i >= 0; empty = all 1
};

struct IdealJunctionResult {
    std::vector<double> residual;               // N port rows [Pa] + mass [kg/s]
    std::vector<std::vector<double>> jacobian;  // [row][col]
    std::vector<double> velocity;               // u_i, + out of the junction
    double V_x, V_y;                            // supplied mean velocity
};

IdealJunctionResult ideal_junction_residuals_and_jacobian(
    const std::vector<double>& p_static, const std::vector<double>& rho,
    const std::vector<double>& drho_dp, const std::vector<double>& outer_mdot,
    double p_jn, const IdealJunctionGeometry& geom);  // 2..6 ports
```

Rows, with `v_i = u_i n_i` and `V` the supplied mass-weighted mean velocity vector:

| port | row |
|---|---|
| supplier k | `P_k - p_jn = 0` |
| receiver j | `P_j - p_jn + (m_j / A_j)(u_j - V . n_j) = 0` |
| mass | `sum m_i = 0` |

- **Merge** (one receiver): Blaisdell & Manson's theory -- common static pressure,
  momentum projected on the outlet axis, no wall term.
- **Split** (one supplier): every receiver loses `rho/2 |v_j - v_s|^2 >= 0`, the vector
  Borda-Carnot loss -- Idelchik's diverging-branch Eq 7-6 with `A' = 1`; a collinear
  equal-area receiver gives `(1 - q)^2` on its own flow fraction.
- **Compressible:** written in static pressure with each port's own density, so the
  momentum balance is exact at any Mach number for uniform port profiles; there is no
  Mach inversion in the kernel.
- **Roles are smooth.** Every port carries both roles with weights `w_out = m s(m)`,
  `w_in = w_out - m`, `s` a smooth step of width `IDEAL_ROLE_EPS_REL = 1e-4` of the
  throughput. Rows are C-infinity everywhere, the all-zero state included, so there is no
  degenerate-state fallback; the smoothing moves a row by `O((eps/m)^2)` (measured
  <= 5e-6 of the collector head over the B&M merge grid; worst at a supplier carrying 5%
  of the flow at psi = 16).

Columns: `p_static[0..N-1]`, `outer_mdot[0..N-1]`, `p_jn`. Density is passed as values
(`rho`, `drho/dP`), as for the Mynard kernel.

**Loss factor (#526).** Each receiver row rearranges exactly to
`Pt_j = Pt_mix,j - L_j`, with `Pt_mix,j = p_jn + rho_j |V|^2/2` the mixed supplied
stream and `L_j = rho_j/2 |v_j - V|^2 >= 0`. At uniform density the junction's
mass-weighted Pt dissipation is the suppliers' mixing term
`rho/2 sum |m_k| |v_k - V|^2` plus `sum m_j L_j`, both sums of squares.

- `loss_factor` scales `L_j` per port: `Pt_j = Pt_mix,j - f_j L_j`, added to the row
  as `(f_j - 1) s_j L_j`. A supplying port's row is untouched; a port keeps its factor
  when it reverses, and the factor acts only while the port receives.
- `f = 1` (or an empty vector) is the parameter-free closure, bit for bit.
- The factor fades to 1 with the port's flow, `f_eff = 1 + (f - 1) m^2/(m^2 + delta^2)`,
  with `delta = IDEAL_LOSS_FADE_REL = 1e-2` of the throughput.
  - Without it, a receiver carrying vanishing flow sat at `p_jn + (1 - f) rho|V|^2/2`
    while as a supplier it sits at `p_jn`: a step of `(f - 1)` supplied heads across
    reversal, which stalled or misled the solve whenever a branch shut off.
  - A port with share `s` keeps `1 - delta^2/s^2` of the factor's effect: 96% at 5%,
    99% at 10%.
- The mixing term is not scaled, so `f = 0` is lossless only in a split.
- Any `f >= 0` keeps the mechanical dissipation non-negative. Negative or non-finite
  factors are refused.
- `f` is the user's rig-matching knob; the scored closure is `f = 1`.

DOF accounting per junction: +1 unknown (`P_jct`), +N+1 residuals = net +N
equations. Combined with port-MCN mass-row skip in the solver (the junction's
sum-mass residual replaces the N port-MCN continuity rows), the system stays
square.

### Mixing and Combustion Components
```cpp
// Stream mixing with optional heat transfer. T is the exact inverse of the
// mixed enthalpy down to 0 K (the gas is ideal there); below h(0 K), a heat
// withdrawal past what the streams hold, T continues on h's line through
// 0 K (C1) instead of raising (#552), and the network reports a node at
// T <= 0 in __T_clamped__. The combustor forms do the same for their
// post-combustion heat shift. Streams are signed (m_i > 0 arrives): Y, h
// and Pt are the mass-weighted mean sum m_i q_i / m over the arriving
// streams, or over every stream when none arrives (#1224), partials
// included; a leaving stream beside an arriving one moves nothing (#1232).
// The mean stays within its inputs at any nonzero m; with no flow at all
// stream 0's state stands in. Within |m| <= kMixerNoFlowBand (1e-12 kg/s)
// the state is the same mean but its partials are 0. The combustor forms
// weight the same streams.
MixerResult mixer_from_streams_and_jacobians(
    const std::vector<Stream>& streams, double Q = 0.0, double fraction = 0.0);

// Complete combustion of mixed streams, then a heat shift: Q [W] and
// 'fraction' of the PRODUCTS' sensible enthalpy at T_ad (#481)
MixerResult adiabatic_T_complete_and_jacobian_T_from_streams(
    const std::vector<Stream>& streams, double P, double Q = 0.0, double fraction = 0.0);

// The same with reforming + water-gas-shift equilibrium of the products
MixerResult adiabatic_T_equilibrium_and_jacobians_from_streams(
    const std::vector<Stream>& streams, double P, double Q = 0.0, double fraction = 0.0);

// Second law of a control volume (#545). Streams at their stagnation state
// (T = total temperature); S_heat [W/K] the entropy the heat brought in.
// sigma = sum_out m s - sum_in m s - S_heat; sigma_norm = sigma / (R m_in),
// exactly -ln(Pt_out / Pt_in) for an adiabatic two-port.
struct EntropyGenerationResult {
    double sigma;       // [W/K]
    double sigma_norm;  // [-]
};
EntropyGenerationResult entropy_generation(
    const std::vector<Stream>& inflows, const std::vector<Stream>& outflows,
    double S_heat = 0.0);

// integral dQ / T [W/K] as a stream's total temperature runs Tt_in -> Tt_out,
// at the STATIC temperature (Mach linear in Tt from M_in to M_out). At M = 0
// exactly m [s(Tt_out, P) - s(Tt_in, P)]; the Mach part by composite Simpson.
double heat_entropy_flux(double m_dot, double Tt_in, double Tt_out,
                         const std::vector<double>& Y, double M_in = 0.0,
                         double M_out = 0.0);

// All three add Q as Q / m_tot exactly (energy-conserving) for total flows of
// at least kMixerHeatMdotFloor = 1e-6 kg/s; below it Q phi(m) with
// (phi, dphi/dm) = mixer_heat_per_unit_flow(m): the heat taken up,
// Q (4 u^3 - 3 u^4) with u = |m| / m0, fades C1 to none at zero flow, so a
// stagnant node holds the temperature of what reaches it.
std::tuple<double, double> mixer_heat_per_unit_flow(double mdot_tot);

// Combustion of mixed streams with a pressure-loss correlation, at the
// streams' mixed Pt (mixer_from_streams_and_jacobians(streams).Pt_mix): the
// stream partials carry the equilibrium's dependence on it (#1244). It is
// taken from the streams, not passed (#1272).
MixerResult combustor_residuals_and_jacobians(
    const std::vector<Stream>& streams, double Q, double fraction,
    const PressureLossCorrelation& pressure_loss, bool use_equilibrium = false);
```

### Vatistas Vortex Model (vatistas.h)

Vatistas, Kozel & Mih (1991) $n$-vortex model (`n >= 1`, default `n = 2`).
Constants live in global `namespace vatistas`; functions live in
`namespace combaero::solver`.

```cpp
namespace vatistas {
constexpr double n_min = 1.0;
constexpr double n_default = 2.0;
}

namespace combaero::solver {
// Normalised shape functions (r_bar = r / r_c)
double vatistas_v0_bar(double r_bar, double n);
double vatistas_dv0_bar_drbar(double r_bar, double n);
double vatistas_vr_bar(double r_bar, double n);
double vatistas_dvr_bar_drbar(double r_bar, double n);
double vatistas_pressure_integral(double r_bar, double n);
double vatistas_d_pressure_integral_drbar(double r_bar, double n);

// Dimensional tangential velocity [m/s] and static pressure rise P(r) - P(0) [Pa]
double vatistas_v_theta(double r, double Gamma, double r_c,
                        double n = vatistas::n_default);
std::tuple<double, double, double, double> vatistas_v_theta_and_jacobians(
    double r, double Gamma, double r_c, double n = vatistas::n_default);
double vatistas_delta_p(double r, double rho, double Gamma, double r_c,
                        double n = vatistas::n_default);
std::tuple<double, double, double, double> vatistas_delta_p_and_jacobians(
    double r, double rho, double Gamma, double r_c,
    double n = vatistas::n_default);
}
```
