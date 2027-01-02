#ifndef ACOUSTICS_H
#define ACOUSTICS_H

#include "geometry.h"
#include <complex>
#include <limits>
#include <string>
#include <vector>

namespace combaero {

// -------------------------------------------------------------
// Acoustic Mode Analysis
// -------------------------------------------------------------
// Compute natural frequencies of acoustic cavities.
// All frequencies in Hz, dimensions in meters, speed of sound in m/s.
//
// References:
// - Culick, F.E.C. "Unsteady Motions in Combustion Chambers"
// - Dowling, A.P. & Ffowcs Williams, J.E. "Sound and Sources of Sound"
// - Poinsot, T. & Veynante, D. "Theoretical and Numerical Combustion"

// -------------------------------------------------------------
// Boundary Conditions
// -------------------------------------------------------------

// Rayleigh end correction of a flanged circular opening, (8/(3 pi)) r = 0.85 r
// per face. A neck or a perforate orifice radiates from both faces, so its
// inertial length is L + 0.85 d (Kinsler et al.; Melling 1973 without the
// Fok interaction factor). Used by helmholtz_frequency (default), helmholtz_Q
// and orifice_impedance_with_flow.
inline constexpr double kEndCorrectionFlangedBothFaces = 0.85;  // [-], per d

enum class BoundaryCondition {
    Open,    // Pressure release (p' = 0), velocity antinode
    Closed   // Rigid wall (u' = 0), pressure antinode
};

// -------------------------------------------------------------
// Acoustic Mode
// -------------------------------------------------------------

struct AcousticMode {
    int n_axial;       // Longitudinal mode number (1, 2, 3, ...)
    int n_azimuthal;   // Tangential/azimuthal mode number (0, 1, 2, ...)
    double frequency;  // Natural frequency [Hz]

    // Human-readable mode label
    // Examples: "1L", "2L", "1T", "2T", "1L1T"
    std::string label() const;
};

// -------------------------------------------------------------
// Tube Acoustic Modes
// -------------------------------------------------------------
// Longitudinal (axial) modes in a cylindrical tube.
//
// Frequency formulas:
//   Closed-Closed or Open-Open: f_n = n * c / (2 * L)
//   Open-Closed:                f_n = (2n - 1) * c / (4 * L)
//
// Parameters:
//   tube      : tube geometry (L, D)
//   c         : speed of sound [m/s]
//   upstream  : boundary condition at x = 0
//   downstream: boundary condition at x = L
//   n_max     : maximum mode number to compute (default: 5)
//
// Returns: vector of acoustic modes sorted by frequency

std::vector<AcousticMode> tube_axial_modes(
    const Tube& tube, double c,
    BoundaryCondition upstream, BoundaryCondition downstream,
    int n_max = 5);

// Convenience overload: compute modes from State (uses speed_of_sound)
// Requires: #include "thermo.h"
// std::vector<AcousticMode> tube_axial_modes(
//     const Tube& tube, const State& state,
//     BoundaryCondition upstream, BoundaryCondition downstream,
//     int n_max = 5);

// -------------------------------------------------------------
// Annulus Acoustic Modes
// -------------------------------------------------------------
// Modes in an annular duct (thin annulus approximation).
//
// Longitudinal modes: same as tube
// Azimuthal (tangential) modes: f_m = m * c / (pi * D_mean)
//
// Parameters:
//   annulus   : annular geometry (L, D_inner, D_outer)
//   c         : speed of sound [m/s]
//   upstream  : boundary condition at x = 0
//   downstream: boundary condition at x = L
//   n_max     : maximum longitudinal mode number (default: 5)
//   m_max     : maximum azimuthal mode number (default: 4)
//
// Returns: vector of acoustic modes sorted by frequency

std::vector<AcousticMode> annulus_axial_modes(
    const Annulus& annulus, double c,
    BoundaryCondition upstream, BoundaryCondition downstream,
    int n_max = 5);

std::vector<AcousticMode> annulus_azimuthal_modes(
    const Annulus& annulus, double c,
    int m_max = 4);

// Combined axial + azimuthal modes
// f_combined = sqrt(f_axial^2 + f_azimuthal^2)
std::vector<AcousticMode> annulus_modes(
    const Annulus& annulus, double c,
    BoundaryCondition upstream, BoundaryCondition downstream,
    int n_max = 5, int m_max = 4);

// -------------------------------------------------------------
// Utility Functions
// -------------------------------------------------------------

// Find modes within a frequency band
// Useful for: "Are there any modes near my expected instability frequency?"
std::vector<AcousticMode> modes_in_range(
    const std::vector<AcousticMode>& modes,
    double f_min, double f_max);

// Find the mode closest to a target frequency
// Returns: pointer to closest mode, or nullptr if modes is empty
const AcousticMode* closest_mode(
    const std::vector<AcousticMode>& modes,
    double f_target);

// Minimum frequency separation between adjacent modes
// Useful for assessing mode clustering
double min_mode_separation(const std::vector<AcousticMode>& modes);

// -------------------------------------------------------------
// Mean Flow Correction (Axial Modes)
// -------------------------------------------------------------
// Convective frequency shift for waves propagating with/against mean flow.
// f+/- = f_0 / (1 -/+ M)
//
// Valid for: M < 0.3 (linear acoustics)
// Note: For azimuthal modes with swirl, use specialized tools (not covered here)

// Upstream-propagating wave (against flow): f+ = f0 / (1 - M)
double axial_mode_upstream(double f0, double M);

// Downstream-propagating wave (with flow): f- = f0 / (1 + M)
double axial_mode_downstream(double f0, double M);

// Both directions at once: {f_upstream, f_downstream}
std::pair<double, double> axial_mode_split(double f0, double M);

// -------------------------------------------------------------
// Acoustic properties bundle
// -------------------------------------------------------------

// Bundle of acoustic properties for convenient access
// All properties computed from (f, rho, c, p_rms) in a single call
struct AcousticProperties {
    double wavelength;         // Acoustic wavelength [m]
    double frequency;          // Frequency [Hz]
    double impedance;          // Characteristic acoustic impedance [Pa*s/m]
    double particle_velocity;  // Particle velocity amplitude [m/s]
    double spl;                // Sound pressure level [dB]
};

// Compute all acoustic properties at once
// Parameters:
//   f     : frequency [Hz]
//   rho   : density [kg/m^3]
//   c     : speed of sound [m/s]
//   p_rms : RMS pressure amplitude [Pa] (default: 20e-6 Pa = 0 dB reference)
//   p_ref : reference pressure for SPL [Pa] (default: 20e-6 Pa in air)
// Returns: AcousticProperties struct with all properties
AcousticProperties acoustic_properties(
    double f,
    double rho,
    double c,
    double p_rms = 20e-6,
    double p_ref = 20e-6);

// -------------------------------------------------------------
// Transfer Matrix Method (TMM) for Acoustic Networks
// -------------------------------------------------------------

// 2x2 Transfer matrix relating [p; u*S] at upstream and downstream ports
// [p_u]   [T11 T12] [p_d]
// [u_u*S] = [T21 T22] [u_d*S]
//
// Used for cascading acoustic elements (orifices, tubes, resonators)
struct TransferMatrix {
    std::complex<double> T11, T12, T21, T22;

    // Matrix multiplication for cascading elements
    TransferMatrix operator*(const TransferMatrix& other) const;
};

// Convenience bundles for liner and damper calculations
// These reduce long argument lists and make units explicit.
struct AcousticMedium {
    double rho;  // Density [kg/m^3]
    double c;    // Speed of sound [m/s]
};

struct LinerOrificeGeometry {
    double d_orifice;  // Orifice diameter [m]
    double l_orifice;  // Orifice length [m]
    double porosity;   // Open area ratio [-]
    double Cd;         // Discharge coefficient [-]
};

struct LinerFlowState {
    double u_bias = 0.0;     // Bias flow velocity [m/s]
    double u_grazing = 0.0;  // Grazing flow velocity, outside the boundary layer [m/s]
    // Thickness of the grazing flow's boundary layer [m]: needed with u_grazing
    double boundary_layer = std::numeric_limits<double>::quiet_NaN();
};

struct LinerCavity {
    double depth;  // Cavity depth [m]
};

// Reflection and absorption helpers using normalized impedance z = Z/(rho*c)
double absorption_from_impedance_norm(const std::complex<double>& z_norm);

// Single-cavity liner (SDOF) helpers
std::complex<double> liner_sdof_impedance_norm(
    double freq,
    const LinerOrificeGeometry& orifice,
    const LinerCavity& cavity,
    const LinerFlowState& flow,
    const AcousticMedium& medium
);

double liner_sdof_absorption(
    double freq,
    const LinerOrificeGeometry& orifice,
    const LinerCavity& cavity,
    const LinerFlowState& flow,
    const AcousticMedium& medium
);

std::vector<double> sweep_liner_sdof_absorption(
    const std::vector<double>& freqs,
    const LinerOrificeGeometry& orifice,
    const LinerCavity& cavity,
    const LinerFlowState& flow,
    const AcousticMedium& medium
);

// Two-cavity serial liner (2-DOF) helpers
std::complex<double> liner_2dof_serial_impedance_norm(
    double freq,
    const LinerOrificeGeometry& face_orifice,
    const LinerOrificeGeometry& septum_orifice,
    double depth_1,
    double depth_2,
    const LinerFlowState& face_flow,
    const LinerFlowState& septum_flow,
    const AcousticMedium& medium
);

double liner_2dof_serial_absorption(
    double freq,
    const LinerOrificeGeometry& face_orifice,
    const LinerOrificeGeometry& septum_orifice,
    double depth_1,
    double depth_2,
    const LinerFlowState& face_flow,
    const LinerFlowState& septum_flow,
    const AcousticMedium& medium
);

std::vector<double> sweep_liner_2dof_serial_absorption(
    const std::vector<double>& freqs,
    const LinerOrificeGeometry& face_orifice,
    const LinerOrificeGeometry& septum_orifice,
    double depth_1,
    double depth_2,
    const LinerFlowState& face_flow,
    const LinerFlowState& septum_flow,
    const AcousticMedium& medium
);

// -----------------------------------------------------------------------------
// The resistance that flow past a hole gives it (#1702): Hersh & Walker (1979),
// NASA CR-3177, Eq. 54, for flow fast enough to set it and not the sound,
//   R / (rho c) = M / (1.87 + 0.17 delta / d),
// per hole: of a wall, over its open area ratio. A hole that is small against the
// boundary layer sits in its slow part. At delta = 0 it is 7 % above Rice's M / 2
// for a stream without one, which the report cites.
//
// - M: of the flow outside the layer. delta: the layer's edge, where a 1/7-power
//   profile reaches that flow (their Fig. 6); its displacement thickness is an
//   eighth of it.
// - For flow that sets the resistance, not the sound: sqrt(p / rho) at most 0.2 of
//   the flow's speed, p the sound pressure's amplitude. In air at 1.2 kg/m^3 from
//   about 24 m/s at 120 dB and 77 m/s at 140 dB. Well below, sound adds to it.
// - An empirical fit to one tunnel: 16 single holes of 0.91 to 7.11 mm in walls of
//   0.25 to 2.03 mm, without flow through them, under one layer of 7.62 mm. The
//   dependence on delta is inferred from d: delta itself was not varied.
// - The report means holes shorter than their diameter. Against its longer ones, d
//   1.78 mm, calculated over measured falls from 1.07 at a length of 1.1 d to 0.78 at
//   8.9 d.
// -----------------------------------------------------------------------------
constexpr double HERSH1979_GRAZING_A = 1.87;
constexpr double HERSH1979_GRAZING_B = 0.17;
// What the report measured, from its largest to its smallest hole, its speeds, and the
// length of hole it means [-].
constexpr double HERSH1979_DELTA_OVER_D_MIN = 1.07;
constexpr double HERSH1979_DELTA_OVER_D_MAX = 8.6;
constexpr double HERSH1979_MACH_MAX = 0.23;
constexpr double HERSH1979_L_OVER_D_MAX = 1.0;

struct GrazingResistance {
    double R = 0.0;             // per hole, over rho c [-]
    double delta_over_d = 0.0;  // [-]
    // Outside that, as information: no error bar holds there.
    bool delta_over_d_extrapolated = false;
    bool mach_extrapolated = false;
    bool l_over_d_extrapolated = false;
};

// M_grazing >= 0 outside the boundary layer; boundary_layer >= 0 its thickness [m];
// d_orifice, l_orifice the hole's diameter and length [m]. Without flow past the hole
// R = 0, the thickness is not read and nothing is flagged.
GrazingResistance grazing_resistance_hersh1979(double M_grazing, double boundary_layer,
                                               double d_orifice, double l_orifice);

// Orifice/neck impedance with bias and grazing flow effects
// Combines resistance from bias flow and grazing flow
//
// Parameters:
//   freq       : frequency [Hz]
//   u_bias     : bias flow velocity through orifice [m/s]
//   u_grazing  : grazing flow velocity past orifice, outside the boundary layer [m/s]
//   d_orifice  : orifice diameter [m]
//   l_orifice  : orifice/neck length [m]
//   porosity   : open area ratio A_orifice/A_duct [-]
//   Cd         : discharge coefficient [-]
//   rho        : fluid density [kg/m^3]
//   c          : speed of sound [m/s]
//   boundary_layer : thickness of the grazing flow's boundary layer [m]; needed where
//                u_grazing is not 0 (throws without). In a duct at most half its height
//
// Returns: Complex impedance Z/(rho*c) (normalized) [-]
//
// References:
//   - Rogers & Marble (1956): Bias flow resistance
//   - Grazing flow: grazing_resistance_hersh1979 over the porosity
//
// Valid: M_bias < 0.3, M_grazing < 0.3, porosity = 0.05-0.3
// Accuracy of the grazing part against its authors' own data (NASA CR-3177, a fidelity
// check, no independent one is held): within 30 % for 37 of 41 resonators, median 4 %
// high for the single holes it was fitted to, 16 % for groups (#1702). The sum with the
// bias part is not checked.
std::complex<double> orifice_impedance_with_flow(
    double freq,
    double u_bias,
    double u_grazing,
    double d_orifice,
    double l_orifice,
    double porosity,
    double Cd,
    double rho,
    double c,
    double boundary_layer = std::numeric_limits<double>::quiet_NaN()
);

// Quarter-wave resonator transfer matrix with flow effects
// Distributed parameter model for side-branch tube resonator
//
// Three distinct areas:
//   A_duct     : main duct cross-sectional area [m^2]
//   A_orifice  : neck/orifice area (= porosity * A_duct) [m^2]
//   A_tube     : resonator tube cross-sectional area [m^2]
//
// Parameters:
//   freq       : frequency [Hz]
//   L_tube     : resonator tube length [m]
//   A_duct     : main duct area [m^2]
//   A_tube     : resonator tube area [m^2]
//   d_orifice  : neck/orifice diameter [m]
//   l_orifice  : neck length [m]
//   porosity   : open area ratio A_orifice/A_duct [-]
//   Cd         : discharge coefficient [-]
//   u_bias     : bias flow through orifice [m/s]
//   u_grazing  : grazing flow in main duct [m/s]
//   rho        : fluid density [kg/m^3]
//   c          : speed of sound [m/s]
//   boundary_layer : of the grazing flow [m], as orifice_impedance_with_flow
//
// Returns: 2x2 TransferMatrix for the side-branch resonator
//
// References:
//   - Munjal (1987): Acoustics of Ducts and Mufflers
//   - Dowling & Ffowcs Williams (1983): Sound and Sources of Sound
//
// Valid: kL < pi (below cutoff), M < 0.3
// Accuracy: +/-15-20%
TransferMatrix quarter_wave_resonator_tmm(
    double freq,
    double L_tube,
    double A_duct,
    double A_tube,
    double d_orifice,
    double l_orifice,
    double porosity,
    double Cd,
    double u_bias,
    double u_grazing,
    double rho,
    double c,
    double boundary_layer = std::numeric_limits<double>::quiet_NaN()
);

// Strouhal-based whistling risk assessment for orifices
// Vortex shedding can lock-in with acoustic modes causing whistling
//
// Parameters:
//   freq      : acoustic frequency [Hz]
//   u_bias    : flow velocity through orifice [m/s]
//   d_orifice : orifice diameter [m]
//
// Returns: true if in critical Strouhal range (0.2 < St < 0.5)
//
// References:
//   - Rockwell & Naudascher (1979): Self-sustained oscillations
//   - Bruggeman et al. (1991): Flow-induced pulsations
//
// Critical Strouhal range: 0.2-0.5 (vortex lock-in regime)
bool is_whistling_risk(
    double freq,
    double u_bias,
    double d_orifice
);

// -------------------------------------------------------------
// Can-Annular Combustor Acoustics (Bloch-Floquet Theory)
// -------------------------------------------------------------

// Geometry of a can-annular combustor system
// N cans coupled by an annular plenum.
//
// Uniform-section assumption (current model):
// - Each can is represented by a single uniform acoustic segment
//   with constant area_can and length_can.
// - The annular plenum is represented by a uniform ring with
//   constant mean radius radius_plenum and area_plenum.
// - No axial variation/taper/segmentation is represented in this struct.
struct CanAnnularGeometry {
    int n_cans;            // Total number of cans (N)
    double length_can;     // Length of one can [m]
    double area_can;       // Cross-sectional area of one can [m^2]
    double radius_plenum;  // Mean radius of the annular plenum [m]
    double area_plenum;    // Cross-sectional area of the plenum [m^2]
};

// Adapter: Convert CanAnnularFlowGeometry (flow/geometry) to CanAnnularGeometry (acoustic solver)
//
// This function bridges the two geometry representations:
// - CanAnnularFlowGeometry (from geometry.h): Flow-focused with primary/transition/annular sections
// - CanAnnularGeometry (above): Acoustic-focused with cans + annular plenum
//
// Parameters:
//   flow_geom : CanAnnularFlowGeometry with flow geometry parameters
//   n_cans    : Number of cans (required for acoustic model)
//   L_can     : Can length [m] (acoustic model uses single section per can)
//   D_can     : Can diameter [m] (for circular can cross-section)
//
// Returns: CanAnnularGeometry for acoustic solvers
//
// Notes:
// - Plenum radius derived from flow_geom.D_mean() / 2
// - Plenum area from flow_geom.area()
// - Can area from pi*(D_can/2)^2
//
// Example:
//   auto flow_geom = CanAnnularFlowGeometry{...};
//   auto acoustic_geom = to_acoustic_geometry(flow_geom, 24, 0.5, 0.1);
//   auto modes = can_annular_eigenmodes(acoustic_geom, c_can, c_plenum, ...);
CanAnnularGeometry to_acoustic_geometry(
    const CanAnnularFlowGeometry& flow_geom,
    int n_cans,
    double L_can,
    double D_can
);

// Bloch mode (eigenmode of periodic can-annular system)
// Uses Bloch-Floquet theory to reduce N-can problem to single sector
struct BlochMode {
    int m_azimuthal;       // Azimuthal mode number (0 to N/2)
    double frequency;      // Eigenfrequency [Hz]
    int n_cans;            // Number of cans (needed for symmetry classification)

    // Mode symmetry classification
    // m=0: "Push-Push" (all cans in phase)
    // m=N/2: "Push-Pull" (adjacent cans 180 deg out of phase)
    // 0 < m < N/2: "Spinning/Standing wave"
    std::string symmetry_type() const;
};

// Solve for passive acoustic eigenmodes of can-annular system
// Delegates to solve_magnitude_minimization (can_annular_solvers.h): a scan
// for minima of |D| plus Muller refinement. The Argument Principle variant is
// can_annular_eigenmodes_with_method (C++ only).
//
// Dispersion relation (junction volume-flow balance, in pole-free form):
//   D(w) = [Y_can(w) + Y_annulus(w, m)] * den_can * sin(k_p s) = 0
//   Y_annulus = i (2 A_p / rho_p c_p) (cos(2 pi m / N) - cos(k_p s)) / sin(k_p s)
// Checked against a 1-D finite-element model of the full N-can graph
// (python/tests/test_acoustics_closed_forms.py).
//
// Modeling assumption: geometry is uniform within each region defined by
// CanAnnularGeometry (single can section + single annulus section).
//
// Parameters:
//   geom       : can-annular geometry
//   c_can      : speed of sound in can [m/s]
//   c_plenum   : speed of sound in plenum [m/s] (often different!)
//   rho_can    : density in can [kg/m^3]
//   rho_plenum : density in plenum [kg/m^3]
//   f_max      : maximum frequency to search [Hz] (default: 2000 Hz)
//   bc_can_top : boundary condition at can top (default: Closed)
//
// Returns: Vector of BlochMode sorted by frequency
//
// References:
//   - Noiray et al. (2011): "A unified framework for nonlinear combustion instability analysis"
//   - Evesque & Polifke (2005): "Low-order acoustic modelling for annular combustors"
//   - Silva et al. (2013): "Combining Helmholtz solver with flame describing function"
//
// Accuracy: matches the finite-element reference to its discretisation error
// on the cases tested; not a proof that no root is ever missed.
// Valid: Passive acoustics (no flame response)
std::vector<BlochMode> can_annular_eigenmodes(
    const CanAnnularGeometry& geom,
    double c_can,
    double c_plenum,
    double rho_can,
    double rho_plenum,
    double f_max = 2000.0,
    BoundaryCondition bc_can_top = BoundaryCondition::Closed
);

// -------------------------------------------------------------
// Utility functions
// -------------------------------------------------------------

// Acoustic wavelength from frequency
// lambda = c / f
double wavelength(double f, double c);

// Frequency from wavelength
// f = c / lambda
double frequency_from_wavelength(double lambda, double c);

// Characteristic acoustic impedance
// Z = rho * c
double acoustic_impedance(double rho, double c);

// Sound pressure level in dB
// SPL = 20 * log10(p_rms / p_ref)
// Default p_ref = 20 uPa (standard reference in air)
double sound_pressure_level(double p_rms, double p_ref = 20e-6);

// Particle velocity from pressure amplitude
// u = p / (rho * c)
double particle_velocity(double p, double rho, double c);

// -------------------------------------------------------------
// Helmholtz Resonator
// -------------------------------------------------------------
// Classic "bottle resonance" frequency.
// f = (c / (2*pi)) * sqrt(A / (V * L_eff))
//
// where L_eff = L_neck + end_correction * d_neck
//
// Parameters:
//   V              : cavity volume [m^3]
//   A_neck         : neck cross-sectional area [m^2]
//   L_neck         : neck length [m]
//   c              : speed of sound [m/s]
//   end_correction : end correction factor [-] (default: 0.85 for flanged)
//                    Use ~0.6 for unflanged opening
//
// Applications: acoustic dampers, fuel system tuning, side-branch resonators
double helmholtz_frequency(double V, double A_neck, double L_neck, double c,
                           double end_correction = kEndCorrectionFlangedBothFaces);

// -------------------------------------------------------------
// Strouhal Number
// -------------------------------------------------------------
// Dimensionless frequency relating oscillation to flow.
// St = f * L / u
//
// Applications:
// - Vortex shedding: St ~= 0.2 for cylinders
// - Flame dynamics: relates heat release oscillation to convective time
// - Scaling between test rigs and full scale

double strouhal(double f, double L, double u);
double frequency_from_strouhal(double St, double L, double u);

// -------------------------------------------------------------
// Convenience Functions
// -------------------------------------------------------------
// Named helpers for common frequency calculations.
// Trivial but self-documenting.

// Quarter-wave resonator fundamental: f = c / (4L)
// (Open-closed tube, e.g., side-branch damper)
double quarter_wave_frequency(double L, double c);

// Half-wave resonator fundamental: f = c / (2L)
// (Open-open or closed-closed tube)
double half_wave_frequency(double L, double c);

// -------------------------------------------------------------
// Viscothermal Boundary Layers
// -------------------------------------------------------------
// Penetration depths for viscous and thermal effects at walls.
// These determine acoustic losses in resonators and ducts.
//
// Educational screening tools - expect +/-50% accuracy.
// Real designs require experimental validation.

// Stokes (viscous) layer thickness: delta_nu = sqrt(2*nu/omega)
// nu : kinematic viscosity [m^2/s]
// f  : frequency [Hz]
double stokes_layer(double nu, double f);

// Thermal penetration depth: delta_kappa = sqrt(2*alpha/omega)
// alpha : thermal diffusivity [m^2/s] (use thermal_diffusivity from transport.h)
// f     : frequency [Hz]
double thermal_layer(double alpha, double f);

// Effective viscothermal layer for acoustic losses
// delta_eff = delta_nu + (gamma-1)*delta_kappa
// Combines viscous and thermal boundary layer effects.
double effective_viscothermal_layer(double delta_nu, double delta_kappa, double gamma);

// -------------------------------------------------------------
// Quality Factor (Screening Estimates)
// -------------------------------------------------------------
// Idealized Q estimates for resonators with viscothermal losses.
// Assumes: smooth walls, no mean flow, linear acoustics, isothermal walls.
//
// These are ORDER OF MAGNITUDE screening tools.
// For design: add 50% margin, validate experimentally.
//
// References:
// - Lieuwen, Unsteady Combustor Physics (lumped element models)
// - Bellucci et al., JEGTP (Helmholtz dampers)
// - Bourquard & Noiray, JSV 2018 (HR/QW comparison)

// Helmholtz resonator quality factor (neck viscothermal losses only)
// Q = omega M / R = (d/2) * L_eff / (delta_eff * L_neck),
//   L_eff = L_neck + 0.85 d,  delta_eff = effective_viscothermal_layer(...)
// Neck wall resistance from the Kirchhoff wide-tube result; cavity-wall
// thermal loss and radiation resistance are neglected. V is validated but
// does not enter at a fixed f (it sets f through helmholtz_frequency).
//
// V      : cavity volume [m^3]
// A_neck : neck cross-sectional area [m^2]
// L_neck : neck length [m]
// nu     : kinematic viscosity [m^2/s]
// alpha  : thermal diffusivity [m^2/s]
// gamma  : specific heat ratio [-]
// f      : frequency [Hz] (use helmholtz_frequency result)
double helmholtz_Q(double V, double A_neck, double L_neck,
                   double nu, double alpha, double gamma, double f);

// Quarter-wave tube quality factor (viscothermal losses only)
// Q ~= D / (2 * delta_eff)
//
// L     : tube length [m]
// D     : tube diameter [m]
// nu    : kinematic viscosity [m^2/s]
// alpha : thermal diffusivity [m^2/s]
// gamma : specific heat ratio [-]
// f     : frequency [Hz]
double tube_Q(double L, double D, double nu, double alpha, double gamma, double f);

// Damping ratio from quality factor: zeta = 1/(2Q)
double damping_ratio(double Q);

// Half-power bandwidth: Delta_f = f_0/Q
double bandwidth(double f0, double Q);

} // namespace combaero

#endif // ACOUSTICS_H
