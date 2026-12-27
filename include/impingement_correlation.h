#pragma once

// Jet impingement heat transfer correlations.
//
// Two independent regimes, matching Han, Dutta and Ekkad (2012) Section 4.1's
// own split -- see validation/cooling/extractions/han_impingement.md for the
// full extraction and review this is built from.
//
//   Single jet: Goldstein, Behbahani and Heppelmann (1986). One free round
//   jet impinging on a flat plate. Nu_bar is a function of jet Reynolds
//   number, jet-to-plate spacing (L/D) and radial distance from the jet
//   centerline (R/D). No crossflow, no array.
//
//   Jet array with crossflow: Florschuetz, Truman and Metzger (1981). A
//   staggered or inline array of jets fed from a common plenum, where every
//   row's heat transfer is degraded by the crossflow (spent air) from every
//   row upstream of it. The defining input is the crossflow-to-jet mass flux
//   ratio Gc/Gj at the row of interest, which this header also derives in
//   closed form -- the paper's own Eq. (8) -- so a caller supplies geometry
//   and a discharge coefficient rather than a pre-computed ratio.
//
// SCOPE. This covers exactly what the extraction confirmed as ready: the two
// Nu correlations and the Gc/Gj closed form. It deliberately does NOT cover
// converting an array's mean/total mass flow into a per-row local Re_j (the
// paper's Eq. (7), the jet velocity distribution) -- that is a network
// element's job (how a total coolant flow splits across N holes and Nc rows
// is a design/wiring question, not a correlation), and is not yet decided.
// Leading-edge/curved-surface impingement (Section 4.1.4) and the simpler,
// looser forms (Eq. 4.6 Kercher-Tabakoff -- graphical, not closed-form
// anyway; Eq. 4.7/4.8 -- Florschuetz's own less-tight alternate) are also
// out of scope, deferred per the extraction's I3.

#include <string>

namespace combaero {
namespace cooling {

// An advisory range. Outside it the evaluator warns; it never refuses,
// mirroring RibRange in rib_correlation.h -- a duplicate of that tiny struct
// rather than a shared dependency between the two correlation families,
// which stay independent by design. Same bounded() rule: hi == 0 is open,
// hi == lo is a single tested value and closed.
struct ImpingementRange {
  double lo = 0.0;
  double hi = 0.0;
  static constexpr double rel_tol = 5.0e-3;  // as RibRange::rel_tol
  bool bounded() const { return hi > 0.0 && hi >= lo; }
};

// ---------------------------------------------------------------
// Single jet (Goldstein, Behbahani and Heppelmann, 1986)
// ---------------------------------------------------------------

// Which surface boundary condition the correlation's exponent was fitted
// under. The two branches share A, B, C and differ only in this exponent --
// see han_impingement.md item 1.
enum class ImpingementThermalBC { ConstantHeatFlux, ConstantWallTemperature };

struct SingleJetImpingementSet {
  std::string name;
  std::string source;

  double A = 0.0;
  double B = 0.0;
  double C = 0.0;
  // Re exponent is FIXED at 0.76 for both branches -- it is only the (R/D)
  // exponent below that switches with the boundary condition. Getting this
  // backwards (applying n to Re instead of R/D) misses the closed-form
  // check point by two orders of magnitude; see the test that pins it.
  double Re_exponent = 0.0;
  double n_const_heat_flux = 0.0;
  double n_const_wall_temp = 0.0;
};

// Goldstein, Behbahani and Heppelmann (1986), IJHMT 29(8), 1227-1235, as
// reprinted in Han, Dutta and Ekkad (2012) Eq. 4.1. Extracted and confirmed
// against two independent channels (page image and an independent OCR
// extraction); see han_impingement.md items 1-7.
SingleJetImpingementSet goldstein_1986_single_jet();

// Nu_bar for a single round jet impinging on a flat plate:
//   Nu_bar = Re^0.76 * (A - |L/D - 7.75|) / (B + C*(R/D)^n)
// with n = n_const_heat_flux or n_const_wall_temp depending on `bc`.
//
// Re: jet Reynolds number.
// L_D: jet-to-target-plate spacing / jet diameter.
// R_D: radial distance from the jet centerline / jet diameter.
//
// No stated validity range exists in the source beyond the closed-form check
// point (Re=25000, R/D=5, L/D=7.75 -> Nu=60 constant-heat-flux, 56
// constant-wall-temperature) -- see han_impingement.md item 4. The
// |L/D - 7.75| term is not floored: it goes negative for L/D far from the
// optimum, exactly as the source's own formula does, because Han's book
// states no floor and none is invented here (same policy as Eq. 4.17's
// unguarded angle range in rib_correlation.h).
double single_jet_impingement_nu(const SingleJetImpingementSet &set,
                                  ImpingementThermalBC bc, double Re,
                                  double L_D, double R_D);

struct SingleJetImpingementResult {
  double Nu = 0.0;
  // d(Nu)/d(Re), analytic -- L_D and R_D are fixed geometry for a given
  // element, not solver-iterated states, so only the Re dependence needs a
  // derivative. Per the project's (f, J) rule: solver-facing code gets an
  // analytical derivative from C++, not a Python-side finite difference.
  double dNu_dRe = 0.0;
};

// Same formula as single_jet_impingement_nu, plus its analytic Re-derivative
// -- for a network element's wall-coupling Jacobian. The scalar function
// above stays as the simple, already-shipped entry point; this is additive.
SingleJetImpingementResult single_jet_impingement(
    const SingleJetImpingementSet &set, ImpingementThermalBC bc, double Re,
    double L_D, double R_D);

// ---------------------------------------------------------------
// Jet array with crossflow (Florschuetz, Truman and Metzger, 1981)
// ---------------------------------------------------------------

enum class JetHolePattern { Inline, Staggered };

// One of Table 4.1's four geometry-dependent quantities (A, m, B or n):
// value = C * (xn/d)^nx * (yn/d)^ny * (z/d)^nz
struct JetArrayGeometricFit {
  double C = 0.0;
  double nx = 0.0;
  double ny = 0.0;
  double nz = 0.0;
};

struct JetArrayCorrelationSet {
  std::string name;
  std::string source;
  std::string validity_source;
  JetHolePattern pattern = JetHolePattern::Inline;

  JetArrayGeometricFit A_fit, m_fit, B_fit, n_fit;

  // Advisory validity, from the primary paper's own stated overall ranges
  // (han_impingement.md item 20) -- NOT the misprinted rib-validity box
  // Han's book carries under Table 4.1 (item 19/I1).
  ImpingementRange valid_Re_j, valid_Gc_Gj, valid_xn_d, valid_yn_d, valid_z_d;
  ImpingementRange valid_aspect_ratio;  // xn/yn

  // Standard error of the fit (0.056 for inline, 0.061 for staggered), NOT
  // the experimental measurement uncertainty (+-5% at 95% confidence) --
  // see han_impingement.md items 12 and 23, which are two different numbers.
  double standard_error = 0.0;
};

// Florschuetz, Truman and Metzger (1981), ASME J. Heat Transfer 103,
// 337-342, Eq. (10a)/(10b)/Table 2 (Han's Eq. 4.9/Table 4.1). Extracted and
// confirmed against the primary paper directly, page-image by page-image;
// see han_impingement.md items 14-20, 23.
JetArrayCorrelationSet florschuetz_1981_inline();
JetArrayCorrelationSet florschuetz_1981_staggered();

// The primary paper's own recommended default jet-plate discharge
// coefficient, "for jet plates similar to those utilized here", absent a
// measured value (han_impingement.md item 24). Measured values in the
// paper's own Table 1 range 0.73-0.85 depending on configuration. combaero
// has no correlation of its own for this yet -- see #375.
constexpr double FLORSCHUETZ_1981_DEFAULT_CD = 0.79;

struct JetArrayImpingementResult {
  double Nu = 0.0;
  // d(Nu)/d(Re_j), analytic. Gc_Gj is purely geometric (crossflow_to_jet_ratio
  // depends on yn_d, z_d, C_D and row position only, never on Re_j or mdot),
  // so it and the geometry terms are held fixed here -- only the Re_j power
  // law needs differentiating, same rationale as SingleJetImpingementResult.
  double dNu_dRe_j = 0.0;
  // d(Nu)/d(Gc_Gj) at fixed Re_j, analytic through the smoothed crossflow
  // argument s = sqrt((z/d Gc/Gj)^2 + floor^2), so it is finite at Gc/Gj = 0
  // even though the bracket's exponent n is below 1. Needed when Gc/Gj comes
  // from the network's crossflow rather than the closed form (#465).
  double dNu_dGc_Gj = 0.0;
  double dNu_dPr = 0.0;  // Nu ~ Pr^(1/3)
  bool extrapolated = false;  // outside the set's advisory validity
};

// Nu at one spanwise row, from Eq. (9)/Table 2 (Han's Eq. 4.9/Table 4.1).
//
// Re_j, Gc_Gj: the ROW's OWN local values, not an array mean -- the paper
// correlates "individual spanwise row jet Reynolds number" and the crossflow
// ratio immediately upstream of that row (see crossflow_to_jet_ratio_at_row
// below). Pr is the coolant's Prandtl number.
JetArrayImpingementResult jet_array_impingement_nu(
    const JetArrayCorrelationSet &set, double Re_j, double Gc_Gj, double Pr,
    double xn_d, double yn_d, double z_d);

// ---------------------------------------------------------------
// Crossflow-to-jet mass flux ratio (Florschuetz Eq. (8))
// ---------------------------------------------------------------
//
// A one-dimensional continuous-injection model (the paper's Eqs. 1-8,
// verified there against directly measured pressure-traverse data), reduced
// to its row-resolved closed form. Depends on (yn/d)(z/d) only -- NOT xn/d --
// which the paper states explicitly: "the flow distribution is independent
// of the streamwise hole spacing and hole pattern". See
// han_impingement.md's "The Gc/Gj closed form" section for the full
// derivation and why xn/d drops out.
//
// PRESSURE RANGE (#474). The model is incompressible (NASA CR-3373's
// conclusion 1); the data behind it were reduced compressibly, row by row.
// Against the measured zero-initial-crossflow distributions of NASA CR-3630
// Table D.1 (11 B-size geometries, row-10 channel P/P0 down to 0.72, P0 the
// jet plenum pressure), Gc/Gj rows 2-10 score bias -0.0%, RMS 3.4%, the same
// as the compressible network chain (-0.6%, 3.4%). Below P/P0 ~0.7 the two
// part by 4-11% (jet throat Mach 0.65-1) with no data to arbitrate: that is
// extrapolation. The A-size data the paper excluded for compressibility still
// met its HEAT-TRANSFER correlation within 16% (95% of 140 points) up to jet
// Mach ~1, so the range note is on the flow distribution, not on Nu.

// Gc/Gj at continuous streamwise position x/xn (x measured from the
// upstream end of the channel, in units of the streamwise hole spacing).
// C_D is the jet-plate discharge coefficient (FLORSCHUETZ_1981_DEFAULT_CD
// absent a measured value).
double crossflow_to_jet_ratio_at_x(double yn_d, double z_d, double C_D,
                                   double x_over_xn);

// Convenience form at discrete spanwise row `row`, 1-indexed counting from
// upstream, matching x = xn*(row - 1/2) -- how the paper itself applies
// Eq. (9)/Table 2, "Nusselt numbers resolved to one streamwise hole
// spacing". Row 1 always returns exactly 0 (Gc/Gj = 0 at the first row,
// Nu1's own definition), independent of geometry or C_D.
double crossflow_to_jet_ratio_at_row(double yn_d, double z_d, double C_D,
                                     int row);

// Reject a set that cannot be evaluated. Throws with a message naming the
// field. Unlike the validity ranges, these are hard errors: they are
// mistakes, not operating points.
// ---------------------------------------------------------------
// One spanwise row from NETWORK flows (#465)
// ---------------------------------------------------------------
//
// The generic core of a jet-plate row element: the row's own jet flow and the
// crossflow mass approaching it go in, the target-side coefficient and its
// derivatives with respect to BOTH flows come out. Which flows count as
// "approaching crossflow" is the caller's configuration (self-generated only,
// or with a bypass, #467); this function only applies Florschuetz's
// definitions:
//
//   n holes in parallel, Re_j = 4 m_jet / (n pi d mu)
//   Gc/Gj = (m_crossflow / m_jet) (pi/4) / ((yn/d)(z/d))
//   Nu_j  = Nu(Re_j, Gc/Gj, Pr)
//
// Gc is on the channel cross-section z * (n yn d), Gj on the hole area.
//
// THE CROSSFLOW COOLS TOO (#1624). Florschuetz's crossflow term, 1 - B (z/d
// Gc/Gj)^n, takes from the jets alone and was measured to Gc/Gj 0.8. Past
// that it fell to half the measured Nu (Gc/Gj 2-6) and below zero (from 1.6
// at 5/4/3), where the rigs keep the heat transfer of a channel flow. So the
// row blends the jets with that flow, a smooth channel of height z
// (nusselt_channel_gnielinski_and_derivative at Dh = 2 z, no fitted factor):
//
//   Nu = (max(Nu_j, 0)^p + Nu_c^p)^(1/p),   h = Nu k / d
//
// h is positive and continuous for every pair of flows. A row whose flow is
// reversed draws gas out of the channel and has no jets: Nu_j = 0.
struct JetRowGeometry {
  double d = 0.0;        // hole diameter [m]
  double xn_d = 0.0;     // streamwise pitch / d [-]
  double yn_d = 0.0;     // spanwise pitch / d [-]
  double z_d = 0.0;      // jet plate to target gap / d [-]
  double n_holes = 0.0;  // holes in the row [-]
};

struct JetRowHeatTransfer {
  double h = 0.0;      // target-side coefficient, jets and crossflow [W/(m^2 K)]
  double Nu = 0.0;     // h d / k [-]
  double Re_j = 0.0;   // per-hole jet Reynolds number [-]
  double Gc_Gj = 0.0;  // crossflow-to-jet mass velocity ratio [-]
  double dh_dm_jet = 0.0;        // [W/(m^2 K)/(kg/s)], includes Gc/Gj ~ 1/m_jet
  double dh_dm_crossflow = 0.0;  // [W/(m^2 K)/(kg/s)]
  // By the properties at fixed flows (#1631): the caller chains them to the
  // supply's temperature and composition.
  double dh_dmu = 0.0;  // [W/(m^2 K)/(Pa s)]
  double dh_dk = 0.0;   // [1/m]
  double dh_dPr = 0.0;  // [W/(m^2 K)]
  bool extrapolated = false;
  // Crossflow temperature influence factor (Florschuetz and Su 1985, see
  // impingement_eta_r) at c m_crossflow / m_jet, and its derivatives with
  // respect to both flows. A starved jet row is crossflow-controlled: eta_r
  // -> 1 as m_jet -> 0 and stays 1 reversed (flagged, past the data's Gc/Gj),
  // where the signed Gc_Gj above would give 0.
  double eta_r = 0.0;                 // [-]
  double deta_r_dm_jet = 0.0;         // [1/(kg/s)]
  double deta_r_dm_crossflow = 0.0;   // [1/(kg/s)]
  bool eta_r_extrapolated = false;
};

// (pi/4) / ((yn/d)(z/d)): Gc/Gj per unit m_crossflow/m_jet.
double jet_row_gc_gj_per_flow_ratio(double yn_d, double z_d);

// mu, k, Pr: coolant properties at the jet supply state. Gc_Gj reads 0 at
// exactly no jet flow, where the ratio is undefined.
JetRowHeatTransfer jet_row_heat_transfer(const JetArrayCorrelationSet &set,
                                         const JetRowGeometry &geom,
                                         double m_jet, double m_crossflow,
                                         double mu, double k, double Pr);

// p of the blend of jets and channel flow above. RMS error of Nu per row at
// Gc/Gj >= 0.5, NASA CR-3936 App. A (223 rows) / CR-3630 D.2 (187): p 2 14.7 /
// 21.2 %, 3 14.5 / 14.7, 4 15.9 / 13.5, 5 17.0 / 13.4, 6 17.6 / 13.5, 8 18.4 /
// 13.8, the larger of the two parts 19.5 / 14.4. Chosen on these rows: CR-3630
// is flat from 3 up, CR-3936 rises slowly from its best, 2.5 (13.9); below 3 the
// channel adds to jets that do not need it. Leaving out one geometry at a time
// scores as p = 4 does (14.9). Neither table fitted the jets or the channel;
// test_impingement_crossflow_channel_1624 holds the choice.
constexpr double JET_ROW_BLEND_EXPONENT = 4.0;

// ---------------------------------------------------------------
// Crossflow temperature influence factor eta_r (#467)
// ---------------------------------------------------------------
//
// Florschuetz and Su (1985), NASA CR-3936, Eq. (2.11) at a recovery factor
// of 1: eta_r = (T_ref,r - T_j)/(T_m,n - T_j), T_ref,r the target temperature
// for zero regional heat flux opposite row n, T_m,n the crossflow's
// mixed-mean total temperature approaching it. CR-3936 publishes no
// correlation for it; this closure is OURS, FITTED to its Appendix A
// (florschuetz_su_1985_cr3936.md, signed off 2026-10-23):
//
//   eta_r = X^n / (1 + X^n),   X = a (Gc/Gj) (z/d)^r
//
// least squares on all 39 inline tests (363 rows): RMSE 0.079 in eta_r;
// leave-one-geometry-out 0.083. 0 as Gc/Gj -> 0 (the jets dominate), 1 as
// Gc/Gj -> infinity (the crossflow does), monotonic between: the authors'
// own limits. Gc/Gj <= 0 gives 0; with n > 1 the value and slope are C1
// there. The source's eta_r > 1 (crossflow controlling the surface, 12% of
// points) is outside this bounded form, as are staggered arrays.
struct ImpingementEtaR {
  double eta = 0.0;           // [-]
  double deta_dGc_Gj = 0.0;   // [-]
  bool extrapolated = false;  // outside the inline data's envelope
};

constexpr double FLORSCHUETZ_SU_1985_ETA_A = 2.042;  // [-]
constexpr double FLORSCHUETZ_SU_1985_ETA_R = 1.073;  // exponent on z/d [-]
constexpr double FLORSCHUETZ_SU_1985_ETA_N = 1.368;  // [-]

// The inline data's envelope (Appendix A): geometry and crossflow ratio.
struct ImpingementEtaRRange {
  static constexpr double xn_d_min = 5.0, xn_d_max = 10.0;
  static constexpr double yn_d_min = 4.0, yn_d_max = 8.0;
  static constexpr double z_d_min = 1.0, z_d_max = 3.0;
  static constexpr double Gc_Gj_max = 4.44;
  static constexpr double rel_tol = 5.0e-3;  // as RibRange::rel_tol
};

ImpingementEtaR impingement_eta_r(double Gc_Gj, double xn_d, double yn_d,
                                  double z_d);

void validate_single_jet_set(const SingleJetImpingementSet &set);
void validate_jet_array_set(const JetArrayCorrelationSet &set);

}  // namespace cooling
}  // namespace combaero
