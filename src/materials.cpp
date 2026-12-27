#include "materials.h"
#include "input_validation.h"
#include "thermo.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace combaero::materials {

// -------------------------------------------------------------
// Helper Functions
// -------------------------------------------------------------

void validate_temperature(const std::string& material_name, double T, double T_min, double T_max) {
    if (!validation::is_finite_in_range(T, T_min, T_max)) {
        throw std::invalid_argument(
            "Temperature " + std::to_string(T) + " K is outside valid range [" +
            std::to_string(T_min) + ", " + std::to_string(T_max) + "] K for " + material_name
        );
    }
}

namespace {

// Non-owning view of one tabulated material's knots (shared between point
// lookup table_kd and exact piecewise-linear integration table_interval_integral
// so each table is defined once).
struct TableView {
    const double* T;
    const double* k;
    std::size_t n;
    double T_offset;  // 273.15 for deg C tables, 0.0 for K tables
};

// Linear interpolation in a manufacturer's k(T) table: exact at every
// printed point. t = T - T_offset must lie within the table (the callers
// validate T). Also returns the segment's slope dk/dt (#932): the analytic
// derivative of the interpolant, the left segment's at a printed point.
ConductivityAndSlope table_kd(const TableView& tbl, double T) {
    const double t = T - tbl.T_offset;
    for (std::size_t i = 1; i < tbl.n; ++i) {
        if (t <= tbl.T[i]) {
            const double w = (t - tbl.T[i - 1]) / (tbl.T[i] - tbl.T[i - 1]);
            return {tbl.k[i - 1] + w * (tbl.k[i] - tbl.k[i - 1]),
                    (tbl.k[i] - tbl.k[i - 1]) / (tbl.T[i] - tbl.T[i - 1])};
        }
    }
    return {tbl.k[tbl.n - 1], 0.0};
}

struct TableIntegralResult {
    double integral;
    int pieces;
    double single_slope;
};

// Exact integral of a piecewise-linear table over [T_lo, T_hi] (inside the
// table's domain). Sums positive trapezoid areas directly on [T_lo, T_hi] so
// nearby endpoints never cancel against T[0].
TableIntegralResult table_interval_integral(const TableView& tbl, double T_lo, double T_hi) {
    if (!(T_hi > T_lo)) {
        return {0.0, 0, 0.0};
    }
    const double t_lo = T_lo - tbl.T_offset;
    const double t_hi = T_hi - tbl.T_offset;
    double sum = 0.0;
    int pieces = 0;
    double last_slope = 0.0;
    for (std::size_t i = 1; i < tbl.n; ++i) {
        if (tbl.T[i] <= t_lo) {
            continue;
        }
        if (tbl.T[i - 1] >= t_hi) {
            break;
        }
        const double u = std::max(t_lo, tbl.T[i - 1]);
        const double v = std::min(t_hi, tbl.T[i]);
        const double dt_seg = tbl.T[i] - tbl.T[i - 1];
        const double dk_seg = tbl.k[i] - tbl.k[i - 1];
        const double ku = tbl.k[i - 1] + ((u - tbl.T[i - 1]) / dt_seg) * dk_seg;
        const double kv = tbl.k[i - 1] + ((v - tbl.T[i - 1]) / dt_seg) * dk_seg;
        sum += 0.5 * (ku + kv) * (v - u);
        ++pieces;
        last_slope = dk_seg / dt_seg;
    }
    return {sum, pieces, last_slope};
}

// -------------------------------------------------------------
// Tabulated material data (defined once, read by kd_* and mean integral)
// -------------------------------------------------------------

// HAYNES 230 brochure H-3000O (2021), Physical Properties: k = alpha cp
// rho from its diffusivity and specific-heat columns, rho = 8970 kg/m3
// (#881). The 800 C row is skipped: its specific heat prints 5595 J/kg C
// (574 at 700 C, 609 at 900 C), a misprint. The step from 600 to 700 C
// follows the specific heat (486 -> 574); Gen3 CSP measures the same step.
// The brochure's own conductivity column (8.4 + 0.020 T_C, shipped until
// #881) is 13% above this product at 500 C and outside Gen3 CSP's band.
constexpr std::array<double, 10> kHaynes230TC = {25.0, 100.0, 200.0, 300.0, 400.0,
                                                 500.0, 600.0, 700.0, 900.0, 1000.0};
constexpr std::array<double, 10> kHaynes230K = {8.62, 10.07, 11.67, 13.22, 14.89,
                                                16.33, 18.27, 22.14, 24.25, 26.68};
constexpr TableView kHaynes230Table{kHaynes230TC.data(), kHaynes230K.data(),
                                    kHaynes230TC.size(), 273.15};

// Combustor liner / transition-piece alloys: the manufacturers' Physical
// Properties tables, metric column, interpolated linearly. "RT" is taken
// as 25 C. Brochures accessed 2026-10-29 (sources.yaml).

// HASTELLOY X brochure (25-900 C; its metric rows jump from 200 to 600 C),
// with 400 C and 1000 C from the manufacturer's data sheet "sheet, tested
// at 760 C": 16.9 W/m K at 400 C (its "390 F" label repeats the 200 C
// row above; its 117 Btu-in/ft2-h-F is 16.9 W/m K, and the brochure's
// British column interpolates to 117 at 752 F) and 28.7 at 1000 C.
// Where both print a value they agree within 0.1.
constexpr std::array<double, 12> kHastelloyXTC = {25.0, 100.0, 200.0, 400.0, 600.0, 650.0,
                                                  700.0, 750.0, 800.0, 850.0, 900.0, 1000.0};
constexpr std::array<double, 12> kHastelloyXK = {9.2, 11.2, 14.1, 16.9, 20.9, 21.9,
                                                 22.8, 23.8, 24.7, 25.7, 26.7, 28.7};
constexpr TableView kHastelloyXTable{kHastelloyXTC.data(), kHastelloyXK.data(),
                                     kHastelloyXTC.size(), 273.15};

constexpr std::array<double, 11> kHaynes188TC = {25.0, 100.0, 200.0, 300.0, 400.0, 500.0,
                                                 600.0, 700.0, 800.0, 900.0, 1000.0};
constexpr std::array<double, 11> kHaynes188K = {10.4, 12.2, 14.3, 15.9, 17.5, 19.3,
                                                21.1, 23.0, 24.8, 25.5, 27.6};
constexpr TableView kHaynes188Table{kHaynes188TC.data(), kHaynes188K.data(),
                                    kHaynes188TC.size(), 273.15};

constexpr std::array<double, 11> kHaynes263TC = {25.0, 100.0, 200.0, 300.0, 400.0, 500.0,
                                                 600.0, 700.0, 800.0, 900.0, 1000.0};
constexpr std::array<double, 11> kHaynes263K = {11.7, 13.0, 14.7, 16.3, 18.0, 19.7,
                                                21.4, 23.0, 24.7, 26.8, 28.5};
constexpr TableView kHaynes263Table{kHaynes263TC.data(), kHaynes263K.data(),
                                    kHaynes263TC.size(), 273.15};

// HAYNES 25 (L-605) brochure, Haynes International.
constexpr std::array<double, 11> kHaynes25TC = {25.0, 100.0, 200.0, 300.0, 400.0, 500.0,
                                                600.0, 700.0, 800.0, 900.0, 1000.0};
constexpr std::array<double, 11> kHaynes25K = {10.5, 12.0, 14.0, 15.9, 17.7, 19.5,
                                               21.2, 22.9, 24.5, 26.0, 27.5};
constexpr TableView kHaynes25Table{kHaynes25TC.data(), kHaynes25K.data(),
                                   kHaynes25TC.size(), 273.15};

// INCONEL alloy 625, Special Metals, Table 3 (Battelle measurements,
// annealed 2100 F / 1 h); the 1093 C row prints no conductivity. Gen3 CSP
// measures 14% more at 260-580 C (its diffusivity is 22-40% higher, its
// specific heat lower) and 25% more at 620-700 C, where its specific heat
// steps up as the alloy ages. Kept until a third source settles it (#881).
constexpr std::array<double, 15> kInconel625TC = {-157.0, -129.0, -73.0, -18.0, 21.0,
                                                  38.0, 93.0, 204.0, 316.0, 427.0,
                                                  538.0, 649.0, 760.0, 871.0, 982.0};
constexpr std::array<double, 15> kInconel625K = {7.2, 7.5, 8.4, 9.2, 9.8,
                                                 10.1, 10.8, 12.5, 14.1, 15.7,
                                                 17.5, 19.0, 20.8, 22.8, 25.2};
constexpr TableView kInconel625Table{kInconel625TC.data(), kInconel625K.data(),
                                     kInconel625TC.size(), 273.15};

// Virgamet data page for Alloy N75 / 2.4951; the 20 C value equals
// the Special Metals NIMONIC 75 sheet (11.7), which prints no other.
constexpr std::array<double, 7> kNimonic75TC = {20.0, 400.0, 600.0, 700.0, 800.0, 900.0, 1000.0};
constexpr std::array<double, 7> kNimonic75K = {11.7, 18.6, 22.7, 24.7, 26.5, 28.4, 30.1};
constexpr TableView kNimonic75Table{kNimonic75TC.data(), kNimonic75K.data(),
                                    kNimonic75TC.size(), 273.15};

// High-purity copper, NSRDS-NBS 8 (Powell, Ho & Liley 1966) Table 2b;
// printed in W/(cm K), x100 here; the extrapolated 1300 K value is not used.
constexpr std::array<double, 16> kCopperTK = {100.0, 150.0, 200.0, 250.0, 273.0, 300.0,
                                              350.0, 400.0, 500.0, 600.0, 700.0, 800.0,
                                              900.0, 1000.0, 1100.0, 1200.0};
constexpr std::array<double, 16> kCopperK = {483.0, 428.0, 413.0, 404.0, 401.0, 398.0,
                                             394.0, 392.0, 388.0, 383.0, 377.0, 371.0,
                                             364.0, 357.0, 350.0, 342.0};
constexpr TableView kCopperTable{kCopperTK.data(), kCopperK.data(), kCopperTK.size(), 0.0};

// Al2O3 99.5% pure, 98% dense, polycrystalline: NSRDS-NBS 8 Table 14;
// printed in W/(cm K), x100 here; the extrapolated 2100 K value is not used.
constexpr std::array<double, 24> kAluminaTK = {100.0, 150.0, 200.0, 250.0, 273.0, 300.0,
                                               350.0, 400.0, 500.0, 600.0, 700.0, 800.0,
                                               900.0, 1000.0, 1100.0, 1200.0, 1300.0, 1400.0,
                                               1500.0, 1600.0, 1700.0, 1800.0, 1900.0, 2000.0};
constexpr std::array<double, 24> kAluminaK = {133.0, 77.0, 55.0, 43.4, 39.7, 36.0,
                                              30.7, 26.4, 20.2, 15.8, 12.6, 10.4,
                                              8.9, 7.85, 7.1, 6.55, 6.13, 5.85,
                                              5.66, 5.56, 5.54, 5.59, 5.74, 6.0};
constexpr TableView kAluminaTable{kAluminaTK.data(), kAluminaK.data(), kAluminaTK.size(), 0.0};

// Edelstahlwerke Suedwestfalen 1.4923 data sheet: 24 W/m K at 20 C and
// 29 at 650 C, the only two values it prints; linear between them.
constexpr std::array<double, 2> kX22CrMoV121TC = {20.0, 650.0};
constexpr std::array<double, 2> kX22CrMoV121K = {24.0, 29.0};
constexpr TableView kX22CrMoV121Table{kX22CrMoV121TC.data(), kX22CrMoV121K.data(),
                                      kX22CrMoV121TC.size(), 273.15};

// Georgia Tech Gen3 CSP database, SS316 measured k (laser-flash alpha
// times cp times a constant rho), 95% band 0.9 W/m K at 260 C to 2.7 at
// 820 C (#881). The quadratic shipped before (unsourced) lay inside the
// band at every point but ran to 1200 K, past the data.
constexpr std::array<double, 15> kSS316TC = {260.0, 300.0, 340.0, 380.0, 420.0,
                                             460.0, 500.0, 540.0, 580.0, 620.0,
                                             660.0, 700.0, 740.0, 780.0, 820.0};
constexpr std::array<double, 15> kSS316K = {17.83, 18.32, 18.90, 19.37, 19.83,
                                            20.33, 20.78, 21.16, 21.78, 22.50,
                                            22.79, 22.97, 22.87, 22.90, 23.12};
constexpr TableView kSS316Table{kSS316TC.data(), kSS316K.data(), kSS316TC.size(), 273.15};

// Georgia Tech Gen3 CSP database, SS310 measured k, 95% band 0.8 W/m K
// at 260 C to 2.5 at 800 C (#881). Not joined to NIST's cryogenic fit
// (11.6 at 300 K): this data's trend runs back to about 13.7 there, so
// the two are different samples, and the gap is not bridged.
constexpr std::array<double, 15> kSS310TC = {260.0, 300.0, 340.0, 380.0, 420.0,
                                             460.0, 500.0, 540.0, 580.0, 620.0,
                                             660.0, 700.0, 740.0, 780.0, 800.0};
constexpr std::array<double, 15> kSS310K = {17.13, 17.72, 18.31, 18.91, 19.47,
                                            20.04, 20.55, 21.11, 22.08, 23.08,
                                            23.58, 24.13, 24.55, 24.83, 25.12};
constexpr TableView kSS310Table{kSS310TC.data(), kSS310K.data(), kSS310TC.size(), 273.15};

// Ho & Chu 1977, CINDAS Report 45 (DTIC ADA129160), Table 2, AISI 304:
// recommended values, uncertainty about +-5% (+-15% at and above melting),
// from twenty 304 and seven 304L data sets ("virtually the same"). The
// rows from 200 K to 1672 K, the lower end of the printed melting range
// (1672-1727 K); the liquid rows are not used. Cross-checks (PR record):
// NIST's cryogenic fit -2.0% to +2.8% at 200-300 K, the Cleveland-Cliffs
// 304/304L bulletin +0.2% at 100 C and -3.7% at 500 C.
constexpr std::array<double, 20> kSS304TK = {200.0, 250.0, 273.0, 293.0, 300.0,
                                             350.0, 400.0, 500.0, 600.0, 700.0,
                                             800.0, 900.0, 1000.0, 1100.0, 1200.0,
                                             1300.0, 1400.0, 1500.0, 1600.0, 1672.0};
constexpr std::array<double, 20> kSS304K = {12.89, 13.90, 14.39, 14.76, 14.89,
                                            15.79, 16.61, 18.28, 19.77, 21.21,
                                            22.59, 23.99, 25.33, 26.58, 27.81,
                                            29.18, 30.34, 31.55, 32.70, 33.53};
constexpr TableView kSS304Table{kSS304TK.data(), kSS304K.data(), kSS304TK.size(), 0.0};

const TableView* material_table(const std::string& name) {
    static const std::map<std::string, const TableView*> tables = {
        {"haynes230", &kHaynes230Table},
        {"hastelloy_x", &kHastelloyXTable},
        {"haynes188", &kHaynes188Table},
        {"haynes263", &kHaynes263Table},
        {"haynes25", &kHaynes25Table},
        {"inconel625", &kInconel625Table},
        {"nimonic75", &kNimonic75Table},
        {"copper", &kCopperTable},
        {"alumina", &kAluminaTable},
        {"x22crmov12_1", &kX22CrMoV121Table},
        {"ss316", &kSS316Table},
        {"ss310", &kSS310Table},
        {"ss304", &kSS304Table},
    };
    const auto it = tables.find(name);
    return it == tables.end() ? nullptr : it->second;
}

} // namespace

// -------------------------------------------------------------
// Superalloys
// -------------------------------------------------------------

static ConductivityAndSlope kd_inconel718(double T) {
    constexpr double T_min = 300.0;
    constexpr double T_max = 1200.0;
    validate_temperature("Inconel 718", T, T_min, T_max);

    double T_C = T - 273.15;
    return {11.4 + 0.0146 * T_C, 0.0146};
}

double k_inconel718(double T) {
    return kd_inconel718(T).k;
}

static ConductivityAndSlope kd_haynes230(double T) {
    validate_temperature("Haynes 230", T, 25.0 + 273.15, 1000.0 + 273.15);
    return table_kd(kHaynes230Table, T);
}

double k_haynes230(double T) {
    return kd_haynes230(T).k;
}

static ConductivityAndSlope kd_hastelloy_x(double T) {
    validate_temperature("Hastelloy X", T, 300.0, 1273.15);
    return table_kd(kHastelloyXTable, T);
}

double k_hastelloy_x(double T) {
    return kd_hastelloy_x(T).k;
}

static ConductivityAndSlope kd_haynes188(double T) {
    validate_temperature("Haynes 188", T, 300.0, 1273.15);
    return table_kd(kHaynes188Table, T);
}

double k_haynes188(double T) {
    return kd_haynes188(T).k;
}

static ConductivityAndSlope kd_haynes263(double T) {
    validate_temperature("Haynes 263", T, 300.0, 1273.15);
    return table_kd(kHaynes263Table, T);
}

double k_haynes263(double T) {
    return kd_haynes263(T).k;
}

// -------------------------------------------------------------
// Further alloys, copper and alumina (#761): tables interpolated linearly
// -------------------------------------------------------------

static ConductivityAndSlope kd_haynes25(double T) {
    validate_temperature("Haynes 25", T, 25.0 + 273.15, 1000.0 + 273.15);
    return table_kd(kHaynes25Table, T);
}

double k_haynes25(double T) {
    return kd_haynes25(T).k;
}

static ConductivityAndSlope kd_inconel625(double T) {
    validate_temperature("Inconel 625", T, -157.0 + 273.15, 982.0 + 273.15);
    return table_kd(kInconel625Table, T);
}

double k_inconel625(double T) {
    return kd_inconel625(T).k;
}

static ConductivityAndSlope kd_nimonic75(double T) {
    validate_temperature("Nimonic 75", T, 20.0 + 273.15, 1000.0 + 273.15);
    return table_kd(kNimonic75Table, T);
}

double k_nimonic75(double T) {
    return kd_nimonic75(T).k;
}

static ConductivityAndSlope kd_copper(double T) {
    validate_temperature("Copper", T, 100.0, 1200.0);
    return table_kd(kCopperTable, T);
}

double k_copper(double T) {
    return kd_copper(T).k;
}

static ConductivityAndSlope kd_alumina(double T) {
    validate_temperature("Alumina", T, 100.0, 2000.0);
    return table_kd(kAluminaTable, T);
}

double k_alumina(double T) {
    return kd_alumina(T).k;
}

static ConductivityAndSlope kd_x22crmov12_1(double T) {
    validate_temperature("X22CrMoV12-1 (1.4923)", T, 20.0 + 273.15, 650.0 + 273.15);
    return table_kd(kX22CrMoV121Table, T);
}

double k_x22crmov12_1(double T) {
    return kd_x22crmov12_1(T).k;
}

// -------------------------------------------------------------
// Bond coat
// -------------------------------------------------------------

static ConductivityAndSlope kd_bondcoat_nicocraly(double T) {
    // Zhu & Miller 1999, NASA/TM-1999-209069, Fig. 2 (literature values):
    // k = 6.729572 + 0.02344 T_C, the line drawn over about 575-1100 C.
    validate_temperature("NiCoCrAlY bond coat", T, 848.15, 1373.15);
    return {6.729572 + 0.02344 * (T - 273.15), 0.02344};
}

double k_bondcoat_nicocraly(double T) {
    return kd_bondcoat_nicocraly(T).k;
}

// -------------------------------------------------------------
// Structural Alloys
// -------------------------------------------------------------

static ConductivityAndSlope kd_stainless_steel_316(double T) {
    validate_temperature("Stainless Steel 316", T, 260.0 + 273.15, 820.0 + 273.15);
    return table_kd(kSS316Table, T);
}

double k_stainless_steel_316(double T) {
    return kd_stainless_steel_316(T).k;
}

static ConductivityAndSlope kd_stainless_steel_310(double T) {
    validate_temperature("Stainless Steel 310", T, 260.0 + 273.15, 800.0 + 273.15);
    return table_kd(kSS310Table, T);
}

double k_stainless_steel_310(double T) {
    return kd_stainless_steel_310(T).k;
}

static ConductivityAndSlope kd_stainless_steel_304(double T) {
    validate_temperature("Stainless Steel 304", T, 200.0, 1672.0);
    return table_kd(kSS304Table, T);
}

double k_stainless_steel_304(double T) {
    return kd_stainless_steel_304(T).k;
}

// -------------------------------------------------------------
// Thermal Barrier Coatings
// -------------------------------------------------------------

double k_tbc_ysz(double T, double hours, bool is_ebpvd) {
    if (!validation::is_finite_in_range(T, YSZ_T_MIN, YSZ_T_MAX)) {
        throw std::invalid_argument("k_tbc_ysz: Temperature must be in range [300, 1700] K, got " + std::to_string(T));
    }
    if (std::isnan(hours)) {
        throw std::invalid_argument("k_tbc_ysz: hours must not be NaN");
    }

    if (is_ebpvd) {
        // EB-PVD (columnar): as-deposited only, an uncited legacy fit kept until
        // a public source is held (sources.yaml wanted list). Zhu & Miller's
        // kinetics below are for plasma-sprayed coatings and are not applied.
        return 1.5 + 0.0002 * (T - 273.15);
    }

    // Plasma-sprayed ZrO2-8wt%Y2O3 (Zhu & Miller 2000, NASA/TM-2000-210237).
    // As sprayed about 1 W/m K, flat in T (p. 6); sintering raises it as
    //   (k - k0)/(k_inf - k0) = A exp(-Q / R T) [1 - exp(-t / tau)],
    //   tau = tau0 exp(Q_tau / R T)  [s],
    // their Eq. 1 (p. 7) for the overall conductivity under a 64 W/cm^2
    // gradient at surface temperature T: an effective through-thickness value.
    // Fidelity on their Fig. 4 at 32 h: on the 1320 C curve, +2% at 1100 C
    // and +3% at 990 C (the printed A, Q give too weak a T dependence; the
    // paper's own curves are not least-squares fits either). Kept as printed.
    if (!(hours > 0.0)) {
        return YSZ_APS_K0;
    }
    const double RT = thermo::R_GAS * T;
    const double tau_s = YSZ_ZHU_TAU0_S * std::exp(YSZ_ZHU_Q_TAU / RT);
    const double reach = YSZ_ZHU_A * std::exp(-YSZ_ZHU_Q / RT);
    const double progress = reach * (1.0 - std::exp(-hours * 3600.0 / tau_s));
    return YSZ_APS_K0 + (YSZ_APS_K_INF - YSZ_APS_K0) * progress;
}

// -------------------------------------------------------------
// Material Database
// -------------------------------------------------------------

// No held source prints this material's solidus (#882).
constexpr double NO_SOLIDUS = std::numeric_limits<double>::quiet_NaN();

static const std::map<std::string, ThermalMaterial> material_database = {
    {"inconel718", {
        "inconel718",
        kd_inconel718,
        300.0, 1200.0,
        "Haynes International, Special Metals Corporation",
        "Ni-based superalloy, common in turbine applications",
        1260.0 + 273.15,
        "INCONEL alloy 718 (Special Metals) Table 2, melting range 1260-1336 C",
        false
    }},
    {"haynes230", {
        "haynes230",
        kd_haynes230,
        25.0 + 273.15, 1000.0 + 273.15,
        "HAYNES 230 brochure H-3000O (Haynes International, 2021): alpha * cp * rho, 25-1000 C",
        "Ni-Cr-W-Mo alloy; table to 1000 C",
        1301.0 + 273.15,
        "HAYNES 230 brochure H-3000O, melting 1301-1371 C",
        false
    }},
    {"hastelloy_x", {
        "hastelloy_x",
        kd_hastelloy_x,
        300.0, 1273.15,
        "HASTELLOY X brochure + data sheet (Haynes International), table to 1000 C",
        "Ni-Cr-Fe-Mo combustor liner alloy",
        1260.0 + 273.15,
        "HASTELLOY X brochure, melting range 1260-1355 C",
        false
    }},
    {"haynes188", {
        "haynes188",
        kd_haynes188,
        300.0, 1273.15,
        "HAYNES 188 alloy brochure (Haynes International), table to 1000 C",
        "Co-Ni-Cr-W liner / transition-piece alloy",
        1315.0 + 273.15,
        "HAYNES 188 brochure, melting 1315-1410 C",
        false
    }},
    {"haynes263", {
        "haynes263",
        kd_haynes263,
        300.0, 1273.15,
        "HAYNES 263 alloy brochure (Haynes International), table to 1000 C",
        "Ni-Co-Cr-Mo age-hardenable liner / transition-piece alloy",
        1300.0 + 273.15,
        "HAYNES 263 brochure, melting range 1300-1355 C",
        false
    }},
    {"haynes25", {
        "haynes25",
        kd_haynes25,
        25.0 + 273.15, 1000.0 + 273.15,
        "HAYNES 25 alloy brochure (Haynes International), table to 1000 C",
        "Co-Cr-W-Ni (L-605) combustor / turbine alloy",
        1330.0 + 273.15,
        "HAYNES 25 brochure, melting range 1330-1410 C",
        false
    }},
    {"inconel625", {
        "inconel625",
        kd_inconel625,
        -157.0 + 273.15, 982.0 + 273.15,
        "INCONEL alloy 625 (Special Metals) Table 3, -157 to 982 C",
        "Ni-Cr-Mo-Nb liner / duct / bellows alloy",
        1290.0 + 273.15,
        "INCONEL alloy 625 (Special Metals) Table 2, melting range 1290-1350 C",
        false
    }},
    {"nimonic75", {
        "nimonic75",
        kd_nimonic75,
        20.0 + 273.15, 1000.0 + 273.15,
        "Virgamet Alloy N75 data page; 20 C value = Special Metals sheet",
        "Ni-Cr-Ti liner / sheet alloy",
        1340.0 + 273.15,
        "NIMONIC alloy 75 (Special Metals SMC-058), melting range 1340-1380 C",
        false
    }},
    {"copper", {
        "copper",
        kd_copper,
        100.0, 1200.0,
        "NSRDS-NBS 8 (Powell, Ho & Liley 1966) Table 2b",
        "High-purity copper; alloyed or cold-worked copper conducts less",
        1083.0 + 273.15,
        "ASM Handbook Vol. 2 (1990), C10100/C10200: solidus 1083 C",
        false
    }},
    {"alumina", {
        "alumina",
        kd_alumina,
        100.0, 2000.0,
        "NSRDS-NBS 8 (Powell, Ho & Liley 1966) Table 14",
        "Dense polycrystalline Al2O3 (sheaths, insulators); porous grades conduct less",
        NO_SOLIDUS,
        "",
        true
    }},
    {"x22crmov12_1", {
        "x22crmov12_1",
        kd_x22crmov12_1,
        20.0 + 273.15, 650.0 + 273.15,
        "Edelstahlwerke Suedwestfalen 1.4923 data sheet (20 and 650 C)",
        "12% Cr martensitic steel (steam turbine casings, bolts)",
        NO_SOLIDUS,
        "",
        false
    }},
    {"nicocraly", {
        "nicocraly",
        kd_bondcoat_nicocraly,
        848.15, 1373.15,
        "Zhu & Miller 1999, NASA/TM-1999-209069 Fig. 2 (literature values)",
        "NiCoCrAlY TBC bond coat; fit drawn over 575-1100 C only",
        NO_SOLIDUS,
        "",
        false
    }},
    {"ss316", {
        "ss316",
        kd_stainless_steel_316,
        260.0 + 273.15, 820.0 + 273.15,
        "Georgia Tech Gen3 CSP database, measured 260-820 C",
        "Austenitic stainless steel, corrosion resistant",
        NO_SOLIDUS,
        "",
        false
    }},
    {"ss310", {
        "ss310",
        kd_stainless_steel_310,
        260.0 + 273.15, 800.0 + 273.15,
        "Georgia Tech Gen3 CSP database, measured 260-800 C",
        "Austenitic 25Cr-20Ni heat-resisting stainless steel (cascade vanes, furnace parts)",
        (2470.0 - 32.0) / 1.8 + 273.15,
        "Rolled Alloys 310 data sheet, melting range 2470-2555 F",
        false
    }},
    {"ss304", {
        "ss304",
        kd_stainless_steel_304,
        200.0, 1672.0,
        "Ho & Chu 1977, CINDAS Report 45 (DTIC ADA129160) Table 2, 200-1672 K",
        "Austenitic 18-8 stainless steel (304 and 304L); recommended values, +-5%",
        1672.0,
        "CINDAS Report 45 Table 2, melting range 1672-1727 K (Cleveland-Cliffs 304/304L bulletin: 1399-1454 C)",
        false
    }},
    {"ysz", {
        "ysz",
        // Default: as sprayed (hours = 0), k = YSZ_APS_K0 flat in T.
        [](double T) { return ConductivityAndSlope{k_tbc_ysz(T, 0.0), 0.0}; },
        300.0, 1700.0,
        "Zhu & Miller 2000, NASA/TM-2000-210237 (plasma-sprayed, as sprayed)",
        "7-8 wt% Y2O3 stabilized zirconia, thermal barrier coating",
        NO_SOLIDUS,
        "",
        true
    }}
};

const ThermalMaterial& get_material(const std::string& name) {
    auto it = material_database.find(name);
    if (it == material_database.end()) {
        throw std::invalid_argument("Material '" + name + "' not found in database");
    }
    return it->second;
}

namespace {

// k at the end of the data and the end slope dk/dT there, from a one-sided
// difference inside the range: exact on a table's end segment (every
// segment is longer than h), the tangent to O(h) on a fitted polynomial.
struct DataEnd {
    double T;
    double k;
    double slope;
};

DataEnd data_end(const ThermalMaterial& mat, bool below) {
    constexpr double h = 1e-2;
    const double T_end = below ? mat.T_min : mat.T_max;
    const double T_in = below ? mat.T_min + h : mat.T_max - h;
    const double k_end = mat.kd_func(T_end).k;
    return {T_end, k_end, (k_end - mat.kd_func(T_in).k) / (T_end - T_in)};
}

} // namespace

double envelope_T_min(const ThermalMaterial& mat) {
    return mat.T_min < ENVELOPE_T_LOW ? mat.T_min : ENVELOPE_T_LOW;
}

double envelope_T_max(const ThermalMaterial& mat) {
    if (mat.hot_cap_at_data_end) {
        return mat.T_max;
    }
    const double cap = std::isfinite(mat.T_solidus) ? mat.T_solidus : GENERIC_METAL_SOLIDUS;
    return cap > mat.T_max ? cap : mat.T_max;
}

bool material_in_range(const std::string& name, double T) {
    const auto& mat = get_material(name);
    validation::require_finite(T, "material_in_range: T must be finite");
    return T >= mat.T_min && T <= mat.T_max;
}

ConductivityAndSlope material_conductivity_and_slope(const std::string& name, double T,
                                                     bool extrapolate) {
    const auto& mat = get_material(name);
    // NaN would fail both range tests below and come out as the clamped end
    // value (#769): refuse a non-finite T on every path.
    validation::require_finite(T, "material_conductivity: T must be finite");
    if (T >= mat.T_min && T <= mat.T_max) {
        return mat.kd_func(T);
    }
    if (!(T > 0.0)) {
        throw std::invalid_argument("material_conductivity: T must be > 0 K for " + name +
                                 ", got " + std::to_string(T));
    }
    const bool below = T < mat.T_min;
    const DataEnd end = data_end(mat, below);
    double k = 0.0;
    double dk_dT = 0.0;
    if (extrapolate) {
        // The linear continuation of the end slope (opt-in, unbounded).
        k = end.k + end.slope * (T - end.T);
        dk_dT = end.slope;
    } else {
        // The envelope (#882): the end slope ramped linearly to 0 over
        // ENVELOPE_FADE, then flat; held beyond the envelope's ends.
        const double T_edge = below ? envelope_T_min(mat) : envelope_T_max(mat);
        const bool held = below ? !(T > T_edge) : !(T < T_edge);
        const double T_c = below ? (T > T_edge ? T : T_edge) : (T < T_edge ? T : T_edge);
        const double d = below ? end.T - T_c : T_c - end.T;  // >= 0, into the envelope
        const double w = ENVELOPE_FADE;
        const double reach = d < w ? d - d * d / (2.0 * w) : 0.5 * w;
        k = end.k + (below ? -end.slope : end.slope) * reach;
        // dk/dT = slope (1 - d/w) inside the fade on either side (dd/dT is
        // -1 below, +1 above), 0 once flat or held.
        dk_dT = (d < w && !held) ? end.slope * (1.0 - d / w) : 0.0;
    }
    if (!(k > 0.0)) {
        throw std::invalid_argument("material_conductivity: continuing " + name + " to " +
                                 std::to_string(T) + " K gives k = " + std::to_string(k) +
                                 " W/(m*K) <= 0");
    }
    return {k, dk_dT};
}

double material_conductivity(const std::string& name, double T, bool extrapolate) {
    return material_conductivity_and_slope(name, T, extrapolate).k;
}

namespace {

// Mean of the #882 quadratic fade k(d) = k_end + signed_slope * (d - d^2/(2w))
// over [d_lo, d_hi] inside [0, w]: cancels (d_hi - d_lo) algebraically.
double fade_mean(double k_end, double signed_slope, double d_lo, double d_hi) {
    return k_end +
           signed_slope * (0.5 * (d_lo + d_hi) -
                           (d_lo * d_lo + d_lo * d_hi + d_hi * d_hi) / (6.0 * ENVELOPE_FADE));
}

} // namespace

ConductivityMeanAndDerivatives material_conductivity_mean(const std::string& name,
                                                          double T1, double T2,
                                                          bool extrapolate) {
    const auto& mat = get_material(name);
    validation::require_finite(T1, "material_conductivity_mean: T1 must be finite");
    validation::require_finite(T2, "material_conductivity_mean: T2 must be finite");
    if (!(T1 > 0.0)) {
        throw std::invalid_argument("material_conductivity_mean: T1 must be > 0 K for " + name +
                                    ", got " + std::to_string(T1));
    }
    if (!(T2 > 0.0)) {
        throw std::invalid_argument("material_conductivity_mean: T2 must be > 0 K for " + name +
                                    ", got " + std::to_string(T2));
    }

    // Validates both endpoints (including k > 0 refusal on continuation).
    const ConductivityAndSlope kd1 = material_conductivity_and_slope(name, T1, extrapolate);
    const ConductivityAndSlope kd2 = material_conductivity_and_slope(name, T2, extrapolate);
    if (T1 == T2) {
        return {kd1.k, 0.5 * kd1.dk_dT, 0.5 * kd1.dk_dT};
    }

    const bool swapped = T1 > T2;
    const double Ta = swapped ? T2 : T1;
    const double Tb = swapped ? T1 : T2;
    const double ka = swapped ? kd2.k : kd1.k;
    const double kb = swapped ? kd1.k : kd2.k;
    const double dT = Tb - Ta;

    auto pack = [swapped](double km, double d_a, double d_b) {
        return swapped ? ConductivityMeanAndDerivatives{km, d_b, d_a}
                       : ConductivityMeanAndDerivatives{km, d_a, d_b};
    };

    const TableView* tbl = material_table(name);

    // Single-piece exact closed forms (no division by dT, full precision as Ta -> Tb).
    if (Tb <= mat.T_min) {
        const DataEnd end = data_end(mat, true);
        if (extrapolate) {
            return pack(0.5 * (ka + kb), 0.5 * end.slope, 0.5 * end.slope);
        }
        const double T_fade = std::max(envelope_T_min(mat), mat.T_min - ENVELOPE_FADE);
        if (Tb <= T_fade) {
            return pack(ka, 0.0, 0.0);
        }
        if (Ta >= T_fade) {
            const double d_hi = mat.T_min - Ta;
            const double d_lo = mat.T_min - Tb;
            const double km = fade_mean(end.k, -end.slope, d_lo, d_hi);
            const double d_a = end.slope * (0.5 - (2.0 * d_hi + d_lo) / (6.0 * ENVELOPE_FADE));
            const double d_b = end.slope * (0.5 - (d_hi + 2.0 * d_lo) / (6.0 * ENVELOPE_FADE));
            return pack(km, d_a, d_b);
        }
    } else if (Ta >= mat.T_max) {
        const DataEnd end = data_end(mat, false);
        if (extrapolate) {
            return pack(0.5 * (ka + kb), 0.5 * end.slope, 0.5 * end.slope);
        }
        const double T_fade = std::min(envelope_T_max(mat), mat.T_max + ENVELOPE_FADE);
        if (Ta >= T_fade) {
            return pack(ka, 0.0, 0.0);
        }
        if (Tb <= T_fade) {
            const double d_lo = Ta - mat.T_max;
            const double d_hi = Tb - mat.T_max;
            const double km = fade_mean(end.k, end.slope, d_lo, d_hi);
            const double d_a = end.slope * (0.5 - (2.0 * d_lo + d_hi) / (6.0 * ENVELOPE_FADE));
            const double d_b = end.slope * (0.5 - (d_lo + 2.0 * d_hi) / (6.0 * ENVELOPE_FADE));
            return pack(km, d_a, d_b);
        }
    } else if (Ta >= mat.T_min && Tb <= mat.T_max) {
        if (tbl == nullptr) {
            // Analytic linear/constant material on [T_min, T_max].
            const double s = swapped ? kd2.dk_dT : kd1.dk_dT;
            return pack(0.5 * (ka + kb), 0.5 * s, 0.5 * s);
        }
        const TableIntegralResult tr = table_interval_integral(*tbl, Ta, Tb);
        if (tr.pieces == 1) {
            return pack(0.5 * (ka + kb), 0.5 * tr.single_slope, 0.5 * tr.single_slope);
        }
        const double km = tr.integral / dT;
        return pack(km, (km - ka) / dT, (kb - km) / dT);
    }

    // Multi-region span: sum exact integrals over below-range, in-range, and above-range.
    double total = 0.0;

    // 1. Below T_min: [Ta, min(Tb, T_min)]
    if (Ta < mat.T_min) {
        const double u = Ta;
        const double v = std::min(Tb, mat.T_min);
        const DataEnd end = data_end(mat, true);
        if (extrapolate) {
            const double ku = end.k + end.slope * (u - end.T);
            const double kv = end.k + end.slope * (v - end.T);
            total += 0.5 * (ku + kv) * (v - u);
        } else {
            const double T_fade = std::max(envelope_T_min(mat), mat.T_min - ENVELOPE_FADE);
            if (u < T_fade) {
                const double hi = std::min(v, T_fade);
                const double k_flat = material_conductivity(name, T_fade, false);
                total += k_flat * (hi - u);
            }
            if (v > T_fade) {
                const double lo = std::max(u, T_fade);
                const double d_hi = mat.T_min - lo;
                const double d_lo = mat.T_min - v;
                total += fade_mean(end.k, -end.slope, d_lo, d_hi) * (v - lo);
            }
        }
    }

    // 2. Inside [T_min, T_max]
    if (Tb > mat.T_min && Ta < mat.T_max) {
        const double u = std::max(Ta, mat.T_min);
        const double v = std::min(Tb, mat.T_max);
        if (tbl != nullptr) {
            total += table_interval_integral(*tbl, u, v).integral;
        } else {
            total += 0.5 * (mat.kd_func(u).k + mat.kd_func(v).k) * (v - u);
        }
    }

    // 3. Above T_max: [max(Ta, T_max), Tb]
    if (Tb > mat.T_max) {
        const double u = std::max(Ta, mat.T_max);
        const double v = Tb;
        const DataEnd end = data_end(mat, false);
        if (extrapolate) {
            const double ku = end.k + end.slope * (u - end.T);
            const double kv = end.k + end.slope * (v - end.T);
            total += 0.5 * (ku + kv) * (v - u);
        } else {
            const double T_fade = std::min(envelope_T_max(mat), mat.T_max + ENVELOPE_FADE);
            if (u < T_fade) {
                const double hi = std::min(v, T_fade);
                const double d_lo = u - mat.T_max;
                const double d_hi = hi - mat.T_max;
                total += fade_mean(end.k, end.slope, d_lo, d_hi) * (hi - u);
            }
            if (v > T_fade) {
                const double lo = std::max(u, T_fade);
                const double k_flat = material_conductivity(name, T_fade, false);
                total += k_flat * (v - lo);
            }
        }
    }

    const double km = total / dT;
    if (!(km > 0.0)) {
        throw std::invalid_argument("material_conductivity_mean: mean conductivity <= 0 for " +
                                    name);
    }
    return pack(km, (km - ka) / dT, (kb - km) / dT);
}

std::vector<std::string> list_materials() {
    std::vector<std::string> names;
    names.reserve(material_database.size());
    for (const auto& pair : material_database) {
        names.push_back(pair.first);
    }
    return names;
}

} // namespace combaero::materials
