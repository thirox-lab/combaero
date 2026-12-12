#include <gtest/gtest.h>

#include "../include/fanno_mach.h"
#include "../include/humidair.h"

#include <cmath>

using namespace combaero;

// ---------------------------------------------------------------------------
// A cooled duct's exit-pressure excess can fall through zero, dip below it
// and rise back (a fold). At the dip's rising crossing the excess is a root
// too, and within the march's rounding noise of it its sign is noise. A warm
// bracket that ended there was accepted as a sign change: Brent converged on
// a noise crossing next to that end, the dip's rising crossing, instead of
// the first fall below it (#1221). A warm bracket with an end inside the
// noise now goes the cold way, so the warm call returns the cold root.
//
// The peak, the first fall and the rising crossing are located here with the
// public march, so no value is tied to one version of it, and the guesses put
// the upper end of the warm bracket (0.1 % above the guess, the only bracket
// a cooled duct takes since #1227) on the crossing. Without the noise check
// part of each row's guesses (15 to 85 % on one build: it depends on rounding)
// return the crossing, 6e-4 to 1.2e-3 high.
// ---------------------------------------------------------------------------

namespace {

struct Duct {
  double Pt0, Tt0, Tt_exit, L, D, roughness, f_mult;
  bool exit_total;
  double below, above;  // fluxes either side of the fold's peak [kg/(m^2 s)]
};

// Ducts of the #1206 fold sweep (rsweep (seed, k)), haaland, dry air.
const Duct kR1008{105787.80410853265, 1036.195206507452, 931.3523221535137, 0.08684772270785689,
                  0.020196137042498154, 0.0, 1.045051934528771, true, 2.88, 2.945};
const Duct kR3092{1926908.6296252967, 1923.1165135646884, 1364.7275630384754, 0.11627250252396268,
                  0.009383313294004455, 0.0, 1.0, true, 7.32, 7.52};
const Duct kR4823{376443.11135940684, 1336.1805388982839, 434.1327334181294, 0.30493706715635316,
                  0.016752827082123504, 1.9024691672720516e-07, 1.0, false, 2.74, 2.814};

// Between the roots' rounding this near a peak (6e-5) and the misses (6e-4).
constexpr double kBand = 2e-4;

double needed_drive(const Duct& d, double lg) {
  const FannoRayleighMarch m =
      fanno_rayleigh_march(std::exp(lg), d.Pt0, d.Tt0, d.Tt_exit, dry_air(), d.L, d.D,
                           d.roughness, "haaland", d.f_mult);
  return d.Pt0 - (d.exit_total ? m.Pt_exit : m.P_exit);
}

// log G of the fold's peak, by golden section.
double peak(const Duct& d) {
  double a = std::log(d.below);
  double b = std::log(d.above);
  for (int i = 0; i < 60; ++i) {
    const double c = b - 0.6180339887498949 * (b - a);
    const double e = a + 0.6180339887498949 * (b - a);
    if (needed_drive(d, c) > needed_drive(d, e)) {
      b = e;
    } else {
      a = c;
    }
  }
  return 0.5 * (a + b);
}

}  // namespace

TEST(FannoRayleighNoiseEnd1221, WarmBracketEndOnTheDipsRiseReturnsTheFirstFall) {
  for (const Duct* d : {&kR1008, &kR3092, &kR4823}) {
    const double lg_peak = peak(*d);
    for (const double width : {3e-4, 6e-4}) {
      // The drive whose rising crossing lies this far past the peak, and its
      // first fall below the peak.
      const double lg_rise = lg_peak + width;
      const double drive = needed_drive(*d, lg_rise);
      double a = std::log(d->below);
      double b = lg_peak;
      ASSERT_LT(needed_drive(*d, a), drive);
      ASSERT_GT(needed_drive(*d, b), drive);
      for (int i = 0; i < 60; ++i) {
        const double m = 0.5 * (a + b);
        (needed_drive(*d, m) >= drive ? b : a) = m;
      }
      for (int k = -40; k <= 40; k += 2) {
        const double guess = std::exp(lg_rise) / 1.001 * (1.0 + 2.5e-14 * k);
        const FannoChannelFlow w = fanno_rayleigh_channel_flow(
            d->Pt0, d->Tt0, d->Tt_exit, dry_air(), d->Pt0 - drive, d->exit_total, d->L, d->D,
            d->roughness, "haaland", d->f_mult, guess, {}, false);
        ASSERT_FALSE(w.choked) << d->Pt0 << " " << width << " " << k;
        ASSERT_NEAR(std::log(w.G), b, kBand) << d->Pt0 << " " << width << " " << k;
      }
    }
  }
}
