// The wall's two-stream exchange (#627): epsilon-NTU as the textbook writes
// it (Incropera, Table 11.3) for both arrangements, symmetric in the sides,
// finite at a reservoir, at C_a = C_b and as a stream stops, the linear
// coupling at NTU -> 0, and analytic derivatives against central differences.

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "heat_transfer.h"
#include "humidair.h"
#include "thermo.h"

using combaero::WallCouplingResult;
using combaero::wall_coupling_and_jacobian;
using combaero::wall_exchange_and_jacobian;

namespace {

const double kInf = std::numeric_limits<double>::infinity();
const std::vector<double> kLayers = {0.0005 / 200.0};
constexpr double kHa = 500.0;
constexpr double kHb = 300.0;
constexpr double kTa = 1500.0;
constexpr double kTb = 400.0;
constexpr double kA = 0.01;

WallCouplingResult exchange(double C_a, double C_b, bool counterflow, double h_a = kHa,
                            double h_b = kHb, double T_a = kTa, double T_b = kTb) {
  return wall_exchange_and_jacobian(h_a, T_a, C_a, h_b, T_b, C_b, kLayers, kA, 0.0,
                                    counterflow);
}

double eps_textbook(double ntu, double cr, bool counterflow) {
  if (!counterflow) {
    return (1.0 - std::exp(-ntu * (1.0 + cr))) / (1.0 + cr);
  }
  if (std::abs(cr - 1.0) < 1e-12) {
    return ntu / (1.0 + ntu);
  }
  const double e = std::exp(-ntu * (1.0 - cr));
  return (1.0 - e) / (1.0 - cr * e);
}

struct Case {
  double C_a;
  double C_b;
};

const Case kCases[] = {{1.0, 2.0}, {2.0, 1.0}, {1.5, 1.5},  {0.3, 30.0}, {1.0, kInf},
                       {kInf, 0.7}, {1e-3, 5.0}, {50.0, 80.0}, {0.05, 0.05}};

}  // namespace

TEST(WallExchange, MatchesTheTextbookEffectivenessForBothArrangements) {
  for (bool cf : {false, true}) {
    for (const Case& c : kCases) {
      const WallCouplingResult r = exchange(c.C_a, c.C_b, cf);
      const double C_min = std::min(c.C_a, c.C_b);
      const double C_max = std::max(c.C_a, c.C_b);
      const double cr = std::isinf(C_max) ? 0.0 : C_min / C_max;
      const double ref = eps_textbook(r.UA / C_min, cr, cf) * C_min * (kTa - kTb);
      EXPECT_NEAR(r.Q, ref, 1e-12 * std::abs(ref)) << cf << " " << c.C_a << " " << c.C_b;
      EXPECT_NEAR(r.effectiveness, r.Q / (C_min * (kTa - kTb)), 1e-14) << cf;
    }
  }
}

TEST(WallExchange, IsSymmetricInItsSides) {
  for (bool cf : {false, true}) {
    for (const Case& c : kCases) {
      const WallCouplingResult ab = exchange(c.C_a, c.C_b, cf, kHa, kHb, kTa, kTb);
      const WallCouplingResult ba = exchange(c.C_b, c.C_a, cf, kHb, kHa, kTb, kTa);
      EXPECT_NEAR(ab.Q, -ba.Q, 1e-12 * std::abs(ab.Q)) << cf << " " << c.C_a;
      EXPECT_NEAR(ab.dQ_dC_a, -ba.dQ_dC_b, 1e-12 * (std::abs(ab.dQ_dC_a) + 1e-300)) << cf;
    }
  }
}

// Q <= C_min dT always, Q -> C dT as a stream stops (it reaches the other's
// inlet temperature), and the two arrangements meet there: a reversing flow
// passes C = 0, so the arrangement flips with no jump in Q.
TEST(WallExchange, IsBoundedAndTheArrangementsMeetAsAStreamStops) {
  const double dT = kTa - kTb;
  for (bool cf : {false, true}) {
    for (const Case& c : kCases) {
      const WallCouplingResult r = exchange(c.C_a, c.C_b, cf);
      EXPECT_LE(r.Q, std::min(c.C_a, c.C_b) * dT * (1.0 + 1e-14)) << cf << " " << c.C_a;
      EXPECT_LE(r.Q, r.UA * dT * (1.0 + 1e-14)) << cf << " " << c.C_a;
    }
    EXPECT_EQ(exchange(0.0, 2.0, cf).Q, 0.0);
    EXPECT_DOUBLE_EQ(exchange(0.0, 2.0, cf).dQ_dC_a, dT);
    EXPECT_NEAR(exchange(1e-9, 2.0, cf).Q / 1e-9, dT, 1e-6 * dT);
  }
  for (double C : {1e-6, 1e-3, 1e-2}) {
    const double par = exchange(C, 2.0, false).Q;
    const double cnt = exchange(C, 2.0, true).Q;
    EXPECT_NEAR(par, cnt, 2.0 * C / 2.0 * C * dT + 1e-12) << C;
  }
}

// #1245: a stopped stream's partial is the forward slope K -> C as C -> 0+
// beside a flowing one, and 0 when both are stopped (K(C, 0) = 0 for any C).
TEST(WallExchange, StoppedStreamsTakeTheirOneSidedPartials) {
  for (bool cf : {false, true}) {
    const double h = 1e-9;
    const WallCouplingResult one = exchange(0.0, 2.0, cf);
    EXPECT_NEAR(one.dQ_dC_a, exchange(h, 2.0, cf).Q / h, 1e-6 * std::abs(one.dQ_dC_a)) << cf;
    EXPECT_EQ(one.dQ_dC_b, 0.0) << cf;
    const WallCouplingResult both = exchange(0.0, 0.0, cf);
    EXPECT_EQ(both.Q, 0.0) << cf;
    EXPECT_EQ(both.dQ_dC_a, exchange(h, 0.0, cf).Q / h) << cf;
    EXPECT_EQ(both.dQ_dC_b, exchange(0.0, h, cf).Q / h) << cf;
    EXPECT_EQ(both.dQ_dC_a, 0.0) << cf;
    EXPECT_EQ(both.dQ_dC_b, 0.0) << cf;
  }
}

// At NTU -> 0 the exchange is the linear wall: same Q and h, T_aw slopes.
TEST(WallExchange, IsTheLinearCouplingAtSmallNtu) {
  const WallCouplingResult lin = wall_coupling_and_jacobian(kHa, kTa, kHb, kTb, kLayers, kA, 0.0);
  for (bool cf : {false, true}) {
    const WallCouplingResult r = exchange(1e9, 2e9, cf);
    EXPECT_NEAR(r.Q, lin.Q, 1e-8 * std::abs(lin.Q));
    EXPECT_NEAR(r.dQ_dh_a, lin.dQ_dh_a, 1e-8 * std::abs(lin.dQ_dh_a));
    EXPECT_NEAR(r.dQ_dT_aw_a, lin.dQ_dT_aw_a, 1e-8 * lin.dQ_dT_aw_a);
    const WallCouplingResult res = exchange(kInf, kInf, cf);
    EXPECT_DOUBLE_EQ(res.Q, lin.Q);
  }
}

TEST(WallExchange, DerivativesMatchCentralDifferences) {
  for (bool cf : {false, true}) {
    for (const Case& c : kCases) {
      const WallCouplingResult r = exchange(c.C_a, c.C_b, cf);
      auto check = [&](double analytic, double value, auto&& at) {
        const double h = 1e-6 * std::abs(value);
        const double fd = (at(value + h).Q - at(value - h).Q) / (2.0 * h);
        EXPECT_NEAR(analytic, fd, 1e-6 * std::abs(fd) + 1e-9 * std::abs(r.Q) / std::abs(value))
            << cf << " " << c.C_a << " " << c.C_b;
      };
      if (std::isfinite(c.C_a)) {
        check(r.dQ_dC_a, c.C_a, [&](double v) { return exchange(v, c.C_b, cf); });
      }
      if (std::isfinite(c.C_b)) {
        check(r.dQ_dC_b, c.C_b, [&](double v) { return exchange(c.C_a, v, cf); });
      }
      check(r.dQ_dh_a, kHa, [&](double v) { return exchange(c.C_a, c.C_b, cf, v); });
      check(r.dQ_dh_b, kHb, [&](double v) { return exchange(c.C_a, c.C_b, cf, kHa, v); });
      check(r.dQ_dT_aw_a, kTa,
            [&](double v) { return exchange(c.C_a, c.C_b, cf, kHa, kHb, v); });
      check(r.dQ_dT_aw_b, kTb,
            [&](double v) { return exchange(c.C_a, c.C_b, cf, kHa, kHb, kTa, v); });
      // #932: dQ/d(t/k) of the layer.
      check(r.dQ_dR_wall, kLayers[0], [&](double v) {
        return wall_exchange_and_jacobian(kHa, kTa, c.C_a, kHb, kTb, c.C_b, {v}, kA, 0.0, cf);
      });
    }
  }
}

TEST(WallExchange, ConductanceDerivativesMatchCentralDifferences) {
  const auto UA = [](double h_a, double h_b, double r) {
    return wall_exchange_and_jacobian(h_a, kTa, 1.0, h_b, kTb, 2.0, {r}, kA, 0.0, false);
  };
  const double r0 = kLayers[0];
  const WallCouplingResult r = UA(kHa, kHb, r0);
  const double h = 1e-6;
  const double by_a = (UA(kHa * (1 + h), kHb, r0).UA - UA(kHa * (1 - h), kHb, r0).UA) / (2 * h * kHa);
  const double by_b = (UA(kHa, kHb * (1 + h), r0).UA - UA(kHa, kHb * (1 - h), r0).UA) / (2 * h * kHb);
  const double by_r = (UA(kHa, kHb, r0 * (1 + h)).UA - UA(kHa, kHb, r0 * (1 - h)).UA) / (2 * h * r0);
  EXPECT_NEAR(r.dUA_dh_a, by_a, 1e-7 * by_a);
  EXPECT_NEAR(r.dUA_dh_b, by_b, 1e-7 * by_b);
  EXPECT_NEAR(r.dUA_dR_wall, by_r, 1e-7 * std::abs(by_r));
}

namespace {
using combaero::wall_set_exchange_and_jacobian;
using combaero::SharedStream;
using combaero::WallOnStreams;
using combaero::WallSetResult;

double& input_of(WallOnStreams& w, int k) {
  return k == 0 ? w.UA : k == 1 ? w.C_a : k == 2 ? w.C_b : k == 3 ? w.dT : w.share;
}

// All of a set's results in one row, heats, means, streams' heats, and their slopes.
std::vector<double> all_of(const WallSetResult& r) {
  std::vector<double> v = r.Q;
  v.insert(v.end(), r.T_mean.begin(), r.T_mean.end());
  v.insert(v.end(), r.heat.begin(), r.heat.end());
  return v;
}

double slope_of(const WallSetResult& r, std::size_t i, int k, std::size_t j) {
  const std::size_t n = r.Q.size();
  const std::size_t m = r.T_mean.size();
  const auto& d = i < n ? r.dQ : i < n + m ? r.dT_mean : r.dheat;
  const std::size_t row = i < n ? i : i < n + m ? i - n : i - n - m;
  return (k == 0   ? d.dUA
          : k == 1 ? d.dC_a
          : k == 2 ? d.dC_b
          : k == 3 ? d.ddT
          : k == 4 ? d.dshare
                   : d.dC)[row][j];
}

// The streams of walls by the capacity rates those are written with.
std::vector<SharedStream> streams_of(const std::vector<WallOnStreams>& walls) {
  std::vector<SharedStream> streams;
  for (const WallOnStreams& w : walls) {
    for (const auto& [S, C] : {std::pair{w.stream_a, w.C_a}, std::pair{w.stream_b, w.C_b}}) {
      if (S >= 0) {
        streams.resize(std::max(streams.size(), static_cast<std::size_t>(S + 1)));
        streams[static_cast<std::size_t>(S)].m = C;
        streams[static_cast<std::size_t>(S)].cp = 1.0;
      }
    }
  }
  return streams;
}

WallSetResult heat_of(const std::vector<WallOnStreams>& walls) {
  return wall_set_exchange_and_jacobian(walls, streams_of(walls));
}

// Every slope of every result, by central differences.
void expect_slopes(const std::vector<WallOnStreams>& walls,
                   const std::vector<SharedStream>& streams, double tol) {
  const WallSetResult r = wall_set_exchange_and_jacobian(walls, streams);
  const std::vector<double> at = all_of(r);
  const std::size_t n = walls.size();
  const std::size_t m = streams.size();
  double heat = 0.0;
  for (double Q : r.Q) {
    heat = std::max(heat, std::abs(Q));
  }
  const auto expect = [&](const auto& slope, double v, double h, const auto& moved,
                          const std::string& what) {
    const auto up = all_of(moved(h));
    const auto down = all_of(moved(-h));
    for (std::size_t i = 0; i < at.size(); ++i) {
      const double fd = (up[i] - down[i]) / (2.0 * h);
      const double size = i >= n && i < n + m ? 1000.0 : heat;
      EXPECT_NEAR(slope(i), fd, tol * size / std::abs(v)) << "result " << i << " by " << what;
    }
  };
  for (std::size_t j = 0; j < n; ++j) {
    for (int k = 0; k < 5; ++k) {
      auto one = walls;
      const double v = input_of(one[j], k);
      if (std::isinf(v) || v == 0.0) {
        continue;
      }
      expect([&](std::size_t i) { return slope_of(r, i, k, j); }, v, 1e-5 * std::abs(v),
             [&](double h) {
               auto w = walls;
               input_of(w[j], k) += h;
               return wall_set_exchange_and_jacobian(w, streams);
             },
             "input " + std::to_string(k) + " of wall " + std::to_string(j));
    }
  }
  for (std::size_t S = 0; S < m; ++S) {
    const SharedStream& gas = streams[S];
    const bool constant = gas.X.empty();
    const double cp = constant ? 1.0
                               : std::get<0>(combaero::cp_secant_mass_and_jacobian(
                                     gas.T_in, r.T_out[S], gas.X));
    const auto with = [&](double dm, double dT) {
      auto g = streams;
      g[S].m += dm;
      g[S].T_in += dT;
      return wall_set_exchange_and_jacobian(walls, g);
    };
    expect([&](std::size_t i) { return slope_of(r, i, 5, S) * cp; }, gas.m, 1e-5 * gas.m,
           [&](double h) { return with(h, 0.0); }, "the flow of stream " + std::to_string(S));
    if (!constant) {
      expect([&](std::size_t i) {
        return slope_of(r, i, 5, S) * r.dC_dT_in[S] + (i == n + S ? 1.0 : 0.0);
      }, gas.T_in, 1e-3, [&](double h) { return with(0.0, h); },
             "the inlet of stream " + std::to_string(S));
    }
  }
}

void expect_slopes(const std::vector<WallOnStreams>& walls, double tol) {
  expect_slopes(walls, streams_of(walls), tol);
}

}  // namespace

TEST(WallSet, OneWallAloneIsEpsilonNtu) {
  for (bool cf : {false, true}) {
    for (const Case& c : kCases) {
      const WallCouplingResult alone = exchange(c.C_a, c.C_b, cf);
      const WallOnStreams wall{-1, -1, alone.UA, c.C_a, c.C_b, kTa - kTb, cf, 1.0};
      EXPECT_NEAR(heat_of({wall}).Q[0], alone.Q,
                  1e-14 * std::abs(alone.Q));
      if (std::isinf(c.C_a)) {
        continue;
      }
      WallOnStreams on = wall;
      on.stream_a = 0;
      EXPECT_NEAR(heat_of({on}).Q[0], alone.Q, 1e-14 * std::abs(alone.Q))
          << c.C_a << " " << c.C_b;
      // A neighbour that hardly conducts leaves it alone.
      const auto pair = heat_of(
          {on, {0, -1, 1e-9 * alone.UA, c.C_a, 1.0, 100.0, cf, 1.0}});
      EXPECT_NEAR(pair.Q[0], alone.Q, 1e-5 * std::abs(alone.Q));
    }
  }
}

// Each wall's own heat, not only their sum: UA_i times the mean of T_i - T(x)
// along C dT/dx = sum UA_i (T_i - T).
TEST(WallSet, ExactBetweenAStreamAndReservoirs) {
  const std::vector<double> UA = {3.0, 1.0, 0.5};
  const std::vector<double> T = {1500.0, 900.0, 600.0};
  const double T_in = 400.0;
  double sum = 0.0;
  double T_eq = 0.0;
  for (std::size_t i = 0; i < 3; ++i) {
    sum += UA[i];
    T_eq += UA[i] * T[i];
  }
  T_eq /= sum;
  for (double C : {1e-6, 1e-2, 1.0, 1e3}) {
    std::vector<WallOnStreams> walls;
    for (std::size_t i = 0; i < 3; ++i) {
      walls.push_back({-1, 0, UA[i], kInf, C, T[i] - T_in, false, 1.0});
    }
    const auto r = heat_of(walls);
    const double mean = T_eq + (T_in - T_eq) * -std::expm1(-sum / C) * C / sum;
    for (std::size_t i = 0; i < 3; ++i) {
      EXPECT_NEAR(r.Q[i], UA[i] * (T[i] - mean), 1e-9 * UA[i] * T[i]) << C;
    }
  }
}

TEST(WallSet, SlopesMatchCentralDifferences) {
  // Streams 0 to 2 all walled to each other, one to a reservoir, one to a
  // stream of its own that takes up a part, both arrangements.
  for (double C : {1e-3, 0.3, 2.0}) {
    expect_slopes({{0, 1, 0.7, C, 1.0, 900.0, false, 1.0},
                   {1, 2, 0.4, 1.0, 3.0, -300.0, true, 1.0},
                   {2, 0, 0.2, 3.0, C, -600.0, true, 1.0},
                   {-1, 1, 1.5, kInf, 1.0, 250.0, false, 1.0},
                   {2, -1, 0.9, 3.0, kInf, 120.0, false, 0.6}},
                  1e-6);
  }
  // Balanced counterflow at 20 NTU between two more walls.
  expect_slopes({{0, 1, 20.0, 1.0, 1.0, 500.0, true, 1.0},
                 {0, -1, 0.3, 1.0, 2.0, -200.0, false, 1.0},
                 {1, -1, 0.3, 1.0, 2.0, 300.0, true, 1.0}},
                1e-6);
}

// Two dead ends and what flows beside them: each slope is that of the flow
// that starts, and a set with nothing in motion has none (#1245).
TEST(WallSet, StreamsAtRest) {
  const auto ring = [](double C_1, double C_2) {
    return std::vector<WallOnStreams>{{0, 1, 0.3, C_1, 2.0, 500.0, false, 1.0},
                                      {1, 2, 0.3, 2.1, C_2, 500.0, false, 1.0},
                                      {2, 3, 0.3, C_2, 3.0, 100.0, false, 1.0},
                                      {3, 0, 0.3, 3.1, C_1, -1100.0, false, 1.0}};
  };
  const auto rest = heat_of(ring(0.0, 0.0));
  EXPECT_NEAR(rest.Q[0] - rest.Q[3], 0.0, 1e-9);  // through stream 0, none kept
  EXPECT_NEAR(rest.Q[1] - rest.Q[2], 0.0, 1e-9);
  const double h = 1e-7;
  const auto on = heat_of(ring(h, 0.0));
  for (std::size_t i = 0; i < 4; ++i) {
    const double fd = (on.Q[i] - rest.Q[i]) / h;
    EXPECT_NEAR(rest.dQ.dC[i][0], fd, 1e-4 * std::abs(fd) + 1e-3) << i;
  }
  // A stream that starts takes heat from one at rest that others keep warm.
  const auto warm = [](double C_0) {
    return heat_of({{0, 1, 0.3, C_0, 0.0, -600.0, false, 1.0},
                                           {1, -1, 0.5, 0.0, kInf, -500.0, false, 1.0}});
  };
  const double start = (warm(h).Q[0] - warm(0.0).Q[0]) / h;
  EXPECT_LT(start, -100.0);
  EXPECT_NEAR(warm(0.0).dQ.dC[0][0], start, 1e-4 * std::abs(start));
  const auto still = heat_of(
      {{0, 1, 0.3, 0.0, 0.0, 500.0, false, 1.0}, {1, -1, 0.3, 0.0, 0.0, 500.0, false, 1.0}});
  for (std::size_t i = 0; i < 2; ++i) {
    EXPECT_EQ(still.Q[i], 0.0);
    for (std::size_t j = 0; j < 2; ++j) {
      EXPECT_EQ(still.dQ.dC[i][j], 0.0);
    }
  }
}

// A neighbour with nothing flowing behind it takes nothing and holds nothing.
TEST(WallSet, AWallToStillGasLeavesTheOtherAlone) {
  for (const Case& c : kCases) {
    if (std::isinf(c.C_a)) {
      continue;
    }
    const WallCouplingResult alone = exchange(c.C_a, c.C_b, true);
    const auto pair = heat_of(
        {{0, -1, alone.UA, c.C_a, c.C_b, kTa - kTb, true, 1.0},
         {0, -1, 5.0, c.C_a, 0.0, 800.0, false, 1.0}});
    EXPECT_NEAR(pair.Q[0], alone.Q, 1e-9 * std::abs(alone.Q)) << c.C_a << " " << c.C_b;
    EXPECT_NEAR(pair.Q[1], 0.0, 1e-10);
  }
}

// Three streams at 20 to 37 NTU, one against the others: the hot one left at
// 310 K among gases of 582 to 1492 K with the means of epsilon-NTU alone.
TEST(WallSet, NoStreamPassesItsSurroundings) {
  const double C[] = {0.621, 0.651, 0.313};
  const double T[] = {582.0, 1492.0, 845.0};
  const auto r = heat_of(
      {{0, 1, 19.44, C[0], C[1], T[0] - T[1], true, 1.0},
       {0, 2, 6.3, C[0], C[2], T[0] - T[2], true, 1.0},
       {1, 2, 11.58, C[1], C[2], T[1] - T[2], false, 1.0}});
  const double out[] = {T[0] - (r.Q[0] + r.Q[1]) / C[0], T[1] + (r.Q[0] - r.Q[2]) / C[1],
                        T[2] + (r.Q[1] + r.Q[2]) / C[2]};
  for (double t : out) {
    EXPECT_GT(t, 582.0);
    EXPECT_LT(t, 1492.0);
  }
}

// Three ducts side by side, neighbours in counterflow: at creeping flow the
// third left at 23,500 K among gases of 527 to 1365 K (review of #1658).
TEST(WallSet, ARowOfDuctsInCounterflowStaysInItsSurroundings) {
  const double T[] = {1287.0, 632.0, 428.0};
  for (double NTU : {3.0, 20.0, 100.0, 1e3, 1e5}) {
    for (const auto& C : {std::array<double, 3>{0.29, 0.26, 0.11},
                          std::array<double, 3>{1.0, 1.05, 3.4}, std::array<double, 3>{2.9, 1.0, 2.0}}) {
      const double UA_1 = NTU * std::min(C[0], C[1]);
      const double UA_2 = NTU * std::min(C[1], C[2]);
      const auto r = heat_of(
          {{0, 1, UA_1, C[0], C[1], T[0] - T[1], true, 1.0},
           {1, 2, UA_2, C[1], C[2], T[1] - T[2], true, 1.0},
           {2, -1, 1e-6, C[2], kInf, 0.0, false, 1.0}});
      for (double t : {T[0] - r.Q[0] / C[0], T[1] + (r.Q[0] - r.Q[1]) / C[1], T[2] + r.Q[1] / C[2]}) {
        EXPECT_GT(t, 428.0 - 1e-6) << NTU << " " << C[0];
        EXPECT_LT(t, 1287.0 + 1e-6) << NTU << " " << C[0];
      }
    }
  }
}

// Five in a row, the last with a wall to a reservoir at 349 K: it holds all of
// them.
TEST(WallSet, AReservoirHoldsStreamsManyWallsAway) {
  const std::array<double, 5> C = {2.81, 1.35, 1.13, 1.19, 1.13};
  const std::array<double, 5> T = {1322.0, 1468.0, 1069.0, 501.0, 1347.0};
  const std::array<double, 4> UA = {800.0, 632.0, 915.0, 809.0};
  std::vector<WallOnStreams> walls;
  for (std::size_t i = 0; i < 4; ++i) {
    const int k = static_cast<int>(i);
    walls.push_back({k, k + 1, UA[i], C[i], C[i + 1], T[i] - T[i + 1], true, 1.0});
  }
  walls.push_back({4, -1, 86.0, C[4], kInf, T[4] - 349.0, false, 1.0});
  const auto r = heat_of(walls);
  for (std::size_t i = 0; i < 5; ++i) {
    const double t = T[i] + ((i > 0 ? r.Q[i - 1] : 0.0) - r.Q[i]) / C[i];
    EXPECT_GT(t, 349.0 - 1e-6) << i;
    EXPECT_LT(t, 1468.0 + 1e-6) << i;
  }
}

// A recuperator keeps its epsilon-NTU beside walls that hardly pass anything
// (review of #1658: 94 K off at 10 NTU however small they were).
TEST(WallSet, ARecuperatorWithSmallLosses) {
  for (double NTU : {3.0, 5.0, 10.0, 30.0}) {
    const double C_a = 1.05;
    const double C_b = 1.0;
    const double E = std::exp(-NTU * (1.0 - C_b / C_a));
    const double alone = C_b * (1.0 - E) / (1.0 - C_b / C_a * E) * 500.0;
    const auto r = heat_of({{0, 1, NTU, C_a, C_b, 500.0, true, 1.0},
                                                   {0, -1, 1e-7, C_a, kInf, 600.0, false, 1.0},
                                                   {1, -1, 1e-7, C_b, kInf, 100.0, false, 1.0}});
    EXPECT_NEAR(r.Q[0], alone, 1e-3) << NTU;
  }
}

// The walls of one impingement plate, C each one's own view of the gap's gas.
TEST(WallSet, WallsOfOnePlate) {
  const auto gap = [](const std::vector<WallOnStreams>& walls) {
    return heat_of(walls).Q;
  };
  const auto wall = [](double UA, double C, double dT) {
    WallOnStreams w{-1, -1, UA, kInf, C, dT, false, 1.0};
    w.gap_b = 0;
    return w;
  };
  // Parts of one wall are the wall, and two walls to one gas pass no more
  // than takes the gap to it.
  const double whole = gap({wall(3.0, 0.4, 900.0)})[0];
  const auto halves = gap({wall(1.5, 0.4, 900.0), wall(1.5, 0.4, 900.0)});
  EXPECT_NEAR(halves[0] + halves[1], whole, 1e-12 * whole);
  const auto two = gap({wall(300.0, 0.4, 900.0), wall(5.0, 0.4, 900.0)});
  EXPECT_LE(two[0] + two[1], 0.4 * 900.0 * (1.0 + 1e-12));
  // One whose far side stands where the jets do sees an endless C there and
  // passes nothing; one the gas has passed sees none. Neither moves the other.
  for (const auto& idle : {wall(2.0, kInf, 0.0), wall(2.0, 4e7, -1e-5), wall(2.0, 4e7, 1e-5),
                           wall(2.0, 0.0, 20.0)}) {
    const auto pair = gap({wall(3.0, 0.4, 900.0), idle});
    EXPECT_NEAR(pair[0], whole, 1e-6 * whole) << idle.dT;
    EXPECT_NEAR(pair[1], 0.0, 1e-4);
  }
  // Heating and cooling do not compete for the gas.
  EXPECT_NEAR(gap({wall(3.0, 0.4, 900.0), wall(2.0, 0.5, -300.0)})[0], whole, 1e-12 * whole);
  std::vector<WallOnStreams> walls = {wall(3.0, 0.4, 900.0), wall(1.0, 0.7, 500.0),
                                      wall(2.0, 0.5, -300.0)};
  walls[1].C_a = 2.0;
  walls.push_back({0, -1, 0.8, 1.3, 0.6, 400.0, true, 1.0});
  walls[1].stream_a = 0;
  walls[3].gap_b = 0;
  expect_slopes(walls, 1e-6);
}

// A ring of walls at 1e6 NTU in balanced counterflow, found in a creeping
// network.
TEST(WallSet, ARingOfPerfectContactsStaysFinite) {
  const auto r = heat_of({{0, 1, 0.19, 4.7e-8, 1.2e-8, 657.0, true, 1.0},
                                                 {2, 1, 0.065, 4.1e-8, 1.0e-8, -535.0, true, 1.0},
                                                 {-1, 0, 0.87, 9e-4, 4.8e-8, -213.0, false, 1.0},
                                                 {0, 2, 0.091, 4.4e-8, 4.4e-8, 1192.0, true, 1.0},
                                                 {2, 1, 0.13, 4.1e-8, 1.0e-8, -535.0, false, 1.0}});
  for (double Q : r.Q) {
    EXPECT_LT(std::abs(Q), 0.87 * 1200.0);
  }
}

// Against the temperatures themselves, in closed form: three equal streams in a
// row, parallel. Their mean, their ends' difference and what the middle one has
// over the ends decay by 0, 1 and 3 times UA / C.
TEST(WallSet, ThreeStreamsInARowInClosedForm) {
  const double C = 2.0;
  const std::array<double, 3> T = {1500.0, 700.0, 400.0};
  for (double NTU : {0.01, 1.0, 30.0}) {
    const auto r = heat_of({{0, 1, NTU * C, C, C, T[0] - T[1], false, 1.0},
                            {1, 2, NTU * C, C, C, T[1] - T[2], false, 1.0}});
    const double mean = (T[0] + T[1] + T[2]) / 3.0;
    const double ends = (T[0] - T[2]) / 2.0 * std::exp(-NTU);
    const double middle = (T[1] - mean) * std::exp(-3.0 * NTU);
    EXPECT_NEAR(T[0] - r.Q[0] / C, mean + ends - middle / 2.0, 1e-9) << NTU;
    EXPECT_NEAR(T[2] + r.Q[1] / C, mean - ends - middle / 2.0, 1e-9) << NTU;
  }
}

// One wall that two streams share twice, once along and once against each
// other's way: no single direction of the walls fits both, so they are folded.
// By symmetry of equal C the rises mirror; checked on a grid.
TEST(WallSet, WallsOfBothArrangementsBetweenTwoStreams) {
  const double UA_along = 0.3;
  const double UA_against = 0.2;
  const double C_a = 1.0;
  const double C_b = 0.6;
  const double dT = 500.0;
  // theta_a' = -(p D(x, x) + q D(x, 1 - x)) / C_a and b's mirror, by sweeps.
  const std::size_t N = 4000;
  std::vector<double> a(N + 1, 0.0);
  std::vector<double> b(N + 1, 0.0);
  for (int sweep = 0; sweep < 200; ++sweep) {
    const auto old_a = a;
    const auto old_b = b;
    const auto drive = [&](std::size_t i, std::size_t j) { return dT + old_a[i] - old_b[j]; };
    for (std::size_t i = 0; i < N; ++i) {
      const auto of_a = [&](std::size_t k) {
        return UA_along * drive(k, k) + UA_against * drive(k, N - k);
      };
      const auto of_b = [&](std::size_t k) {
        return UA_along * drive(k, k) + UA_against * drive(N - k, k);
      };
      a[i + 1] = a[i] - (of_a(i) + of_a(i + 1)) / (2.0 * static_cast<double>(N) * C_a);
      b[i + 1] = b[i] + (of_b(i) + of_b(i + 1)) / (2.0 * static_cast<double>(N) * C_b);
    }
  }
  const std::vector<WallOnStreams> walls = {{0, 1, UA_along, C_a, C_b, dT, false, 1.0},
                                            {0, 1, UA_against, C_a, C_b, dT, true, 1.0}};
  const auto r = heat_of(walls);
  EXPECT_NEAR(r.Q[0] + r.Q[1], -a[N] * C_a, 1e-5);
  EXPECT_NEAR(r.Q[0] + r.Q[1], b[N] * C_b, 1e-5);
  expect_slopes(walls, 1e-6);
}

// A gas's cp is that to its own outlet: the heat it takes up is its enthalpy's
// rise, and at any size of the walls it stays within what is around it.
TEST(WallSet, AGasTakesUpItsOwnEnthalpy) {
  const std::vector<double> kAir = combaero::dry_air();
  const std::array<double, 3> T = {1500.0, 320.0, 800.0};
  for (double scale : {0.1, 1.0, 30.0, 1e4}) {
    const std::vector<SharedStream> gas = {{1e-3, T[0], kAir}, {2e-3, T[1], kAir}, {5e-4, T[2], kAir}};
    const std::vector<WallOnStreams> walls = {{0, 1, scale, 0.0, 0.0, T[0] - T[1], true, 1.0},
                                              {1, 2, scale, 0.0, 0.0, T[1] - T[2], false, 1.0},
                                              {2, -1, scale, 0.0, kInf, T[2] - 300.0, false, 1.0}};
    const auto r = wall_set_exchange_and_jacobian(walls, gas);
    const std::array<double, 3> taken = {-r.Q[0], r.Q[0] - r.Q[1], r.Q[1] - r.Q[2]};
    for (std::size_t i = 0; i < 3; ++i) {
      const double rise = combaero::h_mass(r.T_out[i], kAir) - combaero::h_mass(T[i], kAir);
      EXPECT_NEAR(taken[i], gas[i].m * rise, 1e-9 * 1500.0) << scale;
      EXPECT_GT(r.T_out[i], 300.0 - 1e-6) << scale;
      EXPECT_LT(r.T_out[i], 1500.0 + 1e-6) << scale;
    }
    if (scale < 100.0) {
      expect_slopes(walls, gas, 1e-6);
    }
    // Without slopes the same heat, to the last digit.
    EXPECT_EQ(wall_set_exchange_and_jacobian(walls, gas, false).Q, r.Q);
  }
}

// What a slice lets through is 1 less what is taken of it. Kept as such its
// rounding doubled with every step: 3e-7 of this heat beside gas at 1e9 NTU.
TEST(WallSet, GasNextToRestDoesNotMoveItsNeighboursHeat) {
  const double alone = heat_of({{0, -1, 2.0, 1.0, kInf, 900.0, false, 1.0}}).Q[0];
  for (double C : {1e-6, 1e-9, 1e-12, 0.0}) {
    const auto r = heat_of({{0, -1, 2.0, 1.0, kInf, 900.0, false, 1.0},
                            {0, 1, 5.0, 1.0, C, 100.0, false, 1.0}});
    EXPECT_NEAR(r.Q[0], alone, 1e-9 * alone + 1e3 * C) << C;
  }
}

// One wall between two gases that hardly flow. Held at a limit of their NTU only
// the ratio of their flows would be lost: 1.5e-10 W for 4.0e-10. And from doubled
// slices the heat was rounding at 1e18 NTU, 5e-14 W the wrong way for 4e-16.
TEST(WallSet, AWallAloneBetweenCreepingGasesKeepsTheirRatio) {
  for (bool cf : {false, true}) {
    for (double C : {1e-3, 1e-9, 1e-12, 1e-18, 1e-25}) {
      const double dT = 600.0;
      const double most = cf ? C : C * 2.0 * C / (C + 2.0 * C);
      const auto r = heat_of({{0, 1, 1.0, C, 2.0 * C, dT, cf, 1.0}});
      EXPECT_NEAR(r.Q[0], most * dT, 1e-12 * most * dT) << C << cf;
    }
  }
}

// The cp a gas settles at is that to its outlet, also where it takes many passes:
// steam and methane over a thousand kelvin. Stopped at 1e-9, or after 8 passes,
// the heat misses the enthalpy by 1e-10 and more.
TEST(WallSet, TheHeatCapacityOfSteamAndMethaneSettles) {
  std::vector<double> steam(combaero::dry_air().size(), 0.0);
  std::vector<double> methane = steam;
  steam[combaero::species_index_from_name("H2O")] = 1.0;
  methane[combaero::species_index_from_name("CH4")] = 1.0;
  for (double size : {3.0, 30.0}) {
    const std::vector<SharedStream> gas = {{1e-3, 300.0, methane}, {1e-3, 2400.0, steam},
                                           {1.3e-3, 600.0, steam}};
    const auto r = wall_set_exchange_and_jacobian(
        {{0, 1, size, 0.0, 0.0, -2100.0, false, 1.0}, {1, 2, size, 0.0, 0.0, 1800.0, true, 1.0}},
        gas);
    const std::array<double, 3> taken = {-r.Q[0], r.Q[0] - r.Q[1], r.Q[1]};
    for (std::size_t i = 0; i < 3; ++i) {
      const double rise = gas[i].m * (combaero::h_mass(r.T_out[i], gas[i].X) -
                                      combaero::h_mass(gas[i].T_in, gas[i].X));
      EXPECT_NEAR(taken[i], rise, 1e-11 * std::abs(r.Q[0])) << size << " " << i;
    }
  }
}

// Behind a wall that conducts nothing, or whose heat nothing takes up, nothing
// flows: two gases at rest pass no heat, whichever one starts. Counted as a way
// out, such a wall gave a slope of 250 K.
TEST(WallSet, AWallWithoutConductanceLeadsNowhere) {
  for (const auto& [UA, share] : {std::pair{0.0, 1.0}, std::pair{100.0, 0.0}}) {
    const auto r = heat_of({{0, 1, 100.0, 0.0, 0.0, 500.0, false, 1.0},
                            {0, -1, UA, 0.0, kInf, 0.0, false, share}});
    EXPECT_EQ(r.Q[0], 0.0);
    EXPECT_EQ(r.dQ.dC[0][0], 0.0) << UA;
    EXPECT_EQ(r.dQ.dC[0][1], 0.0) << UA;
  }
}

// A wall of a gap at rest with nothing that flows behind it takes none of the
// gap's gas from another one: 78 K for the 100 K of the gas that starts.
TEST(WallSet, AWallToStillGasTakesNothingOfAGap) {
  WallOnStreams dead{-1, -1, 100.0, 0.0, 0.0, 100.0, false, 1.0};
  WallOnStreams live{-1, -1, 100.0, 0.0, kInf, 100.0, false, 1.0};
  dead.gap_a = live.gap_a = 0;
  const auto r = heat_of({dead, live});
  EXPECT_NEAR(r.dQ.dC_a[1][1], 100.0, 1e-9);
  EXPECT_EQ(r.dQ.dC_a[1][0], 0.0);
  EXPECT_EQ(r.dQ.dC_b[1][0], 0.0);
}

// The closed form's series for small walls, against differences of a wall's heat
// on either side of where it takes over.
TEST(WallSet, TheSlopesOfASmallLoneWall) {
  const auto Q = [](double UA) {
    return heat_of({{0, -1, UA, 1.0, kInf, 100.0, false, 1.0}}).Q[0];
  };
  for (double UA : {2e-4, 9e-4, 1.1e-3, 1e-2}) {
    const double h = 0.1 * UA;
    const auto r = heat_of({{0, -1, UA, 1.0, kInf, 100.0, false, 1.0}});
    EXPECT_NEAR(r.Q[0], -100.0 * std::expm1(-UA), 1e-13) << UA;
    // d/dUA of 1 - e^-UA, and by C of C (1 - e^(-UA / C))
    EXPECT_NEAR(r.dQ.dUA[0][0], 100.0 * std::exp(-UA), 1e-12 * 100.0) << UA;
    EXPECT_NEAR(r.dQ.dC[0][0], -100.0 * std::expm1(-UA) - 100.0 * UA * std::exp(-UA),
                1e-6 * UA * UA * 100.0)
        << UA;
    EXPECT_NEAR((Q(UA + h) - Q(UA - h)) / (2.0 * h), r.dQ.dUA[0][0], 1e-2 * UA * UA * 100.0);
  }
}

// Three gases next to rest that exchange heat among themselves, the first between
// the two others: they come to one temperature. Followed along a slope in C from
// 1e9 NTU the first one's outlet was 25 K off, and its heat by 2.5e6 K.
TEST(WallSet, GasesNextToRestAmongThemselves) {
  const double C = 1e-12;
  const double C_far = 1e-7;
  const std::vector<SharedStream> gas = {{1e-15, 1000.0, {}, 1000.0}};
  const auto r = wall_set_exchange_and_jacobian({{0, -1, 100.0, 0.0, C_far, 100.0, false, 1.0},
                                                 {0, -1, 100.0, 0.0, C_far, 0.0, false, 1.0}},
                                                gas);
  const double drop = 100.0 * C_far / (C + 2.0 * C_far);
  EXPECT_NEAR(r.T_out[0], 1000.0 - drop, 0.01);
  EXPECT_NEAR(r.Q[0], C_far * (100.0 - drop), 1e-3 * C_far * 100.0);
  EXPECT_NEAR(r.Q[1], -C_far * drop, 1e-3 * C_far * 100.0);
}

// Three gases that see only each other, in parallel flow, or with the first wall or
// all three walls of a ring in counterflow.
std::pair<std::vector<WallOnStreams>, std::vector<SharedStream>> closed_group(
    const std::vector<double>& flow, int counterflow, bool ring) {
  const std::vector<double> T = {300.0, 1500.0, 700.0};
  std::vector<SharedStream> gases(3);
  for (std::size_t i = 0; i < 3; ++i) {
    gases[i] = {1000.0 * flow[i], T[i], {}, 1.0};  // as air's flow
  }
  std::vector<WallOnStreams> walls(ring ? 3 : 2);
  for (std::size_t j = 0; j < walls.size(); ++j) {
    walls[j].stream_a = static_cast<int>(j);
    walls[j].stream_b = static_cast<int>((j + 1) % 3);
    walls[j].UA = 0.3 * static_cast<double>(j + 1);
    walls[j].dT = T[j] - T[(j + 1) % 3];
    walls[j].counterflow = static_cast<int>(j) < counterflow;
  }
  return {walls, gases};
}

// Gases that all but rest and see only each other come to one temperature, by the
// ratio of what they carry alone. It had a rounding of 11 K at 1e-16 kg/s, and was
// without bound at 1e-18.
TEST(WallSet, AClosedGroupAtRestHasOneTemperature) {
  for (const bool ring : {false, true}) {
    for (const int counter : {0, 1, 3}) {
      std::vector<double> first;
      for (const double flow : {1e-10, 1e-12, 1e-14, 1e-16, 1e-18, 1e-22}) {
        const auto [walls, gases] = closed_group({flow, 3.0 * flow, 0.2 * flow}, counter, ring);
        const auto r = wall_set_exchange_and_jacobian(walls, gases);
        if (counter == 0) {
          EXPECT_NEAR(r.T_mean[0], (300.0 + 4500.0 + 140.0) / 4.2, 2e-2) << flow;
        }
        first = first.empty() ? r.T_mean : first;
        double sum = 0.0;
        for (std::size_t i = 0; i < 3; ++i) {
          sum += r.heat[i];
          EXPECT_NEAR(r.T_mean[i], first[0], 3e-2) << flow << " ring " << ring << " " << counter;
          // What a stream takes up is the heat of its walls.
          double own = 0.0;
          for (std::size_t j = 0; j < walls.size(); ++j) {
            own += walls[j].stream_b == static_cast<int>(i) ? r.Q[j] : 0.0;
            own -= walls[j].stream_a == static_cast<int>(i) ? r.Q[j] : 0.0;
          }
          EXPECT_NEAR(own, r.heat[i], 1e-6 * flow * 1e6) << flow << " ring " << ring;
        }
        EXPECT_NEAR(sum, 0.0, 1e-8 * flow * 1e6) << flow;
      }
    }
  }
}

// A wall to a chamber that takes up next to none of its heat does not hold them.
TEST(WallSet, AChamberAtRestDoesNotHoldAGroup) {
  for (const double flow : {1e-14, 1e-17, 1e-20}) {
    auto [walls, gases] = closed_group({flow, 3.0 * flow, 0.2 * flow}, 1, false);
    const auto alone = wall_set_exchange_and_jacobian(walls, gases);
    WallOnStreams chamber;
    chamber.stream_a = 0;
    chamber.UA = 0.4;
    chamber.C_b = std::numeric_limits<double>::infinity();
    chamber.dT = 300.0 - 900.0;
    chamber.share = 1e-22;
    walls.push_back(chamber);
    const auto r = wall_set_exchange_and_jacobian(walls, gases);
    for (std::size_t i = 0; i < 3; ++i) {
      EXPECT_NEAR(r.T_mean[i], alone.T_mean[i], 1.0) << flow;
    }
  }
}

// Across where such a group is scaled, and with flows far apart.
TEST(WallSet, TheSlopesOfAClosedGroup) {
  for (const double flow : {1e-6, 1e-8, 3e-9, 1e-9, 1e-11, 1e-14}) {
    for (const int counter : {0, 1}) {
      for (const double part : {0.3, 1e-3}) {
        for (const bool ring : {false, true}) {
          if (ring && counter == 1 && flow < 1e-7) {
            continue;  // their rounding, 1e-4 K, is too coarse for differences
          }
          const auto [walls, gases] = closed_group({flow, part * flow, 2.0 * flow}, counter, ring);
          expect_slopes(walls, gases, 2e-3);
        }
      }
    }
  }
}

// Each stream's mean along its walls, and the heat it takes up, against its own
// equation: C rise = sum UA (T_far - T_mean), T_far fixed or the other's mean. In
// closed form for a lone wall, from the slices beside one that passes nothing, and
// folded.
TEST(WallSet, MeansAndHeatsOfTheStreams) {
  for (bool cf : {false, true}) {
    for (double NTU : {1e-4, 0.05, 1.0, 4.0, 60.0}) {
      for (double C_b : {0.3, 1.0, 2.5}) {
        std::vector<WallOnStreams> walls = {{0, 1, NTU, 1.0, C_b, 800.0, cf, 1.0}};
        const auto lone = heat_of(walls);
        walls.push_back({0, -1, 0.0, 1.0, kInf, 10.0, false, 1.0});
        const auto sliced = heat_of(walls);
        for (std::size_t i = 0; i < 2; ++i) {
          EXPECT_NEAR(lone.T_mean[i], sliced.T_mean[i], 1e-10) << NTU << " " << C_b << cf;
          EXPECT_NEAR(lone.heat[i], sliced.heat[i], 1e-10) << NTU << " " << C_b << cf;
        }
        // Inlets at 0: the wall's heat is UA times the difference of the means.
        EXPECT_NEAR(lone.Q[0], NTU * (800.0 + lone.T_mean[0] - lone.T_mean[1]),
                    1e-10 * NTU * 800.0 + 1e-12);
        EXPECT_NEAR(lone.heat[1], lone.Q[0], 1e-12 * 800.0);
        EXPECT_NEAR(lone.heat[0], -lone.Q[0], 1e-12 * 800.0);
        expect_slopes({{0, 1, NTU, 1.0, C_b, 800.0, cf, 1.0}}, 1e-6);
      }
    }
  }
  const std::vector<WallOnStreams> ring = {{0, 1, 0.3, 1.0, 0.6, 500.0, false, 1.0},
                                           {0, 1, 0.2, 1.0, 0.6, 500.0, true, 1.0},
                                           {1, -1, 0.4, 0.6, kInf, -200.0, false, 1.0}};
  const auto r = heat_of(ring);
  EXPECT_NEAR(r.Q[0] + r.Q[1], 0.5 * (500.0 + r.T_mean[0] - r.T_mean[1]), 1e-10);
  EXPECT_NEAR(r.Q[2], 0.4 * (-200.0 + r.T_mean[1]), 1e-10);
  EXPECT_NEAR(r.heat[1], r.Q[0] + r.Q[1] - r.Q[2], 1e-10);
}

// What gas next to rest takes up is its own rise; as the difference of its walls'
// heats it is their rounding.
TEST(WallSet, TheHeatOfAStreamNextToRestIsItsOwn) {
  const double C = 1e-13;
  const auto r = heat_of({{0, -1, 3.0, C, kInf, -900.0, false, 1.0},
                          {0, -1, 1.0, C, kInf, 300.0, false, 1.0}});
  const double rise = (3.0 * 900.0 - 300.0) / 4.0;
  EXPECT_NEAR(r.heat[0], C * rise, 1e-9 * C * rise);
  EXPECT_NEAR(r.T_mean[0], rise, 1e-9 * rise);
}
