#pragma once

#include <cstddef>
#include <vector>

// Gas streams along common walls (#1707): the mean temperature difference over
// each wall, exact at constant conductances and capacity rates.
//
// Along the walls, x = 0..1, each stream's rise over its own inlet obeys
//   s dtheta/dx = sum over its walls of rate (drive),
//   drive       = dT + theta_a - theta_b,
// s = +1 or -1 its direction, rate = share UA / C the wall's number of transfer
// units against it (heat leaves a and enters b). Linear, with each stream's rise
// 0 at its own inlet: a boundary value problem where streams run opposite ways.
//
// Solved by doubling (the adding-doubling method of radiative transfer): what a
// thin slice of the walls lets through, turns back and keeps, from its
// exponential, then joined to itself until it is the whole wall. Every entry of
// these matrices is a share of a temperature, positive, and is formed without
// differences, so that no stream can pass the temperatures around it, and nothing
// grows as exp(NTU), the way a single exponential of the whole wall does. What the
// rounding of all slices adds up to is some 1e-16 of the heat times the NTU, 1e-15
// at worst. A wall
// that shares no stream is epsilon-NTU, in closed form.

namespace combaero {

struct StreamWall {
  int a = -1;  // its streams by number from 0; -1: a side of fixed temperature
  int b = -1;
  double rate_a = 0.0;  // share UA / C of side a's and side b's stream [-]
  double rate_b = 0.0;
  bool counterflow = false;
  double dT = 0.0;  // side a's less side b's temperature at their inlets [K]
};

struct StreamWallDrives {
  std::vector<double> drive;  // mean of a's less b's temperature, per wall [K]
  // [i][j]: of wall i's by wall j's dT [-], rate_a and rate_b [K]
  std::vector<std::vector<double>> by_dT, by_rate_a, by_rate_b;
  std::vector<double> rise;  // each stream's, from its inlet to its outlet [K]
  // [i][j]: of stream i's by the same of wall j
  std::vector<std::vector<double>> rise_by_dT, rise_by_rate_a, rise_by_rate_b;
  std::vector<double> mean;  // each stream's mean rise along the walls [K]
  std::vector<std::vector<double>> mean_by_dT, mean_by_rate_a, mean_by_rate_b;
};

// The first slice: rates times its length at most 2^-kStreamSliceBits, where
// kStreamSliceTerms terms of the exponential reach rounding. Random sets differ
// from a finer start by 1e-13 on average from 2 bits on with 8 terms, and from 6
// terms on with 5 bits (1e-8 with 3).
constexpr int kStreamSliceBits = 5;
constexpr int kStreamSliceTerms = 8;

// Without ``slopes`` the drives alone.
StreamWallDrives stream_wall_drives(std::size_t streams, const std::vector<StreamWall> &walls,
                                    bool slopes = true);

}  // namespace combaero
