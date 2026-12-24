// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

/**
 *  @file   det_effort.hpp
 *  @brief  Deterministic effort accounting (BEERS_DETERMINISTIC).
 *
 *  Deterministic mode denominates bilevel phase and pool allowances in
 *  LP work, independently of elapsed preparation or phase wall time.
 *  The policy conversion below retains historical nominal budget constants.
 *  The work unit is the solver object's HEkk tick.  The bilevel driver
 *  retains the requested thread count: work budgets alone do not make
 *  parallel scheduling deterministic. The global wall deadline can truncate
 *  work. See docs/determinism.md for the precise repeatability scope.
 */
#ifndef BEERS_UTIL_DET_EFFORT_HPP_
#define BEERS_UTIL_DET_EFFORT_HPP_

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>

#include <beers/util/env_snapshot.h>

namespace beers { namespace util {

/// DEFAULT ON.  Every heuristic budget is denominated in work rather than wall
/// clock, at every thread count. This does not serialize parallel scheduling.
/// BEERS_DETERMINISTIC=0 budgets them in wall-clock seconds.  Read once
/// per solve (env_snapshot.h).
/// (why work, and the calibration's limits: docs/determinism.md, "Why
/// budgets are work" and "Calibration")
inline bool
det_effort()
{
  const ::beers::util::EnvSnapshot* s = ::beers::util::env_snapshot_of_solve();
  return s ? s->deterministic : ::beers::util::env_snapshot().deterministic;
}

/// Policy work units per nominal budget second; historical HEkk calibration.
/// BEERS_TICKS_PER_SEC, read once per solve (env_snapshot.h).
inline double
det_ticks_per_sec()
{
  const ::beers::util::EnvSnapshot* s = ::beers::util::env_snapshot_of_solve();
  return s ? s->ticks_per_sec : ::beers::util::env_snapshot().ticks_per_sec;
}

/// Effort a run has spent since it began, in the seconds every budget here is
/// written in: the WORK it did (simplex ticks at the calibrated rate) under
/// deterministic mode, elapsed wall otherwise.  `ticks_since_start` must be a
/// DELTA from the same instant `wall_start` marks -- passing a cumulative
/// counter charges the whole process history to this run.
///
inline double
effort_secs(double ticks_since_start,
            const std::chrono::steady_clock::time_point& wall_start)
{
  return det_effort()
    ? ticks_since_start / det_ticks_per_sec()
    : std::chrono::duration<double>(
        std::chrono::steady_clock::now() - wall_start).count();
}

// The work of a MIP solve a heuristic runs -- a PADM MIP block solve, a
// stock sub-MIP heuristic -- in LP work units:
// the larger of the MIP's joint-LP work reading and a charge per LP
// iteration of the solve.  It is what such a solve charges the heuristic
// ledger (beers/docs/heuristics.md, "The heuristic ledger"); it never
// enters W.  The joint LP alone misses most of a MIP solve (its presolve,
// separation, propagation and node handling): against wall time it read
// 0.03-0.34 of the calibrated rate on six instances.  The charge per
// iteration is fitted to the wall time per LP iteration of PADM block
// solves under -r mip-lp with the block's sub-MIPs, probing and
// enumeration off, on ten instances of 2 000 to 1 454 686 block nonzeros:
// 0.8e-4 to 3.4e-4 s up to about 55 000 nonzeros, then growing with the
// size (bmilplib_210_2 5.8e-4 s at 64 580, air04-0.100000 2.0e-4 s at
// 72 965, bmilplib_360_4 1.3e-3 s at 189 338, xuLarge1000-3 4.7e-3 s at
// 1 454 686).  The fit max(2e-4 s, 6e-9 s x nonzeros), at the calibrated
// 2.1e8 ticks per second, lies within 0.4x to 2.6x of the wall time on all
// ten; on the stock heuristics' sub-MIPs measured on the benchmark
// instances it
// lay within 0.05x (presolve-heavy sub-MIPs) and 10x (sub-MIPs of a few
// hundred rows, 0.1 s each) of their wall.  It reads only counts the MIP
// solver reports and the model's size, so it is deterministic.  The
// constants are a fit: they hold for the LP engine, the MIP solver's
// internals and the machine they were measured on, and move with any of
// them (docs/determinism.md, "Calibration": the tick constants are
// calibrated on one machine).
constexpr double kMipTicksPerIterationFloor = 42000.0;
constexpr double kMipTicksPerIterationNnz = 1.26;
inline double
mip_ticks_per_iteration(double nnz)
{
  return std::max(kMipTicksPerIterationFloor, kMipTicksPerIterationNnz * nnz);
}
inline double
mip_solve_work(double joint_lp_ticks, double lp_iterations, double nnz)
{
  return std::max(joint_lp_ticks, lp_iterations * mip_ticks_per_iteration(nnz));
}

// The LP iteration limit that makes a MIP solve's work reach at most
// `tick_clamp` through its iterations: the charge per iteration of
// mip_solve_work turned around.  It is enforced inside the MIP's LPs (each
// simplex solve is capped at the iterations left), so a long root LP stops
// at the clamp too.
inline std::int64_t
mip_iteration_limit(double tick_clamp, double nnz)
{
  const double limit = std::ceil(tick_clamp / mip_ticks_per_iteration(nnz));
  return limit >= 9e18 ? std::numeric_limits<std::int64_t>::max()
                       : std::max<std::int64_t>(1, std::int64_t(limit));
}

}}  // namespace beers::util

#endif
