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

#include <chrono>

#include <beers/util/env_snapshot.h>

namespace beers { namespace core {

/// DEFAULT ON.  Every heuristic budget is denominated in work rather than wall
/// clock, at every thread count. This does not serialize parallel scheduling.
/// BEERS_DETERMINISTIC=0 restores the old wall-clock behaviour.  Read once
/// per solve (env_snapshot.h).
/// (default-flip measurement + known calibration limitation:
/// docs/determinism.md)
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

}}  // namespace beers::core

#endif
