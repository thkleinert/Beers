// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  Traits for the time measurement of the bilevel solver.
// -----------------------------------------------------------------------------

#ifndef TIME_TRAITS_CCT
#define TIME_TRAITS_CCT 1

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

#include <chrono>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace beers
{

  /**
   *  @struct  TimeTraits
   *
   *  @brief  Traits for the time measurement of the bilevel solver.
   */
  //  steady_clock, not system_clock: every TimePoint in this solver is used
  //  ONLY as one end of a duration -- elapsed time, remaining budget, a
  //  deadline check -- and none is ever formatted as a calendar time.  A
  //  system_clock step (NTP, manual set, container clock sync) therefore has
  //  no upside here and two failure modes: a backwards step inflates
  //  remaining_time so PADM outlives the caller's -t, and a forwards step
  //  fires the terminator's hard wall stop early.
  struct TimeTraits
  {
    using Real         = double;
    using TimePoint    = std::chrono::time_point<std::chrono::steady_clock>;
    using TimeDuration = std::chrono::duration<Real>;

  }; // struct TimeTraits

} // namespace beers

#endif // TIME_TRAITS_CCT

// Local Variables:
// mode:C++
// End:
