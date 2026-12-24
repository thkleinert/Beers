// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// ------------------------------------------------------------------------------
/// @file
/// @brief  Parameter names for the MIP Solvers.
// ------------------------------------------------------------------------------

#ifndef UTIL_SOLVER_PARAMETERS_CCT
#define UTIL_SOLVER_PARAMETERS_CCT 1

// ------------------------------------------------------------------------------
// class definitions
// ------------------------------------------------------------------------------
namespace beers
{
  namespace util
  {
    // Integer valued parameters
    enum class SolverIntParam: unsigned int
      {
       OUTPUT_FLAG,
       PRESOLVE,
       NUM_THREADS,
       LP_METHOD,   // 0 = automatic, 1 = primal simplex, 2 = dual simplex, 3 = barrier
      }; // SolverIntParam

    enum class SolverRealParam: unsigned int
      {
       TIME_LIMIT,
      }; // SolverRealParam
  } // namespace util
} // namespace beers

#endif // UTIL_SOLVER_PARAMETERS_CCT

// Local Variables:
// mode:C++
// End:
