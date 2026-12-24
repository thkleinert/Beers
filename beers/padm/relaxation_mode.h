// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The relaxation mode of the bilevel solve (beers::core::RelaxationMode
///         in solver.h and kkt_reformulation.h).
// -----------------------------------------------------------------------------

#ifndef BEERS_PADM_RELAXATION_MODE_H
#define BEERS_PADM_RELAXATION_MODE_H 1

namespace beers
{
  namespace padm_heuristic
  {
    /**
     *  @brief  Relaxation mode for integer/binary variables.
     *          - NONE: no relaxation.
     *          - MIP_LP: relax lower-level integer/binary to continuous (mip-lp).
     *          - LP_LP: relax both levels' integer/binary to continuous (lp-lp).
     */
    enum class RelaxationMode { NONE, MIP_LP, LP_LP };
  } // namespace padm_heuristic
} // namespace beers

#endif // BEERS_PADM_RELAXATION_MODE_H
