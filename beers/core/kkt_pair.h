// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The record of one column-based complementarity pair of the KKT
///         model: a follower variable at one of its bounds, complementary to
///         that bound's dual.  KktModel builds one record per pair in
///         add_complementarity_pairs and states there whether it handed the
///         pair to the MIP; the heuristics read the records through KktView.
// -----------------------------------------------------------------------------

#ifndef BEERS_CORE_KKT_PAIR_H
#define BEERS_CORE_KKT_PAIR_H 1

namespace beers
{
  namespace core
  {
    // Kind of a column-based complementarity pair: on the lower bound of
    // its primal column (VAR_LB) or on the upper bound (VAR_UB).
    enum class ComplKind { VAR_LB, VAR_UB };

    // A column-based complementarity pair: y_j at its lower bound (VAR_LB)
    // or at its upper bound (VAR_UB), complementary to that bound's dual
    // column.  The pair's primal residual is measured from bound_val, the
    // model bound of y_j on the pair's side when the pair was built.
    struct ComplColPair
    {
      int primal_col;    // y_j
      int dual_col;      // lambda_lb_j or lambda_ub_j
      ComplKind kind;    // VAR_LB or VAR_UB
      double bound_val;  // reference bound of the primal residual

      // The residual is measured from the upper bound (VAR_UB).
      bool at_upper() const { return kind == ComplKind::VAR_UB; }
    };
  } // namespace core
} // namespace beers

#endif // BEERS_CORE_KKT_PAIR_H
