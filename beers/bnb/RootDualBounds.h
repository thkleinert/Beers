// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The proof row of the root's dual lower bounds
// (BranchAndBoundData::rootPairDualLowerBounds; docs:
// lambda_bound_tightening.md, "Lower bounds under the cutoff at the root").
#ifndef BEERS_BNB_ROOT_DUAL_BOUNDS_H_
#define BEERS_BNB_ROOT_DUAL_BOUNDS_H_

#include <vector>

#include "beers/lp_data/HighsLp.h"

namespace beers {
namespace bnb {

// The lower bound that the row multipliers `row_dual` prove for column j
// over the rows' sides and the columns' bounds of `lp` (column-wise):
// x_j = y^T A x + d^T x with d = e_j - A^T y recomputed here.  A multiplier
// on a row side at infinity is dropped (d absorbs it).  A reduced cost on a
// column side at infinity is taken as zero when its magnitude is at most
// `tiny` (the dual feasibility tolerance: a tolerance-based claim); a
// larger one leaves no bound (-inf).  `y` and `d` are workspace.
double proofLowerBound(const HighsLp& lp, HighsInt j,
                       const std::vector<double>& row_dual, double tiny,
                       std::vector<double>& y, std::vector<double>& d);

}  // namespace bnb
}  // namespace beers

#endif  // BEERS_BNB_ROOT_DUAL_BOUNDS_H_
