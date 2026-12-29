// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The feasibility test of a column value or a row activity against its
///         two sides, shared by every check of a point in original units
///         (BranchAndBound::solutionFeasible, InstanceCheck), so that they
///         cannot disagree on a point.
// -----------------------------------------------------------------------------

#ifndef BEERS_BNB_SIDE_VIOLATION_H_
#define BEERS_BNB_SIDE_VIOLATION_H_

// 0 if lower <= value <= upper within `tol`, else the distance.  The sides are
// moved by `tol` and compared with the value; the distance is not compared with
// `tol`.  Where one unit in the last place of a side exceeds `tol` (sides of
// about 1e10), the second form refuses points that are as good as doubles
// allow.  `value` is a rounded sum for the same reason.
inline double sideViolation(double value, double lower, double upper,
                            double tol) {
  if (value < lower - tol) return lower - value;
  if (value > upper + tol) return value - upper;
  return 0.0;
}

#endif  // BEERS_BNB_SIDE_VIOLATION_H_
