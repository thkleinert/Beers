// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The caller's check of the point a MIP solve reports.
///
///         BranchAndBound judges a point on the model it was given.  For a
///         bilevel instance that is the KKT model, which is built behind the
///         bilevel presolve and has its column boxes: a box this presolve got
///         wrong is wrong there as well.  The caller holds the instance and
///         checks the point against that (InstanceCheck, beers/core).
// -----------------------------------------------------------------------------

#ifndef BEERS_BNB_INSTANCE_POINT_CHECK_H_
#define BEERS_BNB_INSTANCE_POINT_CHECK_H_

#include <string>
#include <vector>

// The largest violation of each kind beyond the tolerance, and the place of the
// largest of all ("upper bound of x by 1.5"; empty: the point passes).
struct InstancePointViolation {
  double bound = 0.0;
  double integrality = 0.0;
  double row = 0.0;
  std::string worst;

  // The `Reason` row of the solving report for a point that fails.
  std::string reason() const {
    return "numerical trouble: the reported point violates the instance (" +
           worst + ")";
  }
};

class InstancePointCheck {
 public:
  virtual ~InstancePointCheck() = default;
  // `col_value` is a point of the model the solve was given.
  virtual InstancePointViolation check(const std::vector<double>& col_value,
                                       double tolerance) const = 0;
};

#endif  // BEERS_BNB_INSTANCE_POINT_CHECK_H_
