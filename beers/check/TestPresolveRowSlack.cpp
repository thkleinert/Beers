// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The slack of a row that presolve may ignore (Presolver::isRowSlackNegligible).
//
// Every row of the model has one criterion that decides, and the largest
// negligible slack follows from it by hand.  The test asks a little below and
// a little above that limit, so a criterion that is missing, or that has
// another tolerance, fails.

#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

#include "beers/lp_data/BeersOptions.h"
#include "beers/lp_data/HighsLp.h"
#include "beers/presolve/Presolver.h"
#include "TestUtil.hpp"

namespace {

const double kInf = kHighsInf;

struct Entry {
  HighsInt row, col;
  double value;
};

// min 1000 x4 + 1e6 x5 subject to rows r0, .., r7 with the entries below
HighsLp model() {
  const std::vector<Entry> entries = {
      {0, 0, 0.5}, {0, 1, 1},     // the column itself, in its own unit
      {1, 1, 1},   {1, 2, 1},     // another row of x2: r2
      {2, 2, 100}, {2, 3, 1},
      {3, 3, 1},   {3, 4, -1},    // the objective, on the last column
      {4, 5, 1},   {4, 1, 1},     // x5 is fixed: its cost does not count
      {5, 6, 0.01},{5, 1, 1},     // x6 is fixed, but keeps its unit
      {6, 7, 1},   {6, 1, 1},     // x7 has a tiny box: r7 counts in full
      {7, 7, 1e4}, {7, 3, 1}};
  HighsLp lp;
  lp.num_col_ = 8;
  lp.num_row_ = 8;
  lp.col_cost_ = {0, 0, 0, 0, 1000, 1e6, 0, 0};
  lp.col_lower_ = {0, 0, 0, -kInf, 0, 2, 3, 0};
  lp.col_upper_ = {10, kInf, 10, kInf, 10, 2, 3, 1e-12};
  lp.row_lower_.assign(8, -kInf);
  lp.row_upper_.assign(8, 5);
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = {0};
  for (HighsInt col = 0; col < lp.num_col_; ++col) {
    for (const Entry& e : entries)
      if (e.col == col) {
        lp.a_matrix_.index_.push_back(e.row);
        lp.a_matrix_.value_.push_back(e.value);
      }
    lp.a_matrix_.start_.push_back(HighsInt(lp.a_matrix_.index_.size()));
  }
  return lp;
}

}  // namespace

int main() {
  using beers_test::check;
  HighsLp lp = model();
  BeersOptions options;
  options.output_flag = false;
  presolve::Presolver presolve;
  if (!presolve.okSetInput(lp, options, -1)) {
    check(false, "okSetInput");
    return 1;
  }
  const double tol = options.primal_feasibility_tolerance;
  struct Case {
    HighsInt row;
    double limit;  // the largest negligible slack
    const char* what;
  };
  const std::vector<Case> cases = {
      {0, 0.5 * tol, "a move of x0 beyond the tolerance"},
      {1, tol / 100, "100 times the move of x2 in r2"},
      {3, tol / 1000, "1000 times the move of x4 in the objective"},
      {4, tol, "x5 is fixed"},
      {5, 0.01 * tol, "what x6 cannot take up, in its unit"},
      {6, tol / 1e4, "many columns like x7 can each use up their box"}};
  for (const Case& c : cases) {
    const std::string name = "r" + std::to_string(c.row) + ", " + c.what;
    const bool below = presolve.isRowSlackNegligible(c.row, 0.9 * c.limit);
    const bool above = presolve.isRowSlackNegligible(c.row, 1.1 * c.limit);
    std::printf("%s: limit %g, below %d, above %d\n", name.c_str(), c.limit,
                int(below), int(above));
    check(below, name + ": negligible below the limit");
    check(!above, name + ": not negligible above the limit");
    // No slack, or none that is known, is nothing to ignore.
    check(presolve.isRowSlackNegligible(c.row, 0.0) &&
              presolve.isRowSlackNegligible(c.row, -1.0) &&
              presolve.isRowSlackNegligible(
                  c.row, std::numeric_limits<double>::quiet_NaN()),
          name + ": no slack");
    check(!presolve.isRowSlackNegligible(c.row, kInf), name + ": infinite");
  }
  return beers_test::failures ? 1 : 0;
}
