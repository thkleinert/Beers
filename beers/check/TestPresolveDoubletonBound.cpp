// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// A doubleton equation deletes one column and hands its bounds to the other
// (Presolver::doubletonEq).  In 1e8 s = t with 0 <= s <= 1 and
// 4 <= t <= 1e8 - 4 the bounds of s become 4e-8 and 1 - 4e-8.  They are
// tighter by less than the feasibility tolerance (1e-7 here), but without them
// t can pass its own by 4.  s belongs to a complementarity pair with a column
// z, so t is the column that goes.

#include <cmath>

#include "TestUtil.hpp"
#include "beers/lp_data/BeersOptions.h"
#include "beers/lp_data/HighsLp.h"
#include "beers/presolve/PostsolveStack.h"
#include "beers/presolve/Presolver.h"

namespace {

void checkBounds() {
  using beers_test::check;
  // columns t, s, z, w; rows 1e8 s - t = 0, 1e-3 t + s + z + w <= 1e5
  HighsLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 2;
  lp.col_cost_ = {0, -1, -1, -2};
  lp.col_lower_ = {4, 0, 0, 0};
  lp.col_upper_ = {1e8 - 4, 1, 3, 1};
  lp.row_lower_ = {0, -kHighsInf};
  lp.row_upper_ = {0, 1e5};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = {0, 2, 4, 5, 6};
  lp.a_matrix_.index_ = {0, 1, 0, 1, 1, 1};
  lp.a_matrix_.value_ = {-1, 1e-3, 1e8, 1, 1, 1};
  lp.bilevel_.pairs.push_back({1, 2});
  BeersOptions options;
  options.output_flag = false;
  HighsTimer timer;
  timer.start();
  presolve::Presolver presolve;
  // The limit of one reduction stops presolve after the equation.
  if (!presolve.okSetInput(lp, options, 1, &timer)) {
    check(false, "okSetInput");
    return;
  }
  presolve::PostsolveStack stack;
  stack.initializeIndexMaps(lp.num_row_, lp.num_col_);
  presolve.run(stack);
  bool t = false, s = false;
  for (HighsInt col = 0; col < lp.num_col_; ++col) {
    t = t || stack.getOrigColIndex(col) == 0;
    if (stack.getOrigColIndex(col) != 1) continue;
    s = true;
    check(std::fabs(lp.col_lower_[col] - 4e-8) <= 1e-15, "lower bound of s");
    check(std::fabs(lp.col_upper_[col] - (1 - 4e-8)) <= 1e-15,
          "upper bound of s");
  }
  check(s && !t, "presolve deletes t and keeps s");
}

}  // namespace

int main() {
  checkBounds();
  return beers_test::failures ? 1 : 0;
}
