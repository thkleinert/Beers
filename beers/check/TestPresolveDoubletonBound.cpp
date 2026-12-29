// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// A doubleton equation deletes one column and hands its bounds to the other
// (Presolver::doubletonEq).  Here a s = t deletes t, because s belongs to a
// complementarity pair, and 0 <= s <= 1.
//
// - With a = 1e10, 4 <= t <= a - 4 gives s the bounds 4e-10 and 1 - 4e-10.
//   They are tighter by far less than the feasibility tolerance (1e-7 here),
//   but without them t can pass its own by 4.  Postsolve must know them: at
//   such a bound of s it is t that is nonbasic.
// - With a = 0.01, a bound of t can put s outside [0, 1] while the equation
//   itself holds within the tolerance.  By less than the tolerance this is
//   rounding, and the bounds of s meet; by more, the model is infeasible.

#include <cmath>
#include <string>
#include <vector>

#include "TestUtil.hpp"
#include "beers/lp_data/BeersOptions.h"
#include "beers/lp_data/HighsLp.h"
#include "beers/presolve/PostsolveStack.h"
#include "beers/presolve/Presolver.h"
#include "lp_data/HighsSolution.h"

namespace {

using beers_test::check;

struct Presolved {
  HighsLp lp;
  presolve::PostsolveStack stack;
  BeersOptions options;
  HighsModelStatus status = HighsModelStatus::kNotset;
  HighsInt s = -1;       // the presolved column of s
  bool deleted = false;  // t is gone
};

// Columns t, s, z, w; rows a s - t = 0 and 1e-3 t + s + z + w <= rhs, which
// is not redundant.
void presolveModel(double a, double t_lower, double t_upper, Presolved& p) {
  HighsLp& lp = p.lp;
  lp.num_col_ = 4;
  lp.num_row_ = 2;
  lp.col_cost_ = {0, -1, -1, -2};
  lp.col_lower_ = {t_lower, 0, 0, 0};
  lp.col_upper_ = {t_upper, 1, 3, 1};
  lp.row_lower_ = {0, -kHighsInf};
  lp.row_upper_ = {0, 1e-3 * a + 1};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = {0, 2, 4, 5, 6};
  lp.a_matrix_.index_ = {0, 1, 0, 1, 1, 1};
  lp.a_matrix_.value_ = {-1, 1e-3, a, 1, 1, 1};
  lp.bilevel_.pairs.push_back({1, 2});
  p.options.output_flag = false;
  HighsTimer timer;
  timer.start();
  presolve::Presolver presolve;
  // The limit of one reduction stops presolve after the equation.
  if (!presolve.okSetInput(lp, p.options, 1, &timer)) {
    check(false, "okSetInput");
    return;
  }
  p.stack.initializeIndexMaps(lp.num_row_, lp.num_col_);
  p.status = presolve.run(p.stack);
  p.deleted = true;
  for (HighsInt col = 0; col < lp.num_col_; ++col) {
    if (p.stack.getOrigColIndex(col) == 0) p.deleted = false;
    if (p.stack.getOrigColIndex(col) == 1) p.s = col;
  }
}

void checkBounds(const std::string& what, double a, double t_lower,
                 double t_upper, double s_lower, double s_upper) {
  Presolved p;
  presolveModel(a, t_lower, t_upper, p);
  check(p.deleted && p.s >= 0, what + ": presolve deletes t and keeps s");
  if (p.s < 0) return;
  check(std::fabs(p.lp.col_lower_[p.s] - s_lower) <= 1e-15,
        what + ": lower bound of s");
  check(std::fabs(p.lp.col_upper_[p.s] - s_upper) <= 1e-15,
        what + ": upper bound of s");
}

// s nonbasic at one of its new bounds.
void checkPostsolve(bool at_upper) {
  const std::string what = at_upper ? "postsolve, upper" : "postsolve, lower";
  Presolved p;
  presolveModel(1e10, 4, 1e10 - 4, p);
  if (p.s < 0) return check(false, what + ": s is kept");
  const HighsBasisStatus bound =
      at_upper ? HighsBasisStatus::kUpper : HighsBasisStatus::kLower;
  HighsSolution solution;
  solution.value_valid = solution.dual_valid = true;
  solution.col_value = p.lp.col_lower_;
  solution.col_dual.assign(size_t(p.lp.num_col_), 0);
  solution.row_value.assign(size_t(p.lp.num_row_), 0);
  solution.row_dual.assign(size_t(p.lp.num_row_), 0);
  HighsBasis basis;
  basis.valid = true;
  basis.col_status.assign(size_t(p.lp.num_col_), HighsBasisStatus::kLower);
  basis.row_status.assign(size_t(p.lp.num_row_), HighsBasisStatus::kBasic);
  if (at_upper) solution.col_value[p.s] = p.lp.col_upper_[p.s];
  solution.col_dual[p.s] = at_upper ? -1 : 1;
  basis.col_status[p.s] = bound;
  p.stack.undo(p.options, solution, basis);
  check(std::fabs(solution.col_value[0] - (at_upper ? 1e10 - 4 : 4)) <= 1e-5,
        what + ": t at its bound");
  check(basis.col_status[0] == bound, what + ": t is nonbasic there");
  check(basis.col_status[1] == HighsBasisStatus::kBasic, what + ": s is basic");
  check(solution.col_dual[1] == 0, what + ": s has no reduced cost");
}

}  // namespace

int main() {
  checkBounds("tighter", 1e10, 4, 1e10 - 4, 4e-10, 1 - 4e-10);
  checkPostsolve(false);
  checkPostsolve(true);
  checkBounds("above", 0.01, 0.01 + 5e-10, 2, 1, 1);
  checkBounds("below", 0.01, -1, -5e-10, 0, 0);
  Presolved p;
  presolveModel(0.01, 0.01 + 5e-8, 2, p);
  check(p.status == HighsModelStatus::kInfeasible, "far above: infeasible");
  return beers_test::failures ? 1 : 0;
}
