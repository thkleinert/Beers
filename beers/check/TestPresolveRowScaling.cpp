// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Scaling a stored row (Presolver::scaleRow) keeps the row and its
// explicit dual bounds consistent (the scaleStoredRow part of HiGHS #3286).
//
// Scaling row r by s multiplies its sides by s and divides its dual by s.
// The explicit dual bounds only carry signs (a <= row has dual bounds
// [-inf, 0], a >= row [0, inf], an equation or ranged row [-inf, inf]),
// so for s > 0 they stay and for s < 0 they are negated and swapped: a <=
// row becomes a >= row with dual bounds [0, inf].  A negative scale that is
// not a power of two also adds the row's terms to the implied dual bounds
// of its columns again with these bounds, so swapped but not negated
// bounds would put -inf or NaN there.
//
// Each case scales one row of a small LP on a fresh presolver by one of
// -3, -2, 0.5 and 3 and checks the sides, the coefficients and the dual
// bounds of the row.
//
// The final scaling (Presolver::scaleMIP) brings the largest entry of a
// row, then of a column, to about 1 by a power of two, and leaves the row or
// column as it is where that would put an entry at or below
// small_matrix_value: an entry on a free or wide column that is dropped
// changes the feasible set, however small it is.  The model holds rows and a
// column whose entries span more than 1 / small_matrix_value and rows that
// are scaled.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

#include "beers/lp_data/BeersOptions.h"
#include "beers/lp_data/HighsLp.h"
#include "beers/presolve/Presolver.h"
#include "TestUtil.hpp"

namespace {

const double kInf = kHighsInf;

// min 0 subject to
//   r0:      x0 + 2 x1 <= 4
//   r1:      x0 -   x1 >= -1
//   r2: 1 <= x0 +   x1 <= 3
//   r3:      x0 + 3 x1 =  2
//   0 <= x0, x1 <= 10
HighsLp model() {
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 4;
  lp.col_cost_ = {0, 0};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {10, 10};
  lp.row_lower_ = {-kInf, -1, 1, 2};
  lp.row_upper_ = {4, kInf, 3, 2};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = {0, 4, 8};
  lp.a_matrix_.index_ = {0, 1, 2, 3, 0, 1, 2, 3};
  lp.a_matrix_.value_ = {1, 1, 1, 1, 2, -1, 1, 3};
  return lp;
}

// The sign of a dual bound: -1 for -inf or a negative value, 0 for zero,
// 1 for inf or a positive value.
int sign(double v) { return v < 0 ? -1 : (v > 0 ? 1 : 0); }

// min 0 over free x0, .., x4 subject to
//   r0: 4e9 x0 + x1    = 1    (2^-32 would put the entry of x1 at 2.3e-10)
//   r1: 1e10 x2 + 2 x4 <= 3   (2^-33 would put the entry of x4 at 2.3e-10)
//   r2: 4 x1 + 8 x3    <= 5   (scaled by 1/8)
//   r3: 2 x3           <= 4   (scaled by 1/2)
//   r4: 2e-9 x2 + x4   <= 1   (2^-33 on column x2 would lose this entry)
HighsLp wideModel() {
  HighsLp lp;
  lp.num_col_ = 5;
  lp.num_row_ = 5;
  lp.col_cost_.assign(5, 0);
  lp.col_lower_.assign(5, -kInf);
  lp.col_upper_.assign(5, kInf);
  lp.row_lower_ = {1, -kInf, -kInf, -kInf, -kInf};
  lp.row_upper_ = {1, 3, 5, 4, 1};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = {0, 1, 3, 5, 7, 9};
  lp.a_matrix_.index_ = {0, 0, 2, 1, 4, 2, 3, 1, 4};
  lp.a_matrix_.value_ = {4e9, 1, 4, 1e10, 2e-9, 8, 2, 2, 1};
  return lp;
}

void checkFinalScaling() {
  using beers_test::check;
  HighsLp lp = wideModel();
  BeersOptions options;
  options.output_flag = false;
  presolve::Presolver presolve;
  if (!presolve.okSetInput(lp, options, -1)) {
    check(false, "final scaling: okSetInput");
    return;
  }
  presolve::PostsolveStack stack;
  stack.initializeIndexMaps(lp.num_row_, lp.num_col_);
  presolve.scaleMIP(stack);
  // The entries after the rows, then the columns: r0, r1, r4 and x2 keep
  // their scale, r2 is multiplied by 1/8 and r3 by 1/2; column x0 is then
  // multiplied by 2^-32 and column x4 (largest entry 2) by 1/2.
  const std::vector<std::vector<std::pair<HighsInt, double>>> expected = {
      {{0, 4e9 * std::exp2(-32)}, {1, 1}},
      {{2, 1e10}, {4, 1}},
      {{1, 0.5}, {3, 1}},
      {{3, 1}},
      {{2, 2e-9}, {4, 0.5}}};
  for (HighsInt row = 0; row < lp.num_row_; ++row) {
    std::vector<HighsInt> index;
    std::vector<double> value;
    presolve.getRowEntries(row, index, value);
    std::vector<std::pair<HighsInt, double>> entries;
    for (size_t j = 0; j < index.size(); ++j) {
      std::printf("scaled r%d x%d: %g\n", int(row), int(index[j]), value[j]);
      entries.push_back({index[j], value[j]});
    }
    std::sort(entries.begin(), entries.end());
    check(entries == expected[size_t(row)],
          "final scaling: entries of r" + std::to_string(row));
  }
}

}  // namespace

int main() {
  using beers_test::check;
  const HighsLp original = model();
  for (HighsInt row = 0; row < original.num_row_; ++row) {
    for (double scale : {-3.0, -2.0, 0.5, 3.0}) {
      HighsLp lp = model();
      BeersOptions options;
      options.output_flag = false;
      presolve::Presolver presolve;
      const std::string name =
          "row " + std::to_string(row) + " scale " + std::to_string(scale);
      if (!presolve.okSetInput(lp, options, -1)) {
        check(false, name + ": okSetInput");
        continue;
      }
      const std::pair<double, double> before = presolve.getRowDualBounds(row);
      presolve.scaleRow(row, scale);
      const std::pair<double, double> after = presolve.getRowDualBounds(row);

      // The sides: multiplied by the scale, swapped for a negative one.
      double lower = original.row_lower_[row] * scale;
      double upper = original.row_upper_[row] * scale;
      if (scale < 0) std::swap(lower, upper);
      check(lp.row_lower_[row] == lower && lp.row_upper_[row] == upper,
            name + ": sides scaled");

      // The coefficients: multiplied by the scale.
      std::vector<HighsInt> index;
      std::vector<double> value;
      presolve.getRowEntries(row, index, value);
      bool coefsOk = index.size() == 2;
      for (size_t j = 0; coefsOk && j < index.size(); ++j) {
        const HighsInt col = index[j];
        const double coef =
            original.a_matrix_.value_[original.a_matrix_.start_[col] + row];
        coefsOk = value[j] == coef * scale;
      }
      check(coefsOk, name + ": coefficients scaled");

      // The dual bounds: kept for a positive scale, negated and swapped for
      // a negative one, and in any case consistent with the new sides.
      const int lo = scale > 0 ? sign(before.first) : -sign(before.second);
      const int up = scale > 0 ? sign(before.second) : -sign(before.first);
      std::printf("%s: dual bounds [%g, %g] -> [%g, %g]\n", name.c_str(),
                  before.first, before.second, after.first, after.second);
      check(sign(after.first) == lo && sign(after.second) == up &&
                after.first <= after.second,
            name + ": dual bounds negated and swapped");
      check(!(lp.row_lower_[row] == -kInf) || after.second == 0,
            name + ": a <= row has dual upper bound 0");
      check(!(lp.row_upper_[row] == kInf) || after.first == 0,
            name + ": a >= row has dual lower bound 0");
    }
  }
  checkFinalScaling();
  return beers_test::failures ? 1 : 0;
}
