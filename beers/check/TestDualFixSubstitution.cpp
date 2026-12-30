// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Dual-fixing substitution in MIP presolve (HiGHS #3404, the early exit
// only; Achterberg et al., section 4.4): a column y with one down-lock row
// r, which a binary z of r makes redundant at z = 0 and which forces y to
// its upper bound at z = 1, is replaced by y = upper * z.  Only a binary
// column of r can take y's place, so on a row without an integer column the
// substitution returns at once.
//
// The model: min -5 z + 2 y + u with y in [0, 5], u and w binary,
//   r0: -2 z - u - w >= -2,   r: y - 2 z >= 0,   s: 2 y - 3 w <= 1.
// s tightens y's upper bound to 2, and r is y's only down-lock.  With z
// binary, dual fixing substitutes y = 2 z; with z continuous in [0, 1] (the
// model is still a MIP through u and w), r holds no integer column and y
// stays.  The other rules that can be switched off are off, so that dual
// fixing is the rule that removes y; with dual fixing off as well, the
// binary case keeps its three rows and three columns (the control; a build
// without the substitution fails the first case).  The presolved sizes and
// the optima (0 with z binary, where z = 1 is infeasible; -0.5 with z
// continuous: z = 0.5, y = 1, w = 1) are stored results.
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "beers/lp_data/Highs.h"
#include "TestUtil.hpp"

namespace {

const double kInf = kHighsInf;

// Columns z, y, u, w; rows r0, r, s (see the head of the file).
HighsLp model(bool zBinary) {
  HighsLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 3;
  lp.col_cost_ = {-5.0, 2.0, 1.0, 0.0};
  lp.col_lower_ = {0.0, 0.0, 0.0, 0.0};
  lp.col_upper_ = {1.0, 5.0, 1.0, 1.0};
  lp.integrality_ = {zBinary ? HighsVarType::kInteger
                             : HighsVarType::kContinuous,
                     HighsVarType::kContinuous, HighsVarType::kInteger,
                     HighsVarType::kInteger};
  lp.row_lower_ = {-2.0, 0.0, -kInf};
  lp.row_upper_ = {kInf, kInf, 1.0};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 3, 5, 7};
  lp.a_matrix_.index_ = {0, 2, 3, 0, 1, 1, 3};
  lp.a_matrix_.value_ = {-2.0, -1.0, -1.0, -2.0, 1.0, 2.0, -3.0};
  return lp;
}

// Presolves the model with the rules in ruleOff switched off and checks the
// presolved model's size; then solves it and checks the optimum.
void checkCase(bool zBinary, HighsInt ruleOff, const std::string& what,
               HighsInt numCol, HighsInt numRow, double optimum) {
  Highs highs;
  highs.setOptionValue("output_flag", false);
  highs.setOptionValue("presolve_rule_off", ruleOff);
  highs.passModel(model(zBinary));
  highs.presolve();
  const HighsLp& reduced = highs.getPresolvedLp();
  std::printf("z %s, %s: presolve %s, %d columns, %d rows\n",
              zBinary ? "binary" : "continuous", what.c_str(),
              highs.presolveStatusToString(highs.getModelPresolveStatus())
                  .c_str(),
              int(reduced.num_col_), int(reduced.num_row_));
  beers_test::check(
      reduced.num_col_ == numCol && reduced.num_row_ == numRow,
      std::string("presolved size, z ") + (zBinary ? "binary" : "continuous") +
          ", " + what);
  highs.run();
  const double obj = highs.getInfo().objective_function_value;
  std::printf("  optimum %.9g\n", obj);
  beers_test::check(
      highs.getModelStatus() == HighsModelStatus::kOptimal &&
          std::fabs(obj - optimum) <= 1e-9,
      std::string("optimum, z ") + (zBinary ? "binary" : "continuous") +
          ", " + what);
}

}  // namespace

int main() {
  const HighsInt allOff = (1 << (kPresolveRuleMax + 1)) -
                          (1 << kPresolveRuleFirstAllowOff);
  const HighsInt onlyDualFixing = allOff & ~(1 << kPresolveRuleDualFixing);
  // z binary: dual fixing substitutes x = 2 z, and presolve empties the model
  checkCase(true, onlyDualFixing, "dual fixing on", 2, 2, 0.0);
  // control: without dual fixing nothing is removed
  checkCase(true, allOff, "dual fixing off", 3, 3, 0.0);
  // z continuous: r has no integer column, nothing is substituted
  checkCase(false, onlyDualFixing, "dual fixing on", 3, 3, -0.5);
  return beers_test::failures ? 1 : 0;
}
