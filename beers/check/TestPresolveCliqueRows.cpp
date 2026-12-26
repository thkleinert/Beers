// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Presolve rewrites an all-binary row whose binaries conflict pairwise into
// a set-packing row when it prepares the first probing pass
// (Presolver::normaliseCliqueRows, called from prepareProbing), and leaves a
// pair row as it is.
//
// Each case sets up the MIP presolve of a small model, runs prepareProbing
// and reads the rows back.  The knapsack row 3 x0 + 4 x1 + 5 x2 <= 6, in
// which any two binaries exceed the right-hand side, becomes
// x0 + x1 + x2 <= 1, whose LP relaxation is tighter; before the rewrite
// existed prepareProbing kept the knapsack row, so these checks fail there.
// A pair row keeps its form while its twin without a pair is rewritten.
// The other cases check the arithmetic of the rewrite: a >= row,
// complemented binaries, fixings to either bound, equations, the rounding
// of a fractional right-hand side, and rows that stay.

#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/lp_data/Highs.h"
#include "beers/lp_data/HighsLp.h"
#include "beers/presolve/PostsolveStack.h"
#include "beers/presolve/Presolver.h"
#include "TestUtil.hpp"

namespace {

const double kInf = kHighsInf;

// Binaries 0 .. numBin-1, then numCont continuous columns in [0, 10]; the
// rows are given column-wise by the caller.
HighsLp binaryModel(HighsInt numBin, HighsInt numCont,
                    const std::vector<double>& cost,
                    const std::vector<double>& rowLower,
                    const std::vector<double>& rowUpper,
                    const std::vector<HighsInt>& start,
                    const std::vector<HighsInt>& index,
                    const std::vector<double>& value) {
  HighsLp lp;
  lp.num_col_ = numBin + numCont;
  lp.num_row_ = static_cast<HighsInt>(rowLower.size());
  lp.col_cost_ = cost;
  lp.col_lower_.assign(lp.num_col_, 0.0);
  lp.col_upper_.assign(lp.num_col_, 1.0);
  lp.integrality_.assign(lp.num_col_, HighsVarType::kInteger);
  for (HighsInt col = numBin; col < lp.num_col_; ++col) {
    lp.col_upper_[col] = 10.0;
    lp.integrality_[col] = HighsVarType::kContinuous;
  }
  lp.row_lower_ = rowLower;
  lp.row_upper_ = rowUpper;
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = start;
  lp.a_matrix_.index_ = index;
  lp.a_matrix_.value_ = value;
  return lp;
}

// The entries of a row, ordered by column.
struct Row {
  std::vector<HighsInt> index;
  std::vector<double> value;
  double lower;
  double upper;
};

Row rowOf(const presolve::Presolver& presolve, const HighsLp& lp,
          HighsInt row) {
  Row r;
  presolve.getRowEntries(row, r.index, r.value);
  for (size_t i = 0; i < r.index.size(); ++i)
    for (size_t j = i + 1; j < r.index.size(); ++j)
      if (r.index[j] < r.index[i]) {
        std::swap(r.index[i], r.index[j]);
        std::swap(r.value[i], r.value[j]);
      }
  r.lower = lp.row_lower_[row];
  r.upper = lp.row_upper_[row];
  return r;
}

bool rowIs(const Row& r, const std::vector<HighsInt>& index,
           const std::vector<double>& value, double lower, double upper) {
  return r.index == index && r.value == value && r.lower == lower &&
         r.upper == upper;
}

void printRow(const std::string& name, const Row& r) {
  std::printf("%s: %g <=", name.c_str(), r.lower);
  for (size_t i = 0; i < r.index.size(); ++i)
    std::printf(" %+g x%d", r.value[i], static_cast<int>(r.index[i]));
  std::printf(" <= %g\n", r.upper);
}

// Sets up the MIP presolve of `lp` and runs prepareProbing on it; returns
// the rows of the presolve model afterwards and the number of reductions
// on the postsolve stack (the fixings).
struct Outcome {
  std::vector<Row> rows;
  size_t reductions = 0;
};

Outcome prepareProbing(const HighsLp& lp, const std::string& name) {
  Outcome out;
  Highs highs;
  highs.setOptionValue("output_flag", false);
  highs.passModel(lp);
  HighsCallback callback(&highs);
  HighsSolution solution;
  BranchAndBound mipsolver(callback, highs.getOptions(), lp, solution);
  mipsolver.mipdata_ =
      std::unique_ptr<BranchAndBoundData>(new BranchAndBoundData(mipsolver));
  mipsolver.mipdata_->feastol = 1e-6;
  mipsolver.mipdata_->postSolveStack.initializeIndexMaps(lp.num_row_,
                                                         lp.num_col_);
  presolve::Presolver presolve;
  if (!presolve.okSetInput(mipsolver, -1)) {
    beers_test::check(false, name + ": okSetInput");
    return out;
  }
  presolve::PostsolveStack stack;
  stack.initializeIndexMaps(lp.num_row_, lp.num_col_);
  bool firstCall = false;
  // 0 is Result::kOk
  const auto result = presolve.prepareProbing(stack, firstCall);
  beers_test::check(static_cast<int>(result) == 0 && firstCall,
                    name + ": first prepareProbing ok");
  for (HighsInt row = 0; row < mipsolver.model_->num_row_; ++row)
    out.rows.push_back(rowOf(presolve, *mipsolver.model_, row));
  out.reductions = stack.numReductions();
  highs.resetGlobalScheduler(true);
  return out;
}

// Twin knapsack rows on disjoint binaries, the first one a pair row with
// the dual column 6: the pair row keeps its form, the other is rewritten;
// without the pair both are rewritten.  (The pair here is only a mark on
// the row: in a KKT model an all-binary row holds leader columns only, so
// its dual has no stationarity entry.)
void pairRowKeepsItsForm() {
  for (bool withPair : {true, false}) {
    const std::string name =
        std::string("twin rows, ") + (withPair ? "pair row" : "no pair");
    // r0: 3 x0 + 4 x1 + 5 x2 <= 6;  r1: 3 x3 + 4 x4 + 5 x5 <= 6;
    // r2: x6 <= 5 keeps the dual column in a row
    HighsLp lp = binaryModel(
        6, 1, {-1, -1.5, -2, -1, -1.5, -2, 1}, {-kInf, -kInf, -kInf},
        {6, 6, 5}, {0, 1, 2, 3, 4, 5, 6, 7}, {0, 0, 0, 1, 1, 1, 2},
        {3, 4, 5, 3, 4, 5, 1});
    if (withPair) lp.bilevel_.row_pairs.emplace_back(0, 6, true, 6.0);
    const Outcome out = prepareProbing(lp, name);
    beers_test::check(out.reductions == 0 && out.rows.size() == 3,
                      name + ": no fixings");
    if (out.rows.size() != 3) continue;
    const Row& r0 = out.rows[0];
    const Row& r1 = out.rows[1];
    printRow(name + ", r0", r0);
    printRow(name + ", r1", r1);
    if (withPair)
      beers_test::check(rowIs(r0, {0, 1, 2}, {3, 4, 5}, -kInf, 6),
                        name + ": the pair row keeps its form");
    else
      beers_test::check(rowIs(r0, {0, 1, 2}, {1, 1, 1}, -kInf, 1),
                        name + ": r0 is set packing");
    beers_test::check(rowIs(r1, {3, 4, 5}, {1, 1, 1}, -kInf, 1),
                      name + ": r1 is set packing");
  }
}

// The arithmetic of the rewrite, one row each.
void arithmetic() {
  struct Case {
    std::string name;
    std::vector<double> coef;
    double lower, upper;
    size_t fixings;
    std::vector<HighsInt> index;  // the columns left in the row
    std::vector<double> value;
    double newLower, newUpper;
  };
  const std::vector<Case> cases = {
      // a >= row is turned into <= form first
      {">= row", {-3, -4, -5}, -6, kInf, 0, {0, 1, 2}, {1, 1, 1}, -kInf, 1},
      // complemented: 3 x0 + (1 - x1) + (1 - x2) <= 1 fixes x0 = 0
      {"complemented", {3, -1, -1}, -kInf, -1, 1, {1, 2}, {-1, -1}, -kInf,
       -1},
      // -3 x0 - x1 - x2 <= -4 fixes x0 = 1 and leaves -x1 - x2 <= -1
      {"fix to upper", {-3, -1, -1}, -kInf, -4, 1, {1, 2}, {-1, -1}, -kInf,
       -1},
      // an equation whose coefficients equal its right-hand side
      {"equation", {2, 2, 2}, 2, 2, 0, {0, 1, 2}, {1, 1, 1}, 1, 1},
      // an equation that is not set partitioning stays
      {"equation, not setppc", {2, 3, 3}, 3, 3, 0, {0, 1, 2}, {2, 3, 3}, 3,
       3},
      // 2 x0 + 2 x1 <= 3.7 rounds down to x0 + x1 <= 1
      {"fractional rhs", {2, 2, 0}, -kInf, 3.7, 0, {0, 1}, {1, 1}, -kInf, 1},
      // two binaries that do not conflict: no clique, the row stays
      {"no clique", {2, 3, 4}, -kInf, 5, 0, {0, 1, 2}, {2, 3, 4}, -kInf, 5},
  };
  for (const Case& c : cases) {
    std::vector<HighsInt> start = {0}, index;
    std::vector<double> value;
    for (double v : c.coef) {
      if (v != 0) {
        index.push_back(0);
        value.push_back(v);
      }
      start.push_back(static_cast<HighsInt>(index.size()));
    }
    HighsLp lp = binaryModel(3, 0, {1, 1, 1}, {c.lower}, {c.upper}, start,
                             index, value);
    const Outcome out = prepareProbing(lp, c.name);
    if (out.rows.size() != 1) {
      beers_test::check(false, c.name + ": one row");
      continue;
    }
    const Row& r = out.rows[0];
    printRow(c.name, r);
    beers_test::check(out.reductions == c.fixings, c.name + ": fixings");
    beers_test::check(rowIs(r, c.index, c.value, c.newLower, c.newUpper),
                      c.name + ": row");
  }
}

}  // namespace

int main() {
  pairRowKeepsItsForm();
  arithmetic();
  return beers_test::failures ? 1 : 0;
}
