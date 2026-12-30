// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Variable bounds from rows (HighsCliqueTable::extractCliques): for each
// binary b and each non-binary column y of a row, the row with b at 1 and
// the other columns at their best bounds implies a bound on y; when it is
// tighter than y's own bound by more than the tolerance, the store gets the
// variable bound y <= coef * b + constant (or the lower bound for a
// complemented y).  For a continuous y a cheap test on products rules out
// the pairs that clearly fail before the compensated division is computed.
//
// The model below has one row per case, and the store must hold exactly the
// stored bounds afterwards: plain upper bounds, a complemented binary, a
// complemented continuous column (a lower bound), a general integer column
// (rounded bound), a pair that fails the test, a column with an infinite
// bound, and two pairs within a few units in the last place of the tie.  At
// the first of these (b2 + 3 y3 <= 2, y3 <= 0.33333433333333334, tolerance
// 1e-6) the division 1 / 3 passes the test and the product test
// 1 < (0.33333433333333334 - 1e-6) * 3 does not: an extraction that let the
// product test decide on its own loses the bound on y3 and fails this test.
// At the second (b3 + 34 y4 <= 4) the division fails and the product passes.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "beers/lp_data/Highs.h"
#include "TestUtil.hpp"
#include "mip/HighsCliqueTable.h"
#include "mip/HighsImplications.h"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"

namespace {

const double kInf = kHighsInf;

struct Entry {
  HighsInt col;
  double val;
};

struct Row {
  std::vector<Entry> entries;
  double upper;
};

struct Bound {
  HighsInt col;
  bool upper;
  HighsInt binCol;
  double coef;
  double constant;
};

enum Col : HighsInt {
  b0, b1, b2, b3, b4, b5, b6, b7,  // binaries
  y0, y1, y2, y3, y4, y5, w, y6, y7,
  numCols
};

const char* colName(HighsInt col) {
  static const char* names[] = {"b0", "b1", "b2", "b3", "b4", "b5",
                                "b6", "b7", "y0", "y1", "y2", "y3",
                                "y4", "y5", "w",  "y6", "y7"};
  return names[col];
}

void checkStoredBounds() {
  // Columns: binaries b0..b7, continuous y0..y7, general integer w.  The
  // bounds expected below are the extraction's results, stored as found.
  std::vector<double> lower(numCols, 0.0), upper(numCols, 1.0);
  std::vector<HighsVarType> type(numCols, HighsVarType::kInteger);
  auto continuous = [&](HighsInt col, double ub) {
    upper[col] = ub;
    type[col] = HighsVarType::kContinuous;
  };
  continuous(y0, 10.0);
  continuous(y1, 2.0);
  continuous(y2, 0.5);
  continuous(y3, 0.33333433333333334);
  continuous(y4, 0.088236294117647066);
  continuous(y5, 5.0);
  continuous(y6, kInf);
  continuous(y7, 4.0);
  upper[w] = 10.0;

  const std::vector<Row> rows = {
      // y0 <= 10 - 7 b0, y0 <= 10 - 8 b1, y1 <= 2 - 1.25 b0,
      // y1 <= 2 - 1.5 b1; y2 (implied 3 or 2 against 0.5) gets none
      {{{b0, 2.0}, {b1, 3.0}, {y0, 1.0}, {y1, 4.0}, {y2, 1.0}}, 5.0},
      // near the tie, division passes: y3 <= colub + (1/3 - colub) b2
      {{{b2, 1.0}, {y3, 3.0}}, 2.0},
      // near the tie, division fails: none
      {{{b3, 1.0}, {y4, 34.0}}, 4.0},
      // complemented continuous column: y5 >= b4
      {{{b4, 1.0}, {y5, -1.0}}, 0.0},
      // general integer: floor(5.5 / 2) = 2, w <= 10 - 8 b5
      {{{b5, 1.0}, {w, 2.0}}, 6.5},
      // infinite upper bound: none
      {{{b6, 1.0}, {y6, 1.0}}, 3.0},
      // complemented binary: y7 <= 1 + 3 b7
      {{{b7, -2.0}, {y7, 1.0}}, 1.0},
  };

  HighsLp lp;
  lp.num_col_ = numCols;
  lp.num_row_ = static_cast<HighsInt>(rows.size());
  lp.col_cost_.assign(numCols, 0.0);
  lp.col_lower_ = lower;
  lp.col_upper_ = upper;
  lp.integrality_ = type;
  lp.row_lower_.assign(rows.size(), -kInf);
  for (const Row& row : rows) lp.row_upper_.push_back(row.upper);
  // column-wise matrix
  std::vector<std::vector<std::pair<HighsInt, double>>> byCol(numCols);
  for (HighsInt r = 0; r < lp.num_row_; ++r)
    for (const Entry& e : rows[r].entries) byCol[e.col].emplace_back(r, e.val);
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = numCols;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_.assign(1, 0);
  for (HighsInt c = 0; c < numCols; ++c) {
    for (const auto& nz : byCol[c]) {
      lp.a_matrix_.index_.push_back(nz.first);
      lp.a_matrix_.value_.push_back(nz.second);
    }
    lp.a_matrix_.start_.push_back(
        static_cast<HighsInt>(lp.a_matrix_.index_.size()));
  }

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
  mipsolver.mipdata_->setupDomainPropagation();
  mipsolver.mipdata_->cliquetable.extractCliques(mipsolver);

  const std::vector<Bound> expected = {
      {y0, true, b0, -7.0, 10.0},
      {y0, true, b1, -8.0, 10.0},
      {y1, true, b0, -1.25, 2.0},
      {y1, true, b1, -1.5, 2.0},
      {y3, true, b2, -1.000000000010252e-06, 0.33333433333333334},
      {y5, false, b4, 1.0, 0.0},
      {w, true, b5, -8.0, 10.0},
      {y7, true, b7, 3.0, 1.0},
  };

  std::vector<Bound> found;
  const HighsImplications& implications = mipsolver.mipdata_->implications;
  for (HighsInt col = 0; col < numCols; ++col) {
    for (bool up : {true, false}) {
      for (const auto& vb : implications.getVarBounds(col, up))
        found.push_back({col, up, vb.first, vb.second.coef,
                         vb.second.constant});
    }
  }
  auto key = [](const Bound& b) {
    return std::make_pair(b.col * 2 + (b.upper ? 0 : 1), b.binCol);
  };
  std::sort(found.begin(), found.end(),
            [&](const Bound& a, const Bound& b) { return key(a) < key(b); });
  for (const Bound& b : found)
    std::printf("%s %s %.17g * %s + %.17g\n", colName(b.col),
                b.upper ? "<=" : ">=", b.coef, colName(b.binCol), b.constant);

  bool same = found.size() == expected.size();
  for (size_t k = 0; same && k < found.size(); ++k) {
    const Bound& f = found[k];
    const Bound& e = expected[k];
    same = f.col == e.col && f.upper == e.upper && f.binCol == e.binCol &&
           f.coef == e.coef && f.constant == e.constant;
  }
  beers_test::check(same, "the variable bounds are the stored ones");
}

}  // namespace

int main() {
  checkStoredBounds();
  return beers_test::failures ? 1 : 0;
}
