// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Conflict analysis explains an infeasibility proof sum a_j x_j <= rhs by
// the local bounds that lift its minimum activity M over rhs, then relaxes
// each of those bounds as far as the remaining activity allows
// (VariableDomain::ConflictSet::resolveLinearLeq and resolveLinearGeq).  The
// activity of a bound change, a_j (bound - global bound), must be exact in
// that bookkeeping: rounded to double it is off by up to half a unit in the
// last place, a quarter at 4e15, and the relaxation of another bound in the
// same explanation inherits that error.
//
// Model: integer x in [0, 2^53], integer y in [0, 100], continuous
// z in [0, 3292242211856633] and the one row
//   0.638588 x - z + y <= 4.9999.
// At x = 5155502784043229 the product 0.638588 x is 3292242211856597.75005
// (exact) but 3292242211856598 in double.  The local bounds x >= L and
// y >= 50 make the row infeasible (minimum activity 14.75 > 4.9999); the
// first is the explanation's main entry, and y must be at least 40.2499 for
// the minimum activity to reach the proof's threshold rhs + 1e-5.  With the
// rounded product the relaxation lowers y's bound to 40 and stores the
// conflict {x >= L, y >= 40}, which cuts off the feasible point
// (L, 40, 3292242211856633) of activity 4.75.  With the exact activity y
// keeps 41, and x then relaxes to L - 1: the conflict is
// {x >= L - 1, y >= 41}, of minimum activity 5.11.
//
// A second case checks the relaxed bound itself.  The proof
// 1e5 x - y <= 0 with continuous x in [0, 1e11] and y in
// [0, 4000000000000597] is explained by the one local bound x >= 5e10; the
// exact relaxed bound (4000000000000597 + 1e-5) / 1e5 lies 3.8e-6 above the
// double 40000000000.00597 next to it, half a unit in the last place.
// Rounded to that double, the conflict {x >= 40000000000.00597} (the pool's
// feastol margin for continuous columns is below the last place here) cuts
// off the point (40000000000.00597, 4000000000000597) of activity -0.38; the
// relaxed bound must be rounded towards the original bound, to the next
// double 40000000000.005974.  (The proof is
// not the model row here: as a model row it would have tightened x's global
// upper bound below 5e10.)
#include <cmath>
#include <cstdio>
#include <vector>

#include "beers/lp_data/Highs.h"
#include "TestUtil.hpp"
#include "mip/HighsConflictPool.h"
#include "mip/HighsPseudocost.h"
#include "beers/bnb/VariableDomain.h"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"

namespace {
struct Row {
  std::vector<HighsInt> inds;
  std::vector<double> vals;
  double rhs;
};

HighsLp model(const Row& row, const std::vector<double>& lower,
              const std::vector<double>& upper,
              const std::vector<HighsVarType>& integrality) {
  HighsLp lp;
  const HighsInt n = HighsInt(lower.size());
  lp.num_col_ = n;
  lp.num_row_ = 1;
  lp.col_cost_.assign(n, 0.0);
  lp.col_lower_ = lower;
  lp.col_upper_ = upper;
  lp.row_lower_ = {-kHighsInf};
  lp.row_upper_ = {row.rhs};
  lp.integrality_ = integrality;
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = n;
  lp.a_matrix_.num_row_ = 1;
  lp.a_matrix_.start_.assign(n + 1, 0);
  std::vector<double> colval(n, 0.0);
  for (size_t k = 0; k < row.inds.size(); ++k) colval[row.inds[k]] = row.vals[k];
  for (HighsInt j = 0; j < n; ++j) {
    lp.a_matrix_.start_[j + 1] = lp.a_matrix_.start_[j];
    if (colval[j] == 0) continue;
    lp.a_matrix_.index_.push_back(0);
    lp.a_matrix_.value_.push_back(colval[j]);
    ++lp.a_matrix_.start_[j + 1];
  }
  return lp;
}

// Runs conflict analysis on the proof `row` after the given local bound
// changes.  Fails a check for each stored conflict whose literals all hold
// at `point`, a point that satisfies the row, and unless the stored
// conflicts are exactly `expected` (one conflict, literals in stack order).
void analyse(const char* name, const Row& row, HighsLp lp,
             const std::vector<DomainChange>& branchings,
             const std::vector<double>& point,
             const std::vector<DomainChange>& expected) {
  HighsCallback callback(nullptr);
  BeersOptions options;
  options.output_flag = false;
  HighsSolution solution;
  BranchAndBound mip(callback, options, lp, solution);
  mip.mipdata_.reset(new BranchAndBoundData(mip));
  mip.mipdata_->feastol = options.mip_feasibility_tolerance;
  mip.mipdata_->epsilon = options.small_matrix_value;
  mip.mipdata_->nodequeue.setNumCol(lp.num_col_);
  mip.mipdata_->setupDomainPropagation();
  HighsConflictPool& pool = mip.mipdata_->getConflictPool();
  VariableDomain& global = mip.mipdata_->getDomain();
  global.addConflictPool(pool);
  HighsPseudocost pseudocost(mip);
  VariableDomain local = global;
  for (const DomainChange& change : branchings)
    local.changeBound(change, VariableDomain::Reason::branching());

  local.conflictAnalysis(row.inds.data(), row.vals.data(),
                         HighsInt(row.inds.size()), row.rhs, pool, global,
                         pseudocost);

  const auto& ranges = pool.getConflictRanges();
  const auto& entries = pool.getConflictEntryVector();
  HighsInt stored = 0;
  bool asExpected = true;
  for (const auto& range : ranges) {
    if (range.first == -1) continue;
    ++stored;
    if (range.second - range.first != HighsInt(expected.size()))
      asExpected = false;
    bool cutsOff = true;
    std::printf("%s: conflict {", name);
    for (HighsInt k = range.first; k < range.second; ++k) {
      const DomainChange& lit = entries[k];
      const size_t e = size_t(k - range.first);
      if (e >= expected.size() || !(lit == expected[e])) asExpected = false;
      const bool lower = lit.boundtype == HighsBoundType::kLower;
      std::printf(" x%d %s %.17g", int(lit.column), lower ? ">=" : "<=",
                  lit.boundval);
      const double v = point[lit.column];
      if (lower ? v < lit.boundval : v > lit.boundval) cutsOff = false;
    }
    std::printf(" }\n");
    beers_test::check(!cutsOff,
                      std::string(name) +
                          ": the conflict keeps a point that satisfies the row");
  }
  beers_test::check(stored == 1 && asExpected,
                    std::string(name) + ": the stored conflict is as expected");
}
}  // namespace

int main() {
  // Case 1: the activity of a bound change in the explanation.
  {
    const double L = 5155502784043229.0;
    const double zmax = 3292242211856633.0;
    const Row row{{0, 1, 2}, {0.638588, 1.0, -1.0}, 4.9999};
    const HighsLp lp =
        model(row, {0, 0, 0}, {9007199254740992.0, 100, zmax},
              {HighsVarType::kInteger, HighsVarType::kInteger,
               HighsVarType::kContinuous});
    analyse("activity", row, lp,
            {DomainChange{L, 0, HighsBoundType::kLower},
             DomainChange{50.0, 1, HighsBoundType::kLower}},
            {L, 40.0, zmax},
            {DomainChange{L - 1, 0, HighsBoundType::kLower},
             DomainChange{41.0, 1, HighsBoundType::kLower}});
  }

  // Case 2: the relaxed bound of a continuous column.
  {
    const double ymax = 4000000000000597.0;
    const Row proof{{0, 1}, {1e5, -1.0}, 0.0};
    const HighsLp lp = model(Row{{0}, {1.0}, 1e11}, {0, 0}, {1e11, ymax},
                             {HighsVarType::kContinuous,
                              HighsVarType::kContinuous});
    analyse("relaxed bound", proof, lp,
            {DomainChange{5e10, 0, HighsBoundType::kLower}},
            {40000000000.00597, ymax},
            {DomainChange{std::nextafter(40000000000.00597, kHighsInf), 0,
                          HighsBoundType::kLower}});
  }
  return beers_test::failures ? 1 : 0;
}
