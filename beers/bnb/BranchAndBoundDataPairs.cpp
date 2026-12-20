// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Members of BranchAndBoundData written for Beers: complementarity pair
// values and verdicts (the addIncumbent acceptance gate, the original-space
// pair check, the LP-solution scans that trigger root separation, the
// display line's violation field).  The members of HiGHS origin are in
// beers/bnb/BranchAndBoundData.cpp.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <unordered_map>
#include <vector>

#include "beers/util/feature_controls.h"
#include "beers/bnb/ComplementarityPairCheck.h"
#include "beers/bnb/PairModelView.h"
#include "lp_data/HighsLpUtils.h"
#include "beers/bnb/BranchAndBoundData.h"

using namespace beers::bnb;

PairModelView BranchAndBoundData::pairModelView() const {
  return PairModelView{mipsolver.model_,       pairValuation(),
                       feastol,                &orig_row_scale_,
                       &postSolveStack,        mipsolver.options_mip_,
                       &mipsolver.timer_,      mipsolver.profiling_};
}

bool BranchAndBoundData::complementarityFeasible(
    const std::vector<double>& colvalue, HighsInt* num_violated,
    double* max_violation) const {
  if (num_violated) *num_violated = 0;
  if (max_violation) *max_violation = 0.0;
  if (colvalue.empty()) return true;
  const bool full_sweep = num_violated != nullptr || max_violation != nullptr;
  if (!full_sweep) return complementarityVerdict(colvalue);

  bool feasible = true;
  const PairValuation pair_values = pairValuation();
  const HighsInt numpairs = pair_values.numPairs();
  for (HighsInt i = 0; i < numpairs; ++i) {
    const ComplementarityPairValue value = pair_values.value(i, colvalue);
    if (!value.valid) {
      // FAIL CLOSED.  This is an acceptance gate (addIncumbent), so skipping a
      // pair we cannot evaluate certifies it vacuously: a row pair is
      // unevaluable whenever ARstart_ has not been built yet, and any
      // addIncumbent reaching this before runSetup would then accept an
      // incumbent with every row pair unchecked.  "Cannot certify" must mean
      // reject, not accept.
      feasible = false;
      if (num_violated) ++*num_violated;
      if (!full_sweep) return false;
      continue;
    }
    if (max_violation) *max_violation = std::max(*max_violation, value.violation);
    if (value.violation > feastol) {
      feasible = false;
      if (num_violated) ++*num_violated;
      if (!full_sweep) return false;
    }
  }
  return feasible;
}

// The display line's Complementarity field: the violation of the current
// relaxation point, where for each pair the residual is min(|a|, |b|) --
// column pairs use the two column values, row pairs use (row slack to the
// active bound, dual value) -- matching the leaf-feasibility / branching
// test.  #Viol counts pairs above feastol; both columns are "-" while the
// LP has no solution.
std::string BranchAndBoundData::displayComplementarityField() const {
  const std::vector<double>& sol =
      getLp().colValues();
  char buf[64];
  if (sol.empty()) {
    std::snprintf(buf, sizeof(buf), " %6s %9s", "-", "-");
  } else {
    HighsInt num_viol = 0;
    double max_viol = 0.0;
    complementarityFeasible(sol, &num_viol, &max_viol);
    std::snprintf(buf, sizeof(buf), " %6" HIGHSINT_FORMAT " %9.2e", num_viol,
                  max_viol);
  }
  return buf;
}

// The verdict of complementarityFeasible without the counts: a pair
// makes the point infeasible when it cannot be evaluated or when
// min(|primal|, |dual|) > feastol, and the verdict is the OR over the pairs,
// so neither the order nor which pair is found first can change it.  Every
// value is computed by the helpers of PairValuation::value without a
// clamp domain; the only difference is that a row pair whose |dual| is at
// most feastol is not violated whatever its activity (the minimum is at most
// |dual|, and a NaN primal compares false), so its activity sum is skipped.
bool BranchAndBoundData::complementarityVerdict(
    const std::vector<double>& colvalue) const {
  const auto& pairs = mipsolver.model_->bilevel_.pairs;
  const auto& row_pairs = mipsolver.model_->bilevel_.row_pairs;
  const HighsInt numcol = static_cast<HighsInt>(colvalue.size());
  const double* const x = colvalue.data();
  const PairValuation pair_values = pairValuation();
  for (const auto& pair : pairs) {
    if (pair.first < 0 || pair.second < 0 || pair.first >= numcol ||
        pair.second >= numcol)
      return false;
    const double primal =
        complPairResidual(pair.at_upper, pair.bound_val, x[pair.first]);
    if (complMinViolated(primal, x[pair.second], feastol)) return false;
  }
  for (const auto& pair : row_pairs) {
    const HighsInt row = pair.first;
    if (row < 0 || pair.second < 0 || pair.second >= numcol ||
        row + 1 >= (HighsInt)ARstart_.size())
      return false;
    const double dual = x[pair.second];
    if (std::fabs(dual) <= feastol) continue;
    const double activity = pair_values.rowActivity(row, colvalue, nullptr);
    const double primal =
        complPairResidual(pair.at_upper, pair.bound_val, activity);
    if (complMinViolated(primal, dual, feastol)) return false;
  }
  return true;
}

void BranchAndBoundData::originalSpaceViolatedPairs(
    const std::vector<double>& sol, std::vector<HighsInt>& violated) {
  violated.clear();
  const auto& pairs = mipsolver.model_->bilevel_.pairs;
  const auto& row_pairs = mipsolver.model_->bilevel_.row_pairs;
  if (sol.empty() || !mipsolver.model_->bilevel_.hasComplementarityPairs())
    return;
  const HighsLp& orig = *mipsolver.orig_model_;
  HighsSolution solution;
  solution.col_value = sol;
  solution.value_valid = true;
  postSolveStack.undoPrimal(*mipsolver.options_mip_, solution, -1, true);
  if (calculateRowValuesQuad(orig, solution) != HighsStatus::kOk) return;
  const std::vector<double>& x = solution.col_value;
  const std::vector<double>& ax = solution.row_value;
  const HighsInt* orig_col = postSolveStack.getOrigColsIndex();
  const HighsInt* orig_row = postSolveStack.getOrigRowsIndex();
  const HighsInt num_col = mipsolver.model_->num_col_;
  const HighsInt num_row = mipsolver.model_->num_row_;
  auto origCol = [&](HighsInt col) -> HighsInt {
    if (col < 0 || col >= num_col) return -1;
    const HighsInt oc = orig_col[col];
    return oc >= 0 && oc < orig.num_col_ && oc < (HighsInt)x.size() ? oc : -1;
  };
  // Column pairs: a surviving pair's (at_upper, bound_val) is the original
  // pair's, and a bound-aware member is never transformed (see
  // remapComplementarityPairs), so the residual can be measured directly on
  // the postsolved columns.
  using ColSite = OriginalPairSite<HighsLp::ComplementarityPair>;
  auto locateCol = [&](size_t i) -> ColSite {
    ColSite site;
    const HighsInt os = origCol(pairs[i].first);
    const HighsInt ol = origCol(pairs[i].second);
    if (os < 0 || ol < 0) return site;
    site.pair = &pairs[i];
    site.value = os;
    site.dual = ol;
    return site;
  };
  // Row pairs: the presolved pair's side metadata describes the PRESOLVED
  // row, so look up the original pair of the original row.
  const auto& orig_row_pairs = orig.bilevel_.row_pairs;
  std::unordered_map<HighsInt, size_t> orig_pair_of_row;
  if (!row_pairs.empty()) {
    orig_pair_of_row.reserve(orig_row_pairs.size());
    for (size_t k = 0; k < orig_row_pairs.size(); ++k)
      orig_pair_of_row.emplace(orig_row_pairs[k].first, k);
  }
  using RowSite = OriginalPairSite<HighsLp::ComplementarityRowPair>;
  auto locateRow = [&](size_t k) -> RowSite {
    RowSite site;
    const HighsInt row = row_pairs[k].first;
    if (row < 0 || row >= num_row) return site;
    const HighsInt orow = orig_row[row];
    if (orow < 0 || orow >= orig.num_row_ || orow >= (HighsInt)ax.size())
      return site;
    const auto it = orig_pair_of_row.find(orow);
    if (it == orig_pair_of_row.end()) return site;
    const auto& opair = orig_row_pairs[it->second];
    if (opair.second < 0 || opair.second >= (HighsInt)x.size()) return site;
    site.pair = &opair;
    site.value = orow;
    site.dual = opair.second;
    return site;
  };
  // The pairs a branch can act on after the original-space check rejected
  // the point: the incumbent gate's violated pairs (complPairViolated) and,
  // beyond them, the pairs whose dual is below -feastol (complPairBranchable).
  forEachOriginalSpacePair(
      pairs.size(), row_pairs.size(), x.data(), ax.data(), locateCol,
      locateRow,
      [&](bool is_row, size_t index, double value, double bound_val,
          bool at_upper, double lam) {
        if (complPairBranchable(value, bound_val, at_upper, lam, feastol))
          violated.push_back(is_row ? (HighsInt)(pairs.size() + index)
                                    : (HighsInt)index);
      });
}

/// Check whether the given LP's current solution has any violated
/// complementarity pair: both members > feastol.  Covers column pairs
/// (s_i, λ_i) and row pairs (row_i, λ_i), where the row member is the
/// residual of the inequality row.  See the header for how this deliberately
/// differs from complementarityFeasible.
bool BranchAndBoundData::hasViolatedComplementarityPair(
    const LpRelaxation& lp) const {
  const auto& pairs = mipsolver.model_->bilevel_.pairs;
  const auto& row_pairs = mipsolver.model_->bilevel_.row_pairs;
  if (!mipsolver.model_->bilevel_.hasComplementarityPairs()) return false;
  const LpRelaxation::Solution sol = lp.getSolution();
  // The column loop indexes col_value unguarded while the row loop below
  // checks row_value's length, and that asymmetry looks like an oversight.
  // It was measured and it is not one -- do not "harmonise" them
  // by adding a size guard here.  Over ~87 000 live calls on 4 curated
  // instances x {-r lp-lp, -r mip-lp}, plus a 40-instance sweep:
  //   * col_value.size() == num_col_ at EVERY call (never empty, never
  //     short), and no pair index was out of range or negative;
  //   * the LP model status was kOptimal at every call, which is why -- all
  //     four call sites sit behind scaledOptimal() or immediately after a
  //     separation round that keeps it;
  //   * the row_value guard below never fired either (size == num_row_ at
  //     every call), i.e. the precedent for adding one here is itself inert.
  // A negative index cannot arise at all: Highs::addComplementarityPair and
  // addComplementarityRowPair reject out-of-range indices at the API
  // boundary and are the only writers of orig_model_->bilevel_, and
  // remapComplementarityPairs only pushes under `ps >= 0 && pl >= 0`.
  for (const auto& pair : pairs) {
    // s side violated when its RESIDUAL from the pair's reference bound is
    // positive (== value for the lower-side pairs at bound 0)
    const double s_res = complPairResidual(pair.at_upper, pair.bound_val,
                                           sol.col_value[pair.first]);
    if (complBothSidesPositive(s_res, sol.col_value[pair.second], feastol))
      return true;
  }
  const HighsInt lp_num_row = lp.numRows();
  if ((HighsInt)sol.row_value.size() == lp_num_row) {
    for (const auto& pair : row_pairs) {
      if (pair.first < 0 || pair.first >= lp_num_row) continue;
      // A NaN dual counts as positive here; complBothSidesPositive does not.
      if (sol.col_value[pair.second] <= feastol) continue;
      // row residual from the pair's stored reference bound (a row pinned
      // active by branching has its activity forced there, so res ~ 0 --
      // the verdict a bound-structure reading gives via its nearest-side
      // arm)
      const double act = sol.row_value[pair.first];
      const double res = complPairResidual(pair.at_upper, pair.bound_val, act);
      if (res > feastol) return true;
    }
  }
  return false;
}

// The root takes complementarity cuts when the root cut lane and the cut
// controls select them (-C none: lane set, cuts off) and the branching-point
// strategy does not branch on a face point.  A face point decided before
// the root separation loop turns them off in the same way as -C none: the
// separator returns at the root and the loop is not entered for violated
// pairs, while the lane flag keeps the 25-round stall limit and the
// bound-stall exit (issue #435: the root cuts stay tight on the degenerate
// optimal face without moving the bound, and the face point then depends
// on the root vertex).
bool BranchAndBoundData::rootComplementarityCuts() {
  if (!beers::util::compl_root_cuts_lane(*mipsolver.options_mip_) ||
      !beers::util::compl_cuts_enabled(*mipsolver.options_mip_))
    return false;
  std::lock_guard<std::mutex> lock(compl_branch_point_.mutex);
  return !compl_branch_point_.face_point;
}

// For LP-LP bilevel: no integer vars → getFractionalIntegers() is always empty.
// Also trigger root separation when complementarity pairs are violated.
// Root separation only fires when the root takes complementarity cuts
// (rootComplementarityCuts; the lane flag also raises the stall limit to 25,
// see compl_root_cuts_lane).
bool BranchAndBoundData::hasViolatedComplementarityPairs() {
  if (!rootComplementarityCuts()) return false;
  // The scan itself (signed residual-vs-dual test on the LP solution) is
  // the canonical member; see its header comment for the semantics.
  return hasViolatedComplementarityPair(getLp());
}
