// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The stock heuristics on pair models with integer columns
// (bilevel_relaxation_heuristics): the part of the model they search, and
// the hand-over of their points to the completion.
#include <algorithm>
#include <vector>

#include "beers/bnb/BranchAndBoundData.h"
#include "mip/HighsPrimalHeuristics.h"
#include "mip/MipTimer.h"

using namespace beers::bnb;

bool BranchAndBoundData::completesRelaxationPoints() const {
  const auto& options = *mipsolver.options_mip_;
  const MipHeuristicHook* hook =
      mipsolver.callback_ ? mipsolver.callback_->mip_heuristic_hook : nullptr;
  return in_root_heuristics_ && !mipsolver.submip && !integral_cols.empty() &&
         options.bilevel_relaxation_heuristics && hook &&
         hook->completionAvailable() &&
         mipsolver.model_->bilevel_.hasComplementarityPairs() &&
         !mipsolver.orig_model_->bilevel_.sd_exact_rows;
}

void BranchAndBoundData::dropDualBlock(HighsLp& lp) const {
  const HighsLp& model = *mipsolver.model_;
  std::vector<uint8_t> reached(model.num_col_, 0), row_seen(model.num_row_, 0);
  std::vector<HighsInt> stack;
  // A row with the dual of a pair is no way from the leader to the duals: a
  // corner row of the strong-duality root block holds both.
  const auto skipRowsOf = [&](HighsInt dual) {
    for (HighsInt k = model.a_matrix_.start_[dual];
         k != model.a_matrix_.start_[dual + 1]; ++k)
      row_seen[model.a_matrix_.index_[k]] = 1;
  };
  for (const auto& p : model.bilevel_.pairs) skipRowsOf(p.second);
  for (const auto& p : model.bilevel_.row_pairs) skipRowsOf(p.second);
  const auto reach = [&](HighsInt col) {
    if (reached[col]) return;
    reached[col] = 1;
    stack.push_back(col);
  };
  for (HighsInt j = 0; j != model.num_col_; ++j)
    if (model.integrality_[j] != HighsVarType::kContinuous) reach(j);
  while (!stack.empty()) {
    const HighsInt j = stack.back();
    stack.pop_back();
    for (HighsInt k = model.a_matrix_.start_[j];
         k != model.a_matrix_.start_[j + 1]; ++k) {
      const HighsInt row = model.a_matrix_.index_[k];
      if (row_seen[row]) continue;
      row_seen[row] = 1;
      for (HighsInt i = ARstart_[row]; i != ARstart_[row + 1]; ++i)
        reach(ARindex_[i]);
    }
  }
  // The other columns are fixed and every row with an entry in one of them is
  // free, so that all columns and rows keep their index.  A corner row or a
  // cut row of `lp` can join the two parts; with a dual fixed at 0 it would
  // cut off points of the part that is kept.
  lp.a_matrix_.ensureColwise();
  for (HighsInt j = 0; j != lp.num_col_; ++j) {
    if (reached[j]) continue;
    lp.col_lower_[j] = lp.col_upper_[j] =
        std::min(std::max(0.0, lp.col_lower_[j]), lp.col_upper_[j]);
    for (HighsInt k = lp.a_matrix_.start_[j]; k != lp.a_matrix_.start_[j + 1];
         ++k) {
      lp.row_lower_[lp.a_matrix_.index_[k]] = -kHighsInf;
      lp.row_upper_[lp.a_matrix_.index_[k]] = kHighsInf;
    }
  }
  lp.bilevel_.clear();
  lp.bilevel_.leader_part = true;
}

void BranchAndBoundData::completeRelaxationPoint() {
  if (relaxation_point_.point.empty()) return;
  if (!checkLimits() && !getDomain().infeasible())
    queryExternalSolution(mipsolver.solution_objective_,
                          kExternalMipSolutionQueryOriginRelaxationPoint);
  relaxation_point_ = RelaxationPoint();
}

void BranchAndBoundData::stockHeuristicsAtRootLp(TreeWorker& worker) {
  HighsProfiling* profiling = mipsolver.profiling_;
  if (mipsolver.options_mip_->mip_heuristic_run_zi_round) {
    // heuristics report (MipCounters)
    StockHeuristicScope stock(*this, worker, "ZI round", 'Z');
    if (stock.admitted()) heuristics.ziRound(worker, firstlpsol);
  }
  profiling->start(kMipClockRandomizedRounding);
  {
    // heuristics report (MipCounters)
    StockHeuristicScope stock(*this, worker, "Randomized rounding", 'R');
    if (stock.admitted()) heuristics.randomizedRounding(worker, firstlpsol);
  }
  profiling->stop(kMipClockRandomizedRounding);
  if (mipsolver.options_mip_->mip_heuristic_run_shifting) {
    // heuristics report (MipCounters)
    StockHeuristicScope stock(*this, worker, "Shifting", 'I');
    if (stock.admitted()) heuristics.shifting(worker, firstlpsol);
  }
  heuristics.flushStatistics(mipsolver, worker);
  completeRelaxationPoint();
}

void BranchAndBoundData::feasibilityJumpOnPairs(TreeWorker& worker) {
  if (!completesRelaxationPoints() || numRestarts != 0 ||
      !mipsolver.options_mip_->mip_heuristic_run_feasibility_jump ||
      getDomain().infeasible())
    return;
  {
    StockHeuristicScope stock(*this, worker, "Feasibility jump", 'J');
    if (!stock.admitted()) return;
    HighsLp leader_part = *mipsolver.model_;
    dropDualBlock(leader_part);
    feasibilityJump(worker, leader_part);
  }
  completeRelaxationPoint();
}
