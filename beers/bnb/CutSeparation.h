// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT
//
// Derived from HiGHS 1.15.1 highs/mip/HighsSeparation.h; modified for Beers.
// HiGHS: Copyright (c) 2026 HiGHS. Available under the MIT License;
// see third_party/highs/LICENSE.txt.
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef BEERS_BNB_CUT_SEPARATION_H_
#define BEERS_BNB_CUT_SEPARATION_H_

#include <cstdint>
#include <limits>
#include <vector>

#include "mip/HighsCutPool.h"
#include "beers/bnb/LpRelaxation.h"
#include "mip/HighsSeparator.h"

class BranchAndBound;
class TreeWorker;
class HighsImplications;
class HighsCliqueTable;

class CutSeparation {
 public:
  HighsInt separationRound(VariableDomain& propdomain,
                           LpRelaxation::Status& status);

  void separate(VariableDomain& propdomain);

  void setLpRelaxation(LpRelaxation* lp) { this->lp = lp; }

  // Registers the separators the model runs with; `generic` adds the tableau,
  // path aggregation and mod-k separators whatever the model.
  explicit CutSeparation(TreeWorker& mipworker, bool generic = false);

  // Fold every separator's (cuts, calls) counters into the aggregate
  // per-name totals on BranchAndBoundData and zero them, so the totals
  // stay exact across the root separation object and the per-worker ones.
  void flushCutStats();

  // The matrix entries the separators of this object visited so far
  // (HighsLpAggregator::entries).
  int64_t aggregatedEntries() const { return aggregated_entries_; }

  // The matrix entries the separators may visit in one round.
  void setRoundEntryLimit(int64_t limit) { round_entry_limit_ = limit; }

  ~CutSeparation();

 private:
  TreeWorker& mipworker_;
  int64_t aggregated_entries_ = 0;
  int64_t round_entry_limit_ = std::numeric_limits<int64_t>::max();
  // Depth of the node currently being separated; refreshed at the top of
  // separate() and read by the separators through setNodeDepthPtr().
  HighsInt cur_node_depth_ = 0;
  HighsInt implBoundClock;
  HighsInt cliqueClock;
  std::vector<std::unique_ptr<HighsSeparator>> separators;
  HighsCutSet cutset;
  LpRelaxation* lp;
};

#endif
