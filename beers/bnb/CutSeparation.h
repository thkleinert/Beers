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

  CutSeparation(TreeWorker& mipworker);

  // Fold every separator's (cuts, calls) counters into the aggregate
  // per-name totals on BranchAndBoundData and zero them, so the totals
  // stay exact across the root separation object and the per-worker ones.
  void flushCutStats();

  ~CutSeparation();

 private:
  TreeWorker& mipworker_;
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
