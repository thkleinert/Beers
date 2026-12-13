/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/mip/BeersSeparation.h; modified for Beers.
#ifndef BEERS_SEPARATION_H_
#define BEERS_SEPARATION_H_

#include <cstdint>
#include <vector>

#include "mip/BeersCutPool.h"
#include "mip/BeersLpRelaxation.h"
#include "mip/BeersSeparator.h"

class BeersMipSolver;
class BeersMipWorker;
class BeersImplications;
class BeersCliqueTable;

class BeersSeparation {
 public:
  BeersInt separationRound(BeersDomain& propdomain,
                           BeersLpRelaxation::Status& status);

  void separate(BeersDomain& propdomain);

  void setLpRelaxation(BeersLpRelaxation* lp) { this->lp = lp; }

  BeersSeparation(BeersMipWorker& mipworker);

  // Fold every separator's (cuts, calls) counters into the aggregate
  // per-name totals on BeersMipSolverData and zero them, so the totals
  // stay exact across the root separation object and the per-worker ones.
  void flushCutStats();

  ~BeersSeparation();

 private:
  BeersMipWorker& mipworker_;
  // Depth of the node currently being separated; refreshed at the top of
  // separate() and read by the separators through setNodeDepthPtr().
  BeersInt cur_node_depth_ = 0;
  BeersInt implBoundClock;
  BeersInt cliqueClock;
  std::vector<std::unique_ptr<BeersSeparator>> separators;
  BeersCutSet cutset;
  BeersLpRelaxation* lp;
};

#endif
