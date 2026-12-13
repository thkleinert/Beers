/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/BeersSeparator.h"

#include <string>

#include "BeersMipSolverData.h"
#include "mip/BeersCutPool.h"
#include "mip/BeersLpRelaxation.h"
#include "mip/BeersMipSolver.h"

BeersSeparator::BeersSeparator(const BeersMipSolver& mipsolver,
                               const std::string& name)
    : numCutsFound(0), numCalls(0), name_(name) {
  /*
  this->clockIndex = -1;
  // Don't get the clock index when analyse_mip_time is false - as
  // will generally be the case, and always so for sub-MIPs
  if (mipsolver.analysis_.analyse_mip_time) {
    this->clockIndex = mipsolver.analysis_.getSepaClockIndex(name);
    assert(this->clockIndex > 0);
  }
  */
  this->clockIndex = 999;
}

void BeersSeparator::run(BeersLpRelaxation& lpRelaxation,
                         BeersLpAggregator& lpAggregator,
                         BeersTransformedLp& transLp, BeersCutPool& cutpool) {
  ++numCalls;
  BeersInt currNumCuts = cutpool.getNumCuts();

  if (!lpRelaxation.getMipSolver().mipdata_->parallelLockActive())
    lpRelaxation.getMipSolver().profiling_->start(clockIndex);
  separateLpSolution(lpRelaxation, lpAggregator, transLp, cutpool);
  if (!lpRelaxation.getMipSolver().mipdata_->parallelLockActive())
    lpRelaxation.getMipSolver().profiling_->stop(clockIndex);

  // Every cut this separator delivers goes through the pool.
  numCutsFound += cutpool.getNumCuts() - currNumCuts;
}
