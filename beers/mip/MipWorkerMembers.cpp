/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsMipWorker written for Beers.  The forked
// beers/forked/mip/HighsMipWorker.cpp keeps the upstream members.
#include "beers/node/node_relaxation_registry.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsMipWorker.h"
#include "mip/MipTimer.h"

void HighsMipWorker::lowerLimits(const std::vector<double>& sol, double solobj,
                                 bool* rejected) {
  if (!(solobj < upper_bound)) return;
  // Get the transformed objective and solution if required
  const std::pair<bool, double> transformed_solobj =
      transformNewIntegerFeasibleSolution(sol);
  if (!transformed_solobj.first && rejected) *rejected = true;
  if (transformed_solobj.first && transformed_solobj.second < upper_bound) {
    upper_bound = transformed_solobj.second;
    double new_upper_limit =
        mipdata_.computeNewUpperLimit(upper_bound, 0.0, 0.0);
    if (new_upper_limit < upper_limit) {
      upper_limit = new_upper_limit;
      optimality_limit = mipdata_.computeNewUpperLimit(
          upper_bound, mipsolver_.options_mip_->mip_abs_gap,
          mipsolver_.options_mip_->mip_rel_gap);
      // Asynchronous tree search: let every other worker prune against
      // this cutoff at its very next node (see async_upper_limit_).  The
      // atomics are re-based from mipdata at every sync as well.
      mipdata_.publishAsyncLimits(upper_limit, optimality_limit);
    }
  }
}
