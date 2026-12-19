/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsSeparation written for Beers, and the node-depth
// statistics of beers/bnb/SeparationHelpers.h.  The forked
// beers/bnb/HighsSeparation.cpp keeps the upstream members.
#include <algorithm>
#include <cstdio>
#include <cstdlib>

#include "beers/bnb/SeparationHelpers.h"
#include "beers/bnb/HighsMipSolverData.h"
#include "beers/bnb/HighsSeparation.h"

HighsSeparation::~HighsSeparation() { flushCutStats(); }

void HighsSeparation::flushCutStats() {
  // mipdata_ is reached through the (const) mip solver reference: the
  // unique_ptr does not propagate const, and the totals are shared state
  // guarded by their own mutex.
  HighsMipSolverData* mipdata = mipworker_.getMipSolver().mipdata_.get();
  if (mipdata == nullptr) return;
  std::lock_guard<std::mutex> guard(mipdata->counters_.sepa_cut_totals_mutex);
  for (const std::unique_ptr<HighsSeparator>& sep : separators) {
    auto& total = mipdata->counters_.sepa_cut_totals[sep->getName()];
    total.first += sep->getNumCutsFound();
    total.second += sep->getNumCalls();
    // Sub-family split, for separators that mix cut families (see
    // HighsSeparator::cutBreakdown).
    for (const auto& sub : sep->cutBreakdown())
      mipdata->counters_.sepa_cut_breakdown[sep->getName()][sub.first] += sub.second;
    sep->resetStats();
  }
}

