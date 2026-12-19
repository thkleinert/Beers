/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsMipWorker written for Beers: the search reset that keeps
// or rebuilds the node relaxation, and the cap and price of a stock
// heuristic call's sub-MIPs (beers::mip::StockHeuristicScope).  The forked
// beers/bnb/HighsMipWorker.cpp keeps the upstream members.
#include <algorithm>
#include <memory>
#include <utility>

#include "beers/node/node_relaxation_registry.h"
#include "beers/util/det_effort.hpp"
#include "beers/bnb/HighsMipSolverData.h"
#include "beers/bnb/HighsMipWorker.h"

void HighsMipWorker::resetSearch(SearchOrigin origin) {
  const beers::NodeRelaxationSetup setup{*this, lp_, mipdata_.numRestarts};
  std::unique_ptr<beers::NodeRelaxation> relaxation =
      origin == SearchOrigin::kSameRoot
          ? search_ptr_->relaxation().clone(setup)
          : beers::createNodeRelaxation(setup);
  search_ptr_.reset();
  search_ptr_ =
      std::unique_ptr<HighsSearch>(new HighsSearch(*this, getPseudocost()));
  search_ptr_->setRelaxation(std::move(relaxation));
}

int64_t HighsMipWorker::heurCallIterationLimit(int64_t limit,
                                               double nnz) const {
  if (!(heur_call_tick_cap < kHighsInf)) return limit;
  return std::min(limit, beers::util::mip_iteration_limit(
                             std::max(0.0, heur_call_tick_cap), nnz));
}

void HighsMipWorker::bookHeurCallSubMip(double joint_lp_ticks,
                                        double lp_iterations, double nnz) {
  const double work =
      beers::util::mip_solve_work(joint_lp_ticks, lp_iterations, nnz);
  heur_call_work += work;
  if (heur_call_tick_cap < kHighsInf) heur_call_tick_cap -= work;
}
