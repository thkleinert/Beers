/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsMipSolverData written for Beers: the solve's own work W
// (beers/mip/SolveWork.h), its read and the sync point of the tree
// workers' tallies.
#include "mip/HighsMipSolverData.h"

#include <algorithm>
#include <cstdio>

#include "beers/util/det_effort.hpp"
#include "beers/util/log_layout.hpp"

using namespace beers::mip;

namespace {
void addTally(SolveWorkParts& w, const LpWorkTally& t) {
  w.joint += t.lp;
  w.face += t.face;
  w.cleanup += t.cleanup;
  w.completion += t.completion;
}
}  // namespace

SolveWorkParts HighsMipSolverData::solveWork() const {
  const SolveWork& sw = counters_.solve_work;
  SolveWorkParts w;
  // The master worker's tally (lps[0]) is written on the solving thread.
  addTally(w, sw.workers.front());
  w.master = sw.workers.front().total();
  for (const LpWorkTally& t : sw.synced) {
    addTally(w, t);
    w.other_workers += t.total();
  }
  addTally(w, sw.retired);
  w.retired_workers = sw.retired.total();
  w.probe = sw.probe.total();
  w.sd_root = sw.sd_root;
  w.root_race = sw.root_race;
  return w;
}

void HighsMipSolverData::syncSolveWork() {
  SolveWork& sw = counters_.solve_work;
  sw.synced.assign(sw.workers.begin() + 1, sw.workers.end());
}

// CENSUS #559 (temporary): one [stock-census] line per stock call that did
// work, with the ledger's accounts at the call.
namespace beers {
namespace mip {
void censusStockLine(HighsMipSolverData& md, const char* name, double wall,
                     int64_t dive_iters, int64_t sub_calls, int64_t sub_iters,
                     double sub_work_ticks, double ub0, double lb0,
                     int64_t own_iters) {
  if (md.mipsolver.submip) return;
  const double tps = beers::core::det_ticks_per_sec();
  const double w = md.solveWork().total() / tps;
  const double nnz = double(md.mipsolver.model_->a_matrix_.numNz());
  const double per_it = std::max(42000.0, 1.26 * nnz);
  const double est =
      (sub_work_ticks + double(std::max<int64_t>(0, dive_iters)) * per_it) /
      tps;
  double p_left = -1, n_left = -1;
  bool tree = false;
  MipHeuristicHook* hook = md.mipsolver.callback_
                               ? md.mipsolver.callback_->mip_heuristic_hook
                               : nullptr;
  if (hook) hook->censusLedger(w, p_left, n_left, tree);
  const bool pt = heuristicPointInHand(ub0, lb0);
  const bool improved = md.upper_bound < ub0;
  beers::util::log_printf(
      "[stock-census] engine=%s tree=%d nodes=%lld W=%.6f pt=%d Pleft=%.6f "
      "Nleft=%.6f wall=%.6f dive_iters=%lld sub_calls=%lld sub_iters=%lld "
      "sub_work=%.6f est=%.6f own_iters=%lld improved=%d ub=%.12g\n",
      name, int(tree), (long long)md.num_nodes, w, int(pt), p_left, n_left,
      wall, (long long)dive_iters, (long long)sub_calls, (long long)sub_iters,
      sub_work_ticks / tps, est, (long long)own_iters, int(improved),
      md.upper_bound + md.mipsolver.model_->offset_);
}

StockHeuristicScope::StockHeuristicScope(HighsMipSolverData& md,
                                         const char* name,
                                         const int64_t& heur_lp_iterations)
    : md_(md),
      name_(name),
      iters_(heur_lp_iterations),
      iters0_(heur_lp_iterations),
      t0_(std::chrono::steady_clock::now()),
      ub0_(md.upper_bound),
      lb0_(md.lower_bound),
      sub_work0_(md.counters_.census_submip_work_),
      sub_iters0_(md.counters_.census_submip_iters_),
      sub_calls0_(md.counters_.census_submip_calls_),
      sub_adj0_(md.counters_.census_submip_adjusted_) {}

StockHeuristicScope::~StockHeuristicScope() {
  const double wall = std::chrono::duration<double>(
                          std::chrono::steady_clock::now() - t0_)
                          .count();
  const int64_t iters = std::max<int64_t>(0, iters_ - iters0_);
  md_.counters_.bookHeuristicRun(name_, 0, false, 0.0, wall, false, false,
                                 kHighsInf, MipHeuristicTally::kOwn, false,
                                 MipHeuristicTally::kNoAccount, iters,
                                 /*points_measured=*/false);
  const int64_t sub_calls = md_.counters_.census_submip_calls_ - sub_calls0_;
  const int64_t sub_adj = md_.counters_.census_submip_adjusted_ - sub_adj0_;
  if (iters > 0 || sub_calls > 0 || md_.upper_bound < ub0_)
    censusStockLine(md_, name_, wall, iters - sub_adj, sub_calls,
                    md_.counters_.census_submip_iters_ - sub_iters0_,
                    md_.counters_.census_submip_work_ - sub_work0_, ub0_,
                    lb0_, iters);
}
}  // namespace mip
}  // namespace beers
