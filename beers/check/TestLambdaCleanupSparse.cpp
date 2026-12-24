// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Direct cleanup update stream: mixed-row probe, bound release, cold solve,
// and structure-generation rebuild, without depending on a tree's pivots.
#include <cmath>
#include <vector>

#include "beers/lp_data/Highs.h"
#include "TestUtil.hpp"
#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/bnb/VariableDomain.h"
#include "beers/bnb/LambdaCleanup.h"
#include "beers/bnb/PairModelView.h"
#include "beers/bnb/BranchAndBound.h"
#include "beers/presolve/PostsolveStack.h"

using namespace beers::bnb;

namespace {
HighsLp model() {
  // p is fixed at the supplied node point; d0,d1 float in the cleanup:
  // d0 + d1 = 1, d0 + p = 1, complementarity p*d1 = 0.
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 2;
  lp.col_cost_ = {1, 0, 0};
  lp.col_lower_ = {0, 0, 0};
  lp.col_upper_ = {3, 3, 3};
  lp.row_lower_ = {1, 1};
  lp.row_upper_ = {1, 1};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = 3;
  lp.a_matrix_.num_row_ = 2;
  lp.a_matrix_.start_ = {0, 1, 3, 4};
  lp.a_matrix_.index_ = {1, 0, 1, 0};
  lp.a_matrix_.value_ = {1, 1, 1, 1};
  lp.bilevel_.pairs.emplace_back(0, 2);
  return lp;
}
}  // namespace

int main() {
  using beers_test::check;
  using Result = LambdaCleanup::Result;
  HighsProfiling profiling;
  Highs owner;
  owner.setOptionValue("output_flag", false);
  owner.setOptionValue("threads", 1);
  check(owner.initializeMultiThreading() == HighsStatus::kOk,
        "initialize the auxiliary scheduler");
  owner.initializeSingleThreadedProfiling(&profiling);
  HighsCallback callback(nullptr);
  BeersOptions options;
  options.output_flag = false;
  options.threads = 1;
  HighsLp lp = model();
  HighsSolution solution;
  BranchAndBound solver(callback, options, lp, solution);
  solver.setProfiling(&profiling);
  // The cleanup reads the model through a view built here directly: the
  // row-wise copy of the model's matrix, no presolve, no MIP solver data.
  const std::vector<HighsInt> ar_start = {0, 2, 4};
  const std::vector<HighsInt> ar_index = {1, 2, 0, 1};
  const std::vector<double> ar_value = {1, 1, 1, 1};
  const std::vector<double> no_row_scale;
  presolve::PostsolveStack postsolve;
  const PairModelView view{
      &lp,
      PairValuation(lp, RowwiseMatrixView{ar_start, ar_index, ar_value}),
      options.mip_feasibility_tolerance,
      &no_row_scale,
      &postsolve,
      &options,
      &solver.timer_,
      &profiling};
  // The node domain the cleanup reads its local bounds from.
  VariableDomain domain(solver);
  LambdaCleanup cleanup;
  cleanup.build(view);
  check(cleanup.built && !cleanup.rows_self_contained,
        "fixture has a mixed cleanup row and a pure dual row");
  if (!cleanup.built || cleanup.float_cols.size() != 2) return 1;
  const HighsInt d0 = cleanup.cleanup_col_of[1];
  const HighsInt d1 = cleanup.cleanup_col_of[2];
  HighsInt mixed = -1;
  for (HighsInt r = 0; r < (HighsInt)cleanup.rows.size(); ++r)
    if (!cleanup.rows[r].fixed_entries.empty()) mixed = r;
  check(mixed >= 0, "mixed row is present");
  if (mixed < 0) return 1;

  LambdaCleanupWorker worker;
  std::vector<double> cleaned, floating;
  auto run = [&](double p) {
    return cleanup.run(view, domain, {p, 0.5, 0.5}, worker, cleaned, &floating);
  };
  auto expectPoint = [&](double p, double expected_d0) {
    const Result result = run(p);
    check(result == Result::kCleaned, "cleanup returns a validated point");
    if (result != Result::kCleaned) return;
    LpSolveResult state;
    worker.lp->solveState(state);
    check(state.status == LpStatus::kOptimal,
          "the LP's full solve validates the final LP status");
    check(worker.lp->runEntry(),
          "the cleanup LP is solved through Highs::run");
    check(std::fabs(floating[d0] - expected_d0) <= 4 * view.feastol &&
              std::fabs(floating[d1] - (1 - expected_d0)) <= 4 * view.feastol,
          "cleanup point satisfies the expected mixed and pure system");
  };
  expectPoint(0.5, 0.5);
  const int64_t changed_bounds = cleanup.bounds_changed_;
  const int64_t changed_costs = cleanup.costs_changed_;
  const int64_t changed_rows = cleanup.rows_changed_;
  expectPoint(0.5, 0.5);
  check(cleanup.bounds_changed_ == changed_bounds &&
            cleanup.costs_changed_ == changed_costs &&
            cleanup.rows_changed_ == changed_rows,
        "identical call submits no redundant description changes");
  check(cleanup.bounds_skipped_ > 0 && cleanup.costs_skipped_ > 0 &&
            cleanup.rows_skipped_ > 0,
        "unchanged-entry counters prove sparse skips fired");

  // This supplied fixed point makes only the mixed row inconsistent.  The
  // pure subsystem remains feasible, so it must fall back without pruning.
  check(run(2.0) == Result::kFallback,
        "mixed-row infeasibility is not a subtree certificate");
  check(cleanup.retries_cold_ > 0 && cleanup.infeas_prunes_ == 0,
        "cold retry and feasible pure-row probe both ran");
  check(worker.lp->highs().getLp().row_lower_[mixed] == -kHighsInf &&
            worker.lp->highs().getLp().row_upper_[mixed] == kHighsInf &&
            worker.applied_rl[mixed] == -kHighsInf &&
            worker.applied_ru[mixed] == kHighsInf,
        "probe-free row bounds and sparse mirrors agree");
  expectPoint(0.5, 0.5);
  check(std::isfinite(worker.lp->highs().getLp().row_lower_[mixed]) &&
            worker.applied_rl[mixed] == worker.lp->highs().getLp().row_lower_[mixed],
        "next call restores the mixed row after the probe");

  // A bound change followed by release must update the actual retained LP,
  // even when it leaves the optimum unchanged.
  domain.col_upper_[1] = 0.75;
  expectPoint(0.5, 0.5);
  check(worker.lp->highs().getLp().col_upper_[d0] == 0.75,
        "tightened column bound reached the persistent LP");
  domain.col_upper_[1] = 3;
  worker.lp->highs().clearSolver();
  expectPoint(0.5, 0.5);
  check(worker.lp->highs().getLp().col_upper_[d0] == 3,
        "bound release survives a cold solver rebuild");

  cleanup.rows[mixed].lower = cleanup.rows[mixed].upper = 1.25;
  ++cleanup.generation;
  expectPoint(0.5, 0.75);
  check(worker.generation == cleanup.generation &&
            worker.applied_rl[mixed] == worker.lp->highs().getLp().row_lower_[mixed],
        "generation rebuild resets the description and mirrors together");
  check(cleanup.fallback_error_ == 0, "no auxiliary API or scheduler errors");
  return beers_test::failures ? 1 : 0;
}
