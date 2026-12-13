// Direct cleanup update stream: mixed-row probe, bound release, cold solve,
// and structure-generation rebuild, without depending on a tree's pivots.
#include <cmath>
#include <vector>

#include "Beers.h"
#include "TestUtil.hpp"
#include "beers/lp_iface/BeersObjectLp.h"
#include "mip/BeersDomain.h"
#include "beers/mip/LambdaCleanup.h"
#include "mip/BeersMipSolver.h"
#include "mip/BeersMipSolverData.h"

using namespace beers::mip;

namespace {
BeersLp model() {
  // p is fixed at the supplied node point; d0,d1 float in the cleanup:
  // d0 + d1 = 1, d0 + p = 1, complementarity p*d1 = 0.
  BeersLp lp;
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
  BeersProfiling profiling;
  Beers owner;
  owner.setOptionValue("output_flag", false);
  owner.setOptionValue("threads", 1);
  check(owner.initializeMultiThreading() == BeersStatus::kOk,
        "initialize the auxiliary scheduler");
  owner.initializeSingleThreadedProfiling(&profiling);
  BeersCallback callback(nullptr);
  BeersOptions options;
  options.output_flag = false;
  options.threads = 1;
  BeersLp lp = model();
  BeersSolution solution;
  BeersMipSolver solver(callback, options, lp, solution);
  solver.setProfiling(&profiling);
  BeersMipSolverData data(solver);
  data.feastol = options.mip_feasibility_tolerance;
  // build() reads the MIP's original row matrix; no presolve/tree needed.
  data.ARstart_ = {0, 2, 4};
  data.ARindex_ = {1, 2, 0, 1};
  data.ARvalue_ = {1, 1, 1, 1};
  BeersDomain domain(solver);
  LambdaCleanup cleanup;
  cleanup.build(data);
  check(cleanup.built && !cleanup.rows_self_contained,
        "fixture has a mixed cleanup row and a pure dual row");
  if (!cleanup.built || cleanup.float_cols.size() != 2) return 1;
  const BeersInt d0 = cleanup.cleanup_col_of[1];
  const BeersInt d1 = cleanup.cleanup_col_of[2];
  BeersInt mixed = -1;
  for (BeersInt r = 0; r < (BeersInt)cleanup.rows.size(); ++r)
    if (!cleanup.rows[r].fixed_entries.empty()) mixed = r;
  check(mixed >= 0, "mixed row is present");
  if (mixed < 0) return 1;

  LambdaCleanupWorker worker;
  std::vector<double> cleaned, floating;
  auto run = [&](double p) {
    return cleanup.run(data, domain, {p, 0.5, 0.5}, worker, cleaned, &floating);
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
    check(std::fabs(floating[d0] - expected_d0) <= 4 * data.feastol &&
              std::fabs(floating[d1] - (1 - expected_d0)) <= 4 * data.feastol,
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
  check(worker.lp->beers().getLp().row_lower_[mixed] == -kBeersInf &&
            worker.lp->beers().getLp().row_upper_[mixed] == kBeersInf &&
            worker.applied_rl[mixed] == -kBeersInf &&
            worker.applied_ru[mixed] == kBeersInf,
        "probe-free row bounds and sparse mirrors agree");
  expectPoint(0.5, 0.5);
  check(std::isfinite(worker.lp->beers().getLp().row_lower_[mixed]) &&
            worker.applied_rl[mixed] == worker.lp->beers().getLp().row_lower_[mixed],
        "next call restores the mixed row after the probe");

  // A bound change followed by release must update the actual retained LP,
  // even when it leaves the optimum unchanged.
  domain.col_upper_[1] = 0.75;
  expectPoint(0.5, 0.5);
  check(worker.lp->beers().getLp().col_upper_[d0] == 0.75,
        "tightened column bound reached the persistent LP");
  domain.col_upper_[1] = 3;
  worker.lp->beers().clearSolver();
  expectPoint(0.5, 0.5);
  check(worker.lp->beers().getLp().col_upper_[d0] == 3,
        "bound release survives a cold solver rebuild");

  cleanup.rows[mixed].lower = cleanup.rows[mixed].upper = 1.25;
  ++cleanup.generation;
  expectPoint(0.5, 0.75);
  check(worker.generation == cleanup.generation &&
            worker.applied_rl[mixed] == worker.lp->beers().getLp().row_lower_[mixed],
        "generation rebuild resets the description and mirrors together");
  check(cleanup.fallback_error_ == 0, "no auxiliary API or scheduler errors");
  return beers_test::failures ? 1 : 0;
}
