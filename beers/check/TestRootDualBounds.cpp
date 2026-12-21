// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The root's dual lower bounds under the cutoff
// (BranchAndBoundData::rootPairDualLowerBounds).
//
// min y  s.t.  lambda + y >= 4,  x, lambda, y in [0, 10],  x lambda = 0
// (a complementarity pair).  The root LP optimum has y = 0 and lambda in
// [4, 10].  Under the cutoff y <= 1 the minimum of lambda is 3: its lower
// bound becomes 3 less the feasibility tolerance, below every root value
// (the minimum, not the root point).  Without an incumbent nothing
// changes.
#include <cstdio>
#include <string>

#include "beers/lp_data/Highs.h"
#include "TestUtil.hpp"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "parallel/HighsParallel.h"

namespace {

using beers_test::check;

HighsLp pairModel() {
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 1;
  lp.col_cost_ = {0, 0, 1};
  lp.col_lower_ = {0, 0, 0};
  lp.col_upper_ = {10, 10, 10};
  lp.row_lower_ = {4};
  lp.row_upper_ = {kHighsInf};
  lp.integrality_.assign(3, HighsVarType::kContinuous);
  lp.a_matrix_.start_ = {0, 0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1, 1};
  lp.setMatrixDimensions();
  lp.bilevel_.pairs.emplace_back(0, 1);
  return lp;
}

// Raised bounds and lambda's lower bound after the call with `cutoff`.
struct Outcome {
  HighsInt raised = -1;
  double lambda_lb = -1.0;
  double lambda_root = -1.0;
};

Outcome run(HighsProfiling& profiling, double cutoff) {
  const HighsLp lp = pairModel();
  BeersOptions options;
  options.output_flag = false;
  options.threads = 1;
  options.presolve = "off";
  options.bilevel_presolve_compl_probing = false;
  options.presolve_rule_off = HighsInt{1} << kPresolveRuleProbing;
  HighsCallback callback(nullptr);
  const HighsSolution start;
  BranchAndBound solver(callback, options, lp, start);
  solver.setProfiling(&profiling);
  solver.timer_.start();
  solver.runMipPresolve(-1);
  BranchAndBoundData& data = *solver.mipdata_;
  Outcome r;
  if (solver.numCol() != 3) return r;
  data.getLp().setProfiling(&profiling);
  data.setupDomainPropagation();
  data.getLp().loadModel();
  data.getLp().resolveLp();
  r.lambda_root = data.getLp().colValues()[1];
  // The budget is the solve's work so far; this test books none, so it
  // grants one.
  data.counters_.solve_work.sd_root = 1e9;
  data.upper_limit = cutoff;
  r.raised = data.rootPairDualLowerBounds();
  r.lambda_lb = data.getDomain().col_lower_[1];
  return r;
}

}  // namespace

int main() {
  std::setvbuf(stdout, nullptr, _IONBF, 0);
  Highs owner;
  owner.setOptionValue("output_flag", false);
  owner.setOptionValue("threads", 1);
  if (owner.initializeMultiThreading() != HighsStatus::kOk) return 1;
  HighsProfiling profiling;
  owner.initializeSingleThreadedProfiling(&profiling);

  const Outcome cut = run(profiling, 1.0);
  std::printf("cutoff 1: root lambda %.9g, %d raised, lower bound %.9g\n",
              cut.lambda_root, int(cut.raised), cut.lambda_lb);
  check(cut.lambda_root >= 4.0 - 1e-9, "the root LP puts lambda at 4 or above");
  check(cut.raised == 1, "one bound is raised");
  check(cut.lambda_lb <= 3.0 && cut.lambda_lb >= 3.0 - 1e-5,
        "lambda's lower bound is its minimum 3 under the cutoff");

  const Outcome none = run(profiling, kHighsInf);
  std::printf("no cutoff: %d raised, lower bound %.9g\n", int(none.raised),
              none.lambda_lb);
  check(none.raised == 0 && none.lambda_lb == 0.0,
        "without an incumbent no bound changes");
  return beers_test::failures ? 1 : 0;
}
