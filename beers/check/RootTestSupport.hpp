// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The root of a hand-built model, set up without a solve, for the tests that
// call the root's steps one by one (TestRootIntegerCuts,
// TestRootRelaxationPoints).
#ifndef BEERS_CHECK_ROOT_TEST_SUPPORT_HPP
#define BEERS_CHECK_ROOT_TEST_SUPPORT_HPP 1

#include <functional>

#include "TestUtil.hpp"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/SeparationDiagnostics.h"
#include "beers/bnb/TreeWorker.h"
#include "beers/lp_data/Highs.h"

namespace beers_test {

// Solves the root LP of `lp`, a model that MIP presolve is not to change, and
// hands the root to `test`.  `callback` can carry a heuristic hook.
inline void atRoot(HighsProfiling& profiling, const HighsLp& lp,
                   HighsCallback& callback,
                   const std::function<void(BranchAndBoundData&, TreeWorker&)>&
                       test) {
  BeersOptions options;
  options.output_flag = false;
  options.threads = 1;
  options.presolve = "off";
  const HighsSolution start;
  BranchAndBound solver(callback, options, lp, start);
  solver.setProfiling(&profiling);
  solver.timer_.start();
  // No start solution and no solution file (BranchAndBound::run sets both).
  solver.improving_solution_file_ = nullptr;
  solver.solution_objective_ = kHighsInf;
  solver.runMipPresolve(-1);
  BranchAndBoundData& data = *solver.mipdata_;
  beers_test::check(solver.numCol() == lp.num_col_ &&
                        solver.numRow() == lp.num_row_,
                    "the model reaches the root as it is");
  // What run() and the root evaluation set up for the separators.
  data.counters_.separation_diagnostics.reset(
      new beers::bnb::SeparationDiagnostics());
  solver.separation_diagnostics_ = data.counters_.separation_diagnostics.get();
  data.root_eval_active_ = true;
  data.getLp().setProfiling(&profiling);
  data.runSetup();
  data.getLp().loadModel();
  data.getLp().resolveLp();
  data.workers.emplace_back(solver, &data.getLp(), &data.getDomain(),
                            &data.getCutPool(), &data.getConflictPool(),
                            &data.getPseudoCost());
  test(data, data.workers[0]);
}

}  // namespace beers_test

#endif  // BEERS_CHECK_ROOT_TEST_SUPPORT_HPP
