// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// A gain over the incumbent that only the feasibility tolerances make is no
// improvement (BranchAndBoundData::toleranceSizedGain): on
//   min -y  s.t.  y - x <= 0,  x binary,  y in [0, 2],
//   and the pair p d = 0 of two columns in [0, 1] without cost,
// with optimum -1 at (1, 1, 0, 0), the point (1, 1 + 8e-7, 0, 0) passes the feasibility
// check at 1e-6 and has a better objective.  The repaired point does not
// keep the gain, so the incumbent stays.  Two controls: a feasible point with
// a gain of the same size is taken, and the inexact point is taken as it is
// where its gain is larger than the tolerances can make.
#include <cmath>
#include <limits>
#include <vector>

#include "TestUtil.hpp"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/lp_data/Highs.h"

namespace {
using beers_test::check;

void run() {
  Highs owner;
  owner.setOptionValue("output_flag", false);
  owner.setOptionValue("threads", 1);
  check(owner.initializeMultiThreading() == HighsStatus::kOk, "scheduler");
  HighsLp model;
  model.num_col_ = 4;
  model.num_row_ = 1;
  model.col_cost_ = {0.0, -1.0, 0.0, 0.0};
  model.col_lower_ = {0.0, 0.0, 0.0, 0.0};
  model.col_upper_ = {1.0, 2.0, 1.0, 1.0};
  model.row_lower_ = {-std::numeric_limits<double>::infinity()};
  model.row_upper_ = {0.0};
  model.a_matrix_.format_ = MatrixFormat::kColwise;
  model.a_matrix_.start_ = {0, 1, 2, 2, 2};
  model.a_matrix_.index_ = {0, 0};
  model.a_matrix_.value_ = {-1.0, 1.0};
  model.integrality_ = {HighsVarType::kInteger, HighsVarType::kContinuous,
                        HighsVarType::kContinuous, HighsVarType::kContinuous};
  model.bilevel_.pairs.emplace_back(2, 3);
  BeersOptions options = owner.getOptions();
  options.presolve = "off";
  options.time_limit = 30;
  HighsCallback callback(nullptr);
  HighsSolution start;
  BranchAndBound mip(callback, options, model, start);
  HighsProfiling profiling;
  profiling.multi_threaded = false;
  profiling.initialize(mip.timer_, false);
  mip.setProfiling(&profiling);
  mip.run();
  check(mip.modelstatus_ == HighsModelStatus::kOptimal, "solved");
  BranchAndBoundData& data = *mip.mipdata_;
  check(std::fabs(data.upper_bound + 1.0) < 1e-9, "optimum -1");

  const std::vector<double> exact = {1.0, 1.0, 0.0, 0.0};
  const std::vector<double> inexact = {1.0, 1.0 + 8e-7, 0.0, 0.0};
  const int source = kSolutionSourceUserSolution;

  const double optimum = data.upper_bound;
  check(!data.trySolution(inexact, source), "tolerance-sized gain refused");
  check(!(data.upper_bound != optimum), "upper bound unchanged");

  data.upper_bound = optimum + 5e-6;
  check(data.trySolution(exact, source), "small gain of a feasible point");
  check(!(data.upper_bound != -1.0), "upper bound of the feasible point");

  data.upper_bound = optimum + 1.0;
  check(data.trySolution(inexact, source), "large gain of an inexact point");
  check(!(data.upper_bound != -inexact[1]), "the inexact point as given");
  owner.resetGlobalScheduler(true);
}
}  // namespace

int main() {
  run();
  return beers_test::failures ? 1 : 0;
}
