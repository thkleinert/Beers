// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// A gain over the incumbent that only the feasibility tolerances make is no
// improvement (BranchAndBoundData::toleranceSizedGain).  The model:
//   min  -y - 3e-6 z + c f + offset
//   s.t. y - x <= 0,  p - 6e-7 z >= 0,  d - 6e-7 z >= 0,
//        x, z binary,  y in [0, 2],  p, d in [0, 1],  f = 1,
//        the pairs p d = 0 and (row p - 6e-7 z >= 0) d = 0.
// - The point y = 1 + 8e-7 at x = 1 passes the feasibility check at 1e-6 and
//   is better than y = 1.  The repaired point does not keep the gain, so the
//   incumbent stays; the point is not reported as rejected.
// - At z = 1 no point is feasible, but p = d = 0 passes the check at 1e-6
//   and gains 3e-6.  The repair LP is infeasible: the point is dropped and
//   reported as rejected.
// - Controls: an exactly feasible point with a gain of that size is taken,
//   and so is the inexact point where its gain is larger.
// - A tree worker keeps its limits at a tolerance-sized gain, reports the
//   point as rejected and buffers it for the next sync.
// The size of a gain is relative to the original objective: with c = -offset
// the original objectives are those without an offset, and so are all
// verdicts.
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "TestUtil.hpp"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/lp_data/Highs.h"

namespace {
using beers_test::check;

const double kInf = std::numeric_limits<double>::infinity();

HighsLp buildModel(const double offset) {
  const HighsVarType integer = HighsVarType::kInteger;
  const HighsVarType continuous = HighsVarType::kContinuous;
  HighsLp model;  // columns x, y, z, p, d, f
  model.num_col_ = 6;
  model.num_row_ = 3;
  model.col_cost_ = {0.0, -1.0, -3e-6, 0.0, 0.0, -offset};
  model.offset_ = offset;
  model.col_lower_ = {0.0, 0.0, 0.0, 0.0, 0.0, 1.0};
  model.col_upper_ = {1.0, 2.0, 1.0, 1.0, 1.0, 1.0};
  model.row_lower_ = {-kInf, 0.0, 0.0};
  model.row_upper_ = {0.0, kInf, kInf};
  model.a_matrix_.format_ = MatrixFormat::kColwise;
  model.a_matrix_.start_ = {0, 1, 2, 4, 5, 6, 6};
  model.a_matrix_.index_ = {0, 0, 1, 2, 1, 2};
  model.a_matrix_.value_ = {-1.0, 1.0, -6e-7, -6e-7, 1.0, 1.0};
  model.integrality_ = {integer,    continuous, integer,
                        continuous, continuous, continuous};
  model.bilevel_.pairs.emplace_back(3, 4);
  model.bilevel_.row_pairs.emplace_back(1, 4, false, 0.0);
  return model;
}

void run(const double offset) {
  const std::string tag = "offset " + std::to_string(offset) + ": ";
  Highs owner;
  owner.setOptionValue("output_flag", false);
  owner.setOptionValue("threads", 1);
  check(owner.initializeMultiThreading() == HighsStatus::kOk, "scheduler");
  const HighsLp model = buildModel(offset);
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
  check(mip.modelstatus_ == HighsModelStatus::kOptimal, tag + "solved");
  BranchAndBoundData& data = *mip.mipdata_;

  const std::vector<double> exact = {1.0, 1.0, 0.0, 0.0, 0.0, 1.0};
  const std::vector<double> inexact = {1.0, 1.0 + 8e-7, 0.0, 0.0, 0.0, 1.0};
  const std::vector<double> unrepairable = {1.0, 1.0, 1.0, 0.0, 0.0, 1.0};
  const int source = kSolutionSourceUserSolution;
  // Objectives in the solving space, without the offset.
  auto objective = [&](const std::vector<double>& x) {
    double obj = 0.0;
    for (int j = 0; j < model.num_col_; ++j) obj += model.col_cost_[j] * x[j];
    return obj;
  };
  auto isBound = [&](const double value, const double expected) {
    return std::fabs(value - expected) < 1e-9;
  };
  // Offers `x` to the serial acceptance with an incumbent of objective `ub`.
  bool rejected = false;
  auto offer = [&](const std::vector<double>& x, const double ub) {
    data.upper_bound = ub;
    rejected = false;
    return data.addIncumbent(x, objective(x), source, false, false, &rejected);
  };
  const double optimum = objective(exact);

  check(!offer(inexact, optimum), tag + "tolerance-sized gain refused");
  check(!rejected, tag + "a repaired point is not a rejection");
  check(data.upper_bound == optimum, tag + "upper bound unchanged");

  check(!offer(unrepairable, optimum), tag + "point without a repair refused");
  check(rejected, tag + "point without a repair rejected");
  check(data.upper_bound == optimum, tag + "upper bound unchanged");

  check(offer(exact, optimum + 5e-6), tag + "small gain of an exact point");
  check(isBound(data.upper_bound, optimum), tag + "its upper bound");

  check(offer(inexact, optimum + 1e-3),
        tag + "larger gain of an inexact point");
  check(isBound(data.upper_bound, objective(inexact)),
        tag + "the inexact point as given");

  check(!data.workers.empty(), tag + "a tree worker");
  if (!data.workers.empty()) {
    TreeWorker& worker = data.workers[0];
    worker.upper_bound = optimum;
    const double limit = worker.upper_limit;
    const size_t buffered = worker.solutions_.size();
    rejected = false;
    worker.addIncumbent(inexact, objective(inexact), source, &rejected);
    check(rejected, tag + "worker: rejected");
    check(worker.upper_bound == optimum && worker.upper_limit == limit,
          tag + "worker: limits unchanged");
    check(worker.solutions_.size() == buffered + 1, tag + "worker: buffered");
    worker.upper_bound = optimum + 1e-3;
    rejected = false;
    worker.addIncumbent(inexact, objective(inexact), source, &rejected);
    check(!rejected && isBound(worker.upper_bound, objective(inexact)),
          tag + "worker: larger gain lowers its bound");
  }
  owner.resetGlobalScheduler(true);
}
}  // namespace

int main() {
  run(0.0);
  run(1e6);
  run(-1e6);
  return beers_test::failures ? 1 : 0;
}
