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
//   point as rejected and buffers it for the next sync, unless the point is a
//   leaf's that is re-solved.  The gain is measured against the best incumbent
//   any worker published.
// - The sync offers the points the workers took before the others.
// - A worker buffers a point that only candidate one-opt improves, by a
//   tolerance-sized gain.
// - The acceptance counts the points it takes to the original space, which
//   complementarityLns charges: a point refused by the pair check or for its
//   objective is not counted.
// - A certified original point is stored as it is although its image in the
//   solving space, here made infeasible by hand, fails the check; without the
//   original point the image is refused (control).  It is also stored when
//   candidate one-opt gets the image accepted at a worse objective.
// - A node closed without a proof does not count against an incumbent that its
//   bound improves on by a tolerance-sized gain only.
// The size of a gain is relative to the original objective: with c = -offset
// the original objectives are those without an offset, and so are all
// verdicts.
#include <algorithm>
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
  model.a_matrix_.num_col_ = model.num_col_;
  model.a_matrix_.num_row_ = model.num_row_;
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
  // The bound is set by hand, past the primal-dual integral's bookkeeping
  // of the previous bounds, so the integral starts afresh.
  auto offer = [&](const std::vector<double>& x, const double ub) {
    data.upper_bound = ub;
    data.primal_dual_integral.initialise();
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

  // The image violates the first row and a pair, and has no repair.
  const std::vector<double> image = {0.0, 1.0, 1.0, 1.0, 1.0, 1.0};
  check(!offer(image, optimum + 1.0), tag + "infeasible image refused");
  check(data.upper_bound == optimum + 1.0, tag + "upper bound unchanged");
  data.primal_dual_integral.initialise();
  check(data.addIncumbent(image, optimum, source, false, true, nullptr, &exact),
        tag + "certified original point taken");
  check(isBound(data.upper_bound, optimum), tag + "its upper bound");
  check(mip.solution_ == exact, tag + "the original point is stored");

  // Candidate one-opt moves z of an image that lost y: the moved image is
  // taken at the objective -3e-6, and the original point, better at -1,
  // follows.
  const std::vector<double> lost = {1.0, 0.0, 0.0, 6e-7, 6e-7, 1.0};
  data.upper_bound = optimum + 2.0;
  data.primal_dual_integral.initialise();
  data.root_primal_.one_opt_cols_ = {2};
  data.root_primal_.one_opt_pair_row_.assign(model.num_row_, 0);
  check(data.addIncumbent(lost, optimum, source, false, true, nullptr, &exact),
        tag + "one-opt of an image: taken");
  check(isBound(data.upper_bound, optimum) && mip.solution_ == exact,
        tag + "one-opt of an image: the better original point is stored");
  data.root_primal_.one_opt_cols_.clear();

  check(data.withinToleranceSizedGain(optimum - 5e-6, optimum) &&
            data.withinToleranceSizedGain(optimum + 1.0, optimum),
        tag + "bound settled by the incumbent");
  check(!data.withinToleranceSizedGain(optimum - 5e-5, optimum) &&
            !data.withinToleranceSizedGain(optimum, kInf),
        tag + "bound not settled by the incumbent");

  // The status at the end of an exhausted tree with such a node.
  auto status = [&](const double unsolved) {
    data.unsolved_node_lb_ = unsolved;
    mip.modelstatus_ = HighsModelStatus::kNotset;
    mip.finalizeModelStatus(true, true, false, true);
    data.unsolved_node_lb_ = kInf;
    return mip.modelstatus_;
  };
  data.optimality_limit = optimum - 1e-7;
  check(status(optimum - 5e-6) == HighsModelStatus::kOptimal,
        tag + "Optimal with a node settled by the incumbent");
  check(status(optimum - 5e-5) == HighsModelStatus::kUnknown,
        tag + "Unknown with a node it does not settle");

  check(offer(exact, optimum + 5e-6), tag + "small gain of an exact point");
  check(isBound(data.upper_bound, optimum), tag + "its upper bound");

  check(offer(inexact, optimum + 1e-3),
        tag + "larger gain of an inexact point");
  check(isBound(data.upper_bound, objective(inexact)),
        tag + "the inexact point as given");

  const std::vector<double> open_pair = {1.0, 1.0, 0.0, 0.5, 0.5, 1.0};
  auto transforms = [&](const std::vector<double>& x, const double ub) {
    const int64_t before = data.root_primal_.addinc_transforms_;
    offer(x, ub);
    return data.root_primal_.addinc_transforms_ - before;
  };
  check(transforms(open_pair, optimum + 1e-3) == 0,
        tag + "a point that violates a pair is not transformed");
  check(transforms(exact, optimum) == 0,
        tag + "a point that does not improve is not transformed");
  check(transforms(exact, optimum + 1e-3) == 1,
        tag + "a taken point is transformed once");
  check(transforms(unrepairable, optimum) == 1,
        tag + "a point refused in the original space is transformed once");

  check(!data.workers.empty(), tag + "a tree worker");
  if (!data.workers.empty()) {
    TreeWorker& worker = data.workers[0];
    // The state the workers of the asynchronous tree share, with an incumbent
    // of objective `ub` synced.
    auto& shared = data.async_limits_;
    auto sync = [&](const double ub) {
      data.upper_bound = ub;
      data.primal_dual_integral.initialise();
      data.upper_limit = data.computeNewUpperLimit(ub, 0.0, 0.0);
      data.optimality_limit = data.upper_limit;
      worker.upper_bound = ub;
      worker.upper_limit = data.upper_limit;
      worker.optimality_limit = data.optimality_limit;
      worker.solutions_.clear();
      shared.live_ = true;
      shared.rebase(ub, data.upper_limit, data.optimality_limit);
    };
    sync(optimum);
    const double limit = worker.upper_limit;
    const size_t buffered = worker.solutions_.size();
    rejected = false;
    worker.addIncumbent(inexact, objective(inexact), source, &rejected);
    check(rejected, tag + "worker: rejected");
    check(worker.upper_bound == optimum && worker.upper_limit == limit,
          tag + "worker: limits unchanged");
    check(worker.solutions_.size() == buffered + 1, tag + "worker: buffered");
    // A leaf that is re-solved at a tight tolerance: nothing to buffer.
    rejected = false;
    worker.addIncumbent(inexact, objective(inexact), source, &rejected, true);
    check(rejected && worker.solutions_.size() == buffered + 1,
          tag + "worker: the point of a retried leaf is not buffered");

    sync(optimum + 1e-3);
    rejected = false;
    worker.addIncumbent(inexact, objective(inexact), source, &rejected);
    check(!rejected && isBound(worker.upper_bound, objective(inexact)),
          tag + "worker: larger gain lowers its bound");
    check(shared.incumbent_ == worker.upper_bound &&
              shared.upper_.load() == worker.upper_limit,
          tag + "worker: larger gain published");

    // Another worker published an incumbent after this one's last sync: a
    // gain that is tolerance-sized against it is not a large one.
    sync(optimum + 1e-3);
    const double other_limit = data.computeNewUpperLimit(optimum, 0.0, 0.0);
    shared.publish(optimum, other_limit, other_limit);
    rejected = false;
    worker.addIncumbent(inexact, objective(inexact), source, &rejected);
    check(rejected, tag + "shared incumbent: rejected");
    check(isBound(worker.upper_bound, optimum + 1e-3),
          tag + "shared incumbent: the worker's bound unchanged");
    check(shared.incumbent_ == optimum && shared.upper_.load() == other_limit,
          tag + "shared incumbent: nothing published");
    check(worker.solutions_.size() == 1, tag + "shared incumbent: buffered");

    // The sync offers the points the workers took first, whatever the order
    // of the workers: the untaken point meets the incumbent it was judged
    // against, not the older one.
    sync(optimum + 1e-3);
    worker.addIncumbent(inexact, objective(inexact), source);
    worker.addIncumbent(unrepairable, objective(unrepairable), source);
    check(worker.solutions_.size() == 2, tag + "sync: two points buffered");
    std::reverse(worker.solutions_.begin(), worker.solutions_.end());
    data.syncSolutions();
    check(isBound(data.upper_bound, objective(inexact)),
          tag + "sync: the taken point is the incumbent");
    check(worker.solutions_.empty(), tag + "sync: buffers emptied");

    // Candidate one-opt moves z to 1, a tolerance-sized gain; the point as
    // given does not improve.  The serial acceptance has to see the point.
    sync(optimum);
    data.root_primal_.one_opt_cols_ = {2};
    data.root_primal_.one_opt_pair_row_.assign(model.num_row_, 0);
    const std::vector<double> movable = {1.0, 1.0, 0.0, 6e-7, 6e-7, 1.0};
    rejected = false;
    worker.addIncumbent(movable, objective(movable), source, &rejected);
    check(worker.solutions_.size() == 1, tag + "one-opt: buffered");
    check(!rejected && worker.upper_bound == optimum &&
              shared.incumbent_ == optimum,
          tag + "one-opt: limits unchanged");
    data.root_primal_.one_opt_cols_.clear();
    worker.solutions_.clear();
    shared.live_ = false;
  }
  owner.resetGlobalScheduler(true);
}
}  // namespace

int main() {
  beers::bnb::UserSolutionState::UserSolutionCertification certified;
  certified.point = {1.0};
  certified.repaired_point = {2.0};
  check(certified.acceptedPoint() == certified.point, "point as given");
  certified.repaired = true;
  check(certified.acceptedPoint() == certified.repaired_point,
        "point with re-derived duals");
  run(0.0);
  run(1e6);
  run(-1e6);
  return beers_test::failures ? 1 : 0;
}
