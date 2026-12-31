// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The relaxation points of the stock heuristics at the root of a pair model
// with binary columns (bilevel_relaxation_heuristics), on a root set up by
// hand:
//  - RENS on a root LP that holds cut rows.  A cut with a dual entry must not
//    bind, since the duals are fixed at 0 there: each of these cuts alone
//    would leave the sub-MIP no point.  A cut without one must bind: the
//    cheapest point of the model's rows violates each of them.
//  - A point enters only during a stock heuristic call.
//  - A point of another column space is not published, and a restart drops
//    the point.
//  - Feasibility jump on the part of a pair model stops at the time limit.
#include <cmath>
#include <cstdio>
#include <functional>
#include <vector>

#include "TestUtil.hpp"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/MipHeuristicHook.h"
#include "beers/bnb/SeparationDiagnostics.h"
#include "beers/bnb/TreeWorker.h"
#include "beers/lp_data/Highs.h"

namespace {

using beers_test::check;

// Solves the root LP of `lp`, a model that MIP presolve is not to change, and
// hands the root to `test`.  `callback` can carry a heuristic hook.
void atRoot(HighsProfiling& profiling, const HighsLp& lp,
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
  check(solver.numCol() == lp.num_col_ &&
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

constexpr HighsInt kBinaries = 24;
constexpr HighsInt kPairs = 2;
constexpr HighsInt kCuts = 8;  // of each kind

// min -sum c_i x_i - sum y_j: binaries x, pairs y_j complementary to l_j; a
// knapsack row over x and y, and the row l_0 + l_1 >= 0.5 over the duals.
HighsLp model() {
  HighsLp lp;
  lp.num_col_ = kBinaries + 2 * kPairs;
  lp.num_row_ = 2;
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_.assign(1, 0);
  double weight = 0.0;
  for (HighsInt j = 0; j < lp.num_col_; ++j) {
    const bool binary = j < kBinaries;
    const bool dual = j >= kBinaries + kPairs;
    const double w = binary ? 3 + (7 * j) % 11 : 1.0;
    if (binary) weight += w;
    lp.col_cost_.push_back(binary ? -(w + 1 + (5 * j) % 7) : dual ? 0.0 : -1.0);
    lp.col_lower_.push_back(0.0);
    lp.col_upper_.push_back(binary ? 1.0 : 2.0);
    lp.integrality_.push_back(binary ? HighsVarType::kInteger
                                     : HighsVarType::kContinuous);
    lp.a_matrix_.index_.push_back(dual ? 1 : 0);
    lp.a_matrix_.value_.push_back(w);
    lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
  }
  lp.row_lower_ = {-kHighsInf, 0.5};
  lp.row_upper_ = {std::floor(0.7 * weight) + 0.5, kHighsInf};
  lp.setMatrixDimensions();
  for (HighsInt j = 0; j < kPairs; ++j)
    lp.bilevel_.pairs.emplace_back(kBinaries + j, kBinaries + kPairs + j);
  return lp;
}

// Cut i of the first kind: x_2i + x_2i+1 <= 1.
double activity(const std::vector<double>& x, HighsInt i) {
  return x[2 * i] + x[2 * i + 1];
}

// The two kinds alternate, so that no rule that treats all cuts alike, and no
// run of equal bytes behind an array of the model's rows, passes.
void addCuts(BranchAndBoundData& data) {
  HighsCutSet cuts;
  const auto add = [&](std::vector<HighsInt> inds, std::vector<double> vals,
                       double rhs) {
    cuts.cutindices.push_back(data.getCutPool().addCut(
        data.mipsolver, inds.data(), vals.data(), (HighsInt)inds.size(), rhs,
        CutSense::kLe, false, false, false));
    cuts.cutpools.push_back(0);
  };
  const HighsInt dual = kBinaries + kPairs;
  for (HighsInt i = 0; i < kCuts; ++i) {
    add({2 * i, 2 * i + 1}, {1.0, 1.0}, 1.0);
    // valid by the row of the duals, violated where they are 0
    add({i, dual, dual + 1}, {0.01, -1.0, -1.0}, -0.4);
  }
  cuts.resize(5 * kCuts);
  HighsInt k = 0;
  for (HighsInt i = 0; i < cuts.numCuts(); ++i) {
    HighsInt len;
    const HighsInt* inds;
    const double* vals;
    cuts.ARstart_[i] = k;
    data.getCutPool().getCut(cuts.cutindices[i], len, inds, vals);
    for (HighsInt e = 0; e < len; ++e, ++k) {
      cuts.ARindex_[k] = inds[e];
      cuts.ARvalue_[k] = vals[e];
    }
    cuts.upper_[i] = data.getCutPool().getRhs()[cuts.cutindices[i]];
  }
  cuts.ARstart_[cuts.numCuts()] = k;
  data.getLp().addCuts(cuts);
}

class CountPoints : public MipHeuristicHook {
 public:
  int points = 0;
  int empty = 0;
  void runHeuristics(MipHeuristicCallPoint call_point,
                     const HighsCallbackOutput& out,
                     HighsCallbackInput&) override {
    if (call_point != MipHeuristicCallPoint::kRelaxationPoint) return;
    ++points;
    empty += out.mip_solution.empty();
  }
};

void testRensWithCuts(HighsProfiling& profiling) {
  const HighsLp lp = model();
  HighsCallback callback(nullptr);
  atRoot(profiling, lp, callback, [&](BranchAndBoundData& data,
                                                  TreeWorker& worker) {
    data.in_root_heuristics_ = true;
    // The root LP without the cuts ends in an incumbent, whose value would
    // prune RENS: drop it.
    data.incumbent.clear();
    data.upper_bound = data.upper_limit = data.optimality_limit = kHighsInf;
    worker.upper_bound = worker.upper_limit = worker.optimality_limit =
        kHighsInf;
    data.getLp().setObjectiveLimit(kHighsInf);
    addCuts(data);
    data.getLp().resolveLp();
    check(data.getLp().numRows() == lp.num_row_ + 2 * kCuts,
          "the root LP holds the cuts");

    HighsLp part;
    data.getLp().exportLp(part);
    data.dropDualBlock(part);
    bool as_expected = part.row_upper_[0] == lp.row_upper_[0] &&
                       part.row_lower_[1] == -kHighsInf;
    for (HighsInt i = 0; i < kCuts; ++i)
      as_expected = as_expected && part.row_upper_[2 + 2 * i] == 1.0 &&
                    part.row_upper_[3 + 2 * i] == kHighsInf;
    check(as_expected, "exactly the rows with a dual entry are free");

    data.rootlpsol = data.getLp().colValues();
    {
      beers::bnb::StockHeuristicScope stock(data, worker, "RENS", 'L');
      check(stock.admitted(), "RENS is admitted");
      data.heuristics.RENS(worker, data.rootlpsol);
    }
    const std::vector<double>& x = data.relaxation_point_.point;
    check((HighsInt)x.size() == lp.num_col_, "RENS finds a point");
    if (x.empty()) return;
    bool holds = true;
    for (HighsInt i = 0; i < kCuts; ++i)
      holds = holds && activity(x, i) <= 1.0 + 1e-6;
    check(holds, "the point satisfies the cuts without a dual entry");
  });
}

void testHeldPoint(HighsProfiling& profiling) {
  const HighsLp lp = model();
  HighsCallback callback(nullptr);
  CountPoints hook;
  callback.mip_heuristic_hook = &hook;
  atRoot(profiling, lp, callback, [&](BranchAndBoundData& data,
                                                  TreeWorker& worker) {
    data.in_root_heuristics_ = true;
    // integral, and it violates the first pair
    std::vector<double> x(lp.num_col_, 0.0);
    x[kBinaries] = x[kBinaries + kPairs] = 1.0;
    const auto offer = [&] {
      data.addIncumbent(x, -1.0, kSolutionSourceSolveLp);
    };
    offer();
    check(data.relaxation_point_.point.empty(),
          "a point outside a call is not kept");
    {
      beers::bnb::StockHeuristicScope stock(data, worker, "RENS", 'L');
      offer();
    }
    check(data.relaxation_point_.point == x, "a point of a call is kept");
    const int before = hook.points;
    data.completeRelaxationPoint();
    check(hook.points == before + 1 && hook.empty == 0,
          "the point is handed over");
    check(data.relaxation_point_.point.empty(), "and dropped");

    data.relaxation_point_.point.assign(lp.num_col_ + 1, 0.0);
    data.completeRelaxationPoint();
    check(hook.points - hook.empty == before + 1,
          "a point of another column space is not published");

    data.relaxation_point_.point = x;
    data.performRestart();
    check(data.relaxation_point_.point.empty(), "a restart drops the point");
  });
  callback.mip_heuristic_hook = nullptr;
}

// The effort feasibility jump books on a model without a feasible point, where
// only its limits end it: two rows 2 x(S) = |S| - 1 or |S| over binaries, one
// of them with an odd side.
double jumpEffort(HighsProfiling& profiling, bool late) {
  constexpr HighsInt n = 4000;
  HighsLp part;
  part.num_col_ = n;
  part.num_row_ = 2;
  part.col_cost_.assign(n, 1.0);
  part.col_lower_.assign(n, 0.0);
  part.col_upper_.assign(n, 1.0);
  part.integrality_.assign(n, HighsVarType::kInteger);
  part.row_lower_ = part.row_upper_ = {double(n - 1), double(n)};
  part.a_matrix_.format_ = MatrixFormat::kColwise;
  part.a_matrix_.start_.assign(1, 0);
  for (HighsInt j = 0; j < n; ++j) {
    for (HighsInt i = 0; i < 2; ++i) {
      part.a_matrix_.index_.push_back(i);
      part.a_matrix_.value_.push_back(2.0);
    }
    part.a_matrix_.start_.push_back((HighsInt)part.a_matrix_.index_.size());
  }
  part.setMatrixDimensions();

  double effort = 0.0;
  HighsCallback callback(nullptr);
  atRoot(profiling, model(), callback, [&](BranchAndBoundData& data,
                                           TreeWorker& worker) {
    // the options object is atRoot's own, and not const
    if (late)
      const_cast<BeersOptions*>(data.mipsolver.options_mip_)->time_limit = 0.0;
    const double before = worker.heur_call_work;
    data.feasibilityJump(worker, part);
    effort = worker.heur_call_work - before;
  });
  return effort;
}

void testJumpTimeLimit(HighsProfiling& profiling) {
  const double full = jumpEffort(profiling, false);
  const double late = jumpEffort(profiling, true);
  std::printf("feasibility jump: %g entries, %g after the time limit\n", full,
              late);
  check(late > 0.0 && late < 0.5 * full,
        "feasibility jump stops at the time limit");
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
  testRensWithCuts(profiling);
  testHeldPoint(profiling);
  testJumpTimeLimit(profiling);
  return beers_test::failures ? 1 : 0;
}
