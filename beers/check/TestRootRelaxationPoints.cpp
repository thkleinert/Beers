// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The relaxation points of the stock heuristics at the root of a pair model
// with binary columns (bilevel_relaxation_heuristics), on a root set up by
// hand:
//  - RENS on a root LP that holds cut rows, on a model with a row that joins
//    the duals to the leader.  Such a row, and a cut with a dual entry, must
//    not bind, since the duals are fixed at 0 there: each of them alone would
//    leave the sub-MIP no point.  A cut without one must bind: the cheapest
//    point of the model's rows violates each of them.
//  - A point enters only during a stock heuristic call, and there is no call
//    where the completion is not available.
//  - A point of another column space is not published, and a restart drops
//    the point.
//  - Feasibility jump stops at the cap of the heuristic call and at the time
//    limit, at the root and in a sub-MIP, whose jump the call is charged; a
//    nested sub-MIP inherits the mark of the leader part.
//  - The cap of the call ends the LP search of RENS on the leader part, its
//    depth-first part included, and no search elsewhere.
//  - Presolve leaves the dominated columns of a leader part alone.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "TestUtil.hpp"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/LpRelaxation.h"
#include "beers/bnb/MipHeuristicHook.h"
#include "beers/bnb/NodeSearch.h"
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

// Drops the incumbent of the root LP solve, whose value would prune a search,
// and with it the primal-dual integral, which starts again as in a new solve:
// it checks that each bound change starts at the bounds it saw last.
void dropIncumbent(BranchAndBoundData& data, TreeWorker& worker) {
  data.incumbent.clear();
  data.upper_bound = data.upper_limit = data.optimality_limit = kHighsInf;
  worker.upper_bound = worker.upper_limit = worker.optimality_limit = kHighsInf;
  data.getLp().setObjectiveLimit(kHighsInf);
  data.primal_dual_integral.initialise();
}

constexpr HighsInt kBinaries = 24;
constexpr HighsInt kPairs = 2;
constexpr HighsInt kCuts = 8;  // of each kind

// min -sum c_i x_i - sum y_j: binaries x, pairs y_j complementary to l_j; a
// knapsack row over x and y, the row l_0 + l_1 >= 0.5 over the duals, and a
// row that joins the two as a corner row of the strong-duality root block
// does: l_0 + l_1 - 0.01 x_0 >= 0.4, valid by the second row and violated
// where the duals are 0.
HighsLp model() {
  HighsLp lp;
  lp.num_col_ = kBinaries + 2 * kPairs;
  lp.num_row_ = 3;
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
    if (dual || j == 0) {
      lp.a_matrix_.index_.push_back(2);
      lp.a_matrix_.value_.push_back(dual ? 1.0 : -0.01);
    }
    lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
  }
  lp.row_lower_ = {-kHighsInf, 0.5, 0.4};
  lp.row_upper_ = {std::floor(0.7 * weight) + 0.5, kHighsInf, kHighsInf};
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
  bool available = true;
  bool completionAvailable() const override { return available; }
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
  CountPoints hook;
  callback.mip_heuristic_hook = &hook;
  atRoot(profiling, lp, callback, [&](BranchAndBoundData& data,
                                                  TreeWorker& worker) {
    data.in_root_heuristics_ = true;
    // The root LP without the cuts ends in an incumbent.
    dropIncumbent(data, worker);
    addCuts(data);
    data.getLp().resolveLp();
    check(data.getLp().numRows() == lp.num_row_ + 2 * kCuts,
          "the root LP holds the cuts");

    HighsLp part;
    data.getLp().exportLp(part);
    data.dropDualBlock(part);
    bool as_expected = part.row_upper_[0] == lp.row_upper_[0] &&
                       part.row_lower_[1] == -kHighsInf &&
                       part.row_lower_[2] == -kHighsInf;
    for (HighsInt i = 0; i < kCuts; ++i)
      as_expected = as_expected &&
                    part.row_upper_[lp.num_row_ + 2 * i] == 1.0 &&
                    part.row_upper_[lp.num_row_ + 2 * i + 1] == kHighsInf;
    check(as_expected, "exactly the rows with a dual entry are free");
    bool fixed = true;
    for (HighsInt j = 0; j < lp.num_col_; ++j)
      fixed = fixed && (part.col_upper_[j] == part.col_lower_[j]) ==
                           (j >= kBinaries + kPairs);
    check(fixed, "exactly the duals are fixed");
    check(part.bilevel_.leader_part && !part.bilevel_.hasComplementarityPairs(),
          "the part is marked and has no pairs");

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
  callback.mip_heuristic_hook = nullptr;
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
    hook.available = false;
    {
      beers::bnb::StockHeuristicScope stock(data, worker, "RENS", 'L');
      check(!stock.admitted(), "no call without the completion");
      offer();
    }
    check(data.relaxation_point_.point.empty(), "and no point");
    hook.available = true;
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

// A model without a feasible point, where only its limits end feasibility jump:
// two rows 2 x(S) = |S| - 1 or |S| over binaries, one of them with an odd side.
HighsLp parityModel() {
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
  return part;
}

// The effort feasibility jump books on the parity model, as the leader part at
// the root of a pair model or, with `submip`, as the model of a sub-MIP on it:
// under the call's cap of `cap` ticks, and after the time limit if `late`.
double jumpEffort(HighsProfiling& profiling, bool submip, double cap,
                  bool late) {
  HighsLp part = parityModel();
  part.bilevel_.leader_part = submip;
  double effort = 0.0;
  HighsCallback callback(nullptr);
  atRoot(profiling, submip ? part : model(), callback,
         [&](BranchAndBoundData& data, TreeWorker& worker) {
           // the options object is atRoot's own, and not const
           if (late)
             const_cast<BeersOptions*>(data.mipsolver.options_mip_)
                 ->time_limit = 0.0;
           if (submip)
             data.mipsolver.jump_tick_cap = cap;
           else
             worker.heur_call_tick_cap = cap;
           data.feasibilityJump(worker,
                                submip ? *data.mipsolver.model_ : part);
           effort = submip ? data.jump_ticks_ : worker.heur_call_work;
         });
  return effort;
}

void testJumpLimits(HighsProfiling& profiling) {
  for (const bool submip : {false, true}) {
    const std::string where = submip ? "in a sub-MIP" : "at the root";
    const double full = jumpEffort(profiling, submip, kHighsInf, false);
    const double capped = jumpEffort(profiling, submip, 1e6, false);
    const double late = jumpEffort(profiling, submip, kHighsInf, true);
    std::printf("feasibility jump %s: %g entries, %g under a cap of 1e6, %g "
                "after the time limit\n",
                where.c_str(), full, capped, late);
    check(capped >= 1e6 && capped < 0.75 * full,
          "feasibility jump " + where + " stops at the cap of the call");
    check(late > 0.0 && late < 0.5 * capped,
          "feasibility jump " + where + " stops at the time limit");
  }
}

// The heuristic call of a sub-MIP on the leader part is charged the sub-MIP's
// feasibility jump, which stops at the call's cap.  The sub-MIP has the rows
// a x <= A, b x <= B and (a + b) x > A + B, which presolve does not refute, so
// that the jump runs to its limit; the model itself has a feasible third row.
// With `nested` the model is itself a leader part, as in a sub-MIP of the call:
// its own sub-MIP inherits the mark, gets what is left of its cap and adds to
// its effort.
void testSubMipCharge(HighsProfiling& profiling, bool nested) {
  constexpr HighsInt n = 2000;
  std::mt19937 gen(1);
  HighsLp lp;
  lp.num_col_ = n + 2;
  lp.num_row_ = 3;
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_.assign(1, 0);
  double sum[2] = {0.0, 0.0};
  for (HighsInt j = 0; j < n + 2; ++j) {
    if (j < n) {
      const double a = 1 + gen() % 50, b = 1 + gen() % 50;
      sum[0] += a;
      sum[1] += b;
      const double column[3] = {a, b, a + b};
      for (HighsInt i = 0; i < 3; ++i) {
        lp.a_matrix_.index_.push_back(i);
        lp.a_matrix_.value_.push_back(column[i]);
      }
    }
    lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
    lp.col_cost_.push_back(j < n ? 1.0 : 0.0);
    // the last two columns are a pair, so that the sub-MIP is one on a leader
    // part
    lp.integrality_.push_back(j < n ? HighsVarType::kInteger
                                    : HighsVarType::kContinuous);
  }
  lp.col_lower_.assign(n + 2, 0.0);
  lp.col_upper_.assign(n + 2, 1.0);
  const double half[2] = {std::floor(sum[0] / 2), std::floor(sum[1] / 2)};
  lp.row_lower_ = {-kHighsInf, -kHighsInf, 0.5 * (half[0] + half[1])};
  lp.row_upper_ = {half[0], half[1], kHighsInf};
  lp.setMatrixDimensions();
  lp.bilevel_.leader_part = nested;
  if (!nested) lp.bilevel_.pairs.emplace_back(n, n + 1);
  HighsCallback callback(nullptr);
  CountPoints hook;
  callback.mip_heuristic_hook = &hook;
  atRoot(profiling, lp, callback, [&](BranchAndBoundData& data,
                                      TreeWorker& worker) {
    data.in_root_heuristics_ = true;
    if (nested)
      data.mipsolver.jump_tick_cap = 1e6;
    else
      worker.heur_call_tick_cap = 1e6;
    HighsLp submip;
    data.getLp().exportLp(submip);
    submip.row_lower_[2] = half[0] + half[1] + 1.0;
    HighsBasis basis;
    data.getLp().getBasis(basis);
    data.heuristics.solveSubMip(worker, std::move(submip), basis, 0.5,
                                data.getDomain().col_lower_,
                                data.getDomain().col_upper_, 1, 1, 1);
    const double charged = nested ? data.jump_ticks_ : worker.heur_call_work;
    std::printf("%s charged %g ticks\n", nested ? "nested sub-MIP" : "sub-MIP",
                charged);
    check(charged >= 1e6 && charged < 1.4e6,
          nested ? "a sub-MIP is charged its own sub-MIP's feasibility jump"
                 : "the call is charged the sub-MIP's feasibility jump, up to "
                   "its cap");
  });
  callback.mip_heuristic_hook = nullptr;
}

// 40 triangles of binaries with a row x_i + x_j <= 1 per edge, and one pair:
// every binary is 0.5 in the root LP point, so that the RENS search has to
// round columns and solve LPs before it has fixed enough of them.
HighsLp triangles() {
  constexpr HighsInt n = 120;
  HighsLp lp;
  lp.num_col_ = n + 2;
  lp.num_row_ = n;
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_.assign(1, 0);
  for (HighsInt j = 0; j < n + 2; ++j) {
    if (j < n) {  // row j joins column j and the next one of its triangle
      const HighsInt first = j - j % 3;
      const HighsInt rows[2] = {j, first + (j - first + 2) % 3};
      for (const HighsInt row : {std::min(rows[0], rows[1]),
                                 std::max(rows[0], rows[1])}) {
        lp.a_matrix_.index_.push_back(row);
        lp.a_matrix_.value_.push_back(1.0);
      }
    }
    lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
    lp.col_cost_.push_back(j < n ? -100.0 - j % 7 : 0.0);
    lp.integrality_.push_back(j < n ? HighsVarType::kInteger
                                    : HighsVarType::kContinuous);
  }
  lp.col_lower_.assign(n + 2, 0.0);
  lp.col_upper_.assign(n + 2, 1.0);
  lp.row_lower_.assign(n, -kHighsInf);
  lp.row_upper_.assign(n, 1.0);
  lp.setMatrixDimensions();
  lp.bilevel_.pairs.emplace_back(n, n + 1);
  return lp;
}

// The LP iterations of a RENS call outside its sub-MIPs, and whether it reports
// a stop on its cap of `cap` ticks; as on a model without the search on the
// leader part if `!leader_part`.
struct RensWork {
  int64_t search_iterations = 0;
  bool cap_used = false;
};
RensWork rensWork(HighsProfiling& profiling, bool leader_part, double cap) {
  RensWork work;
  HighsCallback callback(nullptr);
  CountPoints hook;
  callback.mip_heuristic_hook = &hook;
  atRoot(profiling, triangles(), callback, [&](BranchAndBoundData& data,
                                           TreeWorker& worker) {
    data.in_root_heuristics_ = leader_part;
    dropIncumbent(data, worker);
    data.rootlpsol = data.getLp().colValues();
    worker.heur_call_tick_cap = cap;
    const int64_t before = worker.getHeurLpIterations();
    data.heuristics.RENS(worker, data.rootlpsol);
    work.search_iterations = worker.getHeurLpIterations() - before -
                             worker.heur_call_submip_iters;
    work.cap_used = worker.heurCallCapUsed();
  });
  callback.mip_heuristic_hook = nullptr;
  return work;
}

// The cap of a call bounds the LPs of the RENS search on the leader part of a
// pair model, and only there.
void testRensSearchCap(HighsProfiling& profiling) {
  const RensWork full = rensWork(profiling, true, kHighsInf);
  const RensWork capped = rensWork(profiling, true, 1.0);
  std::printf("RENS search: %d LP iterations, %d under a cap of one tick\n",
              (int)full.search_iterations, (int)capped.search_iterations);
  check(!full.cap_used && capped.search_iterations < full.search_iterations &&
            capped.cap_used,
        "the cap of the call ends the RENS search and the call");
  const RensWork other = rensWork(profiling, false, kHighsInf);
  const RensWork other_capped = rensWork(profiling, false, 1.0);
  check(other.search_iterations > 0 &&
            other_capped.search_iterations >= other.search_iterations,
        "the search is not capped without the leader part");

  // the depth-first search of RENS: no node after a stopped LP
  HighsCallback callback(nullptr);
  int64_t nodes[2] = {0, 0};
  for (const bool stop : {false, true})
    atRoot(profiling, model(), callback, [&](BranchAndBoundData& data,
                                             TreeWorker& worker) {
      dropIncumbent(data, worker);
      HighsPseudocost pscost(worker.getPseudocost());
      NodeSearch search(worker, pscost);
      search.setHeuristic(true);
      LpRelaxation lp(worker.getLpRelaxation());
      lp.setMipWorker(worker);
      lp.setObjectiveLimit(kHighsInf);
      search.setLpRelaxation(&lp);
      search.createNewNode();
      search.setMinReliable(0);
      search.setStopAtWorkDeadline(stop);
      if (stop) lp.setWorkDeadline(lp.effort());
      // move a bound that the LP point uses, so that the LP has work to do
      const auto& frac = lp.getFractionalIntegers();
      if (!frac.empty())
        search.branchUpwards(frac[0].first, 1.0, frac[0].second);
      search.solveDepthFirst(10, 1000);
      nodes[stop] = search.getLocalNodes();
    });
  std::printf("depth-first search: %d nodes, %d after the work deadline\n",
              (int)nodes[0], (int)nodes[1]);
  check(nodes[0] > 1 && nodes[1] == 1,
        "the depth-first search ends at a stopped LP");
}

// Presolver::dominatedColumns fixes columns of random set packing models, but
// not of one marked as the leader part of a pair model.
void testDominatedColumns(HighsProfiling& profiling) {
  HighsInt kept[2] = {0, 0};
  for (unsigned seed = 0; seed < 20; ++seed)
    for (const bool marked : {false, true}) {
      std::mt19937 gen(seed);
      HighsLp lp;
      lp.num_col_ = 30;
      lp.num_row_ = 12;
      lp.a_matrix_.format_ = MatrixFormat::kColwise;
      lp.a_matrix_.start_.assign(1, 0);
      for (HighsInt j = 0; j < lp.num_col_; ++j) {
        lp.col_cost_.push_back(-double(1 + gen() % 9));
        for (HighsInt i = 0; i < lp.num_row_; ++i)
          if (gen() % 4 == 0) {
            lp.a_matrix_.index_.push_back(i);
            lp.a_matrix_.value_.push_back(1.0);
          }
        lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
      }
      lp.col_lower_.assign(lp.num_col_, 0.0);
      lp.col_upper_.assign(lp.num_col_, 1.0);
      lp.integrality_.assign(lp.num_col_, HighsVarType::kInteger);
      lp.row_lower_.assign(lp.num_row_, -kHighsInf);
      lp.row_upper_.assign(lp.num_row_, 1.0);
      lp.setMatrixDimensions();
      lp.bilevel_.leader_part = marked;
      BeersOptions options;
      options.output_flag = false;
      options.threads = 1;
      HighsCallback callback(nullptr);
      const HighsSolution start;
      BranchAndBound solver(callback, options, lp, start);
      solver.setProfiling(&profiling);
      solver.timer_.start();
      solver.improving_solution_file_ = nullptr;
      solver.solution_objective_ = kHighsInf;
      solver.runMipPresolve(-1);
      kept[marked] += solver.numCol();
    }
  std::printf("presolve keeps %d columns, %d of the marked models\n",
              (int)kept[0], (int)kept[1]);
  check(kept[1] > kept[0], "a leader part keeps its dominated columns");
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
  testJumpLimits(profiling);
  for (const bool nested : {false, true}) testSubMipCharge(profiling, nested);
  testRensSearchCap(profiling);
  testDominatedColumns(profiling);
  return beers_test::failures ? 1 : 0;
}
