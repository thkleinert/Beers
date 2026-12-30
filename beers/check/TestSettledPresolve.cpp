// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// A presolve that leaves no column settles the solve only if the original
// model accepts a solution of the objective presolve found
// (BranchAndBoundData::settleAtPresolvePoint); otherwise the model is solved
// again without presolve.  Every model here has the rows
//   x + y = 0,   1e-3 x + (1e-3 + 5e-10) y + w  <= or >=  side
// with y up to 1e6.  Substituting x leaves 5e-10 y, worth up to 5e-4.  The
// test stands in for a presolve that loses this term: presolve reads the
// model without it (coefficient 1e-3), and the term is put back when presolve
// reports its reductions (PresolveLoss), before the point it leaves is
// checked.  The rest of the model presolves away.  The first presolve is the
// one that empties the model; the restart presolve takes the same path on the
// instance synth_settled_restart.
#include <cmath>
#include <cstring>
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

// Columns b (binary, at least b_lower), y, x, w; the third row is
// y - b_coef b >= 0.
struct Model {
  std::vector<double> cost;
  double row_lower;
  double row_upper;
  double b_coef;
  double b_lower = 0.0;
  double w_upper = 0.0;
};

HighsLp buildModel(const Model& m, const double offset, const bool maximize) {
  HighsLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 3;
  lp.col_cost_ = m.cost;
  lp.offset_ = offset;
  if (maximize) {
    lp.sense_ = ObjSense::kMaximize;
    lp.offset_ = -offset;
    for (double& c : lp.col_cost_) c = -c;
  }
  lp.col_lower_ = {m.b_lower, 0.0, -kInf, 0.0};
  lp.col_upper_ = {1.0, 1e6, kInf, m.w_upper};
  lp.row_lower_ = {0.0, m.row_lower, 0.0};
  lp.row_upper_ = {0.0, m.row_upper, kInf};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = {0, 1, 4, 6, 7};
  lp.a_matrix_.index_ = {2, 0, 1, 2, 0, 1, 1};
  lp.a_matrix_.value_ = {-m.b_coef, 1.0, 1e-3 + 5e-10, 1.0, 1.0, 1e-3, 1.0};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kContinuous,
                     HighsVarType::kContinuous, HighsVarType::kContinuous};
  return lp;
}

// Takes the term 5e-10 y out of the second row for the time of presolve: the
// solver's first log line about presolve puts it back.
constexpr size_t kTermPosition = 2;
struct PresolveLoss {
  HighsLp& lp;
  const double coefficient;
  bool restored = false;
  explicit PresolveLoss(HighsLp& model)
      : lp(model), coefficient(model.a_matrix_.value_[kTermPosition]) {
    lp.a_matrix_.value_[kTermPosition] = 1e-3;
  }
  void restore() {
    lp.a_matrix_.value_[kTermPosition] = coefficient;
    restored = true;
  }
  static void log(HighsLogType, const char* message, void* data) {
    if (std::strncmp(message, "Presolve", 8) == 0)
      static_cast<PresolveLoss*>(data)->restore();
  }
};

// Solves the model from `start` (empty: none).  `optimum` is the exact
// optimal value without the offset, infinite for an infeasible model;
// `presolve_objective` is that of the point presolve leaves.  With gap
// tolerances of 0 the answer is exact up to `tolerance`; with the default ones
// the bounds enclose the optimum and meet the gap.
void run(const std::string& name, const Model& m,
         const std::vector<double>& start_point, const double optimum,
         const double presolve_objective, const double tolerance = 1e-5) {
  for (const double offset : {0.0, 1e3, 1e6})
    for (const bool maximize : {false, true})
      for (const bool exact : {false, true}) {
        const std::string tag = name + ", offset " + std::to_string(offset) +
                                (maximize ? ", max" : ", min") +
                                (exact ? ", gap 0: " : ": ");
        const double sign = maximize ? -1.0 : 1.0;
        Highs owner;
        owner.setOptionValue("output_flag", false);
        owner.setOptionValue("threads", 1);
        check(owner.initializeMultiThreading() == HighsStatus::kOk,
              "scheduler");
        HighsLp lp = buildModel(m, offset, maximize);
        BeersOptions options = owner.getOptions();
        options.time_limit = 30;
        if (exact) options.mip_rel_gap = options.mip_abs_gap = 0.0;
        HighsCallback callback(nullptr);
        HighsSolution start;
        if (!start_point.empty()) {
          start.col_value = start_point;
          start.value_valid = true;
          calculateRowValuesQuad(lp, start);
        }
        HighsProfiling profiling;
        profiling.multi_threaded = false;

        // The instrument: presolve alone empties the model at the objective
        // this test says.
        {
          HighsLp presolve_lp = lp;
          BranchAndBound mip(callback, options, presolve_lp, start);
          const PresolveLoss loss(presolve_lp);
          profiling.initialize(mip.timer_, false);
          mip.setProfiling(&profiling);
          mip.timer_.start();
          mip.runMipPresolve(-1);
          check(mip.modelstatus_ == HighsModelStatus::kOptimal &&
                    mip.getPresolvedModel().num_col_ == 0,
                tag + "presolve empties the model");
          check(std::fabs(mip.getPresolvedModel().offset_ - offset -
                          presolve_objective) < 1e-7,
                tag + "objective of presolve's point");
        }

        BranchAndBound mip(callback, options, lp, start);
        profiling.initialize(mip.timer_, false);
        mip.setProfiling(&profiling);
        PresolveLoss loss(lp);
        options.output_flag = true;
        options.log_to_console = false;
        options.log_options.user_log_callback = PresolveLoss::log;
        options.log_options.user_log_callback_data = &loss;
        mip.run();
        check(loss.restored, tag + "presolve reported before the check");
        // As a minimization, without the offset.
        const double primal = sign * mip.primal_bound_ - offset;
        const double dual = sign * mip.dual_bound_ - offset;
        if (optimum == kInf) {
          check(mip.modelstatus_ == HighsModelStatus::kInfeasible,
                tag + "infeasible");
          check(primal == kInf, tag + "no primal bound");
        } else {
          check(mip.modelstatus_ == HighsModelStatus::kOptimal,
                tag + "optimal");
          check(mip.storedSolutionFeasible(), tag + "feasible solution");
          check(std::fabs(sign * mip.solution_objective_ - offset - primal) <
                    1e-7,
                tag + "the primal bound is the solution's objective");
          check(primal > optimum - tolerance, tag + "primal bound");
          check(dual < optimum + tolerance, tag + "dual bound");
          const double gap =
              exact ? 0.0 : options.mip_rel_gap * std::fabs(primal + offset);
          check(primal - dual < gap + tolerance, tag + "gap");
        }
        check(mip.mipdata_->numRestarts == 0 && !mip.submip,
              tag + "the first presolve's path");
        owner.resetGlobalScheduler(true);
      }
}

// The totals of a refused solve go on in the next one.
void runWorkCounts() {
  Highs owner;
  owner.setOptionValue("output_flag", false);
  HighsCallback callback(nullptr);
  const HighsLp lp = buildModel({{0.0, 0.0, 0.0, 1.0}, 0.0, 1.0, 1.0}, 0.0,
                                false);
  BranchAndBound mip(callback, owner.getOptions(), lp, HighsSolution());
  BranchAndBoundData first(mip);
  BranchAndBoundData second(mip);
  first.init();
  second.init();
  first.num_nodes = 2;
  first.num_leaves = 3;
  first.total_lp_iterations = 50;
  first.heuristic_lp_iterations = 7;
  first.sepa_lp_iterations = 11;
  first.sb_lp_iterations = 13;
  first.numImprovingSols = 17;
  first.total_repair_lp = 19;
  first.total_repair_lp_feasible = 23;
  first.total_repair_lp_iterations = 29;
  second.continueWorkCounts(first);
  check(second.num_nodes == 2 && second.num_leaves == 3 &&
            second.total_lp_iterations == 50 &&
            second.heuristic_lp_iterations == 7 &&
            second.sepa_lp_iterations == 11 && second.sb_lp_iterations == 13 &&
            second.numImprovingSols == 17 && second.total_repair_lp == 19 &&
            second.total_repair_lp_feasible == 23 &&
            second.total_repair_lp_iterations == 29,
        "work counts: totals");
  check(second.num_nodes_before_run == 2 && second.num_leaves_before_run == 3 &&
            second.total_lp_iterations_before_run == 50 &&
            second.heuristic_lp_iterations_before_run == 7 &&
            second.sepa_lp_iterations_before_run == 11 &&
            second.sb_lp_iterations_before_run == 13,
        "work counts: start of the run");
}
}  // namespace

int main() {
  // The row is y <= 2e5; b = 1 needs y >= 5e5.
  const Model rejected = {{-1.0, -1e-6, 0.0, 0.0}, -kInf, 1e-4, 5e5};
  // Presolve's point (b = 1, y = 1e6) is infeasible, and so is every point
  // with b = 1: no repair, no incumbent.
  run("rejected", rejected, {}, -0.2, -2.0);
  // The same with an incumbent that is not optimal.
  run("rejected, start", rejected, {0.0, 0.0, 0.0, 0.0}, -0.2, -2.0);
  // The same with b = 1 required: nothing is feasible.
  Model infeasible = rejected;
  infeasible.b_lower = 1.0;
  run("rejected, infeasible", infeasible, {}, kInf, -2.0);
  // b = 1 needs y >= 1e5: the repair LP moves y to 2e5.
  Model repaired = rejected;
  repaired.b_coef = 1e5;
  run("repaired", repaired, {}, -1.2, -2.0);
  // The row is 5e-10 y + w >= 5e-4: presolve's point w = 5e-4 is feasible,
  // but a start with w = 0 is better, so presolve's bound is wrong.
  const Model beaten = {{0.0, 0.0, 0.0, 1e3}, 5e-4, kInf, 1.0, 0.0, 1.0};
  run("beaten by the start", beaten, {0.0, 1e6, -1e6, 0.0}, 0.0, 0.5);
  // A start that is better than presolve's point and not optimal: it refutes
  // presolve's bound, also where the difference is small against the offset.
  run("beaten by a start that is not optimal", beaten,
      {0.0, 9e5, -9e5, 5e-5}, 0.0, 0.5);
  // The same at a cost where the start is better by 8e-6 only.
  const Model beaten_small = {{0.0, 0.0, 0.0, 1.6e-2}, 5e-4, kInf, 1.0, 0.0,
                              1.0};
  run("beaten by the start, small cost", beaten_small, {0.0, 1e6, -1e6, 0.0},
      0.0, 8e-6, 2e-6);
  runWorkCounts();
  return beers_test::failures ? 1 : 0;
}
