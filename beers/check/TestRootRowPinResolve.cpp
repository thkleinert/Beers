// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The root LP evaluation (BranchAndBoundData::evaluateRootLp) re-solves the
// root LP when the global domain changed only row bounds since the last
// solve, as a batch of row pins does.  The model:
//
//   min x + 2 y  s.t.  2 x + 2 y >= 1,  x - 4 y <= 2,
//                      x integer in [0, 10],  y in [0, 10]
//
// (the second row locks x upwards, so that the LP's fractional x is not
// rounded to an incumbent).
// Its root LP has x = 0.5, objective 0.5.  The solver stores the row as a
// scaled <= row.  The global domain moves that row's side to three times
// its value, the solver's form of 2 x + 2 y >= 3, which tightens no column
// bound: after the evaluation the LP holds the new side and its optimum
// x = 1.5, objective 1.5.  Control: a column change (y >= 0.25) re-solves
// the LP to x = 0.25, objective 0.75.  Both optima are fractional in x, so
// no incumbent ends the evaluation early.
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "TestUtil.hpp"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/TreeWorker.h"
#include "beers/lp_data/Highs.h"

namespace {

using beers_test::check;

HighsLp model() {
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_cost_ = {1, 2};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {10, 10};
  lp.row_lower_ = {1, -kHighsInf};
  lp.row_upper_ = {kHighsInf, 2};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {2, 1, 2, -4};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kContinuous};
  lp.setMatrixDimensions();
  return lp;
}

enum class Change { kRowPin, kColumn };

struct Outcome {
  double root_objective = std::nan("");
  bool pending = false;
  // The row's side the domain holds, and the LP's after the evaluation.
  double side = std::nan("");
  double lp_side = std::nan("");
  double objective = std::nan("");
  bool pending_after = true;
  LpRelaxation::Status status = LpRelaxation::Status::kNotSet;
  size_t fractional = 0;
};

// A column or row bound the LP has not seen yet.
bool pendingForLp(const VariableDomain& dom) {
  return !dom.getChangedCols().empty() || !dom.getChangedRows().empty();
}

Outcome run(HighsProfiling& profiling, const Change change) {
  const HighsLp lp = model();
  BeersOptions options;
  options.output_flag = false;
  options.threads = 1;
  options.presolve = "off";
  options.mip_heuristic_run_zi_round = false;
  HighsCallback callback(nullptr);
  const HighsSolution start;
  BranchAndBound solver(callback, options, lp, start);
  solver.setProfiling(&profiling);
  solver.timer_.start();
  // No start solution and no solution file (BranchAndBound::run sets both).
  solver.improving_solution_file_ = nullptr;
  solver.solution_objective_ = kHighsInf;
  solver.runMipPresolve(-1);
  BranchAndBoundData& data = *solver.mipdata_;
  Outcome r;
  if (solver.numCol() != lp.num_col_ || solver.numRow() != lp.num_row_)
    return r;
  data.getLp().setProfiling(&profiling);
  data.runSetup();
  data.getLp().loadModel();
  data.getLp().resolveLp();
  r.root_objective = data.getLp().getObjective();
  data.workers.emplace_back(solver, &data.getLp(), &data.getDomain(),
                            &data.getCutPool(), &data.getConflictPool(),
                            &data.getPseudoCost());
  VariableDomain& dom = data.getDomain();
  // The row as the solver stores it: -inf <= a x <= u with u < 0.
  if (dom.row_lower_[0] != -kHighsInf || !(dom.row_upper_[0] < 0)) return r;
  r.side = change == Change::kRowPin ? 3.0 * dom.row_upper_[0]
                                     : dom.row_upper_[0];
  if (change == Change::kRowPin)
    dom.changeBound({r.side, 0, HighsBoundType::kUpper, /*isRow=*/true},
                    VariableDomain::Reason::unspecified());
  else
    dom.changeBound({0.25, 1, HighsBoundType::kLower},
                    VariableDomain::Reason::unspecified());
  r.pending = pendingForLp(dom);
  r.status = data.evaluateRootLp(data.workers[0]);
  r.fractional = data.getLp().getFractionalIntegers().size();
  r.lp_side = data.getLp().rowUpper(0);
  r.objective = data.getLp().getObjective();
  r.pending_after = pendingForLp(dom);
  return r;
}

bool near(double a, double b) { return std::fabs(a - b) <= 1e-7; }

void report(const char* name, const Outcome& o) {
  std::printf(
      "%s: root %.9g, pending %d, side %.9g, LP side %.9g, objective %.9g, "
      "pending after %d, status %d, fractional %d\n",
      name, o.root_objective, int(o.pending), o.side, o.lp_side, o.objective,
      int(o.pending_after), int(o.status), int(o.fractional));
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

  {
    const Outcome o = run(profiling, Change::kRowPin);
    report("row pin", o);
    check(near(o.root_objective, 0.5), "the root LP has objective 0.5");
    check(o.pending, "the row pin is pending for the LP");
    check(near(o.lp_side, o.side), "the LP holds the pinned side");
    check(near(o.objective, 1.5), "the LP is re-solved to objective 1.5");
    check(!o.pending_after, "nothing is pending after the evaluation");
    check(o.status == LpRelaxation::Status::kOptimal && o.fractional == 1,
          "the root stays open with x fractional");
  }
  {
    const Outcome o = run(profiling, Change::kColumn);
    report("column change", o);
    check(near(o.root_objective, 0.5), "control: the root LP objective 0.5");
    check(o.pending, "control: the column change is pending for the LP");
    check(near(o.lp_side, o.side), "control: the row keeps its side");
    check(near(o.objective, 0.75),
          "control: the LP is re-solved to objective 0.75");
    check(!o.pending_after, "control: nothing is pending afterwards");
    check(o.status == LpRelaxation::Status::kOptimal && o.fractional == 1,
          "control: the root stays open with x fractional");
  }
  return beers_test::failures ? 1 : 0;
}
