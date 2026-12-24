// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// A trial change that is backtracked leaves the domain's changed lists as it
// found them (VariableDomain::changedListsMark / restoreChangedLists): a
// column or row that the trial changed holds its earlier bound again after
// the undo, the one the LP holds, so it is not pending for the LP.  Checked
// on two of the trials that use it: a lambda probe pass (lambdaProbeNode)
// that pins nothing, and the probing of a binary column on the global domain
// (HighsImplications::computeImplications).  The model:
//
//   min x + y + l1 + l2 + z  s.t.  r0: x + y <= 5    (row pair with l1),
//                                  r1: x - y <= 3    (row pair with l2),
//                                  r2: l1 + l2 >= 1,
//                                  r3: l2 - z >= 0,
//   x, y in [0, 10],  l1, l2 in [0, 2],  z binary
//
// (the duals' boxes are narrow, so that propagation tightens a continuous
// column by a large enough share of its range).
// At the point x = 1, y = 0, l1 = l2 = 0.5, z = 0 both pairs are violated
// (both rows slack, both duals positive).  The probe l1 <= 0 propagates
// l2 >= 1 through r2, and pair propagation then pins r1 active (its lower
// side to 3); l2 <= 0 pins r0 the same way.  Neither trial is infeasible,
// so the pass pins nothing.  Probing z = 1 propagates l2 >= 1 through r3
// and pins r1 the same way.  Control: the trial l1 <= 0 made by hand and
// undone by a plain backtrack leaves r1 on the changed-rows list.
#include <cmath>
#include <cstdio>
#include <vector>

#include "TestUtil.hpp"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/LambdaProbe.h"
#include "beers/lp_data/Highs.h"

namespace {

using beers_test::check;

HighsLp model() {
  HighsLp lp;
  lp.num_col_ = 5;
  lp.num_row_ = 4;
  lp.col_cost_ = {1, 1, 1, 1, 1};
  lp.col_lower_ = {0, 0, 0, 0, 0};
  lp.col_upper_ = {10, 10, 2, 2, 1};
  lp.row_lower_ = {-kHighsInf, -kHighsInf, 1, 0};
  lp.row_upper_ = {5, 3, kHighsInf, kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 2, 4, 5, 7, 8};
  lp.a_matrix_.index_ = {0, 1, 0, 1, 2, 2, 3, 3};
  lp.a_matrix_.value_ = {1, 1, 1, -1, 1, 1, 1, -1};
  lp.integrality_.assign(5, HighsVarType::kContinuous);
  lp.integrality_[4] = HighsVarType::kInteger;
  lp.bilevel_.row_pairs.emplace_back(0, 2, true, 5.0);
  lp.bilevel_.row_pairs.emplace_back(1, 3, true, 3.0);
  lp.setMatrixDimensions();
  return lp;
}

struct Pass {
  size_t pending_rows = 99, pending_cols = 99;
  bool sides_restored = false;
};

struct Outcome {
  bool setup = false;
  // control: a hand-made trial l1 <= 0, propagated and backtracked
  bool control_pinned = false;     // the trial pinned r1
  bool control_pending = false;    // r1 stays on the list after the undo
  bool control_restored = false;   // r1's side is the earlier one again
  // z = 1 by hand: pins r1 as well
  bool z_pins = false;
  HighsInt probe_pins = -1;
  Pass probe;
  bool probing_infeasible = true;
  Pass probing;
};

Outcome run(HighsProfiling& profiling) {
  const HighsLp lp = model();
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
  if (solver.numCol() != lp.num_col_ || solver.numRow() != lp.num_row_ ||
      solver.model_->bilevel_.row_pairs.size() != 2)
    return r;
  data.getLp().setProfiling(&profiling);
  data.runSetup();
  VariableDomain& global = data.getDomain();
  if (!global.isBinary(4)) return r;
  r.setup = true;

  // The rows as the domain holds them before any trial.
  const std::vector<double> row_lower = global.row_lower_;
  const std::vector<double> row_upper = global.row_upper_;
  auto sidesRestored = [&](const VariableDomain& dom) {
    return dom.row_lower_ == row_lower && dom.row_upper_ == row_upper;
  };
  auto pass = [&](const VariableDomain& dom) {
    Pass p;
    p.pending_rows = dom.getChangedRows().size();
    p.pending_cols = dom.getChangedCols().size();
    p.sides_restored = sidesRestored(dom);
    return p;
  };
  auto pinsR1 = [&](const DomainChange& chg) {
    VariableDomain dom = global;
    dom.changeBound(chg, VariableDomain::Reason::branching());
    dom.propagate();
    return !dom.infeasible() && dom.row_lower_[1] > row_lower[1];
  };

  {
    VariableDomain dom = global;
    dom.clearChangedCols();
    dom.clearChangedRows();
    dom.changeBound({0.0, 2, HighsBoundType::kUpper},
                    VariableDomain::Reason::branching());
    dom.propagate();
    r.control_pinned = !dom.infeasible() && dom.row_lower_[1] > row_lower[1];
    dom.backtrack();
    for (HighsInt row : dom.getChangedRows())
      if (row == 1) r.control_pending = true;
    r.control_restored = sidesRestored(dom);
  }
  r.z_pins = pinsR1({1.0, 4, HighsBoundType::kLower});

  {
    VariableDomain dom = global;
    dom.clearChangedCols();
    dom.clearChangedRows();
    const std::vector<double> point = {1.0, 0.0, 0.5, 0.5, 0.0};
    beers::bnb::LambdaProbeWorker worker;
    r.probe_pins = beers::bnb::lambdaProbeNode(
        *data.lambda_probe_, data.pairModelView(), worker, dom, point, 0);
    r.probe = pass(dom);
  }

  global.clearChangedCols();
  global.clearChangedRows();
  bool infeasible = true;
  data.implications.getImplications(4, true, infeasible);
  r.probing_infeasible = infeasible || global.infeasible();
  r.probing = pass(global);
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

  const Outcome o = run(profiling);
  std::printf(
      "setup %d, control: pinned %d pending %d restored %d, z = 1 pins %d; "
      "probe: pins %d, pending rows %d, pending columns %d, sides restored "
      "%d; probing: infeasible %d, pending rows %d, pending columns %d, sides "
      "restored %d\n",
      int(o.setup), int(o.control_pinned), int(o.control_pending),
      int(o.control_restored), int(o.z_pins), int(o.probe_pins),
      int(o.probe.pending_rows), int(o.probe.pending_cols),
      int(o.probe.sides_restored), int(o.probing_infeasible),
      int(o.probing.pending_rows), int(o.probing.pending_cols),
      int(o.probing.sides_restored));
  check(o.setup, "the model keeps its rows, columns, row pairs and binary z");
  check(o.control_pinned, "control: the trial l1 <= 0 pins r1 active");
  check(o.control_pending,
        "control: a plain backtrack leaves r1 on the changed-rows list");
  check(o.control_restored, "control: the backtrack restores r1's side");
  check(o.z_pins, "control: z = 1 pins r1 active");
  check(o.probe_pins == 0, "the probe pass pins nothing");
  check(o.probe.sides_restored,
        "the probe pass leaves every row side as it was");
  check(o.probe.pending_rows == 0,
        "no row is pending for the LP after the probe pass");
  check(o.probe.pending_cols == 0,
        "no column is pending for the LP after the probe pass");
  check(!o.probing_infeasible, "probing z = 1 is feasible");
  check(o.probing.sides_restored,
        "probing z leaves every row side as it was");
  check(o.probing.pending_rows == 0,
        "no row is pending for the LP after probing z");
  check(o.probing.pending_cols == 0,
        "no column is pending for the LP after probing z");
  return beers_test::failures ? 1 : 0;
}
