// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The root's dual lower bounds under the cutoff
// (BranchAndBoundData::rootPairDualLowerBounds), on models whose minima
// are known by hand.  The base model:
//
//   min y  s.t.  lambda + y >= 4,  x, lambda, y in [0, 10],  x lambda = 0
//
// The root LP optimum has y = 0 and lambda in [4, 10].  Under the cutoff
// y <= 1 the minimum of lambda is 3: its lower bound becomes 3 less the
// feasibility tolerance, below every root value (the minimum, not the root
// point).  Variants add a second pair whose dual is
//   - free and in no row: its minimum is unbounded, the column is skipped
//     and the pass goes on;
//   - nu with nu + y >= 4 and lower bound 3 (its minimum): no raise;
//   - nu in [0, 10] and in no row: the root point has it at its lower
//     bound, so it is no candidate, unless the domain has moved past the
//     root point;
//   - nu with nu + y = 1: at the root nu = 1, under the cutoff its
//     minimum is 0 = its lower bound, attained where lambda is minimal
//     (y = 1), so lambda's LP makes nu's LP unnecessary.
// The proof row itself is checked on two hand LPs (proofRows).
#include <algorithm>
#include <cstdio>
#include <string>
#include <vector>

#include "beers/lp_data/Highs.h"
#include "TestUtil.hpp"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/RootDualBounds.h"
#include "parallel/HighsParallel.h"

namespace {

using beers_test::check;

enum class Second { kNone, kFree, kIdle, kAtMinimum, kAtLowerInMinimum };

// Columns x, lambda, y, then x2, nu for a second pair.
HighsLp pairModel(Second second) {
  HighsLp lp;
  if (second == Second::kNone) {
    lp.num_col_ = 3;
    lp.num_row_ = 1;
    lp.col_cost_ = {0, 0, 1};
    lp.col_lower_ = {0, 0, 0};
    lp.col_upper_ = {10, 10, 10};
    lp.row_lower_ = {4};
    lp.row_upper_ = {kHighsInf};
    lp.a_matrix_.start_ = {0, 0, 1, 2};
    lp.a_matrix_.index_ = {0, 0};
    lp.a_matrix_.value_ = {1, 1};
  } else {
    lp.num_col_ = 5;
    lp.col_cost_ = {0, 0, 1, 0, 0};
    lp.col_lower_ = {0, 0, 0, 0, 0};
    lp.col_upper_ = {10, 10, 10, 10, 10};
    if (second == Second::kFree || second == Second::kIdle) {
      // nu (column 1, so its LP comes first) in no row, free or in
      // [0, 10]; lambda is column 4.
      lp.num_row_ = 1;
      if (second == Second::kFree) {
        lp.col_lower_[1] = -kHighsInf;
        lp.col_upper_[1] = kHighsInf;
      }
      lp.row_lower_ = {4};
      lp.row_upper_ = {kHighsInf};
      lp.a_matrix_.start_ = {0, 0, 0, 1, 1, 2};
      lp.a_matrix_.index_ = {0, 0};
      lp.a_matrix_.value_ = {1, 1};
    } else if (second == Second::kAtMinimum) {
      // nu + y >= 4 with nu (column 1) first, lambda column 4.
      lp.num_row_ = 2;
      lp.row_lower_ = {4, 4};
      lp.row_upper_ = {kHighsInf, kHighsInf};
      lp.a_matrix_.start_ = {0, 0, 1, 3, 3, 4};
      lp.a_matrix_.index_ = {1, 0, 1, 0};
      lp.a_matrix_.value_ = {1, 1, 1, 1};
    } else {
      // lambda + y >= 4 (lambda column 1), nu + y = 1 (nu column 4).
      lp.num_row_ = 2;
      lp.row_lower_ = {4, 1};
      lp.row_upper_ = {kHighsInf, 1};
      lp.a_matrix_.start_ = {0, 0, 1, 3, 3, 4};
      lp.a_matrix_.index_ = {0, 0, 1, 1};
      lp.a_matrix_.value_ = {1, 1, 1, 1};
    }
    lp.bilevel_.pairs.emplace_back(3, 4);
  }
  lp.integrality_.assign(lp.num_col_, HighsVarType::kContinuous);
  lp.setMatrixDimensions();
  lp.bilevel_.pairs.emplace_back(0, 1);
  return lp;
}

struct Setup {
  Second second = Second::kNone;
  double cutoff = 1.0;
  bool option = true;
  bool submip = false;
  // The work that ends a run of LPs without a raise is three times this.
  double root_lp_work = 1e9;
  // A domain change before the call: column, lower, upper.
  HighsInt fix_col = -1;
  double fix_lower = 0.0, fix_upper = 0.0;
};

struct Outcome {
  HighsInt raised = -1;
  BranchAndBoundData::RootDualBoundsStats stats;
  std::vector<double> lower;
  std::vector<double> root;
};

Outcome run(HighsProfiling& profiling, const Setup& setup) {
  const HighsLp lp = pairModel(setup.second);
  BeersOptions options;
  options.output_flag = false;
  options.threads = 1;
  options.presolve = "off";
  options.bilevel_presolve_compl_probing = false;
  options.bilevel_root_dual_bounds = setup.option;
  options.presolve_rule_off = HighsInt{1} << kPresolveRuleProbing;
  HighsCallback callback(nullptr);
  const HighsSolution start;
  BranchAndBound solver(callback, options, lp, start);
  solver.setProfiling(&profiling);
  solver.timer_.start();
  solver.runMipPresolve(-1);
  BranchAndBoundData& data = *solver.mipdata_;
  Outcome r;
  if (solver.numCol() != lp.num_col_) return r;
  data.getLp().setProfiling(&profiling);
  data.setupDomainPropagation();
  data.getLp().loadModel();
  data.getLp().resolveLp();
  r.root = data.getLp().getSolution().col_value;
  data.root_lp_.firstlp_ticks_ = setup.root_lp_work;
  data.upper_limit = setup.cutoff;
  solver.submip = setup.submip;
  if (setup.fix_col >= 0) {
    VariableDomain& dom = data.getDomain();
    dom.changeBound({setup.fix_lower, setup.fix_col, HighsBoundType::kLower},
                    VariableDomain::Reason::unspecified());
    dom.changeBound({setup.fix_upper, setup.fix_col, HighsBoundType::kUpper},
                    VariableDomain::Reason::unspecified());
  }
  r.raised = data.rootPairDualLowerBounds();
  r.stats = data.root_dual_bounds_stats_;
  r.lower = data.getDomain().col_lower_;
  return r;
}

bool near3(double v) { return v <= 3.0 && v >= 3.0 - 1e-5; }

void report(const char* name, const Outcome& o) {
  std::printf("%s: %d raised, %d candidates, %d LPs, %d skipped\n", name,
              int(o.raised), int(o.stats.candidates), int(o.stats.solves),
              int(o.stats.skipped));
}

}  // namespace

// The proof row on hand LPs (column-wise):
//   A:  x0 + x1 >= 4,           x0, x1 in [0, 10]
//   B:  x0 - z >= 3,  z >= 0,   x0 in [0, 10], z free
void proofRows() {
  const double tiny = 1e-7;
  std::vector<double> y, d;
  HighsLp a;
  a.num_col_ = 2;
  a.num_row_ = 1;
  a.col_cost_ = {0, 0};
  a.col_lower_ = {0, 0};
  a.col_upper_ = {10, 10};
  a.row_lower_ = {4};
  a.row_upper_ = {kHighsInf};
  a.a_matrix_.start_ = {0, 1, 2};
  a.a_matrix_.index_ = {0, 0};
  a.a_matrix_.value_ = {1, 1};
  a.setMatrixDimensions();
  // y = -1 points at the row's infinite upper side: dropped, so the bound
  // is x0's own lower bound 0.
  const double dropped = beers::bnb::proofLowerBound(a, 0, {-1.0}, tiny, y, d);
  std::printf("proof A, y = -1: %.9g\n", dropped);
  check(dropped == 0.0, "a multiplier on an infinite row side is dropped");
  // y = 1: 4 - x1 >= 4 - 10.
  const double valid = beers::bnb::proofLowerBound(a, 0, {1.0}, tiny, y, d);
  check(valid == -6.0, "y = 1 proves x0 >= 4 - 10");

  HighsLp b;
  b.num_col_ = 2;
  b.num_row_ = 2;
  b.col_cost_ = {0, 0};
  b.col_lower_ = {0, -kHighsInf};
  b.col_upper_ = {10, kHighsInf};
  b.row_lower_ = {3, 0};
  b.row_upper_ = {kHighsInf, kHighsInf};
  b.a_matrix_.start_ = {0, 1, 3};
  b.a_matrix_.index_ = {0, 0, 1};
  b.a_matrix_.value_ = {1, -1, 1};
  b.setMatrixDimensions();
  // y = (1, 1): d = 0, x0 >= 3.  y = (1, 1 + delta): d_z = -delta on z's
  // infinite upper bound; y = (1, 1 - delta): d_z = +delta on its infinite
  // lower bound.
  const double exact = beers::bnb::proofLowerBound(b, 0, {1.0, 1.0}, tiny, y, d);
  const double small =
      beers::bnb::proofLowerBound(b, 0, {1.0, 1.0 + 1e-12}, tiny, y, d);
  const double large =
      beers::bnb::proofLowerBound(b, 0, {1.0, 1.5}, tiny, y, d);
  std::printf("proof B: %.9g, tiny d %.9g, large d %.9g\n", exact, small,
              large);
  check(exact == 3.0, "the optimal duals prove x0 >= 3");
  check(small == 3.0,
        "a reduced cost within the tolerance on an infinite bound counts as 0");
  check(large == -kHighsInf,
        "a larger reduced cost on an infinite bound leaves no bound");
  // y = (1, 1 - delta): d_z = +delta on z's infinite lower bound.
  const double small_lower =
      beers::bnb::proofLowerBound(b, 0, {1.0, 1.0 - 1e-12}, tiny, y, d);
  const double large_lower =
      beers::bnb::proofLowerBound(b, 0, {1.0, 0.5}, tiny, y, d);
  std::printf("proof B, lower side: tiny d %.9g, large d %.9g\n",
              small_lower, large_lower);
  check(small_lower == 3.0,
        "a positive reduced cost within the tolerance on an infinite lower "
        "bound counts as 0");
  check(large_lower == -kHighsInf,
        "a larger positive reduced cost on an infinite lower bound leaves no "
        "bound");
}

int main() {
  std::setvbuf(stdout, nullptr, _IONBF, 0);
  Highs owner;
  owner.setOptionValue("output_flag", false);
  owner.setOptionValue("threads", 1);
  if (owner.initializeMultiThreading() != HighsStatus::kOk) return 1;
  HighsProfiling profiling;
  owner.initializeSingleThreadedProfiling(&profiling);

  {
    const Outcome o = run(profiling, Setup{});
    report("cutoff 1", o);
    check(o.root.size() == 3 && o.root[1] >= 4.0 - 1e-9,
          "the root LP puts lambda at 4 or above");
    check(o.raised == 1 && o.stats.solves == 1, "one LP raises one bound");
    check(o.lower.size() == 3 && near3(o.lower[1]),
          "lambda's lower bound is its minimum 3 under the cutoff");
  }
  {
    Setup s;
    s.cutoff = kHighsInf;
    const Outcome o = run(profiling, s);
    report("no cutoff", o);
    check(o.raised == 0 && o.lower[1] == 0.0,
          "without an incumbent no bound changes");
  }
  {
    Setup s;
    s.option = false;
    const Outcome o = run(profiling, s);
    report("bilevel_root_dual_bounds off", o);
    check(o.raised == 0 && o.stats.candidates == 0 && o.lower[1] == 0.0,
          "with the switch off (the literature preset) the pass does not run");
  }
  {
    Setup s;
    s.submip = true;
    const Outcome o = run(profiling, s);
    report("sub-MIP", o);
    check(o.raised == 0 && o.stats.candidates == 0 && o.lower[1] == 0.0,
          "a sub-MIP does not run the pass");
  }
  {
    // lambda <= 2: with y <= 1 the row lambda + y >= 4 cannot hold.
    Setup s;
    s.fix_col = 1;
    s.fix_lower = 0.0;
    s.fix_upper = 2.0;
    const Outcome o = run(profiling, s);
    report("infeasible under the cutoff", o);
    check(o.raised == 0 && o.stats.solves == 1 && o.lower[1] == 0.0,
          "an infeasible LP under the cutoff ends the pass, no bound changes");
  }
  {
    Setup s;
    s.second = Second::kFree;
    const Outcome o = run(profiling, s);
    report("free dual", o);
    check(o.stats.candidates == 2 && o.stats.solves == 2,
          "both duals get an LP");
    check(o.raised == 1 && o.lower.size() == 5 &&
              o.lower[1] == -kHighsInf && near3(o.lower[4]),
          "the unbounded minimum is skipped, lambda's is raised after it");
  }
  {
    // nu's lower bound is its minimum 3; root work 0: the first LP without
    // a raise ends the pass before lambda's.
    Setup s;
    s.second = Second::kAtMinimum;
    s.fix_col = 1;
    s.fix_lower = 3.0;
    s.fix_upper = 10.0;
    s.root_lp_work = 1e-12;
    const Outcome stalled = run(profiling, s);
    report("stall, no raise first", stalled);
    check(stalled.stats.candidates == 2 && stalled.stats.solves == 1 &&
              stalled.raised == 0 && stalled.lower[4] == 0.0,
          "an LP without a raise that takes the budget ends the pass");
    s.root_lp_work = 1e9;
    const Outcome full = run(profiling, s);
    report("budget, no raise first", full);
    check(full.stats.solves == 2 && full.raised == 1 && near3(full.lower[4]),
          "with the budget left lambda's LP runs and raises");
    s.root_lp_work = 0.0;
    const Outcome none = run(profiling, s);
    report("no budget", none);
    check(none.stats.solves == 0 && none.raised == 0,
          "a zero budget runs no LP");
  }
  {
    // Two raising LPs on a budget the first exceeds: a raise restarts the
    // count, so the second runs.
    Setup s;
    s.second = Second::kAtMinimum;
    const Outcome full = run(profiling, s);
    report("two raises", full);
    check(full.stats.solves == 2 && full.raised == 2 &&
              full.stats.lp_work.size() == 2,
          "both minima raise their bounds");
    if (full.stats.lp_work.size() == 2) {
      const double w1 = full.stats.lp_work[0], w2 = full.stats.lp_work[1];
      const double budget = 1.01 * std::max(w1, w2);
      std::printf("LP work %.1f and %.1f, budget %.1f\n", w1, w2, budget);
      check(budget < w1 + w2, "the budget is below the two LPs' work");
      s.root_lp_work = budget / 3.0;
      const Outcome o = run(profiling, s);
      report("stall after a raise", o);
      check(o.stats.solves == 2 && o.raised == 2 && near3(o.lower[1]) &&
                near3(o.lower[4]),
            "a raise restarts the count of the work without one");
    }
  }
  {
    Setup s;
    s.second = Second::kAtLowerInMinimum;
    const Outcome o = run(profiling, s);
    report("known point", o);
    check(o.root.size() == 5 && o.root[4] >= 1.0 - 1e-9,
          "the root LP puts nu at 1");
    check(o.stats.candidates == 2 && o.stats.solves == 1 &&
              o.stats.skipped == 1 && o.raised == 1 && near3(o.lower[1]),
          "lambda's minimum has nu at its lower bound: no LP for nu");
  }
  {
    // nu in [0, 10] and in no row: the root point has it at 0, its lower
    // bound, so it is no candidate.
    Setup s;
    s.second = Second::kIdle;
    const Outcome o = run(profiling, s);
    report("root point at the lower bound", o);
    check(o.root.size() == 5 && o.root[1] == 0.0, "the root LP puts nu at 0");
    check(o.stats.candidates == 1 && o.raised == 1 && near3(o.lower[4]),
          "the root point excludes nu; lambda is raised");
  }
  {
    // y >= 0.5 after the root LP (y = 0 there): the root point lies outside
    // the domain and excludes nothing.
    Setup s;
    s.second = Second::kIdle;
    s.fix_col = 2;
    s.fix_lower = 0.5;
    s.fix_upper = 10.0;
    const Outcome o = run(profiling, s);
    report("root point outside the domain", o);
    check(o.stats.candidates == 2 && o.raised == 1 && o.lower[1] == 0.0 &&
              near3(o.lower[4]),
          "a root point outside the domain is not used to exclude nu");
  }
  proofRows();
  return beers_test::failures ? 1 : 0;
}
