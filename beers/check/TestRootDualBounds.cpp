// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The root's dual lower bounds under the cutoff
// (BranchAndBoundData::rootPairDualLowerBounds), on models whose minima
// are known by hand.  The base model:
//
//   min y - 0.001 x  s.t.  lambda + y >= 4,  x, lambda, y in [0, 10],
//   x lambda = 0
//
// The root LP optimum has x = 10, y = 0 and lambda in [4, 10]: it violates
// the pair.  Under the cutoff y - 0.001 x <= 0.99 the minimum of lambda is
// 3 (at x = 10, y = 1): its lower bound becomes 3 less the feasibility
// tolerance, below every root value (the minimum, not the root point).
// Variants add a second pair (x2, nu) with x2 priced like x and the
// cutoff 0.98, so that lambda's minimum stays 3.  Its dual nu is
//   - free with nu - z >= 1, z free: its minimum is unbounded, the column
//     is skipped and the pass goes on;
//   - nu with nu + y >= 4 and cost 0.001 (cutoff 0.983): at the root
//     nu = 4.  With lower bound 3 (its minimum) no raise; with lower bound
//     4 (or within the feasibility margins below) the root point has it at
//     its lower bound, so it is no candidate; with lower bound 4.5 the
//     domain has moved past the root point, which then excludes nothing;
//   - nu with nu + y = 1: at the root nu = 1, under the cutoff its
//     minimum is 0 = its lower bound, attained where lambda is minimal
//     (y = 1), so lambda's LP makes nu's LP unnecessary.
// The pass after the cut loop (after_cuts) adds cut rows to the base model's
// root LP after the first pass:
//   - y >= 0.2 and lambda + 0.5 y >= 4: the root LP's objective rises from
//     -0.01 to 0.19 (y = 0.2, x = 10, lambda >= 3.9: the pair stays
//     violated).  Under the cutoff y <= 1, so lambda's minimum becomes
//     4 - 0.5 = 3.5, above the first pass's 3;
//   - lambda + 0.5 y >= 4 alone: the root LP stays at y = 0 and its
//     objective does not rise, so the pass does not run.
// The proof row itself is checked on two hand LPs (proofRows).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "beers/lp_data/Highs.h"
#include "TestUtil.hpp"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/CutSense.h"
#include "beers/bnb/RootDualBounds.h"
#include "parallel/HighsParallel.h"

namespace {

using beers_test::check;

enum class Second { kNone, kFree, kAtMinimum, kAtLowerInMinimum };

// Columns x, lambda, y, then x2, nu for a second pair (and z for the free
// dual's row).  x_cost prices x, x2_cost x2.
HighsLp pairModel(Second second, double x_cost, double x2_cost) {
  HighsLp lp;
  if (second == Second::kNone) {
    lp.num_col_ = 3;
    lp.num_row_ = 1;
    lp.col_cost_ = {x_cost, 0, 1};
    lp.col_lower_ = {0, 0, 0};
    lp.col_upper_ = {10, 10, 10};
    lp.row_lower_ = {4};
    lp.row_upper_ = {kHighsInf};
    lp.a_matrix_.start_ = {0, 0, 1, 2};
    lp.a_matrix_.index_ = {0, 0};
    lp.a_matrix_.value_ = {1, 1};
  } else {
    lp.num_col_ = 5;
    lp.col_cost_ = {x_cost, 0, 1, x2_cost, 0};
    lp.col_lower_ = {0, 0, 0, 0, 0};
    lp.col_upper_ = {10, 10, 10, 10, 10};
    if (second == Second::kFree) {
      // lambda + y >= 4 (lambda column 4), nu - z >= 1 with nu (column 1,
      // so its LP comes first) and z (column 5) free.
      lp.num_col_ = 6;
      lp.col_cost_.push_back(0);
      lp.col_lower_.push_back(-kHighsInf);
      lp.col_upper_.push_back(kHighsInf);
      lp.col_lower_[1] = -kHighsInf;
      lp.col_upper_[1] = kHighsInf;
      lp.num_row_ = 2;
      lp.row_lower_ = {4, 1};
      lp.row_upper_ = {kHighsInf, kHighsInf};
      lp.a_matrix_.start_ = {0, 0, 1, 2, 2, 3, 4};
      lp.a_matrix_.index_ = {1, 0, 0, 1};
      lp.a_matrix_.value_ = {1, 1, 1, -1};
    } else if (second == Second::kAtMinimum) {
      // nu + y >= 4 with nu (column 1) first, lambda column 4; nu costs
      // 0.001, so the root LP has nu = 4.
      lp.col_cost_[1] = 0.001;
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
  // The cutoff; NaN: 0.99 with one pair, 0.98 with two, 0.983 with nu's
  // cost (lambda's minimum 3 in each).
  double cutoff = std::nan("");
  double x_cost = -0.001;
  double x2_cost = -0.001;
  // The tree's optimality limit; a root LP above it closes the gap.
  double optimality_limit = kHighsInf;
  bool option = true;
  bool submip = false;
  // The work that ends a run of LPs without a raise is three times this.
  double root_lp_work = 1e9;
  // A domain change before the call: column, lower, upper.
  HighsInt fix_col = -1;
  double fix_lower = 0.0, fix_upper = 0.0;
  // The pass after the cut loop: 0 none; 1 the cuts y >= 0.2 and
  // lambda + 0.5 y >= 4; 2 lambda + 0.5 y >= 4 alone.  The root LP's work
  // since the first pass's call is set to `loop_work`; the pass is called
  // `after_cuts_calls` times.
  int cuts = 0;
  double loop_work = 1e9;
  int after_cuts_calls = 1;
};

struct Outcome {
  HighsInt raised = -1;
  // The pass after the cut loop: raised bounds per call, its stats (of
  // the first call) and the root LP's objective before it.
  std::vector<HighsInt> after_cuts_raised;
  BranchAndBoundData::RootDualBoundsStats after_cuts_stats;
  double cut_objective = 0.0;
  BranchAndBoundData::RootDualBoundsStats stats;
  std::vector<double> lower;
  std::vector<double> root;
};

Outcome run(HighsProfiling& profiling, const Setup& setup) {
  const HighsLp lp = pairModel(setup.second, setup.x_cost, setup.x2_cost);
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
  data.upper_limit = !std::isnan(setup.cutoff) ? setup.cutoff
                     : setup.second == Second::kNone       ? 0.99
                     : setup.second == Second::kAtMinimum  ? 0.983
                                                           : 0.98;
  data.optimality_limit = setup.optimality_limit;
  solver.submip = setup.submip;
  if (setup.fix_col >= 0) {
    VariableDomain& dom = data.getDomain();
    dom.changeBound({setup.fix_upper, setup.fix_col, HighsBoundType::kUpper},
                    VariableDomain::Reason::unspecified());
    dom.changeBound({setup.fix_lower, setup.fix_col, HighsBoundType::kLower},
                    VariableDomain::Reason::unspecified());
  }
  r.raised = data.rootPairDualLowerBounds();
  r.stats = data.root_dual_bounds_stats_;
  if (setup.cuts > 0) {
    // Columns x 0, lambda 1, y 2.
    std::vector<std::vector<std::pair<HighsInt, double>>> rows;
    std::vector<double> rhs;
    if (setup.cuts == 1) {
      rows.push_back({{2, 1.0}});
      rhs.push_back(0.2);
    }
    rows.push_back({{1, 1.0}, {2, 0.5}});
    rhs.push_back(4.0);
    for (size_t i = 0; i < rows.size(); ++i) {
      std::vector<HighsInt> idx;
      std::vector<double> val;
      for (const auto& e : rows[i]) {
        idx.push_back(e.first);
        val.push_back(e.second);
      }
      data.getCutPool().addCut(solver, idx.data(), val.data(),
                               (HighsInt)idx.size(), rhs[i],
                               CutSense::kGe);
    }
    HighsCutSet cutset;
    data.getCutPool().separateLpCutsAfterRestart(cutset);
    data.getLp().addCuts(cutset);
    data.getLp().resolveLp();
    r.cut_objective = data.getLp().getObjective();
    data.root_dual_bounds_site_work_ =
        data.getLp().effort() - setup.loop_work;
    for (int c = 0; c < setup.after_cuts_calls; ++c) {
      r.after_cuts_raised.push_back(data.rootPairDualLowerBounds(true));
      if (c == 0) r.after_cuts_stats = data.root_dual_bounds_stats_;
    }
  }
  r.lower = data.getDomain().col_lower_;
  return r;
}

bool near3(double v) { return v <= 3.0 && v >= 3.0 - 1e-5; }
// Raised to about 3 (3.001 or 3.0015 where nu's bound limits y).
bool raised3(double v) { return v >= 3.0 - 1e-5 && v <= 3.002; }

void report(const char* name, const Outcome& o) {
  std::printf("%s: %d raised, %d candidates, %d LPs, %d skipped; lower", name,
              int(o.raised), int(o.stats.candidates), int(o.stats.solves),
              int(o.stats.skipped));
  for (double v : o.lower) std::printf(" %.9g", v);
  std::printf("; root");
  for (double v : o.root) std::printf(" %.9g", v);
  std::printf("\n");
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
    check(o.raised == 1 && o.lower.size() == 6 &&
              o.lower[1] == -kHighsInf && near3(o.lower[4]),
          "the unbounded minimum is skipped, lambda's is raised after it");
  }
  {
    // nu's lower bound is its minimum 3; root work 20: the allowance, 60
    // ticks, is above one LP's set-up charge and below one LP's work (72
    // with the set-up), so the first LP, which raises nothing, ends the
    // pass before lambda's.
    Setup s;
    s.second = Second::kAtMinimum;
    s.fix_col = 1;
    s.fix_lower = 3.0;
    s.fix_upper = 10.0;
    s.root_lp_work = 20.0;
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
    // nu's domain moved to [4, 10] after the root LP, which has nu = 4: the
    // root point has nu at its lower bound.  lambda's minimum is 3.001 then
    // (nu >= 4 leaves y <= 0.999 under the cutoff).
    Setup s;
    s.second = Second::kAtMinimum;
    s.fix_col = 1;
    s.fix_lower = 4.0;
    s.fix_upper = 10.0;
    const Outcome o = run(profiling, s);
    report("root point at the lower bound", o);
    check(o.root.size() == 5 && o.root[1] == 4.0, "the root LP puts nu at 4");
    check(o.stats.candidates == 1 && o.raised == 1 && raised3(o.lower[4]),
          "the root point excludes nu; lambda is raised");
    // 4 - 6e-6: the root point is 6e-6 above the bound, within the
    // feasibility margins of the bound and of an accepted proof (4e-6
    // each), so no raise is left either.
    s.fix_lower = 4.0 - 6e-6;
    const Outcome m = run(profiling, s);
    report("root point within the margins", m);
    check(m.stats.candidates == 1 && m.raised == 1 && raised3(m.lower[4]),
          "a root point within the two margins of the bound excludes nu");
    // [4.5, 10]: the root point lies outside the domain and excludes
    // nothing; nu's minimum is its bound.
    s.fix_lower = 4.5;
    const Outcome out = run(profiling, s);
    report("root point outside the domain", out);
    check(out.stats.candidates == 2 && out.raised == 1 &&
              out.lower[1] == 4.5 && raised3(out.lower[4]),
          "a root point outside the domain is not used to exclude nu");
  }
  {
    // x costs 0.001: the root LP has x = 0, so it satisfies the pair, and
    // a raise of lambda (its minimum is 3.01 under the cutoff) would not
    // cut the root point off.  No violated pair's dual rises before it.
    Setup s;
    s.x_cost = 0.001;
    const Outcome o = run(profiling, s);
    report("pair satisfied at the root", o);
    check(o.root.size() == 3 && o.root[0] == 0.0 && o.root[1] >= 4.0 - 1e-9,
          "the root LP puts x at 0 and lambda at 4 or above");
    check(o.stats.candidates == 1 && o.stats.violated == 0 &&
              o.stats.solves == 0 && o.raised == 0 && o.lower[1] == 0.0,
          "without a raise at a violated pair a satisfied pair's dual gets "
          "no LP");
  }
  {
    // nu (column 1) pairs with x at 0 (x costs 0.001): satisfied; lambda
    // (column 4) pairs with x2 at 10: violated.  lambda's LP comes first
    // although its column is later, and its raise lets nu's LP run.  Both
    // minima are 4 - 0.989 / 0.999 = 3.01001 (y + 0.001 (4 - y) - 0.01 <=
    // 0.983 under the cutoff).
    Setup s;
    s.second = Second::kAtMinimum;
    s.x_cost = 0.001;
    const Outcome o = run(profiling, s);
    report("satisfied after violated", o);
    check(o.root.size() == 5 && o.root[0] == 0.0 && o.root[3] == 10.0,
          "the root LP puts x at 0 and x2 at 10");
    check(o.stats.candidates == 2 && o.stats.violated == 1 &&
              o.stats.solves == 2 && o.raised == 2 &&
              o.stats.raised_violated == 1,
          "the violated pair's dual rises first, then the satisfied one's");
    check(o.lower.size() == 5 && o.lower[1] > 3.01 && o.lower[1] <= 3.0101 &&
              o.lower[4] > 3.01 && o.lower[4] <= 3.0101,
          "both duals get their minimum 3.01001");
  }
  {
    // The root LP's objective -0.01 is above the optimality limit: the
    // root closes the gap.
    Setup s;
    s.optimality_limit = -0.015;
    const Outcome o = run(profiling, s);
    report("gap closed at the root", o);
    check(o.raised == 0 && o.stats.candidates == 0 && o.lower[1] == 0.0,
          "a root LP that closes the gap runs no pass");
  }
  {
    // The cuts raise the root LP's objective and lambda's minimum under
    // the cutoff to 3.5; the second call does nothing.
    Setup s;
    s.cuts = 1;
    s.after_cuts_calls = 2;
    const Outcome o = run(profiling, s);
    report("after the cut loop", o);
    std::printf("root LP objective with the cuts %.9g; after the cut loop "
                "%d candidates, %d LPs, %d raised\n",
                o.cut_objective, (int)o.after_cuts_stats.candidates,
                (int)o.after_cuts_stats.solves,
                (int)o.after_cuts_stats.raised);
    check(o.raised == 1 && o.cut_objective > 0.19 - 1e-9,
          "the cuts raise the root LP's objective to 0.19");
    check(o.after_cuts_raised.size() == 2 && o.after_cuts_raised[0] == 1 &&
              o.after_cuts_stats.solves == 1 &&
              o.after_cuts_stats.raised_violated == 1,
          "after the cut loop one LP raises lambda at its violated pair");
    check(o.lower.size() == 3 && o.lower[1] <= 3.5 &&
              o.lower[1] >= 3.5 - 1e-5,
          "lambda's lower bound is its minimum 3.5 over the cut rows");
    check(o.after_cuts_raised[1] == 0,
          "the pass after the cut loop runs once");
  }
  {
    // The cut leaves the root LP's objective where it was: no pass.
    Setup s;
    s.cuts = 2;
    const Outcome o = run(profiling, s);
    report("cut loop without a rise", o);
    check(o.after_cuts_raised.size() == 1 && o.after_cuts_raised[0] == 0 &&
              near3(o.lower[1]),
          "where the root LP's objective has not risen, the pass after the "
          "cut loop does not run");
  }
  {
    // No root LP work since the first pass's call: no allowance.
    Setup s;
    s.cuts = 1;
    s.loop_work = 0.0;
    const Outcome o = run(profiling, s);
    report("no work in the cut loop", o);
    check(o.after_cuts_raised.size() == 1 && o.after_cuts_raised[0] == 0 &&
              near3(o.lower[1]),
          "without root LP work since the first pass's call the pass after "
          "the cut loop does not run");
  }
  {
    // One tick of root LP work since the first pass's call: the allowance,
    // three ticks, is below one LP's set-up charge, so no LP starts.
    Setup s;
    s.cuts = 1;
    s.loop_work = 1.0;
    const Outcome o = run(profiling, s);
    report("set-up above the allowance", o);
    check(o.after_cuts_raised.size() == 1 && o.after_cuts_raised[0] == 0 &&
              o.after_cuts_stats.solves == 0 && near3(o.lower[1]),
          "an LP whose set-up charge exceeds the allowance is not started");
  }
  {
    // Without the first pass (switch off) neither runs.
    Setup s;
    s.cuts = 1;
    s.option = false;
    const Outcome o = run(profiling, s);
    report("after the cut loop, switch off", o);
    check(o.after_cuts_raised.size() == 1 && o.after_cuts_raised[0] == 0 &&
              o.lower[1] == 0.0,
          "with the switch off the pass after the cut loop does not run");
  }
  proofRows();
  return beers_test::failures ? 1 : 0;
}
