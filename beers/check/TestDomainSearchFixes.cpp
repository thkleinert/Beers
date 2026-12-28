// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Domain, presolve and cut fixes (HiGHS #3357, #3575, #3772, #3838, #3985).
//
//   branching-marks-with-symmetry   setDomainChangeStack keeps a branching
//                                   change that a local change already
//                                   implies while symmetry is active, so the
//                                   column still counts as branched, and
//                                   drops it otherwise (#3357).
//   redundancy-at-large-sides       a row side of 1e10 whose maximal
//                                   activity passes it by one ulp (1.9e-6,
//                                   more than feastol) is not redundant, and
//                                   its propagation fixes the binary that
//                                   would violate it (#3575).
//   rand-numer-mps                  HiGHS issue 3561's two models, every row
//                                   side relaxed by 1e-6 relative: the
//                                   stored optima (#3575).
//   pinned-row-infeasibility        the activity updates test the node-local
//                                   row bounds: a row side pinned by
//                                   row-active branching that the maximal
//                                   activity can no longer reach makes the
//                                   node infeasible at the bound update.
//   narrow-bounds                   propagation keeps a bound of a continuous
//                                   column that is within 1e-9 of the
//                                   opposite one.
//   no-fixing-by-rounding           HiGHS issue 3768's model: presolve fixes
//                                   only columns whose bounds meet, and the
//                                   stored optimum is reached (#3772).
//   implication-chain-domain        fixing the head of a 50000-long chain of
//                                   two-literal cliques fixes the whole
//                                   chain on a thread with a 1 MiB stack
//                                   (#3838).
//   implication-chain-mip           HiGHS issue 3709's chain model, 20000
//                                   links, solved on a 1 MiB stack: its
//                                   stored optimum (#3838).
//   transformed-lp-stale-bounds     the transformed LP reads an integral
//                                   column's bounds after the clean-up of
//                                   its variable bounds tightened them, so a
//                                   free integer column is complemented with
//                                   its new finite lower bound (#3985).
#include <pthread.h>

#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

#include "TestUtil.hpp"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/LpRelaxation.h"
#include "beers/bnb/VariableDomain.h"
#include "beers/lp_data/Highs.h"
#include "mip/HighsTransformedLp.h"

namespace {

using beers_test::check;

// A model of n columns in [0, ub] (integral when integral), no rows unless
// given, cost zero.
HighsLp boxModel(HighsInt n, double ub, bool integral) {
  HighsLp lp;
  lp.num_col_ = n;
  lp.num_row_ = 0;
  lp.col_cost_.assign(n, 0.0);
  lp.col_lower_.assign(n, 0.0);
  lp.col_upper_.assign(n, ub);
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = n;
  lp.a_matrix_.num_row_ = 0;
  lp.a_matrix_.start_.assign(n + 1, 0);
  if (integral) lp.integrality_.assign(n, HighsVarType::kInteger);
  return lp;
}

// A branch-and-bound object over lp with its domain set up, as the setup
// of a solve leaves it before the root LP.
struct DomainFixture {
  HighsCallback callback{nullptr};
  BeersOptions options;
  HighsLp lp;  // the solver keeps a pointer to its model
  HighsSolution solution;
  HighsProfiling profiling;
  BranchAndBound mip;
  explicit DomainFixture(const HighsLp& model)
      : options(quietOptions()),
        lp(model),
        mip(callback, options, lp, solution) {
    profiling.multi_threaded = false;
    profiling.initialize(mip.timer_, false);
    mip.setProfiling(&profiling);
    mip.mipdata_.reset(new BranchAndBoundData(mip));
    mip.mipdata_->feastol = options.mip_feasibility_tolerance;
    mip.mipdata_->epsilon = options.small_matrix_value;
    mip.mipdata_->setupDomainPropagation();
  }
  static BeersOptions quietOptions() {
    BeersOptions o;
    o.output_flag = false;
    return o;
  }
  VariableDomain& domain() { return mip.mipdata_->getDomain(); }
};

// HiGHS #3357.  Column 0 integer in [0, 10].  The node's stack raises its
// lower bound to 2 twice: by propagation at position 0, then by the
// branching at position 1.  When the stack is set, the branching change is
// already in force through position 0.
void branchingMarksWithSymmetry() {
  for (const bool symmetry : {true, false}) {
    DomainFixture f(boxModel(1, 10.0, true));
    f.mip.mipdata_->detectSymmetries = symmetry;
    VariableDomain& dom = f.domain();
    const std::vector<DomainChange> stack = {
        DomainChange(2.0, 0, HighsBoundType::kLower),
        DomainChange(2.0, 0, HighsBoundType::kLower)};
    dom.setDomainChangeStack(stack, std::vector<HighsInt>{1});
    const size_t marks = dom.getBranchingPositions().size();
    std::printf("branching-marks-with-symmetry: symmetry %d, %zu marks\n",
                int(symmetry), marks);
    check(!dom.infeasible() && dom.col_lower_[0] == 2.0,
          "branching-marks-with-symmetry: the node's bound");
    check(marks == (symmetry ? 1u : 0u),
          std::string("branching-marks-with-symmetry: ") +
              (symmetry ? "the branching keeps its mark under symmetry"
                        : "the implied branching is dropped without symmetry"));
  }
}

// HiGHS #3575.  Columns x in [1e10, 1e10] and y binary, the row
// x + 2^-19 y <= 1e10.  y = 1 violates the row by 2^-19 (1.9e-6), more
// than feastol (1e-6), so the upper side is not redundant and its
// propagation fixes y to 0.  Comparing the activity with side + feastol in
// double rounds 1e10 + 1e-6 to 1e10 + 2^-19 and calls the side redundant.
void redundancyAtLargeSides() {
  HighsLp lp = boxModel(2, 1.0, true);
  lp.col_lower_[0] = lp.col_upper_[0] = 1e10;
  lp.integrality_[0] = HighsVarType::kContinuous;
  lp.num_row_ = 1;
  lp.row_lower_ = {-kHighsInf};
  lp.row_upper_ = {1e10};
  lp.a_matrix_.num_row_ = 1;
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1.0, std::ldexp(1.0, -19)};
  DomainFixture f(lp);
  VariableDomain& dom = f.domain();
  check(f.mip.mipdata_->feastol == 1e-6,
        "redundancy-at-large-sides: feastol 1e-6");
  check(!dom.isRedundantRow(0),
        "redundancy-at-large-sides: the row is not redundant");
  dom.propagate();
  std::printf("redundancy-at-large-sides: y in [%g, %g]\n", dom.col_lower_[1],
              dom.col_upper_[1]);
  check(!dom.infeasible() && dom.col_upper_[1] == 0.0,
        "redundancy-at-large-sides: propagation fixes y to 0");
}

// The activity updates test the node-local row bounds.  Columns x, y in
// [0, 10] and the row x + y <= 10, whose lower side a row-active branching
// pins to 10 (the row becomes x + y = 10).  Lowering the upper bounds of x
// to 2 and of y to 3 leaves a maximal activity of 5 below the pinned side:
// the update of y's bound finds the node infeasible.
void pinnedRowInfeasibility() {
  HighsLp lp = boxModel(2, 10.0, false);
  lp.num_row_ = 1;
  lp.row_lower_ = {-kHighsInf};
  lp.row_upper_ = {10};
  lp.a_matrix_.num_row_ = 1;
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1.0, 1.0};
  DomainFixture f(lp);
  VariableDomain& dom = f.domain();
  dom.changeBound(DomainChange(10.0, 0, HighsBoundType::kLower, true),
                  VariableDomain::Reason::branching());
  dom.propagate();
  check(!dom.infeasible() && dom.row_lower_[0] == 10.0,
        "pinned-row-infeasibility: the pin holds and is feasible");
  dom.changeBound(HighsBoundType::kUpper, 0, 2.0,
                  VariableDomain::Reason::unspecified());
  dom.changeBound(HighsBoundType::kUpper, 1, 3.0,
                  VariableDomain::Reason::unspecified());
  const bool atUpdate = dom.infeasible();
  if (!dom.infeasible()) dom.propagate();
  std::printf("pinned-row-infeasibility: infeasible at the update %d, after "
              "propagation %d\n",
              int(atUpdate), int(dom.infeasible()));
  check(atUpdate, "pinned-row-infeasibility: the update finds the node "
                  "infeasible");
}

// Continuous columns 0 in [0, 10] and 1 in [-10, 0] with the rows
// 1e10 x0 <= 2.2 and 1e10 x1 >= -2.2.  The bounds 2.2e-10 and -2.2e-10 are
// within 1e-9 of the opposite ones, and a row with a coefficient of 1e10 tells
// them apart: they are not moved inward to 0.
void narrowBounds() {
  HighsLp lp = boxModel(2, 10.0, false);
  lp.col_lower_[1] = -10.0;
  lp.col_upper_[1] = 0.0;
  lp.num_row_ = 2;
  lp.row_lower_ = {-kHighsInf, -2.2};
  lp.row_upper_ = {2.2, kHighsInf};
  lp.a_matrix_.num_row_ = 2;
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 1};
  lp.a_matrix_.value_ = {1e10, 1e10};
  DomainFixture f(lp);
  VariableDomain& dom = f.domain();
  dom.propagate();
  std::printf("narrow-bounds: x0 <= %g, x1 >= %g\n", dom.col_upper_[0],
              dom.col_lower_[1]);
  check(!dom.infeasible(), "narrow-bounds: feasible");
  check(std::fabs(dom.col_upper_[0] - 2.2e-10) < 1e-20,
        "narrow-bounds: the upper bound stays above the lower one");
  check(std::fabs(dom.col_lower_[1] + 2.2e-10) < 1e-20,
        "narrow-bounds: the lower bound stays below the upper one");
}

bool objectiveOk(double obj, double optimum) {
  return std::fabs(obj - optimum) <= 1e-6 * std::max(1.0, std::fabs(optimum));
}

// Solves a plain MIP and checks the stored optimum, under both simplex
// solvers when both is set.
void solveMip(const std::string& name, const std::function<void(Highs&)>& load,
              double optimum, bool both) {
  for (const char* simplex : {"beers-lp", "highs"}) {
    if (!both && std::string(simplex) == "highs") break;
    Highs highs;
    highs.setOptionValue("output_flag", false);
    highs.setOptionValue("threads", 1);
    highs.setOptionValue("bilevel_simplex_solver", std::string(simplex));
    load(highs);
    highs.run();
    const HighsModelStatus status = highs.getModelStatus();
    const double obj = highs.getInfo().objective_function_value;
    std::printf("%s %s: %s, objective %.9g\n", name.c_str(), simplex,
                highs.modelStatusToString(status).c_str(), obj);
    check(status == HighsModelStatus::kOptimal && objectiveOk(obj, optimum),
          name + " with " + simplex + ": the stored optimum");
    highs.resetGlobalScheduler(true);
  }
}

void readFile(Highs& highs, const char* file) {
  if (highs.readModel(file) != HighsStatus::kOk)
    check(false, std::string("read ") + file);
}

// HiGHS issue 3561: every finite row side relaxed by 1e-6 * max(1, |side|);
// the optima are the issue's (presolve off and HiGHS 1.15.1 agree).
void randNumerMps() {
  solveMip("rand-numer-mps 006",
           [](Highs& h) { readFile(h, BEERS_RAND_NUMER_006_MPS); }, 144.680849,
           true);
  solveMip("rand-numer-mps 060",
           [](Highs& h) { readFile(h, BEERS_RAND_NUMER_060_MPS); }, 171.336426,
           true);
}

// HiGHS #3772 (the model of HiGHS issue 3768): 364 columns, one of them
// integer and fixed by its bounds, 7 rows.  Fixing columns whose bounds are
// apart by up to the tolerance moved the rows until presolve declared the
// model infeasible; the optimum is SCIP's exact 158999841 / 1250000.
void noFixingByRounding() {
  solveMip("no-fixing-by-rounding",
           [](Highs& h) { readFile(h, BEERS_ISSUE3768_MPS); },
           158999841.0 / 1250000.0, true);
}

// Runs f on a thread whose stack holds stackBytes.
void runOnStack(size_t stackBytes, std::function<void()> f) {
  pthread_attr_t attr;
  pthread_attr_init(&attr);
  pthread_attr_setstacksize(&attr, stackBytes);
  pthread_t thread;
  const int rc = pthread_create(
      &thread, &attr,
      [](void* p) -> void* {
        (*static_cast<std::function<void()>*>(p))();
        return nullptr;
      },
      &f);
  check(rc == 0, "start the thread with the small stack");
  if (rc == 0) pthread_join(thread, nullptr);
  pthread_attr_destroy(&attr);
}

constexpr size_t kSmallStack = size_t{1} << 20;

// HiGHS #3838.  Binaries z_0 .. z_n with the cliques {z_k = 1, z_(k-1) = 0}
// (z_k <= z_(k-1)); fixing z_0 to 0 fixes every z_k to 0, one implication
// after the other.
void implicationChainDomain() {
  const HighsInt n = 50000;
  runOnStack(kSmallStack, [&]() {
    DomainFixture f(boxModel(n + 1, 1.0, true));
    VariableDomain& dom = f.domain();
    HighsCliqueTable& cliques = f.mip.mipdata_->cliquetable;
    for (HighsInt k = 1; k <= n; ++k) {
      HighsCliqueTable::CliqueVar vars[2] = {
          HighsCliqueTable::CliqueVar(k, 1),
          HighsCliqueTable::CliqueVar(k - 1, 0)};
      cliques.addClique(f.mip, vars, 2);
    }
    dom.changeBound(HighsBoundType::kUpper, 0, 0.0,
                    VariableDomain::Reason::unspecified());
    HighsInt fixed = 0;
    for (HighsInt k = 0; k <= n; ++k) fixed += dom.col_upper_[k] == 0.0;
    std::printf("implication-chain-domain: %d of %d fixed\n", int(fixed),
                int(n + 1));
    check(!dom.infeasible() && fixed == n + 1,
          "implication-chain-domain: the whole chain is fixed to 0");
  });
}

// HiGHS issue 3709's model: maximize sum z_k subject to
// sum (1 + k / n) z_k <= n / 2 and z_k <= z_(k-1), k = 1 .. n.  The optimum
// sets the first m variables to 1, the largest m with
// m + m (m - 1) / (2 n) <= n / 2: 8284 for n = 20000.
void implicationChainMip() {
  const HighsInt n = 20000;
  HighsLp lp;
  lp.num_col_ = n + 1;
  lp.num_row_ = n + 1;
  lp.sense_ = ObjSense::kMaximize;
  lp.col_cost_.assign(n + 1, 1.0);
  lp.col_lower_.assign(n + 1, 0.0);
  lp.col_upper_.assign(n + 1, 1.0);
  lp.integrality_.assign(n + 1, HighsVarType::kInteger);
  lp.row_lower_.assign(n + 1, -kHighsInf);
  lp.row_upper_.assign(n + 1, 0.0);
  lp.row_upper_[0] = n / 2;
  // row 0 is the knapsack, row k (k >= 1) is z_k - z_(k-1) <= 0
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = n + 1;
  lp.a_matrix_.num_row_ = n + 1;
  lp.a_matrix_.start_.assign(1, 0);
  for (HighsInt k = 0; k <= n; ++k) {
    lp.a_matrix_.index_.push_back(0);
    lp.a_matrix_.value_.push_back(1.0 + double(k) / n);
    if (k >= 1) {
      lp.a_matrix_.index_.push_back(k);
      lp.a_matrix_.value_.push_back(1.0);
    }
    if (k < n) {
      lp.a_matrix_.index_.push_back(k + 1);
      lp.a_matrix_.value_.push_back(-1.0);
    }
    lp.a_matrix_.start_.push_back(lp.a_matrix_.index_.size());
  }
  runOnStack(kSmallStack, [&]() {
    solveMip("implication-chain-mip",
             [&](Highs& h) {
               check(h.passModel(lp) == HighsStatus::kOk,
                     "implication-chain-mip: pass the model");
             },
             8284.0, false);
  });
}

// HiGHS #3985 (the test of HiGHS issue 3980).  Columns x (free integer)
// and y (binary), minimize x subject to x >= -5: the LP point is x = -5.
// The variable lower bound x >= 100 y - 150 implies x >= -150; the
// transformed LP's clean-up of the variable bounds sets that bound, and the
// distances to the bounds must be read after it.
void transformedLpStaleBounds() {
  Highs owner;
  owner.setOptionValue("output_flag", false);
  owner.setOptionValue("threads", 1);
  check(owner.initializeMultiThreading() == HighsStatus::kOk,
        "transformed-lp-stale-bounds: scheduler");
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {1, 0};
  lp.col_lower_ = {-kHighsInf, 0};
  lp.col_upper_ = {kHighsInf, 1};
  lp.row_lower_ = {-5};
  lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 1, 1};
  lp.a_matrix_.index_ = {0};
  lp.a_matrix_.value_ = {1};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger};
  check(owner.passModel(lp) == HighsStatus::kOk,
        "transformed-lp-stale-bounds: pass the model");

  BeersOptions options = owner.getOptions();
  HighsCallback callback(nullptr);
  HighsSolution solution;
  BranchAndBound mip(callback, options, owner.getLp(), solution);
  HighsProfiling profiling;
  profiling.multi_threaded = false;
  profiling.initialize(mip.timer_, false);
  mip.setProfiling(&profiling);
  mip.mipdata_.reset(new BranchAndBoundData(mip));
  mip.mipdata_->feastol = 1e-6;
  mip.mipdata_->epsilon = 1e-9;
  mip.mipdata_->setupDomainPropagation();
  mip.mipdata_->integral_cols = {0, 1};

  LpRelaxation& lprelaxation = mip.mipdata_->getLp();
  lprelaxation.setProfiling(&profiling);
  lprelaxation.loadModel();
  check(lprelaxation.resolveLp() == LpRelaxation::Status::kOptimal,
        "transformed-lp-stale-bounds: the LP is optimal");
  check(lprelaxation.getSolution().col_value[0] == -5.0,
        "transformed-lp-stale-bounds: x = -5 in the LP");

  VariableDomain& domain = mip.mipdata_->getDomain();
  HighsImplications& implications = mip.mipdata_->implications;
  implications.addVLB(0, 1, 100.0, -150.0);
  check(domain.col_lower_[0] == -kHighsInf,
        "transformed-lp-stale-bounds: x free before the clean-up");

  HighsTransformedLp transLp(lprelaxation, implications, domain);
  check(domain.col_lower_[0] == -150.0,
        "transformed-lp-stale-bounds: the clean-up sets x >= -150");

  // -x <= 5 with x = x' - 150, x' >= 0: -x' <= -145, x' = 145 at the LP
  // point.  With stale distances x is complemented with its infinite upper
  // bound.
  std::vector<double> vals = {-1.0};
  std::vector<HighsInt> inds = {0};
  std::vector<double> upper;
  std::vector<double> solval;
  double rhs = 5.0;
  bool integersPositive = false;
  const bool ok =
      transLp.transform(vals, upper, solval, inds, rhs, integersPositive);
  std::printf("transformed-lp-stale-bounds: ok %d, %zu terms, rhs %g\n",
              int(ok), inds.size(), rhs);
  check(ok && inds.size() == 1 && rhs == -145.0 && vals[0] == -1.0 &&
            solval[0] == 145.0,
        "transformed-lp-stale-bounds: x complemented with x >= -150");
  owner.resetGlobalScheduler(true);
}

}  // namespace

int main(int argc, char** argv) {
  const std::string only = argc > 1 ? argv[1] : "";
  auto run = [&](const char* name, void (*f)()) {
    if (only.empty() || only == name) f();
  };
  run("branching-marks-with-symmetry", branchingMarksWithSymmetry);
  run("redundancy-at-large-sides", redundancyAtLargeSides);
  run("rand-numer-mps", randNumerMps);
  run("pinned-row-infeasibility", pinnedRowInfeasibility);
  run("narrow-bounds", narrowBounds);
  run("no-fixing-by-rounding", noFixingByRounding);
  run("implication-chain-domain", implicationChainDomain);
  run("implication-chain-mip", implicationChainMip);
  run("transformed-lp-stale-bounds", transformedLpStaleBounds);
  return beers_test::failures ? 1 : 0;
}
