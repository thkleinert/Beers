// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Domain fixes (HiGHS #3357, #3575).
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
#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

#include "TestUtil.hpp"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/VariableDomain.h"
#include "beers/lp_data/Highs.h"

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

}  // namespace

int main(int argc, char** argv) {
  const std::string only = argc > 1 ? argv[1] : "";
  auto run = [&](const char* name, void (*f)()) {
    if (only.empty() || only == name) f();
  };
  run("branching-marks-with-symmetry", branchingMarksWithSymmetry);
  run("redundancy-at-large-sides", redundancyAtLargeSides);
  run("rand-numer-mps", randNumerMps);
  return beers_test::failures ? 1 : 0;
}
