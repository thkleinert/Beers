// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Domain fixes (HiGHS #3357).
//
//   branching-marks-with-symmetry   setDomainChangeStack keeps a branching
//                                   change that a local change already
//                                   implies while symmetry is active, so the
//                                   column still counts as branched, and
//                                   drops it otherwise (#3357).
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

}  // namespace

int main(int argc, char** argv) {
  const std::string only = argc > 1 ? argv[1] : "";
  auto run = [&](const char* name, void (*f)()) {
    if (only.empty() || only == name) f();
  };
  run("branching-marks-with-symmetry", branchingMarksWithSymmetry);
  return beers_test::failures ? 1 : 0;
}
