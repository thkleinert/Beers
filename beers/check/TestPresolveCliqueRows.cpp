// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Before the first probing pass, presolve negates each row
// -x - y - ... >= -1 on binaries (Presolver::negateCliqueRows, called from
// prepareProbing), so that clique merging can delete it.  A model with
// complementarity pairs and a sub-MIP keep their rows.

#include <cstdio>
#include <memory>
#include <string>
#include <vector>

#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/lp_data/Highs.h"
#include "beers/lp_data/HighsLp.h"
#include "beers/presolve/PostsolveStack.h"
#include "beers/presolve/Presolver.h"
#include "parallel/HighsParallel.h"
#include "TestUtil.hpp"

namespace {

const double kInf = kHighsInf;

// The MIP solver object of `lp` as its presolve finds it.
struct MipSetup {
  Highs highs;
  HighsCallback callback;
  HighsSolution solution;
  HighsProfiling profiling;
  BranchAndBound solver;
  presolve::Presolver presolve;

  explicit MipSetup(const HighsLp& lp, bool submip = false)
      : callback(&highs),
        solver(callback, silent(highs).getOptions(), lp, solution, submip,
               submip ? 1 : 0) {
    solver.mipdata_ =
        std::unique_ptr<BranchAndBoundData>(new BranchAndBoundData(solver));
    solver.mipdata_->init();
    profiling.multi_threaded = false;
    profiling.initialize(solver.timer_, false);
    solver.setProfiling(&profiling);
    // a solve presolves with its clock running
    solver.timer_.start();
    solver.mipdata_->feastol = 1e-6;
    beers_test::check(presolve.okSetInput(solver, -1), "okSetInput");
  }
  ~MipSetup() { highs.resetGlobalScheduler(true); }

  static Highs& silent(Highs& highs) {
    highs.setOptionValue("output_flag", false);
    // the clique table asks the scheduler for its thread count
    highs::parallel::initialize_scheduler(1);
    return highs;
  }
};

// Columns in [0, 1], integer, with cost -1; the rows are given column-wise.
HighsLp binaryModel(const std::vector<double>& rowLower,
                    const std::vector<double>& rowUpper,
                    const std::vector<HighsInt>& start,
                    const std::vector<HighsInt>& index,
                    const std::vector<double>& value) {
  HighsLp lp;
  lp.num_col_ = static_cast<HighsInt>(start.size()) - 1;
  lp.num_row_ = static_cast<HighsInt>(rowLower.size());
  lp.col_cost_.assign(lp.num_col_, -1.0);
  lp.col_lower_.assign(lp.num_col_, 0.0);
  lp.col_upper_.assign(lp.num_col_, 1.0);
  lp.integrality_.assign(lp.num_col_, HighsVarType::kInteger);
  lp.row_lower_ = rowLower;
  lp.row_upper_ = rowUpper;
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = start;
  lp.a_matrix_.index_ = index;
  lp.a_matrix_.value_ = value;
  return lp;
}

// Which rows are negated: r0 is the row of the case on x0, x1 and x2, and
// r1 is x3 <= 5 with x3 continuous in [0, 10], which carries the pair.
void rowForms() {
  struct Case {
    std::string name;
    double coef2;  // of x2; x0 and x1 have -1
    double lower, upper;
    bool negated = false;
    HighsVarType type2 = HighsVarType::kInteger;  // of x2
    double upper2 = 1.0;                          // of x2
    bool pair = false, submip = false;
  };
  const HighsVarType integer = HighsVarType::kInteger;
  const std::vector<Case> cases = {
      {"set packing", -1, -1, kInf, true},
      {"two of three", -1, -2, kInf},
      {"<= row", -1, -kInf, -1},
      {"equation", -1, -1, -1},
      {"ranged", -1, -1, 5},
      {"coefficient 1", 1, -1, kInf},
      {"coefficient -2", -2, -1, kInf},
      {"coefficient -1 - 1e-9", -1 - 1e-9, -1, kInf},
      {"continuous", -1, -1, kInf, false, HighsVarType::kContinuous},
      {"integer in [0, 2]", -1, -1, kInf, false, integer, 2},
      {"model with a pair", -1, -1, kInf, false, integer, 1, true},
      {"sub-MIP", -1, -1, kInf, false, integer, 1, false, true},
  };
  for (const Case& c : cases) {
    HighsLp lp = binaryModel({c.lower, -kInf}, {c.upper, 5}, {0, 1, 2, 3, 4},
                             {0, 0, 0, 1}, {-1, -1, c.coef2, 1});
    lp.integrality_[2] = c.type2;
    lp.col_upper_[2] = c.upper2;
    lp.integrality_[3] = HighsVarType::kContinuous;
    lp.col_upper_[3] = 10;
    if (c.pair) lp.bilevel_.row_pairs.emplace_back(1, 3, true, 5.0);
    MipSetup mip(lp, c.submip);
    presolve::PostsolveStack stack;
    stack.initializeIndexMaps(lp.num_row_, lp.num_col_);
    bool firstCall = false;
    mip.presolve.prepareProbing(stack, firstCall);
    beers_test::check(firstCall, c.name + ": first call");

    std::vector<HighsInt> index;
    std::vector<double> value;
    mip.presolve.getRowEntries(0, index, value);
    const double sign = c.negated ? -1.0 : 1.0;
    bool ok = index.size() == 3 &&
              mip.solver.model_->row_lower_[0] ==
                  (c.negated ? -c.upper : c.lower) &&
              mip.solver.model_->row_upper_[0] ==
                  (c.negated ? -c.lower : c.upper);
    for (size_t i = 0; i < index.size(); ++i)
      ok = ok && value[i] == sign * (index[i] == 2 ? c.coef2 : -1.0);
    beers_test::check(ok, c.name + (c.negated ? ": negated" : ": stays"));
  }
}

// The stable-set model of a graph with one row -x_i - x_j >= -1 per edge.
// The nodes are the cells of a 6 x 6 grid; two cells of a common line are
// adjacent, so the 180 edges form twelve cliques of six nodes.  Negated,
// the edge rows of a line merge into one row, and the whole MIP presolve
// leaves one row per line; as they are, no row can be deleted.
void edgeRowsMerge() {
  const HighsInt size = 6, numCol = size * size;
  std::vector<std::vector<HighsInt>> edgesOf(numCol);
  HighsInt numEdge = 0;
  for (HighsInt i = 0; i < numCol; ++i)
    for (HighsInt j = i + 1; j < numCol; ++j)
      if (i / size == j / size || i % size == j % size) {
        edgesOf[i].push_back(numEdge);
        edgesOf[j].push_back(numEdge++);
      }
  std::vector<HighsInt> start = {0}, index;
  for (const std::vector<HighsInt>& edges : edgesOf) {
    index.insert(index.end(), edges.begin(), edges.end());
    start.push_back(static_cast<HighsInt>(index.size()));
  }
  HighsLp lp = binaryModel(std::vector<double>(numEdge, -1),
                           std::vector<double>(numEdge, kInf), start, index,
                           std::vector<double>(index.size(), -1));
  for (HighsInt col = 0; col < numCol; ++col)
    lp.col_cost_[col] = -10 - (7 * col) % 11;
  MipSetup mip(lp);
  mip.presolve.run(mip.solver.mipdata_->postSolveStack);
  const HighsInt rows = mip.solver.model_->num_row_;
  std::printf("%d edge rows, %d rows after presolve\n",
              static_cast<int>(numEdge), static_cast<int>(rows));
  beers_test::check(rows == 2 * size, "one row per clique is left");
}

}  // namespace

int main() {
  rowForms();
  edgeRowsMerge();
  return beers_test::failures ? 1 : 0;
}
