// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  An incumbent whose objective no point of the presolved model has.
///
///         Three odd cycles of five nodes: min sum x + t over binary x with
///         x_i + x_j >= 1 on every edge, and two more columns of cost 1: a
///         binary d that also covers the first edge, and t in [0, 1] with
///         t + x_0 <= 2.  A cycle needs three nodes, so the optimum is 9 at
///         t = 0.  Presolve fixes d, which x_0 dominates, and t at 0, which
///         makes the objective integral.  A user solution has d = 1 and t = 0.3:
///         it is feasible at 9.3, its image in the presolved model is not.  The
///         value 9 has to stay in the search: a cutoff one unit below that
///         point would exclude it.
///         The cutoff itself (mipNewUpperLimit) on incumbents on and off the
///         multiples of the integral objective.
// -----------------------------------------------------------------------------

#include <cmath>
#include <string>
#include <vector>

#include "TestUtil.hpp"
#include "beers/bnb/MipHeuristicHook.h"
#include "beers/lp_data/Highs.h"

namespace {
using beers_test::check;

constexpr int kCycles = 3;
constexpr int kLength = 5;
constexpr int kNodes = kCycles * kLength;
// The columns after the nodes: d and t.
constexpr int kContinuous = kNodes + 1;  // t

HighsLp buildModel() {
  HighsLp lp;
  lp.num_col_ = kNodes + 2;
  lp.num_row_ = kNodes + 1;
  lp.col_cost_.assign(lp.num_col_, 1.0);
  lp.col_lower_.assign(lp.num_col_, 0.0);
  lp.col_upper_.assign(lp.num_col_, 1.0);
  lp.row_lower_.assign(lp.num_row_, 1.0);
  lp.row_upper_.assign(lp.num_row_, kHighsInf);
  lp.row_lower_[kNodes] = -kHighsInf;
  lp.row_upper_[kNodes] = 2.0;
  lp.integrality_.assign(lp.num_col_, HighsVarType::kInteger);
  lp.integrality_[kContinuous] = HighsVarType::kContinuous;
  auto& a = lp.a_matrix_;
  a.format_ = MatrixFormat::kColwise;
  a.num_col_ = lp.num_col_;
  a.num_row_ = lp.num_row_;
  // Row i of a cycle joins its nodes i and i + 1.
  a.start_ = {0};
  for (int j = 0; j < kNodes; ++j) {
    const int first = j / kLength * kLength;
    a.index_.push_back(j);
    a.index_.push_back(first + (j - first + kLength - 1) % kLength);
    if (j == 0) a.index_.push_back(kNodes);
    a.start_.push_back(HighsInt(a.index_.size()));
  }
  for (const int row : {0, kNodes}) {  // columns d and t
    a.index_.push_back(row);
    a.start_.push_back(HighsInt(a.index_.size()));
  }
  a.value_.assign(a.index_.size(), 1.0);
  return lp;
}

// The point the callback offers: d = 1 covers the first edge.
std::vector<double> offeredPoint(const double t) {
  std::vector<double> point;
  for (int c = 0; c < kCycles; ++c)
    for (const double x : {1.0, 0.0, 1.0, 0.0, 1.0}) point.push_back(x);
  point[0] = 0.0;
  point.push_back(1.0);
  point.push_back(t);
  return point;
}

void solveWithPoint(const double t) {
  const std::string tag = "point with t = " + std::to_string(t) + ": ";
  Highs solver;
  solver.setOptionValue("output_flag", false);
  solver.setOptionValue("threads", 1);
  solver.setOptionValue("time_limit", 30.0);
  // The search has to find the value 9.
  solver.setOptionValue("mip_heuristic_effort", 0.0);
  solver.setOptionValue("mip_heuristic_run_feasibility_jump", false);
  const std::vector<double> point = offeredPoint(t);
  double after_offer = kHighsInf;
  int offers = 0;
  solver.setCallback([&](int, const std::string&, const HighsCallbackOutput* out,
                         HighsCallbackInput* in, void*) {
    if (offers == 1) after_offer = out->mip_primal_bound;
    if (offers++ == 0) in->setSolution(HighsInt(point.size()), point.data());
  });
  solver.startCallback(kCallbackMipUserSolution);
  check(solver.passModel(buildModel()) == HighsStatus::kOk, tag + "model");
  check(solver.run() == HighsStatus::kOk, tag + "run");
  check(offers > 1 && std::fabs(after_offer - 9.0 - t) < 1e-6,
        tag + "the point is the incumbent");
  check(solver.getModelStatus() == HighsModelStatus::kOptimal, tag + "optimal");
  const double objective = solver.getInfo().objective_function_value;
  check(std::fabs(objective - 9.0) < 1e-6,
        tag + "optimum 9, reported " + std::to_string(objective));
}

void cutoff() {
  MipGapTolerances t;
  t.feastol = 1e-6;
  t.epsilon = 1e-9;
  t.integral_scale = 1.0;
  // The cutoff keeps `kept`, the best value below the incumbent, and
  // excludes the next one above it.
  auto keeps = [&](const double ub, const double kept, const double rel_gap) {
    const double limit = mipNewUpperLimit(ub, 0.0, rel_gap, t);
    return limit >= kept && limit < kept + 1.0 / t.integral_scale;
  };
  for (const double rel_gap : {0.0, 1e-4}) {
    const std::string tag = "gap " + std::to_string(rel_gap) + ": ";
    check(keeps(10.0, 9.0, rel_gap), tag + "10 keeps 9");
    check(keeps(10.0 + 1e-6, 9.0, rel_gap), tag + "10 within the tolerance");
    check(keeps(10.0 - 1e-6, 9.0, rel_gap), tag + "10 within the tolerance");
    check(keeps(9.3, 9.0, rel_gap), tag + "9.3 keeps 9");
    check(keeps(9.7, 9.0, rel_gap), tag + "9.7 keeps 9");
    check(keeps(-10.0 - 1.0 / 3.0, -11.0, rel_gap), tag + "-10.33 keeps -11");
    t.integral_scale = 2.0;
    check(keeps(9.3, 9.0, rel_gap), tag + "9.3 keeps 9 in halves");
    t.integral_scale = 1.0;
  }
}

}  // namespace

int main() {
  cutoff();
  solveWithPoint(0.0);
  solveWithPoint(0.3);
  solveWithPoint(0.7);
  return beers_test::failures ? 1 : 0;
}
