// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The report of a solve that ends Unknown.
///
///         A covering problem is solved, and a callback books a node closed
///         without a proof, with a bound below the optimum: a leaf whose point
///         the original model rejects, or a node no LP solve answered.  The
///         first gives one Reason row that names the cause, with the hint at
///         presolve only if presolve is on.  The second gives no such row.
///         Control: without such a node the solve ends Optimal.
// -----------------------------------------------------------------------------

#include <string>
#include <vector>

#include "SolveTestSupport.hpp"
#include "TestUtil.hpp"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/lp_data/Highs.h"

namespace {
using beers_test::check;

enum class Node { kNone, kRejectedLeaf, kNoLpAnswer };

// min sum x over binary x with x_i + x_{i+1} >= 1 on a cycle of 15: 8.
constexpr HighsInt n = 15;
HighsLp buildModel() {
  HighsLp lp;
  lp.num_col_ = lp.num_row_ = n;
  lp.col_cost_.assign(n, 1.0);
  lp.col_lower_.assign(n, 0.0);
  lp.col_upper_.assign(n, 1.0);
  lp.row_lower_.assign(n, 1.0);
  lp.row_upper_.assign(n, kHighsInf);
  lp.integrality_.assign(n, HighsVarType::kInteger);
  auto& a = lp.a_matrix_;
  a.format_ = MatrixFormat::kColwise;
  a.num_col_ = a.num_row_ = n;
  a.start_ = {0};
  for (HighsInt j = 0; j < n; ++j) {
    a.index_.push_back(j);
    a.index_.push_back((j + n - 1) % n);
    a.start_.push_back(HighsInt(a.index_.size()));
  }
  a.value_.assign(a.index_.size(), 1.0);
  return lp;
}

int count(const std::string& text, const std::string& part) {
  int found = 0;
  for (size_t pos = text.find(part); pos != std::string::npos;
       pos = text.find(part, pos + 1))
    ++found;
  return found;
}

void run(const Node node, const std::string& presolve) {
  const std::string tag =
      std::string(node == Node::kNone           ? "no such node"
                  : node == Node::kRejectedLeaf ? "rejected leaf"
                                                : "no LP answer") +
      ", presolve " + presolve + ": ";
  Highs owner;
  owner.setOptionValue("output_flag", false);
  owner.setOptionValue("threads", 1);
  check(owner.initializeMultiThreading() == HighsStatus::kOk, "scheduler");
  const HighsLp lp = buildModel();
  BeersOptions options = owner.getOptions();
  options.output_flag = true;
  options.log_to_console = true;
  options.time_limit = 30;
  options.presolve = presolve;
  HighsCallback callback(nullptr);
  const HighsSolution start;
  BranchAndBound mip(callback, options, lp, start);
  bool booked = false;
  callback.user_callback = [&](int, const std::string&,
                               const HighsCallbackOutput*, HighsCallbackInput*,
                               void*) {
    if (booked) return;
    booked = true;
    const double bound = 1.0 - mip.model_->offset_;
    if (node == Node::kRejectedLeaf) mip.mipdata_->noteRejectedLeaf(bound);
    if (node == Node::kNoLpAnswer) mip.mipdata_->noteUnsolvedNode(bound);
  };
  callback.active[kCallbackMipUserSolution] = true;
  HighsProfiling profiling;
  profiling.multi_threaded = false;
  profiling.initialize(mip.timer_, false);
  mip.setProfiling(&profiling);
  beers_test::VerboseCapture capture("/tmp/beers-unsettled-leaf-XXXXXX");
  check(capture.fd() >= 0, "a temporary file for the solve's output");
  if (capture.fd() < 0) return;
  capture.begin(false);
  mip.run();
  capture.end();
  const std::string out = capture.text();

  check(booked, tag + "the callback ran");
  check(mip.modelstatus_ == (node == Node::kNone ? HighsModelStatus::kOptimal
                                                 : HighsModelStatus::kUnknown),
        tag + "status");
  const bool rejected = node == Node::kRejectedLeaf;
  check(count(out, "Solving report") == 1, tag + "one report");
  check(count(out, "numerical trouble: ") == int(rejected),
        tag + "the cause is named once, for a rejected point only");
  check(count(out, "presolve=off") == int(rejected && presolve != "off"),
        tag + "the hint at presolve only with presolve on");
  check(count(out, "without an LP answer") == int(node == Node::kNoLpAnswer),
        tag + "the warning for a node without an LP answer");
  owner.resetGlobalScheduler(true);
}
}  // namespace

int main() {
  for (const char* presolve : {"on", "off"})
    for (const Node node :
         {Node::kNone, Node::kRejectedLeaf, Node::kNoLpAnswer})
      run(node, presolve);
  return beers_test::failures ? 1 : 0;
}
