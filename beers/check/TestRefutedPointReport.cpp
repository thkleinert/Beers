// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The report of a branch-and-bound solve whose incumbent is refuted.
///
///         A covering problem is solved as a model of the bilevel driver, and
///         one of the two final checks refutes its optimum: the check against
///         the instance (InstancePointCheck), or a complementarity.  For the
///         second, a callback adds pairs to the original model once the optimum
///         is accepted, in place of a presolve that lost them.  The solve has
///         to end with "Numerical trouble", one Reason row that names the
///         check, no bound, no gap and no solution.  Control: with neither, it
///         ends Optimal at 8.
// -----------------------------------------------------------------------------

#include <string>
#include <vector>

#include "SolveTestSupport.hpp"
#include "TestUtil.hpp"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/InstancePointCheck.h"
#include "beers/lp_data/Highs.h"

namespace {
using beers_test::check;

enum class Refuted { kNot, kByInstance, kByComplementarity };

// Every point violates the instance by 1.5.
struct Refusal final : InstancePointCheck {
  InstancePointViolation check(const std::vector<double>&,
                               double) const override {
    InstancePointViolation violation;
    violation.bound = 1.5;
    violation.worst = "upper bound of x by 1.5";
    return violation;
  }
};

// min sum x over binary x with x_i + x_{i+1} >= 1 on a cycle of 15: 8.  Two
// neighbours are 1 in every optimum.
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
  lp.bilevel_.from_driver = true;
  return lp;
}

// The text behind `label` in its row of the report, "" without such a row.
std::string row(const std::string& out, const std::string& label) {
  const size_t report = out.find("Solving report");
  const size_t pos = out.find("\n  " + label + " ", report);
  if (report == std::string::npos || pos == std::string::npos) return "";
  const size_t begin = out.find_first_not_of(' ', pos + 3 + label.size());
  return out.substr(begin, out.find('\n', begin) - begin);
}

void run(const Refuted refuted) {
  const std::string tag = refuted == Refuted::kNot ? "accepted: "
                          : refuted == Refuted::kByInstance
                              ? "refuted by the instance: "
                              : "refuted by a complementarity: ";
  Highs owner;
  owner.setOptionValue("output_flag", false);
  owner.setOptionValue("threads", 1);
  check(owner.initializeMultiThreading() == HighsStatus::kOk, "scheduler");
  HighsLp lp = buildModel();
  const Refusal refusal;
  if (refuted == Refuted::kByInstance)
    lp.bilevel_.instance_point_check = &refusal;
  BeersOptions options = owner.getOptions();
  options.output_flag = true;
  options.log_to_console = true;
  options.time_limit = 30;
  HighsCallback callback(nullptr);
  const HighsSolution start;
  BranchAndBound mip(callback, options, lp, start);
  callback.user_callback = [&](int, const std::string&,
                               const HighsCallbackOutput* data,
                               HighsCallbackInput*, void*) {
    if (refuted != Refuted::kByComplementarity ||
        data->objective_function_value > 8.5 || !lp.bilevel_.pairs.empty())
      return;
    for (HighsInt j = 0; j < n; ++j)
      lp.bilevel_.pairs.push_back({j, (j + 1) % n, /*at_upper=*/false, 0.0});
  };
  callback.active[kCallbackMipImprovingSolution] = true;
  HighsProfiling profiling;
  profiling.multi_threaded = false;
  profiling.initialize(mip.timer_, false);
  mip.setProfiling(&profiling);
  beers_test::VerboseCapture capture("/tmp/beers-refuted-point-XXXXXX");
  check(capture.fd() >= 0, "a temporary file for the solve's output");
  if (capture.fd() < 0) return;
  capture.begin(false);
  mip.run();
  capture.end();
  const std::string out = capture.text();
  for (const char* label :
       {"Status", "Reason", "Primal bound", "Dual bound", "Gap"})
    std::printf("%s%s = \"%s\"\n", tag.c_str(), label, row(out, label).c_str());

  if (refuted == Refuted::kNot) {
    check(mip.modelstatus_ == HighsModelStatus::kOptimal &&
              mip.solution_objective_ == 8.0,
          tag + "optimal");
    check(row(out, "Status") == "Optimal" && row(out, "Reason").empty() &&
              row(out, "Primal bound") == "8" && row(out, "Dual bound") == "8",
          tag + "the report");
  } else {
    check(mip.modelstatus_ == HighsModelStatus::kSolveError, tag + "status");
    check(mip.primal_bound_ == kHighsInf && mip.dual_bound_ == -kHighsInf &&
              mip.gap_ == kHighsInf,
          tag + "no bound and no gap");
    check(mip.solution_.empty() && mip.solution_objective_ == kHighsInf,
          tag + "no solution");
    check(row(out, "Status") == "Numerical trouble", tag + "the status row");
    check(row(out, "Reason") ==
              (refuted == Refuted::kByInstance
                   ? "numerical trouble: the reported point violates the "
                     "instance (upper bound of x by 1.5)"
                   : "numerical trouble: the reported point violates a "
                     "complementarity by 1"),
          tag + "the reason");
    check(row(out, "Primal bound") == "inf" &&
              row(out, "Dual bound") == "-inf" && row(out, "Gap") == "inf",
          tag + "the rows of the bounds and the gap");
  }
  owner.resetGlobalScheduler(true);
}
}  // namespace

int main() {
  for (const Refuted refuted : {Refuted::kNot, Refuted::kByInstance,
                                Refuted::kByComplementarity})
    run(refuted);
  return beers_test::failures ? 1 : 0;
}
