// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// An LP answer with a non-finite value is refused where the relaxation
// takes it in (LpRelaxation::run): the root LP's completion hook, which runs
// after the solve and before run() maps its outcome, writes a NaN or an
// infinity into the answer; run() takes the error path of a failed solve
// (with the recovery re-solve: the LP's optimum; without it: Status::kError
// and vectors that read as zeros, not valid), the tally counts the refusal,
// and every vector a consumer reads afterwards is finite.  A finite answer
// passes untouched.  The incumbent store refuses a point whose objective is
// not finite: after a solve of flugpl, a point with a NaN entry and a point
// offered with a NaN objective leave the incumbent and the upper bound as
// they are, as does a NaN in a column without cost.  After an iteration
// limit the point is scanned and the duals are not.
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

#include "beers/lp_data/Highs.h"
#include "TestUtil.hpp"
#include "beers/bnb/LpRelaxation.h"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "beers/lp_iface/LpSolverTypes.h"

namespace {
using beers_test::check;

const double kNaN = std::numeric_limits<double>::quiet_NaN();
const double kInf = std::numeric_limits<double>::infinity();
// The independent reference also pinned by check/TestLpSolvers.cpp.
const double kE226Objective = -11.638929066;

void testValuesFinite() {
  check(lpValuesFinite({}), "finite: empty vector");
  check(lpValuesFinite({0.0, -0.0, 1.0, -1e308,
                        std::numeric_limits<double>::max(),
                        -std::numeric_limits<double>::max(),
                        std::numeric_limits<double>::denorm_min()}),
        "finite: finite values");
  check(!lpValuesFinite({1.0, kNaN, 2.0}), "finite: NaN");
  check(!lpValuesFinite({1.0, 2.0, kInf}), "finite: +infinity");
  check(!lpValuesFinite({-kInf}), "finite: -infinity");
  // Every position of vectors of 1 to 11 entries (the four-entry steps and
  // the tail), for each non-finite value.
  bool positions = true;
  for (size_t n = 1; n <= 11; ++n) {
    std::vector<double> values(n, -2.5);
    positions &= lpValuesFinite(values);
    for (const double bad : {kNaN, kInf, -kInf})
      for (size_t k = 0; k < n; ++k) {
        values[k] = bad;
        positions &= !lpValuesFinite(values);
        values[k] = -2.5;
      }
  }
  check(positions, "finite: a non-finite value at every position");
}

int64_t refusedAnswers() {
  LpRouteCounts counts;
  lpRouteTallyRead(counts);
  return counts.nonfinite_answers;
}

bool answerFinite(const LpRelaxation& lp) {
  return lpValuesFinite(lp.colValues()) && lpValuesFinite(lp.rowValues()) &&
         lpValuesFinite(lp.colDuals()) && lpValuesFinite(lp.rowDuals());
}

enum class Inject { kNone, kColValueNaN, kColDualInf };

void solve(Inject inject, bool recovery) {
  const std::string tag =
      std::string(inject == Inject::kNone          ? "finite"
                  : inject == Inject::kColValueNaN ? "NaN value"
                                                   : "infinite dual") +
      (recovery ? ", recovery" : ", no recovery");
  Highs owner;
  owner.setOptionValue("output_flag", false);
  owner.setOptionValue("threads", 1);
  check(owner.initializeMultiThreading() == HighsStatus::kOk, "scheduler");
  check(owner.readModel(BEERS_E226_MPS) == HighsStatus::kOk, "read e226");
  BeersOptions options = owner.getOptions();
  options.presolve = "off";
  options.mip_root_presolve_only = true;
  options.time_limit = 30;
  HighsCallback callback(nullptr);
  HighsSolution solution;
  BranchAndBound mip(callback, options, owner.getLp(), solution);
  HighsProfiling profiling;
  profiling.multi_threaded = false;
  profiling.initialize(mip.timer_, false);
  mip.setProfiling(&profiling);
  mip.mipdata_.reset(new BranchAndBoundData(mip));
  mip.mipdata_->feastol = options.mip_feasibility_tolerance;
  auto& lp = mip.mipdata_->getLp();
  lp.setProfiling(&profiling);
  lp.loadModel();
  lp.setPresolve(false);
  if (!recovery) lp.setNoRecoveryResolve();
  lpRouteTallyReset();
  bool hook = false;
  bool injected = false;
  lp.setRootLpDoneHook([&] {
    hook = true;
    if (inject == Inject::kNone) return;
    check(lp.currentLpStatus() == LpStatus::kOptimal,
          tag + ": the injected answer is an optimal one");
    if (inject == Inject::kColValueNaN) {
      std::vector<double>& x = lp.mutableColValues();
      if (!x.empty()) {
        x[0] = kNaN;
        injected = true;
      }
    } else {
      std::vector<double>& d = lp.mutableColDuals();
      if (d.size() > 1) {
        d[1] = kInf;
        injected = true;
      }
    }
  });
  const auto status = lp.run();
  std::printf("%s: status=%d refused=%lld\n", tag.c_str(), int(status),
              (long long)refusedAnswers());
  check(hook, tag + ": root completion hook fired");
  check(inject == Inject::kNone || injected, tag + ": value injected");
  // No consumer reads a non-finite value after run().
  check(answerFinite(lp), tag + ": every vector read after run() is finite");
  if (inject == Inject::kNone) {
    check(refusedAnswers() == 0, tag + ": nothing refused");
  } else {
    check(refusedAnswers() == 1, tag + ": one refused answer counted");
  }
  if (inject == Inject::kNone || recovery) {
    check(status == LpRelaxation::Status::kOptimal,
          tag + ": the LP's optimum");
    const LpRelaxation::Solution sol = lp.getSolution();
    check(sol.value_valid && sol.dual_valid, tag + ": a valid answer");
    double objective = owner.getLp().offset_;
    for (HighsInt j = 0; j < owner.getLp().num_col_; ++j)
      objective += owner.getLp().col_cost_[j] * sol.col_value[j];
    check(std::fabs(objective - kE226Objective) < 1e-6,
          tag + ": e226 objective");
  } else {
    // The error path without the recovery re-solve.
    check(status == LpRelaxation::Status::kError,
          tag + ": refused as a failed solve");
    const LpRelaxation::Solution sol = lp.getSolution();
    check(!sol.value_valid && !sol.dual_valid,
          tag + ": the refused answer is not valid");
    bool zeros = true;
    for (const std::vector<double>* v :
         {&sol.col_value, &sol.col_dual, &sol.row_value, &sol.row_dual})
      for (const double value : *v) zeros &= value == 0.0;
    check(zeros, tag + ": the refused answer's vectors read as zeros");
  }
  owner.resetGlobalScheduler(true);
}
// The root LP stopped at its iteration limit (no recovery re-solve): the
// answer's column values and row activities stay readable after
// Status::kError and are scanned; its duals are not read after such an
// answer and are not scanned.
void solveToIterationLimit(Inject inject) {
  const std::string tag =
      std::string("iteration limit, ") +
      (inject == Inject::kNone          ? "finite"
       : inject == Inject::kColValueNaN ? "NaN value"
                                        : "infinite dual");
  Highs owner;
  owner.setOptionValue("output_flag", false);
  owner.setOptionValue("threads", 1);
  check(owner.initializeMultiThreading() == HighsStatus::kOk, "scheduler");
  check(owner.readModel(BEERS_E226_MPS) == HighsStatus::kOk, "read e226");
  BeersOptions options = owner.getOptions();
  options.presolve = "off";
  options.mip_root_presolve_only = true;
  options.time_limit = 30;
  HighsCallback callback(nullptr);
  HighsSolution solution;
  BranchAndBound mip(callback, options, owner.getLp(), solution);
  HighsProfiling profiling;
  profiling.multi_threaded = false;
  profiling.initialize(mip.timer_, false);
  mip.setProfiling(&profiling);
  mip.mipdata_.reset(new BranchAndBoundData(mip));
  mip.mipdata_->feastol = options.mip_feasibility_tolerance;
  auto& lp = mip.mipdata_->getLp();
  lp.setProfiling(&profiling);
  lp.loadModel();
  lp.setPresolve(false);
  lp.setNoRecoveryResolve();
  lp.setIterationLimit(1);
  lpRouteTallyReset();
  bool hook = false;
  bool injected = false;
  lp.setRootLpDoneHook([&] {
    hook = true;
    check(lp.currentLpStatus() == LpStatus::kIterationLimit,
          tag + ": the answer stopped at the iteration limit");
    if (inject == Inject::kNone) return;
    if (inject == Inject::kColValueNaN) {
      check(lp.getSolution().value_valid, tag + ": a valid primal point");
      std::vector<double>& x = lp.mutableColValues();
      if (!x.empty()) {
        x[0] = kNaN;
        injected = true;
      }
    } else {
      std::vector<double>& d = lp.mutableColDuals();
      if (d.size() > 1) {
        d[1] = kInf;
        injected = true;
      }
    }
  });
  const auto status = lp.run();
  std::printf("%s: status=%d refused=%lld\n", tag.c_str(), int(status),
              (long long)refusedAnswers());
  check(hook, tag + ": root completion hook fired");
  check(inject == Inject::kNone || injected, tag + ": value injected");
  check(status == LpRelaxation::Status::kError, tag + ": Status::kError");
  check(lpValuesFinite(lp.colValues()) && lpValuesFinite(lp.rowValues()),
        tag + ": the point read after run() is finite");
  check(refusedAnswers() == (inject == Inject::kColValueNaN ? 1 : 0),
        tag + (inject == Inject::kColValueNaN
                   ? ": one refused answer counted"
                   : ": nothing refused (the duals are not scanned)"));
  owner.resetGlobalScheduler(true);
}

void testIncumbentObjective() {
  Highs owner;
  owner.setOptionValue("output_flag", false);
  owner.setOptionValue("threads", 1);
  check(owner.initializeMultiThreading() == HighsStatus::kOk, "scheduler");
  check(owner.readModel(BEERS_FLUGPL_MPS) == HighsStatus::kOk, "read flugpl");
  BeersOptions options = owner.getOptions();
  options.presolve = "off";
  options.time_limit = 30;
  HighsCallback callback(nullptr);
  HighsSolution start;
  BranchAndBound mip(callback, options, owner.getLp(), start);
  HighsProfiling profiling;
  profiling.multi_threaded = false;
  profiling.initialize(mip.timer_, false);
  mip.setProfiling(&profiling);
  mip.run();
  check(mip.modelstatus_ == HighsModelStatus::kOptimal, "flugpl solved");
  BranchAndBoundData& data = *mip.mipdata_;
  const double upper_bound = data.upper_bound;
  const std::vector<double> incumbent = data.incumbent;
  const std::vector<double> solution = mip.solution_;
  check(std::isfinite(upper_bound) && !incumbent.empty(),
        "incumbent: a finite incumbent to keep");
  if (incumbent.empty()) return;
  auto unchanged = [&](const std::string& what) {
    check(!(data.upper_bound != upper_bound) &&
              std::isfinite(data.upper_bound),
          "incumbent: " + what + ": upper bound unchanged");
    bool same = data.incumbent.size() == incumbent.size() &&
                mip.solution_.size() == solution.size();
    for (size_t i = 0; same && i < incumbent.size(); ++i)
      same = data.incumbent[i] == incumbent[i];
    for (size_t i = 0; same && i < solution.size(); ++i)
      same = mip.solution_[i] == solution[i];
    check(same, "incumbent: " + what + ": incumbent and solution unchanged");
  };
  // A point with a NaN entry offered with an improving finite objective:
  // its objective in the original space is NaN.
  std::vector<double> nan_point = incumbent;
  nan_point[0] = kNaN;
  check(!data.addIncumbent(nan_point, upper_bound - 1.0,
                           kSolutionSourceUserSolution),
        "incumbent: a point with a NaN entry is refused");
  unchanged("NaN entry");
  check(!data.trySolution(nan_point, kSolutionSourceUserSolution),
        "incumbent: trySolution refuses a point with a NaN entry");
  unchanged("NaN entry through trySolution");
  // The incumbent itself offered with a NaN objective.
  check(!data.addIncumbent(incumbent, kNaN, kSolutionSourceUserSolution),
        "incumbent: a NaN objective is refused");
  unchanged("NaN objective");
  owner.resetGlobalScheduler(true);
}
// A NaN in a column without cost: min x0 subject to x0 + x1 >= 1, x0 in
// {0, 1}, x1 in [0, 0.5] without cost.  The incumbent is x0 = 1; a point
// with x1 = NaN offered with an improving objective, and through
// trySolution, is refused.
void testZeroCostColumn() {
  Highs owner;
  owner.setOptionValue("output_flag", false);
  owner.setOptionValue("threads", 1);
  check(owner.initializeMultiThreading() == HighsStatus::kOk, "scheduler");
  HighsLp model;
  model.num_col_ = 2;
  model.num_row_ = 1;
  model.col_cost_ = {1.0, 0.0};
  model.col_lower_ = {0.0, 0.0};
  model.col_upper_ = {1.0, 0.5};
  model.row_lower_ = {1.0};
  model.row_upper_ = {kInf};
  model.a_matrix_.format_ = MatrixFormat::kColwise;
  model.a_matrix_.num_col_ = model.num_col_;
  model.a_matrix_.num_row_ = model.num_row_;
  model.a_matrix_.start_ = {0, 1, 2};
  model.a_matrix_.index_ = {0, 0};
  model.a_matrix_.value_ = {1.0, 1.0};
  model.integrality_ = {HighsVarType::kInteger, HighsVarType::kContinuous};
  BeersOptions options = owner.getOptions();
  options.presolve = "off";
  options.time_limit = 30;
  HighsCallback callback(nullptr);
  HighsSolution start;
  BranchAndBound mip(callback, options, model, start);
  HighsProfiling profiling;
  profiling.multi_threaded = false;
  profiling.initialize(mip.timer_, false);
  mip.setProfiling(&profiling);
  mip.run();
  check(mip.modelstatus_ == HighsModelStatus::kOptimal,
        "zero-cost column: solved");
  BranchAndBoundData& data = *mip.mipdata_;
  const double upper_bound = data.upper_bound;
  const std::vector<double> incumbent = data.incumbent;
  check(incumbent.size() == 2 && std::isfinite(upper_bound),
        "zero-cost column: a finite incumbent to keep");
  if (incumbent.size() != 2) return;
  std::vector<double> nan_point = {1.0, kNaN};
  check(!data.addIncumbent(nan_point, upper_bound - 1.0,
                           kSolutionSourceUserSolution),
        "zero-cost column: a NaN entry without cost is refused");
  check(!data.trySolution(nan_point, kSolutionSourceUserSolution),
        "zero-cost column: trySolution refuses it");
  check(!(data.upper_bound != upper_bound) && data.incumbent == incumbent,
        "zero-cost column: upper bound and incumbent unchanged");
  owner.resetGlobalScheduler(true);
}
}  // namespace

int main() {
  testIncumbentObjective();
  testZeroCostColumn();
  solveToIterationLimit(Inject::kNone);
  solveToIterationLimit(Inject::kColValueNaN);
  solveToIterationLimit(Inject::kColDualInf);
  testValuesFinite();
  solve(Inject::kNone, true);
  solve(Inject::kNone, false);
  solve(Inject::kColValueNaN, true);
  solve(Inject::kColValueNaN, false);
  solve(Inject::kColDualInf, false);
  return beers_test::failures ? 1 : 0;
}
