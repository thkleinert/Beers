// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The helpers of the BeersObjectLp call tests (beers-unit-tests,
// TestBeersObjectLp*.cpp): the test LPs, the raw reference solver objects
// and the comparisons of a test LP with a raw Highs.
#ifndef BEERS_CHECK_BEERS_OBJECT_LP_TEST_SUPPORT_HPP
#define BEERS_CHECK_BEERS_OBJECT_LP_TEST_SUPPORT_HPP 1

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <set>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "check/Avgas.h"
#include "beers/lp_data/Highs.h"
#include "catch.hpp"
#include "beers/lp_iface/LpRouteTally.h"
#include "beers/check/BeersLpTestKernel.h"
#include "beers/lp_iface/BeersSimplex.h"
#include "beers/lp_data/HighsSimplex.h"
#include "beers/lp_iface/AuxiliarySolve.h"
#include "parallel/HighsParallel.h"

namespace {

// The entry a test LP solves through (BeersObjectLp::setRunEntry).
enum class BeersTestEntry { kRun = 0, kOptimizeLp };

// The raw recipe LpThreads::kSerial stands for on the solver object:
// `threads` fitted to the calling thread's scheduler,
// no intra-solve parallelism, then Highs::run().
HighsStatus rawSerialRun(Highs& h) {
  h.setOptionValue("threads", beers::bnb::auxiliarySolveThreads());
  h.setOptionValue("parallel", kHighsOffString);
  return h.run();
}

// min x + y  s.t.  x + y >= 1,  0 <= x, y <= 10:  optimum 1.
HighsLp ifaceTinyLp() {
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {1.0, 1.0};
  lp.col_lower_ = {0.0, 0.0};
  lp.col_upper_ = {10.0, 10.0};
  lp.row_lower_ = {1.0};
  lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1.0, 1.0};
  return lp;
}

HighsLp ifaceAvgasLp() {
  Avgas avgas;
  HighsInt num_row = 0;
  HighsInt num_row_nz = 0;
  std::vector<double> row_lower, row_upper, ar_value;
  std::vector<HighsInt> ar_start, ar_index;
  for (HighsInt row = 0; row < avgas_num_row; row++)
    avgas.addRow(row, num_row, num_row_nz, row_lower, row_upper, ar_start,
                 ar_index, ar_value);
  HighsInt num_col = 0;
  HighsInt num_col_nz = 0;
  std::vector<double> cost, col_lower, col_upper, a_value;
  std::vector<HighsInt> a_start, a_index;
  for (HighsInt col = 0; col < avgas_num_col; col++)
    avgas.addCol(col, num_col, num_col_nz, cost, col_lower, col_upper, a_start,
                 a_index, a_value);
  a_start.push_back(num_col_nz);
  HighsLp lp;
  lp.num_col_ = num_col;
  lp.num_row_ = num_row;
  lp.col_cost_ = cost;
  lp.col_lower_ = col_lower;
  lp.col_upper_ = col_upper;
  lp.row_lower_ = row_lower;
  lp.row_upper_ = row_upper;
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = a_start;
  lp.a_matrix_.index_ = a_index;
  lp.a_matrix_.value_ = a_value;
  return lp;
}

// x + y >= 3 and x + y <= 1 over 0 <= x, y <= 10.
HighsLp ifaceInfeasibleLp() {
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_cost_ = {1.0, 2.0};
  lp.col_lower_ = {0.0, 0.0};
  lp.col_upper_ = {10.0, 10.0};
  lp.row_lower_ = {3.0, -kHighsInf};
  lp.row_upper_ = {kHighsInf, 1.0};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1.0, 1.0, 1.0, 1.0};
  return lp;
}

// min -x - y  s.t.  x - y <= 1,  x, y >= 0: unbounded along (1, 1).
HighsLp ifaceUnboundedLp() {
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {-1.0, -1.0};
  lp.col_lower_ = {0.0, 0.0};
  lp.col_upper_ = {kHighsInf, kHighsInf};
  lp.row_lower_ = {-kHighsInf};
  lp.row_upper_ = {1.0};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1.0, -1.0};
  return lp;
}

// A ranged row, an equality row and a free row.
HighsLp ifaceRowKindsLp() {
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 3;
  lp.col_cost_ = {-1.0, -2.0, 1.0};
  lp.col_lower_ = {0.0, 0.0, 0.0};
  lp.col_upper_ = {3.0, 3.0, 3.0};
  // 1 <= x + y + z <= 4;  x - y = 0.5;  x + z free.
  lp.row_lower_ = {1.0, 0.5, -kHighsInf};
  lp.row_upper_ = {4.0, 0.5, kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 3, 5, 7};
  lp.a_matrix_.index_ = {0, 1, 2, 0, 1, 0, 2};
  lp.a_matrix_.value_ = {1.0, 1.0, 1.0, 1.0, -1.0, 1.0, 1.0};
  return lp;
}

HighsLp ifaceMpsLp(const std::string& name) {
  Highs reader;
  reader.setOptionValue("output_flag", false);
  const std::string file =
      std::string(BEERS_CHECK_LP_DIR) + "/" + name + ".mps";
  REQUIRE(reader.readModel(file) == HighsStatus::kOk);
  HighsLp lp = reader.getLp();
  lp.integrality_.clear();
  return lp;
}

HighsLp ifaceAdlittle() { return ifaceMpsLp("adlittle"); }

// Highs::optimizeLp needs two things run() would set up itself (the MIP
// has both when it calls optimizeLp): a profiling target, and a task
// scheduler on the calling thread (HEkk::chooseSimplexStrategyThreads asks
// it for its size).  The fixtures provide both.  initialize_scheduler() is a
// no-op when the thread already has one, and uses the default size, as a
// default run() would.
void ensureScheduler() { highs::parallel::initialize_scheduler(); }

// Base-from-member, so the profiling target outlives the Highs that points
// at it.
struct ProfilingHolder {
  HighsProfiling profiling_target;
};

// A raw Highs set up as the LP sets up its own (silent), with a
// profiling target when it will be solved through optimizeLp.
class RawHighs : private ProfilingHolder, public Highs {
 public:
  explicit RawHighs(BeersTestEntry entry = BeersTestEntry::kRun) {
    setOptionValue("output_flag", false);
    if (entry == BeersTestEntry::kOptimizeLp) {
      ensureScheduler();
      initializeSingleThreadedProfiling(&profiling_target);
    }
  }
};

// The test LP with a profiling target for the kOptimizeLp entry, the way
// the MIP owner gives one to its LPs.
class BeersProfiledTestLp : private ProfilingHolder, public BeersTestLp {
 public:
  explicit BeersProfiledTestLp(BeersTestEntry entry = BeersTestEntry::kRun) {
    setRunEntry(entry == BeersTestEntry::kRun);
    if (entry == BeersTestEntry::kOptimizeLp) {
      ensureScheduler();
      highs().initializeSingleThreadedProfiling(&profiling_target);
    }
  }
};

LpReturn R(HighsStatus status) { return lp_iface_conversions::lpReturnOf(status); }

// HighsLp -> LpModel through the LP's conversion.
LpModel toModel(const HighsLp& lp) {
  LpModel model;
  REQUIRE(BeersObjectLp::fromHighsLp(lp, model) == LpReturn::kOk);
  REQUIRE(model.consistent());
  return model;
}

// The LP the object holds agrees exactly with a raw Highs's model (both
// compared column-wise; fixtures built by hand leave the matrix dimensions
// unset).
HighsSparseMatrix colwiseOf(const HighsLp& lp) {
  HighsSparseMatrix colwise = lp.a_matrix_;
  colwise.num_col_ = lp.num_col_;
  colwise.num_row_ = lp.num_row_;
  colwise.ensureColwise();
  return colwise;
}
void requireSameModel(const HighsLp& lp, const BeersTestLp& be) {
  const HighsLp& held = be.highs().getLp();
  REQUIRE(held.num_col_ == lp.num_col_);
  REQUIRE(held.num_row_ == lp.num_row_);
  REQUIRE(held.sense_ == lp.sense_);
  REQUIRE(held.offset_ == lp.offset_);
  REQUIRE(held.col_cost_ == lp.col_cost_);
  REQUIRE(held.col_lower_ == lp.col_lower_);
  REQUIRE(held.col_upper_ == lp.col_upper_);
  REQUIRE(held.row_lower_ == lp.row_lower_);
  REQUIRE(held.row_upper_ == lp.row_upper_);
  const HighsSparseMatrix a = colwiseOf(held), b = colwiseOf(lp);
  const HighsInt nnz = b.numNz();
  REQUIRE(a.numNz() == nnz);
  REQUIRE(a.start_ == b.start_);
  REQUIRE(std::vector<HighsInt>(a.index_.begin(), a.index_.begin() + nnz) ==
          std::vector<HighsInt>(b.index_.begin(), b.index_.begin() + nnz));
  REQUIRE(std::vector<double>(a.value_.begin(), a.value_.begin() + nnz) ==
          std::vector<double>(b.value_.begin(), b.value_.begin() + nnz));
}

// A basic structural column strictly above its lower bound, or -1.  Halving
// its distance to the lower bound makes the current basis primal
// infeasible, so the next dual simplex solve must pivot.
LpIndex basicColumnAboveLower(const BeersTestLp& be) {
  LpBasis basis;
  be.getBasis(basis);
  const LpIndex n = be.numCols();
  const std::vector<double>& lower = be.highs().getLp().col_lower_;
  for (LpIndex j = 0; j < n; j++)
    if (basis.col_status[j] == LpBasisStatus::kBasic &&
        be.colValues()[j] > lower[j] + 1e-6)
      return j;
  return -1;
}

// A column nonbasic at its finite lower bound with a reduced cost above
// `min_dual` (the LP pushes it against that bound), or -1.
LpIndex nonbasicAtLowerPushed(const BeersTestLp& be, double min_dual) {
  LpBasis basis;
  be.getBasis(basis);
  const LpIndex n = be.numCols();
  const std::vector<double>& lower = be.highs().getLp().col_lower_;
  for (LpIndex j = 0; j < n; j++)
    if (basis.col_status[j] == LpBasisStatus::kLower &&
        lower[j] > -kLpInf && be.colDuals()[j] > min_dual)
      return j;
  return -1;
}

HighsStatus solveRaw(Highs& h, BeersTestEntry entry) {
  if (entry == BeersTestEntry::kRun) return h.run();
  return h.optimizeLp();
}

std::unique_ptr<BeersTestLp> makeEntryLp(BeersTestEntry entry) {
  return std::unique_ptr<BeersTestLp>(new BeersProfiledTestLp(entry));
}

// Bitwise comparison of one solve on a raw Highs and on the LP.
// work_stop: the raw run was stopped by a tick clamp, which the LP
// reports as kWorkLimit rather than kInterrupted.
void requireSameSolve(Highs& raw, HighsStatus raw_call, BeersTestLp& be,
                      LpReturn be_call, const LpSolveResult& result,
                      bool work_stop = false) {
  REQUIRE(be_call == R(raw_call));
  REQUIRE(result.call_status == R(raw_call));
  const HighsModelStatus raw_status = raw.getModelStatus();
  REQUIRE(result.native_status == static_cast<int>(raw_status));
  if (raw_call == HighsStatus::kError) {
    // The LP reports nothing from a failed call.
    REQUIRE(result.status == LpStatus::kError);
    REQUIRE(result.simplex_iterations == -1);
    REQUIRE(be.effort() == raw.cumulativeSyntheticTick());
    return;
  }
  if (work_stop) {
    REQUIRE(raw_status == HighsModelStatus::kInterrupt);
    REQUIRE(result.status == LpStatus::kWorkLimit);
  } else {
    REQUIRE(result.status == lp_iface_conversions::lpStatusOfModelStatus(raw_status));
  }
  const HighsInfo& info = raw.getInfo();
  REQUIRE(result.objective == info.objective_function_value);
  REQUIRE(be.objectiveValue() == info.objective_function_value);
  REQUIRE(result.simplex_iterations == info.simplex_iteration_count);
  REQUIRE(result.ipm_iterations == info.ipm_iteration_count);
  REQUIRE(result.crossover_iterations == info.crossover_iteration_count);
  REQUIRE(result.basis_valid ==
          (info.basis_validity == kBasisValidityValid));
  REQUIRE(result.max_primal_infeasibility == info.max_primal_infeasibility);
  REQUIRE(result.max_dual_infeasibility == info.max_dual_infeasibility);
  const HighsSolution& sol = raw.getSolution();
  REQUIRE(be.primalValuesValid() == sol.value_valid);
  REQUIRE(be.dualValuesValid() == sol.dual_valid);
  REQUIRE(be.colValues() == sol.col_value);
  REQUIRE(be.colDuals() == sol.col_dual);
  REQUIRE(be.rowValues() == sol.row_value);
  REQUIRE(be.rowDuals() == sol.row_dual);
  LpBasis basis;
  be.getBasis(basis);
  const HighsBasis& raw_basis = raw.getBasis();
  REQUIRE(basis.valid == raw_basis.valid);
  REQUIRE(basis.exact == !raw_basis.alien);
  REQUIRE(basis.col_status.size() == raw_basis.col_status.size());
  REQUIRE(basis.row_status.size() == raw_basis.row_status.size());
  for (size_t j = 0; j < basis.col_status.size(); j++)
    REQUIRE(static_cast<int>(basis.col_status[j]) ==
            static_cast<int>(raw_basis.col_status[j]));
  for (size_t i = 0; i < basis.row_status.size(); i++)
    REQUIRE(static_cast<int>(basis.row_status[i]) ==
            static_cast<int>(raw_basis.row_status[i]));
  // The untuned HighsBasis carries no payload.
  REQUIRE(basis.payload_source == BeersLpSource::kNone);
  REQUIRE(be.effort() == raw.cumulativeSyntheticTick());
}

// The scripted sequence of LpIfaceForwardingBitwise.  The raw side calls
// Highs with HighsInt indices; the LP gets LpIndex indices (the same
// type unless HIGHSINT64).
// load_mode: 0 = LpModel rvalue (vectors moved), 1 = LpModel lvalue
// (copied), 2 = HighsLp directly.
void runForwardingScript(const HighsLp& lp, BeersTestEntry entry,
                         int load_mode) {
  RawHighs raw(entry);
  std::unique_ptr<BeersTestLp> be = makeEntryLp(entry);
  LpSolveResult result;
  HighsStatus raw_call;
  LpReturn be_call;

  // Load and solve.
  const LpModel model = toModel(lp);
  const LpReturn be_load = load_mode == 0   ? be->loadModel(toModel(lp))
                           : load_mode == 1 ? be->loadModel(model)
                                            : be->loadHighsLp(lp);
  REQUIRE(R(raw.passModel(lp)) == be_load);
  requireSameModel(raw.getLp(), *be);
  raw_call = solveRaw(raw, entry);
  be_call = be->solve(LpSolveRequest(), result);
  requireSameSolve(raw, raw_call, *be, be_call, result);

  const HighsInt n = lp.num_col_;
  const LpIndex be_n = static_cast<LpIndex>(n);
  // Set and range bound edits.
  {
    const HighsInt col = 0;
    const LpIndex be_col = 0;
    const double lower = lp.col_lower_[0];
    const double upper =
        std::min(lp.col_upper_[0], std::max(lp.col_lower_[0], 0.0) + 1.0);
    REQUIRE(R(raw.changeColsBounds(1, &col, &lower, &upper)) ==
            be->changeColBounds(1, &be_col, &lower, &upper));
    const double last_lower = lp.col_lower_[n - 1];
    const double last_upper = lp.col_upper_[n - 1];
    REQUIRE(R(raw.changeColsBounds(n - 1, n - 1, &last_lower, &last_upper)) ==
            be->changeColBoundsRange(be_n - 1, be_n - 1, &last_lower,
                                     &last_upper));
    const HighsInt row = 0;
    const LpIndex be_row = 0;
    const double row_lower = lp.row_lower_[0];
    const double row_upper = lp.row_upper_[0];
    REQUIRE(R(raw.changeRowsBounds(1, &row, &row_lower, &row_upper)) ==
            be->changeRowBounds(1, &be_row, &row_lower, &row_upper));
    REQUIRE(R(raw.changeRowsBounds(HighsInt{0}, HighsInt{0}, &row_lower, &row_upper)) ==
            be->changeRowBoundsRange(0, 0, &row_lower, &row_upper));
  }
  // Cost edits.
  {
    const HighsInt col = 0;
    const LpIndex be_col = 0;
    const double cost0 = lp.col_cost_[0] + 0.5;
    REQUIRE(R(raw.changeColsCost(1, &col, &cost0)) ==
            be->changeColCosts(1, &be_col, &cost0));
    const double cost_last = 2.0 * lp.col_cost_[n - 1];
    REQUIRE(R(raw.changeColsCost(n - 1, n - 1, &cost_last)) ==
            be->changeColCostsRange(be_n - 1, be_n - 1, &cost_last));
  }
  requireSameModel(raw.getLp(), *be);
  raw_call = solveRaw(raw, entry);
  be_call = be->solve(LpSolveRequest(), result);
  requireSameSolve(raw, raw_call, *be, be_call, result);

  // addRows: a nonbinding row on column 0.
  {
    const double lower = -kHighsInf;
    const double upper = 1e6;
    const HighsInt start = 0;
    const HighsInt index = 0;
    const LpIndex be_start = 0;
    const LpIndex be_index = 0;
    const double value = 1.0;
    REQUIRE(R(raw.addRows(1, &lower, &upper, 1, &start, &index, &value)) ==
            be->addRows(1, &lower, &upper, 1, &be_start, &be_index, &value));
  }
  requireSameModel(raw.getLp(), *be);
  raw_call = solveRaw(raw, entry);
  be_call = be->solve(LpSolveRequest(), result);
  requireSameSolve(raw, raw_call, *be, be_call, result);

  // deleteRowsMask: drop the added row; the masks come back identical.
  {
    const HighsInt m = raw.getLp().num_row_;
    REQUIRE(be->numRows() == m);
    std::vector<HighsInt> raw_mask(m, 0);
    std::vector<LpIndex> be_mask(m, 0);
    raw_mask[m - 1] = 1;
    be_mask[m - 1] = 1;
    REQUIRE(R(raw.deleteRows(raw_mask.data())) ==
            be->deleteRowsMask(be_mask.data()));
    for (HighsInt i = 0; i < m; i++) REQUIRE(raw_mask[i] == be_mask[i]);
  }
  // Warm re-solve after the deletion.
  raw_call = solveRaw(raw, entry);
  be_call = be->solve(LpSolveRequest(), result);
  requireSameSolve(raw, raw_call, *be, be_call, result);
  // Cold solve.
  {
    LpSolveRequest request;
    request.start = LpStart::kCold;
    raw.clearSolver();
    raw_call = solveRaw(raw, entry);
    be_call = be->solve(request, result);
    requireSameSolve(raw, raw_call, *be, be_call, result);
  }
  // Basis round trip, then a warm solve.
  {
    HighsBasis raw_basis = raw.getBasis();
    REQUIRE(raw.setBasis(raw_basis) == HighsStatus::kOk);
    LpBasis basis;
    be->getBasis(basis);
    REQUIRE(be->setBasis(basis) == LpReturn::kOk);
    raw_call = solveRaw(raw, entry);
    be_call = be->solve(LpSolveRequest(), result);
    requireSameSolve(raw, raw_call, *be, be_call, result);
  }
  // changeCoefficient, then addCols / deleteColsMask, addRows /
  // deleteRowsRange, addCols / deleteColsRange.
  {
    const double value = 1.5;
    REQUIRE(R(raw.changeCoeff(0, 0, value)) ==
            be->changeCoefficient(0, 0, value));
    requireSameModel(raw.getLp(), *be);
    raw_call = solveRaw(raw, entry);
    be_call = be->solve(LpSolveRequest(), result);
    requireSameSolve(raw, raw_call, *be, be_call, result);

    const double cost = 1.0, lower = 0.0, upper = 1.0, coef = 1.0;
    const HighsInt start = 0, index = 0;
    const LpIndex be_start = 0, be_index = 0;
    REQUIRE(R(raw.addCols(1, &cost, &lower, &upper, 1, &start, &index,
                          &coef)) ==
            be->addCols(1, &cost, &lower, &upper, 1, &be_start, &be_index,
                        &coef));
    requireSameModel(raw.getLp(), *be);
    raw_call = solveRaw(raw, entry);
    be_call = be->solve(LpSolveRequest(), result);
    requireSameSolve(raw, raw_call, *be, be_call, result);

    const HighsInt nc = raw.getLp().num_col_;
    std::vector<HighsInt> raw_mask(nc, 0);
    std::vector<LpIndex> be_mask(nc, 0);
    raw_mask[nc - 1] = 1;
    be_mask[nc - 1] = 1;
    REQUIRE(R(raw.deleteCols(raw_mask.data())) ==
            be->deleteColsMask(be_mask.data()));
    for (HighsInt j = 0; j < nc; j++) REQUIRE(raw_mask[j] == be_mask[j]);
    requireSameModel(raw.getLp(), *be);

    const double row_lower = -kHighsInf, row_upper = 1e6;
    REQUIRE(R(raw.addRows(1, &row_lower, &row_upper, 1, &start, &index,
                          &coef)) ==
            be->addRows(1, &row_lower, &row_upper, 1, &be_start, &be_index,
                        &coef));
    const HighsInt last_row = raw.getLp().num_row_ - 1;
    REQUIRE(R(raw.deleteRows(last_row, last_row)) ==
            be->deleteRowsRange(static_cast<LpIndex>(last_row),
                                static_cast<LpIndex>(last_row)));
    REQUIRE(R(raw.addCols(1, &cost, &lower, &upper, 1, &start, &index,
                          &coef)) ==
            be->addCols(1, &cost, &lower, &upper, 1, &be_start, &be_index,
                        &coef));
    const HighsInt last_col = raw.getLp().num_col_ - 1;
    REQUIRE(R(raw.deleteCols(last_col, last_col)) ==
            be->deleteColsRange(static_cast<LpIndex>(last_col),
                                static_cast<LpIndex>(last_col)));
    requireSameModel(raw.getLp(), *be);
    raw_call = solveRaw(raw, entry);
    be_call = be->solve(LpSolveRequest(), result);
    requireSameSolve(raw, raw_call, *be, be_call, result);
  }
  requireSameModel(raw.getLp(), *be);
}

}  // namespace

#endif  // BEERS_CHECK_BEERS_OBJECT_LP_TEST_SUPPORT_HPP
