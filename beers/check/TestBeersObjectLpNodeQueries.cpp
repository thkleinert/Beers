// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// An LP on its own solver object (BeersObjectLp): the queries the node LP
// (LpRelaxation) uses, against a raw Highs.
#include "BeersObjectLpTestSupport.hpp"

// ---- The queries the node LP (LpRelaxation) uses ---------------------


TEST_CASE("LpIfaceLiveSolveState", "[lp_iface]") {
  std::unique_ptr<BeersTestLp> be = makeEntryLp(BeersTestEntry::kOptimizeLp);
  LpSolveResult state;
  // Nothing loaded (HiGHS's HighsInfo::valid is uninitialised until the
  // first load; the LP must not read it), then loaded and unsolved:
  // no current information either way.
  REQUIRE(be->currentSolveState(state) == LpReturn::kWarning);
  REQUIRE(state.status == LpStatus::kNotSolved);
  REQUIRE(be->loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
  REQUIRE(be->currentSolveState(state) == LpReturn::kWarning);
  REQUIRE(state.status == LpStatus::kNotSolved);
  LpSolveResult result;
  be->solve(LpSolveRequest(), result);
  REQUIRE(result.status == LpStatus::kOptimal);
  REQUIRE(be->currentSolveState(state) == LpReturn::kOk);
  REQUIRE(state.status == result.status);
  REQUIRE(state.native_status == result.native_status);
  REQUIRE(state.objective == result.objective);
  REQUIRE(state.basis_valid == result.basis_valid);
  REQUIRE(state.primal_status == result.primal_status);
  REQUIRE(state.dual_status == result.dual_status);
  REQUIRE(state.max_primal_infeasibility == result.max_primal_infeasibility);
  REQUIRE(state.max_dual_infeasibility == result.max_dual_infeasibility);
  REQUIRE(state.simplex_iterations == result.simplex_iterations);
  REQUIRE(state.work == 0.0);
  // Basis statuses one by one equal the copied basis.
  LpBasis basis;
  be->getBasis(basis);
  for (LpIndex j = 0; j < be->numCols(); j++)
    REQUIRE(be->colBasisStatus(j) == basis.col_status[j]);
  for (LpIndex i = 0; i < be->numRows(); i++)
    REQUIRE(be->rowBasisStatus(i) == basis.row_status[i]);
  // The duals' tolerance is the option.
  REQUIRE(be->dualFeasibilityTolerance() ==
          be->highs().getOptions().dual_feasibility_tolerance);
  // An edit invalidates the live state (HiGHS: model status and info), not
  // the snapshot.
  const double lower = 0.0, upper = 1.0;
  REQUIRE(be->changeColBoundsRange(0, 0, &lower, &upper) == LpReturn::kOk);
  REQUIRE(be->currentSolveState(state) == LpReturn::kWarning);
  REQUIRE(state.status == LpStatus::kNotSolved);
  REQUIRE(!state.basis_valid);
  REQUIRE(be->lastResult().status == LpStatus::kOptimal);
}

TEST_CASE("LpIfaceMutableSolution", "[lp_iface]") {
  std::unique_ptr<BeersTestLp> be = makeEntryLp(BeersTestEntry::kRun);
  REQUIRE(be->loadModel(toModel(ifaceAvgasLp())) == LpReturn::kOk);
  LpSolveResult result;
  be->solve(LpSolveRequest(), result);
  REQUIRE(&be->mutableColValues() == &be->colValues());
  REQUIRE(&be->mutableColDuals() == &be->colDuals());
  const double x0 = be->colValues()[0];
  be->mutableColValues()[0] = x0 + 1.0;
  be->mutableColDuals()[1] = 42.0;
  REQUIRE(be->colValues()[0] == x0 + 1.0);
  REQUIRE(be->colDuals()[1] == 42.0);
  REQUIRE(be->highs().getSolution().col_value[0] == x0 + 1.0);
  // The next solve replaces the edited values.
  be->solve(LpSolveRequest(), result);
  REQUIRE(be->colValues()[0] == x0);
}

TEST_CASE("LpIfaceDenseTableau", "[lp_iface]") {
  {
    std::unique_ptr<BeersTestLp> be =
        makeEntryLp(BeersTestEntry::kOptimizeLp);
    REQUIRE(be->loadModel(toModel(ifaceAvgasLp())) == LpReturn::kOk);
    LpSolveResult result;
    be->solve(LpSolveRequest(), result);
    REQUIRE(be->hasFactorization());
    Highs& h = be->highs();
    const LpIndex num_col = be->numCols();
    const LpIndex num_row = be->numRows();
    std::vector<double> binv(num_row), raw_binv(num_row);
    std::vector<double> row(num_col), raw_row(num_col);
    std::vector<double> base_binv(num_row), base_row(num_col);
    LpSparseVector sparse_binv, sparse_row;
    for (LpIndex p = 0; p < num_row; p++) {
      REQUIRE(be->basisInverseRowDense(p, binv.data()) == LpReturn::kOk);
      REQUIRE(h.getBasisInverseRow(p, raw_binv.data()) == HighsStatus::kOk);
      REQUIRE(binv == raw_binv);
      for (int pass = 0; pass < 2; pass++) {
        const double* pass_binv = pass == 0 ? nullptr : binv.data();
        REQUIRE(be->tableauRowDense(p, row.data(), pass_binv) ==
                LpReturn::kOk);
        REQUIRE(h.getReducedRow(p, raw_row.data(), nullptr, nullptr,
                                pass_binv) == HighsStatus::kOk);
        REQUIRE(row == raw_row);
      }
      // The sparse forms hold the dense values.
      REQUIRE(be->basisInverseRow(p, sparse_binv) == LpReturn::kOk);
      REQUIRE(be->basisInverseRowDense(p, base_binv.data()) == LpReturn::kOk);
      REQUIRE(base_binv == sparse_binv.array);
      REQUIRE(be->tableauRow(p, sparse_row) == LpReturn::kOk);
      REQUIRE(be->tableauRowDense(p, base_row.data()) == LpReturn::kOk);
      REQUIRE(base_row == sparse_row.array);
    }
    REQUIRE(be->basisInverseRowDense(0, nullptr) == LpReturn::kError);
    REQUIRE(be->tableauRowDense(0, nullptr) == LpReturn::kError);
  }
}

TEST_CASE("LpIfaceSettingsIterationLimit", "[lp_iface]") {
  BeersTestLp be;
  const BeersOptions& options = be.highs().getOptions();
  const HighsInt default_limit = options.simplex_iteration_limit;
  LpSettings settings;
  REQUIRE(be.configure(settings) == LpReturn::kOk);  // leave alone
  REQUIRE(options.simplex_iteration_limit == default_limit);
  settings.iteration_limit = 5;
  REQUIRE(be.configure(settings) == LpReturn::kOk);
  REQUIRE(options.simplex_iteration_limit == 5);
  settings.iteration_limit = kLpCountInf;
  REQUIRE(be.configure(settings) == LpReturn::kOk);
  REQUIRE(options.simplex_iteration_limit == kHighsIInf);
  // A simplex request writes the strategy only when it differs, and
  // restores it either way.
  REQUIRE(be.loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
  const HighsInt strategy = options.simplex_strategy;
  REQUIRE(strategy == kSimplexStrategyDual);
  LpSolveRequest request;
  LpSolveResult result;
  request.method = LpMethod::kDualSimplex;
  be.solve(request, result);
  REQUIRE(result.status == LpStatus::kOptimal);
  REQUIRE(options.simplex_strategy == strategy);
  request.method = LpMethod::kPrimalSimplex;
  request.start = LpStart::kCold;
  be.solve(request, result);
  REQUIRE(result.status == LpStatus::kOptimal);
  REQUIRE(options.simplex_strategy == strategy);
}

TEST_CASE("LpIfaceHighsSetup", "[lp_iface]") {
  BeersTestLp be;
  const BeersOptions& options = be.highs().getOptions();
  REQUIRE(be.setHighsOptionValue("simplex_update_limit", HighsInt{123}) ==
          HighsStatus::kOk);
  REQUIRE(options.simplex_update_limit == 123);
  REQUIRE(be.setHighsOptionValue(
              "primal_simplex_bound_perturbation_multiplier", 0.0) ==
          HighsStatus::kOk);
  REQUIRE(options.primal_simplex_bound_perturbation_multiplier == 0.0);
  REQUIRE(be.setHighsOptionValue("parallel", kHighsOffString) ==
          HighsStatus::kOk);
  REQUIRE(options.parallel == kHighsOffString);
  REQUIRE(be.setHighsOptionValue("parallel", std::string(kHighsOnString)) ==
          HighsStatus::kOk);
  REQUIRE(options.parallel == kHighsOnString);
  // infinite_bound is the interface's threshold: refused, unchanged.
  REQUIRE(be.setHighsOptionValue("infinite_bound", 1e10) ==
          HighsStatus::kError);
  REQUIRE(options.infinite_bound == kLpInfiniteBound);
  // The barrier solver kBarrier selects.
  be.setBarrierSolver(kIpxString);
  LpSettings settings;
  settings.method = LpMethod::kBarrier;
  REQUIRE(be.configure(settings) == LpReturn::kOk);
  REQUIRE(options.solver == kIpxString);
  // A private profiling target makes the kOptimizeLp entry usable.
  ensureScheduler();
  HighsProfiling profiling;
  BeersTestLp lp;
  lp.setRunEntry(false);
  lp.initializeSingleThreadedProfiling(&profiling);
  REQUIRE(lp.loadModel(toModel(ifaceAvgasLp())) == LpReturn::kOk);
  LpSolveResult result;
  REQUIRE(lp.solve(LpSolveRequest(), result) == LpReturn::kOk);
  REQUIRE(result.status == LpStatus::kOptimal);
}

TEST_CASE("LpIfaceSettingsParallel", "[lp_iface]") {
  BeersTestLp be;
  const BeersOptions& options = be.highs().getOptions();
  const std::string initial = options.parallel;
  LpSettings settings;
  REQUIRE(be.configure(settings) == LpReturn::kOk);  // leave alone
  REQUIRE(options.parallel == initial);
  settings.parallel = LpToggle::kOff;
  REQUIRE(be.configure(settings) == LpReturn::kOk);
  REQUIRE(options.parallel == kHighsOffString);
  settings.parallel = LpToggle::kOn;
  REQUIRE(be.configure(settings) == LpReturn::kOk);
  REQUIRE(options.parallel == kHighsOnString);
}

TEST_CASE("LpIfaceEmptyModelStatus", "[lp_iface]") {
  // No columns: every row activity is 0, so the rows' bounds decide.
  for (int infeasible = 0; infeasible < 2; infeasible++) {
    BeersTestLp be;
    LpModel model;
    model.num_col = 0;
    model.num_row = 1;
    model.row_lower = {infeasible ? 1.0 : -1.0};
    model.row_upper = {2.0};
    model.a_start = {0};
    REQUIRE(be.loadModel(model) == LpReturn::kOk);
    LpSolveResult result;
    be.solve(LpSolveRequest(), result);
    REQUIRE(be.highs().getModelStatus() == HighsModelStatus::kModelEmpty);
    REQUIRE(result.status ==
            (infeasible ? LpStatus::kInfeasible : LpStatus::kOptimal));
  }
}
