#include "HCheckConfig.h"
#include "Beers.h"
#include "SpecialLps.h"
#include "catch.hpp"

const bool dev_run = false;

void solve(Beers& beers, std::string presolve, std::string solver,
           const BeersModelStatus require_model_status,
           const double require_optimal_objective = 0,
           const double require_iteration_count = -1) {
  SpecialLps special_lps;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  if (dev_run)
    REQUIRE(beers.setOptionValue("log_dev_level", kBeersLogDevLevelDetailed) ==
            BeersStatus::kOk);
  if (dev_run)
    printf("\n*****\nSolving with presolve = %s amd solver = %s\n",
           presolve.c_str(), solver.c_str());
  const BeersInfo& info = beers.getInfo();

  REQUIRE(beers.setOptionValue("solver", solver) == BeersStatus::kOk);

  REQUIRE(beers.setOptionValue("presolve", presolve) == BeersStatus::kOk);

  REQUIRE(beers.clearSolver() == BeersStatus::kOk);

  REQUIRE(beers.run() == BeersStatus::kOk);

  if (dev_run)
    printf("Solved %s with presolve: status = %s\n",
           beers.getLp().model_name_.c_str(),
           beers.modelStatusToString(beers.getModelStatus()).c_str());
  REQUIRE(beers.getModelStatus() == require_model_status);

  if (require_model_status == BeersModelStatus::kOptimal) {
    REQUIRE(special_lps.objectiveOk(info.objective_function_value,
                                    require_optimal_objective, dev_run));
  }
  if (require_iteration_count >= 0) {
    BeersInt iteration_count;
    if (solver == "simplex") {
      iteration_count = beers.getInfo().simplex_iteration_count;
    } else {
      iteration_count = beers.getInfo().ipm_iteration_count;
    }
    REQUIRE(iteration_count == require_iteration_count);
  }
  REQUIRE(beers.resetOptions() == BeersStatus::kOk);
  beers.setOptionValue("output_flag", dev_run);

  beers.resetGlobalScheduler(true);
}

void distillation(Beers& beers) {
  SpecialLps special_lps;
  special_lps.reportLpName("distillation", dev_run);
  // This LP is not primal feasible at the origin
  BeersLp lp;
  BeersModelStatus require_model_status;
  double optimal_objective;
  special_lps.distillationLp(lp, require_model_status, optimal_objective);
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
  // Presolve doesn't reduce the LP
  solve(beers, "on", "simplex", require_model_status, optimal_objective);
  solve(beers, "on", "ipm", require_model_status, optimal_objective);
}

void issue272(Beers& beers) {
  SpecialLps special_lps;
  special_lps.reportIssue(272, dev_run);
  // This is the FuOR MIP that presolve failed to handle as a maximization
  BeersLp lp;
  BeersModelStatus require_model_status;
  double optimal_objective;
  special_lps.issue272Lp(lp, require_model_status, optimal_objective);
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
  // Presolve reduces to empty, so no need to test presolve+IPX
  solve(beers, "on", "simplex", require_model_status, optimal_objective);
  solve(beers, "off", "simplex", require_model_status, optimal_objective);
  solve(beers, "on", "ipm", require_model_status, optimal_objective);
  solve(beers, "off", "ipm", require_model_status, optimal_objective);
}

void issue280(Beers& beers) {
  SpecialLps special_lps;
  special_lps.reportIssue(280, dev_run);
  BeersLp lp;
  BeersModelStatus require_model_status;
  double optimal_objective;
  special_lps.issue280Lp(lp, require_model_status, optimal_objective);
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
  // Presolve reduces to empty, so no need to test presolve+IPX
  solve(beers, "on", "simplex", require_model_status, optimal_objective);
  solve(beers, "off", "simplex", require_model_status, optimal_objective);
  special_lps.reportSolution(beers, dev_run);
  solve(beers, "off", "ipm", require_model_status, optimal_objective);
}

void issue282(Beers& beers) {
  SpecialLps special_lps;
  special_lps.reportIssue(282, dev_run);
  // This is an easy problem from mckib2 on which presolve+simplex
  // failed to give the correct objective
  BeersLp lp;
  BeersModelStatus require_model_status;
  double optimal_objective;
  special_lps.issue282Lp(lp, require_model_status, optimal_objective);
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
  // Presolve reduces to empty, so no real need to test presolve+IPX
  solve(beers, "on", "simplex", require_model_status, optimal_objective);
  solve(beers, "off", "simplex", require_model_status, optimal_objective);
  solve(beers, "on", "ipm", require_model_status, optimal_objective);
  solve(beers, "off", "ipm", require_model_status, optimal_objective);
}

void issue285(Beers& beers) {
  SpecialLps special_lps;
  special_lps.reportIssue(285, dev_run);
  // This is an infeasible LP for which HiGHS segfaulted after "Problem
  // status detected on presolve: Infeasible"
  BeersLp lp;
  BeersModelStatus require_model_status;
  special_lps.issue285Lp(lp, require_model_status);
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
  // Presolve identifies infeasibility, so no need to test presolve+IPX
  solve(beers, "on", "simplex", require_model_status);
  solve(beers, "off", "simplex", require_model_status);
  solve(beers, "on", "ipm", require_model_status);
  solve(beers, "off", "ipm", require_model_status);
}

void issue295(Beers& beers) {
  SpecialLps special_lps;
  special_lps.reportIssue(295, dev_run);
  // Simplex solver (without presolve) gets a correct solution, IPX
  // (without presolve) reported the correct objective function value
  // but an inconsistent solution. Both simplex and IPX reported an
  // error when presolve is on.
  //
  // The bug in presolve was due to relying on size to get the number
  // of nonzeros. Correct interpretations of IPX inconsistent solution
  // was added
  BeersLp lp;
  BeersModelStatus require_model_status;
  double optimal_objective;
  special_lps.issue295Lp(lp, require_model_status, optimal_objective);
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
  solve(beers, "on", "simplex", require_model_status, optimal_objective);
  solve(beers, "off", "simplex", require_model_status, optimal_objective);
  solve(beers, "on", "ipm", require_model_status, optimal_objective);
  solve(beers, "off", "ipm", require_model_status, optimal_objective);
}

void issue306(Beers& beers) {
  SpecialLps special_lps;
  special_lps.reportIssue(306, dev_run);
  // This is test6690 from mckib2 that gave a small inconsistency in
  // a bound after presolve, causing an error in IPX
  //
  // Resulted in the introduction of cleanBounds after presolve
  BeersLp lp;
  BeersModelStatus require_model_status;
  double optimal_objective;
  special_lps.issue306Lp(lp, require_model_status, optimal_objective);
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
  solve(beers, "on", "simplex", require_model_status, optimal_objective);
  solve(beers, "off", "simplex", require_model_status, optimal_objective);
  solve(beers, "on", "ipm", require_model_status, optimal_objective);
  solve(beers, "off", "ipm", require_model_status, optimal_objective);
}

void issue316(Beers& beers) {
  SpecialLps special_lps;
  special_lps.reportIssue(316, dev_run);
  // This is a test problem from matbesancon where maximization failed
  //
  // Resulted in fixes being added to unconstrained LP solver
  bool bool_status;
  const BeersModelStatus require_model_status = BeersModelStatus::kOptimal;
  const double min_optimal_objective = -6;
  const double max_optimal_objective = 12;
  REQUIRE(beers.clearModel() == BeersStatus::kOk);

  bool_status = beers.addCol(2, -3, 6, 0, NULL, NULL) == BeersStatus::kOk;
  REQUIRE(bool_status);

  // Presolve reduces to empty
  solve(beers, "on", "simplex", require_model_status, min_optimal_objective);
  solve(beers, "off", "simplex", require_model_status, min_optimal_objective);

  bool_status =
      beers.changeObjectiveSense(ObjSense::kMaximize) == BeersStatus::kOk;
  REQUIRE(bool_status);

  solve(beers, "on", "simplex", require_model_status, max_optimal_objective);
  solve(beers, "off", "simplex", require_model_status, max_optimal_objective);
}

void issue425(Beers& beers) {
  SpecialLps special_lps;
  special_lps.reportIssue(425, dev_run);
  // This is issue425 from mckib2 for which presolve failed to identify
  // infeasibility
  BeersLp lp;
  BeersModelStatus require_model_status;
  special_lps.issue425Lp(lp, require_model_status);
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
  solve(beers, "on", "simplex", require_model_status, 0, -1);
  solve(beers, "off", "simplex", require_model_status, 0, 3);
  solve(beers, "off", "ipx", require_model_status, 0, 4);
}

void issue669(Beers& beers) {
  SpecialLps special_lps;
  special_lps.reportIssue(669, dev_run);
  // This is issue669 from chrhansk for which presolve gets into a
  // mess with zero coefficients
  BeersLp lp;
  BeersModelStatus require_model_status;
  special_lps.issue669Lp(lp, require_model_status);

  const bool issue669a = false;
  if (issue669a) {
    // Expose issue 669a.
    //
    // Forgetting that lp.a_matrix_.start_ has initial size of 1, I pushed
    // lp.num_col_+1 zeros onto it, giving it size lp.num_col_+2. This
    // triggers an assert in HPresolve.cpp:1946
    //
    // Push the additional 0 now
    lp.a_matrix_.start_.push_back(0);
  }
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
  if (!issue669a) {
    // Complete the LP as in issue 669
    beers.changeColBounds(0, -0.266667, 0.266667);
    beers.changeColBounds(1, -0.266667, 0.266667);
    beers.changeColBounds(2, -0.266667, 0.266667);
    beers.changeColBounds(3, -0.266667, 0.266667);
    beers.changeColBounds(4, -0.266667, 0.266667);
    beers.changeColBounds(5, -0.266667, 0.266667);
    beers.changeColBounds(6, -0.266667, 0.266667);
    beers.changeColBounds(7, -0.266667, 0.266667);
    beers.changeColBounds(8, -0.266667, 0.266667);
    beers.changeColBounds(9, 0.000000, inf);
    beers.changeColBounds(10, 0.000000, inf);
    beers.changeColBounds(11, 0.000000, inf);
    beers.changeColBounds(12, 0.000000, inf);
    beers.changeColBounds(13, 0.000000, inf);
    beers.changeColBounds(14, 0.000000, inf);
    beers.changeColBounds(15, 0.000000, inf);
    beers.changeColBounds(16, 0.000000, inf);
    beers.changeColBounds(17, 0.000000, inf);
    beers.changeColBounds(18, 0.000000, inf);
    beers.changeColBounds(19, 0.000000, inf);
    beers.changeColBounds(20, 0.000000, inf);
    beers.changeColBounds(21, 0.000000, inf);
    beers.changeColBounds(22, 0.000000, inf);
    beers.changeColBounds(23, 0.000000, inf);
    beers.changeColBounds(24, 0.000000, inf);
    beers.changeColBounds(25, 0.000000, inf);
    beers.changeColBounds(26, 0.000000, inf);
    beers.changeRowBounds(0, 0.000000, 0.000000);
    beers.changeRowBounds(1, -948.210000, -948.210000);
    beers.changeRowBounds(2, 0.000000, 0.000000);
    beers.changeRowBounds(3, 0.000000, 0.000000);
    beers.changeRowBounds(4, 44.792000, 44.792000);
    beers.changeRowBounds(5, 0.000000, 0.000000);
    beers.changeRowBounds(6, 0.000000, 0.000000);
    beers.changeRowBounds(7, -42.684000, -42.684000);
    beers.changeRowBounds(8, 0.000000, 0.000000);

    beers.changeCoeff(0, 0, 0.000000);
    beers.changeCoeff(1, 0, 0.000000);
    beers.changeCoeff(2, 0, 0.000000);
    beers.changeCoeff(3, 0, -0.006089);
    beers.changeCoeff(6, 0, 0.000000);
    beers.changeCoeff(0, 1, 0.000000);
    beers.changeCoeff(1, 1, 0.000000);
    beers.changeCoeff(2, 1, 0.000000);
    beers.changeCoeff(4, 1, -0.006089);
    beers.changeCoeff(7, 1, 0.000000);
    beers.changeCoeff(0, 2, 0.000000);
    beers.changeCoeff(1, 2, 0.000000);
    beers.changeCoeff(2, 2, 0.000000);
    beers.changeCoeff(5, 2, -0.006089);
    beers.changeCoeff(8, 2, 0.000000);
    beers.changeCoeff(0, 3, -1886.000000);
    beers.changeCoeff(1, 3, 0.000000);
    beers.changeCoeff(2, 3, 0.000000);
    beers.changeCoeff(3, 3, 44.292000);
    beers.changeCoeff(6, 3, -42.362000);
    beers.changeCoeff(0, 4, 0.000000);
    beers.changeCoeff(1, 4, -1886.000000);
    beers.changeCoeff(2, 4, 0.000000);
    beers.changeCoeff(4, 4, 44.292000);
    beers.changeCoeff(7, 4, -42.362000);
    beers.changeCoeff(0, 5, 0.000000);
    beers.changeCoeff(1, 5, 0.000000);
    beers.changeCoeff(2, 5, -1886.000000);
    beers.changeCoeff(5, 5, 44.292000);
    beers.changeCoeff(8, 5, -42.362000);
    beers.changeCoeff(0, 6, 42.362000);
    beers.changeCoeff(1, 6, 0.000000);
    beers.changeCoeff(2, 6, 0.000000);
    beers.changeCoeff(3, 6, -2.001100);
    beers.changeCoeff(6, 6, 2.070500);
    beers.changeCoeff(0, 7, 0.000000);
    beers.changeCoeff(1, 7, 42.362000);
    beers.changeCoeff(2, 7, 0.000000);
    beers.changeCoeff(4, 7, -2.001100);
    beers.changeCoeff(7, 7, 2.070500);
    beers.changeCoeff(0, 8, 0.000000);
    beers.changeCoeff(1, 8, 0.000000);
    beers.changeCoeff(2, 8, 42.362000);
    beers.changeCoeff(5, 8, -2.001100);
    beers.changeCoeff(8, 8, 2.070500);
    beers.changeCoeff(0, 9, 1.000000);
    beers.changeCoeff(1, 10, 1.000000);
    beers.changeCoeff(2, 11, 1.000000);
    beers.changeCoeff(3, 12, 1.000000);
    beers.changeCoeff(4, 13, 1.000000);
    beers.changeCoeff(5, 14, 1.000000);
    beers.changeCoeff(6, 15, 1.000000);
    beers.changeCoeff(7, 16, 1.000000);
    beers.changeCoeff(8, 17, 1.000000);
    beers.changeCoeff(0, 18, -1.000000);
    beers.changeCoeff(1, 19, -1.000000);
    beers.changeCoeff(2, 20, -1.000000);
    beers.changeCoeff(3, 21, -1.000000);
    beers.changeCoeff(4, 22, -1.000000);
    beers.changeCoeff(5, 23, -1.000000);
    beers.changeCoeff(6, 24, -1.000000);
    beers.changeCoeff(7, 25, -1.000000);
    beers.changeCoeff(8, 26, -1.000000);

    beers.changeColCost(0, 0.000000);
    beers.changeColCost(1, 0.000000);
    beers.changeColCost(2, 0.000000);
    beers.changeColCost(3, 0.000000);
    beers.changeColCost(4, 0.000000);
    beers.changeColCost(5, 0.000000);
    beers.changeColCost(6, 0.000000);
    beers.changeColCost(7, 0.000000);
    beers.changeColCost(8, 0.000000);
    beers.changeColCost(9, 10.000000);
    beers.changeColCost(10, 10.000000);
    beers.changeColCost(11, 10.000000);
    beers.changeColCost(12, 10.000000);
    beers.changeColCost(13, 10.000000);
    beers.changeColCost(14, 10.000000);
    beers.changeColCost(15, 10.000000);
    beers.changeColCost(16, 10.000000);
    beers.changeColCost(17, 10.000000);
    beers.changeColCost(18, 10.000000);
    beers.changeColCost(19, 10.000000);
    beers.changeColCost(20, 10.000000);
    beers.changeColCost(21, 10.000000);
    beers.changeColCost(22, 10.000000);
    beers.changeColCost(23, 10.000000);
    beers.changeColCost(24, 10.000000);
    beers.changeColCost(25, 10.000000);
    beers.changeColCost(26, 10.000000);
  }
  const double require_optimal_objective = 4.9726034324e+03;
  solve(beers, "on", "simplex", require_model_status,
        require_optimal_objective);
}

void mpsGalenet(Beers& beers) {
  SpecialLps special_lps;
  special_lps.reportLpName("mpsGalenet", dev_run);
  const BeersModelStatus require_model_status = BeersModelStatus::kInfeasible;

  std::string model = "galenet";
  std::string model_file;
  model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".mps";
  REQUIRE(beers.readModel(model_file) == BeersStatus::kOk);

  solve(beers, "on", "simplex", require_model_status);
  solve(beers, "off", "simplex", require_model_status);
  solve(beers, "on", "ipm", require_model_status);
  solve(beers, "off", "ipm", require_model_status);
}

void primalDualInfeasible1(Beers& beers) {
  SpecialLps special_lps;
  special_lps.reportLpName("primalDualInfeasible1", dev_run);
  // This LP is both primal and dual infeasible - from Wikipedia
  //
  // IPX fails to identify primal infeasibility
  BeersLp lp;
  BeersModelStatus require_model_status;
  special_lps.primalDualInfeasible1Lp(lp, require_model_status);
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
  // Presolve doesn't reduce the LP, but does identify primal infeasibility
  solve(beers, "on", "simplex", BeersModelStatus::kInfeasible);
  solve(beers, "off", "simplex", require_model_status);
  // solve(highs, "off", "ipm", require_model_status);
}

void primalDualInfeasible2(Beers& beers) {
  SpecialLps special_lps;
  special_lps.reportLpName("primalDualInfeasible2", dev_run);
  // This LP is both primal and dual infeasible - scip-lpi4.mps from SCIP LPI
  // unit test (test4). IPX fails to identify primal infeasibility
  BeersLp lp;
  BeersModelStatus require_model_status;
  special_lps.primalDualInfeasible2Lp(lp, require_model_status);
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
  // Presolve doesn't reduce the LP, but does identify primal infeasibility
  solve(beers, "on", "simplex", BeersModelStatus::kInfeasible);
  // ERROR without presolve because primal simplex solver not available
  //  solve(highs, "off", "simplex", require_model_status);
  //  solve(highs, "on", "ipm", require_model_status);
}

void primalDualInfeasible3(Beers& beers) {
  SpecialLps special_lps;
  special_lps.reportLpName("primalDualInfeasible3", dev_run);
  // This LP is both primal and dual infeasible, but looks primal
  // unbounded. An example of why simple primal unboundedness can't be
  // claimed
  BeersLp lp;
  BeersModelStatus require_model_status;
  special_lps.primalDualInfeasible3Lp(lp, require_model_status);
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
  // Presolve doesn't reduce the LP, but does identify primal infeasibility
  solve(beers, "on", "simplex", require_model_status);
  solve(beers, "off", "simplex", require_model_status);
  // solve(highs, "off", "ipm", require_model_status);
}

void mpsUnbounded(Beers& beers) {
  SpecialLps special_lps;
  special_lps.reportLpName("mpsUnbounded", dev_run);
  // As a maximization, adlittle is unbounded, but a bug in hsol [due
  // to jumping to phase 2 if optimal in phase 1 after clean-up
  // yielded no dual infeasiblities despite the phase 1 objective
  // being negative] resulted in the problem being declared infeasible
  //
  // Resulted in fixes being added to hsol dual
  const BeersModelStatus require_model_status = BeersModelStatus::kUnbounded;

  // Unit test fails for IPX with adlittle solved as maximization
  std::string model = "adlittle";
  std::string model_file;
  model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".mps";
  REQUIRE(beers.readModel(model_file) == BeersStatus::kOk);

  REQUIRE(beers.changeObjectiveSense(ObjSense::kMaximize) == BeersStatus::kOk);

  solve(beers, "on", "simplex", require_model_status);
  solve(beers, "off", "simplex", require_model_status);
  //  solve(highs, "on", "ipm", require_model_status);
  //  solve(highs, "off", "ipm", require_model_status);
}

void mpsGas11(Beers& beers) {
  SpecialLps special_lps;
  special_lps.reportLpName("mpsGas11", dev_run);
  // Lots of trouble is caused by gas11
  const BeersModelStatus require_model_status = BeersModelStatus::kUnbounded;

  std::string model = "gas11";
  std::string model_file;
  model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".mps";
  REQUIRE(beers.readModel(model_file) == BeersStatus::kWarning);

  solve(beers, "on", "simplex", require_model_status);
  solve(beers, "off", "simplex", require_model_status);
  solve(beers, "on", "ipm", require_model_status);
  solve(beers, "off", "ipm", require_model_status);
}

void almostNotUnbounded(Beers& beers) {
  SpecialLps special_lps;
  special_lps.reportLpName("almostNotUnbounded", dev_run);
  // This problem tests how well HiGHS handles
  // near-unboundedness. None of the LPs is reduced by presolve
  //
  // No
  BeersLp lp;
  const BeersModelStatus require_model_status0 = BeersModelStatus::kUnbounded;
  const BeersModelStatus require_model_status1 = BeersModelStatus::kOptimal;
  const BeersModelStatus require_model_status2 = BeersModelStatus::kOptimal;
  const double optimal_objective1 = -1;
  const double optimal_objective2 = -3;

  // With epsilon = 1e-7 hsol declares optimality as the primal
  // infeasibility in phase 2 that would lead to unboundedness is
  // sufficiently small
  //
  // With epsilon = 1e-6 hsol goes to phase 2 before detecting
  // unboundedness, because the problem with perturbed costs is dual
  // feasible.
  //
  // With epsilon = 1e-5 hsol identifies unboundedness in phase 1
  // because the problem with perturbed costs is not dual feasible.
  double epsilon = 1e-6;
  lp.num_col_ = 2;
  lp.num_row_ = 3;
  lp.col_cost_ = {-1, 1 - epsilon};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {inf, inf};
  lp.row_lower_ = {-1 + epsilon, -1, 3};
  lp.row_upper_ = {inf, inf, inf};
  lp.a_matrix_.start_ = {0, 3, 6};
  lp.a_matrix_.index_ = {0, 1, 2, 0, 1, 2};
  lp.a_matrix_.value_ = {1 + epsilon, -1, 1, -1, 1, 1};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  // LP is feasible on [1+alpha, alpha] with objective
  // -1-epsilon*alpha so unbounded

  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
  //  REQUIRE(highs.writeModel("epsilon_unbounded.mps") ==
  //  BeersStatus::WARNING);
  solve(beers, "off", "simplex", require_model_status0);
  solve(beers, "off", "ipx", require_model_status0);

  // LP is feasible on [1+alpha, alpha] with objective -1 so optimal,
  // but has open set of optimal solutions
  lp.col_cost_ = {-1, 1};
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);

  solve(beers, "off", "simplex", require_model_status1, optimal_objective1);
  special_lps.reportSolution(beers, dev_run);
  solve(beers, "off", "ipm", require_model_status1, optimal_objective1);

  // LP has bounded feasible region with optimal solution
  // [1+2/epsilon, 2/epsilon] and objective
  // value -3
  lp.col_cost_[1] = 1 - epsilon;
  lp.row_lower_[0] = -1 - epsilon;
  lp.a_matrix_.value_[0] = 1 - epsilon;
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);

  solve(beers, "off", "simplex", require_model_status2, optimal_objective2);
  special_lps.reportSolution(beers, dev_run);
  solve(beers, "off", "ipm", require_model_status2, optimal_objective2);
}

void singularStartingBasis(Beers& beers) {
  SpecialLps special_lps;
  special_lps.reportLpName("singularStartingBasis", dev_run);
  // This problem tests how well HiGHS handles a singular initial
  // basis
  BeersLp lp;
  const BeersModelStatus require_model_status = BeersModelStatus::kOptimal;
  const double optimal_objective = -3;

  lp.num_col_ = 3;
  lp.num_row_ = 2;
  lp.col_cost_ = {-3, -2, -1};
  lp.col_lower_ = {0, 0, 0};
  lp.col_upper_ = {inf, inf, inf};
  lp.row_lower_ = {-inf, -inf};
  lp.row_upper_ = {3, 2};
  lp.a_matrix_.start_ = {0, 2, 4, 6};
  lp.a_matrix_.index_ = {0, 1, 0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 2, 2, 4, 1, 3};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;

  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);

  if (dev_run) {
    REQUIRE(beers.setOptionValue("log_dev_level", kBeersLogDevLevelDetailed) ==
            BeersStatus::kOk);
  }

  REQUIRE(beers.setOptionValue("beers_debug_level", 3) == BeersStatus::kOk);

  BeersBasis basis;
  basis.col_status.resize(lp.num_col_);
  basis.row_status.resize(lp.num_row_);
  basis.col_status[0] = BeersBasisStatus::kBasic;
  basis.col_status[1] = BeersBasisStatus::kBasic;
  basis.col_status[2] = BeersBasisStatus::kLower;
  basis.row_status[0] = BeersBasisStatus::kUpper;
  basis.row_status[1] = BeersBasisStatus::kUpper;
  basis.valid = true;

  REQUIRE(beers.setBasis(basis) == BeersStatus::kOk);

  REQUIRE(beers.run() == BeersStatus::kOk);

  const BeersInfo& info = beers.getInfo();

  REQUIRE(beers.getModelStatus() == require_model_status);

  if (require_model_status == BeersModelStatus::kOptimal)
    REQUIRE(special_lps.objectiveOk(info.objective_function_value,
                                    optimal_objective, dev_run));

  REQUIRE(beers.resetOptions() == BeersStatus::kOk);
  beers.setOptionValue("output_flag", dev_run);

  special_lps.reportSolution(beers, dev_run);

  beers.resetGlobalScheduler(true);
}

void unconstrained(Beers& beers) {
  BeersLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 0;
  lp.col_cost_ = {1, -1};
  lp.col_lower_ = {4, 2};
  lp.col_upper_ = {inf, 3};
  lp.a_matrix_.start_ = {0, 0, 0};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
  // No need to turn off presolve, since unconstrained LPs are
  // automatically solved directly
  //
  //  REQUIRE(highs.setOptionValue("presolve", "off") == BeersStatus::kOk);
  REQUIRE(beers.run() == BeersStatus::kOk);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kOptimal);
  REQUIRE(beers.getObjectiveValue() == 1);
  REQUIRE(beers.changeObjectiveSense(ObjSense::kMaximize) == BeersStatus::kOk);
  REQUIRE(beers.setBasis() == BeersStatus::kOk);
  REQUIRE(beers.run() == BeersStatus::kOk);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kUnbounded);
  REQUIRE(beers.changeColCost(0, -1) == BeersStatus::kOk);
  REQUIRE(beers.setBasis() == BeersStatus::kOk);
  REQUIRE(beers.run() == BeersStatus::kOk);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kOptimal);
  REQUIRE(beers.getObjectiveValue() == -6);
  REQUIRE(beers.changeColBounds(0, 4, 1) == BeersStatus::kOk);
  REQUIRE(beers.setBasis() == BeersStatus::kOk);
  REQUIRE(beers.run() == BeersStatus::kOk);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kInfeasible);

  beers.resetGlobalScheduler(true);
}

void smallValue(Beers& beers) {
  REQUIRE(beers.addCol(0, 0, kBeersInf, 0, nullptr, nullptr) ==
          BeersStatus::kOk);
  const BeersInt index = 0;
  const double value = 1e-9;
  REQUIRE(beers.addRow(-kBeersInf, 1, 1, &index, &value) ==
          BeersStatus::kWarning);
  REQUIRE(beers.run() == BeersStatus::kOk);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("LP-distillation", "[beers_test_special_lps]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  distillation(beers);
}

TEST_CASE("LP-272", "[beers_test_special_lps]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  issue272(beers);
}
TEST_CASE("LP-280", "[beers_test_special_lps]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  issue280(beers);
}
TEST_CASE("LP-282", "[beers_test_special_lps]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  issue282(beers);
}
TEST_CASE("LP-285", "[beers_test_special_lps]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  issue285(beers);
}

TEST_CASE("LP-295", "[beers_test_special_lps]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  issue295(beers);
}

TEST_CASE("LP-306", "[beers_test_special_lps]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  issue306(beers);
}
TEST_CASE("LP-316", "[beers_test_special_lps]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  issue316(beers);
}
TEST_CASE("LP-425", "[beers_test_special_lps]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  issue425(beers);
}
TEST_CASE("LP-669", "[beers_test_special_lps]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  issue669(beers);
}
TEST_CASE("LP-galenet", "[beers_test_special_lps]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  mpsGalenet(beers);
}
TEST_CASE("LP-primal-dual-infeasible1", "[beers_test_special_lps]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  primalDualInfeasible1(beers);
}
TEST_CASE("LP-primal-dual-infeasible2", "[beers_test_special_lps]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  primalDualInfeasible2(beers);
}
TEST_CASE("LP-primal-dual-infeasible3", "[beers_test_special_lps]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  primalDualInfeasible3(beers);
}
TEST_CASE("LP-unbounded", "[beers_test_special_lps]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  mpsUnbounded(beers);
}

// for some reason hangs on IPX with presolve off: add to doctest
TEST_CASE("LP-gas11", "[beers_test_special_lps]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  mpsGas11(beers);
}

TEST_CASE("LP-almost-not-unbounded", "[beers_test_special_lps]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  almostNotUnbounded(beers);
}
TEST_CASE("LP-singular-starting-basis", "[beers_test_special_lps]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  singularStartingBasis(beers);
}
TEST_CASE("LP-unconstrained", "[beers_test_special_lps]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  unconstrained(beers);
}

TEST_CASE("LP-small-value", "[beers_test_special_lps]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  smallValue(beers);
}
