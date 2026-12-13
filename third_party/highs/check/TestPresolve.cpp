#include "HCheckConfig.h"
#include "Beers.h"
#include "SpecialLps.h"
#include "catch.hpp"

const bool dev_run = false;

bool doubleEqual(const double v0, const double v1) {
  return std::fabs(v0 - v1) < 1e-8;
}

void presolveSolvePostsolve(const std::string& model_file,
                            const bool solve_relaxation = false);

TEST_CASE("presolve-solve-postsolve-lp", "[beers_test_presolve]") {
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/25fv47.mps";
  presolveSolvePostsolve(model_file);
}

TEST_CASE("postsolve-no-basis", "[beers_test_presolve]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/afiro.mps";
  beers.readModel(model_file);
  beers.run();
  const double objective_function_value =
      beers.getInfo().objective_function_value;
  beers.clearSolver();
  beers.presolve();
  BeersLp presolved_lp = beers.getPresolvedLp();
  Beers beers1;
  beers1.setOptionValue("output_flag", dev_run);
  if (dev_run)
    printf("presolved_lp.integrality_.size() = %d\n",
           int(presolved_lp.integrality_.size()));
  presolved_lp.integrality_.clear();
  beers1.setOptionValue("presolve", kBeersOffString);
  beers1.passModel(presolved_lp);
  beers1.run();
  BeersSolution solution = beers1.getSolution();
  BeersStatus status;
  for (BeersInt k = 0; k < 2; k++) {
    if (dev_run)
      printf(
          "Calling highs.postsolve(solution) with solution.col_value.size() = "
          "%d solution.col_dual.size() = %d\n",
          int(solution.col_value.size()), int(solution.col_dual.size()));
    status = beers.postsolve(solution);
    if (k == 0) {
      // With dual values, optimality can be identified
      REQUIRE(status == BeersStatus::kOk);
      REQUIRE(beers.getModelStatus() == BeersModelStatus::kOptimal);
    } else {
      // Without dual values, optimality can't be identified
      REQUIRE(status == BeersStatus::kWarning);
      REQUIRE(beers.getModelStatus() == BeersModelStatus::kUnknown);
    }
    REQUIRE(std::fabs(beers.getInfo().objective_function_value -
                      objective_function_value) <=
            1e-8 * std::max(1.0, std::fabs(objective_function_value)));
    // Compare the primal solution for the reduced and original problem
    BeersSolution postsolve_solution = beers.getSolution();
    const BeersInt* original_col_indices = beers.getPresolveOrigColsIndex();
    if (dev_run)
      printf(
          "Presolved model   Original model\n"
          "Col      Primal  Col      Primal\n");
    for (BeersInt iCol = 0; iCol < presolved_lp.num_col_; iCol++) {
      BeersInt original_iCol = original_col_indices[iCol];
      if (dev_run)
        printf("%3d %11.5g  %3d %11.5g\n", int(iCol), solution.col_value[iCol],
               int(original_iCol), postsolve_solution.col_value[original_iCol]);
      REQUIRE(doubleEqual(solution.col_value[iCol],
                          postsolve_solution.col_value[original_iCol]));
    }
    solution.dual_valid = false;
    solution.col_dual.clear();
    solution.row_dual.clear();
  }

  beers.resetGlobalScheduler(true);
}

TEST_CASE("presolve-solve-postsolve-mip", "[beers_test_presolve]") {
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/flugpl.mps";
  presolveSolvePostsolve(model_file);
}

TEST_CASE("presolve-solve-postsolve-relaxation", "[beers_test_presolve]") {
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/flugpl.mps";
  presolveSolvePostsolve(model_file, true);
}

TEST_CASE("presolve", "[beers_test_presolve]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);

  // Make sure that an empty LP returns kNotReduced
  const BeersModel& presolved_model = beers.getPresolvedModel();
  REQUIRE(beers.presolve() == BeersStatus::kOk);
  REQUIRE(beers.getModelPresolveStatus() == BeersPresolveStatus::kNotReduced);

  std::string model_file;
  model_file = std::string(BEERS_DIR) + "/check/instances/adlittle.mps";
  beers.readModel(model_file);
  REQUIRE(beers.presolve() == BeersStatus::kOk);
  REQUIRE(beers.getModelPresolveStatus() == BeersPresolveStatus::kReduced);
  REQUIRE(!presolved_model.isEmpty());

  model_file = std::string(BEERS_DIR) + "/check/instances/gas11.mps";
  beers.readModel(model_file);
  REQUIRE(beers.presolve() == BeersStatus::kOk);
  REQUIRE(beers.getModelPresolveStatus() ==
          BeersPresolveStatus::kUnboundedOrInfeasible);
  REQUIRE(presolved_model.isEmpty());

  BeersLp lp;
  BeersModelStatus require_model_status;
  double optimal_objective;
  SpecialLps special_lps;

  special_lps.scipLpi3Lp(lp, require_model_status);
  beers.passModel(lp);
  REQUIRE(beers.presolve() == BeersStatus::kOk);
  REQUIRE(beers.getModelPresolveStatus() == BeersPresolveStatus::kInfeasible);
  REQUIRE(beers.getModelStatus() == require_model_status);
  REQUIRE(presolved_model.isEmpty());

  special_lps.distillationLp(lp, require_model_status, optimal_objective);
  // Have to set matrix dimensions to match presolved_model.lp_
  lp.setMatrixDimensions();
  beers.passModel(lp);
  REQUIRE(beers.presolve() == BeersStatus::kOk);
  REQUIRE(lp.equalButForNames(presolved_model.lp_));
  REQUIRE(beers.getModelPresolveStatus() == BeersPresolveStatus::kNotReduced);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kNotset);
  REQUIRE(!presolved_model.isEmpty());

  special_lps.primalDualInfeasible1Lp(lp, require_model_status);
  beers.passModel(lp);
  REQUIRE(beers.presolve() == BeersStatus::kOk);
  REQUIRE(beers.getModelPresolveStatus() == BeersPresolveStatus::kInfeasible);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kInfeasible);
  REQUIRE(presolved_model.isEmpty());
}

TEST_CASE("empty-row", "[beers_test_presolve]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  BeersLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 1;
  lp.col_cost_ = {-7.0, -6.0, -5.0};
  lp.col_lower_ = {-73.0, -83.0, -94.0};
  lp.col_upper_ = {62.0, 96.0, 62.0};
  lp.row_lower_ = {-19.0};
  lp.row_upper_ = {11.0};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 0};
  // LP has empty constraint matrix so doesn't need to be presolved,
  // and shouldn't be since this would cause vacuous null pointer
  // operation in util/BeersMatrixSlice.h (see #1531)
  beers.passModel(lp);
  beers.run();
  const BeersSolution& solution = beers.getSolution();
  const BeersBasis& basis = beers.getBasis();
  REQUIRE(BeersInt(solution.row_value.size()) == lp.num_row_);
  REQUIRE(BeersInt(basis.row_status.size()) == lp.num_row_);

  beers.resetGlobalScheduler(true);
}

void presolveSolvePostsolve(const std::string& model_file,
                            const bool solve_relaxation) {
  Beers beers0;
  Beers beers1;
  beers0.setOptionValue("output_flag", dev_run);
  beers1.setOptionValue("output_flag", dev_run);
  BeersStatus return_status;
  beers0.readModel(model_file);
  beers0.setOptionValue("solve_relaxation", solve_relaxation);
  return_status = beers0.presolve();
  REQUIRE(return_status == BeersStatus::kOk);
  BeersPresolveStatus model_presolve_status = beers0.getModelPresolveStatus();
  if (model_presolve_status == BeersPresolveStatus::kTimeout) {
    if (dev_run)
      printf("Presolve timeout: return status = %d\n", (int)return_status);
  }
  BeersLp lp = beers0.getPresolvedLp();
  beers1.passModel(lp);
  beers1.setOptionValue("solve_relaxation", solve_relaxation);
  beers1.setOptionValue("presolve", kBeersOffString);
  beers1.run();
  BeersSolution solution = beers1.getSolution();
  const double objective_value = beers1.getInfo().objective_function_value;
  if (lp.isMip() && !solve_relaxation) {
    return_status = beers0.postsolve(solution);
    REQUIRE(return_status == BeersStatus::kWarning);
    BeersModelStatus model_status = beers0.getModelStatus();
    REQUIRE(model_status == BeersModelStatus::kUnknown);
    const double dl_objective_value =
        std::fabs(beers0.getInfo().objective_function_value - objective_value);
    REQUIRE(dl_objective_value < 1e-9);
    REQUIRE(beers0.getInfo().primal_solution_status == kSolutionStatusFeasible);
    double mip_feasibility_tolerance;
    beers0.getOptionValue("mip_feasibility_tolerance",
                          mip_feasibility_tolerance);
    REQUIRE(beers0.getInfo().max_integrality_violation <=
            mip_feasibility_tolerance);
  } else {
    BeersBasis basis = beers1.getBasis();
    REQUIRE(basis.valid);
    return_status = beers0.postsolve(solution, basis);
    REQUIRE(return_status == BeersStatus::kOk);
    BeersModelStatus model_status = beers0.getModelStatus();
    REQUIRE(model_status == BeersModelStatus::kOptimal);
    REQUIRE(beers0.getInfo().simplex_iteration_count <= 0);
  }

  beers1.resetGlobalScheduler(true);
}

BeersStatus zeroCostColSing() {
  BeersLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;

  lp.a_matrix_.start_.push_back(0);
  lp.a_matrix_.start_.push_back(1);
  lp.a_matrix_.start_.push_back(2);

  lp.a_matrix_.index_.push_back(0);
  lp.a_matrix_.value_.push_back(0.5);

  lp.a_matrix_.index_.push_back(0);
  lp.a_matrix_.value_.push_back(0.5);

  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);

  lp.row_lower_.push_back(0.1);
  lp.row_upper_.push_back(0.9);

  lp.col_cost_.push_back(0);
  lp.col_cost_.push_back(1);

  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  BeersStatus status = beers.passModel(lp);
  assert(status == BeersStatus::kOk);

  status = beers.run();

  beers.resetGlobalScheduler(true);

  return status;
}

// handled by doubleton equality
BeersStatus colSingDoubletonEquality() {
  BeersLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 2;

  lp.a_matrix_.format_ = MatrixFormat::kColwise;

  lp.a_matrix_.start_.push_back(0);
  lp.a_matrix_.start_.push_back(2);
  lp.a_matrix_.start_.push_back(3);
  lp.a_matrix_.start_.push_back(4);
  lp.a_matrix_.start_.push_back(5);

  lp.a_matrix_.index_.push_back(0);
  lp.a_matrix_.index_.push_back(1);
  lp.a_matrix_.index_.push_back(0);
  lp.a_matrix_.index_.push_back(1);
  lp.a_matrix_.index_.push_back(1);

  lp.a_matrix_.value_.push_back(0.5);
  lp.a_matrix_.value_.push_back(0.5);
  lp.a_matrix_.value_.push_back(1);
  lp.a_matrix_.value_.push_back(1);
  lp.a_matrix_.value_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);
  lp.col_upper_.push_back(1);

  lp.row_lower_.push_back(1);
  lp.row_upper_.push_back(1);

  lp.row_lower_.push_back(0);
  lp.row_upper_.push_back(1);

  lp.col_cost_.push_back(1);
  lp.col_cost_.push_back(2);
  lp.col_cost_.push_back(1);
  lp.col_cost_.push_back(1);

  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  BeersStatus status = beers.passModel(lp);
  assert(status == BeersStatus::kOk);

  status = beers.run();

  beers.resetGlobalScheduler(true);

  return status;
}

BeersStatus colSingDoubletonInequality() {
  BeersLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 2;

  lp.a_matrix_.format_ = MatrixFormat::kColwise;

  lp.a_matrix_.start_.push_back(0);
  lp.a_matrix_.start_.push_back(2);
  lp.a_matrix_.start_.push_back(3);
  lp.a_matrix_.start_.push_back(4);
  lp.a_matrix_.start_.push_back(5);

  lp.a_matrix_.index_.push_back(0);
  lp.a_matrix_.index_.push_back(1);
  lp.a_matrix_.index_.push_back(0);
  lp.a_matrix_.index_.push_back(1);
  lp.a_matrix_.index_.push_back(1);

  lp.a_matrix_.value_.push_back(0.5);
  lp.a_matrix_.value_.push_back(0.5);
  lp.a_matrix_.value_.push_back(1);
  lp.a_matrix_.value_.push_back(1);
  lp.a_matrix_.value_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);
  lp.col_upper_.push_back(1);

  lp.row_lower_.push_back(0);
  lp.row_upper_.push_back(1);

  lp.row_lower_.push_back(0);
  lp.row_upper_.push_back(1);

  lp.col_cost_.push_back(1);
  lp.col_cost_.push_back(2);
  lp.col_cost_.push_back(1);
  lp.col_cost_.push_back(1);

  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  BeersStatus status = beers.passModel(lp);
  assert(status == BeersStatus::kOk);

  status = beers.run();

  beers.resetGlobalScheduler(true);

  return status;
}

// handled by doubleton equality
BeersStatus twoColSingDoubletonEquality() {
  BeersLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;

  lp.a_matrix_.start_.push_back(0);
  lp.a_matrix_.start_.push_back(1);
  lp.a_matrix_.start_.push_back(2);

  lp.a_matrix_.index_.push_back(0);
  lp.a_matrix_.index_.push_back(0);

  lp.a_matrix_.value_.push_back(1);
  lp.a_matrix_.value_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);

  lp.row_lower_.push_back(1);
  lp.row_upper_.push_back(1);

  lp.col_cost_.push_back(1);
  lp.col_cost_.push_back(2);

  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  BeersStatus status = beers.passModel(lp);
  assert(status == BeersStatus::kOk);

  status = beers.run();

  beers.resetGlobalScheduler(true);

  return status;
}

// handled by special case.
BeersStatus twoColSingDoubletonInequality() {
  BeersLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;

  lp.a_matrix_.start_.push_back(0);
  lp.a_matrix_.start_.push_back(1);
  lp.a_matrix_.start_.push_back(2);

  lp.a_matrix_.index_.push_back(0);
  lp.a_matrix_.index_.push_back(0);

  lp.a_matrix_.value_.push_back(1);
  lp.a_matrix_.value_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);

  lp.col_lower_.push_back(0);
  lp.col_upper_.push_back(1);

  lp.row_lower_.push_back(0);
  lp.row_upper_.push_back(1);

  lp.col_cost_.push_back(1);
  lp.col_cost_.push_back(2);

  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  BeersStatus status = beers.passModel(lp);
  assert(status == BeersStatus::kOk);

  beers.run();
  status = beers.run();

  beers.resetGlobalScheduler(true);

  return status;
}

// No commas in test case name.
TEST_CASE("zero-cost", "[presolve-col-sing]") {
  if (dev_run) std::cout << "Presolve 1." << std::endl;
  BeersStatus status = zeroCostColSing();
  std::string str = beersStatusToString(status);
  CHECK(str == "OK");
}

TEST_CASE("col-sing-doubleton-eq", "[presolve-col-sing]") {
  if (dev_run) std::cout << "Presolve 2." << std::endl;
  BeersStatus status = colSingDoubletonEquality();
  std::string str = beersStatusToString(status);
  CHECK(str == "OK");
}

TEST_CASE("col-sing-doubleton-ineq", "[presolve-col-sing]") {
  if (dev_run) std::cout << "Presolve 3." << std::endl;
  BeersStatus status = colSingDoubletonInequality();
  std::string str = beersStatusToString(status);
  CHECK(str == "OK");
}

TEST_CASE("two-col-sing-doubleton-eq", "[presolve-col-sing]") {
  if (dev_run) std::cout << "Presolve 4." << std::endl;
  BeersStatus status = twoColSingDoubletonEquality();
  std::string str = beersStatusToString(status);
  CHECK(str == "OK");
}

TEST_CASE("two-col-sing-doubleton-ineq", "[presolve-col-sing]") {
  if (dev_run) std::cout << "Presolve 5." << std::endl;
  BeersStatus status = twoColSingDoubletonInequality();
  std::string str = beersStatusToString(status);
  REQUIRE(str == "OK");
}

// test case failing
BeersStatus issue425() {
  BeersLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 4;

  lp.a_matrix_.start_.push_back(0);
  lp.a_matrix_.start_.push_back(3);
  lp.a_matrix_.start_.push_back(5);
  lp.a_matrix_.start_.push_back(6);
  lp.a_matrix_.start_.push_back(7);

  lp.a_matrix_.index_.push_back(0);
  lp.a_matrix_.value_.push_back(1);
  lp.a_matrix_.index_.push_back(2);
  lp.a_matrix_.value_.push_back(1);
  lp.a_matrix_.index_.push_back(3);
  lp.a_matrix_.value_.push_back(1);

  lp.a_matrix_.index_.push_back(1);
  lp.a_matrix_.value_.push_back(2);
  lp.a_matrix_.index_.push_back(3);
  lp.a_matrix_.value_.push_back(1);

  lp.a_matrix_.index_.push_back(3);
  lp.a_matrix_.value_.push_back(1);

  lp.a_matrix_.index_.push_back(3);
  lp.a_matrix_.value_.push_back(1);

  lp.col_lower_.assign(lp.num_col_, 0);
  lp.col_upper_.assign(lp.num_col_, kBeersInf);

  std::vector<double> b{1, 2, 2, 4};
  lp.row_lower_ = b;
  lp.row_upper_ = b;

  lp.col_cost_.push_back(1);
  lp.col_cost_.push_back(1);
  lp.col_cost_.push_back(1);
  lp.col_cost_.push_back(2);

  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  BeersStatus status = beers.passModel(lp);
  assert(status == BeersStatus::kOk);

  status = beers.run();

  beers.resetGlobalScheduler(true);

  return status;
}

TEST_CASE("presolve-issue-425", "[beers_test_presolve]") {
  if (dev_run) {
    std::cout << std::endl;
    std::cout << "Presolve issue 425." << std::endl;
  }
  BeersStatus status = issue425();
  REQUIRE(status == BeersStatus::kOk);
}

TEST_CASE("postsolve-reduced-to-empty", "[beers_test_presolve]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  // Read MIP model "egout"
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/egout.mps";
  beers.readModel(model_file);

  // Turn into LP
  std::vector<BeersInt> vars(beers.getNumCol(), 1);
  std::vector<BeersVarType> integral(beers.getNumCol(),
                                     BeersVarType::kContinuous);
  beers.changeColsIntegrality(vars.data(), integral.data());

  // Presolve
  BeersStatus presolveStatus = beers.presolve();
  REQUIRE(presolveStatus == BeersStatus::kOk);

  // Presolve reduced the problem to empty
  REQUIRE(beers.getModelPresolveStatus() ==
          BeersPresolveStatus::kReducedToEmpty);

  // Set up empty solution
  BeersSolution hsol = BeersSolution();
  hsol.value_valid = true;
  hsol.dual_valid = true;

  // Postsolve solution
  BeersStatus postsolveStatus = beers.postsolve(hsol);
  REQUIRE(postsolveStatus == BeersStatus::kOk);

  // Postsolved solution should be feasible / optimal
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kOptimal);
  REQUIRE(beers.getInfo().num_primal_infeasibilities == 0);
  REQUIRE(beers.getInfo().num_dual_infeasibilities == 0);
}

TEST_CASE("write-presolved-model", "[beers_test_presolve]") {
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/afiro.mps";
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  REQUIRE(beers.readModel(model_file) == BeersStatus::kOk);
  beers.presolve();
  // Solve the presolved model using a new Beers instance
  Beers beers1;
  beers1.setOptionValue("output_flag", dev_run);
  beers1.passModel(beers.getPresolvedModel());
  beers1.run();
  // Extract the optimal solution and basis
  BeersSolution solution = beers1.getSolution();
  BeersBasis basis = beers1.getBasis();
  // Perform postsolve using the optimal solution and basis for the
  // presolved model
  beers.postsolve(solution, basis);
  // The solution should be optimal, so no solver is run, and
  // simplex_iteration_count is -1
  REQUIRE(beers.getInfo().simplex_iteration_count == -1);

  beers1.resetGlobalScheduler(true);
}

TEST_CASE("presolve-slacks", "[beers_test_presolve]") {
  // This LP reduces to empty, because the equation is a doubleton
  BeersLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {1, 0};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {kBeersInf, kBeersInf};
  lp.row_lower_ = {1};
  lp.row_upper_ = {1};
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1, 1};
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.passModel(lp) == BeersStatus::kOk);
  REQUIRE(h.presolve() == BeersStatus::kOk);
  REQUIRE(h.getPresolvedLp().num_col_ == 0);
  REQUIRE(h.getPresolvedLp().num_row_ == 0);

  lp.num_col_ = 4;
  lp.num_row_ = 2;
  lp.col_cost_ = {-10, -25, 0, 0};
  lp.col_lower_ = {0, 0, 0, 0};
  lp.col_upper_ = {kBeersInf, kBeersInf, kBeersInf, kBeersInf};
  lp.row_lower_ = {80, 120};
  lp.row_upper_ = {80, 120};
  lp.a_matrix_.start_ = {0, 2, 4, 5, 6};
  lp.a_matrix_.index_ = {0, 1, 0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 1, 2, 4, 1, 1};
  REQUIRE(h.setOptionValue("presolve_remove_slacks", true) == BeersStatus::kOk);
  REQUIRE(h.passModel(lp) == BeersStatus::kOk);
  REQUIRE(h.run() == BeersStatus::kOk);
  REQUIRE(h.presolve() == BeersStatus::kOk);
  REQUIRE(h.getPresolvedLp().num_col_ == 2);
  REQUIRE(h.getPresolvedLp().num_row_ == 2);

  h.resetGlobalScheduler(true);
}

TEST_CASE("presolve-issue-2095", "[beers_test_presolve]") {
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/issue-2095.mps";
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  beers.readModel(model_file);
  REQUIRE(beers.presolve() == BeersStatus::kOk);
  REQUIRE(beers.getModelPresolveStatus() == BeersPresolveStatus::kReduced);
}

TEST_CASE("presolve-only-at-root", "[beers_test_presolve]") {
  std::string model_file = std::string(BEERS_DIR) + "/check/instances/rgn.mps";

  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  // Allow only presolve at root node
  beers.setOptionValue("mip_root_presolve_only", true);
  beers.readModel(model_file);
  REQUIRE(beers.run() == BeersStatus::kOk);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("lifting-for-probing", "[beers_test_presolve]") {
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/gesa2.mps";

  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  // Enable lifting for probing
  beers.setOptionValue("mip_lifting_for_probing", 1);
  beers.readModel(model_file);
  REQUIRE(beers.presolve() == BeersStatus::kOk);
}

TEST_CASE("presolve-issue-2388", "[beers_test_presolve]") {
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/issue-2388.lp";
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  beers.readModel(model_file);
  REQUIRE(beers.presolve() == BeersStatus::kOk);
  REQUIRE(beers.getModelPresolveStatus() ==
          BeersPresolveStatus::kReducedToEmpty);
}

TEST_CASE("presolve-issue-2402", "[beers_test_presolve]") {
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/issue-2402.mps";
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  beers.readModel(model_file);
  REQUIRE(beers.presolve() == BeersStatus::kOk);
  REQUIRE(beers.getModelPresolveStatus() == BeersPresolveStatus::kInfeasible);
}

TEST_CASE("presolve-issue-2446", "[beers_test_presolve]") {
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/issue-2446.mps";
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  beers.readModel(model_file);
  REQUIRE(beers.presolve() == BeersStatus::kOk);
  REQUIRE(beers.getModelPresolveStatus() == BeersPresolveStatus::kReduced);
}

TEST_CASE("presolve-solve-postsolve-no-col-dual", "[beers_test_presolve]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/afiro.mps";
  beers.readModel(model_file);
  beers.presolve();
  BeersLp presolved_lp = beers.getPresolvedLp();
  Beers beers1;
  beers1.setOptionValue("output_flag", dev_run);
  beers1.setOptionValue("presolve", kBeersOffString);
  beers1.passModel(presolved_lp);
  beers1.run();
  BeersSolution solution = beers1.getSolution();

  // Perform postsolve using the optimal solution and basis for the
  // presolved model
  REQUIRE(beers.postsolve(solution) == BeersStatus::kOk);

  // If row duals are supplied, then column duals must also be suppplied
  solution.col_dual.clear();
  REQUIRE(beers.postsolve(solution) == BeersStatus::kError);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("presolve-egout-ac", "[beers_test_presolve]") {
  // Tests the case where, for this model when run_crossover is off,
  // sparsify is used to reduce the LP to empty. However, when
  // starting from an empty LP, basis postsolve is always used
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/egout-ac.mps";
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.setOptionValue("presolve_rule_logging", true) == BeersStatus::kOk);
  if (dev_run)
    REQUIRE(h.setOptionValue("log_dev_level", 1) == BeersStatus::kOk);
  REQUIRE(h.readModel(model_file) == BeersStatus::kOk);
  // Firstly check that pure presolve reduces the LP to empty
  REQUIRE(h.presolve() == BeersStatus::kOk);
  // Ensure that sparsify isn't called
  REQUIRE(h.getPresolveLog().rule[kPresolveRuleSparsify].call == 0);

  const BeersLp& presolved_lp = h.getPresolvedLp();
  REQUIRE(presolved_lp.num_col_ == 0);
  REQUIRE(presolved_lp.num_row_ == 0);

  BeersSolution solution;
  BeersBasis basis;
  basis.useful = true;
  solution.value_valid = true;
  solution.dual_valid = true;
  // Check that postsolve with the empty solution and basis runs OK -
  // ie doesn't trigger assert due to sparsify having been used
  REQUIRE(h.postsolve(solution, basis) == BeersStatus::kOk);

  // Check that using IPM with crossover runs OK without using
  // sparsify
  REQUIRE(h.setOptionValue("solver", kIpmString) == BeersStatus::kOk);
  REQUIRE(h.run() == BeersStatus::kOk);
  REQUIRE(h.getPresolveLog().rule[kPresolveRuleSparsify].call == 0);

  // Check that pure presolve reduces the LP to empty without using
  // sparsify
  REQUIRE(h.presolve() == BeersStatus::kOk);
  REQUIRE(h.getPresolveLog().rule[kPresolveRuleSparsify].call == 0);
  REQUIRE(h.postsolve(solution, basis) == BeersStatus::kOk);

  // Check that pure presolve reduces the LP to empty using sparsify
  // when lp_presolve_requires_basis_postsolve is false
  bool lp_presolve_requires_basis_postsolve = false;
  REQUIRE(h.setOptionValue("lp_presolve_requires_basis_postsolve",
                           lp_presolve_requires_basis_postsolve) ==
          BeersStatus::kOk);
  REQUIRE(h.presolve() == BeersStatus::kOk);
  REQUIRE(h.getPresolveLog().rule[kPresolveRuleSparsify].call > 0);
  REQUIRE(h.postsolve(solution, basis) == BeersStatus::kOk);
  REQUIRE(h.getOptions().lp_presolve_requires_basis_postsolve ==
          lp_presolve_requires_basis_postsolve);

  // Now, with crossover off
  REQUIRE(h.setOptionValue("run_crossover", kBeersOffString) ==
          BeersStatus::kOk);

  // Now reset lp_presolve_requires_basis_postsolve default to true,
  // to test whether it's set false due to running IPM without
  // crossover
  lp_presolve_requires_basis_postsolve = true;
  REQUIRE(h.setOptionValue("lp_presolve_requires_basis_postsolve",
                           lp_presolve_requires_basis_postsolve) ==
          BeersStatus::kOk);

  REQUIRE(h.clearSolver() == BeersStatus::kOk);
  REQUIRE(h.run() == BeersStatus::kOk);
  REQUIRE(h.getPresolveLog().rule[kPresolveRuleSparsify].call > 0);
  // Ensure that lp_presolve_requires_basis_postsolve has been reset
  // to true, after being set false before presolve when using IPM
  // without crossover
  REQUIRE(h.getOptions().lp_presolve_requires_basis_postsolve ==
          lp_presolve_requires_basis_postsolve);

  h.resetGlobalScheduler(true);
}

TEST_CASE("dual-bound-tightening", "[beers_test_presolve]") {
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/gesa2.mps";

  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  beers.readModel(model_file);

  // complement variables to get code coverage
  BeersLp lp = beers.getLp();
  std::transform(lp.a_matrix_.value_.begin(), lp.a_matrix_.value_.end(),
                 lp.a_matrix_.value_.begin(), [](double v) { return -v; });
  std::transform(lp.col_cost_.begin(), lp.col_cost_.end(), lp.col_cost_.begin(),
                 [](double v) { return -v; });
  std::transform(lp.col_upper_.begin(), lp.col_upper_.end(),
                 lp.col_upper_.begin(), [](double v) { return -v; });
  std::transform(lp.col_lower_.begin(), lp.col_lower_.end(),
                 lp.col_lower_.begin(), [](double v) { return -v; });
  std::swap(lp.col_lower_, lp.col_upper_);

  beers.passModel(lp);
  REQUIRE(beers.presolve() == BeersStatus::kOk);
}

TEST_CASE("presolve-rule-off", "[beers_test_presolve]") {
  std::string model = "afiro";
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/" + model + ".mps";
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  h.readModel(model_file);
  h.setOptionValue("log_dev_level", 1);
  h.setOptionValue("presolve_rule_logging", true);
  BeersInt full_presolve_num_col, full_presolve_num_row;
  // Run presolve with and without aggregator
  for (BeersInt k = 0; k < 2; k++) {
    h.presolve();
    if (k == 0) {
      full_presolve_num_col = h.getPresolvedLp().num_col_;
      full_presolve_num_row = h.getPresolvedLp().num_row_;
      if (dev_run)
        printf("Presolved %s has num_col = %d; num_row = %d\n", model.c_str(),
               int(full_presolve_num_col), int(full_presolve_num_row));
      BeersPresolveLog presolve_log = h.getPresolveLog();
      REQUIRE(presolve_log.rule[kPresolveRuleAggregator].col_removed > 0);
      BeersInt presolve_rule_off =
          std::pow(int(2), int(kPresolveRuleAggregator));
      h.setOptionValue("presolve_rule_off", presolve_rule_off);
    } else if (k > 0) {
      BeersInt presolve_num_col = h.getPresolvedLp().num_col_;
      BeersInt presolve_num_row = h.getPresolvedLp().num_row_;
      REQUIRE(presolve_num_col > full_presolve_num_col);
      REQUIRE(presolve_num_row > full_presolve_num_row);
      if (dev_run)
        printf("Presolved %s has num_col = %d; num_row = %d\n", model.c_str(),
               int(presolve_num_col), int(presolve_num_row));
    }
  }
  h.resetGlobalScheduler(true);
}

TEST_CASE("presolve-issue-2874", "[beers_test_presolve]") {
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/issue-2874-3.mps";
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  beers.readModel(model_file);
  REQUIRE(beers.presolve() == BeersStatus::kOk);
  REQUIRE(beers.getModelPresolveStatus() == BeersPresolveStatus::kInfeasible);
}

TEST_CASE("bound_implied", "[beers_test_presolve]") {
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/bound_implied.mps";
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  beers.readModel(model_file);
  beers.run();
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kOptimal);
}
