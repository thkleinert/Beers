#include "HCheckConfig.h"
#include "Beers.h"
#include "catch.hpp"
#include "lp_data/HConst.h"

const double inf = kBeersInf;
const bool dev_run = false;
const double double_equal_tolerance = 1e-5;
const BeersVarType continuous = BeersVarType::kContinuous;
const BeersVarType semi_continuous = BeersVarType::kSemiContinuous;
const BeersVarType semi_integer = BeersVarType::kSemiInteger;

void semiModel0(BeersLp& lp);

TEST_CASE("semi-variable-model", "[highs_test_semi_variables]") {
  Beers beers;
  const BeersInfo& info = beers.getInfo();
  BeersStatus return_status;
  double optimal_objective_function_value;
  beers.setOptionValue("output_flag", dev_run);
  BeersModel model;
  BeersLp& lp = model.lp_;
  semiModel0(lp);
  const BeersInt semi_col = 2;
  const double semi_col_cost = -4.0;
  const double semi_col_lower = lp.col_lower_[semi_col];
  const double semi_col_upper = lp.col_upper_[semi_col];
  lp.col_cost_[semi_col] = semi_col_cost;
  lp.model_name_ = "semi-variable-model";
  optimal_objective_function_value = 6.83333;
  // Legal to have infinte upper bounds on semi-variables
  lp.col_upper_[semi_col] = inf;
  return_status = beers.passModel(model);
  REQUIRE(return_status == BeersStatus::kOk);

  REQUIRE(beers.run() == BeersStatus::kOk);
  REQUIRE(!beers.getLp().hasMods());
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kOptimal);
  if (dev_run) beers.writeSolution("", kSolutionStylePretty);
  REQUIRE(fabs(info.objective_function_value -
               optimal_objective_function_value) < double_equal_tolerance);

  // Remove the semi-condition and resolve - not the same as relaxation
  beers.changeColIntegrality(semi_col, continuous);
  REQUIRE(beers.run() == BeersStatus::kOk);
  REQUIRE(!beers.getLp().hasMods());
  if (dev_run) beers.writeSolution("", kSolutionStylePretty);
  optimal_objective_function_value = 3.93333;
  REQUIRE(fabs(info.objective_function_value -
               optimal_objective_function_value) < double_equal_tolerance);

  // Restore the semi-condition, change the cost and resolve
  beers.changeColIntegrality(semi_col, semi_continuous);
  beers.changeColCost(semi_col, -0.1);
  REQUIRE(beers.run() == BeersStatus::kOk);
  REQUIRE(!beers.getLp().hasMods());
  if (dev_run) beers.writeSolution("", kSolutionStylePretty);
  optimal_objective_function_value = 8.22333;
  REQUIRE(fabs(info.objective_function_value -
               optimal_objective_function_value) < double_equal_tolerance);

  // Fix the variable at zero and resolve
  beers.changeColBounds(semi_col, 0, 0);
  REQUIRE(beers.run() == BeersStatus::kOk);
  REQUIRE(!beers.getLp().hasMods());
  if (dev_run) beers.writeSolution("", kSolutionStylePretty);
  optimal_objective_function_value = 6.83333;
  REQUIRE(fabs(info.objective_function_value -
               optimal_objective_function_value) < double_equal_tolerance);

  // Change to semi-integer, restore the bounds and resolve
  beers.changeColIntegrality(semi_col, semi_integer);
  beers.changeColBounds(semi_col, semi_col_lower, semi_col_upper);
  REQUIRE(beers.run() == BeersStatus::kOk);
  REQUIRE(!beers.getLp().hasMods());
  if (dev_run) beers.writeSolution("", kSolutionStylePretty);
  optimal_objective_function_value = 8.13333;
  REQUIRE(fabs(info.objective_function_value -
               optimal_objective_function_value) < double_equal_tolerance);

  // Ensure that a user solution is handled properly
  BeersSolution sol;
  sol.col_value = {0, 0, 0.5, 0};
  beers.setSolution(sol);
  REQUIRE(beers.run() == BeersStatus::kOk);
  REQUIRE(!beers.getLp().hasMods());
  REQUIRE(fabs(info.objective_function_value -
               optimal_objective_function_value) < double_equal_tolerance);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("semi-variable-lower-bound", "[highs_test_semi_variables]") {
  const double optimal_relaxation_objective_function_value = 7.83333;
  const double optimal_semi_continuous_objective_function_value = 7.23333;
  double optimal_objective_function_value;
  Beers beers;
  const BeersInfo& info = beers.getInfo();
  beers.setOptionValue("output_flag", dev_run);
  BeersLp lp;
  semiModel0(lp);
  const BeersInt semi_col = 2;
  const double semi_col_cost = -1.0;
  const double semi_col_lower = lp.col_lower_[semi_col];
  lp.col_cost_[semi_col] = semi_col_cost;
  // Force relaxation directly
  lp.col_lower_[semi_col] = 0;
  lp.integrality_[semi_col] = continuous;
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);

  REQUIRE(beers.run() == BeersStatus::kOk);
  if (dev_run) beers.writeSolution("", kSolutionStylePretty);

  optimal_objective_function_value =
      optimal_relaxation_objective_function_value;
  REQUIRE(fabs(info.objective_function_value -
               optimal_objective_function_value) < double_equal_tolerance);

  // Restore the semi-continuous variable
  lp.col_lower_[semi_col] = semi_col_lower;
  lp.integrality_[semi_col] = semi_continuous;
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);

  REQUIRE(beers.run() == BeersStatus::kOk);
  if (dev_run) beers.writeSolution("", kSolutionStylePretty);
  optimal_objective_function_value =
      optimal_semi_continuous_objective_function_value;
  REQUIRE(fabs(info.objective_function_value -
               optimal_objective_function_value) < double_equal_tolerance);

  // Now solve the relaxation
  beers.setOptionValue("solve_relaxation", true);
  REQUIRE(beers.run() == BeersStatus::kOk);
  if (dev_run) beers.writeSolution("", kSolutionStylePretty);
  optimal_objective_function_value =
      optimal_relaxation_objective_function_value;
  REQUIRE(fabs(info.objective_function_value -
               optimal_objective_function_value) < double_equal_tolerance);
  // Check that the lower bound of the semi-variable has been restored
  REQUIRE(beers.getLp().col_lower_[semi_col] == semi_col_lower);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("semi-variable-upper-bound", "[highs_test_semi_variables]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  BeersLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 0;
  lp.col_cost_ = {1, 2};
  lp.col_lower_ = {1, 0};
  lp.col_upper_ = {inf, 1};
  lp.sense_ = ObjSense::kMaximize;
  lp.integrality_ = {BeersVarType::kSemiContinuous, BeersVarType::kContinuous};

  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);

  // Problem is unbounded due to infinite upper bound on x0, so
  // modified upper bound is active in solution, and run returns error
  REQUIRE(beers.run() == BeersStatus::kError);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kSolveError);

  double lower = kMaxSemiVariableUpper;
  double upper = inf;
  if (dev_run)
    printf("\nModifying the bounds on semi-continuous variable to [%g, %g]\n",
           lower, upper);
  REQUIRE(beers.changeColBounds(0, lower, upper) == BeersStatus::kOk);
  // Problem is still unbounded due to infinite upper bound on x0, but
  // lower bound is too large to set modified upper bound, so run
  // returns error
  REQUIRE(beers.run() == BeersStatus::kError);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kSolveError);

  lower = 1;
  upper = inf;
  if (dev_run)
    printf("\nModifying the bounds on semi-continuous variable to [%g, %g]\n",
           lower, upper);
  REQUIRE(beers.changeColBounds(0, lower, upper) == BeersStatus::kOk);
  double coeff = 1e6;
  std::vector<BeersInt> index = {0, 1};
  std::vector<double> value = {-1, coeff};
  REQUIRE(beers.addRow(0, 0, 2, index.data(), value.data()) ==
          BeersStatus::kOk);
  // Problem is no longer unbounded due to equation linking the
  // semi-variable to the continuous variable. However, optimal value
  // of semi-variable should be 1e6, so it is active at the modified upper
  // bound.
  REQUIRE(beers.run() == BeersStatus::kError);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kSolveError);

  BeersInt iRow = 0;
  BeersInt iCol = 1;
  coeff /= 20;
  if (dev_run)
    printf("\nModifying coefficient [%d, %d] to %g\n", (int)iRow, (int)iCol,
           coeff);
  beers.changeCoeff(iRow, iCol, coeff);
  // Problem is no longer unbounded due to equation linking the
  // semi-variable to the continuous variable. However, modified coefficient
  // means that the optimal value of semi-variable is 1e4, so
  // problem is solved OK
  REQUIRE(beers.run() == BeersStatus::kOk);
  if (dev_run) beers.writeSolution("", 1);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kOptimal);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("semi-variable-file", "[highs_test_semi_variables]") {
  Beers beers;
  const BeersInfo& info = beers.getInfo();
  double optimal_objective_function_value;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  std::string model = "";
  std::string model_file;
  // Solve the same semi-continuous model from MPS and .lp files
  model = "semi-continuous";
  optimal_objective_function_value = 8.22333;
  if (dev_run) printf("\nSolving %s model from MPS file\n", model.c_str());
  model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".mps";
  REQUIRE(beers.readModel(model_file) == BeersStatus::kOk);
  REQUIRE(beers.run() == BeersStatus::kOk);
  REQUIRE(fabs(info.objective_function_value -
               optimal_objective_function_value) < double_equal_tolerance);
  if (dev_run) printf("\nSolving %s model from LP file\n", model.c_str());
  model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".lp";
  REQUIRE(beers.readModel(model_file) == BeersStatus::kOk);
  REQUIRE(beers.run() == BeersStatus::kOk);
  REQUIRE(fabs(info.objective_function_value -
               optimal_objective_function_value) < double_equal_tolerance);
  // Solve the same semi-integer model from MPS and .lp files
  model = "semi-integer";
  optimal_objective_function_value = 8.13333;
  if (dev_run) printf("\nSolving %s model from MPS file\n", model.c_str());
  model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".mps";
  REQUIRE(beers.readModel(model_file) == BeersStatus::kOk);
  REQUIRE(beers.run() == BeersStatus::kOk);
  REQUIRE(fabs(info.objective_function_value -
               optimal_objective_function_value) < double_equal_tolerance);
  if (dev_run) printf("\nSolving %s model from LP file\n", model.c_str());
  model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".lp";
  REQUIRE(beers.readModel(model_file) == BeersStatus::kOk);
  REQUIRE(beers.run() == BeersStatus::kOk);
  REQUIRE(fabs(info.objective_function_value -
               optimal_objective_function_value) < double_equal_tolerance);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("semi-variable-inconsistent-bounds", "[highs_test_semi_variables]") {
  BeersLp lp;
  lp.num_col_ = 1;
  lp.num_row_ = 0;
  lp.col_cost_ = {1};
  lp.col_lower_ = {1};
  lp.col_upper_ = {-1};
  lp.a_matrix_.start_ = {0, 0};
  lp.integrality_ = {semi_continuous};
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  beers.passModel(lp);
  beers.run();
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kOptimal);
  REQUIRE(beers.getSolution().col_value[0] == 0);
  // Ensure that inconsistent bounds with negative lower are still
  // accepted
  lp.col_lower_[0] = -1;
  lp.col_upper_[0] = -2;
  beers.passModel(lp);
  beers.run();
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kOptimal);
  REQUIRE(beers.getSolution().col_value[0] == 0);
  // Ensure that continuous variables with inconsistent bounds yield
  // infeasibility
  beers.setOptionValue("solve_relaxation", true);
  beers.passModel(lp);
  beers.run();
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kInfeasible);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("semi-variable-inf-upper", "[highs_test_semi_variables]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  const std::string test_mps = test_name + ".mps";
  // Introduced due to a semi-variable possibly having an infinite
  // upper bound that needs to be written to MPS in order to define
  // variable type
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  BeersModel model;
  BeersLp& lp = model.lp_;
  semiModel0(lp);
  beers.passModel(lp);
  beers.run();
  const double obj0 = beers.getObjectiveValue();
  if (dev_run) printf("Optimum at first run: %g\n", obj0);

  // now write out to MPS and load again
  beers.writeModel(test_mps);
  beers.readModel(test_mps);
  beers.run();
  const double obj1 = beers.getObjectiveValue();
  if (dev_run)
    printf("Optimum at second run (after writing and loading again): %g\n",
           obj1);
  REQUIRE(obj0 == obj1);
  std::remove(test_mps.c_str());

  beers.resetGlobalScheduler(true);
}

void semiModel0(BeersLp& lp) {
  lp.num_col_ = 4;
  lp.num_row_ = 4;
  lp.col_cost_ = {1, 2, -1, -3};
  lp.col_lower_ = {0, 0, 1.1, 0};
  lp.col_upper_ = {inf, inf, inf, inf};
  lp.row_lower_ = {-inf, 0, 0, 0.5};
  lp.row_upper_ = {5, inf, inf, inf};
  lp.a_matrix_.start_ = {0, 3, 6, 7, 8};
  lp.a_matrix_.index_ = {0, 1, 2, 0, 1, 2, 3, 3};
  lp.a_matrix_.value_ = {1, 2, -1, 1, -1, 3, 1, 1};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.sense_ = ObjSense::kMaximize;
  lp.integrality_ = {continuous, continuous, semi_continuous, continuous};
}

TEST_CASE("3015", "[highs_test_semi_variables]") {
  std::string filename;
  filename = std::string(BEERS_DIR) + "/check/instances/3015.mps";
  double optimal_objective_value = -1407973.679417;
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  beers.readModel(filename);
  BeersStatus status = beers.run();
  REQUIRE(status == BeersStatus::kError);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kSolveError);

  REQUIRE(beers.setOptionValue("mip_feasibility_tolerance", 7e-08) ==
          BeersStatus::kOk);
  status = beers.run();
  double objective_value = beers.getObjectiveValue();
  double abs_gap = std::fabs(objective_value - optimal_objective_value);
  double rel_gap = abs_gap / std::fabs(optimal_objective_value);
  REQUIRE(rel_gap < 1e-4);
  REQUIRE(status == BeersStatus::kOk);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kOptimal);

  beers.resetGlobalScheduler(true);
}
