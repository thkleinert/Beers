#include "HCheckConfig.h"
#include "Beers.h"
#include "catch.hpp"

const bool dev_run = false;
BeersBasis basis_data;

void testBasisReloadModel(Beers& beers);
void testBasisRestart(Beers& beers);

TEST_CASE("Basis-data", "[beers_basis_data]") {
  BeersStatus return_status;
  std::string model0_file =
      std::string(BEERS_DIR) + "/check/instances/adlittle.mps";
  std::string model1_file =
      std::string(BEERS_DIR) + "/check/instances/avgas.mps";

  Beers beers;
  if (!dev_run) {
    beers.setOptionValue("output_flag", false);
  }
  assert(model0_file != model1_file);

  return_status = beers.readModel(model0_file);
  REQUIRE(return_status == BeersStatus::kOk);

  return_status = beers.run();
  REQUIRE(return_status == BeersStatus::kOk);

  basis_data = beers.getBasis();
  REQUIRE(return_status == BeersStatus::kOk);

  testBasisRestart(beers);
  testBasisReloadModel(beers);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("set-pathological-basis", "[beers_basis_data]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  BeersBasis basis;

  basis.clear();
  beers.clearSolver();
  beers.addCol(1.0, 0, 1, 0, nullptr, nullptr);
  BeersInt index = 0;
  double value = 1.0;
  beers.addRow(0, 1, 1, &index, &value);
  // Set up a basis with everything nonbasic. This will lead to
  // basic_index being empty when passed to
  // HFactor::setupGeneral. Previously this led to the creation of
  // pointer &basic_index[0] that caused Windows failure referenced in
  // #1129, and reported in #1166. However, now that
  // basic_index.data() is used to create the pointer, there is no
  // Windows failure. Within HFactor::setupGeneral and
  // HFactor::build(), the empty list of basic variables is handled
  // correctly - with a basis of logicals being created
  basis.col_status.push_back(BeersBasisStatus::kLower);
  basis.row_status.push_back(BeersBasisStatus::kLower);
  beers.setBasis(basis);
  beers.run();
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kOptimal);

  basis.clear();
  beers.clearModel();
  beers.addCol(1.0, -kBeersInf, kBeersInf, 0, nullptr, nullptr);
  basis.col_status.push_back(BeersBasisStatus::kBasic);
  beers.setBasis(basis);
  beers.run();
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kUnbounded);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("Basis-no-basic", "[beers_basis_data]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  beers.addCol(1.0, 0, 1, 0, nullptr, nullptr);
  beers.addCol(-1.0, 0, 1, 0, nullptr, nullptr);
  std::vector<BeersInt> index = {0, 1};
  std::vector<double> value = {1.0, 2.0};
  beers.addRow(0, 1, 2, index.data(), value.data());
  value[0] = -1.0;
  beers.addRow(0, 1, 2, index.data(), value.data());
  // Make all variables basic. This is a 2-row version of
  // set-pathological-basis
  BeersBasis basis;
  basis.col_status.push_back(BeersBasisStatus::kLower);
  basis.col_status.push_back(BeersBasisStatus::kLower);
  basis.row_status.push_back(BeersBasisStatus::kLower);
  basis.row_status.push_back(BeersBasisStatus::kLower);
  REQUIRE(beers.setBasis(basis) == BeersStatus::kOk);
  beers.run();
  if (dev_run) beers.writeSolution("", 1);
  REQUIRE(beers.getInfo().objective_function_value == -0.5);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kOptimal);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("Basis-singular", "[beers_basis_data]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  BeersLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_cost_ = {1, 1};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {1, 1};
  lp.row_lower_ = {1, 1};
  lp.row_upper_ = {2, 2};
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 2, 2, 4};
  beers.passModel(lp);
  BeersBasis basis;
  REQUIRE(beers.setBasis(basis) == BeersStatus::kError);
  basis.col_status = {BeersBasisStatus::kBasic, BeersBasisStatus::kBasic};
  basis.row_status = {BeersBasisStatus::kLower, BeersBasisStatus::kLower};
  REQUIRE(beers.setBasis(basis) == BeersStatus::kOk);
}

// No commas in test case name.
void testBasisReloadModel(Beers& beers) {
  // Checks that no simplex iterations are required if a saved optimal
  // basis is used for the original LP after solving a different LP
  BeersStatus return_status;
  std::string model0_file =
      std::string(BEERS_DIR) + "/check/instances/adlittle.mps";
  std::string model1_file =
      std::string(BEERS_DIR) + "/check/instances/avgas.mps";
  // Clear the current model
  beers.clearModel();

  // Cannot load non-trivial basis for empty model
  return_status = beers.setBasis(basis_data);
  REQUIRE(return_status == BeersStatus::kError);

  // Read and solve a different model
  beers.readModel(model1_file);
  beers.run();

  // Cannot load basis for model of different size
  return_status = beers.setBasis(basis_data);
  REQUIRE(return_status == BeersStatus::kError);

  // Clear and load original model and basis
  beers.clearModel();
  beers.readModel(model0_file);
  return_status = beers.setBasis(basis_data);
  REQUIRE(return_status == BeersStatus::kOk);

  // Ensure that no simplex iterations are required when solved from
  // the optimal basis
  beers.run();
  //  highs.writeSolution("", kSolutionStyleRaw);
  REQUIRE(beers.getInfo().simplex_iteration_count == 0);
}

void testBasisRestart(Beers& beers) {
  // Checks that no simplex iterations are required if a saved optimal
  // basis is used for the original LP after changing a bound, solving
  // - so that the internal basis changes - and then restoring the
  // original LP
  BeersStatus return_status;
  // highs.writeSolution("", kSolutionStylePretty);
  // Change a bound and resolve

  const BeersLp& lp = beers.getLp();
  const BeersBasis& basis = beers.getBasis();
  const BeersSolution& solution = beers.getSolution();
  const BeersInfo& info = beers.getInfo();
  // Find the first basic variable
  BeersInt iCol;
  for (iCol = 0; iCol < lp.num_col_; iCol++) {
    if (basis.col_status[iCol] == BeersBasisStatus::kBasic) break;
  }
  assert(iCol < lp.num_col_);
  const BeersInt changeCol = iCol;
  const double old_lower_bound = lp.col_lower_[changeCol];
  const double old_upper_bound = lp.col_upper_[changeCol];
  const double new_lower_bound = solution.col_value[changeCol] + 0.1;
  beers.changeColBounds(changeCol, new_lower_bound, old_upper_bound);

  return_status = beers.run();

  if (dev_run) {
    printf("After modifying lower bound of column %" BEERSINT_FORMAT
           " from %g to %g, solving the "
           "LP "
           "requires %" BEERSINT_FORMAT " iterations and objective is %g\n",
           changeCol, old_lower_bound, new_lower_bound,
           info.simplex_iteration_count, beers.getObjectiveValue());
    //  highs.writeSolution("", kSolutionStylePretty);
  }
  // Make sure that the test requires iterations
  assert(info.simplex_iteration_count > 0);

  // Recover bound, load optimal basis and resolve

  beers.changeColBounds(changeCol, old_lower_bound, old_upper_bound);

  return_status = beers.setBasis(basis_data);
  REQUIRE(return_status == BeersStatus::kOk);

  return_status = beers.run();
  REQUIRE(return_status == BeersStatus::kOk);

  if (dev_run) {
    printf("After restoring lower bound of column %" BEERSINT_FORMAT
           " from %g to %g, solving the "
           "LP "
           "requires %" BEERSINT_FORMAT " iterations and objective is %g\n",
           changeCol, new_lower_bound, old_lower_bound,
           info.simplex_iteration_count, beers.getObjectiveValue());
  }

  REQUIRE(info.simplex_iteration_count == 0);
}

