#include <cstdio>

#include "HCheckConfig.h"
#include "Beers.h"
#include "catch.hpp"
#include "io/HMPSIO.h"
#include "io/HMpsFF.h"
#include "io/BeersIO.h"
#include "lp_data/BeersLp.h"
#include "lp_data/BeersLpUtils.h"

const bool dev_run = false;
const double inf = kBeersInf;

TEST_CASE("filereader-edge-cases", "[beers_filereader]") {
  std::string model = "";
  std::string model_file;
  BeersStatus run_status;
  BeersStatus return_status;
  BeersStatus read_status;

  // Switching off for debugging
  const bool run_first_tests = true;

  const bool test_garbage_mps = true;
  const bool test_garbage_lp = true;

  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  const BeersInfo& info = beers.getInfo();

  if (run_first_tests) {
    // Try to run HiGHS with default options. No model loaded so OK
    run_status = beers.run();
    REQUIRE(beers.getModelStatus() == BeersModelStatus::kModelEmpty);
    REQUIRE(run_status == BeersStatus::kOk);

    // Load a non-existent MPS file and try to run HiGHS
    model = "";
    model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".mps";
    return_status = beers.readModel(model_file);
    REQUIRE(return_status == BeersStatus::kError);
    run_status = beers.run();
    REQUIRE(run_status == BeersStatus::kOk);

    // Load a non-existent LP file and try to run HiGHS
    model = "";
    model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".lp";
    return_status = beers.readModel(model_file);
    REQUIRE(return_status == BeersStatus::kError);
    run_status = beers.run();
    REQUIRE(run_status == BeersStatus::kOk);

    // Load a non-supported file type and try to run HiGHS
    model = "model";
    model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".xyz";
    return_status = beers.readModel(model_file);
    REQUIRE(return_status == BeersStatus::kError);
    run_status = beers.run();
    REQUIRE(run_status == BeersStatus::kOk);

    // Load an LP file that does not end with a newline
    model = "no-newline-eof";
    model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".lp";
    return_status = beers.readModel(model_file);
    REQUIRE(return_status == BeersStatus::kOk);

    run_status = beers.run();
    REQUIRE(run_status == BeersStatus::kOk);

    // Load an existing MPS file and run HiGHS
    model = "adlittle";
    model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".mps";
    return_status = beers.readModel(model_file);
    REQUIRE(return_status == BeersStatus::kOk);

    run_status = beers.run();
    REQUIRE(run_status == BeersStatus::kOk);
    REQUIRE(info.simplex_iteration_count == 87);

    model = "garbage";
    if (test_garbage_mps) {
      if (dev_run) printf("\ngarbage.mps\n");
      model_file =
          std::string(BEERS_DIR) + "/check/instances/" + model + ".mps";
      read_status = beers.readModel(model_file);
      REQUIRE(read_status == BeersStatus::kError);
    }

    if (test_garbage_lp) {
      // Since #2316, reading an LP file of garbage yields an empty
      // model, since the absence of an objecive is (rightly) no
      // longer an error. However the LP file reader should fail due
      // to the requirement that a LP format file must begin with a
      // keyword.
      if (dev_run) printf("\ngarbage.lp\n");
      model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".lp";
      read_status = beers.readModel(model_file);
      // Should be BeersStatus::kError); #2316
      REQUIRE(read_status == BeersStatus::kOk);
      REQUIRE(beers.getLp().num_col_ == 0);
      REQUIRE(beers.getLp().num_row_ == 0);
      REQUIRE(beers.getLp().a_matrix_.numNz() == 0);
    }
  }

  // blah blah not a good file
  model = "1448";
  if (dev_run) printf("\n%s.mps\n", model.c_str());
  model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".lp";
  read_status = beers.readModel(model_file);
  // Should be BeersStatus::kError); #2316
  REQUIRE(read_status == BeersStatus::kOk);

  // Gurobi cannot read
  //
  // Minimize a subject to a >= 1 bounds a <= 0
  model = "1449a";
  if (dev_run) printf("\n%s.mps\n", model.c_str());
  model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".lp";
  read_status = beers.readModel(model_file);
  REQUIRE(read_status == BeersStatus::kError);

  // Gurobi can read
  //
  // Minimize a subject to a >= 1
  //
  // However, requiring "end" checks for file corruption
  model = "1449b";
  if (dev_run) printf("\n%s.mps\n", model.c_str());
  model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".lp";
  read_status = beers.readModel(model_file);
  REQUIRE(read_status == BeersStatus::kError);

  model = "1451";
  // Vanilla .lp file, but for constraint named "end" which tests code
  // to permit keywords as constraint names
  if (dev_run) printf("\n%s.lp\n", model.c_str());
  model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".lp";
  read_status = beers.readModel(model_file);
  REQUIRE(read_status == BeersStatus::kOk);
  run_status = beers.run();
  REQUIRE(run_status == BeersStatus::kOk);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kOptimal);
  REQUIRE(beers.getInfo().objective_function_value == 2);

  beers.resetGlobalScheduler(true);
}

void freeFixedModelTest(const std::string model_name) {
  std::string filename;
  filename = std::string(BEERS_DIR) + "/check/instances/" + model_name + ".mps";

  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  REQUIRE(beers.readModel(filename) == BeersStatus::kOk);

  BeersModel model_free = beers.getModel();

  REQUIRE(beers.setOptionValue("mps_parser_type_free", false) ==
          BeersStatus::kOk);

  REQUIRE(beers.readModel(filename) == BeersStatus::kWarning);

  BeersModel model_fixed = beers.getModel();

  bool are_the_same = model_free == model_fixed;
  REQUIRE(are_the_same);
}

TEST_CASE("filereader-free-format-parser-qp", "[beers_filereader]") {
  freeFixedModelTest("qjh");
  freeFixedModelTest("qjh_quadobj");
  // This test can't be used since fixed format reader can't handle
  // QMATRIX section
  //
  //  freeFixedModelTest("qjh_qmatrix");
}

TEST_CASE("filereader-free-format-parser-lp", "[beers_filereader]") {
  std::string filename;
  filename = std::string(BEERS_DIR) + "/check/instances/adlittle.mps";
  BeersStatus status;

  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  status = beers.readModel(filename);
  REQUIRE(status == BeersStatus::kOk);

  BeersLp lp_free = beers.getLp();

  status = beers.setOptionValue("mps_parser_type_free", false);
  REQUIRE(status == BeersStatus::kOk);

  status = beers.readModel(filename);
  REQUIRE(status == BeersStatus::kOk);

  BeersLp lp_fixed = beers.getLp();

  bool are_the_same = lp_free == lp_fixed;
  REQUIRE(are_the_same);
}

// No commas in test case name.
TEST_CASE("filereader-read-mps-lp", "[beers_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string filename;
  filename = std::string(BEERS_DIR) + "/check/instances/adlittle.mps";

  BeersStatus status;

  // Read mps
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  status = beers.readModel(filename);
  REQUIRE(status == BeersStatus::kOk);
  BeersLp lp_mps = beers.getLp();

  // Write lp
  std::string filename_lp = test_name + ".lp";
  status = beers.writeModel(filename_lp);
  REQUIRE(status == BeersStatus::kOk);

  status = beers.run();
  REQUIRE(status == BeersStatus::kOk);

  const BeersInfo& info = beers.getInfo();
  double mps_objective_function_value = info.objective_function_value;

  // Read lp and compare objective with mps
  if (dev_run) std::cout << "Reading " << filename_lp << std::endl;
  status = beers.readModel(filename_lp);
  REQUIRE(status == BeersStatus::kOk);

  status = beers.run();
  REQUIRE(status == BeersStatus::kOk);

  double delta =
      std::fabs(mps_objective_function_value - info.objective_function_value);
  if (dev_run && delta)
    printf("TestFilereader: LP-MPS |objective difference| of %g\n", delta);
  REQUIRE(delta < 1e-8);

  std::remove(filename_lp.c_str());

  beers.resetGlobalScheduler(true);
}

TEST_CASE("filereader-integrality-constraints", "[beers_filereader]") {
  std::string filename;
  filename = std::string(BEERS_DIR) + "/check/instances/small_mip.mps";

  // integer variables are COL03,COL04 so x[2], x[3].
  const std::vector<BeersVarType> kIntegers{
      BeersVarType::kContinuous, BeersVarType::kContinuous,
      BeersVarType::kInteger,    BeersVarType::kInteger,
      BeersVarType::kContinuous, BeersVarType::kContinuous,
      BeersVarType::kContinuous, BeersVarType::kContinuous};

  BeersStatus status;

  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  status = beers.readModel(filename);
  REQUIRE(status == BeersStatus::kOk);

  BeersLp lp_free = beers.getLp();

  REQUIRE((int)lp_free.integrality_.size() == lp_free.num_col_);
  REQUIRE(lp_free.integrality_ == kIntegers);

  // Read mps with fixed format parser.
  status = beers.setOptionValue("mps_parser_type_free", false);
  REQUIRE(status == BeersStatus::kOk);

  status = beers.readModel(filename);
  REQUIRE(status == BeersStatus::kOk);

  BeersLp lp_fixed = beers.getLp();

  REQUIRE((int)lp_fixed.integrality_.size() == lp_fixed.num_col_);
  REQUIRE(lp_fixed.integrality_ == kIntegers);

  bool are_the_same = lp_free == lp_fixed;
  REQUIRE(are_the_same);
}

/*
TEST_CASE("filereader-nan", "[beers_filereader]") {
  // Check that if
  std::string model_file;
  Beers highs;
  highs.setOptionValue("output_flag", dev_run);
  model_file = std::string(BEERS_DIR) + "/check/instances/nan0.mps";
  REQUIRE(highs.readModel(model_file) == BeersStatus::kError);
  model_file = std::string(BEERS_DIR) + "/check/instances/nan1.mps";
  REQUIRE(highs.readModel(model_file) == BeersStatus::kError);
  model_file = std::string(BEERS_DIR) + "/check/instances/nan2.mps";
  REQUIRE(highs.readModel(model_file) == BeersStatus::kError);
}
*/

TEST_CASE("filereader-fixed-integer", "[beers_filereader]") {
  double objective_value;
  const double optimal_objective_value = 0;
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/fixed-binary.lp";
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);

  REQUIRE(beers.readModel(model_file) == BeersStatus::kOk);
  REQUIRE(beers.run() == BeersStatus::kOk);
  objective_value = beers.getInfo().objective_function_value;
  REQUIRE(objective_value == optimal_objective_value);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("filereader-dD2e", "[beers_filereader]") {
  // dD2e.mps is min -x1 - 2x2 with upper bounds 1.0D3 and 1.0d3
  //
  // If read correctly, the optimal objective value is -3000
  double objective_value;
  const double optimal_objective_value = -3000;
  std::string model_file = std::string(BEERS_DIR) + "/check/instances/dD2e.mps";
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);

  REQUIRE(beers.readModel(model_file) == BeersStatus::kOk);
  REQUIRE(beers.run() == BeersStatus::kOk);
  objective_value = beers.getInfo().objective_function_value;
  REQUIRE(objective_value == optimal_objective_value);

  beers.resetGlobalScheduler(true);
}

// TEST_CASE("filereader-comment", "[beers_filereader]") {
//   // Check that comments - either whole line with * in first column,
//   // or rest of line following */$ are handled correctly
//   const double optimal_objective_value = -4;
//   std::string model_file =
//       std::string(BEERS_DIR) + "/check/instances/comment.mps";
//   Beers highs;
//   highs.setOptionValue("output_flag", dev_run);
//   REQUIRE(highs.readModel(model_file) == BeersStatus::kOk);
//   REQUIRE(highs.run() == BeersStatus::kOk);
//   double objective_value = highs.getInfo().objective_function_value;
//   REQUIRE(objective_value == optimal_objective_value);
// }

TEST_CASE("writeLocalModel", "[beers_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string write_model_file = test_name + ".mps";
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  BeersModel model;
  BeersLp& lp = model.lp_;

  lp.num_col_ = 2;
  lp.num_row_ = 3;
  lp.col_cost_ = {8, 10};
  lp.row_lower_ = {7, 12, 6};
  lp.row_upper_ = {inf, inf, inf};
  lp.a_matrix_.start_ = {0, 3, 6};
  lp.a_matrix_.index_ = {0, 1, 2, 0, 1, 2};
  lp.a_matrix_.value_ = {2, 3, 2, 2, 4, 1};

  if (dev_run) printf("\nModel with no column lower or upper bounds\n");
  REQUIRE(h.writeLocalModel(model, write_model_file) == BeersStatus::kError);
  lp.col_lower_ = {0, 0};

  if (dev_run) printf("\nModel with no column upper bounds\n");
  REQUIRE(h.writeLocalModel(model, write_model_file) == BeersStatus::kError);
  lp.col_upper_ = {inf, inf};

  // Model has no dimensions for a_matrix_, but these are set in
  // writeLocalModel.
  if (dev_run) printf("\nModel with no column or row names\n");
  REQUIRE(h.writeLocalModel(model, write_model_file) == BeersStatus::kOk);
  lp.col_names_ = {"C0", "C1"};
  lp.row_names_ = {"R0", "R1", "R2"};

  if (dev_run) printf("\nModel with column and row names\n");
  REQUIRE(h.writeLocalModel(model, write_model_file) == BeersStatus::kOk);

  // Introduce illegal start
  if (dev_run) printf("\nModel with start entry > num_nz\n");
  lp.a_matrix_.start_ = {0, 7, 6};
  REQUIRE(h.writeLocalModel(model, write_model_file) == BeersStatus::kError);

  // Introduce illegal start
  if (dev_run) printf("\nModel with start entry -1\n");
  lp.a_matrix_.start_ = {0, -1, 6};
  REQUIRE(h.writeLocalModel(model, write_model_file) == BeersStatus::kError);
  lp.a_matrix_.start_ = {0, 3, 6};

  // Introduce illegal index
  if (dev_run) printf("\nModel with index entry -1\n");
  lp.a_matrix_.index_ = {0, -1, 2, 0, 1, 2};
  REQUIRE(h.writeLocalModel(model, write_model_file) == BeersStatus::kError);

  // Introduce illegal index
  if (dev_run) printf("\nModel with index entry 3 >= num_row\n");
  lp.a_matrix_.index_ = {0, 1, 3, 0, 1, 2};
  REQUIRE(h.writeLocalModel(model, write_model_file) == BeersStatus::kError);

  std::remove(write_model_file.c_str());
}

TEST_CASE("write-MI-bound-model", "[beers_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string write_model_file = test_name + ".mps";
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  h.addCol(1, -kBeersInf, 1, 0, nullptr, nullptr);
  h.changeColIntegrality(0, BeersVarType::kInteger);
  h.passColName(0, "x");
  std::vector<BeersInt> index = {0};
  std::vector<double> value = {1};
  h.addRow(-10, kBeersInf, 1, index.data(), value.data());
  h.passRowName(0, "r");
  h.run();
  double required_objective_value = h.getInfo().objective_function_value;
  // writeModel must ensure that there is a line
  //
  // MI BOUND x
  h.writeModel(write_model_file);
  h.readModel(write_model_file);
  h.run();
  REQUIRE(required_objective_value == h.getInfo().objective_function_value);
  std::remove(write_model_file.c_str());

  h.resetGlobalScheduler(true);
}

TEST_CASE("mps-warnings", "[beers_filereader]") {
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/warnings.mps";
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  BeersStatus return_status = h.readModel(model_file);
  REQUIRE(return_status == BeersStatus::kWarning);
}

TEST_CASE("mps-silly-names", "[beers_filereader]") {
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/silly-names.mps";
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  BeersStatus return_status = h.readModel(model_file);
  REQUIRE(return_status == BeersStatus::kOk);
}

TEST_CASE("handle-blank-space-names", "[beers_filereader]") {
  BeersLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_cost_ = {8, 10};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {inf, inf};
  lp.row_lower_ = {7, 12};
  lp.row_upper_ = {inf, inf};
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 2, 2, 4};
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.passModel(lp) == BeersStatus::kOk);
  h.run();
  // Names will be created when writing the solution
  REQUIRE(h.writeSolution("", 1) == BeersStatus::kWarning);
  REQUIRE(h.writeModel("") == BeersStatus::kOk);

  lp.col_names_ = {"Column", "Column"};
  lp.row_names_ = {"Row0", "Row1"};
  REQUIRE(h.passModel(lp) == BeersStatus::kOk);
  REQUIRE(h.writeModel("") == BeersStatus::kWarning);

  lp.col_names_ = {"Column0", ""};
  REQUIRE(h.passModel(lp) == BeersStatus::kOk);
  h.run();
  REQUIRE(h.writeSolution("", kSolutionStyleOldRaw) == BeersStatus::kWarning);
  REQUIRE(h.writeModel("") == BeersStatus::kOk);

  std::vector<BeersInt> index = {0, 1};
  std::vector<double> value = {2, 3};
  REQUIRE(h.addRow(5, inf, 2, index.data(), value.data()) == BeersStatus::kOk);
  h.run();
  // The new row has no name, so the first write after it warns
  REQUIRE(h.writeSolution("", kSolutionStylePretty) == BeersStatus::kWarning);
  REQUIRE(h.writeModel("") == BeersStatus::kOk);

  lp.row_names_[1] = "Row 1";
  REQUIRE(h.passModel(lp) == BeersStatus::kOk);
  h.run();
  REQUIRE(h.writeSolution("", 1) == BeersStatus::kWarning);
  REQUIRE(h.writeModel("") == BeersStatus::kOk);

  h.resetGlobalScheduler(true);
}

TEST_CASE("read-highs-lp-file0", "[beers_filereader]") {
  // Identified when fixing #2463 that LP file reader cannot handle
  // case where row names are numeric constants
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  const std::string model_file_name0 = test_name + "-0.lp";
  const std::string model_file_name1 = test_name + "-1.lp";
  BeersLp lp;
  lp.num_col_ = 1;
  lp.num_row_ = 3;
  lp.col_cost_ = {8};
  lp.col_lower_ = {0};
  lp.col_upper_ = {inf};
  lp.row_lower_ = {-21, 31, 43};
  lp.row_upper_ = {inf, inf, inf};
  lp.a_matrix_.start_ = {0, 3};
  lp.a_matrix_.index_ = {0, 1, 2};
  lp.a_matrix_.value_ = {2, -3, 7};
  lp.col_names_ = {"col"};
  lp.row_names_ = {"row", "55", "9.9"};
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.passModel(lp) == BeersStatus::kOk);
  // Create a .lp file for this model - that has numeric constants as
  // row names
  REQUIRE(h.writeModel(model_file_name0) == BeersStatus::kOk);
  // Make sure that the .lp file for this model can be read OK
  REQUIRE(h.readModel(model_file_name0) == BeersStatus::kOk);
  REQUIRE(h.writeModel(model_file_name1) == BeersStatus::kOk);

  std::remove(model_file_name0.c_str());
  std::remove(model_file_name1.c_str());

  h.resetGlobalScheduler(true);
}

TEST_CASE("read-highs-lp-file1", "[beers_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string filename;
  filename = std::string(BEERS_DIR) + "/check/instances/rgn.mps";
  std::string model_file_name = test_name + ".lp";
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(filename) == BeersStatus::kOk);
  REQUIRE(h.writeModel(model_file_name) == BeersStatus::kOk);
  REQUIRE(h.readModel(model_file_name) == BeersStatus::kOk);

  std::remove(model_file_name.c_str());

  h.resetGlobalScheduler(true);
}

TEST_CASE("lp-duplicate-variable", "[beers_filereader]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  std::string lp_file = test_name + ".lp";
  FILE* file = fopen(lp_file.c_str(), "w");
  std::string file_content =
      "Minimize\n obj: 2 x + y + z\nSubject To\nr0: 2 x + y - x + 0 z >= "
      "2\nr1: y + x - y >= 1\nEnd\n";
  if (dev_run) printf("Using .lp file\n%s", file_content.c_str());
  fprintf(file, "%s", file_content.c_str());
  fclose(file);
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(lp_file) == BeersStatus::kWarning);

  std::remove(lp_file.c_str());
}

inline double getWallTime() {
  using namespace std::chrono;
  return duration_cast<duration<double> >(
             std::chrono::high_resolution_clock::now().time_since_epoch())
      .count();
}

TEST_CASE("efficient-add-row", "[beers_filereader]") {
  std::string filename;
  filename = std::string(BEERS_DIR) + "/check/instances/adlittle.mps";
  //    "/srv/mps_da/neos.mps.gz";
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(filename) == BeersStatus::kOk);
  BeersLp lp = h.getLp();
  h.passModel(lp.num_col_, 0, 0, 0, 0, 0, 0, 0.0, lp.col_cost_.data(),
              lp.col_lower_.data(), lp.col_upper_.data(), nullptr, nullptr,
              nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
  lp.a_matrix_.ensureRowwise();
  double tt = 0;
  if (dev_run) tt = -getWallTime();
  for (BeersInt iRow = 0; iRow < lp.num_row_; iRow++) {
    BeersInt iEl = lp.a_matrix_.start_[iRow];
    h.addRow(lp.row_lower_[iRow], lp.row_upper_[iRow],
             lp.a_matrix_.start_[iRow + 1] - iEl, &lp.a_matrix_.index_[iEl],
             &lp.a_matrix_.value_[iEl]);
  }
  if (dev_run) {
    tt += getWallTime();
    printf("Added %d rows individually in %.2gs\n", int(lp.num_row_), tt);
  }

  REQUIRE(h.deleteRows(0, lp.num_row_ - 1) == BeersStatus::kOk);
  REQUIRE(h.getLp().num_row_ == 0);

  if (dev_run) tt = -getWallTime();
  h.addRows(lp.num_row_, lp.row_lower_.data(), lp.row_upper_.data(),
            lp.a_matrix_.start_[lp.num_row_], lp.a_matrix_.start_.data(),
            lp.a_matrix_.index_.data(), lp.a_matrix_.value_.data());
  if (dev_run) {
    tt += getWallTime();
    printf("Added %d rows together     in %.2gs\n", int(lp.num_row_), tt);
  }
}
