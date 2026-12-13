#include <fstream>

#include "HCheckConfig.h"
#include "Beers.h"
#include "catch.hpp"

const bool dev_run = false;

void testDualObjective(const std::string model) {
  BeersStatus return_status;

  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/" + model + ".mps";
  beers.readModel(model_file);
  return_status = beers.run();
  REQUIRE(return_status == BeersStatus::kOk);
  double dual_objective;
  return_status = beers.getDualObjectiveValue(dual_objective);
  REQUIRE(return_status == BeersStatus::kOk);
  double primal_objective = beers.getInfo().objective_function_value;
  double relative_primal_dual_gap =
      std::fabs(primal_objective - dual_objective) /
      std::max(1.0, std::fabs(primal_objective));
  REQUIRE(relative_primal_dual_gap < 1e-12);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("mip-with-lp-solver", "[highs_lp_solver]") {
  // When solving the relaxation of a MIP. Exposed #1406
  BeersStatus status;
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  std::string filename =
      std::string(BEERS_DIR) + "/check/instances/small_mip.mps";
  status = beers.readModel(filename);
  REQUIRE(status == BeersStatus::kOk);
  beers.setOptionValue("solver", kIpmString);
  status = beers.run();
  REQUIRE(status == BeersStatus::kOk);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("dual-objective-upper-bound", "[highs_lp_solver]") {
  std::string filename;
  BeersStatus status;
  BeersModelStatus model_status;
  bool bool_status;
  const double min_objective_function_value = -11.6389290663705;
  const double max_objective_function_value = 111.650960689315;
  const double smaller_min_objective_bound = -110.0;
  const double larger_min_objective_bound = -45.876;
  const double use_max_objective_bound = 150.0;
  double save_objective_bound;
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  const BeersInfo& info = beers.getInfo();

  //  status = highs.setOptionValue("log_dev_level",
  //  kBeersLogDevLevelVerbose);

  double error;
  filename = std::string(BEERS_DIR) + "/check/instances/e226.mps";
  status = beers.readModel(filename);
  REQUIRE(status == BeersStatus::kOk);

  // Solve vanilla
  if (dev_run) printf("\nSolving vanilla LP\n");
  status = beers.run();
  REQUIRE(status == BeersStatus::kOk);

  model_status = beers.getModelStatus();
  REQUIRE(model_status == BeersModelStatus::kOptimal);

  error = fabs((info.objective_function_value - min_objective_function_value) /
               min_objective_function_value);
  if (dev_run) printf("\nOptimal objective value error = %g\n", error);
  REQUIRE(error < 1e-14);

  // Set dual objective value upper bound after saving the default value
  status = beers.getOptionValue("objective_bound", save_objective_bound);
  REQUIRE(status == BeersStatus::kOk);

  status = beers.setOptionValue("objective_bound", larger_min_objective_bound);
  REQUIRE(status == BeersStatus::kOk);

  // Solve again
  if (dev_run)
    printf(
        "\nSolving LP with presolve and dual objective value upper bound of "
        "%g\n",
        larger_min_objective_bound);
  status = beers.setBasis();
  REQUIRE(status == BeersStatus::kOk);

  status = beers.run();
  REQUIRE(status == BeersStatus::kOk);

  // Switch off presolve
  status = beers.setOptionValue("presolve", "off");
  REQUIRE(status == BeersStatus::kOk);

  // Solve again
  // This larger dual objective value upper bound is satisfied during phase 2
  if (dev_run)
    printf(
        "\nSolving LP without presolve and larger dual objective value upper "
        "bound of %g\n",
        larger_min_objective_bound);
  status = beers.clearSolver();
  REQUIRE(status == BeersStatus::kOk);

  status = beers.run();
  REQUIRE(status == BeersStatus::kOk);

  model_status = beers.getModelStatus();
  REQUIRE(model_status == BeersModelStatus::kObjectiveBound);

  // Solve again
  // This smaller dual objective value upper bound is satisfied at the start of
  // phase 2
  if (dev_run)
    printf(
        "\nSolving LP without presolve and smaller dual objective value upper "
        "bound of %g\n",
        smaller_min_objective_bound);
  status = beers.setOptionValue("objective_bound", smaller_min_objective_bound);
  REQUIRE(status == BeersStatus::kOk);

  status = beers.setBasis();
  REQUIRE(status == BeersStatus::kOk);

  status = beers.run();
  REQUIRE(status == BeersStatus::kOk);

  model_status = beers.getModelStatus();
  REQUIRE(model_status == BeersModelStatus::kObjectiveBound);

  // Solve as maximization and ensure that the dual objective value upper bound
  // isn't used
  bool_status =
      beers.changeObjectiveSense(ObjSense::kMaximize) == BeersStatus::kOk;
  REQUIRE(bool_status);

  status = beers.setOptionValue("objective_bound", use_max_objective_bound);
  REQUIRE(status == BeersStatus::kOk);

  // Solve again
  if (dev_run)
    printf(
        "\nSolving LP as maximization without presolve and dual objective "
        "value "
        "upper bound of %g\n",
        use_max_objective_bound);
  status = beers.setBasis();
  REQUIRE(status == BeersStatus::kOk);

  status = beers.run();
  REQUIRE(status == BeersStatus::kOk);

  model_status = beers.getModelStatus();
  REQUIRE(model_status == BeersModelStatus::kOptimal);

  error = fabs((info.objective_function_value - max_objective_function_value) /
               max_objective_function_value);
  if (dev_run) printf("\nOptimal objective value error = %g\n", error);
  REQUIRE(error < 1e-10);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("blending-lp-ipm", "[highs_lp_solver]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  BeersLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_cost_ = {-8, -10};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {kBeersInf, kBeersInf};
  lp.row_lower_ = {-kBeersInf, -kBeersInf};
  lp.row_upper_ = {80, 120};
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 1, 2, 4};
  beers.passModel(lp);
  beers.setOptionValue("solver", kIpmString);
  beers.setOptionValue("presolve", kBeersOffString);
  beers.run();
  BeersInfo info = beers.getInfo();
  if (dev_run) {
    printf("Num primal infeasibilities = %d\n",
           int(info.num_primal_infeasibilities));
    printf("Max primal infeasibility   = %g\n", info.max_primal_infeasibility);
    printf("Sum primal infeasibilities = %g\n",
           info.sum_primal_infeasibilities);
    printf("Num   dual infeasibilities = %d\n",
           int(info.num_dual_infeasibilities));
    printf("Max   dual infeasibility   = %g\n", info.max_dual_infeasibility);
    printf("Sum   dual infeasibilities = %g\n", info.sum_dual_infeasibilities);
  }
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kOptimal);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("dual-objective-max", "[highs_lp_solver]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  BeersLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.sense_ = ObjSense::kMaximize;
  lp.offset_ = 10;
  lp.col_cost_ = {8, 10};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {kBeersInf, kBeersInf};
  lp.row_lower_ = {-kBeersInf, -kBeersInf};
  lp.row_upper_ = {80, 120};
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 1, 2, 4};
  beers.passModel(lp);
  beers.run();
  double dual_objective;
  BeersStatus return_status = beers.getDualObjectiveValue(dual_objective);
  REQUIRE(return_status == BeersStatus::kOk);
  double primal_objective = beers.getInfo().objective_function_value;
  double relative_primal_dual_gap =
      std::fabs(primal_objective - dual_objective) /
      std::max(1.0, std::fabs(primal_objective));
  REQUIRE(relative_primal_dual_gap < 1e-12);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("dual-objective", "[highs_lp_solver]") {
  testDualObjective("avgas");
  testDualObjective("adlittle");
  testDualObjective("etamacro");
  testDualObjective("stair");
}

TEST_CASE("simplex-stats", "[highs_lp_solver]") {
  Beers h;
  const BeersSimplexStats& simplex_stats = h.getSimplexStats();
  h.setOptionValue("output_flag", dev_run);
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/adlittle.mps";
  REQUIRE(h.readModel(model_file) == BeersStatus::kOk);

  REQUIRE(h.run() == BeersStatus::kOk);
  REQUIRE(simplex_stats.valid);
  REQUIRE(simplex_stats.iteration_count == 0);
  REQUIRE(simplex_stats.num_invert == 1);
  REQUIRE(simplex_stats.last_invert_num_el > 0);
  REQUIRE(simplex_stats.last_factored_basis_num_el > 0);
  REQUIRE(simplex_stats.col_aq_density == 0);
  REQUIRE(simplex_stats.row_ep_density == 0);
  REQUIRE(simplex_stats.row_ap_density == 0);
  REQUIRE(simplex_stats.row_DSE_density == 0);
  if (dev_run) h.reportSimplexStats(stdout);

  h.clearSolver();
  h.setOptionValue("presolve", kBeersOffString);
  REQUIRE(h.run() == BeersStatus::kOk);
  REQUIRE(simplex_stats.valid);
  REQUIRE(simplex_stats.iteration_count > 0);
  REQUIRE(simplex_stats.num_invert > 0);
  REQUIRE(simplex_stats.last_invert_num_el > 0);
  REQUIRE(simplex_stats.last_factored_basis_num_el > 0);
  REQUIRE(simplex_stats.col_aq_density > 0);
  REQUIRE(simplex_stats.row_ep_density > 0);
  REQUIRE(simplex_stats.row_ap_density > 0);
  REQUIRE(simplex_stats.row_DSE_density > 0);
  if (dev_run) h.reportSimplexStats(stdout);

  h.resetGlobalScheduler(true);
}

TEST_CASE("use_warm_start", "[highs_lp_solver]") {
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/avgas.mps";
  REQUIRE(h.readModel(model_file) == BeersStatus::kOk);

  h.run();
  BeersInt required_iteration_count = h.getInfo().simplex_iteration_count;
  h.setOptionValue("use_warm_start", false);
  h.run();
  BeersInt iteration_count = h.getInfo().simplex_iteration_count;
  REQUIRE(iteration_count == required_iteration_count);

  h.resetGlobalScheduler(true);
}

bool fileExists(const std::string& file_name) {
  std::ifstream infile(file_name);
  return static_cast<bool>(infile.good());
}

TEST_CASE("highs-files-lp", "[highs_lp_solver]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  const std::string write_solution_file = test_name + ".sol";
  const std::string write_model_file = test_name + ".mps";
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/avgas.mps";
  REQUIRE(h.readModel(model_file) == BeersStatus::kOk);

  h.setOptionValue("solution_file", write_solution_file);
  h.setOptionValue("write_model_file", write_model_file);

  h.run();

  REQUIRE(fileExists(write_model_file));
  REQUIRE(fileExists(write_solution_file));

  h.setOptionValue("solution_file", "");
  h.setOptionValue("write_model_file", "");

  REQUIRE(h.readModel(write_model_file) == BeersStatus::kOk);

  h.run();

  std::remove(write_model_file.c_str());
  std::remove(write_solution_file.c_str());

  h.resetGlobalScheduler(true);
}

TEST_CASE("highs-files-mip", "[highs_lp_solver]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  const std::string write_solution_file = test_name + ".sol";
  const std::string write_model_file = test_name + ".mps";
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/flugpl.mps";
  REQUIRE(h.readModel(model_file) == BeersStatus::kOk);

  h.setOptionValue("solution_file", write_solution_file);
  h.setOptionValue("write_model_file", write_model_file);

  h.run();

  REQUIRE(fileExists(write_model_file));
  REQUIRE(fileExists(write_solution_file));

  h.setOptionValue("solution_file", "");
  h.setOptionValue("write_model_file", "");

  REQUIRE(h.readModel(write_model_file) == BeersStatus::kOk);
  h.setOptionValue("read_solution_file", write_solution_file);
  BeersStatus run_status = h.run();

  REQUIRE(run_status == BeersStatus::kOk);

  std::remove(write_model_file.c_str());
  std::remove(write_solution_file.c_str());

  h.resetGlobalScheduler(true);
}

/*
TEST_CASE("highs-debug-level", "[beers_lp_solver]") {
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/avgas.mps";

  h.readModel(model_file);
  h.setOptionValue("solver", kIpmString);
  h.setOptionValue("beers_debug_level",  1);
  h.run();
  h.setOptionValue("beers_debug_level",  2);
  h.run();
  h.setOptionValue("beers_debug_level",  3);
  h.run();
  h.resetGlobalScheduler(true);
}
*/
TEST_CASE("solver-string", "[highs_lp_solver]") {
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.setOptionValue(kSolverString, "fred") == BeersStatus::kError);
  REQUIRE(h.setOptionValue(kSolverString, kBeersChooseString) ==
          BeersStatus::kOk);
  REQUIRE(h.setOptionValue(kSolverString, kSimplexString) == BeersStatus::kOk);
  REQUIRE(h.setOptionValue(kSolverString, kIpmString) == BeersStatus::kOk);

  REQUIRE(h.setOptionValue(kSolverString, "hipo") == BeersStatus::kError);
  REQUIRE(h.setOptionValue(kSolverString, kIpxString) == BeersStatus::kOk);
  REQUIRE(h.setOptionValue(kSolverString, "pdlp") == BeersStatus::kError);
}

TEST_CASE("choose-lp-solver", "[highs_lp_solver]") {
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/avgas.mps";
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(model_file) == BeersStatus::kOk);

  REQUIRE(h.setOptionValue(kSolverString, kIpmString) == BeersStatus::kOk);
  // h.setOptionValue("output_flag", true);
  h.run();
  REQUIRE(h.getInfo().ipm_iteration_count > 0);

  h.resetGlobalScheduler(true);
}

TEST_CASE("releaseMemory", "[highs_lp_solver]") {
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/avgas.mps";
  Beers h;
  h.setOptionValue("output_flag", dev_run);

  // First solve
  REQUIRE(h.readModel(model_file) == BeersStatus::kOk);
  REQUIRE(h.run() == BeersStatus::kOk);
  REQUIRE(h.getModelStatus() == BeersModelStatus::kOptimal);
  double first_objective = h.getInfo().objective_function_value;

  // Release memory and verify we can solve again
  REQUIRE(h.releaseMemory() == BeersStatus::kOk);

  // Second solve on a different model
  std::string model_file2 =
      std::string(BEERS_DIR) + "/check/instances/adlittle.mps";
  REQUIRE(h.readModel(model_file2) == BeersStatus::kOk);
  REQUIRE(h.run() == BeersStatus::kOk);
  REQUIRE(h.getModelStatus() == BeersModelStatus::kOptimal);
  double second_objective = h.getInfo().objective_function_value;

  // Verify objectives are different (different problems)
  REQUIRE(first_objective != second_objective);

  h.resetGlobalScheduler(true);
}
