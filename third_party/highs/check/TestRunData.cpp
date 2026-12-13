#include <cstdio>

#include "HCheckConfig.h"
#include "Beers.h"
#include "catch.hpp"
#include "io/HMPSIO.h"

const bool dev_run = false;

TEST_CASE("highs-run-data", "[beers_run_data]") {
  Beers h;
  if (!dev_run) h.setOptionValue("output_flag", false);
  const BeersRunData& beers_run_data = h.getRunData();

  auto testRunData = [&](const std::string& filename) {
    BeersStatus return_status = h.readModel(filename);
    REQUIRE(return_status == BeersStatus::kOk);

    BeersRunDataType beers_run_data_type;
    return_status = h.getRunDataType("presolved_num_col", beers_run_data_type);
    REQUIRE(return_status == BeersStatus::kError);
    return_status =
        h.getRunDataType("presolved_model_num_col", beers_run_data_type);
    REQUIRE(return_status == BeersStatus::kOk);
    REQUIRE(beers_run_data_type == BeersRunDataType::kInt);

    return_status = h.getRunDataType("presolving_time", beers_run_data_type);
    REQUIRE(return_status == BeersStatus::kError);
    return_status = h.getRunDataType("presolve_time", beers_run_data_type);
    REQUIRE(return_status == BeersStatus::kOk);
    REQUIRE(beers_run_data_type == BeersRunDataType::kDouble);

    // Run data not valid before run()
    BeersInt presolved_model_num_col;
    return_status =
        h.getRunDataValue("presolved_model_num_col", presolved_model_num_col);
    REQUIRE(return_status == BeersStatus::kWarning);

    return_status = h.run();
    REQUIRE(return_status == BeersStatus::kOk);

    // Wrong name for objective
    return_status =
        h.getRunDataValue("presolved_num_col", presolved_model_num_col);
    REQUIRE(return_status == BeersStatus::kError);

    // Right name for objective
    return_status =
        h.getRunDataValue("presolved_model_num_col", presolved_model_num_col);
    REQUIRE(return_status == BeersStatus::kOk);

    if (dev_run)
      printf("From getRunDataValue: presolved_model_num_col = %d\n",
             int(presolved_model_num_col));

    double presolve_time;
    // Wrong name for simplex iteration count
    return_status = h.getRunDataValue("presolving_time", presolve_time);
    REQUIRE(return_status == BeersStatus::kError);

    // Right name for presolve time
    return_status = h.getRunDataValue("presolve_time", presolve_time);
    REQUIRE(return_status == BeersStatus::kOk);

    const BeersModelStatus model_status = h.getModelStatus();
    if (dev_run) {
      printf("From getModelStatus: model_status = %s\n",
             h.modelStatusToString(model_status).c_str());
      printf("From getRunData: presolved_model_num_col = %d\n",
             int(beers_run_data.presolved_model_num_col));
      printf("From getRunData: presolved_model_num_row = %d\n",
             int(beers_run_data.presolved_model_num_row));
      printf("From getRunData: presolved_model_num_nz  = %d\n",
             int(beers_run_data.presolved_model_num_nz));
      if (!h.getLp().isMip())
        printf(
            "From getRunData: num_simplex_iterations_after_postsolve  = %d\n",
            int(beers_run_data.num_simplex_iterations_after_postsolve));
      printf("From getRunData:  presolve_time = %g\n",
             beers_run_data.presolve_time);
      printf("From getRunData:     solve_time = %g\n",
             beers_run_data.solve_time);
      printf("From getRunData: postsolve_time = %g\n",
             beers_run_data.postsolve_time);
    }
    REQUIRE(beers_run_data.presolved_model_num_col >= 0);
    REQUIRE(beers_run_data.presolved_model_num_row >= 0);
    REQUIRE(beers_run_data.presolved_model_num_nz >= 0);
    if (!h.getLp().isMip())
      REQUIRE(beers_run_data.num_simplex_iterations_after_postsolve == 0);
    REQUIRE(beers_run_data.presolve_time >= 0);
    REQUIRE(beers_run_data.solve_time >= 0);
    REQUIRE(beers_run_data.postsolve_time >= 0);
  };

  std::string filename;
  filename = std::string(BEERS_DIR) + "/check/instances/adlittle.mps";
  testRunData(filename);

  filename = std::string(BEERS_DIR) + "/check/instances/egout-ac.mps";
  testRunData(filename);

  // Doesn't work for MIPs yet, but wait until profiling is merged in
  // to avoid conflicts
  //
  //  filename = std::string(BEERS_DIR) + "/check/instances/flugpl.mps";
  //  testRunData(filename);

  h.resetGlobalScheduler(true);
}
