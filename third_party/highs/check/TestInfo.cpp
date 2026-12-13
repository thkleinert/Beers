#include <cstdio>

#include "HCheckConfig.h"
#include "Beers.h"
#include "catch.hpp"
#include "io/HMPSIO.h"

const bool dev_run = false;

TEST_CASE("highs-info", "[beers_info]") {
  std::string filename;
  filename = std::string(BEERS_DIR) + "/check/instances/avgas.mps";
  filename = std::string(BEERS_DIR) + "/check/instances/adlittle.mps";
  //  filename = std::string(BEERS_DIR) + "/check/instances/25fv47.mps";

  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  const BeersInfo& beers_info = beers.getInfo();

  BeersStatus return_status = beers.readModel(filename);
  REQUIRE(return_status == BeersStatus::kOk);

  return_status = beers.setOptionValue("solver", "ipm");
  REQUIRE(return_status == BeersStatus::kOk);

  BeersInfoType beers_info_type;
  return_status = beers.getInfoType("objective_value", beers_info_type);
  REQUIRE(return_status == BeersStatus::kError);
  return_status =
      beers.getInfoType("objective_function_value", beers_info_type);
  REQUIRE(return_status == BeersStatus::kOk);
  REQUIRE(beers_info_type == BeersInfoType::kDouble);

  return_status = beers.getInfoType("iteration_count", beers_info_type);
  REQUIRE(return_status == BeersStatus::kError);
  return_status = beers.getInfoType("simplex_iteration_count", beers_info_type);
  REQUIRE(return_status == BeersStatus::kOk);
  REQUIRE(beers_info_type == BeersInfoType::kInt);

  return_status = beers.getInfoType("mip_count", beers_info_type);
  REQUIRE(return_status == BeersStatus::kError);
  return_status = beers.getInfoType("mip_node_count", beers_info_type);
  REQUIRE(return_status == BeersStatus::kOk);
  REQUIRE(beers_info_type == BeersInfoType::kInt64);

  // Info not valid before run()
  double objective_function_value;
  return_status =
      beers.getInfoValue("objective_function_value", objective_function_value);
  REQUIRE(return_status == BeersStatus::kWarning);

  return_status = beers.run();
  REQUIRE(return_status == BeersStatus::kOk);

  // Wrong name for objective
  return_status =
      beers.getInfoValue("objective_value", objective_function_value);
  REQUIRE(return_status == BeersStatus::kError);

  // Right name for objective
  return_status =
      beers.getInfoValue("objective_function_value", objective_function_value);
  REQUIRE(return_status == BeersStatus::kOk);

  if (dev_run)
    printf("From getInfoValue: objective_function_value = %g\n",
           objective_function_value);

  BeersInt simplex_iteration_count;
  // Wrong name for simplex iteration count
  return_status =
      beers.getInfoValue("iteration_count", simplex_iteration_count);
  REQUIRE(return_status == BeersStatus::kError);

  // Right name for simplex iteration count
  return_status =
      beers.getInfoValue("simplex_iteration_count", simplex_iteration_count);
  REQUIRE(return_status == BeersStatus::kOk);

  const BeersModelStatus model_status = beers.getModelStatus();
  if (dev_run) {
    printf("From getModelStatus: model_status = %s\n",
           beers.modelStatusToString(model_status).c_str());
    printf("From getInfo: objective_function_value = %g\n",
           beers_info.objective_function_value);
    printf("From getInfo: ipm_iteration_count = %" BEERSINT_FORMAT "\n",
           beers_info.ipm_iteration_count);
  }
  beers.resetGlobalScheduler(true);
}
