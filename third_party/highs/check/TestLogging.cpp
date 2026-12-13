#include <cstdio>

#include "HCheckConfig.h"
#include "Beers.h"
#include "catch.hpp"

const bool dev_run = false;

TEST_CASE("logging", "[highs_logging]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  const std::string log_file = test_name + ".log";
  std::string model;
  std::string model_file;
  BeersStatus return_status;

  model = "avgas";
  model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".mps";

  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  // By default, initial output is just to to console
  return_status = beers.readModel(model_file);
  REQUIRE(return_status == BeersStatus::kOk);

  // Setting log_file to a non-empty string opens the file
  beers.setOptionValue(kLogFileString, log_file);

  return_status = beers.run();
  REQUIRE(return_status == BeersStatus::kOk);

  // Setting log_file to an empty string closes the file and prevents
  // further logging to file
  beers.setOptionValue(kLogFileString, "");

  // Setting log_to_console false suppresses logging to console
  beers.setOptionValue("log_to_console", false);
  // Writing out the the info should puroduce no output to console or file
  beers.run();

  // Setting log_to_console true restores logging to console
  beers.setOptionValue("log_to_console", true);
  if (dev_run) printf("After setting log_to_console = true\n");
  // Writing out the the info should puroduce output to console
  beers.run();

  if (!dev_run) std::remove(log_file.c_str());

  beers.resetGlobalScheduler(true);
}

TEST_CASE("no-logging", "[highs_logging]") {
  std::string model;
  std::string model_file;
  std::string log_file;
  BeersStatus return_status;

  model = "adlittle";
  model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".mps";

  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  return_status = beers.readModel(model_file);
  REQUIRE(return_status == BeersStatus::kOk);

  return_status = beers.run();
  REQUIRE(return_status == BeersStatus::kOk);

  beers.resetGlobalScheduler(true);
}
