#include "HCheckConfig.h"
#include "Beers.h"
#include "catch.hpp"

const bool dev_run = false;
const double double_equal_tolerance = 1e-5;

TEST_CASE("tsp-p01", "[beers_test_tsp_solver]") {
  std::string filename;
  filename = std::string(BEERS_DIR) + "/check/instances/p01.mps";
  const double optimal_obective_value = 263;
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  beers.readModel(filename);
  beers.run();
  REQUIRE(beers.getObjectiveValue() == optimal_obective_value);

  beers.resetGlobalScheduler(true);
}
