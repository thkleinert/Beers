#include "HCheckConfig.h"
#include "catch.hpp"
#include "lp_data/BeersLp.h"
#include "lp_data/BeersStatus.h"

const bool dev_run = false;

// No commas in test case name.
TEST_CASE("correct-print-status", "[beers_data]") {
  std::string str = beersStatusToString(BeersStatus::kOk);
  REQUIRE(str == "OK");
}
