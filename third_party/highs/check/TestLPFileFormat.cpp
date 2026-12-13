#include "HCheckConfig.h"
#include "Beers.h"
#include "catch.hpp"
#include "io/filereaderlp/reader.hpp"

const bool dev_run = false;

TEST_CASE("lp-file-format-quad-no-space", "[LpFileFormat]") {
  std::string filename = std::string(BEERS_DIR) + "/check/instances/qcqp.lp";

  // HiGHS cannot handle quadratic constraints as there are in qcqp.lp

  // Test that filereaderlp does not throw an exception
  REQUIRE_NOTHROW(readinstance(filename));

  // Test that HiGHS returns an error when passes a QCQP problem
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  REQUIRE(beers.readModel(filename) == BeersStatus::kError);

  // todo: read the coefficients/variables off the highs model
}
