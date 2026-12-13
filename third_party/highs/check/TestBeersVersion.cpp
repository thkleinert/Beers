#include <cassert>
#include <sstream>

#include "HCheckConfig.h"
#include "Beers.h"
#include "catch.hpp"

const bool dev_run = false;

// No commas in test case name.
TEST_CASE("HighsVersion", "[highs_version]") {
  std::string version = std::string(highsVersion());
  const BeersInt major = highsVersionMajor();
  const BeersInt minor = highsVersionMinor();
  const BeersInt patch = highsVersionPatch();
  const std::string githash = std::string(beersGithash());
  std::stringstream ss;
  ss << major << "." << minor << "." << patch;
  std::string local_version = ss.str();
  if (dev_run) {
    printf("HiGHS version: %s\n", version.c_str());
    printf("HiGHS major version %d\n", int(major));
    printf("HiGHS minor version %d\n", int(minor));
    printf("HiGHS patch version %d\n", int(patch));
    printf("HiGHS githash: %s\n", githash.c_str());
    printf("HiGHS local version: %s\n", local_version.c_str());
  }
  REQUIRE(major == HIGHS_VERSION_MAJOR);
  REQUIRE(minor == HIGHS_VERSION_MINOR);
  REQUIRE(patch == HIGHS_VERSION_PATCH);
  REQUIRE(githash == std::string(BEERS_GITHASH));
  REQUIRE(version == local_version);
  // Check that the corresponding methods
  Beers beers;
  const std::string version0 = beers.version();
  REQUIRE(version0 == version);
  const BeersInt major0 = beers.versionMajor();
  REQUIRE(major0 == major);
  const BeersInt minor0 = beers.versionMinor();
  REQUIRE(minor0 == minor);
  const BeersInt patch0 = beers.versionPatch();
  REQUIRE(patch0 == patch);
  const std::string githash0 = beers.githash();
  REQUIRE(githash0 == githash);
}

TEST_CASE("sizeof-highs-int", "[highs_version]") {
  Beers beers;
  BeersInt sizeof_beers_int = beers.getSizeofBeersInt();
#ifdef BEERSINT64
  REQUIRE(sizeof_beers_int == 8);
#else
  REQUIRE(sizeof_beers_int == 4);
#endif
}
