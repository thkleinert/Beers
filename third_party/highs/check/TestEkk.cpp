#include "HCheckConfig.h"
#include "Beers.h"
#include "SpecialLps.h"
#include "catch.hpp"
#include "lp_data/HConst.h"

const bool dev_run = false;

void ekk_solve(Beers& beers, std::string presolve,
               const BeersModelStatus require_model_status,
               const double require_optimal_objective = 0) {
  SpecialLps special_lps;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  const BeersInfo& info = beers.getInfo();

  REQUIRE(beers.setOptionValue("simplex_strategy", kSimplexStrategyDual) ==
          BeersStatus::kOk);

  REQUIRE(beers.setOptionValue("presolve", presolve) == BeersStatus::kOk);

  REQUIRE(beers.setBasis() == BeersStatus::kOk);

  REQUIRE(beers.run() == BeersStatus::kOk);

  REQUIRE(beers.getModelStatus() == require_model_status);

  if (require_model_status == BeersModelStatus::kOptimal) {
    REQUIRE(special_lps.objectiveOk(info.objective_function_value,
                                    require_optimal_objective, dev_run));
  }

  REQUIRE(beers.resetOptions() == BeersStatus::kOk);
  beers.setOptionValue("output_flag", dev_run);

  beers.resetGlobalScheduler(true);
}

void ekk_distillation(Beers& beers) {
  SpecialLps special_lps;
  special_lps.reportLpName("distillation", dev_run);
  BeersLp lp;
  BeersModelStatus require_model_status;
  double optimal_objective;
  special_lps.distillationLp(lp, require_model_status, optimal_objective);
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
  ekk_solve(beers, "on", require_model_status, optimal_objective);
}

void ekk_blending(Beers& beers) {
  SpecialLps special_lps;
  special_lps.reportLpName("blending", dev_run);
  BeersLp lp;
  BeersModelStatus require_model_status;
  double optimal_objective;
  special_lps.blendingLp(lp, require_model_status, optimal_objective);
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
  ekk_solve(beers, "on", require_model_status, optimal_objective);
}

void ekk_scipLpi3(Beers& beers) {
  SpecialLps special_lps;
  special_lps.reportLpName("scipLpi3", dev_run);
  BeersLp lp;
  BeersModelStatus require_model_status;
  special_lps.scipLpi3Lp(lp, require_model_status);
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
  ekk_solve(beers, "off", require_model_status);
}

TEST_CASE("Ekk", "[highs_test_ekk]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  BeersLp lp;
  const bool from_file = true;
  if (from_file) {
    std::string model_file =
        std::string(BEERS_DIR) + "/check/instances/25fv47.mps";
    // "/check/instances/adlittle.mps";
    REQUIRE(beers.readModel(model_file) == BeersStatus::kOk);

    REQUIRE(beers.setOptionValue("simplex_strategy", kSimplexStrategyDual) ==
            BeersStatus::kOk);
    if (dev_run)
      beers.setOptionValue("log_dev_level", kBeersLogDevLevelDetailed);
    REQUIRE(beers.run() == BeersStatus::kOk);
  } else {
    //    ekk_distillation(highs);
    ekk_blending(beers);
    //    ekk_scipLpi3(highs);
  }

  beers.resetGlobalScheduler(true);
}

TEST_CASE("EkkPrimal-all", "[highs_test_ekk]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  ekk_distillation(beers);
  ekk_blending(beers);
}
