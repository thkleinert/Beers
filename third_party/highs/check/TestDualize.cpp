#include "HCheckConfig.h"
#include "Beers.h"
#include "catch.hpp"

const double inf = kBeersInf;
const bool dev_run = false;
const double double_equal_tolerance = 1e-5;

void detailedOutput(Beers& beers);
void dualizeTest(Beers& beers);
void simpleTest(Beers& beers);
void fixedColumnTest(Beers& beers);
void freeColumnTest(Beers& beers);
void colUpperBoundTest(Beers& beers);
void rowUpperBoundTest(Beers& beers);
void distillationTest(Beers& beers);
BeersLp distillationLp();
void instanceTest(Beers& beers, const std::string model_name);

TEST_CASE("Dualize", "[beers_test_dualize]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  // simpleTest(highs);
  // distillationTest(highs);
  // freeColumnTest(highs);
  // fixedColumnTest(highs);
  //  colUpperBoundTest(highs);
  //  rowUpperBoundTest(highs);
  //  instanceTest(highs, "avgas");
  //  instanceTest(highs, "afiro");
  //  instanceTest(highs, "adlittle");
  instanceTest(beers, "25fv47");
  beers.resetGlobalScheduler(true);
}

void dualizeTest(Beers& beers) {
  const BeersInfo& info = beers.getInfo();
  beers.setOptionValue("presolve", "off");
  beers.setOptionValue("simplex_dualize_strategy", kBeersOptionOff);
  beers.setBasis();
  beers.run();
  //  if (dev_run) highs.writeSolution("", true);
  double primal_objective = info.objective_function_value;
  beers.setOptionValue("simplex_dualize_strategy", kBeersOptionOn);
  beers.setBasis();
  //  detailedOutput(highs);
  beers.run();
  // if (dev_run) highs.writeSolution("", true);
  double dual_objective = info.objective_function_value;
  double dl = fabs(primal_objective - dual_objective);
  REQUIRE(dl < double_equal_tolerance);
}

BeersLp distillationLp() {
  BeersLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 3;
  lp.col_cost_ = {8, 10};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {inf, inf};
  lp.row_lower_ = {7, 12, 6};
  lp.row_upper_ = {inf, inf, inf};
  lp.a_matrix_.start_ = {0, 3, 6};
  lp.a_matrix_.index_ = {0, 1, 2, 0, 1, 2};
  lp.a_matrix_.value_ = {2, 3, 2, 2, 4, 1};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  return lp;
}

void detailedOutput(Beers& beers) {
  if (!dev_run) return;
  beers.setOptionValue("output_flag", true);
  beers.setOptionValue("log_dev_level", 1);
  beers.setOptionValue("beers_debug_level", 2);
}

void simpleTest(Beers& beers) {
  BeersModel model;
  BeersLp& lp = model.lp_;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {2, 1};
  lp.col_lower_ = {1, 0};
  lp.col_upper_ = {inf, inf};
  lp.row_lower_ = {2};
  lp.row_upper_ = {inf};
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1, 1};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  beers.passModel(model);
  dualizeTest(beers);
  beers.clear();
}

void distillationTest(Beers& beers) {
  BeersModel model;
  model.lp_ = distillationLp();
  beers.passModel(model);
  dualizeTest(beers);

  double x0_lower = 3;
  if (dev_run) printf("\nGive a lower bound on x0 of %g\n", x0_lower);
  beers.changeColBounds(0, x0_lower, inf);
  dualizeTest(beers);

  double x1_upper = 0.5;
  if (dev_run) printf("\nGive an upper bound on x1 of %g\n", x1_upper);
  beers.changeColBounds(1, -inf, x1_upper);
  dualizeTest(beers);

  beers.clear();
}

void freeColumnTest(Beers& beers) {
  BeersModel model;
  BeersLp& lp = model.lp_;
  lp = distillationLp();
  if (dev_run) printf("\nFree column 1 of distillation\n");
  lp.col_lower_[1] = -inf;
  beers.passModel(model);
  dualizeTest(beers);
  beers.clear();
}

void fixedColumnTest(Beers& beers) {
  BeersModel model;
  BeersLp& lp = model.lp_;
  lp = distillationLp();
  double x0_fixed = 1;
  if (dev_run) printf("\nFix column 0 of distillation to be %g\n", x0_fixed);
  lp.col_lower_[0] = x0_fixed;
  lp.col_upper_[0] = x0_fixed;
  beers.passModel(model);
  dualizeTest(beers);
  beers.clear();
}

void colUpperBoundTest(Beers& beers) {
  BeersModel model;
  BeersLp& lp = model.lp_;
  lp = distillationLp();
  double col1_upper = 1;
  if (dev_run) printf("\nGive an upper bound on col 1 of %g\n", col1_upper);
  lp.col_upper_[1] = col1_upper;
  // Needs reduced lower bound for feasiblilty
  //  double col2_lower = 5.7; lp.col_lower_[2] = col2_lower;
  beers.passModel(model);
  dualizeTest(beers);
}

void rowUpperBoundTest(Beers& beers) {
  BeersModel model;
  BeersLp& lp = model.lp_;
  lp = distillationLp();
  double row0_upper = 7.1;
  if (dev_run) printf("\nGive an upper bound on row 0 of %g\n", row0_upper);
  lp.row_upper_[0] = row0_upper;
  // Needs reduced lower bound for feasiblilty
  double row2_lower = 5.7;
  lp.row_lower_[2] = row2_lower;
  beers.passModel(model);
  dualizeTest(beers);
}

void instanceTest(Beers& beers, const std::string model_name) {
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/" + model_name + ".mps";
  if (dev_run) printf("\nSolving model %s\n", model_name.c_str());
  REQUIRE(beers.readModel(model_file) == BeersStatus::kOk);
  dualizeTest(beers);
}
