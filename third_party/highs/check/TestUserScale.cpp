#include <cmath>

#include "HCheckConfig.h"
#include "Beers.h"
#include "catch.hpp"

const bool dev_run = false;
const double inf = kBeersInf;

bool doubleEqual0(const double v0, const double v1) {
  double rel_difference = std::fabs(v0 - v1) / std::max(1.0, std::fabs(v0));
  bool ok = rel_difference < 1e-12;
  if (
      // dev_run &&
      !ok)
    printf("UserScaleDoubleEqual: %g and %g have relative difference = %g\n",
           v0, v1, rel_difference);
  return ok;
}

TEST_CASE("user-scale-after-run", "[highs_user_scale]") {
  const std::string mip_model = "flugpl";  //"rgn";//
  std::string model = "avgas";
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  //    REQUIRE(highs.setOptionValue("presolve", kBeersOffString) ==
  //    BeersStatus::kOk);
  BeersInt num_k = 2;
  if (num_k == 1) model = mip_model;
  for (BeersInt k = 0; k < num_k; k++) {
    std::string filename =
        std::string(BEERS_DIR) + "/check/instances/" + model + ".mps";
    beers.readModel(filename);
    BeersLp unscaled_lp = beers.getLp();

    beers.run();
    double unscaled_objective = beers.getInfo().objective_function_value;

    BeersInt user_bound_scale = 1;
    REQUIRE(beers.setOptionValue("user_bound_scale", user_bound_scale) ==
            BeersStatus::kOk);

    BeersInt user_objective_scale = 4;
    REQUIRE(beers.setOptionValue("user_objective_scale",
                                 user_objective_scale) == BeersStatus::kOk);

    beers.run();

    REQUIRE(beers.getModelStatus() == BeersModelStatus::kOptimal);
    REQUIRE(doubleEqual0(beers.getInfo().objective_function_value,
                         unscaled_objective));

    model = mip_model;
    REQUIRE(beers.setOptionValue("user_bound_scale", 0) == BeersStatus::kOk);
    REQUIRE(beers.setOptionValue("user_objective_scale", 0) ==
            BeersStatus::kOk);
  }

  beers.resetGlobalScheduler(true);
}

TEST_CASE("chip-user-bound-scale", "[highs_user_scale]") {
  Beers beers;
  const BeersSolution& solution = beers.getSolution();
  beers.setOptionValue("output_flag", dev_run);
  beers.setOptionValue("presolve", kBeersOffString);
  BeersLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_cost_ = {10, 25};
  lp.sense_ = ObjSense::kMaximize;
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {inf, inf};
  lp.row_lower_ = {-inf, -inf};
  lp.row_upper_ = {82, 125};
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 1, 2, 4};
  double chip_solution0 = 39;
  double chip_solution1 = 21.5;

  // Pass twice: once for LP; once for MIP
  for (int k = 0; k < 2; k++) {
    beers.passModel(lp);

    beers.run();

    REQUIRE(solution.col_value[0] == chip_solution0);
    REQUIRE(solution.col_value[1] == chip_solution1);

    REQUIRE(beers.setOptionValue("user_bound_scale", 3) == BeersStatus::kOk);

    beers.clearSolver();
    beers.run();
    REQUIRE(solution.col_value[0] == chip_solution0);
    REQUIRE(solution.col_value[1] == chip_solution1);

    REQUIRE(beers.setOptionValue("user_bound_scale", -3) == BeersStatus::kOk);

    beers.clearSolver();
    beers.run();
    REQUIRE(solution.col_value[0] == chip_solution0);
    REQUIRE(solution.col_value[1] == chip_solution1);

    // Add integrality, and change the solution
    lp.integrality_ = {BeersVarType::kInteger, BeersVarType::kInteger};
    chip_solution0 = 40;
    chip_solution1 = 21;
  }
  beers.resetGlobalScheduler(true);
}

TEST_CASE("user-small-cost-scale", "[highs_user_scale]") {
  Beers beers;
  const BeersSolution& solution = beers.getSolution();
  beers.setOptionValue("output_flag", dev_run);
  beers.setOptionValue("presolve", kBeersOffString);
  BeersLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_cost_ = {10, 25};
  lp.sense_ = ObjSense::kMaximize;
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {inf, inf};
  lp.row_lower_ = {-inf, -inf};
  lp.row_upper_ = {80, 120};
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 1, 2, 4};

  BeersInt suggested_objective_scale;
  BeersInt suggested_bound_scale;
  beers.getObjectiveBoundScaling(suggested_objective_scale,
                                 suggested_bound_scale);

  beers.passModel(lp);

  beers.getObjectiveBoundScaling(suggested_objective_scale,
                                 suggested_bound_scale);

  beers.run();
  REQUIRE(solution.col_value[0] == 40);
  REQUIRE(solution.col_value[1] == 20);

  REQUIRE(beers.setOptionValue("user_objective_scale", -30) ==
          BeersStatus::kOk);
  beers.clearSolver();
  beers.run();
  if (dev_run) beers.writeSolution("", 1);
  REQUIRE(solution.col_value[0] == 0);
  REQUIRE(solution.col_value[1] == 0);

  REQUIRE(beers.setOptionValue("user_objective_scale", 0) == BeersStatus::kOk);

  beers.run();
  REQUIRE(solution.col_value[0] == 40);
  REQUIRE(solution.col_value[1] == 20);

  std::string model = "flugpl";
  std::string filename =
      std::string(BEERS_DIR) + "/check/instances/" + model + ".mps";
  beers.readModel(filename);

  REQUIRE(beers.setOptionValue("user_objective_scale", -30) ==
          BeersStatus::kOk);

  beers.run();

  beers.resetGlobalScheduler(true);
}

BeersLp lp0(const double cost, const double bound) {
  // This LP is unbounded and causes assert in presolve!
  BeersLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_cost_ = {cost, -2 * cost};
  lp.col_lower_ = {0, 1e-8};
  lp.col_upper_ = {bound, bound};
  lp.row_lower_ = {-kBeersInf, bound};
  lp.row_upper_ = {bound, kBeersInf};
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 1, 1, -1};
  return lp;
}

BeersLp mip0(const double cost, const double bound) {
  BeersLp lp = lp0(cost, bound);
  lp.integrality_ = {BeersVarType::kInteger, BeersVarType::kContinuous};
  return lp;
}

BeersLp lp1(const double cost, const double col_lower, const double bound) {
  BeersLp lp;
  // Set up the LP
  //
  // min -4C x -7C y
  //
  // st x + y <= 6B; -2B <= x-y
  //
  // b <= [x, y] <= 10*B
  //
  // Optimal minimizer is [2B, 4B] so, if this should scale with B and
  // test the scaling bounds down scenario
  //
  // Optimal maximizer is [b, b] so, if b and B are small (but bigger
  // than B) this should test the "all small bounds" scaled up
  // scenario
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.offset_ = 1e-4;
  lp.col_cost_ = {-4 * cost, -7 * cost};
  lp.col_lower_ = {col_lower, col_lower};
  lp.col_upper_ = {10 * bound, 10 * bound};
  lp.row_lower_ = {-kBeersInf, -2 * bound};
  lp.row_upper_ = {6 * bound, kBeersInf};
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 1, 1, -1};
  return lp;
}

BeersLp mip1(const double cost, const double col_lower, const double bound) {
  BeersLp lp = lp1(cost, col_lower, bound);
  lp.integrality_ = {BeersVarType::kInteger, BeersVarType::kContinuous};
  lp.col_lower_[0] = 0;
  return lp;
}

void testUserScale(Beers& h) {
  h.setOptionValue("user_objective_scale", 0);
  h.setOptionValue("user_bound_scale", 0);
  if (dev_run)
    printf("\n---------------\nWithout user scaling\n---------------\n");
  h.writeModel("");
  h.run();
  h.writeSolution("", 1);
  double unscaled_objective_value = h.getInfo().objective_function_value;
  if (dev_run)
    printf("\n---------------\nWith user scaling\n---------------\n");
  BeersInt suggested_objective_scale;
  BeersInt suggested_bound_scale;
  h.getObjectiveBoundScaling(suggested_objective_scale, suggested_bound_scale);
  if (dev_run)
    printf(
        "Highs::getObjectiveBoundScaling suggested cost / bound scale values "
        "of "
        "%d / %d\n",
        int(suggested_objective_scale), int(suggested_bound_scale));
  const bool has_suggested_scaling =
      suggested_objective_scale || suggested_bound_scale;
  if (!has_suggested_scaling) {
    suggested_objective_scale = 2;
    suggested_bound_scale = 1;
  }

  h.setOptionValue("user_objective_scale", suggested_objective_scale);
  h.setOptionValue("user_bound_scale", suggested_bound_scale);
  h.clearSolver();
  h.run();
  h.writeSolution("", 1);
  REQUIRE(doubleEqual0(unscaled_objective_value,
                       h.getInfo().objective_function_value));
}

void testLp(Beers& h, const double cost, const double col_lower,
            const double bound) {
  BeersLp lp = lp1(cost, col_lower, bound);
  h.passModel(lp);
  testUserScale(h);
  lp.sense_ = ObjSense::kMaximize;
  h.passModel(lp);
  testUserScale(h);
}

void testMip(Beers& h, const double cost, const double col_lower,
             const double bound) {
  BeersLp mip = mip1(cost, col_lower, bound);
  h.passModel(mip);
  testUserScale(h);
  mip.sense_ = ObjSense::kMaximize;
  h.passModel(mip);
  testUserScale(h);
}

TEST_CASE("ill-scaled-model", "[highs_user_scale]") {
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  h.setOptionValue("presolve", kBeersOffString);
  // Preolve on triggers assert
  const bool expose_presolve_bug = false;
  if (expose_presolve_bug) {
    h.setOptionValue("presolve", kBeersOffString);
    h.setOptionValue("presolve_reductions", 0);
    BeersLp lp = mip0(1.0, kBeersInf);
    h.passModel(lp);
    h.run();
  }

  const bool all_test = true;  // false;//
  const bool lp_test = all_test || true;
  const bool mip_test = all_test || false;

  const bool ok_test = all_test || false;
  const double ok_cost = 1.0;
  const double ok_hessian = 1.0;
  const double ok_col_lower = 0.0;
  const double ok_bound = 1.0;

  // If the costs are too small, it becomes a feasibility problem,
  // so don't get the same objective value in testUserScale
  const bool small_cost_test = all_test || false;
  const double small_cost = 0.5e-4;
  const double small_col_lower = 1e-8;
  const double large_cost = 1e8;
  const double large_hessian = 1e4;
  const double large_bound = 1e8;
  if (lp_test) {
    if (ok_test) {
      if (dev_run)
        printf(
            "\n================\nill-scaled-model: LP "
            "test\n================\n");
      testLp(h, ok_cost, ok_col_lower, ok_bound);
    }
    if (small_cost_test) {
      if (dev_run)
        printf(
            "\n================\nill-scaled-model: LP test - small costs and "
            "column LB\n================\n");
      testLp(h, small_cost, small_col_lower, ok_bound);
    }
    if (dev_run)
      printf(
          "\n================\nill-scaled-model: LP test - large "
          "costs\n================\n");
    testLp(h, large_cost, small_col_lower, ok_bound);
    if (dev_run)
      printf(
          "\n================\nill-scaled-model: LP test - large "
          "bounds\n================\n");
    testLp(h, ok_cost, small_col_lower, large_bound);
    if (dev_run)
      printf(
          "\n================\nill-scaled-model: LP test - large costs and "
          "bounds\n================\n");
    testLp(h, large_cost, small_col_lower, large_bound);
  }

  if (mip_test) {
    if (ok_test) {
      if (dev_run)
        printf(
            "\n================\nill-scaled-model: MIP "
            "test\n================\n");
      testMip(h, ok_cost, ok_col_lower, ok_bound);
    }

    if (small_cost_test) {
      if (dev_run)
        printf(
            "\n================\nill-scaled-model: MIP test - small costs and "
            "column LB\n================\n");
      testMip(h, small_cost, small_col_lower, ok_bound);
    }
    if (dev_run)
      printf(
          "\n================\nill-scaled-model: MIP test - large "
          "costs\n================\n");
    testMip(h, large_cost, small_col_lower, ok_bound);
    if (dev_run)
      printf(
          "\n================\nill-scaled-model: MIP test - large "
          "bounds\n================\n");
    testMip(h, ok_cost, small_col_lower, large_bound);
    if (dev_run)
      printf(
          "\n================\nill-scaled-model: MIP test - large costs and "
          "bounds\n================\n");
    testMip(h, large_cost, small_col_lower, large_bound);
  }

  h.resetGlobalScheduler(true);
}
