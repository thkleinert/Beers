#include "HCheckConfig.h"
#include "Beers.h"
#include "SpecialLps.h"
#include "catch.hpp"
#include "lp_data/HConst.h"

const bool dev_run = false;  // true;  //
const double zero_ray_value_tolerance = 1e-14;

void reportRay(std::string message, BeersInt dim, double* computed,
               double* expected) {
  printf("%s    computed", message.c_str());
  if (expected) printf("    expected");
  printf("\n");
  for (BeersInt iX = 0; iX < dim; iX++) {
    printf("%3" BEERSINT_FORMAT " %11.4g", iX, computed[iX]);
    if (expected) printf(" %11.4g", expected[iX]);
    printf("\n");
  }
}

bool checkRayDirection(const BeersInt dim, const vector<double>& ray_value,
                       const vector<double>& expected_ray_value) {
  bool ray_ok = true;
  BeersInt from_ix = -1;
  for (BeersInt ix = 0; ix < dim; ix++) {
    if (fabs(expected_ray_value[ix]) > zero_ray_value_tolerance) {
      // Found a nonzero in the expected ray values
      from_ix = ix;
      break;
    } else {
      // Found a zero in the expected ray values, so make sure that
      // the ray value is also zero
      if (fabs(ray_value[ix]) > zero_ray_value_tolerance) {
        ray_ok = false;
        break;
      }
    }
  }
  if (!ray_ok) return ray_ok;
  if (from_ix < 0) return ray_ok;
  double scale = ray_value[from_ix] / expected_ray_value[from_ix];
  for (BeersInt ix = from_ix + 1; ix < dim; ix++) {
    double scaled_expected_ray_value = expected_ray_value[ix] * scale;
    if (fabs(ray_value[ix] - scaled_expected_ray_value) >
        zero_ray_value_tolerance) {
      ray_ok = false;
      break;
    }
  }
  return ray_ok;
}

bool checkDualUnboundednessDirection(
    Beers& beers, const vector<double>& dual_unboundedness_direction_value) {
  const BeersLp& lp = beers.getLp();
  BeersInt numCol = lp.num_col_;
  double dual_unboundedness_direction_error_norm = 0;
  const vector<double>& colLower = lp.col_lower_;
  const vector<double>& colUpper = lp.col_upper_;
  //  const vector<double>& rowLower = lp.row_lower_;
  //  const vector<double>& rowUpper = lp.row_upper_;
  const vector<BeersBasisStatus>& col_status = beers.getBasis().col_status;
  //  const vector<BeersBasisStatus>& row_status = highs.getBasis().row_status;
  for (BeersInt iCol = 0; iCol < numCol; iCol++) {
    // Nothing to check if basic or fixed (so value can be anything)
    if (col_status[iCol] == BeersBasisStatus::kBasic ||
        colLower[iCol] == colUpper[iCol])
      continue;
    if (col_status[iCol] == BeersBasisStatus::kLower) {
      // At lower bound so value should be non-positive
      if (dual_unboundedness_direction_value[iCol] > 0) {
        dual_unboundedness_direction_error_norm +=
            fabs(dual_unboundedness_direction_value[iCol]);
        if (dual_unboundedness_direction_value[iCol] >
                zero_ray_value_tolerance &&
            dev_run)
          printf("Col %3" BEERSINT_FORMAT
                 " is at lower bound so dual step should be "
                 "non-positive, and is %g\n",
                 iCol, dual_unboundedness_direction_value[iCol]);
      }
    } else if (col_status[iCol] == BeersBasisStatus::kUpper) {
      // At upper bound so value should be non-negative
      if (dual_unboundedness_direction_value[iCol] < 0) {
        dual_unboundedness_direction_error_norm +=
            fabs(dual_unboundedness_direction_value[iCol]);
        if (dual_unboundedness_direction_value[iCol] <
                -zero_ray_value_tolerance &&
            dev_run)
          printf("Col %3" BEERSINT_FORMAT
                 " is at upper bound so dual step should be "
                 "non-negative, and is %g\n",
                 iCol, dual_unboundedness_direction_value[iCol]);
      }
    } else {
      // Free so value should be zero
      assert(col_status[iCol] == BeersBasisStatus::kZero);
      if (fabs(dual_unboundedness_direction_value[iCol]) > 0) {
        dual_unboundedness_direction_error_norm +=
            fabs(dual_unboundedness_direction_value[iCol]);
        if (fabs(dual_unboundedness_direction_value[iCol]) >
                zero_ray_value_tolerance &&
            dev_run)
          printf("Col %3" BEERSINT_FORMAT
                 " is free so dual step should be zero, and is %g\n",
                 iCol, dual_unboundedness_direction_value[iCol]);
      }
    }
  }
  if (dev_run)
    printf(
        "checkDualUnboundednessDirection: "
        "dual_unboundedness_direction_error_norm = %g\n",
        dual_unboundedness_direction_error_norm);
  return dual_unboundedness_direction_error_norm < 1e-6;
}

bool checkDualRayValue(Beers& beers, const vector<double>& dual_ray_value) {
  const BeersLp& lp = beers.getLp();
  BeersInt numCol = lp.num_col_;
  BeersInt numRow = lp.num_row_;
  double ray_error_norm = 0;
  const vector<double>& rowLower = lp.row_lower_;
  const vector<double>& rowUpper = lp.row_upper_;
  const vector<BeersBasisStatus>& col_status = beers.getBasis().col_status;
  const vector<BeersBasisStatus>& row_status = beers.getBasis().row_status;
  vector<double> dual_unboundedness_direction_value;
  dual_unboundedness_direction_value.assign(numCol, 0.0);
  for (BeersInt iCol = 0; iCol < numCol; iCol++) {
    if (col_status[iCol] == BeersBasisStatus::kBasic) continue;
    // Get the tableau row entry for this nonbasic column
    for (BeersInt iEl = lp.a_matrix_.start_[iCol];
         iEl < lp.a_matrix_.start_[iCol + 1]; iEl++)
      dual_unboundedness_direction_value[iCol] +=
          dual_ray_value[lp.a_matrix_.index_[iEl]] * lp.a_matrix_.value_[iEl];
  }
  bool check_ok = checkDualUnboundednessDirection(
      beers, dual_unboundedness_direction_value);
  if (!check_ok) return check_ok;
  for (BeersInt iRow = 0; iRow < numRow; iRow++) {
    if (row_status[iRow] == BeersBasisStatus::kBasic ||
        rowLower[iRow] == rowUpper[iRow])
      continue;
    if (row_status[iRow] == BeersBasisStatus::kLower) {
      // At lower bound so value should be non-negative
      if (dual_ray_value[iRow] < 0) {
        ray_error_norm += fabs(dual_ray_value[iRow]);
        if (dual_ray_value[iRow] < -zero_ray_value_tolerance && dev_run)
          printf("Row %3" BEERSINT_FORMAT
                 " is at lower bound so dual step should be "
                 "non-negative, and is %g\n",
                 iRow, dual_ray_value[iRow]);
      }
    } else if (row_status[iRow] == BeersBasisStatus::kUpper) {
      // At upper bound so value should be non-positive
      if (dual_ray_value[iRow] > 0) {
        ray_error_norm += fabs(dual_ray_value[iRow]);
        if (dual_ray_value[iRow] > zero_ray_value_tolerance && dev_run)
          printf("Row %3" BEERSINT_FORMAT
                 " is at upper bound so dual step should be "
                 "non-positive, and is %g\n",
                 iRow, dual_ray_value[iRow]);
      }
    } else {
      // Free so value should be zero
      assert(row_status[iRow] == BeersBasisStatus::kZero);
      if (fabs(dual_ray_value[iRow]) > 0) {
        ray_error_norm += fabs(dual_ray_value[iRow]);
        if (fabs(dual_ray_value[iRow]) > zero_ray_value_tolerance && dev_run)
          printf("Row %3" BEERSINT_FORMAT
                 " is free so dual step should be zero, and is %g\n",
                 iRow, dual_ray_value[iRow]);
      }
    }
  }
  if (dev_run)
    printf("checkDualRayValue: ray_error_norm = %g\n", ray_error_norm);
  return ray_error_norm < 1e-6;
}

bool checkPrimalRayValue(Beers& beers, const vector<double>& primal_ray_value) {
  const BeersLp& lp = beers.getLp();
  BeersInt numCol = lp.num_col_;
  BeersInt numRow = lp.num_row_;
  double ray_error_norm = 0;
  const vector<double>& colLower = lp.col_lower_;
  const vector<double>& colUpper = lp.col_upper_;
  const vector<double>& rowLower = lp.row_lower_;
  const vector<double>& rowUpper = lp.row_upper_;
  double dual_feasibility_tolerance;
  beers.getOptionValue("dual_feasibility_tolerance",
                       dual_feasibility_tolerance);
  vector<double> row_ray_value;
  row_ray_value.assign(numRow, 0.0);
  for (BeersInt iCol = 0; iCol < numCol; iCol++) {
    for (BeersInt iEl = lp.a_matrix_.start_[iCol];
         iEl < lp.a_matrix_.start_[iCol + 1]; iEl++)
      row_ray_value[lp.a_matrix_.index_[iEl]] +=
          primal_ray_value[iCol] * lp.a_matrix_.value_[iEl];
  }
  for (BeersInt iCol = 0; iCol < numCol; iCol++) {
    if (primal_ray_value[iCol] > 0) {
      // Upper bound must be infinite
      if (colUpper[iCol] < kBeersInf) {
        ray_error_norm += fabs(primal_ray_value[iCol]);
        if (primal_ray_value[iCol] > zero_ray_value_tolerance && dev_run)
          printf("Column %" BEERSINT_FORMAT
                 " has primal ray value %g and finite upper bound of "
                 "%g\n",
                 iCol, primal_ray_value[iCol], colUpper[iCol]);
      }
    } else if (primal_ray_value[iCol] < 0) {
      // Lower bound must be infinite
      if (colLower[iCol] > -kBeersInf) {
        ray_error_norm += fabs(primal_ray_value[iCol]);
        if (primal_ray_value[iCol] < -zero_ray_value_tolerance && dev_run)
          printf("Column %" BEERSINT_FORMAT
                 " has primal ray value %g and finite lower bound of "
                 "%g\n",
                 iCol, primal_ray_value[iCol], colLower[iCol]);
      }
    }
  }
  for (BeersInt iRow = 0; iRow < numRow; iRow++) {
    if (row_ray_value[iRow] > 0) {
      // Upper bound must be infinite
      if (rowUpper[iRow] > kBeersInf) {
        ray_error_norm += fabs(row_ray_value[iRow]);
        if (row_ray_value[iRow] > zero_ray_value_tolerance && dev_run)
          printf("Row %" BEERSINT_FORMAT
                 " has primal ray value %g and finite upper bound of %g\n",
                 iRow, row_ray_value[iRow], rowUpper[iRow]);
      }
    } else if (row_ray_value[iRow] < -0) {
      // Lower bound must be infinite
      if (rowLower[iRow] > -kBeersInf) {
        ray_error_norm += fabs(row_ray_value[iRow]);
        if (row_ray_value[iRow] < -zero_ray_value_tolerance && dev_run)
          printf("Row %" BEERSINT_FORMAT
                 " has primal ray value %g and finite lower bound of %g\n",
                 iRow, row_ray_value[iRow], rowLower[iRow]);
      }
    }
  }
  if (dev_run)
    printf("checkPrimalRayValue: ray_error_norm = %g\n", ray_error_norm);
  return ray_error_norm < 1e-6;
}

void testInfeasibleMpsLp(const std::string model,
                         const bool has_dual_ray_ = true) {
  std::string model_file;
  BeersLp lp;
  BeersModelStatus require_model_status;
  bool has_dual_ray;
  bool has_primal_ray;
  vector<double> dual_ray_value;
  vector<double> primal_ray_value;
  vector<double> dual_unboundedness_direction_value;

  Beers beers;
  if (!dev_run) {
    beers.setOptionValue("output_flag", false);
  } else {
    beers.setOptionValue("log_dev_level", 2);
  }

  REQUIRE(beers.setOptionValue("presolve", "off") == BeersStatus::kOk);

  // Test dual ray for infeasible LP
  model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".mps";
  require_model_status = BeersModelStatus::kInfeasible;
  REQUIRE(beers.readModel(model_file) == BeersStatus::kOk);
  lp = beers.getLp();
  REQUIRE(beers.setBasis() == BeersStatus::kOk);
  REQUIRE(beers.run() == BeersStatus::kOk);
  REQUIRE(beers.getModelStatus() == require_model_status);

  // Check that there is a dual ray
  dual_ray_value.resize(lp.num_row_);
  REQUIRE(beers.getDualRay(has_dual_ray) == BeersStatus::kOk);
  REQUIRE(has_dual_ray == has_dual_ray_);
  REQUIRE(beers.getDualRay(has_dual_ray, dual_ray_value.data()) ==
          BeersStatus::kOk);
  REQUIRE(has_dual_ray == has_dual_ray_);
  REQUIRE(checkDualRayValue(beers, dual_ray_value));
  // Now check dual unboundedness direction
  dual_unboundedness_direction_value.resize(lp.num_col_);
  bool has_dual_unboundedness_direction;
  REQUIRE(beers.getDualUnboundednessDirection(
              has_dual_unboundedness_direction,
              dual_unboundedness_direction_value.data()) == BeersStatus::kOk);
  REQUIRE(has_dual_unboundedness_direction);
  REQUIRE(checkDualUnboundednessDirection(beers,
                                          dual_unboundedness_direction_value));

  // Check that there is no primal ray
  REQUIRE(beers.getPrimalRay(has_primal_ray) == BeersStatus::kOk);
  REQUIRE(!has_primal_ray);
  // ... even if forcing
  primal_ray_value.resize(lp.num_col_);
  REQUIRE(beers.getPrimalRay(has_primal_ray, primal_ray_value.data()) ==
          BeersStatus::kOk);
  REQUIRE(!has_primal_ray);

  // Now test with presolve on, and forcing ray calculation if possible

  beers.resetGlobalScheduler(true);
}

void testInfeasibleMpsMip(const std::string model) {
  std::string model_file;
  BeersLp lp;
  BeersModelStatus require_model_status;
  bool has_dual_ray;
  bool has_primal_ray;
  vector<double> dual_ray_value;
  vector<double> primal_ray_value;
  vector<double> dual_unboundedness_direction_value;

  Beers beers;
  if (!dev_run) {
    beers.setOptionValue("output_flag", false);
  } else {
    beers.setOptionValue("log_dev_level", 2);
  }

  REQUIRE(beers.setOptionValue("presolve", "off") == BeersStatus::kOk);

  // Test dual ray for MIP of infeasible LP
  //
  // No dual ray from solve, since the problem is a MIP
  model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".mps";
  require_model_status = BeersModelStatus::kInfeasible;
  REQUIRE(beers.readModel(model_file) == BeersStatus::kOk);
  lp = beers.getLp();
  lp.integrality_.clear();
  for (BeersInt iCol = 0; iCol < lp.num_col_; iCol++)
    lp.integrality_.push_back(BeersVarType::kInteger);
  beers.passModel(lp);
  REQUIRE(beers.setBasis() == BeersStatus::kOk);
  REQUIRE(beers.run() == BeersStatus::kOk);
  REQUIRE(beers.getModelStatus() == require_model_status);

  // Check that there is no dual ray
  REQUIRE(beers.getDualRay(has_dual_ray) == BeersStatus::kOk);
  REQUIRE(!has_dual_ray);
  // ... but there is if forcing
  dual_ray_value.resize(lp.num_row_);
  REQUIRE(beers.getDualRay(has_dual_ray, dual_ray_value.data()) ==
          BeersStatus::kOk);
  REQUIRE(has_dual_ray);
  REQUIRE(checkDualRayValue(beers, dual_ray_value));
  // Now check dual unboundedness direction
  dual_unboundedness_direction_value.resize(lp.num_col_);
  bool has_dual_unboundedness_direction;
  REQUIRE(beers.getDualUnboundednessDirection(
              has_dual_unboundedness_direction,
              dual_unboundedness_direction_value.data()) == BeersStatus::kOk);
  REQUIRE(has_dual_unboundedness_direction);
  REQUIRE(checkDualUnboundednessDirection(beers,
                                          dual_unboundedness_direction_value));

  // Check that there is no primal ray
  REQUIRE(beers.getPrimalRay(has_primal_ray) == BeersStatus::kOk);
  REQUIRE(!has_primal_ray);
  // ... even if forcing
  primal_ray_value.resize(lp.num_col_);
  REQUIRE(beers.getPrimalRay(has_primal_ray, primal_ray_value.data()) ==
          BeersStatus::kOk);
  REQUIRE(!has_primal_ray);

  beers.resetGlobalScheduler(true);
}

void testUnboundedMpsLp(const std::string model,
                        const ObjSense sense = ObjSense::kMinimize) {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  if (dev_run) beers.setOptionValue("log_dev_level", 1);

  std::string model_file;
  BeersLp lp;
  BeersModelStatus require_model_status;
  BeersStatus require_status;
  bool has_dual_ray;
  bool has_primal_ray;
  vector<double> dual_ray_value;
  vector<double> primal_ray_value;
  REQUIRE(beers.setOptionValue("presolve", "off") == BeersStatus::kOk);

  // Test dual ray for unbounded LP
  model_file = std::string(BEERS_DIR) + "/check/instances/" + model + ".mps";
  require_model_status = BeersModelStatus::kUnbounded;
  // gas11 contains small nonzero matrix entries, so readModel yield
  // BeersStatus::kWarning
  require_status = model == "gas11" ? BeersStatus::kWarning : BeersStatus::kOk;
  REQUIRE(beers.readModel(model_file) == require_status);
  REQUIRE(beers.changeObjectiveSense(sense) == BeersStatus::kOk);
  lp = beers.getLp();
  lp.model_name_ = model;
  REQUIRE(beers.setBasis() == BeersStatus::kOk);
  REQUIRE(beers.run() == BeersStatus::kOk);

  if (dev_run)
    printf("Solved %s with presolve: status = %s\n", lp.model_name_.c_str(),
           beers.modelStatusToString(beers.getModelStatus()).c_str());
  REQUIRE(beers.getModelStatus() == require_model_status);

  // Check that there is no dual ray
  REQUIRE(beers.getDualRay(has_dual_ray) == BeersStatus::kOk);
  REQUIRE(!has_dual_ray);
  // ... even if forcing
  dual_ray_value.resize(lp.num_row_);
  REQUIRE(beers.getDualRay(has_dual_ray, dual_ray_value.data()) ==
          BeersStatus::kOk);
  REQUIRE(!has_dual_ray);

  // Check that there is a primal ray
  primal_ray_value.resize(lp.num_col_);
  REQUIRE(beers.getPrimalRay(has_primal_ray) == BeersStatus::kOk);
  REQUIRE(has_primal_ray);
  REQUIRE(beers.getPrimalRay(has_primal_ray, primal_ray_value.data()) ==
          BeersStatus::kOk);
  REQUIRE(has_primal_ray);
  REQUIRE(checkPrimalRayValue(beers, primal_ray_value));

  beers.resetGlobalScheduler(true);
}

TEST_CASE("Rays", "[highs_test_rays]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  std::string model_file;
  BeersLp lp;
  BeersModelStatus require_model_status;
  double optimal_objective;
  SpecialLps special_lps;
  bool has_dual_ray;
  bool has_primal_ray;
  vector<double> dual_ray_value;
  vector<double> dual_unboundedness_direction_value;
  vector<double> primal_ray_value;
  const bool test_scipLpi3Lp = true;
  const bool test_other = true;
  const bool test_scipLpi2Lp = test_other;
  const bool test_issue272Lp = test_other;
  const bool test_primalDualInfeasible1Lp = test_other;
  const BeersInt num_pass = 2;

  //  special_lps.issue285Lp(lp, require_model_status);

  REQUIRE(beers.setOptionValue("presolve", kBeersOffString) ==
          BeersStatus::kOk);
  std::string presolve_status = "off";
  bool presolve_off = true;

  if (test_scipLpi3Lp) {
    // Test dual ray for infeasible LP
    special_lps.scipLpi3Lp(lp, require_model_status);
    REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
    for (BeersInt k = 0; k < num_pass; k++) {
      // Loop twice, without and with presolve
      if (dev_run)
        printf("\nSolving %s with presolve %s\n", lp.model_name_.c_str(),
               presolve_status.c_str());

      REQUIRE(beers.setBasis() == BeersStatus::kOk);
      REQUIRE(beers.run() == BeersStatus::kOk);
      if (dev_run)
        printf("Model status = %s\n",
               beers.modelStatusToString(beers.getModelStatus()).c_str());

      REQUIRE(beers.getModelStatus() == require_model_status);

      // Get the dual ray twice, to check that, second time, it's
      // copied from ekk_instance_.dual_ray_
      for (BeersInt p = 0; p < num_pass; p++) {
        if (dev_run) printf("\nPass k = %1d; p = %1d\n", int(k), int(p));
        // Check that there is a dual ray
        dual_ray_value.resize(lp.num_row_);
        REQUIRE(beers.getDualRay(has_dual_ray) == BeersStatus::kOk);
        // There is a dual ray iff this is the second pass or presolve is off
        bool require_dual_ray = p == 1 || presolve_off;
        REQUIRE(has_dual_ray == require_dual_ray);

        // Get the dual ray
        REQUIRE(beers.getDualRay(has_dual_ray, dual_ray_value.data()) ==
                BeersStatus::kOk);
        REQUIRE(has_dual_ray);
        vector<double> expected_dual_ray = {0.5, -1};  // From SCIP
        if (dev_run)
          reportRay("Dual ray:\nRow", lp.num_row_, dual_ray_value.data(),
                    expected_dual_ray.data());
        REQUIRE(
            checkRayDirection(lp.num_row_, dual_ray_value, expected_dual_ray));
        REQUIRE(checkDualRayValue(beers, dual_ray_value));
        // Now check dual unboundedness direction
        dual_unboundedness_direction_value.resize(lp.num_col_);
        bool has_dual_unboundedness_direction;
        REQUIRE(beers.getDualUnboundednessDirection(
                    has_dual_unboundedness_direction,
                    dual_unboundedness_direction_value.data()) ==
                BeersStatus::kOk);
        REQUIRE(has_dual_unboundedness_direction);
        REQUIRE(checkDualUnboundednessDirection(
            beers, dual_unboundedness_direction_value));
      }

      // Check that there is no primal ray
      REQUIRE(beers.getPrimalRay(has_primal_ray) == BeersStatus::kOk);
      REQUIRE(!has_primal_ray);
      // ... even if forcing
      primal_ray_value.resize(lp.num_col_);
      REQUIRE(beers.getPrimalRay(has_primal_ray, primal_ray_value.data()) ==
              BeersStatus::kOk);
      REQUIRE(!has_primal_ray);

      beers.clearSolver();

      // Now check dual unboundedness direction
      dual_unboundedness_direction_value.resize(lp.num_col_);
      bool has_dual_unboundedness_direction;
      REQUIRE(beers.getDualUnboundednessDirection(
                  has_dual_unboundedness_direction,
                  dual_unboundedness_direction_value.data()) ==
              BeersStatus::kOk);
      REQUIRE(has_dual_unboundedness_direction);
      REQUIRE(checkDualUnboundednessDirection(
          beers, dual_unboundedness_direction_value));

      presolve_status = "on";
      presolve_off = false;
      REQUIRE(beers.setOptionValue("presolve", kBeersOnString) ==
              BeersStatus::kOk);
      beers.clearSolver();
    }
  }

  if (test_issue272Lp) {
    // Check that there are no rays for this LP
    REQUIRE(beers.setOptionValue("presolve", kBeersOffString) ==
            BeersStatus::kOk);
    special_lps.issue272Lp(lp, require_model_status, optimal_objective);
    REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
    REQUIRE(beers.setBasis() == BeersStatus::kOk);
    REQUIRE(beers.run() == BeersStatus::kOk);
    REQUIRE(beers.getModelStatus() == require_model_status);

    // Check that there is no dual ray
    REQUIRE(beers.getDualRay(has_dual_ray) == BeersStatus::kOk);
    REQUIRE(!has_dual_ray);
    // ... even if forcing
    dual_ray_value.resize(lp.num_row_);
    REQUIRE(beers.getDualRay(has_dual_ray, dual_ray_value.data()) ==
            BeersStatus::kOk);
    REQUIRE(!has_dual_ray);

    // Check that there is no primal ray
    REQUIRE(beers.getPrimalRay(has_primal_ray) == BeersStatus::kOk);
    REQUIRE(!has_primal_ray);
    // ... even if forcing
    primal_ray_value.resize(lp.num_col_);
    REQUIRE(beers.getPrimalRay(has_primal_ray, primal_ray_value.data()) ==
            BeersStatus::kOk);
    REQUIRE(!has_primal_ray);
  }

  if (test_scipLpi2Lp) {
    // Test primal ray for unbounded LP
    REQUIRE(beers.setOptionValue("presolve", kBeersOffString) ==
            BeersStatus::kOk);
    special_lps.scipLpi2Lp(lp, require_model_status);
    vector<double> expected_dual_ray = {0.5, -1};  // From SCIP
    REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
    REQUIRE(beers.setBasis() == BeersStatus::kOk);
    if (dev_run) beers.setOptionValue("log_dev_level", 1);
    if (dev_run)
      printf("\nSolving %s with presolve %s\n", lp.model_name_.c_str(),
             presolve_status.c_str());
    REQUIRE(beers.run() == BeersStatus::kOk);

    if (dev_run) beers.writeSolution("", kSolutionStylePretty);
    REQUIRE(beers.getModelStatus() == require_model_status);
    if (dev_run)
      printf("Model status = %s\n",
             beers.modelStatusToString(beers.getModelStatus()).c_str());

    // Check that there is no dual ray
    REQUIRE(beers.getDualRay(has_dual_ray) == BeersStatus::kOk);
    REQUIRE(!has_dual_ray);
    // ... even if forcing
    dual_ray_value.resize(lp.num_row_);
    REQUIRE(beers.getDualRay(has_dual_ray, dual_ray_value.data()) ==
            BeersStatus::kOk);
    REQUIRE(!has_dual_ray);

    // Check that a primal ray can be obtained
    primal_ray_value.resize(lp.num_col_);
    REQUIRE(beers.getPrimalRay(has_primal_ray) == BeersStatus::kOk);
    REQUIRE(has_primal_ray);
    REQUIRE(beers.getPrimalRay(has_primal_ray, primal_ray_value.data()) ==
            BeersStatus::kOk);
    REQUIRE(has_primal_ray);
    vector<double> expected_primal_ray = {0.5, -1};
    if (dev_run)
      reportRay("Primal ray:\nCol", lp.num_col_, primal_ray_value.data(),
                expected_primal_ray.data());
    REQUIRE(checkRayDirection(lp.num_row_, dual_ray_value, expected_dual_ray));
    REQUIRE(checkPrimalRayValue(beers, primal_ray_value));
  }
  if (test_primalDualInfeasible1Lp) {
    // Test that there's no primal or (immediate) dual ray for this LP
    // that is both primal and dual infeasible
    REQUIRE(beers.setOptionValue("presolve", kBeersOffString) ==
            BeersStatus::kOk);
    special_lps.primalDualInfeasible1Lp(lp, require_model_status);
    REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
    REQUIRE(beers.setBasis() == BeersStatus::kOk);
    if (dev_run)
      printf("\nSolving %s with presolve %s\n", lp.model_name_.c_str(),
             presolve_status.c_str());
    REQUIRE(beers.run() == BeersStatus::kOk);
    if (dev_run)
      printf("Model status = %s\n",
             beers.modelStatusToString(beers.getModelStatus()).c_str());
    REQUIRE(beers.getModelStatus() == require_model_status);

    // Check that there is no immediate dual ray
    REQUIRE(beers.getDualRay(has_dual_ray) == BeersStatus::kOk);
    REQUIRE(!has_dual_ray);
    // ... but there is if forcing
    dual_ray_value.resize(lp.num_row_);
    REQUIRE(beers.getDualRay(has_dual_ray, dual_ray_value.data()) ==
            BeersStatus::kOk);
    REQUIRE(has_dual_ray);
    REQUIRE(checkDualRayValue(beers, dual_ray_value));
    // Now check dual unboundedness direction
    dual_unboundedness_direction_value.resize(lp.num_col_);
    bool has_dual_unboundedness_direction;
    REQUIRE(beers.getDualUnboundednessDirection(
                has_dual_unboundedness_direction,
                dual_unboundedness_direction_value.data()) == BeersStatus::kOk);
    REQUIRE(has_dual_unboundedness_direction);
    REQUIRE(checkDualUnboundednessDirection(
        beers, dual_unboundedness_direction_value));

    // Check that there is no primal ray
    REQUIRE(beers.getPrimalRay(has_primal_ray) == BeersStatus::kOk);
    REQUIRE(!has_primal_ray);
    // ... even if forcing
    primal_ray_value.resize(lp.num_col_);
    REQUIRE(beers.getPrimalRay(has_primal_ray, primal_ray_value.data()) ==
            BeersStatus::kOk);
    REQUIRE(!has_primal_ray);
  }

  beers.resetGlobalScheduler(true);
}

TEST_CASE("Rays-gas11", "[highs_test_rays]") { testUnboundedMpsLp("gas11"); }
TEST_CASE("Rays-adlittlemax", "[highs_test_rays]") {
  testUnboundedMpsLp("adlittle", ObjSense::kMaximize);
}

TEST_CASE("Rays-galenet", "[highs_test_rays]") {
  testInfeasibleMpsLp("galenet");
}

TEST_CASE("Rays-woodinfe", "[highs_test_rays]") {
  testInfeasibleMpsLp("woodinfe");
}

TEST_CASE("Rays-klein1", "[highs_test_rays]") { testInfeasibleMpsLp("klein1"); }

TEST_CASE("Rays-gams10am", "[highs_test_rays]") {
  testInfeasibleMpsLp("gams10am");
  testInfeasibleMpsMip("gams10am");
}

TEST_CASE("Rays-ex72a", "[highs_test_rays]") { testInfeasibleMpsLp("ex72a"); }

TEST_CASE("Rays-forest6", "[highs_test_rays]") {
  testInfeasibleMpsLp("forest6");
}

TEST_CASE("Rays-box1", "[highs_test_rays]") { testInfeasibleMpsLp("box1"); }

TEST_CASE("Rays-bgetam", "[highs_test_rays]") { testInfeasibleMpsLp("bgetam"); }

TEST_CASE("Rays-464a", "[highs_test_rays]") {
  // The model is:
  //    min -x - y
  //         x - y == 0
  //
  // which has a primal ray: [d, d], for all d > 0.
  bool has_dual_ray;
  bool has_primal_ray;
  vector<double> dual_ray_value;
  vector<double> primal_ray_value;
  vector<double> primal_unboundedness_direction_value;
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  beers.addCol(-1.0, -kBeersInf, kBeersInf, 0, nullptr, nullptr);
  beers.addCol(-1.0, -kBeersInf, kBeersInf, 0, nullptr, nullptr);
  BeersInt aindex[2] = {0, 1};
  double avalue[2] = {1.0, -1.0};
  beers.addRow(0.0, 0.0, 2, aindex, avalue);
  beers.passModelName("464a");
  const BeersLp& lp = beers.getLp();

  const BeersInt num_pass = 2;

  const bool allow_unbounded_or_infeasible = true;
  REQUIRE(beers.setOptionValue("allow_unbounded_or_infeasible",
                               allow_unbounded_or_infeasible) ==
          BeersStatus::kOk);

  REQUIRE(beers.setOptionValue("presolve", kBeersOffString) ==
          BeersStatus::kOk);
  std::string presolve_status = "off";

  for (BeersInt k = 0; k < num_pass; k++) {
    // Loop twice, without and with presolve
    if (dev_run)
      printf("\nSolving %s with presolve %s\n", lp.model_name_.c_str(),
             presolve_status.c_str());

    REQUIRE(beers.setBasis() == BeersStatus::kOk);
    REQUIRE(beers.run() == BeersStatus::kOk);
    if (dev_run)
      printf("Model status = %s\n",
             beers.modelStatusToString(beers.getModelStatus()).c_str());

    BeersModelStatus require_model_status =
        k == 0 || !allow_unbounded_or_infeasible
            ? BeersModelStatus::kUnbounded
            : BeersModelStatus::kUnboundedOrInfeasible;
    REQUIRE(beers.getModelStatus() == require_model_status);
    // Get the primal ray twice, to check that, second time, it's
    // copied from ekk_instance_.primal_ray_
    for (BeersInt p = 0; p < num_pass; p++) {
      if (dev_run) printf("\nPass k = %1d; p = %1d\n", int(k), int(p));
      // Check that there is a primal ray
      primal_ray_value.resize(lp.num_col_);
      REQUIRE(beers.getPrimalRay(has_primal_ray) == BeersStatus::kOk);
      // There should be a known primal ray if this is the second pass
      // - not on first pass with allow_unbounded_or_infeasible true,
      // since presolve/simplex yield model status
      // BeersModelStatus::kUnboundedOrInfeasible
      bool require_primal_ray = p == 1;
      REQUIRE(has_primal_ray == require_primal_ray);

      // Get the primal ray
      REQUIRE(beers.getPrimalRay(has_primal_ray, primal_ray_value.data()) ==
              BeersStatus::kOk);
      //      primal_ray_value.assign(2, NAN);
      beers.getPrimalRay(has_primal_ray, primal_ray_value.data());
      REQUIRE(has_primal_ray);
      if (dev_run)
        reportRay("Primal ray:\nCol", lp.num_col_, primal_ray_value.data(),
                  nullptr);
      REQUIRE(primal_ray_value[0] == primal_ray_value[1]);
      REQUIRE(primal_ray_value[0] > 0);
      REQUIRE(checkPrimalRayValue(beers, primal_ray_value));
    }

    // Check that there is no dual ray
    REQUIRE(beers.getDualRay(has_dual_ray) == BeersStatus::kOk);
    REQUIRE(!has_dual_ray);
    // ... even if forcing
    dual_ray_value.resize(lp.num_row_);
    REQUIRE(beers.getDualRay(has_dual_ray, dual_ray_value.data()) ==
            BeersStatus::kOk);
    REQUIRE(!has_dual_ray);

    beers.clearSolver();

    presolve_status = "on";
    REQUIRE(beers.setOptionValue("presolve", kBeersOnString) ==
            BeersStatus::kOk);
    beers.clearSolver();
  }

  beers.resetGlobalScheduler(true);
}

TEST_CASE("Rays-464b", "[highs_test_rays]") {
  // The model is:
  //    min -x - y
  //         x - y == 0
  //         x,  y >= 0
  //
  // which has a primal ray: [d, d], for all d > 0.
  bool has_dual_ray;
  bool has_primal_ray;
  vector<double> dual_ray_value;
  vector<double> primal_ray_value;
  vector<double> primal_unboundedness_direction_value;
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  beers.addCol(-1.0, 0.0, kBeersInf, 0, nullptr, nullptr);
  beers.addCol(-1.0, 0.0, kBeersInf, 0, nullptr, nullptr);
  BeersInt aindex[2] = {0, 1};
  double avalue[2] = {1.0, -1.0};
  beers.addRow(0.0, 0.0, 2, aindex, avalue);
  beers.passModelName("464b");
  const BeersLp& lp = beers.getLp();

  const BeersInt num_pass = 2;

  const bool allow_unbounded_or_infeasible = false;
  REQUIRE(beers.setOptionValue("allow_unbounded_or_infeasible",
                               allow_unbounded_or_infeasible) ==
          BeersStatus::kOk);

  REQUIRE(beers.setOptionValue("presolve", kBeersOffString) ==
          BeersStatus::kOk);
  std::string presolve_status = "off";
  BeersModelStatus require_model_status =
      allow_unbounded_or_infeasible ? BeersModelStatus::kUnboundedOrInfeasible
                                    : BeersModelStatus::kUnbounded;

  for (BeersInt k = 0; k < num_pass; k++) {
    // Loop twice, without and with presolve
    if (dev_run)
      printf("\nSolving %s with presolve %s\n", lp.model_name_.c_str(),
             presolve_status.c_str());

    REQUIRE(beers.setBasis() == BeersStatus::kOk);
    REQUIRE(beers.run() == BeersStatus::kOk);
    if (dev_run)
      printf("Model status = %s\n",
             beers.modelStatusToString(beers.getModelStatus()).c_str());

    REQUIRE(beers.getModelStatus() == require_model_status);
    // Get the primal ray twice, to check that, second time, it's
    // copied from ekk_instance_.primal_ray_
    for (BeersInt p = 0; p < num_pass; p++) {
      if (dev_run) printf("\nPass k = %1d; p = %1d\n", int(k), int(p));
      // Check that there is a primal ray
      primal_ray_value.resize(lp.num_col_);
      REQUIRE(beers.getPrimalRay(has_primal_ray) == BeersStatus::kOk);
      // There should be a known primal ray if this is the second pass
      // - but also on first pass with allow_unbounded_or_infeasible
      // false, since presolve/simplex yield model status
      // BeersModelStatus::kUnbounded
      bool require_primal_ray = p == 1 || !allow_unbounded_or_infeasible;
      REQUIRE(has_primal_ray == require_primal_ray);

      // Get the primal ray
      REQUIRE(beers.getPrimalRay(has_primal_ray, primal_ray_value.data()) ==
              BeersStatus::kOk);
      //      primal_ray_value.assign(2, NAN);
      beers.getPrimalRay(has_primal_ray, primal_ray_value.data());
      REQUIRE(has_primal_ray);
      if (dev_run)
        reportRay("Primal ray:\nCol", lp.num_col_, primal_ray_value.data(),
                  nullptr);
      REQUIRE(primal_ray_value[0] == primal_ray_value[1]);
      REQUIRE(primal_ray_value[0] > 0);
      REQUIRE(checkPrimalRayValue(beers, primal_ray_value));
    }

    // Check that there is no dual ray
    REQUIRE(beers.getDualRay(has_dual_ray) == BeersStatus::kOk);
    REQUIRE(!has_dual_ray);
    // ... even if forcing
    dual_ray_value.resize(lp.num_row_);
    REQUIRE(beers.getDualRay(has_dual_ray, dual_ray_value.data()) ==
            BeersStatus::kOk);
    REQUIRE(!has_dual_ray);

    beers.clearSolver();

    presolve_status = "on";
    REQUIRE(beers.setOptionValue("presolve", kBeersOnString) ==
            BeersStatus::kOk);
    beers.clearSolver();
  }

  beers.resetGlobalScheduler(true);
}

TEST_CASE("Rays-2415", "[highs_test_rays]") {
  BeersLp lp;
  lp.num_col_ = 1;
  lp.num_row_ = 1;
  lp.col_cost_ = {0};
  lp.col_lower_ = {0};
  lp.col_upper_ = {1};
  lp.integrality_ = {BeersVarType::kInteger};
  lp.row_lower_ = {0.5};
  lp.row_upper_ = {0.5};
  lp.a_matrix_.start_ = {0, 1};
  lp.a_matrix_.index_ = {0};
  lp.a_matrix_.value_ = {1};
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.passModel(lp) == BeersStatus::kOk);
  REQUIRE(h.run() == BeersStatus::kOk);
  if (dev_run)
    printf("Solution values are col_value[0] = %g; row_value[0] = %g\n",
           h.getSolution().col_value[0], h.getSolution().row_value[0]);
  REQUIRE(h.getInfo().primal_solution_status != kSolutionStatusFeasible);
  REQUIRE(h.getInfo().primal_solution_status == kSolutionStatusNone);

  bool has_dual_ray;
  std::vector<double> dual_ray_value(lp.num_col_);
  REQUIRE(h.getDualRay(has_dual_ray, dual_ray_value.data()) ==
          BeersStatus::kOk);
  REQUIRE(h.getInfo().primal_solution_status != kSolutionStatusFeasible);
  REQUIRE(h.getInfo().primal_solution_status == kSolutionStatusNone);
}

TEST_CASE("Rays-2415-primal", "[highs_test_rays]") {
  BeersLp lp;
  lp.num_col_ = 1;
  lp.num_row_ = 1;
  lp.col_cost_ = {-1};
  lp.col_lower_ = {0};
  lp.col_upper_ = {kBeersInf};
  lp.row_lower_ = {0};
  lp.row_upper_ = {kBeersInf};
  lp.a_matrix_.start_ = {0, 1};
  lp.a_matrix_.index_ = {0};
  lp.a_matrix_.value_ = {1};
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  if (dev_run) printf("For unbounded LP\n");
  for (BeersInt k = 0; k < 2; k++) {
    bool is_mip = k == 1;
    BeersInt require_dual_solution_status = kSolutionStatusInfeasible;
    if (is_mip) require_dual_solution_status = kSolutionStatusNone;
    REQUIRE(h.passModel(lp) == BeersStatus::kOk);
    REQUIRE(h.run() == BeersStatus::kOk);
    if (dev_run)
      printf("Solution values are col_value[0] = %g; row_value[0] = %g\n",
             h.getSolution().col_value[0], h.getSolution().row_value[0]);
    if (dev_run)
      printf("Solution duals are col_dual[0] = %g; row_dual[0] = %g\n",
             h.getSolution().col_dual[0], h.getSolution().row_dual[0]);
    if (dev_run)
      printf("Dual Solution status is %d\n",
             int(h.getInfo().dual_solution_status));
    REQUIRE(h.getInfo().dual_solution_status != kSolutionStatusFeasible);
    REQUIRE(h.getInfo().dual_solution_status == require_dual_solution_status);

    bool has_primal_ray;
    std::vector<double> primal_ray_value(lp.num_col_);
    REQUIRE(h.getPrimalRay(has_primal_ray, primal_ray_value.data()) ==
            BeersStatus::kOk);
    REQUIRE(h.getInfo().dual_solution_status != kSolutionStatusFeasible);
    REQUIRE(h.getInfo().dual_solution_status == require_dual_solution_status);
    if (k == 1) break;
    lp.integrality_ = {BeersVarType::kInteger};
    if (dev_run) printf("\nFor unbounded MIP\n");
  }
}
