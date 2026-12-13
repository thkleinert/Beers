#include <algorithm>
#include <cassert>

#include "HCheckConfig.h"
#include "Beers.h"
#include "SpecialLps.h"
#include "catch.hpp"

const bool dev_run = false;

// No commas in test case name.
TEST_CASE("highs-model", "[highs_model]") {
  std::string filename;
  filename = std::string(BEERS_DIR) + "/check/instances/adlittle.mps";
  BeersStatus status;
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  beers.readModel(filename);
  const BeersLp& lp = beers.getLp();
  BeersModel model;
  model.lp_ = lp;
  // Add an identity Hessian
  BeersHessian& hessian = model.hessian_;
  BeersInt dim = lp.num_col_;
  hessian.dim_ = dim;
  hessian.start_.resize(dim + 1);
  hessian.index_.resize(dim);
  hessian.value_.resize(dim);
  for (int iCol = 0; iCol < dim; iCol++) {
    hessian.start_[iCol] = iCol;
    hessian.index_[iCol] = iCol;
    hessian.value_[iCol] = 1.0;
  }
  hessian.start_[dim] = dim;
  status = beers.passModel(model);
  REQUIRE(status == BeersStatus::kOk);
  // There is no QP solver: a model with a quadratic objective is refused
  status = beers.run();
  REQUIRE(status == BeersStatus::kError);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kModelError);

  beers.clear();
  model.clear();

  SpecialLps special_lps;
  BeersModelStatus require_model_status;
  double optimal_objective;
  special_lps.distillationLp(model.lp_, require_model_status,
                             optimal_objective);
  dim = model.lp_.num_col_;
  // A Hessian with dimesion but no nonzeros (ie identically zero)
  // should be ignored OK
  hessian.dim_ = dim;
  hessian.start_.resize(dim + 1);
  hessian.start_[0] = 0;
  hessian.start_[dim] = 0;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  status = beers.passModel(model);
  REQUIRE(status == BeersStatus::kOk);

  // A Hessian with small diagonal entries should cause an error. The
  // first is eliminated when normalising the Hessian - due to being
  // too small - and the second when checking the diagonal entries -
  // for being less than small_matrix_value.
  const double illegal_small_hessian_diagonal_entry = 1e-12;
  const double illegal_negative_hessian_diagonal_entry = -1;
  assert(dim == 2);
  hessian.start_[1] = 1;
  hessian.start_[2] = 2;
  hessian.index_.resize(dim);
  hessian.index_[0] = 0;
  hessian.index_[1] = 1;
  hessian.value_.resize(dim);
  hessian.value_[0] = illegal_small_hessian_diagonal_entry;
  hessian.value_[1] = illegal_negative_hessian_diagonal_entry;
  status = beers.passModel(model);
  REQUIRE(status == BeersStatus::kOk);
  status = beers.run();
  REQUIRE(status == BeersStatus::kError);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("highs-integrality", "[highs_model]") {
  BeersLp lp;
  BeersModelStatus require_model_status;
  double optimal_objective;
  lp.model_name_ = "distillation";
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
  lp.sense_ = ObjSense::kMinimize;
  lp.offset_ = 0;
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  require_model_status = BeersModelStatus::kOptimal;
  optimal_objective = 31.2;
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  beers.passModel(lp);

  BeersVarType integrality;
  REQUIRE(beers.getColIntegrality(-1, integrality) == BeersStatus::kError);
  REQUIRE(beers.getColIntegrality(0, integrality) == BeersStatus::kOk);
  REQUIRE(integrality == BeersVarType::kContinuous);
  REQUIRE(beers.getColIntegrality(lp.num_col_, integrality) ==
          BeersStatus::kError);

  lp.integrality_ = {BeersVarType::kContinuous, BeersVarType::kContinuous};
  beers.passModel(lp);

  REQUIRE(beers.getColIntegrality(-1, integrality) == BeersStatus::kError);
  REQUIRE(beers.getColIntegrality(0, integrality) == BeersStatus::kOk);
  REQUIRE(integrality == BeersVarType::kContinuous);
  REQUIRE(beers.getColIntegrality(lp.num_col_, integrality) ==
          BeersStatus::kError);

  beers.run();
  REQUIRE(beers.getModelStatus() == require_model_status);
  REQUIRE(std::abs(beers.getInfo().objective_function_value -
                   optimal_objective) < 1e-5);

  REQUIRE(beers.changeColIntegrality(0, BeersVarType::kInteger) ==
          BeersStatus::kOk);

  REQUIRE(beers.getColIntegrality(0, integrality) == BeersStatus::kOk);
  REQUIRE(integrality == BeersVarType::kInteger);

  beers.resetGlobalScheduler(true);
}
