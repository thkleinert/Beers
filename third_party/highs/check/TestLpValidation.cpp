#include "Avgas.h"
#include "HCheckConfig.h"
#include "Beers.h"
#include "catch.hpp"
#include "lp_data/BeersLpUtils.h"

const bool dev_run = false;
const double inf = kBeersInf;

// No commas in test case name.
TEST_CASE("LP-dimension-validation", "[highs_data]") {
  // Create an LP with lots of illegal values
  const BeersInt true_num_col = 2;
  const BeersInt true_num_row = 3;
  BeersLp lp;
  lp.num_col_ = -1;
  lp.num_row_ = -1;
  lp.col_cost_.resize(1);
  lp.col_lower_.resize(1);
  lp.col_upper_.resize(1);
  lp.a_matrix_.format_ = MatrixFormat::kRowwisePartitioned;
  lp.a_matrix_.num_col_ = 1;
  lp.a_matrix_.num_row_ = 1;
  lp.a_matrix_.start_.resize(2);
  lp.a_matrix_.start_[0] = -1;
  lp.a_matrix_.start_[1] = 2;
  lp.a_matrix_.index_.resize(2);
  lp.a_matrix_.index_[0] = -1;
  lp.a_matrix_.index_[1] = 0;
  lp.a_matrix_.value_.resize(2);
  lp.row_lower_.resize(1);
  lp.row_upper_.resize(1);

  // Set up invalid scale data once scaling can be imported
  //  lp.scale_.strategy = -1;
  //  lp.scale_.num_col = 1;
  //  lp.scale_.num_row = 1;
  //  lp.scale_.has_scaling = false;
  //  lp.scale_.row.resize(1);
  //  lp.scale_.col.resize(1);
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);

  REQUIRE(beers.passModel(lp) == BeersStatus::kError);

  if (dev_run) printf("Give valid number of columns\n");
  lp.num_col_ = true_num_col;
  REQUIRE(beers.passModel(lp) == BeersStatus::kError);

  if (dev_run) printf("Give valid number of rows\n");
  lp.num_row_ = true_num_row;
  REQUIRE(beers.passModel(lp) == BeersStatus::kError);

  if (dev_run) printf("Give valid col_cost.size()\n");
  lp.col_cost_.resize(true_num_col);
  REQUIRE(beers.passModel(lp) == BeersStatus::kError);

  if (dev_run) printf("Give valid col_lower.size()\n");
  lp.col_lower_.resize(true_num_col);
  REQUIRE(beers.passModel(lp) == BeersStatus::kError);

  if (dev_run) printf("Give valid col_upper.size()\n");
  lp.col_upper_.resize(true_num_col);
  REQUIRE(beers.passModel(lp) == BeersStatus::kError);

  if (dev_run) printf("Give valid a_matrix_.format_\n");
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  REQUIRE(beers.passModel(lp) == BeersStatus::kError);

  if (dev_run) printf("Give valid a_matrix_.start.size()\n");
  lp.a_matrix_.start_.resize(true_num_row + 1);
  REQUIRE(beers.passModel(lp) == BeersStatus::kError);

  if (dev_run) printf("Give valid row_lower.size()\n");
  lp.row_lower_.resize(true_num_row);
  REQUIRE(beers.passModel(lp) == BeersStatus::kError);

  if (dev_run) printf("Give valid row_upper.size()\n");
  lp.row_upper_.resize(true_num_row);
  REQUIRE(beers.passModel(lp) == BeersStatus::kError);

  if (dev_run) printf("Give valid a_matrix_.start_[0]\n");
  lp.a_matrix_.start_[0] = 0;
  REQUIRE(beers.passModel(lp) == BeersStatus::kError);

  if (dev_run)
    printf("Give valid a_matrix_.start_[2] and a_matrix_.start_[3]\n");
  lp.a_matrix_.start_[2] = 2;
  lp.a_matrix_.start_[3] = 2;
  REQUIRE(beers.passModel(lp) == BeersStatus::kError);

  if (dev_run) printf("Give valid a_matrix_.index_[0]\n");
  // Yields duplicate index and, despite the values being zero, an
  // error is returned
  lp.a_matrix_.index_[0] = 0;
  REQUIRE(beers.passModel(lp) == BeersStatus::kError);

  if (dev_run)
    printf("Give nonzero a_matrix_.value_[0] and a_matrix_.value_[1]\n");
  // Yields duplicate index, and an error is returned
  lp.a_matrix_.value_[0] = 1;
  lp.a_matrix_.value_[1] = 1;
  REQUIRE(beers.passModel(lp) == BeersStatus::kError);

  if (dev_run) printf("Give valid a_matrix_.index_[1]\n");
  lp.a_matrix_.index_[1] = 1;
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);

  /*
  if (dev_run) printf("Give valid scale_.strategy\n");
  lp.scale_.strategy = kSimplexScaleStrategyOff;
  REQUIRE(highs.passModel(lp) == BeersStatus::kError);

  if (dev_run) printf("Give valid scale_.num_col\n");
  lp.scale_.num_col = 0;
  REQUIRE(highs.passModel(lp) == BeersStatus::kError);

  if (dev_run) printf("Give valid scale_.num_row\n");
  lp.scale_.num_row = 0;
  REQUIRE(highs.passModel(lp) == BeersStatus::kError);

  if (dev_run) printf("Give valid scale_.col.size()\n");
  lp.scale_.col.resize(0);
  REQUIRE(highs.passModel(lp) == BeersStatus::kError);

  if (dev_run) printf("Give valid scale_.row.size()\n");
  lp.scale_.row.resize(0);
  REQUIRE(highs.passModel(lp) == BeersStatus::kOk);

  if (dev_run) printf("Set scale_.strategy =
  kSimplexScaleStrategyMaxValue015\n"); lp.scale_.strategy =
  kSimplexScaleStrategyMaxValue015; REQUIRE(highs.passModel(lp) ==
  BeersStatus::kError);

  if (dev_run) printf("Give valid scale_.num_col\n");
  lp.scale_.num_col = true_num_col;
  REQUIRE(highs.passModel(lp) == BeersStatus::kError);

  if (dev_run) printf("Give valid scale_.num_row\n");
  lp.scale_.num_row = true_num_row;
  REQUIRE(highs.passModel(lp) == BeersStatus::kError);

  if (dev_run) printf("Give valid scale_.col.size()\n");
  lp.scale_.col.resize(true_num_col);
  REQUIRE(highs.passModel(lp) == BeersStatus::kError);

  if (dev_run) printf("Give valid scale_.row.size()\n");
  lp.scale_.row.resize(true_num_row);
  REQUIRE(highs.passModel(lp) == BeersStatus::kOk);
  */
}

TEST_CASE("LP-validation", "[highs_data]") {
  // Create an empty LP
  BeersLp lp;
  BeersOptions options;
  BeersStatus return_status;
  options.log_dev_level = kBeersLogDevLevelVerbose;
  if (!dev_run) options.output_flag = false;

  Avgas avgas;
  const BeersInt avgas_num_col = 8;
  const BeersInt avgas_num_row = 10;
  BeersInt num_row = 0;
  BeersInt num_row_nz = 0;
  vector<double> rowLower;
  vector<double> rowUpper;
  vector<BeersInt> ARstart;
  vector<BeersInt> ARindex;
  vector<double> ARvalue;
  for (BeersInt row = 0; row < avgas_num_row; row++) {
    avgas.addRow(row, num_row, num_row_nz, rowLower, rowUpper, ARstart, ARindex,
                 ARvalue);
  }

  BeersInt num_col = 0;
  BeersInt num_col_nz = 0;
  vector<double> colCost;
  vector<double> colLower;
  vector<double> colUpper;
  vector<BeersInt> Astart;
  vector<BeersInt> Aindex;
  vector<double> Avalue;
  for (BeersInt col = 0; col < avgas_num_col; col++) {
    avgas.addCol(col, num_col, num_col_nz, colCost, colLower, colUpper, Astart,
                 Aindex, Avalue);
  }

  return_status = assessLp(lp, options);
  REQUIRE(return_status == BeersStatus::kOk);
  //  reportLp(lp, BeersLogType::kVerbose);

  const double my_infinity = 1e30;
  Beers beers;
  beers.passOptions(options);

  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
  return_status = beers.addRows(num_row, rowLower.data(), rowUpper.data(), 0,
                                NULL, NULL, NULL);
  REQUIRE(return_status == BeersStatus::kOk);

  return_status =
      beers.addCols(num_col, colCost.data(), colLower.data(), colUpper.data(),
                    num_col_nz, Astart.data(), Aindex.data(), Avalue.data());
  REQUIRE(return_status == BeersStatus::kOk);
  REQUIRE(!beers.getLp().has_infinite_cost_);

  // Create an empty column
  BeersInt XnumNewCol = 1;
  BeersInt XnumNewNZ = 0;
  vector<double> XcolCost;
  XcolCost.resize(XnumNewCol);
  XcolCost[0] = 1;
  vector<double> XcolLower;
  XcolLower.resize(XnumNewCol);
  XcolLower[0] = 0;
  vector<double> XcolUpper;
  XcolUpper.resize(XnumNewCol);
  XcolUpper[0] = 1e25;
  vector<BeersInt> XAstart;
  XAstart.resize(XnumNewCol);
  vector<BeersInt> XAindex;
  vector<double> XAvalue;
  // Add an empty column
  return_status =
      beers.addCols(XnumNewCol, XcolCost.data(), XcolLower.data(),
                    XcolUpper.data(), XnumNewNZ, XAstart.data(), NULL, NULL);
  REQUIRE(return_status == BeersStatus::kOk);
  REQUIRE(!beers.getLp().has_infinite_cost_);

  XcolUpper[0] = my_infinity;
  //  reportLp(lp, BeersLogType::kVerbose);

  // Try to add a column with infinite cost
  XcolCost[0] = my_infinity;
  return_status =
      beers.addCols(XnumNewCol, XcolCost.data(), XcolLower.data(),
                    XcolUpper.data(), XnumNewNZ, XAstart.data(), NULL, NULL);
  REQUIRE(return_status == BeersStatus::kOk);
  REQUIRE(beers.getLp().has_infinite_cost_);

  XcolCost[0] = -my_infinity;
  return_status =
      beers.addCols(XnumNewCol, XcolCost.data(), XcolLower.data(),
                    XcolUpper.data(), XnumNewNZ, XAstart.data(), NULL, NULL);
  REQUIRE(return_status == BeersStatus::kOk);
  REQUIRE(beers.getLp().has_infinite_cost_);

  // Reset to a legitimate cost
  XcolCost[0] = 1;

  // Add a column with bound inconsistency due to upper
  XcolLower[0] = 0;
  XcolUpper[0] = -1;
  return_status =
      beers.addCols(XnumNewCol, XcolCost.data(), XcolLower.data(),
                    XcolUpper.data(), XnumNewNZ, XAstart.data(), NULL, NULL);
  REQUIRE(return_status == BeersStatus::kWarning);

  // Add a column with bound inconsistency due to lower
  XcolLower[0] = 1;
  XcolUpper[0] = 0;
  return_status =
      beers.addCols(XnumNewCol, XcolCost.data(), XcolLower.data(),
                    XcolUpper.data(), XnumNewNZ, XAstart.data(), NULL, NULL);
  REQUIRE(return_status == BeersStatus::kWarning);

  // Add a column with illegal bound due to lower
  XcolLower[0] = my_infinity;
  XcolUpper[0] = 0;
  return_status =
      beers.addCols(XnumNewCol, XcolCost.data(), XcolLower.data(),
                    XcolUpper.data(), XnumNewNZ, XAstart.data(), NULL, NULL);
  REQUIRE(return_status == BeersStatus::kError);

  // Add a column with illegal bound due to upper
  XcolLower[0] = 0;
  XcolUpper[0] = -my_infinity;
  return_status =
      beers.addCols(XnumNewCol, XcolCost.data(), XcolLower.data(),
                    XcolUpper.data(), XnumNewNZ, XAstart.data(), NULL, NULL);
  REQUIRE(return_status == BeersStatus::kError);

  // Add a legitimate column
  XcolLower[0] = 0;
  XcolUpper[0] = 0;
  return_status =
      beers.addCols(XnumNewCol, XcolCost.data(), XcolLower.data(),
                    XcolUpper.data(), XnumNewNZ, XAstart.data(), NULL, NULL);
  REQUIRE(return_status == BeersStatus::kOk);

  //  reportLp(lp, BeersLogType::kVerbose);

  // Add a couple of non-empty columns with some small and large values
  XnumNewCol = 2;
  XnumNewNZ = 7;
  XcolCost.resize(XnumNewCol);
  XcolCost[0] = 1;
  XcolCost[1] = 2;
  XcolLower.resize(XnumNewCol);
  XcolLower[0] = 0;
  XcolLower[1] = 0;
  XcolUpper.resize(XnumNewCol);
  XcolUpper[0] = 1;
  XcolUpper[1] = 1;
  XAstart.resize(XnumNewCol + 1);
  XAindex.resize(XnumNewNZ);
  XAstart[1] = 4;
  XAstart[2] = XnumNewNZ;
  XAindex[0] = 0;
  XAindex[1] = 2;
  XAindex[2] = 3;
  XAindex[3] = 9;
  XAindex[4] = 1;
  XAindex[5] = 3;
  XAindex[6] = 8;
  XAvalue.resize(XnumNewNZ);
  XAvalue[0] = 1;
  XAvalue[1] = 1e-12;
  XAvalue[2] = -1e-20;
  XAvalue[3] = -1;
  XAvalue[4] = -1e60;
  XAvalue[5] = 1e100;
  XAvalue[6] = -1;
  return_status = beers.addCols(XnumNewCol, XcolCost.data(), XcolLower.data(),
                                XcolUpper.data(), XnumNewNZ, XAstart.data(),
                                XAindex.data(), XAvalue.data());
  REQUIRE(return_status == BeersStatus::kError);

  // Legitimise large matrix entries. Small entries now cause warning
  XAvalue[4] = -1;
  XAvalue[5] = 1;
  return_status = beers.addCols(XnumNewCol, XcolCost.data(), XcolLower.data(),
                                XcolUpper.data(), XnumNewNZ, XAstart.data(),
                                XAindex.data(), XAvalue.data());
  REQUIRE(return_status == BeersStatus::kWarning);

  if (!dev_run) beers.setOptionValue("output_flag", false);

  const BeersLp& internal_lp = beers.getLp();
  double check_value;
  REQUIRE(beers.getCoeff(-1, 0, check_value) == BeersStatus::kError);
  REQUIRE(beers.getCoeff(0, -1, check_value) == BeersStatus::kError);
  REQUIRE(beers.getCoeff(internal_lp.num_row_, 0, check_value) ==
          BeersStatus::kError);
  REQUIRE(beers.getCoeff(0, internal_lp.num_col_, check_value) ==
          BeersStatus::kError);

  const BeersInt check_col = 4;
  const BeersInt check_row = 7;
  REQUIRE(beers.getCoeff(check_col, check_row, check_value) ==
          BeersStatus::kOk);
  REQUIRE(check_value == 0);

  const double value = -3;
  REQUIRE(beers.getCoeff(check_row, check_col, check_value) ==
          BeersStatus::kOk);
  REQUIRE(check_value == value);

  // This is a highly anomalous LP. It has two pairs of inconsistent
  // bounds (cols 11 and 12) but also has costs of 1e+30 and -1e+30
  // for columns 9 and 10.

  // LP is found to be unbounded by presolve, but is primal
  // infeasible. With infeasibleBoundsOk check in solveLp,
  // infeasiblility is identified before reaching a solver, so
  // presolve isn't called
  BeersStatus run_status;
  BeersModelStatus model_status;
  run_status = beers.run();
  // LP has free variable with infinite costs so cannot be solved
  REQUIRE(run_status == BeersStatus::kError);
  model_status = beers.getModelStatus();
  REQUIRE(model_status == BeersModelStatus::kUnknown);

  REQUIRE(beers.changeCoeff(-1, 0, check_value) == BeersStatus::kError);
  REQUIRE(beers.changeCoeff(0, -1, check_value) == BeersStatus::kError);
  REQUIRE(beers.changeCoeff(internal_lp.num_row_, 0, check_value) ==
          BeersStatus::kError);
  REQUIRE(beers.changeCoeff(0, internal_lp.num_col_, check_value) ==
          BeersStatus::kError);

  const double to_value = 99;
  REQUIRE(beers.changeCoeff(check_row, check_col, to_value) ==
          BeersStatus::kOk);
  REQUIRE(beers.getCoeff(check_row, check_col, check_value) ==
          BeersStatus::kOk);
  REQUIRE(check_value == to_value);
  REQUIRE(beers.ensureRowwise() == BeersStatus::kOk);
  REQUIRE(beers.getCoeff(check_row, check_col, check_value) ==
          BeersStatus::kOk);
  REQUIRE(check_value == to_value);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("LP-row-index-duplication", "[highs_data]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  BeersInt num_col = 10;
  for (BeersInt iCol = 0; iCol < num_col; iCol++) beers.addVar(0, 1);
  std::vector<BeersInt> start = {0, 6, 8};
  std::vector<BeersInt> index = {0, 1, 4, 5, 6, 7, 0, 1, 0, 1, 4, 5, 6, 7, 4};
  std::vector<double> value = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
  std::vector<double> lower = {0, 0, 0};
  std::vector<double> upper = {inf, inf, inf};
  BeersInt num_nz = index.size();
  REQUIRE(beers.addRows(3, lower.data(), upper.data(), num_nz, start.data(),
                        index.data(), value.data()) == BeersStatus::kError);
}

TEST_CASE("LP-extreme-coefficient", "[highs_data]") {
  BeersStatus return_status;
  std::string filename;
  Beers beers;
  BeersLp lp;
  lp.num_col_ = 1;
  lp.num_row_ = 1;
  lp.col_cost_ = {1};
  lp.col_lower_ = {0};
  lp.col_upper_ = {1};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = 1;
  lp.a_matrix_.num_row_ = 1;
  lp.a_matrix_.start_ = {0, 1};
  lp.a_matrix_.index_ = {0};
  lp.a_matrix_.value_ = {1e300};
  lp.row_lower_ = {1};
  lp.row_upper_ = {inf};
  if (!dev_run) beers.setOptionValue("output_flag", false);
  // Reading a model with a large value results in BeersStatus::kError
  return_status = beers.passModel(lp);
  if (dev_run)
    printf("highs.passModel(filename); returns %d\n", (int)return_status);
  REQUIRE(return_status == BeersStatus::kError);
  // Solving a model with a large value results in BeersStatus::kError
  return_status = beers.run();
  if (dev_run) printf("highs.run(); returns %d\n", (int)return_status);
  REQUIRE(return_status == BeersStatus::kError);
  lp.a_matrix_.value_[0] = 1e-300;
  return_status = beers.passModel(lp);
  if (dev_run)
    printf("highs.passModel(filename); returns %d\n", (int)return_status);
  REQUIRE(return_status == BeersStatus::kWarning);
  // Solving a model with a small value results in BeersStatus::kOk
  return_status = beers.run();
  if (dev_run) printf("highs.run(); returns %d\n", (int)return_status);
  REQUIRE(return_status == BeersStatus::kOk);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kInfeasible);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("LP-inf-cost", "[highs_data]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  BeersLp lp;
  const double my_infinite_bound = 1e30;
  const double my_infinite_cost = kBeersInf;
  const double my_large_cost = 1e20;
  beers.setOptionValue("infinite_cost", my_infinite_cost);
  lp.num_col_ = 3;
  lp.num_row_ = 2;
  lp.col_cost_ = {-3, -2, -my_infinite_cost};
  lp.col_lower_ = {0.0, 0.0, 0.0};
  lp.col_upper_ = {my_infinite_bound, my_infinite_bound, 1};
  lp.row_lower_ = {-my_infinite_bound, 12};
  lp.row_upper_ = {7.0, 12.0};
  lp.a_matrix_.start_ = {0, 2, 4, 6};
  lp.a_matrix_.index_ = {0, 1, 0, 1, 0, 1};
  lp.a_matrix_.value_ = {1.0, 4.0, 1.0, 2.0, 1, 1.0};

  lp.integrality_.resize(lp.num_col_);
  lp.integrality_[0] = BeersVarType::kContinuous;
  lp.integrality_[0] = BeersVarType::kContinuous;
  lp.integrality_[0] = BeersVarType::kInteger;

  BeersStatus status = beers.passModel(lp);
  REQUIRE(status == BeersStatus::kOk);
  REQUIRE(beers.getLp().has_infinite_cost_);

  status = beers.run();
  REQUIRE(status == BeersStatus::kOk);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kOptimal);

  // Now just make the cost large
  status = beers.changeColCost(2, -my_large_cost);
  REQUIRE(status == BeersStatus::kOk);
  REQUIRE(!beers.getLp().has_infinite_cost_);

  status = beers.run();
  REQUIRE(status == BeersStatus::kOk);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kOptimal);

  // Now transform to LP and make cost infinite
  status = beers.changeColCost(2, -my_infinite_cost);
  status = beers.changeColIntegrality(2, BeersVarType::kContinuous);
  REQUIRE(status == BeersStatus::kOk);
  REQUIRE(beers.getLp().has_infinite_cost_);

  status = beers.run();
  REQUIRE(status == BeersStatus::kOk);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kOptimal);
  beers.clearModel();

  // Formulate min -inf x s.t. x <= 2; 1 <= x <= 3
  //
  // Fixing x at 3 is infeasible, so kUnknown status should be
  // returned with kWarning
  lp.num_col_ = 1;
  lp.num_row_ = 1;
  lp.col_cost_ = {-my_infinite_cost};
  lp.col_lower_ = {1};
  lp.col_upper_ = {3};
  lp.row_lower_ = {-my_infinite_bound};
  lp.row_upper_ = {2};
  lp.a_matrix_.start_ = {0, 1};
  lp.a_matrix_.index_ = {0};
  lp.a_matrix_.value_ = {1};

  lp.integrality_.clear();

  status = beers.passModel(lp);
  REQUIRE(status == BeersStatus::kOk);
  REQUIRE(beers.getLp().has_infinite_cost_);

  status = beers.run();
  REQUIRE(status == BeersStatus::kWarning);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kUnknown);

  beers.changeObjectiveSense(ObjSense::kMaximize);
  // Switching to maximization, fixing x at 1 is feasible, so kOk
  // status should be returned with kOptimal and objective = -inf

  status = beers.run();
  REQUIRE(status == BeersStatus::kOk);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kOptimal);
  REQUIRE(beers.getInfo().objective_function_value == -my_infinite_cost);

  // Formulate min -inf x s.t. x <= 2; 0.5 <= x <= 3.5; x integer
  //
  // Fixing x at 3 is infeasible, so kUnknown status should be
  // returned with kWarning

  beers.clearModel();

  lp.num_col_ = 1;
  lp.num_row_ = 1;
  lp.col_cost_ = {-my_infinite_cost};
  lp.col_lower_ = {0.5};
  lp.col_upper_ = {3.5};
  lp.row_lower_ = {-my_infinite_bound};
  lp.row_upper_ = {2};
  lp.a_matrix_.start_ = {0, 1};
  lp.a_matrix_.index_ = {0};
  lp.a_matrix_.value_ = {1};
  lp.integrality_ = {BeersVarType::kInteger};
  status = beers.passModel(lp);
  REQUIRE(status == BeersStatus::kOk);
  REQUIRE(beers.getLp().has_infinite_cost_);

  status = beers.run();
  REQUIRE(status == BeersStatus::kWarning);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kUnknown);

  beers.changeObjectiveSense(ObjSense::kMaximize);
  // Switching to maximization, fixing x at 1 is feasible, so kOk
  // status should be returned with kOptimal and objective = -inf

  status = beers.run();
  REQUIRE(status == BeersStatus::kOk);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kOptimal);
  REQUIRE(beers.getInfo().objective_function_value == -my_infinite_cost);
  // Check that x was fixed at 1, not 0.5
  REQUIRE(beers.getSolution().col_value[0] == 1);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("LP-change-coefficient", "[highs_data]") {
  std::string filename;
  filename = std::string(BEERS_DIR) + "/check/instances/avgas.mps";
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  beers.readModel(filename);
  const BeersInt change_coefficient_col = 4;
  const BeersInt zero_coefficient_row = 4;
  const BeersInt add_coefficient_row = 5;
  const double zero_coefficient_value = 1e-10;
  const double add_coefficient_value = -3;
  double required_objective_value;
  double delta_objective_value;
  double original_value;
  REQUIRE(beers.getCoeff(zero_coefficient_row, change_coefficient_col,
                         original_value) == BeersStatus::kOk);
  REQUIRE(original_value == -1);
  // Change coefficient (4, 4) from -1 to a small value - zeroing it
  REQUIRE(beers.changeCoeff(zero_coefficient_row, change_coefficient_col,
                            zero_coefficient_value) == BeersStatus::kOk);
  required_objective_value = -8.6666666667;
  beers.run();
  delta_objective_value = std::fabs(required_objective_value -
                                    beers.getInfo().objective_function_value);
  REQUIRE(delta_objective_value < 1e-8);

  // Restore coefficient (4, 4)
  REQUIRE(beers.changeCoeff(zero_coefficient_row, change_coefficient_col,
                            original_value) == BeersStatus::kOk);
  required_objective_value = -7.75;
  beers.run();
  delta_objective_value = std::fabs(required_objective_value -
                                    beers.getInfo().objective_function_value);
  REQUIRE(delta_objective_value < 1e-8);

  // Change coefficient (5, 4) to -3
  REQUIRE(beers.changeCoeff(add_coefficient_row, change_coefficient_col,
                            add_coefficient_value) == BeersStatus::kOk);
  required_objective_value = -7.5;
  beers.run();
  delta_objective_value = std::fabs(required_objective_value -
                                    beers.getInfo().objective_function_value);
  REQUIRE(delta_objective_value < 1e-8);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("LP-illegal-empty-start-ok", "[highs_data]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  BeersLp lp;
  lp.num_col_ = 0;
  lp.num_row_ = 1;
  lp.row_lower_ = {-inf};
  lp.row_upper_ = {1};
  lp.a_matrix_.start_ = {1};
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
  REQUIRE(beers.getLp().a_matrix_.start_[0] == 0);
}

TEST_CASE("LP-row-wise", "[highs_data]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  BeersLp lp;
  lp.sense_ = ObjSense::kMaximize;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_cost_ = {10, 25};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {inf, inf};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 2, 1, 4};
  lp.row_lower_ = {-inf, -inf};
  lp.row_upper_ = {80, 120};
  beers.passModel(lp);
  beers.run();

  beers.resetGlobalScheduler(true);
}

TEST_CASE("LP-infeasible-bounds", "[highs_data]") {
  Beers beers;
  double epsilon = 1e-10;
  beers.setOptionValue("output_flag", dev_run);
  BeersLp lp;
  lp.sense_ = ObjSense::kMaximize;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_cost_ = {10, 25};
  lp.col_lower_ = {1, 2.5 + epsilon};
  lp.col_upper_ = {1 - epsilon, 2.5 - 2 * epsilon};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 2, 1, 4};
  lp.row_lower_ = {6, -inf};
  lp.row_upper_ = {6 - epsilon, 11 - epsilon};
  beers.passModel(lp);
  beers.run();
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kOptimal);
  if (dev_run) beers.writeSolution("", 1);

  beers.changeColBounds(0, 0, -1);
  beers.run();
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kInfeasible);

  beers.resetGlobalScheduler(true);
}
