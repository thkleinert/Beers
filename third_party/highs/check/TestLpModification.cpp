#include "Avgas.h"
#include "HCheckConfig.h"
#include "Beers.h"
#include "SpecialLps.h"
#include "catch.hpp"
#include "lp_data/BeersLpUtils.h"
#include "util/BeersRandom.h"
#include "util/BeersTimer.h"
#include "util/BeersUtils.h"

const bool dev_run = false;
// const double inf = kBeersInf;
const double double_equal_tolerance = 1e-5;
void BeersStatusReport(const BeersLogOptions& log_options, std::string message,
                       BeersStatus status);

void callRun(Beers& beers, const BeersLogOptions& log_options,
             std::string message, const BeersStatus require_return_status);

bool areLpColEqual(const BeersInt num_col0, const double* colCost0,
                   const double* colLower0, const double* colUpper0,
                   const BeersInt num_nz0, const BeersInt* Astart0,
                   const BeersInt* Aindex0, const double* Avalue0,
                   const BeersInt num_col1, const double* colCost1,
                   const double* colLower1, const double* colUpper1,
                   const BeersInt num_nz1, const BeersInt* Astart1,
                   const BeersInt* Aindex1, const double* Avalue1,
                   const double infinite_bound);

bool areLpRowEqual(const BeersInt num_row0, const double* rowLower0,
                   const double* rowUpper0, const BeersInt num_nz0,
                   const BeersInt* ARstart0, const BeersInt* ARindex0,
                   const double* ARvalue0, const BeersInt num_row1,
                   const double* rowLower1, const double* rowUpper1,
                   const BeersInt num_nz1, const BeersInt* ARstart1,
                   const BeersInt* ARindex1, const double* ARvalue1,
                   const double infinite_bound);

bool areLpEqual(const BeersLp lp0, const BeersLp lp1,
                const double infinite_bound);

bool equalSparseVectors(const BeersInt dim, const BeersInt num_nz0,
                        const BeersInt* index0, const double* value0,
                        const BeersInt num_nz1, const BeersInt* index1,
                        const double* value1);

void testDeleteKeep(const BeersIndexCollection& index_collection);

bool testAllDeleteKeep(BeersInt num_row);

void messageReportLp(const char* message, const BeersLp& lp);

void messageReportMatrix(const char* message, const BeersInt num_col,
                         const BeersInt num_nz, const BeersInt* start,
                         const BeersInt* index, const double* value);

TEST_CASE("LP-717-od", "[highs_data]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  REQUIRE(beers.addCol(0.0, -inf, inf, 0, nullptr, nullptr) ==
          BeersStatus::kOk);
  std::vector<BeersInt> index = {0};
  std::vector<double> value = {1.0};
  REQUIRE(beers.addRow(2.0, inf, 1, index.data(), value.data()) ==
          BeersStatus::kOk);
  REQUIRE(beers.addCol(0.0, -inf, inf, 0, nullptr, nullptr) ==
          BeersStatus::kOk);
  REQUIRE(beers.run() == BeersStatus::kOk);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("LP-717-full0", "[highs_data]") {
  // Add columns to an LP with a small matrix held row-wise so that
  // the orientation is flipped
  BeersInt row_block_num_col = 2;
  BeersInt row_block_num_row = 3;
  BeersInt col_block_num_col = 3;

  BeersLp lp;
  lp.num_col_ = row_block_num_col + col_block_num_col;
  lp.num_row_ = row_block_num_row;
  lp.col_cost_ = {-2, -1, -2, -3, -3};
  lp.col_lower_ = {0, 0, 0, 0, 0};
  lp.col_upper_ = {1, 1, 1, 1, 1};
  lp.row_lower_ = {-inf, -inf, -inf};
  lp.row_upper_ = {-2, 2, 1};
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = {0, 3, 8, 10};
  lp.a_matrix_.index_ = {0, 2, 4, 0, 1, 2, 3, 4, 1, 3};
  lp.a_matrix_.value_ = {1, -1, -3, 1, 1, 1, -2, 3, 1, 2};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  const BeersLp& beers_lp = beers.getLp();
  beers.passModel(lp);
  beers.run();
  if (dev_run) beers.writeSolution("", 1);
  BeersInfo info0 = beers.getInfo();
  BeersSolution solution0 = beers.getSolution();
  beers.clear();
  if (!dev_run) beers.setOptionValue("output_flag", false);
  std::vector<double> row_block_col_cost;
  std::vector<double> row_block_col_lower;
  std::vector<double> row_block_col_upper;
  std::vector<double> row_block_row_lower;
  std::vector<double> row_block_row_upper;

  std::vector<double> col_block_col_cost;
  std::vector<double> col_block_col_lower;
  std::vector<double> col_block_col_upper;
  std::vector<double> col_block_row_lower;
  std::vector<double> col_block_row_upper;

  for (BeersInt iCol = 0; iCol < lp.num_col_; iCol++) {
    if (iCol < row_block_num_col) {
      row_block_col_cost.push_back(lp.col_cost_[iCol]);
      row_block_col_lower.push_back(lp.col_lower_[iCol]);
      row_block_col_upper.push_back(lp.col_upper_[iCol]);
    } else {
      col_block_col_cost.push_back(lp.col_cost_[iCol]);
      col_block_col_lower.push_back(lp.col_lower_[iCol]);
      col_block_col_upper.push_back(lp.col_upper_[iCol]);
    }
  }
  row_block_row_lower = lp.row_lower_;
  row_block_row_upper = lp.row_upper_;

  BeersInt row_block_num_nz;
  std::vector<BeersInt> row_block_start;
  std::vector<BeersInt> row_block_index;
  std::vector<double> row_block_value;

  for (BeersInt iRow = 0; iRow < row_block_num_row; iRow++) {
    row_block_start.push_back(row_block_index.size());
    for (BeersInt iEl = lp.a_matrix_.start_[iRow];
         iEl < lp.a_matrix_.start_[iRow + 1]; iEl++) {
      BeersInt iCol = lp.a_matrix_.index_[iEl];
      if (iCol < row_block_num_col) {
        row_block_index.push_back(iCol);
        row_block_value.push_back(lp.a_matrix_.value_[iEl]);
      }
    }
  }
  row_block_num_nz = row_block_index.size();

  REQUIRE(beers.addCols(row_block_num_col, row_block_col_cost.data(),
                        row_block_col_lower.data(), row_block_col_upper.data(),
                        0, nullptr, nullptr, nullptr) == BeersStatus::kOk);

  REQUIRE(beers.addRows(row_block_num_row, row_block_row_lower.data(),
                        row_block_row_upper.data(), row_block_num_nz,
                        row_block_start.data(), row_block_index.data(),
                        row_block_value.data()) == BeersStatus::kOk);

  if (dev_run)
    printf("After adding a row-wise matrix, LP matrix has format %d\n",
           (int)beers_lp.a_matrix_.format_);

  // Column block
  BeersInt col_block_num_nz = 6;
  std::vector<BeersInt> col_block_start = {0, 2, 4};
  std::vector<BeersInt> col_block_index = {0, 1, 1, 2, 0, 1};
  std::vector<double> col_block_value = {-1, 1, -2, 2, -3, 3};
  REQUIRE(beers.addCols(col_block_num_col, col_block_col_cost.data(),
                        col_block_col_lower.data(), col_block_col_upper.data(),
                        col_block_num_nz, col_block_start.data(),
                        col_block_index.data(),
                        col_block_value.data()) == BeersStatus::kOk);
  if (dev_run)
    printf("After adding a column-wise matrix, LP matrix has format %d\n",
           (int)beers_lp.a_matrix_.format_);

  beers.run();
  if (dev_run) beers.writeSolution("", 1);
  if (dev_run)
    printf("After run() LP matrix has format %d\n",
           (int)beers_lp.a_matrix_.format_);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("LP-717-full1", "[highs_data]") {
  // Add columns to an LP with a larger matrix held row-wise so that
  // the orientation is not flipped
  BeersInt row_block_num_col = 5;
  BeersInt row_block_num_row = 3;
  BeersInt col_block_num_col = 3;

  BeersLp lp;
  lp.num_col_ = row_block_num_col + col_block_num_col;
  lp.num_row_ = row_block_num_row;
  lp.col_cost_ = {-1, -1, -1, -1, -2, -2, -3, -3};
  lp.col_lower_ = {0, 0, 0, 0, 0, 0, 0, 0};
  lp.col_upper_ = {1, 1, 1, 1, 1, 1, 1, 1};
  lp.row_lower_ = {-inf, -inf, -inf};
  lp.row_upper_ = {-5, 5, 1};
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = {0, 5, 13, 16};
  lp.a_matrix_.index_ = {0, 2, 4, 5, 7, 0, 1, 2, 3, 4, 5, 6, 7, 1, 3, 6};
  lp.a_matrix_.value_ = {1, -1, 1, -1, -3, 1, 1, 1, 1, 1, 1, -2, 3, 1, -1, 2};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  const BeersLp& beers_lp = beers.getLp();
  beers.passModel(lp);
  beers.run();
  if (dev_run) beers.writeSolution("", 1);
  BeersInfo info0 = beers.getInfo();
  BeersSolution solution0 = beers.getSolution();
  beers.clear();
  if (!dev_run) beers.setOptionValue("output_flag", false);
  std::vector<double> row_block_col_cost;
  std::vector<double> row_block_col_lower;
  std::vector<double> row_block_col_upper;
  std::vector<double> row_block_row_lower;
  std::vector<double> row_block_row_upper;

  std::vector<double> col_block_col_cost;
  std::vector<double> col_block_col_lower;
  std::vector<double> col_block_col_upper;
  std::vector<double> col_block_row_lower;
  std::vector<double> col_block_row_upper;

  for (BeersInt iCol = 0; iCol < lp.num_col_; iCol++) {
    if (iCol < row_block_num_col) {
      row_block_col_cost.push_back(lp.col_cost_[iCol]);
      row_block_col_lower.push_back(lp.col_lower_[iCol]);
      row_block_col_upper.push_back(lp.col_upper_[iCol]);
    } else {
      col_block_col_cost.push_back(lp.col_cost_[iCol]);
      col_block_col_lower.push_back(lp.col_lower_[iCol]);
      col_block_col_upper.push_back(lp.col_upper_[iCol]);
    }
  }
  row_block_row_lower = lp.row_lower_;
  row_block_row_upper = lp.row_upper_;

  BeersInt row_block_num_nz;
  std::vector<BeersInt> row_block_start;
  std::vector<BeersInt> row_block_index;
  std::vector<double> row_block_value;

  for (BeersInt iRow = 0; iRow < row_block_num_row; iRow++) {
    row_block_start.push_back(row_block_index.size());
    for (BeersInt iEl = lp.a_matrix_.start_[iRow];
         iEl < lp.a_matrix_.start_[iRow + 1]; iEl++) {
      BeersInt iCol = lp.a_matrix_.index_[iEl];
      if (iCol < row_block_num_col) {
        row_block_index.push_back(iCol);
        row_block_value.push_back(lp.a_matrix_.value_[iEl]);
      }
    }
  }
  row_block_num_nz = row_block_index.size();

  REQUIRE(beers.addCols(row_block_num_col, row_block_col_cost.data(),
                        row_block_col_lower.data(), row_block_col_upper.data(),
                        0, nullptr, nullptr, nullptr) == BeersStatus::kOk);

  REQUIRE(beers.addRows(row_block_num_row, row_block_row_lower.data(),
                        row_block_row_upper.data(), row_block_num_nz,
                        row_block_start.data(), row_block_index.data(),
                        row_block_value.data()) == BeersStatus::kOk);

  if (dev_run)
    printf("After adding a row-wise matrix, LP matrix has format %d\n",
           (int)beers_lp.a_matrix_.format_);

  // Column block
  BeersInt col_block_num_nz = 6;
  std::vector<BeersInt> col_block_start = {0, 2, 4};
  std::vector<BeersInt> col_block_index = {0, 1, 1, 2, 0, 1};
  std::vector<double> col_block_value = {-1, 1, -2, 2, -3, 3};
  REQUIRE(beers.addCols(col_block_num_col, col_block_col_cost.data(),
                        col_block_col_lower.data(), col_block_col_upper.data(),
                        col_block_num_nz, col_block_start.data(),
                        col_block_index.data(),
                        col_block_value.data()) == BeersStatus::kOk);
  if (dev_run)
    printf("After adding a column-wise matrix, LP matrix has format %d\n",
           (int)beers_lp.a_matrix_.format_);

  const bool equal_lp = lp == beers_lp;
  REQUIRE(equal_lp);
  beers.run();
  if (dev_run) beers.writeSolution("", 1);
  if (dev_run)
    printf("After run() LP matrix has format %d\n",
           (int)beers_lp.a_matrix_.format_);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("LP-717-full2", "[highs_data]") {
  // Add columns and then rows to an LP with a larger matrix held
  // row-wise so that the orientation is not flipped
  BeersInt row_block_num_col = 5;
  BeersInt row_block_num_row = 3;
  BeersInt col_block_num_col = 3;

  BeersLp lp;
  lp.num_col_ = row_block_num_col + col_block_num_col;
  lp.num_row_ = 2 * row_block_num_row;
  lp.col_cost_ = {-1, -1, -1, -1, -2, -2, -3, -3};
  lp.col_lower_ = {0, 0, 0, 0, 0, 0, 0, 0};
  lp.col_upper_ = {1, 1, 1, 1, 1, 1, 1, 1};
  lp.row_lower_ = {-inf, -inf, -inf};
  lp.row_upper_ = {-1, 6, 2};
  for (BeersInt iRow = 0; iRow < row_block_num_row; iRow++) {
    lp.row_lower_.push_back(lp.row_lower_[iRow]);
    lp.row_upper_.push_back(lp.row_upper_[iRow]);
  }
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = {0, 5, 13, 16, 19, 24, 26};
  lp.a_matrix_.index_ = {0, 2, 4, 5, 7, 0, 1, 2, 3, 4, 5, 6, 7,
                         1, 3, 6, 0, 2, 4, 0, 1, 2, 3, 4, 1, 3};
  lp.a_matrix_.value_ = {1, -1, 1, -1, -3, 1, 1, 1, 1, 1, 1, -2, 3,
                         1, -1, 2, 1,  -1, 1, 1, 1, 1, 1, 1, 1,  -1};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  const BeersLp& beers_lp = beers.getLp();
  beers.passModel(lp);
  beers.run();
  if (dev_run) beers.writeSolution("", 1);
  BeersInfo info0 = beers.getInfo();
  BeersSolution solution0 = beers.getSolution();
  beers.clear();
  if (!dev_run) beers.setOptionValue("output_flag", false);
  std::vector<double> row_block_col_cost;
  std::vector<double> row_block_col_lower;
  std::vector<double> row_block_col_upper;
  std::vector<double> row_block_row_lower;
  std::vector<double> row_block_row_upper;

  std::vector<double> col_block_col_cost;
  std::vector<double> col_block_col_lower;
  std::vector<double> col_block_col_upper;
  std::vector<double> col_block_row_lower;
  std::vector<double> col_block_row_upper;

  for (BeersInt iCol = 0; iCol < lp.num_col_; iCol++) {
    if (iCol < row_block_num_col) {
      row_block_col_cost.push_back(lp.col_cost_[iCol]);
      row_block_col_lower.push_back(lp.col_lower_[iCol]);
      row_block_col_upper.push_back(lp.col_upper_[iCol]);
    } else {
      col_block_col_cost.push_back(lp.col_cost_[iCol]);
      col_block_col_lower.push_back(lp.col_lower_[iCol]);
      col_block_col_upper.push_back(lp.col_upper_[iCol]);
    }
  }
  row_block_row_lower = lp.row_lower_;
  row_block_row_upper = lp.row_upper_;

  BeersInt row_block_num_nz;
  std::vector<BeersInt> row_block_start;
  std::vector<BeersInt> row_block_index;
  std::vector<double> row_block_value;

  for (BeersInt iRow = 0; iRow < row_block_num_row; iRow++) {
    row_block_start.push_back(row_block_index.size());
    for (BeersInt iEl = lp.a_matrix_.start_[iRow];
         iEl < lp.a_matrix_.start_[iRow + 1]; iEl++) {
      BeersInt iCol = lp.a_matrix_.index_[iEl];
      if (iCol < row_block_num_col) {
        row_block_index.push_back(iCol);
        row_block_value.push_back(lp.a_matrix_.value_[iEl]);
      }
    }
  }
  row_block_num_nz = row_block_index.size();

  REQUIRE(beers.addCols(row_block_num_col, row_block_col_cost.data(),
                        row_block_col_lower.data(), row_block_col_upper.data(),
                        0, nullptr, nullptr, nullptr) == BeersStatus::kOk);

  REQUIRE(beers.addRows(row_block_num_row, row_block_row_lower.data(),
                        row_block_row_upper.data(), row_block_num_nz,
                        row_block_start.data(), row_block_index.data(),
                        row_block_value.data()) == BeersStatus::kOk);

  if (dev_run)
    printf("After adding a row-wise matrix, LP matrix has format %d\n",
           (int)beers_lp.a_matrix_.format_);

  // Column block
  BeersInt col_block_num_nz = 6;
  std::vector<BeersInt> col_block_start = {0, 2, 4};
  std::vector<BeersInt> col_block_index = {0, 1, 1, 2, 0, 1};
  std::vector<double> col_block_value = {-1, 1, -2, 2, -3, 3};
  REQUIRE(beers.addCols(col_block_num_col, col_block_col_cost.data(),
                        col_block_col_lower.data(), col_block_col_upper.data(),
                        col_block_num_nz, col_block_start.data(),
                        col_block_index.data(),
                        col_block_value.data()) == BeersStatus::kOk);
  if (dev_run)
    printf("After adding a column-wise matrix, LP matrix has format %d\n",
           (int)beers_lp.a_matrix_.format_);

  REQUIRE(beers.addRows(row_block_num_row, row_block_row_lower.data(),
                        row_block_row_upper.data(), row_block_num_nz,
                        row_block_start.data(), row_block_index.data(),
                        row_block_value.data()) == BeersStatus::kOk);

  if (dev_run)
    printf("After adding a row-wise matrix, LP matrix has format %d\n",
           (int)beers_lp.a_matrix_.format_);

  const bool equal_lp = lp == beers_lp;
  REQUIRE(equal_lp);
  beers.run();
  if (dev_run) beers.writeSolution("", 1);
  if (dev_run)
    printf("After run() LP matrix has format %d\n",
           (int)beers_lp.a_matrix_.format_);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("LP-modification", "[highs_data]") {
  if (dev_run) printf("testAllDeleteKeep\n");
  testAllDeleteKeep(10);

  BeersOptions options;
  //  options.log_dev_level = kBeersLogDevLevelVerbose;

  Avgas avgas;
  BeersInt num_row = 0;
  BeersInt num_row_nz = 0;
  std::vector<double> rowLower;
  std::vector<double> rowUpper;
  std::vector<BeersInt> ARstart;
  std::vector<BeersInt> ARindex;
  std::vector<double> ARvalue;

  for (BeersInt row = 0; row < avgas_num_row; row++) {
    avgas.addRow(row, num_row, num_row_nz, rowLower, rowUpper, ARstart, ARindex,
                 ARvalue);
  }

  BeersInt num_col = 0;
  BeersInt num_col_nz = 0;
  std::vector<double> colCost;
  std::vector<double> colLower;
  std::vector<double> colUpper;
  std::vector<BeersInt> Astart;
  std::vector<BeersInt> Aindex;
  std::vector<double> Avalue;
  for (BeersInt col = 0; col < avgas_num_col; col++) {
    avgas.addCol(col, num_col, num_col_nz, colCost, colLower, colUpper, Astart,
                 Aindex, Avalue);
  }

  BeersStatus return_status;
  BeersModelStatus model_status;

  // Create two empty LPs: one to be initialised as AVGAS by adding
  // all the columns and rows separately, the other to be built by
  // adding piecemeal.
  BeersLp avgas_lp;
  BeersLp lp;

  Beers avgas_beers;
  avgas_beers.passOptions(options);
  if (!dev_run) avgas_beers.setOptionValue("output_flag", false);
  return_status = avgas_beers.passModel(avgas_lp);
  BeersStatusReport(options.log_options, "avgas_highs.passModel(avgas_lp)",
                    return_status);
  REQUIRE(return_status == BeersStatus::kOk);

  REQUIRE(avgas_beers.addCols(num_col, colCost.data(), colLower.data(),
                              colUpper.data(), 0, NULL, NULL,
                              NULL) == BeersStatus::kOk);
  REQUIRE(avgas_beers.addRows(num_row, rowLower.data(), rowUpper.data(),
                              num_row_nz, ARstart.data(), ARindex.data(),
                              ARvalue.data()) == BeersStatus::kOk);

  //  return_status = avgas_beers.writeModel("");

  Beers beers;
  beers.passOptions(options);
  if (!dev_run) beers.setOptionValue("output_flag", false);
  return_status = beers.setOptionValue("beers_debug_level", 3);
  REQUIRE(return_status == BeersStatus::kOk);

  lp.model_name_ = "Building avgas";
  return_status = beers.passModel(lp);
  REQUIRE(return_status == BeersStatus::kOk);

  model_status = beers.getModelStatus();
  REQUIRE(model_status == BeersModelStatus::kNotset);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  model_status = beers.getModelStatus();
  REQUIRE(model_status == BeersModelStatus::kModelEmpty);

  // Adding column vectors and matrix to model with no rows returns an error
  REQUIRE(beers.addCols(num_col, colCost.data(), colLower.data(),
                        colUpper.data(), num_col_nz, Astart.data(),
                        Aindex.data(), Avalue.data()) == BeersStatus::kError);

  // Adding column vectors to model with no rows returns OK
  REQUIRE(beers.addCols(num_col, colCost.data(), colLower.data(),
                        colUpper.data(), 0, NULL, NULL,
                        NULL) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  //  return_status = highs.writeModel("");

  // Adding row vectors and matrix to model with columns returns OK
  REQUIRE(beers.addRows(num_row, rowLower.data(), rowUpper.data(), num_row_nz,
                        ARstart.data(), ARindex.data(),
                        ARvalue.data()) == BeersStatus::kOk);

  //  return_status = highs.writeModel("");

  REQUIRE(
      areLpEqual(beers.getLp(), avgas_beers.getLp(), options.infinite_bound));

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  model_status = beers.getModelStatus();
  REQUIRE(model_status == BeersModelStatus::kOptimal);

  double avgas_optimal_objective_value;
  beers.getInfoValue("objective_function_value", avgas_optimal_objective_value);
  double optimal_objective_value;

  // Getting columns from the LP is OK
  BeersInt col1357_col_mask[] = {0, 1, 0, 1, 0, 1, 0, 1};
  BeersInt col1357_col_set[] = {1, 3, 5, 7};
  BeersInt col1357_illegal_col_set[] = {3, 7, 1, 5};
  BeersInt col1357_num_ix = 4;
  BeersInt col1357_num_col;
  BeersInt col1357_num_nz;
  double* col1357_cost = (double*)malloc(sizeof(double) * col1357_num_ix);
  double* col1357_lower = (double*)malloc(sizeof(double) * col1357_num_ix);
  double* col1357_upper = (double*)malloc(sizeof(double) * col1357_num_ix);
  BeersInt* col1357_start =
      (BeersInt*)malloc(sizeof(BeersInt) * col1357_num_ix);
  BeersInt* col1357_index = (BeersInt*)malloc(sizeof(BeersInt) * num_col_nz);
  double* col1357_value = (double*)malloc(sizeof(double) * num_col_nz);

  REQUIRE(beers.getCols(3, 6, col1357_num_col, col1357_cost, col1357_lower,
                        col1357_upper, col1357_num_nz, col1357_start,
                        col1357_index, col1357_value) == BeersStatus::kOk);

  REQUIRE(beers.getCols(col1357_num_ix, col1357_illegal_col_set,
                        col1357_num_col, col1357_cost, col1357_lower,
                        col1357_upper, col1357_num_nz, col1357_start,
                        col1357_index, col1357_value) == BeersStatus::kError);

  REQUIRE(beers.getCols(col1357_num_ix, col1357_col_set, col1357_num_col,
                        col1357_cost, col1357_lower, col1357_upper,
                        col1357_num_nz, col1357_start, col1357_index,
                        col1357_value) == BeersStatus::kOk);

  REQUIRE(beers.getCols(col1357_col_mask, col1357_num_col, col1357_cost,
                        col1357_lower, col1357_upper, col1357_num_nz,
                        col1357_start, col1357_index,
                        col1357_value) == BeersStatus::kOk);

  // Try to delete an empty range of cols: OK
  REQUIRE(beers.deleteCols(0, -1) == BeersStatus::kOk);

  // Try to delete more cols than there are: ERROR
  REQUIRE(beers.deleteCols(0, num_col + 1) == BeersStatus::kError);

  REQUIRE(beers.deleteCols(col1357_num_ix, col1357_col_set) ==
          BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  REQUIRE(beers.addCols(col1357_num_col, col1357_cost, col1357_lower,
                        col1357_upper, col1357_num_nz, col1357_start,
                        col1357_index, col1357_value) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  model_status = beers.getModelStatus();
  REQUIRE(model_status == BeersModelStatus::kOptimal);

  beers.getInfoValue("objective_function_value", optimal_objective_value);
  REQUIRE(optimal_objective_value == avgas_optimal_objective_value);

  // Delete all the columns: OK
  REQUIRE(beers.deleteCols(0, num_col - 1) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  // Delete all the rows: OK
  REQUIRE(beers.deleteRows(0, num_row - 1) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  // Adding column vectors to model with no rows returns OK
  REQUIRE(beers.addCols(num_col, colCost.data(), colLower.data(),
                        colUpper.data(), 0, NULL, NULL,
                        NULL) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  // Adding row vectors and matrix to model with columns returns OK
  REQUIRE(beers.addRows(num_row, rowLower.data(), rowUpper.data(), num_row_nz,
                        ARstart.data(), ARindex.data(),
                        ARvalue.data()) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  // Getting rows from the LP is OK
  BeersInt from_row_ix = 0;
  BeersInt to_row_ix = 3;
  BeersInt row0135789_row_set[] = {0, 1, 3, 5, 7, 8, 9};
  BeersInt row0135789_row_mask[] = {1, 1, 0, 1, 0, 1, 0, 1, 1, 1};
  BeersInt row0135789_num_ix = 7;
  BeersInt row0135789_num_row;
  BeersInt row0135789_num_nz;
  double* row0135789_lower =
      (double*)malloc(sizeof(double) * row0135789_num_ix);
  double* row0135789_upper =
      (double*)malloc(sizeof(double) * row0135789_num_ix);
  BeersInt* row0135789_start =
      (BeersInt*)malloc(sizeof(BeersInt) * row0135789_num_ix);
  BeersInt* row0135789_index = (BeersInt*)malloc(sizeof(BeersInt) * num_row_nz);
  double* row0135789_value = (double*)malloc(sizeof(double) * num_row_nz);

  REQUIRE(beers.getRows(from_row_ix, to_row_ix, row0135789_num_row,
                        row0135789_lower, row0135789_upper, row0135789_num_nz,
                        row0135789_start, row0135789_index,
                        row0135789_value) == BeersStatus::kOk);

  REQUIRE(beers.getRows(row0135789_num_ix, row0135789_row_set,
                        row0135789_num_row, row0135789_lower, row0135789_upper,
                        row0135789_num_nz, row0135789_start, row0135789_index,
                        row0135789_value) == BeersStatus::kOk);

  REQUIRE(beers.getRows(row0135789_row_mask, row0135789_num_row,
                        row0135789_lower, row0135789_upper, row0135789_num_nz,
                        row0135789_start, row0135789_index,
                        row0135789_value) == BeersStatus::kOk);

  REQUIRE(beers.getRows(row0135789_num_ix, row0135789_row_set,
                        row0135789_num_row, row0135789_lower, row0135789_upper,
                        row0135789_num_nz, row0135789_start, row0135789_index,
                        row0135789_value) == BeersStatus::kOk);

  REQUIRE(beers.deleteRows(row0135789_num_ix, row0135789_row_set) ==
          BeersStatus::kOk);

  BeersInt row012_row_set[] = {0, 1, 2};
  BeersInt row012_row_mask[] = {1, 1, 1};
  BeersInt row012_num_ix = 3;
  BeersInt row012_num_row;
  BeersInt row012_num_nz;
  double* row012_lower = (double*)malloc(sizeof(double) * row012_num_ix);
  double* row012_upper = (double*)malloc(sizeof(double) * row012_num_ix);
  BeersInt* row012_start = (BeersInt*)malloc(sizeof(BeersInt) * row012_num_ix);
  BeersInt* row012_index = (BeersInt*)malloc(sizeof(BeersInt) * num_row_nz);
  double* row012_value = (double*)malloc(sizeof(double) * num_row_nz);

  REQUIRE(beers.getRows(row012_num_ix, row012_row_set, row012_num_row,
                        row012_lower, row012_upper, row012_num_nz, row012_start,
                        row012_index, row012_value) == BeersStatus::kOk);

  REQUIRE(beers.deleteRows(row012_row_mask) == BeersStatus::kOk);

  // Delete all the columns: OK
  REQUIRE(beers.deleteCols(0, num_col - 1) == BeersStatus::kOk);

  messageReportLp("After deleting all columns", beers.getLp());

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  // Can't add rows with no columns
  REQUIRE(beers.addRows(row0135789_num_row, row0135789_lower, row0135789_upper,
                        row0135789_num_nz, row0135789_start, row0135789_index,
                        row0135789_value) == BeersStatus::kError);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  // Adding column vectors to model with no rows returns OK
  REQUIRE(beers.addCols(num_col, colCost.data(), colLower.data(),
                        colUpper.data(), 0, NULL, NULL,
                        NULL) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  REQUIRE(beers.addRows(row0135789_num_row, row0135789_lower, row0135789_upper,
                        row0135789_num_nz, row0135789_start, row0135789_index,
                        row0135789_value) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  //  highs.setOptionValue("log_dev_level", 2);
  //  highs.setOptionValue("beers_debug_level", 3);
  //  highs.setOptionValue("output_flag", true);
  REQUIRE(beers.addRows(row012_num_row, row012_lower, row012_upper,
                        row012_num_nz, row012_start, row012_index,
                        row012_value) == BeersStatus::kOk);

  //  messageReportLp("After restoring all rows", highs.getLp());

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  //  highs.setOptionValue("log_dev_level", 0);
  //  highs.setOptionValue("beers_debug_level", 0);
  //  highs.setOptionValue("output_flag", false);

  model_status = beers.getModelStatus();
  REQUIRE(model_status == BeersModelStatus::kOptimal);

  beers.getInfoValue("objective_function_value", optimal_objective_value);
  REQUIRE(std::fabs(optimal_objective_value - avgas_optimal_objective_value) <
          double_equal_tolerance);

  // Try to delete an empty range of rows: OK
  REQUIRE(beers.deleteRows(0, -1) == BeersStatus::kOk);

  // Try to delete more rows than there are: ERROR
  REQUIRE(beers.deleteRows(0, num_row) == BeersStatus::kError);

  REQUIRE(beers.getCols(col1357_col_mask, col1357_num_col, col1357_cost,
                        col1357_lower, col1357_upper, col1357_num_nz,
                        col1357_start, col1357_index,
                        col1357_value) == BeersStatus::kOk);

  REQUIRE(beers.deleteCols(col1357_num_ix, col1357_col_set) ==
          BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  BeersInt col0123_col_mask[] = {1, 1, 1, 1};
  //  BeersInt col0123_col_set[] = {0, 1, 2, 3};
  BeersInt col0123_num_ix = 4;
  BeersInt col0123_num_col;
  BeersInt col0123_num_nz;
  double* col0123_cost = (double*)malloc(sizeof(double) * col0123_num_ix);
  double* col0123_lower = (double*)malloc(sizeof(double) * col0123_num_ix);
  double* col0123_upper = (double*)malloc(sizeof(double) * col0123_num_ix);
  BeersInt* col0123_start =
      (BeersInt*)malloc(sizeof(BeersInt) * col0123_num_ix);
  BeersInt* col0123_index = (BeersInt*)malloc(sizeof(BeersInt) * num_col_nz);
  double* col0123_value = (double*)malloc(sizeof(double) * num_col_nz);

  REQUIRE(beers.getCols(col0123_col_mask, col0123_num_col, col0123_cost,
                        col0123_lower, col0123_upper, col0123_num_nz,
                        col0123_start, col0123_index,
                        col0123_value) == BeersStatus::kOk);
  //  messageReportMatrix("Get col1357 by mask\nRow   ", col1357_num_col,
  //  col1357_num_nz, col1357_start, col1357_index, col1357_value);
  //  messageReportMatrix("Get col0123 by mask\nRow   ", col0123_num_col,
  //  col0123_num_nz, col0123_start, col0123_index, col0123_value);

  REQUIRE(beers.deleteRows(0, num_row - 1) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  REQUIRE(beers.deleteCols(col0123_col_mask) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  // Adding row vectors to model with no columns returns OK
  REQUIRE(beers.addRows(row0135789_num_row, row0135789_lower, row0135789_upper,
                        0, NULL, NULL, NULL) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  REQUIRE(beers.addRows(row012_num_row, row012_lower, row012_upper, 0,
                        row012_start, row012_index,
                        row012_value) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  REQUIRE(beers.addCols(col1357_num_col, col1357_cost, col1357_lower,
                        col1357_upper, col1357_num_nz, col1357_start,
                        col1357_index, col1357_value) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  model_status = beers.getModelStatus();
  REQUIRE(model_status == BeersModelStatus::kOptimal);

  REQUIRE(beers.addCols(col0123_num_col, col0123_cost, col0123_lower,
                        col0123_upper, col0123_num_nz, col0123_start,
                        col0123_index, col0123_value) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  model_status = beers.getModelStatus();
  REQUIRE(model_status == BeersModelStatus::kOptimal);

  beers.getInfoValue("objective_function_value", optimal_objective_value);
  REQUIRE(optimal_objective_value - avgas_optimal_objective_value < 1e-10);

  // Fix columns 1, 3, 5, 7 to check resetting of their nonbasic status
  col1357_lower[0] = 0;
  col1357_lower[1] = 0;
  col1357_lower[2] = 0;
  col1357_lower[3] = 0;
  col1357_upper[0] = 0;
  col1357_upper[1] = 0;
  col1357_upper[2] = 0;
  col1357_upper[3] = 0;

  REQUIRE(beers.changeColsBounds(col1357_num_ix, col1357_col_set, col1357_lower,
                                 col1357_upper) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  // Now restore the upper bounds to check resetting of their nonbasic status
  col1357_upper[0] = 1;
  col1357_upper[1] = 1;
  col1357_upper[2] = 1;
  col1357_upper[3] = 1;

  REQUIRE(beers.changeColsBounds(col1357_num_ix, col1357_col_set, col1357_lower,
                                 col1357_upper) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  beers.getInfoValue("objective_function_value", optimal_objective_value);
  REQUIRE(optimal_objective_value - avgas_optimal_objective_value < 1e-10);

  const BeersLp& local_lp = beers.getLp();
  row0135789_lower[0] = local_lp.row_lower_[0];
  row0135789_lower[1] = local_lp.row_lower_[1];
  row0135789_lower[2] = local_lp.row_lower_[3];
  row0135789_lower[3] = local_lp.row_lower_[5];
  row0135789_lower[4] = local_lp.row_lower_[7];
  row0135789_lower[5] = local_lp.row_lower_[8];
  row0135789_lower[6] = local_lp.row_lower_[9];
  row0135789_upper[0] = local_lp.row_lower_[0];
  row0135789_upper[1] = local_lp.row_lower_[1];
  row0135789_upper[2] = local_lp.row_lower_[3];
  row0135789_upper[3] = local_lp.row_lower_[5];
  row0135789_upper[4] = local_lp.row_lower_[7];
  row0135789_upper[5] = local_lp.row_lower_[8];
  row0135789_upper[6] = local_lp.row_lower_[9];

  REQUIRE(beers.changeRowsBounds(row0135789_num_ix, row0135789_row_set,
                                 row0135789_lower,
                                 row0135789_upper) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  row0135789_upper[0] = local_lp.row_upper_[0];
  row0135789_upper[1] = local_lp.row_upper_[1];
  row0135789_upper[2] = local_lp.row_upper_[3];
  row0135789_upper[3] = local_lp.row_upper_[5];
  row0135789_upper[4] = local_lp.row_upper_[7];
  row0135789_upper[5] = local_lp.row_upper_[8];
  row0135789_upper[6] = local_lp.row_upper_[9];

  REQUIRE(beers.changeRowsBounds(row0135789_num_ix, row0135789_row_set,
                                 row0135789_lower,
                                 row0135789_upper) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  REQUIRE(beers.deleteRows(0, num_row - 1) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  REQUIRE(beers.deleteCols(0, num_col - 1) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  // Adding column vectors to model with no rows returns OK
  REQUIRE(beers.addCols(num_col, colCost.data(), colLower.data(),
                        colUpper.data(), 0, NULL, NULL,
                        NULL) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  // Adding row vectors and matrix to model with columns returns OK
  REQUIRE(beers.addRows(num_row, rowLower.data(), rowUpper.data(), num_row_nz,
                        ARstart.data(), ARindex.data(),
                        ARvalue.data()) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  col1357_cost[0] = 2.01;
  col1357_cost[1] = 2.31;
  col1357_cost[2] = 2.51;
  col1357_cost[3] = 2.71;
  col1357_lower[0] = 0.01;
  col1357_lower[1] = 0.31;
  col1357_lower[2] = 0.51;
  col1357_lower[3] = 0.71;
  col1357_upper[0] = 1.01;
  col1357_upper[1] = 1.31;
  col1357_upper[2] = 1.51;
  col1357_upper[3] = 1.71;

  row0135789_lower[0] = -0.01;
  row0135789_lower[1] = -0.11;
  row0135789_lower[2] = -0.31;
  row0135789_lower[3] = -0.51;
  row0135789_lower[4] = -0.71;
  row0135789_lower[5] = -0.81;
  row0135789_lower[6] = -0.91;
  row0135789_upper[0] = 3.01;
  row0135789_upper[1] = 3.11;
  row0135789_upper[2] = 3.31;
  row0135789_upper[3] = 3.51;
  row0135789_upper[4] = 3.71;
  row0135789_upper[5] = 3.81;
  row0135789_upper[6] = 3.91;

  // Attempting to set a cost to infinity may return error
  return_status = beers.changeColCost(7, kBeersInf);
  REQUIRE(return_status == BeersStatus::kOk);

  // Attempting to set a cost to a finite value returns OK
  REQUIRE(beers.changeColCost(7, 77) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  REQUIRE(beers.changeColsCost(col1357_num_ix, col1357_col_set, col1357_cost) ==
          BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  // Attempting to set row bounds with infinite lower bound returns error
  REQUIRE(beers.changeRowBounds(2, kBeersInf, 3.21) == BeersStatus::kError);

  REQUIRE(beers.changeRowBounds(2, -kBeersInf, 3.21) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  // Attempting to set col bounds with -infinite upper bound returns error
  REQUIRE(beers.changeColBounds(2, 0.21, -kBeersInf) == BeersStatus::kError);

  REQUIRE(beers.changeColBounds(2, 0.21, kBeersInf) == BeersStatus::kOk);

  REQUIRE(beers.changeRowsBounds(row0135789_num_ix, row0135789_row_set,
                                 row0135789_lower,
                                 row0135789_upper) == BeersStatus::kOk);

  REQUIRE(beers.changeColsBounds(col1357_num_ix, col1357_col_set, col1357_lower,
                                 col1357_upper) == BeersStatus::kOk);

  // Return the LP to its original state with a mask
  REQUIRE(beers.changeColsCost(col1357_col_mask, colCost.data()) ==
          BeersStatus::kOk);

  REQUIRE(beers.changeColBounds(2, colLower[2], colUpper[2]) ==
          BeersStatus::kOk);

  REQUIRE(beers.changeColsBounds(col1357_col_mask, colLower.data(),
                                 colUpper.data()) == BeersStatus::kOk);

  REQUIRE(beers.changeRowsBounds(row0135789_row_mask, rowLower.data(),
                                 rowUpper.data()) == BeersStatus::kOk);

  REQUIRE(beers.changeRowBounds(2, rowLower[2], rowUpper[2]) ==
          BeersStatus::kOk);

  avgas_beers.setMatrixFormat(MatrixFormat::kColwise);
  REQUIRE(
      areLpEqual(avgas_beers.getLp(), beers.getLp(), options.infinite_bound));

  BeersInt before_num_col;
  BeersInt after_num_col;
  BeersInt rm_col;
  BeersInt before_num_row;
  BeersInt after_num_row;
  BeersInt rm_row;

  before_num_col = beers.getNumCol();
  rm_col = 0;
  REQUIRE(beers.deleteCols(rm_col, rm_col) == BeersStatus::kOk);
  after_num_col = beers.getNumCol();
  if (dev_run)
    printf("After removing col %" BEERSINT_FORMAT " / %" BEERSINT_FORMAT
           " have %" BEERSINT_FORMAT " cols\n",
           rm_col, before_num_col, after_num_col);
  REQUIRE(after_num_col == before_num_col - 1);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  before_num_row = beers.getNumRow();
  rm_row = 0;
  REQUIRE(beers.deleteRows(rm_row, rm_row) == BeersStatus::kOk);
  after_num_row = beers.getNumRow();
  if (dev_run)
    printf("After removing row %" BEERSINT_FORMAT " / %" BEERSINT_FORMAT
           " have %" BEERSINT_FORMAT " rows\n",
           rm_row, before_num_row, after_num_row);
  REQUIRE(after_num_row == before_num_row - 1);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  before_num_col = beers.getNumCol();
  rm_col = before_num_col - 1;
  REQUIRE(beers.deleteCols(rm_col, rm_col) == BeersStatus::kOk);
  after_num_col = beers.getNumCol();
  if (dev_run)
    printf("After removing col %" BEERSINT_FORMAT " / %" BEERSINT_FORMAT
           " have %" BEERSINT_FORMAT " cols\n",
           rm_col, before_num_col, after_num_col);
  REQUIRE(after_num_col == before_num_col - 1);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  before_num_row = beers.getNumRow();
  rm_row = before_num_row - 1;
  REQUIRE(beers.deleteRows(rm_row, rm_row) == BeersStatus::kOk);
  after_num_row = beers.getNumRow();
  if (dev_run)
    printf("After removing row %" BEERSINT_FORMAT " / %" BEERSINT_FORMAT
           " have %" BEERSINT_FORMAT " rows\n",
           rm_row, before_num_row, after_num_row);
  REQUIRE(after_num_row == before_num_row - 1);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  REQUIRE(beers.scaleCol(-1, 2.0) == BeersStatus::kError);

  REQUIRE(beers.scaleCol(beers.getNumCol(), 2.0) == BeersStatus::kError);

  REQUIRE(beers.scaleCol(0, 0) == BeersStatus::kError);

  REQUIRE(beers.scaleCol(beers.getNumCol() - 1, 2.0) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  REQUIRE(beers.scaleCol(0, -2.0) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  REQUIRE(beers.scaleRow(-1, 2.0) == BeersStatus::kError);

  REQUIRE(beers.scaleRow(beers.getNumRow(), 2.0) == BeersStatus::kError);

  REQUIRE(beers.scaleRow(0, 0) == BeersStatus::kError);

  REQUIRE(beers.scaleRow(0, 2.0) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  REQUIRE(beers.scaleRow(beers.getNumRow() - 1, -2.0) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  free(col1357_cost);
  free(col1357_lower);
  free(col1357_upper);
  free(col1357_start);
  free(col1357_index);
  free(col1357_value);

  free(row0135789_lower);
  free(row0135789_upper);
  free(row0135789_start);
  free(row0135789_index);
  free(row0135789_value);

  free(row012_lower);
  free(row012_upper);
  free(row012_start);
  free(row012_index);
  free(row012_value);

  free(col0123_cost);
  free(col0123_lower);
  free(col0123_upper);
  free(col0123_start);
  free(col0123_index);
  free(col0123_value);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("LP-getcols", "[highs_data]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  beers.addCol(-1.0, 0.0, 1.0, 0, NULL, NULL);
  beers.addCol(-1.0, 0.0, 1.0, 0, NULL, NULL);
  BeersInt aindex[2] = {0, 1};
  double avalue[2] = {1.0, -1.0};
  beers.addRow(0.0, 0.0, 2, aindex, avalue);
  BeersInt num_cols;
  BeersInt num_nz;
  BeersInt matrix_start[2] = {-1, -1};
  beers.getCols(0, 1, num_cols, NULL, NULL, NULL, num_nz, matrix_start, NULL,
                NULL);
  REQUIRE(num_cols == 2);
  REQUIRE(num_nz == 2);
  REQUIRE(matrix_start[0] == 0);
  REQUIRE(matrix_start[1] == 1);
  BeersInt matrix_indices[2] = {-1, -1};
  double matrix_values[2] = {0.0, 0.0};
  beers.getCols(0, 1, num_cols, NULL, NULL, NULL, num_nz, matrix_start,
                matrix_indices, matrix_values);
  REQUIRE(matrix_indices[0] == 0);
  REQUIRE(matrix_indices[1] == 0);
  REQUIRE(matrix_values[0] == 1.0);
  REQUIRE(matrix_values[1] == -1.0);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("LP-getrows", "[highs_data]") {
  Beers beers;
  if (!dev_run) beers.setOptionValue("output_flag", false);
  beers.addCol(-1.0, 0.0, 1.0, 0, NULL, NULL);
  beers.addCol(-1.0, 0.0, 1.0, 0, NULL, NULL);
  BeersInt aindex = 0;
  double avalue = 1.0;
  beers.addRow(0.0, 0.0, 1, &aindex, &avalue);
  aindex = 1;
  avalue = -2.0;
  beers.addRow(0.0, 0.0, 1, &aindex, &avalue);
  BeersInt num_rows;
  BeersInt num_nz;
  BeersInt matrix_start[2] = {-1, -1};
  beers.getRows(0, 1, num_rows, NULL, NULL, num_nz, matrix_start, NULL, NULL);
  REQUIRE(num_rows == 2);
  REQUIRE(num_nz == 2);
  REQUIRE(matrix_start[0] == 0);
  REQUIRE(matrix_start[1] == 1);
  BeersInt matrix_indices[2] = {-1, -1};
  double matrix_values[2] = {0.0, 0.0};
  beers.getRows(0, 1, num_rows, NULL, NULL, num_nz, matrix_start,
                matrix_indices, matrix_values);
  REQUIRE(matrix_indices[0] == 0);
  REQUIRE(matrix_indices[1] == 1);
  REQUIRE(matrix_values[0] == 1.0);
  REQUIRE(matrix_values[1] == -2.0);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("LP-interval-changes", "[highs_data]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  const BeersOptions& options = beers.getOptions();
  const BeersInfo& info = beers.getInfo();

  if (dev_run) {
    beers.setOptionValue("log_to_console", true);
    beers.setOptionValue("log_dev_level", kBeersLogDevLevelVerbose);
  }

  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/avgas.mps";
  REQUIRE(beers.readModel(model_file) == BeersStatus::kOk);

  const BeersLp& lp = beers.getLp();

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  double avgas_optimal_objective_function_value = info.objective_function_value;

  REQUIRE(info.objective_function_value ==
          avgas_optimal_objective_function_value);
  //  messageReportLp("LP-interval-changes", lp);

  // Change an interval of column costs
  BeersInt from_col = 2;
  BeersInt to_col = 5;
  BeersInt set_num_col = to_col - from_col + 1;
  BeersInt get_num_col;
  BeersInt get_num_nz;
  std::vector<double> og_col2345_cost;
  std::vector<double> set_col2345_cost;
  std::vector<double> get_col2345_cost;
  og_col2345_cost.resize(lp.num_col_);
  set_col2345_cost.resize(set_num_col);
  get_col2345_cost.resize(lp.num_col_);
  set_col2345_cost[0] = 2.0;
  set_col2345_cost[1] = 3.0;
  set_col2345_cost[2] = 4.0;
  set_col2345_cost[3] = 5.0;
  REQUIRE(beers.getCols(from_col, to_col, get_num_col, og_col2345_cost.data(),
                        NULL, NULL, get_num_nz, NULL, NULL,
                        NULL) == BeersStatus::kOk);
  REQUIRE(beers.changeColsCost(from_col, to_col, set_col2345_cost.data()) ==
          BeersStatus::kOk);
  REQUIRE(beers.getCols(from_col, to_col, get_num_col, get_col2345_cost.data(),
                        NULL, NULL, get_num_nz, NULL, NULL,
                        NULL) == BeersStatus::kOk);
  REQUIRE(get_num_col == set_num_col);
  for (BeersInt usr_col = 0; usr_col < get_num_col; usr_col++)
    REQUIRE(get_col2345_cost[usr_col] == set_col2345_cost[usr_col]);
  REQUIRE(beers.changeColsCost(from_col, to_col, og_col2345_cost.data()) ==
          BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  double optimal_objective_function_value;
  beers.getInfoValue("objective_function_value",
                     optimal_objective_function_value);
  REQUIRE(optimal_objective_function_value ==
          avgas_optimal_objective_function_value);

  from_col = 0;
  to_col = 4;
  set_num_col = to_col - from_col + 1;
  std::vector<double> og_col01234_lower;
  std::vector<double> og_col01234_upper;
  std::vector<double> set_col01234_lower;
  std::vector<double> get_col01234_lower;
  og_col01234_lower.resize(lp.num_col_);
  og_col01234_upper.resize(lp.num_col_);
  set_col01234_lower.resize(set_num_col);
  get_col01234_lower.resize(lp.num_col_);
  set_col01234_lower[0] = 0.0;
  set_col01234_lower[1] = 1.0;
  set_col01234_lower[2] = 2.0;
  set_col01234_lower[3] = 3.0;
  set_col01234_lower[4] = 4.0;
  REQUIRE(beers.getCols(from_col, to_col, get_num_col, NULL,
                        og_col01234_lower.data(), og_col01234_upper.data(),
                        get_num_nz, NULL, NULL, NULL) == BeersStatus::kOk);
  REQUIRE(beers.changeColsBounds(from_col, to_col, set_col01234_lower.data(),
                                 og_col01234_upper.data()) == BeersStatus::kOk);
  REQUIRE(beers.getCols(from_col, to_col, get_num_col, NULL,
                        get_col01234_lower.data(), og_col01234_upper.data(),
                        get_num_nz, NULL, NULL, NULL) == BeersStatus::kOk);
  REQUIRE(get_num_col == set_num_col);
  for (BeersInt usr_col = 0; usr_col < get_num_col; usr_col++)
    REQUIRE(get_col01234_lower[usr_col] == set_col01234_lower[usr_col]);
  REQUIRE(beers.changeColsBounds(from_col, to_col, og_col01234_lower.data(),
                                 og_col01234_upper.data()) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  beers.getInfoValue("objective_function_value",
                     optimal_objective_function_value);
  REQUIRE(optimal_objective_function_value ==
          avgas_optimal_objective_function_value);

  BeersInt from_row = 5;
  BeersInt to_row = 9;
  BeersInt set_num_row = to_row - from_row + 1;
  BeersInt get_num_row;
  std::vector<double> og_row56789_lower;
  std::vector<double> og_row56789_upper;
  std::vector<double> set_row56789_lower;
  std::vector<double> get_row56789_lower;
  og_row56789_lower.resize(lp.num_row_);
  og_row56789_upper.resize(lp.num_row_);
  set_row56789_lower.resize(set_num_row);
  get_row56789_lower.resize(lp.num_row_);
  set_row56789_lower[0] = 5.0;
  set_row56789_lower[1] = 6.0;
  set_row56789_lower[2] = 7.0;
  set_row56789_lower[3] = 8.0;
  set_row56789_lower[4] = 9.0;
  REQUIRE(beers.getRows(from_row, to_row, get_num_row, og_row56789_lower.data(),
                        og_row56789_upper.data(), get_num_nz, NULL, NULL,
                        NULL) == BeersStatus::kOk);
  REQUIRE(beers.changeRowsBounds(from_row, to_row, set_row56789_lower.data(),
                                 og_row56789_upper.data()) == BeersStatus::kOk);
  REQUIRE(beers.getRows(from_row, to_row, get_num_row,
                        get_row56789_lower.data(), og_row56789_upper.data(),
                        get_num_nz, NULL, NULL, NULL) == BeersStatus::kOk);
  REQUIRE(get_num_row == set_num_row);
  for (BeersInt usr_row = 0; usr_row < get_num_row; usr_row++)
    REQUIRE(get_row56789_lower[usr_row] == set_row56789_lower[usr_row]);
  REQUIRE(beers.changeRowsBounds(from_row, to_row, og_row56789_lower.data(),
                                 og_row56789_upper.data()) == BeersStatus::kOk);

  callRun(beers, options.log_options, "highs.run()", BeersStatus::kOk);

  beers.getInfoValue("objective_function_value",
                     optimal_objective_function_value);
  REQUIRE(optimal_objective_function_value ==
          avgas_optimal_objective_function_value);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("LP-delete", "[highs_data]") {
  // Rather better testing of deleteCols() and deleteRows()
  Beers beers;
  BeersOptions options;
  BeersLogOptions& log_options = options.log_options;

  if (!dev_run) {
    beers.setOptionValue("output_flag", false);
    options.output_flag = false;
  }

  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/adlittle.mps";
  REQUIRE(beers.readModel(model_file) == BeersStatus::kOk);

  REQUIRE(beers.readModel(model_file) == BeersStatus::kOk);

  const BeersLp& lp = beers.getLp();

  callRun(beers, log_options, "highs.run()", BeersStatus::kOk);

  double adlittle_objective_function_value;
  beers.getInfoValue("objective_function_value",
                     adlittle_objective_function_value);

  BeersRandom random(0);
  double objective_function_value;
  BeersInt num_nz = lp.a_matrix_.numNz();
  std::vector<BeersInt> mask;
  std::vector<BeersInt> mask_check;
  BeersInt get_num_nz;
  std::vector<BeersInt> get_start;
  std::vector<BeersInt> get_index;
  std::vector<double> get_cost;
  std::vector<double> get_lower;
  std::vector<double> get_upper;
  std::vector<double> get_value;

  // Test deleteCols
  BeersInt num_col = lp.num_col_;
  BeersInt rm_num_col = num_col / 5;
  assert(rm_num_col >= 10);
  mask.assign(num_col, 0);
  mask_check.assign(num_col, 0);
  BeersInt num_col_k = 0;
  for (;;) {
    BeersInt iCol = random.integer(num_col);
    if (mask[iCol]) continue;
    mask[iCol] = 1;
    num_col_k++;
    if (num_col_k >= rm_num_col) break;
  }
  BeersInt new_col_index = 0;
  for (BeersInt iCol = 0; iCol < num_col; iCol++) {
    if (!mask[iCol]) {
      mask_check[iCol] = new_col_index;
      new_col_index++;
    } else {
      mask_check[iCol] = -1;
    }
  }
  BeersInt get_num_col;
  get_cost.resize(rm_num_col);
  get_lower.resize(rm_num_col);
  get_upper.resize(rm_num_col);
  get_start.resize(rm_num_col);
  get_index.resize(num_nz);
  get_value.resize(num_nz);

  // Get the set of cols to be removed - so that they can be reintroduced
  REQUIRE(beers.getCols(mask.data(), get_num_col, get_cost.data(),
                        get_lower.data(), get_upper.data(), get_num_nz,
                        get_start.data(), get_index.data(),
                        get_value.data()) == BeersStatus::kOk);
  REQUIRE(get_num_col == rm_num_col);
  get_index.resize(get_num_nz);
  get_value.resize(get_num_nz);

  // Remove the set of cols
  REQUIRE(beers.deleteCols(mask.data()) == BeersStatus::kOk);
  REQUIRE(mask == mask_check);
  REQUIRE(lp.num_col_ == num_col - rm_num_col);

  // Replace the set of cols
  REQUIRE(beers.addCols(get_num_col, get_cost.data(), get_lower.data(),
                        get_upper.data(), get_num_nz, get_start.data(),
                        get_index.data(),
                        get_value.data()) == BeersStatus::kOk);
  REQUIRE(lp.num_col_ == num_col);

  callRun(beers, log_options, "highs.run()", BeersStatus::kOk);

  beers.getInfoValue("objective_function_value", objective_function_value);

  REQUIRE(
      std::fabs(objective_function_value - adlittle_objective_function_value) <
      double_equal_tolerance);

  // Test deleteRows
  BeersInt num_row = lp.num_row_;
  BeersInt rm_num_row = num_row / 5;
  assert(rm_num_row >= 10);
  mask.assign(num_row, 0);
  mask_check.assign(num_row, 0);
  BeersInt num_row_k = 0;
  for (;;) {
    BeersInt iRow = random.integer(num_row);
    if (mask[iRow]) continue;
    mask[iRow] = 1;
    num_row_k++;
    if (num_row_k >= rm_num_row) break;
  }
  BeersInt new_row_index = 0;
  for (BeersInt iRow = 0; iRow < num_row; iRow++) {
    if (!mask[iRow]) {
      mask_check[iRow] = new_row_index;
      new_row_index++;
    } else {
      mask_check[iRow] = -1;
    }
  }
  BeersInt get_num_row;
  get_lower.resize(rm_num_row);
  get_upper.resize(rm_num_row);
  get_start.resize(rm_num_row);
  get_index.resize(num_nz);
  get_value.resize(num_nz);

  // Get the set of rows to be removed - so that they can be reintroduced
  REQUIRE(beers.getRows(mask.data(), get_num_row, get_lower.data(),
                        get_upper.data(), get_num_nz, get_start.data(),
                        get_index.data(),
                        get_value.data()) == BeersStatus::kOk);
  REQUIRE(get_num_row == rm_num_row);
  get_index.resize(get_num_nz);
  get_value.resize(get_num_nz);

  // Remove the set of rows
  REQUIRE(beers.deleteRows(mask.data()) == BeersStatus::kOk);
  REQUIRE(mask == mask_check);
  REQUIRE(lp.num_row_ == num_row - rm_num_row);

  // Replace the set of rows
  REQUIRE(beers.addRows(get_num_row, get_lower.data(), get_upper.data(),
                        get_num_nz, get_start.data(), get_index.data(),
                        get_value.data()) == BeersStatus::kOk);
  REQUIRE(lp.num_row_ == num_row);

  callRun(beers, log_options, "highs.run()", BeersStatus::kOk);

  beers.getInfoValue("objective_function_value", objective_function_value);

  REQUIRE(
      std::fabs(objective_function_value - adlittle_objective_function_value) <
      double_equal_tolerance);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("LP-free-row", "[highs_data]") {
  BeersLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {-1, -2};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {1, 1};
  lp.row_lower_ = {-inf};
  lp.row_upper_ = {1};
  lp.a_matrix_.start_ = {0, 2};
  lp.a_matrix_.index_ = {0, 1};
  lp.a_matrix_.value_ = {1, 1};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  beers.setOptionValue("presolve", kBeersOffString);

  beers.passModel(lp);
  beers.run();
  REQUIRE(beers.getInfo().objective_function_value == -2);
  // Row is nonbasic at its lower bound with negative dual
  REQUIRE(beers.getBasis().row_status[0] == BeersBasisStatus::kUpper);
  REQUIRE(beers.getSolution().row_dual[0] < -.5);
  // Make row free and re-solve from current basis. Analogous
  // situation exposed error in HEkk::initialiseBound when solving
  // bell5 with SCIP
  beers.changeRowBounds(0, -inf, inf);
  beers.run();
  REQUIRE(beers.getInfo().objective_function_value == -3);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("LP-delete-ip-var", "[highs_data]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  BeersInt num_var = 5;
  std::vector<double> lower = {1, 2, 3, 4, 5};
  std::vector<double> upper = {1, 2, 3, 4, 5};
  beers.addVars(num_var, lower.data(), upper.data());
  const BeersInt og_ip_var = 3;
  const std::vector<BeersInt> og_ip_var_set = {og_ip_var};
  const std::vector<BeersVarType> og_ip_var_integrality = {
      BeersVarType::kInteger};
  const BeersInt delete_var = 2;
  const std::vector<BeersInt> delete_var_set = {delete_var};
  const BeersInt later_ip_var = 2;
  beers.changeColsIntegrality(1, og_ip_var_set.data(),
                              og_ip_var_integrality.data());

  for (BeersInt iCol = 0; iCol < num_var; iCol++) {
    if (iCol == og_ip_var) {
      REQUIRE(beers.getLp().integrality_[iCol] == BeersVarType::kInteger);
    } else {
      REQUIRE(beers.getLp().integrality_[iCol] == BeersVarType::kContinuous);
    }
  }
  beers.deleteVars(1, delete_var_set.data());
  // Now that #1386 is fixed, the integrality should be correct
  num_var--;
  for (BeersInt iCol = 0; iCol < num_var; iCol++) {
    if (iCol == later_ip_var) {
      REQUIRE(beers.getLp().integrality_[iCol] == BeersVarType::kInteger);
    } else {
      REQUIRE(beers.getLp().integrality_[iCol] == BeersVarType::kContinuous);
    }
  }

  beers.resetGlobalScheduler(true);
}

void BeersStatusReport(const BeersLogOptions& log_options, std::string message,
                       BeersStatus status) {
  if (!dev_run) return;
  beersLogUser(log_options, BeersLogType::kInfo,
               "%s: HighsStatus = %" BEERSINT_FORMAT " - %s\n", message.c_str(),
               (int)status, beersStatusToString(status).c_str());
}

void callRun(Beers& beers, const BeersLogOptions& log_options,
             std::string message, const BeersStatus require_return_status) {
  BeersStatus return_status = beers.run();
  BeersStatusReport(log_options, message, return_status);
  REQUIRE(return_status == require_return_status);
}

bool areLpColEqual(const BeersInt num_col0, const double* colCost0,
                   const double* colLower0, const double* colUpper0,
                   const BeersInt num_nz0, const BeersInt* Astart0,
                   const BeersInt* Aindex0, const double* Avalue0,
                   const BeersInt num_col1, const double* colCost1,
                   const double* colLower1, const double* colUpper1,
                   const BeersInt num_nz1, const BeersInt* Astart1,
                   const BeersInt* Aindex1, const double* Avalue1,
                   const double infinite_bound) {
  if (num_col0 != num_col1) {
    if (dev_run)
      printf("areLpColEqual: %" BEERSINT_FORMAT
             " = num_col0 != num_col1 = %" BEERSINT_FORMAT "\n",
             num_col0, num_col1);
    return false;
  }
  if (!num_col0) return true;
  BeersInt num_col = num_col0;
  for (BeersInt col = 0; col < num_col; col++) {
    if (colCost0[col] != colCost1[col]) {
      if (dev_run)
        printf("areLpColEqual: %g = colCost0[%" BEERSINT_FORMAT
               "] != colCost1[%" BEERSINT_FORMAT "] = %g\n",
               colCost0[col], col, col, colCost1[col]);
      return false;
    }
  }
  for (BeersInt col = 0; col < num_col; col++) {
    if (colLower0[col] <= -infinite_bound && colLower1[col] <= -infinite_bound)
      continue;
    if (colLower0[col] != colLower1[col]) {
      if (dev_run)
        printf("areLpColEqual: %g = colLower0[%" BEERSINT_FORMAT
               "] != colLower1[%" BEERSINT_FORMAT "] = %g\n",
               colLower0[col], col, col, colLower1[col]);
      return false;
    }
    if (colUpper0[col] >= infinite_bound && colUpper1[col] >= infinite_bound)
      continue;
    if (colUpper0[col] != colUpper1[col]) {
      if (dev_run)
        printf("areLpColEqual: %g = colUpper0[%" BEERSINT_FORMAT
               "] != colUpper1[%" BEERSINT_FORMAT "] = %g\n",
               colUpper0[col], col, col, colUpper1[col]);
      return false;
    }
  }
  if (num_nz0 != num_nz1) {
    if (dev_run)
      printf("areLpColEqual: %" BEERSINT_FORMAT
             " = num_nz0 != num_nz1 = %" BEERSINT_FORMAT "\n",
             num_nz0, num_nz1);
    return false;
  }
  if (!num_nz0) return true;
  for (BeersInt col = 0; col < num_col; col++) {
    if (Astart0[col] != Astart1[col]) {
      if (dev_run)
        printf("areLpColEqual: %" BEERSINT_FORMAT " = Astart0[%" BEERSINT_FORMAT
               "] != Astart1[%" BEERSINT_FORMAT "] = %" BEERSINT_FORMAT "\n",
               Astart0[col], col, col, Astart1[col]);
      return false;
    }
  }
  BeersInt num_nz = num_nz0;
  for (BeersInt nz = 0; nz < num_nz; nz++) {
    if (Aindex0[nz] != Aindex1[nz]) {
      if (dev_run)
        printf("areLpColEqual: %" BEERSINT_FORMAT " = Aindex0[%" BEERSINT_FORMAT
               "] != Aindex1[%" BEERSINT_FORMAT "] = %" BEERSINT_FORMAT "\n",
               Aindex0[nz], nz, nz, Aindex1[nz]);
      return false;
    }
    if (Avalue0[nz] != Avalue1[nz]) {
      if (dev_run)
        printf("areLpColEqual: %g = Avalue0[%" BEERSINT_FORMAT
               "] != Avalue1[%" BEERSINT_FORMAT "] = %g\n",
               Avalue0[nz], nz, nz, Avalue1[nz]);
      return false;
    }
  }
  return true;
}

bool areLpRowEqual(const BeersInt num_row0, const double* rowLower0,
                   const double* rowUpper0, const BeersInt num_nz0,
                   const BeersInt* ARstart0, const BeersInt* ARindex0,
                   const double* ARvalue0, const BeersInt num_row1,
                   const double* rowLower1, const double* rowUpper1,
                   const BeersInt num_nz1, const BeersInt* ARstart1,
                   const BeersInt* ARindex1, const double* ARvalue1,
                   const double infinite_bound) {
  if (num_row0 != num_row1) {
    if (dev_run)
      printf("areLpRowEqual: %" BEERSINT_FORMAT
             " = num_row0 != num_row1 = %" BEERSINT_FORMAT "\n",
             num_row0, num_row1);
    return false;
  }
  if (!num_row0) return true;
  BeersInt num_row = num_row0;
  for (BeersInt row = 0; row < num_row; row++) {
    if (rowLower0[row] <= -infinite_bound && rowLower1[row] <= -infinite_bound)
      continue;
    if (rowLower0[row] != rowLower1[row]) {
      if (dev_run)
        printf("areLpRowEqual: %g = rowLower0[%" BEERSINT_FORMAT
               "] != rowLower1[%" BEERSINT_FORMAT "] = %g\n",
               rowLower0[row], row, row, rowLower1[row]);
      return false;
    }
    if (rowUpper0[row] >= infinite_bound && rowUpper1[row] >= infinite_bound)
      continue;
    if (rowUpper0[row] != rowUpper1[row]) {
      if (dev_run)
        printf("areLpRowEqual: %g = rowUpper0[%" BEERSINT_FORMAT
               "] != rowUpper1[%" BEERSINT_FORMAT "] = %g\n",
               rowUpper0[row], row, row, rowUpper1[row]);
      return false;
    }
  }
  if (num_nz0 != num_nz1) {
    if (dev_run)
      printf("areLpRowEqual: %" BEERSINT_FORMAT
             " = num_nz0 != num_nz1 = %" BEERSINT_FORMAT "\n",
             num_nz0, num_nz1);
    return false;
  }
  if (!num_nz0) return true;
  for (BeersInt row = 0; row < num_row; row++) {
    if (ARstart0[row] != ARstart1[row]) {
      if (dev_run)
        printf("areLpRowEqual: %" BEERSINT_FORMAT
               " = ARstart0[%" BEERSINT_FORMAT "] != ARstart1[%" BEERSINT_FORMAT
               "] = %" BEERSINT_FORMAT "\n",
               ARstart0[row], row, row, ARstart1[row]);
      return false;
    }
  }
  BeersInt num_nz = num_nz0;
  for (BeersInt nz = 0; nz < num_nz; nz++) {
    if (ARindex0[nz] != ARindex1[nz]) {
      if (dev_run)
        printf("areLpRowEqual: %" BEERSINT_FORMAT
               " = ARindex0[%" BEERSINT_FORMAT "] != ARindex1[%" BEERSINT_FORMAT
               "] = %" BEERSINT_FORMAT "\n",
               ARindex0[nz], nz, nz, ARindex1[nz]);
      return false;
    }
    if (ARvalue0[nz] != ARvalue1[nz]) {
      if (dev_run)
        printf("areLpRowEqual: %g = ARvalue0[%" BEERSINT_FORMAT
               "] != ARvalue1[%" BEERSINT_FORMAT "] = %g\n",
               ARvalue0[nz], nz, nz, ARvalue1[nz]);
      return false;
    }
  }
  return true;
}

bool areLpEqual(const BeersLp lp0, const BeersLp lp1,
                const double infinite_bound) {
  bool return_bool;
  if (lp0.a_matrix_.format_ != lp1.a_matrix_.format_) return false;
  if (lp0.num_col_ > 0 && lp1.num_col_ > 0) {
    BeersInt lp0_num_nz = lp0.a_matrix_.start_[lp0.num_col_];
    BeersInt lp1_num_nz = lp1.a_matrix_.start_[lp1.num_col_];
    return_bool = areLpColEqual(
        lp0.num_col_, lp0.col_cost_.data(), lp0.col_lower_.data(),
        lp0.col_upper_.data(), lp0_num_nz, lp0.a_matrix_.start_.data(),
        lp0.a_matrix_.index_.data(), lp0.a_matrix_.value_.data(), lp1.num_col_,
        lp1.col_cost_.data(), lp1.col_lower_.data(), lp1.col_upper_.data(),
        lp1_num_nz, lp1.a_matrix_.start_.data(), lp1.a_matrix_.index_.data(),
        lp1.a_matrix_.value_.data(), infinite_bound);
    if (!return_bool) return return_bool;
  }
  if (lp0.num_row_ > 0 && lp1.num_row_ > 0) {
    BeersInt lp0_num_nz = 0;
    BeersInt lp1_num_nz = 0;
    return_bool = areLpRowEqual(
        lp0.num_row_, lp0.row_lower_.data(), lp0.row_upper_.data(), lp0_num_nz,
        NULL, NULL, NULL, lp1.num_row_, lp1.row_lower_.data(),
        lp1.row_upper_.data(), lp1_num_nz, NULL, NULL, NULL, infinite_bound);
  }
  return return_bool;
}

void testDeleteKeep(const BeersIndexCollection& index_collection) {
  BeersInt delete_from_index;
  BeersInt delete_to_index;
  BeersInt keep_from_index;
  BeersInt keep_to_index;
  BeersInt current_set_entry;
  const std::vector<BeersInt>& set = index_collection.set_;
  const std::vector<BeersInt>& mask = index_collection.mask_;
  const BeersInt dimension = index_collection.dimension_;
  if (dev_run) {
    if (index_collection.is_interval_) {
      printf("With index interval [%" BEERSINT_FORMAT ", %" BEERSINT_FORMAT
             "] in [%d, %" BEERSINT_FORMAT "]\n",
             index_collection.from_, index_collection.to_, 0, dimension - 1);
    } else if (index_collection.is_set_) {
      printf("With index set\n");
      for (BeersInt entry = 0; entry < index_collection.set_num_entries_;
           entry++)
        printf(" %2" BEERSINT_FORMAT "", entry);
      printf("\n");
      for (BeersInt entry = 0; entry < index_collection.set_num_entries_;
           entry++)
        printf(" %2" BEERSINT_FORMAT "", set[entry]);
      printf("\n");
    } else {
      printf("With index mask\n");
      for (BeersInt index = 0; index < dimension; index++)
        printf(" %2" BEERSINT_FORMAT "", index);
      printf("\n");
      for (BeersInt index = 0; index < dimension; index++)
        printf(" %2" BEERSINT_FORMAT "", mask[index]);
      printf("\n");
    }
  }

  keep_from_index = 0;
  if (index_collection.is_interval_) {
    keep_to_index = index_collection.from_ - 1;
  } else if (index_collection.is_set_) {
    current_set_entry = 0;
    keep_to_index = set[0] - 1;
  } else {
    keep_to_index = dimension;
    for (BeersInt index = 0; index < dimension; index++) {
      if (mask[index]) {
        keep_to_index = index - 1;
        break;
      }
    }
  }
  if (dev_run)
    printf("Keep   [%2d, %2" BEERSINT_FORMAT "]\n", 0, keep_to_index);
  if (keep_to_index >= dimension - 1) return;
  for (BeersInt k = 0; k < dimension; k++) {
    updateOutInIndex(index_collection, delete_from_index, delete_to_index,
                     keep_from_index, keep_to_index, current_set_entry);
    if (dev_run)
      printf("Delete [%2" BEERSINT_FORMAT ", %2" BEERSINT_FORMAT
             "]; keep [%2" BEERSINT_FORMAT ", %2" BEERSINT_FORMAT "]\n",
             delete_from_index, delete_to_index, keep_from_index,
             keep_to_index);
    if (delete_to_index >= dimension - 1 || keep_to_index >= dimension - 1)
      break;
  }
}

bool testAllDeleteKeep(BeersInt num_row) {
  // Test the extraction of intervals from index collections
  std::vector<BeersInt> set = {1, 4, 5, 8};
  std::vector<BeersInt> mask = {0, 1, 0, 0, 1, 1, 0, 0, 1, 0};

  BeersIndexCollection index_collection;
  index_collection.dimension_ = num_row;
  index_collection.is_interval_ = false;
  index_collection.from_ = 3;
  index_collection.to_ = 6;
  index_collection.is_set_ = false;
  index_collection.set_num_entries_ = 4;
  index_collection.set_ = set;
  index_collection.is_mask_ = false;
  index_collection.mask_ = mask;

  BeersInt save_from = index_collection.from_;
  BeersInt save_set_0 = set[0];
  BeersInt save_mask_0 = mask[0];

  BeersInt to_pass = 2;  // 2
  for (BeersInt pass = 0; pass <= to_pass; pass++) {
    if (dev_run)
      printf("\nTesting delete-keep: pass %" BEERSINT_FORMAT "\n", pass);
    if (pass == 1) {
      // Mods to test LH limit behaviour
      index_collection.from_ = 0;
      set[0] = 0;
      mask[0] = 1;
    } else if (pass == 2) {
      // Mods to test RH limit behaviour
      index_collection.from_ = save_from;
      index_collection.to_ = 9;
      set[0] = save_set_0;
      set[3] = 9;
      mask[0] = save_mask_0;
      mask[9] = 1;
    }

    index_collection.is_interval_ = true;
    testDeleteKeep(index_collection);
    index_collection.is_interval_ = false;

    index_collection.is_set_ = true;
    testDeleteKeep(index_collection);
    index_collection.is_set_ = false;

    index_collection.is_mask_ = true;
    testDeleteKeep(index_collection);
  }
  return true;
}

void messageReportLp(const char* message, const BeersLp& lp) {
  BeersLogOptions log_options;
  bool output_flag;
  bool log_to_console;
  BeersInt log_dev_level;
  output_flag = dev_run;
  log_to_console = true;
  log_dev_level = kBeersLogDevLevelVerbose;
  log_options.output_flag = &output_flag;
  log_options.log_stream = NULL;
  log_options.log_to_console = &log_to_console;
  log_options.log_dev_level = &log_dev_level;
  beersLogDev(log_options, BeersLogType::kVerbose, "\nReporting LP: %s\n",
              message);
  reportLp(log_options, lp, BeersLogType::kVerbose);
}

void messageReportMatrix(const char* message, const BeersInt num_col,
                         const BeersInt num_nz, const BeersInt* start,
                         const BeersInt* index, const double* value) {
  BeersLogOptions log_options;
  bool output_flag = true;
  bool log_to_console = false;
  BeersInt log_dev_level = kBeersLogDevLevelInfo;
  log_options.log_stream = stdout;
  log_options.output_flag = &output_flag;
  log_options.log_to_console = &log_to_console;
  log_options.log_dev_level = &log_dev_level;
  beersLogDev(log_options, BeersLogType::kVerbose, "\nReporting Matrix: %s\n",
              message);
  reportMatrix(log_options, message, num_col, num_nz, start, index, value);
}

TEST_CASE("mod-duplicate-indices", "[highs_data]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  const std::string filename =
      std::string(BEERS_DIR) + "/check/instances/avgas.mps";
  beers.readModel(filename);
  std::vector<double> lower = {0, 0, 0, 0};
  std::vector<BeersInt> set0 = {5, 2, 7, 3};
  std::vector<double> lower0 = {1, 1, 1, 1};
  std::vector<double> upper0 = {1, 1, 1, 1};
  std::vector<BeersInt> set1 = {5, 2, 7, 3, 2};
  std::vector<double> lower1 = {0, 0, 0, 0, 0};
  std::vector<double> upper1 = {1, 1, 1, 1, 1};
  REQUIRE(beers.changeColsBounds(BeersInt(set0.size()), set0.data(),
                                 lower0.data(),
                                 upper0.data()) == BeersStatus::kOk);
  beers.run();
  double objective1 = beers.getInfo().objective_function_value;
  // Reverting the change with duplicate index should fail
  REQUIRE(beers.changeColsBounds(BeersInt(set1.size()), set1.data(),
                                 lower1.data(),
                                 upper1.data()) == BeersStatus::kError);
  // Reverting the change without duplicate index should be OK
  REQUIRE(beers.changeColsBounds(BeersInt(set0.size()), set0.data(),
                                 lower.data(),
                                 upper0.data()) == BeersStatus::kOk);
  beers.run();
  double objective0 = beers.getInfo().objective_function_value;
  REQUIRE(objective0 < objective1);
  REQUIRE(objective0 == -7.75);

  beers.resetGlobalScheduler(true);
}

bool equalSparseVectors(const BeersInt dim, const BeersInt num_nz0,
                        const BeersInt* index0, const double* value0,
                        const BeersInt num_nz1, const BeersInt* index1,
                        const double* value1) {
  if (num_nz0 != num_nz1) {
    if (dev_run) printf("num_nz0 != num_nz1\n");
    return false;
  }
  std::vector<double> full_vector;
  full_vector.assign(dim, 0);
  for (BeersInt iEl = 0; iEl < num_nz0; iEl++)
    full_vector[index0[iEl]] = value0[iEl];
  for (BeersInt iEl = 0; iEl < num_nz1; iEl++) {
    BeersInt iRow = index1[iEl];
    if (full_vector[iRow] != value1[iEl]) {
      if (dev_run)
        printf("vector0[%d] = %g <> %g = vector1[%d]\n", int(iRow),
               full_vector[iRow], value1[iEl], int(iRow));
      return false;
    }

    full_vector[iRow] = 0;
  }
  for (BeersInt iRow = 0; iRow < dim; iRow++)
    if (full_vector[iRow]) {
      if (dev_run)
        printf("Full vector[%d] = %g, not zero\n", int(iRow),
               full_vector[iRow]);
      return false;
    }
  return true;
}

TEST_CASE("resize-integrality", "[highs_data]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  SpecialLps special_lps;
  BeersLp lp;
  BeersModelStatus require_model_status;
  double optimal_objective;
  special_lps.distillationLp(lp, require_model_status, optimal_objective);
  BeersInt original_num_col = lp.num_col_;
  for (BeersInt k = 0; k < 4; k++) {
    // k = 0: Add continuous column to LP, so final integrality.size() should be
    // 0
    //
    // k = 1: Add continuous column to IP, so final integrality.size() should be
    // full
    //
    // k = 2: Add integer column to LP, so final integrality.size() should be
    // full
    //
    // k = 3: Add integer column to IP, so final integrality.size() should be
    // full
    if (k == 1 || k == 3) {
      lp.integrality_.assign(original_num_col, BeersVarType::kInteger);
    } else {
      lp.integrality_.clear();
    }
    REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
    REQUIRE(beers.getNumCol() == original_num_col);
    double cost = 0.0;
    double lower = 0.0;
    double upper = 1.0;
    beers.addCols(1, &cost, &lower, &upper, 0, nullptr, nullptr, nullptr);
    const std::vector<BeersVarType>& integrality = beers.getLp().integrality_;
    if (k == 0 || k == 2) {
      // Model is LP
      REQUIRE(int(integrality.size()) == 0);
    } else {
      // Model is MIP
      REQUIRE(int(integrality.size()) == int(original_num_col + 1));
    }
    if (k >= 2)
      REQUIRE(beers.changeColIntegrality(2, BeersVarType::kInteger) ==
              BeersStatus::kOk);
    if (k == 0) {
      // Model is LP
      REQUIRE(int(integrality.size()) == 0);
    } else {
      // Model is MIP
      REQUIRE(int(integrality.size()) == int(original_num_col + 1));
    }
  }
}

TEST_CASE("modify-empty-model", "[highs_data]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  REQUIRE(beers.changeColIntegrality(0, BeersVarType::kInteger) ==
          BeersStatus::kError);
  REQUIRE(beers.changeColCost(0, 1) == BeersStatus::kError);
  REQUIRE(beers.changeColBounds(0, 1, 1) == BeersStatus::kError);
  REQUIRE(beers.changeRowBounds(0, 1, 1) == BeersStatus::kError);
}

TEST_CASE("zero-matrix-entries", "[highs_data]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  BeersLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_cost_ = {0, 0};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {1, 1};
  lp.row_lower_ = {-kBeersInf, -kBeersInf};
  lp.row_upper_ = {5, 8};
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 0, 0, 1};
  REQUIRE(beers.passModel(lp) == BeersStatus::kOk);
}

void testAvgasGetRow(Beers& h) {
  Avgas avgas;
  double lower;
  double upper;
  std::vector<BeersInt> index;
  std::vector<double> value;
  BeersInt get_num;
  BeersInt lp_nnz;
  std::vector<double> lp_cost(1);
  std::vector<double> lp_lower(1);
  std::vector<double> lp_upper(1);
  std::vector<BeersInt> lp_start(1);
  std::vector<BeersInt> lp_index(avgas_num_col);
  std::vector<double> lp_value(avgas_num_col);
  std::vector<BeersInt> set(1);
  std::vector<BeersInt> mask(avgas_num_row);
  for (BeersInt row = 0; row < avgas_num_row; row++) {
    avgas.getRow(row, lower, upper, index, value);
    BeersInt avgas_nnz = index.size();
    h.getRows(row, row, get_num, lp_lower.data(), lp_upper.data(), lp_nnz,
              lp_start.data(), lp_index.data(), lp_value.data());
    REQUIRE(lp_lower[0] == lower);
    REQUIRE(lp_upper[0] == upper);
    REQUIRE(equalSparseVectors(avgas_num_col, avgas_nnz, index.data(),
                               value.data(), lp_nnz, lp_index.data(),
                               lp_value.data()));
  }
  BeersInt from_row = 2;
  BeersInt to_row = 5;
  BeersInt num_row = to_row - from_row + 1;
  lp_lower.resize(num_row);
  lp_upper.resize(num_row);
  lp_start.resize(num_row);
  lp_index.resize(num_row * avgas_num_col);
  lp_value.resize(num_row * avgas_num_col);
  h.getRows(from_row, to_row, get_num, lp_lower.data(), lp_upper.data(), lp_nnz,
            lp_start.data(), lp_index.data(), lp_value.data());
  REQUIRE(get_num == num_row);
  for (BeersInt row = 0; row < num_row; row++) {
    BeersInt avgas_row = from_row + row;
    avgas.getRow(avgas_row, lower, upper, index, value);
    BeersInt avgas_nnz = index.size();
    REQUIRE(lp_lower[row] == lower);
    REQUIRE(lp_upper[row] == upper);
    BeersInt from_el = lp_start[row];
    BeersInt lp_col_nnz =
        row < num_row - 1 ? lp_start[row + 1] - from_el : lp_nnz - from_el;
    REQUIRE(equalSparseVectors(avgas_num_col, avgas_nnz, index.data(),
                               value.data(), lp_col_nnz, &lp_index[from_el],
                               &lp_value[from_el]));
  }
  set = {1, 2, 3, 6, 7};
  num_row = set.size();
  lp_lower.resize(num_row);
  lp_upper.resize(num_row);
  lp_start.resize(num_row);
  lp_index.resize(num_row * avgas_num_col);
  lp_value.resize(num_row * avgas_num_col);
  h.getRows(num_row, set.data(), get_num, lp_lower.data(), lp_upper.data(),
            lp_nnz, lp_start.data(), lp_index.data(), lp_value.data());
  REQUIRE(get_num == num_row);
  for (BeersInt row = 0; row < num_row; row++) {
    BeersInt avgas_row = set[row];
    avgas.getRow(avgas_row, lower, upper, index, value);
    BeersInt avgas_nnz = index.size();
    REQUIRE(lp_lower[row] == lower);
    REQUIRE(lp_upper[row] == upper);
    BeersInt from_el = lp_start[row];
    BeersInt lp_col_nnz =
        row < num_row - 1 ? lp_start[row + 1] - from_el : lp_nnz - from_el;
    REQUIRE(equalSparseVectors(avgas_num_col, avgas_nnz, index.data(),
                               value.data(), lp_col_nnz, &lp_index[from_el],
                               &lp_value[from_el]));
  }
  mask[0] = 1;
  mask[1] = 1;
  mask[4] = 1;
  mask[6] = 1;
  mask[7] = 1;
  num_row = 5;
  lp_lower.resize(num_row);
  lp_upper.resize(num_row);
  lp_start.resize(num_row);
  lp_index.resize(num_row * avgas_num_col);
  lp_value.resize(num_row * avgas_num_col);
  h.getRows(mask.data(), get_num, lp_lower.data(), lp_upper.data(), lp_nnz,
            lp_start.data(), lp_index.data(), lp_value.data());
  REQUIRE(get_num == num_row);
  BeersInt row = 0;
  for (BeersInt iRow = 0; iRow < avgas_num_row; iRow++) {
    if (!mask[iRow]) continue;
    BeersInt avgas_row = iRow;
    avgas.getRow(avgas_row, lower, upper, index, value);
    BeersInt avgas_nnz = index.size();
    REQUIRE(lp_lower[row] == lower);
    REQUIRE(lp_upper[row] == upper);
    BeersInt from_el = lp_start[row];
    BeersInt lp_col_nnz =
        row < num_row - 1 ? lp_start[row + 1] - from_el : lp_nnz - from_el;
    REQUIRE(equalSparseVectors(avgas_num_col, avgas_nnz, index.data(),
                               value.data(), lp_col_nnz, &lp_index[from_el],
                               &lp_value[from_el]));
    row++;
  }
}

void testAvgasGetCol(Beers& h) {
  Avgas avgas;
  double cost;
  double lower;
  double upper;
  std::vector<BeersInt> index;
  std::vector<double> value;
  BeersInt get_num;
  BeersInt lp_nnz;
  std::vector<double> lp_cost(1);
  std::vector<double> lp_lower(1);
  std::vector<double> lp_upper(1);
  std::vector<BeersInt> lp_start(1);
  std::vector<BeersInt> lp_index(avgas_num_row);
  std::vector<double> lp_value(avgas_num_row);
  std::vector<BeersInt> set(1);
  std::vector<BeersInt> mask(avgas_num_col);
  mask.assign(avgas_num_col, 0);
  for (BeersInt col = 0; col < avgas_num_col; col++) {
    avgas.getCol(col, cost, lower, upper, index, value);
    BeersInt avgas_nnz = index.size();
    h.getCols(col, col, get_num, lp_cost.data(), lp_lower.data(),
              lp_upper.data(), lp_nnz, lp_start.data(), lp_index.data(),
              lp_value.data());
    REQUIRE(lp_cost[0] == cost);
    REQUIRE(lp_lower[0] == lower);
    REQUIRE(lp_upper[0] == upper);
    REQUIRE(equalSparseVectors(avgas_num_row, avgas_nnz, index.data(),
                               value.data(), lp_nnz, lp_index.data(),
                               lp_value.data()));
    set[0] = col;
    h.getCols(1, set.data(), get_num, lp_cost.data(), lp_lower.data(),
              lp_upper.data(), lp_nnz, lp_start.data(), lp_index.data(),
              lp_value.data());
    REQUIRE(lp_cost[0] == cost);
    REQUIRE(lp_lower[0] == lower);
    REQUIRE(lp_upper[0] == upper);
    REQUIRE(equalSparseVectors(avgas_num_row, avgas_nnz, index.data(),
                               value.data(), lp_nnz, lp_index.data(),
                               lp_value.data()));
    mask[col] = 1;
    h.getCols(mask.data(), get_num, lp_cost.data(), lp_lower.data(),
              lp_upper.data(), lp_nnz, lp_start.data(), lp_index.data(),
              lp_value.data());
    REQUIRE(lp_cost[0] == cost);
    REQUIRE(lp_lower[0] == lower);
    REQUIRE(lp_upper[0] == upper);
    REQUIRE(equalSparseVectors(avgas_num_row, avgas_nnz, index.data(),
                               value.data(), lp_nnz, lp_index.data(),
                               lp_value.data()));
    mask[col] = 0;
  }
  BeersInt from_col = 2;
  BeersInt to_col = 5;
  BeersInt num_col = to_col - from_col + 1;
  lp_cost.resize(num_col);
  lp_lower.resize(num_col);
  lp_upper.resize(num_col);
  lp_start.resize(num_col);
  lp_index.resize(num_col * avgas_num_row);
  lp_value.resize(num_col * avgas_num_row);
  h.getCols(from_col, to_col, get_num, lp_cost.data(), lp_lower.data(),
            lp_upper.data(), lp_nnz, lp_start.data(), lp_index.data(),
            lp_value.data());
  REQUIRE(get_num == num_col);
  for (BeersInt col = 0; col < num_col; col++) {
    BeersInt avgas_col = from_col + col;
    avgas.getCol(avgas_col, cost, lower, upper, index, value);
    BeersInt avgas_nnz = index.size();
    REQUIRE(lp_cost[col] == cost);
    REQUIRE(lp_lower[col] == lower);
    REQUIRE(lp_upper[col] == upper);
    BeersInt from_el = lp_start[col];
    BeersInt lp_row_nnz =
        col < num_col - 1 ? lp_start[col + 1] - from_el : lp_nnz - from_el;
    REQUIRE(equalSparseVectors(avgas_num_row, avgas_nnz, index.data(),
                               value.data(), lp_row_nnz, &lp_index[from_el],
                               &lp_value[from_el]));
  }
  set = {1, 2, 3, 6, 7};
  num_col = set.size();
  lp_cost.resize(num_col);
  lp_lower.resize(num_col);
  lp_upper.resize(num_col);
  lp_start.resize(num_col);
  lp_index.resize(num_col * avgas_num_row);
  lp_value.resize(num_col * avgas_num_row);
  h.getCols(num_col, set.data(), get_num, lp_cost.data(), lp_lower.data(),
            lp_upper.data(), lp_nnz, lp_start.data(), lp_index.data(),
            lp_value.data());
  REQUIRE(get_num == num_col);
  for (BeersInt col = 0; col < num_col; col++) {
    BeersInt avgas_col = set[col];
    avgas.getCol(avgas_col, cost, lower, upper, index, value);
    BeersInt avgas_nnz = index.size();
    REQUIRE(lp_cost[col] == cost);
    REQUIRE(lp_lower[col] == lower);
    REQUIRE(lp_upper[col] == upper);
    BeersInt from_el = lp_start[col];
    BeersInt lp_row_nnz =
        col < num_col - 1 ? lp_start[col + 1] - from_el : lp_nnz - from_el;
    REQUIRE(equalSparseVectors(avgas_num_row, avgas_nnz, index.data(),
                               value.data(), lp_row_nnz, &lp_index[from_el],
                               &lp_value[from_el]));
  }
  mask[0] = 1;
  mask[1] = 1;
  mask[4] = 1;
  mask[6] = 1;
  mask[7] = 1;
  num_col = 5;
  lp_cost.resize(num_col);
  lp_lower.resize(num_col);
  lp_upper.resize(num_col);
  lp_start.resize(num_col);
  lp_index.resize(num_col * avgas_num_row);
  lp_value.resize(num_col * avgas_num_row);
  h.getCols(mask.data(), get_num, lp_cost.data(), lp_lower.data(),
            lp_upper.data(), lp_nnz, lp_start.data(), lp_index.data(),
            lp_value.data());
  REQUIRE(get_num == num_col);
  BeersInt col = 0;
  for (BeersInt iCol = 0; iCol < avgas_num_col; iCol++) {
    if (!mask[iCol]) continue;
    BeersInt avgas_col = iCol;
    avgas.getCol(avgas_col, cost, lower, upper, index, value);
    BeersInt avgas_nnz = index.size();
    REQUIRE(lp_cost[col] == cost);
    REQUIRE(lp_lower[col] == lower);
    REQUIRE(lp_upper[col] == upper);
    BeersInt from_el = lp_start[col];
    BeersInt lp_row_nnz =
        col < num_col - 1 ? lp_start[col + 1] - from_el : lp_nnz - from_el;
    REQUIRE(equalSparseVectors(avgas_num_row, avgas_nnz, index.data(),
                               value.data(), lp_row_nnz, &lp_index[from_el],
                               &lp_value[from_el]));
    col++;
  }
}

TEST_CASE("row-wise-get-row-avgas", "[highs_data]") {
  Avgas avgas;
  const BeersInt avgas_num_col = 8;
  const BeersInt avgas_num_row = 10;

  Beers h;
  h.setOptionValue("output_flag", dev_run);
  double cost;
  double lower;
  double upper;
  std::vector<BeersInt> index;
  std::vector<double> value;

  for (BeersInt col = 0; col < avgas_num_col; col++) {
    avgas.getCol(col, cost, lower, upper, index, value);
    REQUIRE(h.addCol(cost, lower, upper, 0, nullptr, nullptr) ==
            BeersStatus::kOk);
  }
  for (BeersInt row = 0; row < avgas_num_row; row++) {
    avgas.getRow(row, lower, upper, index, value);
    BeersInt avgas_nnz = index.size();
    REQUIRE(h.addRow(lower, upper, avgas_nnz, index.data(), value.data()) ==
            BeersStatus::kOk);
  }

  // Test extraction of rows and columns, with rowwise and colwise
  // internal storage
  h.ensureRowwise();
  testAvgasGetRow(h);
  testAvgasGetCol(h);

  h.ensureColwise();
  testAvgasGetRow(h);
  testAvgasGetCol(h);
}

TEST_CASE("hot-start-after-delete", "[highs_data]") {
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  const BeersLp& lp = h.getLp();
  const BeersInfo& info = h.getInfo();
  const BeersBasis& basis = h.getBasis();
  const BeersSolution& solution = h.getSolution();
  std::string model = "avgas";
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/" + model + ".mps";
  h.readModel(model_file);
  h.run();
  BeersInt ieration_count0 = info.simplex_iteration_count;
  if (dev_run)
    printf("Initial solve takes %d iterations and yields objective = %g\n",
           int(info.simplex_iteration_count), info.objective_function_value);

  BeersInt max_dim = std::max(lp.num_col_, lp.num_row_);
  std::vector<double> cost(1);
  std::vector<double> lower(1);
  std::vector<double> upper(1);
  BeersInt nnz;
  std::vector<BeersInt> start(1);
  std::vector<BeersInt> index(max_dim);
  std::vector<double> value(max_dim);
  BeersInt get_num;
  BeersInt use_col, use_row;
  for (BeersInt k = 0; k < 2; k++) {
    if (dev_run) {
      for (BeersInt iCol = 0; iCol < lp.num_col_; iCol++)
        printf("Col %2d is %s\n", int(iCol),
               basis.col_status[iCol] == BeersBasisStatus::kBasic ? "basic"
                                                                  : "nonbasic");
      printf("\n");
    }
    if (k == 0) {
      use_col = 1;  // Nonbasic
    } else {
      use_col = 4;  // Basic
    }
    if (dev_run)
      printf(
          "\nDeleting and adding column %1d with status \"%s\" and value %g\n",
          int(use_col),
          h.basisStatusToString(basis.col_status[use_col]).c_str(),
          solution.col_value[use_col]);

    h.getCols(use_col, use_col, get_num, cost.data(), lower.data(),
              upper.data(), nnz, start.data(), index.data(), value.data());

    h.deleteCols(use_col, use_col);
    if (dev_run) basis.printScalars();

    h.addCol(cost[0], lower[0], upper[0], nnz, index.data(), value.data());

    h.run();
    if (dev_run)
      printf(
          "After deleting and adding column %1d, solve takes %d iterations and "
          "yields objective = %g\n",
          int(use_col), int(info.simplex_iteration_count),
          info.objective_function_value);
    REQUIRE(info.simplex_iteration_count < ieration_count0);
  }

  for (BeersInt k = 0; k < 2; k++) {
    if (dev_run) {
      for (BeersInt iRow = 0; iRow < lp.num_row_; iRow++)
        printf("Row %2d is %s\n", int(iRow),
               basis.row_status[iRow] == BeersBasisStatus::kBasic ? "basic"
                                                                  : "nonbasic");
    }
    if (k == 0) {
      use_row = 1;  // Nonbasic
    } else {
      use_row = 8;  // Basic
    }
    if (dev_run)
      printf("\nDeleting and adding row %1d with status \"%s\" and value %g\n",
             int(use_row),
             h.basisStatusToString(basis.row_status[use_row]).c_str(),
             solution.row_value[use_row]);

    h.getRows(use_row, use_row, get_num, lower.data(), upper.data(), nnz,
              start.data(), index.data(), value.data());

    h.deleteRows(use_row, use_row);
    if (dev_run) basis.printScalars();

    h.addRow(lower[0], upper[0], nnz, index.data(), value.data());

    h.run();
    if (dev_run)
      printf(
          "After deleting and adding row %1d, solve takes %d iterations and "
          "yields objective = %g\n",
          int(use_row), int(info.simplex_iteration_count),
          info.objective_function_value);
    REQUIRE(info.simplex_iteration_count < ieration_count0);
  }
  std::vector<BeersInt> set = {1, 3, 4};
  BeersInt num_set_en = set.size();
  cost.resize(num_set_en);
  lower.resize(num_set_en);
  upper.resize(num_set_en);
  start.resize(num_set_en);
  index.resize(num_set_en * max_dim);
  value.resize(num_set_en * max_dim);

  h.getCols(num_set_en, set.data(), get_num, cost.data(), lower.data(),
            upper.data(), nnz, start.data(), index.data(), value.data());

  h.deleteCols(num_set_en, set.data());
  if (dev_run) basis.printScalars();

  h.addCols(get_num, cost.data(), lower.data(), upper.data(), nnz, start.data(),
            index.data(), value.data());

  h.run();
  if (dev_run)
    printf(
        "After deleting and adding %d columns in set, solve takes %d "
        "iterations and yields objective = %g\n",
        int(get_num), int(info.simplex_iteration_count),
        info.objective_function_value);
  //  REQUIRE(info.simplex_iteration_count < ieration_count0);

  h.getRows(num_set_en, set.data(), get_num, lower.data(), upper.data(), nnz,
            start.data(), index.data(), value.data());

  h.deleteRows(num_set_en, set.data());
  if (dev_run) basis.printScalars();

  h.addRows(get_num, lower.data(), upper.data(), nnz, start.data(),
            index.data(), value.data());

  h.run();
  if (dev_run)
    printf(
        "After deleting and adding %d rows in set, solve takes %d iterations "
        "and yields objective = %g\n",
        int(get_num), int(info.simplex_iteration_count),
        info.objective_function_value);
  //  REQUIRE(info.simplex_iteration_count < ieration_count0);
  std::vector<BeersInt> mask;
  mask.assign(max_dim, 0);
  mask[1] = 1;
  mask[4] = 1;
  mask[5] = 1;

  h.getCols(mask.data(), get_num, cost.data(), lower.data(), upper.data(), nnz,
            start.data(), index.data(), value.data());

  h.deleteCols(mask.data());
  if (dev_run) basis.printScalars();

  h.addCols(get_num, cost.data(), lower.data(), upper.data(), nnz, start.data(),
            index.data(), value.data());

  h.run();
  if (dev_run)
    printf(
        "After deleting and adding %d columns in mask, solve takes %d "
        "iterations and yields objective = %g\n",
        int(get_num), int(info.simplex_iteration_count),
        info.objective_function_value);
  //  REQUIRE(info.simplex_iteration_count < ieration_count0);

  mask.assign(max_dim, 0);
  mask[1] = 1;
  mask[4] = 1;
  mask[5] = 1;
  mask[8] = 1;
  mask[9] = 1;
  BeersInt num_mask_en = mask.size();
  cost.resize(num_mask_en);
  lower.resize(num_mask_en);
  upper.resize(num_mask_en);
  start.resize(num_mask_en);
  index.resize(num_mask_en * max_dim);
  value.resize(num_mask_en * max_dim);

  h.getRows(mask.data(), get_num, lower.data(), upper.data(), nnz, start.data(),
            index.data(), value.data());

  h.deleteRows(mask.data());
  if (dev_run) basis.printScalars();

  h.addRows(get_num, lower.data(), upper.data(), nnz, start.data(),
            index.data(), value.data());

  h.run();
  if (dev_run)
    printf(
        "After deleting and adding %d rows in mask, solve takes %d iterations "
        "and yields objective = %g\n",
        int(get_num), int(info.simplex_iteration_count),
        info.objective_function_value);
  //  REQUIRE(info.simplex_iteration_count < ieration_count0);

  h.resetGlobalScheduler(true);
}
