#include "Avgas.h"
#include "HCheckConfig.h"
#include "Beers.h"
#include "catch.hpp"
#include "lp_data/BeersLpUtils.h"
#include "util/BeersUtils.h"

const bool dev_run = false;

// No commas in test case name.
TEST_CASE("LP-orientation", "[lp_orientation]") {
  Avgas avgas;
  BeersInt num_row = 0;
  BeersInt num_row_nz = 0;
  vector<double> rowLower;
  vector<double> rowUpper;
  vector<BeersInt> ARstart;
  vector<BeersInt> ARindex;
  vector<double> ARvalue;

  for (BeersInt row = 0; row < avgas_num_row; row++)
    avgas.addRow(row, num_row, num_row_nz, rowLower, rowUpper, ARstart, ARindex,
                 ARvalue);

  ARstart.push_back(num_row_nz);

  BeersInt num_col = 0;
  BeersInt num_col_nz = 0;
  vector<double> colCost;
  vector<double> colLower;
  vector<double> colUpper;
  vector<BeersInt> Astart;
  vector<BeersInt> Aindex;
  vector<double> Avalue;
  for (BeersInt col = 0; col < avgas_num_col; col++)
    avgas.addCol(col, num_col, num_col_nz, colCost, colLower, colUpper, Astart,
                 Aindex, Avalue);
  Astart.push_back(num_col_nz);

  assert(num_col_nz == num_row_nz);

  double optimal_objective_function_value = -7.75;
  Beers beers;
  if (!dev_run) {
    beers.setOptionValue("output_flag", false);
  } else {
    beers.setOptionValue("log_dev_level", kBeersLogDevLevelVerbose);
  }
  const BeersLp& beers_lp = beers.getLp();
  const BeersInfo& info = beers.getInfo();

  REQUIRE(beers_lp.a_matrix_.format_ == MatrixFormat::kColwise);

  // Set up the LP externally
  BeersLp lp;
  lp.num_col_ = num_col;
  lp.num_row_ = num_row;
  lp.col_cost_ = colCost;
  lp.col_lower_ = colLower;
  lp.col_upper_ = colUpper;
  lp.row_lower_ = rowLower;
  lp.row_upper_ = rowUpper;
  lp.a_matrix_.start_ = Astart;
  lp.a_matrix_.index_ = Aindex;
  lp.a_matrix_.value_ = Avalue;
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  // Have to set the matrix dimension so that setFormat can be used
  lp.a_matrix_.num_col_ = num_col;
  lp.a_matrix_.num_row_ = num_row;
  // Pass the LP
  beers.passModel(lp);
  beers.run();
  REQUIRE(info.objective_function_value == optimal_objective_function_value);

  // Make the external LP row-wise then pass and solve it
  lp.ensureRowwise();
  beers.passModel(lp);
  beers.run();
  REQUIRE(info.objective_function_value == optimal_objective_function_value);

  // Make the external LP col-wise then pass and solve it
  lp.ensureColwise();
  beers.passModel(lp);
  beers.run();
  REQUIRE(info.objective_function_value == optimal_objective_function_value);

  // Clear the internal LP
  beers.clearModel();
  REQUIRE(beers.addCols(num_col, colCost.data(), colLower.data(),
                        colUpper.data(), 0, NULL, NULL,
                        NULL) == BeersStatus::kOk);
  REQUIRE(beers.addRows(num_row, rowLower.data(), rowUpper.data(), num_row_nz,
                        ARstart.data(), ARindex.data(),
                        ARvalue.data()) == BeersStatus::kOk);
  beers.run();
  REQUIRE(info.objective_function_value == optimal_objective_function_value);

  // Clear the internal LP
  beers.clearModel();
  beers.addCols(num_col, colCost.data(), colLower.data(), colUpper.data(), 0,
                NULL, NULL, NULL);
  double one_row_lower;
  double one_row_upper;
  vector<BeersInt> one_row_index;
  vector<double> one_row_value;
  BeersInt one_row_num_nz;
  for (BeersInt row = 0; row < avgas_num_row; row++) {
    avgas.getRow(row, one_row_lower, one_row_upper, one_row_index,
                 one_row_value);
    one_row_num_nz = one_row_index.size();
    REQUIRE(beers.addRow(one_row_lower, one_row_upper, one_row_num_nz,
                         one_row_index.data(),
                         one_row_value.data()) == BeersStatus::kOk);
  }
  beers.run();
  REQUIRE(info.objective_function_value == optimal_objective_function_value);

  //  return_status = highs.writeModel("");

  beers.resetGlobalScheduler(true);
}
