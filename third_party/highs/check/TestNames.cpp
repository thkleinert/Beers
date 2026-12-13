#include <sstream>

#include "HCheckConfig.h"
#include "Beers.h"
#include "catch.hpp"

const bool dev_run = false;
TEST_CASE("highs-names", "[highs_names]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  const std::string solution_file = test_name + ".sol";
  std::string name;
  const std::string model = "avgas";
  const std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/" + model + ".mps";

  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  beers.readModel(model_file);
  const BeersLp& lp = beers.getLp();

  BeersInt iCol, iRow;
  BeersStatus status;

  BeersInt ck_iCol;
  for (BeersInt iCol = 0; iCol < lp.num_col_; iCol++) {
    status = beers.getColName(iCol, name);
    REQUIRE(status == BeersStatus::kOk);
    status = beers.getColByName(name, ck_iCol);
    REQUIRE(ck_iCol == iCol);
  }
  BeersInt ck_iRow;
  for (BeersInt iRow = 0; iRow < lp.num_row_; iRow++) {
    status = beers.getRowName(iRow, name);
    REQUIRE(status == BeersStatus::kOk);
    status = beers.getRowByName(name, ck_iRow);
    REQUIRE(ck_iRow == iRow);
  }

  // Change all names to distinct new names
  REQUIRE(beers.passColName(-1, "FRED") == BeersStatus::kError);
  REQUIRE(beers.passColName(lp.num_col_, "FRED") == BeersStatus::kError);
  REQUIRE(beers.passColName(0, "") == BeersStatus::kError);
  std::string col0_name;
  for (BeersInt iCol = 0; iCol < lp.num_col_; iCol++) {
    std::stringstream ss;
    ss.str(std::string());
    ss << model << "_col_" << iCol << "\0";
    const std::string name = ss.str();
    if (iCol == 0) col0_name = name;
    if (dev_run) printf("Col %d name is to be %s\n", int(iCol), name.c_str());
    REQUIRE(beers.passColName(iCol, name) == BeersStatus::kOk);
  }
  REQUIRE(beers.passRowName(-1, "FRED") == BeersStatus::kError);
  REQUIRE(beers.passRowName(lp.num_row_, "FRED") == BeersStatus::kError);
  REQUIRE(beers.passRowName(0, "") == BeersStatus::kError);
  std::string row0_name;
  for (BeersInt iRow = 0; iRow < lp.num_row_; iRow++) {
    std::stringstream ss;
    ss.str(std::string());
    ss << model << "_row_" << iRow << "\0";
    const std::string name = ss.str();
    if (iRow == 0) row0_name = name;
    if (dev_run) printf("Row %d name is to be %s\n", int(iRow), name.c_str());
    REQUIRE(beers.passRowName(iRow, name) == BeersStatus::kOk);
  }
  beers.run();
  REQUIRE(beers.writeModel("") == BeersStatus::kOk);
  if (dev_run) beers.writeSolution("", 1);

  status = beers.getColByName(col0_name, iCol);
  REQUIRE(status == BeersStatus::kOk);
  REQUIRE(iCol == 0);
  status = beers.getRowByName(row0_name, iRow);
  REQUIRE(status == BeersStatus::kOk);
  REQUIRE(iRow == 0);

  // Change name of column num_col/2 to be the same as column 0
  REQUIRE(beers.getColName(0, name) == BeersStatus::kOk);
  REQUIRE(name == col0_name);
  iCol = lp.num_col_ / 2;
  std::string iCol_name;
  REQUIRE(beers.getColName(iCol, iCol_name) == BeersStatus::kOk);
  REQUIRE(beers.passColName(iCol, col0_name) == BeersStatus::kOk);

  // column num_col/2 is no longer called iCol_name
  status = beers.getColByName(iCol_name, iCol);
  REQUIRE(status == BeersStatus::kError);

  status = beers.getColByName(col0_name, iCol);
  REQUIRE(status == BeersStatus::kError);

  // Model can (since duplicates lead to generic names in fix-2887) be
  // written
  REQUIRE(beers.writeModel("") == BeersStatus::kWarning);
  if (dev_run) beers.writeSolution("", 1);

  // Reinstate name and model writes OK
  REQUIRE(beers.passColName(iCol, iCol_name) == BeersStatus::kOk);
  REQUIRE(beers.writeModel("") == BeersStatus::kOk);

  // Change name of row num_row/2 to be the same as row 0
  REQUIRE(beers.getRowName(0, name) == BeersStatus::kOk);
  REQUIRE(name == row0_name);
  iRow = lp.num_row_ / 2;
  REQUIRE(beers.passRowName(iRow, row0_name) == BeersStatus::kOk);
  // Model can (since duplicates lead to generic names in fix-2887) be
  // written
  REQUIRE(beers.writeModel("") == BeersStatus::kWarning);
  if (dev_run) beers.writeSolution("", 1);

  // Now work with a name-less model
  BeersLp local_lp = lp;
  local_lp.col_names_.clear();
  local_lp.row_names_.clear();
  beers.passModel(local_lp);
  REQUIRE(beers.writeSolution(solution_file, 1) == BeersStatus::kWarning);

  std::remove(solution_file.c_str());
}

TEST_CASE("highs-model-name", "[model_names]") {
  Beers beers;
  const BeersLp& lp = beers.getLp();

  std::string name = lp.model_name_;
  REQUIRE(name == "");

  beers.passModelName("new_name");
  name = lp.model_name_;
  REQUIRE(name == "new_name");
}

TEST_CASE("highs-illegal-col-row-name", "[model_names]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  const std::string lp_file = test_name + ".lp";
  const std::string mps_file = test_name + ".mps";
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  BeersLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {1, 2};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {1, 1};
  lp.row_lower_ = {-kBeersInf};
  lp.row_upper_ = {5};
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1, 1};

  BeersStatus mps_write_return = BeersStatus::kWarning;
  BeersStatus lp_write_return = BeersStatus::kWarning;
  BeersStatus status = BeersStatus::kOk;
  for (BeersInt k = 0; k < 3; k++) {
    if (k == 0) {
      // Repacing space with "_" is OK, but "^" is illegal for LP
      lp.col_names_ = {"Col 0", "Col^1"};
      lp.row_names_ = {"Row 0"};
    } else if (k == 1) {
      // Replacing blank with "c_ekk0" is OK, but "^" is illegal for
      // LP
      lp.col_names_ = {"", "Col^1"};
      lp.row_names_ = {"Row 0"};
    } else {
      // Repacing space yields duplicate, and "^" is illegal for
      // LP
      lp.col_names_ = {"Col 0", "Col_0"};
      lp.row_names_ = {"Row^0"};
    }
    status = h.passModel(lp);
    REQUIRE(status != BeersStatus::kError);

    status = h.writeModel(mps_file);
    REQUIRE(status == mps_write_return);

    status = h.writeModel(lp_file);
    REQUIRE(status == lp_write_return);
  }
  status = h.readModel(mps_file);
  REQUIRE(status == BeersStatus::kOk);

  status = h.readModel(lp_file);
  REQUIRE(status == BeersStatus::kOk);

  std::remove(mps_file.c_str());
  std::remove(lp_file.c_str());
}
