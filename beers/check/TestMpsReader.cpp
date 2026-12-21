// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT
//
// The MPS reader: one reader for every MPS file, whose names contain no
// space.  Each case writes one small file and checks the model read, or the
// error text, against stored values:
//   - LI and UI bounds give an integer column with that lower or upper
//     bound; a BV bound gives a binary column;
//   - a file without an RHS section reads its BOUNDS section;
//   - an integer column (between MARKER lines) without bounds is binary,
//     the MPS convention; with an upper bound it keeps that bound;
//   - names longer than eight characters are read whole;
//   - a file in fixed column layout without spaces in its names reads;
//   - a row name with a space, and text after a row name (a "$" comment
//     among it), are errors naming the line and the text, with the advice to
//     replace the blanks;
//   - a column name with a space is an error naming the line and the likely
//     cause;
//   - an entry for an undefined row is ignored with a warning, whatever
//     the spacing of its line;
//   - the .aux parser refuses a variable line whose name contains a space.

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <unistd.h>

#include <beers/data/aux_file_parser.h>
#include <beers/lp_data/Highs.h>

#include "TestUtil.hpp"

using beers_test::check;

namespace {

const std::string kAdvice =
    "MPS names cannot contain spaces: replace the blanks in the names (for "
    "example with \"_\") in the MPS file and, for a bilevel instance, in the "
    ".aux file";

std::string dir() {
  const char* d = std::getenv("TMPDIR");
  return std::string(d && *d ? d : "/tmp") + "/beers-mps-reader-" +
         std::to_string(static_cast<long>(::getpid()));
}

std::string slurp(const std::string& path) {
  std::ifstream in(path);
  std::stringstream s;
  s << in.rdbuf();
  return s.str();
}

bool contains(const std::string& text, const std::string& part) {
  return text.find(part) != std::string::npos;
}

// Reads the model text from a file, with the log in a file: the status, the
// log text and the model
struct Read {
  HighsStatus status = HighsStatus::kError;
  std::string log;
  HighsLp lp;
};

Read readText(const std::string& d, const std::string& name,
              const std::string& text) {
  const std::string path = d + "/" + name + ".mps";
  {
    std::ofstream out(path);
    out << text;
  }
  Read r;
  const std::string log = d + "/" + name + ".log";
  std::remove(log.c_str());
  {
    Highs highs;
    highs.setOptionValue("log_to_console", false);
    highs.setOptionValue("log_file", log);
    r.status = highs.readModel(path);
    if (r.status != HighsStatus::kError) r.lp = highs.getLp();
  }
  r.log = slurp(log);
  return r;
}

void checkBounds(const std::string& d) {
  const Read r = readText(d,
                          "bounds",
                          "NAME test\n"
                          "ROWS\n"
                          " N obj\n"
                          " L c1\n"
                          "COLUMNS\n"
                          " li obj 1 c1 1\n"
                          " ui obj 1 c1 1\n"
                          " bv obj 1 c1 1\n"
                          "RHS\n"
                          " rhs c1 10\n"
                          "BOUNDS\n"
                          " LI bnd li -3\n"
                          " UI bnd ui 7\n"
                          " BV bnd bv\n"
                          "ENDATA\n");
  check(r.status == HighsStatus::kOk && r.lp.num_col_ == 3 &&
            r.lp.integrality_.size() == 3,
        "the LI, UI and BV file reads");
  if (r.lp.num_col_ != 3 || r.lp.integrality_.size() != 3) return;
  check(r.lp.integrality_[0] == HighsVarType::kInteger &&
            r.lp.col_lower_[0] == -3 && r.lp.col_upper_[0] == kHighsInf,
        "LI gives an integer column with lower bound -3");
  check(r.lp.integrality_[1] == HighsVarType::kInteger &&
            r.lp.col_lower_[1] == 0 && r.lp.col_upper_[1] == 7,
        "UI gives an integer column with upper bound 7");
  check(r.lp.integrality_[2] == HighsVarType::kInteger &&
            r.lp.col_lower_[2] == 0 && r.lp.col_upper_[2] == 1,
        "BV gives a binary column");
}

void checkNoRhs(const std::string& d) {
  const Read r = readText(d,
                          "norhs",
                          "NAME test\n"
                          "ROWS\n"
                          " N obj\n"
                          " G c1\n"
                          "COLUMNS\n"
                          " x obj 1 c1 1\n"
                          " y obj 2 c1 1\n"
                          "BOUNDS\n"
                          " UP bnd x 4\n"
                          " LO bnd y 2\n"
                          "ENDATA\n");
  check(r.status == HighsStatus::kOk && r.lp.num_col_ == 2 &&
            r.lp.num_row_ == 1,
        "the file without an RHS section reads");
  if (r.lp.num_col_ != 2 || r.lp.num_row_ != 1) return;
  check(r.lp.col_upper_[0] == 4 && r.lp.col_lower_[1] == 2 &&
            r.lp.row_lower_[0] == 0 && r.lp.row_upper_[0] == kHighsInf,
        "without an RHS section the BOUNDS section is read and the "
        "right-hand side is 0");
}

void checkMarkerWithoutBounds(const std::string& d) {
  const Read r = readText(d,
                          "marker",
                          "NAME test\n"
                          "ROWS\n"
                          " N obj\n"
                          " L c1\n"
                          "COLUMNS\n"
                          " m1 'MARKER' 'INTORG'\n"
                          " z obj 1 c1 1\n"
                          " w obj 1 c1 1\n"
                          " m2 'MARKER' 'INTEND'\n"
                          "RHS\n"
                          " rhs c1 10\n"
                          "BOUNDS\n"
                          " UP bnd w 5\n"
                          "ENDATA\n");
  check(r.status == HighsStatus::kOk && r.lp.num_col_ == 2 &&
            r.lp.integrality_.size() == 2,
        "the file with integer columns between MARKER lines reads");
  if (r.lp.num_col_ != 2 || r.lp.integrality_.size() != 2) return;
  check(r.lp.integrality_[0] == HighsVarType::kInteger &&
            r.lp.col_lower_[0] == 0 && r.lp.col_upper_[0] == 1,
        "an integer column without bounds is binary");
  check(r.lp.integrality_[1] == HighsVarType::kInteger &&
            r.lp.col_lower_[1] == 0 && r.lp.col_upper_[1] == 5,
        "an integer column with an upper bound keeps it");
}

void checkLongNames(const std::string& d) {
  const Read r = readText(d,
                          "long",
                          "NAME test\n"
                          "ROWS\n"
                          " N objective_row\n"
                          " L a_constraint_with_a_long_name\n"
                          "COLUMNS\n"
                          " a_column_with_a_long_name objective_row 1 "
                          "a_constraint_with_a_long_name 1\n"
                          "RHS\n"
                          " rhs a_constraint_with_a_long_name 3\n"
                          "BOUNDS\n"
                          " UP bnd a_column_with_a_long_name 2\n"
                          "ENDATA\n");
  check(r.status == HighsStatus::kOk && r.lp.col_names_.size() == 1 &&
            r.lp.row_names_.size() == 1,
        "the file with long names reads");
  if (r.lp.col_names_.size() != 1 || r.lp.row_names_.size() != 1) return;
  check(r.lp.col_names_[0] == "a_column_with_a_long_name" &&
            r.lp.row_names_[0] == "a_constraint_with_a_long_name" &&
            r.lp.objective_name_ == "objective_row" &&
            r.lp.col_upper_[0] == 2 && r.lp.row_upper_[0] == 3,
        "names longer than eight characters are read whole");
}

void checkFixedLayout(const std::string& d) {
  // Fields at columns 2, 5, 15, 25, 40 and 50
  const Read r = readText(d,
                          "layout",
                          "NAME          test\n"
                          "ROWS\n"
                          " N  obj\n"
                          " L  c1\n"
                          " G  c2\n"
                          "COLUMNS\n"
                          "    x         obj       1.5            c1        2.25\n"
                          "    x         c2        0.125\n"
                          "    y         obj       -0.5           c1        1.75e-1\n"
                          "    y         c2        -2.5\n"
                          "RHS\n"
                          "    rhs       c1        3.75           c2        -1.25\n"
                          "RANGES\n"
                          "    rng       c1        1\n"
                          "BOUNDS\n"
                          " UP bnd       x         4.5\n"
                          " MI bnd       y\n"
                          "ENDATA\n");
  check(r.status == HighsStatus::kOk && r.lp.num_col_ == 2 &&
            r.lp.num_row_ == 2,
        "the file in fixed column layout without spaces in names reads");
  if (r.lp.num_col_ != 2 || r.lp.num_row_ != 2) return;
  HighsLp lp = r.lp;
  lp.ensureColwise();
  const std::vector<HighsInt> start = {0, 2, 4};
  const std::vector<HighsInt> index = {0, 1, 0, 1};
  const std::vector<double> value = {2.25, 0.125, 0.175, -2.5};
  check(lp.col_cost_ == std::vector<double>({1.5, -0.5}) &&
            lp.col_lower_ == std::vector<double>({0, -kHighsInf}) &&
            lp.col_upper_ == std::vector<double>({4.5, kHighsInf}) &&
            lp.row_lower_ == std::vector<double>({2.75, -1.25}) &&
            lp.row_upper_ == std::vector<double>({3.75, kHighsInf}) &&
            lp.a_matrix_.start_ == start && lp.a_matrix_.index_ == index &&
            lp.a_matrix_.value_ == value &&
            lp.col_names_ == std::vector<std::string>({"x", "y"}) &&
            lp.row_names_ == std::vector<std::string>({"c1", "c2"}),
        "the fixed column layout gives the model it spells");
}

void checkSpacedRowName(const std::string& d) {
  const Read r = readText(d,
                          "spacedrow",
                          "NAME          test\n"
                          "ROWS\n"
                          " N  obj\n"
                          " L  c 1\n"
                          "COLUMNS\n"
                          "    x         obj       1              c 1       1\n"
                          "RHS\n"
                          "    rhs       c 1       3\n"
                          "ENDATA\n");
  const std::string want =
      "MPS file line 4, ROWS section: text \"1\" after the row name \"c\". " +
      kAdvice;
  check(r.status == HighsStatus::kError && contains(r.log, want),
        "a row name with a space is refused with \"" + want + "\"");
  // A "$" is a character of a name, and text after the row name an error
  const Read c = readText(d,
                          "dollar",
                          "NAME test\n"
                          "ROWS\n"
                          " N obj $comment\n"
                          " L c1\n"
                          "COLUMNS\n"
                          " x obj 1 c1 1\n"
                          "ENDATA\n");
  const std::string comment =
      "MPS file line 3, ROWS section: text \"$comment\" after the row name "
      "\"obj\". " + kAdvice;
  check(c.status == HighsStatus::kError && contains(c.log, comment),
        "text after a row name is refused with \"" + comment + "\"");
}

void checkSpacedColumnName(const std::string& d) {
  const Read r = readText(d,
                          "spacedcol",
                          "NAME          test\n"
                          "ROWS\n"
                          " N  obj\n"
                          " L  c1\n"
                          "COLUMNS\n"
                          "    x 1       obj       1              c1        1\n"
                          "RHS\n"
                          "    rhs       c1        3\n"
                          "ENDATA\n");
  const std::string want =
      "MPS file line 6, COLUMNS section: \"1\" is not a row name and \"obj\" "
      "after it is not a number, as if a name contained a space. " +
      kAdvice;
  check(r.status == HighsStatus::kError && contains(r.log, want),
        "a column name with a space is refused with \"" + want + "\"");
}

void checkUndefinedRow(const std::string& d) {
  auto model = [](const std::string& line) {
    return "NAME test\nROWS\n N obj\n L c1\nCOLUMNS\n x obj -1 c1 1\n" +
           line + "\n y obj -1 c1 1\nRHS\n rhs c1 4\nENDATA\n";
  };
  const Read compact = readText(d, "compact", model(" x r9 1"));
  const Read wide = readText(d, "wide", model("    x         r9        1"));
  const std::string want =
      "Row name \"r9\" in COLUMNS section is not defined: ignored";
  for (const Read* r : {&compact, &wide})
    check(r->status != HighsStatus::kError && contains(r->log, want) &&
              r->lp.num_col_ == 2 && r->lp.num_row_ == 1 &&
              r->lp.a_matrix_.value_.size() == 2 &&
              r->lp.col_cost_ == std::vector<double>({-1, -1}),
          std::string(r == &compact ? "compact" : "wide") +
              " spacing: the entry of an undefined row is ignored with \"" +
              want + "\"");
  // The two models differ in their model name only, which is the file name
  HighsLp compact_lp = compact.lp;
  compact_lp.model_name_ = wide.lp.model_name_;
  check(compact_lp == wide.lp,
        "the entry of an undefined row gives the same model whatever the "
        "spacing");
}

void checkAuxSpacedName(const std::string& d) {
  const std::string path = d + "/spaced.aux";
  {
    std::ofstream out(path);
    out << "@NUMVARS\n1\n@NUMCONSTRS\n1\n@VARSBEGIN\ny 1 -0.5\n@VARSEND\n"
           "@CONSTRSBEGIN\nc1\n@CONSTRSEND\n@NAME\ntest\n@MPS\ntest.mps\n";
  }
  int n = -1, m = -1, os = 0;
  std::vector<std::string> vars, rows;
  std::vector<double> lo;
  std::string message;
  try {
    beers::util::AUXFileParser::parse_aux_file(path, n, m, vars, rows, lo, os);
  } catch (const std::exception& e) {
    message = e.what();
  }
  const std::string want =
      "Variable line \"y 1 -0.5\" must hold a name and an objective "
      "coefficient; names cannot contain spaces.";
  check(contains(message, want),
        "the .aux parser refuses a variable name with a space: " + message);
}

}  // namespace

int main() {
  const std::string d = dir();
  std::system(("mkdir -p '" + d + "'").c_str());
  checkBounds(d);
  checkNoRhs(d);
  checkMarkerWithoutBounds(d);
  checkLongNames(d);
  checkFixedLayout(d);
  checkSpacedRowName(d);
  checkSpacedColumnName(d);
  checkUndefinedRow(d);
  checkAuxSpacedName(d);
  std::system(("rm -rf '" + d + "'").c_str());
  return beers_test::failures ? 1 : 0;
}
