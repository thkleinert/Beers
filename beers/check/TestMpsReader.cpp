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
//   - a name with a space in COLUMNS, RHS, RANGES or BOUNDS (text after the
//     last field, a word that is neither a row name nor a number, no value)
//     is an error naming the line, with the same advice;
//   - an entry for a row that ROWS does not define is an error naming the
//     line, the section and the row, whatever the spacing of its line; the
//     objective row, a free row, the objective constant and a range on an N
//     row read; a bound on a column that COLUMNS does not define is an error;
//   - the right-hand side of a free N row is ignored with a warning;
//   - an MI, PL, BV or FR bound reads with or without a number after the
//     column name, which it ignores;
//   - blank lines, right-aligned and long values of the fixed column layout
//     read, a value glued to the next name does not;
//   - the .aux parser refuses a variable line whose name contains a space,
//     and one without a coefficient, each with its own message.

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

// An entry of a row that ROWS does not define is an error naming the line,
// the section and the row, whatever the spacing of its line; the objective
// row, a free row and an RHS on the objective row read
void checkUndefinedRow(const std::string& d) {
  auto model = [](const std::string& line) {
    return "NAME test\nROWS\n N obj\n L c1\nCOLUMNS\n x obj -1 c1 1\n" +
           line + "\n y obj -1 c1 1\nRHS\n rhs c1 4\nENDATA\n";
  };
  const std::string want =
      "MPS file line 7, COLUMNS section: row \"r9\" is not defined in the "
      "ROWS section";
  const Read compact = readText(d, "compact", model(" x r9 1"));
  const Read wide = readText(d, "wide", model("    x         r9        1"));
  for (const Read* r : {&compact, &wide})
    check(r->status == HighsStatus::kError && contains(r->log, want) &&
              !contains(r->log, "space"),
          std::string(r == &compact ? "compact" : "wide") +
              " spacing: an undefined row is refused with \"" + want + "\"");
  // The same in RHS and RANGES, on either pair of the line
  struct Case {
    const char* name;
    std::string text;
    std::string want;
  };
  const Case cases[] = {
      {"misspelt",
       "NAME N\nROWS\n N obj\n L R1\nCOLUMNS\n X obj 1 R1 1\n X R2 5\n"
       "RHS\n rhs R1 3\nENDATA\n",
       "MPS file line 7, COLUMNS section: row \"R2\" is not defined in the "
       "ROWS section"},
      {"second_pair",
       "NAME t\nROWS\n N obj\n L R1\nCOLUMNS\n X obj 1 R2 5\nENDATA\n",
       "MPS file line 6, COLUMNS section: row \"R2\" is not defined in the "
       "ROWS section"},
      {"rhs",
       "NAME t\nROWS\n N obj\n L R1\nCOLUMNS\n X obj 1 R1 1\nRHS\n"
       " rhs R1 3 R2 4\nENDATA\n",
       "MPS file line 8, RHS section: row \"R2\" is not defined in the ROWS "
       "section"},
      {"ranges",
       "NAME t\nROWS\n N obj\n L R1\nCOLUMNS\n X obj 1 R1 1\nRHS\n"
       " rhs R1 3\nRANGES\n rng R2 1\nENDATA\n",
       "MPS file line 10, RANGES section: row \"R2\" is not defined in the "
       "ROWS section"},
  };
  for (const Case& c : cases) {
    const Read r = readText(d, c.name, c.text);
    check(r.status == HighsStatus::kError && contains(r.log, c.want),
          std::string(c.name) + ": refused with \"" + c.want + "\"");
  }
  // The objective row, a free row (whose right-hand side is ignored), the
  // objective constant in RHS and a range on an N row read
  const Read defined = readText(d,
                                "defined",
                                "NAME t\n"
                                "ROWS\n"
                                " N obj\n"
                                " L R1\n"
                                " N free\n"
                                "COLUMNS\n"
                                " X obj 1 R1 1\n"
                                " X free 3\n"
                                " Y R1 2 obj 4\n"
                                "RHS\n"
                                " rhs R1 3 obj -7\n"
                                " rhs free 9\n"
                                "RANGES\n"
                                " rng R1 2 obj 5\n"
                                "ENDATA\n");
  HighsLp lp = defined.lp;
  lp.ensureColwise();
  check(defined.status == HighsStatus::kWarning &&
            contains(defined.log,
                     "Row name \"obj\" in RANGES section is not valid: "
                     "ignored") &&
            lp.num_col_ == 2 && lp.num_row_ == 1 &&
            lp.col_cost_ == std::vector<double>({1, 4}) &&
            lp.a_matrix_.value_ == std::vector<double>({1, 2}) &&
            lp.offset_ == 7 && lp.row_lower_ == std::vector<double>({1}) &&
            lp.row_upper_ == std::vector<double>({3}),
        "the objective row, a free row, the objective constant and a range "
        "on an N row read as stored");
}

// A spaced name that the other sections meet: each read is an error with
// the line, the text and the advice
void checkSpacedNamesInSections(const std::string& d) {
  struct Case {
    const char* name;
    std::string text;
    std::string want;
  };
  const Case cases[] = {
      {"two_pair_column",
       "NAME          A2\n"
       "ROWS\n"
       " N  0\n"
       " L  2\n"
       " L  5\n"
       "COLUMNS\n"
       "    X A       2         3.0            5         4.0\n"
       "    Y         0         1.0            2         1.0\n"
       "RHS\n"
       "    RHS       2         10             5         10\n"
       "ENDATA\n",
       "MPS file line 7, COLUMNS section: row \"A\" is not defined in the "
       "ROWS section and the line has 6 words, as if a name contained a "
       "space. " + kAdvice},
      {"rhs_set_name",
       "NAME          B\n"
       "ROWS\n"
       " N  obj\n"
       " L  R1\n"
       " L  R2\n"
       "COLUMNS\n"
       "    X         obj       1.0            R1        1.0\n"
       "    X         R2        1.0\n"
       "RHS\n"
       "    RHS 1     R1        3.0            R2        4.0\n"
       "ENDATA\n",
       "MPS file line 10, RHS section: \"1\" is not a row name and \"R1\" "
       "after it is not a number, as if a name contained a space. " + kAdvice},
      {"bound_set_name",
       "NAME          C\n"
       "ROWS\n"
       " N  obj\n"
       " L  R1\n"
       "COLUMNS\n"
       "    X         obj       1.0            R1        1.0\n"
       "RHS\n"
       "    RHS       R1        3.0\n"
       "BOUNDS\n"
       " BV BND 1     X\n"
       "ENDATA\n",
       "MPS file line 10, BOUNDS section: column \"1\" is not defined in the "
       "COLUMNS section, as if a name contained a space. " + kAdvice},
      {"bound_column",
       "NAME          D\n"
       "ROWS\n"
       " N  obj\n"
       " L  R1\n"
       "COLUMNS\n"
       "    X         obj       1.0            R1        1.0\n"
       "RHS\n"
       "    RHS       R1        3.0\n"
       "BOUNDS\n"
       " UP BND       X 2       4.0\n"
       "ENDATA\n",
       "MPS file line 10, BOUNDS section: text \"4.0\" after the last field, "
       "as if a name contained a space. " + kAdvice},
      {"ranges_set_name",
       "NAME test\nROWS\n N obj\n L R1\nCOLUMNS\n X obj 1 R1 1\nRHS\n"
       " rhs R1 3\nRANGES\n RNG 1 R1 2\nENDATA\n",
       "MPS file line 10, RANGES section: \"1\" is not a row name and \"R1\" "
       "after it is not a number, as if a name contained a space. " + kAdvice},
      {"column_one_pair",
       "NAME test\nROWS\n N obj\n L 2\nCOLUMNS\n X A 2 3.0\nENDATA\n",
       "MPS file line 6, COLUMNS section: row \"A\" is not defined in the "
       "ROWS section and the line has 4 words, as if a name contained a "
       "space. " + kAdvice},
      {"column_no_value",
       "NAME test\nROWS\n N obj\n L R1\nCOLUMNS\n X obj 1 R1\nENDATA\n",
       "MPS file line 6, COLUMNS section: no value after the row name "
       "\"R1\": a missing value, or a name that contains a space. " +
           kAdvice},
      {"column_defined_word",
       "NAME test\nROWS\n N obj\n L R1\n L 1\nCOLUMNS\n X 1 R1 3.0\n"
       "ENDATA\n",
       "MPS file line 7, COLUMNS section: cannot convert \"R1\" to a number, "
       "as if a name contained a space. " + kAdvice},
  };
  for (const Case& c : cases) {
    const Read r = readText(d, c.name, c.text);
    check(r.status == HighsStatus::kError && contains(r.log, c.want),
          std::string(c.name) + ": refused with \"" + c.want + "\"");
  }
  // A bound on a column that COLUMNS does not define is an error naming the
  // line and the column, with the advice only where a word that is not a
  // number, or more than one word, follows the column name
  struct Bound {
    const char* name;
    const char* line;
    bool advice;
  };
  const Bound bounds[] = {
      {"bound_undefined_up", " UP BND Z 4", false},
      {"bound_undefined_bv", " BV BND Z", false},
      {"bound_undefined_bv_value", " BV BND Z 1", false},
      {"bound_undefined_word", " UP BND Z W", true},
      {"bound_undefined_two_words", " UP BND Z 2 4", true},
  };
  for (const Bound& b : bounds) {
    const Read r = readText(d, b.name,
                            std::string("NAME test\nROWS\n N obj\n L R1\n"
                                        "COLUMNS\n X obj 1 R1 1\nBOUNDS\n") +
                                b.line + "\nENDATA\n");
    const std::string want =
        "MPS file line 8, BOUNDS section: column \"Z\" is not defined in the "
        "COLUMNS section" +
        std::string(b.advice ? ", as if a name contained a space. " + kAdvice
                             : "\n");
    check(r.status == HighsStatus::kError && contains(r.log, want),
          std::string("\"") + b.line + "\" is refused with \"" + want + "\"");
  }
}

// The right-hand side of a free N row is ignored with a warning naming the
// line; the objective constant comes from the objective row only
void checkFreeRowRhs(const std::string& d) {
  const Read first = readText(d,
                              "rhs_free_first",
                              "NAME T\n"
                              "ROWS\n"
                              " N obj\n"
                              " N free1\n"
                              " L R1\n"
                              "COLUMNS\n"
                              " X obj 1 R1 1\n"
                              "RHS\n"
                              " free1 5\n"
                              " R1 3\n"
                              "ENDATA\n");
  check(first.status == HighsStatus::kWarning &&
            contains(first.log,
                     "MPS file line 9, RHS section: right-hand side 5 of the "
                     "free row \"free1\" ignored") &&
            first.lp.offset_ == 0 &&
            first.lp.row_upper_ == std::vector<double>({3}),
        "the right-hand side of a free row is ignored with a warning");
  const Read rows = readText(d,
                             "free_rows",
                             "NAME T\n"
                             "ROWS\n"
                             " N obj\n"
                             " L R1\n"
                             " N free1\n"
                             " E R2\n"
                             "COLUMNS\n"
                             " X obj 1 free1 2\n"
                             " X R1 1 R2 1\n"
                             " Y free1 3\n"
                             " Y R1 1\n"
                             "RHS\n"
                             " rhs free1 5 R1 3\n"
                             " rhs obj -5 R2 1\n"
                             " rhs R2 1 free1 7\n"
                             "RANGES\n"
                             " rng free1 1 R1 2\n"
                             " rng R2 -1 free1 2\n"
                             "ENDATA\n");
  check(rows.status == HighsStatus::kWarning &&
            contains(rows.log,
                     "MPS file line 13, RHS section: right-hand side 5 of the "
                     "free row \"free1\" ignored") &&
            contains(rows.log,
                     "MPS file line 15, RHS section: right-hand side 7 of the "
                     "free row \"free1\" ignored") &&
            rows.lp.offset_ == 5 &&
            rows.lp.row_lower_ == std::vector<double>({1, 0}) &&
            rows.lp.row_upper_ == std::vector<double>({3, 1}),
        "free rows: the objective constant is the objective row's");
}

// An MI, PL, BV or FR bound ignores a number after the column name, with or
// without a bound set name; a word that is not a number there is refused
void checkDefaultBoundValues(const std::string& d) {
  auto model = [](const std::string& line) {
    return "NAME t\nROWS\n N obj\n L R1\nCOLUMNS\n X obj 1 R1 1\nRHS\n"
           " rhs R1 4\nBOUNDS\n" +
           line + "\nENDATA\n";
  };
  struct Case {
    const char* name;
    const char* line;
    double lower, upper;
    HighsVarType type;
  };
  const Case cases[] = {
      {"bv_value", " BV BND X 1", 0, 1, HighsVarType::kInteger},
      {"bv_value_noset", " BV X 1", 0, 1, HighsVarType::kInteger},
      {"mi_value", " MI BND X -1e30", -kHighsInf, kHighsInf,
       HighsVarType::kContinuous},
      {"fr_value", " FR BND X 0", -kHighsInf, kHighsInf,
       HighsVarType::kContinuous},
      {"pl_value", " PL BND X 1e30", 0, kHighsInf, HighsVarType::kContinuous},
  };
  for (const Case& c : cases) {
    const Read r = readText(d, c.name, model(c.line));
    const bool typed = r.lp.integrality_.empty()
                           ? c.type == HighsVarType::kContinuous
                           : r.lp.integrality_.size() == 1 &&
                                 r.lp.integrality_[0] == c.type;
    check(r.status == HighsStatus::kOk && r.lp.num_col_ == 1 &&
              r.lp.col_lower_[0] == c.lower && r.lp.col_upper_[0] == c.upper &&
              typed,
          std::string("\"") + c.line + "\" reads, its value ignored");
  }
  const Read word = readText(d, "bv_word", model(" BV BND X Y"));
  const std::string want =
      "MPS file line 10, BOUNDS section: text \"Y\" after the last field, as "
      "if a name contained a space. " + kAdvice;
  check(word.status == HighsStatus::kError && contains(word.log, want),
        "a word that is not a number after a BV column is refused");
  // A word read as a number in COLUMNS that starts like nan or inf gets no
  // advice about spaces
  const Read nan = readText(d, "nan",
                            "NAME t\nROWS\n N obj\nCOLUMNS\n X obj nan\n"
                            "ENDATA\n");
  check(nan.status == HighsStatus::kError &&
            contains(nan.log, "MPS file line 5, COLUMNS section: cannot "
                              "convert \"nan\" to a number\n"),
        "a COLUMNS value nan is refused without the advice");
}

// Values in the fixed column layout read as words: a blank line, a value
// right-aligned beyond column 40 and one longer than field 4 read; a value
// glued to the next name is not a number
void checkFixedLayoutValues(const std::string& d) {
  auto model = [](const std::string& line) {
    return std::string("NAME          test\n"
                       "ROWS\n"
                       " N  obj\n"
                       " L  c1\n"
                       "\n"
                       "COLUMNS\n"
                       "    x         obj       -0.123456789012345\n") +
           line + "\nRHS\n    rhs       c1        3.75\nENDATA\n";
  };
  const Read right =
      readText(d, "right", model("    y         obj                           945"));
  check(right.status == HighsStatus::kOk &&
            right.lp.col_cost_ ==
                std::vector<double>({-0.123456789012345, 945}),
        "a blank line, a right-aligned value and a long value read");
  const Read glued = readText(
      d, "glued", model("    y         obj       -0.500000000001c1        2"));
  const std::string want =
      "MPS file line 8, COLUMNS section: cannot convert "
      "\"-0.500000000001c1\" to a number";
  check(glued.status == HighsStatus::kError && contains(glued.log, want),
        "a value glued to the next name is refused with \"" + want + "\"");
}

// The .aux parser's message on a variable line names its cause: more than
// two words (a name with a space) or one word (no coefficient)
void checkAuxVariableLines(const std::string& d) {
  const std::string path = d + "/variable.aux";
  auto parse = [&](const std::string& line) {
    {
      std::ofstream out(path);
      out << "@NUMVARS\n1\n@NUMCONSTRS\n1\n@VARSBEGIN\n" << line
          << "\n@VARSEND\n@CONSTRSBEGIN\nc1\n@CONSTRSEND\n@NAME\ntest\n"
             "@MPS\ntest.mps\n";
    }
    int n = -1, m = -1, os = 0;
    std::vector<std::string> vars, rows;
    std::vector<double> lo;
    try {
      beers::util::AUXFileParser::parse_aux_file(path, n, m, vars, rows, lo,
                                                 os);
    } catch (const std::exception& e) {
      return std::string(e.what());
    }
    return std::string();
  };
  const std::string spaced = parse("y 1 -0.5");
  check(contains(spaced,
                 "Variable line \"y 1 -0.5\" has more than a name and an "
                 "objective coefficient; names cannot contain spaces."),
        "the .aux parser refuses a variable name with a space: " + spaced);
  const std::string bare = parse("y");
  check(contains(bare, "Variable line \"y\" has no objective coefficient."),
        "the .aux parser refuses a variable line without a coefficient: " +
            bare);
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
  checkSpacedNamesInSections(d);
  checkFreeRowRhs(d);
  checkDefaultBoundValues(d);
  checkFixedLayoutValues(d);
  checkAuxVariableLines(d);
  std::system(("rm -rf '" + d + "'").c_str());
  return beers_test::failures ? 1 : 0;
}
