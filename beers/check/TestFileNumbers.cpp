// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT
//
// The readers of model, solution and auxiliary files refuse a number that is
// not one, with an error naming the line (where the reader counts lines), the
// section and the offending text, and read every well-formed number as the
// lenient conversion of the classic locale does.
//   - the grammar (util/ClassicLocale.h): which texts are numbers with which
//     forms, and that the value of each is bitwise the classic strtod value
//     of the text (a Fortran exponent letter read as E);
//   - the free MPS reader: each malformed form in each section that holds a
//     number is an error naming the line, the section and the text; the
//     special forms (Fortran exponent, inf and infinity, .5, 5.) read;
//   - the fixed MPS reader: a malformed value field and a value glued to the
//     next field are errors naming the line's text;
//   - the LP reader: a number directly followed by a period or a comma is an
//     error naming the line; inf and infinity read, a name that starts with
//     inf or nan is a name, a coefficient written against its variable reads;
//   - the solution file reader: a malformed value is an error;
//   - the .aux parser refuses the malformed forms;
//   - double option text is a whole number in the same grammar (scientific
//     notation, inf and infinity accepted; 12e, e12, nan refused); integer
//     option text refuses an empty value and a lone sign.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <unistd.h>

#include <beers/data/aux_file_parser.h>
#include <beers/lp_data/Highs.h>

#include "TestUtil.hpp"
#include "util/ClassicLocale.h"

using beers_test::check;

namespace {

// The malformed forms: none of them is a number in any reader's grammar.
const char* const kMalformed[] = {"1.5abc", "1,5", "1.5.2", "--1", "1e",
                                  "1e+",    "0x10", "1_000", "NaN", "nan",
                                  "-nan",   "1.5D+3x", "infx", "."};

// Numbers that are not finite: refused as a cost, matrix or quadratic
// coefficient
const char* const kInfinite[] = {"inf", "-Infinity", "1e999", "-1D999"};

std::string dir() {
  const char* d = std::getenv("TMPDIR");
  return std::string(d && *d ? d : "/tmp") + "/beers-file-numbers-" +
         std::to_string(static_cast<long>(::getpid()));
}

void put(const std::string& path, const std::string& text) {
  std::ofstream out(path);
  out << text;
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

bool sameBits(double a, double b) {
  return std::memcmp(&a, &b, sizeof(double)) == 0;
}

// Reads a model file with its log in a file: the status and the log text.
struct Read {
  HighsStatus status = HighsStatus::kError;
  std::string log;
  HighsLp lp;
};

Read readModel(const std::string& d, const std::string& path,
               bool free_format = true) {
  Read r;
  const std::string log = d + "/read.log";
  std::remove(log.c_str());
  {
    Highs highs;
    highs.setOptionValue("log_to_console", false);
    highs.setOptionValue("log_file", log);
    highs.setOptionValue("mps_parser_type_free", free_format);
    r.status = highs.readModel(path);
    if (r.status != HighsStatus::kError) r.lp = highs.getLp();
  }
  r.log = slurp(log);
  return r;
}

void checkGrammar() {
  const unsigned mps = kClassicNumberFortranExponent | kClassicNumberInfinity;
  struct Case {
    const char* text;
    unsigned forms;
    bool number;
  };
  const Case cases[] = {
      {"1.5", 0, true},       {"-1.5", 0, true},      {"+.5e-3", 0, true},
      {".5", 0, true},        {"5.", 0, true},        {"1e10", 0, true},
      {"1E+10", 0, true},     {"007", 0, true},       {"1d3", 0, false},
      {"1d3", mps, true},     {"1.5D+3", mps, true},  {"1.5D+3", 0, false},
      {"inf", 0, false},      {"inf", mps, true},     {"-Infinity", mps, true},
      {"+INF", mps, true},    {"infinit", mps, false}, {"inflow", mps, false},
      {"", mps, false},       {" 1", mps, false},     {"1 ", mps, false},
      {"1e400", 0, true},     {"-0", 0, true},
  };
  for (const Case& c : cases) {
    double value = 0;
    const bool number =
        classicStrictNumber(c.text, std::strlen(c.text), c.forms, value);
    check(number == c.number, std::string("the grammar ") +
                                  (c.number ? "accepts" : "refuses") + " \"" +
                                  c.text + "\" with forms " +
                                  std::to_string(c.forms));
    if (number) {
      std::string lenient = c.text;
      for (char& ch : lenient)
        if (ch == 'd' || ch == 'D') ch = 'E';
      check(sameBits(value, classicStrtod(lenient.c_str(), nullptr)),
            std::string("\"") + c.text +
                "\" has the value of the lenient conversion");
    }
  }
  for (const char* text : kMalformed) {
    double value = 0;
    check(!classicStrictNumber(text, std::strlen(text), mps, value),
          std::string("the MPS grammar refuses \"") + text + "\"");
  }
  // A number is a prefix of the text where the LP reader lexes one
  check(classicNumberLength("2x", 2, kClassicNumberInfinity) == 1,
        "the number of \"2x\" is \"2\"");
  check(classicNumberLength("1e+", 3, kClassicNumberInfinity) == 1,
        "the number of \"1e+\" is \"1\"");
  check(classicNumberLength("0x10", 4, kClassicNumberInfinity) == 1,
        "the number of \"0x10\" is \"0\"");
  check(classicNumberLength("inf]", 4, kClassicNumberInfinity) == 3,
        "the number of \"inf]\" is \"inf\"");
  check(classicNumberLength("nan", 3, kClassicNumberInfinity) == 0,
        "\"nan\" is not a number");
}

// A free MPS model whose numbers sit at the line given in each section.
std::string freeMps(const std::string& cost, const std::string& coef2,
                    const std::string& rhs, const std::string& range,
                    const std::string& bound, const std::string& offset) {
  return "NAME test\n"                       // 1
         "ROWS\n"                            // 2
         " N obj\n"                          // 3
         " L c1\n"                           // 4
         " G c2\n"                           // 5
         "COLUMNS\n"                         // 6
         " x obj " + cost + " c1 2.25\n"     // 7
         " x c2 0.125\n"                     // 8
         " y obj -0.5 c1 " + coef2 + "\n"    // 9
         "RHS\n"                             // 10
         " rhs c1 " + rhs + "\n"             // 11
         " rhs obj " + offset + "\n"         // 12
         "RANGES\n"                          // 13
         " rng c2 " + range + "\n"           // 14
         "BOUNDS\n"                          // 15
         " UP bnd x " + bound + "\n"         // 16
         "ENDATA\n";
}

void checkFreeMps(const std::string& d) {
  const std::string path = d + "/free.mps";
  put(path, freeMps("1.5", "0.25", "3.75", "2", "4.5", "-1"));
  Read good = readModel(d, path);
  check(good.status == HighsStatus::kOk, "the well-formed free MPS file reads");
  struct Site {
    const char* section;
    int line;
  };
  const Site sites[] = {{"COLUMNS", 7}, {"COLUMNS", 9}, {"RHS", 11},
                        {"RHS", 12},    {"RANGES", 14}, {"BOUNDS", 16}};
  for (int site = 0; site < 6; site++) {
    for (const char* bad : kMalformed) {
      // cost, second coefficient, right-hand side, offset, range, bound
      std::string v[6] = {"1.5", "0.25", "3.75", "-1", "2", "4.5"};
      v[site] = bad;
      put(path, freeMps(v[0], v[1], v[2], v[4], v[5], v[3]));
      Read r = readModel(d, path);
      const std::string want = "MPS file line " +
                               std::to_string(sites[site].line) + ", " +
                               sites[site].section +
                               " section: cannot convert \"" + bad +
                               "\" to a number";
      check(r.status == HighsStatus::kError && contains(r.log, want),
            std::string("free MPS refuses \"") + bad + "\" in " +
                sites[site].section + " with \"" + want + "\"");
    }
  }
  // The special forms of the MPS grammar read
  put(path, freeMps("1.5D+3", "1d-1", ".5", "5.", "Infinity", "+.5e-3"));
  Read special = readModel(d, path);
  check(special.status == HighsStatus::kOk,
        "free MPS reads the Fortran exponent, .5, 5., Infinity, +.5e-3");
  if (special.status == HighsStatus::kOk) {
    check(special.lp.col_cost_[0] == 1500 && special.lp.offset_ == -0.0005 &&
              special.lp.col_upper_[0] == kHighsInf &&
              special.lp.row_upper_[0] == 0.5,
          "free MPS gives the values of the special forms");
  }
  put(path, freeMps("1", "1", "+inf", "1", "INF", "-0"));
  Read inf = readModel(d, path);
  check(inf.status != HighsStatus::kError && inf.lp.row_upper_.size() == 2 &&
            inf.lp.row_upper_[0] == kHighsInf &&
            inf.lp.col_upper_[0] == kHighsInf,
        "free MPS reads +inf and INF");
  // A cost, matrix or quadratic coefficient is finite; inf and a number
  // beyond the range of double are refused there
  for (const char* big : kInfinite) {
    put(path, freeMps(big, "0.25", "3.75", "2", "4.5", "-1"));
    Read r = readModel(d, path);
    check(r.status == HighsStatus::kError &&
              contains(r.log, std::string("MPS file line 7, COLUMNS section: \"") +
                                  big + "\" is not a finite number"),
          std::string("free MPS refuses the cost \"") + big + "\"");
    put(path, freeMps("1", big, "3.75", "2", "4.5", "-1"));
    r = readModel(d, path);
    check(r.status == HighsStatus::kError &&
              contains(r.log, std::string("MPS file line 9, COLUMNS section: \"") +
                                  big + "\" is not a finite number"),
          std::string("free MPS refuses the coefficient \"") + big + "\"");
    put(path, "NAME test\nROWS\n N obj\nCOLUMNS\n x obj 1\nQUADOBJ\n x x " +
                  std::string(big) + "\nENDATA\n");
    r = readModel(d, path);
    check(r.status == HighsStatus::kError &&
              contains(r.log, std::string("MPS file line 7, QUADOBJ section: \"") +
                                  big + "\" is not a finite number"),
          std::string("free MPS refuses the quadratic coefficient \"") + big +
              "\"");
  }
  for (const char* big : {"-inf", "1e999"}) {
    put(path, freeMps("1", "1", "3", "1", "4", big));
    Read r = readModel(d, path);
    check(r.status == HighsStatus::kError &&
              contains(r.log, std::string("MPS file line 12, RHS section: \"") +
                                  big + "\" for the objective row is the "
                                        "objective constant and must be finite"),
          std::string("free MPS refuses the objective constant ") + big);
  }
  put(path, freeMps("1", "1", "1e999", "1", "1e999", "0"));
  Read big = readModel(d, path);
  check(big.status != HighsStatus::kError && big.lp.row_upper_.size() == 2 &&
            big.lp.row_upper_[0] == kHighsInf &&
            big.lp.col_upper_[0] == kHighsInf,
        "free MPS reads 1e999 as an infinite right-hand side and bound");
  // The cone parameter of a CSECTION header
  put(path,
      "NAME test\nROWS\n N obj\nCOLUMNS\n x obj 1\nCSECTION k 1,5 PPOW\n"
      " x\nENDATA\n");
  Read cone = readModel(d, path);
  check(cone.status == HighsStatus::kError &&
            contains(cone.log, "MPS file line 6, CSECTION section: cannot "
                               "convert \"1,5\" to a number"),
        "free MPS refuses a malformed cone parameter");
}

void checkFixedMps(const std::string& d) {
  const std::string path = d + "/fixed.mps";
  auto model = [](const std::string& field4, const std::string& line2) {
    return std::string("NAME          test\n"
                       "ROWS\n"
                       " N  obj\n"
                       " L  c1\n"
                       "COLUMNS\n") +
           "    x         obj       " + field4 + "\n" + line2 +
           "RHS\n"
           "    rhs       c1        3.75\n"
           "BOUNDS\n"
           " UP bnd       x         inf\n"
           "ENDATA\n";
  };
  const std::string pair = "    y         obj       -0.5           c1        2\n";
  put(path, model("1.5", pair));
  Read good = readModel(d, path, false);
  check(good.status == HighsStatus::kOk &&
            good.lp.col_cost_.size() == 2 && good.lp.col_cost_[0] == 1.5 &&
            good.lp.col_upper_[0] == kHighsInf,
        "the well-formed fixed MPS file reads, inf as a bound");
  for (const char* bad : kMalformed) {
    put(path, model(bad, pair));
    Read r = readModel(d, path, false);
    const std::string want = std::string("cannot convert \"") + bad + "\"";
    check(r.status == HighsStatus::kError && contains(r.log, want) &&
              contains(r.log, "Fixed-format MPS line \"    x         obj"),
          std::string("fixed MPS refuses \"") + bad + "\" in field 4");
    put(path, model("1", std::string("    y         obj       -0.5           c1        ") + bad + "\n"));
    r = readModel(d, path, false);
    check(r.status == HighsStatus::kError && contains(r.log, want),
          std::string("fixed MPS refuses \"") + bad + "\" in field 6");
  }
  // A value that runs into the column of the second row name
  put(path, model("1", "    y         obj       -0.500000000001c1        2\n"));
  Read glued = readModel(d, path, false);
  check(glued.status == HighsStatus::kError &&
            contains(glued.log, "cannot convert \"-0.500000000001c1\""),
        "fixed MPS refuses a value glued to the next field");
  // A value written right-aligned beyond column 40, or longer than field 4,
  // is the line's one value
  put(path, model("1", "    y         obj                           945\n"));
  Read right = readModel(d, path, false);
  check(right.status == HighsStatus::kOk && right.lp.col_cost_.size() == 2 &&
            right.lp.col_cost_[1] == 945,
        "fixed MPS reads a right-aligned value beyond column 40");
  put(path, model("-0.123456789012345", pair));
  Read longer = readModel(d, path, false);
  check(longer.status == HighsStatus::kOk &&
            longer.lp.col_cost_[0] == -0.123456789012345,
        "fixed MPS reads a value longer than field 4");
  put(path, model("1", "    y         obj       -0.5           c1\n"));
  Read empty = readModel(d, path, false);
  check(empty.status == HighsStatus::kError &&
            contains(empty.log, "no value in field 6"),
        "fixed MPS names an empty field 6");
  put(path, model("1", "    y         obj       -0.5                     2\n"));
  check(readModel(d, path, false).status == HighsStatus::kError,
        "fixed MPS refuses text after field 4 without a name in field 5");
  put(path, model("1.5D+3", "    y         obj       -5d-1          c1        2D0\n"));
  Read fortran = readModel(d, path, false);
  check(fortran.status == HighsStatus::kOk &&
            fortran.lp.col_cost_.size() == 2 &&
            fortran.lp.col_cost_[0] == 1500 && fortran.lp.col_cost_[1] == -0.5,
        "fixed MPS reads a Fortran exponent");
  for (const char* big : kInfinite) {
    put(path, model(big, pair));
    Read r = readModel(d, path, false);
    check(r.status == HighsStatus::kError &&
              contains(r.log, "infinite value in the COLUMNS section"),
          std::string("fixed MPS refuses the cost \"") + big + "\"");
  }
  // Names with spaces: the free reader hands the file to the fixed reader
  const std::string spaces = d + "/spaces.mps";
  put(spaces,
      "NAME        test\nROWS\n N  obj     \n L  c 1     \nCOLUMNS\n"
      "    x         obj       -0.123456789012345\n"
      "    x         c 1       1\nRHS\n    RHS_V     c 1       10\n"
      "BOUNDS\n UP BOUND     x         5\nENDATA\n");
  Read named = readModel(d, spaces);
  check(named.status != HighsStatus::kError && named.lp.num_col_ == 1 &&
            named.lp.col_cost_[0] == -0.123456789012345 &&
            named.lp.row_upper_[0] == 10 && named.lp.col_upper_[0] == 5,
        "a file with spaces in names reads through the fixed reader");
  // A blank line is skipped
  put(path, std::string("NAME          test\nROWS\n N  obj\n L  c1\n\n"
                        "COLUMNS\n    x         obj       1.5\n\n") +
                pair + "RHS\n    rhs       c1        3.75\nENDATA\n");
  Read blank = readModel(d, path, false);
  check(blank.status == HighsStatus::kOk && blank.lp.col_cost_.size() == 2 &&
            blank.lp.col_cost_[0] == 1.5,
        "fixed MPS skips a blank line");
  // A line of 127 characters reads; a longer one is an error
  const std::string field6_127 = "2." + std::string(76, '0');
  put(path, model("1", "    y         obj       -0.5           c1        " +
                           field6_127 + "\n"));
  Read line127 = readModel(d, path, false);
  check(line127.status == HighsStatus::kOk &&
            line127.lp.col_cost_.size() == 2,
        "fixed MPS reads a line of 127 characters");
  put(path, model("1", "    y         obj       -0.5           c1        " +
                           field6_127 + "0\n"));
  Read line128 = readModel(d, path, false);
  check(line128.status == HighsStatus::kError &&
            contains(line128.log, "longer than 127 characters"),
        "fixed MPS refuses a line longer than 127 characters");
  // Text between the fields: a value that starts early, a long name
  put(path, model("1", "    y         obj     12.5\n"));
  Read gap23 = readModel(d, path, false);
  check(gap23.status == HighsStatus::kError &&
            contains(gap23.log, "text in columns 23-24"),
        "fixed MPS refuses a value starting in column 23");
  put(path, model("1", "    y         obj      12.5\n"));
  check(readModel(d, path, false).status == HighsStatus::kError,
        "fixed MPS refuses a value starting in column 24");
  put(path, model("1", "    y         obj       -0.5           c1      12.5\n"));
  Read gap48 = readModel(d, path, false);
  check(gap48.status == HighsStatus::kError &&
            contains(gap48.log, "text in columns 48-49"),
        "fixed MPS refuses a field 6 value starting in column 48");
  put(path, model("1", "    yyyyyyyyyyobj       -0.5\n"));
  check(readModel(d, path, false).status == HighsStatus::kError,
        "fixed MPS refuses a name running into columns 13-14");
  put(path, model("1", " y\tobj\t-0.5\n"));
  Read tab = readModel(d, path, false);
  check(tab.status == HighsStatus::kError &&
            contains(tab.log, "a tab character"),
        "fixed MPS refuses a tab in a data line");
  // A missing value is an error, except for the bounds without one
  put(path, model("1", "    y         obj\n"));
  Read novalue = readModel(d, path, false);
  check(novalue.status == HighsStatus::kError &&
            contains(novalue.log, "no value in field 4"),
        "fixed MPS refuses a COLUMNS line without a value");
  auto bounds = [](const std::string& line) {
    return std::string("NAME          test\nROWS\n N  obj\n L  c1\nCOLUMNS\n"
                       "    x         obj       1              c1        1\n"
                       "RHS\n    rhs       c1        3\nBOUNDS\n") +
           line + "\nENDATA\n";
  };
  for (const char* bad : {" UP bnd       x", " LO bnd       x", " FX bnd       x"}) {
    put(path, bounds(bad));
    Read r = readModel(d, path, false);
    check(r.status == HighsStatus::kError &&
              contains(r.log, "no value in field 4"),
          std::string("fixed MPS refuses the bound \"") + bad + "\" without a value");
  }
  for (const char* good : {" FR bnd       x", " MI bnd       x", " PL bnd       x"}) {
    put(path, bounds(good));
    check(readModel(d, path, false).status != HighsStatus::kError,
          std::string("fixed MPS reads the bound \"") + good + "\"");
  }
  put(path, std::string("NAME          test\nROWS\n N  obj\n L  c1\nCOLUMNS\n"
                        "    x         obj       1              c1        1\n"
                        "RHS\n    rhs       c1        3\n") +
                "    rhs       c1\nENDATA\n");
  check(readModel(d, path, false).status == HighsStatus::kError,
        "fixed MPS refuses an RHS line without a value");
  // The right-hand side of the objective row is the objective constant
  for (const char* big : {"-inf", "1e999"}) {
    put(path, std::string("NAME          test\nROWS\n N  obj\n L  c1\nCOLUMNS\n"
                          "    x         obj       1              c1        1\n"
                          "RHS\n    rhs       obj       ") +
                  big + "\nENDATA\n");
    Read r = readModel(d, path, false);
    check(r.status == HighsStatus::kError &&
              contains(r.log, "objective constant and must be finite"),
          std::string("fixed MPS refuses the objective constant ") + big);
  }
}

void checkLp(const std::string& d) {
  const std::string path = d + "/model.lp";
  auto model = [](const std::string& coef, const std::string& bound) {
    return "Minimize\n"                                // 1
           " obj: " + coef + " x + inflow + nancy\n"   // 2
           "Subject To\n"                              // 3
           " c1: 2x + inflow + nancy <= 3.75\n"        // 4
           "Bounds\n"                                  // 5
           " -infinity <= x <= " + bound + "\n"        // 6
           " inflow <= 2\n"                            // 7
           " nancy <= 3\n"                             // 8
           "End\n";
  };
  put(path, model("1.5", "inf"));
  Read good = readModel(d, path);
  check(good.status == HighsStatus::kOk && good.lp.num_col_ == 3,
        "the well-formed LP file reads, with inflow and nancy as names");
  if (good.status == HighsStatus::kOk && good.lp.num_col_ == 3) {
    check(good.lp.col_cost_[0] == 1.5 && good.lp.col_lower_[0] == -kHighsInf &&
              good.lp.col_upper_[0] == kHighsInf &&
              good.lp.col_upper_[1] == 2 && good.lp.col_upper_[2] == 3,
          "the LP file gives its numbers");
  }
  const char* const bad_lp[] = {"1,5", "1.5.2", "5..", "1,000"};
  for (const char* bad : bad_lp) {
    put(path, model(bad, "4"));
    Read r = readModel(d, path);
    const std::string want =
        std::string("LP file line 2: cannot convert \"") + bad + "\"";
    check(r.status == HighsStatus::kError && contains(r.log, want),
          std::string("LP refuses \"") + bad + "\" with \"" + want + "\"");
    put(path, model("1", bad));
    r = readModel(d, path);
    check(r.status == HighsStatus::kError &&
              contains(r.log, std::string("LP file line 6: cannot convert \"") +
                                  bad),
          std::string("LP refuses \"") + bad + "\" as a bound");
  }
  put(path, model("1", "nan"));
  check(readModel(d, path).status == HighsStatus::kError,
        "LP refuses nan as a bound");
  for (const char* big : {"inf", "infinity", "1e999"}) {
    put(path, model(big, "4"));
    Read r = readModel(d, path);
    check(r.status == HighsStatus::kError &&
              contains(r.log, "LP file line 2: infinite coefficient of \"x\""),
          std::string("LP refuses the coefficient ") + big);
  }
  put(path, model("1", "1e999"));
  Read big = readModel(d, path);
  check(big.status != HighsStatus::kError && big.lp.num_col_ == 3 &&
            big.lp.col_upper_[0] == kHighsInf,
        "LP reads 1e999 as an infinite bound");
}

void checkSolutionFile(const std::string& d) {
  const std::string model = d + "/sol.mps";
  put(model, freeMps("1", "1", "3", "2", "4", "0"));
  const std::string sol = d + "/model.sol";
  Highs highs;
  highs.setOptionValue("output_flag", false);
  check(highs.readModel(model) == HighsStatus::kOk, "the solution test model reads");
  highs.run();
  check(highs.writeSolution(sol) == HighsStatus::kOk, "the solution is written");
  check(highs.readSolution(sol) == HighsStatus::kOk, "the written solution reads");
  const std::string text = slurp(sol);
  // The first column value line: "x <value>"
  const size_t at = text.find("\nx ");
  check(at != std::string::npos, "the solution file has a line of x");
  if (at == std::string::npos) return;
  const size_t end = text.find('\n', at + 1);
  for (const char* bad : {"1,5", "1.5abc", "nan"}) {
    put(sol, text.substr(0, at) + "\nx " + bad + text.substr(end));
    check(highs.readSolution(sol) == HighsStatus::kError,
          std::string("the solution file reader refuses \"") + bad + "\"");
  }
}

void checkAux(const std::string& d) {
  const std::string path = d + "/test.aux";
  auto aux = [](const std::string& coef) {
    return "@NUMVARS\n1\n@NUMCONSTRS\n1\n@VARSBEGIN\ny " + coef +
           "\n@VARSEND\n@CONSTRSBEGIN\nc1\n@CONSTRSEND\n@NAME\ntest\n"
           "@MPS\ntest.mps\n";
  };
  auto parse = [&](const std::string& coef, std::string& message) {
    put(path, aux(coef));
    int n = -1, m = -1, os = 0;
    std::vector<std::string> vars, rows;
    std::vector<double> lo;
    try {
      beers::util::AUXFileParser::parse_aux_file(path, n, m, vars, rows, lo, os);
      return lo.size() == 1 ? lo[0] : std::nan("");
    } catch (const std::exception& e) {
      message = e.what();
      return std::nan("");
    }
  };
  std::string message;
  check(parse("-0.5", message) == -0.5 && parse("+.5e-3", message) == 0.0005 &&
            parse("5.", message) == 5,
        "the .aux parser reads -0.5, +.5e-3 and 5.");
  for (const char* bad : kMalformed) {
    message.clear();
    const double v = parse(bad, message);
    check(std::isnan(v) && contains(message, std::string("'") + bad + "'"),
          std::string("the .aux parser refuses \"") + bad + "\": " + message);
  }
  message.clear();
  parse("inf", message);
  check(contains(message, "Invalid objective coefficient"),
        "the .aux parser refuses inf");
  message.clear();
  parse("1.0xyz", message);
  check(contains(message, "Trailing characters in objective coefficient"),
        "the .aux parser names trailing characters");
}

void checkOptionText() {
  Highs highs;
  highs.setOptionValue("output_flag", false);
  for (const char* bad : kMalformed)
    check(highs.setOptionValue("objective_bound", std::string(bad)) ==
              HighsStatus::kError,
          std::string("double option text refuses \"") + bad + "\"");
  for (const char* bad : {"12e", "e12", "1d2", "5-3", "1.5 x"})
    check(highs.setOptionValue("objective_bound", std::string(bad)) ==
              HighsStatus::kError,
          std::string("double option text refuses \"") + bad + "\"");
  struct Good {
    const char* name;
    const char* text;
    double value;
  };
  const Good good[] = {{"primal_feasibility_tolerance", "1e-6", 1e-6},
                       {"objective_bound", "1.5E+3", 1500},
                       {"objective_bound", "-2.5e10", -2.5e10},
                       {"objective_bound", ".5e3", 500},
                       {"objective_bound", " -infinity ", -kHighsInf},
                       {"objective_bound", "Inf", kHighsInf},
                       {"time_limit", "inf", kHighsInf},
                       {"time_limit", "infinity", kHighsInf},
                       {"time_limit", "+INF", kHighsInf}};
  for (const Good& g : good) {
    double value = 0;
    const bool ok =
        highs.setOptionValue(g.name, std::string(g.text)) == HighsStatus::kOk &&
        highs.getOptionValue(g.name, value) == HighsStatus::kOk &&
        value == g.value;
    check(ok, std::string("double option text takes ") + g.name + "=\"" +
                  g.text + "\"");
  }
  check(highs.setOptionValue("time_limit", std::string("nan")) ==
            HighsStatus::kError,
        "double option text refuses time_limit=nan");
  check(highs.setOptionValue("simplex_iteration_limit", std::string("")) ==
                HighsStatus::kError &&
            highs.setOptionValue("simplex_iteration_limit",
                                 std::string("-")) == HighsStatus::kError,
        "integer option text refuses an empty value and a lone sign");
  for (const char* bad : {"4294967296", "-9999999999", "3.0", "1e3", "0x10",
                          "1_000", "--1", "1 0"})
    check(highs.setOptionValue("random_seed", std::string(bad)) ==
              HighsStatus::kError,
          std::string("integer option text refuses \"") + bad + "\"");
  HighsInt seed = 0;
  check(highs.setOptionValue("random_seed", std::string("+42")) ==
                HighsStatus::kOk &&
            highs.getOptionValue("random_seed", seed) == HighsStatus::kOk &&
            seed == 42,
        "integer option text takes +42");
}

}  // namespace

int main() {
  const std::string d = dir();
  std::system(("mkdir -p '" + d + "'").c_str());
  checkGrammar();
  checkFreeMps(d);
  checkFixedMps(d);
  checkLp(d);
  checkSolutionFile(d);
  checkAux(d);
  checkOptionText();
  std::system(("rm -rf '" + d + "'").c_str());
  return beers_test::failures ? 1 : 0;
}
