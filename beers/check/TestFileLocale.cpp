// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The numbers of model, solution and auxiliary files are read and written
// in the classic "C" locale, whatever locale the program sets.
//   beers-test-file-locale classic: in the classic locale, the free and the
//     fixed MPS file, the LP file, the solution file and the auxiliary file
//     give the numbers they spell, a written MPS file, LP file and solution
//     file read back with the same numbers, a numeric BEERS_* value takes a
//     decimal point, and a bilevel solve through the library reads its
//     instance and writes its solution dump (BEERS_WRITE_SOL).
//   beers-test-file-locale comma: the same under a comma-decimal C locale (a
//     named one, de_DE or fr_FR, set as the C locale and the global C++
//     locale): every number read equals the classic-locale read, and the
//     written files print decimal points and read back in the classic
//     locale.  Exit 77 (skipped) when no comma-decimal C locale is
//     installed.

#include <clocale>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <unistd.h>

#include <beers/core/kkt_reformulation.h>
#include <beers/core/solver.h>
#include <beers/data/aux_file_parser.h>
#include <beers/lp_data/Highs.h>
#include <beers/util/env_flag.hpp>

#include "TestUtil.hpp"

using beers_test::check;

namespace {

const char* const kFreeMps =
    "NAME test\n"
    "ROWS\n"
    " N obj\n"
    " L c1\n"
    " G c2\n"
    "COLUMNS\n"
    " x obj 1.5 c1 2.25\n"
    " x c2 0.125\n"
    " y obj -0.5 c1 1.75e-1\n"
    " y c2 -2.5\n"
    "RHS\n"
    " rhs c1 3.75 c2 -1.25\n"
    "BOUNDS\n"
    " UP bnd x 4.5\n"
    " LO bnd y -2.5\n"
    " UP bnd y 6.0625\n"
    "ENDATA\n";

// The same model in fixed format: fields at columns 2, 5, 15, 25, 40, 50.
const char* const kFixedMps =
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
    "BOUNDS\n"
    " UP bnd       x         4.5\n"
    " LO bnd       y         -2.5\n"
    " UP bnd       y         6.0625\n"
    "ENDATA\n";

const char* const kLp =
    "Minimize\n"
    " obj: 1.5 x - 0.5 y\n"
    "Subject To\n"
    " c1: 2.25 x + 0.175 y <= 3.75\n"
    " c2: 0.125 x - 2.5 y >= -1.25\n"
    "Bounds\n"
    " 0 <= x <= 4.5\n"
    " -2.5 <= y <= 6.0625\n"
    "End\n";

const char* const kAux =
    "@NUMVARS\n"
    "1\n"
    "@NUMCONSTRS\n"
    "1\n"
    "@VARSBEGIN\n"
    "y -0.5\n"
    "@VARSEND\n"
    "@CONSTRSBEGIN\n"
    "c2\n"
    "@CONSTRSEND\n"
    "@NAME\n"
    "test\n"
    "@MPS\n"
    "test.mps\n";

std::string dir() {
  const char* d = std::getenv("TMPDIR");
  return std::string(d && *d ? d : "/tmp") + "/beers-file-locale-" +
         std::to_string(static_cast<long>(::getpid()));
}

void put(const std::string& path, const char* text) {
  std::ofstream out(path);
  out << text;
}

std::string slurp(const std::string& path) {
  std::ifstream in(path);
  std::stringstream s;
  s << in.rdbuf();
  return s.str();
}

// Every number of a read model, in a fixed order.
std::vector<double> numbers(const HighsLp& lp) {
  std::vector<double> v;
  for (double x : lp.col_cost_) v.push_back(x);
  for (double x : lp.col_lower_) v.push_back(x);
  for (double x : lp.col_upper_) v.push_back(x);
  for (double x : lp.row_lower_) v.push_back(x);
  for (double x : lp.row_upper_) v.push_back(x);
  HighsLp copy = lp;
  copy.ensureColwise();
  for (double x : copy.a_matrix_.value_) v.push_back(x);
  return v;
}

bool same(const std::vector<double>& a, const std::vector<double>& b) {
  return a.size() == b.size() &&
         (a.empty() || std::memcmp(a.data(), b.data(),
                                   a.size() * sizeof(double)) == 0);
}

const std::vector<double> kWant = {1.5,  -0.5, 0,    -2.5, 4.5,   6.0625,
                                   -kHighsInf, -1.25, 3.75, kHighsInf,
                                   2.25, 0.125, 0.175, -2.5};

std::vector<double> readModel(const std::string& path, bool free_format,
                              bool& ok) {
  Highs highs;
  highs.setOptionValue("output_flag", false);
  highs.setOptionValue("mps_parser_type_free", free_format);
  ok = highs.readModel(path) == HighsStatus::kOk;
  return ok ? numbers(highs.getLp()) : std::vector<double>();
}

struct AuxRead {
  int n = -1, m = -1;
  std::vector<double> lo;
  bool ok = false;
};

AuxRead readAux(const std::string& path) {
  AuxRead r;
  std::vector<std::string> vars, rows;
  int os = 0;
  try {
    beers::util::AUXFileParser::parse_aux_file(path, r.n, r.m, vars, rows,
                                               r.lo, os);
    r.ok = true;
  } catch (const std::exception& e) {
    std::printf("aux file: %s\n", e.what());
  }
  return r;
}

// A bilevel solve through the library on test.mps and test.aux, with its
// solution dump (BEERS_WRITE_SOL): status, objective and the dump's text.
struct BilevelRun {
  int status = -1;
  double objective = 0;
  std::string dump;
};

BilevelRun solveBilevel(const std::string& d, const std::string& label) {
  BilevelRun r;
  const std::string dump = d + "/" + label + "-kkt.sol";
  ::setenv("BEERS_WRITE_SOL", dump.c_str(), 1);
  try {
    beers::core::KktReformulation problem(d + "/test.mps", d + "/test.aux",
                                          beers::core::RelaxationMode::LP_LP);
    beers::core::Solver solver(problem);
    beers::core::Solver::Options options;
    beers_test::set_option(options, "time_limit", 30.0);
    solver.solve(options);
    r.status = static_cast<int>(solver.status());
    r.objective = solver.incumbent();
  } catch (const std::exception& e) {
    std::printf("%s: the bilevel solve threw: %s\n", label.c_str(), e.what());
  }
  ::unsetenv("BEERS_WRITE_SOL");
  r.dump = slurp(dump);
  return r;
}

// Reads every input file and writes and rereads every output file in the
// locale in force; `label` names the locale in the messages.  `reads`
// receives every number read, `texts` the text of every file written.
void readAndWrite(const std::string& d, const std::string& label,
                  std::vector<std::vector<double>>& reads,
                  std::vector<std::string>& texts) {
  bool ok = false;
  for (const auto& f : {std::make_pair("free.mps", true),
                        std::make_pair("fixed.mps", false),
                        std::make_pair("model.lp", true)}) {
    const std::vector<double> v = readModel(d + "/" + f.first, f.second, ok);
    check(ok && same(v, kWant),
          label + ": " + f.first + " gives the numbers it spells");
    reads.push_back(v);
  }
  const AuxRead aux = readAux(d + "/test.aux");
  check(aux.ok && aux.n == 1 && aux.m == 1 && aux.lo.size() == 1 &&
            aux.lo[0] == -0.5,
        label + ": the auxiliary file gives -0.5");
  reads.push_back(aux.lo);

  // Writers: the model written as MPS and LP and its optimal solution
  // (x = 0, y = 0.5) as a solution file.
  Highs highs;
  highs.setOptionValue("output_flag", false);
  check(highs.readModel(d + "/free.mps") == HighsStatus::kOk &&
            highs.run() == HighsStatus::kOk &&
            highs.getModelStatus() == HighsModelStatus::kOptimal,
        label + ": read and solve the model to write");
  for (const char* name : {"out.mps", "out.lp"}) {
    const std::string path = d + "/" + label + "-" + name;
    check(highs.writeModel(path) == HighsStatus::kOk,
          label + ": write " + name);
    const std::string text = slurp(path);
    texts.push_back(text);
    check(text.find("1,5") == std::string::npos &&
              text.find("2,25") == std::string::npos &&
              text.find("1.5") != std::string::npos,
          label + ": " + name + " prints decimal points");
    reads.push_back(readModel(path, true, ok));
    check(ok && same(reads.back(), kWant),
          label + ": " + name + " reads back with the same numbers");
  }
  const std::string sol = d + "/" + label + "-out.sol";
  check(highs.writeSolution(sol, kSolutionStyleRaw) == HighsStatus::kOk,
        label + ": write the solution file");
  const std::string text = slurp(sol);
  texts.push_back(text);
  check(text.find("0,5") == std::string::npos &&
            text.find("0.5") != std::string::npos,
        label + ": the solution file prints decimal points");
  Highs back;
  back.setOptionValue("output_flag", false);
  check(back.readModel(d + "/free.mps") == HighsStatus::kOk &&
            back.readSolution(sol, kSolutionStyleRaw) == HighsStatus::kOk,
        label + ": read the solution file");
  const std::vector<double>& x = back.getSolution().col_value;
  check(x.size() == 2 && x[0] == 0.0 && x[1] == 0.5,
        label + ": the solution file gives 0 and 0.5");
  reads.push_back(x);

  // A numeric BEERS_* value.
  double env = 0;
  check(beers::util::beers_env_parse_number("0.25", env) && env == 0.25 &&
            !beers::util::beers_env_parse_number("0,25", env),
        label + ": a numeric environment value takes a decimal point");
  reads.push_back({env});

  // The instance through the library, and the solution dump.
  const BilevelRun run = solveBilevel(d, label);
  check(run.status >= 0 && !run.dump.empty() &&
            run.dump.find(',') == std::string::npos,
        label + ": the bilevel solve ran and its dump prints decimal points");
  texts.push_back(run.dump);
  reads.push_back({double(run.status), run.objective});
}

std::string setCommaLocale() {
  for (const char* name : {"de_DE.UTF-8", "de_DE.utf8", "de_DE", "fr_FR.UTF-8",
                           "fr_FR.utf8", "fr_FR"}) {
    if (std::setlocale(LC_ALL, name) != nullptr &&
        std::strcmp(std::localeconv()->decimal_point, ",") == 0) {
      try {
        std::locale::global(std::locale(name));
      } catch (const std::runtime_error&) {
      }
      std::setlocale(LC_ALL, name);
      return name;
    }
    std::setlocale(LC_ALL, "C");
  }
  return "";
}

}  // namespace

int main(int argc, char** argv) {
  const std::string mode = argc > 1 ? argv[1] : "";
  if (mode != "classic" && mode != "comma") {
    std::fprintf(stderr, "usage: %s classic|comma\n", argv[0]);
    return 2;
  }
  std::setlocale(LC_ALL, "C");
  const std::string d = dir();
  std::system(("mkdir -p '" + d + "'").c_str());
  put(d + "/free.mps", kFreeMps);
  put(d + "/fixed.mps", kFixedMps);
  put(d + "/model.lp", kLp);
  put(d + "/test.aux", kAux);
  put(d + "/test.mps", kFreeMps);

  std::vector<std::vector<double>> classic;
  std::vector<std::string> classic_texts;
  readAndWrite(d, "classic", classic, classic_texts);
  int code = 0;
  if (mode == "comma") {
    const std::string named = setCommaLocale();
    if (named.empty()) {
      std::printf("skipped: no comma-decimal C locale (de_DE, fr_FR) is "
                  "installed\n");
      code = 77;
    } else {
      std::printf("comma-decimal C locale %s (atof(\"1.5\") = %g)\n",
                  named.c_str(), std::atof("1.5"));
      std::vector<std::vector<double>> comma;
      std::vector<std::string> comma_texts;
      readAndWrite(d, "comma", comma, comma_texts);
      check(comma_texts == classic_texts,
            "the files written under the comma-decimal locale equal the "
            "classic-locale files");
      check(comma.size() == classic.size(),
            "the same number of reads in both locales");
      for (size_t i = 0; i < comma.size() && i < classic.size(); ++i)
        check(same(comma[i], classic[i]),
              "read " + std::to_string(i) +
                  " under the comma-decimal locale equals the classic read");
      std::locale::global(std::locale::classic());
      std::setlocale(LC_ALL, "C");
    }
  }
  std::system(("rm -rf '" + d + "'").c_str());
  if (code == 77 && beers_test::failures == 0) return 77;
  return beers_test::failures ? 1 : 0;
}
