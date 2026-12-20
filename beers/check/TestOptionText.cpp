// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Option text with a number, set through setOptionValue(name, text), is
// parsed with the classic "C" locale whatever locale the program sets.
//   beers-test-option-text classic: in the classic locale every text gives
//     the status and the value of the reference below: the text without
//     its surrounding spaces is accepted only if it is, as a whole, a
//     decimal number with an optional sign and exponent (1e-6, 1.5E+3,
//     -2.5e10, .5e3) or inf or infinity in any case with an optional sign,
//     and then has the value atof gives; 12e, e12, 1.5.2, 1,5, nan and
//     trailing characters are refused.
//   beers-test-option-text comma: under a comma-decimal C locale (a named
//     one, de_DE or fr_FR) "0.5" is 0.5 (atof reads 0 there), for the
//     options object and for a solver object, every text of the table
//     gives its classic-locale result, and integer text is read as
//     before.  Exit 77 (skipped) when no comma-decimal C locale is
//     installed.

#include <cctype>
#include <clocale>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <locale>
#include <stdexcept>
#include <string>
#include <vector>

#include <beers/core/solver.h>
#include <beers/lp_data/Highs.h>

#include "TestUtil.hpp"

using beers_test::check;
using Options = beers::core::Solver::Options;

namespace {

struct Parsed {
  bool accepted;
  double value;
};

// Whether text is a decimal number: [+|-] (digits [. [digits]] | . digits)
// [(e|E) [+|-] digits], nothing before or after it.
bool isDecimalNumber(const std::string& text) {
  size_t pos = 0;
  auto digits = [&]() {
    const size_t start = pos;
    while (pos < text.size() && std::isdigit(static_cast<unsigned char>(text[pos])))
      pos++;
    return pos - start;
  };
  if (pos < text.size() && (text[pos] == '+' || text[pos] == '-')) pos++;
  size_t mantissa = digits();
  if (pos < text.size() && text[pos] == '.') {
    pos++;
    mantissa += digits();
  }
  if (mantissa == 0) return false;
  if (pos < text.size() && (text[pos] == 'e' || text[pos] == 'E')) {
    pos++;
    if (pos < text.size() && (text[pos] == '+' || text[pos] == '-')) pos++;
    if (digits() == 0) return false;
  }
  return pos == text.size();
}

// The text parser of a double option, in the C locale in force.
Parsed referenceParse(std::string text) {
  const auto first = text.find_first_not_of(' ');
  text = first == std::string::npos
             ? std::string()
             : text.substr(first, text.find_last_not_of(' ') - first + 1);
  std::string lower = text;
  for (char& c : lower)
    c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  if (lower == "inf" || lower == "+inf" || lower == "infinity" ||
      lower == "+infinity")
    return {true, kHighsInf};
  if (lower == "-inf" || lower == "-infinity") return {true, -kHighsInf};
  if (!isDecimalNumber(text)) return {false, 0.0};
  return {true, std::atof(text.c_str())};
}

bool sameDouble(double a, double b) {
  return std::memcmp(&a, &b, sizeof a) == 0;
}

// objective_bound admits every double from -inf to inf, so the record's
// range refuses nothing the parser accepts.
Parsed optionsParse(const std::string& text) {
  Options options;
  const bool ok =
      options.setOptionValue("objective_bound", text) == HighsStatus::kOk;
  return {ok, ok ? options.objective_bound : 0.0};
}

const char* const kNumberTexts[] = {
    "0.5", ".5", "5.", "1e-9", "1E+3", "+3", "-0", "inf", "-inf", "+inf",
    "INF", "Infinity", "nan", "-nan", " 0.5", "0.5 ", "  -2.25  ", "0,5",
    "0x10", "1_000", "", "   ", "1e", "1e+", "e5", ".", "+", "-", "1.2.3",
    "5-3", "+-3", "--1", "1e5e3",
    "123456789012345678901234567890123456789012345678901234567890",
    "0.000000000000000000000000000000000000000000000000000000000000001",
    "0.30000000000000004", "0.1000000000000000055511151231257827",
    "1.7976931348623157e308", "1e309", "-1e309", "2.2250738585072014e-308",
    "4.9406564584124654e-324", "1e-320", "1e-400", "-1e-400",
    "9007199254740993", "1e22", "123456.789e-3", "1e-6", "1.5E+3",
    "-2.5e10", ".5e3", "-INFINITY", "+Inf", "12e", "e12", "1.5.2", "1,5",
    "1.5abc", "1d2", "infinit", "infx", "NaN"};

}  // namespace

namespace {

void classicTable() {
  for (const char* text : kNumberTexts) {
    const Parsed want = referenceParse(text);
    const Parsed got = optionsParse(text);
    check(want.accepted == got.accepted &&
              (!want.accepted || sameDouble(want.value, got.value)),
          std::string("classic locale, text '") + text + "': " +
              (want.accepted ? "accepted" : "refused") + " with atof");
  }
}

// The name of an installed comma-decimal C locale, set as the C locale and
// the global C++ locale, or "" when none is installed.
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

int commaLocale() {
  std::setlocale(LC_ALL, "C");
  const std::string named = setCommaLocale();
  if (named.empty()) {
    std::printf("skipped: no comma-decimal C locale (de_DE, fr_FR) is "
                "installed\n");
    return 77;
  }
  std::printf("comma-decimal C locale %s (atof(\"0.5\") = %g)\n",
              named.c_str(), std::atof("0.5"));
  {
    Options options;
    check(options.setOptionValue("mip_rel_gap", "0.5") == HighsStatus::kOk &&
              options.mip_rel_gap == 0.5,
          "mip_rel_gap=0.5 is 0.5 under the comma-decimal locale");
    check(options.setOptionValue("time_limit", " 1.25e2 ") ==
                  HighsStatus::kOk &&
              options.time_limit == 125.0,
          "time_limit=1.25e2 is 125 under the comma-decimal locale");
    check(options.setOptionValue("mip_rel_gap", "0,5") == HighsStatus::kError &&
              options.mip_rel_gap == 0.5,
          "a decimal comma is refused under the comma-decimal locale");
    check(options.setOptionValue("random_seed", "+42") == HighsStatus::kOk &&
              options.random_seed == 42,
          "integer text under the comma-decimal locale");
    check(beers::core::Solver::usage_error(options).find("mip_rel_gap=0,5") !=
              std::string::npos,
          "the refused text is named as written");
    Highs highs;
    highs.setOptionValue("output_flag", false);
    check(highs.setOptionValue("mip_rel_gap", std::string("0.25")) ==
                  HighsStatus::kOk &&
              highs.getOptions().mip_rel_gap == 0.25,
          "a solver object reads 0.25 under the comma-decimal locale");
  }
  for (const char* text : kNumberTexts) {
    const Parsed got = optionsParse(text);
    std::setlocale(LC_ALL, "C");
    const Parsed want = referenceParse(text);
    std::setlocale(LC_ALL, named.c_str());
    check(want.accepted == got.accepted &&
              (!want.accepted || sameDouble(want.value, got.value)),
          std::string("comma-decimal locale, text '") + text +
              "': the classic-locale result");
  }
  std::locale::global(std::locale::classic());
  std::setlocale(LC_ALL, "C");
  return beers_test::failures ? 1 : 0;
}

}  // namespace

int main(int argc, char** argv) {
  const std::string mode = argc > 1 ? argv[1] : "";
  if (mode == "classic") {
    std::setlocale(LC_ALL, "C");
    classicTable();
    return beers_test::failures ? 1 : 0;
  }
  if (mode == "comma") return commaLocale();
  std::fprintf(stderr, "usage: %s classic|comma\n", argv[0]);
  return 2;
}
