// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The settings history of the options object (BeersOptions::setOptionValue,
// settings()) and how a bilevel solve reads it (beers::core::Solver):
//   * every accepted setting is appended in order with its value and
//     source, and writes the option; a typed number is kept and replayed
//     exactly (17 significant digits, a denormal, -0, inf), also under a
//     comma-decimal locale;
//   * a refused setting (unknown name, value out of range, NaN) writes
//     nothing, is remembered, and the solve refuses the object, naming
//     every refused setting as the command line does;
//   * a log_file setting is recorded, not opened;
//   * copies share the history until one appends;
//   * an option written directly (the field) is a usage error that names
//     it, its value and setOptionValue;
//   * the source of a setting changes how the banner lists it, not the
//     value the solve resolves.

#include <clocale>
#include <cmath>
#include <cstdio>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string>

#include <beers/core/solver.h>
#include <beers/util/log_layout.hpp>

#include "TestUtil.hpp"

using beers_test::check;
using Options = beers::core::Solver::Options;

// A decimal comma and digit groups of three.
struct CommaPunct : std::numpunct<char> {
  char do_decimal_point() const override { return ','; }
  char do_thousands_sep() const override { return '.'; }
  std::string do_grouping() const override { return "\3"; }
};

static std::string banner(const Options& options) {
  std::ostringstream out;
  beers::util::set_log_stream(&out);
  beers::core::Solver::print_config_banner(options,
                                           beers::core::RelaxationMode::LP_LP);
  beers::util::set_log_stream(&std::cout);
  return out.str();
}

int main() {
  Options options;
  check(options.settings().empty(), "a new object has no settings");

  check(options.setOptionValue("time_limit", 60.0) == HighsStatus::kOk &&
            options.time_limit == 60.0,
        "a double setting is written");
  check(options.setOptionValue("threads", HighsInt(2),
                               OptionSource::kDedicated) == HighsStatus::kOk,
        "an integer setting from a dedicated setter");
  check(options.setOptionValue("bilevel_lambda_probing", "off",
                               OptionSource::kPreset) == HighsStatus::kOk,
        "a preset's setting");
  check(options.setOptionValue("bilevel_verbose", true) == HighsStatus::kOk,
        "a bool setting");
  check(options.setOptionValue("mip_rel_gap", 0.1) == HighsStatus::kOk,
        "a fractional setting");
  check(options.setOptionValue("bilevel_max_tree_memory", kHighsInf) ==
            HighsStatus::kOk,
        "an infinite setting");
  const auto& s = options.settings();
  check(s.size() == 6, "six settings in the history");
  if (s.size() == 6) {
    check(s[0].name == "time_limit" && s[0].value == "60" &&
              s[0].source == OptionSource::kExplicit,
          "the first setting, explicit, as 60");
    check(s[1].name == "threads" && s[1].value == "2" &&
              s[1].source == OptionSource::kDedicated,
          "the second setting, dedicated, as 2");
    check(s[2].value == "off" && s[2].source == OptionSource::kPreset,
          "the preset's setting as written");
    check(s[3].value == "true", "a bool as true");
    check(s[4].value == "0.1", "a fraction in its shortest exact form");
    check(s[5].value == "inf", "infinity as inf");
  }

  check(beers::core::Solver::usage_error(options).empty(),
        "accepted settings are no usage error");

  // Refused settings write nothing and are remembered; the solve refuses
  // the object and names every one of them.
  {
    Options refused = options;
    check(refused.setOptionValue("no_such_option", "1") == HighsStatus::kError,
          "an unknown name is refused");
    check(refused.setOptionValue("threads", HighsInt(-1)) ==
              HighsStatus::kError,
          "a value out of range is refused");
    check(refused.setOptionValue("bilevel_lambda_probing", "maybe") ==
              HighsStatus::kError,
          "a bad bool is refused");
    check(refused.setOptionValue("time_limit",
                                 std::numeric_limits<double>::quiet_NaN()) ==
                  HighsStatus::kError &&
              refused.time_limit == 60.0,
          "a NaN is refused and writes nothing");
    // The mip_ spelling, composed: the rename map rewrites the whole token.
    const std::string old_spelling = std::string("mip_") + "max_tree_memory";
    check(refused.setOptionValue(old_spelling, 5.0) == HighsStatus::kError,
          "a mip_ spelling is refused");
    check(refused.settings().size() == 6 && refused.threads == 2,
          "a refused setting appends nothing and writes nothing");
    const auto& r = refused.refusedSettings();
    check(r.size() == 5 && r[0].name == "no_such_option" &&
              r[0].value == "1" && r[1].value == "-1" &&
              r[3].name == "time_limit" && r[3].value == "nan" &&
              !r[3].reason.empty(),
          "the refused settings are remembered with value and reason");
    const std::string error = beers::core::Solver::usage_error(refused);
    check(error.find("Error: option: unknown option name or invalid value in "
                     "'no_such_option=1'.\n") == 0,
          "the first refused setting, in the command line's wording: " +
              error);
    check(error.find("'threads=-1'") != std::string::npos &&
              error.find("'bilevel_lambda_probing=maybe'") !=
                  std::string::npos &&
              error.find("'time_limit=nan'") != std::string::npos &&
              error.find("use bilevel_max_tree_memory") != std::string::npos,
          "every refused setting is named: " + error);
    check(beers::core::Solver::usage_error(options).empty(),
          "the object copied before the refusals has none");
  }

  // An integer for a double option converts exactly; a double for an
  // integer option is refused.
  {
    Options whole, fractional;
    check(whole.setOptionValue("time_limit", 60) == HighsStatus::kOk &&
              whole.time_limit == 60.0,
          "an integer for a double option is accepted as 60");
    check(fractional.setOptionValue("time_limit", 60.0) == HighsStatus::kOk,
          "the same limit as a double");
    check(beers::core::Solver::usage_error(whole).empty(),
          "the replayed integer gives the same value");
    check(banner(whole) == banner(fractional),
          "60 and 60.0 resolve to the same time limit");
    Options refused;
    check(refused.setOptionValue("threads", 2.0) == HighsStatus::kError,
          "a double for an integer option is refused");
  }

  // Typed numbers are kept and replayed exactly: a 17-digit value, a
  // denormal, -0 and inf.
  {
    Options exact;
    const double seventeen = 0.1 + 0.2;  // 0.30000000000000004
    const double denormal = std::numeric_limits<double>::denorm_min();
    check(exact.setOptionValue("mip_rel_gap", seventeen) == HighsStatus::kOk &&
              exact.setOptionValue("objective_bound", denormal) ==
                  HighsStatus::kOk &&
              exact.setOptionValue("objective_target", -0.0) ==
                  HighsStatus::kOk &&
              exact.setOptionValue("bilevel_max_tree_memory", kHighsInf) ==
                  HighsStatus::kOk,
          "the exact values are accepted");
    check(exact.mip_rel_gap == seventeen && exact.objective_bound == denormal &&
              std::signbit(exact.objective_target) &&
              exact.bilevel_max_tree_memory == kHighsInf,
          "the exact values are written");
    const auto& e = exact.settings();
    check(e.size() == 4 && e[0].value == "0.30000000000000004" &&
              e[0].double_value == seventeen && e[1].double_value == denormal &&
              std::signbit(e[2].double_value) && e[3].value == "inf",
          "the history keeps the exact values");
    check(beers::core::Solver::usage_error(exact).empty(),
          "the replayed history gives the exact values");

    // A comma-decimal locale in the program: the numbers are not affected.
    bool comma = false;
    for (const char* name : {"de_DE.UTF-8", "de_DE.utf8", "de_DE", "fr_FR.UTF-8",
                             "fr_FR.utf8", "fr_FR"}) {
      try {
        std::locale::global(std::locale(name));
        comma = std::use_facet<std::numpunct<char>>(std::locale())
                        .decimal_point() == ',';
      } catch (const std::runtime_error&) {
        comma = false;
      }
      if (comma) break;
    }
    if (!comma) {
      // No named one installed: a comma decimal point and digit grouping
      // in the global C++ locale (the C locale stays "C").
      std::printf("no comma-decimal locale is installed: the C++ locale "
                  "gets a comma decimal point\n");
      std::locale::global(std::locale(std::locale::classic(), new CommaPunct));
    }
    {
      Options local;
      check(local.setOptionValue("time_limit", 2.5) == HighsStatus::kOk &&
                local.setOptionValue("mip_rel_gap", seventeen) ==
                    HighsStatus::kOk &&
                local.setOptionValue("objective_bound", denormal) ==
                    HighsStatus::kOk &&
                local.setOptionValue("objective_target", -0.0) ==
                    HighsStatus::kOk &&
                local.setOptionValue("bilevel_max_tree_memory", 1536.0) ==
                    HighsStatus::kOk,
            "the values are accepted under a comma-decimal locale");
      const auto& l = local.settings();
      check(l.size() == 5 && l[0].value == "2.5" &&
                l[1].value == "0.30000000000000004" && l[4].value == "1536",
            "the history prints numbers with a decimal point");
      check(beers::core::Solver::usage_error(local).empty(),
            "the replayed history gives the same values under the locale");
      const std::string b = banner(local);
      check(b.find("2.5 s") != std::string::npos &&
                b.find("1.5 GB") != std::string::npos,
            "the banner prints numbers with a decimal point: " + b);
      Options big;
      check(big.setOptionValue("time_limit", 3600.0) == HighsStatus::kOk,
            "a whole time limit");
      check(banner(big).find("3600 s") != std::string::npos,
            "the banner prints a whole limit without grouping");
      Options nan_set;
      (void)nan_set.setOptionValue("time_limit",
                                   std::numeric_limits<double>::quiet_NaN());
      (void)nan_set.setOptionValue("mip_rel_gap", -0.5);
      check(beers::core::Solver::usage_error(nan_set).find("'mip_rel_gap=-0.5'") !=
                std::string::npos,
            "a refused number is named with a decimal point");
      std::locale::global(std::locale::classic());
    }
  }

  // log_file: recorded, not opened.
  {
    Options logged;
    check(logged.setOptionValue("log_file", "/nonexistent-beers-dir/run.log") ==
                  HighsStatus::kOk &&
              logged.log_file == "/nonexistent-beers-dir/run.log" &&
              logged.log_options.log_stream == nullptr,
          "a log_file setting is recorded without opening the file");
  }

  // Copies share the history until one appends.
  {
    Options copy = options;
    check(copy.settings().size() == 6 && copy.threads == 2,
          "a copy has the history and the values");
    check(copy.setOptionValue("threads", HighsInt(3)) == HighsStatus::kOk,
          "the copy takes a setting");
    check(copy.settings().size() == 7 && copy.threads == 3,
          "the copy appends");
    check(options.settings().size() == 6 && options.threads == 2,
          "the original keeps its history and values");
  }

  // An option written directly is a usage error.
  {
    Options direct;
    check(direct.setOptionValue("time_limit", 60.0) == HighsStatus::kOk,
          "a time limit");
    check(beers::core::Solver::usage_error(direct).empty(),
          "settings made through setOptionValue are no usage error");
    direct.time_limit = 5.0;
    const std::string error = beers::core::Solver::usage_error(direct);
    check(error.find("Error: option: time_limit has the value 5, which no "
                     "setOptionValue call of this object set") == 0 &&
              error.find("BeersOptions::time_limit") != std::string::npos,
          "a directly written field is a usage error naming it, its value "
          "and the field: " + error);
  }

  // The source decides how the banner lists a setting, not its value.
  {
    Options explicit_set, dedicated_set, preset_set;
    check(explicit_set.setOptionValue("time_limit", 7.0) == HighsStatus::kOk &&
              dedicated_set.setOptionValue("time_limit", 7.0,
                                           OptionSource::kDedicated) ==
                  HighsStatus::kOk &&
              preset_set.setOptionValue("time_limit", 7.0,
                                        OptionSource::kPreset) ==
                  HighsStatus::kOk,
          "a time limit from each source");
    const std::string a = banner(explicit_set);
    check(a.find("Time limit") != std::string::npos &&
              a.find("7 s") != std::string::npos,
          "the banner shows the resolved time limit");
    check(a == banner(dedicated_set) && a == banner(preset_set),
          "every source gives the same banner for a setting with a row of "
          "its own");
    for (const OptionSource source :
         {OptionSource::kExplicit, OptionSource::kPreset,
          OptionSource::kDedicated}) {
      Options verbose_set;
      check(verbose_set.setOptionValue("bilevel_verbose", true, source) ==
                HighsStatus::kOk,
            "a verbosity setting");
      check(beers::core::Solver::run_verbose(verbose_set),
            "the source does not change the resolved verbosity");
    }
  }

  return beers_test::failures ? 1 : 0;
}
