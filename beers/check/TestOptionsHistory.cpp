// The settings history of the options object (HighsOptions::setOptionValue,
// settings()) and how a bilevel solve reads it (beers::core::Solver):
//   * every accepted setting is appended in order with its value text and
//     source, and writes the option; a refused one (unknown name, value
//     out of range) changes nothing;
//   * a log_file setting is recorded, not opened;
//   * copies share the history until one appends;
//   * an option written directly (the field) is a usage error that names it
//     and says to use setOptionValue;
//   * the source of a setting changes how the banner lists it, not the
//     value the solve resolves;
//   * the usage-error wording of a refused setting.
// Available under the MIT License; see LICENSE.

#include <sstream>
#include <string>

#include <beers/core/solver.h>
#include <beers/util/log_layout.hpp>

#include "TestUtil.hpp"

using beers_test::check;
using Options = beers::core::Solver::Options;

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

  // Refused settings change nothing.
  check(options.setOptionValue("no_such_option", "1") == HighsStatus::kError,
        "an unknown name is refused");
  check(options.setOptionValue("threads", HighsInt(-1)) == HighsStatus::kError,
        "a value out of range is refused");
  check(options.setOptionValue("bilevel_lambda_probing", "maybe") ==
            HighsStatus::kError,
        "a bad bool is refused");
  check(options.settings().size() == 6 && options.threads == 2,
        "a refused setting appends nothing and writes nothing");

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
    copy.setOptionValue("threads", HighsInt(3));
    check(copy.settings().size() == 7 && copy.threads == 3,
          "the copy appends");
    check(options.settings().size() == 6 && options.threads == 2,
          "the original keeps its history and values");
  }

  // An option written directly is a usage error.
  {
    Options direct;
    direct.setOptionValue("time_limit", 60.0);
    check(beers::core::Solver::usage_error(direct).empty(),
          "settings made through setOptionValue are no usage error");
    direct.time_limit = 5.0;
    const std::string error = beers::core::Solver::usage_error(direct);
    check(error.find("time_limit was written directly") != std::string::npos &&
              error.find("setOptionValue") != std::string::npos,
          "a directly written field is a usage error naming it: " + error);
  }

  // The source decides how the banner lists a setting, not its value.
  {
    Options explicit_set, dedicated_set, preset_set;
    explicit_set.setOptionValue("time_limit", 7.0);
    dedicated_set.setOptionValue("time_limit", 7.0, OptionSource::kDedicated);
    preset_set.setOptionValue("time_limit", 7.0, OptionSource::kPreset);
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
      verbose_set.setOptionValue("bilevel_verbose", true, source);
      check(beers::core::Solver::run_verbose(verbose_set),
            "the source does not change the resolved verbosity");
    }
  }

  // The wording of a refused setting.
  check(beers::core::Solver::option_setting_error("no_such_option", "1") ==
            "Error: option: unknown option name or invalid value in "
            "'no_such_option=1'.\n",
        "an unknown name");
  // The mip_ spelling, composed: the rename map rewrites the whole token.
  const std::string old_spelling = std::string("mip_") + "max_tree_memory";
  check(beers::core::Solver::option_setting_error(old_spelling, "5")
                .find("use bilevel_max_tree_memory") != std::string::npos,
        "a mip_ spelling names its bilevel_ option");

  return beers_test::failures ? 1 : 0;
}
