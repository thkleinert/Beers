// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The feature controls as options of the solver object
// (beers/util/feature_controls.h, beers/lp_data/FeatureControlTable.h):
//
//   options  every control is an option record bound to its own object's
//            field: setOptionValue reaches the field, a copy (the form the
//            sub-MIP solver uses, HighsPrimalHeuristics) carries the value,
//            and a record of the copy writes the copy only; bad values are
//            refused (any value outside the list of a closed string
//            control too); every dependency names another control, and a
//            `name=value` dependency one of its values.
//   retired  a retired environment variable produces the error that names
//            its replacement option; a removed one says it was removed.
//   highs    a model with complementarity pairs, a plain LP and a plain MIP
//            solved directly through Highs::run, and Highs::presolve of
//            the plain MIP, refuse a retired variable, an unknown BEERS_*
//            name, a malformed value and a value out of range with an error
//            status (a solve error for the model); a well-formed value
//            solves; a refused second solve of one object leaves no
//            solution (an LP keeps its basis); a refused presolve,
//            postsolve and ray request keep the model status; inside an
//            entry call that has passed its check, a solve does not check
//            again.
//   docs     every control has one row, with its type, default and the
//            names it replaces, in the feature-control table of
//            solver_options.md, and that table names no other option; the
//            list of removed variables after it is the registry's.  Every
//            other bilevel_* option has one row, with its type, default and
//            range, in the table "HiGHS options added by the fork", and that
//            table names no other option.  Each old spelling of an
//            environment variable that the "Old prefixes" paragraph gives
//            maps to the BEERS_ spelling it gives, and each old prefix and
//            old name it lists is one the code renames.
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "beers/lp_data/Highs.h"
#include "beers/lp_data/EnvironmentCheck.h"
#include "beers/lp_data/RetiredEnvironment.h"
#include "beers/core/feature_control_banner.h"
#include "beers/lp_data/FeatureControlTable.h"
#include "TestUtil.hpp"

namespace core = beers::core;

using beers_test::throwing::check;

// A value of `c` other than its default, as an option string.
static std::string other_value(const beers::FeatureControl& c) {
  const std::string d = beers::feature_control_default(c);
  if (c.type == beers::FeatureControlType::kBool) return d == "on" ? "off" : "on";
  if (c.type == beers::FeatureControlType::kString) {
    if (!c.closed) return d + "-other";
    for (const std::string& v : c.known_values())
      if (v != d) return v;
  }
  return d == "0" ? "1" : "0";
}

static void test_options() {
  check(!beers::feature_controls().empty(), "no feature control registered");
  const BeersOptions defaults;
  for (const beers::FeatureControl& c : beers::feature_controls()) {
    const std::string name = c.name;
    check(beers::find_feature_control(name) == &c, name + ": not found by name");
    check(name.rfind("bilevel_", 0) == 0, name + ": not in the bilevel_ scheme");
    {
      std::istringstream reqs(c.requires);
      std::string req;
      while (reqs >> req) {
        const std::size_t eq = req.find('=');
        const beers::FeatureControl* dep =
            beers::find_feature_control(req.substr(0, eq));
        check(dep != nullptr && dep != &c,
              name + ": requires '" + req + "', which is no other control");
        if (eq != std::string::npos)
          check(dep->type == beers::FeatureControlType::kString &&
                    dep->closed &&
                    beers::feature_control_value_allowed(*dep,
                                                        req.substr(eq + 1)),
                name + ": requires '" + req + "', which is no value of " +
                    dep->name);
      }
    }
    check(beers::feature_control_value(defaults, c) ==
              beers::feature_control_default(c),
          name + ": a fresh BeersOptions is not at the default");

    Highs highs;
    highs.setOptionValue("output_flag", false);
    const std::string value = other_value(c);
    check(highs.setOptionValue(name, value) == HighsStatus::kOk,
          name + ": setOptionValue refused " + value);
    check(beers::feature_control_value(highs.getOptions(), c) == value,
          name + ": setOptionValue did not reach the field");
    check(!beers::feature_controls_equal(highs.getOptions(), defaults),
          name + ": feature_controls_equal missed the change");

    // Copy construction is the sub-MIP's form
    // (HighsPrimalHeuristics: BeersOptions submipoptions = *options_mip_).
    BeersOptions copy = highs.getOptions();
    check(beers::feature_control_value(copy, c) == value,
          name + ": the copy lost the value");
    // The copy's record writes the copy, not the original.
    check(setLocalOptionValue(copy.log_options, name, copy.log_options,
                              copy.records,
                              beers::feature_control_default(c)) ==
              OptionStatus::kOk,
          name + ": the copy's record refused the default");
    check(beers::feature_control_value(copy, c) ==
              beers::feature_control_default(c),
          name + ": the copy's record did not write the copy");
    check(beers::feature_control_value(highs.getOptions(), c) == value,
          name + ": the copy's record wrote the original");

    BeersOptions assigned;
    assigned = highs.getOptions();
    check(beers::feature_control_value(assigned, c) == value,
          name + ": copy assignment lost the value");

    // Through the Highs option API, as a library user reads it.
    if (c.type == beers::FeatureControlType::kBool) {
      bool read = !(value == "on");
      check(highs.getOptionValue(name, read) == HighsStatus::kOk &&
                read == (value == "on"),
            name + ": getOptionValue disagrees");
      check(highs.setOptionValue(name, "maybe") != HighsStatus::kOk,
            name + ": accepted the value 'maybe'");
    } else if (c.type == beers::FeatureControlType::kString) {
      // Any name is accepted by an open control; an unregistered one falls
      // back to the built-in at the solve.  A closed one refuses a value
      // outside its list.
      std::string read;
      check(highs.getOptionValue(name, read) == HighsStatus::kOk &&
                read == value,
            name + ": getOptionValue disagrees");
      if (c.closed)
        check(highs.setOptionValue(name, "maybe") != HighsStatus::kOk,
              name + ": accepted the value 'maybe'");
    } else {
      check(highs.setOptionValue(name, HighsInt(-1)) != HighsStatus::kOk,
            name + ": accepted -1");
      check(highs.setOptionValue(name, c.mask_max + 1) != HighsStatus::kOk,
            name + ": accepted a value above its largest bit");
    }
    check(beers::feature_control_value(highs.getOptions(), c) == value,
          name + ": a refused value changed the field");

    // Listed by the options API like every other user option.
    bool listed = false;
    for (HighsInt i = 0; i < highs.getNumOptions(); ++i) {
      std::string option;
      highs.getOptionName(i, &option);
      listed = listed || option == name;
    }
    check(listed, name + ": not listed by getOptionName");
  }
  std::cout << "options: " << beers::feature_controls().size()
            << " controls OK\n";
}

static void test_retired() {
  check(beers::retired_environment_error().empty(),
        "a retired variable is set in the test environment: " +
            beers::retired_environment_error());
  for (const beers::FeatureControl& c : beers::feature_controls()) {
    std::istringstream names(c.replaces);
    std::string env;
    while (names >> env) {
      if (env[0] == '-') continue;
      setenv(env.c_str(), "0", 1);
      const std::string msg = beers::retired_environment_error();
      unsetenv(env.c_str());
      check(msg.find(env) != std::string::npos &&
                msg.find(std::string("option ") + c.name) != std::string::npos,
            env + ": the error does not name the option " + c.name + ": " +
                msg);
    }
  }
  // Variables whose value was more than on/off say where the rest went.
  for (const auto& hint : {std::pair<const char*, const char*>{
                               "HBS_PADM", "-P off switches root and node PADM off"},
                           {"HBS_PADM_NODE", "bilevel_padm_node_frequency"}}) {
    setenv(hint.first, "2", 1);
    const std::string msg = beers::retired_environment_error();
    unsetenv(hint.first);
    check(msg.find(hint.second) != std::string::npos,
          std::string(hint.first) + ": the error does not mention " +
              hint.second + ": " + msg);
  }
  setenv("HBS_PLUNGE", "100", 1);
  const std::string msg = beers::retired_environment_error();
  unsetenv("HBS_PLUNGE");
  check(msg.find("HBS_PLUNGE was removed") != std::string::npos,
        "a removed variable is not reported as removed: " + msg);
  check(beers::retired_environment_error().empty(), "unset did not clear it");

  // A retired name reports its replacement only, not its new spelling.
  setenv("HBS_LAMBDA_PROBE", "0", 1);
  const std::string retired = beers::retired_environment_error();
  unsetenv("HBS_LAMBDA_PROBE");
  check(retired.find("use the solver option bilevel_lambda_probing") !=
                std::string::npos &&
            retired.find("would be") == std::string::npos,
        "a retired name is not reported by its option alone: " + retired);

  // The node query frequency under either environment name stops the run
  // as a name that is not a setting, without pointing to another name.
  for (const char* name : {"BEERS_USERSOL_NODE_FREQ", "HIGHS_USERSOL_NODE_FREQ"}) {
    setenv(name, "50", 1);
    const std::string m = beers::retired_environment_error();
    unsetenv(name);
    check(m.find(std::string(name) + " is not a setting") != std::string::npos &&
              m.find("would be") == std::string::npos,
          std::string(name) + ": not reported as a name that is not a setting: " +
              m);
  }
  // The node-PADM frequency's former test variable names its option.
  {
    setenv("BEERS_TEST_PADM_NODE_FREQ", "1", 1);
    const std::string m = beers::retired_environment_error();
    unsetenv("BEERS_TEST_PADM_NODE_FREQ");
    check(m.find("BEERS_TEST_PADM_NODE_FREQ was removed; use the solver "
                 "option bilevel_padm_node_frequency") != std::string::npos,
          "BEERS_TEST_PADM_NODE_FREQ: the error does not name the option: " +
              m);
  }
  check(beers::renamed_environment_name("HIGHS_USERSOL_NODE_FREQ").empty(),
        "HIGHS_USERSOL_NODE_FREQ is given a new spelling");

  // Any other name under an old prefix gives its BEERS_ spelling.
  const char* const kRenamed[][2] = {
      {"HBS_DETERMINISTIC", "BEERS_DETERMINISTIC"},
      {"HBS_PIN_TIMERS", "BEERS_LP_TIMERS"},
      {"HIGHS_COMPL_CUT_CHECK_SOL", "BEERS_COMPL_CUT_CHECK_SOL"},
      {"PADM_DUAL_RESOLVE", "BEERS_PADM_DUAL_RESOLVE"},
      {"PADM_SOLVER_LOG", "BEERS_PADM_SOLVER_LOG"}};
  for (const auto& r : kRenamed) {
    setenv(r[0], "0", 1);
    const std::string m = beers::retired_environment_error();
    unsetenv(r[0]);
    check(m.find(std::string(r[0]) + " is no longer read") !=
                  std::string::npos &&
              m.find(std::string(r[0]) + " would be " + r[1]) !=
                  std::string::npos,
          std::string(r[0]) + ": no rename message: " + m);
    check(beers::renamed_environment_name(r[0]) == r[1],
          std::string(r[0]) + ": renamed_environment_name gives " +
              beers::renamed_environment_name(r[0]));
  }
  // The new spellings, and names of other families, are accepted.
  for (const char* ok : {"BEERS_DETERMINISTIC", "HIGHS_DEBUGSOL", "PADM_X",
                         "BEERS_PADM_SOLVER_LOG", "BEERS_LP_TIMERS"}) {
    setenv(ok, "0", 1);
    const std::string m = beers::retired_environment_error();
    unsetenv(ok);
    check(m.empty(), std::string(ok) + " is refused: " + m);
  }
  std::cout << "retired: OK\n";
}

// min -x - y over the box [0, 1]^2 with x + y <= 1.5: a pair (x, y) gives
// -1, integrality on x gives -1.5, neither gives -1.5.
enum class SmallModel { kLp, kMip, kPair };
static void pass_small(Highs& highs, SmallModel kind) {
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {-1, -1};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {1, 1};
  lp.row_lower_ = {-kHighsInf};
  lp.row_upper_ = {1.5};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1, 1};
  if (kind == SmallModel::kMip)
    lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kContinuous};
  check(highs.passModel(lp) == HighsStatus::kOk, "passModel failed");
  if (kind == SmallModel::kPair)
    check(highs.addComplementarityPair(0, 1) == HighsStatus::kOk,
          "addComplementarityPair failed");
}

static HighsStatus solve_small(SmallModel kind, double& objective,
                               HighsModelStatus* model_status = nullptr,
                               bool presolve_only = false) {
  Highs highs;
  highs.setOptionValue("output_flag", false);
  pass_small(highs, kind);
  if (presolve_only) return highs.presolve();
  const HighsStatus status = highs.run();
  objective = highs.getInfo().objective_function_value;
  if (model_status) *model_status = highs.getModelStatus();
  return status;
}

static void test_highs() {
  check(beers::retired_environment_error().empty(),
        "a retired variable is set in the test environment");
  double objective = 0;
  check(solve_small(SmallModel::kPair, objective) == HighsStatus::kOk &&
            objective == -1,
        "the pair model does not solve to -1 without a retired variable");
  // A retired variable, an unknown BEERS_* name, a malformed switch and a
  // number out of its range stop every solve and the presolve
  // (environment_error).
  struct Setting {
    const char* env;
    const char* value;
  };
  for (const Setting setting :
       {Setting{"HIGHS_COMPL_PROP", "0"}, Setting{"HBS_PLUNGE", "0"},
        Setting{"BEERS_NO_SUCH_SETTING", "1"},
        Setting{"BEERS_PADM_DEBUG", "garbage"},
        Setting{"BEERS_DVS_TIME", "-1"}}) {
    const std::string env = setting.env;
    setenv(setting.env, setting.value, 1);
    for (const SmallModel kind :
         {SmallModel::kPair, SmallModel::kLp, SmallModel::kMip}) {
      HighsModelStatus model_status = HighsModelStatus::kNotset;
      const HighsStatus status = solve_small(kind, objective, &model_status);
      const std::string what = kind == SmallModel::kPair ? "the pair model"
                               : kind == SmallModel::kLp ? "the plain LP"
                                                         : "the plain MIP";
      check(status == HighsStatus::kError &&
                model_status == HighsModelStatus::kSolveError,
            env + ": " + what + " was solved");
    }
    check(solve_small(SmallModel::kMip, objective, nullptr,
                      /*presolve_only=*/true) == HighsStatus::kError,
          env + ": the plain MIP was presolved");
    unsetenv(setting.env);
  }
  // A well-formed value solves every model.
  setenv("BEERS_PADM_DEBUG", "0", 1);
  check(solve_small(SmallModel::kPair, objective) == HighsStatus::kOk &&
            objective == -1,
        "BEERS_PADM_DEBUG=0: the pair model does not solve to -1");
  check(solve_small(SmallModel::kLp, objective) == HighsStatus::kOk &&
            objective == -1.5,
        "BEERS_PADM_DEBUG=0: the plain LP does not solve to -1.5");
  check(solve_small(SmallModel::kMip, objective) == HighsStatus::kOk &&
            objective == -1.5,
        "BEERS_PADM_DEBUG=0: the plain MIP does not solve to -1.5");
  unsetenv("BEERS_PADM_DEBUG");
  // A second solve of the same object with a malformed value: the error
  // leaves no solution of the earlier solve behind; an LP keeps its basis.
  for (const SmallModel kind :
       {SmallModel::kPair, SmallModel::kLp, SmallModel::kMip}) {
    const std::string what = kind == SmallModel::kPair ? "the pair model"
                             : kind == SmallModel::kLp ? "the plain LP"
                                                       : "the plain MIP";
    Highs highs;
    highs.setOptionValue("output_flag", false);
    pass_small(highs, kind);
    check(highs.run() == HighsStatus::kOk &&
              highs.getSolution().value_valid,
          what + ": the first solve has no solution");
    setenv("BEERS_PADM_DEBUG", "garbage", 1);
    const HighsStatus status = highs.run();
    unsetenv("BEERS_PADM_DEBUG");
    check(status == HighsStatus::kError &&
              highs.getModelStatus() == HighsModelStatus::kSolveError,
          what + ": the second solve was not refused");
    check(!highs.getSolution().value_valid,
          what + ": the refused solve left the earlier solution valid");
    if (kind == SmallModel::kLp)
      check(highs.getBasis().valid,
            what + ": the refused solve dropped the basis");
  }
  // Presolve and postsolve return the error and leave the model status.
  {
    Highs highs;
    highs.setOptionValue("output_flag", false);
    pass_small(highs, SmallModel::kLp);
    setenv("BEERS_PADM_DEBUG", "garbage", 1);
    const HighsStatus presolve = highs.presolve();
    unsetenv("BEERS_PADM_DEBUG");
    check(presolve == HighsStatus::kError &&
              highs.getModelStatus() == HighsModelStatus::kNotset,
          "the presolve was not refused, or changed the model status");
    check(highs.presolve() == HighsStatus::kOk,
          "the presolve fails after the variable was unset");
    Highs reduced;
    reduced.setOptionValue("output_flag", false);
    check(reduced.passModel(highs.getPresolvedLp()) == HighsStatus::kOk &&
              reduced.run() == HighsStatus::kOk,
          "the presolved LP does not solve");
    const HighsSolution solution = reduced.getSolution();
    const HighsBasis basis = reduced.getBasis();
    setenv("BEERS_PADM_DEBUG", "garbage", 1);
    const HighsStatus postsolve = highs.postsolve(solution, basis);
    unsetenv("BEERS_PADM_DEBUG");
    check(postsolve == HighsStatus::kError,
          "the postsolve was not refused");
    const HighsStatus clean = highs.postsolve(solution, basis);
    check(clean != HighsStatus::kError,
          "the postsolve fails after the variable was unset: status " +
              std::to_string(int(clean)));
  }
  // A ray request that has to solve (presolve found the LP infeasible, so
  // no ray is known) returns the error before it changes the model, and
  // the model keeps its status.
  {
    Highs highs;
    highs.setOptionValue("output_flag", false);
    HighsLp lp;
    lp.num_col_ = 2;
    lp.num_row_ = 1;
    lp.col_cost_ = {1, 1};
    lp.col_lower_ = {0, 0};
    lp.col_upper_ = {1, 1};
    lp.row_lower_ = {3};
    lp.row_upper_ = {kHighsInf};
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
    lp.a_matrix_.start_ = {0, 1, 2};
    lp.a_matrix_.index_ = {0, 0};
    lp.a_matrix_.value_ = {1, 1};
    check(highs.passModel(lp) == HighsStatus::kOk, "passModel failed");
    highs.run();
    check(highs.getModelStatus() == HighsModelStatus::kInfeasible,
          "the infeasible LP is not infeasible");
    bool has_ray = false;
    std::vector<double> dual_ray(1), primal_ray(2);
    setenv("BEERS_PADM_DEBUG", "garbage", 1);
    const HighsStatus dual = highs.getDualRay(has_ray, dual_ray.data());
    const HighsStatus primal = highs.getPrimalRay(has_ray, primal_ray.data());
    unsetenv("BEERS_PADM_DEBUG");
    check(dual == HighsStatus::kError && primal == HighsStatus::kError,
          "a ray request solved with a malformed value");
    check(highs.getModelStatus() == HighsModelStatus::kInfeasible,
          "a refused ray request changed the model status");
    check(highs.getDualRay(has_ray, dual_ray.data()) == HighsStatus::kOk &&
              has_ray,
          "the dual ray request fails after the variable was unset");
  }
  // Inside an entry call whose check has passed (the solver's own LP and
  // MIP solves), a solve does not check again: a variable set after the
  // entry's check does not stop it.
  {
    const beers::EnvironmentCheck entry;
    check(entry.error().empty(), "the test environment is not valid");
    setenv("BEERS_NO_SUCH_SETTING", "1", 1);
    check(solve_small(SmallModel::kLp, objective) == HighsStatus::kOk &&
              objective == -1.5,
          "a plain LP inside a checked entry call checked again");
    check(solve_small(SmallModel::kMip, objective) == HighsStatus::kOk &&
              objective == -1.5,
          "a plain MIP inside a checked entry call checked again");
    unsetenv("BEERS_NO_SUCH_SETTING");
  }
  check(solve_small(SmallModel::kPair, objective) == HighsStatus::kOk,
        "the pair model fails after the variable was unset");
  check(solve_small(SmallModel::kLp, objective) == HighsStatus::kOk &&
            solve_small(SmallModel::kMip, objective) == HighsStatus::kOk,
        "a plain model fails after the variable was unset");
  std::cout << "highs: OK\n";
}

// The `backticked` words of `text` that match `word`.
static std::set<std::string> backticked(const std::string& text,
                                        const std::regex& word) {
  std::set<std::string> out;
  const std::regex tick("`([^`]*)`");
  for (auto it = std::sregex_iterator(text.begin(), text.end(), tick);
       it != std::sregex_iterator(); ++it) {
    const std::string w = (*it)[1];
    if (std::regex_match(w, word)) out.insert(w);
  }
  return out;
}

static std::string joined(const std::set<std::string>& names) {
  std::string out;
  for (const std::string& n : names) out += (out.empty() ? "" : " ") + n;
  return out.empty() ? "(none)" : out;
}

// The rows of the "## Feature controls" table:
//   | `name` | type | default | literature | replaces | ...
// and the "**Removed, no replacement.** These N variables" paragraph.
// The tables of solver_options.md that list the options with a value: "HiGHS
// options added by the fork" (every bilevel_* record that is not a feature
// control) and "Built-in solver options" (every other record that is not a
// feature control).  A row gives the record's type, default and range.
static std::string record_number(double v) {
  if (v >= kHighsInf) return "inf";
  if (v <= -kHighsInf) return "-inf";
  std::ostringstream out;
  out << v;
  return out.str();
}

// A documented range that says more than the record's bounds: the follower
// budget's record admits inf, which Solver::usage_error refuses.
static std::string documented_range(const std::string& name,
                                    const std::string& range) {
  if (name == "bilevel_follower_unboundedness_time_limit") return "[0, inf)";
  return range;
}

// Records of a build option only (HIGHS_DEBUGSOL); no table lists them.
static bool build_dependent(const std::string& name) {
  return name == "mip_debug_solution_file";
}

struct RecordRow {
  std::string type, value, range;
};

static RecordRow record_row(const OptionRecord* record) {
  RecordRow r{"", "", "--"};
  switch (record->type) {
    case HighsOptionType::kBool:
      r.type = "bool";
      r.value = static_cast<const OptionRecordBool*>(record)->default_value
                    ? "true" : "false";
      break;
    case HighsOptionType::kInt: {
      const auto* o = static_cast<const OptionRecordInt*>(record);
      const auto bound = [](HighsInt v) {
        return v >= kHighsIInf    ? std::string("inf")
               : v <= -kHighsIInf ? std::string("-inf")
                                  : std::to_string((long long)v);
      };
      r.type = "integer";
      r.value = std::to_string((long long)o->default_value);
      r.range = "[" + bound(o->lower_bound) + ", " + bound(o->upper_bound) + "]";
      break;
    }
    case HighsOptionType::kDouble: {
      const auto* o = static_cast<const OptionRecordDouble*>(record);
      r.type = "double";
      r.value = record_number(o->default_value);
      r.range = "[" + record_number(o->lower_bound) + ", " +
                record_number(o->upper_bound) + "]";
      break;
    }
    case HighsOptionType::kString: {
      const auto* o = static_cast<const OptionRecordString*>(record);
      r.type = "string";
      r.value = o->default_value.empty() ? "\"\"" : o->default_value;
      break;
    }
  }
  r.range = documented_range(record->name, r.range);
  return r;
}

// The records a table lists: `bilevel` the bilevel_* ones, else the others,
// feature controls and build-dependent records excepted.
static bool listed_in(const OptionRecord* r, bool bilevel) {
  return beers::find_feature_control(r->name) == nullptr &&
         !build_dependent(r->name) &&
         (r->name.rfind("bilevel_", 0) == 0) == bilevel;
}

static void test_value_options(const std::string& path,
                               const std::string& section, bool bilevel) {
  std::ifstream in(path);
  check(bool(in), "cannot read " + path);
  const std::regex row(
      R"(^\|\s*`([a-zA-Z0-9_]+)`\s*\|\s*([^|]*?)\s*\|\s*`([^`]*)`\s*\|\s*([^|]*?)\s*\|)");
  std::set<std::string> seen;
  bool in_section = false;
  const BeersOptions defaults;
  std::string line;
  while (std::getline(in, line)) {
    if (line.rfind("## ", 0) == 0) in_section = line == "## " + section;
    std::smatch m;
    if (!in_section || !std::regex_search(line, m, row)) continue;
    const std::string name = m[1];
    check(seen.insert(name).second, path + ": two rows for " + name);
    const OptionRecord* record = nullptr;
    for (const OptionRecord* r : defaults.records)
      if (r->name == name) record = r;
    check(record != nullptr, path + ": row for " + name + ", which is no option");
    if (!record) continue;
    check(beers::find_feature_control(name) == nullptr,
          path + ": " + name + " is a feature control, its row belongs to "
                 "the feature-control table");
    check((name.rfind("bilevel_", 0) == 0) == bilevel,
          path + ": " + name + (bilevel ? " is a built-in option, its row "
                                          "belongs to \"Built-in solver options\""
                                        : " is a Beers option, its row belongs "
                                          "to \"HiGHS options added by the fork\""));
    const RecordRow want = record_row(record);
    check(m[2] == want.type, path + ": " + name + " has type '" + m[2].str() +
                                 "', the option is '" + want.type + "'");
    check(m[3] == want.value, path + ": " + name + " has default '" +
                                  m[3].str() + "', the option has '" +
                                  want.value + "'");
    check(m[4] == want.range, path + ": " + name + " has range '" +
                                  m[4].str() + "', the option has '" +
                                  want.range + "'");
  }
  for (const OptionRecord* r : defaults.records)
    if (listed_in(r, bilevel))
      check(seen.count(r->name) == 1,
            path + ": no row for the option " + r->name + " in \"" + section +
                "\"");
  std::cout << "docs: " << seen.size() << " rows of \"" << section << "\" OK\n";
}

// The rows every table of options with a value expects (name, type,
// default, range), for writing a table: `records` mode.
static void print_records() {
  const BeersOptions defaults;
  for (const OptionRecord* r : defaults.records)
    if (listed_in(r, false) || listed_in(r, true)) {
      const RecordRow row = record_row(r);
      std::cout << "| `" << r->name << "` | " << row.type << " | `"
                << row.value << "` | " << row.range << " | "
                << r->description << " |\n";
    }
}

static void test_docs(const std::string& path) {
  std::ifstream in(path);
  check(bool(in), "cannot read " + path);
  std::string line;
  bool in_section = false;
  std::set<std::string> seen;
  const std::regex row(
      R"(^\|\s*`([a-z0-9_]+)`\s*\|\s*([^|]*?)\s*\|\s*([^|]*?)\s*\|)"
      R"(\s*[^|]*?\s*\|\s*([^|]*?)\s*\|)");
  const std::regex any_name("[-A-Za-z0-9_]+");
  const std::regex env_name("[A-Z][A-Z0-9_]*");
  std::string removed_text;
  bool in_removed = false;
  std::string old_prefix_text;
  bool in_old_prefix = false;
  while (std::getline(in, line)) {
    if (line.rfind("## ", 0) == 0) in_section = line == "## Feature controls";
    if (in_section && line.rfind("**Removed, no replacement.**", 0) == 0)
      in_removed = true;
    if (in_removed) {
      if (line.empty()) {
        in_removed = false;
      } else {
        removed_text += line + "\n";
        continue;
      }
    }
    if (in_section && line.rfind("**Old prefixes.**", 0) == 0)
      in_old_prefix = true;
    if (in_old_prefix) {
      if (line.empty()) {
        in_old_prefix = false;
      } else {
        old_prefix_text += line + " ";
        continue;
      }
    }
    std::smatch m;
    if (!in_section || !std::regex_search(line, m, row)) continue;
    const std::string name = m[1];
    const beers::FeatureControl* c = beers::find_feature_control(name);
    check(c != nullptr, path + ": row for " + name + ", which is no option");
    check(seen.insert(name).second, path + ": two rows for " + name);
    const std::string type =
        c->type == beers::FeatureControlType::kBool     ? "bool"
        : c->type == beers::FeatureControlType::kString ? "string"
        : "mask 0-" + std::to_string((long long)c->mask_max);
    check(m[2] == type, path + ": " + name + " has type '" + m[2].str() +
                            "', the option is '" + type + "'");
    check(m[3] == beers::feature_control_default(*c),
          path + ": " + name + " has default '" + m[3].str() +
              "', the option has '" + beers::feature_control_default(*c) + "'");
    std::set<std::string> registry;
    {
      std::istringstream names(c->replaces);
      std::string n;
      while (names >> n) registry.insert(n);
    }
    const std::set<std::string> documented = backticked(m[4], any_name);
    check(documented == registry,
          path + ": " + name + " replaces '" + joined(documented) +
              "', the registry says '" + joined(registry) + "'");
  }
  {
    const std::set<std::string> documented =
        backticked(removed_text, env_name);
    const std::set<std::string> registry(
        beers::removed_environment_names().begin(),
        beers::removed_environment_names().end());
    check(!removed_text.empty(), path + ": no list of removed variables");
    check(documented == registry,
          path + ": the removed variables are '" + joined(documented) +
              "', the registry has '" + joined(registry) + "'");
    const std::string count =
        "These " + std::to_string(registry.size()) + " variables";
    check(removed_text.find(count) != std::string::npos,
          path + ": the removed list does not say '" + count + "'");
    check(registry.size() == beers::removed_environment_names().size(),
          "the registry lists a removed variable twice");
  }
  {
    // "The old prefixes are `HBS_*` (...) ... (`HBS_X` is `BEERS_X`, ...)."
    // An X at the end of a name stands for any rest of the name.
    const std::string& text = old_prefix_text;
    const std::size_t at = text.find("The old prefixes are");
    check(at != std::string::npos,
          path + ": the old prefixes paragraph lists no old prefixes");
    const std::string sentence = text.substr(at, text.find(". ", at) - at);
    const std::string listed = sentence.substr(0, sentence.find("(`"));
    const std::string rest = "SOME_NAME";
    const auto spelled = [&](std::string name) {
      if (name.size() > 2 && name.compare(name.size() - 2, 2, "_X") == 0)
        name.replace(name.size() - 1, 1, rest);
      return name;
    };
    int pairs = 0;
    const std::regex pair("`([A-Z_]+)` is `([A-Z_]+)`");
    for (auto it =
             std::sregex_iterator(sentence.begin(), sentence.end(), pair);
         it != std::sregex_iterator(); ++it, ++pairs) {
      const std::string from = spelled((*it)[1]), to = spelled((*it)[2]);
      check(beers::renamed_environment_name(from) == to,
            path + ": " + from + " is documented as " + to +
                ", renamed_environment_name gives '" +
                beers::renamed_environment_name(from) + "'");
    }
    check(pairs >= 4, path + ": the old prefixes paragraph gives " +
                          std::to_string(pairs) +
                          " spellings, expected at least 4");
    const std::set<std::string> prefixes =
        backticked(listed, std::regex("[A-Z][A-Z_]*_\\*"));
    const std::set<std::string> names =
        backticked(listed, std::regex("[A-Z][A-Z0-9_]*"));
    check(prefixes.size() + names.size() >= 4,
          path + ": the old prefixes paragraph lists '" + joined(prefixes) +
              "' and '" + joined(names) + "'");
    for (const std::string& p : prefixes) {
      const std::string name = p.substr(0, p.size() - 1) + rest;
      check(!beers::renamed_environment_name(name).empty(),
            path + ": the documented old prefix " + p + " is not renamed");
    }
    for (const std::string& n : names)
      check(!beers::renamed_environment_name(n).empty(),
            path + ": the documented old name " + n + " is not renamed");
  }
  for (const beers::FeatureControl& c : beers::feature_controls())
    check(seen.count(c.name) == 1,
          path + ": no row for the option " + std::string(c.name));
  std::cout << "docs: " << seen.size()
            << " rows, the removed list and the old prefixes OK\n";
  test_value_options(path, "HiGHS options added by the fork", true);
  test_value_options(path, "Built-in solver options", false);
  // Every record is listed in exactly one table: the feature controls in
  // theirs, the others by prefix in the two tables above.
  {
    const BeersOptions defaults;
    for (const OptionRecord* r : defaults.records)
      check(beers::find_feature_control(r->name) != nullptr ||
                build_dependent(r->name) || listed_in(r, true) ||
                listed_in(r, false),
            r->name + ": in no table");
  }
}

int main(int argc, char** argv) {
  try {
    const std::string mode = argc > 1 ? argv[1] : "";
    if (mode == "options")
      test_options();
    else if (mode == "retired")
      test_retired();
    else if (mode == "highs")
      test_highs();
    else if (mode == "docs" && argc > 2)
      test_docs(argv[2]);
    else if (mode == "records")
      print_records();
    else {
      std::cerr << "usage: " << argv[0]
                << " options | retired | highs | docs <md> | records\n";
      return 2;
    }
  } catch (const std::exception& e) {
    std::cerr << "FAIL: " << e.what() << "\n";
    return 1;
  }
  return 0;
}
