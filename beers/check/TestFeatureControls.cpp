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
//   highs    a model with complementarity pairs, a plain LP and a plain MIP
//            solved directly through Highs::run, and Highs::presolve of
//            the plain MIP, refuse an unknown BEERS_* name (BEERS_VERBOSE
//            among them), a malformed value and a value out of range with an
//            error status (a solve error for the model); a well-formed value
//            and a name outside BEERS_* (HBS_LAMBDA_PROBE, a foreign name)
//            solve to the objective of the run without them; a refused second solve of one object leaves no
//            solution (an LP keeps its basis); a refused presolve,
//            postsolve and ray request keep the model status; inside an
//            entry call that has passed its check, a solve does not check
//            again.
//   docs     every control has one row, with its type and default, in the
//            feature-control table of solver_options.md, and that table
//            names no other option.  Every other bilevel_* option has one
//            row, with its type, default and range, in the table "HiGHS
//            options added by the fork", and that table names no other
//            option.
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
  check(beers::environment_error().empty(),
        "the test environment is not valid: " + beers::environment_error());
  double objective = 0;
  check(solve_small(SmallModel::kPair, objective) == HighsStatus::kOk &&
            objective == -1,
        "the pair model does not solve to -1");
  // An unknown BEERS_* name (one that is not a setting, BEERS_VERBOSE
  // included), a malformed switch and a number out of its range stop every
  // solve and the presolve (environment_error).
  struct Setting {
    const char* env;
    const char* value;
  };
  for (const Setting setting :
       {Setting{"BEERS_VERBOSE", "1"},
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
  // A name outside BEERS_* is not checked: an old-style name and a foreign
  // one solve every model to the objective of the run without them.
  for (const Setting setting :
       {Setting{"HBS_LAMBDA_PROBE", "0"}, Setting{"HIGHS_COMPL_PROP", "0"},
        Setting{"FEATURE_CONTROLS_TEST_FOREIGN", "garbage"}}) {
    const std::string env = setting.env;
    setenv(setting.env, setting.value, 1);
    check(beers::environment_error().empty(),
          env + ": refused by the check: " + beers::environment_error());
    check(solve_small(SmallModel::kPair, objective) == HighsStatus::kOk &&
              objective == -1,
          env + ": the pair model does not solve to -1");
    check(solve_small(SmallModel::kLp, objective) == HighsStatus::kOk &&
              objective == -1.5,
          env + ": the plain LP does not solve to -1.5");
    check(solve_small(SmallModel::kMip, objective) == HighsStatus::kOk &&
              objective == -1.5,
          env + ": the plain MIP does not solve to -1.5");
    check(solve_small(SmallModel::kMip, objective, nullptr,
                      /*presolve_only=*/true) == HighsStatus::kOk,
          env + ": the plain MIP was not presolved");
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

// The rows of the "## Feature controls" table:
//   | `name` | type | default | literature | ...
static void test_docs(const std::string& path) {
  std::ifstream in(path);
  check(bool(in), "cannot read " + path);
  std::string line;
  bool in_section = false;
  std::set<std::string> seen;
  const std::regex row(
      R"(^\|\s*`([a-z0-9_]+)`\s*\|\s*([^|]*?)\s*\|\s*([^|]*?)\s*\|)");
  while (std::getline(in, line)) {
    if (line.rfind("## ", 0) == 0) in_section = line == "## Feature controls";
    std::smatch m;
    if (!in_section || !std::regex_search(line, m, row)) continue;
    const std::string name = m[1];
    const beers::FeatureControl* c = beers::find_feature_control(name);
    check(c != nullptr, path + ": row for " + name + ", which is no option");
    check(seen.insert(name).second, path + ": two rows for " + name);
    if (!c) continue;
    const std::string type =
        c->type == beers::FeatureControlType::kBool     ? "bool"
        : c->type == beers::FeatureControlType::kString ? "string"
        : "mask 0-" + std::to_string((long long)c->mask_max);
    check(m[2] == type, path + ": " + name + " has type '" + m[2].str() +
                            "', the option is '" + type + "'");
    check(m[3] == beers::feature_control_default(*c),
          path + ": " + name + " has default '" + m[3].str() +
              "', the option has '" + beers::feature_control_default(*c) + "'");
  }
  for (const beers::FeatureControl& c : beers::feature_controls())
    check(seen.count(c.name) == 1,
          path + ": no row for the option " + std::string(c.name));
  std::cout << "docs: " << seen.size() << " rows OK\n";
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
    else if (mode == "highs")
      test_highs();
    else if (mode == "docs" && argc > 2)
      test_docs(argv[2]);
    else if (mode == "records")
      print_records();
    else {
      std::cerr << "usage: " << argv[0]
                << " options | highs | docs <md> | records\n";
      return 2;
    }
  } catch (const std::exception& e) {
    std::cerr << "FAIL: " << e.what() << "\n";
    return 1;
  }
  return 0;
}
