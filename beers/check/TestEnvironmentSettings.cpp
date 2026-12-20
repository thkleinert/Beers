// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The table of the BEERS_* environment variables and the
///         validation at the entry points (beers/lp_data/EnvironmentCheck.h,
///         environment_error):
///
///         kinds     each kind accepts its values and refuses the others
///                   (a switch, an integer and a number in range, text,
///                   an integer list, the slow-log and dump-selection
///                   grammars);
///         names     every table name is BEERS_*, unique and in name order;
///                   the CMake package hint is accepted with any value;
///         validate  environment_error() is empty for a valid environment
///                   and has one line naming the variable, its value and
///                   what is accepted for a malformed value, a value out of
///                   range and an unknown BEERS_* name (the same line for
///                   every name the table does not know, BEERS_VERBOSE
///                   among them); a name outside BEERS_* is not checked;
///         solve     Solver::solve throws std::invalid_argument with that
///                   line before any work, the same solve runs once the
///                   variable is unset, and a malformed BEERS_LP_DUMP is
///                   the solve's exception, not the end of the process;
///         docs      solver_options.md's table of the kinds is the table,
///                   row for row, with when each variable is read (once
///                   per solve or where it is used).
// -----------------------------------------------------------------------------

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <beers/core/kkt_reformulation.h>
#include <beers/core/solver.h>
#include <beers/data/file_handling.hpp>
#include <beers/lp_data/EnvironmentCheck.h>
#include <beers/util/env_settings.h>

#include "TestUtil.hpp"

namespace {

namespace core = beers::core;

using beers_test::quiet::check;

bool contains(const std::string& s, const std::string& part) {
  return s.find(part) != std::string::npos;
}

bool accepts(const char* name, const char* value) {
  const beers::util::EnvSetting* s = beers::util::find_env_setting(name);
  check(s != nullptr, std::string(name) + " is in the table");
  return s && beers::env_setting_problem(*s, value).empty();
}

void testKinds() {
  for (const char* v : {"on", "OFF", "True", "no", "1", "0", "-3", "+2"})
    check(accepts("BEERS_PADM_DEBUG", v), std::string("switch '") + v + "'");
  for (const char* v : {"", " 1", "1 ", "garbage", "1x", "0.5",
                        "99999999999999999999999"})
    check(!accepts("BEERS_PADM_DEBUG", v), std::string("not a switch '") + v + "'");
  for (const char* v : {"0", "2", "8", "2147483647"})
    check(accepts("BEERS_NODE_HEUR_DRY_MAX", v), std::string("integer '") + v + "'");
  for (const char* v : {"-1", "off", "", "1.5", "3x", "2147483648", " 1", "1 ",
                        "0x10"})
    check(!accepts("BEERS_NODE_HEUR_DRY_MAX", v),
          std::string("not an integer >= 0 '") + v + "'");
  check(accepts("BEERS_CUT_DIAG", "2") && !accepts("BEERS_CUT_DIAG", "3"),
        "BEERS_CUT_DIAG is a level from 0 to 2");
  for (const char* v : {"0", "0.3", "1", "1e-3"})
    check(accepts("BEERS_BRANCH_LEVERAGE_FRAC", v), std::string("number '") + v + "'");
  for (const char* v : {"-0.1", "1.5", "nan", "inf", "abc", "", "0.3x", " 0.3",
                        "0.3 ", "0x0.1p0"})
    check(!accepts("BEERS_BRANCH_LEVERAGE_FRAC", v),
          std::string("not a number from 0 to 1 '") + v + "'");
  for (const char* v : {"1", "2.1e8", "1e6"})
    check(accepts("BEERS_TICKS_PER_SEC", v), std::string("rate '") + v + "'");
  for (const char* v : {"0", "-1", "nan", "inf", "2e6x"})
    check(!accepts("BEERS_TICKS_PER_SEC", v), std::string("not a rate '") + v + "'");
  check(accepts("BEERS_WRITE_MODEL", "/tmp/m.mps") &&
            !accepts("BEERS_WRITE_MODEL", ""),
        "a file name is not empty");
  for (const char* v : {"0", "3,7", "0,1,2"})
    check(accepts("BEERS_LP_ITLOG_VARS", v), std::string("list '") + v + "'");
  for (const char* v : {"", "1,", ",1", "x,y", "-1", "1 2"})
    check(!accepts("BEERS_LP_ITLOG_VARS", v), std::string("not a list '") + v + "'");
  for (const char* v : {"0", "0.5", "2,bt"})
    check(accepts("BEERS_LP_SLOW_LOG", v), std::string("slow log '") + v + "'");
  for (const char* v : {"", "abc", "-1", ",bt", "1,bx", "nan"})
    check(!accepts("BEERS_LP_SLOW_LOG", v), std::string("not a slow log '") + v + "'");
  check(accepts("BEERS_LP_DUMP", "/tmp,root:1") &&
            !accepts("BEERS_LP_DUMP", "/tmp,bogus:1") &&
            !accepts("BEERS_LP_DUMP", "/nonexistent-beers-dir,root:1"),
        "dump selection grammar");
  check(accepts("BEERS_ROOT", "/opt/beers") && accepts("BEERS_ROOT", ""),
        "the CMake package hint takes any value");
  check(beers::util::find_env_setting("BEERS_DIR") == nullptr,
        "BEERS_DIR is not a setting");
  check(beers::util::find_env_setting("BEERS_HOME") == nullptr,
        "BEERS_HOME is not a known name");
  check(accepts("BEERS_TEST_LP_PARTS", "anything"),
        "a test program's variable is not checked by the solver");
  std::cout << "kinds: OK\n";
}

void testNames() {
  const auto& table = beers::util::env_settings();
  for (std::size_t i = 0; i < table.size(); ++i) {
    const std::string name = table[i].name;
    check(name.rfind("BEERS_", 0) == 0, name + " is a BEERS_* name");
    if (i > 0)
      check(std::string(table[i - 1].name) < name, name + " is in name order");
  }
  std::cout << "names: OK (" << table.size() << " variables)\n";
}

void testValidate() {
  check(beers::environment_error().empty(),
        "the test environment is valid: " + beers::environment_error());
  struct Case {
    const char* name;
    const char* value;
    const char* line;
  };
  for (const Case c :
       {Case{"BEERS_PADM_DEBUG", "garbage",
             "Error: BEERS_PADM_DEBUG='garbage' is not a switch"},
        Case{"BEERS_DVS_TIME", "abc",
             "Error: BEERS_DVS_TIME='abc' is not a finite number >= 0."},
        Case{"BEERS_DVS_TIME", "-1",
             "Error: BEERS_DVS_TIME='-1' is not a finite number >= 0."},
        Case{"BEERS_NO_SUCH_SETTING", "1",
             "Error: the environment variable BEERS_NO_SUCH_SETTING is not a "
             "setting of Beers"},
        Case{"BEERS_LP_DUMP", "/nonexistent-beers-dir,root:1",
             "is not a dump selection: '/nonexistent-beers-dir' is not an "
             "existing directory."}}) {
    setenv(c.name, c.value, 1);
    const std::string msg = beers::environment_error();
    unsetenv(c.name);
    check(contains(msg, c.line),
          std::string(c.name) + "='" + c.value + "': got '" + msg + "'");
    check(msg.find('\n') == msg.size() - 1,
          std::string(c.name) + ": one line, got '" + msg + "'");
  }
  // A BEERS_* name the table does not know gets the one line of an unknown
  // name, whatever the name.
  for (const char* name :
       {"BEERS_VERBOSE", "BEERS_TEST_PADM_NODE_FREQ", "BEERS_USERSOL_NODE_FREQ",
        "BEERS_PADM_DUAL_RESOLVE", "BEERS_LP_CACHE_MB",
        "BEERS_LP_PERTURB_MAX_ROWS", "BEERS_LP_PROBE_GUARD_RATIO",
        "BEERS_LP_PROBE_GUARD_ITERS", "BEERS_LP_PROBE_GUARD_FLOOR_US",
        "BEERS_HEUR_ROUND_BUDGETED", "BEERS_HEUR_COMPLETION_UNCAPPED",
        "BEERS_HEUR_POOL_FRAC", "BEERS_NODE_HEUR_START", "BEERS_CUTUSE_WINDOW",
        "BEERS_CUTUSE_MINFRAC", "BEERS_FACE_CANON_ITERS"}) {
    check(beers::util::find_env_setting(name) == nullptr,
          std::string(name) + " is a setting");
    setenv(name, "1", 1);
    const std::string msg = beers::environment_error();
    unsetenv(name);
    check(msg == std::string("Error: the environment variable ") + name +
                     " is not a setting of Beers; unset it (solver_options.md "
                     "lists the settings).\n",
          std::string(name) + ": got '" + msg + "'");
  }
  // A name outside BEERS_* is not checked, whatever its value.
  for (const char* name : {"HBS_LAMBDA_PROBE", "HIGHS_COMPL_PROP",
                           "PADM_SOLVER_LOG", "ENV_SETTINGS_TEST_FOREIGN"}) {
    setenv(name, "garbage", 1);
    const std::string msg = beers::environment_error();
    unsetenv(name);
    check(msg.empty(), std::string(name) + ": refused, got '" + msg + "'");
  }
  // The echoed value: control characters masked, a long value keeps both
  // ends.
  {
    const std::string value = std::string("/a\tb/") + std::string(100, 'x') + "/end.mps";
    setenv("BEERS_WRITE_MODEL", value.c_str(), 1);
    setenv("BEERS_PADM_DEBUG", value.c_str(), 1);
    const std::string msg = beers::environment_error();
    unsetenv("BEERS_WRITE_MODEL");
    unsetenv("BEERS_PADM_DEBUG");
    check(contains(msg, "BEERS_PADM_DEBUG='/a?b/" + std::string(13, 'x') + "..." +
                            std::string(10, 'x') + "/end.mps'"),
          "long value cut in the middle, got '" + msg + "'");
  }
  check(beers::environment_error().empty(), "valid again once unset");
  std::cout << "validate: OK\n";
}

// "" when the solve ran, else the exception's message.
std::string solve(const std::string& path) {
  try {
    core::KktReformulation problem(
        beers::util::FileHandling::get_mps_filename(path),
        beers::util::FileHandling::get_aux_filename(path),
        core::RelaxationMode::LP_LP);
    core::Solver solver(problem);
    core::Solver::Options options;
    beers_test::set_option(options, "time_limit", 60.0);
    beers_test::set_option(options, "output_flag", "false");
    solver.solve(options);
    return "";
  } catch (const std::invalid_argument& e) {
    return e.what();
  }
}

void testSolve(const std::string& path) {
  check(solve(path).empty(), "the instance solves with a valid environment");
  struct Case {
    const char* name;
    const char* value;
  };
  // After a valid solve: the environment counts as validated only during an
  // entry call, so an unknown name (BEERS_VERBOSE, BEERS_NO_SUCH_SETTING) or
  // a malformed value set before the next solve is that solve's exception,
  // not an internal error (an assert in an assert build).
  for (const Case c : {Case{"BEERS_VERBOSE", "garbage"},
                       Case{"BEERS_NO_SUCH_SETTING", "1"},
                       Case{"BEERS_PADM_DEBUG", "garbage"},
                       Case{"BEERS_COMPL_FBBT_ROUNDS", "-5"},
                       Case{"BEERS_LP_DUMP", "/nonexistent-beers-dir,root:1"}}) {
    setenv(c.name, c.value, 1);
    const std::string msg = solve(path);
    unsetenv(c.name);
    check(contains(msg, c.name),
          std::string(c.name) + ": Solver::solve throws naming it, got '" + msg + "'");
    check(msg.find(c.name) == msg.rfind(c.name),
          std::string(c.name) + ": named once, got '" + msg + "'");
  }
  check(solve(path).empty(), "the instance solves after the variables were unset");
  std::cout << "solve: OK\n";
}

void testDocs(const std::string& path) {
  std::ifstream in(path);
  check(bool(in), "cannot read " + path);
  std::vector<std::string> rows;
  bool inside = false;
  for (std::string line; std::getline(in, line);) {
    if (line == "<!-- env-settings-table:begin -->") inside = true;
    else if (line == "<!-- env-settings-table:end -->") inside = false;
    else if (inside && line.rfind("| `", 0) == 0) rows.push_back(line);
  }
  const auto& table = beers::util::env_settings();
  check(rows.size() == table.size(),
        "solver_options.md prints " + std::to_string(rows.size()) +
            " rows, the table has " + std::to_string(table.size()));
  for (std::size_t i = 0; i < table.size() && i < rows.size(); ++i) {
    const beers::util::EnvSetting& e = table[i];
    const std::string want = std::string("| `") + e.name + "` | " +
                             beers::util::env_kind_name(e.kind) + " | " +
                             beers::util::env_setting_accepts(e) + " | " +
                             e.default_value + " | " +
                             beers::util::env_setting_read(e) + " |";
    check(rows[i] == want, "solver_options.md row '" + rows[i] +
                               "', the table gives '" + want + "'");
  }
  std::cout << "docs: OK\n";
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 3) {
    std::cerr << "usage: " << argv[0] << " <instance> <solver_options.md>\n";
    return 2;
  }
  testKinds();
  testNames();
  testValidate();
  testDocs(argv[2]);
  testSolve(argv[1]);
  return beers_test::failures ? 1 : 0;
}
