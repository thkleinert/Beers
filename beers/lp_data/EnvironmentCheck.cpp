// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The validation of the environment at the entry points
///         (environment_error) and the check each of them holds
///         (EnvironmentCheck; see EnvironmentCheck.h).
// -----------------------------------------------------------------------------

#include "beers/lp_data/EnvironmentCheck.h"

#include <algorithm>
#include <cmath>
#include <set>
#include <string>
#include <utility>
#include <vector>

#if defined(_WIN32)
#include <stdlib.h>       // _environ
#elif defined(__APPLE__)
#include <crt_externs.h>  // _NSGetEnviron(); macOS headers never declare environ
#else
#include <unistd.h>       // environ
#endif

#include "beers/lp_data/RetiredEnvironment.h"
#include "beers/util/env_flag.hpp"
#include "beers/util/env_settings.h"
#include "beers/util/lp_dump_selection.h"

namespace beers {
  std::string env_setting_problem(const util::EnvSetting& s,
                                  const char* value)
  {
    const std::string not_ = "is not " + util::env_setting_accepts(s);
    switch (s.kind)
      {
      case util::EnvKind::kSwitch:
        {
          bool on = false;
          return util::beers_env_parse_switch(value, on) ? "" : not_;
        }
      case util::EnvKind::kInteger:
        {
          long n = 0;
          return util::beers_env_parse_integer(value, n) &&
                         util::env_setting_in_range(s, double(n))
                     ? ""
                     : not_;
        }
      case util::EnvKind::kNumber:
        {
          double x = 0;
          return util::beers_env_parse_number(value, x) &&
                         util::env_setting_in_range(s, x)
                     ? ""
                     : not_;
        }
      case util::EnvKind::kText: return *value ? "" : not_;
      case util::EnvKind::kIntegerList:
        {
          const std::string v(value);
          std::size_t start = 0;
          for (;;)
            {
              const std::size_t comma = v.find(',', start);
              const std::string item = v.substr(start, comma - start);
              long n = 0;
              if (!util::beers_env_parse_integer(item.c_str(), n) ||
                  !util::env_setting_in_range(s, double(n)))
                return not_;
              if (comma == std::string::npos) return "";
              start = comma + 1;
            }
        }
      case util::EnvKind::kSlowLog:
        {
          std::string v(value);
          const std::string bt = ",bt";
          if (v.size() >= bt.size() &&
              v.compare(v.size() - bt.size(), bt.size(), bt) == 0)
            v.resize(v.size() - bt.size());
          double x = 0;
          return util::beers_env_parse_number(v.c_str(), x) &&
                         std::isfinite(x) && x >= 0
                     ? ""
                     : not_;
        }
      case util::EnvKind::kDumpSelection:
        {
          const util::LpDumpSelection d = util::parse_lp_dump_selection(value);
          return d.set && !d.valid ? "is not a dump selection: " + d.error
                                   : "";
        }
      case util::EnvKind::kTestProgram:
      case util::EnvKind::kCMakeHint: return "";
      }
    return "";
  }

  std::string
  environment_error()
  {
    std::set<std::string> retired;
    std::string msg = retired_environment_error(retired);
#if defined(_WIN32)
    char** env = _environ;
#elif defined(__APPLE__)
    char** env = *_NSGetEnviron();
#else
    char** env = environ;
#endif
    std::vector<std::pair<std::string, std::string>> set;
    for (; env && *env; ++env)
      {
        const std::string kv(*env);
        const std::size_t eq = kv.find('=');
        const std::string name = kv.substr(0, eq);
        if (name.rfind("BEERS_", 0) != 0) continue;
        set.emplace_back(name, eq == std::string::npos ? "" : kv.substr(eq + 1));
      }
    std::sort(set.begin(), set.end());
    for (const auto& kv : set)
      {
        const std::string& name = kv.first;
        // A retired name has its own line above.
        if (retired.count(name)) continue;
        const util::EnvSetting* s = util::find_env_setting(name);
        if (!s)
          {
            msg += "Error: the environment variable " + name +
                   " is not a setting of Beers; unset it (solver_options.md "
                   "lists the settings).\n";
            continue;
          }
        const std::string why = env_setting_problem(*s, kv.second.c_str());
        if (!why.empty())
          msg += "Error: " +
                 util::beers_env_quoted(name.c_str(), kv.second.c_str()) +
                 " " + why + ".\n";
      }
    return msg;
  }

  EnvironmentCheck::EnvironmentCheck() : error_(environment_error())
  {
    count_if_valid();
  }

  EnvironmentCheck::EnvironmentCheck(Join)
  {
    if (util::EnvEntries::join())
      {
        counted_ = true;
        return;
      }
    error_ = environment_error();
    count_if_valid();
  }

  void EnvironmentCheck::count_if_valid()
  {
    if (!error_.empty()) return;
    util::EnvEntries::open();
    counted_ = true;
  }

  EnvironmentCheck::~EnvironmentCheck()
  {
    if (counted_) util::EnvEntries::close();
  }
}  // namespace beers
