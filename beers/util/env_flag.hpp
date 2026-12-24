// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The readers of the BEERS_* environment variables: the one read
///         (beers_env_value) and one parse per kind of value -- a switch
///         (beers_env_on, beers_env_switch), an integer
///         (beers_env_integer), a number (beers_env_number) -- with the
///         syntax that beers/lp_data/EnvironmentCheck.cpp validates.  The
///         entry points refuse a malformed value before any solve
///         (EnvironmentCheck, beers/lp_data/EnvironmentCheck.h), so a reader
///         does not report one: a reader that meets one inside a validated
///         entry call is an internal error (assert); outside one it cannot
///         know and returns the default.  A reader checks syntax only; the
///         range of a value is the validation's.
// -----------------------------------------------------------------------------

#ifndef BEERS_UTIL_ENV_FLAG_HPP
#define BEERS_UTIL_ENV_FLAG_HPP 1

#include <algorithm>
#include <cassert>
#include <cctype>
#include <cerrno>
#include <climits>
#include <cstdlib>
#include <string>

#include "util/ClassicLocale.h"

namespace beers { namespace util {
  /// The value of the environment variable `name`, nullptr when it is
  /// unset.  Every read of a BEERS_* variable by the library and the
  /// executable goes through this function, except the BEERS_LP_* names:
  /// the node-LP engine (which includes nothing outside beers/lp) and its
  /// adapter read those from the engine's snapshot (beers/lp/Env.cpp),
  /// taken when the first engine or adapter LP is built.
  inline const char* beers_env_value(const char* name)
  {
    return std::getenv(name);
  }

  /// True while an entry call whose check of the environment found nothing
  /// is alive (EnvironmentCheck, beers/lp_data/EnvironmentCheck.h); defined in
  /// beers/util/env_settings.cpp.
  bool beers_env_validated();

  /// `NAME='VALUE'`, the one way a message names a variable and its value:
  /// control characters are shown as '?', and a value longer than 40
  /// characters keeps its first and its last 18 characters around "...",
  /// so the message stays one short line and a path keeps its end.
  inline std::string beers_env_quoted(const char* name, const char* value)
  {
    std::string raw(value);
    const std::size_t kKeep = 18;
    if (raw.size() > 40)
      raw = raw.substr(0, kKeep) + "..." + raw.substr(raw.size() - kKeep);
    for (char& c : raw)
      if ((unsigned char)c < 0x20 || (unsigned char)c == 0x7f) c = '?';
    return std::string(name) + "='" + raw + "'";
  }

  /// The switch syntax: case-insensitive on/true/yes or off/false/no, or a
  /// base-10 integer in the range of long (0 is off, any other is on).
  /// Strict: the empty string, whitespace before or after the value and
  /// trailing characters after a number are not a switch.  Returns false
  /// for a value that is not a switch.
  inline bool beers_env_parse_switch(const char* v, bool& on)
  {
    std::string s(v);
    if (s.empty() || std::isspace((unsigned char)s.front()) ||
        std::isspace((unsigned char)s.back()))
      return false;
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return (char)std::tolower(c); });
    if (s == "off" || s == "false" || s == "no") { on = false; return true; }
    if (s == "on" || s == "true" || s == "yes") { on = true; return true; }
    char* end = nullptr;
    errno = 0;
    const long n = std::strtol(s.c_str(), &end, 10);
    if (end != s.c_str() + s.size() || errno == ERANGE) return false;
    on = n != 0;
    return true;
  }

  /// The integer syntax: a base-10 integer with an optional sign, nothing
  /// before or after it (no whitespace), in the range of int.
  inline bool beers_env_parse_integer(const char* v, long& out)
  {
    if (std::isspace((unsigned char)*v)) return false;
    char* end = nullptr;
    errno = 0;
    const long n = std::strtol(v, &end, 10);
    if (end == v || *end != '\0' || errno == ERANGE || n < INT_MIN ||
        n > INT_MAX)
      return false;
    out = n;
    return true;
  }

  /// The number syntax: a decimal number with an optional sign and
  /// exponent, nothing before or after it (no whitespace, no hexadecimal
  /// form); "inf" and "nan" parse, and the validation's range refuses them
  /// where they are not accepted.
  inline bool beers_env_parse_number(const char* v, double& out)
  {
    const char* digits = (*v == '+' || *v == '-') ? v + 1 : v;
    if (std::isspace((unsigned char)*v) ||
        (digits[0] == '0' && (digits[1] == 'x' || digits[1] == 'X')))
      return false;
    char* end = nullptr;
    const double x = classicStrtod(v, &end);
    if (end == v || *end != '\0') return false;
    out = x;
    return true;
  }

  /// A switch: unset means `default_on`.
  inline bool beers_env_on(const char* name, bool default_on)
  {
    const char* v = beers_env_value(name);
    if (!v) return default_on;
    bool on = default_on;
    if (!beers_env_parse_switch(v, on))
      {
        assert(!beers_env_validated() && "a malformed switch passed validation");
        return default_on;
      }
    return on;
  }

  /// A fail-closed switch: how a gate that must not open by accident reads
  /// its variable.  The syntax of beers_env_parse_switch; a value that is
  /// not a switch is kInvalid, and nothing is printed: the caller refuses
  /// and says why.
  enum class EnvSwitch { kUnset, kOff, kOn, kInvalid };
  inline EnvSwitch beers_env_switch(const char* name)
  {
    const char* v = beers_env_value(name);
    if (!v) return EnvSwitch::kUnset;
    bool on = false;
    if (!beers_env_parse_switch(v, on)) return EnvSwitch::kInvalid;
    return on ? EnvSwitch::kOn : EnvSwitch::kOff;
  }

  /// The -V gate.  ONE predicate for every bracket-tagged `[tag] ...`
  /// diagnostic line: the default log shows the phase summaries only (read
  /// instance / presolve / KKT model / extended formulation / root / tree /
  /// report), and -V adds the per-mechanism detail behind them.
  ///
  /// Inside a VerboseScope it is the scope's value, the same on every
  /// thread.  Outside one -- a model built before Solver::solve, or a solver
  /// object (Highs) driven directly -- it is false.  Defined in the library
  /// (log_layout.cpp), so the executable and libbeers share the value.
  bool beers_verbose();

  /// Sets the value beers_verbose() returns for its lifetime, at the entry
  /// of a run: the beers executable's run (from the option bilevel_verbose,
  /// -V), and Solver::print_config_banner and Solver::solve (each from the
  /// option, for its own duration; Solver::run_verbose).  The outermost
  /// scope decides; a scope opened while another is alive changes nothing,
  /// so the executable's scope holds through its solve.  A scope is opened
  /// before the solve starts any thread and closed after they are joined;
  /// the value is an atomic all the same.
  ///
  /// The value is one per process.  Two solves that overlap in time in one
  /// process both run with the value of the scope opened first, whatever
  /// the second one's option says; once the first scope closes, the rest of
  /// the second solve is quiet, as code outside any scope is.  A library
  /// caller's model construction runs between the banner's scope and the
  /// solve's, outside both: it is quiet, unless the caller opens one
  /// VerboseScope around construction and solve, as the executable does.
  class VerboseScope
  {
  public:
    explicit VerboseScope(bool verbose);
    ~VerboseScope();
    VerboseScope(const VerboseScope&) = delete;
    VerboseScope& operator=(const VerboseScope&) = delete;

  private:
    bool owner_ = false;
  };

  /// The BEERS_NODE_PROFILE switch of the node-profile timers and of the
  /// [node-profile] lines in the solving report.  Read on the first call
  /// and kept for the rest of the process, so every site sees the same
  /// answer.
  inline bool beers_node_profile()
  {
    static const bool on = beers_env_on("BEERS_NODE_PROFILE", false);
    return on;
  }

  /// A number: unset means the default.
  inline double beers_env_number(const char* name, double default_value)
  {
    const char* v = beers_env_value(name);
    if (!v) return default_value;
    double x = default_value;
    if (!beers_env_parse_number(v, x))
      {
        assert(!beers_env_validated() && "a malformed number passed validation");
        return default_value;
      }
    return x;
  }

  /// An integer: unset means the default.
  inline int beers_env_integer(const char* name, int default_value)
  {
    const char* v = beers_env_value(name);
    if (!v) return default_value;
    long n = default_value;
    if (!beers_env_parse_integer(v, n))
      {
        assert(!beers_env_validated() && "a malformed integer passed validation");
        return default_value;
      }
    return (int)n;
  }

}}  // namespace beers::util

#endif  // BEERS_UTIL_ENV_FLAG_HPP
