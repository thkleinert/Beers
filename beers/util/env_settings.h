// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The table of every BEERS_* environment variable the code reads,
///         with its kind, the values it accepts and its default, and the
///         state of the entry calls that checked the environment against
///         it: their count and the snapshot of the settings that change the
///         search (beers/util/env_settings.cpp).
///
///         The table is the one description of the variables: the entry
///         points validate the environment with it (environment_error,
///         beers/lp_data/EnvironmentCheck.h), the readers parse with the
///         function of the entry's kind (env_flag.hpp; check_env_settings.py
///         checks that every read in the code uses its entry's kind and
///         default), and solver_options.md's table of the variables is the
///         table printed (the same check compares them).  The settings that
///         change the search are read once per solve into the snapshot of
///         env_snapshot.h, which read_env_snapshot builds from the table.
///
///         Language standard: beers/lp_data/EnvironmentCheck.cpp, a C++11
///         unit, includes this header, so it must stay valid C++11.
// -----------------------------------------------------------------------------

#ifndef BEERS_UTIL_ENV_SETTINGS_H
#define BEERS_UTIL_ENV_SETTINGS_H 1

#include <beers/util/env_snapshot.h>

#include <string>
#include <vector>

namespace beers { class EnvironmentCheck; }

namespace beers { namespace util {

  enum class EnvKind
  {
    kSwitch,        ///< on/true/yes, off/false/no or an integer (0 = off)
    kInteger,       ///< a base-10 integer in [min, max]
    kNumber,        ///< a finite number in [min, max] (min_open: > min)
    kText,          ///< a file name or other text, not empty
    kIntegerList,   ///< comma-separated integers in [min, max]
    kSlowLog,       ///< seconds >= 0, optionally followed by ",bt"
    kDumpSelection, ///< the BEERS_LP_DUMP grammar (lp_request_dump.md)
    kTestProgram,   ///< read by a test program only; the solver ignores it
    kCMakeHint,     ///< a CMake package hint (find_package(beers) reads
                    ///< BEERS_ROOT from the environment);
                    ///< accepted with any value, read by nothing here
  };

  /// When the solver reads a variable.
  enum class EnvRead
  {
    kAtUse,     ///< where it is used (the diagnostics and test hooks)
    kPerSolve,  ///< once per solve, into the snapshot (env_snapshot.h)
  };

  struct EnvSetting
  {
    const char* name;
    EnvKind kind;
    const char* default_value;  ///< as the documentation shows it
    double min;
    double max;
    bool min_open;              ///< kNumber: the value must exceed min
    EnvRead read = EnvRead::kAtUse;
  };

  /// Every BEERS_* variable the code reads, in name order.
  const std::vector<EnvSetting>& env_settings();

  /// The entry of `name`, nullptr when it is not in the table.
  const EnvSetting* find_env_setting(const std::string& name);

  /// The kind's name as the documentation's table shows it ("switch",
  /// "integer", ...).
  const char* env_kind_name(EnvKind kind);

  /// What a value of the setting must be, as the error message and the
  /// documentation say it ("a switch (...)", "an integer >= 0", ...).
  std::string env_setting_accepts(const EnvSetting& s);

  /// True iff `x` is a finite number in the range of `s`.
  bool env_setting_in_range(const EnvSetting& s, double x);

  /// When the solver reads the setting, as the documentation's table shows
  /// it: "per solve", "at use", or "-" for a variable the solver does not
  /// read (a test program's, the CMake package hint).
  const char* env_setting_read(const EnvSetting& s);

  /// The kPerSolve settings of the environment as it is now: each read by
  /// its kind's reader (env_flag.hpp), the table's default where it is
  /// unset.  The entry call of a solve takes the solve's snapshot with it
  /// (EnvironmentCheck); env_snapshot() returns that one.
  EnvSnapshot read_env_snapshot();

  /// The count of the entry calls alive whose check of the environment
  /// found nothing, and the snapshot they share (beers_env_validated(),
  /// env_snapshot()).  Only EnvironmentCheck
  /// (beers/lp_data/EnvironmentCheck.h), which opens and closes them in
  /// pairs, can change it.
  class EnvEntries
  {
    friend class ::beers::EnvironmentCheck;
    /// When such an entry call is alive, counts one more and returns
    /// true; otherwise changes nothing and returns false.
    static bool join();
    /// Counts a passed check; the first one alive takes the snapshot
    /// (read_env_snapshot()), which the others share.
    static void open();
    /// Ends a counted entry; the last one alive releases the snapshot.
    static void close();
  };
}}  // namespace beers::util

#endif  // BEERS_UTIL_ENV_SETTINGS_H
