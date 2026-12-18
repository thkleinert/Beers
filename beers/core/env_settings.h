// -----------------------------------------------------------------------------
/// @file
/// @brief  The table of every BEERS_* environment variable the code reads,
///         with its kind, the values it accepts and its default, and the
///         validation of the whole environment against it
///         (beers/core/env_settings.cpp).
///
///         The table is the one description of the variables: the entry
///         points validate the environment with it (environment_error,
///         below), the readers parse with the function of the
///         entry's kind (env_flag.hpp; check_env_settings.py checks that
///         every read in the code uses its entry's kind and default), and
///         solver_options.md's table of the variables is the table printed
///         (the same check compares them).  The settings that change the
///         search are read once per solve into the snapshot of
///         beers/util/env_snapshot.h, which read_env_snapshot builds from
///         the table.
///
///         Language standard: the library builds beers/core/ as C++17 and
///         beers/forked/lp_data/ as C++11, and Highs.cpp and
///         HighsInterface.cpp include this header for the entry check, so it
///         must stay valid C++11.
// -----------------------------------------------------------------------------

#ifndef BEERS_CORE_ENV_SETTINGS_H
#define BEERS_CORE_ENV_SETTINGS_H 1

#include <beers/util/env_snapshot.h>

#include <string>
#include <vector>

namespace beers { namespace core {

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

  /// "" when `value` is a valid value of `s`; otherwise the reason, which
  /// follows `NAME='VALUE'` in the error ("is not an integer >= 0").
  std::string env_setting_problem(const EnvSetting& s, const char* value);

  /// When the solver reads the setting, as the documentation's table shows
  /// it: "per solve", "at use", or "-" for a variable the solver does not
  /// read (a test program's, the CMake package hint).
  const char* env_setting_read(const EnvSetting& s);

  /// The kPerSolve settings of the environment as it is now: each read by
  /// its kind's reader (env_flag.hpp), the table's default where it is
  /// unset.  The entry call of a solve takes the solve's snapshot with it
  /// (EnvironmentCheck); env_snapshot() returns that one.
  util::EnvSnapshot read_env_snapshot();

  /// The whole environment checked against the table of the BEERS_*
  /// variables (env_settings.h), after retired_environment_error()'s lines:
  /// one line per variable whose value its kind does not accept, a number
  /// out of its range included, and per BEERS_* name the table does not
  /// know.  Empty when the environment is valid.  Each entry point calls it
  /// before any solve and stops on a non-empty result: the executable's
  /// main (exit status 1), Solver::solve (std::invalid_argument), and,
  /// outside every other entry call, Highs::run, Highs::presolve,
  /// Highs::postsolve and the solve of a ray request (kError).
  std::string environment_error();

  /// One entry point's check of the environment, held for the entry call:
  /// the constructor runs environment_error(); when it finds nothing, the
  /// environment counts as validated (beers_env_validated(), env_flag.hpp)
  /// until the object is destroyed.  A passed check that opens while no
  /// other is alive takes the snapshot of the settings that change the
  /// search (env_snapshot.h), which every passed check alive then shares.
  /// The executable's main and Solver::solve each hold one; the Highs
  /// entries hold a joining one (kJoin), so a nested solve does not check
  /// again and holds the snapshot of the entry call it runs in.  The state
  /// holds while any of them is alive.  Outside every
  /// entry call nothing is validated, and a reader that meets a malformed
  /// value returns its default (a library caller may change the
  /// environment between calls).
  class EnvironmentCheck
  {
  public:
    EnvironmentCheck();
    /// The check of an entry that may run inside another entry call (the
    /// Highs entries): while a passed check is alive, it joins that call
    /// without checking again and holds the shared snapshot until it is
    /// destroyed; otherwise it is the full check.  The two are decided in
    /// one step, so a check that closes meanwhile cannot release the
    /// snapshot under it.
    enum Join { kJoin };
    explicit EnvironmentCheck(Join);
    ~EnvironmentCheck();
    EnvironmentCheck(const EnvironmentCheck&) = delete;
    EnvironmentCheck& operator=(const EnvironmentCheck&) = delete;
    /// environment_error()'s lines; empty when the environment is valid.
    const std::string& error() const { return error_; }

  private:
    void count_if_valid();
    std::string error_;
    bool counted_ = false;
  };
}}  // namespace beers::core

#endif  // BEERS_CORE_ENV_SETTINGS_H
