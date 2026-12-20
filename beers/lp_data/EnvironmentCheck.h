// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The validation of the whole environment against the table of the
///         BEERS_* variables (beers/util/env_settings.h) and the retired
///         names (RetiredEnvironment.h), and the check each entry point
///         holds for its call (beers/lp_data/EnvironmentCheck.cpp).
///
///         Language standard: Highs.cpp and HighsInterface.cpp, C++11
///         units, include this header for the entry check, so it must stay
///         valid C++11.
// -----------------------------------------------------------------------------

#ifndef BEERS_LP_DATA_ENVIRONMENT_CHECK_H
#define BEERS_LP_DATA_ENVIRONMENT_CHECK_H 1

#include <beers/util/env_settings.h>

#include <string>

namespace beers {

  /// "" when `value` is a valid value of `s`; otherwise the reason, which
  /// follows `NAME='VALUE'` in the error ("is not an integer >= 0").
  std::string env_setting_problem(const util::EnvSetting& s,
                                  const char* value);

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
  /// search (env_snapshot.h), which every passed check alive then shares
  /// (util::EnvEntries, env_settings.h).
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
}  // namespace beers

#endif  // BEERS_LP_DATA_ENVIRONMENT_CHECK_H
