// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The environment settings that change the search, read once per
///         solve (beers/util/env_settings.cpp builds and holds it).
///
///         The entry call of a solve -- the beers executable's main,
///         Solver::solve, or the solver object's run for a caller that
///         drives it directly -- checks the environment (EnvironmentCheck,
///         beers/lp_data/EnvironmentCheck.h) and, when the check passes and
///         no other entry call is alive, reads these settings into one
///         snapshot.
///         Everything the solve runs reads them from env_snapshot(): its
///         sub-MIPs and nested solves, which pass no entry check of their
///         own, and its worker threads, without a lock (the snapshot does
///         not change while it is alive).  A setting changed during a solve
///         does not change it; the next solve reads the environment again.
///
///         The table of beers/util/env_settings.cpp marks these settings
///         `kPerSolve` and gives their kinds and defaults; the diagnostic
///         settings are read where they are used.
// -----------------------------------------------------------------------------

#ifndef BEERS_UTIL_ENV_SNAPSHOT_H
#define BEERS_UTIL_ENV_SNAPSHOT_H 1

namespace beers { namespace util {

  /// One value per setting, as its kind's reader of env_flag.hpp parses it,
  /// the table's default where the variable is unset.
  struct EnvSnapshot
  {
    double branch_leverage_frac;     ///< BEERS_BRANCH_LEVERAGE_FRAC
    int compl_fbbt_rounds;           ///< BEERS_COMPL_FBBT_ROUNDS
    bool deterministic;              ///< BEERS_DETERMINISTIC
    double dvs_time;                 ///< BEERS_DVS_TIME
    double lambda_cleanup_noncand_w; ///< BEERS_LAMBDA_CLEANUP_NONCAND_W
    int node_heur_dry_max;           ///< BEERS_NODE_HEUR_DRY_MAX
    double padm_probe;               ///< BEERS_PADM_PROBE
    double sd_capbound_mut;          ///< BEERS_SD_CAPBOUND_MUT
    bool sd_gate_mix;                ///< BEERS_SD_GATE_MIX
    bool test_padm_lanes_sequential; ///< BEERS_TEST_PADM_LANES_SEQUENTIAL
    double ticks_per_sec;            ///< BEERS_TICKS_PER_SEC
  };

  /// A copy of the snapshot of the solve that is running: the one its
  /// entry call took, or, when the entry call opened inside another one,
  /// the one the enclosing entry call took.  Every entry call alive holds
  /// the snapshot, one that joins another's included
  /// (EnvironmentCheck::kJoin), so it stays alive while any of them runs.
  /// Two solves that overlap in time in one process share the snapshot of
  /// the one that started first, as they share the verbosity (VerboseScope,
  /// env_flag.hpp).  Outside every entry call -- a model built before
  /// Solver::solve, a component driven directly by a test -- it is the
  /// environment read at this call.  Defined in the library
  /// (beers/util/env_settings.cpp).
  EnvSnapshot env_snapshot();

  /// The snapshot of the running solve itself, nullptr outside every entry
  /// call: the path of the readers called at every budget check
  /// (det_effort.hpp), which read one field without copying the struct.
  const EnvSnapshot* env_snapshot_of_solve();

}}  // namespace beers::util

#endif  // BEERS_UTIL_ENV_SNAPSHOT_H
