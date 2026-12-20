// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

/**
 *  @file   root_primal.hpp
 *  @brief  Configuration of the root primal stack's MIP side:
 *          complementarity RINS (CLNS), plus the DVS wall factor and the
 *          root-primal log gate.  The dual-vertex search's caps and walk
 *          parameters are heuristic options (beers/core/heuristic_options.h).
 *
 *  DEFAULT ON.  Each part has its own feature control (feature_controls.h:
 *  bilevel_dvs_seeded, bilevel_dvs_root_lp, bilevel_dvs_no_point,
 *  bilevel_clns, bilevel_root_dual_overlay), each a DISABLE switch.  The
 *  budgets and gates without a control are fixed at the shipped values.  Mechanisms and measurements:
 *  docs/heuristics.md ("Root primal stack").
 *
 *  Budgets (`*_time`) are budget seconds: EFFORT
 *  seconds under BEERS_DETERMINISTIC (the default), wall seconds otherwise.
 */
#ifndef BEERS_BNB_ROOT_PRIMAL_HPP_
#define BEERS_BNB_ROOT_PRIMAL_HPP_

#include <cstdint>
#include <cstdlib>
#include <string>
#include <vector>

#include <beers/util/env_flag.hpp>

namespace beers { namespace core {

/// Last-resort wall clamp of a DVS call in wall mode (BEERS_DETERMINISTIC=0):
/// at most max(1, factor x cap) + 0.05 s of wall (dvs_budget_mode).  Under
/// BEERS_DETERMINISTIC (the default) DVS stops on its work model and the -t
/// deadline only, and CLNS checks only the -t deadline: neither applies this
/// factor (docs/determinism.md, "Known remaining wall stops").  At 2-3 it
/// fired in normal operation and made root hits load-dependent.
constexpr double kHeurWallFactor = 5.0;

struct RootPrimalConfig
{
  // DEFAULT ON.  The fields are fixed (the switches are feature controls);
  // the dual-vertex search's caps and walk parameters are the heuristic
  // options' (HeuristicOptions::LedgerLimits and HeuristicOptions::DvsWalk,
  // beers/core/heuristic_options.h).  The values here and there are
  // the shipped configuration, certified on the 434-instance curated set
  // (352 = 352 solved, 0 objective disagreements, -1.28% wall,
  // node-0 incumbent equal to the best known on 294 of 359 scored against
  // 219; clns_time 1.0: 352 = 352, root
  // optimum 272 -> 277 of 299, sgeo(1) 1.37 v 1.36).  There is no umbrella
  // switch.
  int64_t clns_nodes = 2000;        // node limit per rung
  // Budget of the whole ladder without a heuristic ledger (a hook that has
  // none); with one, the ledger's HeuristicOptions::LedgerLimits::clns_cap
  // (the same 1.0, measured: root optimum 272 -> 277 of 299).
  double clns_time = 1.0;
  // Unpin fractions of the ladder.
  std::vector<double> clns_ladder{0.0, 0.1, 0.25, 0.5};
};

inline const RootPrimalConfig&
root_primal_config()
{
  // The shipped values.
  static const RootPrimalConfig cfg;
  return cfg;
}

// Per-call cost lines ([dvs*], [clns], [root-overlay], [root-stack]): with
// -V or BEERS_ROOT_PRIMAL_LOG=1, like every other bracket-tagged diagnostic.
// The -V part is the running solve's (beers_verbose()).
inline bool
root_primal_log()
{
  if (::beers::util::beers_verbose()) return true;
  static const bool on =
      ::beers::util::beers_env_on("BEERS_ROOT_PRIMAL_LOG", false);
  return on;
}

}}  // namespace beers::core

#endif  // BEERS_BNB_ROOT_PRIMAL_HPP_
