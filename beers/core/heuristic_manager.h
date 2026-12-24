// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  HeuristicManager: every piece of ROOT/NODE heuristic state the KKT
///         solve carries.  KktHeuristics is a stateless behaviour view, so
///         this struct owns all of it, in parts:
///           budget    the time/effort budget accounting (heuristic_budget.h)
///           latches   the one-shot latches: which engines are on, which
///                     have run, the node kill switch (heuristic_latches.h)
///           results   the root heuristics table (heuristic_results.h)
///           padm, greedy, rounding, dvs, user
///                     the state of one engine each
///                     (heuristic_engine_state.h)
///         and next to them the run's heuristic options, resolved once
///         (heuristic_options.h), and the facts every engine reads
///         (effective bounds, leader twins; heuristic_facts.h, which also
///         holds RoundPoints, the round of a run).
///
///         The heuristics remain KKT-SPECIFIC by nature, not by accident:
///         every candidate is a KKT-space vector [x, y | lambda, mu] in the
///         reformulation's exact column layout, injection goes through the
///         KKT MIP's acceptance gate, and greedy must package duals onto
///         the model's C1.d representatives.  Generic MIP heuristics live
///         inside the MIP solver itself.
///
///         SolverHeuristics (solver_heuristics.h) owns one HeuristicManager
///         (`heur_`) and re-exports the nested types (PadmRootOptions,
///         HeurResult).
// -----------------------------------------------------------------------------

#ifndef BEERS_HEURISTIC_MANAGER_H
#define BEERS_HEURISTIC_MANAGER_H 1

#include <algorithm>
#include <chrono>
#include <condition_variable>
#include <cstdlib>
#include <deque>
#include <exception>
#include <functional>
#include <iomanip>
#include <iostream>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_set>
#include <vector>

#include "beers/lp_data/Highs.h"
#include "beers/lp_iface/BeersObjectLp.h"

#include <beers/core/bilevel_greedy.h>
#include <beers/core/bilevel_heuristic.h>
#include <beers/core/bilevel_rounding.h>
#include <beers/core/dual_vertex_search.h>
#include <beers/core/heuristic_budget.h>
#include <beers/core/heuristic_engine_state.h>
#include <beers/core/heuristic_facts.h>
#include <beers/core/heuristic_latches.h>
#include <beers/core/heuristic_options.h>
#include <beers/core/heuristic_results.h>
#include <beers/core/strategy_cuts.h>
#include <beers/util/det_effort.hpp>
#include <beers/util/env_flag.hpp>
#include <beers/data/instance_data.h>
#include <beers/padm/padm_heuristic.h>
#include <beers/padm/padm_reformulation.h>

namespace beers { namespace core {

  struct HeuristicManager
  {
    using Real        = double;
    using Index       = int;
    using Count       = int;
    using RealVector  = std::vector<Real>;
    using InstanceData =
      beers::util::InstanceData;
    using PadmProblem =
      beers::padm_heuristic::PadmReformulation;
    using GreedyHeuristic = greedy::BilevelGreedy;

      // The run's heuristic options, resolved once by
      // SolverHeuristics::setup_root_heuristics (heuristic_options.h).
      HeuristicOptions options;
      using PadmRootOptions = ::beers::core::PadmRootOptions;

      // Decide which root engines run and under what gates, from the
      // instance's coupling shape and the PADM options.  Call once, before
      // the first hook fire.  Every value it writes is this struct's own
      // state; the reformulation only supplies the instance.
      void
      configure_root_engines(const InstanceData& data,
                             const PadmRootOptions& opts,
                             const util::FeatureControlFields& features);
      // The effective bounds and the leader twins every engine reads
      // (heuristic_facts.h); a run's point-in-hand test is on its round,
      // RoundPoints.
      HeuristicFacts facts;

      HeuristicBudget  budget;
      HeuristicLatches latches;
      HeuristicResults results;
      using HeurResult = HeuristicResults::HeurResult;

      PadmState          padm;
      GreedyState        greedy;
      RoundingState      rounding;
      DvsState           dvs;
      UserHeuristicState user;

      // The strategy-cut diagnostic (BEERS_STRATCUT_DIAG; strategy_cuts.h).
      strategy_cuts::FamilyCutDiagnostic stratcut_diag;
  };

}}  // namespace beers::core

#endif  // BEERS_HEURISTIC_MANAGER_H
