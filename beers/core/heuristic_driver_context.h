// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  HeuristicDriverContext: the parts of the KKT heuristics every
///         driver shares -- the budget, the latches, the results table, the
///         options, the facts and the candidate injector.  KktHeuristics
///         builds one beside its drivers and hands it to each of them
///         (greedy_driver.h, dvs_driver.h, padm_driver.h,
///         user_heuristic_host.h) and to the root heuristic pass; it holds
///         references only, so every driver works on the same objects.
// -----------------------------------------------------------------------------

#ifndef BEERS_HEURISTIC_DRIVER_CONTEXT_H
#define BEERS_HEURISTIC_DRIVER_CONTEXT_H 1

#include <beers/core/candidate_injector.h>
#include <beers/core/heuristic_budget.h>
#include <beers/core/heuristic_facts.h>
#include <beers/core/heuristic_latches.h>
#include <beers/core/heuristic_options.h>
#include <beers/core/heuristic_results.h>

namespace beers { namespace core {
  struct HeuristicDriverContext
  {
      HeuristicBudget&        budget;
      HeuristicLatches&       latches;
      HeuristicResults&       results;
      const HeuristicOptions& options;
      HeuristicFacts&         facts;
      CandidateInjector&      injector;
  };

}}  // namespace beers::core

#endif  // BEERS_HEURISTIC_DRIVER_CONTEXT_H
