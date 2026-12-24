// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

/**@file beers/bnb/DeferredSolution.h
 * @brief A solution that LpRelaxation holds back while its
 * shared writes are deferred.
 */
#ifndef BEERS_BNB_DEFERRED_SOLUTION_H_
#define BEERS_BNB_DEFERRED_SOLUTION_H_

#include <vector>

// An incumbent candidate an LP found while its shared writes are deferred
// (parallel root probe, see LpRelaxation::setDeferredSharedWrites).
// `checked`: the rounding path's point, handed to addIncumbent with its
// objective; otherwise a point for trySolution (unbounded-LP path).
struct DeferredSolution {
  std::vector<double> x;
  double objective;
  int source;
  bool checked;
};

#endif  // BEERS_BNB_DEFERRED_SOLUTION_H_
