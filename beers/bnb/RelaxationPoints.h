// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

/**@file beers/bnb/RelaxationPoints.h
 * @brief The relaxation point a stock heuristic leaves for the completion
 * (bilevel_relaxation_heuristics): a point that satisfies the rows, bounds
 * and integer columns of a pair model but violates a pair.  It is never an
 * incumbent; the completion computes the follower's response to its leader
 * part.  Docs: beers/docs/heuristics.md, "Stock heuristics".
 */
#ifndef BEERS_BNB_RELAXATION_POINTS_H_
#define BEERS_BNB_RELAXATION_POINTS_H_

#include <vector>

#include "lp_data/HConst.h"

namespace beers {
namespace bnb {

// The best relaxation point of one stock heuristic call.  The call's
// StockHeuristicScope opens it empty and closes it, so a point of any other LP
// solve does not enter; completeRelaxationPoint hands it over and drops it.
struct RelaxationPoint {
  bool open = false;
  std::vector<double> point;  // empty: none
  double objective = kHighsInf;

  void offer(const std::vector<double>& sol, double obj) {
    if (!open || !(obj < objective)) return;
    point = sol;
    objective = obj;
  }
};

}  // namespace bnb
}  // namespace beers

#endif  // BEERS_BNB_RELAXATION_POINTS_H_
