// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

/**@file beers/bnb/RootPrimalState.h
 * @brief The state of the Beers primal heuristics that BranchAndBoundData
 * holds across calls: the candidate one-opt's columns, and the
 * complementarity LNS ladder's
 * effort meter, its count of offered points and its flag.  The heuristics'
 * report-only tallies are in MipCounters.
 *
 * The heuristics themselves are members of BranchAndBoundData and
 * HighsPrimalHeuristics in RootPrimal.cpp (runComplementarityLnsLadder,
 * complementarityLns, setupCandidateOneOpt, candidateOneOpt); they read
 * the solver's options, model, bounds and LP.
 */
#ifndef BEERS_BNB_ROOT_PRIMAL_STATE_H_
#define BEERS_BNB_ROOT_PRIMAL_STATE_H_

#include <cstdint>
#include <vector>

#include "util/HighsInt.h"

namespace beers {
namespace bnb {

// Held once per BranchAndBoundData (its root_primal_); a sub-MIP constructs
// its own at the initial values below.  No member is reset during a solve
// except the candidate one-opt's columns, which setupCandidateOneOpt
// rebuilds at every runSetup.  Threads are stated per member.
struct RootPrimalState {
  // Candidate one-opt (bilevel_candidate_one_opt, RootPrimal.cpp): before a
  // candidate point is offered, every integer column with an objective cost
  // that no complementarity pair holds and that is in no row of a row pair
  // moves towards its cheaper bound as far as its rows allow.
  // one_opt_cols_ lists those columns of the current presolved model (empty
  // in sub-MIPs and with the option off) and one_opt_pair_row_ marks the
  // rows of row pairs; setupCandidateOneOpt rebuilds both at every runSetup,
  // on the solving thread before any tree worker runs.  Tree workers read
  // one_opt_cols_ when they offer a point (TreeWorker::addIncumbent).
  // in_one_opt_ marks the offer of a moved point to addIncumbent, which
  // clears it on entry: that offer is not moved again or counted twice, and
  // the points published inside it are offered as usual (solving thread
  // only).
  std::vector<HighsInt> one_opt_cols_;
  std::vector<uint8_t> one_opt_pair_row_;
  bool in_one_opt_ = false;

  // Complementarity LNS (bilevel_clns, HighsPrimalHeuristics::
  // complementarityLns, run by runComplementarityLnsLadder at the root
  // before the tree, on the solving thread).  Cumulative budget units of
  // complementarityLns: the ladder's budget
  // (root_primal_config().clns_time, through the heuristic ledger's
  // admission) is charged with it.
  double clns_effort_ = 0.0;
  // The ladder's ledger grant draws the no-point account (its rows' effort
  // is then the no-point part, MipHeuristicTally::effort_n).
  bool clns_on_n_ = false;
  // Improving points BranchAndBoundData::addIncumbent took to the original
  // space (postsolve, row values, feasibility check): finite, pair-feasible
  // and with an objective below upper_bound, whatever the check then says.
  // A moved one-opt offer counts as its own point.  A non-improving point
  // that is transformed only for an active kCallbackMipSolution is not
  // counted.  complementarityLns charges the points of its search to its
  // effort meter, and the [clns] line prints them.
  // The work on a refused point is not counted either: the finite check over
  // the vector, the pair check, which ends at the first violated pair, and
  // for a pair-feasible point candidateOneOpt, which may compute row
  // activities and still offer nothing.  It computes each row's activity at
  // most once and scans only the one-opt columns, so this is bounded by about
  // one pass over the matrix.  Under mip-lp every node LP whose fractional
  // columns can be rounded offers a point, which the pair check refuses while
  // a pair is violated.
  // The reader takes before/after deltas, so the count stays cumulative:
  // runSetup, which an internal restart calls in the middle of the root
  // evaluation, does not reset it.  addIncumbent runs on the solving thread
  // only (tree workers buffer their points while the parallel lock is on).
  int64_t addinc_transforms_ = 0;
  // Set while the heuristic NodeSearch of complementarityLns runs: that
  // search publishes through addIncumbent, whose improved-incumbent branch
  // would re-enter complementarityRootProbe (nested probe pass), and its
  // nodes are not tree nodes, so they must neither fire the node-cadence
  // user-solution query (the bilevel node heuristics and their dry-streak
  // switch-off) nor consume its cadence counter.  Both are skipped while
  // the flag is set.  Tree workers read it
  // (possiblyQueryExternalSolutionAtNode) while it is false and unwritten.
  bool clns_active_ = false;
};

}  // namespace bnb
}  // namespace beers

#endif  // BEERS_BNB_ROOT_PRIMAL_STATE_H_
