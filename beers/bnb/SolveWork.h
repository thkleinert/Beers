// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

/**@file beers/bnb/SolveWork.h
 * @brief The solve's own work W: the LP work of the whole solve with every
 * heuristic's work excluded, in the LP work units of
 * BeersObjectLp::accountWork() (the simplex ticks plus the IPX and crossover
 * work; BEERS_TICKS_PER_SEC of them make one effort second).
 *
 * Each LP that counts as the solve's own work books into one account here
 * (BeersObjectLp::setWorkAccount) at the end of each of its solves and
 * before each model load; reading W adds up the accounts and costs nothing
 * per simplex iteration.  The analytic centre's IPX solve books into the
 * master worker's tally (BranchAndBoundData::bookAnalyticCenterWork).  An LP
 * copy starts without an account, so the LP copies of the heuristics (the
 * stock dives, CLNS, the feasibility pump),
 * their sub-MIPs and every LP of the bilevel heuristics stay out of W by
 * construction.  The accounts, by owner (beers/docs/determinism.md, "The
 * solve's own work"):
 *   - a tree worker's joint LP (the root LP, the separation re-solves,
 *     strong branching, the node LPs and the lambda-probe re-solves), its
 *     face LPs, its lambda clean-up LPs and its leaf lambda completions:
 *     the worker's LpWorkTally (workers[i]);
 *   - the complementarity probe LPs (serial, side workers, the sniff LP):
 *     `probe`;
 *   - the integer cut phase's copy of the root LP: `root_cuts`;
 *   - the strong-duality root block's LPs: `sd_root`;
 *   - the root LP race: only the work of the participant whose answer is
 *     used is booked; a lane whose basis is used into `root_race`, a dual
 *     whose answer is used into its own account, the others nowhere
 *     (LpRelaxation::bookRaceWork).
 * Not in W: MIP presolve and the separators' own work (neither books any
 * work), domain propagation (counted in its own units), the repair LPs of
 * the acceptance gate, the root lambda overlay, the user-solution dual
 * repair and the relaxation verdict LP of decideUnboundedOrInfeasible.
 */
#ifndef BEERS_BNB_SOLVE_WORK_H_
#define BEERS_BNB_SOLVE_WORK_H_

#include <deque>
#include <vector>

namespace beers {
namespace bnb {

// The accounts of one tree worker's LPs (LpRelaxation::setWorkTally):
// the joint LP, the face lane, the lambda clean-up and the leaf lambda
// completion.  Written by the thread that solves the worker's LPs only.
struct LpWorkTally {
  double lp = 0.0;
  double face = 0.0;
  double cleanup = 0.0;
  double completion = 0.0;
  double total() const { return lp + face + cleanup + completion; }
  LpWorkTally& operator+=(const LpWorkTally& o) {
    lp += o.lp;
    face += o.face;
    cleanup += o.cleanup;
    completion += o.completion;
    return *this;
  }
};

// W split by part, in LP work units (BranchAndBoundData::solveWork).
struct SolveWorkParts {
  double joint = 0.0;       // joint LPs of every tree worker
  double face = 0.0;        // face LPs
  double cleanup = 0.0;     // node lambda clean-up LPs
  double completion = 0.0;  // leaf lambda completions
  double probe = 0.0;       // complementarity probe LPs
  double sd_root = 0.0;     // strong-duality root block LPs
  double root_bounds = 0.0; // root dual lower-bound LPs
  double root_cuts = 0.0;   // LPs of the integer cut phase
  double root_race = 0.0;   // root LP race lanes whose basis was used
  // Who did the first four parts (not added to the total): the master
  // worker, the other tree workers as of the last sync point, and the
  // workers already destroyed.
  double master = 0.0;
  double other_workers = 0.0;
  double retired_workers = 0.0;
  double total() const {
    return joint + face + cleanup + completion + probe + sd_root +
           root_bounds + root_cuts + root_race;
  }
};

// The accounts of one solve (MipCounters::solve_work).  Threads: worker i's
// tally (workers[i]) is written by the thread that runs worker i;
// workers[0] is the master worker, whose joint LP is lps[0] and whose
// search runs on the solving thread.  The other members are written on the
// solving thread only, while no tree worker runs: synced and retired at a
// sync point (BranchAndBoundData::syncSolveWork, destroyOldWorkers),
// probe after the parallel probe pass has joined its side workers,
// root_race after the race has joined its lanes, root_end once.
struct SolveWork {
  // One tally per tree worker, in the order of mipdata->workers (a deque:
  // the LPs hold pointers into it, so it must not move on growth).
  std::deque<LpWorkTally> workers{1};
  // workers[i] for i >= 1 as of the last sync point: the part of the
  // other workers' work the solving thread may read while they run.
  std::vector<LpWorkTally> synced;
  // The tallies of workers that were destroyed (a restart, the tree's end).
  LpWorkTally retired;
  // The probe LPs book into a tally too (they are LpRelaxation copies).
  LpWorkTally probe;
  // The integer cut phase's copy of the root LP as well.
  LpWorkTally root_cuts;
  double sd_root = 0.0;
  double root_bounds = 0.0;
  double root_race = 0.0;
  // W at the end of the first root evaluation (-1: not reached yet).
  double root_end = -1.0;
};

}  // namespace bnb
}  // namespace beers

#endif  // BEERS_BNB_SOLVE_WORK_H_
