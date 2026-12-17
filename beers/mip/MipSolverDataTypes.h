/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/MipSolverDataTypes.h
 * @brief Beers types of the forked MIP solver data: the per-solve state and
 * statistics of the complementarity branching-point strategies, the shared
 * incumbent limits of the asynchronous tree, the outcome flags of the root
 * LP, and (from ComplementarityPairValue.h) one complementarity pair
 * evaluated at a solution.
 */
#ifndef BEERS_MIP_MIP_SOLVER_DATA_TYPES_H_
#define BEERS_MIP_MIP_SOLVER_DATA_TYPES_H_

#include <atomic>
#include <mutex>

#include "beers/mip/ComplementarityPairValue.h"
#include "lp_data/HConst.h"
#include "mip/HighsLpRelaxation.h"

namespace beers {
namespace mip {

// Per-solve state of the complementarity branching-point strategy
// (beers/mip/ComplementarityBranching.h,
// ComplementarityBranchingPointStrategy).
// Written only by the strategy; shared by every search (worker, dive) of one
// solve and kept across restarts, so a decision taken once holds for the
// whole solve.  The searches of the parallel tree (the default at -j >= 2)
// run concurrently: a strategy reads and writes this state only while
// holding `mutex`.
struct ComplBranchPointSolveState {
  std::mutex mutex;
  // Strategy-defined decision, -1 undecided.  The built-in "auto" strategy:
  // 0 node point, 1 face-canonical point.
  int decision = -1;
};

// Engine-side statistics of the branching-point strategies of one solve:
// the face LPs (HighsLpRelaxation::faceCanonicalPoint) and what the engine
// did with the strategy points.  Each search tallies a node locally and
// adds it here under `mutex`; printed at the end of the solve when
// BEERS_FACE_CANON_STATS is set.
struct ComplBranchPointStats {
  std::mutex mutex;
  HighsLpRelaxation::FaceCanonStats lp;
  long long used = 0, fallback = 0, incumbents = 0, prunes = 0, resolved = 0;
};

// The incumbent limits the workers of the asynchronous tree share lock-free
// (HighsMipSolverData::async_limits_).  A worker that accepts a solution
// publishes the tightened limits (HighsMipWorker::addIncumbent) and every
// worker's HighsSearch reads the minimum of its own copy and these
// (getUpperLimit / getOptimalityLimit).  Held once per HighsMipSolverData; a
// sub-MIP constructs its own at the initial values below.  The tree driver
// sets live_ and stores both limits at its construction and after every
// sync (rebaseWorkerLimits), and clears all three before a restart.
// Mutable: workers hold a const reference to the solver data.
struct AsyncIncumbentLimits {
  mutable std::atomic<double> upper_{kHighsInf};
  mutable std::atomic<double> optimality_{kHighsInf};
  // Whether the atomics above are in use: only the ASYNCHRONOUS tree search
  // shares incumbent limits between workers mid-round.  The barrier loop
  // (models without pairs) keeps
  // upstream's semantics -- each worker prunes against its own copy until
  // the round's sync -- which is what makes its per-seed node counts
  // reproducible and equal to the simulated replay.  Set by the tree driver
  // before any worker runs.
  bool live_ = false;
  void publish(double upper_limit, double optimality_limit) const {
    if (!live_) return;
    double cur = upper_.load(std::memory_order_relaxed);
    while (upper_limit < cur &&
           !upper_.compare_exchange_weak(cur, upper_limit)) {
    }
    cur = optimality_.load(std::memory_order_relaxed);
    while (optimality_limit < cur &&
           !optimality_.compare_exchange_weak(cur, optimality_limit)) {
    }
  }
};

// The root LP's cost and outcome (HighsMipSolverData::root_lp_).  Held once
// per HighsMipSolverData; a sub-MIP constructs its own at the initial values
// below.  runSetup clears both solved flags at every (re)presolve;
// firstlp_ticks_ is kept across restarts; in_eval_ follows the scope of
// evaluateRootLp.
struct RootLpFlags {
  // True while evaluateRootLp's clock is running (nesting counter: the root
  // LP loop re-enters through resolveLp).
  int in_eval_ = 0;
  // cost of the instance's root LP: the main LP's cumulative simplex ticks
  // at the end of the first round's root LP plus sd_root_.root_seed_ticks_
  // (a cold solve done elsewhere for a seeded root); kept across restarts
  double firstlp_ticks_ = 0.0;
  // The LP that produced firstlpsol / rootlpsol finished (scaledOptimal):
  // false when it stopped early (time limit, iteration limit, error) and
  // its column values are an interrupted simplex iterate, not a relaxation
  // point.  Gates the root lambda overlay and the root heuristic seeds.
  bool firstlp_solved_ = false;
  bool rootlp_solved_ = false;
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_MIP_SOLVER_DATA_TYPES_H_
