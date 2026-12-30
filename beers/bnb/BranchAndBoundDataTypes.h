// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

/**@file beers/bnb/BranchAndBoundDataTypes.h
 * @brief Beers types of BranchAndBoundData: the per-solve state and
 * statistics of the complementarity branching-point strategies, the shared
 * incumbent limits of the asynchronous tree, the outcome flags of the root
 * LP, the values that runSetup, performRestart and queryExternalSolution
 * hand to their Beers steps, and (from ComplementarityPairValue.h) one
 * complementarity pair evaluated at a solution.
 */
#ifndef BEERS_BNB_BRANCH_AND_BOUND_DATA_TYPES_H_
#define BEERS_BNB_BRANCH_AND_BOUND_DATA_TYPES_H_

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <mutex>
#include <string>
#include <tuple>
#include <vector>

#include "beers/bnb/ComplementarityPairValue.h"
#include "lp_data/HConst.h"
#include "beers/bnb/LpRelaxation.h"

struct HighsCallback;
struct BranchAndBoundData;

namespace beers {
namespace bnb {

// Per-solve state of the complementarity branching-point strategy
// (beers/bnb/ComplementarityBranching.h,
// ComplementarityBranchingPointStrategy).
// The strategy writes `decision`, `face_point` and `root_row`; the engine
// reads `face_point` (BranchAndBoundData::rootComplementarityCuts) and
// prints and clears `root_row`.  Shared by every search (worker, dive) of
// one solve and kept across restarts, so a decision taken once holds for
// the whole solve.  The searches of the parallel tree (the default at
// -j >= 2) run concurrently: every reader and writer holds `mutex`.
struct ComplBranchPointSolveState {
  std::mutex mutex;
  // Strategy-defined decision, -1 undecided.  The built-in "auto" strategy:
  // 0 node point, 1 face-canonical point.
  int decision = -1;
  // The strategy builds its candidates from a point of the node LP's
  // optimal face (set in the root hook by "face" and, once it chooses that
  // point, "auto"; only with the default node relaxation, whose nodes all
  // give the joint LP).
  // A cut that stays tight on a degenerate optimal face makes that point
  // depend on the vertex the LP returned, so the root separation loop then
  // separates no complementarity cuts (BranchAndBoundData::
  // rootComplementarityCuts).
  bool face_point = false;
  // A decision taken in the root hook, for the run log: the value of its
  // "Branching point" row, which the engine prints in the root report after
  // the heuristics and before the separation summary, then clears.  Empty:
  // no row.  A root evaluation that returns before that report (a limit, or
  // a root separation step that returns, RootSepaStep::kReturn) prints no
  // row.
  std::string root_row;
};

// Engine-side statistics of the branching-point strategies of one solve:
// the face LPs (LpRelaxation::faceCanonicalPoint) and what the engine
// did with the strategy points.  Each search tallies a node locally and
// adds it here under `mutex`; printed at the end of the solve when
// BEERS_FACE_CANON_STATS is set.
struct ComplBranchPointStats {
  std::mutex mutex;
  LpRelaxation::FaceCanonStats lp;
  long long used = 0, fallback = 0, incumbents = 0, prunes = 0, resolved = 0;
};

// The incumbent limits the workers of the asynchronous tree share lock-free
// (BranchAndBoundData::async_limits_).  A worker that accepts a solution
// publishes the tightened limits (TreeWorker::addIncumbent) and every
// worker's NodeSearch reads the minimum of its own copy and these
// (getUpperLimit / getOptimalityLimit).  Held once per BranchAndBoundData; a
// sub-MIP constructs its own at the initial values below.  The tree driver
// sets live_ and the values (rebase) at its construction and after every
// sync (rebaseWorkerLimits), and clears them before a restart.
// Mutable: workers hold a const reference to the solver data.
struct AsyncIncumbentLimits {
  // A worker holds offer_mutex_ while it judges a point and publishes its
  // limits.  incumbent_, guarded by it, is the objective (solving space) the
  // limits below belong to: the best incumbent any worker took.  So every
  // point is judged against all the points taken before it.
  mutable std::mutex offer_mutex_;
  mutable double incumbent_ = kHighsInf;
  mutable std::atomic<double> upper_{kHighsInf};
  mutable std::atomic<double> optimality_{kHighsInf};
  // Whether the atomics above are in use: only the ASYNCHRONOUS tree search
  // shares incumbent limits between workers mid-round.  The barrier loop
  // (models without pairs) keeps per-worker limits -- each worker prunes
  // against its own copy until the round's sync -- which is what makes its
  // per-seed node counts reproducible and equal to the simulated replay.  Set
  // by the tree driver before any worker runs.
  bool live_ = false;
  // Called with no worker running.
  void rebase(double incumbent, double upper_limit, double optimality_limit) {
    incumbent_ = incumbent;
    upper_.store(upper_limit);
    optimality_.store(optimality_limit);
  }
  // Called with offer_mutex_ held.
  void publish(double incumbent, double upper_limit,
               double optimality_limit) const {
    if (!live_) return;
    incumbent_ = std::min(incumbent_, incumbent);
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

// The root LP's cost and outcome (BranchAndBoundData::root_lp_).  Held once
// per BranchAndBoundData; a sub-MIP constructs its own at the initial values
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

// The column counts of runSetup's model sentence
// (BranchAndBoundData::logSetupModel).
struct SetupColumnCounts {
  HighsInt num_col;
  HighsInt num_binary;
  HighsInt num_general_integer;
  HighsInt num_implied_integer;
  HighsInt num_continuous;
  HighsInt num_domain_fixed;
};

// The bilevel annotations that performRestart carries across its rebuild of
// the presolved model from the LP relaxation: the rebuild takes the LP
// relaxation, which carries no bilevel annotations, so anything not
// restored is lost for the rest of the solve.  The constructor moves them
// out of the model, restore moves them back.
struct RestartAnnotations {
  std::vector<ComplementarityPair> pairs;
  std::vector<ComplementarityRowPair> row_pairs;
  SdTemplate sd_template;
  bool from_driver;
  explicit RestartAnnotations(HighsLp& model);
  void restore(HighsLp& model);
};

// performRestart's comparison of the model a restart replaces with its
// rebuild (BranchAndBoundData::restartRebuildCheck before the re-presolve,
// concludeRestartRebuild after it): the [pair-restart] rebuild line's sizes
// and the signature that decides whether the rebuild changed anything.
struct RestartRebuildCheck {
  // Dimensions, pair counts, bounds and matrix values of a model.
  typedef std::tuple<HighsInt, HighsInt, HighsInt, size_t, size_t,
                     std::vector<double>, std::vector<double>,
                     std::vector<double>, std::vector<double>,
                     std::vector<double>>
      Signature;
  static Signature signature(const HighsLp& lp);
  // The rebuild line is printed for a pair-carrying model of the main solve.
  bool pair_diag = false;
  HighsInt cols0 = 0, rows0 = 0, nnz0 = 0;
  size_t pairs0 = 0, rpairs0 = 0;
  int64_t nodes = 0;
  // Only a pair-carrying model takes the signature.
  bool signature_needed = false;
  Signature prev_signature;
};

// The incumbent queryExternalSolution makes of a certified callback point
// (BranchAndBoundData::certifyCallbackSolution): the arguments of its
// addIncumbent call besides the point, and the residual its report reads.
struct CallbackIncumbent {
  double objective = 0.0;
  double repair_residual = 0.0;
  int source = 0;
};

// The call of the heuristic hook or the user-solution callback in
// queryExternalSolution.  The constructor installs the user-solution
// certifier and starts the clock; the destructor takes the certifier down
// again and charges the elapsed time, even if the invocation leaves by
// exception.
class UserSolutionCallbackScope {
 public:
  UserSolutionCallbackScope(BranchAndBoundData& data, HighsCallback* callback,
                            int origin);
  ~UserSolutionCallbackScope();
  UserSolutionCallbackScope(const UserSolutionCallbackScope&) = delete;
  UserSolutionCallbackScope& operator=(const UserSolutionCallbackScope&) =
      delete;

 private:
  BranchAndBoundData& data_;
  HighsCallback* callback_;
  int origin_;
  double t0_;
};

}  // namespace bnb
}  // namespace beers

#endif  // BEERS_BNB_BRANCH_AND_BOUND_DATA_TYPES_H_
