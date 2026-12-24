// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Private part of BeersLpRoutes: the cold route of the node route.
//
// The cold route answers a first solve of an LP without a basis
// (kLpHintColdStart), and the first solve of a heuristic's auxiliary LP
// that holds no basis, in stages: with LP presolve on and a host that
// reduces models, the reduction, an engine of its own on the reduced LP
// from the slack basis (the standalone configuration, without the engine's
// recovery restarts before a decline), the postsolved basis installed in
// the host, and the clean-up solve of the original LP from that basis on
// the node route's workspace.  Without a reduction (or when the reduced LP
// gives no optimal basis): the original LP from the slack basis on the
// workspace, and once more with the primal simplex when the dual one
// declines.  A request every stage declines is returned unanswered.
//
// The unit owns its counters (the BEERS_LP_NODE_COLD report line) and its
// fault-injection hook.  The engine states, the workspace and the answer
// it leaves are the node route's (BeersLpRoute.h): the cold route solves
// the original LP through the node route's engine solve and leaves the
// state of its answer there.  Included by the routes' own translation
// units and tests of the routes only.
#ifndef LP_IFACE_BEERS_LP_COLD_ROUTE_H_
#define LP_IFACE_BEERS_LP_COLD_ROUTE_H_

#include <chrono>
#include <cstdint>

#include "beers/lp/Decline.h"
#include "beers/lp_iface/BeersLpRoute.h"
#include "beers/lp_iface/LpRouteTally.h"

// Counters of the cold route (the BEERS_LP_NODE_COLD report line,
// BeersLpRoutes::reportRoutes): solves marked kLpHintColdStart (first
// solves without a basis): all, engine-shaped, accepted, declined,
// answered without a basis (a limit or the interrupt ended the reduced
// LP's solve or the reduction).  Reductions run, the ones whose reduced LP
// the engine solved to an optimal basis, and the ones skipped (nothing
// removed, the LP decided by the reduction, a reduced LP the engine does
// not load).  Engine pivots on reduced LPs, of the clean-up solves from
// the postsolved basis and of the solves of the original LP from the slack
// basis; the walls of the reduction, the reduced solves, the postsolve and
// the original-space solves.  Declines and failed stages by stage
// (LpColdStage) and engine reason.
struct BeersLpColdStats {
  int64_t solves = 0, shaped = 0, accepted = 0, declined = 0, no_basis = 0;
  int64_t reductions = 0, reduced_optimal = 0, reduction_skips = 0;
  int64_t reduced_infeasible = 0;  // answered kInfeasible from the reduced LP
  int64_t reduced_iterations = 0, cleanup_iterations = 0,
          direct_iterations = 0;
  double reduce_seconds = 0, reduced_seconds = 0, expand_seconds = 0,
         original_seconds = 0;
  int64_t unreliable[kLpColdStageCount][beers::lp::kDeclineCount] = {};
};

class BeersLpColdRoute {
 public:
  using Route = BeersLpRoutes::BeersLpRoute;
  explicit BeersLpColdRoute(Route& route) : route_(route) {}
  BeersLpColdRoute(const BeersLpColdRoute&) = delete;
  BeersLpColdRoute& operator=(const BeersLpColdRoute&) = delete;

  // One cold solve (Route::coldSolve).  true: the engine answered `result`
  // (the node route's live state holds the answer; a limit that ended the
  // reduced solve is answered without a basis, see Route::cold_current).
  // false: not the route's shape (the host's own solve then answers the
  // request as it stands), or declined (`attempt.declined`: the request
  // comes back unanswered, and the host keeps the postsolved basis when
  // the clean-up declined).  The first solve of a heuristic's auxiliary LP
  // (kLpHintAuxiliary on an LP without a basis) takes the same path under
  // its owner's tally class, also with a work limit or deadline
  // (`work_stop`, as for Route::trySolve): the reduced LP's solve and the
  // original LP's solve then stop at what the request may still be
  // charged, and a stop inside the reduced LP is answered kWorkLimit
  // without a basis.
  bool solve(const LpSolveRequest& request, LpCount iteration_limit,
             double work_stop,
             std::chrono::steady_clock::time_point whole_start,
             LpSolveResult& result, Route::Attempt& attempt);

  const BeersLpColdStats& stats() const { return stats_; }
  // Test hook (fault injection): the stages (bit 1 << LpColdStage) whose
  // solve is discarded as a rejected-pivot decline, whatever it answered.
  void failStagesForTesting(int stages) { test_fail_ = stages; }

 private:
  struct Call;
  struct Original;
  BeersLpRouteHost& host() const;
  static double secondsSince(std::chrono::steady_clock::time_point t);
  // What a work-limited request may still be charged, in synthetic ticks
  // of the HiGHS simplex (the reduction's work and every engine solve are
  // charged as they end); kLpInf without a work limit.
  double workRemaining(const Call& call) const;
  // The request's time limit less the wall since the solve began.
  double timeLeft(const Call& call) const;
  // An answer without a basis: a limit or the interrupt ended the
  // reduction or the reduced LP's solve, as it ends the host's presolved
  // solve.  Returns true (answered).
  bool answerWithoutBasis(Call& call, LpStatus status);
  // A stage that gave up, by engine reason; the last one is the reason of
  // a decline.
  void noteFailure(Call& call, LpColdStage stage, beers::lp::Decline reason);
  // The reduction, the reduced LP's solve (`defaults`: the host's solve
  // settings as the cold solve began) and the postsolved basis installed
  // in the host (`basis_installed`).  true: answered (without a basis) by
  // a limit, the interrupt or an infeasible reduced LP.
  bool reducedStart(Call& call, LpCount iteration_limit,
                    const LpSolveDefaults& defaults, bool& basis_installed);
  // A failed solve of the original LP: the engine's reasons since the last
  // note, or no workspace (the engine does not load the model).
  void noteOriginalFailure(Call& call, Original& original);
  // The test hook's discard of an answered solve: a rejected-pivot
  // decline.  Returns false.
  bool discard(Call& call, Original& original);
  // The cold route's primal retry.  Start basis: the slack basis (the
  // declined dual solve's state is dropped).  Condition: the dual simplex
  // declined the original LP, no postsolved basis was installed (a
  // declined clean-up is not retried), the solve was not the primal one
  // already, and the iteration limit is not used up.  true: the primal
  // simplex answered.
  bool primalRetryFromSlack(Call& call, Original& original,
                            bool basis_installed);

  Route& route_;
  BeersLpColdStats stats_;
  int test_fail_ = 0;
};

#endif
