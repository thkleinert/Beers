/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef BEERS_MIP_TREE_SEARCH_DRIVER_H_
#define BEERS_MIP_TREE_SEARCH_DRIVER_H_

#include <cstdint>
#include <vector>

#include "lp_data/BeersOptions.h"
#include "mip/BeersMipSolver.h"
#include "mip/BeersMipSolverData.h"
#include "mip/BeersMipWorker.h"
#include "parallel/BeersParallel.h"

namespace beers {
namespace mip {

// The branch-and-bound tree search after a completed root evaluation:
// worker management, the per-node steps (evaluate, prune, separate, dive,
// backtrack, heuristics), the cross-worker synchronisation primitives, the
// restart vote, and the two search loops that compose them --
//
//   * the barrier loop (upstream HiGHS's fork-join rounds; every model), and
//   * the asynchronous loop for models with complementarity pairs
//     (bilevel_parallel_tree; docs/parallel_tree_search.md),
//
// extracted from BeersMipSolver::run() so that the upstream-volatile run()
// body stays thin and the fork's loop lives in a file upstream never edits.
// Every method below is the former lambda of the same name; the captured
// locals are the members of the same name.  One driver instance serves one
// root evaluation: run() returns true when the search restarted and the
// caller must re-evaluate the root and construct a fresh driver.
class TreeSearchDriver {
 public:
  TreeSearchDriver(BeersMipSolver& mipsolver, BeersMipWorker& master_worker);
  // Runs the tree search to completion or to a restart (returns true).
  // The caller runs cleanupSolve() on false.
  bool run();

 private:
  enum class RestartVote { kNoCheck, kNoHugeTree, kHugeTree, kWouldRestart };

  BeersMipSolver& mip_;
  // Same names as the BeersMipSolver members the moved code reads, so the
  // moved statements are byte-for-byte the old ones.
  BeersMipSolverData* mipdata_;
  const BeersOptions* options_mip_;
  const BeersLp* model_;
  BeersTimer& timer_;
  BeersProfiling* profiling_;
  BeersModelStatus& modelstatus_;
  double& solution_objective_;
  const bool submip;
  BeersMipWorker& master_worker;

  beers::parallel::TaskGroup tg;
  BeersInt max_num_workers = 1;
  BeersInt num_workers = 1;
  bool async_tree = false;
  bool async_started = false;
  // Barrier-loop bookkeeping (the former locals of run()).
  int64_t numStallNodes = 0;
  int64_t lastLbLeave = 0;
  int64_t numQueueLeaves = 0;
  BeersInt numHugeTreeEstim = 0;
  int64_t numNodesLastCheck = 0;
  int64_t nextCheck = 0;
  double treeweightLastCheck = 0.0;
  double upperLimLastCheck = 0.0;
  double lowerBoundLastCheck = 0.0;
  // Ramp-up / frontier gate.
  bool parallel_armed = false;
  BeersInt async_min_open = 2;
  int64_t async_armed_at_node = -1;

  template <class F>
  void runTask(F&& f, beers::parallel::TaskGroup& tg, bool parallel_lock,
               bool force_serial,
               const std::vector<BeersInt>& indices = std::vector<BeersInt>(1, 0));
  // One dive of worker i, bounded by nodeLim (kBeersIInf = unbounded);
  // true = stop this worker's plunge loop.
  bool diveWorker(BeersInt i, BeersInt nodeLim);
  // Worker copies and lock-free atomics <- mipdata's accepted limits.
  void rebaseWorkerLimits();

  void destroyOldWorkers();
  void createNewWorkers(BeersInt num_new_workers);
  void constructAdditionalWorkerData(BeersMipWorker& worker);
  void syncSolutions();
  void syncPools(std::vector<BeersInt>& indices);
  void syncGlobalDomain(std::vector<BeersInt>& indices);
  void doResetWorkerDomain(BeersInt i);
  void resetGlobalDomain(bool force, bool resetWorkers);
  void syncGlobalPseudoCost();
  void resetWorkerPseudoCosts(std::vector<BeersInt>& indices);
  bool nodesInstalled();
  RestartVote checkRestart(const BeersMipWorker& worker,
                          BeersInt numWorkerVotes,
                          double cachedFixingRate = -1.0);
  void performRestart();
  bool checkWorkerRestartVotes(const std::vector<RestartVote>& votes);
  // The vote state after a verdict other than kWouldRestart (huge-tree
  // count, next check, last-check references); numVotes weighs a kHugeTree.
  void recordRestartVote(RestartVote vote, BeersInt numVotes);
  void getSearchIndicesWithNoNodes(std::vector<BeersInt>& indices,
                                         std::vector<RestartVote>& restarts);
  void installNodes(std::vector<BeersInt>& indices,
                          bool& limit_reached);
  bool evaluateNode(BeersInt i);
  bool pruneNode(BeersInt i);
  bool separateAndStoreBasis(BeersInt i);
  bool backtrackPlunge(BeersInt i);
  bool runHeuristics(BeersInt i);
  void processNodes(const std::vector<BeersInt>& indices,
                          std::vector<RestartVote>& restarts,
                          const bool skip_separation, const BeersInt nodeLim,
                          const BeersInt plungeLimit, double avgiter);
  // pending_queries non-null (the asynchronous tree): the worker's clique
  // neighbourhood queries are added there instead of to the clique table,
  // whose count other workers read for their clique-separation budget; the
  // pause adds them while every worker is parked.
  void syncSepaStats(BeersMipWorker& worker,
                     int64_t* pending_queries = nullptr);
  bool parallelArmed();
};

}  // namespace mip
}  // namespace beers

#endif
