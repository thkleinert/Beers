/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef HIGHS_TREE_SEARCH_DRIVER_H_
#define HIGHS_TREE_SEARCH_DRIVER_H_

#include <cstdint>
#include <memory>
#include <mutex>
#include <vector>

#include "lp_data/HighsOptions.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsMipWorker.h"
#include "mip/HighsNodeQueue.h"
#include "parallel/HighsParallel.h"
#include "util/HighsCDouble.h"

// The branch-and-bound tree search after a completed root evaluation:
// worker management, the per-node steps (evaluate, prune, separate, dive,
// backtrack, heuristics), the cross-worker synchronisation primitives, the
// restart vote, and the search loops that compose them --
//
//   * models without complementarity pairs: upstream HiGHS's batch loop
//     (runPlainSearch: prepared nodes per worker, nodes set aside in the
//     worker's processedNodes, depth-first backtracking), and
//   * models with complementarity pairs: the barrier loop (upstream's
//     earlier fork-join rounds, with each worker's own node queue and the
//     ancestor-score backtracking) and the asynchronous loop
//     (bilevel_parallel_tree; docs/parallel_tree_search.md),
//
// extracted from HighsMipSolver::run() so that the upstream-volatile run()
// body stays thin and the fork's loop lives in a file upstream never edits.
// Every method below is the former lambda of the same name; the captured
// locals are the members of the same name.  One driver instance serves one
// root evaluation: run() returns true when the search restarted and the
// caller must re-evaluate the root and construct a fresh driver.
class HighsTreeSearchDriver {
 public:
  HighsTreeSearchDriver(HighsMipSolver& mipsolver, HighsMipWorker& master_worker);
  // Runs the tree search to completion or to a restart (returns true).
  // The caller runs cleanupSolve() on false.
  bool run();

 private:
  enum class RestartVote { kNoCheck, kNoHugeTree, kHugeTree, kWouldRestart };

  HighsMipSolver& mip_;
  // Same names as the HighsMipSolver members the moved code reads, so the
  // moved statements are byte-for-byte the old ones.
  HighsMipSolverData* mipdata_;
  const HighsOptions* options_mip_;
  const HighsLp* model_;
  HighsTimer& timer_;
  HighsProfiling* profiling_;
  HighsModelStatus& modelstatus_;
  double& solution_objective_;
  const bool submip;
  HighsMipWorker& master_worker;
  // The model has complementarity pairs: run() takes the barrier and
  // asynchronous loops, and the searches queue the nodes they set aside
  // (searchQueue); otherwise run() takes runPlainSearch and the searches
  // stash them in their worker's processedNodes.
  const bool pair_model_;
  // Experiment of #158 (this branch only, never merged): at one worker a
  // pair model runs upstream's 1.16 serial loop (runPlainSearch) instead of
  // the fork's.  Environment BEERS_EXP_UPSTREAM_SEARCH:
  //   loop -- upstream loop and depth-first backtracking, the nodes it sets
  //           aside queued straight into the shared path tree (fork storage);
  //   full -- upstream loop and upstream storage: set-aside nodes stashed in
  //           the worker's processedNodes with their whole reduced stacks and
  //           moved into the queue at the round's end, one unshared segment
  //           per node (HighsNodeQueue::emplaceNode).
  // kExpOff for plain models, at more than one worker, or when unset.
  //
  // At more than one worker the same two modes come from
  // BEERS_EXP_UPSTREAM_BATCH and replace the asynchronous tree with
  // upstream's 1.16 batch loop (runPlainSearch, one worker per thread):
  //   loop -- each search sets nodes aside into its own worker queue (a
  //           path tree for the round), moved into the global queue at the
  //           round's barrier (one unshared segment per node, the hand-off
  //           the fork's barrier and asynchronous loops use as well);
  //   full -- upstream's stash in processedNodes, as above.
  enum ExpMode { kExpOff = 0, kExpLoop = 1, kExpFull = 2 };
  ExpMode exp_mode_ = kExpOff;
  // exp_mode_ came from BEERS_EXP_UPSTREAM_BATCH (more than one worker).
  bool exp_batch_ = false;
  // Node stacks dropped on a limit stop in runPlainSearch (pair models);
  // written by the workers of a batch round under exp_abandon_mx_.
  double exp_abandoned_lb_ = kHighsInf;
  int64_t exp_abandoned_open_ = 0;
  std::mutex exp_abandon_mx_;
  // Sets the open nodes of worker i's stack aside (runPlainSearch).
  void setAsideOpenNodes(HighsInt i);
  // The pair searches' per-worker node queues (index = worker index):
  // written by the worker's search under the parallel lock, flushed into
  // the global queue at a barrier, the live queue of the asynchronous loop.
  std::vector<std::unique_ptr<HighsNodeQueue>> worker_queues_;

  highs::parallel::TaskGroup tg;
  HighsInt max_num_workers = 1;
  HighsInt num_workers = 1;
  bool async_tree = false;
  bool async_started = false;
  // Barrier-loop bookkeeping (the former locals of run()).
  int64_t numStallNodes = 0;
  int64_t lastLbLeave = 0;
  int64_t numQueueLeaves = 0;
  HighsInt numHugeTreeEstim = 0;
  int64_t numNodesLastCheck = 0;
  int64_t nextCheck = 0;
  double treeweightLastCheck = 0.0;
  double upperLimLastCheck = 0.0;
  double lowerBoundLastCheck = 0.0;
  // Ramp-up / frontier gate.
  bool defer_parallel = false;
  bool parallel_armed = false;
  HighsInt async_min_open = 2;
  int64_t async_armed_at_node = -1;

  template <class F>
  void runTask(F&& f, highs::parallel::TaskGroup& tg, bool parallel_lock,
               bool force_serial,
               const std::vector<HighsInt>& indices = std::vector<HighsInt>(1, 0));
  // One dive of worker i, bounded by nodeLim (kHighsIInf = unbounded);
  // true = stop this worker's plunge loop.
  bool diveWorker(HighsInt i, HighsInt nodeLim);
  // Worker copies and lock-free atomics <- mipdata's accepted limits.
  void rebaseWorkerLimits();

  void destroyOldWorkers();
  void createNewWorkers(HighsInt num_new_workers);
  void constructAdditionalWorkerData(HighsMipWorker& worker);
  void syncSolutions();
  void syncPools(std::vector<HighsInt>& indices);
  void syncGlobalDomain(std::vector<HighsInt>& indices);
  void doResetWorkerDomain(HighsInt i);
  void resetGlobalDomain(bool force, bool resetWorkers);
  void syncGlobalPseudoCost();
  void resetWorkerPseudoCosts(std::vector<HighsInt>& indices);
  bool nodesInstalled();
  RestartVote checkRestart(const HighsMipWorker& worker,
                          HighsInt numWorkerVotes,
                          HighsCDouble currTreeWeight,
                          double cachedFixingRate = -1.0);
  void performRestart();
  bool checkWorkerRestartVotes(const std::vector<RestartVote>& votes);
  // The vote state after a verdict other than kWouldRestart (huge-tree
  // count, next check, last-check references); numVotes weighs a kHugeTree.
  void recordRestartVote(RestartVote vote, HighsInt numVotes);
  // heuristicsOnEveryWorker: every search worker may run the primal
  // heuristics (runPlainSearch), else the first quarter or half of them.
  void getSearchIndicesWithNoNodes(std::vector<HighsInt>& indices,
                                   std::vector<RestartVote>& restarts,
                                   bool heuristicsOnEveryWorker);
  void installNodes(std::vector<HighsInt>& indices,
                          bool& limit_reached);
  // Where worker i's search sets nodes aside: its own queue under the
  // parallel lock and the global queue otherwise on a pair model; nullptr
  // without pairs (the search stashes them in the worker's processedNodes).
  HighsNodeQueue* searchQueue(HighsInt i);
  HighsNodeQueue& workerQueue(HighsInt i) { return *worker_queues_[i]; }
  bool evaluateNode(HighsInt i);
  bool pruneNode(HighsInt i);
  // runPlainSearch's prune: true = the node was pruned; infeasible is set
  // when the pruning made the worker's global domain infeasible.
  bool pruneNode(HighsInt i, bool& infeasible);
  void assignEarlyTermination(HighsMipWorker& worker);
  bool separateAndStoreBasis(HighsInt i);
  bool backtrackPlunge(HighsInt i);
  bool runHeuristics(HighsInt i);
  void processNodes(const std::vector<HighsInt>& indices,
                          std::vector<RestartVote>& restarts,
                          const bool skip_separation, const HighsInt nodeLim,
                          const HighsInt plungeLimit, double avgiter);
  // pending_queries non-null (the asynchronous tree): the worker's clique
  // neighbourhood queries are added there instead of to the clique table,
  // whose count other workers read for their clique-separation budget; the
  // pause adds them while every worker is parked.
  void syncSepaStats(HighsMipWorker& worker,
                     int64_t* pending_queries = nullptr);
  bool parallelArmed();

  // runPlainSearch: upstream's batch loop for models without pairs.
  bool runPlainSearch();
  // One or two nodes of the global queue per search worker (plain models).
  void prepareNodes(const std::vector<HighsInt>& indices);
  // Each worker processes its prepared nodes, up to nodeLim nodes; the
  // nodes it sets aside end in its processedNodes (plain models).
  void processPreparedNodes(const std::vector<HighsInt>& indices,
                            std::vector<RestartVote>& restarts,
                            std::vector<HighsInt>& stallNodes,
                            const bool skip_separation,
                            const HighsInt nodeLim,
                            const HighsInt maxNodesPerWorkerLim,
                            const HighsInt plungeLimit, double avgiter);
};

#endif
