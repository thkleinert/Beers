/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/AsyncTreeSearch.h
 * @brief The asynchronous tree search of models with complementarity pairs
 * at two or more threads (AsyncTreeSearch).
 */
#ifndef BEERS_MIP_ASYNC_TREE_SEARCH_H_
#define BEERS_MIP_ASYNC_TREE_SEARCH_H_

#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <deque>
#include <functional>
#include <memory>
#include <mutex>
#include <vector>

#include "beers/mip/TreeSearchDriver.h"
#include "mip/HighsNodeQueue.h"

namespace beers {
namespace mip {

// The asynchronous tree search: the second tree of TreeSearchDriver::run,
// which hands a pair model's tree over to it once the serial search has
// opened enough nodes and the workers exist.  One object serves one hand-off;
// run() returns true when the tree ends in a restart (the driver's
// performRestart has run) and the caller must re-evaluate the root.
//
// The driver's incumbent restart check (TreeSearchDriver::run, which the
// serial loop runs too) comes in as its call and the three locals it shares
// with its caller: the log text of the check site, and whether the check
// touched the global domain or closed the tree.
class AsyncTreeSearch {
 public:
  AsyncTreeSearch(TreeSearchDriver& driver,
                  std::function<bool()> incumbentRestartDue,
                  const char*& check_site, bool& check_touched_domain,
                  bool& check_closed_tree);
  bool run();

 private:
  void handOver();
  void runWorkers();
  bool finish();
  void wakeQueuedWorkers();
  void workerLoop(HighsInt i);
  void reportAsyncTree(const char* tail);
  bool incumbentRestartDueAtPause();
  void pauseAndSync();
  bool heuristicsAllowed();
  void plunge(HighsInt i);
  void park(HighsInt i);
  void flushPendingQueries();
  void recountRetained();
  void detachTally();
  void setHeuristicWorkers();
  void drainLiveToPublic(HighsInt i);
  bool takeNode(HighsInt i, HighsNodeQueue::OpenNode& out,
                bool& counted_idle);
  using RestartVote = TreeSearchDriver::RestartVote;

  TreeSearchDriver& driver_;
  // Same names as the driver members the tree reads.
  HighsMipSolver& mip_;
  HighsMipSolverData* mipdata_;
  const HighsOptions* options_mip_;
  HighsTimer& timer_;
  double& solution_objective_;
  const bool submip;
  highs::parallel::TaskGroup& tg;
  // The driver's incumbent restart check and its shared locals.
  std::function<bool()> incumbentRestartDue;
  const char*& check_site;
  bool& check_touched_domain;
  bool& check_closed_tree;

  const HighsInt k;
  std::deque<HighsMipWorker>& W;
  struct AsyncState {
    std::mutex gmx;                          // public queues + idle count
    std::vector<std::unique_ptr<HighsNodeQueue>> pub;
    std::vector<int64_t> pubcount;           // active nodes per public queue
    std::vector<int64_t> sinceLb;            // best-bound cadence per worker
    std::mutex stats_mx;                     // flushStatistics into mipdata
    // Clique neighbourhood queries flushed since the last pause (under
    // stats_mx), added to the clique table at the pause.
    int64_t pending_nbh_queries = 0;
    std::mutex park_mx;
    std::condition_variable park_cv;
    std::atomic<int> pause_req{0};
    std::atomic<bool> pausing{false};
    std::atomic<int> parked{0};
    std::atomic<uint64_t> epoch{0};
    int idle = 0;                            // under gmx
    // Workers inside their loop (under gmx).  A spawned worker task need
    // not start: the scheduler hands a pushed task to an idle thread only
    // if the push finds that thread on its sleeper stack, and the main
    // thread runs worker 0 instead of joining, so a missed wake-up leaves
    // the task queued until the final taskWait.  Termination therefore
    // counts the workers that entered, not k.
    int active = 0;
    std::atomic<int> running{0};             // workers 1..k-1 inside the loop
    std::atomic<bool> stop{false};
    std::atomic<bool> infeasible{false};
    std::atomic<int64_t> steals{0};
    std::atomic<int64_t> pauses{0};
    // Node stacks dropped on a limit stop (HighsSearch::abandonOpenNodes):
    // their bound and count, under gmx.
    double abandoned_lb = kHighsInf;
    int64_t abandoned_open = 0;
    // Tree restart (main thread only: worker 0 votes, the pause decides).
    // restart_due: worker 0's stock vote said restart, the next pause
    // confirms; restart: confirmed, the loop stops and run() restarts.
    bool restart_due = false;
    bool restart = false;
    // Vote weight: one per 100 nodes of all workers since the last vote
    // (the serial tree votes about once per 100 nodes, and the huge-tree
    // threshold grows with the leaf count, so one vote per worker-0 dive
    // would fall behind the threshold k times faster).  vote_nodes is the
    // node count of the last vote, due_weight the weight of the verdict
    // the pause re-casts.
    int64_t vote_nodes = 0;
    HighsInt due_weight = 1;
    // percentageInactiveIntegers() as of the last pause: it reads the
    // master domain and the integer column set, which change only there.
    double fixing_rate = -1.0;
  };
  AsyncState st;
  HighsNodeQueue::SharedTally& tally;
  double prephase_peak = 0.0;
  bool stock_votes = false;
  HighsInt async_bb_interval = 0;
  double last_pause_time = 0.0;
};

}  // namespace mip
}  // namespace beers

#endif
