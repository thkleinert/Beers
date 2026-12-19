/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/bnb/MipCounters.h
 * @brief Beers tallies of the forked MIP solver data that are only
 * incremented and reported: separator cut totals, worker busy time, root
 * timing, repair-LP counters, the addIncumbent profile, the SD template
 * remap's seconds, the
 * asynchronous tree's frontier report, the BEERS_NODE_PROFILE node profile,
 * the leaf and node-rule counters, the complementarity separator
 * statistics and the accounts of the solve's own work.
 */
#ifndef BEERS_BNB_MIP_COUNTERS_H_
#define BEERS_BNB_MIP_COUNTERS_H_

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

#include "beers/bnb/MipHeuristicHook.h"
#include "beers/bnb/ProbeSideThread.h"
#include "beers/bnb/SeparationDiagnostics.h"
#include "beers/bnb/SolveWork.h"
#include "beers/bnb/HighsNodeQueue.h"

struct HighsMipSolverData;
class HighsMipWorker;

namespace beers {
namespace bnb {

// Held once per HighsMipSolverData (its counters_).  No decision reads these
// members; the solving report and the log lines do.  The atomic members are
// written by the workers of the asynchronous tree.  The tree driver sizes
// worker_busy_time_
// and clears async_frontier_ before it records a stop; the other members
// are cumulative over the solve.
struct MipCounters {
  // Aggregate per-separator cut totals: name -> (cuts added, calls).
  // Filled by HighsSeparation::flushCutStats (root object + per-worker),
  // reported in HighsMipSolver::cleanupSolve.  Worker destructors flush
  // into these (see the declaration of counters_ in HighsMipSolverData).
  std::mutex sepa_cut_totals_mutex;
  std::map<std::string, std::pair<int64_t, int64_t>> sepa_cut_totals;
  // Per-separator sub-family breakdown (separator name -> sub-family name ->
  // count), filled from HighsSeparator::cutBreakdown() by the same flush.
  // Sub-families do NOT sum to the family total: they report distinct
  // delivery stages (emitted vs pooled) of the families a separator mixes.
  std::map<std::string, std::map<std::string, int64_t>> sepa_cut_breakdown;
  // Per-worker cumulative time (seconds) spent inside processNode, to surface
  // worker idleness/imbalance in the [worker-profile] summary. Index =
  // worker id; each worker only writes its own slot (no race). Sized to max
  // workers in run.
  std::vector<double> worker_busy_time_;
  // Cumulative wall time spent in root reduced-cost tightening
  // (complementarityAddRootRedcost + complementarityPropagateRootRedcost),
  // reported per root evaluation via the [root-timing] block.  The probing
  // time is compl_probe_.total_time of HighsMipSolverData.
  double compl_redcost_time_ = 0.0;
  // Cumulative wall time in evaluateRootLp (the root LP-evaluation phase,
  // which also contains the compl redcost/probe calls -- subtracted out for
  // display) and in the cut-generation call sepa.separationRound. Both feed
  // the [root-timing] block.
  double root_lp_time_ = 0.0;
  double root_sep_time_ = 0.0;
  // The part of compl_redcost_time_ that was accrued INSIDE evaluateRootLp,
  // i.e. the part that root_lp_time_ contains (compl_probe_.
  // total_time_in_root_lp of HighsMipSolverData is the probe's part).  The
  // report's pure root-LP figure subtracts exactly these, not the totals:
  // complementarityRootProbe also runs from addIncumbent, outside the root
  // LP clock, and subtracting that pass too drove the "(root LP)" row to
  // 0.00 on probe-heavy instances (neos-848589_0_100: probe 97.9 s, root LP
  // reported 0.00 while its first display line came at 229 s).
  double compl_redcost_time_in_lp_ = 0.0;
  // Cumulative wall time in the MIP user-solution callback (which in the
  // bilevel wrapper runs the PADM root heuristic); reported as "padm" and
  // subtracted from "other" in the [root-timing] block.
  double user_solution_cb_time_ = 0.0;
  // Of user_solution_cb_time_, the part spent in NODE-origin (Dive) callbacks
  // -- the node-level PADM/rounding heuristics fired every K-th open node.
  // The remainder (user_solution_cb_time_ - this) is the true root-heuristic
  // time.  Keeps the solving report from mislabelling node work as "root
  // heuristics".
  double user_solution_cb_node_time_ = 0.0;
  // -V counters: repairs that found repair_.lp_ without a basis (solved cold
  // on a rebuilt LP), and warm solves redone cold
  int64_t repair_no_basis_ = 0;
  int64_t repair_cold_redo_ = 0;
  // HighsMipSolverData::addIncumbent's profile for the [clns] line:
  // improving calls, wall in addIncumbent and in its original-space
  // transform (postsolve, feasibility check, repair LP).  Written by
  // addIncumbent on the solving thread; complementarityLns prints
  // before/after deltas, so they are never reset.  The call count, which
  // the LNS effort meter reads, is RootPrimalState::addinc_calls_.
  int64_t addinc_improving_ = 0;
  double addinc_time_ = 0.0;
  double transform_time_ = 0.0;
  // Wall seconds of the latest remapSdTemplate (runMipPresolve, solving
  // thread), for the SD root block's verdict row.
  double sd_remap_secs = 0.0;
  // The open nodes the asynchronous tree left in its worker queues at a
  // limit stop (the solving report's "Open nodes" line adds them to
  // `nodequeue`; nodes also counts the stacks the workers dropped at the
  // stop, which hold no storage), and the largest footprint of its queues.
  HighsNodeQueue::Footprint async_frontier_;
  double async_peak_footprint_bytes_ = 0.0;
  // Whether this solve gathers the node profile (the fields below, down to
  // compl_prop_calls_): BEERS_NODE_PROFILE is set and the tree runs at one
  // thread (a sub-MIP always does).  Decided once, by HighsMipSolverData's
  // constructor; nodeProfile() is the gate of every write and of the
  // [node-profile] report.  The fields are plain, so they are written only
  // where one thread does it: a tree at two or more threads gathers
  // nothing, and neither does a side worker of the parallel root probe,
  // which runs beside the solving thread even when the tree is serial.
  bool node_profile_ = false;
  bool nodeProfile() const { return node_profile_ && !tl_probe_side_thread; }
  // BEERS_NODE_PROFILE diagnostic: cumulative wall time in the per-node entry
  // FBBT propagation (localdom.propagate() at evaluateNode entry -- the dense
  // KKT-row propagation) vs the node LP resolve, and the node count. Reported
  // once at cleanup.
  double node_prop_time_ = 0.0;
  double node_lp_time_ = 0.0;
  int64_t node_eval_count_ = 0;
  // Residual decomposition (BEERS_NODE_PROFILE): whole-evaluateNode() wall and
  // whole-branch() wall. in-eval bookkeeping = eval_total - lp - prop; the
  // branch wall covers branching-candidate selection + child-node open; the
  // remainder of tree time is pure search-loop overhead (stack/backtrack).
  double node_eval_total_time_ = 0.0;
  double node_branch_time_ = 0.0;
  // Driver-loop segments (BEERS_NODE_PROFILE): where the ~search-loop
  // wall outside evaluateNode()/branch() goes.
  // installNode: popBestNode/popBestBound + push
  double drv_queue_time_ = 0.0;
  // separate + storeBasis + isBasisConsistent
  double drv_sepa_time_ = 0.0;
  // currentNodePruned -> backtrack + gdom.propagate
  double drv_prune_time_ = 0.0;
  double drv_plunge_time_ = 0.0;   // backtrackPlunge + conflict aging
  double drv_sepa_separate_time_ = 0.0;  // just the sepa_ptr_->separate() call
  double drv_sepa_basis_time_ = 0.0;     // storeBasis + isBasisConsistent
  // In-eval bookkeeping sub-split (BEERS_NODE_PROFILE): non-LP, non-prop
  // work inside evaluateNode(). flush = lp->flushDomain + setObjectiveLimit;
  // prelp = symmetry + pseudocost inference before the LP; post = derived
  // remainder (storeBasis, computeBestEstimate, performAging,
  // compl-feasibility check).
  double node_flush_time_ = 0.0;
  double node_prelp_other_time_ = 0.0;
  double node_commit_time_ = 0.0;      // NodeRelaxation::commitSolve()
  double node_estimate_time_ = 0.0;    // start handle + best estimate
  // Post-LP reduced-cost fixing block (gap branch): degenerate duals +
  // propagateRedCost + complementarityRedcostTighten + second propagate.
  double node_redcost_time_ = 0.0;
  int64_t node_redcost_boundchg_ = 0;
  int64_t node_redcost_infeas_ = 0;
  // Direct per-LP-call profiling (BEERS_NODE_PROFILE): number of node LP
  // resolves and the LP iterations they consumed, to report ms/call,
  // iters/call, ms/iter.
  int64_t node_lp_calls_ = 0;
  int64_t node_lp_iters_ = 0;
  // buckets 0, 1, 2, 3, 4-7, 8-15, 16-31, 32+
  int64_t node_lp_iter_hist_[8] = {0, 0, 0, 0, 0, 0, 0, 0};
  // Sub-split of resolveLp wall (BEERS_NODE_PROFILE): flushDomain, the raw
  // optimizeLp solve, and (by subtraction) post-solve extraction.
  double node_lp_flush_time_ = 0.0;
  double node_lp_solve_time_ = 0.0;
  // Yield of the entry propagation: bound changes it derives, and how often
  // it detects infeasibility (pruning the node before the LP solve). Low
  // yield + high time => the dense FBBT is mostly redundant re-derivation.
  int64_t node_prop_boundchg_ = 0;
  int64_t node_prop_infeas_ = 0;
  // Same yield split for the complementarity propagator alone (called inside
  // propagate()): its time, the bound changes it derives, how often it prunes,
  // and its call count. Lets us separate the compl-propagate yield from the
  // generic KKT FBBT yield. BEERS_NODE_PROFILE only.
  double compl_prop_time_ = 0.0;
  int64_t compl_prop_changes_ = 0;
  int64_t compl_prop_infeas_ = 0;
  int64_t compl_prop_calls_ = 0;
  // Candidate points rejected by the original-space check (after any repair
  // LP), and the largest violation among them, for the end-of-solve report.
  int64_t num_rejected_points_ = 0;
  double max_rejected_violation_ = 0.0;
  // Leaves whose LP point passed the presolved test but was rejected after
  // postsolve: re-solved once at a tighter LP tolerance (retried), accepted
  // after that re-solve (rescued), re-branched on the pairs violated in the
  // original space, or pruned as before because no such pair was
  // branchable.
  std::atomic<int64_t> rejected_leaves_retried_{0};
  std::atomic<int64_t> rejected_leaves_rescued_{0};
  std::atomic<int64_t> rejected_leaves_branched_{0};
  std::atomic<int64_t> rejected_leaves_pruned_{0};
  // The search rules that only a node relaxation other than the default
  // reaches (beers/node/node_relaxation.h): leaf points whose lambda the
  // search completed (or failed to), nodes re-evaluated with a temporary
  // default relaxation, node separations through the pools alone and the
  // rows they refused.
  std::atomic<int64_t> node_lambda_completions_{0};
  std::atomic<int64_t> node_lambda_completion_failures_{0};
  std::atomic<int64_t> node_recoveries_{0};
  std::atomic<int64_t> node_pool_separations_{0};
  std::atomic<int64_t> node_refused_cut_rows_{0};
  // Capacity cuts (SdCapBoundCuts) added while the parallel lock is on, in
  // total and by workers other than worker 0 (the main thread); the -V
  // [async-tree] line reports them, so a test can see that a worker
  // separated a capacity cut with its own incumbent bound.
  std::atomic<int64_t> sdcap_cuts_parallel_{0};
  std::atomic<int64_t> sdcap_cuts_side_workers_{0};
  // The env-gated complementarity separator statistics of this solve and
  // of its sub-MIPs (HighsMipSolver::separation_diagnostics_), printed
  // by HighsMipSolver::reportSolveDiagnostics.  Created by HighsMipSolver::
  // run unless the solver is a sub-MIP that was handed the object of the
  // solve above it (HighsPrimalHeuristics::solveSubMip), which leaves this
  // empty.
  std::unique_ptr<SeparationDiagnostics> separation_diagnostics;
  // The accounts of the solve's own work W (SolveWork.h; read through
  // HighsMipSolverData::solveWork).  Cumulative over the solve, restarts
  // included; the threads are stated in SolveWork.h.
  SolveWork solve_work;

  // The heuristics report (MipHeuristicHook::reportHeuristics): one row per
  // engine the MIP solver runs itself (CLNS, the root lambda overlay, the
  // stock HiGHS heuristics), and the improving
  // incumbents by solution source.  The stock heuristics run on tree
  // workers, so the rows are taken under heuristic_rows_mutex;
  // incumbents_by_source is written by addIncumbent on the solving thread.
  std::mutex heuristic_rows_mutex;
  std::vector<MipHeuristicTally> heuristic_rows;
  int64_t incumbents_by_source[64] = {};
  // One run of the engine `name` (its row is made at the first call).
  // `effort` what it charged (books_effort false: the engine books none),
  // `account` the account it charges, `lp_iterations` -1 unless the row
  // reports them, `effort_n` the part of `effort` charged to the heuristic
  // ledger's no-point account.
  void bookHeuristicRun(const char* name, char source, bool books_effort,
                        double effort, double wall, bool found,
                        bool accepted, double accepted_obj,
                        MipHeuristicTally::Stop stop, bool had_point,
                        MipHeuristicTally::Account account,
                        int64_t lp_iterations = -1, double effort_n = 0.0) {
    std::lock_guard<std::mutex> lk(heuristic_rows_mutex);
    MipHeuristicTally& t = heuristicRow(name, source);
    t.books_effort = books_effort;
    t.account = account;
    ++t.calls;
    t.effort += effort;
    t.effort_n += effort_n;
    t.wall += wall;
    if (found) ++t.points;
    if (accepted) {
      ++t.accepted;
      if (accepted_obj < t.best_accepted) t.best_accepted = accepted_obj;
    }
    if (had_point) ++t.with_point;
    ++t.stops[stop];
    if (lp_iterations >= 0)
      t.lp_iterations = std::max<int64_t>(0, t.lp_iterations) + lp_iterations;
  }
  // A call of `name` that its budget refused.
  void bookHeuristicSkip(const char* name, char source, bool books_effort,
                         MipHeuristicTally::Account account) {
    std::lock_guard<std::mutex> lk(heuristic_rows_mutex);
    MipHeuristicTally& t = heuristicRow(name, source);
    t.books_effort = books_effort;
    t.account = account;
    ++t.stops[MipHeuristicTally::kSkipped];
  }

 private:
  MipHeuristicTally& heuristicRow(const char* name, char source) {
    for (MipHeuristicTally& t : heuristic_rows)
      if (t.name == name) return t;
    heuristic_rows.emplace_back();
    heuristic_rows.back().name = name;
    heuristic_rows.back().source = source;
    return heuristic_rows.back();
  }
};

// One call of a stock HiGHS heuristic (issue #559; beers/docs/heuristics.md,
// "The heuristic ledger").  The scope admits the call through the heuristic ledger at its start
// (MipHeuristicHook::admitHeuristic, MipHeuristicEngine::kStock): the
// caller runs the heuristic only if admitted().  The grant's cap bounds the
// call's sub-MIPs (HighsMipWorker::heurCallIterationLimit); when the scope
// ends the call is charged its price -- each sub-MIP's mip_solve_work and
// every other LP iteration of the call at the same per-iteration rate, in
// effort seconds (wall seconds in wall mode) -- and booked into `name`'s
// row of the heuristics report.  A solve without a ledger (a sub-MIP, a
// PADM block, a solve without the bilevel hook) admits every call and
// books its row with no account.  The scope is not admitted and books
// nothing where the stock heuristics do not apply (HighsMipSolverData::
// stockHeuristicsApply), and with the ledger while mip_heuristic_effort is
// 0.  Out of line in RootPrimal.cpp.
class StockHeuristicScope {
 public:
  StockHeuristicScope(HighsMipSolverData& md, HighsMipWorker& worker,
                      const char* name, char source);
  ~StockHeuristicScope();
  bool admitted() const { return admitted_; }

 private:
  HighsMipSolverData& md_;
  HighsMipWorker& worker_;
  const char* name_;
  char source_;
  bool admitted_ = false;
  bool ledger_ = false;
  bool master_ = true;
  MipHeuristicGrant grant_;
  MipHeuristicTally::Stop stop_ = MipHeuristicTally::kOwn;
  bool had_point_ = false;
  double ub0_ = 0.0;
  int64_t iters0_ = 0;
  double sub_work0_ = 0.0;
  int64_t sub_iters0_ = 0;
  int64_t lp_iters0_ = 0;
  int64_t found0_ = 0;
  double hook_wall0_ = 0.0;
  std::chrono::steady_clock::time_point t0_;
};

}  // namespace bnb
}  // namespace beers

#endif  // BEERS_BNB_MIP_COUNTERS_H_
