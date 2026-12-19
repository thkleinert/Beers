/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsMipSolver written for Beers: the run banner, the Beers
// steps of a root phase (timing baseline, root work mark, log handover), the
// solve diagnostics, the complementarity check of the final solution in the
// original space, the bilevel status rules, the unbounded-or-infeasible
// decision, and the Beers sections of the solving report; and the free
// helpers of beers/bnb/MipSolverHelpers.h.  The forked
// beers/bnb/HighsMipSolver.cpp keeps the upstream members.
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <memory>
#include <mutex>
#include <numeric>
#include <sstream>
#include <thread>

#include "beers/util/det_effort.hpp"
#include "beers/util/env_flag.hpp"
#include "beers/util/log_layout.hpp"
#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "beers/bnb/ComplementarityBranching.h"
#include "beers/bnb/ComplementarityPairCheck.h"
#include "beers/bnb/LambdaCleanup.h"
#include "beers/bnb/MipSolverHelpers.h"
#include "beers/bnb/TreeSearchDriver.h"
#include "beers/util/MemoryProbe.h"
#include "lp_data/HighsLpUtils.h"
#include "lp_data/HighsModelUtils.h"
#include "mip/HighsCliqueTable.h"
#include "mip/HighsCutPool.h"
#include "beers/bnb/HighsDomain.h"
#include "mip/HighsImplications.h"
#include "beers/bnb/HighsLpRelaxation.h"
#include "beers/bnb/HighsMipSolver.h"
#include "beers/bnb/HighsMipSolverData.h"
#include "beers/bnb/HighsMipWorker.h"
#include "mip/HighsPseudocost.h"
#include "beers/bnb/HighsSearch.h"
#include "beers/bnb/HighsSeparation.h"
#include "mip/MipTimer.h"
#include "beers/presolve/HPresolve.h"
#include "beers/presolve/HighsPostsolveStack.h"
#include "presolve/PresolveComponent.h"
#include "util/HighsCDouble.h"
#include "util/HighsIntegers.h"

using namespace beers::bnb;

using std::fabs;

// One-time summary of the parallel configuration (before the restart loop).
// Raw tuning dump: -V only (beers_verbose()). The default view gets the wrapper's
// structured banner instead.
void HighsMipSolver::reportRunBanner() {
  // Honor output_flag: this dump goes to the run log (log_out()), not
  // through highsLogUser, so a silenced solve must skip it here -- the one
  // gate log_options would otherwise have applied (Appendix A residue).
  if (submip || !options_mip_->output_flag ||
      !beers::util::beers_verbose())
    return;
  const int nthreads = highs::parallel::num_threads();
  const bool has_pairs = model_->bilevel_.hasComplementarityPairs();
  const bool tree_on = getMaxNumWorkers() > 1;
  // The loop TreeSearchDriver selects.
  const bool tree_async = tree_on && has_pairs;
  beers::util::log_out() << "[parallel] threads=" << nthreads
            << "  tree-search=" << (tree_on ? "on" : "off");
  if (tree_on) beers::util::log_out() << (tree_async ? " (async)" : " (barrier)");
  beers::util::log_out() << '\n';

  // Full effective configuration: the feature controls (options), then the
  // tree and cut settings.
  {
    beers::util::log_out() << "[config] features";
    for (const auto& c : beers::feature_controls())
      beers::util::log_out() << " " << c.name << "="
                << beers::feature_control_value(*options_mip_, c);
    beers::util::log_out() << "\n";
  }
  beers::util::log_out() << "[config] max-workers=" << getNumTreeWorkers() << "\n";
  beers::util::log_out() << "[config] cuts compl="
            << beers::util::compl_cuts_enabled(*options_mip_)
            << " root="
            << beers::util::compl_root_cuts_lane(*options_mip_)
            << " node="
            << beers::util::compl_node_cuts_lane(*options_mip_)
            << " policy=" << complementarityBranchingPolicyName(*options_mip_)
            << " point=" << complementarityBranchingPointName(*options_mip_)
            << " freq=" << options_mip_->bilevel_complementarity_cut_frequency
            << " globalize="
            << options_mip_->bilevel_node_cut_globalization
            << " redcost="
            << options_mip_->bilevel_reduced_cost_tightening << "\n";
}

// The [root-timing] baseline of a root phase: the root counters and the
// clock at its start, which reportRootTimingBlock subtracts at its end.
RootTimingBaseline HighsMipSolver::rootTimingBaseline() const {
  return RootTimingBaseline{
      mipdata_->counters_.root_lp_time_,       mipdata_->counters_.root_sep_time_,
      mipdata_->counters_.compl_redcost_time_, mipdata_->compl_probe_.total_time,
      mipdata_->counters_.user_solution_cb_time_, timer_.read()};
}

// The work W at the end of the first root evaluation (its internal restarts
// included; a tree restart's root counts as tree work).
void HighsMipSolver::noteRootEndWork() {
  if (mipdata_->counters_.solve_work.root_end < 0.0) {
    mipdata_->counters_.solve_work.root_end = mipdata_->solveWork().total();
    // The heuristic ledger's phase change: the tree allowance from here.
    if (!submip && callback_ && callback_->mip_heuristic_hook) {
      callback_->mip_heuristic_hook->noteSolveWork(
          mipdata_->counters_.solve_work.root_end /
          beers::util::det_ticks_per_sec());
      callback_->mip_heuristic_hook->noteRootEnd();
    }
  }
}

// The handover from the root phase to the tree, stated once: everything
// above is preparation reported in blocks, everything below is the tree
// table and the report, at column 0.  Only for a bilevel model -- a
// vanilla MIP has no root block to hand over from.
// The block closes whatever the root's outcome, a time limit or an optimal
// root inside it included, so the block keeps its time line and its probe
// row and the tree row that follows does not sit under the Root title.
// Only the handover itself needs a search to follow.
void HighsMipSolver::logRootHandover() {
  if (submip || options_mip_->timeless_log ||
      !model_->bilevel_.from_bilevel_driver())
    return;
  // The complementarity probe has no row of its own in the root block --
  // it runs inside the root evaluation rather than reporting from it --
  // and on a pair model it is routinely the most expensive thing in that
  // block (0.10s of 0.12s on interKP-100-100-1-4), so a block that omits
  // it does not explain its own time.
  // Worth a row when it cost measurable time OR decided something: a probe
  // that ran, decided nothing and rounded to 0.00s explains no part of the
  // block's time and is one more line to read past.
  if (mipdata_->compl_probe_.root_decisions > 0 ||
      mipdata_->compl_probe_.total_time >= 0.005) {
    std::string v =
        std::to_string((long long)mipdata_->compl_probe_.root_decisions) +
        " side" + (mipdata_->compl_probe_.root_decisions == 1 ? "" : "s") +
        " decided";
    v += beers::util::log_paren(
        beers::util::log_secs(mipdata_->compl_probe_.total_time));
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "%s",
                 beers::util::log_row("Compl. probe", v).c_str());
  }
  // A search follows: it gets a block of its own, like every phase before
  // it -- title here, the tree table as its body, its time line just
  // above the Solving report.  Otherwise the handover says why no search
  // follows: the tree table's one closing row comes next, and without a
  // line above it that row reads as the start of a search.
  if (modelstatus_ == HighsModelStatus::kNotset) {
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "%s\n%s",
                 beers::util::log_phase_close().c_str(),
                 beers::util::log_title("Branch-and-bound").c_str());
    // The tree that runs, under the first Branch-and-bound title of a
    // multi-threaded run: the Configuration block is printed before the
    // model exists and can only state the rule.
    if (!tree_search_reported_ && highs::parallel::num_threads() > 1) {
      tree_search_reported_ = true;
      const HighsInt workers = getNumTreeWorkers();
      const bool has_pairs = model_->bilevel_.hasComplementarityPairs();
      std::string tree;
      if (workers > 1)
        tree = std::string("parallel, ") +
               (has_pairs ? "asynchronous" : "barrier loop") +
               ", " + std::to_string((long long)workers) + " workers";
      else
        tree = "serial";
      highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "%s",
                   beers::util::log_row("Tree search", tree).c_str());
    }
    beers::util::log_phase_begin();
    beers::util::log_plot_begin();
  } else {
    const std::string handover =
        modelstatus_ == HighsModelStatus::kTimeLimit
            ? "Time limit reached during the root"
            : "Stopped during the root: " +
                  bilevelStatusText(modelstatus_);
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "%s\n%s\n",
                 beers::util::log_phase_close().c_str(),
                 handover.c_str());
    // The tree view's table still records the root's state and the
    // final one (it replaces the tree table in every log but -V's).
    beers::util::log_plot_begin();
  }
}

// Diagnostic and instrumentation reporting at the end of a solve: the
// per-worker busy/idle profile, the final
// per-separator cut totals flush, the BEERS_NODE_PROFILE breakdown, the
// BEERS_LAMBDA_CLEANUP_STATS line and the complementarity separator
// statistics.  Everything here is either env-gated or
// output_flag-gated; none of it affects the solution or the model status.
void HighsMipSolver::reportSolveDiagnostics() {
// Per-worker busy time / idleness (only meaningful when >1 worker ran).
if (!submip && options_mip_->output_flag &&
    mipdata_->counters_.worker_busy_time_.size() > 1) {
  double busiest = 0.0, total = 0.0;
  for (double b : mipdata_->counters_.worker_busy_time_) {
    busiest = std::max(busiest, b);
    total += b;
  }
  if (busiest > 0.0) {
    // The run log (log_out()) does not follow what the embedder set
    // log_to_console / log_stream / the user log callback to.  This block
    // is not behind a BEERS_* gate (the [node-profile] one below is), so it
    // is on the default path and belongs in the HiGHS log.  Assembled into
    // one string so the line stays atomic, and emitted at kInfo, which
    // carries no prefix -- the bytes are unchanged for the default
    // output_flag=true runs.
    std::ostringstream line;
    line << "[worker-profile] busiest=" << busiest << "s";
    for (size_t i = 0; i < mipdata_->counters_.worker_busy_time_.size(); ++i) {
      const double b = mipdata_->counters_.worker_busy_time_[i];
      line << "  w" << i << "=" << b << "s(idle "
           << (100.0 * (busiest - b) / busiest) << "%)";
    }
    line << "\n";
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "%s",
                 line.str().c_str());
  }
}
// Node points the parallel tree deferred to the heuristic hook
// (HighsMipSolverData::runDeferredNodeQueries); -V only.
if (!submip && options_mip_->output_flag && beers::util::beers_verbose()) {
  std::lock_guard<std::mutex> lk(mipdata_->user_solutions_.deferred_node_mx_);
  if (mipdata_->user_solutions_.deferred_node_buffered_ > 0)
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "[node-hook] deferred node points: buffered=%lld "
                 "evicted=%lld replayed=%lld discarded=%lld "
                 "unreplayed=%lld syncs=%lld max-per-sync=%lld\n",
                 (long long)mipdata_->user_solutions_.deferred_node_buffered_,
                 (long long)mipdata_->user_solutions_.deferred_node_evicted_,
                 (long long)mipdata_->user_solutions_.deferred_node_replayed_,
                 (long long)mipdata_->user_solutions_.deferred_node_discarded_,
                 (long long)mipdata_->user_solutions_.deferred_node_queries_.size(),
                 (long long)mipdata_->user_solutions_.deferred_node_syncs_,
                 (long long)mipdata_->user_solutions_.deferred_node_max_per_sync_);
}
// Final cut summary: how many cuts each separator family added (root
// separation + all workers).  Live worker separation objects are flushed
// here; the root-separation object flushed on destruction at the end of
// root evaluation.
if (!submip) {
  // Flush worker cut stats into sepa_cut_totals; the per-family counts are
  // reported in the solving report's "Cuts" section (see solvingReport).
  for (HighsMipWorker& worker : mipdata_->workers)
    if (worker.sepa_ptr_) worker.sepa_ptr_->flushCutStats();
}
// The run log as well: a silenced solve (a PADM block MIP, possibly on a
// lane thread) prints nothing (see reportRootTimingBlock).  A solve whose
// tree runs at two or more threads gathers no node profile
// (MipCounters::node_profile_) and says so in one line instead.
if (!submip && options_mip_->output_flag && beers::util::beers_node_profile() &&
    !mipdata_->counters_.nodeProfile())
  beers::util::log_out()
      << "Node profile: not reported, it is gathered at one thread only\n";
if (!submip && options_mip_->output_flag &&
    mipdata_->counters_.nodeProfile() &&
    mipdata_->counters_.node_eval_count_) {
  const double p = mipdata_->counters_.node_prop_time_;
  const double l = mipdata_->counters_.node_lp_time_;
  const int64_t n = mipdata_->counters_.node_eval_count_;
  const int64_t bc = mipdata_->counters_.node_prop_boundchg_;
  const int64_t inf = mipdata_->counters_.node_prop_infeas_;
  const int64_t lpc = mipdata_->counters_.node_lp_calls_;
  const int64_t lpi = mipdata_->counters_.node_lp_iters_;
  if (lpc) {
    beers::util::log_out() << "[node-profile] LP-CALLS=" << lpc << "  " << (1e3 * l / lpc)
              << "ms/call  " << (double(lpi) / lpc) << " iters/call  "
              << (lpi ? 1e3 * l / lpi : 0.0) << "ms/iter  (calls/node="
              << (double(lpc) / n) << ")\n";
    const auto* h = mipdata_->counters_.node_lp_iter_hist_;
    beers::util::log_out() << "[node-profile]   iters/call hist: 0=" << (100.0 * h[0] / lpc)
              << "% 1=" << (100.0 * h[1] / lpc) << "% 2=" << (100.0 * h[2] / lpc)
              << "% 3=" << (100.0 * h[3] / lpc) << "% 4-7=" << (100.0 * h[4] / lpc)
              << "% 8-15=" << (100.0 * h[5] / lpc) << "% 16-31="
              << (100.0 * h[6] / lpc) << "% 32+=" << (100.0 * h[7] / lpc) << "%\n";
    const double fl = mipdata_->counters_.node_lp_flush_time_;
    const double sv = mipdata_->counters_.node_lp_solve_time_;
    const double ex = l - fl - sv;
    beers::util::log_out() << "[node-profile]   resolveLp split/call: flush="
              << (1e3 * fl / lpc) << "ms  solve(optimizeLp)=" << (1e3 * sv / lpc)
              << "ms  extract(rest)=" << (1e3 * ex / lpc) << "ms\n";
  }
  beers::util::log_out() << "[node-profile] nodes=" << n << "  entry-propagate=" << p
            << "s (" << (1e3 * p / n) << "ms/node)  node-lp=" << l << "s ("
            << (1e3 * l / n) << "ms/node)  prop/lp="
            << (l > 0 ? p / l : 0.0) << "  yield: boundchg/node="
            << (double(bc) / n) << "  infeas-prune="
            << (100.0 * inf / n) << "% of nodes\n";
  {
    const double et = mipdata_->counters_.node_eval_total_time_;
    const double bt = mipdata_->counters_.node_branch_time_;
    const double inEvalResidual = et - l - p;  // bookkeeping inside eval
    beers::util::log_out() << "[node-profile]   RESIDUAL split: eval-total=" << et << "s ("
              << (1e3 * et / n) << "ms/node)  of which lp=" << l
              << "s prop=" << p << "s in-eval-bookkeeping=" << inEvalResidual
              << "s (" << (1e3 * inEvalResidual / n) << "ms/node)\n";
    beers::util::log_out() << "[node-profile]   RESIDUAL split: branch-total=" << bt
              << "s (" << (1e3 * bt / n)
              << "ms/node, incl strong-branch LPs + child open)\n";
    const double fl = mipdata_->counters_.node_flush_time_;
    const double pr = mipdata_->counters_.node_prelp_other_time_;
    const double postbk = inEvalResidual - fl - pr;  // storeBasis+estimate+aging+compl-check
    beers::util::log_out() << "[node-profile]     in-eval-bookkeeping split: flushDomain+objlim="
              << fl << "s (" << (1e3 * fl / n)
              << "ms/node) symmetry+inference=" << pr << "s post-LP(store+estimate+aging+complchk)="
              << postbk << "s (" << (1e3 * postbk / n) << "ms/node)\n";
    const double cm = mipdata_->counters_.node_commit_time_;
    const double es = mipdata_->counters_.node_estimate_time_;
    beers::util::log_out() << "[node-profile]       post-LP split: commitSolve(storeBasis+"
                 "performAging)="
              << cm << "s (" << (1e3 * cm / n)
              << "ms/node) estimate+getBasis=" << es << "s ("
              << (1e3 * es / n) << "ms/node) complchk+fracint+other="
              << (postbk - cm - es) << "s\n";
    const double rc = mipdata_->counters_.node_redcost_time_;
    beers::util::log_out() << "[node-profile]       post-LP redcost-fixing block: time=" << rc
              << "s (" << (1e3 * rc / n) << "ms/node)  yield: boundchg/node="
              << (double(mipdata_->counters_.node_redcost_boundchg_) / n)
              << "  infeas-prune=" << mipdata_->counters_.node_redcost_infeas_
              << " nodes (" << (100.0 * mipdata_->counters_.node_redcost_infeas_ / n)
              << "%)\n";
    // Search-loop driver clocks: where the wall outside the
    // node LP goes. eval1 = the per-queue-node evaluateNode BEFORE the dive
    // (redundant re-solve of the freshly installed node); theDive = the
    // dive() loop (evaluateNode+branch chain); sepa = node cut separation +
    // storeBasis + basis-consistency; prune/plunge/heur as named.
    const double dq = mipdata_->counters_.drv_queue_time_;
    const double ds = mipdata_->counters_.drv_sepa_time_;
    const double dp = mipdata_->counters_.drv_prune_time_;
    const double dpl = mipdata_->counters_.drv_plunge_time_;
    const double driverSum = dq + ds + dp + dpl;
    beers::util::log_out() << "[node-profile]   SEARCH-LOOP segments(s): queue-pop/push="
              << dq << " sepa+storeBasis=" << ds << " prune+backtrack=" << dp
              << " backtrackPlunge=" << dpl << "  (sum=" << driverSum << "s, "
              << (1e3 * driverSum / n) << "ms/node)\n";
    beers::util::log_out() << "[node-profile]     sepa+storeBasis breakdown: separate()="
              << mipdata_->counters_.drv_sepa_separate_time_
              << "s storeBasis+consistency="
              << mipdata_->counters_.drv_sepa_basis_time_ << "s\n";
  }
  const int64_t cc = mipdata_->counters_.compl_prop_calls_;
  if (cc)
    beers::util::log_out() << "[node-profile]   of which compl-propagate: "
              << mipdata_->counters_.compl_prop_time_ << "s over " << cc
              << " calls  yield: changes/call="
              << (double(mipdata_->counters_.compl_prop_changes_) / cc)
              << "  infeas-prune=" << mipdata_->counters_.compl_prop_infeas_
              << " calls\n";
}
// BEERS_FACE_CANON_STATS: the branching-point strategies' face LPs and what
// the engine did with their points, summed over the searches of this solve.
if (!submip && beers::util::beers_env_on("BEERS_FACE_CANON_STATS", false)) {
  ComplBranchPointStats& fs = mipdata_->compl_branch_point_stats_;
  std::lock_guard<std::mutex> lock(fs.mutex);
  if (fs.lp.calls > 0)
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "[face-canon] calls %lld ok %lld iters %lld fail_status %lld "
                 "fail_obj %lld seconds %.3f setup %.3f rebuilds %lld used "
                 "%lld resolved %lld incumbents %lld prunes %lld fallback "
                 "%lld ticks %.4g dd_nonbasic %lld\n",
                 fs.lp.calls, fs.lp.ok, fs.lp.iters, fs.lp.fail_status,
                 fs.lp.fail_obj, fs.lp.seconds, fs.lp.setup_seconds,
                 fs.lp.rebuilds, fs.used, fs.resolved, fs.incumbents,
                 fs.prunes, fs.fallback, fs.lp.ticks, fs.lp.dd_nonbasic);
  // The face lane's anatomy (the PR #49 node-LP engine's face route).
  if (fs.lp.calls > 0) {
    const HighsLpRelaxation::FaceCanonStats& l = fs.lp;
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "[face-canon-lane] warm %lld hist %lld,%lld,%lld,%lld,%lld,"
                 "%lld,%lld,%lld edits col %lld row %lld path_cols %lld "
                 "fix_flips %lld row_fix_flips %lld same_point %lld t_bounds "
                 "%.3f t_edits %.3f t_solve %.3f t_extract %.3f node_starts "
                 "%lld node_start_iters %lld node_start_offs %lld\n",
                 l.warm_solves, l.hist[0], l.hist[1], l.hist[2], l.hist[3],
                 l.hist[4], l.hist[5], l.hist[6], l.hist[7], l.edit_cols,
                 l.edit_rows, l.path_cols, l.fix_flips, l.row_fix_flips,
                 l.same_point, l.t_bounds, l.t_edits, l.t_solve, l.t_extract,
                 l.node_starts, l.node_start_iters, l.node_start_offs);
  }
}
// Gated like every other diagnostic in cleanupSolve(): now that the feature
// is default-ON this would otherwise write to stdout on every solve of a
// pair-carrying model, ignoring output_flag/log_options -- a behaviour
// change for library consumers and for anything parsing solver output.
if (!submip && options_mip_->output_flag &&
    options_mip_->bilevel_dual_cleanup &&
    beers::util::beers_env_on("BEERS_LAMBDA_CLEANUP_STATS", false)) {
  const auto& lc = *mipdata_->lambda_cleanup_;
  // repair_attempts_ in the gate too: the user-solution repair can fire at
  // the root of a solve that never branches (atlanta-ip closes at 0 nodes),
  // where calls_ is 0 and the line would otherwise be suppressed.
  if (lc.calls_ || lc.refused_ || lc.repair_attempts_)
    beers::util::log_out() << "[lambda-cleanup] calls=" << lc.calls_
              << " lp-iters=" << lc.lp_iters_ << " time=" << lc.time_
              << "s update-time=" << lc.update_time_
              << "s solve-time=" << lc.solve_time_
              << "s pass-time=" << lc.pass_time_
              << "s extract-time=" << lc.extract_time_
              << "s solve-calls=" << lc.solve_calls_
              << " sparse-calls=" << lc.sparse_calls_
              << " bounds-changed/skipped=" << lc.bounds_changed_ << "/" << lc.bounds_skipped_
              << " costs-changed/skipped=" << lc.costs_changed_ << "/" << lc.costs_skipped_
              << " rows-changed/skipped=" << lc.rows_changed_ << "/" << lc.rows_skipped_
              << " cold-retries=" << lc.retries_cold_
              << " fallbacks=" << lc.fallbacks_ << " (infeas="
              << lc.fallback_infeasible_
              << " iterlim=" << lc.fallback_iterlimit_
              << " timelim=" << lc.fallback_timelimit_
              << " error=" << lc.fallback_error_ << ")"
              << " backoff-skips=" << lc.backoff_skips_
              << " refused=" << lc.refused_
              << " infeas-prunes=" << lc.infeas_prunes_
              << " prune-rechecks=" << lc.prune_rechecks_
              << " gap-zero-nodes=" << lc.gapzero_nodes_
              << " incumbent-attempts=" << lc.incumbent_attempts_
              << " accepted=" << lc.incumbents_
              << " picks-changed=" << lc.picks_changed_
              << " pairs-zeroed/violated=" << lc.pairs_zeroed_ << "/"
              << lc.pairs_violated_
              << " usersol-repair=" << lc.repair_attempts_
              << " (within-tol=" << lc.repair_within_tol_
              << " accepted=" << lc.repair_accepted_
              << " over-tol=" << lc.repair_over_tol_
              << " lp-failed=" << lc.repair_lp_failed_
              << " lp-iters=" << lc.repair_lp_iters_
              << " cold-retries=" << lc.repair_retries_cold_
              << " time=" << lc.repair_time_ << "s"
              << " max-residual=" << lc.repair_max_residual_ << ")\n";
}
// The complementarity separator statistics of this solve and its
// sub-MIPs (BEERS_CUT_DIAG, BEERS_CANDSTAT, BEERS_DEPTHSTAT,
// BEERS_FLOORSTAT, BEERS_COMPL_GLOBAL_STATS, BEERS_COUPLING_STATS), to
// stderr whatever output_flag says, by every top-level solve of a model
// with pairs.
if (!submip && mipdata_->counters_.separation_diagnostics &&
    orig_model_->bilevel_.hasComplementarityPairs())
  mipdata_->counters_.separation_diagnostics->report();
}

// Verify the reported original-space solution against the ORIGINAL model's
// complementarity pairs, storing the counts in
// complementarity_num_violated_ / complementarity_violation_.  Returns true
// when the model HAS pairs but the solution could not be lined up against the
// original columns, i.e. the check never ran -- the caller fails closed on
// that, exactly as on a real violation.
bool HighsMipSolver::verifyComplementarityInOriginalSpace(bool havesolution) {
// Cleared before the check below so the values can never be stale from an
// earlier cleanupSolve on this object -- they now feed the model status,
// not just a log line.
complementarity_num_violated_ = 0;
complementarity_violation_ = 0.0;
// Verify the original-space solution against the ORIGINAL model's
// complementarity pairs (column- and row-based).  The search checks pairs
// in the presolved space; a violation here means a presolve reduction or
// pair remapping lost a complementarity, so warn loudly.
// A model WITH pairs whose solution we cannot line up against the original
// columns has not been verified at all.  Leaving complementarity_violation_
// at 0 in that case reports "no violation" for a check that never ran, so
// record it and fail closed below.
const bool have_orig_pairs = orig_model_->bilevel_.hasComplementarityPairs();
bool complementarity_unverified =
    havesolution && have_orig_pairs &&
    (HighsInt)solution_.size() != orig_model_->num_col_;
if (complementarity_unverified)
  highsLogUser(options_mip_->log_options, HighsLogType::kWarning,
               "cannot verify complementarity: solution has %d entries but "
               "the original model has %d columns\n",
               (int)solution_.size(), (int)orig_model_->num_col_);
if (havesolution && (HighsInt)solution_.size() == orig_model_->num_col_ &&
    have_orig_pairs) {
  // Same tolerance and measure as the search's acceptance gate
  // (complementarityFeasible): a pair holds when one part is zero to
  // within mip_feasibility_tolerance, i.e. min(|a|,|b|) <= ctol.  Each part
  // is a bound or row residual, so this is the row/bound feasibility test of
  // the disjunction, in the same units.  The product |a*b| is deliberately
  // not tested: it mixes the units of both parts and flags complementary
  // points whose dual is large.
  const double ctol = options_mip_->mip_feasibility_tolerance;
  HighsInt num_viol = 0;
  double max_viol = 0.0;
  HighsInt max_viol_first = -1, max_viol_second = -1;
  double max_viol_a = 0.0, max_viol_b = 0.0;
  const auto& orig_pairs = orig_model_->bilevel_.pairs;
  const auto& orig_row_pairs = orig_model_->bilevel_.row_pairs;
  // Row activities from calculateRowValuesQuad: the activities
  // solutionFeasible judged this point on when it was accepted (every
  // original-space caller passes calculateRowValuesQuad values, or none).  A
  // plain-double product drifts by several ulps on a long row with large
  // terms, and at |b| ~ 1e10 one ulp exceeds the 1e-6 tolerance, so the
  // final check could otherwise overturn a point the incumbent gate
  // accepted, or pass one it rejected (issue #38).
  std::vector<double> activity;
  size_t num_row_pairs_checked = 0;
  if (!orig_row_pairs.empty() &&
      calculateRowValuesQuad(*orig_model_, solution_, activity) !=
          HighsStatus::kOk) {
    // Not checked at all (release builds, a row-wise matrix -- sizes are
    // guarded above): fail closed, as for a size mismatch.
    complementarity_unverified = true;
    highsLogUser(options_mip_->log_options, HighsLogType::kWarning,
                 "cannot verify row complementarity: row activities of the "
                 "original model could not be computed\n");
  } else if (!orig_row_pairs.empty()) {
    num_row_pairs_checked = orig_row_pairs.size();
  }
  // Column pairs on the original columns of the pair itself.
  using ColSite = OriginalPairSite<HighsLp::ComplementarityPair>;
  auto locateCol = [&](size_t i) -> ColSite {
    ColSite site;
    const auto& pair = orig_pairs[i];
    if (pair.first >= (HighsInt)solution_.size() ||
        pair.second >= (HighsInt)solution_.size())
      return site;
    site.pair = &pair;
    site.value = pair.first;
    site.dual = pair.second;
    return site;
  };
  // Row pairs: the residual is measured from the pair's stored reference
  // bound -- this loop runs in the ORIGINAL model space, where the
  // registration snapshot is authoritative.
  using RowSite = OriginalPairSite<HighsLp::ComplementarityRowPair>;
  auto locateRow = [&](size_t k) -> RowSite {
    RowSite site;
    const auto& pair = orig_row_pairs[k];
    const HighsInt row = pair.first;
    if (row < 0 || row >= orig_model_->num_row_ ||
        pair.second >= (HighsInt)solution_.size())
      return site;
    site.pair = &pair;
    site.value = row;
    site.dual = pair.second;
    return site;
  };
  // The verdict is solutionFeasible's (complPairViolation); `a` is the
  // pair's primal side, the residual from its reference bound (== value for
  // the historic lower-side-at-zero pairs).
  forEachOriginalSpacePair(
      orig_pairs.size(), num_row_pairs_checked, solution_.data(),
      activity.data(), locateCol, locateRow,
      [&](bool is_row, size_t index, double value, double bound_val,
          bool at_upper, double dual) {
        const double a = complPairResidual(at_upper, bound_val, value);
        const double viol =
            complPairViolation(value, bound_val, at_upper, dual, ctol);
        if (viol > ctol) {
          ++num_viol;
          if (viol > max_viol) {
            max_viol = viol;
            max_viol_first = is_row ? orig_row_pairs[index].first
                                    : orig_pairs[index].first;
            max_viol_second = is_row ? orig_row_pairs[index].second
                                     : orig_pairs[index].second;
            max_viol_a = a;
            max_viol_b = dual;
          }
        }
      });
  // Stored unconditionally (0 if no violations) so it always has a
  // meaningful value for solvingReport's Solution status block, not
  // just when something is wrong.
  complementarity_num_violated_ = num_viol;
  complementarity_violation_ = max_viol;
  if (num_viol > 0)
    highsLogUser(options_mip_->log_options, HighsLogType::kWarning,
                 "MIP solution violates %d complementarity pair(s) of the "
                 "original model (max violation %g, at pair "
                 "col/row=%d,col=%d with terms %g and %g)\n",
                 (int)num_viol, max_viol, (int)max_viol_first,
                 (int)max_viol_second, max_viol_a, max_viol_b);
}
  return complementarity_unverified;
}

// The search accepted a point as incumbent iff its upper bound is finite:
// upper_bound and the stored solution change together only in
// HighsMipSolverData::addIncumbent and the start-solution check.
// mipdata_->incumbent is NOT equivalent (runSetup seeds it from any stored
// point, feasible or not).
bool HighsMipSolver::hasAcceptedIncumbent() const {
  return mipdata_ && mipdata_->upper_bound < kHighsInf;
}

// Bilevel models: a kOptimal set from a stored point the search never
// accepted (restart presolve, objective_bound cutoff) and that fails the
// original-space check claims a solution there is none of; decide it as if
// no status had been set (kInfeasible, or kSolveError on a failed pair).
void HighsMipSolver::withdrawUnacceptedPairOptimum(bool feasible,
                                                   bool search_incumbent) {
  const bool pair_model = orig_model_->bilevel_.hasComplementarityPairs();
  if (pair_model && modelstatus_ == HighsModelStatus::kOptimal &&
      !search_incumbent && !feasible)
    modelstatus_ = HighsModelStatus::kNotset;
}

// A node the tree closed without an LP answer (HighsSearch::branch, a node
// with every pair and integer column fixed): an exhausted tree proves neither
// optimality nor infeasibility unless the incumbent is within the
// optimality limit of that node's bound.
void HighsMipSolver::markIncompleteSearch(bool feasible, bool havesolution) {
  const double unsolved_lb =
      mipdata_->unsolved_node_lb_.load(std::memory_order_relaxed);
  if (unsolved_lb < kHighsInf &&
      (modelstatus_ == HighsModelStatus::kNotset ||
       modelstatus_ == HighsModelStatus::kInfeasible) &&
      !(feasible && havesolution &&
        unsolved_lb >= mipdata_->optimality_limit)) {
    highsLogUser(options_mip_->log_options, HighsLogType::kWarning,
                 "A node with lower bound %g was closed without an LP "
                 "answer: the search is incomplete\n",
                 unsolved_lb + model_->offset_);
    modelstatus_ = HighsModelStatus::kUnknown;
  }
}

// kUnboundedOrInfeasible says that presolve found a dual infeasibility, or
// that the root LP was unbounded before any incumbent existed.  It decides
// nothing: the bilevel solver used to read it as "Infeasible" and so called
// an unbounded bilevel problem, and one with a finite optimum behind an
// unbounded relaxation, infeasible (issue #156).  Solving the relaxation
// once more, without presolve and with the run's simplex, tells the two
// apart.  The request asks for the primal simplex from the slack basis; the
// Beers LP engine answers a cold primal request on its own path (kAuto, see
// methodFor in BeersSimplexOwnEngine.cpp), which may be the dual path.
// Either way the answer is Infeasible only with the simplex's
// infeasibility proof, and
// then the bilevel problem is infeasible too, and Unbounded only with an
// unbounded direction from a feasible point: the relaxation is unbounded,
// which the solver reports as such without a verdict on the bilevel
// problem.  The relaxation
// is orig_model_ with complementarity and integrality dropped: every point
// the MIP could accept lies in it.  A stop on the clock reports the time
// limit; any other outcome leaves the verdict undecided.
//
// Bilevel models only, and never in a sub-MIP: stock HiGHS keeps its
// verdict.  The solve happens only on this (rare) status, so it costs
// nothing elsewhere.
void HighsMipSolver::decideUnboundedOrInfeasible() {
  if (modelstatus_ != HighsModelStatus::kUnboundedOrInfeasible || submip ||
      !orig_model_->bilevel_.from_bilevel_driver())
    return;
  const double t0 = timer_.read();
  const double tl = options_mip_->time_limit;
  const double remaining = tl < kHighsInf ? tl - t0 : kHighsInf;
  LpStatus status = LpStatus::kNotSolved;
  if (remaining > 0) {
    // The run's simplex solver (bilevel_simplex_solver), as every auxiliary
    // LP of the MIP solver.
    std::unique_ptr<BeersObjectLp> lp(new BeersObjectLp());
    lp->selectSimplexSolver(*options_mip_);
    LpSettings settings;
    settings.output = LpToggle::kOff;
    settings.threads = LpThreads::kSerial;
    settings.primal_feasibility_tolerance =
        options_mip_->primal_feasibility_tolerance;
    settings.dual_feasibility_tolerance =
        options_mip_->dual_feasibility_tolerance;
    HighsLp relaxation = *orig_model_;
    relaxation.integrality_.clear();
    relaxation.bilevel_ = decltype(relaxation.bilevel_)();
    LpSolveRequest request;
    request.start = LpStart::kCold;
    request.method = LpMethod::kPrimalSimplex;
    request.presolve = LpToggle::kOff;
    if (remaining < kHighsInf) request.time_limit = remaining;
    LpSolveResult result;
    if (lp->configure(settings) != LpReturn::kError &&
        lp->loadLp(std::move(relaxation)) == LpReturn::kOk &&
        lp->solve(request, result) != LpReturn::kError)
      status = result.status;
  } else {
    status = LpStatus::kTimeLimit;
  }
  const char* verdict = "undecided";
  switch (status) {
    case LpStatus::kInfeasible:
      modelstatus_ = HighsModelStatus::kInfeasible;
      verdict = "infeasible";
      break;
    case LpStatus::kUnbounded:
      modelstatus_ = HighsModelStatus::kUnbounded;
      verdict = "unbounded";
      break;
    case LpStatus::kTimeLimit:
      modelstatus_ = HighsModelStatus::kTimeLimit;
      verdict = "undecided at the time limit";
      break;
    default:
      break;
  }
  highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
               "Infeasible or unbounded: the relaxation is %s (%s, re-solved "
               "without presolve, %.2fs)\n",
               verdict, lpStatusToString(status), timer_.read() - t0);
}

namespace beers {
namespace bnb {

std::string bilevelStatusText(HighsModelStatus status) {
  if (status == HighsModelStatus::kObjectiveTarget)
    return "Objective target reached";
  if (status == HighsModelStatus::kUnbounded) return "Unbounded relaxation";
  return utilModelStatusToString(status);
}

void reportRootTimingBlock(const HighsMipSolver& solver,
                           HighsInt& root_eval_index,
                           const double root_timing_presolve,
                           const double root_timing_setup,
                           const RootTimingBaseline& base) {
  // Honor output_flag, as reportRunBanner does: the block goes to the run
  // log (log_out()), and a silenced solve can run off the main thread.  The
  // PADM lanes solve their MIP blocks (output_flag=false) on their own
  // threads, and a silenced solve must not write the run log (issue #445).
  if (solver.submip || !solver.options_mip_->output_flag ||
      !beers::util::beers_verbose())
    return;
  const HighsMipSolverData& mipdata = *solver.mipdata_;
  const double rt_total = solver.timer_.read() - base.t0;
  // evaluateRootLp time includes the compl redcost/probe calls made within
  // it; subtract them so root-lp shows the pure LP-solve+propagation time.
  const double rt_lp_phase = mipdata.counters_.root_lp_time_ - base.lp0;
  const double rt_sep = mipdata.counters_.root_sep_time_ - base.sep0;
  const double rt_rc = mipdata.counters_.compl_redcost_time_ - base.rc0;
  const double rt_pr = mipdata.compl_probe_.total_time - base.pr0;
  const double rt_lp = std::max(0.0, rt_lp_phase - rt_rc - rt_pr);
  // The root heuristics (PADM + greedy) run inside the user-solution
  // callback, which the fork invokes during root evaluation; time them
  // there and break them out here.
  const double rt_heur = mipdata.counters_.user_solution_cb_time_ - base.heur0;
  // "other" = trivial/feasibility-jump + root heuristics + propagation +
  // misc, i.e. the residual after the accounted sub-steps. Clamped: the
  // buckets approximate a partition of the root-phase wall time.
  const double rt_other = std::max(
      0.0, rt_total - rt_lp - rt_sep - rt_rc - rt_pr - rt_heur);
  // Single per-restart entry, printed as a two-column table rounded to 4
  // decimals. presolve/setup are one-time (shown only on the initial root).
  // Formatted in a local stream and written whole: a PADM block MIP can run
  // this on a lane thread (BEERS_PADM_SOLVER_LOG turns its output on), so
  // the format state of the run log's stream must not change here.
  std::ostringstream os;
  auto row = [&os](const char* name, double v) {
    os << "  " << std::left << std::setw(14) << name << std::right
       << std::setw(10) << v << '\n';
  };
  os << "[root-timing] restart=" << root_eval_index << '\n';
  os << std::fixed << std::setprecision(4);
  os << "  " << std::left << std::setw(14) << "component" << std::right
     << std::setw(10) << "time(s)" << '\n';
  if (root_eval_index == 0) {
    row("presolve", root_timing_presolve);
    row("setup", root_timing_setup);
  }
  row("root-lp", rt_lp);
  row("separation", rt_sep);
  row("compl-redcost", rt_rc);
  row("compl-probe", rt_pr);
  row("heuristics", rt_heur);
  row("other", rt_other);
  row("root(total)", rt_total);
  beers::util::log_out() << os.str();
  ++root_eval_index;
}

void ReportRows::row(const std::string& label,
                     const std::string& value) const {
  std::ostringstream o;
  o << "  " << std::left << std::setw(lw) << label
    << ((int)label.size() >= lw ? " " : "") << value << "\n";
  highsLogUser(log_options, HighsLogType::kInfo, "%s", o.str().c_str());
}

void ReportRows::cont(const std::string& value) const {
  highsLogUser(log_options, HighsLogType::kInfo, "%s%s\n",
               std::string(2 + lw, ' ').c_str(), value.c_str());
}

std::string ReportRows::num(double v) {
  char b[64];
  std::snprintf(b, sizeof(b), "%.12g", v);
  return std::string(b);
}

}  // namespace bnb
}  // namespace beers

// The solving report's line shapes.  On a bilevel run the report is the
// log's last block and takes the same geometry as the blocks before it:
// label column 17, values at column 19, continuations aligned under the
// value.  Upstream's own width is 18, and a vanilla MIP keeps it -- this is
// the wrapper's log, not HiGHS's.
ReportRows HighsMipSolver::reportRows() const {
  const bool bl = orig_model_->bilevel_.from_bilevel_driver();
  const int lw = bl ? beers::util::kLogLabel : 18;
  return ReportRows{options_mip_->log_options, lw};
}

// The -V Timing tree's preparation lines: the wall time the bilevel wrapper
// spent before run() started the solve timer, and its phases.  Nothing on a
// solve without preparation time.
void HighsMipSolver::reportPreparationTiming() const {
  const auto& prep = orig_model_->bilevel_.prep_time;
  if (prep.total > 0.0) {
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "                    %.2f (preparation)\n", prep.total);
    for (const auto& phase : prep.phases)
      highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                   "                        %.2f (%s)\n", phase.second,
                   phase.first.c_str());
  }
}

// The LP iterations' breakdown of a bilevel run under -V: the nonzero parts
// only, then the synthetic ticks.
void HighsMipSolver::reportVerboseLpIterations(const ReportRows& report) const {
  if (mipdata_->sb_lp_iterations)
    report.cont(std::to_string((long long unsigned)mipdata_->sb_lp_iterations) +
                " (strong br.)");
  if (mipdata_->sepa_lp_iterations)
    report.cont(
        std::to_string((long long unsigned)mipdata_->sepa_lp_iterations) +
        " (separation)");
  if (mipdata_->heuristic_lp_iterations)
    report.cont(std::to_string(
                    (long long unsigned)mipdata_->heuristic_lp_iterations) +
                " (heuristics)");
  reportSyntheticTicks(report);
}

// Deterministic work measure (see HEkk::cumulative_synthetic_tick_), printed
// so the tick/second rate can be calibrated against wall clock.
void HighsMipSolver::reportSyntheticTicks(const ReportRows& report) const {
  char tk[64];
  std::snprintf(tk, sizeof(tk), "%.0f", mipdata_->getLp().effort());
  report.row("Synthetic ticks", tk);
}

// The solving report's opening on a bilevel run: the terminal footer stops
// and the Branch-and-bound block closes.
// Logged like every other line (log file, console switch, callbacks),
// one line at a time: a chart row with its escapes can outgrow a
// callback's message buffer as one block.
void HighsMipSolver::reportLogFooter() const {
  const std::string table = beers::util::log_footer_stop();
  size_t a = 0;
  while (a < table.size()) {
    const size_t b = table.find('\n', a);
    const size_t e = b == std::string::npos ? table.size() : b;
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "%s\n",
                 table.substr(a, e - a).c_str());
    a = e + 1;
  }
  highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "%s",
               beers::util::log_phase_close().c_str());
}

// The solving report's Timing rows of a bilevel run without -V: total is the
// solve timer's reading, to which the preparation time before run() is
// added.
// FLAT, and in the phases the log already reported live.  The stock
// tree is four levels deep (Timing -> phase -> sub-phase -> MIP/subMIP
// call counts) and splits the solve across two of them, so reading off
// "what did the root cost" meant adding five lines in your head.  The
// whole breakdown is one -V away.
void HighsMipSolver::reportFlatTiming(const ReportRows& report,
                                      const double total) const {
  const auto& prep = orig_model_->bilevel_.prep_time;
  const double solve_total = profiling_->read(kSolveTime, kMipRecord) +
                             profiling_->read(kSolveTime, kSubMipRecord);
  const double t_heur_node = mipdata_->counters_.user_solution_cb_node_time_;
  const double t_heur_root =
      std::max(0.0, mipdata_->counters_.user_solution_cb_time_ - t_heur_node);
  const double t_sep = mipdata_->counters_.root_sep_time_;
  const double t_rc = mipdata_->counters_.compl_redcost_time_;
  const double t_pr = mipdata_->compl_probe_.total_time;
  // Only the probe / redcost passes that ran INSIDE evaluateRootLp are
  // part of root_lp_time_; subtracting the totals (which include the
  // pass complementarityRootProbe makes from addIncumbent) zeroed this
  // row on probe-heavy instances.
  const double t_lp =
      std::max(0.0, mipdata_->counters_.root_lp_time_ -
                        mipdata_->counters_.compl_redcost_time_in_lp_ -
                        mipdata_->compl_probe_.total_time_in_root_lp);
  const double t_root = t_lp + t_sep + t_heur_root + t_rc + t_pr;
  const double t_bnb = std::max(0.0, solve_total - t_root - t_heur_node);
  const double t_pre = profiling_->read(kPresolveTime, kMipRecord) +
                       profiling_->read(kPresolveTime, kSubMipRecord);
  const double t_post = profiling_->read(kPostsolveTime, kMipRecord) +
                        profiling_->read(kPostsolveTime, kSubMipRecord);
  auto secs = [](double v) { return beers::util::log_secs(v); };
  report.row("Timing", secs(total + prep.total) + " total");
  auto sub = [&](const char* label, double v) {
    std::ostringstream o;
    o << "    " << std::left << std::setw(report.lw - 2) << label
      << ((int)std::string(label).size() >= report.lw - 2 ? " " : "") << secs(v)
      << "\n";
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "%s",
                 o.str().c_str());
  };
  if (prep.total > 0.0) sub("Preparation", prep.total);
  sub("Presolve", t_pre);
  sub("Root", t_root);
  sub("Branch & bound", t_bnb + t_heur_node);
  sub("Postsolve", t_post);
}

// Bilevel: break the solve phase into root sub-phases + branch-and-bound.
// root_lp_time_ includes the compl redcost/probe calls made within root LP
// evaluation, so subtract THOSE (the *_in_lp_ counters, not the totals)
// for the pure root-LP figure; B&B is the residual after all root work.
void HighsMipSolver::reportRootPhaseTiming() const {
  const double solve_total = profiling_->read(kSolveTime, kMipRecord) +
                             profiling_->read(kSolveTime, kSubMipRecord);
  const double t_heur = mipdata_->counters_.user_solution_cb_time_;
  // Split the user-solution-callback time: the Dive-origin part is
  // node-level heuristic work (fired every K-th open node), NOT root
  // heuristics.  Charge it to its own "node heuristics" line so the "root
  // heuristics" figure reflects only the true end-of-root work.
  const double t_heur_node = mipdata_->counters_.user_solution_cb_node_time_;
  const double t_heur_root = std::max(0.0, t_heur - t_heur_node);
  const double t_sep = mipdata_->counters_.root_sep_time_;
  const double t_rc = mipdata_->counters_.compl_redcost_time_;
  const double t_pr = mipdata_->compl_probe_.total_time;
  // Only the probe / redcost passes that ran INSIDE evaluateRootLp are
  // part of root_lp_time_; subtracting the totals (which include the
  // pass complementarityRootProbe makes from addIncumbent) zeroed this
  // row on probe-heavy instances.
  const double t_lp =
      std::max(0.0, mipdata_->counters_.root_lp_time_ -
                        mipdata_->counters_.compl_redcost_time_in_lp_ -
                        mipdata_->compl_probe_.total_time_in_root_lp);
  const double t_bnb =
      std::max(0.0, solve_total - t_heur - t_sep - t_lp - t_rc - t_pr);
  highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
               "                        %.2f (root LP)\n"
               "                        %.2f (root separation)\n"
               "                        %.2f (root heuristics)\n"
               "                        %.2f (compl. probe)\n"
               "                        %.2f (compl. redcost)\n"
               "                        %.2f (node heuristics)\n"
               "                        %.2f (branch & bound)\n",
               t_lp, t_sep, t_heur_root, t_pr, t_rc, t_heur_node, t_bnb);
}

// The open nodes at the stop (the main queue plus what the asynchronous
// tree left in its worker queues) and the process's peak resident set.
// Campaign parsers key on "Open nodes" and "Peak memory"; keep both
// labels and the leading numbers stable.
void HighsMipSolver::reportOpenNodes(const ReportRows& report,
                                     const bool timeless_log) const {
  HighsNodeQueue::Footprint fp = mipdata_->nodequeue.footprint();
  const HighsNodeQueue::Footprint& afp = mipdata_->counters_.async_frontier_;
  fp.nodes += afp.nodes;
  fp.domchgs += afp.domchgs;
  fp.branchings += afp.branchings;
  fp.keys += afp.keys;
  fp.bytes += afp.bytes;
  const double peak_fp = std::max(mipdata_->nodequeue.peakFootprintBytes(),
                                  mipdata_->counters_.async_peak_footprint_bytes_);
  char ob[200];
  std::snprintf(ob, sizeof(ob),
                "%lld (%lld stored changes, %.1f per node; %lld keys; "
                "%.1f MB, peak %.1f MB)",
                (long long)fp.nodes, (long long)fp.domchgs,
                fp.nodes ? double(fp.domchgs) / double(fp.nodes) : 0.0,
                (long long)fp.keys, fp.bytes / 1048576.0,
                peak_fp / 1048576.0);
  report.row("Open nodes", ob);
  const double peak_mb = beers::util::memory_probe::peakRssMb();
  if (!timeless_log && peak_mb >= 0.0) {
    char pb[64];
    std::snprintf(pb, sizeof(pb), "%.0f MB", peak_mb);
    report.row("Peak memory", pb);
  }
}

// Candidate points the original-space check rejected (issue #36): without
// this row a run that rejected every point it found looks as if it found
// none.  Printed only on pair models and only when something was
// rejected, so ordinary logs keep their shape.
void HighsMipSolver::reportRejectedPoints(const ReportRows& report) const {
  const int64_t leaves_retried = mipdata_->counters_.rejected_leaves_retried_;
  const int64_t leaves_rescued = mipdata_->counters_.rejected_leaves_rescued_;
  const int64_t leaves_branched = mipdata_->counters_.rejected_leaves_branched_;
  const int64_t leaves_pruned = mipdata_->counters_.rejected_leaves_pruned_;
  const bool pair_model = orig_model_->bilevel_.hasComplementarityPairs();
  if (pair_model &&
      (mipdata_->counters_.num_rejected_points_ || leaves_retried)) {
    char rj[200];
    std::snprintf(rj, sizeof(rj),
                  "%lld (max violation %.3g; leaves %lld re-solved tight, "
                  "%lld accepted, %lld re-branched, %lld pruned)",
                  (long long)mipdata_->counters_.num_rejected_points_,
                  mipdata_->counters_.max_rejected_violation_,
                  (long long)leaves_retried, (long long)leaves_rescued,
                  (long long)leaves_branched, (long long)leaves_pruned);
    report.row("Rejected points", rj);
    if (!hasAcceptedIncumbent() && mipdata_->counters_.num_rejected_points_)
      highsLogUser(options_mip_->log_options, HighsLogType::kWarning,
                   "No feasible solution accepted, but %lld candidate "
                   "solution(s) were rejected for violating the original "
                   "model by up to %.3g (numerical trouble; see "
                   "'untransformed violations' above)\n",
                   (long long)mipdata_->counters_.num_rejected_points_,
                   mipdata_->counters_.max_rejected_violation_);
  }
}

// The search rules of a node relaxation other than the default; never
// reached by the default, so ordinary logs keep their shape.
void HighsMipSolver::reportNodeRelaxationRules(
    const ReportRows& report) const {
  const int64_t completions = mipdata_->counters_.node_lambda_completions_;
  const int64_t completion_failures = mipdata_->counters_.node_lambda_completion_failures_;
  const int64_t recoveries = mipdata_->counters_.node_recoveries_;
  const int64_t pool_separations = mipdata_->counters_.node_pool_separations_;
  if (completions || completion_failures || recoveries || pool_separations) {
    char nr[200];
    std::snprintf(nr, sizeof(nr),
                  "%lld lambda completions (%lld failed), %lld recoveries, "
                  "%lld pool separations (%lld rows refused)",
                  (long long)completions, (long long)completion_failures,
                  (long long)recoveries, (long long)pool_separations,
                  (long long)mipdata_->counters_.node_refused_cut_rows_.load());
    report.row("Node relaxation", nr);
  }
}

// The solve's own work W (beers/bnb/SolveWork.h): the LP work of the
// whole solve with the heuristics' work excluded, in effort seconds
// (BEERS_TICKS_PER_SEC work units each), at the end of the solve and of
// the first root evaluation; -V adds the parts.
void HighsMipSolver::reportSolveWork(const ReportRows& report) const {
  const double tps = beers::util::det_ticks_per_sec();
  const beers::bnb::SolveWorkParts w = mipdata_->solveWork();
  const double root_end = mipdata_->counters_.solve_work.root_end;
  char wk[160];
  if (root_end >= 0.0)
    std::snprintf(wk, sizeof(wk), "%.3f effort-s (root %.3f)",
                  w.total() / tps, root_end / tps);
  else
    std::snprintf(wk, sizeof(wk), "%.3f effort-s", w.total() / tps);
  report.row("Work", wk);
  if (beers::util::beers_verbose()) {
    std::snprintf(wk, sizeof(wk),
                  "%.3f joint LP, %.3f face, %.3f clean-up, "
                  "%.3f completion",
                  w.joint / tps, w.face / tps, w.cleanup / tps,
                  w.completion / tps);
    report.cont(wk);
    std::snprintf(wk, sizeof(wk),
                  "%.3f probe, %.3f SD root, %.3f root race",
                  w.probe / tps, w.sd_root / tps, w.root_race / tps);
    report.cont(wk);
    std::snprintf(wk, sizeof(wk),
                  "tree workers: %.3f master, %.3f others, %.3f retired",
                  w.master / tps, w.other_workers / tps,
                  w.retired_workers / tps);
    report.cont(wk);
  }
}

// Hinted LP routes (lp_iface/LpRouteTally.h), summed over every LP of the
// run (worker, probe and cleanup clones, sub-MIPs).  Printed on bilevel
// runs whose LPs carry a route only.
void HighsMipSolver::reportLpRoutes(const ReportRows& report) const {
  LpRouteCounts rc;
  lpRouteTallyRead(rc);
  if (rc.any()) {
    int64_t offered = 0, answered = 0, declined = 0;
    for (const LpRouteClassCounts& c : rc.cls) {
      offered += c.offered;
      answered += c.answered;
      declined += c.declined;
    }
    char line[320];
    std::snprintf(line, sizeof(line),
                  "%lld of %lld hinted solves answered by the engine, "
                  "%lld unanswered",
                  (long long)answered, (long long)offered,
                  (long long)declined);
    report.row("LP routes", line);
    for (int k = 0; k < kLpRouteClassCount; ++k) {
      const LpRouteClassCounts& c = rc.cls[k];
      if (!c.offered) continue;
      std::snprintf(
          line, sizeof(line),
          "%s: %lld offered, %lld answered, %lld unanswered, %lld unshaped, "
          "%lld clamped; it %lld engine, %lld unanswered, %lld standard; "
          "%.2fs engine, %.2fs standard",
          lpRouteClassName(LpRouteClass(k)), (long long)c.offered,
          (long long)c.answered, (long long)c.declined,
          (long long)c.unshaped, (long long)c.clamped,
          (long long)c.engine_iterations, (long long)c.declined_iterations,
          (long long)c.standard_iterations, c.engine_us * 1e-6,
          c.standard_us * 1e-6);
      report.cont(line);
    }
    // The shape rules that kept requests from the engine, where any did.
    {
      std::string rules;
      for (int k = 0; k < kLpRouteClassCount; ++k)
        for (int r = 0; r < kLpRouteRefusalCount; ++r) {
          if (!rc.refused[k][r]) continue;
          if (!rules.empty()) rules += ", ";
          rules += std::string(lpRouteClassName(LpRouteClass(k))) + " " +
                   lpRouteRefusalName(LpRouteRefusal(r)) + " " +
                   std::to_string((long long)rc.refused[k][r]);
        }
      if (!rules.empty()) report.cont("not taken by rule: " + rules);
    }
    // The cold route's declines, by stage and engine reason.
    {
      std::string declines;
      for (int k = 0; k < kLpColdStageCount; ++k)
        for (int r = 0; r < kLpColdReasonCount; ++r) {
          if (!rc.cold_declines[k][r]) continue;
          if (!declines.empty()) declines += ", ";
          declines += std::string(lpRouteColdStageName(LpColdStage(k))) +
                      " " + lpRouteColdReasonName(r) + " " +
                      std::to_string((long long)rc.cold_declines[k][r]);
        }
      if (!declines.empty()) report.cont("cold declines: " + declines);
    }
    // The heuristic classes' declines, by class and engine reason.
    {
      std::string declines;
      for (int k = 0; k < kLpRouteHeuristicCount; ++k)
        for (int r = 0; r < kLpColdReasonCount; ++r) {
          if (!rc.heuristic_declines[k][r]) continue;
          if (!declines.empty()) declines += ", ";
          declines +=
              std::string(lpRouteClassName(
                  LpRouteClass(kLpRouteHeuristicFirst + k))) +
              " " + lpRouteColdReasonName(r) + " " +
              std::to_string((long long)rc.heuristic_declines[k][r]);
        }
      if (!declines.empty()) report.cont("heuristic declines: " + declines);
      std::string retries;
      for (int k = 0; k < kLpRouteHeuristicCount; ++k) {
        if (!rc.heuristic_retries[k][0]) continue;
        if (!retries.empty()) retries += ", ";
        retries += std::string(lpRouteClassName(
                       LpRouteClass(kLpRouteHeuristicFirst + k))) +
                   " " + std::to_string((long long)rc.heuristic_retries[k][1]) +
                   " of " +
                   std::to_string((long long)rc.heuristic_retries[k][0]);
      }
      if (!retries.empty())
        report.cont("heuristic solves answered by a primal second attempt: " +
                    retries);
    }
    // The blocks of the alternating-direction heuristic: its continuous
    // block solves (the linear ones are LP-interface solves, in the
    // `padm block` row above when they are routed; a quadratic block is
    // a solver object and passes no route); the LPs inside its MIP block
    // solves are part of the class rows above and repeated here.
    if (rc.block.lp_solves || rc.block.mip_solves) {
      std::snprintf(line, sizeof(line),
                    "padm blocks: %lld continuous solves "
                    "(%lld it, %.2fs), %lld MIP solves (%.2fs)",
                    (long long)rc.block.lp_solves,
                    (long long)rc.block.lp_iterations,
                    rc.block.lp_us * 1e-6, (long long)rc.block.mip_solves,
                    rc.block.mip_us * 1e-6);
      report.cont(line);
      if (rc.block.mip_solves) {
        std::string rows;
        for (int k = 0; k < kLpRouteClassCount; ++k) {
          const int64_t* c = rc.block.cls[k];
          if (!c[0]) continue;
          std::snprintf(line, sizeof(line),
                        "%s %lld offered, %lld answered, %lld unanswered, "
                        "%lld unshaped, %lld clamped; ",
                        lpRouteClassName(LpRouteClass(k)), (long long)c[0],
                        (long long)c[1], (long long)c[2], (long long)c[3],
                        (long long)c[4]);
          rows += line;
        }
        std::snprintf(line, sizeof(line), "standard %lld solves, %lld it",
                      (long long)rc.block.standard_solves,
                      (long long)rc.block.standard_iterations);
        if (!rows.empty() || rc.block.standard_solves)
          report.cont("padm block LPs: " + rows + line);
      }
    }
    std::snprintf(line, sizeof(line),
                  "bootstrap: %lld loads, %lld cold starts (%lld from "
                  "slack), %lld cold restores, %lld drops",
                  (long long)rc.workspace_loads, (long long)rc.cold_starts,
                  (long long)rc.slack_starts, (long long)rc.cold_restores,
                  (long long)rc.drops);
    report.cont(line);
    std::snprintf(line, sizeof(line),
                  "recovery: %lld solves restarted from the reached basis, "
                  "%lld from the entry basis, %lld as a standalone solve; "
                  "%lld through a pivot small only in the scaled LP "
                  "(%lld answered)",
                  (long long)rc.recovered_fresh,
                  (long long)rc.recovered_entry,
                  (long long)rc.recovered_standalone,
                  (long long)rc.small_pivot_restarts,
                  (long long)rc.small_pivot_answered);
    report.cont(line);
    std::snprintf(line, sizeof(line),
                  "standard: %lld solves, %lld it, %.2fs",
                  (long long)rc.standard_solves,
                  (long long)rc.standard_iterations, rc.standard_us * 1e-6);
    report.cont(line);
    // Every built-in simplex solve of the run, on any solver object.
    std::snprintf(line, sizeof(line), "built-in simplex: %lld solves, %lld it",
                  (long long)rc.builtin_simplex_solves,
                  (long long)rc.builtin_simplex_iterations);
    report.cont(line);
    // Every solve of the engine as a solver object's own simplex solver
    // (bilevel_simplex_solver = beers-lp), on any solver object.
    if (rc.seam_simplex_solves || rc.seam_basis_installs) {
      std::snprintf(line, sizeof(line),
                    "engine simplex in solver objects: %lld solves "
                    "(%lld unanswered), %lld it, %lld basis installs",
                    (long long)rc.seam_simplex_solves,
                    (long long)rc.seam_simplex_unanswered,
                    (long long)rc.seam_simplex_iterations,
                    (long long)rc.seam_basis_installs);
      report.cont(line);
    }
  }
}

// Cuts added, per separator family (flushed from the workers in
// cleanupSolve). Names carry a "Separation: " prefix that we strip here.
void HighsMipSolver::reportCuts(const ReportRows& report) const {
  if (!mipdata_->counters_.sepa_cut_totals.empty()) {
    int64_t total_cuts = 0;
    for (const auto& e : mipdata_->counters_.sepa_cut_totals) total_cuts += e.second.first;
    report.row("Cuts", std::to_string((long long)total_cuts));
    for (const auto& e : mipdata_->counters_.sepa_cut_totals) {
      std::string name = e.first;
      const std::string pfx = "Separation: ";
      if (name.rfind(pfx, 0) == 0) name = name.substr(pfx.size());
      report.cont(std::to_string((long long)e.second.first) + " " + name + " (" +
           std::to_string((long long)e.second.second) + " calls)");
      // Sub-family split for separators that mix cut families (see
      // HighsSeparator::cutBreakdown).  The family total above is a
      // pool+local-row delta over the whole separator, so on its own it
      // conflates families with different validity scope, delivery and
      // controls -- the complementarity separator's Balas intersection cuts
      // and its bound-product cuts.  Sub-lines are delivery stages and do
      // NOT sum to the total; all-zero rows are skipped.
      auto sub = mipdata_->counters_.sepa_cut_breakdown.find(e.first);
      if (sub != mipdata_->counters_.sepa_cut_breakdown.end())
        for (const auto& s : sub->second) {
          if (s.second == 0) continue;
          // One level under the family line, which sits at the value column.
          highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                       "%s%lld %s\n", std::string(2 + report.lw + 2, ' ').c_str(),
                       (long long)s.second, s.first.c_str());
        }
    }
    // Pool-side fate of the bound-product cuts: unlike the node-local
    // intersection cuts they go to the pool from globally valid bounds, so
    // they are subject to the pool's efficacy selection and aging.  Summed
    // over every pool (worker-local pools included).
    int64_t bpc_in = 0, bpc_out = 0;
    for (const HighsCutPool& p : mipdata_->cutpools) {
      bpc_in += p.getBpcPoolAdded();
      bpc_out += p.getBpcPoolDeleted();
    }
    if (bpc_in)
      highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                   "                      %lld bound-product still in pool "
                   "(%lld accepted, %lld aged out)\n",
                   (long long)(bpc_in - bpc_out), (long long)bpc_in,
                   (long long)bpc_out);
  }
}
