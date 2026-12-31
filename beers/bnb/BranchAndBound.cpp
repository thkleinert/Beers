// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT
//
// Derived from HiGHS 1.15.1 highs/mip/HighsMipSolver.cpp; modified for Beers.
// HiGHS: Copyright (c) 2026 HiGHS. Available under the MIT License;
// see third_party/highs/LICENSE.txt.
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "beers/bnb/BranchAndBound.h"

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
#include "lp_data/HighsLpUtils.h"
#include "lp_data/HighsModelUtils.h"
#include "mip/HighsCliqueTable.h"
#include "beers/bnb/ComplementarityBranching.h"
#include "beers/bnb/ComplementarityPairCheck.h"
#include "beers/bnb/InstancePointCheck.h"
#include "beers/bnb/SideViolation.h"
#include "beers/bnb/LambdaCleanup.h"
#include "beers/bnb/BranchAndBoundHelpers.h"
#include "mip/HighsCutPool.h"
#include "beers/bnb/VariableDomain.h"
#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "mip/HighsImplications.h"
#include "beers/bnb/LpRelaxation.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/TreeWorker.h"
#include "mip/HighsPseudocost.h"
#include "beers/bnb/NodeSearch.h"
#include "beers/bnb/CutSeparation.h"
#include "beers/bnb/TreeSearchDriver.h"
#include "mip/MipTimer.h"
#include "beers/util/MemoryProbe.h"
#include "beers/presolve/Presolver.h"
#include "beers/presolve/PostsolveStack.h"
#include "presolve/PresolveComponent.h"
#include "util/HighsCDouble.h"
#include "util/HighsIntegers.h"

using namespace beers::bnb;

using std::fabs;

BranchAndBound::BranchAndBound(HighsCallback& callback,
                               const BeersOptions& options, const HighsLp& lp,
                               const HighsSolution& solution, bool submip,
                               HighsInt submip_level)
    : callback_(&callback),
      options_mip_(&options),
      model_(&lp),
      orig_model_(&lp),
      solution_objective_(kHighsInf),
      submip(submip),
      submip_level(submip_level),
      pair_lineage(lp.bilevel_.hasComplementarityPairs()),
      rootbasis(nullptr),
      pscostinit(nullptr),
      clqtableinit(nullptr),
      implicinit(nullptr) {
  timer_.setPrintfFlag(options_mip_->output_flag, options_mip_->log_to_console);
  assert(!submip || submip_level > 0);
  max_submip_level = 0;
  // Initialise empty terminator
  initialiseTerminator();
  assert(termination_status_ == HighsModelStatus::kNotset);
  if (solution.value_valid) {
#ifndef NDEBUG
    // MIP solver doesn't check row residuals, but they should be OK
    // so validate using assert
    bool valid, integral, feasible;
    assessLpPrimalSolution("For debugging: ", options, lp, solution, valid,
                           integral, feasible);
    assert(valid);
#endif
    // Initial solution can be infeasible, but need to set values for violation
    // and objective
    HighsCDouble quad_solution_objective_;
    // A pair model's point is judged on calculateRowValuesQuad activities
    // (nullptr makes solutionFeasible compute them), the ones
    // verifyComplementarityInOriginalSpace re-judges it on at the end if no
    // better point replaces it; plain MIP keeps the passed row values.
    const bool has_pairs = orig_model_->bilevel_.hasComplementarityPairs();
    solutionFeasible(orig_model_, solution.col_value,
                     has_pairs ? nullptr : &solution.row_value,
                     bound_violation_, row_violation_, integrality_violation_,
                     complementarity_violation_, quad_solution_objective_);
    solution_objective_ = double(quad_solution_objective_);
    solution_ = solution.col_value;
  }
}

BranchAndBound::~BranchAndBound() = default;

// One root evaluation phase (the body of run()'s restart target): pre-root
// heuristics, evaluateRootNode inside the explicit root-eval window, the
// [root-timing] diagnostic and the post-root cut aging.  Returns false when
// the solve must stop.
bool BranchAndBound::runRootRestartPhase(TreeWorker& master_worker,
                                         HighsInt& root_eval_index,
                                         const double root_timing_presolve,
                                         const double root_timing_setup) {
  // Check limits have not been reached before evaluating root node
  if (mipdata_->checkLimits()) return false;
  // Taken before the AfterSetup external-solution query because the root
  // heuristics (the user-solution callback) may fire at that origin.
  const RootTimingBaseline rt_base = rootTimingBaseline();
  // Possibly query existence of an external solution
  if (!submip)
    mipdata_->queryExternalSolution(
        solution_objective_, kExternalMipSolutionQueryOriginAfterSetup);

  // Apply the trivial heuristics
  profiling_->start(kMipClockTrivialHeuristics);
  HighsModelStatus returned_model_status = mipdata_->trivialHeuristics();
  profiling_->stop(kMipClockTrivialHeuristics);
  if (modelstatus_ == HighsModelStatus::kNotset &&
      returned_model_status == HighsModelStatus::kInfeasible) {
    // trivialHeuristics can spot trivial infeasibility, so act on it
    modelstatus_ = returned_model_status;
    return false;
  }
  // Apply the feasibility jump heuristic (if enabled).  It is blind to
  // complementarity pairs: addIncumbent rejects a point that violates one, so
  // here it runs on no pair model.  On a pair model with integer columns it
  // runs in the root evaluation, on the leader part, and its point goes to the
  // completion (BranchAndBoundData::feasibilityJumpOnPairs).
  if (options_mip_->mip_heuristic_run_feasibility_jump &&
      !model_->bilevel_.hasComplementarityPairs()) {
    profiling_->start(kMipClockFeasibilityJump);
    HighsModelStatus returned_model_status = HighsModelStatus::kNotset;
    {
      // heuristic ledger and report (beers/bnb/MipCounters.h)
      beers::bnb::StockHeuristicScope stock(*mipdata_, master_worker,
                                            "Feasibility jump", 'J');
      if (stock.admitted())
        returned_model_status =
            mipdata_->feasibilityJump(master_worker, *model_);
    }
    profiling_->stop(kMipClockFeasibilityJump);
    if (modelstatus_ == HighsModelStatus::kNotset &&
        returned_model_status == HighsModelStatus::kInfeasible) {
      // feasibilityJump can spot trivial infeasibility, so act on it
      modelstatus_ = returned_model_status;
      return false;
    }
  }
  // End of pre-root-node heuristics
  if (profiling_->mip_ && !submip)
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - starting evaluate root node\n",
                 timer_.read());
  profiling_->start(kMipClockEvaluateRootNode);
  // Explicit root-eval window for separators: mipdata_->num_nodes is only
  // flushed AFTER a plunge completes, so "num_nodes == 0" stays true for
  // every node of the first plunge -- separators that key root vs node
  // decisions (or persistent state, like the provisional SD cuts) on it
  // would misclassify those calls.  Restarts happen inside this window.
  mipdata_->root_eval_active_ = true;
  mipdata_->evaluateRootNode(master_worker);
  mipdata_->root_eval_active_ = false;
  noteRootEndWork();
  logRootHandover();
  profiling_->stop(kMipClockEvaluateRootNode);
  reportRootTimingBlock(*this, root_eval_index, root_timing_presolve,
                        root_timing_setup, rt_base);
  if (this->terminate()) {
    modelstatus_ = this->terminationStatus();
    return false;
  }
  if (profiling_->mip_ && !submip)
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - completed evaluate root node\n",
                 timer_.read());
  // age 5 times to remove stored but never violated cuts after root
  // separation
  profiling_->start(kMipClockPerformAging0);
  mipdata_->getCutPool().performAging();
  mipdata_->getCutPool().performAging();
  mipdata_->getCutPool().performAging();
  mipdata_->getCutPool().performAging();
  mipdata_->getCutPool().performAging();
  profiling_->stop(kMipClockPerformAging0);
  return true;
}

void BranchAndBound::run() {
  modelstatus_ = HighsModelStatus::kNotset;
  max_submip_level = std::max(submip_level, max_submip_level);
  // Start the timer local to BranchAndBound - independent of the
  // timer passed from Highs as a pointer that's used in
  // HighsProfiling
  this->timer_.start();
  improving_solution_file_ = nullptr;
  if (!submip && options_mip_->mip_improving_solution_file != "")
    improving_solution_file_ =
        fopen(options_mip_->mip_improving_solution_file.c_str(), "w");

  const bool own_separation_diagnostics =
      !submip || separation_diagnostics_ == nullptr;
  const bool started_with_pairs = pair_lineage;
  solve(own_separation_diagnostics, nullptr);
  if (mipdata_->presolve_point_refused_ &&
      options_mip_->presolve != kHighsOffString) {
    // Presolve's reductions are not confirmed on the original model, so the
    // original model is solved again, without presolve and with new solver
    // data; a stored solution it accepts is the start.  Of the first solve only
    // that solution, the work counts and the state of the heuristic hook
    // remain (its ledger, its "root done" marks and the boxes it took from
    // the presolved model): the hook proposes points, each checked on the
    // original model, and no bound.  Without presolve no column leaves the
    // model, so this happens at most once.
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "The original model does not confirm the point presolve "
                 "left: solving again without presolve\n");
    if (profiling_->running(kSolveTime)) profiling_->stop(kSolveTime);
    unreduced_options_.reset(new BeersOptions(*options_mip_));
    unreduced_options_->presolve = kHighsOffString;
    options_mip_ = unreduced_options_.get();
    modelstatus_ = HighsModelStatus::kNotset;
    model_ = orig_model_;
    if (!storedSolutionFeasible()) {
      solution_.clear();
      solution_objective_ = kHighsInf;
    }
    pair_lineage = started_with_pairs;
    // A restart leaves these two pointing at its own locals.
    rootbasis = nullptr;
    pscostinit = nullptr;
    solve(own_separation_diagnostics, std::move(mipdata_));
  }
  cleanupSolve();
}

// One solve of model_, from presolve to the end of the tree search; run()
// derives the reported result from the state it leaves.
void BranchAndBound::solve(const bool own_separation_diagnostics,
                           std::unique_ptr<BranchAndBoundData> refused) {
  mipdata_ = decltype(mipdata_)(new BranchAndBoundData(*this));
  if (own_separation_diagnostics) {
    mipdata_->counters_.separation_diagnostics.reset(
        new beers::bnb::SeparationDiagnostics());
    separation_diagnostics_ = mipdata_->counters_.separation_diagnostics.get();
  }
  for (HighsInt iLp = 0; iLp < static_cast<HighsInt>(mipdata_->lps.size());
       iLp++)
    mipdata_->lps[iLp].setProfiling(this->profiling_);
  assert(profiling_);
  // The solve time clock shouldn't be running on entry
  assert(!profiling_->running(kSolveTime));
  // Wall time of the top-level presolve and setup phases, surfaced once in the
  // first [root-timing] block below (always on, independent of MIP profiling).
  double root_timing_presolve = 0.0;
  double root_timing_setup = 0.0;
  profiling_->start(kPresolveTime);
  profiling_->start(kMipClockInit);
  mipdata_->init();
  if (refused) mipdata_->continueWorkCounts(*refused);
  refused.reset();
#ifdef HIGHS_DEBUGSOL
  mipdata_->debugSolution.activate();
  bool debugSolActive = false;
  std::swap(mipdata_->debugSolution.debugSolActive, debugSolActive);
#endif
  profiling_->stop(kMipClockInit);
  profiling_->start(kMipClockRunPresolve);
  double compl_presolve_time = 0.0;
  {
    extern thread_local double presolver_compl_time_global;
    presolver_compl_time_global = 0.0;  // measure just this presolve
    const double _t0 = timer_.read();
    mipdata_->runMipPresolve(options_mip_->presolve_reduction_limit);
    root_timing_presolve = timer_.read() - _t0;
    compl_presolve_time = presolver_compl_time_global;
  }
  profiling_->stop(kMipClockRunPresolve);
  profiling_->stop(kPresolveTime);
  // Presolve timing split: total wall time and the complementarity-presolve
  // portion (the rest is the generic presolve rounds). Only when the
  // model has complementarity pairs, and not for sub-MIPs / timeless logging
  // (keeps the reference test output deterministic).
  if (!submip && !options_mip_->timeless_log &&
      model_->bilevel_.from_bilevel_driver()) {
    // The Presolve row of the KKT model block the driver opened: the model as
    // it will actually be solved, plus what presolve cost.  The
    // regular/complementarity split only says something when the model HAS
    // pairs; a model whose pairs the bilevel presolve all resolved gets the
    // total alone rather than a "complementarity 0.00s" that is true by
    // construction.
    const bool has_pairs = model_->bilevel_.hasComplementarityPairs();
    const long long pairs =
        (long long)(model_->bilevel_.pairs.size() +
                    model_->bilevel_.row_pairs.size());
    std::string value = std::to_string(model_->num_row_) + " rows, " +
                        std::to_string(model_->num_col_) + " cols, " +
                        std::to_string(
                            (long long)model_->a_matrix_.value_.size()) +
                        " nonzeros";
    if (pairs) value += ", " + std::to_string(pairs) + " compl. pairs";
    // The two rows answer different questions: this one is the model as it
    // will be solved and what presolve cost IN TOTAL, the next is what
    // happened to the complementarity pairs -- so the complementarity share
    // of the time belongs to that one, next to the census it explains.
    (void)has_pairs;
    highsLogUser(
        options_mip_->log_options, HighsLogType::kInfo, "%s",
        beers::util::log_row(
            "Presolve", value + beers::util::log_paren(
                                    beers::util::log_secs(
                                        root_timing_presolve)))
            .c_str());
    if (mipdata_->display_.compl_col_total_ || mipdata_->display_.compl_row_total_) {
      // The scratch FBBT pass of the complementarity tighten is skipped on
      // models over its work budget; say so, because every certificate it
      // would have supplied is then missing.  Silent when nothing skipped.
      int64_t fbbt_calls = 0, fbbt_budget = 0, fbbt_dried = 0, ub_commits = 0,
              ub_suppressed = 0;
      presolve::complScratchFbbtCounts(fbbt_calls, fbbt_budget, fbbt_dried,
                                       ub_commits, ub_suppressed);
      std::string skips;
      // Finite dual-member upper bounds committed from the scratch pass
      // (C3, the stationarity FBBT).
      if (ub_commits > 0)
        skips += ", " + std::to_string((long long)ub_commits) +
                 " member ub" + (ub_commits == 1 ? "" : "s") + " committed";
      // Finite upper bounds on the follower's FREE duals, committed by the
      // early pass before the initial sweep (C3's free-dual half); -V adds
      // the pass's wall time.
      int64_t fd_commits = 0, fd_budget = 0;
      double fd_secs = 0.0;
      presolve::complFreeDualCounts(fd_commits, fd_budget, fd_secs);
      if (fd_commits > 0)
        skips += ", " + std::to_string((long long)fd_commits) +
                 " free-dual ub" + (fd_commits == 1 ? "" : "s") +
                 " committed";
      if (fd_budget > 0)
        skips += ", free-dual pass over budget";
      if (beers::util::beers_verbose() &&
          (fd_commits > 0 || fd_budget > 0)) {
        char buf[48];
        std::snprintf(buf, sizeof(buf), " (free-dual pass %.3fs)", fd_secs);
        skips += buf;
      }
      // -V / BEERS_PADM_DEBUG only: commits skipped because the pair's primal
      // side was already resolved (the fixed-side-mu guard)
      if (ub_suppressed > 0 &&
          (beers::util::beers_verbose() ||
           beers::util::beers_env_on("BEERS_PADM_DEBUG", false)))
        skips += ", " + std::to_string((long long)ub_suppressed) +
                 " suppressed (primal side resolved)";
      if (fbbt_budget > 0)
        skips += ", scratch FBBT over budget in " +
                std::to_string((long long)fbbt_budget) + " of " +
                std::to_string((long long)fbbt_calls) + " tighten calls";
      const std::string census =
          std::to_string(mipdata_->display_.compl_col_total_) + " column (" +
          std::to_string(mipdata_->display_.compl_col_kept_) + " kept), " +
          std::to_string(mipdata_->display_.compl_row_total_) + " row (" +
          std::to_string(mipdata_->display_.compl_row_kept_) + " kept)" + skips +
          beers::util::log_paren(
              beers::util::log_secs(compl_presolve_time));
      highsLogUser(
          options_mip_->log_options, HighsLogType::kInfo, "%s",
          beers::util::log_row("Compl. presolve", census).c_str());
    }
  }
  // SD/EF finalization: derive the aggregated strong-duality row on the
  // freshly presolved model and append it (plus the regime corners) as
  // permanent rows, before runSetup builds any row-indexed structure.  It
  // runs HERE, after the presolve line above, so its own summary line follows
  // the phase it comes after; it self-gates on the template and on
  // modelstatus_ being unset, which the early return below also requires.
  mipdata_->finalizeRootModel();
  if (profiling_->mip_ && !submip)
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - completed presolve\n", timer_.read());
  // Identify whether time limit has been reached (in presolve)
  if (modelstatus_ == HighsModelStatus::kNotset &&
      timer_.read() >= options_mip_->time_limit)
    modelstatus_ = HighsModelStatus::kTimeLimit;

  if (modelstatus_ != HighsModelStatus::kNotset) {
    // Presolve settled it: no root block will open, so nothing else would
    // close the Single-level Reformulation block the driver opened.
    if (!submip && model_->bilevel_.from_bilevel_driver())
      highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "%s\n",
                   beers::util::log_phase_close().c_str());
    // A feasible stored solution (a MIP start) makes a model that presolve
    // calls infeasible feasible within the tolerances; cleanupSolve then
    // reports it as optimal, and so does this line.
    HighsModelStatus presolve_status = modelstatus_;
    if (presolve_status == HighsModelStatus::kInfeasible &&
        storedSolutionFeasible())
      presolve_status = HighsModelStatus::kOptimal;
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "Presolve: %s\n",
                 utilModelStatusToString(presolve_status).c_str());
    if (modelstatus_ == HighsModelStatus::kOptimal &&
        mipdata_->settleAtPresolvePoint()) {
      mipdata_->lower_bound = mipdata_->presolve_bound_;
      mipdata_->saveReportMipSolution();
    }
    return;
  }

  profiling_->start(kSolveTime);
  if (profiling_->mip_ && !submip)
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - starting  setup\n", timer_.read());
  profiling_->start(kMipClockRunSetup);
#ifdef HIGHS_DEBUGSOL
  mipdata_->debugSolution.debugSolActive = debugSolActive;
#endif
  {
    const double _t0 = timer_.read();
    mipdata_->runSetup();
    root_timing_setup = timer_.read() - _t0;
  }
  profiling_->stop(kMipClockRunSetup);
  if (profiling_->mip_ && !submip)
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - completed setup\n", timer_.read());

  if (mipdata_->getDomain().infeasible()) return;
  // Initialise master worker.
  mipdata_->workers.emplace_back(
      *this, &mipdata_->getLp(), &mipdata_->getDomain(),
      &mipdata_->getCutPool(), &mipdata_->getConflictPool(),
      &mipdata_->getPseudoCost());

  TreeWorker& master_worker = mipdata_->workers[0];

  // One-time summary of the parallel configuration (before the restart
  // loop); -V only (see reportRunBanner).
  reportRunBanner();
  // Resolve the complementarity branching policy once per solve, so a
  // misspelt bilevel_complementarity_branching_policy is reported even when the
  // solve never branches on a pair.
  if (!submip && model_->bilevel_.hasComplementarityPairs())
    complementarityBranchingCheckOptions(*options_mip_);

  // Index of the current root evaluation: 0 for the initial root, then
  // incremented on every restart (the root is re-evaluated per restart).
  HighsInt root_eval_index = 0;

restart:
  if (modelstatus_ == HighsModelStatus::kNotset) {
    // Root evaluation (initial root and every restart), including the
    // [root-timing] diagnostic; see runRootRestartPhase.
    if (!runRootRestartPhase(master_worker, root_eval_index,
                             root_timing_presolve, root_timing_setup))
      return;
  }
  if (mipdata_->nodequeue.empty() || mipdata_->checkLimits()) return;

  mipdata_->updateLowerBound(mipdata_->nodequeue.getBestLowerBound());
  // The node-0 row reports the state the root hands over, so it names the lane
  // that produced the incumbent it prints.  Every display line a root lane
  // would have emitted is suppressed for a bilevel model, so this is the only
  // place that letter can appear; without it the row's Src is blank and the
  // owner of the root incumbent is unrecoverable from the log.
  // A model the driver did not produce keeps the handover row without a
  // source: there every lane prints its own line as it fires, so the letter
  // is already in the table and repeating it here would restate a solution
  // that is not new.
  mipdata_->printDisplayLine(model_->bilevel_.from_bilevel_driver()
                                 ? mipdata_->display_.incumbent_source_
                                 : kSolutionSourceNone);

  // The tree search itself (workers, per-node steps, sync, restarts, both
  // loops) lives in TreeSearchDriver; one instance per root evaluation.
  {
    TreeSearchDriver driver(*this, master_worker);
    if (driver.run()) goto restart;
  }
}

// Turn the search results into the reported bounds and the final model
// status: the (integrality-rounded) dual bound, the primal bound, the node
// and iteration counts, the maximization sense flip, and the status decision
// itself -- including the complementarity override that must beat any status
// set earlier in the solve.
void BranchAndBound::finalizeModelStatus(bool feasible, bool havesolution,
                                         bool point_refuted,
                                         bool search_incumbent) {
  dual_bound_ = mipdata_->lower_bound;
  if (mipdata_->objectiveFunction.isIntegral()) {
    double rounded_lower_bound =
        std::ceil(mipdata_->lower_bound *
                      mipdata_->objectiveFunction.integralScale() -
                  mipdata_->feastol) /
        mipdata_->objectiveFunction.integralScale();
    dual_bound_ = std::max(dual_bound_, rounded_lower_bound);
  }
  dual_bound_ += model_->offset_;
  primal_bound_ = mipdata_->upper_bound + model_->offset_;
  node_count_ = mipdata_->num_nodes;
  total_lp_iterations_ = mipdata_->total_lp_iterations;
  dual_bound_ = std::min(dual_bound_, primal_bound_);
  // A ray of a bilevel model's relaxation bounds nothing.
  if (modelstatus_ == HighsModelStatus::kUnbounded &&
      orig_model_->bilevel_.from_bilevel_driver())
    dual_bound_ = -kHighsInf;
  primal_dual_integral_ = mipdata_->primal_dual_integral.value;

  // adjust objective sense in case of maximization problem
  if (orig_model_->sense_ == ObjSense::kMaximize) {
    dual_bound_ = -dual_bound_;
    primal_bound_ = -primal_bound_;
  }

  withdrawUnacceptedPairOptimum(feasible, search_incumbent);
  markIncompleteSearch(feasible, havesolution);

  if (modelstatus_ == HighsModelStatus::kNotset ||
      modelstatus_ == HighsModelStatus::kInfeasible) {
    if (feasible && havesolution)
      modelstatus_ = HighsModelStatus::kOptimal;
    else if (point_refuted)
      modelstatus_ = HighsModelStatus::kSolveError;
    else
      modelstatus_ = HighsModelStatus::kInfeasible;
  } else if (point_refuted &&
             (search_incumbent || modelstatus_ == HighsModelStatus::kOptimal)) {
    // A status set earlier in the solve must not survive when the INCUMBENT we
    // are about to report violates complementarity or the instance -- and that
    // holds for the LIMIT statuses too, not just kOptimal.  A caller that
    // legitimately accepts a kTimeLimit incumbent would otherwise be handed a
    // bilevel-INFEASIBLE point with no indication anything was wrong, which is
    // the same defect as reporting it optimal, minus the word "optimal".
    //
    // The test is on the search's own incumbent (search_incumbent: the search
    // accepted the point and set a finite upper bound), because only then does
    // the original-space refutation expose a defect (a lost pair).  When
    // nothing was ever accepted, the stored point is only the best REJECTED
    // candidate (saveReportMipSolution keeps one for diagnostics): a point
    // that violates complementarity is not feasible, so the limit stop simply
    // found no feasible point and its status stands.  See cleanupSolve, which
    // also withholds such a candidate from the caller.  kOptimal is the
    // exception: a status that claims a solution must not survive one that
    // fails (other paths set it from a stored point without an incumbent,
    // e.g. the restart presolve and the objective_bound cutoff).
    modelstatus_ = HighsModelStatus::kSolveError;
  }

  // Bilevel models: an Infeasible verdict bounds the objective by +inf (in the
  // original sense), as the Solver API reports it.  A verdict that presolve
  // or decideUnboundedOrInfeasible settles leaves lower_bound at -inf, and
  // the report would print a dual bound of -inf next to "Infeasible".
  if (modelstatus_ == HighsModelStatus::kInfeasible && !submip &&
      orig_model_->bilevel_.from_bilevel_driver())
    dual_bound_ =
        orig_model_->sense_ == ObjSense::kMaximize ? -kHighsInf : kHighsInf;
}

void BranchAndBound::cleanupSolve() {
  reportSolveDiagnostics();
  for (TreeWorker& worker : mipdata_->workers) {
    assert(worker.solutions_.empty());
  }
  if (mipdata_->terminatorActive()) {
    if (mipdata_->terminatorTerminated()) {
      // Indicate that this instance has been interrupted
      modelstatus_ = HighsModelStatus::kHighsInterrupt;
    } else if (!submip) {
      // When sub-MIPs call cleanupSolve(), they generally don't have
      // a termination criterion for the whole MIP solver
      //
      // Possibly allow sub-MIPs to terminate if the time limit is
      // reached
      //
      // No other instance has terminated, so terminate
      mipdata_->terminatorTerminate();
    }
  }

  // Force a final logging line.  Normally sourceless -- it is a summary of
  // where the solve ended, not a report of a new solution.  The exception is a
  // bilevel solve the ROOT already closed: the handover row never printed (the
  // node queue was empty, so run() returned above it), which makes this the
  // only row in the table, and leaving it blank would hide the lane that
  // produced the optimum on exactly the instances where a root heuristic
  // solved the problem outright.
  const bool root_closed_bilevel_solve =
      mipdata_->num_disp_lines == 0 && model_->bilevel_.from_bilevel_driver();
  mipdata_->printDisplayLine(root_closed_bilevel_solve
                                 ? mipdata_->display_.incumbent_source_
                                 : kSolutionSourceCleanup);
  // Stop the solve clock - which won't be running if presolve
  // determines the model status
  if (profiling_->running(kSolveTime)) profiling_->stop(kSolveTime);
  // Need to complete the calculation of P-D integral, checking for NO
  // gap change
  mipdata_->updatePrimalDualIntegral(
      mipdata_->lower_bound, mipdata_->lower_bound, mipdata_->upper_bound,
      mipdata_->upper_bound, false);
  profiling_->start(kPostsolveTime);

  decideUnboundedOrInfeasible();

  bool havesolution = solution_objective_ != kHighsInf;
  bool feasible;
  if (havesolution)
    feasible =
        bound_violation_ <= options_mip_->mip_feasibility_tolerance &&
        integrality_violation_ <= options_mip_->mip_feasibility_tolerance &&
        row_violation_ <= options_mip_->mip_feasibility_tolerance;
  else
    feasible = false;

  const bool complementarity_unverified =
      verifyComplementarityInOriginalSpace(havesolution);

  // CONTRACT: a solution that fails the complementarity test in the ORIGINAL
  // space is not feasible for the bilevel model and must not be reported as
  // kOptimal.  The failure mode is a solver defect (lost pair), not model
  // infeasibility, hence kSolveError -- and no new HighsModelStatus value:
  // the enum is part of the library's API and must only grow at the end,
  // alongside kMax.
  bool point_refuted = false;
  if (havesolution && (complementarity_violation_ >
                           options_mip_->mip_feasibility_tolerance ||
                       complementarity_unverified)) {
    point_refuted = true;
    feasible = false;
  }
  // The same for a point that is feasible for the model but not for the
  // instance: the model was built with a wrong box or row.
  if (feasible && instanceRefutesSolution()) {
    point_refuted = true;
    feasible = false;
  }

  // A feasible stored solution that no setup made the incumbent, because
  // presolve settled the model first (a MIP start of a model presolve calls
  // infeasible), becomes the incumbent now, so that the reported bounds
  // follow from it; an infeasible verdict then closes the gap at it.
  if (feasible && mipdata_->upper_bound == kHighsInf) {
    mipdata_->checkAddSolution();
    if (modelstatus_ == HighsModelStatus::kInfeasible &&
        mipdata_->upper_bound != kHighsInf)
      mipdata_->lower_bound = mipdata_->upper_bound;
  }

  const bool search_incumbent = hasAcceptedIncumbent();
  finalizeModelStatus(feasible, havesolution, point_refuted, search_incumbent);

  profiling_->stop(kPostsolveTime);
  timer_.stop();

  gap_ = fabs(primal_bound_ - dual_bound_);
  if (primal_bound_ == 0.0)
    gap_ = dual_bound_ == 0.0 ? 0.0 : kHighsInf;
  else if (primal_bound_ != kHighsInf)
    gap_ = fabs(primal_bound_ - dual_bound_) / fabs(primal_bound_);
  else
    gap_ = kHighsInf;

  // A bilevel run whose incumbent was refuted claims no bound, as the Solver
  // API reports it (StatusCode::NUMERIC).
  const bool refuted_run = point_refuted && !submip &&
                           modelstatus_ == HighsModelStatus::kSolveError &&
                           orig_model_->bilevel_.from_bilevel_driver();
  if (refuted_run) {
    primal_bound_ =
        orig_model_->sense_ == ObjSense::kMaximize ? -kHighsInf : kHighsInf;
    dual_bound_ = -primal_bound_;
    gap_ = kHighsInf;
    // instanceRefutesSolution named its reason.
    if (complementarity_unverified) {
      refusal_reason_ =
          "numerical trouble: the complementarity of the reported point could "
          "not be checked";
    } else if (refusal_reason_.empty()) {
      char by[40];
      std::snprintf(by, sizeof(by), "%.3g", complementarity_violation_);
      refusal_reason_ =
          std::string("numerical trouble: the reported point violates a "
                      "complementarity by ") +
          by;
    }
  }

  //
  if (options_mip_->output_flag) {
    // solutionstatus is only used in solvingReport, but depends on
    // values of havesolution and feasible that are local to
    // BranchAndBound::cleanupSolve
    const std::string solutionstatus =
        havesolution ? (feasible ? "feasible" : "infeasible") : "-";
    solvingReport(solutionstatus);
  }

  // A stored point the search never accepted is a rejected candidate, kept
  // only so the report above can name its violations.  It is not a solution:
  // withhold it, or Highs::callSolveMip would export its objective and
  // values as the incumbent of a run that found none (a time-limit stop with
  // only a 3.5e-6-infeasible candidate, atlanta-ip under --preset literature).
  // Bilevel (pair) models only, and never in a sub-MIP: any other model
  // keeps and exports its best infeasible point (an infeasible start
  // included), and a parent heuristic reads a sub-MIP's stored point.
  const bool pair_model = orig_model_->bilevel_.hasComplementarityPairs();
  // A FEASIBLE stored point is kept: a start presolve stopped before runSetup
  // could accept it is not a rejected candidate.
  // The refuted incumbent of a bilevel run goes the same way.
  if (refuted_run || (pair_model && !submip && havesolution &&
                      !search_incumbent && !feasible)) {
    solution_.clear();
    solution_objective_ = kHighsInf;
  }

  assert(modelstatus_ != HighsModelStatus::kNotset);

  if (improving_solution_file_ != nullptr) fclose(improving_solution_file_);
}

void BranchAndBound::solvingReport(const std::string& solutionstatus) const {
  std::array<char, 128> gapString =
      getGapString(gap_, primal_bound_, options_mip_);

  bool timeless_log = options_mip_->timeless_log;
  const bool bl = orig_model_->bilevel_.from_bilevel_driver();
  const beers::bnb::ReportRows rows = reportRows();
  // The report is the last thing on screen: the footer gives the terminal
  // back first (leaving the BEERS_BNB_PLOT chart in the scrollback, inside
  // the block), then the Branch-and-bound block closes on its time line (a
  // no-op when the root ended the solve).
  if (bl) reportLogFooter();
  // "Solving report" is NOT retitled: the evaluation repository's
  // compare_runs.py locates the report with
  // rfind('Solving report'), so the string is an interface.  Styling only
  // adds escapes on a terminal, where no script reads.
  highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "\n%s\n",
               bl ? beers::util::log_bold("Solving report").c_str()
                  : "Solving report");
  if (this->orig_model_->model_name_.length())
    rows.row("Model", this->orig_model_->model_name_);
  rows.row("Status", bl ? bilevelStatusText(modelstatus_)
                        : utilModelStatusToString(modelstatus_));
  if (bl && modelstatus_ == HighsModelStatus::kUnbounded)
    rows.row("Reason", beers::util::kUnboundedRelaxationReason);
  if (!submip && rejected_leaf_open_)
    rows.row("Reason",
             std::string("numerical trouble: a node's point satisfies the "
                         "presolved model but not the original one, and the "
                         "node cannot be branched on further") +
                 (options_mip_->presolve != kHighsOffString
                      ? "; solving without presolve can help: -p off (option "
                        "presolve=off)"
                      : ""));
  if (!refusal_reason_.empty()) rows.row("Reason", refusal_reason_);
  rows.row("Primal bound", rows.num(primal_bound_));
  rows.row("Dual bound", rows.num(dual_bound_));
  rows.row("Gap", gapString.data());
  if (!timeless_log)
    rows.row("P-D integral", rows.num(mipdata_->primal_dual_integral.value));
  rows.row("Solution status", solutionstatus);
  if (solutionstatus != "-") {
    rows.cont(rows.num(solution_objective_) + " (objective)");
    rows.cont(rows.num(bound_violation_) + " (bound viol.)");
    rows.cont(rows.num(integrality_violation_) + " (int. viol.)");
    rows.cont(rows.num(row_violation_) + " (row viol.)");
    // Only meaningful (and only printed) for models with native
    // complementarity pairs -- i.e. this bilevel solver's KKT
    // reformulation -- so ordinary MIP solves don't get an irrelevant
    // "0 (compl. viol.)" line.
    if (orig_model_->bilevel_.hasComplementarityPairs())
      rows.cont(std::to_string((int)complementarity_num_violated_) +
                " (compl. viol., max " +
                rows.num(complementarity_violation_) + ")");
  }
  if (!timeless_log) {
    auto callRecord = [&](HighsInt clock) {
      double mip_time = profiling_->read(clock, kMipRecord);
      double submip_time = profiling_->read(clock, kSubMipRecord);
      HighsInt mip_calls = profiling_->numCall(clock, kMipRecord);
      HighsInt submip_calls = profiling_->numCall(clock, kSubMipRecord);
      double total_time = mip_time + submip_time;
      // Only log postsolve if it's written as nonzero
      highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                   "                    %.2f (%s)\n", total_time,
                   profiling_->name[clock].c_str());
      if (mip_calls > 1 || submip_calls > 0) {
        highsLogUser(
            options_mip_->log_options, HighsLogType::kInfo,
            "                        MIP    time [calls] = %.2f [%d]\n",
            mip_time, int(mip_calls));
        if (submip_calls > 0)
          highsLogUser(
              options_mip_->log_options, HighsLogType::kInfo,
              "                        subMIP time [calls] = %.2f [%d]\n",
              submip_time, int(submip_calls));
      }
    };
    double total = timer_.read();
    // Bilevel: the wrapper publishes the wall time it spent BEFORE run()
    // started this timer (instance load, reformulation, UL/LL presolve, cut
    // and heuristic setup).  Fold it into the headline so "Timing" is true
    // wall time, and break it out like the other phases below.
    if (bl && !beers::util::beers_verbose()) {
      reportFlatTiming(rows, total);
    } else {
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "  Timing            %.2f\n",
                 total + orig_model_->bilevel_.prep_time.total);
    reportPreparationTiming();
    callRecord(kPresolveTime);
    callRecord(kSolveTime);
    if (orig_model_->bilevel_.from_bilevel_driver()) reportRootPhaseTiming();
    callRecord(kPostsolveTime);
    }
  }
  rows.row("Max sub-MIP depth", std::to_string(int(max_submip_level)));
  rows.row("Nodes", std::to_string((long long unsigned)mipdata_->num_nodes));
  if (bl) reportOpenNodes(rows, timeless_log);
  if (mipdata_->total_repair_lp)
    rows.row(
        "Repair LPs",
        std::to_string((long long unsigned)mipdata_->total_repair_lp) + " (" +
            std::to_string(
                (long long unsigned)mipdata_->total_repair_lp_feasible) +
            " feasible; " +
            std::to_string(
                (long long unsigned)mipdata_->total_repair_lp_iterations) +
            " iterations)");
  else
    rows.row("Repair LPs", "0");
  reportRejectedPoints(rows);
  reportNodeRelaxationRules(rows);
  rows.row("LP iterations",
           std::to_string((long long unsigned)mipdata_->total_lp_iterations));
  // A model the driver did not produce keeps the MIP report; the bilevel
  // details are verbose-only.
  if (bl && beers::util::beers_verbose()) reportVerboseLpIterations(rows);
  if (!bl) {
    reportSyntheticTicks(rows);
    if (mipdata_->total_lp_iterations) {
      rows.cont(std::to_string((long long unsigned)mipdata_->sb_lp_iterations) +
                " (strong br.)");
      rows.cont(
          std::to_string((long long unsigned)mipdata_->sepa_lp_iterations) +
          " (separation)");
      rows.cont(std::to_string(
                    (long long unsigned)mipdata_->heuristic_lp_iterations) +
                " (heuristics)");
    }
  }
  if (bl && !submip) reportSolveWork(rows);
  if (bl && !submip) reportLpRoutes(rows);
  reportCuts(rows);
  // The heuristics report (-V): the bilevel layer prints the one table from
  // its own engines' rows and the ones the MIP solver ran (MipCounters).
  if (bl && !submip && callback_ && callback_->mip_heuristic_hook)
    callback_->mip_heuristic_hook->reportHeuristics(heuristicReport());
}

MipHeuristicReport BranchAndBound::heuristicReport() const {
  MipHeuristicReport report;
  const double tps = beers::util::det_ticks_per_sec();
  report.work_end = mipdata_->solveWork().total() / tps;
  const double root_end = mipdata_->counters_.solve_work.root_end;
  report.work_root = root_end >= 0.0 ? root_end / tps : -1.0;
  {
    std::lock_guard<std::mutex> lk(mipdata_->counters_.heuristic_rows_mutex);
    report.rows = mipdata_->counters_.heuristic_rows;
  }
  if (hasAcceptedIncumbent()) {
    report.final_source =
        mipdata_->solutionSourceToString(mipdata_->display_.incumbent_source_)
            .c_str()[0];
    report.final_objective = solution_objective_;
  }
  for (int k = 0; k < kSolutionSourceCount && k < 64; ++k)
    if (mipdata_->counters_.incumbents_by_source[k] > 0)
      report.incumbents_by_source.emplace_back(
          mipdata_->solutionSourceToString(k).c_str()[0],
          mipdata_->counters_.incumbents_by_source[k]);
  return report;
}

// Only called in Highs::runPresolve
void BranchAndBound::runMipPresolve(const HighsInt presolve_reduction_limit) {
  mipdata_ = decltype(mipdata_)(new BranchAndBoundData(*this));
  mipdata_->init();
  mipdata_->runMipPresolve(presolve_reduction_limit);
  // Same tail as the solve path (which calls it after printing the presolve
  // line): the SD/EF rows belong to the presolved model this path hands out.
  mipdata_->finalizeRootModel();
}

const HighsLp& BranchAndBound::getPresolvedModel() const {
  return mipdata_->presolvedModel;
}

HighsPresolveStatus BranchAndBound::getPresolveStatus() const {
  return mipdata_->presolve_status;
}

presolve::PostsolveStack BranchAndBound::getPostsolveStack() const {
  return mipdata_->postSolveStack;
}

void BranchAndBound::callbackGetCutPool() const {
  assert(callback_->user_callback);
  assert(callback_->callbackActive(kCallbackMipGetCutPool));
  callback_->clearHighsCallbackOutput();
  HighsCallbackOutput& data_out = callback_->data_out;

  HighsSparseMatrix cut_matrix;
  mipdata_->getLp().getCutPool(data_out.cutpool_num_col,
                               data_out.cutpool_num_cut, data_out.cutpool_lower,
                               data_out.cutpool_upper, cut_matrix);

  // take ownership
  data_out.cutpool_start = std::move(cut_matrix.start_);
  data_out.cutpool_index = std::move(cut_matrix.index_);
  data_out.cutpool_value = std::move(cut_matrix.value_);

  const bool interrupt = mipdata_->interruptFromCallbackWithData(
      kCallbackMipGetCutPool, solution_objective_, "MIP cut pool");
  assert(!interrupt);
}

std::array<char, 128> getGapString(const double gap_,
                                   const double primal_bound_,
                                   const BeersOptions* options_mip_) {
  std::array<char, 128> gapString = {};
  if (gap_ == kHighsInf)
    std::strcpy(gapString.data(), "inf");
  else {
    double printTol = std::max(std::min(1e-2, 1e-1 * gap_), 1e-6);
    auto gapValString = highsDoubleToString(100.0 * gap_, printTol);
    double gapTol = options_mip_->mip_rel_gap;

    if (options_mip_->mip_abs_gap > options_mip_->mip_feasibility_tolerance) {
      gapTol = primal_bound_ == 0.0
                   ? kHighsInf
                   : std::max(gapTol,
                              options_mip_->mip_abs_gap / fabs(primal_bound_));
    }

    if (gapTol == 0.0)
      std::snprintf(gapString.data(), gapString.size(), "%s%%",
                    gapValString.data());
    else if (gapTol != kHighsInf) {
      printTol = std::max(std::min(1e-2, 1e-1 * gapTol), 1e-6);
      auto gapTolString = highsDoubleToString(100.0 * gapTol, printTol);
      std::snprintf(gapString.data(), gapString.size(),
                    "%s%% (tolerance: %s%%)", gapValString.data(),
                    gapTolString.data());
    } else
      std::snprintf(gapString.data(), gapString.size(), "%s%% (tolerance: inf)",
                    gapValString.data());
  }

  return gapString;
}

bool BranchAndBound::solutionFeasible(const HighsLp* lp,
                                      const std::vector<double>& col_value,
                                      const std::vector<double>* pass_row_value,
                                      double& bound_violation,
                                      double& row_violation,
                                      double& integrality_violation,
                                      double& complementarity_violation,
                                      HighsCDouble& obj,
                                      const double tolerance) const {
  bound_violation = 0;
  row_violation = 0;
  integrality_violation = 0;
  complementarity_violation = 0;
  const double mip_feasibility_tolerance =
      tolerance >= 0.0 ? tolerance : options_mip_->mip_feasibility_tolerance;

  obj = lp->offset_;

  if (kAllowDeveloperAssert)
    assert(col_value.size() == static_cast<size_t>(lp->num_col_));
  for (HighsInt i = 0; i != lp->num_col_; ++i) {
    const double value = col_value[i];
    obj += static_cast<HighsCDouble>(lp->col_cost_[i]) * value;

    if (!lp->integrality_.empty() &&
        lp->integrality_[i] == HighsVarType::kInteger) {
      integrality_violation =
          std::max(fractionality(value), integrality_violation);
    }

    bound_violation =
        std::max(bound_violation,
                 sideViolation(value, lp->col_lower_[i], lp->col_upper_[i],
                               mip_feasibility_tolerance));
  }

  // Check row feasibility if there are a positive number of rows.
  //
  // If there are no rows and pass_row_value is nullptr, then
  // row_value_p is also nullptr since row_value is not resized
  if (lp->num_row_ > 0) {
    std::vector<double> row_value;
    if (pass_row_value) {
      if (kAllowDeveloperAssert)
        assert((*pass_row_value).size() == static_cast<size_t>(lp->num_row_));
    } else {
      calculateRowValuesQuad(*lp, col_value, row_value);
    }
    const double* row_value_p =
        pass_row_value ? (*pass_row_value).data() : row_value.data();
    assert(row_value_p);

    for (HighsInt i = 0; i != lp->num_row_; ++i) {
      row_violation = std::max(
          row_violation, sideViolation(row_value_p[i], lp->row_lower_[i],
                                       lp->row_upper_[i],
                                       mip_feasibility_tolerance));
    }

    // Row-based complementarity pairs (row residual vs. its dual column):
    // reuses row_value_p, already computed above for the row-feasibility
    // check. See the column-pair loop below for why this check exists at
    // all -- this function gates every path that can produce a new
    // incumbent (raw B&B candidate, repair LP, heuristics, user-supplied
    // solutions), so it is the right place for it, not an afterthought
    // run once at the very end of the solve.
    if (!lp->bilevel_.row_pairs.empty()) {
      for (const auto& pair : lp->bilevel_.row_pairs) {
        const HighsInt row = pair.first;
        if (row < 0 || row >= lp->num_row_ ||
            pair.second >= (HighsInt)col_value.size())
          continue;
        // residual from the pair's stored reference bound (`lp` is always a
        // model at rest -- orig_model_ or the presolved model -- so the
        // stored bound is its row bound on the pair's side), judged in the
        // rounded form of the row-bound test above (complPairViolation), so
        // the two tests agree on every activity
        const double viol = complPairViolation(
            row_value_p[row], pair.bound_val, pair.at_upper,
            col_value[pair.second], mip_feasibility_tolerance,
            pair.dual_weight);
        complementarity_violation = std::max(complementarity_violation, viol);
        // the bound 0 of the dual, weighed as well
        const double negative = -col_value[pair.second] * pair.dual_weight;
        if (negative > mip_feasibility_tolerance)
          bound_violation = std::max(bound_violation, negative);
      }
    }
  }

  // Column-based complementarity pairs: bound/row/integrality feasibility
  // does not imply complementarity (x_i*lam_i != 0 for a KKT pair).  The
  // repair LP in transformNewIntegerFeasibleSolution clears bilevel_.pairs /
  // bilevel_.row_pairs on its own model, so a repaired point has
  // zero complementarity enforcement unless this function rejects it here.
  for (const auto& pair : lp->bilevel_.pairs) {
    if (pair.first >= (HighsInt)col_value.size() ||
        pair.second >= (HighsInt)col_value.size())
      continue;
    // s side measured as its residual from the pair's reference bound
    // (== value for the lower-side pairs at bound 0), judged in the
    // rounded form of the column-bound test above
    const double viol = complPairViolation(
        col_value[pair.first], pair.bound_val, pair.at_upper,
        col_value[pair.second], mip_feasibility_tolerance);
    complementarity_violation = std::max(complementarity_violation, viol);
  }

  const bool feasible = bound_violation <= mip_feasibility_tolerance &&
                        integrality_violation <= mip_feasibility_tolerance &&
                        row_violation <= mip_feasibility_tolerance &&
                        complementarity_violation <= mip_feasibility_tolerance;
  return feasible;
}

void BranchAndBound::initialiseTerminator(HighsInt num_instance_,
                                          HighsInt my_instance_,
                                          HighsModelStatus* record_) {
  this->termination_status_ = HighsModelStatus::kNotset;
  this->terminator_.clear();
  this->terminator_.initialise(num_instance_, my_instance_, record_);
}

void BranchAndBound::initialiseTerminator(const BranchAndBound& mip_solver) {
  this->terminator_.clear();
  if (!mip_solver.mipdata_->terminatorActive()) return;
  assert(mip_solver.mipdata_->terminatorConcurrency() > 0);
  this->initialiseTerminator(mip_solver.mipdata_->terminatorConcurrency(),
                             mip_solver.mipdata_->terminatorMyInstance(),
                             mip_solver.terminator_.record);
}

void BranchAndBound::setParallelLock(bool lock) const {
  if (!mipdata_->hasMultipleWorkers()) return;
  mipdata_->parallel_lock = lock;
  for (HighsConflictPool& conflictpool : mipdata_->conflictpools) {
    conflictpool.setAgeLock(lock);
  }
  mipdata_->cliquetable.setAllowParallel(!lock && !submip);
}

void BranchAndBound::setProfiling(HighsProfiling* profiling) {
  assert(profiling);
  this->profiling_ = profiling;
}

// The work W at the end of the first root evaluation (its internal restarts
// included; a tree restart's root counts as tree work).
void BranchAndBound::noteRootEndWork() {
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

// Verify the reported original-space solution against the ORIGINAL model's
// complementarity pairs, storing the counts in
// complementarity_num_violated_ / complementarity_violation_.  Returns true
// when the model HAS pairs but the solution could not be lined up against the
// original columns, i.e. the check never ran -- the caller fails closed on
// that, exactly as on a real violation.
bool BranchAndBound::verifyComplementarityInOriginalSpace(bool havesolution) {
// Cleared before the check below so the values can never be stale from an
// earlier cleanupSolve on this object -- they feed the model status,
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
  double max_viol_a = 0.0, max_viol_b = 0.0, max_viol_weight = 1.0;
  const auto& orig_pairs = orig_model_->bilevel_.pairs;
  const auto& orig_row_pairs = orig_model_->bilevel_.row_pairs;
  // Row activities from calculateRowValuesQuad: the activities
  // solutionFeasible judged this point on when it was accepted (every
  // original-space caller passes calculateRowValuesQuad values, or none).  A
  // plain-double product drifts by several ulps on a long row with large
  // terms, and at |b| ~ 1e10 one ulp exceeds the 1e-6 tolerance, so the
  // final check could otherwise overturn a point the incumbent gate
  // accepted, or pass one it rejected.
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
  // the lower-side pairs at bound 0).
  forEachOriginalSpacePair(
      orig_pairs.size(), num_row_pairs_checked, solution_.data(),
      activity.data(), locateCol, locateRow,
      [&](bool is_row, size_t index, double value, double bound_val,
          bool at_upper, double dual, double weight) {
        const double a = complPairResidual(at_upper, bound_val, value);
        const double viol =
            complPairViolation(value, bound_val, at_upper, dual, ctol, weight);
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
            max_viol_weight = weight;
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
                 "col/row=%d,col=%d with terms %g and %g, the latter times "
                 "%g)\n",
                 (int)num_viol, max_viol, (int)max_viol_first,
                 (int)max_viol_second, max_viol_a, max_viol_b,
                 max_viol_weight);
}
  return complementarity_unverified;
}

bool BranchAndBound::instanceRefutesSolution() {
  const InstancePointCheck* check = orig_model_->bilevel_.instance_point_check;
  if (submip || check == nullptr) return false;
  const InstancePointViolation violation =
      check->check(solution_, options_mip_->mip_feasibility_tolerance);
  if (violation.worst.empty()) return false;
  bound_violation_ = std::max(bound_violation_, violation.bound);
  integrality_violation_ =
      std::max(integrality_violation_, violation.integrality);
  row_violation_ = std::max(row_violation_, violation.row);
  refusal_reason_ = violation.reason();
  return true;
}

bool BranchAndBound::storedSolutionFeasible() const {
  const double tolerance = options_mip_->mip_feasibility_tolerance;
  return solution_objective_ != kHighsInf && bound_violation_ <= tolerance &&
         integrality_violation_ <= tolerance && row_violation_ <= tolerance &&
         complementarity_violation_ <= tolerance;
}

// The search accepted a point as incumbent iff its upper bound is finite:
// upper_bound and the stored solution change together only in
// BranchAndBoundData::addIncumbent and the start-solution check.
// mipdata_->incumbent is NOT equivalent (runSetup seeds it from any stored
// point, feasible or not).
bool BranchAndBound::hasAcceptedIncumbent() const {
  return mipdata_ && mipdata_->upper_bound < kHighsInf;
}

// Bilevel models: a kOptimal set from a stored point the search never
// accepted (restart presolve, objective_bound cutoff) and that fails the
// original-space check claims a solution there is none of; decide it as if
// no status had been set (kInfeasible, or kSolveError on a failed pair).
void BranchAndBound::withdrawUnacceptedPairOptimum(bool feasible,
                                                   bool search_incumbent) {
  const bool pair_model = orig_model_->bilevel_.hasComplementarityPairs();
  if (pair_model && modelstatus_ == HighsModelStatus::kOptimal &&
      !search_incumbent && !feasible)
    modelstatus_ = HighsModelStatus::kNotset;
}

// A node the tree closed without a proof (BranchAndBoundData::
// noteUnsolvedNode): an exhausted tree proves neither optimality nor
// infeasibility unless the incumbent is within the optimality limit of that
// node's bound, or better than it by a tolerance-sized gain at most.
void BranchAndBound::markIncompleteSearch(bool feasible, bool havesolution) {
  auto open = [&](const std::atomic<double>& bound) {
    const double lb = bound.load(std::memory_order_relaxed);
    return lb < kHighsInf &&
           !(feasible && havesolution &&
             (lb >= mipdata_->optimality_limit ||
              mipdata_->withinToleranceSizedGain(lb, mipdata_->upper_bound)));
  };
  if ((modelstatus_ != HighsModelStatus::kNotset &&
       modelstatus_ != HighsModelStatus::kInfeasible) ||
      !open(mipdata_->unsolved_node_lb_))
    return;
  modelstatus_ = HighsModelStatus::kUnknown;
  // The report's Reason row names a rejected point (solvingReport).
  rejected_leaf_open_ = open(mipdata_->rejected_leaf_lb_);
  if (!rejected_leaf_open_)
    highsLogUser(options_mip_->log_options, HighsLogType::kWarning,
                 "A node with lower bound %g was closed without an LP "
                 "answer: the search is incomplete\n",
                 mipdata_->unsolved_node_lb_.load(std::memory_order_relaxed) +
                     model_->offset_);
}

// kUnboundedOrInfeasible says that presolve found a dual infeasibility, or
// that the root LP was unbounded before any incumbent existed.  It decides
// nothing: reading it as "Infeasible" would call an unbounded bilevel
// problem, and one with a finite optimum behind an unbounded relaxation,
// infeasible.  Solving the relaxation once more, without presolve and with the
// run's simplex, tells the two apart.  The request asks for the primal simplex
// from the slack basis; the Beers LP engine answers a cold primal request on
// its own path (kAuto, see methodFor in BeersSimplexOwnEngine.cpp), which may
// be the dual path.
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
// Bilevel models only, and never in a sub-MIP: any other model keeps the
// verdict.  The solve happens only on this (rare) status, so it costs
// nothing elsewhere.
void BranchAndBound::decideUnboundedOrInfeasible() {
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
