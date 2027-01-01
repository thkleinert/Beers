// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT
//
// Derived from HiGHS 1.15.1 highs/mip/HighsMipSolver.h; modified for Beers.
// HiGHS: Copyright (c) 2026 HiGHS. Available under the MIT License;
// see third_party/highs/LICENSE.txt.
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef BEERS_BNB_BRANCH_AND_BOUND_H_
#define BEERS_BNB_BRANCH_AND_BOUND_H_

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <limits>

#include "beers/lp_data/Highs.h"
#include "lp_data/HighsCallback.h"
#include "beers/lp_data/BeersOptions.h"
#include "parallel/HighsParallel.h"

struct BranchAndBoundData;
struct MipHeuristicReport;
class HighsCutPool;
struct HighsPseudocostInitialization;
class HighsCliqueTable;
class HighsImplications;
class TreeWorker;
#include "beers/bnb/Forward.h"

struct HighsTerminator {
  HighsInt num_instance;
  HighsInt my_instance;
  HighsModelStatus* record;
  void clear();
  void initialise(HighsInt num_instance_, HighsInt my_instance_,
                  HighsModelStatus* record_);
  HighsInt concurrency() const;
  void terminate();
  bool terminated() const;
  HighsModelStatus terminationStatus() const;
  void report(const HighsLogOptions log_options) const;
};

class BranchAndBound {
 public:
  HighsCallback* callback_;
  const BeersOptions* options_mip_;
  const HighsLp* model_;
  const HighsLp* orig_model_;
  HighsModelStatus modelstatus_;
  std::vector<double> solution_;
  double solution_objective_;
  double bound_violation_;
  double integrality_violation_;
  double row_violation_;
  // Count and max violation of the ORIGINAL model's complementarity pairs
  // (column- and row-based) by the final incumbent; 0 if the model has
  // none, or none are violated. Set in cleanupSolve, printed in
  // solvingReport. Violation = min(|a|,|b|) for each pair's two terms,
  // exceeding mip_feasibility_tolerance; max_ is the max of that over
  // every violated pair.
  HighsInt complementarity_num_violated_ = 0;
  double complementarity_violation_ = 0.0;
  // The following are only to return data to HiGHS, and are set in
  // BranchAndBound::cleanupSolve
  double dual_bound_;
  double primal_bound_;
  double gap_;
  int64_t node_count_;
  int64_t total_lp_iterations_;
  double primal_dual_integral_;

  FILE* improving_solution_file_;
  std::vector<HighsObjectiveSolution> saved_objective_and_solution_;

  bool submip;
  HighsInt submip_level;
  // The solve started from a model with complementarity pairs, or is a
  // sub-MIP of such a solve.  A restart whose presolve removes every pair
  // clears it (BranchAndBoundData::runSetup).
  bool pair_lineage;
  HighsInt max_submip_level;
  // The MIP stops (kIterationLimit) once its LP iterations reach this, and
  // each of its simplex solves is capped at what is left.  Set by the caller
  // of a work-budgeted sub-MIP (solveSubMip) and, for a top-level solve, by
  // Highs::setMipLpIterationLimit (a PADM MIP block's work clamp);
  // unlimited otherwise.
  int64_t submip_lp_iteration_limit = std::numeric_limits<int64_t>::max();
  // The effort feasibility jump may spend in this sub-MIP on the leader part
  // of a pair model, in ticks (solveSubMip); unlimited otherwise.
  double jump_tick_cap = kHighsInf;
  // Where the separators of this solve count their statistics: the object
  // run() creates in this solve's MIP data for a top-level solve, and the
  // starting solve's object for a sub-MIP (solveSubMip), so a sub-MIP's
  // counts appear in the report of the solve that started it.
  beers::bnb::SeparationDiagnostics* separation_diagnostics_ = nullptr;
  const HighsBasis* rootbasis;
  const HighsPseudocostInitialization* pscostinit;
  const HighsCliqueTable* clqtableinit;
  const HighsImplications* implicinit;

  std::unique_ptr<BranchAndBoundData> mipdata_;

  // The Branch-and-bound block names the tree once per solve.
  bool tree_search_reported_ = false;

  // Atomic: in the asynchronous tree a worker's statistics flush
  // (HighsPrimalHeuristics::flushStatistics) records a sub-MIP's
  // termination here while the other workers test it in checkLimits.
  std::atomic<HighsModelStatus> termination_status_;
  HighsTerminator terminator_;

  void run();

  HighsInt numCol() const { return model_->num_col_; }

  HighsInt numRow() const { return model_->num_row_; }

  HighsInt numNonzero() const { return model_->a_matrix_.numNz(); }

  const double* colCost() const { return model_->col_cost_.data(); }

  double colCost(HighsInt col) const { return model_->col_cost_[col]; }

  const double* rowLower() const { return model_->row_lower_.data(); }

  double rowLower(HighsInt col) const { return model_->row_lower_[col]; }

  const double* rowUpper() const { return model_->row_upper_.data(); }

  double rowUpper(HighsInt col) const { return model_->row_upper_[col]; }

  const HighsVarType* variableType() const {
    return model_->integrality_.data();
  }

  HighsVarType variableType(HighsInt col) const {
    if (model_->integrality_.empty()) return HighsVarType::kContinuous;
    return model_->integrality_[col];
  }

  bool isColIntegral(const HighsInt col) const {
    return variableType(col) != HighsVarType::kContinuous;
  }

  bool isColInteger(const HighsInt col) const {
    return variableType(col) == HighsVarType::kInteger;
  }

  bool isColContinuous(const HighsInt col) const {
    return variableType(col) == HighsVarType::kContinuous;
  }

  BranchAndBound(HighsCallback& callback, const BeersOptions& options,
                 const HighsLp& lp, const HighsSolution& solution,
                 bool submip = false, HighsInt submip_level = 0);

  ~BranchAndBound();

  mutable HighsTimer timer_;
  HighsProfiling* profiling_ = nullptr;

  void cleanupSolve();
  // The three phases cleanupSolve is made of (see their definitions):
  // env/output_flag-gated end-of-solve instrumentation; the original-space
  // complementarity verification, which returns true when a pair-carrying
  // model's solution could not be checked at all; and the derivation of the
  // reported bounds and the final model status.
  void reportSolveDiagnostics();
  // The heuristics report's MIP side (MipHeuristicHook::reportHeuristics).
  MipHeuristicReport heuristicReport() const;
  bool verifyComplementarityInOriginalSpace(bool havesolution);
  // The stored solution violates the instance the model was built from
  // (InstancePointCheck).  Raises the violations of the report to it.
  bool instanceRefutesSolution();
  // The stored solution exists and passed the original-space check.
  bool storedSolutionFeasible() const;
  bool hasAcceptedIncumbent() const;
  void finalizeModelStatus(bool feasible, bool havesolution,
                           bool point_refuted,
                           bool search_incumbent);
  void solvingReport(const std::string& solutionstatus) const;
  // The Beers sections of the solving report, each printed at its place in
  // solvingReport (see their definitions).
  void reportLogFooter() const;
  void reportFlatTiming(const beers::bnb::ReportRows& report,
                        double total) const;
  void reportRootPhaseTiming() const;
  void reportOpenNodes(const beers::bnb::ReportRows& report,
                       bool timeless_log) const;
  void reportRejectedPoints(const beers::bnb::ReportRows& report) const;
  void reportNodeRelaxationRules(const beers::bnb::ReportRows& report) const;
  void reportSolveWork(const beers::bnb::ReportRows& report) const;
  void reportLpRoutes(const beers::bnb::ReportRows& report) const;
  void reportCuts(const beers::bnb::ReportRows& report) const;
  beers::bnb::ReportRows reportRows() const;
  void reportPreparationTiming() const;
  void reportVerboseLpIterations(const beers::bnb::ReportRows& report) const;
  void reportSyntheticTicks(const beers::bnb::ReportRows& report) const;
  // Bilevel models: turns a kUnboundedOrInfeasible verdict into kInfeasible
  // or kUnbounded by solving the relaxation once more without presolve
  // (complementarity and integrality relaxed).  See the definition.
  void decideUnboundedOrInfeasible();

  void runMipPresolve(const HighsInt presolve_reduction_limit);
  const HighsLp& getPresolvedModel() const;
  HighsPresolveStatus getPresolveStatus() const;
  presolve::PostsolveStack getPostsolveStack() const;

  void callbackGetCutPool() const;
  // Judges a point of `lp` at `tolerance` (negative: the option
  // mip_feasibility_tolerance).
  bool solutionFeasible(const HighsLp* lp, const std::vector<double>& col_value,
                        const std::vector<double>* pass_row_value,
                        double& bound_violation, double& row_violation,
                        double& integrality_violation,
                        double& complementarity_violation, HighsCDouble& obj,
                        double tolerance = -1.0) const;

  void initialiseTerminator(HighsInt num_instance_ = 0,
                            HighsInt my_instance_ = kNoThreadInstance,
                            HighsModelStatus* record_ = nullptr);
  void initialiseTerminator(const BranchAndBound& mip_solver);
  bool terminate() const {
    return this->termination_status_ != HighsModelStatus::kNotset;
  }
  HighsModelStatus terminationStatus() const {
    return this->termination_status_;
  }
  void setParallelLock(bool lock) const;
  void setProfiling(HighsProfiling* profiling);
  HighsInt getMaxNumWorkers() const {
    if (highs::parallel::num_threads() == 1 ||
        options_mip_->parallel != kHighsOnString || submip) {
      return 1;
    }
    const HighsInt nthreads =
        static_cast<HighsInt>(highs::parallel::num_threads());
    // The barrier loop oversubscribes the threads (1.7 workers per
    // thread).  A pair model runs the asynchronous tree, which takes one
    // worker per thread (getNumTreeWorkers).
    return static_cast<HighsInt>(std::ceil(1.7 * nthreads));
  }

  // The workers the tree search runs at most: the asynchronous tree (pair
  // models) takes one per scheduler thread, the barrier loop up to
  // getMaxNumWorkers().  The log and the
  // solving report state this number.
  HighsInt getNumTreeWorkers() const {
    const HighsInt max_workers = getMaxNumWorkers();
    const bool has_pairs =
        model_ && model_->bilevel_.hasComplementarityPairs();
    if (max_workers > 1 && has_pairs)
      return std::min(max_workers,
                      static_cast<HighsInt>(highs::parallel::num_threads()));
    return max_workers;
  }

 private:
  // run()'s solve, without the evaluation of its result (cleanupSolve).
  // `refused`: the data of a solve whose presolve point the original model
  // did not confirm, whose work counts this solve continues; or null.
  void solve(bool own_separation_diagnostics,
             std::unique_ptr<BranchAndBoundData> refused);
  // The caller's options with presolve off, for the solve that follows such a
  // point; null until then.
  std::unique_ptr<BeersOptions> unreduced_options_;
  // --- phase helpers of solve() (mechanical extractions from its body;
  // same code, same order -- see their definitions) ---
  // One-time -V configuration banner (parallel + tuning flags); no-op for
  // sub-MIPs or off -V (beers::util::beers_verbose()).
  void reportRunBanner();
  // One root evaluation phase (initial root and every restart target),
  // including the [root-timing] diagnostic block and the post-root cut
  // aging.  Returns false when the solve must stop.
  bool runRootRestartPhase(TreeWorker& master_worker,
                           HighsInt& root_eval_index,
                           double root_timing_presolve,
                           double root_timing_setup);
  // The Beers steps of a root phase, in the order runRootRestartPhase
  // calls them (see their definitions): the [root-timing] baseline at its
  // start, the work mark at the end of the first root evaluation, and the
  // log's handover from the root block to the tree.
  beers::bnb::RootTimingBaseline rootTimingBaseline() const;
  void noteRootEndWork();
  void logRootHandover();
  // The bilevel status rules of finalizeModelStatus, applied before its
  // general status decision (see their definitions).
  void withdrawUnacceptedPairOptimum(bool feasible, bool search_incumbent);
  void markIncompleteSearch(bool feasible, bool havesolution);
  // The solve ends Unknown because of a leaf whose point the original model
  // rejects (BranchAndBoundData::noteRejectedLeaf).
  bool rejected_leaf_open_ = false;
  // The report's `Reason` row if the solution violates the instance or a
  // complementarity.
  std::string refusal_reason_;
  // The tree search (workers, per-node steps, sync, restart votes, the
  // barrier and asynchronous loops) is TreeSearchDriver, which reads
  // the solver's state directly.
  friend class beers::bnb::TreeSearchDriver;
};

#include "beers/bnb/ComplementarityPairCheck.h"

std::array<char, 128> getGapString(const double gap_,
                                   const double primal_bound_,
                                   const BeersOptions* options_mip_);
#endif
