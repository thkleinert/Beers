// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT
//
// Derived from HiGHS 1.15.1 highs/mip/HighsMipSolverData.h; modified for Beers.
// HiGHS: Copyright (c) 2026 HiGHS. Available under the MIT License;
// see third_party/highs/LICENSE.txt.
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#ifndef BEERS_BNB_BRANCH_AND_BOUND_DATA_H_
#define BEERS_BNB_BRANCH_AND_BOUND_DATA_H_

#include <array>
#include <atomic>
#include <cstdint>
#include <deque>
#include <map>
#include <memory>
#include <mutex>
#include <thread>
#include <vector>

#include "mip/HighsCliqueTable.h"
#include "mip/HighsConflictPool.h"
#include "mip/HighsCutPool.h"
#include "beers/bnb/DebugSolution.h"
#include "beers/bnb/VariableDomain.h"
#include "mip/HighsImplications.h"
#include "beers/bnb/ComplProbeState.h"
#include "beers/bnb/CutGlobalizeState.h"
#include "beers/bnb/Forward.h"
#include "beers/bnb/PairRestartState.h"
#include "beers/bnb/RepairLp.h"
#include "beers/bnb/RelaxationPoints.h"
#include "beers/bnb/RootPrimalState.h"
#include "beers/bnb/SdRootState.h"
#include "beers/bnb/UserSolutionState.h"
#include "beers/bnb/LpRelaxation.h"
#include "beers/bnb/MipHeuristicHook.h"
#include "beers/bnb/TreeWorker.h"
#include "beers/bnb/NodeQueue.h"
#include "mip/HighsObjectiveFunction.h"
#include "mip/HighsPrimalHeuristics.h"
#include "mip/HighsPseudocost.h"
#include "mip/HighsRedcostFixing.h"
#include "beers/bnb/NodeSearch.h"
#include "beers/bnb/CutSeparation.h"
#include "parallel/HighsParallel.h"
#include "beers/presolve/PostsolveStack.h"
#include "presolve/HighsSymmetry.h"
#include "util/HighsTimer.h"

#include "beers/bnb/ProbeSideThread.h"

struct HighsPrimaDualIntegral {
  double value;
  double prev_lb;
  double prev_ub;
  double prev_gap;
  double prev_time;
  void initialise();
};

enum MipSolutionSource : int {
  kSolutionSourceNone = -1,
  kSolutionSourceMin = kSolutionSourceNone,
  //  kSolutionSourceInitial, // 0
  kSolutionSourceBranching,           // B
  kSolutionSourceCentralRounding,     // C
  kSolutionSourceFeasibilityPump,     // F
  kSolutionSourceHeuristic,           // H
  kSolutionSourceShifting,            // I
  kSolutionSourceFeasibilityJump,     // J
  kSolutionSourceSubMip,              // L
  kSolutionSourceEmptyMip,            // P
  kSolutionSourceRandomizedRounding,  // R
  kSolutionSourceSolveLp,             // S
  kSolutionSourceEvaluateNode,        // T
  kSolutionSourceUnbounded,           // U
  kSolutionSourceUserSolution,        // X
  kSolutionSourceZiRound,             // Z
  kSolutionSourceTrivialL,            // l
  kSolutionSourceTrivialP,            // p
  kSolutionSourceTrivialU,            // u
  kSolutionSourceTrivialZ,            // z
  // The bilevel heuristic lanes.  kSolutionSourceUserSolution ("X") answers
  // "a callback supplied this" but not WHICH lane -- and the lanes are the
  // question a bilevel log has to answer, so each lane has a letter of its
  // own.  Letters are chosen from the free ones: "C" is taken by central
  // rounding (and fires: 82 occurrences in the 62k-log archive) and "P" by
  // the empty-MIP source, so the mnemonic pair is unavailable.  Root and
  // node runs of a lane share a letter -- the tree table's node count already
  // separates them.
  kSolutionSourceBilevelCompletion,   // G -- greedy follower completion
  kSolutionSourceBilevelPolish,       // O -- polish of a completion point
  kSolutionSourceBilevelPadm,         // A -- PADM (ADM alternation)
  // Not a heuristic lane: the lambda-cleanup overlay accepted at a gap-zero
  // node (NodeSearch::branch, via LambdaCleanup).  Its own letter keeps it
  // apart from "B", the strong-branching byproduct, so the log can measure
  // the overlay's contribution (it owns the final primal on 76 of 434
  // instances and improves on the root by a median 6.3%).  "D" because
  // lambda are the duals it repairs.
  kSolutionSourceBilevelLambdaOverlay,  // D
  // Dual-vertex search (bilevel_dvs_seeded, beers/core/dual_vertex_search): walks
  // pivots of the follower's dual polyhedron from a root point.
  kSolutionSourceBilevelVertex,  // W
  // Complementarity RINS (bilevel_clns, RootPrimal.cpp): pins the pairs the
  // incumbent and the root LP agree on and searches the restricted pair tree.
  // It publishes through a NodeSearch dive, so without its own letter it
  // would arrive as the generic kSolutionSourceHeuristic ("H") and be
  // indistinguishable from a stock heuristic -- on the 434-instance set "H"
  // would own the node-0 incumbent on 45 instances, 33 of them CLNS's -- and
  // neither the tree table nor a log parser could attribute it.  "N" for
  // LNS; every other bilevel lane has a letter (G/O/A/W/D) too.
  kSolutionSourceBilevelComplRins,  // N
  kSolutionSourceCleanup,
  // A user-registered bilevel heuristic (beers/core/
  // bilevel_heuristic.h).  Its letter is chosen per heuristic
  // (HeuristicSchedule::source_letter, default "E" for external) and travels with the
  // armed point (HighsCallbackInput::user_solution_letter), so the code is
  // not a constant: see MipDisplay::user_source_letter_.  Placed AFTER
  // kSolutionSourceCleanup so the -V "Src:" key, which lists
  // [0, kSolutionSourceCleanup), is
  // unchanged -- the user letters are not built-in sources.
  kSolutionSourceBilevelUser,
  kSolutionSourceCount
};

// A node count as the MIP log prints it (defined in BranchAndBoundData.cpp,
// used by the tree snapshot of beers/bnb/BranchAndBoundDataTreeSnapshot.cpp).
std::array<char, 22> convertToPrintString(int64_t val);

#include "beers/bnb/MipCounters.h"
#include "beers/bnb/MipDisplay.h"
#include "beers/bnb/MipLimits.h"
#include "beers/bnb/BranchAndBoundDataTypes.h"
#include "beers/bnb/PairValuation.h"

static_assert(beers::bnb::MipDisplay::kNoIncumbentSource ==
                  kSolutionSourceNone,
              "MipDisplay starts incumbent_source_ at kSolutionSourceNone");

struct BranchAndBoundData {
  BranchAndBound& mipsolver;

  std::deque<LpRelaxation> lps;
  std::deque<HighsCutPool> cutpools;
  std::deque<HighsConflictPool> conflictpools;
  std::deque<VariableDomain> domains;
  std::deque<HighsPseudocost> pseudocosts;
  // Beers tallies that are only incremented and reported (see MipCounters).
  // Declared BEFORE workers: worker destructors flush the separator totals
  // into it, so it must be destroyed after the workers deque.
  beers::bnb::MipCounters counters_;
  std::deque<TreeWorker> workers;
  bool parallel_lock;

  // The shared regime of the complementarity node cuts: the globalization
  // kill-switch and the cut-usefulness detector (see CutGlobalizeState).
  beers::bnb::CutGlobalizeState cut_globalize_;
  // True exactly while evaluateRootNode runs (set around the single call in
  // BranchAndBound::run, so mid-eval restarts stay inside the window).  The
  // reliable root-vs-node signal for separators: num_nodes is only flushed
  // after a plunge completes and reads 0 for the entire first plunge.
  // Written serially before workers start; workers only read.
  bool root_eval_active_ = false;
  // rootPairDualLowerBounds ran its LPs before the cut loop, and after it
  // (each once per solve: the raised bounds survive a restart).
  bool root_dual_bounds_done_ = false;
  bool root_dual_bounds_cut_done_ = false;
  // The root LP's work and objective where the pass before the cut loop is
  // called (at each root, whether or not it runs): the pass after the cut
  // loop takes its work allowance from the root LP's work since then and
  // runs only when the root LP's objective has risen since then.
  double root_dual_bounds_site_work_ = 0.0;
  double root_dual_bounds_site_objective_ = kHighsInf;
  // The last pass's counts and the work of each LP (set-up included), for
  // the unit test.
  struct RootDualBoundsStats {
    HighsInt candidates = 0, solves = 0, skipped = 0, raised = 0;
    // Candidates and raised bounds at pairs the root point violates.
    HighsInt violated = 0, raised_violated = 0;
    // Optimal LPs whose proof row needs an infinite column bound.
    HighsInt refused = 0;
    std::vector<double> lp_work;
  } root_dual_bounds_stats_;
  // State of the Beers log table and progress display (see MipDisplay).
  beers::bnb::MipDisplay display_;
  void publishTreeSnapshot(int solution_source, int64_t unflushed_nodes);

  HighsPrimalHeuristics heuristics;
  HighsCliqueTable cliquetable;
  HighsImplications implications;
  HighsRedcostFixing redcostfixing;
  HighsObjectiveFunction objectiveFunction;
  presolve::PostsolveStack postSolveStack;
  HighsPresolveStatus presolve_status;
  HighsLp presolvedModel;
  bool cliquesExtracted;
  bool rowMatrixSet;
  bool analyticCenterComputed;
  HighsModelStatus analyticCenterStatus;
  // The IPX work of the analytic centre's solve, booked on the solve's work
  // clock (the master worker's joint account) when the root waits for it
  // (finishAnalyticCenterComputation) or, on an earlier return of the root
  // evaluation, after its task group's destructor waited
  // (bookAnalyticCenterWork).
  double analyticCenterWork = 0.0;
  bool detectSymmetries;
  HighsInt numRestarts;
  HighsInt numRestartsRoot;
  HighsInt numCliqueEntriesAfterPresolve;
  HighsInt numCliqueEntriesAfterFirstPresolve;

  std::vector<HighsInt> ARstart_;
  std::vector<HighsInt> ARindex_;
  std::vector<double> ARvalue_;
  std::vector<double> maxAbsRowCoef;
  // Smallest nonzero |coefficient| per row, computed alongside maxAbsRowCoef.
  // 0.0 for an empty row (no coefficients at all); used only to form the
  // dynamism ratio max/min that guards the complementarity propagator against
  // numerically hostile big-M-style rows (propagation_hardening.md item 4).
  std::vector<double> minAbsRowCoef;
  std::vector<uint8_t> rowintegral;
  std::vector<HighsInt> uplocks;
  std::vector<HighsInt> downlocks;
  std::vector<HighsInt> integer_cols;
  std::vector<HighsInt> implint_cols;
  std::vector<HighsInt> integral_cols;
  std::vector<HighsInt> continuous_cols;

  HighsSymmetries symmetries;
  std::shared_ptr<const StabilizerOrbits> globalOrbits;

  double feastol;
  double epsilon;
  double heuristic_effort;
  int64_t dispfreq;
  std::vector<double> analyticCenter;
  std::vector<double> firstlpsol;
  std::vector<double> rootlpsol;
  // The state of the user-solution path: the node cadence of the query,
  // the node points deferred to the main thread, the effective boxes
  // published to the heuristic hook and the certification of user
  // solutions with its cleanup worker (see UserSolutionState).
  beers::bnb::UserSolutionState user_solutions_;
  double firstlpsolobj;
  HighsBasis firstrootbasis;
  double rootlpsolobj;
  // The state of the strong-duality root rows between presolve and the
  // root: rows delivered, the plain LP's point, the first LP's basis and
  // cost that seed the root LP (see SdRootState).
  beers::bnb::SdRootState sd_root_;
  // Root LP snapshot for complementarityPropagateRootRedcost and the
  // probe (see ComplRootSnapshot).
  beers::bnb::ComplRootSnapshot compl_root_;
  // The state of the Beers primal heuristics: the candidate one-opt's
  // columns, the
  // complementarity LNS effort meter, offered-point count and flag (see
  // RootPrimalState).
  beers::bnb::RootPrimalState root_primal_;
  // Fills user_solutions_.eff_orig_col_lower_ / _upper_: the effective
  // original-space column boxes for the heuristic hook.
  void computeEffectiveOrigBounds();
  // State of the complementarity pair probe (complementarityRootProbe and
  // its passes): gate, budgets, tallies, probe LP and the results carried
  // between passes.
  beers::bnb::ComplProbeState compl_probe_;

  // λ-cleanup (bilevel_dual_cleanup): precomputed float-set/row-closure
  // structure plus cumulative stats. Rebuilt by runSetup after every
  // (re)presolve; each search's node relaxation owns its persistent cleanup
  // LP (see LambdaCleanupWorker), keyed to this structure's generation.
  // This and the next two members are created by the constructor and live
  // as long as the solver data; held by pointer so that this header does not
  // include beers/bnb/LambdaCleanup.h and beers/bnb/LambdaProbe.h.
  std::unique_ptr<beers::bnb::LambdaCleanup> lambda_cleanup_;
  // lambda-side node probing (bilevel_lambda_probing): the pair dual-column map,
  // rebuilt by runSetup after every (re)presolve.
  std::unique_ptr<beers::bnb::LambdaProbe> lambda_probe_;
  // bilevel_root_dual_overlay (default on, root primal stack): the lambda overlay of
  // NodeSearch's node evaluation, run on the ROOT LP point (global domain)
  // right before the first-root-LP and end-of-root heuristic call points, so
  // an overlay incumbent -- the tree's node-0 "D" -- is in hand before the
  // root portfolio / fallback spend anything.  Own cleanup worker
  // (persistent LP, warm across the two calls).
  std::unique_ptr<beers::bnb::LambdaCleanupWorker> root_overlay_worker_;
  // The root LP's cost, its outcome flags and the evaluateRootLp scope
  // counter (see RootLpFlags).
  beers::bnb::RootLpFlags root_lp_;
  // The certification repair LP of transformNewIntegerFeasibleSolution with
  // its tick tallies and the caller's tick cap (see RepairLpState).
  beers::bnb::RepairLpState repair_;
  // The repair LP solve of transformNewIntegerFeasibleSolution
  // (BranchAndBoundDataCertify.cpp).
  bool runCertificationRepair(HighsSolution& solution, double repair_tick_cap,
                              char* trace, size_t trace_size);
  void rootLambdaOverlay(const std::vector<double>& sol, const char* origin);
  // the overlay's dispatch at the heuristic hook call points
  void rootLambdaOverlayAtHook(ExternalMipSolutionQueryOrigin origin);
  // bilevel_clns ladder at the top of runRootHeuristicsPass; true = the
  // solver's limits were hit (the caller returns)
  bool runComplementarityLnsLadder(TreeWorker& worker);
  // The incumbent-triggered restart's yardstick: the share of the gap at
  // tree start the incumbent must close (pairIncumbentRestartDue).  0.10
  // fires on 13 instances and hurts.
  static constexpr double kIncumbentRestartGapShare = 0.25;
  // Candidate one-opt (bilevel_candidate_one_opt, RootPrimal.cpp):
  // before a candidate point is offered, every integer column with an
  // objective cost that no complementarity pair holds and that is in no row
  // of a row pair moves towards its cheaper bound as far as its rows allow.
  // The columns and the offer flag are in root_primal_; setupCandidateOneOpt
  // rebuilds the columns at every runSetup.
  void setupCandidateOneOpt();
  // The moved point of sol, when it is cheaper than sol and than upper.
  bool candidateOneOpt(const std::vector<double>& sol, double solobj,
                       double upper, std::vector<double>& moved,
                       double& moved_obj) const;
  // The ladder's row in the root Heuristics table, printed where the ladder
  // RUNS: after the chain's table, before the complementarity probe.
  void printComplementarityLnsRow(double ub_before, double secs) const;
  // Runs the certification gate on a candidate user solution and returns
  // whether it passed; a rejection is reported once per candidate.  Result
  // cached in
  // user_solutions_.user_solution_cert_ for the arming pass that follows.
  bool certifyUserSolution(const std::vector<double>& user_solution);
  // Trampoline for HighsCallbackInput::user_solution_certifier (the callback
  // header cannot see the MIP solver's types).
  static bool userSolutionCertifierCallback(void* mipdata,
                                            const std::vector<double>& sol);

  // --- Asynchronous tree search (pair models, bilevel_parallel_tree) ---
  // The incumbent objective is the ONE shared fact the enumeration tree
  // consumes at every node, so it travels lock-free and immediately: a
  // worker that accepts a solution publishes the tightened limits here
  // (TreeWorker::addIncumbent) and every worker's NodeSearch reads the
  // minimum of its own copy and these (getUpperLimit / getOptimalityLimit).
  // The solution itself, and everything the incumbent bookkeeping touches
  // (root reduced-cost tightenings, queue bounding), waits
  // for the next pause, where the usual serial addIncumbent runs.  Mutable:
  // workers hold a const reference to this object.
  // The tree memory limit and the free-memory floor with their latches
  // (see MipLimits).  memoryStop: the sticky stop of checkLimits;
  // freeMemoryFloorReached: the rate-limited free-memory reading;
  // asyncTreeMemoryReached: the worker-side half of the tree memory limit
  // in the asynchronous tree.
  beers::bnb::MipLimits limits_;
  bool memoryStop() const;
  bool freeMemoryFloorReached() const;
  bool asyncTreeMemoryReached() const;
  // The shared incumbent limits (see AsyncIncumbentLimits).
  beers::bnb::AsyncIncumbentLimits async_limits_;
  // The smallest lower bound of a node the tree closed without a proof: a
  // node with every integer column fixed and no pair to branch on that no LP
  // solve answered (NodeSearch::closeUnsolvedFixedNode), or whose point the
  // original-space check rejected (NodeSearch::evaluateLeaf).  The global
  // lower bound never exceeds it, and an exhausted tree with an incumbent
  // above it does not end Optimal (BranchAndBound::markIncompleteSearch).  A
  // restart searches the whole global domain again and drops it: while there
  // is such a node, the global domain takes no bound from the open nodes, which
  // do not include it (TreeSearchDriver::run).  kHighsInf: none.
  std::atomic<double> unsolved_node_lb_{kHighsInf};
  // The same bound over the nodes of the second kind alone: the report names
  // their cause.
  std::atomic<double> rejected_leaf_lb_{kHighsInf};
  void noteUnsolvedNode(double lb) { lowerTo(unsolved_node_lb_, lb); }
  void noteRejectedLeaf(double lb) {
    lowerTo(rejected_leaf_lb_, lb);
    noteUnsolvedNode(lb);
  }
  static void lowerTo(std::atomic<double>& bound, double lb) {
    double cur = bound.load(std::memory_order_relaxed);
    while (lb < cur && !bound.compare_exchange_weak(
                           cur, lb, std::memory_order_relaxed)) {
    }
  }
  // The complementarity branching-point strategy's per-solve state (the
  // "auto" face-canonical decision; see ComplementarityBranching.h)
  // and the engine's statistics of the strategy points.
  beers::bnb::ComplBranchPointSolveState compl_branch_point_;
  beers::bnb::ComplBranchPointStats compl_branch_point_stats_;

  HighsInt numintegercols;
  HighsInt maxTreeSizeLog2;

  HighsCDouble pruned_treeweight;
  double avgrootlpiters;
  double disptime;
  double last_disptime;
  int64_t firstrootlpiters;
  // num_nodes, num_leaves and the total/heuristic/strong-branching LP
  // iteration counters are atomic: in the asynchronous tree a worker
  // flushes its statistics into them (NodeSearch::flushStatistics, under
  // the driver's stats lock) while the other workers read them unlocked for
  // their work budgets (strong branching, heuristic effort, node limits, the
  // cut-usefulness detector).  A plain int64_t there was a data race.
  std::atomic<int64_t> num_nodes;
  std::atomic<int64_t> num_leaves;
  int64_t num_leaves_before_run;
  int64_t num_nodes_before_run;
  int64_t total_repair_lp;
  int64_t total_repair_lp_feasible;
  int64_t total_repair_lp_iterations;
  std::atomic<int64_t> total_lp_iterations;
  std::atomic<int64_t> heuristic_lp_iterations;
  int64_t sepa_lp_iterations;
  std::atomic<int64_t> sb_lp_iterations;
  int64_t total_lp_iterations_before_run;
  int64_t heuristic_lp_iterations_before_run;
  int64_t sepa_lp_iterations_before_run;
  int64_t sb_lp_iterations_before_run;
  int64_t num_disp_lines;

  HighsInt numImprovingSols;
  double lower_bound;
  double upper_bound;
  double upper_limit;
  double optimality_limit;
  std::vector<double> incumbent;

  NodeQueue nodequeue;

  HighsPrimaDualIntegral primal_dual_integral;

  DebugSolution debugSolution;

  BranchAndBoundData(BranchAndBound& mipsolver);
  ~BranchAndBoundData();

  bool solutionRowFeasible(const std::vector<double>& solution) const;
  // `model`: the solving model, or the part of a pair model that
  // dropDualBlock leaves (the point then goes to relaxation_point_).
  HighsModelStatus feasibilityJump(TreeWorker& worker, const HighsLp& model);
  HighsModelStatus trivialHeuristics();

  void startAnalyticCenterComputation(
      const highs::parallel::TaskGroup& taskGroup);
  void finishAnalyticCenterComputation(
      const highs::parallel::TaskGroup& taskGroup);
  // Books analyticCenterWork on the master worker's tally (solving thread,
  // after the task's sync) and clears it.
  void bookAnalyticCenterWork();

  struct SymmetryDetectionData {
    HighsSymmetryDetection symDetection;
    HighsSymmetries symmetries;
    double detectionTime = 0.0;
  };

  void startSymmetryDetection(const highs::parallel::TaskGroup& taskGroup,
                              std::unique_ptr<SymmetryDetectionData>& symData);
  void finishSymmetryDetection(const highs::parallel::TaskGroup& taskGroup,
                               std::unique_ptr<SymmetryDetectionData>& symData);

  void updatePrimalDualIntegral(const double from_lower_bound,
                                const double to_lower_bound,
                                const double from_upper_bound,
                                const double to_upper_bound,
                                const bool check_bound_change = true,
                                const bool check_prev_data = true);
  double limitsToGap(const double use_lower_bound, const double use_upper_bound,
                     double& lb, double& ub) const;

  double computeNewUpperLimit(double upper_bound, double mip_abs_gap,
                              double mip_rel_gap) const;
  bool moreHeuristicsAllowed() const;
  // The heuristic hook of this solve keeps the heuristic ledger: not a
  // sub-MIP, and the installed hook has one (MipHeuristicHook::hasLedger).
  // The stock heuristics are then admitted
  // and charged by it (beers::bnb::StockHeuristicScope, RootPrimal.cpp).
  bool heuristicLedger() const;
  // The stock heuristics can produce a point on this MIP: it has no
  // complementarity pairs, it carries exact strong-duality rows, or the
  // completion takes their points (RootPrimal.cpp).
  bool stockHeuristicsApply() const;

  // The stock heuristics on a pair model with integer columns
  // (bilevel_relaxation_heuristics, RelaxationPoints.cpp).
  // completesRelaxationPoints: the best point of a stock heuristic call that
  // violates a pair is kept (relaxation_point_), and completeRelaxationPoint
  // hands it to the completion through the heuristic hook.  dropDualBlock
  // leaves of `lp`, a copy of the solving model or of an LP relaxation with
  // cut rows, the part that the model's rows connect to the integer columns,
  // without pairs: the duals of a follower whose columns are continuous share
  // no model row with it.
  // stockHeuristicsAtRootLp runs the rounding heuristics on the first root LP
  // point, feasibilityJumpOnPairs feasibility jump on the part dropDualBlock
  // leaves.
  bool completesRelaxationPoints() const;
  void dropDualBlock(HighsLp& lp) const;
  void completeRelaxationPoint();
  void stockHeuristicsAtRootLp(TreeWorker& worker);
  void feasibilityJumpOnPairs(TreeWorker& worker);
  beers::bnb::RelaxationPoint relaxation_point_;
  // From the first root LP to the end of the root evaluation.
  bool in_root_heuristics_ = false;

  // The integer cut phase of the first root (bilevel_root_integer_cuts,
  // RootIntegerCuts.cpp): separation rounds with the generic MIP separators
  // on a copy of the root LP.  The value they reach is the global dual bound
  // from then on, their cuts stay in the pool, and the root LP keeps its
  // rows and its point; the root cut loop takes the cuts it violates.  True:
  // the phase proved that the root holds no improving point.
  bool rootIntegerCutPhase(TreeWorker& worker);
  // The incumbent is optimal within the solver's gap tolerances against the
  // global dual bound: the tree's own termination test (lower_bound >
  // optimality_limit, optimality_limit from computeNewUpperLimit), read on
  // the solving thread.  No heuristic starts once it holds: not the hook's
  // engines (queryExternalSolution), not a stock heuristic on the master
  // worker (beers::bnb::StockHeuristicScope, which applies the same test to
  // another worker's own limits), not CLNS or the root lambda
  // overlay (RootPrimal.cpp).  lower_bound includes the probe's bound on
  // improving solutions, so the test can hold while nodes are open: no
  // point better than the gap allows exists then either, and the tree
  // closes (TreeSearchDriver::run, AsyncTreeSearch::pauseAndSync).  The hook's engines test the same stop on their own
  // points inside a call (heuristicGapClosed, MipHeuristicHook.h).
  bool gapClosed() const;
  // The tree's optimality tolerances (computeNewUpperLimit's inputs other
  // than the incumbent), as the heuristics' closed-gap stop reads them.
  MipGapTolerances gapTolerances() const;
  // The log line of a tree closed by gapClosed() with `open_nodes` open.
  void noteGapClosedTree(int64_t open_nodes) const;
  void removeFixedIndices();
  // Cutoff-driven reduced-cost bound tightening for complementarity
  // pair members (continuous analogue of integer reduced-cost fixing):
  // for reduced costs d, values v, and objective z of a dual-feasible
  // LP solved over `lower`, any solution below the cutoff z* obeys
  // x_j <= max(v_j, lower_j) + (z* - z) / d_j for d_j > 0 (the LP
  // value anchors the bound; basic columns priced by
  // computeBasicDegenerateDuals sit above their lower bound).  Applies
  // upper-bound tightenings to dom and returns their number; does not
  // propagate.
  HighsInt complementarityRedcostTighten(const std::vector<double>& redcost,
                                         const std::vector<double>& value,
                                         const std::vector<double>& lower,
                                         double lpobj, VariableDomain& dom);
  // Overload reading reduced costs from a dual-feasible LP relaxation
  // solved over dom's bounds (node-level use with the local domain).
  HighsInt complementarityRedcostTighten(LpRelaxation& lprelax,
                                         VariableDomain& dom);
  // Snapshot the root LP's reduced costs so the tightening can be
  // replayed whenever the incumbent improves (analogue of
  // HighsRedcostFixing::addRootRedcost).
  void complementarityAddRootRedcost(LpRelaxation& lprelax);
  // Replay the snapshot against the current upper_limit on the global
  // domain and propagate (analogue of propagateRootRedcost).
  HighsInt complementarityPropagateRootRedcost();
  // Cutoff-driven probing on complementarity pairs: tentatively force one
  // side of each undecided pair on a private copy of the global domain
  // (under temporarily applied reduced-cost caps from the root snapshot),
  // propagate, optionally re-solve a private LP copy against the cutoff,
  // and when the probe is refuted apply the opposite side globally.
  // Marks the global domain infeasible when no improving solution exists.
  // Runs once per incumbent improvement while the tree is empty; rootlp
  // (when available) seeds
  // the private LP copy on first use.  Returns the number of decided
  // sides.
  HighsInt complementarityRootProbe(LpRelaxation* rootlp = nullptr);
  // Apply the root reduced-cost caps to `dom` under `cutoff` (cap each pair
  // column with reduced cost d>tol at base + (cutoff-rootlpobj)/d). Valid under
  // the cutoff; lets probes cascade like a node presolve. Reads only root
  // snapshots -> safe off-thread. Shared by the serial root probe and the
  // parallel pass's workers (so they are not weaker copies).
  void applyRootRedcostCaps(VariableDomain& dom, double cutoff);
  // One-shot FBBT of a harvested probe proof against the global domain
  // (main thread only): derives bound tightenings from sum vals*x <= rhs
  // over the current global bounds. Returns the number of changes.
  HighsInt applyProbeProofFBBT(const beers::bnb::ProbeProof& proof);
  // Root, with an incumbent (bilevel_root_dual_bounds): raises the global
  // lower bound of continuous complementarity dual columns to the bound that
  // the row duals of their minimum over the root LP (with its cut rows) and
  // the objective cutoff c^T x <= upper_limit prove over the global domain.
  // The minimum does not depend on the root LP's vertex; the proof takes reduced costs
  // up to the dual feasibility tolerance on infinite column bounds as zero
  // (a tolerance-based claim) and gives no bound for larger ones.  Valid
  // for every improving solution up to that tolerance.  A column within
  // the feasibility margins of its lower bound in the root point (while
  // the root point lies within the domain) or in an earlier minimum's
  // optimum is skipped.  The duals of the pairs the root point violates
  // come first; the others run only after a raise at a violated pair.  The
  // pass ends when the cutoff makes the LP infeasible or when the LPs since
  // the last raise at a violated pair have taken three times the allowance
  // unit.  Two passes, each once per solve, at the first root of the main
  // MIP whose LP lies below an incumbent's cutoff and does not close the
  // gap: before the cut loop (after_cuts false; the unit is the first root
  // LP's work), and after the cut loop and the root heuristics (after_cuts
  // true; the unit is the root LP's work since the call before the cut
  // loop, and the pass runs only when the root LP's objective has risen
  // since then).
  // Does not propagate (evaluateRootLp after it does).  Returns the number
  // of raised bounds.
  HighsInt rootPairDualLowerBounds(bool after_cuts = false);
  // Column-pair scan order for a probe pass: pairs sorted by largest
  // |root-LP value| first (falls back to index order before the root snapshot
  // exists). Value-ordered scans find more total decisions on some instances
  // (eil33, bmilplib_460_5) and never fewer -- the ordering is a pure
  // aggressiveness knob, not a validity one.
  std::vector<size_t> complementarityProbeOrder() const;
  // Yield-stall limit of ONE probe pass (consecutive decision-free probes that
  // end it): max(kStallMin, min(kStallMax, kStallFrac * total_pairs)).
  // See the .cpp for why the limit needs an upper bound as well as a floor.
  static size_t complProbeStallLimit(size_t total_pairs);
  // Seed (or refresh, until first consumed) the private probing LP from a
  // dual-feasible root LP so incumbent-triggered probes can be LP-backed
  // even when the incumbent arrives after root processing.
  void complementarityProbeSeedLp(LpRelaxation& lprelax);
  void init();
  void basisTransfer();
  void checkObjIntegrality();
  void runMipPresolve(const HighsInt presolve_reduction_limit);
  // SD/EF finalization phase, the tail of runMipPresolve: once Presolver
  // is done and the templates are remapped, derive the strong-duality
  // rows on the freshly presolved model (probe LP -> vacuity gate -> EF
  // build+solve -> dual aggregation) and append them as permanent model
  // rows (addSdRootAggregateModelRows), so the pipeline reads
  // presolve -> SD/EF finalization -> root.
  void finalizeRootModel();

  // Inverse column map original -> presolved shared by the remap sites
  // below (remapComplementarityPairs, remapCapBoundLinks).  Built from the cumulative postsolve stack's
  // presolved -> original index array; entries whose original index is out
  // of range are skipped (the same bounds guard every site carried).
  struct PresolvedColMap {
    HighsInt n_orig = 0;
    // presolved -> original (postSolveStack.getOrigColsIndex()).
    const HighsInt* orig_col = nullptr;
    const presolve::PostsolveStack* stack = nullptr;
    // original -> presolved; -1 when the column did not survive.
    std::vector<HighsInt> presolved_of;
    // Identity-only round trip: the original column oc is safe to follow iff
    // presolve merely RENUMBERED it -- never transformed it, and the inverse
    // lands back on oc.  Returns the presolved index, or -1 to drop.
    HighsInt identityMapped(HighsInt oc) const {
      if (oc < 0 || oc >= n_orig) return -1;
      if (stack->origColTransformed(oc)) return -1;
      const HighsInt pc = presolved_of[oc];
      if (pc < 0) return -1;
      if (orig_col[pc] != oc) return -1;  // inverse must land back on oc
      return pc;
    }
  };
  // n_pres is the caller's presolved column count (presolvedModel.num_col_).
  PresolvedColMap buildPresolvedColMap(HighsInt n_pres) const;

  // Remap bilevel_.pairs indices from original to presolved column
  // space after presolve.  Pairs where either side was eliminated are dropped.
  void remapComplementarityPairs();

  // Map the SD template into the presolved column space so the root SD
  // aggregation can run with presolve on; empties the template if presolve
  // broke the base form.  See remapSdTemplate.
  void remapSdTemplate();
  // Push the ORIGINAL-space capacity-bound links through the cumulative
  // postsolve map into presolved space, so SdCapBoundCuts can run WITH
  // presolve and restarts enabled. Unlike the SD template -- whose channels
  // partition a single summed identity, so losing one term invalidates the
  // whole inequality -- each capbound link is an INDEPENDENT strengthening
  // of a McCormick row that stays installed with its globally valid
  // M_reach. Dropping a link is therefore always sound: node v simply keeps
  // the weaker static row.
  void remapCapBoundLinks();
  void setupDomainPropagation();
  void saveReportMipSolution(const double new_upper_limit = -kHighsInf);
  void checkAddSolution();
  void runSetup();
  // The Beers steps of runSetup, each called at its place there (see their
  // definitions).
  void resetComplementaritySetupState();
  void buildLambdaStructures();
  void traceSetupInfeasibility();
  bool bilevelRulesOutSymmetry() const;
  void logSetupModel(const beers::bnb::SetupColumnCounts& counts) const;
  bool withinToleranceSizedGain(double obj, double ub) const;
  bool toleranceSizedGain(const HighsSolution& solution, double solobj,
                          double ub) const;
  // `rejected`, when given, is set to true iff the point was transformed and
  // failed the original-space check AS IS (before any repair LP), or its gain
  // is tolerance-sized (toleranceSizedGain) and the repair LP gave no point.
  // `original_point`: see addIncumbent.
  double transformNewIntegerFeasibleSolution(
      const std::vector<double>& sol,
      const bool possibly_store_as_new_incumbent = true,
      bool* rejected = nullptr,
      const std::vector<double>* original_point = nullptr);
  // Postsolves a presolved point and returns the indices (in the
  // PairValuation::numPairs() space) of the presolved pairs it violates in
  // the ORIGINAL space, by complPairBranchable: complPairViolation (the
  // residual judged in the bound-test form, as solutionFeasible does) >
  // feastol or lambda < -feastol, measured on the original pair's reference
  // bound.  Used to
  // branch on a leaf whose LP point passed the presolved test but was
  // rejected after postsolve (scaleMIP amplifies the tolerance).
  // Thread-safe postsolve; rejection is rare, so the O(nnz) cost is
  // acceptable.
  void originalSpaceViolatedPairs(const std::vector<double>& sol,
                                  std::vector<HighsInt>& violated);
  double percentageInactiveIntegers() const;
  // Cumulative presolve scaling of each ORIGINAL row (Presolver::
  // scaleStoredRow, all rounds; pair models only): for a row presolve only
  // scaled, a row residual in presolved units is |orig_row_scale_| times the
  // original one.  Aggregation and parallel-row merges make it an
  // approximation.  Empty until a row is scaled.
  std::vector<double> orig_row_scale_;
  void notePresolveRowScale(HighsInt orig_row, double scale);
  // No integer columns, complementarity pairs present: the regime where
  // restart policy differs from that of a MIP. One definition for the restart
  // gates.
  bool isPurePairModel() const;
  // Permission for the GENERAL restart triggers (root fixing rate, the
  // huge-tree vote): mip_allow_restart, minus pure-pair models, which restart
  // only via pairIncumbentRestartDue.
  bool restartAllowed() const;
  // bilevel_mixed_pair_restarts (default on): the restart policy of a pair
  // model WITH integer columns (`-r mip-lp`).  The incumbent trigger
  // (pairIncumbentRestartDue) fires on these models too, next to the general
  // triggers, so the restarted root's complementarity probe runs under the
  // new cutoff.  Checked in the serial tree and in the asynchronous tree
  // (its single-worker pre-phase and each pause).
  // (measurements: docs/restart_policy.md)
  bool mixedPairRestartsApply() const;
  // Restart a pure-pair model once the tree has improved the incumbent by a
  // large share of the gap since this tree started, so presolve and the
  // cutoff-driven root probe re-run under the new cutoff (bilevel_pair_restarts,
  // default on; serial tree only for pure-pair models).  A pair model with
  // integer columns takes the same trigger under mixedPairRestartsApply(), in
  // the serial and the asynchronous tree.
  // `ref_ub` / `ref_lb` = upper_bound / lower_bound when this tree started
  // (both frozen, so the yardstick does not shrink as the dual bound rises).
  bool pairIncumbentRestartDue(double ref_ub, double ref_lb) const;
  // Whether the incumbent's cutoff decides something on a pair model with
  // integer columns, checked before its incumbent restart
  // when pair_restart_.cutoffCheckApplies: the pairs the model's bounds leave open that
  // are resolved -- in the global domain, or by one complementarity probe
  // pass under the cutoff on a copy of it -- make up
  // PairRestartState::kDecidedPercent of them, or the global domain has
  // fixed that share of the integer columns (percentageInactiveIntegers).
  // Sets the check results of pair_restart_.
  // (measurements: docs/restart_policy.md)
  bool incumbentCutoffDecides();
  // Cumulative admission budget of the complementarity probe passes
  // (complementarityRootProbe) and of the check passes of
  // incumbentCutoffDecides: deterministic LP and propagation work units when
  // the deterministic effort clock runs a bilevel model, wall seconds
  // otherwise.
  static constexpr double kComplProbeBudget = 5.0;
  // The state of the restart policy of pair models (stall flag, incumbent
  // restart count, incumbent cutoff check results).
  beers::bnb::PairRestartState pair_restart_;
  // Takes the solution of a model that presolve reduced to nothing; false
  // when the original model does not confirm it (see the definition).
  bool settleAtPresolvePoint();
  bool presolve_point_refused_ = false;
  double presolve_bound_ = -kHighsInf;
  void performRestart();
  // The start values of the per-run work counts: the totals so far.
  void noteWorkBeforeRun();
  // Continues the work counts, and with them the work limits, of a solve
  // that is given up.
  void continueWorkCounts(const BranchAndBoundData& previous);
  // The Beers steps of performRestart, each called at its place there (see
  // their definitions).
  beers::bnb::RestartRebuildCheck restartRebuildCheck() const;
  void concludeRestartRebuild(const beers::bnb::RestartRebuildCheck& check);
  bool checkSolution(const std::vector<double>& solution) const;
  // The complementarity pairs of the current model valued at a column
  // point, over the row-wise matrix (beers/bnb/PairValuation.h): a view of
  // this object's members.
  beers::bnb::PairValuation pairValuation() const {
    return beers::bnb::PairValuation(
        *mipsolver.model_,
        beers::bnb::RowwiseMatrixView{ARstart_, ARindex_, ARvalue_});
  }
  // What the lambda clean-up and the lambda probe read of this object
  // (beers/bnb/PairModelView.h): a view of its members.
  beers::bnb::PairModelView pairModelView() const;
  // True when no pair is violated by more than feastol.  Optionally reports
  // the number of violated pairs and the largest violation over all pairs (the
  // display line's #Viol / MaxViol); requesting either forces a full sweep,
  // otherwise the sweep stops at the first violation.
  bool complementarityFeasible(const std::vector<double>& colvalue,
                               HighsInt* num_violated = nullptr,
                               double* max_violation = nullptr) const;
  // complementarityFeasible's verdict when no count is requested:
  // the same pair tests, with a row pair's activity sum skipped when its
  // dual alone already rules out a violation.
  bool complementarityVerdict(const std::vector<double>& colvalue) const;
  // printDisplayLine's #Viol / MaxViol field for the current LP point.
  std::string displayComplementarityField() const;
  // Separation-gate variant of the violated-pair test, canonical for the
  // "should we cut on this LP solution" question (CutSeparation::separate
  // and the root-separation loop): a pair is violated when BOTH members
  // exceed feastol with their SIGNED values -- the s/row member by its signed
  // residual from the pair's reference bound, the dual by its signed value.
  // Deliberately distinct from complementarityFeasible above, which certifies
  // candidate points with |.|-based violations (min(|primal|, |dual|), so a
  // bound-side excursion also counts), supports a clamp domain, and recomputes
  // row activities from the model matrix because node-context LP row values
  // are not reliably populated.  Here the LP was just solved, so its own
  // row_value is authoritative (and includes nothing beyond lp's rows: pairs
  // referencing rows outside it are skipped, as is the whole row-pair scan
  // when row_value is not populated at the LP's full row count).
  bool hasViolatedComplementarityPair(const LpRelaxation& lp) const;
  std::vector<std::tuple<HighsInt, HighsInt, double>> getInfeasibleRows(
      const std::vector<double>& solution) const;
  bool trySolution(const std::vector<double>& solution,
                   const int solution_source = kSolutionSourceNone);
  bool rootSeparationRound(TreeWorker& worker, CutSeparation& sepa,
                           HighsInt& ncuts, LpRelaxation::Status& status);
  LpRelaxation::Status evaluateRootLp(TreeWorker& worker);

  void evaluateRootNode(TreeWorker& worker);
  // Install sd_root_.sd_first_lp_basis (extended by any later rows as
  // basic) on the root LP before its first solve when the SD root block
  // asked for it; returns true iff a basis was installed.
  bool seedRootLpFromFirstLp();

  // The root heuristics pass of evaluateRootNode (reduced-cost fixing, RENS,
  // feasibility pump, with the LP re-solves and extra separation rounds they
  // trigger).  Returns true when the caller must stop the root clock and
  // leave the root evaluation.
  bool runRootHeuristicsPass(TreeWorker& worker, CutSeparation& sepa,
                             HighsProfiling* profiling,
                             LpRelaxation::Status& status,
                             HighsInt& nseparounds);

  // Root-separation gate: are any complementarity pairs violated at the
  // current root LP solution, with root complementarity cutting enabled?
  bool hasViolatedComplementarityPairs();
  // Whether the root separation loop separates complementarity cuts: the
  // root cut lane and the cut controls select them, and the branching-point
  // strategy does not branch on a face point (ComplBranchPointSolveState::
  // face_point).
  bool rootComplementarityCuts();

  // Per-pass state of the root separation loop in evaluateRootNode.  Reset on
  // every root pass -- an in-root restart re-enters the pass from the top and
  // starts a fresh loop.
  struct RootSepaLoop {
    HighsInt stall = 0;
    // Consecutive rounds with an unmoved LP objective (the bound-based
    // tailing-off signal; counted by countRootBoundStall, read by
    // rootCutLaneTailedOff).  Per-pass like the
    // rest of this struct: a restart re-enters with a fresh count.
    HighsInt bound_stall = 0;
    double smoothprogress = 0.0;
    HighsInt nseparounds = 0;
    std::vector<double> avgdirection;
    std::vector<double> curdirection;
  };
  // What the caller must do after one root separation round.
  enum class RootSepaStep {
    kContinue,  // next round
    kBreak,     // leave the separation loop
    kReturn     // stop the separation clock and leave the root evaluation
  };
  // One round of the root separation loop (see the definition).
  RootSepaStep rootSeparationLoopStep(TreeWorker& worker,
                                      CutSeparation& sepa,
                                      highs::parallel::TaskGroup& tg,
                                      HighsProfiling* profiling,
                                      LpRelaxation::Status& status,
                                      RootSepaLoop& loop,
                                      HighsInt maxSepaRounds,
                                      bool hasSdTemplate,
                                      bool compute_analytic_centre);
  // The Beers steps of a root separation round, in the order
  // rootSeparationLoopStep calls them (see their definitions): the exit of a
  // template-only round that added no cut, the count of rounds without
  // objective improvement, the separation trace, and the tailing-off exit
  // of the root cut lane.
  bool templateOnlyRoundAddedNoCut(bool hasSdTemplate,
                                   HighsInt pool_cuts_before_round);
  void countRootBoundStall(HighsInt& bound_stall) const;
  void traceRootSeparationRound(const RootSepaLoop& loop,
                                HighsInt ncuts) const;
  bool rootCutLaneTailedOff(HighsInt bound_stall) const;

  // How the caller must leave the root pass after a restart was performed
  // (see performRootRestart).
  enum class RootRestartOutcome {
    kRestartLoop,     // re-enter the root pass from the top
    kReturnClockOff,  // stop the root clock and return
    kReturnBare       // return WITHOUT stopping the root clock
  };
  // The shared body of the two root restart sites in evaluateRootNode: cancel
  // and join the background task group, announce the fixing rate, perform the
  // restart and report how the caller must leave.  The two sites differ only
  // in their gate and threshold (kept at the call sites), in whether the
  // separation-round cap is clamped first (done by the caller), and in whether
  // a terminate() check sits between performRestart and the restart counter --
  // hence check_terminate.
  RootRestartOutcome performRootRestart(highs::parallel::TaskGroup& tg,
                                        HighsProfiling* profiling,
                                        double fixingRate,
                                        bool check_terminate);

  // `rejected`: see transformNewIntegerFeasibleSolution.  `original_point`:
  // the certified point of the original model whose image in this model is
  // `sol`.  It is checked and stored instead of the postsolved image:
  // presolve keeps some optimal solution, not every feasible point, so the
  // image of a feasible point can be infeasible.
  bool addIncumbent(const std::vector<double>& sol, double solobj,
                    const int solution_source,
                    const bool print_display_line = true,
                    const bool is_user_solution = false,
                    bool* rejected = nullptr,
                    const std::vector<double>* original_point = nullptr);
  // Offers the points the tree workers buffered to addIncumbent, with no
  // worker running.
  void syncSolutions();

  const std::vector<double>& getSolution() const;

  std::string solutionSourceToString(const int solution_source,
                                     const bool code = true) const;
  void printSolutionSourceKey() const;
  void printDisplayLine(const int solution_source = kSolutionSourceNone);
  // The terminal styling of printDisplayLine's header and rows.
  beers::bnb::DisplayHeader displayHeader(const std::string& hdr0,
                                          const std::string& hdr1) const;
  beers::bnb::DisplayRowStyle displayRowStyle(int solution_source) const;

  void getRow(HighsInt row, HighsInt& rowlen, const HighsInt*& rowinds,
              const double*& rowvals) const {
    HighsInt start = ARstart_[row];
    rowlen = ARstart_[row + 1] - start;
    rowinds = ARindex_.data() + start;
    rowvals = ARvalue_.data() + start;
  }

  bool checkLimits(int64_t nodeOffset = 0) const;
  void limitsToBounds(double& dual_bound, double& primal_bound,
                      double& mip_rel_gap) const;
  void updateLowerBound(double new_lower_bound,
                        const bool check_bound_change = true,
                        const bool check_prev_data = true);
  void setCallbackDataOut(const double mipsolver_objective_value) const;
  bool interruptFromCallbackWithData(const int callback_type,
                                     const double mipsolver_objective_value,
                                     const std::string message = "") const;
  void queryExternalSolution(
      const double mipsolver_objective_value,
      const ExternalMipSolutionQueryOrigin external_solution_query_origin);
  // The Beers steps of queryExternalSolution, each called at its place there
  // (see their definitions).
  static bool heuristicHookCallPoint(
      const ExternalMipSolutionQueryOrigin external_solution_query_origin,
      MipHeuristicCallPoint& call_point);
  void publishRelaxationPoints(
      const ExternalMipSolutionQueryOrigin external_solution_query_origin);
  void runHeuristicHook(const MipHeuristicCallPoint call_point);
  void reportUserSolutionRepair(const bool added,
                                const double repair_residual);
  bool certifyCallbackSolution(beers::bnb::CallbackIncumbent& incumbent);
  // per-node cadence wrapper around queryExternalSolution, called from the
  // dive loop on every evaluated open node with the node's point (nullptr:
  // the LP point of getLp())
  // (own_lp_point: the calling search's own LP column values, published
  // for a heuristic dive under the parallel lock)
  void possiblyQueryExternalSolutionAtNode(
      const HighsInt depth, const std::vector<double>* node_point,
      const std::vector<double>* own_lp_point = nullptr);
  // Main thread, parallel lock off: run the heuristic hook on the node
  // points deferred while the lock was on
  // (user_solutions_.deferred_node_queries_), newest
  // first; stops early at a limit.
  void runDeferredNodeQueries();

  HighsInt terminatorConcurrency() const;
  bool terminatorActive() const { return terminatorConcurrency() > 0; }
  HighsInt terminatorMyInstance() const;
  void terminatorTerminate();
  bool terminatorTerminated() const;

  bool parallelLockActive() const {
    return (parallel_lock && hasMultipleWorkers());
  }

  bool hasMultipleWorkers() const { return workers.size() > 1; }

  // The solve's own work W by part, in LP work units (beers/bnb/SolveWork.h;
  // beers/docs/determinism.md, "The solve's own work").  Read on the
  // solving thread: the master worker's tally and the solving thread's
  // accounts as they stand, every other tree worker's tally as of the last
  // syncSolveWork.  Single-threaded, every read is current and
  // deterministic.  Reads existing counters only: no search decision
  // depends on it.
  beers::bnb::SolveWorkParts solveWork() const;
  // The sync point of the other tree workers' tallies: copies them for
  // solveWork.  Called on the solving thread while they are parked or
  // joined (a pause and the end of the asynchronous tree, the end of each
  // round of the parallel round loop, before workers are destroyed).
  void syncSolveWork();

  VariableDomain& getDomain() { return domains[0]; }
  HighsConflictPool& getConflictPool() { return conflictpools[0]; }
  HighsCutPool& getCutPool() { return cutpools[0]; }
  LpRelaxation& getLp() { return lps[0]; }
  HighsPseudocost& getPseudoCost() { return pseudocosts[0]; }
  const VariableDomain& getDomain() const { return domains[0]; }
  const HighsConflictPool& getConflictPool() const { return conflictpools[0]; }
  const HighsCutPool& getCutPool() const { return cutpools[0]; }
  const LpRelaxation& getLp() const { return lps[0]; }
  const HighsPseudocost& getPseudoCost() const { return pseudocosts[0]; }
};

#endif
