// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

/**@file beers/bnb/MipHeuristicHook.h
 * @brief The solver-driven external-heuristic interface.
 *
 * The MIP core invokes an installed hook at the same timings its stock
 * primal heuristics use, publishing an LP relaxation point (postsolved to
 * the original model space) as the warm-start seed for each call.  The
 * implementation lives OUTSIDE the MIP core -- the bilevel layer implements
 * this interface and installs it via Highs::setMipHeuristicHook -- so the
 * core owns the INVOCATION (when heuristics run, on which seed) while the
 * problem-specific machinery (PADM's leader/follower decomposition, the
 * greedy follower response, pair-aware FJ) stays where its problem
 * representation lives.
 *
 * The heuristics are not driven through the kCallbackMipUserSolution user
 * callback, whose only seeded call points are the END of root processing
 * and the node-dive cadence: a root separation loop that consumes the whole
 * time budget would starve the heuristics of their one root shot (the
 * motivating failure:
 * neos-934278_0_100 with root cuts held the optimal DUAL bound from its
 * first root LP for 300s without ever producing an incumbent).  The
 * user-solution callback remains available for external API consumers;
 * when a hook is installed it takes precedence at the call points below.
 *
 * Candidate injection is unchanged: the hook receives the same
 * HighsCallbackOutput/HighsCallbackInput pair the callback did, offers
 * candidates through HighsCallbackInput::trySolution (synchronous
 * certification) or setSolution, and the solver's acceptance gate decides.
 */
#ifndef BEERS_BNB_MIP_HEURISTIC_HOOK_H_
#define BEERS_BNB_MIP_HEURISTIC_HOOK_H_

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "lp_data/HighsCallback.h"

// The solver-chosen call points, mirroring where evaluateRootNode runs the
// stock heuristics (see BranchAndBoundData::evaluateRootNode /
// rootSeparationRound):
enum class MipHeuristicCallPoint {
  // The plain root LP optimum (firstlpsol), BEFORE any root cut
  // separation -- the timing at which the stock ziRound / randomized
  // rounding / shifting run.  Seed: firstlpsol, plus the alternate
  // SD-free root point in mip_solution_alt when one exists.
  kFirstRootLp = 0,
  // After a root separation round's LP re-solve, on the current
  // (cut-moved) LP point.  Fired ONLY while no incumbent exists -- the
  // stock heuristics' gate is the throttle; there is no cadence.
  kRootSepaRound,
  // End of root processing, on the cut-strengthened root point
  // (rootlpsol, plus the alternate seed).  Query origin EvaluateRootNode4.
  kRootDone,
  // Node LP point, every K-th evaluated open node, K the node query
  // frequency of the solver object (Highs::setMipNodeQueryFrequency; query
  // origin Dive).
  kNode,
  // A point of a stock heuristic that satisfies the rows, bounds and integer
  // columns but violates a pair (BranchAndBoundData::
  // completeRelaxationPoint), at the root.
  kRelaxationPoint,
};

// "A point in hand" for the bilevel heuristics: the best point's gap to the
// root dual bound, (best - bound) / max(1, |best|), is at most this
// (RootHeuristicPass::have_point; measured and isolated on 19 instances).
constexpr double kHeuristicPointGap = 0.50;
// The same test on one objective and one bound (no point: best not finite;
// no usable bound: any point counts).
inline bool heuristicPointInHand(double best, double bound) {
  if (!(best < 1e30 && best > -1e30)) return false;
  if (!(bound < 1e30 && bound > -1e30)) return true;
  const double scale = best > 1.0 ? best : (best < -1.0 ? -best : 1.0);
  return (best - bound) / scale <= kHeuristicPointGap;
}

// The tree's optimality tolerances, published to the heuristics with every
// hook call (MipHeuristicHook::noteGapTolerances): the gap options, the
// objective offset of the solving model (original objective = solving
// objective + offset), the feasibility tolerance, the integral scale of an
// integral objective (0: not integral) and the tree's epsilon.
struct MipGapTolerances {
  double rel_gap = 0.0;         // mip_rel_gap
  double abs_gap = 0.0;         // mip_abs_gap
  double offset = 0.0;
  double feastol = 0.0;         // mip_feasibility_tolerance
  double integral_scale = 0.0;  // > 0: the objective is integral
  double epsilon = 0.0;
};

// The tree's optimality limit of an incumbent of solving-space objective
// `ub` with the gaps `abs_gap` and `rel_gap`
// (BranchAndBoundData::computeNewUpperLimit, which is this function): a
// node or bound above it cannot hold a point the gaps count as better.
inline double mipNewUpperLimit(double ub, double abs_gap, double rel_gap,
                               const MipGapTolerances& t) {
  double new_upper_limit;
  if (t.integral_scale > 0.0) {
    // The objective of every point of the solving model is a multiple of
    // 1 / integral_scale, but that of the incumbent need not be: a start, a
    // certified original point and a point from before a restart can lie
    // outside the solving model.  The next multiple above it then stands for
    // it, so that the first one below it stays in the search.  A distance that
    // a tolerance-sized gain explains counts as none.
    const double scaled = t.integral_scale * ub;
    if (std::fabs(scaled - std::round(scaled)) >
        10 * t.feastol * t.integral_scale *
            std::max(1.0, std::fabs(ub + t.offset)))
      ub = std::ceil(scaled) / t.integral_scale;
    new_upper_limit =
        (std::floor(t.integral_scale * ub - 0.5) / t.integral_scale);

    if (rel_gap != 0.0)
      new_upper_limit = std::min(
          new_upper_limit,
          ub - std::ceil(rel_gap * std::fabs(ub + t.offset) *
                             t.integral_scale -
                         t.epsilon) /
                   t.integral_scale);

    if (abs_gap != 0.0)
      new_upper_limit = std::min(
          new_upper_limit,
          ub - std::ceil(abs_gap * t.integral_scale - t.epsilon) /
                   t.integral_scale);

    // add feasibility tolerance so that the next best integer feasible
    // solution is definitely included in the remaining search
    new_upper_limit += t.feastol;
  } else {
    new_upper_limit =
        std::min(ub - t.feastol,
                 std::nextafter(ub, -std::numeric_limits<double>::infinity()));

    if (rel_gap != 0.0)
      new_upper_limit =
          std::min(new_upper_limit, ub - rel_gap * std::fabs(ub + t.offset));

    if (abs_gap != 0.0)
      new_upper_limit = std::min(new_upper_limit, ub - abs_gap);
  }
  return new_upper_limit;
}

// The closed-gap stop of every heuristic: true when an incumbent of
// objective `obj` would be optimal within the tree's tolerances against
// the dual bound `bound`, both in the original objective space (the space of
// HighsCallbackOutput::mip_primal_bound / mip_dual_bound).  It is the
// tree's termination test, bound > optimality limit of obj
// (mipNewUpperLimit, in the solving space), integral objectives included;
// the solving side applies the same test to its own state
// (BranchAndBoundData::gapClosed).  False without a usable bound or
// objective.
//
// Soundness: `bound` must be a bound on every feasible point of the whole
// problem (the root or global dual bound), never a node's own bound.  Then
// no feasible point lies below `bound`, so once the test holds no
// heuristic can find a point the tree would still take as an improvement.
inline bool heuristicGapClosed(double obj, double bound,
                               const MipGapTolerances& t) {
  if (!(bound < 1e30 && bound > -1e30) || !(obj < 1e30 && obj > -1e30))
    return false;
  return bound - t.offset >
         mipNewUpperLimit(obj - t.offset, t.abs_gap, t.rel_gap, t);
}

// One engine's row of the heuristics report (the Heuristics table of the
// solving report under -V; beers/docs/heuristics.md, "Heuristics report").
// Cumulative over the solve.  Nothing reads it but the report.
struct MipHeuristicTally {
  // Why a run ended: its own rule (converged, dry, found, gave up); the
  // ledger account its cap came from; its own per-call cap; the
  // tick clamp inside a block solve; the progress probe; the wall deadline;
  // and the calls the engine was due but a budget refused (not runs).
  enum Stop { kOwn = 0, kAllowance, kCap, kClamp, kProbe, kDeadline, kSkipped,
              kStopCount };
  // The account the engine charges: none, the heuristic ledger of the
  // solve (its P and N accounts, beers/core/heuristic_budget.h), the user
  // heuristics' ledger, or the root PADM lanes'.  Set by the engine.
  enum Account { kNoAccount = 0, kLedger, kUserLedger, kLaneLedger };
  std::string name;          // the engine's row (display name)
  char source = 0;           // tree-table letter of its points (0: none)
  int64_t calls = 0;         // runs
  int64_t with_point = 0;    // runs that started with a point in hand
  int64_t points = 0;        // runs that found a point
  int64_t accepted = 0;      // points the acceptance gate took as offered
  bool books_effort = true;  // false: the engine books no effort today
  Account account = kNoAccount;
  // What the engine charged its account (or would charge): effort seconds
  // under BEERS_DETERMINISTIC, its budget's wall seconds otherwise; of it,
  // the part charged to the ledger's no-point account N.
  double effort = 0.0;
  double effort_n = 0.0;
  double wall = 0.0;         // wall seconds
  int64_t stops[kStopCount] = {};
  // The LP iterations of the engine's calls, where its row reports them
  // (the stock heuristics: what they added to the heuristic LP count; -1:
  // not reported).
  int64_t lp_iterations = -1;
  // Objective of its best accepted point (+inf: none): the final-incumbent
  // credit goes to the row whose best accepted point is the final primal.
  double best_accepted = kHighsInf;
};

// What the MIP solver hands the heuristics report at the end of the
// solving report: the solve's own work W (effort seconds, at the end of the
// solve and of the first root evaluation, -1 when the root did not end),
// the rows of the engines the MIP solver runs itself, and the final
// incumbent's source letter and objective (no incumbent: source 0).
struct MipHeuristicReport {
  double work_end = 0.0;
  double work_root = -1.0;
  std::vector<MipHeuristicTally> rows;
  char final_source = 0;
  double final_objective = kHighsInf;
  // The improving incumbents of the solve by tree-table letter.
  std::vector<std::pair<char, int64_t>> incumbents_by_source;
};

// The engines the MIP solver runs itself that the heuristic ledger admits:
// the CLNS ladder, and every call of a stock heuristic (one floor and
// cap for all of them).
enum class MipHeuristicEngine { kClns = 0, kStock };

// A ledger admission of an engine the MIP solver runs itself: whether it
// may start, its cap (fixed now, effort seconds) and the account it draws
// (opaque to the MIP solver; handed back with the charge).
struct MipHeuristicGrant {
  // the ledger's no-point account (HeuristicLedger::Account::kN)
  static constexpr int kNoPointAccount = 1;
  bool admitted = true;
  double cap = 0.0;
  // the cap is what the account had left, below the engine's own cap
  bool account_cap = false;
  int account = 0;
  bool noPoint() const { return account == kNoPointAccount; }
};

class MipHeuristicHook {
 public:
  virtual ~MipHeuristicHook() = default;
  // The heuristic ledger's services (beers/core/heuristic_budget.h).  The
  // solve's own work W in effort seconds (SolveWork.h), handed over on the
  // solving thread before every runHeuristics and every admission below.
  virtual void noteSolveWork(double solve_work) {}
  // The end of the first root evaluation: the ledger's tree phase starts.
  virtual void noteRootEnd() {}
  // The tree's optimality tolerances (MipGapTolerances), handed over on the
  // solving thread before every runHeuristics: the closed-gap stop of the
  // hook's engines reads them (heuristicGapClosed).
  virtual void noteGapTolerances(const MipGapTolerances& tolerances) {}
  // The hook runs heuristics at its call points (runHeuristics).  A hook
  // that only carries the ledger (every bilevel engine off) does not: the
  // MIP solver then treats its call points as if no hook were installed.
  virtual bool runsEngines() const { return true; }
  // The hook keeps a heuristic ledger (admitHeuristic decides): the rule
  // of a solve without one (moreHeuristicsAllowed) then does not apply.
  virtual bool hasLedger() const { return false; }
  // The completion can answer a kRelaxationPoint call: without it the stock
  // heuristics do not run on a pair model (BranchAndBoundData::
  // completesRelaxationPoints).
  virtual bool completionAvailable() const { return false; }
  // Admission and charge of the engines the MIP solver runs itself (the
  // CLNS ladder, its row and the stock rows are the MIP solver's,
  // MipCounters): `point_in_hand` (heuristicPointInHand) picks the
  // account; the engine's floor and cap are the ledger's
  // (HeuristicOptions::LedgerLimits).  A hook without a ledger (this
  // default: cap < 0) admits everything: the CLNS ladder then runs on
  // root_primal_config().clns_time, a stock call on the rule of a solve
  // without a ledger (BranchAndBoundData::moreHeuristicsAllowed).  Called on
  // the solving thread, and at -j >= 2 for stock calls on tree workers too.
  virtual MipHeuristicGrant admitHeuristic(MipHeuristicEngine engine,
                                           bool point_in_hand) {
    MipHeuristicGrant g;
    g.cap = -1.0;
    return g;
  }
  virtual void chargeHeuristic(const MipHeuristicGrant& grant, double effort) {}
  // The heuristics report, called once at the end of the solving report
  // of the top-level solve (prints under -V only).
  virtual void reportHeuristics(const MipHeuristicReport& report) {}
  // data_out carries the published seed(s) and search state (bounds,
  // synthetic_ticks for deterministic budgeting); data_in is the injection
  // channel, with the solver's certifier installed for the duration of the
  // call so trySolution returns the real acceptance verdict.
  virtual void runHeuristics(MipHeuristicCallPoint call_point,
                             const HighsCallbackOutput& data_out,
                             HighsCallbackInput& data_in) = 0;
};

#endif  // BEERS_BNB_MIP_HEURISTIC_HOOK_H_
