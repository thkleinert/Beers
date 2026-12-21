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

#include <cstdint>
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

// The closed-gap stop of every heuristic: true when an incumbent of
// objective `obj` would be optimal within the solver's own tolerances
// against the dual bound `bound`, both in the original objective space (the
// space of HighsCallbackOutput::mip_primal_bound / mip_dual_bound).  It is
// the termination test of the tree (BranchAndBoundData::
// computeNewUpperLimit for a continuous objective):
//     obj - bound <= max(rel_gap * |obj|, abs_gap),
// with rel_gap = mip_rel_gap and abs_gap = mip_abs_gap and |obj| the
// original-space objective.  Not rel_gap * max(1, |obj|): below |obj| = 1
// that grants an absolute gap the solver does not.  The tree's test differs
// only at the margin: it is strict, floored at the feasibility tolerance,
// and rounds an integral objective (which mostly stops it earlier); the
// solving side applies the tree's own test (BranchAndBoundData::gapClosed).
// False without a usable bound or objective.
//
// Soundness: `bound` must be a bound on every feasible point of the whole
// problem (the root or global dual bound), never a node's own bound.  Then
// no feasible point lies below `bound`, so once the test holds no
// heuristic can find a point the tree would still take as an improvement.
inline bool heuristicGapClosed(double obj, double bound, double rel_gap,
                               double abs_gap) {
  if (!(bound < 1e30 && bound > -1e30) || !(obj < 1e30 && obj > -1e30))
    return false;
  const double scaled = rel_gap * (obj < 0.0 ? -obj : obj);
  return obj - bound <= (scaled > abs_gap ? scaled : abs_gap);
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
  // solve (its P and N accounts, beers/core/heuristic_budget.h), or the
  // user heuristics' ledger.  Set by the engine.
  enum Account { kNoAccount = 0, kLedger, kUserLedger };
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
  // The hook runs heuristics at its call points (runHeuristics).  A hook
  // that only carries the ledger (every bilevel engine off) does not: the
  // MIP solver then treats its call points as if no hook were installed.
  virtual bool runsEngines() const { return true; }
  // The hook keeps a heuristic ledger (admitHeuristic decides): the rule
  // of a solve without one (moreHeuristicsAllowed) then does not apply.
  virtual bool hasLedger() const { return false; }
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
