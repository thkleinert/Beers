// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Root primal stack, MIP side (beers/bnb/root_primal.hpp,
// beers/docs/heuristics.md "Root primal stack"): complementarity RINS
// (bilevel_clns) and the lambda overlay on the root LP point (bilevel_root_dual_overlay).
// Kept out of the BranchAndBoundData / HighsPrimalHeuristics translation
// units, which only carry the call sites.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <iomanip>
#include <sstream>
#include <vector>

#include "beers/util/det_effort.hpp"
#include "beers/bnb/root_primal.hpp"
#include "beers/util/log_layout.hpp"
#include "beers/bnb/LambdaCleanup.h"
#include "beers/node/default_node_relaxation.h"
#include "beers/bnb/LpRelaxation.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "mip/HighsPrimalHeuristics.h"
#include "beers/bnb/NodeSearch.h"

using namespace beers::bnb;

namespace beers {
namespace bnb {
namespace {
MipHeuristicHook* stockLedgerHook(const BranchAndBoundData& md) {
  if (md.mipsolver.submip || !md.mipsolver.callback_) return nullptr;
  MipHeuristicHook* hook = md.mipsolver.callback_->mip_heuristic_hook;
  return hook && hook->hasLedger() ? hook : nullptr;
}

// The improving incumbents the stock heuristics publish, by their solution
// sources (BranchAndBoundData::addIncumbent counts them on the solving
// thread); `S` is a roundable LP point of an LP the call solves
// (LpRelaxation::run).  A scope on the master worker counts its points
// by these, not by the incumbent: a serial RENS or RINS dive queries the
// heuristic hook at its nodes (possiblyQueryExternalSolutionAtNode), and
// the node PADM run that may start there publishes under its own letter
// (its block LPs are solves of their own, whose points reach this solve
// only as PADM's).
int64_t stockImprovements(const BranchAndBoundData& md) {
  static constexpr int kSources[] = {
      kSolutionSourceCentralRounding, kSolutionSourceFeasibilityPump,
      kSolutionSourceHeuristic,       kSolutionSourceShifting,
      kSolutionSourceFeasibilityJump, kSolutionSourceSubMip,
      kSolutionSourceRandomizedRounding, kSolutionSourceSolveLp,
      kSolutionSourceZiRound};
  int64_t n = 0;
  for (int k : kSources) n += md.counters_.incumbents_by_source[k];
  return n;
}
}  // namespace

StockHeuristicScope::StockHeuristicScope(BranchAndBoundData& md,
                                         TreeWorker& worker,
                                         const char* name, char source)
    : md_(md), worker_(worker), name_(name), source_(source) {
  if (!md.stockHeuristicsApply()) return;
  // The closed-gap stop: a call that starts once the incumbent is optimal
  // within the gap tolerances is not admitted and books nothing.  The
  // master worker reads the solve's test (gapClosed).  Another worker tests
  // its own incumbent and optimality limit against the solve's dual bound:
  // lower_bound is written only between the workers' parallel phases (the
  // barrier loop's synchronisation, the asynchronous tree's pause with the
  // workers parked), so the read is ordered against the write and, in the
  // barrier loop, the same at every run of a seed.
  if (&worker == &md.workers.front()
          ? md.gapClosed()
          : worker.upper_bound < kHighsInf &&
                md.lower_bound > worker.optimality_limit)
    return;
  // The solve's bounds, its incumbent counts and W are read on the solving
  // thread only, which runs the master worker (SolveWork.h): another tree
  // worker of the asynchronous tree tests its own incumbent against no
  // bound (a point in hand whenever it has one), is admitted on the W of
  // the last hand-over, and counts its points by its own incumbent (its
  // dives defer their node queries to the solving thread).
  master_ = &worker == &md.workers.front();
  ub0_ = master_ ? std::min(double(md.upper_bound), worker.upper_bound)
                 : worker.upper_bound;
  had_point_ = heuristicPointInHand(ub0_, master_ ? double(md.lower_bound)
                                                  : -kHighsInf);
  if (MipHeuristicHook* hook = stockLedgerHook(md)) {
    ledger_ = true;
    // mip_heuristic_effort = 0 switches the stock heuristics off; without
    // a ledger it keeps its meaning in moreHeuristicsAllowed.
    if (!(md.heuristic_effort > 0.0)) return;
    if (master_)
      hook->noteSolveWork(md.solveWork().total() /
                          beers::util::det_ticks_per_sec());
    grant_ = hook->admitHeuristic(MipHeuristicEngine::kStock, had_point_);
    if (!grant_.admitted) {
      md.counters_.bookHeuristicSkip(name, source, true,
                                     MipHeuristicTally::kLedger);
      return;
    }
  }
  admitted_ = true;
  takes_points_ = md.completesRelaxationPoints();
  if (takes_points_) {
    md.relaxation_point_ = RelaxationPoint();
    md.relaxation_point_.open = true;
  }
  worker.heur_call_tick_cap =
      ledger_ ? grant_.cap * beers::util::det_ticks_per_sec() : kHighsInf;
  iters0_ = worker.getHeurLpIterations();
  sub_work0_ = worker.heur_call_work;
  sub_iters0_ = worker.heur_call_submip_iters;
  lp_iters0_ = worker.heur_call_lp_iters;
  if (master_) {
    found0_ = stockImprovements(md);
    hook_wall0_ = md.counters_.user_solution_cb_node_time_;
  }
  t0_ = std::chrono::steady_clock::now();
}

StockHeuristicScope::~StockHeuristicScope() {
  if (!admitted_) return;
  if (takes_points_) md_.relaxation_point_.open = false;
  // A call whose sub-MIPs used up its cap stopped on it: the account's
  // left or the engine's own cap.
  if (ledger_ && worker_.heurCallCapUsed())
    stop_ = grant_.account_cap ? MipHeuristicTally::kAllowance
                               : MipHeuristicTally::kCap;
  worker_.heur_call_tick_cap = kHighsInf;
  // The wall of a node PADM run inside a serial dive is node PADM's.
  const double wall =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0_)
          .count() -
      (master_ ? md_.counters_.user_solution_cb_node_time_ - hook_wall0_
               : 0.0);
  // The price: the sub-MIPs' work, and every other LP iteration of the call
  // (its dives and its rounding LPs) at the sub-MIPs' rate on this model.
  const int64_t iters =
      std::max<int64_t>(0, worker_.getHeurLpIterations() - iters0_ -
                               (worker_.heur_call_submip_iters - sub_iters0_)) +
      (worker_.heur_call_lp_iters - lp_iters0_);
  const double ticks =
      worker_.heur_call_work - sub_work0_ +
      double(iters) * beers::util::mip_ticks_per_iteration(
                          double(md_.mipsolver.model_->a_matrix_.numNz()));
  const double effort = beers::util::det_effort()
                            ? ticks / beers::util::det_ticks_per_sec()
                            : std::max(0.0, wall);
  if (ledger_)
    if (MipHeuristicHook* hook = stockLedgerHook(md_))
      hook->chargeHeuristic(grant_, effort);
  const double ub = master_ ? std::min(double(md_.upper_bound),
                                       worker_.upper_bound)
                            : worker_.upper_bound;
  const bool improved =
      master_ ? stockImprovements(md_) > found0_ : ub < ub0_;
  md_.counters_.bookHeuristicRun(
      name_, source_, ledger_, effort, std::max(0.0, wall), improved,
      improved, ub + md_.mipsolver.model_->offset_, stop_, had_point_,
      ledger_ ? MipHeuristicTally::kLedger : MipHeuristicTally::kNoAccount,
      worker_.getHeurLpIterations() - iters0_,
      ledger_ && grant_.noPoint() ? effort : 0.0);
}
}  // namespace bnb
}  // namespace beers

bool BranchAndBoundData::stockHeuristicsApply() const {
  // With complementarity pairs present no stock heuristic can produce a
  // complementarity-feasible point (addIncumbent rejects violators), so
  // none is invoked: the incumbents come from node evaluation and the
  // bilevel heuristics.  Except under the exact strong-duality rows of a
  // leader whose linking columns are binary, declared or implied
  // (BilevelAnnotations::sd_exact_rows): there a point with an integral
  // leader that satisfies the rows satisfies strong duality, hence
  // complementary slackness, so a stock heuristic's point is
  // complementarity-feasible up to tolerance and the heuristics run as in
  // a plain MIP.  addIncumbent still checks every candidate.  And except at
  // the root of a pair model with integer columns, where the completion
  // answers the violating points (completesRelaxationPoints).
  if (mipsolver.orig_model_->bilevel_.sd_exact_rows) return true;
  if (completesRelaxationPoints()) return true;
  return !mipsolver.model_->bilevel_.hasComplementarityPairs();
}

bool BranchAndBoundData::gapClosed() const {
  return upper_bound < kHighsInf && lower_bound > optimality_limit;
}

void BranchAndBoundData::noteGapClosedTree(int64_t open_nodes) const {
  highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
               "The dual bound %.10g closes the gap to the incumbent %.10g: "
               "%lld open node(s) dropped\n",
               lower_bound + mipsolver.model_->offset_,
               upper_bound + mipsolver.model_->offset_,
               (long long)open_nodes);
}

bool BranchAndBoundData::heuristicLedger() const {
  return beers::bnb::stockLedgerHook(*this) != nullptr;
}

bool BranchAndBoundData::runComplementarityLnsLadder(TreeWorker& worker) {
  // COMPLEMENTARITY RINS (bilevel_clns, default on): pin the pairs on which
  // the incumbent and the cut-free root LP agree and search the restricted
  // pair tree (HighsPrimalHeuristics::complementarityLns).  Root only, before
  // the first node.  Relaxation ladder (clns_ladder, unpin fractions): a
  // neighbourhood searched EXHAUSTIVELY is retried with the least confident
  // pins dropped; a run that hits its node/effort cap ends the ladder.  One
  // budget (clns_time, budget seconds: effort seconds under
  // BEERS_DETERMINISTIC, see complementarityLns) over the whole ladder.
  const auto& rpc = beers::core::root_primal_config();
  // The umbrella bilevel_root_heuristics=off switches it off too.
  if (!mipsolver.options_mip_->bilevel_clns ||
      !mipsolver.options_mip_->bilevel_root_heuristics ||
      mipsolver.submip ||
      !mipsolver.model_->bilevel_.hasComplementarityPairs() ||
      num_nodes != num_nodes_before_run)
    return false;
  // The LP point is the root LP optimum before any cut (firstlpsol), not the
  // cut-strengthened rootlpsol.  Complementarity intersection cuts cut off
  // the root vertex, and the re-solve lands on a point that decides fewer
  // pairs the way the incumbent does (general30-20-20-20-20-4 under -r
  // mip-lp: 42 instead of 50 pins); the larger neighbourhood ends at the
  // dry-node stop where the cut-free one is searched exhaustively and
  // publishes the near-optimal point.  The point only chooses the pins: the
  // search LP still carries the cuts.  An LP that did not finish leaves no
  // relaxation point to agree with.
  if (!root_lp_.firstlp_solved_ ||
      firstlpsol.size() != (size_t)mipsolver.numCol())
    return false;
  const double effort0 = root_primal_.clns_effort_;
  // One Heuristics-table row for the whole ladder, printed below.  The ladder
  // runs AFTER the root chain's table (HeuristicReport::print_heuristics_table)
  // and BEFORE the complementarity probe, so its row goes between them: the
  // log reports the order things actually ran in.
  const double clns_ub_before = upper_bound;
  const double clns_t0 = mipsolver.timer_.read();
  bool clns_ran = false;
  bool clns_limit = false;
  // The heuristic ledger admits the ladder once (its floor and cap are the
  // ledger's) and is charged what it spent; without a hook the ladder runs
  // on clns_time.
  MipHeuristicHook* hook =
      mipsolver.callback_ ? mipsolver.callback_->mip_heuristic_hook : nullptr;
  MipHeuristicGrant grant;
  grant.cap = rpc.clns_time;
  if (hook && upper_limit != kHighsInf &&
      (HighsInt)incumbent.size() == mipsolver.numCol()) {
    hook->noteSolveWork(solveWork().total() /
                        beers::util::det_ticks_per_sec());
    grant = hook->admitHeuristic(
        MipHeuristicEngine::kClns,
        heuristicPointInHand(upper_bound, lower_bound));
    if (grant.cap < 0.0) grant.cap = rpc.clns_time;  // a hook without a ledger
    if (!grant.admitted) {
      counters_.bookHeuristicSkip("CLNS", 'N', true,
                                  MipHeuristicTally::kLedger);
      return false;
    }
  }
  root_primal_.clns_on_n_ = grant.noPoint();
  for (double f : rpc.clns_ladder) {
    if (upper_limit == kHighsInf ||
        (HighsInt)incumbent.size() != mipsolver.numCol())
      break;
    const double left = grant.cap - (root_primal_.clns_effort_ - effort0);
    if (left <= 0) break;
    // Universal early exit: the incumbent already closes the root gap
    // by the solver's own criterion (evaluateRootLp's prune test).
    if (gapClosed()) {
      if (::beers::core::root_primal_log())
        beers::util::log_printf("[clns] lane=rins result=skip-at-bound unpin=%.2f "
               "ub_before=%.10g lb=%.10g time=0.000\n",
               f, upper_bound, lower_bound);
      break;
    }
    const std::vector<double> inc = incumbent;
    clns_ran = true;
    const int res = heuristics.complementarityLns(
        worker, inc, firstlpsol, rpc.clns_nodes, left, f);
    heuristics.flushStatistics(mipsolver, worker);
    if (checkLimits()) {
      clns_limit = true;
      break;
    }
    if (!(res & 2)) break;
  }
  if (hook && clns_ran)
    hook->chargeHeuristic(grant, root_primal_.clns_effort_ - effort0);
  if (clns_ran)
    printComplementarityLnsRow(clns_ub_before,
                               mipsolver.timer_.read() - clns_t0);
  return clns_limit;
}

void BranchAndBoundData::setupCandidateOneOpt() {
  // CANDIDATE ONE-OPT (bilevel_candidate_one_opt).  Before a candidate point
  // is offered, every integer column with an objective cost that no
  // complementarity pair holds and that is in no row of a row pair moves
  // towards its cheaper bound as far as its rows and bounds allow.  Such a
  // column is outside the follower's problem: moving it changes no pair and
  // no follower row, so the moved point stays feasible for the single-level
  // model whenever its rows hold.  It is offered through the ordinary
  // acceptance (addIncumbent), which re-checks it in the original space, and
  // the point as given follows when it is not taken.  Nothing else leaves
  // this step.
  //
  // Why: on the generalized-interdiction family each leader row has its own
  // binary that relaxes it (coefficient -1e5 in the row, objective cost
  // 1e5), so the objective counts relaxed leader rows in units of 1e5.  The
  // tree reaches a point that relaxes one row fewer only deep in the tree,
  // and the leaves it reaches on the way often hold a relaxing binary at 1
  // that their row does not need, because a branching fixed it there.  Such
  // a point costs a whole unit too much and is discarded when it does not
  // beat the incumbent, although the same point without that unit would.
  //
  // Scope: main MIP of a pair model with the option on.  A sub-MIP's points
  // are moved where the main solve receives them, so the step runs once per
  // point; a model without such columns (every lp-lp model) gets an empty
  // list and is not touched.
  root_primal_.one_opt_cols_.clear();
  root_primal_.one_opt_pair_row_.clear();
  const HighsLp& model = *mipsolver.model_;
  const auto& bl = model.bilevel_;
  if (!mipsolver.options_mip_->bilevel_candidate_one_opt || mipsolver.submip ||
      !bl.hasComplementarityPairs())
    return;
  const HighsInt ncol = model.num_col_;
  const HighsInt nrow = model.num_row_;
  std::vector<uint8_t> member(ncol, 0);
  for (const auto& p : bl.pairs) {
    if (p.first >= 0 && p.first < ncol) member[p.first] = 1;
    if (p.second >= 0 && p.second < ncol) member[p.second] = 1;
  }
  root_primal_.one_opt_pair_row_.assign(nrow, 0);
  for (const auto& p : bl.row_pairs) {
    if (p.first >= 0 && p.first < nrow) root_primal_.one_opt_pair_row_[p.first] = 1;
    if (p.second >= 0 && p.second < ncol) member[p.second] = 1;
  }
  const auto& A = model.a_matrix_;
  if (!A.isColwise() || model.integrality_.empty()) return;
  for (HighsInt j = 0; j < ncol; ++j) {
    if (member[j] || model.col_cost_[j] == 0.0 ||
        model.integrality_[j] != HighsVarType::kInteger)
      continue;
    bool free_of_pairs = true;
    for (HighsInt k = A.start_[j]; k < A.start_[j + 1]; ++k)
      if (root_primal_.one_opt_pair_row_[A.index_[k]]) {
        free_of_pairs = false;
        break;
      }
    if (free_of_pairs) root_primal_.one_opt_cols_.push_back(j);
  }
  if (root_primal_.one_opt_cols_.empty()) root_primal_.one_opt_pair_row_.clear();
}

bool BranchAndBoundData::candidateOneOpt(const std::vector<double>& sol,
                                         double solobj, double upper,
                                         std::vector<double>& moved,
                                         double& moved_obj) const {
  if (root_primal_.one_opt_cols_.empty()) return false;
  const HighsLp& model = *mipsolver.model_;
  const HighsInt nrow = model.num_row_;
  if ((HighsInt)sol.size() != model.num_col_ ||
      (HighsInt)ARstart_.size() != nrow + 1)
    return false;
  // Rows and bounds get only a rounding slack: a move that uses the
  // feasibility tolerance leaves the point on the tolerance in the presolved
  // model, which the original-space check of the acceptance rejects.
  constexpr double kRoundingSlack = 1e-9;
  // A column's value within the feasibility tolerance of an integer counts
  // as that integer; how far its bound lets it move towards cheaper.
  auto rounded = [&](HighsInt j, double& xr) {
    xr = std::round(sol[j]);
    return std::fabs(sol[j] - xr) <= feastol;
  };
  auto bound_room = [&](HighsInt j, double xr) {
    return model.col_cost_[j] > 0 ? xr - model.col_lower_[j]
                                  : model.col_upper_[j] - xr;
  };
  // The bounds alone limit the gain: when even the full move cannot bring
  // the point below the caller's upper bound, there is nothing to offer.
  double reach = solobj;
  for (HighsInt j : root_primal_.one_opt_cols_) {
    double xr;
    if (!rounded(j, xr)) continue;
    const double room = std::floor(bound_room(j, xr) + kRoundingSlack);
    if (room >= 1.0) reach -= std::fabs(model.col_cost_[j]) * room;
  }
  if (!(reach < upper)) return false;
  const auto& A = model.a_matrix_;
  std::vector<double> act(nrow, 0.0);
  std::vector<uint8_t> have(nrow, 0);
  auto activity = [&](HighsInt r) {
    if (!have[r]) {
      double a = 0.0;
      for (HighsInt k = ARstart_[r]; k < ARstart_[r + 1]; ++k)
        a += ARvalue_[k] * sol[ARindex_[k]];
      act[r] = a;
      have[r] = 1;
    }
    return act[r];
  };
  moved = sol;
  double delta = 0.0;
  for (HighsInt j : root_primal_.one_opt_cols_) {
    double xr;
    if (!rounded(j, xr)) continue;
    const double x0 = sol[j];
    const double dir = model.col_cost_[j] > 0 ? -1.0 : 1.0;
    double room = bound_room(j, xr) + kRoundingSlack;
    if (room < 1.0) continue;
    for (HighsInt k = A.start_[j]; k < A.start_[j + 1] && room >= 1.0; ++k) {
      const HighsInt r = A.index_[k];
      const double a = dir * A.value_[k];
      // The row's activity with this column at its rounded value.
      const double x = activity(r) + A.value_[k] * (xr - x0);
      if (a > 0 && model.row_upper_[r] < kHighsInf)
        room = std::min(room, (model.row_upper_[r] - x + kRoundingSlack) / a);
      else if (a < 0 && model.row_lower_[r] > -kHighsInf)
        room = std::min(room, (x - model.row_lower_[r] + kRoundingSlack) / -a);
    }
    // An infinite cheaper bound with no row to stop the move: no point.
    if (!std::isfinite(room)) continue;
    const double step = std::floor(room);
    if (step < 1.0) continue;
    moved[j] = xr + dir * step;
    for (HighsInt k = A.start_[j]; k < A.start_[j + 1]; ++k)
      act[A.index_[k]] = activity(A.index_[k]) + A.value_[k] * (moved[j] - x0);
    delta += model.col_cost_[j] * (moved[j] - x0);
  }
  if (!(delta < 0) || !(solobj + delta < upper)) return false;
  moved_obj = solobj + delta;
  return true;
}

// The ladder's Heuristics-table row.  Geometry is
// HeuristicReport::print_heuristics_table's row loop: two spaces, the
// injection marker, the 17-wide name, the objective at ten significant
// digits (a root incumbent that IS the reported optimum must read as equal
// to it) and the seconds at four decimals.  CLNS publishes straight to
// upper_bound rather than through the chain's candidate injection, so the
// star means "this row moved the incumbent" -- which is the same thing the
// chain's star reports.
void BranchAndBoundData::printComplementarityLnsRow(double ub_before,
                                                    double secs) const {
  if (!mipsolver.options_mip_->output_flag) return;
  namespace lg = ::beers::util;
  const bool improved = upper_bound < ub_before;
  std::ostringstream obj;
  // upper_bound is internal: minimization sense, model offset excluded.
  // Report it the way the display lines do (limitsToGap, printDisplayLine).
  if (improved)
    obj << std::setprecision(10)
        << (int)mipsolver.orig_model_->sense_ *
               (upper_bound + mipsolver.model_->offset_);
  else
    obj << "--";
  std::ostringstream t;
  t << std::fixed << std::setprecision(4) << secs;
  std::ostringstream row;
  row << "  " << (improved ? lg::log_accent("*") : std::string(" ")) << " "
      << std::left << std::setw(17) << "CLNS" << std::right << std::setw(16)
      << obj.str() << std::setw(10) << t.str() << "\n";
  highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo, "%s",
               row.str().c_str());
}

void BranchAndBoundData::rootLambdaOverlayAtHook(
    const ExternalMipSolutionQueryOrigin origin) {
  if (!mipsolver.options_mip_->bilevel_root_dual_overlay ||
      !mipsolver.options_mip_->bilevel_root_heuristics)
    return;
  // At the first root LP only after a root LP of at least min_root effort
  // seconds.  The end-of-root call (no incumbent yet) is not gated: it
  // then preempts the no-point fallback (with a point the tree's node 0
  // repeats it anyway).
  //
  // min_root is the root LP above which the root heuristic pass, where its
  // root-LP DVS lane can run (no completion, bilevel_dvs_root_lp on), skips
  // that lane and, with no point in hand, runs the no-point fallback (up
  // to 30 s) early:
  // DvsDriver::dvs_rootlp_lane, 4 x the lane's default 1 s cap.  The
  // two numbers are separate literals and agree at the default only, and
  // at the first root LP the lane reads the root LP's effort without the
  // seed solve's ticks that root_lp_.firstlp_ticks_ includes.  The overlay is
  // limited to 2 % of the root LP's ticks in simplex ticks (its repair
  // 10 %) and runs before the pass: a point it finds is in hand when the
  // lane decides, so the fallback does not run.
  //
  // Where the completion runs, the pass does not change at min_root and
  // the overlay is cost when the completion closes the root anyway; a gate
  // of 20 effort s would avoid that cost (roots of 1-17 effort s:
  // neos-2746589-doon_0_100 +1.1 s, sing326/sing44_0_100 +0.8/+1.0 s).
  // At 4, the gate in force, the 434 set under -r lp-lp keeps every solved tree
  // and moves the root heuristic time both ways: +1 to +2 s on bab2,
  // sing326, sing44_0_100 and neos-934278_0_100, -6 to -10 s on
  // neos-957323_0_100 and neos-631710, -40 s summed over the set.  A root
  // LP that is answered faster (ex9: 37.5 -> 15 effort s with another LP
  // solver) falls below a gate of 20 and then pays the fallback or the
  // completion (12 to 24 s) for a root the overlay closes at once.
  const double min_root = 4.0;
  const size_t n = static_cast<size_t>(mipsolver.numCol());
  // Only a point of an LP that finished: one that did not (time limit,
  // iteration limit, error) leaves an interrupted simplex iterate in
  // firstlpsol / rootlpsol, which violates the presolved rows and bounds
  // outright (s100_0_100, supportcase19_0_100: row violations up to 1.4e5
  // after postsolve).
  if (origin == kExternalMipSolutionQueryOriginRootFirstLp &&
      firstlpsol.size() == n && root_lp_.firstlp_solved_ &&
      root_lp_.firstlp_ticks_ >= min_root * beers::util::det_ticks_per_sec())
    rootLambdaOverlay(firstlpsol, "first");
  else if (origin == kExternalMipSolutionQueryOriginEvaluateRootNode4 &&
           upper_bound == kHighsInf && rootlpsol.size() == n &&
           root_lp_.rootlp_solved_)
    rootLambdaOverlay(rootlpsol, "done");
}

void BranchAndBoundData::rootLambdaOverlay(const std::vector<double>& sol,
                                           const char* origin) {
  if (mipsolver.submip || !lambda_cleanup_->built)
    return;
  if (!mipsolver.model_->bilevel_.hasComplementarityPairs() ||
      getDomain().infeasible())
    return;
  // Universal early exit: the incumbent already closes the root gap.
  if (gapClosed()) return;
  const double t0 = mipsolver.timer_.read();
  const double feastol = mipsolver.options_mip_->mip_feasibility_tolerance;
  for (HighsInt c : integer_cols)
    if (std::fabs(sol[c] - std::round(sol[c])) > feastol) return;
  const double ub0 = upper_bound;
  const char* res = "no-cleanup";
  std::vector<double> overlay(sol);
  // Budget: the cleanup LP may spend clamp_factor = 0.02 x the root LP's
  // own simplex ticks, floored at 2e6 ticks (~0.01 effort
  // seconds), enforced as a tick clamp on its simplex (a clamped solve
  // falls back like an iteration-limit out); the certification repair LP
  // gets 5x that (presolved, ticks exclude the presolve).  Measured
  // unclamped: the cleanup LP of sing326_0_100 / sing44_0_100 ran 11 s
  // (root LP 3.8 s) for nothing.  The cleanups that produced an incumbent
  // on the development instance sets used 0.005% (ex9/ex10_50_50) to 5% of
  // the root LP's ticks (ns1830653_0_100: 39%, dropped), their presolved
  // repairs 4-10% (neos-2746589-doon_0_100: 157%, dropped -- its root
  // closes anyway).  At 0.1 the clamped cleanups on noprim24's huge models
  // (neos-848589_0_100, neos-5114902-kasavu_50_50: 25-27 s each) summed to
  // 95 s for nothing.
  const double clamp_factor = 0.02;
  LambdaCleanupWorker& w = *root_overlay_worker_;
  const double ticks0 = w.ticks();
  const double rticks0 = repair_.ticks_;
  if (clamp_factor > 0.0) {
    w.clamp = true;  // every cleanup solve carries stop_tick as its deadline
    w.tick_budget = std::max(2e6, clamp_factor * root_lp_.firstlp_ticks_);
    w.stop_tick = w.lpEffort() + w.tick_budget;
  }
  if (complementarityFeasible(overlay)) {
    res = "lp-point";
  } else {
    std::vector<double> lc_dual, lc_float;
    const LambdaCleanup::Result r = lambda_cleanup_->run(
        pairModelView(), getDomain(), sol, *root_overlay_worker_, lc_dual,
        &lc_float);
    if (r == LambdaCleanup::Result::kCleaned) {
      const LambdaCleanup& lc = *lambda_cleanup_;
      for (size_t c = 0; c < lc.float_cols.size(); ++c) {
        const HighsInt mc = lc.float_cols[c];
        if (mc >= 0 && mc < (HighsInt)overlay.size() && c < lc_float.size())
          overlay[mc] = lc_float[c];
      }
      res = complementarityFeasible(overlay) ? "overlay" : "gap";
    } else if (r == LambdaCleanup::Result::kInfeasiblePrune) {
      res = "infeasible";
    }
  }
  if (std::strcmp(res, "overlay") == 0 || std::strcmp(res, "lp-point") == 0) {
    // presolved-space objective; addIncumbent re-reads the transformed one
    double obj = 0.0;
    const std::vector<double>& cost = mipsolver.model_->col_cost_;
    for (size_t c = 0; c < cost.size() && c < overlay.size(); ++c)
      obj += cost[c] * overlay[c];
    // the certification repair LP (the overlay satisfies rows only to
    // feastol, so it always needs one) is clamped too: its first cold
    // solve cost 7 s on neos-2746589-doon_0_100 (root LP 1.1 s)
    if (clamp_factor > 0.0)
      repair_.tick_cap_ =
          std::max(2e6, 5.0 * clamp_factor * root_lp_.firstlp_ticks_);
    addIncumbent(overlay, obj, kSolutionSourceBilevelLambdaOverlay);
    repair_.tick_cap_ = kHighsInf;
    if (upper_bound >= ub0) res = std::strcmp(res, "overlay") == 0
                                      ? "overlay-rejected"
                                      : "lp-point-rejected";
  }
  // Heuristics report: the overlay books its LP work nowhere; the row
  // shows it (clean-up and repair ticks) with the clamp as its stop.
  {
    const double ticks = w.ticks() - ticks0 + repair_.ticks_ - rticks0;
    const bool found = std::strncmp(res, "overlay", 7) == 0 ||
                       std::strncmp(res, "lp-point", 8) == 0;
    const bool accepted = upper_bound < ub0;
    counters_.bookHeuristicRun(
        "Root lambda overlay", 'D', false,
        ticks / beers::util::det_ticks_per_sec(),
        mipsolver.timer_.read() - t0, found, accepted,
        upper_bound + mipsolver.model_->offset_,
        clamp_factor > 0.0 && w.ticks() - ticks0 >= w.tick_budget
            ? MipHeuristicTally::kClamp
            : MipHeuristicTally::kOwn,
        heuristicPointInHand(ub0, lower_bound), MipHeuristicTally::kNoAccount);
  }
  if (beers::core::root_primal_log())
    beers::util::log_printf("[root-overlay] origin=%s result=%s ub_before=%.10g "
         "ub_after=%.10g lb=%.10g closed=%d ticks=%.4g rticks=%.4g "
         "root_ticks=%.4g time=%.3f\n",
         origin, res, ub0, upper_bound, lower_bound,
         int(gapClosed()),
         w.ticks() - ticks0, repair_.ticks_ - rticks0, root_lp_.firstlp_ticks_,
         mipsolver.timer_.read() - t0);
}

int HighsPrimalHeuristics::complementarityLns(
    TreeWorker& worker, const std::vector<double>& inc,
    const std::vector<double>& rootlp, int64_t node_limit, double time_budget,
    double unpin_frac) {
  BranchAndBoundData& md = *mipsolver.mipdata_;
  if (worker.getGlobalDomain().infeasible()) return 0;
  const HighsInt num_col = mipsolver.numCol();
  if ((HighsInt)inc.size() != num_col || (HighsInt)rootlp.size() != num_col)
    return 0;
  const HighsInt npairs = md.pairValuation().numPairs();
  if (npairs == 0) return 0;
  const double tol = 1e-6;
  // Pin only when BOTH points decide the pair the same way (exactly one
  // zero side each); a doubly-zero pair in either point is degenerate there
  // and its pin is the usual wrong one (pinning the common zero side there
  // too measured 20/40 vs 35/52 on miss99 at 200 nodes).
  const double t0 = mipsolver.timer_.read();
  const double ub_before = md.upper_bound;
  const double addinc_t0 = md.counters_.addinc_time_, transform_t0 = md.counters_.transform_time_;
  const int64_t transforms0 = md.root_primal_.addinc_transforms_,
                addinc_impr0 = md.counters_.addinc_improving_;

  HighsPseudocost pscost(worker.getPseudocost());
  NodeSearch heur(worker, pscost);
  VariableDomain& localdom = heur.getLocalDomain();
  heur.setHeuristic(true);
  // Publish under CLNS's own letter instead of the generic "H": this dive is
  // a named bilevel lane, and "H" is also every stock heuristic.
  heur.setHeuristicSource(kSolutionSourceBilevelComplRins);

  // zero-side mask of a pair value: bit 0 = dual side zero, bit 1 = primal
  auto zmask = [&](const ComplementarityPairValue& v) {
    int m = 0;
    if (std::fabs(v.dual) <= tol) m |= 1;
    if (std::fabs(v.primal) <= tol) m |= 2;
    return m;
  };
  auto tightens = [&](const DomainChange& c) {
    if (c.isRow)
      return c.boundtype == HighsBoundType::kUpper
                 ? localdom.row_upper_[c.column] > c.boundval + tol
                 : localdom.row_lower_[c.column] < c.boundval - tol;
    return c.boundtype == HighsBoundType::kUpper
               ? localdom.col_upper_[c.column] > c.boundval
               : localdom.col_lower_[c.column] < c.boundval;
  };
  // Candidate pins with a confidence score: the smallest magnitude of the
  // OPPOSITE (nonzero) side over the two points.  A pair whose other side
  // is barely off zero is the likeliest wrong pin.
  struct Pin {
    double score;
    DomainChange chg;
  };
  std::vector<Pin> cand;
  int n_free = 0;
  for (HighsInt i = 0; i < npairs; ++i) {
    const auto va = md.pairValuation().value(i, inc);
    const auto vb = md.pairValuation().value(i, rootlp);
    if (!va.valid || !vb.valid) continue;
    int m = zmask(va);
    const int mb = zmask(vb);
    if (m == 3 || mb == 3) m = 0;
    m &= mb;
    if (m == 0) {
      ++n_free;
      continue;
    }
    const double score = std::min(std::fabs(m == 1 ? vb.primal : vb.dual),
                                  std::fabs(m == 1 ? va.primal : va.dual));
    const DomainChange pin =
        m == 1 ? DomainChange{0.0, va.dual_col, HighsBoundType::kUpper}
        : va.is_row
            ? DomainChange{va.row_boundval, va.row, va.row_boundtype,
                                true}
            : DomainChange{va.col_boundval, va.primal_col,
                                va.col_boundtype};
    cand.push_back({score, pin});
  }
  // most confident first; drop the least confident unpin_frac
  std::stable_sort(cand.begin(), cand.end(), [](const Pin& x, const Pin& y) {
    return x.score > y.score;
  });
  const size_t n_unpin =
      std::min(cand.size(), (size_t)std::ceil(unpin_frac * cand.size()));
  cand.resize(cand.size() - n_unpin);
  n_free += (int)n_unpin;
  int n_pinned = 0, n_skipped = 0;
  for (const Pin& p : cand) {
    if (!tightens(p.chg)) {
      ++n_pinned;
      continue;
    }
    localdom.changeBound(p.chg, VariableDomain::Reason::branching());
    if (!localdom.infeasible()) localdom.propagate();
    if (localdom.infeasible()) {
      localdom.backtrack();
      ++n_skipped;
      continue;
    }
    ++n_pinned;
  }

  LpRelaxation heurlp(worker.getLpRelaxation());
  heurlp.setMipWorker(worker);
  heurlp.setProfiling(mipsolver.profiling_);
  heurlp.setObjectiveLimit(worker.upper_limit);
  heurlp.setAdjustSymmetricBranchingCol(false);
  beers::DefaultNodeRelaxation* heurRelaxation =
      new beers::DefaultNodeRelaxation(heurlp);
  heur.setRelaxation(std::unique_ptr<beers::NodeRelaxation>(heurRelaxation));
  heurlp.changeColBoundsRange(0, num_col - 1, localdom.col_lower_.data(),
                              localdom.col_upper_.data());
  heurlp.flushDomain(localdom);
  localdom.clearChangedCols();
  heur.createNewNode();
  heur.setMinReliable(0);

  // BUDGET.  Under BEERS_DETERMINISTIC (default on) time_budget is in EFFORT
  // seconds: deterministic work -- the search LP's simplex ticks, the
  // certification repair LPs' ticks, and a per-node and per-publish charge
  // scaled by the LP size -- at the calibrated tick rate, so the search (and
  // the point it publishes) is independent of machine load.  The -t deadline
  // is only a wall safety net there.  Otherwise time_budget is wall seconds.
  // Checked between dives, as the wall budget always was.
  //
  // Work model in tick-equivalents (one effort second = det_ticks_per_sec()
  // of them): k_tick * search-LP ticks + k_rtick * repair-LP ticks
  // + k_node * nodes * sqrt(sz) + k_publish * points taken to the original
  // space * sz, with sz = nnz + rows + cols of the search LP.  A point that
  // addIncumbent refuses before that is not charged (its cost:
  // RootPrimalState::addinc_transforms_).
  // The coefficients are a fit of the call wall on the M2 laptop (~150 CLNS
  // calls over 50 instances, least squares on log(predicted/actual)) in
  // which k_publish multiplies the count of all points offered to
  // addIncumbent, refused ones included and a moved one-opt offer counted
  // with its point; the charge applies it to the points taken to the
  // original space.  The figures below describe the fit, not the charge.
  // Rms log error 0.75, i.e. within the ~3x tolerance det_effort.hpp
  // documents.  Per family the median predicted/actual is 0.8 on xuLarge --
  // the family where the budget binds and CLNS earns its root optima -- 1.3
  // on interKP (futile searches that run to the budget) and 1.7 on 2AP05
  // (searches that end exhausted, well inside the budget).  A per-node charge
  // linear in sz fits the whole set slightly better but overcharges xuLarge
  // ~1.5-2x.
  //
  // The search LP and this search's node lambda-cleanup LPs get a tick clamp
  // for what is left, so a single dive cannot overrun the budget: in wall
  // mode, where only the between-dive check exists, one 9-node dive on
  // sing326_50_50 spent 86-90 s (almost all in lambda-cleanup LPs) against
  // a 0.5 s budget.
  const bool det = ::beers::util::det_effort();
  const double tps = ::beers::util::det_ticks_per_sec();
  const double k_tick = 0.77, k_rtick = 0.38, k_node = 825.0, k_publish = 38.0;
  const double lp_size = double(heurlp.numNonzeros() + heurlp.numRows() +
                                heurlp.numCols());
  // The node lambda-cleanup LPs of this search (its relaxation's own
  // LambdaCleanupWorker) are clamped like the node LPs; their usual
  // cost is small and inside the per-node charge, so their ticks are not
  // charged separately -- the clamp is what bounds the pathological case
  // (sing326_50_50: 90 s of cleanup LPs inside one 9-node dive).
  LambdaCleanupWorker& lcw = heurRelaxation->cleanupWorker();
  lcw.clamp = det;
  const double ticks0 = heurlp.effort();
  const double rticks0 = md.repair_.ticks_;
  auto search_ticks = [&]() {
    return heurlp.effort() - ticks0;
  };
  auto effort = [&]() {
    if (!det) return mipsolver.timer_.read() - t0;
    const double work =
        k_tick * search_ticks() + k_rtick * (md.repair_.ticks_ - rticks0) +
        k_node * std::sqrt(lp_size) * double(heur.getLocalNodes()) +
        k_publish * lp_size *
            double(md.root_primal_.addinc_transforms_ - transforms0);
    return work / tps;
  };
  // Only the global wall deadline may truncate deterministic work.
  auto out_of_budget = [&]() {
    return effort() >= time_budget ||
           mipsolver.timer_.read() >= mipsolver.options_mip_->time_limit;
  };
  // In det mode each dive's LPs get a work deadline (set per dive below):
  // a simplex solve stops once heurlp.effort() passes it (kWorkLimit).

  const char* death = "exhausted";
  bool exhausted = false;
  int dives = 0;
  // node count / effort at the last improving publish (-1: none)
  int64_t nodes_pub = -1;
  double eff_pub = -1.0;
  double ub_seen = md.upper_bound;
  int64_t max_dry_nodes = 0;  // most nodes between two improving publishes
  // Dry-node stop: end the rung once this many nodes passed since its
  // start or its last improving publish (a capped run: it ends the ladder).
  // 2AP05 rungs run to the 2000-node limit and publish late (1190-1828
  // nodes) or not at all.
  const int64_t dry_nodes = 100;
  // Publishes go through addIncumbent; clns_active_ suppresses the nested
  // probe pass and the node-cadence user-solution query for the duration.
  const bool active_before = md.root_primal_.clns_active_;
  md.root_primal_.clns_active_ = true;
  while (true) {
    if (out_of_budget()) {
      death = "deadline";
      break;
    }
    int64_t left = node_limit - heur.getLocalNodes();
    if (left <= 0) {
      death = "nodes";
      break;
    }
    {
      const int64_t dry_left =
          std::max<int64_t>(0, nodes_pub) + dry_nodes - heur.getLocalNodes();
      if (dry_left <= 0) {
        death = "dry";
        break;
      }
      left = std::min(left, dry_left);
    }
    ++dives;
    if (det) {  // the dive's LPs may spend what is left, and no more
      const double left_ticks =
          std::max(1.0, (time_budget - effort()) * tps / k_tick);
      heurlp.setWorkDeadline(heurlp.effort() + left_ticks);
      lcw.tick_budget = left_ticks;
      lcw.stop_tick =
          (lcw.lp ? lcw.ticks() - lcw.ticks_retired : 0.0) + left_ticks;
    }
    // dive() takes an ABSOLUTE cumulative node limit (it tests
    // `nnodes >= nodeLim` against the search's running count), not a
    // remaining budget -- TreeSearchDriver converts the same way.
    // Passing the remainder made the limit already true on entry after the
    // first dive, so each call processed a node or two and returned
    // kBranched: the rung's work was unchanged but it was split into ~n/2
    // dive() invocations, each repeating the per-dive setup.
    const NodeSearch::NodeResult r = heur.dive(heur.getLocalNodes() + left);
    if (md.upper_bound < ub_seen) {
      ub_seen = md.upper_bound;
      max_dry_nodes = std::max(max_dry_nodes,
                               heur.getLocalNodes() - std::max<int64_t>(0, nodes_pub));
      nodes_pub = heur.getLocalNodes();
      eff_pub = effort();
    }
    // Universal early exit: the incumbent now closes the root gap by the
    // solver's own criterion (the prune test of evaluateRootLp) -- nothing
    // this search can publish would be taken.
    if (md.gapClosed()) {
      death = "at-bound";
      break;
    }
    if (r == NodeSearch::NodeResult::kOpen) {
      death = "limit";
      break;
    }
    if (r == NodeSearch::NodeResult::kBranched) continue;  // node cap
    if (worker.getGlobalDomain().infeasible()) {
      death = "global-infeasible";
      break;
    }
    if (!heur.backtrack()) {
      exhausted = true;
      break;
    }
  }
  md.root_primal_.clns_active_ = active_before;
  const int64_t nodes = heur.getLocalNodes();
  const int64_t iters = heur.getLocalLpIterations();
  worker.getHeurLpIterations() += iters;
  const double dt = mipsolver.timer_.read() - t0;
  const double eff = effort();
  md.root_primal_.clns_effort_ += eff;
  const bool improved = md.upper_bound < ub_before;
  // Heuristics report: a deadline stop with the budget spent is the
  // ladder's per-call cap, the node limit is its cap too; the dry window,
  // the bound and exhaustion are its own ends.
  {
    MipHeuristicTally::Stop stop = MipHeuristicTally::kOwn;
    if (std::strcmp(death, "deadline") == 0)
      stop = eff >= time_budget ? MipHeuristicTally::kCap
                                : MipHeuristicTally::kDeadline;
    else if (std::strcmp(death, "nodes") == 0)
      stop = MipHeuristicTally::kCap;
    md.counters_.bookHeuristicRun(
        "CLNS", 'N', true, eff, dt, improved, improved,
        md.upper_bound + mipsolver.model_->offset_, stop,
        heuristicPointInHand(ub_before, md.lower_bound),
        MipHeuristicTally::kLedger, -1,
        md.root_primal_.clns_on_n_ ? eff : 0.0);
  }
  // The probe runs once per incumbent improvement while no node has been
  // processed; the nested pass was suppressed above, and the improvement
  // must not arm a fresh probe pass either -- consume the gate.
  if (improved && ub_before < kHighsInf)
    md.compl_probe_.last_upper_limit = md.upper_limit;
  // one line per call with the heuristic's own cost
  if (::beers::core::root_primal_log())
    beers::util::log_printf(
      "[clns] lane=rins result=%s end=%s unpin=%.2f ub_before=%.10g "
      "ub_after=%.10g pairs=%d pinned=%d skipped=%d free=%d nodes=%lld "
      "dives=%d iters=%lld addinc=%lld/%lld t_addinc=%.3f t_cert=%.3f "
      "ticks=%.4g rticks=%.4g size=%.0f eff=%.3f time=%.3f nodes_pub=%lld "
      "eff_pub=%.3f max_dry_nodes=%lld root_eff=%.3f\n",
      improved ? "published" : death, death, unpin_frac, ub_before,
      md.upper_bound, (int)npairs, n_pinned, n_skipped, n_free,
      (long long)nodes, dives, (long long)iters,
      (long long)(md.counters_.addinc_improving_ - addinc_impr0),
      (long long)(md.root_primal_.addinc_transforms_ - transforms0),
      md.counters_.addinc_time_ - addinc_t0, md.counters_.transform_time_ - transform_t0,
      search_ticks(), md.repair_.ticks_ - rticks0, lp_size, eff, dt,
      (long long)nodes_pub, eff_pub, (long long)max_dry_nodes,
      md.root_lp_.firstlp_ticks_ / tps);
  return (improved ? 1 : 0) | (exhausted ? 2 : 0);
}

