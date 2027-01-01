// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Members of BranchAndBoundData written for Beers: external solutions at
// tree nodes (the node query and its deferred replay), the effective
// original bounds published to the external heuristics, and the Beers
// steps of queryExternalSolution (the hook's call point, the published
// relaxation points, the scope of the hook or callback invocation, the hook
// invocation, the certified callback point and the report on a repaired
// point).  The members of HiGHS origin are in
// beers/bnb/BranchAndBoundData.cpp.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <deque>
#include <mutex>
#include <vector>

#include "beers/util/det_effort.hpp"
#include "beers/util/env_flag.hpp"
#include "beers/bnb/HeuristicCandidate.h"
#include "beers/bnb/LambdaCleanup.h"
#include "beers/bnb/MipHeuristicHook.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/presolve/PostsolveStack.h"

using beers::bnb::internalHeuristicCandidate;
using beers::bnb::reportCandidate;

void BranchAndBoundData::possiblyQueryExternalSolutionAtNode(
    const HighsInt depth, const std::vector<double>* node_point,
    const std::vector<double>* own_lp_point) {
  if (user_solutions_.usersol_node_freq_ <= 0) return;
  if (root_primal_.clns_active_) return;  // CLNS search nodes are not tree nodes
  // The callback machinery is main-thread-only (addIncumbent asserts
  // !parallelLockActive()); dive() also runs on parallel workers, so the
  // query never runs there.  A plain user callback is skipped under the
  // lock.  The heuristic hook keeps its node cadence: the cadence counts the
  // evaluated open nodes of all workers, and a worker that hits it defers the
  // point to the main thread's next sync (runDeferredNodeQueries).  With more
  // than one worker every dive runs under the lock, so without this the hook
  // never saw a node point.
  const bool locked = parallelLockActive();
  if (locked && !(mipsolver.callback_->mip_heuristic_hook &&
                  mipsolver.callback_->mip_heuristic_hook->runsEngines()))
    return;
  // Under the lock a heuristic dive (node_point == nullptr) publishes its
  // own LP's column values.  The serial search publishes getLp()'s there:
  // the master LP, which for a RENS/RINS dive on its copy (heurlp) is the
  // point of the node the heuristic started from, not the dive's.  Under
  // the lock getLp() belongs to another thread, so the dive's own point
  // stands in.  The calling worker owns own_lp_point.  A search without
  // one publishes nothing and does not take a cadence slot.
  const std::vector<double>* defer_src =
      locked ? (node_point ? node_point : own_lp_point) : nullptr;
  if (locked && (!defer_src || defer_src->empty())) return;
  if ((user_solutions_.usersol_node_count_.fetch_add(1, std::memory_order_relaxed) + 1) %
          user_solutions_.usersol_node_freq_ !=
      0)
    return;
  if (locked) {
    // Copied before taking the lock: the source is this worker's.
    beers::bnb::UserSolutionState::DeferredNodeQuery q{depth, *defer_src};
    user_solutions_.deferNodeQuery(std::move(q));
    return;
  }
  user_solutions_.usersol_query_depth_ = depth;
  user_solutions_.usersol_node_point_ = node_point;
  queryExternalSolution(mipsolver.solution_objective_,
                        kExternalMipSolutionQueryOriginDive);
  user_solutions_.usersol_query_depth_ = -1;
  user_solutions_.usersol_node_point_ = nullptr;
}

void BranchAndBoundData::runDeferredNodeQueries() {
  assert(!parallelLockActive());
  std::deque<beers::bnb::UserSolutionState::DeferredNodeQuery> pending =
      user_solutions_.takeDeferredNodeQueries();
  if (pending.empty()) return;
  // Newest first: the queue holds at most kMaxDeferredNodeQueries points
  // (the newest; older ones were evicted on arrival), so one sync replays
  // -- postsolve plus hook entry, with every worker waiting -- at most that
  // many, whatever the worker count and the pause interval.  The points may
  // be stale (their nodes branched or pruned since): they are warm starts
  // only, and every candidate is certified at the serial acceptance.  The
  // hook's own gates (cadence over published points, the heuristic
  // ledger's admission, backoff) decide what runs, as at -j 1.
  size_t done = 0;
  for (auto it = pending.rbegin(); it != pending.rend(); ++it, ++done) {
    if (checkLimits()) break;
    user_solutions_.usersol_query_depth_ = it->depth;
    user_solutions_.usersol_node_point_ = &it->point;
    queryExternalSolution(mipsolver.solution_objective_,
                          kExternalMipSolutionQueryOriginDive);
    user_solutions_.usersol_query_depth_ = -1;
    user_solutions_.usersol_node_point_ = nullptr;
  }
  user_solutions_.noteDeferredReplay(done, pending.size() - done);
}

// The presolved model's column boxes, mapped back to ORIGINAL space, for the
// external heuristics (published through the hook's data_out).
//
// VALIDITY -- what "presolve-valid" means for a BACK-MAP.  A box published
// here should hold at every feasible point of the ORIGINAL model, which is a
// stronger claim than "presolve kept an optimal solution".  The boxes are
// feasibility-valid EXCEPT for the known optimality-based reductions listed
// at the end of this comment.  Two kinds of presolve fact qualify:
//   * bound TIGHTENINGS while any complementarity pair is alive: Presolver
//     then blocks every DUAL reduction (dominatedColumns, dualFixing,
//     singletonColStuffing, removeDependentFreeCols, ...: all gated on
//     hasComplementarity()), so each tightening is a feasibility consequence;
//   * FORCED removals: removedFixedCol (the bounds had collapsed) and the
//     substitution / doubleton / slack recoveries, which are equalities.
// NOT valid: a CHOSEN fixing (fixedColAtLower / AtUpper / AtZero), where
// presolve PICKED a value among several feasible ones.  The motivating case:
// a retired pair's mu loses member protection, its only row disappears, and
// the now EMPTY zero-cost column is fixed at its lower bound 0 -- "any value
// works" in the presolved model, but in the original model that mu can be
// positive at a feasible point (sing44_0_100: 12795 mu pins of this kind,
// violated by greedy's gate-accepted duals by up to 3.1e5).  The flag lives
// on the affine map (AffinePrimalMap::Expr::chosen) and contaminates every
// expression composed from a chosen column.  Also chosen: any column whose
// bounds carry an OPTIMALITY-based fixing that the postsolve stack records
// (markOptimalityFix -- the C5 redundancy release's lambda := 0, which would
// otherwise leave via removedFixedCol and look forced).  (The SD template
// remap may use chosen constants: it works in PRESOLVED space, whose feasible
// set already contains the choice.)
//
// KNOWN EXCEPTIONS, still published: bounds PROPAGATED from an
// optimality-based fixing (the fixing itself is tracked, its consequences
// are not), including those from parallel-column dominance fixings of
// non-members, and implied-integer rounding after convertImpliedInteger.
// Harmless for correctness -- every heuristic candidate is re-certified
// against orig_model_ -- but they can cost a heuristic a point.
//
// The boxes are computed ONCE, from the first presolve, and published only
// while pairs are alive (call site): a restart's presolve sees cutoff-driven
// fixings (the incumbent bound), which are optimality-conditional, so the
// boxes are deliberately NOT refreshed there.
//
// Per original column j, from the affine postsolve map
// (PostsolveStack::buildAffinePrimalMap, x_orig = c + sum a_k w_k):
//   forced removal (no linear part)  -> [c, c]
//   identity / linear transform / multi-column affine recovery
//                                    -> interval of c + a'w over the presolved
//                                       column boxes
//   chosen (or composed from chosen), poisoned recovery (ForcingColumn /
//   DuplicateColumn) or no entry     -> the original bound
// always intersected with the original bounds, so never looser.  A crossed
// intersection (numerical) keeps the original bounds for that column.
void BranchAndBoundData::computeEffectiveOrigBounds() {
  user_solutions_.eff_orig_bounds_computed_ = true;
  user_solutions_.eff_orig_col_lower_.clear();
  user_solutions_.eff_orig_col_upper_.clear();
  const HighsLp& orig = *mipsolver.orig_model_;
  const HighsLp& pres = *mipsolver.model_;
  if (!pres.bilevel_.hasComplementarityPairs()) return;
  const HighsInt n = orig.num_col_;
  const double t_start = mipsolver.timer_.read();
  std::vector<double> lo = orig.col_lower_, hi = orig.col_upper_;
  std::vector<HighsInt> cols(n);
  for (HighsInt j = 0; j < n; ++j) cols[j] = j;
  HighsInt n_chosen = 0, n_const_forced = 0, n_const_lower = 0,
           n_const_upper = 0, n_const_zero = 0, n_const_comp_forced = 0,
           n_const_comp_chosen = 0;
  presolve::PostsolveStack::AffinePrimalMap amap;
  if (!postSolveStack.buildAffinePrimalMap(cols, amap)) return;
  for (const auto& kv : amap.expr) {
    const HighsInt j = kv.first;
    const auto& e = kv.second;
    if (j < 0 || j >= n || e.poisoned) continue;
    if (e.lin.empty()) {
      // census of the constant recoveries, by record kind (diagnostic)
      if (e.fix_type == (int)HighsBasisStatus::kNonbasic) ++n_const_forced;
      else if (e.fix_type == (int)HighsBasisStatus::kLower) ++n_const_lower;
      else if (e.fix_type == (int)HighsBasisStatus::kUpper) ++n_const_upper;
      else if (e.fix_type == (int)HighsBasisStatus::kZero) ++n_const_zero;
      else if (e.chosen) ++n_const_comp_chosen;
      else ++n_const_comp_forced;
    }
    if (e.chosen) {
      ++n_chosen;
      continue;  // a CHOSEN value is not a bound of the original model
    }
    double l = e.constant, u = e.constant;
    for (const auto& t : e.lin) {
      const HighsInt k = t.first;
      const double a = t.second;
      if (k < 0 || k >= pres.num_col_ || a == 0.0) continue;
      const double wl = pres.col_lower_[k], wu = pres.col_upper_[k];
      if (a > 0) {
        l = (l <= -kHighsInf || wl <= -kHighsInf) ? -kHighsInf : l + a * wl;
        u = (u >= kHighsInf || wu >= kHighsInf) ? kHighsInf : u + a * wu;
      } else {
        l = (l <= -kHighsInf || wu >= kHighsInf) ? -kHighsInf : l + a * wu;
        u = (u >= kHighsInf || wl <= -kHighsInf) ? kHighsInf : u + a * wl;
      }
    }
    const double nl = std::max(l, lo[j]);
    const double nu = std::min(u, hi[j]);
    if (nl > nu + mipsolver.options_mip_->primal_feasibility_tolerance)
      continue;  // numerically crossed: keep the original box
    lo[j] = std::min(nl, nu);
    hi[j] = nu;
  }
  user_solutions_.eff_orig_col_lower_ = std::move(lo);
  user_solutions_.eff_orig_col_upper_ = std::move(hi);
  if (beers::util::beers_verbose() ||
      beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "[eff-bounds] effective boxes for %d original columns "
                 "(%.2fs); constant recoveries: removedFixedCol %d, "
                 "fixedColAtLower %d, AtUpper %d, AtZero %d, composed forced "
                 "%d, composed chosen %d; %d chosen expression(s) skipped\n",
                 (int)n, mipsolver.timer_.read() - t_start,
                 (int)n_const_forced, (int)n_const_lower,
                 (int)n_const_upper, (int)n_const_zero,
                 (int)n_const_comp_forced, (int)n_const_comp_chosen,
                 (int)n_chosen);
}

// The heuristic hook's call point for a query origin: the seed-publishing
// origins map onto the hook's call points (true); at every other origin the
// hook is not invoked (false, call_point unused).
bool BranchAndBoundData::heuristicHookCallPoint(
    const ExternalMipSolutionQueryOrigin external_solution_query_origin,
    MipHeuristicCallPoint& call_point) {
  bool is_hook_point = true;
  switch (external_solution_query_origin) {
    case kExternalMipSolutionQueryOriginRootFirstLp:
      call_point = MipHeuristicCallPoint::kFirstRootLp;
      break;
    case kExternalMipSolutionQueryOriginRootSepaRound:
      call_point = MipHeuristicCallPoint::kRootSepaRound;
      break;
    case kExternalMipSolutionQueryOriginEvaluateRootNode4:
      call_point = MipHeuristicCallPoint::kRootDone;
      break;
    case kExternalMipSolutionQueryOriginDive:
      call_point = MipHeuristicCallPoint::kNode;
      break;
    case kExternalMipSolutionQueryOriginRelaxationPoint:
      call_point = MipHeuristicCallPoint::kRelaxationPoint;
      break;
    default:
      is_hook_point = false;
      call_point = MipHeuristicCallPoint::kRootDone;  // unused
      break;
  }
  return is_hook_point;
}

// queryExternalSolution's publication of the query's node depth and of the
// LP relaxation points for the origin in the callback's output data.
void BranchAndBoundData::publishRelaxationPoints(
    const ExternalMipSolutionQueryOrigin external_solution_query_origin) {
  HighsCallback* callback = mipsolver.callback_;
  callback->data_out.mip_node_depth =
      external_solution_query_origin == kExternalMipSolutionQueryOriginDive
          ? user_solutions_.usersol_query_depth_
          : 0;
  // Publish an LP relaxation point, postsolved to the original model
  // space, so an external heuristic can warm-start from it: the PLAIN
  // root LP optimum at the first-root-LP call point, the current LP
  // point at each incumbent-less root separation round, the
  // cut-strengthened root point at the end-of-root origin, and -- with
  // the node query frequency K > 0 -- the node LP point at every K-th
  // evaluated open node (the Dive origin, fired from NodeSearch::dive).
  // undoPrimal replays the whole reduction stack, so the per-node
  // publishing stays off unless requested.
  callback->data_out.mip_solution.clear();
  callback->data_out.mip_solution_alt.clear();
  const std::vector<double>* publish_src = nullptr;
  const std::vector<double>* publish_alt_src = nullptr;
  const bool publish_alt_seed =
      external_solution_query_origin ==
          kExternalMipSolutionQueryOriginEvaluateRootNode4 ||
      external_solution_query_origin ==
          kExternalMipSolutionQueryOriginRootFirstLp;
  if (external_solution_query_origin ==
          kExternalMipSolutionQueryOriginRootFirstLp &&
      firstlpsol.size() == static_cast<size_t>(mipsolver.numCol())) {
    // A seed from an LP that did not finish is an interrupted simplex
    // iterate, not a relaxation point (see root_lp_.firstlp_solved_): run the
    // heuristics without a seed instead.
    if (root_lp_.firstlp_solved_) publish_src = &firstlpsol;
  } else if (external_solution_query_origin ==
                 kExternalMipSolutionQueryOriginEvaluateRootNode4 &&
             rootlpsol.size() == static_cast<size_t>(mipsolver.numCol())) {
    if (root_lp_.rootlp_solved_) publish_src = &rootlpsol;
  } else if (external_solution_query_origin ==
                 kExternalMipSolutionQueryOriginDive ||
             external_solution_query_origin ==
                 kExternalMipSolutionQueryOriginRootSepaRound) {
    // node cadence already applied by possiblyQueryExternalSolutionAtNode;
    // the root separation round publishes the round's re-solved LP point
    const std::vector<double>& lpsol =
        user_solutions_.usersol_node_point_ ? *user_solutions_.usersol_node_point_ : getLp().colValues();
    if (lpsol.size() == static_cast<size_t>(mipsolver.numCol()))
      publish_src = &lpsol;
  } else if (external_solution_query_origin ==
                 kExternalMipSolutionQueryOriginRelaxationPoint &&
             relaxation_point_.point.size() ==
                 static_cast<size_t>(mipsolver.numCol())) {
    publish_src = &relaxation_point_.point;
  }
  if (publish_alt_seed && publish_src) {
    // Second root point: the optimum of the plain LP (the presolved model
    // without the SD rows), in the same column space.  A weaker bound, but
    // a point that does not depend on which optimal vertex the root LP
    // returned, and the point (not the bound) is what the root heuristics
    // warm-start from.  Published alongside, never instead of, the
    // primary root point; the bilevel side runs its seed-dependent
    // producers from both and keeps the better OBJECTIVE.
    publish_alt_src =
        sd_root_.sd_plain_lp_sol.size() == static_cast<size_t>(mipsolver.numCol())
            ? &sd_root_.sd_plain_lp_sol
            : nullptr;
  }
  if (publish_src) {
    HighsSolution publish_solution;
    publish_solution.col_value = *publish_src;
    publish_solution.value_valid = true;
    postSolveStack.undoPrimal(*mipsolver.options_mip_, publish_solution);
    callback->data_out.mip_solution = std::move(publish_solution.col_value);
  }
  if (publish_alt_src && !callback->data_out.mip_solution.empty()) {
    HighsSolution alt_solution;
    alt_solution.col_value = *publish_alt_src;
    alt_solution.value_valid = true;
    postSolveStack.undoPrimal(*mipsolver.options_mip_, alt_solution);
    // Only publish a point that actually DIFFERS: an identical vector
    // would buy a duplicate heuristic pass and nothing else.  Compared
    // in the published (original) space at the MIP feasibility
    // tolerance, against the primary point only, so the test is
    // deterministic.
    const double tol = mipsolver.options_mip_->mip_feasibility_tolerance;
    bool differs = alt_solution.col_value.size() !=
                   callback->data_out.mip_solution.size();
    for (size_t i = 0; !differs && i < alt_solution.col_value.size(); ++i)
      differs = std::fabs(alt_solution.col_value[i] -
                          callback->data_out.mip_solution[i]) > tol;
    if (differs)
      callback->data_out.mip_solution_alt = std::move(alt_solution.col_value);
  }
}

// queryExternalSolution's invocation of the heuristic hook at call_point,
// with the effective original-column boxes and the solve's work W
// published to it.
void BranchAndBoundData::runHeuristicHook(
    const MipHeuristicCallPoint call_point) {
  HighsCallback* callback = mipsolver.callback_;
  // Effective original-column boxes (computeEffectiveOrigBounds):
  // computed once, at the first hook call of the solve (normally
  // kFirstRootLp) and only from the FIRST presolve -- never after a
  // restart, whose presolve has seen cutoff-driven fixings.  Published
  // only while the solving model still carries complementarity pairs:
  // once the last pair is gone, dual reductions are open again and the
  // boxes are no longer feasibility-valid for what follows.
  if (!user_solutions_.eff_orig_bounds_computed_) {
    if (numRestarts == 0)
      computeEffectiveOrigBounds();
    else
      user_solutions_.eff_orig_bounds_computed_ = true;  // too late: publish nothing
  }
  const bool pairs_alive =
      mipsolver.model_->bilevel_.hasComplementarityPairs();
  const bool publish_eff =
      pairs_alive && !user_solutions_.eff_orig_col_lower_.empty() &&
      user_solutions_.eff_orig_col_lower_.size() ==
          static_cast<size_t>(mipsolver.orig_model_->num_col_);
  callback->data_out.effective_col_lower =
      publish_eff ? &user_solutions_.eff_orig_col_lower_ : nullptr;
  callback->data_out.effective_col_upper =
      publish_eff ? &user_solutions_.eff_orig_col_upper_ : nullptr;
  // The heuristic ledger's reference: W, in effort seconds.
  callback->mip_heuristic_hook->noteSolveWork(
      solveWork().total() / beers::util::det_ticks_per_sec());
  callback->mip_heuristic_hook->noteGapTolerances(gapTolerances());
  callback->mip_heuristic_hook->runHeuristics(
      call_point, callback->data_out, callback->data_in);
  callback->data_out.effective_col_lower = nullptr;
  callback->data_out.effective_col_upper = nullptr;
}

// queryExternalSolution's report on a certified point whose duals the
// certification re-derived: added is the incumbent gate's verdict,
// repair_residual the stationarity residual of the re-derived duals.
// A user-submitted repair reports whether the incumbent gate took it,
// with the objective in the original space, as the rejection in
// certifyUserSolution prints it.  For built-in heuristic candidates
// that detail is verbose-only; the tree table already shows the
// source of accepted incumbents.
void BranchAndBoundData::reportUserSolutionRepair(const bool added,
                                                  const double repair_residual) {
  if (user_solutions_.user_solution_cert_.repaired) {
    if (added) {
      ++lambda_cleanup_->repair_accepted_;
      if (reportCandidate(mipsolver)) {
        highsLogUser(mipsolver.options_mip_->log_options,
                     HighsLogType::kInfo,
                     "%s with objective %g accepted "
                     "after re-deriving its duals at the fixed primal point "
                     "(stationarity residual %.4g)\n",
                     internalHeuristicCandidate(mipsolver)
                         ? "Heuristic candidate" : "User-supplied solution",
                     user_solutions_.user_solution_cert_.objective, repair_residual);
      }
    } else if (reportCandidate(mipsolver)) {
      highsLogUser(mipsolver.options_mip_->log_options,
                   HighsLogType::kWarning,
                   "%s with objective %g had its duals "
                   "re-derived (stationarity residual %.4g) but was not "
                   "taken by the incumbent gate (not improving, or its "
                   "complementarity re-check failed)\n",
                   internalHeuristicCandidate(mipsolver)
                       ? "Heuristic candidate" : "User-supplied solution",
                   user_solutions_.user_solution_cert_.objective, repair_residual);
    }
  }
}

namespace beers {
namespace bnb {

// Let the callback ask for the real verdict on a candidate while it can
// still act on it (HighsCallbackInput::trySolution): without that, one
// candidate that this handler goes on to reject consumes the single
// injection and every better candidate behind it is lost.  Installed after
// the callback input's reset, taken down again as soon as the callback
// returns, so no other callback type can reach it.
//
// The destructor takes the certifier down again, and charges the elapsed
// time, even if the invocation leaves by exception.  The bilevel hook
// adapter catches its own heuristics, but callbackAction runs arbitrary
// EXTERNAL user code with no catch anywhere between here and the search.  A
// leaked certifier pointer would stay armed for every later callback of any
// type, and the uncharged time would silently un-account the heuristics in
// the solving report.  Scoped tightly around the invocation so the charging
// boundary is exactly the invocation: the certification/addIncumbent tail
// of queryExternalSolution is outside it.
//
// The callback wall time is split by origin so the solving report can
// charge the root heuristics (root call points) separately from the
// node-level heuristics (Dive origin, fired every K-th open node): one
// counter for both would book node heuristic work as root work -- see the
// solving-report accounting in BranchAndBound::cleanupSolve.
UserSolutionCallbackScope::UserSolutionCallbackScope(BranchAndBoundData& data,
                                                     HighsCallback* callback,
                                                     int origin)
    : data_(data), callback_(callback), origin_(origin) {
  callback_->data_in.user_solution_certifier =
      &BranchAndBoundData::userSolutionCertifierCallback;
  callback_->data_in.user_solution_certifier_data = &data_;
  data_.user_solutions_.user_solution_cert_.valid = false;
  t0_ = data_.mipsolver.timer_.read();
}

UserSolutionCallbackScope::~UserSolutionCallbackScope() {
  const double dt = data_.mipsolver.timer_.read() - t0_;
  callback_->data_in.user_solution_certifier = nullptr;
  callback_->data_in.user_solution_certifier_data = nullptr;
  data_.counters_.user_solution_cb_time_ += dt;
  if (origin_ == kExternalMipSolutionQueryOriginDive)
    data_.counters_.user_solution_cb_node_time_ += dt;
}

}  // namespace bnb
}  // namespace beers

// queryExternalSolution's incumbent from the point the callback armed:
// false when the certification rejects it, else its objective in the
// current model, the stationarity residual of re-derived duals and its
// solution source (the tree-table letter of a user bilevel heuristic set
// on the way).  The certified point is user_solution_cert_.reduced.
bool BranchAndBoundData::certifyCallbackSolution(
    beers::bnb::CallbackIncumbent& incumbent) {
  HighsCallback* callback = mipsolver.callback_;
  // The armed point still has to be certified -- but if the callback
  // already certified this very point through trySolution, the cached
  // verdict answers for it and the repair LP is not solved twice.
  if (!certifyUserSolution(callback->data_in.user_solution)) return false;
  // The certified objective is in the original space; the incumbent's
  // objective is in the current (presolved) model, without its offset.
  incumbent.objective = double(HighsInt(mipsolver.orig_model_->sense_)) *
                            user_solutions_.user_solution_cert_.objective -
                        mipsolver.model_->offset_;
  incumbent.repair_residual =
      user_solutions_.user_solution_cert_.repair_residual;
  // The lane the callback named, or the generic user-solution source
  // when it named none (every non-bilevel callback, and any bilevel lane
  // that has no letter of its own).
  const int user_src = callback->data_in.user_solution_source;
  incumbent.source =
      (user_src > kSolutionSourceNone && user_src < kSolutionSourceCount)
          ? user_src
          : int(kSolutionSourceUserSolution);
  // A user bilevel heuristic names its own tree-table letter.
  if (incumbent.source == kSolutionSourceBilevelUser)
    display_.user_source_letter_ = callback->data_in.user_solution_letter
                                       ? callback->data_in.user_solution_letter
                                       : 'E';
  return true;
}
