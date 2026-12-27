// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT
//
// Portions derived from HiGHS 1.15.1 highs/mip/HighsMipSolverData.cpp; modified for Beers.
// HiGHS: Copyright (c) 2026 HiGHS. Available under the MIT License;
// see third_party/highs/LICENSE.txt.
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of BranchAndBoundData written for Beers: the user-solution
// certifier, and the certification repair LP (beers/bnb/RepairLp.h).  The
// members of HiGHS origin are in beers/bnb/BranchAndBoundData.cpp.
#include <algorithm>
#include <memory>
#include <vector>

#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "beers/bnb/HeuristicCandidate.h"
#include "beers/bnb/LambdaCleanup.h"
#include "beers/bnb/RepairLp.h"
#include "lp_data/HighsLpUtils.h"
#include "beers/bnb/BranchAndBoundData.h"

using namespace beers::bnb;

UserSolutionState::UserSolutionState()
    : user_solution_cleanup_worker_(new LambdaCleanupWorker()) {}
UserSolutionState::~UserSolutionState() = default;

bool BranchAndBoundData::userSolutionCertifierCallback(
    void* mipdata, const std::vector<double>& sol) {
  BranchAndBoundData& md = *static_cast<BranchAndBoundData*>(mipdata);
  // The certification's deterministic cost -- the dual-repair LP's simplex
  // ticks -- reported back to the caller (HighsCallbackInput::
  // user_solution_cert_ticks), so it can budget certifications in work
  // rather than wall time.
  const double ticks0 = md.user_solutions_.user_solution_cleanup_worker_->ticks();
  const bool ok = md.certifyUserSolution(sol);
  if (md.mipsolver.callback_)
    md.mipsolver.callback_->data_in.user_solution_cert_ticks +=
        md.user_solutions_.user_solution_cleanup_worker_->ticks() - ticks0;
  return ok;
}

// The acceptance gate for a candidate user solution, as a question that can be
// asked before the injection is spent.  Everything that decides whether a
// point can become an incumbent lives here -- the original-space feasibility
// check and, for a point whose DUAL block is the only thing wrong with it, the
// re-derivation that rescues it -- so a caller with several candidates can put
// each one to the real gate and move on to the next when the answer is no.
// The incumbent gate (addIncumbent) is deliberately NOT part of it: it mutates
// the search, and a certified point that it declines for not improving cannot
// be beaten by anything behind it anyway.
bool BranchAndBoundData::certifyUserSolution(
    const std::vector<double>& user_solution) {
  // A point is certified column by column against the original model, so
  // one of another width cannot be read at all: decline it.  (A point
  // written for a model without some of this model's columns is the
  // typical case.)
  if (user_solution.size() !=
      static_cast<size_t>(mipsolver.orig_model_->num_col_)) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kWarning,
                 "User solution has %d entries, the model has %d columns: "
                 "ignored\n",
                 int(user_solution.size()),
                 int(mipsolver.orig_model_->num_col_));
    return false;
  }
  // Same point as last time: reuse the verdict rather than re-solving the
  // repair LP (see UserSolutionCertification).
  if (user_solutions_.user_solution_cert_.valid && user_solutions_.user_solution_cert_.point == user_solution)
    return user_solutions_.user_solution_cert_.accepted;
  user_solutions_.user_solution_cert_.valid = true;
  user_solutions_.user_solution_cert_.point = user_solution;
  user_solutions_.user_solution_cert_.accepted = false;
  user_solutions_.user_solution_cert_.repaired = false;
  user_solutions_.user_solution_cert_.repair_residual = kHighsInf;
  user_solutions_.user_solution_cert_.reduced.clear();
  user_solutions_.user_solution_cert_.objective = 0;

  // Objective is assumed to be original_offset +
  // (original_c)^T(original_x), but MIP solver bounds are based on the
  // reduced objective (reduced_c)^T(reduced_x)
  //
  // Now, original_sense*[reduced_offset + (reduced_c)^T(reduced_x)] is an
  // objective in the original space, so
  //
  // f0 + c0^Tx0 = s*(f1 + c1^Tx1)
  //
  // where 0 => original; 1 => reduced
  //
  // This allows the reduced objective value to be deduced as
  //
  // c1^Tx1 = s*(f0 + c0^Tx0) - f1
  //
  // (reduced_c)^T(reduced_x) = original_sense*[original_offset +
  // (original_c)^T(original_x) - reduced_offset]
  double bound_violation_ = 0;
  double row_violation_ = 0;
  double integrality_violation_ = 0;
  double complementarity_violation_ = 0;
  HighsCDouble user_solution_quad_objective_value = 0;
  const bool feasible = mipsolver.solutionFeasible(
      mipsolver.orig_model_, user_solution, nullptr, bound_violation_,
      row_violation_, integrality_violation_, complementarity_violation_,
      user_solution_quad_objective_value);
  double user_solution_objective_value =
      double(user_solution_quad_objective_value);
  std::vector<double> reduced_user_solution =
      postSolveStack.getReducedPrimalSolution(user_solution);
  // Set when the dual re-derivation below produced a candidate that
  // passes the SAME gate that rejected the original, so the outcome can
  // be reported once, after addIncumbent has had its say.
  bool repaired = false;
  double repair_residual = kHighsInf;
  // Why the repair did not save the candidate, for the discard report.
  const char* repair_note = "";
  if (!feasible) {
    // The candidate's DUALS came from a model that is not this one: a
    // heuristic that solves the follower independently returns whichever
    // optimal dual basis its own LP landed on, which need not respect the
    // KKT model's dual-side presolve pins (dead rows, released bounds,
    // duality-fixed sides, elastic lambda pins, dominated bounds).  Its
    // PRIMAL part is usually fine -- often the optimum.  So do not throw
    // the candidate away: re-derive the duals at this fixed (x, y) and
    // re-certify.  See LambdaCleanup::repairAtFixedPrimal.
    // Re-deriving duals can only fix violations in the DUAL block -- bound
    // violations on pinned duals, stationarity rows, complementarity.  An
    // INTEGRALITY violation is on an integer, hence primal, column and is
    // out of reach, so do not pay for the LP there.
    //
    // The tolerance is read from mipsolver.options_mip_ rather than
    // mipdata's feastol mirror, because it is the CERTIFICATION gate's
    // tolerance that has to govern here -- the same one
    // repairAtFixedPrimal builds its fixings and its residual test
    // against (see the contract in LambdaCleanup.h).
    const double certtol = mipsolver.options_mip_->mip_feasibility_tolerance;
    // Provisional: the reasons it could not even be attempted.  If it does
    // run, the note is replaced by what the LP actually said, so an
    // iteration-limit-out is never reported as a proof about the point.
    const bool repair_on =
        mipsolver.options_mip_->bilevel_user_solution_dual_repair;
    repair_note = !repair_on ? "disabled"
                  : !lambda_cleanup_->built
                      ? lambda_cleanup_->notBuiltReason()
                  : integrality_violation_ > certtol
                      ? "integrality violation is out of its reach"
                      : "not attempted";
    if (repair_on && lambda_cleanup_->built &&
        integrality_violation_ <= certtol) {
      // A separate vector: repairAtFixedPrimal reads `sol` while it
      // builds the LP and writes the result at the end, so the two must
      // not alias, and a failed repair must leave the candidate's own
      // values intact for the report below.
      std::vector<double> repaired_reduced = reduced_user_solution;
      const bool lp_ok = lambda_cleanup_->repairAtFixedPrimal(
          pairModelView(), reduced_user_solution,
          *user_solutions_.user_solution_cleanup_worker_, repaired_reduced,
          repair_residual);
      // Report what the LP ACTUALLY said.  An infinite residual covers
      // three different outcomes -- the iteration limit (no verdict), a
      // proven-infeasible column system (this point has no KKT completion at
      // all) and a setup failure -- and calling all three "no verdict" both
      // hides a real proof and lets an iteration-limit-out read as one.
      repair_note = lambda_cleanup_->repairNote();
      if (lp_ok) {
        // Re-certify in the ORIGINAL space, with the same function and
        // the same tolerance that rejected the candidate a few lines up.
        // The auxiliary LP measures the closure rows in the REDUCED
        // space; postsolve reconstructs eliminated rows and columns from
        // them, so a reduced-space residual is a proxy, not the verdict.
        // Running the real gate costs one postsolve on a path that only
        // fires for an already-rejected candidate, and it makes the
        // contract exact: the repair is accepted only if the repaired
        // point passes the identical test the original failed.
        HighsSolution repaired_solution;
        repaired_solution.col_value = repaired_reduced;
        repaired_solution.value_valid = true;
        postSolveStack.undoPrimal(*mipsolver.options_mip_, repaired_solution);
        calculateRowValuesQuad(*mipsolver.orig_model_, repaired_solution);
        double repaired_bound_violation = 0;
        double repaired_row_violation = 0;
        double repaired_integrality_violation = 0;
        double repaired_complementarity_violation = 0;
        HighsCDouble repaired_quad_objective_value = 0;
        if (mipsolver.solutionFeasible(
                mipsolver.orig_model_, repaired_solution.col_value,
                &repaired_solution.row_value, repaired_bound_violation,
                repaired_row_violation, repaired_integrality_violation,
                repaired_complementarity_violation,
                repaired_quad_objective_value)) {
          repaired = true;
          reduced_user_solution = std::move(repaired_reduced);
          user_solutions_.user_solution_cert_.repaired_point =
              std::move(repaired_solution.col_value);
          // The re-derived duals are a different point, so its objective
          // is re-read rather than inherited (dual columns are cost-free
          // in the presolved model, but postsolve can reconstruct
          // eliminated columns -- with their original cost -- from them).
          user_solution_objective_value = double(repaired_quad_objective_value);
        } else {
          // Reported below with the ORIGINAL violations; the repaired
          // point is dropped rather than handed on, so a still-infeasible
          // repair can never be stored as the reported solution.
          if (reportCandidate(mipsolver)) {
            highsLogUser(mipsolver.options_mip_->log_options,
                         HighsLogType::kWarning,
                         "%s: re-derived duals (stationarity "
                         "residual %.4g) still violate the original model: bound "
                         "= %.4g; row = %.4g; complementarity = %.4g\n",
                         internalHeuristicCandidate(mipsolver)
                             ? "Heuristic candidate" : "User-supplied solution",
                         repair_residual, repaired_bound_violation,
                         repaired_row_violation,
                         repaired_complementarity_violation);
          }
        }
      }
    }
    if (!repaired) {
      if (reportCandidate(mipsolver)) {
        highsLogUser(mipsolver.options_mip_->log_options,
                     HighsLogType::kWarning,
                     "%s with objective %g has "
                     "violations: bound = %.4g; integrality = %.4g; row = "
                     "%.4g; complementarity = %.4g (dual re-derivation: "
                     "%s)\n",
                     internalHeuristicCandidate(mipsolver)
                         ? "Heuristic candidate" : "User-supplied solution",
                     user_solution_objective_value, bound_violation_,
                     integrality_violation_, row_violation_,
                     complementarity_violation_, repair_note);
      }
      return false;
    }
  }
  user_solutions_.user_solution_cert_.accepted = true;
  user_solutions_.user_solution_cert_.reduced = std::move(reduced_user_solution);
  user_solutions_.user_solution_cert_.objective = user_solution_objective_value;
  user_solutions_.user_solution_cert_.repaired = repaired;
  user_solutions_.user_solution_cert_.repair_residual = repair_residual;
  return true;
}

// The certification repair of transformNewIntegerFeasibleSolution for a
// candidate that fails the original-space check: solution's integer columns
// fixed at their rounded values and one side of every complementarity pair
// pinned, the rest re-solved as an LP (repair_).  repair_tick_cap bounds
// the repair's simplex ticks (kHighsInf: none).  True when the LP returns a
// primal feasible point, which then replaces solution (pinned columns
// snapped to their pin value); the caller checks it again.  With -V, trace
// receives the repair's line.
bool BranchAndBoundData::runCertificationRepair(HighsSolution& solution,
                                                const double repair_tick_cap,
                                                char* trace,
                                                const size_t trace_size) {
  const HighsLp& orig_lp = *mipsolver.orig_model_;
  // The repair LP is orig_model_ as a pure LP (see newRepairLp) with
  // these bounds: orig_model_'s, tightened below.
  std::vector<double> col_lower = orig_lp.col_lower_;
  std::vector<double> col_upper = orig_lp.col_upper_;
  std::vector<double> row_lower = orig_lp.row_lower_;
  std::vector<double> row_upper = orig_lp.row_upper_;
  // Fix one side of each complementarity pair to zero in the repair LP,
  // rather than just clearing the pairs and letting the LP land wherever
  // it likes: clearing them (below) means nothing thereafter enforces
  // complementarity, so the repair could easily "succeed" with a point
  // that solutionFeasible then rejects anyway. Which side to pin is a
  // choice -- fixing either one to zero is sufficient for min(|a|,|b|)=0
  // -- so pick the side already closer to zero in the raw candidate, as
  // that is the side a consistent B&B branching decision would have
  // pinned. If that choice is incompatible with the integer fixing
  // below, the repair LP simply comes back infeasible and the original
  // (still-violating) solution falls through to be rejected as before.
  // A column fixed to [0,0] below is enforced only up to the LP's own
  // primal feasibility tolerance, so the repair LP can come back with e.g.
  // 3.8e-6 instead of exactly 0 -- close enough for the LP, but potentially
  // outside mip_feasibility_tolerance and so still rejected by
  // solutionFeasible. Since we deliberately fixed the column's bounds, its
  // true intended value is exactly 0; snap it after the solve (below)
  // instead of leaving that residual in.
  // (col, pin value) so the post-solve snap restores the intended value:
  // 0 for a dual victim or a lower-side primal at its zero bound, the
  // pair's reference bound for a bound-aware primal victim.
  std::vector<std::pair<HighsInt, double>> complementarity_zero_cols;
  for (const auto& pair : mipsolver.orig_model_->bilevel_.pairs) {
    if (pair.first < 0 || pair.first >= orig_lp.num_col_ ||
        pair.second < 0 || pair.second >= orig_lp.num_col_)
      continue;
    // compare RESIDUALS: the s side's distance from its reference bound
    // against the dual's distance from zero
    const double s_resid = complPairResidual(pair.at_upper, pair.bound_val,
                                             solution.col_value[pair.first]);
    HighsInt victim;
    double pin;
    if (std::fabs(s_resid) <= std::fabs(solution.col_value[pair.second])) {
      victim = pair.first;
      pin = pair.bound_val;
    } else {
      victim = pair.second;
      pin = 0.0;
    }
    col_lower[victim] = std::max(col_lower[victim], pin);
    col_upper[victim] = std::min(col_upper[victim], pin);
    complementarity_zero_cols.push_back({victim, pin});
  }
  for (const auto& pair : mipsolver.orig_model_->bilevel_.row_pairs) {
    const HighsInt row = pair.first;
    const HighsInt col = pair.second;
    if (row < 0 || row >= orig_lp.num_row_ || col < 0 ||
        col >= orig_lp.num_col_)
      continue;
    // Residual from the pair's stored reference bound (this loop runs in
    // the ORIGINAL model space, where the registration snapshot is
    // authoritative) -- no bound-structure/nearest-side reconstruction.
    const double a = solution.row_value[row];
    const double rowResid =
        complPairResidual(pair.at_upper, pair.bound_val, a);
    if (std::fabs(rowResid) <= std::fabs(solution.col_value[col])) {
      // Force the row active at the pair's reference bound.  Unlike a
      // fixed column, there is no single value to snap after the solve --
      // the row bound only constrains a combination of columns -- so this
      // side's residual is whatever the LP's own tolerance leaves it at;
      // if that's still too much, solutionFeasible correctly rejects the
      // repair rather than accepting a fabricated pass.
      if (pair.at_upper)
        row_lower[row] = pair.bound_val;
      else
        row_upper[row] = pair.bound_val;
    } else {
      col_lower[col] = std::max(col_lower[col], 0.0);
      col_upper[col] = std::min(col_upper[col], 0.0);
      complementarity_zero_cols.push_back({col, 0.0});
    }
  }
  for (HighsInt i = 0; i != mipsolver.orig_model_->num_col_; ++i) {
    if (!mipsolver.orig_model_->integrality_.empty() &&
        mipsolver.orig_model_->integrality_[i] == HighsVarType::kInteger) {
      double solval = std::round(solution.col_value[i]);
      col_lower[i] = std::max(col_lower[i], solval);
      col_upper[i] = std::min(col_upper[i], solval);
    }
  }
  this->total_repair_lp++;
  const double repair_t0 = mipsolver.timer_.read();
  double repair_ticks = 0.0;
  HighsInt repair_iters = 0;
  // One solve of `lp` under a work cap (kHighsInf = none) and the MIP's
  // remaining wall time (at least 0.1 s); returns its result.
  auto solve_repair = [&](BeersObjectLp& lp, const double tick_cap,
                          const LpToggle presolve = LpToggle::kDefault) {
    LpSolveRequest request;
    request.presolve = presolve;
    request.time_limit = std::max(
        mipsolver.options_mip_->time_limit - mipsolver.timer_.read(), 0.1);
    request.work_limit = tick_cap;
    // The first solve of a new repair LP without a work cap: the cold
    // route.  Every other solve (a warm re-solve from the held basis
    // after the bound edits, a cold redo under the remaining tick cap):
    // the repair route, the engine's auxiliary route under the cap as
    // its work limit.
    if (!lp.highs().basisValid() && tick_cap == kHighsInf) {
      if (mipsolver.options_mip_->bilevel_node_lp_cold_solves &&
          lp.routesHints(kLpHintColdStart))
        request.hints = kLpHintColdStart;
    } else if (lp.routesHints(kLpHintAuxiliary)) {
      request.hints = kLpHintAuxiliary;
    }
    LpSolveResult result;
    lp.solve(request, result);
    repair_ticks += result.work;
    // a failed solve reports -1 iterations
    repair_iters += (HighsInt)std::max<LpCount>(0, result.simplex_iterations);
    return result;
  };
  bool warm_lost = false;
  double cold_tick_cap = repair_tick_cap;
  // A held LP without a basis (a presolved solve that ends infeasible,
  // interrupted or at the time limit clears it) would only presolve
  // again under the warm cap: rebuild it for a cold solve.
  if (repair_.lp_ && !repair_.lp_->highs().basisValid()) {
    repair_.lp_.reset();
    ++counters_.repair_no_basis_;
  }
  if (repair_.lp_) {
    assert(repair_.lp_->highs().getNumCol() == orig_lp.num_col_ &&
           repair_.lp_->highs().getNumRow() == orig_lp.num_row_);
    const bool bounds_ok =
        repair_.lp_->highs().changeColsBounds(0, orig_lp.num_col_ - 1,
                                             col_lower.data(),
                                             col_upper.data()) ==
            HighsStatus::kOk &&
        (orig_lp.num_row_ == 0 ||
         repair_.lp_->highs().changeRowsBounds(0, orig_lp.num_row_ - 1,
                                              row_lower.data(),
                                              row_upper.data()) ==
             HighsStatus::kOk);
    if (!bounds_ok) repair_.lp_.reset();
  }
  if (repair_.lp_) {
    // The warm solve may spend kRepairWarmTickFactor x the last optimal
    // cold solve's ticks (floor kRepairWarmTickFloor).  Beyond that the
    // new point is far from the held basis and the unpresolved warm
    // solve loses to a presolved cold one: neos-4722843-widden_0_100's
    // warm repairs ran 40-84x the cold solve's ticks (3.1 s against
    // 1.4 s cold), while every other warm repair over xu6 / real28 /
    // hitdvs stayed within 0.64x of its cold solve or under 1.1e5
    // ticks.  A lost warm solve (capped, or an outcome other than
    // optimal / infeasible / time limit) is redone cold on a rebuilt
    // LP, which becomes the next warm start -- unless the caller's tick
    // cap is used up, in which case the warm result stands and goes
    // through the same check as any repair result.
    const double warm_tick_cap =
        std::min(repair_tick_cap,
                 std::max(kRepairWarmTickFloor,
                          kRepairWarmTickFactor * repair_.cold_ticks_));
    const LpSolveResult result = solve_repair(*repair_.lp_, warm_tick_cap);
    const LpStatus st = result.status;
    // Stopped by the work cap (nothing else can interrupt this LP):
    // lost only when the warm cap, not the caller's, was the binding one.
    warm_lost = st == LpStatus::kWorkLimit || st == LpStatus::kInterrupted
                    ? warm_tick_cap < repair_tick_cap
                    : st != LpStatus::kOptimal &&
                          st != LpStatus::kInfeasible &&
                          st != LpStatus::kTimeLimit;
    if (warm_lost && repair_tick_cap - result.work > 0.0) {
      repair_.lp_.reset();
      ++counters_.repair_cold_redo_;
      cold_tick_cap = repair_tick_cap - result.work;
    }
  }
  if (!repair_.lp_) {
    repair_.lp_ = newRepairLp(mipsolver, col_lower, col_upper, row_lower,
                             row_upper);
    if (repair_.lp_) {
      LpSolveResult result = solve_repair(*repair_.lp_, cold_tick_cap);
      // A solve that ends in an error (of the solve, its presolve or its
      // postsolve) is tried once more without presolve, under what is left
      // of the cap, when something is left.
      if (result.status == LpStatus::kError &&
          !mipsolver.options_mip_->mip_root_presolve_only &&
          cold_tick_cap - result.work > 0.0) {
        const double spent = result.work;
        result = solve_repair(*repair_.lp_, cold_tick_cap - spent,
                              LpToggle::kOff);
        result.work += spent;
      }
      if (result.status == LpStatus::kOptimal)
        repair_.cold_ticks_ = result.work;
    }
  }
  BeersObjectLp* repair = repair_.lp_.get();
  repair_.ticks_ += repair_ticks;
  this->total_repair_lp_iterations += repair_iters;
  if (beers::util::beers_verbose())
    snprintf(trace, trace_size,
             "[repair] n=%d warm_lost=%d no_basis=%lld "
             "cold_redo=%lld status=%s iters=%d ticks=%.4g time=%.3f",
             int(total_repair_lp), int(warm_lost),
             (long long)counters_.repair_no_basis_, (long long)counters_.repair_cold_redo_,
             repair ? lpStatusToString(repair->lastResult().status)
                    : "no-lp",
             int(repair_iters), repair_ticks,
             mipsolver.timer_.read() - repair_t0);
  // An answer with a non-finite value in a vector the candidate takes is
  // refused as a failed repair (beers_lp.md, section 4.6).
  if (repair && repair->lastResult().primal_status ==
                    LpSolutionStatus::kFeasible &&
      !(lpValuesFinite(repair->colValues()) &&
        lpValuesFinite(repair->rowValues()) &&
        (!repair->highs().dualValuesValid() ||
         (lpValuesFinite(repair->colDuals()) &&
          lpValuesFinite(repair->rowDuals()))))) {
    lpRouteTallyNonFiniteAnswer();
    return false;
  }
  if (repair && repair->lastResult().primal_status ==
                    LpSolutionStatus::kFeasible) {
    this->total_repair_lp_feasible++;
    solution.value_valid = repair->highs().primalValuesValid();
    solution.dual_valid = repair->highs().dualValuesValid();
    solution.col_value = repair->colValues();
    solution.col_dual = repair->colDuals();
    solution.row_value = repair->rowValues();
    solution.row_dual = repair->rowDuals();
    // Snapping a forced-zero column is exact: we hard-fixed its bounds to
    // [0,0], so its true value is 0 and any nonzero the LP reports is pure
    // solve-tolerance noise. A forced-active row is different -- the row
    // bound only constrains a *combination* of columns, not any one of
    // them, so there is no single value to snap; the row's residual is
    // whatever it is once its (unsnapped) columns are fixed. Recompute row
    // values from the snapped columns instead of trusting the LP's own
    // row_value, since that's what solutionFeasible and the final
    // complementarity check both use.
    // Recomputed for every model, not only after a snap, as for the
    // candidate before the repair: the LP's row_value differs from
    // calculateRowValuesQuad by ulps on long rows; solutionFeasible checks
    // the rows on these values, and verifyComplementarityInOriginalSpace
    // re-judges the stored point on calculateRowValuesQuad activities.
    for (const auto& cp : complementarity_zero_cols)
      if (cp.first >= 0 && cp.first < (HighsInt)solution.col_value.size())
        solution.col_value[cp.first] = cp.second;
    calculateRowValuesQuad(*mipsolver.orig_model_, solution);
    return true;
  }
  return false;
}

namespace beers {
namespace bnb {

// The repair LP's settings.  Every setting has a neutral meaning; the
// limits (wall time, work cap) are per solve (transformNewIntegerFeasible-
// Solution).
static LpSettings repairLpSettings(const BranchAndBound& mipsolver) {
  LpSettings settings;
  settings.output = LpToggle::kOff;
  // Set primal feasibility tolerance for LP solves according to
  // mip_feasibility_tolerance. Interestingly, dual feasibility
  // tolerance not set to smaller tolerance as in
  // the LpRelaxation constructor.
  double mip_primal_feasibility_tolerance =
      mipsolver.options_mip_->mip_feasibility_tolerance;
  if (!mipsolver.orig_model_->bilevel_.row_pairs.empty())
    // A row forced active for a complementarity pair has no single
    // column to snap to an exact value afterward, unlike a fixed column --
    // its residual is whatever slack the LP's own tolerance allows. Give
    // it headroom under mip_feasibility_tolerance by keeping the default
    // primal feasibility tolerance (1e-7, tighter) here instead of
    // loosening to match, so the residual lands well clear of the edge instead
    // of right on it.
    mip_primal_feasibility_tolerance =
        std::min(mip_primal_feasibility_tolerance, 1e-7);
  settings.primal_feasibility_tolerance = mip_primal_feasibility_tolerance;
  // Presolve is the LP's choice (option value "choose") unless only root
  // presolve is allowed.
  if (mipsolver.options_mip_->mip_root_presolve_only)
    settings.presolve = LpToggle::kOff;
  // Until a good decision can be made on whether to use simplex or
  // IPX to solve an LP without a basis, use simplex
  settings.method = LpMethod::kDualSimplex;
  // Serial, on whichever thread publishes the solution.
  settings.threads = LpThreads::kSerial;
  return settings;
}

// A new repair LP: orig_model_ with integrality and the complementarity
// pairs cleared (the repair enforces complementarity through its pinned
// bounds, and solutionFeasible re-checks it on the result) and the given
// bounds.  nullptr when no LP could be set up (the repair then fails).
std::unique_ptr<BeersObjectLp> newRepairLp(
    const BranchAndBound& mipsolver, const std::vector<double>& col_lower,
    const std::vector<double>& col_upper, const std::vector<double>& row_lower,
    const std::vector<double>& row_upper) {
  // The repair LP is a routed LP: its cold solve carries the cold hint
  // (with bilevel_node_lp_cold_solves), its re-solves the auxiliary hint
  // (solve_repair), tallied in the repair row.
  const BeersOptions& options = *mipsolver.options_mip_;
  std::unique_ptr<BeersObjectLp> lp(new BeersObjectLp());
  lp->setUpRouted(options);
  // The node route alone: the repair LP carries no cleanup hint.
  lp->setAuxiliaryRoutes(LpRouteClass::kRepair);
  // The MIP's minimal solve entry (optimizeLp) and the profiling target it
  // dereferences.
  lp->setRunEntry(false);
  lp->highs().setProfiling(mipsolver.profiling_);
  if (lp->configure(repairLpSettings(mipsolver)) == LpReturn::kError)
    return nullptr;
  HighsLp model = *mipsolver.orig_model_;
  model.integrality_.clear();
  model.bilevel_.pairs.clear();
  model.bilevel_.row_pairs.clear();
  model.col_lower_ = col_lower;
  model.col_upper_ = col_upper;
  model.row_lower_ = row_lower;
  model.row_upper_ = row_upper;
  if (lp->loadLp(std::move(model)) == LpReturn::kError) return nullptr;
  return lp;
}

}  // namespace bnb
}  // namespace beers
