/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "presolve/HPresolve.h"

#include "beers/data/env_flag.hpp"
#include "beers/presolve/HPresolveComplTiming.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <functional>
#include <limits>
#include <unordered_map>
#include <unordered_set>

#include "../extern/pdqsort/pdqsort.h"
#include "Highs.h"
#include "io/HighsIO.h"
#include "lp_data/HConst.h"
#include "lp_data/HStruct.h"
#include "lp_data/HighsLpUtils.h"
#include "lp_data/HighsModelUtils.h"
#include "lp_data/HighsSolution.h"
#include "mip/HighsCliqueTable.h"
#include "mip/HighsImplications.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsObjectiveFunction.h"
#include "beers/mip/HighsSdRootAggregate.h"
#include "mip/MipTimer.h"
#include "presolve/HPresolveInitialSweep.h"
#include "presolve/HPresolveUtils.h"
#include "presolve/HighsPostsolveStack.h"
#include "presolve/PresolveTimer.h"
#include "util/HFactor.h"
#include "util/HighsCDouble.h"
#include "util/HighsIntegers.h"
#include "util/HighsLinearSumBounds.h"
#include "util/HighsMemoryAllocation.h"
#include "util/HighsSplay.h"
#include "util/HighsUtils.h"

// Cumulative wall time spent in complementarityBoundTighten across a presolve
// run (the "complementarity presolve" work, interleaved with the generic
// rounds). Global scope (like the other cross-TU profiling globals) so the MIP
// driver can read + reset it to report the presolve timing split.  One per
// thread, like complTiming below: presolves on other threads (PADM lanes,
// sub-MIPs) must not add to the MIP driver's measurement or race with it.
thread_local double hpresolve_compl_time_global = 0.0;

namespace presolve {

#ifndef NDEBUG
void HPresolve::debugPrintRow(HighsPostsolveStack& postsolve_stack,
                              HighsInt row) {
  printf("(row %" HIGHSINT_FORMAT ") %.15g (impl: %.15g) <= ",
         postsolve_stack.getOrigRowIndex(row), model->row_lower_[row],
         impliedRowBounds.getSumLower(row));

  for (const HighsSliceNonzero& nonzero : getSortedRowVector(row)) {
    // for (HighsInt rowiter = rowhead[row]; rowiter != -1; rowiter =
    // ARnext[rowiter]) {
    char colchar =
        model->integrality_[nonzero.index()] == HighsVarType::kInteger ? 'y'
                                                                       : 'x';
    char signchar = nonzero.value() < 0 ? '-' : '+';
    printf("%c%g %c%" HIGHSINT_FORMAT " ", signchar, std::abs(nonzero.value()),
           colchar, postsolve_stack.getOrigColIndex(nonzero.index()));
  }

  printf("<= %.15g (impl: %.15g)\n", model->row_upper_[row],
         impliedRowBounds.getSumUpper(row));
}
#endif

const bool complTimingEnabled = std::getenv("BEERS_PRESOLVE_TIMING") != nullptr;
thread_local ComplPresolveTiming complTiming;

namespace {
// Certificate strength of complementarityBoundTighten (component C2 of the
// lower-level presolve spec, beers/docs/ll_presolve_spec.md): number
// of scratch interval-tightening (FBBT) rounds run over local copies of the
// hard bounds before the pair rules of each tighten call.  0 restores the
// pre-C2 one-level residual certificates exactly (and skips the scratch pass
// entirely).  Read-once env override.
HighsInt complFbbtRounds() {
  static HighsInt v = [] {
    return (HighsInt)beers::util::beers_env_integer(
        "BEERS_COMPL_FBBT_ROUNDS", 2);
  }();
  return v;
}

// Work budget for the scratch FBBT pass, in matrix-nonzero visits per
// tighten call (the pass costs ~(2K+1)*nnz visits: K activity passes,
// K tighten passes, one final activity pass).  Above the budget the pass is
// skipped and the pair rules fall back to the one-level certificates, so
// huge models never pay for it.
constexpr double kComplFbbtBudget = 1e8;

// Commit hygiene for the finite member upper bounds the scratch pass hands
// over as HARD bounds (complementarityBoundTighten) -- the policy of the
// front end's former stationarity FBBT (C3), kept verbatim: an outward
// relative margin so a bound that cut machinery can meet exactly at the
// optimum is never razor-tight, and a cap above which a "finite" bound is
// numerical noise rather than information.
constexpr double kComplMemberUbMargin = 1e-9;
constexpr double kComplMemberUbCap = 1e14;
// A commit that improves the hard bound by less than this (relative) is
// still made, but does not count as progress: fastPresolveLoop must not be
// re-entered for floating-point dust.
constexpr double kComplMemberUbProgressTol = 1e-6;

// Per-fixing evidence log (stderr, original model indices via the postsolve
// stack) for the complementarity tighten rules; acceptance tooling for the
// scratch-FBBT certificates.
bool complFbbtLog() {
  static bool v = std::getenv("BEERS_COMPL_FBBT_LOG") != nullptr;
  return v;
}

// Cost-vs-yield scope: times a family AND records the reductions it achieved.
// `snap` is a lambda supplied at the call site (inside an HPresolve member, so
// it can read the private counters) writing deleted rows / deleted cols /
// live nonzeros.
template <typename Snap>
struct PhaseScopeT {
  PhaseAcc& acc;
  Snap snap;
  double t0 = 0.0;
  int64_t r0 = 0, c0 = 0, n0 = 0;
  bool live = true;
  PhaseScopeT(PhaseAcc& acc, Snap snap) : acc(acc), snap(snap) {
    if (!complTimingEnabled) return;
    snap(r0, c0, n0);
    t0 = complTiming.now();
  }
  void stop() {
    if (!live) return;
    live = false;
    if (!complTimingEnabled) return;
    double t1 = complTiming.now();
    int64_t r1, c1, n1;
    snap(r1, c1, n1);
    acc.t += t1 - t0;
    acc.rows += r1 - r0;
    acc.cols += c1 - c0;
    acc.nnz += n0 - n1;
    ++acc.calls;
  }
  ~PhaseScopeT() { stop(); }
};
template <typename Snap>
PhaseScopeT<Snap> makePhaseScope(PhaseAcc& acc, Snap snap) {
  return PhaseScopeT<Snap>(acc, snap);
}
#define BEERS_PHASE_SNAP                                          \
  [&](int64_t& r, int64_t& c, int64_t& n) {                     \
    r = numDeletedRows;                                         \
    c = numDeletedCols;                                         \
    n = static_cast<int64_t>(Avalue.size() - freeslots.size()); \
  }
#define BEERS_PHASE_SCOPE(id) \
  auto beersPhaseScope = makePhaseScope(complTiming.phase[id], BEERS_PHASE_SNAP)
}  // namespace

void complScratchFbbtCounts(int64_t& calls, int64_t& budget_skips,
                            int64_t& dried_skips, int64_t& member_ub_commits,
                            int64_t& member_ub_suppressed) {
  calls = complTiming.tightenCalls;
  budget_skips = complTiming.fbbtSkipped;
  dried_skips = complTiming.fbbtDriedSkips;
  member_ub_commits = complTiming.memberUbCommits;
  member_ub_suppressed = complTiming.memberUbSuppressed;
}

void complFreeDualCounts(int64_t& ub_commits, int64_t& budget_skips,
                         double& secs) {
  ub_commits = complTiming.freeDualUbCommits;
  budget_skips = complTiming.freeDualBudgetSkips;
  secs = complTiming.freeDualPassT;
}

void HPresolve::setInput(HighsLp& model_, const HighsOptions& options_,
                         const HighsInt presolve_reduction_limit,
                         HighsTimer* timer) {
  this->model = &model_;
  this->options = &options_;
  this->timer = timer;
  // Set up the logic to allow presolve rules
  this->chooseRules();
  // Set up profiling for presolve rules and logging for their effectiveness
  analysis_.setup(this->model, this->options, this->numDeletedRows,
                  this->numDeletedCols, this->timer);
  analysis_.presolveTimerStart(kPresolveClockPresolve);

  if (mipsolver == nullptr) {
    this->primal_feastol = options->primal_feasibility_tolerance;
    model->integrality_.assign(model->num_col_, HighsVarType::kContinuous);
  } else
    this->primal_feastol = options->mip_feasibility_tolerance;

  // Take value passed in as reduction limit, allowing different
  // values to be used for initial presolve, and after restart
  this->reductionLimit =
      presolve_reduction_limit < 0 ? kHighsSize_tInf : presolve_reduction_limit;
  if (options->presolve != kHighsOffString &&
      reductionLimit < kHighsSize_tInf) {
    highsLogDev(options->log_options, HighsLogType::kInfo,
                "HPresolve::setInput reductionLimit = %d\n",
                static_cast<int>(this->reductionLimit));
  }
  // last_reduction_ is used to identify when HPresolve::checkLimits
  // is called for the first time following a reduction
  this->last_reduction_ = 0;
}

// for MIP presolve
void HPresolve::setInput(HighsMipSolver& mipsolver,
                         const HighsInt presolve_reduction_limit) {
  this->mipsolver = &mipsolver;
  presolveCliqueTable.rebuild(mipsolver.mipdata_->cliquetable);

  // Orig-space mask of the follower's free duals (complFreeDualUbPass),
  // read from orig_model_ -- never from the presolved copy -- and refused
  // on a width mismatch.  A sub-MIP never sees the list (loadModel clears
  // bilevel_, runMipPresolve clears it off presolvedModel), so the mask
  // stays empty there, as for any plain MIP.
  complFreeDualOrig_.clear();
  {
    const HighsLp& om = *mipsolver.orig_model_;
    const auto& fd = om.bilevel_.follower_free_duals;
    if (!fd.empty() && fd.published_num_col == om.num_col_) {
      complFreeDualOrig_.assign(om.num_col_, 0);
      for (const HighsInt c : fd.cols)
        if (c >= 0 && c < om.num_col_) complFreeDualOrig_[c] = 1;
    }
  }

  probingContingent = 1000;
  probingNumDelCol = 0;
  numProbed = 0;
  numProbes.assign(mipsolver.numCol(), 0);

  if (mipsolver.model_ != &mipsolver.mipdata_->presolvedModel) {
    mipsolver.mipdata_->presolvedModel = *mipsolver.model_;
    mipsolver.model_ = &mipsolver.mipdata_->presolvedModel;
  } else {
    mipsolver.mipdata_->presolvedModel.col_lower_ =
        mipsolver.mipdata_->getDomain().col_lower_;
    mipsolver.mipdata_->presolvedModel.col_upper_ =
        mipsolver.mipdata_->getDomain().col_upper_;
  }

  mipsolver.mipdata_->implications.resize(mipsolver.numCol(),
                                          mipsolver.numRow());

  setInput(mipsolver.mipdata_->presolvedModel, *mipsolver.options_mip_,
           presolve_reduction_limit, &mipsolver.timer_);
}

bool HPresolve::okSetupPresolveDataStructures() {
  // Times the construction of the internal matrix representation (splay row
  // trees + column lists + activity bookkeeping).  The row/col/nnz columns of
  // this phase are meaningless (nothing is reduced here) -- read only its
  // wall clock.  The counters are reset before the scope snapshots them (a
  // fresh HPresolve leaves them uninitialised, the initial sweep leaves its
  // own counts).
  numDeletedRows = 0;
  numDeletedCols = 0;
  BEERS_PHASE_SCOPE(kPhSetInput);
  // Lambda for resizing the implied bound data
  auto okResizeImpliedBoundData = [&]() {
    PresolveTimerScope timer(analysis_, kPresolveClockSetupResize);
    if (!okResize(colLowerSource, model->num_col_, HighsInt{-1})) return false;
    if (!okResize(colUpperSource, model->num_col_, HighsInt{-1})) return false;
    if (!okResize(implColLower, model->num_col_, -kHighsInf)) return false;
    if (!okResize(implColUpper, model->num_col_, kHighsInf)) return false;
    if (!okResize(colImplSourceByRow, model->num_row_)) return false;
    if (!okResize(implRowDualSourceByCol, model->num_col_)) return false;
    if (!okResize(rowDualLower, model->num_row_, -kHighsInf)) return false;
    if (!okResize(rowDualUpper, model->num_row_, kHighsInf)) return false;
    if (!okResize(implRowDualLower, model->num_row_, -kHighsInf)) return false;
    if (!okResize(implRowDualUpper, model->num_row_, kHighsInf)) return false;
    if (!okResize(rowDualUpperSource, model->num_row_, HighsInt{-1}))
      return false;
    if (!okResize(rowDualLowerSource, model->num_row_, HighsInt{-1}))
      return false;

    for (HighsInt i = 0; i != model->num_row_; ++i) {
      if (model->row_lower_[i] == -kHighsInf) rowDualUpper[i] = 0;
      if (model->row_upper_[i] == kHighsInf) rowDualLower[i] = 0;
    }
    return true;
  };

  // Lambda for setting up the matrix
  auto okSetupMatrix = [&]() {
    PresolveTimerScope timer(analysis_, kPresolveClockSetupToCsc);
    if (model->a_matrix_.isRowwise()) {
      // Does this even happen?
      assert(model->a_matrix_.isColwise());
      return okFromCSR(model->a_matrix_.value_, model->a_matrix_.index_,
                       model->a_matrix_.start_);
    }
    return okFromCSC(model->a_matrix_.value_, model->a_matrix_.index_,
                     model->a_matrix_.start_);
  };

  // Lambda for resizing the change tracking data
  auto okResizeChangeData = [&]() {
    PresolveTimerScope timer(analysis_, kPresolveClockSetupResize);
    // initialize everything as changed, but do not add all indices
    // since the first thing presolve will do is a scan for easy reductions
    // of each row and column and set the flag of processed columns to false
    // from then on they are added to the vector whenever there are changes
    if (!okResize(changedRowFlag, model->num_row_, uint8_t{1})) return false;
    if (!okResize(rowDeleted, model->num_row_)) return false;
    if (!okReserve(changedRowIndices, model->num_row_)) return false;
    if (!okResize(changedColFlag, model->num_col_, uint8_t{1})) return false;
    if (!okResize(colDeleted, model->num_col_)) return false;
    // Mark columns participating in complementarity pairs so that presolve does
    // not substitute them out or fix them (which would destroy the pair).
    complColFixValue.clear();
    complFbbtDried = false;
    if (!model->bilevel_.pairs.empty()) {
      if (!okResize(colComplMember, model->num_col_)) return false;
      if (!okResize(colBoundPairPrimal, model->num_col_)) return false;
      for (const auto& pair : model->bilevel_.pairs) {
        const HighsInt s_col = pair.first, lam_col = pair.second;
        if (s_col >= 0 && s_col < model->num_col_) {
          colComplMember[s_col] = 1;
          // A pair whose residual is measured from a NONZERO reference bound
          // is not scale-invariant: bound_val is a snapshot in the column's
          // original units, so any pure column scaling (which the zero-set
          // defence deliberately ignores) silently changes the pair's
          // meaning.  Flag such primals so scaleMIP and the integer-scaling
          // reduction skip them.
          if (pair.at_upper || pair.bound_val != 0.0)
            colBoundPairPrimal[s_col] = 1;
        }
        if (lam_col >= 0 && lam_col < model->num_col_)
          colComplMember[lam_col] = 1;
      }
    }
    // Row-based complementarity pairs (row_i, lambda_i): protect both the row
    // (branched on -- forced active) and its dual column from presolve removal.
    if (!model->bilevel_.row_pairs.empty()) {
      if (!okResize(rowComplMember, model->num_row_)) return false;
      if (!okResize(colComplMember, model->num_col_)) return false;
      if (!okResize(rowComplDual, model->num_row_)) return false;
      std::fill(rowComplDual.begin(), rowComplDual.end(), HighsInt{-1});
      for (const auto& pair : model->bilevel_.row_pairs) {
        if (pair.first >= 0 && pair.first < model->num_row_) {
          rowComplMember[pair.first] = 1;
          rowComplDual[pair.first] = pair.second;
        }
        if (pair.second >= 0 && pair.second < model->num_col_)
          colComplMember[pair.second] = 1;
      }
    }
    if (!okReserve(changedColIndices, model->num_col_)) return false;
    if (!okReserve(liftingOpportunities, model->num_row_)) return false;
    if (!okResize(singleEquationChecked, model->num_row_)) return false;
    return true;
  };

  if (!okResizeImpliedBoundData()) return false;
  if (!okSetupMatrix()) return false;

  // numDeletedCols and numDeletedRows are not cumulative through the
  // whole of presolve, but "since the last time the model had no
  // deleted columns or rows" - ie from initialisation here, or from a
  // call to shrinkProblem
  numDeletedCols = 0;
  numDeletedRows = 0;
  // number of equations checked by the single-equation extension of dual
  // fixing
  numSingleEquationChecked = 0;
  // Need to reset current number of deleted rows and columns in logging
  analysis_.resetNumDeleted();

  return okResizeChangeData();
}

void HPresolve::setupSubstitutionOpportunities() {
  for (HighsInt row = 0; row != model->num_row_; ++row) {
    if (!isDualImpliedFree(row)) continue;
    if (isComplRow(row)) continue;  // never substitute through a complementarity row
    for (const HighsSliceNonzero& nonzero : getRowVector(row)) {
      if (isImpliedFree(nonzero.index()))
        substitutionOpportunities.emplace_back(row, nonzero.index());
    }
  }
}

bool HPresolve::rowCoefficientsIntegral(HighsInt row, double scale) const {
  for (const HighsSliceNonzero& nz : getRowVector(row)) {
    if (fractionality(nz.value() * scale) > options->small_matrix_value)
      return false;
  }

  return true;
}

bool HPresolve::isLowerImplied(HighsInt col) const {
  return isLowerImplied(col, implColLower[col]);
}

bool HPresolve::isLowerImplied(HighsInt col, double implLower) const {
  // checks whether the given implied lower bound on the column implies the
  // column's lower bound
  return (model->col_lower_[col] == -kHighsInf ||
          implLower >= model->col_lower_[col] - primal_feastol);
}

bool HPresolve::isLowerStrictlyImplied(HighsInt col, double* tolerance) const {
  return (model->col_lower_[col] == -kHighsInf ||
          implColLower[col] >
              model->col_lower_[col] +
                  (tolerance != nullptr ? *tolerance : primal_feastol));
}

bool HPresolve::isUpperImplied(HighsInt col) const {
  return isUpperImplied(col, implColUpper[col]);
}

bool HPresolve::isUpperImplied(HighsInt col, double implUpper) const {
  // checks whether the given implied upper bound on the column implies the
  // column's upper bound
  return (model->col_upper_[col] == kHighsInf ||
          implUpper <= model->col_upper_[col] + primal_feastol);
}

bool HPresolve::isUpperStrictlyImplied(HighsInt col, double* tolerance) const {
  return (model->col_upper_[col] == kHighsInf ||
          implColUpper[col] <
              model->col_upper_[col] -
                  (tolerance != nullptr ? *tolerance : primal_feastol));
}

bool HPresolve::isStrictlyImpliedForDual(HighsInt col,
                                         bool isLowerBound) const {
  // checks whether the lower (upper) bound of a column is strictly implied by
  // the rows; then the bound is never active, the reduced cost of the column
  // cannot be positive (negative), and the dual constraint of the column has
  // the side sum_i a_ij y_i >= (<=) c_j. for singleton columns, a bound that
  // is implied within the primal feasibility tolerance suffices.
  double impliedMargin = colsize[col] != 1 ? primal_feastol : -primal_feastol;
  return isLowerBound ? isLowerStrictlyImplied(col, &impliedMargin)
                      : isUpperStrictlyImplied(col, &impliedMargin);
}

bool HPresolve::isBinary(HighsInt col) const {
  return model->integrality_[col] == HighsVarType::kInteger &&
         model->col_lower_[col] == 0.0 && model->col_upper_[col] == 1.0;
}

bool HPresolve::isImpliedFree(HighsInt col) const {
  return isLowerImplied(col) && isUpperImplied(col);
}

// "Bound redundant" for DUAL consumers.  isLowerImplied/isUpperImplied answer
// a primal question ("is the column bound implied by the rows?"), but
// modifyImpliedRowDualBound turns the answer into a statement about the SIGN
// OF A ROW DUAL by LP complementary slackness -- a dual reduction, unsound
// while complementarity is enforced by branching rather than by the LP (see
// hasComplementarity()).  A complementarity MEMBER must therefore never be
// reported redundant on the strength of a recorded implied bound; only a
// genuinely infinite hard bound counts.
//
// KEEP THIS GUARD EXPLICIT even though it is currently equivalent to the
// plain predicates (changeImplColLower/Upper refuse to record for members):
// the exclusion is the soundness statement; the recording block is merely
// why it costs nothing today.
// (rationale + measurements: docs/internal/misc.md)
bool HPresolve::isLowerImpliedForDual(HighsInt col) const {
  if (hasComplementarity() && isComplMember(col))
    return model->col_lower_[col] == -kHighsInf;
  return isLowerImplied(col);
}

bool HPresolve::isUpperImpliedForDual(HighsInt col) const {
  if (hasComplementarity() && isComplMember(col))
    return model->col_upper_[col] == kHighsInf;
  return isUpperImplied(col);
}

bool HPresolve::isDualImpliedFree(HighsInt row) const {
  return isEquation(row) || isDualImpliedLeq(row) || isDualImpliedGeq(row);
}

bool HPresolve::isDualImpliedLeq(HighsInt row) const {
  return isDualImpliedLeq(row, implRowDualUpper[row]);
}

bool HPresolve::isDualImpliedLeq(HighsInt row, double implUpper) const {
  // checks whether the row has a finite upper bound and the given implied
  // upper bound implies that the row dual is non-positive
  return (model->row_upper_[row] != kHighsInf &&
          implUpper <= options->dual_feasibility_tolerance);
}

bool HPresolve::isDualImpliedGeq(HighsInt row) const {
  return isDualImpliedGeq(row, implRowDualLower[row]);
}

bool HPresolve::isDualImpliedGeq(HighsInt row, double implLower) const {
  // checks whether the row has a finite lower bound and the given implied
  // lower bound implies that the row dual is non-negative
  return (model->row_lower_[row] != -kHighsInf &&
          implLower >= -options->dual_feasibility_tolerance);
}

void HPresolve::dualImpliedFreeGetRhsAndRowType(
    HighsInt row, double& rhs, HighsPostsolveStack::RowType& rowType,
    bool relaxRowDualBounds) {
  assert(isDualImpliedFree(row));
  if (isEquation(row)) {
    rowType = HighsPostsolveStack::RowType::kEq;
    rhs = model->row_upper_[row];
  } else if (isDualImpliedLeq(row)) {
    rowType = HighsPostsolveStack::RowType::kLeq;
    rhs = model->row_upper_[row];
    if (relaxRowDualBounds) changeRowDualUpper(row, kHighsInf);
  } else {
    rowType = HighsPostsolveStack::RowType::kGeq;
    rhs = model->row_lower_[row];
    if (relaxRowDualBounds) changeRowDualLower(row, -kHighsInf);
  }
}

bool HPresolve::isEquation(HighsInt row) const {
  return (model->row_lower_[row] == model->row_upper_[row]);
}

bool HPresolve::isRanged(HighsInt row) const {
  return (model->row_lower_[row] != -kHighsInf &&
          model->row_upper_[row] != kHighsInf);
}

bool HPresolve::isRedundant(HighsInt row, double sumLower,
                            double sumUpper) const {
  return sumLower >= model->row_lower_[row] - primal_feastol &&
         sumUpper <= model->row_upper_[row] + primal_feastol;
}

bool HPresolve::isRedundant(HighsInt row) const {
  return isRedundant(row, impliedRowBounds.getSumLower(row),
                     impliedRowBounds.getSumUpper(row));
}

bool HPresolve::yieldsImpliedLowerBound(HighsInt row, double val) const {
  return ((val < 0 && model->row_upper_[row] != kHighsInf) ||
          (val > 0 && model->row_lower_[row] != -kHighsInf));
}

bool HPresolve::yieldsImpliedUpperBound(HighsInt row, double val) const {
  return yieldsImpliedLowerBound(row, -val);
}

bool HPresolve::isImpliedEquationAtLower(HighsInt row) const {
  // if the implied lower bound on a row dual is strictly positive then the row
  // is an implied equation (using its lower bound) due to complementary
  // slackness
  return model->row_lower_[row] != -kHighsInf &&
         implRowDualLower[row] > options->dual_feasibility_tolerance;
}

bool HPresolve::isImpliedEquationAtUpper(HighsInt row) const {
  // if the implied upper bound on a row dual is strictly negative then the row
  // is an implied equation (using its upper bound) due to complementary
  // slackness
  return model->row_upper_[row] != kHighsInf &&
         implRowDualUpper[row] < -options->dual_feasibility_tolerance;
}

void HPresolve::chooseRules() {
  const bool silent = silentLog();

  auto setRulesForFullMode = [&]() {
    // All rules on in full mode
    this->allow_rule_.assign(kPresolveRuleCount, true);
  };

  auto setRulesForLightMode = [&]() {
    // All rules on by default
    setRulesForFullMode();
    // Switch off the rules not used in presolve light
    allow_rule_[kPresolveRuleDominatedCol] = false;
    allow_rule_[kPresolveRuleDependentEquations] = false;
    allow_rule_[kPresolveRuleDependentFreeCols] = false;
    allow_rule_[kPresolveRuleAggregator] = false;
    allow_rule_[kPresolveRuleParallelRowsAndCols] = false;
    allow_rule_[kPresolveRuleSparsify] = false;
    allow_rule_[kPresolveRuleProbing] = false;
    allow_rule_[kPresolveRuleEnumeration] = false;
    allow_rule_[kPresolveRuleDualFixing] = false;
    allow_rule_[kPresolveRuleZeroCostSingleton] = false;
    allow_rule_[kPresolveRuleColStuffing] = false;
    allow_rule_[kPresolveRuleFourierMotzkin] = false;
  };

  auto setRulesForInitialSweepMode = [&]() {
    // All rules off by default
    allow_rule_.assign(kPresolveRuleCount, false);
    // Switch on the rules used in initial sweep
    allow_rule_[kPresolveRuleEmptyRow] = true;
    allow_rule_[kPresolveRuleSingletonRow] = true;
    allow_rule_[kPresolveRuleRedundantRow] = true;
    allow_rule_[kPresolveRuleEmptyCol] = true;
    allow_rule_[kPresolveRuleFixedCol] = true;
    // Switch on initial sweep!
    allow_rule_[kPresolveRuleInitialSweep] = true;
  };

  // All rules can be switched off, although the most fundamental can
  // only be switched off in initial sweep
  auto allowedOffInInitialSweep = [&](const HighsInt rule) {
    if (rule == kPresolveRuleEmptyRow) return true;
    if (rule == kPresolveRuleSingletonRow) return true;
    if (rule == kPresolveRuleRedundantRow) return true;
    if (rule == kPresolveRuleEmptyCol) return true;
    if (rule == kPresolveRuleFixedCol) return true;
    return false;
  };

  auto logRule = [&](const HighsInt rule) {
    highsLogUser(options->log_options, HighsLogType::kInfo,
                 " %1s Rule %2d (set bit %2d = %7d): %s\n",
                 allowedOffInInitialSweep(rule) ? "*" : " ", int(rule),
                 int(rule), int(1 << rule),
                 utilPresolveRuleTypeToString(rule).c_str());
  };

  auto ruleOffForPostsolve = [&](const std::string& postsolve_type,
                                 const HighsInt rule) {
    // If the rule is already switched off (by user action etc) then
    // no action is needed
    if (!allow_rule_[rule]) return;
    allow_rule_[rule] = false;
    if (!silent && options->log_dev_level)
      highsLogUser(options->log_options, HighsLogType::kWarning,
                   "May require %s postsolve, so switched off \"%s\" rule\n",
                   postsolve_type.c_str(),
                   utilPresolveRuleTypeToString(rule).c_str());
  };

  if (!silent && options->log_dev_level) {
    // State which rules can be off, and what bit to set
    highsLogUser(options->log_options, HighsLogType::kInfo,
                 "Permitted suppression of presolve rules via "
                 "presolve_rule_off option:\n");
    for (HighsInt rule = kPresolveRuleMin; rule < kPresolveRuleCount; rule++)
      logRule(rule);
    highsLogUser(options->log_options, HighsLogType::kInfo,
                 " * Only in initial sweep\n");
  }

  // Set the pre-defined rules on/off according to the mode
  if (options->presolve_mode == kPresolveModeDefault) {
    // By default all presolve rules are allowed, but subsets for
    // specific solvers (esp PDLP) can be set
    if (usePdlp(options->solver)) {
      setRulesForLightMode();
    } else {
      setRulesForFullMode();
    }
  } else if (options->presolve_mode == kPresolveModeInitialSweep) {
    setRulesForInitialSweepMode();
  } else if (options->presolve_mode == kPresolveModeLight) {
    setRulesForLightMode();
  } else if (options->presolve_mode == kPresolveModeFull) {
    setRulesForFullMode();
  } else {
    highsLogUser(options->log_options, HighsLogType::kError,
                 "Unrecognised presolve mode %d\n",
                 int(options->presolve_mode));
    assert(1 == 0);
  }
  // Possibly switch off specific rules defined by the user via
  // presolve_rule_off
  if (options->presolve_rule_off) {
    // Transform presolve_rule_off into logical settings in
    // allow_rule_[*], commenting on the rules switched off
    if (!silent)
      highsLogUser(options->log_options, HighsLogType::kInfo,
                   "Presolve rules switched off:\n");
    // Keep track of whether to add the qualifier "* Only in initial
    // sweep" to the logging!
    bool off_in_initial_sweep = false;
    for (HighsInt rule = kPresolveRuleMin; rule < kPresolveRuleCount; rule++) {
      HighsInt bit = 1 << rule;
      if (!(options->presolve_rule_off & bit)) continue;
      off_in_initial_sweep =
          allowedOffInInitialSweep(rule) || off_in_initial_sweep;
      allow_rule_[rule] = false;
      if (!silent) logRule(rule);
    }
    if (!silent && off_in_initial_sweep)
      highsLogUser(options->log_options, HighsLogType::kInfo,
                   " * Only in initial sweep\n");
  }

  // Finally switch off rules that are incompatible with dual or basis
  // postsolve
  may_require_basis_postsolve_ = false;
  may_require_dual_postsolve_ = false;

  if (mipsolver == nullptr) {
    // Record whether one or both of dual and basis postsolve may be
    // required, and switch off rules that are correspondingly
    // incompatible
    if (mayRequireDualPostsolve(options)) {
      may_require_dual_postsolve_ = true;
      // Cannot use weakly dominated column rule (see
      // test-weakly-dominated-column-dual-postsolve)
      ruleOffForPostsolve("dual", kPresolveRuleWeaklyDominatedCol);
      // Cannot use kPresolveRuleDualFixing rule (see
      // test-dual-fixing-dual-postsolve)
      ruleOffForPostsolve("dual", kPresolveRuleDualFixing);
      // Cannot use kPresolveRuleZeroCostSingleton (see
      // hipo-ipx-pdlp-no-crossover)
      ruleOffForPostsolve("dual", kPresolveRuleZeroCostSingleton);
    }
    if (mayRequireBasisPostsolve(options)) {
      may_require_basis_postsolve_ = true;
      // Cannot use sparsify or any parallel row rule using
      // EqualityRowAddition(s). Latter are avoided logically in
      // HPresolve::detectParallelRowsAndCols
      ruleOffForPostsolve("basis", kPresolveRuleSparsify);
    }
    if (may_require_dual_postsolve_ || may_require_basis_postsolve_) {
      // Cannot use dominated column rule for either dual or basis
      // postsolve (see issue-3342)
      ruleOffForPostsolve("dual or basis", kPresolveRuleDominatedCol);
    }
  }
  // If dominated column rule is off, weakly dominated column rule
  // isn't currently considered, because checks for weakly dominated
  // columns are currently only in HPresolve::detectDominatedCol, but
  // this makes it explicit
  if (!allow_rule_[kPresolveRuleDominatedCol])
    allow_rule_[kPresolveRuleWeaklyDominatedCol] = false;
}

void HPresolve::link(HighsInt pos) {
  ++matrix_edits_;
  if (complTimingEnabled) ++complTiming.nLink;
  complC5TouchRow(Arow[pos]);
  complC5TouchCol(Acol[pos]);
  Anext[pos] = colhead[Acol[pos]];
  Aprev[pos] = -1;
  colhead[Acol[pos]] = pos;
  if (Anext[pos] != -1) Aprev[Anext[pos]] = pos;

  ++colsize[Acol[pos]];

  ARleft[pos] = -1;
  ARright[pos] = -1;
  auto get_row_left = [&](HighsInt pos) -> HighsInt& { return ARleft[pos]; };
  auto get_row_right = [&](HighsInt pos) -> HighsInt& { return ARright[pos]; };
  auto get_row_key = [&](HighsInt pos) { return Acol[pos]; };
  highs_splay_link(pos, rowroot[Arow[pos]], get_row_left, get_row_right,
                   get_row_key);

  ++rowsize[Arow[pos]];
  if (model->integrality_[Acol[pos]] == HighsVarType::kInteger)
    ++rowsizeInteger[Arow[pos]];
  else if (model->integrality_[Acol[pos]] == HighsVarType::kImplicitInteger)
    ++rowsizeImplInt[Arow[pos]];

  if (colsize[Acol[pos]] == 1)
    ++rowsizeSingleton[Arow[pos]];
  else if (colsize[Acol[pos]] == 2)
    --rowsizeSingleton[Arow[Anext[pos]]];
}

void HPresolve::unlink(HighsInt pos) {
  ++matrix_edits_;
  if (complTimingEnabled) ++complTiming.nUnlink;
  complC5TouchRow(Arow[pos]);
  complC5TouchCol(Acol[pos]);
  HighsInt next = Anext[pos];
  HighsInt prev = Aprev[pos];

  if (next != -1) Aprev[next] = prev;

  if (prev != -1)
    Anext[prev] = next;
  else
    colhead[Acol[pos]] = next;
  --colsize[Acol[pos]];

  if (!colDeleted[Acol[pos]]) {
    if (colsize[Acol[pos]] == 1)
      singletonColumns.push_back(Acol[pos]);
    else
      markChangedCol(Acol[pos]);
  }

  auto get_row_left = [&](HighsInt pos) -> HighsInt& { return ARleft[pos]; };
  auto get_row_right = [&](HighsInt pos) -> HighsInt& { return ARright[pos]; };
  auto get_row_key = [&](HighsInt pos) { return Acol[pos]; };
  highs_splay_unlink(pos, rowroot[Arow[pos]], get_row_left, get_row_right,
                     get_row_key);
  --rowsize[Arow[pos]];
  if (model->integrality_[Acol[pos]] == HighsVarType::kInteger)
    --rowsizeInteger[Arow[pos]];
  else if (model->integrality_[Acol[pos]] == HighsVarType::kImplicitInteger)
    --rowsizeImplInt[Arow[pos]];

  if (colsize[Acol[pos]] == 0)
    --rowsizeSingleton[Arow[pos]];
  else if (colsize[Acol[pos]] == 1)
    ++rowsizeSingleton[Arow[colhead[Acol[pos]]]];

  if (!rowDeleted[Arow[pos]]) {
    if (rowsize[Arow[pos]] == 1)
      singletonRows.push_back(Arow[pos]);
    else
      markChangedRow(Arow[pos]);
  }

  matrixNonZeroChanged(Arow[pos], Acol[pos], Avalue[pos], 0.0,
                       rowDeleted[Arow[pos]], colDeleted[Acol[pos]]);

  // remove non-zero
  Avalue[pos] = 0;

  freeslots.push_back(pos);
}

void HPresolve::markChangedRow(HighsInt row) {
  complC5TouchRow(row);
  if (!changedRowFlag[row]) {
    changedRowIndices.push_back(row);
    changedRowFlag[row] = true;
  }
  resetSingleEquationChecked(row);
}

void HPresolve::markChangedCol(HighsInt col) {
  complC5TouchCol(col);
  if (!changedColFlag[col]) {
    changedColIndices.push_back(col);
    changedColFlag[col] = true;
  }
  for (const auto& nz : getColumnVector(col))
    if (!resetSingleEquationChecked(nz.index())) break;
}

bool HPresolve::resetSingleEquationChecked(HighsInt row) {
  // clears the flag of the row and returns whether any row is still flagged
  if (singleEquationChecked[row]) {
    singleEquationChecked[row] = false;
    --numSingleEquationChecked;
  }
  return numSingleEquationChecked > 0;
}

double HPresolve::getMaxAbsColVal(HighsInt col) const {
  double maxVal = 0.0;
  for (const auto& nz : getColumnVector(col))
    maxVal = std::max(std::abs(nz.value()), maxVal);
  return maxVal;
}

double HPresolve::getMaxAbsRowVal(HighsInt row) const {
  double maxVal = 0.0;

  for (const auto& nz : getRowVector(row))
    maxVal = std::max(std::abs(nz.value()), maxVal);

  return maxVal;
}

bool HPresolve::checkUpdateRowDualImpliedBounds(HighsInt col,
                                                double* dualRowLower,
                                                double* dualRowUpper) const {
  // check if implied bounds of row duals in given column can be updated (i.e.
  // dual row has finite bounds and number of infinite contributions to
  // corresponding activity bounds is at most one)

  // if the column has an infinite lower bound the reduced cost cannot be
  // positive, i.e. the column corresponds to a <= constraint in the dual with
  // right hand side -cost which becomes a >= constraint with side +cost.
  // Furthermore, we can ignore strictly redundant primal
  // column bounds and treat them as if they are infinite
  double myDualRowLower =
      isStrictlyImpliedForDual(col, true) ? model->col_cost_[col] : -kHighsInf;

  double myDualRowUpper =
      isStrictlyImpliedForDual(col, false) ? model->col_cost_[col] : kHighsInf;

  if (dualRowLower != nullptr) *dualRowLower = myDualRowLower;
  if (dualRowUpper != nullptr) *dualRowUpper = myDualRowUpper;

  return (myDualRowLower != -kHighsInf &&
          impliedDualRowBounds.getNumInfSumUpperOrig(col) <= 1) ||
         (myDualRowUpper != kHighsInf &&
          impliedDualRowBounds.getNumInfSumLowerOrig(col) <= 1);
}

void HPresolve::updateRowDualImpliedBounds(HighsInt row, HighsInt col,
                                           double val) {
  // propagate implied row dual bound
  double dualRowLower, dualRowUpper;
  if (!checkUpdateRowDualImpliedBounds(col, &dualRowLower, &dualRowUpper))
    return;

  const double threshold = 1000 * options->dual_feasibility_tolerance;

  auto checkImpliedBound = [&](HighsInt row, HighsInt col, double val,
                               double dualRowBnd, double residualAct,
                               HighsInt direction) {
    if (direction * residualAct <= -kHighsInf) return;
    double impliedBound = static_cast<double>(
        (static_cast<HighsCDouble>(dualRowBnd) - residualAct) / val);

    if (std::abs(impliedBound) * kHighsTiny >
        options->dual_feasibility_tolerance)
      return;

    if (direction * val > 0) {
      // only tighten bound if it is tighter by a wide enough margin
      if (impliedBound < implRowDualUpper[row] - threshold)
        changeImplRowDualUpper(row, impliedBound, col);
    } else {
      if (impliedBound > implRowDualLower[row] + threshold)
        changeImplRowDualLower(row, impliedBound, col);
    }
  };

  if (dualRowUpper != kHighsInf)
    checkImpliedBound(
        row, col, val, dualRowUpper,
        impliedDualRowBounds.getResidualSumLowerOrig(col, row, val),
        HighsInt{1});

  if (dualRowLower != -kHighsInf)
    checkImpliedBound(
        row, col, val, dualRowLower,
        impliedDualRowBounds.getResidualSumUpperOrig(col, row, val),
        HighsInt{-1});
}

void HPresolve::updateRowDualImpliedBounds(HighsInt col) {
  // update dual implied bounds of all rows in given column
  assert(col >= 0 && col < model->num_col_);
  if (!checkUpdateRowDualImpliedBounds(col)) return;
  for (const HighsSliceNonzero& nonzero : getColumnVector(col))
    updateRowDualImpliedBounds(nonzero.index(), col, nonzero.value());
}

bool HPresolve::checkUpdateColImpliedBounds(HighsInt row, double* rowLower,
                                            double* rowUpper) const {
  // check if implied bounds of columns in given row can be updated (i.e. if
  // row's left-hand or right-hand side is finite and number of infinite
  // contributions to corresponding activity bounds is at most one)
  // Substituting the opposite row side here is the same DUAL reduction that
  // rowPresolve's implied-equation conversion performs, and it is unsound for
  // the same reason when complementarity is enforced by branching rather than
  // by the LP: isImpliedEquationAt{Lower,Upper} read implRowDual{Lower,Upper}
  // and conclude from complementary slackness of the RELAXATION that the row
  // is tight, which need not hold at the true optimum.  Gating it here leaves
  // the honest row bounds in place; callers then derive implied column bounds
  // only from sides the primal actually guarantees.
  // (exposure path + measurements: docs/internal/misc.md)
  const bool dual_implied_ok = !hasComplementarity();
  double myRowLower = (dual_implied_ok && isImpliedEquationAtUpper(row))
                          ? model->row_upper_[row]
                          : model->row_lower_[row];
  double myRowUpper = (dual_implied_ok && isImpliedEquationAtLower(row))
                          ? model->row_lower_[row]
                          : model->row_upper_[row];
  assert(myRowLower != kHighsInf);
  assert(myRowUpper != -kHighsInf);

  if (rowLower != nullptr) *rowLower = myRowLower;
  if (rowUpper != nullptr) *rowUpper = myRowUpper;

  return (myRowLower != -kHighsInf &&
          impliedRowBounds.getNumInfSumUpperOrig(row) <= 1) ||
         (myRowUpper != kHighsInf &&
          impliedRowBounds.getNumInfSumLowerOrig(row) <= 1);
}

HPresolve::Result HPresolve::updateColImpliedBounds(HighsInt row, HighsInt col,
                                                    double val) {
  // propagate implied column bound upper bound if row has an upper bound
  double rowLower, rowUpper;
  if (!checkUpdateColImpliedBounds(row, &rowLower, &rowUpper))
    return Result::kOk;

  const double threshold = 1000 * primal_feastol;

  auto checkImpliedBound = [&](HighsInt row, HighsInt col, double val,
                               double rowBnd, double residualAct,
                               HighsInt direction) {
    if (direction * residualAct <= -kHighsInf) return Result::kOk;
    double impliedBound = static_cast<double>(
        (static_cast<HighsCDouble>(rowBnd) - residualAct) / val);

    if (std::abs(impliedBound) * kHighsTiny > primal_feastol)
      return Result::kOk;

    // A temporary cut is removed at the end of restart presolve, so its
    // implied bound cannot be used to identify a column as implied free.
    const auto* stack =
        mipsolver ? &mipsolver->mipdata_->postSolveStack : nullptr;
    const bool useImplBound = !stack || !stack->isCutRow(row);
    // Implied-bound bookkeeping skips complementarity members. Keep the
    // explicit tightening from an appended model row for those members.
    const bool writeExplicitBound =
        !useImplBound ||
        (stack && isComplMember(col) &&
         stack->getOrigRowIndex(row) >= mipsolver->orig_model_->num_row_);

    if (direction * val > 0) {
      // upper bound
      // when solving a MIP, keep (1) tighter bounds on integer variables or (2)
      // implied bound (as column bound)
      bool updateColBound =
          mipsolver != nullptr &&
          ((model->integrality_[col] != HighsVarType::kContinuous &&
            impliedBound < model->col_upper_[col] - primal_feastol) ||
           (writeExplicitBound &&
            impliedBound < model->col_upper_[col] - threshold));

      // only tighten bound if it is tighter by a wide enough margin
      if (useImplBound && impliedBound < implColUpper[col] - threshold)
        changeImplColUpper(col, impliedBound, row);
      if (updateColBound)
        HPRESOLVE_CHECKED_CALL(changeColUpper(col, impliedBound));
    } else {
      // lower bound
      // when solving a MIP, keep (1) tighter bounds on integer variables or (2)
      // implied bound (as column bound)
      bool updateColBound =
          mipsolver != nullptr &&
          ((model->integrality_[col] != HighsVarType::kContinuous &&
            impliedBound > model->col_lower_[col] + primal_feastol) ||
           (writeExplicitBound &&
            impliedBound > model->col_lower_[col] + threshold));

      // only tighten bound if it is tighter by a wide enough margin
      if (useImplBound && impliedBound > implColLower[col] + threshold)
        changeImplColLower(col, impliedBound, row);
      if (updateColBound)
        HPRESOLVE_CHECKED_CALL(changeColLower(col, impliedBound));
    }
    return Result::kOk;
  };

  if (rowUpper != kHighsInf)
    HPRESOLVE_CHECKED_CALL(checkImpliedBound(
        row, col, val, rowUpper,
        impliedRowBounds.getResidualSumLowerOrig(row, col, val), HighsInt{1}));

  if (rowLower != -kHighsInf)
    HPRESOLVE_CHECKED_CALL(checkImpliedBound(
        row, col, val, rowLower,
        impliedRowBounds.getResidualSumUpperOrig(row, col, val), HighsInt{-1}));

  return Result::kOk;
}

HPresolve::Result HPresolve::updateColImpliedBounds(HighsInt row) {
  // update implied bounds of all columns in given row
  assert(row >= 0 && row < model->num_row_);
  if (!checkUpdateColImpliedBounds(row)) return Result::kOk;
  if (complTimingEnabled) {
    ++complTiming.nUpdColImplRows;
    complTiming.nUpdColImplNz += (int64_t)rowsize[row];
  }
  for (const HighsSliceNonzero& nonzero : getRowVector(row))
    HPRESOLVE_CHECKED_CALL(
        updateColImpliedBounds(row, nonzero.index(), nonzero.value()));
  return Result::kOk;
}

void HPresolve::resetColImpliedBounds(HighsInt col, HighsInt row) {
  assert(row == -1 || colLowerSource[col] == row || colUpperSource[col] == row);
  if (!colDeleted[col]) {
    // set implied bounds to infinite values if (1) they were deduced from the
    // given row or (2) no row was given
    if (colLowerSource[col] != -1 && (row == -1 || colLowerSource[col] == row))
      changeImplColLower(col, -kHighsInf, -1);
    if (colUpperSource[col] != -1 && (row == -1 || colUpperSource[col] == row))
      changeImplColUpper(col, kHighsInf, -1);
  } else if (row != -1 && !rowDeleted[row]) {
    // remove column from row-wise implied bound storage
    colImplSourceByRow[row].erase(col);
  }
}

void HPresolve::resetRowDualImpliedBounds(HighsInt row, HighsInt col) {
  assert(col == -1 || rowDualLowerSource[row] == col ||
         rowDualUpperSource[row] == col);
  if (!rowDeleted[row]) {
    // set implied bounds to infinite values if (1) they were deduced from the
    // given column or (2) no column was given
    if (rowDualLowerSource[row] != -1 &&
        (col == -1 || rowDualLowerSource[row] == col))
      changeImplRowDualLower(row, -kHighsInf, -1);
    if (rowDualUpperSource[row] != -1 &&
        (col == -1 || rowDualUpperSource[row] == col))
      changeImplRowDualUpper(row, kHighsInf, -1);
  } else if (col != -1 && !colDeleted[col]) {
    // remove row from column-wise implied bound storage
    implRowDualSourceByCol[col].erase(row);
  }
}

void HPresolve::resetColImpliedBoundsDerivedFromRow(HighsInt row) {
  // reset implied column bounds affected by a modification in a row
  // (removed / added non-zeros, etc.)
  if (colImplSourceByRow[row].empty()) return;
  std::set<HighsInt> affectedCols;
  affectedCols.swap(colImplSourceByRow[row]);
  for (const HighsInt& col : affectedCols) {
    // set implied bounds to infinite values if they were deduced from the
    // given row
    resetColImpliedBounds(col, row);
  }
}

void HPresolve::resetRowDualImpliedBoundsDerivedFromCol(HighsInt col) {
  // reset implied row dual bounds affected by a modification in a column
  // (removed / added non-zeros, etc.)
  if (implRowDualSourceByCol[col].empty()) return;
  std::set<HighsInt> affectedRows;
  affectedRows.swap(implRowDualSourceByCol[col]);
  for (const HighsInt& row : affectedRows) {
    // set implied bounds to infinite values if they were deduced from the
    // given column
    resetRowDualImpliedBounds(row, col);
  }
}

void HPresolve::resetRowDualImpliedBoundsIfDualSideLost(HighsInt col,
                                                        bool isLowerBound) {
  // while the column's lower (upper) bound is strictly implied, the dual
  // constraint of the column has the side sum_i a_ij y_i >= (<=) c_j, which
  // yields lower (upper) bounds on y_i for positive coefficients and upper
  // (lower) bounds for negative coefficients. the side >= (<=) is lost when
  // the lower (upper) bound is no longer strictly implied, i.e. when it is
  // tightened such that it may become active, or when the implied lower (upper)
  // bound from the rows is relaxed. then the implied row dual bounds derived
  // from the lost side are reset.
  if (isStrictlyImpliedForDual(col, isLowerBound)) return;
  if (implRowDualSourceByCol[col].empty()) return;
  // walk the column rather than implRowDualSourceByCol[col], since the sign of
  // the coefficient is needed and looking it up with findNonzero would splay
  // the row, which invalidates a traversal of the row by a caller
  for (const HighsSliceNonzero& nonzero : getColumnVector(col)) {
    HighsInt row = nonzero.index();
    if ((nonzero.value() > 0) == isLowerBound) {
      if (rowDualLowerSource[row] == col)
        changeImplRowDualLower(row, -kHighsInf, -1);
    } else {
      if (rowDualUpperSource[row] == col)
        changeImplRowDualUpper(row, kHighsInf, -1);
    }
  }
}

void HPresolve::matrixNonZeroChanged(HighsInt row, HighsInt col, double oldCoef,
                                     double newCoef, bool rowIsDeleted,
                                     bool colIsDeleted) {
  if (!colIsDeleted) {
    // update dual activity; relaxed activity bound invalidates derived implied
    // bounds
    if (!impliedDualRowBounds.implBndsValidAfterCoefChange(col, row, oldCoef,
                                                           newCoef))
      resetRowDualImpliedBoundsDerivedFromCol(col);
    // not relaxed; only reset if sourced from this column
    else if (rowDualLowerSource[row] == col || rowDualUpperSource[row] == col)
      resetRowDualImpliedBounds(row, col);
  } else {
    // col is deleted; unconditionally reset derived implied bounds
    resetRowDualImpliedBoundsDerivedFromCol(col);
  }

  if (!rowIsDeleted) {
    // update primal activity; relaxed activity bound invalidates derived
    // implied bounds
    if (!impliedRowBounds.implBndsValidAfterCoefChange(row, col, oldCoef,
                                                       newCoef))
      resetColImpliedBoundsDerivedFromRow(row);
    // not relaxed; only reset if sourced from this row
    else if (colLowerSource[col] == row || colUpperSource[col] == row)
      resetColImpliedBounds(col, row);
  } else {
    // row is deleted; unconditionally reset derived implied bounds
    resetColImpliedBoundsDerivedFromRow(row);
  }

  // modifications to row invalidate lifting opportunities
  clearLiftingOpportunities(row);

  // inform implication table about row modification
  if (mipsolver != nullptr) mipsolver->mipdata_->implications.rowModified(row);
}

void HPresolve::changeRowLower(HighsInt row, double newLower,
                               bool skipRowDualUpdate) {
  double oldLower = model->row_lower_[row];
  if (oldLower == newLower) return;
  model->row_lower_[row] = newLower;

  if (!skipRowDualUpdate) {
    if (oldLower == -kHighsInf && newLower != -kHighsInf) {
      // row gained a finite lower bound: dual upper bound loosens from 0
      // to kHighsInf, so implied dual bounds derived through columns in
      // this row may be stale (too tight) and must be reset
      changeRowDualUpper(row, kHighsInf);
      for (const HighsSliceNonzero& nz : getRowVector(row))
        resetRowDualImpliedBoundsDerivedFromCol(nz.index());
    } else if (oldLower != -kHighsInf && newLower == -kHighsInf) {
      // row lost its finite lower bound: dual upper bound tightens from
      // kHighsInf to 0; existing implied dual bounds remain valid and new
      // tightening opportunities are picked up by updateRowDualImpliedBounds
      changeRowDualUpper(row, 0.0);
    }
  }

  // tightening preserves validity of column implied bounds; only reset on
  // loosening
  if (newLower < oldLower) resetColImpliedBoundsDerivedFromRow(row);
  if (mipsolver != nullptr) mipsolver->mipdata_->implications.rowModified(row);
  markChangedRow(row);
}

void HPresolve::changeRowUpper(HighsInt row, double newUpper,
                               bool skipRowDualUpdate) {
  double oldUpper = model->row_upper_[row];
  if (oldUpper == newUpper) return;
  model->row_upper_[row] = newUpper;

  if (!skipRowDualUpdate) {
    if (oldUpper == kHighsInf && newUpper != kHighsInf) {
      // row gained a finite upper bound: dual lower bound loosens from 0
      // to -kHighsInf, so implied dual bounds derived through columns in
      // this row may be stale (too tight) and must be reset
      changeRowDualLower(row, -kHighsInf);
      for (const HighsSliceNonzero& nz : getRowVector(row))
        resetRowDualImpliedBoundsDerivedFromCol(nz.index());
    } else if (oldUpper != kHighsInf && newUpper == kHighsInf) {
      // row lost its finite upper bound: dual lower bound tightens from
      // -kHighsInf to 0; existing implied dual bounds remain valid and new
      // tightening opportunities are picked up by updateRowDualImpliedBounds
      changeRowDualLower(row, 0.0);
    }
  }

  // tightening preserves validity of column implied bounds; only reset on
  // loosening
  if (newUpper > oldUpper) resetColImpliedBoundsDerivedFromRow(row);
  if (mipsolver != nullptr) mipsolver->mipdata_->implications.rowModified(row);
  markChangedRow(row);
}

void HPresolve::addToRowLower(HighsInt row, const HighsCDouble& delta) {
  if (model->row_lower_[row] == -kHighsInf) return;
  changeRowLower(row, static_cast<double>(model->row_lower_[row] + delta));
}

void HPresolve::addToRowUpper(HighsInt row, const HighsCDouble& delta) {
  if (model->row_upper_[row] == kHighsInf) return;
  changeRowUpper(row, static_cast<double>(model->row_upper_[row] + delta));
}

HighsInt HPresolve::findNonzero(HighsInt row, HighsInt col) {
  if (complTimingEnabled) ++complTiming.nFindNonzero;
  if (rowroot[row] == -1) return -1;

  auto get_row_left = [&](HighsInt pos) -> HighsInt& { return ARleft[pos]; };
  auto get_row_right = [&](HighsInt pos) -> HighsInt& { return ARright[pos]; };
  auto get_row_key = [&](HighsInt pos) { return Acol[pos]; };
  rowroot[row] =
      highs_splay(col, rowroot[row], get_row_left, get_row_right, get_row_key);

  if (Acol[rowroot[row]] == col) return rowroot[row];

  return -1;
}

HPresolve::Result HPresolve::shrinkProblem(
    HighsPostsolveStack& postsolve_stack) {
  //  printf("HPresolve::shrinkProblem: numDeletedCols = %d; numDeletedRows =
  //  %d\n",
  //         int(numDeletedCols), int(numDeletedRows));
  // The final call to shrinkProblem, or if it's called on return from
  //  if (numDeletedCols == 0 && numDeletedRows == 0) return;
  //
  // If HPresolve::shrinkProblem has been called before setting up the
  // full presolve data structures - implying that presolve has
  // terminated in HPresolveInitialSweep::run, when the model is
  // up-to-date, so no shrinkage is required
  if (!hasPresolveDataStructures()) return Result::kOk;
  // Release resolved pairs before compressing indices, so that surviving
  // partners of resolved pairs do not stay flagged as members.  This must be
  // the COMMITTING release, not the flags-only drop: a member can be fixed
  // strictly positive by a generic reduction outside fastPresolveLoop (e.g.
  // a forcing row firing during detectParallelRowsAndCols), and dropping
  // that half-decided pair without forcing the partner to zero silently
  // relaxes the model.  Any entry left in complColFixValue afterwards
  // belongs to a pair whose column is deleted, so the map can be cleared.
  if (hasComplementarity())
    HPRESOLVE_CHECKED_CALL(releaseResolvedComplementarityPairs());
  complColFixValue.clear();

  complC5InvalidateMemo();
  HighsInt oldNumCol = model->num_col_;
  HighsInt oldNumRow = model->num_row_;
  assert(colDeleted.size() == static_cast<size_t>(oldNumCol));
  assert(rowDeleted.size() == static_cast<size_t>(oldNumRow));
  model->num_col_ = 0;
  model->num_row_ = 0;
  std::vector<HighsInt> newColIndex(oldNumCol);
  std::vector<HighsInt> newRowIndex(oldNumRow);
  const bool have_col_names = model->col_names_.size() > 0;
  const bool have_row_names = model->row_names_.size() > 0;
  assert(!have_col_names ||
         model->col_names_.size() == static_cast<size_t>(oldNumCol));
  assert(!have_row_names ||
         model->row_names_.size() == static_cast<size_t>(oldNumRow));
  // Shrink the col data
  for (HighsInt i = 0; i != oldNumCol; ++i) {
    if (colDeleted[i])
      newColIndex[i] = -1;
    else {
      newColIndex[i] = model->num_col_++;
      if (newColIndex[i] < i) {
        model->col_cost_[newColIndex[i]] = model->col_cost_[i];
        model->col_lower_[newColIndex[i]] = model->col_lower_[i];
        model->col_upper_[newColIndex[i]] = model->col_upper_[i];
        assert(!std::isnan(model->col_lower_[newColIndex[i]]));
        assert(!std::isnan(model->col_upper_[newColIndex[i]]));
        model->integrality_[newColIndex[i]] = model->integrality_[i];
        implColLower[newColIndex[i]] = implColLower[i];
        implColUpper[newColIndex[i]] = implColUpper[i];
        colLowerSource[newColIndex[i]] = colLowerSource[i];
        colUpperSource[newColIndex[i]] = colUpperSource[i];
        implRowDualSourceByCol[newColIndex[i]] = implRowDualSourceByCol[i];
        colhead[newColIndex[i]] = colhead[i];
        colsize[newColIndex[i]] = colsize[i];
        if (have_col_names)
          model->col_names_[newColIndex[i]] = std::move(model->col_names_[i]);
        changedColFlag[newColIndex[i]] = changedColFlag[i];
        if (!colComplMember.empty())
          colComplMember[newColIndex[i]] = colComplMember[i];
        if (!colBoundPairPrimal.empty())
          colBoundPairPrimal[newColIndex[i]] = colBoundPairPrimal[i];
      }
    }
  }
  if (model->fme_obj_col_ >= 0)
    model->fme_obj_col_ = newColIndex[model->fme_obj_col_];
  colDeleted.assign(model->num_col_, false);
  model->col_cost_.resize(model->num_col_);
  model->col_lower_.resize(model->num_col_);
  model->col_upper_.resize(model->num_col_);
  model->integrality_.resize(model->num_col_);
  implColLower.resize(model->num_col_);
  implColUpper.resize(model->num_col_);
  colLowerSource.resize(model->num_col_);
  colUpperSource.resize(model->num_col_);
  implRowDualSourceByCol.resize(model->num_col_);
  colhead.resize(model->num_col_);
  colsize.resize(model->num_col_);
  if (have_col_names) model->col_names_.resize(model->num_col_);
  changedColFlag.resize(model->num_col_);
  if (!colComplMember.empty()) colComplMember.resize(model->num_col_);
  if (!colBoundPairPrimal.empty())
    colBoundPairPrimal.resize(model->num_col_);
  numDeletedCols = 0;
  // Shrink the row data
  for (HighsInt i = 0; i != oldNumRow; ++i) {
    if (rowDeleted[i])
      newRowIndex[i] = -1;
    else {
      newRowIndex[i] = model->num_row_++;
      if (newRowIndex[i] < i) {
        model->row_lower_[newRowIndex[i]] = model->row_lower_[i];
        model->row_upper_[newRowIndex[i]] = model->row_upper_[i];
        assert(!std::isnan(model->row_lower_[newRowIndex[i]]));
        assert(!std::isnan(model->row_upper_[newRowIndex[i]]));
        rowDualLower[newRowIndex[i]] = rowDualLower[i];
        rowDualUpper[newRowIndex[i]] = rowDualUpper[i];
        implRowDualLower[newRowIndex[i]] = implRowDualLower[i];
        implRowDualUpper[newRowIndex[i]] = implRowDualUpper[i];
        rowDualLowerSource[newRowIndex[i]] = rowDualLowerSource[i];
        rowDualUpperSource[newRowIndex[i]] = rowDualUpperSource[i];
        colImplSourceByRow[newRowIndex[i]] = colImplSourceByRow[i];
        rowroot[newRowIndex[i]] = rowroot[i];
        rowsize[newRowIndex[i]] = rowsize[i];
        rowsizeInteger[newRowIndex[i]] = rowsizeInteger[i];
        rowsizeImplInt[newRowIndex[i]] = rowsizeImplInt[i];
        rowsizeSingleton[newRowIndex[i]] = rowsizeSingleton[i];
        if (have_row_names)
          model->row_names_[newRowIndex[i]] = std::move(model->row_names_[i]);
        changedRowFlag[newRowIndex[i]] = changedRowFlag[i];
        if (!rowComplMember.empty()) {
          rowComplMember[newRowIndex[i]] = rowComplMember[i];
          rowComplDual[newRowIndex[i]] = rowComplDual[i];
        }
        singleEquationChecked[newRowIndex[i]] = singleEquationChecked[i];
      }
    }
  }
  for (HighsInt i = 0; i != model->num_col_; ++i) {
    if (colLowerSource[i] != -1)
      colLowerSource[i] = newRowIndex[colLowerSource[i]];
    if (colUpperSource[i] != -1)
      colUpperSource[i] = newRowIndex[colUpperSource[i]];
  }

  for (HighsInt i = 0; i != model->num_row_; ++i) {
    if (rowDualLowerSource[i] != -1)
      rowDualLowerSource[i] = newColIndex[rowDualLowerSource[i]];
    if (rowDualUpperSource[i] != -1)
      rowDualUpperSource[i] = newColIndex[rowDualUpperSource[i]];
    // rowComplDual holds a *column* index (the pair's dual col); remap its value
    if (!rowComplMember.empty() && rowComplDual[i] != -1)
      rowComplDual[i] = newColIndex[rowComplDual[i]];
  }

  for (HighsInt i = 0; i != model->num_col_; ++i) {
    std::set<HighsInt> newSet;
    std::for_each(implRowDualSourceByCol[i].cbegin(),
                  implRowDualSourceByCol[i].cend(), [&](const HighsInt& row) {
                    if (newRowIndex[row] != -1)
                      newSet.emplace(newRowIndex[row]);
                  });
    implRowDualSourceByCol[i] = std::move(newSet);
  }

  for (HighsInt i = 0; i != model->num_row_; ++i) {
    std::set<HighsInt> newSet;
    std::for_each(colImplSourceByRow[i].cbegin(), colImplSourceByRow[i].cend(),
                  [&](const HighsInt& col) {
                    if (newColIndex[col] != -1)
                      newSet.emplace(newColIndex[col]);
                  });
    colImplSourceByRow[i] = std::move(newSet);
  }
  rowDeleted.assign(model->num_row_, false);
  model->row_lower_.resize(model->num_row_);
  model->row_upper_.resize(model->num_row_);
  rowDualLower.resize(model->num_row_);
  rowDualUpper.resize(model->num_row_);
  implRowDualLower.resize(model->num_row_);
  implRowDualUpper.resize(model->num_row_);
  rowDualLowerSource.resize(model->num_row_);
  rowDualUpperSource.resize(model->num_row_);
  colImplSourceByRow.resize(model->num_row_);
  rowroot.resize(model->num_row_);
  rowsize.resize(model->num_row_);
  rowsizeInteger.resize(model->num_row_);
  rowsizeImplInt.resize(model->num_row_);
  rowsizeSingleton.resize(model->num_row_);
  if (have_row_names) model->row_names_.resize(model->num_row_);
  changedRowFlag.resize(model->num_row_);
  if (!rowComplMember.empty()) {
    rowComplMember.resize(model->num_row_);
    rowComplDual.resize(model->num_row_);
  }
  singleEquationChecked.resize(model->num_row_);

  numDeletedRows = 0;
  postsolve_stack.compressIndexMaps(newRowIndex, newColIndex);
  impliedRowBounds.shrink(newRowIndex, model->num_row_);
  impliedDualRowBounds.shrink(newColIndex, model->num_col_);

  for (size_t i = 0; i != Avalue.size(); ++i) {
    if (Avalue[i] == 0) continue;
    assert(newColIndex[Acol[i]] != -1);
    assert(newRowIndex[Arow[i]] != -1);
    Acol[i] = newColIndex[Acol[i]];
    Arow[i] = newRowIndex[Arow[i]];
  }

  // update index sets
  for (HighsInt& singCol : singletonColumns) singCol = newColIndex[singCol];
  singletonColumns.erase(
      std::remove(singletonColumns.begin(), singletonColumns.end(), -1),
      singletonColumns.end());

  for (HighsInt& chgCol : changedColIndices) chgCol = newColIndex[chgCol];
  changedColIndices.erase(
      std::remove(changedColIndices.begin(), changedColIndices.end(), -1),
      changedColIndices.end());

  for (HighsInt& singRow : singletonRows) singRow = newRowIndex[singRow];
  singletonRows.erase(
      std::remove(singletonRows.begin(), singletonRows.end(), -1),
      singletonRows.end());

  for (HighsInt& chgRow : changedRowIndices) chgRow = newRowIndex[chgRow];
  changedRowIndices.erase(
      std::remove(changedRowIndices.begin(), changedRowIndices.end(), -1),
      changedRowIndices.end());

  for (auto& rowColPair : substitutionOpportunities) {
    // skip deleted elements
    if (rowColPair.first == -1) continue;
    rowColPair.first = newRowIndex[rowColPair.first];
    rowColPair.second = newColIndex[rowColPair.second];
  }
  substitutionOpportunities.erase(
      std::remove_if(substitutionOpportunities.begin(),
                     substitutionOpportunities.end(),
                     [&](const std::pair<HighsInt, HighsInt>& p) {
                       return p.first == -1 || p.second == -1;
                     }),
      substitutionOpportunities.end());

  // todo remove equation set and replace with a vector of doubleton eqs
  // Row indices change here, so any queued re-key refers to the old space.
  pendingEqReinsert.clear();
  equations.clear();
  eqiters.assign(model->num_row_, equations.end());
  eqReinsertPending.assign(model->num_row_, 0);
  pendingEqKey.assign(model->num_row_, 0);
  for (HighsInt i = 0; i != model->num_row_; ++i) {
    if (isEquation(i)) eqiters[i] = equations.emplace(rowsize[i], i).first;
  }

  // Remap the complementarity pair vectors to the shrunk indices so that
  // complementarityBoundTighten (which iterates them during presolve) keeps
  // referring to the correct columns/rows. A pair whose member was removed is
  // dropped (its complementarity is trivially satisfied). The final
  // presolved-model pairs are rebuilt from the original model in
  // remapComplementarityPairs, so this only needs to keep in-presolve state
  // consistent.
  if (!model->bilevel_.pairs.empty()) {
    std::vector<HighsLp::HighsComplementarityPair> remapped;
    remapped.reserve(model->bilevel_.pairs.size());
    for (const auto& pair : model->bilevel_.pairs) {
      const HighsInt ns = newColIndex[pair.first];
      const HighsInt nl = newColIndex[pair.second];
      // carry at_upper/bound_val: the bound side and reference bound are
      // properties of the pair, not of the index space
      if (ns != -1 && nl != -1) {
        remapped.push_back({ns, nl, pair.at_upper, pair.bound_val});
      } else {
        // Every RESOLVED pair was already removed by the committing release
        // above, so a pair still here whose member vanished was deleted
        // WITHOUT a resolution -- the complementarity constraint is gone and
        // the model is relaxed.  Say so, with the same wording as the
        // row-pair release in dropResolvedComplementarityPairs; dropping it
        // in silence is how a substitution or duplicate-column merge that
        // bypassed removeFixedCol turns into a wrong "proven optimal".
        // kError, not kWarning, matching the removed-unresolved verdict in
        // dropResolvedComplementarityPairs: this release genuinely relaxes
        // the model.  (highsLogUser gates the two levels identically, so
        // this buys the greppable prefix and the "defect, not note" reading,
        // not different filtering.)
        highsLogUser(options->log_options, HighsLogType::kError,
                     "complementarity column pair (primal col %d, dual col "
                     "%d) released because a member was deleted without a "
                     "recorded resolution; model may be relaxed\n",
                     (int)pair.first, (int)pair.second);
      }
    }
    model->bilevel_.pairs = std::move(remapped);
  }
  if (!model->bilevel_.row_pairs.empty()) {
    std::vector<HighsLp::HighsComplementarityRowPair> remapped;
    remapped.reserve(model->bilevel_.row_pairs.size());
    for (const auto& pair : model->bilevel_.row_pairs) {
      const HighsInt nr = newRowIndex[pair.first];
      const HighsInt nl = newColIndex[pair.second];
      // carry at_upper/bound_val: the side is a property of the pair, not of
      // the index space (bound_val may be stale in-presolve -- see the
      // struct's docs -- and is re-synced on presolve exit)
      if (nr != -1 && nl != -1) {
        remapped.push_back({nr, nl, pair.at_upper, pair.bound_val});
      } else {
        // Same argument as the column-pair loop above, kError included.
        highsLogUser(options->log_options, HighsLogType::kError,
                     "complementarity row pair (row %d, dual col %d) released "
                     "because a member was deleted without a recorded "
                     "resolution; model may be relaxed\n",
                     (int)pair.first, (int)pair.second);
      }
    }
    model->bilevel_.row_pairs = std::move(remapped);
  }
  if (mipsolver != nullptr) {
    mipsolver->mipdata_->rowMatrixSet = false;
    mipsolver->mipdata_->objectiveFunction = HighsObjectiveFunction(*mipsolver);
    mipsolver->mipdata_->getDomain() = HighsDomain(*mipsolver);
    mipsolver->mipdata_->cliquetable.rebuild(model->num_col_, postsolve_stack,
                                             mipsolver->mipdata_->getDomain(),
                                             newColIndex, newRowIndex);
    presolveCliqueTable.rebuild(mipsolver->mipdata_->cliquetable);
    mipsolver->mipdata_->implications.rebuild(model->num_col_, newColIndex,
                                              newRowIndex);
    mipsolver->mipdata_->getCutPool() =
        HighsCutPool(mipsolver->model_->num_col_,
                     mipsolver->options_mip_->mip_pool_age_limit,
                     mipsolver->options_mip_->mip_pool_soft_limit, 0);
    mipsolver->mipdata_->getConflictPool() =
        HighsConflictPool(5 * mipsolver->options_mip_->mip_pool_age_limit,
                          mipsolver->options_mip_->mip_pool_soft_limit);

    for (HighsInt i = 0; i != oldNumCol; ++i)
      if (newColIndex[i] != -1) numProbes[newColIndex[i]] = numProbes[i];

    mipsolver->mipdata_->debugSolution.shrink(newColIndex);
    numProbes.resize(model->num_col_);
  }
  // The deleted-row verdicts are keyed by OLD row indices; the pairs they
  // belonged to were released/dropped above, so clear rather than remap --
  // stale entries would alias new rows and mis-key the "model may be
  // relaxed" diagnostic in dropResolvedComplementarityPairs.
  complRowDeletedResolved.clear();
  // Need to set the constraint matrix dimensions
  model->setMatrixDimensions();
  // Need to reset current number of deleted rows and columns in logging
  analysis_.resetNumDeleted();
  return Result::kOk;
}

void HPresolve::addToMatrix(const HighsInt row, const HighsInt col,
                            const double val) {
  HighsInt pos = findNonzero(row, col);

  markChangedRow(row);
  markChangedCol(col);

  if (pos == -1) {
    if (freeslots.empty()) {
      pos = static_cast<HighsInt>(Avalue.size());
      Avalue.push_back(val);
      Arow.push_back(row);
      Acol.push_back(col);
      Anext.push_back(-1);
      Aprev.push_back(-1);
      ARleft.push_back(-1);
      ARright.push_back(-1);
    } else {
      pos = freeslots.back();
      freeslots.pop_back();
      Avalue[pos] = val;
      Arow[pos] = row;
      Acol[pos] = col;
      Aprev[pos] = -1;
    }

    link(pos);
    matrixNonZeroChanged(row, col, 0.0, val, false, false);

  } else {
    double sum = Avalue[pos] + val;
    if (std::abs(sum) <= options->small_matrix_value) {
      unlink(pos);
    } else {
      matrixNonZeroChanged(row, col, Avalue[pos], sum, false, false);
      Avalue[pos] = sum;
    }
  }
}

bool HPresolve::addToMatrix(
    HighsPostsolveStack& postsolve_stack, const std::vector<double>& row_lower,
    const std::vector<double>& row_upper,
    const std::vector<std::vector<HighsInt>>& row_indices,
    const std::vector<std::vector<double>>& row_values) {
  // update number of rows
  HighsInt num_rows = static_cast<HighsInt>(row_indices.size());
  if (num_rows == 0) return true;
  HighsInt oldNumRows = model->num_row_;
  model->num_row_ += num_rows;
  model->a_matrix_.num_row_ += num_rows;

  // resize postsolve vectors
  postsolve_stack.appendRowsToModel(num_rows);

  // add row bounds
  model->row_lower_.insert(model->row_lower_.end(), row_lower.begin(),
                           row_lower.end());
  model->row_upper_.insert(model->row_upper_.end(), row_upper.begin(),
                           row_upper.end());

  // initialise row sizes
  if (!okResize(rowroot, model->num_row_, HighsInt{-1})) return false;
  if (!okResize(rowsize, model->num_row_, HighsInt{0})) return false;
  if (!okResize(rowsizeInteger, model->num_row_, HighsInt{0})) return false;
  if (!okResize(rowsizeImplInt, model->num_row_, HighsInt{0})) return false;
  if (!okResize(rowsizeSingleton, model->num_row_, HighsInt{0})) return false;

  // initialise row duals
  if (!okResize(rowDualLower, model->num_row_, -kHighsInf)) return false;
  if (!okResize(rowDualUpper, model->num_row_, kHighsInf)) return false;
  for (HighsInt i = oldNumRows; i < model->num_row_; i++) {
    if (model->row_lower_[i] == -kHighsInf) rowDualUpper[i] = 0;
    if (model->row_upper_[i] == kHighsInf) rowDualLower[i] = 0;
  }

  // initialise implied row duals
  if (!okResize(implRowDualLower, model->num_row_, -kHighsInf)) return false;
  if (!okResize(implRowDualUpper, model->num_row_, kHighsInf)) return false;
  if (!okResize(rowDualLowerSource, model->num_row_, HighsInt{-1}))
    return false;
  if (!okResize(rowDualUpperSource, model->num_row_, HighsInt{-1}))
    return false;
  if (!okResize(colImplSourceByRow, model->num_row_, std::set<HighsInt>{}))
    return false;

  // initialise flags
  if (!okResize(changedRowFlag, model->num_row_, uint8_t{0})) return false;
  if (!okResize(rowDeleted, model->num_row_, uint8_t{0})) return false;
  if (!okResize(singleEquationChecked, model->num_row_, uint8_t{0}))
    return false;

  // initialise row names
  if (!okResize(model->row_names_, model->num_row_, std::string{}))
    return false;

  // resize vector for equations
  if (!okResize(eqiters, model->num_row_, equations.end())) return false;

  // resize vectors for implied row bounds
  impliedRowBounds.setNumSums(model->num_row_);

  // set bound arrays again (pointers may get invalidated by reallocation)
  impliedDualRowBounds.setBoundArrays(
      rowDualLower.data(), rowDualUpper.data(), implRowDualLower.data(),
      implRowDualUpper.data(), rowDualLowerSource.data(),
      rowDualUpperSource.data());

  if (mipsolver != nullptr)
    mipsolver->mipdata_->implications.resize(mipsolver->numCol(),
                                             mipsolver->numRow());

  for (HighsInt i = 0; i < num_rows; i++) {
    // new row index
    HighsInt row = oldNumRows + i;

    // add non-zeros
    for (size_t j = 0; j < row_indices[i].size(); j++)
      addToMatrix(row, row_indices[i][j], row_values[i][j]);

    // add row singleton
    if (rowsize[row] == 1) singletonRows.push_back(row);

    // add equation
    if (isEquation(row))
      eqiters[row] = equations.emplace(rowsize[row], row).first;
  }

  return true;
}

bool HPresolve::addToMatrix(HighsPostsolveStack& postsolve_stack,
                            double row_lower, double row_upper,
                            const std::vector<HighsInt>& row_indices,
                            const std::vector<double>& row_values) {
  return addToMatrix(postsolve_stack, std::vector<double>{row_lower},
                     std::vector<double>{row_upper},
                     std::vector<std::vector<HighsInt>>{row_indices},
                     std::vector<std::vector<double>>{row_values});
}

HighsTripletListSlice HPresolve::getColumnVector(HighsInt col) const {
  return HighsTripletListSlice(Arow.data(), Avalue.data(), Anext.data(),
                               colhead[col]);
}

HighsTripletTreeSlicePreOrder HPresolve::getRowVector(HighsInt row) const {
  return HighsTripletTreeSlicePreOrder(
      Acol.data(), Avalue.data(), ARleft.data(), ARright.data(), rowroot[row]);
}

HighsTripletTreeSliceInOrder HPresolve::getSortedRowVector(HighsInt row) const {
  return HighsTripletTreeSliceInOrder(Acol.data(), Avalue.data(), ARleft.data(),
                                      ARright.data(), rowroot[row]);
}

void HPresolve::markRowDeleted(HighsInt row) {
  assert(!analysis_.logging_on_);
  assert(!rowDeleted[row]);

  // remove equations from set of equations
  if (isEquation(row) && eqiters[row] != equations.end()) {
    equations.erase(eqiters[row]);
    eqiters[row] = equations.end();
  }

  // prevents row from being added to change vector
  complC5TouchRow(row);
  changedRowFlag[row] = true;
  rowDeleted[row] = true;
  ++numDeletedRows;
  resetSingleEquationChecked(row);
}

void HPresolve::markColDeleted(HighsInt col) {
  assert(!analysis_.logging_on_);
  assert(!colDeleted[col]);

  // prevents col from being added to change vector
  complC5TouchCol(col);
  changedColFlag[col] = true;
  colDeleted[col] = true;
  ++numDeletedCols;
  if (col == model->fme_obj_col_) model->fme_obj_col_ = -1;
  if (mipsolver != nullptr && mipsolver->mipdata_->cliquesExtracted) {
    presolveCliqueTable.eliminateCol(col);
  }
}

HPresolve::Result HPresolve::changeColUpper(HighsInt col, double newUpper) {
  if (model->integrality_[col] != HighsVarType::kContinuous) {
    newUpper = std::floor(newUpper + primal_feastol);
    if (newUpper == model->col_upper_[col]) return Result::kOk;
  }

  double oldUpper = model->col_upper_[col];
  model->col_upper_[col] = newUpper;

  // a tighter upper bound may no longer be strictly implied; then the <= side
  // of the dual constraint is lost
  resetRowDualImpliedBoundsIfDualSideLost(col, false);

  HPRESOLVE_CHECKED_CALL(checkColBounds(col));

  for (const HighsSliceNonzero& nonzero : getColumnVector(col)) {
    impliedRowBounds.updatedVarUpper(nonzero.index(), col, nonzero.value(),
                                     oldUpper);
    markChangedRow(nonzero.index());
  }
  if (mipsolver != nullptr &&
      model->col_lower_[col] == model->col_upper_[col]) {
    HPRESOLVE_CHECKED_CALL(
        updateCliqueTableFixedCol(col, model->col_lower_[col]));
  }
  return Result::kOk;
}

HPresolve::Result HPresolve::changeColLower(HighsInt col, double newLower) {
  if (model->integrality_[col] != HighsVarType::kContinuous) {
    newLower = std::ceil(newLower - primal_feastol);
    if (newLower == model->col_lower_[col]) return Result::kOk;
  }

  double oldLower = model->col_lower_[col];
  model->col_lower_[col] = newLower;

  // a tighter lower bound may no longer be strictly implied; then the >= side
  // of the dual constraint is lost
  resetRowDualImpliedBoundsIfDualSideLost(col, true);

  HPRESOLVE_CHECKED_CALL(checkColBounds(col));

  for (const HighsSliceNonzero& nonzero : getColumnVector(col)) {
    impliedRowBounds.updatedVarLower(nonzero.index(), col, nonzero.value(),
                                     oldLower);
    markChangedRow(nonzero.index());
  }
  if (mipsolver != nullptr &&
      model->col_lower_[col] == model->col_upper_[col]) {
    HPRESOLVE_CHECKED_CALL(
        updateCliqueTableFixedCol(col, model->col_lower_[col]));
  }
  return Result::kOk;
}

HPresolve::Result HPresolve::changeColBounds(HighsInt col, double newLower,
                                             double newUpper) {
  if (newLower > model->col_upper_[col]) {
    // change upper bound first
    HPRESOLVE_CHECKED_CALL(changeColUpper(col, newUpper));
    HPRESOLVE_CHECKED_CALL(changeColLower(col, newLower));
  } else {
    // change lower bound first
    HPRESOLVE_CHECKED_CALL(changeColLower(col, newLower));
    HPRESOLVE_CHECKED_CALL(changeColUpper(col, newUpper));
  }
  return Result::kOk;
}

HPresolve::Result HPresolve::checkColBounds(HighsInt col, bool* isFixed) {
  assert(!colDeleted[col]);
  double boundDiff = model->col_upper_[col] - model->col_lower_[col];
  if (isFixed != nullptr) *isFixed = false;
  if (boundDiff <= primal_feastol &&
      (boundDiff <= options->small_matrix_value ||
       getMaxAbsColVal(col) * boundDiff <= primal_feastol)) {
    // check for primal infeasibility
    if (boundDiff < -primal_feastol) return Result::kPrimalInfeasible;
    // check for unboundedness
    if (std::abs(model->col_lower_[col]) == kHighsInf)
      return Result::kDualInfeasible;
    // column is fixed
    if (isFixed != nullptr) *isFixed = true;
  }
  return Result::kOk;
}

void HPresolve::changeRowDualUpper(HighsInt row, double newUpper) {
  double oldUpper = rowDualUpper[row];
  rowDualUpper[row] = newUpper;

  // printf("tightening upper bound of column %" HIGHSINT_FORMAT " from %.15g to
  // %.15g\n", col,
  //        oldUpper, newUpper);
  for (const HighsSliceNonzero& nonzero : getRowVector(row)) {
    impliedDualRowBounds.updatedVarUpper(nonzero.index(), row, nonzero.value(),
                                         oldUpper);
    markChangedCol(nonzero.index());
  }
}

void HPresolve::changeRowDualLower(HighsInt row, double newLower) {
  double oldLower = rowDualLower[row];
  rowDualLower[row] = newLower;
  // printf("tightening lower bound of column %" HIGHSINT_FORMAT " from %.15g to
  // %.15g\n", col,
  //        oldLower, newLower);

  for (const HighsSliceNonzero& nonzero : getRowVector(row)) {
    impliedDualRowBounds.updatedVarLower(nonzero.index(), row, nonzero.value(),
                                         oldLower);
    markChangedCol(nonzero.index());
  }
}

void HPresolve::changeImplColUpper(HighsInt col, double newUpper,
                                   HighsInt originRow) {
  // Do not record implied bounds for a complementarity member. The LP
  // relaxation omits complementarity, so an implied bound on a member
  // (slack/dual) can be invalid; recording it lets downstream reductions treat
  // the member as implied-free / push its bound, ultimately fixing it or
  // collapsing the (KKT) row it lives in. Member bounds are managed only by
  // complementarityBoundTighten. See hasComplementarity().
  if (hasComplementarity() && isComplMember(col)) return;
  double oldImplUpper = implColUpper[col];
  HighsInt oldUpperSource = colUpperSource[col];
  if (oldImplUpper >= model->col_upper_[col] - primal_feastol &&
      newUpper < model->col_upper_[col] - primal_feastol) {
    // the dual constraint can be considered a >= constraint and was free, or a
    // <= constraint before
    markChangedCol(col);
  }
  // the column becomes implied free if its lower bound is implied and the new
  // implied bound implies its upper bound, which was not implied before
  bool newImpliedFree = isLowerImplied(col) && !isUpperImplied(col) &&
                        isUpperImplied(col, newUpper);

  // remember the source of this upper bound, so that we can correctly identify
  // weak domination
  if (oldUpperSource != originRow) {
    if (oldUpperSource != -1 && oldUpperSource != colLowerSource[col])
      colImplSourceByRow[oldUpperSource].erase(col);
    if (originRow != -1) colImplSourceByRow[originRow].emplace(col);

    colUpperSource[col] = originRow;
  }

  // update implied bound
  implColUpper[col] = newUpper;

  // if the implied upper bound was relaxed, the upper bound may no longer be
  // strictly implied; then the <= side of the dual constraint is lost
  resetRowDualImpliedBoundsIfDualSideLost(col, false);

  // if the old and the new implied bound are not better than the upper bound,
  // nothing needs to be updated
  if (!newImpliedFree &&
      std::min(oldImplUpper, newUpper) >= model->col_upper_[col])
    return;

  for (const HighsSliceNonzero& nonzero : getColumnVector(col)) {
    impliedRowBounds.updatedImplVarUpper(nonzero.index(), col, nonzero.value(),
                                         oldImplUpper, oldUpperSource);
    if (newImpliedFree && isDualImpliedFree(nonzero.index()))
      substitutionOpportunities.emplace_back(nonzero.index(), col);

    markChangedRow(nonzero.index());
  }
}

void HPresolve::changeImplColLower(HighsInt col, double newLower,
                                   HighsInt originRow) {
  // See changeImplColUpper: never record implied bounds for a complementarity
  // member (they can be invalid under complementarity and drive it empty/fixed).
  if (hasComplementarity() && isComplMember(col)) return;
  double oldImplLower = implColLower[col];
  HighsInt oldLowerSource = colLowerSource[col];
  if (oldImplLower <= model->col_lower_[col] + primal_feastol &&
      newLower > model->col_lower_[col] + primal_feastol) {
    // the dual constraint can additionally be considered a <= constraint and
    // was free, or a >= constraint before
    markChangedCol(col);
  }
  // the column becomes implied free if its upper bound is implied and the new
  // implied bound implies its lower bound, which was not implied before
  bool newImpliedFree = isUpperImplied(col) && !isLowerImplied(col) &&
                        isLowerImplied(col, newLower);

  // remember the source of this lower bound, so that we can correctly identify
  // weak domination
  if (oldLowerSource != originRow) {
    if (oldLowerSource != -1 && oldLowerSource != colUpperSource[col])
      colImplSourceByRow[oldLowerSource].erase(col);
    if (originRow != -1) colImplSourceByRow[originRow].emplace(col);

    colLowerSource[col] = originRow;
  }

  // update implied bound
  implColLower[col] = newLower;

  // if the implied lower bound was relaxed, the lower bound may no longer be
  // strictly implied; then the >= side of the dual constraint is lost
  resetRowDualImpliedBoundsIfDualSideLost(col, true);

  // if the old and the new implied bound are not better than the lower bound,
  // nothing needs to be updated
  if (!newImpliedFree &&
      std::max(oldImplLower, newLower) <= model->col_lower_[col])
    return;

  for (const HighsSliceNonzero& nonzero : getColumnVector(col)) {
    impliedRowBounds.updatedImplVarLower(nonzero.index(), col, nonzero.value(),
                                         oldImplLower, oldLowerSource);
    if (newImpliedFree && isDualImpliedFree(nonzero.index()))
      substitutionOpportunities.emplace_back(nonzero.index(), col);

    markChangedRow(nonzero.index());
  }
}

void HPresolve::changeImplRowDualUpper(HighsInt row, double newUpper,
                                       HighsInt originCol) {
  double oldImplUpper = implRowDualUpper[row];
  HighsInt oldUpperSource = rowDualUpperSource[row];

  // mark the row as changed if the row dual becomes negative: then the row is
  // an implied equation at its upper bound, or the problem is dual infeasible
  // if the row has no upper bound (see rowPresolve)
  if (oldImplUpper >= -options->dual_feasibility_tolerance &&
      newUpper < -options->dual_feasibility_tolerance)
    markChangedRow(row);

  // the row becomes dual implied free if it was not dual implied free before
  // and the new implied bound implies that the row dual is non-positive; then
  // implied free columns in the row are substitution candidates. note that
  // this includes ranged rows, and never holds for free rows, which cannot be
  // dual implied free
  bool newDualImplied =
      !isDualImpliedFree(row) && isDualImpliedLeq(row, newUpper);

  // remember the source of this upper bound, so that we can correctly identify
  // weak domination
  if (oldUpperSource != originCol) {
    if (oldUpperSource != -1 && oldUpperSource != rowDualLowerSource[row])
      implRowDualSourceByCol[oldUpperSource].erase(row);
    if (originCol != -1) implRowDualSourceByCol[originCol].emplace(row);

    rowDualUpperSource[row] = originCol;
  }

  // update implied bound
  implRowDualUpper[row] = newUpper;

  // nothing needs to be updated
  if (!newDualImplied && std::min(oldImplUpper, newUpper) >= rowDualUpper[row])
    return;

  for (const HighsSliceNonzero& nonzero : getRowVector(row)) {
    impliedDualRowBounds.updatedImplVarUpper(
        nonzero.index(), row, nonzero.value(), oldImplUpper, oldUpperSource);
    markChangedCol(nonzero.index());

    if (newDualImplied && isImpliedFree(nonzero.index()))
      substitutionOpportunities.emplace_back(row, nonzero.index());
  }
}

void HPresolve::changeImplRowDualLower(HighsInt row, double newLower,
                                       HighsInt originCol) {
  double oldImplLower = implRowDualLower[row];
  HighsInt oldLowerSource = rowDualLowerSource[row];

  // mark the row as changed if the row dual becomes positive: then the row is
  // an implied equation at its lower bound, or the problem is dual infeasible
  // if the row has no lower bound (see rowPresolve)
  if (oldImplLower <= options->dual_feasibility_tolerance &&
      newLower > options->dual_feasibility_tolerance)
    markChangedRow(row);

  // the row becomes dual implied free if it was not dual implied free before
  // and the new implied bound implies that the row dual is non-negative; then
  // implied free columns in the row are substitution candidates. note that
  // this includes ranged rows, and never holds for free rows, which cannot be
  // dual implied free
  bool newDualImplied =
      !isDualImpliedFree(row) && isDualImpliedGeq(row, newLower);

  // remember the source of this lower bound, so that we can correctly identify
  // weak domination
  if (oldLowerSource != originCol) {
    if (oldLowerSource != -1 && oldLowerSource != rowDualUpperSource[row])
      implRowDualSourceByCol[oldLowerSource].erase(row);
    if (originCol != -1) implRowDualSourceByCol[originCol].emplace(row);

    rowDualLowerSource[row] = originCol;
  }

  // update implied bound
  implRowDualLower[row] = newLower;

  // nothing needs to be updated
  if (!newDualImplied && std::max(oldImplLower, newLower) <= rowDualLower[row])
    return;

  for (const HighsSliceNonzero& nonzero : getRowVector(row)) {
    impliedDualRowBounds.updatedImplVarLower(
        nonzero.index(), row, nonzero.value(), oldImplLower, oldLowerSource);
    markChangedCol(nonzero.index());

    if (newDualImplied && isImpliedFree(nonzero.index()))
      substitutionOpportunities.emplace_back(row, nonzero.index());
  }
}

HPresolve::Result HPresolve::scaleMIP(HighsPostsolveStack& postsolve_stack) {
  for (HighsInt i = 0; i < model->num_row_; ++i) {
    if (rowDeleted[i] || rowsize[i] < 1 ||
        rowsizeInteger[i] + rowsizeImplInt[i] == rowsize[i])
      continue;
    storeRow(i);

    double maxAbsVal = 0.0;

    for (size_t j = 0; j < rowpositions.size(); ++j) {
      HighsInt nzPos = rowpositions[j];
      if (model->integrality_[Acol[nzPos]] != HighsVarType::kContinuous)
        continue;

      maxAbsVal = std::max(std::abs(Avalue[nzPos]), maxAbsVal);
    }

    assert(maxAbsVal != 0.0);

    double scale = std::exp2(std::round(-std::log2(maxAbsVal)));
    if (scale == 1.0) continue;

    if (model->row_upper_[i] == kHighsInf) scale = -scale;

    scaleStoredRow(i, scale);
  }

  for (HighsInt i = 0; i < model->num_col_; ++i) {
    if (colDeleted[i] || colsize[i] < 1 ||
        model->integrality_[i] != HighsVarType::kContinuous)
      continue;
    // A bound-aware pair's reference bound (bound_val) is a snapshot in
    // this column's ORIGINAL units.  A pure scaling changes the units but
    // -- deliberately -- not origColZeroSetChanged, so the remap would
    // carry a bound_val that no longer means the column's bound: the
    // propagation/branching pins would then act at the wrong value.  Skip
    // such primals; zero-bound members are scale-invariant and stay
    // eligible.
    if (i < (HighsInt)colBoundPairPrimal.size() && colBoundPairPrimal[i])
      continue;

    double maxAbsVal = 0;

    for (const HighsSliceNonzero& nonz : getColumnVector(i)) {
      maxAbsVal = std::max(std::abs(nonz.value()), maxAbsVal);
    }

    double scale = std::exp2(std::round(-std::log2(maxAbsVal)));
    if (scale == 1.0) continue;

    HPRESOLVE_CHECKED_CALL(transformColumn(postsolve_stack, i, scale, 0.0));
  }
  return Result::kOk;
}

void HPresolve::getRowPositions(HighsInt row,
                                std::vector<HighsInt>& myrowpositions) const {
  myrowpositions.clear();

  auto rowvector = getSortedRowVector(row);
  for (auto rowiter = rowvector.begin(); rowiter != rowvector.end(); ++rowiter)
    myrowpositions.push_back(rowiter.position());
  if (complTimingEnabled) {
    ++complTiming.nStoreRowCalls;
    complTiming.nStoreRowNz += (int64_t)myrowpositions.size();
  }
}

void HPresolve::storeRow(HighsInt row) { getRowPositions(row, rowpositions); }

HighsTripletPositionSlice HPresolve::getStoredRow() const {
  return HighsTripletPositionSlice(Acol.data(), Avalue.data(),
                                   rowpositions.data(), rowpositions.size());
}

bool HPresolve::okFromCSC(const std::vector<double>& Aval,
                          const std::vector<HighsInt>& Aindex,
                          const std::vector<HighsInt>& Astart) {
  Avalue.clear();
  Acol.clear();
  Arow.clear();

  freeslots.clear();
  if (!okAssign(colhead, model->num_col_, HighsInt{-1})) return false;
  if (!okAssign(rowroot, model->num_row_, HighsInt{-1})) return false;
  if (!okAssign(colsize, model->num_col_)) return false;
  if (!okAssign(rowsize, model->num_row_)) return false;
  if (!okAssign(rowsizeInteger, model->num_row_)) return false;
  if (!okAssign(rowsizeImplInt, model->num_row_)) return false;
  if (!okAssign(rowsizeSingleton, model->num_row_)) return false;

  impliedRowBounds.setNumSums(0);
  impliedDualRowBounds.setNumSums(0);
  impliedRowBounds.setBoundArrays(
      model->col_lower_.data(), model->col_upper_.data(), implColLower.data(),
      implColUpper.data(), colLowerSource.data(), colUpperSource.data());
  impliedRowBounds.setNumSums(model->num_row_);
  impliedDualRowBounds.setBoundArrays(
      rowDualLower.data(), rowDualUpper.data(), implRowDualLower.data(),
      implRowDualUpper.data(), rowDualLowerSource.data(),
      rowDualUpperSource.data());
  impliedDualRowBounds.setNumSums(model->num_col_);

  HighsInt ncol = static_cast<HighsInt>(Astart.size()) - 1;
  assert(static_cast<size_t>(ncol) == colhead.size());
  HighsInt nnz = static_cast<HighsInt>(Aval.size());

  Avalue = Aval;
  if (!okReserve(Acol, nnz)) return false;
  if (!okReserve(Arow, nnz)) return false;

  for (HighsInt i = 0; i != ncol; ++i) {
    HighsInt collen = Astart[i + 1] - Astart[i];
    Acol.insert(Acol.end(), collen, i);
    Arow.insert(Arow.end(), Aindex.begin() + Astart[i],
                Aindex.begin() + Astart[i + 1]);
  }

  if (!okResize(Anext, nnz)) return false;
  if (!okResize(Aprev, nnz)) return false;
  if (!okResize(ARleft, nnz)) return false;
  if (!okResize(ARright, nnz)) return false;
  // matrixNonZeroChanged cannot be used here: after shrinkProblem,
  // implied bound source sets are non-empty and resets would destroy
  // preserved implied bounds
  for (HighsInt pos = 0; pos != nnz; ++pos) {
    link(pos);
    impliedRowBounds.add(Arow[pos], Acol[pos], Avalue[pos]);
    impliedDualRowBounds.add(Acol[pos], Arow[pos], Avalue[pos]);
  }

  if (equations.empty()) {
    pendingEqReinsert.clear();
    try {
      eqiters.assign(model->num_row_, equations.end());
      eqReinsertPending.assign(model->num_row_, 0);
      pendingEqKey.assign(model->num_row_, 0);
    } catch (const std::bad_alloc& e) {
      printf("HPresolve::okFromCSC eqiters.assign fails with %s\n", e.what());
      return false;
    }
    for (HighsInt i = 0; i != model->num_row_; ++i) {
      // register equation
      if (isEquation(i)) eqiters[i] = equations.emplace(rowsize[i], i).first;
    }
  }
  return true;
}

bool HPresolve::okFromCSR(const std::vector<double>& ARval,
                          const std::vector<HighsInt>& ARindex,
                          const std::vector<HighsInt>& ARstart) {
  Avalue.clear();
  Acol.clear();
  Arow.clear();

  freeslots.clear();
  if (!okAssign(colhead, model->num_col_, HighsInt{-1})) return false;
  if (!okAssign(rowroot, model->num_row_, HighsInt{-1})) return false;
  if (!okAssign(colsize, model->num_col_)) return false;
  if (!okAssign(rowsize, model->num_row_)) return false;
  if (!okAssign(rowsizeInteger, model->num_row_)) return false;
  if (!okAssign(rowsizeImplInt, model->num_row_)) return false;
  if (!okAssign(rowsizeSingleton, model->num_row_)) return false;

  impliedRowBounds.setNumSums(0);
  impliedDualRowBounds.setNumSums(0);
  impliedRowBounds.setBoundArrays(
      model->col_lower_.data(), model->col_upper_.data(), implColLower.data(),
      implColUpper.data(), colLowerSource.data(), colUpperSource.data());
  impliedRowBounds.setNumSums(model->num_row_);
  impliedDualRowBounds.setBoundArrays(
      rowDualLower.data(), rowDualUpper.data(), implRowDualLower.data(),
      implRowDualUpper.data(), rowDualLowerSource.data(),
      rowDualUpperSource.data());
  impliedDualRowBounds.setNumSums(model->num_col_);

  HighsInt nrow = static_cast<HighsInt>(ARstart.size()) - 1;
  assert(static_cast<size_t>(nrow) == rowroot.size());
  HighsInt nnz = static_cast<HighsInt>(ARval.size());

  Avalue = ARval;
  if (!okReserve(Acol, nnz)) return false;
  if (!okReserve(Arow, nnz)) return false;
  //  entries.reserve(nnz);

  for (HighsInt i = 0; i != nrow; ++i) {
    Arow.insert(Arow.end(), ARstart[i + 1] - ARstart[i], i);
    Acol.insert(Acol.end(), ARindex.begin() + ARstart[i],
                ARindex.begin() + ARstart[i + 1]);
  }

  if (!okResize(Anext, nnz)) return false;
  if (!okResize(Aprev, nnz)) return false;
  if (!okResize(ARleft, nnz)) return false;
  if (!okResize(ARright, nnz)) return false;
  // matrixNonZeroChanged cannot be used here: after shrinkProblem,
  // implied bound source sets are non-empty and resets would destroy
  // preserved implied bounds
  for (HighsInt pos = 0; pos != nnz; ++pos) {
    link(pos);
    impliedRowBounds.add(Arow[pos], Acol[pos], Avalue[pos]);
    impliedDualRowBounds.add(Acol[pos], Arow[pos], Avalue[pos]);
  }

  if (equations.empty()) {
    pendingEqReinsert.clear();
    try {
      eqiters.assign(nrow, equations.end());
      eqReinsertPending.assign(nrow, 0);
      pendingEqKey.assign(nrow, 0);
    } catch (const std::bad_alloc& e) {
      printf("HPresolve::okFromCSR eqiters.assign fails with %s\n", e.what());
      return false;
    }
    for (HighsInt i = 0; i != nrow; ++i) {
      // register equation
      if (isEquation(i)) eqiters[i] = equations.emplace(rowsize[i], i).first;
    }
  }
  return true;
}

void HPresolve::reinsertEquation(HighsInt row) {
  if (complTimingEnabled) ++complTiming.nReinsertEq;
  // check if this is an equation row and it now has a different size: the
  // key to compare is the one the eager path would hold, which is a queued
  // re-key while one is pending
  if (isEquation(row) && eqiters[row] != equations.end() &&
      (eqDeferActive && eqReinsertPending[row] ? pendingEqKey[row]
                                               : eqiters[row]->first) !=
          rowsize[row]) {
    // Outside a reader, only remember that this row's key is stale: the same
    // dense row is re-keyed thousands of times while a column batch is being
    // removed, and only the last state is ever observed.  See the comment on
    // pendingEqReinsert in HPresolve.h.  The batching must never change the
    // presolved model.
    if (eqDeferActive) {
      // Last write wins, exactly as the eager path's last erase+insert would.
      pendingEqKey[row] = rowsize[row];
      if (!eqReinsertPending[row]) {
        eqReinsertPending[row] = 1;
        pendingEqReinsert.push_back(row);
      }
      return;
    }
    if (complTimingEnabled) ++complTiming.nReinsertEqDone;
    // if that is the case reinsert it into the equation set that is ordered
    // by sparsity
    equations.erase(eqiters[row]);
    eqiters[row] = equations.emplace(rowsize[row], row).first;
  }
}

void HPresolve::flushEquationReinserts() {
  if (pendingEqReinsert.empty()) return;
  for (HighsInt row : pendingEqReinsert) {
    if (row < 0 || row >= (HighsInt)eqReinsertPending.size()) continue;
    eqReinsertPending[row] = 0;
    // Replay the queued key, NOT the current rowsize, and do not re-test
    // isEquation/rowDeleted: those are properties of flush time, whereas the
    // eager path decided at re-key time.  A row deleted since it was queued
    // was erased from the set by markRowDeleted, which also reset its
    // iterator to end(), so the first test covers deletion; a row re-keyed
    // back to its stored size is caught by the second.  Both are no-ops here
    // exactly as they would be for the eager version.
    if (eqiters[row] == equations.end()) continue;
    if (eqiters[row]->first == pendingEqKey[row]) continue;
    if (complTimingEnabled) ++complTiming.nReinsertEqDone;
    equations.erase(eqiters[row]);
    eqiters[row] = equations.emplace(pendingEqKey[row], row).first;
  }
  pendingEqReinsert.clear();
}

HPresolve::Result HPresolve::transformColumn(
    HighsPostsolveStack& postsolve_stack, HighsInt col, double scale,
    double constant) {
  // replace column x by x = scale * x' + constant
  if (mipsolver != nullptr)
    mipsolver->mipdata_->implications.columnTransformed(col, scale, constant);

  // Record template-support transforms for the merge veto (review finding
  // C1): a duplicate-column merge AFTER this transform is unrescuable by
  // the pair rewrite (the captured merged variable lives in transformed
  // space).  Only tracked once the veto index is built and active, so the
  // set stays empty on non-template instances.
  ensureSdTplVetoIndex();
  if (sdTplVetoActive) {
    const HighsInt oc = postsolve_stack.getOrigColIndex(col);
    if (sdTplCoef.count(oc) || sdTplUcolLink.count(oc))
      sdTplTransformedCol.insert(oc);
  }

  postsolve_stack.linearTransform(col, scale, constant);

  // new variable x' has the following bounds:
  // scale > 0 --> (lb - constant) / scale <= x' <= (ub - constant) / scale
  // scale < 0 --> (ub - constant) / scale <= x' <= (lb - constant) / scale
  // each matrix coefficient a will be replaced by scale * a and, therefore, the
  // contributions to the constraint activities will change as follows:
  // a * lb --> (a * scale) * (lb - constant) / scale = a * (lb - constant)
  // a * ub --> (a * scale) * (ub - constant) / scale = a * (ub - constant).
  // therefore, for now the scaling can be neglected and the bounds on
  // constraint activities can be updated using the constant term.
  if (constant != 0.0) {
    double oldLower = model->col_lower_[col];
    double oldUpper = model->col_upper_[col];
    model->col_upper_[col] -= constant;
    model->col_lower_[col] -= constant;

    for (const HighsSliceNonzero& nonzero : getColumnVector(col)) {
      impliedRowBounds.updatedVarLower(nonzero.index(), col, nonzero.value(),
                                       oldLower);
      impliedRowBounds.updatedVarUpper(nonzero.index(), col, nonzero.value(),
                                       oldUpper);
    }

    double oldImplLower = implColLower[col];
    double oldImplUpper = implColUpper[col];
    implColLower[col] -= constant;
    implColUpper[col] -= constant;

    for (const HighsSliceNonzero& nonzero : getColumnVector(col)) {
      impliedRowBounds.updatedImplVarLower(nonzero.index(), col,
                                           nonzero.value(), oldImplLower,
                                           colLowerSource[col]);
      impliedRowBounds.updatedImplVarUpper(nonzero.index(), col,
                                           nonzero.value(), oldImplUpper,
                                           colUpperSource[col]);
    }
  }

  // now apply the scaling, which does not change the contributions to the
  // implied row bounds, but requires adjusting the implied bounds of the
  // columns dual constraint
  impliedDualRowBounds.sumScaled(col, scale);

  double boundScale = 1.0 / scale;
  model->col_lower_[col] *= boundScale;
  model->col_upper_[col] *= boundScale;
  implColLower[col] *= boundScale;
  implColUpper[col] *= boundScale;

  if (scale < 0) {
    std::swap(model->col_lower_[col], model->col_upper_[col]);
    std::swap(implColLower[col], implColUpper[col]);
    std::swap(colLowerSource[col], colUpperSource[col]);
  }

  model->offset_ += model->col_cost_[col] * constant;
  model->col_cost_[col] *= scale;

  for (HighsInt coliter = colhead[col]; coliter != -1;
       coliter = Anext[coliter]) {
    double val = Avalue[coliter];
    Avalue[coliter] *= scale;
    HighsInt row = Arow[coliter];
    double rowConstant = val * constant;
    if (model->row_lower_[row] != -kHighsInf)
      model->row_lower_[row] -= rowConstant;
    if (model->row_upper_[row] != kHighsInf)
      model->row_upper_[row] -= rowConstant;
  }

  // finally, use utility methods for rounding scaled bounds of
  // integer-constrained variables and updating bounds on constraint activities
  // accordingly. this should not be done before the preceding bound updates
  // (scaling and swaps) and matrix updates. we rely on the integrality status
  // being already updated to the newly scaled column by the caller, if
  // necessary.
  if (model->integrality_[col] != HighsVarType::kContinuous)
    HPRESOLVE_CHECKED_CALL(
        changeColBounds(col, model->col_lower_[col], model->col_upper_[col]));

  markChangedCol(col);
  return Result::kOk;
}

void HPresolve::scaleRow(HighsInt row, double scale, bool integral) {
  storeRow(row);

  scaleStoredRow(row, scale, integral);
}

void HPresolve::scaleStoredRow(HighsInt row, double scale, bool integral) {
  // A row residual in presolved units is `scale` times the original one;
  // the MIP keeps the product per original row (issue #36: tolerances the
  // MIP applies in presolved units mean |1/scale| times more originally).
  if (mipsolver != nullptr && runPostsolveStack != nullptr &&
      (!model->bilevel_.pairs.empty() || !model->bilevel_.row_pairs.empty()))
    mipsolver->mipdata_->notePresolveRowScale(
        runPostsolveStack->getOrigRowIndex(row), scale);
  complC5TouchRow(row);
  model->row_upper_[row] *= scale;
  model->row_lower_[row] *= scale;
  implRowDualLower[row] /= scale;
  implRowDualUpper[row] /= scale;
  rowDualLower[row] /= std::copysign(1.0, scale);
  rowDualUpper[row] /= std::copysign(1.0, scale);

  for (size_t j = 0; j < rowpositions.size(); ++j) {
    Avalue[rowpositions[j]] *= scale;
    if (std::abs(Avalue[rowpositions[j]]) <= options->small_matrix_value)
      unlink(rowpositions[j]);
  }

  impliedRowBounds.sumScaled(row, scale);
  if (scale < 0) {
    std::swap(rowDualLower[row], rowDualUpper[row]);
    std::swap(implRowDualLower[row], implRowDualUpper[row]);
    std::swap(rowDualLowerSource[row], rowDualUpperSource[row]);
    std::swap(model->row_lower_[row], model->row_upper_[row]);
    // A negative scale swaps which row bound is which, so a complementarity
    // row pair's reference SIDE moves with it: flip at_upper (the pair's
    // residual, scaled by |scale|, is now measured from the other field).
    // The reference VALUE needs no lockstep here -- in-presolve consumers
    // read it live from the at_upper side, and bound_val is re-synced on
    // presolve exit (see HighsComplementarityRowPair).
    if (isComplRow(row))
      for (auto& rpair : model->bilevel_.row_pairs)
        if (rpair.first == row) rpair.at_upper = !rpair.at_upper;
  }

  if (integral) {
    if (model->row_upper_[row] != kHighsInf)
      model->row_upper_[row] =
          std::floor(model->row_upper_[row] + primal_feastol);
    if (model->row_lower_[row] != -kHighsInf)
      model->row_lower_[row] =
          std::ceil(model->row_lower_[row] - primal_feastol);
  }
}

void HPresolve::toCSC(std::vector<double>& Aval, std::vector<HighsInt>& Aindex,
                      std::vector<HighsInt>& Astart) {
  // set up the column starts using the column size array
  size_t numcol = colsize.size();
  Astart.resize(numcol + 1);
  HighsInt nnz = 0;
  for (size_t i = 0; i != numcol; ++i) {
    Astart[i] = nnz;
    nnz += colsize[i];
  }
  Astart[numcol] = nnz;

  // now setup the entries of the CSC matrix
  // we reuse the colsize array to count down to zero
  // for determining the position of each nonzero
  Aval.resize(nnz);
  Aindex.resize(nnz);
  size_t numslots = Avalue.size();
  assert(numslots - freeslots.size() == static_cast<size_t>(nnz));
  for (size_t i = 0; i != numslots; ++i) {
    if (Avalue[i] == 0.0) continue;
    assert(Acol[i] >= 0 && Acol[i] < model->num_col_);
    HighsInt pos = Astart[Acol[i] + 1] - colsize[Acol[i]];
    --colsize[Acol[i]];
    assert(colsize[Acol[i]] >= 0);
    Aval[pos] = Avalue[i];
    Aindex[pos] = Arow[i];
  }
}

HPresolve::Result HPresolve::doubletonEq(HighsPostsolveStack& postsolve_stack,
                                         HighsInt row,
                                         HighsPostsolveStack::RowType rowType) {
  assert(this->allow_rule_[kPresolveRuleDoubletonEquation]);
  const bool logging_on = analysis_.logging_on_;
  if (logging_on)
    analysis_.startPresolveRuleLog(kPresolveRuleDoubletonEquation);
  assert(!rowDeleted[row]);
  assert(rowsize[row] == 2);
  assert(isEquation(row));

  // printf("doubleton equation: ");
  // debugPrintRow(row);
  HighsInt nzPos1 = rowroot[row];
  HighsInt nzPos2 = ARright[nzPos1] != -1 ? ARright[nzPos1] : ARleft[nzPos1];

  auto colAtPos1Better = [&]() {
    if (model->integrality_[Acol[nzPos1]] == HighsVarType::kInteger) {
      if (model->integrality_[Acol[nzPos2]] == HighsVarType::kInteger) {
        // both columns integer. For substitution choose smaller absolute
        // coefficient value, or sparser column if values are equal
        if (std::fabs(Avalue[nzPos1]) <
            std::fabs(Avalue[nzPos2]) - options->small_matrix_value) {
          return true;
        } else if (std::fabs(Avalue[nzPos2]) <
                   std::fabs(Avalue[nzPos1]) - options->small_matrix_value) {
          return false;
        } else if (colsize[Acol[nzPos1]] < colsize[Acol[nzPos2]]) {
          return true;
        } else {
          return false;
        }
      } else {
        // one col is integral, substitute the continuous one
        return false;
      }
    } else {
      if (model->integrality_[Acol[nzPos2]] == HighsVarType::kInteger) {
        // one col is integral, substitute the continuous one
        return true;
      } else {
        // both columns continuous the one with a larger absolute coefficient
        // value if the difference is more than factor 2, and otherwise the one
        // with fewer nonzeros if those are equal
        HighsInt col1Size = colsize[Acol[nzPos1]];
        if (col1Size == 1)
          return true;
        else {
          HighsInt col2Size = colsize[Acol[nzPos2]];
          if (col2Size == 1)
            return false;
          else {
            double abs1Val = std::fabs(Avalue[nzPos1]);
            double abs2Val = std::fabs(Avalue[nzPos2]);
            if (col1Size != col2Size &&
                std::max(abs1Val, abs2Val) <= 2.0 * std::min(abs1Val, abs2Val))
              return (col1Size < col2Size);
            else if (abs1Val > abs2Val)
              return true;
            else
              return false;
          }
        }
      }
    }
  };

  HighsInt substcol;
  HighsInt staycol;
  double substcoef;
  double staycoef;

  if (colAtPos1Better()) {
    substcol = Acol[nzPos1];
    staycol = Acol[nzPos2];

    substcoef = Avalue[nzPos1];
    staycoef = Avalue[nzPos2];
  } else {
    substcol = Acol[nzPos2];
    staycol = Acol[nzPos1];

    substcoef = Avalue[nzPos2];
    staycoef = Avalue[nzPos1];
  }

  // Never substitute out a complementarity-pair column.  Prefer substituting
  // the other column; if both are pair members, skip this reduction.
  if (isComplMember(substcol)) {
    if (isComplMember(staycol)) return Result::kOk;
    std::swap(substcol, staycol);
    std::swap(substcoef, staycoef);
  }

  // Protecting a pair member can reverse the choice above to eliminate the
  // integer column instead of the continuous one. The remaining continuous
  // variable cannot carry that integer restriction: its LP bounds alone would
  // admit fractional values when postsolve reconstructs the eliminated column.
  if (model->integrality_[substcol] == HighsVarType::kInteger &&
      model->integrality_[staycol] != HighsVarType::kInteger)
    return Result::kOk;

  double rhs = model->row_upper_[row];
  if (model->integrality_[substcol] == HighsVarType::kInteger &&
      model->integrality_[staycol] == HighsVarType::kInteger) {
    // check integrality conditions
    double roundCoef = std::round(staycoef / substcoef) * substcoef;
    if (std::fabs(roundCoef - staycoef) > options->small_matrix_value)
      return Result::kOk;
    staycoef = roundCoef;
    double roundRhs = std::round(rhs / substcoef) * substcoef;
    if (std::fabs(rhs - roundRhs) > primal_feastol)
      return Result::kPrimalInfeasible;
    rhs = roundRhs;
  }

  double oldStayLower = model->col_lower_[staycol];
  double oldStayUpper = model->col_upper_[staycol];
  double substLower = model->col_lower_[substcol];
  double substUpper = model->col_upper_[substcol];

  double stayImplLower;
  double stayImplUpper;
  if (std::signbit(substcoef) != std::signbit(staycoef)) {
    // coefficients have the opposite sign, therefore the implied lower bound of
    // the stay column is computed from the lower bound of the substituted
    // column:
    // staycol * staycoef + substcol * substcoef = rhs
    // staycol = (rhs - substcol * substcoef) / staycoef
    // staycol >= rhs / staycoef + lower(-substcoef/staycoef * substcol)
    // lower(-substcoef/staycoef * substcol) is (-substcoef/staycoef) *
    // substLower if (-substcoef/staycoef) is positive, i.e. if the coefficients
    // have opposite sign
    stayImplLower = substLower == -kHighsInf
                        ? -kHighsInf
                        : static_cast<double>((static_cast<HighsCDouble>(rhs) -
                                               substcoef * substLower) /
                                              staycoef);
    stayImplUpper = substUpper == kHighsInf
                        ? kHighsInf
                        : static_cast<double>((static_cast<HighsCDouble>(rhs) -
                                               substcoef * substUpper) /
                                              staycoef);
  } else {
    stayImplLower = substUpper == kHighsInf
                        ? -kHighsInf
                        : static_cast<double>((static_cast<HighsCDouble>(rhs) -
                                               substcoef * substUpper) /
                                              staycoef);
    stayImplUpper = substLower == -kHighsInf
                        ? kHighsInf
                        : static_cast<double>((static_cast<HighsCDouble>(rhs) -
                                               substcoef * substLower) /
                                              staycoef);
  }

  // possibly tighten bounds of the column that stays
  bool lowerTightened = stayImplLower > oldStayLower + primal_feastol;
  if (lowerTightened)
    HPRESOLVE_CHECKED_CALL(changeColLower(staycol, stayImplLower));

  bool upperTightened = stayImplUpper < oldStayUpper - primal_feastol;
  if (upperTightened)
    HPRESOLVE_CHECKED_CALL(changeColUpper(staycol, stayImplUpper));

  postsolve_stack.doubletonEquation(
      row, substcol, staycol, substcoef, staycoef, rhs, substLower, substUpper,
      model->col_cost_[substcol], lowerTightened, upperTightened, rowType,
      getColumnVector(substcol));

  // finally modify matrix
  HPRESOLVE_CHECKED_CALL(substitute(substcol, staycol, rhs / substcoef,
                                    -staycoef / substcoef, row));

  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleDoubletonEquation);

  // since a column was deleted we might have new row singletons which we
  // immediately remove
  HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));

  return checkLimits(postsolve_stack);
}

HPresolve::Result HPresolve::singletonRow(HighsPostsolveStack& postsolve_stack,
                                          HighsInt row) {
  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleSingletonRow);
  assert(!rowDeleted[row]);
  assert(rowsize[row] == 1);

  // the tree of nonzeros of this row should just contain the single nonzero
  HighsInt nzPos = rowroot[row];
  assert(nzPos != -1);
  // nonzero should have the row in the row array
  assert(Arow[nzPos] == row);
  // tree with one element should not have children
  assert(ARleft[nzPos] == -1);
  assert(ARright[nzPos] == -1);

  HighsInt col = Acol[nzPos];
  double val = Avalue[nzPos];

  // printf("singleton row\n");
  // debugPrintRow(row);
  // delete row singleton nonzero directly, we have all information that we
  // need in local variables
  markRowDeleted(row);
  unlink(nzPos);

  // zeros should not be linked in the matrix
  assert(std::fabs(val) > options->small_matrix_value);

  // check for simple redundancy, compute tightened bounds, and check
  // whether the bounds are equal in tolerances
  double lb, ub;
  bool lowerTightened, upperTightened;
  SingletonRowResult sr = computeSingletonRowBounds(
      val, model->row_lower_[row], model->row_upper_[row],
      model->col_lower_[col], model->col_upper_[col], primal_feastol,
      getMaxAbsColVal(col),
      model->integrality_[col] != HighsVarType::kContinuous, lb, ub,
      lowerTightened, upperTightened);
  if (sr == SingletonRowResult::kRedundant) {
    postsolve_stack.redundantRow(row);
    analysis_.logging_on_ = logging_on;
    if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleSingletonRow);
    return checkLimits(postsolve_stack);
  }
  if (sr == SingletonRowResult::kPrimalInfeasible)
    return Result::kPrimalInfeasible;

  postsolve_stack.singletonRow(row, col, val, lowerTightened, upperTightened);

  // just update bounds (and row activities)
  if (lowerTightened) HPRESOLVE_CHECKED_CALL(changeColLower(col, lb));
  // update bounds, or remove as fixed column directly
  if (ub == lb) {
    postsolve_stack.removedFixedCol(col, lb, model->col_cost_[col],
                                    getColumnVector(col));
    HPRESOLVE_CHECKED_CALL(removeFixedCol(col));
  } else if (upperTightened)
    HPRESOLVE_CHECKED_CALL(changeColUpper(col, ub));

  if (!colDeleted[col] && colsize[col] == 0) {
    Result result = emptyCol(postsolve_stack, col);
    analysis_.logging_on_ = logging_on;
    if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleSingletonRow);
    return result;
  }
  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleSingletonRow);
  return checkLimits(postsolve_stack);
}

HPresolve::Result HPresolve::singletonCol(HighsPostsolveStack& postsolve_stack,
                                          HighsInt col, const bool timing) {
  assert(colsize[col] == 1);
  assert(!colDeleted[col]);
  HighsInt nzPos = colhead[col];
  HighsInt row = Arow[nzPos];
  double colCoef = Avalue[nzPos];

  if (rowsize[row] == 1) {
    // Same guard as rowPresolve's size-1 dispatch: a complementarity
    // row must not be collapsed into a column bound.  This path bypasses
    // that dispatch, and the collapse goes through markRowDeleted, which --
    // unlike removeRow -- records no complRowDeletedResolved verdict, so the
    // pair would be dropped silently without even the relaxation warning.
    if (!isComplRow(row)) {
      PresolveTimerScope timer(analysis_,
                               kPresolveClockSingletonColSingletonRow, timing);
      HPRESOLVE_CHECKED_CALL(singletonRow(postsolve_stack, row););

      if (!colDeleted[col]) {
        assert(colsize[col] == 0);
        return emptyCol(postsolve_stack, col);
      }
    }
    return Result::kOk;
  }

  if (this->allow_rule_[kPresolveRuleDominatedCol]) {
    // detect strong / weak domination
    // Pass handleSingletonRows = false
    HPRESOLVE_TIMED_CHECKED_CALL_IF(
        timing, kPresolveClockSingletonColDominated,
        detectDominatedCol(postsolve_stack, col, false));
    if (colDeleted[col]) return Result::kOk;
  }

  // check if variable is implied integer
  if (mipsolver != nullptr)
    HPRESOLVE_CHECKED_CALL(
        static_cast<Result>(convertImpliedInteger(col, row)));

  // dual fixing
  if (this->allow_rule_[kPresolveRuleDualFixing]) {
    const bool logging_on = analysis_.logging_on_;
    if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleDualFixing);
    HPRESOLVE_TIMED_CHECKED_CALL_IF(timing,
                                    kPresolveClockSingletonColDualFixing,
                                    dualFixing(postsolve_stack, col));
    analysis_.logging_on_ = logging_on;
    if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleDualFixing);
    if (colDeleted[col]) return Result::kOk;
  }

  // singleton column stuffing
  if (this->allow_rule_[kPresolveRuleColStuffing]) {
    const bool logging_on = analysis_.logging_on_;
    if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleColStuffing);
    HPRESOLVE_TIMED_CHECKED_CALL_IF(timing, kPresolveClockSingletonColStuffing,
                                    singletonColStuffing(postsolve_stack, col));
    analysis_.logging_on_ = logging_on;
    if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleColStuffing);
    if (colDeleted[col]) return Result::kOk;
  };

  // update column implied bounds
  HPRESOLVE_TIMED_CHECKED_CALL_IF(timing,
                                  kPresolveClockSingletonColImpliedBounds,
                                  updateColImpliedBounds(row, col, colCoef));

  // update row dual implied bounds
  if (model->integrality_[col] != HighsVarType::kInteger) {
    PresolveTimerScope timer(
        analysis_, kPresolveClockSingletonColRowDualImpliedBounds, timing);
    updateRowDualImpliedBounds(row, col, colCoef);
  }
  // now check if column is implied free within an equation and substitute the
  // column if that is the case.  Never substitute out a complementarity-pair
  // column, nor use a complementarity row as the pivot row (it would be
  // removed): both must survive presolve.
  // Under complementarity, substitution is allowed only through an equation
  // row (exact Gaussian elimination, feasible-set-preserving).  For a
  // non-equation row, isDualImpliedFree rests on implied row-dual bounds
  // derived from the leader objective -- a dual reduction, unsound when
  // complementarity is enforced outside the LP relaxation.  See
  // hasComplementarity().
  {
    // Scope for timing the dual implied free check
    PresolveTimerScope timer(analysis_,
                             kPresolveClockSingletonColDualImpliedFree, timing);
    if (isDualImpliedFree(row) && isImpliedFree(col) && !isComplMember(col) &&
        !isComplRow(row) && (isEquation(row) || !hasComplementarity()) &&
        this->allow_rule_[kPresolveRuleFreeColSubstitution]) {
      if (model->integrality_[col] == HighsVarType::kInteger) {
        StatusResult impliedIntegral = isImpliedIntegral(col);
        HPRESOLVE_CHECKED_CALL(static_cast<Result>(impliedIntegral));
        if (!impliedIntegral) return Result::kOk;
      }
      const bool logging_on = analysis_.logging_on_;

      if (logging_on)
        analysis_.startPresolveRuleLog(kPresolveRuleFreeColSubstitution);

      // todo, store which side of an implied free dual variable needs to be
      // used for substitution
      storeRow(row);

      substituteFreeCol(postsolve_stack, row, col);

      analysis_.logging_on_ = logging_on;
      if (logging_on)
        analysis_.stopPresolveRuleLog(kPresolveRuleFreeColSubstitution);
      return checkLimits(postsolve_stack);
    }
  }  // End of scope for timing the dual implied free check

  // Relaxing a slack column out of its row changes the row's activity, which
  // a row pair reads, and the affine primal map cannot read the record:
  // off on a model with pairs.
  if (this->allow_rule_[kPresolveRuleZeroCostSingleton] &&
      !hasComplementarity()) {
    // Remove if col is double-sided finite slack
    HPRESOLVE_CHECKED_CALL(zeroCostSingleton(postsolve_stack, col));
  }

  return Result::kOk;
}

HPresolve::Result HPresolve::emptyRow(HighsPostsolveStack& postsolve_stack,
                                      HighsInt row) {
  // Special case of rowPresolve for rows known to be empty
  //
  // Check that the row is feasible
  if (model->row_upper_[row] < -primal_feastol ||
      model->row_lower_[row] > primal_feastol)
    return Result::kPrimalInfeasible;
  postsolve_stack.redundantRow(row);
  return checkLimits(postsolve_stack);
}

HPresolve::Result HPresolve::rowPresolve(HighsPostsolveStack& postsolve_stack,
                                         HighsInt row) {
  assert(!rowDeleted[row]);

  const bool logging_on = analysis_.logging_on_;

  auto checkRowPrimalInfeasible = [&](HighsInt row) {
    if (impliedRowBounds.getSumLower(row) >
            model->row_upper_[row] + primal_feastol ||
        impliedRowBounds.getSumUpper(row) <
            model->row_lower_[row] - primal_feastol)
      return Result::kPrimalInfeasible;
    return Result::kOk;
  };

  auto checkRowDualInfeasible = [&](HighsInt row) {
    if ((implRowDualLower[row] > options->dual_feasibility_tolerance &&
         model->row_lower_[row] == -kHighsInf) ||
        (implRowDualUpper[row] < -options->dual_feasibility_tolerance &&
         model->row_upper_[row] == kHighsInf))
      return Result::kDualInfeasible;
    return Result::kOk;
  };

  auto checkRowRedundant = [&](HighsInt row) {
    if (isRedundant(row)) {
      // A complementarity row may be removed only once its dual is fixed to
      // zero (complementarityBoundTighten does this when the row is provably
      // non-binding); dropping the pair is then correct.  Otherwise the row
      // can still bind (dual free) and must be kept for branching.  This
      // guard must live HERE, inside the lambda: rowPresolve re-checks
      // redundancy after bound tightening at several later points, and an
      // unguarded call there silently deletes the row while its dual roams
      // free -- the pair is then dropped in remapComplementarityPairs and
      // the model is relaxed (observed as a false optimum on restart).
      if (complDeletionRelaxesModel(row)) return Result::kOk;
      // row is redundant
      int presolveRule =
          rowsize[row] != 0 ? kPresolveRuleRedundantRow : kPresolveRuleEmptyRow;
      if (logging_on) analysis_.startPresolveRuleLog(presolveRule);
      postsolve_stack.redundantRow(row);
      removeRow(row);
      analysis_.logging_on_ = logging_on;
      if (logging_on) analysis_.stopPresolveRuleLog(presolveRule);
      return checkLimits(postsolve_stack);
    }
    return Result::kOk;
  };

  // printf("row presolve: ");
  // debugPrintRow(row);

  // check for primal infeasibility
  HPRESOLVE_CHECKED_CALL(checkRowPrimalInfeasible(row));

  // check for dual infeasibility: a verdict from the implied row dual bounds
  // of the relaxation, a dual argument that does not hold on a model with
  // complementarity pairs (see the implied-equation guard below)
  if (!hasComplementarity())
    HPRESOLVE_CHECKED_CALL(checkRowDualInfeasible(row));

  // handle special cases directly via a call to the specialized procedure
  switch (rowsize[row]) {
    default:
      break;
    case 1:
      // A complementarity row must survive (it is branched on); do not collapse
      // a singleton complementarity row into a bound.
      if (!isComplRow(row)) return singletonRow(postsolve_stack, row);
      break;
  }

  // Check for redundancy (checkRowRedundant itself keeps complementarity
  // rows alive until their dual is fixed to zero).
  HPRESOLVE_CHECKED_CALL(checkRowRedundant(row));
  if (rowDeleted[row]) return Result::kOk;

  if (rowsizeInteger[row] != 0 || rowsizeImplInt[row] != 0) {
    // check if setting variable to opposite bound (with respect to bound used
    // in calculation of bounds on row activity) makes row infeasible.
    // this is a special case of bound tightening, but only performed once for
    // binary variables here (see Suhl, Szymanski: Supernode processing of
    // mixed-integer models. Comput. Optim. Appl. 3(4): 317-331 (1994)).

    for (const HighsSliceNonzero& nonzero : getRowVector(row)) {
      // get column index and coefficient
      HighsInt col = nonzero.index();
      double val = nonzero.value();

      // skip continuous variables and non-binary variables
      if (model->integrality_[col] == HighsVarType::kContinuous ||
          model->col_upper_[col] != model->col_lower_[col] + 1.0)
        continue;

      // lambda for computing offset
      auto computeOffset = [&](HighsInt col, double val) {
        return std::abs(val) *
               (static_cast<HighsCDouble>(model->col_upper_[col]) -
                static_cast<HighsCDouble>(model->col_lower_[col]));
      };

      auto degree1Tests = [&](HighsInt col, double val, HighsInt direction,
                              double rowActivityBound, double rowBound) {
        // return if row is still feasible
        if (direction * rowActivityBound >=
            direction * rowBound - primal_feastol)
          return Result::kOk;

        // tighten bound
        if (direction * val > 0)
          HPRESOLVE_CHECKED_CALL(
              changeColLower(col, model->col_lower_[col] + 1.0));
        else
          HPRESOLVE_CHECKED_CALL(
              changeColUpper(col, model->col_upper_[col] - 1.0));
        return Result::kOk;
      };

      // perform tests
      HPRESOLVE_CHECKED_CALL(degree1Tests(
          col, val, HighsInt{1},
          impliedRowBounds.getSumUpperOrig(row, -computeOffset(col, val)),
          model->row_lower_[row]));
      HPRESOLVE_CHECKED_CALL(degree1Tests(
          col, val, HighsInt{-1},
          impliedRowBounds.getSumLowerOrig(row, computeOffset(col, val)),
          model->row_upper_[row]));
    }
  }

  // check for redundancy again
  HPRESOLVE_CHECKED_CALL(checkRowRedundant(row));
  if (rowDeleted[row]) return Result::kOk;

  auto checkRedundantBounds = [&](HighsInt col, HighsInt row) {
    // check if column singleton has redundant bounds
    assert(model->col_cost_[col] != 0.0);
    if (colsize[col] != 1) return Result::kOk;
    if (model->col_cost_[col] > 0) {
      assert(model->col_lower_[col] == -kHighsInf || !isLowerImplied(col) ||
             colLowerSource[col] == row);
      if (model->col_lower_[col] > implColLower[col] - primal_feastol)
        HPRESOLVE_CHECKED_CALL(changeColLower(col, -kHighsInf));
    } else {
      assert(model->col_upper_[col] == kHighsInf || !isUpperImplied(col) ||
             colUpperSource[col] == row);
      if (model->col_upper_[col] < implColUpper[col] + primal_feastol)
        HPRESOLVE_CHECKED_CALL(changeColUpper(col, kHighsInf));
    }
    return Result::kOk;
  };

  // Store original bounds
  double origRowUpper = model->row_upper_[row];
  double origRowLower = model->row_lower_[row];

  // The implied-equation conversion is a DUAL reduction: isImpliedEquationAt-
  // Lower/Upper read implRowDualLower/Upper, i.e. bounds derived from LP dual
  // feasibility, and conclude by complementary slackness of the RELAXATION
  // that the row must be tight.  With complementarity pairs the LP relaxation
  // is not the problem being solved, so forcing the row to an equality can
  // cut off the solution we need -- the same class HPresolve.h documents as
  // unsound ("dual-implied bound tightening").  Gated on hasComplementarity()
  // rather than isComplRow(row): the argument rests on the LP optimum, so it
  // is invalid for ANY row of such a model, not only rows carrying a pair.
  // (sibling-site catalog + measurements: docs/internal/misc.md)
  // Convert to equality constraint and record for dual postsolve
  if (!isEquation(row) && !hasComplementarity()) {
    if (isImpliedEquationAtLower(row)) {
      // save source before changeRowUpper resets it
      HighsInt dualLowerSourceCol = rowDualLowerSource[row];
      changeRowUpper(row, model->row_lower_[row]);
      postsolve_stack.impliedEquation(row, true, getRowVector(row));
      if (mipsolver == nullptr)
        HPRESOLVE_CHECKED_CALL(checkRedundantBounds(dualLowerSourceCol, row));
    } else if (isImpliedEquationAtUpper(row)) {
      // save source before changeRowLower resets it
      HighsInt dualUpperSourceCol = rowDualUpperSource[row];
      changeRowLower(row, model->row_upper_[row]);
      postsolve_stack.impliedEquation(row, false, getRowVector(row));
      if (mipsolver == nullptr)
        HPRESOLVE_CHECKED_CALL(checkRedundantBounds(dualUpperSourceCol, row));
    }
  }

  // Get row bounds
  double rowUpper = model->row_upper_[row];
  double rowLower = model->row_lower_[row];

  // Handle doubleton equations
  if (rowsize[row] == 2 && rowLower == rowUpper &&
      this->allow_rule_[kPresolveRuleDoubletonEquation]) {
    HighsPostsolveStack::RowType rowType;
    if (origRowLower == origRowUpper) {
      rowType = HighsPostsolveStack::RowType::kEq;
    } else if (origRowUpper != kHighsInf) {
      rowType = HighsPostsolveStack::RowType::kLeq;
    } else {
      assert(origRowLower != -kHighsInf);
      rowType = HighsPostsolveStack::RowType::kGeq;
    }
    return doubletonEq(postsolve_stack, row, rowType);
  }

  // todo: do additional single row presolve for mip here. It may assume a
  // non-redundant and non-infeasible row when considering variable and implied
  // bounds
  if (rowsizeInteger[row] != 0 || rowsizeImplInt[row] != 0) {
    if (rowLower == rowUpper) {
      // equation
      double impliedRowLower = impliedRowBounds.getSumLower(row);
      double impliedRowUpper = impliedRowBounds.getSumUpper(row);
      // see section 3.6 "Simple probing on a single equation", Achterberg et
      // al., Presolve Reductions in Mixed Integer Programming, INFORMS Journal
      // on Computing 32(2):473-506.
      // Simple probing substitutes EVERY non-binary column of the row away
      // and removes the row.  A complementarity pair member must survive
      // presolve (substitute() only asserts, so a release build would
      // silently corrupt the pair), and a complementarity row must not be
      // removed by this path.
      bool touchesComplementarity = isComplRow(row);
      if (!touchesComplementarity && hasComplementarity()) {
        storeRow(row);
        for (const HighsSliceNonzero& nonz : getStoredRow()) {
          if (isComplMember(nonz.index())) {
            touchesComplementarity = true;
            break;
          }
        }
      }
      if (!touchesComplementarity && impliedRowLower != -kHighsInf &&
          impliedRowUpper != kHighsInf &&
          std::abs(impliedRowLower + impliedRowUpper - 2 * rowUpper) <=
              options->small_matrix_value) {
        // simple probing on equation case
        HighsInt binCol = -1;
        double binCoef = std::abs(impliedRowUpper - rowUpper);
        // store row
        storeRow(row);
        for (const HighsSliceNonzero& nonz : getStoredRow()) {
          if (std::abs(std::abs(nonz.value()) - binCoef) <=
                  options->small_matrix_value &&
              model->integrality_[nonz.index()] == HighsVarType::kInteger &&
              std::abs(model->col_upper_[nonz.index()] -
                       model->col_lower_[nonz.index()] - 1.0) <=
                  primal_feastol) {
            // found a binary variable that implies all other variables to be
            // fixed when it sits at one of its bounds therefore we can
            // substitute all other variables in the row
            binCol = nonz.index();
            // store the binary coefficient with its actual sign
            binCoef = nonz.value();
            break;
          }
        }

        if (binCol != -1) {
          // found binary column for substituting all other columns
          // printf("simple probing case on row of size %" HIGHSINT_FORMAT
          // "\n", rowsize[row]);

          // Snapshot bounds as they may change when removing or substituting
          // a column, which would make future substitutions invalid
          std::vector<std::pair<double, double>> implVarSnapshot;
          implVarSnapshot.reserve(rowpositions.size());
          for (HighsInt rowiter : rowpositions) {
            HighsInt col = Acol[rowiter];
            implVarSnapshot.emplace_back(
                impliedRowBounds.getImplVarLower(row, col),
                impliedRowBounds.getImplVarUpper(row, col));
          }

          // iterate over non-zero positions instead of iterating over the
          // HighsMatrixSlice (provided by HPresolve::getStoredRow) because the
          // latter contains pointers to Acol and Avalue that may be invalidated
          // if these vectors are reallocated (see std::vector::push_back
          // performed in HPresolve::addToMatrix).
          for (size_t i = 0; i < rowpositions.size(); ++i) {
            HighsInt rowiter = rowpositions[i];
            HighsInt col = Acol[rowiter];
            assert(Arow[rowiter] == row);

            // skip binary column
            if (col == binCol) continue;

            // Use eliminateCol rather than substituteCol to avoid
            // cascading clique fixings that could corrupt this loop
            if (mipsolver != nullptr && mipsolver->mipdata_->cliquesExtracted) {
              presolveCliqueTable.eliminateCol(col);
            }

            // get column lower and upper bounds used to compute bounds on row
            // activities
            double col_lower = implVarSnapshot[i].first;
            double col_upper = implVarSnapshot[i].second;
            assert(col_lower != -kHighsInf);
            assert(col_upper != kHighsInf);

            if (model->col_lower_[col] == model->col_upper_[col]) {
              postsolve_stack.removedFixedCol(col, model->col_lower_[col], 0.0,
                                              HighsEmptySlice());
              HPRESOLVE_CHECKED_CALL(removeFixedCol(col));
              continue;
            }

            auto remDoubletonEq = [&](HighsInt col, HighsInt binCol,
                                      HighsInt direction, double lower,
                                      double upper) {
              double bound = direction >= 0 ? upper : lower;
              double scale = direction * (lower - upper);
              double offset = bound - model->col_lower_[binCol] * scale;
              postsolve_stack.doubletonEquation(
                  -1, col, binCol, 1.0, -scale, offset, lower, upper, 0.0,
                  false, false, HighsPostsolveStack::RowType::kEq,
                  HighsEmptySlice());
              return substitute(col, binCol, offset, scale);
            };

            // 1. binary coefficient is positive:
            // setting the binary to its upper bound
            // increases the minimal activity to be equal to the row upper
            // bound and therefore all other variables are fixed to the
            // bound that contributes to the rows minimal activity, i.e. the
            // lower bound for a positive coefficient
            // This case yields the following implications:
            // binCol = ub -> nonzCol = lb
            // binCol = lb -> nonzCol = ub
            // as linear equation:
            // nonzCol = colUb - (colUb - colLb)(binCol - binLb)
            // nonzCol = colUb + binLb * (colUb - colLb) - (colUb - colLb) *
            // binCol
            // 2. the opposite case yields the following implications:
            // binCol = lb -> nonzCol = lb
            // binCol = ub -> nonzCol = ub
            // as linear equation:
            // nonzCol = colLb + (colUb - colLb)(binCol - binLb)
            // nonzCol =
            //    colLb - binLb*(colUb - colLb) + (colUb - colLb)*binCol
            HPRESOLVE_CHECKED_CALL(remDoubletonEq(
                col, binCol,
                std::signbit(binCoef) == std::signbit(Avalue[rowiter])
                    ? HighsInt{1}
                    : HighsInt{-1},
                col_lower, col_upper));
          }

          removeRow(row);
          HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
          return removeRowSingletons(postsolve_stack);
        }
      }

      if (rowsizeInteger[row] + rowsizeImplInt[row] >= rowsize[row] - 1) {
        HighsInt continuousCol = -1;
        double continuousCoef = 0.0;
        std::vector<double> rowCoefsInt;
        rowCoefsInt.reserve(rowsize[row]);
        storeRow(row);

        for (const HighsSliceNonzero& nonz : getStoredRow()) {
          if (model->integrality_[nonz.index()] == HighsVarType::kContinuous) {
            assert(continuousCoef == 0.0);
            continuousCoef = nonz.value();
            continuousCol = nonz.index();
            continue;
          }

          rowCoefsInt.push_back(nonz.value());
        }

        if (continuousCoef != 0.0) {
          rowCoefsInt.push_back(rowUpper);

          double intScale = HighsIntegers::integralScale(
              rowCoefsInt, options->small_matrix_value,
              options->small_matrix_value);

          if (intScale != 0 && intScale <= 1e3 &&
              // bound-aware pair primal: its reference bound is a snapshot
              // in the column's original units; a pure scaling would
              // silently invalidate it (see scaleMIP)
              !(continuousCol < (HighsInt)colBoundPairPrimal.size() &&
                colBoundPairPrimal[continuousCol])) {
            double scale = 1.0 / std::abs(continuousCoef * intScale);
            if (scale != 1.0) {
              // printf(
              //     "transform continuous column x to implicit integer z with x
              //     "
              //     "= %g * z\n",
              //     scale);
              HPRESOLVE_CHECKED_CALL(
                  transformColumn(postsolve_stack, continuousCol, scale, 0.0));

              HPRESOLVE_CHECKED_CALL(static_cast<Result>(
                  convertImpliedInteger(continuousCol, -1, true)));

              if (intScale != 1.0) scaleStoredRow(row, intScale, true);
            }
          }
        } else {
          double intScale = HighsIntegers::integralScale(
              rowCoefsInt, options->small_matrix_value,
              options->small_matrix_value);

          if (intScale != 0.0 && intScale <= 1e3) {
            double rhs = rowUpper * intScale;
            if (fractionality(rhs) > primal_feastol)
              return Result::kPrimalInfeasible;

            rhs = std::round(rhs);

            HighsInt x1Cand = -1;
            int64_t d = 0;

            for (HighsInt i = 0; i < static_cast<HighsInt>(rowpositions.size());
                 ++i) {
              int64_t newgcd =
                  d == 0 ? int64_t(std::abs(
                               std::round(intScale * Avalue[rowpositions[i]])))
                         : HighsIntegers::gcd(
                               std::abs(std::round(intScale *
                                                   Avalue[rowpositions[i]])),
                               d);
              if (newgcd == 1) {
                // adding this variable would set the gcd to 1, therefore it
                // must be our candidate x1 for substitution. If another
                // candidate already exists no reduction is possible except for
                // scaling the equation
                if (x1Cand != -1) {
                  x1Cand = -1;
                  break;
                }
                x1Cand = i;
              } else {
                d = newgcd;
              }
            }

            if (x1Cand != -1) {
              HighsInt x1Pos = rowpositions[x1Cand];
              HighsInt x1 = Acol[x1Pos];
              double rhs2 = rhs / static_cast<double>(d);
              if (fractionality(rhs2) <= mipsolver->mipdata_->epsilon) {
                // the right hand side is integral, so we can substitute
                // x1 = d * z

                // printf(
                //    "substitute integral column x with integral column z with
                //    " "x = %ld * z\n", d);
                HPRESOLVE_CHECKED_CALL(
                    transformColumn(postsolve_stack, x1, d, 0.0));
              } else {
                // we can substitute x1 = d * z + b, with b = a1^-1 rhs (mod d)

                // first compute the modular multiplicative inverse of a1^-1
                // (mod d) of a1
                int64_t a1 = std::round(intScale * Avalue[x1Pos]);
                a1 = HighsIntegers::mod(a1, d);
                int64_t a1Inverse = HighsIntegers::modularInverse(a1, d);

                // now compute b = a1^-1 rhs (mod d)
                double b =
                    HighsIntegers::mod(a1Inverse * rhs, static_cast<double>(d));

                // printf(
                //     "substitute integral column x with integral column z with
                //     " "x = %ld * z + %g\n", d, b);

                // before we substitute, we check whether the resulting variable
                // z is fixed after rounding its new bounds. If that is the case
                // we directly fix x1 instead of first substituting with d * z +
                // b.
                double zLower = std::ceil((model->col_lower_[x1] - b) /
                                              static_cast<double>(d) -
                                          primal_feastol);
                double zUpper = std::floor((model->col_upper_[x1] - b) /
                                               static_cast<double>(d) +
                                           primal_feastol);

                if (zLower == zUpper) {
                  // Rounded bounds are equal
                  //
                  // Adjust bounds if variable is fixed to a value in between
                  // its bounds
                  double fixVal = zLower * d + b;
                  assert(fixVal > model->col_lower_[x1] - primal_feastol);
                  assert(fixVal < model->col_upper_[x1] + primal_feastol);
                  // change bounds
                  HPRESOLVE_CHECKED_CALL(changeColBounds(x1, fixVal, fixVal));
                  // remove column
                  postsolve_stack.removedFixedCol(
                      x1, fixVal, model->col_cost_[x1], getColumnVector(x1));
                  HPRESOLVE_CHECKED_CALL(removeFixedCol(x1));
                  rowpositions.erase(rowpositions.begin() + x1Cand);
                } else {
                  HPRESOLVE_CHECKED_CALL(
                      transformColumn(postsolve_stack, x1, d, b));
                }
              }

              intScale /= d;
            }

            if (intScale != 1.0) scaleStoredRow(row, intScale, true);
          }
        }
      }
    } else {
      // inequality or ranged row, first store row positions
      storeRow(row);

      if (rowsize[row] == rowsizeInteger[row] + rowsizeImplInt[row]) {
        std::vector<double> rowCoefs;
        std::vector<HighsInt> rowIndex;
        rowCoefs.reserve(rowsize[row]);
        rowIndex.reserve(rowsize[row]);

        for (const HighsSliceNonzero& nonz : getStoredRow()) {
          assert(nonz.value() != 0.0);
          rowCoefs.push_back(nonz.value());
          rowIndex.push_back(nonz.index());
        }

        double intScale = HighsIntegers::integralScale(
            rowCoefs,
            model->row_lower_[row] == -kHighsInf ? primal_feastol
                                                 : options->small_matrix_value,
            model->row_upper_[row] == kHighsInf ? primal_feastol
                                                : options->small_matrix_value);

        auto roundRhs = [&](HighsCDouble rhs, HighsCDouble& roundedRhs,
                            HighsCDouble& fractionRhs, double minRhsTightening,
                            bool& rhsTightened, HighsInt direction) {
          // round rhs
          roundedRhs = direction * floor(direction * rhs + primal_feastol);
          // compute fractional part
          fractionRhs = direction * (rhs - roundedRhs);
          // check if tightened
          rhsTightened =
              fractionRhs >= minRhsTightening - options->small_matrix_value;
        };

        auto checkScaleRow =
            [&](HighsInt row, HighsCDouble& roundedLhs,
                HighsCDouble& roundedRhs, HighsCDouble& fractionLhs,
                HighsCDouble& fractionRhs, double& minLhsTightening,
                double& minRhsTightening, double& maxVal, bool& lhsTightened,
                bool& rhsTightened, bool& isInfeasible, double intScale) {
              HighsCDouble lhs = model->row_lower_[row];
              HighsCDouble rhs = model->row_upper_[row];
              bool lhsFinite = lhs != -kHighsInf;
              bool rhsFinite = rhs != kHighsInf;
              if (lhsFinite) lhs = lhs * intScale;
              if (rhsFinite) rhs = rhs * intScale;
              roundedLhs = -kHighsInf;
              roundedRhs = kHighsInf;
              fractionLhs = 0.0;
              fractionRhs = 0.0;
              minRhsTightening = 0.0;
              minLhsTightening = 0.0;
              maxVal = 0.0;
              lhsTightened = false;
              rhsTightened = false;
              isInfeasible = false;
              for (size_t i = 0; i < rowCoefs.size(); ++i) {
                // computed scaled coefficient
                HighsCDouble scaleCoef =
                    static_cast<HighsCDouble>(rowCoefs[i]) * intScale;
                // round to the nearest integer
                HighsCDouble intCoef = floor(scaleCoef + 0.5);
                // compute difference
                HighsCDouble coefDelta = intCoef - scaleCoef;
                // store integral coefficient and maximum absolute value
                rowCoefs[i] = static_cast<double>(intCoef);
                maxVal = std::max(std::abs(rowCoefs[i]), maxVal);
                // get column upper bound
                double ub = model->col_upper_[rowIndex[i]];
                if (coefDelta < -options->small_matrix_value) {
                  // for the >= side of the constraint a smaller coefficient is
                  // stronger: Therefore we relax the left hand side using the
                  // bound constraint, if the bound is infinite, abort
                  if (lhsFinite) {
                    if (ub == kHighsInf) return false;
                    lhs += ub * coefDelta;
                  }
                  minRhsTightening = std::max(-static_cast<double>(coefDelta),
                                              minRhsTightening);
                } else if (coefDelta > options->small_matrix_value) {
                  if (rhsFinite) {
                    if (ub == kHighsInf) return false;
                    rhs += ub * coefDelta;
                  }
                  // the coefficient was relaxed regarding the rows lower bound.
                  // Therefore the lower bound should be tightened by at least
                  // this amount for the scaled constraint to dominate the
                  // unscaled constraint be rounded by at least this value
                  minLhsTightening = std::max(static_cast<double>(coefDelta),
                                              minLhsTightening);
                }
              }
              // round left-hand and right-hand sides
              if (lhsFinite)
                roundRhs(lhs, roundedLhs, fractionLhs, minLhsTightening,
                         lhsTightened, HighsInt{-1});
              if (rhsFinite)
                roundRhs(rhs, roundedRhs, fractionRhs, minRhsTightening,
                         rhsTightened, HighsInt{1});
              // check for infeasibility
              isInfeasible =
                  lhsFinite && rhsFinite && roundedRhs < roundedLhs - 0.5;
              return true;
            };

        auto scaleRow = [&](HighsInt row, HighsCDouble roundedLhs,
                            HighsCDouble roundedRhs, double scalar,
                            bool checkDelta) {
          // scale the row
          if (roundedLhs != -kHighsInf)
            changeRowLower(row, static_cast<double>(roundedLhs / scalar));
          if (roundedRhs != kHighsInf)
            changeRowUpper(row, static_cast<double>(roundedRhs / scalar));
          for (size_t i = 0; i < rowCoefs.size(); ++i) {
            double delta = static_cast<double>(
                static_cast<HighsCDouble>(rowCoefs[i]) / scalar -
                Avalue[rowpositions[i]]);
            if (!checkDelta || std::fabs(delta) > options->small_matrix_value)
              addToMatrix(row, rowIndex[i], delta);
          }
        };

        auto scaleRowIntVals = [&](HighsInt row, HighsCDouble roundedLhs,
                                   HighsCDouble roundedRhs, double intScale,
                                   double maxVal) {
          // return if maximum value in scaled row or scalar are too large
          if (maxVal > 1000.0 && intScale > 100.0) return false;
          // the scale value is reasonably small, change the row values to be
          // integral
          scaleRow(row, roundedLhs, roundedRhs, 1.0, false);
          return true;
        };

        if (intScale != 0.0) {
          HighsCDouble roundedLhs;
          HighsCDouble roundedRhs;
          HighsCDouble fractionLhs;
          HighsCDouble fractionRhs;
          double minLhsTightening;
          double minRhsTightening;
          double maxVal;
          bool lhsTightened;
          bool rhsTightened;
          bool isInfeasible;
          if (checkScaleRow(row, roundedLhs, roundedRhs, fractionLhs,
                            fractionRhs, minLhsTightening, minRhsTightening,
                            maxVal, lhsTightened, rhsTightened, isInfeasible,
                            intScale)) {
            // check for infeasibility
            if (isInfeasible) return Result::kPrimalInfeasible;
            // only accept row whose sides were tightened
            bool rangedOrEquationRow = lhsTightened && rhsTightened;
            if (rangedOrEquationRow ||
                (lhsTightened && model->row_upper_[row] == kHighsInf) ||
                (rhsTightened && model->row_lower_[row] == -kHighsInf)) {
              // check if constraint can be scaled to integral values
              if (!scaleRowIntVals(row, roundedLhs, roundedRhs, intScale,
                                   maxVal)) {
                if (rangedOrEquationRow) {
                  // ranged or equation row
                  // scale value is large, just tighten the sides
                  roundedLhs /= intScale;
                  roundedRhs /= intScale;
                  if (roundedRhs < model->row_upper_[row] - primal_feastol)
                    changeRowUpper(row, static_cast<double>(roundedRhs));
                  if (roundedLhs > model->row_lower_[row] + primal_feastol)
                    changeRowLower(row, static_cast<double>(roundedLhs));
                } else if ((rhsTightened &&
                            fractionRhs < minRhsTightening - primal_feastol) ||
                           (lhsTightened &&
                            fractionLhs < minLhsTightening - primal_feastol)) {
                  // <= or >= inequality
                  // scale value is large, so we scale back the altered
                  // constraint the scaled back constraint must be stronger
                  // than the original constraint for this to make sense with
                  // is checked with the condition above
                  scaleRow(row, roundedLhs, roundedRhs, intScale, true);
                }
              }
            }
          }
        } else if (!isRanged(row)) {
          // Chvatal-Gomory strengthening
          // See section 3.4 "Chvatal-Gomory strengthening of inequalities",
          // Achterberg et al., Presolve Reductions in Mixed Integer
          // Programming, INFORMS Journal on Computing 32(2):473-506.
          constexpr double maxDynamism = 1e5;
          std::vector<double> roundedRowCoefs;
          roundedRowCoefs.resize(rowsize[row]);
          std::set<double> scalars = {1.0};

          // lambda for reformulating row to only contain variables with lower
          // bounds of zero (if possible)
          auto complementOrShift = [&](HighsInt direction, HighsCDouble& rhs,
                                       double& minAbsCoef, double& maxAbsCoef,
                                       double& dynamism) {
            minAbsCoef = kHighsInf;
            maxAbsCoef = 0.0;
            for (size_t i = 0; i < rowCoefs.size(); ++i) {
              // get column index and (absolute) coefficient
              HighsInt col = rowIndex[i];
              double val = direction * rowCoefs[i];
              double absval = std::abs(val);
              // compute minimum and maximum absolute coefficients along the way
              minAbsCoef = std::min(minAbsCoef, absval);
              maxAbsCoef = std::max(maxAbsCoef, absval);
              if (val < 0.0 && model->col_upper_[col] != kHighsInf) {
                // complement
                rhs -= val * static_cast<HighsCDouble>(model->col_upper_[col]);
              } else if (val > 0.0 && model->col_lower_[col] != -kHighsInf) {
                // shift
                rhs -= val * static_cast<HighsCDouble>(model->col_lower_[col]);
              } else {
                // unbounded variable; cannot shift or complement!
                return false;
              }
            }
            dynamism = maxAbsCoef / minAbsCoef;
            return true;
          };

          // undo shifting and complementation
          auto undoComplementOrShift = [&](HighsInt direction,
                                           HighsCDouble& roundedRhs) {
            for (size_t i = 0; i < rowCoefs.size(); ++i) {
              HighsInt col = rowIndex[i];
              double val = direction * rowCoefs[i];
              if (val < 0.0 && model->col_upper_[col] != kHighsInf) {
                // uncomplement
                roundedRowCoefs[i] = -roundedRowCoefs[i];
                roundedRhs += roundedRowCoefs[i] *
                              static_cast<HighsCDouble>(model->col_upper_[col]);
              } else if (val > 0.0 && model->col_lower_[col] != -kHighsInf) {
                // unshift
                roundedRhs += roundedRowCoefs[i] *
                              static_cast<HighsCDouble>(model->col_lower_[col]);
              }
              // flip coefficient sign for <= inequality
              roundedRowCoefs[i] *= direction;
            }
            // flip rhs sign for <= inequality
            roundedRhs *= direction;
          };

          // round row using given scalar
          auto roundRow = [&](double s, const HighsCDouble& rhs,
                              HighsCDouble& roundedRhs) {
            bool accept = false;
            // round rhs (using feasibility tolerance)
            HighsCDouble scalar = static_cast<HighsCDouble>(s);
            roundedRhs = ceil(rhs * scalar - primal_feastol);
            if (roundedRhs <= primal_feastol) return false;
            HighsCDouble rhsRatio = rhs / roundedRhs;

            for (size_t i = 0; i < rowCoefs.size(); ++i) {
              // coefficient sign has not been flipped for complemented
              // variables; take absolute value of coefficient.
              double absCoef = std::abs(rowCoefs[i]);
              // round coefficient
              roundedRowCoefs[i] =
                  static_cast<double>(ceil(absCoef * scalar - kHighsTiny));
              // compare "normalised" coefficients, i.e. coefficients divided by
              // corresponding rhs.
              double threshold =
                  static_cast<double>(roundedRowCoefs[i] * rhsRatio);
              // return if coefficient is weaker
              if (absCoef < threshold - options->small_matrix_value)
                return false;
              // accept rounding if at least one coefficient is improved
              accept =
                  accept || (absCoef > threshold + options->small_matrix_value);
            }
            return accept;
          };

          // set up scalars suggested by Achterberg et al.
          auto setScalars = [&](double minAbsCoef, double maxAbsCoef) {
            for (HighsInt t = 1; t <= 5; t++) {
              scalars.emplace(t / maxAbsCoef);
              scalars.emplace(t / minAbsCoef);
              scalars.emplace((2 * t - 1) / (2 * minAbsCoef));
            }
          };

          // try different scalars and return if an improving one was found
          auto rowCanBeTightened = [&](const HighsCDouble& rhs,
                                       HighsCDouble& roundedRhs) {
            for (double s : scalars) {
              if (roundRow(s, rhs, roundedRhs)) return true;
            }
            return false;
          };

          // replace the model row by the rounded one
          auto updateRow = [&](HighsInt row, HighsInt direction,
                               const HighsCDouble& roundedRhs) {
            if (direction < 0)
              changeRowUpper(row, static_cast<double>(roundedRhs));
            else
              changeRowLower(row, static_cast<double>(roundedRhs));
            for (size_t i = 0; i < rowCoefs.size(); ++i) {
              double delta = static_cast<double>(
                  static_cast<HighsCDouble>(roundedRowCoefs[i]) - rowCoefs[i]);
              if (std::fabs(delta) > options->small_matrix_value)
                addToMatrix(row, rowIndex[i], delta);
            }
          };

          // convert to >= inequality
          // direction = -1: <= constraint, direction = 1: >= constraint
          HighsInt direction =
              model->row_upper_[row] != kHighsInf ? HighsInt{-1} : HighsInt{1};
          // get rhs
          HighsCDouble rhs =
              direction < 0 ? -model->row_upper_[row] : model->row_lower_[row];

          // initialise
          HighsCDouble roundedRhs = 0.0;
          double minAbsCoef = 0.0;
          double maxAbsCoef = 0.0;
          double dynamism = 0.0;

          // complement or shift variables to have lower bounds of zero
          if (complementOrShift(direction, rhs, minAbsCoef, maxAbsCoef,
                                dynamism)) {
            // identify scalars for row
            if (dynamism <= maxDynamism) setScalars(minAbsCoef, maxAbsCoef);
            // find a scalar that produces improved coefficients
            if (rowCanBeTightened(rhs, roundedRhs)) {
              // undo complementation and shifting
              undoComplementOrShift(direction, roundedRhs);
              // replace row by rounded one
              updateRow(row, direction, roundedRhs);
            }
          }
        }
      }

      // check for redundancy again
      HPRESOLVE_CHECKED_CALL(checkRowRedundant(row));
      if (rowDeleted[row]) return Result::kOk;

      auto strengthenCoefs = [&](HighsCDouble& rhs, HighsInt direction,
                                 HighsCDouble maxAbsCoefValue) {
        // iterate over non-zero positions instead of iterating over the
        // HighsMatrixSlice (provided by HPresolve::getStoredRow) because the
        // latter contains pointers to Acol and Avalue that may be invalidated
        // if these vectors are reallocated (see std::vector::push_back
        // performed in HPresolve::addToMatrix).
        for (HighsInt rowiter : rowpositions) {
          // max. absolute coefficient should not be negative
          assert(maxAbsCoefValue >= 0);

          // get column index and coefficient
          HighsInt col = Acol[rowiter];
          double val = direction * Avalue[rowiter];

          // get lower and upper bounds
          double col_lower = impliedRowBounds.getImplVarLower(row, col);
          double col_upper = impliedRowBounds.getImplVarUpper(row, col);

          // skip continuous variables
          if (model->integrality_[col] == HighsVarType::kContinuous) continue;

          if (val > maxAbsCoefValue + primal_feastol) {
            assert(col_upper != kHighsInf);
            // new matrix coefficient is direction * maxAbsCoefValue; subtract
            // existing matrix coefficient to get delta
            HighsCDouble delta = direction * (maxAbsCoefValue - val);
            addToMatrix(row, col, static_cast<double>(delta));
            rhs += delta * col_upper;
          } else if (val < -maxAbsCoefValue - primal_feastol) {
            assert(col_lower != -kHighsInf);
            // new matrix coefficient is (-direction) * maxAbsCoefValue;
            // subtract existing matrix coefficient to get delta
            HighsCDouble delta = -direction * (maxAbsCoefValue + val);
            addToMatrix(row, col, static_cast<double>(delta));
            rhs += delta * col_lower;
          }
        }
      };

      // Never strengthen coefficients of a complementarity row or an SD
      // complementarity row.  The tightened row is
      // valid for the MIP feasible SET but has a different slack function:
      // points that were strictly slack become tight, which corrupts the
      // row-pair semantics "row active <=> dual free" enforced by branching
      // and propagation.  Carrier rows additionally are free rows kept alive
      // on purpose, for which the implied-activity arithmetic below would
      // produce maxAbsCoefValue = -inf.
      if (!isComplRow(row)) {
        if (model->row_lower_[row] == -kHighsInf) {
          // <= constraint: try to strengthen coefficients
          double impliedRowUpper = impliedRowBounds.getSumUpper(row);
          if (impliedRowUpper != kHighsInf) {
            HighsCDouble rhs = model->row_upper_[row];
            strengthenCoefs(rhs, HighsInt{1},
                            static_cast<HighsCDouble>(impliedRowUpper) -
                                model->row_upper_[row]);
            changeRowUpper(row, static_cast<double>(rhs));
          }
        }

        if (model->row_upper_[row] == kHighsInf) {
          // >= constraint: try to strengthen coefficients
          double impliedRowLower = impliedRowBounds.getSumLower(row);
          if (impliedRowLower != -kHighsInf) {
            HighsCDouble rhs = model->row_lower_[row];
            strengthenCoefs(rhs, HighsInt{-1},
                            model->row_lower_[row] -
                                static_cast<HighsCDouble>(impliedRowLower));
            changeRowLower(row, static_cast<double>(rhs));
          }
        }
      }
    }
  }  // if (rowsizeInteger[row] != 0 || rowsizeImplInt[row] != 0) {

  // printf("implied bounds without tightenings: [%g,%g]\n", baseiRLower,
  //        baseiRUpper);

  auto checkForcingRow = [&](HighsInt row, HighsInt direction, double rowSide,
                             double impliedRowBound,
                             const HighsCDouble& dynamism,
                             HighsPostsolveStack::RowType rowType) {
    // A complementarity row is branched on and must survive; never treat it as
    // a forcing row (which would fix its variables and remove it).
    if (isComplRow(row)) return Result::kOk;
    // 1. direction =  1 (>=): forcing row if upper bound on constraint activity
    //                         is equal to row's lower bound
    // 2. direction = -1 (<=): forcing row if lower bound on constraint activity
    //                         is equal to row's upper bound
    // scale tolerance using dynamism (ratio between absolute largest and
    // smallest coefficients)
    if (direction * rowSide == -kHighsInf ||
        direction * impliedRowBound == kHighsInf ||
        abs(static_cast<HighsCDouble>(rowSide) -
            static_cast<HighsCDouble>(impliedRowBound)) >
            std::max(static_cast<double>(primal_feastol / dynamism),
                     std::numeric_limits<double>::epsilon()))
      return Result::kOk;

    // get stored row
    auto rowVector = getStoredRow();

    HighsInt nfixings = 0;
    for (const HighsSliceNonzero& nonzero : rowVector) {
      if (direction * nonzero.value() > 0) {
        if (model->col_upper_[nonzero.index()] <= implColUpper[nonzero.index()])
          ++nfixings;
      } else {
        if (model->col_lower_[nonzero.index()] >= implColLower[nonzero.index()])
          ++nfixings;
      }
    }

    if (nfixings != rowsize[row]) return Result::kOk;

    if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleForcingRow);
    postsolve_stack.forcingRow(row, rowVector, rowSide, rowType);
    // already mark the row as deleted, since otherwise it would be
    // registered as changed/singleton in the process of fixing and
    // removing the contained columns
    markRowDeleted(row);
    for (const HighsSliceNonzero& nonzero : rowVector) {
      if (direction * nonzero.value() > 0) {
        // the upper bound of the column is as tight as the implied upper
        // bound or comes from this row, which means it is not used in the
        // rows implied bounds. Therefore we can fix the variable at its
        // upper bound.
        HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, nonzero.index()));
      } else {
        HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, nonzero.index()));
      }
    }
    // now the row might be empty, but not necessarily because the implied
    // column bounds might be implied by other rows in which case we
    // cannot fix the column
    postsolve_stack.redundantRow(row);
    // Row removal accounted for above

    // if there are any new row singletons, also remove them immediately
    HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));
    analysis_.logging_on_ = logging_on;
    if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleForcingRow);
    return checkLimits(postsolve_stack);
  };

  if (this->allow_rule_[kPresolveRuleForcingRow]) {
    // Allow rule to consider forcing rows

    // store row and compute dynamism
    storeRow(row);
    HighsCDouble dynamism = computeDynamism(getStoredRow());

    // >= inequality
    HPRESOLVE_CHECKED_CALL(
        checkForcingRow(row, HighsInt{1}, model->row_lower_[row],
                        impliedRowBounds.getSumUpperOrig(row), dynamism,
                        HighsPostsolveStack::RowType::kGeq));
    if (rowDeleted[row]) return Result::kOk;

    // <= inequality
    HPRESOLVE_CHECKED_CALL(
        checkForcingRow(row, HighsInt{-1}, model->row_upper_[row],
                        impliedRowBounds.getSumLowerOrig(row), dynamism,
                        HighsPostsolveStack::RowType::kLeq));
    if (rowDeleted[row]) return Result::kOk;
  }

  // update implied bounds of all columns in given row
  HPRESOLVE_CHECKED_CALL(updateColImpliedBounds(row));

  // extract variable bound constraints
  extractVarBounds(row);

  return checkLimits(postsolve_stack);
}

HPresolve::Result HPresolve::emptyCol(HighsPostsolveStack& postsolve_stack,
                                      HighsInt col) {
  // The presolve_rule_off bit alone switches the rule off only in the
  // initial sweep; with presolve_rule_off_allow_all it is off here too:
  // fixing a free empty column to a bound is an OBJECTIVE-dependent choice
  // (it fires even at zero cost), so it is unsound for a reduced model
  // re-solved with a changing objective.
  if (options->presolve_rule_off_allow_all &&
      !this->allow_rule_[kPresolveRuleEmptyCol])
    return Result::kOk;
  // A complementarity member is never "empty" in the LP sense: its pair
  // (s * lambda = 0) is a constraint the LP does not see.  Fixing it by cost
  // sign alone is unsound (neos-3627168-kasai_0_100: a follower column with
  // both bound pairs live and the optimum at its upper bound was emptied by a
  // free-column substitution and pinned at its LOWER bound by cost sign,
  // forcing its upper-bound multiplier to 0 and the model to "Presolve:
  // Infeasible").  The sound version: collect the column's still-ACTIVE pair
  // targets -- a dual member must sit at 0, a primal member at the pair's
  // reference bound, and a pair whose dual partner is already pinned at 0
  // imposes nothing.  With exactly one target v that is also cost-optimal for
  // the empty column (cost 0, or the cost points at v), fixing to v satisfies
  // every live pair regardless of the partners and loses nothing; with two
  // targets (both bound pairs of a primal member live) or a cost pulling away
  // from v, keep the column and let the tree resolve the pair.  No live
  // target -> ordinary emptyCol.
  if (isComplMember(col)) {
    const double lb = model->col_lower_[col], ub = model->col_upper_[col];
    const double cost = model->col_cost_[col];
    bool keep = false;
    double target = std::numeric_limits<double>::quiet_NaN();  // none yet
    auto addTarget = [&](double v) {
      if (std::isnan(target)) target = v;
      else if (std::fabs(target - v) > primal_feastol) keep = true;
    };
    for (const auto& pr : model->bilevel_.pairs) {
      if (pr.second == col) addTarget(0.0);
      if (pr.first == col) {
        // partner already pinned at 0 -> this pair imposes nothing on col
        if (pr.second >= 0 && pr.second < model->num_col_ &&
            !colDeleted[pr.second] &&
            model->col_upper_[pr.second] <= primal_feastol)
          continue;
        addTarget(pr.bound_val);
      }
    }
    for (const auto& pr : model->bilevel_.row_pairs)
      if (pr.second == col) addTarget(0.0);
    if (!std::isnan(target)) {
      if (keep) return Result::kOk;
      const bool at_lb = std::fabs(target - lb) <= primal_feastol;
      const bool at_ub = std::fabs(target - ub) <= primal_feastol;
      const bool cost_ok =
          std::fabs(cost) <= options->dual_feasibility_tolerance ||
          (cost > 0 && at_lb) || (cost < 0 && at_ub);
      if (!cost_ok || !(at_lb || at_ub)) return Result::kOk;
      if (at_lb)
        HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, col));
      else
        HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
      return checkLimits(postsolve_stack);
    }
    // no live pair left: fall through to the ordinary rule
  }
  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleEmptyCol);
  if ((model->col_cost_[col] > 0 && model->col_lower_[col] == -kHighsInf) ||
      (model->col_cost_[col] < 0 && model->col_upper_[col] == kHighsInf)) {
    if (std::abs(model->col_cost_[col]) <= options->dual_feasibility_tolerance)
      model->col_cost_[col] = 0;
    else
      return Result::kDualInfeasible;
  }

  if (model->col_cost_[col] > 0) {
    HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, col));
  } else if (model->col_cost_[col] < 0 ||
             std::abs(model->col_upper_[col]) <
                 std::abs(model->col_lower_[col])) {
    HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
  } else if (model->col_lower_[col] != -kHighsInf) {
    HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, col));
  } else {
    HPRESOLVE_CHECKED_CALL(fixColToZero(postsolve_stack, col));
  }

  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleEmptyCol);
  return checkLimits(postsolve_stack);
}

HPresolve::Result HPresolve::colPresolve(HighsPostsolveStack& postsolve_stack,
                                         HighsInt col, const bool timing) {
  assert(!colDeleted[col]);
  const bool logging_on = analysis_.logging_on_;

  // check bounds
  bool isFixed;
  HPRESOLVE_CHECKED_CALL(checkColBounds(col, &isFixed));
  if (isFixed) {
    // remove fixed column
    PresolveTimerScope timer(analysis_, kPresolveClockInitialColIsFixed,
                             timing);
    postsolve_stack.removedFixedCol(col, model->col_lower_[col],
                                    model->col_cost_[col],
                                    getColumnVector(col));
    HPRESOLVE_CHECKED_CALL(removeFixedCol(col));
    return checkLimits(postsolve_stack);
  }
  switch (colsize[col]) {
    case 0: {
      PresolveTimerScope timer(analysis_, kPresolveClockInitialColIsEmpty,
                               timing);
      return emptyCol(postsolve_stack, col);
    }
    case 1: {
      PresolveTimerScope timer(analysis_, kPresolveClockInitialColIsSingleton,
                               timing);
      return singletonCol(postsolve_stack, col, timing);
    }
    default:
      break;
  }

  if (this->allow_rule_[kPresolveRuleDominatedCol]) {
    // detect strong / weak domination
    HPRESOLVE_TIMED_CHECKED_CALL_IF(timing, kPresolveClockInitialColDominated,
                                    detectDominatedCol(postsolve_stack, col));
    if (colDeleted[col]) return Result::kOk;
  }

  // column is not (weakly) dominated

  // integer columns cannot be used to tighten bounds on dual multipliers
  if (mipsolver != nullptr) {
    // lambda for changing implied row dual
    auto modifyImpliedRowDualBound = [&](HighsInt col, HighsInt row,
                                         HighsInt direction,
                                         bool isBoundImplied, HighsInt numInf) {
      if (isBoundImplied && row != -1 && numInf == 1 &&
          direction * model->col_cost_[col] >= 0 && !isRanged(row)) {
        HighsInt nzPos = findNonzero(row, col);

        if (model->integrality_[col] != HighsVarType::kInteger ||
            (rowsizeInteger[row] == rowsize[row] &&
             rowCoefficientsIntegral(row, 1.0 / Avalue[nzPos]))) {
          if (direction * Avalue[nzPos] > 0)
            changeImplRowDualLower(row, 0.0, col);
          else
            changeImplRowDualUpper(row, 0.0, col);
        }
      }
    };

    // if there is an infinite or redundant column lower bound, the reduced
    // cost of the column must not be positive (i.e. <= 0; the upper bound on
    // the reduced cost is zero).
    modifyImpliedRowDualBound(col, colLowerSource[col], HighsInt{1},
                              isLowerImpliedForDual(col),
                              impliedDualRowBounds.getNumInfSumUpperOrig(col));

    // if there is an infinite or redundant column upper bound, the reduced
    // cost of the column must not be negative (i.e. >= 0; the lower bound on
    // the reduced cost is zero).
    modifyImpliedRowDualBound(col, colUpperSource[col], HighsInt{-1},
                              isUpperImpliedForDual(col),
                              impliedDualRowBounds.getNumInfSumLowerOrig(col));

    // check if variable is implied integer
    HPRESOLVE_TIMED_CHECKED_CALL_IF(
        timing, kPresolveClockInitialColImpliedInteger,
        static_cast<Result>(convertImpliedInteger(col)));

    // shift "binary" variables to have a lower bound of zero
    if (model->integrality_[col] != HighsVarType::kContinuous &&
        model->col_lower_[col] != 0.0 &&
        (model->col_lower_[col] != -kHighsInf ||
         model->col_upper_[col] != kHighsInf) &&
        model->col_upper_[col] - model->col_lower_[col] > 0.5 &&
        model->col_upper_[col] - model->col_lower_[col] < 1.5) {
      // substitute with the bound that is smaller in magnitude and only
      // substitute if bound is not large for an integer
      if (std::abs(model->col_upper_[col]) > std::abs(model->col_lower_[col])) {
        if (std::abs(model->col_lower_[col]) < 1000.5)
          HPRESOLVE_CHECKED_CALL(transformColumn(postsolve_stack, col, 1.0,
                                                 model->col_lower_[col]));
      } else {
        if (std::abs(model->col_upper_[col]) < 1000.5)
          HPRESOLVE_CHECKED_CALL(transformColumn(postsolve_stack, col, -1.0,
                                                 model->col_upper_[col]));
      }
    }
  }

  // dual fixing
  if (this->allow_rule_[kPresolveRuleDualFixing]) {
    const bool logging_on = analysis_.logging_on_;
    if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleDualFixing);
    HPRESOLVE_TIMED_CHECKED_CALL_IF(timing, kPresolveClockInitialColDualFixing,
                                    dualFixing(postsolve_stack, col));
    analysis_.logging_on_ = logging_on;
    if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleDualFixing);
    if (colDeleted[col]) return Result::kOk;
  }

  // singleton column stuffing
  if (this->allow_rule_[kPresolveRuleColStuffing]) {
    const bool logging_on = analysis_.logging_on_;
    if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleColStuffing);
    HPRESOLVE_TIMED_CHECKED_CALL_IF(timing,
                                    kPresolveClockInitialColSingletonStuffing,
                                    singletonColStuffing(postsolve_stack, col));
    analysis_.logging_on_ = logging_on;
    if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleColStuffing);
    if (colDeleted[col]) return Result::kOk;
  }

  // update dual implied bounds of all rows in given column
  if (model->integrality_[col] != HighsVarType::kInteger)
    updateRowDualImpliedBounds(col);

  return Result::kOk;
}

HPresolve::Result HPresolve::detectDominatedCol(
    HighsPostsolveStack& postsolve_stack, HighsInt col,
    bool handleSingletonRows) {
  assert(allow_rule_[kPresolveRuleDominatedCol]);
  assert(!colDeleted[col]);

  // Dual reduction (dominated / forcing column): unsound when complementarity
  // is enforced outside the LP relaxation. See hasComplementarity().
  if (hasComplementarity()) return Result::kOk;

  // handleSingletonRows is true by default, but set false when
  // calling detectDominatedCol in HPresolve::singletonCol
  //
  // get bounds on column dual
  double colDualUpper =
      -impliedDualRowBounds.getSumLower(col, -model->col_cost_[col]);
  double colDualLower =
      -impliedDualRowBounds.getSumUpper(col, -model->col_cost_[col]);

  // compute dynamism
  HighsCDouble dynamism = computeDynamism(getColumnVector(col));

  const bool logging_on = analysis_.logging_on_;

  auto dominatedCol = [&](HighsInt col, double dualBound, double bound,
                          HighsInt direction) {
    // column is (strongly) dominated if the bounds on the column dual satisfy:
    // 1. lower bound >  dual feasibility tolerance (direction =  1) or
    // 2. upper bound < -dual feasibility tolerance (direction = -1).
    if (direction * dualBound <= options->dual_feasibility_tolerance)
      return Result::kOk;
    // cannot fix to +-infinity -> infeasible
    if (direction * bound == -kHighsInf) return Result::kDualInfeasible;
    if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleDominatedCol);
    // fix variable
    if (direction > 0)
      HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, col));
    else
      HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
    analysis_.logging_on_ = logging_on;
    if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleDominatedCol);
    // handle row singletons (if requested)
    if (handleSingletonRows)
      HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));
    return checkLimits(postsolve_stack);
  };

  auto weaklyDominatedCol = [&](HighsInt col, double dualBound, double bound,
                                double otherBound, const HighsCDouble& dynamism,
                                HighsInt direction) {
    // column is weakly dominated if the bounds on the column dual satisfy:
    // 1. lower bound >= -dual feasibility tolerance (direction =  1) or
    // 2. upper bound <=  dual feasibility tolerance (direction = -1).
    if (direction * dualBound < -options->dual_feasibility_tolerance)
      return Result::kOk;
    if (direction * bound != -kHighsInf) {
      if (logging_on)
        analysis_.startPresolveRuleLog(kPresolveRuleWeaklyDominatedCol);
      // fix variable
      if (direction > 0)
        HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, col));
      else
        HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
      analysis_.logging_on_ = logging_on;
      if (logging_on)
        analysis_.stopPresolveRuleLog(kPresolveRuleWeaklyDominatedCol);
      // handle row singletons (if requested)
      if (handleSingletonRows)
        HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));
      return checkLimits(postsolve_stack);
    } else if (this->allow_rule_[kPresolveRuleForcingCol]) {
      // check for forcing column (see Andersen and Andersen, Presolving in
      // linear programming. Math. Program. 71, 221-245, 1995).
      // the column's lower bound is infinite (direction = 1) or its upper
      // bound is infinite (direction = -1).
      // now get lower bound (direction = 1) or upper bound (direction = -1) on
      // column dual using the original bounds on the row duals.
      double boundOnColDual = direction > 0
                                  ? -impliedDualRowBounds.getSumUpperOrig(
                                        col, -model->col_cost_[col])
                                  : -impliedDualRowBounds.getSumLowerOrig(
                                        col, -model->col_cost_[col]);
      if (std::abs(boundOnColDual) <=
          std::max(static_cast<double>(options->dual_feasibility_tolerance /
                                       dynamism),
                   std::numeric_limits<double>::epsilon())) {
        // 1. column dual's upper bound is zero (since the column's lower bound
        // is infinite) and column dual's lower bound is zero as well
        // (direction = 1) or
        // 2. column dual's lower bound is zero (since the column's upper bound
        // is infinite) and column dual's upper bound is zero as well
        // (direction = -1).
        // thus, the column dual is zero, and we can remove the column
        // and all its rows
        if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleForcingCol);
        postsolve_stack.forcingColumn(
            col, getColumnVector(col), model->col_cost_[col], otherBound,
            direction < 0, model->integrality_[col] == HighsVarType::kInteger);
        markColDeleted(col);
        HighsInt coliter = colhead[col];
        while (coliter != -1) {
          HighsInt row = Arow[coliter];
          double rhs = direction * Avalue[coliter] > 0.0
                           ? model->row_upper_[row]
                           : model->row_lower_[row];
          coliter = Anext[coliter];

          postsolve_stack.forcingColumnRemovedRow(col, row, rhs,
                                                  getRowVector(row));
          removeRow(row);
        }
        analysis_.logging_on_ = logging_on;
        if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleForcingCol);
        return checkLimits(postsolve_stack);
      }
    }
    return Result::kOk;
  };

  // check for dominated column
  HPRESOLVE_CHECKED_CALL(
      dominatedCol(col, colDualLower, model->col_lower_[col], HighsInt{1}));
  if (colDeleted[col]) return Result::kOk;

  HPRESOLVE_CHECKED_CALL(
      dominatedCol(col, colDualUpper, model->col_upper_[col], HighsInt{-1}));
  if (colDeleted[col]) return Result::kOk;

  if (this->allow_rule_[kPresolveRuleWeaklyDominatedCol]) {
    // check for weakly dominated column
    HPRESOLVE_CHECKED_CALL(
        weaklyDominatedCol(col, colDualLower, model->col_lower_[col],
                           model->col_upper_[col], dynamism, HighsInt{1}));
    if (colDeleted[col]) return Result::kOk;

    HPRESOLVE_CHECKED_CALL(
        weaklyDominatedCol(col, colDualUpper, model->col_upper_[col],
                           model->col_lower_[col], dynamism, HighsInt{-1}));
  }
  return Result::kOk;
}

void HPresolve::computeLocks(
    HighsInt col, bool considerObjective,
    const std::function<bool(HighsInt, bool, bool)>& lockCallback) const {
  // if the callback returns true, we stop examining the locks
  if (considerObjective) {
    // consider objective function
    if (model->col_cost_[col] < 0) {
      // downlock
      if (lockCallback(-1, true, false)) return;
    } else if (model->col_cost_[col] > 0) {
      // uplock
      if (lockCallback(-1, false, true)) return;
    }
  }

  // check coefficients
  for (const auto& nz : getColumnVector(col)) {
    // implied lower bound -> downlock
    bool hasDownLock = yieldsImpliedLowerBound(nz.index(), nz.value());
    // implied upper bound -> uplock
    bool hasUpLock = yieldsImpliedUpperBound(nz.index(), nz.value());
    // callback
    if (hasDownLock || hasUpLock) {
      if (lockCallback(nz.index(), hasDownLock, hasUpLock)) break;
    }
  }
}

// The dualFixing exemption under complementarity (see there): a column that
// is no pair member and appears in no pair row.
bool HPresolve::complDualFixExempt(HighsInt col) const {
  if (!options->bilevel_presolve_compl_dual_fixing || isComplMember(col))
    return false;
  for (HighsInt pos = colhead[col]; pos != -1; pos = Anext[pos])
    if (isComplRow(Arow[pos])) return false;
  return true;
}

double HPresolve::computeImpliedLowerBound(HighsInt col, HighsInt boundCol,
                                           double boundColValue,
                                           HighsInt boundColCoeffPattern) {
  double lowerBound;
  computeColBounds(col, boundCol, boundColValue, boundColCoeffPattern,
                   &lowerBound);
  return lowerBound;
}

double HPresolve::computeImpliedUpperBound(HighsInt col, HighsInt boundCol,
                                           double boundColValue,
                                           HighsInt boundColCoeffPattern) {
  double upperBound;
  computeColBounds(col, boundCol, boundColValue, boundColCoeffPattern, nullptr,
                   &upperBound);
  return upperBound;
}

double HPresolve::computeWorstCaseLowerBound(HighsInt col, HighsInt boundCol,
                                             double boundColValue,
                                             HighsInt boundColCoeffPattern) {
  double lowerBound;
  computeColBounds(col, boundCol, boundColValue, boundColCoeffPattern, nullptr,
                   nullptr, &lowerBound);
  return lowerBound;
}

double HPresolve::computeWorstCaseUpperBound(HighsInt col, HighsInt boundCol,
                                             double boundColValue,
                                             HighsInt boundColCoeffPattern) {
  double upperBound;
  computeColBounds(col, boundCol, boundColValue, boundColCoeffPattern, nullptr,
                   nullptr, nullptr, &upperBound);
  return upperBound;
}

HPresolve::Result HPresolve::checkOriginalModelBounds() {
  // Perform integer rounding of bounds on integer variables and check
  // for trivial bound violations. Only called in HPresolve::presolve,
  // and before the call to HPresolveInitialSweep::run and
  // HPresolve::initialRowAndColPresolve
  const bool is_mip = mipsolver != nullptr;
  // A model with complementarity pairs and no integer column reaches the
  // MIP solver with an empty integrality vector: nothing to round.
  const bool has_integrality = !model->integrality_.empty();
  assert(!is_mip || has_integrality || hasComplementarity());
  for (HighsInt iCol = 0; iCol < model->num_col_; iCol++) {
    if (is_mip && has_integrality &&
        model->integrality_[iCol] != HighsVarType::kContinuous) {
      // Perform integer rounding of bounds on integer variables
      model->col_lower_[iCol] =
          std::ceil(model->col_lower_[iCol] - primal_feastol);
      model->col_upper_[iCol] =
          std::floor(model->col_upper_[iCol] + primal_feastol);
    }
    // Check for trivial primal infeasibility
    if (model->col_lower_[iCol] > model->col_upper_[iCol])
      return Result::kPrimalInfeasible;
  }
  // Check for trivial primal infeasibility in rows
  for (HighsInt iRow = 0; iRow < model->num_row_; iRow++) {
    if (model->row_lower_[iRow] > model->row_upper_[iRow])
      return Result::kPrimalInfeasible;
  }
  return Result::kOk;
}

HPresolve::Result HPresolve::initialRowAndColPresolve(
    HighsPostsolveStack& postsolve_stack) {
  // Lambda for a full scan over the rows
  auto presolveRows = [&]() {
    PresolveTimerScope timer(analysis_, kPresolveClockInitialRow);
    BEERS_PHASE_SCOPE(kPhInitRow);
    for (HighsInt row = 0; row != model->num_row_; ++row) {
      if (rowDeleted[row]) continue;
      HPRESOLVE_CHECKED_CALL(rowPresolve(postsolve_stack, row));
      changedRowFlag[row] = false;
    }
    return Result::kOk;
  };

  // Lambda for a full scan over the cols
  auto presolveCols = [&]() {
    PresolveTimerScope timer(analysis_, kPresolveClockInitialCol);
    BEERS_PHASE_SCOPE(kPhInitCol);
    const bool timing = analysis_.analyse_presolve_time_;
    for (HighsInt col = 0; col != model->num_col_; ++col) {
      // Between two columns no reduction is half applied
      HPRESOLVE_CHECKED_CALL(checkLoopTimeLimit(
          col, kColLoopTimeCheckInterval, "the initial column sweep"));
      if (colDeleted[col]) continue;
      HPRESOLVE_CHECKED_CALL(colPresolve(postsolve_stack, col, timing));
      changedColFlag[col] = false;
    }
    return Result::kOk;
  };

  HPRESOLVE_CHECKED_CALL(presolveRows());
  HPRESOLVE_CHECKED_CALL(presolveCols());

  return checkLimits(postsolve_stack);
}

HPresolve::Result HPresolve::fastPresolveLoop(
    HighsPostsolveStack& postsolve_stack) {
  ComplTimeScope complTimeScope(complTiming.fastLoop);
  BEERS_PHASE_SCOPE(kPhFastLoop);
  ++complTiming.fastLoopCalls;
  do {
    ++complTiming.fastLoopIters;
    storeCurrentProblemSize();

    {
      ComplTimeScope s(complTiming.rowSingletonsT);
      HPRESOLVE_TIMED_CHECKED_CALL(kPresolveClockFastLoopRowSingletons,
                                   removeRowSingletons(postsolve_stack));
    }

    {
      ComplTimeScope s(complTiming.changedRowsT);
      HPRESOLVE_TIMED_CHECKED_CALL(kPresolveClockFastLoopChangedRows,
                                   presolveChangedRows(postsolve_stack));
    }

    {
      ComplTimeScope s(complTiming.doubletonEqT);
      HPRESOLVE_TIMED_CHECKED_CALL(kPresolveClockFastLoopDoubletonEquations,
                                   removeDoubletonEquations(postsolve_stack));
    }

    {
      ComplTimeScope s(complTiming.colSingletonsT);
      HPRESOLVE_TIMED_CHECKED_CALL(kPresolveClockFastLoopColSingletons,
                                   presolveColSingletons(postsolve_stack));
    }

    {
      ComplTimeScope s(complTiming.changedColsT);
      HPRESOLVE_TIMED_CHECKED_CALL(kPresolveClockFastLoopChangedCols,
                                   presolveChangedCols(postsolve_stack));
    }

    complTightenProgress = 0;
    if (!model->bilevel_.pairs.empty() ||
        !model->bilevel_.row_pairs.empty())
      HPRESOLVE_CHECKED_CALL(complementarityBoundTighten(postsolve_stack));

    // keep looping while the complementarity pass makes progress: its bound
    // commits and pair releases do not delete rows/cols by themselves, so
    // the size-based condition alone would stop before the generic passes
    // (which run first in the next round) get to exploit them -- and vice
    // versa their propagation feeds the next tightening round.
  } while (problemSizeReduction() > 0.01 || complTightenProgress > 0);

  return Result::kOk;
}

// --- C2 scratch fixpoint FBBT ----------------------------------------------
// Local (never committed) bound arrays over ALL non-deleted columns,
// members included, seeded from the committed hard bounds, plus per-row
// activity bounds from the scratch bounds.  impliedRowBounds is NOT used
// for this pass: it tracks committed/implied state and by design carries
// nothing for members.
void HPresolve::complScratchFbbt(ComplScratchBounds& scratch) {
  // The scratch object is reused across calls (member scratch): reset the
  // validity flag so a call that skips the pass leaves it invalid, exactly
  // like a freshly constructed instance.
  scratch.valid = false;
  const HighsInt fbbtRounds = complFbbtRounds();
  if (fbbtRounds > 0 && complFbbtDried) ++complTiming.fbbtDriedSkips;
  if (fbbtRounds > 0 && !complFbbtDried) {
    // Per-call work limit: the pass visits each nonzero once per activity
    // pass (K + 1 of them) and once per tighten round (K), so huge models
    // skip it and keep the cheap one-level certificates.
    const double estWork = (2.0 * fbbtRounds + 1.0) * (double)numNonzeros();
    if (estWork > kComplFbbtBudget) {
      ++complTiming.fbbtSkipped;
    } else {
      const double fbbtStart = complTimingEnabled ? complTiming.now() : 0.0;
      scratch.valid = true;
      complScratchFbbtRounds(scratch, fbbtRounds, nullptr);
      complTiming.fbbtRounds += fbbtRounds;
      if (complTimingEnabled)
        complTiming.fbbt += complTiming.now() - fbbtStart;
    }
  }
}

// The interval rounds of the scratch pass (no budget, latch or timing):
// seed the scratch box from the committed hard bounds, run `rounds` rounds
// of row-based tightening over `rows` (nullptr = every row, in index order),
// then one final activity pass.  With a row list only the listed rows'
// activities are computed (the others keep whatever the arrays held), so a
// caller passing one may read nothing but scratch.lb/ub.
void HPresolve::complScratchFbbtRounds(ComplScratchBounds& scratch,
                                       HighsInt rounds,
                                       const std::vector<HighsInt>* rows) {
  scratch.lb = model->col_lower_;
  scratch.ub = model->col_upper_;
  scratch.actLo.resize(model->num_row_);
  scratch.actHi.resize(model->num_row_);
  scratch.nInfLo.resize(model->num_row_);
  scratch.nInfHi.resize(model->num_row_);
  const HighsInt numIter =
      rows ? static_cast<HighsInt>(rows->size()) : model->num_row_;

  auto computeScratchActivities = [&]() {
    for (HighsInt it = 0; it < numIter; ++it) {
      const HighsInt row = rows ? (*rows)[it] : it;
      if (rowDeleted[row]) {
        // Keep deleted-row entries at the values a freshly resized
        // vector would hold (the arrays are reused across calls).
        scratch.actLo[row] = 0.0;
        scratch.actHi[row] = 0.0;
        scratch.nInfLo[row] = 0;
        scratch.nInfHi[row] = 0;
        continue;
      }
      double lo = 0.0, hi = 0.0;
      HighsInt nInfLo = 0, nInfHi = 0;
      for (const HighsSliceNonzero& nz : getRowVector(row)) {
        const double val = nz.value();
        const double lb = scratch.lb[nz.index()];
        const double ub = scratch.ub[nz.index()];
        if (val > 0) {
          if (ub == kHighsInf)
            ++nInfHi;
          else
            hi += val * ub;
          if (lb == -kHighsInf)
            ++nInfLo;
          else
            lo += val * lb;
        } else {
          if (lb == -kHighsInf)
            ++nInfHi;
          else
            hi += val * lb;
          if (ub == kHighsInf)
            ++nInfLo;
          else
            lo += val * ub;
        }
      }
      scratch.actLo[row] = lo;
      scratch.actHi[row] = hi;
      scratch.nInfLo[row] = nInfLo;
      scratch.nInfHi[row] = nInfHi;
    }
  };

  for (HighsInt round = 0; round < rounds; ++round) {
    computeScratchActivities();
    for (HighsInt it = 0; it < numIter; ++it) {
      const HighsInt row = rows ? (*rows)[it] : it;
      if (rowDeleted[row]) continue;
      const double rl = model->row_lower_[row];
      const double ru = model->row_upper_[row];
      if (rl == -kHighsInf && ru == kHighsInf) continue;
      for (const HighsSliceNonzero& nz : getRowVector(row)) {
        const HighsInt col = nz.index();
        const double val = nz.value();
        // The column's own contribution to each activity side, from its
        // CURRENT scratch bounds.  The stored activities are from the
        // round start (bounds are tightened in place), which keeps the
        // residuals conservative: a stale activity over-covers, and a
        // bound that is infinite now was infinite at the round start
        // (bounds only shrink), so the n_inf accounting below never
        // under-counts the remaining infinite contributors.
        double cHi, cLo;
        bool cHiInf, cLoInf;
        if (val > 0) {
          cHiInf = scratch.ub[col] == kHighsInf;
          cHi = cHiInf ? 0.0 : val * scratch.ub[col];
          cLoInf = scratch.lb[col] == -kHighsInf;
          cLo = cLoInf ? 0.0 : val * scratch.lb[col];
        } else {
          cHiInf = scratch.lb[col] == -kHighsInf;
          cHi = cHiInf ? 0.0 : val * scratch.lb[col];
          cLoInf = scratch.ub[col] == kHighsInf;
          cLo = cLoInf ? 0.0 : val * scratch.ub[col];
        }
        // Residual activity of the OTHER columns: finite only when no
        // other contributor is infinite.
        const double resMax = scratch.nInfHi[row] == 0
                                  ? scratch.actHi[row] - cHi
                              : (scratch.nInfHi[row] == 1 && cHiInf)
                                  ? scratch.actHi[row]
                                  : kHighsInf;
        const double resMin = scratch.nInfLo[row] == 0
                                  ? scratch.actLo[row] - cLo
                              : (scratch.nInfLo[row] == 1 && cLoInf)
                                  ? scratch.actLo[row]
                                  : -kHighsInf;
        if (ru != kHighsInf && resMin != -kHighsInf) {
          const double bound = (ru - resMin) / val;
          if (val > 0) {
            double newUb = bound;
            if (model->integrality_[col] != HighsVarType::kContinuous)
              newUb = std::floor(newUb + primal_feastol);
            scratch.ub[col] = std::min(scratch.ub[col], newUb);
          } else {
            double newLb = bound;
            if (model->integrality_[col] != HighsVarType::kContinuous)
              newLb = std::ceil(newLb - primal_feastol);
            scratch.lb[col] = std::max(scratch.lb[col], newLb);
          }
        }
        if (rl != -kHighsInf && resMax != kHighsInf) {
          const double bound = (rl - resMax) / val;
          if (val > 0) {
            double newLb = bound;
            if (model->integrality_[col] != HighsVarType::kContinuous)
              newLb = std::ceil(newLb - primal_feastol);
            scratch.lb[col] = std::max(scratch.lb[col], newLb);
          } else {
            double newUb = bound;
            if (model->integrality_[col] != HighsVarType::kContinuous)
              newUb = std::floor(newUb + primal_feastol);
            scratch.ub[col] = std::min(scratch.ub[col], newUb);
          }
        }
        // Crossed scratch bounds (empty box) are left as they are: they
        // mean the feasible set is empty, every certificate below is
        // vacuously sound, and the resulting commits reach the existing
        // infeasibility detection inside changeColUpper -- no new commit
        // path is introduced here.
      }
    }
  }
  // Final activity recompute so the row-pair tests below see activities
  // of the fully tightened scratch bounds.
  computeScratchActivities();
}

void HPresolve::pinRowActive(HighsInt row, double bound_val, bool at_upper) {
  if (at_upper)
    model->row_lower_[row] = bound_val;
  else
    model->row_upper_[row] = bound_val;
  // the row is an equality now: drop the inequality's dual sign claim
  // (freeing both sides is always sound; the claim would be invalid
  // when the pin comes from the complementarity certificate)
  changeRowDualLower(row, -kHighsInf);
  changeRowDualUpper(row, kHighsInf);
  markChangedRow(row);
  // a newly created equation must enter the equation set
  // (reinsertEquation only handles rows that are already in it)
  if (eqiters[row] == equations.end())
    eqiters[row] = equations.emplace(rowsize[row], row).first;
}

// Live row scale (max abs coefficient of the row's CURRENT nonzero set),
// needed to margin the certificates the same way HighsDomain::
// propagateComplementarity margins its node-level row-pair certificates
// (docs/propagation_hardening.md item 1).  Recomputed here because presolve
// rewrites rows as it runs.  Caching per row (in the caller-owned
// rowScaleCache) is safe within one tighten call: every fixing committed
// there is bound-only, so a surviving row keeps its coefficients, and
// deleted rows are skipped by the rowDeleted checks at every call site
// before this helper is consulted.  Returns the margin
// eps * max(1, 10 * row_scale).
double HPresolve::complCertMargin(
    HighsInt row, std::unordered_map<HighsInt, double>& rowScaleCache) const {
  double scale;
  auto it = rowScaleCache.find(row);
  if (it != rowScaleCache.end()) {
    scale = it->second;
  } else {
    double maxabsval = 0.0;
    for (const HighsSliceNonzero& nz : getRowVector(row))
      maxabsval = std::max(maxabsval, std::abs(nz.value()));
    scale = std::max(1.0, maxabsval);
    rowScaleCache.emplace(row, scale);
  }
  return primal_feastol * std::max(1.0, 10.0 * scale);
}

// Fresh implied bounds of a column from the rows it appears in, using only
// committed hard bounds of the other columns (Orig variants).  When the
// scratch pass ran, lb/ub are additionally seeded from the scratch bounds
// (clamped with the live hard bounds, which commits made during the
// pair-rule fixpoint may have tightened further); lbHard/ubHard carry the
// scratch-free (pre-C2) certificate alongside, so callers can attribute a
// firing to the scratch pass for the dry-out latch.
//
// NOTE on the scratch floor (`lb = max(lb, scratch.lb[col])` below): it is
// deliberately left UNMARGINED -- and as of 2026-09-21 that is a MEASURED
// decision, not just a modelling one.  scratch.lb/ub are the result of
// multi-round chained propagation through DIFFERENT rows, a recurrence with
// no fixpoint and no defensible per-round error bound; everything else in
// complementarityBoundTighten reads a SINGLE row's activity or one-hop
// residual and is margined below.  Adding even the smallest margin of the
// complCertMargin family to the floor flips ALL 262403 scratch-only
// col-slack-zero commits on the curated set (their decisive residual is
// exactly 0.0 and the minimum margin is 10x the rule's eps), while flipping
// nothing else -- it would delete the dominant rule, not harden it.
// (measured amplification: docs/propagation_hardening.md)
void HPresolve::complFreshImpliedBounds(
    HighsInt col, const ComplScratchBounds& scratch,
    std::unordered_map<HighsInt, double>& rowScaleCache, double& lb,
    double& ub, double& lbHard, double& ubHard) {
  lb = model->col_lower_[col];
  ub = model->col_upper_[col];
  if (scratch.valid) {
    lb = std::max(lb, scratch.lb[col]);
    ub = std::min(ub, scratch.ub[col]);
  }
  lbHard = model->col_lower_[col];
  ubHard = model->col_upper_[col];
  for (HighsInt pos = colhead[col]; pos != -1; pos = Anext[pos]) {
    const HighsInt row = Arow[pos];
    const double val = Avalue[pos];
    if (rowDeleted[row]) continue;
    const double rowLower = model->row_lower_[row];
    const double rowUpper = model->row_upper_[row];
    // Outward margin for this one-hop candidate: the residual sum
    // amplifies feastol-level errors in the row's OTHER members by their
    // coefficients (row_scale), and dividing by val amplifies again when
    // val is small relative to them -- the textbook big-M shape the module
    // doc's intro warns about. Same margin family as the node-level
    // certificate (feastol * max(1, 10*row_scale)), scaled by 1/|val|
    // because this candidate is a per-column bound rather than a row
    // activity.
    const double margin = complCertMargin(row, rowScaleCache) / std::fabs(val);
    if (val > 0) {
      if (rowLower != -kHighsInf) {
        const double resMax =
            impliedRowBounds.getResidualSumUpperOrig(row, col, val);
        if (resMax < kHighsInf) {
          const double cand = (rowLower - resMax) / val - margin;
          lb = std::max(lb, cand);
          lbHard = std::max(lbHard, cand);
        }
      }
      if (rowUpper != kHighsInf) {
        const double resMin =
            impliedRowBounds.getResidualSumLowerOrig(row, col, val);
        if (resMin > -kHighsInf) {
          const double cand = (rowUpper - resMin) / val + margin;
          ub = std::min(ub, cand);
          ubHard = std::min(ubHard, cand);
        }
      }
    } else {
      if (rowUpper != kHighsInf) {
        const double resMin =
            impliedRowBounds.getResidualSumLowerOrig(row, col, val);
        if (resMin > -kHighsInf) {
          const double cand = (rowUpper - resMin) / val - margin;
          lb = std::max(lb, cand);
          lbHard = std::max(lbHard, cand);
        }
      }
      if (rowLower != -kHighsInf) {
        const double resMax =
            impliedRowBounds.getResidualSumUpperOrig(row, col, val);
        if (resMax < kHighsInf) {
          const double cand = (rowLower - resMax) / val + margin;
          ub = std::min(ub, cand);
          ubHard = std::min(ubHard, cand);
        }
      }
    }
  }
}

// bilevel_presolve_compl_prescan (default ON): up-front complementarity
// infeasibility prescan.  Off restores the pre-prescan behaviour exactly
// (the pass is read-only, so off == on on every feasible model).

// BEERS_DEBUG_PRESCAN: print the certificate whenever the prescan fires.
static bool complPrescanLog() {
  static const bool v = getenv("BEERS_DEBUG_PRESCAN") != nullptr;
  return v;
}

// ---------------------------------------------------------------------------
// Up-front complementarity infeasibility prescan.
//
// PROOF.  A column pair (s, lambda) with reference bound bv and side
// at_upper states  residual(s) * lambda == 0  with residual(s) >= 0,
// lambda >= 0, where residual(s) = at_upper ? bv - value(s)
//                                           : value(s) - bv.
// complFreshImpliedBounds derives, from the current hard column boxes by
// ONE-HOP row residual arithmetic carrying the standard scale-aware outward
// margin (complCertMargin), bounds valid at every feasible point of the
// linear relaxation -- hence at every feasible point of the complementarity
// problem, which is a subset of it.  If those bounds give
//        residual(s) >= r_lb > eps   AND   lambda >= lb_l > eps,
// then residual(s) * lambda > 0 at every feasible point, so there is none:
// the model is infeasible.  Row pairs use the row's tracked activity bounds
// (getSumUpper/getSumLower, same margin) as the residual certificate, which
// is the certificate the tighten fixpoint's `nonbinding` rule already uses.
//
// This conjunction is exactly what the tighten fixpoint's two one-sided
// rules each see half of ("residual provably positive => lambda := 0";
// "lambda provably positive => pin s at bv"): the fixpoint commits the first
// and only reaches the contradiction once that commit has propagated into
// some row's activity bounds -- and it only runs at all AFTER
// initialRowAndColPresolve, the single most expensive pass on dense KKT
// models.  The prescan runs before it and returns immediately.
//
// READ-ONLY BY CONSTRUCTION: no changeCol*/changeRow*/postsolve call, no
// bound write, no deletion.  A run in which it does not fire is therefore
// bit-identical to a run without it -- the only observable difference is the
// verdict on models it proves infeasible.
//
// Cheap side first: lambda's implied lower bound is scanned before the
// primal side, so the (much more common) pairs with a vacuous dual bound
// cost one column scan rather than two.
// --- Early free-dual upper bounds (C3's free-dual half) --------------------
// The follower's FREE duals -- lambda_r of the '=' LL rows, published by the
// front end as HighsBilevelAnnotations::follower_free_duals -- belong to no
// complementarity pair, so commitMemberUb never bounds them.  The front
// end's former stationarity FBBT (C3) did, and on instances whose follower
// stationarity system is infeasible on its own (square47_50_50,
// square41_50_50) those bounds are what let complInfeasiblePrescan prove
// Infeasible BEFORE initialRowAndColPresolve, the most expensive pass on a
// dense KKT model.  Committing them inside complementarityBoundTighten is
// too late for that (it runs after the sweep), hence this pass, placed
// right before the prescan.
//
// SCOPE: the scratch interval rounds run over the rows that contain an
// annotated free dual only (the stationarity rows they sit in), so the cost
// is that block's nonzeros, not the whole model's (27.5M nonzeros on
// square47_50_50 -- over the full pass's budget -- vs 175k).  K is the same
// BEERS_COMPL_FBBT_ROUNDS (default 2; 0 disables this pass too), and the
// same work budget applies to the SCOPED nonzeros.
//
// COMMIT: finite scratch upper bounds, hard, tighten-only, C3's outward
// margin and cap, clamped to the column's lb.  Unlike commitMemberUb there
// is NO "<= eps" skip: for a member that band belongs to the lambda := 0
// rule, which fixes the dual and retires its pair; a free dual has no pair
// and no rule owns the band, so skipping it would drop exactly the bounds
// that matter (every one of the 43 on square47_50_50 is ub = 0).
//
// WHO IS NEVER TOUCHED: bound duals (mu).  The list holds row duals only,
// so the FIXED-side mu of a duality-fixed follower variable (lb = 0, the one
// multiplier that absorbs that variable's reduced cost and must stay free
// above: the fast0507_0_100 / vpphard_50_50 false-Infeasible class) is
// excluded by construction.  The "primal side resolved" skip of the member
// commit is moot here: a free dual has no pair, hence no primal side.
//
// Validity: scratch bounds hold at every feasible point of the model this
// presolve run was handed (the pass runs before any of its reductions), so
// each committed bound is a valid inequality there; the annotation only
// selects which ones to keep.
HPresolve::Result HPresolve::complFreeDualUbPass(
    HighsPostsolveStack& postsolve_stack) {
  // Part of the complementarity tightening (bilevel_presolve_compl_tightening).
  if (!options->bilevel_presolve_compl_tightening) return Result::kOk;
  if (complFreeDualOrig_.empty()) return Result::kOk;
  if (model->bilevel_.pairs.empty() && model->bilevel_.row_pairs.empty())
    return Result::kOk;
  const HighsInt rounds = complFbbtRounds();
  if (rounds <= 0) return Result::kOk;
  const double t0 = complTiming.now();
  const HighsInt numOrig = static_cast<HighsInt>(complFreeDualOrig_.size());

  // Live annotated columns, mapped through the cumulative postsolve stack
  // (valid in every presolve round, restarts included).
  std::vector<HighsInt> cols;
  for (HighsInt col = 0; col < model->num_col_; ++col) {
    if (colDeleted[col] || isComplMember(col)) continue;
    const HighsInt oc = postsolve_stack.getOrigColIndex(col);
    if (oc >= 0 && oc < numOrig && complFreeDualOrig_[oc]) cols.push_back(col);
  }
  if (cols.empty()) return Result::kOk;

  // Scope: every row an annotated column appears in, in index order.
  std::vector<uint8_t> inScope(model->num_row_, 0);
  for (const HighsInt col : cols)
    for (const HighsSliceNonzero& nz : getColumnVector(col))
      inScope[nz.index()] = 1;
  std::vector<HighsInt> rows;
  double scopedNnz = 0.0;
  for (HighsInt row = 0; row < model->num_row_; ++row)
    if (inScope[row] && !rowDeleted[row]) {
      rows.push_back(row);
      scopedNnz += rowsize[row];
    }
  if ((2.0 * rounds + 1.0) * scopedNnz > kComplFbbtBudget) {
    ++complTiming.freeDualBudgetSkips;
    complTiming.freeDualPassT += complTiming.now() - t0;
    return Result::kOk;
  }

  ComplScratchBounds scratch;
  complScratchFbbtRounds(scratch, rounds, &rows);

  HighsInt committed = 0;
  for (const HighsInt col : cols) {
    const double s = scratch.ub[col];
    if (!(s < kHighsInf) || s > kComplMemberUbCap) continue;
    double safeUb = s + kComplMemberUbMargin * (1.0 + std::fabs(s));
    if (safeUb < model->col_lower_[col]) safeUb = model->col_lower_[col];
    if (!(safeUb < model->col_upper_[col])) continue;
    HPRESOLVE_CHECKED_CALL(changeColUpper(col, safeUb));
    ++committed;
  }
  complTiming.freeDualUbCommits += committed;
  complTiming.freeDualPassT += complTiming.now() - t0;
  return Result::kOk;
}

HPresolve::Result HPresolve::complInfeasiblePrescan() {
  if (!options->bilevel_presolve_compl_prescan) return Result::kOk;
  if (model->bilevel_.pairs.empty() && model->bilevel_.row_pairs.empty())
    return Result::kOk;
  const double eps = primal_feastol;
  // Deliberately INVALID scratch: the prescan uses only the one-hop
  // certificates, never the multi-round chained scratch bounds whose
  // unmargined floor is a documented open gap (see complFreshImpliedBounds).
  ComplScratchBounds noScratch;
  noScratch.valid = false;
  std::unordered_map<HighsInt, double> rowScaleCache;
  double lb_l, ub_l, lbHard_l, ubHard_l;
  double lb_s, ub_s, lbHard_s, ubHard_s;

  for (const auto& pair : model->bilevel_.pairs) {
    const HighsInt s_col = pair.first, lam_col = pair.second;
    if (s_col < 0 || s_col >= model->num_col_) continue;
    if (lam_col < 0 || lam_col >= model->num_col_) continue;
    if (colDeleted[s_col] || colDeleted[lam_col]) continue;
    // pair already resolved on the dual side (same skip as the fixpoint)
    if (model->col_upper_[lam_col] <= eps) continue;
    complFreshImpliedBounds(lam_col, noScratch, rowScaleCache, lb_l, ub_l,
                            lbHard_l, ubHard_l);
    if (!(lb_l > eps)) continue;  // dual not provably positive
    complFreshImpliedBounds(s_col, noScratch, rowScaleCache, lb_s, ub_s,
                            lbHard_s, ubHard_s);
    const double r_lb = pair.at_upper ? pair.bound_val - ub_s
                                      : lb_s - pair.bound_val;
    if (r_lb > eps) {
      if (complPrescanLog())
        fprintf(stderr,
                "[compl-prescan] FIRE colpair s=%d lam=%d at_upper=%d bv=%g "
                "r_lb=%g lam_lb=%g s_box=[%g,%g] lam_box=[%g,%g]\n",
                (int)s_col, (int)lam_col, (int)pair.at_upper, pair.bound_val,
                r_lb, lb_l, model->col_lower_[s_col], model->col_upper_[s_col],
                model->col_lower_[lam_col], model->col_upper_[lam_col]);
      return Result::kPrimalInfeasible;
    }
  }

  for (const auto& pair : model->bilevel_.row_pairs) {
    const HighsInt row = pair.first, lam_col = pair.second;
    if (row < 0 || row >= model->num_row_) continue;
    if (lam_col < 0 || lam_col >= model->num_col_) continue;
    if (rowDeleted[row] || colDeleted[lam_col]) continue;
    if (model->col_upper_[lam_col] <= eps) continue;  // already resolved
    const double bv =
        pair.at_upper ? model->row_upper_[row] : model->row_lower_[row];
    if (bv <= -kHighsInf || bv >= kHighsInf) continue;
    complFreshImpliedBounds(lam_col, noScratch, rowScaleCache, lb_l, ub_l,
                            lbHard_l, ubHard_l);
    if (!(lb_l > eps)) continue;
    const double margin = complCertMargin(row, rowScaleCache);
    const bool nonbinding =
        pair.at_upper
            ? impliedRowBounds.getSumUpper(row) < bv - margin
            : impliedRowBounds.getSumLower(row) > bv + margin;
    if (nonbinding) {
      if (complPrescanLog())
        fprintf(stderr,
                "[compl-prescan] FIRE rowpair row=%d lam=%d at_upper=%d bv=%g "
                "sumLo=%g sumUp=%g margin=%g lam_lb=%g\n",
                (int)row, (int)lam_col, (int)pair.at_upper, bv,
                (double)impliedRowBounds.getSumLower(row),
                (double)impliedRowBounds.getSumUpper(row), margin, lb_l);
      return Result::kPrimalInfeasible;
    }
  }

  return Result::kOk;
}

HPresolve::Result HPresolve::complementarityBoundTighten(
    HighsPostsolveStack& postsolve_stack) {
  // Accumulate this call's wall time on every return path.
  struct ComplTimeGuard {
    std::chrono::steady_clock::time_point t0 =
        std::chrono::steady_clock::now();
    ~ComplTimeGuard() {
      hpresolve_compl_time_global +=
          std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
              .count();
    }
  } _compl_time_guard;
  if (!options->bilevel_presolve_compl_tightening)
    return complementarityReleaseTail(postsolve_stack);
  const double eps = primal_feastol;

  // Complementarity bound tightening over the registered pairs, iterated to a
  // fixpoint.  All certificates are *fresh* interval arithmetic over the
  // current committed hard bounds -- never the stored implied bounds
  // (implColLower/Upper), which are soft, may be stale, and are not
  // maintained for members at all.
  //
  // Deductions per pair (s, lam), all sound for the complementarity problem:
  //   1. a side provably zero      -> commit it (pure primal certificate);
  //   2. a side provably positive  -> the partner must be zero;
  //   3. row pairs: residual provably positive (row can never bind) -> dual
  //      is zero; residual provably zero or dual provably positive -> pin the
  //      row active (equality), which resolves the pair.
  // Every fixing shrinks a hard bound, which strengthens the residual bounds
  // of the remaining pairs -- hence the fixpoint loop.
  //
  // Scratch-fixpoint upgrade (spec component C2): before the pair-rule
  // fixpoint each call runs K rounds (BEERS_COMPL_FBBT_ROUNDS, default 2,
  // 0 = old behaviour) of plain row-based interval tightening over SCRATCH
  // copies of the hard bounds, to see through *member* columns (whose implied
  // bounds are never recorded).  Scratch bounds are valid inequalities for
  // every feasible point of the relaxation -- exactly the strength the pair
  // rules need -- but must NEVER be committed as implied or hard bounds:
  // recording them for a member re-opens the door the changeImplCol* guard
  // closed.  The scratch arrays are local to this call and feed nothing but
  // the certificate tests below.  Commits made inside the do/while are not
  // folded back into the scratch state; a scratch certificate stays valid
  // because commits only shrink the feasible set, and fastPresolveLoop
  // re-enters this function (recomputing scratch) while progress is made.
  // (history + motivating instances: docs/ll_presolve_spec.md)

  // --- C2 scratch fixpoint FBBT (see complScratchFbbt) ---------------------
  // Member scratch, reused across calls to avoid the per-call allocations
  // (complScratchFbbt rebuilds/invalidates it; same semantics as a local).
  ComplScratchBounds& scratch = complScratch_;
  complScratchFbbt(scratch);

  // --- Finite member upper bounds, committed (C3 in presolved space) ------
  // The front end used to run an interval FBBT over the stationarity rows
  // and commit every finite lambda/mu upper bound onto the KKT model before
  // it was handed over (LLPresolve::lambda_fbbt_commit, "C3").  That is a
  // presolve of the REFORMULATED model, so it lives here now: the scratch
  // pass above is the same interval arithmetic over ALL rows, and its
  // finite upper bounds on the pairs' DUAL members are committed as HARD
  // bounds.  Upper bounds only, tighten-only, in presolved units, with C3's
  // margin and cap.
  //
  // MEMBERS ONLY here.  C3 bounded every dual column; its other half --
  // the free duals of '=' LL rows -- is committed by complFreeDualUbPass,
  // before the initial sweep, where it matters.  The fixed-side mu stays
  // free by design (see the scope notes below and that pass).
  //
  // THIS IS NOT the forbidden "record a scratch bound as an implied bound"
  // (the class comment above, and the changeImplCol* guard): the hazard
  // there is IMPLIED bounds, which drive implied-free substitution and
  // could relocate a member's zero.  A hard bound drives no substitution;
  // it is a valid inequality at every feasible point (scratch bounds are),
  // and it is exactly the kind of bound the front end handed over before
  // this moved here.  Hard bounds on members are explicitly allowed
  // (colComplMember).
  //
  // Scope notes:
  //   * the <= eps band is left alone: there the lambda := 0 rule below
  //     owns the decision (it fixes and retires the pair);
  //   * C3's fixed-side-mu exemption (the mu that alone absorbs a fixed
  //     follower's reduced cost must stay free, the fast0507 / vpphard
  //     wrong-Infeasible class): a pair whose PRIMAL side is already
  //     resolved -- y pinned at the pair's reference bound, or a row pair's
  //     row pinned active -- is skipped.  When the FRONT END fixes y (duality
  //     fixing) the pair is never registered at all; when a presolve pass
  //     pins y, the pair stays registered until the release at the end of
  //     this function / in shrinkProblem, and committing a finite ub on its
  //     dual in that window is exactly the configuration C3 guarded;
  //   * a commit counts as progress (fastPresolveLoop re-enters, scratch
  //     is recomputed over the tighter box) unless it only shaves dust, and
  //     it keeps the dry-out latch open -- a pass that commits paid.
  HighsInt memberUbCommitted = 0;
  bool memberUbProgress = false;
  if (scratch.valid) {
    auto commitMemberUb = [&](HighsInt col) -> Result {
      if (col < 0 || colDeleted[col]) return Result::kOk;
      const double s = scratch.ub[col];
      if (!(s < kHighsInf) || s > kComplMemberUbCap) return Result::kOk;
      if (s <= eps) return Result::kOk;
      double safeUb = s + kComplMemberUbMargin * (1.0 + std::fabs(s));
      // Never below the column's own lower bound (scratch dust on a
      // sign-constrained dual reads as "pinned at its lb").
      if (safeUb < model->col_lower_[col]) safeUb = model->col_lower_[col];
      const double ub = model->col_upper_[col];
      if (!(safeUb < ub)) return Result::kOk;
      HPRESOLVE_CHECKED_CALL(changeColUpper(col, safeUb));
      ++memberUbCommitted;
      if (ub >= kHighsInf ||
          ub - safeUb > kComplMemberUbProgressTol * (1.0 + std::fabs(ub)))
        memberUbProgress = true;
      return Result::kOk;
    };
    // Would commitMemberUb tighten `col`?  (Counts the commits the
    // resolved-primal-side skip suppresses; diagnostic only.)
    auto wouldCommit = [&](HighsInt col) {
      if (col < 0 || colDeleted[col]) return false;
      const double s = scratch.ub[col];
      if (!(s < kHighsInf) || s > kComplMemberUbCap || s <= eps) return false;
      double safeUb = s + kComplMemberUbMargin * (1.0 + std::fabs(s));
      if (safeUb < model->col_lower_[col]) safeUb = model->col_lower_[col];
      return safeUb < model->col_upper_[col];
    };
    for (const auto& pair : model->bilevel_.pairs) {
      if (complPrimalSideResolved(pair)) {
        if (wouldCommit(pair.second)) ++complTiming.memberUbSuppressed;
        continue;
      }
      HPRESOLVE_CHECKED_CALL(commitMemberUb(pair.second));
    }
    for (const auto& rpair : model->bilevel_.row_pairs) {
      const HighsInt row = rpair.first;
      bool resolved = row < 0 || rowDeleted[row];
      if (!resolved) {
        // row pinned ACTIVE at the pair's reference side
        const double bv = rpair.at_upper ? model->row_upper_[row]
                                         : model->row_lower_[row];
        resolved = bv > -kHighsInf && bv < kHighsInf &&
                   (rpair.at_upper
                        ? model->row_lower_[row] >= bv - primal_feastol
                        : model->row_upper_[row] <= bv + primal_feastol);
      }
      if (resolved) {
        if (wouldCommit(rpair.second)) ++complTiming.memberUbSuppressed;
        continue;
      }
      HPRESOLVE_CHECKED_CALL(commitMemberUb(rpair.second));
    }
    complTiming.memberUbCommits += memberUbCommitted;
    if (memberUbProgress) ++complTightenProgress;
  }

  // Scratch activity bounds of a row (whole-row versions for the row-pair
  // tests): finite only when the pass ran and no contributor is infinite.
  auto scratchRowActLo = [&](HighsInt row) {
    return scratch.valid && scratch.nInfLo[row] == 0 ? scratch.actLo[row]
                                                     : -kHighsInf;
  };
  auto scratchRowActHi = [&](HighsInt row) {
    return scratch.valid && scratch.nInfHi[row] == 0 ? scratch.actHi[row]
                                                     : kHighsInf;
  };

  // Per-fixing evidence log (BEERS_COMPL_FBBT_LOG), original model indices.
  auto logFix = [&](const char* rule, HighsInt col, HighsInt row = -1) {
    if (!complFbbtLog()) return;
    fprintf(stderr, "[compl-tighten] rule=%s origCol=%d origRow=%d\n", rule,
            col >= 0 ? (int)postsolve_stack.getOrigColIndex(col) : -1,
            row >= 0 ? (int)postsolve_stack.getOrigRowIndex(row) : -1);
  };

  // Whether the current tighten call fired at least one rule off a
  // certificate only the scratch pass supplied (the same rule evaluated on
  // the hard-bound certificate would not have fired).  Feeds the
  // complFbbtDried dry-out latch: a scratch pass that changed no decision
  // is not re-run on the remaining tighten calls of this presolve run.
  bool scratchPaid = false;

  // Per-call cache for the scale-aware certificate margin (complCertMargin);
  // see its definition for the live-row-scale rationale and why per-call
  // caching is safe.  Member storage, cleared here so each call still starts
  // from an empty cache (the per-call safety argument is unchanged).
  std::unordered_map<HighsInt, double>& rowScaleCache = complRowScaleCache_;
  rowScaleCache.clear();

  // Fresh implied bounds of a column (complFreshImpliedBounds carries the
  // full soundness contract, including the deliberately unmargined scratch
  // floor): lb/ub see the scratch bounds, lbHard/ubHard carry the
  // scratch-free (pre-C2) certificate for the dry-out latch attribution.
  auto freshImpliedBounds = [&](HighsInt col, double& lb, double& ub,
                                double& lbHard, double& ubHard) {
    complFreshImpliedBounds(col, scratch, rowScaleCache, lb, ub, lbHard,
                            ubHard);
  };

  BEERS_PHASE_SCOPE(kPhComplTighten);
  const double timeStart = complTimingEnabled ? complTiming.now() : 0.0;
  ++complTiming.tightenCalls;

  size_t numFixed;
  do {
    numFixed = 0;
    ++complTiming.tightenRounds;

    for (const auto& pair : model->bilevel_.pairs) {
      const HighsInt s_col = pair.first, lam_col = pair.second;
      // Skip pairs already resolved or with an eliminated member
      if (colDeleted[s_col] || colDeleted[lam_col]) continue;
      if (model->col_upper_[lam_col] <= eps) continue;
      // The s-side residual is `first`'s distance from the pair's reference
      // bound (see HighsComplementarityPair): value - bound_val for a
      // lower-side pair, bound_val - value for an upper-side one.  With a
      // materialized slack every eps test below was a bare eps on the slack
      // VALUE; the residual is that same quantity, so bare eps on the
      // residual reproduces the historic arithmetic exactly.
      const double bv = pair.bound_val;
      // s side pinned AT the reference bound: residual identically zero,
      // pair resolved.  (bv == 0 reduces to the historic ub<=eps && lb>=-eps.)
      if (model->col_upper_[s_col] <= bv + eps &&
          model->col_lower_[s_col] >= bv - eps)
        continue;

      double lb_s, ub_s, lb_l, ub_l;
      double lbHard_s, ubHard_s, lbHard_l, ubHard_l;
      freshImpliedBounds(s_col, lb_s, ub_s, lbHard_s, ubHard_s);
      freshImpliedBounds(lam_col, lb_l, ub_l, lbHard_l, ubHard_l);
      // Implied bounds of the RESIDUAL from the implied bounds of the column.
      const double r_lb = pair.at_upper ? bv - ub_s : lb_s - bv;
      const double r_ub = pair.at_upper ? bv - lb_s : ub_s - bv;
      const double rHard_lb = pair.at_upper ? bv - ubHard_s : lbHard_s - bv;
      const double rHard_ub = pair.at_upper ? bv - lbHard_s : ubHard_s - bv;
      // Pinning the s side "residual = 0" means pinning the column AT the
      // reference bound: cap its far side at bv.
      auto pinAtBound = [&]() -> Result {
        return pair.at_upper ? changeColLower(s_col, bv)
                             : changeColUpper(s_col, bv);
      };
      // The model bound on the NEAR side of the reference bound must already
      // agree before we pin (mirror of the historic col_lower >= -eps guard).
      const bool near_side_ok = pair.at_upper
                                    ? model->col_upper_[s_col] <= bv + eps
                                    : model->col_lower_[s_col] >= bv - eps;

      if (ub_l <= eps) {
        // dual provably zero
        scratchPaid = scratchPaid || ubHard_l > eps;
        logFix("col-dual-zero", lam_col);
        HPRESOLVE_CHECKED_CALL(changeColUpper(lam_col, 0.0));
        ++numFixed;
      } else if (r_ub <= eps && near_side_ok) {
        // residual provably zero: pin the s side at its reference bound
        scratchPaid = scratchPaid || rHard_ub > eps;
        logFix("col-slack-zero", s_col);
        HPRESOLVE_CHECKED_CALL(pinAtBound());
        ++numFixed;
      } else if (r_lb > eps) {
        // residual provably positive (the column can never reach its
        // reference bound -- for an upper-side pair this includes a model
        // upper bound tightened strictly inside bound_val): dual must be
        // zero.  changeColUpper marks all rows containing lam_col as
        // changed, so the next presolveChangedRows pass propagates further.
        scratchPaid = scratchPaid || rHard_lb <= eps;
        logFix("col-slack-pos", lam_col);
        HPRESOLVE_CHECKED_CALL(changeColUpper(lam_col, 0.0));
        ++numFixed;
      } else if (lb_l > eps) {
        // dual provably positive: the s side must sit at its reference
        // bound.  For a CONSTRAINT/VAR_UB pair this pins the row/upper bound
        // active; for a Tier-1 VAR_LB pair (s_col == y_j, bv == 0) it fixes
        // y_j = 0.  A crossing with a hard bound strictly inside bv is
        // caught as primal infeasibility inside changeColUpper/Lower.
        scratchPaid = scratchPaid || lbHard_l <= eps;
        logFix("col-dual-pos", s_col);
        HPRESOLVE_CHECKED_CALL(pinAtBound());
        ++numFixed;
      }
    }

    // Row-based pairs (row_i, lambda_i): the "slack" is the row residual
    // from the pair's OWN reference side.  The side is the pair's explicit
    // at_upper; the reference bound is read LIVE from that side of the row
    // (presolve legitimately rewrites member-row bounds -- substitution
    // shifts, scaling -- and every rewrite moves bound and activity
    // consistently; see HighsComplementarityRowPair).
    for (const auto& pair : model->bilevel_.row_pairs) {
      const HighsInt row = pair.first;
      const HighsInt lam_col = pair.second;
      if (rowDeleted[row] || colDeleted[lam_col]) continue;
      if (model->col_upper_[lam_col] <= eps) continue;  // resolved
      const double bv = pair.at_upper ? model->row_upper_[row]
                                      : model->row_lower_[row];
      // Validation only: the reference side must have stayed finite (member
      // rows are only rewritten by affine-consistent transforms, which
      // preserve finiteness).
      if (bv <= -kHighsInf || bv >= kHighsInf) continue;
      // Resolved when the row is pinned active AT THIS PAIR'S side (its far
      // bound has reached bv): the residual is then identically zero and the
      // pair holds for any dual.  For a one-sided row this is exactly
      // isEquation(row) -- the historic test -- but stated per pair, so a
      // ranged row pinned at its OTHER side does not wrongly release this
      // one.
      if (pair.at_upper ? model->row_lower_[row] >= bv - eps
                        : model->row_upper_[row] <= bv + eps)
        continue;

      // dual provably zero from its own rows (stationarity arithmetic)
      double lb_l, ub_l, lbHard_l, ubHard_l;
      freshImpliedBounds(lam_col, lb_l, ub_l, lbHard_l, ubHard_l);
      if (ub_l <= eps) {
        scratchPaid = scratchPaid || ubHard_l > eps;
        logFix("row-dual-zero", lam_col, row);
        HPRESOLVE_CHECKED_CALL(changeColUpper(lam_col, 0.0));
        ++numFixed;
        continue;
      }

      // residual provably positive (row can never bind) -> dual is zero.
      // Once lambda_i is fixed the row may be removed as redundant (see
      // rowPresolve), dropping the pair.  Two certificates are consulted:
      // the tracked activity bounds (getSumUpper/Lower; live, so they see
      // commits made earlier in this fixpoint) and, when the scratch pass
      // ran, the scratch-bound activities (which see through member columns
      // the tracked state is blind to).  With K=0 only the former apply.
      //
      // The TRACKED half gets the scale-aware margin (docs/
      // propagation_hardening.md item 1): a bare eps chains with the
      // column-pair deduction into excluding eps-complementary optima on
      // big-M-coefficient rows, and unlike the node-level twin this fixing
      // is PERMANENT.  The SCRATCH half is deliberately left at bare `eps`:
      // a SINGLE row's scale cannot bound multi-row chained error, so
      // margining it would launder an underivable error through a margin
      // that looks rigorous but is not -- the same honest open gap as the
      // scratch floor in freshImpliedBounds.
      // (review history: docs/propagation_hardening.md)
      const double margin = complCertMargin(row, rowScaleCache);
      bool nonbinding = false;
      bool nonbindingScratch = false;
      if (pair.at_upper) {
        if (impliedRowBounds.getSumUpper(row) < bv - margin)
          nonbinding = true;  // upper side: max activity below the bound
        else if (scratchRowActHi(row) < bv - eps)
          nonbinding = nonbindingScratch = true;
      } else {
        if (impliedRowBounds.getSumLower(row) > bv + margin)
          nonbinding = true;  // lower side: min activity above the bound
        else if (scratchRowActLo(row) > bv + eps)
          nonbinding = nonbindingScratch = true;
      }
      if (nonbinding) {
        scratchPaid = scratchPaid || nonbindingScratch;
        logFix("row-nonbinding", lam_col, row);
        HPRESOLVE_CHECKED_CALL(changeColUpper(lam_col, 0.0));
        ++numFixed;
        continue;
      }

      // residual provably zero (row always binds; pinning changes nothing
      // feasible), or dual provably positive (the row must bind): pin the row
      // active at the pair's reference side.  The equality resolves the pair
      // -- the release sweep drops it, or remapComplementarityPairs reports
      // a survivor as "row primal active".
      //
      // `lb_l > eps` compares against lam_col's OWN freshImpliedBounds
      // output, which already carries its own margin -- that half of this OR
      // is hardened.  The `getSum*Orig`/`scratchRowAct*` half is DELIBERATELY
      // LEFT AT BARE `eps`: unlike nonbinding (a robust-GAP claim), this is a
      // near-EQUALITY claim against a value the row constraint itself already
      // bounds activity by, and widening it would demand activity provably
      // OVERSHOOT its own row limit.  Left as future work alongside the
      // scratch-floor gap rather than shipped unverified.
      // (full deliberation: docs/propagation_hardening.md)
      bool pinActive = false;
      if (pair.at_upper) {
        if (lb_l > eps ||
            impliedRowBounds.getSumLowerOrig(row) >= bv - eps ||
            scratchRowActLo(row) >= bv - eps) {
          scratchPaid =
              scratchPaid ||
              (lbHard_l <= eps &&
               impliedRowBounds.getSumLowerOrig(row) < bv - eps);
          pinActive = true;
        }
      } else {
        if (lb_l > eps ||
            impliedRowBounds.getSumUpperOrig(row) <= bv + eps ||
            scratchRowActHi(row) <= bv + eps) {
          scratchPaid =
              scratchPaid ||
              (lbHard_l <= eps &&
               impliedRowBounds.getSumUpperOrig(row) > bv + eps);
          pinActive = true;
        }
      }
      if (pinActive) {
        logFix("row-pin-active", lam_col, row);
        pinRowActive(row, bv, pair.at_upper);
        ++numFixed;
      }
    }
    complTightenProgress += (HighsInt)numFixed;
  } while (numFixed > 0);

  // Dry-out: a scratch pass whose certificates fired nothing the one-level
  // machinery would not also have fired is not recomputed on the remaining
  // tighten calls of this run (measured: the dense xu KKT models pay
  // seconds across 6 calls for zero decisions).  Paying passes keep the
  // latch open, so the general*-class cascades are unaffected.
  if (scratch.valid && !scratchPaid && memberUbCommitted == 0)
    complFbbtDried = true;

  if (complTimingEnabled) complTiming.tighten += complTiming.now() - timeStart;

  return complementarityReleaseTail(postsolve_stack);
}

HPresolve::Result HPresolve::complementarityReleaseTail(
    HighsPostsolveStack& postsolve_stack) {
  // bilevel_presolve_compl_redundancy (default ON): vacuous-dual redundancy release.
  // Runs after the resolution fixpoint (its certificates only get stronger
  // as bounds commit) and before the release sweep, which then drops the
  // pairs whose lambdas it fixed.  Progress is folded into
  // complTightenProgress so fastPresolveLoop lets the generic reductions
  // cascade on the released columns/rows.
  {
    ComplTimeScope redundancyScope(complTiming.redundancy);
    size_t redundancyFixed = 0;
    HPRESOLVE_CHECKED_CALL(
        complRedundancyRelease(postsolve_stack, redundancyFixed));
    complTightenProgress += (HighsInt)redundancyFixed;
    complTiming.redundancyReleases += (int64_t)redundancyFixed;
  }

  // Release the pairs that the passes above (or any generic reduction) have
  // resolved, so that the surviving sides become ordinary columns/rows again.
  const double timeRelease = complTimingEnabled ? complTiming.now() : 0.0;
  const size_t pairsBefore = model->bilevel_.pairs.size() +
                             model->bilevel_.row_pairs.size();
  HPRESOLVE_CHECKED_CALL(releaseResolvedComplementarityPairs());
  complTightenProgress +=
      (HighsInt)(pairsBefore - model->bilevel_.pairs.size() -
                 model->bilevel_.row_pairs.size());
  if (complTimingEnabled)
    complTiming.release += complTiming.now() - timeRelease;

  return Result::kOk;
}

// bilevel_presolve_compl_redundancy (default ON since c5-redundancy-300):
// vacuous-dual pair redundancy release; off restores the pre-C5 behaviour
// for A/B.
//
// Evidence (434 curated, -t 300, -j 1, same binary with the gate toggled):
// 329 vs 328 solved, geomean 0.77 vs 0.78 at both shifts, 0 objective
// disagreements.  Fired on 40 instances, 36 timing-neutral; sorrell3
// 63.5->2.6s and 16.8->1.9s (all pairs released, reaching CPLEX's reduced
// model size), n3seq24_0_100 newly solved.  One known regression:
// cvs16r128-89_0_100 0.5->2.0s, where only 16 of 4,633 pairs are
// certifiable and the certificate scan repeats every fastPresolveLoop
// iteration -- the fix is a dirty-set scan (re-examine only pairs whose
// lambda column/rows changed), NOT a dry-pass latch, which would forfeit
// releases that later bound commits make certifiable.

// Vacuous-dual redundancy release (bilevel_presolve_compl_redundancy, default ON).
//
// CERTIFICATE.  A pair (s, lambda) -- column- or row-based -- is released by
// fixing lambda := 0 when every feasible point P of the CURRENT
// pair-constrained model maps to a feasible point P' with identical values
// on every column except lambda, an optional free helper column z, and one
// designated cost-0 column-singleton absorber w per equality row, such that
// P' has lambda = 0.  Since none of the moved columns carries objective
// cost, P' has the SAME objective value; since lambda = 0 satisfies the
// pair's product trivially and no other pair's member moves, P' satisfies
// every pair; and because P' is primal feasible + dual feasible + fully
// complementary, it is a genuine KKT point -- strong duality holds at P',
// so every SD-derived downstream certificate (lin_sd row, OE rows, z-free
// SD-template cuts) remains valid at P'.  Fixing lambda's upper bound to 0
// therefore preserves the optimal value and at least one optimal solution.
//
// The map is  lambda -> 0,  z -> z - t*lambda  (t >= 0 chosen below), and
// per absorbed equality row w := (rhs - rest)/a_w.  Feasibility of P' is
// certified row-by-row over the union of lambda's and z's rows:
//
//  1. ABSORBED equality row: the row contains a cost-0, continuous,
//     non-member column singleton w whose forced value (rhs - rest)/a_w is
//     interval-certified inside w's bounds over the hard boxes of ALL other
//     columns (margin: complCertMargin/|a_w|).  The row stays satisfied
//     with unchanged activity for ANY values of the other columns --
//     including the mapped ones -- so it is member-safe.  When w itself is
//     FREE the containment test passes unconditionally (a free singleton
//     absorbs anything -- sound); a free NON-singleton column elsewhere in
//     the row makes the residual interval infinite and the test declines,
//     unless a free w covers it (also sound, same absorber argument).
//  2. TWIN-EXEMPT one-sided inequality: another one-sided row K of lambda's
//     column has, after normalizing both rows to <=-form, identical
//     coefficients on every column except lambda (exact fp equality; the
//     rows come from the same generator) and rhs_K <= rhs_E.  At the mapped
//     point lambda = 0, so act(E) = act(K) + (aE - aK)*0 = act(K) <= rhs_K
//     <= rhs_E: E is satisfied whenever K is.  K itself stays in the
//     direction system (3.), so this cannot chain through an unenforced row.
//  3. DIRECTION one-sided inequality (normalized to <=-form, coefficients
//     a'_lam, a'_z): the per-unit activity change is c0 + c1*t with
//     c0 = -a'_lam, c1 = -a'_z, and the certificate demands c0 + c1*t <= 0,
//     i.e. the row only relaxes along the map.  All such conditions are
//     one-sided linear constraints on t; the release fires iff their
//     intersection with t >= 0 is nonempty.  Rows whose activity changes
//     must not be complementarity member rows (their residual feeds another
//     pair) -- absorbed rows are exempt from that requirement because their
//     activity is invariant.
//
// Numerics: the t-conditions are evaluated in plain floating point; a
// binding condition (c0 + c1*t == 0 at the chosen t) can be off by sub-ulp
// rounding, orders of magnitude below primal_feastol.  This is the same
// class of honest, documented gap as the C2 scratch floor (see
// docs/propagation_hardening.md); everything interval-based (absorbers)
// carries the standard scale-aware margin.
//
// WHY the blanket dual-reduction ban (hasComplementarity()) does not apply:
// the generic dominated-column argument is blind to the pairs; this rule
// requires lambda to be the dual side of EXACTLY ONE pair, moves only
// non-member helper columns, and produces a mapped point that satisfies
// every pair -- the mapping preserves the complementarity-feasible set's
// optimal value by construction.
HPresolve::Result HPresolve::complRedundancyRelease(
    HighsPostsolveStack& postsolve_stack, size_t& numFixed) {
  if (!options->bilevel_presolve_compl_redundancy) return Result::kOk;
  ++complTiming.redundancyCalls;
  const double eps = primal_feastol;
  const double inf = kHighsInf;

  // Work caps: the certificate only pays on small dual columns; anything
  // bigger is skipped rather than half-checked.
  const HighsInt kMaxLamCol = 32;   // lambda / helper column length
  const HighsInt kMaxRowLen = 64;   // absorbed / twin / helper-scan row length
  const int kMaxHelpers = 4;        // helper candidates tried per lambda

  // lambda must be the dual (second) side of exactly one pair and never a
  // primal (first) side.  Dense per-column counts: the hash containers this
  // replaces were rebuilt from scratch on every pass, i.e. O(#pairs) hash
  // inserts per fastPresolveLoop iteration.
  std::vector<HighsInt>& secondCount = complC5SecondCount_;
  std::vector<uint8_t>& firstCols = complC5IsFirst_;
  secondCount.assign(model->num_col_, 0);
  firstCols.assign(model->num_col_, 0);
  // Range-guarded exactly like okSetupPresolveDataStructures' member-flag
  // loops: these are DENSE arrays indexed by raw pair column indices, so an out-of-range
  // index would be a silent heap write here (the unordered_map/set this
  // replaced merely stored a garbage key).  The codebase does not assume
  // pair indices are in range -- do not assume it here either.
  const HighsInt nCol = model->num_col_;
  auto validCol = [nCol](HighsInt c) { return c >= 0 && c < nCol; };
  for (const auto& pair : model->bilevel_.pairs) {
    if (validCol(pair.second)) ++secondCount[pair.second];
    if (validCol(pair.first)) firstCols[pair.first] = 1;
  }
  for (const auto& pair : model->bilevel_.row_pairs)
    if (validCol(pair.second)) ++secondCount[pair.second];

  // --- dirty-set bookkeeping (see the memo contract in HPresolve.h) -------
  // Propagate the column channel first, stamped at the pass we are leaving,
  // then open the new pass: a memo taken at pass P is valid at pass P+1
  // exactly while every row of its lambda carries a touch stamp < P.
  if (complC5Hash_.size() != static_cast<size_t>(model->num_col_) ||
      complC5RowTouch_.size() != static_cast<size_t>(model->num_row_)) {
    complC5Hash_.assign(model->num_col_, 0);
    complC5Pass_.assign(model->num_col_, -1);
    complC5ColDirty_.assign(model->num_col_, 0);
    complC5DirtyCols_.clear();
    complC5RowTouch_.assign(model->num_row_, complC5PassCounter_);
  }
  for (const HighsInt c : complC5DirtyCols_) {
    complC5ColDirty_[c] = 0;
    for (HighsInt pos = colhead[c]; pos != -1; pos = Anext[pos])
      complC5RowTouch_[Arow[pos]] = complC5PassCounter_;
  }
  complC5DirtyCols_.clear();
  ++complC5PassCounter_;

  // Hash of the certificate's level-1 inputs (lambda's own column state, its
  // pair role, and the identity/coefficient/bounds/size/member flag of every
  // row it sits in).  Level-2 inputs are covered by complC5RowTouch_.
  auto hashMix = [](uint64_t h, uint64_t v) {
    return h ^ (v + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2));
  };
  auto hashDbl = [&](uint64_t h, double d) {
    uint64_t u;
    std::memcpy(&u, &d, sizeof(u));
    return hashMix(h, u);
  };
  auto levelOneHash = [&](HighsInt lam) {
    uint64_t h = 0xcbf29ce484222325ULL;
    h = hashDbl(h, model->col_lower_[lam]);
    h = hashDbl(h, model->col_upper_[lam]);
    h = hashDbl(h, model->col_cost_[lam]);
    h = hashMix(h, static_cast<uint64_t>(
                       model->integrality_.empty()
                           ? 0
                           : static_cast<int>(model->integrality_[lam])));
    h = hashMix(h, static_cast<uint64_t>(colsize[lam]));
    h = hashMix(h, static_cast<uint64_t>(secondCount[lam]));
    h = hashMix(h, static_cast<uint64_t>(firstCols[lam]));
    for (HighsInt pos = colhead[lam]; pos != -1; pos = Anext[pos]) {
      const HighsInt row = Arow[pos];
      h = hashMix(h, static_cast<uint64_t>(row));
      h = hashDbl(h, Avalue[pos]);
      h = hashMix(h, static_cast<uint64_t>(rowDeleted[row] ? 1 : 0));
      h = hashDbl(h, model->row_lower_[row]);
      h = hashDbl(h, model->row_upper_[row]);
      h = hashMix(h, static_cast<uint64_t>(rowsize[row]));
      h = hashMix(h, static_cast<uint64_t>(isComplRow(row) ? 1 : 0));
    }
    return h;
  };

  std::unordered_map<HighsInt, double>& rowScaleCache = complRowScaleCache_;

  auto isContinuous = [&](HighsInt col) {
    return model->integrality_.empty() ||
           model->integrality_[col] == HighsVarType::kContinuous;
  };

  // One-sided-inequality normalization to <=-form.  Returns false for
  // equality/ranged rows.  sgn = +1 keeps the row, -1 negates it.
  auto normalizeIneq = [&](HighsInt row, double& sgn, double& rhs) {
    const double rl = model->row_lower_[row];
    const double ru = model->row_upper_[row];
    const bool hasLo = rl != -inf, hasUp = ru != inf;
    if (hasLo == hasUp) return false;  // equality/ranged or free row
    if (hasUp) {
      sgn = 1.0;
      rhs = ru;
    } else {
      sgn = -1.0;
      rhs = -rl;
    }
    return true;
  };

  // Absorber test for an equality row (rl == ru finite): some cost-0
  // continuous non-member column singleton w != lam whose forced value is
  // interval-contained in its bounds (margin complCertMargin/|a_w|).
  auto rowAbsorbable = [&](HighsInt row, HighsInt lam) {
    const double rl = model->row_lower_[row];
    if (rl != model->row_upper_[row] || rl == -inf || rl == inf) return false;
    if (rowsize[row] > kMaxRowLen) return false;
    for (const HighsSliceNonzero& nz : getRowVector(row)) {
      const HighsInt w = nz.index();
      if (w == lam) continue;
      if (colsize[w] != 1) continue;
      if (isComplMember(w)) continue;
      if (model->col_cost_[w] != 0.0) continue;
      if (!isContinuous(w)) continue;
      const double a = nz.value();
      if (a == 0.0) continue;
      const double resLo = impliedRowBounds.getResidualSumLowerOrig(row, w, a);
      const double resHi = impliedRowBounds.getResidualSumUpperOrig(row, w, a);
      double wlo, whi;
      if (a > 0) {
        wlo = resHi >= inf ? -inf : (rl - resHi) / a;
        whi = resLo <= -inf ? inf : (rl - resLo) / a;
      } else {
        wlo = resLo <= -inf ? -inf : (rl - resLo) / a;
        whi = resHi >= inf ? inf : (rl - resHi) / a;
      }
      const double m = complCertMargin(row, rowScaleCache) / std::fabs(a);
      const double wl = model->col_lower_[w], wu = model->col_upper_[w];
      const bool loOk = wl == -inf || (wlo > -inf && wlo >= wl + m);
      const bool hiOk = wu == inf || (whi < inf && whi <= wu - m);
      if (loOk && hiOk) return true;
    }
    return false;
  };

  // Classification of one of lambda's rows, normalized to <=-form.  The
  // scratch vectors live at call scope: they were function-local per lambda
  // and cost four heap allocations per certificate try (millions per pass on
  // pair-dense models).
  struct IneqRow {
    HighsInt row;
    double sgn;    // normalization to <=-form
    double rhs;    // normalized rhs
    double aLam;   // normalized lambda coefficient
    bool exempt;
  };
  std::vector<IneqRow> ineq;
  std::vector<const IneqRow*> kept;
  std::vector<const IneqRow*> blocked;
  std::vector<HighsInt> helpers;

  // The certificate proper: pure (reads only, commits nothing), so its
  // verdict is a function of the inputs the memo tracks.  `memoizable` is
  // cleared as soon as the evaluation reaches the helper arm, which reads
  // rows outside lambda's own neighbourhood.
  auto certify = [&](HighsInt lam, bool& memoizable) -> bool {
    // Classify lambda's rows.
    ineq.clear();
    for (HighsInt pos = colhead[lam]; pos != -1; pos = Anext[pos]) {
      const HighsInt row = Arow[pos];
      if (rowDeleted[row]) continue;
      if (model->row_lower_[row] == -inf && model->row_upper_[row] == inf)
        continue;  // free row constrains nothing
      double sgn, rhs;
      if (normalizeIneq(row, sgn, rhs)) {
        if (isComplRow(row)) return false;  // residual feeds a pair
        ineq.push_back({row, sgn, rhs, sgn * Avalue[pos], false});
      } else {
        // equality (or ranged, which rowAbsorbable rejects): must absorb
        if (!rowAbsorbable(row, lam)) return false;
      }
    }

    // Twin exemption: process in (rhs asc, aLam desc) order so every kept
    // row precedes the rows it can exempt (kept.rhs <= exempt.rhs) and the
    // kept representative of a twin group carries the weakest t-burden.
    std::sort(ineq.begin(), ineq.end(), [](const IneqRow& a, const IneqRow& b) {
      return a.rhs < b.rhs || (a.rhs == b.rhs && a.aLam > b.aLam);
    });
    auto twinOf = [&](const IneqRow& kept, const IneqRow& cand) {
      // identical normalized coefficients on every column except lam
      if (rowsize[kept.row] != rowsize[cand.row]) return false;
      if (rowsize[cand.row] > kMaxRowLen) return false;
      for (const HighsSliceNonzero& nz : getRowVector(cand.row)) {
        const HighsInt c = nz.index();
        if (c == lam) continue;
        const HighsInt kpos = findNonzero(kept.row, c);
        if (kpos == -1) return false;
        if (kept.sgn * Avalue[kpos] != cand.sgn * nz.value()) return false;
      }
      return true;
    };
    for (size_t i = 0; i < ineq.size(); ++i) {
      if (ineq[i].exempt) continue;
      for (size_t k = 0; k < i; ++k) {
        if (ineq[k].exempt) continue;
        if (ineq[k].rhs <= ineq[i].rhs && twinOf(ineq[k], ineq[i])) {
          ineq[i].exempt = true;
          break;
        }
      }
    }

    // Direction system.  First try without a helper (t irrelevant): every
    // kept row must have c0 = -aLam <= 0.
    kept.clear();
    blocked.clear();
    for (const IneqRow& r : ineq) {
      if (r.exempt) continue;
      kept.push_back(&r);
      if (-r.aLam > 0.0) blocked.push_back(&r);
    }
    bool certified = blocked.empty();

    if (!certified) {
      // Helper candidates: free, cost-0, continuous, non-member columns of
      // the blocked rows whose own rows are all one-sided non-member
      // inequalities.
      helpers.clear();
      for (size_t bi = 0; bi < blocked.size() && bi < 2; ++bi) {
        const HighsInt brow = blocked[bi]->row;
        if (rowsize[brow] > kMaxRowLen) continue;
        for (const HighsSliceNonzero& nz : getRowVector(brow)) {
          const HighsInt h = nz.index();
          if ((int)helpers.size() >= kMaxHelpers) break;
          if (h == lam || isComplMember(h)) continue;
          if (model->col_cost_[h] != 0.0) continue;
          if (!isContinuous(h)) continue;
          if (model->col_lower_[h] != -inf || model->col_upper_[h] != inf)
            continue;
          if (colsize[h] > kMaxLamCol) continue;
          if (std::find(helpers.begin(), helpers.end(), h) != helpers.end())
            continue;
          helpers.push_back(h);
        }
      }

      for (const HighsInt h : helpers) {
        // From here the certificate reads the helper's OWN rows, which are
        // not in lambda's tracked neighbourhood: the verdict must not be
        // memoized.
        memoizable = false;
        // z's own rows must all be one-sided non-member inequalities (an
        // equality containing the free z can never absorb it).
        bool hOk = true;
        for (HighsInt pos = colhead[h]; pos != -1 && hOk; pos = Anext[pos]) {
          const HighsInt row = Arow[pos];
          if (rowDeleted[row]) continue;
          if (model->row_lower_[row] == -inf && model->row_upper_[row] == inf)
            continue;  // free row constrains nothing
          double sgn, rhs;
          if (!normalizeIneq(row, sgn, rhs) || isComplRow(row)) hOk = false;
        }
        if (!hOk) continue;

        double tlo = 0.0, thi = inf;
        bool tInfeasible = false;
        auto addCond = [&](double c0, double c1) {
          // condition: c0 + c1 * t <= 0 over t in [tlo, thi]
          if (c1 == 0.0) {
            if (c0 > 0.0) tInfeasible = true;
          } else if (c1 < 0.0) {
            tlo = std::max(tlo, c0 / -c1);
          } else {
            thi = std::min(thi, -c0 / c1);
          }
        };
        // kept lambda-rows (helper coefficient looked up per row)
        for (const IneqRow* r : kept) {
          const HighsInt hpos = findNonzero(r->row, h);
          const double aH = hpos == -1 ? 0.0 : r->sgn * Avalue[hpos];
          addCond(-r->aLam, -aH);
        }
        // helper-only rows (rows of z that do not contain lam; rows that do
        // are already classified above -- kept or twin-exempt)
        for (HighsInt pos = colhead[h]; pos != -1; pos = Anext[pos]) {
          const HighsInt row = Arow[pos];
          if (rowDeleted[row]) continue;
          if (findNonzero(row, lam) != -1) continue;
          double sgn, rhs;
          if (!normalizeIneq(row, sgn, rhs)) continue;  // unreachable (hOk)
          addCond(0.0, -sgn * Avalue[pos]);
        }
        if (!tInfeasible && tlo <= thi) {
          certified = true;
          break;
        }
      }
    }

    return certified;
  };

  // Attempt to certify the release of `lam`; on success commit lam := 0.
  // Returns kOk always except on a propagation error from changeColUpper.
  auto tryRelease = [&](HighsInt lam, HighsInt pairRow) -> Result {
    ++complTiming.redundancyScans;
    if (colDeleted[lam]) return Result::kOk;
    if (model->col_upper_[lam] <= eps) return Result::kOk;  // already resolved
    if (model->col_lower_[lam] > 0.0 || model->col_lower_[lam] < -eps)
      return Result::kOk;
    if (model->col_cost_[lam] != 0.0) return Result::kOk;
    if (!isContinuous(lam)) return Result::kOk;
    if (secondCount[lam] != 1 || firstCols[lam]) return Result::kOk;
    if (colsize[lam] > kMaxLamCol) return Result::kOk;
    ++complTiming.redundancyTries;

    // Dirty-set skip: a memoized DECLINE stands while none of lambda's rows
    // has been touched since it was taken and its level-1 hash is unchanged.
    const uint64_t hash = levelOneHash(lam);
    if (complC5Pass_[lam] >= 0 && complC5Hash_[lam] == hash) {
      bool clean = true;
      for (HighsInt pos = colhead[lam]; pos != -1 && clean; pos = Anext[pos])
        if (complC5RowTouch_[Arow[pos]] >= complC5Pass_[lam]) clean = false;
      if (clean) {
        ++complTiming.redundancySkips;
        return Result::kOk;
      }
    }

    bool memoizable = true;
    const bool certified = certify(lam, memoizable);
    if (!certified) {
      // certify() commits nothing, so the hash taken above still describes
      // the state the decline was derived from.
      complC5Hash_[lam] = hash;
      complC5Pass_[lam] = memoizable ? complC5PassCounter_ : int64_t{-1};
      return Result::kOk;
    }
    complC5Pass_[lam] = -1;
    if (complFbbtLog())
      fprintf(stderr, "[compl-redundancy] release origCol=%d origRow=%d\n",
              (int)postsolve_stack.getOrigColIndex(lam),
              pairRow >= 0 ? (int)postsolve_stack.getOrigRowIndex(pairRow)
                           : -1);
    HPRESOLVE_CHECKED_CALL(changeColUpper(lam, 0.0));
    // An OPTIMALITY argument (some optimal dual has lambda = 0), not a
    // feasibility one: mark it so the effective-bounds back-map does not
    // publish [0, 0] as a bound of the original model.
    postsolve_stack.markOptimalityFix(lam);
    ++numFixed;
    return Result::kOk;
  };

  for (const auto& pair : model->bilevel_.row_pairs) {
    if (rowDeleted[pair.first]) continue;
    HPRESOLVE_CHECKED_CALL(tryRelease(pair.second, pair.first));
  }
  for (const auto& pair : model->bilevel_.pairs) {
    if (colDeleted[pair.first]) continue;
    HPRESOLVE_CHECKED_CALL(tryRelease(pair.second, HighsInt{-1}));
  }
  return Result::kOk;
}

bool HPresolve::complSideFixedAtZero(HighsInt col) const {
  const double eps = primal_feastol;
  if (colDeleted[col]) {
    auto it = complColFixValue.find(col);
    return it != complColFixValue.end() && std::fabs(it->second) <= eps;
  }
  return model->col_upper_[col] <= eps && model->col_lower_[col] >= -eps;
}

bool HPresolve::complSidePositive(HighsInt col) const {
  const double eps = primal_feastol;
  if (colDeleted[col]) {
    auto it = complColFixValue.find(col);
    return it != complColFixValue.end() && it->second > eps;
  }
  return model->col_lower_[col] > eps;
}

bool HPresolve::complPrimalSideResolved(
    const HighsLp::HighsComplementarityPair& pair) const {
  const double eps = primal_feastol;
  const HighsInt col = pair.first;
  const double bv = pair.bound_val;
  if (colDeleted[col]) {
    // removed at a fix value: resolved iff that value sits at the reference
    // bound (residual zero there)
    auto it = complColFixValue.find(col);
    return it != complColFixValue.end() && std::fabs(it->second - bv) <= eps;
  }
  // live: pinned at the reference bound by its model bounds
  return model->col_upper_[col] <= bv + eps &&
         model->col_lower_[col] >= bv - eps;
}

bool HPresolve::complPrimalSidePositive(
    const HighsLp::HighsComplementarityPair& pair) const {
  const double eps = primal_feastol;
  const HighsInt col = pair.first;
  const double bv = pair.bound_val;
  if (colDeleted[col]) {
    // removed at a fix value strictly away from the reference bound: the
    // residual is committed positive, so the dual partner must be zero
    auto it = complColFixValue.find(col);
    if (it == complColFixValue.end()) return false;
    return pair.at_upper ? it->second < bv - eps : it->second > bv + eps;
  }
  // live: the committed hard bounds keep the column strictly away from the
  // reference bound
  return pair.at_upper ? model->col_upper_[col] < bv - eps
                       : model->col_lower_[col] > bv + eps;
}

HPresolve::Result HPresolve::releaseResolvedComplementarityPairs() {
  // A complementarity pair is resolved once one side is pinned at zero: the
  // product condition then holds for every feasible point, branching on the
  // pair is unnecessary, and -- crucially -- the surviving side no longer
  // needs member protection.  Releasing it re-opens substitution,
  // aggregation, parallel-column detection and implied-bound recording for
  // that column/row, so the generic reductions can cascade (the
  // complementarity analogue of eliminating a redundant SOS1 constraint).
  //
  // Before dropping, commit the forced side of half-decided pairs: a side
  // bounded away from zero by a *committed hard* bound (or removed at a
  // strictly positive fix value) forces the partner to zero.  Soft/implied
  // bounds must not trigger this (see the Phase-2 note above): they are not
  // committed statements about the feasible set.
  for (const auto& pair : model->bilevel_.pairs) {
    const HighsInt s_col = pair.first, lam_col = pair.second;
    // s side measured as its residual from the pair's reference bound; the
    // dual side stays a plain value-at-zero test.
    const bool sPos = complPrimalSidePositive(pair);
    const bool lamPos = complSidePositive(lam_col);
    if (sPos && lamPos) return Result::kPrimalInfeasible;
    if (sPos && !colDeleted[lam_col] && !complSideFixedAtZero(lam_col)) {
      HPRESOLVE_CHECKED_CALL(changeColUpper(lam_col, 0.0));
    } else if (lamPos && !colDeleted[s_col] &&
               !complPrimalSideResolved(pair)) {
      // the primal side must sit AT its reference bound; bounds crossing is
      // caught by checkColBounds inside changeColUpper/Lower
      HPRESOLVE_CHECKED_CALL(pair.at_upper
                                 ? changeColLower(s_col, pair.bound_val)
                                 : changeColUpper(s_col, pair.bound_val));
    }
  }

  // Row pairs: a dual bounded away from zero pins the row active at the
  // pair's reference side (the sound, hard-bound version of the disabled
  // Phase 2) -- the residual is then identically zero and the pair is
  // resolved.
  for (const auto& pair : model->bilevel_.row_pairs) {
    const HighsInt row = pair.first;
    if (rowDeleted[row]) continue;
    if (!complSidePositive(pair.second)) continue;
    // The reference bound is the live bound on the pair's side (see the
    // fixpoint pass); pin the opposite side to it.  Finiteness is validation
    // only -- affine-consistent rewrites preserve it.
    const double bv = pair.at_upper ? model->row_upper_[row]
                                    : model->row_lower_[row];
    if (bv <= -kHighsInf || bv >= kHighsInf) continue;
    // Already pinned at THIS pair's side: nothing to do (the per-pair form
    // of the historic isEquation skip; see the fixpoint pass).
    if (pair.at_upper ? model->row_lower_[row] >= bv - primal_feastol
                      : model->row_upper_[row] <= bv + primal_feastol)
      continue;
    if (pair.at_upper)
      model->row_lower_[row] = bv;
    else
      model->row_upper_[row] = bv;
    // equality now: drop the inequality's dual sign claim (see the fixpoint
    // pass -- freeing both sides is always sound)
    changeRowDualLower(row, -kHighsInf);
    changeRowDualUpper(row, kHighsInf);
    markChangedRow(row);
    // a newly created equation must enter the equation set (reinsertEquation
    // only handles rows that are already in it)
    if (eqiters[row] == equations.end())
      eqiters[row] = equations.emplace(rowsize[row], row).first;
  }

  dropResolvedComplementarityPairs();

  return Result::kOk;
}

void HPresolve::dropResolvedComplementarityPairs() {
  bool anyReleased = false;

  auto& pairs = model->bilevel_.pairs;
  for (size_t k = 0; k < pairs.size();) {
    // s side resolved when pinned AT the pair's reference bound (residual
    // zero); dual side when pinned at zero.  The swap-erase copies the whole
    // struct, so at_upper/bound_val ride along.
    if (complPrimalSideResolved(pairs[k]) ||
        complSideFixedAtZero(pairs[k].second)) {
      pairs[k] = pairs.back();
      pairs.pop_back();
      anyReleased = true;
    } else {
      ++k;
    }
  }

  auto& rowPairs = model->bilevel_.row_pairs;
  for (size_t k = 0; k < rowPairs.size();) {
    const HighsInt row = rowPairs[k].first;
    const HighsInt lam = rowPairs[k].second;
    // Resolved when the dual is pinned at zero, when the row is pinned to
    // equality AT this pair's reference bound (residual identically zero, so
    // the pair holds for ANY dual value -- with one pair per row side every
    // pin in the current pipeline lands at the pair's own side, so the plain
    // isEquation test is that per-pair test; a ranged row's other-side pin
    // is unreachable until two-pair rows exist, see the struct docs), or
    // when the row was removed -- rowPresolve only allows that once the dual
    // is pinned, so a removal that is neither of the first two is the one
    // case that would actually relax the model.
    //
    // The three reasons are distinguished HERE because this is the only place
    // that can tell them apart: removeRow leaves row_lower_/row_upper_ intact,
    // so isEquation still reads the bounds the row had when it was removed;
    // once presolve has finished that information is unrecoverable.
    // (post-hoc-check false-alarm history: docs/internal/misc.md)
    const bool dual_pinned = complSideFixedAtZero(lam);
    // Residual zero means the row is pinned active AT THIS PAIR'S reference
    // side: its far bound has reached the pair's side bound.  For a
    // one-sided row that is exactly isEquation(row) (the historic test); a
    // ranged row pinned at its OTHER side keeps a positive residual here and
    // must NOT be released.  removeRow leaves the bounds readable, so this
    // still evaluates correctly for a removed row.
    const double bv = rowPairs[k].at_upper ? model->row_upper_[row]
                                           : model->row_lower_[row];
    const bool residual_zero =
        bv > -kHighsInf && bv < kHighsInf &&
        (rowPairs[k].at_upper
             ? model->row_lower_[row] >= bv - primal_feastol
             : model->row_upper_[row] <= bv + primal_feastol);
    const bool removed = rowDeleted[row];
    // For a removed row the verdict was recorded at deletion time (2 = the
    // row was still slack with an unpinned dual); anything else is sound.
    const bool removed_unresolved =
        removed && row < (HighsInt)complRowDeletedResolved.size() &&
        complRowDeletedResolved[row] == 2;
    if (dual_pinned || residual_zero || removed) {
      if (removed_unresolved)
        // kError, not kWarning: this is the one release reason that actually
        // relaxes the model, i.e. the solver may go on to report a wrong
        // optimum as "Optimal".  kWarning is routinely filtered in batch
        // runs, which is exactly where a silent wrong answer does the most
        // damage.  The status is deliberately NOT turned into
        // kPrimalInfeasible: the model is RELAXED, not infeasible, so that
        // verdict would be wrong too -- and MEASURED over the 434 curated
        // instances this branch never fires (841291 row-pair releases, 330
        // of them by row removal, verdict 2 exactly 0 times), so changing
        // control flow here would be a change to a path no measurement can
        // exercise.  The diagnostic is the shippable half.
        highsLogUser(options->log_options, HighsLogType::kError,
                     "complementarity row pair (row %d, dual col %d) released "
                     "because the row was removed while its residual could "
                     "still be positive and its dual is not pinned at zero; "
                     "model may be relaxed\n",
                     (int)row, (int)lam);
      rowPairs[k] = rowPairs.back();
      rowPairs.pop_back();
      anyReleased = true;
    } else {
      ++k;
    }
  }

  if (!anyReleased) return;

  // Rebuild the member flags from the surviving pairs and queue every
  // released column/row (and the rows it appears in) for another pass of the
  // generic reductions, which may now act on it.
  complC5InvalidateMemo();
  std::vector<uint8_t> oldColMember = colComplMember;
  std::vector<uint8_t> oldRowMember = rowComplMember;

  std::fill(colComplMember.begin(), colComplMember.end(), uint8_t{0});
  if (!colBoundPairPrimal.empty())
    std::fill(colBoundPairPrimal.begin(), colBoundPairPrimal.end(),
              uint8_t{0});
  std::fill(rowComplMember.begin(), rowComplMember.end(), uint8_t{0});
  std::fill(rowComplDual.begin(), rowComplDual.end(), HighsInt{-1});

  for (const auto& pair : pairs) {
    colComplMember[pair.first] = 1;
    colComplMember[pair.second] = 1;
    if ((pair.at_upper || pair.bound_val != 0.0) &&
        pair.first < (HighsInt)colBoundPairPrimal.size())
      colBoundPairPrimal[pair.first] = 1;
  }
  for (const auto& pair : rowPairs) {
    rowComplMember[pair.first] = 1;
    rowComplDual[pair.first] = pair.second;
    colComplMember[pair.second] = 1;
  }

  for (HighsInt col = 0; col < HighsInt(oldColMember.size()); ++col) {
    if (!oldColMember[col] || colComplMember[col]) continue;
    complColFixValue.erase(col);
    if (colDeleted[col]) continue;
    markChangedCol(col);
    for (const HighsSliceNonzero& nonzero : getColumnVector(col))
      markChangedRow(nonzero.index());
  }
  for (HighsInt row = 0; row < HighsInt(oldRowMember.size()); ++row) {
    if (oldRowMember[row] && !rowComplMember[row] && !rowDeleted[row])
      markChangedRow(row);
  }
}

HPresolve::Result HPresolve::complementarityProbing(HighsInt& numCommits) {
  ComplTimeScope setupScope(complTiming.probeSetupT);
  numCommits = 0;
  const double eps = primal_feastol;
  // Pair-safe guard.  commitIntersection below may pin a complementarity
  // MEMBER at zero.  That RESOLVES the pair: releaseResolvedComplementarityPairs
  // drops it, both members lose colComplMember protection, and the generic
  // reductions then substitute away the KKT rows they live in.  The deduction
  // itself is sound (union of the two probe branches) but resolving pairs
  // this way can be catastrophic for the search; declining a valid tightening
  // is always sound, so the guard is safe by construction.
  //
  // The guard is mechanism-based and round-independent: decline a zero pin
  // on a member whose CURRENT upper bound is already FINITE -- what hurts is
  // not the pin's strength but that ub=0 KILLS the pair (never branched on,
  // never yields a complementarity cut again).  A member still carrying +inf
  // is exempt: pinning it is a genuine strengthening.  Declining always
  // costs weish10 2.4x the nodes (OR30/weish10 measurements and the history
  // of the rejected modes: docs/presolve_paper_analysis.md).
  HighsInt numPairSafeSkips = 0;
  // Resolving-pin levels per member column, for the pair-safe guard below:
  // committing col_upper down to ubPinLevel[c] (dual members and lower-side
  // s members -- level 0 for every historic pair) or col_lower up to
  // lbPinLevel[c] (upper-side s members) RESOLVES a pair, which is exactly
  // what pair-safe mode declines.  The lb direction had no guard before
  // because no pair could be resolved by raising a lower bound.
  // emplace is first-wins: a column serving as the dual of one pair AND the
  // nonzero-bound primal of another would keep only one level.  KKT models
  // cannot produce that (primal and dual index ranges are disjoint), and the
  // guard is a productivity heuristic, not a soundness gate.
  std::unordered_map<HighsInt, double> ubPinLevel;
  std::unordered_map<HighsInt, double> lbPinLevel;
  for (const auto& pr : model->bilevel_.pairs) {
    ubPinLevel.emplace(pr.second, 0.0);
    if (pr.at_upper)
      lbPinLevel.emplace(pr.first, pr.bound_val);
    else
      ubPinLevel.emplace(pr.first, pr.bound_val);
  }
  for (const auto& rp : model->bilevel_.row_pairs)
    ubPinLevel.emplace(rp.second, 0.0);
  setupScope.stop();
  const double timeStart = complTimingEnabled ? complTiming.now() : 0.0;
  struct TimeGuard {
    double start;
    ~TimeGuard() {
      if (complTimingEnabled)
        complTiming.probing += complTiming.now() - start;
    }
  } timeGuard{timeStart};

  // Infeasibility margin: a probe declared infeasible commits the opposite
  // side permanently, so require a clear violation (10x feastol, scaled).
  auto violated = [&](double excess, double bound) {
    return excess > 10.0 * eps * (1.0 + std::fabs(bound));
  };

  // Temporary bound overlay, epoch-stamped so consecutive probes reuse the
  // scratch vectors without clearing them.
  std::vector<double> probeLb(model->num_col_);
  std::vector<double> probeUb(model->num_col_);
  std::vector<HighsInt> probeEpoch(model->num_col_, -1);
  std::vector<HighsInt> touched;  // columns with overlay bounds, this probe
  HighsInt epoch = -1;

  auto colLb = [&](HighsInt c) {
    return probeEpoch[c] == epoch ? probeLb[c] : model->col_lower_[c];
  };
  auto colUb = [&](HighsInt c) {
    return probeEpoch[c] == epoch ? probeUb[c] : model->col_upper_[c];
  };

  // Global work budget over the whole pass (nonzeros visited); each probe
  // stops when exhausted -- a truncated probe is still valid, just weaker.
  // The per-probe cap keeps one cascading probe from eating the whole budget
  // so that every pair gets its share; the row-size cap keeps dense rows
  // (whose residual bounds are loose and rarely deduce anything) out of the
  // propagation queue.
  int64_t nzBudget = std::max(int64_t{1000000}, 20 * (int64_t)numNonzeros());
  const int64_t kProbeNzCap = 50000;
  const HighsInt kProbeMaxRowSize = 500;
  int64_t probeBudget = 0;
  // Unproductive-abort: if a quarter of the budget is gone without a single
  // commit, the instance's structure does not support probing -- stop.
  const int64_t nzBudgetStart = nzBudget;
  auto unproductive = [&]() {
    return numCommits == 0 && nzBudgetStart - nzBudget > nzBudgetStart / 4;
  };

  std::vector<HighsInt> queue;
  std::vector<uint8_t> inQueue(model->num_row_, 0);

  // --- pair-rule candidate index -------------------------------------------
  // The pair rules below can only FIRE for a pair whose s or lambda column
  // carries a probe overlay, or that already fires off the COMMITTED bounds
  // (their triggers `sPos`/`lamPos` read nothing else).  Re-scanning the
  // whole pair vector on every propagation sweep of every probe is
  // O(#probes * #sweeps * #pairs) and dominated presolve on pair-dense KKT
  // models (supportcase19_0_100: 36.9s of a 43.2s presolve).  The candidate
  // set below reproduces exactly the same evaluations, in exactly the same
  // ascending-pair-index order within a sweep -- including the original
  // single-pass semantics that a pair whose column is overlaid by an
  // EARLIER pair of the same sweep is only re-examined if its index is
  // still ahead (the heap only accepts indices > the current position).
  // Same idea as HighsDomain::complAdj_ at node level.
  const std::vector<HighsLp::HighsComplementarityPair>& cpairs =
      model->bilevel_.pairs;
  std::vector<HighsInt> pairAdjStart(model->num_col_ + 1, 0);
  std::vector<HighsInt> pairAdj;
  {
    // Range-guarded like okSetupPresolveDataStructures' member-flag loops:
    // pairAdjStart is a DENSE array indexed by raw pair column indices, so an out-of-range
    // index would be a silent heap write (the probing code this replaced
    // never indexed by column at all).  A pair with an invalid column
    // simply gets no adjacency entry -- it can then only be visited via
    // staticPairs, which is what the pre-change full scan did for it too.
    const HighsInt nCol = model->num_col_;
    auto validCol = [nCol](HighsInt c) { return c >= 0 && c < nCol; };
    for (const auto& pr : cpairs) {
      if (validCol(pr.first)) ++pairAdjStart[pr.first];
      if (validCol(pr.second)) ++pairAdjStart[pr.second];
    }
    HighsInt sum = 0;
    for (HighsInt c = 0; c <= model->num_col_; ++c) {
      const HighsInt cnt = pairAdjStart[c];
      pairAdjStart[c] = sum;
      sum += cnt;
    }
    pairAdj.resize(sum);
    std::vector<HighsInt> fill(pairAdjStart.begin(), pairAdjStart.end() - 1);
    for (size_t k = 0; k < cpairs.size(); ++k) {
      if (validCol(cpairs[k].first))
        pairAdj[fill[cpairs[k].first]++] = (HighsInt)k;
      if (validCol(cpairs[k].second))
        pairAdj[fill[cpairs[k].second]++] = (HighsInt)k;
    }
  }
  // Pairs that fire off the committed bounds alone (no overlay needed), i.e.
  // the ones a full ascending scan would evaluate even with an empty overlay.
  //
  // Maintained INCREMENTALLY.  The membership test below reads only
  // col_lower_/col_upper_ of the pair's own two columns, and inside this
  // function the only writers of committed column bounds are changeColUpper/
  // changeColLower (neither cascades to another column: they update implied
  // ROW bounds and mark rows changed, nothing else) called from
  // commitIntersection and probePairAndCommit.  So a pair's membership can
  // only change when one of its two columns is committed, and the column ->
  // pairs adjacency above turns the rebuild into work proportional to the
  // committed columns instead of a full pass over every pair.  The full pass
  // was O(#commits x #pairs) and dominated presolve on pair-dense models with
  // an EMPTY static set (neos-787933_50_50: 16,058 rebuilds x 232,848 pairs =
  // 3.74e9 evaluations = 6.0s of a 6.4s probing pass, |staticPairs| == 0
  // throughout).
  //
  // The set is additionally filtered to pairs whose rule can still DO
  // something.  applyPairRules acts only under `sPos && colUb(lam) > eps` or
  // `lamPos && !sResolved`, and the probe overlay is always contained in the
  // committed bounds, so a pair failing both action guards on the committed
  // bounds fails them under every overlay too -- evaluating it is a no-op in
  // every sweep of every probe.  Pairs already resolved by an earlier commit
  // of this very pass are exactly that case, and re-pushing them into every
  // sweep was the other O(#probes x #pairs) leftover (nexp-150-20-8-5_50_50:
  // 149.6M of 149.7M pair-rule calls came from 10,832 static pairs re-pushed
  // across 31,422 sweeps = 6.7s of a 7.0s probing pass).
  // `sPos && lamPos` (a committed-bound infeasibility) is kept unconditionally.
  std::vector<HighsInt> staticPairs;
  std::vector<uint8_t> inStatic(cpairs.size(), 0);
  std::vector<HighsInt> dirtyCols;
  std::vector<uint8_t> dirtyColFlag(model->num_col_, 0);
  bool staticInitialised = false;
  // Record a committed bound change so the next refresh revisits this
  // column's pairs.  Must be called for EVERY changeCol{Upper,Lower} in this
  // function.
  auto markProbeDirty = [&](HighsInt c) {
    if (c < 0 || c >= model->num_col_ || dirtyColFlag[c]) return;
    dirtyColFlag[c] = 1;
    dirtyCols.push_back(c);
  };
  auto staticQualifies = [&](HighsInt k) {
    const auto& pr = cpairs[k];
    const double bv = pr.bound_val;
    const bool sPos = (pr.at_upper ? bv - model->col_upper_[pr.first]
                                   : model->col_lower_[pr.first] - bv) > eps;
    const bool lamPos = model->col_lower_[pr.second] > eps;
    if (!sPos && !lamPos) return false;
    if (sPos && lamPos) return true;  // committed-bound infeasibility
    if (sPos) return model->col_upper_[pr.second] > eps;
    // lamPos: the s side must not already sit at the pair's reference bound
    return !(pr.at_upper ? model->col_lower_[pr.first] >= bv - eps
                         : model->col_upper_[pr.first] <= bv + eps);
  };
  auto refreshStaticPairs = [&]() {
    ComplTimeScope reb(complTiming.probeRebuildT);
    ++complTiming.probeRebuilds;
    if (!staticInitialised) {
      staticInitialised = true;
      complTiming.probeRebuildScans += (int64_t)cpairs.size();
      for (size_t k = 0; k < cpairs.size(); ++k) {
        if (!staticQualifies((HighsInt)k)) continue;
        inStatic[k] = 1;
        staticPairs.push_back((HighsInt)k);
      }
    } else {
      bool dropped = false;
      for (HighsInt c : dirtyCols) {
        for (HighsInt i = pairAdjStart[c]; i != pairAdjStart[c + 1]; ++i) {
          const HighsInt k = pairAdj[i];
          ++complTiming.probeRebuildScans;
          const bool q = staticQualifies(k);
          if (q && !inStatic[k]) {
            inStatic[k] = 1;
            staticPairs.push_back(k);
          } else if (!q && inStatic[k]) {
            inStatic[k] = 0;
            dropped = true;
          }
        }
      }
      if (dropped)
        staticPairs.erase(
            std::remove_if(staticPairs.begin(), staticPairs.end(),
                           [&](HighsInt k) { return !inStatic[k]; }),
            staticPairs.end());
    }
    // Clear the flags on BOTH paths: the initial full scan also consumes
    // dirtyCols, and leaving a flag set would make markProbeDirty a permanent
    // no-op for that column, silently freezing its pairs' membership.
    for (HighsInt c : dirtyCols) dirtyColFlag[c] = 0;
    dirtyCols.clear();
    complTiming.probeStaticSize = (int64_t)staticPairs.size();
  };
  // Per-sweep "already evaluated" stamps and the ascending-order work heap.
  std::vector<HighsInt> pairSweepStamp(cpairs.size(), -1);
  HighsInt pairSweep = -1;
  std::vector<HighsInt> pairHeap;  // min-heap over pair indices

  // Propagate one assumption.  seedCol/seedUb impose ub(seedCol) = seedUb;
  // pinnedRow >= 0 additionally pins that row to [pinnedVal, pinnedVal].
  // Returns false if the assumption is provably infeasible.
  // seedLb/seedUb: the assumed overlay interval of seedCol.  Fixing at zero
  // (the historic single sides) is (col_lower, 0); pinning an upper-side
  // pair member AT its reference bound is (bound_val, col_upper) -- a raised
  // LOWER bound, which the old seedUb-only shape could not express.
  auto probe = [&](HighsInt seedCol, double seedLb, double seedUb,
                   HighsInt pinnedRow, double pinnedVal) -> bool {
    ++complTiming.probes;
    // committed bounds only move between probes (commitIntersection and the
    // two single-side commits, each of which marks the columns it moved)
    if (!staticInitialised || !dirtyCols.empty()) refreshStaticPairs();
    ++epoch;
    touched.clear();
    // Reset only the residual inQueue flags: every popped row clears its own
    // flag, so the set rows are exactly those still sitting in `queue` from
    // the previous probe's exit (unpopped tail / pair-rule enqueues).
    // Sweeping the queue (idempotent on already-popped entries) replaces the
    // O(num_row) full fill.
    for (HighsInt r : queue) inQueue[r] = 0;
    queue.clear();
    probeBudget = std::min(nzBudget, kProbeNzCap);

    auto setOverlay = [&](HighsInt c, double lb, double ub) {
      if (probeEpoch[c] != epoch) {
        probeEpoch[c] = epoch;
        touched.push_back(c);
      }
      probeLb[c] = lb;
      probeUb[c] = ub;
    };
    auto enqueueRowsOfCol = [&](HighsInt c) {
      for (HighsInt pos = colhead[c]; pos != -1; pos = Anext[pos]) {
        const HighsInt row = Arow[pos];
        if (rowDeleted[row] || inQueue[row]) continue;
        if (rowsize[row] > kProbeMaxRowSize) continue;
        inQueue[row] = 1;
        queue.push_back(row);
      }
    };

    if (seedCol >= 0) {
      if (seedLb > seedUb + eps ||
          model->col_lower_[seedCol] > seedUb + eps ||
          model->col_upper_[seedCol] < seedLb - eps)
        return false;
      setOverlay(seedCol, std::max(seedLb, model->col_lower_[seedCol]),
                 std::min(seedUb, model->col_upper_[seedCol]));
      enqueueRowsOfCol(seedCol);
    }
    if (pinnedRow >= 0 && !inQueue[pinnedRow]) {
      inQueue[pinnedRow] = 1;
      queue.push_back(pinnedRow);
    }

    // Propagation: row sweeps interleaved with complementarity-pair rules
    // (a side provably positive under the assumption forces its partner to
    // zero under the assumption) -- the pair rules are where implications
    // between different pairs come from.
    bool pairRulesPending = true;
    while (pairRulesPending && probeBudget > 0) {
      ++complTiming.probeSweeps;
      ComplTimeScope rowScope(complTiming.probeRowT);
      for (size_t qi = 0; qi < queue.size() && probeBudget > 0; ++qi) {
        const HighsInt row = queue[qi];
        ++complTiming.probeRowPops;
        inQueue[row] = 0;
        const double rl =
            row == pinnedRow ? pinnedVal : model->row_lower_[row];
        const double ru =
            row == pinnedRow ? pinnedVal : model->row_upper_[row];
        if (rl == -kHighsInf && ru == kHighsInf) continue;

        nzBudget -= rowsize[row];
        probeBudget -= rowsize[row];

        // activity bounds under the overlay, with infinity counting
        HighsCDouble minAct = 0.0, maxAct = 0.0;
        HighsInt numInfMin = 0, numInfMax = 0;
        for (const HighsSliceNonzero& nz : getRowVector(row)) {
          const double l = colLb(nz.index());
          const double u = colUb(nz.index());
          const double a = nz.value();
          const double cmin = a > 0 ? a * l : a * u;
          const double cmax = a > 0 ? a * u : a * l;
          if (cmin == -kHighsInf)
            ++numInfMin;
          else
            minAct += cmin;
          if (cmax == kHighsInf)
            ++numInfMax;
          else
            maxAct += cmax;
        }

        if (numInfMin == 0 && ru != kHighsInf &&
            violated(double(minAct) - ru, ru))
          return false;
        if (numInfMax == 0 && rl != -kHighsInf &&
            violated(rl - double(maxAct), rl))
          return false;

        // column deductions from the row residuals
        if (numInfMin > 1 && numInfMax > 1) continue;
        for (const HighsSliceNonzero& nz : getRowVector(row)) {
          const HighsInt c = nz.index();
          const double a = nz.value();
          const double l = colLb(c);
          const double u = colUb(c);
          const double cmin = a > 0 ? a * l : a * u;
          const double cmax = a > 0 ? a * u : a * l;

          // residual min/max activity of the row without column c
          double resMin, resMax;
          if (numInfMin == 0)
            resMin = double(minAct - cmin);
          else if (numInfMin == 1 && cmin == -kHighsInf)
            resMin = double(minAct);
          else
            resMin = -kHighsInf;
          if (numInfMax == 0)
            resMax = double(maxAct - cmax);
          else if (numInfMax == 1 && cmax == kHighsInf)
            resMax = double(maxAct);
          else
            resMax = kHighsInf;

          double newLb = -kHighsInf, newUb = kHighsInf;
          if (a > 0) {
            if (ru != kHighsInf && resMin != -kHighsInf)
              newUb = (ru - resMin) / a;
            if (rl != -kHighsInf && resMax != kHighsInf)
              newLb = (rl - resMax) / a;
          } else {
            if (ru != kHighsInf && resMin != -kHighsInf)
              newLb = (ru - resMin) / a;
            if (rl != -kHighsInf && resMax != kHighsInf)
              newUb = (rl - resMax) / a;
          }

          // require a meaningful improvement before iterating (a strict
          // threshold: sub-percent tightenings cascade through dense blocks
          // at real cost and buy nothing downstream)
          bool improved = false;
          double lb2 = l, ub2 = u;
          if (newUb < ub2 - std::max(1000.0 * eps, 1e-2 * std::fabs(ub2)) ||
              (ub2 == kHighsInf && newUb != kHighsInf)) {
            ub2 = newUb;
            improved = true;
          }
          if (newLb > lb2 + std::max(1000.0 * eps, 1e-2 * std::fabs(lb2)) ||
              (lb2 == -kHighsInf && newLb != -kHighsInf)) {
            lb2 = newLb;
            improved = true;
          }
          if (!improved) continue;
          if (violated(lb2 - ub2, ub2)) return false;
          setOverlay(c, lb2, ub2);
          enqueueRowsOfCol(c);
        }
      }
      // Reset the residual inQueue flags (the unpopped tail left on budget
      // exhaustion; popped rows already cleared their own flag) instead of
      // the O(num_row) full fill.
      for (HighsInt r : queue) inQueue[r] = 0;
      queue.clear();

      // complementarity-pair rules under the overlay.  The s side is
      // measured as its residual from the pair's reference bound (see
      // HighsComplementarityPair); for the historic lower-side bv == 0
      // pairs both directions reduce to the old symmetric value rule.
      rowScope.stop();
      ComplTimeScope pairScope(complTiming.probePairT);
      pairRulesPending = false;
      auto applyPairRules = [&](const HighsLp::HighsComplementarityPair& pr) {
        ++complTiming.probePairRuleCalls;
        const HighsInt s = pr.first, lam = pr.second;
        if (colDeleted[s] || colDeleted[lam]) return true;
        const double bv = pr.bound_val;
        // residual lower bound under the overlay
        const bool sPos =
            (pr.at_upper ? bv - colUb(s) : colLb(s) - bv) > eps;
        const bool lamPos = colLb(lam) > eps;
        if (sPos && lamPos) return false;  // both positive: infeasible
        // residual provably positive -> lam = 0 under the assumption
        if (sPos && colUb(lam) > eps) {
          setOverlay(lam, colLb(lam), 0.0);
          enqueueRowsOfCol(lam);
          pairRulesPending = true;
        }
        // lam provably positive -> s pinned AT its reference bound
        const bool sResolved = pr.at_upper ? colLb(s) >= bv - eps
                                           : colUb(s) <= bv + eps;
        if (lamPos && !sResolved) {
          if (pr.at_upper)
            setOverlay(s, bv, colUb(s));
          else
            setOverlay(s, colLb(s), bv);
          enqueueRowsOfCol(s);
          pairRulesPending = true;
        }
        return true;
      };
      // Candidate-restricted ascending pass (see the pair-rule candidate
      // index above): seed the heap with the committed-bound firing set and
      // the pairs of every column overlaid so far, then feed it the pairs of
      // columns this sweep newly overlays -- but only those still AHEAD of
      // the cursor, which is exactly what the full ascending scan would have
      // reached.
      ++pairSweep;
      pairHeap.clear();
      auto pushPair = [&](HighsInt p) {
        if (pairSweepStamp[p] == pairSweep) return;
        pairSweepStamp[p] = pairSweep;
        pairHeap.push_back(p);
        std::push_heap(pairHeap.begin(), pairHeap.end(),
                       std::greater<HighsInt>());
      };
      auto pushColPairs = [&](HighsInt c, HighsInt after) {
        for (HighsInt i = pairAdjStart[c]; i != pairAdjStart[c + 1]; ++i)
          if (pairAdj[i] > after) pushPair(pairAdj[i]);
      };
      complTiming.probeStaticPushes += (int64_t)staticPairs.size();
      for (HighsInt p : staticPairs) pushPair(p);
      size_t touchedSeen = touched.size();
      for (size_t ti = 0; ti < touchedSeen; ++ti)
        pushColPairs(touched[ti], HighsInt{-1});
      while (!pairHeap.empty()) {
        std::pop_heap(pairHeap.begin(), pairHeap.end(),
                      std::greater<HighsInt>());
        const HighsInt p = pairHeap.back();
        pairHeap.pop_back();
        if (!applyPairRules(cpairs[p])) return false;
        // columns newly overlaid by this pair enter the same sweep, but only
        // with their pairs that the ascending scan has not passed yet
        for (; touchedSeen < touched.size(); ++touchedSeen)
          pushColPairs(touched[touchedSeen], p);
      }
      // row pairs: only the "row cannot bind -> dual zero" direction is
      // cheap to evaluate here; skip it (the main fixpoint pass covers it).
    }
    return true;
  };

  // Save the overlay of a finished probe so it can be intersected with the
  // other side's probe.
  std::vector<std::pair<HighsInt, std::pair<double, double>>> sideBounds;
  auto snapshotOverlay = [&]() {
    sideBounds.clear();
    sideBounds.reserve(touched.size());
    for (HighsInt c : touched)
      sideBounds.push_back({c, {probeLb[c], probeUb[c]}});
  };

  // Commit every bound that holds under both assumptions: the union of the
  // two branch feasible sets contains all complementarity-feasible points.
  auto commitIntersection = [&]() -> Result {
    for (const auto& side_entry : sideBounds) {
      const HighsInt c = side_entry.first;
      const auto& bA = side_entry.second;
      if (probeEpoch[c] != epoch) continue;  // not tightened on side B
      if (colDeleted[c]) continue;
      const double newUb = std::max(bA.second, probeUb[c]);
      const double newLb = std::min(bA.first, probeLb[c]);
      const double oldUb = model->col_upper_[c];
      const double oldLb = model->col_lower_[c];
      if (newUb < oldUb - std::max(1000.0 * eps, 1e-3 * std::fabs(oldUb)) ||
          (oldUb == kHighsInf && newUb != kHighsInf)) {
        // Pair-safe guard: skip a bound that would resolve a pair by pinning
        // a member at its resolving level -- 0 for duals and lower-side
        // members with bound_val 0, the reference bound in general (see the
        // note at the top of this function).
        auto pin = ubPinLevel.find(c);
        if (oldUb != kHighsInf &&
            pin != ubPinLevel.end() && newUb <= pin->second + eps &&
            model->col_lower_[c] >= pin->second - eps) {
          ++numPairSafeSkips;
          continue;  // historic flow: a declined pin skips the whole column
        }
        HPRESOLVE_CHECKED_CALL(changeColUpper(c, newUb));
        markProbeDirty(c);
        ++numCommits;
      }
      if (newLb > oldLb + std::max(1000.0 * eps, 1e-3 * std::fabs(oldLb)) ||
          (oldLb == -kHighsInf && newLb != -kHighsInf)) {
        // Mirror guard for the lb direction: raising an upper-side member's
        // lower bound onto its reference bound resolves that pair the same
        // way (unreachable before bound-aware pairs existed).
        auto pin = lbPinLevel.find(c);
        if (oldLb != -kHighsInf &&
            pin != lbPinLevel.end() && newLb >= pin->second - eps &&
            model->col_upper_[c] <= pin->second + eps) {
          ++numPairSafeSkips;
          continue;
        }
        HPRESOLVE_CHECKED_CALL(changeColLower(c, newLb));
        markProbeDirty(c);
        ++numCommits;
      }
    }
    return Result::kOk;
  };

  // Productivity budget: track a fruitless streak (probed pairs since the
  // last commit) and stop once it exceeds a generous cap.  Truncating probing
  // is always sound -- it only forgoes optional tightenings -- and productive
  // instances reset the streak on every commit, so they are never truncated.
  // (rationale + measurements: docs/internal/misc.md)
  constexpr int64_t kMaxFruitlessPairs = 2000;

  // Shared two-sided probe skeleton of the column-pair and row-pair loops
  // below.  Side A (dual = 0) and the side-B-infeasible commit are identical
  // for both pair kinds; the side-B assumption (probeSideB) and the
  // side-A-infeasible commit (commitSideA) are supplied by the caller.
  auto probePairAndCommit =
      [&](HighsInt lam_col, const std::function<bool()>& probeSideB,
          const std::function<Result()>& commitSideA) -> Result {
    // side A: dual = 0
    const bool feasA =
        probe(lam_col, model->col_lower_[lam_col], 0.0, -1, 0.0);
    if (feasA) snapshotOverlay();
    // side B: the pair's own reference-side assumption
    const bool feasB = probeSideB();

    if (!feasA && !feasB) return Result::kPrimalInfeasible;
    if (!feasA) {
      HPRESOLVE_CHECKED_CALL(commitSideA());
      ++numCommits;
    } else if (!feasB) {
      HPRESOLVE_CHECKED_CALL(changeColUpper(lam_col, 0.0));
      markProbeDirty(lam_col);
      ++numCommits;
    } else {
      HPRESOLVE_CHECKED_CALL(commitIntersection());
    }
    return Result::kOk;
  };

  // ---- column pairs ----
  int64_t fruitlessPairs = 0;
  for (size_t k = 0; k < model->bilevel_.pairs.size(); ++k) {
    if (nzBudget <= 0 || unproductive()) break;
    const auto& cpair = model->bilevel_.pairs[k];
    const HighsInt s_col = cpair.first;
    const HighsInt lam_col = cpair.second;
    if (colDeleted[s_col] || colDeleted[lam_col]) continue;
    if (complPrimalSideResolved(cpair) || complSideFixedAtZero(lam_col))
      continue;
    const HighsInt commitsBefore = numCommits;
    // The s-side assumption pins the column AT the pair's reference bound:
    // (bv, col_upper) for an upper-side pair, (col_lower, bv) otherwise --
    // the historic (col_lower, 0) for bound_val == 0.
    const double bv = cpair.bound_val;
    const double sPinLb = cpair.at_upper ? bv : model->col_lower_[s_col];
    const double sPinUb = cpair.at_upper ? model->col_upper_[s_col] : bv;

    HPRESOLVE_CHECKED_CALL(probePairAndCommit(
        lam_col,
        // side B: s side pinned at its reference bound
        [&]() { return probe(s_col, sPinLb, sPinUb, -1, 0.0); },
        // side A infeasible: the s side must sit at its reference bound
        [&]() {
          markProbeDirty(s_col);
          return cpair.at_upper ? changeColLower(s_col, bv)
                                : changeColUpper(s_col, bv);
        }));
    if (numCommits > commitsBefore)
      fruitlessPairs = 0;
    else if (++fruitlessPairs > kMaxFruitlessPairs)
      break;
  }

  // ---- row pairs ----
  fruitlessPairs = 0;
  for (size_t k = 0; k < model->bilevel_.row_pairs.size(); ++k) {
    if (nzBudget <= 0 || unproductive()) break;
    const auto& rpair = model->bilevel_.row_pairs[k];
    const HighsInt row = rpair.first;
    const HighsInt lam_col = rpair.second;
    if (rowDeleted[row] || colDeleted[lam_col]) continue;
    if (complSideFixedAtZero(lam_col)) continue;
    const HighsInt commitsBefore = numCommits;

    // The active side to probe is the pair's own reference side; its bound
    // is read live (see the fixpoint pass).  Finiteness is validation only.
    const double pinnedVal = rpair.at_upper ? model->row_upper_[row]
                                            : model->row_lower_[row];
    if (pinnedVal <= -kHighsInf || pinnedVal >= kHighsInf) continue;
    // Already pinned at this pair's side: resolved, nothing to probe (the
    // per-pair form of the historic isEquation skip).
    if (rpair.at_upper ? model->row_lower_[row] >= pinnedVal - eps
                       : model->row_upper_[row] <= pinnedVal + eps)
      continue;

    HPRESOLVE_CHECKED_CALL(probePairAndCommit(
        lam_col,
        // side B: row active
        [&]() { return probe(-1, 0.0, 0.0, row, pinnedVal); },
        // side A infeasible: the dual cannot vanish, so the row must bind at
        // the pair's side
        [&]() {
          pinRowActive(row, pinnedVal, rpair.at_upper);
          return Result::kOk;
        }));
    if (numCommits > commitsBefore)
      fruitlessPairs = 0;
    else if (++fruitlessPairs > kMaxFruitlessPairs)
      break;
  }

  if (numPairSafeSkips)
    highsLogDev(options->log_options, HighsLogType::kInfo,
                "Complementarity probing declined %d pair-resolving "
                "fixings (pair-safe)\n", (int)numPairSafeSkips);
  return Result::kOk;
}

HPresolve::Result HPresolve::presolve(HighsPostsolveStack& postsolve_stack) {
  struct PresolveTimeGuard {
    double start;
    PresolveTimeGuard() : start(complTimingEnabled ? complTiming.now() : 0.0) {}
    ~PresolveTimeGuard() {
      if (!complTimingEnabled) return;
      complTiming.presolve += complTiming.now() - start;
      complTiming.report();
    }
  } presolveTimeGuard;

  // For the innermost loop the rounds are nested with an outer loop
  // that layers the newer presolvers
  //
  //    fast presolve loop
  //        - empty, forcing and dominated rows and row singletons immediately
  //        after each forcing row
  //        - doubleton equations and row singletons immediately after each
  //        successful substitution
  //        - col singletons (can this introduce row singletons? If yes then
  //        immediately remove)
  //        - empty, dominated and weakly dominated columns
  //        - row singletons
  //        - if( !has enough changes ) stop
  // main loop
  //    - fast presolve loop
  //    - parallel rows and columns
  //    - if (changes found) fast presolve loop
  //    - aggregator // add limit that catches many substitutions but stops when
  //    many failures, do not run exhaustively as now
  //    - if (changes found) start main loop from beginning
  //    - primal and dual matrix sparsification
  //    - if (changes found) fast presolve loop
  //    - stop
  //

  auto presolveReturn = [&]() {
    if (mipsolver != nullptr) {
      ComplTimeScope s(complTiming.scaleMipT);
      BEERS_PHASE_SCOPE(kPhScaleMip);
      HPRESOLVE_CHECKED_CALL(scaleMIP(postsolve_stack));
    }

    // Re-sync every surviving row pair's bound_val to the live bound on its
    // (flip-maintained) at_upper side, restoring the at-rest invariant of
    // HighsComplementarityRowPair: presolve rewrites member-row bounds
    // (substitution shifts, fixed-column removal, scaleMIP scaling -- the
    // last of which runs just above), so the registration snapshot is stale
    // by now.  Deleted rows keep readable bounds (removeRow leaves them
    // intact), so syncing them too is harmless; the MIP-side remap rebuilds
    // its pair list from the original model regardless -- this sync serves
    // the standalone presolve API (Highs::presolve / getPresolvedLp).
    for (auto& rpair : model->bilevel_.row_pairs) {
      if (rpair.first < 0 || rpair.first >= model->num_row_) continue;
      rpair.bound_val = rpair.at_upper ? model->row_upper_[rpair.first]
                                       : model->row_lower_[rpair.first];
    }

    // analysePresolveRuleLog() should return true - no errors
    assert(analysis_.analysePresolveRuleLog());
    // Possibly report presolve log
    analysis_.analysePresolveRuleLog(true);
    return Result::kOk;
  };

  // convert model to minimization problem
  if (model->sense_ == ObjSense::kMaximize) {
    for (HighsInt i = 0; i != model->num_col_; ++i)
      model->col_cost_[i] = -model->col_cost_[i];

    model->offset_ = -model->offset_;
    assert(std::isfinite(model->offset_));
    model->sense_ = ObjSense::kMinimize;
  }

  // Need to check for time-out in checkLimits, so make sure that
  // the timer is well defined, and that its total time clock is
  // running
  assert(this->timer);
  assert(this->timer->running());

  const bool silent = silentLog();
  double report_frequency = 10;
  double current_time = this->timer->read();
  HighsInt last_report_size = model->num_col_ + model->num_row_;
  double last_report_time = current_time;
  // A bilevel run reports presolve as one row of the KKT model block (the
  // final size and the wall time, printed by HighsMipSolver::run), so
  // neither this heading and size line nor the per-round progress lines
  // below belong in the default view -- the heading names a phase the block
  // already names, and "202 rows, 401 cols, 698 nonzeros 0s" is an
  // unlabelled repetition of that row.  They come back under -V.  A vanilla
  // MIP is untouched.
  if (options->presolve != kHighsOffString && !silent &&
      (!model->bilevel_.from_bilevel_driver() ||
       beers::util::beers_verbose())) {
    highsLogUser(options->log_options, HighsLogType::kInfo,
                 model->bilevel_.from_bilevel_driver()
                     ? "Presolving KKT model\n"
                     : "Presolving model\n");
    std::string time_str = highsTimeSecondToString(current_time);
    if (options->timeless_log) time_str = "";
    highsLogUser(options->log_options, HighsLogType::kInfo,
                 "%" HIGHSINT_FORMAT " rows, %" HIGHSINT_FORMAT
                 " cols, %" HIGHSINT_FORMAT " nonzeros %s\n",
                 model->num_row_, model->num_col_, model->numNz(),
                 time_str.c_str());
  }

  // Perform integer rounding of bounds on integer variables and check
  // for trivial bound violations - which yield
  // Result::kPrimalInfeasible
  HPRESOLVE_CHECKED_CALL(checkOriginalModelBounds());

  // The initial sweep reduces the raw model before the complementarity
  // member flags exist (okSetupPresolveDataStructures), so it would remove
  // or shift pair members unguarded: a model with pairs skips it.  Under a
  // matrix edit limit the sweep runs too: it compacts the model only at its
  // end, so it cannot stop between two of its reductions, and the limit is
  // checked once it is done (checkLimits below).  A presolve thus overshoots
  // its limit by at most one sweep.
  if (options->presolve != kHighsOffString && mipsolver == nullptr &&
      !options->presolve_rule_test &&
      this->allow_rule_[kPresolveRuleInitialSweep] && !hasComplementarity()) {
    numDeletedCols = 0;
    numDeletedRows = 0;
    analysis_.presolveTimerStart(kPresolveClockInitialSweep);
    const bool logging_on = analysis_.logging_on_;
    if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleInitialSweep);
    const HighsInt original_num_nz = model->a_matrix_.numNz();
    HPresolveInitialSweep sweep(*model, *options, allow_rule_, primal_feastol);
    auto sweep_result = sweep.run(postsolve_stack);
    numDeletedCols = sweep.numDeletedCols();
    numDeletedRows = sweep.numDeletedRows();
    // The sweep removes matrix entries from the model before the row and
    // column structures exist: book each as the link and the unlink that
    // loading and then removing it would have been, so the deterministic work
    // counter sees the same total as without the sweep.
    matrix_edits_ += 2.0 * (original_num_nz - model->a_matrix_.numNz());
    analysis_.logging_on_ = logging_on;
    if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleInitialSweep);
    analysis_.presolveTimerStop(kPresolveClockInitialSweep);
    if (sweep_result == HPresolveInitialSweep::Result::kPrimalInfeasible)
      return Result::kPrimalInfeasible;
    if (sweep_result == HPresolveInitialSweep::Result::kDualInfeasible)
      return Result::kDualInfeasible;
    // Check that the time, reduction and matrix edit limits have not been
    // reached.  A stop here returns before the presolve data structures are
    // set up: the sweep has left the model compacted and the postsolve
    // stack's index maps compressed, so shrinkProblem has nothing to do and
    // the reduced model and its postsolve are complete.
    //
    // NB Setting presolve_reduction_limit = 0 ensures that presolve
    // returns after initial sweep
    HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
  }

  if (!okSetupPresolveDataStructures()) {
    highsLogUser(options->log_options, HighsLogType::kError,
                 "Insufficient memory for presolve data structures\n");
    // Memory allocation error
    return Result::kOutOfMemory;
  }

  // initialize substitution opportunities
  analysis_.presolveTimerStart(kPresolveClockSetupSubstitutionOpportunities);
  setupSubstitutionOpportunities();
  analysis_.presolveTimerStop(kPresolveClockSetupSubstitutionOpportunities);

  if (options->presolve != kHighsOffString) {
    auto report = [&]() {
      if (!silent && (!model->bilevel_.from_bilevel_driver() ||
                      beers::util::beers_verbose())) {
        HighsInt numCol = model->num_col_ - numDeletedCols;
        HighsInt numRow = model->num_row_ - numDeletedRows;
        HighsInt numNonz =
            static_cast<HighsInt>(Avalue.size() - freeslots.size());
        std::string time_str = highsTimeSecondToString(current_time);
        if (options->timeless_log) time_str = "";
        highsLogUser(options->log_options, HighsLogType::kInfo,
                     "%" HIGHSINT_FORMAT " rows, %" HIGHSINT_FORMAT
                     " cols, %" HIGHSINT_FORMAT " nonzeros %s\n",
                     numRow, numCol, numNonz, time_str.c_str());
      }
    };

    // Need to check for time-out in checkLimits, so make sure that
    // the timer is well defined, and that its total time clock is
    // running
    assert(this->timer);
    assert(this->timer->running());

    // Possibly just perform a bespoke presolve rule test
    if (options->presolve_rule_test) {
      HPRESOLVE_CHECKED_CALL(presolveRuleTest(postsolve_stack));
      return presolveReturn();
    }
    // Read-only complementarity infeasibility prescan: proves the model
    // infeasible from one-hop certificates alone, before the expensive
    // initial row/column scan.  Commits nothing, so a model it cannot
    // decide leaves the run bit-identical (see complInfeasiblePrescan).
    // The follower's free duals get their finite scratch upper bounds
    // first, so the prescan below can already read them: on a follower
    // whose stationarity system is infeasible on its own, that is what
    // proves Infeasible before the initial sweep (complFreeDualUbPass).
    HPRESOLVE_CHECKED_CALL(complFreeDualUbPass(postsolve_stack));
    {
      ComplTimeScope s(complTiming.prescanT);
      HPRESOLVE_CHECKED_CALL(complInfeasiblePrescan());
    }
    {
      ComplTimeScope s(complTiming.initialRCT);
      HPRESOLVE_TIMED_CHECKED_CALL(kPresolveClockInitial,
                                   initialRowAndColPresolve(postsolve_stack));
    }

    HighsInt numParallelRowColCalls = 0;
    // ReductionType::kEqualityRowAddition(s) has no basis postsolve,
    // so can only be used when basis postsolve is not required - when
    // the problem is a MIP, IPM is run without crossover, or when
    // PDLP is used. However, if the LP is reduced to empty, the basis
    // must not be formed in the case of IPM without crossover or PDLP
    bool trySparsify = !may_require_basis_postsolve_;
    // Probing only ever fixes/implies through integer (binary) columns via the
    // implication/clique machinery. A bilevel KKT model is routed through the
    // MIP solver for complementarity branching (so mipsolver != nullptr and
    // isMip() is true from the complementarity pairs alone), but is otherwise
    // fully continuous -- probing then scans every round and finds nothing.
    // Gate it on the presence of a genuine integer column.
    bool modelHasIntegerCol = false;
    if (!model->integrality_.empty())
      for (HighsInt iCol = 0; iCol < model->num_col_; ++iCol)
        if (model->integrality_[iCol] != HighsVarType::kContinuous) {
          modelHasIntegerCol = true;
          break;
        }
    bool tryProbing = mipsolver != nullptr && modelHasIntegerCol;
    // bilevel_presolve_compl_probing=off skips complementarityProbing.
    bool tryComplProbing = options->bilevel_presolve_compl_probing;
    // Fourier-Motzkin elimination projects columns out of their rows and can
    // append an objective column: pair members and complementarity rows
    // would be eliminated or rewritten, and the affine primal map cannot read
    // its records.  Off on a model with pairs.
    bool tryFourierMotzkin = mipsolver != nullptr && !hasComplementarity();
    HighsInt numCliquesBeforeProbing = -1;
    bool domcolAfterProbingCalled = false;
    bool dependentEquationsCalled = mipsolver != nullptr;

    // Start of main presolve loop
    //
    ComplTimeScope mainLoopScope(complTiming.mainLoopT);
    while (true) {
      assert(model->num_col_ >= numDeletedCols);
      assert(model->num_row_ >= numDeletedRows);
      HighsInt current_size =
          model->num_col_ - numDeletedCols + model->num_row_ - numDeletedRows;
      if (options->output_flag) {
        current_time = this->timer->read();
        if (current_size < 0.85 * last_report_size ||
            current_time > last_report_time + report_frequency) {
          last_report_size = current_size;
          last_report_time = current_time;
          report();
        }
      }

      HPRESOLVE_TIMED_CHECKED_CALL(kPresolveClockFastLoop,
                                   fastPresolveLoop(postsolve_stack));

      storeCurrentProblemSize();

      // when presolving after a restart the clique table and implication
      // structure may contain substitutions which we apply directly before
      // running the aggregator as they might lose validity otherwise
      if (mipsolver != nullptr) {
        HighsInt numDelCol = 0;
        {
          ComplTimeScope s(complTiming.conflictSubT);
          HPRESOLVE_CHECKED_CALL(
              applyConflictGraphSubstitutions(postsolve_stack, numDelCol));
        }
      }

      HighsInt numColsEliminatedFourierMotzkin = 0;
      if (tryFourierMotzkin && this->allow_rule_[kPresolveRuleFourierMotzkin]) {
        HPRESOLVE_CHECKED_CALL(
            fourierMotzkin(postsolve_stack, numColsEliminatedFourierMotzkin));
        tryFourierMotzkin = false;
      }

      if (reducedToEmpty()) break;

      if (this->allow_rule_[kPresolveRuleAggregator]) {
        BEERS_PHASE_SCOPE(kPhAggregator);
        HPRESOLVE_TIMED_CHECKED_CALL(kPresolveClockAggregator,
                                     aggregator(postsolve_stack));
      }

      if (problemSizeReduction() > 0.05) continue;

      if (trySparsify && this->allow_rule_[kPresolveRuleSparsify]) {
        HighsInt numNz = numNonzeros();
        {
          BEERS_PHASE_SCOPE(kPhSparsify);
          HPRESOLVE_TIMED_CHECKED_CALL(kPresolveClockSparsify,
                                       sparsify(postsolve_stack));
        }
        double nzReduction =
            100.0 * (1.0 - (numNonzeros() / static_cast<double>(numNz)));

        if (nzReduction > 0) {
          highsLogDev(options->log_options, HighsLogType::kInfo,
                      "Sparsify removed %.1f%% of nonzeros\n", nzReduction);

          HPRESOLVE_TIMED_CHECKED_CALL(kPresolveClockFastLoop,
                                       fastPresolveLoop(postsolve_stack));
        }
        trySparsify = false;
      }

      if (this->allow_rule_[kPresolveRuleParallelRowsAndCols] &&
          numParallelRowColCalls < 5) {
        if (shrinkProblemEnabled && (numDeletedCols >= model->num_col_ / 2 ||
                                     numDeletedRows >= model->num_row_ / 2)) {
          ComplTimeScope s(complTiming.shrinkT);
          BEERS_PHASE_SCOPE(kPhShrink);
          analysis_.presolveTimerStart(kPresolveClockShrinkProblem);
          HPRESOLVE_CHECKED_CALL(shrinkProblem(postsolve_stack));
          analysis_.presolveTimerStop(kPresolveClockShrinkProblem);

          toCSC(model->a_matrix_.value_, model->a_matrix_.index_,
                model->a_matrix_.start_);
          okFromCSC(model->a_matrix_.value_, model->a_matrix_.index_,
                    model->a_matrix_.start_);
        }
        storeCurrentProblemSize();
        {
          BEERS_PHASE_SCOPE(kPhParallelRC);
          HPRESOLVE_TIMED_CHECKED_CALL(
              kPresolveClockParallelRowsAndCols,
              detectParallelRowsAndCols(postsolve_stack));
        }
        ++numParallelRowColCalls;
        if (problemSizeReduction() > 0.05) continue;
      }

      if (postsolve_stack.numReductions() == 35039) {
      }
      HPRESOLVE_TIMED_CHECKED_CALL(kPresolveClockFastLoop,
                                   fastPresolveLoop(postsolve_stack));

      if (mipsolver != nullptr) {
        HighsInt num_strengthened = -1;
        HPRESOLVE_CHECKED_CALL(
            strengthenInequalities(postsolve_stack, num_strengthened));
        assert(num_strengthened >= 0);
        if (num_strengthened > 0)
          highsLogDev(options->log_options, HighsLogType::kInfo,
                      "Strengthened %" HIGHSINT_FORMAT " coefficients\n",
                      num_strengthened);
      }

      HPRESOLVE_TIMED_CHECKED_CALL(kPresolveClockFastLoop,
                                   fastPresolveLoop(postsolve_stack));

      if (mipsolver != nullptr && numCliquesBeforeProbing == -1) {
        numCliquesBeforeProbing = mipsolver->mipdata_->cliquetable.numCliques();
        storeCurrentProblemSize();
        {
          ComplTimeScope s(complTiming.domColT);
          HPRESOLVE_CHECKED_CALL(dominatedColumns(postsolve_stack));
        }
        if (problemSizeReduction() > 0.0)
          HPRESOLVE_CHECKED_CALL(fastPresolveLoop(postsolve_stack));
        if (problemSizeReduction() > 0.05) continue;
      }

      // enumerate solutions.  Same gate as probing above: enumeration only
      // looks at PURE BINARY rows, so on a KKT model that is a MIP solely
      // because of its complementarity pairs it can never fire -- but it
      // still pays prepareProbing's shrinkProblem + full toCSC/okFromCSC
      // round trip every round (measured 1.0-1.3s per call on four curated
      // instances with a 9.46M-nonzero matrix, finding nothing).
      if (mipsolver != nullptr && modelHasIntegerCol &&
          this->allow_rule_[kPresolveRuleEnumeration]) {
        storeCurrentProblemSize();
        {
          ComplTimeScope s(complTiming.enumT);
          HPRESOLVE_CHECKED_CALL(enumerateSolutions(postsolve_stack));
        }
        if (problemSizeReduction() > 0.05) continue;
      }

      if (tryProbing && this->allow_rule_[kPresolveRuleProbing]) {
        {
          ComplTimeScope s(complTiming.implIntT);
          HPRESOLVE_CHECKED_CALL(detectImpliedIntegers());
        }
        storeCurrentProblemSize();
        {
          ComplTimeScope s(complTiming.genProbingT);
          HPRESOLVE_CHECKED_CALL(runProbing(postsolve_stack));
        }
        tryProbing = probingContingent > numProbed &&
                     (problemSizeReduction() > 1.0 || probingEarlyAbort);
        trySparsify = true;
        if (problemSizeReduction() > 0.05 || tryProbing) continue;
        HPRESOLVE_CHECKED_CALL(fastPresolveLoop(postsolve_stack));
      }

      // Probing on the complementarity disjunctions.  Runs once, late in the
      // main loop so it benefits from all committed tightenings; any commit
      // re-enters the loop (complementarityBoundTighten then releases the
      // pairs the probing resolved).
      if (tryComplProbing && hasComplementarity()) {
        tryComplProbing = false;
        storeCurrentProblemSize();
        HighsInt numComplCommits = 0;
        {
          BEERS_PHASE_SCOPE(kPhComplProbe);
          HPRESOLVE_CHECKED_CALL(complementarityProbing(numComplCommits));
        }
        if (std::getenv("BEERS_PROBING_TRACE"))
          fprintf(stderr, "[compl-probing] commits: %d\n",
                  (int)numComplCommits);
        if (numComplCommits > 0) {
          highsLogDev(options->log_options, HighsLogType::kInfo,
                      "Complementarity probing committed %d bounds/fixings\n",
                      (int)numComplCommits);
          HPRESOLVE_CHECKED_CALL(fastPresolveLoop(postsolve_stack));
          if (problemSizeReduction() > 0.05) continue;
        }
      }

      if (!dependentEquationsCalled) {
        if (shrinkProblemEnabled && (numDeletedCols >= model->num_col_ / 2 ||
                                     numDeletedRows >= model->num_row_ / 2)) {
          ComplTimeScope s(complTiming.shrinkT);
          BEERS_PHASE_SCOPE(kPhShrink);
          analysis_.presolveTimerStart(kPresolveClockShrinkProblem);
          HPRESOLVE_CHECKED_CALL(shrinkProblem(postsolve_stack));
          analysis_.presolveTimerStop(kPresolveClockShrinkProblem);

          toCSC(model->a_matrix_.value_, model->a_matrix_.index_,
                model->a_matrix_.start_);
          okFromCSC(model->a_matrix_.value_, model->a_matrix_.index_,
                    model->a_matrix_.start_);
        }
        storeCurrentProblemSize();
        if (this->allow_rule_[kPresolveRuleDependentEquations]) {
          {
            ComplTimeScope s(complTiming.depEqT);
            BEERS_PHASE_SCOPE(kPhDepEq);
            HPRESOLVE_TIMED_CHECKED_CALL(
                kPresolveClockDependentEquations,
                removeDependentEquations(postsolve_stack));
          }
          dependentEquationsCalled = true;
        }
        // removeDependentFreeCols is a dual reduction (free columns via dual
        // reasoning); unsound under complementarity. See hasComplementarity().
        if (this->allow_rule_[kPresolveRuleDependentFreeCols] &&
            !hasComplementarity()) {
          ComplTimeScope s(complTiming.depFreeColT);
          HPRESOLVE_TIMED_CHECKED_CALL(
              kPresolveClockDependentFreeCol,
              removeDependentFreeCols(postsolve_stack));
        }
        if (problemSizeReduction() > 0.05) continue;
      }

      if (mipsolver != nullptr &&
          mipsolver->mipdata_->cliquetable.numCliques() >
              numCliquesBeforeProbing &&
          !domcolAfterProbingCalled) {
        domcolAfterProbingCalled = true;
        storeCurrentProblemSize();
        {
          ComplTimeScope s(complTiming.domColT);
          HPRESOLVE_CHECKED_CALL(dominatedColumns(postsolve_stack));
        }
        if (problemSizeReduction() > 0.0)
          HPRESOLVE_CHECKED_CALL(fastPresolveLoop(postsolve_stack));
        if (problemSizeReduction() > 0.05) continue;
      }

      break;
    }
    mainLoopScope.stop();

    if (!reducedToEmpty()) report();
  } else {
    highsLogUser(options->log_options, HighsLogType::kInfo,
                 "\nPresolve is switched off\n");
  }

  return presolveReturn();
}

HPresolve::Result HPresolve::checkTimeLimit() {
  assert(timer);
  if (options->time_limit < kHighsInf && timer->read() >= options->time_limit) {
    time_limit_stopped_ = true;
    return Result::kStopped;
  }
  return Result::kOk;
}

HPresolve::Result HPresolve::checkLoopTimeLimit(size_t iteration,
                                                size_t interval,
                                                const char* loop) {
  assert(interval > 0 && (interval & (interval - 1)) == 0);
  if ((iteration & (interval - 1)) != 0) return Result::kOk;
  if (checkTimeLimit() == Result::kOk) return Result::kOk;
  highsLogDev(options->log_options, HighsLogType::kInfo,
              "Presolve stopped at the time limit in %s\n", loop);
  return Result::kStopped;
}

HPresolve::Result HPresolve::checkLimits(HighsPostsolveStack& postsolve_stack) {
  size_t numreductions = postsolve_stack.numReductions();

  bool debug_report = false;
  HighsInt check_col = debugGetCheckCol();
  HighsInt check_row = debugGetCheckRow();
  bool col_bound_change = false;
  bool row_bound_change = false;
  if (check_col >= 0 || check_row >= 0) {
    if (check_col >= 0) {
      col_bound_change =
          numreductions == 1 ||
          postsolve_stack.debug_prev_col_lower !=
              model->col_lower_[check_col] ||
          postsolve_stack.debug_prev_col_upper != model->col_upper_[check_col];
      postsolve_stack.debug_prev_col_lower = model->col_lower_[check_col];
      postsolve_stack.debug_prev_col_upper = model->col_upper_[check_col];
    }
    if (check_row >= 0) {
      row_bound_change =
          numreductions == 1 ||
          postsolve_stack.debug_prev_row_lower !=
              model->row_lower_[check_row] ||
          postsolve_stack.debug_prev_row_upper != model->row_upper_[check_row];
      postsolve_stack.debug_prev_row_lower = model->row_lower_[check_row];
      postsolve_stack.debug_prev_row_upper = model->row_upper_[check_row];
    }
    debug_report = numreductions > postsolve_stack.debug_prev_numreductions;
  }
  if (check_col >= 0 && col_bound_change && debug_report) {
    printf("After reduction %4d: col = %4d[%s] has bounds [%11.4g, %11.4g]\n",
           static_cast<int>(numreductions - 1), static_cast<int>(check_col),
           model->col_names_[check_col].c_str(), model->col_lower_[check_col],
           model->col_upper_[check_col]);
    postsolve_stack.debug_prev_numreductions = numreductions;
  }
  if (check_row >= 0 && row_bound_change && debug_report) {
    printf("After reduction %4d: row = %4d[%s] has bounds [%11.4g, %11.4g]\n",
           static_cast<int>(numreductions - 1), static_cast<int>(check_row),
           model->row_names_[check_row].c_str(), model->row_lower_[check_row],
           model->row_upper_[check_row]);
    postsolve_stack.debug_prev_numreductions = numreductions;
  }

  if ((numreductions & 1023u) == 0 && !finishing_after_time_stop_)
    HPRESOLVE_CHECKED_CALL(checkTimeLimit());

  // Record the value of numreductions so that the next call with an
  // increase in numreductions can be identified
  this->last_reduction_ = numreductions;
  if (matrix_edits_ > matrix_edit_limit_) return Result::kStopped;
  return numreductions >= this->reductionLimit ? Result::kStopped : Result::kOk;
}

void HPresolve::storeCurrentProblemSize() {
  oldNumCol = model->num_col_ - numDeletedCols;
  oldNumRow = model->num_row_ - numDeletedRows;
}

double HPresolve::problemSizeReduction() const {
  double colReduction =
      100.0 *
      static_cast<double>(oldNumCol - (model->num_col_ - numDeletedCols)) /
      oldNumCol;
  double rowReduction =
      100.0 *
      static_cast<double>(oldNumRow - (model->num_row_ - numDeletedRows)) /
      oldNumRow;

  return std::max(rowReduction, colReduction);
}

void HPresolve::computeColBounds(HighsInt col, HighsInt boundCol,
                                 double boundColValue,
                                 HighsInt boundColCoeffPattern,
                                 double* lowerBound, double* upperBound,
                                 double* worstCaseLowerBound,
                                 double* worstCaseUpperBound) {
  assert(!colDeleted[col]);
  assert(boundCol == -1 || !colDeleted[boundCol]);
  assert(col != boundCol);

  // return if nothing to do
  if (lowerBound == nullptr && upperBound == nullptr &&
      worstCaseLowerBound == nullptr && worstCaseUpperBound == nullptr)
    return;

  // lambda for skipping non-zeros
  auto skipNonZero = [&](HighsInt row, double val) {
    bool lowerRequested =
        lowerBound != nullptr || worstCaseLowerBound != nullptr;
    bool upperRequested =
        upperBound != nullptr || worstCaseUpperBound != nullptr;
    bool hasLower = yieldsImpliedLowerBound(row, val);
    bool hasUpper = yieldsImpliedUpperBound(row, val);
    return ((!upperRequested && lowerRequested && !hasLower) ||
            (!lowerRequested && upperRequested && !hasUpper) ||
            (upperRequested && lowerRequested && !hasLower && !hasUpper));
  };

  // struct for storing non-zeros
  struct nonZeros {
    HighsInt row;
    double jval;
    double kval;
  };

  std::vector<nonZeros> nzs;
  nzs.reserve(colsize[col]);

  auto storeTriplet = [&](HighsInt row, double jval, double kval) {
    // are coefficients required to have the same or opposite signs?
    // otherColCoeffPattern =  0: accept any coefficient pair
    // otherColCoeffPattern =  1: accept coefficients with same signs
    // otherColCoeffPattern = -1: accept coefficients with opposite signs
    if (boundColCoeffPattern != 0 &&
        std::signbit(jval) != std::signbit(boundColCoeffPattern * kval))
      return;
    nzs.push_back({row, jval, kval});
  };

  // store triplets (row, nonzero, nonzero) in a vector to speed up bound
  // computation
  if (boundCol != -1) {
    if (colsize[col] < colsize[boundCol]) {
      for (const auto& colNz : getColumnVector(col)) {
        // skip non-zero if it does not yield requested bounds
        if (skipNonZero(colNz.index(), colNz.value())) continue;
        HighsInt nzPos = findNonzero(colNz.index(), boundCol);
        if (nzPos == -1) continue;
        storeTriplet(colNz.index(), colNz.value(), Avalue[nzPos]);
      }
    } else {
      for (const auto& colNz : getColumnVector(boundCol)) {
        HighsInt nzPos = findNonzero(colNz.index(), col);
        if (nzPos == -1) continue;
        // skip non-zero if it does not yield requested bounds
        if (skipNonZero(colNz.index(), Avalue[nzPos])) continue;
        storeTriplet(colNz.index(), Avalue[nzPos], colNz.value());
      }
    }
  } else {
    for (const auto& colNz : getColumnVector(col)) {
      // skip non-zero if it does not yield requested bounds
      if (skipNonZero(colNz.index(), colNz.value())) continue;
      nzs.push_back({colNz.index(), colNz.value(), -kHighsInf});
    }
  }

  // initialise bounds
  if (lowerBound != nullptr) *lowerBound = -kHighsInf;
  if (upperBound != nullptr) *upperBound = kHighsInf;
  if (worstCaseLowerBound != nullptr) *worstCaseLowerBound = -kHighsInf;
  if (worstCaseUpperBound != nullptr) *worstCaseUpperBound = kHighsInf;

  // lambda for actual bound computation
  auto computeBound = [&](const nonZeros& triplet, double rhs,
                          HighsInt direction, bool isLowerBound,
                          bool isWorstCaseBound) {
    HighsCDouble residual;
    if ((direction > 0 && !isWorstCaseBound) ||
        (direction < 0 && isWorstCaseBound)) {
      residual = isWorstCaseBound ? impliedRowBounds.getResidualSumLower(
                                        triplet.row, col, triplet.jval,
                                        boundCol, triplet.kval, boundColValue)
                                  : impliedRowBounds.getResidualSumLowerOrig(
                                        triplet.row, col, triplet.jval,
                                        boundCol, triplet.kval, boundColValue);
      if (residual == -kHighsInf) return std::copysign(kHighsInf, triplet.jval);
    } else {
      residual = isWorstCaseBound ? impliedRowBounds.getResidualSumUpper(
                                        triplet.row, col, triplet.jval,
                                        boundCol, triplet.kval, boundColValue)
                                  : impliedRowBounds.getResidualSumUpperOrig(
                                        triplet.row, col, triplet.jval,
                                        boundCol, triplet.kval, boundColValue);
      if (residual == kHighsInf) return -std::copysign(kHighsInf, triplet.jval);
    }
    double bound = static_cast<double>(
        (static_cast<HighsCDouble>(rhs) - residual) / triplet.jval);
    // round bounds on integer columns. implied bounds hold for every feasible
    // solution, so rounding them with the primal feasibility tolerance is
    // safe. worst-case bounds are values at which the row is satisfied for any
    // values of the other columns, and the column may be fixed to them. moving
    // the column past such a bound by delta can violate the row by
    // |jval| * delta, so the tolerance is divided by |jval| to keep the
    // violation within the primal feasibility tolerance.
    if (model->integrality_[col] != HighsVarType::kContinuous) {
      double tol = isWorstCaseBound
                       ? primal_feastol / std::max(1.0, std::abs(triplet.jval))
                       : primal_feastol;
      bound = isLowerBound ? std::ceil(bound - tol) : std::floor(bound + tol);
    }
    return bound;
  };

  // lambda for updating tightest bounds
  auto updateBounds = [&](const nonZeros& triplet, double rhs,
                          HighsInt direction) {
    if (direction * rhs == kHighsInf) return;
    if (direction * triplet.jval < 0) {
      // lower bounds
      if (lowerBound != nullptr)
        *lowerBound = std::max(
            *lowerBound, computeBound(triplet, rhs, direction, true, false));
      if (worstCaseLowerBound != nullptr && *worstCaseLowerBound != kHighsInf)
        *worstCaseLowerBound =
            std::max(*worstCaseLowerBound,
                     computeBound(triplet, rhs, direction, true, true));
    } else {
      // upper bounds
      if (upperBound != nullptr)
        *upperBound = std::min(
            *upperBound, computeBound(triplet, rhs, direction, false, false));
      if (worstCaseUpperBound != nullptr && *worstCaseUpperBound != -kHighsInf)
        *worstCaseUpperBound =
            std::min(*worstCaseUpperBound,
                     computeBound(triplet, rhs, direction, false, true));
    }
  };

  // compute bounds
  for (const auto& triplet : nzs) {
    // compute bounds using right-hand side (direction = 1) and left-hand side
    // (direction = -1)
    updateBounds(triplet, model->row_upper_[triplet.row], HighsInt{1});
    updateBounds(triplet, model->row_lower_[triplet.row], HighsInt{-1});
  }
}

bool HPresolve::silentLog() const {
  return mipsolver && mipsolver->mipdata_->numRestarts > 0;
}

void HPresolve::moveCutsToPool(HighsPostsolveStack& postsolve_stack) {
  if (mipsolver == nullptr) return;
  std::vector<HighsInt> cutinds;
  std::vector<double> cutvals;
  cutinds.reserve(model->num_col_);
  cutvals.reserve(model->num_col_);
  HighsInt numcuts = 0;
  for (HighsInt i : postsolve_stack.getCutRows()) {
    ++numcuts;
    storeRow(i);
    cutinds.clear();
    cutvals.clear();
    for (HighsInt j : rowpositions) {
      cutinds.push_back(Acol[j]);
      cutvals.push_back(Avalue[j]);
    }

    if (mipsolver != nullptr) {
      const bool hasUpper = std::isfinite(model->row_upper_[i]);
      const double rhs = hasUpper ? model->row_upper_[i] : model->row_lower_[i];
      if (std::isfinite(rhs))
        mipsolver->mipdata_->getCutPool().addCut(
            *mipsolver, cutinds.data(), cutvals.data(), cutinds.size(), rhs,
            hasUpper ? HighsCutSense::kLe : HighsCutSense::kGe,
            rowsizeInteger[i] + rowsizeImplInt[i] == rowsize[i] &&
                rowCoefficientsIntegral(i, 1.0),
            true, false, false);
    }

    markRowDeleted(i);
    for (HighsInt j : rowpositions) unlink(j);
  }

  if (numcuts == 0) return;

  // Compact deleted cut rows. shrinkProblem must not be used here
  // because it replaces the cutpool with a new empty one, destroying
  // the cuts that were just added above.
  HighsInt oldNumRow = model->num_row_;
  std::vector<HighsInt> newRowIndex(oldNumRow);
  HighsInt newNumRow = 0;
  for (HighsInt i = 0; i < oldNumRow; ++i) {
    if (rowDeleted[i])
      newRowIndex[i] = -1;
    else
      newRowIndex[i] = newNumRow++;
  }
  model->num_row_ = newNumRow;

  for (HighsInt i = 0; i < oldNumRow; ++i) {
    if (newRowIndex[i] == -1 || newRowIndex[i] == i) continue;
    model->row_lower_[newRowIndex[i]] = model->row_lower_[i];
    model->row_upper_[newRowIndex[i]] = model->row_upper_[i];
  }
  model->row_lower_.resize(model->num_row_);
  model->row_upper_.resize(model->num_row_);
  model->row_names_.resize(model->num_row_);

  for (size_t i = 0; i < Avalue.size(); ++i) {
    if (Avalue[i] == 0) continue;
    assert(newRowIndex[Arow[i]] != -1);
    Arow[i] = newRowIndex[Arow[i]];
  }

  mipsolver->mipdata_->implications.reindexRows(model->num_row_, newRowIndex);
}

HighsModelStatus HPresolve::run(HighsPostsolveStack& postsolve_stack) {
  runPostsolveStack = &postsolve_stack;
  presolve_status_ = HighsPresolveStatus::kNotSet;
  shrinkProblemEnabled = true;
  postsolve_stack.debug_prev_numreductions = 0;
  postsolve_stack.debug_prev_col_lower = 0;
  postsolve_stack.debug_prev_col_upper = 0;
  postsolve_stack.debug_prev_row_lower = 0;
  postsolve_stack.debug_prev_row_upper = 0;
  // Presolve should only be called with a model that has a non-empty
  // constraint matrix unless it has no rows
  assert(model->numNz() || model->num_row_ == 0);
  auto reportReductions = [&]() {
    if (options->presolve != kHighsOffString &&
        reductionLimit < kHighsSize_tInf) {
      highsLogUser(options->log_options, HighsLogType::kInfo,
                   "Presolve performed %" PRId64 " of %" PRId64
                   " permitted reductions\n",
                   postsolve_stack.numReductions(), reductionLimit);
    }
  };
  auto reportProfiling = [&]() {
    // Presolve profiling not currently enabled for MIP
    this->analysis_.presolveTimerStop(kPresolveClockPresolve);
    this->analysis_.reportPresolveTimer();
  };

  Result result;
  try {
    result = presolve(postsolve_stack);
  } catch (const std::exception& exception) {
    highsLogDev(options->log_options, HighsLogType::kError,
                "Exception %s in Presolve::presolve\n", exception.what());
    result = handleExceptionIsOom(options->log_options, "presolve", exception)
                 ? Result::kOutOfMemory
                 : Result::kException;
  }
  // Stop any presolve rule logging that is currently running, check
  // the presolve rule logging for errors, and analyse it
  analysis_.stopPresolveRuleLog();
  assert(analysis_.analysePresolveRuleLog());
  analysis_.analysePresolveRuleLog(true);
  switch (result) {
    case Result::kOk:
    case Result::kStopped:
      break;
    case Result::kPrimalInfeasible:
      presolve_status_ = HighsPresolveStatus::kInfeasible;
      reportReductions();
      reportProfiling();
      return HighsModelStatus::kInfeasible;
    case Result::kDualInfeasible:
      presolve_status_ = HighsPresolveStatus::kUnboundedOrInfeasible;
      reportReductions();
      reportProfiling();
      return HighsModelStatus::kUnboundedOrInfeasible;
    case Result::kOutOfMemory:
      presolve_status_ = HighsPresolveStatus::kOutOfMemory;
      return HighsModelStatus::kMemoryLimit;
    case Result::kException:
      presolve_status_ = HighsPresolveStatus::kException;
      return HighsModelStatus::kSolveError;
  }
  assert(result == Result::kOk || result == Result::kStopped);
  // Result::kStopped corresponds to reaching the time or reduction
  // limit, in which case any reductions performed are retained, so
  // complete presolve as if it had run to completion
  reportReductions();
  // The committing release inside shrinkProblem can detect (primal)
  // infeasibility -- handle it like the presolve() statuses above.
  switch (shrinkProblem(postsolve_stack)) {
    case Result::kStopped:
    case Result::kOk:
      break;
    case Result::kPrimalInfeasible:
      presolve_status_ = HighsPresolveStatus::kInfeasible;
      reportProfiling();
      return HighsModelStatus::kInfeasible;
    case Result::kDualInfeasible:
      presolve_status_ = HighsPresolveStatus::kUnboundedOrInfeasible;
      reportProfiling();
      return HighsModelStatus::kUnboundedOrInfeasible;
    case Result::kOutOfMemory:
      presolve_status_ = HighsPresolveStatus::kOutOfMemory;
      return HighsModelStatus::kMemoryLimit;
    case Result::kException:
      presolve_status_ = HighsPresolveStatus::kException;
      return HighsModelStatus::kSolveError;
  }

  if (mipsolver != nullptr) {
    mipsolver->mipdata_->cliquetable.setMaxEntries(numNonzeros());
    mipsolver->mipdata_->getDomain().addCutpool(
        mipsolver->mipdata_->getCutPool());
    mipsolver->mipdata_->getDomain().addConflictPool(
        mipsolver->mipdata_->getConflictPool());

    if (mipsolver->mipdata_->numRestarts != 0) moveCutsToPool(postsolve_stack);
  }

  // Possibly populate the model matrix from the presolve matrix data
  // structure
  if (hasPresolveDataStructures())
    toCSC(model->a_matrix_.value_, model->a_matrix_.index_,
          model->a_matrix_.start_);

  reportProfiling();

  if (model->num_col_ == 0) {
    // Reduced to empty
    if (mipsolver) {
      if (model->offset_ > mipsolver->mipdata_->upper_limit) {
        presolve_status_ = HighsPresolveStatus::kInfeasible;
        return HighsModelStatus::kInfeasible;
      }
      mipsolver->mipdata_->lower_bound = 0;
    } else {
      // An LP with no columns must have no rows, unless the reduction
      // limit has been reached. As exposed when studying 2326. The matrix
      // edit limit (setPresolveWorkLimit) and the time limit are further
      // early stops that can leave rows without columns (a stop after the
      // last column is removed and before its empty rows are): they take
      // the same fallback, so the original LP is solved
      const bool num_row_ok = model->num_row_ == 0 ||
                              postsolve_stack.numReductions() >= reductionLimit;
      assert(num_row_ok || matrix_edits_ > matrix_edit_limit_ ||
             time_limit_stopped_);
      if (!num_row_ok) {
        presolve_status_ = HighsPresolveStatus::kNotPresolved;
        return HighsModelStatus::kNotset;
      }
    }
    presolve_status_ = HighsPresolveStatus::kReducedToEmpty;
    // Make sure that zero row activity from the columnless model is
    // consistent with the bounds
    return zeroRowActivityFeasible() ? HighsModelStatus::kOptimal
                                     : HighsModelStatus::kInfeasible;
  } else if (postsolve_stack.numReductions() > 0) {
    // Reductions performed
    presolve_status_ = HighsPresolveStatus::kReduced;
    const bool kCheckReducedMatrix = false;
    if (kCheckReducedMatrix) {
      // Although presolve can yield small nonzero values in the matrix,
      // they may play a meaningful role in postsolve so they are
      // retained. However, they offer some risk to the simplex solver,
      // so HighsSparseMatrix::assessExtremeValues logs a warning and
      // returns HighsStatus::kWarning.
      //
      // Presolve should never generate explicit zeros or large values
      // in the matrix, and these cannot be permitted in the simplex
      // solver, so HighsSparseMatrix::assessExtremeValues logs an error
      // in either case, and returns HighsStatus::kError, triggering a
      // presolve error
      if (model->a_matrix_.assessExtremeValues(
              "of presolved problem ", *(options)) == HighsStatus::kError) {
        presolve_status_ = HighsPresolveStatus::kMatrixValueError;
      } else {
        // The reduced LP constraint matrix is set up in presolve, so
        // should be valid structurally, so assert this now - AFTER
        // assessing extreme values, since explicit zeros are removed
        // silently in HighsSparseMatrix::assessStructure
        assert(model->a_matrix_.assessStructure(*(options)) ==
               HighsStatus::kOk);
      }
    }
  } else {
    // No reductions performed
    presolve_status_ = HighsPresolveStatus::kNotReduced;
  }

  assert(presolve_status_ != HighsPresolveStatus::kNotSet);
  return HighsModelStatus::kNotset;
}

HPresolve::Result HPresolve::substitute(HighsInt substcol, HighsInt staycol,
                                        double offset, double scale,
                                        HighsInt row) {
  // Complementarity-member columns are never chosen as the substituted column.
  assert(!isComplMember(substcol));
  HPRESOLVE_CHECKED_CALL(
      updateCliqueTableSubstituteCol(substcol, staycol, offset, scale));
  markColDeleted(substcol);
  if (row != -1) removeRow(row);

  // Preserve explicit integrality, i.e., upgrade implied integral
  // column if it is substituting an integral column
  if (model->integrality_[substcol] == HighsVarType::kInteger &&
      model->integrality_[staycol] == HighsVarType::kImplicitInteger) {
    model->integrality_[staycol] = HighsVarType::kInteger;
    for (const HighsSliceNonzero& nonzero : getColumnVector(staycol)) {
      ++rowsizeInteger[nonzero.index()];
      --rowsizeImplInt[nonzero.index()];
    }
  }

  // substitute the column in each row where it occurs
  for (HighsInt coliter = colhead[substcol]; coliter != -1;) {
    HighsInt colrow = Arow[coliter];
    double colval = Avalue[coliter];
    // walk to the next position before doing any modifications, because
    // the current position will be deleted in the loop below
    assert(Acol[coliter] == substcol);
    HighsInt colpos = coliter;
    coliter = Anext[coliter];
    assert(!rowDeleted[colrow]);
    unlink(colpos);

    // adjust the sides
    addToRowLower(colrow, -static_cast<HighsCDouble>(colval) * offset);
    addToRowUpper(colrow, -static_cast<HighsCDouble>(colval) * offset);

    addToMatrix(colrow, staycol, scale * colval);
    // printf("after substitution: ");
    // debugPrintRow(colrow);

    // check if this is an equation row and it now has a different size
    reinsertEquation(colrow);
  }

  // substitute column in the objective function
  if (model->col_cost_[substcol] != 0.0) {
    model->offset_ += model->col_cost_[substcol] * offset;
    assert(std::isfinite(model->offset_));

    model->col_cost_[staycol] += scale * model->col_cost_[substcol];
    complC5TouchCol(staycol);

    if (std::abs(model->col_cost_[staycol]) <= options->small_matrix_value)
      model->col_cost_[staycol] = 0.0;
    model->col_cost_[substcol] = 0.0;
  }

  return Result::kOk;
}

HPresolve::Result HPresolve::fixColToLower(HighsPostsolveStack& postsolve_stack,
                                           HighsInt col) {
  double fixval = model->col_lower_[col];
  if (fixval == -kHighsInf) return Result::kDualInfeasible;

  // printf("fixing column %" HIGHSINT_FORMAT " to %.15g\n", col, fixval);

  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleFixedCol);
  postsolve_stack.fixedColAtLower(col, fixval, model->col_cost_[col],
                                  getColumnVector(col));
  Result result = removeFixedCol(col, fixval);
  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleFixedCol);
  return result;
}

HPresolve::Result HPresolve::fixColToUpper(HighsPostsolveStack& postsolve_stack,
                                           HighsInt col) {
  double fixval = model->col_upper_[col];
  if (fixval == kHighsInf) return Result::kDualInfeasible;

  // printf("fixing column %" HIGHSINT_FORMAT " to %.15g\n", col, fixval);

  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleFixedCol);
  postsolve_stack.fixedColAtUpper(col, fixval, model->col_cost_[col],
                                  getColumnVector(col));
  Result result = removeFixedCol(col, fixval);
  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleFixedCol);
  return result;
}

HPresolve::Result HPresolve::fixColToZero(HighsPostsolveStack& postsolve_stack,
                                          HighsInt col) {
  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleFixedCol);
  postsolve_stack.fixedColAtZero(col, model->col_cost_[col],
                                 getColumnVector(col));
  Result result = removeFixedCol(col, 0.0);
  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleFixedCol);
  return result;
}

void HPresolve::unlinkRow(HighsInt row) {
  assert(row >= 0);
  assert(static_cast<size_t>(row) < rowroot.size());
  storeRow(row);
  for (HighsInt rowiter : rowpositions) {
    assert(Arow[rowiter] == row);
    unlink(rowiter);
  }
}

void HPresolve::removeRow(HighsInt row) {
  // Record WHY a complementarity row is being deleted, while the answer is
  // still knowable.  dropResolvedComplementarityPairs cannot re-derive it: it
  // runs after a batch of reductions, by which point the row's bounds no
  // longer describe its state here.  (measurement: docs/internal/misc.md)
  if (hasComplementarity() && isComplRow(row)) {
    if (complRowDeletedResolved.size() < static_cast<size_t>(model->num_row_))
      complRowDeletedResolved.resize(model->num_row_, 0);
    const HighsInt lam = rowComplDual[row];
    const bool dual_pinned =
        lam >= 0 && model->col_upper_[lam] <= primal_feastol;
    complRowDeletedResolved[row] =
        (dual_pinned || isEquation(row)) ? uint8_t{1} : uint8_t{2};
  }

  assert(row >= 0);
  assert(static_cast<size_t>(row) < rowroot.size());
  // first mark the row as logically deleted, so that it is not register as
  // singleton row upon removing its nonzeros
  markRowDeleted(row);
  unlinkRow(row);
}

HPresolve::Result HPresolve::removeFixedCol(HighsInt col) {
  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleFixedCol);
  const Result result = removeFixedCol(col, model->col_lower_[col]);
  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleFixedCol);
  return result;
}

HPresolve::Result HPresolve::removeFixedCol(HighsInt col, double fixval) {
  // remember the fix value of a complementarity member: it decides whether
  // its pair is resolved (zero) or forces the partner to zero (positive) --
  // see releaseResolvedComplementarityPairs
  if (isComplMember(col)) complColFixValue[col] = fixval;
  HPRESOLVE_CHECKED_CALL(updateCliqueTableFixedCol(col, fixval));
  // mark the column as deleted first so that it is not registered as singleton
  // column upon removing its non-zeros
  markColDeleted(col);

  for (HighsInt coliter = colhead[col]; coliter != -1;) {
    HighsInt colrow = Arow[coliter];
    double colval = Avalue[coliter];
    assert(Acol[coliter] == col);

    HighsInt colpos = coliter;
    coliter = Anext[coliter];

    addToRowLower(colrow, -static_cast<HighsCDouble>(colval) * fixval);
    addToRowUpper(colrow, -static_cast<HighsCDouble>(colval) * fixval);

    unlink(colpos);

    reinsertEquation(colrow);
  }
  model->offset_ += model->col_cost_[col] * fixval;
  assert(std::isfinite(model->offset_));
  model->col_cost_[col] = 0;
  return Result::kOk;
}

HPresolve::Result HPresolve::removeRowSingletons(
    HighsPostsolveStack& postsolve_stack) {
  for (size_t i = 0; i < singletonRows.size(); ++i) {
    HighsInt row = singletonRows[i];
    if (rowDeleted[row] || rowsize[row] > 1) continue;
    // row presolve will delegate to rowSingleton() if the row size is 1
    // if the singleton row has become empty it will also remove the row
    HPRESOLVE_CHECKED_CALL(rowPresolve(postsolve_stack, row));
  }

  singletonRows.clear();

  return Result::kOk;
}

HPresolve::Result HPresolve::presolveColSingletons(
    HighsPostsolveStack& postsolve_stack) {
  for (size_t i = 0; i < singletonColumns.size(); ++i) {
    // Between two columns no reduction is half applied
    HPRESOLVE_CHECKED_CALL(checkLoopTimeLimit(
        i, kColLoopTimeCheckInterval, "the singleton column loop"));
    HighsInt col = singletonColumns[i];
    if (colDeleted[col]) continue;
    HPRESOLVE_CHECKED_CALL(colPresolve(postsolve_stack, col));
  }
  singletonColumns.erase(
      std::remove_if(
          singletonColumns.begin(), singletonColumns.end(),
          [&](HighsInt col) { return colDeleted[col] || colsize[col] > 1; }),
      singletonColumns.end());

  return Result::kOk;
}

HPresolve::Result HPresolve::presolveChangedRows(
    HighsPostsolveStack& postsolve_stack) {
  std::vector<HighsInt> changedRows;
  changedRows.reserve(model->num_row_ - numDeletedRows);
  changedRows.swap(changedRowIndices);
  for (HighsInt row : changedRows) {
    if (rowDeleted[row]) continue;
    HPRESOLVE_CHECKED_CALL(rowPresolve(postsolve_stack, row));
    changedRowFlag[row] = rowDeleted[row];
  }

  return Result::kOk;
}

HPresolve::Result HPresolve::presolveChangedCols(
    HighsPostsolveStack& postsolve_stack) {
  std::vector<HighsInt> changedCols;
  changedCols.reserve(model->num_col_ - numDeletedCols);
  changedCols.swap(changedColIndices);
  for (size_t i = 0; i != changedCols.size(); ++i) {
    // Between two columns no reduction is half applied
    HPRESOLVE_CHECKED_CALL(checkLoopTimeLimit(
        i, kColLoopTimeCheckInterval, "the changed column loop"));
    const HighsInt col = changedCols[i];
    if (colDeleted[col]) continue;
    HPRESOLVE_CHECKED_CALL(colPresolve(postsolve_stack, col));
    changedColFlag[col] = colDeleted[col];
  }

  return Result::kOk;
}

HPresolve::Result HPresolve::removeDoubletonEquations(
    HighsPostsolveStack& postsolve_stack) {
  EquationReadScope eqReadScope(*this);
  auto eq = equations.begin();
  while (eq != equations.end()) {
    HighsInt eqrow = eq->second;
    assert(!rowDeleted[eqrow]);
    assert(eq->first == rowsize[eqrow]);
    assert(isEquation(eqrow));
    if (rowsize[eqrow] > 2) return Result::kOk;
    // rowPresolve may erase or re-key the entry of eqrow (e.g. removeFixedCol
    // calls reinsertEquation), so continue from a copy of its key
    const auto key = *eq;
    HPRESOLVE_CHECKED_CALL(rowPresolve(postsolve_stack, eqrow));
    eq = rowDeleted[eqrow] ? equations.begin() : equations.upper_bound(key);
  }

  return Result::kOk;
}

void HPresolve::ensureSdTplVetoIndex() {
  // Lazy build (first merge candidate OR first transformColumn): index the
  // ORIGINAL template forms (base + every link's expr/expr2) per original
  // column, and the multiplier columns per link.  The veto mirrors EXACTLY
  // the conditions remapSdTemplate's rescue paths verify (transformForm's
  // pair rewrite and the item-3 link merge), so veto and rescue always
  // agree.
  if (sdTplVetoBuilt) return;
  sdTplVetoBuilt = true;
  sdTplVetoActive = false;
  const HighsLp* orig = mipsolver ? mipsolver->orig_model_ : nullptr;
  if (orig != nullptr) {
    const HighsLp::HighsSdTemplate& t = orig->bilevel_.sd_template;
    // PROTECTION POLICY, a cost decision and not a gate: the veto forgoes
    // reductions and buys only remappability, so it is spent only where
    // the template's stored boxes already prove the block derivable
    // (sdTemplateCoveredOnStoredBoxes).  An unprotected template is still
    // installed, and still reaches the root whenever presolve happens to
    // leave it mappable (6 of the 45 such espresso templates got a root
    // block that way).
    if (t.aggregate_root && t.presolve_transform &&
        !t.links.empty() && sdTemplateCoveredOnStoredBoxes(t)) {
      sdTplVetoActive = true;
      HighsInt form = 0;
      auto addForm = [&](const std::vector<HighsInt>& idx,
                         const std::vector<double>& val) {
        for (size_t k = 0; k < idx.size(); ++k)
          if (val[k] != 0.0) sdTplCoef[idx[k]][form] += val[k];
        ++form;
      };
      addForm(t.base_index, t.base_value);
      for (size_t li = 0; li < t.links.size(); ++li) {
        addForm(t.links[li].expr_index, t.links[li].expr_value);
        addForm(t.links[li].expr2_index, t.links[li].expr2_value);
        sdTplUcolLink.emplace(t.links[li].u_col, (HighsInt)li);
      }
    }
  }
}

bool HPresolve::sdTemplateVetoesMerge(
    const HighsPostsolveStack& postsolve_stack, HighsInt col,
    HighsInt duplicateCol, double colScale) {
  ensureSdTplVetoIndex();
  if (!sdTplVetoActive) return false;
  const HighsInt oc = postsolve_stack.getOrigColIndex(col);
  const HighsInt od = postsolve_stack.getOrigColIndex(duplicateCol);
  auto ic = sdTplCoef.find(oc);
  auto id = sdTplCoef.find(od);
  const bool c_u = sdTplUcolLink.count(oc) > 0;
  const bool d_u = sdTplUcolLink.count(od) > 0;
  const bool c_sup = ic != sdTplCoef.end() || c_u;
  const bool d_sup = id != sdTplCoef.end() || d_u;
  if (!c_sup && !d_sup) return false;  // pair foreign to the template
  // CHAIN rule: the pairwise rewrite captures the merged variable's own
  // recovery at merge time; a SECOND merge on the surviving slot poisons
  // that capture (dup-chained-merge), and no pairwise identity rescues a
  // chain -- veto.
  if (sdTplMergedSurvivor.count(oc) || sdTplMergedSurvivor.count(od)) {
    return true;
  }
  // PRE-MERGE TRANSFORM rule (review finding C1): a member that a
  // transformColumn already scaled/shifted makes the pair unrescuable --
  // the rewrite's captured merged variable would live in transformed
  // space while the substitution uses original-space coefficients.
  // Mirrors the map builder's z_ok invalidation exactly.
  if (sdTplTransformedCol.count(oc) || sdTplTransformedCol.count(od)) {
    return true;
  }
  // FORM proportionality: every form containing either member must contain
  // both with  c_od == colScale * c_oc  (same relative tolerance as the
  // rewrite check; an absent member counts as coefficient 0 and fails
  // against a nonzero partner).
  {
    auto coefOf = [&](decltype(ic) it, HighsInt f) -> double {
      if (it == sdTplCoef.end()) return 0.0;
      auto fit = it->second.find(f);
      return fit == it->second.end() ? 0.0 : fit->second;
    };
    std::set<HighsInt> forms;
    if (ic != sdTplCoef.end())
      for (const auto& t : ic->second) forms.insert(t.first);
    if (id != sdTplCoef.end())
      for (const auto& t : id->second) forms.insert(t.first);
    for (HighsInt f : forms) {
      const double a = coefOf(ic, f);
      const double b = coefOf(id, f);
      const double ref =
          std::max({std::abs(b), std::abs(colScale * a), 1.0});
      if (std::abs(b - colScale * a) > 1e-9 * ref) {
        return true;
      }
    }
  }
  // MULTIPLIER columns: a lambda merged with a non-lambda is unrecoverable
  // (the pair rewrite works on forms, not on the multiplier slot); two
  // lambdas merge into one link only when the links' expr forms close the
  // item-3 algebra  C_od-link == colScale * C_oc-link.
  if (c_u != d_u) {
    return true;
  }
  if (c_u && d_u) {
    const HighsLp::HighsSdTemplate& t =
        mipsolver->orig_model_->bilevel_.sd_template;
    const HighsLp::HighsSdLink& lp_ = t.links[sdTplUcolLink[oc]];
    const HighsLp::HighsSdLink& lq_ = t.links[sdTplUcolLink[od]];
    std::map<HighsInt, double> r1, r2;
    for (size_t k = 0; k < lp_.expr_index.size(); ++k)
      r1[lp_.expr_index[k]] += lp_.expr_value[k];
    for (size_t k = 0; k < lq_.expr_index.size(); ++k)
      r2[lq_.expr_index[k]] += lq_.expr_value[k];
    bool prop = true;
    for (const auto& kv1 : r1) {
      const HighsInt c = kv1.first;
      const double a1 = kv1.second;
      auto it2 = r2.find(c);
      const double a2 = it2 == r2.end() ? 0.0 : it2->second;
      const double ref =
          std::max({std::abs(a2), std::abs(colScale * a1), 1.0});
      if (std::abs(a2 - colScale * a1) > 1e-9 * ref) {
        prop = false;
        break;
      }
    }
    if (prop)
      for (const auto& kv2 : r2) {
        const HighsInt c = kv2.first;
        const double a2 = kv2.second;
        if (r1.count(c)) continue;
        if (std::abs(a2) > 1e-9 * std::max(std::abs(a2), 1.0)) {
          prop = false;
          break;
        }
      }
    if (!prop) {
      return true;
    }
  }
  // Allowed: the rescue paths can handle it.  Remember the SURVIVOR so a
  // later chain-forming merge on this slot is vetoed.  (Conservative if the
  // postsolve record ends up not being pushed -- vetoing more is sound.)
  sdTplMergedSurvivor.insert(oc);
  return false;
}

HPresolve::Result HPresolve::updateCliqueTableFixedCol(const HighsInt col,
                                                       const double val) {
  if (mipsolver == nullptr || !mipsolver->mipdata_->cliquesExtracted ||
      model->integrality_[col] == HighsVarType::kContinuous ||
      (val != 0.0 && val != 1.0)) {
    return Result::kOk;
  }
  std::vector<HighsCliqueTable::CliqueVar> impliedFixings;
  if (!presolveCliqueTable.fixCol(col, static_cast<bool>(val),
                                  impliedFixings)) {
    return Result::kPrimalInfeasible;
  }

  for (const HighsCliqueTable::CliqueVar& fixing : impliedFixings) {
    if (colDeleted[fixing.col]) continue;
    if (fixing.val < model->col_lower_[fixing.col] - primal_feastol ||
        fixing.val > model->col_upper_[fixing.col] + primal_feastol) {
      return Result::kPrimalInfeasible;
    }
    HPRESOLVE_CHECKED_CALL(changeColBounds(fixing.col, fixing.val, fixing.val));
  }
  return Result::kOk;
}

HPresolve::Result HPresolve::updateCliqueTableSubstituteCol(
    const HighsInt substCol, const HighsInt stayCol, const double offset,
    const double scale) {
  if (mipsolver == nullptr || !mipsolver->mipdata_->cliquesExtracted) {
    return Result::kOk;
  }
  bool isBinary =
      model->integrality_[substCol] != HighsVarType::kContinuous &&
      model->integrality_[stayCol] != HighsVarType::kContinuous &&
      model->col_lower_[substCol] == 0.0 && model->col_lower_[stayCol] == 0.0 &&
      model->col_upper_[substCol] == 1.0 && model->col_upper_[stayCol] == 1.0 &&
      ((offset == 0.0 && scale == 1.0) || (offset == 1.0 && scale == -1.0));

  if (!isBinary) return Result::kOk;

  HighsCliqueTable::CliqueVar replacement(
      stayCol, scale == 1.0 ? HighsInt{1} : HighsInt{0});
  std::vector<HighsCliqueTable::CliqueVar> impliedFixings;
  if (!presolveCliqueTable.substituteCol(substCol, replacement, impliedFixings))
    return Result::kPrimalInfeasible;

  for (HighsCliqueTable::CliqueVar& v : impliedFixings) {
    HighsInt col = static_cast<HighsInt>(v.col);
    double val = static_cast<double>(v.val);
    if (colDeleted[col]) continue;
    if (val < model->col_lower_[col] - primal_feastol ||
        val > model->col_upper_[col] + primal_feastol) {
      return Result::kPrimalInfeasible;
    }
    HPRESOLVE_CHECKED_CALL(changeColBounds(col, val, val));
  }
  return Result::kOk;
}

bool HPresolve::zeroRowActivityFeasible() const {
  // Check that zero row activity is feasible - called when reduced model
  // has no columns to assess whether the HighsModelStatus returned is
  // kOptimal or kInfeasible (as was required for 2326)
  for (HighsInt iRow = 0; iRow < model->num_row_; iRow++)
    if (model->row_lower_[iRow] > primal_feastol ||
        model->row_upper_[iRow] < -primal_feastol)
      return false;
  return true;
}

HighsInt HPresolve::debugGetCheckCol() const {
  const std::string check_col_name = "";  // c37";
  HighsInt check_col = -1;
  if (check_col_name == "") return check_col;
  if (model->col_names_.size()) {
    if (model->col_hash_.size() != static_cast<size_t>(model->num_col_))
      model->col_hash_.form(model->col_names_);
    auto search = model->col_hash_.name2index.find(check_col_name);
    if (search != model->col_hash_.name2index.end()) {
      check_col = search->second;
      assert(model->col_names_[check_col] == check_col_name);
    }
  }
  return check_col;
}

HighsInt HPresolve::debugGetCheckRow() const {
  const std::string check_row_name = "";  //"row_ekk_119";
  HighsInt check_row = -1;
  if (check_row_name == "") return check_row;
  if (model->row_names_.size()) {
    if (model->row_hash_.size() != static_cast<size_t>(model->num_row_))
      model->row_hash_.form(model->row_names_);
    auto search = model->row_hash_.name2index.find(check_row_name);
    if (search != model->row_hash_.name2index.end()) {
      check_row = search->second;
      assert(model->row_names_[check_row] == check_row_name);
    }
  }
  return check_row;
}

}  // namespace presolve
