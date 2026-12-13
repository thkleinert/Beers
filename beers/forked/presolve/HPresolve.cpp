/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/presolve/HPresolve.cpp; modified for Beers.
#include "presolve/HPresolve.h"

#include "beers/data/env_flag.hpp"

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
#include "Beers.h"
#include "io/BeersIO.h"
#include "lp_data/HConst.h"
#include "lp_data/HStruct.h"
#include "lp_data/BeersLpUtils.h"
#include "lp_data/BeersSolution.h"
#include "mip/BeersCliqueTable.h"
#include "mip/BeersImplications.h"
#include "mip/BeersMipSolverData.h"
#include "mip/BeersObjectiveFunction.h"
#include "beers/mip/SdRootAggregate.h"
#include "beers/presolve/PresolveTiming.h"
#include "mip/MipTimer.h"
#include "presolve/BeersPostsolveStack.h"
#include "util/HFactor.h"
#include "util/BeersCDouble.h"
#include "util/BeersIntegers.h"
#include "util/BeersLinearSumBounds.h"
#include "util/BeersMemoryAllocation.h"
#include "util/BeersSplay.h"
#include "util/BeersUtils.h"

using namespace beers::mip;

#define ENABLE_SPARSIFY_FOR_LP 0

#define HPRESOLVE_CHECKED_CALL(presolveCall)                           \
  do {                                                                 \
    HPresolve::Result __result = presolveCall;                         \
    if (__result != presolve::HPresolve::Result::kOk) return __result; \
  } while (0)

namespace presolve {

#ifndef NDEBUG
void HPresolve::debugPrintRow(BeersPostsolveStack& postsolve_stack,
                              BeersInt row) {
  printf("(row %" BEERSINT_FORMAT ") %.15g (impl: %.15g) <= ",
         postsolve_stack.getOrigRowIndex(row), model->row_lower_[row],
         impliedRowBounds.getSumLower(row));

  for (const BeersSliceNonzero& nonzero : getSortedRowVector(row)) {
    // for (BeersInt rowiter = rowhead[row]; rowiter != -1; rowiter =
    // ARnext[rowiter]) {
    char colchar =
        model->integrality_[nonzero.index()] == BeersVarType::kInteger ? 'y'
                                                                       : 'x';
    char signchar = nonzero.value() < 0 ? '-' : '+';
    printf("%c%g %c%" BEERSINT_FORMAT " ", signchar, std::abs(nonzero.value()),
           colchar, postsolve_stack.getOrigColIndex(nonzero.index()));
  }

  printf("<= %.15g (impl: %.15g)\n", model->row_upper_[row],
         impliedRowBounds.getSumUpper(row));
}
#endif

namespace {
// Per-call anatomy of detectParallelRowsAndCols (env BEERS_PRC_STATS): where the
// time goes (column side vs row side vs the two hash-build passes), how large
// the hash buckets get, how many candidate pairs are actually compared, and how
// many of those comparisons are refused up front by a guard rather than by a
// genuine parallelism failure.
struct ParallelRCStats {
  bool enabled = std::getenv("BEERS_PRC_STATS") != nullptr;
  int calls = 0;
  // per-call fields, reset in start()
  double t0 = 0.0, tHash = 0.0, tCol = 0.0, tRow = 0.0;
  double tAlloc = 0.0, tPass1 = 0.0, tPass2 = 0.0, tPow = 0.0;
  int64_t colsSeen = 0, colCands = 0, colBucketMax = 0, colRefusedMember = 0,
          colRefusedSize = 0, colParallelChecks = 0, colFindNz = 0,
          colSuccess = 0, colMemberSkipped = 0;
  int64_t rowsSeen = 0, rowCands = 0, rowBucketMax = 0, rowRefusedSize = 0,
          rowParallelChecks = 0, rowFindNz = 0, rowSuccess = 0,
          rowMemberSkipped = 0;
  int64_t rowRefusedSingletonRule = 0, rowRefusedLpBasis = 0,
          rowPureSingleton = 0, rowMaxBucketCore = -1;
  // Change witness vs the previous call on the SAME HPresolve object: the
  // hashes are a pure function of the row/column's own nonzeros (plus the
  // singleton status of the columns it meets), so comparing them against the
  // previous call's is an exact test of "did this row/column change".
  const void* owner = nullptr;
  int64_t prevNumRow = -1, prevNumCol = -1;
  std::vector<std::uint64_t> prevRowHash, prevColHash;
  bool haveWitness = false;
  int64_t rowsCmp = 0, rowsSame = 0, colsCmp = 0, colsSame = 0;
  int64_t nnzTotal = 0, nnzChangedRows = 0, nnzComplRow = 0, nnzMemberCol = 0;
  // reductions achieved by the whole call (not just bucket merges)
  int64_t delRowsCall = 0, delColsCall = 0;
  double now() const {
    return std::chrono::duration<double>(
               std::chrono::steady_clock::now().time_since_epoch())
        .count();
  }
  void start() {
    if (!enabled) return;
    ++calls;
    tHash = tCol = tRow = tAlloc = tPass1 = tPass2 = tPow = 0.0;
    colsSeen = colCands = colBucketMax = colRefusedMember = colRefusedSize =
        colParallelChecks = colFindNz = colSuccess = colMemberSkipped = 0;
    rowsSeen = rowCands = rowBucketMax = rowRefusedSize = rowParallelChecks =
        rowFindNz = rowSuccess = rowMemberSkipped = 0;
    rowRefusedSingletonRule = rowRefusedLpBasis = rowPureSingleton = 0;
    rowMaxBucketCore = -1;
    rowsCmp = rowsSame = colsCmp = colsSame = 0;
    nnzTotal = nnzChangedRows = nnzComplRow = nnzMemberCol = 0;
    delRowsCall = delColsCall = 0;
    haveWitness = false;
    t0 = now();
  }
  void report(int64_t numCol, int64_t numRow) const {
    if (!enabled) return;
    fprintf(stderr,
            "[prc #%d] hash %.3fs (alloc %.3fs, pass1 %.3fs, pow %.3fs, "
            "pass2 %.3fs) | "
            "cols %.3fs | rows %.3fs\n"
            "[prc #%d]  COL live %lld (member-skipped %lld) cands %lld "
            "(max bucket %lld, mean %.2f) refused: member %lld size %lld | "
            "parallel-checks %lld findNz %lld | reductions %lld\n"
            "[prc #%d]  ROW live %lld (member-skipped %lld, pure-singleton "
            "%lld) cands %lld (max bucket %lld [core %lld], mean %.2f) "
            "refused: size %lld singleton-rule %lld lp-basis %lld | "
            "parallel-checks %lld findNz %lld | reductions %lld\n",
            calls, tHash, tAlloc, tPass1, tPow, tPass2, tCol, tRow, calls,
            (long long)colsSeen,
            (long long)colMemberSkipped, (long long)colCands,
            (long long)colBucketMax,
            colsSeen ? (double)colCands / (double)colsSeen : 0.0,
            (long long)colRefusedMember, (long long)colRefusedSize,
            (long long)colParallelChecks, (long long)colFindNz,
            (long long)colSuccess, calls, (long long)rowsSeen,
            (long long)rowMemberSkipped, (long long)rowPureSingleton,
            (long long)rowCands, (long long)rowBucketMax,
            (long long)rowMaxBucketCore,
            rowsSeen ? (double)rowCands / (double)rowsSeen : 0.0,
            (long long)rowRefusedSize, (long long)rowRefusedSingletonRule,
            (long long)rowRefusedLpBasis, (long long)rowParallelChecks,
            (long long)rowFindNz, (long long)rowSuccess);
    fprintf(stderr,
            "[prc #%d]  CHANGE nnz %lld (compl-row %lld, member-col %lld) | "
            "witness %s rows %lld/%lld unchanged, cols %lld/%lld unchanged, "
            "nnz in changed rows %lld | call deletions: rows %lld cols %lld\n",
            calls, (long long)nnzTotal, (long long)nnzComplRow,
            (long long)nnzMemberCol, haveWitness ? "yes" : "no",
            (long long)rowsSame, (long long)rowsCmp, (long long)colsSame,
            (long long)colsCmp, (long long)nnzChangedRows,
            (long long)delRowsCall, (long long)delColsCall);
    (void)numCol;
    (void)numRow;
  }
};
ParallelRCStats prcStats;
}  // namespace

bool HPresolve::okSetInput(BeersLp& model_, const BeersOptions& options_,
                           const BeersInt presolve_reduction_limit,
                           BeersTimer* timer) {
  model = &model_;
  options = &options_;
  this->timer = timer;
  // Times the construction of the internal matrix representation (splay row
  // trees + column lists + activity bookkeeping).  The row/col/nnz columns of
  // this phase are meaningless (nothing is reduced here) -- read only its
  // wall clock.
  numDeletedRows = 0;
  numDeletedCols = 0;
  BEERS_PHASE_SCOPE(kPhSetInput);

  if (!okResize(colLowerSource, model->num_col_, BeersInt{-1})) return false;
  if (!okResize(colUpperSource, model->num_col_, BeersInt{-1})) return false;
  if (!okResize(implColLower, model->num_col_, -kBeersInf)) return false;
  if (!okResize(implColUpper, model->num_col_, kBeersInf)) return false;
  if (!okResize(colImplSourceByRow, model->num_row_)) return false;
  if (!okResize(implRowDualSourceByCol, model->num_col_)) return false;
  if (!okResize(rowDualLower, model->num_row_, -kBeersInf)) return false;
  if (!okResize(rowDualUpper, model->num_row_, kBeersInf)) return false;
  if (!okResize(implRowDualLower, model->num_row_, -kBeersInf)) return false;
  if (!okResize(implRowDualUpper, model->num_row_, kBeersInf)) return false;
  if (!okResize(rowDualUpperSource, model->num_row_, BeersInt{-1}))
    return false;
  if (!okResize(rowDualLowerSource, model->num_row_, BeersInt{-1}))
    return false;

  for (BeersInt i = 0; i != model->num_row_; ++i) {
    if (model->row_lower_[i] == -kBeersInf) rowDualUpper[i] = 0;
    if (model->row_upper_[i] == kBeersInf) rowDualLower[i] = 0;
  }

  if (mipsolver == nullptr) {
    primal_feastol = options->primal_feasibility_tolerance;
    model->integrality_.assign(model->num_col_, BeersVarType::kContinuous);
  } else
    primal_feastol = options->mip_feasibility_tolerance;

  // Round the integer column bounds before the matrix build below sums them
  // into the row activity bounds (upstream HiGHS PR 3272).  A crossing it
  // finds is reported by the second call in HPresolve::presolve.
  checkOriginalModelBounds();

  if (model_.a_matrix_.isRowwise()) {
    // Does this even happen?
    assert(model_.a_matrix_.isColwise());
    if (!okFromCSR(model->a_matrix_.value_, model->a_matrix_.index_,
                   model->a_matrix_.start_))
      return false;
  } else {
    if (!okFromCSC(model->a_matrix_.value_, model->a_matrix_.index_,
                   model->a_matrix_.start_))
      return false;
  }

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
  colPairIndexValid = false;
  if (!model->bilevel_.pairs.empty()) {
    if (!okResize(colComplMember, model->num_col_)) return false;
    if (!okResize(colBoundPairPrimal, model->num_col_)) return false;
    for (const auto& pair : model->bilevel_.pairs) {
      const BeersInt s_col = pair.first, lam_col = pair.second;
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
      if (lam_col >= 0 && lam_col < model->num_col_) colComplMember[lam_col] = 1;
    }
  }
  // Row-based complementarity pairs (row_i, lambda_i): protect both the row
  // (branched on -- forced active) and its dual column from presolve removal.
  if (!model->bilevel_.row_pairs.empty()) {
    if (!okResize(rowComplMember, model->num_row_)) return false;
    if (!okResize(colComplMember, model->num_col_)) return false;
    if (!okResize(rowComplDual, model->num_row_)) return false;
    std::fill(rowComplDual.begin(), rowComplDual.end(), BeersInt{-1});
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
  numDeletedCols = 0;
  numDeletedRows = 0;
  // initialize substitution opportunities
  for (BeersInt row = 0; row != model->num_row_; ++row) {
    if (!isDualImpliedFree(row)) continue;
    if (isComplRow(row)) continue;  // never substitute through a complementarity row
    for (const BeersSliceNonzero& nonzero : getRowVector(row)) {
      if (isImpliedFree(nonzero.index()))
        substitutionOpportunities.emplace_back(row, nonzero.index());
    }
  }
  // Take value passed in as reduction limit, allowing different
  // values to be used for initial presolve, and after restart
  reductionLimit =
      presolve_reduction_limit < 0 ? kBeersSize_tInf : presolve_reduction_limit;
  if (options->presolve != kBeersOffString &&
      reductionLimit < kBeersSize_tInf) {
    beersLogDev(options->log_options, BeersLogType::kInfo,
                "HPresolve::okSetInput reductionLimit = %d\n",
                static_cast<int>(reductionLimit));
  }
  return true;
}

// for MIP presolve
bool HPresolve::okSetInput(BeersMipSolver& mipsolver,
                           const BeersInt presolve_reduction_limit) {
  this->mipsolver = &mipsolver;

  // Orig-space mask of the follower's free duals (complFreeDualUbPass),
  // read from orig_model_ -- never from the presolved copy -- and refused
  // on a width mismatch.  A sub-MIP never sees the list (loadModel clears
  // bilevel_, runMipPresolve clears it off presolvedModel), so the mask
  // stays empty there, as for any plain MIP.
  complFreeDualOrig_.clear();
  {
    const BeersLp& om = *mipsolver.orig_model_;
    const auto& fd = om.bilevel_.follower_free_duals;
    if (!fd.empty() && fd.published_num_col == om.num_col_) {
      complFreeDualOrig_.assign(om.num_col_, 0);
      for (const BeersInt c : fd.cols)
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

  return okSetInput(mipsolver.mipdata_->presolvedModel, *mipsolver.options_mip_,
                    presolve_reduction_limit, &mipsolver.timer_);
}

bool HPresolve::rowCoefficientsIntegral(BeersInt row, double scale) const {
  for (const BeersSliceNonzero& nz : getRowVector(row)) {
    if (fractionality(nz.value() * scale) > options->small_matrix_value)
      return false;
  }

  return true;
}

bool HPresolve::isLowerImplied(BeersInt col) const {
  return (model->col_lower_[col] == -kBeersInf ||
          implColLower[col] >= model->col_lower_[col] - primal_feastol);
}

bool HPresolve::isLowerStrictlyImplied(BeersInt col, double* tolerance) const {
  return (model->col_lower_[col] == -kBeersInf ||
          implColLower[col] >
              model->col_lower_[col] +
                  (tolerance != nullptr ? *tolerance : primal_feastol));
}

bool HPresolve::isUpperImplied(BeersInt col) const {
  return (model->col_upper_[col] == kBeersInf ||
          implColUpper[col] <= model->col_upper_[col] + primal_feastol);
}

bool HPresolve::isUpperStrictlyImplied(BeersInt col, double* tolerance) const {
  return (model->col_upper_[col] == kBeersInf ||
          implColUpper[col] <
              model->col_upper_[col] -
                  (tolerance != nullptr ? *tolerance : primal_feastol));
}

bool HPresolve::isStrictlyImpliedForDual(BeersInt col,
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

bool HPresolve::isImpliedFree(BeersInt col) const {
  return isLowerImplied(col) && isUpperImplied(col);
}

bool HPresolve::isDualImpliedFree(BeersInt row) const {
  return isEquation(row) ||
         (model->row_upper_[row] != kBeersInf &&
          implRowDualUpper[row] <= options->dual_feasibility_tolerance) ||
         (model->row_lower_[row] != -kBeersInf &&
          implRowDualLower[row] >= -options->dual_feasibility_tolerance);
}

void HPresolve::dualImpliedFreeGetRhsAndRowType(
    BeersInt row, double& rhs, BeersPostsolveStack::RowType& rowType,
    bool relaxRowDualBounds) {
  assert(isDualImpliedFree(row));
  if (isEquation(row)) {
    rowType = BeersPostsolveStack::RowType::kEq;
    rhs = model->row_upper_[row];
  } else if (model->row_upper_[row] != kBeersInf &&
             implRowDualUpper[row] <= options->dual_feasibility_tolerance) {
    rowType = BeersPostsolveStack::RowType::kLeq;
    rhs = model->row_upper_[row];
    if (relaxRowDualBounds) changeRowDualUpper(row, kBeersInf);
  } else {
    rowType = BeersPostsolveStack::RowType::kGeq;
    rhs = model->row_lower_[row];
    if (relaxRowDualBounds) changeRowDualLower(row, -kBeersInf);
  }
}

bool HPresolve::isEquation(BeersInt row) const {
  return (model->row_lower_[row] == model->row_upper_[row]);
}

bool HPresolve::isRanged(BeersInt row) const {
  return (model->row_lower_[row] != -kBeersInf &&
          model->row_upper_[row] != kBeersInf);
}

bool HPresolve::isRedundant(BeersInt row) const {
  return (impliedRowBounds.getSumLower(row) >=
              model->row_lower_[row] - primal_feastol &&
          impliedRowBounds.getSumUpper(row) <=
              model->row_upper_[row] + primal_feastol);
}

bool HPresolve::yieldsImpliedLowerBound(BeersInt row, double val) const {
  return ((val < 0 && model->row_upper_[row] != kBeersInf) ||
          (val > 0 && model->row_lower_[row] != -kBeersInf));
}

bool HPresolve::yieldsImpliedUpperBound(BeersInt row, double val) const {
  return yieldsImpliedLowerBound(row, -val);
}

bool HPresolve::isImpliedEquationAtLower(BeersInt row) const {
  // if the implied lower bound on a row dual is strictly positive then the row
  // is an implied equation (using its lower bound) due to complementary
  // slackness
  return model->row_lower_[row] != -kBeersInf &&
         implRowDualLower[row] > options->dual_feasibility_tolerance;
}

bool HPresolve::isImpliedEquationAtUpper(BeersInt row) const {
  // if the implied upper bound on a row dual is strictly negative then the row
  // is an implied equation (using its upper bound) due to complementary
  // slackness
  return model->row_upper_[row] != kBeersInf &&
         implRowDualUpper[row] < -options->dual_feasibility_tolerance;
}

HPresolve::StatusResult HPresolve::isImpliedIntegral(BeersInt col) {
  // check if the integer constraint on a variable is implied by the model
  assert(model->integrality_[col] == BeersVarType::kInteger);

  bool runDualDetection = true;

  for (const BeersSliceNonzero& nz : getColumnVector(col)) {
    // if not all other columns are integer, skip row and also do not try the
    // dual detection in the second loop as it must hold for all rows
    if (rowsize[nz.index()] < 2 ||
        rowsizeInteger[nz.index()] < rowsize[nz.index()]) {
      runDualDetection = false;
      continue;
    }

    // Dual-implied equation substitution is unsound under complementarity
    // (see checkUpdateColImpliedBounds); fall back to the honest row bounds so
    // that rowUpper == rowLower below means a GENUINE equation.  This path is
    // the sharpest of the three: a fractionality mismatch on a merely
    // dual-implied "equation" would return kPrimalInfeasible for the whole
    // model.
    const bool dual_implied_ok = !dualReductionsBanned();
    double rowLower = (dual_implied_ok && isImpliedEquationAtUpper(nz.index()))
                          ? model->row_upper_[nz.index()]
                          : model->row_lower_[nz.index()];

    double rowUpper = (dual_implied_ok && isImpliedEquationAtLower(nz.index()))
                          ? model->row_lower_[nz.index()]
                          : model->row_upper_[nz.index()];

    if (rowUpper == rowLower) {
      // if there is an equation the dual detection does not need to be tried
      runDualDetection = false;
      double scale = 1.0 / nz.value();

      if (!rowCoefficientsIntegral(nz.index(), scale)) continue;

      if (fractionality(rowLower * scale) > primal_feastol)
        return StatusResult(Result::kPrimalInfeasible);

      return StatusResult(true);
    }
  }

  if (!runDualDetection) return StatusResult(false);

  // The detection below rounds the sides of every row of the column.  A
  // complementarity row keeps its sides: rounding changes the row's slack
  // (a slack point can turn tight), and the pair measures its residual from
  // that slack.  Callers reach this loop under complementarity only through
  // a non-equation pivot row, which they exclude; the check makes the rule
  // hold here regardless of the caller.
  for (const BeersSliceNonzero& nz : getColumnVector(col))
    if (isComplRow(nz.index())) return StatusResult(false);

  for (const BeersSliceNonzero& nz : getColumnVector(col)) {
    double scale = 1.0 / nz.value();
    // if row coefficients are not integral, variable is not (implied) integral
    if (!rowCoefficientsIntegral(nz.index(), scale)) return StatusResult(false);
    if (model->row_upper_[nz.index()] != kBeersInf) {
      // right-hand side: scale, round down and unscale again
      double rUpper =
          std::abs(nz.value()) *
          std::floor(model->row_upper_[nz.index()] * std::abs(scale) +
                     primal_feastol);
      // check if modification is large enough
      if (std::abs(model->row_upper_[nz.index()] - rUpper) >
          options->small_matrix_value) {
        // update right-hand side and mark row as changed
        model->row_upper_[nz.index()] = rUpper;
        markChangedRow(nz.index());
      }
    }
    if (model->row_lower_[nz.index()] != -kBeersInf) {
      // left-hand side: scale, round up and unscale again
      double rLower =
          std::abs(nz.value()) *
          std::ceil(model->row_lower_[nz.index()] * std::abs(scale) -
                    primal_feastol);
      // check if modification is large enough
      if (std::abs(model->row_lower_[nz.index()] - rLower) >
          options->small_matrix_value) {
        // update left-hand side and mark row as changed
        model->row_lower_[nz.index()] = rLower;
        markChangedRow(nz.index());
      }
    }
  }

  return StatusResult(true);
}

HPresolve::StatusResult HPresolve::isImpliedInteger(BeersInt col) const {
  // check if a continuous variable is implied integer
  assert(model->integrality_[col] == BeersVarType::kContinuous);

  bool runDualDetection = true;

  for (const BeersSliceNonzero& nz : getColumnVector(col)) {
    // if not all other columns are integer, skip row and also do not try the
    // dual detection in the second loop as it must hold for all rows
    if (rowsize[nz.index()] < 2 ||
        rowsizeInteger[nz.index()] + rowsizeImplInt[nz.index()] <
            rowsize[nz.index()] - 1) {
      runDualDetection = false;
      continue;
    }

    // Dual-implied equation substitution is unsound under complementarity
    // (see checkUpdateColImpliedBounds); use the honest row bounds so that
    // rowUpper == rowLower below means a GENUINE equation.  Otherwise a
    // continuous column can be declared implied-integer off a tightness that
    // only holds on the LP's optimal face.
    const bool dual_implied_ok = !dualReductionsBanned();
    double rowLower = (dual_implied_ok && isImpliedEquationAtUpper(nz.index()))
                          ? model->row_upper_[nz.index()]
                          : model->row_lower_[nz.index()];

    double rowUpper = (dual_implied_ok && isImpliedEquationAtLower(nz.index()))
                          ? model->row_lower_[nz.index()]
                          : model->row_upper_[nz.index()];

    if (rowUpper == rowLower) {
      // if there is an equation the dual detection does not need to be tried
      runDualDetection = false;
      double scale = 1.0 / nz.value();

      if (fractionality(rowLower * scale) > primal_feastol) continue;

      if (!rowCoefficientsIntegral(nz.index(), scale)) continue;

      return StatusResult(true);
    }
  }

  // The dual detection below only shows that SOME optimal solution has the
  // column integral (an existence argument); the capacity guard (#182)
  // refuses it.
  if (capacityGuard()) return StatusResult(false);

  if (!runDualDetection) return StatusResult(false);

  if ((model->col_lower_[col] != -kBeersInf &&
       fractionality(model->col_lower_[col]) > options->small_matrix_value) ||
      (model->col_upper_[col] != kBeersInf &&
       fractionality(model->col_upper_[col]) > options->small_matrix_value))
    return StatusResult(false);

  for (const BeersSliceNonzero& nz : getColumnVector(col)) {
    double scale = 1.0 / nz.value();
    if (model->row_upper_[nz.index()] != kBeersInf &&
        fractionality(model->row_upper_[nz.index()] * scale) > primal_feastol)
      return StatusResult(false);

    if (model->row_lower_[nz.index()] != -kBeersInf &&
        fractionality(model->row_lower_[nz.index()] * scale) > primal_feastol)
      return StatusResult(false);

    if (!rowCoefficientsIntegral(nz.index(), scale)) return StatusResult(false);
  }

  return StatusResult(true);
}

HPresolve::StatusResult HPresolve::convertImpliedInteger(BeersInt col,
                                                         BeersInt row,
                                                         bool skipInputChecks) {
  // return if column was deleted
  if (colDeleted[col]) return StatusResult(false);

  // Never convert a complementarity pair member.  Implicit-integer columns
  // may later be shifted by transformColumn with a nonzero offset (see
  // colPresolve), which moves the member's zero point: the stored pair would
  // then encode (s - lb)*lambda = 0 instead of s*lambda = 0.  This guard must
  // sit above the skipInputChecks early-out because some callers bypass the
  // input checks entirely.
  if (isComplMember(col)) return StatusResult(false);

  // return if column is not continuous or cannot be converted to an implied
  // integer
  if (!skipInputChecks) {
    if (model->integrality_[col] != BeersVarType::kContinuous)
      return StatusResult(false);
    StatusResult impliedInteger = isImpliedInteger(col);
    if (!impliedInteger) return impliedInteger;
  }

  // convert to implied integer
  model->integrality_[col] = BeersVarType::kImplicitInteger;
  complC5TouchCol(col);

  if (row != -1) {
    // use row index supplied by caller (e.g. singleton)
    ++rowsizeImplInt[row];
  } else {
    // iterate over rows
    for (const BeersSliceNonzero& nonzero : getColumnVector(col))
      ++rowsizeImplInt[nonzero.index()];
  }

  // Potentially strengthen existing bound using implied bounds
  // If not done then there may be a stronger fractional
  // implied bound for a non-continuous column, which causes
  // errors in rules downstream that assume integrality.
  // changeColBounds will perform rounding
  double newLower = model->col_lower_[col];
  double newUpper = model->col_upper_[col];
  if (implColLower[col] > newLower + primal_feastol)
    newLower = implColLower[col];
  if (implColUpper[col] < newUpper - primal_feastol)
    newUpper = implColUpper[col];
  // round and update bounds
  return StatusResult(changeColBounds(col, newLower, newUpper));
}

void HPresolve::link(BeersInt pos) {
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
  auto get_row_left = [&](BeersInt pos) -> BeersInt& { return ARleft[pos]; };
  auto get_row_right = [&](BeersInt pos) -> BeersInt& { return ARright[pos]; };
  auto get_row_key = [&](BeersInt pos) { return Acol[pos]; };
  beers_splay_link(pos, rowroot[Arow[pos]], get_row_left, get_row_right,
                   get_row_key);

  impliedRowBounds.add(Arow[pos], Acol[pos], Avalue[pos]);
  impliedDualRowBounds.add(Acol[pos], Arow[pos], Avalue[pos]);
  ++rowsize[Arow[pos]];
  if (model->integrality_[Acol[pos]] == BeersVarType::kInteger)
    ++rowsizeInteger[Arow[pos]];
  else if (model->integrality_[Acol[pos]] == BeersVarType::kImplicitInteger)
    ++rowsizeImplInt[Arow[pos]];
}

void HPresolve::unlink(BeersInt pos) {
  ++matrix_edits_;
  if (complTimingEnabled) ++complTiming.nUnlink;
  complC5TouchRow(Arow[pos]);
  complC5TouchCol(Acol[pos]);
  BeersInt next = Anext[pos];
  BeersInt prev = Aprev[pos];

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

    impliedDualRowBounds.remove(Acol[pos], Arow[pos], Avalue[pos]);
  }

  auto get_row_left = [&](BeersInt pos) -> BeersInt& { return ARleft[pos]; };
  auto get_row_right = [&](BeersInt pos) -> BeersInt& { return ARright[pos]; };
  auto get_row_key = [&](BeersInt pos) { return Acol[pos]; };
  beers_splay_unlink(pos, rowroot[Arow[pos]], get_row_left, get_row_right,
                     get_row_key);
  --rowsize[Arow[pos]];
  if (model->integrality_[Acol[pos]] == BeersVarType::kInteger)
    --rowsizeInteger[Arow[pos]];
  else if (model->integrality_[Acol[pos]] == BeersVarType::kImplicitInteger)
    --rowsizeImplInt[Arow[pos]];

  if (!rowDeleted[Arow[pos]]) {
    if (rowsize[Arow[pos]] == 1)
      singletonRows.push_back(Arow[pos]);
    else
      markChangedRow(Arow[pos]);
    impliedRowBounds.remove(Arow[pos], Acol[pos], Avalue[pos]);
  }

  // remove implied bounds on row duals that where implied by this column's dual
  // constraint
  resetRowDualImpliedBoundsDerivedFromCol(Acol[pos]);

  // remove implied bounds on columns that where implied by this row
  resetColImpliedBoundsDerivedFromRow(Arow[pos]);

  // modifications to row invalidate lifting opportunities
  clearLiftingOpportunities(Arow[pos]);

  // remove non-zero
  Avalue[pos] = 0;

  freeslots.push_back(pos);
}

void HPresolve::markChangedRow(BeersInt row) {
  complC5TouchRow(row);
  if (!changedRowFlag[row]) {
    changedRowIndices.push_back(row);
    changedRowFlag[row] = true;
  }
  singleEquationChecked[row] = false;
}

void HPresolve::markChangedCol(BeersInt col) {
  complC5TouchCol(col);
  if (!changedColFlag[col]) {
    changedColIndices.push_back(col);
    changedColFlag[col] = true;
  }
}

double HPresolve::getMaxAbsColVal(BeersInt col) const {
  double maxVal = 0.0;

  for (const auto& nz : getColumnVector(col))
    maxVal = std::max(std::abs(nz.value()), maxVal);

  return maxVal;
}

double HPresolve::getMaxAbsRowVal(BeersInt row) const {
  double maxVal = 0.0;

  for (const auto& nz : getRowVector(row))
    maxVal = std::max(std::abs(nz.value()), maxVal);

  return maxVal;
}

bool HPresolve::checkUpdateRowDualImpliedBounds(BeersInt col,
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
      isStrictlyImpliedForDual(col, true) ? model->col_cost_[col] : -kBeersInf;

  double myDualRowUpper =
      isStrictlyImpliedForDual(col, false) ? model->col_cost_[col] : kBeersInf;

  if (dualRowLower != nullptr) *dualRowLower = myDualRowLower;
  if (dualRowUpper != nullptr) *dualRowUpper = myDualRowUpper;

  return (myDualRowLower != -kBeersInf &&
          impliedDualRowBounds.getNumInfSumUpperOrig(col) <= 1) ||
         (myDualRowUpper != kBeersInf &&
          impliedDualRowBounds.getNumInfSumLowerOrig(col) <= 1);
}

void HPresolve::updateRowDualImpliedBounds(BeersInt row, BeersInt col,
                                           double val) {
  // propagate implied row dual bound
  double dualRowLower, dualRowUpper;
  if (!checkUpdateRowDualImpliedBounds(col, &dualRowLower, &dualRowUpper))
    return;

  const double threshold = 1000 * options->dual_feasibility_tolerance;

  auto checkImpliedBound = [&](BeersInt row, BeersInt col, double val,
                               double dualRowBnd, double residualAct,
                               BeersInt direction) {
    if (direction * residualAct <= -kBeersInf) return;
    double impliedBound = static_cast<double>(
        (static_cast<BeersCDouble>(dualRowBnd) - residualAct) / val);

    if (std::abs(impliedBound) * kBeersTiny >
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

  if (dualRowUpper != kBeersInf)
    checkImpliedBound(
        row, col, val, dualRowUpper,
        impliedDualRowBounds.getResidualSumLowerOrig(col, row, val),
        BeersInt{1});

  if (dualRowLower != -kBeersInf)
    checkImpliedBound(
        row, col, val, dualRowLower,
        impliedDualRowBounds.getResidualSumUpperOrig(col, row, val),
        BeersInt{-1});
}

void HPresolve::updateRowDualImpliedBounds(BeersInt col) {
  // update dual implied bounds of all rows in given column
  assert(col >= 0 && col < model->num_col_);
  if (!checkUpdateRowDualImpliedBounds(col)) return;
  for (const BeersSliceNonzero& nonzero : getColumnVector(col))
    updateRowDualImpliedBounds(nonzero.index(), col, nonzero.value());
}

bool HPresolve::checkUpdateColImpliedBounds(BeersInt row, double* rowLower,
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
  const bool dual_implied_ok = !dualReductionsBanned();
  double myRowLower = (dual_implied_ok && isImpliedEquationAtUpper(row))
                          ? model->row_upper_[row]
                          : model->row_lower_[row];
  double myRowUpper = (dual_implied_ok && isImpliedEquationAtLower(row))
                          ? model->row_lower_[row]
                          : model->row_upper_[row];
  assert(myRowLower != kBeersInf);
  assert(myRowUpper != -kBeersInf);

  if (rowLower != nullptr) *rowLower = myRowLower;
  if (rowUpper != nullptr) *rowUpper = myRowUpper;

  return (myRowLower != -kBeersInf &&
          impliedRowBounds.getNumInfSumUpperOrig(row) <= 1) ||
         (myRowUpper != kBeersInf &&
          impliedRowBounds.getNumInfSumLowerOrig(row) <= 1);
}

HPresolve::Result HPresolve::updateColImpliedBounds(BeersInt row, BeersInt col,
                                                    double val) {
  // propagate implied column bound upper bound if row has an upper bound
  double rowLower, rowUpper;
  if (!checkUpdateColImpliedBounds(row, &rowLower, &rowUpper))
    return Result::kOk;

  const double threshold = 1000 * primal_feastol;

  auto checkImpliedBound = [&](BeersInt row, BeersInt col, double val,
                               double rowBnd, double residualAct,
                               BeersInt direction) {
    if (direction * residualAct <= -kBeersInf) return Result::kOk;
    double impliedBound = static_cast<double>(
        (static_cast<BeersCDouble>(rowBnd) - residualAct) / val);

    if (std::abs(impliedBound) * kBeersTiny > primal_feastol)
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
          ((model->integrality_[col] != BeersVarType::kContinuous &&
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
          ((model->integrality_[col] != BeersVarType::kContinuous &&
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

  if (rowUpper != kBeersInf)
    HPRESOLVE_CHECKED_CALL(checkImpliedBound(
        row, col, val, rowUpper,
        impliedRowBounds.getResidualSumLowerOrig(row, col, val), BeersInt{1}));

  if (rowLower != -kBeersInf)
    HPRESOLVE_CHECKED_CALL(checkImpliedBound(
        row, col, val, rowLower,
        impliedRowBounds.getResidualSumUpperOrig(row, col, val), BeersInt{-1}));

  return Result::kOk;
}

HPresolve::Result HPresolve::updateColImpliedBounds(BeersInt row) {
  // update implied bounds of all columns in given row
  assert(row >= 0 && row < model->num_row_);
  if (!checkUpdateColImpliedBounds(row)) return Result::kOk;
  if (complTimingEnabled) {
    ++complTiming.nUpdColImplRows;
    complTiming.nUpdColImplNz += (int64_t)rowsize[row];
  }
  for (const BeersSliceNonzero& nonzero : getRowVector(row))
    HPRESOLVE_CHECKED_CALL(
        updateColImpliedBounds(row, nonzero.index(), nonzero.value()));
  return Result::kOk;
}

void HPresolve::resetColImpliedBounds(BeersInt col, BeersInt row) {
  assert(row == -1 || colLowerSource[col] == row || colUpperSource[col] == row);
  if (!colDeleted[col]) {
    // set implied bounds to infinite values if (1) they were deduced from the
    // given row or (2) no row was given
    if (colLowerSource[col] != -1 && (row == -1 || colLowerSource[col] == row))
      changeImplColLower(col, -kBeersInf, -1);
    if (colUpperSource[col] != -1 && (row == -1 || colUpperSource[col] == row))
      changeImplColUpper(col, kBeersInf, -1);
  } else if (row != -1 && !rowDeleted[row]) {
    // remove column from row-wise implied bound storage
    colImplSourceByRow[row].erase(col);
  }
}

void HPresolve::resetRowDualImpliedBounds(BeersInt row, BeersInt col) {
  assert(col == -1 || rowDualLowerSource[row] == col ||
         rowDualUpperSource[row] == col);
  if (!rowDeleted[row]) {
    // set implied bounds to infinite values if (1) they were deduced from the
    // given column or (2) no column was given
    if (rowDualLowerSource[row] != -1 &&
        (col == -1 || rowDualLowerSource[row] == col))
      changeImplRowDualLower(row, -kBeersInf, -1);
    if (rowDualUpperSource[row] != -1 &&
        (col == -1 || rowDualUpperSource[row] == col))
      changeImplRowDualUpper(row, kBeersInf, -1);
  } else if (col != -1 && !colDeleted[col]) {
    // remove row from column-wise implied bound storage
    implRowDualSourceByCol[col].erase(row);
  }
}

void HPresolve::resetColImpliedBoundsDerivedFromRow(BeersInt row) {
  // reset implied column bounds affected by a modification in a row
  // (removed / added non-zeros, etc.)
  if (colImplSourceByRow[row].empty()) return;
  std::set<BeersInt> affectedCols;
  affectedCols.swap(colImplSourceByRow[row]);
  for (const BeersInt& col : affectedCols) {
    // set implied bounds to infinite values if they were deduced from the
    // given row
    resetColImpliedBounds(col, row);
  }
}

void HPresolve::resetRowDualImpliedBoundsDerivedFromCol(BeersInt col) {
  // reset implied row dual bounds affected by a modification in a column
  // (removed / added non-zeros, etc.)
  if (implRowDualSourceByCol[col].empty()) return;
  std::set<BeersInt> affectedRows;
  affectedRows.swap(implRowDualSourceByCol[col]);
  for (const BeersInt& row : affectedRows) {
    // set implied bounds to infinite values if they were deduced from the
    // given column
    resetRowDualImpliedBounds(row, col);
  }
}

void HPresolve::resetRowDualImpliedBoundsIfDualSideLost(BeersInt col,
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
  for (const BeersSliceNonzero& nonzero : getColumnVector(col)) {
    BeersInt row = nonzero.index();
    if ((nonzero.value() > 0) == isLowerBound) {
      if (rowDualLowerSource[row] == col)
        changeImplRowDualLower(row, -kBeersInf, -1);
    } else {
      if (rowDualUpperSource[row] == col)
        changeImplRowDualUpper(row, kBeersInf, -1);
    }
  }
}

BeersInt HPresolve::findNonzero(BeersInt row, BeersInt col) {
  if (complTimingEnabled) ++complTiming.nFindNonzero;
  if (rowroot[row] == -1) return -1;

  auto get_row_left = [&](BeersInt pos) -> BeersInt& { return ARleft[pos]; };
  auto get_row_right = [&](BeersInt pos) -> BeersInt& { return ARright[pos]; };
  auto get_row_key = [&](BeersInt pos) { return Acol[pos]; };
  rowroot[row] =
      beers_splay(col, rowroot[row], get_row_left, get_row_right, get_row_key);

  if (Acol[rowroot[row]] == col) return rowroot[row];

  return -1;
}

HPresolve::Result HPresolve::shrinkProblem(
    BeersPostsolveStack& postsolve_stack) {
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
  BeersInt oldNumCol = model->num_col_;
  model->num_col_ = 0;
  std::vector<BeersInt> newColIndex(oldNumCol);
  const bool have_col_names = model->col_names_.size() > 0;
  assert(!have_col_names ||
         model->col_names_.size() == static_cast<size_t>(oldNumCol));
  for (BeersInt i = 0; i != oldNumCol; ++i) {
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
  BeersInt oldNumRow = model->num_row_;
  const bool have_row_names = model->row_names_.size() > 0;
  assert(!have_row_names ||
         model->row_names_.size() == static_cast<size_t>(oldNumRow));
  model->num_row_ = 0;
  std::vector<BeersInt> newRowIndex(oldNumRow);
  for (BeersInt i = 0; i != oldNumRow; ++i) {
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
  for (BeersInt i = 0; i != model->num_col_; ++i) {
    if (colLowerSource[i] != -1)
      colLowerSource[i] = newRowIndex[colLowerSource[i]];
    if (colUpperSource[i] != -1)
      colUpperSource[i] = newRowIndex[colUpperSource[i]];
  }

  for (BeersInt i = 0; i != model->num_row_; ++i) {
    if (rowDualLowerSource[i] != -1)
      rowDualLowerSource[i] = newColIndex[rowDualLowerSource[i]];
    if (rowDualUpperSource[i] != -1)
      rowDualUpperSource[i] = newColIndex[rowDualUpperSource[i]];
    // rowComplDual holds a *column* index (the pair's dual col); remap its value
    if (!rowComplMember.empty() && rowComplDual[i] != -1)
      rowComplDual[i] = newColIndex[rowComplDual[i]];
  }

  for (BeersInt i = 0; i != model->num_col_; ++i) {
    std::set<BeersInt> newSet;
    std::for_each(implRowDualSourceByCol[i].cbegin(),
                  implRowDualSourceByCol[i].cend(), [&](const BeersInt& row) {
                    if (newRowIndex[row] != -1)
                      newSet.emplace(newRowIndex[row]);
                  });
    implRowDualSourceByCol[i] = std::move(newSet);
  }

  for (BeersInt i = 0; i != model->num_row_; ++i) {
    std::set<BeersInt> newSet;
    std::for_each(colImplSourceByRow[i].cbegin(), colImplSourceByRow[i].cend(),
                  [&](const BeersInt& col) {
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
  for (BeersInt& singCol : singletonColumns) singCol = newColIndex[singCol];
  singletonColumns.erase(
      std::remove(singletonColumns.begin(), singletonColumns.end(), -1),
      singletonColumns.end());

  for (BeersInt& chgCol : changedColIndices) chgCol = newColIndex[chgCol];
  changedColIndices.erase(
      std::remove(changedColIndices.begin(), changedColIndices.end(), -1),
      changedColIndices.end());

  for (BeersInt& singRow : singletonRows) singRow = newRowIndex[singRow];
  singletonRows.erase(
      std::remove(singletonRows.begin(), singletonRows.end(), -1),
      singletonRows.end());

  for (BeersInt& chgRow : changedRowIndices) chgRow = newRowIndex[chgRow];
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
                     [&](const std::pair<BeersInt, BeersInt>& p) {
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
  for (BeersInt i = 0; i != model->num_row_; ++i) {
    if (isEquation(i)) eqiters[i] = equations.emplace(rowsize[i], i).first;
  }

  // Remap the complementarity pair vectors to the shrunk indices so that
  // complementarityBoundTighten (which iterates them during presolve) keeps
  // referring to the correct columns/rows. A pair whose member was removed is
  // dropped (its complementarity is trivially satisfied). The final
  // presolved-model pairs are rebuilt from the original model in
  // remapComplementarityPairs, so this only needs to keep in-presolve state
  // consistent.
  colPairIndexValid = false;
  if (!model->bilevel_.pairs.empty()) {
    std::vector<BeersLp::ComplementarityPair> remapped;
    remapped.reserve(model->bilevel_.pairs.size());
    for (const auto& pair : model->bilevel_.pairs) {
      const BeersInt ns = newColIndex[pair.first];
      const BeersInt nl = newColIndex[pair.second];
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
        // the model.  (beersLogUser gates the two levels identically, so
        // this buys the greppable prefix and the "defect, not note" reading,
        // not different filtering.)
        beersLogUser(options->log_options, BeersLogType::kError,
                     "complementarity column pair (primal col %d, dual col "
                     "%d) released because a member was deleted without a "
                     "recorded resolution; model may be relaxed\n",
                     (int)pair.first, (int)pair.second);
      }
    }
    model->bilevel_.pairs = std::move(remapped);
  }
  if (!model->bilevel_.row_pairs.empty()) {
    std::vector<BeersLp::ComplementarityRowPair> remapped;
    remapped.reserve(model->bilevel_.row_pairs.size());
    for (const auto& pair : model->bilevel_.row_pairs) {
      const BeersInt nr = newRowIndex[pair.first];
      const BeersInt nl = newColIndex[pair.second];
      // carry at_upper/bound_val: the side is a property of the pair, not of
      // the index space (bound_val may be stale in-presolve -- see the
      // struct's docs -- and is re-synced on presolve exit)
      if (nr != -1 && nl != -1) {
        remapped.push_back({nr, nl, pair.at_upper, pair.bound_val});
      } else {
        // Same argument as the column-pair loop above, kError included.
        beersLogUser(options->log_options, BeersLogType::kError,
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
    mipsolver->mipdata_->objectiveFunction = BeersObjectiveFunction(*mipsolver);
    mipsolver->mipdata_->getDomain() = BeersDomain(*mipsolver);
    mipsolver->mipdata_->cliquetable.rebuild(model->num_col_, postsolve_stack,
                                             mipsolver->mipdata_->getDomain(),
                                             newColIndex, newRowIndex);
    mipsolver->mipdata_->implications.rebuild(model->num_col_, newColIndex,
                                              newRowIndex);
    mipsolver->mipdata_->getCutPool() =
        BeersCutPool(mipsolver->model_->num_col_,
                     mipsolver->options_mip_->mip_pool_age_limit,
                     mipsolver->options_mip_->mip_pool_soft_limit, 0);
    mipsolver->mipdata_->getConflictPool() =
        BeersConflictPool(5 * mipsolver->options_mip_->mip_pool_age_limit,
                          mipsolver->options_mip_->mip_pool_soft_limit);

    for (BeersInt i = 0; i != oldNumCol; ++i)
      if (newColIndex[i] != -1) numProbes[newColIndex[i]] = numProbes[i];

    mipsolver->mipdata_->debugSolution.shrink(newColIndex);
    numProbes.resize(model->num_col_);
    // Need to set the constraint matrix dimensions
    model->setMatrixDimensions();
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

HPresolve::Result HPresolve::dominatedColumns(
    BeersPostsolveStack& postsolve_stack) {
  ComplTimeScope complTimeScope(complTiming.mipPassesT);
  // Dual reduction: unsound when complementarity is enforced outside the LP
  // (see hasComplementarity()). Domination fixes columns from the (leader)
  // objective / column duals, which do not govern the follower/dual columns.
  // Also off under the capacity guard (see capacityGuard()).
  if (dualReductionsBanned()) return Result::kOk;
  // See section 6.4 "Dominated columns", Achterberg et al., Presolve Reductions
  // in Mixed Integer Programming, INFORMS Journal on Computing 32(2):473-506.
  // See also Gamrath, G., Koch, T., Martin, A. et al., Progress in presolving
  // for mixed integer programming, Math. Prog. Comp. 7, 367–398 (2015).
  //
  // Given a domination relationship x_j ≻ x_k (Definition 1 in Gamrath
  // et al.), there exists an optimal solution where x_j = u_j or x_k = l_k
  // (Theorem 2). If this can be verified (e.g. via implied bounds or
  // cliques), the dominated variable is fixed. Otherwise, predictive bound
  // analysis (Theorem 3) derives tighter bounds on x_j and x_k by computing
  // implied bounds conditional on the other variable being at its extreme.
  // Worst-case bounds (MINU/MAXU) use the worst-case row activity (maximal
  // for ≤-constraints, minimal for ≥-constraints) to obtain bounds that are
  // feasible independent of other variables' values.

  // non-zero signatures for comparing columns
  std::vector<std::pair<uint32_t, uint32_t>> signatures(model->num_col_);

  // count overall number of domination checks and number of checks performed
  // for predictive bound analysis
  size_t numDomChecks = 0;
  size_t numDomChecksPredBndAnalysis = 0;

  auto isBinary = [&](BeersInt i) {
    return model->integrality_[i] == BeersVarType::kInteger &&
           model->col_lower_[i] == 0.0 && model->col_upper_[i] == 1.0;
  };

  auto addSignature = [&](BeersInt row, BeersInt col, uint32_t rowLowerFinite,
                          uint32_t rowUpperFinite) {
    BeersInt rowHashedPos = (BeersHashHelpers::hash(row) >> 59);
    assert(rowHashedPos < 32);
    signatures[col].first |= rowLowerFinite << rowHashedPos;
    signatures[col].second |= rowUpperFinite << rowHashedPos;
  };

  auto checkDominationNonZero = [&](BeersInt row, double aj, double ak) {
    if (isRanged(row)) {
      // the row is an equality or ranged row, therefore the coefficients must
      // be parallel, otherwise one of the inequalities given by the row rules
      // out domination
      if (std::abs(aj - ak) > options->small_matrix_value) return false;
      return true;
    }

    // normalize row to a <= constraint
    if (model->row_upper_[row] == kBeersInf) {
      aj = -aj;
      ak = -ak;
    }

    // the coefficient of the dominating column needs to be smaller than or
    // equal to the coefficient of the dominated column
    if (aj > ak + options->small_matrix_value) return false;
    return true;
  };

  auto checkDomination = [&](BeersInt scalj, BeersInt j, BeersInt scalk,
                             BeersInt k) {
    // increment counter
    numDomChecks++;

    // rule out domination from integers to continuous variables
    if (model->integrality_[j] == BeersVarType::kInteger &&
        model->integrality_[k] == BeersVarType::kContinuous)
      return false;

    // check the signatures
    uint32_t sjMinus = signatures[j].first;
    uint32_t sjPlus = signatures[j].second;
    if (scalj == -1) std::swap(sjPlus, sjMinus);

    uint32_t skMinus = signatures[k].first;
    uint32_t skPlus = signatures[k].second;
    if (scalk == -1) std::swap(skPlus, skMinus);

    // the set of rows with a negative coefficient must be a superset of the
    // dominated columns set of rows with a negative coefficient
    if ((~sjMinus & skMinus) != 0) return false;

    // the set of rows with a positive coefficient must be a subset of the
    // dominated columns set of rows with a positive coefficient
    if ((sjPlus & ~skPlus) != 0) return false;

    // the dominating columns cost must be smaller or equal to the dominated
    // columns cost
    if (scalj * model->col_cost_[j] >
        scalk * model->col_cost_[k] + options->small_matrix_value)
      return false;

    // finally check the column vectors
    for (const BeersSliceNonzero& nonz : getColumnVector(j)) {
      BeersInt row = nonz.index();
      BeersInt akPos = findNonzero(row, k);
      if (!checkDominationNonZero(row, scalj * nonz.value(),
                                  scalk * (akPos == -1 ? 0.0 : Avalue[akPos])))
        return false;
    }

    // check row only occurring in the column vector of k
    for (const BeersSliceNonzero& nonz : getColumnVector(k)) {
      BeersInt row = nonz.index();
      BeersInt ajPos = findNonzero(row, j);
      // only rows in which aj does not occur are left to check
      if (ajPos != -1) continue;
      if (!checkDominationNonZero(row, 0.0, scalk * nonz.value())) return false;
    }

    return true;
  };

  for (size_t i = 0; i != Avalue.size(); ++i) {
    if (Avalue[i] == 0) continue;

    BeersInt row = Arow[i];
    BeersInt col = Acol[i];
    bool rowLowerFinite = model->row_lower_[row] != -kBeersInf;
    bool rowUpperFinite = model->row_upper_[row] != kBeersInf;

    if (Avalue[i] > 0)
      addSignature(row, col, rowLowerFinite, rowUpperFinite);
    else
      addSignature(row, col, rowUpperFinite, rowLowerFinite);
  }

  // count number of fixed columns and modified bounds
  BeersInt numCols = 0;
  BeersInt numFixedCols = 0;
  BeersInt numFixedColsPredBndAnalysis = 0;
  BeersInt numModifiedBndsPredBndAnalysis = 0;

  // parameters for predictive bound analysis
  const size_t maxAverageNumDomChecksPredBndAnalysis = 10000;
  const double minAverageNumRedsPredBndAnalysis = 1e-2;

  // perform predictive bound analysis?
  bool allowPredBndAnalysis = true;
  std::vector<BeersInt> check_rowpositions;

  for (BeersInt j = 0; j < model->num_col_; ++j) {
    // skip deleted columns
    if (colDeleted[j]) continue;

    // increment counter for number of columns
    numCols++;

    // initialise
    BeersInt bestRowPlus = -1;
    BeersInt bestRowPlusLen = kBeersIInf;
    double ajBestRowPlus = 0.0;
    BeersInt bestRowMinus = -1;
    BeersInt bestRowMinusLen = kBeersIInf;
    double ajBestRowMinus = 0.0;

    for (const BeersSliceNonzero& nonz : getColumnVector(j)) {
      BeersInt row = nonz.index();
      BeersInt scale = model->row_upper_[row] != kBeersInf ? 1 : -1;

      double val = scale * nonz.value();
      if (val > 0.0 && rowsize[row] < bestRowPlusLen) {
        bestRowPlus = row;
        bestRowPlusLen = rowsize[row];
        ajBestRowPlus = nonz.value();
      }

      if (val < 0.0 && rowsize[row] < bestRowMinusLen) {
        bestRowMinus = row;
        bestRowMinusLen = rowsize[row];
        ajBestRowMinus = nonz.value();
      }
    }

    // lambda for fixing variables
    auto fixCol = [&](BeersInt col, BeersInt direction) {
      numFixedCols++;
      if (direction > 0) {
        HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
      } else {
        HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, col));
      }
      // remove row singletons and doubleton equations
      HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));
      HPRESOLVE_CHECKED_CALL(removeDoubletonEquations(postsolve_stack));
      return Result::kOk;
    };

    // Predictive bound analysis (Theorem 3 from Gamrath et al. 2015).
    // The paper defines x_j ≻ x_k (j dominates k). The code checks
    // (direction * x_col) ≻ (direction_k * x_otherCol):
    //   direction = +1, multiplier = +1: x_j =  x_col,      x_k =  x_otherCol
    //   direction = +1, multiplier = -1: x_j =  x_col,      x_k = -x_otherCol
    //   direction = -1, multiplier = +1: x_j =  x_otherCol, x_k =  x_col
    //   direction = -1, multiplier = -1: x_j = -x_col,      x_k =  x_otherCol
    // col is the column being tightened, otherCol is the conditioning
    // column (whose value otherColBound is substituted).
    // colIsAtUpper = true : col = x_j, apply (i)/(iii)/(v)
    // colIsAtUpper = false: col = x_k, apply (ii)/(iv)/(vi)
    // otherColCoeffPattern: +1 = same-sign, -1 = opposite-sign coefficient
    //                       filter (opposite signs from negated-column
    //                       domination)
    auto tightenBounds = [&](BeersInt col, double colBound, bool colIsAtUpper,
                             BeersInt otherCol, double otherColBound,
                             BeersInt otherColCoeffPattern) {
      // bound should be finite
      assert(std::abs(otherColBound) != kBeersInf);
      // return if variable is already fixed
      if (model->col_lower_[col] == model->col_upper_[col]) return Result::kOk;
      // initialise bounds
      double lowerBound = -kBeersInf;
      double upperBound = kBeersInf;
      if (colIsAtUpper) {
        // For negated-column domination the paper's x_k is negated,
        // so (i)/(iii)/(v) below correspond to (ii)/(iv)/(vi) in the
        // paper with negated bounds and cost.
        // (i) x_j <= MINL^k_j(otherColBound)
        upperBound = computeImpliedUpperBound(col, otherCol, otherColBound,
                                              otherColCoeffPattern);
        // (iii) x_j >= min{colBound, MAXL^k_j(otherColBound)}
        lowerBound = std::min(
            colBound, computeImpliedLowerBound(col, otherCol, otherColBound,
                                               otherColCoeffPattern));
        if (model->col_cost_[col] <= 0) {
          // (v) if c_j <= 0, then x_j >= min{colBound,
          //                                  MINU^k_j(otherColBound)}
          double worstCaseUpper = computeWorstCaseUpperBound(
              col, otherCol, otherColBound, otherColCoeffPattern);
          lowerBound = std::max(lowerBound, std::min(colBound, worstCaseUpper));
        }
      } else {
        // For negated-column domination the paper's x_j is negated,
        // so (ii)/(iv)/(vi) below correspond to (i)/(iii)/(v) in the
        // paper with negated bounds and cost.
        // (ii) x_k >= MAXL^j_k(otherColBound)
        lowerBound = computeImpliedLowerBound(col, otherCol, otherColBound,
                                              otherColCoeffPattern);
        // (iv) x_k <= max{colBound, MINL^j_k(otherColBound)}
        upperBound = std::max(
            colBound, computeImpliedUpperBound(col, otherCol, otherColBound,
                                               otherColCoeffPattern));
        if (model->col_cost_[col] >= 0) {
          // (vi) if c_k >= 0, then x_k <= max{colBound,
          //                                   MAXU^j_k(otherColBound)}
          double worstCaseLower = computeWorstCaseLowerBound(
              col, otherCol, otherColBound, otherColCoeffPattern);
          upperBound = std::min(upperBound, std::max(colBound, worstCaseLower));
        }
      }
      // update bounds
      if (lowerBound < kBeersInf &&
          lowerBound > model->col_lower_[col] + primal_feastol) {
        if (lowerBound == model->col_upper_[col]) {
          numFixedColsPredBndAnalysis++;
          return fixCol(col, BeersInt{1});
        } else if (model->integrality_[col] != BeersVarType::kContinuous) {
          numModifiedBndsPredBndAnalysis++;
          HPRESOLVE_CHECKED_CALL(changeColLower(col, lowerBound));
        }
      }
      if (upperBound > -kBeersInf &&
          upperBound < model->col_upper_[col] - primal_feastol) {
        if (upperBound == model->col_lower_[col]) {
          numFixedColsPredBndAnalysis++;
          return fixCol(col, BeersInt{-1});
        } else if (model->integrality_[col] != BeersVarType::kContinuous) {
          numModifiedBndsPredBndAnalysis++;
          HPRESOLVE_CHECKED_CALL(changeColUpper(col, upperBound));
        }
      }
      return Result::kOk;
    };

    // lambda for checking whether two variables have the same type
    auto varsHaveSameType = [&](BeersInt col1, BeersInt col2) {
      return ((model->integrality_[col1] != BeersVarType::kContinuous &&
               model->integrality_[col2] != BeersVarType::kContinuous) ||
              (model->integrality_[col1] != BeersVarType::kInteger &&
               model->integrality_[col2] != BeersVarType::kInteger));
    };

    // lambda for (1) checking whether one of the two columns is dominated by
    // the other one and (2) fixing variables or strengthening bounds
    auto checkCols = [&](BeersInt row, BeersInt col, BeersInt k,
                         BeersInt direction, BeersInt multiplier,
                         bool boundImplied, bool hasCliques, bool sameVarType) {
      // compute direction for dominated variable
      // (1: lower bound; -1: upper bound)
      BeersInt direction_k = multiplier * direction;
      // get bounds
      double dominatingBound =
          direction > 0 ? model->col_upper_[col] : model->col_lower_[col];
      double dominatedBound =
          direction_k > 0 ? model->col_lower_[k] : model->col_upper_[k];
      // check if bounds are finite
      bool isDominatingBoundFinite = direction * dominatingBound != kBeersInf;
      bool isDominatedBoundFinite = direction_k * dominatedBound != -kBeersInf;
      // check whether variable 'k' can potentially be fixed. check if there are
      // cliques in advance instead of directly searching for a common clique.
      bool tryToFix = isDominatedBoundFinite && (boundImplied || hasCliques);
      // check whether predictive bound analysis can be performed. both
      // variables need to have the same type.
      bool tryToStrengthenBounds =
          (isDominatingBoundFinite || isDominatedBoundFinite) && sameVarType;
      if (tryToFix || tryToStrengthenBounds) {
        // increment counter for number of domination checks due to predictive
        // bound analysis
        if (!tryToFix) numDomChecksPredBndAnalysis++;
        // check for domination
        if (checkDomination(direction, col, direction_k, k)) {
          // Re-check the implied bound condition since earlier fixings in
          // this dominatedColumns call may have changed the model state
          bool currentBoundImplied =
              direction > 0 ? isUpperImplied(col) : isLowerImplied(col);
          if (tryToFix &&
              (currentBoundImplied ||
               mipsolver->mipdata_->cliquetable.haveCommonClique(
                   BeersCliqueTable::CliqueVar(col, direction > 0 ? 1 : 0),
                   BeersCliqueTable::CliqueVar(k, direction_k > 0 ? 1 : 0)))) {
            // direction =  1, multiplier =  1:
            // case (i)   ub(x_j) =  inf,  x_j >  x_k: set x_k = lb(x_k)
            // direction =  1, multiplier = -1:
            // case (ii)  ub(x_j) =  inf,  x_j > -x_k: set x_k = ub(x_k)
            // direction = -1, multiplier =  1:
            // case (iii) lb(x_j) = -inf, -x_j > -x_k: set x_k = ub(x_k)
            // direction = -1, multiplier = -1:
            // case (iv)  lb(x_j) = -inf, -x_j >  x_k: set x_k = lb(x_k)
            HPRESOLVE_CHECKED_CALL(fixCol(k, -direction_k));
          } else if (tryToStrengthenBounds) {
            // tighten bounds via predictive bound analysis, see Theorem 3
            // from Gamrath et al.'s paper
            if (isDominatedBoundFinite)
              HPRESOLVE_CHECKED_CALL(
                  tightenBounds(col, dominatingBound, direction > 0, k,
                                dominatedBound, direction * direction_k));
            if (!colDeleted[col] && isDominatingBoundFinite)
              HPRESOLVE_CHECKED_CALL(
                  tightenBounds(k, dominatedBound, direction_k < 0, col,
                                dominatingBound, direction * direction_k));
          }
        }
      }
      return Result::kOk;
    };

    // lambda for finding a domination relationship in the given row
    auto checkRow = [&](BeersInt row, BeersInt col, BeersInt direction,
                        double bestVal, bool boundImplied, bool hasCliques) {
      // the reductions below can store other rows and change this one, so
      // the row's nonzero positions are kept in a buffer of this loop, and a
      // position is checked to still hold a nonzero of the row before use
      if (rowDeleted[row]) return Result::kOk;
      getRowPositions(row, check_rowpositions);
      bool onlyPredBndAnalysis = !boundImplied && !hasCliques;
      for (BeersInt pos : check_rowpositions) {
        if (Avalue[pos] == 0.0 || Arow[pos] != row) continue;

        // get column index
        BeersInt k = Acol[pos];

        // skip column 'col' and deleted columns
        if (k == col || colDeleted[k]) continue;

        // get coefficient
        double ak = Avalue[pos];

        // check if variables have the same type
        bool sameVarType = varsHaveSameType(col, k);

        // skip checks if nothing to do
        if (onlyPredBndAnalysis && !sameVarType) continue;

        // try to fix variables or strengthen bounds
        // check already known non-zeros in respective columns in advance to
        // avoid (potentially slow) element-wise comparison if possible.
        if (checkDominationNonZero(row, direction * bestVal, direction * ak)) {
          HPRESOLVE_CHECKED_CALL(checkCols(row, col, k, direction, BeersInt{1},
                                           boundImplied, hasCliques,
                                           sameVarType));
          if (colDeleted[col] || rowDeleted[row]) break;
        }

        if (!colDeleted[k] && Avalue[pos] != 0.0 && Arow[pos] == row &&
            checkDominationNonZero(row, direction * bestVal, -direction * ak)) {
          HPRESOLVE_CHECKED_CALL(checkCols(row, col, k, direction, BeersInt{-1},
                                           boundImplied, hasCliques,
                                           sameVarType));
          if (colDeleted[col] || rowDeleted[row]) break;
        }
      }
      return Result::kOk;
    };

    // check if bounds are implied or there are cliques
    bool lowerImplied = isLowerImplied(j);
    bool upperImplied = isUpperImplied(j);
    bool hasNegCliques =
        isBinary(j) && mipsolver->mipdata_->cliquetable.numCliques(j, 0) > 0;
    bool hasPosCliques =
        isBinary(j) && mipsolver->mipdata_->cliquetable.numCliques(j, 1) > 0;

    // use row 'bestRowMinus'
    if (bestRowMinus != -1 &&
        (allowPredBndAnalysis || lowerImplied || hasNegCliques))
      HPRESOLVE_CHECKED_CALL(checkRow(bestRowMinus, j, BeersInt{-1},
                                      ajBestRowMinus, lowerImplied,
                                      hasNegCliques));

    // use row 'bestRowPlus'
    if (!colDeleted[j] && bestRowPlus != -1 &&
        (allowPredBndAnalysis || upperImplied || hasPosCliques))
      HPRESOLVE_CHECKED_CALL(checkRow(bestRowPlus, j, BeersInt{1},
                                      ajBestRowPlus, upperImplied,
                                      hasPosCliques));

    // do not use predictive bound analysis if it requires many domination
    // checks and only yields few fixings or improved bounds on average
    size_t averageNumDomChecksPredBndAnalysis =
        numDomChecksPredBndAnalysis / static_cast<size_t>(numCols);
    double averageNumRedsPredBndAnalysis =
        (numFixedColsPredBndAnalysis + numModifiedBndsPredBndAnalysis) /
        static_cast<double>(numCols);
    allowPredBndAnalysis =
        allowPredBndAnalysis &&
        (numDomChecksPredBndAnalysis <=
             30 * maxAverageNumDomChecksPredBndAnalysis ||
         (averageNumDomChecksPredBndAnalysis <=
              maxAverageNumDomChecksPredBndAnalysis &&
          averageNumRedsPredBndAnalysis >= minAverageNumRedsPredBndAnalysis));
  }

  if (numFixedCols > 0 || numModifiedBndsPredBndAnalysis > 0)
    beersLogDev(options->log_options, BeersLogType::kInfo,
                "Fixed %d dominated columns and strengthened %d bounds\n",
                static_cast<int>(numFixedCols),
                static_cast<int>(numModifiedBndsPredBndAnalysis));

  return Result::kOk;
}

HPresolve::Result HPresolve::prepareProbing(
    BeersPostsolveStack& postsolve_stack, bool& firstCall) {
  BeersDomain& domain = mipsolver->mipdata_->getDomain();
  BeersCliqueTable& cliquetable = mipsolver->mipdata_->cliquetable;

  HPRESOLVE_CHECKED_CALL(shrinkProblem(postsolve_stack));

  toCSC(model->a_matrix_.value_, model->a_matrix_.index_,
        model->a_matrix_.start_);
  okFromCSC(model->a_matrix_.value_, model->a_matrix_.index_,
            model->a_matrix_.start_);

  cliquetable.setMaxEntries(numNonzeros());

  // first tighten all bounds if they have an implied bound that is tighter
  // than their column bound before probing this is not done for continuous
  // columns since it may allow stronger dual presolve and more aggregations
  double hugeBound = primal_feastol / kBeersTiny;
  for (BeersInt i = 0; i != model->num_col_; ++i) {
    if (std::abs(implColLower[i]) <= hugeBound &&
        implColLower[i] > model->col_lower_[i])
      HPRESOLVE_CHECKED_CALL(changeColLower(i, implColLower[i]));

    if (std::abs(implColUpper[i]) <= hugeBound &&
        implColUpper[i] < model->col_upper_[i])
      HPRESOLVE_CHECKED_CALL(changeColUpper(i, implColUpper[i]));
  }

  // prepare for domain propagation
  mipsolver->mipdata_->setupDomainPropagation();

  // first call?
  firstCall = !mipsolver->mipdata_->cliquesExtracted;

  domain.propagate();
  if (domain.infeasible()) return Result::kPrimalInfeasible;

  // extract cliques that are part of the formulation every time before probing
  // after the first call we only add cliques that directly correspond to set
  // packing constraints so that the clique merging step can extend/delete them
  if (firstCall) {
    mipsolver->mipdata_->cliquesExtracted = true;

    cliquetable.extractCliques(*mipsolver);
    if (domain.infeasible()) return Result::kPrimalInfeasible;

    // during presolve we keep the objective upper bound without the current
    // offset so we need to update it

    if (mipsolver->mipdata_->upper_limit != kBeersInf) {
      double tmpLimit = mipsolver->mipdata_->upper_limit;
      mipsolver->mipdata_->upper_limit = tmpLimit - model->offset_;
      cliquetable.extractObjCliques(*mipsolver);
      mipsolver->mipdata_->upper_limit = tmpLimit;
      if (domain.infeasible()) return Result::kPrimalInfeasible;
    }

    domain.propagate();
    if (domain.infeasible()) return Result::kPrimalInfeasible;
  }

  cliquetable.cleanupFixed(domain);
  if (domain.infeasible()) return Result::kPrimalInfeasible;

  return Result::kOk;
}

HPresolve::Result HPresolve::finaliseProbing(
    BeersPostsolveStack& postsolve_stack, bool firstCall,
    BeersInt& numVarsFixed, BeersInt& numBndsTightened,
    BeersInt& numVarsSubstituted, BeersInt& liftedNonZeros) {
  BeersDomain& domain = mipsolver->mipdata_->getDomain();
  BeersCliqueTable& cliquetable = mipsolver->mipdata_->cliquetable;

  cliquetable.cleanupFixed(domain);

  if (!firstCall) cliquetable.extractCliques(*mipsolver, false);
  cliquetable.runCliqueMerging(domain);

  // apply changes from probing

  // first delete redundant clique inequalities
  for (BeersInt delrow : cliquetable.getDeletedRows()) {
    if (rowDeleted[delrow]) continue;
    // Same guard, and the same reasoning, as checkRowRedundant: a
    // complementarity row deleted while its dual still roams free is dropped
    // in remapComplementarityPairs and the model is RELAXED.  "Redundant as a
    // clique inequality" says nothing about the pair -- the row also carries
    // the slack that the complementarity condition is stated over.  Deleting
    // is safe only when the dual is already pinned at zero.
    if (complDeletionRelaxesModel(delrow)) continue;
    removeRow(delrow);
  }
  cliquetable.getDeletedRows().clear();

  // add nonzeros from clique lifting before removing fixed variables, since
  // this might lead to stronger constraint sides
  auto& extensionvars = cliquetable.getCliqueExtensions();
  liftedNonZeros += static_cast<BeersInt>(extensionvars.size());
  for (const auto& cliqueextension : extensionvars) {
    if (rowDeleted[cliqueextension.first]) {
      --liftedNonZeros;
      continue;
    }
    // Never lift into a complementarity row.  Lifting rewrites the row's
    // slack function (and, on the val == 0 branch below, shifts both sides),
    // so the residual the pair's complementarity is stated over is no longer
    // the one that was registered.  Unlike the removal above there is no
    // pinned-dual escape: a rewritten row is wrong even when the dual is
    // fixed at zero, because the pair's reference residual has moved.
    if (isComplRow(cliqueextension.first)) {
      --liftedNonZeros;
      continue;
    }
    double val = 1.0;
    if (cliqueextension.second.val == 0) {
      model->row_lower_[cliqueextension.first] -= 1;
      model->row_upper_[cliqueextension.first] -= 1;
      val = -1.0;
    }
    addToMatrix(cliqueextension.first, cliqueextension.second.col, val);
  }
  extensionvars.clear();

  // now remove fixed columns and tighten domains
  for (BeersInt i = 0; i != model->num_col_; ++i) {
    if (colDeleted[i]) continue;
    bool newLowerBnd = model->col_lower_[i] < domain.col_lower_[i];
    bool newUpperBnd = model->col_upper_[i] > domain.col_upper_[i];
    if (newLowerBnd)
      HPRESOLVE_CHECKED_CALL(changeColLower(i, domain.col_lower_[i]));
    if (newUpperBnd)
      HPRESOLVE_CHECKED_CALL(changeColUpper(i, domain.col_upper_[i]));
    if (domain.isFixed(i)) {
      numVarsFixed++;
      postsolve_stack.removedFixedCol(i, model->col_lower_[i], 0.0,
                                      BeersEmptySlice());
      removeFixedCol(i);
    } else {
      if (newLowerBnd) numBndsTightened++;
      if (newUpperBnd) numBndsTightened++;
    }
    // Do not check limits here: rows have already been deleted by the
    // clique table above without postsolve entries, relying on all
    // column fixings being applied to justify their redundancy.
    // HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
  }

  // finally apply substitutions
  HPRESOLVE_CHECKED_CALL(
      applyConflictGraphSubstitutions(postsolve_stack, numVarsSubstituted));

  return checkLimits(postsolve_stack);
}

std::pair<int64_t, BeersInt> HPresolve::computeProbingScore(
    BeersInt col) const {
  BeersInt implicsUp =
      mipsolver->mipdata_->cliquetable.getNumImplications(col, 1);
  BeersInt implicsDown =
      mipsolver->mipdata_->cliquetable.getNumImplications(col, 0);
  return std::make_pair(
      std::min(int64_t{5000}, static_cast<int64_t>(implicsUp) * implicsDown) /
          (int64_t{1} + static_cast<int64_t>(numProbes[col])),
      std::min(BeersInt{100}, implicsUp + implicsDown));
}

HPresolve::Result HPresolve::runProbing(BeersPostsolveStack& postsolve_stack) {
  ComplTimeScope complTimeScope(complTiming.mipPassesT);
  mipsolver->profiling_->start(kMipClockProbingPresolve);
  probingEarlyAbort = false;

  BeersInt oldNumProbed = numProbed;

  // prepare probing
  bool firstCall = false;
  Result prepareResult = prepareProbing(postsolve_stack, firstCall);
  if (prepareResult != Result::kOk) {
    mipsolver->profiling_->stop(kMipClockProbingPresolve);
    return prepareResult;
  }

  BeersDomain& domain = mipsolver->mipdata_->getDomain();
  BeersCliqueTable& cliquetable = mipsolver->mipdata_->cliquetable;
  BeersImplications& implications = mipsolver->mipdata_->implications;

  // store binary variables in vector with their number of implications on
  // other binaries
  std::vector<std::tuple<int64_t, BeersInt, BeersInt, BeersInt>> binaries;

  if (!cliquetable.isFull()) {
    binaries.reserve(model->num_col_);
    BeersRandom random(options->random_seed);
    for (BeersInt i = 0; i != model->num_col_; ++i) {
      if (domain.isBinary(i)) {
        auto probingScore = computeProbingScore(i);
        binaries.emplace_back(-probingScore.first, -probingScore.second,
                              random.integer(), i);
      }
    }
  }
  if (!binaries.empty()) {
    // sort variables with many implications on other binaries first
    pdqsort(binaries.begin(), binaries.end());

    size_t numChangedCols = 0;
    while (domain.getChangedCols().size() != numChangedCols) {
      if (domain.isFixed(domain.getChangedCols()[numChangedCols++]))
        ++probingNumDelCol;
    }

    BeersInt numCliquesStart = cliquetable.numCliques();
    BeersInt numImplicsStart = implications.getNumImplications();
    BeersInt numDelStart = probingNumDelCol;

    auto calcNumDel = [&]() {
      return probingNumDelCol - numDelStart +
             static_cast<BeersInt>(implications.substitutions.size() +
                                   cliquetable.getSubstitutions().size());
    };

    BeersInt numDel = calcNumDel();

    int64_t splayContingent =
        cliquetable.numNeighbourhoodQueries +
        std::max(mipsolver->submip ? BeersInt{0} : BeersInt{100000},
                 10 * numNonzeros());
    BeersInt numFail = 0;

    // lambda to check if model has enough continuous variables to perform
    // lifting for probing
    auto modelHasPercentageContVars = [&](size_t percentage) {
      size_t num_cols = 0, num_cont_cols = 0;
      for (size_t col = 0; col < colsize.size(); col++) {
        if (colDeleted[col]) continue;
        num_cols++;
        if (model->integrality_[col] == BeersVarType::kContinuous)
          num_cont_cols++;
      }
      return size_t{100} * num_cont_cols >= percentage * num_cols;
    };

    // collect up to 10 lifting opportunities per row
    const size_t maxNumLiftOpps = std::max(
        size_t{100000}, size_t{10} * static_cast<size_t>(model->num_row_));

    // only search for lifting opportunities if at least 2 percent of the
    // variables in the problem are continuous
    size_t numLiftOpps = 0;
    if (mipsolver->options_mip_->mip_lifting_for_probing != -1 &&
        modelHasPercentageContVars(size_t{2})) {
      // store lifting opportunities
      implications.storeLiftingOpportunity = [&](BeersInt row, BeersInt col,
                                                 BeersInt val, double coef) {
        // complementarity rows must not be lifted (slack-function
        // change) nor removed as probing-redundant; do not store
        // opportunities for them (see also the liftingForProbing guard)
        if (isComplRow(row)) return;
        // find lifting opportunities for row
        auto& htree = liftingOpportunities[row];
        // add element
        auto insertresult = htree.insert_or_get(std::make_pair(col, val), coef);
        assert(insertresult.second);
        numLiftOpps++;
      };
    }

    // Set up logging for probing
    const bool silent = silentLog();
    BeersInt iBin = -1;
    BeersInt iBin_probed = -1;
    BeersInt num_binary = binaries.size();
    double tt = this->timer->read();
    double tt0 = tt;
    double log_tt = tt0;
    BeersInt log_iBin_probed = iBin_probed;
    auto probingLog = [&]() {
      if (silent || options->timeless_log) return;
      // Ensure that enough time has elapsed, and at least on binary
      // has been probed
      const double log_tt_interval = 5.0;
      if (tt > log_tt + log_tt_interval && iBin_probed > log_iBin_probed) {
        // Get the average rate from the start of probing
        assert(iBin_probed > 0);
        double rate0 = (tt - tt0) / double(iBin_probed);
        // Get the average rate since last logging
        BeersInt dl_iBin_probed = iBin_probed - log_iBin_probed;
        assert(dl_iBin_probed > 0);
        double rate1 = (tt - log_tt) / double(dl_iBin_probed);
        // Assess the time for probing based on the greater rate
        double rate = std::max(rate0, rate1);
        std::string rate_str =
            " (rate " + beersTimeToString(1e3 * rate) + "/ms";
        double expected_probing_finish_time =
            tt + rate * (num_binary - iBin_probed);
        std::string expected_probing_finish_time_str =
            " => expected probing finish time " +
            beersTimeSecondToString(expected_probing_finish_time) + ")";
        std::string time_str = beersTimeSecondToString(tt);
        beersLogUser(options->log_options, BeersLogType::kInfo,
                     "   Considered %d / %d binaries; %d probed %s%s %s\n",
                     int(iBin), int(num_binary), int(iBin_probed),
                     rate_str.c_str(), expected_probing_finish_time_str.c_str(),
                     time_str.c_str());
        log_tt = tt;
        log_iBin_probed = iBin_probed;
      }
    };

    for (const auto& binvar : binaries) {
      // Count the binaries considered
      iBin++;

      BeersInt i = std::get<3>(binvar);
      if (cliquetable.getSubstitution(i) != nullptr || !domain.isBinary(i))
        continue;

      // Count the binaries probed
      iBin_probed++;

      // Check for timeout
      tt = this->timer->read();
      if (treeStopped()) return Result::kStopped;
      if (tt > options->time_limit) {
        beersLogUser(options->log_options, BeersLogType::kInfo,
                     "Time limit reached in probing: "
                     "consider not using probing by setting option "
                     "presolve_rule_off to 2^%-d = %d\n",
                     int(kPresolveRuleProbing),
                     int(std::pow(int(2), int(kPresolveRuleProbing))));
        return Result::kStopped;
      }

      // Possibly log probing
      probingLog();

      bool tightenLimits = (numProbed - oldNumProbed) >= 2500;

      // when a large percentage of columns have been deleted, stop this round
      // of probing
      // if (numDel > std::max(model->num_col_ * 0.2, 1000.)) break;
      if (!tightenLimits) {
        probingEarlyAbort =
            numDel >
            std::max(BeersInt{1000}, (model->num_row_ + model->num_col_) / 20);
      } else {
        probingEarlyAbort =
            numDel >
            std::min(BeersInt{1000}, (model->num_row_ + model->num_col_) / 20);
      }
      if (probingEarlyAbort) break;

      // break in case of too many new implications to not spent ages in
      // probing
      if (cliquetable.isFull() ||
          cliquetable.numCliques() - numCliquesStart >
              std::max(BeersInt{1000000}, 2 * numNonzeros()) ||
          implications.getNumImplications() - numImplicsStart >
              std::max(BeersInt{1000000}, 2 * numNonzeros()))
        break;

      // if (numProbed % 10 == 0)
      //   printf(
      //       "numprobed=%d  numDel=%d  newcliques=%d "
      //       "numNeighbourhoodQueries=%ld  "
      //       "splayContingent=%ld\n",
      //       numProbed, numDel, cliquetable.numCliques() - numCliquesStart,
      //       cliquetable.numNeighbourhoodQueries, splayContingent);
      if (cliquetable.numNeighbourhoodQueries > splayContingent) break;

      if (probingContingent - numProbed < 0) break;

      BeersInt numBoundChgs = 0;
      BeersInt numNewCliques = -cliquetable.numCliques();
      const bool probing_result = implications.runProbing(i, numBoundChgs);
      if (!probing_result) continue;
      probingContingent += numBoundChgs;
      numNewCliques += cliquetable.numCliques();
      numNewCliques = std::max(numNewCliques, BeersInt{0});
      while (domain.getChangedCols().size() != numChangedCols) {
        if (domain.isFixed(domain.getChangedCols()[numChangedCols++]))
          ++probingNumDelCol;
      }
      BeersInt newNumDel = calcNumDel();

      if (newNumDel > numDel) {
        probingContingent += numDel;
        if (!mipsolver->submip) {
          splayContingent += 100 * (newNumDel + numDelStart);
          splayContingent += 1000 * numNewCliques;
        }
        numDel = newNumDel;
        numFail = 0;
      } else if (mipsolver->submip || numNewCliques == 0) {
        splayContingent -= (tightenLimits ? 250 : 100) * numFail;
        ++numFail;
      } else {
        splayContingent += 1000 * numNewCliques;
        numFail = 0;
      }

      ++numProbed;
      numProbes[i] += 1;

      // Stop collecting lifting opportunities if maximum is reached
      if (numLiftOpps >= maxNumLiftOpps)
        implications.storeLiftingOpportunity = nullptr;

      if (domain.infeasible()) {
        mipsolver->profiling_->stop(kMipClockProbingPresolve);
        return Result::kPrimalInfeasible;
      }
    }

    // finalise probing
    BeersInt numVarsFixed = 0;
    BeersInt numBndsTightened = 0;
    BeersInt numVarsSubstituted = 0;
    BeersInt liftedNonzeros = 0;
    HPRESOLVE_CHECKED_CALL(finaliseProbing(postsolve_stack, firstCall,
                                           numVarsFixed, numBndsTightened,
                                           numVarsSubstituted, liftedNonzeros));
    probingNumDelCol += numVarsSubstituted;

    beersLogDev(options->log_options, BeersLogType::kInfo,
                "%" BEERSINT_FORMAT " probing evaluations: %" BEERSINT_FORMAT
                " deleted rows, %" BEERSINT_FORMAT
                " deleted "
                "columns, %" BEERSINT_FORMAT " lifted nonzeros\n",
                numProbed - oldNumProbed, numDeletedRows, numDeletedCols,
                liftedNonzeros);

    // lifting for probing
    if (mipsolver->options_mip_->mip_lifting_for_probing != -1) {
      // only perform lifting if probing did not modify the problem so far
      if (numDeletedRows == 0 && numDeletedCols == 0 && liftedNonzeros == 0)
        HPRESOLVE_CHECKED_CALL(liftingForProbing(postsolve_stack));
      // clear lifting opportunities
      liftingOpportunities.clear();
      implications.storeLiftingOpportunity = nullptr;
    }
  }

  mipsolver->profiling_->stop(kMipClockProbingPresolve);
  return checkLimits(postsolve_stack);
}

HPresolve::Result HPresolve::liftingForProbing(
    BeersPostsolveStack& postsolve_stack) {
  // this method implements lifting for probing as described by Achterberg et
  // al. (2019) Presolve Reductions in Mixed Integer Programming. INFORMS
  // Journal on Computing 32(2):473-506.
  BeersCliqueTable& cliquetable = mipsolver->mipdata_->cliquetable;
  const BeersDomain& domain = mipsolver->mipdata_->getDomain();

  // collect best lifting opportunity for each row in a vector
  typedef std::pair<BeersCliqueTable::CliqueVar, double> liftingvar;
  typedef std::tuple<BeersInt, std::vector<liftingvar>, double, BeersInt>
      liftingdata;
  std::vector<liftingdata> liftingtable;
  liftingtable.reserve(liftingOpportunities.size());

  // remember overall best score
  double bestscoretotal = -kBeersInf;

  // is lifting allowed to add non-zeros?
  const bool fillallowed = mipsolver->options_mip_->mip_lifting_for_probing > 0;

  // store clique variables and coefficients in a map
  auto comp = [](const BeersCliqueTable::CliqueVar& c1,
                 const BeersCliqueTable::CliqueVar& c2) {
    return c1.col < c2.col || (c1.col == c2.col && c1.val < c2.val);
  };
  std::map<BeersCliqueTable::CliqueVar, std::pair<double, BeersInt>,
           decltype(comp)>
      coefficients(comp);

  // consider lifting opportunities
  size_t numrowsremoved = 0;
  for (const auto& elm : liftingOpportunities) {
    // get row index and skip deleted rows; also skip complementarity
    // rows (belt for the storeLiftingOpportunity filter: lifting changes the
    // slack function, and the probing-redundancy removal below bypasses
    // checkRowRedundant's compl-row refusal)
    BeersInt row = elm.first;
    if (rowDeleted[row] || isComplRow(row)) continue;

    // do not add non-zeros to dense rows
    const bool dense =
        rowsize[row] >
        std::max(BeersInt{1000}, (model->num_col_ - numDeletedCols) / 20);

    // iterate over elements in hash tree
    const auto& htree = elm.second;
    bool isredundant = false;
    htree.for_each([&](const std::pair<BeersInt, BeersInt>& data, double coef) {
      BeersInt col = data.first;
      BeersInt val = data.second;
      BeersInt pos = findNonzero(row, col);
      isredundant = isredundant || htree.contains(std::make_pair(col, 1 - val));
      if (!dense && (fillallowed || pos != -1) && !colDeleted[col] &&
          !domain.isFixed(col))
        coefficients[BeersCliqueTable::CliqueVar{col, val}] = {coef, pos};
    });

    // remove redundant rows
    if (isredundant) {
      numrowsremoved++;
      postsolve_stack.redundantRow(row);
      removeRow(row);
      coefficients.clear();
      HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
      continue;
    }

    // skip rows with empty coefficient map
    if (coefficients.empty()) continue;

    // vector to hold best clique
    std::vector<liftingvar> bestclique;
    double bestscore = -kBeersInf;
    BeersInt bestnfill = 0;

    // lambda for computing coefficient difference
    auto computeCoeffDiff = [&](double newvalue, BeersInt nzpos) {
      return std::fabs(newvalue - (nzpos == -1 ? 0 : Avalue[nzpos]));
    };

    // store candidates in a vector
    std::vector<BeersCliqueTable::CliqueVar> candidates;
    candidates.reserve(coefficients.size());
    for (const auto& elm : coefficients) {
      candidates.push_back(elm.first);
      // initialize best clique
      double score = computeCoeffDiff(elm.second.first, elm.second.second);
      if (score > bestscore) {
        bestscore = score;
        bestnfill = elm.second.second == -1 ? 1 : 0;
        bestclique = {std::make_pair(elm.first, elm.second.first)};
      }
    }

    if (candidates.size() > 1) {
      // compute cliques
      auto cliques =
          cliquetable.computeMaximalCliques(candidates, primal_feastol);

      // identify clique with highest score
      for (const auto& clique : cliques) {
        BeersCDouble score = 0;
        BeersInt nfill = 0;
        for (const auto& cliquevar : clique) {
          score += computeCoeffDiff(coefficients[cliquevar].first,
                                    coefficients[cliquevar].second);
          if (coefficients[cliquevar].second == -1) nfill++;
        }
        if (score > bestscore) {
          bestscore = static_cast<double>(score);
          bestnfill = nfill;
          bestclique.clear();
          bestclique.reserve(clique.size());
          for (const auto& cliquevar : clique) {
            bestclique.emplace_back(cliquevar, coefficients[cliquevar].first);
          }
        }
      }
    }

    // store best clique
    liftingtable.emplace_back(row, bestclique, bestscore, bestnfill);
    bestscoretotal = std::max(bestscoretotal, bestscore);
    coefficients.clear();
  }

  // lambda for computing score
  auto computeOverallScore = [&](double score, BeersInt numelms,
                                 BeersInt numfillin) {
    const double weight = 0.5;
    return weight * (score / bestscoretotal) +
           (1 - weight) * static_cast<double>(numelms - numfillin) /
               static_cast<double>(numelms);
  };

  // sort according to score
  pdqsort(
      liftingtable.begin(), liftingtable.end(),
      [&](const liftingdata& opp1, const liftingdata& opp2) {
        double score1 = computeOverallScore(
            std::get<2>(opp1), static_cast<BeersInt>(std::get<1>(opp1).size()),
            std::get<3>(opp1));
        double score2 = computeOverallScore(
            std::get<2>(opp2), static_cast<BeersInt>(std::get<1>(opp2).size()),
            std::get<3>(opp2));
        return (score1 == score2 ? std::get<0>(opp1) < std::get<0>(opp2)
                                 : score1 > score2);
      });

  // perform actual lifting
  size_t nfill = 0;
  size_t nmod = 0;
  size_t numrowsmodified = 0;
  const size_t maxnfill = std::max(10 * liftingtable.size(),
                                   static_cast<size_t>(numNonzeros()) / 100);
  for (const auto& lifting : liftingtable) {
    // get clique
    BeersInt row = std::get<0>(lifting);
    const auto& bestclique = std::get<1>(lifting);

    // check against max. fill-in
    size_t newfill = static_cast<size_t>(std::get<3>(lifting));
    if (nfill + newfill > maxnfill) break;
    nfill += newfill;
    nmod += bestclique.size() - newfill;

    // update matrix
    BeersCDouble update = 0.0;
    for (const auto& elm : bestclique) {
      // get data
      const auto& cliquevar = std::get<0>(elm);
      const double& coeff = std::get<1>(elm);
      // add non-zero to matrix
      addToMatrix(row, cliquevar.col, coeff);
      // compute term to update left-hand / right-hand side
      if (cliquevar.val == 0) update += coeff;
    }

    // update left-hand / right-hand sides
    numrowsmodified++;
    if (model->row_lower_[row] != -kBeersInf)
      model->row_lower_[row] += static_cast<double>(update);
    if (model->row_upper_[row] != kBeersInf)
      model->row_upper_[row] += static_cast<double>(update);
  }

  beersLogDev(options->log_options, BeersLogType::kInfo,
              "Lifting for probing removed %d and modified %d row(s), added %d "
              "new and modified %d existing nonzero(s)\n",
              static_cast<int>(numrowsremoved),
              static_cast<int>(numrowsmodified), static_cast<int>(nfill),
              static_cast<int>(nmod));

  return Result::kOk;
}

void HPresolve::addToMatrix(const BeersInt row, const BeersInt col,
                            const double val) {
  BeersInt pos = findNonzero(row, col);

  markChangedRow(row);
  markChangedCol(col);

  if (pos == -1) {
    if (freeslots.empty()) {
      pos = static_cast<BeersInt>(Avalue.size());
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

    // remove implied bounds on row duals that where implied by this column's
    // dual constraint
    resetRowDualImpliedBoundsDerivedFromCol(col);

    // remove implied bounds on columns that where implied by this row
    resetColImpliedBoundsDerivedFromRow(row);

    // modifications to row invalidate lifting opportunities
    clearLiftingOpportunities(row);

  } else {
    double sum = Avalue[pos] + val;
    if (std::abs(sum) <= options->small_matrix_value) {
      unlink(pos);
    } else {
      // remove implied bounds on row duals that where implied by this column's
      // dual constraint
      resetRowDualImpliedBoundsDerivedFromCol(col);

      // remove implied bounds on columns that where implied by this row
      resetColImpliedBoundsDerivedFromRow(row);

      // modifications to row invalidate lifting opportunities
      clearLiftingOpportunities(row);

      // remove the locks and contribution to implied (dual) row bounds, then
      // add then again
      impliedRowBounds.remove(row, col, Avalue[pos]);
      impliedDualRowBounds.remove(col, row, Avalue[pos]);
      Avalue[pos] = sum;
      // value not zero, add new contributions and locks with opposite sign
      impliedRowBounds.add(row, col, Avalue[pos]);
      impliedDualRowBounds.add(col, row, Avalue[pos]);
    }
  }
}

BeersTripletListSlice HPresolve::getColumnVector(BeersInt col) const {
  return BeersTripletListSlice(Arow.data(), Avalue.data(), Anext.data(),
                               colhead[col]);
}

BeersTripletTreeSlicePreOrder HPresolve::getRowVector(BeersInt row) const {
  return BeersTripletTreeSlicePreOrder(
      Acol.data(), Avalue.data(), ARleft.data(), ARright.data(), rowroot[row]);
}

BeersTripletTreeSliceInOrder HPresolve::getSortedRowVector(BeersInt row) const {
  return BeersTripletTreeSliceInOrder(Acol.data(), Avalue.data(), ARleft.data(),
                                      ARright.data(), rowroot[row]);
}

void HPresolve::markRowDeleted(BeersInt row) {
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
}

void HPresolve::markColDeleted(BeersInt col) {
  assert(!colDeleted[col]);

  // prevents col from being added to change vector
  complC5TouchCol(col);
  changedColFlag[col] = true;
  colDeleted[col] = true;
  ++numDeletedCols;
}

HPresolve::Result HPresolve::changeColUpper(BeersInt col, double newUpper) {
  if (model->integrality_[col] != BeersVarType::kContinuous) {
    newUpper = std::floor(newUpper + primal_feastol);
    if (newUpper == model->col_upper_[col]) return Result::kOk;
  }

  double oldUpper = model->col_upper_[col];
  model->col_upper_[col] = newUpper;

  // a tighter upper bound may no longer be strictly implied; then the <= side
  // of the dual constraint is lost
  resetRowDualImpliedBoundsIfDualSideLost(col, false);

  HPRESOLVE_CHECKED_CALL(checkColBounds(col));

  for (const BeersSliceNonzero& nonzero : getColumnVector(col)) {
    impliedRowBounds.updatedVarUpper(nonzero.index(), col, nonzero.value(),
                                     oldUpper);
    markChangedRow(nonzero.index());
  }
  return Result::kOk;
}

HPresolve::Result HPresolve::changeColLower(BeersInt col, double newLower) {
  if (model->integrality_[col] != BeersVarType::kContinuous) {
    newLower = std::ceil(newLower - primal_feastol);
    if (newLower == model->col_lower_[col]) return Result::kOk;
  }

  double oldLower = model->col_lower_[col];
  model->col_lower_[col] = newLower;

  // a tighter lower bound may no longer be strictly implied; then the >= side
  // of the dual constraint is lost
  resetRowDualImpliedBoundsIfDualSideLost(col, true);

  HPRESOLVE_CHECKED_CALL(checkColBounds(col));

  for (const BeersSliceNonzero& nonzero : getColumnVector(col)) {
    impliedRowBounds.updatedVarLower(nonzero.index(), col, nonzero.value(),
                                     oldLower);
    markChangedRow(nonzero.index());
  }
  return Result::kOk;
}

HPresolve::Result HPresolve::changeColBounds(BeersInt col, double newLower,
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

HPresolve::Result HPresolve::checkColBounds(BeersInt col, bool* isFixed) {
  assert(!colDeleted[col]);
  double boundDiff = model->col_upper_[col] - model->col_lower_[col];
  if (isFixed != nullptr) *isFixed = false;
  if (boundDiff <= primal_feastol &&
      (boundDiff <= options->small_matrix_value ||
       getMaxAbsColVal(col) * boundDiff <= primal_feastol)) {
    // check for primal infeasibility
    if (boundDiff < -primal_feastol) return Result::kPrimalInfeasible;
    // check for unboundedness
    if (std::abs(model->col_lower_[col]) == kBeersInf)
      return Result::kDualInfeasible;
    // column is fixed
    if (isFixed != nullptr) *isFixed = true;
  }
  return Result::kOk;
}

void HPresolve::changeRowDualUpper(BeersInt row, double newUpper) {
  double oldUpper = rowDualUpper[row];
  rowDualUpper[row] = newUpper;

  // printf("tightening upper bound of column %" BEERSINT_FORMAT " from %.15g to
  // %.15g\n", col,
  //        oldUpper, newUpper);
  for (const BeersSliceNonzero& nonzero : getRowVector(row)) {
    impliedDualRowBounds.updatedVarUpper(nonzero.index(), row, nonzero.value(),
                                         oldUpper);
    markChangedCol(nonzero.index());
  }
}

void HPresolve::changeRowDualLower(BeersInt row, double newLower) {
  double oldLower = rowDualLower[row];
  rowDualLower[row] = newLower;
  // printf("tightening lower bound of column %" BEERSINT_FORMAT " from %.15g to
  // %.15g\n", col,
  //        oldLower, newLower);

  for (const BeersSliceNonzero& nonzero : getRowVector(row)) {
    impliedDualRowBounds.updatedVarLower(nonzero.index(), row, nonzero.value(),
                                         oldLower);
    markChangedCol(nonzero.index());
  }
}

void HPresolve::changeImplColUpper(BeersInt col, double newUpper,
                                   BeersInt originRow) {
  // Do not record implied bounds for a complementarity member. The LP
  // relaxation omits complementarity, so an implied bound on a member
  // (slack/dual) can be invalid; recording it lets downstream reductions treat
  // the member as implied-free / push its bound, ultimately fixing it or
  // collapsing the (KKT) row it lives in. Member bounds are managed only by
  // complementarityBoundTighten. See hasComplementarity().
  if (hasComplementarity() && isComplMember(col)) return;
  double oldImplUpper = implColUpper[col];
  BeersInt oldUpperSource = colUpperSource[col];
  if (oldImplUpper >= model->col_upper_[col] - primal_feastol &&
      newUpper < model->col_upper_[col] - primal_feastol) {
    // the dual constraint can be considered a >= constraint and was free, or a
    // <= constraint before
    markChangedCol(col);
  }
  bool newImpliedFree =
      isLowerImplied(col) &&
      oldImplUpper > model->col_upper_[col] + primal_feastol &&
      newUpper <= model->col_upper_[col] + primal_feastol;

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

  for (const BeersSliceNonzero& nonzero : getColumnVector(col)) {
    impliedRowBounds.updatedImplVarUpper(nonzero.index(), col, nonzero.value(),
                                         oldImplUpper, oldUpperSource);
    if (newImpliedFree && isDualImpliedFree(nonzero.index()))
      substitutionOpportunities.emplace_back(nonzero.index(), col);

    markChangedRow(nonzero.index());
  }
}

void HPresolve::changeImplColLower(BeersInt col, double newLower,
                                   BeersInt originRow) {
  // See changeImplColUpper: never record implied bounds for a complementarity
  // member (they can be invalid under complementarity and drive it empty/fixed).
  if (hasComplementarity() && isComplMember(col)) return;
  double oldImplLower = implColLower[col];
  BeersInt oldLowerSource = colLowerSource[col];
  if (oldImplLower <= model->col_lower_[col] + primal_feastol &&
      newLower > model->col_lower_[col] + primal_feastol) {
    // the dual constraint can additionally be considered a <= constraint and
    // was free, or a >= constraint before
    markChangedCol(col);
  }
  bool newImpliedFree =
      isUpperImplied(col) &&
      oldImplLower < model->col_lower_[col] - primal_feastol &&
      newLower >= model->col_lower_[col] - primal_feastol;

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

  for (const BeersSliceNonzero& nonzero : getColumnVector(col)) {
    impliedRowBounds.updatedImplVarLower(nonzero.index(), col, nonzero.value(),
                                         oldImplLower, oldLowerSource);
    if (newImpliedFree && isDualImpliedFree(nonzero.index()))
      substitutionOpportunities.emplace_back(nonzero.index(), col);

    markChangedRow(nonzero.index());
  }
}

void HPresolve::changeImplRowDualUpper(BeersInt row, double newUpper,
                                       BeersInt originCol) {
  double oldImplUpper = implRowDualUpper[row];
  BeersInt oldUpperSource = rowDualUpperSource[row];

  if (oldImplUpper >= -options->dual_feasibility_tolerance &&
      newUpper < -options->dual_feasibility_tolerance)
    markChangedRow(row);

  bool newDualImplied =
      !isDualImpliedFree(row) &&
      oldImplUpper > rowDualUpper[row] + options->dual_feasibility_tolerance &&
      newUpper <= rowDualUpper[row] + options->dual_feasibility_tolerance;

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

  for (const BeersSliceNonzero& nonzero : getRowVector(row)) {
    impliedDualRowBounds.updatedImplVarUpper(
        nonzero.index(), row, nonzero.value(), oldImplUpper, oldUpperSource);
    markChangedCol(nonzero.index());

    if (newDualImplied && isImpliedFree(nonzero.index()))
      substitutionOpportunities.emplace_back(row, nonzero.index());
  }
}

void HPresolve::changeImplRowDualLower(BeersInt row, double newLower,
                                       BeersInt originCol) {
  double oldImplLower = implRowDualLower[row];
  BeersInt oldLowerSource = rowDualLowerSource[row];

  if (oldImplLower <= options->dual_feasibility_tolerance &&
      newLower > options->dual_feasibility_tolerance)
    markChangedRow(row);

  bool newDualImplied =
      !isDualImpliedFree(row) &&
      oldImplLower < rowDualLower[row] - options->dual_feasibility_tolerance &&
      newLower >= rowDualLower[row] - options->dual_feasibility_tolerance;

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

  for (const BeersSliceNonzero& nonzero : getRowVector(row)) {
    impliedDualRowBounds.updatedImplVarLower(
        nonzero.index(), row, nonzero.value(), oldImplLower, oldLowerSource);
    markChangedCol(nonzero.index());

    if (newDualImplied && isImpliedFree(nonzero.index()))
      substitutionOpportunities.emplace_back(row, nonzero.index());
  }
}

HPresolve::Result HPresolve::scaleMIP(BeersPostsolveStack& postsolve_stack) {
  for (BeersInt i = 0; i < model->num_row_; ++i) {
    if (rowDeleted[i] || rowsize[i] < 1 ||
        rowsizeInteger[i] + rowsizeImplInt[i] == rowsize[i])
      continue;
    storeRow(i);

    double maxAbsVal = 0.0;

    for (size_t j = 0; j < rowpositions.size(); ++j) {
      BeersInt nzPos = rowpositions[j];
      if (model->integrality_[Acol[nzPos]] != BeersVarType::kContinuous)
        continue;

      maxAbsVal = std::max(std::abs(Avalue[nzPos]), maxAbsVal);
    }

    assert(maxAbsVal != 0.0);

    double scale = std::exp2(std::round(-std::log2(maxAbsVal)));
    if (scale == 1.0) continue;

    if (model->row_upper_[i] == kBeersInf) scale = -scale;

    scaleStoredRow(i, scale);
  }

  for (BeersInt i = 0; i < model->num_col_; ++i) {
    if (colDeleted[i] || colsize[i] < 1 ||
        model->integrality_[i] != BeersVarType::kContinuous)
      continue;
    // A bound-aware pair's reference bound (bound_val) is a snapshot in
    // this column's ORIGINAL units.  A pure scaling changes the units but
    // -- deliberately -- not origColZeroSetChanged, so the remap would
    // carry a bound_val that no longer means the column's bound: the
    // propagation/branching pins would then act at the wrong value.  Skip
    // such primals; zero-bound members are scale-invariant and stay
    // eligible.
    if (i < (BeersInt)colBoundPairPrimal.size() && colBoundPairPrimal[i])
      continue;

    double maxAbsVal = 0;

    for (const BeersSliceNonzero& nonz : getColumnVector(i)) {
      maxAbsVal = std::max(std::abs(nonz.value()), maxAbsVal);
    }

    double scale = std::exp2(std::round(-std::log2(maxAbsVal)));
    if (scale == 1.0) continue;

    HPRESOLVE_CHECKED_CALL(transformColumn(postsolve_stack, i, scale, 0.0));
  }
  return Result::kOk;
}

HPresolve::Result HPresolve::applyConflictGraphSubstitutions(
    BeersPostsolveStack& postsolve_stack, BeersInt& numDelCol) {
  BeersCliqueTable& cliquetable = mipsolver->mipdata_->cliquetable;
  BeersImplications& implications = mipsolver->mipdata_->implications;
  for (const auto& substitution : implications.substitutions) {
    if (colDeleted[substitution.substcol] || colDeleted[substitution.staycol])
      continue;

    // Never substitute out a complementarity-pair column (same rule as
    // doubletonEq above).  BeersImplications records substcol = implcol for
    // ANY column fixed on both branches of a binary probe, so a continuous
    // lambda/slack member is a legal target here on any KKT model with an
    // integer leader column.  substitute() only ASSERTS this, which is a
    // no-op in Release: the member would be markColDeleted'd with no
    // complColFixValue entry, and shrinkProblem then drops the pair with no
    // verdict -- the complementarity constraint silently disappears and the
    // model is relaxed.  Unlike doubletonEq we cannot swap the roles here:
    // the affine direction is fixed by the recorded implication.
    if (isComplMember(substitution.substcol)) continue;

    ++numDelCol;

    postsolve_stack.doubletonEquation(
        -1, substitution.substcol, substitution.staycol, 1.0,
        -substitution.scale, substitution.offset,
        model->col_lower_[substitution.substcol],
        model->col_upper_[substitution.substcol], 0.0, false, false,
        BeersPostsolveStack::RowType::kEq, BeersEmptySlice());
    markColDeleted(substitution.substcol);
    substitute(substitution.substcol, substitution.staycol, substitution.offset,
               substitution.scale);
    HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
  }

  implications.substitutions.clear();

  for (BeersCliqueTable::Substitution subst : cliquetable.getSubstitutions()) {
    if (colDeleted[subst.substcol] || colDeleted[subst.replace.col]) continue;

    // Same complementarity refusal as the implication loop above.
    if (isComplMember(subst.substcol)) continue;

    double scale;
    double offset;

    ++numDelCol;

    if (subst.replace.val == 0) {
      scale = -1.0;
      offset = 1.0;
    } else {
      scale = 1.0;
      offset = 0.0;
    }

    postsolve_stack.doubletonEquation(
        -1, subst.substcol, subst.replace.col, 1.0, -scale, offset,
        model->col_lower_[subst.substcol], model->col_upper_[subst.substcol],
        0.0, false, false, BeersPostsolveStack::RowType::kEq,
        BeersEmptySlice());
    markColDeleted(subst.substcol);
    substitute(subst.substcol, subst.replace.col, offset, scale);
    HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
  }

  cliquetable.getSubstitutions().clear();

  return Result::kOk;
}

void HPresolve::getRowPositions(BeersInt row,
                                std::vector<BeersInt>& myrowpositions) const {
  myrowpositions.clear();

  auto rowvector = getSortedRowVector(row);
  for (auto rowiter = rowvector.begin(); rowiter != rowvector.end(); ++rowiter)
    myrowpositions.push_back(rowiter.position());
  if (complTimingEnabled) {
    ++complTiming.nStoreRowCalls;
    complTiming.nStoreRowNz += (int64_t)myrowpositions.size();
  }
}

void HPresolve::storeRow(BeersInt row) { getRowPositions(row, rowpositions); }

BeersTripletPositionSlice HPresolve::getStoredRow() const {
  return BeersTripletPositionSlice(Acol.data(), Avalue.data(),
                                   rowpositions.data(), rowpositions.size());
}

bool HPresolve::okFromCSC(const std::vector<double>& Aval,
                          const std::vector<BeersInt>& Aindex,
                          const std::vector<BeersInt>& Astart) {
  Avalue.clear();
  Acol.clear();
  Arow.clear();

  freeslots.clear();
  if (!okAssign(colhead, model->num_col_, BeersInt{-1})) return false;
  if (!okAssign(rowroot, model->num_row_, BeersInt{-1})) return false;
  if (!okAssign(colsize, model->num_col_)) return false;
  if (!okAssign(rowsize, model->num_row_)) return false;
  if (!okAssign(rowsizeInteger, model->num_row_)) return false;
  if (!okAssign(rowsizeImplInt, model->num_row_)) return false;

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

  BeersInt ncol = static_cast<BeersInt>(Astart.size()) - 1;
  assert(static_cast<size_t>(ncol) == colhead.size());
  BeersInt nnz = static_cast<BeersInt>(Aval.size());

  Avalue = Aval;
  if (!okReserve(Acol, nnz)) return false;
  if (!okReserve(Arow, nnz)) return false;

  for (BeersInt i = 0; i != ncol; ++i) {
    BeersInt collen = Astart[i + 1] - Astart[i];
    Acol.insert(Acol.end(), collen, i);
    Arow.insert(Arow.end(), Aindex.begin() + Astart[i],
                Aindex.begin() + Astart[i + 1]);
  }

  if (!okResize(Anext, nnz)) return false;
  if (!okResize(Aprev, nnz)) return false;
  if (!okResize(ARleft, nnz)) return false;
  if (!okResize(ARright, nnz)) return false;
  for (BeersInt pos = 0; pos != nnz; ++pos) link(pos);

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
    for (BeersInt i = 0; i != model->num_row_; ++i) {
      // register equation
      if (isEquation(i)) eqiters[i] = equations.emplace(rowsize[i], i).first;
    }
  }
  return true;
}

bool HPresolve::okFromCSR(const std::vector<double>& ARval,
                          const std::vector<BeersInt>& ARindex,
                          const std::vector<BeersInt>& ARstart) {
  Avalue.clear();
  Acol.clear();
  Arow.clear();

  freeslots.clear();
  if (!okAssign(colhead, model->num_col_, BeersInt{-1})) return false;
  if (!okAssign(rowroot, model->num_row_, BeersInt{-1})) return false;
  if (!okAssign(colsize, model->num_col_)) return false;
  if (!okAssign(rowsize, model->num_row_)) return false;
  if (!okAssign(rowsizeInteger, model->num_row_)) return false;
  if (!okAssign(rowsizeImplInt, model->num_row_)) return false;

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

  BeersInt nrow = static_cast<BeersInt>(ARstart.size()) - 1;
  assert(static_cast<size_t>(nrow) == rowroot.size());
  BeersInt nnz = static_cast<BeersInt>(ARval.size());

  Avalue = ARval;
  if (!okReserve(Acol, nnz)) return false;
  if (!okReserve(Arow, nnz)) return false;
  //  entries.reserve(nnz);

  for (BeersInt i = 0; i != nrow; ++i) {
    Arow.insert(Arow.end(), ARstart[i + 1] - ARstart[i], i);
    Acol.insert(Acol.end(), ARindex.begin() + ARstart[i],
                ARindex.begin() + ARstart[i + 1]);
  }

  if (!okResize(Anext, nnz)) return false;
  if (!okResize(Aprev, nnz)) return false;
  if (!okResize(ARleft, nnz)) return false;
  if (!okResize(ARright, nnz)) return false;
  for (BeersInt pos = 0; pos != nnz; ++pos) link(pos);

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
    for (BeersInt i = 0; i != nrow; ++i) {
      // register equation
      if (isEquation(i)) eqiters[i] = equations.emplace(rowsize[i], i).first;
    }
  }
  return true;
}

BeersInt HPresolve::countFillin(BeersInt row) {
  BeersInt fillin = 0;
  for (BeersInt rowiter : rowpositions) {
    if (findNonzero(row, Acol[rowiter]) == -1) fillin += 1;
  }

  return fillin;
}

void HPresolve::reinsertEquation(BeersInt row) {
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

HPresolve::Result HPresolve::transformColumn(
    BeersPostsolveStack& postsolve_stack, BeersInt col, double scale,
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
    const BeersInt oc = postsolve_stack.getOrigColIndex(col);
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

    for (const BeersSliceNonzero& nonzero : getColumnVector(col)) {
      impliedRowBounds.updatedVarLower(nonzero.index(), col, nonzero.value(),
                                       oldLower);
      impliedRowBounds.updatedVarUpper(nonzero.index(), col, nonzero.value(),
                                       oldUpper);
    }

    double oldImplLower = implColLower[col];
    double oldImplUpper = implColUpper[col];
    implColLower[col] -= constant;
    implColUpper[col] -= constant;

    for (const BeersSliceNonzero& nonzero : getColumnVector(col)) {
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

  for (BeersInt coliter = colhead[col]; coliter != -1;
       coliter = Anext[coliter]) {
    double val = Avalue[coliter];
    Avalue[coliter] *= scale;
    BeersInt row = Arow[coliter];
    double rowConstant = val * constant;
    if (model->row_lower_[row] != -kBeersInf)
      model->row_lower_[row] -= rowConstant;
    if (model->row_upper_[row] != kBeersInf)
      model->row_upper_[row] -= rowConstant;
  }

  // finally, use utility methods for rounding scaled bounds of
  // integer-constrained variables and updating bounds on constraint activities
  // accordingly. this should not be done before the preceding bound updates
  // (scaling and swaps) and matrix updates. we rely on the integrality status
  // being already updated to the newly scaled column by the caller, if
  // necessary.
  if (model->integrality_[col] != BeersVarType::kContinuous)
    HPRESOLVE_CHECKED_CALL(
        changeColBounds(col, model->col_lower_[col], model->col_upper_[col]));

  markChangedCol(col);
  return Result::kOk;
}

void HPresolve::scaleRow(BeersInt row, double scale, bool integral) {
  storeRow(row);

  scaleStoredRow(row, scale, integral);
}

void HPresolve::scaleStoredRow(BeersInt row, double scale, bool integral) {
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

  if (integral) {
    if (model->row_upper_[row] != kBeersInf)
      model->row_upper_[row] = std::round(model->row_upper_[row]);
    if (model->row_lower_[row] != -kBeersInf)
      model->row_lower_[row] = std::round(model->row_lower_[row]);
  }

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
    // presolve exit (see ComplementarityRowPair).
    if (isComplRow(row))
      for (auto& rpair : model->bilevel_.row_pairs)
        if (rpair.first == row) rpair.at_upper = !rpair.at_upper;
  }
}

void HPresolve::substitute(BeersInt row, BeersInt col, double rhs) {
  // Complementarity-member columns must never reach here: they are excluded
  // from free-column substitution and from being the substituted column in
  // doubleton equations (see isComplMember guards).
  assert(!isComplMember(col));
  assert(!rowDeleted[row]);
  assert(!colDeleted[col]);
  BeersInt pos = findNonzero(row, col);
  assert(pos != -1);

  assert(Arow[pos] == row);
  assert(Acol[pos] == col);
  double substrowscale = -1.0 / Avalue[pos];
  assert(isImpliedFree(col));

  markRowDeleted(row);
  markColDeleted(col);

  // substitute the column in each row where it occurs
  for (BeersInt coliter = colhead[col]; coliter != -1;) {
    BeersInt colrow = Arow[coliter];
    double colval = Avalue[coliter];

    // walk to the next position before doing any modifications, because
    // the current position will be deleted in the loop below
    assert(Acol[coliter] == col);
    BeersInt colpos = coliter;
    coliter = Anext[coliter];

    // skip the row that is used for substitution
    if (row == colrow) continue;

    assert(findNonzero(colrow, col) != -1);

    // cancels out and bounds of dual row for this column do not need to be
    // updated
    unlink(colpos);

    // printf("\nbefore substitution: ");
    // debugPrintRow(colrow);

    // determine the scale for the substitution row for addition to this row
    double scale = colval * substrowscale;

    // adjust the sides
    if (model->row_lower_[colrow] != -kBeersInf)
      model->row_lower_[colrow] += scale * rhs;

    if (model->row_upper_[colrow] != kBeersInf)
      model->row_upper_[colrow] += scale * rhs;

    for (BeersInt rowiter : rowpositions) {
      assert(Arow[rowiter] == row);

      if (Acol[rowiter] != col)
        addToMatrix(colrow, Acol[rowiter], scale * Avalue[rowiter]);
    }

    // check if this is an equation row and it now has a different size
    reinsertEquation(colrow);
    // printf("after substitution: ");
    // debugPrintRow(colrow);
  }

  assert(colsize[col] == 1);

  // substitute column in the objective function
  if (model->col_cost_[col] != 0.0) {
    BeersCDouble objscale =
        static_cast<BeersCDouble>(model->col_cost_[col]) * substrowscale;
    model->offset_ = static_cast<double>(model->offset_ - objscale * rhs);
    assert(std::isfinite(model->offset_));
    for (BeersInt rowiter : rowpositions) {
      // printf("changing col cost to %g = %g + %g * %g\n",
      // double(model->col_cost_[Acol[rowiter]] + objscale * Avalue[rowiter]),
      // model->col_cost_[Acol[rowiter]], double(objscale), Avalue[rowiter]);
      model->col_cost_[Acol[rowiter]] = static_cast<double>(
          model->col_cost_[Acol[rowiter]] + objscale * Avalue[rowiter]);
      if (std::abs(model->col_cost_[Acol[rowiter]]) <=
          options->small_matrix_value)
        model->col_cost_[Acol[rowiter]] = 0.0;
    }
    assert(std::abs(model->col_cost_[col]) <=
           std::max(options->dual_feasibility_tolerance,
                    static_cast<double>(kBeersTiny * abs(objscale))));
    model->col_cost_[col] = 0.0;
  }

  // finally remove the entries of the row that was used for substitution
  for (BeersInt rowiter : rowpositions) unlink(rowiter);
}

void HPresolve::toCSC(std::vector<double>& Aval, std::vector<BeersInt>& Aindex,
                      std::vector<BeersInt>& Astart) {
  // set up the column starts using the column size array
  size_t numcol = colsize.size();
  Astart.resize(numcol + 1);
  BeersInt nnz = 0;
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
    BeersInt pos = Astart[Acol[i] + 1] - colsize[Acol[i]];
    --colsize[Acol[i]];
    assert(colsize[Acol[i]] >= 0);
    Aval[pos] = Avalue[i];
    Aindex[pos] = Arow[i];
  }
}

HPresolve::Result HPresolve::doubletonEq(BeersPostsolveStack& postsolve_stack,
                                         BeersInt row,
                                         BeersPostsolveStack::RowType rowType) {
  assert(analysis_.allow_rule_[kPresolveRuleDoubletonEquation]);
  const bool logging_on = analysis_.logging_on_;
  if (logging_on)
    analysis_.startPresolveRuleLog(kPresolveRuleDoubletonEquation);
  assert(!rowDeleted[row]);
  assert(rowsize[row] == 2);
  assert(isEquation(row));

  // printf("doubleton equation: ");
  // debugPrintRow(row);
  BeersInt nzPos1 = rowroot[row];
  BeersInt nzPos2 = ARright[nzPos1] != -1 ? ARright[nzPos1] : ARleft[nzPos1];

  auto colAtPos1Better = [&]() {
    if (model->integrality_[Acol[nzPos1]] == BeersVarType::kInteger) {
      if (model->integrality_[Acol[nzPos2]] == BeersVarType::kInteger) {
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
      if (model->integrality_[Acol[nzPos2]] == BeersVarType::kInteger) {
        // one col is integral, substitute the continuous one
        return true;
      } else {
        // both columns continuous the one with a larger absolute coefficient
        // value if the difference is more than factor 2, and otherwise the one
        // with fewer nonzeros if those are equal
        BeersInt col1Size = colsize[Acol[nzPos1]];
        if (col1Size == 1)
          return true;
        else {
          BeersInt col2Size = colsize[Acol[nzPos2]];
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

  BeersInt substcol;
  BeersInt staycol;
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
  if (model->integrality_[substcol] == BeersVarType::kInteger &&
      model->integrality_[staycol] != BeersVarType::kInteger)
    return Result::kOk;

  double rhs = model->row_upper_[row];
  if (model->integrality_[substcol] == BeersVarType::kInteger &&
      model->integrality_[staycol] == BeersVarType::kInteger) {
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
    stayImplLower = substLower == -kBeersInf
                        ? -kBeersInf
                        : static_cast<double>((static_cast<BeersCDouble>(rhs) -
                                               substcoef * substLower) /
                                              staycoef);
    stayImplUpper = substUpper == kBeersInf
                        ? kBeersInf
                        : static_cast<double>((static_cast<BeersCDouble>(rhs) -
                                               substcoef * substUpper) /
                                              staycoef);
  } else {
    stayImplLower = substUpper == kBeersInf
                        ? -kBeersInf
                        : static_cast<double>((static_cast<BeersCDouble>(rhs) -
                                               substcoef * substUpper) /
                                              staycoef);
    stayImplUpper = substLower == -kBeersInf
                        ? kBeersInf
                        : static_cast<double>((static_cast<BeersCDouble>(rhs) -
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
  markColDeleted(substcol);
  removeRow(row);
  substitute(substcol, staycol, rhs / substcoef, -staycoef / substcoef);

  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleDoubletonEquation);

  // since a column was deleted we might have new row singletons which we
  // immediately remove
  HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));

  return checkLimits(postsolve_stack);
}

HPresolve::Result HPresolve::singletonRow(BeersPostsolveStack& postsolve_stack,
                                          BeersInt row) {
  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleSingletonRow);
  assert(!rowDeleted[row]);
  assert(rowsize[row] == 1);

  // the tree of nonzeros of this row should just contain the single nonzero
  BeersInt nzPos = rowroot[row];
  assert(nzPos != -1);
  // nonzero should have the row in the row array
  assert(Arow[nzPos] == row);
  // tree with one element should not have children
  assert(ARleft[nzPos] == -1);
  assert(ARright[nzPos] == -1);

  BeersInt col = Acol[nzPos];
  double val = Avalue[nzPos];

  // printf("singleton row\n");
  // debugPrintRow(row);
  // delete row singleton nonzero directly, we have all information that we need
  // in local variables
  markRowDeleted(row);
  unlink(nzPos);

  // check for simple
  if (val > 0) {
    if (model->col_upper_[col] * val <=
            model->row_upper_[row] + primal_feastol &&
        model->col_lower_[col] * val >=
            model->row_lower_[row] - primal_feastol) {
      postsolve_stack.redundantRow(row);
      analysis_.logging_on_ = logging_on;
      if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleSingletonRow);
      return checkLimits(postsolve_stack);
    }
  } else {
    if (model->col_lower_[col] * val <=
            model->row_upper_[row] + primal_feastol &&
        model->col_upper_[col] * val >=
            model->row_lower_[row] - primal_feastol) {
      postsolve_stack.redundantRow(row);
      analysis_.logging_on_ = logging_on;
      if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleSingletonRow);
      return checkLimits(postsolve_stack);
    }
  }

  // zeros should not be linked in the matrix
  assert(std::fabs(val) > options->small_matrix_value);

  double newColUpper = kBeersInf;
  double newColLower = -kBeersInf;
  if (val > 0) {
    if (model->row_upper_[row] != kBeersInf)
      newColUpper = model->row_upper_[row] / val;
    if (model->row_lower_[row] != -kBeersInf)
      newColLower = model->row_lower_[row] / val;
  } else {
    if (model->row_upper_[row] != kBeersInf)
      newColLower = model->row_upper_[row] / val;
    if (model->row_lower_[row] != -kBeersInf)
      newColUpper = model->row_lower_[row] / val;
  }

  // use either the primal feasibility tolerance for the bound constraint or
  // for the singleton row including scaling, whichever is tighter.
  const double boundTol =
      std::max(primal_feastol / std::max(1.0, std::fabs(val)),
               std::numeric_limits<double>::epsilon());
  const bool isIntegral = model->integrality_[col] != BeersVarType::kContinuous;

  bool lowerTightened = newColLower > model->col_lower_[col] + boundTol;
  bool upperTightened = newColUpper < model->col_upper_[col] - boundTol;

  double lb, ub;
  if (lowerTightened) {
    if (isIntegral) newColLower = std::ceil(newColLower - boundTol);
    lb = newColLower;
  } else
    lb = model->col_lower_[col];

  if (upperTightened) {
    if (isIntegral) newColUpper = std::floor(newColUpper + boundTol);
    ub = newColUpper;
  } else
    ub = model->col_upper_[col];

  // printf("old bounds [%.15g,%.15g], new bounds [%.15g,%.15g] ... ",
  //        model->col_lower_[col], model->col_upper_[col], lb, ub);
  // check whether the bounds are equal in tolerances
  if (ub <= lb + primal_feastol) {
    // bounds could be infeasible or equal in tolerances, first check infeasible
    if (ub < lb - primal_feastol) return Result::kPrimalInfeasible;

    // bounds are equal in tolerances, if they have a slight infeasibility below
    // those tolerances or they have a slight numerical distance which changes
    // the largest contribution below feasibility tolerance then we can safely
    // set the bound to one of the values. To heuristically get rid of numerical
    // errors we choose the bound that was not tightened, or the midpoint if
    // both where tightened.
    if (ub < lb || (ub > lb && (ub - lb) * std::max(std::fabs(val),
                                                    getMaxAbsColVal(col)) <=
                                   primal_feastol)) {
      if (lowerTightened && upperTightened) {
        ub = 0.5 * (ub + lb);
        lb = ub;
        lowerTightened = lb > model->col_lower_[col];
        upperTightened = ub < model->col_upper_[col];
      } else if (lowerTightened) {
        lb = ub;
        lowerTightened = lb > model->col_lower_[col];
      } else {
        ub = lb;
        upperTightened = ub < model->col_upper_[col];
      }
    }
  }

  // printf("final bounds: [%.15g,%.15g]\n", lb, ub);

  postsolve_stack.singletonRow(row, col, val, lowerTightened, upperTightened);

  // just update bounds (and row activities)
  if (lowerTightened) HPRESOLVE_CHECKED_CALL(changeColLower(col, lb));
  // update bounds, or remove as fixed column directly
  if (ub == lb) {
    postsolve_stack.removedFixedCol(col, lb, model->col_cost_[col],
                                    getColumnVector(col));
    removeFixedCol(col);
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

HPresolve::Result HPresolve::singletonCol(BeersPostsolveStack& postsolve_stack,
                                          BeersInt col) {
  assert(colsize[col] == 1);
  assert(!colDeleted[col]);
  BeersInt nzPos = colhead[col];
  BeersInt row = Arow[nzPos];
  double colCoef = Avalue[nzPos];

  if (rowsize[row] == 1) {
    // Same guard as rowPresolve's size-1 dispatch: a complementarity
    // row must not be collapsed into a column bound.  This path bypasses
    // that dispatch, and the collapse goes through markRowDeleted, which --
    // unlike removeRow -- records no complRowDeletedResolved verdict, so the
    // pair would be dropped silently without even the relaxation warning.
    if (!isComplRow(row)) {
      HPRESOLVE_CHECKED_CALL(singletonRow(postsolve_stack, row););

      if (!colDeleted[col]) {
        assert(colsize[col] == 0);
        return emptyCol(postsolve_stack, col);
      }
      return Result::kOk;
    }
    return Result::kOk;
  }

  // detect strong / weak domination
  HPRESOLVE_CHECKED_CALL(detectDominatedCol(postsolve_stack, col, false));
  if (colDeleted[col]) return Result::kOk;

  // check if variable is implied integer
  if (mipsolver != nullptr)
    HPRESOLVE_CHECKED_CALL(
        static_cast<Result>(convertImpliedInteger(col, row)));

  // dual fixing
  HPRESOLVE_CHECKED_CALL(dualFixing(postsolve_stack, col));
  if (colDeleted[col]) return Result::kOk;

  // singleton column stuffing
  HPRESOLVE_CHECKED_CALL(singletonColStuffing(postsolve_stack, col));
  if (colDeleted[col]) return Result::kOk;

  // update column implied bounds
  HPRESOLVE_CHECKED_CALL(updateColImpliedBounds(row, col, colCoef));

  // update row dual implied bounds
  if (model->integrality_[col] != BeersVarType::kInteger)
    updateRowDualImpliedBounds(row, col, colCoef);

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
  if (isDualImpliedFree(row) && isImpliedFree(col) && !isComplMember(col) &&
      !isComplRow(row) && (isEquation(row) || !dualReductionsBanned()) &&
      analysis_.allow_rule_[kPresolveRuleFreeColSubstitution]) {
    if (model->integrality_[col] == BeersVarType::kInteger) {
      StatusResult impliedIntegral = isImpliedIntegral(col);
      HPRESOLVE_CHECKED_CALL(static_cast<Result>(impliedIntegral));
      if (!impliedIntegral) return Result::kOk;
    }
    const bool logging_on = analysis_.logging_on_;

    if (logging_on)
      analysis_.startPresolveRuleLog(kPresolveRuleFreeColSubstitution);

    // todo, store which side of an implied free dual variable needs to be used
    // for substitution
    storeRow(row);

    substituteFreeCol(postsolve_stack, row, col);

    analysis_.logging_on_ = logging_on;
    if (logging_on)
      analysis_.stopPresolveRuleLog(kPresolveRuleFreeColSubstitution);
    return checkLimits(postsolve_stack);
  }

  // todo: check for zero cost singleton and remove
  return Result::kOk;
}

void HPresolve::substituteFreeCol(BeersPostsolveStack& postsolve_stack,
                                  BeersInt row, BeersInt col,
                                  bool relaxRowDualBounds) {
  assert(!rowDeleted[row]);
  assert(!colDeleted[col]);
  assert(isDualImpliedFree(row));
  assert(isImpliedFree(col));

  BeersPostsolveStack::RowType rowType;
  double rhs;
  dualImpliedFreeGetRhsAndRowType(row, rhs, rowType, relaxRowDualBounds);

  postsolve_stack.freeColSubstitution(row, col, rhs, model->col_cost_[col],
                                      rowType, getStoredRow(),
                                      getColumnVector(col));

  // todo, check integrality of coefficients and allow this
  substitute(row, col, rhs);
}

HPresolve::Result HPresolve::rowPresolve(BeersPostsolveStack& postsolve_stack,
                                         BeersInt row) {
  assert(!rowDeleted[row]);

  const bool logging_on = analysis_.logging_on_;

  auto checkRowPrimalInfeasible = [&](BeersInt row) {
    if (impliedRowBounds.getSumLower(row) >
            model->row_upper_[row] + primal_feastol ||
        impliedRowBounds.getSumUpper(row) <
            model->row_lower_[row] - primal_feastol)
      return Result::kPrimalInfeasible;
    return Result::kOk;
  };

  // An implied row dual bound that the row's sides cannot carry shows that
  // the LP relaxation is dual infeasible. This is a statement about the LP
  // relaxation, which is not the problem being solved under complementarity
  // (see hasComplementarity()), so it is only drawn where dual reductions
  // are allowed.
  auto checkRowDualInfeasible = [&](BeersInt row) {
    if (dualReductionsBanned()) return Result::kOk;
    if ((implRowDualLower[row] > options->dual_feasibility_tolerance &&
         model->row_lower_[row] == -kBeersInf) ||
        (implRowDualUpper[row] < -options->dual_feasibility_tolerance &&
         model->row_upper_[row] == kBeersInf))
      return Result::kDualInfeasible;
    return Result::kOk;
  };

  auto checkRowRedundant = [&](BeersInt row) {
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

  // check for dual infeasibility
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

    for (const BeersSliceNonzero& nonzero : getRowVector(row)) {
      // get column index and coefficient
      BeersInt col = nonzero.index();
      double val = nonzero.value();

      // skip continuous variables and non-binary variables
      if (model->integrality_[col] == BeersVarType::kContinuous ||
          model->col_upper_[col] != model->col_lower_[col] + 1.0)
        continue;

      // lambda for computing offset
      auto computeOffset = [&](BeersInt col, double val) {
        return std::abs(val) *
               (static_cast<BeersCDouble>(model->col_upper_[col]) -
                static_cast<BeersCDouble>(model->col_lower_[col]));
      };

      auto degree1Tests = [&](BeersInt col, double val, BeersInt direction,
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
          col, val, BeersInt{1},
          impliedRowBounds.getSumUpperOrig(row, -computeOffset(col, val)),
          model->row_lower_[row]));
      HPRESOLVE_CHECKED_CALL(degree1Tests(
          col, val, BeersInt{-1},
          impliedRowBounds.getSumLowerOrig(row, computeOffset(col, val)),
          model->row_upper_[row]));
    }
  }

  // check for redundancy again
  HPRESOLVE_CHECKED_CALL(checkRowRedundant(row));
  if (rowDeleted[row]) return Result::kOk;

  auto checkRedundantBounds = [&](BeersInt col, BeersInt row) {
    // check if column singleton has redundant bounds
    assert(model->col_cost_[col] != 0.0);
    if (colsize[col] != 1) return Result::kOk;
    if (model->col_cost_[col] > 0) {
      assert(model->col_lower_[col] == -kBeersInf || !isLowerImplied(col) ||
             colLowerSource[col] == row);
      if (model->col_lower_[col] > implColLower[col] - primal_feastol)
        HPRESOLVE_CHECKED_CALL(changeColLower(col, -kBeersInf));
    } else {
      assert(model->col_upper_[col] == kBeersInf || !isUpperImplied(col) ||
             colUpperSource[col] == row);
      if (model->col_upper_[col] < implColUpper[col] + primal_feastol)
        HPRESOLVE_CHECKED_CALL(changeColUpper(col, kBeersInf));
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
  if (!isEquation(row) && !dualReductionsBanned()) {
    if (isImpliedEquationAtLower(row)) {
      // Convert to equality constraint (note that currently postsolve will not
      // know about this conversion)
      // save the source before the reset below can clear it
      BeersInt dualLowerSourceCol = rowDualLowerSource[row];
      model->row_upper_[row] = model->row_lower_[row];
      // Since row upper bound is now finite, lower bound on row dual is
      // -kBeersInf, and implied row dual bounds derived through the columns
      // of this row may be too tight
      changeRowDualLower(row, -kBeersInf);
      resetRowDualImpliedBoundsDerivedFromRowCols(row);
      if (mipsolver == nullptr)
        HPRESOLVE_CHECKED_CALL(checkRedundantBounds(dualLowerSourceCol, row));
    } else if (isImpliedEquationAtUpper(row)) {
      // Convert to equality constraint (note that currently postsolve will not
      // know about this conversion)
      // save the source before the reset below can clear it
      BeersInt dualUpperSourceCol = rowDualUpperSource[row];
      model->row_lower_[row] = model->row_upper_[row];
      // Since row lower bound is now finite, upper bound on row dual is
      // kBeersInf, and implied row dual bounds derived through the columns
      // of this row may be too tight
      changeRowDualUpper(row, kBeersInf);
      resetRowDualImpliedBoundsDerivedFromRowCols(row);
      if (mipsolver == nullptr)
        HPRESOLVE_CHECKED_CALL(checkRedundantBounds(dualUpperSourceCol, row));
    }
  }

  // Get row bounds
  double rowUpper = model->row_upper_[row];
  double rowLower = model->row_lower_[row];

  // Handle doubleton equations
  if (rowsize[row] == 2 && rowLower == rowUpper &&
      analysis_.allow_rule_[kPresolveRuleDoubletonEquation]) {
    BeersPostsolveStack::RowType rowType;
    if (origRowLower == origRowUpper) {
      rowType = BeersPostsolveStack::RowType::kEq;
    } else if (origRowUpper != kBeersInf) {
      rowType = BeersPostsolveStack::RowType::kLeq;
    } else {
      assert(origRowLower != -kBeersInf);
      rowType = BeersPostsolveStack::RowType::kGeq;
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
        for (const BeersSliceNonzero& nonz : getStoredRow()) {
          if (isComplMember(nonz.index())) {
            touchesComplementarity = true;
            break;
          }
        }
      }
      if (!touchesComplementarity && impliedRowLower != -kBeersInf &&
          impliedRowUpper != kBeersInf &&
          std::abs(impliedRowLower + impliedRowUpper - 2 * rowUpper) <=
              options->small_matrix_value) {
        // simple probing on equation case
        BeersInt binCol = -1;
        double binCoef = std::abs(impliedRowUpper - rowUpper);
        // store row
        storeRow(row);
        for (const BeersSliceNonzero& nonz : getStoredRow()) {
          if (std::abs(std::abs(nonz.value()) - binCoef) <=
                  options->small_matrix_value &&
              model->integrality_[nonz.index()] == BeersVarType::kInteger &&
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
          // printf("simple probing case on row of size %" BEERSINT_FORMAT
          // "\n", rowsize[row]);

          // Snapshot bounds as they may change when removing or substituting
          // a column, which would make future substitutions invalid
          std::vector<std::pair<double, double>> implVarSnapshot;
          implVarSnapshot.reserve(rowpositions.size());
          for (BeersInt rowiter : rowpositions) {
            BeersInt col = Acol[rowiter];
            implVarSnapshot.emplace_back(
                impliedRowBounds.getImplVarLower(row, col),
                impliedRowBounds.getImplVarUpper(row, col));
          }

          // iterate over non-zero positions instead of iterating over the
          // BeersMatrixSlice (provided by HPresolve::getStoredRow) because the
          // latter contains pointers to Acol and Avalue that may be invalidated
          // if these vectors are reallocated (see std::vector::push_back
          // performed in HPresolve::addToMatrix).
          for (size_t i = 0; i < rowpositions.size(); ++i) {
            BeersInt rowiter = rowpositions[i];
            BeersInt col = Acol[rowiter];
            assert(Arow[rowiter] == row);

            // skip binary column
            if (col == binCol) continue;

            // get column lower and upper bounds used to compute bounds on row
            // activities
            double col_lower = implVarSnapshot[i].first;
            double col_upper = implVarSnapshot[i].second;
            assert(col_lower != -kBeersInf);
            assert(col_upper != kBeersInf);

            if (model->col_lower_[col] == model->col_upper_[col]) {
              postsolve_stack.removedFixedCol(col, model->col_lower_[col], 0.0,
                                              BeersEmptySlice());
              removeFixedCol(col);
              continue;
            }

            auto remDoubletonEq = [&](BeersInt col, BeersInt binCol,
                                      BeersInt direction, double lower,
                                      double upper) {
              double bound = direction >= 0 ? upper : lower;
              double scale = direction * (lower - upper);
              double offset = bound - model->col_lower_[binCol] * scale;
              postsolve_stack.doubletonEquation(
                  -1, col, binCol, 1.0, -scale, offset, lower, upper, 0.0,
                  false, false, BeersPostsolveStack::RowType::kEq,
                  BeersEmptySlice());
              substitute(col, binCol, offset, scale);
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
            remDoubletonEq(
                col, binCol,
                std::signbit(binCoef) == std::signbit(Avalue[rowiter])
                    ? BeersInt{1}
                    : BeersInt{-1},
                col_lower, col_upper);
          }

          removeRow(row);
          HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
          return removeRowSingletons(postsolve_stack);
        }
      }

      if (rowsizeInteger[row] + rowsizeImplInt[row] >= rowsize[row] - 1) {
        BeersInt continuousCol = -1;
        double continuousCoef = 0.0;
        std::vector<double> rowCoefsInt;
        rowCoefsInt.reserve(rowsize[row]);
        storeRow(row);

        for (const BeersSliceNonzero& nonz : getStoredRow()) {
          if (model->integrality_[nonz.index()] == BeersVarType::kContinuous) {
            assert(continuousCoef == 0.0);
            continuousCoef = nonz.value();
            continuousCol = nonz.index();
            continue;
          }

          rowCoefsInt.push_back(nonz.value());
        }

        if (continuousCoef != 0.0) {
          rowCoefsInt.push_back(rowUpper);

          double intScale = BeersIntegers::integralScale(
              rowCoefsInt, options->small_matrix_value,
              options->small_matrix_value);

          if (intScale != 0 && intScale <= 1e3 &&
              // bound-aware pair primal: its reference bound is a snapshot
              // in the column's original units; a pure scaling would
              // silently invalidate it (see scaleMIP)
              !(continuousCol < (BeersInt)colBoundPairPrimal.size() &&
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
          double intScale = BeersIntegers::integralScale(
              rowCoefsInt, options->small_matrix_value,
              options->small_matrix_value);

          if (intScale != 0.0 && intScale <= 1e3) {
            double rhs = rowUpper * intScale;
            if (fractionality(rhs) > primal_feastol)
              return Result::kPrimalInfeasible;

            rhs = std::round(rhs);

            BeersInt x1Cand = -1;
            int64_t d = 0;

            for (BeersInt i = 0; i < static_cast<BeersInt>(rowpositions.size());
                 ++i) {
              int64_t newgcd =
                  d == 0 ? int64_t(std::abs(
                               std::round(intScale * Avalue[rowpositions[i]])))
                         : BeersIntegers::gcd(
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

            // The substitution x1 = d * z + b needs d, the gcd of the other
            // integer coefficients.  d == 0 means x1 is the only integer
            // entry left: a complementarity row is kept by the singleton
            // case above, so a singleton equation reaches this block, and
            // there is nothing to substitute.
            if (x1Cand != -1 && d != 0) {
              BeersInt x1Pos = rowpositions[x1Cand];
              BeersInt x1 = Acol[x1Pos];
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
                a1 = BeersIntegers::mod(a1, d);
                int64_t a1Inverse = BeersIntegers::modularInverse(a1, d);

                // now compute b = a1^-1 rhs (mod d)
                double b =
                    BeersIntegers::mod(a1Inverse * rhs, static_cast<double>(d));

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
                  removeFixedCol(x1);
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

      // Never scale a complementarity row to integral coefficients with
      // rounded sides, and never apply Chvatal-Gomory strengthening to it
      // (the same rule as the coefficient strengthening below): the result
      // is valid for the MIP feasible set but has a different slack
      // function.  -2 x0 + 6 x1 <= -1 becomes -x0 + 3 x1 <= -1, so the
      // point x0 = 1, x1 = 0 with slack 1 turns tight, and the pair then
      // treats the row as active and frees its dual, whose original row is
      // strictly slack.
      if (!isComplRow(row) &&
          rowsize[row] == rowsizeInteger[row] + rowsizeImplInt[row]) {
        std::vector<double> rowCoefs;
        std::vector<BeersInt> rowIndex;
        rowCoefs.reserve(rowsize[row]);
        rowIndex.reserve(rowsize[row]);

        for (const BeersSliceNonzero& nonz : getStoredRow()) {
          assert(nonz.value() != 0.0);
          rowCoefs.push_back(nonz.value());
          rowIndex.push_back(nonz.index());
        }

        double intScale = BeersIntegers::integralScale(
            rowCoefs,
            model->row_lower_[row] == -kBeersInf ? primal_feastol
                                                 : options->small_matrix_value,
            model->row_upper_[row] == kBeersInf ? primal_feastol
                                                : options->small_matrix_value);

        auto roundRhs = [&](BeersCDouble rhs, BeersCDouble& roundedRhs,
                            BeersCDouble& fractionRhs, double minRhsTightening,
                            bool& rhsTightened, BeersInt direction) {
          // round rhs
          roundedRhs = direction * floor(direction * rhs + primal_feastol);
          // compute fractional part
          fractionRhs = direction * (rhs - roundedRhs);
          // check if tightened
          rhsTightened =
              fractionRhs >= minRhsTightening - options->small_matrix_value;
        };

        auto checkScaleRow =
            [&](BeersInt row, BeersCDouble& roundedLhs,
                BeersCDouble& roundedRhs, BeersCDouble& fractionLhs,
                BeersCDouble& fractionRhs, double& minLhsTightening,
                double& minRhsTightening, double& maxVal, bool& lhsTightened,
                bool& rhsTightened, bool& isInfeasible, double intScale) {
              BeersCDouble lhs = model->row_lower_[row];
              BeersCDouble rhs = model->row_upper_[row];
              bool lhsFinite = lhs != -kBeersInf;
              bool rhsFinite = rhs != kBeersInf;
              if (lhsFinite) lhs = lhs * intScale;
              if (rhsFinite) rhs = rhs * intScale;
              roundedLhs = -kBeersInf;
              roundedRhs = kBeersInf;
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
                BeersCDouble scaleCoef =
                    static_cast<BeersCDouble>(rowCoefs[i]) * intScale;
                // round to the nearest integer
                BeersCDouble intCoef = floor(scaleCoef + 0.5);
                // compute difference
                BeersCDouble coefDelta = intCoef - scaleCoef;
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
                    if (ub == kBeersInf) return false;
                    lhs += ub * coefDelta;
                  }
                  minRhsTightening = std::max(-static_cast<double>(coefDelta),
                                              minRhsTightening);
                } else if (coefDelta > options->small_matrix_value) {
                  if (rhsFinite) {
                    if (ub == kBeersInf) return false;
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
                         lhsTightened, BeersInt{-1});
              if (rhsFinite)
                roundRhs(rhs, roundedRhs, fractionRhs, minRhsTightening,
                         rhsTightened, BeersInt{1});
              // check for infeasibility
              isInfeasible =
                  lhsFinite && rhsFinite && roundedRhs < roundedLhs - 0.5;
              return true;
            };

        auto scaleRow = [&](BeersInt row, BeersCDouble roundedLhs,
                            BeersCDouble roundedRhs, double scalar,
                            bool checkDelta) {
          // scale the row
          if (roundedLhs != -kBeersInf)
            model->row_lower_[row] = static_cast<double>(roundedLhs / scalar);
          if (roundedRhs != kBeersInf)
            model->row_upper_[row] = static_cast<double>(roundedRhs / scalar);
          for (size_t i = 0; i < rowCoefs.size(); ++i) {
            double delta = static_cast<double>(
                static_cast<BeersCDouble>(rowCoefs[i]) / scalar -
                Avalue[rowpositions[i]]);
            if (!checkDelta || std::fabs(delta) > options->small_matrix_value)
              addToMatrix(row, rowIndex[i], delta);
          }
        };

        auto scaleRowIntVals = [&](BeersInt row, BeersCDouble roundedLhs,
                                   BeersCDouble roundedRhs, double intScale,
                                   double maxVal) {
          // return if maximum value in scaled row or scalar are too large
          if (maxVal > 1000.0 && intScale > 100.0) return false;
          // the scale value is reasonably small, change the row values to be
          // integral
          scaleRow(row, roundedLhs, roundedRhs, 1.0, false);
          return true;
        };

        if (intScale != 0.0) {
          BeersCDouble roundedLhs;
          BeersCDouble roundedRhs;
          BeersCDouble fractionLhs;
          BeersCDouble fractionRhs;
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
                (lhsTightened && model->row_upper_[row] == kBeersInf) ||
                (rhsTightened && model->row_lower_[row] == -kBeersInf)) {
              // check if constraint can be scaled to integral values
              if (!scaleRowIntVals(row, roundedLhs, roundedRhs, intScale,
                                   maxVal)) {
                if (rangedOrEquationRow) {
                  // ranged or equation row
                  // scale value is large, just tighten the sides
                  roundedLhs /= intScale;
                  roundedRhs /= intScale;
                  if (roundedRhs < model->row_upper_[row] - primal_feastol)
                    model->row_upper_[row] = static_cast<double>(roundedRhs);
                  if (roundedLhs > model->row_lower_[row] + primal_feastol)
                    model->row_lower_[row] = static_cast<double>(roundedLhs);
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
          auto complementOrShift = [&](BeersInt direction, BeersCDouble& rhs,
                                       double& minAbsCoef, double& maxAbsCoef,
                                       double& dynamism) {
            minAbsCoef = kBeersInf;
            maxAbsCoef = 0.0;
            for (size_t i = 0; i < rowCoefs.size(); ++i) {
              // get column index and (absolute) coefficient
              BeersInt col = rowIndex[i];
              double val = direction * rowCoefs[i];
              double absval = std::abs(val);
              // compute minimum and maximum absolute coefficients along the way
              minAbsCoef = std::min(minAbsCoef, absval);
              maxAbsCoef = std::max(maxAbsCoef, absval);
              if (val < 0.0 && model->col_upper_[col] != kBeersInf) {
                // complement
                rhs -= val * static_cast<BeersCDouble>(model->col_upper_[col]);
              } else if (val > 0.0 && model->col_lower_[col] != -kBeersInf) {
                // shift
                rhs -= val * static_cast<BeersCDouble>(model->col_lower_[col]);
              } else {
                // unbounded variable; cannot shift or complement!
                return false;
              }
            }
            dynamism = maxAbsCoef / minAbsCoef;
            return true;
          };

          // undo shifting and complementation
          auto undoComplementOrShift = [&](BeersInt direction,
                                           BeersCDouble& roundedRhs) {
            for (size_t i = 0; i < rowCoefs.size(); ++i) {
              BeersInt col = rowIndex[i];
              double val = direction * rowCoefs[i];
              if (val < 0.0 && model->col_upper_[col] != kBeersInf) {
                // uncomplement
                roundedRowCoefs[i] = -roundedRowCoefs[i];
                roundedRhs += roundedRowCoefs[i] *
                              static_cast<BeersCDouble>(model->col_upper_[col]);
              } else if (val > 0.0 && model->col_lower_[col] != -kBeersInf) {
                // unshift
                roundedRhs += roundedRowCoefs[i] *
                              static_cast<BeersCDouble>(model->col_lower_[col]);
              }
              // flip coefficient sign for <= inequality
              roundedRowCoefs[i] *= direction;
            }
            // flip rhs sign for <= inequality
            roundedRhs *= direction;
          };

          // round row using given scalar
          auto roundRow = [&](double s, const BeersCDouble& rhs,
                              BeersCDouble& roundedRhs) {
            bool accept = false;
            // round rhs (using feasibility tolerance)
            BeersCDouble scalar = static_cast<BeersCDouble>(s);
            roundedRhs = ceil(rhs * scalar - primal_feastol);
            if (roundedRhs <= primal_feastol) return false;
            BeersCDouble rhsRatio = rhs / roundedRhs;

            for (size_t i = 0; i < rowCoefs.size(); ++i) {
              // coefficient sign has not been flipped for complemented
              // variables; take absolute value of coefficient.
              double absCoef = std::abs(rowCoefs[i]);
              // round coefficient
              roundedRowCoefs[i] =
                  static_cast<double>(ceil(absCoef * scalar - kBeersTiny));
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
            for (BeersInt t = 1; t <= 5; t++) {
              scalars.emplace(t / maxAbsCoef);
              scalars.emplace(t / minAbsCoef);
              scalars.emplace((2 * t - 1) / (2 * minAbsCoef));
            }
          };

          // try different scalars and return if an improving one was found
          auto rowCanBeTightened = [&](const BeersCDouble& rhs,
                                       BeersCDouble& roundedRhs) {
            for (double s : scalars) {
              if (roundRow(s, rhs, roundedRhs)) return true;
            }
            return false;
          };

          // replace the model row by the rounded one
          auto updateRow = [&](BeersInt row, BeersInt direction,
                               const BeersCDouble& roundedRhs) {
            if (direction < 0)
              model->row_upper_[row] = static_cast<double>(roundedRhs);
            else
              model->row_lower_[row] = static_cast<double>(roundedRhs);
            for (size_t i = 0; i < rowCoefs.size(); ++i) {
              double delta = static_cast<double>(
                  static_cast<BeersCDouble>(roundedRowCoefs[i]) - rowCoefs[i]);
              if (std::fabs(delta) > options->small_matrix_value)
                addToMatrix(row, rowIndex[i], delta);
            }
          };

          // convert to >= inequality
          // direction = -1: <= constraint, direction = 1: >= constraint
          BeersInt direction =
              model->row_upper_[row] != kBeersInf ? BeersInt{-1} : BeersInt{1};
          // get rhs
          BeersCDouble rhs =
              direction < 0 ? -model->row_upper_[row] : model->row_lower_[row];

          // initialise
          BeersCDouble roundedRhs = 0.0;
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

      auto strengthenCoefs = [&](BeersCDouble& rhs, BeersInt direction,
                                 BeersCDouble maxAbsCoefValue) {
        // iterate over non-zero positions instead of iterating over the
        // BeersMatrixSlice (provided by HPresolve::getStoredRow) because the
        // latter contains pointers to Acol and Avalue that may be invalidated
        // if these vectors are reallocated (see std::vector::push_back
        // performed in HPresolve::addToMatrix).
        for (BeersInt rowiter : rowpositions) {
          // max. absolute coefficient should not be negative
          assert(maxAbsCoefValue >= 0);

          // get column index and coefficient
          BeersInt col = Acol[rowiter];
          double val = direction * Avalue[rowiter];

          // get lower and upper bounds
          double col_lower = impliedRowBounds.getImplVarLower(row, col);
          double col_upper = impliedRowBounds.getImplVarUpper(row, col);

          // skip continuous variables
          if (model->integrality_[col] == BeersVarType::kContinuous) continue;

          if (val > maxAbsCoefValue + primal_feastol) {
            assert(col_upper != kBeersInf);
            // new matrix coefficient is direction * maxAbsCoefValue; subtract
            // existing matrix coefficient to get delta
            BeersCDouble delta = direction * (maxAbsCoefValue - val);
            addToMatrix(row, col, static_cast<double>(delta));
            rhs += delta * col_upper;
          } else if (val < -maxAbsCoefValue - primal_feastol) {
            assert(col_lower != -kBeersInf);
            // new matrix coefficient is (-direction) * maxAbsCoefValue;
            // subtract existing matrix coefficient to get delta
            BeersCDouble delta = -direction * (maxAbsCoefValue + val);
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
        if (model->row_lower_[row] == -kBeersInf) {
          // <= constraint: try to strengthen coefficients
          double impliedRowUpper = impliedRowBounds.getSumUpper(row);
          if (impliedRowUpper != kBeersInf) {
            BeersCDouble rhs = model->row_upper_[row];
            strengthenCoefs(rhs, BeersInt{1},
                            static_cast<BeersCDouble>(impliedRowUpper) -
                                model->row_upper_[row]);
            model->row_upper_[row] = static_cast<double>(rhs);
          }
        }

        if (model->row_upper_[row] == kBeersInf) {
          // >= constraint: try to strengthen coefficients
          double impliedRowLower = impliedRowBounds.getSumLower(row);
          if (impliedRowLower != -kBeersInf) {
            BeersCDouble rhs = model->row_lower_[row];
            strengthenCoefs(rhs, BeersInt{-1},
                            model->row_lower_[row] -
                                static_cast<BeersCDouble>(impliedRowLower));
            model->row_lower_[row] = static_cast<double>(rhs);
          }
        }
      }
    }
  }  // if (rowsizeInteger[row] != 0 || rowsizeImplInt[row] != 0) {

  // printf("implied bounds without tightenings: [%g,%g]\n", baseiRLower,
  //        baseiRUpper);

  auto checkForcingRow = [&](BeersInt row, BeersInt direction, double rowSide,
                             double impliedRowBound,
                             const BeersCDouble& dynamism,
                             BeersPostsolveStack::RowType rowType) {
    // A complementarity row is branched on and must survive; never treat it as
    // a forcing row (which would fix its variables and remove it).
    if (isComplRow(row)) return Result::kOk;
    // 1. direction =  1 (>=): forcing row if upper bound on constraint activity
    //                         is equal to row's lower bound
    // 2. direction = -1 (<=): forcing row if lower bound on constraint activity
    //                         is equal to row's upper bound
    // scale tolerance using dynamism (ratio between absolute largest and
    // smallest coefficients)
    if (direction * rowSide == -kBeersInf ||
        direction * impliedRowBound == kBeersInf ||
        abs(static_cast<BeersCDouble>(rowSide) -
            static_cast<BeersCDouble>(impliedRowBound)) >
            std::max(static_cast<double>(primal_feastol / dynamism),
                     std::numeric_limits<double>::epsilon()))
      return Result::kOk;

    // get stored row
    auto rowVector = getStoredRow();

    BeersInt nfixings = 0;
    for (const BeersSliceNonzero& nonzero : rowVector) {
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
    for (const BeersSliceNonzero& nonzero : rowVector) {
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

  if (analysis_.allow_rule_[kPresolveRuleForcingRow]) {
    // Allow rule to consider forcing rows

    // store row and compute dynamism
    storeRow(row);
    BeersCDouble dynamism = computeDynamism(getStoredRow());

    // >= inequality
    HPRESOLVE_CHECKED_CALL(
        checkForcingRow(row, BeersInt{1}, model->row_lower_[row],
                        impliedRowBounds.getSumUpperOrig(row), dynamism,
                        BeersPostsolveStack::RowType::kGeq));
    if (rowDeleted[row]) return Result::kOk;

    // <= inequality
    HPRESOLVE_CHECKED_CALL(
        checkForcingRow(row, BeersInt{-1}, model->row_upper_[row],
                        impliedRowBounds.getSumLowerOrig(row), dynamism,
                        BeersPostsolveStack::RowType::kLeq));
    if (rowDeleted[row]) return Result::kOk;
  }

  // update implied bounds of all columns in given row
  HPRESOLVE_CHECKED_CALL(updateColImpliedBounds(row));

  // extract variable bound constraints
  extractVarBounds(row);

  return checkLimits(postsolve_stack);
}

HPresolve::Result HPresolve::emptyCol(BeersPostsolveStack& postsolve_stack,
                                      BeersInt col) {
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
    // The column's pairs in list order (buildColPairIndex), so the first
    // target is the one a scan of the whole lists would meet first.
    if (!colPairIndexValid) buildColPairIndex();
    const auto& pairs = model->bilevel_.pairs;
    for (BeersInt i = colPairStart[col]; i < colPairStart[col + 1]; ++i) {
      const auto& pr = pairs[colPairIndex[i]];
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
    for (BeersInt i = 0; i < colRowPairCount[col]; ++i) addTarget(0.0);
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
  // Capacity guard (see capacityGuard()): an empty column that is not an
  // untransformed primal column is kept rather than fixed by its cost
  // (capacityGuardKeepsCol).
  if (capacityGuardKeepsCol(postsolve_stack, col)) return Result::kOk;
  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleEmptyCol);
  if ((model->col_cost_[col] > 0 && model->col_lower_[col] == -kBeersInf) ||
      (model->col_cost_[col] < 0 && model->col_upper_[col] == kBeersInf)) {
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
  } else if (model->col_lower_[col] != -kBeersInf) {
    HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, col));
  } else {
    fixColToZero(postsolve_stack, col);
  }

  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleEmptyCol);
  return checkLimits(postsolve_stack);
}

HPresolve::Result HPresolve::colPresolve(BeersPostsolveStack& postsolve_stack,
                                         BeersInt col) {
  assert(!colDeleted[col]);
  const bool logging_on = analysis_.logging_on_;

  // check bounds
  bool isFixed;
  HPRESOLVE_CHECKED_CALL(checkColBounds(col, &isFixed));
  if (isFixed) {
    // remove fixed column
    postsolve_stack.removedFixedCol(col, model->col_lower_[col],
                                    model->col_cost_[col],
                                    getColumnVector(col));
    removeFixedCol(col);
    return checkLimits(postsolve_stack);
  }

  switch (colsize[col]) {
    case 0:
      return emptyCol(postsolve_stack, col);
    case 1:
      return singletonCol(postsolve_stack, col);
    default:
      break;
  }

  // detect strong / weak domination
  HPRESOLVE_CHECKED_CALL(detectDominatedCol(postsolve_stack, col));
  if (colDeleted[col]) return Result::kOk;

  // column is not (weakly) dominated

  // integer columns cannot be used to tighten bounds on dual multipliers
  if (mipsolver != nullptr) {
    // lambda for changing implied row dual
    auto modifyImpliedRowDualBound = [&](BeersInt col, BeersInt row,
                                         BeersInt direction,
                                         bool isBoundImplied, BeersInt numInf) {
      if (isBoundImplied && row != -1 && numInf == 1 &&
          direction * model->col_cost_[col] >= 0 && !isRanged(row)) {
        BeersInt nzPos = findNonzero(row, col);

        if (model->integrality_[col] != BeersVarType::kInteger ||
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
    modifyImpliedRowDualBound(col, colLowerSource[col], BeersInt{1},
                              isLowerImpliedForDual(col),
                              impliedDualRowBounds.getNumInfSumUpperOrig(col));

    // if there is an infinite or redundant column upper bound, the reduced
    // cost of the column must not be negative (i.e. >= 0; the lower bound on
    // the reduced cost is zero).
    modifyImpliedRowDualBound(col, colUpperSource[col], BeersInt{-1},
                              isUpperImpliedForDual(col),
                              impliedDualRowBounds.getNumInfSumLowerOrig(col));

    // check if variable is implied integer
    HPRESOLVE_CHECKED_CALL(static_cast<Result>(convertImpliedInteger(col)));

    // shift integral variables to have a lower bound of zero
    if (model->integrality_[col] != BeersVarType::kContinuous &&
        model->col_lower_[col] != 0.0 &&
        (model->col_lower_[col] != -kBeersInf ||
         model->col_upper_[col] != kBeersInf) &&
        model->col_upper_[col] - model->col_lower_[col] > 0.5) {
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
  HPRESOLVE_CHECKED_CALL(dualFixing(postsolve_stack, col));
  if (colDeleted[col]) return Result::kOk;

  // singleton column stuffing
  HPRESOLVE_CHECKED_CALL(singletonColStuffing(postsolve_stack, col));
  if (colDeleted[col]) return Result::kOk;

  // update dual implied bounds of all rows in given column
  if (model->integrality_[col] != BeersVarType::kInteger)
    updateRowDualImpliedBounds(col);

  return Result::kOk;
}

HPresolve::Result HPresolve::detectDominatedCol(
    BeersPostsolveStack& postsolve_stack, BeersInt col,
    bool handleSingletonRows) {
  assert(!colDeleted[col]);

  // Dual reduction (dominated / forcing column): unsound when complementarity
  // is enforced outside the LP relaxation. See hasComplementarity().  Also
  // off under the capacity guard (see capacityGuard()).
  if (dualReductionsBanned()) return Result::kOk;

  // get bounds on column dual
  double colDualUpper =
      -impliedDualRowBounds.getSumLower(col, -model->col_cost_[col]);
  double colDualLower =
      -impliedDualRowBounds.getSumUpper(col, -model->col_cost_[col]);

  // compute dynamism
  BeersCDouble dynamism = computeDynamism(getColumnVector(col));

  const bool logging_on = analysis_.logging_on_;

  auto dominatedCol = [&](BeersInt col, double dualBound, double bound,
                          BeersInt direction) {
    // column is (strongly) dominated if the bounds on the column dual satisfy:
    // 1. lower bound >  dual feasibility tolerance (direction =  1) or
    // 2. upper bound < -dual feasibility tolerance (direction = -1).
    if (direction * dualBound <= options->dual_feasibility_tolerance)
      return Result::kOk;
    // cannot fix to +-infinity -> infeasible
    if (direction * bound == -kBeersInf) return Result::kDualInfeasible;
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

  auto weaklyDominatedCol = [&](BeersInt col, double dualBound, double bound,
                                double otherBound, const BeersCDouble& dynamism,
                                BeersInt direction) {
    // column is weakly dominated if the bounds on the column dual satisfy:
    // 1. lower bound >= -dual feasibility tolerance (direction =  1) or
    // 2. upper bound <=  dual feasibility tolerance (direction = -1).
    if (direction * dualBound < -options->dual_feasibility_tolerance)
      return Result::kOk;
    if (direction * bound != -kBeersInf) {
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
    } else if (analysis_.allow_rule_[kPresolveRuleForcingCol]) {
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
            direction < 0, model->integrality_[col] == BeersVarType::kInteger);
        markColDeleted(col);
        BeersInt coliter = colhead[col];
        while (coliter != -1) {
          BeersInt row = Arow[coliter];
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
      dominatedCol(col, colDualLower, model->col_lower_[col], BeersInt{1}));
  if (colDeleted[col]) return Result::kOk;

  HPRESOLVE_CHECKED_CALL(
      dominatedCol(col, colDualUpper, model->col_upper_[col], BeersInt{-1}));
  if (colDeleted[col]) return Result::kOk;

  // check for weakly dominated column
  HPRESOLVE_CHECKED_CALL(
      weaklyDominatedCol(col, colDualLower, model->col_lower_[col],
                         model->col_upper_[col], dynamism, BeersInt{1}));
  if (colDeleted[col]) return Result::kOk;

  HPRESOLVE_CHECKED_CALL(
      weaklyDominatedCol(col, colDualUpper, model->col_upper_[col],
                         model->col_lower_[col], dynamism, BeersInt{-1}));
  return Result::kOk;
}

void HPresolve::computeLocks(
    BeersInt col, bool considerObjective,
    std::function<bool(BeersInt, bool, bool)> lockCallback) const {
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

HPresolve::Result HPresolve::dualFixing(BeersPostsolveStack& postsolve_stack,
                                        BeersInt col) {
  // fix variables or tighten bounds using dual arguments
  // see section 4.4 "Dual fixing, substitution and bound strengthening",
  // Achterberg et al., Presolve Reductions in Mixed Integer Programming,
  // INFORMS Journal on Computing 32(2):473-506.
  // Honour presolve_rule_off for DualFixing: it argues from the objective (dual
  // values), so an objective-independent presolve must be able to disable it.
  // (allow_rule_ defaults to true -> no-op unless explicitly masked.)
  if (!analysis_.allow_rule_[kPresolveRuleDualFixing]) return Result::kOk;
  assert(!colDeleted[col]);

  // Dual reduction: unsound when complementarity is enforced outside the LP
  // (see hasComplementarity()). Dual fixing/substitution/bound strengthening
  // argue from the (leader) objective and reduced costs, which do not govern
  // the bilevel optimum; this is the reduction SOS/complementarity locks
  // disable in CPLEX/SCIP.
  //
  // One exception (bilevel_presolve_compl_dual_fixing, default on): the plain lock-based
  // fixing below is sound for a column that is no pair member and sits in no
  // pair row.  Moving such a column in its lock-free direction keeps every
  // row satisfied (that is what "no lock" means), changes no pair member and
  // no pair row's residual, so every complementarity condition still holds,
  // and the objective does not get worse -- an optimal solution survives.
  // For the bilevel KKT model this covers the leader columns that are
  // decoupled from the follower, which the upper-level presolve used to fix
  // in the front end.  Substitution, the single-equation extension and bound
  // strengthening stay banned under complementarity.
  //
  // The capacity guard (see capacityGuard()) keeps the same lock-based
  // fixing for untransformed primal columns only (capacityGuardKeepsCol):
  // fixing such a column is a restriction on that primal column, whatever
  // presolve has substituted in terms of it, and keeps an optimal point
  // (docs/sd_capacity_bound.md, class (P)).
  bool lockFixOnly = false;
  if (dualReductionsBanned()) {
    if (capacityGuardKeepsCol(postsolve_stack, col)) return Result::kOk;
    if (!complDualFixExempt(col)) return Result::kOk;
    lockFixOnly = true;
  }

  // return if variable is already fixed
  if (model->col_lower_[col] == model->col_upper_[col]) return Result::kOk;

  // struct for single equation handling
  struct equationNonZero {
    BeersInt col;
    double val;
    BeersInt mark;
  };

  // lambda for variable substitution
  auto substituteCol = [&](BeersInt col, BeersInt row, BeersInt direction,
                           double colBound, double otherColBound) {
    // check lhs and rhs for finiteness
    bool lhsFinite = model->row_lower_[row] != -kBeersInf;
    bool rhsFinite = model->row_upper_[row] != kBeersInf;

    // use storeRow and getStoredRow since getRowVector's rowroot[row] would be
    // overwritten by subsequent findNonZero calls, which would produce
    // undefined behavior
    storeRow(row);
    for (const auto& rowNz : getStoredRow()) {
      // skip column index that was passed to this lambda
      if (rowNz.index() == col) continue;

      // only consider non-fixed binary variables
      if (model->integrality_[rowNz.index()] != BeersVarType::kInteger ||
          model->col_lower_[rowNz.index()] != 0.0 ||
          model->col_upper_[rowNz.index()] != 1.0)
        continue;

      // skip binary variable if setting it to its lower bound does not make the
      // row redundant
      if ((rhsFinite && impliedRowBounds.getResidualSumUpperOrig(
                            row, rowNz.index(), rowNz.value()) >
                            model->row_upper_[row] + primal_feastol) ||
          (lhsFinite && impliedRowBounds.getResidualSumLowerOrig(
                            row, rowNz.index(), rowNz.value()) <
                            model->row_lower_[row] - primal_feastol))
        continue;

      // now compute the implied lower bound (direction = 1) or implied upper
      // bound (direction = -1) provided that the binary variable is set to its
      // upper bound.
      double bestBound =
          direction > 0
              ? computeImpliedLowerBound(col, rowNz.index(),
                                         model->col_upper_[rowNz.index()])
              : -computeImpliedUpperBound(col, rowNz.index(),
                                          model->col_upper_[rowNz.index()]);

      // check if lower / upper bound is implied
      if (bestBound >= direction * colBound - primal_feastol) {
        // substitute variable
        double offset = otherColBound;
        double scale = colBound - otherColBound;
        postsolve_stack.doubletonEquation(
            -1, col, rowNz.index(), 1.0, -scale, offset, model->col_lower_[col],
            model->col_upper_[col], 0.0, false, false,
            BeersPostsolveStack::RowType::kEq, BeersEmptySlice());
        markColDeleted(col);
        substitute(col, rowNz.index(), offset, scale);
        HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
        break;
      }
    }
    return Result::kOk;
  };

  // lambda that checks column for single equation handling
  auto checkColumn = [&](BeersInt col, BeersInt colDirection, BeersInt row) {
    if (colDirection * model->col_cost_[col] < 0) return false;
    for (const auto& colNz : getColumnVector(col)) {
      // skip equation we are inspecting; coefficient is positive (see sign
      // adjustment performed by caller)
      if (colNz.index() == row) continue;
      // skip redundant rows
      if (isRedundant(colNz.index())) continue;
      // another ranged row blocks variable in both directions -> cannot be a
      // candidate for fixing
      if (isRanged(colNz.index())) return false;
      // compute row direction
      BeersInt rowDirection =
          model->row_lower_[colNz.index()] == -kBeersInf &&
                  model->row_upper_[colNz.index()] != kBeersInf
              ? 1
              : -1;
      // coefficient must have the correct sign
      if (colDirection * rowDirection * colNz.value() < 0) return false;
    }
    return true;
  };

  // lambda that computes activities for single equation handling
  auto computeActivity = [&](BeersInt col, double val, BeersCDouble& activity,
                             bool& activityFinite, BeersInt direction) {
    // direction =  1 -> update upper bound on activity (supremum)
    // direction = -1 -> update lower bound on activity (infimum)
    double bound =
        direction * val > 0 ? model->col_upper_[col] : model->col_lower_[col];
    activityFinite = activityFinite && std::abs(bound) != kBeersInf;
    if (activityFinite) activity += static_cast<BeersCDouble>(val) * bound;
  };

  // lambda for fixing variables
  auto fixCols = [&](const std::vector<equationNonZero>& equationRowVector,
                     BeersInt direction) {
    for (const auto& rowNz : equationRowVector) {
      if (direction * rowNz.mark >= 0) continue;
      if (direction * rowNz.val > 0)
        HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, rowNz.col));
      else
        HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, rowNz.col));
    }
    return Result::kOk;
  };

  // lambda for handling single equations
  auto handleSingleEquation = [&](BeersInt row) {
    assert(isEquation(row));
    std::vector<equationNonZero> equationRowVector;
    equationRowVector.reserve(rowsize[row]);
    BeersInt numSPlus = 0;
    BeersInt numSMinus = 0;
    for (const auto& rowNz : getRowVector(row)) {
      // flip column direction if coefficient is negative
      // (equivalent to negating the column's coefficients)
      BeersInt colDirection = std::copysign(BeersInt{1}, rowNz.value());
      BeersInt mark = 0;
      if (checkColumn(rowNz.index(), colDirection, row)) {
        // store in S_+
        numSPlus++;
        mark = 1;
      } else if (checkColumn(rowNz.index(), -colDirection, row)) {
        // store in S_-
        numSMinus++;
        mark = -1;
      }
      // store non-zero
      equationRowVector.emplace_back(
          equationNonZero{rowNz.index(), rowNz.value(), mark});
    }
    // return if both sets are empty
    if (numSPlus == 0 && numSMinus == 0) return Result::kOk;
    // compute activities
    BeersCDouble activityTPlus = 0.0;
    BeersCDouble activityTMinus = 0.0;
    BeersCDouble activitySCPlus = 0.0;
    BeersCDouble activitySCMinus = 0.0;
    bool activityTPlusFinite = true;
    bool activityTMinusFinite = true;
    bool activitySCPlusFinite = true;
    bool activitySCMinusFinite = true;
    for (const auto& rowNz : equationRowVector) {
      if (rowNz.mark <= 0 ||
          model->integrality_[rowNz.col] != BeersVarType::kContinuous)
        // T_+
        computeActivity(rowNz.col, rowNz.val, activityTPlus,
                        activityTPlusFinite, BeersInt{1});
      else
        // S^C_+
        computeActivity(rowNz.col, rowNz.val, activitySCPlus,
                        activitySCPlusFinite, BeersInt{-1});
      if (rowNz.mark >= 0 ||
          model->integrality_[rowNz.col] != BeersVarType::kContinuous)
        // T_-
        computeActivity(rowNz.col, rowNz.val, activityTMinus,
                        activityTMinusFinite, BeersInt{-1});
      else
        // S^C_-
        computeActivity(rowNz.col, rowNz.val, activitySCMinus,
                        activitySCMinusFinite, BeersInt{1});
      // break if activities are not finite
      if ((numSMinus == 0 || !activityTPlusFinite || !activitySCPlusFinite) &&
          (numSPlus == 0 || !activityTMinusFinite || !activitySCMinusFinite))
        break;
    }
    // fix variables
    if (numSMinus > 0 && activityTPlusFinite && activitySCPlusFinite &&
        activityTPlus + activitySCPlus <=
            model->row_lower_[row] + primal_feastol)
      // fix all variables in S_-
      HPRESOLVE_CHECKED_CALL(fixCols(equationRowVector, BeersInt{1}));
    else if (numSPlus > 0 && activityTMinusFinite && activitySCMinusFinite &&
             activityTMinus + activitySCMinus >=
                 model->row_lower_[row] - primal_feastol)
      // fix all variables in S_+
      HPRESOLVE_CHECKED_CALL(fixCols(equationRowVector, BeersInt{-1}));
    return Result::kOk;
  };

  // lambda for computing tighter bounds
  auto hasTighterBound = [&](BeersInt col, BeersInt direction,
                             double currentBound, double& newBound) {
    // return if objective coefficient has wrong sign
    if (direction * model->col_cost_[col] < 0) return false;

    // do not accept huge bounds
    double hugeBound = primal_feastol / kBeersTiny;

    // compute worst-case bounds (direction = 1: lower bound,
    // direction = -1: upper bound)
    newBound = direction > 0 ? computeWorstCaseLowerBound(col)
                             : -computeWorstCaseUpperBound(col);

    // return if bound is too large
    if (newBound != -kBeersInf &&
        (newBound >= direction * currentBound - primal_feastol ||
         std::abs(newBound) > hugeBound))
      return false;

    // flip sign
    newBound *= direction;
    return true;
  };

  // lambda callback for lock computation
  BeersInt numDownLocks = 0;
  BeersInt numUpLocks = 0;
  BeersInt downLockRow = -1;
  BeersInt upLockRow = -1;
  auto lockCallback = [&](BeersInt row, bool hasDownLock, bool hasUpLock) {
    // count locks and remember row index
    if (hasUpLock) {
      numUpLocks++;
      upLockRow = row;
    }
    if (hasDownLock) {
      numDownLocks++;
      downLockRow = row;
    }
    // stop early if there are locks in both directions, since the variable
    // cannot be fixed in this case.
    return numDownLocks > 1 && numUpLocks > 1;
  };
  // compute locks
  computeLocks(col, true, lockCallback);

  // check if variable can be fixed
  if (numDownLocks == 0 || numUpLocks == 0) {
    // fix variable
    if (lockFixOnly) {
      // Under complementarity only a fix at a FINITE bound is exempt.  A
      // lock-free direction with an infinite bound is the case the
      // single-level rules settle first (zero cost: column and rows are
      // redundant; nonzero cost: unbounded), and those stay banned -- fixing
      // at +-inf here reported neos-2746589-doon_0_100 (optimum 1985.75)
      // "Primal infeasible or unbounded".
      const double target = numDownLocks == 0 ? model->col_lower_[col]
                                              : model->col_upper_[col];
      if (std::abs(target) == kBeersInf) return Result::kOk;
      ++complTiming.dualFixExemptFixes;
    }
    if (numDownLocks == 0)
      HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, col));
    else
      HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
  } else if (!lockFixOnly) {
    bool hasSingleDownLock = numDownLocks == 1 && downLockRow != -1;
    bool hasSingleUpLock = numUpLocks == 1 && upLockRow != -1;
    if (hasSingleDownLock || hasSingleUpLock) {
      BeersInt equationRow =
          hasSingleDownLock && isEquation(downLockRow)
              ? downLockRow
              : (hasSingleUpLock && isEquation(upLockRow) ? upLockRow : -1);
      if (equationRow != -1 && !singleEquationChecked[equationRow]) {
        // see section 6.1 "Extension of dual fixing for single equations",
        // Achterberg et al., Presolve Reductions in Mixed Integer
        // Programming, INFORMS Journal on Computing 32(2):473-506.
        HPRESOLVE_CHECKED_CALL(handleSingleEquation(equationRow));
        singleEquationChecked[equationRow] = true;
        if (colDeleted[col]) return Result::kOk;
      } else if (mipsolver != nullptr && model->col_lower_[col] != -kBeersInf &&
                 model->col_upper_[col] != kBeersInf) {
        // try substitution
        if (hasSingleDownLock) {
          HPRESOLVE_CHECKED_CALL(substituteCol(col, downLockRow, BeersInt{1},
                                               model->col_upper_[col],
                                               model->col_lower_[col]));
          if (colDeleted[col]) return Result::kOk;
        }
        if (hasSingleUpLock) {
          HPRESOLVE_CHECKED_CALL(substituteCol(col, upLockRow, BeersInt{-1},
                                               model->col_lower_[col],
                                               model->col_upper_[col]));
          if (colDeleted[col]) return Result::kOk;
        }
      }
    }
    // try to strengthen bounds
    double newBound = 0.0;
    if (hasTighterBound(col, BeersInt{1}, model->col_upper_[col], newBound)) {
      // do not make bounds inconsistent
      newBound = std::max(newBound, model->col_lower_[col]);
      // update upper bound
      if (newBound < model->col_upper_[col] - primal_feastol) {
        if (newBound == model->col_lower_[col])
          HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, col));
        else if (model->integrality_[col] != BeersVarType::kContinuous)
          HPRESOLVE_CHECKED_CALL(changeColUpper(col, newBound));
      }
    } else if (hasTighterBound(col, BeersInt{-1}, model->col_lower_[col],
                               newBound)) {
      // do not make bounds inconsistent
      newBound = std::min(newBound, model->col_upper_[col]);
      if (newBound > model->col_lower_[col] + primal_feastol) {
        // update lower bound
        if (newBound == model->col_upper_[col])
          HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
        else if (model->integrality_[col] != BeersVarType::kContinuous)
          HPRESOLVE_CHECKED_CALL(changeColLower(col, newBound));
      }
    }
  }
  return Result::kOk;
}

HPresolve::Result HPresolve::singletonColStuffing(
    BeersPostsolveStack& postsolve_stack, BeersInt col) {
  // singleton column stuffing
  // see Gamrath, G., Koch, T., Martin, A. et al., Progress in presolving
  // for mixed integer programming, Math. Prog. Comp. 7, 367–398 (2015).

  // Honour presolve_rule_off for ColStuffing: stuffing argues from the
  // objective, so an objective-independent presolve must be able to disable it.
  // (allow_rule_ defaults to true -> no-op unless explicitly masked.)
  if (!analysis_.allow_rule_[kPresolveRuleColStuffing]) return Result::kOk;

  // Dual reduction (stuffing argues from the objective): unsound when
  // complementarity is enforced outside the LP. See hasComplementarity().
  // Also off under the capacity guard (see capacityGuard()).
  if (dualReductionsBanned()) return Result::kOk;

  // count number of fixed columns
  BeersInt numFixedCols = 0;

  struct candidate {
    BeersInt col;
    double val;
    BeersInt multiplier;
  };

  auto isSingleton = [&](BeersInt col) {
    return (!colDeleted[col] && colsize[col] == 1 &&
            model->col_lower_[col] != model->col_upper_[col]);
  };

  auto sortCols = [&](std::vector<candidate>& vec) {
    pdqsort(vec.begin(), vec.end(),
            [&](const candidate& c1, const candidate& c2) {
              return model->col_cost_[c1.col] / c1.val <
                     model->col_cost_[c2.col] / c2.val;
            });
  };

  // lambda for updating row activity bounds
  auto updateActivityBounds = [&](BeersCDouble& sumLower,
                                  BeersCDouble& sumUpper, bool& sumLowerFinite,
                                  bool& sumUpperFinite, double aj,
                                  double lowerSumBound, double upperSumBound) {
    sumLowerFinite = sumLowerFinite && std::abs(lowerSumBound) != kBeersInf;
    sumUpperFinite = sumUpperFinite && std::abs(upperSumBound) != kBeersInf;
    if (sumLowerFinite)
      sumLower += aj * static_cast<BeersCDouble>(lowerSumBound);
    if (sumUpperFinite)
      sumUpper += aj * static_cast<BeersCDouble>(upperSumBound);
  };

  // lambda for storing a candidate
  auto addCandidate = [&](std::vector<candidate>& candidates, BeersInt col,
                          double val, BeersInt direction, double& minWeight,
                          double& maxWeight, size_t& numIntegerCandidates) {
    if (model->integrality_[col] == BeersVarType::kInteger)
      numIntegerCandidates++;

    minWeight = std::min(minWeight, direction * val);
    maxWeight = std::max(maxWeight, direction * val);
    candidates.push_back(candidate{col, val, direction});
  };

  // lambda for fixing a variable
  auto fixCol = [&](BeersInt col, BeersInt direction) {
    if (direction < 0)
      HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, col));
    else
      HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
    return Result::kOk;
  };

  // lambda for computing candidates for stuffing
  auto computeCandidates = [&](BeersInt row, BeersInt direction,
                               std::vector<candidate>& candidates,
                               BeersCDouble& sumLower, BeersCDouble& sumUpper,
                               bool& sumLowerFinite, bool& sumUpperFinite,
                               size_t& numIntegerCandidates, double& minWeight,
                               double& maxWeight, bool allowIntegerCandidates) {
    // vectors for candidates and activity bounds
    candidates.clear();
    candidates.reserve(rowsize[row]);
    sumLower = 0.0;
    sumUpper = 0.0;
    sumLowerFinite = true;
    sumUpperFinite = true;
    numIntegerCandidates = 0;
    minWeight = kBeersInf;
    maxWeight = -kBeersInf;

    for (auto& nz : getRowVector(row)) {
      // get column index, coefficient, cost and bounds
      BeersInt j = nz.index();
      double aj = direction * nz.value();
      double cj = model->col_cost_[j];
      double sumLowerBound = model->col_lower_[j];
      double sumUpperBound = model->col_upper_[j];
      bool isCandidate = allowIntegerCandidates ||
                         model->integrality_[j] != BeersVarType::kInteger;
      if (isSingleton(j)) {
        // check singleton
        if (aj > 0) {
          if (cj >= 0)
            // dual fixing: fix to lower bound
            sumUpperBound = sumLowerBound;
          else if (isCandidate) {
            // candidate for stuffing
            sumUpperBound = sumLowerBound;
            addCandidate(candidates, j, aj, BeersInt{1}, minWeight, maxWeight,
                         numIntegerCandidates);
          }
        } else {
          // aj < 0
          assert(aj < 0);
          if (cj <= 0)
            // dual fixing: fix to upper bound
            sumLowerBound = sumUpperBound;
          else if (isCandidate) {
            // candidate for stuffing; multiply column with -1
            sumLowerBound = sumUpperBound;
            addCandidate(candidates, j, aj, BeersInt{-1}, minWeight, maxWeight,
                         numIntegerCandidates);
          }
        }
      }
      // update activities
      if (aj < 0) std::swap(sumLowerBound, sumUpperBound);
      updateActivityBounds(sumLower, sumUpper, sumLowerFinite, sumUpperFinite,
                           aj, sumLowerBound, sumUpperBound);
      if (!sumLowerFinite && !sumUpperFinite) return false;
    }
    return true;
  };

  // lambda for computing and checking candidates for stuffing
  auto checkCandidates = [&](BeersInt row, BeersInt direction,
                             std::vector<candidate>& candidates,
                             BeersCDouble& sumLower, BeersCDouble& sumUpper,
                             bool& sumLowerFinite, bool& sumUpperFinite) {
    // number of integer candidates and weights
    size_t numIntegerCandidates;
    double minWeight;
    double maxWeight;

    // compute candidates
    if (computeCandidates(row, direction, candidates, sumLower, sumUpper,
                          sumLowerFinite, sumUpperFinite, numIntegerCandidates,
                          minWeight, maxWeight, true)) {
      // return if there are no integer columns
      if (numIntegerCandidates == 0) return true;
      // all columns need to have same weights if we only have integer
      // columns
      if (numIntegerCandidates == candidates.size()) {
        if (minWeight != maxWeight) return false;
        return true;
      }
    }

    // recompute candidates without integer columns
    if (numIntegerCandidates > 0 &&
        computeCandidates(row, direction, candidates, sumLower, sumUpper,
                          sumLowerFinite, sumUpperFinite, numIntegerCandidates,
                          minWeight, maxWeight, false))
      return true;

    return false;
  };

  // lambda for actual stuffing
  auto checkRow = [&](BeersInt row, double rhs, BeersInt direction) {
    // skip row if rhs is not finite
    if (direction * rhs == kBeersInf) return Result::kOk;

    // vectors for candidates and activity bounds
    std::vector<candidate> candidates;
    BeersCDouble sumLower;
    BeersCDouble sumUpper;
    bool sumLowerFinite;
    bool sumUpperFinite;

    // compute candidates
    if (!checkCandidates(row, direction, candidates, sumLower, sumUpper,
                         sumLowerFinite, sumUpperFinite))
      return Result::kOk;

    // sort candidates
    sortCols(candidates);

    // check candidates
    for (const auto& t : candidates) {
      // both bounds have to be finite
      if (model->col_lower_[t.col] == -kBeersInf ||
          model->col_upper_[t.col] == kBeersInf)
        break;
      // compute delta (bound difference)
      BeersCDouble delta =
          t.multiplier * t.val *
          (static_cast<BeersCDouble>(model->col_upper_[t.col]) -
           static_cast<BeersCDouble>(model->col_lower_[t.col]));
      // check if variable can be fixed
      if (sumUpperFinite &&
          delta - (direction * rhs - sumUpper) <= primal_feastol) {
        numFixedCols++;
        HPRESOLVE_CHECKED_CALL(fixCol(t.col, t.multiplier));
      } else if (sumLowerFinite &&
                 delta - (sumLower - direction * rhs) <= primal_feastol) {
        // Previously
        //
        // direction * rhs <= sumLower + primal_feastol
        //
        // But this led to fixing at -t.multiplier until row activity
        // was at its bound, which is primal optmal but degenerate,
        // and does not yield an optimal basis if column costs are
        // positive
        numFixedCols++;
        HPRESOLVE_CHECKED_CALL(fixCol(t.col, -t.multiplier));
      }
      // update row activities
      if (sumLowerFinite) sumLower += delta;
      if (sumUpperFinite) sumUpper += delta;
    }

    return Result::kOk;
  };

  // consider only non-fixed singleton columns
  if (!isSingleton(col)) return Result::kOk;

  // get row index
  BeersInt row = Arow[colhead[col]];

  // return if we have an empty or singleton row or row is ranged
  if (rowsize[row] <= 1 || isRanged(row)) return Result::kOk;

  // check row
  HPRESOLVE_CHECKED_CALL(checkRow(row, model->row_upper_[row], BeersInt{1}));
  HPRESOLVE_CHECKED_CALL(checkRow(row, model->row_lower_[row], BeersInt{-1}));

  if (numFixedCols > 0)
    beersLogDev(options->log_options, BeersLogType::kDetailed,
                "Singleton column stuffing fixed %d columns\n",
                static_cast<int>(numFixedCols));

  return Result::kOk;
}

HPresolve::Result HPresolve::enumerateSolutions(
    BeersPostsolveStack& postsolve_stack) {
  // enumerate all solutions for pure binary constraints with a small number of
  // variables
  mipsolver->profiling_->start(kMipClockEnumerationPresolve);

  // prepare probing
  bool firstCall = false;
  Result prepareResult = prepareProbing(postsolve_stack, firstCall);
  if (prepareResult != Result::kOk) {
    mipsolver->profiling_->stop(kMipClockEnumerationPresolve);
    return prepareResult;
  }

  BeersDomain& domain = mipsolver->mipdata_->getDomain();
  BeersCliqueTable& cliquetable = mipsolver->mipdata_->cliquetable;

  typedef std::tuple<double, double, BeersInt, BeersInt, uint32_t> candidateRow;

  // maximum size of a row and maximum number of rows that will be checked
  const size_t maxRowSize = 8;
  const BeersInt maxNumRowsChecked = 400;
  const size_t maxNumSolutions = 1 << maxRowSize;
  // maximum percentage of overlap
  const size_t maxPercentageRowOverlap = 50;
  // maximum number of consecutive fails
  const BeersInt maxNumFails = 6;

  // lambda for checking binary rows
  auto getBinaryRow = [&](BeersInt row, std::vector<BeersInt>& binvars,
                          size_t& numnzs) {
    numnzs = 0;
    for (BeersInt j = mipsolver->mipdata_->ARstart_[row];
         j < mipsolver->mipdata_->ARstart_[row + 1]; j++) {
      // get index
      BeersInt col = mipsolver->mipdata_->ARindex_[j];
      // skip fixed variables
      if (domain.isFixed(col)) continue;
      // skip row if there are non-binary variables or maximum number of
      // elements is reached
      if (!domain.isBinary(col) || numnzs >= maxRowSize) return false;
      // store binary variable
      binvars[numnzs++] = col;
    }
    if (numnzs == 0) return false;
    pdqsort(binvars.begin(), binvars.begin() + numnzs);
    return true;
  };

  // lambda for computing row score
  auto computeRowScore = [&](const std::vector<BeersInt>& binvars,
                             size_t numnzs) {
    int64_t score = 0;
    BeersInt score2 = 0;
    for (size_t i = 0; i < numnzs; i++) {
      auto probingScore = computeProbingScore(binvars[i]);
      score += probingScore.first;
      score2 += probingScore.second;
    }
    return std::make_pair<double, double>(score / static_cast<double>(numnzs),
                                          score2 / static_cast<double>(numnzs));
  };

  // lambda for computing row signature
  auto computeRowSignature = [&](const std::vector<BeersInt>& binvars,
                                 size_t numnzs) {
    uint32_t signature = 0;
    for (size_t i = 0; i < numnzs; i++) {
      BeersInt colHashedPos = (BeersHashHelpers::hash(binvars[i]) >> 59);
      assert(colHashedPos < 32);
      signature |= 1 << colHashedPos;
    }
    return signature;
  };

  // lambda for computing overlap of two binary rows
  auto computeRowOverlap = [&](const std::vector<BeersInt>& binvars,
                               const std::vector<BeersInt>& binvars2,
                               size_t numnzs, size_t numnzs2) {
    size_t overlap = 0;
    size_t ir = 0;
    size_t ir2 = 0;
    while (ir < numnzs && ir2 < numnzs2) {
      if (binvars[ir] < binvars2[ir2])
        ir++;
      else if (binvars[ir] > binvars2[ir2])
        ir2++;
      else {
        ir++;
        ir2++;
        overlap++;
      }
    }
    return overlap;
  };

  // lambda for compiling candidate rows
  auto compileRows = [&](std::vector<candidateRow>& rows) {
    std::vector<BeersInt> binvars(maxRowSize);
    size_t numnzs = 0;
    BeersRandom random(options->random_seed);
    for (BeersInt i = 0; i < mipsolver->numRow(); i++) {
      // skip redundant rows
      if (domain.isRedundantRow(i)) continue;
      // skip non-binary rows
      if (!getBinaryRow(i, binvars, numnzs)) continue;
      // compute row score
      auto score = computeRowScore(binvars, numnzs);
      // add row to vector
      rows.emplace_back(-score.first, -score.second, random.integer(), i,
                        computeRowSignature(binvars, numnzs));
    }
  };

  // lambda for removing similar rows
  auto removeSimilarRows = [&](std::vector<candidateRow>& rows) {
    if (rows.size() <= 1) return;
    std::vector<BeersInt> binvars(maxRowSize);
    std::vector<BeersInt> binvars2(maxRowSize);
    size_t numnzs;
    size_t numnzs2;
    BeersInt numRowsAccepted = 0;
    BeersInt numRowsRemoved = 0;
    size_t numComparisons = 0;
    for (size_t i = 0; i < rows.size() - 1; i++) {
      // get row index and skip removed rows
      BeersInt r = std::get<3>(rows[i]);
      if (r == -1) continue;
      // check if maximum number of rows is reached
      if ((++numRowsAccepted) >= maxNumRowsChecked) break;
      // get indices of binary variables in the row
      getBinaryRow(r, binvars, numnzs);
      // initialise counters
      BeersInt numRowsActive = 0;
      BeersInt oldNumRowsRemoved = numRowsRemoved;
      for (size_t ii = i + 1; ii < rows.size(); ii++) {
        // get row index and skip removed rows
        BeersInt& r2 = std::get<3>(rows[ii]);
        if (r2 == -1) continue;
        // compare signatures to see if there may be overlap
        numRowsActive++;
        if ((std::get<4>(rows[i]) & std::get<4>(rows[ii])) == 0) continue;
        // get indices of binary variables in the row
        getBinaryRow(r2, binvars2, numnzs2);
        // check if there is too much overlap (compute overlap coefficient)
        numComparisons++;
        size_t overlap = computeRowOverlap(binvars, binvars2, numnzs, numnzs2);
        if ((100 * overlap) / std::min(numnzs, numnzs2) >
            maxPercentageRowOverlap) {
          // mark row for removal
          numRowsRemoved++;
          r2 = -1;
        }
      }
      // stop iterating if at most one of the remaining rows is active (not
      // deleted)
      if (numRowsActive - numRowsRemoved + oldNumRowsRemoved <= 1) break;
    }
    if (numRowsRemoved > 0)
      rows.erase(std::remove_if(rows.begin(), rows.end(),
                                [](const candidateRow& p) {
                                  return std::get<3>(p) == -1;
                                }),
                 rows.end());
    if (rows.size() > static_cast<size_t>(maxNumRowsChecked))
      rows.resize(maxNumRowsChecked);
  };

  // vector of rows
  std::vector<candidateRow> rows;
  rows.reserve(model->num_row_);

  // compile rows and sort them
  compileRows(rows);
  pdqsort(rows.begin(), rows.end());

  // remove similar rows
  removeSimilarRows(rows);

  // vectors for storing branching decisions and solutions
  struct branch {
    size_t numDomainChanges;
    size_t numChangedCols;
  };
  std::vector<std::array<BeersInt, maxNumSolutions>> solutions(maxRowSize);
  std::vector<BeersInt> vars(maxRowSize);
  std::vector<branch> branches(maxRowSize);
  std::vector<BeersInt> worstCaseBounds(model->num_col_);
  std::vector<double> worstCaseLowerBound(model->num_col_, kBeersInf);
  std::vector<double> worstCaseUpperBound(model->num_col_, -kBeersInf);
  std::vector<double> col_lower(domain.col_lower_);
  std::vector<double> col_upper(domain.col_upper_);

  // lambda for finding a variable to branch on
  auto findBranchVar = [&](size_t numVars) {
    // find variable for branching
    for (size_t i = 0; i < numVars; i++)
      if (!domain.isFixed(vars[i])) return vars[i];
    return BeersInt{-1};
  };

  // lambda for branching (just performs initial lower branch)
  auto doBranch = [&](size_t numVars, BeersInt& numBranches) {
    // find variable for branching
    BeersInt branchvar = findBranchVar(numVars);
    assert(branchvar >= 0);

    // branch downwards
    branches[++numBranches] = {domain.getDomainChangeStack().size(),
                               domain.getChangedCols().size()};
    domain.changeBound(BeersBoundType::kUpper, branchvar, 0);
  };

  // lambda for backtracking
  auto doBacktrack = [&](BeersInt& numBranches) {
    while (numBranches >= 0) {
      // get column index
      const auto& domchg =
          domain.getDomainChangeStack()[branches[numBranches].numDomainChanges];
      BeersInt col = domchg.column;
      BeersBoundType bndtype = domchg.boundtype;
      // backtrack
      domain.backtrack();
      domain.clearChangedCols(
          static_cast<BeersInt>(branches[numBranches].numChangedCols));
      if (bndtype == BeersBoundType::kUpper) {
        // branch upwards
        domain.changeBound(BeersBoundType::kLower, col, 1);
        break;
      } else {
        // remove branch
        branches[numBranches--] = {0, 0};
      }
    }
    // check if enumeration is complete
    return (numBranches >= 0);
  };

  // lambda for checking whether the values of two binary variables are
  // identical in all feasible solutions
  auto identicalVars = [&](size_t numSolutions, size_t index1, size_t index2) {
    for (size_t sol = 0; sol < numSolutions; sol++) {
      if (solutions[index1][sol] != solutions[index2][sol]) return false;
    }
    return true;
  };

  // lambda for checking whether the values of two binary variables are
  // complementary in all feasible solutions
  auto complementaryVars = [&](size_t numSolutions, size_t index1,
                               size_t index2) {
    for (size_t sol = 0; sol < numSolutions; sol++) {
      if (solutions[index1][sol] != 1 - solutions[index2][sol]) return false;
    }
    return true;
  };

  auto handleInfeasibility = [&](bool infeasible) {
    if (infeasible) {
      mipsolver->profiling_->stop(kMipClockEnumerationPresolve);
      return Result::kPrimalInfeasible;
    }
    return Result::kOk;
  };

  auto removeWorstCaseBounds = [&](size_t pos, size_t& numWorstCaseBounds) {
    worstCaseLowerBound[worstCaseBounds[pos]] = kBeersInf;
    worstCaseUpperBound[worstCaseBounds[pos]] = -kBeersInf;
    worstCaseBounds[pos] = worstCaseBounds[numWorstCaseBounds - 1];
    worstCaseBounds[numWorstCaseBounds - 1] = 0;
    numWorstCaseBounds--;
  };

  auto updateWorstCaseBounds = [&](BeersInt col) {
    // update worst-case bounds
    worstCaseLowerBound[col] =
        std::min(worstCaseLowerBound[col], domain.col_lower_[col]);
    worstCaseUpperBound[col] =
        std::max(worstCaseUpperBound[col], domain.col_upper_[col]);
    // check if worst-case bounds are not tighter than global bounds
    return (worstCaseLowerBound[col] <= col_lower[col] &&
            worstCaseUpperBound[col] >= col_upper[col]);
  };

  auto handleSolution =
      [&](size_t numVars, size_t& numSolutions, size_t& numWorstCaseBounds,
          size_t& minNumActiveCols, size_t& maxNumActiveCols) {
        // propagate
        domain.propagate();
        if (domain.infeasible()) return;
        // handling of worst-case bounds
        if (numSolutions == 0) {
          // initialize
          for (BeersInt col : domain.getChangedCols()) {
            worstCaseBounds[numWorstCaseBounds++] = col;
            updateWorstCaseBounds(col);
          }
        } else {
          size_t i = 0;
          while (i < numWorstCaseBounds) {
            BeersInt col = worstCaseBounds[i];
            if (!domain.isChangedCol(col)) {
              // no bound changes for this variable -> reset worst-case
              // bounds and remove variable
              removeWorstCaseBounds(i, numWorstCaseBounds);
            } else {
              // update worst-case bounds
              if (updateWorstCaseBounds(col))
                removeWorstCaseBounds(i, numWorstCaseBounds);
              else
                i++;
            }
          }
        }
        // store solution and compute minimum and maximum number of active
        // variables (i.e. those having solution value of 1)
        size_t numActiveCols = 0;
        for (size_t i = 0; i < numVars; i++) {
          BeersInt solValue = domain.col_lower_[vars[i]] == 0.0 ? 0 : 1;
          solutions[i][numSolutions] = solValue;
          if (solValue != 0) numActiveCols++;
        }
        minNumActiveCols = std::min(minNumActiveCols, numActiveCols);
        maxNumActiveCols = std::max(maxNumActiveCols, numActiveCols);
        numSolutions++;
      };

  // loop over candidate rows
  BeersInt numCliquesFound = 0;
  BeersInt numFails = 0;
  bool timeLimitReached = false;
  for (const auto& r : rows) {
    // get row index
    BeersInt row = std::get<3>(r);
    // skip redundant rows
    if (domain.isRedundantRow(row)) continue;
    // check row
    size_t numVars = 0;
    if (!getBinaryRow(row, vars, numVars)) continue;

    // main loop
    BeersInt numBranches = -1;
    size_t numWorstCaseBounds = 0;
    size_t numSolutions = 0;
    size_t minNumActiveCols = numVars;
    size_t maxNumActiveCols = 0;
    size_t numIterations = 0;
    while (true) {
      // One row's enumeration propagates the domain at up to 2^maxRowSize
      // leaves, and each propagation can walk a long row (issue #131).  At
      // the limit, undo every branch of this row and drop what it found so
      // far: the domain is then as before the row, and finaliseProbing below
      // applies only what the finished rows found
      if (checkLoopTimeLimit(numIterations++, kEnumerationTimeCheckInterval,
                             "the enumeration loop") == Result::kStopped) {
        while (numBranches >= 0) {
          domain.backtrack();
          domain.clearChangedCols(
              static_cast<BeersInt>(branches[numBranches].numChangedCols));
          branches[numBranches--] = {0, 0};
        }
        timeLimitReached = true;
        break;
      }
      bool backtrack = domain.infeasible();
      if (!backtrack) {
        backtrack = findBranchVar(numVars) < 0;
        if (backtrack)
          handleSolution(numVars, numSolutions, numWorstCaseBounds,
                         minNumActiveCols, maxNumActiveCols);
      }
      // branch or backtrack
      if (!backtrack)
        doBranch(numVars, numBranches);
      else if (!doBacktrack(numBranches))
        break;
    }

    if (timeLimitReached) break;

    // no solutions -> infeasible
    HPRESOLVE_CHECKED_CALL(handleInfeasibility(numSolutions == 0));

    // store current number of bound changes etc.
    size_t oldNumChangedCols = domain.getChangedCols().size();
    BeersInt oldNumCliques = cliquetable.numCliques();
    size_t oldNumSubstitutions = cliquetable.getSubstitutions().size();

    // check if all variables form a clique
    if (maxNumActiveCols == 1 || minNumActiveCols == numVars - 1) {
      numCliquesFound++;
      std::vector<BeersCliqueTable::CliqueVar> clique(numVars);
      for (size_t i = 0; i < numVars; i++)
        clique[i] =
            BeersCliqueTable::CliqueVar(vars[i], maxNumActiveCols == 1 ? 1 : 0);
      cliquetable.addClique(*mipsolver, clique.data(),
                            static_cast<BeersInt>(numVars),
                            minNumActiveCols == maxNumActiveCols);
      HPRESOLVE_CHECKED_CALL(handleInfeasibility(domain.infeasible()));
    }

    // analyse worst-case bounds
    for (size_t i = 0; i < numWorstCaseBounds; i++) {
      BeersInt col = worstCaseBounds[i];
      if (worstCaseLowerBound[col] > domain.col_lower_[col]) {
        // tighten lower bound
        domain.changeBound(BeersBoundType::kLower, col,
                           worstCaseLowerBound[col],
                           BeersDomain::Reason::unspecified());
        HPRESOLVE_CHECKED_CALL(handleInfeasibility(domain.infeasible()));
      }
      if (worstCaseUpperBound[col] < domain.col_upper_[col]) {
        // tighten upper bound
        domain.changeBound(BeersBoundType::kUpper, col,
                           worstCaseUpperBound[col],
                           BeersDomain::Reason::unspecified());
        HPRESOLVE_CHECKED_CALL(handleInfeasibility(domain.infeasible()));
      }
      // clean up
      worstCaseLowerBound[col] = kBeersInf;
      worstCaseUpperBound[col] = -kBeersInf;
      worstCaseBounds[i] = 0;
    }

    for (size_t i = 0; i < numVars - 1; i++) {
      // get column index
      BeersInt col = vars[i];
      for (size_t ii = i + 1; ii < numVars; ii++) {
        // get column index
        BeersInt col2 = vars[ii];
        // check if two binary variables take identical or complementary
        // values in all feasible solutions
        if (identicalVars(numSolutions, i, ii)) {
          // add clique (1 - x_1) + x_2 = 1 to clique table
          numCliquesFound++;
          std::array<BeersCliqueTable::CliqueVar, 2> clique;
          clique[0] = BeersCliqueTable::CliqueVar(col, 0);
          clique[1] = BeersCliqueTable::CliqueVar(col2, 1);
          cliquetable.addClique(*mipsolver, clique.data(), 2, true);
          HPRESOLVE_CHECKED_CALL(handleInfeasibility(domain.infeasible()));
        } else if (complementaryVars(numSolutions, i, ii)) {
          // add clique (1 - x_1) + (1 - x_2) = 1 to clique table
          numCliquesFound++;
          std::array<BeersCliqueTable::CliqueVar, 2> clique;
          clique[0] = BeersCliqueTable::CliqueVar(col, 0);
          clique[1] = BeersCliqueTable::CliqueVar(col2, 0);
          cliquetable.addClique(*mipsolver, clique.data(), 2, true);
          HPRESOLVE_CHECKED_CALL(handleInfeasibility(domain.infeasible()));
        }
      }
    }

    // update bounds
    size_t numChangedCols = domain.getChangedCols().size();
    for (BeersInt col : domain.getChangedCols()) {
      col_lower[col] = domain.col_lower_[col];
      col_upper[col] = domain.col_upper_[col];
    }

    // clear changed cols
    domain.clearChangedCols();

    // check if solution enumeration failed
    if (numChangedCols != oldNumChangedCols ||
        cliquetable.numCliques() != oldNumCliques ||
        cliquetable.getSubstitutions().size() != oldNumSubstitutions)
      numFails = 0;
    else {
      numFails++;
      if (numFails > maxNumFails) break;
    }
  }

  // finalise probing.  After a time-limit stop the clock is past the limit,
  // so checkLimits would end finaliseProbing at its first clock read, which
  // comes at once when the reduction count is a multiple of 1024 (issue
  // #153).  finaliseProbing therefore runs without reading the clock and
  // applies all that the finished rows found; the stop is returned below
  BeersInt numVarsFixed = 0;
  BeersInt numBndsTightened = 0;
  BeersInt numVarsSubstituted = 0;
  BeersInt liftedNonzeros = 0;
  finishing_after_time_stop_ = timeLimitReached;
  const Result finalised =
      finaliseProbing(postsolve_stack, firstCall, numVarsFixed,
                      numBndsTightened, numVarsSubstituted, liftedNonzeros);
  finishing_after_time_stop_ = false;
  HPRESOLVE_CHECKED_CALL(finalised);

  if (numVarsFixed > 0 || numBndsTightened > 0 || numVarsSubstituted > 0)
    beersLogDev(options->log_options, BeersLogType::kInfo,
                "Enumeration presolve fixed %d columns, tightened %d bounds "
                "and performed %d substitutions\n",
                static_cast<int>(numVarsFixed),
                static_cast<int>(numBndsTightened),
                static_cast<int>(numVarsSubstituted));

  mipsolver->profiling_->stop(kMipClockEnumerationPresolve);

  if (timeLimitReached) return Result::kStopped;
  return checkLimits(postsolve_stack);
}

double HPresolve::computeImpliedLowerBound(BeersInt col, BeersInt boundCol,
                                           double boundColValue,
                                           BeersInt boundColCoeffPattern) {
  double lowerBound;
  computeColBounds(col, boundCol, boundColValue, boundColCoeffPattern,
                   &lowerBound);
  return lowerBound;
}

double HPresolve::computeImpliedUpperBound(BeersInt col, BeersInt boundCol,
                                           double boundColValue,
                                           BeersInt boundColCoeffPattern) {
  double upperBound;
  computeColBounds(col, boundCol, boundColValue, boundColCoeffPattern, nullptr,
                   &upperBound);
  return upperBound;
}

double HPresolve::computeWorstCaseLowerBound(BeersInt col, BeersInt boundCol,
                                             double boundColValue,
                                             BeersInt boundColCoeffPattern) {
  double lowerBound;
  computeColBounds(col, boundCol, boundColValue, boundColCoeffPattern, nullptr,
                   nullptr, &lowerBound);
  return lowerBound;
}

double HPresolve::computeWorstCaseUpperBound(BeersInt col, BeersInt boundCol,
                                             double boundColValue,
                                             BeersInt boundColCoeffPattern) {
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
  //
  // Backport of upstream HiGHS PR 3272 (issue 3271).  In this version the
  // row activity bounds are summed from the column bounds when okSetInput
  // builds the matrix, so okSetInput calls this first to round the bounds
  // before that build; the call in HPresolve::presolve then only reports a
  // crossing.  A fractional bound on an integer column breaks reductions
  // that assume an integral bound: the coefficient strengthening shifts the
  // row side by delta * col_lower and so cuts off integer points.
  const bool is_mip = mipsolver != nullptr;
  // A model with complementarity pairs and no integer column reaches the
  // MIP solver with an empty integrality vector: nothing to round.
  const bool has_integrality = !model->integrality_.empty();
  assert(!is_mip || has_integrality || hasComplementarity());
  for (BeersInt iCol = 0; iCol < model->num_col_; iCol++) {
    if (is_mip && has_integrality &&
        model->integrality_[iCol] != BeersVarType::kContinuous) {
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
  for (BeersInt iRow = 0; iRow < model->num_row_; iRow++) {
    if (model->row_lower_[iRow] > model->row_upper_[iRow])
      return Result::kPrimalInfeasible;
  }
  return Result::kOk;
}

HPresolve::Result HPresolve::initialRowAndColPresolve(
    BeersPostsolveStack& postsolve_stack) {
  // do a full scan over the rows as the singleton arrays and the changed row
  // arrays are not initialized, also unset changedRowFlag so that the row will
  // be added to the changed row vector when it is changed after it was
  // processed
  {
    BEERS_PHASE_SCOPE(kPhInitRow);
    for (BeersInt row = 0; row != model->num_row_; ++row) {
      if (rowDeleted[row]) continue;
      HPRESOLVE_CHECKED_CALL(rowPresolve(postsolve_stack, row));
      changedRowFlag[row] = false;
    }
  }

  // same for the columns
  BEERS_PHASE_SCOPE(kPhInitCol);
  for (BeersInt col = 0; col != model->num_col_; ++col) {
    // Between two columns no reduction is half applied
    HPRESOLVE_CHECKED_CALL(checkLoopTimeLimit(
        col, kColLoopTimeCheckInterval, "the initial column sweep"));
    if (colDeleted[col]) continue;
    // round and update bounds
    if (model->integrality_[col] != BeersVarType::kContinuous)
      HPRESOLVE_CHECKED_CALL(
          changeColBounds(col, model->col_lower_[col], model->col_upper_[col]));
    HPRESOLVE_CHECKED_CALL(colPresolve(postsolve_stack, col));
    changedColFlag[col] = false;
  }

  return checkLimits(postsolve_stack);
}

HPresolve::Result HPresolve::fastPresolveLoop(
    BeersPostsolveStack& postsolve_stack) {
  ComplTimeScope complTimeScope(complTiming.fastLoop);
  BEERS_PHASE_SCOPE(kPhFastLoop);
  ++complTiming.fastLoopCalls;
  do {
    ++complTiming.fastLoopIters;
    storeCurrentProblemSize();

    {
      ComplTimeScope s(complTiming.rowSingletonsT);
      HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));
    }

    {
      ComplTimeScope s(complTiming.changedRowsT);
      HPRESOLVE_CHECKED_CALL(presolveChangedRows(postsolve_stack));
    }

    {
      ComplTimeScope s(complTiming.doubletonEqT);
      HPRESOLVE_CHECKED_CALL(removeDoubletonEquations(postsolve_stack));
    }

    {
      ComplTimeScope s(complTiming.colSingletonsT);
      HPRESOLVE_CHECKED_CALL(presolveColSingletons(postsolve_stack));
    }

    {
      ComplTimeScope s(complTiming.changedColsT);
      HPRESOLVE_CHECKED_CALL(presolveChangedCols(postsolve_stack));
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

HPresolve::Result HPresolve::presolve(BeersPostsolveStack& postsolve_stack) {
  struct PresolveTimeGuard {
    double start;
    PresolveTimeGuard() : start(complTimingEnabled ? complTiming.now() : 0.0) {}
    ~PresolveTimeGuard() {
      if (!complTimingEnabled) return;
      complTiming.presolve += complTiming.now() - start;
      complTiming.report();
    }
  } presolveTimeGuard;

  // for the inner most loop we take the order roughly from the old presolve
  // but we nest the rounds with a new outer loop which layers the newer
  // presolvers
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
    // ComplementarityRowPair: presolve rewrites member-row bounds
    // (substitution shifts, fixed-column removal, scaleMIP scaling -- the
    // last of which runs just above), so the registration snapshot is stale
    // by now.  Deleted rows keep readable bounds (removeRow leaves them
    // intact), so syncing them too is harmless; the MIP-side remap rebuilds
    // its pair list from the original model regardless -- this sync serves
    // the standalone presolve API (Beers::presolve / getPresolvedLp).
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
    for (BeersInt i = 0; i != model->num_col_; ++i)
      model->col_cost_[i] = -model->col_cost_[i];

    model->offset_ = -model->offset_;
    assert(std::isfinite(model->offset_));
    model->sense_ = ObjSense::kMinimize;
  }

  const bool silent = silentLog();
  if (options->presolve != kBeersOffString) {
    // A bilevel run reports presolve as one row of the KKT model block (the
    // final size and the wall time, printed by BeersMipSolver::run), so
    // neither this heading nor the per-round progress lines below belong in
    // the default view -- the heading names a phase the block already names,
    // and "202 rows, 401 cols, 698 nonzeros 0s" is an unlabelled repetition
    // of that row.  Both come back under -V.  A vanilla MIP is untouched.
    if (!silent && (!model->bilevel_.from_bilevel_driver() ||
                    beers::util::beers_verbose()))
      beersLogUser(options->log_options, BeersLogType::kInfo,
                   model->bilevel_.from_bilevel_driver()
                       ? "Presolving KKT model\n"
                       : "Presolving model\n");
  }

  // Perform integer rounding of bounds on integer variables and check
  // for trivial bound violations - which yield
  // Result::kPrimalInfeasible
  HPRESOLVE_CHECKED_CALL(checkOriginalModelBounds());

  // Set up the logic to allow presolve rules, and logging for their
  // effectiveness
  analysis_.setup(this->model, this->options, this->numDeletedRows,
                  this->numDeletedCols, silent);

  if (options->presolve != kBeersOffString) {
    if (mipsolver) mipsolver->mipdata_->cliquetable.setPresolveFlag(true);

    auto report = [&]() {
      if (!silent && (!model->bilevel_.from_bilevel_driver() ||
                      beers::util::beers_verbose())) {
        BeersInt numCol = model->num_col_ - numDeletedCols;
        BeersInt numRow = model->num_row_ - numDeletedRows;
        BeersInt numNonz =
            static_cast<BeersInt>(Avalue.size() - freeslots.size());
        // Only read the run time if it's to be printed
        const double run_time = options->output_flag ? this->timer->read() : 0;
        std::string time_str = beersTimeSecondToString(run_time);
        if (options->timeless_log) time_str = "";
        beersLogUser(options->log_options, BeersLogType::kInfo,
                     "%" BEERSINT_FORMAT " rows, %" BEERSINT_FORMAT
                     " cols, %" BEERSINT_FORMAT " nonzeros %s\n",
                     numRow, numCol, numNonz, time_str.c_str());
      }
    };

    // Need to check for time-out in checkLimits, so make sure that
    // the timer is well defined, and that its total time clock is
    // running
    assert(this->timer);
    assert(this->timer->running());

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
      HPRESOLVE_CHECKED_CALL(initialRowAndColPresolve(postsolve_stack));
    }

    BeersInt numParallelRowColCalls = 0;
    // ReductionType::kEqualityRowAddition(s) has no basis postsolve,
    // so can only be used when basis postsolve is not required - when
    // the problem is a MIP or IPM is run without crossover. However,
    // if the LP is reduced to empty, the basis must not be formed in
    // the case of IPM without crossover
    //
    // BeersOptions::lp_presolve_requires_basis_postsolve is true by
    // default, and only switched to false if the solver is IPM
    // without crossover
#if ENABLE_SPARSIFY_FOR_LP
    bool trySparsify = true;  // mipsolver != nullptr;
#else
    bool trySparsify =
        mipsolver != nullptr || !options->lp_presolve_requires_basis_postsolve;
#endif
    // Probing only ever fixes/implies through integer (binary) columns via the
    // implication/clique machinery. A bilevel KKT model is routed through the
    // MIP solver for complementarity branching (so mipsolver != nullptr and
    // isMip() is true from the complementarity pairs alone), but is otherwise
    // fully continuous -- probing then scans every round and finds nothing.
    // Gate it on the presence of a genuine integer column.
    bool modelHasIntegerCol = false;
    if (!model->integrality_.empty())
      for (BeersInt iCol = 0; iCol < model->num_col_; ++iCol)
        if (model->integrality_[iCol] != BeersVarType::kContinuous) {
          modelHasIntegerCol = true;
          break;
        }
    bool tryProbing = mipsolver != nullptr && modelHasIntegerCol;
    // bilevel_presolve_compl_probing=off skips complementarityProbing.
    bool tryComplProbing = options->bilevel_presolve_compl_probing;
    BeersInt numCliquesBeforeProbing = -1;
    bool domcolAfterProbingCalled = false;
    bool dependentEquationsCalled = mipsolver != nullptr;
    BeersInt lastPrintSize = kBeersIInf;

    // Start of main presolve loop
    //
    ComplTimeScope mainLoopScope(complTiming.mainLoopT);
    while (true) {
      BeersInt currSize =
          model->num_col_ - numDeletedCols + model->num_row_ - numDeletedRows;
      if (currSize < 0.85 * lastPrintSize) {
        lastPrintSize = currSize;
        report();
      }

      HPRESOLVE_CHECKED_CALL(fastPresolveLoop(postsolve_stack));

      storeCurrentProblemSize();

      // when presolving after a restart the clique table and implication
      // structure may contain substitutions which we apply directly before
      // running the aggregator as they might lose validity otherwise
      if (mipsolver != nullptr) {
        BeersInt numDelCol = 0;
        {
          ComplTimeScope s(complTiming.conflictSubT);
          HPRESOLVE_CHECKED_CALL(
              applyConflictGraphSubstitutions(postsolve_stack, numDelCol));
        }
      }

      if (analysis_.allow_rule_[kPresolveRuleAggregator]) {
        BEERS_PHASE_SCOPE(kPhAggregator);
        HPRESOLVE_CHECKED_CALL(aggregator(postsolve_stack));
      }

      if (problemSizeReduction() > 0.05) continue;

      if (trySparsify && analysis_.allow_rule_[kPresolveRuleSparsify]) {
        BeersInt numNz = numNonzeros();
        {
          BEERS_PHASE_SCOPE(kPhSparsify);
          HPRESOLVE_CHECKED_CALL(sparsify(postsolve_stack));
        }
        double nzReduction =
            100.0 * (1.0 - (numNonzeros() / static_cast<double>(numNz)));

        if (nzReduction > 0) {
          beersLogDev(options->log_options, BeersLogType::kInfo,
                      "Sparsify removed %.1f%% of nonzeros\n", nzReduction);

          // #1710 exposes that this should not be
          //
          // fastPresolveLoop(postsolve_stack);
          //
          // but
          HPRESOLVE_CHECKED_CALL(fastPresolveLoop(postsolve_stack));
        }
        trySparsify = false;
      }

      if (analysis_.allow_rule_[kPresolveRuleParallelRowsAndCols] &&
          numParallelRowColCalls < 5) {
        if (shrinkProblemEnabled && (numDeletedCols >= model->num_col_ / 2 ||
                                     numDeletedRows >= model->num_row_ / 2)) {
          ComplTimeScope s(complTiming.shrinkT);
          BEERS_PHASE_SCOPE(kPhShrink);
          HPRESOLVE_CHECKED_CALL(shrinkProblem(postsolve_stack));

          toCSC(model->a_matrix_.value_, model->a_matrix_.index_,
                model->a_matrix_.start_);
          okFromCSC(model->a_matrix_.value_, model->a_matrix_.index_,
                    model->a_matrix_.start_);
        }
        storeCurrentProblemSize();
        {
          BEERS_PHASE_SCOPE(kPhParallelRC);
          HPRESOLVE_CHECKED_CALL(detectParallelRowsAndCols(postsolve_stack));
        }
        ++numParallelRowColCalls;
        if (problemSizeReduction() > 0.05) continue;
      }

      HPRESOLVE_CHECKED_CALL(fastPresolveLoop(postsolve_stack));

      if (mipsolver != nullptr) {
        BeersInt num_strengthened = -1;
        HPRESOLVE_CHECKED_CALL(
            strengthenInequalities(postsolve_stack, num_strengthened));
        assert(num_strengthened >= 0);
        if (num_strengthened > 0)
          beersLogDev(options->log_options, BeersLogType::kInfo,
                      "Strengthened %" BEERSINT_FORMAT " coefficients\n",
                      num_strengthened);
      }

      HPRESOLVE_CHECKED_CALL(fastPresolveLoop(postsolve_stack));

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
          analysis_.allow_rule_[kPresolveRuleEnumeration]) {
        storeCurrentProblemSize();
        {
          ComplTimeScope s(complTiming.enumT);
          HPRESOLVE_CHECKED_CALL(enumerateSolutions(postsolve_stack));
        }
        if (problemSizeReduction() > 0.05) continue;
      }

      if (tryProbing && analysis_.allow_rule_[kPresolveRuleProbing]) {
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
        BeersInt numComplCommits = 0;
        {
          BEERS_PHASE_SCOPE(kPhComplProbe);
          HPRESOLVE_CHECKED_CALL(complementarityProbing(numComplCommits));
        }
        if (std::getenv("BEERS_PROBING_TRACE"))
          fprintf(stderr, "[compl-probing] commits: %d\n",
                  (int)numComplCommits);
        if (numComplCommits > 0) {
          beersLogDev(options->log_options, BeersLogType::kInfo,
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
          HPRESOLVE_CHECKED_CALL(shrinkProblem(postsolve_stack));

          toCSC(model->a_matrix_.value_, model->a_matrix_.index_,
                model->a_matrix_.start_);
          okFromCSC(model->a_matrix_.value_, model->a_matrix_.index_,
                    model->a_matrix_.start_);
        }
        storeCurrentProblemSize();
        if (analysis_.allow_rule_[kPresolveRuleDependentEquations]) {
          {
            ComplTimeScope s(complTiming.depEqT);
            BEERS_PHASE_SCOPE(kPhDepEq);
            HPRESOLVE_CHECKED_CALL(removeDependentEquations(postsolve_stack));
          }
          dependentEquationsCalled = true;
        }
        // removeDependentFreeCols is a dual reduction (free columns via dual
        // reasoning); unsound under complementarity. See hasComplementarity().
        if (analysis_.allow_rule_[kPresolveRuleDependentFreeCols] &&
            !dualReductionsBanned())
        {
          ComplTimeScope s(complTiming.depFreeColT);
          HPRESOLVE_CHECKED_CALL(removeDependentFreeCols(postsolve_stack));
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

    // Now consider removing slacks
    if (options->presolve_remove_slacks)
    {
      ComplTimeScope s(complTiming.slacksT);
      HPRESOLVE_CHECKED_CALL(removeSlacks(postsolve_stack));
    }

    report();
  } else {
    beersLogUser(options->log_options, BeersLogType::kInfo,
                 "\nPresolve is switched off\n");
  }

  return presolveReturn();
}

HPresolve::Result HPresolve::removeSlacks(
    BeersPostsolveStack& postsolve_stack) {
  // SingletonColumns data structure appears not to be retained
  // throughout presolve
  for (BeersInt iCol = 0; iCol != model->num_col_; ++iCol) {
    if (colDeleted[iCol]) continue;
    if (colsize[iCol] != 1) continue;
    if (model->integrality_[iCol] == BeersVarType::kInteger) continue;
    // A complementarity pair member must survive presolve; this path would
    // delete it via markColDeleted without recording complColFixValue, so
    // the pair would be dropped unverified.  Complementarity rows must keep
    // their slack function and must not absorb a substitution either.
    if (isComplMember(iCol)) continue;
    BeersInt coliter = colhead[iCol];
    BeersInt iRow = Arow[coliter];
    assert(Acol[coliter] == iCol);
    assert(!rowDeleted[iRow]);
    if (!isEquation(iRow)) continue;
    if (isComplRow(iRow)) continue;
    double lower = model->col_lower_[iCol];
    double upper = model->col_upper_[iCol];
    double cost = model->col_cost_[iCol];
    double rhs = model->row_lower_[iRow];
    double coeff = Avalue[coliter];
    assert(coeff);
    // Slack is s = (rhs - a^Tx)/coeff
    //
    // Constraint bounds become:
    //
    // For coeff > 0 [rhs - coeff * upper, rhs - coeff * lower]
    //
    // For coeff < 0 [rhs - coeff * lower, rhs - coeff * upper]
    model->row_lower_[iRow] =
        coeff > 0 ? rhs - coeff * upper : rhs - coeff * lower;
    model->row_upper_[iRow] =
        coeff > 0 ? rhs - coeff * lower : rhs - coeff * upper;
    if (cost) {
      // Cost is (cost * rhs / coeff) + (col_cost - (cost/coeff) row_values)^Tx
      double multiplier = cost / coeff;
      for (const BeersSliceNonzero& nonzero : getRowVector(iRow)) {
        BeersInt local_iCol = nonzero.index();
        double local_value = nonzero.value();
        model->col_cost_[local_iCol] -= multiplier * local_value;
      }
      model->offset_ += multiplier * rhs;
    }
    //
    postsolve_stack.slackColSubstitution(iRow, iCol, rhs, getRowVector(iRow));

    markColDeleted(iCol);

    unlink(coliter);
  }
  return Result::kOk;
}

HPresolve::Result HPresolve::checkTimeLimit() {
  assert(timer);
  if ((options->time_limit < kBeersInf &&
       timer->read() >= options->time_limit) ||
      treeStopped()) {
    time_limit_stopped_ = true;
    return Result::kStopped;
  }
  return Result::kOk;
}

HPresolve::Result HPresolve::checkLimits(BeersPostsolveStack& postsolve_stack) {
  size_t numreductions = postsolve_stack.numReductions();

  bool debug_report = false;
  BeersInt check_col = debugGetCheckCol();
  BeersInt check_row = debugGetCheckRow();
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

  if (matrix_edits_ > matrix_edit_limit_) return Result::kStopped;
  return numreductions >= reductionLimit ? Result::kStopped : Result::kOk;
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

void HPresolve::computeColBounds(BeersInt col, BeersInt boundCol,
                                 double boundColValue,
                                 BeersInt boundColCoeffPattern,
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
  auto skipNonZero = [&](BeersInt row, double val) {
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
    BeersInt row;
    double jval;
    double kval;
  };

  std::vector<nonZeros> nzs;
  nzs.reserve(colsize[col]);

  auto storeTriplet = [&](BeersInt row, double jval, double kval) {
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
        BeersInt nzPos = findNonzero(colNz.index(), boundCol);
        if (nzPos == -1) continue;
        storeTriplet(colNz.index(), colNz.value(), Avalue[nzPos]);
      }
    } else {
      for (const auto& colNz : getColumnVector(boundCol)) {
        BeersInt nzPos = findNonzero(colNz.index(), col);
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
      nzs.push_back({colNz.index(), colNz.value(), -kBeersInf});
    }
  }

  // initialise bounds
  if (lowerBound != nullptr) *lowerBound = -kBeersInf;
  if (upperBound != nullptr) *upperBound = kBeersInf;
  if (worstCaseLowerBound != nullptr) *worstCaseLowerBound = -kBeersInf;
  if (worstCaseUpperBound != nullptr) *worstCaseUpperBound = kBeersInf;

  // lambda for actual bound computation
  auto computeBound = [&](const nonZeros& triplet, double rhs,
                          BeersInt direction, bool isLowerBound,
                          bool isWorstCaseBound) {
    BeersCDouble residual;
    if ((direction > 0 && !isWorstCaseBound) ||
        (direction < 0 && isWorstCaseBound)) {
      residual = isWorstCaseBound ? impliedRowBounds.getResidualSumLower(
                                        triplet.row, col, triplet.jval,
                                        boundCol, triplet.kval, boundColValue)
                                  : impliedRowBounds.getResidualSumLowerOrig(
                                        triplet.row, col, triplet.jval,
                                        boundCol, triplet.kval, boundColValue);
      if (residual == -kBeersInf) return std::copysign(kBeersInf, triplet.jval);
    } else {
      residual = isWorstCaseBound ? impliedRowBounds.getResidualSumUpper(
                                        triplet.row, col, triplet.jval,
                                        boundCol, triplet.kval, boundColValue)
                                  : impliedRowBounds.getResidualSumUpperOrig(
                                        triplet.row, col, triplet.jval,
                                        boundCol, triplet.kval, boundColValue);
      if (residual == kBeersInf) return -std::copysign(kBeersInf, triplet.jval);
    }
    double bound = static_cast<double>(
        (static_cast<BeersCDouble>(rhs) - residual) / triplet.jval);
    // round bounds on integer columns. implied bounds hold for every feasible
    // solution, so rounding them with the primal feasibility tolerance is
    // safe. worst-case bounds are values at which the row is satisfied for any
    // values of the other columns, and the column may be fixed to them. moving
    // the column past such a bound by delta can violate the row by
    // |jval| * delta, so the tolerance is divided by |jval| to keep the
    // violation within the primal feasibility tolerance.
    if (model->integrality_[col] != BeersVarType::kContinuous) {
      double tol = isWorstCaseBound
                       ? primal_feastol / std::max(1.0, std::abs(triplet.jval))
                       : primal_feastol;
      bound = isLowerBound ? std::ceil(bound - tol) : std::floor(bound + tol);
    }
    return bound;
  };

  // lambda for updating tightest bounds
  auto updateBounds = [&](const nonZeros& triplet, double rhs,
                          BeersInt direction) {
    if (direction * rhs == kBeersInf) return;
    if (direction * triplet.jval < 0) {
      // lower bounds
      if (lowerBound != nullptr)
        *lowerBound = std::max(
            *lowerBound, computeBound(triplet, rhs, direction, true, false));
      if (worstCaseLowerBound != nullptr && *worstCaseLowerBound != kBeersInf)
        *worstCaseLowerBound =
            std::max(*worstCaseLowerBound,
                     computeBound(triplet, rhs, direction, true, true));
    } else {
      // upper bounds
      if (upperBound != nullptr)
        *upperBound = std::min(
            *upperBound, computeBound(triplet, rhs, direction, false, false));
      if (worstCaseUpperBound != nullptr && *worstCaseUpperBound != -kBeersInf)
        *worstCaseUpperBound =
            std::min(*worstCaseUpperBound,
                     computeBound(triplet, rhs, direction, false, true));
    }
  };

  // compute bounds
  for (const auto& triplet : nzs) {
    // compute bounds using right-hand side (direction = 1) and left-hand side
    // (direction = -1)
    updateBounds(triplet, model->row_upper_[triplet.row], BeersInt{1});
    updateBounds(triplet, model->row_lower_[triplet.row], BeersInt{-1});
  }
}

template <typename storageFormat>
BeersCDouble HPresolve::computeDynamism(
    const BeersMatrixSlice<storageFormat>& vector) {
  double minAbsCoef = kBeersInf;
  double maxAbsCoef = -kBeersInf;
  for (const auto& nonzero : vector) {
    double absCoef = std::abs(nonzero.value());
    minAbsCoef = std::min(minAbsCoef, absCoef);
    maxAbsCoef = std::max(maxAbsCoef, absCoef);
  }
  return static_cast<BeersCDouble>(maxAbsCoef) /
         static_cast<BeersCDouble>(minAbsCoef);
}

bool HPresolve::silentLog() const {
  return mipsolver && mipsolver->mipdata_->numRestarts > 0;
}

BeersModelStatus HPresolve::run(BeersPostsolveStack& postsolve_stack) {
  runPostsolveStack = &postsolve_stack;
  presolve_status_ = BeersPresolveStatus::kNotSet;
  shrinkProblemEnabled = true;
  postsolve_stack.debug_prev_numreductions = 0;
  postsolve_stack.debug_prev_col_lower = 0;
  postsolve_stack.debug_prev_col_upper = 0;
  postsolve_stack.debug_prev_row_lower = 0;
  postsolve_stack.debug_prev_row_upper = 0;
  // Presolve should only be called with a model that has a non-empty
  // constraint matrix unless it has no rows
  assert(model->a_matrix_.numNz() || model->num_row_ == 0);
  auto reportReductions = [&]() {
    if (options->presolve != kBeersOffString &&
        reductionLimit < kBeersSize_tInf) {
      beersLogUser(options->log_options, BeersLogType::kInfo,
                   "Presolve performed %" PRId64 " of %" PRId64
                   " permitted reductions\n",
                   postsolve_stack.numReductions(), reductionLimit);
    }
  };
  switch (presolve(postsolve_stack)) {
    case Result::kStopped:
    case Result::kOk:
      break;
    case Result::kPrimalInfeasible:
      presolve_status_ = BeersPresolveStatus::kInfeasible;
      reportReductions();
      return BeersModelStatus::kInfeasible;
    case Result::kDualInfeasible:
      presolve_status_ = BeersPresolveStatus::kUnboundedOrInfeasible;
      reportReductions();
      return BeersModelStatus::kUnboundedOrInfeasible;
  }
  reportReductions();

  // The committing release inside shrinkProblem can detect (primal)
  // infeasibility -- handle it like the presolve() statuses above.
  switch (shrinkProblem(postsolve_stack)) {
    case Result::kStopped:
    case Result::kOk:
      break;
    case Result::kPrimalInfeasible:
      presolve_status_ = BeersPresolveStatus::kInfeasible;
      return BeersModelStatus::kInfeasible;
    case Result::kDualInfeasible:
      presolve_status_ = BeersPresolveStatus::kUnboundedOrInfeasible;
      return BeersModelStatus::kUnboundedOrInfeasible;
  }

  if (mipsolver != nullptr) {
    mipsolver->mipdata_->cliquetable.setPresolveFlag(false);
    mipsolver->mipdata_->cliquetable.setMaxEntries(numNonzeros());
    mipsolver->mipdata_->getDomain().addCutpool(
        mipsolver->mipdata_->getCutPool());
    mipsolver->mipdata_->getDomain().addConflictPool(
        mipsolver->mipdata_->getConflictPool());

    if (mipsolver->mipdata_->numRestarts != 0) {
      std::vector<BeersInt> cutinds;
      std::vector<double> cutvals;
      cutinds.reserve(model->num_col_);
      cutvals.reserve(model->num_col_);
      BeersInt numcuts = 0;
      for (BeersInt i = model->num_row_ - 1; i >= 0; --i) {
        // Presolve compacts rows in order. The temporary cuts follow both
        // the original and appended model rows.
        if (!postsolve_stack.isCutRow(i)) break;

        // row is a cut, remove it from matrix but add to cutpool
        ++numcuts;
        storeRow(i);
        cutinds.clear();
        cutvals.clear();
        for (BeersInt j : rowpositions) {
          cutinds.push_back(Acol[j]);
          cutvals.push_back(Avalue[j]);
        }

        const bool hasUpper = std::isfinite(model->row_upper_[i]);
        const double rhs =
            hasUpper ? model->row_upper_[i] : model->row_lower_[i];
        if (std::isfinite(rhs))
          mipsolver->mipdata_->getCutPool().addCut(
              *mipsolver, cutinds.data(), cutvals.data(), cutinds.size(), rhs,
              hasUpper ? BeersCutSense::kLe : BeersCutSense::kGe,
              rowsizeInteger[i] + rowsizeImplInt[i] == rowsize[i] &&
                  rowCoefficientsIntegral(i, 1.0),
              true, false, false);

        markRowDeleted(i);
        for (BeersInt j : rowpositions) unlink(j);
      }

      model->num_row_ -= numcuts;
      model->row_lower_.resize(model->num_row_);
      model->row_upper_.resize(model->num_row_);
      model->row_names_.resize(model->num_row_);
    }
  }

  toCSC(model->a_matrix_.value_, model->a_matrix_.index_,
        model->a_matrix_.start_);

  if (model->num_col_ == 0) {
    // Reduced to empty
    if (mipsolver) {
      if (model->offset_ > mipsolver->mipdata_->upper_limit) {
        presolve_status_ = BeersPresolveStatus::kInfeasible;
        return BeersModelStatus::kInfeasible;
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
        presolve_status_ = BeersPresolveStatus::kNotPresolved;
        return BeersModelStatus::kNotset;
      }
    }
    presolve_status_ = BeersPresolveStatus::kReducedToEmpty;
    // Make sure that zero row activity from the columnless model is
    // consistent with the bounds
    return zeroRowActivityFeasible() ? BeersModelStatus::kOptimal
                                     : BeersModelStatus::kInfeasible;
  } else if (postsolve_stack.numReductions() > 0) {
    // Reductions performed
    presolve_status_ = BeersPresolveStatus::kReduced;
  } else {
    // No reductions performed
    presolve_status_ = BeersPresolveStatus::kNotReduced;
  }

  if (!mipsolver && options->use_implied_bounds_from_presolve)
    setRelaxedImpliedBounds();

  assert(presolve_status_ != BeersPresolveStatus::kNotSet);
  return BeersModelStatus::kNotset;
}

HPresolve::Result HPresolve::removeDependentEquations(
    BeersPostsolveStack& postsolve_stack) {
  assert(analysis_.allow_rule_[kPresolveRuleDependentEquations]);
  const bool logging_on = analysis_.logging_on_;
  EquationReadScope eqReadScope(*this);
  if (equations.empty()) return Result::kOk;

  if (logging_on)
    analysis_.startPresolveRuleLog(kPresolveRuleDependentEquations);

  BeersSparseMatrix matrix;
  matrix.num_col_ = equations.size();
  matrix.num_row_ = model->num_col_ + 1;
  matrix.start_.resize(matrix.num_col_ + 1);
  matrix.start_[0] = 0;
  const BeersInt maxCapacity = numNonzeros() + matrix.num_col_;
  matrix.value_.reserve(maxCapacity);
  matrix.index_.reserve(maxCapacity);

  std::vector<BeersInt> eqSet(matrix.num_col_);
  BeersInt i = 0;
  for (const std::pair<BeersInt, BeersInt>& p : equations) {
    BeersInt eq = p.second;
    eqSet[i++] = eq;

    // add entries of equation
    for (const BeersSliceNonzero& nonz : getRowVector(eq)) {
      matrix.value_.push_back(nonz.value());
      matrix.index_.push_back(nonz.index());
    }

    // add entry for artificial rhs column
    if (model->row_lower_[eq] != 0.0) {
      matrix.value_.push_back(model->row_lower_[eq]);
      matrix.index_.push_back(model->num_col_);
    }

    matrix.start_[i] = matrix.value_.size();
  }
  std::vector<BeersInt> colSet(matrix.num_col_);
  std::iota(colSet.begin(), colSet.end(), 0);
  HFactor factor;
  factor.setup(matrix, colSet);
  // Limit the factorization by its work, counted in matrix entries
  // visited, so that the search's outcome is the same on every machine,
  // under any load and at any time limit. The time limit still applies:
  // the search stops when it is reached.
  const double work_limit = kDependentEquationsWorkLimit;
  factor.setWorkLimit(work_limit);
  if (options->time_limit < kBeersInf)
    factor.setTimeLimit(
        std::max(0.0, options->time_limit - this->timer->read()));
  const bool silent = silentLog();
  // Determine rank deficiency of the equations
  if (!silent)
    beersLogUser(options->log_options, BeersLogType::kInfo,
                 "Dependent equations search running on %d equations with "
                 "work limit of %.3g\n",
                 static_cast<int>(matrix.num_col_), work_limit);
  double time_taken = -this->timer->read();
  BeersInt build_return = factor.build();
  time_taken += this->timer->read();
  if (build_return == kBuildKernelReturnTimeout) {
    // HFactor::build has stopped at its work limit or the time limit,
    // so just return
    const Result result = checkTimeLimit();
    if (!silent)
      beersLogUser(options->log_options, BeersLogType::kInfo,
                   "Dependent equations search terminated after %.3gs at "
                   "%s\n",
                   time_taken,
                   result == Result::kOk ? "its work limit" : "the time limit");
    analysis_.logging_on_ = logging_on;
    if (logging_on)
      analysis_.stopPresolveRuleLog(kPresolveRuleDependentEquations);
    return result;
  }
  // build_return as rank_deficiency must be valid
  assert(build_return >= 0);
  const BeersInt rank_deficiency = build_return;
  // Analyse what's been removed
  BeersInt num_removed_row = 0;
  BeersInt num_removed_nz = 0;
  BeersInt num_fictitious_rows_skipped = 0;
  for (BeersInt k = 0; k < rank_deficiency; k++) {
    if (factor.var_with_no_pivot[k] >= 0) {
      BeersInt redundant_row = eqSet[factor.var_with_no_pivot[k]];
      num_removed_row++;
      num_removed_nz += rowsize[redundant_row];
      postsolve_stack.redundantRow(redundant_row);
      removeRow(redundant_row);
    } else {
      num_fictitious_rows_skipped++;
    }
  }
  if (!silent)
    beersLogUser(options->log_options, BeersLogType::kInfo,
                 "Dependent equations search removed %d rows and %d nonzeros "
                 "in %.2fs (work %.3g, limit %.3g)\n",
                 static_cast<int>(num_removed_row),
                 static_cast<int>(num_removed_nz), time_taken,
                 factor.build_kernel_work, work_limit);
  if (num_fictitious_rows_skipped)
    beersLogDev(options->log_options, BeersLogType::kInfo,
                ", avoiding %d fictitious rows",
                static_cast<int>(num_fictitious_rows_skipped));
  beersLogDev(options->log_options, BeersLogType::kInfo, "\n");

  analysis_.logging_on_ = logging_on;
  if (logging_on)
    analysis_.stopPresolveRuleLog(kPresolveRuleDependentEquations);
  return Result::kOk;
}

HPresolve::Result HPresolve::removeDependentFreeCols(
    BeersPostsolveStack& postsolve_stack) {
  return Result::kOk;

  // Commented out unreachable code
  //  assert(analysis_.allow_rule_[kPresolveRuleDependentFreeCols]);
  //  const bool logging_on = analysis_.logging_on_;
  //  if (logging_on)
  //    analysis_.startPresolveRuleLog(kPresolveRuleDependentFreeCols);
  //
  //  // todo the postsolve step does not work properly
  //  std::vector<BeersInt> freeCols;
  //  freeCols.reserve(model->num_col_);
  //
  //  for (BeersInt i = 0; i < model->num_col_; ++i) {
  //    if (colDeleted[i]) continue;
  //    if (model->col_lower_[i] == -kBeersInf && model->col_upper_[i] ==
  //    kBeersInf)
  //      freeCols.push_back(i);
  //  }
  //
  //  if (freeCols.empty()) return Result::kOk;
  //
  //  BeersSparseMatrix matrix;
  //  matrix.num_col_ = freeCols.size();
  //  beersLogDev(options->log_options, BeersLogType::kInfo,
  //              "HPresolve::removeDependentFreeCols Got %d free cols, checking
  //              " "for dependent free cols\n", (int)matrix.num_col_);
  //  matrix.num_row_ = model->num_row_ + 1;
  //  matrix.start_.resize(matrix.num_col_ + 1);
  //  matrix.start_[0] = 0;
  //  const BeersInt maxCapacity = numNonzeros() + matrix.num_col_;
  //  matrix.value_.reserve(maxCapacity);
  //  matrix.index_.reserve(maxCapacity);
  //
  //  for (BeersInt i = 0; i < matrix.num_col_; ++i) {
  //    BeersInt col = freeCols[i];
  //    // add entries of free column
  //    for (const BeersSliceNonzero& nonz : getColumnVector(col)) {
  //      matrix.value_.push_back(nonz.value());
  //      matrix.index_.push_back(nonz.index());
  //    }
  //
  //    // add entry for artificial cost row
  //    if (model->col_cost_[col] != 0.0) {
  //      matrix.value_.push_back(model->col_cost_[col]);
  //      matrix.index_.push_back(model->num_row_);
  //    }
  //
  //    matrix.start_[i + 1] = matrix.value_.size();
  //  }
  //  std::vector<BeersInt> colSet(matrix.num_col_);
  //  std::iota(colSet.begin(), colSet.end(), 0);
  //  HFactor factor;
  //  factor.setup(matrix, colSet);
  //  BeersInt rank_deficiency = factor.build();
  //  // Must not have timed out
  //  assert(rank_deficiency >= 0);
  //  beersLogDev(options->log_options, BeersLogType::kInfo,
  //              "HPresolve::removeDependentFreeCols Got %d free cols, checking
  //              " "for dependent free cols\n", (int)matrix.num_col_);
  //  // Analyse what's been removed
  //  BeersInt num_removed_row = 0;
  //  BeersInt num_removed_nz = 0;
  //  BeersInt num_fictitious_cols_skipped = 0;
  //  for (BeersInt k = 0; k < rank_deficiency; k++) {
  //    if (factor.var_with_no_pivot[k] >= 0) {
  //      BeersInt redundant_col = freeCols[factor.var_with_no_pivot[k]];
  //      num_removed_nz += colsize[redundant_col];
  //      fixColToZero(postsolve_stack, redundant_col);
  //    } else {
  //      num_fictitious_cols_skipped++;
  //    }
  //  }
  //  beersLogDev(
  //      options->log_options, BeersLogType::kInfo,
  //      "HPresolve::removeDependentFreeCols Removed %d rows and %d nonzeros",
  //      (int)num_removed_row, (int)num_removed_nz);
  //  if (num_fictitious_cols_skipped)
  //    beersLogDev(options->log_options, BeersLogType::kInfo,
  //                ", avoiding %d fictitious rows",
  //                (int)num_fictitious_cols_skipped);
  //  beersLogDev(options->log_options, BeersLogType::kInfo, "\n");
  //
  //  analysis_.logging_on_ = logging_on;
  //  if (logging_on)
  //  analysis_.stopPresolveRuleLog(kPresolveRuleDependentFreeCols);
  //
  //  return Result::kOk;
}

HPresolve::Result HPresolve::aggregator(BeersPostsolveStack& postsolve_stack) {
  ComplTimeScope complTimeScope(complTiming.aggregatorT);
  assert(analysis_.allow_rule_[kPresolveRuleAggregator]);
  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleAggregator);
  substitutionOpportunities.erase(
      std::remove_if(substitutionOpportunities.begin(),
                     substitutionOpportunities.end(),
                     [&](const std::pair<BeersInt, BeersInt>& p) {
                       BeersInt row = p.first;
                       BeersInt col = p.second;
                       return rowDeleted[row] || colDeleted[col] ||
                              !isImpliedFree(col) || !isDualImpliedFree(row);
                     }),
      substitutionOpportunities.end());

  pdqsort(
      substitutionOpportunities.begin(), substitutionOpportunities.end(),
      [&](const std::pair<BeersInt, BeersInt>& nz1,
          const std::pair<BeersInt, BeersInt>& nz2) {
        BeersInt minLen1 = std::min(rowsize[nz1.first], colsize[nz1.second]);
        BeersInt minLen2 = std::min(rowsize[nz2.first], colsize[nz2.second]);
        if (minLen1 == 2 && minLen2 != 2) return true;
        if (minLen2 == 2 && minLen1 != 2) return false;

        int64_t sizeProd1 = int64_t(rowsize[nz1.first]) * colsize[nz1.second];
        int64_t sizeProd2 = int64_t(rowsize[nz2.first]) * colsize[nz2.second];
        if (sizeProd1 < sizeProd2) return true;
        if (sizeProd2 < sizeProd1) return false;
        if (minLen1 < minLen2) return true;
        if (minLen2 < minLen1) return false;

        return std::make_tuple(BeersHashHelpers::hash(std::make_pair(
                                   uint32_t(nz1.first), uint32_t(nz1.second))),
                               nz1.first, nz1.second) <
               std::make_tuple(BeersHashHelpers::hash(std::make_pair(
                                   uint32_t(nz2.first), uint32_t(nz2.second))),
                               nz2.first, nz2.second);
      });

  BeersInt nfail = 0;
  for (size_t i = 0; i < substitutionOpportunities.size(); ++i) {
    BeersInt row = substitutionOpportunities[i].first;
    BeersInt col = substitutionOpportunities[i].second;

    if (rowDeleted[row] || colDeleted[col] || !isImpliedFree(col) ||
        !isDualImpliedFree(row) || isComplMember(col) || isComplRow(row) ||
        (dualReductionsBanned() && !isEquation(row))) {
      // Complementarity: a complementarity row must never be the pivot (it
      // is branched on and would be deleted), and substitution through a
      // non-equation row rests on implied row-dual bounds from the leader
      // objective -- a dual reduction, unsound while complementarity is
      // enforced outside the LP.  Equation pivots are exact and stay allowed.
      substitutionOpportunities[i].first = -1;
      continue;
    }

    BeersInt nzPos = findNonzero(row, col);
    if (nzPos == -1) {
      substitutionOpportunities[i].first = -1;
      continue;
    }
    if (model->integrality_[col] == BeersVarType::kInteger) {
      StatusResult impliedIntegral = isImpliedIntegral(col);
      HPRESOLVE_CHECKED_CALL(static_cast<Result>(impliedIntegral));
      if (!impliedIntegral) continue;
    }

    // in the case where the row has length two or the column has length two
    // we always do the substitution since the fillin can never be problematic
    if (rowsize[row] == 2 || colsize[col] == 2) {
      storeRow(row);
      substituteFreeCol(postsolve_stack, row, col, true);
      substitutionOpportunities[i].first = -1;
      HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));
      HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
      continue;
    }

    double maxVal = rowsize[row] < colsize[col] ? getMaxAbsRowVal(row)
                                                : getMaxAbsColVal(col);
    if (std::fabs(Avalue[nzPos]) < maxVal * options->presolve_pivot_threshold) {
      maxVal = rowsize[row] < colsize[col] ? getMaxAbsColVal(col)
                                           : getMaxAbsRowVal(row);
      if (std::fabs(Avalue[nzPos]) <
          maxVal * options->presolve_pivot_threshold) {
        substitutionOpportunities[i].first = -1;
        continue;
      }
    }

    storeRow(row);
    BeersInt fillin = -(rowsize[row] + colsize[col] - 1);
    for (const auto& nz : getColumnVector(col)) {
      if (nz.index() == row) continue;
      fillin += countFillin(nz.index());

      if (fillin > options->presolve_substitution_maxfillin) break;
    }

    if (fillin > options->presolve_substitution_maxfillin) {
      ++nfail;
      // if the fill in is too much for multiple tries, then we stop
      // as this indicates that the rows/columns are becoming too dense
      // for substitutions
      if (nfail == 3) break;
      continue;
    }

    nfail = 0;
    substituteFreeCol(postsolve_stack, row, col, true);
    substitutionOpportunities[i].first = -1;
    HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));
    HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
  }

  substitutionOpportunities.erase(
      std::remove_if(
          substitutionOpportunities.begin(), substitutionOpportunities.end(),
          [](const std::pair<BeersInt, BeersInt>& p) { return p.first == -1; }),
      substitutionOpportunities.end());

  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleAggregator);
  return Result::kOk;
}

void HPresolve::substitute(BeersInt substcol, BeersInt staycol, double offset,
                           double scale) {
  // Complementarity-member columns are never chosen as the substituted column.
  assert(!isComplMember(substcol));
  // Preserve explicit integrality, i.e., upgrade implied integral
  // column if it is substituting an integral column. Pair members are never
  // implied integer, so this never changes a pair member's type.
  if (model->integrality_[substcol] == BeersVarType::kInteger &&
      model->integrality_[staycol] == BeersVarType::kImplicitInteger) {
    model->integrality_[staycol] = BeersVarType::kInteger;
    for (const BeersSliceNonzero& nonzero : getColumnVector(staycol)) {
      ++rowsizeInteger[nonzero.index()];
      --rowsizeImplInt[nonzero.index()];
    }
  }

  // substitute the column in each row where it occurs
  for (BeersInt coliter = colhead[substcol]; coliter != -1;) {
    BeersInt colrow = Arow[coliter];
    double colval = Avalue[coliter];
    // walk to the next position before doing any modifications, because
    // the current position will be deleted in the loop below
    assert(Acol[coliter] == substcol);
    BeersInt colpos = coliter;
    coliter = Anext[coliter];
    assert(!rowDeleted[colrow]);
    unlink(colpos);

    // adjust the sides
    if (model->row_lower_[colrow] != -kBeersInf)
      model->row_lower_[colrow] -= colval * offset;

    if (model->row_upper_[colrow] != kBeersInf)
      model->row_upper_[colrow] -= colval * offset;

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
}

HPresolve::Result HPresolve::fixColToLower(BeersPostsolveStack& postsolve_stack,
                                           BeersInt col) {
  double fixval = model->col_lower_[col];
  if (fixval == -kBeersInf) return Result::kDualInfeasible;

  // printf("fixing column %" BEERSINT_FORMAT " to %.15g\n", col, fixval);

  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleFixedCol);
  postsolve_stack.fixedColAtLower(col, fixval, model->col_cost_[col],
                                  getColumnVector(col));
  removeFixedCol(col, fixval);
  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleFixedCol);
  return Result::kOk;
}

HPresolve::Result HPresolve::fixColToUpper(BeersPostsolveStack& postsolve_stack,
                                           BeersInt col) {
  double fixval = model->col_upper_[col];
  if (fixval == kBeersInf) return Result::kDualInfeasible;

  // printf("fixing column %" BEERSINT_FORMAT " to %.15g\n", col, fixval);

  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleFixedCol);
  postsolve_stack.fixedColAtUpper(col, fixval, model->col_cost_[col],
                                  getColumnVector(col));
  removeFixedCol(col, fixval);
  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleFixedCol);
  return Result::kOk;
}

void HPresolve::fixColToZero(BeersPostsolveStack& postsolve_stack,
                             BeersInt col) {
  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleFixedCol);
  postsolve_stack.fixedColAtZero(col, model->col_cost_[col],
                                 getColumnVector(col));
  removeFixedCol(col, 0.0);
  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleFixedCol);
}

void HPresolve::removeRow(BeersInt row) {
  // Record WHY a complementarity row is being deleted, while the answer is
  // still knowable.  dropResolvedComplementarityPairs cannot re-derive it: it
  // runs after a batch of reductions, by which point the row's bounds no
  // longer describe its state here.  (measurement: docs/internal/misc.md)
  if (hasComplementarity() && isComplRow(row)) {
    if (complRowDeletedResolved.size() < static_cast<size_t>(model->num_row_))
      complRowDeletedResolved.resize(model->num_row_, 0);
    const BeersInt lam = rowComplDual[row];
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
  storeRow(row);
  for (BeersInt rowiter : rowpositions) {
    assert(Arow[rowiter] == row);
    unlink(rowiter);
  }
}

void HPresolve::removeFixedCol(BeersInt col) {
  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleFixedCol);
  removeFixedCol(col, model->col_lower_[col]);
  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleFixedCol);
}

void HPresolve::removeFixedCol(BeersInt col, double fixval) {
  // remember the fix value of a complementarity member: it decides whether
  // its pair is resolved (zero) or forces the partner to zero (positive) --
  // see releaseResolvedComplementarityPairs
  if (isComplMember(col)) complColFixValue[col] = fixval;
  // mark the column as deleted first so that it is not registered as singleton
  // column upon removing its non-zeros
  markColDeleted(col);

  for (BeersInt coliter = colhead[col]; coliter != -1;) {
    BeersInt colrow = Arow[coliter];
    double colval = Avalue[coliter];
    assert(Acol[coliter] == col);

    BeersInt colpos = coliter;
    coliter = Anext[coliter];

    if (model->row_lower_[colrow] != -kBeersInf)
      model->row_lower_[colrow] -= colval * fixval;

    if (model->row_upper_[colrow] != kBeersInf)
      model->row_upper_[colrow] -= colval * fixval;

    unlink(colpos);

    reinsertEquation(colrow);
  }

  model->offset_ += model->col_cost_[col] * fixval;
  assert(std::isfinite(model->offset_));
  model->col_cost_[col] = 0;
}

// The loop tests i < size(): a nested reduction can clear singletonRows
// while the loop runs, and i != size() then runs off its end (upstream
// HiGHS PR 3139).
HPresolve::Result HPresolve::removeRowSingletons(
    BeersPostsolveStack& postsolve_stack) {
  for (size_t i = 0; i < singletonRows.size(); ++i) {
    BeersInt row = singletonRows[i];
    if (rowDeleted[row] || rowsize[row] > 1) continue;
    // row presolve will delegate to rowSingleton() if the row size is 1
    // if the singleton row has become empty it will also remove the row
    HPRESOLVE_CHECKED_CALL(rowPresolve(postsolve_stack, row));
  }

  singletonRows.clear();

  return Result::kOk;
}

// The loop tests i < size(), as removeRowSingletons does (upstream HiGHS
// PR 3139).
HPresolve::Result HPresolve::presolveColSingletons(
    BeersPostsolveStack& postsolve_stack) {
  for (size_t i = 0; i < singletonColumns.size(); ++i) {
    // Between two columns no reduction is half applied
    HPRESOLVE_CHECKED_CALL(checkLoopTimeLimit(
        i, kColLoopTimeCheckInterval, "the singleton column loop"));
    BeersInt col = singletonColumns[i];
    if (colDeleted[col]) continue;
    HPRESOLVE_CHECKED_CALL(colPresolve(postsolve_stack, col));
  }
  singletonColumns.erase(
      std::remove_if(
          singletonColumns.begin(), singletonColumns.end(),
          [&](BeersInt col) { return colDeleted[col] || colsize[col] > 1; }),
      singletonColumns.end());

  return Result::kOk;
}

HPresolve::Result HPresolve::presolveChangedRows(
    BeersPostsolveStack& postsolve_stack) {
  std::vector<BeersInt> changedRows;
  changedRows.reserve(model->num_row_ - numDeletedRows);
  changedRows.swap(changedRowIndices);
  for (BeersInt row : changedRows) {
    if (rowDeleted[row]) continue;
    HPRESOLVE_CHECKED_CALL(rowPresolve(postsolve_stack, row));
    changedRowFlag[row] = rowDeleted[row];
  }

  return Result::kOk;
}

HPresolve::Result HPresolve::presolveChangedCols(
    BeersPostsolveStack& postsolve_stack) {
  std::vector<BeersInt> changedCols;
  changedCols.reserve(model->num_col_ - numDeletedCols);
  changedCols.swap(changedColIndices);
  for (size_t i = 0; i != changedCols.size(); ++i) {
    // Between two columns no reduction is half applied
    HPRESOLVE_CHECKED_CALL(checkLoopTimeLimit(
        i, kColLoopTimeCheckInterval, "the changed column loop"));
    const BeersInt col = changedCols[i];
    if (colDeleted[col]) continue;
    HPRESOLVE_CHECKED_CALL(colPresolve(postsolve_stack, col));
    changedColFlag[col] = colDeleted[col];
  }

  return Result::kOk;
}

HPresolve::Result HPresolve::removeDoubletonEquations(
    BeersPostsolveStack& postsolve_stack) {
  EquationReadScope eqReadScope(*this);
  auto eq = equations.begin();
  while (eq != equations.end()) {
    BeersInt eqrow = eq->second;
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

HPresolve::Result HPresolve::strengthenInequalities(
    BeersPostsolveStack& postsolve_stack, BeersInt& num_strengthened) {
  ComplTimeScope complTimeScope(complTiming.strengthenT);
  std::vector<int8_t> complementation;
  std::vector<BeersCDouble> reducedcost;
  std::vector<BeersCDouble> upper;
  std::vector<BeersInt> indices;
  std::vector<BeersInt> positions;
  std::vector<BeersInt> stack;
  std::vector<double> coefs;
  std::vector<BeersInt> cover;

  num_strengthened = 0;
  // Check for timeout according to this frequency
  const BeersInt check_time_frequency = 100;

  for (BeersInt row = 0; row != model->num_row_; ++row) {
    if (rowsize[row] <= 1) continue;
    if (isRanged(row)) continue;
    // Complementarity rows must keep their slack function intact:
    // coefficient tightening preserves the feasible SET but turns strictly
    // slack points tight, corrupting the row-pair semantics "row active <=>
    // dual free".
    if (isComplRow(row)) continue;

    // do not run on very dense rows as this could get expensive
    BeersInt rowsize_limit =
        std::max(BeersInt{1000}, (model->num_col_ - numDeletedCols) / 20);
    if (rowsize[row] > rowsize_limit) continue;

    // printf("strengthening knapsack of %" BEERSINT_FORMAT " vars\n",
    // rowsize[row]);

    BeersCDouble maxviolation;
    BeersCDouble continuouscontribution = 0.0;
    // maximum contribution of negligible terms not used in covers; a term is
    // negligible if its maximum contribution is at most primal_feastol
    BeersCDouble smallcontribution = 0.0;
    double scale;

    if (model->row_lower_[row] != -kBeersInf) {
      // ax >= lb, treat as -ax <= -lb --> -ax + lb <= 0
      maxviolation = model->row_lower_[row];
      scale = -1.0;
    } else {
      // ax <= ub --> ax - ub <= 0
      maxviolation = -model->row_upper_[row];
      scale = 1.0;
    }

    complementation.clear();
    reducedcost.clear();
    upper.clear();
    indices.clear();
    positions.clear();
    complementation.reserve(rowsize[row]);
    reducedcost.reserve(rowsize[row]);
    upper.reserve(rowsize[row]);
    indices.reserve(rowsize[row]);
    positions.reserve(rowsize[row]);
    stack.reserve(rowsize[row]);
    stack.push_back(rowroot[row]);

    bool skiprow = false;

    while (!stack.empty()) {
      // pop element from stack
      BeersInt pos = stack.back();
      stack.pop_back();

      // add non-zeros to stack
      if (ARright[pos] != -1) stack.push_back(ARright[pos]);
      if (ARleft[pos] != -1) stack.push_back(ARleft[pos]);

      // get column index
      BeersInt col = Acol[pos];

      // skip row if a column bound is not finite
      skiprow = model->col_lower_[col] == -kBeersInf ||
                model->col_upper_[col] == kBeersInf;
      if (skiprow) break;

      // compute maximum violation
      // scale =  1:  ax <=  ub --> violation =  ax - ub > 0
      // scale = -1: -ax <= -lb --> violation = -ax + lb > 0
      // this means that for scale = 1 we sum up an upper bound on constraint
      // activity, and for scale = -1 we sum up a lower bound on constraint
      // activity.
      int8_t comp;
      double weight = Avalue[pos] * scale;
      BeersCDouble ub = static_cast<BeersCDouble>(model->col_upper_[col]) -
                        static_cast<BeersCDouble>(model->col_lower_[col]);
      if (weight > 0) {
        comp = 1;
        maxviolation +=
            static_cast<BeersCDouble>(model->col_upper_[col]) * weight;
      } else {
        comp = -1;
        maxviolation +=
            static_cast<BeersCDouble>(model->col_lower_[col]) * weight;
        weight = -weight;
      }

      if (model->integrality_[col] == BeersVarType::kContinuous) {
        continuouscontribution += weight * ub;
        continue;
      }

      if (weight * ub <= primal_feastol) {
        smallcontribution += weight * ub;
        continue;
      }

      indices.push_back(static_cast<BeersInt>(reducedcost.size()));
      positions.push_back(pos);
      reducedcost.push_back(weight);
      complementation.push_back(comp);
      upper.push_back(ub);
    }

    // Check for timeout according to frequency, unless a particularly
    // dense row has just been analysed
    if ((row & check_time_frequency) == 0 || 10 * rowsize[row] > rowsize_limit)
      HPRESOLVE_CHECKED_CALL(checkTimeLimit());

    if (skiprow) {
      stack.clear();
      continue;
    }

    // maxviolation <= 0 implies that the constraint is redundant:
    // scale =  1: upper bound on activity <= model->row_upper_[row]
    // scale = -1: model->row_lower_[row]  <= lower bound on activity
    if (maxviolation <= primal_feastol) {
      HPRESOLVE_CHECKED_CALL(rowPresolve(postsolve_stack, row));
      continue;
    }

    const double smallVal =
        std::max(100 * primal_feastol,
                 primal_feastol * static_cast<double>(maxviolation));
    // Each pass lowers maxviolation by step * coverrhs > 0 and removes at
    // least one cover member, or brings maxviolation to zero, but it can add
    // a slack term, so the number of passes has no bound in terms of the row
    // alone. A slack term's range is at most 1000 plus the members' ranges,
    // and a chain of slack terms that each take the step of a member with a
    // small reduced cost runs about one pass per unit of that range; the
    // passes are capped at 1000 per eligible entry, and the time limit is
    // checked every 1000 passes.
    const size_t maxPasses = 1000 * (indices.size() + 1);
    size_t numPasses = 0;
    while (true) {
      if (maxviolation - continuouscontribution - smallcontribution <=
              smallVal ||
          indices.empty() || numPasses == maxPasses)
        break;
      if (++numPasses % 1000 == 0) HPRESOLVE_CHECKED_CALL(checkTimeLimit());

      pdqsort(indices.begin(), indices.end(), [&](BeersInt i1, BeersInt i2) {
        return std::make_pair(reducedcost[i1], i1) >
               std::make_pair(reducedcost[i2], i2);
      });

      BeersCDouble lambda =
          maxviolation - continuouscontribution - smallcontribution;

      cover.clear();
      cover.reserve(indices.size());

      for (size_t i = indices.size(); i > 0; --i) {
        BeersInt index = indices[i - 1];
        BeersCDouble delta = upper[index] * reducedcost[index];

        if (upper[index] <= 1000.0 && reducedcost[index] > smallVal &&
            lambda - delta <= smallVal)
          cover.push_back(index);
        else
          lambda -= delta;
      }

      if (cover.empty() || lambda <= smallVal) break;
      // lambda is a difference of nearly equal sums. BeersCDouble arithmetic
      // does not renormalize, so its low part can be as large as its high
      // part, and the divisions below then return a wrong quotient: a
      // negative one rounds a member's coefficient up to zero, the step
      // removes the violation without a valid cover, and the strengthened
      // row is wrong.
      lambda.renormalize();

      BeersInt alpos = *std::min_element(
          cover.begin(), cover.end(), [&](BeersInt i1, BeersInt i2) {
            if (reducedcost[i1] <= 1e-3 || reducedcost[i2] <= 1e-3)
              return reducedcost[i1] > reducedcost[i2];
            return reducedcost[i1] < reducedcost[i2];
          });

      BeersCDouble al = reducedcost[alpos];
      coefs.resize(cover.size());
      BeersCDouble coverrhs = max(ceil(lambda / al - primal_feastol), 1.0);
      BeersCDouble slackupper = -coverrhs;

      // The step relies on the cover inequality sum_i coefs[i] * z_i >=
      // coverrhs; its slack s = sum_i coefs[i] * z_i - coverrhs becomes a new
      // integer term in [0, slackupper]. Every point of the row satisfies
      // sum_i r_i z_i >= lambda over the cover, since lambda subtracts the
      // largest contribution of every other term. With m_i = min(r_i, lambda)
      // also sum_i m_i z_i >= lambda: either a member with r_i >= lambda has
      // z_i >= 1, or all such members are zero and both sums agree. The z_i
      // are nonnegative integers, so for any al > 0 rounding the
      // coefficients m_i / al up and then the right-hand side lambda / al up
      // keeps the inequality valid; coverrhs rounds lambda / al down within
      // primal_feastol, which only weakens it. coefs[i] rounds m_i / al
      // within small_matrix_value, so it can fall short of the exact rounded
      // coefficient by that much: for coefs[i] >= 1 a relative error of at
      // most small_matrix_value in that coefficient. A member with
      // coefs[i] = 0, though, has m_i > 0 (r_i > smallVal, lambda > smallVal)
      // and is dropped entirely; it can cover lambda on its own, so the
      // inequality cuts off feasible points. This happens when m_i / al is at
      // most small_matrix_value: for every member when lambda / al is that
      // small, or for a member with a small reduced cost when al is the
      // largest one.
      BeersCDouble step = kBeersInf;
      bool zerocoef = false;
      for (size_t i = 0; i != cover.size(); ++i) {
        coefs[i] =
            static_cast<double>(ceil(min(reducedcost[cover[i]], lambda) / al -
                                     options->small_matrix_value));
        if (coefs[i] < 1.0) zerocoef = true;
        slackupper += upper[cover[i]] * coefs[i];
        step = min(step, reducedcost[cover[i]] / coefs[i]);
      }
      step = min(step, maxviolation / coverrhs);
      // Stop strengthening the row at a cover with a zero coefficient, at a
      // negative slack range (the members at their upper bounds satisfy the
      // row whenever any point does, so the cover inequality would cut off
      // feasible points) and at a step that removes no violation. Every step
      // taken so far used coefficients of at least one, so the reduced costs
      // and the remaining violation describe a relaxation of the row that is
      // valid up to that coefficient rounding, as at any other exit of this
      // loop.
      if (zerocoef || slackupper < 0.0 || step <= 0.0) break;
      maxviolation -= step * coverrhs;

      // only the cover members' reduced costs change, so only they can become
      // negligible; move their maximum contribution to smallcontribution and
      // set their reduced cost to zero, so that they are removed below
      for (size_t i = 0; i != cover.size(); ++i) {
        BeersInt index = cover[i];
        reducedcost[index] -= step * coefs[i];
        if (reducedcost[index] * upper[index] <= primal_feastol) {
          if (reducedcost[index] > 0.0)
            smallcontribution += reducedcost[index] * upper[index];
          reducedcost[index] = 0.0;
        }
      }

      // terms with non-positive reduced cost contribute nothing
      indices.erase(
          std::remove_if(indices.begin(), indices.end(),
                         [&](BeersInt i) { return reducedcost[i] <= 0.0; }),
          indices.end());
      if (step * slackupper <= primal_feastol) {
        smallcontribution += step * slackupper;
      } else {
        indices.push_back(static_cast<BeersInt>(reducedcost.size()));
        reducedcost.push_back(step);
        upper.push_back(slackupper);
      }
    }

    double threshold = static_cast<double>(maxviolation + primal_feastol);

    indices.erase(std::remove_if(indices.begin(), indices.end(),
                                 [&](BeersInt i) {
                                   return static_cast<size_t>(i) >=
                                              positions.size() ||
                                          abs(reducedcost[i]) <= threshold;
                                 }),
                  indices.end());
    if (indices.empty()) continue;

    auto updateNonZeros = [&](BeersInt row, BeersCDouble& rhs,
                              BeersInt direction) {
      for (BeersInt i : indices) {
        assert(Arow[positions[i]] == row);
        BeersCDouble coefdelta = direction * (reducedcost[i] - maxviolation);
        BeersInt col = Acol[positions[i]];

        if (complementation[i] == -1) {
          rhs += coefdelta * model->col_lower_[col];
          addToMatrix(row, col, static_cast<double>(coefdelta));
        } else {
          rhs -= coefdelta * model->col_upper_[col];
          addToMatrix(row, col, static_cast<double>(-coefdelta));
        }
      }
    };

    // update / add non-zeros
    if (scale < 0) {
      BeersCDouble lhs = model->row_lower_[row];
      updateNonZeros(row, lhs, BeersInt{-1});
      model->row_lower_[row] = static_cast<double>(lhs);
    } else {
      BeersCDouble rhs = model->row_upper_[row];
      updateNonZeros(row, rhs, BeersInt{1});
      model->row_upper_[row] = static_cast<double>(rhs);
    }

    num_strengthened += indices.size();
  }

  return Result::kOk;
}

HPresolve::Result HPresolve::detectImpliedIntegers() {
  for (BeersInt col = 0; col != model->num_col_; ++col)
    HPRESOLVE_CHECKED_CALL(static_cast<Result>(convertImpliedInteger(col)));
  return Result::kOk;
}

HPresolve::Result HPresolve::detectParallelRowsAndCols(
    BeersPostsolveStack& postsolve_stack) {
  ComplTimeScope complTimeScope(complTiming.parallelRC);
  prcStats.start();
  assert(analysis_.allow_rule_[kPresolveRuleParallelRowsAndCols]);
  const bool logging_on = analysis_.logging_on_;
  if (logging_on)
    analysis_.startPresolveRuleLog(kPresolveRuleParallelRowsAndCols);

  std::vector<std::uint64_t> rowHashes;
  std::vector<std::uint64_t> colHashes;
  std::vector<std::pair<double, BeersInt>> rowMax(rowsize.size());
  std::vector<std::pair<double, BeersInt>> colMax(colsize.size());

  BeersHashTable<BeersInt, BeersInt> numRowSingletons;

  BeersInt nnz = Avalue.size();
  rowHashes.assign(rowsize.begin(), rowsize.end());
  colHashes.assign(colsize.begin(), colsize.end());

  if (prcStats.enabled) prcStats.tAlloc = prcStats.now() - prcStats.t0;

  // Complementarity-pair member columns are pre-filtered out of the column
  // buckets below, so their colMax scale and their column hash are never read
  // and need not be built.  Hoist the "are there any pairs at all" test out of
  // the two per-nonzero loops; without complementarity this is a constant
  // false and the loops are unchanged.
  const bool haveComplCols = !colComplMember.empty();
  auto colHashDead = [&](BeersInt col) {
    return haveComplCols && colComplMember[col];
  };

  // Step 1: Determine scales for rows and columns and remove column singletons
  // from the initial row hashes which are initialized with the row sizes
  for (BeersInt i = 0; i != nnz; ++i) {
    if (Avalue[i] == 0.0) continue;
    assert(!colDeleted[Acol[i]]);
    if (colsize[Acol[i]] == 1) {
      colMax[Acol[i]].first = Avalue[i];
      --rowHashes[Arow[i]];
      numRowSingletons[Arow[i]] += 1;
      continue;
    }
    double absVal = std::abs(Avalue[i]);
    double absRowMax = std::abs(rowMax[Arow[i]].first);

    // among the largest values which are equal in tolerance
    // we use the nonzero with the smallest row/column index for the column/row
    // scale so that we ensure that duplicate rows/columns are scaled to have
    // the same sign
    if (absVal >= absRowMax - options->small_matrix_value) {
      // we are greater or equal with tolerances, check if we are either
      // strictly larger or equal with a smaller index and remember the signed
      // nonzero if one of those things is the case
      if (absVal > absRowMax + options->small_matrix_value ||
          Acol[i] < rowMax[Arow[i]].second) {
        rowMax[Arow[i]].first = Avalue[i];
        rowMax[Arow[i]].second = Acol[i];
      }
    }

    if (colHashDead(Acol[i])) continue;

    double absColMax = std::abs(colMax[Acol[i]].first);
    if (absVal >= absColMax - options->small_matrix_value) {
      if (absVal > absColMax + options->small_matrix_value ||
          Arow[i] < colMax[Acol[i]].second) {
        colMax[Acol[i]].first = Avalue[i];
        colMax[Acol[i]].second = Arow[i];
      }
    }
  }

  if (prcStats.enabled)
    prcStats.tPass1 = prcStats.now() - prcStats.t0 - prcStats.tAlloc;

  // Step 2: Compute hash values for rows and columns excluding singleton
  // columns.
  //
  // sparse_combine() spends a full modular exponentiation on deriving the
  // factor that belongs to the index it is given, ~15 modular multiplications,
  // and this loop calls it twice per nonzero -- which is where the hash build
  // spent nearly all of its time (0.67s of 0.71s per call on
  // neos-5114902-kasavu_50_50).  The factor depends on nothing but the index,
  // so derive it once per index into a grow-only cache and multiply with the
  // looked-up factor instead.  Bit for bit the same hashes; the whole matrix
  // scan drops from 2 * nnz exponentiations to max(numRow, numCol) of them,
  // and to none at all on the second and later calls.
  const double tPow0 = prcStats.enabled ? prcStats.now() : 0.0;
  const size_t numIndexPow =
      static_cast<size_t>(std::max(model->num_row_, model->num_col_));
  if (sparseIndexPow.size() < numIndexPow) {
    const size_t oldSize = sparseIndexPow.size();
    sparseIndexPow.resize(numIndexPow);
    for (size_t i = oldSize; i < numIndexPow; ++i)
      sparseIndexPow[i] = BeersHashHelpers::sparse_index_pow(
          static_cast<BeersInt>(i));
  }
  const std::uint64_t* indexPow = sparseIndexPow.data();
  if (prcStats.enabled) prcStats.tPow = prcStats.now() - tPow0;

  for (BeersInt i = 0; i != nnz; ++i) {
    if (Avalue[i] == 0.0) continue;
    assert(!rowDeleted[Arow[i]] && !colDeleted[Acol[i]]);
    if (colsize[Acol[i]] == 1) {
      colHashes[Acol[i]] = Arow[i];
    } else {
      // The row hash must see every non-singleton nonzero, including those in
      // member columns: only member COLUMNS are excluded from the buckets, the
      // rows they sit in are still candidates.
      BeersHashHelpers::sparse_combine_pow(
          rowHashes[Arow[i]], indexPow[Acol[i]],
          BeersHashHelpers::double_hash_code(Avalue[i] /
                                             rowMax[Arow[i]].first));
      // Same predicate as the colMax skip in step 1 -- it has to be, since
      // without that update colMax would still be zero here.
      if (colHashDead(Acol[i])) continue;
      BeersHashHelpers::sparse_combine_pow(
          colHashes[Acol[i]], indexPow[Arow[i]],
          BeersHashHelpers::double_hash_code(Avalue[i] /
                                             colMax[Acol[i]].first));
    }
  }

  // Step 3: Loop over the rows and columns and put them into buckets using the
  // computed hash values. Whenever a bucket already contains a row/column,
  // check if we can apply a (nearly) parallel row reduction or a
  // parallel/dominated column reduction.
  std::unordered_multimap<std::uint64_t, BeersInt> buckets;

  if (prcStats.enabled) {
    prcStats.tHash = prcStats.now() - prcStats.t0;
    prcStats.tPass2 =
        prcStats.tHash - prcStats.tAlloc - prcStats.tPass1 - prcStats.tPow;
    // Change witness: compare the freshly built hashes against those of the
    // previous call on this same object.  Not part of any timed region: the
    // origin is shifted by the time spent here.
    const double tw0 = prcStats.now();
    prcStats.delRowsCall = numDeletedRows;
    prcStats.delColsCall = numDeletedCols;
    for (BeersInt i = 0; i != nnz; ++i) {
      if (Avalue[i] == 0.0) continue;
      ++prcStats.nnzTotal;
      if (isComplRow(Arow[i])) ++prcStats.nnzComplRow;
      if (isComplMember(Acol[i])) ++prcStats.nnzMemberCol;
    }
    prcStats.haveWitness =
        prcStats.owner == static_cast<const void*>(this) &&
        prcStats.prevNumRow == model->num_row_ &&
        prcStats.prevNumCol == model->num_col_;
    if (prcStats.haveWitness) {
      for (BeersInt i = 0; i != model->num_row_; ++i) {
        if (rowDeleted[i]) continue;
        ++prcStats.rowsCmp;
        if (prcStats.prevRowHash[i] == rowHashes[i])
          ++prcStats.rowsSame;
        else
          prcStats.nnzChangedRows += rowsize[i];
      }
      for (BeersInt i = 0; i != model->num_col_; ++i) {
        if (colDeleted[i]) continue;
        ++prcStats.colsCmp;
        if (prcStats.prevColHash[i] == colHashes[i]) ++prcStats.colsSame;
      }
    }
    prcStats.owner = static_cast<const void*>(this);
    prcStats.prevNumRow = model->num_row_;
    prcStats.prevNumCol = model->num_col_;
    prcStats.prevRowHash = rowHashes;
    prcStats.prevColHash = colHashes;
    prcStats.t0 += prcStats.now() - tw0;
  }

  for (BeersInt i = 0; i != model->num_col_; ++i) {
    if (colDeleted[i]) continue;
    if (colsize[i] == 0) {
      HPRESOLVE_CHECKED_CALL(colPresolve(postsolve_stack, i));
      continue;
    }
    if (prcStats.enabled) {
      ++prcStats.colsSeen;
      if (isComplMember(i)) ++prcStats.colMemberSkipped;
    }
    // A complementarity-pair member is refused by the guard inside the
    // candidate loop below no matter what it is paired with, so keep it out of
    // the buckets entirely -- as the row loop already does for
    // complementarity rows.  Every pair it could appear in, on either side,
    // ends at that guard, so no reduction changes; what goes away is one
    // hash-map insertion and one bucket scan per member column.  On KKT models
    // that is most of the column loop (1.08M of 1.50M live columns on
    // neos-5114902-kasavu_50_50).
    if (isComplMember(i)) continue;
    auto it = buckets.find(colHashes[i]);
    decltype(it) last = it;

    BeersInt delCol = -1;
    BeersInt parallelColCandidate = -2;
    int64_t bucketLen = 0;

    while (it != buckets.end() && it->first == colHashes[i]) {
      parallelColCandidate = it->second;
      last = it++;
      if (prcStats.enabled) {
        ++prcStats.colCands;
        ++bucketLen;
      }

      // we want to check if the columns are parallel, first rule out
      // hash collisions with different size columns
      if (colsize[i] != colsize[parallelColCandidate]) {
        if (prcStats.enabled) ++prcStats.colRefusedSize;
        continue;
      }
      // Skip if either column is a complementarity-pair member: merging would
      // eliminate one column and dominance fixing could remove its branchable
      // variable.  (Both sides are now pre-filtered above, so this is a
      // belt-and-braces check.)
      if (isComplMember(i) || isComplMember(parallelColCandidate)) {
        if (prcStats.enabled) ++prcStats.colRefusedMember;
        continue;
      }
      // The columns have the same length. Next we determine whether domination
      // is possible in one of the directions, and if it is we designate the
      // dominating column as column 2. The first thing we check is whether the
      // the objective value of one of the (scaled) columns is strictly better
      // then the objective value of the other column which rules out domination
      // in one direction.

      BeersInt col = -1;
      BeersInt duplicateCol = -1;
      double colScale;

      // helpers for checking dominance between parallel columns which is
      // possible for different cases of the variable types: if col can be
      // increased infinitely in which case duplicateCol can be fixed to its
      // lower bound. duplicateCol can be decreased infinitely in which case col
      // can be fixed to its upper bound. for both cases we exploit that the
      // column that remains unfixed can always compensate for the fixed column.
      // This only holds if the compensating column can compensate exactly for
      // feasible value of the fixed column. In the continuous case this
      // trivially holds. In the case where both variables are integer and the
      // scale is +- 1 this also holds trivially. If the scale is > 1 and both
      // variables are integer, this only holds in one direction. We can apply
      // the reduction due to the following reasoning: Applying the scale to
      // col, means we change its meaning and it is not an integer variable
      // anymore, but a variable that moves on multiples of 1/scale. As we have
      // taken care that the scale is >=1 and integral for two integer
      // variables, the scaled column can always exactly compensate for the
      // other column as it can move by 1/k with k being integer. Hence every
      // kth allowed value is integral and no integral value is skipped. If the
      // compensating column is integral
      bool checkColImplBounds = true;
      bool checkDuplicateColImplBounds = true;
      auto colUpperInf = [&]() {
        if (!checkColImplBounds) return false;
        if (mipsolver == nullptr) {
          // for LP we check strict redundancy of the bounds as otherwise dual
          // postsolve might fail when the bound is used in the optimal solution
          return colScale > 0 ? isUpperStrictlyImplied(col)
                              : isLowerStrictlyImplied(col);
        } else {
          // for MIP we do not need dual postsolve so the reduction is valid if
          // the bound is weakly redundant
          return colScale > 0 ? isUpperImplied(col) : isLowerImplied(col);
        }
      };

      auto colLowerInf = [&]() {
        if (!checkColImplBounds) return false;
        if (mipsolver == nullptr) {
          return colScale > 0 ? isLowerStrictlyImplied(col)
                              : isUpperStrictlyImplied(col);
        } else {
          return colScale > 0 ? isLowerImplied(col) : isUpperImplied(col);
        }
      };

      auto duplicateColUpperInf = [&]() {
        if (!checkDuplicateColImplBounds) return false;
        if (mipsolver == nullptr) {
          return isUpperStrictlyImplied(duplicateCol);
        } else {
          return isUpperImplied(duplicateCol);
        }
      };

      auto duplicateColLowerInf = [&]() {
        if (!checkDuplicateColImplBounds) return false;
        if (mipsolver == nullptr) {
          return isLowerStrictlyImplied(duplicateCol);
        } else {
          return isLowerImplied(duplicateCol);
        }
      };

      // Now check the if the variable types rule out domination in one
      // direction and already skip the column if that rules out domination in
      // both directions due to the previous check on the objective.
      if (model->integrality_[i] == BeersVarType::kInteger &&
          model->integrality_[parallelColCandidate] == BeersVarType::kInteger) {
        // both variables are integral, hence the scale must be integral
        // therefore first choose the smaller colMax value for col2, then check
        // integrality of colMax[col1] / colMax[col2].
        if (std::abs(colMax[i].first) <
            std::abs(colMax[parallelColCandidate].first)) {
          col = i;
          duplicateCol = parallelColCandidate;
        } else {
          col = parallelColCandidate;
          duplicateCol = i;
        }

        double scaleCand = colMax[duplicateCol].first / colMax[col].first;
        if (fractionality(scaleCand, &colScale) > options->small_matrix_value)
          continue;
        assert(std::abs(colScale) >= 1.0);

        // if the scale is larger than 1, duplicate column cannot compensate for
        // all values of scaled col due to integrality as the scaled column
        // moves on a grid of 1/scale.
        //
        // ToDo: Check whether this is too restrictive
        if (colScale != 1.0) checkDuplicateColImplBounds = false;
      } else if (model->integrality_[i] == BeersVarType::kInteger) {
        col = i;
        duplicateCol = parallelColCandidate;
        colScale = colMax[duplicateCol].first / colMax[col].first;

        // as col is integral and duplicateCol is not col cannot compensate for
        // duplicate col
        checkColImplBounds = false;
      } else {
        col = parallelColCandidate;
        duplicateCol = i;
        colScale = colMax[duplicateCol].first / colMax[col].first;

        // as col might be integral and duplicateCol is not integral. In that
        // case col cannot compensate for duplicate col
        checkColImplBounds =
            model->integrality_[parallelColCandidate] != BeersVarType::kInteger;
      }

      double objDiff = static_cast<double>(
          model->col_cost_[col] * static_cast<BeersCDouble>(colScale) -
          model->col_cost_[duplicateCol]);
      // if (std::abs(objDiff) > options->small_matrix_value) continue;
      constexpr BeersInt kMergeParallelCols = 0;
      constexpr BeersInt kDominanceColToUpper = 1;
      constexpr BeersInt kDominanceColToLower = 2;
      constexpr BeersInt kDominanceDuplicateColToUpper = 3;
      constexpr BeersInt kDominanceDuplicateColToLower = 4;

      BeersInt reductionCase = kMergeParallelCols;
      // now do the case distinctions for dominated columns
      // the cases are a lot simpler due to the helper functions
      // for checking the infinite bounds which automatically
      // incorporate the check for the variable types that allow domination.
      if (objDiff < -options->dual_feasibility_tolerance) {
        // scaled col is better than duplicate col
        if (colUpperInf() && model->col_lower_[duplicateCol] != -kBeersInf)
          reductionCase = kDominanceDuplicateColToLower;
        else if (duplicateColLowerInf() &&
                 (colScale < 0 || model->col_upper_[col] != kBeersInf) &&
                 (colScale > 0 || model->col_lower_[col] != -kBeersInf))
          reductionCase =
              colScale > 0 ? kDominanceColToUpper : kDominanceColToLower;
        else
          continue;
      } else if (objDiff > options->dual_feasibility_tolerance) {
        // duplicate col is better than scaled col
        if (colLowerInf() && model->col_upper_[duplicateCol] != kBeersInf)
          reductionCase = kDominanceDuplicateColToUpper;
        else if (duplicateColUpperInf() &&
                 (colScale < 0 || model->col_lower_[col] != -kBeersInf) &&
                 (colScale > 0 || model->col_upper_[col] != kBeersInf))
          reductionCase =
              colScale > 0 ? kDominanceColToLower : kDominanceColToUpper;
        else
          continue;
      } else {
        if (colUpperInf() && model->col_lower_[duplicateCol] != -kBeersInf)
          reductionCase = kDominanceDuplicateColToLower;
        else if (colLowerInf() && model->col_upper_[duplicateCol] != kBeersInf)
          reductionCase = kDominanceDuplicateColToUpper;
        else if (duplicateColUpperInf() &&
                 (colScale < 0 || model->col_lower_[col] != -kBeersInf) &&
                 (colScale > 0 || model->col_upper_[col] != kBeersInf))
          reductionCase =
              colScale > 0 ? kDominanceColToLower : kDominanceColToUpper;
        else if (duplicateColLowerInf() &&
                 (colScale < 0 || model->col_upper_[col] != kBeersInf) &&
                 (colScale > 0 || model->col_lower_[col] != -kBeersInf))
          reductionCase =
              colScale > 0 ? kDominanceColToUpper : kDominanceColToLower;
      }
      // The dominance cases keep only some optimal points; the capacity
      // guard (see capacityGuard()) keeps the merge only.
      if (reductionCase != kMergeParallelCols && capacityGuard()) continue;
      if (reductionCase == kMergeParallelCols) {
        const bool x_int = model->integrality_[col] == BeersVarType::kInteger;
        const bool y_int =
            model->integrality_[duplicateCol] == BeersVarType::kInteger;
        bool illegal_scale = true;
        if (x_int) {
          // The only possible reduction if the column parallelism check
          // succeeds is to merge the two columns into one. If one column is
          // integral this means we have restrictions on integers and need to
          // check additional conditions to allow the merging of two integer
          // columns, or a continuous column and an integer.
          if (model->integrality_[duplicateCol] != BeersVarType::kInteger) {
            assert(!y_int);
            // only one column is integral which cannot be duplicateCol due to
            // the way we assign the columns above
            //
            // Scale must not exceed 1/(y_u-y_l) in magnitude
            illegal_scale =
                std::abs(colScale * (model->col_upper_[duplicateCol] -
                                     model->col_lower_[duplicateCol])) <
                1.0 - primal_feastol;
          } else {
            // Both columns integer
            assert(x_int && y_int);
            // Scale must be integer and not exceed (x_u-x_l)+1 in magnitude
            const double scale_limit = model->col_upper_[col] -
                                       model->col_lower_[col] + 1 +
                                       primal_feastol;
            illegal_scale = std::fabs(colScale) > scale_limit;
          }
          if (illegal_scale) continue;
        } else {
          // Neither column integer: no problem with
          assert(!x_int && !y_int);
        }
      }

      bool parallel = true;
      if (prcStats.enabled) ++prcStats.colParallelChecks;
      // now check whether the coefficients are actually parallel
      for (const BeersSliceNonzero& colNz : getColumnVector(col)) {
        if (prcStats.enabled) ++prcStats.colFindNz;
        BeersInt duplicateColRowPos = findNonzero(colNz.index(), duplicateCol);
        parallel = duplicateColRowPos != -1;
        if (!parallel) break;

        parallel = std::abs(static_cast<double>(
                       Avalue[duplicateColRowPos] -
                       static_cast<BeersCDouble>(colScale) * colNz.value())) <=
                   options->small_matrix_value;
        if (!parallel) break;
      }

      if (!parallel) continue;

      // ParallelColAbsorb rounds its shift when both columns are integer.
      const bool bothIntegral =
          model->integrality_[col] == BeersVarType::kInteger &&
          model->integrality_[duplicateCol] == BeersVarType::kInteger;
      switch (reductionCase) {
        case kDominanceDuplicateColToLower:
          delCol = duplicateCol;
          if (colsize[duplicateCol] == 1) {
            BeersInt row = Arow[colhead[duplicateCol]];
            numRowSingletons[row] -= 1;
          }
          // Forward map for original-space points (see ParallelColAbsorb):
          // a user solution with the dominated column off its fixed bound
          // otherwise maps to an infeasible presolved point.
          postsolve_stack.parallelColAbsorb(col, duplicateCol, colScale,
                                            model->col_lower_[duplicateCol],
                                            bothIntegral);
          HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, duplicateCol));
          break;
        case kDominanceDuplicateColToUpper:
          delCol = duplicateCol;
          if (colsize[duplicateCol] == 1) {
            BeersInt row = Arow[colhead[duplicateCol]];
            numRowSingletons[row] -= 1;
          }
          postsolve_stack.parallelColAbsorb(col, duplicateCol, colScale,
                                            model->col_upper_[duplicateCol],
                                            bothIntegral);
          HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, duplicateCol));
          break;
        case kDominanceColToLower:
          delCol = col;
          if (colsize[col] == 1) {
            BeersInt row = Arow[colhead[col]];
            numRowSingletons[row] -= 1;
          }
          postsolve_stack.parallelColAbsorb(duplicateCol, col, 1.0 / colScale,
                                            model->col_lower_[col],
                                            bothIntegral);
          HPRESOLVE_CHECKED_CALL(fixColToLower(postsolve_stack, col));
          break;
        case kDominanceColToUpper:
          delCol = col;
          if (colsize[col] == 1) {
            BeersInt row = Arow[colhead[col]];
            numRowSingletons[row] -= 1;
          }
          postsolve_stack.parallelColAbsorb(duplicateCol, col, 1.0 / colScale,
                                            model->col_upper_[col],
                                            bothIntegral);
          HPRESOLVE_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
          break;
        case kMergeParallelCols:
          // Template-aware veto: skip exactly the merges remapSdTemplate's
          // rescue paths (pair rewrite / link merge) cannot undo -- see
          // sdTemplateVetoesMerge.  Skipping a reduction is always sound.
          if (sdTemplateVetoesMerge(postsolve_stack, col, duplicateCol,
                                    colScale))
            break;
          const bool ok_merge = postsolve_stack.duplicateColumn(
              colScale, model->col_lower_[col], model->col_upper_[col],
              model->col_lower_[duplicateCol], model->col_upper_[duplicateCol],
              col, duplicateCol,
              model->integrality_[col] == BeersVarType::kInteger,
              model->integrality_[duplicateCol] == BeersVarType::kInteger,
              options->mip_feasibility_tolerance);
          if (!ok_merge) {
            continue;
          }
          // When merging a continuous variable into an integer
          // variable, the integer will become continuous - since any
          // value in its range can be mapped back to an integer and a
          // continuous variable. Hence the number of integer
          // variables in the rows corresponding to the former integer
          // variable reduces.
          //
          // With the opposite - merging an integer variable into a
          // continuous variable - the retained variable is
          // continuous, so no action is required
          bool rowsizeIntReduction =
              model->integrality_[duplicateCol] != BeersVarType::kInteger &&
              model->integrality_[col] == BeersVarType::kInteger;
          if (rowsizeIntReduction)
            model->integrality_[col] = BeersVarType::kContinuous;

          // markChangedCol stamps the C5 column channel itself, so the
          // integrality change above needs no separate complC5TouchCol.
          markChangedCol(col);
          if (colsize[duplicateCol] == 1) {
            BeersInt row = Arow[colhead[duplicateCol]];
            numRowSingletons[row] -= 1;
          }

          // compute bounds of merged variable
          double mergeLower = 0;
          double mergeUpper = 0;
          if (colScale > 0) {
            mergeLower = model->col_lower_[col] +
                         colScale * model->col_lower_[duplicateCol];
            mergeUpper = model->col_upper_[col] +
                         colScale * model->col_upper_[duplicateCol];
          } else {
            mergeLower = model->col_lower_[col] +
                         colScale * model->col_upper_[duplicateCol];
            mergeUpper = model->col_upper_[col] +
                         colScale * model->col_lower_[duplicateCol];
          }

          // change bounds
          HPRESOLVE_CHECKED_CALL(changeColBounds(col, mergeLower, mergeUpper));

          // mark duplicate column as deleted
          markColDeleted(duplicateCol);
          // remove all nonzeros of duplicateCol
          for (BeersInt coliter = colhead[duplicateCol]; coliter != -1;) {
            assert(Acol[coliter] == duplicateCol);

            BeersInt colpos = coliter;
            BeersInt colrow = Arow[coliter];

            // if an integer column was merged into a continuous one make
            // sure to update the integral rowsize
            if (rowsizeIntReduction) rowsizeInteger[colrow] -= 1;

            coliter = Anext[coliter];

            unlink(colpos);

            reinsertEquation(colrow);
          }
          // set cost to zero
          model->col_cost_[duplicateCol] = 0;
          delCol = duplicateCol;

          // remove implied bounds, since they might in general not be valid
          // anymore
          resetColImpliedBounds(col);

          // if an implicit integer and an integer column were merged, check if
          // merged continuous column is implicit integer after merge
          if (rowsizeIntReduction && model->integrality_[duplicateCol] ==
                                         BeersVarType::kImplicitInteger) {
            StatusResult impliedInteger = isImpliedInteger(col);
            HPRESOLVE_CHECKED_CALL(static_cast<Result>(impliedInteger));
            if (impliedInteger) convertImpliedInteger(col, -1, true);
          }
          break;
      }

      break;
    }

    if (prcStats.enabled)
      prcStats.colBucketMax = std::max(prcStats.colBucketMax, bucketLen);

    if (delCol != -1) {
      if (prcStats.enabled) ++prcStats.colSuccess;
      if (delCol != i) buckets.erase(last);

      // we could have new row singletons since a column was removed. Remove
      // those rows immediately
      HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
      HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));
    } else {
      buckets.emplace_hint(last, colHashes[i], i);
    }
  }

  buckets.clear();

  if (prcStats.enabled)
    prcStats.tCol = prcStats.now() - prcStats.t0 - prcStats.tHash;

  for (BeersInt i = 0; i != model->num_row_; ++i) {
    if (rowDeleted[i]) continue;
    // A complementarity row is branched on and must survive: keep it out of
    // the parallel-row buckets entirely, so it is neither merged into a
    // candidate nor used to modify one.  (A pair-aware merge of two exactly
    // parallel complementarity rows -- residuals coincide, so their duals
    // can be aggregated and one pair dropped -- would be a valid future
    // reduction, but requires merging the pairs as well.)
    if (isComplRow(i)) {
      if (prcStats.enabled) ++prcStats.rowMemberSkipped;
      continue;
    }
    if (rowsize[i] <= 1 || (rowsize[i] == 2 && isEquation(i))) {
      HPRESOLVE_CHECKED_CALL(rowPresolve(postsolve_stack, i));
      continue;
    }
    auto getNumSingletons = [&](BeersInt row) {
      const BeersInt* numSingletonPtr = numRowSingletons.find(row);
      return (numSingletonPtr ? *numSingletonPtr : 0);
    };

    const BeersInt numSingleton = getNumSingletons(i);

    if (prcStats.enabled) {
      ++prcStats.rowsSeen;
      if (rowsize[i] - numSingleton == 0) ++prcStats.rowPureSingleton;
    }

    // A row whose nonzeros all sit in singleton columns can never take part in
    // a parallel-row reduction, so keep it out of the buckets entirely.
    // Proof, against the two guards below: the first requires the candidate to
    // have the same non-singleton size, i.e. also zero, so both rows have
    // numSingleton == rowsize >= 2 (rowsize <= 1 was handled above); the
    // second then hits the `numSingletonCandidate > 1 || numSingleton > 1`
    // branch, whose escape needs one of the two rows to have NO extra
    // singleton -- impossible here.  A candidate with a nonzero non-singleton
    // size is refused by the first guard.  So every pair involving such a row
    // is refused, and dropping them changes no reduction.
    //
    // This matters because these rows all hash to the same value: rowHashes is
    // seeded with rowsize and decremented once per singleton-column nonzero,
    // and only non-singleton nonzeros are mixed in, so a pure-singleton row
    // hashes to 0.  On KKT models they are numerous (25.9k on
    // neos-4722843-widden_50_50), and the resulting single bucket made the
    // scan quadratic: 336M candidate visits, 100% refused.
    if (rowsize[i] - numSingleton == 0) continue;

    auto it = buckets.find(rowHashes[i]);
    decltype(it) last = it;

#if !ENABLE_SPARSIFY_FOR_LP
    if (mipsolver == nullptr && options->lp_presolve_requires_basis_postsolve &&
        numSingleton != 0)
      continue;
#endif
    BeersInt delRow = -1;
    int64_t rowBucketLen = 0;
    if (it != buckets.end()) storeRow(i);
    while (it != buckets.end() && it->first == rowHashes[i]) {
      BeersInt parallelRowCand = it->second;
      last = it++;
      if (prcStats.enabled) {
        ++prcStats.rowCands;
        ++rowBucketLen;
      }

      // Capacity guard (see capacityGuard()): a restart presolve must not let
      // a cut row absorb or replace a model row, nor become an equation that
      // could then be added into a model row or make one dependent, because
      // the cut rows leave the model again at the end of the presolve.  The
      // surviving row of a pair is the candidate, so a cut-row candidate is
      // skipped; a cut row i may still tighten a model-row candidate.
      if (capacityGuard() && postsolve_stack.isCutRow(parallelRowCand))
        continue;

      // a candidate deleted since it entered the bucket is skipped
      if (rowDeleted[parallelRowCand]) continue;

      const BeersInt numSingletonCandidate = getNumSingletons(parallelRowCand);

#if !ENABLE_SPARSIFY_FOR_LP
      if (mipsolver == nullptr &&
          options->lp_presolve_requires_basis_postsolve &&
          numSingletonCandidate != 0) {
        if (prcStats.enabled) ++prcStats.rowRefusedLpBasis;
        continue;
      }
#endif
      if (rowsize[i] - numSingleton !=
          rowsize[parallelRowCand] - numSingletonCandidate) {
        if (prcStats.enabled) ++prcStats.rowRefusedSize;
        continue;
      }

      if (numSingletonCandidate > 1 || numSingleton > 1) {
        // we only handle the case where the rows have at most one extra
        // singleton except when one row has no extra singleton and is an
        // equation. In that case we sparsify the other row by adding the
        // equation and can subsequently solve it as an individual component as
        // it is a row which only contains singletons
        if ((numSingleton != 0 || !isEquation(i)) &&
            (numSingletonCandidate != 0 || !isEquation(parallelRowCand))) {
          if (prcStats.enabled) ++prcStats.rowRefusedSingletonRule;
          continue;
        }
      } else if (numSingletonCandidate != numSingleton) {
        // if only one of the two constraints has an extra singleton,
        // we require at least one of the constraints to be an equation
        // if that is the case we can add that equation to the other row
        // and will make it into either a row singleton or a doubleton equation
        // which is removed afterwards
        if (!isEquation(i) && !isEquation(parallelRowCand)) {
          if (prcStats.enabled) ++prcStats.rowRefusedSingletonRule;
          continue;
        }
      }

      double rowScale = rowMax[parallelRowCand].first / rowMax[i].first;
      // check parallel case
      bool parallel = true;
      if (prcStats.enabled) ++prcStats.rowParallelChecks;
      for (const BeersSliceNonzero& rowNz : getStoredRow()) {
        if (colsize[rowNz.index()] == 1)  // skip singletons
          continue;
        if (prcStats.enabled) ++prcStats.rowFindNz;
        BeersInt nzPos = findNonzero(parallelRowCand, rowNz.index());
        parallel = nzPos != -1;
        if (!parallel) break;

        parallel = std::abs(static_cast<double>(
                       Avalue[nzPos] -
                       static_cast<BeersCDouble>(rowScale) * rowNz.value())) <=
                   options->small_matrix_value;
        if (!parallel) break;
      }
      if (!parallel) continue;

      if (numSingleton == 0 && numSingletonCandidate == 0) {
        bool rowLowerTightened = false;
        bool rowUpperTightened = false;
        double newUpper;
        double newLower;
        if (rowScale > 0) {
          newUpper = model->row_upper_[i] * rowScale;
          newLower = model->row_lower_[i] * rowScale;
        } else {
          newLower = model->row_upper_[i] * rowScale;
          newUpper = model->row_lower_[i] * rowScale;
        }

        if (newUpper < model->row_upper_[parallelRowCand]) {
          if (newUpper < model->row_lower_[parallelRowCand] - primal_feastol)
            return Result::kPrimalInfeasible;

          if (newUpper < model->row_lower_[parallelRowCand])
            newUpper = model->row_lower_[parallelRowCand];

          if (newUpper < model->row_upper_[parallelRowCand]) {
            rowUpperTightened = true;
            if (rowScale > 0) {
              double tmp = rowDualLower[i] / rowScale;
              rowDualLower[i] = rowDualLower[parallelRowCand] * rowScale;
              rowDualLower[parallelRowCand] = tmp;
            } else {
              double tmp = rowDualUpper[i] / rowScale;
              rowDualUpper[i] = rowDualLower[parallelRowCand] * rowScale;
              rowDualLower[parallelRowCand] = tmp;
            }

            model->row_upper_[parallelRowCand] = newUpper;
          }
        }

        if (newLower > model->row_lower_[parallelRowCand]) {
          if (newLower > model->row_upper_[parallelRowCand] + primal_feastol)
            return Result::kPrimalInfeasible;

          if (newLower > model->row_upper_[parallelRowCand])
            newLower = model->row_upper_[parallelRowCand];

          if (newLower > model->row_lower_[parallelRowCand]) {
            // the rows lower bound is tightened
            // instead of updating the activities of dual constraints, we
            // can simply swap the bounds on the row duals. If the old
            // lower bound on the row dual was finite, the new row dual
            // lower bound is infinite as the new row lower bound must be
            // a finite value. This infinite contribution, was, however,
            // already counted from the parallel row. Therefore by
            // swapping the bounds unlinking the other row will not
            // decrease the infinity counter, but simply remove a bound
            // with zero contribution. For a negative scale we need to
            // swap with the negated upper bound of the row dual of row i.
            rowLowerTightened = true;
            if (rowScale > 0) {
              double tmp = rowDualUpper[i] / rowScale;
              rowDualUpper[i] = rowDualUpper[parallelRowCand] * rowScale;
              rowDualUpper[parallelRowCand] = tmp;
            } else {
              double tmp = rowDualLower[i] / rowScale;
              rowDualLower[i] = rowDualUpper[parallelRowCand] * rowScale;
              rowDualUpper[parallelRowCand] = tmp;
            }

            model->row_lower_[parallelRowCand] = newLower;
          }
        }
        // remove implied bounds, since they might in general not be valid
        // anymore
        resetRowDualImpliedBounds(parallelRowCand);

        postsolve_stack.duplicateRow(parallelRowCand, rowUpperTightened,
                                     rowLowerTightened, i, rowScale);
        delRow = i;
        markRowDeleted(i);
        for (BeersInt rowiter : rowpositions) unlink(rowiter);
        break;
      } else if (isEquation(i)) {
        // row i is equation and parallel (except for singletons)
        // add to the row parallelRowCand
        // printf(
        //    "nearly parallel case with %" BEERSINT_FORMAT " singletons in eq
        //    row and %" BEERSINT_FORMAT " " "singletons in other row(eq=%"
        //    BEERSINT_FORMAT ")\n", numSingleton, numSingletonCandidate,
        //    model->row_lower_[parallelRowCand] ==
        //        model->row_upper_[parallelRowCand]);
        HPRESOLVE_CHECKED_CALL(equalityRowAddition(
            postsolve_stack, i, parallelRowCand, -rowScale, getStoredRow()));
        delRow = parallelRowCand;
        // the row presolve of the changed row can change row i and the
        // stored row positions, stop scanning
        break;
      } else if (isEquation(parallelRowCand)) {
        // printf(
        //    "nearly parallel case with %" BEERSINT_FORMAT " singletons in eq
        //    row and %" BEERSINT_FORMAT " " "singletons in other inequality
        //    row\n", numSingletonCandidate, numSingleton);
        // the row parallelRowCand is an equation; add it to the other row
        HPRESOLVE_CHECKED_CALL(equalityRowAddition(
            postsolve_stack, parallelRowCand, i,
            -rowMax[i].first / rowMax[parallelRowCand].first,
            getRowVector(parallelRowCand)));
        // row i has changed or has been deleted, stop scanning
        delRow = i;
        break;
      } else {
        assert(numSingleton == 1);
        assert(numSingletonCandidate == 1);

        double rowUpper;
        double rowLower;
        if (rowScale > 0) {
          rowUpper = model->row_upper_[i] * rowScale;
          rowLower = model->row_lower_[i] * rowScale;
        } else {
          rowLower = model->row_upper_[i] * rowScale;
          rowUpper = model->row_lower_[i] * rowScale;
        }
        // todo: two inequalities with one singleton. check whether the rows can
        // be converted to equations by introducing a shared slack variable
        // which is the case if the singletons have similar properties
        // (objective sign, bounds, scaled coefficient) and the scaled right
        // hand sides match. Then the case reduces to adding one equation to the
        // other and substituting one of the singletons due to the resulting
        // doubleton equation.
        //        printf("todo, two inequalities with one additional
        //        singleton\n");
        (void)rowLower;
        (void)rowUpper;
      }
    }

    if (prcStats.enabled && rowBucketLen > prcStats.rowBucketMax) {
      prcStats.rowBucketMax = rowBucketLen;
      prcStats.rowMaxBucketCore = rowsize[i] - numSingleton;
    }

    if (delRow != -1) {
      if (prcStats.enabled) ++prcStats.rowSuccess;
      if (delRow != i) buckets.erase(last);

      HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
    } else
      buckets.emplace_hint(last, rowHashes[i], i);
  }

  if (prcStats.enabled) {
    prcStats.tRow = prcStats.now() - prcStats.t0 - prcStats.tHash -
                    prcStats.tCol;
    prcStats.delRowsCall = numDeletedRows - prcStats.delRowsCall;
    prcStats.delColsCall = numDeletedCols - prcStats.delColsCall;
    prcStats.report(model->num_col_, model->num_row_);
  }

  analysis_.logging_on_ = logging_on;
  if (logging_on)
    analysis_.stopPresolveRuleLog(kPresolveRuleParallelRowsAndCols);

  return Result::kOk;
}

template <typename RowStorageFormat>
HPresolve::Result HPresolve::equalityRowAddition(
    BeersPostsolveStack& postsolve_stack, BeersInt stayrow, BeersInt removerow,
    double scale, const BeersMatrixSlice<RowStorageFormat>& rowvector) {
  // extract non-zero positions
  std::vector<BeersInt> stay_rowpositions;
  getRowPositions(stayrow, stay_rowpositions);

  // update postsolve information
  postsolve_stack.equalityRowAddition(removerow, stayrow, scale, rowvector);

  // iterate over non-zero positions instead of iterating over the
  // BeersMatrixSlice because the latter contains pointers to Acol and Avalue
  // that may be invalidated if these vectors are reallocated
  // (see std::vector::push_back performed in HPresolve::addToMatrix).
  for (BeersInt rowiter : stay_rowpositions) {
    BeersInt pos = findNonzero(removerow, Acol[rowiter]);
    if (pos != -1)
      unlink(pos);  // all common nonzeros are cancelled, as the rows are
                    // parallel
    else            // might introduce a singleton
      addToMatrix(removerow, Acol[rowiter], scale * Avalue[rowiter]);
  }

  if (model->row_upper_[removerow] != kBeersInf)
    model->row_upper_[removerow] = static_cast<double>(
        model->row_upper_[removerow] +
        static_cast<BeersCDouble>(scale) * model->row_upper_[stayrow]);
  if (model->row_lower_[removerow] != -kBeersInf)
    model->row_lower_[removerow] = static_cast<double>(
        model->row_lower_[removerow] +
        static_cast<BeersCDouble>(scale) * model->row_upper_[stayrow]);

  // the addition changes the size of removerow, so an equation must be
  // re-keyed in the size-ordered equation set; otherwise the next
  // removeDoubletonEquations finds a stale size
  reinsertEquation(removerow);

  // row is now a singleton row, doubleton equation, or a row
  // that contains only singletons and we let the normal row presolve
  // handle the cases
  HPRESOLVE_CHECKED_CALL(rowPresolve(postsolve_stack, removerow));
  return Result::kOk;
}

void HPresolve::setRelaxedImpliedBounds() {
  double hugeBound = primal_feastol / kBeersTiny;
  for (BeersInt i = 0; i != model->num_col_; ++i) {
    if (model->col_lower_[i] >= implColLower[i] &&
        model->col_upper_[i] <= implColUpper[i])
      continue;

    if (std::abs(implColLower[i]) <= hugeBound) {
      // if the bound is derived from a small nonzero value
      // then we want to increase the margin so that we make sure
      // the row it was derived from is violated if the column sits
      // at this relaxed bound in the final solution.
      BeersInt nzPos = findNonzero(colLowerSource[i], i);

      double boundRelax = std::max(1000.0, std::abs(implColLower[i])) *
                          primal_feastol /
                          std::min(1.0, std::abs(Avalue[nzPos]));

      double newLb = implColLower[i] - boundRelax;
      if (newLb > model->col_lower_[i] + boundRelax)
        model->col_lower_[i] = newLb;
    }

    if (std::abs(implColUpper[i]) <= hugeBound) {
      BeersInt nzPos = findNonzero(colUpperSource[i], i);

      double boundRelax = std::max(1000.0, std::abs(implColUpper[i])) *
                          primal_feastol /
                          std::min(1.0, std::abs(Avalue[nzPos]));

      double newUb = implColUpper[i] + boundRelax;
      if (newUb < model->col_upper_[i] - boundRelax)
        model->col_upper_[i] = newUb;
    }
  }
}

void HPresolve::extractVarBounds(BeersInt row) {
  // extract variable bound constraints from the row

  // return if row is empty or a singleton or contains no integer variables
  if (mipsolver == nullptr || rowsize[row] <= 1 || rowsizeInteger[row] == 0)
    return;

  // check if variable bounds can be derived from row
  BeersInt numInfSumLower = impliedRowBounds.getNumInfSumLower(row);
  BeersInt numInfSumUpper = impliedRowBounds.getNumInfSumUpper(row);
  bool useLhs = model->row_lower_[row] != -kBeersInf && numInfSumUpper <= 1;
  bool useRhs = model->row_upper_[row] != kBeersInf && numInfSumLower <= 1;
  if (!useLhs && !useRhs) return;

  // check if row contains a single binary variable
  BeersInt binCol = -1;
  double binCoef = 0.0;
  for (const auto& nonzero : getRowVector(row)) {
    // skip fixed variables
    if (model->col_lower_[nonzero.index()] ==
        model->col_upper_[nonzero.index()])
      continue;

    // find binary variable
    if (model->integrality_[nonzero.index()] == BeersVarType::kInteger &&
        model->col_lower_[nonzero.index()] == 0.0 &&
        model->col_upper_[nonzero.index()] == 1.0) {
      // return if there is more than one binary variable
      if (binCol != -1) return;
      binCol = nonzero.index();
      binCoef = nonzero.value();
    }
  }
  // return if there is no binary variable
  if (binCol == -1) return;

  for (const auto& nonzero : getRowVector(row)) {
    // skip fixed variables
    if (model->col_lower_[nonzero.index()] ==
        model->col_upper_[nonzero.index()])
      continue;

    // skip binary variable
    if (nonzero.index() == binCol) continue;

    // compute VLB constant
    double vlbConstant = -kBeersInf;
    if (useLhs) {
      double residual = impliedRowBounds.getResidualSumUpper(
          row, nonzero.index(), nonzero.value(), binCol, binCoef, 0.0);
      if (residual != kBeersInf) {
        vlbConstant = static_cast<double>(
            (static_cast<BeersCDouble>(model->row_lower_[row]) - residual) /
            std::abs(nonzero.value()));
        useLhs = numInfSumUpper == 0;
      }
    }

    // compute VUB constant
    double vubConstant = kBeersInf;
    if (useRhs) {
      double residual = impliedRowBounds.getResidualSumLower(
          row, nonzero.index(), nonzero.value(), binCol, binCoef, 0.0);
      if (residual != -kBeersInf) {
        vubConstant = static_cast<double>(
            (static_cast<BeersCDouble>(model->row_upper_[row]) - residual) /
            std::abs(nonzero.value()));
        useRhs = numInfSumLower == 0;
      }
    }

    // switch sign if continuous variable has a negative coefficient
    if (nonzero.value() < 0) {
      vlbConstant *= -1;
      vubConstant *= -1;
      std::swap(vlbConstant, vubConstant);
    }

    // compute coefficient for binary variable
    double vbCoef = -binCoef / nonzero.value();

    // add VLB
    if (vlbConstant != -kBeersInf)
      mipsolver->mipdata_->implications.addVLB(
          nonzero.index(), binCol, vbCoef, vlbConstant,
          model->col_lower_[nonzero.index()],
          model->integrality_[nonzero.index()] != BeersVarType::kContinuous);

    // add VUB
    if (vubConstant != kBeersInf)
      mipsolver->mipdata_->implications.addVUB(
          nonzero.index(), binCol, vbCoef, vubConstant,
          model->col_upper_[nonzero.index()],
          model->integrality_[nonzero.index()] != BeersVarType::kContinuous);

    // stop if no additional variable bounds can be found
    if (!useLhs && !useRhs) break;
  }
}

HPresolve::Result HPresolve::sparsify(BeersPostsolveStack& postsolve_stack) {
  ComplTimeScope complTimeScope(complTiming.sparsifyT);
  assert(analysis_.allow_rule_[kPresolveRuleSparsify]);
  std::vector<BeersPostsolveStack::Nonzero> sparsifyRows;
  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleSparsify);
  HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));
  HPRESOLVE_CHECKED_CALL(removeDoubletonEquations(postsolve_stack));
  EquationReadScope eqReadScope(*this);
  std::vector<BeersInt> tmpEquations;
  tmpEquations.reserve(equations.size());

  const double minNonzeroVal = std::sqrt(primal_feastol);

  for (const auto& eq : equations) tmpEquations.emplace_back(eq.second);
  for (BeersInt eqrow : tmpEquations) {
    if (rowDeleted[eqrow]) continue;

    assert(!rowDeleted[eqrow]);
    assert(isEquation(eqrow));

    storeRow(eqrow);

    BeersInt sparsestCol = -1;
    BeersInt secondSparsestCol = -1;
    BeersInt sparsestColLen = kBeersIInf;
    BeersInt secondSparsestColLen = kBeersIInf;
    for (BeersInt nzPos : rowpositions) {
      BeersInt col = Acol[nzPos];
      if (colsize[col] < sparsestColLen) {
        secondSparsestCol = sparsestCol;
        secondSparsestColLen = sparsestColLen;
        sparsestCol = col;
        sparsestColLen = colsize[col];
      } else if (colsize[col] < secondSparsestColLen) {
        secondSparsestCol = col;
        secondSparsestColLen = colsize[col];
      }
    }

    assert(sparsestCol != -1 && secondSparsestCol != -1);
    assert(colsize[sparsestCol] <= colsize[secondSparsestCol]);

    std::map<double, BeersInt> possibleScales;
    sparsifyRows.clear();

    for (const BeersSliceNonzero& colNz : getColumnVector(sparsestCol)) {
      BeersInt candRow = colNz.index();
      if (candRow == eqrow) continue;

      possibleScales.clear();

      BeersInt misses = 0;
      // allow no fillin if a completely continuous row is used to cancel a row
      // that has integers as there are instances where this leads to a huge
      // deterioration of cut performance
      BeersInt maxMisses = 1;
      if (rowsizeInteger[eqrow] == 0 && rowsizeInteger[candRow] != 0)
        --maxMisses;
      for (const BeersSliceNonzero& nonzero : getStoredRow()) {
        double candRowVal;
        if (nonzero.index() == sparsestCol) {
          candRowVal = colNz.value();
        } else {
          BeersInt nzPos = findNonzero(candRow, nonzero.index());
          if (nzPos == -1) {
            if (model->integrality_[nonzero.index()] ==
                    BeersVarType::kInteger &&
                model->col_upper_[nonzero.index()] -
                        model->col_lower_[nonzero.index()] >
                    1.5) {
              // do not allow fillin of general integers
              misses = 2;
              break;
            }
            ++misses;
            if (misses > maxMisses) break;
            continue;
          }
          candRowVal = Avalue[nzPos];
        }

        double scale = -candRowVal / nonzero.value();
        if (std::abs(scale) > 1e3) continue;

        double scaleTolerance = minNonzeroVal / std::abs(nonzero.value());
        auto it = possibleScales.lower_bound(scale - scaleTolerance);
        if (it != possibleScales.end() &&
            std::abs(it->first - scale) <= scaleTolerance) {
          // there already is a scale that is very close and could produce
          // a matrix value for this nonzero that is below the allowed
          // threshold. Therefore we check if the matrix value is small enough
          // for this nonzero to be deleted, in which case the number of
          // deleted nonzeros for the other scale is increased. If it is not
          // small enough we do not use this scale or the other one because
          // such small matrix values may lead to numerical troubles.

          // scale is already marked to be numerically bad
          if (it->second == -1) continue;

          if (std::abs(it->first * nonzero.value() + candRowVal) <=
              options->small_matrix_value)
            it->second += 1;
          else
            it->second = -1;
        } else
          possibleScales.emplace(scale, 1);
      }

      if (misses > maxMisses || possibleScales.empty()) continue;

      BeersInt numCancel = 0;
      double scale = 0.0;

      for (const auto& s : possibleScales) {
        if (s.second <= misses) continue;

        if (s.second > numCancel ||
            (s.second == numCancel && std::abs(s.first) < std::abs(scale))) {
          scale = s.first;
          numCancel = s.second;
        }
      }

      assert(scale != 0.0 || numCancel == 0);

      // cancels at least one nonzero if the scale cancels more than there is
      // fillin
      if (numCancel > misses) sparsifyRows.emplace_back(candRow, scale);
    }

    if (model->integrality_[sparsestCol] != BeersVarType::kInteger ||
        (model->col_upper_[sparsestCol] - model->col_lower_[sparsestCol]) <
            1.5) {
      // now check for rows which do not contain the sparsest column but all
      // other columns by scanning the second sparsest column
      for (const BeersSliceNonzero& colNz :
           getColumnVector(secondSparsestCol)) {
        BeersInt candRow = colNz.index();
        if (candRow == eqrow) continue;

        if (rowsizeInteger[eqrow] == 0 && rowsizeInteger[candRow] != 0)
          continue;

        BeersInt sparsestColPos = findNonzero(candRow, sparsestCol);

        // if the row has a nonzero for the sparsest column we have already
        // checked it
        if (sparsestColPos != -1) continue;

        possibleScales.clear();
        bool skip = false;
        for (const BeersSliceNonzero& nonzero : getStoredRow()) {
          double candRowVal;
          if (nonzero.index() == secondSparsestCol) {
            candRowVal = colNz.value();
          } else {
            BeersInt nzPos = findNonzero(candRow, nonzero.index());
            // we already have a miss for the sparsest column, so with another
            // one we want to skip the row
            skip = nzPos == -1;
            if (skip) break;

            candRowVal = Avalue[nzPos];
          }

          double scale = -candRowVal / nonzero.value();
          if (std::abs(scale) > 1e3) continue;

          double scaleTolerance = minNonzeroVal / std::abs(nonzero.value());
          auto it = possibleScales.lower_bound(scale - scaleTolerance);
          if (it != possibleScales.end() &&
              std::abs(it->first - scale) <= scaleTolerance) {
            // there already is a scale that is very close and could produce
            // a matrix value for this nonzero that is below the allowed
            // threshold. Therefore we check if the matrix value is small enough
            // for this nonzero to be deleted, in which case the number of
            // deleted nonzeros for the other scale is increased. If it is not
            // small enough we do not use this scale or the other one because
            // such small matrix values may lead to numerical troubles.

            // scale is already marked to be numerically bad
            if (it->second == -1) continue;

            if (std::abs(it->first * nonzero.value() + candRowVal) <=
                options->small_matrix_value) {
              it->second += 1;
            } else {
              // mark scale to be numerically bad
              it->second = -1;
              continue;
            }
          } else
            possibleScales.emplace(scale, 1);
        }

        if (skip || possibleScales.empty()) continue;

        BeersInt numCancel = 0;
        double scale = 0.0;

        for (const auto& s : possibleScales) {
          if (s.second <= 1) continue;
          if (s.second > numCancel ||
              (s.second == numCancel && std::abs(s.first) < std::abs(scale))) {
            scale = s.first;
            numCancel = s.second;
          }
        }

        assert(scale != 0.0 || numCancel == 0);

        // cancels at least one nonzero if the scale cancels more than there is
        // fillin
        if (numCancel > 1) sparsifyRows.emplace_back(candRow, scale);
      }
    }

    if (sparsifyRows.empty()) continue;

    postsolve_stack.equalityRowAdditions(eqrow, getStoredRow(), sparsifyRows);
    double rhs = model->row_lower_[eqrow];
    for (const auto& sparsifyRow : sparsifyRows) {
      BeersInt row = sparsifyRow.index;
      double scale = sparsifyRow.value;

      if (model->row_lower_[row] != -kBeersInf)
        model->row_lower_[row] += scale * rhs;

      if (model->row_upper_[row] != kBeersInf)
        model->row_upper_[row] += scale * rhs;

      for (BeersInt pos : rowpositions)
        addToMatrix(row, Acol[pos], scale * Avalue[pos]);

      reinsertEquation(row);
    }

    HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
    HPRESOLVE_CHECKED_CALL(removeRowSingletons(postsolve_stack));
    HPRESOLVE_CHECKED_CALL(removeDoubletonEquations(postsolve_stack));
  }

  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleSparsify);

  return Result::kOk;
}

bool HPresolve::zeroRowActivityFeasible() const {
  // Check that zero row activity is feasible - called when reduced model
  // has no columns to assess whether the BeersModelStatus returned is
  // kOptimal or kInfeasible (as was required for 2326)
  for (BeersInt iRow = 0; iRow < model->num_row_; iRow++)
    if (model->row_lower_[iRow] > primal_feastol ||
        model->row_upper_[iRow] < -primal_feastol)
      return false;
  return true;
}

BeersInt HPresolve::debugGetCheckCol() const {
  const std::string check_col_name = "";  // c37";
  BeersInt check_col = -1;
  if (check_col_name == "") return check_col;
  if (model->col_names_.size()) {
    if (model->col_hash_.name2index.size() !=
        static_cast<size_t>(model->num_col_))
      model->col_hash_.form(model->col_names_);
    auto search = model->col_hash_.name2index.find(check_col_name);
    if (search != model->col_hash_.name2index.end()) {
      check_col = search->second;
      assert(model->col_names_[check_col] == check_col_name);
    }
  }
  return check_col;
}

BeersInt HPresolve::debugGetCheckRow() const {
  const std::string check_row_name = "";  //"row_ekk_119";
  BeersInt check_row = -1;
  if (check_row_name == "") return check_row;
  if (model->row_names_.size()) {
    if (model->row_hash_.name2index.size() !=
        static_cast<size_t>(model->num_row_))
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
