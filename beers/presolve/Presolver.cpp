// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT
//
// Derived from HiGHS 1.15.1 highs/presolve/HPresolve.cpp; modified for Beers.
// HiGHS: Copyright (c) 2026 HiGHS. Available under the MIT License;
// see third_party/highs/LICENSE.txt.
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "beers/presolve/Presolver.h"

#include "beers/util/env_flag.hpp"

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
#include "beers/lp_data/Highs.h"
#include "io/HighsIO.h"
#include "lp_data/HConst.h"
#include "lp_data/HStruct.h"
#include "lp_data/HighsLpUtils.h"
#include "lp_data/HighsSolution.h"
#include "mip/HighsCliqueTable.h"
#include "mip/HighsImplications.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "mip/HighsObjectiveFunction.h"
#include "beers/bnb/SdRootAggregate.h"
#include "beers/presolve/PresolveTiming.h"
#include "mip/MipTimer.h"
#include "beers/presolve/PostsolveStack.h"
#include "util/HFactor.h"
#include "util/HighsCDouble.h"
#include "util/HighsIntegers.h"
#include "util/HighsLinearSumBounds.h"
#include "util/HighsMemoryAllocation.h"
#include "util/HighsSplay.h"
#include "util/HighsUtils.h"

using namespace beers::bnb;

#define ENABLE_SPARSIFY_FOR_LP 0

#define PRESOLVER_CHECKED_CALL(presolveCall)                           \
  do {                                                                 \
    Presolver::Result __result = presolveCall;                         \
    if (__result != presolve::Presolver::Result::kOk) return __result; \
  } while (0)

namespace presolve {

#ifndef NDEBUG
void Presolver::debugPrintRow(PostsolveStack& postsolve_stack,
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

bool Presolver::okSetInput(HighsLp& model_, const BeersOptions& options_,
                           const HighsInt presolve_reduction_limit,
                           HighsTimer* timer) {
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

  if (mipsolver == nullptr) {
    primal_feastol = options->primal_feasibility_tolerance;
    model->integrality_.assign(model->num_col_, HighsVarType::kContinuous);
  } else
    primal_feastol = options->mip_feasibility_tolerance;

  // Round the integer column bounds before the matrix build below sums them
  // into the row activity bounds (upstream HiGHS PR 3272).  A crossing it
  // finds is reported by the second call in Presolver::presolve.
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
  complState_.fbbtDried = false;
  colPairIndexValid = false;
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
      if (lam_col >= 0 && lam_col < model->num_col_) colComplMember[lam_col] = 1;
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
  numDeletedCols = 0;
  numDeletedRows = 0;
  // initialize substitution opportunities
  for (HighsInt row = 0; row != model->num_row_; ++row) {
    if (!isDualImpliedFree(row)) continue;
    if (isComplRow(row)) continue;  // never substitute through a complementarity row
    for (const HighsSliceNonzero& nonzero : getRowVector(row)) {
      if (isImpliedFree(nonzero.index()))
        substitutionOpportunities.emplace_back(row, nonzero.index());
    }
  }
  // Take value passed in as reduction limit, allowing different
  // values to be used for initial presolve, and after restart
  reductionLimit =
      presolve_reduction_limit < 0 ? kHighsSize_tInf : presolve_reduction_limit;
  if (options->presolve != kHighsOffString &&
      reductionLimit < kHighsSize_tInf) {
    highsLogDev(options->log_options, HighsLogType::kInfo,
                "Presolver::okSetInput reductionLimit = %d\n",
                static_cast<int>(reductionLimit));
  }
  return true;
}

// for MIP presolve
bool Presolver::okSetInput(BranchAndBound& mipsolver,
                           const HighsInt presolve_reduction_limit) {
  this->mipsolver = &mipsolver;

  // Orig-space mask of the follower's free duals (complFreeDualUbPass),
  // read from orig_model_ -- never from the presolved copy -- and refused
  // on a width mismatch.  A sub-MIP never sees the list (loadModel clears
  // bilevel_, runMipPresolve clears it off presolvedModel), so the mask
  // stays empty there, as for any plain MIP.
  complState_.freeDualOrig.clear();
  {
    const HighsLp& om = *mipsolver.orig_model_;
    const auto& fd = om.bilevel_.follower_free_duals;
    if (!fd.empty() && fd.published_num_col == om.num_col_) {
      complState_.freeDualOrig.assign(om.num_col_, 0);
      for (const HighsInt c : fd.cols)
        if (c >= 0 && c < om.num_col_) complState_.freeDualOrig[c] = 1;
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

Presolver::Result Presolver::shrinkProblem(
    PostsolveStack& postsolve_stack) {
  // Release resolved pairs before compressing indices, so that surviving
  // partners of resolved pairs do not stay flagged as members.  This must be
  // the COMMITTING release, not the flags-only drop: a member can be fixed
  // strictly positive by a generic reduction outside fastPresolveLoop (e.g.
  // a forcing row firing during detectParallelRowsAndCols), and dropping
  // that half-decided pair without forcing the partner to zero silently
  // relaxes the model.  Any entry left in complColFixValue afterwards
  // belongs to a pair whose column is deleted, so the map can be cleared.
  if (hasComplementarity())
    PRESOLVER_CHECKED_CALL(releaseResolvedComplementarityPairs());
  complColFixValue.clear();

  complState_.redundancy.invalidate();
  HighsInt oldNumCol = model->num_col_;
  model->num_col_ = 0;
  std::vector<HighsInt> newColIndex(oldNumCol);
  const bool have_col_names = model->col_names_.size() > 0;
  assert(!have_col_names ||
         model->col_names_.size() == static_cast<size_t>(oldNumCol));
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
  HighsInt oldNumRow = model->num_row_;
  const bool have_row_names = model->row_names_.size() > 0;
  assert(!have_row_names ||
         model->row_names_.size() == static_cast<size_t>(oldNumRow));
  model->num_row_ = 0;
  std::vector<HighsInt> newRowIndex(oldNumRow);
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
  colPairIndexValid = false;
  if (!model->bilevel_.pairs.empty()) {
    std::vector<HighsLp::ComplementarityPair> remapped;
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
    std::vector<HighsLp::ComplementarityRowPair> remapped;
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
    mipsolver->mipdata_->getDomain() = VariableDomain(*mipsolver);
    mipsolver->mipdata_->cliquetable.rebuild(model->num_col_, postsolve_stack,
                                             mipsolver->mipdata_->getDomain(),
                                             newColIndex, newRowIndex);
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

Presolver::Result Presolver::scaleMIP(PostsolveStack& postsolve_stack) {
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

    PRESOLVER_CHECKED_CALL(transformColumn(postsolve_stack, i, scale, 0.0));
  }
  return Result::kOk;
}

Presolver::Result Presolver::checkOriginalModelBounds() {
  // Perform integer rounding of bounds on integer variables and check
  // for trivial bound violations. Only called in Presolver::presolve,
  // and before the call to HPresolveInitialSweep::run and
  // Presolver::initialRowAndColPresolve
  //
  // Backport of upstream HiGHS PR 3272 (issue 3271).  In this version the
  // row activity bounds are summed from the column bounds when okSetInput
  // builds the matrix, so okSetInput calls this first to round the bounds
  // before that build; the call in Presolver::presolve then only reports a
  // crossing.  A fractional bound on an integer column breaks reductions
  // that assume an integral bound: the coefficient strengthening shifts the
  // row side by delta * col_lower and so cuts off integer points.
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

Presolver::Result Presolver::initialRowAndColPresolve(
    PostsolveStack& postsolve_stack) {
  // do a full scan over the rows as the singleton arrays and the changed row
  // arrays are not initialized, also unset changedRowFlag so that the row will
  // be added to the changed row vector when it is changed after it was
  // processed
  {
    BEERS_PHASE_SCOPE(kPhInitRow);
    for (HighsInt row = 0; row != model->num_row_; ++row) {
      if (rowDeleted[row]) continue;
      PRESOLVER_CHECKED_CALL(rowPresolve(postsolve_stack, row));
      changedRowFlag[row] = false;
    }
  }

  // same for the columns
  BEERS_PHASE_SCOPE(kPhInitCol);
  for (HighsInt col = 0; col != model->num_col_; ++col) {
    // Between two columns no reduction is half applied
    PRESOLVER_CHECKED_CALL(checkLoopTimeLimit(
        col, kColLoopTimeCheckInterval, "the initial column sweep"));
    if (colDeleted[col]) continue;
    // round and update bounds
    if (model->integrality_[col] != HighsVarType::kContinuous)
      PRESOLVER_CHECKED_CALL(
          changeColBounds(col, model->col_lower_[col], model->col_upper_[col]));
    PRESOLVER_CHECKED_CALL(colPresolve(postsolve_stack, col));
    changedColFlag[col] = false;
  }

  return checkLimits(postsolve_stack);
}

Presolver::Result Presolver::fastPresolveLoop(
    PostsolveStack& postsolve_stack) {
  ComplTimeScope complTimeScope(complTiming.fastLoop);
  BEERS_PHASE_SCOPE(kPhFastLoop);
  ++complTiming.fastLoopCalls;
  do {
    ++complTiming.fastLoopIters;
    storeCurrentProblemSize();

    {
      ComplTimeScope s(complTiming.rowSingletonsT);
      PRESOLVER_CHECKED_CALL(removeRowSingletons(postsolve_stack));
    }

    {
      ComplTimeScope s(complTiming.changedRowsT);
      PRESOLVER_CHECKED_CALL(presolveChangedRows(postsolve_stack));
    }

    {
      ComplTimeScope s(complTiming.doubletonEqT);
      PRESOLVER_CHECKED_CALL(removeDoubletonEquations(postsolve_stack));
    }

    {
      ComplTimeScope s(complTiming.colSingletonsT);
      PRESOLVER_CHECKED_CALL(presolveColSingletons(postsolve_stack));
    }

    {
      ComplTimeScope s(complTiming.changedColsT);
      PRESOLVER_CHECKED_CALL(presolveChangedCols(postsolve_stack));
    }

    complState_.tightenProgress = 0;
    if (model->bilevel_.hasComplementarityPairs())
      PRESOLVER_CHECKED_CALL(complementarityBoundTighten(postsolve_stack));

    // keep looping while the complementarity pass makes progress: its bound
    // commits and pair releases do not delete rows/cols by themselves, so
    // the size-based condition alone would stop before the generic passes
    // (which run first in the next round) get to exploit them -- and vice
    // versa their propagation feeds the next tightening round.
  } while (problemSizeReduction() > 0.01 || complState_.tightenProgress > 0);

  return Result::kOk;
}

Presolver::Result Presolver::presolve(PostsolveStack& postsolve_stack) {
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
      PRESOLVER_CHECKED_CALL(scaleMIP(postsolve_stack));
    }

    // Re-sync every surviving row pair's bound_val to the live bound on its
    // (flip-maintained) at_upper side, restoring the at-rest invariant of
    // ComplementarityRowPair: presolve rewrites member-row bounds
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

  const bool silent = silentLog();
  if (options->presolve != kHighsOffString) {
    // A bilevel run reports presolve as one row of the KKT model block (the
    // final size and the wall time, printed by BranchAndBound::run), so
    // neither this heading nor the per-round progress lines below belong in
    // the default view -- the heading names a phase the block already names,
    // and "202 rows, 401 cols, 698 nonzeros 0s" is an unlabelled repetition
    // of that row.  Both come back under -V.  A vanilla MIP is untouched.
    if (!silent && (!model->bilevel_.from_bilevel_driver() ||
                    beers::util::beers_verbose()))
      highsLogUser(options->log_options, HighsLogType::kInfo,
                   model->bilevel_.from_bilevel_driver()
                       ? "Presolving KKT model\n"
                       : "Presolving model\n");
  }

  // Perform integer rounding of bounds on integer variables and check
  // for trivial bound violations - which yield
  // Result::kPrimalInfeasible
  PRESOLVER_CHECKED_CALL(checkOriginalModelBounds());

  // Set up the logic to allow presolve rules, and logging for their
  // effectiveness
  analysis_.setup(this->model, this->options, this->numDeletedRows,
                  this->numDeletedCols, silent);

  if (options->presolve != kHighsOffString) {
    if (mipsolver) mipsolver->mipdata_->cliquetable.setPresolveFlag(true);

    auto report = [&]() {
      if (!silent && (!model->bilevel_.from_bilevel_driver() ||
                      beers::util::beers_verbose())) {
        HighsInt numCol = model->num_col_ - numDeletedCols;
        HighsInt numRow = model->num_row_ - numDeletedRows;
        HighsInt numNonz =
            static_cast<HighsInt>(Avalue.size() - freeslots.size());
        // Only read the run time if it's to be printed
        const double run_time = options->output_flag ? this->timer->read() : 0;
        std::string time_str = highsTimeSecondToString(run_time);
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

    if (options->presolve_rule_test) {
      PRESOLVER_CHECKED_CALL(presolveRuleTest(postsolve_stack));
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
    PRESOLVER_CHECKED_CALL(complFreeDualUbPass(postsolve_stack));
    {
      ComplTimeScope s(complTiming.prescanT);
      PRESOLVER_CHECKED_CALL(complInfeasiblePrescan());
    }
    {
      ComplTimeScope s(complTiming.initialRCT);
      PRESOLVER_CHECKED_CALL(initialRowAndColPresolve(postsolve_stack));
    }

    HighsInt numParallelRowColCalls = 0;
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
      for (HighsInt iCol = 0; iCol < model->num_col_; ++iCol)
        if (model->integrality_[iCol] != HighsVarType::kContinuous) {
          modelHasIntegerCol = true;
          break;
        }
    bool tryProbing = mipsolver != nullptr && modelHasIntegerCol;
    // bilevel_presolve_compl_probing=off skips complementarityProbing.
    bool tryComplProbing = options->bilevel_presolve_compl_probing;
    HighsInt numCliquesBeforeProbing = -1;
    bool domcolAfterProbingCalled = false;
    bool dependentEquationsCalled = mipsolver != nullptr;
    HighsInt lastPrintSize = kHighsIInf;

    // Start of main presolve loop
    //
    ComplTimeScope mainLoopScope(complTiming.mainLoopT);
    while (true) {
      HighsInt currSize =
          model->num_col_ - numDeletedCols + model->num_row_ - numDeletedRows;
      if (currSize < 0.85 * lastPrintSize) {
        lastPrintSize = currSize;
        report();
      }

      PRESOLVER_CHECKED_CALL(fastPresolveLoop(postsolve_stack));

      storeCurrentProblemSize();

      // when presolving after a restart the clique table and implication
      // structure may contain substitutions which we apply directly before
      // running the aggregator as they might lose validity otherwise
      if (mipsolver != nullptr) {
        HighsInt numDelCol = 0;
        {
          ComplTimeScope s(complTiming.conflictSubT);
          PRESOLVER_CHECKED_CALL(
              applyConflictGraphSubstitutions(postsolve_stack, numDelCol));
        }
      }

      if (analysis_.allow_rule_[kPresolveRuleAggregator]) {
        BEERS_PHASE_SCOPE(kPhAggregator);
        PRESOLVER_CHECKED_CALL(aggregator(postsolve_stack));
      }

      if (problemSizeReduction() > 0.05) continue;

      if (trySparsify && analysis_.allow_rule_[kPresolveRuleSparsify]) {
        HighsInt numNz = numNonzeros();
        {
          BEERS_PHASE_SCOPE(kPhSparsify);
          PRESOLVER_CHECKED_CALL(sparsify(postsolve_stack));
        }
        double nzReduction =
            100.0 * (1.0 - (numNonzeros() / static_cast<double>(numNz)));

        if (nzReduction > 0) {
          highsLogDev(options->log_options, HighsLogType::kInfo,
                      "Sparsify removed %.1f%% of nonzeros\n", nzReduction);

          // #1710 exposes that this should not be
          //
          // fastPresolveLoop(postsolve_stack);
          //
          // but
          PRESOLVER_CHECKED_CALL(fastPresolveLoop(postsolve_stack));
        }
        trySparsify = false;
      }

      if (analysis_.allow_rule_[kPresolveRuleParallelRowsAndCols] &&
          numParallelRowColCalls < 5) {
        if (shrinkProblemEnabled && (numDeletedCols >= model->num_col_ / 2 ||
                                     numDeletedRows >= model->num_row_ / 2)) {
          ComplTimeScope s(complTiming.shrinkT);
          BEERS_PHASE_SCOPE(kPhShrink);
          PRESOLVER_CHECKED_CALL(shrinkProblem(postsolve_stack));

          toCSC(model->a_matrix_.value_, model->a_matrix_.index_,
                model->a_matrix_.start_);
          okFromCSC(model->a_matrix_.value_, model->a_matrix_.index_,
                    model->a_matrix_.start_);
        }
        storeCurrentProblemSize();
        {
          BEERS_PHASE_SCOPE(kPhParallelRC);
          PRESOLVER_CHECKED_CALL(detectParallelRowsAndCols(postsolve_stack));
        }
        ++numParallelRowColCalls;
        if (problemSizeReduction() > 0.05) continue;
      }

      PRESOLVER_CHECKED_CALL(fastPresolveLoop(postsolve_stack));

      if (mipsolver != nullptr) {
        HighsInt num_strengthened = -1;
        PRESOLVER_CHECKED_CALL(
            strengthenInequalities(postsolve_stack, num_strengthened));
        assert(num_strengthened >= 0);
        if (num_strengthened > 0)
          highsLogDev(options->log_options, HighsLogType::kInfo,
                      "Strengthened %" HIGHSINT_FORMAT " coefficients\n",
                      num_strengthened);
      }

      PRESOLVER_CHECKED_CALL(fastPresolveLoop(postsolve_stack));

      if (mipsolver != nullptr && numCliquesBeforeProbing == -1) {
        numCliquesBeforeProbing = mipsolver->mipdata_->cliquetable.numCliques();
        storeCurrentProblemSize();
        {
          ComplTimeScope s(complTiming.domColT);
          PRESOLVER_CHECKED_CALL(dominatedColumns(postsolve_stack));
        }
        if (problemSizeReduction() > 0.0)
          PRESOLVER_CHECKED_CALL(fastPresolveLoop(postsolve_stack));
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
          PRESOLVER_CHECKED_CALL(enumerateSolutions(postsolve_stack));
        }
        if (problemSizeReduction() > 0.05) continue;
      }

      if (tryProbing && analysis_.allow_rule_[kPresolveRuleProbing]) {
        {
          ComplTimeScope s(complTiming.implIntT);
          PRESOLVER_CHECKED_CALL(detectImpliedIntegers());
        }
        storeCurrentProblemSize();
        {
          ComplTimeScope s(complTiming.genProbingT);
          PRESOLVER_CHECKED_CALL(runProbing(postsolve_stack));
        }
        tryProbing = probingContingent > numProbed &&
                     (problemSizeReduction() > 1.0 || probingEarlyAbort);
        trySparsify = true;
        if (problemSizeReduction() > 0.05 || tryProbing) continue;
        PRESOLVER_CHECKED_CALL(fastPresolveLoop(postsolve_stack));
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
          PRESOLVER_CHECKED_CALL(complementarityProbing(numComplCommits));
        }
        if (beers::util::beers_env_on("BEERS_PROBING_TRACE", false))
          fprintf(stderr, "[compl-probing] commits: %d\n",
                  (int)numComplCommits);
        if (numComplCommits > 0) {
          highsLogDev(options->log_options, HighsLogType::kInfo,
                      "Complementarity probing committed %d bounds/fixings\n",
                      (int)numComplCommits);
          PRESOLVER_CHECKED_CALL(fastPresolveLoop(postsolve_stack));
          if (problemSizeReduction() > 0.05) continue;
        }
      }

      if (!dependentEquationsCalled) {
        if (shrinkProblemEnabled && (numDeletedCols >= model->num_col_ / 2 ||
                                     numDeletedRows >= model->num_row_ / 2)) {
          ComplTimeScope s(complTiming.shrinkT);
          BEERS_PHASE_SCOPE(kPhShrink);
          PRESOLVER_CHECKED_CALL(shrinkProblem(postsolve_stack));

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
            PRESOLVER_CHECKED_CALL(removeDependentEquations(postsolve_stack));
          }
          dependentEquationsCalled = true;
        }
        // removeDependentFreeCols is a dual reduction (free columns via dual
        // reasoning); unsound under complementarity. See hasComplementarity().
        if (analysis_.allow_rule_[kPresolveRuleDependentFreeCols] &&
            !dualReductionsBanned())
        {
          ComplTimeScope s(complTiming.depFreeColT);
          PRESOLVER_CHECKED_CALL(removeDependentFreeCols(postsolve_stack));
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
          PRESOLVER_CHECKED_CALL(dominatedColumns(postsolve_stack));
        }
        if (problemSizeReduction() > 0.0)
          PRESOLVER_CHECKED_CALL(fastPresolveLoop(postsolve_stack));
        if (problemSizeReduction() > 0.05) continue;
      }

      break;
    }
    mainLoopScope.stop();

    // Now consider removing slacks
    if (options->presolve_remove_slacks)
    {
      ComplTimeScope s(complTiming.slacksT);
      PRESOLVER_CHECKED_CALL(removeSlacks(postsolve_stack));
    }

    report();
  } else {
    highsLogUser(options->log_options, HighsLogType::kInfo,
                 "\nPresolve is switched off\n");
  }

  return presolveReturn();
}

Presolver::Result Presolver::removeSlacks(
    PostsolveStack& postsolve_stack) {
  // SingletonColumns data structure appears not to be retained
  // throughout presolve
  for (HighsInt iCol = 0; iCol != model->num_col_; ++iCol) {
    if (colDeleted[iCol]) continue;
    if (colsize[iCol] != 1) continue;
    if (model->integrality_[iCol] == HighsVarType::kInteger) continue;
    // A complementarity pair member must survive presolve; this path would
    // delete it via markColDeleted without recording complColFixValue, so
    // the pair would be dropped unverified.  Complementarity rows must keep
    // their slack function and must not absorb a substitution either.
    if (isComplMember(iCol)) continue;
    HighsInt coliter = colhead[iCol];
    HighsInt iRow = Arow[coliter];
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
      for (const HighsSliceNonzero& nonzero : getRowVector(iRow)) {
        HighsInt local_iCol = nonzero.index();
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

Presolver::Result Presolver::checkTimeLimit() {
  assert(timer);
  if (options->time_limit < kHighsInf &&
      timer->read() >= options->time_limit) {
    time_limit_stopped_ = true;
    return Result::kStopped;
  }
  return Result::kOk;
}

Presolver::Result Presolver::checkLimits(PostsolveStack& postsolve_stack) {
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
    PRESOLVER_CHECKED_CALL(checkTimeLimit());

  if (matrix_edits_ > matrix_edit_limit_) return Result::kStopped;
  return numreductions >= reductionLimit ? Result::kStopped : Result::kOk;
}

void Presolver::storeCurrentProblemSize() {
  oldNumCol = model->num_col_ - numDeletedCols;
  oldNumRow = model->num_row_ - numDeletedRows;
}

double Presolver::problemSizeReduction() const {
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

bool Presolver::silentLog() const {
  return mipsolver && mipsolver->mipdata_->numRestarts > 0;
}

HighsModelStatus Presolver::run(PostsolveStack& postsolve_stack) {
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
  assert(model->a_matrix_.numNz() || model->num_row_ == 0);
  auto reportReductions = [&]() {
    if (options->presolve != kHighsOffString &&
        reductionLimit < kHighsSize_tInf) {
      highsLogUser(options->log_options, HighsLogType::kInfo,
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
      presolve_status_ = HighsPresolveStatus::kInfeasible;
      reportReductions();
      return HighsModelStatus::kInfeasible;
    case Result::kDualInfeasible:
      presolve_status_ = HighsPresolveStatus::kUnboundedOrInfeasible;
      reportReductions();
      return HighsModelStatus::kUnboundedOrInfeasible;
  }
  reportReductions();

  // The committing release inside shrinkProblem can detect (primal)
  // infeasibility -- handle it like the presolve() statuses above.
  switch (shrinkProblem(postsolve_stack)) {
    case Result::kStopped:
    case Result::kOk:
      break;
    case Result::kPrimalInfeasible:
      presolve_status_ = HighsPresolveStatus::kInfeasible;
      return HighsModelStatus::kInfeasible;
    case Result::kDualInfeasible:
      presolve_status_ = HighsPresolveStatus::kUnboundedOrInfeasible;
      return HighsModelStatus::kUnboundedOrInfeasible;
  }

  if (mipsolver != nullptr) {
    mipsolver->mipdata_->cliquetable.setPresolveFlag(false);
    mipsolver->mipdata_->cliquetable.setMaxEntries(numNonzeros());
    mipsolver->mipdata_->getDomain().addCutpool(
        mipsolver->mipdata_->getCutPool());
    mipsolver->mipdata_->getDomain().addConflictPool(
        mipsolver->mipdata_->getConflictPool());

    if (mipsolver->mipdata_->numRestarts != 0) {
      std::vector<HighsInt> cutinds;
      std::vector<double> cutvals;
      cutinds.reserve(model->num_col_);
      cutvals.reserve(model->num_col_);
      HighsInt numcuts = 0;
      for (HighsInt i = model->num_row_ - 1; i >= 0; --i) {
        // Presolve compacts rows in order. The temporary cuts follow both
        // the original and appended model rows.
        if (!postsolve_stack.isCutRow(i)) break;

        // row is a cut, remove it from matrix but add to cutpool
        ++numcuts;
        storeRow(i);
        cutinds.clear();
        cutvals.clear();
        for (HighsInt j : rowpositions) {
          cutinds.push_back(Acol[j]);
          cutvals.push_back(Avalue[j]);
        }

        const bool hasUpper = std::isfinite(model->row_upper_[i]);
        const double rhs =
            hasUpper ? model->row_upper_[i] : model->row_lower_[i];
        if (std::isfinite(rhs))
          mipsolver->mipdata_->getCutPool().addCut(
              *mipsolver, cutinds.data(), cutvals.data(), cutinds.size(), rhs,
              hasUpper ? CutSense::kLe : CutSense::kGe,
              rowsizeInteger[i] + rowsizeImplInt[i] == rowsize[i] &&
                  rowCoefficientsIntegral(i, 1.0),
              true, false, false);

        markRowDeleted(i);
        for (HighsInt j : rowpositions) unlink(j);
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
  } else {
    // No reductions performed
    presolve_status_ = HighsPresolveStatus::kNotReduced;
  }

  if (!mipsolver && options->use_implied_bounds_from_presolve)
    setRelaxedImpliedBounds();

  assert(presolve_status_ != HighsPresolveStatus::kNotSet);
  return HighsModelStatus::kNotset;
}

// The loop tests i < size(): a nested reduction can clear singletonRows
// while the loop runs, and i != size() then runs off its end (upstream
// HiGHS PR 3139).
Presolver::Result Presolver::removeRowSingletons(
    PostsolveStack& postsolve_stack) {
  for (size_t i = 0; i < singletonRows.size(); ++i) {
    HighsInt row = singletonRows[i];
    if (rowDeleted[row] || rowsize[row] > 1) continue;
    // row presolve will delegate to rowSingleton() if the row size is 1
    // if the singleton row has become empty it will also remove the row
    PRESOLVER_CHECKED_CALL(rowPresolve(postsolve_stack, row));
  }

  singletonRows.clear();

  return Result::kOk;
}

// The loop tests i < size(), as removeRowSingletons does (upstream HiGHS
// PR 3139).
Presolver::Result Presolver::presolveColSingletons(
    PostsolveStack& postsolve_stack) {
  for (size_t i = 0; i < singletonColumns.size(); ++i) {
    // Between two columns no reduction is half applied
    PRESOLVER_CHECKED_CALL(checkLoopTimeLimit(
        i, kColLoopTimeCheckInterval, "the singleton column loop"));
    HighsInt col = singletonColumns[i];
    if (colDeleted[col]) continue;
    PRESOLVER_CHECKED_CALL(colPresolve(postsolve_stack, col));
  }
  singletonColumns.erase(
      std::remove_if(
          singletonColumns.begin(), singletonColumns.end(),
          [&](HighsInt col) { return colDeleted[col] || colsize[col] > 1; }),
      singletonColumns.end());

  return Result::kOk;
}

Presolver::Result Presolver::presolveChangedRows(
    PostsolveStack& postsolve_stack) {
  std::vector<HighsInt> changedRows;
  changedRows.reserve(model->num_row_ - numDeletedRows);
  changedRows.swap(changedRowIndices);
  for (HighsInt row : changedRows) {
    if (rowDeleted[row]) continue;
    PRESOLVER_CHECKED_CALL(rowPresolve(postsolve_stack, row));
    changedRowFlag[row] = rowDeleted[row];
  }

  return Result::kOk;
}

Presolver::Result Presolver::presolveChangedCols(
    PostsolveStack& postsolve_stack) {
  std::vector<HighsInt> changedCols;
  changedCols.reserve(model->num_col_ - numDeletedCols);
  changedCols.swap(changedColIndices);
  for (size_t i = 0; i != changedCols.size(); ++i) {
    // Between two columns no reduction is half applied
    PRESOLVER_CHECKED_CALL(checkLoopTimeLimit(
        i, kColLoopTimeCheckInterval, "the changed column loop"));
    const HighsInt col = changedCols[i];
    if (colDeleted[col]) continue;
    PRESOLVER_CHECKED_CALL(colPresolve(postsolve_stack, col));
    changedColFlag[col] = colDeleted[col];
  }

  return Result::kOk;
}

Presolver::Result Presolver::removeDoubletonEquations(
    PostsolveStack& postsolve_stack) {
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
    PRESOLVER_CHECKED_CALL(rowPresolve(postsolve_stack, eqrow));
    eq = rowDeleted[eqrow] ? equations.begin() : equations.upper_bound(key);
  }

  return Result::kOk;
}

void Presolver::extractVarBounds(HighsInt row) {
  // extract variable bound constraints from the row

  // return if row is empty or a singleton or contains no integer variables
  if (mipsolver == nullptr || rowsize[row] <= 1 || rowsizeInteger[row] == 0)
    return;

  // check if variable bounds can be derived from row
  HighsInt numInfSumLower = impliedRowBounds.getNumInfSumLower(row);
  HighsInt numInfSumUpper = impliedRowBounds.getNumInfSumUpper(row);
  bool useLhs = model->row_lower_[row] != -kHighsInf && numInfSumUpper <= 1;
  bool useRhs = model->row_upper_[row] != kHighsInf && numInfSumLower <= 1;
  if (!useLhs && !useRhs) return;

  // check if row contains a single binary variable
  HighsInt binCol = -1;
  double binCoef = 0.0;
  for (const auto& nonzero : getRowVector(row)) {
    // skip fixed variables
    if (model->col_lower_[nonzero.index()] ==
        model->col_upper_[nonzero.index()])
      continue;

    // find binary variable
    if (model->integrality_[nonzero.index()] == HighsVarType::kInteger &&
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
    double vlbConstant = -kHighsInf;
    if (useLhs) {
      double residual = impliedRowBounds.getResidualSumUpper(
          row, nonzero.index(), nonzero.value(), binCol, binCoef, 0.0);
      if (residual != kHighsInf) {
        vlbConstant = static_cast<double>(
            (static_cast<HighsCDouble>(model->row_lower_[row]) - residual) /
            std::abs(nonzero.value()));
        useLhs = numInfSumUpper == 0;
      }
    }

    // compute VUB constant
    double vubConstant = kHighsInf;
    if (useRhs) {
      double residual = impliedRowBounds.getResidualSumLower(
          row, nonzero.index(), nonzero.value(), binCol, binCoef, 0.0);
      if (residual != -kHighsInf) {
        vubConstant = static_cast<double>(
            (static_cast<HighsCDouble>(model->row_upper_[row]) - residual) /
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
    if (vlbConstant != -kHighsInf)
      mipsolver->mipdata_->implications.addVLB(
          nonzero.index(), binCol, vbCoef, vlbConstant,
          model->col_lower_[nonzero.index()],
          model->integrality_[nonzero.index()] != HighsVarType::kContinuous);

    // add VUB
    if (vubConstant != kHighsInf)
      mipsolver->mipdata_->implications.addVUB(
          nonzero.index(), binCol, vbCoef, vubConstant,
          model->col_upper_[nonzero.index()],
          model->integrality_[nonzero.index()] != HighsVarType::kContinuous);

    // stop if no additional variable bounds can be found
    if (!useLhs && !useRhs) break;
  }
}

Presolver::Result Presolver::sparsify(PostsolveStack& postsolve_stack) {
  ComplTimeScope complTimeScope(complTiming.sparsifyT);
  assert(analysis_.allow_rule_[kPresolveRuleSparsify]);
  std::vector<PostsolveStack::Nonzero> sparsifyRows;
  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleSparsify);
  PRESOLVER_CHECKED_CALL(removeRowSingletons(postsolve_stack));
  PRESOLVER_CHECKED_CALL(removeDoubletonEquations(postsolve_stack));
  EquationReadScope eqReadScope(*this);
  std::vector<HighsInt> tmpEquations;
  tmpEquations.reserve(equations.size());

  const double minNonzeroVal = std::sqrt(primal_feastol);

  for (const auto& eq : equations) tmpEquations.emplace_back(eq.second);
  for (HighsInt eqrow : tmpEquations) {
    if (rowDeleted[eqrow]) continue;

    assert(!rowDeleted[eqrow]);
    assert(isEquation(eqrow));

    storeRow(eqrow);

    HighsInt sparsestCol = -1;
    HighsInt secondSparsestCol = -1;
    HighsInt sparsestColLen = kHighsIInf;
    HighsInt secondSparsestColLen = kHighsIInf;
    for (HighsInt nzPos : rowpositions) {
      HighsInt col = Acol[nzPos];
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

    std::map<double, HighsInt> possibleScales;
    sparsifyRows.clear();

    for (const HighsSliceNonzero& colNz : getColumnVector(sparsestCol)) {
      HighsInt candRow = colNz.index();
      if (candRow == eqrow) continue;

      possibleScales.clear();

      HighsInt misses = 0;
      // allow no fillin if a completely continuous row is used to cancel a row
      // that has integers as there are instances where this leads to a huge
      // deterioration of cut performance
      HighsInt maxMisses = 1;
      if (rowsizeInteger[eqrow] == 0 && rowsizeInteger[candRow] != 0)
        --maxMisses;
      for (const HighsSliceNonzero& nonzero : getStoredRow()) {
        double candRowVal;
        if (nonzero.index() == sparsestCol) {
          candRowVal = colNz.value();
        } else {
          HighsInt nzPos = findNonzero(candRow, nonzero.index());
          if (nzPos == -1) {
            if (model->integrality_[nonzero.index()] ==
                    HighsVarType::kInteger &&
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

      HighsInt numCancel = 0;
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

    if (model->integrality_[sparsestCol] != HighsVarType::kInteger ||
        (model->col_upper_[sparsestCol] - model->col_lower_[sparsestCol]) <
            1.5) {
      // now check for rows which do not contain the sparsest column but all
      // other columns by scanning the second sparsest column
      for (const HighsSliceNonzero& colNz :
           getColumnVector(secondSparsestCol)) {
        HighsInt candRow = colNz.index();
        if (candRow == eqrow) continue;

        if (rowsizeInteger[eqrow] == 0 && rowsizeInteger[candRow] != 0)
          continue;

        HighsInt sparsestColPos = findNonzero(candRow, sparsestCol);

        // if the row has a nonzero for the sparsest column we have already
        // checked it
        if (sparsestColPos != -1) continue;

        possibleScales.clear();
        bool skip = false;
        for (const HighsSliceNonzero& nonzero : getStoredRow()) {
          double candRowVal;
          if (nonzero.index() == secondSparsestCol) {
            candRowVal = colNz.value();
          } else {
            HighsInt nzPos = findNonzero(candRow, nonzero.index());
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

        HighsInt numCancel = 0;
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
      HighsInt row = sparsifyRow.index;
      double scale = sparsifyRow.value;

      if (model->row_lower_[row] != -kHighsInf)
        model->row_lower_[row] += scale * rhs;

      if (model->row_upper_[row] != kHighsInf)
        model->row_upper_[row] += scale * rhs;

      for (HighsInt pos : rowpositions)
        addToMatrix(row, Acol[pos], scale * Avalue[pos]);

      reinsertEquation(row);
    }

    PRESOLVER_CHECKED_CALL(checkLimits(postsolve_stack));
    PRESOLVER_CHECKED_CALL(removeRowSingletons(postsolve_stack));
    PRESOLVER_CHECKED_CALL(removeDoubletonEquations(postsolve_stack));
  }

  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleSparsify);

  return Result::kOk;
}

bool Presolver::zeroRowActivityFeasible() const {
  // Check that zero row activity is feasible - called when reduced model
  // has no columns to assess whether the HighsModelStatus returned is
  // kOptimal or kInfeasible (as was required for 2326)
  for (HighsInt iRow = 0; iRow < model->num_row_; iRow++)
    if (model->row_lower_[iRow] > primal_feastol ||
        model->row_upper_[iRow] < -primal_feastol)
      return false;
  return true;
}

HighsInt Presolver::debugGetCheckCol() const {
  const std::string check_col_name = "";  // c37";
  HighsInt check_col = -1;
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

HighsInt Presolver::debugGetCheckRow() const {
  const std::string check_row_name = "";  //"row_ekk_119";
  HighsInt check_row = -1;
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

bool Presolver::capacityGuard() const {
  return mipsolver != nullptr && !mipsolver->submip &&
         mipsolver->orig_model_ != nullptr &&
         !mipsolver->orig_model_->bilevel_.sd_capbound.links.empty();
}

bool Presolver::capacityGuardKeepsCol(
    const PostsolveStack& postsolve_stack, HighsInt col) const {
  if (!capacityGuard()) return false;
  const HighsInt orig = postsolve_stack.getOrigColIndex(col);
  const HighsInt firstDual =
      mipsolver->orig_model_->bilevel_.sd_capbound.orig_first_dual_col;
  // Only an untransformed PRIMAL column (leader or follower primal) may be
  // fixed by an objective argument: fixing it restricts primal columns only
  // (docs/sd_capacity_bound.md, class (P)).  A dual-block column (which
  // includes every link's h and u), a transformed column (shifted, scaled
  // or a merge of parallel columns, possibly of both blocks) and any column
  // when the block boundary is unknown are kept.
  return firstDual < 0 || orig < 0 || orig >= firstDual ||
         postsolve_stack.origColTransformed(orig);
}

void Presolver::buildColPairIndex() {
  // Counting sort of the pair positions by member column: each list is
  // walked in order, so every column's positions come out ascending.  A pair
  // whose two members are the same column is listed once.
  const HighsInt numCol = model->num_col_;
  const auto& pairs = model->bilevel_.pairs;
  const auto& rowPairs = model->bilevel_.row_pairs;
  auto inRange = [&](HighsInt c) { return c >= 0 && c < numCol; };
  colPairStart.assign(numCol + 1, 0);
  for (const auto& pr : pairs) {
    if (inRange(pr.first)) ++colPairStart[pr.first + 1];
    if (pr.second != pr.first && inRange(pr.second))
      ++colPairStart[pr.second + 1];
  }
  for (HighsInt c = 0; c < numCol; ++c) colPairStart[c + 1] += colPairStart[c];
  colPairIndex.resize(colPairStart[numCol]);
  std::vector<HighsInt> next(colPairStart.begin(), colPairStart.end() - 1);
  for (HighsInt k = 0; k < (HighsInt)pairs.size(); ++k) {
    const auto& pr = pairs[k];
    if (inRange(pr.first)) colPairIndex[next[pr.first]++] = k;
    if (pr.second != pr.first && inRange(pr.second))
      colPairIndex[next[pr.second]++] = k;
  }
  colRowPairCount.assign(numCol, 0);
  for (const auto& pr : rowPairs)
    if (inRange(pr.second)) ++colRowPairCount[pr.second];
  colPairIndexValid = true;
}

Presolver::Result Presolver::checkLoopTimeLimit(size_t iteration,
                                                size_t interval,
                                                const char* loop) {
  assert(interval > 0 && (interval & (interval - 1)) == 0);
  if ((iteration & (interval - 1)) != 0) return Result::kOk;
  if (checkTimeLimit() == Result::kOk) return Result::kOk;
  highsLogDev(options->log_options, HighsLogType::kInfo,
              "Presolve stopped at the time limit in %s\n", loop);
  return Result::kStopped;
}

}  // namespace presolve
