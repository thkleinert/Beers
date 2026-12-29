// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT
//
// Portions derived from HiGHS 1.15.1 highs/presolve/HPresolve.cpp; modified for Beers.
// HiGHS: Copyright (c) 2026 HiGHS. Available under the MIT License;
// see third_party/highs/LICENSE.txt.
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of Presolver: the linked row-wise and column-wise storage of the
// matrix (link, unlink, the row and column slices, the stored row), its
// construction from and conversion to CSC and CSR form, and the elementary
// edits of the model (transforming a column, scaling a row, substituting a
// column by another, fixing and removing columns and rows).
// The driver of presolve is in beers/presolve/Presolver.cpp.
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
#include "beers/presolve/PresolverInternal.h"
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

namespace presolve {

void Presolver::link(HighsInt pos) {
  ++matrix_edits_;
  if (complTimingEnabled) ++complTiming.nLink;
  complState_.redundancy.touchRow(Arow[pos]);
  complState_.redundancy.touchCol(Acol[pos]);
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

  impliedRowBounds.add(Arow[pos], Acol[pos], Avalue[pos]);
  impliedDualRowBounds.add(Acol[pos], Arow[pos], Avalue[pos]);
  ++rowsize[Arow[pos]];
  if (model->integrality_[Acol[pos]] == HighsVarType::kInteger)
    ++rowsizeInteger[Arow[pos]];
  else if (model->integrality_[Acol[pos]] == HighsVarType::kImplicitInteger)
    ++rowsizeImplInt[Arow[pos]];
}

void Presolver::unlink(HighsInt pos) {
  ++matrix_edits_;
  if (complTimingEnabled) ++complTiming.nUnlink;
  complState_.redundancy.touchRow(Arow[pos]);
  complState_.redundancy.touchCol(Acol[pos]);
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

    impliedDualRowBounds.remove(Acol[pos], Arow[pos], Avalue[pos]);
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

double Presolver::getMaxAbsRowVal(HighsInt row) const {
  double maxVal = 0.0;

  for (const auto& nz : getRowVector(row))
    maxVal = std::max(std::abs(nz.value()), maxVal);

  return maxVal;
}

double Presolver::getEntry(HighsInt row, HighsInt col) const {
  // the search of findNonzero without its reordering of the row's tree
  HighsInt pos = rowroot[row];
  while (pos != -1 && Acol[pos] != col)
    pos = col < Acol[pos] ? ARleft[pos] : ARright[pos];
  return pos == -1 ? 0.0 : Avalue[pos];
}

bool Presolver::isRowSlackNegligible(HighsInt row, double slack) const {
  if (!(slack > 0.0)) return true;
  for (const HighsSliceNonzero& nz : getRowVector(row)) {
    const HighsInt col = nz.index();
    const double distance = slack / std::abs(nz.value());
    const bool fixed = model->col_lower_[col] == model->col_upper_[col];
    if (distance > primal_feastol ||
        (!fixed && !isMoveWithinTolerance(col, distance)))
      return false;
  }
  return true;
}

HighsInt Presolver::findNonzero(HighsInt row, HighsInt col) {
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

void Presolver::addToMatrix(const HighsInt row, const HighsInt col,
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

HighsTripletTreeSliceInOrder Presolver::getSortedRowVector(HighsInt row) const {
  return HighsTripletTreeSliceInOrder(Acol.data(), Avalue.data(), ARleft.data(),
                                      ARright.data(), rowroot[row]);
}

void Presolver::markRowDeleted(HighsInt row) {
  assert(!rowDeleted[row]);

  // remove equations from set of equations
  if (isEquation(row) && eqiters[row] != equations.end()) {
    equations.erase(eqiters[row]);
    eqiters[row] = equations.end();
  }

  // prevents row from being added to change vector
  complState_.redundancy.touchRow(row);
  changedRowFlag[row] = true;
  rowDeleted[row] = true;
  ++numDeletedRows;
}

void Presolver::getRowPositions(HighsInt row,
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

bool Presolver::okFromCSC(const std::vector<double>& Aval,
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
  for (HighsInt pos = 0; pos != nnz; ++pos) link(pos);

  if (equations.empty()) {
    pendingEqReinsert.clear();
    try {
      eqiters.assign(model->num_row_, equations.end());
      eqReinsertPending.assign(model->num_row_, 0);
      pendingEqKey.assign(model->num_row_, 0);
    } catch (const std::bad_alloc& e) {
      printf("Presolver::okFromCSC eqiters.assign fails with %s\n", e.what());
      return false;
    }
    for (HighsInt i = 0; i != model->num_row_; ++i) {
      // register equation
      if (isEquation(i)) eqiters[i] = equations.emplace(rowsize[i], i).first;
    }
  }
  return true;
}

bool Presolver::okFromCSR(const std::vector<double>& ARval,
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
  for (HighsInt pos = 0; pos != nnz; ++pos) link(pos);

  if (equations.empty()) {
    pendingEqReinsert.clear();
    try {
      eqiters.assign(nrow, equations.end());
      eqReinsertPending.assign(nrow, 0);
      pendingEqKey.assign(nrow, 0);
    } catch (const std::bad_alloc& e) {
      printf("Presolver::okFromCSR eqiters.assign fails with %s\n", e.what());
      return false;
    }
    for (HighsInt i = 0; i != nrow; ++i) {
      // register equation
      if (isEquation(i)) eqiters[i] = equations.emplace(rowsize[i], i).first;
    }
  }
  return true;
}

void Presolver::reinsertEquation(HighsInt row) {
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
    // pendingEqReinsert in Presolver.h.  The batching must never change the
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

Presolver::Result Presolver::transformColumn(
    PostsolveStack& postsolve_stack, HighsInt col, double scale,
    double constant) {
  // replace column x by x = scale * x' + constant
  if (mipsolver != nullptr)
    mipsolver->mipdata_->implications.columnTransformed(col, scale, constant);

  // Record template-support transforms for the merge veto: a
  // duplicate-column merge AFTER this transform is unrescuable by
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
  // implied row bounds (up to rounding, which is handled), but requires
  // adjusting the implied bounds of the column's dual constraint
  impliedDualRowBounds.scale(
      col, scale, impliedRowBounds, [&]() { return getColumnVector(col); },
      [&]() {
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
      });

  // finally, use utility methods for rounding scaled bounds of
  // integer-constrained variables and updating bounds on constraint activities
  // accordingly. this should not be done before the preceding bound updates
  // (scaling and swaps) and matrix updates. we rely on the integrality status
  // being already updated to the newly scaled column by the caller, if
  // necessary.
  if (model->integrality_[col] != HighsVarType::kContinuous)
    PRESOLVER_CHECKED_CALL(
        changeColBounds(col, model->col_lower_[col], model->col_upper_[col]));

  markChangedCol(col);
  return Result::kOk;
}

void Presolver::scaleRow(HighsInt row, double scale, bool integral) {
  storeRow(row);

  scaleStoredRow(row, scale, integral);
}

void Presolver::scaleStoredRow(HighsInt row, double scale, bool integral) {
  // A row residual in presolved units is `scale` times the original one;
  // the MIP keeps the product per original row (tolerances the
  // MIP applies in presolved units mean |1/scale| times more originally).
  if (mipsolver != nullptr && runPostsolveStack != nullptr &&
      model->bilevel_.hasComplementarityPairs())
    mipsolver->mipdata_->notePresolveRowScale(
        runPostsolveStack->getOrigRowIndex(row), scale);
  complState_.redundancy.touchRow(row);
  // the scaling does not change the contributions of the row to the implied
  // dual bounds of its columns (up to rounding, which is handled), but
  // requires adjusting the implied bounds of the row
  impliedRowBounds.scale(
      row, scale, impliedDualRowBounds, [&]() { return getStoredRow(); },
      [&]() {
        model->row_upper_[row] *= scale;
        model->row_lower_[row] *= scale;
        implRowDualLower[row] /= scale;
        implRowDualUpper[row] /= scale;
        rowDualLower[row] /= std::copysign(1.0, scale);
        rowDualUpper[row] /= std::copysign(1.0, scale);

        for (size_t j = 0; j < rowpositions.size(); ++j)
          Avalue[rowpositions[j]] *= scale;

        if (scale < 0) {
          std::swap(rowDualLower[row], rowDualUpper[row]);
          std::swap(implRowDualLower[row], implRowDualUpper[row]);
          std::swap(rowDualLowerSource[row], rowDualUpperSource[row]);
          std::swap(model->row_lower_[row], model->row_upper_[row]);
        }
      });

  if (scale < 0) {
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

  // remove tiny coefficients only after the row is completely scaled, since
  // removing a non-zero updates the activities with the scaled coefficient
  // The scales in use put no entry there: finalScale avoids it, and a scale
  // that makes the coefficients integral leaves each at 1 or more, unless it
  // was far below small_matrix_value before.
  for (size_t j = 0; j < rowpositions.size(); ++j)
    if (std::abs(Avalue[rowpositions[j]]) <= options->small_matrix_value)
      unlink(rowpositions[j]);

  // rounding the sides of a row with integral coefficients may relax them
  // within the tolerance; a relaxed side invalidates the implied column
  // bounds derived from the row (of both sides, since an implied equation
  // uses one side for both)
  if (integral) {
    bool relaxed = false;
    if (model->row_upper_[row] != kHighsInf) {
      const double rounded = std::round(model->row_upper_[row]);
      relaxed = relaxed || rounded > model->row_upper_[row];
      model->row_upper_[row] = rounded;
    }
    if (model->row_lower_[row] != -kHighsInf) {
      const double rounded = std::round(model->row_lower_[row]);
      relaxed = relaxed || rounded < model->row_lower_[row];
      model->row_lower_[row] = rounded;
    }
    if (relaxed) resetColImpliedBoundsDerivedFromRow(row);
  }
}

void Presolver::toCSC(std::vector<double>& Aval, std::vector<HighsInt>& Aindex,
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

void Presolver::substitute(HighsInt substcol, HighsInt staycol, double offset,
                           double scale) {
  // Complementarity-member columns are never chosen as the substituted column.
  assert(!isComplMember(substcol));
  // With scale 0 the substitution fixes substcol at offset: it adds no
  // coefficients of staycol (a zero entry makes the row's dynamism NaN and
  // breaks the conversion to column-wise storage) and keeps staycol's type.
  const bool fixesSubstCol = scale == 0.0;
  // Preserve explicit integrality, i.e., upgrade implied integral
  // column if it is substituting an integral column. Pair members are never
  // implied integer, so this never changes a pair member's type.
  if (!fixesSubstCol &&
      model->integrality_[substcol] == HighsVarType::kInteger &&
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
    if (model->row_lower_[colrow] != -kHighsInf)
      model->row_lower_[colrow] -= colval * offset;

    if (model->row_upper_[colrow] != kHighsInf)
      model->row_upper_[colrow] -= colval * offset;

    if (!fixesSubstCol) addToMatrix(colrow, staycol, scale * colval);
    // printf("after substitution: ");
    // debugPrintRow(colrow);

    // check if this is an equation row and it now has a different size
    reinsertEquation(colrow);
  }

  // substitute column in the objective function
  if (model->col_cost_[substcol] != 0.0) {
    model->offset_ += model->col_cost_[substcol] * offset;
    assert(std::isfinite(model->offset_));

    if (!fixesSubstCol) {
      model->col_cost_[staycol] += scale * model->col_cost_[substcol];
      complState_.redundancy.touchCol(staycol);

      if (std::abs(model->col_cost_[staycol]) <= options->small_matrix_value)
        model->col_cost_[staycol] = 0.0;
    }
    model->col_cost_[substcol] = 0.0;
  }
}

Presolver::Result Presolver::fixColToLower(PostsolveStack& postsolve_stack,
                                           HighsInt col) {
  double fixval = model->col_lower_[col];
  if (fixval == -kHighsInf) return Result::kDualInfeasible;

  // printf("fixing column %" HIGHSINT_FORMAT " to %.15g\n", col, fixval);

  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleFixedCol);
  postsolve_stack.fixedColAtLower(col, fixval, model->col_cost_[col],
                                  getColumnVector(col));
  removeFixedCol(col, fixval);
  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleFixedCol);
  return Result::kOk;
}

Presolver::Result Presolver::fixColToUpper(PostsolveStack& postsolve_stack,
                                           HighsInt col) {
  double fixval = model->col_upper_[col];
  if (fixval == kHighsInf) return Result::kDualInfeasible;

  // printf("fixing column %" HIGHSINT_FORMAT " to %.15g\n", col, fixval);

  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleFixedCol);
  postsolve_stack.fixedColAtUpper(col, fixval, model->col_cost_[col],
                                  getColumnVector(col));
  removeFixedCol(col, fixval);
  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleFixedCol);
  return Result::kOk;
}

void Presolver::fixColToZero(PostsolveStack& postsolve_stack,
                             HighsInt col) {
  const bool logging_on = analysis_.logging_on_;
  if (logging_on) analysis_.startPresolveRuleLog(kPresolveRuleFixedCol);
  postsolve_stack.fixedColAtZero(col, model->col_cost_[col],
                                 getColumnVector(col));
  removeFixedCol(col, 0.0);
  analysis_.logging_on_ = logging_on;
  if (logging_on) analysis_.stopPresolveRuleLog(kPresolveRuleFixedCol);
}

void Presolver::removeRow(HighsInt row) {
  // Record WHY a complementarity row is being deleted, while the answer is
  // still knowable.  dropResolvedComplementarityPairs cannot re-derive it: it
  // runs after a batch of reductions, by which point the row's bounds no
  // longer describe its state here.  (measurement: docs/internal/misc.md,
  // "removeRow deletion-verdict recording measurement")
  if (hasComplementarity() && isComplRow(row)) {
    if (complRowDeletedResolved.size() < static_cast<size_t>(model->num_row_))
      complRowDeletedResolved.resize(model->num_row_, 0);
    const HighsInt lam = rowComplDual[row];
    const bool dual_pinned =
        lam >= 0 && model->col_upper_[lam] <= dualZeroTolerance(lam);
    complRowDeletedResolved[row] =
        (dual_pinned || isEquation(row)) ? uint8_t{1} : uint8_t{2};
  }

  assert(row >= 0);
  assert(static_cast<size_t>(row) < rowroot.size());
  // first mark the row as logically deleted, so that it is not register as
  // singleton row upon removing its nonzeros
  markRowDeleted(row);
  storeRow(row);
  for (HighsInt rowiter : rowpositions) {
    assert(Arow[rowiter] == row);
    unlink(rowiter);
  }
}

void Presolver::removeFixedCol(HighsInt col, double fixval) {
  // remember the fix value of a complementarity member: it decides whether
  // its pair is resolved (zero) or forces the partner to zero (positive) --
  // see releaseResolvedComplementarityPairs
  if (isComplMember(col)) complColFixValue[col] = fixval;
  // mark the column as deleted first so that it is not registered as singleton
  // column upon removing its non-zeros
  markColDeleted(col);

  for (HighsInt coliter = colhead[col]; coliter != -1;) {
    HighsInt colrow = Arow[coliter];
    double colval = Avalue[coliter];
    assert(Acol[coliter] == col);

    HighsInt colpos = coliter;
    coliter = Anext[coliter];

    if (model->row_lower_[colrow] != -kHighsInf)
      model->row_lower_[colrow] -= colval * fixval;

    if (model->row_upper_[colrow] != kHighsInf)
      model->row_upper_[colrow] -= colval * fixval;

    unlink(colpos);

    reinsertEquation(colrow);
  }

  model->offset_ += model->col_cost_[col] * fixval;
  assert(std::isfinite(model->offset_));
  model->col_cost_[col] = 0;
}

void Presolver::flushEquationReinserts() {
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

}  // namespace presolve
