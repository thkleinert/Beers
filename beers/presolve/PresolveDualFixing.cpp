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
// Members of Presolver: dual fixing of a column by its locks, and the
// columns that complementarity exempts from the dual-reduction ban.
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

void Presolver::computeLocks(
    HighsInt col, bool considerObjective,
    std::function<bool(HighsInt, bool, bool)> lockCallback) const {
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

Presolver::Result Presolver::dualFixing(PostsolveStack& postsolve_stack,
                                        HighsInt col) {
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
  // decoupled from the follower.  Substitution, the single-equation
  // extension and bound strengthening stay banned under complementarity.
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
    HighsInt col;
    double val;
    HighsInt mark;
  };

  // lambda for variable substitution
  auto substituteCol = [&](HighsInt col, HighsInt row, HighsInt direction,
                           double colBound, double otherColBound) {
    // the loop below only substitutes by a binary column of the row
    if (rowsizeInteger[row] == 0) return Result::kOk;

    // check lhs and rhs for finiteness
    bool lhsFinite = model->row_lower_[row] != -kHighsInf;
    bool rhsFinite = model->row_upper_[row] != kHighsInf;

    // use storeRow and getStoredRow since getRowVector's rowroot[row] would be
    // overwritten by subsequent findNonZero calls, which would produce
    // undefined behavior
    storeRow(row);
    for (const auto& rowNz : getStoredRow()) {
      // skip column index that was passed to this lambda
      if (rowNz.index() == col) continue;

      // only consider non-fixed binary variables
      if (model->integrality_[rowNz.index()] != HighsVarType::kInteger ||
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
            PostsolveStack::RowType::kEq, HighsEmptySlice());
        markColDeleted(col);
        substitute(col, rowNz.index(), offset, scale);
        PRESOLVER_CHECKED_CALL(checkLimits(postsolve_stack));
        break;
      }
    }
    return Result::kOk;
  };

  // lambda that checks column for single equation handling
  auto checkColumn = [&](HighsInt col, HighsInt colDirection, HighsInt row) {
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
      HighsInt rowDirection =
          model->row_lower_[colNz.index()] == -kHighsInf &&
                  model->row_upper_[colNz.index()] != kHighsInf
              ? 1
              : -1;
      // coefficient must have the correct sign
      if (colDirection * rowDirection * colNz.value() < 0) return false;
    }
    return true;
  };

  // lambda that computes activities for single equation handling
  auto computeActivity = [&](HighsInt col, double val, HighsCDouble& activity,
                             bool& activityFinite, HighsInt direction) {
    // direction =  1 -> update upper bound on activity (supremum)
    // direction = -1 -> update lower bound on activity (infimum)
    double bound =
        direction * val > 0 ? model->col_upper_[col] : model->col_lower_[col];
    activityFinite = activityFinite && std::abs(bound) != kHighsInf;
    if (activityFinite) activity += static_cast<HighsCDouble>(val) * bound;
  };

  // lambda for fixing variables
  auto fixCols = [&](const std::vector<equationNonZero>& equationRowVector,
                     HighsInt direction) {
    for (const auto& rowNz : equationRowVector) {
      if (direction * rowNz.mark >= 0) continue;
      if (direction * rowNz.val > 0)
        PRESOLVER_CHECKED_CALL(fixColToUpper(postsolve_stack, rowNz.col));
      else
        PRESOLVER_CHECKED_CALL(fixColToLower(postsolve_stack, rowNz.col));
    }
    return Result::kOk;
  };

  // lambda for handling single equations
  auto handleSingleEquation = [&](HighsInt row) {
    assert(isEquation(row));
    std::vector<equationNonZero> equationRowVector;
    equationRowVector.reserve(rowsize[row]);
    HighsInt numSPlus = 0;
    HighsInt numSMinus = 0;
    for (const auto& rowNz : getRowVector(row)) {
      // flip column direction if coefficient is negative
      // (equivalent to negating the column's coefficients)
      HighsInt colDirection = std::copysign(HighsInt{1}, rowNz.value());
      HighsInt mark = 0;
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
    HighsCDouble activityTPlus = 0.0;
    HighsCDouble activityTMinus = 0.0;
    HighsCDouble activitySCPlus = 0.0;
    HighsCDouble activitySCMinus = 0.0;
    bool activityTPlusFinite = true;
    bool activityTMinusFinite = true;
    bool activitySCPlusFinite = true;
    bool activitySCMinusFinite = true;
    for (const auto& rowNz : equationRowVector) {
      if (rowNz.mark <= 0 ||
          model->integrality_[rowNz.col] != HighsVarType::kContinuous)
        // T_+
        computeActivity(rowNz.col, rowNz.val, activityTPlus,
                        activityTPlusFinite, HighsInt{1});
      else
        // S^C_+
        computeActivity(rowNz.col, rowNz.val, activitySCPlus,
                        activitySCPlusFinite, HighsInt{-1});
      if (rowNz.mark >= 0 ||
          model->integrality_[rowNz.col] != HighsVarType::kContinuous)
        // T_-
        computeActivity(rowNz.col, rowNz.val, activityTMinus,
                        activityTMinusFinite, HighsInt{-1});
      else
        // S^C_-
        computeActivity(rowNz.col, rowNz.val, activitySCMinus,
                        activitySCMinusFinite, HighsInt{1});
      // break if activities are not finite
      if ((numSMinus == 0 || !activityTPlusFinite || !activitySCPlusFinite) &&
          (numSPlus == 0 || !activityTMinusFinite || !activitySCMinusFinite))
        break;
    }
    // Fix variables.  The other columns of the equation have to take up the
    // distance of the activity from the side.
    if (numSMinus > 0 && activityTPlusFinite && activitySCPlusFinite &&
        activityTPlus + activitySCPlus <=
            model->row_lower_[row] + primal_feastol &&
        isRowSlackNegligible(
            row, static_cast<double>(activityTPlus + activitySCPlus -
                                     model->row_lower_[row])))
      // fix all variables in S_-
      PRESOLVER_CHECKED_CALL(fixCols(equationRowVector, HighsInt{1}));
    else if (numSPlus > 0 && activityTMinusFinite && activitySCMinusFinite &&
             activityTMinus + activitySCMinus >=
                 model->row_lower_[row] - primal_feastol &&
             isRowSlackNegligible(
                 row, static_cast<double>(model->row_lower_[row] -
                                          activityTMinus - activitySCMinus)))
      // fix all variables in S_+
      PRESOLVER_CHECKED_CALL(fixCols(equationRowVector, HighsInt{-1}));
    return Result::kOk;
  };

  // lambda for computing tighter bounds
  auto hasTighterBound = [&](HighsInt col, HighsInt direction,
                             double currentBound, double& newBound) {
    // return if objective coefficient has wrong sign
    if (direction * model->col_cost_[col] < 0) return false;

    // do not accept huge bounds
    double hugeBound = primal_feastol / kHighsTiny;

    // compute worst-case bounds (direction = 1: lower bound,
    // direction = -1: upper bound)
    newBound = direction > 0 ? computeWorstCaseLowerBound(col)
                             : -computeWorstCaseUpperBound(col);

    // return if bound is too large
    if (newBound != -kHighsInf &&
        (newBound >= direction * currentBound - primal_feastol ||
         std::abs(newBound) > hugeBound))
      return false;

    // flip sign
    newBound *= direction;
    return true;
  };

  // lambda callback for lock computation
  HighsInt numDownLocks = 0;
  HighsInt numUpLocks = 0;
  HighsInt downLockRow = -1;
  HighsInt upLockRow = -1;
  auto lockCallback = [&](HighsInt row, bool hasDownLock, bool hasUpLock) {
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

  // If there are no up (down) locks, the variable must/can be fixed at its
  // upper (lower) bound; then cost <= 0 (>= 0).
  if (numDownLocks == 0 || numUpLocks == 0) {
    const double target = numDownLocks == 0 ? model->col_lower_[col]
                                            : model->col_upper_[col];
    if (std::abs(target) == kHighsInf) {
      // With |cost| > dual_feasibility_tolerance the fixing is forced and
      // identifies unboundedness.  With |cost| at most that, the variable
      // is dual feasible at any value, so it is fixed only at a finite
      // bound.  Under complementarity only a fix at a finite bound is
      // exempt: the unbounded case stays banned -- fixing at +-inf here
      // reported neos-2746589-doon_0_100 (optimum 1985.75) "Primal
      // infeasible or unbounded".
      if (lockFixOnly ||
          std::abs(model->col_cost_[col]) <= options->dual_feasibility_tolerance)
        return Result::kOk;
    }
    if (lockFixOnly) ++complTiming.dualFixExemptFixes;
    if (numDownLocks == 0)
      PRESOLVER_CHECKED_CALL(fixColToLower(postsolve_stack, col));
    else
      PRESOLVER_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
  } else if (!lockFixOnly) {
    bool hasSingleDownLock = numDownLocks == 1 && downLockRow != -1;
    bool hasSingleUpLock = numUpLocks == 1 && upLockRow != -1;
    if (hasSingleDownLock || hasSingleUpLock) {
      HighsInt equationRow =
          hasSingleDownLock && isEquation(downLockRow)
              ? downLockRow
              : (hasSingleUpLock && isEquation(upLockRow) ? upLockRow : -1);
      if (equationRow != -1 && !singleEquationChecked[equationRow]) {
        // see section 6.1 "Extension of dual fixing for single equations",
        // Achterberg et al., Presolve Reductions in Mixed Integer
        // Programming, INFORMS Journal on Computing 32(2):473-506.
        PRESOLVER_CHECKED_CALL(handleSingleEquation(equationRow));
        singleEquationChecked[equationRow] = true;
        if (colDeleted[col]) return Result::kOk;
      } else if (mipsolver != nullptr && model->col_lower_[col] != -kHighsInf &&
                 model->col_upper_[col] != kHighsInf) {
        // try substitution
        if (hasSingleDownLock) {
          PRESOLVER_CHECKED_CALL(substituteCol(col, downLockRow, HighsInt{1},
                                               model->col_upper_[col],
                                               model->col_lower_[col]));
          if (colDeleted[col]) return Result::kOk;
        }
        if (hasSingleUpLock) {
          PRESOLVER_CHECKED_CALL(substituteCol(col, upLockRow, HighsInt{-1},
                                               model->col_lower_[col],
                                               model->col_upper_[col]));
          if (colDeleted[col]) return Result::kOk;
        }
      }
    }
    // try to strengthen bounds
    double newBound = 0.0;
    if (hasTighterBound(col, HighsInt{1}, model->col_upper_[col], newBound)) {
      // do not make bounds inconsistent
      newBound = std::max(newBound, model->col_lower_[col]);
      // update upper bound
      if (newBound < model->col_upper_[col] - primal_feastol) {
        if (newBound == model->col_lower_[col])
          PRESOLVER_CHECKED_CALL(fixColToLower(postsolve_stack, col));
        else if (model->integrality_[col] != HighsVarType::kContinuous)
          PRESOLVER_CHECKED_CALL(changeColUpper(col, newBound));
      }
    } else if (hasTighterBound(col, HighsInt{-1}, model->col_lower_[col],
                               newBound)) {
      // do not make bounds inconsistent
      newBound = std::min(newBound, model->col_upper_[col]);
      if (newBound > model->col_lower_[col] + primal_feastol) {
        // update lower bound
        if (newBound == model->col_upper_[col])
          PRESOLVER_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
        else if (model->integrality_[col] != HighsVarType::kContinuous)
          PRESOLVER_CHECKED_CALL(changeColLower(col, newBound));
      }
    }
  }
  return Result::kOk;
}

// The dualFixing exemption under complementarity (see there): a column that
// is no pair member and appears in no pair row.
bool Presolver::complDualFixExempt(HighsInt col) const {
  if (!options->bilevel_presolve_compl_dual_fixing || isComplMember(col))
    return false;
  for (HighsInt pos = colhead[col]; pos != -1; pos = Anext[pos])
    if (isComplRow(Arow[pos])) return false;
  return true;
}

}  // namespace presolve
