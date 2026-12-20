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
// Members of Presolver: the extraction of variable bounds from rows.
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

}  // namespace presolve
