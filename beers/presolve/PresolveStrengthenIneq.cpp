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
// Members of Presolver: the strengthening of the coefficients of
// inequalities.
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

Presolver::Result Presolver::strengthenInequalities(
    PostsolveStack& postsolve_stack, HighsInt& num_strengthened) {
  ComplTimeScope complTimeScope(complTiming.strengthenT);
  std::vector<int8_t> complementation;
  std::vector<HighsCDouble> reducedcost;
  std::vector<HighsCDouble> upper;
  std::vector<HighsInt> indices;
  std::vector<HighsInt> positions;
  std::vector<HighsInt> stack;
  std::vector<double> coefs;
  std::vector<HighsInt> cover;

  num_strengthened = 0;
  // Check for timeout according to this frequency
  const HighsInt check_time_frequency = 100;

  for (HighsInt row = 0; row != model->num_row_; ++row) {
    if (rowsize[row] <= 1) continue;
    if (isRanged(row)) continue;
    // Complementarity rows must keep their slack function intact:
    // coefficient tightening preserves the feasible SET but turns strictly
    // slack points tight, corrupting the row-pair semantics "row active <=>
    // dual free".
    if (isComplRow(row)) continue;

    // do not run on very dense rows as this could get expensive
    HighsInt rowsize_limit =
        std::max(HighsInt{1000}, (model->num_col_ - numDeletedCols) / 20);
    if (rowsize[row] > rowsize_limit) continue;

    // printf("strengthening knapsack of %" HIGHSINT_FORMAT " vars\n",
    // rowsize[row]);

    HighsCDouble maxviolation;
    HighsCDouble continuouscontribution = 0.0;
    // maximum contribution of negligible terms not used in covers; a term is
    // negligible if its maximum contribution is at most primal_feastol
    HighsCDouble smallcontribution = 0.0;
    double scale;

    if (model->row_lower_[row] != -kHighsInf) {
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
      HighsInt pos = stack.back();
      stack.pop_back();

      // add non-zeros to stack
      if (ARright[pos] != -1) stack.push_back(ARright[pos]);
      if (ARleft[pos] != -1) stack.push_back(ARleft[pos]);

      // get column index
      HighsInt col = Acol[pos];

      // skip row if a column bound is not finite
      skiprow = model->col_lower_[col] == -kHighsInf ||
                model->col_upper_[col] == kHighsInf;
      if (skiprow) break;

      // compute maximum violation
      // scale =  1:  ax <=  ub --> violation =  ax - ub > 0
      // scale = -1: -ax <= -lb --> violation = -ax + lb > 0
      // this means that for scale = 1 we sum up an upper bound on constraint
      // activity, and for scale = -1 we sum up a lower bound on constraint
      // activity.
      int8_t comp;
      double weight = Avalue[pos] * scale;
      HighsCDouble ub = static_cast<HighsCDouble>(model->col_upper_[col]) -
                        static_cast<HighsCDouble>(model->col_lower_[col]);
      if (weight > 0) {
        comp = 1;
        maxviolation +=
            static_cast<HighsCDouble>(model->col_upper_[col]) * weight;
      } else {
        comp = -1;
        maxviolation +=
            static_cast<HighsCDouble>(model->col_lower_[col]) * weight;
        weight = -weight;
      }

      if (model->integrality_[col] == HighsVarType::kContinuous) {
        continuouscontribution += weight * ub;
        continue;
      }

      if (weight * ub <= primal_feastol) {
        smallcontribution += weight * ub;
        continue;
      }

      indices.push_back(static_cast<HighsInt>(reducedcost.size()));
      positions.push_back(pos);
      reducedcost.push_back(weight);
      complementation.push_back(comp);
      upper.push_back(ub);
    }

    // Check for timeout according to frequency, unless a particularly
    // dense row has just been analysed
    if ((row & check_time_frequency) == 0 || 10 * rowsize[row] > rowsize_limit)
      PRESOLVER_CHECKED_CALL(checkTimeLimit());

    if (skiprow) {
      stack.clear();
      continue;
    }

    // maxviolation <= 0 implies that the constraint is redundant:
    // scale =  1: upper bound on activity <= model->row_upper_[row]
    // scale = -1: model->row_lower_[row]  <= lower bound on activity
    if (maxviolation <= primal_feastol) {
      PRESOLVER_CHECKED_CALL(rowPresolve(postsolve_stack, row));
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
      if (++numPasses % 1000 == 0) PRESOLVER_CHECKED_CALL(checkTimeLimit());

      pdqsort(indices.begin(), indices.end(), [&](HighsInt i1, HighsInt i2) {
        return std::make_pair(reducedcost[i1], i1) >
               std::make_pair(reducedcost[i2], i2);
      });

      HighsCDouble lambda =
          maxviolation - continuouscontribution - smallcontribution;

      cover.clear();
      cover.reserve(indices.size());

      for (size_t i = indices.size(); i > 0; --i) {
        HighsInt index = indices[i - 1];
        HighsCDouble delta = upper[index] * reducedcost[index];

        if (upper[index] <= 1000.0 && reducedcost[index] > smallVal &&
            lambda - delta <= smallVal)
          cover.push_back(index);
        else
          lambda -= delta;
      }

      if (cover.empty() || lambda <= smallVal) break;
      // lambda is a difference of nearly equal sums. HighsCDouble arithmetic
      // does not renormalize, so its low part can be as large as its high
      // part, and the divisions below then return a wrong quotient: a
      // negative one rounds a member's coefficient up to zero, the step
      // removes the violation without a valid cover, and the strengthened
      // row is wrong.
      lambda.renormalize();

      HighsInt alpos = *std::min_element(
          cover.begin(), cover.end(), [&](HighsInt i1, HighsInt i2) {
            if (reducedcost[i1] <= 1e-3 || reducedcost[i2] <= 1e-3)
              return reducedcost[i1] > reducedcost[i2];
            return reducedcost[i1] < reducedcost[i2];
          });

      HighsCDouble al = reducedcost[alpos];
      coefs.resize(cover.size());
      HighsCDouble coverrhs = max(ceil(lambda / al - primal_feastol), 1.0);
      HighsCDouble slackupper = -coverrhs;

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
      HighsCDouble step = kHighsInf;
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
        HighsInt index = cover[i];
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
                         [&](HighsInt i) { return reducedcost[i] <= 0.0; }),
          indices.end());
      if (step * slackupper <= primal_feastol) {
        smallcontribution += step * slackupper;
      } else {
        indices.push_back(static_cast<HighsInt>(reducedcost.size()));
        reducedcost.push_back(step);
        upper.push_back(slackupper);
      }
    }

    double threshold = static_cast<double>(maxviolation + primal_feastol);

    indices.erase(std::remove_if(indices.begin(), indices.end(),
                                 [&](HighsInt i) {
                                   return static_cast<size_t>(i) >=
                                              positions.size() ||
                                          abs(reducedcost[i]) <= threshold;
                                 }),
                  indices.end());
    if (indices.empty()) continue;

    auto updateNonZeros = [&](HighsInt row, HighsCDouble& rhs,
                              HighsInt direction) {
      for (HighsInt i : indices) {
        assert(Arow[positions[i]] == row);
        HighsCDouble coefdelta = direction * (reducedcost[i] - maxviolation);
        HighsInt col = Acol[positions[i]];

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
      HighsCDouble lhs = model->row_lower_[row];
      updateNonZeros(row, lhs, HighsInt{-1});
      model->row_lower_[row] = static_cast<double>(lhs);
    } else {
      HighsCDouble rhs = model->row_upper_[row];
      updateNonZeros(row, rhs, HighsInt{1});
      model->row_upper_[row] = static_cast<double>(rhs);
    }

    num_strengthened += indices.size();
  }

  return Result::kOk;
}

}  // namespace presolve
