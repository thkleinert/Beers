/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/BeersModKSeparator.cpp
 */

#include "mip/BeersModkSeparator.h"

#include <unordered_set>

#include "../extern/pdqsort/pdqsort.h"
#include "mip/BeersCutGeneration.h"
#include "mip/BeersGFkSolve.h"
#include "mip/BeersLpAggregator.h"
#include "mip/BeersLpRelaxation.h"
#include "mip/BeersMipSolverData.h"
#include "mip/BeersTransformedLp.h"
#include "util/BeersHash.h"
#include "util/BeersIntegers.h"

template <BeersInt k, typename FoundModKCut>
static bool separateModKCuts(const std::vector<int64_t>& intSystemValue,
                             const std::vector<BeersInt>& intSystemIndex,
                             const std::vector<BeersInt>& intSystemStart,
                             const BeersCutPool& cutpool, BeersInt numCol,
                             FoundModKCut&& foundModKCut) {
  BeersGFkSolve GFkSolve;

  BeersInt numCuts = cutpool.getNumCuts();

  GFkSolve.fromCSC<k>(intSystemValue, intSystemIndex, intSystemStart,
                      numCol + 1);
  GFkSolve.setRhs<k>(numCol, 1);
  GFkSolve.solve<k>(foundModKCut);

  return cutpool.getNumCuts() != numCuts;
}

void BeersModkSeparator::separateLpSolution(BeersLpRelaxation& lpRelaxation,
                                            BeersLpAggregator& lpAggregator,
                                            BeersTransformedLp& transLp,
                                            BeersCutPool& cutpool) {
  const BeersMipSolver& mipsolver = lpRelaxation.getMipSolver();
  const BeersLpRelaxation::ModelView lp = lpRelaxation.getModelView();
  const BeersLpRelaxation::MatrixView a = lpRelaxation.getMatrixView();

  std::vector<uint8_t> skipRow(lp.num_row);

  // mark all rows that have continuous variables with a nonzero solution value
  // in the transformed LP to be skipped
  for (BeersInt col : mipsolver.mipdata_->continuous_cols) {
    if (transLp.boundDistance(col) == 0) continue;

    const BeersInt start = a.start[col];
    const BeersInt end = a.start[col + 1];

    for (BeersInt i = start; i != end; ++i)
      skipRow[a.index[i]] = true;
  }

  BeersCutGeneration cutGen(lpRelaxation, cutpool);

  std::vector<std::pair<BeersInt, double>> integralScales;
  std::vector<int64_t> intSystemValue;
  std::vector<BeersInt> intSystemIndex;
  std::vector<BeersInt> intSystemStart;

  intSystemValue.reserve((size_t)lpRelaxation.numNonzeros() + lp.num_row);
  intSystemIndex.reserve(intSystemValue.size());
  intSystemStart.reserve(lp.num_row + 1);
  intSystemStart.push_back(0);

  std::vector<BeersInt> inds;
  std::vector<double> vals;
  std::vector<double> scaleVals;

  inds.reserve(lp.num_col);
  vals.reserve(lp.num_col);
  scaleVals.reserve(lp.num_col);

  std::vector<double> upper;
  std::vector<double> solval;
  double rhs;

  const BeersLpRelaxation::Solution lpSolution = lpRelaxation.getSolution();
  BeersInt numNonzeroRhs = 0;
  BeersInt maxIntRowLen = 1000 + 0.1 * lp.num_col;

  for (BeersInt row = 0; row != lp.num_row; ++row) {
    if (skipRow[row]) continue;

    bool leqRow;

    if (lp.row_upper[row] - lpSolution.row_value[row] <=
        mipsolver.mipdata_->feastol)
      leqRow = true;
    else if (lpSolution.row_value[row] - lp.row_lower[row] <=
             mipsolver.mipdata_->feastol)
      leqRow = false;
    else
      continue;

    BeersInt rowlen;
    const BeersInt* rowinds;
    const double* rowvals;

    lpRelaxation.getRow(row, rowlen, rowinds, rowvals);

    if (leqRow) {
      rhs = lp.row_upper[row];
      inds.assign(rowinds, rowinds + rowlen);
      vals.assign(rowvals, rowvals + rowlen);
    } else {
      assert(lpSolution.row_value[row] - lp.row_lower[row] <=
             mipsolver.mipdata_->feastol);

      rhs = -lp.row_lower[row];
      inds.assign(rowinds, rowinds + rowlen);
      vals.resize(rowlen);
      std::transform(rowvals, rowvals + rowlen, vals.begin(),
                     [](double x) { return -x; });
    }

    bool integralPositive = false;
    if (!transLp.transform(vals, upper, solval, inds, rhs, integralPositive,
                           true))
      continue;

    rowlen = inds.size();
    if (rowlen > maxIntRowLen) {
      BeersInt intRowLen = 0;
      for (BeersInt i = 0; i < rowlen; ++i) {
        if (solval[i] <= mipsolver.mipdata_->feastol) continue;
        if (mipsolver.isColContinuous(inds[i])) continue;
        ++intRowLen;
      }

      // skip row if either too long or 0 = 0 row
      if (intRowLen > maxIntRowLen ||
          (intRowLen == 0 && fabs(rhs) <= mipsolver.mipdata_->epsilon))
        continue;
    }

    double intscale;
    int64_t intrhs;

    if (!lpRelaxation.isRowIntegral(row)) {
      scaleVals.clear();
      for (BeersInt i = 0; i != rowlen; ++i) {
        if (mipsolver.isColContinuous(inds[i])) continue;
        if (solval[i] > mipsolver.mipdata_->feastol) {
          scaleVals.push_back(vals[i]);
        }
      }

      if (fabs(rhs) > mipsolver.mipdata_->epsilon) scaleVals.push_back(-rhs);
      if (scaleVals.empty()) continue;

      intscale = BeersIntegers::integralScale(
          scaleVals, mipsolver.mipdata_->feastol, mipsolver.mipdata_->epsilon);
      if (intscale == 0.0 || intscale > 1e6) continue;

      intrhs = BeersIntegers::nearestInteger(intscale * rhs);

      for (BeersInt i = 0; i != rowlen; ++i) {
        if (mipsolver.isColContinuous(inds[i])) continue;
        if (solval[i] > mipsolver.mipdata_->feastol) {
          intSystemIndex.push_back(inds[i]);
          intSystemValue.push_back(
              BeersIntegers::nearestInteger(intscale * vals[i]));
        }
      }
    } else {
      intscale = 1.0;
      intrhs = BeersIntegers::nearestInteger(rhs);

      for (BeersInt i = 0; i != rowlen; ++i) {
        if (solval[i] > mipsolver.mipdata_->feastol) {
          intSystemIndex.push_back(inds[i]);
          intSystemValue.push_back(BeersIntegers::nearestInteger(vals[i]));
        }
      }
    }

    numNonzeroRhs += (intrhs != 0);

    intSystemIndex.push_back(lp.num_col);
    intSystemValue.push_back(intrhs);
    intSystemStart.push_back(intSystemValue.size());
    integralScales.emplace_back(row, intscale);
  }

  if (integralScales.empty() || numNonzeroRhs == 0) return;

  std::vector<BeersInt> tmpinds;
  std::vector<double> tmpvals;

  BeersHashTable<std::vector<BeersGFkSolve::SolutionEntry>> usedWeights;
  // std::unordered_set<std::vector<BeersGFkSolve::SolutionEntry>,
  //                   BeersVectorHasher, BeersVectorEqual>
  //    usedWeights;
  BeersInt k;
  auto foundCut = [&](std::vector<BeersGFkSolve::SolutionEntry>& weights,
                      int rhsIndex) {
    // cuts which come from a single row can already be found with the
    // aggregation heuristic
    if (weights.empty()) return;

    pdqsort(weights.begin(), weights.end());
    if (!usedWeights.insert(weights)) return;

    assert(lpAggregator.isEmpty());
    for (const auto& w : weights) {
      double weight = integralScales[w.index].second *
                      (double((w.weight * (k - 1)) % k) / k);
      BeersInt row = integralScales[w.index].first;
      lpAggregator.addRow(row, weight);
    }

    lpAggregator.getCurrentAggregation(inds, vals, false);

    rhs = 0.0;
    cutGen.generateCut(transLp, inds, vals, rhs, true);

    if (k != 2) {
      lpAggregator.clear();
      for (const auto& w : weights) {
        double weight = integralScales[w.index].second * (double(w.weight) / k);
        BeersInt row = integralScales[w.index].first;
        lpAggregator.addRow(row, weight);
      }
    }

    lpAggregator.getCurrentAggregation(inds, vals, true);

    rhs = 0.0;
    cutGen.generateCut(transLp, inds, vals, rhs, true);

    lpAggregator.clear();
  };

  k = 2;
  if (separateModKCuts<2>(intSystemValue, intSystemIndex, intSystemStart,
                          cutpool, lp.num_col, foundCut))
    return;

  usedWeights.clear();
  k = 3;
  if (separateModKCuts<3>(intSystemValue, intSystemIndex, intSystemStart,
                          cutpool, lp.num_col, foundCut))
    return;

  usedWeights.clear();
  k = 5;
  if (separateModKCuts<5>(intSystemValue, intSystemIndex, intSystemStart,
                          cutpool, lp.num_col, foundCut))
    return;

  usedWeights.clear();
  k = 7;
  if (separateModKCuts<7>(intSystemValue, intSystemIndex, intSystemStart,
                          cutpool, lp.num_col, foundCut))
    return;
}
