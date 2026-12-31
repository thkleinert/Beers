/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#include "mip/HighsLpAggregator.h"

#include "beers/bnb/VariableDomain.h"
#include "beers/bnb/LpRelaxation.h"
#include "util/HighsUtils.h"

HighsLpAggregator::HighsLpAggregator(const LpRelaxation& lprelaxation,
                                     const VariableDomain& globaldom)
    : lprelaxation(lprelaxation), globaldom_(globaldom) {
  vectorsum.setDimension(lprelaxation.numRows() +
                         lprelaxation.numCols());
}

void HighsLpAggregator::addRow(HighsInt row, double weight) {
  HighsInt len;
  const double* vals;
  const HighsInt* inds;
  lprelaxation.getRow(row, len, inds, vals);
  entries_ += len + 1;

  for (HighsInt i = 0; i != len; ++i) vectorsum.add(inds[i], weight * vals[i]);

  vectorsum.add(lprelaxation.numCols() + row, -weight);
}

void HighsLpAggregator::getCurrentAggregation(std::vector<HighsInt>& inds,
                                              std::vector<double>& vals,
                                              bool negate) {
  const double droptol =
      lprelaxation.getMipSolver().options_mip_->small_matrix_value;
  const HighsInt numCol = lprelaxation.numCols();
  vectorsum.cleanup([&](const HighsInt col, const double val) {
    // only drop values for columns and not for slack variables of rows as the
    // former are the only ones which might be subject to numerical error. The
    // values for row slack variables are exact copies of the weights used
    // (assuming that separators only add each row once). Also all the
    // separators will only allow rows that do have meaningful coefficient
    // contributions with the used weight
    return col < numCol && termIsZero(val, globaldom_.col_lower_[col],
                                      globaldom_.col_upper_[col], droptol);
  });

  inds = vectorsum.getNonzeros();
  HighsInt len = inds.size();
  vals.resize(len);
  entries_ += len;

  if (negate)
    for (HighsInt i = 0; i != len; ++i) vals[i] = -vectorsum.getValue(inds[i]);
  else
    for (HighsInt i = 0; i != len; ++i) vals[i] = vectorsum.getValue(inds[i]);
}

void HighsLpAggregator::clear() { vectorsum.clear(); }

bool HighsLpAggregator::limitReached() const {
  const BranchAndBound& mipsolver = lprelaxation.getMipSolver();
  return entries_ >= entry_limit_ ||
         mipsolver.timer_.read() >= mipsolver.options_mip_->time_limit;
}
