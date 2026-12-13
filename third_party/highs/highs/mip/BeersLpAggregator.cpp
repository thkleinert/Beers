/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#include "mip/BeersLpAggregator.h"

#include "mip/BeersDomain.h"
#include "mip/BeersLpRelaxation.h"
#include "util/BeersUtils.h"

BeersLpAggregator::BeersLpAggregator(const BeersLpRelaxation& lprelaxation,
                                     const BeersDomain& globaldom)
    : lprelaxation(lprelaxation), globaldom_(globaldom) {
  vectorsum.setDimension(lprelaxation.numRows() +
                         lprelaxation.numCols());
}

void BeersLpAggregator::addRow(BeersInt row, double weight) {
  BeersInt len;
  const double* vals;
  const BeersInt* inds;
  lprelaxation.getRow(row, len, inds, vals);

  for (BeersInt i = 0; i != len; ++i) vectorsum.add(inds[i], weight * vals[i]);

  vectorsum.add(lprelaxation.numCols() + row, -weight);
}

void BeersLpAggregator::getCurrentAggregation(std::vector<BeersInt>& inds,
                                              std::vector<double>& vals,
                                              bool negate) {
  const double droptol =
      lprelaxation.getMipSolver().options_mip_->small_matrix_value;
  const BeersInt numCol = lprelaxation.numCols();
  vectorsum.cleanup([&](const BeersInt col, const double val) {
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
  BeersInt len = inds.size();
  vals.resize(len);

  if (negate)
    for (BeersInt i = 0; i != len; ++i) vals[i] = -vectorsum.getValue(inds[i]);
  else
    for (BeersInt i = 0; i != len; ++i) vals[i] = vectorsum.getValue(inds[i]);
}

void BeersLpAggregator::clear() { vectorsum.clear(); }
