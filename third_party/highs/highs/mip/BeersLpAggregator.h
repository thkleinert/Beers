/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/BeersLpAggregator.h
 * @brief Class to aggregate rows of the LP
 *
 *
 */

#ifndef MIP_BEERS_LP_AGGREGATOR_H_
#define MIP_BEERS_LP_AGGREGATOR_H_

#include <cstdint>
#include <vector>

#include "util/BeersSparseVectorSum.h"

class BeersDomain;
class BeersLpRelaxation;

/// Helper class to compute single-row relaxations from the current LP
/// relaxation by substituting bounds and aggregating rows
class BeersLpAggregator {
 private:
  const BeersLpRelaxation& lprelaxation;
  // global bounds that decide whether a tiny aggregated term is negligible
  const BeersDomain& globaldom_;

  BeersSparseVectorSum vectorsum;

 public:
  BeersLpAggregator(const BeersLpRelaxation& lprelaxation,
                    const BeersDomain& globaldom);

  /// add an LP row to the aggregation using the given weight
  void addRow(BeersInt row, double weight);

  /// returns the current aggregation of LP rows. The aggregation includes slack
  /// variables so that it is always an equation with right hand side 0.
  void getCurrentAggregation(std::vector<BeersInt>& inds,
                             std::vector<double>& vals, bool negate);

  /// clear the current aggregation
  void clear();

  /// checks whether the current aggregation is empty
  bool isEmpty() { return vectorsum.nonzeroinds.empty(); }
};

#endif
