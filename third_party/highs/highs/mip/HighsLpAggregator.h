/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/HighsLpAggregator.h
 * @brief Class to aggregate rows of the LP
 *
 *
 */

#ifndef MIP_HIGHS_LP_AGGREGATOR_H_
#define MIP_HIGHS_LP_AGGREGATOR_H_

#include <cstdint>
#include <cstdint>
#include <limits>
#include <vector>

#include "util/HighsSparseVectorSum.h"

class VariableDomain;
class LpRelaxation;

/// Helper class to compute single-row relaxations from the current LP
/// relaxation by substituting bounds and aggregating rows
class HighsLpAggregator {
 private:
  const LpRelaxation& lprelaxation;
  // global bounds that decide whether a tiny aggregated term is negligible
  const VariableDomain& globaldom_;

  HighsSparseVectorSum vectorsum;
  int64_t entries_ = 0;
  int64_t scans_ = 0;
  int64_t entry_limit_ = std::numeric_limits<int64_t>::max();

 public:
  HighsLpAggregator(const LpRelaxation& lprelaxation,
                    const VariableDomain& globaldom);

  /// add an LP row to the aggregation using the given weight
  void addRow(HighsInt row, double weight);

  /// returns the current aggregation of LP rows. The aggregation includes slack
  /// variables so that it is always an equation with right hand side 0.
  void getCurrentAggregation(std::vector<HighsInt>& inds,
                             std::vector<double>& vals, bool negate);

  /// clear the current aggregation
  void clear();

  /// checks whether the current aggregation is empty
  bool isEmpty() { return vectorsum.nonzeroinds.empty(); }

  /// row entries added, aggregation entries read and entries booked so far:
  /// the deterministic measure of the separators' work
  int64_t entries() const { return entries_; }

  /// books matrix entries a separator scans outside the aggregation: 16 of
  /// them cost about as much as an entry of the aggregation, whose price
  /// includes the cut generation on rows of ordinary length
  void addScans(int64_t scans) {
    scans_ += scans;
    entries_ += scans_ / 16;
    scans_ %= 16;
  }

  /// the entries this aggregator's separators may handle in total
  void setEntryLimit(int64_t limit) { entry_limit_ = limit; }

  /// true once the entry limit or the MIP's time limit is reached: a separator
  /// tests it before each row, basis row or solution it starts, and stops
  bool limitReached() const;
};

#endif
