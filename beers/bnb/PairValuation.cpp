/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "beers/bnb/PairValuation.h"

#include <algorithm>

#include "beers/bnb/ComplementarityPairCheck.h"
#include "beers/bnb/VariableDomain.h"

namespace beers {
namespace bnb {

// Column value pushed back inside the clamp domain (none: unchanged).
static inline double clampToDomain(const VariableDomain* clampdom, HighsInt col,
                                   double v) {
  if (!clampdom || col >= (HighsInt)clampdom->col_lower_.size()) return v;
  return std::max(clampdom->col_lower_[col],
                  std::min(v, clampdom->col_upper_[col]));
}

double PairValuation::rowActivity(HighsInt row,
                                  const std::vector<double>& colvalue,
                                  const VariableDomain* clampdom) const {
  const std::vector<HighsInt>& start = rows_.start;
  const std::vector<HighsInt>& index = rows_.index;
  const std::vector<double>& coef = rows_.value;
  double activity = 0.0;
  for (HighsInt k = start[row]; k < start[row + 1]; ++k) {
    const HighsInt col = index[k];
    activity += coef[k] * clampToDomain(clampdom, col, colvalue[col]);
  }
  return activity;
}

ComplementarityPairValue PairValuation::value(
    HighsInt index, const std::vector<double>& colvalue,
    const VariableDomain* clampdom, const double* row_activity) const {
  ComplementarityPairValue value;
  const auto& pairs = model_->bilevel_.pairs;
  const auto& row_pairs = model_->bilevel_.row_pairs;
  const HighsInt numcol = static_cast<HighsInt>(colvalue.size());
  // See the header: with a clamp domain the point is first pushed back inside
  // that domain, so a value the node has already fixed cannot report a
  // violation.
  auto colVal = [&](HighsInt col) {
    return clampToDomain(clampdom, col, colvalue[col]);
  };

  if (index < (HighsInt)pairs.size()) {
    const auto& pair = pairs[index];
    value.primal_col = pair.first;
    value.dual_col = pair.second;
    if (pair.first < 0 || pair.second < 0 || pair.first >= numcol ||
        pair.second >= numcol)
      return value;
    // The primal side is the column's residual from the pair's reference
    // bound (see ComplementarityPair); bound_val == 0 with lower side
    // reproduces the historic "residual = value" exactly.  The pin the
    // primal-tight child imposes is recorded alongside, mirroring the
    // row-pair fields below.
    value.col_value = colVal(pair.first);
    value.primal =
        complPairResidual(pair.at_upper, pair.bound_val, value.col_value);
    value.col_boundval = pair.bound_val;
    value.col_boundtype =
        pair.at_upper ? HighsBoundType::kLower : HighsBoundType::kUpper;
    value.dual = colVal(pair.second);
  } else {
    const auto& pair = row_pairs[index - (HighsInt)pairs.size()];
    const HighsInt row = pair.first;
    value.is_row = true;
    value.row = row;
    value.dual_col = pair.second;
    if (row < 0 || pair.second < 0 || pair.second >= numcol ||
        row + 1 >= (HighsInt)rows_.start.size())
      return value;
    // Row activity is computed from the column solution and the row-wise
    // matrix: getSolution().row_value is NOT reliably populated in the node-LP
    // context, so reading it would silently test garbage.
    double activity = row_activity
                          ? *row_activity
                          : rowActivity(row, colvalue, clampdom);
    // Clamping the columns does NOT make an activity respect a ROW pin, so the
    // activity is clamped in its own right -- that is the step that makes a
    // row an ancestor pinned to equality report residual 0 instead of the
    // distance from a point outside the node.
    if (clampdom && row < (HighsInt)clampdom->row_lower_.size())
      activity = std::max(clampdom->row_lower_[row],
                          std::min(activity, clampdom->row_upper_[row]));
    // The residual and the branch bound stay measured against the pair's
    // stored reference bound -- the MODEL row bound on its at_upper side
    // (model_ is at rest here, so they coincide; see
    // ComplementarityRowPair): the primal-tight child must make the
    // ORIGINAL row active AT THAT BOUND.  An upper-side pair's child raises
    // row_lower to it, a lower-side pair's child lowers row_upper.
    value.row_activity = activity;
    value.primal = complPairResidual(pair.at_upper, pair.bound_val, activity);
    value.row_boundtype =
        pair.at_upper ? HighsBoundType::kLower : HighsBoundType::kUpper;
    value.row_boundval = pair.bound_val;
    value.dual = colVal(pair.second);
  }

  value.valid = true;
  value.violation = complMinViolation(value.primal, value.dual);
  return value;
}

}  // namespace bnb
}  // namespace beers
