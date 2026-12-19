/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/FreeSideState.h
 * @brief The state of an LP relaxation's free-side rule
 * (HighsLpRelaxation::keepModelFreeSides, passDomainBoundsExactly,
 * changeColBounds, changeColBoundsRange; beers/mip/LpRelaxationMembers.cpp):
 * the pair role of each model column, whether the rule is off, the count of
 * columns it loosened at the last model load and the bounds buffers of the
 * column-bound edits.
 */
#ifndef BEERS_MIP_FREE_SIDE_STATE_H_
#define BEERS_MIP_FREE_SIDE_STATE_H_

#include <cstddef>
#include <cstdint>
#include <vector>

#include "util/HighsInt.h"

namespace beers {
namespace mip {

struct FreeSideState {
  // Role of each model column in the complementarity pairs, for
  // keepModelFreeSides: a pair dual (the second member of a column or row
  // pair), a pair primal (the first member of a column pair) or neither.
  // Rebuilt whenever the model's column or pair counts differ from the ones
  // it was built for.
  enum PairRole : uint8_t { kNotInPair = 0, kPairPrimal = 1, kPairDual = 2 };
  std::vector<uint8_t> pair_role;
  HighsInt pair_role_num_col = -1;
  size_t pair_role_num_pairs = 0;
  size_t pair_role_num_row_pairs = 0;
  // keepModelFreeSides is off on this relaxation (passDomainBoundsExactly)
  // until the next model load.
  bool domain_bounds_exact = false;
  // Columns whose LP bounds keepModelFreeSides left looser than the
  // domain's at the last model load.
  HighsInt num_free_side_cols = 0;
  // The bounds changeColBounds / changeColBoundsRange pass to the LP.
  std::vector<double> bound_edit_lower;
  std::vector<double> bound_edit_upper;

  // What a copy of the relaxation keeps: whether the rule is off.  The copy
  // rebuilds the pair roles on first use and counts no loosened columns
  // until its own model load.
  static FreeSideState keptByCopy(const FreeSideState& other) {
    FreeSideState kept;
    kept.domain_bounds_exact = other.domain_bounds_exact;
    return kept;
  }
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_FREE_SIDE_STATE_H_
