/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "beers/bnb/PairModelView.h"

#include <cmath>

#include "beers/presolve/HighsPostsolveStack.h"

namespace beers {
namespace mip {

double PairModelView::presolvedRowScale(HighsInt row) const {
  if (orig_row_scale->empty() || row < 0 ||
      row >= postsolve->getNumRowIndex())
    return 1.0;
  const HighsInt orow = postsolve->getOrigRowIndex(row);
  if (orow < 0 || orow >= (HighsInt)orig_row_scale->size()) return 1.0;
  return std::fabs((*orig_row_scale)[orow]);
}

}  // namespace mip
}  // namespace beers
