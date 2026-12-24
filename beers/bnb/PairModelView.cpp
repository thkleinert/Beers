// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

#include "beers/bnb/PairModelView.h"

#include <cmath>

#include "beers/presolve/PostsolveStack.h"

namespace beers {
namespace bnb {

double PairModelView::presolvedRowScale(HighsInt row) const {
  if (orig_row_scale->empty() || row < 0 ||
      row >= postsolve->getNumRowIndex())
    return 1.0;
  const HighsInt orow = postsolve->getOrigRowIndex(row);
  if (orow < 0 || orow >= (HighsInt)orig_row_scale->size()) return 1.0;
  return std::fabs((*orig_row_scale)[orow]);
}

}  // namespace bnb
}  // namespace beers
