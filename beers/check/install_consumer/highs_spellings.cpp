// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// A program against the installed package that includes the solver object,
// its model type and options by upstream HiGHS's spellings (the forwarding
// headers: include/highs/lp_data/HighsOptions.h reaches BeersOptions) and
// presolve by its Beers path, and constructs a solver object (ctest
// beers_install_consumer).

#include "Highs.h"
#include "beers/presolve/Presolver.h"
#include "lp_data/HighsLp.h"
#include "lp_data/HighsOptions.h"

int main() {
  Highs highs;
  HighsLp lp;
  BeersOptions options;
  presolve::Presolver presolve;
  (void)options;
  (void)presolve;
  return highs.getNumCol() == lp.num_col_ ? 0 : 1;
}
