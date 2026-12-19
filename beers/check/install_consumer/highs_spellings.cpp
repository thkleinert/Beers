// A program against the installed package that includes the solver object,
// its model type and options by upstream HiGHS's spellings and presolve by
// its Beers path, and constructs a solver object (ctest
// beers_install_consumer).
// Available under the MIT License; see LICENSE.

#include "Highs.h"
#include "beers/presolve/HPresolve.h"
#include "lp_data/HighsLp.h"
#include "lp_data/HighsOptions.h"

int main() {
  Highs highs;
  HighsLp lp;
  HighsOptions options;
  presolve::HPresolve presolve;
  (void)options;
  (void)presolve;
  return highs.getNumCol() == lp.num_col_ ? 0 : 1;
}
