// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Upstream HiGHS's large-int-bounds model: a plain MIP whose general integer
// columns have bounds up to 4.41e18, with the minimum 9.
//
// Row and cut activities are kept incrementally with the bound-change deltas
// formed in double-double precision, and a full recomputation forms each
// contribution (coefficient times bound) in double-double precision as well
// (upstream HiGHS #3184).  Rounded to double, a contribution is off by
// hundreds of units on these bounds, the error stays in the activity after
// the bound is tightened, and cut-pool propagation declares nodes infeasible
// that hold the optimum: Optimal with 1499 (default simplex) or 2903
// (built-in simplex) instead of 9.
//
// With presolve off (argument "off") a cut built on a transformed row
// complements a column at a bound of about 1.06e10; its right-hand side is
// then about 9.2e9, and rounding it to double between the bound substitution
// and its reversal leaves an error of up to 9.5e-7 in the cut's final
// right-hand side, which cuts off the optimum: Optimal with 16 or 12 instead
// of 9 (issue #233).  The right-hand side is therefore kept in double-double
// from the substitution to its reversal.  usage: beers-test-large-int-bounds
// [on|off] (presolve, default on).
#include <cmath>
#include <cstdio>
#include <string>

#include "beers/lp_data/Highs.h"
#include "TestUtil.hpp"

int main(int argc, char** argv) {
  const std::string presolve = argc > 1 ? argv[1] : "on";
  const double optimum = 9;
  for (const char* simplex : {"highs", "beers-lp"}) {
    for (HighsInt seed : {0, 1, 2, 3}) {
      Highs highs;
      highs.setOptionValue("output_flag", false);
      if (highs.readModel(BEERS_LARGE_INT_BOUNDS_LP) != HighsStatus::kOk) {
        beers_test::check(false, "read large-int-bounds");
        return 1;
      }
      highs.setOptionValue("mip_rel_gap", 0.0);
      highs.setOptionValue("mip_abs_gap", 0.0);
      highs.setOptionValue("random_seed", seed);
      highs.setOptionValue("presolve", presolve);
      highs.setOptionValue("bilevel_simplex_solver", std::string(simplex));
      highs.run();
      const double obj = highs.getInfo().objective_function_value;
      std::printf("large-int-bounds presolve %s, %s seed %d: %s, objective "
                  "%.10g\n",
                  presolve.c_str(), simplex, int(seed),
                  highs.modelStatusToString(highs.getModelStatus()).c_str(),
                  obj);
      beers_test::check(
          highs.getModelStatus() == HighsModelStatus::kOptimal &&
              std::fabs(obj - optimum) <= 1e-6,
          std::string("large-int-bounds reaches the optimum with presolve ") +
              presolve + ", " + simplex + " seed " + std::to_string(seed));
      highs.resetGlobalScheduler(true);
    }
  }
  return beers_test::failures ? 1 : 0;
}
