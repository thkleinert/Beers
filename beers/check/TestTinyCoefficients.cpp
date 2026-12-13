// Tiny coefficients on big domains in the LP aggregator (upstream HiGHS
// #3507, with the termIsZero rule of #3223).
//
// BeersLpAggregator dropped aggregated column coefficients at or below
// small_matrix_value without accounting for their contribution
// |coefficient| * bound to the aggregated row, so cuts built from the
// aggregation could be invalid.  On issue-3478.lp (tolls.lp of upstream
// issue 3478, optimum -6254.734457) the solver returned "Optimal" with
// -6016.354106 under both simplex solvers.  A term is now dropped only when
// it is negligible over the column's global domain.
#include <cmath>
#include <string>

#include "Beers.h"
#include "TestUtil.hpp"

int main() {
  const double optimum = -6254.734457;
  for (const char* simplex : {"highs", "beers-lp"}) {
    for (BeersInt seed : {0, 1, 2}) {
      Beers beers;
      beers.setOptionValue("output_flag", false);
      if (beers.readModel(BEERS_ISSUE3478_LP) != BeersStatus::kOk) {
        beers_test::check(false, "read issue-3478.lp");
        return 1;
      }
      beers.setOptionValue("random_seed", seed);
      beers.setOptionValue("mip_rel_gap", 0.0);
      beers.setOptionValue("bilevel_simplex_solver", std::string(simplex));
      beers.run();
      const double obj = beers.getInfo().objective_function_value;
      std::printf("issue-3478 %s seed %d: %s, objective %.6f\n", simplex,
                  int(seed),
                  beers.modelStatusToString(beers.getModelStatus()).c_str(),
                  obj);
      beers_test::check(
          beers.getModelStatus() == BeersModelStatus::kOptimal &&
              std::fabs(obj - optimum) <= 1e-6 * std::fabs(optimum),
          std::string("issue-3478 reaches the optimum with ") + simplex +
              " seed " + std::to_string(seed));
      beers.resetGlobalScheduler(true);
    }
  }
  return beers_test::failures ? 1 : 0;
}
