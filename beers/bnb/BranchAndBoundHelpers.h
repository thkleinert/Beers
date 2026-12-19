/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/bnb/BranchAndBoundHelpers.h
 * @brief Free helpers of BranchAndBound: the bilevel status names,
 * the [root-timing] block of a root evaluation and the solving report's two
 * line shapes.
 */
#ifndef BEERS_BNB_BRANCH_AND_BOUND_HELPERS_H_
#define BEERS_BNB_BRANCH_AND_BOUND_HELPERS_H_

#include <string>

#include "lp_data/HighsModelUtils.h"
#include "beers/bnb/BranchAndBound.h"

namespace beers {
namespace bnb {

// A bilevel run names two statuses its own way (issue #156): the target
// stop as the solver reports it (Solver::exit_msg), and a ray as one of the
// relaxation, which does not decide the bilevel problem (the report's
// Reason row says so).  Every other status keeps HiGHS's name.
std::string bilevelStatusText(HighsModelStatus status);

// The solving report's two line shapes: a row, its label padded to lw
// columns after a two-space indent, and a continuation aligned under the
// row's value.  A label at least as long as the column ("Max sub-MIP depth"
// is exactly 17) would otherwise run into its own value.
struct ReportRows {
  const HighsLogOptions& log_options;
  int lw;
  void row(const std::string& label, const std::string& value) const;
  void cont(const std::string& value) const;
  // A value as the report prints it ("%.12g").
  static std::string num(double v);
};

// Baseline snapshot for the [root-timing] block: taken at the start of a
// root phase, deltas printed at its end (see reportRootTimingBlock).
struct RootTimingBaseline {
  double lp0, sep0, rc0, pr0, heur0, t0;
};

// --- [root-timing] block (per root evaluation) --- diagnostic, -V only.
void reportRootTimingBlock(const BranchAndBound& solver,
                           HighsInt& root_eval_index,
                           const double root_timing_presolve,
                           const double root_timing_setup,
                           const RootTimingBaseline& base);

}  // namespace bnb
}  // namespace beers

#endif  // BEERS_BNB_BRANCH_AND_BOUND_HELPERS_H_
