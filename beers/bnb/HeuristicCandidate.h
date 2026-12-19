/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/bnb/HeuristicCandidate.h
 * @brief Whether a candidate handed to the solution certifier comes from a
 * Beers heuristic, and whether its rejection is reported.
 */
#ifndef BEERS_BNB_HEURISTIC_CANDIDATE_H_
#define BEERS_BNB_HEURISTIC_CANDIDATE_H_

#include "beers/util/env_flag.hpp"
#include "lp_data/HighsCallback.h"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"

namespace beers {
namespace bnb {

// The certification hook is also used by Beers' own heuristics. Their
// routine rejected candidates are diagnostics; an external user's rejection
// remains visible without verbose logging.
inline bool internalHeuristicCandidate(const BranchAndBound& solver) {
  if (!solver.callback_) return false;
  const int src = solver.callback_->data_in.user_solution_source;
  return src == kSolutionSourceBilevelCompletion ||
         src == kSolutionSourceBilevelPolish ||
         src == kSolutionSourceBilevelPadm ||
         src == kSolutionSourceBilevelVertex;
}

inline bool reportCandidate(const BranchAndBound& solver) {
  return !internalHeuristicCandidate(solver) || beers::util::beers_verbose();
}

}  // namespace bnb
}  // namespace beers

#endif  // BEERS_BNB_HEURISTIC_CANDIDATE_H_
