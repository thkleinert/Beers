/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/bnb/RootLpState.h
 * @brief The root LP's state on an LP relaxation: what solved the root LP
 * (the Root block's Relaxation row; beers/bnb/LpRelaxationRootRace.cpp), the
 * simplex work credited to the next solve, the hook the next solve calls
 * when it returns, and how the strong-duality block's basis seeded the root.
 */
#ifndef BEERS_BNB_ROOT_LP_STATE_H_
#define BEERS_BNB_ROOT_LP_STATE_H_

#include <functional>
#include <string>

#include "util/HighsInt.h"

namespace beers {
namespace mip {

struct RootLpState {
  // Rows appended to the model after the strong-duality block's first LP
  // when its basis seeds the root (-1: the root was not seeded from it;
  // HighsLpRelaxation::setRootSeedLaterRows).
  HighsInt seed_later_rows = -1;
  // What solved the root LP: the race winner, else dual simplex (or the IPM
  // mip_lp_solver asks for); method_iters < 0 means the caller's own
  // LP-iteration count is the right figure.  For an IPM winner: its IPM and
  // crossover wall time, and crossover iterations (crossover_iters < 0 when
  // the winner was a simplex).
  std::string method = "dual simplex";
  HighsInt method_iters = -1;
  double ipm_time = 0.0;
  double crossover_time = 0.0;
  HighsInt crossover_iters = -1;
  // Simplex work spent on the next solve outside lpsolver's own run: the race
  // dual's discarded iterations and the winner's crossover pivots, or the SD
  // probe's cold solve behind a vacuous-gate seed.  run() adds it to that
  // solve's iteration count once, so numlpiters / avgSolveIters -- and the
  // root-derived limits built on them (firstrootlpiters, avgrootlpiters:
  // node LP, RENS/RINS, feasibility pump, root re-solve caps) -- see the
  // cold solve's cost rather than a ~0-iteration warm finish.
  HighsInt work_credit_iters = 0;
  // Called once, right after the next simplex solve returns (before run()
  // logs anything about its status); the live Root row stops here.
  std::function<void()> done_hook;

  // What a copy of the relaxation keeps: nothing.  Only the MIP's root LP
  // reports a root method; a copy's solves are no root solves.
  static RootLpState keptByCopy(const RootLpState&) { return RootLpState(); }
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_BNB_ROOT_LP_STATE_H_
