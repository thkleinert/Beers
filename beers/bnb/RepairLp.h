/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/bnb/RepairLp.h
 * @brief The certification repair LP of the forked MIP solver data: its
 * state, its construction and the tick budget of its warm solves.
 *
 * The repair itself is HighsMipSolverData::runCertificationRepair
 * (MipSolverDataCertify.cpp), called from transformNewIntegerFeasibleSolution.
 */
#ifndef BEERS_MIP_REPAIR_LP_H_
#define BEERS_MIP_REPAIR_LP_H_

#include <memory>
#include <vector>

#include "beers/lp_iface/BeersObjectLp.h"
#include "lp_data/HConst.h"
#include "beers/bnb/HighsMipSolver.h"

namespace beers {
namespace mip {

// One persistent certification repair LP per HighsMipSolverData, re-solved
// warm (the CLNS budget relies on it).  A cold solve presolves unless mip_root_presolve_only: HiGHS
// skips presolve whenever the LP holds a basis, so the warm re-solves of the
// persistent LP never presolve.  An unpresolved cold solve is cheaper on
// xuLarge1000-1 (0.14 vs 0.77 s) but fails supportcase12_0_100's repair
// after 101 863 iterations at -t 300, where the presolved solve certifies in
// 64 491 (2026-09-30).
// A warm repair solve may spend this many times the persistent LP's last
// optimal cold solve's ticks, and at least the floor (see
// transformNewIntegerFeasibleSolution).
const double kRepairWarmTickFactor = 2.0;
const double kRepairWarmTickFloor = 1e6;

// Held once per HighsMipSolverData (its repair_); a sub-MIP constructs its
// own at the initial values below.  No member is reset during a solve:
// restarts re-presolve model_ only and the repair LP is over orig_model_.
struct RepairLpState {
  // Simplex ticks of the certification repair LPs (lp_ and the cold solves
  // that rebuild it), so a heuristic that publishes can charge its
  // certification deterministically: complementarityLns charges the deltas
  // to its effort meter, the root lambda overlay prints them.  Cumulative;
  // written on the solving thread with the parallel lock off.
  double ticks_ = 0.0;
  // tick cap of the next certification repair LP (kHighsInf = none); set
  // around rootLambdaOverlay's addIncumbent only, consumed (reset) at the
  // top of the next transformNewIntegerFeasibleSolution (takeTickCap)
  double tick_cap_ = kHighsInf;
  // The repair LP, kept across repairs: orig_model_ with integrality and
  // bilevel_.pairs / row_pairs cleared, created on the first repair and
  // rebuilt when it holds no basis, a warm solve is lost, or a bound change
  // fails.  orig_model_ is fixed over the solver data's lifetime (set once
  // in init(), restarts re-presolve model_ only), so the LP never goes
  // stale; each repair sets its bounds and re-solves warm from the held
  // basis.  An LP on its own solver object.
  std::unique_ptr<BeersObjectLp> lp_;
  // ticks of lp_'s last optimal cold solve, the yardstick of its warm solves
  double cold_ticks_ = 0.0;

  // The tick cap for the repair about to run; the next one is uncapped
  // unless a caller sets tick_cap_ again.
  double takeTickCap() {
    const double cap = tick_cap_;
    tick_cap_ = kHighsInf;
    return cap;
  }
};

// A new repair LP: orig_model_ with integrality and the complementarity
// pairs cleared (the repair enforces complementarity through its pinned
// bounds, and solutionFeasible re-checks it on the result) and the given
// bounds.  nullptr when no LP could be set up (the repair then fails).
std::unique_ptr<BeersObjectLp> newRepairLp(
    const HighsMipSolver& mipsolver, const std::vector<double>& col_lower,
    const std::vector<double>& col_upper, const std::vector<double>& row_lower,
    const std::vector<double>& row_upper);

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_REPAIR_LP_H_
