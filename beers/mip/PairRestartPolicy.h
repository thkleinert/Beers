/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/PairRestartPolicy.h
 * @brief The state of the restart policy of models with complementarity
 * pairs that HighsMipSolverData holds across tree searches: the stall flag
 * of an unchanged rebuild, the count of incumbent-triggered restarts, the
 * restart request of the guessed-cutoff sub-MIP and what the last incumbent
 * cutoff check found.
 *
 * The decisions that read it need the solver's options, bounds and global
 * domain and are members of HighsMipSolverData (MipSolverDataRestart.cpp:
 * restartAllowed, pairIncumbentRestartDue, consumeGuessedCutoffRestart,
 * cutoffCheckApplies, incumbentCutoffDecides); the tree search driver logs
 * them and applies the check's decisions (TreeSearchDriver::run).  The
 * rationale and the measurements are in docs/restart_policy.md.
 */
#ifndef BEERS_MIP_PAIR_RESTART_POLICY_H_
#define BEERS_MIP_PAIR_RESTART_POLICY_H_

#include <atomic>
#include <vector>

#include "lp_data/HConst.h"
#include "mip/HighsDomainChange.h"
#include "util/HighsInt.h"

namespace beers {
namespace mip {

// Written and read on the thread that runs the solve (the main thread for
// the main MIP; a sub-MIP constructs its own HighsMipSolverData and with it
// a fresh policy at the initial values below).  performRestart sets
// `rebuild_stalled` and drops the guessed-cutoff request while no tree task
// runs; init() resets `incumbent_restarts`; the incumbent trigger and the
// cutoff check run in the serial round loop of the tree search (the serial
// tree and the asynchronous tree's single-worker pre-phase) or at a pause of
// the asynchronous tree with the workers parked; the guessed-cutoff sub-MIP
// that makes the request runs on the serial tree's worker and, in the
// asynchronous tree, on worker 0, whose loop runs on the main thread;
// complementarityRootProbe reads `check_wall` while the tree is empty.  The
// one read from a tree worker task is restartAllowed in the stock restart
// vote of the barrier loop at -j >= 2, which runs with several workers only
// for pair-free models, where `rebuild_stalled` is never set.  The request
// is an atomic with relaxed order.
struct PairRestartPolicy {
  // The stock root restart's fixing rate, in percent
  // (percentageInactiveIntegers), applied to the pairs as well: the share of
  // the open pairs the cutoff check must find resolved, and the share of the
  // columns past whose tightening the check no longer applies.
  static constexpr double kDecidedPercent = 10.0;

  // Restart-churn guard, scoped to models WITH complementarity pairs: set by
  // performRestart when the rebuilt presolved model came back byte-identical
  // to the one it replaced.  Once set, restartAllowed() returns false --
  // further level-triggered rebuilds from this state are dry.  The incumbent
  // trigger and the guessed-cutoff restart of pair models with integer
  // columns restart past it when the better incumbent's cutoff decides
  // something (incumbentCutoffDecides, bilevel_mixed_pair_restarts).
  // Pair-free models keep stock behavior.  Never reset within a solve.
  // (rationale + measurements: docs/restart_policy.md)
  bool rebuild_stalled = false;
  // Incumbent-triggered restarts this solve, pure-pair and (under
  // bilevel_mixed_pair_restarts) mixed models alike (pairIncumbentRestartDue
  // caps them at 2); reset in init(), not per restart.
  HighsInt incumbent_restarts = 0;

  // What the last incumbent cutoff check found.  cutoffCheckApplies sets
  // `check_tightened_cols`: the columns whose bounds the global domain has
  // tightened past the model's.  incumbentCutoffDecides sets the rest: the
  // open pairs it counted resolved (in the global domain or by its probe
  // pass), the open pairs (-1: not counted, the integer columns decided),
  // those of the resolved ones that only the pass resolved, whether the pass
  // proved that no improving solution exists, the pass's seconds (-1: no
  // pass) and the pass's decisions, which the tree search driver applies
  // to the global domain when the check keeps the tree.
  HighsInt check_tightened_cols = 0;
  HighsInt check_decided_pairs = 0;
  HighsInt check_open_pairs = 0;
  HighsInt check_probe_pairs = 0;
  bool check_proved = false;
  double check_time = -1.0;
  // Wall seconds of all check passes; charged to the probes' wall budget
  // beside compl_probe_.total_time, and reported in the tree's time.
  double check_wall = 0.0;
  std::vector<HighsDomainChange> check_decisions;

  // Reset what the last check found, at the start of a check.
  void clearCheck();

  // A guessed-cutoff point that closes kIncumbentRestartGapShare of the gap
  // at its call asks for one restart: the objective it reached, kHighsInf
  // when there is no request.  consumeGuessedCutoffRestart serves it where
  // the incumbent trigger is checked, once the synced incumbent has reached
  // that objective; any restart drops it (performRestart).
  std::atomic<double> guessed_cutoff_ub{kHighsInf};
  void requestGuessedCutoffRestart(double ub);
  double guessedCutoffRequest() const;
  void dropGuessedCutoffRequest();
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_PAIR_RESTART_POLICY_H_
