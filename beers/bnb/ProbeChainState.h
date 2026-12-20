/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/bnb/ProbeChainState.h
 * @brief The probe route's state on an LP relaxation (LpRelaxation::
 * beersLpProbeCheckpoint / beersLpProbeRestore / beersLpProbeAfterSolve,
 * beers/bnb/LpRelaxation.cpp): the last probe solve's engine outcome,
 * whether an engine checkpoint of the pass base is held, and the base point
 * a capped side chains against.
 */
#ifndef BEERS_BNB_PROBE_CHAIN_STATE_H_
#define BEERS_BNB_PROBE_CHAIN_STATE_H_

#include <cstdint>
#include <vector>

namespace beers {
namespace bnb {

struct ProbeChainState {
  // The last solve's engine outcome under kLpHintComplProbe: 0 not
  // routed, 1 engine accepted, -1 declined (returned unanswered), 2 routed
  // but not engine-shaped (the solver object's own solve).
  int engine_outcome = 0;
  bool checkpoint = false;  // beersLpProbeCheckpoint holds an engine checkpoint
  // kProbeChainCappedRows: the last probe side was an engine solve
  // stopped by its iteration cap; the point and the basic columns of the
  // checkpoint (taken after an Optimal solve on a large enough LP).
  bool last_capped = false;
  bool base_x = false;
  std::vector<double> base_col, base_row;
  std::vector<uint8_t> base_basic;
  bool last_chained = false;

  // A new pass: forget the previous pass's checkpoint.
  void resetCheckpoint() {
    checkpoint = false;
    last_capped = false;
    base_x = false;
  }

  // What a copy of the relaxation keeps: nothing.  A copy takes its own
  // checkpoint (the pre-sniff copy, the side workers).
  static ProbeChainState keptByCopy(const ProbeChainState&) {
    return ProbeChainState();
  }
};

}  // namespace bnb
}  // namespace beers

#endif  // BEERS_BNB_PROBE_CHAIN_STATE_H_
