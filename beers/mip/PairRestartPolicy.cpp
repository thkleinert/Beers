/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/PairRestartPolicy.cpp
 * @brief The members of the pair restart policy state that touch only it.
 */
#include "beers/mip/PairRestartPolicy.h"

namespace beers {
namespace mip {

void PairRestartPolicy::clearCheck() {
  check_decided_pairs = 0;
  check_open_pairs = 0;
  check_proved = false;
  check_probe_pairs = 0;
  check_time = -1.0;
  check_decisions.clear();
}

void PairRestartPolicy::requestGuessedCutoffRestart(double ub) {
  guessed_cutoff_ub.store(ub, std::memory_order_relaxed);
}

double PairRestartPolicy::guessedCutoffRequest() const {
  return guessed_cutoff_ub.load(std::memory_order_relaxed);
}

void PairRestartPolicy::dropGuessedCutoffRequest() {
  guessed_cutoff_ub.store(kHighsInf, std::memory_order_relaxed);
}

}  // namespace mip
}  // namespace beers
