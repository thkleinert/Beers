/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/bnb/SharedWriteState.h
 * @brief How an LP relaxation may touch shared MIP state: the side-thread
 * rule and its dual-proof context, which a copy keeps, and the deferral of
 * shared writes, which a copy does not.
 */
#ifndef BEERS_BNB_SHARED_WRITE_STATE_H_
#define BEERS_BNB_SHARED_WRITE_STATE_H_

#include <cstdint>
#include <vector>

#include "beers/bnb/DeferredSolution.h"
#include "lp_data/HConst.h"

class VariableDomain;

namespace beers {
namespace bnb {

struct SharedWriteState {
  // Side-thread copy (a parallel root-probe worker): run/resolveLp must never
  // touch shared MIP state -- no addIncumbent/trySolution, no clique
  // extraction, no live global-domain reads, no shared-profiling calls.  Set
  // explicitly on the worker's copy of the main probe LP, and kept by a copy
  // together with the proof context below: a copy of a side-thread LP is
  // made and solved on that same thread (the pre-sniff copy in ProbePass),
  // so it must keep the same rules.  The copy of a main-thread LP stays a
  // main-thread LP.  (issue #125)
  bool side_thread = false;
  // Race-free dual-proof context for side-thread copies: a PRISTINE baseline
  // domain (the worker's pass-start snapshot -- thread-private, without
  // pass-local decisions or the forced side, so computeDualProof folds those
  // into the rhs and the proof globalizes) and the cutoff the LP solves
  // under. When unset, side-thread copies build no proofs at all (the
  // default storeDual*Proof baseline is the LIVE global domain -- a race).
  const VariableDomain* proof_domain = nullptr;
  double proof_cutoff = -kHighsInf;
  // Non-null while shared writes are deferred (the parallel root probe, on
  // every LP its workers solve, worker 0 included): incumbent candidates go
  // here instead of addIncumbent/trySolution, and proofs skip the clique
  // extraction.  Not kept by a copy; the owner sets it per LP.
  std::vector<DeferredSolution>* deferred_solutions = nullptr;
  // Dual proofs this LP built whose clique extraction was skipped because
  // shared writes are deferred (issue #125).  Mutable: computeDualProof is
  // const.  Read by the parallel probe's trace.  Not kept by a copy.
  mutable int64_t deferred_proofs = 0;

  // What a copy of the relaxation keeps: the side-thread rule and its proof
  // context; the copy starts without a deferral sink and with no deferred
  // proofs counted.
  static SharedWriteState keptByCopy(const SharedWriteState& other) {
    SharedWriteState kept;
    kept.side_thread = other.side_thread;
    kept.proof_domain = other.proof_domain;
    kept.proof_cutoff = other.proof_cutoff;
    return kept;
  }
};

}  // namespace bnb
}  // namespace beers

#endif  // BEERS_BNB_SHARED_WRITE_STATE_H_
