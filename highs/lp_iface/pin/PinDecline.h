// Result statuses and unreliability reasons of the pinlp dual simplex.
// Available under the MIT License; see LICENSE.
//
// Contract (spec Addendum C5): Optimal, Cutoff (verified Lagrangian bound),
// Infeasible (verified Farkas ray), IterationLimit and TimeLimit are
// returned directly with a valid dual-feasible basis; Unreliable means
// "re-solve with the fallback" and carries a reason.  Informational events
// (singular repair, invalid factor mark, edit overflow) never end a solve;
// they are counted only.
#ifndef LP_IFACE_PIN_PIN_DECLINE_H_
#define LP_IFACE_PIN_PIN_DECLINE_H_

namespace pinlp {

enum class PinStatus : int {
  kNotSolved = 0,
  kOptimal,
  kCutoff,
  kInfeasible,
  kIterationLimit,
  kTimeLimit,
  kUnreliable,
  // Primal phase 2 only (cost edits): a verified improving ray with no
  // blocking bound from a verified primal feasible point (M6a), certified
  // in exact arithmetic (R14, DualSimplex::primalRay); otherwise declined
  // as kUnprovenUnbounded.
  kUnbounded,
};

enum class PinDecline : int {
  kNone = 0,
  kAccuracy,                  // repeated alpha/pivot accuracy failure
  kDrift,                     // recompute drift too large
  kUnprovenInfeasible,        // no ratio candidate, ray not verified
  kPivotRejected,             // too many rows rejected for small pivots
  kDualInfeasibleAfterShift,  // shifts removed, dual infeasibility remains
  kStall,                     // second stall after local perturbation
  kNoFactor,                  // basis could not be factored
  kNoModel,                   // nothing loaded / dimension mismatch
  kInterrupted,               // external interrupt flag
  kUnprovenUnbounded,         // primal phase 2: unblocked ray not verified
  kBadEdit,                   // a non-finite cost edit (R96)
  kCount
};

// Informational events (counted, never returned as a decline).
enum class PinEvent : int {
  kSingularRepair = 0,
  kMarkInvalid,
  kEditOverflow,
  kCount
};

const char* pinStatusName(PinStatus status);
const char* pinDeclineName(PinDecline reason);

}  // namespace pinlp

#endif
