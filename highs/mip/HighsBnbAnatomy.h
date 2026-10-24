/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef MIP_HIGHS_BNB_ANATOMY_H_
#define MIP_HIGHS_BNB_ANATOMY_H_

#include <cstdint>

// HBS_BNB_ANATOMY (diagnostic, print-only, default off): disjoint self-time
// buckets of the serial tree search of the main MIP.  A scope charges the
// cycles since the last scope boundary to the bucket that was active, so
// nested scopes never double count: entry propagation inside a probe is
// charged to the probe bucket that encloses it, the node LP to its own
// bucket, and so on.  Scopes are opened only by the main search (never by
// heuristic searches or sub-MIPs, whose time lands in the enclosing bucket,
// e.g. "heur").  One line per bucket is printed to stderr at exit with
// seconds (cycle counter scaled by a steady_clock calibration over the
// measured span) and call counts.  No decision reads it.
namespace bnb_anatomy {

enum Bucket : int {
  kOutside = 0,     // not inside the tree search (root, presolve, ...)
  kDriver,          // tree-search driver loop, nothing more specific
  kQueue,           // node selection / install
  kEval,            // evaluateNode bookkeeping (no sub-bucket)
  kEntryProp,       // evaluateNode entry propagation
  kNodeLp,          // node LP resolve (engine + adapter)
  kRedcost,         // post-LP redcost fixing block
  kProbeScan,       // lambda probe: candidate scan
  kProbeTier1,      // lambda probe: read-only tier-1 check
  kProbeShallowChg, // lambda probe: changeBound of lambda_i <= 0
  kProbeShallow,    // lambda probe: one-round propagation
  kProbeDeep,       // lambda probe: continuation to the fixpoint
  kProbeUndo,       // lambda probe: clear queues + backtrack
  kProbePins,       // lambda probe: pins + bookkeeping
  kProbeOther,      // lambda probe: the rest of lambdaProbeNode
  kBranch,          // branch() bookkeeping (no sub-bucket)
  kBranchSelect,    // branching candidate selection / pair scoring
  kCleanup,         // lambda cleanup lane
  kFace,            // face-canonical LP
  kBranchChild,     // child open (bound change + node push)
  kSepa,            // node separation + basis store
  kPrune,           // pruned-node backtrack + global propagation
  kPlunge,          // backtrackPlunge
  kHeur,            // node heuristics (RINS/RENS/rounding, bilevel hook)
  kBacktrack,       // HighsSearch::backtrack inside the dive
  kPropScan,        // HighsDomain::propagate: model-row scans (outside probe)
  kPropApply,       // HighsDomain::propagate: applying deductions
  kPropOther,       // HighsDomain::propagate: cut/conflict/objective/compl
  kProbePropScan,   // the same three inside a lambda probe
  kProbePropApply,
  kProbePropOther,
  kActMain,         // TEMP: updateActivity main loop
  kActObj,          // TEMP: objective propagation update
  kActPools,        // TEMP: cut + conflict pool updates
  kChgRest,         // TEMP: changeBound outside doChangeBound
  kDoChgRest,       // TEMP: doChangeBound outside updateActivity
  kNumBuckets
};

bool enabled();
void enter(Bucket b);
// enter the propagation sub-bucket `b` (kPropScan / kPropApply /
// kPropOther), mapped to its probe twin inside a probe scope
void enterProp(Bucket b);
void leave();

struct Scope {
  bool on;
  explicit Scope(Bucket b, bool active = true) : on(active && enabled()) {
    if (on) enter(b);
  }
  ~Scope() { close(); }
  void close() {
    if (on) leave();
    on = false;
  }
  struct Prop {};
  Scope(Bucket b, Prop) : on(enabled()) {
    if (on) enterProp(b);
  }
  Scope(const Scope&) = delete;
  Scope& operator=(const Scope&) = delete;
};

}  // namespace bnb_anatomy

#endif
