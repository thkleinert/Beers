/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef MIP_HIGHS_LAMBDA_PROBE_H_
#define MIP_HIGHS_LAMBDA_PROBE_H_

#include <cstdint>
#include <algorithm>
#include <vector>

#include "mip/HighsDomainChange.h"
#include "util/HighsInt.h"

class HighsDomain;
struct HighsMipSolverData;

// HBS_LAMBDA_PROBE -- lambda-side node probing with pins.  DEFAULT ON
// (HBS_LAMBDA_PROBE=0 disables it).  Bilevel models only: it runs where the
// model has complementarity pairs, in tree-node evaluations of the main
// search; plain MIPs, sub-MIPs and heuristic searches never reach it.
//
// At every tree-node evaluation with an optimal node LP, the dual-side child
// of every complementarity pair the LP violates (primal member slack and dual
// member nonzero at the LP point, both sides still open in the node) is
// probed by DOMAIN PROPAGATION alone: lambda_i <= 0, propagate, undo.  When
// the propagation proves that child infeasible, every point of the node that
// the local domain admits (cutoff-conditional bounds included) has
// lambda_i > 0, so complementarity forces the primal side: the pair's primal
// member is pinned node-locally and the node is re-evaluated.  The cascade
// lives in the dual block (stationarity rows over lambda, the dual boxes, the
// SD rows), the part of the KKT model the node LP's degenerate dual vertex
// says least about.
//
// Pins are optional, so skipping a probe or stopping it early is always
// sound.  Every cost control below does only that:
//
// - LP witness: a pair with lambda_i = 0 at the LP point is not probed; that
//   point lies in the node's domain and witnesses the dual-side child.
// - Tier 1: HighsDomain::upperBoundChangeInfeasible reads whether
//   lambda_i <= 0 already crosses a row of lambda_i's own column at the
//   current activities, without making the change (55-99 % of the pins on
//   interKP / OR5x500).
// - Shallow / deep: a probe propagates one round of HighsDomain::propagate's
//   queue loop; a survivor continues to the fixpoint while the deep gate
//   (HighsLambdaProbeWorker) says deep probing pays or is cheap.
// - Incremental skip: a node whose parent was the last node probed in full
//   is skipped when no pair dual column changed since (the dual side is the
//   parent's, so every dual-side cascade repeats).
// - Yield gate: once the probe has stopped pinning and costs a noticeable
//   share of the node LPs' work, only every explore_every-th evaluation is
//   probed, an interval that doubles while those probes pin nothing.
//
// Both gates count deterministic work, not time, so a run with the probe on
// reproduces from its seed.
//
// The pins of a pass are applied after its last probe.  A re-evaluation pass
// after a pin round does not observe the parent's branching inferences again
// (HighsSearch::evaluateNode), so the pseudocosts see each node once.

// False iff HBS_LAMBDA_PROBE is set to an off value (cached; one value per
// process).
bool lambdaProbeEnabled();

// HBS_LAMBDA_PROBE_DEEP_SHARE: the deep gate's cheap clause, a share of
// the node LPs' work (default HighsLambdaProbeWorker::kDeepShare = 0.1).
double lambdaProbeDeepShare();

// R15 opt-in variants of the deep gate (each default off = unchanged):
// HBS_LAMBDA_PROBE_DEEP_UNTIL_HIT=<share>: until this search's first deep
//   refutation the cheap clause uses max(share, the deep share);
// HBS_LAMBDA_PROBE_DEEP_EXPLORE_GROW=<cap>: the exploring allowance doubles
//   with every exploring evaluation that refutes nothing deep (up to cap
//   mean node LPs) and returns to one on a deep refutation;
// HBS_LAMBDA_PROBE_EXPLORE_ROTATE=1: an exploring evaluation with the gate
//   closed starts its deep probes where the previous one stopped (the
//   candidates rotate through the allowance; same work).
double lambdaProbeDeepUntilHit();

// HBS_LAMBDA_PROBE_SURVIVOR_SKIP (R26): candidates whose deep probe survived
// at the last probed evaluation of an ancestor (or of this node, before its
// pin round) are not probed again.
//   0  off;
//   1  re-evaluation only: after a pin round the survivors of the node's
//      previous pass are skipped outright (no shallow, no deep probe);
//   2  as 1, and in a descendant node a survivor is probed shallow only,
//      for at most HBS_LAMBDA_PROBE_SURVIVOR_AGE (default 250) consecutive
//      descendant evaluations before it is probed deep again;
//   3  as 2, but the survivor is not probed at all in the descendant.
// Skipping a probe is always sound (pins are optional); it changes which
// pins a node gets, so it is a search-side knob.
// Modes 2/3 apply only while this search's mean deep-probe work (rows +
// activity-update entries per deep probe, HighsDomain::getPropWork) is at
// least HBS_LAMBDA_PROBE_SURVIVOR_MINWORK (default 128): where deep probes
// are cheap (lseu, ic97, general30: 36-73 units) skipping them saves little
// and the pins they still find are worth nodes; OR and interKP spend
// 163 (OR30x100) to 2088 per deep probe.
int lambdaProbeSurvivorSkip();
int lambdaProbeSurvivorAge();
double lambdaProbeSurvivorMinWork();
double lambdaProbeDeepExploreGrow();
bool lambdaProbeExploreRotate();

// Shared structure (mipdata), rebuilt by runSetup after every (re)presolve.
struct HighsLambdaProbe {
  // model column -> 1 if it is the dual member of some complementarity pair
  std::vector<uint8_t> is_dual;
  int64_t generation = 0;
  void build(const HighsMipSolverData& mipdata);
};

// Per-HighsSearch state: the incremental skip, the yield gate and the deep
// gate, all judged on THIS search's probes and node LPs (fed by
// HighsSearch::evaluateNode).
struct HighsLambdaProbeWorker {
  int64_t generation = -1;
  // stack size and last stack entry when the last complete probe ended;
  // last_pos = -1 when it pinned (the node is re-evaluated and re-probed)
  HighsInt last_pos = -1;
  HighsDomainChange last_chg;
  int64_t evals = 0;
  // The yield gate and the deep gate both keep measuring on every
  // kExplore-th evaluation while they are closed.
  static constexpr int64_t kExplore = 16;

  // Every gate decision is made in deterministic WORK, never on the clock,
  // so a run reproduces from its seed.  The probe's work is
  // HighsDomain::getPropWork (rows propagated plus matrix entries of the
  // activity updates, undo included) plus one unit per pair scanned; a node
  // LP's work is its simplex synthetic ticks (HEkk's cumulative tick count,
  // the unit of HBS_DETERMINISTIC) times kWorkPerTick.  kWorkPerTick = 0.1
  // is the Mac dev-set median of the two rates (propagation work 26-78 M
  // units/s, node-LP ticks 200-1250 M/s; per instance 0.05-0.28).
  static constexpr double kWorkPerTick = 0.1;
  double work = 0.0;          // this search's probe work
  double lp_ticks = 0.0;      // the first node-LP solve of each evaluation
  double lp_ticks_all = 0.0;  // every node-LP solve, re-solves included
  int64_t lp_calls = 0;       // first solves
  // mean work of a first node-LP solve (the re-solves after a pin round are
  // cheap and would skew it)
  double meanLpWork() const {
    return lp_calls > 0 ? kWorkPerTick * lp_ticks / (double)lp_calls : 0.0;
  }

  // Yield gate: the decayed probes and pins of the whole probe.  Once
  // kYieldWarmup probes are in, pins per probe are below kYieldMin and the
  // probe's work exceeds kYieldShare of the node LPs' work, only every
  // explore_every-th evaluation is probed.  In the phase-2 sweep every instance
  // with pins/probe < 0.01 had wall >= 1.0; the OR time-limit instances
  // spent 33-54 % of the wall on probes that pinned nothing.  2000 probes
  // of warmup gated interKP-300-2-1 before its first pins (nodes 1.12x);
  // 20000 still bites quickly on the zero-pin OR instances, which make
  // millions of probes.
  double probe_n = 0.0, pin_n = 0.0;
  static constexpr double kYieldDecay = 0.999, kYieldWarmup = 20000,
                          kYieldMin = 0.01, kYieldShare = 0.05;
  bool yieldGated() const {
    return work > kYieldShare * kWorkPerTick * lp_ticks_all &&
           probe_n >= kYieldWarmup && pin_n < kYieldMin * probe_n;
  }
  // Backoff of the gated exploration: explore_every starts at kExplore,
  // doubles after every gated evaluation that pins nothing, up to
  // kExploreCap, and returns to kExplore on any pin.  A power of two, so a
  // gated probe always falls on a kExplore-th evaluation.  On the zero-pin
  // OR time-limit instances the gated exploring evaluations were ~95 % of
  // the probe time (120-250 candidates each, all continued deep under the
  // cheap clause; Mac, lp-lp -t 120): with the backoff the probe time drops
  // 2.5-9x on 5 of 6 such instances (OR30x100-0.25 re-opens the gate and
  // stays at ~5 s) and the dual bound at the limit is equal or better on
  // all 8 OR time-limit instances tried.  Instances the gate never closes
  // on (interKP, mushroom-best, the deep-pin OR, general, 2AP) are
  // unchanged bit for bit.
  static constexpr int64_t kExploreCap = 256;
  int64_t explore_every = kExplore;
  void recordYield(bool gated, HighsInt pins) {
    if (pins > 0)
      explore_every = kExplore;
    else if (gated)
      // not std::min: it binds kExploreCap by reference, an odr-use that
      // needs an out-of-line definition before C++17 (GCC links fail)
      explore_every =
          2 * explore_every < kExploreCap ? 2 * explore_every : kExploreCap;
  }

  // Deep gate, decided per probe: a shallow survivor continues to the
  // fixpoint while
  // - deep probing pays: the decayed deep work per deep refutation is at
  //   most kDeepLpsPerHit mean node LPs (decay kDeepDecay per deep probe), or
  // - it is cheap: all deep work so far is below kDeepShare of the node
  //   LPs' work;
  // an exploring evaluation may also spend kDeepExploreLps node LPs.  With
  // no node-LP work yet (a warm root re-solve takes 0 ticks) the gate is
  // closed.  A deep refutation costs 0.4-1.5 node LPs on OR / general and
  // is worth it (shallow only: OR nodes 1.87x); on interKP and
  // mushroom-best it costs ~40 (interKP refutes 1 in 19300 deep probes,
  // mushroom-best's ~7000-change cascades refute nothing in thousands).
  // The cheap clause replaces a fixed warmup: a warmup counted in node LPs
  // let mushroom-best (4 nodes, ~2100 candidates per evaluation) spend
  // 3.5 s in 4232 deep probes before the gate had evidence; tied to the
  // LP work actually done it spends 2 per run.  kDeepLpsPerHit = 8 and the
  // 0.9998 decay (window ~5000 deep probes) carry over from the time gate's
  // dev-set tuning (with 4 and 0.999 a refutation-free stretch switched
  // OR5x250 off: nodes 1.14x).  kDeepShare = 0.02 instead of 0.05 moved
  // OR / general / interKP nodes by under 3 % on the dev set; 0.1 since R15
  // (the 0.05 budget closed the gate before the tree reached refutable
  // depths on OR10x500 / OR5x500 / OR30x250, see lambdaProbeDeepShare).
  double deep_work = 0.0, deep_hits = 0.0, deep_spent = 0.0;
  static constexpr double kDeepDecay = 0.9998, kDeepLpsPerHit = 8.0,
                          kDeepShare = 0.1, kDeepExploreLps = 1.0;
  // R15 variants: deep refutations so far, the exploring allowance in mean
  // node LPs and the rotation cursor (unused unless their knobs are set)
  int64_t deep_hits_total = 0;
  double explore_lps = kDeepExploreLps;
  int64_t explore_cursor = 0;
  bool deepWanted() const {
    const double lp = meanLpWork();
    if (lp <= 0.0) return false;
    double share = lambdaProbeDeepShare();
    if (deep_hits_total == 0) share = std::max(share, lambdaProbeDeepUntilHit());
    return deep_spent < share * kWorkPerTick * lp_ticks_all ||
           deep_hits * kDeepLpsPerHit * lp >= deep_work;
  }
  int64_t deep_n = 0;  // deep probes so far (survivor-skip work gate)
  void recordDeep(double w, bool refuted) {
    ++deep_n;
    deep_work = kDeepDecay * deep_work + w;
    deep_hits = kDeepDecay * deep_hits + (refuted ? 1.0 : 0.0);
    deep_spent += w;
    if (refuted) ++deep_hits_total;
  }

  // set by a pin round: the next evaluateNode call is the node's
  // re-evaluation
  bool reeval_pending = false;
  // HBS_LAMBDA_PROBE_SURVIVOR_SKIP: true while evaluateNode runs a
  // re-evaluation after a pin round (set by HighsSearch::evaluateNode); the
  // domain-change stack after the last probed evaluation; per pair 0, or
  // 1 + the descendant evaluations it was probed shallow only since its
  // last surviving deep probe there; the pairs with a nonzero mark.
  bool in_reeval = false;
  std::vector<HighsDomainChange> surv_stack;
  std::vector<uint8_t> surv_mark;
  std::vector<HighsInt> surv_marked;
  // HBS_LAMBDA_PROBE_STATS deep-gate trace only (no decision reads them)
  bool trace_seen = false, trace_open = false;
};

// Probe the node in `localdom` (LP point `sol`, node start position
// `node_pos` on the domain-change stack).  Returns the number of pins
// applied; the probes' own bound changes are undone.  The caller re-evaluates
// the node on a pin and prunes it when a pin left the domain infeasible.
HighsInt lambdaProbeNode(HighsMipSolverData& mipdata,
                         HighsLambdaProbeWorker& worker, HighsDomain& localdom,
                         const std::vector<double>& sol, HighsInt node_pos);

#endif
