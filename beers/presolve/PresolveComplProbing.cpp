/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HPresolve written for Beers: complementarity probing.
#include "beers/presolve/HPresolve.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <functional>
#include <limits>
#include <unordered_map>
#include <unordered_set>

#include "../extern/pdqsort/pdqsort.h"
#include "beers/lp_data/Highs.h"
#include "beers/util/env_flag.hpp"
#include "beers/bnb/SdRootAggregate.h"
#include "io/HighsIO.h"
#include "lp_data/HConst.h"
#include "lp_data/HStruct.h"
#include "lp_data/HighsLpUtils.h"
#include "lp_data/HighsSolution.h"
#include "mip/HighsCliqueTable.h"
#include "mip/HighsImplications.h"
#include "beers/bnb/HighsMipSolverData.h"
#include "mip/HighsObjectiveFunction.h"
#include "mip/MipTimer.h"
#include "beers/presolve/HighsPostsolveStack.h"
#include "util/HFactor.h"
#include "util/HighsCDouble.h"
#include "util/HighsIntegers.h"
#include "util/HighsLinearSumBounds.h"
#include "util/HighsMemoryAllocation.h"
#include "util/HighsSplay.h"
#include "util/HighsUtils.h"
#include "beers/presolve/PresolveTiming.h"
#include "beers/presolve/PresolveMembers.h"

using namespace beers::bnb;

namespace presolve {

HPresolve::Result HPresolve::complementarityProbing(HighsInt& numCommits) {
  ComplTimeScope setupScope(complTiming.probeSetupT);
  numCommits = 0;
  const double eps = primal_feastol;
  // Pair-safe guard.  commitIntersection below may pin a complementarity
  // MEMBER at zero.  That RESOLVES the pair: releaseResolvedComplementarityPairs
  // drops it, both members lose colComplMember protection, and the generic
  // reductions then substitute away the KKT rows they live in.  The deduction
  // itself is sound (union of the two probe branches) but resolving pairs
  // this way can be catastrophic for the search; declining a valid tightening
  // is always sound, so the guard is safe by construction.
  //
  // The guard is mechanism-based and round-independent: decline a zero pin
  // on a member whose CURRENT upper bound is already FINITE -- what hurts is
  // not the pin's strength but that ub=0 KILLS the pair (never branched on,
  // never yields a complementarity cut again).  A member still carrying +inf
  // is exempt: pinning it is a genuine strengthening.  Declining always
  // costs weish10 2.4x the nodes (OR30/weish10 measurements and the history
  // of the rejected modes: docs/presolve_paper_analysis.md).
  HighsInt numPairSafeSkips = 0;
  // Resolving-pin levels per member column, for the pair-safe guard below:
  // committing col_upper down to ubPinLevel[c] (dual members and lower-side
  // s members -- level 0 for every historic pair) or col_lower up to
  // lbPinLevel[c] (upper-side s members) RESOLVES a pair, which is exactly
  // what pair-safe mode declines.  The lb direction had no guard before
  // because no pair could be resolved by raising a lower bound.
  // emplace is first-wins: a column serving as the dual of one pair AND the
  // nonzero-bound primal of another would keep only one level.  KKT models
  // cannot produce that (primal and dual index ranges are disjoint), and the
  // guard is a productivity heuristic, not a soundness gate.
  std::unordered_map<HighsInt, double> ubPinLevel;
  std::unordered_map<HighsInt, double> lbPinLevel;
  for (const auto& pr : model->bilevel_.pairs) {
    ubPinLevel.emplace(pr.second, 0.0);
    if (pr.at_upper)
      lbPinLevel.emplace(pr.first, pr.bound_val);
    else
      ubPinLevel.emplace(pr.first, pr.bound_val);
  }
  for (const auto& rp : model->bilevel_.row_pairs)
    ubPinLevel.emplace(rp.second, 0.0);
  setupScope.stop();
  const double timeStart = complTimingEnabled ? complTiming.now() : 0.0;
  struct TimeGuard {
    double start;
    ~TimeGuard() {
      if (complTimingEnabled)
        complTiming.probing += complTiming.now() - start;
    }
  } timeGuard{timeStart};

  // Infeasibility margin: a probe declared infeasible commits the opposite
  // side permanently, so require a clear violation (10x feastol, scaled).
  auto violated = [&](double excess, double bound) {
    return excess > 10.0 * eps * (1.0 + std::fabs(bound));
  };

  // Temporary bound overlay, epoch-stamped so consecutive probes reuse the
  // scratch vectors without clearing them.
  std::vector<double> probeLb(model->num_col_);
  std::vector<double> probeUb(model->num_col_);
  std::vector<HighsInt> probeEpoch(model->num_col_, -1);
  std::vector<HighsInt> touched;  // columns with overlay bounds, this probe
  HighsInt epoch = -1;

  auto colLb = [&](HighsInt c) {
    return probeEpoch[c] == epoch ? probeLb[c] : model->col_lower_[c];
  };
  auto colUb = [&](HighsInt c) {
    return probeEpoch[c] == epoch ? probeUb[c] : model->col_upper_[c];
  };

  // Global work budget over the whole pass (nonzeros visited); each probe
  // stops when exhausted -- a truncated probe is still valid, just weaker.
  // The per-probe cap keeps one cascading probe from eating the whole budget
  // so that every pair gets its share; the row-size cap keeps dense rows
  // (whose residual bounds are loose and rarely deduce anything) out of the
  // propagation queue.
  int64_t nzBudget = std::max(int64_t{1000000}, 20 * (int64_t)numNonzeros());
  const int64_t kProbeNzCap = 50000;
  const HighsInt kProbeMaxRowSize = 500;
  int64_t probeBudget = 0;
  // Unproductive-abort: if a quarter of the budget is gone without a single
  // commit, the instance's structure does not support probing -- stop.
  const int64_t nzBudgetStart = nzBudget;
  auto unproductive = [&]() {
    return numCommits == 0 && nzBudgetStart - nzBudget > nzBudgetStart / 4;
  };

  std::vector<HighsInt> queue;
  std::vector<uint8_t> inQueue(model->num_row_, 0);

  // --- pair-rule candidate index -------------------------------------------
  // The pair rules below can only FIRE for a pair whose s or lambda column
  // carries a probe overlay, or that already fires off the COMMITTED bounds
  // (their triggers `sPos`/`lamPos` read nothing else).  Re-scanning the
  // whole pair vector on every propagation sweep of every probe is
  // O(#probes * #sweeps * #pairs) and dominated presolve on pair-dense KKT
  // models (supportcase19_0_100: 36.9s of a 43.2s presolve).  The candidate
  // set below reproduces exactly the same evaluations, in exactly the same
  // ascending-pair-index order within a sweep -- including the original
  // single-pass semantics that a pair whose column is overlaid by an
  // EARLIER pair of the same sweep is only re-examined if its index is
  // still ahead (the heap only accepts indices > the current position).
  // Same idea as the domain's pair adjacency (beers::bnb::ComplPairAdjacency) at node level.
  const std::vector<HighsLp::ComplementarityPair>& cpairs =
      model->bilevel_.pairs;
  std::vector<HighsInt> pairAdjStart(model->num_col_ + 1, 0);
  std::vector<HighsInt> pairAdj;
  {
    // Range-guarded like okSetInput's member-flag loops: pairAdjStart is a
    // DENSE array indexed by raw pair column indices, so an out-of-range
    // index would be a silent heap write (the probing code this replaced
    // never indexed by column at all).  A pair with an invalid column
    // simply gets no adjacency entry -- it can then only be visited via
    // staticPairs, which is what the pre-change full scan did for it too.
    const HighsInt nCol = model->num_col_;
    auto validCol = [nCol](HighsInt c) { return c >= 0 && c < nCol; };
    for (const auto& pr : cpairs) {
      if (validCol(pr.first)) ++pairAdjStart[pr.first];
      if (validCol(pr.second)) ++pairAdjStart[pr.second];
    }
    HighsInt sum = 0;
    for (HighsInt c = 0; c <= model->num_col_; ++c) {
      const HighsInt cnt = pairAdjStart[c];
      pairAdjStart[c] = sum;
      sum += cnt;
    }
    pairAdj.resize(sum);
    std::vector<HighsInt> fill(pairAdjStart.begin(), pairAdjStart.end() - 1);
    for (size_t k = 0; k < cpairs.size(); ++k) {
      if (validCol(cpairs[k].first))
        pairAdj[fill[cpairs[k].first]++] = (HighsInt)k;
      if (validCol(cpairs[k].second))
        pairAdj[fill[cpairs[k].second]++] = (HighsInt)k;
    }
  }
  // Pairs that fire off the committed bounds alone (no overlay needed), i.e.
  // the ones a full ascending scan would evaluate even with an empty overlay.
  //
  // Maintained INCREMENTALLY.  The membership test below reads only
  // col_lower_/col_upper_ of the pair's own two columns, and inside this
  // function the only writers of committed column bounds are changeColUpper/
  // changeColLower (neither cascades to another column: they update implied
  // ROW bounds and mark rows changed, nothing else) called from
  // commitIntersection and probePairAndCommit.  So a pair's membership can
  // only change when one of its two columns is committed, and the column ->
  // pairs adjacency above turns the rebuild into work proportional to the
  // committed columns instead of a full pass over every pair.  The full pass
  // was O(#commits x #pairs) and dominated presolve on pair-dense models with
  // an EMPTY static set (neos-787933_50_50: 16,058 rebuilds x 232,848 pairs =
  // 3.74e9 evaluations = 6.0s of a 6.4s probing pass, |staticPairs| == 0
  // throughout).
  //
  // The set is additionally filtered to pairs whose rule can still DO
  // something.  applyPairRules acts only under `sPos && colUb(lam) > eps` or
  // `lamPos && !sResolved`, and the probe overlay is always contained in the
  // committed bounds, so a pair failing both action guards on the committed
  // bounds fails them under every overlay too -- evaluating it is a no-op in
  // every sweep of every probe.  Pairs already resolved by an earlier commit
  // of this very pass are exactly that case, and re-pushing them into every
  // sweep was the other O(#probes x #pairs) leftover (nexp-150-20-8-5_50_50:
  // 149.6M of 149.7M pair-rule calls came from 10,832 static pairs re-pushed
  // across 31,422 sweeps = 6.7s of a 7.0s probing pass).
  // `sPos && lamPos` (a committed-bound infeasibility) is kept unconditionally.
  std::vector<HighsInt> staticPairs;
  std::vector<uint8_t> inStatic(cpairs.size(), 0);
  std::vector<HighsInt> dirtyCols;
  std::vector<uint8_t> dirtyColFlag(model->num_col_, 0);
  bool staticInitialised = false;
  // Record a committed bound change so the next refresh revisits this
  // column's pairs.  Must be called for EVERY changeCol{Upper,Lower} in this
  // function.
  auto markProbeDirty = [&](HighsInt c) {
    if (c < 0 || c >= model->num_col_ || dirtyColFlag[c]) return;
    dirtyColFlag[c] = 1;
    dirtyCols.push_back(c);
  };
  auto staticQualifies = [&](HighsInt k) {
    const auto& pr = cpairs[k];
    const double bv = pr.bound_val;
    const bool sPos = (pr.at_upper ? bv - model->col_upper_[pr.first]
                                   : model->col_lower_[pr.first] - bv) > eps;
    const bool lamPos = model->col_lower_[pr.second] > eps;
    if (!sPos && !lamPos) return false;
    if (sPos && lamPos) return true;  // committed-bound infeasibility
    if (sPos) return model->col_upper_[pr.second] > eps;
    // lamPos: the s side must not already sit at the pair's reference bound
    return !(pr.at_upper ? model->col_lower_[pr.first] >= bv - eps
                         : model->col_upper_[pr.first] <= bv + eps);
  };
  auto refreshStaticPairs = [&]() {
    ComplTimeScope reb(complTiming.probeRebuildT);
    ++complTiming.probeRebuilds;
    if (!staticInitialised) {
      staticInitialised = true;
      complTiming.probeRebuildScans += (int64_t)cpairs.size();
      for (size_t k = 0; k < cpairs.size(); ++k) {
        if (!staticQualifies((HighsInt)k)) continue;
        inStatic[k] = 1;
        staticPairs.push_back((HighsInt)k);
      }
    } else {
      bool dropped = false;
      for (HighsInt c : dirtyCols) {
        for (HighsInt i = pairAdjStart[c]; i != pairAdjStart[c + 1]; ++i) {
          const HighsInt k = pairAdj[i];
          ++complTiming.probeRebuildScans;
          const bool q = staticQualifies(k);
          if (q && !inStatic[k]) {
            inStatic[k] = 1;
            staticPairs.push_back(k);
          } else if (!q && inStatic[k]) {
            inStatic[k] = 0;
            dropped = true;
          }
        }
      }
      if (dropped)
        staticPairs.erase(
            std::remove_if(staticPairs.begin(), staticPairs.end(),
                           [&](HighsInt k) { return !inStatic[k]; }),
            staticPairs.end());
    }
    // Clear the flags on BOTH paths: the initial full scan also consumes
    // dirtyCols, and leaving a flag set would make markProbeDirty a permanent
    // no-op for that column, silently freezing its pairs' membership.
    for (HighsInt c : dirtyCols) dirtyColFlag[c] = 0;
    dirtyCols.clear();
    complTiming.probeStaticSize = (int64_t)staticPairs.size();
  };
  // Per-sweep "already evaluated" stamps and the ascending-order work heap.
  std::vector<HighsInt> pairSweepStamp(cpairs.size(), -1);
  HighsInt pairSweep = -1;
  std::vector<HighsInt> pairHeap;  // min-heap over pair indices

  // Propagate one assumption.  seedCol/seedUb impose ub(seedCol) = seedUb;
  // pinnedRow >= 0 additionally pins that row to [pinnedVal, pinnedVal].
  // Returns false if the assumption is provably infeasible.
  // seedLb/seedUb: the assumed overlay interval of seedCol.  Fixing at zero
  // (the historic single sides) is (col_lower, 0); pinning an upper-side
  // pair member AT its reference bound is (bound_val, col_upper) -- a raised
  // LOWER bound, which the old seedUb-only shape could not express.
  auto probe = [&](HighsInt seedCol, double seedLb, double seedUb,
                   HighsInt pinnedRow, double pinnedVal) -> bool {
    ++complTiming.probes;
    // committed bounds only move between probes (commitIntersection and the
    // two single-side commits, each of which marks the columns it moved)
    if (!staticInitialised || !dirtyCols.empty()) refreshStaticPairs();
    ++epoch;
    touched.clear();
    // Reset only the residual inQueue flags: every popped row clears its own
    // flag, so the set rows are exactly those still sitting in `queue` from
    // the previous probe's exit (unpopped tail / pair-rule enqueues).
    // Sweeping the queue (idempotent on already-popped entries) replaces the
    // O(num_row) full fill.
    for (HighsInt r : queue) inQueue[r] = 0;
    queue.clear();
    probeBudget = std::min(nzBudget, kProbeNzCap);

    auto setOverlay = [&](HighsInt c, double lb, double ub) {
      if (probeEpoch[c] != epoch) {
        probeEpoch[c] = epoch;
        touched.push_back(c);
      }
      probeLb[c] = lb;
      probeUb[c] = ub;
    };
    auto enqueueRowsOfCol = [&](HighsInt c) {
      for (HighsInt pos = colhead[c]; pos != -1; pos = Anext[pos]) {
        const HighsInt row = Arow[pos];
        if (rowDeleted[row] || inQueue[row]) continue;
        if (rowsize[row] > kProbeMaxRowSize) continue;
        inQueue[row] = 1;
        queue.push_back(row);
      }
    };

    if (seedCol >= 0) {
      if (seedLb > seedUb + eps ||
          model->col_lower_[seedCol] > seedUb + eps ||
          model->col_upper_[seedCol] < seedLb - eps)
        return false;
      setOverlay(seedCol, std::max(seedLb, model->col_lower_[seedCol]),
                 std::min(seedUb, model->col_upper_[seedCol]));
      enqueueRowsOfCol(seedCol);
    }
    if (pinnedRow >= 0 && !inQueue[pinnedRow]) {
      inQueue[pinnedRow] = 1;
      queue.push_back(pinnedRow);
    }

    // Propagation: row sweeps interleaved with complementarity-pair rules
    // (a side provably positive under the assumption forces its partner to
    // zero under the assumption) -- the pair rules are where implications
    // between different pairs come from.
    bool pairRulesPending = true;
    while (pairRulesPending && probeBudget > 0) {
      ++complTiming.probeSweeps;
      ComplTimeScope rowScope(complTiming.probeRowT);
      for (size_t qi = 0; qi < queue.size() && probeBudget > 0; ++qi) {
        const HighsInt row = queue[qi];
        ++complTiming.probeRowPops;
        inQueue[row] = 0;
        const double rl =
            row == pinnedRow ? pinnedVal : model->row_lower_[row];
        const double ru =
            row == pinnedRow ? pinnedVal : model->row_upper_[row];
        if (rl == -kHighsInf && ru == kHighsInf) continue;

        nzBudget -= rowsize[row];
        probeBudget -= rowsize[row];

        // activity bounds under the overlay, with infinity counting
        HighsCDouble minAct = 0.0, maxAct = 0.0;
        HighsInt numInfMin = 0, numInfMax = 0;
        for (const HighsSliceNonzero& nz : getRowVector(row)) {
          const double l = colLb(nz.index());
          const double u = colUb(nz.index());
          const double a = nz.value();
          const double cmin = a > 0 ? a * l : a * u;
          const double cmax = a > 0 ? a * u : a * l;
          if (cmin == -kHighsInf)
            ++numInfMin;
          else
            minAct += cmin;
          if (cmax == kHighsInf)
            ++numInfMax;
          else
            maxAct += cmax;
        }

        if (numInfMin == 0 && ru != kHighsInf &&
            violated(double(minAct) - ru, ru))
          return false;
        if (numInfMax == 0 && rl != -kHighsInf &&
            violated(rl - double(maxAct), rl))
          return false;

        // column deductions from the row residuals
        if (numInfMin > 1 && numInfMax > 1) continue;
        for (const HighsSliceNonzero& nz : getRowVector(row)) {
          const HighsInt c = nz.index();
          const double a = nz.value();
          const double l = colLb(c);
          const double u = colUb(c);
          const double cmin = a > 0 ? a * l : a * u;
          const double cmax = a > 0 ? a * u : a * l;

          // residual min/max activity of the row without column c
          double resMin, resMax;
          if (numInfMin == 0)
            resMin = double(minAct - cmin);
          else if (numInfMin == 1 && cmin == -kHighsInf)
            resMin = double(minAct);
          else
            resMin = -kHighsInf;
          if (numInfMax == 0)
            resMax = double(maxAct - cmax);
          else if (numInfMax == 1 && cmax == kHighsInf)
            resMax = double(maxAct);
          else
            resMax = kHighsInf;

          double newLb = -kHighsInf, newUb = kHighsInf;
          if (a > 0) {
            if (ru != kHighsInf && resMin != -kHighsInf)
              newUb = (ru - resMin) / a;
            if (rl != -kHighsInf && resMax != kHighsInf)
              newLb = (rl - resMax) / a;
          } else {
            if (ru != kHighsInf && resMin != -kHighsInf)
              newLb = (ru - resMin) / a;
            if (rl != -kHighsInf && resMax != kHighsInf)
              newUb = (rl - resMax) / a;
          }

          // require a meaningful improvement before iterating (a strict
          // threshold: sub-percent tightenings cascade through dense blocks
          // at real cost and buy nothing downstream)
          bool improved = false;
          double lb2 = l, ub2 = u;
          if (newUb < ub2 - std::max(1000.0 * eps, 1e-2 * std::fabs(ub2)) ||
              (ub2 == kHighsInf && newUb != kHighsInf)) {
            ub2 = newUb;
            improved = true;
          }
          if (newLb > lb2 + std::max(1000.0 * eps, 1e-2 * std::fabs(lb2)) ||
              (lb2 == -kHighsInf && newLb != -kHighsInf)) {
            lb2 = newLb;
            improved = true;
          }
          if (!improved) continue;
          if (violated(lb2 - ub2, ub2)) return false;
          setOverlay(c, lb2, ub2);
          enqueueRowsOfCol(c);
        }
      }
      // Reset the residual inQueue flags (the unpopped tail left on budget
      // exhaustion; popped rows already cleared their own flag) instead of
      // the O(num_row) full fill.
      for (HighsInt r : queue) inQueue[r] = 0;
      queue.clear();

      // complementarity-pair rules under the overlay.  The s side is
      // measured as its residual from the pair's reference bound (see
      // ComplementarityPair); for the historic lower-side bv == 0
      // pairs both directions reduce to the old symmetric value rule.
      rowScope.stop();
      ComplTimeScope pairScope(complTiming.probePairT);
      pairRulesPending = false;
      auto applyPairRules = [&](const HighsLp::ComplementarityPair& pr) {
        ++complTiming.probePairRuleCalls;
        const HighsInt s = pr.first, lam = pr.second;
        if (colDeleted[s] || colDeleted[lam]) return true;
        const double bv = pr.bound_val;
        // residual lower bound under the overlay
        const bool sPos =
            (pr.at_upper ? bv - colUb(s) : colLb(s) - bv) > eps;
        const bool lamPos = colLb(lam) > eps;
        if (sPos && lamPos) return false;  // both positive: infeasible
        // residual provably positive -> lam = 0 under the assumption
        if (sPos && colUb(lam) > eps) {
          setOverlay(lam, colLb(lam), 0.0);
          enqueueRowsOfCol(lam);
          pairRulesPending = true;
        }
        // lam provably positive -> s pinned AT its reference bound
        const bool sResolved = pr.at_upper ? colLb(s) >= bv - eps
                                           : colUb(s) <= bv + eps;
        if (lamPos && !sResolved) {
          if (pr.at_upper)
            setOverlay(s, bv, colUb(s));
          else
            setOverlay(s, colLb(s), bv);
          enqueueRowsOfCol(s);
          pairRulesPending = true;
        }
        return true;
      };
      // Candidate-restricted ascending pass (see the pair-rule candidate
      // index above): seed the heap with the committed-bound firing set and
      // the pairs of every column overlaid so far, then feed it the pairs of
      // columns this sweep newly overlays -- but only those still AHEAD of
      // the cursor, which is exactly what the full ascending scan would have
      // reached.
      ++pairSweep;
      pairHeap.clear();
      auto pushPair = [&](HighsInt p) {
        if (pairSweepStamp[p] == pairSweep) return;
        pairSweepStamp[p] = pairSweep;
        pairHeap.push_back(p);
        std::push_heap(pairHeap.begin(), pairHeap.end(),
                       std::greater<HighsInt>());
      };
      auto pushColPairs = [&](HighsInt c, HighsInt after) {
        for (HighsInt i = pairAdjStart[c]; i != pairAdjStart[c + 1]; ++i)
          if (pairAdj[i] > after) pushPair(pairAdj[i]);
      };
      complTiming.probeStaticPushes += (int64_t)staticPairs.size();
      for (HighsInt p : staticPairs) pushPair(p);
      size_t touchedSeen = touched.size();
      for (size_t ti = 0; ti < touchedSeen; ++ti)
        pushColPairs(touched[ti], HighsInt{-1});
      while (!pairHeap.empty()) {
        std::pop_heap(pairHeap.begin(), pairHeap.end(),
                      std::greater<HighsInt>());
        const HighsInt p = pairHeap.back();
        pairHeap.pop_back();
        if (!applyPairRules(cpairs[p])) return false;
        // columns newly overlaid by this pair enter the same sweep, but only
        // with their pairs that the ascending scan has not passed yet
        for (; touchedSeen < touched.size(); ++touchedSeen)
          pushColPairs(touched[touchedSeen], p);
      }
      // row pairs: only the "row cannot bind -> dual zero" direction is
      // cheap to evaluate here; skip it (the main fixpoint pass covers it).
    }
    return true;
  };

  // Save the overlay of a finished probe so it can be intersected with the
  // other side's probe.
  std::vector<std::pair<HighsInt, std::pair<double, double>>> sideBounds;
  auto snapshotOverlay = [&]() {
    sideBounds.clear();
    sideBounds.reserve(touched.size());
    for (HighsInt c : touched)
      sideBounds.push_back({c, {probeLb[c], probeUb[c]}});
  };

  // Commit every bound that holds under both assumptions: the union of the
  // two branch feasible sets contains all complementarity-feasible points.
  auto commitIntersection = [&]() -> Result {
    for (const auto& side_entry : sideBounds) {
      const HighsInt c = side_entry.first;
      const auto& bA = side_entry.second;
      if (probeEpoch[c] != epoch) continue;  // not tightened on side B
      if (colDeleted[c]) continue;
      const double newUb = std::max(bA.second, probeUb[c]);
      const double newLb = std::min(bA.first, probeLb[c]);
      const double oldUb = model->col_upper_[c];
      const double oldLb = model->col_lower_[c];
      if (newUb < oldUb - std::max(1000.0 * eps, 1e-3 * std::fabs(oldUb)) ||
          (oldUb == kHighsInf && newUb != kHighsInf)) {
        // Pair-safe guard: skip a bound that would resolve a pair by pinning
        // a member at its resolving level -- 0 for duals and lower-side
        // members with bound_val 0, the reference bound in general (see the
        // note at the top of this function).
        auto pin = ubPinLevel.find(c);
        if (oldUb != kHighsInf &&
            pin != ubPinLevel.end() && newUb <= pin->second + eps &&
            model->col_lower_[c] >= pin->second - eps) {
          ++numPairSafeSkips;
          continue;  // historic flow: a declined pin skips the whole column
        }
        HPRESOLVE_CHECKED_CALL(changeColUpper(c, newUb));
        markProbeDirty(c);
        ++numCommits;
      }
      if (newLb > oldLb + std::max(1000.0 * eps, 1e-3 * std::fabs(oldLb)) ||
          (oldLb == -kHighsInf && newLb != -kHighsInf)) {
        // Mirror guard for the lb direction: raising an upper-side member's
        // lower bound onto its reference bound resolves that pair the same
        // way (unreachable before bound-aware pairs existed).
        auto pin = lbPinLevel.find(c);
        if (oldLb != -kHighsInf &&
            pin != lbPinLevel.end() && newLb >= pin->second - eps &&
            model->col_upper_[c] <= pin->second + eps) {
          ++numPairSafeSkips;
          continue;
        }
        HPRESOLVE_CHECKED_CALL(changeColLower(c, newLb));
        markProbeDirty(c);
        ++numCommits;
      }
    }
    return Result::kOk;
  };

  // Productivity budget: track a fruitless streak (probed pairs since the
  // last commit) and stop once it exceeds a generous cap.  Truncating probing
  // is always sound -- it only forgoes optional tightenings -- and productive
  // instances reset the streak on every commit, so they are never truncated.
  // (rationale + measurements: docs/internal/misc.md)
  constexpr int64_t kMaxFruitlessPairs = 2000;

  // Shared two-sided probe skeleton of the column-pair and row-pair loops
  // below.  Side A (dual = 0) and the side-B-infeasible commit are identical
  // for both pair kinds; the side-B assumption (probeSideB) and the
  // side-A-infeasible commit (commitSideA) are supplied by the caller.
  auto probePairAndCommit =
      [&](HighsInt lam_col, const std::function<bool()>& probeSideB,
          const std::function<Result()>& commitSideA) -> Result {
    // side A: dual = 0
    const bool feasA =
        probe(lam_col, model->col_lower_[lam_col], 0.0, -1, 0.0);
    if (feasA) snapshotOverlay();
    // side B: the pair's own reference-side assumption
    const bool feasB = probeSideB();

    if (!feasA && !feasB) return Result::kPrimalInfeasible;
    if (!feasA) {
      HPRESOLVE_CHECKED_CALL(commitSideA());
      ++numCommits;
    } else if (!feasB) {
      HPRESOLVE_CHECKED_CALL(changeColUpper(lam_col, 0.0));
      markProbeDirty(lam_col);
      ++numCommits;
    } else {
      HPRESOLVE_CHECKED_CALL(commitIntersection());
    }
    return Result::kOk;
  };

  // ---- column pairs ----
  int64_t fruitlessPairs = 0;
  for (size_t k = 0; k < model->bilevel_.pairs.size(); ++k) {
    if (nzBudget <= 0 || unproductive()) break;
    const auto& cpair = model->bilevel_.pairs[k];
    const HighsInt s_col = cpair.first;
    const HighsInt lam_col = cpair.second;
    if (colDeleted[s_col] || colDeleted[lam_col]) continue;
    if (complPrimalSideResolved(cpair) || complSideFixedAtZero(lam_col))
      continue;
    const HighsInt commitsBefore = numCommits;
    // The s-side assumption pins the column AT the pair's reference bound:
    // (bv, col_upper) for an upper-side pair, (col_lower, bv) otherwise --
    // the historic (col_lower, 0) for bound_val == 0.
    const double bv = cpair.bound_val;
    const double sPinLb = cpair.at_upper ? bv : model->col_lower_[s_col];
    const double sPinUb = cpair.at_upper ? model->col_upper_[s_col] : bv;

    HPRESOLVE_CHECKED_CALL(probePairAndCommit(
        lam_col,
        // side B: s side pinned at its reference bound
        [&]() { return probe(s_col, sPinLb, sPinUb, -1, 0.0); },
        // side A infeasible: the s side must sit at its reference bound
        [&]() {
          markProbeDirty(s_col);
          return cpair.at_upper ? changeColLower(s_col, bv)
                                : changeColUpper(s_col, bv);
        }));
    if (numCommits > commitsBefore)
      fruitlessPairs = 0;
    else if (++fruitlessPairs > kMaxFruitlessPairs)
      break;
  }

  // ---- row pairs ----
  fruitlessPairs = 0;
  for (size_t k = 0; k < model->bilevel_.row_pairs.size(); ++k) {
    if (nzBudget <= 0 || unproductive()) break;
    const auto& rpair = model->bilevel_.row_pairs[k];
    const HighsInt row = rpair.first;
    const HighsInt lam_col = rpair.second;
    if (rowDeleted[row] || colDeleted[lam_col]) continue;
    if (complSideFixedAtZero(lam_col)) continue;
    const HighsInt commitsBefore = numCommits;

    // The active side to probe is the pair's own reference side; its bound
    // is read live (see the fixpoint pass).  Finiteness is validation only.
    const double pinnedVal = rpair.at_upper ? model->row_upper_[row]
                                            : model->row_lower_[row];
    if (pinnedVal <= -kHighsInf || pinnedVal >= kHighsInf) continue;
    // Already pinned at this pair's side: resolved, nothing to probe (the
    // per-pair form of the historic isEquation skip).
    if (rpair.at_upper ? model->row_lower_[row] >= pinnedVal - eps
                       : model->row_upper_[row] <= pinnedVal + eps)
      continue;

    HPRESOLVE_CHECKED_CALL(probePairAndCommit(
        lam_col,
        // side B: row active
        [&]() { return probe(-1, 0.0, 0.0, row, pinnedVal); },
        // side A infeasible: the dual cannot vanish, so the row must bind at
        // the pair's side
        [&]() {
          pinRowActive(row, pinnedVal, rpair.at_upper);
          return Result::kOk;
        }));
    if (numCommits > commitsBefore)
      fruitlessPairs = 0;
    else if (++fruitlessPairs > kMaxFruitlessPairs)
      break;
  }

  if (numPairSafeSkips)
    highsLogDev(options->log_options, HighsLogType::kInfo,
                "Complementarity probing declined %d pair-resolving "
                "fixings (pair-safe)\n", (int)numPairSafeSkips);
  return Result::kOk;
}

}  // namespace presolve
