/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HPresolve written for Beers: the dual-side implied-bound tests,
// the capacity guards, the deferred equation reinserts, the column pair
// index, the dual-fixing exemption under complementarity and the loop time
// limit; with the counters of the complementarity presolve that the MIP log
// reports. The complementarity presolve is in PresolveComplTighten.cpp,
// PresolveComplRelease.cpp and PresolveComplProbing.cpp, the strong-duality
// template veto on merges in PresolveSdTemplateVeto.cpp. The forked
// beers/presolve/HPresolve.cpp keeps the upstream members.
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
#include "beers/mip/SdRootAggregate.h"
#include "io/HighsIO.h"
#include "lp_data/HConst.h"
#include "lp_data/HStruct.h"
#include "lp_data/HighsLpUtils.h"
#include "lp_data/HighsSolution.h"
#include "mip/HighsCliqueTable.h"
#include "mip/HighsImplications.h"
#include "mip/HighsMipSolverData.h"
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

using namespace beers::mip;

namespace presolve {

// Read once at load time, never written after: safe to read from any thread,
// and the hot paths (findNonzero, link/unlink) test it without touching the
// thread-local counters below.
const bool complTimingEnabled =
    beers::util::beers_env_on("BEERS_PRESOLVE_TIMING", false);

// One set of counters per thread: presolve runs concurrently on several
// threads (the PADM lanes' LP solves, sub-MIPs of the parallel tree), and a
// shared set was a data race.  Every reader -- the BEERS_PRESOLVE_TIMING
// report and complScratchFbbtCounts / complFreeDualCounts for the MIP log --
// reads the counters of the presolve that ran on its own thread.
thread_local ComplPresolveTiming complTiming;

// Per-fixing evidence log (stderr, original model indices via the postsolve
// stack) for the complementarity tighten rules; acceptance tooling for the
// scratch-FBBT certificates.
bool complFbbtLog() {
  static bool v = beers::util::beers_env_on("BEERS_COMPL_FBBT_LOG", false);
  return v;
}

void complScratchFbbtCounts(int64_t& calls, int64_t& budget_skips,
                            int64_t& dried_skips, int64_t& member_ub_commits,
                            int64_t& member_ub_suppressed) {
  calls = complTiming.tightenCalls;
  budget_skips = complTiming.fbbtSkipped;
  dried_skips = complTiming.fbbtDriedSkips;
  member_ub_commits = complTiming.memberUbCommits;
  member_ub_suppressed = complTiming.memberUbSuppressed;
}

void complFreeDualCounts(int64_t& ub_commits, int64_t& budget_skips,
                         double& secs) {
  ub_commits = complTiming.freeDualUbCommits;
  budget_skips = complTiming.freeDualBudgetSkips;
  secs = complTiming.freeDualPassT;
}

// "Bound redundant" for DUAL consumers.  isLowerImplied/isUpperImplied answer
// a primal question ("is the column bound implied by the rows?"), but
// modifyImpliedRowDualBound turns the answer into a statement about the SIGN
// OF A ROW DUAL by LP complementary slackness -- a dual reduction, unsound
// while complementarity is enforced by branching rather than by the LP (see
// hasComplementarity()).  A complementarity MEMBER must therefore never be
// reported redundant on the strength of a recorded implied bound; only a
// genuinely infinite hard bound counts.
//
// KEEP THIS GUARD EXPLICIT even though it is currently equivalent to the
// plain predicates (changeImplColLower/Upper refuse to record for members):
// the exclusion is the soundness statement; the recording block is merely
// why it costs nothing today.
// (rationale + measurements: docs/internal/misc.md)
bool HPresolve::isLowerImpliedForDual(HighsInt col) const {
  if (hasComplementarity() && isComplMember(col))
    return model->col_lower_[col] == -kHighsInf;
  return isLowerImplied(col);
}

bool HPresolve::isUpperImpliedForDual(HighsInt col) const {
  if (hasComplementarity() && isComplMember(col))
    return model->col_upper_[col] == kHighsInf;
  return isUpperImplied(col);
}

bool HPresolve::capacityGuard() const {
  return mipsolver != nullptr && !mipsolver->submip &&
         mipsolver->orig_model_ != nullptr &&
         !mipsolver->orig_model_->bilevel_.sd_capbound.links.empty();
}

bool HPresolve::capacityGuardKeepsCol(
    const HighsPostsolveStack& postsolve_stack, HighsInt col) const {
  if (!capacityGuard()) return false;
  const HighsInt orig = postsolve_stack.getOrigColIndex(col);
  const HighsInt firstDual =
      mipsolver->orig_model_->bilevel_.sd_capbound.orig_first_dual_col;
  // Only an untransformed PRIMAL column (leader or follower primal) may be
  // fixed by an objective argument: fixing it restricts primal columns only
  // (docs/sd_capacity_bound.md, class (P)).  A dual-block column (which
  // includes every link's h and u), a transformed column (shifted, scaled
  // or a merge of parallel columns, possibly of both blocks) and any column
  // when the block boundary is unknown are kept.
  return firstDual < 0 || orig < 0 || orig >= firstDual ||
         postsolve_stack.origColTransformed(orig);
}

void HPresolve::resetRowDualImpliedBoundsDerivedFromRowCols(HighsInt row) {
  // a row that gains a finite side loosens its dual bound from zero to
  // infinity; implied row dual bounds derived from the dual constraints of
  // the row's columns used the old dual bound and are reset
  for (const HighsSliceNonzero& nz : getRowVector(row))
    resetRowDualImpliedBoundsDerivedFromCol(nz.index());
}

void HPresolve::flushEquationReinserts() {
  if (pendingEqReinsert.empty()) return;
  for (HighsInt row : pendingEqReinsert) {
    if (row < 0 || row >= (HighsInt)eqReinsertPending.size()) continue;
    eqReinsertPending[row] = 0;
    // Replay the queued key, NOT the current rowsize, and do not re-test
    // isEquation/rowDeleted: those are properties of flush time, whereas the
    // eager path decided at re-key time.  A row deleted since it was queued
    // was erased from the set by markRowDeleted, which also reset its
    // iterator to end(), so the first test covers deletion; a row re-keyed
    // back to its stored size is caught by the second.  Both are no-ops here
    // exactly as they would be for the eager version.
    if (eqiters[row] == equations.end()) continue;
    if (eqiters[row]->first == pendingEqKey[row]) continue;
    if (complTimingEnabled) ++complTiming.nReinsertEqDone;
    equations.erase(eqiters[row]);
    eqiters[row] = equations.emplace(pendingEqKey[row], row).first;
  }
  pendingEqReinsert.clear();
}

void HPresolve::buildColPairIndex() {
  // Counting sort of the pair positions by member column: each list is
  // walked in order, so every column's positions come out ascending.  A pair
  // whose two members are the same column is listed once.
  const HighsInt numCol = model->num_col_;
  const auto& pairs = model->bilevel_.pairs;
  const auto& rowPairs = model->bilevel_.row_pairs;
  auto inRange = [&](HighsInt c) { return c >= 0 && c < numCol; };
  colPairStart.assign(numCol + 1, 0);
  for (const auto& pr : pairs) {
    if (inRange(pr.first)) ++colPairStart[pr.first + 1];
    if (pr.second != pr.first && inRange(pr.second))
      ++colPairStart[pr.second + 1];
  }
  for (HighsInt c = 0; c < numCol; ++c) colPairStart[c + 1] += colPairStart[c];
  colPairIndex.resize(colPairStart[numCol]);
  std::vector<HighsInt> next(colPairStart.begin(), colPairStart.end() - 1);
  for (HighsInt k = 0; k < (HighsInt)pairs.size(); ++k) {
    const auto& pr = pairs[k];
    if (inRange(pr.first)) colPairIndex[next[pr.first]++] = k;
    if (pr.second != pr.first && inRange(pr.second))
      colPairIndex[next[pr.second]++] = k;
  }
  colRowPairCount.assign(numCol, 0);
  for (const auto& pr : rowPairs)
    if (inRange(pr.second)) ++colRowPairCount[pr.second];
  colPairIndexValid = true;
}

// The dualFixing exemption under complementarity (see there): a column that
// is no pair member and appears in no pair row.
bool HPresolve::complDualFixExempt(HighsInt col) const {
  if (!options->bilevel_presolve_compl_dual_fixing || isComplMember(col))
    return false;
  for (HighsInt pos = colhead[col]; pos != -1; pos = Anext[pos])
    if (isComplRow(Arow[pos])) return false;
  return true;
}

bool HPresolve::treeStopped() const {
  return mipsolver != nullptr && mipsolver->stopRequested();
}

HPresolve::Result HPresolve::checkLoopTimeLimit(size_t iteration,
                                                size_t interval,
                                                const char* loop) {
  assert(interval > 0 && (interval & (interval - 1)) == 0);
  if ((iteration & (interval - 1)) != 0) return Result::kOk;
  if (checkTimeLimit() == Result::kOk) return Result::kOk;
  highsLogDev(options->log_options, HighsLogType::kInfo,
              "Presolve stopped at the time limit in %s\n", loop);
  return Result::kStopped;
}

}  // namespace presolve
