// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The integer cut phase of the root (bilevel_root_integer_cuts,
// beers/docs/solver_flow.md, "Integer cut phase"): the generic MIP
// separators and the complementarity cuts on a copy of the first root LP of
// a pair model with integer columns.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>

#include "beers/bnb/BranchAndBoundData.h"
#include "beers/util/det_effort.hpp"
#include "beers/util/log_layout.hpp"

using namespace beers::bnb;

namespace {
// Five rounds in a row without progress end the phase, as they end the root
// cut loop (rootCutLaneTailedOff); progress is 1 % of the lift so far.
constexpr HighsInt kStallRounds = 5;
constexpr double kProgressShare = 0.01;
// The phase's allowance in effort seconds, a safety cap: the stall ends the
// phase below it except on a few models with several 100 000 nonzeros.  No
// round starts beyond it.
constexpr double kPhaseEffort = 20.0;
// The effort seconds the phase may spend since its last progress, whatever the
// number of rounds.  It also bounds a single round, whose progress shows only
// at its end: once for the separators and once for the LP solves.  On a few
// models one round, or one LP solve with its cuts, would take minutes.
constexpr double kStallEffort = 5.0;
// The price of the separators' own work in LP work units per matrix entry they
// visit (CutSeparation::aggregatedEntries), fitted to the phase's wall time
// outside its LPs: 4 to 30 units per entry on phases of 0.1 to 40 s.
constexpr double kTicksPerEntry = 10.0;
}  // namespace

bool BranchAndBoundData::rootIntegerCutPhase(TreeWorker& worker) {
  // The rows of an LP copy refer to pool cuts the pool does not count for the
  // copy: giving up a copied cut row would free a cut the root LP holds, and
  // the next cut would take its slot.  So the phase starts only from an LP
  // without cuts.
  if (!mipsolver.options_mip_->bilevel_root_integer_cuts || mipsolver.submip ||
      numRestarts != 0 || integral_cols.empty() ||
      !mipsolver.model_->bilevel_.hasComplementarityPairs() ||
      mipsolver.orig_model_->bilevel_.sd_exact_rows ||
      getLp().numRows() != mipsolver.numRow() ||
      !getLp().scaledOptimal(getLp().getStatus()) ||
      getLp().getFractionalIntegers().empty())
    return false;
  const double time0 = mipsolver.timer_.read();
  const VariableDomain::BoundsSnapshot before(getDomain());
  const double start = getLp().getObjective();
  double reached = start;

  LpWorkTally& lp_work = counters_.solve_work.root_cuts;
  LpRelaxation lp(getLp());
  lp.setMipWorker(worker);
  lp.setProfiling(mipsolver.profiling_);
  lp.setWorkTally(&lp_work);
  lp.setObjectiveLimit(upper_limit);
  lp.setIterationLimit(std::max(10000, int(10 * avgrootlpiters)));
  const double max_ticks = kStallEffort * beers::util::det_ticks_per_sec();
  lp.setWorkDeadline(lp.effort() + max_ticks);
  LpRelaxation::Status status = lp.resolveLp();
  CutSeparation separation(worker, /*generic=*/true);
  separation.setLpRelaxation(&lp);
  separation.setRoundEntryLimit(int64_t(max_ticks / kTicksPerEntry));
  const auto effort = [&] {
    return (lp_work.total() +
            kTicksPerEntry * double(separation.aggregatedEntries())) /
           beers::util::det_ticks_per_sec();
  };
  HighsInt rounds = 0;
  HighsInt stalled = 0;
  double effort_at_progress = 0.0;
  bool infeasible = false;
  // The separators and the LP solves stop at the time limit, which loses the
  // round's bound, so no round starts that would end after it if it took as
  // long as the one before.
  double round_start = mipsolver.timer_.read();
  double round_time = 0.0;
  const auto endsInTime = [&] {
    const double now = mipsolver.timer_.read();
    round_time = now - round_start;
    round_start = now;
    return now + round_time < mipsolver.options_mip_->time_limit;
  };
  while (lp.scaledOptimal(status) && !lp.getFractionalIntegers().empty() &&
         stalled < kStallRounds &&
         effort() < std::min(kPhaseEffort, effort_at_progress + kStallEffort) &&
         endsInTime() && !checkLimits()) {
    lp.setWorkDeadline(lp.effort() + max_ticks);
    const HighsInt found = separation.separationRound(getDomain(), status);
    ++rounds;
    infeasible = status == LpRelaxation::Status::kInfeasible ||
                 getDomain().infeasible();
    if (infeasible) break;
    ++stalled;
    if (lp.unscaledDualFeasible(status)) {
      const double obj = lp.getObjective();
      if (obj > reached + std::max(1e-6 * std::max(1.0, std::fabs(obj)),
                                   kProgressShare * (obj - start))) {
        stalled = 0;
        effort_at_progress = effort();
      }
      reached = std::max(reached, obj);
    }
    if (found == 0) break;
  }
  if (lp.numRows() > mipsolver.numRow()) lp.removeCuts();
  // The copy took the domain's bound changes; the root LP has yet to.
  getDomain().listChangesSince(before);
  total_lp_iterations += lp.getNumLpIterations();
  sepa_lp_iterations += lp.getNumLpIterations();
  const double time = mipsolver.timer_.read() - time0;
  counters_.root_sep_time_ += time;
  if (mipsolver.model_->bilevel_.from_bilevel_driver()) {
    char result[64];
    if (infeasible)
      std::snprintf(result, sizeof(result), "%s",
                    upper_bound < kHighsInf ? "no better point" : "infeasible");
    else
      std::snprintf(result, sizeof(result), "objective %.6g",
                    (int)mipsolver.orig_model_->sense_ *
                        (reached + mipsolver.model_->offset_));
    char value[160];
    std::snprintf(value, sizeof(value), "%d round%s, %d cuts, %s", (int)rounds,
                  rounds == 1 ? "" : "s", (int)getCutPool().getNumCuts(),
                  result);
    highsLogUser(
        mipsolver.options_mip_->log_options, HighsLogType::kInfo, "%s",
        beers::util::log_row("Integer cuts",
                             std::string(value) + beers::util::log_paren(
                                 beers::util::log_secs(time)))
            .c_str());
  }
  if (infeasible) {
    updateLowerBound(std::min(kHighsInf, upper_bound));
    pruned_treeweight = 1.0;
    num_nodes += 1;
    num_leaves += 1;
    return true;
  }
  updateLowerBound(std::max(lower_bound, reached));
  return false;
}
