// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Members of Presolver for the complementarity bound tightening (the scratch
// FBBT certificates, the free-dual and member bound passes, the
// infeasibility prescan, the pair rules) and its tail, which runs the
// releases of PresolveComplRelease.cpp; and the timing switch, the
// per-thread counters and the evidence log switch of the complementarity
// presolve, with the counts the MIP log reports.
#include "beers/presolve/Presolver.h"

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
#include "beers/util/env_snapshot.h"
#include "beers/bnb/SdRootAggregate.h"
#include "io/HighsIO.h"
#include "lp_data/HConst.h"
#include "lp_data/HStruct.h"
#include "lp_data/HighsLpUtils.h"
#include "lp_data/HighsSolution.h"
#include "mip/HighsCliqueTable.h"
#include "mip/HighsImplications.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "mip/HighsObjectiveFunction.h"
#include "mip/MipTimer.h"
#include "beers/presolve/PostsolveStack.h"
#include "util/HFactor.h"
#include "util/HighsCDouble.h"
#include "util/HighsIntegers.h"
#include "util/HighsLinearSumBounds.h"
#include "util/HighsMemoryAllocation.h"
#include "util/HighsSplay.h"
#include "util/HighsUtils.h"
#include "beers/presolve/PresolveTiming.h"
#include "beers/presolve/PresolverInternal.h"

using namespace beers::bnb;

// Cumulative wall time spent in complementarityBoundTighten across a presolve
// run (the "complementarity presolve" work, interleaved with the generic
// rounds). Global scope (like the other cross-TU profiling globals) so the MIP
// driver can read + reset it to report the presolve timing split.  One per
// thread, like complTiming: presolves on other threads (PADM lanes,
// sub-MIPs) must not add to the MIP driver's measurement or race with it.
thread_local double presolver_compl_time_global = 0.0;

namespace presolve {

namespace {
// Certificate strength of complementarityBoundTighten (component C2 of the
// lower-level presolve spec, beers/docs/ll_presolve_spec.md): number
// of scratch interval-tightening (FBBT) rounds run over local copies of the
// hard bounds before the pair rules of each tighten call.  0 restores the
// pre-C2 one-level residual certificates exactly (and skips the scratch pass
// entirely).  BEERS_COMPL_FBBT_ROUNDS, default 2, read once per solve.
HighsInt complFbbtRounds() {
  return (HighsInt)beers::util::env_snapshot().compl_fbbt_rounds;
}

// Work budget for the scratch FBBT pass, in matrix-nonzero visits per
// tighten call (the pass costs ~(2K+1)*nnz visits: K activity passes,
// K tighten passes, one final activity pass).  Above the budget the pass is
// skipped and the pair rules fall back to the one-level certificates, so
// huge models never pay for it.
constexpr double kComplFbbtBudget = 1e8;

// Commit hygiene for the finite dual upper bounds the scratch pass hands
// over as HARD bounds (complFreeDualUbPass, complementarityBoundTighten): a
// cap above which a "finite" bound is numerical noise rather than
// information.  The bound is committed as computed, with no outward margin,
// like the implied bounds of presolve and domain propagation.  An interval
// bound carries only the rounding error of its row sums, of order 1e-16
// times the magnitude of the terms, divided by the coefficient of the column.
// Over the curated benchmark set that is at most 2e-13 absolute; with a
// coefficient of 1e-8 it can exceed the feasibility tolerance, so the
// certificate tests read the bound with its error (ComplScratchBounds::ubErr).
// The committed value stays without it, because a margined bound
// is not a value for the multiplier: a reduction that later
// fixes the dual at it, or derives another bound from it, leaves the
// strong-duality block a folded multiplier that misses the exact one by the
// margin, and rows of margin-sized coefficients (ll_presolve_spec.md, C3).
constexpr double kComplMemberUbCap = 1e14;
// A commit that improves the hard bound by less than this (relative) is
// still made, but does not count as progress: fastPresolveLoop must not be
// re-entered for floating-point dust.
constexpr double kComplMemberUbProgressTol = 1e-6;

// The largest relative error of one rounded operation, 2^-53.
constexpr double kUnitRoundoff = std::numeric_limits<double>::epsilon() / 2;
// The error assumed in a finite hard bound: a unit or two in the last place.
// Presolve computes such bounds too, and one operation puts them that far off.
inline double hardBoundError(double bound) {
  return std::fabs(bound) < kHighsInf ? 4.0 * kUnitRoundoff * std::fabs(bound)
                                      : 0.0;
}
}  // namespace

// --- C2 scratch fixpoint FBBT ----------------------------------------------
// Local (never committed) bound arrays over ALL non-deleted columns,
// members included, seeded from the committed hard bounds, plus per-row
// activity bounds from the scratch bounds.  impliedRowBounds is NOT used
// for this pass: it tracks committed/implied state and by design carries
// nothing for members.
void Presolver::complScratchFbbt(ComplScratchBounds& scratch) {
  // The scratch object is reused across calls (member scratch): reset the
  // validity flag so a call that skips the pass leaves it invalid, exactly
  // like a freshly constructed instance.
  scratch.valid = false;
  const HighsInt fbbtRounds = complFbbtRounds();
  if (fbbtRounds > 0 && complState_.fbbtDried) ++complTiming.fbbtDriedSkips;
  if (fbbtRounds > 0 && !complState_.fbbtDried) {
    // Per-call work limit: the pass visits each nonzero once per activity
    // pass (K + 1 of them) and once per tighten round (K), so huge models
    // skip it and keep the cheap one-level certificates.
    const double estWork = (2.0 * fbbtRounds + 1.0) * (double)numNonzeros();
    if (estWork > kComplFbbtBudget) {
      ++complTiming.fbbtSkipped;
    } else {
      const double fbbtStart = complTimingEnabled ? complTiming.now() : 0.0;
      scratch.valid = true;
      complScratchFbbtRounds(scratch, fbbtRounds, nullptr);
      complTiming.fbbtRounds += fbbtRounds;
      if (complTimingEnabled)
        complTiming.fbbt += complTiming.now() - fbbtStart;
    }
  }
}

// The interval rounds of the scratch pass (no budget, latch or timing):
// seed the scratch box from the committed hard bounds, run `rounds` rounds
// of row-based tightening over `rows` (nullptr = every row, in index order),
// then one final activity pass.  With a row list only the listed rows'
// activities are computed (the others keep whatever the arrays held), so a
// caller passing one may read nothing but scratch.lb/ub.
void Presolver::complScratchFbbtRounds(ComplScratchBounds& scratch,
                                       HighsInt rounds,
                                       const std::vector<HighsInt>* rows) {
  scratch.lb = model->col_lower_;
  scratch.ub = model->col_upper_;
  scratch.lbErr.resize(model->num_col_);
  scratch.ubErr.resize(model->num_col_);
  for (HighsInt col = 0; col < model->num_col_; ++col) {
    scratch.lbErr[col] = hardBoundError(scratch.lb[col]);
    scratch.ubErr[col] = hardBoundError(scratch.ub[col]);
  }
  scratch.actLoErr.resize(model->num_row_);
  scratch.actHiErr.resize(model->num_row_);
  scratch.actLo.resize(model->num_row_);
  scratch.actHi.resize(model->num_row_);
  scratch.nInfLo.resize(model->num_row_);
  scratch.nInfHi.resize(model->num_row_);
  const HighsInt numIter =
      rows ? static_cast<HighsInt>(rows->size()) : model->num_row_;

  auto computeScratchActivities = [&]() {
    for (HighsInt it = 0; it < numIter; ++it) {
      const HighsInt row = rows ? (*rows)[it] : it;
      if (rowDeleted[row]) {
        // Keep deleted-row entries at the values a freshly resized
        // vector would hold (the arrays are reused across calls).
        scratch.actLo[row] = 0.0;
        scratch.actHi[row] = 0.0;
        scratch.actLoErr[row] = 0.0;
        scratch.actHiErr[row] = 0.0;
        scratch.nInfLo[row] = 0;
        scratch.nInfHi[row] = 0;
        continue;
      }
      double lo = 0.0, hi = 0.0;
      // Sums of the magnitudes of the terms and of the errors they carry over
      // from the bounds.
      double loMag = 0.0, hiMag = 0.0, loErr = 0.0, hiErr = 0.0;
      auto addTerm = [](double term, double err, double& sum, double& mag,
                        double& sumErr) {
        sum += term;
        mag += std::fabs(term);
        sumErr += err;
      };
      HighsInt nInfLo = 0, nInfHi = 0;
      for (const HighsSliceNonzero& nz : getRowVector(row)) {
        const double val = nz.value();
        const double lb = scratch.lb[nz.index()];
        const double ub = scratch.ub[nz.index()];
        const double lbErr = std::fabs(val) * scratch.lbErr[nz.index()];
        const double ubErr = std::fabs(val) * scratch.ubErr[nz.index()];
        if (val > 0) {
          if (ub == kHighsInf)
            ++nInfHi;
          else
            addTerm(val * ub, ubErr, hi, hiMag, hiErr);
          if (lb == -kHighsInf)
            ++nInfLo;
          else
            addTerm(val * lb, lbErr, lo, loMag, loErr);
        } else {
          if (lb == -kHighsInf)
            ++nInfHi;
          else
            addTerm(val * lb, lbErr, hi, hiMag, hiErr);
          if (ub == kHighsInf)
            ++nInfLo;
          else
            addTerm(val * ub, ubErr, lo, loMag, loErr);
        }
      }
      // A sum of n rounded products is off by at most about (n + 1) roundings
      // of the sum of the magnitudes; one more each for the coefficients and
      // for the term a residual takes out again.
      const double roundings = (rowsize[row] + 3) * kUnitRoundoff;
      scratch.actLoErr[row] = loErr + roundings * loMag;
      scratch.actHiErr[row] = hiErr + roundings * hiMag;
      scratch.actLo[row] = lo;
      scratch.actHi[row] = hi;
      scratch.nInfLo[row] = nInfLo;
      scratch.nInfHi[row] = nInfHi;
    }
  };

  // A bound (side - residual) / val with its error: that of the residual and
  // of the two operations.  The bound of an integer column is rounded inward
  // to an integer, across the error where that exceeds the tolerance, and is
  // exact from there on.
  auto boundError = [](double side, double residual, double residualErr,
                       double val, double bound) {
    return (residualErr +
            kUnitRoundoff * (std::fabs(side) + std::fabs(residual))) /
               std::fabs(val) +
           kUnitRoundoff * std::fabs(bound);
  };
  auto tightenUb = [&](HighsInt col, double bound, double err) {
    if (model->integrality_[col] != HighsVarType::kContinuous) {
      bound = std::floor(bound + std::max(primal_feastol, err));
      err = 0.0;
    }
    if (bound < scratch.ub[col]) {
      scratch.ub[col] = bound;
      scratch.ubErr[col] = err;
    }
  };
  auto tightenLb = [&](HighsInt col, double bound, double err) {
    if (model->integrality_[col] != HighsVarType::kContinuous) {
      bound = std::ceil(bound - std::max(primal_feastol, err));
      err = 0.0;
    }
    if (bound > scratch.lb[col]) {
      scratch.lb[col] = bound;
      scratch.lbErr[col] = err;
    }
  };

  for (HighsInt round = 0; round < rounds; ++round) {
    computeScratchActivities();
    for (HighsInt it = 0; it < numIter; ++it) {
      const HighsInt row = rows ? (*rows)[it] : it;
      if (rowDeleted[row]) continue;
      const double rl = model->row_lower_[row];
      const double ru = model->row_upper_[row];
      if (rl == -kHighsInf && ru == kHighsInf) continue;
      for (const HighsSliceNonzero& nz : getRowVector(row)) {
        const HighsInt col = nz.index();
        const double val = nz.value();
        // The column's own contribution to each activity side, from its
        // CURRENT scratch bounds.  The stored activities are from the
        // round start (bounds are tightened in place), which keeps the
        // residuals conservative: a stale activity over-covers, and a
        // bound that is infinite now was infinite at the round start
        // (bounds only shrink), so the n_inf accounting below never
        // under-counts the remaining infinite contributors.
        double cHi, cLo;
        bool cHiInf, cLoInf;
        if (val > 0) {
          cHiInf = scratch.ub[col] == kHighsInf;
          cHi = cHiInf ? 0.0 : val * scratch.ub[col];
          cLoInf = scratch.lb[col] == -kHighsInf;
          cLo = cLoInf ? 0.0 : val * scratch.lb[col];
        } else {
          cHiInf = scratch.lb[col] == -kHighsInf;
          cHi = cHiInf ? 0.0 : val * scratch.lb[col];
          cLoInf = scratch.ub[col] == kHighsInf;
          cLo = cLoInf ? 0.0 : val * scratch.ub[col];
        }
        // Residual activity of the OTHER columns: finite only when no
        // other contributor is infinite.
        const double resMax = scratch.nInfHi[row] == 0
                                  ? scratch.actHi[row] - cHi
                              : (scratch.nInfHi[row] == 1 && cHiInf)
                                  ? scratch.actHi[row]
                                  : kHighsInf;
        const double resMin = scratch.nInfLo[row] == 0
                                  ? scratch.actLo[row] - cLo
                              : (scratch.nInfLo[row] == 1 && cLoInf)
                                  ? scratch.actLo[row]
                                  : -kHighsInf;
        if (ru != kHighsInf && resMin != -kHighsInf) {
          const double bound = (ru - resMin) / val;
          const double err =
              boundError(ru, resMin, scratch.actLoErr[row], val, bound);
          if (val > 0)
            tightenUb(col, bound, err);
          else
            tightenLb(col, bound, err);
        }
        if (rl != -kHighsInf && resMax != kHighsInf) {
          const double bound = (rl - resMax) / val;
          const double err =
              boundError(rl, resMax, scratch.actHiErr[row], val, bound);
          if (val > 0)
            tightenLb(col, bound, err);
          else
            tightenUb(col, bound, err);
        }
        // Crossed scratch bounds (empty box) are left as they are: they
        // mean the feasible set is empty, every certificate below is
        // vacuously sound, and the resulting commits reach the existing
        // infeasibility detection inside changeColUpper -- no new commit
        // path is introduced here.
      }
    }
  }
  // Final activity recompute so the row-pair tests below see activities
  // of the fully tightened scratch bounds.
  computeScratchActivities();
}

void Presolver::pinRowActive(HighsInt row, double bound_val, bool at_upper) {
  if (at_upper)
    model->row_lower_[row] = bound_val;
  else
    model->row_upper_[row] = bound_val;
  // the row is an equality now: drop the inequality's dual sign claim
  // (freeing both sides is always sound; the claim would be invalid
  // when the pin comes from the complementarity certificate)
  changeRowDualLower(row, -kHighsInf);
  changeRowDualUpper(row, kHighsInf);
  markChangedRow(row);
  // a newly created equation must enter the equation set
  // (reinsertEquation only handles rows that are already in it)
  if (eqiters[row] == equations.end())
    eqiters[row] = equations.emplace(rowsize[row], row).first;
}

// Live row scale (max abs coefficient of the row's CURRENT nonzero set),
// needed to margin the certificates the same way VariableDomain::
// propagateComplementarity margins its node-level row-pair certificates
// (docs/propagation_hardening.md, "Audit findings", item 1).  Recomputed
// here because presolve rewrites rows as it runs.  Caching per row (in the
// caller-owned rowScaleCache) is safe within one tighten call: every fixing
// committed there is bound-only, so a surviving row keeps its coefficients, and
// deleted rows are skipped by the rowDeleted checks at every call site
// before this helper is consulted.  Returns the margin
// eps * max(1, 10 * row_scale).
double Presolver::complCertMargin(
    HighsInt row, std::unordered_map<HighsInt, double>& rowScaleCache) const {
  double scale;
  auto it = rowScaleCache.find(row);
  if (it != rowScaleCache.end()) {
    scale = it->second;
  } else {
    double maxabsval = 0.0;
    for (const HighsSliceNonzero& nz : getRowVector(row))
      maxabsval = std::max(maxabsval, std::abs(nz.value()));
    scale = std::max(1.0, maxabsval);
    rowScaleCache.emplace(row, scale);
  }
  return primal_feastol * std::max(1.0, 10.0 * scale);
}

// Fresh implied bounds of a column from the rows it appears in, using only
// committed hard bounds of the other columns (Orig variants).  When the
// scratch pass ran, lb/ub are additionally seeded from the scratch bounds
// (clamped with the live hard bounds, which commits made during the
// pair-rule fixpoint may have tightened further); lbHard/ubHard carry the
// scratch-free (pre-C2) certificate alongside, so callers can attribute a
// firing to the scratch pass for the dry-out latch.
//
// NOTE on the scratch floor (`lb = max(lb, scratch.lb[col] - ...)` below): it
// carries its own ROUNDING error (ComplScratchBounds::lbErr) and no margin of
// the size of the tolerance.  The rounding error is needed: divided by a
// small coefficient it exceeds the tolerance.  With 5e-8 y <= x and a follower
// cost of 300 on y, the last place of 300 becomes a "positive" lower bound of
// 1e-6 on the row's dual, and the row would be pinned active.  Leaving out the
// other margin is a MEASURED decision, not just a modelling one.
// scratch.lb/ub are the result of multi-round chained propagation through
// DIFFERENT rows, a recurrence with no fixpoint and no defensible per-round
// bound on what violations within the tolerance add up to; everything else in
// complementarityBoundTighten reads a SINGLE row's activity or one-hop
// residual and is margined below.  Adding even the smallest margin of the
// complCertMargin family to the floor flips ALL 262403 scratch-only
// col-slack-zero commits on the curated set (their decisive residual is
// exactly 0.0 and the minimum margin is 10x the rule's eps), while flipping
// nothing else -- it would delete the dominant rule, not harden it.
// (measured amplification: docs/propagation_hardening.md, "Scratch-floor
// margin")
void Presolver::complFreshImpliedBounds(
    HighsInt col, const ComplScratchBounds& scratch,
    std::unordered_map<HighsInt, double>& rowScaleCache, double& lb,
    double& ub, double& lbHard, double& ubHard) {
  lb = model->col_lower_[col];
  ub = model->col_upper_[col];
  if (scratch.valid) {
    lb = std::max(lb, scratch.lb[col] - scratch.lbErr[col]);
    ub = std::min(ub, scratch.ub[col] + scratch.ubErr[col]);
  }
  lbHard = model->col_lower_[col];
  ubHard = model->col_upper_[col];
  for (HighsInt pos = colhead[col]; pos != -1; pos = Anext[pos]) {
    const HighsInt row = Arow[pos];
    const double val = Avalue[pos];
    if (rowDeleted[row]) continue;
    const double rowLower = model->row_lower_[row];
    const double rowUpper = model->row_upper_[row];
    // Outward margin for this one-hop candidate: the residual sum
    // amplifies feastol-level errors in the row's OTHER members by their
    // coefficients (row_scale), and dividing by val amplifies again when
    // val is small relative to them -- the textbook big-M shape the module
    // doc's intro warns about. Same margin family as the node-level
    // certificate (feastol * max(1, 10*row_scale)), scaled by 1/|val|
    // because this candidate is a per-column bound rather than a row
    // activity.
    const double margin = complCertMargin(row, rowScaleCache) / std::fabs(val);
    if (val > 0) {
      if (rowLower != -kHighsInf) {
        const double resMax =
            impliedRowBounds.getResidualSumUpperOrig(row, col, val);
        if (resMax < kHighsInf) {
          const double cand = (rowLower - resMax) / val - margin;
          lb = std::max(lb, cand);
          lbHard = std::max(lbHard, cand);
        }
      }
      if (rowUpper != kHighsInf) {
        const double resMin =
            impliedRowBounds.getResidualSumLowerOrig(row, col, val);
        if (resMin > -kHighsInf) {
          const double cand = (rowUpper - resMin) / val + margin;
          ub = std::min(ub, cand);
          ubHard = std::min(ubHard, cand);
        }
      }
    } else {
      if (rowUpper != kHighsInf) {
        const double resMin =
            impliedRowBounds.getResidualSumLowerOrig(row, col, val);
        if (resMin > -kHighsInf) {
          const double cand = (rowUpper - resMin) / val - margin;
          lb = std::max(lb, cand);
          lbHard = std::max(lbHard, cand);
        }
      }
      if (rowLower != -kHighsInf) {
        const double resMax =
            impliedRowBounds.getResidualSumUpperOrig(row, col, val);
        if (resMax < kHighsInf) {
          const double cand = (rowLower - resMax) / val + margin;
          ub = std::min(ub, cand);
          ubHard = std::min(ubHard, cand);
        }
      }
    }
  }
}

// bilevel_presolve_compl_prescan (default ON): up-front complementarity
// infeasibility prescan.  Off restores the pre-prescan behaviour exactly
// (the pass is read-only, so off == on on every feasible model).

// BEERS_DEBUG_PRESCAN: print the certificate whenever the prescan fires.
static bool complPrescanLog() {
  static const bool v = beers::util::beers_env_on("BEERS_DEBUG_PRESCAN", false);
  return v;
}

// ---------------------------------------------------------------------------
// Up-front complementarity infeasibility prescan.
//
// PROOF.  A column pair (s, lambda) with reference bound bv and side
// at_upper states  residual(s) * lambda == 0  with residual(s) >= 0,
// lambda >= 0, where residual(s) = at_upper ? bv - value(s)
//                                           : value(s) - bv.
// complFreshImpliedBounds derives, from the current hard column boxes by
// ONE-HOP row residual arithmetic carrying the standard scale-aware outward
// margin (complCertMargin), bounds valid at every feasible point of the
// linear relaxation -- hence at every feasible point of the complementarity
// problem, which is a subset of it.  If those bounds give
//        residual(s) >= r_lb > eps   AND   lambda >= lb_l > eps,
// then residual(s) * lambda > 0 at every feasible point, so there is none:
// the model is infeasible.  Row pairs use the row's tracked activity bounds
// (getSumUpper/getSumLower, same margin) as the residual certificate, which
// is the certificate the tighten fixpoint's `nonbinding` rule already uses.
//
// This conjunction is exactly what the tighten fixpoint's two one-sided
// rules each see half of ("residual provably positive => lambda := 0";
// "lambda provably positive => pin s at bv"): the fixpoint commits the first
// and only reaches the contradiction once that commit has propagated into
// some row's activity bounds -- and it only runs at all AFTER
// initialRowAndColPresolve, the single most expensive pass on dense KKT
// models.  The prescan runs before it and returns immediately.
//
// READ-ONLY BY CONSTRUCTION: no changeCol*/changeRow*/postsolve call, no
// bound write, no deletion.  A run in which it does not fire is therefore
// bit-identical to a run without it -- the only observable difference is the
// verdict on models it proves infeasible.
//
// Cheap side first: lambda's implied lower bound is scanned before the
// primal side, so the (much more common) pairs with a vacuous dual bound
// cost one column scan rather than two.
// --- Early free-dual upper bounds (C3's free-dual half) --------------------
// The follower's FREE duals -- lambda_r of the '=' LL rows, published by the
// front end as BilevelAnnotations::follower_free_duals -- belong to no
// complementarity pair, so commitMemberUb never bounds them.  The front
// end's former stationarity FBBT (C3) did, and on instances whose follower
// stationarity system is infeasible on its own (square47_50_50,
// square41_50_50) those bounds are what let complInfeasiblePrescan prove
// Infeasible BEFORE initialRowAndColPresolve, the most expensive pass on a
// dense KKT model.  Committing them inside complementarityBoundTighten is
// too late for that (it runs after the sweep), hence this pass, placed
// right before the prescan.
//
// SCOPE: the scratch interval rounds run over the rows that contain an
// annotated free dual only (the stationarity rows they sit in), so the cost
// is that block's nonzeros, not the whole model's (27.5M nonzeros on
// square47_50_50 -- over the full pass's budget -- vs 175k).  K is the same
// BEERS_COMPL_FBBT_ROUNDS (default 2; 0 disables this pass too), and the
// same work budget applies to the SCOPED nonzeros.
//
// COMMIT: finite scratch upper bounds, hard, tighten-only, with C3's cap
// and no margin, clamped to the column's lb.  Unlike commitMemberUb there
// is NO "<= eps" skip: for a member that band belongs to the lambda := 0
// rule, which fixes the dual and retires its pair; a free dual has no pair
// and no rule owns the band, so skipping it would drop exactly the bounds
// that matter (every one of the 43 on square47_50_50 is ub = 0).
//
// WHO IS NEVER TOUCHED: bound duals (mu).  The list holds row duals only,
// so the FIXED-side mu of a duality-fixed follower variable (lb = 0, the one
// multiplier that absorbs that variable's reduced cost and must stay free
// above: the fast0507_0_100 / vpphard_50_50 false-Infeasible class) is
// excluded by construction.  The "primal side resolved" skip of the member
// commit is moot here: a free dual has no pair, hence no primal side.
//
// Validity: scratch bounds hold at every feasible point of the model this
// presolve run was handed (the pass runs before any of its reductions), so
// each committed bound is a valid inequality there; the annotation only
// selects which ones to keep.
Presolver::Result Presolver::complFreeDualUbPass(
    PostsolveStack& postsolve_stack) {
  // Part of the complementarity tightening (bilevel_presolve_compl_tightening).
  if (!options->bilevel_presolve_compl_tightening) return Result::kOk;
  if (complState_.freeDualOrig.empty()) return Result::kOk;
  if (!model->bilevel_.hasComplementarityPairs())
    return Result::kOk;
  const HighsInt rounds = complFbbtRounds();
  if (rounds <= 0) return Result::kOk;
  const double t0 = complTiming.now();
  const HighsInt numOrig =
      static_cast<HighsInt>(complState_.freeDualOrig.size());

  // Live annotated columns, mapped through the cumulative postsolve stack
  // (valid in every presolve round, restarts included).
  std::vector<HighsInt> cols;
  for (HighsInt col = 0; col < model->num_col_; ++col) {
    if (colDeleted[col] || isComplMember(col)) continue;
    const HighsInt oc = postsolve_stack.getOrigColIndex(col);
    if (oc >= 0 && oc < numOrig && complState_.freeDualOrig[oc])
      cols.push_back(col);
  }
  if (cols.empty()) return Result::kOk;

  // Scope: every row an annotated column appears in, in index order.
  std::vector<uint8_t> inScope(model->num_row_, 0);
  for (const HighsInt col : cols)
    for (const HighsSliceNonzero& nz : getColumnVector(col))
      inScope[nz.index()] = 1;
  std::vector<HighsInt> rows;
  double scopedNnz = 0.0;
  for (HighsInt row = 0; row < model->num_row_; ++row)
    if (inScope[row] && !rowDeleted[row]) {
      rows.push_back(row);
      scopedNnz += rowsize[row];
    }
  if ((2.0 * rounds + 1.0) * scopedNnz > kComplFbbtBudget) {
    ++complTiming.freeDualBudgetSkips;
    complTiming.freeDualPassT += complTiming.now() - t0;
    return Result::kOk;
  }

  ComplScratchBounds scratch;
  complScratchFbbtRounds(scratch, rounds, &rows);

  HighsInt committed = 0;
  for (const HighsInt col : cols) {
    const double s = scratch.ub[col];
    if (!(s < kHighsInf) || s > kComplMemberUbCap) continue;
    const double newUb = std::max(s, model->col_lower_[col]);
    if (!(newUb < model->col_upper_[col])) continue;
    PRESOLVER_CHECKED_CALL(changeColUpper(col, newUb));
    ++committed;
  }
  complTiming.freeDualUbCommits += committed;
  complTiming.freeDualPassT += complTiming.now() - t0;
  return Result::kOk;
}

Presolver::Result Presolver::complInfeasiblePrescan() {
  if (!options->bilevel_presolve_compl_prescan) return Result::kOk;
  if (!model->bilevel_.hasComplementarityPairs())
    return Result::kOk;
  const double eps = primal_feastol;
  // Deliberately INVALID scratch: the prescan uses only the one-hop
  // certificates, never the multi-round chained scratch bounds, which carry
  // their rounding error but no margin of the size of the tolerance (a
  // documented open gap, see complFreshImpliedBounds).
  ComplScratchBounds noScratch;
  noScratch.valid = false;
  std::unordered_map<HighsInt, double> rowScaleCache;
  double lb_l, ub_l, lbHard_l, ubHard_l;
  double lb_s, ub_s, lbHard_s, ubHard_s;

  for (const auto& pair : model->bilevel_.pairs) {
    const HighsInt s_col = pair.first, lam_col = pair.second;
    if (s_col < 0 || s_col >= model->num_col_) continue;
    if (lam_col < 0 || lam_col >= model->num_col_) continue;
    if (colDeleted[s_col] || colDeleted[lam_col]) continue;
    // pair already resolved on the dual side (same skip as the fixpoint)
    if (model->col_upper_[lam_col] <= eps) continue;
    complFreshImpliedBounds(lam_col, noScratch, rowScaleCache, lb_l, ub_l,
                            lbHard_l, ubHard_l);
    if (!(lb_l > eps)) continue;  // dual not provably positive
    complFreshImpliedBounds(s_col, noScratch, rowScaleCache, lb_s, ub_s,
                            lbHard_s, ubHard_s);
    const double r_lb = pair.at_upper ? pair.bound_val - ub_s
                                      : lb_s - pair.bound_val;
    if (r_lb > eps) {
      if (complPrescanLog())
        fprintf(stderr,
                "[compl-prescan] FIRE colpair s=%d lam=%d at_upper=%d bv=%g "
                "r_lb=%g lam_lb=%g s_box=[%g,%g] lam_box=[%g,%g]\n",
                (int)s_col, (int)lam_col, (int)pair.at_upper, pair.bound_val,
                r_lb, lb_l, model->col_lower_[s_col], model->col_upper_[s_col],
                model->col_lower_[lam_col], model->col_upper_[lam_col]);
      return Result::kPrimalInfeasible;
    }
  }

  for (const auto& pair : model->bilevel_.row_pairs) {
    const HighsInt row = pair.first, lam_col = pair.second;
    if (row < 0 || row >= model->num_row_) continue;
    if (lam_col < 0 || lam_col >= model->num_col_) continue;
    if (rowDeleted[row] || colDeleted[lam_col]) continue;
    if (model->col_upper_[lam_col] <= eps) continue;  // already resolved
    const double bv =
        pair.at_upper ? model->row_upper_[row] : model->row_lower_[row];
    if (bv <= -kHighsInf || bv >= kHighsInf) continue;
    complFreshImpliedBounds(lam_col, noScratch, rowScaleCache, lb_l, ub_l,
                            lbHard_l, ubHard_l);
    if (!(lb_l > eps)) continue;
    const double margin = complCertMargin(row, rowScaleCache);
    const bool nonbinding =
        pair.at_upper
            ? impliedRowBounds.getSumUpper(row) < bv - margin
            : impliedRowBounds.getSumLower(row) > bv + margin;
    if (nonbinding) {
      if (complPrescanLog())
        fprintf(stderr,
                "[compl-prescan] FIRE rowpair row=%d lam=%d at_upper=%d bv=%g "
                "sumLo=%g sumUp=%g margin=%g lam_lb=%g\n",
                (int)row, (int)lam_col, (int)pair.at_upper, bv,
                (double)impliedRowBounds.getSumLower(row),
                (double)impliedRowBounds.getSumUpper(row), margin, lb_l);
      return Result::kPrimalInfeasible;
    }
  }

  return Result::kOk;
}

Presolver::Result Presolver::complementarityBoundTighten(
    PostsolveStack& postsolve_stack) {
  // Accumulate this call's wall time on every return path.
  struct ComplTimeGuard {
    std::chrono::steady_clock::time_point t0 =
        std::chrono::steady_clock::now();
    ~ComplTimeGuard() {
      presolver_compl_time_global +=
          std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
              .count();
    }
  } _compl_time_guard;
  if (!options->bilevel_presolve_compl_tightening)
    return complementarityReleaseTail(postsolve_stack);
  const double eps = primal_feastol;

  // Complementarity bound tightening over the registered pairs, iterated to a
  // fixpoint.  All certificates are *fresh* interval arithmetic over the
  // current committed hard bounds -- never the stored implied bounds
  // (implColLower/Upper), which are soft, may be stale, and are not
  // maintained for members at all.
  //
  // Deductions per pair (s, lam), all sound for the complementarity problem:
  //   1. a side provably zero      -> commit it (pure primal certificate);
  //   2. a side provably positive  -> the partner must be zero;
  //   3. row pairs: residual provably positive (row can never bind) -> dual
  //      is zero; residual provably zero or dual provably positive -> pin the
  //      row active (equality), which resolves the pair.
  // Every fixing shrinks a hard bound, which strengthens the residual bounds
  // of the remaining pairs -- hence the fixpoint loop.
  //
  // Scratch fixpoint (spec component C2): before the pair-rule
  // fixpoint each call runs K rounds (BEERS_COMPL_FBBT_ROUNDS, default 2,
  // 0 = no scratch rounds) of plain row-based interval tightening over SCRATCH
  // copies of the hard bounds, to see through *member* columns (whose implied
  // bounds are never recorded).  Scratch bounds are valid inequalities for
  // every feasible point of the relaxation -- exactly the strength the pair
  // rules need -- but must NEVER be committed as implied or hard bounds:
  // recording them for a member re-opens the door the changeImplCol* guard
  // closed.  The scratch arrays are local to this call and feed nothing but
  // the certificate tests below.  Commits made inside the do/while are not
  // folded back into the scratch state; a scratch certificate stays valid
  // because commits only shrink the feasible set, and fastPresolveLoop
  // re-enters this function (recomputing scratch) while progress is made.
  // (motivating instances: docs/ll_presolve_spec.md, "Complementarity bound
  // tightening: motivating instances")

  // --- C2 scratch fixpoint FBBT (see complScratchFbbt) ---------------------
  // Member scratch, reused across calls to avoid the per-call allocations
  // (complScratchFbbt rebuilds/invalidates it; same semantics as a local).
  ComplScratchBounds& scratch = complState_.scratch;
  complScratchFbbt(scratch);

  // --- Finite member upper bounds, committed (C3 in presolved space) ------
  // C3 (docs/ll_presolve_spec.md, "Component C3") is an interval FBBT over
  // the stationarity rows that commits finite lambda/mu upper bounds.  That
  // is a presolve of the REFORMULATED model, so it runs here: the scratch
  // pass above is the same interval arithmetic over ALL rows, and its
  // finite upper bounds on the pairs' DUAL members are committed as HARD
  // bounds.  Upper bounds only, tighten-only, in presolved units, with C3's
  // cap and no margin.
  //
  // MEMBERS ONLY here.  C3 bounded every dual column; its other half --
  // the free duals of '=' LL rows -- is committed by complFreeDualUbPass,
  // before the initial sweep, where it matters.  The fixed-side mu stays
  // free by design (see the scope notes below and that pass).
  //
  // THIS IS NOT the forbidden "record a scratch bound as an implied bound"
  // (the class comment above, and the changeImplCol* guard): the hazard
  // there is IMPLIED bounds, which drive implied-free substitution and
  // could relocate a member's zero.  A hard bound drives no substitution;
  // it is a valid inequality at every feasible point (scratch bounds are).
  // Hard bounds on members are explicitly allowed (colComplMember).
  //
  // Scope notes:
  //   * the <= eps band is left alone: there the lambda := 0 rule below
  //     owns the decision (it fixes and retires the pair);
  //   * C3's fixed-side-mu exemption (the mu that alone absorbs a fixed
  //     follower's reduced cost must stay free, the fast0507 / vpphard
  //     wrong-Infeasible class): a pair whose PRIMAL side is already
  //     resolved -- y pinned at the pair's reference bound, or a row pair's
  //     row pinned active -- is skipped.  When the FRONT END fixes y (duality
  //     fixing) the pair is never registered at all; when a presolve pass
  //     pins y, the pair stays registered until the release at the end of
  //     this function / in shrinkProblem, and committing a finite ub on its
  //     dual in that window is exactly the configuration C3 guarded;
  //   * a commit counts as progress (fastPresolveLoop re-enters, scratch
  //     is recomputed over the tighter box) unless it only shaves dust, and
  //     it keeps the dry-out latch open -- a pass that commits paid.
  HighsInt memberUbCommitted = 0;
  bool memberUbProgress = false;
  if (scratch.valid) {
    auto commitMemberUb = [&](HighsInt col) -> Result {
      if (col < 0 || colDeleted[col]) return Result::kOk;
      const double s = scratch.ub[col];
      if (!(s < kHighsInf) || s > kComplMemberUbCap) return Result::kOk;
      if (s <= eps) return Result::kOk;
      // Never below the column's own lower bound (scratch dust on a
      // sign-constrained dual reads as "pinned at its lb").
      const double newUb = std::max(s, model->col_lower_[col]);
      const double ub = model->col_upper_[col];
      if (!(newUb < ub)) return Result::kOk;
      PRESOLVER_CHECKED_CALL(changeColUpper(col, newUb));
      ++memberUbCommitted;
      if (ub >= kHighsInf ||
          ub - newUb > kComplMemberUbProgressTol * (1.0 + std::fabs(ub)))
        memberUbProgress = true;
      return Result::kOk;
    };
    // Would commitMemberUb tighten `col`?  (Counts the commits the
    // resolved-primal-side skip suppresses; diagnostic only.)
    auto wouldCommit = [&](HighsInt col) {
      if (col < 0 || colDeleted[col]) return false;
      const double s = scratch.ub[col];
      if (!(s < kHighsInf) || s > kComplMemberUbCap || s <= eps) return false;
      return std::max(s, model->col_lower_[col]) < model->col_upper_[col];
    };
    for (const auto& pair : model->bilevel_.pairs) {
      if (complPrimalSideResolved(pair)) {
        if (wouldCommit(pair.second)) ++complTiming.memberUbSuppressed;
        continue;
      }
      PRESOLVER_CHECKED_CALL(commitMemberUb(pair.second));
    }
    for (const auto& rpair : model->bilevel_.row_pairs) {
      const HighsInt row = rpair.first;
      bool resolved = row < 0 || rowDeleted[row];
      if (!resolved) {
        // row pinned ACTIVE at the pair's reference side
        const double bv = rpair.at_upper ? model->row_upper_[row]
                                         : model->row_lower_[row];
        resolved = bv > -kHighsInf && bv < kHighsInf &&
                   (rpair.at_upper
                        ? model->row_lower_[row] >= bv - primal_feastol
                        : model->row_upper_[row] <= bv + primal_feastol);
      }
      if (resolved) {
        if (wouldCommit(rpair.second)) ++complTiming.memberUbSuppressed;
        continue;
      }
      PRESOLVER_CHECKED_CALL(commitMemberUb(rpair.second));
    }
    complTiming.memberUbCommits += memberUbCommitted;
    if (memberUbProgress) ++complState_.tightenProgress;
  }

  // Scratch activity bounds of a row (whole-row versions for the row-pair
  // tests), outward by their rounding error: finite only when the pass ran
  // and no contributor is infinite.
  auto scratchRowActLo = [&](HighsInt row) {
    return scratch.valid && scratch.nInfLo[row] == 0
               ? scratch.actLo[row] - scratch.actLoErr[row]
               : -kHighsInf;
  };
  auto scratchRowActHi = [&](HighsInt row) {
    return scratch.valid && scratch.nInfHi[row] == 0
               ? scratch.actHi[row] + scratch.actHiErr[row]
               : kHighsInf;
  };

  // Per-fixing evidence log (BEERS_COMPL_FBBT_LOG), original model indices.
  auto logFix = [&](const char* rule, HighsInt col, HighsInt row = -1) {
    if (!complFbbtLog()) return;
    fprintf(stderr, "[compl-tighten] rule=%s origCol=%d origRow=%d\n", rule,
            col >= 0 ? (int)postsolve_stack.getOrigColIndex(col) : -1,
            row >= 0 ? (int)postsolve_stack.getOrigRowIndex(row) : -1);
  };

  // Whether the current tighten call fired at least one rule off a
  // certificate only the scratch pass supplied (the same rule evaluated on
  // the hard-bound certificate would not have fired).  Feeds the
  // complState_.fbbtDried dry-out latch: a scratch pass that changed no
  // decision is not re-run on the remaining tighten calls of this presolve
  // run.
  bool scratchPaid = false;

  // Per-call cache for the scale-aware certificate margin (complCertMargin);
  // see its definition for the live-row-scale rationale and why per-call
  // caching is safe.  Member storage, cleared here so each call still starts
  // from an empty cache (the per-call safety argument is unchanged).
  std::unordered_map<HighsInt, double>& rowScaleCache =
      complState_.rowScaleCache;
  rowScaleCache.clear();

  // Fresh implied bounds of a column (complFreshImpliedBounds carries the
  // full soundness contract, including the scratch floor, which is read with
  // its rounding error and deliberately without a further margin): lb/ub see
  // the scratch bounds, lbHard/ubHard carry the scratch-free (pre-C2)
  // certificate for the dry-out latch attribution.
  auto freshImpliedBounds = [&](HighsInt col, double& lb, double& ub,
                                double& lbHard, double& ubHard) {
    complFreshImpliedBounds(col, scratch, rowScaleCache, lb, ub, lbHard,
                            ubHard);
  };

  BEERS_PHASE_SCOPE(kPhComplTighten);
  const double timeStart = complTimingEnabled ? complTiming.now() : 0.0;
  ++complTiming.tightenCalls;

  size_t numFixed;
  do {
    numFixed = 0;
    ++complTiming.tightenRounds;

    for (const auto& pair : model->bilevel_.pairs) {
      const HighsInt s_col = pair.first, lam_col = pair.second;
      // Skip pairs already resolved or with an eliminated member
      if (colDeleted[s_col] || colDeleted[lam_col]) continue;
      if (model->col_upper_[lam_col] <= eps) continue;
      // The s-side residual is `first`'s distance from the pair's reference
      // bound (see ComplementarityPair): value - bound_val for a
      // lower-side pair, bound_val - value for an upper-side one.  The
      // residual is the VALUE a materialized slack would take, so bare eps
      // on the residual is bare eps on that slack value.
      const double bv = pair.bound_val;
      // s side pinned AT the reference bound: residual identically zero,
      // pair resolved.  (bv == 0 reduces to ub<=eps && lb>=-eps.)
      if (model->col_upper_[s_col] <= bv + eps &&
          model->col_lower_[s_col] >= bv - eps)
        continue;

      double lb_s, ub_s, lb_l, ub_l;
      double lbHard_s, ubHard_s, lbHard_l, ubHard_l;
      freshImpliedBounds(s_col, lb_s, ub_s, lbHard_s, ubHard_s);
      freshImpliedBounds(lam_col, lb_l, ub_l, lbHard_l, ubHard_l);
      // Implied bounds of the RESIDUAL from the implied bounds of the column.
      const double r_lb = pair.at_upper ? bv - ub_s : lb_s - bv;
      const double r_ub = pair.at_upper ? bv - lb_s : ub_s - bv;
      const double rHard_lb = pair.at_upper ? bv - ubHard_s : lbHard_s - bv;
      const double rHard_ub = pair.at_upper ? bv - lbHard_s : ubHard_s - bv;
      // Pinning the s side "residual = 0" means pinning the column AT the
      // reference bound: cap its far side at bv.
      auto pinAtBound = [&]() -> Result {
        return pair.at_upper ? changeColLower(s_col, bv)
                             : changeColUpper(s_col, bv);
      };
      // The model bound on the NEAR side of the reference bound must already
      // agree before we pin (for bv == 0 the col_lower >= -eps guard).
      const bool near_side_ok = pair.at_upper
                                    ? model->col_upper_[s_col] <= bv + eps
                                    : model->col_lower_[s_col] >= bv - eps;

      if (ub_l <= eps) {
        // dual provably zero
        scratchPaid = scratchPaid || ubHard_l > eps;
        logFix("col-dual-zero", lam_col);
        PRESOLVER_CHECKED_CALL(changeColUpper(lam_col, 0.0));
        ++numFixed;
      } else if (r_ub <= eps && near_side_ok &&
                 isMoveWithinTolerance(s_col, r_ub)) {
        // residual provably zero, or negligible in the rows of the column and
        // the objective: pin the s side at its reference bound
        scratchPaid = scratchPaid || rHard_ub > eps;
        logFix("col-slack-zero", s_col);
        PRESOLVER_CHECKED_CALL(pinAtBound());
        ++numFixed;
      } else if (r_lb > eps) {
        // residual provably positive (the column can never reach its
        // reference bound -- for an upper-side pair this includes a model
        // upper bound tightened strictly inside bound_val): dual must be
        // zero.  changeColUpper marks all rows containing lam_col as
        // changed, so the next presolveChangedRows pass propagates further.
        scratchPaid = scratchPaid || rHard_lb <= eps;
        logFix("col-slack-pos", lam_col);
        PRESOLVER_CHECKED_CALL(changeColUpper(lam_col, 0.0));
        ++numFixed;
      } else if (lb_l > eps) {
        // dual provably positive: the s side must sit at its reference
        // bound.  For a CONSTRAINT/VAR_UB pair this pins the row/upper bound
        // active; for a Tier-1 VAR_LB pair (s_col == y_j, bv == 0) it fixes
        // y_j = 0.  A crossing with a hard bound strictly inside bv is
        // caught as primal infeasibility inside changeColUpper/Lower.
        scratchPaid = scratchPaid || lbHard_l <= eps;
        logFix("col-dual-pos", s_col);
        PRESOLVER_CHECKED_CALL(pinAtBound());
        ++numFixed;
      }
    }

    // Row-based pairs (row_i, lambda_i): the "slack" is the row residual
    // from the pair's OWN reference side.  The side is the pair's explicit
    // at_upper; the reference bound is read LIVE from that side of the row
    // (presolve legitimately rewrites member-row bounds -- substitution
    // shifts, scaling -- and every rewrite moves bound and activity
    // consistently; see ComplementarityRowPair).
    for (const auto& pair : model->bilevel_.row_pairs) {
      const HighsInt row = pair.first;
      const HighsInt lam_col = pair.second;
      if (rowDeleted[row] || colDeleted[lam_col]) continue;
      if (model->col_upper_[lam_col] <= eps) continue;  // resolved
      const double bv = pair.at_upper ? model->row_upper_[row]
                                      : model->row_lower_[row];
      // Validation only: the reference side must have stayed finite (member
      // rows are only rewritten by affine-consistent transforms, which
      // preserve finiteness).
      if (bv <= -kHighsInf || bv >= kHighsInf) continue;
      // Resolved when the row is pinned active AT THIS PAIR'S side (its far
      // bound has reached bv): the residual is then identically zero and the
      // pair holds for any dual.  For a one-sided row this is exactly
      // isEquation(row), but stated per pair, so a
      // ranged row pinned at its OTHER side does not wrongly release this
      // one.
      if (pair.at_upper ? model->row_lower_[row] >= bv - eps
                        : model->row_upper_[row] <= bv + eps)
        continue;

      // dual provably zero from its own rows (stationarity arithmetic)
      double lb_l, ub_l, lbHard_l, ubHard_l;
      freshImpliedBounds(lam_col, lb_l, ub_l, lbHard_l, ubHard_l);
      const double zeroTol = dualZeroTolerance(lam_col);
      if (ub_l <= zeroTol) {
        scratchPaid = scratchPaid || ubHard_l > zeroTol;
        logFix("row-dual-zero", lam_col, row);
        PRESOLVER_CHECKED_CALL(changeColUpper(lam_col, 0.0));
        ++numFixed;
        continue;
      }

      // residual provably positive (row can never bind) -> dual is zero.
      // Once lambda_i is fixed the row may be removed as redundant (see
      // rowPresolve), dropping the pair.  Two certificates are consulted:
      // the tracked activity bounds (getSumUpper/Lower; live, so they see
      // commits made earlier in this fixpoint) and, when the scratch pass
      // ran, the scratch-bound activities (which see through member columns
      // the tracked state is blind to).  With K=0 only the former apply.
      //
      // The TRACKED half gets the scale-aware margin (docs/
      // propagation_hardening.md, "Audit findings", item 1): a bare eps
      // chains with the column-pair deduction into excluding
      // eps-complementary optima on
      // big-M-coefficient rows, and unlike the node-level twin this fixing
      // is PERMANENT.  The SCRATCH half has its rounding error in it
      // (scratchRowActHi/Lo) and is deliberately compared at bare `eps`: a
      // SINGLE row's scale cannot bound what violations within the tolerance
      // add up to over several rows, so that margin would look rigorous but
      // is not -- the same honest open gap as the scratch floor in
      // freshImpliedBounds.
      // (details: docs/propagation_hardening.md, "Row-nonbinding
      // certificate")
      const double margin = complCertMargin(row, rowScaleCache);
      bool nonbinding = false;
      bool nonbindingScratch = false;
      if (pair.at_upper) {
        if (impliedRowBounds.getSumUpper(row) < bv - margin)
          nonbinding = true;  // upper side: max activity below the bound
        else if (scratchRowActHi(row) < bv - eps)
          nonbinding = nonbindingScratch = true;
      } else {
        if (impliedRowBounds.getSumLower(row) > bv + margin)
          nonbinding = true;  // lower side: min activity above the bound
        else if (scratchRowActLo(row) > bv + eps)
          nonbinding = nonbindingScratch = true;
      }
      if (nonbinding) {
        scratchPaid = scratchPaid || nonbindingScratch;
        logFix("row-nonbinding", lam_col, row);
        PRESOLVER_CHECKED_CALL(changeColUpper(lam_col, 0.0));
        ++numFixed;
        continue;
      }

      // residual provably zero (row always binds; pinning changes nothing
      // feasible), or dual provably positive (the row must bind): pin the row
      // active at the pair's reference side.  The equality resolves the pair
      // -- the release sweep drops it, or remapComplementarityPairs reports
      // a survivor as "row primal active".
      //
      // `lb_l > eps` compares against lam_col's OWN freshImpliedBounds
      // output: its one-hop bounds carry the scale-aware margin, its scratch
      // floor the rounding error.  The `getSum*Orig`/`scratchRowAct*` half is
      // DELIBERATELY LEFT AT BARE `eps` (the scratch activities with their
      // rounding error): unlike nonbinding (a robust-GAP claim), this is a
      // near-EQUALITY claim against a value the row constraint itself already
      // bounds activity by, and widening it would demand activity provably
      // OVERSHOOT its own row limit.  Left as future work alongside the
      // scratch-floor gap rather than shipped unverified.
      // (full deliberation: docs/propagation_hardening.md, "Row-pin-active
      // certificate")
      //
      // A row whose activity can still leave the side by a residual within eps
      // is pinned only if that residual is negligible: the equality moves the
      // columns of the row by the residual over their coefficients.
      auto residualZero = [&](double residual) {
        return residual <= eps && isRowSlackNegligible(row, residual);
      };
      const bool residualZeroHard = residualZero(
          pair.at_upper ? bv - impliedRowBounds.getSumLowerOrig(row)
                        : impliedRowBounds.getSumUpperOrig(row) - bv);
      if (lb_l > eps || residualZeroHard ||
          residualZero(pair.at_upper ? bv - scratchRowActLo(row)
                                     : scratchRowActHi(row) - bv)) {
        scratchPaid = scratchPaid || (lbHard_l <= eps && !residualZeroHard);
        logFix("row-pin-active", lam_col, row);
        pinRowActive(row, bv, pair.at_upper);
        ++numFixed;
      }
    }
    complState_.tightenProgress += (HighsInt)numFixed;
  } while (numFixed > 0);

  // Dry-out: a scratch pass whose certificates fired nothing the one-level
  // machinery would not also have fired is not recomputed on the remaining
  // tighten calls of this run (measured: the dense xu KKT models pay
  // seconds across 6 calls for zero decisions).  Paying passes keep the
  // latch open, so the general*-class cascades are unaffected.
  if (scratch.valid && !scratchPaid && memberUbCommitted == 0)
    complState_.fbbtDried = true;

  if (complTimingEnabled) complTiming.tighten += complTiming.now() - timeStart;

  return complementarityReleaseTail(postsolve_stack);
}

Presolver::Result Presolver::complementarityReleaseTail(
    PostsolveStack& postsolve_stack) {
  // bilevel_presolve_compl_redundancy (default ON): vacuous-dual redundancy release.
  // Runs after the resolution fixpoint (its certificates only get stronger
  // as bounds commit) and before the release sweep, which then drops the
  // pairs whose lambdas it fixed.  Progress is folded into
  // complState_.tightenProgress so fastPresolveLoop lets the generic reductions
  // cascade on the released columns/rows.
  {
    ComplTimeScope redundancyScope(complTiming.redundancy);
    size_t redundancyFixed = 0;
    PRESOLVER_CHECKED_CALL(
        complRedundancyRelease(postsolve_stack, redundancyFixed));
    complState_.tightenProgress += (HighsInt)redundancyFixed;
    complTiming.redundancyReleases += (int64_t)redundancyFixed;
  }

  // Release the pairs that the passes above (or any generic reduction) have
  // resolved, so that the surviving sides become ordinary columns/rows again.
  const double timeRelease = complTimingEnabled ? complTiming.now() : 0.0;
  const size_t pairsBefore = model->bilevel_.pairs.size() +
                             model->bilevel_.row_pairs.size();
  PRESOLVER_CHECKED_CALL(releaseResolvedComplementarityPairs());
  complState_.tightenProgress +=
      (HighsInt)(pairsBefore - model->bilevel_.pairs.size() -
                 model->bilevel_.row_pairs.size());
  if (complTimingEnabled)
    complTiming.release += complTiming.now() - timeRelease;

  return Result::kOk;
}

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

}  // namespace presolve
