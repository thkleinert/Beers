/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsMipSolverData written for Beers: the complementarity root
// probe (its entry, which runs a RootProbe, and the pass order, seed LP and
// stall limit, the proofs it propagates) and the reduced-cost tightening of
// pair sides, with the probe's constants, its side-thread guard and its
// diagnostics.  The forked beers/forked/mip/HighsMipSolverData.cpp keeps the
// upstream members.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <mutex>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>

#include "../extern/pdqsort/pdqsort.h"
#include "beers/util/det_effort.hpp"
#include "beers/mip/root_primal.hpp"
#include "beers/util/env_flag.hpp"
#include "beers/util/log_layout.hpp"
#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/mip/ComplProbeSettings.h"
#include "beers/mip/ComplementarityBranching.h"
#include "beers/mip/HeuristicCandidate.h"
#include "beers/mip/MipHeuristicHook.h"
#include "beers/mip/ProbePass.h"
#include "beers/mip/RootProbe.h"
#include "beers/mip/SdRootAggregate.h"
#include "beers/util/MemoryProbe.h"
#include "lp_data/HighsModelUtils.h"
#include "mip/CutSafety.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsPseudocost.h"
#include "mip/HighsRedcostFixing.h"
#include "mip/MipTimer.h"
#include "parallel/HighsParallel.h"
#include "presolve/HPresolve.h"
#include "util/HighsIntegers.h"

using namespace beers::mip;

thread_local bool tl_probe_side_thread = false;
static std::atomic<int64_t> g_probe_side_thread_hits{0};

void probeSideThreadHit(const char* what) {
  g_probe_side_thread_hits.fetch_add(1, std::memory_order_relaxed);
  static std::atomic<int> printed{0};
  if (std::getenv("BEERS_PROBE_TRACE") != nullptr &&
      printed.fetch_add(1, std::memory_order_relaxed) < 8)
    fprintf(stderr, "[probe-par] shared state touched on a side thread: %s\n",
            what);
  assert(!"shared MIP state touched from a parallel root-probe side thread");
}

int64_t probeSideThreadHits() {
  return g_probe_side_thread_hits.load(std::memory_order_relaxed);
}

namespace beers {
namespace mip {
FILE* probeCensusFile() {
  static FILE* f = [] {
    const char* path = std::getenv("BEERS_LP_PROBE_LOG");
    return path ? std::fopen(path, "w") : nullptr;
  }();
  return f;
}
const ProbeEnvConfig& probeEnv() {
  static const ProbeEnvConfig cfg = [] {
    ProbeEnvConfig c;
    c.trace = std::getenv("BEERS_PROBE_TRACE") != nullptr;
    c.rebase_cap = std::max(10 * kProbeIterLimit, 1000);
    return c;
  }();
  return cfg;
}
// The option bilevel_reduced_cost_tightening is a bit mask: 1 = at the root
// (the root replay of global bound changes and the root probe's reduced-cost
// fixing), 2 = node-level tightening (local domain).  Default 3; 0 turns the
// feature off.
bool complRedcostLog() {
  static const bool v = [] {
    const char* p = std::getenv("BEERS_COMPL_REDCOST_LOG");
    return p && std::atoi(p) != 0;
  }();
  return v;
}
}  // namespace mip
}  // namespace beers

HighsInt HighsMipSolverData::complementarityRedcostTighten(
    const std::vector<double>& redcost, const std::vector<double>& value,
    const std::vector<double>& lower, double lpobj, HighsDomain& dom) {
  // For a dual-feasible LP with objective z and reduced costs d, every
  // solution x within the bounds the LP was solved over satisfies
  //   obj(x) >= z + sum_{d_j > 0} d_j (x_j - v_j),
  // so with a cutoff z* any improving solution obeys, per column with
  // d_j > 0,
  //   x_j <= v_j + (z* - z) / d_j.
  // The reference point v_j is the LP value: for nonbasic-at-lower
  // columns it equals lb_j, but computeBasicDegenerateDuals also
  // produces reduced costs for BASIC columns, whose valid bound is
  // anchored at their (possibly large) LP value -- using lb_j there
  // would be an unsound cut.  v_j is clamped from below by lb_j since
  // the LP value can dip below the bound when the solve ended
  // kUnscaledPrimalInfeasible.
  // For complementarity pair members -- continuous, lower bound 0,
  // typically without finite upper bounds -- this creates the finite
  // dual bounds that complementarity propagation needs, and decides
  // pairs outright when the bound collapses to (tolerance) zero.
  // Negative reduced costs would analogously raise lower bounds off a
  // finite upper bound, but pair members rarely have one; left out.
  if (dom.infeasible()) return 0;
  if (upper_limit == kHighsInf) return 0;
  const HighsLp* model = mipsolver.model_;
  if (model->bilevel_.pairs.empty() &&
      model->bilevel_.row_pairs.empty())
    return 0;
  const double gap = upper_limit - lpobj;
  if (!(gap > 0) || gap >= kHighsInf) return 0;
  const double tolerance = std::max(10 * feastol, epsilon * gap);
  const HighsInt num_col = mipsolver.numCol();
  if ((HighsInt)redcost.size() < num_col ||
      (HighsInt)value.size() < num_col || (HighsInt)lower.size() < num_col)
    return 0;
  HighsInt num_changes = 0;
  auto tightenCol = [&](HighsInt col) {
    if (dom.infeasible()) return;
    if (col < 0 || col >= num_col) return;
    const double d = redcost[col];
    if (d <= tolerance) return;
    const double lb = lower[col];
    if (lb == -kHighsInf) return;
    const double base = std::max(value[col], lb);
    if (base >= kHighsInf) return;
    const double oldub = dom.col_upper_[col];
    const double newub = base + gap / d;
    // Strength filter.  Finite bounds are not free: every finite upper
    // bound makes all subsequent domain propagation more expensive
    // (dense row-activity updates), so a weak infinite -> finite flip
    // (newub = lb + gap/d with small d) can cost far more than it
    // prunes.  Accept a tightening only when it does real work:
    //  - it decides the member (newub ~ lb, forcing the column to its
    //    bound and thereby settling the pair), or
    //  - it clearly cuts an already-finite bound.
    // Accepting weak flips too was measured: about 10 ms per node for no
    // pruning.  A newub below dom's current lower bound is applied as-is;
    // the domain flags the infeasibility.
    const bool decides = newub <= lb + feastol;
    const bool tightens =
        oldub >= kHighsInf
            ? decides
            : newub < oldub - feastol * std::max(1.0, std::fabs(oldub));
    if (!tightens) return;
    dom.changeBound(HighsBoundType::kUpper, col, newub,
                    HighsDomain::Reason::unspecified());
    ++num_changes;
  };
  for (const auto& pair : model->bilevel_.pairs) {
    tightenCol(pair.first);
    tightenCol(pair.second);
    if (dom.infeasible()) break;
  }
  if (!dom.infeasible())
    for (const auto& pair : model->bilevel_.row_pairs) {
      tightenCol(pair.second);
      if (dom.infeasible()) break;
    }
  return num_changes;
}

HighsInt HighsMipSolverData::complementarityRedcostTighten(
    HighsLpRelaxation& lprelax, HighsDomain& dom) {
  if (!(mipsolver.options_mip_->bilevel_reduced_cost_tightening & 2))
    return 0;
  if (!lprelax.unscaledDualFeasible(lprelax.getStatus())) return 0;
  const HighsLpRelaxation::Solution sol = lprelax.getSolution();
  if (!sol.dual_valid || !sol.value_valid) return 0;
  HighsInt num_changes = complementarityRedcostTighten(
      sol.col_dual, sol.col_value, dom.col_lower_, lprelax.getObjective(),
      dom);
  if (num_changes && complRedcostLog())
    beers::util::log_printf("[compl-redcost] node: %d tightenings (gap=%g%s)\n",
           (int)num_changes, upper_limit - lprelax.getObjective(),
           dom.infeasible() ? ", infeasible" : "");
  return num_changes;
}

void HighsMipSolverData::complementarityAddRootRedcost(
    HighsLpRelaxation& lprelax) {
  const HighsLp* model = mipsolver.model_;
  if (model->bilevel_.pairs.empty() &&
      model->bilevel_.row_pairs.empty())
    return;
  const HighsLpRelaxation::Solution sol = lprelax.getSolution();
  if (!sol.dual_valid || !sol.value_valid) return;
  // Latest root LP wins: each successive root LP carries more cuts,
  // hence the tightest objective and the smallest gap at replay time
  compl_root_.redcost = sol.col_dual;
  compl_root_.value = sol.col_value;
  compl_root_.lower = getDomain().col_lower_;
  compl_root_.lpobj = lprelax.getObjective();
  if (complRedcostLog()) {
    double maxd = 0.0;
    const HighsInt num_col = mipsolver.numCol();
    auto upd = [&](HighsInt c) {
      if (c >= 0 && c < num_col) maxd = std::max(maxd, sol.col_dual[c]);
    };
    for (const auto& pair : model->bilevel_.pairs) {
      upd(pair.first);
      upd(pair.second);
    }
    for (const auto& pair : model->bilevel_.row_pairs) upd(pair.second);
    beers::util::log_printf("[compl-redcost] root snapshot: obj=%g max pair redcost=%g\n",
           compl_root_.lpobj, maxd);
  }
}

// The root probe (option bilevel_root_probing) probes the column pairs (the
// column loop, its pre-sniff, its fallback and its share of the propagation
// sweep) and the row pins, LP-backed.  Its former bit mask selected subsets
// of these; they were parameterizations of the one feature and are gone.
// Passes run only while the tree is empty (the mid-search bits 3/4 and the
// background side-probe were removed 2026-09-29, measured neutral).
// (measurements: docs/compl_probe.md)

void HighsMipSolverData::complementarityProbeSeedLp(
    HighsLpRelaxation& lprelax) {
  if (!mipsolver.options_mip_->bilevel_root_probing) return;
  const HighsLp* model = mipsolver.model_;
  if (model->bilevel_.pairs.empty() &&
      model->bilevel_.row_pairs.empty())
    return;
  // Refresh the seed on every root LP until the first probe consumed it,
  // so the probe LP carries the latest root cuts; keep it stable after.
  if (compl_probe_.lp && compl_probe_.last_upper_limit != kHighsInf) return;
  compl_probe_.lp =
      std::unique_ptr<HighsLpRelaxation>(new HighsLpRelaxation(lprelax));
  // The copy constructor does not propagate the profiling pointer to the
  // inner LP solver; HiGHS 1.15's solveLp dereferences it unconditionally,
  // so it must be re-attached on every copied relaxation (matches the
  // setProfiling calls upstream makes for feasibilityPump/shifting copies).
  compl_probe_.lp->setProfiling(mipsolver.profiling_);
  // The probe LPs are the solve's own work (SolveWork.h).
  compl_probe_.lp->setWorkTally(&counters_.solve_work.probe);
  // Per-solve simplex iteration cap of the probe LP (a limited-out solve
  // returns no bound: kError -> z=-inf, no decision); kProbeIterLimit
  // replaces the historical 1000.
  compl_probe_.lp->setIterationLimit(kProbeIterLimit);
  if (probeEnv().trace)
    fprintf(stderr, "[probe] per-solve iteration limit %d\n",
            kProbeIterLimit);
  // A probe re-solve that limits out must return "no valid bound" (kError ->
  // z=-inf, no decision), NOT enter run()'s IPM / from-scratch-presolve
  // recovery: that recovery costs orders of magnitude more than the probe LP
  // and replaces the warm basis wholesale.
  compl_probe_.lp->setNoRecoveryResolve();
  // Its solves may run on the engine (the probe route), the first
  // one from the basis the copy inherited.
  compl_probe_.lp->setBeersLpProbeContext(true);
  // Cost perturbation stays ON for probe LPs -- it is LOAD-BEARING, not just
  // anti-cycling: the PERTURBED dual objective crossing the cutoff triggers
  // the objective-bound bailout (confirmed by the exact Lagrangian check).
  // (measurements: docs/compl_probe.md; the perturbation used to have an
  // off switch)
  if (probeEnv().trace)
    fprintf(stderr,
            "[probe] seed complprobelp: lp_rows=%d model_rows=%d cuts_in_pool=%d "
            "cuts_in_lp=%d cuts_available(not-in-lp)=%d\n",
            (int)compl_probe_.lp->numRows(),
            (int)mipsolver.model_->num_row_, (int)getCutPool().getNumCuts(),
            (int)(getCutPool().getNumCuts() - getCutPool().getNumAvailableCuts()),
            (int)getCutPool().getNumAvailableCuts());
}

// Apply the root reduced-cost caps to `dom` under `cutoff`. Shared by the serial
// root probe (complementarityRootProbe) and the parallel pass's workers so they
// cascade identically (the caps are what make refutations appear -- without
// them the probe finds ~nothing). Reads only root snapshots, so it is safe to
// call from a worker thread.
void HighsMipSolverData::applyRootRedcostCaps(HighsDomain& dom, double cutoff) {
  const HighsLp* model = mipsolver.model_;
  const auto& pairs = model->bilevel_.pairs;
  const auto& row_pairs = model->bilevel_.row_pairs;
  const HighsInt num_col = mipsolver.numCol();
  if (dom.infeasible() || (HighsInt)compl_root_.redcost.size() < num_col ||
      (HighsInt)compl_root_.value.size() < num_col ||
      (HighsInt)compl_root_.lower.size() < num_col)
    return;
  const double gap = cutoff - compl_root_.lpobj;
  if (!(gap > 0 && gap < kHighsInf)) return;
  const double tolerance = std::max(10 * feastol, epsilon * gap);
  auto capCol = [&](HighsInt col) {
    if (dom.infeasible() || col < 0 || col >= num_col) return;
    const double d = compl_root_.redcost[col];
    if (d <= tolerance) return;
    const double base =
        std::max(compl_root_.value[col], compl_root_.lower[col]);
    if (base >= kHighsInf) return;
    const double newub = base + gap / d;
    const double oldub = dom.col_upper_[col];
    if (newub >= oldub - feastol * std::max(1.0, std::fabs(oldub))) return;
    dom.changeBound({newub, col, HighsBoundType::kUpper},
                    HighsDomain::Reason::unspecified());
  };
  for (const auto& pair : pairs) {
    capCol(pair.first);
    capCol(pair.second);
  }
  for (const auto& pair : row_pairs) capCol(pair.second);
  if (!dom.infeasible()) dom.propagate();
}

// One-shot FBBT of a harvested probe dual proof (sum vals*x <= rhs, valid
// for every improving solution) against the global domain. Standard single-
// row activity argument with the 0/1-infinite-contributor cases; the same
// strength filter as complementarityRedcostTighten (weak infinite->finite
// flips cost more dense propagation than they prune, so accept them only
// when they decide the column). Main thread only. minact stays valid across
// applied changes: a>0 terms tighten uppers but contribute lowers, a<0
// vice versa.
HighsInt HighsMipSolverData::applyProbeProofFBBT(const ProbeProof& proof) {
  HighsDomain& dom = getDomain();
  if (dom.infeasible()) return 0;
  const HighsInt num_col = mipsolver.numCol();
  const size_t len = proof.inds.size();
  HighsCDouble minact = 0.0;
  HighsInt num_inf = 0;
  for (size_t k = 0; k < len; ++k) {
    const HighsInt col = proof.inds[k];
    if (col < 0 || col >= num_col) return 0;  // stale proof: never apply
    const double a = proof.vals[k];
    const double b = a > 0 ? dom.col_lower_[col] : dom.col_upper_[col];
    if (b == -kHighsInf || b == kHighsInf) {
      if (++num_inf > 1) return 0;  // no finite residual for any column
    } else {
      minact += a * b;
    }
  }
  HighsInt num_changes = 0;
  for (size_t k = 0; k < len; ++k) {
    if (dom.infeasible()) break;
    const HighsInt col = proof.inds[k];
    const double a = proof.vals[k];
    const double b = a > 0 ? dom.col_lower_[col] : dom.col_upper_[col];
    const bool contributes_inf = (b == -kHighsInf || b == kHighsInf);
    // With one infinite contributor only that column has a finite residual.
    if (num_inf == 1 && !contributes_inf) continue;
    HighsCDouble residual = HighsCDouble(proof.rhs) - minact;
    if (!contributes_inf) residual += a * b;  // remove own contribution
    const double newb = double(residual) / a;
    if (a > 0) {
      const double oldub = dom.col_upper_[col];
      const bool decides = newb <= dom.col_lower_[col] + feastol;
      const bool tightens =
          oldub >= kHighsInf
              ? decides
              : newb < oldub - feastol * std::max(1.0, std::fabs(oldub));
      if (!tightens) continue;
      dom.changeBound({newb, col, HighsBoundType::kUpper},
                      HighsDomain::Reason::unspecified());
    } else {
      const double oldlb = dom.col_lower_[col];
      const bool decides = newb >= dom.col_upper_[col] - feastol;
      const bool tightens =
          oldlb <= -kHighsInf
              ? decides
              : newb > oldlb + feastol * std::max(1.0, std::fabs(oldlb));
      if (!tightens) continue;
      dom.changeBound({newb, col, HighsBoundType::kLower},
                      HighsDomain::Reason::unspecified());
    }
    ++num_changes;
  }
  return num_changes;
}

// Column-pair scan order: largest |root-LP value| first (stable), falling back
// to index order when the root snapshot is not yet available. See the header.
std::vector<size_t> HighsMipSolverData::complementarityProbeOrder() const {
  const auto& pairs = mipsolver.model_->bilevel_.pairs;
  const HighsInt num_col = mipsolver.numCol();
  std::vector<size_t> order(pairs.size());
  for (size_t i = 0; i < pairs.size(); ++i) order[i] = i;
  if ((HighsInt)compl_root_.value.size() < num_col) return order;
  auto prio = [&](size_t k) -> double {
    auto v = [&](HighsInt c) {
      return (c >= 0 && c < num_col) ? std::fabs(compl_root_.value[c]) : 0.0;
    };
    // s side ranked by |residual from its reference bound|, not |value|
    // (they coincide for the historic lower-side-at-zero pairs)
    const HighsInt s = pairs[k].first;
    const double s_res =
        (s >= 0 && s < num_col)
            ? std::fabs(pairs[k].at_upper
                            ? pairs[k].bound_val - compl_root_.value[s]
                            : compl_root_.value[s] - pairs[k].bound_val)
            : 0.0;
    return std::max(s_res, v(pairs[k].second));
  };
  // Ascending |value| order.  The historical largest-first order put the
  // refuting pairs LAST on the xu / bmilplib / interKP families (half the
  // fixings only after 76-97 % of the pass effort).  Scan-order experiments
  // 1-11 were measured and dropped; their yield curves are in
  // docs/compl_probe.md.
  std::stable_sort(order.begin(), order.end(),
                   [&](size_t a, size_t b) { return prio(a) < prio(b); });
  return order;
}
// The probe pass is the class ProbePass (ProbePass.h); this runs one.
bool HighsMipSolverData::probePass(HighsDomain& dom, HighsLpRelaxation* lp,
                                   double cutoff,
                                   const std::vector<size_t>& order,
                                   size_t stall_limit, std::atomic<bool>& cancel,
                                   std::vector<HighsDomainChange>& out,
                                   const ProbePassConfig& config,
                                   const ProbePassOutputs& outputs) {
  return ProbePass(*this, dom, lp, cutoff, order, stall_limit, cancel, out,
                   config, outputs)
      .run();
}

// Yield-stall limit for ONE complementarity probe pass -- the number of
// consecutive probes without a recorded decision that ends the pass. Single
// source of truth for every probe pass.
//
//   stall_limit = max(kStallMin, min(kStallMax, kStallFrac * total_pairs))
//
// The kStallFrac term scales the tolerated dead tail with the model size. That is
// reasonable while the limit stays small, but it degenerates on large-pair
// models: the abort must be REACHABLE inside the wall budget, and the pass
// budget does not grow with the pair count. nw04-0.100000 has 17496 pairs =>
// limit 350, and the pass could only afford 345 consecutive misses in 53.7s
// before the global deadline hit -- so the abort never fired and the pass
// burned the entire budget for nothing. kStallMax bounds the kStallFrac term from
// above so that cannot happen. It only ever bites where kStallFrac*pairs had
// already pushed the limit past it, so it is an EXACT no-op on every model
// whose limit was at the floor. kStallMin stays the authoritative floor and
// would win if kStallMax were set below it.
//
// kStallMax = 160 = 2 x kStallMin is the measured knee, and it is NOT the
// smallest workable value: a flat 80 is cheaper wherever the cap bites, but
// nursesched-sprint02_0_100 (11040 pairs, uncapped limit 215) is SOLVED at
// -t 60 with kStallMax >= 160 (37.4s, faster than the 45.8s uncapped run) and
// TIMES OUT at kStallMax <= 120, losing 90 of its 934 fixings. Both reps, load ~1.
// So the tolerated dead tail cannot simply collapse to the floor.
// (sweeps + the full bite-set A/B: docs/compl_probe.md)
size_t HighsMipSolverData::complProbeStallLimit(size_t total_pairs) {
  constexpr double kStallFrac = 0.02;
  constexpr size_t kStallMin = 80;
  constexpr size_t kStallMax = 160;  // the knee; 120 loses nursesched-sprint02
  const size_t scaled =
      std::min((size_t)(kStallFrac * (double)total_pairs), kStallMax);
  return std::max(kStallMin, scaled);
}

HighsInt HighsMipSolverData::complementarityRootProbe(
    HighsLpRelaxation* rootlp) {
  probeSideThreadNote("complementarityRootProbe");
  return RootProbe(*this, rootlp).run();
}

HighsInt HighsMipSolverData::complementarityPropagateRootRedcost() {
  if (!(mipsolver.options_mip_->bilevel_reduced_cost_tightening & 1))
    return 0;
  if (compl_root_.redcost.empty()) return 0;
  HighsInt num_changes = complementarityRedcostTighten(
      compl_root_.redcost, compl_root_.value, compl_root_.lower,
      compl_root_.lpobj, getDomain());
  if (num_changes && complRedcostLog())
    beers::util::log_printf("[compl-redcost] root: %d tightenings (gap=%g%s)\n",
           (int)num_changes, upper_limit - compl_root_.lpobj,
           getDomain().infeasible() ? ", infeasible" : "");
  if (num_changes && !getDomain().infeasible()) getDomain().propagate();
  return num_changes;
}
