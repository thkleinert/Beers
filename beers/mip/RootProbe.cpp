/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "beers/mip/RootProbe.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "beers/mip/ComplProbeSettings.h"
#include "beers/mip/ComplementarityBranching.h"
#include "beers/mip/ProbeSideThread.h"
#include "beers/mip/SolveWork.h"
#include "beers/util/det_effort.hpp"
#include "beers/util/env_flag.hpp"
#include "beers/util/log_layout.hpp"
#include "mip/HighsDomain.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsPseudocost.h"
#include "parallel/HighsParallel.h"

namespace beers {
namespace mip {

namespace {
// LEVERAGE-PROMOTED BRANCHING (see RootProbe::promoteLeveragePairs): at most
// this many pairs are promoted.  The option bilevel_leverage_branching=off
// turns the feature off entirely (and with it the per-pair min(zA,zB)
// harvest).
constexpr size_t kLeverageMax = 8;
double complLeverageFrac() {
  static const double v = [] {
    // 0.3, not 0.1: measured on the full curated sweep (leverage-300).  A pair
    // that only just clears the gate is not a leverage pair, it is noise, and
    // branching on it costs a worse tree.  The separation is wide and was
    // measured per instance -- the harmful lseu-0.900000 pair drops out between
    // 0.1 and 0.2, while both useful pairs (mushroom-best, neos-2978193-inde)
    // survive to 0.5 and only drop between 0.5 and 0.8.  Anything in [0.2, 0.5]
    // keeps every win and sheds the loss; 0.3 is the midpoint.
    return beers::util::beers_env_number("BEERS_BRANCH_LEVERAGE_FRAC",
                                                 0.3);
  }();
  return v;
}
}  // namespace

RootProbe::RootProbe(HighsMipSolverData& mipdata, HighsLpRelaxation* rootlp)
    : mipdata(mipdata),
      mipsolver(mipdata.mipsolver),
      rootlp(rootlp),
      pairs(mipdata.mipsolver.model_->bilevel_.pairs),
      row_pairs(mipdata.mipsolver.model_->bilevel_.row_pairs) {}

HighsInt RootProbe::run() {
  if (!admitted()) return 0;
  mipdata.getDomain().propagate();
  if (mipdata.getDomain().infeasible()) return 0;
  startPass();
  prepareHarvest();
  openPassDomain();
  orderPairs();
  chooseWorkers();
  if (num_workers > 1)
    runParallelPass();
  else
    runSerialPass();
  logDecisionCensus();
  seedPseudocosts();
  promoteLeveragePairs();
  bookEffortAndTime();
  if (proved_no_improvement) {
    markNoImprovement();
    return (HighsInt)decisions.size();
  }
  applyDecisions();
  applyByProducts();
  reportPass();
  addDeferredSolutions();
  return (HighsInt)decisions.size();
}

bool RootProbe::admitted() {
  // CLNS publishes through addIncumbent, whose improved-incumbent branch
  // re-enters here; that nested pass must be a no-op (see clns_active_).
  // The serial pass adds the candidates its LPs find at once, and an
  // improving one reaches this function through addIncumbent while the pass
  // is inside a re-solve of compl_probe_.lp: a nested pass there would re-solve
  // and checkpoint that LP under the outer one (see
  // compl_probe_.serial_pass_running).
  if (mipdata.root_primal_.clns_active_ ||
      mipdata.compl_probe_.serial_pass_running)
    return false;
  const bool probe_on = mipsolver.options_mip_->bilevel_root_probing;
  det_budget = ::beers::core::det_effort() &&
               mipsolver.model_->bilevel_.from_bilevel_driver();
  const double pass_spent = det_budget ? mipdata.compl_probe_.setup_effort
                                       : mipdata.compl_probe_.setup_time;
  const double total_spent =
      det_budget ? mipdata.compl_probe_.total_effort
                 : mipdata.compl_probe_.total_time +
                       mipdata.pair_restart_.check_wall;
  // Cumulative admission budget across probe passes: deterministic LP and
  // propagation work for bilevel Det1, wall seconds otherwise. Probing re-fires on incumbent improvements while the
  // tree is empty (root processing, post-restart), and a single
  // pass is O(pairs) domain propagations plus warm-started LP re-solves.
  // A capping alternative to this entry gate was measured and rejected.
  constexpr double budget = HighsMipSolverData::kComplProbeBudget;
  // Per-pass budget: the first pass (numRestarts==0) gets the full limit;
  // each post-restart pass gets what is left of the cumulative limit,
  // floored at a small follow-up (max(1, limit/5)) because the post-restart
  // pass is load-bearing -- it re-drives the complementarity separation to
  // a fixpoint (see runSetup).
  // compl_probe_.total_time - compl_probe_.setup_time = time spent in PRIOR
  // passes.
  double pass_budget = budget;
  if (mipdata.numRestarts > 0) {
    const double min_followup = std::max(1.0, budget / 5.0);
    const double prior = std::max(0.0, total_spent - pass_spent);
    pass_budget = std::max(budget - prior, min_followup);
  }
  if (!probe_on || pass_spent >= pass_budget) return false;
  if (mipdata.upper_limit == kHighsInf || mipdata.getDomain().infeasible())
    return false;
  // Probe passes run only while the tree is empty (initial root
  // processing, post-restart).
  if (mipdata.num_nodes != mipdata.num_nodes_before_run) return false;
  if (!mipdata.mipsolver.model_->bilevel_.hasComplementarityPairs())
    return false;
  // With LP-backed probing requested but no root LP seen yet (incumbent
  // loaded before root processing), wait: evaluateRootLp probes moments
  // later with the LP available.
  if (!mipdata.compl_probe_.lp && !rootlp) return false;
  // one probing pass per incumbent improvement
  if (mipdata.upper_limit >= mipdata.compl_probe_.last_upper_limit)
    return false;
  mipdata.compl_probe_.last_upper_limit = mipdata.upper_limit;
  return true;
}

void RootProbe::startPass() {
  probe_t0 = mipsolver.timer_.read();
  // The serial probe blocks root processing, often for seconds: live row on
  // an interactive terminal (see LiveRow), erased when the pass returns.
  if (!mipsolver.submip && mipsolver.model_->bilevel_.from_bilevel_driver() &&
      mipsolver.options_mip_->output_flag &&
      mipsolver.options_mip_->log_to_console &&
      beers::util::live_rows_enabled()) {
    const auto& bl = mipsolver.model_->bilevel_;
    const std::string what = "probing " +
                             std::to_string(bl.pairs.size() +
                                            bl.row_pairs.size()) +
                             " complementarity pairs";
    probe_live.reset(new beers::util::LiveRow(
        "Compl. probe", [what] { return what; }));
  }

  // The serial root probe blocks root processing, so a single pass must not
  // overrun the global time limit: pass it into the probe pass as an
  // absolute deadline (timer_ value; kHighsInf when no limit is set).
  // Without this a pass on a large pairs model ran to its yield-stall
  // regardless of -t.
  //
  // NOTE this is the GLOBAL limit, deliberately -- the pass budget of
  // admitted() gates whether a pass STARTS, and does not cap one that has. A
  // started pass runs to its yield-stall, so the 5 s entry budget routinely
  // produces an 8.7s pass. Tightening this to min(time_limit, probe_t0 +
  // remaining) is a one-liner and was measured: xuLarge800-4 -37..-48% and
  // xuLarge600-10 -16..-18%, but interKP +16..+22%,
  // because interKP's fixing yield is back-loaded (3 fixings in the first 190
  // evals, 269 in the full 1190) and a truncated pass lands in a middle where
  // node LPs cost 2.2x the iterations per node of either extreme. Do not
  // "fix" this into a per-pass cap; the futile-pass case needs a yield-based
  // abort. See docs/compl_probe.md.
  probe_deadline = mipsolver.options_mip_->time_limit;

  // The private LP copy is taken from the root relaxation (with all cuts
  // added so far) the first time it is available and kept for the whole
  // run: later global bound changes reach it only through the probe
  // domain's changed columns, so its remaining bounds can be stale ==
  // looser -- which only weakens probes, never their validity.
  if (!mipdata.compl_probe_.lp && rootlp)
    mipdata.complementarityProbeSeedLp(*rootlp);
  use_lp = mipdata.compl_probe_.lp != nullptr;
  if (use_lp) mipdata.compl_probe_.lp->setObjectiveLimit(mipdata.upper_limit);
}

void RootProbe::prepareHarvest() {
  num_col = mipsolver.numCol();

  // Only harvest per-side bounds for pseudocost seeding when the probe-seeded
  // pseudocost branching rule is selected; otherwise the store is never built.
  leverage_on = mipsolver.options_mip_->bilevel_leverage_branching;
  seed_pseudocost =
      complementarityBranchingSeedsPseudocost(*mipsolver.options_mip_);
  mipdata.compl_probe_.leverage_pairs.clear();
  if (seed_pseudocost) {
    mipdata.compl_probe_.force0_degradation.assign(num_col, -1.0);
    mipdata.compl_probe_.force0_target.assign(num_col, 0.0);
  }
  if (leverage_on) pair_minz.assign(pairs.size(), -kHighsInf);
}

void RootProbe::openPassDomain() {
  // All probing happens on a private copy of the global domain; only the
  // recorded decisions are applied back to the global domain at the end.
  probedom.reset(new HighsDomain(mipdata.getDomain()));
  probe_prop0 = probedom->getPropWork();
  probe_work0 = use_lp ? mipdata.compl_probe_.lp->effort() : 0.0;
}

void RootProbe::orderPairs() {
  // Value-ordered scan: finds more decisions on some instances, never fewer
  // -- ordering is aggressiveness, not validity.
  order = mipdata.complementarityProbeOrder();
  // Yield-stall limit, see complProbeStallLimit.
  const size_t total_pairs = pairs.size() + row_pairs.size();
  stall_limit = HighsMipSolverData::complProbeStallLimit(total_pairs);
}

void RootProbe::chooseWorkers() {
  // Parallel root pass at j>=2: fan the value-ordered scan out round-robin
  // across all j threads (private detached domains + hardened LP copies,
  // coupled through the decision bus).  (measurements: docs/compl_probe.md)
  if (mipsolver.options_mip_->bilevel_parallel_root_probe &&
      !seed_pseudocost && use_lp && pairs.size() >= 64)
    num_workers = std::max(1, (int)highs::parallel::num_threads());
}

void RootProbe::runParallelPass() {
  ProbeShare share;
  share.num_workers = num_workers;
  // Round-robin slices of BOTH pair families.  The row pairs must be
  // sliced too: on the xu / interKP / bmilplib families every refutation
  // is a row pin, so a column-only fan-out leaves the whole productive
  // loop on worker 0 (measured 2026-09-22: kp500 266/0, xu1000 347/0
  // decisions worker 0 / side workers, pass wall unchanged).
  std::vector<std::vector<size_t>> slices(num_workers);
  std::vector<std::vector<size_t>> row_slices(num_workers);
  for (size_t ii = 0; ii < order.size(); ++ii)
    slices[ii % num_workers].push_back(order[ii]);
  for (size_t ii = 0; ii < row_pairs.size(); ++ii)
    row_slices[ii % num_workers].push_back(ii);
  if (probeEnv().trace)
    for (int w = 0; w < num_workers; ++w)
      fprintf(stderr, "[probe-par] slice %d: %zu column pairs, %zu row pairs\n",
              w, slices[w].size(), row_slices[w].size());
  // Pristine proof baseline shared read-only by the side workers (worker 0
  // runs on this thread and globalizes against the live domain as before).
  HighsDomain par_proof_baseline(mipdata.getDomain());
  par_proof_baseline.detachFromPools();
  struct ParWorker {
    std::unique_ptr<HighsDomain> dom;
    std::unique_ptr<HighsLpRelaxation> lp;
    std::unique_ptr<HighsProfiling> prof;
    std::vector<HighsDomainChange> dec;
    std::vector<ProbeProof> proofs;
    std::vector<DeferredSolution> sols;
    double lb = -kHighsInf;
    bool proved = false;
    // The side worker's LP work, added to W after the join.
    beers::mip::LpWorkTally work;
  };
  std::vector<ParWorker> workers(num_workers);
  // Per-solve iteration cap scaled by the worker count: a worker's LP is
  // re-optimised after every drained peer decision, so its open-side
  // solves need more iterations than the serial pass's (xu1000, 4
  // workers: open p90 200 vs 42 serial); at the serial cap they limit out,
  // return no bound and the decision is lost (238 of 349 found), at 4x
  // the cap all 349 come back in the same wall.  compl_probe_.lp (worker 0)
  // gets the scaled cap for the pass and the serial cap back after it.
  const HighsInt par_iter_limit = kProbeIterLimit * num_workers;
  mipdata.compl_probe_.lp->setIterationLimit(par_iter_limit);
  for (int w = 1; w < num_workers; ++w) {
    workers[w].dom.reset(new HighsDomain(*probedom));
    workers[w].dom->detachFromPools();
    workers[w].lp.reset(new HighsLpRelaxation(*mipdata.compl_probe_.lp));
    workers[w].lp->setWorkTally(&workers[w].work);
    workers[w].lp->setSideThreadMode();
    // Each side worker's copy on its own engine (own LP), as
    // worker 0's compl_probe_.lp; its warm solve in the pass stays native.
    if (mipdata.compl_probe_.lp->beersLpProbeEnabled())
      workers[w].lp->setBeersLpProbeContext(true);
    workers[w].lp->setNoRecoveryResolve();
    workers[w].prof.reset(new HighsProfiling());
    workers[w].lp->setSingleThreadedProfiling(workers[w].prof.get());
    workers[w].lp->setSideThreadProofContext(&par_proof_baseline,
                                             mipdata.upper_limit);
  }
  // While the workers run, no LP of the pass writes shared MIP state, the
  // main thread's worker 0 included: the side workers read the clique table
  // (propagation, the pre-sniff's rounding scan) and upper_limit
  // (objective propagation), and an incumbent added mid-pass would
  // propagate the global domain and re-enter this function.  So every
  // pass LP defers: candidates are buffered per worker, proofs skip the
  // clique extraction (issue #125; docs/compl_probe.md).
  mipdata.compl_probe_.lp->setDeferredSharedWrites(&workers[0].sols);
  const int64_t side_hits0 = probeSideThreadHits();
  {
    std::vector<std::thread> threads;
    for (int w = 1; w < num_workers; ++w) {
      threads.emplace_back([&, w]() {
        ProbeSideThreadScope side_scope;
        highs::parallel::initialize_scheduler(1);
        ProbePassConfig cfg;
        cfg.row_order = &row_slices[w];
        cfg.deadline = probe_deadline;
        ProbePassOutputs sinks;
        sinks.improving_lb = &workers[w].lb;
        sinks.proofs = &workers[w].proofs;
        sinks.share = &share;
        sinks.solutions = &workers[w].sols;
        workers[w].proved =
            ProbePass(mipdata, *workers[w].dom, workers[w].lp.get(),
                      mipdata.upper_limit, slices[w], stall_limit,
                      share.proved, workers[w].dec, cfg, sinks)
                .run();
      });
    }
    // Worker 0: this thread, on probedom/compl_probe_.lp as in the serial
    // path (live-domain proofs, row pairs allowed).
    ProbePassConfig cfg0;
    cfg0.row_order = &row_slices[0];
    cfg0.deadline = probe_deadline;
    ProbePassOutputs sinks0;
    sinks0.improving_lb = &workers[0].lb;
    sinks0.proofs = &workers[0].proofs;
    sinks0.share = &share;
    sinks0.solutions = &workers[0].sols;
    workers[0].proved =
        ProbePass(mipdata, *probedom,
                  use_lp ? mipdata.compl_probe_.lp.get() : nullptr,
                  mipdata.upper_limit, slices[0], stall_limit, share.proved,
                  workers[0].dec, cfg0, sinks0)
            .run();
    for (std::thread& t : threads) t.join();
  }
  for (int w = 1; w < num_workers; ++w)
    mipdata.counters_.solve_work.probe += workers[w].work;
  mipdata.compl_probe_.lp->setDeferredSharedWrites(nullptr);
  const int64_t side_hits = probeSideThreadHits() - side_hits0;
  mipdata.compl_probe_.lp->setIterationLimit(kProbeIterLimit);
  // The bus holds every decision exactly once (each pushed by its finder).
  decisions = std::move(share.decisions);
  size_t num_deferred_sols = 0;
  for (ParWorker& w : workers) {
    proved_no_improvement |= w.proved;
    if (w.lb > improving_lb) improving_lb = w.lb;
    for (const ProbeProof& p : w.proofs)
      if (proofs.size() < 256) proofs.push_back(p);
    num_deferred_sols += w.sols.size();
    for (DeferredSolution& sol : w.sols)
      deferred_sols.push_back(std::move(sol));
  }
  // The clique extraction the pass's proofs skipped, now on the main
  // thread, for the harvested ones (globalized, at most 256; the serial
  // pass extracts from every proof as it is built).
  for (const ProbeProof& p : proofs) {
    if (mipdata.getDomain().infeasible()) break;
    mipdata.cliquetable.extractCliquesFromCut(mipsolver, p.inds.data(),
                                              p.vals.data(),
                                              (HighsInt)p.inds.size(), p.rhs);
  }
  proved_no_improvement |= share.proved.load(std::memory_order_relaxed);
  if (probeEnv().trace) {
    // Dual proofs the side workers' LPs (pre-sniff copies included)
    // built: each skipped the clique extraction, which writes shared state
    // (issue #125); the ctest reads this count to show that path ran.
    // Side-thread shared accesses: probeSideThreadNote hits on the side
    // threads during the pass; must be 0.
    long long side_proofs = 0;
    for (int w = 1; w < num_workers; ++w)
      side_proofs += workers[w].lp->deferredProofs();
    fprintf(stderr,
            "[probe-par] %d workers, %zu decisions merged, %lld side-worker "
            "proofs, %lld side-thread shared accesses, %zu deferred "
            "solutions\n",
            num_workers, decisions.size(), side_proofs,
            (long long)side_hits, num_deferred_sols);
  }
}

void RootProbe::runSerialPass() {
  // THE shared probe pass, serially.  On this path run() builds
  // refutation proofs against the LIVE global domain (main thread), so
  // they are already globalized.
  ProbePassConfig cfg;
  cfg.seed_pseudocost = seed_pseudocost;
  cfg.deadline = probe_deadline;
  ProbePassOutputs sinks;
  sinks.improving_lb = &improving_lb;
  sinks.proofs = &proofs;
  sinks.pair_minz = leverage_on ? &pair_minz : nullptr;
  // Set for the pass and reset on every way out of it, a throw included.
  struct RootProbeRunningScope {
    bool& flag;
    explicit RootProbeRunningScope(bool& f) : flag(f) { flag = true; }
    ~RootProbeRunningScope() { flag = false; }
  } running_scope(mipdata.compl_probe_.serial_pass_running);
  proved_no_improvement =
      ProbePass(mipdata, *probedom,
                use_lp ? mipdata.compl_probe_.lp.get() : nullptr,
                mipdata.upper_limit, order, stall_limit, no_cancel, decisions,
                cfg, sinks)
          .run();
}

void RootProbe::logDecisionCensus() {
  // Census: the decided sides of this root probe (sorted, so two runs
  // compare as sets).
  if (FILE* census = probeCensusFile()) {
    std::vector<std::string> keys;
    keys.reserve(decisions.size());
    for (const HighsDomainChange& d : decisions) {
      char buf[96];
      std::snprintf(buf, sizeof buf, "%c%d%c%.9g", d.isRow ? 'r' : 'c',
                    int(d.column),
                    d.boundtype == HighsBoundType::kUpper ? 'U' : 'L',
                    d.boundval);
      keys.emplace_back(buf);
    }
    std::sort(keys.begin(), keys.end());
    std::fprintf(census, "PROBEDEC t=%.3f cutoff=%.10g proved=%d n=%zu",
                 mipsolver.timer_.read(), mipdata.upper_limit,
                 int(proved_no_improvement), keys.size());
    for (const std::string& k : keys) std::fprintf(census, " %s", k.c_str());
    std::fprintf(census, "\n");
    std::fflush(census);
  }
}

void RootProbe::seedPseudocosts() {
  // Seed pseudocosts from the harvested one-sided bounds (rule 2 only): each
  // forced column moved from its root LP value down to 0 with the observed
  // objective degradation -- exactly a down-branch pseudocost observation. Done
  // serially here (after any parallel merge), so the addObservation calls on
  // the shared pseudocost are single-threaded.
  if (seed_pseudocost &&
      (HighsInt)mipdata.compl_root_.value.size() >= num_col) {
    HighsPseudocost& ps = mipdata.getPseudoCost();
    for (HighsInt col = 0; col < num_col; ++col) {
      const double deg = mipdata.compl_probe_.force0_degradation[col];
      if (deg < 0.0) continue;              // unprobed / no LP bound
      // signed move from the root LP value to the recorded pin target
      // (target 0 for duals and lower-side members reproduces the historic
      // "down to 0"; an upper-side member seeds an UP observation)
      const double delta = mipdata.compl_probe_.force0_target[col] -
                           mipdata.compl_root_.value[col];
      if (std::fabs(delta) <= mipdata.feastol) continue;  // need a nonzero move
      ps.addObservation(col, delta, deg);   // delta<0 down, delta>0 up
    }
  }
}

void RootProbe::promoteLeveragePairs() {
  // LEVERAGE PROMOTION.  A pair whose TWO-SIDED probe value min(zA, zB)
  // covers a large slice of the root gap is a high-value branching dichotomy
  // -- but such a pair is usually SATISFIED by the node LP (its dual sits at 0
  // there), so HighsSearch's violation filter never offers it as a candidate
  // and the search grinds through the unit-leverage pairs instead.  Publish
  // the top few so selectBranchingCandidate can branch on them anyway.
  //
  // Why min and not the one-sided degradation: zeroing a dual can look
  // spectacular on its own (on mushroom-best 4230 of the error pairs report a
  // 4208 dual-side jump) while the sibling child stays at the root value, so
  // the branch is worth nothing.  min(zA, zB) is what the dichotomy actually
  // guarantees.
  //
  // The gate is deliberately narrow: at least `complLeverageFrac()` of the
  // root gap the probe measured against, and at most `kLeverageMax`
  // pairs.  PRIORITY only, never a correctness input.
  // (mechanism + measurements: docs/compl_probe.md)
  if (leverage_on && mipdata.upper_limit < kHighsInf &&
      mipdata.compl_root_.lpobj > -kHighsInf) {
    const double root_gap = mipdata.upper_limit - mipdata.compl_root_.lpobj;
    if (root_gap > mipdata.feastol) {
      const double thresh =
          mipdata.compl_root_.lpobj + complLeverageFrac() * root_gap;
      std::vector<std::pair<double, HighsInt>> cand;
      for (size_t i = 0; i < pair_minz.size(); ++i)
        if (pair_minz[i] >= thresh) cand.emplace_back(pair_minz[i], (HighsInt)i);
      std::sort(cand.begin(), cand.end(),
                [](const std::pair<double, HighsInt>& a,
                   const std::pair<double, HighsInt>& b) {
                  return a.first > b.first;
                });
      const size_t keep = std::min<size_t>(cand.size(), kLeverageMax);
      mipdata.compl_probe_.leverage_pairs.reserve(keep);
      for (size_t k = 0; k < keep; ++k)
        mipdata.compl_probe_.leverage_pairs.push_back(cand[k].second);
      if (probeEnv().trace && !mipdata.compl_probe_.leverage_pairs.empty()) {
        fprintf(stderr,
                "[probe-lev] %zu/%zu promoted pair(s), rootlp=%.6g gap=%.6g "
                "thr=%.6g:",
                mipdata.compl_probe_.leverage_pairs.size(), cand.size(),
                mipdata.compl_root_.lpobj, root_gap, thresh);
        for (HighsInt p : mipdata.compl_probe_.leverage_pairs)
          fprintf(stderr, " %d(%.6g)", (int)p, pair_minz[p]);
        fprintf(stderr, "\n");
      }
    }
  }
}

void RootProbe::bookEffortAndTime() {
  const double _probe_dt = mipsolver.timer_.read() - probe_t0;
  if (det_budget) {
    // One propagation work unit is one LP policy work unit here.
    // This is a deterministic admission proxy, not a wall calibration.
    const double work =
        (use_lp ? mipdata.compl_probe_.lp->effort() - probe_work0 : 0.0) +
        double(probedom->getPropWork() - probe_prop0);
    const double spent = work / ::beers::core::det_ticks_per_sec();
    mipdata.compl_probe_.setup_effort += spent;
    mipdata.compl_probe_.total_effort += spent;
  }
  mipdata.compl_probe_.setup_time += _probe_dt;  // timing tracker (reset per setup)
  mipdata.compl_probe_.total_time += _probe_dt;  // cumulative timing (never reset)
  if (mipdata.root_lp_.in_eval_ > 0)
    mipdata.compl_probe_.total_time_in_root_lp += _probe_dt;
  mipdata.compl_probe_.root_decisions += (int64_t)decisions.size();
  if (probeEnv().trace)
    fprintf(stderr,
            "[probe-ser] pass #%d found %zu fixings in %.3fs "
            "(cutoff=%.6g, lp=%d)\n",
            (int)mipdata.numRestarts, decisions.size(), _probe_dt,
            mipdata.upper_limit, (int)use_lp);
}

void RootProbe::markNoImprovement() {
  // Valid under the cutoff: no solution below upper_limit exists, so no
  // buffered candidate can improve the incumbent; they are dropped.
  mipdata.getDomain().markInfeasible();
  if (complRedcostLog())
    beers::util::log_printf("[compl-probe] proved no improvement below cutoff\n");
}

void RootProbe::applyDecisions() {
  for (const auto& d : decisions) {
    if (mipdata.getDomain().infeasible()) break;
    mipdata.getDomain().changeBound(d, HighsDomain::Reason::unspecified());
  }
  if (!decisions.empty() && !mipdata.getDomain().infeasible())
    mipdata.getDomain().propagate();
}

void RootProbe::applyByProducts() {
  // Non-fixing by-products: fold the improving-solution bound into the
  // persistent max (consumed by every updateLowerBound call) and give the
  // harvested dual proofs their one-shot FBBT against the global domain.
  if (improving_lb > -kHighsInf)
    mipdata.compl_probe_.updateImprovingLb(improving_lb);
  if (!proofs.empty() && !mipdata.getDomain().infeasible()) {
    HighsInt proof_changes = 0;
    for (const auto& proof : proofs) {
      if (mipdata.getDomain().infeasible()) break;
      proof_changes += mipdata.applyProbeProofFBBT(proof);
    }
    if (proof_changes && !mipdata.getDomain().infeasible())
      mipdata.getDomain().propagate();
    if (complRedcostLog() || probeEnv().trace)
      fprintf(stderr,
              "[compl-probe] %zu dual proofs harvested, %d global bounds "
              "tightened%s\n",
              proofs.size(), (int)proof_changes,
              mipdata.getDomain().infeasible() ? " (domain infeasible)" : "");
  }
}

void RootProbe::reportPass() {
  if ((complRedcostLog() || probeEnv().trace) &&
      improving_lb > -kHighsInf)
    fprintf(stderr, "[compl-probe] improving-solution LB harvested: %.10g\n",
            improving_lb);
  if (complRedcostLog() && !decisions.empty())
    beers::util::log_printf("[compl-probe] %d sides decided (%s%s)\n", (int)decisions.size(),
           use_lp ? "lp-backed" : "propagation-only",
           mipdata.getDomain().infeasible() ? ", domain infeasible" : "");
}

void RootProbe::addDeferredSolutions() {
  // The parallel pass's buffered candidates, on the main thread, after its
  // decisions: an improving one may start the next pass from addIncumbent.
  // An infeasible domain means no improving solution exists.
  for (const DeferredSolution& sol : deferred_sols) {
    if (mipdata.getDomain().infeasible()) break;
    if (sol.checked)
      mipdata.addIncumbent(sol.x, sol.objective, sol.source);
    else
      mipdata.trySolution(sol.x, sol.source);
  }
}

}  // namespace mip
}  // namespace beers
