/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsLambdaProbe.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <utility>

#include "bilevel/data/env_flag.hpp"
#include "mip/HighsBnbAnatomy.h"
#include "mip/HighsDomain.h"
#include "mip/HighsMipSolverData.h"

bool lambdaProbeEnabled() {
  static const bool on =
      highs::bilevel::util::hbs_env_on("HBS_LAMBDA_PROBE", true);
  return on;
}

// The deep gate closes for good once the cheap clause is spent without a
// deep refutation: closed, only every kExplore-th evaluation probes deep
// (one mean node LP of work), and a tree grown without pins rarely offers a
// refutable candidate there.  OR10x500-0.50_6.dat-0 lands in that state on
// 7/10 seeds ON and 2/10 OFF (96 -> 360-424 nodes); with the gate forced
// open both arms take 92 nodes, and a share of 0.2 left 1/6 seeds per arm
// above 92 (R8).  R15 (seeds 0-4 per arm, OR family + controls): the gate
// closes at evaluation ~14, after ten shallow-tree evaluations that never
// refute deep, and the closing is a lottery of which candidates the next
// exploring evaluation reaches.  A share of 0.1 keeps it open past that
// point: OR10x500_6 ON 365 -> 92 median nodes, OR5x500_6 ON 809 -> 619,
// OR30x250-0.50_1 ON 1505 -> 1087 (15 seeds); OR panel ON nodes 0.83 / B&B
// 0.97, native arm 0.995 / 1.02 (noise); the six controls bit-identical in
// nodes (their gate never binds).  Default since R15.
double lambdaProbeDeepShare() {
  static const double share = highs::bilevel::util::hbs_env_double(
      "HBS_LAMBDA_PROBE_DEEP_SHARE", HighsLambdaProbeWorker::kDeepShare);
  return share;
}

double lambdaProbeDeepUntilHit() {
  static const double v = highs::bilevel::util::hbs_env_double(
      "HBS_LAMBDA_PROBE_DEEP_UNTIL_HIT", 0.0);
  return v;
}

double lambdaProbeDeepExploreGrow() {
  static const double v = highs::bilevel::util::hbs_env_double(
      "HBS_LAMBDA_PROBE_DEEP_EXPLORE_GROW", 0.0);
  return v;
}

int lambdaProbeSurvivorSkip() {
  static const int v = (int)highs::bilevel::util::hbs_env_double(
      "HBS_LAMBDA_PROBE_SURVIVOR_SKIP", 3.0);
  return v;
}

int lambdaProbeSurvivorAge() {
  static const int v = std::max(
      1, std::min(250, (int)highs::bilevel::util::hbs_env_double(
                           "HBS_LAMBDA_PROBE_SURVIVOR_AGE", 250.0)));
  return v;
}

double lambdaProbeSurvivorMinWork() {
  static const double v = highs::bilevel::util::hbs_env_double(
      "HBS_LAMBDA_PROBE_SURVIVOR_MINWORK", 128.0);
  return v;
}

bool lambdaProbeExploreRotate() {
  static const bool on = highs::bilevel::util::hbs_env_on(
      "HBS_LAMBDA_PROBE_EXPLORE_ROTATE", false);
  return on;
}

// HBS_LAMBDA_PROBE_STATS: process totals of the probe's decisions, printed
// at exit, with the wall time spent in lambdaProbeNode after the incremental
// skip (diagnostic only; no decision reads a clock).  Print-only; the
// fingerprint hashes every probed evaluation's
// candidate count, refutations and pins in call order (one value per process,
// so it compares runs only at -j 1, where the tree is deterministic).
namespace {
struct LambdaProbeStats {
  std::atomic<int64_t> evals{0}, probed{0}, cand{0}, tier1{0}, shallow{0},
      deep{0}, refuted{0}, pins{0}, work{0}, nanos{0}, prefiltered{0},
      deep_refuted{0}, gate_closes{0}, gate_opens{0}, closed_evals{0},
      first_close_eval{-1}, first_deep_hit_eval{-1};
  std::atomic<uint64_t> fingerprint{1469598103934665603ull};
  void mix(uint64_t v) {
    uint64_t h = fingerprint.load(std::memory_order_relaxed);
    h = (h ^ v) * 1099511628211ull;
    fingerprint.store(h, std::memory_order_relaxed);
  }
  ~LambdaProbeStats() {
    fprintf(stderr,
            "[lambda-probe-stats] evals %lld probed %lld candidates %lld "
            "tier1 %lld shallow %lld deep %lld refuted %lld pins %lld work "
            "%lld fingerprint %016llx time %.3f prefiltered %lld deep_refuted "
            "%lld gate_closes %lld gate_opens %lld closed_evals %lld "
            "first_close_eval %lld first_deep_hit_eval %lld\n",
            (long long)evals.load(), (long long)probed.load(),
            (long long)cand.load(), (long long)tier1.load(),
            (long long)shallow.load(), (long long)deep.load(),
            (long long)refuted.load(), (long long)pins.load(),
            (long long)work.load(), (unsigned long long)fingerprint.load(),
            1e-9 * (double)nanos.load(), (long long)prefiltered.load(),
            (long long)deep_refuted.load(), (long long)gate_closes.load(),
            (long long)gate_opens.load(), (long long)closed_evals.load(),
            (long long)first_close_eval.load(),
            (long long)first_deep_hit_eval.load());
  }
};
LambdaProbeStats* lambdaProbeStats() {
  static const bool on =
      highs::bilevel::util::hbs_env_on("HBS_LAMBDA_PROBE_STATS", false);
  if (!on) return nullptr;
  static LambdaProbeStats stats;
  return &stats;
}
// HBS_LAMBDA_PROBE_TRACE: one stderr line per probed evaluation (gate
// state, candidates, deep probes and refutations, pins); print-only.
bool lambdaProbeTrace() {
  static const bool on =
      highs::bilevel::util::hbs_env_on("HBS_LAMBDA_PROBE_TRACE", false);
  return on;
}
}  // namespace

void HighsLambdaProbe::build(const HighsMipSolverData& mipdata) {
  const HighsLp& model = *mipdata.mipsolver.model_;
  const HighsInt ncol = model.num_col_;
  is_dual.assign(ncol, 0);
  for (const auto& p : model.bilevel_.pairs)
    if (p.second >= 0 && p.second < ncol) is_dual[p.second] = 1;
  for (const auto& p : model.bilevel_.row_pairs)
    if (p.second >= 0 && p.second < ncol) is_dual[p.second] = 1;
  ++generation;
}

// HBS_LAMBDA_PROBE_DUAL_FIRST (default on): the candidate scan tests the
// conditions that need no row activity first -- the clamped dual value, the
// dual column's upper bound and whether the pair's primal side is still open
// in the node -- and evaluates complementarityPairValue (for a row pair a pass
// over the row) only for pairs that pass them.  Every condition is a skip,
// so the candidate list, its order and the one work unit per pair scanned are
// those of the full scan.
static bool lambdaProbeDualFirst() {
  static const bool on =
      highs::bilevel::util::hbs_env_on("HBS_LAMBDA_PROBE_DUAL_FIRST", true);
  return on;
}

// True when pair i is certainly not a candidate, judged without its primal
// residual: the same values complementarityPairValue (clamped to localdom)
// would report, for indices that function accepts.  False means "evaluate".
static bool dualSideRulesOut(const HighsLp& model, HighsInt i,
                             const std::vector<double>& sol,
                             const HighsDomain& localdom, double feastol) {
  const auto& pairs = model.bilevel_.pairs;
  const HighsInt numcol = (HighsInt)sol.size();
  HighsInt dc;
  if (i < (HighsInt)pairs.size()) {
    const auto& p = pairs[i];
    if (p.first < 0 || p.second < 0 || p.first >= numcol ||
        p.second >= numcol || p.first >= (HighsInt)localdom.col_lower_.size())
      return false;
    if (p.at_upper ? localdom.col_lower_[p.first] >= p.bound_val
                   : localdom.col_upper_[p.first] <= p.bound_val)
      return true;
    dc = p.second;
  } else {
    const auto& p = model.bilevel_.row_pairs[i - pairs.size()];
    if (p.first < 0 || p.second < 0 || p.second >= numcol ||
        p.first >= (HighsInt)localdom.row_lower_.size())
      return false;
    if (p.at_upper ? p.bound_val <= localdom.row_lower_[p.first]
                   : p.bound_val >= localdom.row_upper_[p.first])
      return true;
    dc = p.second;
  }
  if (dc >= (HighsInt)localdom.col_lower_.size()) return false;
  if (localdom.col_upper_[dc] <= feastol) return true;
  const double dual = std::max(localdom.col_lower_[dc],
                               std::min(sol[dc], localdom.col_upper_[dc]));
  return std::fabs(dual) <= feastol;
}

// The pin of pair i: its primal member at the reference bound (the
// primal-tight child of pair branching).
static HighsDomainChange primalPin(const HighsLp& model, HighsInt i) {
  const auto& pairs = model.bilevel_.pairs;
  if (i < (HighsInt)pairs.size()) {
    const auto& p = pairs[i];
    return HighsDomainChange(
        p.bound_val, p.first,
        p.at_upper ? HighsBoundType::kLower : HighsBoundType::kUpper);
  }
  const auto& p = model.bilevel_.row_pairs[i - pairs.size()];
  return HighsDomainChange(
      p.bound_val, p.first,
      p.at_upper ? HighsBoundType::kLower : HighsBoundType::kUpper,
      /*isRow=*/true);
}

HighsInt lambdaProbeNode(HighsMipSolverData& md, HighsLambdaProbeWorker& worker,
                         HighsDomain& localdom, const std::vector<double>& sol,
                         HighsInt node_pos) {
  const HighsLambdaProbe& probe = md.lambda_probe_;
  if (worker.generation != probe.generation) {
    worker = HighsLambdaProbeWorker();
    worker.generation = probe.generation;
  }

  // Incremental skip: this node is a child of the last node probed in full
  // (same stack up to the node's start) and no pair dual column changed.
  const auto& stack = localdom.getDomainChangeStack();
  if (worker.last_pos == node_pos && node_pos > 0 &&
      node_pos <= (HighsInt)stack.size()) {
    const HighsDomainChange& c = stack[node_pos - 1];
    if (c.column == worker.last_chg.column &&
        c.boundval == worker.last_chg.boundval &&
        c.boundtype == worker.last_chg.boundtype &&
        c.isRow == worker.last_chg.isRow) {
      bool dual_changed = false;
      for (size_t k = node_pos; k < stack.size() && !dual_changed; ++k)
        dual_changed = !stack[k].isRow && probe.is_dual[stack[k].column];
      if (!dual_changed) return 0;
    }
  }

  LambdaProbeStats* stats = lambdaProbeStats();
  struct StatsClock {
    LambdaProbeStats* stats;
    std::chrono::steady_clock::time_point t0;
    ~StatsClock() {
      if (stats)
        stats->nanos.fetch_add(
            std::chrono::duration_cast<std::chrono::nanoseconds>(
                std::chrono::steady_clock::now() - t0)
                .count(),
            std::memory_order_relaxed);
    }
  } stats_clock{stats, stats ? std::chrono::steady_clock::now()
                             : std::chrono::steady_clock::time_point()};
  if (stats) stats->evals.fetch_add(1, std::memory_order_relaxed);
  ++worker.evals;
  const bool exploring = worker.evals % HighsLambdaProbeWorker::kExplore == 0;
  const bool gated = worker.yieldGated();
  if (gated && worker.evals % worker.explore_every != 0) return 0;
  if (stats) {
    // deep-gate trace (print-only): the gate's state at the start of each
    // probed evaluation
    const bool open = worker.deepWanted();
    if (!open) stats->closed_evals.fetch_add(1, std::memory_order_relaxed);
    if (worker.trace_seen && open != worker.trace_open) {
      if (open)
        stats->gate_opens.fetch_add(1, std::memory_order_relaxed);
      else {
        stats->gate_closes.fetch_add(1, std::memory_order_relaxed);
        int64_t no = -1;
        stats->first_close_eval.compare_exchange_strong(no, worker.evals);
      }
    }
    worker.trace_seen = true;
    worker.trace_open = open;
  }

  const double feastol = md.feastol;
  const HighsLp& model = *md.mipsolver.model_;
  const HighsInt np = md.numComplementarityPairs();
  std::vector<std::pair<HighsInt, HighsInt>> cand;  // (pair, dual column)
  const bool dual_first = lambdaProbeDualFirst();
  bnb_anatomy::Scope anat_scan(bnb_anatomy::kProbeScan);
  for (HighsInt i = 0; i < np; ++i) {
    if (dual_first && dualSideRulesOut(model, i, sol, localdom, feastol)) {
      if (stats) stats->prefiltered.fetch_add(1, std::memory_order_relaxed);
      continue;
    }
    const auto pv = md.complementarityPairValue(i, sol, &localdom);
    if (!pv.valid || pv.dual_col < 0) continue;
    if (std::fabs(pv.primal) <= feastol) continue;
    if (localdom.col_upper_[pv.dual_col] <= feastol) continue;
    // The node LP point lies in the node's domain; with lambda_i = 0 there it
    // witnesses that the dual-side child is feasible, so no propagation can
    // refute it (up to cut-pool rows the LP does not carry): only the pairs
    // the LP violates are worth a probe.
    if (std::fabs(pv.dual) <= feastol) continue;
    if (pv.is_row) {
      if (pv.row_boundtype == HighsBoundType::kLower
              ? pv.row_boundval <= localdom.row_lower_[pv.row]
              : pv.row_boundval >= localdom.row_upper_[pv.row])
        continue;
    } else if (pv.col_boundtype == HighsBoundType::kUpper
                   ? localdom.col_upper_[pv.primal_col] <= pv.col_boundval
                   : localdom.col_lower_[pv.primal_col] >= pv.col_boundval) {
      continue;
    }
    cand.emplace_back(i, pv.dual_col);
  }
  anat_scan.close();

  const int64_t w0 = localdom.getPropWork();
  const bool trace = lambdaProbeTrace();
  const bool tr_open = trace && worker.deepWanted();
  int64_t tr_deep = 0, tr_deep_ref = 0, tr_ref = 0;
  double explore_work = 0.0;
  // A probe propagates one round; a survivor continues to the fixpoint
  // while the deep gate is open, or within the exploring allowance.
  const double grow_cap = lambdaProbeDeepExploreGrow();
  const double explore_lps =
      grow_cap > 0.0 ? worker.explore_lps
                     : HighsLambdaProbeWorker::kDeepExploreLps;
  const int64_t hits_before = worker.deep_hits_total;
  bool no_deep = false;
  auto deepNow = [&]() {
    if (no_deep) return false;
    return worker.deepWanted() ||
           (exploring && explore_work < explore_lps * worker.meanLpWork());
  };
  // Tentatively apply chg, propagate, undo; true when the propagation proved
  // the domain infeasible.
  auto refuted = [&](const HighsDomainChange& chg) {
    {
      bnb_anatomy::Scope anat(bnb_anatomy::kProbeShallowChg);
      localdom.changeBound(chg, HighsDomain::Reason::branching());
    }
    if (!localdom.infeasible()) {
      bnb_anatomy::Scope anat(bnb_anatomy::kProbeShallow);
      localdom.propagate();
    }
    if (!localdom.infeasible() && deepNow()) {
      bnb_anatomy::Scope anat(bnb_anatomy::kProbeDeep);
      // continue the same propagation to its fixpoint
      const int64_t wd = localdom.getPropWork();
      localdom.setPropagateRoundLimit(-1);
      localdom.propagate();
      localdom.setPropagateRoundLimit(1);
      const double dw = (double)(localdom.getPropWork() - wd);
      explore_work += dw;
      worker.recordDeep(dw, localdom.infeasible());
      ++tr_deep;
      if (localdom.infeasible()) ++tr_deep_ref;
      if (stats) {
        stats->deep.fetch_add(1, std::memory_order_relaxed);
        if (localdom.infeasible()) {
          stats->deep_refuted.fetch_add(1, std::memory_order_relaxed);
          int64_t no = -1;
          stats->first_deep_hit_eval.compare_exchange_strong(no,
                                                             worker.evals);
        }
      }
    } else {
      bnb_anatomy::Scope anat(bnb_anatomy::kProbeUndo);
      localdom.clearPropagationQueues();
    }
    const bool inf = localdom.infeasible();
    bnb_anatomy::Scope anat(bnb_anatomy::kProbeUndo);
    localdom.backtrack();
    return inf;
  };
  // The probes leave the domain as they found it, so the pins wait until the
  // last probe.  Pinning inside the loop barely changed a later verdict
  // (nodes 0.998 over 36 dev-set runs), and every later probe propagated
  // the pin and backtracked its consequences.
  std::vector<HighsInt> topin;
  localdom.setPropagateRoundLimit(1);
  // Rotation (opt-in): an exploring evaluation with the gate closed visits
  // the candidates from the cursor on, so the allowance reaches different
  // candidates each time.  Every candidate is still probed (shallow at
  // least) and the pins are applied after the loop, so only which
  // candidates go deep changes.
  size_t rot = 0;
  const bool rotate =
      exploring && lambdaProbeExploreRotate() && !cand.empty() &&
      !worker.deepWanted();
  if (rotate) rot = (size_t)(worker.explore_cursor % (int64_t)cand.size());
  int64_t deep_in_eval = 0;
  // Survivor skip (HBS_LAMBDA_PROBE_SURVIVOR_SKIP): the marks apply when
  // this node descends from the last probed evaluation (its stack starts
  // with that evaluation's stack, pins included).  R26 census, seed 0: at a
  // re-evaluation 0-8 of 1170-25265 earlier deep survivors refute (OR,
  // general30, lseu, ic97, interKP), in a child 0.3-2.5 %.
  const int surv_mode = lambdaProbeSurvivorSkip();
  const int surv_age = lambdaProbeSurvivorAge();
  bool surv_desc = false;
  if (surv_mode > 0) {
    if (worker.surv_mark.size() != (size_t)np) {
      worker.surv_mark.assign(np, 0);
      worker.surv_marked.clear();
      worker.surv_stack.clear();
    }
    if (!worker.surv_marked.empty() &&
        stack.size() >= worker.surv_stack.size()) {
      surv_desc = true;
      for (size_t q = 0; q < worker.surv_stack.size(); ++q) {
        const HighsDomainChange& a = worker.surv_stack[q];
        const HighsDomainChange& b = stack[q];
        if (a.column != b.column || a.boundval != b.boundval ||
            a.boundtype != b.boundtype || a.isRow != b.isRow) {
          surv_desc = false;
          break;
        }
      }
    }
    if (!surv_desc) {
      for (HighsInt i : worker.surv_marked) worker.surv_mark[i] = 0;
      worker.surv_marked.clear();
    }
  }
  const bool surv_reeval = surv_desc && worker.in_reeval;
  const bool surv_costly =
      surv_mode >= 2 && worker.deep_n > 0 &&
      worker.deep_spent >= lambdaProbeSurvivorMinWork() * (double)worker.deep_n;
  // the marks of this pass: (pair, mark); a pair without an entry is unmarked
  std::vector<std::pair<HighsInt, uint8_t>> surv_next;
  for (size_t k = 0; k < cand.size(); ++k) {
    const auto& c = cand[(k + rot) % cand.size()];
    const double ew0 = explore_work;
    const HighsInt dc = c.second;
    const uint8_t mark = surv_desc ? worker.surv_mark[c.first] : 0;
    if (mark > 0 && surv_reeval) {
      surv_next.emplace_back(c.first, mark);
      continue;
    }
    const bool shallow_only =
        mark > 0 && surv_costly && (int)mark <= surv_age;
    if (shallow_only && surv_mode >= 3) {
      // mode 3: not probed at all, the mark ages
      surv_next.emplace_back(c.first, (uint8_t)(mark + 1));
      continue;
    }
    // Tier 1 first: lambda_i <= 0 already crosses a row of lambda_i's own
    // column at the current activities -- the infeasibility the bound change
    // itself would flag, read without making it.
    bnb_anatomy::Scope anat_t1(bnb_anatomy::kProbeTier1);
    const bool tier1 = localdom.upperBoundChangeInfeasible(dc, 0.0);
    anat_t1.close();
    if (tier1) {
      if (stats) stats->tier1.fetch_add(1, std::memory_order_relaxed);
      topin.push_back(c.first);
    } else {
      if (stats) stats->shallow.fetch_add(1, std::memory_order_relaxed);
      no_deep = shallow_only;
      const bool ref =
          refuted(HighsDomainChange(0.0, dc, HighsBoundType::kUpper));
      no_deep = false;
      if (ref) {
        ++tr_ref;
        if (stats) stats->refuted.fetch_add(1, std::memory_order_relaxed);
        topin.push_back(c.first);
      } else if (surv_mode > 0) {
        if (explore_work > ew0)
          surv_next.emplace_back(c.first, 1);
        else if (shallow_only)
          surv_next.emplace_back(c.first, (uint8_t)(mark + 1));
      }
    }
    if (explore_work > ew0) ++deep_in_eval;
  }
  localdom.setPropagateRoundLimit(-1);
  if (rotate) {
    worker.explore_cursor += deep_in_eval;
    // pins in candidate order, as without the rotation
    std::sort(topin.begin(), topin.end());
  }
  if (grow_cap > 0.0 && exploring) {
    if (worker.deep_hits_total > hits_before)
      worker.explore_lps = HighsLambdaProbeWorker::kDeepExploreLps;
    else
      worker.explore_lps = std::min(grow_cap, 2.0 * worker.explore_lps);
  }

  bnb_anatomy::Scope anat_pins(bnb_anatomy::kProbePins);
  HighsInt nfix = 0;
  for (HighsInt i : topin) {
    if (localdom.infeasible()) break;
    // only a pin that tightens the local domain counts
    const HighsDomainChange chg = primalPin(model, i);
    const bool lower = chg.boundtype == HighsBoundType::kLower;
    const double cur = lower ? (chg.isRow ? localdom.row_lower_[chg.column]
                                          : localdom.col_lower_[chg.column])
                             : (chg.isRow ? localdom.row_upper_[chg.column]
                                          : localdom.col_upper_[chg.column]);
    if (lower ? chg.boundval <= cur + feastol : chg.boundval >= cur - feastol)
      continue;
    localdom.changeBound(chg, HighsDomain::Reason::unspecified());
    ++nfix;
  }

  if (surv_mode > 0) {
    for (HighsInt i : worker.surv_marked) worker.surv_mark[i] = 0;
    worker.surv_marked.clear();
    if (!localdom.infeasible()) {
      for (const auto& e : surv_next) {
        worker.surv_mark[e.first] = e.second;
        worker.surv_marked.push_back(e.first);
      }
      worker.surv_stack.assign(stack.begin(), stack.end());
    }
  }
  worker.recordYield(gated, nfix);
  worker.probe_n = HighsLambdaProbeWorker::kYieldDecay * worker.probe_n +
                   (double)cand.size();
  worker.pin_n =
      HighsLambdaProbeWorker::kYieldDecay * worker.pin_n + (double)nfix;

  if (nfix == 0 && !localdom.infeasible()) {
    worker.last_pos = (HighsInt)stack.size();
    if (!stack.empty()) worker.last_chg = stack.back();
  } else {
    worker.last_pos = -1;
  }
  worker.work += (double)(localdom.getPropWork() - w0) + (double)np;
  if (trace)
    fprintf(stderr,
            "[lambda-probe-trace] eval %lld depth %d open %d explore %d gated "
            "%d cand %d tier1 %d refuted %lld deep %lld deep_refuted %lld "
            "pins %d meanlp %.0f deep_spent %.0f lpwork %.0f hits %.3f\n",
            (long long)worker.evals, (int)localdom.getBranchDepth(),
            (int)tr_open, (int)exploring, (int)gated, (int)cand.size(),
            (int)(topin.size() - tr_ref), (long long)tr_ref,
            (long long)tr_deep, (long long)tr_deep_ref, (int)nfix,
            worker.meanLpWork(), worker.deep_spent,
            HighsLambdaProbeWorker::kWorkPerTick * worker.lp_ticks_all,
            worker.deep_hits);
  if (stats) {
    stats->probed.fetch_add(1, std::memory_order_relaxed);
    stats->cand.fetch_add((int64_t)cand.size(), std::memory_order_relaxed);
    stats->pins.fetch_add(nfix, std::memory_order_relaxed);
    stats->work.fetch_add(localdom.getPropWork() - w0 + np,
                          std::memory_order_relaxed);
    stats->mix((uint64_t)cand.size());
    stats->mix((uint64_t)(localdom.getPropWork() - w0));
    for (HighsInt i : topin) stats->mix((uint64_t)i);
    stats->mix((uint64_t)nfix);
  }
  return nfix;
}
