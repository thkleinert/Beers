/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsLpRelaxation.h"
#include "bilevel/core/det_effort.hpp"
#include "util/HighsNodeLpTrace.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cxxabi.h>
#include <execinfo.h>
#include <condition_variable>
#include <functional>
#include <memory>
#include <thread>

#include "bilevel/data/env_flag.hpp"
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <mutex>
#include <set>

#include "lp_data/HighsSolve.h"  // For useIpm()
#include "simplex/SimplexConst.h"
#include "lp_iface/HighsLpBackend.h"
#include "parallel/HighsParallel.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsDomain.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsMipWorker.h"
#include "mip/HighsPseudocost.h"
#include "mip/MipTimer.h"
#include "util/HighsCDouble.h"
#include "util/HighsHash.h"

// The MIP layer indexes the LP with HighsInt and hands its index arrays to
// the interface unconverted.
static_assert(std::is_same<LpIndex, HighsInt>::value,
              "HighsLpRelaxation passes HighsInt index arrays as LpIndex");

void HighsLpRelaxation::setProfiling(HighsProfiling* profiling) {
  assert(profiling);
  // HiGHS-only set-up: Highs::optimizeLp needs a profiling target.
  if (HighsLpBackend* backend = HighsLpBackend::from(lpsolver.get()))
    backend->setProfiling(profiling);
}

void HighsLpRelaxation::setSingleThreadedProfiling(HighsProfiling* profiling) {
  if (HighsLpBackend* backend = HighsLpBackend::from(lpsolver.get()))
    backend->initializeSingleThreadedProfiling(profiling);
}

HighsLpRelaxation::ModelView HighsLpRelaxation::getModelView() const {
  return ModelView{lpsolver->numCols(),      lpsolver->numRows(),
                   lpsolver->colCostData(),  lpsolver->colLowerData(),
                   lpsolver->colUpperData(), lpsolver->rowLowerData(),
                   lpsolver->rowUpperData()};
}

HighsLpRelaxation::MatrixView HighsLpRelaxation::getMatrixView() const {
  MatrixView view;
  // Required of every backend (LpSolverInterface::colwiseMatrixData).
  const bool ok =
      lpsolver->colwiseMatrixData(view.start, view.index, view.value);
  assert(ok);
  (void)ok;
  return view;
}

void HighsLpRelaxation::exportLp(HighsLp& lp) const {
  LpModel model;
  lpsolver->getModel(model);
  HighsLpBackend::toHighsLp(std::move(model), lp);
  // What loadModel passed besides the structure: the source model's names
  // (cut rows got blank names from addRows), its model and objective names,
  // and the bilevel_ annotations after loadModel's clear().
  const HighsLp& source = *mipsolver.model_;
  lp.model_name_ = source.model_name_;
  lp.objective_name_ = source.objective_name_;
  if (!source.col_names_.empty()) lp.col_names_ = source.col_names_;
  if (!source.row_names_.empty()) {
    const HighsInt num_model_row = mipsolver.numRow();
    lp.row_names_.assign(source.row_names_.begin(),
                         source.row_names_.begin() + num_model_row);
    lp.row_names_.resize(lp.num_row_);
  }
  lp.bilevel_ = source.bilevel_;
  lp.bilevel_.clear();
  lp.origin_name_ = "Original";
}

void HighsLpRelaxation::getBasisStatuses(
    std::vector<LpBasisStatus>& col_status,
    std::vector<LpBasisStatus>& row_status) const {
  const HighsInt num_col = lpsolver->numCols();
  const HighsInt num_row = lpsolver->numRows();
  col_status.resize(num_col);
  row_status.resize(num_row);
  for (HighsInt col = 0; col < num_col; col++)
    col_status[col] = lpsolver->colBasisStatus(col);
  for (HighsInt row = 0; row < num_row; row++)
    row_status[row] = lpsolver->rowBasisStatus(row);
}

void HighsLpRelaxation::getBasis(HighsBasis& basis) const {
  LpBasis lp_basis;
  lpsolver->getBasis(lp_basis);
  HighsLpBackend::toHighsBasis(lp_basis, basis);
  // A valid HiGHS basis is always "useful" (Highs::setBasis and the solves
  // set both); the neutral basis has no such flag.
  basis.useful = basis.valid;
}

LpReturn HighsLpRelaxation::setBasis(const HighsBasis& basis) {
  LpBasis lp_basis;
  toLpBasis(basis, lp_basis);
  return lpsolver->setBasis(lp_basis);
}

void HighsLpRelaxation::toLpBasis(const HighsBasis& from, LpBasis& to) {
  HighsLpBackend::fromHighsBasis(from, to);
}

bool HighsLpRelaxation::basisConsistent(const LpBasis& basis) const {
  const HighsInt num_col = lpsolver->numCols();
  const HighsInt num_row = lpsolver->numRows();
  if ((HighsInt)basis.col_status.size() != num_col ||
      (HighsInt)basis.row_status.size() != num_row)
    return false;
  HighsInt num_basic = 0;
  for (HighsInt col = 0; col < num_col; col++)
    if (basis.col_status[col] == LpBasisStatus::kBasic) num_basic++;
  for (HighsInt row = 0; row < num_row; row++)
    if (basis.row_status[row] == LpBasisStatus::kBasic) num_basic++;
  return num_basic == num_row;
}

void HighsLpRelaxation::applySettings() { lpsolver->configure(lp_settings_); }

void HighsLpRelaxation::setPresolve(bool on) {
  lp_settings_.presolve = on ? LpToggle::kOn : LpToggle::kOff;
  applySettings();
}

void HighsLpRelaxation::setOutput(bool on) {
  lp_settings_.output = on ? LpToggle::kOn : LpToggle::kOff;
  applySettings();
}

void HighsLpRelaxation::setPrimalFeasibilityTolerance(double tol) {
  lp_settings_.primal_feasibility_tolerance = tol;
  applySettings();
}

void HighsLpRelaxation::setSimplexMethod(LpMethod method) {
  assert(method == LpMethod::kDualSimplex ||
         method == LpMethod::kPrimalSimplex);
  simplex_method_ = method;
  lp_settings_.method = method;
  applySettings();
}

void HighsLpRelaxation::setDefaultMethod(LpMethod method) {
  lp_settings_.method = method;
  applySettings();
}

// Path and performance only: primal simplex bound perturbation changes the
// iterates, not what an optimal answer means.
void HighsLpRelaxation::disablePrimalBoundPerturbation() {
  if (HighsLpBackend* backend = HighsLpBackend::from(lpsolver.get()))
    backend->setHighsOptionValue(
        "primal_simplex_bound_perturbation_multiplier", 0.0);
}

void HighsLpRelaxation::setSerialNodeLps() {
  lp_settings_.parallel = LpToggle::kOff;
  applySettings();
}

bool HighsLpRelaxation::pinMipNodesEnabled() {
  static const bool on = [] {
    const char* v = std::getenv("HBS_PIN_MIP_NODES");
    return v && std::string(v) == "1";
  }();
  return on;
}

// Default on (M8b panel: B&B 0.835x of the MIP-node route without it, SB
// time share 0.21-0.33 -> 0.09-0.16, main-tree engine restarts 247-475 ->
// 12-116); inert unless a tree route is on.  HBS_PIN_STRONG=0 keeps trials
// native.
bool HighsLpRelaxation::pinStrongEnabled() {
  static const bool on = [] {
    const char* v = std::getenv("HBS_PIN_STRONG");
    return !v || std::string(v) == "1";
  }();
  return on;
}

// Default off (M8b panel: no gain; dives run on their own LP copies, so they
// never evicted the tree's engine, and each copy pays a workspace load).
bool HighsLpRelaxation::pinDiveEnabled() {
  static const bool on = [] {
    const char* v = std::getenv("HBS_PIN_DIVE");
    return v && std::string(v) == "1";
  }();
  return on;
}

bool HighsLpRelaxation::pinSepaEnabled() {
  static const bool on = [] {
    const char* v = std::getenv("HBS_PIN_SEPA_ROUTE");
    return v == nullptr || std::string(v) != "0";
  }();
  return on;
}

// Default off (M10, reports/M10-seam-log.md): root seconds geo 1.002 over
// 10 instances x 2 seeds, 0 declines, objectives identical; the routable
// root LP time is milliseconds except where the separation LP is large
// (neos-933966: 8.8-11.5 s -> 6.1-8.0 s), and the root cut loop can follow
// another degenerate vertex (general30-10: 11 -> 13 rounds, another tree).
bool HighsLpRelaxation::pinRootEnabled() {
  static const bool on = [] {
    const char* v = std::getenv("HBS_PIN_ROOT_ROUTE");
    return v != nullptr && std::string(v) == "1";
  }();
  return on;
}

// M11 (HBS_PIN_PROBE_ROUTE, default on; =0 native): the complementarity
// probe's warm re-solves on the engine (inert when HBS_PIN_NODE_LP=0).
// Panel (reports/M11-seam-log.md, 8 instances x 2 seeds): probe LP wall geo
// 0.39-0.43x, root 0.68-0.74x, total of solved runs 0.90x, fixings
// identical in 15 of 16 runs (OR30x100-10 seed 0: one more), objectives
// identical, 0 declines.
// 0 off; else the restore policy (HBS_PIN_PROBE_RESTORE, diagnostic): 1
// chain (each probe solve warm from the previous one's end state, as the
// native probe), 2 base (every probe from the pass base's checkpoint, the
// decided sides replayed), 3 optimal (checkpoint at every Optimal probe
// solve, restored after any other outcome), 4 rebase (default: base
// checkpoint, re-solved and re-taken before the next probe once sides were
// decided).  M11 census: chain 1.4-1.6x native LP wall on xu (iterations
// 3.4x, cutoff claims late, 28 limit-outs, 13 fixings lost), base replays
// the decisions (xu 112 iterations/probe), optimal loses OR5x250 fixings
// (200 limit-outs); rebase keeps every fixing at 0.15-0.4x native LP wall.
int HighsLpRelaxation::pinProbeMode() {
  static const int mode = [] {
    // Off with the engine (HBS_PIN_NODE_LP, parsed as HighsLpBackend does):
    // the route's solves would decline anyway, but its mechanics (the
    // pre-sniff copy's extra warm solve, the probe hints) changed native
    // probe passes (A4: eilB101_0_100 617 -> 1288 nodes at
    // HBS_PIN_NODE_LP=0 since f75d6363f).
    const char* n = std::getenv("HBS_PIN_NODE_LP");
    if (n != nullptr && std::string(n) != "1") return 0;
    const char* v = std::getenv("HBS_PIN_PROBE_ROUTE");
    if (v != nullptr && std::string(v) == "0") return 0;
    const char* r = std::getenv("HBS_PIN_PROBE_RESTORE");
    const std::string s = r ? r : "rebase";
    return s == "chain" ? 1 : s == "base" ? 2 : s == "optimal" ? 3 : 4;
  }();
  return mode;
}

bool HighsLpRelaxation::pinProbeEnabled() { return pinProbeMode() > 0; }

// M11b (HBS_PIN_PROBE_COPIES, default on; =0 native): the probe's other LP
// copies -- the pre-sniff copy (after its native warm solve) and the
// parallel pass's side workers (each on its own thread, own backend, own
// engine) -- route their probe solves like complprobelp.  Needs the route
// (pinProbeEnabled) and pin engines without shared mutable state (M11b).
// M11b (reports/M11b-seam-log.md): fixings identical at -j 1 (xuLarge1000-1,
// OR5x250, neos-933966); sniff LP xu 0.16 -> 0.08 s, neos unchanged (~3 s
// of 1000-iteration limit-outs at native per-iteration speed).  Parallel
// pass (HBS_DETERMINISTIC=0 -j 4): probe LP wall summed over workers xu
// 11.0-11.3 -> 5.2-5.5 s, air04 9.3-10.7 -> 5.2-6.4, air03 18 -> 13, root
// xu 8.4-8.6 -> 6.6-6.7, air04 10.1-10.8 -> 8.0-8.2; 0 declines.
bool HighsLpRelaxation::pinProbeCopiesEnabled() {
  static const bool on = [] {
    const char* v = std::getenv("HBS_PIN_PROBE_COPIES");
    return v == nullptr || std::string(v) != "0";
  }();
  return on && pinProbeEnabled();
}

// R9 (HBS_PIN_PROBE_GUARD): the probe route's wall-rate guard
// (ProbeRouteGuard).  Default on in wall mode (HBS_DETERMINISTIC=0) only: its
// verdict reads the wall clock, which the deterministic contract excludes
// (docs/determinism.md); =1 forces it on, =0 off.  Its unit of comparison is
// the CAPPED solve: a probe solve that hits its iteration cap has done
// exactly the cap's iterations from a probe start on either solver, so its
// wall per iteration compares the two solvers on the same work.  Converged
// solves are not compared: there the engine's checkpoint restore changes the
// iteration count itself (opm2-z10-s4: engine sides 2-3 iterations where
// native's chain caps out at 200), so neither a per-iteration nor a per-side
// rate is like for like.  A route whose sides never cap out is never sampled.
// HBS_PIN_PROBE_GUARD_RATIO (default 1.2): the engine/native ratio above
// which the probe LP goes native.  HBS_PIN_PROBE_GUARD_ITERS (default 200,
// one capped side): capped iterations per sample.  The engine sample ends
// at the first capped solve, before the first base re-solve (rebase, 10x
// cap) is due: co-100 paid 3 s for one inside a 400-iteration sample.
// HBS_PIN_PROBE_GUARD_FLOOR_US (default 200): an engine sample at most this
// many microseconds per iteration (a capped side <= 40 ms) is kept without
// a native sample -- there is little to save, and a native sample changes
// a few sides' warm starts.
// Measured (~/benchmarks/pin-node-lp-20261018/reports/R9-probe-route-large-lps.md):
// capped engine sides cost 1.4-6.5x native's on the large MIP-derived LPs
// where the route lost (square47, supportcase6, co-100, irp, nursesched)
// and 0.5-0.8x where it wins (neos-950242, opm2); a size rule does not
// separate them, nor does the LP work count (engine vs native ticks per
// capped iteration: 2.2x on neos-950242 and 2.8x on opm2, where the wall
// ratio is 0.5x and 0.7x).
namespace {
struct ProbeGuardConfig {
  bool on = true;
  double ratio = 1.2;
  int64_t iters = 200;
  double floor_us = 200.0;
  int max_native_solves = 32;
  bool report = false;
};
const ProbeGuardConfig& probeGuardConfig() {
  static const ProbeGuardConfig cfg = [] {
    ProbeGuardConfig c;
    // Wall-clock verdicts are outside the deterministic contract
    // (docs/determinism.md): on by default only in wall mode
    // (HBS_DETERMINISTIC=0); HBS_PIN_PROBE_GUARD=1 forces it on, =0 off.
    c.on = !::highs::bilevel::core::det_effort();
    if (const char* v = std::getenv("HBS_PIN_PROBE_GUARD"))
      c.on = std::string(v) != "0";
    if (const char* v = std::getenv("HBS_PIN_PROBE_GUARD_RATIO"))
      c.ratio = std::max(0.0, std::atof(v));
    if (const char* v = std::getenv("HBS_PIN_PROBE_GUARD_ITERS"))
      c.iters = std::max<int64_t>(1, std::atoll(v));
    if (const char* v = std::getenv("HBS_PIN_PROBE_GUARD_FLOOR_US"))
      c.floor_us = std::max(0.0, std::atof(v));
    c.report = std::getenv("HBS_PIN_NODE_LP_REPORT") != nullptr;
    return c;
  }();
  return cfg;
}
}  // namespace

int HighsLpRelaxation::probeGuardVerdict() const {
  if (!probeGuardConfig().on) return 1;
  switch (probe_guard_.phase) {
    case ProbeRouteGuard::kEngine: return 1;
    case ProbeRouteGuard::kNative: return 2;
    default: return 0;
  }
}

void HighsLpRelaxation::probeGuardRecord(bool engine, bool capped,
                                         double secs, int64_t iters,
                                         double work) {
  const ProbeGuardConfig& cfg = probeGuardConfig();
  ProbeRouteGuard& g = probe_guard_;
  if (!cfg.on) return;
  const char* verdict = nullptr;
  if (g.phase == ProbeRouteGuard::kEngineSample) {
    if (!engine || !capped || iters <= 0) return;
    g.eng_s += secs;
    g.eng_w += work;
    g.eng_it += iters;
    if (g.eng_it < cfg.iters) return;
    if (1e6 * g.eng_s / double(g.eng_it) <= cfg.floor_us) {
      g.phase = ProbeRouteGuard::kEngine;
      verdict = "engine_floor";
    } else {
      g.phase = ProbeRouteGuard::kNativeSample;
      probe_guard_release_ = true;
      return;
    }
  } else if (g.phase == ProbeRouteGuard::kNativeSample) {
    if (engine) return;
    // Native's first probe solve pays its one-time start (measured 2.7 s on
    // square47, 4.4 s on opm2 in the native probe itself): not its rate.
    if (g.nat_solves++ == 0) return;
    if (capped && iters > 0) {
      g.nat_s += secs;
      g.nat_w += work;
      g.nat_it += iters;
    }
    if (g.nat_it >= cfg.iters) {
      const double eng_rate = g.eng_s / double(g.eng_it);
      const double nat_rate = g.nat_s / double(g.nat_it);
      if (eng_rate > cfg.ratio * nat_rate) {
        g.phase = ProbeRouteGuard::kNative;
        verdict = "native";
        // The engine checkpoint is not restored any more; no rebase.
        probe_ckpt_ = false;
        probe_restore_due_ = false;
      } else {
        g.phase = ProbeRouteGuard::kEngine;
        verdict = "engine";
      }
    } else if (g.nat_solves > cfg.max_native_solves) {
      // Native sides that do not cap out: no like-for-like sample.
      g.phase = ProbeRouteGuard::kEngine;
      verdict = "engine_nosample";
    } else {
      return;
    }
  } else {
    return;
  }
  if (cfg.report)
    std::fprintf(stderr,
                 "PIN_NODE_PROBE_GUARD verdict=%s eng_it=%lld eng_us_it=%.1f "
                 "nat_it=%lld nat_us_it=%.1f nat_solves=%d ratio=%.3f "
                 "eng_w_it=%.1f nat_w_it=%.1f\n",
                 verdict, (long long)g.eng_it,
                 g.eng_it > 0 ? 1e6 * g.eng_s / double(g.eng_it) : 0.0,
                 (long long)g.nat_it,
                 g.nat_it > 0 ? 1e6 * g.nat_s / double(g.nat_it) : 0.0,
                 g.nat_solves,
                 g.eng_it > 0 && g.nat_it > 0 && g.nat_s > 0
                     ? (g.eng_s / double(g.eng_it)) /
                           (g.nat_s / double(g.nat_it))
                     : 0.0,
                 g.eng_it > 0 ? g.eng_w / double(g.eng_it) : 0.0,
                 g.nat_it > 0 ? g.nat_w / double(g.nat_it) : 0.0);
}

bool HighsLpRelaxation::pinProbeCheckpoint() {
  probe_ckpt_ = false;
  if (!pin_probe_context_ || pinProbeMode() < 2 ||
      probe_guard_.phase == ProbeRouteGuard::kNative)
    return false;
  HighsLpBackend* backend = HighsLpBackend::from(lpsolver.get());
  if (!backend) return false;
  const bool pair_model = mipsolver.mipdata_->integral_cols.empty() &&
                          mipsolver.mipdata_->numComplementarityPairs() > 0;
  if (!backend->seedProbeEngine(!pair_model)) return false;
  const bool base_optimal = currentLpStatus() == LpStatus::kOptimal &&
                            lpsolver->primalValuesValid();
  probe_ckpt_ = lpsolver->saveIterate() == LpReturn::kOk &&
                backend->hasSavedPinIterate();
  probe_last_capped_ = false;
  probe_base_x_ = false;
  const int chain_rows = pinProbeChainRows();
  if (probe_ckpt_ && base_optimal && chain_rows > 0 && pinProbeMode() == 4 &&
      lpsolver->numRows() >= chain_rows) {
    LpBasis basis;
    if (lpsolver->getBasis(basis) == LpReturn::kOk && basis.valid &&
        basis.col_status.size() == size_t(lpsolver->numCols())) {
      probe_base_col_ = lpsolver->colValues();
      probe_base_row_ = lpsolver->rowValues();
      probe_base_basic_.resize(basis.col_status.size());
      for (size_t j = 0; j < basis.col_status.size(); ++j)
        probe_base_basic_[j] = basis.col_status[j] == LpBasisStatus::kBasic;
      probe_base_x_ = true;
    }
  }
  return probe_ckpt_;
}

// R25 (HBS_PIN_PROBE_CHAIN_CAPPED_ROWS, default 10000; 0 off; rebase mode
// only): on LPs with at least this many rows, a forced side after an
// engine side that hit its iteration cap starts from that capped end state
// (as native's warm chain does) instead of the base checkpoint, when the
// base point violates one of the side's new bounds on a row or on a column
// nonbasic at the base.  From the base, such a side shifts the basic values
// by a dense B^-1 a_j and its pivots leave on rows through the dense part
// of B^-1 (square47: 2220 rho nonzeros per iteration, PRICE over the whole
// matrix, 9-10 ms/it); each capped side restored there pays that again,
// while from the capped state the leaving rows are sparse logicals
// (1-2.5 ms/it, native's chained sides too).  The base stays the start of
// the no-op sides: a base point that satisfies the new bounds is optimal
// at once, and a basic forced column leaves in about one pivot (square47's
// pre-sniff alternates such sides with capped ones).  Pure chaining
// (HBS_PIN_PROBE_RESTORE=chain) loses on nursesched-medium-hint03,
// neos-950242 and opm2-z10-s4, whose sides converge from the base.
int HighsLpRelaxation::pinProbeChainRows() {
  static const int rows = [] {
    const char* v = std::getenv("HBS_PIN_PROBE_CHAIN_CAPPED_ROWS");
    return v ? std::max(0, std::atoi(v)) : 10000;
  }();
  return rows;
}

void HighsLpRelaxation::pinProbeAfterSolve(Status st) {
  if (!pin_probe_context_) return;
  probe_last_capped_ = probe_base_x_ && last_probe_engine_ == 1 &&
                       currentLpStatus() == LpStatus::kIterationLimit;
  if (pinProbeMode() != 3) return;
  probe_restore_due_ = st != Status::kOptimal;
  if (!probe_restore_due_) pinProbeCheckpoint();
}

void HighsLpRelaxation::pinProbeRestore(const HighsDomain* dom) {
  probe_last_chained_ = false;
  if (!probe_ckpt_ || !probeGuardRoutes()) return;
  if (pinProbeMode() == 3 && !probe_restore_due_) return;
  if (dom && probe_last_capped_ && probe_base_x_ &&
      probe_base_col_.size() == size_t(lpsolver->numCols()) &&
      probe_base_row_.size() == size_t(lpsolver->numRows())) {
    const double tol = mipsolver.mipdata_->feastol;
    bool chain = false;
    for (HighsInt c : dom->getChangedCols()) {
      if (c < 0 || size_t(c) >= probe_base_col_.size() ||
          probe_base_basic_[size_t(c)])
        continue;
      const double x = probe_base_col_[size_t(c)];
      if (x < dom->col_lower_[c] - tol || x > dom->col_upper_[c] + tol) {
        chain = true;
        break;
      }
    }
    if (!chain)
      for (HighsInt r : dom->getChangedRows()) {
        if (r < 0 || size_t(r) >= probe_base_row_.size()) continue;
        const double x = probe_base_row_[size_t(r)];
        if (x < dom->row_lower_[r] - tol || x > dom->row_upper_[r] + tol) {
          chain = true;
          break;
        }
      }
    if (chain) {
      probe_last_chained_ = true;
      return;
    }
  }
  probe_restore_due_ = false;
  HighsLpBackend* backend = HighsLpBackend::from(lpsolver.get());
  if (!backend || !backend->hasSavedPinIterate()) {
    probe_ckpt_ = false;
    return;
  }
  lpsolver->restoreIterate();
}

bool HighsLpRelaxation::pinRootRouteApplies() const {
  const HighsMipSolverData* md = mipsolver.mipdata_.get();
  return md && md->root_eval_active_ && !mipsolver.submip &&
         !side_thread_mode_ && !pin_trial_context_ && !pin_dive_context_ &&
         solves_since_load_ > 0 && !md->lps.empty() && &md->lps[0] == this &&
         lpsolver->basisValid();
}

namespace {
// HBS_PIN_ROOT_LOG=<path>: the root census file (nullptr when off).
FILE* rootCensusFile() {
  static FILE* f = [] {
    const char* path = std::getenv("HBS_PIN_ROOT_LOG");
    return path ? std::fopen(path, "w") : nullptr;
  }();
  return f;
}
// The callers of a solve outside HighsLpRelaxation (and std::), demangled,
// without argument lists: up to three frames joined by '<'.
std::string rootCensusCaller() {
  void* frames[16];
  const int n = backtrace(frames, 16);
  char** names = backtrace_symbols(frames, n);
  std::string key;
  int taken = 0;
  for (int k = 1; k < n && taken < 3; ++k) {
    std::string f = names ? names[k] : "?";
    const size_t a = f.find('('), b = f.find('+', a == std::string::npos ? 0 : a);
    if (a == std::string::npos || b == std::string::npos || b == a + 1) continue;
    std::string mangled = f.substr(a + 1, b - a - 1);
    int st = 0;
    char* dm = abi::__cxa_demangle(mangled.c_str(), nullptr, nullptr, &st);
    std::string name = (st == 0 && dm) ? dm : mangled;
    std::free(dm);
    const size_t paren = name.find('(');
    if (paren != std::string::npos) name = name.substr(0, paren);
    if (name.rfind("HighsLpRelaxation::", 0) == 0 || name.rfind("std::", 0) == 0)
      continue;
    key += (taken ? "<" : "") + name;
    ++taken;
  }
  std::free(names);
  for (char& c : key)
    if (c == ' ') c = '_';
  return key.empty() ? "?" : key;
}
}  // namespace

void HighsLpRelaxation::rootCensus(bool before, uint32_t hints,
                                   double seconds) {
  FILE* f = rootCensusFile();
  const HighsMipSolverData* md = mipsolver.mipdata_.get();
  if (before) root_pre_.on = false;
  if (!f || !md || !md->root_eval_active_ || mipsolver.submip ||
      side_thread_mode_)
    return;
  HighsLpBackend* backend = HighsLpBackend::from(lpsolver.get());
  if (before) {
    RootCensusPre& p = root_pre_;
    p = RootCensusPre();
    p.on = true;
    p.warm = lpsolver->basisValid();
    p.first = solves_since_load_ == 0;
    const ModelView v = getModelView();
    RootCensusSnap& s = root_snap_;
    std::vector<std::pair<int, int>> rows(v.num_row);
    for (HighsInt i = 0; i < v.num_row; ++i)
      rows[i] = i < (HighsInt)lprows.size()
                    ? std::make_pair(int(lprows[i].origin),
                                     int(lprows[i].index))
                    : std::make_pair(-1, int(i));
    if (s.valid && (HighsInt)s.col_lower.size() == v.num_col) {
      for (HighsInt j = 0; j < v.num_col; ++j) {
        if (s.col_lower[j] != v.col_lower[j] || s.col_upper[j] != v.col_upper[j])
          ++p.col_bnd;
        if (s.col_cost[j] != v.col_cost[j]) ++p.cost;
      }
      std::map<std::pair<int, int>, HighsInt> old;
      for (size_t i = 0; i < s.rows.size(); ++i) old[s.rows[i]] = HighsInt(i);
      HighsInt kept = 0;
      for (HighsInt i = 0; i < v.num_row; ++i) {
        auto it = old.find(rows[i]);
        if (it == old.end()) {
          ++p.rows_add;
          continue;
        }
        ++kept;
        if (s.row_lower[it->second] != v.row_lower[i] ||
            s.row_upper[it->second] != v.row_upper[i])
          ++p.row_bnd;
      }
      p.rows_del = int(s.rows.size()) - kept;
    } else if (s.valid) {
      p.col_bnd = -1;  // column count changed (restart)
    }
    s.valid = true;
    s.col_lower.assign(v.col_lower, v.col_lower + v.num_col);
    s.col_upper.assign(v.col_upper, v.col_upper + v.num_col);
    s.col_cost.assign(v.col_cost, v.col_cost + v.num_col);
    s.row_lower.assign(v.row_lower, v.row_lower + v.num_row);
    s.row_upper.assign(v.row_upper, v.row_upper + v.num_row);
    s.rows.swap(rows);
    if (backend) {
      p.accepted = backend->pinNodeStats().root_accepted;
      p.declined = backend->pinNodeStats().root_declined;
    }
    return;
  }
  if (!root_pre_.on) return;
  const RootCensusPre& p = root_pre_;
  static long long seq = 0;
  const LpSolveResult& r = lpsolver->lastResult();
  const bool main = !md->lps.empty() && &md->lps[0] == this;
  int engine = 0;
  if (backend) {
    if (backend->pinNodeStats().root_accepted > p.accepted) engine = 1;
    else if (backend->pinNodeStats().root_declined > p.declined) engine = -1;
  }
  std::fprintf(f,
               "ROOTLP seq=%lld obj=%s first=%d warm=%d rows=%d cols=%d "
               "add=%d del=%d colbnd=%d rowbnd=%d cost=%d hints=%u "
               "status=%d iters=%lld ms=%.3f engine=%d lpobj=%.10g "
               "t=%.3f caller=%s\n",
               ++seq, main ? "main" : "aux", int(p.first), int(p.warm),
               int(lpsolver->numRows()), int(lpsolver->numCols()), p.rows_add,
               p.rows_del, p.col_bnd, p.row_bnd, p.cost, unsigned(hints),
               int(r.status), (long long)r.simplex_iterations, 1e3 * seconds,
               engine, r.objective, mipsolver.timer_.read(),
               rootCensusCaller().c_str());
  std::fflush(f);
  root_pre_.on = false;
}

LpSolveRequest HighsLpRelaxation::makeRequest(LpMethod method) const {
  LpSolveRequest request;
  request.method = method;
  // Per solve: the time the MIP has left (HiGHS adds its run clock, as the
  // cumulative time_limit this replaced did).
  // Clamped at 0 (stop at once), as the absolute limit it replaced was.
  request.time_limit = std::max(
      mipsolver.options_mip_->time_limit - mipsolver.timer_.read(), 0.0);
  request.objective_cutoff = objective_cutoff_;
  // The work deadline bounds simplex work only (an interior point solve
  // counts none).
  if (method == LpMethod::kDualSimplex || method == LpMethod::kPrimalSimplex)
    request.work_deadline = work_deadline_;
  return request;
}

const LpSolveResult& HighsLpRelaxation::solveLpWith(LpMethod method,
                                                    uint32_t hints,
                                                    bool trace) {
  LpSolveRequest request = makeRequest(method);
  request.hints = hints;
  // The native warm fast lane also serves roots, probes and auxiliaries.
  // Independent node engines need the narrower actual pure-pair tree route.
  const bool pair_model = mipsolver.mipdata_->integral_cols.empty() &&
                          mipsolver.mipdata_->numComplementarityPairs() > 0;
  if (tree_lp_trace_context_ && !side_thread_mode_ && pair_model)
    request.hints |= kLpHintBilevelPairTree;
  // M8: every other tree node (integer branching, no pairs, sub-MIP trees)
  // under HBS_PIN_MIP_NODES.  An integer branching bound is a column bound
  // edit like a pair pin; cuts and aging are structural epochs the backend
  // answers by dropping the engine (reseed at the next tree solve).
  else if (pin_tree_node_context_ && !side_thread_mode_ &&
           pinMipNodesEnabled())
    request.hints |= kLpHintMipTreeNode;
  // M8b: strong-branching trials and heuristic dive nodes.  A trial is the
  // checkpoint pattern of the engine's contract: saveIterate keeps the
  // node's engine state, the child's bound edits go into the edit log, the
  // trial solves with this request's cutoff and limits, restoreIterate
  // reinstalls the state and the next solve replays the edits since it.
  // Routed under the same tree hint as the search's node solves, so a trial
  // runs on the engine only where the nodes do (a trial of a heuristic
  // search needs HBS_PIN_DIVE as well).
  // M9 follow-up: node separation and aging re-solves of the tree search
  // (the node's LP with cut rows appended / deleted) under the tree route.
  else if (pin_sepa_context_ && !side_thread_mode_ && !pin_trial_context_ &&
           !pin_dive_context_ && pinSepaEnabled()) {
    if (pair_model && !mipsolver.submip)
      request.hints |= kLpHintBilevelPairTree;
    else if (pinMipNodesEnabled())
      request.hints |= kLpHintMipTreeNode;
  }
  // M10: warm root re-solves of the main LP (after cuts, aging, propagated
  // bounds) under their own hint; the pair-tree hint as well on a
  // pure-pair model, so the engine workspace carries on into the tree.
  else if (pinRootEnabled() && pinRootRouteApplies()) {
    request.hints |= kLpHintRootResolve;
    if (pair_model) request.hints |= kLpHintBilevelPairTree;
  }
  // M11: the complementarity probe's private LP copy, past its first
  // (native) solve: each forced side is bound edits since the previous
  // solve (the release of the last side, decided sides, the new force)
  // under the probe's cutoff and iteration cap.  M11b: also the pre-sniff
  // copy and the parallel pass's side workers (setSideThreadMode copies,
  // own backend and engine per thread) when HBS_PIN_PROBE_COPIES gives them
  // the probe context.
  else if (pin_probe_context_ && pinProbeEnabled() &&
           solves_since_load_ > 0 && lpsolver->basisValid() &&
           probeGuardRoutes()) {
    request.hints |= kLpHintComplProbe;
    if (pair_model) request.hints |= kLpHintBilevelPairTree;
  }
  else if (!side_thread_mode_ && (pin_trial_context_ || pin_dive_context_)) {
    const bool route =
        pin_trial_context_
            ? pinStrongEnabled() &&
                  (pin_trial_context_ == 1 || pinDiveEnabled())
            : pinDiveEnabled();
    if (route) {
      if (pair_model && !mipsolver.submip)
        request.hints |= kLpHintBilevelPairTree;
      else if (pinMipNodesEnabled())
        request.hints |= kLpHintMipTreeNode;
    }
  }
  if (pin_trial_context_) request.hints |= kLpHintStrongTrial;
  if (pin_dive_context_) request.hints |= kLpHintHeurDive;
  const bool tree_node = !(request.hints & (kLpHintStrongTrial |
                                             kLpHintHeurDive |
                                             kLpHintRootResolve |
                                             kLpHintComplProbe));
  const bool census = rootCensusFile() != nullptr;
  if (census) rootCensus(true, request.hints, 0.0);
  const auto census_t0 = std::chrono::steady_clock::now();
  static const bool s2_on = std::getenv("HBS_S2_SHADOW") != nullptr;
  LpBasis s2_start;
  const bool s2 = s2_on && tree_node &&
                  (request.hints & kLpHintBilevelPairTree) &&
                  !side_thread_mode_ && lpsolver->basisValid();
  if (s2) lpsolver->getBasis(s2_start);
  s2_shadow_valid = false;
  LpSolveResult result;
  HighsLpBackend* probe_backend =
      (request.hints & kLpHintComplProbe) ? HighsLpBackend::from(lpsolver.get())
                                          : nullptr;
  const int64_t probe_acc0 =
      probe_backend ? probe_backend->pinNodeStats().probe_accepted : 0;
  const int64_t probe_dec0 =
      probe_backend ? probe_backend->pinNodeStats().probe_declined : 0;
  // R9: a probe solve the route would carry (engine, or native under the
  // guard's native sample) feeds the guard.
  const bool guard_solve = pin_probe_context_ && pinProbeEnabled() &&
                           solves_since_load_ > 0 &&
                           (probe_backend != nullptr ||
                            probe_guard_.phase ==
                                ProbeRouteGuard::kNativeSample);
  if (probe_guard_release_ && !(request.hints & kLpHintComplProbe)) {
    probe_guard_release_ = false;
    if (HighsLpBackend* b = HighsLpBackend::from(lpsolver.get()))
      b->dropPinKeepNative();
  }
  const auto guard_t0 = guard_solve ? std::chrono::steady_clock::now()
                                    : std::chrono::steady_clock::time_point();
  const double guard_w0 = guard_solve ? lpsolver->effort() : 0.0;
  if (trace)
    solveTraced(request, result);
  else
    lpsolver->solve(request, result);
  ++solves_since_load_;
  last_probe_engine_ = 0;
  if (probe_backend) {
    if (probe_backend->pinNodeStats().probe_accepted > probe_acc0)
      last_probe_engine_ = 1;
    else if (probe_backend->pinNodeStats().probe_declined > probe_dec0)
      last_probe_engine_ = -1;
    else
      last_probe_engine_ = 2;  // routed, not engine-shaped (native)
  }
  if (guard_solve && last_probe_engine_ != -1)
    probeGuardRecord(last_probe_engine_ == 1,
                     result.status == LpStatus::kIterationLimit,
                     std::chrono::duration<double>(
                         std::chrono::steady_clock::now() - guard_t0)
                         .count(),
                     std::max<int64_t>(0, result.simplex_iterations),
                     lpsolver->effort() - guard_w0);
  if (census)
    rootCensus(false, request.hints,
               std::chrono::duration<double>(
                   std::chrono::steady_clock::now() - census_t0)
                   .count());
  if (tree_node && (request.hints & kLpHintBilevelPairTree)) logPairTreeSolve();
  if (s2) s2ShadowSolve(s2_start);
  return lpsolver->lastResult();
}

// Diagnostic (HBS_PIN_NODE_LP_DIVLOG=<path>): one line per pair-tree solve
// so that two runs (e.g. engine on/off) can be diffed for the first solve
// whose outcome differs.  Per solve: sequence number, status, objective,
// iterations, the pair census of the LP point (pairs with s > tol, with
// lambda > tol, both, both zero), the max-product pair (index, s, lambda),
// a hash of the column values rounded to 1e-7 and of the basis statuses.
// HBS_PIN_NODE_LP_DIVDUMP=<k> also writes solve k's columns (value, lower,
// upper, status), rows (value, lower, upper, status, origin, index) and
// the pair list to <path>.<k>.  Serial trees only (-j 1).
void HighsLpRelaxation::logPairTreeSolve() {
  static FILE* log = [] {
    const char* path = std::getenv("HBS_PIN_NODE_LP_DIVLOG");
    return path ? std::fopen(path, "w") : nullptr;
  }();
  if (!log || side_thread_mode_) return;
  static const long long dump_at = [] {
    const char* v = std::getenv("HBS_PIN_NODE_LP_DIVDUMP");
    return v ? std::atoll(v) : -1LL;
  }();
  static long long seq = 0;
  ++seq;
  const LpSolveResult& r = lpsolver->lastResult();
  const HighsInt ncol = lpsolver->numCols(), nrow = lpsolver->numRows();
  const bool have_x = lpsolver->primalValuesValid() &&
                      (HighsInt)lpsolver->colValues().size() == ncol;
  int n_s = 0, n_l = 0, n_both = 0, n_zero = 0, arg = -1;
  double best = -1, best_s = 0, best_l = 0;
  uint64_t xhash = 1469598103934665603ULL, bhash = 1469598103934665603ULL;
  if (have_x) {
    const std::vector<double>& x = lpsolver->colValues();
    const std::vector<double>& rv = lpsolver->rowValues();
    std::vector<double> act(mipsolver.numRow(), 0.0);
    for (HighsInt i = 0; i < nrow && i < (HighsInt)lprows.size(); ++i)
      if (lprows[i].origin == LpRow::Origin::kModel &&
          lprows[i].index < (HighsInt)act.size())
        act[lprows[i].index] = rv[i];
    const double tol = 1e-7;
    auto census = [&](int id, double sv, double lv) {
      const bool sp = std::fabs(sv) > tol, lp = std::fabs(lv) > tol;
      n_s += sp; n_l += lp; n_both += sp && lp; n_zero += !sp && !lp;
      const double prod = std::fabs(sv) * std::fabs(lv);
      if (prod > best) { best = prod; arg = id; best_s = sv; best_l = lv; }
    };
    int id = 0;
    for (const auto& p : mipsolver.model_->bilevel_.pairs) {
      if (p.first >= 0 && p.first < ncol && p.second >= 0 && p.second < ncol)
        census(id, p.at_upper ? p.bound_val - x[p.first] : x[p.first] - p.bound_val,
               x[p.second]);
      ++id;
    }
    for (const auto& p : mipsolver.model_->bilevel_.row_pairs) {
      if (p.first >= 0 && p.first < (HighsInt)act.size() && p.second >= 0 &&
          p.second < ncol)
        census(id, p.at_upper ? p.bound_val - act[p.first] : act[p.first] - p.bound_val,
               x[p.second]);
      ++id;
    }
    for (HighsInt j = 0; j < ncol; ++j) {
      xhash ^= (uint64_t)(int64_t)std::llround(x[j] * 1e7);
      xhash *= 1099511628211ULL;
    }
  }
  if (lpsolver->basisValid()) {
    for (HighsInt j = 0; j < ncol; ++j) {
      bhash ^= (uint64_t)lpsolver->colBasisStatus(j) + 1;
      bhash *= 1099511628211ULL;
    }
    for (HighsInt i = 0; i < nrow; ++i) {
      bhash ^= (uint64_t)lpsolver->rowBasisStatus(i) + 1;
      bhash *= 1099511628211ULL;
    }
  }
  std::fprintf(log,
               "%lld st=%d obj=%.12g it=%lld rows=%d s=%d l=%d both=%d zero=%d "
               "max=%d:%.6g:%.6g x=%016llx b=%016llx\n",
               seq, (int)r.status, r.objective, (long long)r.simplex_iterations,
               (int)nrow, n_s, n_l, n_both, n_zero, arg, best_s, best_l,
               (unsigned long long)xhash, (unsigned long long)bhash);
  if (seq == dump_at) {
    const std::string path =
        std::string(std::getenv("HBS_PIN_NODE_LP_DIVLOG")) + "." + std::to_string(seq);
    if (FILE* f = std::fopen(path.c_str(), "w")) {
      const ModelView m = getModelView();
      const bool basis = lpsolver->basisValid();
      for (HighsInt j = 0; j < ncol; ++j)
        std::fprintf(f, "c %d %.17g %.17g %.17g %d\n", (int)j,
                     have_x ? lpsolver->colValues()[j] : 0.0, m.col_lower[j],
                     m.col_upper[j], basis ? (int)lpsolver->colBasisStatus(j) : -1);
      for (HighsInt i = 0; i < nrow; ++i)
        std::fprintf(f, "r %d %.17g %.17g %.17g %d %d %d\n", (int)i,
                     have_x ? lpsolver->rowValues()[i] : 0.0, m.row_lower[i],
                     m.row_upper[i], basis ? (int)lpsolver->rowBasisStatus(i) : -1,
                     (int)lprows[i].origin, (int)lprows[i].index);
      int id = 0;
      for (const auto& p : mipsolver.model_->bilevel_.pairs)
        std::fprintf(f, "p %d col %d %d %d %.17g\n", id++, (int)p.first,
                     (int)p.second, (int)p.at_upper, p.bound_val);
      for (const auto& p : mipsolver.model_->bilevel_.row_pairs)
        std::fprintf(f, "p %d row %d %d %d %.17g\n", id++, (int)p.first,
                     (int)p.second, (int)p.at_upper, p.bound_val);
      std::fclose(f);
    }
  }
  std::fflush(log);
}

// S2 diagnostic: see the header.  One line per Optimal pair-tree solve:
// seq, objective (ours, shadow), iterations (ours, shadow), columns that
// differ (all, lambda), then per vertex: violated pairs, sum lambda, lambdas
// > feastol, basic lambdas, basic lambdas at 0, degenerate basics, dual
// degenerate nonbasics, max-product pair and product.
bool HighsLpRelaxation::faceCanonicalPoint(const std::vector<double>& cost,
                                           double dtol,
                                           std::vector<double>& out,
                                           FaceCanonStats& stats) {
  ++stats.calls;
  const LpSolveResult& r = lpsolver->lastResult();
  if (r.status != LpStatus::kOptimal || !lpsolver->primalValuesValid() ||
      !lpsolver->dualValuesValid() || !lpsolver->basisValid()) {
    ++stats.fail_status;
    return false;
  }
  const auto t0 = std::chrono::steady_clock::now();
  const HighsInt ncol = lpsolver->numCols(), nrow = lpsolver->numRows();
  if ((HighsInt)cost.size() != ncol) return false;
  const std::vector<double>& x = lpsolver->colValues();
  const std::vector<double>& cd = lpsolver->colDuals();
  const std::vector<double>& rv = lpsolver->rowValues();
  const std::vector<double>& rd = lpsolver->rowDuals();
  const HighsInt nmodelcol = mipsolver.numCol();
  const ModelView m = getModelView();

  // Face bounds: the node LP's bounds, with every column of nonzero reduced
  // cost (and every integer column) fixed at its value and every row of
  // nonzero dual fixed at its activity.
  std::vector<double>& cl = face_col_lower_;
  std::vector<double>& cu = face_col_upper_;
  std::vector<double>& rl = face_row_lower_;
  std::vector<double>& ru = face_row_upper_;
  cl.assign(m.col_lower, m.col_lower + ncol);
  cu.assign(m.col_upper, m.col_upper + ncol);
  rl.assign(m.row_lower, m.row_lower + nrow);
  ru.assign(m.row_upper, m.row_upper + nrow);
  double obj0 = 0.0;
  for (HighsInt j = 0; j < ncol; ++j) {
    obj0 += m.col_cost[j] * x[j];
    const bool fix = std::fabs(cd[j]) > dtol ||
                     (j < nmodelcol && mipsolver.isColIntegral(j));
    if (fix && cl[j] < cu[j]) {
      const double v = std::max(cl[j], std::min(cu[j], x[j]));
      cl[j] = v;
      cu[j] = v;
    } else if (!fix && cl[j] < cu[j] &&
               lpsolver->colBasisStatus(j) != LpBasisStatus::kBasic) {
      ++stats.dd_nonbasic;  // dual-degenerate nonbasic: the face extends here
    }
  }
  for (HighsInt i = 0; i < nrow; ++i) {
    if (!(std::fabs(rd[i]) > dtol)) continue;
    const double v = std::max(rl[i], std::min(ru[i], rv[i]));
    rl[i] = v;
    ru[i] = v;
  }

  // Persistent face LP: rebuilt (and started primal from the node basis)
  // only when the LP's rows change; otherwise only the bounds move and the
  // previous face optimum's basis -- dual feasible for the unchanged cost
  // on every column it kept fixed -- starts a dual simplex.
  static const bool no_persist = std::getenv("HBS_FACE_CANON_REBUILD") != nullptr;
  if (face_route_ < 0) {
    // R23: route the face LP to the backend's pinlp cleanup lane when it
    // has one (HBS_PIN_FACE_LP=0 keeps the native Highs instance).
    face_route_ = 0;
    static const bool lane_on = [] {
      const char* e = std::getenv("HBS_PIN_FACE_LP");
      return !e || std::string(e) != "0";
    }();
    if (lane_on) {
      std::unique_ptr<LpSolverInterface> lane =
          createLpSolver(lpBackendFromOptions(*mipsolver.options_mip_));
      HighsLpBackend* backend = lane ? HighsLpBackend::from(lane.get()) : nullptr;
      if (backend && backend->pinCleanupEnabled()) {
        LpSettings settings;
        settings.output = LpToggle::kOff;
        settings.presolve = LpToggle::kOff;
        settings.threads = LpThreads::kSerial;
        settings.iteration_limit = 20000;
        if (lane->configure(settings) != LpReturn::kError) {
          backend->setProfiling(mipsolver.profiling_);
          backend->setHighsOptionValue("random_seed", (HighsInt)0);
          face_lane_ = std::move(lane);
          face_route_ = 1;
        }
      }
    }
  }
  if (face_route_ == 1)
    return faceCanonicalLane(cost, obj0, m.col_cost, out, stats, t0, no_persist);
  bool rebuild = !face_lp_ || no_persist ||
                 face_sig_rows_.size() != (size_t)nrow ||
                 face_sig_nnz_ != (int64_t)lpsolver->numNonzeros() ||
                 face_lp_->getModelStatus() != HighsModelStatus::kOptimal;
  if (!rebuild)
    for (HighsInt i = 0; i < nrow; ++i) {
      const LpRow& lr = lprows[i];
      const auto& sg = face_sig_rows_[i];
      if (sg.first != (lr.origin == LpRow::kModel ? lr.index : -1 - lr.index) ||
          sg.second != lr.cutpoolindex) {
        rebuild = true;
        break;
      }
    }
  if (!face_lp_) {
    face_lp_.reset(new Highs());
    Highs& h = *face_lp_;
    h.setOptionValue("output_flag", false);
    h.setOptionValue("presolve", "off");
    h.setOptionValue("solver", "simplex");
    h.setOptionValue("threads", 1);
    h.setOptionValue("random_seed", 0);
    h.setOptionValue("simplex_iteration_limit", 20000);
  }
  Highs& h = *face_lp_;
  bool ok = false;
  bool ready = false;
  if (rebuild) {
    ++stats.rebuilds;
    HighsLp hlp;
    exportLp(hlp);
    hlp.col_cost_ = cost;
    hlp.offset_ = 0.0;
    hlp.col_lower_ = cl;
    hlp.col_upper_ = cu;
    hlp.row_lower_ = rl;
    hlp.row_upper_ = ru;
    face_sig_rows_.resize(nrow);
    for (HighsInt i = 0; i < nrow; ++i)
      face_sig_rows_[i] = {lprows[i].origin == LpRow::kModel
                               ? lprows[i].index
                               : -1 - lprows[i].index,
                           lprows[i].cutpoolindex};
    face_sig_nnz_ = (int64_t)lpsolver->numNonzeros();
    h.setOptionValue("simplex_strategy", (HighsInt)kSimplexStrategyPrimal);
    if (h.passModel(std::move(hlp)) != HighsStatus::kError) {
      LpBasis lb;
      lpsolver->getBasis(lb);
      HighsBasis hb;
      HighsLpBackend::toHighsBasis(lb, hb);
      hb.scattered_dual_edge_weight.clear();
      hb.dse_generation = -1;
      ready = h.setBasis(hb) != HighsStatus::kError;
    }
  } else {
    h.setOptionValue("simplex_strategy", (HighsInt)kSimplexStrategyDual);
    ready = h.changeColsBounds(0, ncol - 1, cl.data(), cu.data()) !=
                HighsStatus::kError &&
            h.changeRowsBounds(0, nrow - 1, rl.data(), ru.data()) !=
                HighsStatus::kError;
  }
  if (ready) {
    stats.setup_seconds += std::chrono::duration<double>(
                               std::chrono::steady_clock::now() - t0)
                               .count();
    const double tick0 = h.cumulativeSyntheticTick();
    h.run();
    stats.ticks += h.cumulativeSyntheticTick() - tick0;
    stats.iters += h.getInfo().simplex_iteration_count;
    if (h.getModelStatus() == HighsModelStatus::kOptimal) {
      const std::vector<double>& z = h.getSolution().col_value;
      double obj1 = 0.0;
      for (HighsInt j = 0; j < ncol; ++j) obj1 += m.col_cost[j] * z[j];
      if (obj1 <= obj0 + 1e-6 * (1.0 + std::fabs(obj0))) {
        out = z;
        ok = true;
        ++stats.ok;
        // Invariance check (HBS_FACE_CANON_CHECK=1, diagnostic): re-solve
        // the same face LP cold (a different start vertex) and compare.
        static const bool check =
            std::getenv("HBS_FACE_CANON_CHECK") != nullptr;
        if (check) {
          const HighsBasis keep = h.getBasis();
          h.clearSolver();
          h.run();
          ++stats.check_calls;
          if (h.getModelStatus() == HighsModelStatus::kOptimal) {
            const std::vector<double>& z2 = h.getSolution().col_value;
            double md = 0.0;
            for (HighsInt j = 0; j < ncol; ++j)
              md = std::max(md, std::fabs(z2[j] - out[j]) /
                                    (1.0 + std::fabs(out[j])));
            stats.check_maxdiff = std::max(stats.check_maxdiff, md);
            if (md > 1e-6) ++stats.check_diff;
          }
          h.setBasis(keep);
        }
      } else {
        ++stats.fail_obj;
      }
    } else {
      ++stats.fail_status;
      static const bool dbg = std::getenv("HBS_FACE_CANON_DEBUG") != nullptr;
      if (dbg)
        std::fprintf(stderr, "[face-canon-dbg] status %s rebuild %d iters %d\n",
                     h.modelStatusToString(h.getModelStatus()).c_str(),
                     (int)rebuild, (int)h.getInfo().simplex_iteration_count);
    }
  }
  stats.seconds += std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - t0)
                       .count();
  return ok;
}

// R23 lane form of faceCanonicalPoint's solve (face_route_ == 1): the face
// bounds already sit in face_col_lower_ / ... ; the lane LP receives only the
// entries that changed since its previous solve (the cleanup lane then
// applies them as sparse PinEdits), or the whole LP on a rebuild with the
// node basis as its start.  Same acceptance rule as the native form.
bool HighsLpRelaxation::faceCanonicalLane(
    const std::vector<double>& cost, double obj0, const double* model_cost,
    std::vector<double>& out, FaceCanonStats& stats,
    std::chrono::steady_clock::time_point t0, bool no_persist) {
  LpSolverInterface& L = *face_lane_;
  const HighsInt ncol = lpsolver->numCols(), nrow = lpsolver->numRows();
  const std::vector<double>& cl = face_col_lower_;
  const std::vector<double>& cu = face_col_upper_;
  const std::vector<double>& rl = face_row_lower_;
  const std::vector<double>& ru = face_row_upper_;
  bool rebuild = no_persist || L.numCols() != ncol || L.numRows() != nrow ||
                 face_sig_rows_.size() != (size_t)nrow ||
                 face_sig_nnz_ != (int64_t)lpsolver->numNonzeros() ||
                 L.lastResult().status != LpStatus::kOptimal;
  if (!rebuild)
    for (HighsInt i = 0; i < nrow; ++i) {
      const LpRow& lr = lprows[i];
      const auto& sg = face_sig_rows_[i];
      if (sg.first != (lr.origin == LpRow::kModel ? lr.index : -1 - lr.index) ||
          sg.second != lr.cutpoolindex) {
        rebuild = true;
        break;
      }
    }
  bool ready = false;
  if (rebuild) {
    ++stats.rebuilds;
    HighsLp hlp;
    exportLp(hlp);
    hlp.col_cost_ = cost;
    hlp.offset_ = 0.0;
    hlp.col_lower_ = cl;
    hlp.col_upper_ = cu;
    hlp.row_lower_ = rl;
    hlp.row_upper_ = ru;
    face_sig_rows_.resize(nrow);
    for (HighsInt i = 0; i < nrow; ++i)
      face_sig_rows_[i] = {lprows[i].origin == LpRow::kModel
                               ? lprows[i].index
                               : -1 - lprows[i].index,
                           lprows[i].cutpoolindex};
    face_sig_nnz_ = (int64_t)lpsolver->numNonzeros();
    if (HighsLpBackend::loadHighsLpInto(L, std::move(hlp)) != LpReturn::kError) {
      LpBasis lb;
      lpsolver->getBasis(lb);
      ready = L.setBasis(lb) != LpReturn::kError;
    }
  } else {
    // Sparse diff against the lane LP's current bounds.
    ready = true;
    for (int pass = 0; pass < 2 && ready; ++pass) {
      const HighsInt dim = pass == 0 ? ncol : nrow;
      const double* lo0 = pass == 0 ? L.colLowerData() : L.rowLowerData();
      const double* up0 = pass == 0 ? L.colUpperData() : L.rowUpperData();
      const std::vector<double>& lo = pass == 0 ? cl : rl;
      const std::vector<double>& up = pass == 0 ? cu : ru;
      face_edit_index_.clear();
      face_edit_lower_.clear();
      face_edit_upper_.clear();
      for (HighsInt k = 0; k < dim; ++k)
        if (lo[k] != lo0[k] || up[k] != up0[k]) {
          face_edit_index_.push_back((LpIndex)k);
          face_edit_lower_.push_back(lo[k]);
          face_edit_upper_.push_back(up[k]);
        }
      if (face_edit_index_.empty()) continue;
      const LpIndex num = (LpIndex)face_edit_index_.size();
      ready = (pass == 0 ? L.changeColBounds(num, face_edit_index_.data(),
                                             face_edit_lower_.data(),
                                             face_edit_upper_.data())
                         : L.changeRowBounds(num, face_edit_index_.data(),
                                             face_edit_lower_.data(),
                                             face_edit_upper_.data())) !=
              LpReturn::kError;
    }
  }
  bool ok = false;
  if (ready) {
    stats.setup_seconds += std::chrono::duration<double>(
                               std::chrono::steady_clock::now() - t0)
                               .count();
    LpSolveRequest request;
    request.start = LpStart::kWarm;
    request.method = LpMethod::kDualSimplex;
    request.iteration_limit = 20000;
    request.time_limit = std::max(
        mipsolver.options_mip_->time_limit - mipsolver.timer_.read(), 0.0);
    request.hints = kLpHintBilevelCleanup;
    const double effort0 = L.effort();
    LpSolveResult res;
    const LpReturn rs = L.solve(request, res);
    stats.ticks += L.effort() - effort0;
    stats.iters += res.simplex_iterations;
    if (rs != LpReturn::kError && res.status == LpStatus::kOptimal &&
        L.primalValuesValid()) {
      const std::vector<double>& z = L.colValues();
      double obj1 = 0.0;
      for (HighsInt j = 0; j < ncol; ++j) obj1 += model_cost[j] * z[j];
      if (obj1 <= obj0 + 1e-6 * (1.0 + std::fabs(obj0))) {
        out = z;
        ok = true;
        ++stats.ok;
      } else {
        ++stats.fail_obj;
      }
    } else {
      ++stats.fail_status;
    }
  }
  stats.seconds += std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - t0)
                       .count();
  return ok;
}

bool HighsLpRelaxation::lookaheadBegin(double& obj0) {
  const LpSolveResult& r = lpsolver->lastResult();
  if (r.status != LpStatus::kOptimal || !lpsolver->basisValid()) return false;
  if (!la_lp_) {
    la_lp_.reset(new Highs());
    Highs& h = *la_lp_;
    h.setOptionValue("output_flag", false);
    h.setOptionValue("presolve", "off");
    h.setOptionValue("solver", "simplex");
    h.setOptionValue("threads", 1);
    h.setOptionValue("random_seed", 0);
    h.setOptionValue("simplex_strategy", (HighsInt)kSimplexStrategyDual);
    h.setOptionValue("simplex_iteration_limit", 20000);
  }
  Highs& h = *la_lp_;
  HighsLp hlp;
  exportLp(hlp);
  if (h.passModel(std::move(hlp)) == HighsStatus::kError) return false;
  LpBasis lb;
  lpsolver->getBasis(lb);
  HighsLpBackend::toHighsBasis(lb, la_basis_);
  la_basis_.scattered_dual_edge_weight.clear();
  la_basis_.dse_generation = -1;
  if (h.setBasis(la_basis_) == HighsStatus::kError) return false;
  h.run();
  if (h.getModelStatus() != HighsModelStatus::kOptimal) return false;
  obj0 = h.getInfo().objective_function_value;
  la_basis_ = h.getBasis();
  la_rowmap_.assign(mipsolver.numRow(), -1);
  for (HighsInt i = 0; i < (HighsInt)lprows.size(); ++i)
    if (lprows[i].origin == LpRow::Origin::kModel && lprows[i].index >= 0 &&
        lprows[i].index < (HighsInt)la_rowmap_.size())
      la_rowmap_[lprows[i].index] = i;
  return true;
}

int HighsLpRelaxation::lookaheadChild(bool is_row, HighsInt index,
                                      HighsBoundType bt, double val,
                                      double& obj, long long& iters) {
  if (!la_lp_) return -1;
  Highs& h = *la_lp_;
  const HighsLp& lp = h.getLp();
  HighsInt k = index;
  if (is_row) {
    if (index < 0 || index >= (HighsInt)la_rowmap_.size()) return -1;
    k = la_rowmap_[index];
    if (k < 0) return -1;
  } else if (k < 0 || k >= lp.num_col_) {
    return -1;
  }
  const double lo = is_row ? lp.row_lower_[k] : lp.col_lower_[k];
  const double up = is_row ? lp.row_upper_[k] : lp.col_upper_[k];
  double nlo = lo, nup = up;
  if (bt == HighsBoundType::kLower)
    nlo = std::max(lo, val);
  else
    nup = std::min(up, val);
  if (nlo > nup) nlo = nup;  // tolerance-level crossing: clamp
  if (is_row)
    h.changeRowBounds(k, nlo, nup);
  else
    h.changeColBounds(k, nlo, nup);
  h.setBasis(la_basis_);
  h.run();
  iters += h.getInfo().simplex_iteration_count;
  int res = -1;
  const HighsModelStatus ms = h.getModelStatus();
  if (ms == HighsModelStatus::kOptimal) {
    obj = h.getInfo().objective_function_value;
    res = 0;
  } else if (ms == HighsModelStatus::kInfeasible) {
    res = 1;
  }
  if (is_row)
    h.changeRowBounds(k, lo, up);
  else
    h.changeColBounds(k, lo, up);
  return res;
}

void HighsLpRelaxation::s2ShadowSolve(const LpBasis& start) {
  ++s2_seq;
  static FILE* f = std::fopen(std::getenv("HBS_S2_SHADOW"), "w");
  if (!f) return;
  const LpSolveResult& r = lpsolver->lastResult();
  if (r.status != LpStatus::kOptimal || !lpsolver->primalValuesValid() ||
      !lpsolver->dualValuesValid() || !lpsolver->basisValid())
    return;
  HighsLpBackend* be = HighsLpBackend::from(lpsolver.get());
  if (!be) return;
  HighsLp lp;
  exportLp(lp);
  Highs h;
  h.passOptions(be->highs().getOptions());
  h.setOptionValue("output_flag", false);
  h.setOptionValue("presolve", "off");
  h.setOptionValue("solver", "simplex");
  h.setOptionValue("time_limit", kHighsInf);
  h.setOptionValue("objective_bound", kHighsInf);
  if (h.passModel(lp) == HighsStatus::kError) return;
  HighsBasis hb;
  HighsLpBackend::toHighsBasis(start, hb);
  hb.scattered_dual_edge_weight.clear();
  hb.dse_generation = -1;
  if (h.setBasis(hb) == HighsStatus::kError) return;
  h.run();
  const HighsInt ncol = lpsolver->numCols(), nrow = lpsolver->numRows();
  if (h.getModelStatus() != HighsModelStatus::kOptimal) {
    std::fprintf(f, "%lld shadow_status=%d\n", s2_seq, (int)h.getModelStatus());
    std::fflush(f);
    return;
  }
  const HighsSolution& hs = h.getSolution();
  const HighsBasis& hbo = h.getBasis();
  const double feastol = mipsolver.mipdata_->feastol;
  const auto& pairs = mipsolver.model_->bilevel_.pairs;
  const auto& row_pairs = mipsolver.model_->bilevel_.row_pairs;
  std::vector<char> is_lam(ncol, 0);
  for (const auto& p : pairs)
    if (p.second >= 0 && p.second < ncol) is_lam[p.second] = 1;
  for (const auto& p : row_pairs)
    if (p.second >= 0 && p.second < ncol) is_lam[p.second] = 1;
  const ModelView m = getModelView();
  struct St { int viol = 0, nl = 0, nbl = 0, nbl0 = 0, degb = 0, dd = 0, arg = -1; double suml = 0, best = -1; };
  auto stats = [&](const std::vector<double>& x, const std::vector<double>& rv,
                   const std::vector<double>& cd, const std::vector<double>& rd,
                   const std::function<int(HighsInt)>& colst,
                   const std::function<int(HighsInt)>& rowst) {
    St s;
    std::vector<double> act(mipsolver.numRow(), 0.0);
    for (HighsInt i = 0; i < nrow && i < (HighsInt)lprows.size(); ++i)
      if (lprows[i].origin == LpRow::Origin::kModel &&
          lprows[i].index < (HighsInt)act.size())
        act[lprows[i].index] = rv[i];
    int id = 0;
    auto census = [&](double sv, double lv, HighsInt lc) {
      sv = std::fabs(sv); lv = std::fabs(lv);
      s.viol += std::min(sv, lv) > feastol;
      s.nl += lv > feastol;
      s.suml += lv;
      if (colst(lc) == 1) { ++s.nbl; s.nbl0 += lv <= 1e-9; }
      if (std::min(sv, lv) > feastol && sv * lv > s.best) { s.best = sv * lv; s.arg = id; }
      ++id;
    };
    for (const auto& p : pairs)
      if (p.first >= 0 && p.first < ncol && p.second >= 0 && p.second < ncol)
        census(p.at_upper ? p.bound_val - x[p.first] : x[p.first] - p.bound_val, x[p.second], p.second);
      else ++id;
    for (const auto& p : row_pairs)
      if (p.first >= 0 && p.first < (HighsInt)act.size() && p.second >= 0 && p.second < ncol)
        census(p.at_upper ? p.bound_val - act[p.first] : act[p.first] - p.bound_val, x[p.second], p.second);
      else ++id;
    auto deg = [&](double v, double lo, double up) {
      return (lo > -kHighsInf && std::fabs(v - lo) <= 1e-9 * (1 + std::fabs(lo))) ||
             (up < kHighsInf && std::fabs(v - up) <= 1e-9 * (1 + std::fabs(up)));
    };
    for (HighsInt j = 0; j < ncol; ++j) {
      if (colst(j) == 1) s.degb += deg(x[j], m.col_lower[j], m.col_upper[j]);
      else if (m.col_lower[j] < m.col_upper[j] && std::fabs(cd[j]) <= 1e-7) ++s.dd;
    }
    for (HighsInt i = 0; i < nrow; ++i) {
      if (rowst(i) == 1) s.degb += deg(rv[i], m.row_lower[i], m.row_upper[i]);
      else if (m.row_lower[i] < m.row_upper[i] && std::fabs(rd[i]) <= 1e-7) ++s.dd;
    }
    return s;
  };
  const St a = stats(lpsolver->colValues(), lpsolver->rowValues(), lpsolver->colDuals(),
                     lpsolver->rowDuals(),
                     [&](HighsInt j) { return (int)lpsolver->colBasisStatus(j); },
                     [&](HighsInt i) { return (int)lpsolver->rowBasisStatus(i); });
  const St b = stats(hs.col_value, hs.row_value, hs.col_dual, hs.row_dual,
                     [&](HighsInt j) { return (int)hbo.col_status[j]; },
                     [&](HighsInt i) { return (int)hbo.row_status[i]; });
  int nd = 0, ndl = 0, nbd = 0;
  const std::vector<double>& x = lpsolver->colValues();
  for (HighsInt j = 0; j < ncol; ++j) {
    const bool d = std::fabs(x[j] - hs.col_value[j]) > 1e-6 * (1 + std::fabs(x[j]));
    nd += d; ndl += d && is_lam[j];
    nbd += (int)lpsolver->colBasisStatus(j) != (int)hbo.col_status[j];
  }
  for (HighsInt i = 0; i < nrow; ++i)
    nbd += (int)lpsolver->rowBasisStatus(i) != (int)hbo.row_status[i];
  // R15: reduced-cost fixing opportunity of each vertex: unfixed integral
  // columns whose |reduced cost| exceeds the cutoff gap (A ours, B shadow)
  int rca = 0, rcb = 0;
  const double ulim = mipsolver.mipdata_->upper_limit;
  if (ulim < kHighsInf) {
    const double ga = ulim - r.objective;
    const double gb = ulim - h.getInfo().objective_function_value;
    const std::vector<double>& cda = lpsolver->colDuals();
    for (HighsInt j : mipsolver.mipdata_->integral_cols) {
      if (j >= ncol || m.col_upper[j] - m.col_lower[j] < 0.5) continue;
      rca += std::fabs(cda[j]) > ga + 1e-9 * (1 + std::fabs(ga));
      rcb += std::fabs(hs.col_dual[j]) > gb + 1e-9 * (1 + std::fabs(gb));
    }
  }
  // and the share of each column's range reduced-cost tightening removes,
  // summed over all columns (continuous included)
  double rta = 0, rtb = 0;
  if (ulim < kHighsInf) {
    const double ga = std::max(1e-9, ulim - r.objective);
    const double gb = std::max(1e-9, ulim - h.getInfo().objective_function_value);
    const std::vector<double>& cda = lpsolver->colDuals();
    for (HighsInt j = 0; j < ncol; ++j) {
      const double rng = m.col_upper[j] - m.col_lower[j];
      if (!(rng > 1e-9) || rng == kHighsInf) continue;
      rta += std::min(1.0, std::max(0.0, 1.0 - ga / (std::fabs(cda[j]) * rng + 1e-300)));
      rtb += std::min(1.0, std::max(0.0, 1.0 - gb / (std::fabs(hs.col_dual[j]) * rng + 1e-300)));
    }
  }
  std::fprintf(f,
               "%lld obj=%.10g,%.10g it=%lld,%lld diff=%d,%d,%d "
               "A viol=%d suml=%.6g nl=%d nbl=%d nbl0=%d degb=%d dd=%d arg=%d prod=%.6g "
               "B viol=%d suml=%.6g nl=%d nbl=%d nbl0=%d degb=%d dd=%d arg=%d prod=%.6g "
               "rcfix=%d,%d rctight=%.4g,%.4g\n",
               s2_seq, r.objective, h.getInfo().objective_function_value,
               (long long)r.simplex_iterations, (long long)h.getInfo().simplex_iteration_count,
               nd, ndl, nbd, a.viol, a.suml, a.nl, a.nbl, a.nbl0, a.degb, a.dd, a.arg, a.best,
               b.viol, b.suml, b.nl, b.nbl, b.nbl0, b.degb, b.dd, b.arg, b.best,
               rca, rcb, rta, rtb);
  std::fflush(f);
  s2_shadow_x = hs.col_value;
  s2_shadow_valid = true;
}

void HighsLpRelaxation::getCutPool(HighsInt& num_col, HighsInt& num_cut,
                                   std::vector<double>& cut_lower,
                                   std::vector<double>& cut_upper,
                                   HighsSparseMatrix& cut_matrix) const {
  const ModelView lp = getModelView();
  num_col = lp.num_col;
  HighsInt num_lp_row = lp.num_row;
  HighsInt num_model_row = mipsolver.numRow();
  num_cut = num_lp_row - num_model_row;
  cut_lower.resize(num_cut);
  cut_upper.resize(num_cut);
  // Get a map from row index to cut row index
  std::vector<HighsInt> cut_row_index;
  cut_row_index.assign(num_lp_row, -1);
  HighsInt cut_num = 0;
  for (HighsInt iRow = 0; iRow < lp.num_row; iRow++) {
    if (lprows[iRow].origin != LpRow::Origin::kCutPool) continue;
    cut_row_index[iRow] = cut_num;
    cut_lower[cut_num] = lp.row_lower[iRow];
    cut_upper[cut_num] = lp.row_upper[iRow];
    cut_num++;
  }
  num_cut = cut_num;

  cut_matrix.num_col_ = lp.num_col;
  cut_matrix.num_row_ = num_cut;
  cut_matrix.format_ = MatrixFormat::kRowwise;

  std::vector<HighsInt> cut_matrix_length;
  cut_matrix_length.assign(num_cut, 0);
  const MatrixView a = getMatrixView();
  for (HighsInt iCol = 0; iCol < lp.num_col; iCol++) {
    for (HighsInt iEl = a.start[iCol]; iEl < a.start[iCol + 1]; iEl++) {
      HighsInt iCut = cut_row_index[a.index[iEl]];
      if (iCut >= 0) cut_matrix_length[iCut]++;
    }
  }
  cut_matrix.start_.resize(num_cut + 1);
  cut_matrix.start_[0] = 0;
  HighsInt num_cut_nz = 0;
  for (HighsInt iCut = 0; iCut < num_cut; iCut++) {
    HighsInt length = cut_matrix_length[iCut];
    cut_matrix_length[iCut] = cut_matrix.start_[iCut];
    num_cut_nz += length;
    cut_matrix.start_[iCut + 1] = num_cut_nz;
  }
  cut_matrix.index_.resize(num_cut_nz);
  cut_matrix.value_.resize(num_cut_nz);
  for (HighsInt iCol = 0; iCol < lp.num_col; iCol++) {
    for (HighsInt iEl = a.start[iCol]; iEl < a.start[iCol + 1]; iEl++) {
      HighsInt iCut = cut_row_index[a.index[iEl]];
      if (iCut >= 0) {
        cut_matrix.index_[cut_matrix_length[iCut]] = iCol;
        cut_matrix.value_[cut_matrix_length[iCut]] = a.value[iEl];
        cut_matrix_length[iCut]++;
      }
    }
  }
}

void HighsLpRelaxation::LpRow::get(const HighsMipSolver& mipsolver,
                                   HighsInt& len, const HighsInt*& inds,
                                   const double*& vals) const {
  switch (origin) {
    case kCutPool:
      mipsolver.mipdata_->cutpools[cutpoolindex].getCut(index, len, inds, vals);
      break;
    case kModel:
      mipsolver.mipdata_->getRow(index, len, inds, vals);
      break;
  };
}

HighsInt HighsLpRelaxation::LpRow::getRowLen(
    const HighsMipSolver& mipsolver) const {
  switch (origin) {
    case kCutPool:
      return mipsolver.mipdata_->cutpools[cutpoolindex].getRowLength(index);
    case kModel:
      return mipsolver.mipdata_->ARstart_[index + 1] -
             mipsolver.mipdata_->ARstart_[index];
  };

  assert(false);
  return -1;
}

bool HighsLpRelaxation::LpRow::isIntegral(
    const HighsMipSolver& mipsolver) const {
  switch (origin) {
    case kCutPool:
      return mipsolver.mipdata_->cutpools[cutpoolindex].cutIsIntegral(index);
    case kModel:
      return (mipsolver.mipdata_->rowintegral[index] != 0);
  };

  assert(false);
  return false;
}

double HighsLpRelaxation::LpRow::getMaxAbsVal(
    const HighsMipSolver& mipsolver) const {
  switch (origin) {
    case kCutPool:
      return mipsolver.mipdata_->cutpools[cutpoolindex].getMaxAbsCutCoef(index);
    case kModel:
      return mipsolver.mipdata_->maxAbsRowCoef[index];
  };

  assert(false);
  return 0.0;
}

// CONTRACT for the two slack-bound readers below: they feed
// HighsTransformedLp, whose transformed rows become GLOBALLY pooled cuts, so
// every bound they return must be globally valid.  For a kModel row that
// rules out the LP's own row bounds: row-active complementarity branching
// pins a model row NODE-LOCALLY and flushDomain pushes that pin into
// lpsolver's row_lower_/row_upper_ (see flushDomain and
// rowBoundsLocallyModified), so lprelaxation.rowLower/rowUpper are a
// subtree-local reading.  Read the GLOBAL domain's row bounds instead --
// the same baseline rowBoundsLocallyModified() uses, and the same source
// HighsTransformedLp already uses for column bounds (globaldom_.col_lower_).
// Cut rows are global by construction and keep reading the LP.
//
// Inert today (measured 2026-09-09): in complementarity mode HighsSeparation
// registers only HighsComplementarityCuts and HighsSdCapBoundCuts, both of
// which ignore their transLp argument, and the transformed LP is built
// nowhere else -- so no pinned row currently reaches a pooled cut.  Correct
// by construction here rather than by that distant registration decision.
double HighsLpRelaxation::slackLower(HighsInt row,
                                     const HighsDomain& globaldom) const {
  switch (lprows[row].origin) {
    case LpRow::kCutPool:
      return globaldom.getMinCutActivity(
          mipsolver.mipdata_->cutpools[lprows[row].cutpoolindex],
          lprows[row].index);
    case LpRow::kModel: {
      const HighsInt index = lprows[row].index;
      double rowlower = index < (HighsInt)globaldom.row_lower_.size()
                            ? globaldom.row_lower_[index]
                            : mipsolver.rowLower(index);
      if (rowlower != -kHighsInf) return rowlower;
      return globaldom.getMinActivity(index);
    }
  };

  assert(false);
  return -kHighsInf;
}

double HighsLpRelaxation::slackUpper(HighsInt row,
                                     const HighsDomain& globaldom) const {
  switch (lprows[row].origin) {
    case LpRow::kCutPool:
      return rowUpper(row);
    case LpRow::kModel: {
      const HighsInt index = lprows[row].index;
      double rowupper = index < (HighsInt)globaldom.row_upper_.size()
                            ? globaldom.row_upper_[index]
                            : mipsolver.rowUpper(index);
      if (rowupper != kHighsInf) return rowupper;
      return globaldom.getMaxActivity(index);
    }
  };

  assert(false);
  return kHighsInf;
}

// The HiGHS simplex tuning every relaxation instance gets (and the SD root
// aggregate's plain probe); see the header.  The settings that have a
// neutral meaning (log output, seed, feasibility tolerances) are not written
// here: they reach every backend through LpSettings (relaxationSettings).
void HighsLpRelaxation::applyRelaxationTuning(HighsLpBackend& lpsolver,
                                              const HighsOptions& mo) {
  // (temporary A/B experiment) node LPs pay an O(nnz) scale/unscale
  // round-trip on every solve; presolved MIP matrices are usually
  // well-scaled already.
  if (std::getenv("HIGHS_MIP_LP_NO_SCALING"))
    lpsolver.setHighsOptionValue("simplex_scale_strategy", HighsInt{0});
  // Forward the simplex tuning options to the node LP solver: they are
  // set on the MIP-level Highs instance, which otherwise only passes
  // logging, seed and tolerances through.
  // EXPERIMENT: HBS_NODE_EDGEWT overrides the node-LP dual edge-weight strategy
  // (-1 Choose / 0 Dantzig / 1 Devex / 2 Steepest).  Steepest-edge weight
  // maintenance is costly on tiny warm re-solves; Devex/Dantzig may be cheaper.
  {
    lpsolver.setHighsOptionValue(
        "simplex_dual_edge_weight_strategy",
        (HighsInt)highs::bilevel::util::hbs_env_int(
            "HBS_NODE_EDGEWT",
            (int)mo.simplex_dual_edge_weight_strategy));
  }
  // EXPERIMENT: warm B&B node re-solves start from a near-optimal parent basis;
  // cost perturbation then costs extra cleanup pivots.  HBS_NODE_NO_PERTURB=1
  // disables it for the node LP to measure the iterations/node effect.
  {
    const char* np = std::getenv("HBS_NODE_NO_PERTURB");
    lpsolver.setHighsOptionValue(
        "dual_simplex_cost_perturbation_multiplier",
        (np && std::atoi(np) != 0)
            ? 0.0
            : mo.dual_simplex_cost_perturbation_multiplier);
  }
  // The node LP is the warm, same-dimension re-solve pattern the frozen
  // random-vector reuse was measured on, so enable it HERE rather than
  // globally: on a plain Highs object the option stays off and the simplex
  // reproduces upstream exactly (see HEkk::initialiseSimplexLpRandomVectors).
  lpsolver.setHighsOptionValue("simplex_freeze_random_vectors", true);
  // Same argument for carrying the FTRAN/BTRAN/PRICE density estimates across
  // re-solves: the node LP is the ~20-iteration warm re-solve where a
  // zero-start running average never converges, so it never reaches the dense
  // kernels on a dense LP.  Enabled HERE, not globally, so a plain Highs
  // object re-initialises per solve exactly as upstream does
  // (see HEkk::initialiseControl).
  lpsolver.setHighsOptionValue("simplex_carry_densities", true);
  // The node LP is the only re-installer of a stored basis (backtracks,
  // firstrootbasis), so it is the only place the carried DSE weights are ever
  // read back -- and the only place worth paying the scatter for.
  lpsolver.setHighsOptionValue("simplex_carry_dse_weights", true);
  lpsolver.setHighsOptionValue("simplex_price_strategy", mo.simplex_price_strategy);
  lpsolver.setHighsOptionValue("simplex_update_limit", mo.simplex_update_limit);
  // Do NOT let the MIP-level scale strategy clobber the HIGHS_MIP_LP_NO_SCALING
  // override applied above; only forward it when no-scaling wasn't requested.
  if (!std::getenv("HIGHS_MIP_LP_NO_SCALING"))
    lpsolver.setHighsOptionValue("simplex_scale_strategy", mo.simplex_scale_strategy);
}

LpSettings HighsLpRelaxation::relaxationSettings(const HighsOptions& mo) {
  LpSettings settings;
  settings.output = LpToggle::kOff;
  settings.random_seed = mo.random_seed;
  // Set primal feasibility tolerance for LP solves according to
  // mip_feasibility_tolerance, and smaller tolerance for dual
  // feasibility
  settings.primal_feasibility_tolerance = mo.mip_feasibility_tolerance;
  settings.dual_feasibility_tolerance = mo.mip_feasibility_tolerance * 0.1;
  return settings;
}

HighsLpRelaxation::HighsLpRelaxation(const HighsMipSolver& mipsolver)
    : mipsolver(mipsolver),
      lpsolver(
          createLpSolver(lpBackendFromOptions(*mipsolver.options_mip_))),
      worker_(nullptr) {
  assert(lpsolver);
  // HiGHS-only set-up: the MIP's minimal solve entry (optimizeLp), the
  // barrier solver a basis-less root solve asks for (mip_lp_solver), and the
  // simplex tuning block.
  if (HighsLpBackend* backend = HighsLpBackend::from(lpsolver.get())) {
    backend->setEntry(HighsLpEntry::kOptimizeLp);
    backend->setPinReportLevel(int(mipsolver.submip_level));
    backend->setBarrierSolver(mipsolver.options_mip_->mip_lp_solver ==
                                      kHipoString
                                  ? kHipoString
                                  : kIpxString);
    applyRelaxationTuning(*backend, *mipsolver.options_mip_);
  }
  // Every backend: log output off, the MIP's seed, and the feasibility
  // tolerances the MIP derives from mip_feasibility_tolerance.
  lp_settings_ = relaxationSettings(*mipsolver.options_mip_);
  applySettings();
  status = Status::kNotSet;
  numlpiters = 0;
  avgSolveIters = 0;
  numSolved = 0;
  epochs = 0;
  maxNumFractional = 0;
  lastAgeCall = 0;
  objective = -kHighsInf;
  currentbasisstored = false;
  adjustSymBranchingCol = true;
  solved_first_lp = true;
}

// Used in LP-based primal heuristics (RINS, RENS, tryRoundedPoint,
// randomizedRounding, shifting, feasibilityPump) to create a local LP
// relaxation using the MIP solver's LP relaxation
HighsLpRelaxation::HighsLpRelaxation(const HighsLpRelaxation& other)
    : mipsolver(other.mipsolver),
      lprows(other.lprows),
      fractionalints(other.fractionalints),
      objective(other.objective),
      basischeckpoint(other.basischeckpoint),
      currentbasisstored(other.currentbasisstored),
      adjustSymBranchingCol(other.adjustSymBranchingCol),
      worker_(nullptr) {
  probe_guard_ = other.probe_guard_;
  // clone() is the copy recipe: same options (HiGHS: output_flag off,
  // passOptions), model and basis; no callback, no profiling target.
  lpsolver = other.lpsolver->clone();
  // The sticky state run() turns into requests: the options a copied Highs
  // inherited.
  lp_settings_ = other.lp_settings_;
  simplex_method_ = other.simplex_method_;
  objective_cutoff_ = other.objective_cutoff_;
  colLbBuffer.resize(mipsolver.numCol());
  colUbBuffer.resize(mipsolver.numCol());
  status = Status::kNotSet;
  numlpiters = 0;
  avgSolveIters = 0;
  numSolved = 0;
  epochs = 0;
  maxNumFractional = 0;
  lastAgeCall = 0;
  objective = -kHighsInf;
  solved_first_lp = true;
}

void HighsLpRelaxation::loadModel() {
  solves_since_load_ = 0;
  HighsLp lpmodel = *mipsolver.model_;
  lpmodel.col_lower_ = worker_ ? worker_->getGlobalDomain().col_lower_
                               : mipsolver.mipdata_->getDomain().col_lower_;
  lpmodel.col_upper_ = worker_ ? worker_->getGlobalDomain().col_upper_
                               : mipsolver.mipdata_->getDomain().col_upper_;
  lpmodel.offset_ = 0;
  lprows.clear();
  lprows.reserve(lpmodel.num_row_);
  for (HighsInt i = 0; i != lpmodel.num_row_; ++i)
    lprows.push_back(LpRow::model(i));
  lpmodel.integrality_.clear();
  // CONTRACT: bilevel annotations are indexed against the model that
  // published them. This copy feeds sub-MIPs and the restart presolve, whose
  // column spaces differ, so carrying them over would let a consumer address
  // unrelated columns. Drop them (incl. the SD template); the root solve
  // re-derives presolved-space copies from orig_model_ in runMipPresolve, and
  // a sub-MIP must not use them at all (its incumbent is only a LOCAL bound).
  // Clearing is the safe direction: a sub-MIP that does not separate SD cuts
  // is weaker, never wrong; submip_calls/submip_cuts counters detect the case.
  // (rationale + measurements: docs/presolve_raw_index_contract.md)
  lpmodel.bilevel_.clear();
  HighsInt num_col = lpmodel.num_col_;
  lpsolver->clearSolverState();
  // HiGHS keeps the HighsLp as it is (names, the bilevel_ residue); passModel
  // clears the incumbent model first, as clearModel did.
  HighsLpBackend::loadHighsLpInto(*lpsolver, std::move(lpmodel));
  colLbBuffer.resize(num_col);
  colUbBuffer.resize(num_col);
  // Only the resident main relaxation owns the stream. The vector's fill
  // constructor and heuristic/probe copies must never create trace files.
  if (!node_lp_trace_attempted_ && !mipsolver.submip && mipsolver.mipdata_ &&
      &mipsolver.mipdata_->getLp() == this) {
    node_lp_trace_attempted_ = true;
    const char* trace_path = std::getenv("HBS_NODE_LP_TRACE");
    if (trace_path && *trace_path) {
      // Capture records HEkk state, counters and timing scopes: a feature of
      // the tuned HiGHS backend only.  Other backends refuse it loudly.
      if (!HighsLpBackend::from(lpsolver.get())) {
        highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kWarning,
                     "[node-lp-trace] disabled: requires the highs LP backend "
                     "(selected: %s)\n",
                     lpBackendName(lpsolver->kind()));
      } else if (mipsolver.options_mip_->threads != 1 ||
          mipsolver.options_mip_->parallel == kHighsOnString) {
        highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kWarning,
                     "[node-lp-trace] disabled: requires threads=1 and parallel off\n");
      } else {
        node_lp_trace_.reset(new HighsNodeLpTrace(trace_path, *mipsolver.model_));
      }
    }
  }
}

void HighsLpRelaxation::openProbeTrace(const char* path) {
  if (node_lp_trace_ || !path || !*path || mipsolver.submip) return;
  if (!HighsLpBackend::from(lpsolver.get()) || mipsolver.options_mip_->threads != 1 ||
      mipsolver.options_mip_->parallel == kHighsOnString)
    return;
  node_lp_trace_attempted_ = true;
  node_lp_trace_.reset(new HighsNodeLpTrace(path, *mipsolver.model_));
}

void HighsLpRelaxation::resetToGlobalDomain(const HighsDomain& globaldom) {
  lpsolver->changeColBoundsRange(0, mipsolver.numCol() - 1,
                                 globaldom.col_lower_.data(),
                                 globaldom.col_upper_.data());
  // Rows get the same hard resync as columns.  Without it, LP row bounds
  // rely entirely on the incremental changedrows_ flush discipline
  // (row-active pins, their backtracks, and pending markers carried by
  // domain copies); a single missed marker would leave stale row bounds
  // in the LP with no periodic correction.  Only the model rows are
  // touched -- cut rows are appended behind them.
  if (mipsolver.numRow() > 0 &&
      (HighsInt)globaldom.row_lower_.size() >= mipsolver.numRow())
    lpsolver->changeRowBoundsRange(0, mipsolver.numRow() - 1,
                                   globaldom.row_lower_.data(),
                                   globaldom.row_upper_.data());
}

void HighsLpRelaxation::computeBasicDegenerateDuals(
    double threshold, HighsDomain& localdom, HighsDomain& globaldom,
    HighsConflictPool& conflictpool, HighsPseudocost& pseudocost,
    bool getdualproof) {
  // R15 diagnostic (HBS_DEGDUAL_STATS, print-only): calls, returns for want
  // of a factorization, calls without a degenerate basic integral column,
  // and degenerate basic integral columns found.
  struct DegDualStats {
    long long calls = 0, nofactor = 0, nocand = 0, cand = 0;
    ~DegDualStats() {
      if (calls)
        std::fprintf(stderr,
                     "[degdual-stats] calls %lld nofactor %lld nocand %lld "
                     "cand %lld\n",
                     calls, nofactor, nocand, cand);
    }
  };
  static DegDualStats* dstats =
      std::getenv("HBS_DEGDUAL_STATS") ? new DegDualStats() : nullptr;
  static struct DegDualFlush {
    ~DegDualFlush() { delete dstats; }
  } dflush;
  if (dstats) ++dstats->calls;
  if (!lpsolver->hasFactorization()) {
    if (dstats) ++dstats->nofactor;
    return;
  }

  HighsInt k = 0;
  const ModelView lp = getModelView();
  // The degenerate duals are written into the solution in place (callers
  // read them back through getSolution()).
  const std::vector<double>& col_value = lpsolver->colValues();
  std::vector<double>& col_dual = lpsolver->mutableColDuals();
  const std::vector<double>& row_value = lpsolver->rowValues();
  const std::vector<double>& row_dual = lpsolver->rowDuals();
  for (HighsInt col : mipsolver.mipdata_->integral_cols) {
    if (lpsolver->colBasisStatus(col) != LpBasisStatus::kBasic) continue;
    const double lb = lp.col_lower[col];
    const double ub = lp.col_upper[col];
    if (ub - lb < mipsolver.mipdata_->feastol) continue;

    if (col_value[col] - lb < ub - col_value[col]) {
      if (col_value[col] > lb + mipsolver.mipdata_->feastol) continue;

      col_dual[col] = 1.0;
      ++k;
    } else {
      if (col_value[col] < ub - mipsolver.mipdata_->feastol) continue;

      col_dual[col] = -1.0;
      ++k;
    }
  }

  if (dstats) {
    if (k == 0) ++dstats->nocand;
    dstats->cand += k;
  }
  if (k == 0) return;

  const HighsInt num_row = lp.num_row;
  const HighsInt num_col = lp.num_col;

  if (row_ep.dim < num_row) {
    row_ep.setup(num_row);

    if ((HighsInt)row_ap.values.size() < num_col) {
      row_ap.setDimension(num_col);
      dualproofvals.reserve(num_col);
      dualproofinds.reserve(num_col);
    }
  }

  const HighsInt* basicIndex = lpsolver->basicHeader();

  for (HighsInt row = 0; k > 0; row++) {
    HighsInt var = basicIndex[row];
    if (var >= num_col) continue;
    if (std::fabs(col_dual[var]) != 1.0) continue;

    --k;
    lpsolver->basisInverseRow(row, row_ep);

    double sign = col_dual[var];
    col_dual[var] = 0.0;
    double degenerateColDual = kHighsInf;
    for (HighsInt i = 0; i < row_ep.count; ++i) {
      HighsInt iRow = row_ep.index[i];
      const double lb = lp.row_lower[iRow];
      const double ub = lp.row_upper[iRow];
      if (lb == ub) continue;
      const double dual = row_dual[iRow];

      double val = -sign * row_ep.array[iRow];
      if (val > 0) {
        if (row_value[iRow] - lb > mipsolver.mipdata_->feastol) {
          degenerateColDual = std::min(degenerateColDual, -dual / val);
          if (degenerateColDual < threshold) break;
        }
      } else {
        if (ub - row_value[iRow] > mipsolver.mipdata_->feastol) {
          degenerateColDual = std::min(degenerateColDual, -dual / val);
          if (degenerateColDual < threshold) break;
        }
      }
    }

    if (degenerateColDual < threshold) continue;

    row_ap.clear();
    for (HighsInt i = 0; i < row_ep.count; ++i) {
      HighsInt iRow = row_ep.index[i];

      HighsInt len;
      const HighsInt* inds;
      const double* vals;
      getRow(iRow, len, inds, vals);

      for (HighsInt j = 0; j < len; ++j)
        row_ap.add(inds[j], row_ep.array[iRow] * vals[j]);
    }

    double eps = mipsolver.mipdata_->epsilon;
    row_ap.cleanup(
        [eps](HighsInt, double val) { return std::fabs(val) <= eps; });

    for (HighsInt iCol : row_ap.nonzeroinds) {
      if (iCol == var) continue;

      const double lb = lp.col_lower[iCol];
      const double ub = lp.col_upper[iCol];
      if (lb == ub) continue;
      const double dual = col_dual[iCol];

      double val = sign * row_ap.getValue(iCol);
      if (val > mipsolver.mipdata_->epsilon) {
        if (col_value[iCol] - lb > mipsolver.mipdata_->feastol) {
          degenerateColDual = std::min(degenerateColDual, -dual / val);
          if (degenerateColDual < threshold) break;
        }
      } else if (val < -mipsolver.mipdata_->epsilon) {
        if (ub - col_value[iCol] > mipsolver.mipdata_->feastol) {
          degenerateColDual = std::min(degenerateColDual, -dual / val);
          if (degenerateColDual < threshold) break;
        }
      }
    }

    if (degenerateColDual < threshold) continue;

    if (degenerateColDual == kHighsInf && getdualproof) {
      HighsCDouble rhs = 0;
      for (HighsInt i = 0; i < row_ep.count; ++i) {
        HighsInt iRow = row_ep.index[i];
        const double lb = lp.row_lower[iRow];
        const double ub = lp.row_upper[iRow];

        double val = sign * row_ep.array[iRow];
        if (ub == lb || val > mipsolver.mipdata_->epsilon) {
          rhs += val * ub;
        } else if (val < -mipsolver.mipdata_->epsilon) {
          rhs += val * lb;
        } else {
          rhs += val * row_value[iRow];
        }
      }

      dualproofvals.resize(row_ap.nonzeroinds.size());
      for (HighsInt i = 0; i < (HighsInt)row_ap.nonzeroinds.size(); ++i)
        dualproofvals[i] = sign * row_ap.getValue(row_ap.nonzeroinds[i]);

      HighsDomainChange domchg;
      domchg.column = var;
      if (sign == 1.0) {
        domchg.boundtype = HighsBoundType::kUpper;
        domchg.boundval = lp.col_lower[var];
      } else {
        domchg.boundtype = HighsBoundType::kLower;
        domchg.boundval = lp.col_upper[var];
      }

      localdom.conflictAnalyzeReconvergence(
          domchg, row_ap.nonzeroinds.data(), dualproofvals.data(),
          static_cast<HighsInt>(row_ap.nonzeroinds.size()),
          static_cast<double>(rhs), conflictpool, globaldom, pseudocost);

      continue;
    }

    col_dual[var] = sign * double(degenerateColDual);
  }
}

double HighsLpRelaxation::computeBestEstimate(const HighsPseudocost& ps) const {
  HighsCDouble estimate = objective;

  if (!fractionalints.empty()) {
    // because the pseudocost may be zero, we add an offset to the pseudocost so
    // that we always have some part of the estimate depending on the
    // fractionality.

    HighsCDouble increase = 0.0;
    double offset =
        mipsolver.mipdata_->feastol * std::max(std::abs(objective), 1.0) /
        static_cast<double>(mipsolver.mipdata_->integral_cols.size());

    for (const std::pair<HighsInt, double>& f : fractionalints) {
      increase += std::min(ps.getPseudocostUp(f.first, f.second, offset),
                           ps.getPseudocostDown(f.first, f.second, offset));
    }

    estimate += double(increase);
  }

  return double(estimate);
}

double HighsLpRelaxation::computeLPDegneracy(
    const HighsDomain& localdomain) const {
  if (!lpsolver->dualValuesValid() || !lpsolver->basisValid()) {
    return 1.0;
  }

  LpSolveResult state;
  lpsolver->currentSolveState(state);
  double dualFeasTol = state.max_dual_infeasibility;

  const std::vector<double>& row_dual = lpsolver->rowDuals();
  const std::vector<double>& col_dual = lpsolver->colDuals();
  const ModelView lp = getModelView();

  HighsInt numFixedRows = 0;
  HighsInt numInequalities = 0;
  HighsInt numBasicEqualities = 0;

  for (HighsInt i = 0; i < numRows(); ++i) {
    if (lp.row_lower[i] != lp.row_upper[i]) {
      ++numInequalities;

      if (lpsolver->rowBasisStatus(i) != LpBasisStatus::kBasic) {
        if (std::abs(row_dual[i]) > dualFeasTol) ++numFixedRows;
      }
    } else
      numBasicEqualities +=
          lpsolver->rowBasisStatus(i) == LpBasisStatus::kBasic;
  }

  HighsInt numAlreadyFixedCols = 0;
  HighsInt numFixedCols = 0;
  for (HighsInt i = 0; i < numCols(); ++i) {
    if (lpsolver->colBasisStatus(i) != LpBasisStatus::kBasic) {
      if (std::abs(col_dual[i]) > dualFeasTol)
        ++numFixedCols;
      else if (localdomain.col_lower_[i] == localdomain.col_upper_[i])
        ++numAlreadyFixedCols;
    }
  }

  HighsInt base = numCols() - numAlreadyFixedCols + numInequalities +
                  numBasicEqualities - numRows();

  double degenerateColumnShare =
      base > 0 ? 1.0 - double(numFixedCols + numFixedRows) / base : 0.0;

  double varConsRatio =
      numRows() > 0
          ? double(numCols() + numInequalities + numBasicEqualities -
                   numFixedCols - numFixedRows - numAlreadyFixedCols) /
                numRows()
          : 1.0;
  double fac1 = degenerateColumnShare < 0.8
                    ? 1.0
                    : std::pow(10.0, 10 * (degenerateColumnShare - 0.7));
  double fac2 = varConsRatio < 2.0 ? 1.0 : 10.0 * varConsRatio;

  return fac1 * fac2;
}

void HighsLpRelaxation::addCuts(HighsCutSet& cutset) {
  HighsInt numcuts = cutset.numCuts();
  assert(lpsolver->numRows() == (HighsInt)lprows.size());
  if (numcuts > 0) {
    status = Status::kNotSet;
    currentbasisstored = false;
    basischeckpoint.reset();

    // R12 diagnostic (HBS_LP_CUTLEN_DIAG=1): length of every cut row added
    // to the LP (one line per batch: LP rows before, node count, lengths).
    static const bool cutlenDiag = std::getenv("HBS_LP_CUTLEN_DIAG") != nullptr;
    if (cutlenDiag) {
      std::string lens;
      for (HighsInt i = 0; i != numcuts; ++i)
        lens += " " + std::to_string(cutset.ARstart_[i + 1] - cutset.ARstart_[i]);
      std::fprintf(stderr, "[lpcuts] rows=%d nodes=%lld add=%d len:%s\n",
                   (int)lprows.size(),
                   (long long)mipsolver.mipdata_->num_nodes, (int)numcuts,
                   lens.c_str());
    }
    lprows.reserve(lprows.size() + numcuts);
    for (HighsInt i = 0; i != numcuts; ++i)
      lprows.push_back(LpRow::cut(cutset.cutindices[i], cutset.cutpools[i]));

    bool success =
        lpsolver->addRows(numcuts, cutset.lower_.data(), cutset.upper_.data(),
                          cutset.ARvalue_.size(), cutset.ARstart_.data(),
                          cutset.ARindex_.data(),
                          cutset.ARvalue_.data()) == LpReturn::kOk;
    assert(success);
    (void)success;
    cutset.clear();
  }
}

void HighsLpRelaxation::removeObsoleteRows(bool notifyPool) {
  HighsInt nlprows = numRows();
  HighsInt nummodelrows = getNumModelRows();
  std::vector<HighsInt> deletemask;

  HighsInt ndelcuts = 0;
  for (HighsInt i = nummodelrows; i != nlprows; ++i) {
    assert(lprows[i].origin == LpRow::Origin::kCutPool);
    if (lpsolver->rowBasisStatus(i) == LpBasisStatus::kBasic) {
      if (ndelcuts == 0) deletemask.resize(nlprows);
      ++ndelcuts;
      deletemask[i] = 1;
      if (notifyPool) {
        mipsolver.mipdata_->cutpools[lprows[i].cutpoolindex].lpCutRemoved(
            lprows[i].index, mipsolver.mipdata_->parallelLockActive());
      }
    }
  }

  removeCuts(ndelcuts, deletemask);
}

HighsInt HighsLpRelaxation::removePoolCuts(
    const HighsCutPool& pool, const std::vector<HighsInt>& poolIdx) {
  if (poolIdx.empty()) return 0;
  const std::set<HighsInt> wanted(poolIdx.begin(), poolIdx.end());
  HighsInt nlprows = numRows();
  HighsInt nummodelrows = getNumModelRows();
  std::vector<HighsInt> deletemask;

  HighsInt ndelcuts = 0;
  for (HighsInt i = nummodelrows; i != nlprows; ++i) {
    if (lprows[i].origin != LpRow::Origin::kCutPool) continue;
    if (lprows[i].cutpoolindex != pool.index_) continue;
    if (!wanted.count(lprows[i].index)) continue;
    if (ndelcuts == 0) deletemask.resize(nlprows);
    ++ndelcuts;
    deletemask[i] = 1;
    mipsolver.mipdata_->cutpools[lprows[i].cutpoolindex].lpCutRemoved(
        lprows[i].index, mipsolver.mipdata_->parallelLockActive());
  }

  removeCuts(ndelcuts, deletemask);
  return ndelcuts;
}

void HighsLpRelaxation::removeWorkerSpecificRows() {
  HighsInt nlprows = numRows();
  HighsInt nummodelrows = getNumModelRows();
  std::vector<HighsInt> deletemask;

  HighsInt ndelcuts = 0;
  for (HighsInt i = nummodelrows; i != nlprows; ++i) {
    assert(lprows[i].origin == LpRow::Origin::kCutPool);
    if (lprows[i].cutpoolindex > 0) {
      if (ndelcuts == 0) deletemask.resize(nlprows);
      ++ndelcuts;
      deletemask[i] = 1;
    }
  }

  if (ndelcuts > 0) {
    HighsBasis root_basis = mipsolver.mipdata_->firstrootbasis;
    root_basis.row_status.resize(numRows(), HighsBasisStatus::kBasic);
    setBasis(root_basis);
  }

  removeCuts(ndelcuts, deletemask);
}

void HighsLpRelaxation::removeCuts(HighsInt ndelcuts,
                                   std::vector<HighsInt>& deletemask) {
  if (ndelcuts > 0) {
    LpBasis basis;
    lpsolver->getBasis(basis);
    HighsInt nlprows = lpsolver->numRows();
    // Deleting a BASIC row keeps the compacted basis consistent (one fewer
    // row, one fewer basic).  Deleting a NONBASIC (tight) row -- the common
    // case for a retracted provisional SD cut, whose face the re-solved LP
    // sits on -- leaves one basic variable too many; repairing that needs a
    // pivot, so don't hand the broken basis to setBasis (it would reject it
    // with an error and possibly assert in debug).  Let optimizeLp start
    // from the solver's own post-deleteRows state instead.
    // (Before deleteRows the mask is 1 = delete / 0 = keep; deleteRows
    // rewrites it to new-index / -1.)
    bool allDeletedBasic = true;
    if (basis.valid) {
      for (HighsInt i = mipsolver.numRow(); i != nlprows; ++i)
        if (deletemask[i] != 0 &&
            basis.row_status[i] != LpBasisStatus::kBasic) {
          allDeletedBasic = false;
          break;
        }
    }
    lpsolver->deleteRowsMask(deletemask.data());
    for (HighsInt i = mipsolver.numRow(); i != nlprows; ++i) {
      if (deletemask[i] >= 0) {
        lprows[deletemask[i]] = lprows[i];
        basis.row_status[deletemask[i]] = basis.row_status[i];
      }
    }

    basis.row_status.resize(basis.row_status.size() - ndelcuts);
    lprows.resize(lprows.size() - ndelcuts);

    assert(lpsolver->numRows() == (HighsInt)lprows.size());
    if (allDeletedBasic) lpsolver->setBasis(basis);
    mipsolver.profiling_->solveCall("LP0", mipsolver.submip);
    solveLpWith(simplex_method_);
  }
}

void HighsLpRelaxation::removeCuts() {
  HighsInt nlprows = lpsolver->numRows();
  HighsInt modelrows = mipsolver.numRow();

  lpsolver->deleteRowsRange(modelrows, nlprows - 1);
  for (HighsInt i = modelrows; i != nlprows; ++i) {
    if (lprows[i].origin == LpRow::Origin::kCutPool) {
      mipsolver.mipdata_->cutpools[lprows[i].cutpoolindex].lpCutRemoved(
          lprows[i].index, mipsolver.mipdata_->parallelLockActive());
    }
  }
  lprows.resize(modelrows);
}

void HighsLpRelaxation::performAging(bool deleteRows) {
  HighsInt agelimit;

  {
    LpSolveResult state;
    lpsolver->currentSolveState(state);
    if (!state.basis_valid ||
        state.max_dual_infeasibility > mipsolver.mipdata_->feastol ||
        !lpsolver->dualValuesValid())
      return;
  }

  if (deleteRows) {
    agelimit = mipsolver.options_mip_->mip_lp_age_limit;

    ++epochs;
    if (epochs % std::max(agelimit >> 1, HighsInt{2}) != 0)
      agelimit = kHighsIInf;
    else if ((HighsInt)epochs < agelimit)
      agelimit = epochs;
  } else {
    if (lastAgeCall == numlpiters) return;
    agelimit = kHighsIInf;
  }

  lastAgeCall = numlpiters;

  HighsInt nlprows = numRows();
  HighsInt nummodelrows = getNumModelRows();
  std::vector<HighsInt> deletemask;
  const double dual_feasibility_tolerance = dualFeasibilityTolerance();

  HighsInt ndelcuts = 0;
  for (HighsInt i = nummodelrows; i != nlprows; ++i) {
    assert(lprows[i].origin == LpRow::Origin::kCutPool);
    if (lpsolver->rowBasisStatus(i) == LpBasisStatus::kBasic) {
      lprows[i].age += (deleteRows || lprows[i].age != 0);
      if (lprows[i].age > agelimit) {
        if (ndelcuts == 0) deletemask.resize(nlprows);
        ++ndelcuts;
        deletemask[i] = 1;
        mipsolver.mipdata_->cutpools[lprows[i].cutpoolindex].lpCutRemoved(
            lprows[i].index, mipsolver.mipdata_->parallelLockActive());
      }
    } else if (std::abs(lpsolver->rowDuals()[i]) >
               dual_feasibility_tolerance) {
      lprows[i].age = 0;
    }
  }

  removeCuts(ndelcuts, deletemask);
}

void HighsLpRelaxation::resetAges() {
  {
    LpSolveResult state;
    lpsolver->currentSolveState(state);
    if (!state.basis_valid ||
        state.max_dual_infeasibility > mipsolver.mipdata_->feastol ||
        !lpsolver->dualValuesValid())
      return;
  }

  HighsInt nlprows = numRows();
  HighsInt nummodelrows = getNumModelRows();
  const double dual_feasibility_tolerance = dualFeasibilityTolerance();

  for (HighsInt i = nummodelrows; i != nlprows; ++i) {
    assert(lprows[i].origin == LpRow::Origin::kCutPool);
    if (lpsolver->rowBasisStatus(i) != LpBasisStatus::kBasic &&
        std::abs(lpsolver->rowDuals()[i]) > dual_feasibility_tolerance)
      lprows[i].age = 0;
  }
}

void HighsLpRelaxation::notifyCutPoolsLpCopied(HighsInt n) {
  HighsInt nlprows = numRows();
  HighsInt modelrows = mipsolver.numRow();
  for (HighsInt i = modelrows; i != nlprows; ++i) {
    if (lprows[i].origin == LpRow::Origin::kCutPool) {
      mipsolver.mipdata_->cutpools[lprows[i].cutpoolindex].increaseNumLps(
          lprows[i].index, n);
    }
  }
}

void HighsLpRelaxation::flushDomain(HighsDomain& domain, bool continuous) {
  if (!domain.getChangedCols().empty()) {
    if (&domain == &mipsolver.mipdata_->getDomain()) continuous = true;
    currentbasisstored = false;
    if (!continuous) domain.removeContinuousChangedCols();
    HighsInt numChgCols = domain.getChangedCols().size();
    if (numChgCols != 0) {
      const HighsInt* chgCols = domain.getChangedCols().data();
      for (HighsInt i = 0; i < numChgCols; ++i) {
        HighsInt col = chgCols[i];
        colLbBuffer[i] = domain.col_lower_[col];
        colUbBuffer[i] = domain.col_upper_[col];
      }

      lpsolver->changeColBounds(numChgCols, chgCols, colLbBuffer.data(),
                                colUbBuffer.data());
    }
    domain.clearChangedCols();
  }

  // Row-active complementarity branching tightens node-local row bounds; push
  // them to the LP relaxation so the node LP enforces the forced equality.
  if (!domain.getChangedRows().empty()) {
    currentbasisstored = false;
    HighsInt numChgRows = domain.getChangedRows().size();
    const HighsInt* chgRows = domain.getChangedRows().data();
    std::vector<double> rowLbBuffer(numChgRows), rowUbBuffer(numChgRows);
    for (HighsInt i = 0; i < numChgRows; ++i) {
      HighsInt row = chgRows[i];
      rowLbBuffer[i] = domain.row_lower_[row];
      rowUbBuffer[i] = domain.row_upper_[row];
    }
    lpsolver->changeRowBounds(numChgRows, chgRows, rowLbBuffer.data(),
                              rowUbBuffer.data());
    domain.clearChangedRows();
  }
}


bool HighsLpRelaxation::rowBoundsLocallyModified() const {
  // CONTRACT: row-active complementarity branching pins a model row's bounds
  // node-locally; a dual proof (Farkas / objective-bound) built from those
  // bounds is valid only inside that subtree -- using it globally silently
  // removes feasible regions.  Only the complementarity row pairs can be
  // pinned, so checking those rows suffices.  The baseline is the GLOBAL
  // DOMAIN's row bounds, not the model's: pair probing pins rows globally
  // (cutoff-conditional, like reduced-cost fixing), and proofs derived under
  // those pins are valid for the remaining search.
  // (rationale + observed regressions: docs/misc.md)
  return rowBoundsLocallyModified(mipsolver.mipdata_->getDomain());
}

// Baseline-parameter variant: side-thread copies (parallel root-probe
// workers) compare
// against their thread-private pristine snapshot instead of the live global
// domain (whose row bounds the main thread mutates concurrently).
bool HighsLpRelaxation::rowBoundsLocallyModified(
    const HighsDomain& gdom) const {
  if (mipsolver.model_->bilevel_.row_pairs.empty()) return false;
  const ModelView lp = getModelView();
  for (const auto& pair : mipsolver.model_->bilevel_.row_pairs) {
    const HighsInt row = pair.first;
    if (row < 0 || row >= mipsolver.numRow() || row >= lp.num_row) continue;
    if (row >= (HighsInt)gdom.row_lower_.size()) continue;
    if (lp.row_lower[row] != gdom.row_lower_[row] ||
        lp.row_upper[row] != gdom.row_upper_[row])
      return true;
  }
  return false;
}

bool HighsLpRelaxation::computeDualProof(const HighsDomain& globaldomain,
                                         double upperbound,
                                         std::vector<HighsInt>& inds,
                                         std::vector<double>& vals, double& rhs,
                                         bool extractCliques) const {
#if 0
  const HighsBasis& basis = lpsolver.getBasis();
  const HighsSolution& sol = lpsolver.getSolution();
  HighsCDouble proofRhs = upperbound;
  assert(lpsolver.getInfo().max_dual_infeasibility <=
         mipsolver.mipdata_->feastol);

  proofRhs -= lpsolver.getInfo().objective_function_value;
  inds.clear();
  vals.clear();
  double maxVal = 0.0;
  double maxValGlb = 0.0;
  double sumLocal = 0.0;
  HighsInt numLocalCols = 0;
  const HighsInt numCol = lpsolver.getNumCol();
  for (HighsInt i : mipsolver.mipdata_->integral_cols) {
    if (basis.col_status[i] == HighsBasisStatus::kBasic) continue;

    if (sol.col_dual[i] > kHighsTiny) {
      if (sol.col_value[i] != globaldomain.col_lower_[i]) {
        maxVal = std::max(sol.col_dual[i], maxVal);
        sumLocal += sol.col_dual[i];
        ++numLocalCols;
      }
    } else if (sol.col_dual[i] < -kHighsTiny) {
      if (sol.col_value[i] != globaldomain.col_upper_[i]) {
        maxVal = std::max(-sol.col_dual[i], maxVal);
        sumLocal += -sol.col_dual[i];
        ++numLocalCols;
      }
    } else
      continue;

    proofRhs += sol.col_value[i] * sol.col_dual[i];

    vals.push_back(sol.col_dual[i]);
    inds.push_back(i);
  }

  int expShift;
  std::frexp(maxVal - mipsolver.mipdata_->epsilon, &expShift);
  expShift = -expShift;

  HighsInt len = vals.size();

  double minGlbVal = numLocalCols == 0
                         ? 0.0
                         : std::ldexp(sumLocal / numLocalCols, expShift) -
                               mipsolver.mipdata_->feastol;

  for (HighsInt i = len - 1; i >= 0; --i) {
    HighsInt iCol = inds[i];
    double val = std::ldexp(vals[i], expShift);

    bool remove = false;

    double absVal = std::fabs(val);
    if (absVal <= mipsolver.mipdata_->feastol || globaldomain.isFixed(iCol)) {
      if (vals[i] > 0) {
        if (globaldomain.col_lower_[iCol] == -kHighsInf) return false;
        proofRhs -= vals[i] * globaldomain.col_lower_[iCol];
      } else {
        if (globaldomain.col_upper_[iCol] == kHighsInf) return false;
        proofRhs -= vals[i] * globaldomain.col_upper_[iCol];
      }

      remove = true;
    } else if (absVal < minGlbVal) {
      if (vals[i] > 0)
        remove = sol.col_value[iCol] == globaldomain.col_lower_[iCol];
      else
        remove = sol.col_value[iCol] == globaldomain.col_upper_[iCol];

      if (remove) proofRhs -= vals[i] * sol.col_value[iCol];
    }

    if (remove) {
      --len;
      vals[i] = vals[len];
      inds[i] = inds[len];
    } else {
      vals[i] = val;
    }
  }

  vals.resize(len);
  inds.resize(len);

  rhs = std::ldexp(double(proofRhs), expShift);

  globaldomain.tightenCoefficients(inds.data(), vals.data(), inds.size(), rhs);

  mipsolver.mipdata_->debugSolution.checkCut(inds.data(), vals.data(),
                                             inds.size(), rhs);
  if (extractCliques)
    mipsolver.mipdata_->cliquetable.extractCliquesFromCut(
        mipsolver, inds.data(), vals.data(), inds.size(), rhs);

  return true;
#else
  // The baseline the caller folds against is also the row-pin reference
  // (side-thread copies pass their pristine private snapshot).
  if (rowBoundsLocallyModified(globaldomain)) return false;

  std::vector<double> row_dual = lpsolver->rowDuals();
  const std::vector<double>& col_value = lpsolver->colValues();

  const ModelView lp = getModelView();

  assert(std::isfinite(upperbound));
  HighsCDouble upper = upperbound;

  for (HighsInt i = 0; i != lp.num_row; ++i) {
    // @FlipRowDual row_dual[i] < 0 became row_dual[i] > 0
    if (row_dual[i] > 0) {
      if (lp.row_lower[i] != -kHighsInf)
        // @FlipRowDual += became -=
        upper -= row_dual[i] * lp.row_lower[i];
      else
        row_dual[i] = 0;
      // @FlipRowDual row_dual[i] > 0 became row_dual[i] < 0
    } else if (row_dual[i] < 0) {
      if (lp.row_upper[i] != kHighsInf)
        // @FlipRowDual += became -=
        upper -= row_dual[i] * lp.row_upper[i];
      else
        row_dual[i] = 0;
    }
  }

  inds.clear();
  vals.clear();
  inds.reserve(lp.num_col);
  vals.reserve(lp.num_col);
  const MatrixView a = getMatrixView();
  for (HighsInt i = 0; i != lp.num_col; ++i) {
    HighsInt start = a.start[i];
    HighsInt end = a.start[i + 1];

    HighsCDouble sum = lp.col_cost[i];

    for (HighsInt j = start; j != end; ++j) {
      if (row_dual[a.index[j]] == 0) continue;
      // @FlipRowDual += became -=
      sum -= a.value[j] * row_dual[a.index[j]];
    }

    double val = double(sum);

    if (std::fabs(val) <= mipsolver.options_mip_->small_matrix_value) continue;

    bool removeValue = std::fabs(val) <= mipsolver.mipdata_->feastol;

    if (!removeValue &&
        (globaldomain.col_lower_[i] == globaldomain.col_upper_[i] ||
         mipsolver.isColContinuous(i))) {
      if (val > 0)
        removeValue = col_value[i] - globaldomain.col_lower_[i] <=
                      mipsolver.mipdata_->feastol;
      else
        removeValue = globaldomain.col_upper_[i] - col_value[i] <=
                      mipsolver.mipdata_->feastol;
    }

    if (removeValue) {
      if (val < 0) {
        if (globaldomain.col_upper_[i] == kHighsInf) return false;
        upper -= val * globaldomain.col_upper_[i];
      } else {
        if (globaldomain.col_lower_[i] == -kHighsInf) return false;

        upper -= val * globaldomain.col_lower_[i];
      }

      continue;
    }

    vals.push_back(val);
    inds.push_back(i);
  }

  rhs = double(upper);
  assert(std::isfinite(rhs));
  globaldomain.tightenCoefficients(inds.data(), vals.data(), inds.size(), rhs);

  mipsolver.mipdata_->debugSolution.checkCut(inds.data(), vals.data(),
                                             inds.size(), rhs);
  if (extractCliques && !mipsolver.mipdata_->parallelLockActive())
    mipsolver.mipdata_->cliquetable.extractCliquesFromCut(
        mipsolver, inds.data(), vals.data(), inds.size(), rhs);

  return true;
#endif
}

void HighsLpRelaxation::storeDualInfProof() {
  assert(lpsolver->lastResult().status == LpStatus::kInfeasible);
  hasdualproof = false;
  // Side-thread copies build proofs only against their pristine private
  // baseline (race-free); without a context, no proofs at all.
  if (side_thread_mode_ && !side_thread_proof_domain_) return;
  const HighsDomain& proof_baseline =
      side_thread_proof_domain_
          ? *side_thread_proof_domain_
          : ((worker_ && mipsolver.mipdata_->parallelLockActive())
                 ? worker_->getGlobalDomain()
                 : mipsolver.mipdata_->getDomain());
  if (rowBoundsLocallyModified(proof_baseline)) return;
  if (!lpsolver->lastResult().basis_valid) return;
  HighsInt num_row = lpsolver->numRows();
  HighsInt num_col = lpsolver->numCols();

  if (row_ep.dim < num_row) {
    row_ep.setup(num_row);

    if ((HighsInt)row_ap.values.size() < num_col) {
      row_ap.setDimension(num_col);
      dualproofvals.reserve(num_col);
      dualproofinds.reserve(num_col);
    }
  }

  // The multipliers of a Farkas proof: the negated HiGHS dual ray.
  lpsolver->getFarkasRay(hasdualproof, row_ep);

  if (!hasdualproof) {
    highsLogDev(mipsolver.options_mip_->log_options, HighsLogType::kVerbose,
                "no dual ray stored\n");
    return;
  }

  dualproofinds.clear();
  dualproofvals.clear();
  dualproofrhs = kHighsInf;
  const ModelView lp = getModelView();

  assert(hasdualproof);

  HighsCDouble upper = 0.0;
  row_ap.clear();

  for (HighsInt i = 0; i < row_ep.count; ++i) {
    HighsInt iRow = row_ep.index[i];
    const double weight = row_ep.array[iRow];
    if (std::fabs(weight) * getMaxAbsRowVal(iRow) <=
        mipsolver.mipdata_->epsilon)
      continue;
    if (weight > 0) {
      if (lp.row_upper[iRow] == kHighsInf) continue;
      upper += weight * lp.row_upper[iRow];
    } else {
      if (lp.row_lower[iRow] == -kHighsInf) continue;
      upper += weight * lp.row_lower[iRow];
    }

    HighsInt len;
    const HighsInt* inds;
    const double* vals;
    getRow(iRow, len, inds, vals);

    for (HighsInt j = 0; j < len; ++j) row_ap.add(inds[j], weight * vals[j]);
  }

  // Fold against the same baseline the row-pin check used above.
  const HighsDomain& globaldomain = proof_baseline;

  for (HighsInt i : row_ap.getNonzeros()) {
    double val = row_ap.getValue(i);

    if (std::fabs(val) <= mipsolver.mipdata_->epsilon) continue;

    bool removeValue = std::abs(val) <= mipsolver.mipdata_->feastol;

    if (!removeValue &&
        (globaldomain.col_lower_[i] == globaldomain.col_upper_[i] ||
         mipsolver.isColContinuous(i))) {
      // remove continuous entries and globally fixed entries whenever the
      // local LP's bound is not tighter than the global bound
      if (val > 0)
        removeValue = lp.col_lower[i] - globaldomain.col_lower_[i] <=
                      mipsolver.mipdata_->feastol;
      else
        removeValue = globaldomain.col_upper_[i] - lp.col_upper[i] <=
                      mipsolver.mipdata_->feastol;
    }

    if (removeValue) {
      if (val < 0) {
        if (globaldomain.col_upper_[i] == kHighsInf) {
          hasdualproof = false;
          return;
        }
        upper -= val * globaldomain.col_upper_[i];
      } else {
        if (globaldomain.col_lower_[i] == -kHighsInf) {
          hasdualproof = false;
          return;
        }
        upper -= val * globaldomain.col_lower_[i];
      }

      continue;
    }

    dualproofvals.push_back(val);
    dualproofinds.push_back(i);
  }

  dualproofrhs = double(upper);
  globaldomain.tightenCoefficients(dualproofinds.data(), dualproofvals.data(),
                                   dualproofinds.size(), dualproofrhs);

  mipsolver.mipdata_->debugSolution.checkCut(
      dualproofinds.data(), dualproofvals.data(), dualproofinds.size(),
      dualproofrhs);

  if (!mipsolver.mipdata_->parallelLockActive()) {
    mipsolver.mipdata_->cliquetable.extractCliquesFromCut(
        mipsolver, dualproofinds.data(), dualproofvals.data(),
        dualproofinds.size(), dualproofrhs);
  }
}

void HighsLpRelaxation::storeDualUBProof() {
  assert(lpsolver->lastResult().status == LpStatus::kObjectiveCutoff);

  dualproofinds.clear();
  dualproofvals.clear();

  // Side-thread copies: proofs only against the pristine private baseline
  // and the cutoff the solve actually used (race-free); no context, no
  // proofs.
  if (side_thread_mode_ && !side_thread_proof_domain_) {
    hasdualproof = false;
    dualproofrhs = kHighsInf;
    return;
  }
  if (lpsolver->dualValuesValid()) {
    if (side_thread_proof_domain_) {
      hasdualproof =
          computeDualProof(*side_thread_proof_domain_,
                           side_thread_proof_cutoff_, dualproofinds,
                           dualproofvals, dualproofrhs);
    } else {
      bool use_worker_info =
          worker_ && mipsolver.mipdata_->parallelLockActive();
      hasdualproof =
          computeDualProof(use_worker_info ? worker_->getGlobalDomain()
                                           : mipsolver.mipdata_->getDomain(),
                           use_worker_info ? worker_->upper_limit
                                           : mipsolver.mipdata_->upper_limit,
                           dualproofinds, dualproofvals, dualproofrhs);
    }
  } else {
    hasdualproof = false;
  }

  if (!hasdualproof) dualproofrhs = kHighsInf;
}

bool HighsLpRelaxation::checkDualProof() const {
  if (!hasdualproof) return true;
  if (dualproofrhs == kHighsInf) return false;

  HighsInt len = dualproofinds.size();

  HighsCDouble viol = -dualproofrhs;

  const ModelView lp = getModelView();

  for (HighsInt i = 0; i != len; ++i) {
    HighsInt col = dualproofinds[i];
    if (dualproofvals[i] > 0) {
      if (lp.col_lower[col] == -kHighsInf) return false;
      viol += dualproofvals[i] * lp.col_lower[col];
    } else {
      assert(dualproofvals[i] < 0);
      if (lp.col_upper[col] == kHighsInf) return false;
      viol += dualproofvals[i] * lp.col_upper[col];
    }
  }

  return viol > mipsolver.mipdata_->feastol;
}

bool HighsLpRelaxation::computeDualInfProof(const HighsDomain& globaldomain,
                                            std::vector<HighsInt>& inds,
                                            std::vector<double>& vals,
                                            double& rhs) const {
  if (!hasdualproof) return false;

  assert(std::isfinite(dualproofrhs));

  inds = dualproofinds;
  vals = dualproofvals;
  rhs = dualproofrhs;
  return true;
}

void HighsLpRelaxation::recoverBasis() {
  if (basischeckpoint) {
    lpsolver->setBasis(*basischeckpoint);
    currentbasisstored = true;
  }
}

void HighsLpRelaxation::setObjectiveLimit(double objlim) {
  double offset;
  if (mipsolver.mipdata_->objectiveFunction.isIntegral())
    offset = 0.5 / mipsolver.mipdata_->objectiveFunction.integralScale();
  else
    offset = std::max(1000.0 * mipsolver.mipdata_->feastol,
                      std::abs(objlim) * kHighsTiny);

  // Sticky: every solve carries it as its cutoff (makeRequest; the HiGHS
  // backend assigns it directly, setObjectiveBoundFast).
  objective_cutoff_ = objlim + offset;
}

namespace {
// Per-process aggregation for HBS_COUPLING_STATS.  Dumped by the destructor
// (one solver process == one instance), so we get a single summary line block
// per run without flooding stderr over millions of node LPs.
struct CouplingStatsAgg {
  std::mutex mu;
  std::vector<char> is_lambda;  // over LP structural columns
  bool lambda_built = false;
  bool active = false;
  int64_t total = 0;         // node LP solves counted
  int64_t with_coupling = 0; // solves with >=1 coupling cut row (k>=1)
  int64_t total_cut_rows = 0;
  int64_t coupling_pool = 0;   // coupling rows that are global pool cuts
  std::map<int, int64_t> khist;  // k_present -> #solves
  int max_k = 0;
  // ACTIVE (binding) coupling = the cut's slack is NONBASIC at the vertex, so
  // it puts a structural in the border pivot row (real Schur border).  A
  // present-but-slack coupling cut keeps the basis block-triangular (trivial
  // unit pivot) and does NOT count.  k_active is the true border width.
  int64_t with_coupling_active = 0;
  std::map<int, int64_t> khist_active;  // k_active -> #solves
  int max_k_active = 0;
  int64_t coupling_active_pool = 0;
  int64_t no_basis = 0;  // solves where basis was unavailable (k_active skipped)
  ~CouplingStatsAgg() {
    if (!active || total == 0) return;
    const double p0 = 100.0 * (double)(total - with_coupling) / (double)total;
    const double p1 = 100.0 * (double)with_coupling / (double)total;
    const double pa0 =
        100.0 * (double)(total - with_coupling_active) / (double)total;
    const double pa1 = 100.0 * (double)with_coupling_active / (double)total;
    std::fprintf(stderr, "\n[coupling-stats] node LP solves counted: %lld\n",
                 (long long)total);
    std::fprintf(stderr, "[coupling-stats] --- PRESENT (cut in LP) ---\n");
    std::fprintf(stderr,
                 "[coupling-stats]   k==0 (decoupled): %lld (%.2f%%)\n",
                 (long long)(total - with_coupling), p0);
    std::fprintf(stderr,
                 "[coupling-stats]   k>=1: %lld (%.2f%%)\n",
                 (long long)with_coupling, p1);
    std::fprintf(stderr,
                 "[coupling-stats]   coupling cut rows: pool=%lld;"
                 " total cut rows scanned=%lld\n",
                 (long long)coupling_pool, (long long)total_cut_rows);
    std::fprintf(stderr, "[coupling-stats]   k_present histogram (k:count):");
    for (const auto& kv : khist)
      std::fprintf(stderr, " %d:%lld", kv.first, (long long)kv.second);
    std::fprintf(stderr, "  (max k=%d)\n", max_k);
    std::fprintf(stderr,
                 "[coupling-stats] --- ACTIVE (binding, nonbasic slack ="
                 " true Schur border) ---\n");
    std::fprintf(stderr,
                 "[coupling-stats]   k_active==0 (basis decoupled): %lld"
                 " (%.2f%%)\n",
                 (long long)(total - with_coupling_active), pa0);
    std::fprintf(stderr,
                 "[coupling-stats]   k_active>=1: %lld (%.2f%%)\n",
                 (long long)with_coupling_active, pa1);
    std::fprintf(stderr,
                 "[coupling-stats]   active coupling rows: pool=%lld\n",
                 (long long)coupling_active_pool);
    std::fprintf(stderr, "[coupling-stats]   k_active histogram (k:count):");
    for (const auto& kv : khist_active)
      std::fprintf(stderr, " %d:%lld", kv.first, (long long)kv.second);
    std::fprintf(stderr, "  (max k_active=%d)\n", max_k_active);
    if (no_basis)
      std::fprintf(stderr,
                   "[coupling-stats]   (%lld solves had no valid basis;"
                   " k_active skipped there)\n",
                   (long long)no_basis);
  }
};
CouplingStatsAgg g_coupling_stats;
}  // namespace

void HighsLpRelaxation::recordCouplingStats() const {
  static const bool enabled = std::getenv("HBS_COUPLING_STATS") != nullptr;
  if (!enabled) return;
  // Side-thread copies solve probe LPs, not real node bounds.
  if (side_thread_mode_) return;

  CouplingStatsAgg& S = g_coupling_stats;
  std::lock_guard<std::mutex> guard(S.mu);
  S.active = true;
  const HighsInt ncol = lpsolver->numCols();
  if (!S.lambda_built) {
    S.lambda_built = true;
    S.is_lambda.assign((size_t)ncol, 0);
    // .second is the lambda (dual) column for BOTH pair kinds; row pairs'
    // .first is a row, not a column, so only .second is taken.  These indices
    // live in the LP-relaxation column space (see rowBoundsLocallyModified).
    for (const auto& p : mipsolver.model_->bilevel_.pairs)
      if (p.second >= 0 && p.second < ncol) S.is_lambda[p.second] = 1;
    for (const auto& p : mipsolver.model_->bilevel_.row_pairs)
      if (p.second >= 0 && p.second < ncol) S.is_lambda[p.second] = 1;
  }

  // Basis row status distinguishes a binding cut (nonbasic slack -> real Schur
  // border) from a present-but-slack one (basic slack -> basis stays
  // block-triangular).  row_status[r] aligns 1:1 with lprows[r].
  const bool have_basis =
      lpsolver->basisValid() && lpsolver->numRows() == (HighsInt)lprows.size();
  if (!have_basis) ++S.no_basis;

  int k = 0;         // present coupling cut rows
  int k_active = 0;  // binding coupling cut rows (nonbasic slack)
  const HighsInt nrows = (HighsInt)lprows.size();
  for (HighsInt r = 0; r < nrows; ++r) {
    const LpRow::Origin origin = lprows[r].origin;
    // Base KKT model rows are within-block by construction (primal rows touch
    // only x/y/slacks, stationarity rows only lambda); default lazy-SD (mapped
    // template) adds no carrier model rows.  Only cut rows can couple.
    if (origin == LpRow::Origin::kModel) continue;
    ++S.total_cut_rows;
    HighsInt len;
    const HighsInt* inds;
    const double* vals;
    getRow(r, len, inds, vals);
    bool hasL = false, hasP = false;
    for (HighsInt t = 0; t < len; ++t) {
      const HighsInt c = inds[t];
      if (c >= 0 && c < ncol && S.is_lambda[c])
        hasL = true;
      else
        hasP = true;
      if (hasL && hasP) break;
    }
    if (hasL && hasP) {
      ++k;
      ++S.coupling_pool;
      // Binding iff the row's slack is nonbasic at the vertex.
      const bool binding =
          have_basis && lpsolver->rowBasisStatus(r) != LpBasisStatus::kBasic;
      if (binding) {
        ++k_active;
        ++S.coupling_active_pool;
      }
    }
  }
  ++S.total;
  if (k > 0) ++S.with_coupling;
  ++S.khist[k];
  if (k > S.max_k) S.max_k = k;
  if (have_basis) {
    if (k_active > 0) ++S.with_coupling_active;
    ++S.khist_active[k_active];
    if (k_active > S.max_k_active) S.max_k_active = k_active;
  }
}

bool HighsLpRelaxation::hasCouplingCut(
    const std::vector<char>& isLambda) const {
  const HighsInt ncol = lpsolver->numCols();
  const HighsInt nrows = (HighsInt)lprows.size();
  for (HighsInt r = 0; r < nrows; ++r) {
    // Scan ALL rows, not only cuts: some instances (e.g. neos-1109824) carry a
    // MODEL row that already ties lambda to an objective-bearing variable, so a
    // lambda=0 force moves the objective with no cut and no domain change.  The
    // gate must see those, else it wrongly declares the objective frozen.
    HighsInt len;
    const HighsInt* inds;
    const double* vals;
    getRow(r, len, inds, vals);
    bool hasL = false, hasP = false;
    for (HighsInt t = 0; t < len; ++t) {
      const HighsInt c = inds[t];
      if (c >= 0 && c < ncol && c < (HighsInt)isLambda.size() && isLambda[c])
        hasL = true;
      else
        hasP = true;
      if (hasL && hasP) return true;
    }
  }
  return false;
}

HighsLpRelaxation::~HighsLpRelaxation() = default;

LpReturn HighsLpRelaxation::solveTraced(const LpSolveRequest& request,
                                        LpSolveResult& result) {
  // The disabled path does no allocation, scans, clocks or environment reads.
  if (!node_lp_trace_) return lpsolver->solve(request, result);
  // A trace exists only on the tuned HiGHS backend (loadModel); the backend
  // records the native call it makes, with its per-solve options in place.
  HighsLpBackend* backend = HighsLpBackend::from(lpsolver.get());
  assert(backend);
  node_lp_trace_->setTreeModel(*mipsolver.model_);
  struct ArmScope {
    HighsLpBackend* backend;
    ~ArmScope() { backend->setNodeLpTrace(nullptr, false); }
  } arm{backend};
  backend->setNodeLpTrace(node_lp_trace_.get(), tree_lp_trace_context_);
  return lpsolver->solve(request, result);
}

HighsLpRelaxation::Status HighsLpRelaxation::run(bool resolve_on_error) {
  // Every solve below carries makeRequest()'s per-solve fields: the time the
  // MIP has left (HiGHS adds its run clock, as the cumulative time_limit
  // this replaced did), the objective cutoff and the work deadline.
  const bool valid_basis = lpsolver->basisValid();

  if (mipsolver.profiling_->mip_ && !mipsolver.submip &&
      !this->solved_first_lp) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - start first LP solve (with%s basis)\n",
                 mipsolver.timer_.read(), valid_basis ? "" : "out");
  }
  // Determine the solver
  //
  // Currently use simplex by default, unless IPM is requested
  // explicitly and there is no basis. Later pass mip_lp_solver and
  // take action on failure in SolveLp.  Every solve names its method, so
  // the configured default never decides (setDefaultMethod).
  const bool use_ipm =
      !valid_basis && useIpm(mipsolver.options_mip_->mip_lp_solver);
  bool use_simplex = !use_ipm;
  // The call status of the solve whose outcome run() maps.
  LpReturn callstatus = LpReturn::kOk;
  if (use_ipm) {
    assert(!valid_basis);
    mipsolver.profiling_->solveCall("LP1", mipsolver.submip);
    // The barrier solver (IPX or HiPO, from mip_lp_solver) was chosen at
    // set-up.
    callstatus =
        solveLpWith(LpMethod::kBarrier, kLpHintNone, /*trace=*/true)
            .call_status;
    if (callstatus == LpReturn::kError) {
      highsLogDev(
          mipsolver.options_mip_->log_options, HighsLogType::kInfo,
          "HighsLpRelaxation::run HiPO has failed : status = %s Try IPX\n",
          lpStatusToString(currentLpStatus()));
      use_simplex = true;
      // The simplex fallback (possibly a race) solves this root, not the IPM.
      if (!this->solved_first_lp) root_lp_method_ = "dual simplex";
    } else if (!this->solved_first_lp) {
      // The Relaxation row's count for an IPM root: its own iterations (the
      // simplex count below stays -1 on this path).
      LpSolveResult state;
      lpsolver->currentSolveState(state);
      root_lp_method_iters_ = (HighsInt)state.ipm_iterations;
    }
  }
  // Solve a COLD main-MIP LP that has NO OBJECTIVE with the PRIMAL simplex.
  // Default ON; HBS_ROOT_PRIMAL=0 restores the stock dual-simplex behaviour.
  //
  // WHY.  Presolve absorbs every nonzero cost into the objective offset on some
  // KKT models (neos-873061: HiGHS itself reports "Initially have 0 nonzero
  // costs ( 0%) but perturb as if max cost was 1", and the whole bound
  // 258644.419889 IS the offset).  With c == 0 the LP is a pure FEASIBILITY
  // problem and every primal-feasible basis is optimal.
  //
  //   * Primal simplex spends its work in phase 1, whose merit function -- the
  //     sum of primal infeasibilities -- is real and decreases monotonically.
  //     Phase 2 then finds all reduced costs zero and stops at once.
  //   * Dual simplex maintains dual feasibility and drives toward primal
  //     feasibility using THE DUAL OBJECTIVE as its merit function.  With
  //     c == 0 every basis is trivially dual feasible, the dual objective is
  //     identically CONSTANT, and the dual ratio test -- reduced cost over
  //     pivot element -- ties at 0 for every candidate.  The algorithm has no
  //     descent measure left, so only HiGHS's artificial cost perturbation
  //     breaks the ties: it invents a random objective and chases it.  On
  //     neos-873061 that is 49k degenerate pivots creeping -6.4e-3 -> -5.3e-3
  //     before "Perturbation cleanup" resets it to exactly 0.
  //
  // Dual simplex's advantage is warm-starting a basis that stays dual feasible
  // after a bound change, which is why node re-solves keep it.  At a COLD root
  // with c == 0 that advantage is vacuous.  Hence the two guards: !valid_basis
  // (cold only) and the c == 0 scan.
  //
  // Measured: neos-873061_50_50 132156 -> 8488 iters, root LP 33.24 -> 1.94s;
  // over the 9 of 434 curated instances with c == 0, geomean 0.774 (shift 1),
  // 91.93 -> 31.73s total, 0 objective mismatches, 9/9 solved both arms.
  //
  // REFUTED, do not retry: applying primal to EVERY cold LP (131 instances,
  // geomean 1.124, 90 -> 86 solved, 4 new timeouts), and any STATIC STRUCTURAL
  // gate -- ex9_0_100, the worst regression there, has the same root-LP
  // fingerprint (all |a_ij| = 1, unit costs) as cvs16r128-89_0_100, a win.
  // c == 0 is the only signal causally tied to the pathology.
  // The simplex variant of this solve: the configured one, or primal for a
  // cold zero-cost root (per solve; the configured variant is untouched).
  LpMethod simplex_method = simplex_method_;
  static const bool _root_primal_on =
      ::highs::bilevel::util::hbs_env_on("HBS_ROOT_PRIMAL", true);
  if (_root_primal_on && use_simplex && !valid_basis && !mipsolver.submip &&
      !side_thread_mode_) {
    const ModelView l = getModelView();
    bool fire = true;
    for (HighsInt c = 0; c < l.num_col; c++)
      if (l.col_cost[c] != 0.0) {
        fire = false;
        break;
      }
    if (fire && simplex_method_ != LpMethod::kPrimalSimplex) {
      simplex_method = LpMethod::kPrimalSimplex;
      if (!this->solved_first_lp) root_lp_method_ = "primal simplex";
    }
  }
  if (use_simplex) {
    // Side-thread copies (parallel root-probe workers) must not mutate the
    // shared profiling object (setSubMip flips shared state).
    if (!side_thread_mode_) {
      const bool profiling_submip = mipsolver.profiling_->isSubMip();
      mipsolver.profiling_->setSubMip(mipsolver.submip);
      if (mipsolver.profiling_->running(kSubSolverSubMip))
        printf(
            "HighsLpRelaxation::run Sub-MIP sub-solver clock running on "
            "thread "
            "%2d and this is %sMIP\n",
            int(mipsolver.profiling_->myThread()),
            mipsolver.submip ? "sub-" : "");
      mipsolver.profiling_->setSubMip(profiling_submip);
      mipsolver.profiling_->solveCall("LP2", mipsolver.submip);
    }
    static const bool _slvprof = std::getenv("HBS_NODE_PROFILE") != nullptr;
    // Node-LP fast lane: default ON (bit-identical + self-guarding);
    // HBS_NODE_LP_FAST=0 opts out for A/B (was HBS_NO_RESIDENT_LP,
    // renamed 2026-08-16; see docs/node_lp_fast_lanes.md).
    static const bool _fast_lane =
        ::highs::bilevel::util::hbs_env_on("HBS_NODE_LP_FAST", true);
    const double _ts = (_slvprof && node_resolve_active_) ? mipsolver.timer_.read() : 0.0;
    // Fast lane only for genuine node re-solves (not root / heuristic /
    // probe), where the LP is warm and unscaled.
    // The root's first cold solve also arrives through resolveLp with the
    // node-resolve flag armed, so the race check comes first.
    if (rootRaceEligible(valid_basis, use_simplex))
      callstatus = runRootRace(makeRequest(simplex_method)).call_status;
    else
      callstatus =
          solveLpWith(simplex_method, _fast_lane && node_resolve_active_
                                          ? kLpHintNodeResolve
                                          : kLpHintNone,
                      /*trace=*/true)
              .call_status;
    // Before any status warning below can print into a live Root row.
    if (root_lp_done_hook_) {
      root_lp_done_hook_();
      root_lp_done_hook_ = nullptr;
    }
    if (_slvprof && node_resolve_active_)
      mipsolver.mipdata_->node_lp_solve_time_ += mipsolver.timer_.read() - _ts;
  }
  if (mipsolver.profiling_->mip_ && !mipsolver.submip &&
      !this->solved_first_lp) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - finish first LP solve\n",
                 mipsolver.timer_.read());
  }
  this->solved_first_lp = true;
  ++solves_since_load_;  // also after a root race (not through solveLpWith)
  // The outcome as the LP reports it (raw counts and maxima, also after a
  // failed call).
  LpSolveResult info;
  lpsolver->currentSolveState(info);
  HighsInt itercount = -1;
  if (use_simplex) {
    itercount = std::max(HighsInt{0}, (HighsInt)info.simplex_iterations) +
                root_work_credit_iters_;
    root_work_credit_iters_ = 0;
    numlpiters += itercount;

    // Adaptive frozen-randvec guard (HighsLpBackend): it watches the warm
    // node re-solve itercounts and latches freezing OFF once they blow up.
    // A performance-only latch of the HiGHS backend.
    // (rationale + knobs: docs/node_lp_fast_lanes.md)
    if (node_resolve_active_)
      if (HighsLpBackend* backend = HighsLpBackend::from(lpsolver.get()))
        backend->sampleNodeResolveIterations(itercount);
  }

  if (callstatus == LpReturn::kError) {
    lpsolver->clearSolverState();

    if (resolve_on_error && allow_recovery_resolve_) {
      // still an error: now try to solve with presolve from scratch
      setSimplexMethod(LpMethod::kDualSimplex);
      setPresolve(true);
      auto retval = run(false);
      setPresolve(false);

      return retval;
    }

    recoverBasis();

    return Status::kError;
  }

  // An LP without columns (HiGHS: kModelEmpty after any solve) took the
  // unexpected-status branch, whatever its rows say; keep that.  HiGHS's
  // kObjectiveTarget (merged into kUnknown) needs objective_target, which
  // no relaxation sets.
  const bool model_empty = lpsolver->numCols() == 0;
  switch (model_empty ? LpStatus::kError : info.status) {
    case LpStatus::kObjectiveCutoff:
      ++numSolved;
      if (itercount >= 0)
        avgSolveIters +=
            (itercount - avgSolveIters) / static_cast<double>(numSolved);

      // Side-thread proof handling lives inside storeDualUBProof: with a
      // proof context it builds against the thread-private baseline,
      // without one it declines (never the LIVE global domain -- that read
      // was a TSAN-confirmed race).
      storeDualUBProof();
      return Status::kInfeasible;
    case LpStatus::kInfeasible: {
      ++numSolved;
      if (itercount >= 0)
        avgSolveIters +=
            (itercount - avgSolveIters) / static_cast<double>(numSolved);

      // See kObjectiveBound: side-thread proof handling inside the store.
      storeDualInfProof();
      if (true || checkDualProof()) return Status::kInfeasible;
      // /printf("infeasibility proof not valid\n");
      hasdualproof = false;
      return Status::kError;
    }
    case LpStatus::kUnbounded:
      // If unboundedness is detected in the presolved LP, then
      // postsolve cannot be run, so there is no basis. Returning
      // Status::kError as a result yielded #1962, where the root node
      // is unbounded.
      if (!info.basis_valid)
        highsLogUser(mipsolver.options_mip_->log_options,
                     HighsLogType::kWarning,
                     "HighsLpRelaxation::run LP is unbounded with no basis, "
                     "but not returning Status::kError\n");
      if (info.primal_status == LpSolutionStatus::kFeasible &&
          !side_thread_mode_) {
        if (!mipsolver.mipdata_->parallelLockActive() || !worker_) {
          mipsolver.mipdata_->trySolution(lpsolver->colValues(),
                                          kSolutionSourceUnbounded);
        } else {
          worker_->trySolution(lpsolver->colValues(), kSolutionSourceUnbounded);
        }
      }

      return Status::kUnbounded;
    case LpStatus::kUnknown:
      if (!info.basis_valid) return Status::kError;
      // fall through
    case LpStatus::kOptimal:
      assert(info.max_primal_infeasibility >= 0);
      assert(info.max_dual_infeasibility >= 0);
      ++numSolved;
      recordCouplingStats();
      if (itercount >= 0)
        avgSolveIters +=
            (itercount - avgSolveIters) / static_cast<double>(numSolved);
      if (info.max_primal_infeasibility <= mipsolver.mipdata_->feastol &&
          info.max_dual_infeasibility <= mipsolver.mipdata_->feastol)
        return Status::kOptimal;

      if (info.max_primal_infeasibility <= mipsolver.mipdata_->feastol)
        return Status::kUnscaledPrimalFeasible;

      if (info.max_dual_infeasibility <= mipsolver.mipdata_->feastol)
        return Status::kUnscaledDualFeasible;

      if (info.status == LpStatus::kOptimal)
        return Status::kUnscaledInfeasible;

      return Status::kError;
    case LpStatus::kIterationLimit: {
      if (!mipsolver.submip && resolve_on_error && allow_recovery_resolve_) {
        // M7: recover from the iteration limit with an interior point solve
        // of the same LP on a second instance of the same backend, then
        // re-solve from its basis.
        std::unique_ptr<LpSolverInterface> ipm =
            createLpSolver(lpsolver->kind());
        assert(ipm);
        // check if only root presolve is allowed
        const bool use_presolve =
            !mipsolver.options_mip_->mip_root_presolve_only;
        // Determine the solver
        const std::string mip_ipm_solver =
            mipsolver.options_mip_->mip_ipm_solver;
        // Currently use HiPO by default and take action on failure
        // here. Later pass mip_ipm_solver and take action on failure in
        // solveLp
        bool use_hipo =
            /*
      #ifdef HIPO
            // Later use HiPO by default
            mip_ipm_solver == kHighsChooseString ||
      #endif
            */
            mip_ipm_solver == kHipoString;
        // HiGHS-only set-up: profiling target, the MIP's solve entry, and
        // which barrier solver (Later still, pass mip_ipm_solver and take
        // action on failure in solveLp).
        HighsLpBackend* ipm_backend = HighsLpBackend::from(ipm.get());
        if (ipm_backend) {
          ipm_backend->setProfiling(mipsolver.profiling_);
          ipm_backend->setEntry(HighsLpEntry::kOptimizeLp);
          ipm_backend->setBarrierSolver(use_hipo ? kHipoString : kIpxString);
        }
        LpSettings ipm_settings;
        // Silent on every backend, not only by the HiGHS backend's default.
        ipm_settings.output = LpToggle::kOff;
        // Without root-only presolve the backend's own choice (HiGHS:
        // "choose", its default).
        if (!use_presolve) ipm_settings.presolve = LpToggle::kOff;
        ipm_settings.method = LpMethod::kBarrier;
        // todo @ Julian : If you remove this you can see the looping on
        // istanbul-no-cutoff
        ipm_settings.iteration_limit = info.simplex_iterations;
        ipm->configure(ipm_settings);
        {
          LpModel model;
          lpsolver->getModel(model);
          ipm->loadModel(std::move(model));
        }
        LpSolveRequest ipm_request;
        ipm_request.ipm_iteration_limit = 200;
        // R25: the recovery solve gets the time the MIP has left, as every
        // other solve of the relaxation (makeRequest).  Without it, an
        // iteration limit hit late in the run started an unlimited IPX +
        // crossover: supportcase6 (m 65.8k) ran 44-79 s per recovery and
        // finished at 372 s against -t 300 (both arms run these recoveries;
        // on the engine arm the second one started with 21 s left).
        ipm_request.time_limit = makeRequest(LpMethod::kBarrier).time_limit;
        if (!(ipm_request.time_limit > 0)) return Status::kError;
        LpSolveResult ipm_result;
        mipsolver.profiling_->solveCall("LP3", mipsolver.submip);
        ipm->solve(ipm_request, ipm_result);
        if (use_hipo && !ipm->basisValid()) {
          // HiPO has failed to get a solution, so try IPX
          highsLogDev(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                      "HighsLpRelaxation::run HiPO has failed to get a valid "
                      "basis: status = %s Try IPX\n",
                      lpStatusToString(ipm_result.status));
          if (ipm_backend) ipm_backend->setBarrierSolver(kIpxString);
          ipm->configure(ipm_settings);
          mipsolver.profiling_->solveCall("LP4", mipsolver.submip);
          ipm_request.time_limit = makeRequest(LpMethod::kBarrier).time_limit;
          if (!(ipm_request.time_limit > 0)) return Status::kError;
          ipm->solve(ipm_request, ipm_result);
        }
        // Stopped by the time limit: no recovery (the re-solve would start
        // from whatever basis IPX left, with no time to run).
        if (ipm_result.status == LpStatus::kTimeLimit) return Status::kError;
        LpBasis ipm_basis;
        ipm->getBasis(ipm_basis);
        lpsolver->setBasis(ipm_basis);
        return run(false);
      }

      // printf("error: lpsolver reached iteration limit\n");
      return Status::kError;
    }
    case LpStatus::kTimeLimit:
      return Status::kError;
    case LpStatus::kWorkLimit:
    case LpStatus::kInterrupted:
      // a heuristic's work deadline (complementarityLns) stopped the solve
      // on purpose: an error for the search, but not an unexpected status
      return Status::kError;
    default:
      // printf("error: lpsolver stopped with unexpected status %"
      // HIGHSINT_FORMAT "\n",
      //        (HighsInt)model_status);
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kWarning,
                   "LP solved to unexpected status: %s\n",
                   model_empty ? "Empty" : lpStatusToString(info.status));
      return Status::kError;
  }
}

// ---------------------------------------------------------------------------
// Root LP racing (docs/root_lp_racing.md)
//
// Measured 2026-09-23 on the ten heaviest-root curated instances: no single
// algorithm wins even half of them (dual simplex 4, IPX 5 incl. two that
// nothing else finishes, HiPO 2), with 2-10x margins.  The race picks the
// winner per instance without a rule.  Only the main MIP's FIRST basis-less
// root solve races (node LPs and re-solves are warm dual simplex); the
// bilevel gate keeps the plain-MIP path byte-identical; j = 1 never enters
// this code, so -j 1 behaviour is today's.
//
// Static grace period (user decision 2026-09-23): the extra lanes start only
// after dual simplex has run HBS_ROOT_RACE_GRACE seconds (default 1.0)
// without finishing.  On the curated set ~400 of 434 root LPs finish inside
// it and pay nothing; the heavy ones lose at most the grace.  Wall-clock
// based, hence nondeterministic; to be moved to ticks later.
namespace {
struct RootRaceShared {
  // Stops the dual simplex on the relaxation (a lane has won).
  std::atomic<bool> dual_stop{false};
  // Stops the lanes (the race is decided, or the MIP's deadline passed).
  std::atomic<bool> lane_stop{false};
  std::atomic<int> winner{-1};  // 0 = dual simplex on lpsolver, k = lane k
};
// When a HiGHS lane's IPM phase ended.  IPX and HiPO pass the iteration
// number to the IPM interrupt callback only from IPM iterations; crossover
// (IPX's, which HiPO also runs) and IPX's inner linear solves call it with
// -1.  So the last callback with a count >= 0 marks the end of IPM.  Another
// backend has no such hook: its lane reports its whole wall as IPM.
struct RootRaceLaneClock {
  std::atomic<double> ipm_end{-1.0};
};
// A lane is an LpSolverInterface of the relaxation's backend, created
// through the factory and configured like the relaxation (its LpSettings,
// plus the HiGHS relaxation tuning on the HiGHS backend), that solves a copy
// of the LP by its own method.
struct RootRaceLane {
  std::string name;
  LpMethod method = LpMethod::kBarrier;
  HighsInt threads = 1;
  std::unique_ptr<LpSolverInterface> lp;
  std::shared_ptr<RootRaceLaneClock> clock =
      std::make_shared<RootRaceLaneClock>();
  std::unique_ptr<HighsProfiling> profiling;
  LpSolveResult result;
  bool ran = false;
  double ipm_wall = 0.0;
  double crossover_wall = 0.0;
  double wall = 0.0;
  std::thread thread;
};
double rootRaceGrace() {
  static const double v = [] {
    const char* p = std::getenv("HBS_ROOT_RACE_GRACE");
    const double g = p ? std::atof(p) : 1.0;
    return g >= 0.0 ? g : 1.0;
  }();
  return v;
}
double rootRaceMaxNnz() {
  static const double v = [] {
    const char* p = std::getenv("HBS_ROOT_RACE_MAX_NNZ");
    const double g = p ? std::atof(p) : 50e6;
    return g > 0.0 ? g : 50e6;
  }();
  return v;
}
// The per-lane trace is -V output; the default log carries the method list
// (Configuration), the "Start ... root relaxation" line and the winner in
// the Relaxation row.
bool rootRaceLog() {
  static const bool v = ::highs::bilevel::util::hbs_verbose();
  return v;
}
bool rootRaceOn() {
  static const bool v =
      ::highs::bilevel::util::hbs_env_on("HBS_ROOT_RACE", true);
  return v;
}
std::string raceSecs(double t) {
  char b[32];
  std::snprintf(b, sizeof(b), "%.2fs", t);
  return b;
}
// Display name of a lane / method, as the log prints it mid-sentence.
std::string rootLpMethodLabel(const std::string& name) {
  if (name == "ipx") return "IPX";
  if (name == "hipo") return "HiPO";
  if (name == "barrier") return "barrier";
  if (name == "primal") return "primal simplex";
  return "dual simplex";
}
// Lane set: HBS_ROOT_RACE_LANES overrides (comma list; dual is implicit and
// always runs on lpsolver).  Defaults per backend: HiGHS "ipx,hipo" (a
// primal-simplex lane was measured out there, docs/root_lp_racing.md);
// other backends "barrier,primal" (their own barrier with crossover, and
// primal simplex).  A name the backend does not offer is skipped.
std::vector<std::string> rootRaceLaneNames(LpBackendKind kind) {
  const char* p = std::getenv("HBS_ROOT_RACE_LANES");
  const std::string spec =
      p ? p : (kind == LpBackendKind::kHiGHS ? "ipx,hipo" : "barrier,primal");
  std::vector<std::string> out;
  size_t start = 0;
  while (start <= spec.size()) {
    size_t comma = spec.find(',', start);
    if (comma == std::string::npos) comma = spec.size();
    const std::string tok = spec.substr(start, comma - start);
    if (!tok.empty() && tok != "dual") out.push_back(tok);
    start = comma + 1;
  }
  return out;
}
// Whether `kind` can run lane `name`: on HiGHS ipx always and hipo when the
// HiPO solver is built in; elsewhere barrier and primal when the backend
// has them.
bool rootRaceLaneAvailable(LpBackendKind kind, const std::string& name) {
  if (kind == LpBackendKind::kHiGHS) {
    if (name == "ipx") return true;
    if (name == "hipo") {
      static const bool ok = HighsLpBackend::barrierSolverAvailable(kHipoString);
      return ok;
    }
    return false;
  }
  if (name != "barrier" && name != "primal") return false;
  std::unique_ptr<LpSolverInterface> probe = createLpSolver(kind);
  if (!probe) return false;
  const uint32_t need = name == "barrier"
                            ? (kLpCapabilityBarrier | kLpCapabilityCrossover)
                            : kLpCapabilityPrimalSimplex;
  return (probe->capabilities() & need) == need;
}
// The lane that takes the spare threads left after the single-thread ones:
// HiPO on HiGHS, the barrier elsewhere.
bool rootRaceLaneMultithreaded(const std::string& name) {
  return name == "hipo" || name == "barrier";
}
}  // namespace

bool HighsLpRelaxation::rootRaceEligible(bool valid_basis, bool use_simplex,
                                          bool log_reason) const {
  const bool race_on = rootRaceOn();
  const char* why = nullptr;
  const auto& bl = mipsolver.model_->bilevel_;
  const HighsInt nthreads = mipsolver.options_mip_->threads > 0
                                ? mipsolver.options_mip_->threads
                                : (HighsInt)highs::parallel::num_threads();
  if (!race_on) why = "HBS_ROOT_RACE=0";
  else if (!use_simplex) why = "IPM requested via mip_lp_solver";
  else if (valid_basis) why = "warm solve (basis present)";
  else if (mipsolver.submip) why = "sub-MIP";
  else if (side_thread_mode_) why = "side thread";
  else if (this->solved_first_lp) why = "not the first root solve";
  else if (bl.pairs.empty() && bl.row_pairs.empty()) why = "no pairs (plain MIP)";
  else if (nthreads < 2) why = "threads < 2";
  else if (rootRaceLaneNames(lpsolver->kind()).empty())
    why = "no lanes configured";
  else if ((double)lpsolver->numNonzeros() > rootRaceMaxNnz())
    why = "LP above HBS_ROOT_RACE_MAX_NNZ";
  if (why && log_reason && rootRaceLog() && !mipsolver.submip &&
      !side_thread_mode_ &&
      !this->solved_first_lp)
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "[root-race] not racing: %s (solved_first_lp=%d threads=%d)\n",
                 why, (int)this->solved_first_lp, (int)nthreads);
  return why == nullptr;
}

bool HighsLpRelaxation::rootRaceWillArm() const {
  return rootRaceEligible(lpsolver->basisValid(),
                          !useIpm(mipsolver.options_mip_->mip_lp_solver),
                          /*log_reason=*/false);
}

std::vector<std::string> HighsLpRelaxation::rootLpMethods(HighsInt threads,
                                                          LpBackendKind kind) {
  std::vector<std::string> out{"Dual simplex"};
  if (threads <= 0) threads = (HighsInt)std::thread::hardware_concurrency();
  if (!rootRaceOn() || threads < 2) return out;
  // Mirrors runRootRace's lane loop: one lane per spare thread, in order,
  // an unavailable lane dropped.
  HighsInt used = 0;
  for (const std::string& name : rootRaceLaneNames(kind)) {
    if (used >= threads - 1) break;
    if (!rootRaceLaneAvailable(kind, name)) continue;
    out.push_back(name == "barrier"  ? std::string("Barrier")
                  : name == "primal" ? std::string("Primal simplex")
                                     : rootLpMethodLabel(name));
    ++used;
  }
  return out;
}

void HighsLpRelaxation::resetRootLpMethod() {
  const std::string& s = mipsolver.options_mip_->mip_lp_solver;
  root_lp_method_ = !lpsolver->basisValid() && useIpm(s)
                        ? (s == kHipoString ? "HiPO" : "IPX")
                        : "dual simplex";
  root_lp_method_iters_ = -1;
  root_lp_ipm_time_ = root_lp_crossover_time_ = 0.0;
  root_lp_crossover_iters_ = -1;
}

const LpSolveResult& HighsLpRelaxation::runRootRace(
    const LpSolveRequest& request) {
  const HighsOptions& mo = *mipsolver.options_mip_;
  const HighsInt nthreads =
      mo.threads > 0 ? mo.threads : (HighsInt)highs::parallel::num_threads();
  const double race_t0 = mipsolver.timer_.read();
  const double grace = rootRaceGrace();
  const LpBackendKind kind = lpsolver->kind();
  // Every lane is an LpSolverInterface of the relaxation's backend: no raw
  // solver access.  Dual simplex runs ONCE, start to finish, on this
  // thread; the lanes join it after the grace period if it is still going.
  // Stopping it at the grace point and re-entering the solve looked free
  // but is not: on supportcase19_50_50 the re-entered dual ran ~93
  // iterations/s against ~5,400/s uninterrupted and never finished (time
  // limit against 73 s) -- with no lanes at all, so the restart alone.
  // The LP is copied here, before the dual starts: during a simplex solve
  // the backend may hold the model inside its solver (HiGHS moves it), so
  // it cannot be read from another thread later.  Each lane loads the copy
  // on its own thread once the grace has passed.
  auto shared = std::make_shared<RootRaceShared>();
  // The lanes stop when another has won AND when the MIP's own deadline
  // has passed: on netdiversion_0_100 at j = 2 both HiGHS lanes reported
  // their own "time limit reached" only after 477 s of a 300 s limit -- each
  // sub-solver's internal accounting disagreed with the MIP clock -- so the
  // race, and with it the run, overran by 60 %.  The launcher thread watches
  // the MIP clock and raises the lanes' interrupt flag at the deadline.
  const double race_deadline = mo.time_limit;
  LpModel lp_copy;
  std::vector<RootRaceLane> lanes;
  {
    const std::vector<std::string> names = rootRaceLaneNames(kind);
    const HighsInt spare = nthreads - 1;  // dual keeps its thread
    HighsInt singles = 0;
    for (const std::string& n : names)
      if (!rootRaceLaneMultithreaded(n) && rootRaceLaneAvailable(kind, n))
        ++singles;
    HighsInt used = 0;
    for (const std::string& name : names) {
      if (used >= spare) break;
      if (!rootRaceLaneAvailable(kind, name)) {
        if (rootRaceLog())
          highsLogUser(mo.log_options, HighsLogType::kInfo,
                       "[root-race] lane %s unavailable, skipped\n",
                       name.c_str());
        continue;
      }
      RootRaceLane lane;
      lane.name = name;
      lane.method =
          name == "primal" ? LpMethod::kPrimalSimplex : LpMethod::kBarrier;
      // The multithreaded lane takes the spare threads left after the
      // single-thread lanes; every lane gets at least one.
      if (rootRaceLaneMultithreaded(name))
        lane.threads = std::max<HighsInt>(1, spare - std::min(singles, spare - 1));
      lane.lp = createLpSolver(kind);
      if (!lane.lp) continue;
      // The lane solves in the relaxation's environment: its LpSettings
      // (tolerances, seed, LP presolve: the relaxation's first root solve
      // runs with presolve as configured, and on ex10_0_100 IPX costs
      // 28.5 s with presolve and 137 s without), and on HiGHS the same
      // relaxation tuning.  Only what makes it a lane is overridden.
      LpSettings settings = lp_settings_;
      settings.output = LpToggle::kOff;
      settings.threads = LpThreads::kFixed;
      settings.num_threads = (int)lane.threads;
      if (name == "hipo") settings.parallel = LpToggle::kOn;
      if (HighsLpBackend* hb = HighsLpBackend::from(lane.lp.get())) {
        hb->setEntry(HighsLpEntry::kRun);
        hb->setBarrierSolver(name == "hipo" ? kHipoString : kIpxString);
        applyRelaxationTuning(*hb, mo);
        std::shared_ptr<RootRaceLaneClock> clock = lane.clock;
        const HighsTimer* timer = &mipsolver.timer_;
        hb->setCallbackChain(
            [clock, timer](int type, const std::string&,
                           const HighsCallbackOutput* out,
                           HighsCallbackInput*, void*) {
              if (type == kCallbackIpmInterrupt && out &&
                  out->ipm_iteration_count >= 0)
                clock->ipm_end.store(timer->read(), std::memory_order_relaxed);
            },
            nullptr);
      }
      if (lane.lp->configure(settings) == LpReturn::kError) {
        if (rootRaceLog())
          highsLogUser(mo.log_options, HighsLogType::kInfo,
                       "[root-race] lane %s refused its settings, skipped\n",
                       name.c_str());
        continue;
      }
      lanes.push_back(std::move(lane));
      used += 1;
    }
    if (!lanes.empty() && lpsolver->getModel(lp_copy) != LpReturn::kOk)
      lanes.clear();
  }
  if (lanes.empty()) {  // nothing to race
    LpSolveResult result;
    solveTraced(request, result);
    return lpsolver->lastResult();
  }
  // The launcher starts the lanes once the grace period has passed with the
  // dual still running (a dual that finishes first cancels it, and the root
  // pays only the copy above), then watches the MIP deadline until every
  // lane has returned.
  struct {
    std::mutex m;
    std::condition_variable cv;
    bool dual_done = false;
    bool lanes_started = false;
  } launch;
  std::atomic<int> lanes_running{0};
  // Every lane result and the launcher's own work are guarded: an
  // exception on a lane or launcher thread (bad_alloc while loading a large
  // LP copy, a thread that cannot start) must end that lane with an error
  // result, never in std::terminate.
  auto failLane = [](RootRaceLane& lane) {
    lane.result = LpSolveResult();
    lane.result.status = LpStatus::kError;
    lane.result.call_status = LpReturn::kError;
  };
  std::thread launcher([&]() {
    try {
      {
        std::unique_lock<std::mutex> lk(launch.m);
        if (launch.cv.wait_for(lk, std::chrono::duration<double>(grace),
                               [&] { return launch.dual_done; }))
          return;
        launch.lanes_started = true;
      }
      const double remaining_wall =
          std::max(0.0, mo.time_limit - mipsolver.timer_.read());
      lanes_running.store((int)lanes.size());
      for (size_t k = 0; k < lanes.size(); ++k) {
        RootRaceLane& lane = lanes[k];
        const int id = (int)k + 1;
        try {
          lane.thread = std::thread([&lane, &lp_copy, &failLane, shared, id,
                                     remaining_wall, &request, &lanes_running,
                                     kind, this]() {
            struct Done {
              std::atomic<int>& n;
              ~Done() { n.fetch_sub(1); }
            } done{lanes_running};
            try {
              if (kind == LpBackendKind::kHiGHS) {
                // A HiGHS solve needs the calling thread in a task scheduler of
                // the lane's size, and a profiling target of its own.
                highs::parallel::initialize_scheduler(lane.threads);
                lane.profiling.reset(new HighsProfiling());
                if (HighsLpBackend* hb = HighsLpBackend::from(lane.lp.get()))
                  hb->initializeSingleThreadedProfiling(lane.profiling.get());
              }
              // LP presolve and HiPO's analyse/factorise do not poll the
              // interrupt, so a lane that has entered them keeps the joining
              // thread waiting until they finish.  Do not enter them at all
              // once the race is decided (a dual that finishes just after the
              // grace).
              auto decided = [&] {
                return shared->lane_stop.load(std::memory_order_acquire);
              };
              if (decided()) return;
              if (lane.lp->loadModel(lp_copy) != LpReturn::kOk) return;
              if (decided()) return;
              LpSolveRequest lane_request;
              lane_request.start = LpStart::kCold;
              lane_request.method = lane.method;
              if (lane.method == LpMethod::kBarrier)
                lane_request.crossover = LpToggle::kOn;
              lane_request.objective_cutoff = request.objective_cutoff;
              if (remaining_wall > 0) lane_request.time_limit = remaining_wall;
              lane_request.interrupt = &shared->lane_stop;
              const double t0 = mipsolver.timer_.read();
              lane.ran = true;
              lane.lp->solve(lane_request, lane.result);
              lane.wall = mipsolver.timer_.read() - t0;
              const double ipm_end = lane.clock->ipm_end.load();
              lane.ipm_wall = lane.method != LpMethod::kBarrier ? 0.0
                              : ipm_end >= 0.0                  ? ipm_end - t0
                                                                : lane.wall;
              lane.crossover_wall =
                  lane.method != LpMethod::kBarrier
                      ? 0.0
                      : std::max(0.0, lane.wall - lane.ipm_wall);
              if (lane.result.call_status != LpReturn::kError &&
                  lane.result.status == LpStatus::kOptimal &&
                  lane.result.basis_valid && lane.lp->basisValid()) {
                int expected = -1;
                if (shared->winner.compare_exchange_strong(expected, id)) {
                  shared->lane_stop.store(true, std::memory_order_release);
                  shared->dual_stop.store(true, std::memory_order_release);
                }
              }
            } catch (...) {
              failLane(lane);
            }
          });
        } catch (...) {
          // The thread did not start: this lane and the ones after it do not
          // run.
          for (size_t r = k; r < lanes.size(); ++r) failLane(lanes[r]);
          lanes_running.fetch_sub((int)(lanes.size() - k));
          break;
        }
      }
      // The MIP deadline bounds the lanes whatever their own clocks say.
      while (lanes_running.load() > 0) {
        if (race_deadline < kHighsInf &&
            mipsolver.timer_.read() >= race_deadline)
          shared->lane_stop.store(true, std::memory_order_release);
        std::unique_lock<std::mutex> lk(launch.m);
        launch.cv.wait_for(lk, std::chrono::milliseconds(20));
      }
    } catch (...) {
      // The launcher failed (its lanes, if any, are joined by the caller):
      // stop the lanes, whose deadline it no longer watches.
      shared->lane_stop.store(true, std::memory_order_release);
    }
  });
  // The dual stops early only when a lane has won; the MIP's deadline is its
  // own time limit, so a root that runs out reports kTimeLimit as usual.
  // Joins the launcher and every lane on every exit from here, an exception
  // in the dual solve included (the lanes are stopped first); idempotent.
  struct RaceJoiner {
    std::function<void()> join;
    ~RaceJoiner() {
      if (join) join();
    }
  } joiner;
  joiner.join = [&]() {
    if (!launcher.joinable()) return;
    {
      std::lock_guard<std::mutex> lk(launch.m);
      launch.dual_done = true;
    }
    launch.cv.notify_all();
    launcher.join();
    for (RootRaceLane& lane : lanes)
      if (lane.thread.joinable()) lane.thread.join();
    shared->lane_stop.store(true, std::memory_order_release);
  };
  // On an exception from the dual solve the lanes are stopped before the
  // joiner waits for them (destroyed first: declared last).
  struct StopOnUnwind {
    explicit StopOnUnwind(RootRaceShared& s) : shared(s) {}
    RootRaceShared& shared;
    bool armed = true;
    ~StopOnUnwind() {
      if (armed) shared.lane_stop.store(true, std::memory_order_release);
    }
  } stop_on_unwind(*shared);
  LpSolveRequest dual_request = request;
  dual_request.interrupt = &shared->dual_stop;
  LpSolveResult dual_result;
  solveTraced(dual_request, dual_result);
  stop_on_unwind.armed = false;
  const double dual_wall = mipsolver.timer_.read() - race_t0;
  const LpStatus dual_status = dual_result.status;
  const LpCount dual_iters = std::max<LpCount>(0, dual_result.simplex_iterations);
  // The dual wins only with a verdict.  One that FAILED -- a solver error,
  // kUnknown, an iteration limit, an interrupt by a lane's win -- must not
  // stop lanes that may still deliver an optimal basis: they run on to their
  // own finish, a lane win (which stops the rest) or the MIP deadline.  A
  // time limit is the deadline itself, so it stops them as well.
  const bool dual_conclusive =
      dual_result.call_status != LpReturn::kError &&
      (dual_status == LpStatus::kOptimal ||
       dual_status == LpStatus::kInfeasible ||
       dual_status == LpStatus::kUnbounded ||
       dual_status == LpStatus::kUnboundedOrInfeasible ||
       dual_status == LpStatus::kObjectiveCutoff ||
       dual_status == LpStatus::kTimeLimit);
  if (dual_conclusive) {
    int expected = -1;
    shared->winner.compare_exchange_strong(expected, 0);
    shared->lane_stop.store(true, std::memory_order_release);
  }
  joiner.join();
  if (!launch.lanes_started) {
    if (rootRaceLog())
      highsLogUser(mo.log_options, HighsLogType::kInfo,
                   "[root-race] %s finished inside the %.2fs grace "
                   "(%s, %d iterations, %.2fs); no race\n",
                   root_lp_method_.c_str(), grace, lpStatusToString(dual_status),
                   (int)dual_iters, dual_wall);
    return lpsolver->lastResult();
  }
  const int winner = shared->winner.load();
  if (rootRaceLog()) {
    highsLogUser(mo.log_options, HighsLogType::kInfo,
                 "[root-race] lane %s: %s, %d iterations, %.2fs (lanes "
                 "from %.2fs)%s\n",
                 root_lp_method_ == "primal simplex" ? "primal" : "dual",
                 lpStatusToString(dual_status), (int)dual_iters, dual_wall,
                 grace, winner == 0 ? "  <- winner" : "");
    for (size_t k = 0; k < lanes.size(); ++k) {
      const RootRaceLane& lane = lanes[k];
      const std::string work =
          lane.method == LpMethod::kBarrier
              ? std::to_string((long long)std::max<LpCount>(
                    0, lane.result.ipm_iterations)) +
                    " IPM (" + raceSecs(lane.ipm_wall) + ") + " +
                    std::to_string((long long)std::max<LpCount>(
                        0, lane.result.crossover_iterations)) +
                    " crossover iterations (" + raceSecs(lane.crossover_wall) +
                    ")"
              : std::to_string((long long)std::max<LpCount>(
                    0, lane.result.simplex_iterations)) +
                    " iterations";
      highsLogUser(mo.log_options, HighsLogType::kInfo,
                   "[root-race] lane %s (%d thread%s): %s, %s, %.2fs%s\n",
                   lane.name.c_str(), (int)lane.threads,
                   lane.threads == 1 ? "" : "s",
                   lane.ran || lane.result.status == LpStatus::kError
                       ? lpStatusToString(lane.result.status)
                       : "not started",
                   work.c_str(), lane.wall,
                   winner == (int)k + 1 ? "  <- winner" : "");
    }
  }
  if (winner > 0) {
    // A lane won: install its basis and re-solve warm so lpsolver's internal
    // state is consistent (the iteration-limit IPM fallback below does the
    // same).
    const RootRaceLane& lane = lanes[winner - 1];
    // The Relaxation row reports the winner's own work: the warm re-solve
    // below is 0 iterations and dual's interrupted run is not the answer.
    root_lp_method_ = rootLpMethodLabel(lane.name);
    if (lane.method == LpMethod::kBarrier) {
      root_lp_method_iters_ = (HighsInt)lane.result.ipm_iterations;
      root_lp_ipm_time_ = lane.ipm_wall;
      root_lp_crossover_time_ = lane.crossover_wall;
      root_lp_crossover_iters_ = (HighsInt)lane.result.crossover_iterations;
    } else {
      root_lp_method_iters_ = (HighsInt)lane.result.simplex_iterations;
    }
    // The dual's discarded iterations and the winner's own pivots are the
    // simplex work behind this root; the warm re-solve below is ~0.
    const LpCount lane_pivots =
        lane.method == LpMethod::kBarrier ? lane.result.crossover_iterations
                                          : lane.result.simplex_iterations;
    creditRootWork((HighsInt)dual_iters +
                   (HighsInt)std::max<LpCount>(0, lane_pivots));
    LpBasis basis;
    lane.lp->getBasis(basis);
    lpsolver->setBasis(basis);
    LpSolveResult warm_result;
    solveTraced(request, warm_result);
    if (rootRaceLog())
      highsLogUser(mo.log_options, HighsLogType::kInfo,
                   "[root-race] winner %s installed: warm re-solve %s, %d "
                   "iterations; race total %.2fs\n",
                   lane.name.c_str(), lpStatusToString(warm_result.status),
                   (int)std::max<LpCount>(0, warm_result.simplex_iterations),
                   mipsolver.timer_.read() - race_t0);
  }
  // winner == 0: dual's verdict stands.  winner == -1: the dual failed and no
  // lane produced an optimal basis either; run() maps the dual's status and
  // takes its usual error path.
  return lpsolver->lastResult();
}

HighsLpRelaxation::Status HighsLpRelaxation::resolveLp(HighsDomain* domain) {
  fractionalints.clear();

  static const bool _lpsubprof = std::getenv("HBS_NODE_PROFILE") != nullptr;
  bool solveagain;
  do {
    solveagain = false;
    if (domain) {
      const double _tf = _lpsubprof ? mipsolver.timer_.read() : 0.0;
      flushDomain(*domain);
      if (_lpsubprof)
        mipsolver.mipdata_->node_lp_flush_time_ += mipsolver.timer_.read() - _tf;
    }
    // Mark this as a genuine node re-solve for the duration of run() (drives
    // the resident fast lane and the frozen-randvec guard).  RAII-scoped so a
    // throw out of run() cannot leave the flag set and poison the next
    // resolveLp() call.
    {
      struct NodeResolveScope {
        bool& flag;
        explicit NodeResolveScope(bool& f) : flag(f) { flag = true; }
        ~NodeResolveScope() { flag = false; }
      } _node_resolve_scope(node_resolve_active_);
      status = run();
    }

    switch (status) {
      case Status::kUnscaledInfeasible:
      case Status::kUnscaledDualFeasible:
      case Status::kUnscaledPrimalFeasible:
      case Status::kOptimal: {
        HighsHashTable<HighsInt, std::pair<double, int>> fracints(
            maxNumFractional);
        const Solution sol = getSolution();
        ModelView lp = getModelView();
        const MatrixView matrix = getMatrixView();

        HighsCDouble objsum = 0;
        bool roundable = true;
        const HighsDomain& globaldom =
            (worker_ && mipsolver.mipdata_->parallelLockActive())
                ? worker_->getGlobalDomain()
                : mipsolver.mipdata_->getDomain();

        // Side-thread copies skip the fractionality scan entirely: it reads
        // the shared cliquetable and the live global domain, and its
        // roundable branch adds incumbents -- all main-thread state. The
        // probe consumes only objective/status, and an empty fractionalints
        // also keeps the incumbent branch below dead.
        static const std::vector<HighsInt> kNoScanCols;
        const std::vector<HighsInt>& scan_cols =
            side_thread_mode_ ? kNoScanCols : mipsolver.mipdata_->integral_cols;
        for (HighsInt i : scan_cols) {
          // for the fractionality we assume that LP bounds are not violated
          // bounds that are violated by the unscaled LP are indicated by the
          // return status already
          double val = std::max(std::min(sol.col_value[i], lp.col_upper[i]),
                                lp.col_lower[i]);

          if (fractionality(val) > mipsolver.mipdata_->feastol) {
            HighsInt col = i;
            roundable = roundable && (mipsolver.mipdata_->uplocks[col] == 0 ||
                                      mipsolver.mipdata_->downlocks[col] == 0);

            const HighsCliqueTable::Substitution* subst =
                mipsolver.mipdata_->cliquetable.getSubstitution(col);
            while (subst != nullptr) {
              if (lp.col_lower[subst->replace.col] ==
                  lp.col_upper[subst->replace.col]) {
                if (domain) {
                  // CliqueVar::weight over the LP's lower bounds
                  const double lb = lp.col_lower[subst->replace.col];
                  domain->fixCol(col, subst->replace.val ? lb : 1.0 - lb);
                  if (domain->infeasible()) {
                    objective = kHighsInf;
                    status = Status::kInfeasible;
                    return status;
                  }
                } else
                  break;
              }

              // Spot cases where a global domain change during the search has
              // led to a clique and the local domain has branched into a state
              // where the clique subst. would be invalid for the local domain.
              // TODO: Turn into assert when search becomes parallel
              if (domain) {
                double replace_val = subst->replace.val == 0 ? 1.0 - val : val;
                double replace_lb = domain->col_lower_[subst->replace.col];
                double replace_ub = domain->col_upper_[subst->replace.col];
                double feastol = mipsolver.mipdata_->feastol;
                if ((replace_val < replace_lb - feastol) ||
                    (replace_val > replace_ub + feastol)) {
                  break;
                }
              }

              col = subst->replace.col;
              if (subst->replace.val == 0) val = 1.0 - val;

              subst = mipsolver.mipdata_->cliquetable.getSubstitution(col);
            }

            if (adjustSymBranchingCol)
              col = mipsolver.mipdata_->symmetries.getBranchingColumn(
                  lp.col_lower, lp.col_upper, col);

            auto& pair = fracints[col];
            pair.first += val;
            pair.second += 1;
          } else {
            if (lpsolver->colBasisStatus(i) == LpBasisStatus::kBasic)
              continue;

            const double glb = globaldom.col_lower_[i];
            const double gub = globaldom.col_upper_[i];

            if (std::min(gub - sol.col_value[i], sol.col_value[i] - glb) <=
                mipsolver.mipdata_->feastol)
              continue;

            const HighsInt colStart = matrix.start[i];
            const HighsInt colEnd = matrix.start[i + 1];
            const HighsInt numModelEntries =
                mipsolver.model_->a_matrix_.start_[i + 1] -
                mipsolver.model_->a_matrix_.start_[i];

            // skip further checks if the column has no entry in any cut
            if (colEnd - colStart == numModelEntries) continue;

            // Only the cut rows' entries; where in the column they sit is
            // the backend's business.
            for (HighsInt j = colStart; j < colEnd; ++j) {
              HighsInt row = matrix.index[j];
              if (row < mipsolver.numRow()) continue;

              // age is already zero, so irrelevant whether we reset it
              if (lprows[row].age == 0) continue;

              // check that row has no slack in the current solution
              if (sol.row_value[row] <
                  lp.row_upper[row] - mipsolver.mipdata_->feastol)
                continue;

              lprows[row].age = 0;
            }
          }
        }

        maxNumFractional =
            std::max((HighsInt)fracints.size(), maxNumFractional);

        if (domain && !domain->getChangedCols().empty()) {
          // printf("resolving due to fixings of substituted columns\n");
          solveagain = true;
          continue;
        }

        for (const auto& it : fracints) {
          fractionalints.emplace_back(
              it.key(), it.value().first / (double)it.value().second);
        }

        if (roundable && !fractionalints.empty() && !side_thread_mode_) {
          std::vector<double> roundsol = sol.col_value;

          for (const std::pair<HighsInt, double>& fracint : fractionalints) {
            // get column index
            HighsInt col = fracint.first;
            // round based on locks and sign of objective coefficient
            if (mipsolver.mipdata_->uplocks[col] == 0 &&
                (mipsolver.colCost(col) < 0 ||
                 mipsolver.mipdata_->downlocks[col] != 0)) {
              // round up
              roundsol[col] = std::min(
                  std::ceil(fracint.second - mipsolver.mipdata_->feastol),
                  lp.col_upper[col] == kHighsInf
                      ? kHighsInf
                      : std::floor(lp.col_upper[col] +
                                   mipsolver.mipdata_->feastol));
            } else {
              // round down
              roundsol[col] = std::max(
                  std::floor(fracint.second + mipsolver.mipdata_->feastol),
                  lp.col_lower[col] == -kHighsInf
                      ? -kHighsInf
                      : std::ceil(lp.col_lower[col] -
                                  mipsolver.mipdata_->feastol));
            }
          }

          const auto& cliquesubst =
              mipsolver.mipdata_->cliquetable.getSubstitutions();
          for (HighsInt k = cliquesubst.size() - 1; k >= 0; --k) {
            if (cliquesubst[k].replace.val == 0)
              roundsol[cliquesubst[k].substcol] =
                  1 - roundsol[cliquesubst[k].replace.col];
            else
              roundsol[cliquesubst[k].substcol] =
                  roundsol[cliquesubst[k].replace.col];
          }

          for (HighsInt i = 0; i != mipsolver.numCol(); ++i)
            objsum += roundsol[i] * mipsolver.colCost(i);

          if (!mipsolver.mipdata_->parallelLockActive() || !worker_) {
            mipsolver.mipdata_->addIncumbent(
                roundsol, static_cast<double>(objsum), kSolutionSourceSolveLp);
          } else {
            worker_->addIncumbent(roundsol, static_cast<double>(objsum),
                                  kSolutionSourceSolveLp);
          }
          objsum = 0;
        }

        for (HighsInt i = 0; i != mipsolver.numCol(); ++i)
          objsum += sol.col_value[i] * mipsolver.colCost(i);

        // Repair: the unscaled point misses primal feasibility, but nothing is
        // left to branch on, so try clamping it back inside the bounds and
        // claiming the stronger status.
        //
        // `fractionalints.empty()` is the "nothing left to branch on" test for
        // the INTEGER mechanism only, and it is vacuous in a model whose lower
        // level is continuous -- zero integer columns means it holds at every
        // node.  The complementarity disjunction needs its own test, and it
        // has to be applied to the REPAIRED point, since clamping moves it.
        if (fractionalints.empty() && !unscaledPrimalFeasible(status)) {
          lp = getModelView();  // re-read after the incumbent call above
          std::vector<double> fixSol = sol.col_value;
          for (HighsInt i = 0; i < mipsolver.numCol(); ++i) {
            if (fixSol[i] < lp.col_lower[i])
              fixSol[i] = lp.col_lower[i];
            else if (fixSol[i] > lp.col_upper[i])
              fixSol[i] = lp.col_upper[i];
            else if (mipsolver.isColIntegral(i))
              fixSol[i] = std::round(fixSol[i]);
          }

          // checkSolution validates column bounds, integrality and rows --
          // never complementarity.  Without the second test a clamped,
          // NON-complementary point can be substituted for the LP solution and
          // have the status promoted to kOptimal, which then opens the
          // incumbent path in evaluateNode and, worse, satisfies the
          // all-columns-fixed prune in branch() (`getStatus() == kOptimal` ->
          // opensubtrees = 0), discarding a subtree on the strength of a point
          // that is not bilevel-feasible.  Note this gates the PROMOTION, not
          // the block: testing the raw LP point when ARMING instead would
          // disable the repair everywhere, since a node whose disjunction is
          // still open is the normal case -- that is what branching is for.
          if (mipsolver.mipdata_->checkSolution(fixSol) &&
              mipsolver.mipdata_->complementarityFeasible(fixSol)) {
            lpsolver->mutableColValues() = std::move(fixSol);
            if (unscaledDualFeasible(status))
              status = Status::kOptimal;
            else
              status = Status::kUnscaledPrimalFeasible;
          }
        }

        objective = double(objsum);
        break;
      }
      case Status::kInfeasible:
        objective = kHighsInf;
        break;
      default:
        break;
    }
  } while (solveagain);

  return status;
}
