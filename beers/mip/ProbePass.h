/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/ProbePass.h
 * @brief One complementarity probe pass (ProbePass), with its settings
 * (ProbePassConfig), its by-product sinks (ProbePassOutputs), the dual proofs
 * it harvests (ProbeProof) and the decision bus of the parallel root pass
 * (ProbeShare).
 */
#ifndef BEERS_MIP_PROBE_PASS_H_
#define BEERS_MIP_PROBE_PASS_H_

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <mutex>
#include <vector>

#include "beers/mip/DeferredSolution.h"
#include "lp_data/HConst.h"
#include "lp_data/HighsLp.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsDomainChange.h"
#include "util/HighsInt.h"

class HighsDomain;
class HighsMipSolver;
struct HighsMipSolverData;

namespace beers {
namespace mip {

// --- Probe by-products beyond fixings (root bound, dual proofs) ---
// A dual proof harvested from a refuted probe LP: sum vals*x <= rhs, valid
// for every improving solution (cutoff-conditional, the same class as the
// probe fixings). Globalized by computeDualProof against a PRISTINE
// baseline domain (the live global domain on the serial path; a pass-start
// snapshot for the parallel pass's workers), so the forced side and
// pass-local decisions are folded into the rhs.
struct ProbeProof {
  std::vector<HighsInt> inds;
  std::vector<double> vals;
  double rhs;
};
// Cross-worker decision bus for the parallel root probe pass: each worker
// pushes the decisions it finds and drains the others' at pair boundaries,
// so the refutation cascade couples across slices. All decisions are globally cutoff-valid
// regardless of discovery order (the preserved slice-fan-out validity
// argument), so the bus is the only synchronization. `proved` is set on
// root closure and doubles as the workers' cancel flag.
struct ProbeShare {
  std::mutex m;
  std::vector<HighsDomainChange> decisions;
  std::atomic<bool> proved{false};
  // Pass-level effort gates.  A parallel pass lasts as long as its slowest
  // worker, so one worker stopping alone saves no wall time and only drops
  // the fixings the rest of its slice would find (nw04-0.100000, 4
  // workers, per-worker gates: same probe time, 1788 instead of 2018
  // decisions).  A loop therefore stops only once EVERY worker is idle in
  // it -- its gate tripped, or past the loop -- like the serial pass,
  // whose gates stop the whole pass.  Indexed by loop kind (0 = column,
  // 1 = row pairs) and the loop's invocation number within the pass
  // (every worker runs the same sequence); the stop latches.
  static constexpr int kGateSlots = 8;
  int num_workers = 1;
  std::atomic<int> gate_idle[2][kGateSlots];
  std::atomic<bool> gate_stop[2][kGateSlots];
  ProbeShare() {
    for (int k = 0; k < 2; ++k)
      for (int s = 0; s < kGateSlots; ++s) {
        gate_idle[k][s].store(0, std::memory_order_relaxed);
        gate_stop[k][s].store(false, std::memory_order_relaxed);
      }
  }
};
// Knob block for one probePass call (the former flat bool/double tail).
// Defaults reproduce the historical parameter defaults.
struct ProbePassConfig {
  // Harvest one-sided bounds into compl_probe_.force0_degradation/_target
  // (serial only -- member write, not thread-safe).
  bool seed_pseudocost = false;
  // Scan the row-pair loop at all.
  bool do_row_pairs = true;
  // A pass on a copy of the global domain while the tree is open
  // (incumbentCutoffDecides): it makes row pins too, which stay in that
  // copy; the caller applies only the column decisions.
  bool count_only = false;
  // Row-pair indices this pass scans, in this order (nullptr = every row
  // pair in index order).  The parallel root probe hands each worker a
  // round-robin slice: on the xu / interKP / bmilplib families the row
  // pins are the only refutation source, so slicing only the column
  // pairs (the pre-2026-09-22 fan-out) left the whole productive loop on
  // worker 0 and the pass structurally serial.
  const std::vector<size_t>* row_order = nullptr;
  // Effort-clock gates (tail abort, futility abort), on for every pass.  A
  // parallel worker runs them on a clock that leaves out the
  // re-optimisation forced by applying peer decisions (gateElapsed in
  // probePass): on the raw meter its futile stretches accrued that effort
  // and the gates fired mid-slice (xu1000, 4 workers: three workers stopped
  // after one decision each, 80 fixings lost, tree 4x), which is why they
  // were once switched off for parallel passes altogether.
  bool effort_gates = true;
  // Absolute mipsolver.timer_ deadline: stops the pass once timer_.read()
  // reaches it -- the serial root probe passes the global time limit so a
  // single blocking pass cannot overrun -t.
  double deadline = kHighsInf;
};
// Optional by-product sinks of one probePass call (the former out-pointer
// tail); nullptr = do not collect.
struct ProbePassOutputs {
  // Max-over-pairs min(zA, zB): a valid improving-solution lower bound.
  double* improving_lb = nullptr;
  // Globalized dual proofs of refuted evals (built by the LP's run();
  // see ProbeProof).
  std::vector<ProbeProof>* proofs = nullptr;
  // Sized to the column-pair count, caller-initialized to -inf: each pair's
  // TWO-SIDED value min(zA, zB) -- what branching on that pair is actually
  // worth, as opposed to either side's one-sided bound.  Feeds the leverage
  // promotion (compl_probe_.leverage_pairs).
  std::vector<double>* pair_minz = nullptr;
  // Cross-worker decision bus of the parallel root pass (in/out).
  ProbeShare* share = nullptr;
  // Parallel pass only: incumbent candidates the pass's LP copies found
  // (pre-sniff rounding).  Buffered, because no worker may write the
  // incumbent during the pass; the main thread adds them after the join.
  std::vector<DeferredSolution>* solutions = nullptr;
};

// The one complementarity probe pass, shared by the serial root probe and the
// parallel pass's workers. On CALLER-OWNED copies under `cutoff`: applies the
// reduced-cost caps, warms the LP against the capped base domain (so forced
// re-solves terminate at the objective bound instead of solving cold to the
// true optimum), then evaluates BOTH sides of each column pair (and row pin) on
// the base domain. Every solution takes one side, so opt >= min(zA, zB): if
// both sides price out at >= cutoff the pass proves root closure (no improving
// solution) -- caught even when neither fixing propagates to infeasibility,
// which single-sided probing misses; if exactly one side is cutoff-dominated,
// its opposite is decided into `out` and cascaded via `dom`. A decided side is
// globally valid against the root domain regardless of order and under any
// tighter cutoff (so a stale `cutoff` only costs aggressiveness). Stops on
// `cancel` or the yield-stall. `seed_pseudocost` harvests one-sided bounds into
// compl_probe_.force0_degradation (serial only -- member write, not
// thread-safe).
// One object runs one pass: construct it with the pass's arguments and call
// run() once, which returns true iff root closure was proved.
class ProbePass {
 public:
  ProbePass(HighsMipSolverData& mipdata, HighsDomain& dom,
            HighsLpRelaxation* lp, double cutoff,
            const std::vector<size_t>& order, size_t stall_limit,
            std::atomic<bool>& cancel, std::vector<HighsDomainChange>& out,
            const ProbePassConfig& config, const ProbePassOutputs& outputs);
  bool run();

 private:
  HighsMipSolverData& mipdata;
  HighsMipSolver& mipsolver;
  HighsDomain& dom;
  HighsLpRelaxation* lp;
  const double cutoff;
  const std::vector<size_t>& order;
  const size_t stall_limit;
  std::atomic<bool>& cancel;
  std::vector<HighsDomainChange>& out;
  const ProbePassConfig& config;
  const ProbePassOutputs& outputs;

  // The knob/sink blocks unpacked (names preserved from the historical flat
  // parameter list; per-field semantics documented on the structs above).
  const bool seed_pseudocost;
  const bool do_row_pairs;
  const std::vector<size_t>* const row_order;
  const double deadline;
  double* const improving_lb;
  std::vector<ProbeProof>* const proofs;
  std::vector<double>* const pair_minz;
  ProbeShare* const share;
  const HighsLp* model;
  const std::vector<HighsLp::ComplementarityPair>& pairs;
  const std::vector<HighsLp::ComplementarityRowPair>& row_pairs;
  const HighsInt num_col;
  const bool use_lp;
  HighsLpRelaxation::Status warm_status = HighsLpRelaxation::Status::kNotSet;
  FILE* census = nullptr;
  int census_pass = 0;
  double census_pass_t0 = 0.0;
  size_t census_solves = 0;
  int64_t census_iters = 0;
  double census_lp_s = 0.0;
  double census_e0 = 0.0;  // effort() at the start of the solve being logged
  size_t census_ev = 0;
  int census_ph = 0, census_loop = -1;
  char census_side = '-';
  double census_pass_e0 = 0.0;
  size_t chained_sides = 0;
  bool proved = false;
  size_t dbg_scanned = 0, dbg_prop = 0, dbg_lpref = 0;
  double dbg_minobj = kHighsInf, dbg_maxobj = -kHighsInf;
  const double futility_secs;
  bool futility_det = false;
  double futility_effort0 = 0.0;
  double gate_excluded_effort = 0.0;
  bool gate_drain_pending = false;
  bool trace_time = false;
  double dbg_t_prop = 0.0, dbg_t_lp = 0.0;
  double dbg_t_chg = 0.0, dbg_t_back = 0.0, dbg_t_dec = 0.0;
  double dbg_pass_t0 = 0.0;
  size_t dbg_lp_solves = 0;
  int64_t dbg_it_total = 0, dbg_it_ref = 0;
  std::vector<int64_t> dbg_it_refuted, dbg_it_open;
  int64_t dbg_it_after_drain = 0, dbg_it_other = 0, dbg_n_after_drain = 0,
          dbg_n_capped = 0;
  bool dbg_drain_pending = false;
  size_t dbg_last_dec_eval = 0;
  double dbg_last_dec_lpwall = 0.0;
  struct YieldPt {
    size_t eval;
    double effort, lpwall;
  };
  std::vector<YieldPt> dbg_yield;
  double base_lb = 0.0;
  bool last_eval_extra_changes = false;  // propagation tightened beyond the force
  double cur_base_obj = 0.0;
  bool last_ran_lp = false;              // the last evalSide actually solved the LP
  bool force_eval_prop = false;          // pre-sniff / prop sweep: propagate every eval
  bool in_presniff = false;              // pre-sniff in progress
  bool redcost_on = false;
  size_t redcost_fixes = 0, sweep_decisions = 0, sweep_evals = 0;
  int64_t last_lp_iters = 0;             // simplex iterations of that solve (0 if none)
  bool last_lp_genuine = false;          // see lpGenuineOptimal
  HighsLpRelaxation::Status last_lp_status = HighsLpRelaxation::Status::kNotSet;
  const double tail_min;
  const double tail_frac;
  bool tail_on = false;
  bool tail_seen = false;
  double tail_last_dec = 0.0;
  double tail_loop_start = 0.0;
  const int capout_k;
  int capout_run = 0;
  bool lp_off = false;
  size_t capout_pause = 8, capout_resume_at = 0;
  size_t capout_pauses = 0, capout_miss_repauses = 0;
  const double capout_secs;
  double capout_run_effort0 = 0.0;  // effort at the start of the current run
  bool lp_dirty = false;
  bool rebase_mode = false;
  bool capout_missrun = false;
  size_t dec_since_ckpt = 0;
  bool rebase_open = false;
  int rebase_cap = 0;
  int rebase_capouts = 0;
  int value_gate = 0;
  int rebase_verdict = -1;
  const int dec_prop;  // see applyDecision
  int dec_since_prop = 0;
  size_t dec_cascade = 0, batch_cascade = 0, value_cascade_batches = 0;
  size_t value_disarmed = 0;  // idle groups judged moving after a moving one
  bool batch_nonlp = false, group_lp_idle = true;
  size_t value_idle_batches = 0, value_eff_batches = 0;
  size_t value_aborts = 0, value_max_run = 0;
  double value_base_z = 0.0;
  size_t share_cursor = 0;
  std::vector<HighsDomainChange> share_fresh;
  bool seen_peer_decision = false;  // a parallel peer found a fixing
  size_t missA_c = 0, missB_c = 0;      // column-loop per-side consecutive misses
  bool abortA_c = false, abortB_c = false;
  struct IdleShadow {
    size_t shadow = 0;
    bool pend = false;
    size_t raw = 0;  // trace: the miss count without the gate
  };
  IdleShadow shA_c, shB_c;
  int gate_inv[2] = {-1, -1};  // invocation number of each loop kind
  int gate_kind = -1;          // loop kind this worker is in, -1 = none
  bool gate_idle_self = false;
  std::vector<double> stashA_col, stashA_row, stashA_cdual, stashA_rdual;
  std::vector<LpBasisStatus> stashA_cstat, stashA_rstat;
  double stashA_obj = -kHighsInf;
  bool stashA_genuine = false;
  bool ranA = false, ranB = false, exactA = false, exactB = false;
  int64_t itersA = 0, itersB = 0;
  bool stash_on = false;
  bool allow_row_pins_rc = false;
  std::vector<LpBasisStatus> live_cstat, live_rstat;
  size_t presniff_decisions = 0;
  std::vector<char> scanned;
  size_t epilogue_pos = 0;
  size_t sweep_pos = 0;
  size_t sweep_last_dec_out = 0, sweep_last_dec_eval = 0;
  double sweep_t0 = 0.0;
  int64_t sweep_work0 = 0;
  const double fallback_frac;
  size_t phase1_pairs = 0;  // pairs actually evaluated in the ascending phase
  const double fallback_min_secs;
  const double fallback_effort_frac;
  const double fallback_futile_secs;
  size_t fallback_dec0 = 0;
  double fallback_start = 0.0, fallback_budget = kHighsInf;
  int scan_phase = 1;
  size_t phase2_pos = 0;  // walks down to seq_ii in phase 2
  size_t seq_ii = 0;                 // sequential modes

  void traceEntry();
  void openCensus();
  void warmBaseLp();
  void initPassState();
  void runPropagationSweep();
  void redcostFixAtPassBase();
  void runPreSniff();
  bool descendingFallbackDue() const;
  void runDescendingFallback();
  void traceReport();
  void logCensusPass();
  bool pastDeadline();
  void logCensusSolve(HighsLpRelaxation* l, const char* kind,
                      HighsLpRelaxation::Status st, int64_t iters, double secs,
                      double z, bool proof);
  double futilityElapsed();
  double gateElapsed();
  bool lpGenuineOptimal(HighsLpRelaxation::Status st);
  double evalSide(const HighsDomainChange& force, bool lp_allowed = true);
  void resolveBaseIfDue(bool lp_allowed);
  double solveForcedSide(const HighsDomainChange& force);
  void updateCapoutPause(HighsLpRelaxation::Status st, double capout_e0);
  void backtrackForce(bool lp_allowed);
  void applyDecision(const HighsDomainChange& side);
  void drainPeerDecisions();
  void updateSideStall(bool refuted, bool did_lp, size_t& miss, bool& aborted,
                       IdleShadow& sh);
  void consumeRebaseVerdict(size_t& missA, bool& abortA, IdleShadow& shA,
                            size_t& missB, bool& abortB, IdleShadow& shB);
  bool futileAbort(bool report);
  bool tailAbort(bool report);
  int gateSlot();
  bool gatesStopLoop();
  void gateEnterLoop(int kind);
  void gateLeaveLoop();
  void openTailWindow();
  void recordSideA(double zA, bool doB);
  void recordSideB();
  void redcostFix(const std::vector<LpBasisStatus>& cst,
                  const std::vector<double>& cval,
                  const std::vector<double>& cdual,
                  const std::vector<LpBasisStatus>& rst,
                  const std::vector<double>& rval,
                  const std::vector<double>& rdual, double zstar);
  static double nonbasicMoveCost(const std::vector<LpBasisStatus>& cst,
                                 const std::vector<double>& cval,
                                 const std::vector<double>& cdual, HighsInt j,
                                 bool move_up, double target);
  void redcostFixFromLp();
  void harvestPairDecision(bool rA, bool rB, size_t v0);
  bool pickNextColumnPair(size_t& i);
  void scanColumnPairs();
  void scanRowPairs();
  // Leaves the loop's gate (gateLeaveLoop) when the loop returns.
  struct GateLoopScope {
    ProbePass& pass;
    ~GateLoopScope() { pass.gateLeaveLoop(); }
  };
  // A worker that leaves the pass is idle in every loop it has not reached.
  struct GatePassScope {
    ProbeShare* share;
    const int* inv;
    ~GatePassScope() {
      if (!share) return;
      for (int k = 0; k < 2; ++k)
        for (int sl = inv[k] + 1; sl < ProbeShare::kGateSlots; ++sl)
          share->gate_idle[k][sl].fetch_add(1, std::memory_order_acq_rel);
    }
  };
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_PROBE_PASS_H_
