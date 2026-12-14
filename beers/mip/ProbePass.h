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
#include <mutex>
#include <vector>

#include "beers/mip/DeferredSolution.h"
#include "lp_data/HConst.h"
#include "mip/HighsDomainChange.h"
#include "util/HighsInt.h"

class HighsDomain;
class HighsLpRelaxation;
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
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_PROBE_PASS_H_
