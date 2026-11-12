/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/HighsLpBackend.h
 * @brief The HiGHS adapter behind LpSolverInterface: forwards to Highs.
 *
 * This class and its .cpp are the only code of the interface that touches
 * Highs.  Stage 1 contract: every neutral call is a direct forward to the
 * Highs method the call sites use today, with no extra arithmetic, so
 * migrating a site through this class is bitwise neutral.  The per-method
 * forwarding table is in highs/bilevel/docs/lp_solver_interface.md.
 *
 * Neutral -> native conversions done here: LpReturn <-> HighsStatus,
 * LpSense <-> ObjSense, LpBasisStatus <-> HighsBasisStatus (same
 * numbering, asserted), LpModel <-> HighsLp (copied, or moved for the
 * rvalue load), and LpIndex <-> HighsInt.  LpIndex is 32-bit; in a
 * HIGHSINT64 build HighsInt is 64-bit and index arrays are converted
 * through scratch buffers, otherwise the types coincide and nothing is
 * copied.
 *
 * HiGHS-only set-up and the raw solver live on this class (its public
 * methods use HiGHS names and types freely).  Callers reach them by
 * checking LpSolverInterface::kind() and casting, through
 * HighsLpBackend::from().  Every such use outside set-up is tagged
 * `LPIFACE-HATCH(<site id>): <reason>` (design note, access rule).
 */
#ifndef LP_IFACE_HIGHS_LP_BACKEND_H_
#define LP_IFACE_HIGHS_LP_BACKEND_H_

#include <chrono>
#include <deque>
#include <atomic>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include "Highs.h"
#include "lp_iface/LpSolverInterface.h"
#include "lp_iface/PinNodeEngine.h"
#include "util/HVector.h"

class HighsNodeLpTrace;

// Which Highs entry point solve() calls.
//  kRun         Highs::run(), what the auxiliary LPs use (hgs_optimize, the
//               lambda-cleanup LP, the SD root probe and EF)
//  kOptimizeLp  Highs::optimizeLp(), the MIP layer's minimal LP solve; with
//               kLpHintNodeResolve, Highs::optimizeLpNodeResolve()
enum class HighsLpEntry { kRun = 0, kOptimizeLp };

struct HighsLpBackendConfig {
  HighsLpEntry entry = HighsLpEntry::kRun;
  // Passed with Highs::passOptions before anything else, if non-null.
  // Used by the constructor only; not kept.
  const HighsOptions* options = nullptr;
  // Highs::setProfiling target, if non-null.  Required for kOptimizeLp:
  // Highs::optimizeLp does not set one up itself (run() does), and
  // returnFromSolveLpSimplex dereferences it.  Give it here, through
  // setProfiling, or with Highs::initializeSingleThreadedProfiling on
  // highs(), exactly as a raw Highs needs it today.
  // kOptimizeLp also requires the calling thread to belong to a task
  // scheduler (the MIP's solve thread or one of its workers):
  // Highs::optimizeLp does not initialise one (run() does, in
  // initializeMultiThreading), and HEkk::chooseSimplexStrategyThreads
  // dereferences it.  On a bare thread, call
  // highs::parallel::initialize_scheduler() first.
  HighsProfiling* profiling = nullptr;
  // output_flag = false at construction (every internal LP today).
  bool silent = true;
  // `solver` value for LpMethod::kBarrier: kIpmString (HiGHS chooses),
  // kIpxString or kHipoString (HighsLpRelaxation picks from mip_ipm_solver).
  std::string barrier_solver = kIpmString;
};

class HighsLpBackend : public LpSolverInterface {
 public:
  explicit HighsLpBackend(
      const HighsLpBackendConfig& config = HighsLpBackendConfig());
  ~HighsLpBackend() override;

  // The concrete adapter behind `solver`, or nullptr if it is another
  // backend (checks kind()).
  static HighsLpBackend* from(LpSolverInterface* solver) {
    return solver != nullptr && solver->kind() == LpBackendKind::kHiGHS
               ? static_cast<HighsLpBackend*>(solver)
               : nullptr;
  }
  static const HighsLpBackend* from(const LpSolverInterface* solver) {
    return solver != nullptr && solver->kind() == LpBackendKind::kHiGHS
               ? static_cast<const HighsLpBackend*>(solver)
               : nullptr;
  }

  // ---- LpSolverInterface ---------------------------------------------------
  LpBackendKind kind() const override { return LpBackendKind::kHiGHS; }
  uint32_t capabilities() const override;
  std::unique_ptr<LpSolverInterface> clone() const override;
  LpReturn configure(const LpSettings& settings) override;
  double dualFeasibilityTolerance() const override {
    return highs_.getOptions().dual_feasibility_tolerance;
  }
  // Simplex (dual or primal) honours both; it is also what kDefault means
  // when `solver` is "simplex" or "choose" (HiGHS's LP path takes simplex
  // for "choose": solveLp's useIpm).  Barrier (IPX, HiPO) polls
  // kCallbackIpmInterrupt, so it honours the interrupt flag.  Its counted
  // work is the simplex clean-up after crossover (HEkk ticks; the interior
  // point and IPX's own crossover count none), which polls
  // kCallbackSimplexInterrupt: barrier honours the work limit, stopping
  // within that clean-up, whenever crossover can run (`crossover` kOn, or
  // kDefault with run_crossover "on" or "choose"); without crossover it
  // counts nothing and refuses.  The clean-up runs only in two cases:
  // (1) IPX/HiPO returns an unwelcome status (kUnknown, or
  // kUnboundedOrInfeasible without allow_unbounded_or_infeasible) and
  // run_crossover != "off" and !run_centring (HighsSolve.cpp, solveLp);
  // (2) after postsolve of a presolved LP that recovered a valid basis
  // (crossover ran): a simplex solve of the original LP from that basis,
  // often 0 iterations (Highs.cpp, "Solving the original LP from the
  // solution after postsolve").  Otherwise a barrier solve does no counted
  // work, and the limit never binds.  First order (PDLP) polls no callback and
  // counts no ticks: neither.  Any other `solver` value: neither.  Two
  // options override every method, explicit ones included: run_centring
  // (IPX for the analytic centre: the interrupt only) and icrash (ICrash
  // first: neither).
  //
  // Thread policy (applied at each solve, not restored): kSerial sets
  // threads = auxiliarySolveThreads() and parallel = off
  // (mip/HighsAuxiliarySolve.h).
  // kFixed sets threads = num_threads; Highs::run() then refuses the solve
  // (kError before any work) unless num_threads equals the size of the
  // scheduler the calling thread belongs to.  On a thread with no
  // scheduler, run() creates one of num_threads.
  bool honoursWorkLimit(LpMethod method,
                        LpToggle crossover = LpToggle::kDefault) const override;
  // Simplex only: barrier's interior point (and IPX's own crossover) count
  // no ticks, first order counts none at all.
  bool countsAllWork(LpMethod method,
                     LpToggle crossover = LpToggle::kDefault) const override;
  bool honoursInterrupt(LpMethod method) const override;

  LpReturn loadModel(const LpModel& model) override;
  LpReturn loadModel(LpModel&& model) override;
  LpIndex numCols() const override;
  LpIndex numRows() const override;
  LpSense objectiveSense() const override;
  double objectiveOffset() const override;
  LpReturn getColCosts(LpIndex from, LpIndex to, double* cost) const override;
  LpReturn getColBounds(LpIndex from, LpIndex to, double* lower,
                        double* upper) const override;
  LpReturn getRowBounds(LpIndex from, LpIndex to, double* lower,
                        double* upper) const override;
  LpReturn getColumn(LpIndex col, std::vector<LpIndex>& index,
                     std::vector<double>& value) const override;
  LpReturn getRow(LpIndex row, std::vector<LpIndex>& index,
                  std::vector<double>& value) const override;
  LpCount numNonzeros() const override;
  // The views are the arrays of Highs's incumbent HighsLp.  HiGHS may
  // change them itself during a solve (calledOptimizeModel's
  // infeasibleBoundsOk() fixes bounds that cross by less than the primal
  // feasibility tolerance); the views show that.
  const double* colCostData() const override;
  const double* colLowerData() const override;
  const double* colUpperData() const override;
  const double* rowLowerData() const override;
  const double* rowUpperData() const override;
  // The incumbent HighsLp's a_matrix_ arrays when it is column-wise (HiGHS
  // keeps it so: passModel and the edits preserve the format), else a
  // column-wise copy.  Converted copies when LpIndex and HighsInt differ.  Entry
  // order within a column: the load order, with rows added later appended
  // (deleteRows keeps the relative order).
  bool colwiseMatrixData(const LpIndex*& start, const LpIndex*& index,
                         const double*& value) const override;
  // fromHighsLp of the incumbent HighsLp (a row-wise matrix is converted).
  LpReturn getModel(LpModel& model) const override;

  LpReturn changeObjectiveSense(LpSense sense) override;
  LpReturn changeObjectiveOffset(double offset) override;
  LpReturn changeColCosts(LpIndex num, const LpIndex* cols,
                          const double* cost) override;
  LpReturn changeColCostsRange(LpIndex from, LpIndex to,
                               const double* cost) override;
  LpReturn changeColBounds(LpIndex num, const LpIndex* cols,
                           const double* lower, const double* upper) override;
  LpReturn changeColBoundsRange(LpIndex from, LpIndex to, const double* lower,
                                const double* upper) override;
  LpReturn changeRowBounds(LpIndex num, const LpIndex* rows,
                           const double* lower, const double* upper) override;
  LpReturn changeRowBoundsRange(LpIndex from, LpIndex to, const double* lower,
                                const double* upper) override;
  LpReturn changeCoefficient(LpIndex row, LpIndex col, double value) override;
  LpReturn addRows(LpIndex num, const double* lower, const double* upper,
                   LpIndex num_nz, const LpIndex* start, const LpIndex* index,
                   const double* value) override;
  LpReturn addCols(LpIndex num, const double* cost, const double* lower,
                   const double* upper, LpIndex num_nz, const LpIndex* start,
                   const LpIndex* index, const double* value) override;
  LpReturn deleteRowsRange(LpIndex from, LpIndex to) override;
  LpReturn deleteRowsMask(LpIndex* mask) override;
  LpReturn deleteColsRange(LpIndex from, LpIndex to) override;
  LpReturn deleteColsMask(LpIndex* mask) override;

  LpReturn getBasis(LpBasis& basis) const override;
  LpReturn setBasis(const LpBasis& basis) override;
  bool basisValid() const override;
  LpBasisStatus colBasisStatus(LpIndex col) const override;
  LpBasisStatus rowBasisStatus(LpIndex row) const override;
  LpReturn clearSolverState() override;
  // fillResult of the live model status and HighsInfo; kWarning (and
  // kNotSolved, scalars unknown) while the model status is kNotset --
  // nothing loaded, never solved, or invalidated -- and when
  // HighsInfo::valid is false.
  LpReturn currentSolveState(LpSolveResult& state) const override;

  bool primalValuesValid() const override;
  bool dualValuesValid() const override;
  const std::vector<double>& colValues() const override;
  const std::vector<double>& colDuals() const override;
  const std::vector<double>& rowValues() const override;
  const std::vector<double>& rowDuals() const override;
  double objectiveValue() const override;
  // Highs::solution_'s vectors: calledOptimizeModel may build a starting
  // basis from them (basisForSolution) when the basis is not valid.
  std::vector<double>& mutableColValues() override;
  std::vector<double>& mutableColDuals() override;
  void deferDualExport() override;

  LpReturn getFarkasRay(bool& has_ray, LpSparseVector& multipliers) override;
  bool hasFactorization() const override;
  const LpIndex* basicHeader() const override;
  LpReturn basisInverseRow(LpIndex position, LpSparseVector& row) override;
  // Highs::getBasisInverseRow (dense right-hand side, expected density 1)
  // where basisInverseRow() calls getBasisInverseRowSparse (the simplex's
  // row_ep density): the kernels differ, so the results can differ in the
  // last bits.
  LpReturn basisInverseRowDense(LpIndex position, double* row) override;
  LpReturn tableauRow(LpIndex position, LpSparseVector& row,
                      const LpSparseVector* binv_row = nullptr) override;
  // Highs::getReducedRow without an index list.
  LpReturn tableauRowDense(LpIndex position, double* row,
                           const double* binv_row = nullptr) override;
  LpReturn tableauColumn(LpIndex col, LpSparseVector& column) override;
  // Highs::setSolution with the column values only (basisForSolution then
  // crashes a basis from them at the next solve).
  LpReturn setPrimalStart(LpIndex num, const double* col_values) override;
  const double* dualEdgeWeights() const override;
  LpReturn saveIterate() override;
  LpReturn restoreIterate() override;
  void notifyExternalChange(uint32_t changes) override;
  // Hinted-route checkpoints (LpSolverInterface).  The specialised solver
  // is the node engine (pinlp, HBS_PIN_NODE_LP); its routes are the tree,
  // root and probe hints.  saveIterateForHints seeds the engine from the
  // last native Optimal solve when none is loaded (M11, the
  // complementarity probe's pass base; MIP-node workspace settings unless
  // `hints` carries kLpHintBilevelPairTree) and keeps it as the checkpoint.
  // leaveHintedRoute releases the live engine WITHOUT handing its basis to
  // HiGHS (R9 probe route guard): the next native solve continues from
  // HiGHS's own iterate (basis, factor, edge weights) as the native probe's
  // warm chain does; a sync would cost a refactor and fresh dual edge
  // weights (square47: +2.5 s on the first native solve).
  LpReturn saveIterateForHints(uint32_t hints) override;
  bool hintedIterateSaved() const override { return saved_pin_ != nullptr; }
  void leaveHintedRoute() override;
  void keepStart(LpStartTag& tag) override;
  void releaseStart(const LpStartTag& tag) override;
  void preferStart(const LpStartTag& tag) override;
  size_t retainedBytes() const override;

  // ---- HiGHS-only set-up (reached through from()) ------------------------
  // kLpInfiniteBound holds as long as the HiGHS option infinite_bound keeps
  // its default (1e20): HiGHS then stores every bound with |v| >= 1e20 as
  // +-kHighsInf.  The constructor and passHighsOptions() reset any other
  // value to 1e20 and report it as kWarning (constructionStatus() for the
  // constructor).  Setting it through highs() breaks the contract.
  HighsStatus constructionStatus() const { return construction_status_; }
  void setEntry(HighsLpEntry entry) { config_.entry = entry; }
  HighsLpEntry entry() const { return config_.entry; }
  // Highs::passOptions; for owners that derive the LP's options from a MIP's
  // (HighsLpRelaxation::applyRelaxationTuning stays with its owner).
  // kWarning if the options' infinite_bound had to be reset (see above).
  HighsStatus passHighsOptions(const HighsOptions& options);
  void setProfiling(HighsProfiling* profiling);
  // Highs::initializeSingleThreadedProfiling: a private profiling target
  // for an instance solved off the MIP's solve thread.
  void initializeSingleThreadedProfiling(HighsProfiling* profiling);
  // HiGHS-only tuning that has no neutral meaning (scaling, pricing, edge
  // weights, carries, intra-solve parallelism): Highs::setOptionValue,
  // for set-up.  infinite_bound is refused (kError, nothing set); see
  // above.  The const char* overload keeps a string literal from binding
  // to bool.
  HighsStatus setHighsOptionValue(const std::string& name, bool value);
  HighsStatus setHighsOptionValue(const std::string& name, HighsInt value);
  HighsStatus setHighsOptionValue(const std::string& name, double value);
  HighsStatus setHighsOptionValue(const std::string& name,
                                  const std::string& value);
  HighsStatus setHighsOptionValue(const std::string& name, const char* value);
  // The `solver` value LpMethod::kBarrier selects from now on.
  void setBarrierSolver(const std::string& solver) {
    config_.barrier_solver = solver;
  }
  // Whether this build accepts `solver` (kHipoString needs the HiPO extras
  // library) as a barrier solver.
  static bool barrierSolverAvailable(const std::string& solver);
  // The backend owns the Highs callback slot: it installs one callback for
  // kCallbackSimplexInterrupt and kCallbackIpmInterrupt that evaluates the
  // request's work stop (simplex only) and interrupt flag, then calls
  // `chain` (if set) with the original arguments.  With a chain both
  // interrupt points are active during every solve.  The root-LP race's
  // HiGHS lanes chain their IPM-phase clock here.
  void setCallbackChain(HighsCallbackFunctionType chain, void* chain_data);
  // Adaptive frozen-randvec guard (docs/node_lp_fast_lanes.md).  Freezing
  // the simplex tie-break vectors across warm node re-solves saves the
  // per-call regeneration but is not bit-identical; on some instances the
  // frozen sequence makes warm node re-solves degenerate (iteration count
  // up ~100x).  The owner reports the simplex iteration count of every warm
  // node re-solve here (a performance-only latch); once a window of samples
  // shows a high mean, freezing is latched OFF for the rest of this
  // instance's life (== the safe regenerate-every-call baseline).  A false
  // trip only costs regeneration; a missed blow-up costs ~13x, so the trip
  // is deliberately biased aggressive.  Samples are ignored while freezing
  // is already off on this solver: they would measure regenerated, not
  // frozen, vectors.  A clone starts with a fresh guard.
  void sampleNodeResolveIterations(HighsInt iterations);
  // HBS_NODE_LP_TRACE (docs/node_lp_trace.md): while `trace` is set, every
  // solve records its native Highs call -- the model, basis and per-solve
  // options in place just before it, the outcome and the HEkk timing scopes
  // -- into `trace`, as a tree record if `tree`.  The owner arms it around
  // the solves it wants recorded and disarms it with nullptr; the backend
  // does not own the trace.  A tuned-backend diagnostic: no other backend
  // has it.
  // Label of the PIN_NODE_LP report lines (HBS_PIN_NODE_LP_REPORT): the
  // owning MIP's sub-MIP level (0 = main MIP), -1 when not set.
  void setPinReportLevel(int level) { pin_report_level_ = level; }
  void setNodeLpTrace(HighsNodeLpTrace* trace, bool tree) {
    node_lp_trace_ = trace;
    node_lp_trace_tree_ = tree;
  }
  void disableFrozenRandvec() { highs_.disableFrozenRandvec(); }
  bool frozenRandvecLatchedOff() const {
    return highs_.frozenRandvecLatchedOff();
  }
  // Load a HighsLp directly (no LpModel copy), for owners that already hold
  // one.  Refuses a non-continuous integrality_ (kError, model untouched).
  // Annotation channels (bilevel_, ...) are forwarded unchanged.
  LpReturn loadHighsLp(const HighsLp& lp);
  LpReturn loadHighsLp(HighsLp&& lp);
  // Load a HighsLp into any backend: loadHighsLp on this adapter (no
  // LpModel copy; annotation channels forwarded), fromHighsLp + loadModel
  // on any other.  For owners whose model is a HighsLp (the MIP's own
  // models).  kError (instance untouched) for a non-continuous integrality_.
  static LpReturn loadHighsLpInto(LpSolverInterface& solver, const HighsLp& lp);
  static LpReturn loadHighsLpInto(LpSolverInterface& solver, HighsLp&& lp);

  // Route every index array through the conversion buffers even when
  // LpIndex and HighsInt coincide, so the HIGHSINT64 code paths run in a
  // default build.  For tests; one way only (a build whose types differ
  // always converts).
  void forceIndexConversionForTesting();

  // ---- Raw solver (migration and out-of-scope features only) -------------
  // Every use is tagged LPIFACE-HATCH(<site id>) and reports mutations with
  // notifyExternalChange().  Nobody may call setCallback on it.
  // Mutable access also discards independent checkpoints; const access
  // synchronizes native state while retaining those read-only checkpoints.
  Highs& highs();
  const Highs& highs() const;

  struct PinNodeStats {
    int64_t attempts = 0, accepted = 0, declined = 0, seeds = 0, pivots = 0;
    double prepare_seconds = 0, repair_seconds = 0, verify_seconds = 0;
    double synchronize_seconds = 0, fallback_seconds = 0, density = 0;
    int64_t cache_hits = 0, cache_misses = 0, state_copies = 0;
    int64_t seed_size_refusals = 0, seed_failures = 0;
    int64_t accepted_pivots[5] = {0,0,0,0,0};
    // Declines with no engine state loaded (the sparse route's no-state slot).
    int64_t declined_no_state = 0;
    double state_copy_seconds = 0;
    int64_t finite_iteration_attempts=0;
    int rows = 0, cols = 0;
    // Engine `sparse` (pinlp, milestone M3).
    int64_t sparse_loads=0;          // workspace builds (model load)
    int64_t sparse_seeds=0;          // eager seeds after a native optimum
    int64_t sparse_seed_failures=0;  // seed not Optimal / objective mismatch
    int64_t sparse_native_starts=0;  // cold start from the native basis (no pin)
    int64_t sparse_status[8]={0,0,0,0,0,0,0,0};  // by pinlp::PinStatus
    int64_t sparse_unreliable[16]={0};           // by pinlp::PinDecline
    int64_t sparse_cold=0, sparse_warm=0, sparse_full_diffs=0, sparse_zero_pivot=0;
    int64_t sparse_log_replays=0;    // restores served by the edit history (M4e)
    int64_t sparse_hit_self=0, sparse_hit_tag=0, sparse_hit_same=0, sparse_hit_hash=0;
    int64_t sparse_cold_restores=0;  // setBasis misses (pending cold start)
    // R88 parent start (pinParentStart): node solves off the edit log whose
    // start would leave a dual phase 1 and their wrong-signed unfixes;
    // queued-node starts switched to the parent / parent still held /
    // parents named (preferStart); peak kept entries.
    int64_t sparse_parent_triggers=0, sparse_parent_wrong=0;
    int64_t sparse_parent_requests=0, sparse_parent_held=0, sparse_parent_starts=0,
        sparse_kept_peak=0;
    // R96 (R91 S1/S8): kept states released because no node names them
    // any more (pruned in the queue, subtree closed) / evicted live by the
    // byte bound; cache entries evicted by the byte bound; honest bytes
    // retained by the cache and the kept states (every engine, checkpoint,
    // factor epoch and LP table once): last recount and peak, with the
    // epochs and tables of the peak.
    int64_t sparse_kept_dead=0, sparse_kept_evicted=0, sparse_cache_byte_evictions=0;
    int64_t sparse_kept_released=0;  // R97: kept states released for a start (releaseForStart)
    // R99: resident bytes (sleeping epochs at what they hold; the figures
    // above count them awake, as the bounds do): peak of all and of the
    // cache; epoch sleeps / wakes, the bytes the sleeps stopped holding and
    // their giga-cycles (HBS_PIN_TIMERS=1 only).
    size_t sparse_resident_peak=0, sparse_cache_resident_peak=0;
    int64_t sparse_epoch_sleeps=0, sparse_epoch_wakes=0;
    double sparse_sleep_released_mb=0, sparse_sleep_gcycles=0, sparse_wake_gcycles=0;
    size_t sparse_retained_bytes=0, sparse_retained_peak=0, sparse_cache_bytes_peak=0,
        sparse_kept_bytes_peak=0;
    int64_t sparse_retained_epochs=0, sparse_retained_tables=0;
    int64_t sparse_mem_recounts=0;  // honest tallies (cache, kept, union)
    double sparse_mem_seconds=0;    // ... their wall time
    int64_t sparse_decline_native[12]={0};  // native LpStatus after a decline
    int64_t sparse_derives=0;        // live engines derived (copy before mutate)
    int64_t sparse_iterations=0, sparse_declined_iterations=0;
    int64_t sparse_edits=0;          // logged bound edits handed to warm solves
    double sparse_warm_seconds=0, sparse_cold_seconds=0, sparse_decline_seconds=0;
    double sparse_derive_seconds=0, sparse_seed_seconds=0, sparse_load_seconds=0;
    // Workspace totals, accumulated when a workspace is dropped.
    int64_t sparse_snapshots=0, sparse_activations=0, sparse_activation_failures=0;
    double sparse_snapshot_seconds=0, sparse_activation_seconds=0, sparse_snapshot_mb=0;
    int64_t sparse_shared_snapshots=0; double sparse_shared_mb=0;
    double sparse_ticks=0;           // synthetic ticks charged for engine solves
    // Decline path (engine Unreliable -> native): native sync, native solve,
    // and the next engine solve after it (derive/activation included).
    double sparse_decline_sync_seconds=0, sparse_decline_native_seconds=0;
    int64_t sparse_decline_native_iterations=0;
    int64_t sparse_post_decline=0, sparse_post_decline_cold=0, sparse_post_decline_refactors=0;
    double sparse_post_decline_seconds=0;
    // R94: native LpStatus of the solves declined as unproven_infeasible
    // (ray failing the tolP-relaxed Farkas test), tree / probe route.
    int64_t sparse_unproven_native[12]={0};
    int64_t sparse_unproven_probe=0;
    int64_t sparse_refactors=0, sparse_bound_flips=0, sparse_shifts=0;
    int64_t sparse_primal_cleanups=0, sparse_stalls=0, sparse_accuracy=0, sparse_weight_seeds=0;
    int64_t sparse_rejected_rows=0;
    int64_t sparse_boxed_scans=0, sparse_boxed_hits=0, sparse_boxed_flips=0;
    double sparse_boxed_cycles=0;
    double sparse_cycles[10]={0};
    int64_t sparse_refactor_reasons[12]={0};  // R7: by pinlp::RefactorReason
    int64_t sparse_solve_end_refactors=0;
    double sparse_extra_cycles[20]={0};
    double sparse_pass_cycles[12]={0};
    double sparse_rprof_cycles[4]={0}; int64_t sparse_rprof_calls=0;
    double sparse_minor[10]={0};  // builds, dim, input, fill, singletons, markowitz, dense, denseBuilds, denseArea, schur
    // M8: the structural epochs that drop a loaded engine workspace (the next
    // tree solve reloads and reseeds): rows added (cuts), rows deleted
    // (aging), and all drops (column add, coefficient, raw access...).
    int64_t drops_all=0, drops_row_add=0, drops_row_delete=0;
    // M9 (HBS_PIN_ROW_EVENTS, default on): row adds / deletes applied to the
    // loaded workspace in place instead of a drop: batches and rows, and
    // events that still dropped (engine refusal, active-row exchange failure).
    int64_t row_append_batches=0, rows_appended=0, row_delete_batches=0, rows_deleted=0;
    int64_t row_event_drops=0;
    // ... engine side (DualSimplex counters): active deletes (exchanges),
    // refactors because a block slack had to leave, checkpoint activations
    // across row sets, rows they appended / dropped / exchanged.
    int64_t row_active_deletes=0, row_block_refactors=0, row_reconciles=0;
    int64_t row_reconcile_appends=0, row_reconcile_drops=0, row_reconcile_active=0;
    // ... factor translation (BasisFactor::LayoutStats): translated FTRANs,
    // BTRANs, block-row entries visited, layouts computed.
    int64_t row_layout_columns=0, row_layout_rows=0, row_layout_block_entries=0, row_layout_builds=0;
    int64_t row_compaction_refactors=0;
    // M8b: solves marked kLpHintStrongTrial [0] / kLpHintHeurDive [1]
    // (native): count, simplex iterations, wall.
    int64_t aux_solves[2]={0,0}, aux_iterations[2]={0,0};
    double aux_seconds[2]={0,0};
    // M10 diagnostic: basis-inverse / tableau exports (basisInverseRow,
    // tableauRow, tableauColumn, sparse forms) answered by the engine [0] or
    // natively [1]: calls and wall.
    int64_t export_calls[2]={0,0}; double export_seconds[2]={0,0};
    // M11 (HBS_PIN_PROBE_ROUTE): solves marked kLpHintComplProbe: all,
    // engine-shaped, accepted, declined; engine pivots of the accepted ones;
    // native starts among them; wall of the accepted ones and of the native
    // ones (declined or not shaped: the whole call); accepted solves by
    // engine status (0 optimal, 1 cutoff, 2 infeasible, 3 iteration / time
    // limit, 4 other).
    int64_t probe_solves=0, probe_shaped=0, probe_accepted=0, probe_declined=0;
    int64_t probe_iterations=0, probe_native_starts=0;
    double probe_engine_seconds=0, probe_native_seconds=0;
    int64_t probe_status[5]={0,0,0,0,0};
  };
  const PinNodeStats& pinNodeStats() const { return pin_stats_; }
  // Engine `sparse`: snapshots that shared their base checkpoint so far
  // (dropped workspaces and the current one).
  int64_t sparseSharedSnapshots() const {
    return pin_stats_.sparse_shared_snapshots + (pin_ws_ ? pin_ws_->sharedSnapshots : 0);
  }
  // Explicit testing / embedding override; environment HBS_PIN_NODE_LP
  // selects the same optional warm kernel, default off.
  void enablePinNodeLp(bool on) { dropPinState(); pin_enabled_ = on; if (!on) clean_enabled_ = false; }

  // ---- Cleanup lane (M6b, HBS_PIN_CLEANUP) ---------------------------------
  // Solves carrying kLpHintBilevelCleanup (the lambda-cleanup auxiliary LP)
  // are answered by a second resident pinlp instance (a DualSimplex of its
  // own, loaded lazily from the incumbent LP) when HBS_PIN_NODE_LP=1 and
  // HBS_PIN_CLEANUP=1: warm solves apply the column-bound, row-side and
  // cost edits since the previous lane solve (PinEdits, costs included) and
  // run kAuto (primal phase 2 after cost-only edits, else dual); cold
  // requests, the first solve and every solve after a fallback start from
  // a basis (slack for kCold, else the native one) with the full bounds and
  // costs.  Contract: Optimal (verified), Infeasible only with a Farkas ray
  // verified with every bound relaxed by tolP (as on the node lane), Unbounded only
  // verified; Unreliable / NotSolved fall back to ONE native solve warm
  // from the engine's basis.  No entry perturbation.  The native model is
  // always kept current (the fallback), its solution is not.  Work
  // deadlines are honoured through a deterministic iteration cap derived
  // from the engine's charged work per iteration (pin_effort_).
  struct PinCleanupStats {
    int64_t solves = 0;        // lane-shaped requests
    int64_t warm = 0, cold = 0;
    int64_t answered = 0;      // returned the engine's result
    int64_t status[8] = {0, 0, 0, 0, 0, 0, 0, 0};  // by pinlp::PinStatus
    int64_t unreliable[16] = {0};                  // by pinlp::PinDecline
    int64_t fallbacks = 0;     // native solves after Unreliable / NotSolved
    int64_t fallback_status[12] = {0};             // by LpStatus
    int64_t not_shaped = 0;    // hinted requests the lane refused (shape)
    int64_t full_edits = 0;    // warm solves with a full bound/cost diff
    int64_t edits_col = 0, edits_row = 0, edits_cost = 0;
    int64_t iterations = 0, primal_iterations = 0;
    double seconds = 0, fallback_seconds = 0, ticks = 0;
    // R6 lane cap: solves stopped by the lane's own iteration cap (then
    // re-solved natively) and clamped requests left to the native solver.
    int64_t cap_declines = 0, cap_iterations = 0, clamp_native = 0;
    // R21: cold solves that start from the slack basis (no native basis to
    // seed them), their iterations and seconds.
    int64_t cold_slack = 0, cold_slack_iterations = 0;
    double cold_slack_seconds = 0;
    // R39: cold primal starts (request method primal after setBasis), their
    // iterations, and those whose installed vertex was primal infeasible.
    int64_t primal_starts = 0, primal_start_iterations = 0, primal_start_infeasible = 0;
    // R23: the lane engines' rdtsc kernel counters (HBS_PIN_TIMERS=1),
    // accumulated over every lane engine of this backend: dual kernels
    // (DualSimplex::Counters::cycles), primal phase 2 (primalCycles) and the
    // out-of-kernel blocks (extraCycles); printed as PIN_CLEANUP_KERNEL.
    double cycles[10] = {}, primal_cycles[7] = {}, extra_cycles[20] = {};
    int64_t refactors = 0;
  };
  const PinCleanupStats& pinCleanupStats() const { return clean_stats_; }
  // The lane's engine (nullptr before its first solve); counters only.
  const pinlp::DualSimplex* pinCleanupEngine() const { return clean_ds_.get(); }
  // Testing / replay override of the environment switch.
  void enablePinCleanup(bool on) { dropCleanLane(); clean_enabled_ = on; }
  bool pinCleanupEnabled() const { return clean_enabled_; }

  // ---- Conversions ---------------------------------------------------------
  // HighsLp -> LpModel (column-wise copy).  kError for a non-continuous
  // integrality_; names and annotation channels are not carried.
  static LpReturn fromHighsLp(const HighsLp& from, LpModel& to);
  static void toHighsLp(const LpModel& from, HighsLp& to);
  static void toHighsLp(LpModel&& from, HighsLp& to);
  static void toHighsBasis(const LpBasis& from, HighsBasis& to);
  static void fromHighsBasis(const HighsBasis& from, LpBasis& to);
  // Status table of the design note; kInterrupt maps to kInterrupted (the
  // backend itself tells kWorkLimit apart).
  static LpStatus statusFromHighs(HighsModelStatus status);
  static LpReturn returnFromHighs(HighsStatus status);

 protected:
  LpReturn solveNative(const LpSolveRequest& request, double native_work_stop,
                       LpSolveResult& result) override;
  // Native effort: HEkk's cumulative synthetic tick count; one LP work unit
  // is one tick exactly.
  double nativeEffort() const override {
    return highs_.cumulativeSyntheticTick() + pin_effort_;
  }
  double nativeEffortPerUnit() const override { return 1.0; }

 private:
  // Apply the request's per-solve overrides, remembering the values they
  // replace; restore them afterwards.
  struct SavedOptions {
    double time_limit;
    double objective_bound;
    HighsInt simplex_iteration_limit;
    HighsInt ipm_iteration_limit;
    HighsInt simplex_strategy;
    std::string solver;
    std::string presolve;
    std::string run_crossover;
    bool time_limit_set = false, objective_bound_set = false,
         simplex_iteration_limit_set = false, ipm_iteration_limit_set = false,
         simplex_strategy_set = false, solver_set = false,
         presolve_set = false, run_crossover_set = false;
  };
  LpReturn applyRequest(const LpSolveRequest& request, SavedOptions& saved);
  void restoreRequest(const SavedOptions& saved);
  void armCallback(const LpSolveRequest& request, double native_work_stop);
  void disarmCallback();
  void fillResult(HighsStatus call_status, LpSolveResult& result) const;
  // The method a request runs: request.method, or the one `solver` selects.
  LpMethod effectiveMethod(LpMethod method) const;
  // Crossed-bound tracker (num_crossed_): crossed entries among a set or a
  // range of columns (cols) or rows, and a full recount.
  HighsInt crossedAmong(bool cols, LpIndex num, const LpIndex* set) const;
  HighsInt crossedInRange(bool cols, LpIndex from, LpIndex to) const;
  void recountCrossed();
  // Reset infinite_bound to kLpInfiniteBound; kWarning if it differed.
  HighsStatus enforceInfiniteBound();
  // LpIndex array as HighsInt array: the array itself when the types
  // coincide, otherwise a converted copy in `buffer`.
  const HighsInt* highsIndex(const LpIndex* data, LpIndex num,
                             std::vector<HighsInt>& buffer) const;

  // See saveIterateForHints: with no engine loaded, seed the sparse engine
  // from the last native Optimal solve (a zero-edit engine solve from the
  // native basis, kept only on the same objective); true when an engine
  // holds the current state afterwards.
  bool seedProbeEngine(bool mip_workspace);
  void abandonPin();
  // abandonPin, saved and cached states dropped, sparse workspace dropped
  // (structural, cost, option or raw changes: spec C7).
  void dropPinState();
  // dropPinState without the cleanup lane (cost edits keep it: they are
  // part of its edit log).
  void dropNodePinState();
  void accumulatePinWorkspace();
  // Cleanup lane (see enablePinCleanup).
  void dropCleanLane();
  void noteCleanEdits(int kind, LpIndex num, const LpIndex* set);
  void noteCleanEditRange(int kind, LpIndex from, LpIndex to);
  void clearCleanEditLog();
  bool cleanLaneShaped(const LpSolveRequest& request, LpCount iteration_limit) const;
  // true: `result` is the engine's answer.  false: solve natively (the
  // native basis is then the engine's, when it has one).
  bool solveCleanLane(const LpSolveRequest& request, double native_work_stop,
                      LpCount iteration_limit, LpSolveResult& result);
  void reportCleanLane() const;
  void markCleanRestore(int kind, LpIndex i);
  std::unique_ptr<pinlp::DualSimplex> clean_ds_;
  double clean_cap_mult_ = 3;              // HBS_PIN_CLEANUP_CAP (0 = off)
  double clean_cap_min_ = 1000;            // HBS_PIN_CLEANUP_CAP_MIN
  // R64: the floor for warm lambda-cleanup solves (cold starts and the face
  // LP keep clean_cap_min_); see solveCleanLane.
  double clean_cap_min_warm_ = 5000;
  double clean_it_ewma_ = 0;               // iterations of Optimal lane solves
  bool clean_enabled_ = false, clean_current_ = false, clean_refused_ = false;
  bool clean_need_cold_ = true;
  bool clean_overflow_ = false;
  std::vector<LpIndex> clean_dirty_[3];    // columns, rows, costs
  std::vector<uint8_t> clean_mark_[3];
  pinlp::PinEdits clean_edits_;
  std::vector<double> clean_x_;
  LpSolveResult clean_result_;
  double clean_work_seen_ = 0;
  mutable PinCleanupStats clean_stats_;
  void accumulateCleanKernel() const;
  // The sparse workspace (built from the incumbent LP on first use); false
  // if the model is refused.
  bool sparseWorkspace();
  // Sparse lane of solveNative: true if the engine answered `result`.
  bool solveSparsePin(const LpSolveRequest& request, LpCount iteration_limit,
                      std::chrono::steady_clock::time_point whole_start,
                      LpSolveResult& result, LpCount& attempted);
  bool pin_unproven_decline_ = false;  // last sparse attempt: unproven_infeasible
  bool solveSparsePinOnce(const LpSolveRequest& request, LpCount iteration_limit,
                          std::chrono::steady_clock::time_point whole_start,
                          LpSolveResult& result, LpCount& attempted);
  // Seed from the native optimum just computed (eager, so getBasis tags it).
  void seedSparse(const LpSolveResult& native, double seconds,
                  const std::atomic<bool>* interrupt);
  void fillSparseResult(const pinlp::PinResult& res, LpSolveResult& result) const;
  // Edit log (spec C1): bound edits since the last solve.
  void notePinEdits(bool cols, LpIndex num, const LpIndex* set);
  void notePinEditRange(bool cols, LpIndex from, LpIndex to);
  // keepHistory (after engine solves): the closing epoch's edit set joins
  // the workspace's edit history (M4e); otherwise the history restarts.
  void clearPinEditLog(bool keepHistory = false);
  void buildPinEdits(bool incremental);
  // Edits since an older epoch from the edit history (M4e); false: not
  // covered (the caller builds a full diff).
  bool buildPinEditsSince(uint64_t epoch);
  void invalidatePinResult() { pin_current_ = false; }
  void synchronizePinForRawAccess();
  void makePinUnique();
  // R88: before a node solve that does not continue the edit log, start
  // from the parent state the search named for the node (preferStart) when
  // the current start would leave a dual phase 1 (see pin_node_lp.md,
  // "Parent start").
  void pinParentStart();
  void rememberPin() const;
  // Checkpoint cache (spec C1, policy M4d).  pin_cache_ is in LRU order
  // (front = least recently used).  Tiers: 0 recent (LRU, kPinCacheRecent
  // entries); 1 frequent: a checkpoint the tree requested twice,
  // kPinCacheFrequent entries; 2 root: the first checkpoint of a workspace
  // generation, kPinCacheRoot entries; 3 plunge: the first record after a
  // far restore (a cold start, or a hit on a checkpoint more than
  // kPinCacheFar records old), kPinCachePlunge entries.  An over-full
  // protected tier demotes its least recent entry to tier 0.
  // Measured (M4d, HBS_PIN_CACHE_LOG): DFS backtracks re-request at LRU
  // distance <= 128 (mostly <= 32); every evicted miss was a plunge start
  // (the nodestack bottom openNodesToQueue reinstalls) re-requested after a
  // 130-250-record dive: OR5x500 the root 240 times, OR30 475 misses of 78
  // plunge starts.  The tree's LpBasis lifetimes are not observable here
  // (plain struct), so these tiers stand in for "basis still held".
  // All classes share the byte bound, evicting recent, frequent, plunge,
  // then root entries.
  struct PinCheckpoint {
    uint64_t hash; std::shared_ptr<PinNodeEngine> state;
    uint64_t serial;  // sparse engine serial (0: other engines)
    uint8_t tier; int32_t hits;
    int64_t record;   // insertion count when stored (age = records since)
  };
  static const size_t kPinCacheRecent = 128, kPinCacheFrequent = 16, kPinCacheRoot = 2;
  static const size_t kPinCachePlunge = 4;
  static const int64_t kPinCacheFar = 64;  // restore of a checkpoint this many records old
  mutable int64_t pin_records_ = 0;        // insertions so far
  mutable bool pin_plunge_next_ = false;   // the next record starts a plunge
  // R7 diagnostic (HBS_PIN_START_LOG): last setBasis lookup outcome (0 none,
  // 1 self, 2 tag, 3 same, 4 hash, 5 miss) and the checkpoint's age.
  mutable int pin_last_lookup_ = 0;
  mutable int64_t pin_last_lookup_age_ = -1;
  // Byte bound (M4f): max(kPinCacheBytes, min(kPinCacheMaxBytes,
  // kPinCacheScale x the largest entry's bytes)); HBS_PIN_CACHE_MB fixes it.
  // R96 (R91 S1): the bound applies to the honest bytes of the entries
  // (pinlp::PinMemoryTally: each checkpoint, factor epoch and LP table
  // once), recounted every kPinMemRecount records (amortized: the count
  // bound alone acts between recounts).
  static const size_t kPinCacheBytes = size_t(64) << 20;
  static const size_t kPinCacheMaxBytes = size_t(1) << 30;
  static const size_t kPinCacheScale = 256;
  size_t pin_cache_bytes_fixed_ = 0;
  size_t pinCacheByteLimit(size_t largest) const;
  void pinCacheInsert(uint64_t hash) const;   // pin_ as the most recent entry
  void pinCacheHit(size_t i) const;            // entry i served a request
  void pinCacheTrim() const;
  // R96 memory check (pinMemCheck): one honest tally (pinRecount) of the
  // cache entries, then of the kept states beyond them, then of the live
  // states and the workspace pool, every max(kPinMemRecount, entries / 4)
  // records + keeps (O(1) amortized: a pass per record halved cap6000's
  // node rate at 3600 kept states); the count bounds act alone between
  // checks, so the byte bounds may be exceeded by the entries added since.
  static const int64_t kPinMemRecount = 64;
  mutable int64_t pin_mem_next_ = 0, pin_keeps_ = 0;
  mutable pinlp::PinMemoryTally pin_tally_;
  mutable std::atomic<size_t> pin_retained_published_{0};
  void pinRecount(size_t& cache_bytes, size_t& kept_bytes, size_t& largest) const;
  void pinMemCheck(bool force) const;
  bool pinEvictOldestKept() const;
  size_t pinReleaseKept() const;
  // R97: the last recount's split of the kept bytes into released states
  // (count and bytes) and the rest, and the stamp below which every kept
  // order record was released or gone (pinReleaseKept's scan start).
  mutable size_t pin_kept_lean_bytes_ = 0, pin_kept_lean_count_ = 0, pin_kept_heavy_count_ = 0;
  mutable uint64_t pin_kept_release_stamp_ = 0;
  void pinSweepKept() const;
  void pinTrimKept() const;
  // R85/R88: kept states (keepStart / releaseStart / preferStart).  A node the
  // search sets aside is taken up hundreds to thousands of cache records
  // later (OR10x500-0.50_8: ~1200), long after the cache dropped its
  // parent's checkpoint.  Kept states sit outside pin_cache_ (whose scans
  // stay short), keyed by serial with the count of nodes that named them;
  // at most kPinKeptBytes / PinEngine::startBytes() of them and at most
  // kPinKeptBytes of honest bytes (R96).  Over the byte bound the oldest
  // keeps first release their factor epochs and export buffers (R97,
  // pinReleaseKept), then the oldest keep is evicted.
  // R96 (R91 S8): keepStart sets the tag's holder; an entry whose holders
  // are all gone (no open node or stack node names it: pruned in the queue,
  // subtree closed, taken up by another worker) is released at the next
  // sweep, before any live entry is evicted.
  struct PinKept {
    std::shared_ptr<PinNodeEngine> state; int32_t keeps; uint64_t stamp;
    std::vector<std::weak_ptr<void>> holders;
  };
  bool pinKeptDead(const PinKept& k) const;
  // 256 MB while the count was the only bound (R88: ~230 parents held on
  // h80x6320d, campaign 19e130bd7 accepted at 1.36 GB RSS).  The honest
  // byte bound at 256 MB held ~194 and cut the parent starts to a third
  // (h80x gap 0.650 -> 0.671, 5 of 5 seeds); 512 MB honest holds about
  // what the accepted campaign held (parent starts 1410 vs 1308, RSS 1.41
  // vs 1.36 GB, gap 0.662).  R96, docs/measured_negatives.md.
  static const size_t kPinKeptBytes = size_t(512) << 20;
  mutable std::unordered_map<uint64_t, PinKept> pin_kept_;
  mutable std::deque<std::pair<uint64_t, uint64_t>> pin_kept_order_;  // (serial, stamp), oldest first
  mutable uint64_t pin_kept_generation_ = 0, pin_kept_stamp_ = 0;
  bool pinStartSerial(const LpStartTag& tag, uint64_t& serial) const;
  // The parent state the next pair-tree node solve may start from
  // (preferStart, pinParentStart).
  mutable uint64_t pin_parent_serial_ = 0;
  void pinSwitchStart(const std::shared_ptr<PinNodeEngine>& state, uint64_t serial);
  void clearPinKept() const;
  mutable uint64_t pin_cache_generation_ = 0;  // generation of the last root entry
  size_t pin_cache_recent_ = kPinCacheRecent;  // HBS_PIN_CACHE_ENTRIES
  // Checkpoint-cache trace (env HBS_PIN_CACHE_LOG=1 summary, =2 per miss).
  // Ages are in cache records (insertions); the LRU stack distance of a
  // tagged lookup (distinct entries touched since this serial was last
  // touched) gives the hit rate of any pure LRU size.
  struct PinCacheTrace {
    int level = 0;
    int64_t records = 0, get_basis = 0, touches = 0;
    int64_t lookups = 0, untagged = 0, stale_generation = 0;
    int64_t miss_evicted = 0, miss_never = 0, miss_cleared = 0;
    int64_t evictions = 0, evictions_by_bytes = 0, clears = 0;
    int64_t hit_age[8] = {0}, miss_age[8] = {0}, distance[9] = {0};
    double record_bytes = 0; size_t max_record_bytes = 0, peak_cache_bytes = 0;
    size_t max_entries = 0;  // cache size
    struct Info { int64_t stored = -1, evicted = -1, touch = -1; int32_t requests = 0, misses = 0; };
    std::unordered_map<uint64_t, Info> info;
    std::vector<int32_t> fenwick;  // marks the last touch of each serial
    static int bucket(int64_t age);
    void mark(int64_t t, int delta);
    int64_t after(int64_t t) const;  // marked touches > t
    void touch(uint64_t serial);
  };
  mutable PinCacheTrace pin_trace_;
  void tracePinLookup(bool tagged, uint64_t serial, int outcome) const;
  void tracePinEvict(const PinCheckpoint& entry, bool by_bytes, int cls) const;
  void reportPinTrace() const;
  // HBS_PIN_DERIVE_CHECK=1|2 (R3 diagnostic): the full state handed out with
  // each tag (getBasis), compared with the state a restore installs, and
  // the engine iterations split by start kind.  Bookkeeping only.
  struct PinDeriveCheck;
  std::shared_ptr<PinDeriveCheck> pin_check_;
  void pinCheckHandout() const;
  void pinCheckRestore(int kind) const;
  void reportPinCheck() const;
  std::shared_ptr<PinNodeEngine> pin_;
  std::shared_ptr<PinNodeEngine> saved_pin_;
  mutable std::vector<PinCheckpoint> pin_cache_;
  bool pin_enabled_ = false, pin_current_ = false, pin_seen_node_ = false;
  int pin_report_level_ = -1;
  // Counts a structural drop of a loaded engine workspace (M8 report).
  // M9 row events on the engine (see PinNodeStats::row_append_batches).
  bool pinRowEventReady() const;
  void pinPrepareRowEvent();
  bool pinAppendRows(LpIndex num, const double* lower, const double* upper, LpIndex num_nz,
                     const LpIndex* start, const LpIndex* index, const double* value);
  bool pinDeleteRows(const std::vector<uint8_t>& del);
  std::vector<uint8_t> pin_row_del_;
  void notePinStructuralDrop(int64_t PinNodeStats::*counter) {
    if (pin_ws_) ++(pin_stats_.*counter);
  }
  double pin_effort_ = 0;
  // Engine `sparse`: deterministic effort charged for its solves, in native
  // synthetic ticks.  Without it the deterministic work clock (synthetic
  // ticks: heuristic warm-up and pools, tick budgets) would stand still
  // while the engine serves the tree.  M4: (iterations + 1) times the
  // native ticks per simplex iteration observed on this backend; that rate
  // comes from the root and decline solves and under-charged tree work up
  // to 35x (neos-1337307).  M4f: the engine's own solve work, below.
  double native_tick_sum_ = 0, native_iteration_sum_ = 0;
  // M4f: ticks = kPinTicksPerWorkUnit x the engine's iteration solve work
  // (BasisFactor::iterationWork) since the last charge.
  static constexpr double kPinTicksPerWorkUnit = 1.0;
  double pin_tick_cap_min_iters_ = 2000;  // HBS_PIN_TICKS_CAP_MIN_ITERS: native sample needed to cap
  double pin_tick_cap_ = 1.5;  // HBS_PIN_TICKS_CAP: x native ticks/iteration, 0 = off
  double pin_tick_floor_ = 0.7;  // HBS_PIN_TICKS_FLOOR: x native ticks/iteration, 0 = off
  double pin_charge_native_ = 0, pin_charge_uncapped_ = 0;  // diagnostics
  double pin_work_seen_ = 0;
  bool pin_post_decline_ = false;  // the last pair-tree solve was a decline
  void chargeSparseEffort(LpCount iterations);
  LpCount native_pin_iterations_ = 0;
  LpSolveResult pin_result_;
  mutable PinNodeStats pin_stats_;
  // Engine `sparse`: the resident workspace and the edit log.
  std::shared_ptr<pinlp::PinWorkspace> pin_ws_;
  bool pin_ws_refused_ = false;
  // R5: this backend's engine solves are root or probe re-solves without
  // the pair-tree hint (a model with integer columns or without pairs);
  // their workspace runs without the entry cost perturbation (see
  // sparseWorkspace).
  bool pin_mip_lp_ = false;
  std::vector<LpIndex> pin_dirty_[2];      // [0] columns, [1] rows
  std::vector<uint8_t> pin_dirty_mark_[2];
  bool pin_log_overflow_ = false;
  uint64_t pin_log_epoch_ = 1;
  std::vector<LpIndex> pin_since_[2];  // buildPinEditsSince scratch
  pinlp::PinEdits pin_edits_;

  Highs highs_;
  HighsLpBackendConfig config_;
  LpSettings settings_;
  HighsStatus construction_status_ = HighsStatus::kOk;

  // Callback state (read by the installed callback during a solve).
  HighsCallbackFunctionType chain_;
  void* chain_data_ = nullptr;
  bool callback_installed_ = false;
  bool callback_started_ = false;
  double work_stop_ = kLpInf;
  const std::atomic<bool>* interrupt_ = nullptr;
  bool work_stop_fired_ = false;
  bool interrupt_fired_ = false;

  // Columns and rows with lower > upper.  While nonzero, a
  // kLpHintNodeResolve solve takes optimizeLp instead of the fast lane,
  // which skips the crossed-bound check (contract: crossed bounds).
  HighsInt num_crossed_ = 0;

  // setNodeLpTrace: the armed capture, if any.
  HighsNodeLpTrace* node_lp_trace_ = nullptr;
  bool node_lp_trace_tree_ = false;

  // Frozen-randvec guard state (sampleNodeResolveIterations).
  static const HighsInt kFreezeGuardWindow = 32;
  static const HighsInt kFreezeGuardMinSamples = 16;
  static const HighsInt kFreezeGuardIterMean = 24;
  bool freeze_guard_latched_ = false;
  HighsInt freeze_guard_iters_[kFreezeGuardWindow] = {0};
  HighsInt freeze_guard_pos_ = 0;
  HighsInt freeze_guard_count_ = 0;
  int64_t freeze_guard_sum_ = 0;

  // setBasis's HighsBasis (every field toHighsBasis writes is overwritten).
  HighsBasis basis_scratch_;
  // Scratch for sparse tableau/ray queries (HiGHS fills HVector).
  HVector scratch_;
  // Convert index arrays (LpIndex != HighsInt, or forceIndexConversionForTesting()).
  bool convert_index_;
  // Index conversion scratch (used only when convert_index_).
  std::vector<HighsInt> index_scratch_;
  std::vector<HighsInt> index_scratch2_;
  mutable std::vector<LpIndex> header_scratch_;
  mutable std::vector<LpIndex> matrix_start_scratch_;
  mutable std::vector<LpIndex> matrix_index_scratch_;
  mutable std::vector<double> matrix_value_scratch_;
};

// ---- Selection from HiGHS options ------------------------------------------
// The backend the HiGHS option `lp_backend` selects.  The option is
// validated when set (optionLpBackendOk: a known name, compiled into this
// build), so this never falls back; an unparsable value (impossible through
// the option setters) is defaultLpBackend().  Every LP the solver builds on
// the interface takes its backend from the options of the model it serves,
// so the choice is per solver instance, not process-wide.
LpBackendKind lpBackendFromOptions(const HighsOptions& options);

#endif  // LP_IFACE_HIGHS_LP_BACKEND_H_
