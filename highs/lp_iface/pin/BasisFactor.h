// Basis factorization of pinlp: structural minor LU + analytic logicals +
// product-form etas, with checkpoint marks (spec sections 2, 5, Addenda A/B).
// Available under the MIT License; see LICENSE.
//
// Basis header head[r], r = 0..m-1: variable j < n is structural, n + i is
// the logical of row i (column -e_i, value = row activity).  A refactor
// freezes head0 = head in a new FactorEpoch and splits rows into R1 (logical
// nonbasic, factored with the structural basics S as the k x k minor A11)
// and R2 (logical basic).  FTRAN: A11 x_S = b1, x_L = A21 x_S - b2; BTRAN:
// y2 = -c_L, A11^T y1 = c_S + A21^T c_L.  A21 is read from the immutable
// CSC/CSR through per-row tags, never copied.  Then the eta file
// (EtaFile.h) carries the updates of the epoch.
//
// Deferred rows (Addendum B): at refactor, an R2 row whose current bounds are
// both infinite is tagged deferred (row tags: minor / slack / deferred, one
// int8 per row).  FTRAN results omit deferred positions (their components
// are never read: they cannot be pivots and BTRAN rhs vectors are zero
// there), so every non-deferred component stays exact.  The deferred set is
// frozen per epoch; a deferred row gaining a finite bound must be reported
// with flagDeferredActivation(), which requests a refactor.  Without row
// bounds at refactor the deferred set is empty.
//
// Marks (Addendum A / 5.2): mark() = (epoch, t, serial of slot t).
// restore(mark) truncates the eta file of the mark's epoch to t when the
// serial still matches, making that epoch current if it is an older one
// kept alive by the mark (pointer swap).  Old epochs are recycled only when
// nothing but this object references them.
//
// Choices left open by the spec (simplest option kept):
//  - A21 is copied compactly at refactor (spec section 2 fallback "build
//    compact A21 copies at refactor" when masks waste > 2x: measured waste
//    on the panel traces is 0.1-413x, > 2x on cap6000, drayage, enigma,
//    interKP, general30); the copy is produced in the minor's input pass,
//    so it costs no extra scan of A[:, S].  FTRAN's x_L update and BTRAN's
//    A21^T c_L gather are then tight loops without masks.
//  - The epoch maps of section 2 are stored fused for the kernels:
//    pivotOfRow[i] (global row -> pivot or -1), slackPos[i] (position of a
//    basic, non-deferred logical or -1), pivotOfVar[j] (structural -> pivot
//    or -1), posOfPivot / varOfPivot / rowOfPivot per pivot.  pivotOfVar is
//    an n-array per epoch, cleared through varOfPivot on recycling, so a
//    refactor stays O(m + nnz(A[:,S]) + factor work).
//  - Rank deficiency: dependent minor columns are replaced by the logicals
//    of the dependent minor rows (paired in order) in the caller's head and
//    the minor is rebuilt once; the replacements are reported.
//  - The row index of the eta file is always maintained (when enabled at
//    setup); per BTRAN the row-index path is taken when E > 4m or t > 16 and
//    the rhs density is below 5%.
//  - Path choice: one PathState per (solve class, triangle pass).
//  - FTRAN expansion (x_S and A21 x_S into positions) maintains the output
//    index only when a bound of the result size (touched x_S plus their
//    A21 lengths, O(count)) fits the indexed fill; otherwise it accumulates
//    raw values and leaves the result non-indexed (dense path).
//
// Compact etas (Addendum D, EtaMode::kCompact, chosen per epoch at refactor):
// the epoch keeps a CompactEtaFile instead of the position-indexed file, and
// this object tracks the current header headT_ / positions posT_ of the
// compact epoch (rebuilt on restore).  Solves with t = 0 use the B0 kernels
// above unchanged.  With t > 0, FTRAN = minor solve -> v (structural part by
// variable) -> compact eta pass -> expansion of the logical components
// x_{L,i} = a_i^T v - b_i for the current logical rows: the compact A21
// copy for S_0 columns (positions still holding their epoch logical; the
// others, "dirty" positions, are zeroed after that pass), full CSC columns
// for structurals that entered in this epoch, enter patterns for logicals
// that entered.  BTRAN is the exact transpose.  update() needs the entering
// variable in compact mode (update(position, q, alpha)).
#ifndef LP_IFACE_PIN_BASIS_FACTOR_H_
#define LP_IFACE_PIN_BASIS_FACTOR_H_

#include <cstdint>
#include <memory>
#include <vector>

#include "lp_iface/pin/EtaFile.h"
#include "lp_iface/pin/IndexedVector.h"
#include "lp_iface/pin/LpData.h"
#include "lp_iface/pin/MinorFactor.h"
#include "lp_iface/pin/MinorUpdate.h"
#include "lp_iface/pin/Tolerances.h"

namespace pinlp {

enum class SolveClass : int { kColumn = 0, kTau, kFlip, kRow, kOther };
constexpr int kSolveClassCount = 5;

// kAuto: compact for epochs whose dependent block dominates the basic
// columns (a21Nnz >= compactShare * nnz(A[:, S])), where full etas are
// mostly logical entries (neos 0.87-0.90, xuLarge 0.45-0.68, bmilplib
// 0.52, general30 0.30, drayage 0.10, cap6000/enigma ~0).
enum class EtaMode : int { kFull = 0, kCompact, kAuto };

// Forrest-Tomlin update of the minor (Addendum F), per epoch: kOff never,
// kOn every epoch (that has no deferred rows), kAuto chosen at each
// refactor from the ending epoch's counters (F5).  Env HBS_PIN_FT.
enum class FtMode : int { kOff = 0, kOn, kAuto };

enum RowTag : int8_t { kRowMinor = 0, kRowSlack = 1, kRowDeferred = 2 };

enum class RefactorReason {
  kNone = 0,
  kUpdateCount,
  kEtaWork,
  kRowIndexPool,
  kAccuracy,
  kUpdateRejected,
  kDeferredActivation,
  kCost,         // cost rule (Addendum E1)
  kMemory,       // memory guard (E1)
  kGrowth,       // eta growth (E2)
  kPivotRetry,   // refactor before rejecting a row (E2)
  kFtLimit,      // Forrest-Tomlin epoch: bordering growth, dead entries, stability (F4)
};
constexpr int kRefactorReasonCount = 12;

struct FactorEpoch {
  int numCol = 0;
  int numRow = 0;
  int k = 0;
  std::vector<int32_t> head0;       // m
  std::vector<int32_t> pivotOfRow;  // m: R1 row -> pivot, R2 -> -1
  std::vector<int32_t> logicalPos;  // m: R2 row -> position of its logical
  std::vector<int32_t> slackPos;    // m: as logicalPos for slack rows, else -1
  std::vector<int8_t> rowTag;       // m
  std::vector<int32_t> pivotOfVar;  // n: structural in S -> pivot, else -1
  std::vector<int32_t> posOfPivot, varOfPivot, rowOfPivot;  // k
  std::vector<int32_t> pivotOfPos;  // m: structural position -> pivot, else -1
  // Compact A21 (entries of S columns on slack rows), built in the minor's
  // input pass: column-wise by local minor column with target = logical
  // position (FTRAN), and row-wise by logical position with the pivot
  // index (BTRAN).  Deferred rows are excluded.
  MinorFactor::Spill a21Col;
  // R17: base pivots whose minor column has A21 entries, ascending (the
  // fused dense FTRAN expansion visits only these for the logical
  // positions).
  std::vector<int32_t> a21Pivots;
  std::vector<int32_t> a21RowStart, a21RowPivot;  // m + 1, nnz
  DoubleArray a21RowValue;
  MinorFactor minor;
  bool compact = false;  // eta representation of this epoch
  // Compact epochs: deferred rows activated without refactor (D3), each
  // with its row restricted to S_0 (pattern [actStart[a], actStart[a+1])).
  std::vector<int32_t> actRows, actStart, actVar;
  DoubleArray actVal;
  std::vector<int32_t> actOfRow;  // m: index into actRows or -1
  EtaFile etas;          // full mode
  CompactEtaFile cetas;  // compact mode (also the slot bookkeeping of ft epochs)
  // Forrest-Tomlin epochs (Addendum F): compact = true (logical components
  // regenerated as in D1; cetas holds the slots' serials, positions and
  // enter patterns, no etas) and ftu carries the minor update.  With the
  // shadow counter (env HBS_PIN_FT_SHADOW) ftu also follows full/compact
  // epochs without being used by the solves (ftShadow: still in step).
  bool ft = false;
  bool ftShadow = false;
  bool ftAltCompact = false;  // ft epoch: PFI alternative would be compact (F5 ratio)
  MinorUpdate ftu;
  int64_t structuralNnz = 0;  // nnz(A[:, S])
  int64_t a21Nnz = 0;         // entries of A[:, S] on R2 rows
  int numDeferred = 0;
  // M9 (Addendum G): the LP version the epoch was built on (rows and their
  // numbering of every structure above), and per accepted update slot j
  // (1-based) its position and entering variable in this epoch's numbering
  // (-1: unknown, the two-argument update), so the epoch's current header
  // can be rebuilt after a truncation.
  LpData lpv;
  std::vector<int32_t> slotPos, slotEnter;
  // Build cost R of this epoch in eta-entry units (Addendum E1): the minor
  // build, epoch maps, and the recompute + full verification that follow a
  // rule refactor (closed-form entry counts); addEpochWork adds more.
  double buildWork = 0;
  double buildCost = 0;  // R11: the build part of buildWork (no recompute)
};

// Checkpoint handle (Addendum C1): {eta count t, serial of slot t, epoch
// id}; the shared_ptr keeps the epoch alive while the handle exists.
struct FactorMark {
  std::shared_ptr<FactorEpoch> epoch;
  int t = -1;
  uint64_t serial = 0;
  uint64_t epochId = 0;  // serial of the epoch (slot 0)
};

class BasisFactor {
 public:
  struct Replacement {
    int position;
    int32_t removed;   // structural taken out
    int32_t inserted;  // logical n + i put in
  };

  void setup(const LpData& lp, const Tolerances& tol, bool rowIndex = true);

  // Factors head (m entries).  rowLower/rowUpper (current row bounds, may
  // be null) classify deferred rows.  On rank deficiency head is repaired in
  // place and the replacements appended to *repaired (if given).  Returns
  // false if head is not a basis (duplicates, wrong count) or the repaired
  // minor is still singular.
  bool refactor(int32_t* head, const double* rowLower, const double* rowUpper,
                std::vector<Replacement>* repaired = nullptr);
  // Markowitz threshold for the following builds (u or the raised value).
  void setRaisedThreshold(bool raised) { raised_ = raised; }

  // ---- M9 row events (Addendum G) ----
  // The live LP (the object passed to setup) may hold a newer table than
  // the current epoch was built on: rows appended since (the BLOCK: their
  // slacks are basic and are eliminated outside the factor, G1) and rows
  // deleted since (GHOSTS: their slacks are basic in the epoch's basis and
  // are dropped from every result, G2).  All solves, updates and exchanges
  // take and return LIVE rows and positions; live positions are the
  // epoch's positions in order without the ghost slacks' positions,
  // followed by the block rows' slacks in live row order (the caller keeps
  // its header in exactly this order: deletions remove positions, appends
  // add them at the end).  The translation costs O(nnz of the rhs and the
  // result) plus the block rows' entries per solve and is off (bitwise the
  // untranslated kernels) while the live LP is the epoch's.  A refactor
  // builds on the live LP (compaction).  Call noteLayoutChange() after the
  // live LP's table changed.
  void noteLayoutChange();
  // Translation in effect for the current epoch and live LP.
  bool layoutActive() { return ensureLayout(); }
  // false: the layout cannot be served (a deleted row's slack is not basic
  // in the epoch's header); the caller refactors.
  bool layoutOk() {
    ensureLayout();
    return !layoutError_;
  }
  // Live position p holds the slack of a block row (cannot leave: the
  // caller refactors first, G1 full mode; update() refuses).
  bool isBlockPosition(int p) {
    return ensureLayout() && layout_.facPosOfCur[size_t(p)] < 0;
  }
  int blockRows() { return ensureLayout() ? layout_.nb : 0; }
  int ghostRows() { return ensureLayout() ? layout_.ghosts : 0; }
  struct LayoutStats {
    int64_t builds = 0;          // layouts computed with translation
    int64_t columnSolves = 0;    // translated FTRANs
    int64_t rowSolves = 0;       // translated BTRANs
    int64_t blockEntries = 0;    // block-row entries visited
    int64_t updates = 0;         // translated updates
    int64_t blockRejects = 0;    // updates refused: a block slack leaving
    int64_t errors = 0;          // layouts that could not be served
  };
  const LayoutStats& layoutStats() const { return lstats_; }

  // FTRAN: out (by position) = B^{-1} rhs (by row).  rhs is not modified.
  void solveColumn(const IndexedVector& rhs, IndexedVector& out,
                   SolveClass cls = SolveClass::kColumn);
  // FTRAN of the column of variable j (structural a_j or logical -e_i).
  void solveVariable(int j, IndexedVector& out,
                     SolveClass cls = SolveClass::kColumn);
  // BTRAN: y (by row) = B^{-T} c (c by position).  c is consumed (cleared).
  void solveRow(IndexedVector& c, IndexedVector& y,
                SolveClass cls = SolveClass::kRow);

  // Appends the eta of an exchange at position (alphaCol = B^{-1} a_q by
  // position).  false: |alphaCol[position]| < updatePivot; nothing stored,
  // refactorReason() reports kUpdateRejected.
  bool update(int position, const IndexedVector& alphaCol);
  // Same with the entering variable q (required in compact mode).
  bool update(int position, int q, const IndexedVector& alphaCol);
  // Eta representation of the epochs built by later refactors.
  void setEtaMode(EtaMode mode) { etaMode_ = mode; }
  EtaMode etaMode() const { return etaMode_; }
  void setFtMode(FtMode mode) { ftMode_ = mode; }
  FtMode ftMode() const { return ftMode_; }
  // Shadow Forrest-Tomlin counter (M5a): follow full/compact epochs with
  // an FT structure that the solves do not use.
  void setFtShadow(bool on) { ftShadowOn_ = on; }
  // Forrest-Tomlin statistics (shadow or ft epochs).  Per accepted update:
  // stored spike entries, row-eta entries (rho), row links (= spike),
  // dead base entries added; rejections; the PFI comparison (full mode:
  // entries appended to the eta file; compact: etas + patterns; alpha
  // nonzeros).
  struct FtStats {
    int64_t updates = 0, spike = 0, rho = 0, links = 0, dead = 0;
    int64_t borders = 0, kinds[4] = {0, 0, 0, 0};  // S->S, L(R2) leaves/S, S/L(R1), L(R2)/L
    int64_t rejectAccuracy = 0, rejectSmall = 0, shadowStops = 0;
    int64_t pfiStored = 0, alphaNnz = 0;
    double maxRelErr = 0;  // |delta - alpha u_old| / (1 + |delta|)
    // Running max |mult| of the epoch after each accepted update: < 1e2,
    // < 1e4, < 1e6, >= 1e6; and |delta| / |u_old| < 1e-6 counts.
    int64_t multHist[4] = {0, 0, 0, 0}, smallRatio = 0;
    int64_t epochs = 0, ftEpochs = 0, spikeSaved = 0, spikeRecomputed = 0;
    // F5 decisions: count, switches into / out of FT, sums of ratio and
    // share at the decisions (by the ending epoch's mode: 0 PFI, 1 FT).
    int64_t decisions[2] = {0, 0}, switchOn = 0, switchOff = 0;
    double ratioSum[2] = {0, 0}, shareSum[2] = {0, 0};
    // rdtsc: 0 update (row eta + append), 1 FTRAN minor part, 2 BTRAN minor
    // part, 3 spike recompute; FTRAN 4 L, 5 forward, 6 U, 7 pivot->var map,
    // 8 expansion; BTRAN 9 gather, 10 U^T, 11 backward + L^T + rows.
    uint64_t cycles[12] = {};
    // R17: FTRAN expansion (cycles[8]) split: 0 sparse-bound pre-pass, 1
    // pivots and A21 into positions, 2 minus b, 3 work clear, 4 pack; with
    // the solves that ran the dense U pass, their U outputs and positions.
    uint64_t expand[5] = {};
    int64_t denseU = 0, denseUOut = 0, outCount = 0, solves = 0, uWork = 0;
  };
  const FtStats& ftStats() const { return ftStats_; }
  // Work outside the factor of the current iteration (PRICE entries), the
  // denominator part of the F5 eta share that the factor does not see.
  void noteIterationWork(int64_t w) {
    if (!workPaused_) {
      epc_.outerWork += double(w);
      outerWorkTotal_ += w;
    }
  }
  // R36 calibration: entries the iteration scans outside PRICE and the
  // factor (CHUZR candidate list, ratio-test / update sweep over the
  // pivot row).  Counted only: no refactor rule reads it.
  void noteScanWork(int64_t w) {
    if (!workPaused_) scanWorkTotal_ += w;
  }
  double compactShare = 0.6;  // kAuto threshold
  // Compact-mode statistics (D5.4).
  struct CompactStats {
    int64_t appends = 0;         // compact slots appended
    int64_t etaEntries = 0;      // structural eta entries stored
    int64_t patternEntries = 0;  // leave + enter pattern entries stored
    int64_t compactColumns = 0;  // FTRANs through compact etas (t > 0)
    int64_t compactRows = 0;     // BTRANs through compact etas (t > 0)
    // rdtsc cycles: 0 minor FTRAN, 1 eta forward, 2 expansion, 3 BTRAN
    // gather, 4 eta backward, 5 minor BTRAN, 6 append.
    uint64_t cycles[7] = {};
    int64_t vDense = 0;
    int64_t termB = 0, vCount = 0, outDense = 0;
    uint64_t exp[6] = {};          // FTRANs whose v left indexed mode
  };
  const CompactStats& compactStats() const { return cstats_; }
  // Refactor profile (M4e): rdtsc cycles of 0 classification and epoch
  // maps before the minor build, 1 minor build, 2 pivot maps and the
  // row-wise A21 copy, 3 eta file reset and compact state; calls.
  struct RefactorProfile {
    uint64_t cycles[4] = {};
    int64_t calls = 0;
    // Cost-rule calibration (M4g): summed raw counts of R's components:
    // 0 Schur entries, 1 Markowitz pivots, 2 singletons, 3 dense pivots,
    // 4 input entries, 5 rows, 6 recompute + verify entries, 7 weighted
    // build part (without the recompute).
    double parts[8] = {};
  };
  const RefactorProfile& refactorProfile() const { return rprof_; }
  // Eta-pass profile (M4g calibration of the cost rule's unit): rdtsc
  // cycles of the full-mode eta passes and the eta entries they touched
  // (all solve classes, also paused ones).
  struct EtaProfile {
    uint64_t cycles = 0;
    int64_t work = 0;
    int64_t calls = 0;
    // Anatomy (env HBS_PIN_ETA_ANATOMY, Addendum D4 gate): nonzeros of the
    // column FTRAN's minor vector after L (FT spike) and after U, full-file
    // appends with their stored entries and nnz of B^{-1} a_q.
    int64_t spikeL = 0, spikeU = 0, columnSolves = 0;
    int64_t appends = 0, appended = 0, alphaNnz = 0;
    // rdtsc of the B0 minor passes (full-mode solves): FTRAN L, U and
    // expansion (+ eta pass), BTRAN U^T, L^T.
    uint64_t minorCycles[5] = {};
  };
  const EtaProfile& etaProfile() const { return eprof_; }
  // Deterministic work of the solves (M4f), per solve class: calls, result
  // entries (indexed count, else the dimension), minor pivots reached
  // (indexed count of the pivot-space vector, else k), the same weighted by
  // the epoch's mean factor line length fill / rank, the eta count t and
  // the live eta entries at the solve.  O(1) per solve; never reset.
  struct SolveWork {
    int64_t calls = 0, result = 0, pivots = 0, etas = 0;
    double lines = 0, etaEntries = 0;
  };
  const SolveWork& solveWork(SolveClass cls) const { return work_stats_[int(cls)]; }
  // Work units of solve work w, in native synthetic-tick units (M4f).
  // Fitted on the 13 replay traces against the native solver's cumulative
  // ticks over the same records (one global set, ON/native 0.46-2.41,
  // reports/M4f-seam-log.md): 2.5 per factor line entry reached, 7.5 per
  // eta in the file, 1.25 per live eta entry, 3.75 per result entry.  The
  // native count charges only update (eta) work and hyper-sparse reach, not
  // base-factor passes, so no linear model of real work matches it closer
  // than ~4x across classes.
  static double workUnits(const SolveWork& w) {
    return 2.5 * w.lines + 7.5 * double(w.etas) + 1.25 * w.etaEntries + 3.75 * double(w.result);
  }
  // R36 calibration: the components of iterationWork() (column, tau and
  // row classes summed) plus the PRICE entries noted outside the factor
  // (noteIterationWork) and the refactor count and fill, cumulative over
  // the workspace's life (never reset).
  struct WorkParts {
    double calls = 0, result = 0, lines = 0, etas = 0, etaEntries = 0;
    double outer = 0, builds = 0, fill = 0, scan = 0;
  };
  WorkParts workParts() const {
    WorkParts p;
    for (SolveClass c : {SolveClass::kColumn, SolveClass::kTau, SolveClass::kRow}) {
      const SolveWork& w = work_stats_[int(c)];
      p.calls += double(w.calls);
      p.result += double(w.result);
      p.lines += w.lines;
      p.etas += double(w.etas);
      p.etaEntries += w.etaEntries;
    }
    p.outer = double(outerWorkTotal_);
    p.builds = double(builds_);
    p.fill = double(buildFill_);
    p.scan = double(scanWorkTotal_);
    return p;
  }
  // Work units of the per-iteration solves (column, tau, row) so far.
  double iterationWork() const {
    return workUnits(work_stats_[int(SolveClass::kColumn)]) +
           workUnits(work_stats_[int(SolveClass::kTau)]) +
           workUnits(work_stats_[int(SolveClass::kRow)]);
  }
  // Solves inside a pause are not counted (basis installation: weight
  // seeding and exchange restores, which a refactor-based solver does as
  // part of its basis install, not as iteration work).
  class WorkPause {
   public:
    explicit WorkPause(BasisFactor& f) : f_(f), was_(f.workPaused_) { f.workPaused_ = true; }
    ~WorkPause() { f_.workPaused_ = was_; }
   private:
    BasisFactor& f_;
    bool was_;
  };
  // Successful refactors and their summed fill (nnz(L) + nnz(U) + rank).
  int64_t refactorBuilds() const { return builds_; }
  int64_t refactorFill() const { return buildFill_; }
  const MinorWorkspace::BuildProfile& minorProfile() const { return ws_.profile; }

  // Cold-restore exchange primitive (Addendum C1): replaces the basic
  // variable at position by variable q through an appended eta.  alpha
  // receives B^{-1} a_q (by position).  Refuses (false, nothing stored)
  // when |alpha[position]| < minRelPivot * ||alpha||_inf or below
  // updatePivot.  The caller updates its header (head[position] = q).
  bool exchange(int position, int q, IndexedVector& alpha,
                double minRelPivot = 0.01);

  // Squared norms of all rows of B^{-1} (exact DSE weights) by position,
  // kSeedBlock rows per pass over the minor's factor (dense block).  Only
  // on a fresh factor (no etas): false otherwise.
  bool rowNormsSquared(double* w);

  FactorMark mark() const;
  uint64_t epochId() const { return current_ ? etaSerial(*current_, 0) : 0; }
  bool restore(const FactorMark& mark);

  RefactorReason refactorReason() const;
  // R11: the update cap does not end the current epoch at t updates
  // (iterations) yet: nohalve FT epoch, cost rule not due, below
  // extendMaxUpdates.
  bool extendPastCap(int t) const;
  // Cost rule (Addendum E1): kappa (t S_t - P_t) >= fraction R with
  // t >= refactorMinUpdates.  Deterministic, a function of the eta file
  // state (restored exactly by truncation), the epoch's R and kappa.
  bool costDue(double fraction) const;
  double costLhs() const;  // kappa (t S_t - P_t)
  double costR() const {
    return current_ ? current_->buildWork * tol_.refactorCostScale : 0.0;
  }
  double kappa() const { return tol_.refactorKappaOverride >= 0 ? tol_.refactorKappaOverride : kappa_; }
  int64_t storedS() const;
  int64_t prefixP() const;
  double growthMax() const;
  void addEpochWork(double w) {
    if (current_) current_->buildWork += w;
  }
  int refactorPolicy() const { return tol_.refactorPolicy; }
  // Pivot rejection (E2): one refactor before a row is rejected.
  void flagPivotRetry() { pivotRetry_ = true; }
  void flagAccuracyFailure() { accuracyFailure_ = true; }
  void flagDeferredActivation() { deferredActivation_ = true; }
  // Compact epochs (D3): row i, deferred at the refactor, becomes an
  // ordinary slack row of the epoch without a refactor (its components are
  // exact in every later solve, also after restoring older marks of the
  // epoch).  false: not a compact epoch or row i is not deferred (the
  // caller then uses flagDeferredActivation()).
  bool activateDeferredRow(int i);

  void setSolvePath(SolvePath mode) { pathMode_ = mode; }
  const PathState& pathState(SolveClass cls, int pass) const {
    return paths_[int(cls)][pass];
  }
  bool hasFactor() const { return current_ != nullptr; }
  const FactorEpoch& epoch() const { return *current_; }
  int numUpdates() const {
    if (dinv_.valid) return dinv_.updates;
    return current_ ? etaCount(*current_) : 0;
  }
  // R50 (opt-in, HBS_PIN_CLEANUP_DENSE): explicit inverse for small LPs.
  // After each refactor of an epoch with m <= maxRows (full eta mode, no
  // Forrest-Tomlin, no deferred rows, no row-event translation) B^{-1} is
  // formed column by column from the fresh factor (m FTRANs) and stored
  // dense, column-major; FTRAN, BTRAN and the updates then run on it
  // (B'^{-1} = E B^{-1}, the rows in supp(alpha) of the columns whose row r
  // entry is nonzero) and no etas are stored.  A refactor is due after
  // maxUpdates updates.  Different summation order than the sparse path
  // (different pivots).  Marks taken after a dense update are invalid
  // (restore then fails and the caller cold-starts); a restore drops the
  // dense inverse.  0 rows: off.
  void setDenseInverse(int maxRows, int maxUpdates) {
    denseRows_ = maxRows;
    denseMaxUpdates_ = std::max(1, maxUpdates);
    if (maxRows <= 0) dinv_.valid = false;
  }
  bool denseActive() const { return dinv_.valid; }
  struct DenseStats {
    int64_t builds = 0, solves = 0, updates = 0, rejected = 0;
    uint64_t buildCycles = 0;  // rdtsc (HBS_PIN_TIMERS)
  };
  const DenseStats& denseStats() const { return dstats_; }
  // Live eta entries of the current epoch (either representation).
  int64_t liveEtaEntries() const { return current_ ? etaLive(*current_) : 0; }
  int liveEpochs() const;

 private:
  static int etaCount(const FactorEpoch& e) {
    return e.compact ? e.cetas.count() : e.etas.count();
  }
  static uint64_t etaSerial(const FactorEpoch& e, int t) {
    return e.compact ? e.cetas.serial(t) : e.etas.serial(t);
  }
  static int64_t etaLive(const FactorEpoch& e) {
    if (e.ft) return e.ftu.storedS() + e.cetas.liveEntries();
    return e.compact ? e.cetas.liveEntries() : e.etas.liveEntries();
  }
  // Forrest-Tomlin pieces.
  void ftShadowUpdate(FactorEpoch& e, int position, int q, const IndexedVector& alphaCol);
  // Steps 1-2 of FTRAN for variable q's column into ftSpike_ (dim k0 + t).
  void ftComputeSpike(const FactorEpoch& e, int q);
  // Row eta input (U_t^{-T} e_p or U_t^{-T} A[i, S_t]) into ftEta_; then
  // append.  Returns the append status.
  FtAppend ftAppend(FactorEpoch& e, int position, int q, double alpha, bool shadow);
  bool updateFt(int position, int q, const IndexedVector& alphaCol);
  // FT epochs with t > 0 (F2): FTRAN (rhs by row -> out by position; the
  // spike of variable spikeVar is kept for its update) and BTRAN (c by
  // position, consumed -> y by row).  Positions map straight to pivots;
  // the R2 logicals' components follow from D1 (A21 rows over the current
  // structurals), the logical minor columns' from the minor.
  void solveColumnFt(const IndexedVector& rhs, IndexedVector& out, SolveClass cls, int spikeVar);
  void solveRowFt(IndexedVector& c, IndexedVector& y, SolveClass cls);
  bool updateCompact(int position, int q, const IndexedVector& alphaCol);
  bool updateCompactOrFull(int position, int q, const IndexedVector& alphaCol);
  // Full-mode eta append in epoch positions (the public two-argument
  // update without the layout check).
  bool updateFullE(int position, const IndexedVector& alphaCol);
  // kAuto: mode of the next epoch (F5), decided at the end of each epoch.
  bool ftAutoNext_ = false;
  double ftRatioAvg_[2] = {0, 0}, ftShareAvg_[2] = {0, 0};  // by mode (0 PFI, 1 FT)
  bool ftAvgInit_[2] = {false, false};
  bool lastEndedFt_ = false;
 public:
  bool lastEndedFt() const { return lastEndedFt_; }
 private:
  bool ftSpikeValid(const FactorEpoch& e, int q) const;
  FtMode ftMode_ = FtMode::kOff;
  bool ftShadowOn_ = false;
  // HBS_PIN_FT_CHECK diagnostic: worst update error printed so far, by
  // mode (0 PFI, 1 FT); per instance (M11b: no shared statics).
  double ftCheckWorst_[2] = {0, 0};
  FtStats ftStats_;
  // R17: the dense FT U pass stores its results at their positions
  // (HBS_PIN_FUSED_EXPAND, default on; 0 = separate expansion loop).
  bool fusedExpand_ = true;
  IndexedVector ftWork_, ftSpike_, ftEta_;
  int ftSpikeVar_ = -1;
  uint64_t ftSpikeEpoch_ = 0, ftSpikeSerial_ = 0;
  int ftSpikeT_ = -1;
  FtScratch ftScratch_;
  PathState ftPath_[2];  // update-time U^T solves (dead pivot row / bordered row)
  // Compact mode: current header/positions of the current epoch.
  void clearCompactState();
  void rebuildCompactState();  // head0 + slots 1..t of the current epoch
  void ensureDirty();
  void solveColumnCompact(const IndexedVector& rhs, IndexedVector& out,
                          SolveClass cls);
  void solveRowCompact(IndexedVector& c, IndexedVector& y, SolveClass cls);
  std::shared_ptr<FactorEpoch> obtainEpoch();
  void scatterRhs(int i, double v, IndexedVector& out);
  void finishColumn(IndexedVector& out, SolveClass cls);

  // Untranslated kernels (epoch rows and positions).
  void solveColumnE(const IndexedVector& rhs, IndexedVector& out, SolveClass cls);
  void solveVariableE(int j, IndexedVector& out, SolveClass cls);
  void solveRowE(IndexedVector& c, IndexedVector& y, SolveClass cls);
  bool updateE(int position, int q, const IndexedVector& alphaCol);
  // M9 layout translation (see noteLayoutChange).
  struct RowLayout {
    bool valid = false;
    bool active = false;
    const FactorEpoch* epoch = nullptr;
    uint64_t liveVersion = 0;
    int mE = 0, m = 0, nb = 0, ghosts = 0;
    std::vector<int32_t> facRowOfCur;  // live row -> epoch row, or -1 - block
    std::vector<int32_t> curRowOfFac;  // epoch row -> live row or -1 (ghost)
    std::vector<int32_t> facPosOfCur;  // live position -> epoch position, or -1 - block
    std::vector<int32_t> curPosOfFac;  // epoch position -> live position or -1 (ghost slack)
    std::vector<int32_t> blockRow, blockPos;  // per block row: live row, live position
  };
  bool ensureLayout() {
    if (layout_.valid && layout_.epoch == current_.get() && layout_.liveVersion == cur_->version())
      return layout_.active;
    return buildLayout();
  }
  bool buildLayout();
  void growRows(int m);
  // Current header of the current epoch in its own numbering (headF_ by
  // epoch position, posF_ by epoch variable), keyed by (epoch, t, serial).
  struct HeadKey {
    const FactorEpoch* epoch = nullptr;
    int t = -1;
    uint64_t serial = 0;
  };
  bool headFCurrent() const {
    return current_ && headFKey_.epoch == current_.get() && headFKey_.t == etaCount(*current_) &&
           headFKey_.serial == etaSerial(*current_, headFKey_.t);
  }
  void setHeadF(const int32_t* head, int m);
  bool ensureHeadF();
  void recordSlot(int position, int q);
  void solveColumnT(const IndexedVector& rhs, IndexedVector& out, SolveClass cls, int var);
  void solveRowT(IndexedVector& c, IndexedVector& y, SolveClass cls);
  const LpData* cur_ = nullptr;  // the live LP (setup's object)
  int maxRows_ = 0;              // scratch covers this many rows
  RowLayout layout_;
  bool layoutError_ = false;
  HeadKey headFKey_;
  std::vector<int32_t> headF_, posF_;
  IndexedVector rhsF_, outF_, cF_, yF_, alphaF_;
  std::vector<double> blockVal_;
  LayoutStats lstats_;
  const LpData* lp_ = nullptr;  // the current epoch's LP (cur_ while none)
  Tolerances tol_;
  bool rowIndex_ = true;
  bool raised_ = false;
  bool accuracyFailure_ = false;
  bool pivotRetry_ = false;
  // Hit factor kappa (E1): eta entries touched by the iteration solves
  // (column, tau, flip, row classes; not paused) since the last update,
  // per S_t, as an EWMA sampled at each update.  Workspace state (C8).
  int64_t etaWork_ = 0;
  double kappa_ = 0;
  bool kappaInit_ = false;
  void noteEtaWork(int64_t w, SolveClass cls) {
    eprof_.work += w;
    ++eprof_.calls;
    if (!workPaused_ && cls != SolveClass::kOther) {
      etaWork_ += w;
      epc_.etaWork += double(w);
    }
  }
  // Per-epoch counters of the F5 mode selection (workspace; deterministic
  // work counts, accumulated until an epoch ends with >= ftAutoMinUpdates
  // updates seen).
  // The storage ratio comes from sampled updates: in PFI epochs the shadow
  // FT structure follows the first ftAutoMinUpdates updates (exact spike +
  // rho + links against the PFI entries stored), in FT epochs every update
  // (FT entries against what the PFI alternative would store).  After a
  // decision to stay PFI the shadow pauses for 1, 2, 4, ... 64 epochs.
  struct EpochCounters {
    int64_t updates = 0, samples = 0;
    double rNum = 0, rDen = 0;  // PFI entries / FT entries over the samples
    double etaWork = 0, baseWork = 0, outerWork = 0;
  } epc_;
  int ftShadowSkip_ = 0, ftShadowBackoff_ = 0;
  void ftDecide(const FactorEpoch& e);
  void sampleKappa();
  bool deferredActivation_ = false;
  bool updateRejected_ = false;
  SolvePath pathMode_ = SolvePath::kAuto;
  std::shared_ptr<FactorEpoch> current_;
  std::vector<std::shared_ptr<FactorEpoch>> spare_;
  MinorWorkspace ws_;
  std::vector<double> seedBlock_;  // rank x kSeedBlock (rowNormsSquared)
  std::vector<int32_t> seedKey_, seedOrder_, seedCount_;  // rowNormsSquared order
  IndexedVector work_;  // pivot space, dim k of the current epoch
  // Refactor scratch.
  std::vector<int32_t> minorRowOfRow_, rowOfMinorRow_, posOfMinorCol_;
  std::vector<int32_t> mStart_, mEnd_;
  PathState paths_[kSolveClassCount][4];
  // Compact mode.
  EtaMode etaMode_ = EtaMode::kFull;
  bool stateValid_ = false;        // headT_/posT_ describe current_ at its t
  std::vector<int32_t> headT_;     // m
  std::vector<int32_t> posT_;      // n + m, -1 nonbasic
  IndexedVector cv_;               // dim n: v (FTRAN) / t_v (BTRAN)
  IndexedVector bRow_;             // dim m: rhs of solveVariable
  // Positions whose variable differs from head0 (latest slot each).
  bool dirtyValid_ = false;
  std::vector<int32_t> dirtyPos_, dirtySlot_;
  StampSet posStamp_;
  CompactStats cstats_;
  RefactorProfile rprof_;
  EtaProfile eprof_;
  bool anatomy_ = false;
  static int64_t nonzeros(const IndexedVector& v);
  SolveWork work_stats_[kSolveClassCount];
  int64_t builds_ = 0, buildFill_ = 0;
  // R50 dense inverse (setDenseInverse).
  struct DenseInverse {
    int m = 0;
    DoubleArray a;  // column-major: a[p + i * m] = (B^{-1})_{p,i}
    bool valid = false;
    int updates = 0;
  };
  DenseInverse dinv_;
  int denseRows_ = 0, denseMaxUpdates_ = 64;
  DenseStats dstats_;
  IndexedVector dRhs_, dOut_;
  std::vector<int32_t> dIdx_;
  // Nonzero columns of row dRowPos_ of the inverse as of update count
  // dRowVer_ (recorded by a unit BTRAN, read by the next update).
  std::vector<int32_t> dRowNz_;
  int dRowPos_ = -1, dRowVer_ = -1, dRowCount_ = 0;
  bool buildDenseBlocks();
  void buildDense();
  void denseColumn(const IndexedVector& rhs, IndexedVector& out);
  void denseVariable(int j, IndexedVector& out);
  void denseRow(IndexedVector& c, IndexedVector& y);
  bool denseUpdate(int position, const IndexedVector& alphaCol);
  int64_t outerWorkTotal_ = 0;  // R36: noteIterationWork total (WorkParts::outer)
  int64_t scanWorkTotal_ = 0;   // R36: noteScanWork total (WorkParts::scan)
  int64_t lastPivots_ = 0;  // minor pivots reached by the current solve
  void noteMinor() { lastPivots_ = work_.indexed() ? work_.count() : current_->k; }
  bool workPaused_ = false;
  void noteSolve(const IndexedVector& out, SolveClass cls) {
    if (workPaused_) {
      lastPivots_ = 0;
      return;
    }
    const FactorEpoch& e = *current_;
    SolveWork& w = work_stats_[int(cls)];
    ++w.calls;
    w.result += out.indexed() ? out.count() : out.dim();
    w.pivots += lastPivots_;
    if (e.k) w.lines += double(lastPivots_) * double(e.minor.fill()) / double(e.k);
    w.etas += etaCount(e);
    w.etaEntries += double(etaLive(e));
    if (cls != SolveClass::kOther)
      epc_.baseWork += double(out.indexed() ? out.count() : out.dim()) +
                       (e.k ? double(lastPivots_) * double(e.minor.fill()) / double(e.k) : 0.0);
    lastPivots_ = 0;
  }
};

}  // namespace pinlp

#endif
