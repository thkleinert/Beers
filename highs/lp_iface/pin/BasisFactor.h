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
#ifndef LP_IFACE_PIN_BASIS_FACTOR_H_
#define LP_IFACE_PIN_BASIS_FACTOR_H_

#include <cstdint>
#include <memory>
#include <vector>

#include "lp_iface/pin/EtaFile.h"
#include "lp_iface/pin/IndexedVector.h"
#include "lp_iface/pin/LpData.h"
#include "lp_iface/pin/MinorFactor.h"
#include "lp_iface/pin/Tolerances.h"

namespace pinlp {

enum class SolveClass : int { kColumn = 0, kTau, kFlip, kRow, kOther };
constexpr int kSolveClassCount = 5;

enum RowTag : int8_t { kRowMinor = 0, kRowSlack = 1, kRowDeferred = 2 };

enum class RefactorReason {
  kNone = 0,
  kUpdateCount,
  kEtaWork,
  kRowIndexPool,
  kAccuracy,
  kUpdateRejected,
  kDeferredActivation,
};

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
  std::vector<int32_t> a21RowStart, a21RowPivot;  // m + 1, nnz
  DoubleArray a21RowValue;
  MinorFactor minor;
  EtaFile etas;
  int64_t structuralNnz = 0;  // nnz(A[:, S])
  int64_t a21Nnz = 0;         // entries of A[:, S] on R2 rows
  int numDeferred = 0;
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
  uint64_t epochId() const { return current_ ? current_->etas.serial(0) : 0; }
  bool restore(const FactorMark& mark);

  RefactorReason refactorReason() const;
  void flagAccuracyFailure() { accuracyFailure_ = true; }
  void flagDeferredActivation() { deferredActivation_ = true; }

  void setSolvePath(SolvePath mode) { pathMode_ = mode; }
  const PathState& pathState(SolveClass cls, int pass) const {
    return paths_[int(cls)][pass];
  }
  bool hasFactor() const { return current_ != nullptr; }
  const FactorEpoch& epoch() const { return *current_; }
  int numUpdates() const { return current_ ? current_->etas.count() : 0; }
  int liveEpochs() const;

 private:
  std::shared_ptr<FactorEpoch> obtainEpoch();
  void scatterRhs(int i, double v, IndexedVector& out);
  void finishColumn(IndexedVector& out, SolveClass cls);

  const LpData* lp_ = nullptr;
  Tolerances tol_;
  bool rowIndex_ = true;
  bool raised_ = false;
  bool accuracyFailure_ = false;
  bool deferredActivation_ = false;
  bool updateRejected_ = false;
  SolvePath pathMode_ = SolvePath::kAuto;
  std::shared_ptr<FactorEpoch> current_;
  std::vector<std::shared_ptr<FactorEpoch>> spare_;
  MinorWorkspace ws_;
  std::vector<double> seedBlock_;  // rank x kSeedBlock (rowNormsSquared)
  IndexedVector work_;  // pivot space, dim k of the current epoch
  // Refactor scratch.
  std::vector<int32_t> minorRowOfRow_, rowOfMinorRow_, posOfMinorCol_;
  std::vector<int32_t> mStart_, mEnd_;
  PathState paths_[kSolveClassCount][4];
};

}  // namespace pinlp

#endif
