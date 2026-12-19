/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/bnb/ComplPropagationQueue.h
 * @brief A domain's complementarity propagation queue: the pairs that
 * VariableDomain::propagateComplementarity examines on its next call, the pair
 * adjacency that marks them from bound changes, and the stack position below
 * which the marks of the domain's stack entries are known to be set.
 *
 * Dirty-set filtering for propagateComplementarity (column pairs).  A column
 * pair's rules read ONLY the four member bounds (plus per-pair constants),
 * and both rules are idempotent: after a pair is visited its trigger
 * condition is false, or re-firing it is a changeBound no-op.  Hence a pair
 * whose members' bounds did not change since its last visit cannot fire, and
 * the per-round scan over ALL pairs (Theta(#pairs), 1.4M on
 * supportcase19_0_100) can be filtered to the pairs incident to bound changes
 * with bit-identical propagation behaviour.  VariableDomain::doChangeBound is
 * the single writer of col_lower_/col_upper_ after construction (applies,
 * implications, backtracks, setDomainChangeStack all funnel through it), so
 * marking there covers tightenings AND backtrack restorations.
 *
 * Visitation-order equivalence with the unfiltered pass (required: the
 * domchgstack_ must come out bit-identical, or trees change): the dirty
 * pairs are processed in ascending pair index; a pair marked while the sweep
 * is at cursor k joins the SAME sweep if its index is > k (the full pass
 * would still reach it) and waits for the next call otherwise (the full pass
 * had already passed it).  Row pairs are filtered by the same scheme: their
 * rules read the row's activity bounds, so any bound change of a member
 * column of the row, of the pair's dual column or of the row re-arms them.
 *
 * All state is per domain (worker-local domains propagate concurrently); the
 * immutable adjacency is shared across copies via shared_ptr.
 */
#ifndef BEERS_BNB_COMPL_PROPAGATION_QUEUE_H_
#define BEERS_BNB_COMPL_PROPAGATION_QUEUE_H_

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <vector>

#include "util/HighsInt.h"

namespace beers {
namespace bnb {

struct ComplPairAdjacency {
  // Signature of the pair data this adjacency was built from; checked on
  // every propagateComplementarity entry, rebuilt (+ full rescan) on any
  // mismatch (pairs remap / restart / presolve round).
  const void* pairs_data = nullptr;
  size_t num_pairs = 0;
  HighsInt num_col = 0;
  // col -> incident column-pair indices, CSR (a col is `first` of a few
  // pairs and `second` of at most one).
  std::vector<HighsInt> colStart;
  std::vector<HighsInt> colEntry;
  // Row pairs: same scheme.  A row pair (row, lam) reads the
  // row's activity bounds (any member column of the row can move them),
  // lam's bounds and the row's own bounds, so it is marked from every
  // bound change of a member column, of lam, and of the row.
  const void* rp_data = nullptr;
  size_t num_row_pairs = 0;
  HighsInt num_row = 0;
  std::vector<HighsInt> rowStart, rowEntry;  // model row -> row-pair indices
  std::vector<HighsInt> lamStart, lamEntry;  // col -> row pairs where it is lam
  std::vector<uint8_t> colTouchesRowPair;    // col appears in a row with a pair
  // col -> the row pairs markRowPairsForCol marks, in its order: the
  // pairs where col is lam, then the pairs of each row of col's column
  // (matrix order).  Built from the same matrix as colTouchesRowPair; a
  // row pair has one row, so the list has no repeats and replaces a walk
  // over the column's rows (up to 16 % of the probe's apply + undo).
  std::vector<HighsInt> markStart, markEntry;
};

// The dirty set of one kind of pair (column pairs or row pairs).
struct ComplDirtyPairs {
  // per pair: marked since its last examination
  std::vector<uint8_t> flag;
  // Pairs to (re)examine on the next propagateComplementarity call.  May
  // contain entries whose flag was already consumed (harmless duplicates).
  std::vector<HighsInt> list;
  // Min-heap of pairs marked during the current sweep with index > cursor;
  // empty outside propagateComplementarity.
  std::vector<HighsInt> inpassHeap;
  // Sweep cursor: -1 outside the incremental sweep (all marks defer to the
  // next call), otherwise the pair index currently being processed.
  HighsInt cursor = -1;
  // Examine every pair on the next call (construction, adjacency rebuild,
  // or an infeasibility-aborted full scan).
  bool fullScan = true;

  void mark(HighsInt p) {
    if (flag[p]) return;
    flag[p] = 1;
    if (cursor >= 0 && p > cursor) {
      inpassHeap.push_back(p);
      std::push_heap(inpassHeap.begin(), inpassHeap.end(),
                     std::greater<HighsInt>());
    } else {
      list.push_back(p);
    }
  }

  // No pair marked, every pair examined on the next call.
  void reset(size_t numPairs) {
    flag.assign(numPairs, 0);
    list.clear();
    inpassHeap.clear();
    cursor = -1;
    fullScan = true;
  }
};

struct ComplPropagationQueue {
  std::shared_ptr<const ComplPairAdjacency> adj;
  ComplDirtyPairs cols;
  ComplDirtyPairs rows;
  // Every stack entry at a position >= this was pushed after the last call
  // that could clear dirty flags (propagateComplementarity, an adjacency
  // rebuild): the marks its bound change made are all still set, so undoing
  // it would mark nothing new and backtrack() skips its marks.  Set to
  // the stack size when such a call returns; lowered with the stack when it
  // shrinks (whatever is pushed above the new top comes after that call).
  HighsInt marksLivePos = 0;

  // Mark all column pairs incident to col; called from doChangeBound on any
  // actual column-bound mutation.
  void markCol(HighsInt col) {
    if (!adj) return;
    const ComplPairAdjacency& a = *adj;
    if (col < 0 || col >= a.num_col) return;
    const HighsInt start = a.colStart[col];
    const HighsInt end = a.colStart[col + 1];
    for (HighsInt i = start; i < end; ++i) cols.mark(a.colEntry[i]);
  }
  // Mark the row pairs a column-bound change can re-arm (lam pairs of the
  // column + pairs of every row the column appears in) / a row-bound change
  // can re-arm (pairs of that row).
  void markRowPairsForCol(HighsInt col) {
    if (!adj || adj->num_row_pairs == 0) return;
    const ComplPairAdjacency& a = *adj;
    if (col < 0 || col >= a.num_col) return;
    // the lam pairs of col, then the pairs of every row of col (markEntry)
    for (HighsInt i = a.markStart[col]; i < a.markStart[col + 1]; ++i)
      rows.mark(a.markEntry[i]);
  }
  void markRowPairsForRow(HighsInt row) {
    if (!adj || adj->num_row_pairs == 0) return;
    const ComplPairAdjacency& a = *adj;
    if (row < 0 || row >= a.num_row) return;
    for (HighsInt i = a.rowStart[row]; i < a.rowStart[row + 1]; ++i)
      rows.mark(a.rowEntry[i]);
  }

  // An adjacency built from the model's current pair vectors replaces the
  // old one: the dirty state described the old pair vectors, so it is
  // discarded and every pair is examined on the next call.
  void rebuilt(std::shared_ptr<const ComplPairAdjacency> built,
               HighsInt stackSize) {
    adj = std::move(built);
    cols.reset(adj->num_pairs);
    rows.reset(adj->num_row_pairs);
    marksLivePos = stackSize;
  }

  // The stack rules of marksLivePos.
  bool marksLive(HighsInt pos) const { return pos < marksLivePos; }
  void marksLiveFrom(HighsInt stackSize) { marksLivePos = stackSize; }
  void stackCleared() { marksLivePos = 0; }
  void stackShrunk(HighsInt size) {
    if (marksLivePos > size) marksLivePos = size;
  }

  // What a copy of the domain keeps: all of it, the shared adjacency and the
  // dirty state of the copied domain.
  static const ComplPropagationQueue& keptByCopy(
      const ComplPropagationQueue& other) {
    return other;
  }
};

}  // namespace bnb
}  // namespace beers

#endif  // BEERS_BNB_COMPL_PROPAGATION_QUEUE_H_
