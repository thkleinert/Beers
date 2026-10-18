// Append-only product-form eta file with O(1) truncation (spec section 5).
// Available under the MIT License; see LICENSE.
//
// B_t = B0 E_1 ... E_t, E_j = I + (eta_j - e_{p_j}) e_{p_j}^T.  Slots are
// numbered 1..t; slot j stores its pivot position and value separately and
// the off-pivot nonzeros in a SoA pool at [start[j-1], start[j]).  Every
// append takes a fresh serial from a process-wide monotone counter; slot 0
// carries the epoch serial.  truncate(t') zeroes the serials of the dropped
// slots, so a mark (t, serial) is valid iff slotSerial(t) == serial: any
// rewrite of a slot <= t would have needed a truncation below t first.
// After truncation the pool is reused from start[t'] on, so the live eta
// work E = start[t] is a function of the live state only.
//
// Row index (5.3): per-row singly linked lists over an append-only entry
// pool (slot, serial, value, next); appends link the off-pivot entries and
// the pivot entry.  An entry is live iff slot <= t and slotSerial[slot] ==
// serial.  It is maintained whenever enabled at reset (simplest: the
// decision which BTRAN path to use is then per call, from E, t and the
// rhs density).  Stale entries stay until the next reset; their count feeds
// the refactor trigger.
#ifndef LP_IFACE_PIN_ETA_FILE_H_
#define LP_IFACE_PIN_ETA_FILE_H_

#include <cstdint>
#include <vector>

#include "lp_iface/pin/IndexedVector.h"
#include "lp_iface/pin/Tolerances.h"

namespace pinlp {

class EtaFile {
 public:
  // New epoch: no slots; m = vector dimension (positions); rowIndex
  // enables the row-wise index.
  void reset(int m, bool rowIndex);

  int count() const { return t_; }
  int dim() const { return m_; }
  uint64_t serial(int t) const { return slotSerial_[size_t(t)]; }
  // Live off-pivot entries E (pool end of the live slots).
  int64_t liveEntries() const { return start_[size_t(t_)]; }
  int64_t rowIndexEntries() const { return int64_t(eSlot_.size()); }
  bool hasRowIndex() const { return rowIndex_; }
  int pivotPosition(int j) const { return pivotPos_[size_t(j)]; }
  double pivotValue(int j) const { return pivotVal_[size_t(j)]; }

  // Appends eta (position-indexed; p = pivot position).  Refuses (returns
  // false, nothing stored) when |eta[p]| < tol.updatePivot or not finite.
  bool append(int p, const IndexedVector& eta, const Tolerances& tol);
  // Drops slots above t (t <= count()).  O(count() - t).
  void truncate(int t);

  // x <- E_t^{-1} ... E_1^{-1} x (FTRAN pass, after the B0 solve).
  void applyForward(IndexedVector& x) const;
  // c <- E_1^{-T} ... E_t^{-T} c (BTRAN pass, before the B0^T solve).
  // useRowIndex selects the row-index path (requires hasRowIndex()).
  void applyBackward(IndexedVector& c, bool useRowIndex) const;

 private:
  void applyBackwardDot(IndexedVector& c) const;
  void applyBackwardRows(IndexedVector& c) const;

  int m_ = 0;
  int t_ = 0;
  bool rowIndex_ = false;
  // Per slot j (index j; slot 0 unused except serial): start has t+1
  // entries with start[0] = 0, slot j's pool range [start[j-1], start[j]).
  std::vector<int32_t> start_;
  std::vector<int32_t> pivotPos_;
  std::vector<double> pivotVal_;
  std::vector<uint64_t> slotSerial_;
  std::vector<int32_t> pIdx_;
  DoubleArray pVal_;
  // Row index.
  std::vector<int32_t> rowHead_;
  std::vector<int32_t> eSlot_, eNext_;
  std::vector<uint64_t> eSerial_;
  std::vector<double> eVal_;
  // Scratch for the row-index BTRAN (per slot accumulators).
  mutable std::vector<double> acc_;
};

// Process-wide monotone serial source (never 0).
uint64_t nextFactorSerial();

}  // namespace pinlp

#endif
