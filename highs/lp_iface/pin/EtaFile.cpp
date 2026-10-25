// Available under the MIT License; see LICENSE.
#include "lp_iface/pin/EtaFile.h"

#include <algorithm>
#include <atomic>
#include <cmath>

namespace pinlp {

// Process-unique eta-slot serials (lock-free atomic, safe from any thread,
// M11b): a factor mark never matches another factor's slot.
uint64_t nextFactorSerial() {
  static std::atomic<uint64_t> counter{1};
  return counter.fetch_add(1, std::memory_order_relaxed);
}

void EtaFile::reset(int m, bool rowIndex) {
  m_ = m;
  t_ = 0;
  rowIndex_ = rowIndex;
  // R50: the slot arrays keep their size (slots above t_ are never read:
  // marks are checked against count() and the slot-0 serial first), so
  // appends do not grow six vectors by one element each.
  if (start_.empty()) growSlots(0);
  start_[0] = 0;
  pivotPos_[0] = -1;
  pivotVal_[0] = 0.0;
  slotSerial_[0] = nextFactorSerial();
  prefixP_[0] = 0;
  growth_[0] = 0.0;
  if (rowIndex_) {
    if (rowList_.size() < size_t(m)) rowList_.resize(size_t(m));
    if (rowCount_.size() != size_t(m)) rowCount_.assign(size_t(m), 0);
    for (int32_t i : rowTouched_) {
      if (size_t(i) < rowList_.size()) rowList_[size_t(i)].clear();
      if (size_t(i) < rowCount_.size()) rowCount_[size_t(i)] = 0;
    }
  } else {
    for (int32_t i : rowTouched_) {
      if (size_t(i) < rowList_.size()) rowList_[size_t(i)].clear();
      if (size_t(i) < rowCount_.size()) rowCount_[size_t(i)] = 0;
    }
  }
  rowTouched_.clear();
  rowTruncated_ = false;
  rowUsed_ = 0;
}

bool EtaFile::append(int p, const IndexedVector& eta, const Tolerances& tol) {
  const double* const v = eta.values();
  const double pv = v[p];
  if (!std::isfinite(pv) || std::fabs(pv) < tol.updatePivot) return false;
  const int j = t_ + 1;
  if (start_.size() <= size_t(j)) growSlots(j);
  const int32_t begin = start_[size_t(t_)];
  const size_t room = size_t(begin) + size_t(eta.indexed() ? eta.count() : eta.dim());
  if (pIdx_.size() < room) {
    pIdx_.resize(room + room / 2);
    pVal_.resize(room + room / 2);
  }
  const uint64_t serial = nextFactorSerial();
  int32_t end = begin;
  double maxAbs = std::fabs(pv);
  const double drop = tol.drop;
  int32_t* const pIdx = pIdx_.data();
  double* const pVal = pVal_.data();
  if (rowIndex_) {
    auto put = [&](int i) {
      const double a = v[i];
      if (i == p || !(std::fabs(a) >= drop)) return;
      pIdx[end] = i;
      pVal[end] = a;
      ++end;
      maxAbs = std::max(maxAbs, std::fabs(a));
      pushRow(i, j, serial, a);
    };
    if (eta.indexed()) {
      const int32_t* const idx = eta.index();
      for (int k = 0, n = eta.count(); k < n; ++k) put(idx[k]);
    } else {
      for (int i = 0, n = eta.dim(); i < n; ++i) put(i);
    }
    pushRow(p, j, serial, pv);
  } else {
    auto put = [&](int i) {
      const double a = v[i];
      if (i == p || !(std::fabs(a) >= drop)) return;
      pIdx[end] = i;
      pVal[end] = a;
      ++end;
      maxAbs = std::max(maxAbs, std::fabs(a));
    };
    if (eta.indexed()) {
      const int32_t* const idx = eta.index();
      for (int k = 0, n = eta.count(); k < n; ++k) put(idx[k]);
    } else {
      for (int i = 0, n = eta.dim(); i < n; ++i) put(i);
    }
  }
  start_[size_t(j)] = end;
  pivotPos_[size_t(j)] = p;
  pivotVal_[size_t(j)] = pv;
  slotSerial_[size_t(j)] = serial;
  prefixP_[size_t(j)] = prefixP_[size_t(t_)] + int64_t(end);
  growth_[size_t(j)] = std::max(growth_[size_t(t_)], maxAbs / std::fabs(pv));
  t_ = j;
  return true;
}

void EtaFile::pushRow(int i, int32_t slot, uint64_t serial, double value) {
  std::vector<RowEntry>& row = rowList_[size_t(i)];
  if (rowCount_[size_t(i)] == 0) rowTouched_.push_back(i);
  ++rowCount_[size_t(i)];
  ++rowUsed_;
  // Dead tail: slots >= the new one (truncated) or stale serials; only
  // possible after a truncation since the reset.
  if (rowTruncated_) {
    const uint64_t* const ser = slotSerial_.data();
    while (!row.empty() && (row.back().slot >= slot || ser[row.back().slot] != row.back().serial)) row.pop_back();
  }
  row.push_back(RowEntry{slot, serial, value});
}

void EtaFile::growSlots(int j) {
  const size_t sz = std::max(size_t(j) + 1, start_.size() + start_.size() / 2 + 8);
  start_.resize(sz);
  pivotPos_.resize(sz);
  pivotVal_.resize(sz);
  slotSerial_.resize(sz);
  prefixP_.resize(sz);
  growth_.resize(sz);
}

void EtaFile::truncate(int t) {
  if (t < 0 || t >= t_) return;
  for (int j = t + 1; j <= t_; ++j) slotSerial_[size_t(j)] = 0;
  t_ = t;
  rowTruncated_ = true;
}

int64_t EtaFile::applyForward(IndexedVector& x) const {
  int64_t work = t_;  // one unit per slot visited
  double* const xv = x.values();
  const int32_t* const idx = pIdx_.data();
  const double* const val = pVal_.data();
  for (int j = 1; j <= t_; ++j) {
    const int p = pivotPos_[size_t(j)];
    double xp = xv[p];
    if (xp == 0) continue;
    xp /= pivotVal_[size_t(j)];
    xv[p] = xp;
    const int32_t b = start_[size_t(j) - 1], end = start_[size_t(j)];
    work += end - b;
    if (x.indexed()) {
      for (int32_t e = b; e < end; ++e) x.add(idx[e], -val[e] * xp);
    } else {
      // Dense result: no index to maintain (a cancelled entry becomes 0
      // instead of the index marker; the final pack drops both).
      for (int32_t e = b; e < end; ++e) xv[idx[e]] -= val[e] * xp;
    }
  }
  return work;
}

int64_t EtaFile::applyBackward(IndexedVector& c, bool useRowIndex) const {
  if (t_ == 0) return 0;
  if (useRowIndex && rowIndex_ && c.indexed()) return applyBackwardRows(c);
  return applyBackwardDot(c);
}

int64_t EtaFile::applyBackwardDot(IndexedVector& c) const {
  const double* const cv = c.values();
  const int32_t* const idx = pIdx_.data();
  const double* const val = pVal_.data();
  for (int j = t_; j >= 1; --j) {
    double s = 0;
    for (int32_t e = start_[size_t(j) - 1], end = start_[size_t(j)]; e < end; ++e)
      s += val[e] * cv[idx[e]];
    const int p = pivotPos_[size_t(j)];
    // R50: (0 - 0) / pivot is +-0, which set() does not store.
    if (cv[p] == 0 && s == 0) continue;
    const double nv = (cv[p] - s) / pivotVal_[size_t(j)];
    c.set(p, nv);
  }
  return int64_t(start_[size_t(t_)]) + t_;
}

int64_t EtaFile::applyBackwardRows(IndexedVector& c) const {
  // Same terms in the same order per accumulator as the linked-list form
  // (see the file comment); the work count is the linked-list traversal's.
  int64_t work = t_;
  if (acc_.size() < size_t(t_) + 1) acc_.resize(size_t(t_) + 1);
  double* const acc = acc_.data();
  for (int j = 1; j <= t_; ++j) acc[j] = 0;
  const double* const cv = c.values();
  const int32_t* const cidx = c.index();
  const uint64_t* const ser = slotSerial_.data();
  const int t = t_;
  const int32_t* const rowCount = rowCount_.data();
  const std::vector<RowEntry>* const lists = rowList_.data();
  for (int k = 0, n = c.count(); k < n; ++k) {
    const int i = cidx[k];
    const double ci = cv[i];
    if (ci == 0) continue;
    work += rowCount[i];
    for (const RowEntry& re : lists[i]) {
      if (re.slot > t || ser[re.slot] != re.serial) break;
      acc[re.slot] += re.value * ci;
    }
  }
  for (int j = t; j >= 1; --j) {
    const int p = pivotPos_[size_t(j)];
    const double old = cv[p];
    // R50: a zero pivot component with a zero accumulator gives nv = +-0
    // and delta = +-0 below (no write, no row pass): skipped before the
    // division (acc is a sum from +0.0, never -0.0).
    if (old == 0 && acc[j] == 0) continue;
    const double pv = pivotVal_[size_t(j)];
    const double nv = (old - (acc[j] - pv * old)) / pv;
    const double delta = nv - old;
    if (delta == 0) continue;
    c.set(p, nv);
    work += rowCount[p];
    for (const RowEntry& re : lists[p]) {
      if (re.slot >= j || ser[re.slot] != re.serial) break;
      acc[re.slot] += re.value * delta;
    }
  }
  return work;
}

// ---- CompactEtaFile -----------------------------------------------------

void CompactEtaFile::reset(int numCol) {
  n_ = numCol;
  t_ = 0;
  etaEnd_.assign(1, 0);
  lvPatEnd_.assign(1, 0);
  patEnd_.assign(1, 0);
  pivotPos_.assign(1, -1);
  leave_.assign(1, -1);
  enter_.assign(1, -1);
  pivotVal_.assign(1, 0.0);
  slotSerial_.assign(1, nextFactorSerial());
  prefixP_.assign(1, 0);
  growth_.assign(1, 0.0);
}

void CompactEtaFile::begin() {
  eCur_ = etaEnd_[size_t(t_)];
  pCur_ = lvCur_ = patEnd_[size_t(t_)];
}

void CompactEtaFile::reserveEta(size_t more) {
  const size_t need = size_t(eCur_) + more;
  if (eVar_.size() < need) {
    eVar_.resize(need + need / 2);
    eVal_.resize(need + need / 2);
  }
}

void CompactEtaFile::reservePattern(size_t more) {
  const size_t need = size_t(pCur_) + more;
  if (pVar_.size() < need) {
    pVar_.resize(need + need / 2);
    pVal_.resize(need + need / 2);
  }
}

void CompactEtaFile::commit(int p, int32_t lv, int32_t q, double pivot) {
  const int j = t_ + 1;
  if (etaEnd_.size() <= size_t(j)) {
    const size_t sz = size_t(j) + 1;
    etaEnd_.resize(sz);
    lvPatEnd_.resize(sz);
    patEnd_.resize(sz);
    pivotPos_.resize(sz);
    leave_.resize(sz);
    enter_.resize(sz);
    pivotVal_.resize(sz);
    slotSerial_.resize(sz);
    prefixP_.resize(sz);
    growth_.resize(sz);
  }
  double maxAbs = std::fabs(pivot);
  for (int32_t e = etaEnd_[size_t(t_)]; e < eCur_; ++e) maxAbs = std::max(maxAbs, std::fabs(eVal_.data()[e]));
  etaEnd_[size_t(j)] = eCur_;
  lvPatEnd_[size_t(j)] = lvCur_;
  patEnd_[size_t(j)] = pCur_;
  pivotPos_[size_t(j)] = p;
  leave_[size_t(j)] = lv;
  enter_[size_t(j)] = q;
  pivotVal_[size_t(j)] = pivot;
  slotSerial_[size_t(j)] = nextFactorSerial();
  prefixP_[size_t(j)] = prefixP_[size_t(t_)] + int64_t(eCur_) + int64_t(pCur_);
  growth_[size_t(j)] = std::max(growth_[size_t(t_)], maxAbs / std::fabs(pivot));
  t_ = j;
}

void CompactEtaFile::truncate(int t) {
  if (t < 0 || t >= t_) return;
  for (int j = t + 1; j <= t_; ++j) slotSerial_[size_t(j)] = 0;
  t_ = t;
}

int64_t CompactEtaFile::applyForward(IndexedVector& v, const double* b) const {
  int64_t work = t_;
  double* const vv = v.values();
  const int32_t* const eVar = eVar_.data();
  const double* const eVal = eVal_.data();
  const int32_t* const pVar = pVar_.data();
  const double* const pVal = pVal_.data();
  const int n = n_;
  for (int j = 1; j <= t_; ++j) {
    const int32_t lv = leave_[size_t(j)];
    double xp;
    if (lv < n) {
      xp = vv[lv];
    } else {
      xp = -b[lv - n];
      work += lvPatEnd_[size_t(j)] - patEnd_[size_t(j) - 1];
      for (int32_t e = patEnd_[size_t(j) - 1], end = lvPatEnd_[size_t(j)]; e < end; ++e)
        xp += pVal[e] * vv[pVar[e]];
    }
    if (xp == 0) continue;
    work += etaEnd_[size_t(j)] - etaEnd_[size_t(j) - 1];
    const double theta = xp / pivotVal_[size_t(j)];
    for (int32_t e = etaEnd_[size_t(j) - 1], end = etaEnd_[size_t(j)]; e < end; ++e)
      v.add(eVar[e], -eVal[e] * theta);
    if (lv < n) v.set(lv, 0.0);
    const int32_t q = enter_[size_t(j)];
    if (q < n) v.add(q, theta);
  }
  return work;
}

int64_t CompactEtaFile::applyBackward(IndexedVector& tv, IndexedVector& y) const {
  int64_t work = int64_t(etaEnd_[size_t(t_)]) + t_;
  double* const tvv = tv.values();
  const int32_t* const eVar = eVar_.data();
  const double* const eVal = eVal_.data();
  const int32_t* const pVar = pVar_.data();
  const double* const pVal = pVal_.data();
  const int n = n_;
  for (int j = t_; j >= 1; --j) {
    double s = 0;
    for (int32_t e = etaEnd_[size_t(j) - 1], end = etaEnd_[size_t(j)]; e < end; ++e)
      s += eVal[e] * tvv[eVar[e]];
    const int32_t q = enter_[size_t(j)];
    const double sigma = (q < n ? tvv[q] : 0.0) - s;
    const int32_t lv = leave_[size_t(j)];
    if (lv < n) {
      tv.set(lv, sigma / pivotVal_[size_t(j)]);
    } else if (sigma != 0) {
      const double f = sigma / pivotVal_[size_t(j)];
      work += lvPatEnd_[size_t(j)] - patEnd_[size_t(j) - 1];
      for (int32_t e = patEnd_[size_t(j) - 1], end = lvPatEnd_[size_t(j)]; e < end; ++e)
        tv.add(pVar[e], pVal[e] * f);
      y.add(lv - n, -f);
    }
  }
  return work;
}

}  // namespace pinlp
