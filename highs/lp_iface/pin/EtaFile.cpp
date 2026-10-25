// Available under the MIT License; see LICENSE.
#include "lp_iface/pin/EtaFile.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <new>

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
  // The segments keep their place and capacity (like per-row vectors).
  for (int32_t i : rowTouched_) {
    RowSeg& seg = rowSeg_[size_t(i)];
    seg.len = seg.count = 0;
  }
  if (rowIndex_ && rowSeg_.size() < size_t(m)) rowSeg_.resize(size_t(m), RowSeg{0, 0, 0, 0});
  rowTouched_.clear();
  rowTruncated_ = false;
  rowUsed_ = 0;
  genNext_ = 1;
}

EtaFile::RowPool::~RowPool() { std::free(raw_); }

void EtaFile::RowPool::reserve(size_t n, size_t keep) {
  if (n <= capacity_) return;
  n = (n + 3) & ~size_t(3);
  void* raw = std::malloc(n * sizeof(RowEntry) + 64);
  if (!raw) throw std::bad_alloc();
  const uintptr_t aligned = (reinterpret_cast<uintptr_t>(raw) + 63) & ~uintptr_t(63);
  RowEntry* const p = reinterpret_cast<RowEntry*>(aligned);
  if (keep) std::memcpy(p, data_, keep * sizeof(RowEntry));
  std::free(raw_);
  raw_ = raw;
  data_ = p;
  capacity_ = n;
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
  if (rowIndex_ && genNext_ == UINT32_MAX) rebuildRows();
  const uint32_t gen = genNext_++;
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
      pushRow(i, j, gen, a);
    };
    if (eta.indexed()) {
      const int32_t* const idx = eta.index();
      for (int k = 0, n = eta.count(); k < n; ++k) put(idx[k]);
    } else {
      for (int i = 0, n = eta.dim(); i < n; ++i) put(i);
    }
    pushRow(p, j, gen, pv);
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
  slotGen_[size_t(j)] = gen;
  prefixP_[size_t(j)] = prefixP_[size_t(t_)] + int64_t(end);
  growth_[size_t(j)] = std::max(growth_[size_t(t_)], maxAbs / std::fabs(pv));
  t_ = j;
  return true;
}

void EtaFile::pushRow(int i, int32_t slot, uint32_t gen, double value) {
  RowSeg& seg = rowSeg_[size_t(i)];
  if (seg.count == 0) rowTouched_.push_back(i);
  ++seg.count;
  ++rowUsed_;
  // Dead tail: slots >= the new one (truncated) or stale generations; only
  // possible after a truncation since the reset.
  if (rowTruncated_) {
    const uint32_t* const g = slotGen_.data();
    const RowEntry* const row = pool_.data() + seg.begin;
    while (seg.len > 0) {
      const RowEntry& b = row[seg.len - 1];
      if (b.slot < slot && g[b.slot] == b.gen) break;
      --seg.len;
    }
  }
  if (seg.len == seg.cap) growRow(seg);
  pool_.data()[seg.begin + seg.len] = RowEntry{slot, gen, value};
  ++seg.len;
}

void EtaFile::growRow(RowSeg& seg) {
  const int32_t cap = seg.cap ? 2 * seg.cap : 4;
  const size_t need = size_t(poolEnd_) + size_t(cap);
  if (pool_.capacity() < need) pool_.reserve(std::max(need, 2 * pool_.capacity()), size_t(poolEnd_));
  RowEntry* const pool = pool_.data();
  if (seg.len) std::memcpy(pool + poolEnd_, pool + seg.begin, size_t(seg.len) * sizeof(RowEntry));
  seg.begin = poolEnd_;
  seg.cap = cap;
  poolEnd_ += cap;
}

void EtaFile::rebuildRows() {
  // Fresh lists of the live slots 1..t with generations 1..t (ascending
  // slots per row, no dead tails); the work counts are kept.
  for (int32_t i : rowTouched_) rowSeg_[size_t(i)].len = 0;
  auto put = [this](int i, int32_t slot, uint32_t gen, double value) {
    RowSeg& seg = rowSeg_[size_t(i)];
    if (seg.len == seg.cap) growRow(seg);
    pool_.data()[seg.begin + seg.len] = RowEntry{slot, gen, value};
    ++seg.len;
  };
  for (int j = 1; j <= t_; ++j) {
    const uint32_t gen = uint32_t(j);
    slotGen_[size_t(j)] = gen;
    for (int32_t e = start_[size_t(j) - 1], end = start_[size_t(j)]; e < end; ++e)
      put(pIdx_[size_t(e)], j, gen, pVal_[size_t(e)]);
    put(pivotPos_[size_t(j)], j, gen, pivotVal_[size_t(j)]);
  }
  genNext_ = uint32_t(t_) + 1;
  rowTruncated_ = false;
}

void EtaFile::growSlots(int j) {
  const size_t sz = std::max(size_t(j) + 1, start_.size() + start_.size() / 2 + 8);
  start_.resize(sz);
  pivotPos_.resize(sz);
  pivotVal_.resize(sz);
  slotSerial_.resize(sz);
  slotGen_.resize(sz);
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
  const uint32_t* const gen = slotGen_.data();
  const int t = t_;
  const RowSeg* const seg = rowSeg_.data();
  const RowEntry* const pool = pool_.data();
  for (int k = 0, n = c.count(); k < n; ++k) {
    const int i = cidx[k];
    const double ci = cv[i];
    if (ci == 0) continue;
    work += seg[i].count;
    for (const RowEntry *re = pool + seg[i].begin, *end = re + seg[i].len; re < end; ++re) {
      if (re->slot > t || gen[re->slot] != re->gen) break;
      acc[re->slot] += re->value * ci;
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
    work += seg[p].count;
    for (const RowEntry *re = pool + seg[p].begin, *end = re + seg[p].len; re < end; ++re) {
      if (re->slot >= j || gen[re->slot] != re->gen) break;
      acc[re->slot] += re->value * delta;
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
