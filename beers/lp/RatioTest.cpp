// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

#include "beers/lp/RatioTest.h"

#include <algorithm>
#include <cmath>

#include "beers/lp/LpTypes.h"
#include "beers/lp/DualState.h"

namespace beers { namespace lp {

namespace {
inline uint64_t mixHash(uint64_t a) {
  a ^= a >> 33;
  a *= 0xff51afd7ed558ccdull;
  a ^= a >> 33;
  a *= 0xc4ceb9fe1a85ec53ull;
  a ^= a >> 33;
  return a;
}
}  // namespace

RatioTest::Result RatioTest::run(const Input& in) {
  flips_.clear();
  group_.clear();
  passed_.clear();
  entering_ = -1;
  step_ = ratio_ = pivot_ = 0;
  passes_ = 0;
  const IndexedVector& row = *in.alphaRow;
  const double* const av = row.values();
  const int32_t* const idx = row.index();
  const int cnt = row.count();
  // Candidate arrays written in place (no push_back per candidate).
  if (qIdx_.size() < size_t(cnt)) {
    const size_t cap = size_t(cnt) + size_t(cnt) / 2 + 16;
    qIdx_.resize(cap);
    qAhat_.resize(cap);
    qRatio_.resize(cap);
    qRelaxed_.resize(cap);
  }
  int32_t* const qIdx = qIdx_.data();
  double* const qAhat = qAhat_.data();
  double* const qRatio = qRatio_.data();
  double* const qRelaxed = qRelaxed_.data();
  size_t nq = 0;
  double maxAbs = 0, sumAbs = 0;
  for (int a = 0; a < cnt; ++a) {
    const int j = idx[a];
    const double ahat = in.sign * av[j];
    sumAbs += std::fabs(ahat);
    const uint8_t s = in.status[j];
    if (s == kVarLower) {
      if (ahat <= in.candidateTol) continue;
    } else if (s == kVarUpper) {
      if (ahat >= -in.candidateTol) continue;
    } else if (s == kVarFree) {
      if (std::fabs(ahat) <= in.candidateTol) continue;
    } else {
      continue;
    }
    qIdx[nq] = j;
    qAhat[nq] = ahat;
    qRatio[nq] = in.d[j] / ahat;
    ++nq;
    maxAbs = std::max(maxAbs, std::fabs(ahat));
  }
  numCandidates_ = int(nq);
  // Relaxed ratio of candidate a, computed when it enters a window (the
  // passes read it only there).  A free column's relaxed ratio is exact (no
  // Harris slack): a d_j = 0 free column pins tMax at 0 (degenerate step,
  // Harris group of exact ties only).
  auto relaxed = [&](size_t a) {
    const int j = qIdx[a];
    const uint8_t s = in.status[j];
    const double sgn = s == kVarLower ? 1.0 : s == kVarUpper ? -1.0 : 0.0;
    const double tolH = sgn == 0 ? 0.0 : in.harrisFactor * in.dualTol[j];
    return (in.d[j] + sgn * tolH) / qAhat[a];
  };
  const double pivotMin = std::max(in.pivotAbs, in.pivotRel * maxAbs);
  double slope = in.slope;
  const double slopeTol = in.primalTol * (1 + sumAbs);
  // The passes run on a window W of the remaining candidates: those with
  // r_j <= T.  Every remaining candidate outside W has rr_j >= r_j > T, so
  // a pass whose minimum relaxed ratio over W is at most T has the tMax and
  // the group G of a pass over every remaining candidate.  Otherwise (or
  // when W runs empty) T grows to the K-th smallest remaining ratio (K
  // doubling) and W is rebuilt, up to T = inf (W = every remaining
  // candidate).  A pass scans W in candidate order (the order of the row's
  // index), so G keeps that order.  A window that has served kSortAfter
  // passes is sorted by ratio (ties by position, NaN last) with the suffix
  // minima of the relaxed ratios: its remaining part is then a suffix, tMax
  // its suffix minimum and G its prefix with r_j <= tMax, sorted back to
  // candidate order.  A build of W costs O(nq), at most
  // log2(nq / kWindowMin) + 2 builds a run; a window costs at most
  // kSortAfter scans and one sort, O(|W| log |W|).
  if (removed_.size() < nq) removed_.resize(nq + nq / 2 + 16);
  std::fill(removed_.begin(), removed_.begin() + std::ptrdiff_t(nq), uint8_t(0));
  win_.clear();
  size_t wp = 0;  // sorted W: its remaining part is win_[wp, end)
  bool sortedWin = false;
  size_t winPasses = 0;  // passes served by the current window
  size_t remaining = nq;
  double tWin = -kLpInf;  // no window yet
  size_t want = kWindowMin;
  for (;;) {
    if (remaining == 0) return kNoCandidate;
    double tMax = kLpInf;
    bool winEmpty;
    if (sortedWin) {
      winEmpty = wp == win_.size();
      if (!winEmpty) tMax = sufMin_[wp];
    } else {
      // Drop the members the last pass removed; tMax over the rest.
      size_t k = 0;
      for (int32_t a : win_) {
        if (removed_[size_t(a)]) continue;
        win_[k++] = a;
        tMax = std::min(tMax, qRelaxed[a]);
      }
      win_.resize(k);
      winEmpty = k == 0;
    }
    if (winEmpty || !(tMax <= tWin)) {
      // Rebuild W from every remaining candidate.
      if (remaining <= kWindowFactor * want) {
        tWin = kLpInf;
      } else {
        scratch_.clear();
        for (size_t a = 0; a < nq; ++a)
          if (!removed_[a] && !std::isnan(qRatio[a])) scratch_.push_back(qRatio[a]);
        if (scratch_.size() <= want) {
          tWin = kLpInf;
        } else {
          std::nth_element(scratch_.begin(), scratch_.begin() + std::ptrdiff_t(want - 1), scratch_.end());
          tWin = scratch_[want - 1];
        }
        want *= 2;
      }
      win_.clear();
      wp = 0;
      sortedWin = false;
      winPasses = 0;
      tMax = kLpInf;
      for (size_t a = 0; a < nq; ++a) {
        if (removed_[a] || !(tWin == kLpInf || qRatio[a] <= tWin)) continue;
        win_.push_back(int32_t(a));
        qRelaxed[a] = relaxed(a);
        tMax = std::min(tMax, qRelaxed[a]);
      }
      // A finite T whose window cannot decide the pass grows again.
      if (tWin != kLpInf && !(tMax <= tWin)) continue;
    } else if (!sortedWin && winPasses >= kSortAfter) {
      std::sort(win_.begin(), win_.end(), [qRatio](int32_t x, int32_t y) {
        const double rx = qRatio[x], ry = qRatio[y];
        const bool nx = std::isnan(rx), ny = std::isnan(ry);
        if (nx || ny) return nx == ny ? x < y : ny;
        return rx < ry || (rx == ry && x < y);
      });
      sufMin_.resize(win_.size() + 1);
      sufMin_[win_.size()] = kLpInf;
      for (size_t k = win_.size(); k-- > 0;)
        sufMin_[k] = std::min(sufMin_[k + 1], qRelaxed[win_[k]]);
      wp = 0;
      sortedWin = true;
    }
    ++passes_;
    ++winPasses;
    // Group G = {r_j <= tMax} in candidate order.
    if (sortedWin) {
      size_t q = wp;
      while (q < win_.size() && qRatio[win_[q]] <= tMax) ++q;
      group_.assign(win_.begin() + std::ptrdiff_t(wp), win_.begin() + std::ptrdiff_t(q));
      wp = q;
      std::sort(group_.begin(), group_.end());
    } else {
      group_.clear();
      for (int32_t a : win_)
        if (qRatio[a] <= tMax) group_.push_back(a);
    }
    const size_t gn = group_.size();
    if (gn == 0) {
      // Only possible with NaN data; treat as the minimum relaxed ratio.
      return kRejected;
    }
    double cap = 0;
    for (int32_t a : group_) cap += std::fabs(qAhat[a]) * (in.upper[qIdx[a]] - in.lower[qIdx[a]]);
    if (slope - cap > slopeTol) {
      slope -= cap;
      for (int32_t a : group_) {
        flips_.push_back(qIdx[a]);
        removed_[size_t(a)] = 1;
      }
      remaining -= gn;
      group_.clear();
      continue;
    }
    // Entering: largest |ahat| in G; seeded tie-break within 10%.
    double best = 0;
    for (int32_t a : group_) best = std::max(best, std::fabs(qAhat[a]));
    if (best < pivotMin) {
      if (!in.passSmall) {
        group_.clear();
        return kRejected;
      }
      // Every member of G is below the threshold: all of them leave Q.
      for (int32_t a : group_) {
        passed_.push_back(qIdx[a]);
        removed_[size_t(a)] = 1;
      }
      remaining -= gn;
      group_.clear();
      if (remaining == 0) {
        passed_.clear();
        return kRejected;
      }
      continue;
    }
    size_t pick = gn;
    uint64_t bestKey = 0;
    int32_t bestNnz = 0;
    for (size_t g = 0; g < gn; ++g) {
      const int32_t a = group_[g];
      if (std::fabs(qAhat[a]) < 0.9 * best || std::fabs(qAhat[a]) < pivotMin) continue;
      const uint64_t key = mixHash(in.seed ^ (uint64_t(qIdx[a]) * 0x9e3779b97f4a7c15ull));
      const int32_t nz = in.colNnz ? in.colNnz[qIdx[a]] : 0;
      if (pick == gn || nz < bestNnz || (nz == bestNnz && key < bestKey)) {
        pick = g;
        bestKey = key;
        bestNnz = nz;
      }
    }
    const int32_t pa = group_[pick];
    entering_ = qIdx[pa];
    pivot_ = qAhat[pa];
    ratio_ = qRatio[pa];
    step_ = std::max(ratio_, 0.0);
    // Members with r_j < t turn wrong-signed by the step (d_j - t ahat_j
    // changes sign; r_j < 0 already is): those are the ones the wrong-sign
    // cleanup must see.  group_ is rewritten in place to column indices.
    size_t k = 0;
    for (size_t g = 0; g < gn; ++g) {
      const int32_t a = group_[g];
      if (g != pick && qRatio[a] < step_) group_[k++] = qIdx[a];
    }
    group_.resize(k);
    return kEntering;
  }
}

}}  // namespace beers::lp
