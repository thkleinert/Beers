// Available under the MIT License; see LICENSE.
#include "lp_iface/pin/RatioTest.h"

#include <algorithm>
#include <cmath>

#include "lp_iface/LpSolverTypes.h"
#include "lp_iface/pin/DualState.h"

namespace pinlp {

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
  fAhat_.clear();
  fRatio_.clear();
  passStart_.clear();
  group_.clear();
  entering_ = -1;
  step_ = ratio_ = pivot_ = 0;
  passes_ = 0;
  const IndexedVector& row = *in.alphaRow;
  const double* const av = row.values();
  const int32_t* const idx = row.index();
  const int cnt = row.count();
  // Candidate arrays written in place (R4: no push_back per candidate).
  if (qIdx_.size() < size_t(cnt)) {
    const size_t cap = size_t(cnt) + size_t(cnt) / 2 + 16;
    qIdx_.resize(cap);
    qAhat_.resize(cap);
    qRatio_.resize(cap);
    qRelaxed_.resize(cap);
    qRange_.resize(cap);
  }
  int32_t* const qIdx = qIdx_.data();
  double* const qAhat = qAhat_.data();
  double* const qRatio = qRatio_.data();
  double* const qRelaxed = qRelaxed_.data();
  double* const qRange = qRange_.data();
  size_t nq = 0;
  double maxAbs = 0, sumAbs = 0;
  for (int a = 0; a < cnt; ++a) {
    const int j = idx[a];
    const double ahat = in.sign * av[j];
    sumAbs += std::fabs(ahat);
    const uint8_t s = in.status[j];
    double sgn;
    if (s == kVarLower) {
      if (ahat <= in.candidateTol) continue;
      sgn = 1;
    } else if (s == kVarUpper) {
      if (ahat >= -in.candidateTol) continue;
      sgn = -1;
    } else if (s == kVarFree) {
      if (std::fabs(ahat) <= in.candidateTol) continue;
      // freeHarris: a free column moves in the direction of ahat, so it
      // gets that side's Harris slack (the reference solver's free move);
      // without it its relaxed ratio is exact and a d_j = 0 free column
      // pins tMax at 0 (degenerate step, Harris group of exact ties only).
      sgn = in.freeHarris ? (ahat > 0 ? 1 : -1) : 0;
    } else {
      continue;
    }
    const double dj = in.d[j];
    const double r = dj / ahat;
    const double tolH = sgn == 0 ? 0.0 : in.harrisFactor * in.dualTol[j];
    const double rr = (dj + sgn * tolH) / ahat;
    const double range = in.upper[j] - in.lower[j];
    qIdx[nq] = j;
    qAhat[nq] = ahat;
    qRatio[nq] = r;
    qRelaxed[nq] = rr;
    qRange[nq] = range;
    ++nq;
    maxAbs = std::max(maxAbs, std::fabs(ahat));
  }
  numCandidates_ = int(nq);
  const double pivotMin = std::max(in.pivotAbs, in.pivotRel * maxAbs);
  double slope = in.slope;
  const double slopeTol = std::max(in.primalTol * (1 + sumAbs), in.flipKeep * in.slope);
  size_t qn = nq;
  for (;;) {
    if (qn == 0) return kNoCandidate;
    ++passes_;
    double tMax = kLpInf;
    for (size_t a = 0; a < qn; ++a) tMax = std::min(tMax, qRelaxed_[a]);
    // Group G = {r_j <= tMax}: moved to the front [0, gn).
    size_t gn = 0;
    double cap = 0;
    for (size_t a = 0; a < qn; ++a) {
      if (qRatio_[a] <= tMax) {
        if (a != gn) {
          std::swap(qIdx_[a], qIdx_[gn]);
          std::swap(qAhat_[a], qAhat_[gn]);
          std::swap(qRatio_[a], qRatio_[gn]);
          std::swap(qRelaxed_[a], qRelaxed_[gn]);
          std::swap(qRange_[a], qRange_[gn]);
        }
        cap += std::fabs(qAhat_[gn]) * qRange_[gn];
        ++gn;
      }
    }
    if (gn == 0) {
      // Only possible with NaN data; treat as the minimum relaxed ratio.
      return kRejected;
    }
    if (in.log) {
      std::fprintf(in.log, "  pass=%d slope=%.3e cap=%.3e tMax=%.3e G:", passes_, slope, cap, tMax);
      for (size_t a = 0; a < gn; ++a)
        std::fprintf(in.log, " %d(a=%.3g r=%.3g rg=%.3g)", qIdx_[a], qAhat_[a], qRatio_[a], qRange_[a]);
      std::fprintf(in.log, "\n");
    }
    if (slope - cap > slopeTol && passes_ < in.maxPasses) {
      slope -= cap;
      passStart_.push_back(flips_.size());
      for (size_t a = 0; a < gn; ++a) {
        flips_.push_back(qIdx_[a]);
        fAhat_.push_back(qAhat_[a]);
        fRatio_.push_back(qRatio_[a]);
      }
      // Remove G: move the tail [gn, qn) to the front.
      size_t k = 0;
      for (size_t a = gn; a < qn; ++a, ++k) {
        qIdx_[k] = qIdx_[a];
        qAhat_[k] = qAhat_[a];
        qRatio_[k] = qRatio_[a];
        qRelaxed_[k] = qRelaxed_[a];
        qRange_[k] = qRange_[a];
      }
      qn = k;
      continue;
    }
    // Entering: largest |ahat| in G; seeded tie-break within 10%.
    double best = 0;
    for (size_t a = 0; a < gn; ++a) best = std::max(best, std::fabs(qAhat_[a]));
    const double compareCap = in.finalCompareCap > 0 ? in.finalCompareCap : in.alphaBand > 0 ? 1.0 : 0.0;
    if (compareCap > 0 && !passStart_.empty()) {
      const double finalCompare = std::min(0.1 * maxAbs, compareCap);
      double tFinal = 0;
      if (in.alphaBand > 0)
        for (size_t a = 0; a < gn; ++a) tFinal = std::max(tFinal, qRatio_[a]);
      const double tKeep = in.alphaBand > 0 ? (1 - in.alphaBand) * tFinal : -kLpInf;
      if (best <= finalCompare) {
        // Walk back over the flipped groups, latest first.
        for (size_t g = passStart_.size(); g-- > 0;) {
          const size_t b = passStart_[g], e = g + 1 < passStart_.size() ? passStart_[g + 1] : flips_.size();
          double gb = 0, gr = -kLpInf;
          for (size_t a = b; a < e; ++a) {
            gb = std::max(gb, std::fabs(fAhat_[a]));
            gr = std::max(gr, fRatio_[a]);
          }
          // Groups are in increasing ratio order: once one is below the
          // band, every earlier one is too.
          if (gr < tKeep) break;
          if (gb <= finalCompare) continue;
          // Group g becomes the final group: rebuild G from it (the later
          // groups and the current G stay nonbasic at their bounds).
          qIdx_.assign(flips_.begin() + std::ptrdiff_t(b), flips_.begin() + std::ptrdiff_t(e));
          qAhat_.assign(fAhat_.begin() + std::ptrdiff_t(b), fAhat_.begin() + std::ptrdiff_t(e));
          qRatio_.assign(fRatio_.begin() + std::ptrdiff_t(b), fRatio_.begin() + std::ptrdiff_t(e));
          gn = e - b;
          flips_.resize(b);
          fAhat_.resize(b);
          fRatio_.resize(b);
          passStart_.resize(g);
          best = gb;
          ++fallbacks_;
          break;
        }
      }
    }
    if (best < pivotMin) return kRejected;
    size_t pick = gn;
    if (in.avoid) {
      double bestOther = 0;
      for (size_t a = 0; a < gn; ++a)
        if (!in.avoid[qIdx_[a]] && std::fabs(qAhat_[a]) >= 0.1 * best &&
            std::fabs(qAhat_[a]) >= pivotMin && std::fabs(qAhat_[a]) > bestOther) {
          bestOther = std::fabs(qAhat_[a]);
          pick = a;
        }
    }
    if (pick != gn) {
    } else if (in.tieBreak) {
      uint64_t bestKey = 0;
      int32_t bestNnz = 0;
      for (size_t a = 0; a < gn; ++a) {
        if (std::fabs(qAhat_[a]) < 0.9 * best || std::fabs(qAhat_[a]) < pivotMin) continue;
        const uint64_t key = mixHash(in.seed ^ (uint64_t(qIdx_[a]) * 0x9e3779b97f4a7c15ull));
        const int32_t nz = in.colNnz ? in.colNnz[qIdx_[a]] : 0;
        if (pick == gn || nz < bestNnz || (nz == bestNnz && key < bestKey)) {
          pick = a;
          bestKey = key;
          bestNnz = nz;
        }
      }
    } else {
      for (size_t a = 0; a < gn; ++a)
        if (std::fabs(qAhat_[a]) == best && (pick == gn || qIdx_[a] < qIdx_[pick])) pick = a;
    }
    entering_ = qIdx_[pick];
    pivot_ = qAhat_[pick];
    ratio_ = qRatio_[pick];
    step_ = std::max(ratio_, 0.0);
    // Members with r_j < t turn wrong-signed by the step (d_j - t ahat_j
    // changes sign; r_j < 0 already is): those are the ones the wrong-sign
    // cleanup must see (M2-review MED 5).
    for (size_t a = 0; a < gn; ++a)
      if (a != pick && qRatio_[a] < step_) group_.push_back(qIdx_[a]);
    return kEntering;
  }
}

}  // namespace pinlp
