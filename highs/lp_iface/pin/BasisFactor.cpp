// Available under the MIT License; see LICENSE.
#include "lp_iface/pin/BasisFactor.h"

#include <cstdlib>

#include <algorithm>
#include <cmath>

namespace pinlp {

namespace {
inline uint64_t tsc() {
#if defined(__x86_64__)
  uint32_t lo, hi;
  __asm__ __volatile__("rdtsc" : "=a"(lo), "=d"(hi));
  return (uint64_t(hi) << 32) | lo;
#else
  return 0;
#endif
}
constexpr int kMaxSpareEpochs = 8;
}  // namespace

void BasisFactor::setup(const LpData& lp, const Tolerances& tol, bool rowIndex) {
  anatomy_ = std::getenv("HBS_PIN_ETA_ANATOMY") != nullptr;
  lp_ = &lp;
  tol_ = tol;
  rowIndex_ = rowIndex;
  current_.reset();
  spare_.clear();
  const int m = lp.numRow();
  work_.setup(m, tol_.indexedFill);
  minorRowOfRow_.assign(size_t(m), -1);
  const int n = lp.numCol();
  headT_.assign(size_t(m), -1);
  posT_.assign(size_t(n + m), -1);
  stateValid_ = dirtyValid_ = false;
  cv_.setup(n, tol_.indexedFill);
  bRow_.setup(m, tol_.indexedFill);
  posStamp_.setup(m);
  cstats_ = CompactStats();
  for (auto& line : paths_)
    for (PathState& ps : line) ps = PathState();
}

int BasisFactor::liveEpochs() const {
  int n = current_ ? 1 : 0;
  for (const auto& e : spare_)
    if (e.use_count() > 1) ++n;
  return n;
}

std::shared_ptr<FactorEpoch> BasisFactor::obtainEpoch() {
  for (size_t a = 0; a < spare_.size(); ++a) {
    if (spare_[a].use_count() != 1) continue;
    std::shared_ptr<FactorEpoch> e = std::move(spare_[a]);
    spare_.erase(spare_.begin() + long(a));
    // Clear the structural map through the previous pivots only.
    for (int32_t j : e->varOfPivot) e->pivotOfVar[size_t(j)] = -1;
    e->varOfPivot.clear();
    return e;
  }
  auto e = std::make_shared<FactorEpoch>();
  e->pivotOfVar.assign(size_t(lp_->numCol()), -1);
  return e;
}

bool BasisFactor::refactor(int32_t* head, const double* rowLower,
                           const double* rowUpper,
                           std::vector<Replacement>* repaired) {
  const int n = lp_->numCol(), m = lp_->numRow();
  const uint64_t r0 = tsc();
  uint64_t rMinor = 0, rMaps = 0;
  ++rprof_.calls;
  accuracyFailure_ = deferredActivation_ = updateRejected_ = pivotRetry_ = false;
  etaWork_ = 0;
  clearCompactState();
  if (current_) {
    spare_.push_back(std::move(current_));
    current_.reset();
  }
  if (int(spare_.size()) > kMaxSpareEpochs) {
    // Drop references to epochs held by marks first (the marks keep them).
    for (size_t a = 0; a < spare_.size() && int(spare_.size()) > kMaxSpareEpochs;) {
      if (spare_[a].use_count() > 1)
        spare_.erase(spare_.begin() + long(a));
      else
        ++a;
    }
  }
  std::shared_ptr<FactorEpoch> ep = obtainEpoch();
  FactorEpoch& e = *ep;
  const int32_t* const cstart = lp_->colStart();
  const int32_t* const rindex = lp_->rowIndex();
  const double* const cval = lp_->colValue();
  const double threshold = raised_ ? tol_.pivotThresholdRaised : tol_.pivotThreshold;

  for (int attempt = 0; attempt < 2; ++attempt) {
    // Classify positions and rows.
    e.numCol = n;
    e.numRow = m;
    e.head0.assign(head, head + m);
    e.logicalPos.assign(size_t(m), -1);
    // Duplicate check without an (n + m) stamp: logicals through
    // logicalPos, structurals through a -2 mark in pivotOfVar (cleared via
    // varOfPivot, which lists the marked structurals until the pivot maps
    // overwrite it).
    for (int32_t j : e.varOfPivot) e.pivotOfVar[size_t(j)] = -1;
    // Sized m (an upper bound of k) and trimmed below: no push_back in the
    // loop.  pivotOfPos is reset here too (logical positions keep -1).
    e.varOfPivot.resize(size_t(m));
    posOfMinorCol_.resize(size_t(m));
    e.pivotOfPos.resize(size_t(m));
    bool bad = false;
    int32_t* const pov = e.pivotOfVar.data();
    int32_t* const lpos = e.logicalPos.data();
    int32_t* const vop = e.varOfPivot.data();
    int32_t* const pomc = posOfMinorCol_.data();
    int32_t* const pop = e.pivotOfPos.data();
    int nS = 0;
    for (int r = 0; r < m; ++r) {
      const int j = head[r];
      pop[r] = -1;
      if (unsigned(j) >= unsigned(n + m)) {
        bad = true;
        break;
      }
      if (j >= n) {
        if (lpos[j - n] >= 0) {
          bad = true;
          break;
        }
        lpos[j - n] = r;
      } else {
        if (pov[j] == -2) {
          bad = true;
          break;
        }
        pov[j] = -2;
        vop[nS] = j;
        pomc[nS] = r;
        ++nS;
      }
    }
    e.varOfPivot.resize(size_t(nS));
    posOfMinorCol_.resize(size_t(nS));
    if (bad) {
      spare_.push_back(std::move(ep));
      return false;
    }
    const int k = nS;
    e.k = k;
    e.rowTag.resize(size_t(m));
    e.slackPos.resize(size_t(m));
    e.numDeferred = 0;
    // Branch-free row split (the minor/slack pattern is irregular).
    rowOfMinorRow_.resize(size_t(m) + 1);
    {
      int32_t* const mrr = minorRowOfRow_.data();
      int32_t* const rmr = rowOfMinorRow_.data();
      int8_t* const tag = e.rowTag.data();
      int32_t* const sp = e.slackPos.data();
      int cnt = 0;
      for (int i = 0; i < m; ++i) {
        const int32_t lp = lpos[i];
        const int minor = lp < 0;
        mrr[i] = minor ? cnt : -2 - lp;  // slack rows spill to their position
        rmr[cnt] = i;
        cnt += minor;
        tag[i] = minor ? kRowMinor : kRowSlack;
        sp[i] = lp;
      }
      rowOfMinorRow_.resize(size_t(cnt));
    }
    if (rowLower && rowUpper) {
      for (int i = 0; i < m; ++i)
        if (lpos[i] >= 0 && rowLower[i] == -kLpInf && rowUpper[i] == kLpInf) {
          e.rowTag[size_t(i)] = kRowDeferred;
          e.slackPos[size_t(i)] = -1;
          minorRowOfRow_[size_t(i)] = -1;
          ++e.numDeferred;
        }
    }
    if (int(rowOfMinorRow_.size()) != k) {
      spare_.push_back(std::move(ep));
      return false;
    }
    // The minor is read straight from the CSC through the row map.
    mStart_.resize(size_t(k));
    mEnd_.resize(size_t(k));
    e.structuralNnz = 0;
    for (int c = 0; c < k; ++c) {
      const int j = head[posOfMinorCol_[size_t(c)]];
      mStart_[size_t(c)] = cstart[j];
      mEnd_[size_t(c)] = cstart[j + 1];
      e.structuralNnz += cstart[j + 1] - cstart[j];
    }
    const uint64_t rb0 = tsc();
    const bool full = e.minor.build(k, mStart_.data(), mEnd_.data(), rindex, cval,
                                    minorRowOfRow_.data(), tol_, threshold, ws_,
                                    &e.a21Col);
    const uint64_t rb1 = tsc();
    rMinor += rb1 - rb0;
    e.a21Nnz = int64_t(e.a21Col.target.size());
    if (!full) {
      if (attempt == 1) break;
      // Replace dependent structurals by logicals of the dependent rows.
      const auto& dc = e.minor.dependentCols();
      const auto& dr = e.minor.dependentRows();
      for (size_t d = 0; d < dc.size() && d < dr.size(); ++d) {
        const int r = posOfMinorCol_[size_t(dc[d])];
        const int32_t inserted = n + rowOfMinorRow_[size_t(dr[d])];
        if (repaired) repaired->push_back({r, head[r], inserted});
        head[r] = inserted;
      }
      continue;
    }
    // Pivot maps.
    e.posOfPivot.resize(size_t(k));
    e.varOfPivot.resize(size_t(k));
    e.rowOfPivot.resize(size_t(k));
    e.pivotOfRow.resize(size_t(m));
    const auto& colOfPiv = e.minor.colOfPivot();
    const auto& rowOfPiv = e.minor.rowOfPivot();
    for (int t = 0; t < k; ++t) {
      const int r = posOfMinorCol_[size_t(colOfPiv[size_t(t)])];
      e.posOfPivot[size_t(t)] = r;
      e.varOfPivot[size_t(t)] = head[r];
      e.pivotOfVar[size_t(head[r])] = t;
      e.rowOfPivot[size_t(t)] = rowOfMinorRow_[size_t(rowOfPiv[size_t(t)])];
      e.pivotOfPos[size_t(r)] = t;
    }
    const auto& pivOfRow = e.minor.pivotOfRow();
    for (int i = 0; i < m; ++i) {
      const int lr = minorRowOfRow_[size_t(i)];
      e.pivotOfRow[size_t(i)] = lr >= 0 ? pivOfRow[size_t(lr)] : -1;
    }
    // Row-wise A21 by logical position (counting sort of the spill).
    {
      const auto& sp = e.a21Col;
      const size_t nnz = sp.target.size();
      e.a21RowStart.assign(size_t(m) + 1, 0);
      int32_t* const rs = e.a21RowStart.data();
      for (size_t q = 0; q < nnz; ++q) ++rs[sp.target[q] + 1];
      for (int r = 0; r < m; ++r) rs[r + 1] += rs[r];
      e.a21RowPivot.resize(nnz);
      e.a21RowValue.resize(nnz);
      std::vector<int32_t>& next = mStart_;
      next.assign(e.a21RowStart.begin(), e.a21RowStart.end() - 1);
      const auto& pivOfCol = e.minor.pivotOfCol();
      for (int c = 0; c < k; ++c) {
        const int t = pivOfCol[size_t(c)];
        for (int32_t q = sp.start[size_t(c)]; q < sp.start[size_t(c) + 1]; ++q) {
          const int32_t p = next[size_t(sp.target[size_t(q)])]++;
          e.a21RowPivot[size_t(p)] = t;
          e.a21RowValue[size_t(p)] = sp.value[size_t(q)];
        }
      }
    }
    const uint64_t rRest0 = tsc();
    rMaps += rRest0 - rb1;
    e.compact = etaMode_ == EtaMode::kCompact ||
                (etaMode_ == EtaMode::kAuto &&
                 double(e.a21Nnz) >= compactShare * double(e.structuralNnz) && e.structuralNnz > 0);
    for (int32_t i : e.actRows) e.actOfRow[size_t(i)] = -1;
    e.actRows.clear();
    e.actStart.assign(1, 0);
    e.actVar.clear();
    e.actVal.clear();
    if (e.actOfRow.size() != size_t(m)) e.actOfRow.assign(size_t(m), -1);
    // The full file is reset in both modes: the B0 kernels of a compact
    // epoch (t = 0) apply it, and a recycled epoch may carry old slots.
    e.etas.reset(m, rowIndex_ && !e.compact);
    if (e.compact) e.cetas.reset(n);
    {
      // Build cost R (Addendum E1) in eta-entry units.
      const MinorFactor::Stats& st = e.minor.stats();
      rprof_.parts[0] += double(st.schurUpdates);
      rprof_.parts[1] += double(st.markowitzPivots);
      rprof_.parts[2] += double(st.singletonPivots);
      rprof_.parts[3] += double(st.densePivots);
      rprof_.parts[4] += double(e.structuralNnz);
      rprof_.parts[5] += double(m);
      e.buildWork = tol_.refactorWeightEntry * double(st.schurUpdates) +
                    tol_.refactorWeightPivot * double(st.markowitzPivots) +
                    tol_.refactorWeightSingleton * double(st.singletonPivots) +
                    tol_.refactorWeightDensePivot * double(st.densePivots) +
                    tol_.refactorWeightInput * double(e.structuralNnz) +
                    tol_.refactorWeightRow * double(m);
      // The recompute every rule refactor runs (one FTRAN + one BTRAN
      // through the fresh factor, PRICE over the nonbasic columns) and the
      // full verification pass it forces at the next Optimal claim.
      const double nnzA = double(lp_->colStart()[n]);
      const double ftran = double(e.minor.fill()) + double(e.a21Nnz) + double(m);
      const double recompute = 2 * ftran + (nnzA - double(e.structuralNnz)) + (nnzA + double(n) + double(m));
      rprof_.parts[6] += recompute;
      rprof_.parts[7] += e.buildWork;  // weighted build part
      e.buildWork += tol_.refactorWeightRecompute * recompute + tol_.refactorWeightRecomputeRow * double(m);
    }
    current_ = std::move(ep);
    if (e.compact) rebuildCompactState();
    ++builds_;
    buildFill_ += e.minor.fill();
    const uint64_t r1 = tsc();
    rprof_.cycles[0] += (rRest0 - r0) - rMinor - rMaps;
    rprof_.cycles[1] += rMinor;
    rprof_.cycles[2] += rMaps;
    rprof_.cycles[3] += r1 - rRest0;
    return true;
  }
  spare_.push_back(std::move(ep));
  return false;
}

inline void BasisFactor::scatterRhs(int i, double v, IndexedVector& out) {
  const FactorEpoch& e = *current_;
  const int t = e.pivotOfRow[size_t(i)];
  if (t >= 0)
    work_.add(t, v);
  else if (e.slackPos[size_t(i)] >= 0)
    out.add(e.slackPos[size_t(i)], -v);
}

void BasisFactor::finishColumn(IndexedVector& out, SolveClass cls) {
  const FactorEpoch& e = *current_;
  PathState* const ps = paths_[int(cls)];
  if (e.k) {
    e.minor.solveLower(work_, ps[0], tol_, pathMode_, ws_);
    if (anatomy_ && cls == SolveClass::kColumn) eprof_.spikeL += nonzeros(work_);
    e.minor.solveUpper(work_, ps[1], tol_, pathMode_, ws_);
    if (anatomy_ && cls == SolveClass::kColumn) {
      eprof_.spikeU += nonzeros(work_);
      ++eprof_.columnSolves;
    }
    noteMinor();
  }
  // x_S into positions, then x_L += A21 x_S over the compact copy.
  const int32_t* const posOfPivot = e.posOfPivot.data();
  const int32_t* const colOfPiv = e.minor.colOfPivot().data();
  const int32_t* const aStart = e.a21Col.start.data();
  const int32_t* const aTarget = e.a21Col.target.data();
  const double* const aValue = e.a21Col.value.data();
  const double* const w = work_.values();
  // Index maintenance only pays when the result stays sparse: bound the
  // result size by the touched x_S and their A21 lengths (O(count)).
  bool sparse = work_.indexed();
  if (sparse) {
    const int32_t* const idx = work_.index();
    int64_t bound = out.count();
    const int64_t limit = int64_t(tol_.indexedFill * out.dim());
    for (int a = 0, na = work_.count(); a < na && bound <= limit; ++a) {
      const int c = colOfPiv[idx[a]];
      bound += 1 + aStart[c + 1] - aStart[c];
    }
    sparse = bound <= limit;
  }
  if (sparse) {
    const int32_t* const idx = work_.index();
    for (int a = 0, na = work_.count(); a < na; ++a) {
      const int t = idx[a];
      const double wt = w[t];
      if (wt == 0) continue;
      out.add(posOfPivot[t], wt);
      const int c = colOfPiv[t];
      for (int32_t q = aStart[c], end = aStart[c + 1]; q < end; ++q)
        out.add(aTarget[q], aValue[q] * wt);
    }
  } else {
    // Dense result: accumulate without index maintenance.
    out.dropIndex();
    double* const ov = out.values();
    auto expand = [&](int t) {
      const double wt = w[t];
      if (wt == 0) return;
      ov[posOfPivot[t]] += wt;
      const int c = colOfPiv[t];
      for (int32_t q = aStart[c], end = aStart[c + 1]; q < end; ++q)
        ov[aTarget[q]] += aValue[q] * wt;
    };
    if (work_.indexed()) {
      const int32_t* const idx = work_.index();
      for (int a = 0, na = work_.count(); a < na; ++a) expand(idx[a]);
    } else {
      for (int t = 0, k = e.k; t < k; ++t) expand(t);
    }
  }
  work_.clear();
  {
    const uint64_t c0 = tsc();
    const int64_t w = e.etas.applyForward(out);
    eprof_.cycles += tsc() - c0;
    noteEtaWork(w, cls);
  }
  out.pack(tol_.drop);
}

void BasisFactor::solveColumn(const IndexedVector& rhs, IndexedVector& out,
                              SolveClass cls) {
  if (current_->compact && (current_->cetas.count() > 0 || !current_->actRows.empty())) {
    solveColumnCompact(rhs, out, cls);
    noteSolve(out, cls);
    return;
  }
  out.clear();
  work_.setDim(current_->k);
  const double* const v = rhs.values();
  if (rhs.indexed()) {
    const int32_t* const idx = rhs.index();
    for (int a = 0, na = rhs.count(); a < na; ++a)
      if (v[idx[a]] != 0) scatterRhs(idx[a], v[idx[a]], out);
  } else {
    for (int i = 0, m = rhs.dim(); i < m; ++i)
      if (v[i] != 0) scatterRhs(i, v[i], out);
  }
  finishColumn(out, cls);
  noteSolve(out, cls);
}

void BasisFactor::solveVariable(int j, IndexedVector& out, SolveClass cls) {
  const int n = lp_->numCol();
  if (current_->compact && (current_->cetas.count() > 0 || !current_->actRows.empty())) {
    if (j >= n) {
      bRow_.set(j - n, -1.0);
    } else {
      const int32_t* const cstart = lp_->colStart();
      const int32_t* const rindex = lp_->rowIndex();
      const double* const cval = lp_->colValue();
      for (int32_t q = cstart[j]; q < cstart[j + 1]; ++q) bRow_.add(rindex[q], cval[q]);
    }
    solveColumnCompact(bRow_, out, cls);
    bRow_.clear();
    noteSolve(out, cls);
    return;
  }
  out.clear();
  work_.setDim(current_->k);
  if (j >= n) {
    scatterRhs(j - n, -1.0, out);
  } else {
    const int32_t* const cstart = lp_->colStart();
    const int32_t* const rindex = lp_->rowIndex();
    const double* const cval = lp_->colValue();
    for (int32_t q = cstart[j]; q < cstart[j + 1]; ++q)
      scatterRhs(rindex[q], cval[q], out);
  }
  finishColumn(out, cls);
  noteSolve(out, cls);
}

void BasisFactor::solveRow(IndexedVector& c, IndexedVector& y, SolveClass cls) {
  if (current_->compact && (current_->cetas.count() > 0 || !current_->actRows.empty())) {
    solveRowCompact(c, y, cls);
    noteSolve(y, cls);
    return;
  }
  const FactorEpoch& e = *current_;
  const int m = lp_->numRow(), n = lp_->numCol();
  y.clear();
  // Eta pass first (B_t^T = E_t^T ... E_1^T B0^T).
  const EtaFile& etas = e.etas;
  if (etas.count()) {
    const bool rowPath =
        etas.hasRowIndex() && c.indexed() &&
        (double(etas.liveEntries()) > tol_.rowIndexEtaFactor * m ||
         etas.count() > tol_.rowIndexMinUpdates) &&
        double(c.count()) < tol_.rowIndexRhsDensity * m;
    const uint64_t c0 = tsc();
    const int64_t w = etas.applyBackward(c, rowPath);
    eprof_.cycles += tsc() - c0;
    noteEtaWork(w, cls);
  }
  work_.setDim(e.k);
  const int32_t* const pivotOfPos = e.pivotOfPos.data();
  const int32_t* const head0 = e.head0.data();
  const int32_t* const aStart = e.a21RowStart.data();
  const int32_t* const aPivot = e.a21RowPivot.data();
  const double* const aValue = e.a21RowValue.data();
  const double* const cv = c.values();
  auto gather = [&](int r) {
    const double v = cv[r];
    const int t0 = pivotOfPos[r];
    if (t0 >= 0) {
      work_.add(t0, v);
    } else {
      y.add(head0[r] - n, -v);
      for (int32_t q = aStart[r], end = aStart[r + 1]; q < end; ++q)
        work_.add(aPivot[q], aValue[q] * v);
    }
  };
  if (c.indexed()) {
    const int32_t* const idx = c.index();
    for (int a = 0, na = c.count(); a < na; ++a)
      if (cv[idx[a]] != 0) gather(idx[a]);
  } else {
    for (int r = 0; r < m; ++r)
      if (cv[r] != 0) gather(r);
  }
  PathState* const ps = paths_[int(cls)];
  if (e.k) {
    e.minor.solveUpperT(work_, ps[2], tol_, pathMode_, ws_);
    e.minor.solveLowerT(work_, ps[3], tol_, pathMode_, ws_);
    noteMinor();
  }
  const double* const w = work_.values();
  const int32_t* const rowOfPivot = e.rowOfPivot.data();
  if (work_.indexed()) {
    const int32_t* const idx = work_.index();
    for (int a = 0, na = work_.count(); a < na; ++a)
      if (w[idx[a]] != 0) y.add(rowOfPivot[idx[a]], w[idx[a]]);
  } else {
    for (int t = 0; t < e.k; ++t)
      if (w[t] != 0) y.add(rowOfPivot[t], w[t]);
  }
  work_.clear();
  c.clear();
  y.pack(tol_.drop);
  noteSolve(y, cls);
}

bool BasisFactor::update(int position, const IndexedVector& alphaCol) {
  if (current_->compact) {  // the entering variable is required
    updateRejected_ = true;
    return false;
  }
  sampleKappa();
  const int64_t s0 = current_->etas.liveEntries();
  if (!current_->etas.append(position, alphaCol, tol_)) {
    updateRejected_ = true;
    return false;
  }
  if (anatomy_) {
    ++eprof_.appends;
    eprof_.appended += current_->etas.liveEntries() - s0;
    eprof_.alphaNnz += nonzeros(alphaCol);
  }
  return true;
}

bool BasisFactor::exchange(int position, int q, IndexedVector& alpha,
                           double minRelPivot) {
  solveVariable(q, alpha, SolveClass::kColumn);
  double amax = 0;
  const double* const v = alpha.values();
  if (alpha.indexed()) {
    for (int a = 0; a < alpha.count(); ++a) amax = std::max(amax, std::fabs(v[alpha.index()[a]]));
  } else {
    for (int i = 0; i < alpha.dim(); ++i) amax = std::max(amax, std::fabs(v[i]));
  }
  if (std::fabs(v[position]) < minRelPivot * amax) return false;
  return update(position, q, alpha);
}

bool BasisFactor::rowNormsSquared(double* w) {
  if (!current_ || etaCount(*current_) != 0 || !current_->actRows.empty()) return false;
  const FactorEpoch& e = *current_;
  const int m = lp_->numRow();
  const int k = e.minor.rank();
  if (k != e.k) return false;
  constexpr int NB = MinorFactor::kSeedBlock;
  seedBlock_.assign(size_t(k) * NB, 0.0);
  double* const X = seedBlock_.data();
  const int32_t* const pivotOfPos = e.pivotOfPos.data();
  const int32_t* const aStart = e.a21RowStart.data();
  const int32_t* const aPivot = e.a21RowPivot.data();
  const double* const aValue = e.a21RowValue.data();
  // Row r of B^{-1} is y = B^{-T} e_r: a structural position (pivot t0)
  // puts e_{t0} into the minor's BTRAN; a logical position of row i gives
  // y_i = -1 and the minor rhs a21_i (its row of A on the basic
  // structurals).  ||y||^2 = (logical ? 1 : 0) + ||minor result||^2 (the
  // minor's rows map one to one onto rows).
  //
  // M4e: positions are processed in the order of the first pivot their
  // minor rhs touches (counting sort), so each block's U^T pass starts at
  // its smallest first pivot; a logical position without A21 entries needs
  // no solve (w = 1).  Each column's arithmetic is unchanged by the
  // blocking (solveTransposedBlock), so the weights are bitwise those of
  // positional blocks.
  seedKey_.resize(size_t(m));
  seedOrder_.resize(size_t(m));
  seedCount_.assign(size_t(k) + 2, 0);
  int32_t* const key = seedKey_.data();
  int32_t* const cnt = seedCount_.data();
  for (int r = 0; r < m; ++r) {
    const int t0 = pivotOfPos[r];
    int kr = t0;
    if (t0 < 0) {
      kr = k;  // no minor rhs
      for (int32_t q = aStart[r], end = aStart[r + 1]; q < end; ++q) kr = std::min(kr, int(aPivot[q]));
    }
    key[r] = kr;
    ++cnt[kr + 1];
  }
  for (int t = 0; t <= k; ++t) cnt[t + 1] += cnt[t];
  int32_t* const order = seedOrder_.data();
  for (int r = 0; r < m; ++r) order[cnt[key[r]]++] = r;
  // cnt[k] now = number of positions with a minor rhs (keys < k).
  const int solved = k > 0 ? cnt[k - 1] : 0;
  for (int a = solved; a < m; ++a) w[order[a]] = 1.0;  // logical, empty A21 row
  for (int a0 = 0; a0 < solved; a0 += NB) {
    const int nb = std::min(NB, solved - a0);
    double base[NB];
    for (int b = 0; b < NB; ++b) base[b] = 0;
    for (int b = 0; b < nb; ++b) {
      const int r = order[a0 + b];
      const int t0 = pivotOfPos[r];
      if (t0 >= 0) {
        X[size_t(t0) * NB + b] = 1.0;
      } else {
        base[b] = 1.0;
        for (int32_t q = aStart[r], end = aStart[r + 1]; q < end; ++q)
          X[size_t(aPivot[q]) * NB + b] += aValue[q];
      }
    }
    e.minor.solveTransposedBlock(X, key[order[a0]]);
    double acc[NB];
    for (int b = 0; b < NB; ++b) acc[b] = 0;
    for (int t = 0; t < k; ++t) {
      double* const xt = X + size_t(t) * NB;
      for (int b = 0; b < NB; ++b) {
        acc[b] += xt[b] * xt[b];
        xt[b] = 0;
      }
    }
    for (int b = 0; b < nb; ++b) w[order[a0 + b]] = base[b] + acc[b];
  }
  return true;
}

FactorMark BasisFactor::mark() const {
  FactorMark mk;
  if (!current_) return mk;
  mk.epoch = current_;
  mk.t = etaCount(*current_);
  mk.serial = etaSerial(*current_, mk.t);
  mk.epochId = etaSerial(*current_, 0);
  return mk;
}

bool BasisFactor::restore(const FactorMark& mk) {
  if (!mk.epoch || mk.t < 0) return false;
  FactorEpoch& me = *mk.epoch;
  if (mk.t > etaCount(me) || etaSerial(me, mk.t) != mk.serial ||
      etaSerial(me, 0) != mk.epochId)
    return false;
  const bool sameEpoch = mk.epoch == current_;
  if (!sameEpoch) {
    for (size_t a = 0; a < spare_.size(); ++a)
      if (spare_[a] == mk.epoch) {
        spare_.erase(spare_.begin() + long(a));
        break;
      }
    if (current_) spare_.push_back(std::move(current_));
    current_ = mk.epoch;
  }
  if (me.compact) {
    CompactEtaFile& ce = me.cetas;
    if (sameEpoch && stateValid_) {
      // Undo the dropped exchanges on the tracked header.
      for (int j = ce.count(); j > mk.t; --j) {
        const int p = ce.pivotPosition(j);
        const int32_t lv = ce.leaving(j), q = ce.entering(j);
        posT_[size_t(q)] = -1;
        posT_[size_t(lv)] = p;
        headT_[size_t(p)] = lv;
      }
      ce.truncate(mk.t);
      dirtyValid_ = false;
    } else {
      ce.truncate(mk.t);
      rebuildCompactState();
    }
  } else {
    me.etas.truncate(mk.t);
    clearCompactState();
  }
  updateRejected_ = pivotRetry_ = false;
  return true;
}

void BasisFactor::sampleKappa() {
  if (workPaused_) return;
  const int64_t S = storedS();
  if (S > 0) {
    const double k = double(etaWork_) / double(S);
    kappa_ = kappaInit_ ? (1 - tol_.kappaAlpha) * kappa_ + tol_.kappaAlpha * k : k;
    kappaInit_ = true;
  }
  etaWork_ = 0;
}

// Each slot also counts one unit (the per-slot test every pass pays), so
// S_t = entries + t and P_t = entry prefixes + t (t + 1) / 2: still exact
// integer functions of the slot state.
int64_t BasisFactor::nonzeros(const IndexedVector& v) {
  const double* const x = v.values();
  int64_t c = 0;
  if (v.indexed()) {
    for (int a = 0; a < v.count(); ++a) c += x[v.index()[a]] != 0;
  } else {
    for (int i = 0; i < v.dim(); ++i) c += x[i] != 0;
  }
  return c;
}

int64_t BasisFactor::storedS() const {
  if (!current_) return 0;
  const int64_t t = etaCount(*current_);
  return (current_->compact ? current_->cetas.storedS() : current_->etas.storedS()) + t;
}

int64_t BasisFactor::prefixP() const {
  if (!current_) return 0;
  const int64_t t = etaCount(*current_);
  return (current_->compact ? current_->cetas.prefixP() : current_->etas.prefixP()) + t * (t + 1) / 2;
}

double BasisFactor::growthMax() const {
  if (!current_) return 0;
  return current_->compact ? current_->cetas.growthMax() : current_->etas.growthMax();
}

double BasisFactor::costLhs() const {
  if (!current_) return 0;
  const int64_t t = etaCount(*current_);
  // t S_t - P_t exactly in integers (S_t, P_t are per-slot values).
  return kappa() * double(t * storedS() - prefixP());
}

bool BasisFactor::costDue(double fraction) const {
  if (!current_ || etaCount(*current_) < tol_.refactorMinUpdates) return false;
  return costLhs() >= fraction * costR();
}

RefactorReason BasisFactor::refactorReason() const {
  if (!current_) return RefactorReason::kUpdateCount;
  if (accuracyFailure_) return RefactorReason::kAccuracy;
  if (updateRejected_) return RefactorReason::kUpdateRejected;
  if (deferredActivation_) return RefactorReason::kDeferredActivation;
  if (pivotRetry_) return RefactorReason::kPivotRetry;
  const FactorEpoch& e = *current_;
  if (tol_.refactorPolicy == 1) {
    const int t = etaCount(e);
    if (t >= tol_.refactorMaxUpdates) return RefactorReason::kUpdateCount;
    const double base = double(e.minor.fill() + e.structuralNnz);
    if (double(etaLive(e)) > std::max(tol_.refactorMemoryFloor, tol_.refactorMemoryFactor * base))
      return RefactorReason::kMemory;
    if (!e.compact && e.etas.hasRowIndex() &&
        double(e.etas.rowIndexEntries()) >
            std::max(tol_.refactorMemoryFloor,
                     tol_.rowIndexPoolTrigger * (double(e.minor.fill()) + e.numRow)))
      return RefactorReason::kMemory;
    if (growthMax() > tol_.growthLimit) return RefactorReason::kGrowth;
    if (costDue(1.0)) return RefactorReason::kCost;
    return RefactorReason::kNone;
  }
  if (etaCount(e) >= tol_.maxUpdates) return RefactorReason::kUpdateCount;
  const double base = double(e.minor.fill() + e.structuralNnz);
  if (double(etaLive(e)) > tol_.workTrigger * base)
    return RefactorReason::kEtaWork;
  if (!e.compact && e.etas.hasRowIndex() &&
      double(e.etas.rowIndexEntries()) >
          tol_.rowIndexPoolTrigger * (double(e.minor.fill()) + e.numRow))
    return RefactorReason::kRowIndexPool;
  return RefactorReason::kNone;
}

// ---- compact etas (Addendum D) ---------------------------------------------

bool BasisFactor::activateDeferredRow(int i) {
  if (!current_ || !current_->compact) return false;
  FactorEpoch& e = *current_;
  if (i < 0 || i >= e.numRow || e.rowTag[size_t(i)] != kRowDeferred) return false;
  e.rowTag[size_t(i)] = kRowSlack;
  e.slackPos[size_t(i)] = e.logicalPos[size_t(i)];
  --e.numDeferred;
  e.actOfRow[size_t(i)] = int32_t(e.actRows.size());
  e.actRows.push_back(i);
  const int32_t* const rstart = lp_->rowStart();
  const int32_t* const cindex = lp_->colIndex();
  const double* const rval = lp_->rowValue();
  for (int32_t k = rstart[i]; k < rstart[i + 1]; ++k)
    if (e.pivotOfVar[size_t(cindex[k])] >= 0) {
      e.actVar.push_back(cindex[k]);
      e.actVal.push_back(rval[k]);
    }
  e.actStart.push_back(int32_t(e.actVar.size()));
  return true;
}

void BasisFactor::clearCompactState() {
  if (stateValid_)
    for (int32_t v : headT_)
      if (v >= 0) posT_[size_t(v)] = -1;
  stateValid_ = false;
  dirtyValid_ = false;
}

void BasisFactor::rebuildCompactState() {
  clearCompactState();
  const FactorEpoch& e = *current_;
  const int m = lp_->numRow();
  for (int r = 0; r < m; ++r) {
    headT_[size_t(r)] = e.head0[size_t(r)];
    posT_[size_t(e.head0[size_t(r)])] = r;
  }
  const CompactEtaFile& ce = e.cetas;
  for (int j = 1, t = ce.count(); j <= t; ++j) {
    const int p = ce.pivotPosition(j);
    posT_[size_t(ce.leaving(j))] = -1;
    posT_[size_t(ce.entering(j))] = p;
    headT_[size_t(p)] = ce.entering(j);
  }
  stateValid_ = true;
  dirtyValid_ = false;
}

void BasisFactor::ensureDirty() {
  if (dirtyValid_) return;
  const FactorEpoch& e = *current_;
  const CompactEtaFile& ce = e.cetas;
  dirtyPos_.clear();
  dirtySlot_.clear();
  posStamp_.reset();
  for (int j = ce.count(); j >= 1; --j) {
    const int p = ce.pivotPosition(j);
    if (posStamp_.marked(p)) continue;
    posStamp_.mark(p);
    if (headT_[size_t(p)] == e.head0[size_t(p)]) continue;
    dirtyPos_.push_back(p);
    dirtySlot_.push_back(j);
  }
  dirtyValid_ = true;
}

bool BasisFactor::update(int position, int q, const IndexedVector& alphaCol) {
  FactorEpoch& e = *current_;
  if (!e.compact) return update(position, alphaCol);
  sampleKappa();
  if (anatomy_) {
    ++eprof_.appends;
    eprof_.alphaNnz += nonzeros(alphaCol);
  }
  const uint64_t a0 = tsc();
  const double* const av = alphaCol.values();
  const double pv = av[position];
  if (!std::isfinite(pv) || std::fabs(pv) < tol_.updatePivot) {
    updateRejected_ = true;
    return false;
  }
  const int n = lp_->numCol();
  const int32_t* const head = headT_.data();
  const int32_t* const posT = posT_.data();
  CompactEtaFile& ce = e.cetas;
  ce.begin();
  const double drop = tol_.drop;
  int64_t etaCountNew = 0, patCountNew = 0;
  auto put = [&](int r) {
    const double a = av[r];
    if (r == position || !(std::fabs(a) >= drop)) return;
    const int32_t var = head[r];
    if (var >= n) return;
    ce.pushEta(var, a);
    ++etaCountNew;
  };
  if (alphaCol.indexed()) {
    ce.reserveEta(size_t(alphaCol.count()));
    const int32_t* const idx = alphaCol.index();
    for (int a = 0, c = alphaCol.count(); a < c; ++a) put(idx[a]);
  } else {
    // Dense alpha: visit the structural positions only (epoch structural
    // positions still holding their variable, then dirty positions).
    ensureDirty();
    ce.reserveEta(size_t(e.k) + dirtyPos_.size());
    const int32_t* const head0 = e.head0.data();
    for (int32_t r : e.posOfPivot)
      if (head[r] == head0[r]) put(r);
    for (int32_t r : dirtyPos_) put(r);
  }
  const int32_t lv = head[position];
  const int32_t* const rstart = lp_->rowStart();
  const int32_t* const cindex = lp_->colIndex();
  const double* const rval = lp_->rowValue();
  if (lv >= n) {
    const int i = lv - n;
    ce.reservePattern(size_t(rstart[i + 1] - rstart[i]));
    for (int32_t k = rstart[i]; k < rstart[i + 1]; ++k)
      if (posT[cindex[k]] >= 0) {
        ce.pushPattern(cindex[k], rval[k]);
        ++patCountNew;
      }
  }
  ce.endLeavePattern();
  if (q >= n) {
    const int i = q - n;
    const int32_t* const pov = e.pivotOfVar.data();
    ce.reservePattern(size_t(rstart[i + 1] - rstart[i]));
    for (int32_t k = rstart[i]; k < rstart[i + 1]; ++k)
      if (pov[cindex[k]] >= 0) {
        ce.pushPattern(cindex[k], rval[k]);
        ++patCountNew;
      }
  }
  ce.commit(position, lv, q, pv);
  posT_[size_t(lv)] = -1;
  posT_[size_t(q)] = position;
  headT_[size_t(position)] = q;
  dirtyValid_ = false;
  ++cstats_.appends;
  cstats_.etaEntries += etaCountNew;
  cstats_.patternEntries += patCountNew;
  cstats_.cycles[6] += tsc() - a0;
  return true;
}

void BasisFactor::solveColumnCompact(const IndexedVector& rhs, IndexedVector& out,
                                     SolveClass cls) {
  const FactorEpoch& e = *current_;
  const int n = lp_->numCol(), m = lp_->numRow();
  ++cstats_.compactColumns;
  uint64_t c0 = tsc();
  out.clear();
  work_.setDim(e.k);
  const double* const b = rhs.values();
  const int32_t* const pivotOfRow = e.pivotOfRow.data();
  if (rhs.indexed()) {
    const int32_t* const idx = rhs.index();
    for (int a = 0, na = rhs.count(); a < na; ++a) {
      const int i = idx[a];
      const int t = pivotOfRow[i];
      if (t >= 0 && b[i] != 0) work_.add(t, b[i]);
    }
  } else {
    for (int i = 0; i < m; ++i) {
      const int t = pivotOfRow[i];
      if (t >= 0 && b[i] != 0) work_.add(t, b[i]);
    }
  }
  PathState* const ps = paths_[int(cls)];
  if (e.k) {
    e.minor.solveLower(work_, ps[0], tol_, pathMode_, ws_);
    if (anatomy_ && cls == SolveClass::kColumn) eprof_.spikeL += nonzeros(work_);
    e.minor.solveUpper(work_, ps[1], tol_, pathMode_, ws_);
    if (anatomy_ && cls == SolveClass::kColumn) {
      eprof_.spikeU += nonzeros(work_);
      ++eprof_.columnSolves;
    }
    noteMinor();
  }
  IndexedVector& v = cv_;
  {
    const double* const w = work_.values();
    const int32_t* const varOfPivot = e.varOfPivot.data();
    if (work_.indexed()) {
      const int32_t* const idx = work_.index();
      for (int a = 0, na = work_.count(); a < na; ++a)
        if (w[idx[a]] != 0) v.add(varOfPivot[idx[a]], w[idx[a]]);
    } else {
      for (int t = 0; t < e.k; ++t)
        if (w[t] != 0) v.add(varOfPivot[t], w[t]);
    }
    work_.clear();
  }
  uint64_t c1 = tsc();
  cstats_.cycles[0] += c1 - c0;
  noteEtaWork(e.cetas.applyForward(v, b), cls);
  ensureDirty();
  c0 = tsc();
  cstats_.cycles[1] += c0 - c1;
  if (!v.indexed()) ++cstats_.vDense;
  // Expansion into positions.
  const double* const vv = v.values();
  const int32_t* const posT = posT_.data();
  const int32_t* const pivotOfVar = e.pivotOfVar.data();
  const int32_t* const colOfPiv = e.minor.colOfPivot().data();
  const int32_t* const aStart = e.a21Col.start.data();
  const int32_t* const aTarget = e.a21Col.target.data();
  const double* const aValue = e.a21Col.value.data();
  const int8_t* const tag = e.rowTag.data();
  const int32_t* const cstart = lp_->colStart();
  const int32_t* const rindex = lp_->rowIndex();
  const double* const cval = lp_->colValue();
  const bool vIndexed = v.indexed();
  const int32_t* const vIdx = v.index();
  const int vCount = vIndexed ? v.count() : n;
  // Pass 1: structural values, epoch logical rows over S_0 columns
  // (compact A21, written to every epoch slack position, also dirty ones),
  // current logical rows over structurals new in this epoch (full columns).
  // As in finishColumn, index maintenance only when a bound of the result
  // size fits the indexed fill; else raw accumulation (dense result).
  bool sparse = true;
  {
    int64_t bound = 0;
    const int64_t limit = int64_t(tol_.indexedFill * out.dim());
    for (int a = 0; a < vCount && bound <= limit; ++a) {
      const int c = vIndexed ? vIdx[a] : a;
      if (vv[c] == 0) continue;
      const int t0 = pivotOfVar[c];
      bound += 1 + (t0 >= 0 ? aStart[colOfPiv[t0] + 1] - aStart[colOfPiv[t0]] : cstart[c + 1] - cstart[c]);
    }
    sparse = bound <= limit;
  }
  if (!sparse) out.dropIndex();
  double* const ov = out.values();
  auto add = [&](int i, double x) {
    if (sparse)
      out.add(i, x);
    else
      ov[i] += x;
  };
  {
    for (int a = 0; a < vCount; ++a) {
      const int c = vIndexed ? vIdx[a] : a;
      const double val = vv[c];
      if (val == 0) continue;
      const int p = posT[c];
      if (p < 0) continue;  // cancelled leaving structural
      add(p, val);
      const int t0 = pivotOfVar[c];
      if (t0 >= 0) {
        const int cl = colOfPiv[t0];
        for (int32_t q = aStart[cl], end = aStart[cl + 1]; q < end; ++q) add(aTarget[q], aValue[q] * val);
      } else {
        for (int32_t q = cstart[c]; q < cstart[c + 1]; ++q) {
          const int i = rindex[q];
          const int pp = posT[n + i];
          if (pp >= 0 && tag[i] != kRowDeferred) add(pp, cval[q] * val);
        }
      }
    }
  }
  // Pass 2: a dirty position whose epoch variable was a logical received
  // that row's A21 product in pass 1: subtract it (row-wise A21 copy).
  {
    const int32_t* const rStart = e.a21RowStart.data();
    const int32_t* const rPivot = e.a21RowPivot.data();
    const double* const rValue = e.a21RowValue.data();
    const int32_t* const varOfPivot = e.varOfPivot.data();
    const int32_t* const head0 = e.head0.data();
    for (int32_t p : dirtyPos_) {
      if (head0[p] < n || rStart[p] == rStart[p + 1]) continue;
      double g = 0;
      for (int32_t q = rStart[p]; q < rStart[p + 1]; ++q) g += rValue[q] * vv[varOfPivot[rPivot[q]]];
      if (g != 0) out.add(p, -g);
    }
  }
  // Pass 3: activated rows (deferred at the refactor) over S_0 columns at
  // their epoch position while it still holds them.
  for (size_t a = 0; a < e.actRows.size(); ++a) {
    const int p = e.logicalPos[size_t(e.actRows[a])];
    if (headT_[size_t(p)] != e.head0[size_t(p)]) continue;
    double s = 0;
    for (int32_t q = e.actStart[a]; q < e.actStart[a + 1]; ++q)
      s += e.actVal[size_t(q)] * vv[e.actVar[size_t(q)]];
    out.add(p, s);
  }
  // Pass 4: logicals that entered in this epoch, over S_0 columns.
  {
    const CompactEtaFile& ce = e.cetas;
    const int32_t* const pVar = ce.patternVar();
    const double* const pVal = ce.patternValue();
    for (size_t d = 0; d < dirtyPos_.size(); ++d) {
      const int p = dirtyPos_[d];
      if (headT_[size_t(p)] < n) continue;
      const int j = dirtySlot_[d];
      double s = 0;
      for (int32_t q = ce.enterPatternBegin(j), end = ce.enterPatternEnd(j); q < end; ++q)
        s += pVal[q] * vv[pVar[q]];
      out.add(p, s);
    }
  }
  // Pass 5: - b on the current logical rows.
  auto minusB = [&](int i) {
    const double bi = b[i];
    if (bi == 0 || tag[i] == kRowDeferred) return;
    const int pp = posT[n + i];
    if (pp >= 0) out.add(pp, -bi);
  };
  if (rhs.indexed()) {
    const int32_t* const idx = rhs.index();
    for (int a = 0, na = rhs.count(); a < na; ++a) minusB(idx[a]);
  } else {
    for (int i = 0; i < m; ++i) minusB(i);
  }
  v.clear();
  out.pack(tol_.drop);
  cstats_.cycles[2] += tsc() - c0;
}

void BasisFactor::solveRowCompact(IndexedVector& c, IndexedVector& y, SolveClass cls) {
  const FactorEpoch& e = *current_;
  const int n = lp_->numCol(), m = lp_->numRow();
  ++cstats_.compactRows;
  uint64_t c0 = tsc();
  y.clear();
  ensureDirty();
  IndexedVector& tv = cv_;
  const double* const cv = c.values();
  const int32_t* const head = headT_.data();
  const int32_t* const head0 = e.head0.data();
  const int32_t* const aStart = e.a21RowStart.data();
  const int32_t* const aPivot = e.a21RowPivot.data();
  const double* const aValue = e.a21RowValue.data();
  const int32_t* const varOfPivot = e.varOfPivot.data();
  bool anyLogical = false;
  auto gather = [&](int r) {
    const double val = cv[r];
    if (val == 0) return;
    const int32_t var = head[r];
    if (var < n) {
      tv.add(var, val);
      return;
    }
    anyLogical = true;
    y.add(var - n, -val);
    if (head0[r] != var) return;  // entered logical: enter pattern below
    for (int32_t q = aStart[r], end = aStart[r + 1]; q < end; ++q)
      tv.add(varOfPivot[aPivot[q]], aValue[q] * val);
    const int32_t act = e.actOfRow[size_t(var - n)];
    if (act >= 0)
      for (int32_t q = e.actStart[size_t(act)]; q < e.actStart[size_t(act) + 1]; ++q)
        tv.add(e.actVar[size_t(q)], e.actVal[size_t(q)] * val);
  };
  if (c.indexed()) {
    const int32_t* const idx = c.index();
    for (int a = 0, na = c.count(); a < na; ++a) gather(idx[a]);
  } else {
    for (int r = 0; r < m; ++r) gather(r);
  }
  const int32_t* const pivotOfVar = e.pivotOfVar.data();
  {
    const CompactEtaFile& ce = e.cetas;
    const int32_t* const pVar = ce.patternVar();
    const double* const pVal = ce.patternValue();
    const int32_t* const posT = posT_.data();
    const int8_t* const tag = e.rowTag.data();
    const int32_t* const cstart = lp_->colStart();
    const int32_t* const rindex = lp_->rowIndex();
    const double* const cval = lp_->colValue();
    for (size_t d = 0; d < dirtyPos_.size(); ++d) {
      const int p = dirtyPos_[d];
      const int32_t var = head[p];
      if (var >= n) {
        const double cp = cv[p];
        if (cp == 0) continue;
        const int j = dirtySlot_[d];
        for (int32_t q = ce.enterPatternBegin(j), end = ce.enterPatternEnd(j); q < end; ++q)
          tv.add(pVar[q], pVal[q] * cp);
      } else if (anyLogical && pivotOfVar[var] < 0) {
        double s = 0;
        for (int32_t q = cstart[var]; q < cstart[var + 1]; ++q) {
          const int i = rindex[q];
          const int pp = posT[n + i];
          if (pp >= 0 && tag[i] != kRowDeferred) s += cval[q] * cv[pp];
        }
        if (s != 0) tv.add(var, s);
      }
    }
  }
  uint64_t c1 = tsc();
  cstats_.cycles[3] += c1 - c0;
  noteEtaWork(e.cetas.applyBackward(tv, y), cls);
  c0 = tsc();
  cstats_.cycles[4] += c0 - c1;
  work_.setDim(e.k);
  {
    const double* const tvv = tv.values();
    if (tv.indexed()) {
      const int32_t* const idx = tv.index();
      for (int a = 0, na = tv.count(); a < na; ++a) {
        const int var = idx[a];
        const int t0 = pivotOfVar[var];
        if (t0 >= 0 && tvv[var] != 0) work_.add(t0, tvv[var]);
      }
    } else {
      for (int var = 0; var < n; ++var) {
        const int t0 = pivotOfVar[var];
        if (t0 >= 0 && tvv[var] != 0) work_.add(t0, tvv[var]);
      }
    }
  }
  tv.clear();
  PathState* const ps = paths_[int(cls)];
  if (e.k) {
    e.minor.solveUpperT(work_, ps[2], tol_, pathMode_, ws_);
    e.minor.solveLowerT(work_, ps[3], tol_, pathMode_, ws_);
    noteMinor();
  }
  const double* const w = work_.values();
  const int32_t* const rowOfPivot = e.rowOfPivot.data();
  if (work_.indexed()) {
    const int32_t* const idx = work_.index();
    for (int a = 0, na = work_.count(); a < na; ++a)
      if (w[idx[a]] != 0) y.add(rowOfPivot[idx[a]], w[idx[a]]);
  } else {
    for (int t = 0; t < e.k; ++t)
      if (w[t] != 0) y.add(rowOfPivot[t], w[t]);
  }
  work_.clear();
  c.clear();
  y.pack(tol_.drop);
  cstats_.cycles[5] += tsc() - c0;
}

}  // namespace pinlp
