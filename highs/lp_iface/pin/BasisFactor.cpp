// Available under the MIT License; see LICENSE.
#include "lp_iface/pin/BasisFactor.h"
#include "lp_iface/pin/PinTimers.h"

#include <cstdlib>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>

// Bounds of the per-epoch arrays (pivotOfRow, slackPos, rowTag, ... are
// sized to the epoch's numRow, which is smaller than the live row count
// after appends and than the shared scratch vectors (sized to the largest
// row count seen, growRows) after deletes; recycled epochs keep the larger
// capacity, so an overrun reads stale data instead of faulting).  Checked
// in debug builds and with -DPIN_BOUNDS_CHECK.
#if !defined(NDEBUG) || defined(PIN_BOUNDS_CHECK)
#define PIN_FACTOR_CHECK(cond, what)                                                     \
  do {                                                                                   \
    if (!(cond)) {                                                                       \
      std::fprintf(stderr, "pinlp: %s at %s:%d\n", what, __FILE__, __LINE__);          \
      std::abort();                                                                      \
    }                                                                                    \
  } while (0)
#else
#define PIN_FACTOR_CHECK(cond, what) \
  do {                               \
  } while (0)
#endif
#define PIN_ROW_CHECK(e, i)                                                                     \
  PIN_FACTOR_CHECK(size_t(i) < size_t((e).numRow) && (e).pivotOfRow.size() >= size_t((e).numRow), \
                   "epoch row out of range")

namespace pinlp {

namespace {
inline uint64_t tsc() { return pinTsc(); }
constexpr int kMaxSpareEpochs = 8;
}  // namespace

void BasisFactor::setup(const LpData& lp, const Tolerances& tol, bool rowIndex) {
  anatomy_ = std::getenv("HBS_PIN_ETA_ANATOMY") != nullptr;
  if (const char* e = std::getenv("HBS_PIN_FUSED_EXPAND")) fusedExpand_ = std::atoi(e) != 0;
  // Stress knob (R17): force the triangular solve path of every solve.
  if (const char* e = std::getenv("HBS_PIN_SOLVE_PATH")) {
    if (std::strcmp(e, "dense") == 0) pathMode_ = SolvePath::kDense;
    else if (std::strcmp(e, "hyper") == 0) pathMode_ = SolvePath::kHyper;
  }
  lp_ = &lp;
  cur_ = &lp;
  maxRows_ = 0;
  layout_ = RowLayout();
  headFKey_ = HeadKey();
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
  ftShadowOn_ = ftShadowOn_ || std::getenv("HBS_PIN_FT_SHADOW") != nullptr;
  ftWork_.setup(m + 64, tol_.indexedFill);
  ftSpike_.setup(m + 64, tol_.indexedFill);
  ftEta_.setup(m + 64, tol_.indexedFill);
  ftSpikeVar_ = -1;
  ftAutoNext_ = false;
  ftAvgInit_[0] = ftAvgInit_[1] = false;
  epc_ = EpochCounters();
  ftShadowSkip_ = ftShadowBackoff_ = 0;
  // ftStats_ accumulate over the object lifetime (a model reload calls setup again).
  ftPath_[0] = ftPath_[1] = PathState();
  for (auto& line : paths_)
    for (PathState& ps : line) ps = PathState();
  growRows(m);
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
  // M9: the new epoch is built on the live LP (row events since the last
  // build are absorbed here: compaction of deleted rows, appended rows join).
  lp_ = cur_;
  dinv_.valid = false;
  growRows(cur_->numRow());
  const int n = lp_->numCol(), m = lp_->numRow();
  const uint64_t r0 = tsc();
  uint64_t rMinor = 0, rMaps = 0;
  ++rprof_.calls;
  if (ftMode_ == FtMode::kAuto && current_) ftDecide(*current_);
  lastEndedFt_ = current_ && current_->ft;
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
      lp_ = current_ ? &current_->lpv : cur_;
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
      lp_ = current_ ? &current_->lpv : cur_;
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
      e.a21Pivots.clear();
      for (int t = 0; t < k; ++t) {
        const int c = colOfPiv[size_t(t)];
        if (sp.start[size_t(c) + 1] > sp.start[size_t(c)]) e.a21Pivots.push_back(t);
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
    {
      // Forrest-Tomlin epochs (Addendum F): no deferred rows (their
      // components are never produced) and a full-rank minor.
      const bool ftOk = e.numDeferred == 0 && e.minor.rank() == k;
      // R11: before the first decision (no ratio sample yet) a large
      // minor starts in FT: PFI epochs there store dense alpha columns
      // (co-100: 21k entries per update, eta-work refactor every ~57
      // updates) and the sampled start (shadow, backoff) spends the first
      // epochs of a short run in PFI.  The rule may leave FT as usual.
      const bool ftFirst = ftMode_ == FtMode::kAuto && !ftAvgInit_[0] && !ftAvgInit_[1] &&
                           tol_.ftLargeMinor > 0 && k >= tol_.ftLargeMinor;
      e.ft = ftOk && (ftMode_ == FtMode::kOn || (ftMode_ == FtMode::kAuto && (ftAutoNext_ || ftFirst)));
      e.ftAltCompact = e.compact;
      if (e.ft) e.compact = true;
      // kAuto: PFI epochs sample the shadow structure (F5 ratio) unless
      // the backoff pauses it.
      const bool sample = ftMode_ == FtMode::kAuto && !e.ft && ftShadowSkip_ == 0 &&
                          epc_.samples < tol_.ftAutoMinUpdates;
      if (ftMode_ == FtMode::kAuto && !e.ft && ftShadowSkip_ > 0) --ftShadowSkip_;
      e.ftShadow = ftOk && !e.ft && (ftShadowOn_ || sample);
      if (e.ft || e.ftShadow)
        e.ftu.reset(e.minor, e.pivotOfPos.data(), m, n);
      else
        e.ftu.deactivate();
      ++ftStats_.epochs;
      ftStats_.ftEpochs += e.ft;
    }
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
      e.buildCost = e.buildWork;
      e.buildWork += tol_.refactorWeightRecompute * recompute + tol_.refactorWeightRecomputeRow * double(m);
    }
    e.lpv = *cur_;
    current_ = std::move(ep);
    lp_ = &current_->lpv;
    layout_.valid = false;
    // Factor-space header of the fresh epoch (M9 layout translation).
    setHeadF(e.head0.data(), m);
    if (e.compact && !e.ft) rebuildCompactState();
    ++builds_;
    buildFill_ += e.minor.fill();
    if (denseRows_ > 0 && m <= denseRows_ && !e.ft && !e.compact && e.numDeferred == 0) buildDense();
    const uint64_t r1 = tsc();
    rprof_.cycles[0] += (rRest0 - r0) - rMinor - rMaps;
    rprof_.cycles[1] += rMinor;
    rprof_.cycles[2] += rMaps;
    rprof_.cycles[3] += r1 - rRest0;
    return true;
  }
  spare_.push_back(std::move(ep));
  lp_ = current_ ? &current_->lpv : cur_;
  return false;
}

inline void BasisFactor::scatterRhs(int i, double v, IndexedVector& out) {
  const FactorEpoch& e = *current_;
  PIN_ROW_CHECK(e, i);
  const int t = e.pivotOfRow[size_t(i)];
  if (t >= 0)
    work_.add(t, v);
  else if (e.slackPos[size_t(i)] >= 0)
    out.add(e.slackPos[size_t(i)], -v);
}

void BasisFactor::finishColumn(IndexedVector& out, SolveClass cls) {
  const FactorEpoch& e = *current_;
  PathState* const ps = paths_[int(cls)];
  const uint64_t m0 = tsc();
  uint64_t m1 = m0, m2 = m0;
  if (e.k) {
    e.minor.solveLower(work_, ps[0], tol_, pathMode_, ws_);
    if (anatomy_ && cls == SolveClass::kColumn) eprof_.spikeL += nonzeros(work_);
    m1 = tsc();
    e.minor.solveUpper(work_, ps[1], tol_, pathMode_, ws_);
    m2 = tsc();
    if (anatomy_ && cls == SolveClass::kColumn) {
      eprof_.spikeU += nonzeros(work_);
      ++eprof_.columnSolves;
    }
    noteMinor();
  }
  eprof_.minorCycles[0] += m1 - m0;
  eprof_.minorCycles[1] += m2 - m1;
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
  eprof_.minorCycles[2] += tsc() - m2;
}

void BasisFactor::solveColumnE(const IndexedVector& rhs, IndexedVector& out,
                               SolveClass cls) {
  if (current_->ft && current_->ftu.count() > 0) {
    solveColumnFt(rhs, out, cls, -1);
    noteSolve(out, cls);
    return;
  }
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
    // Epoch rows only (rhs may be a scratch vector of a larger dimension).
    for (int i = 0, m = std::min(rhs.dim(), current_->numRow); i < m; ++i)
      if (v[i] != 0) scatterRhs(i, v[i], out);
  }
  finishColumn(out, cls);
  noteSolve(out, cls);
}

void BasisFactor::solveVariableE(int j, IndexedVector& out, SolveClass cls) {
  const int n = lp_->numCol();
  if (current_->ft && current_->ftu.count() > 0) {
    if (j >= n) {
      bRow_.set(j - n, -1.0);
    } else {
      const int32_t* const cstart = lp_->colStart();
      const int32_t* const rindex = lp_->rowIndex();
      const double* const cval = lp_->colValue();
      for (int32_t q = cstart[j]; q < cstart[j + 1]; ++q) bRow_.add(rindex[q], cval[q]);
    }
    solveColumnFt(bRow_, out, cls, j);
    bRow_.clear();
    noteSolve(out, cls);
    return;
  }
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

void BasisFactor::solveRowE(IndexedVector& c, IndexedVector& y, SolveClass cls) {
  if (current_->ft && current_->ftu.count() > 0) {
    solveRowFt(c, y, cls);
    noteSolve(y, cls);
    return;
  }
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
    const uint64_t m0 = tsc();
    e.minor.solveUpperT(work_, ps[2], tol_, pathMode_, ws_);
    const uint64_t m1 = tsc();
    e.minor.solveLowerT(work_, ps[3], tol_, pathMode_, ws_);
    eprof_.minorCycles[3] += m1 - m0;
    eprof_.minorCycles[4] += tsc() - m1;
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
  if (dinv_.valid) return denseUpdate(position, alphaCol);
  // Untranslated (no entering variable to map): refused while rows were
  // appended or deleted since the epoch was built (the caller refactors).
  if (ensureLayout()) {
    ++lstats_.blockRejects;
    updateRejected_ = true;
    return false;
  }
  return updateFullE(position, alphaCol);
}

bool BasisFactor::updateFullE(int position, const IndexedVector& alphaCol) {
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
  {
    // Entering variable unknown here (the three-argument update records it).
    FactorEpoch& e = *current_;
    const int t = etaCount(e);
    if (int(e.slotPos.size()) <= t) {
      e.slotPos.resize(size_t(t) + 16, -1);
      e.slotEnter.resize(size_t(t) + 16, -1);
    }
    e.slotPos[size_t(t)] = position;
    e.slotEnter[size_t(t)] = -1;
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
  if (dinv_.valid) {
    const int m = dinv_.m;
    const double* const a = dinv_.a.data();
    for (int p = 0; p < m; ++p) w[p] = 0;
    for (int i = 0; i < m; ++i) {
      const double* const col = a + size_t(i) * size_t(m);
      for (int p = 0; p < m; ++p) w[p] += col[p] * col[p];
    }
    return true;
  }
  if (!current_ || etaCount(*current_) != 0 || !current_->actRows.empty()) return false;
  if (ensureLayout()) return false;  // M9: the block-diagonal seeding runs on the epoch's rows only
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
  if (dinv_.valid && dinv_.updates > 0) return mk;  // R50: not restorable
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
  // R50: a valid mark of a dense epoch has t = 0 (mark() refuses after a
  // dense update): the epoch's sparse factor is that state.
  dinv_.valid = false;
  const bool sameEpoch = mk.epoch == current_;
  if (!sameEpoch) {
    for (size_t a = 0; a < spare_.size(); ++a)
      if (spare_[a] == mk.epoch) {
        spare_.erase(spare_.begin() + long(a));
        break;
      }
    if (current_) spare_.push_back(std::move(current_));
    current_ = mk.epoch;
    lp_ = &current_->lpv;
  }
  layout_.valid = false;
  if (me.ft) {
    me.ftu.truncate(mk.t);
    me.cetas.truncate(mk.t);
    clearCompactState();
    updateRejected_ = pivotRetry_ = false;
    return true;
  } else if (me.ftShadow) {
    if (me.ftu.count() >= mk.t)
      me.ftu.truncate(mk.t);
    else
      me.ftShadow = false;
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
  if (current_->ft) return current_->ftu.storedS() + current_->cetas.storedS() + t;
  return (current_->compact ? current_->cetas.storedS() : current_->etas.storedS()) + t;
}

int64_t BasisFactor::prefixP() const {
  if (!current_) return 0;
  const int64_t t = etaCount(*current_);
  if (current_->ft)
    return current_->ftu.prefixP() + current_->cetas.prefixP() + t * (t + 1) / 2;
  return (current_->compact ? current_->cetas.prefixP() : current_->etas.prefixP()) + t * (t + 1) / 2;
}

double BasisFactor::growthMax() const {
  if (!current_) return 0;
  if (current_->ft) return current_->ftu.multMax();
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

bool BasisFactor::extendPastCap(int t) const {
  // R11 (Tolerances::refactorExtend): a nohalve Forrest-Tomlin or full PFI
  // epoch runs past the update cap until the cost rule is due or
  // extendMaxUpdates.
  if (tol_.refactorPolicy != 2 || tol_.refactorExtend <= 0 || !current_) return false;
  const FactorEpoch& e = *current_;
  const bool kind = e.ft || (tol_.refactorExtend >= 2 && !e.compact) || tol_.refactorExtend >= 3;
  return kind && e.buildCost >= tol_.extendMinBuild &&
         t < tol_.extendMaxUpdates && !costDue(1.0);
}

RefactorReason BasisFactor::refactorReason() const {
  if (!current_) return RefactorReason::kUpdateCount;
  if (accuracyFailure_) return RefactorReason::kAccuracy;
  if (updateRejected_) return RefactorReason::kUpdateRejected;
  if (deferredActivation_) return RefactorReason::kDeferredActivation;
  if (pivotRetry_) return RefactorReason::kPivotRetry;
  if (dinv_.valid) return dinv_.updates >= denseMaxUpdates_ ? RefactorReason::kUpdateCount : RefactorReason::kNone;
  const FactorEpoch& e = *current_;
  if (e.ft && e.ftu.count() > 0) {
    // F4: bordering growth, dead base entries, stability.
    const MinorUpdate& f = e.ftu;
    const int k0 = f.baseDim();
    const double base = double(e.minor.fill() + e.structuralNnz);
    const double dr = f.detRatio();
    if (f.borderedRows() > std::max(32, k0 / 4) || double(f.deadEntries()) > tol_.ftDeadFraction * base ||
        f.multMax() > tol_.ftMultLimit || dr < 1.0 / tol_.ftDetRange || dr > tol_.ftDetRange)
      return RefactorReason::kFtLimit;
  }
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
  {
    const int t = etaCount(e);
    if (t >= tol_.maxUpdates && !extendPastCap(t))
      return t > tol_.maxUpdates && t < tol_.extendMaxUpdates ? RefactorReason::kCost
                                                              : RefactorReason::kUpdateCount;
  }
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
  if (ensureLayout()) return false;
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

bool BasisFactor::updateE(int position, int q, const IndexedVector& alphaCol) {
  FactorEpoch& e = *current_;
  static const bool dbgCheck = std::getenv("HBS_PIN_FT_CHECK") != nullptr;
  if (dbgCheck) {
    const bool ok = e.ft ? updateFt(position, q, alphaCol) : updateCompactOrFull(position, q, alphaCol);
    if (ok) {
      WorkPause wp(*this);
      IndexedVector chk;
      chk.setup(lp_->numRow());
      solveVariableE(q, chk, SolveClass::kOther);
      double err = 0;
      for (int r = 0; r < chk.dim(); ++r) err = std::max(err, std::fabs(chk[r] - (r == position ? 1.0 : 0.0)));
      double& worst = ftCheckWorst_[e.ft ? 1 : 0];
      if (err > worst * 10 || err > 1e-6) {
        worst = std::max(worst, err);
        std::fprintf(stderr, "pin-ft-check ft=%d t=%d err=%.3g pivot=%.3g\n", int(e.ft), numUpdates(), err,
                     alphaCol.values()[position]);
      }
    }
    return ok;
  }
  return e.ft ? updateFt(position, q, alphaCol) : updateCompactOrFull(position, q, alphaCol);
}

bool BasisFactor::updateCompactOrFull(int position, int q, const IndexedVector& alphaCol) {
  FactorEpoch& e = *current_;
  const int64_t s0 = etaLive(e);
  const bool ok = e.compact ? updateCompact(position, q, alphaCol) : updateFullE(position, alphaCol);
  if (!ok) return ok;
  const bool autoMode = ftMode_ == FtMode::kAuto;
  if (autoMode) ++epc_.updates;
  if (e.ftShadow) {
    const int64_t pfi = etaLive(e) - s0;
    const int64_t f0 = e.ftu.appendedEntries();
    ftStats_.pfiStored += pfi;
    ftStats_.alphaNnz += nonzeros(alphaCol);
    ftShadowUpdate(e, position, q, alphaCol);
    if (autoMode && e.ftShadow) {
      ++epc_.samples;
      epc_.rNum += double(pfi);
      epc_.rDen += double(e.ftu.appendedEntries() - f0);
      // Enough samples for the next decision: the shadow stops (its
      // structure is no longer used by this epoch).
      if (epc_.samples >= tol_.ftAutoMinUpdates && !ftShadowOn_) e.ftShadow = false;
    }
  }
  return ok;
}

bool BasisFactor::updateCompact(int position, int q, const IndexedVector& alphaCol) {
  FactorEpoch& e = *current_;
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
      PIN_ROW_CHECK(e, i);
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
      ++cstats_.vCount;
      if (t0 >= 0) {
        const int cl = colOfPiv[t0];
        cstats_.termB += aStart[cl + 1] - aStart[cl];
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
  cstats_.outDense += !sparse;
  cstats_.exp[0] += uint64_t(out.count());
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

// ---- Forrest-Tomlin epochs (Addendum F) -------------------------------------

void BasisFactor::solveColumnFt(const IndexedVector& rhs, IndexedVector& out, SolveClass cls,
                                int spikeVar) {
  const FactorEpoch& e = *current_;
  const MinorUpdate& ft = e.ftu;
  const uint64_t c0 = tsc();
  const int m = lp_->numRow(), n = lp_->numCol();
  out.clear();
  IndexedVector& z = ftWork_;
  z.setDim(e.k);
  const double* const b = rhs.values();
  const int32_t* const pivotOfRow = e.pivotOfRow.data();
  if (rhs.indexed()) {
    const int32_t* const idx = rhs.index();
    for (int a = 0, na = rhs.count(); a < na; ++a) {
      const int i = idx[a];
      PIN_ROW_CHECK(e, i);
      const int t = pivotOfRow[i];
      if (t >= 0 && b[i] != 0) z.add(t, b[i]);
    }
  } else {
    for (int i = 0; i < m; ++i) {
      const int t = pivotOfRow[i];
      if (t >= 0 && b[i] != 0) z.add(t, b[i]);
    }
  }
  PathState* const ps = paths_[int(cls)];
  const uint64_t c1 = tsc();
  if (e.k) e.minor.solveLower(z, ps[0], tol_, pathMode_, ws_);
  if (anatomy_ && cls == SolveClass::kColumn) eprof_.spikeL += nonzeros(z);
  const uint64_t c2 = tsc();
  z.resizeKeep(ft.dim());
  int64_t w = ft.forward(z, b);
  if (spikeVar >= 0 && cls == SolveClass::kColumn) {
    ftSpike_.clear();
    ftSpike_.setDim(ft.dim());
    ftSpike_.copyFrom(z);
    ftSpikeVar_ = spikeVar;
    ftSpikeEpoch_ = etaSerial(e, 0);
    ftSpikeT_ = ft.count();
    ftSpikeSerial_ = etaSerial(e, ft.count());
  }
  const uint64_t c3 = tsc();
  // R17: a dense U pass stores the pivots' results at their positions as
  // it goes (out is clear here).  Kept when the result is dense (the
  // expansion below then adds only the logical positions' terms); taken
  // back when it came out sparse.
  bool posWritten = false;
  ftStats_.uWork += ft.solveU(z, ps[1], tol_, pathMode_, ftScratch_, fusedExpand_ ? out.values() : nullptr,
                              e.posOfPivot.data(), &posWritten);
  if (posWritten && z.indexed()) {
    double* const ov0 = out.values();
    const int32_t* const idx = z.index();
    const int k0b = ft.baseDim();
    for (int a = 0, na = z.count(); a < na; ++a) {
      const int id = idx[a];
      ov0[id < k0b ? e.posOfPivot[size_t(id)] : ft.positionOfPivot(id)] = 0;
    }
    posWritten = false;
  }
  const uint64_t c4 = tsc();
  w += ft.spikeEntries();
  if (anatomy_ && cls == SolveClass::kColumn) {
    eprof_.spikeU += nonzeros(z);
    ++eprof_.columnSolves;
  }
  lastPivots_ = z.indexed() ? z.count() : ft.dim();
  // Expansion: pivots into positions; R2 logicals x_{L,i} = a_i^T x_S - b_i
  // over the current structurals (base pivots: compact A21 copy, whose
  // targets are epoch slack positions, skipped once a minor column sits
  // there; appended structurals: CSC column over the rows whose logical
  // is still an R2 logical).
  const int k0 = ft.baseDim();
  const int32_t* const pop = ft.pivotOfPositionData();
  const int32_t* const posOfPivot = e.posOfPivot.data();
  const int32_t* const colOfPiv = e.minor.colOfPivot().data();
  const int32_t* const aStart = e.a21Col.start.data();
  const int32_t* const aTarget = e.a21Col.target.data();
  const double* const aValue = e.a21Col.value.data();
  const int32_t* const slackPos = e.slackPos.data();
  const int32_t* const cstart = lp_->colStart();
  const int32_t* const rindex = lp_->rowIndex();
  const double* const cval = lp_->colValue();
  const double* const zv = z.values();
  if (!z.indexed()) {
    ++ftStats_.denseU;
    ftStats_.denseUOut += z.count();
  }
  bool sparse = z.indexed();
  const uint64_t e0 = tsc();
  if (sparse) {
    const int32_t* const idx = z.index();
    int64_t bound = 0;
    const int64_t limit = int64_t(tol_.indexedFill * out.dim());
    for (int a = 0, na = z.count(); a < na && bound <= limit; ++a) {
      const int id = idx[a];
      if (id < k0) {
        const int c = colOfPiv[id];
        bound += 1 + aStart[c + 1] - aStart[c];
      } else {
        const int32_t var = ft.enteringOfPivot(id);
        bound += 1 + (var < n ? cstart[var + 1] - cstart[var] : 0);
      }
    }
    sparse = bound + (rhs.indexed() ? rhs.count() : m) <= limit;
  }
  if (!sparse) out.dropIndex();
  double* const ov = out.values();
  auto add = [&](int p, double v) {
    if (sparse)
      out.add(p, v);
    else
      ov[p] += v;
  };
  auto expand = [&](int id) {
    const double x = zv[id];
    if (x == 0) return;
    if (id < k0) {
      add(posOfPivot[id], x);
      const int c = colOfPiv[id];
      for (int32_t q = aStart[c], end = aStart[c + 1]; q < end; ++q) {
        const int32_t p = aTarget[q];
        if (pop[p] < 0) add(p, aValue[q] * x);
      }
    } else {
      add(ft.positionOfPivot(id), x);
      const int32_t var = ft.enteringOfPivot(id);
      if (var < n)
        for (int32_t q = cstart[var]; q < cstart[var + 1]; ++q) {
          const int32_t p = slackPos[rindex[q]];
          if (p >= 0 && pop[p] < 0) add(p, cval[q] * x);
        }
    }
  };
  auto minusB = [&](int i) {
    const double bi = b[i];
    if (bi == 0) return;
    const int32_t p = slackPos[i];
    if (p >= 0 && pop[p] < 0) add(p, -bi);
  };
  const uint64_t e1 = tsc();
  if (z.indexed()) {
    const int32_t* const idx = z.index();
    for (int a = 0, na = z.count(); a < na; ++a) expand(idx[a]);
  } else if (posWritten) {
    // The pivots' own positions are written (each once; a pivot position
    // is never an A21 or b target, those hold no pivot).  The logical
    // positions take the A21 and appended-column terms in ascending pivot
    // id, as the full loop below adds them.
    for (const int32_t id : e.a21Pivots) {
      const double x = zv[id];
      if (x == 0) continue;
      const int c = colOfPiv[id];
      for (int32_t q = aStart[c], end = aStart[c + 1]; q < end; ++q) {
        const int32_t p = aTarget[q];
        if (pop[p] < 0) ov[p] += aValue[q] * x;
      }
    }
    for (int id = k0, d = ft.dim(); id < d; ++id) {
      const double x = zv[id];
      if (x == 0) continue;
      const int32_t var = ft.enteringOfPivot(id);
      if (var < n)
        for (int32_t q = cstart[var]; q < cstart[var + 1]; ++q) {
          const int32_t p = slackPos[rindex[q]];
          if (p >= 0 && pop[p] < 0) ov[p] += cval[q] * x;
        }
    }
  } else {
    for (int id = 0, d = ft.dim(); id < d; ++id) expand(id);
  }
  const uint64_t e2 = tsc();
  if (rhs.indexed()) {
    const int32_t* const idx = rhs.index();
    for (int a = 0, na = rhs.count(); a < na; ++a) minusB(idx[a]);
  } else {
    for (int i = 0; i < m; ++i) minusB(i);
  }
  const uint64_t e3 = tsc();
  z.clear();
  const uint64_t e4 = tsc();
  out.pack(tol_.drop);
  noteEtaWork(w, cls);
  const uint64_t c5 = tsc();
  ftStats_.expand[0] += e1 - e0;
  ftStats_.expand[1] += e2 - e1;
  ftStats_.expand[2] += e3 - e2;
  ftStats_.expand[3] += e4 - e3;
  ftStats_.expand[4] += c5 - e4;
  ftStats_.outCount += out.count();
  ++ftStats_.solves;
  ftStats_.cycles[1] += c5 - c0;
  ftStats_.cycles[4] += c2 - c1;
  ftStats_.cycles[5] += c3 - c2;
  ftStats_.cycles[6] += c4 - c3;
  ftStats_.cycles[8] += c5 - c4;
}

void BasisFactor::solveRowFt(IndexedVector& c, IndexedVector& y, SolveClass cls) {
  const FactorEpoch& e = *current_;
  const MinorUpdate& ft = e.ftu;
  const uint64_t c0 = tsc();
  const int m = lp_->numRow(), n = lp_->numCol();
  y.clear();
  IndexedVector& z = ftWork_;
  z.setDim(ft.dim());
  const int k0 = ft.baseDim();
  const int32_t* const pop = ft.pivotOfPositionData();
  const int32_t* const head0 = e.head0.data();
  const int32_t* const aStart = e.a21RowStart.data();
  const int32_t* const aPivot = e.a21RowPivot.data();
  const double* const aValue = e.a21RowValue.data();
  const double* const cv = c.values();
  bool anyR2 = false;
  auto gather = [&](int r) {
    const double v = cv[r];
    if (v == 0) return;
    const int piv = pop[r];
    if (piv >= 0) {
      z.add(piv, v);
      return;
    }
    anyR2 = true;
    y.add(head0[r] - n, -v);
    for (int32_t q = aStart[r], end = aStart[r + 1]; q < end; ++q) z.add(aPivot[q], aValue[q] * v);
  };
  if (c.indexed()) {
    const int32_t* const idx = c.index();
    for (int a = 0, na = c.count(); a < na; ++a) gather(idx[a]);
  } else {
    for (int r = 0; r < m; ++r) gather(r);
  }
  if (anyR2) {
    // Appended structurals: their A column over the current R2 rows.
    const int32_t* const slackPos = e.slackPos.data();
    const int32_t* const cstart = lp_->colStart();
    const int32_t* const rindex = lp_->rowIndex();
    const double* const cval = lp_->colValue();
    for (int id = k0, d = ft.dim(); id < d; ++id) {
      if (!ft.alive(id)) continue;
      const int32_t var = ft.enteringOfPivot(id);
      if (var >= n) continue;
      double s = 0;
      for (int32_t q = cstart[var]; q < cstart[var + 1]; ++q) {
        const int32_t p = slackPos[rindex[q]];
        if (p >= 0 && pop[p] < 0) s += cval[q] * cv[p];
      }
      if (s != 0) z.add(id, s);
    }
  }
  c.clear();
  PathState* const ps = paths_[int(cls)];
  const uint64_t c1 = tsc();
  ft.solveUT(z, ps[2], tol_, pathMode_, ftScratch_);
  const uint64_t c2 = tsc();
  int64_t w = ft.spikeEntries() + ft.backward(z, y);
  z.resizeKeep(e.k);
  if (e.k) e.minor.solveLowerT(z, ps[3], tol_, pathMode_, ws_);
  lastPivots_ = z.indexed() ? z.count() : e.k;
  const double* const zv = z.values();
  const int32_t* const rowOfPivot = e.rowOfPivot.data();
  if (z.indexed()) {
    const int32_t* const idx = z.index();
    for (int a = 0, na = z.count(); a < na; ++a)
      if (zv[idx[a]] != 0) y.add(rowOfPivot[idx[a]], zv[idx[a]]);
  } else {
    for (int t = 0; t < e.k; ++t)
      if (zv[t] != 0) y.add(rowOfPivot[t], zv[t]);
  }
  z.clear();
  y.pack(tol_.drop);
  noteEtaWork(w, cls);
  const uint64_t c3 = tsc();
  ftStats_.cycles[2] += c3 - c0;
  ftStats_.cycles[9] += c1 - c0;
  ftStats_.cycles[10] += c2 - c1;
  ftStats_.cycles[11] += c3 - c2;
}

void BasisFactor::ftDecide(const FactorEpoch& e) {
  EpochCounters& c = epc_;
  // Keep accumulating until enough updates and ratio samples were seen.
  if (c.updates < tol_.ftAutoMinUpdates || c.samples < tol_.ftAutoMinUpdates) return;
  const double ratio = c.rNum / std::max(1.0, c.rDen);
  // In an FT epoch the PFI eta work is estimated by scaling the measured
  // FT eta work with the storage ratio (both are passes over the stored
  // update entries); its own share would always look small.
  const double etaPfi = e.ft ? c.etaWork * ratio : c.etaWork;
  const double total = c.baseWork + c.outerWork + etaPfi;
  const double share = total > 0 ? etaPfi / total : 0.0;
  const int k = e.ft ? 1 : 0;
  // Per-mode moving averages (deterministic): one epoch's estimate is
  // noisy (ic97: mean ratio 2.9, single epochs above 8).
  const double al = ftAvgInit_[k] ? tol_.ftAutoAlpha : 1.0;
  ftRatioAvg_[k] = (1 - al) * ftRatioAvg_[k] + al * ratio;
  ftShareAvg_[k] = (1 - al) * ftShareAvg_[k] + al * share;
  ftAvgInit_[k] = true;
  const double rA = ftRatioAvg_[k], sA = ftShareAvg_[k];
  const bool next = e.ft ? !(rA < tol_.ftLeaveRatio || sA < tol_.ftLeaveShare)
                         : (rA >= tol_.ftEnterRatio && sA >= tol_.ftEnterShare);
  ++ftStats_.decisions[k];
  ftStats_.ratioSum[k] += ratio;
  ftStats_.shareSum[k] += share;
  if (next && !e.ft) ++ftStats_.switchOn;
  if (!next && e.ft) ++ftStats_.switchOff;
  if (!next && !e.ft) {
    ftShadowBackoff_ = std::min(64, std::max(1, 2 * ftShadowBackoff_));
    ftShadowSkip_ = ftShadowBackoff_;
  } else {
    ftShadowBackoff_ = ftShadowSkip_ = 0;
  }
  ftAutoNext_ = next;
  c = EpochCounters();
}

bool BasisFactor::ftSpikeValid(const FactorEpoch& e, int q) const {
  const int t = e.ftu.count();
  return ftSpikeVar_ == q && ftSpikeT_ == t && ftSpikeEpoch_ == etaSerial(e, 0) &&
         ftSpikeSerial_ == etaSerial(e, t);
}

void BasisFactor::ftComputeSpike(const FactorEpoch& e, int q) {
  const uint64_t c0 = tsc();
  const int n = lp_->numCol();
  const MinorUpdate& ft = e.ftu;
  IndexedVector& z = ftSpike_;
  z.clear();
  z.setDim(e.k);
  const int32_t* const pivotOfRow = e.pivotOfRow.data();
  if (q >= n) {
    bRow_.set(q - n, -1.0);
  } else {
    const int32_t* const cstart = lp_->colStart();
    const int32_t* const rindex = lp_->rowIndex();
    const double* const cval = lp_->colValue();
    for (int32_t k = cstart[q]; k < cstart[q + 1]; ++k) bRow_.add(rindex[k], cval[k]);
  }
  {
    // q is an epoch variable (update() translates live ones and refuses
    // block slacks), so bRow_ holds epoch rows only; bRow_ itself is sized
    // to the largest live row count (growRows), so its dense loop runs over
    // the epoch's rows, never bRow_.dim() (M11b: read past pivotOfRow).
    const double* const b = bRow_.values();
    if (bRow_.indexed()) {
      const int32_t* const idx = bRow_.index();
      for (int a = 0, na = bRow_.count(); a < na; ++a) {
        PIN_ROW_CHECK(e, idx[a]);
        const int t = pivotOfRow[idx[a]];
        if (t >= 0 && b[idx[a]] != 0) z.add(t, b[idx[a]]);
      }
    } else {
      for (int i = 0, m = e.numRow; i < m; ++i) {
        const int t = pivotOfRow[i];
        if (t >= 0 && b[i] != 0) z.add(t, b[i]);
      }
    }
  }
  if (e.k) e.minor.solveLower(z, paths_[int(SolveClass::kOther)][0], tol_, pathMode_, ws_);
  z.resizeKeep(ft.dim());
  ft.forward(z, bRow_.values());
  bRow_.clear();
  ftSpikeVar_ = -1;  // not a saved FTRAN spike
  ftStats_.cycles[3] += tsc() - c0;
}

FtAppend BasisFactor::ftAppend(FactorEpoch& e, int position, int q, double alpha, bool shadow) {
  const uint64_t c0 = tsc();
  MinorUpdate& ft = e.ftu;
  const int n = lp_->numCol();
  const int k0 = ft.baseDim();
  const int p = ft.pivotOfPosition(position);
  int32_t lv;
  int border = -1;
  double spikeBorder = 0;
  IndexedVector& z = ftEta_;
  z.clear();
  z.setDim(ft.dim());
  if (p >= 0) {
    lv = p < k0 ? e.varOfPivot[size_t(p)] : ft.enteringOfPivot(p);
    z.set(p, ft.diagonal(p));
  } else {
    lv = e.head0[size_t(position)];
    border = lv - n;
    const int32_t* const rstart = lp_->rowStart();
    const int32_t* const cindex = lp_->colIndex();
    const double* const rval = lp_->rowValue();
    const int32_t* const pov = e.pivotOfVar.data();
    for (int32_t k = rstart[border]; k < rstart[border + 1]; ++k) {
      const int c = cindex[k];
      const int piv = ft.pivotOfVariable(c, pov);
      if (piv >= 0) z.add(piv, rval[k]);
      if (c == q) spikeBorder = rval[k];
    }
    if (q >= n && q - n == border) spikeBorder = -1;  // (cannot happen: its logical is basic)
  }
  ft.solveUT(z, ftPath_[p >= 0 ? 0 : 1], tol_, pathMode_, ftScratch_);
  const int64_t sp0 = ft.spikeEntries(), re0 = ft.rowEtaEntries(), dd0 = ft.deadEntries();
  const double uOld = p >= 0 ? ft.diagonal(p) : -1.0;
  double delta = 0;
  const FtAppend st = ft.append(position, p, border, lv, q, ftSpike_, z, spikeBorder, alpha, tol_, &delta);
  const double err = std::fabs(delta - alpha * uOld) / (1 + std::fabs(delta));
  if (std::isfinite(err)) ftStats_.maxRelErr = std::max(ftStats_.maxRelErr, err);
  z.clear();
  ftSpike_.clear();
  ftSpikeVar_ = -1;
  if (st == FtAppend::kOk) {
    ++ftStats_.updates;
    ftStats_.spike += ft.spikeEntries() - sp0;
    ftStats_.links += ft.spikeEntries() - sp0;
    ftStats_.rho += ft.rowEtaEntries() - re0;
    ftStats_.dead += ft.deadEntries() - dd0;
    ftStats_.borders += border >= 0;
    const double mm = ft.multMax();
    ++ftStats_.multHist[mm < 1e2 ? 0 : mm < 1e4 ? 1 : mm < 1e6 ? 2 : 3];
    ftStats_.smallRatio += std::fabs(delta) < 1e-6 * std::fabs(uOld);
    const bool qs = q < n;
    ++ftStats_.kinds[border >= 0 ? (qs ? 1 : 3) : (qs ? 0 : 2)];
  } else if (st == FtAppend::kAccuracy) {
    ++ftStats_.rejectAccuracy;
  } else {
    ++ftStats_.rejectSmall;
  }
  (void)shadow;
  ftStats_.cycles[0] += tsc() - c0;
  return st;
}

void BasisFactor::ftShadowUpdate(FactorEpoch& e, int position, int q, const IndexedVector& alphaCol) {
  if (e.ftu.count() != etaCount(e) - 1) {
    e.ftShadow = false;
    ++ftStats_.shadowStops;
    return;
  }
  ftComputeSpike(e, q);
  if (ftAppend(e, position, q, alphaCol.values()[position], true) != FtAppend::kOk) {
    e.ftShadow = false;
    ++ftStats_.shadowStops;
  }
}

bool BasisFactor::updateFt(int position, int q, const IndexedVector& alphaCol) {
  FactorEpoch& e = *current_;
  sampleKappa();
  const double pv = alphaCol.values()[position];
  if (!std::isfinite(pv) || std::fabs(pv) < tol_.updatePivot) {
    updateRejected_ = true;
    return false;
  }
  if (anatomy_) {
    ++eprof_.appends;
    eprof_.alphaNnz += nonzeros(alphaCol);
  }
  if (ftSpikeValid(e, q)) {
    ++ftStats_.spikeSaved;
  } else {
    ++ftStats_.spikeRecomputed;
    ftComputeSpike(e, q);
  }
  const int64_t nz = nonzeros(alphaCol);
  ftStats_.alphaNnz += nz;
  // F5 numerator: what the PFI alternative would store (compact: the
  // structural components only).
  int64_t nzAlt = nz;
  if (e.ftAltCompact && ftMode_ == FtMode::kAuto) {
    const MinorUpdate& f = e.ftu;
    const int k0 = f.baseDim(), n = lp_->numCol();
    const double* const av = alphaCol.values();
    nzAlt = 0;
    auto countPos = [&](int r) {
      if (av[r] == 0 || r == position) return;
      const int piv = f.pivotOfPosition(r);
      if (piv >= 0 && (piv < k0 || f.enteringOfPivot(piv) < n)) ++nzAlt;
    };
    if (alphaCol.indexed()) {
      for (int a = 0, c = alphaCol.count(); a < c; ++a) countPos(alphaCol.index()[a]);
    } else {
      for (int r = 0, m = alphaCol.dim(); r < m; ++r) countPos(r);
    }
  }
  const int64_t a0 = e.ftu.appendedEntries();
  if (ftAppend(e, position, q, pv, false) != FtAppend::kOk) {
    updateRejected_ = true;
    return false;
  }
  ++epc_.updates;
  ++epc_.samples;
  epc_.rNum += double(nzAlt);
  epc_.rDen += double(e.ftu.appendedEntries() - a0);
  // The compact file only carries the slot (serial, position, variables).
  CompactEtaFile& ce = e.cetas;
  ce.begin();
  ce.endLeavePattern();
  ce.commit(position, e.ftu.leavingOfSlot(e.ftu.count()), q, pv);
  return true;
}

// ---------------------------------------------------------------------------
// M9 (Addendum G): live rows and positions on top of an older epoch.

void BasisFactor::growRows(int m) {
  if (m <= maxRows_) return;
  maxRows_ = m;
  const int n = cur_->numCol();
  minorRowOfRow_.resize(size_t(m), -1);
  headT_.resize(size_t(m), -1);
  posT_.resize(size_t(n + m), -1);
  posF_.resize(size_t(n + m), -1);
  bRow_.setup(m, tol_.indexedFill);
  posStamp_.setup(m);
  ftWork_.setup(m + 64, tol_.indexedFill);
  ftSpike_.setup(m + 64, tol_.indexedFill);
  ftEta_.setup(m + 64, tol_.indexedFill);
  ftSpikeVar_ = -1;
  rhsF_.setup(m, tol_.indexedFill);
  outF_.setup(m, tol_.indexedFill);
  cF_.setup(m, tol_.indexedFill);
  yF_.setup(m, tol_.indexedFill);
  alphaF_.setup(m, tol_.indexedFill);
  dirtyValid_ = false;
}

void BasisFactor::noteLayoutChange() {
  growRows(cur_->numRow());
  layout_.valid = false;
  // R50: the dense inverse is for engines without row events (the cleanup
  // lane drops its engine on them); if one comes, refactor before reuse.
  if (dinv_.valid) {
    dinv_.valid = false;
    accuracyFailure_ = true;
  }
}

void BasisFactor::setHeadF(const int32_t* head, int m) {
  // Clear the previous header's marks (posF_ holds only basic variables).
  for (int32_t v : headF_)
    if (v >= 0 && size_t(v) < posF_.size()) posF_[size_t(v)] = -1;
  headF_.assign(head, head + m);
  for (int r = 0; r < m; ++r) posF_[size_t(headF_[size_t(r)])] = r;
  headFKey_.epoch = current_.get();
  headFKey_.t = current_ ? etaCount(*current_) : -1;
  headFKey_.serial = current_ ? etaSerial(*current_, headFKey_.t) : 0;
}

bool BasisFactor::ensureHeadF() {
  if (headFCurrent()) return true;
  const FactorEpoch& e = *current_;
  const int t = etaCount(e);
  // t = 0 (e.g. a restored mark of an epoch without updates): the header
  // is head0 even if no slot was ever recorded.
  if (t > 0 && int(e.slotEnter.size()) <= t) return false;
  for (int j = 1; j <= t; ++j)
    if (e.slotEnter[size_t(j)] < 0) return false;
  setHeadF(e.head0.data(), e.numRow);
  for (int j = 1; j <= t; ++j) {
    const int p = e.slotPos[size_t(j)];
    const int32_t q = e.slotEnter[size_t(j)];
    posF_[size_t(headF_[size_t(p)])] = -1;
    headF_[size_t(p)] = q;
    posF_[size_t(q)] = p;
  }
  return true;
}

void BasisFactor::recordSlot(int position, int q) {
  FactorEpoch& e = *current_;
  const int t = etaCount(e);
  const bool track = headFKey_.epoch == current_.get() && headFKey_.t == t - 1 &&
                     headFKey_.serial == etaSerial(e, t - 1);
  if (int(e.slotPos.size()) <= t) {
    e.slotPos.resize(size_t(t) + 16, -1);
    e.slotEnter.resize(size_t(t) + 16, -1);
  }
  e.slotPos[size_t(t)] = position;
  e.slotEnter[size_t(t)] = q;
  if (track && q >= 0) {
    posF_[size_t(headF_[size_t(position)])] = -1;
    headF_[size_t(position)] = q;
    posF_[size_t(q)] = position;
    headFKey_.t = t;
    headFKey_.serial = etaSerial(e, t);
  }
}

bool BasisFactor::buildLayout() {
  RowLayout& L = layout_;
  L.valid = true;
  L.active = false;
  L.epoch = current_.get();
  L.liveVersion = cur_->version();
  layoutError_ = false;
  if (!current_) return false;
  const FactorEpoch& e = *current_;
  const LpData& E = e.lpv;
  if (E.version() == cur_->version() || E.sameRows(*cur_)) return false;
  const int n = cur_->numCol(), mE = E.numRow(), m = cur_->numRow();
  L.mE = mE;
  L.m = m;
  L.facRowOfCur.assign(size_t(m), -1);
  L.curRowOfFac.assign(size_t(mE), -1);
  L.blockRow.clear();
  L.blockPos.clear();
  // Merge by row id (both ascending).
  const uint64_t* const idE = E.rowIds();
  const uint64_t* const idC = cur_->rowIds();
  int f = 0;
  for (int i = 0; i < m; ++i) {
    while (f < mE && idE[f] < idC[i]) ++f;
    if (f < mE && idE[f] == idC[i]) {
      L.facRowOfCur[size_t(i)] = f;
      L.curRowOfFac[size_t(f)] = i;
      ++f;
    } else {
      L.facRowOfCur[size_t(i)] = -1 - int(L.blockRow.size());
      L.blockRow.push_back(i);
    }
  }
  L.nb = int(L.blockRow.size());
  L.ghosts = 0;
  for (int g = 0; g < mE; ++g) L.ghosts += L.curRowOfFac[size_t(g)] < 0;
  L.active = true;
  ++lstats_.builds;
  if (!ensureHeadF()) {
    layoutError_ = true;
    ++lstats_.errors;
    return true;
  }
  // Ghost slacks: their epoch positions drop out of the live order.
  L.curPosOfFac.assign(size_t(mE), 0);
  for (int g = 0; g < mE; ++g) {
    if (L.curRowOfFac[size_t(g)] >= 0) continue;
    const int p = posF_[size_t(n + g)];
    if (p < 0) {
      layoutError_ = true;
      ++lstats_.errors;
      return true;
    }
    L.curPosOfFac[size_t(p)] = -1;
  }
  L.facPosOfCur.assign(size_t(m), -1);
  int cp = 0;
  for (int p = 0; p < mE; ++p) {
    if (L.curPosOfFac[size_t(p)] < 0) continue;
    L.curPosOfFac[size_t(p)] = cp;
    L.facPosOfCur[size_t(cp)] = p;
    ++cp;
  }
  for (int b = 0; b < L.nb; ++b) {
    L.blockPos.push_back(cp);
    L.facPosOfCur[size_t(cp)] = -1 - b;
    ++cp;
  }
  if (cp != m) {
    layoutError_ = true;
    ++lstats_.errors;
    return true;
  }
  if (blockVal_.size() < size_t(L.nb)) blockVal_.resize(size_t(L.nb), 0.0);
  return true;
}

// FTRAN on the live rows: the epoch part through the untranslated kernels
// (rhs restricted to epoch rows; ghost rows carry their entries, which only
// reach the ghost slacks' components), then the block rows' slacks from
// G1: x_i = a_i^T x_S - b_i over the basic structurals.  var >= 0: the rhs
// is the column of that LIVE variable (rhs ignored).
void BasisFactor::solveColumnT(const IndexedVector& rhs, IndexedVector& out, SolveClass cls, int var) {
  const RowLayout& L = layout_;
  const int n = cur_->numCol();
  // An unserved layout (layoutOk() false) has no position maps: the
  // caller refactors before solving.
  PIN_FACTOR_CHECK(!layoutError_ && int(L.blockPos.size()) == L.nb && int(L.facPosOfCur.size()) >= L.m,
                   "translated FTRAN on an unserved layout");
  ++lstats_.columnSolves;
  double* const bv = blockVal_.data();
  outF_.setDim(L.mE);
  if (var >= 0) {
    if (var < n) {
      const int32_t* const cs = cur_->colStart();
      const int32_t* const ri = cur_->rowIndex();
      const double* const cvv = cur_->colValue();
      for (int32_t q = cs[var]; q < cs[var + 1]; ++q) {
        const int f = L.facRowOfCur[size_t(ri[q])];
        if (f < 0) bv[-1 - f] += cvv[q];
      }
      solveVariableE(var, outF_, cls);
    } else {
      const int f = L.facRowOfCur[size_t(var - n)];
      if (f < 0)
        bv[-1 - f] -= 1.0;  // the block slack's own column: x = e_position
      else
        solveVariableE(n + f, outF_, cls);
    }
  } else {
    rhsF_.setDim(L.mE);
    const double* const v = rhs.values();
    auto take = [&](int i) {
      const double a = v[i];
      if (a == 0) return;
      const int f = L.facRowOfCur[size_t(i)];
      if (f >= 0)
        rhsF_.add(f, a);
      else
        bv[-1 - f] += a;
    };
    if (rhs.indexed()) {
      const int32_t* const idx = rhs.index();
      for (int a = 0, c = rhs.count(); a < c; ++a) take(idx[a]);
    } else {
      for (int i = 0; i < L.m; ++i) take(i);
    }
    solveColumnE(rhsF_, outF_, cls);
    rhsF_.clear();
  }
  out.clear();
  const double* const ov = outF_.values();
  const int32_t* const cpos = L.curPosOfFac.data();
  if (outF_.indexed()) {
    const int32_t* const idx = outF_.index();
    for (int a = 0, c = outF_.count(); a < c; ++a) {
      const int p = idx[a];
      if (ov[p] != 0 && cpos[p] >= 0) out.add(cpos[p], ov[p]);
    }
  } else {
    for (int p = 0; p < L.mE; ++p)
      if (ov[p] != 0 && cpos[p] >= 0) out.add(cpos[p], ov[p]);
  }
  if (L.nb) {
    const int32_t* const rs = cur_->rowStart();
    const int32_t* const ci = cur_->colIndex();
    const double* const rv = cur_->rowValue();
    const int32_t* const pf = posF_.data();
    for (int b = 0; b < L.nb; ++b) {
      const int i = L.blockRow[size_t(b)];
      double x = -bv[b];
      bv[b] = 0;
      for (int32_t k = rs[i]; k < rs[i + 1]; ++k) {
        const int p = pf[ci[k]];
        if (p >= 0) x += rv[k] * ov[p];
      }
      lstats_.blockEntries += rs[i + 1] - rs[i];
      if (x != 0) out.add(L.blockPos[size_t(b)], x);
    }
  }
  outF_.clear();
  // Callers walk index()/count() (as after the untranslated kernels, whose
  // pack rebuilds the index of a dense result).
  out.pack(tol_.drop);
}

void BasisFactor::solveRowT(IndexedVector& c, IndexedVector& y, SolveClass cls) {
  const RowLayout& L = layout_;
  PIN_FACTOR_CHECK(!layoutError_ && int(L.blockPos.size()) == L.nb && int(L.facPosOfCur.size()) >= L.m,
                   "translated BTRAN on an unserved layout");
  ++lstats_.rowSolves;
  double* const bv = blockVal_.data();
  cF_.setDim(L.mE);
  const int32_t* const rs = cur_->rowStart();
  const int32_t* const ci = cur_->colIndex();
  const double* const rv = cur_->rowValue();
  const int32_t* const pf = posF_.data();
  const double* const v = c.values();
  bool anyBlock = false;
  auto take = [&](int cp) {
    const double a = v[cp];
    if (a == 0) return;
    const int fp = L.facPosOfCur[size_t(cp)];
    if (fp >= 0) {
      cF_.add(fp, a);
      return;
    }
    // Block slack: y_i = -c_r; its row's entries on the basic structurals
    // move into their positions' rhs (B^T y_old = c_old + N^T c_block).
    const int b = -1 - fp;
    const int i = L.blockRow[size_t(b)];
    bv[b] = -a;
    anyBlock = true;
    for (int32_t k = rs[i]; k < rs[i + 1]; ++k) {
      const int p = pf[ci[k]];
      if (p >= 0) cF_.add(p, rv[k] * a);
    }
    lstats_.blockEntries += rs[i + 1] - rs[i];
  };
  if (c.indexed()) {
    const int32_t* const idx = c.index();
    for (int a = 0, cnt = c.count(); a < cnt; ++a) take(idx[a]);
  } else {
    for (int cp = 0; cp < L.m; ++cp) take(cp);
  }
  c.clear();
  yF_.setDim(L.mE);
  solveRowE(cF_, yF_, cls);
  y.clear();
  const double* const yv = yF_.values();
  const int32_t* const crow = L.curRowOfFac.data();
  if (yF_.indexed()) {
    const int32_t* const idx = yF_.index();
    for (int a = 0, cnt = yF_.count(); a < cnt; ++a) {
      const int f = idx[a];
      if (yv[f] != 0 && crow[f] >= 0) y.add(crow[f], yv[f]);
    }
  } else {
    for (int f = 0; f < L.mE; ++f)
      if (yv[f] != 0 && crow[f] >= 0) y.add(crow[f], yv[f]);
  }
  yF_.clear();
  if (anyBlock)
    for (int b = 0; b < L.nb; ++b)
      if (bv[b] != 0) {
        y.add(L.blockRow[size_t(b)], bv[b]);
        bv[b] = 0;
      }  y.pack(tol_.drop);
}

void BasisFactor::solveColumn(const IndexedVector& rhs, IndexedVector& out, SolveClass cls) {
  if (dinv_.valid) {
    denseColumn(rhs, out);
    noteSolve(out, cls);
    return;
  }
  if (!ensureLayout()) {
    solveColumnE(rhs, out, cls);
    return;
  }
  solveColumnT(rhs, out, cls, -1);
}

void BasisFactor::solveVariable(int j, IndexedVector& out, SolveClass cls) {
  if (dinv_.valid) {
    denseVariable(j, out);
    noteSolve(out, cls);
    return;
  }
  if (!ensureLayout()) {
    solveVariableE(j, out, cls);
    return;
  }
  solveColumnT(out, out, cls, j);
}

void BasisFactor::solveRow(IndexedVector& c, IndexedVector& y, SolveClass cls) {
  if (dinv_.valid) {
    denseRow(c, y);
    noteSolve(y, cls);
    return;
  }
  if (!ensureLayout()) {
    solveRowE(c, y, cls);
    return;
  }
  solveRowT(c, y, cls);
}

bool BasisFactor::update(int position, int q, const IndexedVector& alphaCol) {
  if (dinv_.valid) return denseUpdate(position, alphaCol);
  if (!ensureLayout()) {
    if (!updateE(position, q, alphaCol)) return false;
    recordSlot(position, q);
    return true;
  }
  const RowLayout& L = layout_;
  const int n = cur_->numCol();
  ++lstats_.updates;
  const int fp = L.facPosOfCur[size_t(position)];
  const int qf = q < n ? q : L.facRowOfCur[size_t(q - n)] >= 0 ? n + L.facRowOfCur[size_t(q - n)] : -1;
  if (fp < 0 || qf < 0 || layoutError_) {
    ++lstats_.blockRejects;
    updateRejected_ = true;
    return false;
  }
  // alpha in epoch positions (block components dropped: the eta of an
  // exchange at an epoch position is the epoch part of B'^{-1} a_q; ghost
  // slacks get none: no eta pivots there and BTRAN rhs vectors are zero
  // there, so their components are never read).
  alphaF_.setDim(L.mE);
  const double* const av = alphaCol.values();
  const int32_t* const fpos = L.facPosOfCur.data();
  if (alphaCol.indexed()) {
    const int32_t* const idx = alphaCol.index();
    for (int a = 0, c = alphaCol.count(); a < c; ++a) {
      const int cp = idx[a];
      if (av[cp] != 0 && fpos[cp] >= 0) alphaF_.add(fpos[cp], av[cp]);
    }
  } else {
    for (int cp = 0; cp < L.m; ++cp)
      if (av[cp] != 0 && fpos[cp] >= 0) alphaF_.add(fpos[cp], av[cp]);
  }
  const bool ok = updateE(fp, qf, alphaF_);
  alphaF_.clear();
  if (!ok) return false;
  recordSlot(fp, qf);
  // The epoch and live version are unchanged and no ghost slack moved: the
  // layout stays valid.
  return true;
}

}  // namespace pinlp

namespace pinlp {

// ---- R50 dense inverse ------------------------------------------------------

void BasisFactor::buildDense() {
  const uint64_t c0 = tsc();
  const int m = lp_->numRow();
  WorkPause wp(*this);
  dinv_.m = m;
  dinv_.a.resize(size_t(m) * size_t(m));
  dinv_.valid = false;
  if (dRhs_.dim() < m) dRhs_.setup(m);
  if (dOut_.dim() < m) dOut_.setup(m);
  dRhs_.setDim(m);
  dOut_.setDim(m);
  double* const a = dinv_.a.data();
  dRowPos_ = -1;
  if (buildDenseBlocks()) {
    dinv_.updates = 0;
    dinv_.valid = true;
    ++dstats_.builds;
    dstats_.buildCycles += tsc() - c0;
    return;
  }
  for (int i = 0; i < m; ++i) {
    dRhs_.set(i, 1.0);
    solveColumnE(dRhs_, dOut_, SolveClass::kOther);
    dRhs_.clear();
    double* const col = a + size_t(i) * size_t(m);
    const double* const ov = dOut_.values();
    for (int p = 0; p < m; ++p) col[p] = ov[p];
    dOut_.clear();
  }
  dinv_.updates = 0;
  dinv_.valid = true;
  ++dstats_.builds;
  dstats_.buildCycles += tsc() - c0;
}

bool BasisFactor::buildDenseBlocks() {
  // Rows of B^{-1} in blocks of kSeedBlock (as rowNormsSquared): row r is
  // y = B^{-T} e_r; a structural position (pivot t0) solves the minor with
  // e_t0, a logical position of row i has y_i = -1 and solves the minor
  // with row i of A21; the minor result of pivot t is y at rowOfPivot[t].
  if (!current_ || etaCount(*current_) != 0 || !current_->actRows.empty()) return false;
  if (ensureLayout()) return false;
  const FactorEpoch& e = *current_;
  const int m = lp_->numRow(), n = lp_->numCol();
  const int k = e.minor.rank();
  if (k != e.k) return false;
  constexpr int NB = MinorFactor::kSeedBlock;
  seedBlock_.assign(size_t(k) * NB, 0.0);
  double* const X = seedBlock_.data();
  double* const a = dinv_.a.data();
  std::memset(a, 0, sizeof(double) * size_t(m) * size_t(m));
  const int32_t* const pivotOfPos = e.pivotOfPos.data();
  const int32_t* const aStart = e.a21RowStart.data();
  const int32_t* const aPivot = e.a21RowPivot.data();
  const double* const aValue = e.a21RowValue.data();
  const int32_t* const rowOfPivot = e.rowOfPivot.data();
  const int32_t* const head0 = e.head0.data();
  for (int r0 = 0; r0 < m; r0 += NB) {
    const int nb = std::min(NB, m - r0);
    int start = k;
    for (int b = 0; b < nb; ++b) {
      const int r = r0 + b;
      const int t0 = pivotOfPos[r];
      if (t0 >= 0) {
        X[size_t(t0) * NB + b] = 1.0;
        start = std::min(start, t0);
      } else {
        a[size_t(r) + size_t(head0[r] - n) * size_t(m)] = -1.0;
        for (int32_t q = aStart[r], end = aStart[r + 1]; q < end; ++q) {
          X[size_t(aPivot[q]) * NB + b] += aValue[q];
          start = std::min(start, int(aPivot[q]));
        }
      }
    }
    if (start < k) {
      e.minor.solveTransposedBlock(X, start);
      for (int t = 0; t < k; ++t) {
        double* const xt = X + size_t(t) * NB;
        double* const dst = a + size_t(rowOfPivot[t]) * size_t(m) + size_t(r0);
        for (int b = 0; b < nb; ++b) {
          dst[b] = xt[b];
          xt[b] = 0;
        }
      }
    }
  }
  return true;
}

void BasisFactor::denseColumn(const IndexedVector& rhs, IndexedVector& out) {
  const int m = dinv_.m;
  const double* const a = dinv_.a.data();
  out.clear();
  out.dropIndex();
  double* const ov = out.values();
  const double* const bv = rhs.values();
  auto addCol = [&](int i, double v) {
    const double* const col = a + size_t(i) * size_t(m);
    for (int p = 0; p < m; ++p) ov[p] += v * col[p];
  };
  if (rhs.indexed()) {
    const int32_t* const idx = rhs.index();
    for (int k = 0, c = rhs.count(); k < c; ++k)
      if (idx[k] < m && bv[idx[k]] != 0) addCol(idx[k], bv[idx[k]]);
  } else {
    for (int i = 0, mm = std::min(m, rhs.dim()); i < mm; ++i)
      if (bv[i] != 0) addCol(i, bv[i]);
  }
  out.pack(tol_.drop);
  ++dstats_.solves;
}

void BasisFactor::denseVariable(int j, IndexedVector& out) {
  const int m = dinv_.m;
  const int n = lp_->numCol();
  const double* const a = dinv_.a.data();
  out.clear();
  out.dropIndex();
  double* const ov = out.values();
  if (j >= n) {
    const double* const col = a + size_t(j - n) * size_t(m);
    for (int p = 0; p < m; ++p) ov[p] = -col[p];
  } else {
    const int32_t* const cs = lp_->colStart();
    const int32_t* const ri = lp_->rowIndex();
    const double* const cv = lp_->colValue();
    for (int32_t q = cs[j]; q < cs[j + 1]; ++q) {
      const double v = cv[q];
      const double* const col = a + size_t(ri[q]) * size_t(m);
      for (int p = 0; p < m; ++p) ov[p] += v * col[p];
    }
  }
  out.pack(tol_.drop);
  ++dstats_.solves;
}

void BasisFactor::denseRow(IndexedVector& c, IndexedVector& y) {
  const int m = dinv_.m;
  const double* const a = dinv_.a.data();
  y.clear();
  y.dropIndex();
  double* const yv = y.values();
  const double* const cv = c.values();
  dIdx_.clear();
  if (c.indexed()) {
    const int32_t* const idx = c.index();
    for (int k = 0, n = c.count(); k < n; ++k)
      if (cv[idx[k]] != 0) dIdx_.push_back(idx[k]);
  } else {
    for (int p = 0; p < m; ++p)
      if (cv[p] != 0) dIdx_.push_back(p);
  }
  const int nc = int(dIdx_.size());
  const int32_t* const ci = dIdx_.data();
  if (nc == 1) {
    const int r = ci[0];
    const double v = cv[r];
    if (dRowNz_.size() < size_t(m)) dRowNz_.resize(size_t(m));
    int32_t* const nz = dRowNz_.data();
    int cnt = 0;
    const double* ar = a + r;
    for (int i = 0; i < m; ++i, ar += m) {
      const double bi = *ar;
      yv[i] = v * bi;
      nz[cnt] = i;
      cnt += bi != 0;
    }
    dRowCount_ = cnt;
    dRowPos_ = r;
    dRowVer_ = dinv_.updates;
  } else if (nc * 4 < m) {
    for (int i = 0; i < m; ++i) {
      const double* const col = a + size_t(i) * size_t(m);
      double s = 0;
      for (int k = 0; k < nc; ++k) s += cv[ci[k]] * col[ci[k]];
      yv[i] = s;
    }
  } else {
    for (int i = 0; i < m; ++i) {
      const double* const col = a + size_t(i) * size_t(m);
      double s = 0;
      for (int p = 0; p < m; ++p) s += cv[p] * col[p];
      yv[i] = s;
    }
  }
  c.clear();
  y.pack(tol_.drop);
  ++dstats_.solves;
}

bool BasisFactor::denseUpdate(int position, const IndexedVector& alphaCol) {
  const int m = dinv_.m;
  const double* const av = alphaCol.values();
  const double pv = av[position];
  if (!std::isfinite(pv) || std::fabs(pv) < tol_.updatePivot) {
    updateRejected_ = true;
    ++dstats_.rejected;
    return false;
  }
  dIdx_.clear();
  if (alphaCol.indexed()) {
    const int32_t* const idx = alphaCol.index();
    for (int k = 0, c = alphaCol.count(); k < c; ++k)
      if (idx[k] != position && av[idx[k]] != 0) dIdx_.push_back(idx[k]);
  } else {
    for (int p = 0; p < m; ++p)
      if (p != position && av[p] != 0) dIdx_.push_back(p);
  }
  const int na = int(dIdx_.size());
  const int32_t* const ai = dIdx_.data();
  double* const a = dinv_.a.data();
  const double inv = 1.0 / pv;
  auto apply = [&](int i) {
    double* const col = a + size_t(i) * size_t(m);
    const double v = col[position];
    if (v == 0) return;
    const double vr = v * inv;
    col[position] = vr;
    for (int k = 0; k < na; ++k) col[ai[k]] -= av[ai[k]] * vr;
  };
  if (dRowPos_ == position && dRowVer_ == dinv_.updates) {
    for (int k = 0; k < dRowCount_; ++k) apply(dRowNz_[size_t(k)]);
  } else {
    for (int i = 0; i < m; ++i) apply(i);
  }
  dRowPos_ = -1;
  ++dinv_.updates;
  ++dstats_.updates;
  return true;
}

}  // namespace pinlp
