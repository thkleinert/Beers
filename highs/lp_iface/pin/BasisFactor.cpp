// Available under the MIT License; see LICENSE.
#include "lp_iface/pin/BasisFactor.h"

#include <algorithm>
#include <cmath>

namespace pinlp {

namespace {
constexpr int kMaxSpareEpochs = 8;
}  // namespace

void BasisFactor::setup(const LpData& lp, const Tolerances& tol, bool rowIndex) {
  lp_ = &lp;
  tol_ = tol;
  rowIndex_ = rowIndex;
  current_.reset();
  spare_.clear();
  const int m = lp.numRow();
  work_.setup(m, tol_.indexedFill);
  minorRowOfRow_.assign(size_t(m), -1);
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
  accuracyFailure_ = deferredActivation_ = updateRejected_ = false;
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
    const bool full = e.minor.build(k, mStart_.data(), mEnd_.data(), rindex, cval,
                                    minorRowOfRow_.data(), tol_, threshold, ws_,
                                    &e.a21Col);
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
    e.etas.reset(m, rowIndex_);
    current_ = std::move(ep);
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
    e.minor.solveUpper(work_, ps[1], tol_, pathMode_, ws_);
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
  e.etas.applyForward(out);
  out.pack(tol_.drop);
}

void BasisFactor::solveColumn(const IndexedVector& rhs, IndexedVector& out,
                              SolveClass cls) {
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
}

void BasisFactor::solveVariable(int j, IndexedVector& out, SolveClass cls) {
  out.clear();
  work_.setDim(current_->k);
  const int n = lp_->numCol();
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
}

void BasisFactor::solveRow(IndexedVector& c, IndexedVector& y, SolveClass cls) {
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
    etas.applyBackward(c, rowPath);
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
}

bool BasisFactor::update(int position, const IndexedVector& alphaCol) {
  if (!current_->etas.append(position, alphaCol, tol_)) {
    updateRejected_ = true;
    return false;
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
  return update(position, alpha);
}

bool BasisFactor::rowNormsSquared(double* w) {
  if (!current_ || current_->etas.count() != 0) return false;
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
  for (int r0 = 0; r0 < m; r0 += NB) {
    const int nb = std::min(NB, m - r0);
    double base[NB] = {0, 0, 0, 0, 0, 0, 0, 0};
    for (int b = 0; b < nb; ++b) {
      const int r = r0 + b;
      const int t0 = pivotOfPos[r];
      if (t0 >= 0) {
        X[size_t(t0) * NB + b] = 1.0;
      } else {
        base[b] = 1.0;
        for (int32_t q = aStart[r], end = aStart[r + 1]; q < end; ++q)
          X[size_t(aPivot[q]) * NB + b] += aValue[q];
      }
    }
    if (k) e.minor.solveTransposedBlock(X);
    double acc[NB] = {0, 0, 0, 0, 0, 0, 0, 0};
    for (int t = 0; t < k; ++t) {
      double* const xt = X + size_t(t) * NB;
      for (int b = 0; b < NB; ++b) {
        acc[b] += xt[b] * xt[b];
        xt[b] = 0;
      }
    }
    for (int b = 0; b < nb; ++b) w[r0 + b] = base[b] + acc[b];
  }
  return true;
}

FactorMark BasisFactor::mark() const {
  FactorMark mk;
  if (!current_) return mk;
  mk.epoch = current_;
  mk.t = current_->etas.count();
  mk.serial = current_->etas.serial(mk.t);
  mk.epochId = current_->etas.serial(0);
  return mk;
}

bool BasisFactor::restore(const FactorMark& mk) {
  if (!mk.epoch || mk.t < 0) return false;
  EtaFile& etas = mk.epoch->etas;
  if (mk.t > etas.count() || etas.serial(mk.t) != mk.serial ||
      etas.serial(0) != mk.epochId)
    return false;
  if (mk.epoch != current_) {
    for (size_t a = 0; a < spare_.size(); ++a)
      if (spare_[a] == mk.epoch) {
        spare_.erase(spare_.begin() + long(a));
        break;
      }
    if (current_) spare_.push_back(std::move(current_));
    current_ = mk.epoch;
  }
  etas.truncate(mk.t);
  updateRejected_ = false;
  return true;
}

RefactorReason BasisFactor::refactorReason() const {
  if (!current_) return RefactorReason::kUpdateCount;
  if (accuracyFailure_) return RefactorReason::kAccuracy;
  if (updateRejected_) return RefactorReason::kUpdateRejected;
  if (deferredActivation_) return RefactorReason::kDeferredActivation;
  const FactorEpoch& e = *current_;
  if (e.etas.count() >= tol_.maxUpdates) return RefactorReason::kUpdateCount;
  const double base = double(e.minor.fill() + e.structuralNnz);
  if (double(e.etas.liveEntries()) > tol_.workTrigger * base)
    return RefactorReason::kEtaWork;
  if (e.etas.hasRowIndex() &&
      double(e.etas.rowIndexEntries()) >
          tol_.rowIndexPoolTrigger * (double(e.minor.fill()) + e.numRow))
    return RefactorReason::kRowIndexPool;
  return RefactorReason::kNone;
}

}  // namespace pinlp
