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
  seen_.setup(lp.numCol() + m);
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
    seen_.reset();
    posOfMinorCol_.clear();
    for (int r = 0; r < m; ++r) {
      const int j = head[r];
      if (j < 0 || j >= n + m || seen_.marked(j)) {
        spare_.push_back(std::move(ep));
        return false;
      }
      seen_.mark(j);
      if (j >= n)
        e.logicalPos[size_t(j - n)] = r;
      else
        posOfMinorCol_.push_back(r);
    }
    const int k = int(posOfMinorCol_.size());
    e.k = k;
    rowOfMinorRow_.clear();
    e.rowTag.resize(size_t(m));
    e.slackPos.resize(size_t(m));
    e.numDeferred = 0;
    for (int i = 0; i < m; ++i) {
      if (e.logicalPos[size_t(i)] < 0) {
        minorRowOfRow_[size_t(i)] = int32_t(rowOfMinorRow_.size());
        rowOfMinorRow_.push_back(i);
        e.rowTag[size_t(i)] = kRowMinor;
        e.slackPos[size_t(i)] = -1;
      } else {
        minorRowOfRow_[size_t(i)] = -1;
        const bool deferred = rowLower && rowUpper && rowLower[i] == -kLpInf &&
                              rowUpper[i] == kLpInf;
        e.rowTag[size_t(i)] = deferred ? kRowDeferred : kRowSlack;
        e.slackPos[size_t(i)] = deferred ? -1 : e.logicalPos[size_t(i)];
        e.numDeferred += deferred;
      }
    }
    if (int(rowOfMinorRow_.size()) != k) {
      spare_.push_back(std::move(ep));
      return false;
    }
    // Gather the minor column-wise in local coordinates.
    mStart_.resize(size_t(k) + 1);
    mIdx_.clear();
    mVal_.clear();
    e.structuralNnz = 0;
    e.a21Nnz = 0;
    for (int c = 0; c < k; ++c) {
      mStart_[size_t(c)] = int32_t(mIdx_.size());
      const int j = head[posOfMinorCol_[size_t(c)]];
      e.structuralNnz += cstart[j + 1] - cstart[j];
      for (int32_t q = cstart[j]; q < cstart[j + 1]; ++q) {
        const int lr = minorRowOfRow_[size_t(rindex[q])];
        if (lr < 0) {
          ++e.a21Nnz;
          continue;
        }
        mIdx_.push_back(lr);
        mVal_.push_back(cval[q]);
      }
    }
    mStart_[size_t(k)] = int32_t(mIdx_.size());
    const bool full = e.minor.build(k, mStart_.data(), mIdx_.data(), mVal_.data(),
                                    tol_, threshold, ws_);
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
    }
    const auto& pivOfRow = e.minor.pivotOfRow();
    for (int i = 0; i < m; ++i) {
      const int lr = minorRowOfRow_[size_t(i)];
      e.pivotOfRow[size_t(i)] = lr >= 0 ? pivOfRow[size_t(lr)] : -1;
    }
    e.etas.reset(m, rowIndex_);
    current_ = std::move(ep);
    return true;
  }
  e.varOfPivot.clear();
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
  // x_S into positions, then x_L += A21 x_S (tight masked loop).
  const int32_t* const cstart = lp_->colStart();
  const int32_t* const rindex = lp_->rowIndex();
  const double* const cval = lp_->colValue();
  const int32_t* const slack = e.slackPos.data();
  const int32_t* const posOfPivot = e.posOfPivot.data();
  const int32_t* const varOfPivot = e.varOfPivot.data();
  const double* const w = work_.values();
  auto expand = [&](int t) {
    const double wt = w[t];
    out.add(posOfPivot[t], wt);
    const int j = varOfPivot[t];
    for (int32_t q = cstart[j], end = cstart[j + 1]; q < end; ++q) {
      const int r = slack[rindex[q]];
      if (r >= 0) out.add(r, cval[q] * wt);
    }
  };
  if (work_.indexed()) {
    const int32_t* const idx = work_.index();
    for (int a = 0, na = work_.count(); a < na; ++a)
      if (w[idx[a]] != 0) expand(idx[a]);
  } else {
    for (int t = 0, k = e.k; t < k; ++t)
      if (w[t] != 0) expand(t);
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
  const int32_t* const rstart = lp_->rowStart();
  const int32_t* const cindex = lp_->colIndex();
  const double* const rval = lp_->rowValue();
  const int32_t* const pivotOfVar = e.pivotOfVar.data();
  const int32_t* const head0 = e.head0.data();
  const double* const cv = c.values();
  auto gather = [&](int r) {
    const double v = cv[r];
    const int j = head0[r];
    if (j >= n) {
      const int i = j - n;
      y.add(i, -v);
      for (int32_t q = rstart[i], end = rstart[i + 1]; q < end; ++q) {
        const int t = pivotOfVar[cindex[q]];
        if (t >= 0) work_.add(t, rval[q] * v);
      }
    } else {
      work_.add(pivotOfVar[j], v);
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
