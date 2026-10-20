// Available under the MIT License; see LICENSE.
#include "lp_iface/pin/LpData.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace pinlp {

namespace {
double normalizedBound(double v) {
  if (v >= kLpInfiniteBound) return kLpInf;
  if (v <= -kLpInfiniteBound) return -kLpInf;
  return v;
}
bool fail(std::string* why, const char* text) {
  if (why) *why = text;
  return false;
}
}  // namespace

double LpData::originalValue(int32_t e, int col) const {
  return std::ldexp(colValue_[size_t(e)],
                    -(rowExp_[size_t(rowIndex_[size_t(e)])] + colExp_[size_t(col)]));
}

void LpData::computeScaling(bool scale) {
  rowExp_.assign(size_t(m_), 0);
  colExp_.assign(size_t(n_), 0);
  scalePasses_ = 0;
  const size_t nnz = rowIndex_.size();
  if (scale && nnz) {
    // log2 |a| from frexp: exact exponent + log2 of the mantissa.
    std::vector<double> la(nnz);
    for (size_t e = 0; e < nnz; ++e) {
      int ex = 0;
      const double mant = std::frexp(std::fabs(colValue_[e]), &ex);
      la[e] = double(ex) + std::log2(mant);
    }
    const double inf = std::numeric_limits<double>::infinity();
    std::vector<double> lo(size_t(std::max(m_, n_))), hi(lo.size());
    auto worstRowRatio = [&]() {
      std::fill(lo.begin(), lo.begin() + m_, inf);
      std::fill(hi.begin(), hi.begin() + m_, -inf);
      for (int j = 0; j < n_; ++j)
        for (int32_t e = colStart_[size_t(j)]; e < colStart_[size_t(j) + 1]; ++e) {
          const int i = rowIndex_[size_t(e)];
          const double v = la[size_t(e)] + rowExp_[size_t(i)] + colExp_[size_t(j)];
          lo[size_t(i)] = std::min(lo[size_t(i)], v);
          hi[size_t(i)] = std::max(hi[size_t(i)], v);
        }
      double worst = 0;
      for (int i = 0; i < m_; ++i)
        if (hi[size_t(i)] >= lo[size_t(i)]) worst = std::max(worst, hi[size_t(i)] - lo[size_t(i)]);
      return worst;
    };
    auto clampExp = [](double v) {
      return int32_t(std::max(-30.0, std::min(30.0, std::round(v))));
    };
    double before = worstRowRatio();
    for (int pass = 0; pass < 4; ++pass) {
      // Rows (lo/hi hold the row extremes of the current scaling, from the
      // initial or the previous pass's ratio evaluation).
      for (int i = 0; i < m_; ++i)
        if (hi[size_t(i)] >= lo[size_t(i)])
          rowExp_[size_t(i)] = clampExp(rowExp_[size_t(i)] - 0.5 * (lo[size_t(i)] + hi[size_t(i)]));
      // Columns.
      for (int j = 0; j < n_; ++j) {
        double l = inf, h = -inf;
        for (int32_t e = colStart_[size_t(j)]; e < colStart_[size_t(j) + 1]; ++e) {
          const double v = la[size_t(e)] + rowExp_[size_t(rowIndex_[size_t(e)])];
          l = std::min(l, v);
          h = std::max(h, v);
        }
        if (h >= l) colExp_[size_t(j)] = clampExp(-0.5 * (l + h));
      }
      scalePasses_ = pass + 1;
      const double after = worstRowRatio();
      // Ratios are log2 values: a 10% improvement of the ratio itself is
      // a decrease of log2(1/0.9) in log2 units.
      const bool small = after > before - std::log2(1.0 / 0.9);
      before = after;
      if (pass >= 1 && small) break;
    }
  }
  rowScale_.resize(size_t(m_));
  colScale_.resize(size_t(n_));
  for (int i = 0; i < m_; ++i) rowScale_[size_t(i)] = std::ldexp(1.0, rowExp_[size_t(i)]);
  for (int j = 0; j < n_; ++j) colScale_[size_t(j)] = std::ldexp(1.0, colExp_[size_t(j)]);
  // Apply (exact: powers of two).
  maxAbs_ = 0;
  minAbs_ = nnz ? std::numeric_limits<double>::infinity() : 0.0;
  for (int j = 0; j < n_; ++j) {
    const int cj = colExp_[size_t(j)];
    double norm2 = 0;
    for (int32_t e = colStart_[size_t(j)]; e < colStart_[size_t(j) + 1]; ++e) {
      const double a = std::ldexp(colValue_[size_t(e)], rowExp_[size_t(rowIndex_[size_t(e)])] + cj);
      colValue_[size_t(e)] = a;
      norm2 += a * a;
      maxAbs_ = std::max(maxAbs_, std::fabs(a));
      minAbs_ = std::min(minAbs_, std::fabs(a));
    }
    colNorm2_[j] = norm2;
    cost_[j] = std::ldexp(cost_[j], cj);
    colLower_[j] = std::ldexp(colLower_[j], -cj);
    colUpper_[j] = std::ldexp(colUpper_[j], -cj);
  }
  for (int i = 0; i < m_; ++i) {
    rowLower_[i] = std::ldexp(rowLower_[i], rowExp_[size_t(i)]);
    rowUpper_[i] = std::ldexp(rowUpper_[i], rowExp_[size_t(i)]);
  }
}

bool LpData::load(const LpModel& model, std::string* why, bool scale) {
  if (!model.consistent()) return fail(why, "inconsistent model");
  if (model.a_value.size() >= size_t(std::numeric_limits<int32_t>::max()))
    return fail(why, "nnz(A) too large");
  n_ = model.num_col;
  m_ = model.num_row;
  maximize_ = model.sense == LpSense::kMaximize;
  offset_ = model.offset;
  const double sign = maximize_ ? -1.0 : 1.0;

  cost_.resize(0);
  cost_.resize(size_t(n_));
  colLower_.resize(size_t(n_));
  colUpper_.resize(size_t(n_));
  rowLower_.resize(size_t(m_));
  rowUpper_.resize(size_t(m_));
  for (int j = 0; j < n_; ++j) {
    const double c = model.col_cost[j];
    if (!std::isfinite(c)) return fail(why, "non-finite cost");
    cost_[j] = sign * c;
    const double l = model.col_lower[j], u = model.col_upper[j];
    if (std::isnan(l) || std::isnan(u)) return fail(why, "NaN bound");
    colLower_[j] = normalizedBound(l);
    colUpper_[j] = normalizedBound(u);
  }
  for (int i = 0; i < m_; ++i) {
    const double l = model.row_lower[i], u = model.row_upper[i];
    if (std::isnan(l) || std::isnan(u)) return fail(why, "NaN bound");
    rowLower_[i] = normalizedBound(l);
    rowUpper_[i] = normalizedBound(u);
  }

  // CSC copy with zeros dropped and duplicates summed (stamp per column).
  colStart_.assign(size_t(n_) + 1, 0);
  rowIndex_.clear();
  rowIndex_.reserve(model.a_value.size());
  colValue_.clear();
  colValue_.reserve(model.a_value.size());
  std::vector<int32_t> where(size_t(m_), -1);
  maxAbs_ = 0;
  minAbs_ = std::numeric_limits<double>::infinity();
  colNorm2_.resize(size_t(n_));
  for (int j = 0; j < n_; ++j) {
    const int32_t begin = int32_t(rowIndex_.size());
    for (LpIndex k = model.a_start[j]; k < model.a_start[j + 1]; ++k) {
      const double a = model.a_value[k];
      if (!std::isfinite(a)) return fail(why, "non-finite coefficient");
      if (a == 0) continue;
      const int i = model.a_index[k];
      if (where[i] >= begin) {
        colValue_[size_t(where[i])] += a;
      } else {
        where[i] = int32_t(rowIndex_.size());
        rowIndex_.push_back(i);
        colValue_.push_back(a);
      }
    }
    // Remove entries that cancelled to zero through summation.
    int32_t out = begin;
    double norm2 = 0;
    for (int32_t k = begin; k < int32_t(rowIndex_.size()); ++k) {
      const double a = colValue_[size_t(k)];
      if (a == 0) continue;
      rowIndex_[size_t(out)] = rowIndex_[size_t(k)];
      colValue_[size_t(out)] = a;
      ++out;
      norm2 += a * a;
      maxAbs_ = std::max(maxAbs_, std::fabs(a));
      minAbs_ = std::min(minAbs_, std::fabs(a));
    }
    rowIndex_.resize(size_t(out));
    colValue_.resize(size_t(out));
    colStart_[size_t(j) + 1] = out;
    colNorm2_[j] = norm2;
  }
  if (rowIndex_.empty()) minAbs_ = 0;
  rowSortedColumns_ = true;
  for (int j = 0; j < n_ && rowSortedColumns_; ++j)
    for (int32_t k = colStart_[size_t(j)] + 1; k < colStart_[size_t(j) + 1]; ++k)
      if (rowIndex_[size_t(k) - 1] > rowIndex_[size_t(k)]) {
        rowSortedColumns_ = false;
        break;
      }
  computeScaling(scale);

  // CSR by counting sort, with cross maps.
  const size_t nnz = rowIndex_.size();
  rowStart_.assign(size_t(m_) + 1, 0);
  for (size_t k = 0; k < nnz; ++k) ++rowStart_[size_t(rowIndex_[k]) + 1];
  for (int i = 0; i < m_; ++i) rowStart_[size_t(i) + 1] += rowStart_[size_t(i)];
  colIndex_.resize(nnz);
  rowValue_.resize(0);
  rowValue_.resize(nnz);
  cscToCsr_.resize(nnz);
  csrToCsc_.resize(nnz);
  std::vector<int32_t> next(rowStart_.begin(), rowStart_.end() - 1);
  for (int j = 0; j < n_; ++j)
    for (int32_t k = colStart_[size_t(j)]; k < colStart_[size_t(j) + 1]; ++k) {
      const int32_t p = next[size_t(rowIndex_[size_t(k)])]++;
      colIndex_[size_t(p)] = j;
      rowValue_[size_t(p)] = colValue_[size_t(k)];
      cscToCsr_[size_t(k)] = p;
      csrToCsc_[size_t(p)] = k;
    }
  return true;
}

void EligibleRows::build(const LpData& lp, const uint8_t* eligible) {
  lp_ = &lp;
  const int n = lp.numCol(), m = lp.numRow();
  const size_t nnz = size_t(lp.numNz());
  eligible_.assign(size_t(n), 1);
  if (eligible)
    for (int j = 0; j < n; ++j) eligible_[size_t(j)] = eligible[j] ? 1 : 0;
  rowStart_.assign(lp.rowStart(), lp.rowStart() + m + 1);
  eligEnd_.resize(size_t(m));
  // Every slot below is written by the fill (one per CSC entry), so no
  // clearing and no per-call allocation (M4d item 3: cold restores rebuild
  // the partition, 13 us per call on general30).
  colOf_.resize(nnz);
  val_.resize(nnz);
  cscToRow_.resize(nnz);
  rowToCsc_.resize(nnz);
  const int32_t* const cstart = lp.colStart();
  const int32_t* const rindex = lp.rowIndex();
  const double* const cval = lp.colValue();
  // Eligible entries fill each row from the front, ineligible from the back.
  front_.assign(rowStart_.begin(), rowStart_.end() - 1);
  back_.assign(rowStart_.begin() + 1, rowStart_.end());
  int32_t* const front = front_.data();
  int32_t* const back = back_.data();
  int32_t* const colOf = colOf_.data();
  double* const val = val_.data();
  int32_t* const cscToRow = cscToRow_.data();
  int32_t* const rowToCsc = rowToCsc_.data();
  const uint8_t* const elig = eligible_.data();
  for (int j = 0; j < n; ++j) {
    const bool on = elig[j] != 0;
    for (int32_t e = cstart[j]; e < cstart[j + 1]; ++e) {
      const int i = rindex[e];
      const int32_t p = on ? front[i]++ : --back[i];
      colOf[p] = j;
      val[p] = cval[e];
      cscToRow[e] = p;
      rowToCsc[p] = e;
    }
  }
  for (int i = 0; i < m; ++i) eligEnd_[size_t(i)] = front[i];
}

void EligibleRows::setEligible(int j, bool on) {
  if ((eligible_[size_t(j)] != 0) == on) return;
  eligible_[size_t(j)] = on ? 1 : 0;
  const int32_t* const cstart = lp_->colStart();
  const int32_t* const rindex = lp_->rowIndex();
  for (int32_t e = cstart[j]; e < cstart[j + 1]; ++e) {
    const int i = rindex[e];
    const int32_t p = cscToRow_[size_t(e)];
    // on: swap with the first ineligible entry; off: with the last eligible.
    const int32_t q = on ? eligEnd_[size_t(i)] : eligEnd_[size_t(i)] - 1;
    if (p != q) {
      const int32_t eq = rowToCsc_[size_t(q)];
      std::swap(colOf_[size_t(p)], colOf_[size_t(q)]);
      std::swap(val_[size_t(p)], val_[size_t(q)]);
      rowToCsc_[size_t(p)] = eq;
      rowToCsc_[size_t(q)] = e;
      cscToRow_[size_t(eq)] = p;
      cscToRow_[size_t(e)] = q;
    }
    eligEnd_[size_t(i)] += on ? 1 : -1;
  }
}

void EligibleRows::applyStatusDiff(const int32_t* cols, const uint8_t* on,
                                   int count) {
  for (int k = 0; k < count; ++k) setEligible(cols[k], on[k] != 0);
}

bool EligibleRows::check(const LpData& lp) const {
  const int m = lp.numRow();
  for (int i = 0; i < m; ++i) {
    if (eligEnd_[size_t(i)] < rowStart_[size_t(i)] ||
        eligEnd_[size_t(i)] > rowStart_[size_t(i) + 1])
      return false;
    for (int32_t p = rowStart_[size_t(i)]; p < rowStart_[size_t(i) + 1]; ++p) {
      const int j = colOf_[size_t(p)];
      const bool inPrefix = p < eligEnd_[size_t(i)];
      if (inPrefix != (eligible_[size_t(j)] != 0)) return false;
      const int32_t e = rowToCsc_[size_t(p)];
      if (cscToRow_[size_t(e)] != p || lp.rowIndex()[e] != i ||
          lp.colValue()[e] != val_[size_t(p)])
        return false;
      if (e < lp.colStart()[j] || e >= lp.colStart()[j + 1]) return false;
    }
  }
  return true;
}

}  // namespace pinlp
