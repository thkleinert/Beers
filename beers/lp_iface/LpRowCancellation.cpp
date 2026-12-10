/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/LpRowCancellation.cpp
 * @brief Cancellation of a dense row against an equation
 * (LpRowCancellation.h).
 */
#include "beers/lp_iface/LpRowCancellation.h"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace {

// The engine's dense-row rule (beers/lp/LpData.cpp).
constexpr double kDenseRowShare = 0.3;
constexpr double kDenseRowMinEntries = 200;
// The largest |s| taken: s multiplies the equation's residual in the
// cancelled row (the LP presolve's sparsification takes the same bound).
constexpr double kMaxScale = 1e3;

}  // namespace

double lpDenseRowEntries(LpIndex num_col) {
  return std::max(kDenseRowShare * double(num_col), kDenseRowMinEntries);
}

bool cancelDenseRows(const LpModel& in, LpModel& out,
                     std::vector<LpRowCancellation>& cancellations) {
  out.clear();
  cancellations.clear();
  const LpIndex n = in.num_col, m = in.num_row;
  if (n <= 0 || m < 2 || !in.consistent()) return false;
  // Row-wise copy.
  std::vector<int64_t> row_start(size_t(m) + 1, 0);
  for (LpIndex k : in.a_index) ++row_start[size_t(k) + 1];
  for (LpIndex i = 0; i < m; ++i) row_start[size_t(i) + 1] += row_start[size_t(i)];
  const double dense = lpDenseRowEntries(n);
  bool any_dense = false;
  for (LpIndex i = 0; i < m && !any_dense; ++i)
    any_dense = double(row_start[size_t(i) + 1] - row_start[size_t(i)]) > dense;
  if (!any_dense) return false;
  std::vector<LpIndex> row_col(in.a_index.size());
  std::vector<double> row_val(in.a_index.size());
  {
    std::vector<int64_t> fill(row_start.begin(), row_start.end() - 1);
    for (LpIndex j = 0; j < n; ++j)
      for (LpIndex e = in.a_start[size_t(j)]; e < in.a_start[size_t(j) + 1]; ++e) {
        const int64_t p = fill[size_t(in.a_index[size_t(e)])]++;
        row_col[size_t(p)] = j;
        row_val[size_t(p)] = in.a_value[size_t(e)];
      }
  }
  const auto row_size = [&](LpIndex i) {
    return row_start[size_t(i) + 1] - row_start[size_t(i)];
  };
  const auto is_equation = [&](LpIndex i) {
    return in.row_lower[size_t(i)] == in.row_upper[size_t(i)] &&
           std::isfinite(in.row_lower[size_t(i)]);
  };
  std::vector<double> value(size_t(n), 0.0);  // the dense row, by column
  std::vector<double> ratio;
  for (LpIndex r = 0; r < m; ++r) {
    const int64_t nr = row_size(r);
    if (double(nr) <= dense) continue;
    for (int64_t p = row_start[size_t(r)]; p < row_start[size_t(r) + 1]; ++p)
      value[size_t(row_col[size_t(p)])] = row_val[size_t(p)];
    LpRowCancellation best;
    int64_t best_cancelled = 0;
    for (LpIndex e = 0; e < m; ++e) {
      const int64_t ne = row_size(e);
      // At least half of the row's entries must cancel.
      if (e == r || ne < 2 || 2 * ne < nr || ne > nr || !is_equation(e))
        continue;
      ratio.clear();
      bool contained = true;
      for (int64_t p = row_start[size_t(e)]; p < row_start[size_t(e) + 1]; ++p) {
        const double a = value[size_t(row_col[size_t(p)])];
        if (a == 0) {
          contained = false;
          break;
        }
        ratio.push_back(a / row_val[size_t(p)]);
      }
      if (!contained) continue;
      // The most frequent ratio (the smallest on a tie).
      std::sort(ratio.begin(), ratio.end());
      double scale = 0;
      int64_t run_best = 0;
      for (size_t a = 0; a < ratio.size();) {
        size_t b = a;
        while (b < ratio.size() && ratio[b] == ratio[a]) ++b;
        if (int64_t(b - a) > run_best) {
          run_best = int64_t(b - a);
          scale = ratio[a];
        }
        a = b;
      }
      if (scale == 0 || !(std::fabs(scale) <= kMaxScale)) continue;
      int64_t cancelled = 0;
      for (int64_t p = row_start[size_t(e)]; p < row_start[size_t(e) + 1]; ++p)
        cancelled += value[size_t(row_col[size_t(p)])] - scale * row_val[size_t(p)] == 0;
      if (10 * cancelled < 9 * ne || 2 * cancelled < nr) continue;
      if (cancelled > best_cancelled) {
        best_cancelled = cancelled;
        best.row = r;
        best.equation = e;
        best.scale = scale;
      }
    }
    for (int64_t p = row_start[size_t(r)]; p < row_start[size_t(r) + 1]; ++p)
      value[size_t(row_col[size_t(p)])] = 0;
    if (best.row >= 0) cancellations.push_back(best);
  }
  if (cancellations.empty()) return false;
  // The cancelled LP: every cancelled row's entries a_rj - s a_ej (exact
  // zeros dropped; the equation's support lies in the row's, so nothing
  // is filled in), its bounds moved by s rhs_e.
  out = in;
  std::vector<double> eq_value(size_t(n), 0.0);
  std::vector<double> new_value(row_val);
  std::vector<char> keep(row_val.size(), 1);
  for (const LpRowCancellation& c : cancellations) {
    for (int64_t p = row_start[size_t(c.equation)]; p < row_start[size_t(c.equation) + 1]; ++p)
      eq_value[size_t(row_col[size_t(p)])] = row_val[size_t(p)];
    for (int64_t p = row_start[size_t(c.row)]; p < row_start[size_t(c.row) + 1]; ++p) {
      const double a = eq_value[size_t(row_col[size_t(p)])];
      if (a == 0) continue;
      new_value[size_t(p)] = row_val[size_t(p)] - c.scale * a;
      if (new_value[size_t(p)] == 0) keep[size_t(p)] = 0;
    }
    for (int64_t p = row_start[size_t(c.equation)]; p < row_start[size_t(c.equation) + 1]; ++p)
      eq_value[size_t(row_col[size_t(p)])] = 0;
    const double shift = c.scale * in.row_lower[size_t(c.equation)];
    if (std::isfinite(out.row_lower[size_t(c.row)])) out.row_lower[size_t(c.row)] -= shift;
    if (std::isfinite(out.row_upper[size_t(c.row)])) out.row_upper[size_t(c.row)] -= shift;
  }
  // Column-wise again, rows ascending within each column as the row-wise
  // pass visits them.
  std::vector<LpIndex> col_count(size_t(n) + 1, 0);
  for (size_t p = 0; p < row_col.size(); ++p)
    if (keep[p]) ++col_count[size_t(row_col[p]) + 1];
  out.a_start.assign(size_t(n) + 1, 0);
  for (LpIndex j = 0; j < n; ++j) out.a_start[size_t(j) + 1] = out.a_start[size_t(j)] + col_count[size_t(j) + 1];
  const size_t nnz = size_t(out.a_start[size_t(n)]);
  out.a_index.assign(nnz, 0);
  out.a_value.assign(nnz, 0.0);
  std::vector<LpIndex> fill(out.a_start.begin(), out.a_start.end() - 1);
  for (LpIndex i = 0; i < m; ++i)
    for (int64_t p = row_start[size_t(i)]; p < row_start[size_t(i) + 1]; ++p) {
      if (!keep[size_t(p)]) continue;
      const LpIndex q = fill[size_t(row_col[size_t(p)])]++;
      out.a_index[size_t(q)] = i;
      out.a_value[size_t(q)] = new_value[size_t(p)];
    }
  return true;
}

void restoreRowDuals(const std::vector<LpRowCancellation>& cancellations,
                     std::vector<double>& row_dual) {
  for (const LpRowCancellation& c : cancellations)
    row_dual[size_t(c.equation)] -= c.scale * row_dual[size_t(c.row)];
}
