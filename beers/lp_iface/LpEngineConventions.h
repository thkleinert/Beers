// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The conventions between the Beers LP engine and the simplex interface,
// in neutral types: the basis status of an engine variable (a fixed
// nonbasic one by the sign of its dual), the sign of the logical column
// and the condition of the basis matrix. The engine implementation of the
// simplex solver serves both of its paths with them: its own engine
// (BeersSimplexOwnEngine) and the routes' engine states
// (BeersLpNodeState, which BeersSimplexRoutesHost reads). The engine's
// and the routes' statuses as the object's model status name the object's
// types: they are with the object's type conversions, on the side of the
// units that may name them.
#ifndef LP_IFACE_LP_ENGINE_CONVENTIONS_H_
#define LP_IFACE_LP_ENGINE_CONVENTIONS_H_

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "beers/lp/DualState.h"
#include "beers/lp/LpTypes.h"

namespace lp_engine_conventions {

// ---- Basis status ---------------------------------------------------------

// The interface status of an engine status other than kVarFixed: basic,
// nonbasic at the upper bound, nonbasic free (kZero); every other status
// (kVarLower) is nonbasic at the lower bound.
inline LpBasisStatus statusNotFixed(const uint8_t status) {
  switch (status) {
    case beers::lp::kVarBasic:
      return LpBasisStatus::kBasic;
    case beers::lp::kVarUpper:
      return LpBasisStatus::kUpper;
    case beers::lp::kVarFree:
      return LpBasisStatus::kZero;
    default:
      return LpBasisStatus::kLower;
  }
}

// A fixed nonbasic variable (kVarFixed) by the sign of its dual: a column
// with a dual >= 0 is at its lower bound, else at its upper bound; a row's
// dual is reported with the opposite sign, so a row with a dual <= 0 is at
// its lower bound, else at its upper bound. A NaN dual gives kUpper.
inline LpBasisStatus statusFixedCol(const double col_dual) {
  return col_dual >= 0 ? LpBasisStatus::kLower : LpBasisStatus::kUpper;
}
inline LpBasisStatus statusFixedRow(const double row_dual) {
  return row_dual <= 0 ? LpBasisStatus::kLower : LpBasisStatus::kUpper;
}

// ---- Sign of the logical column -------------------------------------------

// The interface's basis matrix has the logical column +e_i, the engine's
// -e_i: B = B_engine D with D = -1 at the basis positions of logicals
// (head[r] >= num_col). A row of B^-1 or of the tableau at such a position,
// and the entries of a solve with B (or of B^-1 times a column) at such
// positions, change sign.
inline bool logicalAt(const int32_t* head, const int position,
                      const int num_col) {
  return head[size_t(position)] >= num_col;
}
inline void negateAtLogicals(const int32_t* head, const int num_row,
                             const int num_col, double* values) {
  for (int r = 0; r < num_row; ++r)
    if (head[size_t(r)] >= num_col) values[size_t(r)] = -values[size_t(r)];
}

// ---- Condition of the basis matrix ----------------------------------------

// ||B||_1 of the interface's basis matrix: the largest absolute column sum,
// a basic structural's column of the column-wise matrix (start, value) and
// a basic logical's +e_i (sum 1).
template <typename Head, typename Index>
double basisMatrixNorm1(const Head* head, const int num_row,
                        const int num_col, const Index* start,
                        const double* value) {
  double norm_b = 0;
  for (int r = 0; r < num_row; ++r) {
    const int v = int(head[size_t(r)]);
    double c_norm = 0;
    if (v < num_col)
      for (Index e = start[size_t(v)]; e < start[size_t(v) + 1]; ++e)
        c_norm += std::fabs(value[size_t(e)]);
    else
      c_norm = 1;
    norm_b = std::max(norm_b, c_norm);
  }
  return norm_b;
}

// The two forms of the condition ||B^-1||_1 ||B||_1 differ: the own
// engine's (conditionBySolves) solves with B and gives Hager's estimate of
// ||B^-1||_1 unless asked for the exact value (one solve per column); the
// routes' (conditionByInverseRows) reads every row of B^-1, which is what
// the routes serve, and always gives the exact value. Both return kLpInf
// when a solve or a row fails.

// The own engine's form: solve(rhs, out, transpose) solves with B
// (transpose: with B^T) and returns false on a failure. Hager's estimate
// takes five passes at most, as the HiGHS simplex computes it.
template <typename Solve>
double conditionBySolves(const double norm_b, const int num_row,
                         const bool exact, Solve solve) {
  const int m = num_row;
  const size_t dim = static_cast<size_t>(m);
  std::vector<double> x(dim), y(dim), z(dim), w(dim);
  if (exact) {
    // ||B^-1||_1: the largest column sum (signs do not matter)
    double norm_binv = 0;
    for (int r = 0; r < m; ++r) {
      std::fill(x.begin(), x.end(), 0.0);
      x[size_t(r)] = 1;
      if (!solve(x.data(), y.data(), false)) return kLpInf;
      double c_norm = 0;
      for (int i = 0; i < m; ++i) c_norm += std::fabs(y[size_t(i)]);
      norm_binv = std::max(norm_binv, c_norm);
    }
    return norm_binv * norm_b;
  }
  // Hager's estimate of ||B^-1||_1, as the HiGHS simplex computes it
  std::fill(x.begin(), x.end(), 1.0 / m);
  double norm_binv = 0;
  for (int pass = 1; pass <= 5; ++pass) {
    if (!solve(x.data(), y.data(), false)) return kLpInf;
    for (int r = 0; r < m; ++r)
      w[size_t(r)] = y[size_t(r)] > 0 ? 1.0 : y[size_t(r)] < 0 ? -1.0 : 0.0;
    if (!solve(w.data(), z.data(), true)) return kLpInf;
    double norm_z = 0, ztx = 0;
    int argmax = 0;
    norm_binv = 0;
    for (int r = 0; r < m; ++r) {
      const double a = std::fabs(z[size_t(r)]);
      if (a > norm_z) {
        norm_z = a;
        argmax = r;
      }
      ztx += z[size_t(r)] * x[size_t(r)];
      norm_binv += std::fabs(y[size_t(r)]);
    }
    if (norm_z <= ztx) break;
    std::fill(x.begin(), x.end(), 0.0);
    x[size_t(argmax)] = 1;
  }
  return norm_binv * norm_b;
}

// The routes' form: row(r, out) writes row r of B^-1 densely and returns
// false on a failure. ||B^-1||_1 is the largest column sum, accumulated
// over the rows.
template <typename Row>
double conditionByInverseRows(const double norm_b, const int num_row,
                              Row row) {
  const size_t m = size_t(num_row);
  std::vector<double> row_values(m), column_sum(m, 0.0);
  for (int r = 0; r < num_row; ++r) {
    if (!row(r, row_values.data())) return kLpInf;
    for (size_t i = 0; i < m; ++i) column_sum[i] += std::fabs(row_values[i]);
  }
  return norm_b * *std::max_element(column_sum.begin(), column_sum.end());
}

}  // namespace lp_engine_conventions

#endif  // LP_IFACE_LP_ENGINE_CONVENTIONS_H_
