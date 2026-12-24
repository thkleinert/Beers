// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The certificate of an Optimal answer on an LP object, checked against
// the model the object holds and nothing else: for the engine tests that
// check an answer without a second solver.
#ifndef BEERS_CHECK_LP_ANSWER_CHECKS_HPP
#define BEERS_CHECK_LP_ANSWER_CHECKS_HPP 1

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "beers/lp_iface/BeersObjectLp.h"

namespace beers_test
{

// The last solve's solution is a primal-dual optimal pair of the model
// within `tol`: x within its bounds and the row values (the activities
// A x) within theirs, d = c - A^T y, the objective c^T x plus the offset,
// and, with a basis, the dual signs the basis statuses need in the model's
// sense (a basic variable has a zero reduced cost, a nonbasic one sits at
// the bound its status names and its dual does not improve, a free
// nonbasic one has a zero dual).  The answer needs a basis.  Primal and
// dual feasibility with complementary slackness make the point optimal
// within the tolerance.  Returns "" when it holds, else what fails.
inline std::string optimalityCertificate(const BeersObjectLp& lp, double tol)
{
  LpModel model;
  if (BeersObjectLp::fromHighsLp(lp.highs().getLp(), model) != LpReturn::kOk)
    return "model";
  const LpIndex n = model.num_col, m = model.num_row;
  if (!lp.highs().primalValuesValid() || !lp.highs().dualValuesValid()) return "no solution";
  const std::vector<double>& x = lp.colValues();
  const std::vector<double>& d = lp.colDuals();
  const std::vector<double>& r = lp.rowValues();
  const std::vector<double>& y = lp.rowDuals();
  if (LpIndex(x.size()) != n || LpIndex(d.size()) != n ||
      LpIndex(r.size()) != m || LpIndex(y.size()) != m)
    return "vector sizes";
  const auto close = [](double a, double b, double t) {
    return std::fabs(a - b) <=
           t * std::max(1.0, std::max(std::fabs(a), std::fabs(b)));
  };
  std::vector<double> activity(size_t(m), 0.0), aty(size_t(n), 0.0);
  std::vector<double> mag(size_t(n), 0.0);
  for (LpIndex j = 0; j < n; j++)
    for (LpIndex k = model.a_start[j]; k < model.a_start[j + 1]; k++)
      {
        activity[size_t(model.a_index[k])] += model.a_value[k] * x[size_t(j)];
        aty[size_t(j)] += model.a_value[k] * y[size_t(model.a_index[k])];
        mag[size_t(j)] += std::fabs(model.a_value[k] * y[size_t(model.a_index[k])]);
      }
  double cx = model.offset;
  for (LpIndex j = 0; j < n; j++)
    {
      const size_t q = size_t(j);
      cx += model.col_cost[q] * x[q];
      if (x[q] < model.col_lower[q] - tol * (1 + std::fabs(x[q])) ||
          x[q] > model.col_upper[q] + tol * (1 + std::fabs(x[q])))
        return "column " + std::to_string(j) + " outside its bounds";
      if (std::fabs(d[q] - (model.col_cost[q] - aty[q])) >
          tol * (1 + std::fabs(model.col_cost[q]) + mag[q]))
        return "column " + std::to_string(j) + ": d != c - A^T y";
    }
  for (LpIndex i = 0; i < m; i++)
    {
      const size_t q = size_t(i);
      if (!close(r[q], activity[q], tol))
        return "row " + std::to_string(i) + ": value != activity";
      if (r[q] < model.row_lower[q] - tol * (1 + std::fabs(r[q])) ||
          r[q] > model.row_upper[q] + tol * (1 + std::fabs(r[q])))
        return "row " + std::to_string(i) + " outside its bounds";
    }
  if (!close(lp.objectiveValue(), cx, tol)) return "objective != c^T x";
  // The dual signs are read against the basis statuses: a certificate
  // needs the basis (every caller's answer is a simplex vertex).
  if (!lp.highs().basisValid()) return "no basis";
  const double s = model.sense == LpSense::kMinimize ? 1.0 : -1.0;
  LpIndex basic = 0;
  for (LpIndex j = 0; j < n; j++)
    {
      const size_t q = size_t(j);
      const LpBasisStatus st = lp.colBasisStatus(j);
      const bool fixed = model.col_lower[q] == model.col_upper[q];
      const double dt = tol * (1 + std::fabs(model.col_cost[q]) + mag[q]);
      if (st == LpBasisStatus::kBasic)
        {
          ++basic;
          if (std::fabs(d[q]) > dt)
            return "column " + std::to_string(j) + ": basic with a reduced cost";
        }
      else if (st == LpBasisStatus::kLower)
        {
          if (!close(x[q], model.col_lower[q], tol) || (!fixed && s * d[q] < -dt))
            return "column " + std::to_string(j) + ": at its lower bound";
        }
      else if (st == LpBasisStatus::kUpper)
        {
          if (!close(x[q], model.col_upper[q], tol) || (!fixed && s * d[q] > dt))
            return "column " + std::to_string(j) + ": at its upper bound";
        }
      else if (std::fabs(d[q]) > dt)
        return "column " + std::to_string(j) + ": free nonbasic with a reduced cost";
    }
  for (LpIndex i = 0; i < m; i++)
    {
      const size_t q = size_t(i);
      const LpBasisStatus st = lp.rowBasisStatus(i);
      const bool fixed = model.row_lower[q] == model.row_upper[q];
      const double yt = tol * (1 + std::fabs(y[q]));
      if (st == LpBasisStatus::kBasic)
        {
          ++basic;
          if (std::fabs(y[q]) > yt)
            return "row " + std::to_string(i) + ": basic with a dual";
        }
      else if (st == LpBasisStatus::kLower)
        {
          if (!close(r[q], model.row_lower[q], tol) || (!fixed && s * y[q] < -yt))
            return "row " + std::to_string(i) + ": at its lower bound";
        }
      else if (st == LpBasisStatus::kUpper)
        {
          if (!close(r[q], model.row_upper[q], tol) || (!fixed && s * y[q] > yt))
            return "row " + std::to_string(i) + ": at its upper bound";
        }
      else if (std::fabs(y[q]) > yt)
        return "row " + std::to_string(i) + ": free nonbasic with a dual";
    }
  if (basic != m) return "basis with " + std::to_string(basic) + " basic variables";
  return "";
}

}  // namespace beers_test

#endif
