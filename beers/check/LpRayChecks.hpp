// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The checks of an Unbounded answer's primal ray on the original data,
// shared by the engine's unit programs: the exact check, and the check at
// the rounding of the rows for a tolerance claim.
#ifndef BEERS_CHECK_LP_RAY_CHECKS_HPP
#define BEERS_CHECK_LP_RAY_CHECKS_HPP 1

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

#include "beers/lp/LpTypes.h"

namespace beers_test
{

// Exact sign of sum_k a_k b_k: each product split exactly (fma), then
// error-free vector-sum passes (two-sum, ascending magnitude) until the
// pass's sum is exact or dominates its rounding errors.  kUndetermined:
// a product outside the range the splitting is exact in, or no
// convergence.
enum class DotSign : int { kNegative = -1, kZero = 0, kPositive = 1, kUndetermined = 2 };

inline DotSign exactDotSign(const std::vector<std::pair<double, double>>& prods)
{
  std::vector<double> t;
  for (const auto& pr : prods)
    {
      const double p = pr.first * pr.second;
      if (p == 0 && pr.first != 0 && pr.second != 0) return DotSign::kUndetermined;
      if (p == 0) continue;
      if (!(std::fabs(p) >= 1.2e-271 && std::fabs(p) <= 1e301)) return DotSign::kUndetermined;
      t.push_back(p);
      t.push_back(std::fma(pr.first, pr.second, -p));
    }
  for (int pass = 0; pass < 200; ++pass)
    {
      std::sort(t.begin(), t.end(),
                [](double a, double b) { return std::fabs(a) < std::fabs(b); });
      double sum = 0;
      std::vector<double> err;
      for (double x : t)
        {
          const double ns = sum + x;
          const double bv = ns - sum;
          const double e = (sum - (ns - bv)) + (x - bv);
          sum = ns;
          if (e != 0) err.push_back(e);
        }
      if (err.empty()) return sum > 0 ? DotSign::kPositive : sum < 0 ? DotSign::kNegative : DotSign::kZero;
      // The pass preserved the exact total sum + sum(err); the sum decides
      // its sign once it dominates the errors by a margin far above the
      // rounding of their magnitude sum.
      double errAbs = 0;
      for (double e : err) errAbs += std::fabs(e);
      if (std::fabs(sum) > 2 * errAbs) return sum > 0 ? DotSign::kPositive : DotSign::kNegative;
      err.push_back(sum);
      t.swap(err);
    }
  return DotSign::kUndetermined;
}

// The ray r proves unboundedness exactly (the starting point is the
// caller's to check): every structural moves towards an infinite bound,
// every row activity (A r)_i, signed exactly, towards an infinite row bound
// (a row bounded on both sides: exactly zero), and c^T r < 0 exactly in
// the model's sense.
inline bool unboundedRayExact(const ::LpModel& md,
                              const std::vector<double>& r, std::string* why)
{
  const double inf = ::kLpInf;
  if (int(r.size()) != md.num_col)
    {
      *why = "no primal ray";
      return false;
    }
  const double sense = md.sense == ::LpSense::kMaximize ? -1.0 : 1.0;
  std::vector<std::pair<double, double>> cost;
  std::vector<std::vector<std::pair<double, double>>> rows(size_t(md.num_row));
  for (int j = 0; j < md.num_col; ++j)
    {
      const double rj = r[size_t(j)];
      if (rj == 0) continue;
      if ((rj > 0 && md.col_upper[size_t(j)] < inf) ||
          (rj < 0 && md.col_lower[size_t(j)] > -inf))
        {
          *why = "column " + std::to_string(j) + " blocked";
          return false;
        }
      cost.push_back({sense * md.col_cost[size_t(j)], rj});
      for (::LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e)
        rows[size_t(md.a_index[size_t(e)])].push_back({md.a_value[size_t(e)], rj});
    }
  if (exactDotSign(cost) != DotSign::kNegative)
    {
      *why = "c^T r not improving";
      return false;
    }
  for (int i = 0; i < md.num_row; ++i)
    {
      const DotSign sg = exactDotSign(rows[size_t(i)]);
      if (sg == DotSign::kUndetermined || (sg == DotSign::kPositive && md.row_upper[size_t(i)] < inf) ||
          (sg == DotSign::kNegative && md.row_lower[size_t(i)] > -inf))
        {
          *why = "row " + std::to_string(i) + " blocked (sign " + std::to_string(int(sg)) + ")";
          return false;
        }
    }
  return true;
}

// Unbounded at tolerance, for the ray of a tolerance claim (beers_lp.md,
// section 2.7), on the original data.  With x the exported point and r the
// exported ray, it holds when
//  - x is within 1e-7 of every column bound and 1e-6 of every row bound
//    (the point the ray starts from; the KKT primal tolerance, and a row
//    allowance for its activity summed over many terms);
//  - r_j moves no column towards a finite bound (r_j > 0 needs u_j
//    infinite, r_j < 0 needs l_j infinite);
//  - every row's activity a_i^T r, summed in long double, moves only
//    towards infinite sides: a_i^T r > tau_i needs an infinite upper
//    bound, a_i^T r < -tau_i an infinite lower one, with
//    tau_i = 1e-13 sum_j |a_ij r_j|;
//  - c^T r < -1e-12 sum_j |c_j r_j| (improving beyond rounding, in the
//    model's sense).
// tau_i is the scale of a residue that is rounding, not direction: r is
// computed in double through the factor, so an entry carries a relative
// error of a few units in the last place, 2^-53 = 1.1e-16, and a row of
// n_i entries sums them to at most about n_i 2^-53 sum_j |a_ij r_j|.
// 1e-13 is that bound for rows of up to 900 entries, and it is relative to
// the row's own magnitude, so it holds whatever the scale of the LP's
// data.  An exact ray passes it; a residue from a direction error is
// orders above it (the dual simplex program's checker self-test and its
// instances part check that a ray with one entry moved by a relative 1e-9,
// and the negated ray, fail it).
inline bool unboundedRayAtTolerance(const ::LpModel& md,
                                    const std::vector<double>& x,
                                    const std::vector<double>& r, std::string* why)
{
  const double inf = ::kLpInf;
  if (int(r.size()) != md.num_col || int(x.size()) != md.num_col)
    {
      *why = "no primal ray";
      return false;
    }
  long double cr = 0;
  double crAbs = 0;
  std::vector<long double> ar(size_t(md.num_row), 0.0L);
  std::vector<double> arAbs(size_t(md.num_row), 0.0), act(size_t(md.num_row), 0.0);
  for (int j = 0; j < md.num_col; ++j)
    {
      const double rj = r[size_t(j)], xj = x[size_t(j)];
      if (xj < md.col_lower[size_t(j)] - 1e-7 || xj > md.col_upper[size_t(j)] + 1e-7)
        {
          *why = "point outside column " + std::to_string(j);
          return false;
        }
      if ((rj > 0 && md.col_upper[size_t(j)] < inf) ||
          (rj < 0 && md.col_lower[size_t(j)] > -inf))
        {
          *why = "column " + std::to_string(j) + " blocked";
          return false;
        }
      cr += static_cast<long double>(md.col_cost[size_t(j)]) * rj;
      crAbs += std::fabs(md.col_cost[size_t(j)] * rj);
      for (::LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e)
        {
          const size_t i = size_t(md.a_index[size_t(e)]);
          ar[i] += static_cast<long double>(md.a_value[size_t(e)]) * rj;
          arAbs[i] += std::fabs(md.a_value[size_t(e)] * rj);
          act[i] += md.a_value[size_t(e)] * xj;
        }
    }
  for (int i = 0; i < md.num_row; ++i)
    {
      const double a = double(ar[size_t(i)]);
      const double tau = 1e-13 * arAbs[size_t(i)];
      if (act[size_t(i)] < md.row_lower[size_t(i)] - 1e-6 ||
          act[size_t(i)] > md.row_upper[size_t(i)] + 1e-6)
        {
          *why = "point outside row " + std::to_string(i);
          return false;
        }
      if ((a > tau && md.row_upper[size_t(i)] < inf) ||
          (a < -tau && md.row_lower[size_t(i)] > -inf))
        {
          *why = "row " + std::to_string(i) + " blocked";
          return false;
        }
    }
  const double c = double(cr) * (md.sense == ::LpSense::kMaximize ? -1.0 : 1.0);
  if (!(c < -1e-12 * crAbs))
    {
      *why = "ray not improving";
      return false;
    }
  return true;
}

}  // namespace beers_test

#endif
