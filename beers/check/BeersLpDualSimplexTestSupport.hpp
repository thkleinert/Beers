// The helpers of the Beers LP dual simplex test program
// (beers-test-lp-dual-simplex): the model builders, the reference solve and
// the checks its source files share.
#ifndef BEERS_CHECK_BEERS_LP_DUAL_SIMPLEX_TEST_SUPPORT_HPP
#define BEERS_CHECK_BEERS_LP_DUAL_SIMPLEX_TEST_SUPPORT_HPP 1

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <list>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "Highs.h"
#include "beers/lp/Env.h"
#include "beers/lp/Timers.h"
#include "beers/lp/DualSimplex.h"
#include "beers/lp_iface/LpRequestDump.h"

#include "TestUtil.hpp"

using namespace beers::lp;

namespace {

using beers_test::quiet::check;

std::string fmt(double v) {
  char b[64];
  std::snprintf(b, sizeof b, "%.12g", v);
  return b;
}

// ---- model helpers ---------------------------------------------------------

const double inf = kLpInf;

struct Dense {
  int m = 0, n = 0;
  std::vector<double> a;  // row-major m x n
  double& at(int i, int j) { return a[size_t(i) * size_t(n) + size_t(j)]; }
};

LpModel toModel(Dense& A, const std::vector<double>& c, const std::vector<double>& cl,
                const std::vector<double>& cu, const std::vector<double>& rl,
                const std::vector<double>& ru, double offset = 0) {
  LpModel md;
  md.num_col = A.n;
  md.num_row = A.m;
  md.offset = offset;
  md.col_cost = c;
  md.col_lower = cl;
  md.col_upper = cu;
  md.row_lower = rl;
  md.row_upper = ru;
  md.a_start.push_back(0);
  for (int j = 0; j < A.n; ++j) {
    for (int i = 0; i < A.m; ++i)
      if (A.at(i, j) != 0) {
        md.a_index.push_back(i);
        md.a_value.push_back(A.at(i, j));
      }
    md.a_start.push_back(LpIndex(md.a_index.size()));
  }
  return md;
}

constexpr double kU = 1.1102230246251565e-16;  // 2^-53

// KKT check in original units from the engine's exports (the 1e-7 contract
// of spec C2/C5).  Primal: column values and row activities A x (from x)
// within bounds; dual: c_j - y^T a_j and y_i with the signs their statuses
// demand.  A violation is measured beyond the floating-point resolution of
// the quantity, (nnz + 64) 2^-53 sum |terms|, the same allowance the
// engine's own verification uses.  residual / redcost: consistency of the
// exported row values and reduced costs (relative).
struct Kkt {
  double primal = 0, dual = 0, residual = 0, redcost = 0, objective = 0;
  bool ok(double tol = 1e-7) const {
    return primal <= tol && dual <= tol && residual <= tol && redcost <= tol;
  }
  std::string str() const {
    return "primal=" + fmt(primal) + " dual=" + fmt(dual) + " residual=" + fmt(residual) +
           " redcost=" + fmt(redcost);
  }
};

Kkt kktCheck(const LpModel& md, const std::vector<double>& cl, const std::vector<double>& cu,
             const std::vector<double>& rl, const std::vector<double>& ru,
             const DualSimplex& ds) {
  Kkt k;
  std::vector<double> x, s, y, d;
  ds.getColValues(x);
  ds.getRowValues(s);
  ds.getRowDuals(y);
  ds.getColDuals(d);
  LpBasis b;
  ds.getBasis(b);
  const int n = md.num_col, m = md.num_row;
  std::vector<long double> act(static_cast<size_t>(m), 0.0L);
  std::vector<double> actAbs(static_cast<size_t>(m), 0.0);
  std::vector<int> rowNnz(static_cast<size_t>(m), 0);
  long double obj = md.offset;
  auto beyond = [](double viol, double allow) { return std::max(0.0, viol - allow); };
  for (int j = 0; j < n; ++j) {
    obj += static_cast<long double>(md.col_cost[size_t(j)]) * x[size_t(j)];
    long double dj = md.col_cost[size_t(j)];
    double mag = std::fabs(md.col_cost[size_t(j)]);
    const LpIndex b0 = md.a_start[size_t(j)], b1 = md.a_start[size_t(j) + 1];
    for (LpIndex e = b0; e < b1; ++e) {
      const size_t i = size_t(md.a_index[size_t(e)]);
      const double a = md.a_value[size_t(e)];
      act[i] += static_cast<long double>(a) * x[size_t(j)];
      actAbs[i] += std::fabs(a * x[size_t(j)]);
      ++rowNnz[i];
      dj -= static_cast<long double>(a) * y[i];
      mag += std::fabs(a * y[i]);
    }
    const double djd = double(dj);
    const double allow = double(b1 - b0 + 64) * kU * mag;
    // Consistency beyond the floating-point resolution of c_j - a_j^T y
    // (M9: a basic column of an LP with duals ~1e7 showed |c_j - a_j^T y|
    // = 4.3e-7 against an allowance of ~1e-6 after a long warm sequence).
    const double rc = beyond(std::fabs(djd - d[size_t(j)]), allow) / (1 + std::fabs(djd));
    k.redcost = std::max(k.redcost, rc);
    const double l = cl[size_t(j)], u = cu[size_t(j)];
    k.primal = std::max(k.primal, std::max(l - x[size_t(j)], x[size_t(j)] - u));
    const LpBasisStatus st = b.col_status[size_t(j)];
    double viol = 0;
    if (st == LpBasisStatus::kBasic)
      viol = std::fabs(djd);
    else if (l == u) {
    } else if (st == LpBasisStatus::kLower)
      viol = -djd;
    else if (st == LpBasisStatus::kUpper)
      viol = djd;
    else
      viol = std::fabs(djd);
    k.dual = std::max(k.dual, beyond(viol, allow));
  }
  for (int i = 0; i < m; ++i) {
    const double a = double(act[size_t(i)]);
    const double allow = double(rowNnz[size_t(i)] + 64) * kU * actAbs[size_t(i)];
    k.residual = std::max(k.residual, beyond(std::fabs(a - s[size_t(i)]), allow) / (1 + std::fabs(a)));
    k.primal = std::max(k.primal, beyond(std::max(rl[size_t(i)] - a, a - ru[size_t(i)]), allow));
    const LpBasisStatus st = b.row_status[size_t(i)];
    const double yi = y[size_t(i)];
    if (st == LpBasisStatus::kBasic)
      k.dual = std::max(k.dual, std::fabs(yi));
    else if (rl[size_t(i)] == ru[size_t(i)]) {
    } else if (st == LpBasisStatus::kLower)
      k.dual = std::max(k.dual, -yi);
    else if (st == LpBasisStatus::kUpper)
      k.dual = std::max(k.dual, yi);
    else
      k.dual = std::max(k.dual, std::fabs(yi));
  }
  k.objective = double(obj);
  return k;
}

// Rigorous Farkas certificate check in original units, independent of the
// engine's code path: w = exported ray proves min_x w^T A x > max_s w^T s
// over the boxes RELAXED by tolP = 1e-7 (C5, the engine's only Farkas
// rule since 2026-11-10; w_i > 0 pairs with ru).  z = w^T A in
// long double; an entry on an infinite side is tolerated only below
// 2 (nnz_j + 1) 2^-53 sum_i |w_i a_ij| (the agreed rounding bound, no
// relative skip); the rounding of the sums is charged to the margin.
// Exact sign of sum_k a_k b_k, independently of the engine's ExactSign:
// each product split exactly (fma), then error-free vector-sum passes
// (two-sum, ascending magnitude) until the pass's sum is exact or dominates
// its rounding errors.  2: undetermined (range or no convergence).
int exactDotSign(const std::vector<std::pair<double, double>>& prods) {
  std::vector<double> t;
  for (const auto& pr : prods) {
    const double p = pr.first * pr.second;
    if (p == 0 && pr.first != 0 && pr.second != 0) return 2;
    if (p == 0) continue;
    if (!(std::fabs(p) >= 1.2e-271 && std::fabs(p) <= 1e301)) return 2;
    t.push_back(p);
    t.push_back(std::fma(pr.first, pr.second, -p));
  }
  for (int pass = 0; pass < 200; ++pass) {
    std::sort(t.begin(), t.end(), [](double a, double b) { return std::fabs(a) < std::fabs(b); });
    double sum = 0;
    std::vector<double> err;
    for (double x : t) {
      const double ns = sum + x;
      const double bv = ns - sum;
      const double e = (sum - (ns - bv)) + (x - bv);
      sum = ns;
      if (e != 0) err.push_back(e);
    }
    if (err.empty()) return sum > 0 ? 1 : sum < 0 ? -1 : 0;
    // The pass preserved the exact total sum + sum(err); the sum decides
    // its sign once it dominates the errors by a margin far above the
    // rounding of their magnitude sum.
    double errAbs = 0;
    for (double e : err) errAbs += std::fabs(e);
    if (std::fabs(sum) > 2 * errAbs) return sum > 0 ? 1 : -1;
    err.push_back(sum);
    t.swap(err);
  }
  return 2;
}

// Unbounded certificate, checked exactly on the original data: the
// exported point is feasible within 1e-7 (KKT primal part), the exported
// ray r moves every structural towards an infinite bound, every row
// activity (A r)_i towards an infinite row bound, and c^T r < 0.
bool unboundedCheck(const LpModel& md, const DualSimplex& ds, std::string* why) {
  std::vector<double> r;
  if (!ds.primalRay(r) || int(r.size()) != md.num_col) {
    *why = "no primal ray";
    return false;
  }
  const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
  if (k.primal > 1e-7) {
    *why = "point not feasible " + fmt(k.primal);
    return false;
  }
  std::vector<std::pair<double, double>> cost;
  std::vector<std::vector<std::pair<double, double>>> rows(size_t(md.num_row));
  for (int j = 0; j < md.num_col; ++j) {
    const double rj = r[size_t(j)];
    if (rj == 0) continue;
    if ((rj > 0 && md.col_upper[size_t(j)] < inf) || (rj < 0 && md.col_lower[size_t(j)] > -inf)) {
      *why = "column " + std::to_string(j) + " blocked";
      return false;
    }
    cost.push_back({md.col_cost[size_t(j)], rj});
    for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e)
      rows[size_t(md.a_index[size_t(e)])].push_back({md.a_value[size_t(e)], rj});
  }
  if (exactDotSign(cost) != -1) {
    *why = "c^T r not negative";
    return false;
  }
  for (int i = 0; i < md.num_row; ++i) {
    const int sg = exactDotSign(rows[size_t(i)]);
    if (sg == 2 || (sg > 0 && md.row_upper[size_t(i)] < inf) || (sg < 0 && md.row_lower[size_t(i)] > -inf)) {
      *why = "row " + std::to_string(i) + " blocked (sign " + std::to_string(sg) + ")";
      return false;
    }
  }
  return true;
}

// relax: every bound loosened by relax (1e-7 = tolP: the certified rule;
// 0: infeasible in exact arithmetic, what an absolute-rule claim's ray
// must still prove).
bool farkasCheck(const LpModel& md, const std::vector<double>& cl, const std::vector<double>& cu,
                 const std::vector<double>& rl, const std::vector<double>& ru,
                 const DualSimplex& ds, std::string* why = nullptr, double relax = 1e-7) {
  LpSparseVector ray;
  if (!ds.farkasRay(ray)) {
    if (why) *why = "no ray";
    return false;
  }
  std::vector<double> w(size_t(md.num_row), 0.0);
  for (LpIndex k = 0; k < ray.count; ++k)
    w[size_t(ray.index[size_t(k)])] = ray.array[size_t(ray.index[size_t(k)])];
  long double minAx = 0, maxS = 0;
  double err = 0, absSum = 0;
  for (int j = 0; j < md.num_col; ++j) {
    long double z = 0;
    double zabs = 0;
    const LpIndex b0 = md.a_start[size_t(j)], b1 = md.a_start[size_t(j) + 1];
    for (LpIndex e = b0; e < b1; ++e) {
      const double wi = w[size_t(md.a_index[size_t(e)])];
      z += static_cast<long double>(wi) * md.a_value[size_t(e)];
      zabs += std::fabs(wi * md.a_value[size_t(e)]);
    }
    const double zd = double(z);
    if (zd == 0) continue;
    const double tau = 2.0 * double(b1 - b0 + 1) * kU * zabs;
    const double b = zd > 0 ? cl[size_t(j)] : cu[size_t(j)];
    if (std::isinf(b)) {
      if (std::fabs(zd) <= tau) continue;
      if (why) *why = "col " + std::to_string(j) + " z=" + fmt(zd) + " on an infinite side (tau " + fmt(tau) + ")";
      return false;
    }
    minAx += static_cast<long double>(zd) * b;
    err += (tau + 2 * kU * std::fabs(zd)) * std::fabs(b);
    absSum += std::fabs(zd);
  }
  for (int i = 0; i < md.num_row; ++i) {
    const double wi = w[size_t(i)];
    if (wi == 0) continue;
    const double b = wi > 0 ? ru[size_t(i)] : rl[size_t(i)];
    if (std::isinf(b)) {
      if (why) *why = "row " + std::to_string(i) + " w=" + fmt(wi) + " on an infinite side";
      return false;
    }
    maxS += static_cast<long double>(wi) * b;
    err += 2 * kU * std::fabs(wi * b);
    absSum += std::fabs(wi);
  }
  const double margin = double(minAx - maxS) - err - relax * absSum;
  if (!(margin > 0)) {
    if (why) *why = "margin " + fmt(margin) + " (minAx-maxS=" + fmt(double(minAx - maxS)) + " relax*sum=" + fmt(relax * absSum) + ")";
    return false;
  }
  return true;
}

// Independent Lagrangian bound from the exported duals (original units):
// y = exported row duals, d~_j = c_j - y^T a_j recomputed in long double,
// L = offset + sum_j min(d~ l, d~ u) + sum_i min(y rl, y ru), with an
// infinite-side d~_j tolerated only below 2 (nnz_j + 2) 2^-53 (|c_j| +
// sum |y_i a_ij|) and the rounding subtracted.  -inf when unbounded.
double lagrangeCheck(const LpModel& md, const std::vector<double>& cl, const std::vector<double>& cu,
                     const std::vector<double>& rl, const std::vector<double>& ru,
                     const DualSimplex& ds) {
  std::vector<double> y;
  ds.getRowDuals(y);
  long double L = md.offset;
  double err = 0;
  for (int j = 0; j < md.num_col; ++j) {
    long double dj = md.col_cost[size_t(j)];
    double mag = std::fabs(md.col_cost[size_t(j)]);
    const LpIndex b0 = md.a_start[size_t(j)], b1 = md.a_start[size_t(j) + 1];
    for (LpIndex e = b0; e < b1; ++e) {
      const double yi = y[size_t(md.a_index[size_t(e)])];
      dj -= static_cast<long double>(yi) * md.a_value[size_t(e)];
      mag += std::fabs(yi * md.a_value[size_t(e)]);
    }
    const double d = double(dj);
    if (d == 0) continue;
    const double tau = 2.0 * double(b1 - b0 + 2) * kU * mag;
    const double b = d > 0 ? cl[size_t(j)] : cu[size_t(j)];
    if (std::isinf(b)) {
      if (std::fabs(d) <= tau) continue;
      return -inf;
    }
    L += static_cast<long double>(d) * b;
    err += (tau + 2 * kU * std::fabs(d)) * std::fabs(b);
  }
  for (int i = 0; i < md.num_row; ++i) {
    const double yi = y[size_t(i)];
    if (yi == 0) continue;
    const double b = yi > 0 ? rl[size_t(i)] : ru[size_t(i)];
    if (std::isinf(b)) return -inf;
    L += static_cast<long double>(yi) * b;
    err += 2 * kU * std::fabs(yi * b);
  }
  return double(L) - err;
}

// Native reference solve (presolve off, dual simplex, serial).
struct Reference {
  HighsModelStatus status;
  double objective;
};
// builtin: the built-in simplex (bilevel_simplex_solver = highs), not the
// engine behind the solver object.
Reference referenceSolve(const LpModel& md, bool builtin = false) {
  Highs h;
  if (builtin) h.setOptionValue("bilevel_simplex_solver", "highs");
  h.setOptionValue("output_flag", false);
  h.setOptionValue("presolve", "off");
  h.setOptionValue("solver", "simplex");
  h.setOptionValue("threads", 1);
  HighsLp lp;
  lp.num_col_ = md.num_col;
  lp.num_row_ = md.num_row;
  lp.offset_ = md.offset;
  lp.col_cost_ = md.col_cost;
  lp.col_lower_ = md.col_lower;
  lp.col_upper_ = md.col_upper;
  lp.row_lower_ = md.row_lower;
  lp.row_upper_ = md.row_upper;
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = md.num_col;
  lp.a_matrix_.num_row_ = md.num_row;
  lp.a_matrix_.start_.assign(md.a_start.begin(), md.a_start.end());
  lp.a_matrix_.index_.assign(md.a_index.begin(), md.a_index.end());
  lp.a_matrix_.value_ = md.a_value;
  h.passModel(lp);
  h.run();
  return {h.getModelStatus(), h.getInfo().objective_function_value};
}

}  // namespace

#endif  // BEERS_CHECK_BEERS_LP_DUAL_SIMPLEX_TEST_SUPPORT_HPP
