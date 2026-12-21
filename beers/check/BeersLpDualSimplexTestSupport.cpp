// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The helpers shared by the parts of beers-test-lp-dual-simplex
// (BeersLpDualSimplexTestSupport.hpp).
#include "BeersLpDualSimplexTestSupport.hpp"

namespace beers_lp_dual_simplex_test {

std::string fmt(double v) {
  char b[64];
  std::snprintf(b, sizeof b, "%.12g", v);
  return b;
}

LpModel toModel(Dense& A, const std::vector<double>& c, const std::vector<double>& cl,
                const std::vector<double>& cu, const std::vector<double>& rl,
                const std::vector<double>& ru, double offset) {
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

Answer exportAnswer(const DualSimplex& ds) {
  Answer a;
  ds.getColValues(a.x);
  ds.getRowValues(a.s);
  ds.getRowDuals(a.y);
  ds.getColDuals(a.d);
  ds.getBasis(a.basis);
  return a;
}

Kkt kktCheck(const LpModel& md, const std::vector<double>& cl, const std::vector<double>& cu,
             const std::vector<double>& rl, const std::vector<double>& ru,
             const DualSimplex& ds) {
  return kktCheck(md, cl, cu, rl, ru, exportAnswer(ds));
}

Kkt kktCheck(const LpModel& md, const std::vector<double>& cl, const std::vector<double>& cu,
             const std::vector<double>& rl, const std::vector<double>& ru,
             const Answer& ans) {
  Kkt k;
  const std::vector<double>&x = ans.x, &s = ans.s, &y = ans.y, &d = ans.d;
  const LpBasis& b = ans.basis;
  const int n = md.num_col, m = md.num_row;
  if (int(x.size()) != n || int(s.size()) != m || int(y.size()) != m || int(d.size()) != n ||
      int(b.col_status.size()) != n || int(b.row_status.size()) != m) {
    k.primal = k.dual = k.residual = k.redcost = k.atBound = inf;
    return k;
  }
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
    // (a fuzz run found a basic column of an LP with duals ~1e7 at |c_j - a_j^T y|
    // = 4.3e-7 against an allowance of ~1e-6 after a long warm sequence).
    const double rc = beyond(std::fabs(djd - d[size_t(j)]), allow) / (1 + std::fabs(djd));
    k.redcost = std::max(k.redcost, rc);
    const double l = cl[size_t(j)], u = cu[size_t(j)];
    k.primal = std::max(k.primal, std::max(l - x[size_t(j)], x[size_t(j)] - u));
    const LpBasisStatus st = b.col_status[size_t(j)];
    // Complementary slackness: a nonbasic column sits at the bound its
    // status names (a fixed column at its value, a free one at zero),
    // beyond the resolution of the bound.
    {
      const double named = st == LpBasisStatus::kLower   ? l
                           : st == LpBasisStatus::kUpper ? u
                           : st == LpBasisStatus::kZero  ? 0.0
                                                         : x[size_t(j)];
      const double gap = std::isinf(named) ? inf : std::fabs(x[size_t(j)] - named);
      k.atBound = std::max(k.atBound, beyond(gap, 64 * kU * std::max(1.0, std::fabs(named))));
    }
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
    // Complementary slackness of the row: a nonbasic row's activity at the
    // bound its status names, within the rounding of the activity.
    if (st == LpBasisStatus::kLower || st == LpBasisStatus::kUpper) {
      const double named = st == LpBasisStatus::kLower ? rl[size_t(i)] : ru[size_t(i)];
      const double gap = std::isinf(named) ? inf : std::fabs(a - named);
      k.atBound = std::max(k.atBound, beyond(gap, allow + 64 * kU * std::fabs(named)));
    }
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

// Unbounded certificate, checked exactly on the original data: the
// exported point is feasible within 1e-7 (KKT primal part), the exported
// ray r moves every structural towards an infinite bound, every row
// activity (A r)_i towards an infinite row bound, and c^T r < 0.
bool unboundedCheck(const LpModel& md, const DualSimplex& ds, std::string* why) {
  std::vector<double> r;
  if (!ds.primalRay(r)) r.clear();
  return unboundedCheck(md, exportAnswer(ds), r, why);
}

bool unboundedCheck(const LpModel& md, const Answer& ans, const std::vector<double>& r, std::string* why) {
  if (int(r.size()) != md.num_col) {
    *why = "no primal ray";
    return false;
  }
  const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ans);
  if (k.primal > 1e-7) {
    *why = "point not feasible " + fmt(k.primal);
    return false;
  }
  return beers_test::unboundedRayExact(md, r, why);
}

// Unbounded at tolerance, for the ray of a tolerance claim: the rule and
// its tolerance are at beers_test::unboundedRayAtTolerance.
bool unboundedToleranceCheck(const LpModel& md, const std::vector<double>& x, const std::vector<double>& r,
                             std::string* why) {
  return beers_test::unboundedRayAtTolerance(md, x, r, why);
}

bool unboundedToleranceCheck(const LpModel& md, const DualSimplex& ds, std::string* why) {
  std::vector<double> r, x;
  if (!ds.primalRay(r)) {
    *why = "no primal ray";
    return false;
  }
  ds.getColValues(x);
  return unboundedToleranceCheck(md, x, r, why);
}

// Rigorous Farkas certificate check in original units, independent of the
// engine's code path: w = exported ray proves min_x w^T A x > max_s w^T s
// over the boxes loosened by relax (w_i > 0 pairs with ru), z = w^T A in
// long double, the whole rounding charged to the margin.
// relax: every bound loosened by relax (1e-7 = tolP: the certified rule;
// 0: infeasible in exact arithmetic, what an absolute-rule claim's ray
// must still prove).  roundingSkip: an entry z_j = (w^T A)_j on an
// infinite side within the rounding bound of its evaluation is taken as
// zero (a ray the engine labels kTolerance for that reason); without it
// every such entry must be exactly zero (exact sign of sum_i w_i a_ij).
bool farkasCheck(const LpModel& md, const std::vector<double>& cl, const std::vector<double>& cu,
                 const std::vector<double>& rl, const std::vector<double>& ru,
                 const DualSimplex& ds, std::string* why, double relax, bool roundingSkip, bool* mislabelled) {
  LpSparseVector ray;
  if (!ds.farkasRay(ray)) {
    if (why) *why = "no ray";
    return false;
  }
  std::vector<double> w(size_t(md.num_row), 0.0);
  for (LpIndex k = 0; k < ray.count; ++k)
    w[size_t(ray.index[size_t(k)])] = ray.array[size_t(ray.index[size_t(k)])];
  return farkasCheck(md, cl, cu, rl, ru, w, why, relax, roundingSkip, mislabelled);
}

// The rounding is charged rigorously: each z_j summed in long double
// (2^-64 per operation) and rounded to double, each product with a bound,
// and the long double sums of minAx and maxS, (terms + 2) 2^-64 sum |terms|
// each.
bool farkasCheck(const LpModel& md, const std::vector<double>& cl, const std::vector<double>& cu,
                 const std::vector<double>& rl, const std::vector<double>& ru,
                 const std::vector<double>& w, std::string* why, double relax, bool roundingSkip,
                 bool* mislabelled) {
  constexpr long double kUl = 0x1p-64L;
  if (mislabelled) *mislabelled = false;
  // Under the exact-zero rule with `mislabelled` given: a nonzero entry on
  // an infinite side within tau is skipped and reported (a label finding),
  // one beyond tau fails.
  auto labelSkip = [&](double zd, double tau) {
    if (mislabelled == nullptr || !(std::fabs(zd) <= tau)) return false;
    *mislabelled = true;
    return true;
  };
  if (int(w.size()) != md.num_row) {
    if (why) *why = "no ray";
    return false;
  }
  bool any = false;
  for (double v : w) any = any || v != 0;
  if (!any) {
    if (why) *why = "zero ray";
    return false;
  }
  long double minAx = 0, maxS = 0;
  double err = 0, absSum = 0, minAbs = 0, maxAbs = 0;
  int minTerms = 0, maxTerms = 0;
  for (int j = 0; j < md.num_col; ++j) {
    long double z = 0;
    double zabs = 0;
    bool term = false;
    const LpIndex b0 = md.a_start[size_t(j)], b1 = md.a_start[size_t(j) + 1];
    for (LpIndex e = b0; e < b1; ++e) {
      const double wi = w[size_t(md.a_index[size_t(e)])];
      term = term || (wi != 0 && md.a_value[size_t(e)] != 0);
      z += static_cast<long double>(wi) * md.a_value[size_t(e)];
      zabs += std::fabs(wi * md.a_value[size_t(e)]);
    }
    const double zd = double(z);
    // The error of zd: the long double sum, (terms + 2) 2^-64 sum |terms|,
    // and its rounding to double, 2^-53 |zd|, plus 2^-1074 per term for
    // the products of zabs and the rounding of zd below the normal range;
    // tau is the rounding bound the engine's rule uses, 2 (nnz_j + 1)
    // 2^-53 sum |terms|, above it.
    const double zerr =
        double((b1 - b0 + 2) * kUl * zabs) + kU * std::fabs(zd) + double(b1 - b0 + 2) * 0x1p-1074;
    const double tau = 2.0 * double(b1 - b0 + 1) * kU * zabs;
    auto exactSign = [&]() {
      std::vector<std::pair<double, double>> terms;
      for (LpIndex e = b0; e < b1; ++e) terms.push_back({w[size_t(md.a_index[size_t(e)])], md.a_value[size_t(e)]});
      return beers_test::exactDotSign(terms);
    };
    if (!term) continue;
    const bool infLower = std::isinf(cl[size_t(j)]), infUpper = std::isinf(cu[size_t(j)]);
    if (zd == 0 || std::fabs(zd) <= zerr) {
      // The sign of z_j is not resolved by its evaluation.  With both
      // bounds finite the entry is charged against the larger one.
      // Otherwise its exact sign names the side it pairs with (z_j > 0:
      // the lower bound): an exact zero adds nothing; a finite side is
      // charged, |z_j| <= |zd| + zerr times that bound loosened by relax;
      // an infinite side must vanish (within tau under the rounding skip;
      // under the exact rule it fails, or is a label finding).  A sign
      // the exact evaluation cannot decide (a product outside its range)
      // fails.
      if (infLower || infUpper) {
        const beers_test::DotSign sign = exactSign();
        if (sign == beers_test::DotSign::kZero) continue;
        if (sign == beers_test::DotSign::kUndetermined) {
          if (why) *why = "col " + std::to_string(j) + " z=" + fmt(zd) + " of undetermined sign";
          return false;
        }
        const double side = sign == beers_test::DotSign::kPositive ? cl[size_t(j)] : cu[size_t(j)];
        if (!std::isinf(side)) {
          err += (std::fabs(zd) + zerr) * (std::fabs(side) + relax);
          continue;
        }
        if (roundingSkip ? std::fabs(zd) <= tau : labelSkip(zd, tau)) continue;
        if (why) *why = "col " + std::to_string(j) + " z=" + fmt(zd) + " unresolved on an infinite side";
        return false;
      }
      err += (std::fabs(zd) + zerr) * (std::max(std::fabs(cl[size_t(j)]), std::fabs(cu[size_t(j)])) + relax);
      continue;
    }
    const double b = zd > 0 ? cl[size_t(j)] : cu[size_t(j)];
    if (std::isinf(b)) {
      if (roundingSkip ? std::fabs(zd) <= tau : labelSkip(zd, tau)) continue;
      if (why) *why = "col " + std::to_string(j) + " z=" + fmt(zd) + " on an infinite side (tau " + fmt(tau) + ")";
      return false;
    }
    minAx += static_cast<long double>(zd) * b;
    err += (zerr + 2 * kU * std::fabs(zd)) * std::fabs(b);
    minAbs += std::fabs(zd * b);
    ++minTerms;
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
    err += 2 * kU * std::fabs(wi * b) + 0x1p-1074;
    maxAbs += std::fabs(wi * b);
    ++maxTerms;
    absSum += std::fabs(wi);
  }
  err += double((minTerms + 2) * kUl * minAbs + (maxTerms + 2) * kUl * maxAbs);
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
  return lagrangeCheck(md, cl, cu, rl, ru, y);
}

double lagrangeCheck(const LpModel& md, const std::vector<double>& cl, const std::vector<double>& cu,
                     const std::vector<double>& rl, const std::vector<double>& ru,
                     const std::vector<double>& y) {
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


int64_t mislabelledClaims = 0, labelledClaims = 0;

namespace {
// The engine's count of absolute-rule claims when checkResult last saw an
// engine (by address); a new engine at the same address starts below it.
std::map<const DualSimplex*, int64_t> absoluteSeen;
}  // namespace

bool absoluteClaimSince(const DualSimplex& ds) {
  const int64_t now = ds.counters().absoluteClaims;
  auto it = absoluteSeen.find(&ds);
  int64_t before = it == absoluteSeen.end() ? 0 : it->second;
  if (before > now) before = 0;
  absoluteSeen[&ds] = now;
  return now > before;
}

bool objectiveIsCx(const Kkt& k, double objective) {
  return std::fabs(k.objective - objective) <= 1e-9 * (1 + std::fabs(objective));
}

bool boundWithinLagrange(double bound, double L) { return bound <= L + 1e-9 * (1 + std::fabs(L)); }

namespace {
// The tally when the current part started (all zero at the program's start).
LpRouteCounts partStart;
}  // namespace

ObjectSolves objectSolvesSince(const LpRouteCounts& from) {
  LpRouteCounts now;
  lpRouteTallyRead(now);
  return {now.builtin_simplex_solves - from.builtin_simplex_solves, now.seam_simplex_solves - from.seam_simplex_solves};
}

void restartPartGuard() { lpRouteTallyRead(partStart); }

void checkSelfContainedPart(const std::string& part) {
  LpRouteCounts now;
  lpRouteTallyRead(now);
  const ObjectSolves c = objectSolvesSince(partStart);
  const int64_t highs = c.highs, object = c.engine;
  std::cout << "part " << part << ": solver-object solves " << object << ", HiGHS simplex solves " << highs
            << '\n';
  check(highs == 0, part + ": no solve by the HiGHS simplex");
  check(object == 0, part + ": no solve on a solver object");
  partStart = now;
}

EngineOptimum engineOptimum(const LpModel& md) {
  DualSimplex ds;
  ds.config().standalone = true;
  EngineOptimum out;
  if (!ds.load(md)) return out;
  const Result r = ds.solveFromBasis(LpBasis(), Request());
  out.optimal = r.status == Status::kOptimal;
  out.objective = r.objective;
  return out;
}

RandomLp makeRandom(std::mt19937& rng, int m, int n, double density, bool badScale) {
  std::uniform_real_distribution<double> U(0, 1);
  RandomLp R;
  R.A = Dense{m, n, std::vector<double>(size_t(m) * size_t(n), 0.0)};
  std::vector<double> rs(static_cast<size_t>(m), 1), cs(static_cast<size_t>(n), 1);
  if (badScale) {
    for (auto& v : rs) v = std::pow(10.0, std::floor(U(rng) * 9) - 4);
    for (auto& v : cs) v = std::pow(10.0, std::floor(U(rng) * 7) - 3);
  }
  for (int i = 0; i < m; ++i) {
    bool any = false;
    for (int j = 0; j < n; ++j)
      if (U(rng) < density) {
        R.A.at(i, j) = std::round((U(rng) * 20 - 10)) * rs[size_t(i)] * cs[size_t(j)];
        any = any || R.A.at(i, j) != 0;
      }
    if (!any) R.A.at(i, int(U(rng) * n)) = rs[size_t(i)];
  }
  std::vector<double> x0(static_cast<size_t>(n)), c(static_cast<size_t>(n)), cl(static_cast<size_t>(n)), cu(static_cast<size_t>(n));
  for (int j = 0; j < n; ++j) {
    const double kind = U(rng);
    const double sc = 1.0 / cs[size_t(j)];
    x0[size_t(j)] = (U(rng) * 4) * sc;
    c[size_t(j)] = std::round(U(rng) * 20 - 10) * cs[size_t(j)];
    if (kind < 0.55) {
      cl[size_t(j)] = 0;
      cu[size_t(j)] = std::ceil(U(rng) * 5) * sc;
      x0[size_t(j)] = std::min(x0[size_t(j)], cu[size_t(j)]);
    } else if (kind < 0.7) {
      cl[size_t(j)] = 0;
      cu[size_t(j)] = inf;
      c[size_t(j)] = std::fabs(c[size_t(j)]) + cs[size_t(j)];
    } else if (kind < 0.8) {
      cl[size_t(j)] = -inf;
      cu[size_t(j)] = 5 * sc;
      x0[size_t(j)] = std::min(x0[size_t(j)], cu[size_t(j)]);
      c[size_t(j)] = -std::fabs(c[size_t(j)]) - cs[size_t(j)];
    } else if (kind < 0.9) {
      cl[size_t(j)] = cu[size_t(j)] = x0[size_t(j)] = std::round(U(rng) * 3) * sc;
    } else {
      cl[size_t(j)] = -inf;
      cu[size_t(j)] = inf;
      c[size_t(j)] = 0;
    }
  }
  std::vector<double> rl(static_cast<size_t>(m)), ru(static_cast<size_t>(m));
  for (int i = 0; i < m; ++i) {
    double act = 0;
    for (int j = 0; j < n; ++j) act += R.A.at(i, j) * x0[size_t(j)];
    const double kind = U(rng);
    const double slack = (1 + U(rng) * 3) * rs[size_t(i)];
    if (kind < 0.35) {
      rl[size_t(i)] = -inf;
      ru[size_t(i)] = act + slack;
    } else if (kind < 0.6) {
      rl[size_t(i)] = act - slack;
      ru[size_t(i)] = inf;
    } else if (kind < 0.8) {
      rl[size_t(i)] = ru[size_t(i)] = act;
    } else {
      rl[size_t(i)] = act - slack;
      ru[size_t(i)] = act + slack;
    }
  }
  R.md = toModel(R.A, c, cl, cu, rl, ru, U(rng) * 10);
  return R;
}

// The full state a checkpoint restores (lean checkpoints are expanded).
DualState expanded(const DualSimplex& ds, const Checkpoint& cp) {
  DualState out;
  ds.expandCheckpoint(cp, out);
  return out;
}

bool statesEqual(const DualState& a, const DualState& b) {
  if (a.head != b.head || a.pos != b.pos || a.status != b.status) return false;
  const size_t nm = size_t(a.n + a.m);
  auto eq = [](const DoubleArray& u, const DoubleArray& v, size_t len) {
    return u.size() >= len && v.size() >= len &&
           std::memcmp(u.data(), v.data(), len * sizeof(double)) == 0;
  };
  return eq(a.x, b.x, nm) && eq(a.d, b.d, nm) && eq(a.lower, b.lower, nm) &&
         eq(a.upper, b.upper, nm) && eq(a.cost, b.cost, nm) && eq(a.w, b.w, size_t(a.m)) &&
         eq(a.infeasVal, b.infeasVal, size_t(a.m)) && a.infeasList == b.infeasList &&
         a.inList == b.inList && a.wrongSign == b.wrongSign && a.objective == b.objective &&
         a.shifted == b.shifted && a.valid == b.valid;
}

// BEERS_TEST_LP_DUMP_FAIL=<path>: the LP of a failed checkResult check
// (columns with cost, bounds and entries, the row bounds, and the exported
// point, duals and basis statuses) written to <path>.
void dumpFailure(const LpModel& md, const DualSimplex& ds, const Result& r, double cutoff) {
  const char* path = std::getenv("BEERS_TEST_LP_DUMP_FAIL");
  if (!path) return;
  FILE* f = std::fopen(path, "w");
  if (!f) return;
  std::vector<double> x, srow, y, d;
  ds.getColValues(x);
  ds.getRowValues(srow);
  ds.getRowDuals(y);
  ds.getColDuals(d);
  LpBasis b;
  ds.getBasis(b);
  const bool basis = b.col_status.size() == size_t(md.num_col) && b.row_status.size() == size_t(md.num_row);
  std::fprintf(f, "n %d m %d offset %.17g status %s objective %.17g cutoff %.17g\n", md.num_col, md.num_row,
               md.offset, statusName(r.status), r.objective, cutoff);
  for (int j = 0; j < md.num_col; ++j) {
    std::fprintf(f, "col %d %.17g %.17g %.17g x %.17g d %.17g st %d :", j, md.col_cost[size_t(j)],
                 md.col_lower[size_t(j)], md.col_upper[size_t(j)], j < int(x.size()) ? x[size_t(j)] : 0.0,
                 j < int(d.size()) ? d[size_t(j)] : 0.0, basis ? int(b.col_status[size_t(j)]) : -1);
    for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e)
      std::fprintf(f, " %d:%.17g", int(md.a_index[size_t(e)]), md.a_value[size_t(e)]);
    std::fprintf(f, "\n");
  }
  for (int i = 0; i < md.num_row; ++i)
    std::fprintf(f, "row %d %.17g %.17g s %.17g y %.17g st %d\n", i, md.row_lower[size_t(i)],
                 md.row_upper[size_t(i)], i < int(srow.size()) ? srow[size_t(i)] : 0.0,
                 i < int(y.size()) ? y[size_t(i)] : 0.0, basis ? int(b.row_status[size_t(i)]) : -1);
  std::fclose(f);
}

// The Farkas check of an Infeasible answer against what its claim states
// (beers/lp/Decline.h, beers_lp.md 4.7), on md's bounds:
//  - kCertified: infeasibility of the LP with every bound loosened by
//    tolP; the ray must prove that, every infinite-side entry exactly zero.
//  - kExact (absolute rule): infeasibility of the LP as given; the ray
//    must prove it in exact arithmetic, every infinite-side entry exactly
//    zero.
//  - kTolerance by the rounding skip ("a label only: the claim is the
//    same"): the claim of the rule that made it, with infinite-side
//    entries within their rounding bound taken as zero: a certified-rule
//    claim is held to the tolP-relaxed LP, an absolute-rule one to the LP
//    as given.  The result does not say which rule made it:
//    absoluteClaimSince() reads it from the engine's counter of absolute
//    claims.
//  - kTolerance by the recovery chain (recovery kStandalone): no point
//    within a radius of the infinite sides the ray leans on; held to the
//    LP as given with those sides' entries within their rounding bound.
// A certified or exact claim whose ray has a nonzero infinite-side entry
// within that entry's rounding bound is a label finding: by Decline.h's
// definition such a ray is a rounding-skip tolerance ray.  The check skips
// the entry, holds the ray to its label's rule and counts it
// (mislabelledClaims; main requires none); an entry beyond its rounding
// bound fails as for any label.
// st (optional) counts the answers by kind.  The default runs meet
// certified and certified-rule tolerance claims only; the exact branch and
// the absolute-rule tolerance claims run in the fuzz case
// (beers_unit_lp_dual_simplex_fuzz).
bool farkasForClaim(const LpModel& md, const DualSimplex& ds, const Result& r, std::string* why,
                    RandomStats* st) {
  const bool absolute = absoluteClaimSince(ds);
  double relax = 1e-7;
  bool skip = false;
  switch (r.proof) {
    case ProofKind::kCertified:
      if (st) ++st->certifiedInfeasible;
      break;
    case ProofKind::kExact:
      if (st) ++st->exactInfeasible;
      relax = 0.0;
      break;
    default:
      if (st) ++st->toleranceInfeasible;
      skip = true;
      if (absolute || r.recovery == Recovery::kStandalone) {
        if (st) ++st->toleranceAbsolute;
        relax = 0.0;
      }
  }
  if (!skip) ++labelledClaims;
  std::string w;
  bool mislabel = false;
  const bool ok =
      farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds, &w, relax, skip, &mislabel);
  if (mislabel) {
    ++mislabelledClaims;
    if (st) ++st->mislabelled;
  }
  if (why)
    *why = std::string(proofName(r.proof)) + (absolute ? ", absolute rule" : "") + ", recovery " +
           recoveryName(r.recovery) + ": " + w;
  return ok;
}

// Checks one result against the independent certificates: Infeasible
// needs a Farkas proof of what its claim states (see the Infeasible case), Cutoff an independent L(y) > cutoff from the exported duals and an
// exported bound no larger than L(y) (L is a valid lower bound, so the
// bound is no larger than the optimum), Optimal KKT at 1e-7 with the
// objective equal to c^T x, Unbounded an exact ray.  Unreliable has no
// certificate; it is counted.
void checkResult(const std::string& tag, const LpModel& md, const DualSimplex& ds, const Result& r,
                 double cutoff, RandomStats& st) {
  const std::vector<double>&cl = md.col_lower, &cu = md.col_upper, &rl = md.row_lower,
                     &ru = md.row_upper;
  ++st.solves;
  const int failuresBefore = beers_test::failures;
  switch (r.status) {
    case Status::kInfeasible: {
      ++st.infeasible;
      std::string why;
      const bool ok_ = farkasForClaim(md, ds, r, &why, &st);
      check(ok_, tag + " farkas certificate: " + why);
      break;
    }
    case Status::kCutoff: {
      ++st.cutoffs;
      const double L = lagrangeCheck(md, cl, cu, rl, ru, ds);
      check(r.objectiveIsBound && r.objective == r.dualBound && r.objective > cutoff,
            tag + " cutoff export " + fmt(r.objective) + " cutoff " + fmt(cutoff));
      check(L > cutoff, tag + " cutoff not certified: independent L(y)=" + fmt(L) + " cutoff " +
                            fmt(cutoff) + " engine " + fmt(r.objective));
      check(boundWithinLagrange(r.objective, L),
            tag + " cutoff bound " + fmt(r.objective) + " above its independent L(y) " + fmt(L));
      break;
    }
    case Status::kOptimal: {
      ++st.optimal;
      const Kkt k = kktCheck(md, cl, cu, rl, ru, ds);
      check(k.ok(1e-7), tag + " kkt " + k.str());
      check(objectiveIsCx(k, r.objective), tag + " objective " + fmt(r.objective) + " vs c^T x " + fmt(k.objective));
      break;
    }
    case Status::kUnbounded: {
      ++st.unbounded;
      std::string why;
      {
        const bool ok_ = unboundedCheck(md, ds, &why);
        check(ok_, tag + " unbounded certificate: " + why);
      }
      check(!r.objectiveIsBound && r.objective == -inf, tag + " unbounded export " + fmt(r.objective));
      break;
    }
    case Status::kUnreliable:
      ++st.unreliable;
      break;
    default:
      check(false, tag + " unexpected status " + statusName(r.status));
  }
  if (beers_test::failures > failuresBefore) dumpFailure(md, ds, r, cutoff);
}

// Random bound edits of one warm round (branch-like pins, tightenings,
// releases, occasional row edit); applied to md and returned as edits.
Edits randomEdits(std::mt19937& rng, LpModel& md, const DualSimplex& ds,
                     const std::vector<double>& cl0, const std::vector<double>& cu0) {
  std::uniform_real_distribution<double> U(0, 1);
  const int n = md.num_col, m = md.num_row;
  Edits ed;
  const int ne = 1 + int(U(rng) * 4);
  std::vector<double> x;
  ds.getColValues(x);
  for (int e = 0; e < ne; ++e) {
    const int j = int(U(rng) * n);
    double lo = md.col_lower[size_t(j)], up = md.col_upper[size_t(j)];
    const double kind = U(rng);
    const double xv = x[size_t(j)];
    if (kind < 0.35) {  // pin to a value (branch-like)
      lo = up = std::isfinite(lo) ? (U(rng) < 0.5 ? lo : (std::isfinite(up) ? up : lo)) : xv;
    } else if (kind < 0.6) {  // tighten upper below the current value
      if (std::isfinite(lo)) up = std::max(lo, std::floor(xv * 0.5));
    } else if (kind < 0.8) {  // tighten lower
      if (std::isfinite(up)) lo = std::min(up, std::ceil(xv + 0.5));
    } else {  // release to the original bounds
      lo = cl0[size_t(j)];
      up = cu0[size_t(j)];
    }
    md.col_lower[size_t(j)] = lo;
    md.col_upper[size_t(j)] = up;
    ed.cols.push_back({j, lo, up});
  }
  if (U(rng) < 0.3) {  // row edit
    const int i = int(U(rng) * m);
    std::vector<double> s;
    ds.getRowValues(s);
    double lo = md.row_lower[size_t(i)], up = md.row_upper[size_t(i)];
    if (std::isfinite(lo) && std::isfinite(up)) lo = up = (U(rng) < 0.5 ? lo : up);
    else if (std::isfinite(lo)) lo = lo + 0.5 * std::fabs(s[size_t(i)] - lo) + 0.1;
    else up = up - 0.5 * std::fabs(up - s[size_t(i)]) - 0.1;
    md.row_lower[size_t(i)] = lo;
    md.row_upper[size_t(i)] = up;
    ed.rows.push_back({i, lo, up});
  }
  return ed;
}

Edits fullEdits(const LpModel& md) {
  Edits full;
  full.full = true;
  full.colLower = md.col_lower.data();
  full.colUpper = md.col_upper.data();
  full.rowLower = md.row_lower.data();
  full.rowUpper = md.row_upper.data();
  return full;
}

// At a Cutoff (or limit) with shifts still active,
// checkpoint, run 3 edit rounds, activate.  The whole DualState (lists included) must equal
// the checkpoint, the eligible partition must match, and the next solve at
// the checkpoint's bounds must match a cold solve (status, or a
// prune-equivalent pair; equal objectives when both are Optimal).
void shiftCutoffRestore(const std::string& tag, std::mt19937& rng, LpModel& md, DualSimplex& ds,
                        double cutoff, const std::vector<double>& cl0, const std::vector<double>& cu0,
                        RandomStats& st) {
  Checkpoint cp;
  ds.checkpoint(cp);
  check(statesEqual(ds.state(), expanded(ds, cp)), tag + " lean checkpoint round trip");
  const LpModel saved = md;
  for (int k = 0; k < 3; ++k) {
    Edits ed = randomEdits(rng, md, ds, cl0, cu0);
    Request q;
    const Result r = ds.solve(ed, q);
    if (r.status == Status::kUnreliable) break;  // state invalid; activate still works
  }
  check(ds.activate(cp), tag + " shift-restore activate");
  check(statesEqual(ds.state(), expanded(ds, cp)), tag + " shift-restore: state differs from checkpoint");
  check(ds.testHooks().checkEligible(), tag + " shift-restore: eligible partition inconsistent");
  md = saved;
  Request q;
  q.cutoff = cutoff;
  const Result warm = ds.solve(fullEdits(md), q);
  DualSimplex cold;
  cold.load(md);
  LpBasis none;
  const Result c = cold.solveFromBasis(none, q);
  ++st.shiftCutoffRestores;
  auto prunes = [&](const Result& r) {
    return r.status == Status::kCutoff || r.status == Status::kInfeasible ||
           (r.status == Status::kOptimal && r.objective > cutoff);
  };
  if (warm.status == Status::kUnreliable || c.status == Status::kUnreliable) return;
  const bool same = warm.status == c.status &&
                    (warm.status != Status::kOptimal ||
                     std::fabs(warm.objective - c.objective) <= 1e-7 * std::max(1.0, std::fabs(c.objective)));
  check(same || (prunes(warm) && prunes(c)),
        tag + " shift-restore next solve " + statusName(warm.status) + " " + fmt(warm.objective) +
            " vs cold " + statusName(c.status) + " " + fmt(c.objective));
}

}  // namespace beers_lp_dual_simplex_test
