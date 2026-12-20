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
    // (a fuzz run found a basic column of an LP with duals ~1e7 at |c_j - a_j^T y|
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
// over the boxes RELAXED by tolP = 1e-7 (the engine's only Farkas
// rule; w_i > 0 pairs with ru).  z = w^T A in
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
                 const DualSimplex& ds, std::string* why, double relax) {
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


namespace {
// The solves of the current part by the simplex their object ran, and by
// what the route tally saw answer them.
struct PartCounts {
  int64_t referenceSolves = 0, referenceHighs = 0, referenceEngine = 0;
  int64_t pathSolves = 0, pathEngine = 0, pathHighs = 0;
};
PartCounts partCounts;

Reference objectSolve(const LpModel& md, ObjectSimplex simplex) {
  Highs h;
  h.setOptionValue("bilevel_simplex_solver", simplexSolverName(simplex));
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
  runCounted(h, simplex);
  return {h.getModelStatus(), h.getInfo().objective_function_value};
}
}  // namespace

const char* simplexSolverName(ObjectSimplex simplex) {
  return simplex == ObjectSimplex::kHighs ? "highs" : "beers-lp";
}

void runCounted(Highs& h, ObjectSimplex simplex) {
  const bool highs = simplex == ObjectSimplex::kHighs;
  check(h.getOptions().bilevel_simplex_solver == simplexSolverName(simplex),
        "the solver object's simplex solver is the one the solve names");
  LpRouteCounts before, after;
  lpRouteTallyRead(before);
  h.run();
  lpRouteTallyRead(after);
  const int64_t byHighs = after.builtin_simplex_solves - before.builtin_simplex_solves;
  const int64_t byEngine = after.seam_simplex_solves - before.seam_simplex_solves;
  if (highs) {
    ++partCounts.referenceSolves;
    partCounts.referenceHighs += byHighs;
    partCounts.referenceEngine += byEngine;
    check(byEngine == 0, "a reference solve answered by the engine");
  } else {
    ++partCounts.pathSolves;
    partCounts.pathEngine += byEngine;
    partCounts.pathHighs += byHighs;
    check(byHighs == 0, "a solver-object path solve answered by the HiGHS simplex");
  }
}

void checkReferencePart(const std::string& part) {
  const PartCounts c = partCounts;
  std::cout << "part " << part << ": reference solves " << c.referenceSolves
            << " (HiGHS simplex " << c.referenceHighs << ", engine " << c.referenceEngine
            << "), solver-object path solves " << c.pathSolves << " (engine " << c.pathEngine
            << ", HiGHS simplex " << c.pathHighs << ")\n";
  check(c.referenceSolves > 0 && c.referenceHighs > 0,
        part + ": the reference solves ran on the HiGHS simplex");
  check(c.referenceEngine == 0, part + ": no reference solve answered by the engine");
  check(c.pathHighs == 0, part + ": no solver-object path solve answered by the HiGHS simplex");
  check(c.pathSolves == 0 || c.pathEngine > 0,
        part + ": the solver-object path solves ran on the engine");
  partCounts = PartCounts();
}

Reference referenceSolve(const LpModel& md) { return objectSolve(md, ObjectSimplex::kHighs); }

Reference objectPathSolve(const LpModel& md) { return objectSolve(md, ObjectSimplex::kEngine); }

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

// Checks one result against the independent certificates and the native
// reference.  The certificates decide soundness: Infeasible needs a
// rigorous Farkas proof, Cutoff an independent L(y) > cutoff from the
// exported duals, Optimal KKT at 1e-7.  Native is the tie-breaker for
// Optimal objectives: agreement within 1e-7 relative, or "tolerance level"
// (KKT-clean, and below native or within 1e-6 relative above it; a lower
// objective is the safe direction for a bound).
void checkResult(const std::string& tag, const LpModel& md, const DualSimplex& ds, const Result& r,
                 const Reference& ref, double cutoff, RandomStats& st) {
  const std::vector<double>&cl = md.col_lower, &cu = md.col_upper, &rl = md.row_lower,
                     &ru = md.row_upper;
  const bool refOpt = ref.status == HighsModelStatus::kOptimal;
  const bool refInf = ref.status == HighsModelStatus::kInfeasible;
  const double refTol = 1e-7 * std::max(1.0, std::fabs(ref.objective));
  ++st.solves;
  switch (r.status) {
    case Status::kInfeasible: {
      ++st.infeasible;
      std::string why;
      check(farkasCheck(md, cl, cu, rl, ru, ds, &why), tag + " farkas certificate: " + why);
      if (refOpt) ++st.nativeContradicted;
      break;
    }
    case Status::kCutoff: {
      ++st.cutoffs;
      const double L = lagrangeCheck(md, cl, cu, rl, ru, ds);
      check(r.objectiveIsBound && r.objective == r.dualBound && r.objective > cutoff,
            tag + " cutoff export " + fmt(r.objective) + " cutoff " + fmt(cutoff));
      check(L > cutoff, tag + " cutoff not certified: independent L(y)=" + fmt(L) + " cutoff " +
                            fmt(cutoff) + " engine " + fmt(r.objective));
      if (refOpt && r.objective > ref.objective + refTol) {
        check(false, tag + " cutoff bound " + fmt(r.objective) + " above native optimum " + fmt(ref.objective));
        if (const char* path = std::getenv("BEERS_TEST_LP_DUMP_FAIL")) {
          FILE* f = std::fopen(path, "w");
          if (f) {
            std::fprintf(f, "n %d m %d offset %.17g cutoff %.17g L %.17g\n", md.num_col, md.num_row, md.offset, cutoff, L);
            for (int j = 0; j < md.num_col; ++j) {
              std::fprintf(f, "col %d %.17g %.17g %.17g", j, md.col_cost[size_t(j)], cl[size_t(j)], cu[size_t(j)]);
              for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e)
                std::fprintf(f, " %d:%.17g", int(md.a_index[size_t(e)]), md.a_value[size_t(e)]);
              std::fprintf(f, "\n");
            }
            for (int i = 0; i < md.num_row; ++i) std::fprintf(f, "row %d %.17g %.17g\n", i, rl[size_t(i)], ru[size_t(i)]);
            std::vector<double> y;
            ds.getRowDuals(y);
            for (int i = 0; i < md.num_row; ++i) std::fprintf(f, "y %d %.17g\n", i, y[size_t(i)]);
            std::fclose(f);
          }
        }
      }
      if (refOpt && !(ref.objective > cutoff - 1e-9)) ++st.nativeContradicted;
      break;
    }
    case Status::kOptimal: {
      ++st.optimal;
      const Kkt k = kktCheck(md, cl, cu, rl, ru, ds);
      check(k.ok(1e-7), tag + " kkt " + k.str());
      check(std::fabs(k.objective - r.objective) <= 1e-9 * (1 + std::fabs(r.objective)),
            tag + " objective " + fmt(r.objective) + " vs c^T x " + fmt(k.objective));
      check(ref.status != HighsModelStatus::kUnbounded, tag + " optimal " + fmt(r.objective) + " on an LP native calls unbounded");
      if (refInf) {
        ++st.nativeContradicted;  // KKT-clean point: the reference's claim is the tolerance artefact
      } else if (refOpt && std::fabs(r.objective - ref.objective) > refTol) {
        const bool tolLevel =
            k.ok(1e-7) && (r.objective < ref.objective ||
                           r.objective - ref.objective <= 1e-6 * std::max(1.0, std::fabs(ref.objective)));
        if (tolLevel)
          ++st.toleranceLevel;
        else {
          check(false, tag + " optimal " + fmt(r.objective) + " native " + fmt(ref.objective));
          if (const char* path = std::getenv("BEERS_TEST_LP_DUMP_FAIL")) {
            FILE* f = std::fopen(path, "w");
            if (f) {
              std::vector<double> x, srow, y, d;
              ds.getColValues(x);
              ds.getRowValues(srow);
              ds.getRowDuals(y);
              ds.getColDuals(d);
              LpBasis b;
              ds.getBasis(b);
              std::fprintf(f, "n %d m %d offset %.17g ours %.17g native %.17g\n", md.num_col, md.num_row, md.offset,
                           r.objective, ref.objective);
              for (int j = 0; j < md.num_col; ++j) {
                std::fprintf(f, "col %d %.17g %.17g %.17g x %.17g d %.17g st %d :", j, md.col_cost[size_t(j)], cl[size_t(j)],
                             cu[size_t(j)], x[size_t(j)], d[size_t(j)], int(b.col_status[size_t(j)]));
                for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e)
                  std::fprintf(f, " %d:%.17g", int(md.a_index[size_t(e)]), md.a_value[size_t(e)]);
                std::fprintf(f, "\n");
              }
              for (int i = 0; i < md.num_row; ++i)
                std::fprintf(f, "row %d %.17g %.17g s %.17g y %.17g st %d\n", i, rl[size_t(i)], ru[size_t(i)], srow[size_t(i)],
                             y[size_t(i)], int(b.row_status[size_t(i)]));
              std::fclose(f);
            }
          }
        }
      }
      break;
    }
    case Status::kUnbounded: {
      ++st.unbounded;
      // The claim is certified exactly (unboundedCheck); the reference's
      // Optimal / Unknown on such an LP is its dual-tolerance artefact (e.g.
      // a ray improving by 4e-8 per unit of its largest component), counted
      // as nativeContradicted.
      std::string why;
      const bool certified = unboundedCheck(md, ds, &why);
      check(certified, tag + " unbounded certificate: " + why + ", native status " +
                                              std::to_string(int(ref.status)) + " " + fmt(ref.objective));
      if (ref.status != HighsModelStatus::kUnbounded && ref.status != HighsModelStatus::kUnboundedOrInfeasible)
        ++st.nativeContradicted;
      check(!r.objectiveIsBound && r.objective == -inf, tag + " unbounded export " + fmt(r.objective));
      break;
    }
    case Status::kUnreliable:
      ++st.unreliable;
      break;
    default:
      check(false, tag + " unexpected status " + statusName(r.status));
  }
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
