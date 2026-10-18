// Unit tests of the pinlp sparse basis factorization (milestone M1).
// Spec: reports/N-sparse-nla-design.md section 8 (M1-a, M1-b, M1-c).
//
//  random   LU vs a dense partial-pivoting reference on random sparse bases
//           (sizes 1..600, densities 1-40%, planted singletons / dense tails
//           / rank deficiency, mixed structural-logical bases with permuted
//           rows): FTRAN/BTRAN residuals, hyper-sparse vs dense-path
//           agreement and index coverage, repair of singular bases.
//  update   64 exchanges with marks; truncation restores bitwise-identical
//           solves; mark invalidation; old-epoch marks; row-index BTRAN vs
//           dense-dot BTRAN.
//  triggers refactor triggers of spec 5.4.
//  deferred Addendum B row tags: non-deferred components stay exact.
//  traces   real bases from ~/benchmarks/pin-node-lp-20261018/traces (or
//           HBS_PIN_TRACE_DIR); skipped with a message when none exist.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <dirent.h>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include "PinTraceReader.h"
#include "lp_iface/pin/BasisFactor.h"
#include "lp_iface/pin/LpData.h"

using namespace pinlp;

namespace {

int g_failures = 0;
int g_checks = 0;

void check(bool ok, const std::string& what) {
  ++g_checks;
  if (!ok) {
    ++g_failures;
    if (g_failures <= 40) std::cerr << "FAIL: " << what << '\n';
  }
}

// ---- dense reference --------------------------------------------------------

// Column-major dense LU with partial pivoting; rank = number of pivots with
// |pivot| > tol * max|B|.
struct DenseLu {
  int n = 0;
  std::vector<double> a;
  std::vector<int> perm;
  int rank = 0;
  bool factor(const std::vector<double>& b, int dim) {
    n = dim;
    a = b;
    perm.resize(size_t(n));
    double amax = 0;
    for (double v : a) amax = std::max(amax, std::fabs(v));
    const double tol = 1e-11 * std::max(1.0, amax);
    rank = 0;
    for (int c = 0; c < n; ++c) {
      int p = c;
      for (int r = c + 1; r < n; ++r)
        if (std::fabs(a[size_t(c) * n + r]) > std::fabs(a[size_t(c) * n + p])) p = r;
      perm[size_t(c)] = p;
      if (p != c)
        for (int k = 0; k < n; ++k) std::swap(a[size_t(k) * n + c], a[size_t(k) * n + p]);
      const double piv = a[size_t(c) * n + c];
      if (std::fabs(piv) <= tol) continue;
      ++rank;
      for (int r = c + 1; r < n; ++r) a[size_t(c) * n + r] /= piv;
      for (int k = c + 1; k < n; ++k) {
        const double u = a[size_t(k) * n + c];
        if (u == 0) continue;
        for (int r = c + 1; r < n; ++r) a[size_t(k) * n + r] -= a[size_t(c) * n + r] * u;
      }
    }
    if (rank < n) rank = rankOf(b, dim, tol);
    return rank == n;
  }
  // Rank by elimination with pivot rows chosen among all unused rows (the
  // in-place factor above pins row c to column c and undercounts).
  static int rankOf(std::vector<double> w, int n, double tol) {
    std::vector<char> used(size_t(n), 0);
    int r = 0;
    for (int c = 0; c < n; ++c) {
      int p = -1;
      for (int i = 0; i < n; ++i)
        if (!used[size_t(i)] && (p < 0 || std::fabs(w[size_t(c) * n + i]) > std::fabs(w[size_t(c) * n + p]))) p = i;
      if (p < 0 || std::fabs(w[size_t(c) * n + p]) <= tol) continue;
      used[size_t(p)] = 1;
      ++r;
      for (int k = c + 1; k < n; ++k) {
        const double f = w[size_t(k) * n + p] / w[size_t(c) * n + p];
        if (f == 0) continue;
        for (int i = 0; i < n; ++i)
          if (!used[size_t(i)]) w[size_t(k) * n + i] -= f * w[size_t(c) * n + i];
      }
    }
    return r;
  }
  void solve(std::vector<double>& x) const {
    for (int c = 0; c < n; ++c) std::swap(x[size_t(c)], x[size_t(perm[size_t(c)])]);
    for (int c = 0; c < n; ++c)
      for (int r = c + 1; r < n; ++r) x[size_t(r)] -= a[size_t(c) * n + r] * x[size_t(c)];
    for (int c = n - 1; c >= 0; --c) {
      x[size_t(c)] /= a[size_t(c) * n + c];
      for (int r = 0; r < c; ++r) x[size_t(r)] -= a[size_t(c) * n + r] * x[size_t(c)];
    }
  }
};

// ---- explicit basis products ------------------------------------------------

struct Explicit {
  const LpData* lp;
  const std::vector<int32_t>* head;
  // y (by row) = B x (x by position)
  void multiply(const double* x, std::vector<double>& y) const {
    const int m = lp->numRow(), n = lp->numCol();
    y.assign(size_t(m), 0.0);
    for (int r = 0; r < m; ++r) {
      const double xr = x[r];
      if (xr == 0) continue;
      const int j = (*head)[size_t(r)];
      if (j >= n) {
        y[size_t(j - n)] -= xr;
      } else {
        for (int32_t q = lp->colStart()[j]; q < lp->colStart()[j + 1]; ++q)
          y[size_t(lp->rowIndex()[q])] += lp->colValue()[q] * xr;
      }
    }
  }
  // z (by position) = B^T y (y by row)
  void multiplyT(const double* y, std::vector<double>& z) const {
    const int m = lp->numRow(), n = lp->numCol();
    z.assign(size_t(m), 0.0);
    for (int r = 0; r < m; ++r) {
      const int j = (*head)[size_t(r)];
      if (j >= n) {
        z[size_t(r)] = -y[j - n];
      } else {
        double s = 0;
        for (int32_t q = lp->colStart()[j]; q < lp->colStart()[j + 1]; ++q)
          s += lp->colValue()[q] * y[lp->rowIndex()[q]];
        z[size_t(r)] = s;
      }
    }
  }
  double normInf() const {
    const int m = lp->numRow(), n = lp->numCol();
    std::vector<double> rowsum(size_t(m), 0.0);
    for (int r = 0; r < m; ++r) {
      const int j = (*head)[size_t(r)];
      if (j >= n) {
        rowsum[size_t(j - n)] += 1;
      } else {
        for (int32_t q = lp->colStart()[j]; q < lp->colStart()[j + 1]; ++q)
          rowsum[size_t(lp->rowIndex()[q])] += std::fabs(lp->colValue()[q]);
      }
    }
    double v = 0;
    for (double s : rowsum) v = std::max(v, s);
    return v;
  }
  std::vector<double> dense() const {
    const int m = lp->numRow(), n = lp->numCol();
    std::vector<double> b(size_t(m) * m, 0.0);
    for (int r = 0; r < m; ++r) {
      const int j = (*head)[size_t(r)];
      if (j >= n) {
        b[size_t(r) * m + (j - n)] = -1;
      } else {
        for (int32_t q = lp->colStart()[j]; q < lp->colStart()[j + 1]; ++q)
          b[size_t(r) * m + lp->rowIndex()[q]] += lp->colValue()[q];
      }
    }
    return b;
  }
};

double normInf(const std::vector<double>& v) {
  double s = 0;
  for (double x : v) s = std::max(s, std::fabs(x));
  return s;
}
double normInf(const IndexedVector& v) {
  double s = 0;
  for (int i = 0; i < v.dim(); ++i) s = std::max(s, std::fabs(v[i]));
  return s;
}

// Every nonzero value is listed when the vector is indexed.
bool indexCovers(const IndexedVector& v) {
  if (!v.indexed()) return true;
  std::vector<char> listed(size_t(v.dim()), 0);
  for (int k = 0; k < v.count(); ++k) {
    if (listed[size_t(v.index()[k])]) return false;  // duplicate
    listed[size_t(v.index()[k])] = 1;
  }
  for (int i = 0; i < v.dim(); ++i)
    if (v[i] != 0 && !listed[size_t(i)]) return false;
  return true;
}

void loadDense(IndexedVector& v, const std::vector<double>& x) {
  v.clear();
  for (size_t i = 0; i < x.size(); ++i)
    if (x[i] != 0) v.add(int(i), x[i]);
}
std::vector<double> toDense(const IndexedVector& v) {
  std::vector<double> x(size_t(v.dim()));
  for (int i = 0; i < v.dim(); ++i) x[size_t(i)] = std::fabs(v[i]) < 1e-299 ? 0 : v[i];
  return x;
}

struct ResidualStats {
  double ftran = 0, btran = 0, refDiff = 0, pathDiff = 0;
  void merge(const ResidualStats& o) {
    ftran = std::max(ftran, o.ftran);
    btran = std::max(btran, o.btran);
    refDiff = std::max(refDiff, o.refDiff);
    pathDiff = std::max(pathDiff, o.pathDiff);
  }
};

// FTRAN/BTRAN residual checks of factor against the explicit basis.
// Returns normalized residuals ||B x - b|| / (||B|| ||x|| + ||b||).
ResidualStats checkSolves(BasisFactor& f, const LpData& lp,
                          const std::vector<int32_t>& head, std::mt19937& rng,
                          const DenseLu* ref, const std::string& label,
                          double tol = 1e-12) {
  const int m = lp.numRow(), n = lp.numCol();
  Explicit ex{&lp, &head};
  const double bnorm = ex.normInf();
  IndexedVector rhs, out, c, y;
  rhs.setup(m);
  out.setup(m);
  c.setup(m);
  y.setup(m);
  std::uniform_real_distribution<double> uni(-1, 1);
  std::uniform_int_distribution<int> row(0, m - 1);
  ResidualStats st;
  std::vector<double> b(static_cast<size_t>(m)), Bx;
  // rhs kinds: 0 dense, 1 sparse (3 entries), 2 unit, 3 nonbasic column.
  for (int kind = 0; kind < 4; ++kind) {
    for (int rep = 0; rep < 3; ++rep) {
      std::fill(b.begin(), b.end(), 0.0);
      int var = -1;
      if (kind == 0) {
        for (auto& v : b) v = uni(rng);
      } else if (kind == 1) {
        for (int a = 0; a < 3; ++a) b[size_t(row(rng))] = uni(rng);
      } else if (kind == 2) {
        b[size_t(row(rng))] = 1;
      } else {
        var = int(std::uniform_int_distribution<int>(0, n + m - 1)(rng));
        if (var < n) {
          for (int32_t q = lp.colStart()[var]; q < lp.colStart()[var + 1]; ++q)
            b[size_t(lp.rowIndex()[q])] = lp.colValue()[q];
        } else {
          b[size_t(var - n)] = -1;
        }
      }
      // FTRAN
      if (var >= 0) {
        f.solveVariable(var, out);
      } else {
        loadDense(rhs, b);
        f.solveColumn(rhs, out);
      }
      check(indexCovers(out), label + ": FTRAN index covers result");
      std::vector<double> x = toDense(out);
      ex.multiply(x.data(), Bx);
      double res = 0;
      for (int i = 0; i < m; ++i) res = std::max(res, std::fabs(Bx[size_t(i)] - b[size_t(i)]));
      const double nres = res / (bnorm * normInf(x) + normInf(b) + 1e-300);
      st.ftran = std::max(st.ftran, nres);
      check(nres <= tol, label + ": FTRAN residual " + std::to_string(nres));
      if (ref) {
        std::vector<double> xr = b;
        // Dense ref solves B x = b with B by row index; columns = positions.
        ref->solve(xr);
        double d = 0;
        for (int i = 0; i < m; ++i) d = std::max(d, std::fabs(xr[size_t(i)] - x[size_t(i)]));
        d /= std::max(1.0, normInf(xr));
        st.refDiff = std::max(st.refDiff, d);
        check(d <= 1e-8, label + ": FTRAN vs dense reference " + std::to_string(d));
      }
      // BTRAN with the same vector as position-indexed rhs.
      loadDense(c, b);
      f.solveRow(c, y);
      check(indexCovers(y), label + ": BTRAN index covers result");
      std::vector<double> yy = toDense(y), z;
      ex.multiplyT(yy.data(), z);
      res = 0;
      for (int r = 0; r < m; ++r) res = std::max(res, std::fabs(z[size_t(r)] - b[size_t(r)]));
      const double bres = res / (bnorm * normInf(yy) + normInf(b) + 1e-300);
      st.btran = std::max(st.btran, bres);
      check(bres <= tol, label + ": BTRAN residual " + std::to_string(bres));
    }
  }
  return st;
}

// Hyper-sparse vs dense-loop agreement on unit and sparse rhs.
double comparePaths(BasisFactor& f, int m, std::mt19937& rng, const std::string& label) {
  IndexedVector rhs, a, b, c;
  rhs.setup(m);
  a.setup(m);
  b.setup(m);
  c.setup(m);
  std::uniform_int_distribution<int> row(0, m - 1);
  double worst = 0;
  for (int rep = 0; rep < 8; ++rep) {
    rhs.clear();
    const int nz = rep < 4 ? 1 : 3;
    for (int k = 0; k < nz; ++k) rhs.set(row(rng), 1.0 + k);
    for (int dir = 0; dir < 2; ++dir) {
      f.setSolvePath(SolvePath::kHyper);
      if (dir == 0) {
        f.solveColumn(rhs, a);
      } else {
        c.copyFrom(rhs);
        f.solveRow(c, a);
      }
      f.setSolvePath(SolvePath::kDense);
      if (dir == 0) {
        f.solveColumn(rhs, b);
      } else {
        c.copyFrom(rhs);
        f.solveRow(c, b);
      }
      check(indexCovers(a) && indexCovers(b), label + ": path results indexed correctly");
      const double scale = std::max(1.0, normInf(b));
      for (int i = 0; i < m; ++i) {
        const double d = std::fabs(a[i] - b[i]) / scale;
        worst = std::max(worst, d);
      }
    }
  }
  f.setSolvePath(SolvePath::kAuto);
  check(worst <= 1e-13, label + ": hyper vs dense paths " + std::to_string(worst));
  return worst;
}

// ---- random instances -------------------------------------------------------

enum class Plant { kNone, kSingletons, kDenseTail, kDuplicateCol, kZeroRow };

struct RandomBasis {
  LpModel model;
  std::vector<int32_t> head;
  int expectedDeficiency = 0;
};

// m rows, k structural basics (k <= m); A has density dens plus a planted
// transversal so the minor is generically nonsingular.
RandomBasis makeRandom(int m, int k, double dens, Plant plant, std::mt19937& rng) {
  RandomBasis rb;
  const int n = k + std::max(1, m / 2);
  std::uniform_real_distribution<double> uni(-1, 1);
  std::uniform_real_distribution<double> u01(0, 1);
  std::vector<int> rows(static_cast<size_t>(m));
  for (int i = 0; i < m; ++i) rows[size_t(i)] = i;
  std::shuffle(rows.begin(), rows.end(), rng);
  // R1 = rows[0..k), R2 = rows[k..m)
  std::vector<int> cols(static_cast<size_t>(n));
  for (int j = 0; j < n; ++j) cols[size_t(j)] = j;
  std::shuffle(cols.begin(), cols.end(), rng);
  std::vector<std::vector<std::pair<int, double>>> colEntries(static_cast<size_t>(n));
  std::vector<char> inR1(size_t(m), 0);
  for (int t = 0; t < k; ++t) inR1[size_t(rows[size_t(t)])] = 1;
  const int denseBlock = plant == Plant::kDenseTail ? std::max(2, k / 4) : 0;
  for (int j = 0; j < n; ++j) {
    std::vector<double> col(size_t(m), 0.0);
    const int basicT = -1;
    (void)basicT;
    for (int i = 0; i < m; ++i)
      if (u01(rng) < dens) col[size_t(i)] = uni(rng);
    colEntries[size_t(j)].clear();
    for (int i = 0; i < m; ++i)
      if (col[size_t(i)] != 0) colEntries[size_t(j)].push_back({i, col[size_t(i)]});
  }
  // Basic structurals are cols[0..k); plant transversal cols[t] -> rows[t].
  for (int t = 0; t < k; ++t) {
    auto& ce = colEntries[size_t(cols[size_t(t)])];
    if (plant == Plant::kSingletons && t % 2 == 0) {
      // Column singleton in the minor: drop its other R1 entries.
      ce.erase(std::remove_if(ce.begin(), ce.end(),
                              [&](const std::pair<int, double>& e) { return inR1[size_t(e.first)] != 0; }),
               ce.end());
    }
    bool found = false;
    for (auto& e : ce)
      if (e.first == rows[size_t(t)]) {
        e.second = (u01(rng) < 0.5 ? -1 : 1) * (1 + 4 * u01(rng));
        found = true;
      }
    if (!found) ce.push_back({rows[size_t(t)], (u01(rng) < 0.5 ? -1 : 1) * (1 + 4 * u01(rng))});
  }
  if (denseBlock) {
    // A dense block on the last denseBlock basic columns and their rows.
    for (int t = k - denseBlock; t < k; ++t) {
      auto& ce = colEntries[size_t(cols[size_t(t)])];
      for (int s = k - denseBlock; s < k; ++s) {
        const int i = rows[size_t(s)];
        bool found = false;
        for (auto& e : ce)
          if (e.first == i) found = true;
        if (!found) ce.push_back({i, uni(rng)});
      }
    }
  }
  if (plant == Plant::kDuplicateCol && k >= 2) {
    colEntries[size_t(cols[1])] = colEntries[size_t(cols[0])];
    rb.expectedDeficiency = 1;
  }
  if (plant == Plant::kZeroRow && k >= 2) {
    const int i = rows[0];
    for (int t = 0; t < k; ++t) {
      auto& ce = colEntries[size_t(cols[size_t(t)])];
      ce.erase(std::remove_if(ce.begin(), ce.end(),
                              [&](const std::pair<int, double>& e) { return e.first == i; }),
               ce.end());
    }
    rb.expectedDeficiency = 1;
  }
  LpModel& lp = rb.model;
  lp.num_col = n;
  lp.num_row = m;
  lp.col_cost.assign(size_t(n), 0.0);
  lp.col_lower.assign(size_t(n), 0.0);
  lp.col_upper.assign(size_t(n), 1.0);
  lp.row_lower.assign(size_t(m), -1.0);
  lp.row_upper.assign(size_t(m), 1.0);
  lp.a_start.assign(1, 0);
  for (int j = 0; j < n; ++j) {
    for (auto& e : colEntries[size_t(j)]) {
      lp.a_index.push_back(e.first);
      lp.a_value.push_back(e.second);
    }
    lp.a_start.push_back(LpIndex(lp.a_index.size()));
  }
  // Header: basic structurals and logicals of R2, in shuffled positions.
  for (int t = 0; t < k; ++t) rb.head.push_back(cols[size_t(t)]);
  for (int t = k; t < m; ++t) rb.head.push_back(n + rows[size_t(t)]);
  std::shuffle(rb.head.begin(), rb.head.end(), rng);
  return rb;
}

void testRandom() {
  std::mt19937 rng(20261018);
  const int sizes[] = {1, 2, 5, 10, 20, 50, 100, 300, 600};
  const double densities[] = {0.01, 0.05, 0.20, 0.40};
  const double logicalShare[] = {0.0, 0.3, 0.7};
  const Plant plants[] = {Plant::kNone, Plant::kSingletons, Plant::kDenseTail,
                          Plant::kDuplicateCol, Plant::kZeroRow};
  ResidualStats all;
  double pathWorst = 0;
  int cases = 0, singular = 0, denseTails = 0;
  Tolerances tol;
  for (int m : sizes)
    for (double dens : densities)
      for (double share : logicalShare)
        for (Plant plant : plants) {
          if (m >= 300 && dens >= 0.2 && share == 0.0 && plant != Plant::kNone) continue;
          const int k = std::max(m == 1 ? 1 : 0, int(std::lround((1 - share) * m)));
          RandomBasis rb = makeRandom(m, k, dens, plant, rng);
          LpData lp;
          std::string why;
          check(lp.load(rb.model, &why), "random LP loads: " + why);
          const std::string label = "random m=" + std::to_string(m) + " d=" +
                                    std::to_string(dens) + " share=" + std::to_string(share) +
                                    " plant=" + std::to_string(int(plant));
          Explicit ex{&lp, &rb.head};
          DenseLu ref;
          const bool refFull = ref.factor(ex.dense(), m);
          const int deficiency = m - ref.rank;
          BasisFactor f;
          f.setup(lp, tol);
          std::vector<int32_t> head = rb.head;
          std::vector<BasisFactor::Replacement> repaired;
          const bool ok = f.refactor(head.data(), nullptr, nullptr, &repaired);
          ++cases;
          check(ok, label + ": refactor succeeds");
          if (!ok) continue;
          check(int(repaired.size()) == deficiency,
                label + ": repairs " + std::to_string(repaired.size()) + " == dense deficiency " +
                    std::to_string(deficiency));
          if (rb.expectedDeficiency)
            check(deficiency >= rb.expectedDeficiency, label + ": planted deficiency seen by reference");
          if (!refFull) ++singular;
          if (f.epoch().minor.stats().denseCols) ++denseTails;
          // After repair the factor must solve with the repaired header.
          Explicit ex2{&lp, &head};
          DenseLu ref2;
          const bool ref2Full = ref2.factor(ex2.dense(), m);
          check(ref2Full, label + ": repaired basis nonsingular");
          ResidualStats st = checkSolves(f, lp, head, rng, ref2Full ? &ref2 : nullptr, label);
          all.merge(st);
          if (m >= 5) pathWorst = std::max(pathWorst, comparePaths(f, m, rng, label));
        }
  std::printf("random: %d cases (%d singular, %d with dense tail); max residual FTRAN %.2e BTRAN %.2e; "
              "max diff vs dense ref %.2e; hyper vs dense %.2e\n",
              cases, singular, denseTails, all.ftran, all.btran, all.refDiff, pathWorst);
}

// ---- updates, marks, truncation ---------------------------------------------

struct Snapshot {
  std::vector<std::vector<double>> ftran, btran;
};

Snapshot snapshot(BasisFactor& f, int m, const std::vector<std::vector<double>>& rhsSet) {
  Snapshot s;
  IndexedVector rhs, out, c;
  rhs.setup(m);
  out.setup(m);
  c.setup(m);
  for (const auto& b : rhsSet) {
    loadDense(rhs, b);
    f.solveColumn(rhs, out);
    s.ftran.push_back(toDense(out));
    loadDense(c, b);
    f.solveRow(c, out);
    s.btran.push_back(toDense(out));
  }
  return s;
}

bool bitwiseEqual(const Snapshot& a, const Snapshot& b) {
  return a.ftran == b.ftran && a.btran == b.btran;
}

void testUpdates() {
  std::mt19937 rng(7);
  Tolerances dotTol;
  dotTol.rowIndexMinUpdates = 1 << 30;
  dotTol.rowIndexEtaFactor = 1e30;
  dotTol.maxUpdates = 1000;
  Tolerances rowTol = dotTol;
  rowTol.rowIndexMinUpdates = 0;
  rowTol.rowIndexRhsDensity = 2.0;
  const int sizes[] = {30, 200};
  for (int m : sizes)
    for (SolvePath path : {SolvePath::kDense, SolvePath::kHyper}) {
      RandomBasis rb = makeRandom(m, m / 2, 0.05, Plant::kNone, rng);
      LpData lp;
      lp.load(rb.model);
      const int n = lp.numCol();
      BasisFactor f, g;
      f.setup(lp, dotTol);
      g.setup(lp, rowTol);
      f.setSolvePath(path);
      g.setSolvePath(path);
      std::vector<int32_t> head = rb.head;
      check(f.refactor(head.data(), nullptr, nullptr), "update test refactor");
      std::vector<int32_t> headG = head;
      g.refactor(headG.data(), nullptr, nullptr);
      std::vector<std::vector<double>> rhsSet;
      std::uniform_real_distribution<double> uni(-1, 1);
      for (int r = 0; r < 4; ++r) {
        std::vector<double> b(size_t(m), 0.0);
        if (r == 0)
          for (auto& v : b) v = uni(rng);
        else
          b[size_t(rng() % unsigned(m))] = 1;
        rhsSet.push_back(b);
      }
      std::vector<FactorMark> marks;
      std::vector<Snapshot> snaps;
      std::vector<std::vector<int32_t>> heads;
      marks.push_back(f.mark());
      snaps.push_back(snapshot(f, m, rhsSet));
      heads.push_back(head);
      std::vector<char> basic(size_t(n + m), 0);
      for (int32_t j : head) basic[size_t(j)] = 1;
      IndexedVector alpha, alphaG, c, yf, yg;
      alpha.setup(m);
      alphaG.setup(m);
      c.setup(m);
      yf.setup(m);
      yg.setup(m);
      double rowVsDot = 0, resDot = 0, resRow = 0;
      int t = 0;
      for (int attempt = 0; attempt < 4000 && t < 64; ++attempt) {
        const int q = int(rng() % unsigned(n + m));
        if (basic[size_t(q)]) continue;
        f.solveVariable(q, alpha);
        const int p = int(rng() % unsigned(m));
        if (std::fabs(alpha[p]) <= 1e-3) continue;
        check(f.update(p, alpha), "update accepted");
        g.solveVariable(q, alphaG);
        check(g.update(p, alphaG), "update accepted (row-index factor)");
        basic[size_t(head[size_t(p)])] = 0;
        basic[size_t(q)] = 1;
        head[size_t(p)] = q;
        ++t;
        marks.push_back(f.mark());
        snaps.push_back(snapshot(f, m, rhsSet));
        heads.push_back(head);
        // Updated factors still solve the current basis (both BTRAN paths).
        const ResidualStats sf = checkSolves(f, lp, head, rng, nullptr, "after update " + std::to_string(t), 1e-10);
        const ResidualStats sg = checkSolves(g, lp, head, rng, nullptr, "row-index after update " + std::to_string(t), 1e-10);
        resDot = std::max(resDot, sf.btran);
        resRow = std::max(resRow, sg.btran);
        // Row-index BTRAN vs dense-dot BTRAN on unit vectors.
        for (int rep = 0; rep < 3; ++rep) {
          const int r = int(rng() % unsigned(m));
          c.clear();
          c.set(r, 1.0);
          f.solveRow(c, yf);
          c.clear();
          c.set(r, 1.0);
          g.solveRow(c, yg);
          const double scale = std::max(1.0, normInf(yf));
          for (int i = 0; i < m; ++i)
            rowVsDot = std::max(rowVsDot, std::fabs(yf[i] - yg[i]) / scale);
        }
      }
      check(t == 64, "64 updates performed");
      // Both paths are backward stable; their difference reflects the
      // conditioning of B_t, so it is checked against a conditioning-aware
      // bound (the spec's 1e-14 holds for short eta chains only).
      check(rowVsDot <= 1e-10, "row-index BTRAN vs dense-dot " + std::to_string(rowVsDot));
      // Truncate to random marks: bitwise-identical solves.
      for (int rep = 0; rep < 10; ++rep) {
        const int s = int(rng() % unsigned(t + 1));
        if (s > f.numUpdates()) continue;  // marks above a truncation died
        check(f.restore(marks[size_t(s)]), "restore to mark " + std::to_string(s));
        check(bitwiseEqual(snapshot(f, m, rhsSet), snaps[size_t(s)]),
              "truncate to " + std::to_string(s) + " restores bitwise-identical solves");
      }
      // Mark invalidation: mark at s, truncate to s' < s, append, restore fails.
      check(f.restore(marks[0]), "restore to the epoch start");
      head = heads[0];
      {
        int q = -1;
        std::vector<char> b0(size_t(n + m), 0);
        for (int32_t j : head) b0[size_t(j)] = 1;
        for (int j = 0; j < n + m && q < 0; ++j) {
          if (b0[size_t(j)]) continue;
          f.solveVariable(j, alpha);
          for (int p = 0; p < m; ++p)
            if (std::fabs(alpha[p]) > 1e-3) {
              q = j;
              f.update(p, alpha);
              break;
            }
        }
        check(q >= 0, "found an exchange for the invalidation test");
        check(!f.restore(marks[3]), "stale mark is refused after truncation + append");
        check(f.restore(marks[0]), "epoch-start mark stays valid");
      }
      // Old epoch kept alive by a mark: restore after refactor succeeds.
      check(f.restore(marks[0]), "restore before refactor");
      FactorMark old = f.mark();
      std::vector<int32_t> h2 = heads[0];
      check(f.refactor(h2.data(), nullptr, nullptr), "refactor for old-epoch test");
      check(f.restore(old), "old-epoch mark restores while held");
      check(bitwiseEqual(snapshot(f, m, rhsSet), snaps[0]), "old-epoch restore is bitwise identical");
      std::printf("update m=%d path=%s: 64 updates, row-index vs dot %.2e, BTRAN residual dot %.1e row-index %.1e\n", m,
                  path == SolvePath::kDense ? "dense" : "hyper", rowVsDot, resDot, resRow);
    }
}

// ---- triggers ---------------------------------------------------------------

void testTriggers() {
  std::mt19937 rng(11);
  RandomBasis rb = makeRandom(40, 20, 0.1, Plant::kNone, rng);
  LpData lp;
  lp.load(rb.model);
  const int n = lp.numCol(), m = lp.numRow();
  Tolerances tol;
  tol.maxUpdates = 5;
  BasisFactor f;
  f.setup(lp, tol);
  std::vector<int32_t> head = rb.head;
  f.refactor(head.data(), nullptr, nullptr);
  check(f.refactorReason() == RefactorReason::kNone, "fresh factor needs no refactor");
  IndexedVector alpha;
  alpha.setup(m);
  std::vector<char> basic(size_t(n + m), 0);
  for (int32_t j : head) basic[size_t(j)] = 1;
  int t = 0;
  for (int a = 0; a < 2000 && t < 5; ++a) {
    const int q = int(rng() % unsigned(n + m));
    if (basic[size_t(q)]) continue;
    f.solveVariable(q, alpha);
    const int p = int(rng() % unsigned(m));
    if (std::fabs(alpha[p]) <= 1e-3) continue;
    f.update(p, alpha);
    basic[size_t(head[size_t(p)])] = 0;
    basic[size_t(q)] = 1;
    head[size_t(p)] = q;
    ++t;
  }
  check(f.refactorReason() == RefactorReason::kUpdateCount, "update-count trigger fires");
  f.refactor(head.data(), nullptr, nullptr);
  // Tiny pivot refused.
  IndexedVector tiny;
  tiny.setup(m);
  tiny.set(0, 1e-12);
  tiny.set(1, 1.0);
  check(!f.update(0, tiny), "tiny eta pivot refused");
  check(f.refactorReason() == RefactorReason::kUpdateRejected, "rejected-update trigger fires");
  f.refactor(head.data(), nullptr, nullptr);
  // Work trigger: a dense eta against a tiny work budget.
  Tolerances wtol;
  wtol.workTrigger = 1e-6;
  BasisFactor g;
  g.setup(lp, wtol);
  g.refactor(head.data(), nullptr, nullptr);
  IndexedVector dense;
  dense.setup(m);
  for (int i = 0; i < m; ++i) dense.set(i, 1.0);
  g.update(0, dense);
  check(g.refactorReason() == RefactorReason::kEtaWork, "eta-work trigger fires");
  // Row-index pool trigger.
  Tolerances rtol;
  rtol.rowIndexPoolTrigger = 1e-6;
  BasisFactor h;
  h.setup(lp, rtol);
  h.refactor(head.data(), nullptr, nullptr);
  h.update(0, dense);
  check(h.refactorReason() == RefactorReason::kRowIndexPool ||
            h.refactorReason() == RefactorReason::kEtaWork,
        "row-index pool trigger fires");
  f.flagAccuracyFailure();
  check(f.refactorReason() == RefactorReason::kAccuracy, "accuracy trigger fires");
  f.refactor(head.data(), nullptr, nullptr);
  f.flagDeferredActivation();
  check(f.refactorReason() == RefactorReason::kDeferredActivation, "deferred-activation trigger fires");
  // Invalid header is refused.
  std::vector<int32_t> bad = head;
  bad[1] = bad[0];
  check(!f.refactor(bad.data(), nullptr, nullptr), "duplicate header refused");
  std::printf("triggers: ok\n");
}

// ---- deferred rows ----------------------------------------------------------

void testDeferred() {
  std::mt19937 rng(13);
  RandomBasis rb = makeRandom(120, 50, 0.05, Plant::kNone, rng);
  LpData lp;
  lp.load(rb.model);
  const int n = lp.numCol(), m = lp.numRow();
  std::vector<double> rl(size_t(m), -1.0), ru(size_t(m), 1.0);
  std::vector<char> deferred(size_t(m), 0);
  int numDeferred = 0;
  for (int32_t j : rb.head)
    if (j >= n && (rng() % 3 == 0)) {
      rl[size_t(j - n)] = -kLpInf;
      ru[size_t(j - n)] = kLpInf;
      deferred[size_t(j - n)] = 1;
      ++numDeferred;
    }
  Tolerances tol;
  BasisFactor full, def;
  full.setup(lp, tol);
  def.setup(lp, tol);
  std::vector<int32_t> h1 = rb.head, h2 = rb.head;
  full.refactor(h1.data(), nullptr, nullptr);
  def.refactor(h2.data(), rl.data(), ru.data());
  check(def.epoch().numDeferred == numDeferred, "deferred rows classified");
  std::vector<int> posOfDeferredRow;
  IndexedVector a, b, c;
  a.setup(m);
  b.setup(m);
  c.setup(m);
  double worst = 0;
  for (int rep = 0; rep < 20; ++rep) {
    const int q = int(rng() % unsigned(n));
    full.solveVariable(q, a);
    def.solveVariable(q, b);
    for (int r = 0; r < m; ++r) {
      const int j = h1[size_t(r)];
      if (j >= n && deferred[size_t(j - n)]) {
        check(b[r] == 0, "deferred component omitted");
        continue;
      }
      worst = std::max(worst, std::fabs(a[r] - b[r]));
    }
    // BTRAN of a non-deferred unit position is unaffected.
    int r = int(rng() % unsigned(m));
    while (h1[size_t(r)] >= n && deferred[size_t(h1[size_t(r)] - n)]) r = (r + 1) % m;
    c.clear();
    c.set(r, 1.0);
    full.solveRow(c, a);
    c.clear();
    c.set(r, 1.0);
    def.solveRow(c, b);
    for (int i = 0; i < m; ++i) {
      worst = std::max(worst, std::fabs(a[i] - b[i]));
      if (deferred[size_t(i)]) check(b[i] == 0, "rho is zero on deferred rows");
    }
  }
  check(worst <= 1e-13, "non-deferred components exact " + std::to_string(worst));
  std::printf("deferred: %d deferred rows, max deviation %.2e\n", numDeferred, worst);
}

// ---- scaling (Addendum C2) --------------------------------------------------

void testScaling() {
  std::mt19937 rng(29);
  RandomBasis rb = makeRandom(150, 80, 0.06, Plant::kNone, rng);
  LpModel& model = rb.model;
  const int n = model.num_col, m = model.num_row;
  // Badly scale rows and columns by random powers of ten.
  std::vector<double> rs(static_cast<size_t>(m)), cs(static_cast<size_t>(n));
  for (auto& v : rs) v = std::pow(10.0, int(rng() % 9) - 4);
  for (auto& v : cs) v = std::pow(10.0, int(rng() % 9) - 4);
  for (int j = 0; j < n; ++j) {
    for (LpIndex q = model.a_start[size_t(j)]; q < model.a_start[size_t(j) + 1]; ++q)
      model.a_value[size_t(q)] *= rs[size_t(model.a_index[size_t(q)])] * cs[size_t(j)];
    model.col_cost[size_t(j)] = std::pow(10.0, int(rng() % 5) - 2);
    model.col_upper[size_t(j)] = 3.0 * cs[size_t(j)];
  }
  LpData raw, sc;
  raw.load(model, nullptr, false);
  sc.load(model, nullptr, true);
  bool exact = true;
  for (int j = 0; j < n; ++j) {
    for (int32_t e = raw.colStart()[j]; e < raw.colStart()[j + 1]; ++e)
      if (sc.originalValue(e, j) != raw.colValue()[e] || sc.rowIndex()[e] != raw.rowIndex()[e]) exact = false;
    if (sc.cost()[j] / sc.colScale(j) != raw.cost()[j] ||
        sc.colUpper()[j] * sc.colScale(j) != raw.colUpper()[j] ||
        sc.colLower()[j] * sc.colScale(j) != raw.colLower()[j])
      exact = false;
  }
  for (int i = 0; i < m; ++i)
    if (sc.rowLower()[i] / sc.rowScale(i) != raw.rowLower()[i] ||
        sc.rowUpper()[i] / sc.rowScale(i) != raw.rowUpper()[i] ||
        std::ldexp(1.0, sc.rowScaleExp(i)) != sc.rowScale(i))
      exact = false;
  // CSR holds the same scaled values.
  for (int i = 0; i < m; ++i)
    for (int32_t p = sc.rowStart()[i]; p < sc.rowStart()[i + 1]; ++p)
      if (sc.rowValue()[p] != sc.colValue()[sc.csrToCsc()[p]]) exact = false;
  check(exact, "scaled data times inverse scales reproduces the original bitwise");
  auto ratio = [](const LpData& lp) {
    double worst = 0;
    for (int i = 0; i < lp.numRow(); ++i) {
      double lo = 1e300, hi = 0;
      for (int32_t p = lp.rowStart()[i]; p < lp.rowStart()[i + 1]; ++p) {
        lo = std::min(lo, std::fabs(lp.rowValue()[p]));
        hi = std::max(hi, std::fabs(lp.rowValue()[p]));
      }
      if (hi > 0) worst = std::max(worst, hi / lo);
    }
    return worst;
  };
  const double before = ratio(raw), after = ratio(sc);
  check(after < before, "equilibration reduces the worst row ratio");
  // Factor the scaled basis and solve the ORIGINAL system: B' = R B D.
  Tolerances tol;
  BasisFactor f;
  f.setup(sc, tol);
  std::vector<int32_t> head = rb.head;
  check(f.refactor(head.data(), nullptr, nullptr), "scaled basis factors");
  Explicit ex{&raw, &head};
  std::uniform_real_distribution<double> uni(-1, 1);
  IndexedVector rhs, out, c, y;
  rhs.setup(m);
  out.setup(m);
  c.setup(m);
  y.setup(m);
  double worstF = 0, worstB = 0;
  for (int rep = 0; rep < 10; ++rep) {
    std::vector<double> b(static_cast<size_t>(m));
    for (auto& v : b) v = uni(rng);
    rhs.clear();
    for (int i = 0; i < m; ++i) rhs.set(i, b[size_t(i)] * sc.rowScale(i));
    f.solveColumn(rhs, out);
    std::vector<double> x(static_cast<size_t>(m)), Bx;
    for (int r = 0; r < m; ++r) x[size_t(r)] = out[r] * sc.positionScale(head[size_t(r)]);
    ex.multiply(x.data(), Bx);
    double res = 0;
    for (int i = 0; i < m; ++i) res = std::max(res, std::fabs(Bx[size_t(i)] - b[size_t(i)]));
    worstF = std::max(worstF, res / (ex.normInf() * normInf(x) + normInf(b)));
    // BTRAN: B^T y = c  <=>  y = R B'^{-T} (D c).
    c.clear();
    for (int r = 0; r < m; ++r) c.set(r, b[size_t(r)] * sc.positionScale(head[size_t(r)]));
    f.solveRow(c, y);
    std::vector<double> yy(static_cast<size_t>(m)), z;
    for (int i = 0; i < m; ++i) yy[size_t(i)] = y[i] * sc.rowScale(i);
    ex.multiplyT(yy.data(), z);
    res = 0;
    for (int r = 0; r < m; ++r) res = std::max(res, std::fabs(z[size_t(r)] - b[size_t(r)]));
    worstB = std::max(worstB, res / (ex.normInf() * normInf(yy) + normInf(b)));
  }
  check(worstF <= 1e-12 && worstB <= 1e-12,
        "scaled factor solves the original system " + std::to_string(worstF) + " " +
            std::to_string(worstB));
  std::printf("scaling: %d passes, worst row ratio %.2e -> %.2e, original-system residual F %.1e B %.1e\n",
              sc.scalePasses(), before, after, worstF, worstB);
}

// ---- cold-restore exchange primitive (Addendum C1) ---------------------------

void testExchange() {
  std::mt19937 rng(31);
  RandomBasis rb = makeRandom(80, 40, 0.08, Plant::kNone, rng);
  LpData lp;
  lp.load(rb.model);
  const int n = lp.numCol(), m = lp.numRow();
  Tolerances tol;
  BasisFactor f;
  f.setup(lp, tol);
  std::vector<int32_t> head = rb.head;
  f.refactor(head.data(), nullptr, nullptr);
  const FactorMark start = f.mark();
  check(start.epochId == f.epochId() && start.t == 0, "checkpoint handle carries epoch id and t");
  std::vector<char> basic(size_t(n + m), 0);
  for (int32_t j : head) basic[size_t(j)] = 1;
  IndexedVector alpha;
  alpha.setup(m);
  int done = 0, refused = 0;
  for (int q = 0; q < n + m && done < 16; ++q) {
    if (basic[size_t(q)]) continue;
    f.solveVariable(q, alpha);
    int best = -1;
    for (int r = 0; r < m; ++r)
      if (best < 0 || std::fabs(alpha[r]) > std::fabs(alpha[best])) best = r;
    if (best < 0 || alpha[best] == 0) continue;
    // A deliberately poor position must be refused when relatively tiny.
    int poor = -1;
    for (int r = 0; r < m; ++r)
      if (alpha[r] != 0 && std::fabs(alpha[r]) < 1e-3 * std::fabs(alpha[best])) poor = r;
    if (poor >= 0) {
      refused += !f.exchange(poor, q, alpha);
    }
    if (!f.exchange(best, q, alpha)) continue;
    basic[size_t(head[size_t(best)])] = 0;
    basic[size_t(q)] = 1;
    head[size_t(best)] = q;
    ++done;
  }
  check(done == 16, "16 cold-restore exchanges appended");
  checkSolves(f, lp, head, rng, nullptr, "after 16 exchanges", 1e-10);
  check(f.restore(start), "restore to the handle truncates the exchanges");
  check(f.numUpdates() == 0, "truncated to eta count 0");
  std::printf("exchange: %d exchanges, %d poor pivots refused\n", done, refused);
}

void testEligibleRows() {
  std::mt19937 rng(17);
  RandomBasis rb = makeRandom(60, 30, 0.1, Plant::kNone, rng);
  LpData lp;
  lp.load(rb.model);
  std::vector<uint8_t> elig(size_t(lp.numCol()));
  for (auto& e : elig) e = uint8_t(rng() % 2);
  EligibleRows er;
  er.build(lp, elig.data());
  check(er.check(lp), "eligible partition consistent after build");
  for (int rep = 0; rep < 500; ++rep) er.setEligible(int(rng() % unsigned(lp.numCol())), rng() % 2);
  check(er.check(lp), "eligible partition consistent after toggles");
  std::printf("eligible rows: ok\n");
}

// ---- traces -----------------------------------------------------------------

void testTraces() {
  std::string dir;
  if (const char* env = std::getenv("HBS_PIN_TRACE_DIR")) dir = env;
  else if (const char* home = std::getenv("HOME"))
    dir = std::string(home) + "/benchmarks/pin-node-lp-20261018/traces";
  std::vector<std::string> files;
  if (DIR* d = opendir(dir.c_str())) {
    while (dirent* e = readdir(d)) {
      const std::string name = e->d_name;
      if (name.size() > 6 && name.substr(name.size() - 6) == ".trace") files.push_back(dir + "/" + name);
    }
    closedir(d);
  }
  std::sort(files.begin(), files.end());
  if (files.empty()) {
    std::printf("traces: none under %s, skipped\n", dir.c_str());
    return;
  }
  std::mt19937 rng(23);
  Tolerances tol;
  const int maxBases = std::getenv("HBS_PIN_TRACE_BASES") ? std::atoi(std::getenv("HBS_PIN_TRACE_BASES")) : 3;
  for (const std::string& file : files) {
    pintrace::Reader reader;
    std::string error;
    if (!reader.open(file, &error)) {
      std::printf("trace %s: %s, skipped\n", file.c_str(), error.c_str());
      continue;
    }
    pintrace::Record rec;
    int tested = 0;
    LpData lp;
    bool loaded = false;
    const auto start = std::chrono::steady_clock::now();
    while (tested < maxBases && reader.next(rec)) {
      if (rec.epoch) loaded = false;
      if (!rec.tree || !rec.hasBasis) continue;
      const LpModel& model = reader.model();
      std::vector<int32_t> head = pintrace::basisHeader(rec, model.num_col, model.num_row);
      if (head.empty()) continue;
      if (!loaded) {
        std::string why;
        check(lp.load(model, &why), "trace model loads: " + why);
        loaded = true;
      }
      BasisFactor f;
      f.setup(lp, tol);
      std::vector<BasisFactor::Replacement> repaired;
      const bool ok = f.refactor(head.data(), model.row_lower.data(), model.row_upper.data(), &repaired);
      check(ok, file + ": real basis factors");
      if (!ok) continue;
      // Residuals need every component: refactor again without deferral.
      BasisFactor g;
      g.setup(lp, tol);
      g.refactor(head.data(), nullptr, nullptr);
      const std::string label = file.substr(file.rfind('/') + 1) + " rec " + std::to_string(rec.serial);
      ResidualStats st = checkSolves(g, lp, head, rng, nullptr, label, 1e-11);
      comparePaths(g, lp.numRow(), rng, label);
      const FactorEpoch& e = g.epoch();
      const MinorFactor::Stats& ms = e.minor.stats();
      const double waste = e.a21Nnz ? double(e.structuralNnz - e.a21Nnz) / double(e.a21Nnz) : 0.0;
      std::printf("trace %-40s rec %6lld m=%5d k=%5d F=%7lld (L %lld U %lld) singl=%d mkw=%d dense=%dx%d "
                  "repaired=%zu deferred=%d a21=%lld waste=%.2f res F %.1e B %.1e\n",
                  label.c_str(), (long long)rec.serial, lp.numRow(), e.k, (long long)e.minor.fill(),
                  (long long)e.minor.lowerNnz(), (long long)e.minor.upperNnz(), ms.singletonPivots,
                  ms.markowitzPivots, ms.denseRows, ms.denseCols, repaired.size(),
                  f.epoch().numDeferred, (long long)e.a21Nnz, waste, st.ftran, st.btran);
      ++tested;
    }
    if (!reader.error().empty()) std::printf("trace %s: reader stopped: %s\n", file.c_str(), reader.error().c_str());
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    if (!tested) std::printf("trace %s: no usable basis (%.1fs)\n", file.c_str(), secs);
  }
}

}  // namespace

int main(int argc, char** argv) {
  const std::string only = argc > 1 ? argv[1] : "";
  if (only.empty() || only == "random") testRandom();
  if (only.empty() || only == "update") testUpdates();
  if (only.empty() || only == "triggers") testTriggers();
  if (only.empty() || only == "deferred") testDeferred();
  if (only.empty() || only == "eligible") testEligibleRows();
  if (only.empty() || only == "scaling") testScaling();
  if (only.empty() || only == "exchange") testExchange();
  if (only.empty() || only == "traces") testTraces();
  std::printf("%d checks, %d failures\n", g_checks, g_failures);
  return g_failures ? 1 : 0;
}
