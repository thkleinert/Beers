// Unit and workload tests of the pinlp dual simplex (milestone M2).
// Spec: reports/N-sparse-nla-design.md section 8 (M2-a, M2-b) and Addendum C.
//
//  hand      small hand LPs: optimal, infeasible (certified ray), cutoff
//            (verified bound), boxed flips (BFRT), fixed/free columns,
//            ranged rows, degenerate pairs; KKT check in original units.
//  random    random bounded LPs (mixed column/row bound types, badly scaled
//            rows/columns) vs a native reference solve: status, objective,
//            KKT; warm re-solves after random bound edits; checkpoint
//            save/activate restores the vectors exactly.
//  workload  .pinwl replays (~/benchmarks/pin-node-lp-20261018/workloads or
//            HBS_PIN_WORKLOAD_DIR; skipped when absent): per epoch cold seed,
//            warm tree records, reinstalls via checkpoint or cold restore;
//            status/objective agreement with the dump's replay outcome.
//            HBS_PIN_WORKLOADS=name1,name2 selects traces;
//            HBS_PIN_WORKLOAD_RECORDS=N caps every trace.
#include <algorithm>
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
#include "lp_iface/pin/DualSimplex.h"
#include "pin_record_options.h"
#include "pin_replay.h"
#include "pin_workload.h"

using namespace pinlp;

namespace {

int g_failures = 0;
int g_checks = 0;

void check(bool ok, const std::string& what) {
  ++g_checks;
  if (!ok) {
    ++g_failures;
    if (g_failures <= 60) std::cerr << "FAIL: " << what << '\n';
  }
}

inline uint64_t tsc() {
#if defined(__x86_64__)
  unsigned lo, hi;
  __asm__ __volatile__("rdtsc" : "=a"(lo), "=d"(hi));
  return (uint64_t(hi) << 32) | lo;
#else
  return 0;
#endif
}

std::string fmt(double v) {
  char b[64];
  std::snprintf(b, sizeof b, "%.12g", v);
  return b;
}

// ---- model helpers ---------------------------------------------------------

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

// KKT check in original units from the engine's exports.  Returns the worst
// violations; ok iff all <= tol.
struct Kkt {
  double primal = 0, dual = 0, residual = 0, redcost = 0, objective = 0;
  bool ok(double tol = 1e-6) const {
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
  std::vector<double> act(static_cast<size_t>(m), 0.0);
  double obj = md.offset;
  for (int j = 0; j < n; ++j) {
    obj += md.col_cost[size_t(j)] * x[size_t(j)];
    double dj = md.col_cost[size_t(j)];
    for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e) {
      act[size_t(md.a_index[size_t(e)])] += md.a_value[size_t(e)] * x[size_t(j)];
      dj -= md.a_value[size_t(e)] * y[size_t(md.a_index[size_t(e)])];
    }
    k.redcost = std::max(k.redcost, std::fabs(dj - d[size_t(j)]) / (1 + std::fabs(dj)));
    const double l = cl[size_t(j)], u = cu[size_t(j)];
    k.primal = std::max(k.primal, std::max(l - x[size_t(j)], x[size_t(j)] - u));
    const LpBasisStatus st = b.col_status[size_t(j)];
    if (st == LpBasisStatus::kBasic)
      k.dual = std::max(k.dual, std::fabs(dj));
    else if (l == u) {
    } else if (st == LpBasisStatus::kLower)
      k.dual = std::max(k.dual, -dj);
    else if (st == LpBasisStatus::kUpper)
      k.dual = std::max(k.dual, dj);
    else
      k.dual = std::max(k.dual, std::fabs(dj));
  }
  for (int i = 0; i < m; ++i) {
    k.residual = std::max(k.residual, std::fabs(act[size_t(i)] - s[size_t(i)]) /
                                          (1 + std::fabs(act[size_t(i)])));
    k.primal = std::max(k.primal, std::max(rl[size_t(i)] - s[size_t(i)], s[size_t(i)] - ru[size_t(i)]));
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
  k.objective = obj;
  return k;
}

// Farkas certificate check in original units: w = exported ray, proves
// min_x w^T A x > max_s w^T s over the boxes (w_i > 0 pairs with ru).
bool farkasCheck(const LpModel& md, const std::vector<double>& cl, const std::vector<double>& cu,
                 const std::vector<double>& rl, const std::vector<double>& ru,
                 const DualSimplex& ds) {
  LpSparseVector ray;
  if (!ds.farkasRay(ray)) return false;
  std::vector<double> w(size_t(md.num_row), 0.0);
  for (LpIndex k = 0; k < ray.count; ++k) w[size_t(ray.index[size_t(k)])] = ray.array[size_t(ray.index[size_t(k)])];
  double wmax = 0;
  for (double v : w) wmax = std::max(wmax, std::fabs(v));
  double minAx = 0, maxS = 0;
  for (int j = 0; j < md.num_col; ++j) {
    double z = 0, amax = 0;
    for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e) {
      z += w[size_t(md.a_index[size_t(e)])] * md.a_value[size_t(e)];
      amax = std::max(amax, std::fabs(md.a_value[size_t(e)]));
    }
    // Rounding noise of a basic column (z = 0 in exact arithmetic).
    const double zabs = wmax * amax;
    if (std::fabs(z) <= 1e-9 * zabs) continue;
    const double b = z > 0 ? cl[size_t(j)] : cu[size_t(j)];
    if (std::isinf(b)) {
      if (std::getenv("HBS_PIN_KKT_DEBUG")) std::cout << "  farkasCheck: col " << j << " z=" << z << " zabs=" << zabs << " inf bound\n";
      return false;
    }
    minAx += z * b;
  }
  for (int i = 0; i < md.num_row; ++i) {
    if (w[size_t(i)] == 0) continue;
    const double b = w[size_t(i)] > 0 ? ru[size_t(i)] : rl[size_t(i)];
    if (std::isinf(b)) {
      if (std::getenv("HBS_PIN_KKT_DEBUG")) std::cout << "  farkasCheck: row " << i << " w=" << w[size_t(i)] << " inf bound\n";
      return false;
    }
    maxS += w[size_t(i)] * b;
  }
  if (std::getenv("HBS_PIN_KKT_DEBUG") && !(minAx > maxS)) std::cout << "  farkasCheck: minAx=" << fmt(minAx) << " maxS=" << fmt(maxS) << "\n";
  return minAx > maxS;
}

// Native reference solve (presolve off, dual simplex, serial).
struct Reference {
  HighsModelStatus status;
  double objective;
};
Reference referenceSolve(const LpModel& md) {
  Highs h;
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

// ---- hand LPs ----------------------------------------------------------------

const double inf = kLpInf;

void runHand(const std::string& name, Dense A, std::vector<double> c, std::vector<double> cl,
             std::vector<double> cu, std::vector<double> rl, std::vector<double> ru,
             PinStatus expect, double expectObj, double cutoff = inf) {
  LpModel md = toModel(A, c, cl, cu, rl, ru);
  DualSimplex ds;
  std::string why;
  check(ds.load(md, &why), name + ": load " + why);
  PinRequest req;
  req.cutoff = cutoff;
  LpBasis none;
  const PinResult r = ds.solveFromBasis(none, req);
  check(r.status == expect, name + ": status " + pinStatusName(r.status) + " (" +
                                pinDeclineName(r.reason) + ") expected " + pinStatusName(expect));
  if (expect == PinStatus::kOptimal && r.status == PinStatus::kOptimal) {
    check(std::fabs(r.objective - expectObj) <= 1e-9 * std::max(1.0, std::fabs(expectObj)),
          name + ": objective " + fmt(r.objective) + " expected " + fmt(expectObj));
    const Kkt k = kktCheck(md, cl, cu, rl, ru, ds);
    check(k.ok(1e-9), name + ": kkt " + k.str());
  }
  if (r.status == PinStatus::kInfeasible)
    check(farkasCheck(md, cl, cu, rl, ru, ds), name + ": farkas certificate");
  if (expect != PinStatus::kInfeasible) {
    const Reference ref = referenceSolve(md);
    if (ref.status == HighsModelStatus::kOptimal && r.status == PinStatus::kOptimal)
      check(std::fabs(ref.objective - r.objective) <= 1e-9 * std::max(1.0, std::fabs(ref.objective)),
            name + ": native objective " + fmt(ref.objective));
    if (r.status == PinStatus::kCutoff)
      check(ref.objective > cutoff, name + ": cutoff but native optimum " + fmt(ref.objective));
  }
}

void testHand() {
  {  // min -x1 - x2, x1 + x2 <= 1, boxed
    Dense A{1, 2, {1, 1}};
    runHand("simple", A, {-1, -1}, {0, 0}, {1, 1}, {-inf}, {1}, PinStatus::kOptimal, -1);
    runHand("simple-cutoff", A, {-1, -1}, {0, 0}, {1, 1}, {-inf}, {1}, PinStatus::kCutoff, 0,
            -1.5);
  }
  {  // infeasible: x1 + x2 >= 3 with x <= 1
    Dense A{1, 2, {1, 1}};
    runHand("infeasible", A, {1, 1}, {0, 0}, {1, 1}, {3}, {inf}, PinStatus::kInfeasible, 0);
  }
  {  // infeasible equality system
    Dense A{2, 2, {1, 1, 1, -1}};
    runHand("infeasible-eq", A, {0, 0}, {0, 0}, {1, 1}, {1.5, 1}, {1.5, 1}, PinStatus::kInfeasible,
            0);
  }
  {  // fractional knapsack: many boxed flips
    const int n = 12;
    Dense A{1, n, std::vector<double>(static_cast<size_t>(n))};
    std::vector<double> c(static_cast<size_t>(n)), cl(static_cast<size_t>(n), 0), cu(static_cast<size_t>(n), 1);
    std::vector<std::pair<double, int>> ord;
    for (int j = 0; j < n; ++j) {
      A.at(0, j) = 1 + (j * 7) % 5;
      c[size_t(j)] = -(3 + (j * 11) % 7);
      ord.push_back({c[size_t(j)] / A.at(0, j), j});
    }
    std::sort(ord.begin(), ord.end());
    double cap = 13, obj = 0;
    for (auto& o : ord) {
      const int j = o.second;
      const double take = std::min(1.0, cap / A.at(0, j));
      if (take <= 0) break;
      obj += take * c[size_t(j)];
      cap -= take * A.at(0, j);
    }
    runHand("knapsack-bfrt", A, c, cl, cu, {-inf}, {13}, PinStatus::kOptimal, obj);
  }
  {  // free and fixed columns, equality and ranged rows
    // min x0 + 2 x1 - x2 + 0 x3; x0 free, x3 fixed at 2
    // r0: x0 + x1 + x2 = 4 ; r1: 1 <= x0 - x2 + x3 <= 3 ; r2: x1 + x3 >= 2.5
    Dense A{3, 4, {1, 1, 1, 0, 1, 0, -1, 1, 0, 1, 0, 1}};
    LpModel md = toModel(A, {1, 2, -1, 0}, {-inf, 0, 0, 2}, {inf, 10, 3, 2}, {4, 1, 2.5},
                         {4, 3, inf});
    const Reference ref = referenceSolve(md);
    runHand("free-fixed-ranged", A, {1, 2, -1, 0}, {-inf, 0, 0, 2}, {inf, 10, 3, 2}, {4, 1, 2.5},
            {4, 3, inf}, PinStatus::kOptimal, ref.objective);
  }
  {  // degenerate pairs: complementarity-like structure with many ties
    const int k = 6;
    Dense A{k + 1, 2 * k, std::vector<double>(size_t((k + 1) * 2 * k), 0.0)};
    std::vector<double> c(static_cast<size_t>(2 * k)), cl(static_cast<size_t>(2 * k), 0), cu(static_cast<size_t>(2 * k), 1);
    std::vector<double> rl(static_cast<size_t>(k + 1)), ru(static_cast<size_t>(k + 1));
    for (int p = 0; p < k; ++p) {
      A.at(p, 2 * p) = 1;
      A.at(p, 2 * p + 1) = 1;
      rl[size_t(p)] = 1;
      ru[size_t(p)] = 1;
      c[size_t(2 * p)] = 1;
      c[size_t(2 * p + 1)] = 1;
      A.at(k, 2 * p) = 1;
    }
    rl[size_t(k)] = 2;
    ru[size_t(k)] = 2;
    LpModel md = toModel(A, c, cl, cu, rl, ru);
    const Reference ref = referenceSolve(md);
    runHand("degenerate-pairs", A, c, cl, cu, rl, ru, PinStatus::kOptimal, ref.objective);
  }
  {  // badly scaled rows/columns (scaling and original-unit tolerances)
    Dense A{2, 3, {1e6, 2e6, 0, 0, 3e-5, 1e-5}};
    LpModel md = toModel(A, {1e-3, -2, 5e3}, {0, 0, 0}, {10, 1e3, 4}, {1e6, 1e-5},
                         {inf, 2e-5});
    const Reference ref = referenceSolve(md);
    runHand("badly-scaled", A, {1e-3, -2, 5e3}, {0, 0, 0}, {10, 1e3, 4}, {1e6, 1e-5},
            {inf, 2e-5}, PinStatus::kOptimal, ref.objective);
  }
}

// ---- soundness regressions (M2 review) ----------------------------------------

// M2-review HIGH 1: a genuine small entry on an unbounded column must not be
// dropped from the Farkas check as noise.  Columns x0 in [0,1], x1 in
// [0,inf) (coefficients times colScale), x2 free; rows
//   x0 + x1 - x2 = b,   -(1-eps) x1 + x2 = 0.
// Their sum gives x0 + eps x1 = b: feasible (x1 = (b-1)/eps), so the LP
// must never be claimed Infeasible.
void testNoiseColumn() {
  int runs = 0, infeasibleClaims = 0;
  for (double eps : {5e-10, 1e-12}) {
    for (double colScale : {1.0, 1048576.0}) {
      for (int costCase = 0; costCase < 2; ++costCase) {
        for (int seed = 0; seed < 4; ++seed) {
          LpModel md;
          md.num_col = 3;
          md.num_row = 2;
          md.col_cost = {0, costCase ? 1.0 : 0.0, 0};
          md.col_lower = {0, 0, -inf};
          md.col_upper = {1, inf, inf};
          md.row_lower = {1.0001, 0};
          md.row_upper = {1.0001, 0};
          md.a_start = {0, 1, 3, 5};
          md.a_index = {0, 0, 1, 0, 1};
          md.a_value = {1, colScale, -(1 - eps) * colScale, -1, 1};
          DualSimplex ds;
          std::string why;
          check(ds.load(md, &why), "noise-column load " + why);
          ds.tieBreak = seed & 1;
          LpBasis bs;
          if (seed >= 2) {
            bs.valid = true;
            bs.col_status = {LpBasisStatus::kBasic, LpBasisStatus::kLower, LpBasisStatus::kBasic};
            bs.row_status = {LpBasisStatus::kLower, LpBasisStatus::kLower};
          }
          PinRequest req;
          const PinResult r = ds.solveFromBasis(bs, req);
          ++runs;
          if (r.status == PinStatus::kInfeasible) ++infeasibleClaims;
          check(r.status != PinStatus::kInfeasible,
                "noise-column eps=" + fmt(eps) + " scale=" + fmt(colScale) + " cost=" +
                    std::to_string(costCase) + " seed=" + std::to_string(seed) +
                    ": feasible LP claimed Infeasible");
        }
      }
    }
  }
  std::cout << "noise-column: runs=" << runs << " infeasible_claims=" << infeasibleClaims << '\n';
}

// M2-review HIGH 2: primal cleanup after shift removal returns "primal
// infeasibility appeared" (forced by the fault hook) with dual
// infeasibilities left.  The engine must repair them before resuming; it
// may never return Optimal with |d_j| > tolD.
//   min -sum x_k,  x_k <= 10 (one row each),  x_k in [0, 5]
// solved to Optimal (x = 5), then every upper bound released to +inf: the
// release shifts the costs, shift removal leaves d_k = -1 at lower, and the
// primal cleanup needs k pivots.
void testPrimalCleanupFault() {
  for (int k : {1, 2, 3}) {
    for (int after : {-1, 0, 1, 2}) {
      if (after >= k) continue;
      Dense A{k, k, std::vector<double>(size_t(k * k), 0.0)};
      for (int j = 0; j < k; ++j) A.at(j, j) = 1;
      std::vector<double> c(size_t(k), -1.0), cl(size_t(k), 0.0), cu(size_t(k), 5.0);
      std::vector<double> rl(size_t(k), -inf), ru(size_t(k), 10.0);
      LpModel md = toModel(A, c, cl, cu, rl, ru);
      DualSimplex ds;
      check(ds.load(md), "cleanup-fault load");
      PinRequest req;
      LpBasis none;
      PinResult r = ds.solveFromBasis(none, req);
      const std::string tag = "cleanup-fault k=" + std::to_string(k) + " after=" + std::to_string(after);
      check(r.status == PinStatus::kOptimal && std::fabs(r.objective + 5.0 * k) < 1e-9,
            tag + ": cold " + pinStatusName(r.status) + " " + fmt(r.objective));
      PinEdits ed;
      for (int j = 0; j < k; ++j) {
        ed.cols.push_back({j, 0.0, inf});
        md.col_upper[size_t(j)] = inf;
      }
      ds.faultPrimalCleanupAfter = after;
      r = ds.solve(ed, req);
      const int64_t cleanups = ds.counters().primalCleanups;
      check(cleanups > 0, tag + ": primal cleanup not reached");
      check(r.status == PinStatus::kOptimal || r.status == PinStatus::kUnreliable,
            tag + ": status " + pinStatusName(r.status));
      if (r.status == PinStatus::kOptimal) {
        check(std::fabs(r.objective + 10.0 * k) <= 1e-9 * 10 * k,
              tag + ": objective " + fmt(r.objective) + " expected " + fmt(-10.0 * k));
        const Kkt kk = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
        check(kk.ok(1e-7), tag + ": kkt " + kk.str());
      }
    }
  }
}

// M2-review MED 5: the Harris group handed to the wrong-sign cleanup must
// contain the members with r_j < t (they turn wrong-signed by the step),
// not the ones with r_j > t.  Three AtLower candidates, all in the Harris
// group; the largest |ahat| (j=1, r=2e-8) enters with t = 2e-8, j=0
// (r=1e-8) turns wrong-signed, j=2 (r=3e-8) keeps its sign.
void testRatioGroup() {
  const int dim = 3;
  IndexedVector row;
  row.setup(dim, 1.0);
  row.set(0, 1.0);
  row.set(1, 2.0);
  row.set(2, 1.5);
  std::vector<uint8_t> status(size_t(dim), kVarLower);
  std::vector<double> d = {1e-8, 4e-8, 4.5e-8};
  std::vector<double> lower(size_t(dim), 0.0), upper(size_t(dim), 1.0);
  std::vector<double> dualTol(size_t(dim), 1e-7);
  RatioTest rt;
  RatioTest::Input in;
  in.alphaRow = &row;
  in.status = status.data();
  in.d = d.data();
  in.lower = lower.data();
  in.upper = upper.data();
  in.dualTol = dualTol.data();
  in.sign = 1;
  in.slope = 1e-3;  // below every group capacity: no bound flip
  in.primalTol = 1e-7;
  in.harrisFactor = 0.5;
  in.tieBreak = false;
  const RatioTest::Result res = rt.run(in);
  check(res == RatioTest::kEntering && rt.entering() == 1,
        "ratio-group: entering " + std::to_string(rt.entering()));
  check(std::fabs(rt.step() - 2e-8) < 1e-20, "ratio-group: step " + fmt(rt.step()));
  const std::vector<int32_t>& g = rt.group();
  const bool has0 = std::find(g.begin(), g.end(), 0) != g.end();
  const bool has2 = std::find(g.begin(), g.end(), 2) != g.end();
  check(has0, "ratio-group: member with r < t (turns wrong-signed) missing");
  check(!has2, "ratio-group: member with r > t (keeps its sign) listed");
  // After the step the listed member is wrong-signed, the other is not.
  check(d[0] - rt.step() * 1.0 < 0 && d[2] - rt.step() * 1.5 > 0, "ratio-group: sign premise");
}

// ---- random LPs ----------------------------------------------------------------

struct RandomLp {
  LpModel md;
  Dense A;
};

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

bool statesEqual(const DualState& a, const DualState& b) {
  if (a.head != b.head || a.pos != b.pos || a.status != b.status) return false;
  const size_t nm = size_t(a.n + a.m);
  auto eq = [](const DoubleArray& u, const DoubleArray& v, size_t len) {
    return u.size() >= len && v.size() >= len &&
           std::memcmp(u.data(), v.data(), len * sizeof(double)) == 0;
  };
  return eq(a.x, b.x, nm) && eq(a.d, b.d, nm) && eq(a.lower, b.lower, nm) &&
         eq(a.upper, b.upper, nm) && eq(a.cost, b.cost, nm) && eq(a.w, b.w, size_t(a.m)) &&
         a.objective == b.objective && a.shifted == b.shifted;
}

bool agreeWithReference(const PinResult& r, const Reference& ref, double cutoff) {
  // Native gave no answer (e.g. Unknown): our certified claims stand.
  if (ref.status != HighsModelStatus::kOptimal && ref.status != HighsModelStatus::kInfeasible)
    return r.status == PinStatus::kInfeasible || r.status == PinStatus::kOptimal ||
           r.status == PinStatus::kCutoff;
  if (r.status == PinStatus::kOptimal)
    return ref.status == HighsModelStatus::kOptimal &&
           std::fabs(r.objective - ref.objective) <= 1e-7 * std::max(1.0, std::fabs(ref.objective));
  if (r.status == PinStatus::kInfeasible) return ref.status == HighsModelStatus::kInfeasible;
  if (r.status == PinStatus::kCutoff)
    return ref.status == HighsModelStatus::kInfeasible ||
           (ref.status == HighsModelStatus::kOptimal && ref.objective > cutoff - 1e-9);
  return false;
}

void testRandom() {
  std::mt19937 rng(20261018);
  std::uniform_real_distribution<double> U(0, 1);
  int solves = 0, optimal = 0, infeasible = 0, cutoffs = 0, unreliable = 0, restores = 0;
  int unreliableShift = 0;
  for (int trial = 0; trial < 160; ++trial) {
    const int m = 2 + int(U(rng) * 40), n = 2 + int(U(rng) * 60);
    const bool bad = trial % 3 == 2;
    RandomLp R = makeRandom(rng, m, n, 0.05 + U(rng) * 0.3, bad);
    LpModel md = R.md;
    DualSimplex ds;
    std::string why;
    if (!ds.load(md, &why)) {
      check(false, "random load " + why);
      continue;
    }
    PinRequest req;
    LpBasis none;
    PinResult r = ds.solveFromBasis(none, req);
    Reference ref = referenceSolve(md);
    ++solves;
    const std::string tag = "random trial " + std::to_string(trial) + " m=" + std::to_string(m) +
                            " n=" + std::to_string(n);
    if (r.status == PinStatus::kUnreliable) ++unreliable;
    check(agreeWithReference(r, ref, inf),
          tag + " cold: ours " + pinStatusName(r.status) + "/" + pinDeclineName(r.reason) + " " +
              fmt(r.objective) + " native " + std::to_string(int(ref.status)) + " " +
              fmt(ref.objective));
    if (r.status == PinStatus::kOptimal) {
      ++optimal;
      const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
      check(k.ok(1e-6), tag + " cold kkt " + k.str());
    }
    if (r.status != PinStatus::kOptimal) continue;
    // Checkpoint the optimum, then warm edits.
    Checkpoint cp;
    ds.checkpoint(cp);
    const std::vector<double> cl0 = md.col_lower, cu0 = md.col_upper, rl0 = md.row_lower,
                              ru0 = md.row_upper;
    for (int round = 0; round < 6; ++round) {
      PinEdits ed;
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
      PinRequest wreq;
      const bool useCutoff = U(rng) < 0.3;
      Reference wref = referenceSolve(md);
      if (useCutoff && wref.status == HighsModelStatus::kOptimal)
        wreq.cutoff = wref.objective - 0.5 * std::max(1.0, std::fabs(wref.objective)) * U(rng);
      PinResult wr = ds.solve(ed, wreq);
      ++solves;
      if (wr.status == PinStatus::kUnreliable) ++unreliable;
      if (wr.status == PinStatus::kInfeasible) {
        ++infeasible;
        check(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds),
              tag + " warm farkas");
      }
      if (wr.status == PinStatus::kCutoff) {
        ++cutoffs;
        // The exported objective is the verified bound L(y): above the
        // cutoff and not above the LP optimum (MED 6).
        check(wr.objectiveIsBound && wr.objective > wreq.cutoff && wr.objective == wr.dualBound &&
                  (wref.status != HighsModelStatus::kOptimal ||
                   wr.objective <= wref.objective + 1e-7 * (1 + std::fabs(wref.objective))),
              tag + " cutoff bound " + fmt(wr.objective) + " cutoff " + fmt(wreq.cutoff) +
                  " native " + fmt(wref.objective));
      }
      // Unreliable is a sound answer (fallback); only the shift-removal
      // class is expected here (releases to infinite bounds need a primal
      // step, which M2 does not have).  Counted, not failed.
      if (wr.status == PinStatus::kUnreliable) {
        check(wr.reason == PinDecline::kDualInfeasibleAfterShift,
              tag + " unexpected unreliable class " + pinDeclineName(wr.reason));
        ++unreliableShift;
        continue;
      }
      check(agreeWithReference(wr, wref, wreq.cutoff),
            tag + " warm round " + std::to_string(round) + ": ours " + pinStatusName(wr.status) +
                "/" + pinDeclineName(wr.reason) + " " + fmt(wr.objective) + " native " +
                std::to_string(int(wref.status)) + " " + fmt(wref.objective) + " cutoff " +
                fmt(wreq.cutoff));
      if (wr.status == PinStatus::kOptimal) {
        const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
        check(k.ok(1e-6), tag + " warm kkt " + k.str());
      }
    }
    // Restore: vectors equal to the checkpoint, then solve at the original
    // bounds (full diff) reproduces the original optimum.
    check(ds.activate(cp), tag + " activate");
    check(statesEqual(ds.state(), cp.state), tag + " restored state equals checkpoint");
    ++restores;
    PinEdits full;
    full.full = true;
    full.colLower = cl0.data();
    full.colUpper = cu0.data();
    full.rowLower = rl0.data();
    full.rowUpper = ru0.data();
    PinResult rr = ds.solve(full, req);
    check(rr.status == PinStatus::kOptimal && rr.zeroPivot &&
              std::fabs(rr.objective - r.objective) <= 1e-9 * std::max(1.0, std::fabs(r.objective)),
          tag + " restore re-solve " + pinStatusName(rr.status) + " " + fmt(rr.objective) +
              " vs " + fmt(r.objective));
  }
  std::cout << "random: solves=" << solves << " optimal_cold=" << optimal
            << " infeasible=" << infeasible << " cutoff=" << cutoffs
            << " unreliable=" << unreliable << " (shift-removal " << unreliableShift
            << ") restores=" << restores << '\n';
}


// ---- workload replays ----------------------------------------------------------

// Current epoch model (costs/matrix) of a replay; bounds are passed separately.
const LpModel& toModelRef(pinreplay::Replayer& rp, const pinreplay::Workload& w, size_t k) {
  (void)rp;
  // Keyed by path and epoch (a Workload object may be reused at the same
  // address for the next trace).
  static std::string lastPath;
  static int lastModel = -1;
  static LpModel cached;
  if (lastPath != w.path || lastModel != w.modelOf[k]) {
    cached = pinreplay::toLpModel(w.models[size_t(w.modelOf[k])]);
    lastPath = w.path;
    lastModel = w.modelOf[k];
  }
  return cached;
}

struct TraceSpec {
  const char* name;
  int64_t maxRecords;  // 0 = all
};

std::string workloadDir() {
  if (const char* env = std::getenv("HBS_PIN_WORKLOAD_DIR")) return env;
  if (const char* home = std::getenv("HOME"))
    return std::string(home) + "/benchmarks/pin-node-lp-20261018/workloads";
  return "";
}

bool fileExists(const std::string& p) {
  std::FILE* f = std::fopen(p.c_str(), "rb");
  if (!f) return false;
  std::fclose(f);
  return true;
}

void testWorkload(const TraceSpec& spec, int64_t capOverride) {
  const std::string path = workloadDir() + "/" + spec.name + ".pinwl";
  if (!fileExists(path)) {
    std::cout << "workload " << spec.name << ": skipped (no " << path << ")\n";
    return;
  }
  const int64_t cap = capOverride > 0 ? capOverride : spec.maxRecords;
  pinreplay::Workload w;
  pinreplay::loadWorkload(path, cap, w);
  pinreplay::Replayer rp(w);
  rp.exactWeightsOnRestore = std::getenv("HBS_PIN_UNIT_RESTORE") == nullptr;
  rp.engine().debugObjective = std::getenv("HBS_PIN_DEBUG_OBJ") != nullptr;
  const int kktEvery = std::getenv("HBS_PIN_KKT_EVERY") ? std::atoi(std::getenv("HBS_PIN_KKT_EVERY")) : 1;
  int64_t required = 0, agree = 0, prune = 0, disagree = 0, unreliable = 0, flagged = 0;
  int64_t refereed = 0, toleranceLevel = 0, uncertified = 0, kktFail = 0, kktChecked = 0, infeasible = 0, cutoffs = 0;
  int64_t ourIt[4] = {}, natIt[4] = {}, calls[4] = {};
  int64_t paths[pinreplay::kPathCount] = {};
  std::map<std::string, int64_t> unreliableByReason;
  int reported = 0;
  const auto wall0 = std::chrono::steady_clock::now();
  const uint64_t tsc0 = tsc();
  double engineSeconds = 0;
  for (size_t k = 0; k < w.records.size(); ++k) {
    const pinwl::Record& rec = w.records[k];
    const pinreplay::Outcome o = rp.step(k);
    if (o.loadFailed) {
      check(false, std::string(spec.name) + ": model load failed at serial " + std::to_string(rec.serial));
      return;
    }
    const pinlp::PinResult& r = o.result;
    engineSeconds += r.seconds;
    const int kind = rec.kind & 3;
    ++calls[kind];
    ourIt[kind] += r.iterations;
    natIt[kind] += std::max<int64_t>(0, rec.iterations);
    ++paths[o.path];
    if (r.status == PinStatus::kUnreliable) unreliableByReason[pinDeclineName(r.reason)]++;
    if (r.status == PinStatus::kInfeasible) {
      ++infeasible;
      const bool cert = farkasCheck(toModelRef(rp, w, k), rp.colLower(), rp.colUpper(),
                                    rp.rowLower(), rp.rowUpper(), rp.engine());
      if (!cert) {
        ++uncertified;
        if (std::getenv("HBS_PIN_KKT_DEBUG")) {
          LpModel md = toModelRef(rp, w, k);
          md.col_lower = rp.colLower();
          md.col_upper = rp.colUpper();
          md.row_lower = rp.rowLower();
          md.row_upper = rp.rowUpper();
          const Reference ref = referenceSolve(md);
          std::cout << "  uncertified serial " << rec.serial << " native-from-scratch " << int(ref.status)
                    << " dump " << rec.model_status << '\n';
        }
        check(false, std::string(spec.name) + ": uncertified infeasible serial " +
                         std::to_string(rec.serial));
      }
    }
    if (r.status == PinStatus::kCutoff) ++cutoffs;
    if (r.status == PinStatus::kOptimal && kktEvery > 0 && (k % size_t(kktEvery)) == 0) {
      ++kktChecked;
      const Kkt kk = kktCheck(toModelRef(rp, w, k), rp.colLower(), rp.colUpper(), rp.rowLower(),
                              rp.rowUpper(), rp.engine());
      if (!kk.ok(1e-6)) {
        ++kktFail;
        if (std::getenv("HBS_PIN_KKT_DEBUG") && reported < 3) {
          const DualState& st = rp.engine().state();
          const int n = st.n;
          for (int v = 0; v < st.n + st.m; ++v) {
            const double dv = v < n ? rp.engine().colDual(v) : rp.engine().rowDual(v - n);
            const uint8_t ss = st.status[size_t(v)];
            const bool bad = (ss == kVarLower && dv < -1e-6) || (ss == kVarUpper && dv > 1e-6) ||
                             (ss == kVarFree && std::fabs(dv) > 1e-6) || (ss == kVarBasic && std::fabs(dv) > 1e-6);
            if (bad)
              std::cout << "  bad var " << v << (v < n ? " col" : " row") << " status=" << int(ss)
                        << " d=" << dv << " lower=" << st.lower[size_t(v)] << " upper=" << st.upper[size_t(v)]
                        << " x=" << st.x[size_t(v)] << " cost=" << st.cost[size_t(v)] << '\n';
          }
        }
        if (reported++ < 10)
          check(false, std::string(spec.name) + ": KKT serial " + std::to_string(rec.serial) +
                           " path " + pinreplay::pathName(o.path) + " " + kk.str());
      }
    }
    if (rec.captured_disagrees) {
      ++flagged;
      continue;
    }
    bool pe = false;
    const int a = pinreplay::agreement(r, rec.model_status, rec.objective, w.cutoff[k], &pe);
    const bool req = rec.model_status == 7 || rec.model_status == 8 || rec.model_status == 11;
    if (!req) continue;
    ++required;
    if (r.status == PinStatus::kUnreliable || a == pinreplay::kAgreeNotRequired) {
      ++unreliable;
    } else if (a == pinreplay::kAgree) {
      ++agree;
      prune += pe;
    } else {
      // Referee: a from-scratch native solve of the same LP.  The dump's
      // native answer is warm and within native tolerances; when the fresh
      // solve agrees with us, the record counts as refereed agreement.
      {
        LpModel md = toModelRef(rp, w, k);
        md.col_lower = rp.colLower();
        md.col_upper = rp.colUpper();
        md.row_lower = rp.rowLower();
        md.row_upper = rp.rowUpper();
        const Reference ref = referenceSolve(md);
        const int a2 = pinreplay::agreement(r, int(ref.status), ref.objective, w.cutoff[k], nullptr);
        if (a2 == pinreplay::kAgree) {
          ++agree;
          ++refereed;
          continue;
        }
      }
      // Tolerance-level: both optimal, ours KKT-clean (1e-7), objectives
      // within 1e-6 relative (ill-conditioned bases; general30 has a 6e13
      // coefficient range).  Counted separately, not a failure.
      if (r.status == PinStatus::kOptimal && rec.model_status == 7 &&
          std::fabs(r.objective - rec.objective) <= 1e-6 * std::max(1.0, std::fabs(rec.objective))) {
        LpModel md = toModelRef(rp, w, k);
        const Kkt kk = kktCheck(md, rp.colLower(), rp.colUpper(), rp.rowLower(), rp.rowUpper(),
                                rp.engine());
        if (kk.primal <= 1e-7 && kk.dual <= 1e-7) {
          ++toleranceLevel;
          continue;
        }
      }
      ++disagree;
      if (std::getenv("HBS_PIN_KKT_DEBUG") && reported < 30) {
        LpModel md = toModelRef(rp, w, k);
        md.col_lower = rp.colLower();
        md.col_upper = rp.colUpper();
        md.row_lower = rp.rowLower();
        md.row_upper = rp.rowUpper();
        const Reference ref = referenceSolve(md);
        // Independent Lagrangian bound from the exported row duals.
        std::vector<double> y;
        rp.engine().getRowDuals(y);
        double L = md.offset;
        bool fin = true;
        for (int j = 0; j < md.num_col; ++j) {
          double dj = md.col_cost[size_t(j)];
          for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e)
            dj -= y[size_t(md.a_index[size_t(e)])] * md.a_value[size_t(e)];
          if (dj == 0) continue;
          const double b = dj > 0 ? md.col_lower[size_t(j)] : md.col_upper[size_t(j)];
          if (std::isinf(b)) fin = false; else L += dj * b;
        }
        for (int i = 0; i < md.num_row; ++i) {
          const double yi = y[size_t(i)];
          if (yi == 0) continue;
          const double b = yi > 0 ? md.row_lower[size_t(i)] : md.row_upper[size_t(i)];
          if (std::isinf(b)) fin = false; else L += yi * b;
        }
        {
          const DualState& st = rp.engine().state();
          for (int v = 0; v < st.n + st.m; ++v) {
            const uint8_t ss = st.status[size_t(v)];
            const double lo = st.lower[size_t(v)], up = st.upper[size_t(v)], xv = st.x[size_t(v)];
            if (ss != kVarBasic && ss != kVarFree && std::min(std::fabs(xv - lo), std::fabs(xv - up)) > 1e-12)
              std::cout << "  off-bound nonbasic " << v << " status=" << int(ss) << " x=" << xv << " [" << lo << "," << up << "]\n";
            const double sc = rp.engine().data().positionScale(v);
            const double rlo = v < st.n ? rp.colLower()[size_t(v)] : rp.rowLower()[size_t(v - st.n)];
            const double rup = v < st.n ? rp.colUpper()[size_t(v)] : rp.rowUpper()[size_t(v - st.n)];
            if (lo * sc != rlo || up * sc != rup)
              std::cout << "  bound mismatch " << v << " state=[" << lo * sc << "," << up * sc << "] requested=[" << rlo << "," << rup << "] status=" << int(ss) << "\n";
            {
              const double dv = v < st.n ? rp.engine().colDual(v) : rp.engine().rowDual(v - st.n);
              if ((ss == kVarLower && dv < -1e-10) || (ss == kVarUpper && dv > 1e-10))
                std::cout << "  wrong-sign " << v << " status=" << int(ss) << " d=" << dv << " range=" << (up - lo) * sc << " x=" << xv * sc << "\n";
            }
            if (ss == kVarBasic && (xv < lo - 1e-9 || xv > up + 1e-9))
              std::cout << "  infeasible basic " << v << " x=" << xv << " [" << lo << "," << up << "]\n";
          }
        }
        const Kkt kk2 = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, rp.engine());
        std::cout << "  debug: kkt " << kk2.str() << " kktobj=" << fmt(kk2.objective) << " ours=" << fmt(r.objective) << "\n";
        std::cout << "  debug: native-from-scratch status=" << int(ref.status) << " obj=" << fmt(ref.objective)
                  << " L(exported y)=" << fmt(L) << " finite=" << fin << " shifted=" << rp.engine().state().shifted.size() << '\n';
      }
      if (reported++ < 20)
        check(false, std::string(spec.name) + ": disagree serial " + std::to_string(rec.serial) +
                         " kind " + pinwl::kindName(kind) + " path " + pinreplay::pathName(o.path) +
                         " ours " + pinStatusName(r.status) + " " + fmt(r.objective) + " native " +
                         std::to_string(rec.model_status) + " " + fmt(rec.objective) + " cutoff " +
                         fmt(w.cutoff[k]));
    }
  }
  std::cout << "workload " << spec.name << ": records=" << w.records.size()
            << " options=" << w.haveOptions << " required=" << required << " agree=" << agree
            << " (prune-equivalent " << prune << ", refereed " << refereed << ") tolerance_level="
            << toleranceLevel << " disagree=" << disagree
            << " unreliable=" << unreliable << " flagged=" << flagged << " infeasible=" << infeasible
            << " uncertified=" << uncertified << " cutoff=" << cutoffs << " kkt_checked=" << kktChecked
            << " kkt_fail=" << kktFail << '\n';
  std::cout << "  paths:";
  for (int p = 0; p < pinreplay::kPathCount; ++p)
    std::cout << ' ' << pinreplay::pathName(p) << '=' << paths[p];
  std::cout << "  checkpoints saved=" << rp.checkpointsSaved() << " hits=" << rp.checkpointHits()
            << " misses=" << rp.checkpointMisses() << '\n';
  std::cout << "  iterations ours/native:";
  for (int kd = 0; kd < 4; ++kd)
    if (calls[kd])
      std::cout << ' ' << pinwl::kindName(kd) << '=' << ourIt[kd] << '/' << natIt[kd];
  const Counters& c = rp.engine().counters();
  std::cout << "\n  counters: shifts edit=" << c.shiftsEdit << " install=" << c.shiftsInstall
            << " ratio=" << c.shiftsRatio << " removals=" << c.shiftRemovals
            << " cleanupFlips=" << c.cleanupFlips << " primalCleanups=" << c.primalCleanups
            << " primalIters=" << c.primalIterations << " unprovenRows=" << c.unprovenRows
            << " stalls=" << c.stalls << " refactors=" << c.refactors
            << " maxDualDrift=" << c.maxDualDrift << " rejected=" << c.rejectedRows;
  {
    // Cost of the Optimal verification (M2-review MED 4): rdtsc cycles of
    // verifyOptimal, converted with the TSC rate measured over the replay.
    const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
    const double ghz = wall > 0 ? double(tsc() - tsc0) / wall * 1e-9 : 0;
    const double vsec = ghz > 0 ? double(c.cycles[7]) / (ghz * 1e9) : 0;
    std::cout << "\n  verify: n=" << c.verifications << " failures=" << c.verifyFailures
              << " total_ms=" << fmt(vsec * 1e3) << " us_per=" << fmt(c.verifications ? vsec * 1e6 / double(c.verifications) : 0)
              << " engine_solve_ms=" << fmt(engineSeconds * 1e3)
              << " share=" << fmt(engineSeconds > 0 ? vsec / engineSeconds : 0);
  }
  std::cout << "\n  unreliable:";
  for (auto& kv : unreliableByReason) std::cout << ' ' << kv.first << '=' << kv.second;
  std::cout << '\n';
}

void testWorkloads() {
  const TraceSpec specs[] = {
      {"general30-30-10-20-20-2", 0}, {"enigma-0.500000", 0},  {"cap6000-0.900000", 3000},
      {"interKP-300-100-4-1", 0},     {"bmilplib_410_10", 0},  {"xuLarge1000-1", 0},
      {"OR30x250-0.50_1.dat-50", 3000},
  };
  std::set<std::string> only;
  if (const char* env = std::getenv("HBS_PIN_WORKLOADS")) {
    std::stringstream ss(env);
    std::string item;
    while (std::getline(ss, item, ',')) only.insert(item);
  }
  const int64_t cap = std::getenv("HBS_PIN_WORKLOAD_RECORDS")
                          ? std::atoll(std::getenv("HBS_PIN_WORKLOAD_RECORDS"))
                          : 0;
  for (const TraceSpec& s : specs) {
    if (!only.empty() && !only.count(s.name)) continue;
    const auto t0 = std::chrono::steady_clock::now();
    testWorkload(s, cap);
    std::cout << "  seconds=" << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()
              << '\n';
  }
}

}  // namespace

int main(int argc, char** argv) {
  (void)argc;
  (void)argv;
  const char* parts = std::getenv("HBS_PIN_PARTS");
  const std::string sel = parts ? parts : "hand,random,workload";
  if (sel.find("hand") != std::string::npos) {
    testHand();
    testNoiseColumn();
    testPrimalCleanupFault();
    testRatioGroup();
  }
  if (sel.find("random") != std::string::npos) testRandom();
  if (sel.find("workload") != std::string::npos) testWorkloads();
  std::cout << "checks=" << g_checks << " failures=" << g_failures << '\n';
  return g_failures ? 1 : 0;
}
