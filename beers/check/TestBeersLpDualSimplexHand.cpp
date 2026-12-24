// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The hand part of beers-test-lp-dual-simplex: small hand LPs (optimal,
// infeasible with a certified ray, cutoff with a verified bound, boxed flips,
// fixed and free columns, ranged rows, degenerate pairs; KKT check in
// original units) and the engine's seed on an all-ties assignment LP.  Each
// LP has a known status and, unless infeasible, a known optimal objective
// (worked out next to the case): an Optimal answer matches it, a Cutoff
// answer's bound does not exceed it.
#include "BeersLpDualSimplexTestSupport.hpp"

namespace beers_lp_dual_simplex_test {

void runHand(const std::string& name, Dense A, std::vector<double> c, std::vector<double> cl,
             std::vector<double> cu, std::vector<double> rl, std::vector<double> ru,
             Status expect, double knownOptimum, double cutoff = inf) {
  LpModel md = toModel(A, c, cl, cu, rl, ru);
  DualSimplex ds;
  std::string why;
  {
    const bool ok_ = ds.load(md, &why);
    check(ok_, name + ": load " + why);
  }
  Request req;
  req.cutoff = cutoff;
  LpBasis none;
  const Result r = ds.solveFromBasis(none, req);
  check(r.status == expect, name + ": status " + statusName(r.status) + " (" +
                                declineName(r.reason) + ") expected " + statusName(expect));
  if (expect == Status::kOptimal && r.status == Status::kOptimal) {
    check(std::fabs(r.objective - knownOptimum) <= 1e-9 * std::max(1.0, std::fabs(knownOptimum)),
          name + ": objective " + fmt(r.objective) + " known optimum " + fmt(knownOptimum));
    const Kkt k = kktCheck(md, cl, cu, rl, ru, ds);
    check(k.ok(1e-9), name + ": kkt " + k.str());
    check(objectiveIsCx(k, r.objective), name + ": objective " + fmt(r.objective) + " vs c^T x " + fmt(k.objective));
  }
  if (r.status == Status::kInfeasible) {
    std::string why;
    const bool ok_ = farkasForClaim(md, ds, r, &why);
    check(ok_, name + ": farkas certificate " + why);
  }
  if (r.status == Status::kCutoff) {
    check(knownOptimum > cutoff, name + ": cutoff but known optimum " + fmt(knownOptimum));
    check(r.objective > cutoff && r.objective <= knownOptimum + 1e-9 * std::max(1.0, std::fabs(knownOptimum)),
          name + ": cutoff bound " + fmt(r.objective) + " known optimum " + fmt(knownOptimum));
    const double L = lagrangeCheck(md, cl, cu, rl, ru, ds);
    check(L > cutoff && boundWithinLagrange(r.objective, L),
          name + ": cutoff bound " + fmt(r.objective) + " against its independent L(y) " + fmt(L));
  }
}

void testHand() {
  {  // min -x1 - x2, x1 + x2 <= 1, boxed
    Dense A{1, 2, {1, 1}};
    runHand("simple", A, {-1, -1}, {0, 0}, {1, 1}, {-inf}, {1}, Status::kOptimal, -1);
    runHand("simple-cutoff", A, {-1, -1}, {0, 0}, {1, 1}, {-inf}, {1}, Status::kCutoff, -1,
            -1.5);
  }
  {  // infeasible: x1 + x2 >= 3 with x <= 1
    Dense A{1, 2, {1, 1}};
    runHand("infeasible", A, {1, 1}, {0, 0}, {1, 1}, {3}, {inf}, Status::kInfeasible, 0);
  }
  {  // infeasible equality system
    Dense A{2, 2, {1, 1, 1, -1}};
    runHand("infeasible-eq", A, {0, 0}, {0, 0}, {1, 1}, {1.5, 1}, {1.5, 1}, Status::kInfeasible,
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
    runHand("knapsack-bfrt", A, c, cl, cu, {-inf}, {13}, Status::kOptimal, obj);
  }
  {  // free and fixed columns, equality and ranged rows
    // min x0 + 2 x1 - x2 + 0 x3; x0 free, x3 fixed at 2
    // r0: x0 + x1 + x2 = 4 ; r1: 1 <= x0 - x2 + x3 <= 3 ; r2: x1 + x3 >= 2.5
    // Eliminating x0 = 4 - x1 - x2 (x3 = 2): min 4 + x1 - 2 x2 with
    // x1 >= 0.5 and 3 <= x1 + 2 x2 <= 5, so 4 + x1 - 2 x2 >= -1 + 2 x1 >= 0,
    // attained at x1 = 0.5, x2 = 2.25: optimum 0.
    Dense A{3, 4, {1, 1, 1, 0, 1, 0, -1, 1, 0, 1, 0, 1}};
    runHand("free-fixed-ranged", A, {1, 2, -1, 0}, {-inf, 0, 0, 2}, {inf, 10, 3, 2}, {4, 1, 2.5},
            {4, 3, inf}, Status::kOptimal, 0);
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
    // Every pair sums to 1 at cost 1 each: optimum k = 6.
    runHand("degenerate-pairs", A, c, cl, cu, rl, ru, Status::kOptimal, k);
  }
  {  // badly scaled rows/columns (scaling and original-unit tolerances)
    // r1 reads 1 <= 3 x1 + x2 <= 2: x1 <= 2/3 with x2 = 0 (cost 5e3) and
    // x0 = 0 (r0: 2 x1 >= 1 holds), optimum -2 * 2/3 = -4/3.
    Dense A{2, 3, {1e6, 2e6, 0, 0, 3e-5, 1e-5}};
    runHand("badly-scaled", A, {1e-3, -2, 5e3}, {0, 0, 0}, {10, 1e3, 4}, {1e6, 1e-5},
            {inf, 2e-5}, Status::kOptimal, -4.0 / 3.0);
  }
}

// Config::seed: the engine's random choices follow the caller's seed.  An
// all-ties assignment LP (every permutation optimal, costs all 1) solved
// cold by a standalone engine with the entry perturbation: seed 0 twice is
// the same solve bit for bit, every seed reaches the same optimum, and the
// seeds reach more than one vertex.
void testEngineSeed() {
  const int k = 6;
  Dense A{2 * k, k * k, std::vector<double>(size_t(2 * k * k * k), 0.0)};
  for (int i = 0; i < k; ++i)
    for (int j = 0; j < k; ++j) {
      A.at(i, i * k + j) = 1;
      A.at(k + j, i * k + j) = 1;
    }
  LpModel md = toModel(A, std::vector<double>(size_t(k * k), 1.0), std::vector<double>(size_t(k * k), 0.0),
                       std::vector<double>(size_t(k * k), 1.0), std::vector<double>(size_t(2 * k), 1.0),
                       std::vector<double>(size_t(2 * k), 1.0));
  auto solveAt = [&](uint64_t seed, std::vector<double>& x, int64_t& iters) {
    DualSimplex ds;
    ds.config().standalone = true;
    ds.config().entryPerturb = true;
    ds.config().perturbColdSolves = true;
    ds.config().seed = seed;
    check(ds.load(md), "engine-seed load");
    Request req;
    const Result r = ds.solveFromBasis(LpBasis(), req);
    check(r.status == Status::kOptimal && std::fabs(r.objective - k) < 1e-9,
          "engine-seed " + std::to_string(seed) + ": " + statusName(r.status) + " " + fmt(r.objective));
    ds.getColValues(x);
    iters = r.iterations;
  };
  std::vector<double> x0, x0b;
  int64_t i0 = 0, i0b = 0;
  solveAt(0, x0, i0);
  solveAt(0, x0b, i0b);
  check(x0 == x0b && i0 == i0b, "engine-seed: seed 0 not reproducible");
  int distinct = 0;
  for (uint64_t seed = 1; seed <= 8; ++seed) {
    std::vector<double> x;
    int64_t it = 0;
    solveAt(seed, x, it);
    if (x != x0) ++distinct;
  }
  check(distinct > 0, "engine-seed: seeds 1-8 all reach seed 0's vertex");
  std::cout << "engine-seed: seeds 1-8 at another vertex than seed 0: " << distinct << '\n';
}

}  // namespace beers_lp_dual_simplex_test
