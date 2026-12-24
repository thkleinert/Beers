// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The soundness regressions of beers-test-lp-dual-simplex (run with the hand
// part): near-zero unbounded columns (false Infeasible), forced
// primal-cleanup interruption, the Harris group, tolerance edges (1e-8 /
// 1e-6 at coefficient scales 1, 1e6, 1e-6), the Farkas checks and tight
// cutoffs with cost shifts.
#include "BeersLpDualSimplexTestSupport.hpp"

namespace beers_lp_dual_simplex_test {

// A genuine small entry on an unbounded column must not be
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
        for (int start = 0; start < 2; ++start) {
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
          {
            const bool ok_ = ds.load(md, &why);
            check(ok_, "noise-column load " + why);
          }
          LpBasis bs;
          if (start == 1) {
            bs.valid = true;
            bs.col_status = {LpBasisStatus::kBasic, LpBasisStatus::kLower, LpBasisStatus::kBasic};
            bs.row_status = {LpBasisStatus::kLower, LpBasisStatus::kLower};
          }
          Request req;
          const Result r = ds.solveFromBasis(bs, req);
          ++runs;
          if (r.status == Status::kInfeasible) ++infeasibleClaims;
          check(r.status != Status::kInfeasible,
                "noise-column eps=" + fmt(eps) + " scale=" + fmt(colScale) + " cost=" +
                    std::to_string(costCase) + " start=" + std::to_string(start) +
                    ": feasible LP claimed Infeasible");
        }
      }
    }
  }
  std::cout << "noise-column: runs=" << runs << " infeasible_claims=" << infeasibleClaims << '\n';
}

// A pair of unbounded columns whose coefficients cancel up to a relative
// residue of 2e-10 or 1e-11 (decimal data truncated at different digits):
//   a x_1 - b x_2 = 1,   -b x_1 + a x_2 [- s] = -1 - gap,   b = a (1 + rel),
//   x >= 0, s in [0, gap / 2].
// The rows sum to -(b - a) (x_1 + x_2) [- s] = -gap, so the LP is feasible
// in exact arithmetic, with x_1 + x_2 of gap / (a rel) = 3.6e6 to 7e12:
// the residue is data, not rounding.  The ratio test cannot pivot on it
// and the solve may decline, but no rule may call the LP Infeasible: a
// claim that treats such an entry as zero, or boxes its column at some
// magnitude, prunes a feasible node.
void testResiduePairFeasible() {
  int runs = 0, infeasibleClaims = 0;
  for (double gap : {1e-3, 1e-2, 1.0, 100.0}) {
    for (double rel : {2e-10, 1e-11}) {
      for (int start = 0; start < 3; ++start) {
        for (int slack = 0; slack < 2; ++slack) {
          const double a = 1.3969008428125, b = a * (1 + rel);
          LpModel md;
          md.num_col = 2 + slack;
          md.num_row = 2;
          md.col_cost = {0, 0};
          md.col_lower = {0, 0};
          md.col_upper = {inf, inf};
          md.row_lower = {1.0, -1.0 - gap};
          md.row_upper = {1.0, -1.0 - gap};
          md.a_start = {0, 2, 4};
          md.a_index = {0, 1, 0, 1};
          md.a_value = {a, -b, -b, a};
          if (slack) {
            md.col_cost.push_back(0);
            md.col_lower.push_back(0);
            md.col_upper.push_back(0.5 * gap);
            md.a_start.push_back(5);
            md.a_index.push_back(1);
            md.a_value.push_back(-1.0);
          }
          DualSimplex ds;
          std::string why;
          {
            const bool ok_ = ds.load(md, &why);
            check(ok_, "residue-pair load " + why);
          }
          LpBasis bs;
          if (start > 0) {
            bs.valid = true;
            bs.col_status = {start == 1 ? LpBasisStatus::kBasic : LpBasisStatus::kLower, LpBasisStatus::kLower};
            if (slack) bs.col_status.push_back(LpBasisStatus::kLower);
            bs.row_status = {start == 1 ? LpBasisStatus::kLower : LpBasisStatus::kBasic, LpBasisStatus::kBasic};
          }
          const Result r = ds.solveFromBasis(bs, Request());
          ++runs;
          if (r.status == Status::kInfeasible) ++infeasibleClaims;
          check(r.status != Status::kInfeasible,
                "residue-pair gap=" + fmt(gap) + " rel=" + fmt(rel) + " start=" + std::to_string(start) +
                    " slack=" + std::to_string(slack) + ": feasible LP claimed Infeasible");
        }
      }
    }
  }
  std::cout << "residue-pair: runs=" << runs << " infeasible_claims=" << infeasibleClaims << '\n';
}

// A feasible, badly scaled LP whose feasible points all need a column at
// 1e6 or more (zero costs, all rows <=):
//   r0: 2 x0 - 1e13 x1 + x2 <= 0       r3: 3e6 x0 - 3000001 x1 <= 0
//   r1: x2 + 1e7 x3 <= 0               r4: -x0 + x1 - 2 x2 + x3 <= -1
//   r2: -x0 + x1 - 1e7 x3 <= 0         x0, x1, x2 >= 0, x3 free.
// Every feasible basis holds x0 and x1, near-dependent in r2 to r4.  The
// scaling (x1 by 2^-6 for its 1e13, r3 by 2^-26) puts x1's tableau entry
// in r3 at 2.3e-10, below the candidate tolerance, although it is 1.0 in
// the LP's own units, and makes the factor's default absolute pivot
// tolerance declare x1 dependent in every such basis.  The engine
// configured as the solver object's simplex (standalone, recovery chain,
// tolerance claim) must answer Optimal with a point that satisfies every
// row within tolP and the rounding of its terms, never Infeasible (the
// tolerance claim accepted the row's vector: radius 6.4e7 in scaled units
// against 13).
void testScaledNearDependentFeasible() {
  LpModel md;
  md.num_col = 4;
  md.num_row = 5;
  md.col_cost = {0, 0, 0, 0};
  md.col_lower = {0, 0, 0, -inf};
  md.col_upper = {inf, inf, inf, inf};
  md.row_lower = {-inf, -inf, -inf, -inf, -inf};
  md.row_upper = {0, 0, 0, 0, -1};
  md.a_start = {0, 4, 8, 11, 14};
  md.a_index = {0, 2, 3, 4, 0, 2, 3, 4, 0, 1, 4, 1, 2, 4};
  md.a_value = {2, -1, 3e6, -1, -1e13, 1, -3000001, 1, 1, 1, -2, 1e7, -1e7, 1};
  for (int seed = 0; seed < 4; ++seed) {
    const std::string tag = "scaled near-dependent seed=" + std::to_string(seed);
    DualSimplex ds;
    ds.config().certifiedInfeasible = true;
    ds.config().standalone = true;
    ds.config().entryPerturb = true;
    ds.config().perturbColdSolves = true;
    ds.config().recoverDeclines = true;
    ds.config().seed = uint64_t(seed);
    std::string why;
    {
      const bool ok_ = ds.load(md, &why);
      check(ok_, tag + ": load " + why);
    }
    LpBasis none;
    Request req;
    const Result r = ds.solveFromBasis(none, req);
    check(r.status == Status::kOptimal,
          tag + ": status " + statusName(r.status) + " (" + declineName(r.reason) + ")");
    // Answered by the restart through x1's pivot, against the pending
    // tolerance claim: the vertex holds row 3 only up to the rounding of
    // its terms (4.1e-4), so the restart's proof is the point of the solve
    // with tightened rows, feasible at tolP in exact arithmetic.
    const Counters& c = ds.counters();
    check(c.smallPivotStarts == 1 && c.smallPivotAnswered == 1 && c.smallPivotTightened == 1 &&
              c.toleranceClaims == 0 && r.recovery == Recovery::kStandalone,
          tag + ": restarts " + std::to_string(c.smallPivotStarts) + ", answered " +
              std::to_string(c.smallPivotAnswered) + ", tightened " + std::to_string(c.smallPivotTightened));
    if (r.status != Status::kOptimal) continue;
    std::vector<long double> act(size_t(md.num_row), 0.0L), mag(size_t(md.num_row), 0.0L);
    for (int j = 0; j < md.num_col; ++j) {
      const double x = ds.colValue(j);
      check(x >= md.col_lower[size_t(j)] - 1e-7, tag + ": column " + std::to_string(j) + " at " + fmt(x));
      for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e) {
        const long double t = static_cast<long double>(md.a_value[size_t(e)]) * x;
        act[size_t(md.a_index[size_t(e)])] += t;
        mag[size_t(md.a_index[size_t(e)])] += t < 0 ? -t : t;
      }
    }
    for (int i = 0; i < md.num_row; ++i)
      check(act[size_t(i)] - md.row_upper[size_t(i)] <= 1e-7L + 1e-14L * mag[size_t(i)],
            tag + ": row " + std::to_string(i) + " violated by " +
                fmt(double(act[size_t(i)] - md.row_upper[size_t(i)])));
  }
}

// Large costs: the Optimal verification recomputes the reduced costs of
// the basic columns from y and holds them to tolD plus the rounding of that
// sum.  With costs of 1e9 next to dense rows whose entries span seven
// orders of magnitude, the residual of an unrefined y = B^{-T} c_B exceeds
// that on some optimal bases, for every factor of the basis: the
// verification failed, the refactor changed nothing, it failed again and
// the solve ended Unreliable (drift).  At the second failure the duals are
// refined instead (Counters::verifyRefines) and the same verification
// decides.  No solve of the family may decline with drift, some must take
// the refined duals, and every Optimal passes the KKT check in original
// units.
//   blocks x_j in [0, 1], 50 precedence rows x_a - x_b <= 0, 12 dense
//   capacity rows with weights 10^[0, 7], costs +-1e9 * 10^[-7, 0].
void testLargeCostVerification() {
  int solves = 0, optimal = 0, drift = 0, otherDeclines = 0, kktBad = 0;
  int64_t refined = 0;
  for (uint32_t seed = 0; seed < 600; ++seed) {
    std::mt19937 rng(seed);
    auto uni = [&](double a, double b) { return a + (b - a) * (double(rng() >> 5) / 134217728.0); };
    const int n = 40;
    std::vector<std::vector<std::pair<int, double>>> cols{size_t(n)};
    LpModel md;
    md.num_col = n;
    int m = 0;
    for (int k = 0; k < 50; ++k) {
      const int a = int(rng() % uint32_t(n)), b = int(rng() % uint32_t(n));
      if (a == b) continue;
      cols[size_t(a)].push_back({m, 1.0});
      cols[size_t(b)].push_back({m, -1.0});
      md.row_lower.push_back(-inf);
      md.row_upper.push_back(0);
      ++m;
    }
    for (int k = 0; k < 12; ++k) {
      double total = 0;
      for (int j = 0; j < n; ++j) {
        const double w = std::pow(10.0, uni(0, 7));
        cols[size_t(j)].push_back({m, w});
        total += w;
      }
      md.row_lower.push_back(-inf);
      md.row_upper.push_back(uni(0.2, 0.6) * total);
      ++m;
    }
    md.num_row = m;
    md.a_start.push_back(0);
    for (int j = 0; j < n; ++j) {
      const double sgn = uni(0, 1) < 0.2 ? 1.0 : -1.0;
      md.col_cost.push_back(sgn * std::pow(10.0, uni(-7, 0)) * 1e9);
      md.col_lower.push_back(0);
      md.col_upper.push_back(1);
      for (const auto& e : cols[size_t(j)]) {
        md.a_index.push_back(e.first);
        md.a_value.push_back(e.second);
      }
      md.a_start.push_back(LpIndex(md.a_index.size()));
    }
    DualSimplex ds;
    std::string why;
    {
      const bool ok_ = ds.load(md, &why);
      check(ok_, "large-cost load " + why);
    }
    const Result r = ds.solveFromBasis(LpBasis(), Request());
    ++solves;
    refined += ds.counters().verifyRefines;
    if (r.status == Status::kUnreliable) {
      ++(r.reason == Decline::kDrift ? drift : otherDeclines);
      check(r.reason != Decline::kDrift, "large-cost seed=" + std::to_string(seed) + ": declined with drift");
      continue;
    }
    check(r.status == Status::kOptimal, "large-cost seed=" + std::to_string(seed) + ": status " +
                                            std::to_string(int(r.status)) + " of a feasible bounded LP");
    if (r.status != Status::kOptimal) continue;
    ++optimal;
    const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
    if (!k.ok()) ++kktBad;
    check(k.ok(), "large-cost seed=" + std::to_string(seed) + ": KKT " + k.str());
  }
  check(refined > 0, "large-cost: no solve took the refined duals (the family no longer exercises the rule)");
  std::cout << "large-cost: solves=" << solves << " optimal=" << optimal << " refined=" << refined
            << " drift=" << drift << " other_declines=" << otherDeclines << " kkt_bad=" << kktBad << '\n';
}

// Primal cleanup after shift removal returns "primal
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
      ds.testHooks().overrides.dualPhase1 = 0;  // the shift + primal cleanup path under test
      check(ds.load(md), "cleanup-fault load");
      Request req;
      LpBasis none;
      Result r = ds.solveFromBasis(none, req);
      const std::string tag = "cleanup-fault k=" + std::to_string(k) + " after=" + std::to_string(after);
      check(r.status == Status::kOptimal && std::fabs(r.objective + 5.0 * k) < 1e-9,
            tag + ": cold " + statusName(r.status) + " " + fmt(r.objective));
      Edits ed;
      for (int j = 0; j < k; ++j) {
        ed.cols.push_back({j, 0.0, inf});
        md.col_upper[size_t(j)] = inf;
      }
      ds.testHooks().faultPrimalCleanupAfter = after;
      r = ds.solve(ed, req);
      const int64_t cleanups = ds.counters().primalCleanups;
      check(cleanups > 0, tag + ": primal cleanup not reached");
      check(r.status == Status::kOptimal || r.status == Status::kUnreliable,
            tag + ": status " + statusName(r.status));
      if (r.status == Status::kOptimal) {
        check(std::fabs(r.objective + 10.0 * k) <= 1e-9 * 10 * k,
              tag + ": objective " + fmt(r.objective) + " expected " + fmt(-10.0 * k));
        const Kkt kk = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
        check(kk.ok(1e-7), tag + ": kkt " + kk.str());
      }
    }
  }
}

// The same releases under dual phase 1 (artificial bounds,
// auxiliary problem): Optimal without any primal cleanup, KKT-clean.
void testPhase1Release() {
  for (int mode : {1, 2}) {
    for (int k : {1, 2, 3}) {
      Dense A{k, k, std::vector<double>(size_t(k * k), 0.0)};
      for (int j = 0; j < k; ++j) A.at(j, j) = 1;
      std::vector<double> c(size_t(k), -1.0), cl(size_t(k), 0.0), cu(size_t(k), 5.0);
      std::vector<double> rl(size_t(k), -inf), ru(size_t(k), 10.0);
      LpModel md = toModel(A, c, cl, cu, rl, ru);
      DualSimplex ds;
      ds.testHooks().overrides.dualPhase1 = mode;
      check(ds.load(md), "phase1-release load");
      Request req;
      LpBasis none;
      Result r = ds.solveFromBasis(none, req);
      const std::string tag = "phase1-release mode=" + std::to_string(mode) + " k=" + std::to_string(k);
      check(r.status == Status::kOptimal && std::fabs(r.objective + 5.0 * k) < 1e-9,
            tag + ": cold " + statusName(r.status) + " " + fmt(r.objective));
      Edits ed;
      for (int j = 0; j < k; ++j) {
        ed.cols.push_back({j, 0.0, inf});
        md.col_upper[size_t(j)] = inf;
      }
      // A cutoff above the optimum first (Optimal), then one below it
      // (Cutoff, certified with the true bounds).
      Request cq;
      cq.cutoff = -10.0 * k + 1.0;
      r = ds.solve(ed, cq);
      check(r.status == Status::kOptimal && std::fabs(r.objective + 10.0 * k) <= 1e-9 * 10 * k,
            tag + ": released " + statusName(r.status) + " " + fmt(r.objective));
      check(ds.counters().primalCleanups == 0, tag + ": primal cleanup ran");
      check(ds.counters().phase1Runs + ds.counters().artificialSolves > 0, tag + ": phase 1 not used");
      const Kkt kk = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
      check(kk.ok(1e-7), tag + ": kkt " + kk.str());
      // Tighten back and release again with a cutoff above the optimum.
      Edits t, rel;
      for (int j = 0; j < k; ++j) {
        t.cols.push_back({j, 0.0, 5.0});
        rel.cols.push_back({j, 0.0, inf});
      }
      ds.solve(t, req);
      cq.cutoff = -10.0 * k - 1.0;
      r = ds.solve(rel, cq);
      check(r.status == Status::kCutoff && r.objective > cq.cutoff &&
                r.objective <= -10.0 * k + 1e-7 * 10 * k,
            tag + ": cutoff " + statusName(r.status) + " " + fmt(r.objective));
    }
  }
}

// A basis repair is followed by cost shifts, not by phase 1.  The start
// basis holds two parallel columns, so its factorization replaces one of
// them by a logical.  When the removed column is the cheaper one, its
// reduced cost is a large wrong sign on a column without an upper bound,
// which the large-LP rule (phase1LargeRows) would hand to the auxiliary
// phase 1; that phase 1 pivots the removed column back into the singular
// basis.  Both cost orders reach the optimum without a phase-1 run, and at
// least one of them shifts a wrong sign of the repair.
//   min c0 x0 + c1 x1; r0: x0 + x1 <= 4; r1: x0 + x1 + x2 <= 5;
//   x >= 0, x2 <= 10, with x0 and x1 basic.
void testBasisRepairShifts() {
  Dense A{2, 3, std::vector<double>(6, 0.0)};
  A.at(0, 0) = 1;
  A.at(0, 1) = 1;
  A.at(1, 0) = 1;
  A.at(1, 1) = 1;
  A.at(1, 2) = 1;
  int64_t repairShifts = 0;
  for (int order = 0; order < 2; ++order) {
    const std::vector<double> c = order == 0 ? std::vector<double>{-1, -2, 0} : std::vector<double>{-2, -1, 0};
    LpModel md = toModel(A, c, {0, 0, 0}, {inf, inf, 10}, {-inf, -inf}, {4, 5});
    DualSimplex ds;
    ds.testHooks().overrides.phase1LargeRows = 1;  // every LP takes the large-LP phase-1 rule
    check(ds.load(md), "basis-repair load");
    LpBasis bs;
    bs.valid = true;
    bs.col_status = {LpBasisStatus::kBasic, LpBasisStatus::kBasic, LpBasisStatus::kLower};
    bs.row_status = {LpBasisStatus::kUpper, LpBasisStatus::kUpper};
    Request req;
    const Result r = ds.solveFromBasis(bs, req);
    const std::string tag = "basis-repair order=" + std::to_string(order);
    check(r.status == Status::kOptimal && std::fabs(r.objective + 8.0) < 1e-9,
          tag + ": " + statusName(r.status) + " " + fmt(r.objective));
    check(ds.counters().phase1Runs == 0 && ds.counters().artificialSolves == 0,
          tag + ": phase 1 runs " + std::to_string(ds.counters().phase1Runs) + ", boxed " +
              std::to_string(ds.counters().artificialSolves));
    const Kkt kk = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
    check(kk.ok(1e-7), tag + ": kkt " + kk.str());
    repairShifts += ds.counters().repairShifts;
  }
  check(repairShifts > 0, "basis-repair: no wrong sign of the repair was shifted");
}

// The basis repair's shift rule covers the dual repair that follows the
// repair in the same solve only.  A primal cold start from the singular
// basis of testBasisRepairShifts repairs it and reaches the optimum by
// primal pivots, without a dual repair after the factorization.  The next
// warm solve edits the cost of x0 (no upper bound) to a large wrong sign:
// under the large-LP rule (phase1LargeRows) that wrong sign starts phase 1;
// it is not shifted as a wrong sign of the repair.
void testBasisRepairFlagPerSolve() {
  Dense A{2, 3, std::vector<double>(6, 0.0)};
  A.at(0, 0) = 1;
  A.at(0, 1) = 1;
  A.at(1, 0) = 1;
  A.at(1, 1) = 1;
  A.at(1, 2) = 1;
  LpModel md = toModel(A, {-1, -2, 0}, {0, 0, 0}, {inf, inf, 10}, {-inf, -inf}, {4, 5});
  DualSimplex ds;
  ds.testHooks().overrides.phase1LargeRows = 1;
  check(ds.load(md), "repair-per-solve load");
  LpBasis bs;
  bs.valid = true;
  bs.col_status = {LpBasisStatus::kBasic, LpBasisStatus::kBasic, LpBasisStatus::kLower};
  bs.row_status = {LpBasisStatus::kUpper, LpBasisStatus::kUpper};
  Request primal;
  primal.method = Method::kPrimal;
  Result r = ds.solveFromBasis(bs, primal);
  check(r.status == Status::kOptimal && std::fabs(r.objective + 8.0) < 1e-9,
        std::string("repair-per-solve primal start: ") + statusName(r.status) + " " + fmt(r.objective));
  const int64_t shifts0 = ds.counters().repairShifts;
  const int64_t triggers0 = ds.counters().phase1Triggers;
  Edits ed;
  ed.costs.push_back({0, -100.0});
  md.col_cost[0] = -100.0;
  Request dual;
  dual.method = Method::kDual;
  r = ds.solve(ed, dual);
  check(r.status == Status::kOptimal && std::fabs(r.objective + 400.0) < 1e-7,
        std::string("repair-per-solve warm: ") + statusName(r.status) + " " + fmt(r.objective));
  check(ds.counters().repairShifts == shifts0,
        "repair-per-solve: a wrong sign of the next solve was shifted as one of the repair");
  check(ds.counters().phase1Triggers > triggers0, "repair-per-solve: the wrong sign did not start phase 1");
  const Kkt kk = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
  check(kk.ok(1e-7), "repair-per-solve: kkt " + kk.str());
}

// Request::perturbColdEntry: a solve that enters from a basis
// (solveFromBasis) takes the entry perturbation only when the request asks
// for it (or Config::perturbColdSolves is set); both reach the optimum.
//   min x2; r0: x0 + x1 = 1; r1: x0 + x2 >= 2; x0, x1, x2 in [0, 10],
// started with x1 and r1 basic: r1 is primal infeasible at entry and x0, x1
// are zero-cost structurals.
void testPerturbColdEntry() {
  Dense A{2, 3, std::vector<double>(6, 0.0)};
  A.at(0, 0) = 1;
  A.at(0, 1) = 1;
  A.at(1, 0) = 1;
  A.at(1, 2) = 1;
  LpModel md = toModel(A, {0, 0, 1}, {0, 0, 0}, {10, 10, 10}, {1, 2}, {1, inf});
  for (int asked = 0; asked < 2; ++asked) {
    DualSimplex ds;
    ds.config().entryPerturb = true;
    ds.config().perturbColdSolves = false;
    check(ds.load(md), "perturb-cold load");
    LpBasis bs;
    bs.valid = true;
    bs.col_status = {LpBasisStatus::kLower, LpBasisStatus::kBasic, LpBasisStatus::kLower};
    bs.row_status = {LpBasisStatus::kLower, LpBasisStatus::kBasic};
    Request req;
    req.perturbColdEntry = asked != 0;
    const Result r = ds.solveFromBasis(bs, req);
    const std::string tag = std::string("perturb-cold ") + (asked ? "asked" : "default");
    check(r.status == Status::kOptimal && std::fabs(r.objective - 1.0) < 1e-9,
          tag + ": " + statusName(r.status) + " " + fmt(r.objective));
    check(ds.counters().entryPerturbations == asked,
          tag + ": entry perturbations " + std::to_string(ds.counters().entryPerturbations));
    const Kkt kk = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
    check(kk.ok(1e-7), tag + ": kkt " + kk.str());
  }
}

// perturbCosted: the entry perturbation of a standalone engine on a
// workspace engine, for an LP whose structurals all carry a cost.  The
// workspace perturbation leaves costed columns alone; with the flag they are
// shifted, also above perturbMaxRows (where single-entry columns stay
// exempt).  Both reach the optimum.
//   min x0 + x1 + x2; r0: x0 + x1 = 1; r1: x0 + x2 >= 2; x in [0, 10].
void testPerturbCosted() {
  Dense A{2, 3, std::vector<double>(6, 0.0)};
  A.at(0, 0) = 1;
  A.at(0, 1) = 1;
  A.at(1, 0) = 1;
  A.at(1, 2) = 1;
  LpModel md = toModel(A, {1, 1, 1}, {0, 0, 0}, {10, 10, 10}, {1, 2}, {1, inf});
  for (int variant = 0; variant < 3; ++variant) {
    DualSimplex ds;
    ds.config().entryPerturb = true;
    ds.config().perturbCosted = variant != 0;
    if (variant == 2) ds.config().perturbMaxRows = 1;  // a "large" LP
    check(ds.load(md), "perturb-costed load");
    Request req;
    req.perturbColdEntry = true;
    const Result r = ds.solveFromBasis(LpBasis(), req);
    const std::string tag = "perturb-costed " + std::to_string(variant);
    check(r.status == Status::kOptimal && std::fabs(r.objective - 2.0) < 1e-9,
          tag + ": " + statusName(r.status) + " " + fmt(r.objective));
    const int64_t shifts = ds.counters().entryShifts;
    check(variant == 0 ? shifts == 0 : shifts >= 1, tag + ": entry shifts " + std::to_string(shifts));
    const Kkt kk = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
    check(kk.ok(1e-7), tag + ": kkt " + kk.str());
  }
}

// refinePrimal: one refinement step of the basic values does not raise the
// row residual |A x - r| (compensated, original units) of an optimum, keeps
// it optimal, and counts when it moves x_B.  The LP: equality rows of
// magnitude ~1e10 (one column with coefficients ~1e8 per row), the kind of
// row on which an unrefined residual exceeds an absolute 1e-6.
void testRefinePrimal() {
  const int m = 12, n = 30;
  Dense A{m, n, std::vector<double>(size_t(m * n), 0.0)};
  uint64_t h = 0x243F6A8885A308D3ull;
  auto rnd = [&]() {
    h ^= h << 13;
    h ^= h >> 7;
    h ^= h << 17;
    return double(h >> 11) * (1.0 / 9007199254740992.0);
  };
  std::vector<double> xs(n, 0.0);
  for (int j = 0; j < n; ++j) xs[size_t(j)] = 10 * rnd();
  for (int i = 0; i < m; ++i)
    for (int j = 0; j < n; ++j)
      if (j == i || rnd() < 0.3) A.at(i, j) = j == i ? 1e8 * (1 + rnd()) : 1 + 1e4 * rnd();
  std::vector<double> rhs(size_t(m), 0.0);
  for (int i = 0; i < m; ++i)
    for (int j = 0; j < n; ++j) rhs[size_t(i)] += A.at(i, j) * xs[size_t(j)];
  std::vector<double> c(n, 0.0);
  for (int j = 0; j < n; ++j) c[size_t(j)] = 1 + rnd();
  LpModel md = toModel(A, c, std::vector<double>(size_t(n), 0.0), std::vector<double>(size_t(n), 100.0), rhs, rhs);
  auto residual = [&](DualSimplex& ds) {
    std::vector<double> x, r;
    ds.getColValues(x);
    ds.getRowValues(r);
    double worst = 0;
    for (int i = 0; i < m; ++i) {
      long double a = 0;
      for (int j = 0; j < n; ++j) a += static_cast<long double>(A.at(i, j)) * x[size_t(j)];
      worst = std::max(worst, std::fabs(double(a - static_cast<long double>(rhs[size_t(i)]))));
    }
    return worst;
  };
  DualSimplex ds;
  check(ds.load(md), "refine-primal load");
  const Result r = ds.solveFromBasis(LpBasis(), Request());
  check(r.status == Status::kOptimal, "refine-primal: " + std::string(statusName(r.status)));
  const double before = residual(ds);
  const bool moved = ds.refinePrimal();
  const double after = residual(ds);
  check(after <= before, "refine-primal: residual " + fmt(before) + " -> " + fmt(after));
  check(ds.counters().primalRefines == (moved ? 1 : 0), "refine-primal: counted");
  const Kkt kk = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
  check(kk.ok(1e-7), "refine-primal: kkt " + kk.str());
  // The state stays a warm start: a re-solve without edits is optimal at
  // once, with the same objective.
  const Result w = ds.solve(Edits(), Request());
  check(w.status == Status::kOptimal && w.iterations == 0 &&
            std::fabs(w.objective - r.objective) <= 1e-9 * std::max(1.0, std::fabs(r.objective)),
        "refine-primal: warm re-solve " + std::string(statusName(w.status)) + " it " + std::to_string(w.iterations));
  std::printf("refine-primal: residual %.3g -> %.3g (moved %d)\n", before, after, int(moved));
}

// Free-column rule (perturbFreeAbort 0, 5): with the rule (one free column
// of three counts here) the LP runs without entry perturbation from the
// load on (the HiGHS simplex's found-free -> phase-1-unbounded ->
// cleanup outcome); without it the solve is perturbed and the wrong sign
// the perturbation of the basic column x1 creates is repaired by a cost
// shift.  Both reach the optimum.
//   min x2; r0: x0 + x1 = 1; r1: x0 + x2 >= 2; x0 free, x1, x2 in [0, 10].
void testPerturbFreeAbort() {
  Dense A{2, 3, std::vector<double>(6, 0.0)};
  A.at(0, 0) = 1;
  A.at(0, 1) = 1;
  A.at(1, 0) = 1;
  A.at(1, 2) = 1;
  LpModel md = toModel(A, {0, 0, 1}, {-inf, 0, 0}, {inf, 10, 10}, {1, 2}, {1, inf});
  for (int mode : {0, 5}) {
    DualSimplex ds;
    ds.config().perturbFreeAbort = mode;
    ds.testHooks().overrides.perturbFreeMin = 1;
    ds.testHooks().overrides.perturbFreeShare = 0.1;
    ds.config().perturbColdSolves = true;  // perturb this (cold) entry
    ds.config().entryPerturb = true;
    check(ds.load(md), "perturb-free load");
    LpBasis bs;
    bs.valid = true;
    bs.col_status = {LpBasisStatus::kZero, LpBasisStatus::kBasic, LpBasisStatus::kLower};
    bs.row_status = {LpBasisStatus::kLower, LpBasisStatus::kBasic};
    Request req;
    const Result r = ds.solveFromBasis(bs, req);
    const std::string tag = "perturb-free mode=" + std::to_string(mode);
    check(r.status == Status::kOptimal && std::fabs(r.objective - 1.0) < 1e-9,
          tag + ": " + statusName(r.status) + " " + fmt(r.objective));
    const Counters& c = ds.counters();
    if (mode == 0)
      check(c.perturbFreeSkips == 0 && c.entryPerturbations == 1 && c.perturbRepairShifts >= 1,
            tag + ": control not perturbed and repaired (skips " + std::to_string(c.perturbFreeSkips) +
                ", repair shifts " + std::to_string(c.perturbRepairShifts) + ")");
    else
      check(c.perturbFreeSkips == 1 && c.entryPerturbations == 0,
            tag + ": structural rule did not fire (skips " + std::to_string(c.perturbFreeSkips) + ")");
    const Kkt kk = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
    check(kk.ok(1e-7), tag + ": kkt " + kk.str());
    std::cout << tag << ": skips=" << c.perturbFreeSkips << " perturbations=" << c.entryPerturbations
              << " repair_shifts=" << c.perturbRepairShifts << " iterations=" << r.iterations << '\n';
  }
}

// The Harris group handed to the wrong-sign cleanup must
// contain the members with r_j < t (they turn wrong-signed by the step),
// not the ones with r_j > t.  Three AtLower candidates, all in the Harris
// group; the largest |ahat| (j=1, r=2e-8) enters with t = 2e-8, j=0
// (r=1e-8) turns wrong-signed, j=2 (r=3e-8) keeps its sign.
// j=1 is the only candidate within 10% of the largest |ahat|, so the
// seeded tie-break picks it for every seed.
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

// A free nonbasic column with a noise reduced cost and a pivot entry
// between the candidate and the pivot tolerance (1e-9 < |ahat| < 1e-7)
// pins the Harris bound just below zero: its group holds that column
// alone, which cannot pivot.  Without passSmall the row is rejected; with
// it the column is passed (listed in passed()) and the next group, an
// acceptable pivot, enters.  A row whose candidates are all small stays
// rejected either way.
void testRatioPassSmall() {
  const int dim = 3;
  IndexedVector row;
  row.setup(dim, 1.0);
  row.set(0, -9e-9);
  row.set(1, 1.0);
  row.set(2, 0.5);
  std::vector<uint8_t> status = {kVarFree, kVarLower, kVarLower};
  std::vector<double> d = {5e-23, 0.0, 1e-6};
  const std::vector<double> lower = {-inf, 0.0, 0.0}, upper = {inf, inf, inf};
  const std::vector<double> dualTol(size_t(dim), 1e-7);
  RatioTest rt;
  RatioTest::Input in;
  in.alphaRow = &row;
  in.status = status.data();
  in.d = d.data();
  in.lower = lower.data();
  in.upper = upper.data();
  in.dualTol = dualTol.data();
  in.sign = 1;
  in.slope = 1.0;
  in.primalTol = 1e-7;
  in.harrisFactor = 0.5;
  check(rt.run(in) == RatioTest::kRejected, "ratio-pass-small: rejected without passSmall");
  check(rt.passed().empty(), "ratio-pass-small: passed listed without passSmall");
  in.passSmall = true;
  const RatioTest::Result res = rt.run(in);
  check(res == RatioTest::kEntering && rt.entering() == 1,
        "ratio-pass-small: entering " + std::to_string(rt.entering()));
  check(rt.passed().size() == 1 && rt.passed()[0] == 0, "ratio-pass-small: the free column is not the passed one");
  check(rt.flips().empty(), "ratio-pass-small: a passed candidate was flipped");
  // Only small candidates: no acceptable pivot anywhere.
  IndexedVector small;
  small.setup(dim, 1.0);
  small.set(0, -9e-9);
  small.set(1, 5e-8);
  in.alphaRow = &small;
  check(rt.run(in) == RatioTest::kRejected, "ratio-pass-small: all-small row not rejected");
  check(rt.passed().empty(), "ratio-pass-small: passed listed on a rejected row");
}

// Long pivotal rows: n AtLower candidates with alpha 1, range 1 and the
// distinct ratios r_j = d_j, under a Harris slack far below their spacing,
// so every group holds one candidate.
//  - Slope k + 1/2 (k = 1000 > 64 groups): the passes flip the k smallest
//    in ratio order and the (k+1)-th enters at its ratio, passes k + 1.
//  - Slope above the row's capacity n: every candidate flips, no entering
//    candidate (the dual ray of the row).
//  - Ratios packed below a large Harris slack (r_j = j 1e-12, tolH 5e-7):
//    the window of the smallest ratios cannot decide the first pass (its
//    least relaxed ratio exceeds its last ratio) and grows to the whole
//    row; the group is the whole row, and the one candidate with alpha 2
//    (j = 3000) enters at r = 3e-9 with the 3000 smaller ratios listed.
//  - A row of 200000 candidates that all flip takes well under a second
//    (the passes do not rescan the row).
void testRatioLongRow() {
  auto setupRow = [](int n, IndexedVector& row, std::vector<uint8_t>& status, std::vector<double>& lower,
                     std::vector<double>& upper, std::vector<double>& dualTol) {
    row.setup(n, 1.0);
    for (int j = 0; j < n; ++j) row.set(j, 1.0);
    status.assign(size_t(n), kVarLower);
    lower.assign(size_t(n), 0.0);
    upper.assign(size_t(n), 1.0);
    dualTol.assign(size_t(n), 1e-12);
  };
  auto input = [](const IndexedVector& row, const std::vector<uint8_t>& status, const std::vector<double>& d,
                  const std::vector<double>& lower, const std::vector<double>& upper,
                  const std::vector<double>& dualTol, double slope) {
    RatioTest::Input in;
    in.alphaRow = &row;
    in.status = status.data();
    in.d = d.data();
    in.lower = lower.data();
    in.upper = upper.data();
    in.dualTol = dualTol.data();
    in.sign = 1;
    in.slope = slope;
    in.primalTol = 1e-9;
    in.harrisFactor = 0.5;
    return in;
  };
  {
    const int n = 5000, k = 1000;
    IndexedVector row;
    std::vector<uint8_t> status;
    std::vector<double> lower, upper, dualTol, d(static_cast<size_t>(n));
    setupRow(n, row, status, lower, upper, dualTol);
    for (int j = 0; j < n; ++j) d[size_t(j)] = (j + 1) * 1e-3;
    RatioTest rt;
    const RatioTest::Result res = rt.run(input(row, status, d, lower, upper, dualTol, k + 0.5));
    check(res == RatioTest::kEntering && rt.entering() == k,
          "ratio-long-row: entering " + std::to_string(rt.entering()));
    check(rt.step() == d[size_t(k)], "ratio-long-row: step " + fmt(rt.step()));
    bool inOrder = int(rt.flips().size()) == k;
    for (int j = 0; inOrder && j < k; ++j) inOrder = rt.flips()[size_t(j)] == j;
    check(inOrder, "ratio-long-row: flips " + std::to_string(rt.flips().size()) + " not the k smallest in order");
    check(rt.passes() == k + 1 && rt.group().empty(), "ratio-long-row: passes " + std::to_string(rt.passes()));
    const RatioTest::Result all = rt.run(input(row, status, d, lower, upper, dualTol, n + 0.5));
    check(all == RatioTest::kNoCandidate && int(rt.flips().size()) == n,
          "ratio-long-row: slope above the capacity: result " + std::to_string(int(all)) + " flips " +
              std::to_string(rt.flips().size()));
  }
  {
    const int n = 5000, big = 3000;
    IndexedVector row;
    std::vector<uint8_t> status;
    std::vector<double> lower, upper, dualTol, d(static_cast<size_t>(n));
    setupRow(n, row, status, lower, upper, dualTol);
    dualTol.assign(size_t(n), 1e-6);
    for (int j = 0; j < n; ++j) d[size_t(j)] = j * 1e-12;
    row.set(big, 2.0);
    d[size_t(big)] = 2.0 * (big * 1e-12);
    RatioTest rt;
    const RatioTest::Result res = rt.run(input(row, status, d, lower, upper, dualTol, 0.5));
    check(res == RatioTest::kEntering && rt.entering() == big,
          "ratio-long-row harris: entering " + std::to_string(rt.entering()));
    check(rt.step() == d[size_t(big)] / 2.0 && rt.flips().empty() && rt.passes() == 1,
          "ratio-long-row harris: step " + fmt(rt.step()) + " flips " + std::to_string(rt.flips().size()));
    bool listed = int(rt.group().size()) == big;
    for (int j = 0; listed && j < big; ++j) listed = rt.group()[size_t(j)] == j;
    check(listed, "ratio-long-row harris: group " + std::to_string(rt.group().size()) + " not the smaller ratios");
  }
  {
    const int n = 200000;
    IndexedVector row;
    std::vector<uint8_t> status;
    std::vector<double> lower, upper, dualTol, d(static_cast<size_t>(n));
    setupRow(n, row, status, lower, upper, dualTol);
    for (int j = 0; j < n; ++j) d[size_t(n - 1 - j)] = (j + 1) * 1e-3;  // ratios descending along the row
    RatioTest rt;
    const auto t0 = std::chrono::steady_clock::now();
    const RatioTest::Result res = rt.run(input(row, status, d, lower, upper, dualTol, n + 0.5));
    const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    check(res == RatioTest::kNoCandidate && int(rt.flips().size()) == n && rt.flips()[0] == n - 1,
          "ratio-long-row 200k: result " + std::to_string(int(res)) + " flips " + std::to_string(rt.flips().size()));
    check(wall < 1.0, "ratio-long-row 200k: " + fmt(wall) + " s for one ratio test");
    std::cout << "ratio-long-row: 200000 flips in " << wall << " s\n";
  }
}

// The Lagrangian bound and the full verification pass, called directly
// (test hooks) on min -x0 - 2 x1 + 5, x0 + x1 <= 1, x in [0, 4].
//  - Stopped by the iteration cap before the first iteration, the basis is
//    the slack basis: y = 0, d~ = c, so L(0) = 5 - 4 - 8 = -7 (each column
//    at the bound its negative cost selects).  The point is not optimal
//    (at those bounds the row is at 8 > 1; elsewhere the reduced costs are
//    wrong-signed), so the verification fails.
//  - At the optimum (x = (0, 1), y = -2, d~ = (1, 0)) L(y) = 5 - 2 = 3, the
//    objective, and the verification passes and leaves objective() at 3.
// The bound is that of the LP with every bound relaxed by tolP, minus its
// rounding: at most the exact value, within 1e-6 of it here.
void testBoundAndVerifyKernels() {
  Dense A{1, 2, {1, 1}};
  const LpModel md = toModel(A, {-1, -2}, {0, 0}, {4, 4}, {-inf}, {1}, 5);
  DualSimplex ds;
  ds.load(md);
  ds.testHooks().iterationCap = 0;
  const Result r0 = ds.solveFromBasis(LpBasis(), Request());
  check(r0.status == Status::kIterationLimit && r0.iterations == 0 && ds.hasState(),
        "kernels: capped at the slack basis (" + std::string(statusName(r0.status)) + ", " +
            std::to_string((long long)r0.iterations) + " iterations)");
  double b0 = -inf;
  check(ds.testHooks().lagrangianBound(b0), "kernels: no slack-basis bound");
  check(b0 <= -7 && b0 >= -7 - 1e-6, "kernels: slack-basis bound " + fmt(b0) + ", expected -7");
  check(!ds.testHooks().verifyFullPass(), "kernels: the slack basis verified as optimal");
  ds.testHooks().iterationCap = -1;
  const Result r1 = ds.solve(Edits(), Request());
  check(r1.status == Status::kOptimal && std::fabs(r1.objective - 3) <= 1e-9,
        "kernels: optimum " + std::string(statusName(r1.status)) + " " + fmt(r1.objective));
  double b1 = -inf;
  check(ds.testHooks().lagrangianBound(b1), "kernels: no bound at the optimum");
  check(b1 <= 3 && b1 >= 3 - 1e-6, "kernels: bound at the optimum " + fmt(b1) + ", expected 3");
  check(ds.testHooks().verifyFullPass(), "kernels: the optimum failed its verification");
  check(std::fabs(ds.objective() - 3) <= 1e-12, "kernels: verified objective " + fmt(ds.objective()));
}

// The Farkas test and its check, called directly (test hooks) on the slack
// basis of min x0 + x1, x0 + x1 >= 2 + g, x0 - x1 <= 10, x0, x1 in [0, 1]
// (stopped by the iteration cap before the first iteration: both logicals
// basic, the columns at their lower bounds, the first row's logical below
// its lower bound).  The multipliers ybar = (1, 0) (original units) give
// the bound M = -(2 + g) + 1 + 1 = -g on the violation; certified
// (kProven) when it holds with every bound relaxed by tolP, i.e. -g + tolP
// (|z_x0| + |z_x1| + |z_logical|) = -g + 3 tolP < 0.
//  - g = 1: the test of position 0 below its lower bound, and the check of
//    (1, 0), are proven, and the exported ray has the first row alone; the
//    check of (2, 0) (a positive multiple) is proven as well, the second
//    row's entry of (1, 3) is dropped (its logical is basic) and the rest
//    proven;
//  - the wrong direction: the test above the upper bound, and the check of
//    (-1, 0), lean on the first row's infinite upper side: kVoid, no ray;
//  - with x0, x1 in [0, 3] the same vector bounds nothing (M = -3 + 6 > 0):
//    kMargin, no ray;
//  - the tolerance edge: g = 2 tolP gives kMargin (the relaxed bounds
//    reach the row), g = 6 tolP kProven, for the test and the check alike;
//  - rows of different scales, where only the right ratio of the two
//    multipliers is a certificate: 1e3 x0 + 1e3 x1 >= 3e3, x1 <= 0.5 (a
//    row), x0 in [0, 2], x1 in [-1e4, 1e4], from the basis {x1, the first
//    row's logical} with x0 and the second row's logical at their upper
//    bounds.  ybar = (1e-3, -1) cancels on x1 and bounds the violation by
//    2 - 3 + 0.5 < 0: proven with the first row's logical leaving, and the
//    exported ray is -ybar; (1e-3, -1e-3) leaves x1 the entry 0.999 times
//    its bound 1e4: a margin.  The hook scales ybar per row (the engine
//    scales the two rows differently, by powers of two), so a wrong scaling
//    leaves x1 an entry of at least half that size: no proof.
void testFarkasHooks() {
  using Farkas = DualSimplex::TestHooks::Farkas;
  const double tolP = Tolerances().primal;
  struct Prepared {
    DualSimplex ds;
    explicit Prepared(double g, double cu) {
      Dense A{2, 2, {1, 1, 1, -1}};
      const LpModel md = toModel(A, {1, 1}, {0, 0}, {cu, cu}, {2 + g, -inf}, {inf, 10});
      ds.load(md);
      ds.testHooks().iterationCap = 0;
      const Result r = ds.solveFromBasis(LpBasis(), Request());
      check(r.status == Status::kIterationLimit && r.iterations == 0 && ds.hasState(),
            "farkas-hooks: capped at the slack basis (" + std::string(statusName(r.status)) + ")");
    }
  };
  auto rayRows = [](DualSimplex& ds) {
    LpSparseVector ray;
    std::vector<int> rows;
    if (!ds.farkasRay(ray)) return rows;
    for (int a = 0; a < ray.count; ++a)
      if (ray.array[size_t(ray.index[size_t(a)])] != 0) rows.push_back(ray.index[size_t(a)]);
    return rows;
  };
  {
    Prepared p(1.0, 1.0);
    check(p.ds.testHooks().farkasTest(0, -1.0) == Farkas::kProven, "farkas-hooks: true ray not proven by the test");
    check(rayRows(p.ds) == std::vector<int>{0}, "farkas-hooks: the test's ray is not the first row alone");
    check(p.ds.testHooks().farkasCheck(0, -1.0, {1, 0}) == Farkas::kProven, "farkas-hooks: (1, 0) not proven");
    check(rayRows(p.ds) == std::vector<int>{0}, "farkas-hooks: the check's ray is not the first row alone");
    check(p.ds.testHooks().farkasCheck(0, -1.0, {2, 0}) == Farkas::kProven, "farkas-hooks: (2, 0) not proven");
    check(p.ds.testHooks().farkasCheck(0, -1.0, {1, 3}) == Farkas::kProven &&
              rayRows(p.ds) == std::vector<int>{0},
          "farkas-hooks: the basic logical's entry of (1, 3) not dropped");
    check(p.ds.testHooks().farkasTest(0, 1.0) == Farkas::kVoid && rayRows(p.ds).empty(),
          "farkas-hooks: the wrong direction is not void");
    check(p.ds.testHooks().farkasCheck(0, 1.0, {-1, 0}) == Farkas::kVoid && rayRows(p.ds).empty(),
          "farkas-hooks: (-1, 0) is not void");
  }
  {
    Prepared p(1.0, 3.0);
    check(p.ds.testHooks().farkasTest(0, -1.0) == Farkas::kMargin && rayRows(p.ds).empty(),
          "farkas-hooks: a feasible LP's test is not a margin");
    check(p.ds.testHooks().farkasCheck(0, -1.0, {1, 0}) == Farkas::kMargin && rayRows(p.ds).empty(),
          "farkas-hooks: a feasible LP's check is not a margin");
  }
  {
    Dense A{2, 2, {1e3, 1e3, 0, 1}};
    const LpModel md = toModel(A, {1, 1}, {0, -1e4}, {2, 1e4}, {3e3, -inf}, {inf, 0.5});
    DualSimplex ds;
    ds.load(md);
    ds.testHooks().iterationCap = 0;
    LpBasis start;
    start.valid = true;
    start.exact = true;
    start.col_status = {LpBasisStatus::kUpper, LpBasisStatus::kBasic};
    start.row_status = {LpBasisStatus::kBasic, LpBasisStatus::kUpper};
    const Result r = ds.solveFromBasis(start, Request());
    check(r.iterations == 0 && ds.hasState(), "farkas-hooks scaled: prepared state");
    // The position of the first row's logical is not known here: one of
    // the two positions is it, the other holds x1 (its check zeroes the
    // first row's entry and leaves x1 the entry -1 times its bound).
    Farkas best = Farkas::kVoid;
    LpSparseVector ray;
    for (int pos = 0; pos < 2; ++pos)
      if (ds.testHooks().farkasCheck(pos, -1.0, {1e-3, -1}) == Farkas::kProven) {
        best = Farkas::kProven;
        ds.farkasRay(ray);
      }
    check(best == Farkas::kProven, "farkas-hooks scaled: (1e-3, -1) not proven");
    check(ray.count == 2 && std::fabs(ray.array[0] + 1e-3) <= 1e-15 &&
              std::fabs(ray.array[1] - 1) <= 1e-12,
          "farkas-hooks scaled: the exported ray is not -ybar (" + fmt(ray.array.size() > 1 ? ray.array[0] : 0) +
              ", " + fmt(ray.array.size() > 1 ? ray.array[1] : 0) + ")");
    for (int pos = 0; pos < 2; ++pos)
      check(ds.testHooks().farkasCheck(pos, -1.0, {1e-3, -1e-3}) == Farkas::kMargin,
            "farkas-hooks scaled: (1e-3, -1e-3) not a margin");
  }
  for (const double k : {2.0, 6.0}) {
    const Farkas want = k < 3 ? Farkas::kMargin : Farkas::kProven;
    const std::string tag = "farkas-hooks: g = " + fmt(k) + " tolP";
    Prepared p(k * tolP, 1.0);
    check(p.ds.testHooks().farkasTest(0, -1.0) == want, tag + ": test");
    check(p.ds.testHooks().farkasCheck(0, -1.0, {1, 0}) == want, tag + ": check");
  }
}

// Tolerance edges: min x1 + x2, a x1 + a x2 >= 2 a cu +
// delta, x in [0, cu], at coefficient scale a in {1, 1e6, 1e-6}.  The
// infeasibility rule is the HiGHS simplex's absolute one:
// a claim needs a leaving variable violated by more than tolP = 1e-7 (its
// original units) with no ratio-test candidate, and a ray whose gap exceeds
// tolP as well and is resolved beyond rounding (the rounding bound of the
// gap within 1e-6 of it).  So
//  - delta = -1e-8 (feasible by 1e-8): never Infeasible; Optimal must pass
//    KKT at 1e-7;
//  - delta = 1e-8: the row is violated by 1e-8 < tolP, but a structural
//    basic in it is off by delta / a: never Infeasible at a = 1 and 1e6,
//    allowed at a = 1e-6 (x off by 1e-2);
//  - delta = 1e-6: Infeasible allowed (at a = 1e6 the scaled row is off
//    by about 1e-12 only, below the rounding of its bounds: the engine
//    must not claim);
// and every claim is infeasible in exact arithmetic (an exported ray with
// a positive unrelaxed margin; the LP's known status, infeasible exactly
// when delta > 0).
void testToleranceEdges() {
  int runs = 0, claimed = 0;
  for (double a : {1.0, 1e6, 1e-6}) {
    for (double delta : {1e-8, 1e-6, -1e-8}) {
      for (double cu : {1.0, 3.0}) {
        Dense A{1, 2, {a, a}};
        const double rl = 2 * a * cu + delta;
        LpModel md = toModel(A, {1, 1}, {0, 0}, {cu, cu}, {rl}, {inf});
        DualSimplex ds;
        check(ds.load(md), "tolerance-edge load");
        Request req;
        LpBasis none;
        const Result r = ds.solveFromBasis(none, req);
        ++runs;
        const std::string tag = std::string("tolerance-edge a=") +
                                fmt(a) + " delta=" + fmt(delta) + " cu=" + fmt(cu);
        if (r.status == Status::kInfeasible) {
          ++claimed;
          check(delta > 0 && (delta > 1e-7 || delta / a > 1e-7), tag + ": Infeasible within tolP");
          check(r.hasRay, tag + ": no ray exported");
          std::string why;
          {
            const bool ok_ = farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds, &why, 0.0);
            check(ok_, tag + ": farkas (exact) " + why);
          }
        }
        if (r.status == Status::kOptimal) {
          const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
          check(k.ok(1e-7), tag + ": kkt " + k.str());
        }
        if (delta < 0 || (delta <= 1e-8 && a >= 1) || a > 1)
          check(r.status != Status::kInfeasible, tag + ": claimed Infeasible");
      }
    }
  }
  std::cout << "tolerance-edges: runs=" << runs << " infeasible claims=" << claimed << '\n';
}

// A bound on the tolerance edge (the absolute rule's threshold is the row
// selection's).  x is tied to a column y fixed at a v by the row
// a x - y = 0, so the LP holds x at v, and x carries the bound u = v -+
// tolP: a tree that excludes the value v of a continuous column leaves
// exactly this.  The row selection compares x against fl(u +- tolP), which
// resolves the violation v - u to one unit in the last place of the bound,
// so for each v and side the test walks u over the neighbouring doubles:
//  - beyond: four doubles past the first bound the selection calls
//    violated (a violation of tolP (1 + 1e-9 .. 1e-7)).  The engine must
//    answer by itself, never Unreliable.  On the unit shape (a = 1) the
//    answer is Infeasible by the absolute rule (the LP is infeasible
//    exactly: x is held at v beyond its bound); on every shape an
//    Infeasible answer exports a ray that proves infeasibility in exact
//    arithmetic;
//  - within: the bound with the largest violation not above tolP (v - u
//    is exact in double).  Never Infeasible: Optimal, passing KKT;
//  - as written: fl(v -+ tolP) falls on either side with the rounding.
//    Where the two forms of the comparison (x against fl(u +- tolP), and
//    the row's activity x - y against tolP when the row's logical is the
//    basic one) disagree in the last place, either answer stands; where
//    they agree it is the expected one.  Always answered by the engine.
// The wide shape (a = 1/8, y fixed at v / 8) scales the column x, so the
// tolerance of x in the engine's scaled units is tolP / 8: a violation of
// tolP in original units is selected there and must be answerable.
void testInfeasibleAtTolerance() {
  const double tolP = 1e-7;  // the engine's default, and the solver object's
  int beyond = 0, within = 0, writtenBeyond = 0, writtenWithin = 0, writtenEither = 0, claims = 0, unitClaims = 0;
  for (double a : {1.0, 0.125}) {
    for (double v : {0.5, 1.0, 0.75, 3.0, 0.3, 7.0}) {
      for (int side : {-1, +1}) {
        // side -1: x <= u = v - tolP; side +1: x >= u = v + tolP.
        const auto violation = [&](double u) { return side < 0 ? v - u : u - v; };
        const auto selected = [&](double u) { return side < 0 ? v > u + tolP : v < u - tolP; };
        const auto away = [&](double u) { return std::nextafter(u, side < 0 ? -inf : inf); };
        const auto towards = [&](double u) { return std::nextafter(u, v); };
        const double written = v + side * tolP;
        double uWithin = written;
        while (violation(uWithin) > tolP) uWithin = towards(uWithin);
        while (!(violation(away(uWithin)) > tolP)) uWithin = away(uWithin);
        double uBeyond = uWithin;
        while (!selected(uBeyond)) uBeyond = away(uBeyond);
        for (int k = 0; k < 4; ++k) uBeyond = away(uBeyond);
        check(!selected(uWithin) && violation(uBeyond) < tolP * (1 + 1e-6), "infeasible-at-tolerance: edge bounds");
        enum Kind { kBeyond, kWithin, kWritten };
        struct Edge {
          double u;
          Kind kind;
        };
        for (const Edge& e : {Edge{uBeyond, kBeyond}, Edge{uWithin, kWithin}, Edge{written, kWritten}}) {
          const bool expectInfeasible = selected(e.u) && violation(e.u) > tolP;
          const bool either = selected(e.u) != (violation(e.u) > tolP);
          check(!either || e.kind == kWritten, "infeasible-at-tolerance: edge bound in the last-place band");
          Dense A{1, 2, {a, -1.0}};
          const std::vector<double> cl{side < 0 ? 0.0 : e.u, a * v}, cu{side < 0 ? e.u : 2 * v + 1, a * v};
          LpModel md = toModel(A, {1, 0}, cl, cu, {0}, {0});
          DualSimplex ds;
          check(ds.tolerances().primal == tolP, "infeasible-at-tolerance: default primal tolerance");
          check(ds.load(md), "infeasible-at-tolerance load");
          Request req;
          LpBasis none;
          const Result r = ds.solveFromBasis(none, req);
          char buf[200];
          std::snprintf(buf, sizeof buf, "infeasible-at-tolerance a=%g v=%g side=%d violation/tolP-1=%.3g%s: %s (%s)", a,
                        v, side, violation(e.u) / tolP - 1,
                        e.kind == kWritten ? " [as written]" : e.kind == kBeyond ? " [beyond]" : " [within]",
                        statusName(r.status), declineName(r.reason));
          const std::string tag = buf;
          check(r.status != Status::kUnreliable, tag + ": not answered by the engine");
          if (r.status == Status::kInfeasible) {
            std::string why;
            check(r.hasRay, tag + ": no ray exported");
            {
              const bool ok_ = farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds, &why, 0.0);
              check(ok_, tag + ": farkas (exact) " + why);
            }
            ++claims;
          }
          if (either) {
            if (r.status == Status::kOptimal) {
              const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
              check(k.ok(1e-7 * (1 + 1e-6)), tag + ": kkt " + k.str());
            }
            ++writtenEither;
          } else if (expectInfeasible) {
            if (a == 1.0) {
              check(r.status == Status::kInfeasible, tag + ": not claimed");
              check(ds.counters().absoluteClaims == 1, tag + ": not an absolute claim");
              unitClaims += r.status == Status::kInfeasible;
            }
            ++(e.kind == kWritten ? writtenBeyond : beyond);
          } else {
            check(r.status == Status::kOptimal, tag + ": expected Optimal");
            check(ds.counters().absoluteClaims == 0, tag + ": absolute claim within tolP");
            if (r.status == Status::kOptimal) {
              const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
              check(k.ok(1e-7), tag + ": kkt " + k.str());
            }
            ++(e.kind == kWritten ? writtenWithin : within);
          }
        }
      }
    }
  }
  // Both roundings of the written bound occur.
  check(writtenBeyond + writtenEither > 0 && writtenWithin > 0, "infeasible-at-tolerance: one rounding direction only");
  check(beyond == 24 && within == 24 && unitClaims == 12, "infeasible-at-tolerance: edge cases not all run");
  std::cout << "infeasible-at-tolerance: beyond=" << beyond << " within=" << within << " written beyond=" << writtenBeyond
            << " written within=" << writtenWithin << " written either=" << writtenEither << " infeasible claims=" << claims
            << " absolute claims (unit shape)=" << unitClaims << '\n';
}

// Strict Farkas and absolute infeasibility rule contract.  The LPs are
// infeasible in exact arithmetic; with every bound loosened by tolP = 1e-7
// some of them become feasible, so their rays fail the tolP-relaxed
// (certified) Farkas test.
//  - one-row: sum_{j<k} x_j >= k, x_j in [0, 1 - eps]: the vertex with
//    every x_j at its upper bound violates the row by k eps (5e-7 at
//    k = 50, eps = 1e-8: above tolP, so the row is chosen and the ratio
//    test finds no candidate), while the loosened boxes reach
//    k (1 - eps + 1e-7) >= k - 1e-7;
//  - one-column: x >= 1 (row), x in [0, 1 - eps]: eps = 1e-9 is below
//    tolP (never Infeasible), eps = 1e-5 is a control;
//  - scaled (enigma's shape): y - 1e6 x = 0, y in [1, 2], x in [0, 1e-6 -
//    1e-8], max y: y tops out at 1 - 1e-2 (violated by 1e-2, about 1e-5
//    in scaled units: beyond tolP in both), but the ray (1, -1e6) charges
//    1e6 tolP = 0.1 > 1e-2 in the relaxed test.
// Absolute rule (the default, node LPs): every LP whose violation exceeds
// tolP is claimed Infeasible with an exported ray that proves it in exact
// arithmetic (a positive unrelaxed margin; every such LP is infeasible by
// construction, k columns below 1 - eps cannot sum to k); the ones within tolP are never claimed.  Certified rule
// (certifiedInfeasible, the cleanup lane): only rays passing the relaxed
// test claim; the others end Unreliable(kUnprovenInfeasible).
// Dumped integer-tree node LPs of lseu-0.900000 (-r mip-lp) that the
// object's own solve answers Infeasible and whose leaving row's ray was void:
//  - seed 0: on a multiplier column at its lower bound 0 with an infinite
//    upper bound, z_j = 2 ybar_41 - 8 ybar_104 = 2.5e-11 (terms of 44.14):
//    BTRAN residue on a column the ratio test passed over, 200 times the
//    rounding bound of the evaluation;
//  - seed 3: z_j = 4.8e-15 on a basic column (two terms of 1), 2.2 times
//    its rounding bound; cancelled through the first row of the column the
//    residue moved onto a free column of that row.
// The engine declined both after rejecting every row.  The ray repair
// (farkasRepairColumn) must give a claim whose exported ray proves the LP
// infeasible in exact arithmetic (margin > 0 with no relaxation), from the
// dumped basis.
void testFarkasRayRepair() {
#ifdef BEERS_CHECK_LP_DUMP_DIR
  for (const char* name : {"integer-tree-lseu-0.900000.blpd", "integer-tree-lseu-0.900000-seed3.blpd"}) {
    LpRequestDumpFile d;
    std::string why;
    const std::string path = std::string(BEERS_CHECK_LP_DUMP_DIR) + "/" + name;
    {
      const bool ok_ = lpRequestDumpRead(path, d, &why);
      check(ok_, "ray-repair: read " + path + ": " + why);
    }
    const LpModel& md = d.model;
    DualSimplex ds;
    ds.tolerances().primal = d.defaults.primal_feasibility_tolerance > 0 ? d.defaults.primal_feasibility_tolerance : 1e-7;
    ds.tolerances().dual = d.defaults.dual_feasibility_tolerance > 0 ? d.defaults.dual_feasibility_tolerance : 1e-7;
    ds.config().entryPerturb = false;
    ds.config().recoverDeclines = true;
    {
      const bool ok_ = ds.load(md, &why);
      check(ok_, "ray-repair load " + why);
    }
    Edits bounds;
    bounds.full = true;
    bounds.colLower = md.col_lower.data();
    bounds.colUpper = md.col_upper.data();
    bounds.rowLower = md.row_lower.data();
    bounds.rowUpper = md.row_upper.data();
    Request req;
    const Result r = ds.solveFromBasis(d.basis, req, WeightMode::kExactIfSmall, &bounds);
    check(r.status == Status::kInfeasible, std::string("ray-repair ") + name + ": " + statusName(r.status));
    check(ds.counters().farkasRepairs > 0, std::string("ray-repair ") + name + ": no ray entry repaired");
    {
      // The claim by its proof kind: the repaired ray keeps an entry within
      // its rounding bound on an infinite side (kTolerance, the rounding
      // skip), so it is held to the certified rule with that entry as zero.
      const bool ok_ = farkasForClaim(md, ds, r, &why);
      check(ok_, std::string("ray-repair ") + name + ": exported ray does not prove the claim: " + why);
    }
    std::cout << "ray-repair " << name << ": Infeasible in " << r.iterations << " iterations, "
              << ds.counters().farkasRepairs << " repairs, proof " << proofName(r.proof) << '\n';
  }
#endif
}

// Infeasible integer-tree node LPs (enigma-0.500000, -r mip-lp, random
// seeds 4 and 7) whose leaving row in the recovery chain's standalone step
// has no ratio-test candidate and a ray that no exact rule accepts: a few
// nonbasic columns with an infinite side carry tableau entries of about
// 1e-13 (genuine, not rounding).  farkasCheck's relative drop zeroes the
// small multipliers of rows with a finite side (equality rows, about 1e-13
// against max |ybar| near 90), which moves z_j off zero on the free basic
// columns of those rows by up to 220 times their rounding bound: the
// tolerance test's unbounded mass mu rises from 1e-13 to 8e-13 (seed 7) and
// from 6e-13 to 6e-12 (seed 4), and the radius condition refuses the
// vector.  The same refined vector with those multipliers kept passes the
// unchanged test, and the claim after the chain answers Infeasible with a
// tolerance proof (on seed 4 with a vector whose remaining mass rows of
// B^{-1} moved off the nonbasic columns, toleranceMix).  The exported ray is checked independently here: every
// point satisfying the rows and the finite bounds has a column on an
// infinite side at magnitude (gap - err) / mu or more, far beyond 1e6.
void testFarkasUndroppedTolerance() {
#ifdef BEERS_CHECK_LP_DUMP_DIR
  auto solve = [](const LpRequestDumpFile& d, const LpModel& md, DualSimplex& ds) {
    const double tolP = d.defaults.primal_feasibility_tolerance, tolD = d.defaults.dual_feasibility_tolerance;
    ds.tolerances().primal = tolP > 0 ? tolP : 1e-7;
    ds.tolerances().dual = tolD > 0 ? tolD : 1e-7;
    ds.config().entryPerturb = false;
    ds.config().recoverDeclines = true;
    std::string why;
    {
      const bool ok_ = ds.load(md, &why);
      check(ok_, "undropped-tolerance load " + why);
    }
    Edits bounds;
    bounds.full = true;
    bounds.colLower = md.col_lower.data();
    bounds.colUpper = md.col_upper.data();
    bounds.rowLower = md.row_lower.data();
    bounds.rowUpper = md.row_upper.data();
    Request req;
    return ds.solveFromBasis(d.basis, req, WeightMode::kExactIfSmall, &bounds);
  };
  for (const char* name : {"integer-tree-enigma-0.500000-seed4.blpd", "integer-tree-enigma-0.500000-seed7.blpd"}) {
    LpRequestDumpFile d;
    std::string why;
    const std::string path = std::string(BEERS_CHECK_LP_DUMP_DIR) + "/" + name;
    {
      const bool ok_ = lpRequestDumpRead(path, d, &why);
      check(ok_, "undropped-tolerance: read " + path + ": " + why);
    }
    const LpModel& md = d.model;
    DualSimplex ds;
    const Result r = solve(d, md, ds);
    const std::string tag = std::string("undropped-tolerance ") + name + ": " + statusName(r.status) + " (" +
                            declineName(r.reason) + ", " + recoveryName(r.recovery) + ", " + proofName(r.proof) + ")";
    std::cout << tag << '\n';
    check(r.status == Status::kInfeasible && r.hasRay && r.proof == ProofKind::kTolerance &&
              r.recovery == Recovery::kStandalone,
          tag + ": not claimed by the tolerance claim after the chain");
    check(ds.counters().toleranceUndropped > 0 && ds.counters().toleranceClaims == 1,
          tag + ": the claim does not stand on the undropped vector");
    // No restart through a small scaled pivot (DualSimplex::recover): on
    // seed 4 the standalone step's row has an entering entry above the
    // candidate tolerance (1e-9) but below the pivot acceptance (1e-7) in
    // original units, so it records no restart basis (with 1e-9 as the bar
    // it restarted, ended without a feasible point, and the claim stood).
    check(ds.counters().smallPivotStarts == 0, tag + ": restarted through an entry small in original units");
    // Seed 4 meets a second row (gap 0.153) whose undropped vector still
    // carries 2.1e-11 on two nonbasic columns; rows of B^{-1} move it off
    // them (mass 6e-21) and that candidate, with the larger radius, is the
    // one claimed.
    if (std::string(name).find("seed4") != std::string::npos)
      check(ds.counters().toleranceMixed > 0, tag + ": no candidate after moving the mass");
    // The LP's known status is infeasible (both the engine and the HiGHS
    // simplex prove it); the claim rests on the ray checked next.
    if (r.status != Status::kInfeasible) continue;
    // Independent check of the exported ray w (original units): z = w^T A,
    // long double; infinite-side entries above their rounding bound summed
    // into mu, the rest paired with their bounds.
    LpSparseVector ray;
    check(ds.farkasRay(ray), tag + ": no ray");
    std::vector<double> w(size_t(md.num_row), 0.0);
    for (LpIndex k = 0; k < ray.count; ++k) w[size_t(ray.index[size_t(k)])] = ray.array[size_t(ray.index[size_t(k)])];
    long double minAx = 0, maxS = 0;
    double err = 0, mu = 0;
    bool rowInf = false;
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
      const double b = zd > 0 ? md.col_lower[size_t(j)] : md.col_upper[size_t(j)];
      if (std::isinf(b)) {
        mu += std::fabs(zd);
        continue;
      }
      minAx += static_cast<long double>(zd) * b;
      err += (tau + 2 * kU * std::fabs(zd)) * std::fabs(b);
    }
    for (int i = 0; i < md.num_row; ++i) {
      const double wi = w[size_t(i)];
      if (wi == 0) continue;
      const double b = wi > 0 ? md.row_upper[size_t(i)] : md.row_lower[size_t(i)];
      if (std::isinf(b)) rowInf = true;
      maxS += static_cast<long double>(wi) * b;
      err += 2 * kU * std::fabs(wi * b);
    }
    const double gap = double(minAx - maxS) - err;
    const double radius = mu > 0 ? gap / mu : inf;
    std::cout << "  ray: gap " << fmt(gap) << ", unbounded mass " << fmt(mu) << ", radius " << fmt(radius) << '\n';
    check(!rowInf && gap > 0 && radius >= 1e6, tag + ": the exported ray does not bound the LP");
  }
  // Controls: the seed-7 LP with the lower bound 0 of the leaving column
  // (x_108, at -1.39154... on the dumped basis, which is the LP's maximum
  // of x_108) moved down to that maximum and below it.  Both LPs are
  // feasible and must not be claimed infeasible from the same basis.  The
  // known optimum of both is 0, the one both the engine and the HiGHS
  // simplex compute.
  const double controlOptimum = 0;
  for (double lower : {-1.3915424822063549, -1.4}) {
    const std::string path = std::string(BEERS_CHECK_LP_DUMP_DIR) + "/integer-tree-enigma-0.500000-seed7.blpd";
    LpRequestDumpFile d;
    std::string why;
    {
      const bool ok_ = lpRequestDumpRead(path, d, &why);
      check(ok_, "undropped-tolerance: read " + path + ": " + why);
    }
    LpModel md = d.model;
    md.col_lower[108] = lower;
    DualSimplex ds;
    const Result r = solve(d, md, ds);
    const std::string tag = "undropped-tolerance feasible control x_108 >= " + fmt(lower) + ": " +
                            statusName(r.status) + " (" + declineName(r.reason) + ", " + proofName(r.proof) + ")";
    std::cout << tag << '\n';
    check(r.status != Status::kInfeasible, tag + ": claimed Infeasible");
    if (r.status == Status::kOptimal)
      check(std::fabs(r.objective - controlOptimum) <= 1e-6 * std::max(1.0, std::fabs(controlOptimum)),
            tag + ": objective " + fmt(r.objective) + " known optimum " + fmt(controlOptimum));
  }
#endif
}

// A small LP where moving the unbounded mass is the step that decides.
// Columns y in [0, 1/2], x free, z in [-1, zu], k free, w free; rows
//   y + x - w = 1,   z - x + k = 0,   k = 0,   w - (1 - eps) x = 0,
// so y = 1 - eps x and x = z: infeasible exactly when zu < 1 / (2 eps).
// From the basis {y, z, k, w} the row of y carries eps on the free nonbasic
// x, a cancellation no scaling removes, so the default vector and the same
// vector with its small multipliers kept both leave unbounded mass on x and
// the radius condition refuses them.  Adding the row of z moves that mass
// onto z, which has a finite bound, and the unchanged test accepts.  The
// exported ray is checked independently, and the feasible twins (zu at or
// above 1 / (2 eps), or infinite) are never claimed.
void testFarkasMassMove() {
  const double eps = 8e-10;
  for (double zu : {1.0, 6.3e8, 1e9, inf}) {
    LpModel md;
    md.num_col = 5;
    md.num_row = 4;
    md.col_cost = {0, 0, 0, 0, 0};
    md.col_lower = {0, -inf, -1, -inf, -inf};
    md.col_upper = {0.5, inf, zu, inf, inf};
    md.row_lower = {1, 0, 0, 0};
    md.row_upper = {1, 0, 0, 0};
    md.a_start = {0, 1, 4, 5, 7, 9};
    md.a_index = {0, 0, 1, 3, 1, 1, 2, 0, 3};
    md.a_value = {1, 1, -1, -(1 - eps), 1, 1, 1, -1, 1};
    const double stored = 1.0 - (1.0 - eps);  // the eps the coefficient carries
    const bool feasible = zu >= 0.5 / stored;
    const std::string tag = "mass-move zu=" + fmt(zu);
    DualSimplex ds;
    ds.config().entryPerturb = false;
    ds.config().recoverDeclines = true;
    check(ds.load(md), tag + " load");
    LpBasis b;
    b.valid = true;
    b.exact = true;
    b.col_status = {LpBasisStatus::kBasic, LpBasisStatus::kZero, LpBasisStatus::kBasic, LpBasisStatus::kBasic,
                    LpBasisStatus::kBasic};
    b.row_status = {LpBasisStatus::kLower, LpBasisStatus::kLower, LpBasisStatus::kLower, LpBasisStatus::kLower};
    Request req;
    const Result r = ds.solveFromBasis(b, req);
    if (feasible) {
      check(r.status != Status::kInfeasible, tag + ": feasible, claimed Infeasible");
      continue;
    }
    check(r.status == Status::kInfeasible, tag + ": " + statusName(r.status) + " (" + declineName(r.reason) + ")");
    check(ds.counters().toleranceMixed > 0, tag + ": not answered by a moved vector");
    check(ds.counters().toleranceUndropped == 0, tag + ": answered without moving mass");
    std::string why;
    {
      const bool ok_ = r.status != Status::kInfeasible ||
              farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds, &why, 0.0);
      check(ok_, tag + ": exported ray refused: " + why);
    }
  }
}


// A dumped warm re-solve of a PADM block LP (mushroom-best_0_100, -r lp-lp:
// 8581 rows, new costs for every column, 5635 primal infeasibilities at
// entry, thousands of large wrong signs on infinite sides).  The shift
// path shifted them away, and their removal left the primal cleanup about
// 2900 dual infeasibilities: two stall declines and the recovery chain,
// 58094 iterations.  More than kPhase1SwitchIters large wrong signs in one
// repair take dual phase 1 at once: Optimal at the solver object's
// objective in at most 1.5 times its 3570 iterations from the same basis,
// without a recovery restart.
void testWarmCostEditPhase1() {
#ifdef BEERS_CHECK_LP_DUMP_DIR
  const char* name = "padm-block-mushroom-best_0_100.blpd";
  LpRequestDumpFile d;
  std::string why;
  const std::string path = std::string(BEERS_CHECK_LP_DUMP_DIR) + "/" + name;
  {
    const bool ok_ = lpRequestDumpRead(path, d, &why);
    check(ok_, "cost-edit phase 1: read " + path + ": " + why);
  }
  const LpModel& md = d.model;
  DualSimplex ds;
  ds.tolerances().primal = d.defaults.primal_feasibility_tolerance > 0 ? d.defaults.primal_feasibility_tolerance : 1e-7;
  ds.tolerances().dual = d.defaults.dual_feasibility_tolerance > 0 ? d.defaults.dual_feasibility_tolerance : 1e-7;
  ds.config().entryPerturb = false;
  ds.config().recoverDeclines = true;
  {
    const bool ok_ = ds.load(md, &why);
    check(ok_, "cost-edit phase 1: load " + why);
  }
  Edits bounds;
  bounds.full = true;
  bounds.colLower = md.col_lower.data();
  bounds.colUpper = md.col_upper.data();
  bounds.rowLower = md.row_lower.data();
  bounds.rowUpper = md.row_upper.data();
  Request req;
  const Result r = ds.solveFromBasis(d.basis, req, WeightMode::kExactIfSmall, &bounds);
  const double ref = -4229.5770031694638;  // the standard dual simplex from the same basis
  check(r.status == Status::kOptimal, std::string("cost-edit phase 1: ") + statusName(r.status));
  check(std::fabs(r.objective - ref) <= 1e-9 * std::fabs(ref), "cost-edit phase 1: objective");
  check(r.recovery == Recovery::kNone, "cost-edit phase 1: answered without a recovery restart");
  check(r.iterations <= 5355, "cost-edit phase 1: " + std::to_string(r.iterations) + " iterations (at most 5355)");
  check(ds.counters().phase1Runs > 0, "cost-edit phase 1: no phase 1");
  std::cout << "cost-edit phase 1 " << name << ": Optimal in " << r.iterations << " iterations\n";
#endif
}

// The proof kind of a Farkas ray that leans on a free column.  Rows
// a_1 f + x_1 >= 1 and -a_2 f + x_2 >= 1, f free, x in [0, 1/4]: the ray
// eliminates f, so z_f = ybar_1 a_1 - ybar_2 a_2 is zero in exact
// arithmetic only when ybar and the coefficients allow it.  With a = (1, 1)
// the products cancel exactly: an exact (or certified) proof.  With
// a = (0.1, 0.3) and the second row's x_2 coefficient 3 (the ray (3, 1)),
// 3 * 0.1 - 0.3 is 2.8e-17 in the stored doubles, within the rounding bound
// of the evaluation: the check ignores it, and the proof built on it is a
// tolerance proof (DualSimplex::farkasCheck).  With a_1 = x_2's coefficient
// = 1 + 2^-52 and a_2 = 1 + 2^-51, z_f is 2^-104: the long double sum
// rounds it to 0, and the exact test still makes the proof a tolerance
// proof.
void testFarkasRoundingSkip() {
  struct Case {
    const char* name;
    double a1, a2, b2;
    bool skip;  // an infinite-side entry within its rounding bound is ignored
  };
  for (const Case& c : {Case{"exact-zero", 1.0, 1.0, 1.0, false}, Case{"rounding-skip", 0.1, 0.3, 3.0, true},
                        Case{"long-double-zero", 1 + 0x1p-52, 1 + 0x1p-51, 1 + 0x1p-52, true}}) {
    Dense A{2, 3, {c.a1, 1.0, 0.0, -c.a2, 0.0, c.b2}};
    const LpModel md = toModel(A, {0, 0, 0}, {-inf, 0, 0}, {inf, 0.25, 0.25}, {1, c.b2}, {inf, inf});
    for (bool certifiedRule : {false, true}) {
      DualSimplex ds;
      ds.config().certifiedInfeasible = certifiedRule;
      check(ds.load(md), "farkas-rounding-skip load");
      Request req;
      LpBasis none;
      const Result r = ds.solveFromBasis(none, req);
      const std::string tag = std::string("farkas-rounding-skip ") + c.name +
                              (certifiedRule ? " [certified]" : " [absolute]") + ": " + statusName(r.status) +
                              " (" + declineName(r.reason) + ", " + proofName(r.proof) + ")";
      std::cout << tag << '\n';
      // Known status: infeasible (x_1, x_2 <= 1/4 cannot meet both rows).
      check(r.status == Status::kInfeasible && r.hasRay, tag + ": not claimed");
      if (c.skip) {
        check(r.proof == ProofKind::kTolerance, tag + ": expected a tolerance proof");
      } else {
        check(r.proof == ProofKind::kCertified || r.proof == ProofKind::kExact, tag + ": expected an exact proof");
        std::string why;
        {
          const bool ok_ = r.status == Status::kInfeasible &&
                  farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds, &why, 0.0);
          check(ok_, tag + ": farkas (exact) " + why);
        }
      }
      if (r.status == Status::kInfeasible)
        check(ds.counters().proofs[0][int(r.proof)] == 1, tag + ": proof not counted");
    }
  }
}

// A Farkas entry whose long double value is 0 on a column with both sides
// finite.  The LP of testFarkasRoundingSkip's long-double-zero case with f
// in [-B, B]: z_f is 2^-104 in exact arithmetic and 0 in long double, so
// its contribution z_f x_f is at most 2^-104 B, uncharged if the entry were
// skipped.  The check charges its rounding bound tau_f (about 1.3e-15)
// times B to the gap's error bound.  With B = 1 the margin (gap 1.5) is
// ample and the proof is certified; with B = 1e16 the charge exceeds the
// gap and the ray is no certified proof.
void testFarkasZeroEntryCharge() {
  const double a1 = 1 + 0x1p-52, a2 = 1 + 0x1p-51, b2 = 1 + 0x1p-52;
  for (double bound : {1.0, 1e16}) {
    const bool ample = bound == 1.0;
    Dense A{2, 3, {a1, 1.0, 0.0, -a2, 0.0, b2}};
    const LpModel md = toModel(A, {0, 0, 0}, {-bound, 0, 0}, {bound, 0.25, 0.25}, {1, b2}, {inf, inf});
    DualSimplex ds;
    ds.config().certifiedInfeasible = true;
    check(ds.load(md), "farkas-zero-entry-charge load");
    Request req;
    LpBasis none;
    const Result r = ds.solveFromBasis(none, req);
    const std::string tag = std::string("farkas-zero-entry-charge B=") + (ample ? "1" : "1e16") + ": " +
                            statusName(r.status) + " (" + declineName(r.reason) + ", " + proofName(r.proof) + ")";
    std::cout << tag << '\n';
    // Known status: infeasible for every B (the LP of the rounding-skip
    // case with f boxed).
    if (ample) {
      check(r.status == Status::kInfeasible && r.hasRay && r.proof == ProofKind::kCertified,
            tag + ": expected a certified proof");
      std::string why;
      {
        const bool ok_ = r.status == Status::kInfeasible &&
                farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds, &why, 0.0);
        check(ok_, tag + ": farkas (exact) " + why);
      }
    } else {
      // Unanswered or a proof of a weaker kind, never a certified one.
      check(r.status == Status::kUnreliable || (r.status == Status::kInfeasible && r.proof != ProofKind::kCertified),
            tag + ": the charge of the zero entry is missing");
    }
  }
}

// Farkas entries within their rounding bound whose evaluated sign may be
// wrong.  Rows a_i1 f + a_i2 g + x_i >= 1 (i = 1..3, x in [0, 1/4]) whose
// (a_i1, a_i2) span the plane positively: every ray eliminates f and g.
// The ray the solver finds has z_f = -2^-65 in long double and an exact
// value > 0 (two inexact long double products cancel), z_g within its
// rounding bound as well.  f in [-10, inf), g in [-10, 10]: z_f is
// charged against the finite lower bound, but its exact sign pairs it
// with the infinite upper one: the proof is claimed (the test that
// decides is unchanged) and labelled a tolerance proof.  f in [-10, 10],
// g in (-inf, 10]: z_g > 0 is charged against its finite upper bound and
// its exact sign agrees: the proof stays certified.  f in [-10, 1e16]:
// z_f's uncertain sign pairs it with either bound, the rounding bound
// times 1e16 exceeds the gap, and no certified proof is claimed (with
// f in [-10, 10] it is).
void testFarkasSignUncertainEntry() {
  const double a11 = 0x1.0a929780db4a3p+0, a12 = 0x1.14a4ae75f901p-6, a21 = -0x1.af8d458e2bfa2p-2,
               a22 = 0x1.f07df6aa7662cp-1, a31 = -0x1.a5faaa4f4f672p-2, a32 = -0x1.c2b6e5426512bp-1;
  struct Case {
    const char* name;
    double fl, fu, gl, gu;
    int expect;  // 0 certified, 1 tolerance, 2 no certified proof
  };
  for (const Case& c : {Case{"flip-to-infinite-side", -10, inf, -10, 10, 1},
                        Case{"sign-agrees", -10, 10, -inf, 10, 0}, Case{"both-finite-small", -10, 10, -10, 10, 0},
                        Case{"both-finite-large", -10, 1e16, -10, 10, 2}}) {
    Dense A{3, 5, {a11, a12, 1.0, 0.0, 0.0, a21, a22, 0.0, 1.0, 0.0, a31, a32, 0.0, 0.0, 1.0}};
    const LpModel md = toModel(A, {0, 0, 0, 0, 0}, {c.fl, c.gl, 0, 0, 0}, {c.fu, c.gu, 0.25, 0.25, 0.25},
                               {1, 1, 1}, {inf, inf, inf});
    DualSimplex ds;
    ds.config().certifiedInfeasible = true;
    check(ds.load(md), "farkas-sign-uncertain load");
    Request req;
    LpBasis none;
    const Result r = ds.solveFromBasis(none, req);
    const std::string tag = std::string("farkas-sign-uncertain ") + c.name + ": " + statusName(r.status) + " (" +
                            declineName(r.reason) + ", " + proofName(r.proof) + ")";
    std::cout << tag << '\n';
    // Known status: infeasible in every case (the rows span the plane
    // positively, so a ray eliminates f and g, and x <= 1/4 < 1).
    if (c.expect == 0) {
      check(r.status == Status::kInfeasible && r.hasRay && r.proof == ProofKind::kCertified,
            tag + ": expected a certified proof");
      std::string why;
      {
        const bool ok_ = r.status == Status::kInfeasible &&
                farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds, &why, 0.0);
        check(ok_, tag + ": farkas (exact) " + why);
      }
    }
    else if (c.expect == 1)
      check(r.status == Status::kInfeasible && r.hasRay && r.proof == ProofKind::kTolerance,
            tag + ": expected a tolerance proof");
    else
      check(r.status == Status::kUnreliable || (r.status == Status::kInfeasible && r.proof != ProofKind::kCertified),
            tag + ": the charge of the uncertain sign is missing");
  }
}

void testFarkasWithinTolerance() {
  struct Case {
    const char* name;
    LpModel md;
    bool beyondTolP;  // violated by more than tolP (absolute rule claims)
    bool certified;   // a ray passes the tolP-relaxed test
  };
  std::vector<Case> cases;
  struct Row {
    int k;
    double eps;
  };
  for (const Row& c : {Row{50, 1e-8}, Row{50, 1e-5}, Row{1, 1e-9}, Row{1, 1e-5}, Row{10, 5e-8}, Row{10, 1e-6}}) {
    Dense A{1, c.k, std::vector<double>(size_t(c.k), 1.0)};
    const std::vector<double> cost(size_t(c.k), 1.0), cl(size_t(c.k), 0.0), cu(size_t(c.k), 1.0 - c.eps);
    const double viol = c.k * c.eps;
    cases.push_back({"one-row", toModel(A, cost, cl, cu, {double(c.k)}, {inf}), viol > 1e-7,
                     viol > c.k * 1e-7 + 1e-7});
  }
  {
    Dense A{1, 2, {1.0, -1e6}};
    cases.push_back({"scaled", toModel(A, {-1, 0}, {1, 0}, {2, 1e-6 - 1e-8}, {0}, {0}), true, false});
  }
  int unproven = 0, claimed = 0, absolute = 0;
  for (const Case& c : cases) {
    for (bool certifiedRule : {false, true}) {
      DualSimplex ds;
      ds.config().certifiedInfeasible = certifiedRule;
      check(ds.load(c.md), "farkas-within-tol load");
      Request req;
      LpBasis none;
      const Result r = ds.solveFromBasis(none, req);
      const std::string tag = std::string("farkas-within-tol ") + c.name + " n=" + std::to_string(c.md.num_col) +
                              " ub0=" + fmt(c.md.col_upper[0]) + (certifiedRule ? " [certified]" : " [absolute]") +
                              ": " + statusName(r.status) + " (" + declineName(r.reason) + ")";
      const LpModel& md = c.md;
      if (!c.beyondTolP) {
        check(r.status != Status::kInfeasible, tag + ": claimed Infeasible within tolP");
        if (r.status == Status::kOptimal) {
          const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
          check(k.ok(1e-7), tag + ": kkt " + k.str());
        }
        continue;
      }
      std::string why;
      if (c.certified || !certifiedRule) {
        check(r.status == Status::kInfeasible && r.hasRay, tag + ": not claimed");
        if (r.status == Status::kInfeasible) {
          // The certified rays pass the relaxed test, the others only the
          // exact one.
          {
            const bool ok_ = farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds, &why,
                            c.certified ? 1e-7 : 0.0);
            check(ok_, tag + ": farkas " + why);
          }
        }
        check(ds.counters().absoluteClaims == (c.certified ? 0 : 1), tag + ": absolute claims counted");
        check(r.proof == (c.certified ? ProofKind::kCertified : ProofKind::kExact),
              tag + ": proof kind " + proofName(r.proof));
        if (!c.certified) ++absolute;
        ++claimed;
        continue;
      }
      // Certified rule, ray failing the relaxed test: the adapter decline.
      check(r.status == Status::kUnreliable && r.reason == Decline::kUnprovenInfeasible,
            tag + ": expected unproven_infeasible");
      check(ds.counters().unprovenRows > 0 && ds.counters().absoluteClaims == 0, tag + ": unproven rows counted");
      ++unproven;
    }
    // The recovery chain with the certified rule (the cleanup lane's
    // engine): without the tolerance claim (the lane's solves at its own
    // tolerance) the solve still declines; with it (the lane's re-solve at
    // the standard tolerance) a ray the certified rule refused is claimed
    // after the chain, as an exact proof of the LP as given; an LP within
    // tolP is never claimed.
    for (bool tolerance : {false, true}) {
      DualSimplex ds;
      ds.config().certifiedInfeasible = true;
      ds.config().recoverDeclines = true;
      ds.config().toleranceClaim = tolerance;
      check(ds.load(c.md), "farkas-within-tol chain load");
      Request req;
      LpBasis none;
      const Result r = ds.solveFromBasis(none, req);
      const std::string tag = std::string("farkas-within-tol chain ") + c.name + " n=" +
                              std::to_string(c.md.num_col) + " ub0=" + fmt(c.md.col_upper[0]) +
                              (tolerance ? " [tolerance claim]" : " [no tolerance claim]") + ": " +
                              statusName(r.status) + " (" + declineName(r.reason) + ", " + proofName(r.proof) + ")";
      const LpModel& md = c.md;
      if (!c.beyondTolP) {
        check(r.status != Status::kInfeasible, tag + ": claimed Infeasible within tolP");
        continue;
      }
      if (c.certified) {
        check(r.status == Status::kInfeasible && r.proof == ProofKind::kCertified, tag + ": not certified");
        continue;
      }
      if (!tolerance) {
        check(r.status == Status::kUnreliable && r.reason == Decline::kUnprovenInfeasible,
              tag + ": expected unproven_infeasible");
        check(ds.counters().toleranceClaims == 0, tag + ": tolerance claim counted");
        continue;
      }
      std::string why;
      check(r.status == Status::kInfeasible && r.hasRay && r.proof == ProofKind::kExact &&
                r.recovery == Recovery::kStandalone && ds.counters().toleranceClaims == 1,
            tag + ": not claimed after the chain");
      if (r.status == Status::kInfeasible)
        {
          const bool ok_ = farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds, &why, 0.0);
          check(ok_, tag + ": farkas " + why);
        }
      check(ds.hasState(), tag + ": no live state after the claim");
    }
  }
  std::cout << "farkas-within-tolerance: claimed=" << claimed << " absolute=" << absolute
            << " unproven(certified rule)=" << unproven << '\n';
}

// Tight cutoff with cost shifts.  Part A: min -x0 + c z,
// x0 in [0,5] with row x0 <= 10, z in [0, 1e6] with c = -5e-8 (a wrong-sign
// reduced cost within tolD on a range of 1e6): the incremental objective
// -5 exceeds a cutoff of -5.02 but L(y) = -5.05 does not, so no Cutoff;
// the LP optimum is -5.05.  Part B: the release LP of the cleanup test
// (upper bounds released to +inf force cost shifts), solved warm with the
// cutoff at the optimum -10k +- 1e-9 (1 + 10k): Cutoff only on the minus
// side, and its exported bound must be certified independently.
void testTightCutoff() {
  {
    LpModel md;
    md.num_col = 2;
    md.num_row = 1;
    md.col_cost = {-1, -5e-8};
    md.col_lower = {0, 0};
    md.col_upper = {5, 1e6};
    md.row_lower = {-inf};
    md.row_upper = {10};
    md.a_start = {0, 1, 1};
    md.a_index = {0};
    md.a_value = {1};
    for (double cutoff : {-5.02, -5.05 - 1e-9 * 6.05, -5.05 + 1e-9 * 6.05}) {
      DualSimplex ds;
      check(ds.load(md), "tight-cutoff-A load");
      Request req;
      req.cutoff = cutoff;
      LpBasis none;
      const Result r = ds.solveFromBasis(none, req);
      const std::string tag = "tight-cutoff-A cutoff=" + fmt(cutoff);
      if (cutoff > -5.05) {
        check(r.status != Status::kCutoff, tag + ": Cutoff above the LP optimum -5.05 (bound " +
                                                  fmt(r.objective) + ")");
        if (r.status == Status::kOptimal)
          check(std::fabs(r.objective + 5.05) <= 1e-9 * 6.05, tag + ": objective " + fmt(r.objective));
      } else if (r.status == Status::kCutoff) {
        const double L = lagrangeCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
        check(L > cutoff && r.objective > cutoff, tag + ": uncertified Cutoff L=" + fmt(L));
      }
    }
  }
  int cutoffClaims = 0;
  for (int k : {1, 2, 3}) {
    const double opt = -10.0 * k;
    for (int side : {-1, 1}) {
      Dense A{k, k, std::vector<double>(size_t(k * k), 0.0)};
      for (int j = 0; j < k; ++j) A.at(j, j) = 1;
      LpModel md = toModel(A, std::vector<double>(size_t(k), -1.0), std::vector<double>(size_t(k), 0.0),
                           std::vector<double>(size_t(k), 5.0), std::vector<double>(size_t(k), -inf),
                           std::vector<double>(size_t(k), 10.0));
      DualSimplex ds;
      ds.testHooks().overrides.dualPhase1 = 0;  // forces the C3 shift path this case tests
      check(ds.load(md), "tight-cutoff-B load");
      Request req;
      LpBasis none;
      ds.solveFromBasis(none, req);
      Edits ed;
      for (int j = 0; j < k; ++j) {
        ed.cols.push_back({j, 0.0, inf});
        md.col_upper[size_t(j)] = inf;
      }
      Request wreq;
      wreq.cutoff = opt + side * 1e-9 * (1 + std::fabs(opt));
      const Result r = ds.solve(ed, wreq);
      const std::string tag = "tight-cutoff-B k=" + std::to_string(k) + " side=" + std::to_string(side);
      check(ds.counters().costShifts > 0, tag + ": no cost shift was forced");
      if (r.status == Status::kCutoff) {
        ++cutoffClaims;
        check(side < 0, tag + ": Cutoff above the LP optimum (bound " + fmt(r.objective) + ")");
        const double L = lagrangeCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
        check(L > wreq.cutoff && r.objective > wreq.cutoff && r.objective <= opt + 1e-9,
              tag + ": uncertified Cutoff L=" + fmt(L) + " bound " + fmt(r.objective));
      } else if (r.status == Status::kOptimal) {
        check(std::fabs(r.objective - opt) <= 1e-9 * (1 + std::fabs(opt)), tag + ": objective " + fmt(r.objective));
      } else {
        check(r.status == Status::kUnreliable, tag + ": status " + statusName(r.status));
      }
    }
  }
  std::cout << "tight-cutoff: part B cutoff claims=" << cutoffClaims << '\n';
}

}  // namespace beers_lp_dual_simplex_test
