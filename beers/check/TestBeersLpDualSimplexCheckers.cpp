// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The checkers part of beers-test-lp-dual-simplex: the certificate checks
// the other parts rely on, tested themselves.  Each starts from a correct
// engine answer of a small LP, which it must accept, and must refuse the
// answer corrupted in one way:
//  - the duals negated (reduced costs recomputed to stay consistent);
//  - a column 1e-6 beyond its bound;
//  - the objective off c^T x by a relative 1e-5;
//  - the Farkas ray negated;
//  - the primal ray negated, and one ray entry moved by a relative 1e-9
//    (exact and tolerance check);
//  - an Optimal answer claimed Infeasible (no ray);
//  - a cutoff bound raised by a relative 1e-6 above its L(y);
//  - a nonbasic column moved into its interior, the point, the row
//    activities and the objective kept consistent (a feasible point that
//    is not optimal);
//  - a solver-object solve on the HiGHS simplex and one on the engine
//    inside a part, which the part guard counts.
#include "BeersLpDualSimplexTestSupport.hpp"
#include "beers/lp_data/Highs.h"

namespace beers_lp_dual_simplex_test {

namespace {

void refuses(bool accepted, const std::string& what) {
  check(!accepted, "checkers: accepts " + what);
}

}  // namespace

void testCheckers() {
  // An optimal LP: min x1 + x2 + x3, x1 + x2 >= 1, x3 <= 5, 0 <= x <= 10.
  // x3 is nonbasic at its lower bound 0 with reduced cost 1, and row 1 has
  // room for it to move: the interior mutation is a feasible, suboptimal
  // point whose rows and objective stay consistent.
  {
    Dense A{2, 3, {1, 1, 0, 0, 0, 1}};
    const LpModel md = toModel(A, {1, 1, 1}, {0, 0, 0}, {10, 10, 10}, {1, -inf}, {inf, 5});
    const auto& cl = md.col_lower;
    const auto& cu = md.col_upper;
    const auto& rl = md.row_lower;
    const auto& ru = md.row_upper;
    DualSimplex ds;
    check(ds.load(md), "checkers: load");
    const Result r = ds.solveFromBasis(LpBasis(), Request());
    check(r.status == Status::kOptimal && std::fabs(r.objective - 1) <= 1e-12, "checkers: optimum 1");
    const Answer good = exportAnswer(ds);
    const Kkt k0 = kktCheck(md, cl, cu, rl, ru, good);
    check(k0.ok() && objectiveIsCx(k0, r.objective), "checkers: the correct answer is accepted " + k0.str());
    check(good.basis.col_status[2] == LpBasisStatus::kLower && std::fabs(good.d[2] - 1) <= 1e-12,
          "checkers: x3 nonbasic at its lower bound with reduced cost 1");
    {  // duals negated, reduced costs recomputed
      Answer a = good;
      for (double& v : a.y) v = -v;
      for (int j = 0; j < md.num_col; ++j) {
        double dj = md.col_cost[size_t(j)];
        for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e)
          dj -= md.a_value[size_t(e)] * a.y[size_t(md.a_index[size_t(e)])];
        a.d[size_t(j)] = dj;
      }
      refuses(kktCheck(md, cl, cu, rl, ru, a).ok(), "negated duals");
    }
    {  // a column 1e-6 beyond its upper bound
      Answer a = good;
      a.x[2] = cu[2] + 1e-6;
      a.s[1] = a.x[2];
      refuses(kktCheck(md, cl, cu, rl, ru, a).ok(), "a column beyond its bound");
    }
    // the objective off c^T x
    refuses(objectiveIsCx(k0, r.objective + 1e-5 * (1 + std::fabs(r.objective))), "an objective off c^T x");
    // an Optimal answer claimed Infeasible: no Farkas ray to prove it
    refuses(farkasCheck(md, cl, cu, rl, ru, ds), "an Infeasible claim without a ray");
    refuses(farkasCheck(md, cl, cu, rl, ru, std::vector<double>(size_t(md.num_row), 0.0)),
            "an Infeasible claim with a zero ray");
    {  // a nonbasic column moved into its interior, consistently
      Answer a = good;
      a.x[2] = 0.5;
      a.s[1] = 0.5;
      const Kkt k = kktCheck(md, cl, cu, rl, ru, a);
      check(k.primal <= 1e-7 && k.dual <= 1e-7 && k.residual <= 1e-7 && k.redcost <= 1e-7,
            "checkers: the interior point is feasible with consistent duals " + k.str());
      check(objectiveIsCx(k, r.objective + 0.5), "checkers: the interior point's objective is consistent");
      refuses(k.ok(), "a nonbasic column in its interior " + k.str());
    }
    // a cutoff bound above its L(y)
    {
      DualSimplex dc;
      dc.load(md);
      Request q;
      q.cutoff = 0.5;
      const Result rc = dc.solveFromBasis(LpBasis(), q);
      check(rc.status == Status::kCutoff || rc.status == Status::kOptimal, "checkers: cutoff solve");
      const double L = lagrangeCheck(md, cl, cu, rl, ru, dc);
      check(boundWithinLagrange(rc.objective, L), "checkers: the correct bound is accepted");
      refuses(boundWithinLagrange(L + 1e-6 * (1 + std::fabs(L)), L), "a bound above its L(y)");
    }
  }
  // An infeasible LP: x1 + x2 >= 3 with x <= 1.
  {
    Dense A{1, 2, {1, 1}};
    const LpModel md = toModel(A, {1, 1}, {0, 0}, {1, 1}, {3}, {inf});
    DualSimplex ds;
    check(ds.load(md), "checkers: load infeasible");
    const Result r = ds.solveFromBasis(LpBasis(), Request());
    check(r.status == Status::kInfeasible, "checkers: infeasible");
    LpSparseVector ray;
    check(ds.farkasRay(ray), "checkers: Farkas ray");
    std::vector<double> w(size_t(md.num_row), 0.0);
    for (LpIndex k = 0; k < ray.count; ++k) w[size_t(ray.index[size_t(k)])] = ray.array[size_t(ray.index[size_t(k)])];
    check(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, w),
          "checkers: the correct Farkas ray is accepted");
    for (double& v : w) v = -v;
    refuses(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, w), "a negated Farkas ray");
  }
  // An unbounded LP: min -x1 - x2, x1 - x2 <= 1, x >= 0 (ray (1, 1)).
  {
    Dense A{1, 2, {1, -1}};
    const LpModel md = toModel(A, {-1, -1}, {0, 0}, {inf, inf}, {-inf}, {1});
    DualSimplex ds;
    check(ds.load(md), "checkers: load unbounded");
    Request q;
    q.method = Method::kPrimal;
    const Result r = ds.solveFromBasis(LpBasis(), q);
    check(r.status == Status::kUnbounded, "checkers: unbounded");
    std::vector<double> ray;
    check(ds.primalRay(ray), "checkers: primal ray");
    const Answer a = exportAnswer(ds);
    std::string why;
    check(unboundedCheck(md, a, ray, &why) && unboundedToleranceCheck(md, a.x, ray, &why),
          "checkers: the correct ray is accepted");
    std::vector<double> negated = ray, moved = ray;
    for (double& v : negated) v = -v;
    for (double& v : moved)
      if (v != 0) {
        v *= 1 + 1e-9;
        break;
      }
    refuses(unboundedCheck(md, a, negated, &why), "a negated ray (exact check)");
    refuses(unboundedToleranceCheck(md, a.x, negated, &why), "a negated ray (tolerance check)");
    refuses(unboundedCheck(md, a, moved, &why), "a moved ray entry (exact check)");
    refuses(unboundedToleranceCheck(md, a.x, moved, &why), "a moved ray entry (tolerance check)");
  }
  // The part guard counts a solver-object solve on either simplex solver.
  for (const char* solver : {"highs", "beers-lp"}) {
    LpRouteCounts before;
    lpRouteTallyRead(before);
    Highs h;
    h.setOptionValue("bilevel_simplex_solver", solver);
    h.setOptionValue("output_flag", false);
    h.setOptionValue("presolve", "off");
    HighsLp lp;
    lp.num_col_ = 2;
    lp.num_row_ = 1;
    lp.col_cost_ = {1, 1};
    lp.col_lower_ = {0, 0};
    lp.col_upper_ = {10, 10};
    lp.row_lower_ = {1};
    lp.row_upper_ = {kHighsInf};
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
    lp.a_matrix_.start_ = {0, 1, 2};
    lp.a_matrix_.index_ = {0, 0};
    lp.a_matrix_.value_ = {1, 1};
    h.passModel(lp);
    h.run();
    const ObjectSolves c = objectSolvesSince(before);
    check(std::string(solver) == "highs" ? c.highs > 0 : c.engine > 0,
          std::string("checkers: the part guard counts a solver-object solve on ") + solver);
  }
  // The solves above were the self-test's own: the part guard starts
  // counting after them.
  restartPartGuard();
  std::cout << "checkers: " << "every corruption refused" << '\n';
}

}  // namespace beers_lp_dual_simplex_test
