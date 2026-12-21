// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The checkers part of beers-test-lp-dual-simplex: the certificate checks
// the other parts rely on, tested themselves.  Each starts from a correct
// engine answer of a small LP, which it must accept, and must refuse the
// answer corrupted in one way, by the term meant to catch it:
//  - the duals negated (reduced costs recomputed to stay consistent);
//  - a column 1e-6 beyond its bound;
//  - the objective off c^T x by a relative 1e-5;
//  - the Farkas ray negated;
//  - the primal ray negated, and one ray entry moved by a relative 1e-9
//    (exact and tolerance check);
//  - an Optimal answer claimed Infeasible (no ray);
//  - a cutoff bound raised by a relative 1e-6, and the bound against its
//    halved duals' L(y);
//  - a ray of a feasible LP and of an LP infeasible by 1e-12 under the
//    relaxed rule, a nonzero infinite-side entry within its rounding bound
//    under the exact rule (the rounding skip must accept it, a label
//    finding is reported), and one beyond its rounding bound under every
//    label;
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
      const Kkt k = kktCheck(md, cl, cu, rl, ru, a);
      check(k.dual > 1e-7 && k.primal <= 1e-7, "checkers: negated duals refused by the dual term " + k.str());
    }
    {  // a column 1e-6 beyond its upper bound
      Answer a = good;
      a.x[2] = cu[2] + 1e-6;
      a.s[1] = a.x[2];
      const Kkt k = kktCheck(md, cl, cu, rl, ru, a);
      check(k.primal > 1e-7, "checkers: a column beyond its bound refused by the primal term " + k.str());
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
      check(k.atBound > 1e-7, "checkers: a nonbasic column in its interior refused by the at-bound term " + k.str());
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
      // The answer's bound raised by 1e-6, against the L(y) of its duals.
      refuses(boundWithinLagrange(rc.objective + 1e-6 * (1 + std::fabs(rc.objective)), L),
              "a bound raised above its L(y)");
      // The answer's duals halved: their L(y) falls below the bound.
      std::vector<double> y;
      dc.getRowDuals(y);
      for (double& v : y) v *= 0.5;
      refuses(boundWithinLagrange(rc.objective, lagrangeCheck(md, cl, cu, rl, ru, y)),
              "a bound its halved duals do not prove");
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
  // The Farkas check's own rules on hand-made rays.
  {
    // x1 + x2 >= 2 with x <= 1 is feasible (x = (1, 1)): the ray w = -1
    // has margin 0, which the exact rule must refuse.
    Dense A{1, 2, {1, 1}};
    const LpModel feasible = toModel(A, {0, 0}, {0, 0}, {1, 1}, {2}, {inf});
    const std::vector<double> w{-1.0};
    refuses(farkasCheck(feasible, feasible.col_lower, feasible.col_upper, feasible.row_lower, feasible.row_upper, w,
                        nullptr, 0.0),
            "a ray of a feasible LP (exact rule)");
    // With the row at 2 + 1e-12 the LP is infeasible by 1e-12: the exact
    // rule accepts the ray, the tolP-relaxed one refuses it.
    const LpModel tight = toModel(A, {0, 0}, {0, 0}, {1, 1}, {2 + 1e-12}, {inf});
    check(farkasCheck(tight, tight.col_lower, tight.col_upper, tight.row_lower, tight.row_upper, w, nullptr, 0.0),
          "checkers: the exact rule accepts a ray of an LP infeasible by 1e-12");
    refuses(farkasCheck(tight, tight.col_lower, tight.col_upper, tight.row_lower, tight.row_upper, w, nullptr, 1e-7),
            "a ray of an LP infeasible by 1e-12 under the tolP-relaxed rule");
  }
  {
    // 0.1 f + x1 >= 1, -0.3 f + 3 x2 >= 1, f free, x <= 1/4: the ray
    // (-3, -1) gives z_f = -3 * 0.1 + 0.3, 2.8e-17 in exact arithmetic on
    // the stored doubles, within its rounding bound, on the infinite sides
    // of f.  The rounding skip accepts it (a tolerance-labelled ray); the
    // rule for exact and certified claims, every infinite-side entry
    // exactly zero, refuses it.
    Dense A{2, 3, {0.1, 1.0, 0.0, -0.3, 0.0, 3.0}};
    const LpModel md = toModel(A, {0, 0, 0}, {-inf, 0, 0}, {inf, 0.25, 0.25}, {1, 1}, {inf, inf});
    const std::vector<double> w{-3.0, -1.0};
    check(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, w, nullptr, 0.0, true),
          "checkers: the rounding skip accepts an infinite-side entry within its rounding bound");
    refuses(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, w, nullptr, 0.0, false),
            "a nonzero infinite-side entry under the exact rule");
  }
  {
    // x1 + x2 + 1e-10 f >= 3, f free, x <= 1: the ray w = -1 has z_f =
    // -1e-10 on an infinite side, far beyond its rounding bound: refused
    // under every label (rounding skip, exact rule, exact rule with label
    // findings reported).
    Dense A{1, 3, {1.0, 1.0, 1e-10}};
    const LpModel md = toModel(A, {0, 0, 0}, {0, 0, -inf}, {1, 1, inf}, {3}, {inf});
    const std::vector<double> w{-1.0};
    bool mislabelled = false;
    refuses(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, w, nullptr, 1e-7, true),
            "an infinite-side entry beyond its rounding bound (rounding skip)");
    refuses(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, w, nullptr, 0.0, false),
            "an infinite-side entry beyond its rounding bound (exact rule)");
    refuses(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, w, nullptr, 0.0, false,
                        &mislabelled),
            "an infinite-side entry beyond its rounding bound (label findings reported)");
    check(!mislabelled, "checkers: an entry beyond its rounding bound is no label finding");
  }
  {
    // The 2.8e-17 entry of the rounding-skip LP above under a certified or
    // exact label: skipped and reported as a label finding.
    Dense A{2, 3, {0.1, 1.0, 0.0, -0.3, 0.0, 3.0}};
    const LpModel md = toModel(A, {0, 0, 0}, {-inf, 0, 0}, {inf, 0.25, 0.25}, {1, 1}, {inf, inf});
    bool mislabelled = false;
    check(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, {-3.0, -1.0}, nullptr, 0.0, false,
                      &mislabelled) &&
              mislabelled,
          "checkers: an entry within its rounding bound under an exact label is a label finding");
  }
  {
    // An entry whose sign the check's own evaluation leaves unresolved, on
    // a column with one infinite bound: the column and ray of a certified
    // claim of the random fuzz (13 entries, 4 of them with w_i != 0).  z =
    // w^T a is 7.8e-21 in exact arithmetic, below the rounding of its long
    // double evaluation; its exact sign (+) pairs it with the lower bound.
    // Each row's bound on the side its w_i pairs with is -1 (w_i > 0: the
    // upper bound) or 1, so the ray proves infeasibility once z is placed.
    const std::vector<double> a{0x1.47ae147ae147bp-4,  -0x1.a36e2eb1c432dp-12, 0x1.4f8b588e368f1p-16,
                                0x1.a36e2eb1c432dp-14, -0x1.8p+1,              -0x1.5ep+9,
                                -0x1.0c6f7a0b5ed8ep-17, 0x1.3333333333333p-1,  0x1.797cc39ffd60fp-14,
                                -0x1.cp+2,             0x1.a36e2eb1c432dp-13,  -0x1.9p+8,
                                -0x1.0c6f7a0b5ed8ep-18};
    const std::vector<double> w{0.0, 0x1.7785078d78f01p+2, 0.0, 0x1.17c6dbf2cd205p+6, 0.0, 0.0, 0x1.e99c00e8e6f8ap+8,
                                -0x1.3f2e4ac1a7278p-10, 0.0, 0.0, 0.0, 0.0, 0.0};
    const int m = int(a.size());
    std::vector<double> rl(size_t(m), -inf), ru(size_t(m), inf);
    for (int i = 0; i < m; ++i) {
      if (w[size_t(i)] > 0) ru[size_t(i)] = -1;
      if (w[size_t(i)] < 0) rl[size_t(i)] = 1;
    }
    for (const double lower : {0.0, 5.0}) {
      // [lower, inf): the exact sign names the finite side, which is
      // charged; a certified claim is accepted and no label finding.
      Dense A{m, 1, a};
      const LpModel md = toModel(A, {0}, {lower}, {inf}, rl, ru);
      bool mislabelled = true;
      check(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, w, nullptr, 1e-7, false,
                        &mislabelled) &&
                !mislabelled,
            "checkers: an unresolved entry whose exact sign names a finite side is charged, no label finding");
    }
    {
      // (-inf, 0]: the exact sign names the infinite lower side.  Refused
      // under the exact rule, a label finding when findings are reported,
      // accepted by the rounding skip (within its rounding bound).
      Dense A{m, 1, a};
      const LpModel md = toModel(A, {0}, {-inf}, {0}, rl, ru);
      for (const double relax : {0.0, 1e-7})
        refuses(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, w, nullptr, relax, false),
                "an unresolved entry whose exact sign names an infinite side (exact rule)");
      bool mislabelled = false;
      check(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, w, nullptr, 1e-7, false,
                        &mislabelled) &&
                mislabelled,
            "checkers: an unresolved entry whose exact sign names an infinite side is a label finding");
      check(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, w, nullptr, 1e-7, true),
            "checkers: the rounding skip accepts an unresolved entry on an infinite side");
    }
    {
      // A free column: the nonzero entry lies on an infinite side whatever
      // its sign; refused under the exact rule.
      Dense A{m, 1, a};
      const LpModel md = toModel(A, {0}, {-inf}, {inf}, rl, ru);
      for (const double relax : {0.0, 1e-7})
        refuses(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, w, nullptr, relax, false),
                "a tiny nonzero entry on a free column (exact rule)");
    }
  }
  {
    // x <= -1, -x <= -1, x free: the ray (1, 1) has z_x = 1 - 1, exactly
    // zero on a column with both sides infinite: skipped, no label finding.
    Dense A{2, 1, {1.0, -1.0}};
    const LpModel md = toModel(A, {0}, {-inf}, {inf}, {-inf, -inf}, {-1, -1});
    bool mislabelled = true;
    check(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, {1.0, 1.0}, nullptr, 1e-7, false,
                      &mislabelled) &&
              !mislabelled,
          "checkers: an exactly zero entry on infinite sides is skipped, no label finding");
  }
  {
    // Feasible LPs (x = y = 1e160; x = 1e200) whose rays have an entry
    // with a product below the range of the exact sign: x - y <= 0,
    // -x + y <= 0, 1e-160 x >= 1, x, y >= 0, w = (1, 1, -1e-160): z_x =
    // -1e-320 on the infinite upper side of x.  1e-200 x >= 1, x free, w =
    // -1e-200: z_x = -1e-400, a product that underflows in double.  Both
    // refused under every rule.
    {
      Dense A{3, 2, {1.0, -1.0, -1.0, 1.0, 1e-160, 0.0}};
      const LpModel md = toModel(A, {0, 0}, {0, 0}, {inf, inf}, {-inf, -inf, 1}, {0, 0, inf});
      const std::vector<double> w{1.0, 1.0, -1e-160};
      for (const double relax : {0.0, 1e-7})
        for (const bool skip : {false, true})
          refuses(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, w, nullptr, relax, skip),
                  "a ray whose entry has a product below the exact sign's range");
    }
    {
      Dense A{1, 1, {1e-200}};
      const LpModel md = toModel(A, {0}, {-inf}, {inf}, {1}, {inf});
      const std::vector<double> w{-1e-200};
      for (const double relax : {0.0, 1e-7})
        for (const bool skip : {false, true})
          refuses(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, w, nullptr, relax, skip),
                  "a ray whose entry underflows in double");
    }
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
