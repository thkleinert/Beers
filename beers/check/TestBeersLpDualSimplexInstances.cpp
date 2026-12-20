// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The instances part of the Beers LP dual simplex unit tests: check LPs
// with known statuses and optimal objectives (lp_known_optima.txt), each
// solved cold by the engine directly from the slack basis in the
// configuration of an engine that answers alone (standalone, entry
// perturbation, recovery chain, tolerance claims): the dual simplex, and,
// where it gives up, the primal simplex from the slack basis, as the
// solver object's own solve does.  The status must be the known one; an
// Optimal answer passes the KKT check at 1e-7 and its objective agrees
// with the known value to 1e-9 relative (the values carry eleven
// significant digits, so their rounding is below 5e-11 relative); an Infeasible answer's ray passes the Farkas check,
// an Unbounded answer's ray the exact unboundedness check, or, for a
// tolerance claim, the check at the rounding of its rows.
#include "BeersLpDualSimplexTestSupport.hpp"
#include "LpKnownOptima.hpp"
#include "LpRouteTestSupport.hpp"

namespace beers_lp_dual_simplex_test {

void testKnownOptima() {
  const std::vector<beers_test::KnownLp> known = beers_test::readKnownOptima(BEERS_CHECK_KNOWN_OPTIMA);
  check(known.size() >= 20, "known optima: the table is read");
  int optimal = 0, infeasible = 0, unbounded = 0;
  for (const beers_test::KnownLp& k : known) {
    LpModel md;
    if (!beers_test::readCheckLp(k.name, md)) {
      check(false, "known optima " + k.name + ": read");
      continue;
    }
    DualSimplex ds;
    ds.config().certifiedInfeasible = true;
    ds.config().standalone = true;
    ds.config().entryPerturb = true;
    ds.config().perturbColdSolves = true;
    ds.config().recoverDeclines = true;
    std::string why;
    if (!ds.load(md, &why)) {
      check(false, "known optima " + k.name + ": load " + why);
      continue;
    }
    Result r = ds.solveFromBasis(LpBasis(), Request());
    if (r.status == Status::kUnreliable) {
      Request primal;
      primal.method = Method::kPrimal;
      r = ds.solveFromBasis(LpBasis(), primal);
    }
    const std::string tag = "known optima " + k.name + ": " + statusName(r.status) + " " + fmt(r.objective) +
                            " (known " + k.status + (k.status == "optimal" ? " " + fmt(k.objective) : "") + ")";
    std::cout << tag << '\n';
    const std::vector<double>&cl = md.col_lower, &cu = md.col_upper, &rl = md.row_lower, &ru = md.row_upper;
    if (k.status == "optimal") {
      check(r.status == Status::kOptimal, tag + ": status");
      if (r.status != Status::kOptimal) continue;
      ++optimal;
      const Kkt kkt = kktCheck(md, cl, cu, rl, ru, ds);
      check(kkt.ok(1e-7), tag + ": kkt " + kkt.str());
      check(objectiveIsCx(kkt, r.objective), tag + ": objective vs c^T x " + fmt(kkt.objective));
      check(std::fabs(r.objective - k.objective) <= 1e-9 * std::max(1.0, std::fabs(k.objective)), tag + ": objective");
    } else if (k.status == "infeasible") {
      check(r.status == Status::kInfeasible, tag + ": status");
      if (r.status != Status::kInfeasible) continue;
      ++infeasible;
      std::string w;
      {
        const bool ok_ = farkasCheck(md, cl, cu, rl, ru, ds, &w);
        check(ok_, tag + ": farkas certificate " + w);
      }
    } else {
      check(r.status == Status::kUnbounded, tag + ": status");
      if (r.status != Status::kUnbounded) continue;
      ++unbounded;
      // A tolerance claim's ray is checked at the rounding of its rows,
      // any other exactly.
      std::string w;
      if (r.proof == ProofKind::kTolerance) {
        {
          const bool ok_ = unboundedToleranceCheck(md, ds, &w);
          check(ok_, tag + ": unbounded ray at tolerance " + w);
        }
        // The check refuses a wrong ray: one entry moved by a relative 1e-9
        // on a column with an entry in a row with a finite side, and the
        // negated ray.
        std::vector<double> ray, x;
        ds.primalRay(ray);
        ds.getColValues(x);
        int moved = -1;
        for (int j = 0; j < md.num_col && moved < 0; ++j) {
          if (ray[size_t(j)] == 0) continue;
          for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e) {
            const int i = int(md.a_index[size_t(e)]);
            if (md.a_value[size_t(e)] != 0 && (md.row_lower[size_t(i)] > -inf || md.row_upper[size_t(i)] < inf)) {
              moved = j;
              break;
            }
          }
        }
        check(moved >= 0, tag + ": a ray entry on a finite-sided row");
        if (moved >= 0) {
          std::vector<double> wrong = ray;
          wrong[size_t(moved)] *= 1 + 1e-9;
          check(!unboundedToleranceCheck(md, x, wrong, &w), tag + ": the check accepts a moved ray entry");
        }
        std::vector<double> negated = ray;
        for (double& v : negated) v = -v;
        check(!unboundedToleranceCheck(md, x, negated, &w), tag + ": the check accepts the negated ray");
      } else {
        {
          const bool ok_ = unboundedCheck(md, ds, &w);
          check(ok_, tag + ": unbounded certificate " + w);
        }
      }
    }
  }
  std::cout << "known optima: lps=" << known.size() << " optimal=" << optimal << " infeasible=" << infeasible
            << " unbounded=" << unbounded << '\n';
}

}  // namespace beers_lp_dual_simplex_test
