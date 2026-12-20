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
// with the known value to 1e-8 relative (the values carry eight to eleven
// significant digits); an Infeasible answer's ray passes the Farkas check,
// an Unbounded answer's ray the exact unboundedness check, or, for a
// tolerance claim, the check at the rounding of its rows.
#include "BeersLpDualSimplexTestSupport.hpp"
#include "LpKnownOptima.hpp"
#include "LpRouteTestSupport.hpp"

namespace beers_lp_dual_simplex_test {

void testKnownOptima() {
  const std::vector<beers_test::KnownLp> known = beers_test::readKnownOptima(BEERS_CHECK_KNOWN_OPTIMA);
  check(known.size() >= 15, "known optima: the table is read");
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
      check(std::fabs(r.objective - k.objective) <= 1e-8 * std::max(1.0, std::fabs(k.objective)), tag + ": objective");
    } else if (k.status == "infeasible") {
      check(r.status == Status::kInfeasible, tag + ": status");
      if (r.status != Status::kInfeasible) continue;
      ++infeasible;
      std::string w;
      check(farkasCheck(md, cl, cu, rl, ru, ds, &w), tag + ": farkas certificate " + w);
    } else {
      check(r.status == Status::kUnbounded, tag + ": status");
      if (r.status != Status::kUnbounded) continue;
      ++unbounded;
      // A tolerance claim's ray is checked at the rounding of its rows,
      // any other exactly.
      std::string w;
      if (r.proof == ProofKind::kTolerance)
        check(unboundedToleranceCheck(md, ds, &w), tag + ": unbounded ray at tolerance " + w);
      else
        check(unboundedCheck(md, ds, &w), tag + ": unbounded certificate " + w);
    }
  }
  std::cout << "known optima: lps=" << known.size() << " optimal=" << optimal << " infeasible=" << infeasible
            << " unbounded=" << unbounded << '\n';
}

}  // namespace beers_lp_dual_simplex_test
