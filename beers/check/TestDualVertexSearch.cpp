// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The dual-vertex search (DualVertexSearch, dual_vertex_search.h)
///         from a given point on small hand-built models, and the gates of
///         its driver (DvsDriver, dvs_driver.h): the seeded lane, the
///         root-LP lane and the no-point fallback.
///
///         The engine is entered through its own entry points: run() for a
///         seeded walk from a bilevel-feasible KKT point, run_relax() for a
///         walk from an arbitrary point (the root LP point) with the
///         feasibility phase.  Every walk runs in deterministic effort
///         (Params::det), so its budget is simplex work and no decision
///         reads the clock.  The models and their bilevel optima are
///         derived in HeuristicTestModels.hpp: Bard's example (optimum -12
///         at x = 4, y = 4; the R1 vertex of D gives -7 at x = 1, y = 2),
///         the tent (optimum -5 at x = 2, y = 1, its other vertex of D has
///         an infeasible pinned LP) and the tent with U1 at 0.9 (no
///         bilevel-feasible point).
///
///         Each stop rule of the walk is checked on both sides of its
///         boundary: the side that stops at the start vertex of Bard's
///         seeded walk (-7) and the side that takes the one improving
///         pivot to -12.
// -----------------------------------------------------------------------------

#define CATCH_CONFIG_MAIN
#include <cmath>
#include <cstring>
#include <deque>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include <beers/core/candidate_injector.h>
#include <beers/core/dual_vertex_search.h>
#include <beers/core/dvs_driver.h>
#include <beers/core/heuristic_budget.h>
#include <beers/core/heuristic_driver_context.h>
#include <beers/core/heuristic_engine_state.h>
#include <beers/core/heuristic_facts.h>
#include <beers/core/heuristic_latches.h>
#include <beers/core/heuristic_options.h>
#include <beers/core/heuristic_report.h>
#include <beers/core/heuristic_results.h>
#include <beers/core/kkt_model.h>
#include <beers/core/padm_driver.h>
#include <beers/padm/padm_heuristic.h>
#include <beers/padm/padm_reformulation.h>
#include <beers/util/det_effort.hpp>

#include "HeuristicTestModels.hpp"
#include "beers/lp_data/Highs.h"
#include "catch.hpp"

namespace {

using beers::core::DualVertexSearch;
using beers::core::KktModel;
using Params = DualVertexSearch::Params;
using Point = std::vector<double>;
namespace models = heuristic_test_models;

constexpr double kTol = 1e-7;

// KKT columns of Bard's example and of the tent.
enum BardCol { kX = 0, kY = 1, kL0 = 2, kL1 = 3, kL2 = 4, kL3 = 5, kMuY = 6 };
enum TentCol { kTX = 0, kTY = 1, kT1 = 2, kT2 = 3, kTMu = 4 };

const KktModel& bard() {
  static const auto kkt =
      models::build_kkt("bard", models::bard_mps(), models::bard_aux());
  return kkt->model();
}
const KktModel& bard_int() {
  static const auto kkt =
      models::build_kkt("bardint", models::bard_int_mps(), models::bard_aux(),
                        beers::core::RelaxationMode::MIP_LP);
  return kkt->model();
}
const KktModel& tent() {
  static const auto kkt =
      models::build_kkt("tent", models::tent_mps("1.5"), models::tent_aux());
  return kkt->model();
}
const KktModel& tent_nofeas() {
  static const auto kkt =
      models::build_kkt("tent09", models::tent_mps("0.9"), models::tent_aux());
  return kkt->model();
}

// Bard: the R1 vertex point (x = 1, y = 2, lambda_0 = 1) and the high-point
// relaxation optimum (x = 3, y = 6) with zero duals.
Point bard_r1_vertex() { return {1, 2, 1, 0, 0, 0, 0}; }
Point bard_hpr_optimum() { return {3, 6, 0, 0, 0, 0, 0}; }

// A walk with every budget out of the way: deterministic effort, caps and
// windows far above what the walks on these models spend.
Params roomy() {
  Params p;
  p.det = true;
  p.ticks_per_sec = 2.1e8;
  p.time_cap = 1e3;
  p.dry_secs = 1e3;
  return p;
}

struct Walk {
  bool improved = false;
  DualVertexSearch::Stats stats;
  Point best;
  double best_obj = 0;
};

// One walk on a fresh engine (`z_obj` < inf: run(); otherwise run_relax()).
Walk walk(const KktModel& kkt, const Point& z, double z_obj,
          const Params& p, const Point* lb = nullptr,
          const Point* ub = nullptr) {
  const auto v = kkt.heuristic_view();
  DualVertexSearch dvs(kkt.kkt_model(), v.first_dual_var_idx,
                       v.data.num_ll_duals(), lb, ub);
  REQUIRE(dvs.ok());
  Walk w;
  w.improved = z_obj < kHighsInf ? dvs.run(z, z_obj, p) : dvs.run_relax(z, p);
  w.stats = dvs.stats();
  w.best = dvs.best_full();
  w.best_obj = dvs.best_obj();
  return w;
}

bool result_is(const Walk& w, const char* r) {
  return std::strcmp(w.stats.result, r) == 0;
}

// Bilevel feasible in KKT terms: every row of the KKT model (primal rows
// and stationarity) and every column box holds, and each complementarity
// pair has one side at zero.
bool kkt_feasible(const KktModel& kkt, const Point& z) {
  HighsLp lp = kkt.kkt_model().getLp();
  lp.a_matrix_.ensureColwise();
  if ((HighsInt)z.size() != lp.num_col_) return false;
  std::vector<double> act(lp.num_row_, 0.0);
  for (HighsInt j = 0; j < lp.num_col_; ++j) {
    if (z[j] < lp.col_lower_[j] - kTol || z[j] > lp.col_upper_[j] + kTol)
      return false;
    for (HighsInt p = lp.a_matrix_.start_[j]; p < lp.a_matrix_.start_[j + 1];
         ++p)
      act[lp.a_matrix_.index_[p]] += lp.a_matrix_.value_[p] * z[j];
  }
  for (HighsInt i = 0; i < lp.num_row_; ++i)
    if (act[i] < lp.row_lower_[i] - kTol || act[i] > lp.row_upper_[i] + kTol)
      return false;
  for (const auto& p : lp.bilevel_.pairs) {
    const double r = p.at_upper ? p.bound_val - z[p.first]
                                : z[p.first] - p.bound_val;
    if (std::fabs(r) > kTol && std::fabs(z[p.second]) > kTol) return false;
  }
  for (const auto& p : lp.bilevel_.row_pairs) {
    const double r = p.at_upper ? p.bound_val - act[p.first]
                                : act[p.first] - p.bound_val;
    if (std::fabs(r) > kTol && std::fabs(z[p.second]) > kTol) return false;
  }
  return true;
}

// The bilevel optimum of Bard's example as a KKT point: x = 4, y = 4, R4
// tight with lambda_3 = 1/2 (R3 is tight too; its dual stays 0).
void require_bard_optimum(const Walk& w) {
  REQUIRE(w.best.size() == 7);
  CHECK(w.best_obj == Approx(-12.0).margin(1e-9));
  CHECK(w.best[kX] == Approx(4.0).margin(1e-9));
  CHECK(w.best[kY] == Approx(4.0).margin(1e-9));
  CHECK(kkt_feasible(bard(), w.best));
}

}  // namespace

// ---------------------------------------------------------------------------
// The two entry points: the seeded walk and the walk from the root LP point.
// ---------------------------------------------------------------------------

TEST_CASE("root-lp-walk-starts-at-the-min-gap-vertex", "[dvs]") {
  // From the high-point relaxation optimum (3, 6) the primal-side residuals
  // are R1: 6, R2: 0, R3: 0, R4: 7, y >= 0: 6.  The vertices of D cost
  // 6 * 1 (lambda_0), 7 * 1/2 = 3.5 (lambda_3) and 6 * 1 (mu_y), so the walk
  // starts at lambda_3, whose pinned LP is the bilevel optimum.
  const Walk w = walk(bard(), bard_hpr_optimum(), kHighsInf, roomy());
  REQUIRE(w.improved);
  require_bard_optimum(w);
  CHECK(w.stats.start_obj == Approx(-12.0).margin(1e-9));
  CHECK(w.best[kL3] == Approx(0.5).margin(1e-9));
  // the start pattern is feasible: no feasibility phase
  CHECK(w.stats.feas_lps == 0);
  CHECK(w.stats.t_feas >= 0.0);
}

TEST_CASE("seeded-walk-pivots-to-the-better-vertex", "[dvs]") {
  // From the R1 vertex point (-7) one pivot on D (lambda_3 enters,
  // lambda_0 leaves) reaches the optimum; the third vertex (mu_y) has an
  // infeasible pinned LP and every other move is a ray, so the walk ends
  // stuck.
  const Walk w = walk(bard(), bard_r1_vertex(), -7.0, roomy());
  REQUIRE(w.improved);
  require_bard_optimum(w);
  CHECK(w.stats.start_obj == Approx(-7.0).margin(1e-9));
  CHECK(w.stats.moves == 1);
  CHECK(w.stats.improving == 1);
  CHECK(result_is(w, "stuck"));
  // t_feas means time to feasibility, which a seeded walk never reports
  CHECK(w.stats.t_feas == -1.0);
}

TEST_CASE("seeded-walk-reports-no-improvement-at-the-optimum", "[dvs]") {
  // Seeded at the optimum itself: the point comes back, run() says false.
  const Walk w = walk(bard(), {4, 4, 0, 0, 0, 0.5, 0}, -12.0, roomy());
  CHECK_FALSE(w.improved);
  require_bard_optimum(w);
}

TEST_CASE("seeded-walk-refuses-an-infeasible-start", "[dvs]") {
  // Tent, from (0.6, 1.5): residuals T1 0.1, T2 0.9, so the start vertex is
  // lambda_0 (T1 tight), whose pinned LP needs x <= 0.5 against U2.  The
  // seeded walk has no feasibility phase.
  const Walk w = walk(tent(), {0.6, 1.5, 0, 0, 0}, 0.0, roomy());
  CHECK_FALSE(w.improved);
  CHECK(result_is(w, "start-infeasible"));
  CHECK(w.best.empty());
}

TEST_CASE("root-lp-walk-reaches-feasibility-through-the-gap-phase", "[dvs]") {
  // The same start through run_relax.  The elastic gap of the lambda_0
  // pattern is the T1 residual 1 + x - y, smallest at x = 1.5, y = 1.5
  // (U2 and U1): 1.  The phase pivots to lambda_1 (gap 0), whose pinned LP
  // is the optimum x = 2, y = 1, F = -5.
  const Walk w = walk(tent(), {0.6, 1.5, 0, 0, 0}, kHighsInf, roomy());
  REQUIRE(w.improved);
  REQUIRE(w.best.size() == 5);
  CHECK(w.best_obj == Approx(-5.0).margin(1e-9));
  CHECK(w.best[kTX] == Approx(2.0).margin(1e-9));
  CHECK(w.best[kTY] == Approx(1.0).margin(1e-9));
  CHECK(w.best[kT2] == Approx(1.0).margin(1e-9));
  CHECK(kkt_feasible(tent(), w.best));
  CHECK(w.stats.start_obj >= kHighsInf);
  CHECK(w.stats.start_gap == Approx(1.0).margin(1e-9));
  CHECK(w.stats.feas_moves == 1);
  CHECK(w.stats.feas_lps >= 1);
  CHECK(w.stats.t_feas >= 0.0);
}

TEST_CASE("root-lp-walk-without-a-bilevel-feasible-point", "[dvs]") {
  // Tent with U1 at 0.9: both vertices of D have an infeasible pinned LP,
  // the gap phase visits both and stops with nothing.
  const Walk w = walk(tent_nofeas(), {1.5, 0, 0, 0, 0}, kHighsInf, roomy());
  CHECK_FALSE(w.improved);
  CHECK(w.best.empty());
  CHECK(result_is(w, "stuck-nofeas"));
  CHECK(w.stats.t_feas == -1.0);
}

TEST_CASE("presolved-cold-start-of-the-fallback-reaches-the-optimum",
          "[dvs]") {
  // The no-point fallback's settings: start presolve and the IPM dual
  // start (the latter only where the walk's LPs are not on the engine).
  Params p = roomy();
  p.start_presolve = true;
  p.dstart_ipm = true;
  const Walk w = walk(bard(), bard_hpr_optimum(), kHighsInf, p);
  REQUIRE(w.improved);
  require_bard_optimum(w);
  CHECK(w.stats.start_obj == Approx(-12.0).margin(1e-9));
}

TEST_CASE("point-of-the-wrong-size-is-unsupported", "[dvs]") {
  const Walk w = walk(bard(), {3, 6}, kHighsInf, roomy());
  CHECK_FALSE(w.improved);
  CHECK(result_is(w, "unsupported"));
  CHECK(w.best.empty());
}

TEST_CASE("effective-bounds-replace-the-model-box", "[dvs]") {
  // x <= 3.5 in the effective box: the R4 branch ends at x = 3.5,
  // y = 3.25, F = 8 - 17.5 = -9.5.
  const auto& lp = bard().kkt_model().getLp();
  Point lb = lp.col_lower_, ub = lp.col_upper_;
  ub[kX] = 3.5;
  const Walk w = walk(bard(), bard_hpr_optimum(), kHighsInf, roomy(), &lb, &ub);
  REQUIRE(w.improved);
  CHECK(w.best_obj == Approx(-9.5).margin(1e-9));
  CHECK(w.best[kX] == Approx(3.5).margin(1e-9));
  CHECK(w.best[kY] == Approx(3.25).margin(1e-9));
}

// ---------------------------------------------------------------------------
// Integer columns: fixed at the start point's rounded value for the run.
// ---------------------------------------------------------------------------

TEST_CASE("integer-leader-is-fixed-at-the-rounded-start", "[dvs]") {
  // Integer x, start x = 1.4: x is fixed at 1 for the whole run.  At x = 1
  // the R1 pattern gives y = 2, F = -7, and the R4 pattern needs
  // y = (3 - 4)/2 < 0: the walk cannot leave -7.
  const Walk w = walk(bard_int(), {1.4, 1.6, 1, 0, 0, 0, 0}, kHighsInf,
                      roomy());
  REQUIRE(w.improved);
  CHECK(w.stats.int_fixed == 1);
  CHECK(w.best_obj == Approx(-7.0).margin(1e-9));
  CHECK(w.best[kX] == 1.0);
  CHECK(w.best[kY] == Approx(2.0).margin(1e-9));
}

TEST_CASE("integer-box-without-an-integer-stops-the-run", "[dvs]") {
  // Effective box x in [1.2, 1.8]: ceil(1.2) > floor(1.8).
  const auto& lp = bard_int().kkt_model().getLp();
  Point lb = lp.col_lower_, ub = lp.col_upper_;
  lb[kX] = 1.2;
  ub[kX] = 1.8;
  const Walk w = walk(bard_int(), {1.4, 1.6, 1, 0, 0, 0, 0}, kHighsInf,
                      roomy(), &lb, &ub);
  CHECK_FALSE(w.improved);
  CHECK(result_is(w, "int-empty-box"));
  // a lower bound within 1e-9 above an integer still holds it, one beyond
  // does not
  lb[kX] = 1.0 + 0.9e-9;
  const Walk w2 = walk(bard_int(), {1.4, 1.6, 1, 0, 0, 0, 0}, kHighsInf,
                       roomy(), &lb, &ub);
  CHECK(w2.improved);
  CHECK(w2.best[kX] == 1.0);
  lb[kX] = 1.0 + 1.1e-9;
  const Walk w3 = walk(bard_int(), {1.4, 1.6, 1, 0, 0, 0, 0}, kHighsInf,
                       roomy(), &lb, &ub);
  CHECK(result_is(w3, "int-empty-box"));
}

// ---------------------------------------------------------------------------
// Stop rules, each on both sides of its boundary (Bard, seeded from -7).
// ---------------------------------------------------------------------------

TEST_CASE("iteration-limit", "[dvs][stop]") {
  Params p = roomy();
  p.max_iter = 0;
  Walk w = walk(bard(), bard_r1_vertex(), -7.0, p);
  CHECK(result_is(w, "iter-limit"));
  CHECK(w.stats.iters == 0);
  CHECK_FALSE(w.improved);
  CHECK(w.best_obj == Approx(-7.0).margin(1e-9));
  p.max_iter = 1;
  w = walk(bard(), bard_r1_vertex(), -7.0, p);
  CHECK(result_is(w, "iter-limit"));
  CHECK(w.stats.iters == 1);
  CHECK(w.improved);
  CHECK(w.best_obj == Approx(-12.0).margin(1e-9));
  p.max_iter = 2;
  w = walk(bard(), bard_r1_vertex(), -7.0, p);
  CHECK(result_is(w, "stuck"));
}

TEST_CASE("patience", "[dvs][stop]") {
  // tabu = moves allowed without a new global best: none at 0.
  Params p = roomy();
  p.tabu = 0;
  Walk w = walk(bard(), bard_r1_vertex(), -7.0, p);
  CHECK(result_is(w, "patience"));
  CHECK(w.stats.moves == 0);
  CHECK_FALSE(w.improved);
  p.tabu = 1;
  w = walk(bard(), bard_r1_vertex(), -7.0, p);
  CHECK(w.stats.moves == 1);
  CHECK(w.improved);
  CHECK(w.best_obj == Approx(-12.0).margin(1e-9));
}

TEST_CASE("constant-dry-window", "[dvs][stop]") {
  // The dry clock starts with the walk, at the start vertex: a zero window
  // is spent before the first iteration, the smallest positive one is not
  // (it is spent by the first FTRAN of that iteration).
  Params p = roomy();
  p.dry_secs = 0.0;
  Walk w = walk(bard(), bard_r1_vertex(), -7.0, p);
  CHECK(result_is(w, "dry"));
  CHECK(w.stats.iters == 0);
  CHECK_FALSE(w.improved);
  p.dry_secs = std::numeric_limits<double>::denorm_min();
  w = walk(bard(), bard_r1_vertex(), -7.0, p);
  CHECK(result_is(w, "dry"));
  CHECK(w.stats.iters == 1);
}

TEST_CASE("relative-dry-window", "[dvs][stop]") {
  // window = min(dry_secs, max(dry_min, dry_rel * t_best)), t_best the
  // effort of the start solves here.  A window below one FTRAN's effort
  // ends the first iteration dry before the improving neighbour is
  // evaluated (-7); a window of 1e3 effort seconds lets the walk pivot to
  // -12 and end stuck.  t_best is orders of magnitude away from both.
  Params p = roomy();
  p.dry_min = 0.0;
  p.dry_rel = 1e-12;
  Walk w = walk(bard(), bard_r1_vertex(), -7.0, p);
  CHECK(result_is(w, "dry"));
  CHECK(w.best_obj == Approx(-7.0).margin(1e-9));
  // the relative window grows with t_best up to dry_secs
  p.dry_rel = 1e12;
  w = walk(bard(), bard_r1_vertex(), -7.0, p);
  CHECK(result_is(w, "stuck"));
  CHECK(w.best_obj == Approx(-12.0).margin(1e-9));
  // floored at dry_min
  p.dry_rel = 1e-12;
  p.dry_min = 1e3;
  CHECK(result_is(walk(bard(), bard_r1_vertex(), -7.0, p), "stuck"));
  // capped at dry_secs
  p.dry_rel = 1e12;
  p.dry_min = 0.0;
  p.dry_secs = 1e-18;
  CHECK(result_is(walk(bard(), bard_r1_vertex(), -7.0, p), "dry"));
}

TEST_CASE("stop-objective-absolute-gap", "[dvs][stop]") {
  // -7 - (-12) = 5: within an absolute gap of 5 the start vertex already
  // counts as at the bound.
  Params p = roomy();
  p.stop_obj = -12.0;
  p.stop_tol.abs_gap = 5.0 + 1e-7;
  Walk w = walk(bard(), bard_r1_vertex(), -7.0, p);
  CHECK(result_is(w, "bound"));
  CHECK(w.stats.iters == 0);
  CHECK_FALSE(w.improved);
  p.stop_tol.abs_gap = 5.0 - 1e-7;
  w = walk(bard(), bard_r1_vertex(), -7.0, p);
  CHECK(result_is(w, "bound"));
  CHECK(w.stats.iters == 1);
  CHECK(w.best_obj == Approx(-12.0).margin(1e-9));
}

TEST_CASE("stop-objective-relative-gap", "[dvs][stop]") {
  // -7 - (-10.5) = 3.5 = 0.5 * |-7|.
  Params p = roomy();
  p.stop_obj = -10.5;
  p.stop_tol.rel_gap = 0.5 + 1e-9;
  Walk w = walk(bard(), bard_r1_vertex(), -7.0, p);
  CHECK(result_is(w, "bound"));
  CHECK(w.stats.iters == 0);
  p.stop_tol.rel_gap = 0.5 - 1e-9;
  w = walk(bard(), bard_r1_vertex(), -7.0, p);
  CHECK(result_is(w, "bound"));
  CHECK(w.best_obj == Approx(-12.0).margin(1e-9));
}

TEST_CASE("stop-objective-without-a-gap", "[dvs][stop]") {
  // With both gaps 0 the bound is reached within 1e-9 * max(1, |stop_obj|)
  // (7e-9 here).
  Params p = roomy();
  p.stop_obj = -7.0 - 5e-9;
  Walk w = walk(bard(), bard_r1_vertex(), -7.0, p);
  CHECK(result_is(w, "bound"));
  CHECK(w.stats.iters == 0);
  p.stop_obj = -7.0 - 1e-8;
  w = walk(bard(), bard_r1_vertex(), -7.0, p);
  CHECK(w.stats.iters >= 1);
  CHECK(w.best_obj == Approx(-12.0).margin(1e-9));
  // no stop objective: the walk never stops at a bound
  p.stop_obj = -1e300;
  CHECK(result_is(walk(bard(), bard_r1_vertex(), -7.0, p), "stuck"));
}

TEST_CASE("effort-cap", "[dvs][stop]") {
  // E0, the effort of the start solves, is what a walk with max_iter = 0
  // reports.  A cap of exactly E0 is spent before the first iteration; the
  // next double above it is not.  The start solves run under work limits
  // from the cap, which do not bind at E0.
  Params p = roomy();
  p.max_iter = 0;
  const double e0 = walk(bard(), bard_r1_vertex(), -7.0, p).stats.effort;
  REQUIRE(e0 > 0.0);
  p = roomy();
  p.time_cap = e0;
  Walk w = walk(bard(), bard_r1_vertex(), -7.0, p);
  CHECK(result_is(w, "time"));
  CHECK(w.stats.iters == 0);
  CHECK(w.stats.effort == e0);
  p.time_cap = std::nextafter(e0, 1.0);
  w = walk(bard(), bard_r1_vertex(), -7.0, p);
  CHECK(w.stats.iters == 1);
}

TEST_CASE("effort-cap-in-the-gap-phase", "[dvs][stop]") {
  Params p = roomy();
  p.max_iter = 0;
  const Point z = {0.6, 1.5, 0, 0, 0};
  const double e0 = walk(tent(), z, kHighsInf, p).stats.effort;
  REQUIRE(e0 > 0.0);
  p = roomy();
  p.time_cap = e0;
  Walk w = walk(tent(), z, kHighsInf, p);
  CHECK(result_is(w, "time-nofeas"));
  CHECK_FALSE(w.improved);
  p.time_cap = std::nextafter(e0, 1.0);
  w = walk(tent(), z, kHighsInf, p);
  CHECK(w.stats.iters >= 1);
}

// ---------------------------------------------------------------------------
// The driver: its stop objective, budget mode and lane gates.
// ---------------------------------------------------------------------------

namespace {

using beers::core::HeurCandidate;

// A DvsDriver on a KKT model with every collaborator default-built, the
// callback output of a root with no incumbent and no dual bound, and a
// generous effort budget.
struct DvsHarness {
  explicit DvsHarness(const KktModel& kkt)
      : v(kkt.heuristic_view()),
        injector(v, results),
        report(v, results, budget, users),
        ctx{budget, latches, results, options, facts, injector},
        driver(v, dvs, ctx, report) {
    out.running_time = 0.0;
    out.synthetic_ticks = 0.0;
    out.mip_primal_bound = kHighsInf;
    out.mip_dual_bound = -kHighsInf;
    budget.bnb_time_limit = 100.0;
  }
  beers::core::KktView v;
  beers::core::DvsState dvs;
  beers::core::HeuristicBudget budget;
  beers::core::HeuristicLatches latches;
  beers::core::HeuristicResults results;
  beers::core::HeuristicOptions options;
  beers::core::HeuristicFacts facts;
  beers::core::CandidateInjector injector;
  std::deque<beers::core::UserHeuristicState::UserHeuristic> users;
  beers::core::HeuristicReport report;
  beers::core::HeuristicDriverContext ctx;
  beers::core::DvsDriver driver;
  HighsCallbackOutput out;
  // The round of a run outside a root heuristic pass: the call's
  // incumbent and dual bound.
  beers::core::RoundPoints points() const {
    return beers::core::RoundPoints::of(out);
  }
};

HeurCandidate point_candidate(const char* tag, HeurCandidate::Producer who,
                              double obj, Point full) {
  HeurCandidate c;
  c.tag = tag;
  c.producer = who;
  c.found = true;
  c.obj = obj;
  c.full = std::move(full);
  return c;
}

}  // namespace

TEST_CASE("driver-stop-objective-is-the-root-dual-bound", "[dvs][driver]") {
  DvsHarness h(bard());
  CHECK(h.driver.dvs_stop_obj(h.points()) == -1e300);  // no bound yet
  h.out.mip_dual_bound = -21.0;
  CHECK(h.driver.dvs_stop_obj(h.points()) == -21.0);
  h.out.mip_dual_bound = -1e30;  // |bound| >= 1e30 is no bound
  CHECK(h.driver.dvs_stop_obj(h.points()) == -1e300);
  h.out.mip_dual_bound = std::nextafter(-1e30, 0.0);
  CHECK(h.driver.dvs_stop_obj(h.points()) == std::nextafter(-1e30, 0.0));
}

TEST_CASE("driver-budget-mode", "[dvs][driver]") {
  REQUIRE(models::deterministic_effort());
  DvsHarness h(bard());
  h.facts.gap.rel_gap = 0.25;
  h.facts.gap.abs_gap = 0.125;
  h.out.running_time = 30.0;
  Params p;
  p.time_cap = 0.5;
  h.driver.dvs_budget_mode(p, &h.out);
  CHECK(p.det);
  CHECK(p.ticks_per_sec == beers::util::det_ticks_per_sec());
  // deterministic: the wall cap is only the deadline (100 - 30), no
  // relative clamp on the cap
  CHECK(p.wall_cap == 70.0);
  CHECK(p.stop_tol.rel_gap == 0.25);
  CHECK(p.stop_tol.abs_gap == 0.125);
}

TEST_CASE("driver-call-needs-more-than-the-minimum-budget", "[dvs][driver]") {
  REQUIRE(models::deterministic_effort());
  // The call's cap is min(cap, ledger account left, effort left); at 0.05
  // or less it is skipped without a run, a table row or an engine.  (The
  // effort left binds here; driver-call-on-the-ledger: the account.)
  for (const bool runs : {false, true}) {
    CAPTURE(runs);
    DvsHarness h(bard());
    h.budget.bnb_time_limit = runs ? std::nextafter(0.05, 1.0) : 0.05;
    // the wall left (limit - running time) far from the effort boundary
    h.out.running_time = -100.0;
    std::vector<HeurCandidate> cands;
    Params p;
    p.time_cap = 1.0;
    const bool called =
        h.driver.dvs_call(cands, &h.out, h.points(), p, bard_hpr_optimum(),
                          1e300, "[dvs-rootlp]", "dvs-rootlp");
    CHECK(called == runs);
    CHECK(cands.size() == (runs ? 1u : 0u));
    CHECK(h.results.heur_results_.size() == (runs ? 1u : 0u));
    CHECK((h.dvs.engine != nullptr) == runs);
    if (runs) {
      CHECK(p.time_cap == h.budget.bnb_time_limit);
      CHECK(p.wall_cap > 100.0);
      CHECK(cands[0].found);
      CHECK(cands[0].obj == Approx(-12.0).margin(1e-9));
      // the candidate carries its split halves
      REQUIRE(cands[0].xy.size() == 2);
      CHECK(cands[0].xy[kX] == Approx(4.0).margin(1e-9));
      CHECK(cands[0].duals.size() == 5);
    }
  }
}

TEST_CASE("driver-call-on-the-ledger", "[dvs][driver]") {
  REQUIRE(models::deterministic_effort());
  // Without a point in hand the call draws the ledger's no-point account N
  // and is charged its effort there; with both accounts below the floor
  // 0.05 it is refused (a skip on its row, no run, no engine).
  using A = beers::core::HeuristicLedger::Account;
  {
    DvsHarness h(bard());
    std::vector<HeurCandidate> cands;
    Params p;
    p.time_cap = 1.0;
    REQUIRE(h.driver.dvs_call(cands, &h.out, h.points(), p, bard_hpr_optimum(),
                              1e300, "[dvs-rootlp]", "dvs-rootlp"));
    CHECK(h.budget.ledger.spent(A::kN) > 0.0);
    CHECK(h.budget.ledger.spent(A::kP) == 0.0);
  }
  {
    DvsHarness h(bard());
    // both accounts spent exactly (W = 0: P = O = 5, N = 45)
    h.budget.ledger.charge(h.budget.ledger.admit(false, 0.0, kHighsInf),
                           h.budget.ledger.left(A::kN));
    h.budget.ledger.charge(h.budget.ledger.admit(true, 0.0, kHighsInf),
                           h.budget.ledger.left(A::kP));
    REQUIRE(h.budget.ledger.left(A::kN) == 0.0);
    REQUIRE(h.budget.ledger.left(A::kP) == 0.0);
    std::vector<HeurCandidate> cands;
    Params p;
    p.time_cap = 1.0;
    CHECK_FALSE(h.driver.dvs_call(cands, &h.out, h.points(), p,
                                  bard_hpr_optimum(), 1e300, "[dvs-rootlp]",
                                  "dvs-rootlp"));
    CHECK(cands.empty());
    CHECK(h.dvs.engine == nullptr);
    CHECK(h.results.heur_results_.empty());
  }
}

TEST_CASE("driver-seeded-lane-picks-its-source", "[dvs][driver]") {
  REQUIRE(models::deterministic_effort());
  // The source is the best found, integral, non-user candidate below
  // `beat`.  Decoys of the wrong size would come back unsupported (found
  // false): a user point that is better, and a point that is not found.
  using P = HeurCandidate::Producer;
  auto cands_with_decoys = [] {
    std::vector<HeurCandidate> c;
    c.push_back(point_candidate("[user]", P::kUser, -20.0, {0, 0}));
    HeurCandidate lost = point_candidate("[greedy-root]", P::kGreedy, -30.0,
                                         {0, 0});
    lost.found = false;
    c.push_back(lost);
    c.push_back(point_candidate("[padm-root]", P::kPadm, -7.0,
                                bard_r1_vertex()));
    return c;
  };
  {
    DvsHarness h(bard());
    auto cands = cands_with_decoys();
    h.driver.dvs_root(cands, &h.out, h.points());
    REQUIRE(cands.size() == 4);
    CHECK(std::strcmp(cands.back().tag, "[dvs-seeded]") == 0);
    CHECK(cands.back().found);
    CHECK(cands.back().obj == Approx(-12.0).margin(1e-9));
  }
  {
    // `first` skips the candidates before it
    DvsHarness h(bard());
    auto cands = cands_with_decoys();
    h.driver.dvs_root(cands, &h.out, h.points(), 3);
    CHECK(cands.size() == 3);
  }
  {
    // the source must be strictly below `beat`
    DvsHarness h(bard());
    auto cands = cands_with_decoys();
    h.driver.dvs_root(cands, &h.out, h.points(), 0, -7.0);
    CHECK(cands.size() == 3);
    h.driver.dvs_root(cands, &h.out, h.points(), 0, std::nextafter(-7.0, 0.0),
                      "[dvs-lane]", "dvs-lane");
    REQUIRE(cands.size() == 4);
    CHECK(std::strcmp(cands.back().tag, "[dvs-lane]") == 0);
  }
  {
    // switched off
    DvsHarness h(bard());
    h.options.features.bilevel_dvs_seeded = false;
    auto cands = cands_with_decoys();
    h.driver.dvs_root(cands, &h.out, h.points());
    CHECK(cands.size() == 3);
    CHECK(h.dvs.engine == nullptr);
  }
}

TEST_CASE("driver-seeded-lane-skips-a-source-at-the-root-bound",
          "[dvs][driver]") {
  REQUIRE(models::deterministic_effort());
  using P = HeurCandidate::Producer;
  {
    // the source is within the gap of the root bound
    DvsHarness h(bard());
    h.out.mip_dual_bound = -7.0;
    std::vector<HeurCandidate> cands = {
        point_candidate("[padm-root]", P::kPadm, -7.0, bard_r1_vertex())};
    h.driver.dvs_root(cands, &h.out, h.points());
    CHECK(cands.size() == 1);
  }
  {
    // the tree's incumbent is
    DvsHarness h(bard());
    h.out.mip_dual_bound = -12.0;
    h.out.mip_primal_bound = -12.0;
    std::vector<HeurCandidate> cands = {
        point_candidate("[padm-root]", P::kPadm, -7.0, bard_r1_vertex())};
    h.driver.dvs_root(cands, &h.out, h.points());
    CHECK(cands.size() == 1);
  }
  {
    // neither: the walk runs and stops at the bound
    DvsHarness h(bard());
    h.out.mip_dual_bound = -12.0;
    std::vector<HeurCandidate> cands = {
        point_candidate("[padm-root]", P::kPadm, -7.0, bard_r1_vertex())};
    h.driver.dvs_root(cands, &h.out, h.points());
    REQUIRE(cands.size() == 2);
    CHECK(cands.back().obj == Approx(-12.0).margin(1e-9));
    CHECK(std::strcmp(h.dvs.engine->stats().result, "bound") == 0);
  }
}

TEST_CASE("driver-seeded-lane-does-not-repeat-a-walked-out-root-lp-lane",
          "[dvs][driver]") {
  REQUIRE(models::deterministic_effort());
  using P = HeurCandidate::Producer;
  for (const bool walked_out : {true, false}) {
    CAPTURE(walked_out);
    DvsHarness h(bard());
    h.dvs.dvs_rootlp_walked_out_ = walked_out;
    h.dvs.dvs_rootlp_best_ = -7.0;
    std::vector<HeurCandidate> cands = {
        point_candidate("[dvs-rootlp]", P::kUnknown, -7.0, bard_r1_vertex())};
    h.driver.dvs_root(cands, &h.out, h.points());
    CHECK(cands.size() == (walked_out ? 1u : 2u));
  }
  {
    // a lane record with a different objective is not this source
    DvsHarness h(bard());
    h.dvs.dvs_rootlp_walked_out_ = true;
    h.dvs.dvs_rootlp_best_ = -6.0;
    std::vector<HeurCandidate> cands = {
        point_candidate("[dvs-rootlp]", P::kUnknown, -7.0, bard_r1_vertex())};
    h.driver.dvs_root(cands, &h.out, h.points());
    CHECK(cands.size() == 2u);
  }
}

TEST_CASE("driver-root-lp-lane-records-its-walk", "[dvs][driver]") {
  REQUIRE(models::deterministic_effort());
  DvsHarness h(bard());
  std::vector<HeurCandidate> cands;
  // a seed of the wrong size is no root point
  const Point short_seed = {3, 6};
  h.driver.dvs_from_rootlp(cands, &h.out, h.points(), 1.0, false, false,
                           "dvs-rootlp", &short_seed);
  CHECK(cands.empty());
  CHECK(h.dvs.engine == nullptr);
  // the lane walks from the latched root seed, finds the optimum and ends
  // stuck: walked out, with its best on record
  h.latches.heur_root_seed_ = bard_hpr_optimum();
  h.driver.dvs_from_rootlp(cands, &h.out, h.points(), 1.0, false, false,
                           "dvs-rootlp");
  REQUIRE(cands.size() == 1);
  CHECK(std::strcmp(cands[0].tag, "[dvs-rootlp]") == 0);
  CHECK(cands[0].obj == Approx(-12.0).margin(1e-9));
  CHECK(h.dvs.dvs_rootlp_walked_out_);
  CHECK(h.dvs.dvs_rootlp_best_ == Approx(-12.0).margin(1e-9));
  // a lifted run that is not strictly better leaves the record alone
  h.dvs.dvs_rootlp_walked_out_ = false;
  h.driver.dvs_from_rootlp(cands, &h.out, h.points(), 1.0, false, false,
                           "dvs-rootlp-lift");
  REQUIRE(cands.size() == 2);
  CHECK(std::strcmp(cands[1].tag, "[dvs-rootlp-lift]") == 0);
  CHECK_FALSE(h.dvs.dvs_rootlp_walked_out_);
  // the fallback's rows never touch it
  h.driver.dvs_from_rootlp(cands, &h.out, h.points(), 1.0, true, true,
                           "dvs-nopoint");
  REQUIRE(cands.size() == 3);
  CHECK(std::strcmp(cands[2].tag, "[dvs-nopoint]") == 0);
  CHECK(cands[2].obj == Approx(-12.0).margin(1e-9));
  CHECK_FALSE(h.dvs.dvs_rootlp_walked_out_);
}

TEST_CASE("driver-no-point-fallback-gates", "[dvs][driver]") {
  REQUIRE(models::deterministic_effort());
  HighsCallbackInput in;
  {
    // switched off: not even latched
    DvsHarness h(bard());
    h.options.features.bilevel_dvs_no_point = false;
    h.latches.heur_root_seed_ = bard_hpr_optimum();
    h.driver.dvs_nopoint(&h.out, &in, false);
    CHECK_FALSE(h.dvs.dvs_nopoint_done_);
    CHECK(h.dvs.engine == nullptr);
  }
  {
    // once per solve
    DvsHarness h(bard());
    h.dvs.dvs_nopoint_done_ = true;
    h.latches.heur_root_seed_ = bard_hpr_optimum();
    h.driver.dvs_nopoint(&h.out, &in, false);
    CHECK(h.dvs.engine == nullptr);
  }
  {
    // the tree has a point
    DvsHarness h(bard());
    h.out.mip_primal_bound = -7.0;
    h.latches.heur_root_seed_ = bard_hpr_optimum();
    h.driver.dvs_nopoint(&h.out, &in, false);
    CHECK(h.dvs.dvs_nopoint_done_);
    CHECK(h.dvs.engine == nullptr);
  }
  {
    // the pass that just ran found one (after_pass only)
    DvsHarness h(bard());
    h.latches.last_pass_found_ = true;
    h.latches.heur_root_seed_ = bard_hpr_optimum();
    h.driver.dvs_nopoint(&h.out, &in, true);
    CHECK(h.dvs.dvs_nopoint_done_);
    CHECK(h.dvs.engine == nullptr);
  }
  {
    // no root point to walk from: latched, nothing run
    DvsHarness h(bard());
    h.out.mip_dual_bound = -21.0;
    h.driver.dvs_nopoint(&h.out, &in, false);
    CHECK(h.dvs.dvs_nopoint_done_);
    CHECK(h.dvs.engine == nullptr);
    CHECK(h.results.heur_results_.empty());
  }
  // The walk runs on the end-of-root call's round: it stops at that call's
  // dual bound (the optimum -12 here), and walks on without one.  The
  // callback input records the injected point (no certifier).
  for (const bool bound : {true, false}) {
    CAPTURE(bound);
    DvsHarness h(bard());
    h.out.mip_dual_bound = bound ? -12.0 : -kHighsInf;
    h.latches.heur_root_seed_ = bard_hpr_optimum();
    HighsCallbackInput sink;
    sink.highs = const_cast<Highs*>(&h.v.model);
    sink.user_solution.assign(size_t(h.v.model.getNumCol()), 0.0);
    h.driver.dvs_nopoint(&h.out, &sink, false);
    CHECK(h.dvs.dvs_nopoint_done_);
    REQUIRE(h.dvs.engine != nullptr);
    REQUIRE(h.results.heur_results_.size() == 1);
    CHECK(h.results.heur_results_[0].has_obj);
    CHECK((std::strcmp(h.dvs.engine->stats().result, "bound") == 0) == bound);
    CHECK(h.driver.dvs_stop_obj(h.points()) == (bound ? -12.0 : -1e300));
  }
}

TEST_CASE("round-measures-against-its-own-call", "[dvs][driver]") {
  // A run's round is the hook call it runs in: its incumbent and dual
  // bound, and in a root pass the pass's candidates.
  using beers::core::RoundPoints;
  using P = HeurCandidate::Producer;
  HighsCallbackOutput out;
  out.mip_primal_bound = -10.0;
  out.mip_dual_bound = -12.0;
  const RoundPoints r = RoundPoints::of(out);
  CHECK(r.primal_bound == -10.0);
  CHECK(r.dual_bound == -12.0);
  CHECK(r.cands == nullptr);
  // gap (best - bound) / max(1, |best|) = 0.2: in hand
  CHECK(r.point_in_hand());
  // the same incumbent against a bound of its own call far below it
  out.mip_dual_bound = -30.0;  // gap 2
  CHECK_FALSE(RoundPoints::of(out).point_in_hand());
  out.mip_dual_bound = -kHighsInf;  // no bound: any point
  CHECK(RoundPoints::of(out).point_in_hand());
  out.mip_primal_bound = kHighsInf;  // no point
  CHECK_FALSE(RoundPoints::of(out).point_in_hand());
  // a candidate in hand counts, an unaccepted user candidate does not
  out.mip_dual_bound = -12.0;
  std::vector<HeurCandidate> cands = {
      point_candidate("[user]", P::kUser, -11.5, {}),
      point_candidate("[padm-root]", P::kPadm, -11.0, {})};
  const RoundPoints rc = RoundPoints::of(out, &cands);
  CHECK(rc.best_obj() == -11.0);
  CHECK(rc.point_in_hand());
  // the root-bound stop reads the same bound
  MipGapTolerances gap;
  gap.rel_gap = 1e-4;
  gap.abs_gap = 1e-6;
  CHECK(rc.at_bound(-12.0, gap));
  CHECK_FALSE(rc.at_bound(-11.0, gap));
  // an integral objective: the tree's rounding closes a gap below 1, and a
  // point between two values leaves the lower one open
  out.mip_dual_bound = -11.5;
  const RoundPoints half = RoundPoints::of(out, &cands);
  gap.feastol = 1e-6;
  CHECK_FALSE(half.at_bound(-11.0, gap));
  gap.integral_scale = 1.0;
  CHECK(half.at_bound(-11.0, gap));
  CHECK_FALSE(rc.at_bound(-11.5, gap));
}

namespace {
// Bard's model with the leader objective constant c (objective-row RHS -c).
std::unique_ptr<beers::core::KktReformulation> bard_with_constant(double c) {
  std::string mps = models::bard_mps();
  const std::string rhs = "RHS\n";
  mps.insert(mps.find(rhs) + rhs.size(),
             "    RHS       OBJ          " + std::to_string(-c) + "\n");
  return models::build_kkt("bardc", mps, models::bard_aux());
}
}  // namespace

TEST_CASE("padm-gap-test-on-the-objective-with-its-constant",
          "[padm][driver]") {
  // PADM's objective includes the leader objective constant, as the call's
  // bounds do: the run's closed-gap stop (padm_gap_test) compares them as
  // they are.
  const auto kkt = bard_with_constant(50.0);
  DvsHarness h(kkt->model());
  const double c = h.v.data.ul_obj_const;
  REQUIRE(c == 50.0);
  beers::core::PadmState padm;
  beers::core::PadmDriver driver(h.v, padm, h.ctx);
  h.facts.gap.rel_gap = 1e-4;
  h.facts.gap.abs_gap = 1e-6;
  h.facts.gap.feastol = 1e-6;
  h.out.mip_primal_bound = 30.0;  // original space, constant included
  h.out.mip_dual_bound = 30.0;
  const auto closed = driver.padm_gap_test(h.points());
  CHECK(closed(30.0));
  CHECK_FALSE(closed(30.0 + c));  // a value off by the constant
  CHECK_FALSE(closed(31.0));
  // the integral rounding of the tree reaches the run too
  h.facts.gap.integral_scale = 1.0;
  h.out.mip_dual_bound = 30.5;
  const auto closed_int = driver.padm_gap_test(h.points());
  CHECK(closed_int(31.0));
  CHECK_FALSE(closed_int(32.0));
}

TEST_CASE("padm-objective-and-cut-include-the-objective-constant",
          "[padm]") {
  // Bard's bilevel optimum is F = -12 at (4, 4); with the constant c it is
  // -12 + c.  PADM's best objective is in that space, and so is the rhs of
  // its objective cut, the form node PADM pins to the incumbent
  // (mip_primal_bound, constant included): a cut just above the optimum
  // keeps it, a cut below it leaves no point.  With the constant left out
  // of either, the cut is off by c: too loose for c > 0, cutting off the
  // optimum for c < 0.
  using beers::padm_heuristic::PadmHeuristic;
  using beers::padm_heuristic::PadmReformulation;
  for (const double c : {50.0, -50.0}) {
    CAPTURE(c);
    const auto kkt = bard_with_constant(c);
    const auto v = kkt->model().heuristic_view();
    const beers::util::InstanceData& data = v.data;
    REQUIRE(data.ul_obj_const == c);
    // cut_rhs > 1e30: no cut
    const auto run = [&](double cut_rhs) {
      PadmReformulation p(data);
      p.configure_models(1, false);
      p.build_models();
      if (cut_rhs < 1e30) p.add_or_update_objective_cut(cut_rhs);
      PadmHeuristic heur(p);
      beers::padm_heuristic::Parameters params;
      params.time_limit(60.0).max_iteration(200).objective_cut(false);
      heur.solve(params);
      return heur.best_upper_bound();
    };
    const double opt = -12.0 + c;
    CHECK(run(1e300) == Approx(opt).margin(1e-6));
    CHECK(run(opt + 1e-3) == Approx(opt).margin(1e-6));
    CHECK(run(opt - 1.0) >= 1e40);
  }
}

TEST_CASE("padm-cut-step-ignores-the-objective-constant", "[padm]") {
  // The improvement round cuts kObjectiveCutRelEps * max(1, |F - c|) below
  // the incumbent F: the step scales with the objective without its
  // constant, so a large constant (c = 1e4, linear part -12 at the
  // optimum) does not widen it to about 1e2.
  using beers::padm_heuristic::PadmHeuristic;
  using beers::padm_heuristic::PadmReformulation;
  const double c = 1e4;
  const auto kkt = bard_with_constant(c);
  const auto v = kkt->model().heuristic_view();
  REQUIRE(v.data.ul_obj_const == c);
  PadmReformulation p(v.data);
  p.configure_models(1, false);
  p.build_models();
  PadmHeuristic heur(p);
  beers::padm_heuristic::Parameters params;
  params.time_limit(60.0).max_iteration(200).objective_cut(true);
  heur.solve(params);
  const double best = heur.best_upper_bound();
  REQUIRE(best == Approx(-12.0 + c).margin(1e-6));
  REQUIRE(heur.improvement_rounds() >= 1);
  CHECK(heur.objective_magnitude(best) == Approx(12.0).margin(1e-6));
  CHECK(best - heur.last_cut_rhs() ==
        Approx(beers::padm_heuristic::kObjectiveCutRelEps * 12.0)
            .margin(1e-6));
}

TEST_CASE("driver-no-point-cap", "[dvs][driver]") {
  // The per-call cap of the no-point walk is its LedgerLimits value, at
  // every time limit (the ledger's no-point account bounds the no-point
  // runs together).
  DvsHarness h(bard());
  for (const double t : {100.0, 300.0, 3600.0}) {
    h.budget.bnb_time_limit = t;
    CHECK(h.driver.dvs_nopoint_cap() == 30.0);
  }
  h.options.limits.dvs_nopoint_cap = 12.5;
  CHECK(h.driver.dvs_nopoint_cap() == 12.5);
}
