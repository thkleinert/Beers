// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The greedy completion (greedy::BilevelGreedy, bilevel_greedy.h)
///         from a given leader decision on small hand-built models, the
///         polish that rounds and re-optimises its points
///         (rounding::BilevelRounding, bilevel_rounding.h), and the steps
///         of their driver (GreedyDriver, greedy_driver.h).
///
///         The completion is entered through BilevelGreedy::run with a
///         leader point; it solves the follower LP at that leader and
///         returns the follower's response with the duals of the same
///         solve.  The polish is entered through BilevelRounding::run with
///         a KKT point.  Budgets are in deterministic effort, so no
///         decision reads the clock.  The models and their bilevel optima
///         are derived in HeuristicTestModels.hpp.
// -----------------------------------------------------------------------------

#define CATCH_CONFIG_MAIN
#include <cmath>
#include <cstring>
#include <deque>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <beers/core/bilevel_greedy.h>
#include <beers/core/bilevel_rounding.h>
#include <beers/core/candidate_injector.h>
#include <beers/core/greedy_driver.h>
#include <beers/core/heuristic_budget.h>
#include <beers/core/heuristic_driver_context.h>
#include <beers/core/heuristic_engine_state.h>
#include <beers/core/heuristic_facts.h>
#include <beers/core/heuristic_latches.h>
#include <beers/core/heuristic_options.h>
#include <beers/core/heuristic_results.h>
#include <beers/core/kkt_model.h>

#include "HeuristicTestModels.hpp"
#include "beers/lp_data/Highs.h"
#include "catch.hpp"

namespace {

using beers::core::KktModel;
using beers::core::greedy::BilevelGreedy;
using beers::core::rounding::BilevelRounding;
using Point = std::vector<double>;
namespace models = heuristic_test_models;

// KKT columns of Bard's example; the completion's duals are the dual block
// alone (lambda_0..lambda_3, mu_y).
enum BardCol { kX = 0, kY = 1, kL0 = 2, kL1 = 3, kL2 = 4, kL3 = 5, kMuY = 6 };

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
const KktModel& fork_model() {
  static const auto kkt =
      models::build_kkt("fork", models::fork_mps(), models::fork_aux());
  return kkt->model();
}

std::unique_ptr<BilevelGreedy> completion(const KktModel& kkt) {
  REQUIRE(models::deterministic_effort());
  const auto v = kkt.heuristic_view();
  auto g = std::make_unique<BilevelGreedy>(v.model, v.data,
                                           v.greedy_dom_shift());
  REQUIRE(g->ok());
  return g;
}

constexpr double kCap = 10.0;

// The model's own column bounds, to adopt as effective bounds with changes.
void model_bounds(const KktModel& kkt, Point& lb, Point& ub) {
  lb = kkt.kkt_model().getLp().col_lower_;
  ub = kkt.kkt_model().getLp().col_upper_;
}

}  // namespace

// ---------------------------------------------------------------------------
// The completion: the follower's response at a fixed leader.
// ---------------------------------------------------------------------------

TEST_CASE("completion-is-the-follower-optimum-at-the-leader", "[greedy]") {
  auto g = completion(bard());
  // x = 3: y(3) = max(0, 2.5, 0) = 2.5 with R4 the only tight row, so the
  // follower dual is unique: lambda_3 = 1/2.  F = 3 - 10 = -7.
  REQUIRE(g->run({3.0}, kCap));
  REQUIRE(g->best_primal().size() == 2);
  CHECK(g->best_primal()[kX] == 3.0);
  CHECK(g->best_primal()[kY] == Approx(2.5).margin(1e-9));
  CHECK(g->best_obj() == Approx(-7.0).margin(1e-9));
  REQUIRE(g->best_duals().size() == 5);
  const Point want = {0, 0, 0, 0.5, 0};
  for (int k = 0; k < 5; ++k) {
    CAPTURE(k);
    CHECK(g->best_duals()[k] == Approx(want[k]).margin(1e-9));
  }
  CHECK(std::strcmp(g->completion_seed(), "root-lp") == 0);
  // x = 1.5: y = max(1.5, 0.25, 0) = 1.5 on the R1 branch, F = 1.5 - 6.
  REQUIRE(g->run({1.5}, kCap));
  CHECK(g->best_primal()[kY] == Approx(1.5).margin(1e-9));
  CHECK(g->best_obj() == Approx(-4.5).margin(1e-9));
  CHECK(g->best_duals()[0] == Approx(1.0).margin(1e-9));
  // x = 4, the bilevel optimum
  REQUIRE(g->run({4.0}, kCap));
  CHECK(g->best_primal()[kY] == Approx(4.0).margin(1e-9));
  CHECK(g->best_obj() == Approx(-12.0).margin(1e-9));
}

TEST_CASE("completion-takes-the-follower-lp-vertex-on-a-tie", "[greedy]") {
  // Fork at x = 1/2: every y with y1 + y2 = 1/2 is a follower optimum and
  // the leader prefers y1 = 1/2.  The completion keeps no tie-break: it
  // ships the vertex its follower LP returns, judged as it is (F = -y1),
  // with the duals of that very solve.  Any optimal vertex has y1 or y2
  // positive, so its dual is the unique lambda = 1, mu = 0.
  auto g = completion(fork_model());
  REQUIRE(g->run({0.5}, kCap));
  const Point& xy = g->best_primal();
  REQUIRE(xy.size() == 3);
  CHECK(xy[1] + xy[2] == Approx(0.5).margin(1e-9));
  CHECK(((std::fabs(xy[1]) <= 1e-9) || (std::fabs(xy[2]) <= 1e-9)));
  CHECK(g->best_obj() == Approx(-xy[1]).margin(1e-9));
  REQUIRE(g->best_duals().size() == 3);
  CHECK(g->best_duals()[0] == Approx(1.0).margin(1e-9));
  CHECK(g->best_duals()[1] == Approx(0.0).margin(1e-9));
  CHECK(g->best_duals()[2] == Approx(0.0).margin(1e-9));
}

TEST_CASE("completion-of-an-infeasible-leader", "[greedy]") {
  // x = 0.5 < 1: y >= 3 - x = 2.5 against y <= 2x = 1 -- no follower
  // response.  Bard has no upper-level row with a follower column, so the
  // fallback seed of the high-point relaxation never runs: no point.
  auto g = completion(bard());
  CHECK(g->fc_num_elastic() == 0);
  CHECK_FALSE(g->run({0.5}, kCap));
  CHECK(std::strcmp(g->completion_seed(), "root-lp") == 0);
  // the engine stays usable for the next leader
  CHECK(g->run({3.0}, kCap));
}

TEST_CASE("completion-of-a-leader-without-an-upper-level-feasible-response",
          "[greedy]") {
  // Tent at x = 1: y(1) = min(2, 2) = 2 breaks U1 (y <= 1.5), and x breaks
  // U2.  U1 holds y, so the fallback seed runs: a feasibility point of the
  // high-point relaxation has x in [1.5, 2] (U2), where the response
  // y = 3 - x <= 1.5 is upper-level feasible and F = -2x - y = -x - 3.
  auto g = completion(tent());
  CHECK(g->fc_num_elastic() == 1);
  REQUIRE(g->run({1.0}, kCap));
  CHECK(std::strcmp(g->completion_seed(), "hpr") == 0);
  const double x = g->best_primal()[0], y = g->best_primal()[1];
  CHECK(x >= 1.5 - 1e-9);
  CHECK(x <= 2.0 + 1e-9);
  CHECK(y == Approx(3.0 - x).margin(1e-9));
  CHECK(g->best_obj() == Approx(-2.0 * x - y).margin(1e-9));
  // a service that must answer exactly the leader it is handed
  auto exact = completion(tent());
  exact->set_hpr_fallback(false);
  CHECK_FALSE(exact->run({1.0}, kCap));
  // a leader with a feasible response needs no fallback
  REQUIRE(exact->run({1.8}, kCap));
  CHECK(std::strcmp(exact->completion_seed(), "root-lp") == 0);
  CHECK(exact->best_primal()[1] == Approx(1.2).margin(1e-9));
  CHECK(exact->best_obj() == Approx(-4.8).margin(1e-9));
}

TEST_CASE("completion-clamps-the-leader-into-its-box", "[greedy]") {
  // Tent, x = 2.5 is clamped to 2: y = 1, F = -5 (the bilevel optimum).
  auto g = completion(tent());
  REQUIRE(g->run({2.5}, kCap));
  CHECK(g->best_primal()[0] == 2.0);
  CHECK(g->best_primal()[1] == Approx(1.0).margin(1e-9));
  CHECK(g->best_obj() == Approx(-5.0).margin(1e-9));
  // the effective box replaces the model box: x <= 1.75
  Point lb, ub;
  model_bounds(tent(), lb, ub);
  ub[0] = 1.75;
  int nl = 0, nf = 0;
  g->apply_column_bounds(lb, ub, tent().heuristic_view().first_dual_var_idx,
                         nl, nf);
  CHECK(nl == 1);
  CHECK(nf == 0);
  REQUIRE(g->run({2.5}, kCap));
  CHECK(g->best_primal()[0] == 1.75);
  CHECK(g->best_obj() == Approx(-4.75).margin(1e-9));
}

TEST_CASE("completion-rounds-an-integer-leader", "[greedy]") {
  // Integer x: the seed is rounded to the nearest integer, halves away
  // from zero.  x = 3.6 and 3.5 complete at x = 4 (y = 4, F = -12);
  // the double below 3.5 and x = 2.5 (half to even would give 2: y = 1,
  // F = -2) at x = 3 (y = 2.5, F = -7).
  auto g = completion(bard_int());
  REQUIRE(g->run({3.6}, kCap));
  CHECK(g->best_primal()[kX] == 4.0);
  CHECK(g->best_obj() == Approx(-12.0).margin(1e-9));
  REQUIRE(g->run({3.5}, kCap));
  CHECK(g->best_primal()[kX] == 4.0);
  REQUIRE(g->run({std::nextafter(3.5, 0.0)}, kCap));
  CHECK(g->best_primal()[kX] == 3.0);
  CHECK(g->best_obj() == Approx(-7.0).margin(1e-9));
  REQUIRE(g->run({2.5}, kCap));
  CHECK(g->best_primal()[kX] == 3.0);
  CHECK(g->best_primal()[kY] == Approx(2.5).margin(1e-9));
  CHECK(g->best_obj() == Approx(-7.0).margin(1e-9));
  // a continuous leader is taken as it is: x = 3.6, y = (10.8 - 4)/2 = 3.4,
  // F = 3.6 - 13.6
  auto c = completion(bard());
  REQUIRE(c->run({3.6}, kCap));
  CHECK(c->best_primal()[kX] == 3.6);
  CHECK(c->best_primal()[kY] == Approx(3.4).margin(1e-9));
  CHECK(c->best_obj() == Approx(-10.0).margin(1e-9));
}

// ---------------------------------------------------------------------------
// The dual gate: duals outside the effective dual box are re-selected.
// ---------------------------------------------------------------------------

TEST_CASE("dual-gate-tolerance", "[greedy][gate]") {
  // At x = 3 the shipped dual is lambda_3 = 1/2.  With a gate tolerance
  // of 1/4 the box lambda_3 >= 3/4 puts the gate's edge on it: 1e-7 inside
  // the edge it ships unselected, 1e-7 beyond it it violates the box, and
  // since 1/2 is the only optimal dual at x = 3 the selection finds none
  // and the duals ship as they are (fallback).
  const int first_dual = bard().heuristic_view().first_dual_var_idx;
  for (const bool violated : {false, true}) {
    CAPTURE(violated);
    auto g = completion(bard());
    Point lb, ub;
    model_bounds(bard(), lb, ub);
    lb[kL3] = violated ? 0.75 + 1e-7 : 0.75 - 1e-7;
    int nl = 0, nf = 0;
    g->apply_column_bounds(lb, ub, first_dual, nl, nf);
    g->set_gate_tolerance(0.25);
    REQUIRE(g->run({3.0}, kCap));
    CHECK(g->sel_checked() == 1);
    CHECK(g->sel_violated() == (violated ? 1 : 0));
    CHECK(g->sel_ok() == 0);
    CHECK(g->sel_fallback() == (violated ? 1 : 0));
    CHECK(g->best_duals()[kL3 - first_dual] == Approx(0.5).margin(1e-9));
  }
}

TEST_CASE("dual-gate-selects-an-optimal-dual-inside-the-box",
          "[greedy][gate]") {
  // At x = 4 both R3 and R4 are tight: every lambda_3 = (1 + lambda_2)/2,
  // lambda_2 >= 0, is an optimal dual; the follower LP's own is
  // lambda_3 = 1/2.  With the box lambda_3 in [1, 2] the selection ships one
  // inside it: lambda_2 = 2 lambda_3 - 1, the inactive rows' and y's
  // multipliers at 0.
  const int first_dual = bard().heuristic_view().first_dual_var_idx;
  auto g = completion(bard());
  Point lb, ub;
  model_bounds(bard(), lb, ub);
  lb[kL3] = 1.0;
  ub[kL3] = 2.0;
  int nl = 0, nf = 0;
  g->apply_column_bounds(lb, ub, first_dual, nl, nf);
  REQUIRE(g->run({4.0}, kCap));
  CHECK(g->sel_violated() == 1);
  CHECK(g->sel_ok() == 1);
  const Point& d = g->best_duals();
  REQUIRE(d.size() == 5);
  CHECK(d[kL3 - first_dual] >= 1.0 - 1e-9);
  CHECK(d[kL3 - first_dual] <= 2.0 + 1e-9);
  CHECK(d[kL2 - first_dual] ==
        Approx(2.0 * d[kL3 - first_dual] - 1.0).margin(1e-9));
  CHECK(d[kL0 - first_dual] == Approx(0.0).margin(1e-9));
  CHECK(d[kL1 - first_dual] == Approx(0.0).margin(1e-9));
  CHECK(d[kMuY - first_dual] == Approx(0.0).margin(1e-9));
  CHECK(g->best_primal()[kY] == Approx(4.0).margin(1e-9));
}

// ---------------------------------------------------------------------------
// Budget.
// ---------------------------------------------------------------------------

TEST_CASE("completion-needs-more-than-the-minimum-time", "[greedy][budget]") {
  // Under a tick budget the follower solve's limits are work units (its
  // wall limit is only the absent deadline).  The first run books the
  // follower LP's build; from then on a run starts at zero effort, hands the
  // follower solve the whole cap, and that solve refuses at 1e-4 or less.
  auto g = completion(bard());
  g->set_tick_budget(1e9);
  CHECK_FALSE(g->run({3.0}, 0.0));
  CHECK_FALSE(g->run({3.0}, 1e-4));
  CHECK(g->tally(0).solves == 0);
  CHECK(g->run({3.0}, std::nextafter(1e-4, 1.0)));
  CHECK(g->tally(0).solves == 1);
  CHECK(g->tally(0).work_stops == 0);
}

TEST_CASE("completion-under-a-tick-budget", "[greedy][budget]") {
  // Under a tick budget every solve stops at what is left of it: at 1e-9
  // ticks the follower solve stops on its work limit and the run ends
  // without a point.
  auto g = completion(bard());
  g->set_tick_budget(1e-9);
  CHECK_FALSE(g->run({3.0}, kCap));
  CHECK(g->tally(0).work_stops == 1);
  auto h = completion(bard());
  h->set_tick_budget(1e9);
  REQUIRE(h->run({3.0}, kCap));
  CHECK(h->ticks_used() > 0.0);
  CHECK(h->tally(0).work_stops == 0);
}

TEST_CASE("completion-after-the-wall-deadline", "[greedy][budget]") {
  // A wall left <= 0 is a deadline that has passed, not the absence of one:
  // the run declines before any solve, whatever its tick budget.  An
  // infinite wall left is no deadline.
  for (const double left : {0.0, -5.0}) {
    CAPTURE(left);
    auto g = completion(bard());
    g->set_tick_budget(1e9);
    g->set_wall_deadline(left);
    CHECK_FALSE(g->run({3.0}, kCap));
    CHECK(g->tally(0).solves == 0);
  }
  auto h = completion(bard());
  h->set_tick_budget(1e9);
  h->set_wall_deadline(std::numeric_limits<double>::infinity());
  REQUIRE(h->run({3.0}, kCap));
  CHECK(h->tally(0).solves == 1);
}

TEST_CASE("completion-with-a-huge-wall-left", "[greedy][budget]") {
  // A finite wall left too large for the clock's nanosecond ticks (a library
  // caller's time limit of 1e12 s) is no deadline, like an infinite one: the
  // run solves instead of reading an overflowed deadline as passed.
  for (const double left : {1e12, std::numeric_limits<double>::infinity()}) {
    CAPTURE(left);
    auto g = completion(bard());
    g->set_tick_budget(1e9);
    g->set_wall_deadline(left);
    REQUIRE(g->run({3.0}, kCap));
    CHECK(g->tally(0).solves == 1);
  }
}

// ---------------------------------------------------------------------------
// The polish: decode the pattern of a KKT point, re-optimise its LP.
// ---------------------------------------------------------------------------

namespace {

std::unique_ptr<BilevelRounding> polish(const beers::core::KktView& v) {
  REQUIRE(models::deterministic_effort());
  return std::make_unique<BilevelRounding>(v.model, v.compl_col_pairs,
                                           v.compl_row_pairs);
}

}  // namespace

TEST_CASE("polish-reoptimises-the-pattern-of-a-completion", "[polish]") {
  // The completion at x = 1.4 is y = 1.6 (R1 tight, lambda_0 = 1), F = -5.
  // Its pattern pins R1 and zeroes the other duals; the pattern's LP is
  // min 5x - 12 over x in [1, 2]: x = 1, y = 2, F = -7.
  const auto v = bard().heuristic_view();
  auto r = polish(v);
  CHECK(r->decode_key({1.4, 1.6, 1, 0, 0, 0, 0}) == "b|rlll");
  REQUIRE(r->run({1.4, 1.6, 1, 0, 0, 0, 0}, 5.0));
  CHECK(r->best_obj() == Approx(-7.0).margin(1e-9));
  REQUIRE(r->best_full().size() == 7);
  CHECK(r->best_full()[kX] == Approx(1.0).margin(1e-9));
  CHECK(r->best_full()[kY] == Approx(2.0).margin(1e-9));
  CHECK(r->best_full()[kL0] == Approx(1.0).margin(1e-9));
}

TEST_CASE("polish-keeps-a-point-that-is-its-pattern-optimum", "[polish]") {
  // The bilevel optimum (4, 4, lambda_3 = 1/2): its pattern's LP is
  // min 8 - 5x over x <= 4 -- the same point.
  const auto v = bard().heuristic_view();
  auto r = polish(v);
  const Point z = {4, 4, 0, 0, 0, 0.5, 0};
  CHECK(r->decode_key(z) == "b|lllr");
  REQUIRE(r->run(z, 5.0));
  CHECK(r->best_obj() == Approx(-12.0).margin(1e-9));
  for (int j = 0; j < 7; ++j) {
    CAPTURE(j);
    CHECK(r->best_full()[j] == Approx(z[j]).margin(1e-9));
  }
}

TEST_CASE("polish-rounds-integer-columns", "[polish]") {
  // Integer x: the point's x is rounded and fixed.  (3.6, 3.4, lambda_3)
  // polishes at x = 4 (F = -12), (3.4, 3.1, lambda_3) at x = 3 (y = 2.5,
  // F = -7); an integral x stays.
  const auto v = bard_int().heuristic_view();
  auto r = polish(v);
  CHECK(r->decode_key({3.6, 3.4, 0, 0, 0, 0.5, 0}) == "b|lllr#4,");
  REQUIRE(r->run({3.6, 3.4, 0, 0, 0, 0.5, 0}, 5.0));
  CHECK(r->best_full()[kX] == 4.0);
  CHECK(r->best_obj() == Approx(-12.0).margin(1e-9));
  REQUIRE(r->run({3.4, 3.1, 0, 0, 0, 0.5, 0}, 5.0));
  CHECK(r->best_full()[kX] == 3.0);
  CHECK(r->best_full()[kY] == Approx(2.5).margin(1e-9));
  CHECK(r->best_obj() == Approx(-7.0).margin(1e-9));
  REQUIRE(r->run({3, 2.5, 0, 0, 0, 0.5, 0}, 5.0));
  CHECK(r->best_full()[kX] == 3.0);
  CHECK(r->best_obj() == Approx(-7.0).margin(1e-9));
}

TEST_CASE("polish-decode-tie-rules", "[polish]") {
  // Column pair (y, mu_y): the primal side is pinned only when its
  // residual is below the dual's by more than 1e-9; a tie zeroes the dual.
  // Row pair (R1, lambda_0): the dual is zeroed while it is at most the
  // row's slack + 1e-9 (slack 5 at (4, 4)).
  const auto v = bard().heuristic_view();
  auto r = polish(v);
  CHECK(r->decode_key({4, 0, 0, 0, 0, 0.5, 0}) == "b|lllr");
  CHECK(r->decode_key({4, 0, 0, 0, 0, 0.5, 2e-9}) == "a|lllr");
  CHECK(r->decode_key({4, 0, 0, 0, 0, 0.5, 0.5e-9}) == "b|lllr");
  CHECK(r->decode_key({4, 4, 5 + 0.5e-9, 0, 0, 0.5, 0}) == "b|lllr");
  CHECK(r->decode_key({4, 4, 5 + 2e-9, 0, 0, 0.5, 0}) == "b|rllr");
}

// ---------------------------------------------------------------------------
// The driver: the compute and candidate steps, the polish's improvement bar
// and the gate tolerance it hands the engine.
// ---------------------------------------------------------------------------

namespace {

using beers::core::HeurCandidate;

struct GreedyHarness {
  explicit GreedyHarness(const KktModel& kkt)
      : v(kkt.heuristic_view()),
        injector(v, results),
        ctx{budget, latches, results, options, facts, injector},
        driver(v, greedy, rounding, ctx) {
    REQUIRE(models::deterministic_effort());
    out.running_time = 0.0;
    out.synthetic_ticks = 0.0;
    out.mip_primal_bound = kHighsInf;
    out.mip_dual_bound = -kHighsInf;
    budget.bnb_time_limit = 100.0;
    greedy.engine = std::make_unique<BilevelGreedy>(v.model, v.data,
                                                    v.greedy_dom_shift());
  }
  beers::core::KktView v;
  beers::core::GreedyState greedy;
  beers::core::RoundingState rounding;
  beers::core::HeuristicBudget budget;
  beers::core::HeuristicLatches latches;
  beers::core::HeuristicResults results;
  beers::core::HeuristicOptions options;
  beers::core::HeuristicFacts facts;
  beers::core::CandidateInjector injector;
  beers::core::HeuristicDriverContext ctx;
  beers::core::GreedyDriver driver;
  HighsCallbackOutput out;
  // The round of a run outside a root heuristic pass: the call's
  // incumbent and dual bound.
  beers::core::RoundPoints points() const {
    return beers::core::RoundPoints::of(out);
  }
};

HeurCandidate candidate(HeurCandidate::Producer who, double obj, Point xy) {
  HeurCandidate c;
  c.producer = who;
  c.found = true;
  c.obj = obj;
  c.xy = std::move(xy);
  return c;
}

}  // namespace

TEST_CASE("driver-completes-the-published-leader", "[greedy][driver]") {
  GreedyHarness h(bard());
  // the leader is the first column of the published point
  h.out.mip_solution = {3.0, 6.0, 0, 0, 0, 0, 0};
  const bool found = h.driver.greedy_compute_root(&h.out, h.points());
  REQUIRE(found);
  const HeurCandidate c = h.driver.greedy_candidate(found);
  CHECK(c.found);
  CHECK(std::strcmp(c.tag, "[greedy-root]") == 0);
  CHECK(c.producer == HeurCandidate::Producer::kGreedy);
  CHECK(c.obj == Approx(-7.0).margin(1e-9));
  REQUIRE(c.xy.size() == 2);
  CHECK(c.xy[kY] == Approx(2.5).margin(1e-9));
  REQUIRE(c.duals.size() == 5);
  CHECK(c.duals[3] == Approx(0.5).margin(1e-9));
  REQUIRE(h.results.heur_results_.size() == 1);
  CHECK(h.results.heur_results_[0].name == "greedy-root");
  CHECK(h.results.heur_results_[0].has_obj);
}

TEST_CASE("driver-completion-after-the-wall-deadline", "[greedy][driver]") {
  // The root LP can end optimal after the -t deadline.  The completion then
  // starts with no wall time left and must not solve: its effort cap alone
  // can be several times the wall time (neos-5114902-kasavu_0_100 ran into
  // the harness kill at 420 s on -t 300).
  GreedyHarness h(bard());
  h.out.mip_solution = {3.0, 6.0, 0, 0, 0, 0, 0};
  h.out.running_time = 150.0;  // bnb_time_limit is 100
  CHECK_FALSE(h.driver.greedy_compute_root(&h.out, h.points()));
  CHECK(h.greedy.engine->tally(0).solves == 0);
}

TEST_CASE("driver-completion-skipped-at-the-wall-deadline", "[greedy][driver]") {
  // A completion called with no wall time left is a skip in the Heuristics
  // table, not a run that found nothing: no call, no result row, no solve.
  // With wall time left the same call is a run.
  using T = beers::core::HeuristicResults::Tally;
  for (const double running_time : {150.0, 0.0}) {
    CAPTURE(running_time);
    const bool late = running_time > 100.0;  // bnb_time_limit is 100
    GreedyHarness h(bard());
    h.out.mip_solution = {3.0, 6.0, 0, 0, 0, 0, 0};
    h.out.running_time = running_time;
    const HeurCandidate c = h.driver.complete_from(
        &h.out, "[greedy-root]", "greedy-root", h.points());
    CHECK(c.found == !late);
    CHECK(c.producer == HeurCandidate::Producer::kGreedy);
    REQUIRE(h.results.tallies_.size() == 1);
    const T& t = h.results.tallies_[0];
    CHECK(t.name == "greedy-root");
    CHECK(t.calls == (late ? 0 : 1));
    CHECK(t.stops[T::kSkipped] == (late ? 1 : 0));
    CHECK(h.results.heur_results_.size() == (late ? 0u : 1u));
    CHECK(h.greedy.engine->tally(0).solves == (late ? 0 : 1));
  }
}

TEST_CASE("driver-returns-a-completion-that-does-not-beat-the-incumbent",
          "[greedy][driver]") {
  // A completion worse than the incumbent is still the driver's candidate:
  // it is the polish's input, and the MIP's acceptance gate refuses it on
  // its own.
  GreedyHarness h(bard());
  h.out.mip_primal_bound = -100.0;
  h.out.mip_solution = {3.0, 6.0, 0, 0, 0, 0, 0};
  const bool found = h.driver.greedy_compute_root(&h.out, h.points());
  REQUIRE(found);
  const HeurCandidate c = h.driver.greedy_candidate(found);
  CHECK(c.found);
  CHECK(c.obj == Approx(-7.0).margin(1e-9));
  CHECK(c.obj > h.out.mip_primal_bound);
}

TEST_CASE("driver-completion-on-the-ledger", "[greedy][driver]") {
  // The completion is admitted with the ledger's floor 1 and charged to
  // the account it was admitted on (no point in hand: N); with both
  // accounts below the floor it is refused, a skip on its row.
  using A = beers::core::HeuristicLedger::Account;
  {
    GreedyHarness h(bard());
    h.out.mip_solution = {3.0, 6.0, 0, 0, 0, 0, 0};
    REQUIRE(h.driver.admit_completion(h.points(), "greedy-root"));
    const bool found = h.driver.greedy_compute_root(&h.out, h.points());
    REQUIRE(found);
    CHECK(h.driver.greedy_candidate(found).found);
    CHECK(h.budget.ledger.spent(A::kN) > 0.0);
    CHECK(h.budget.ledger.spent(A::kP) == 0.0);
  }
  {
    GreedyHarness h(bard());
    h.budget.ledger.charge(h.budget.ledger.admit(false, 0.0, kHighsInf),
                           h.budget.ledger.left(A::kN) - 0.5);
    h.budget.ledger.charge(h.budget.ledger.admit(true, 0.0, kHighsInf),
                           h.budget.ledger.left(A::kP) - 0.5);
    CHECK_FALSE(h.driver.admit_completion(h.points(), "greedy-root"));
  }
}

TEST_CASE("driver-polish-cap-is-the-grant", "[greedy][driver]") {
  // The polish's cap is min(C, account left): a grant below 1 stays below 1
  // (no floor lifts 0.3 left to a cap of 1).
  using A = beers::core::HeuristicLedger::Account;
  GreedyHarness h(bard());
  h.budget.ledger.charge(h.budget.ledger.admit(false, 0.0, kHighsInf),
                         h.budget.ledger.left(A::kN) - 0.5);
  const auto g = h.budget.ledger.admit(false, h.options.limits.polish_floor,
                                       h.options.limits.polish_cap);
  REQUIRE(g.admitted);
  CHECK(g.cap <= 0.5);
  CHECK(h.driver.polish_cap(g, &h.out) == g.cap);
  CHECK(h.driver.polish_cap(g, &h.out) < 1.0);
}

TEST_CASE("driver-polish-runs-on-its-grant", "[greedy][driver]") {
  // The same through polish_candidate: with the polish's floor at 0 and N
  // spent, the call is admitted on a grant of 0 and the engine gets a cap
  // of 0, so it does not polish (a run, stopped at its cap).  A cap lifted
  // to a floor of 1 would polish the completion at x = 1.4 to -7, as it
  // does with 0.5 left.
  using A = beers::core::HeuristicLedger::Account;
  using P = HeurCandidate::Producer;
  using T = beers::core::HeuristicResults::Tally;
  HeurCandidate src = candidate(P::kGreedy, -5.0, {1.4, 1.6});
  src.duals = {1, 0, 0, 0, 0};
  const auto polish_with_left = [&](double left) {
    GreedyHarness h(bard());
    h.options.limits.polish_floor = 0.0;
    h.budget.ledger.charge(h.budget.ledger.admit(false, 0.0, kHighsInf),
                           h.budget.ledger.left(A::kN) - left);
    REQUIRE(h.budget.ledger.left(A::kN) == Approx(left).margin(1e-12));
    const HeurCandidate pc =
        h.driver.polish_candidate(src, {}, &h.out, h.points());
    REQUIRE(h.results.tallies_.size() == 1);
    const T& t = h.results.tallies_[0];
    CHECK(t.calls == 1);
    CHECK(t.stops[T::kSkipped] == 0);
    return std::make_pair(pc, t.stops[T::kCap]);
  };
  const auto none = polish_with_left(0.0);
  CHECK_FALSE(none.first.found);
  CHECK(none.first.effort == 0.0);
  CHECK(none.second == 1);
  const auto some = polish_with_left(0.5);
  REQUIRE(some.first.found);
  CHECK(some.first.obj == Approx(-7.0).margin(1e-9));
  CHECK(some.second == 0);
}

TEST_CASE("driver-without-a-point-or-an-engine", "[greedy][driver]") {
  {
    // a published point shorter than the primal columns
    GreedyHarness h(bard());
    h.out.mip_solution = {3.0};
    CHECK_FALSE(h.driver.greedy_compute_root(&h.out, h.points()));
    CHECK_FALSE(h.driver.greedy_candidate(false).found);
  }
  {
    GreedyHarness h(bard());
    h.greedy.engine.reset();
    h.out.mip_solution = {3.0, 6.0, 0, 0, 0, 0, 0};
    CHECK_FALSE(h.driver.greedy_compute_root(&h.out, h.points()));
    const HeurCandidate c = h.driver.greedy_candidate(false);
    CHECK_FALSE(c.found);
    CHECK(h.results.heur_results_.empty());
  }
}

TEST_CASE("driver-polish-improvement-bar", "[greedy][driver]") {
  // The completion at x = 1.4 (F = -5) polishes to -7.  The polish is kept
  // only when it beats every integral, non-user candidate in hand by more
  // than 1e-6 * max(1, |best|) (7e-6 here).
  using P = HeurCandidate::Producer;
  const HeurCandidate src = candidate(P::kGreedy, -5.0, {1.4, 1.6});
  auto polished = [&](std::vector<HeurCandidate> cands) {
    GreedyHarness h(bard());
    HeurCandidate s = src;
    s.duals = {1, 0, 0, 0, 0};
    const HeurCandidate pc =
        h.driver.polish_candidate(s, cands, &h.out, h.points());
    if (pc.found) {
      CHECK(pc.obj == Approx(-7.0).margin(1e-9));
      CHECK(std::strcmp(pc.tag, "[round-cand]") == 0);
      CHECK(pc.producer == P::kRound);
      REQUIRE(pc.xy.size() == 2);
      CHECK(pc.xy[kX] == Approx(1.0).margin(1e-9));
    }
    return pc.found;
  };
  CHECK(polished({}));
  CHECK_FALSE(polished({candidate(P::kPadm, -8.0, {4, 4})}));
  // user points do not count, nor do candidates without a point
  CHECK(polished({candidate(P::kUser, -8.0, {4, 4})}));
  HeurCandidate lost = candidate(P::kPadm, -8.0, {4, 4});
  lost.found = false;
  CHECK(polished({lost}));
  // the tolerance, on either side
  CHECK_FALSE(polished({candidate(P::kPadm, -7.0 + 6.3e-6, {1, 2})}));
  CHECK(polished({candidate(P::kPadm, -7.0 + 7.7e-6, {1, 2})}));
}

TEST_CASE("driver-objectives-include-the-objective-constant",
          "[greedy][driver]") {
  // Bard's model with the leader objective constant c (objective-row RHS
  // -c).  The bounds include c, so a candidate's objective must too: the
  // completion at x = 3 is F = -7 + c, on the dual bound -7 + c (the root
  // pass's at_bound stop), and the polish of the completion at x = 1.4
  // (F = -5 + c) is -7 + c, an improvement in the same space.
  for (const double c : {50.0, -50.0}) {
    CAPTURE(c);
    std::string mps = models::bard_mps();
    const std::string rhs = "RHS\n";
    mps.insert(mps.find(rhs) + rhs.size(),
               "    RHS       OBJ          " + std::to_string(-c) + "\n");
    const auto kkt = models::build_kkt("bardc", mps, models::bard_aux());
    GreedyHarness h(kkt->model());
    REQUIRE(h.v.data.ul_obj_const == c);
    h.facts.gap.rel_gap = 1e-4;
    h.facts.gap.abs_gap = 1e-6;
    h.facts.gap.feastol = 1e-6;
    h.out.mip_dual_bound = -7.0 + c;
    h.out.mip_solution = {3.0, 6.0, 0, 0, 0, 0, 0};
    const bool found = h.driver.greedy_compute_root(&h.out, h.points());
    REQUIRE(found);
    const HeurCandidate gc = h.driver.greedy_candidate(found);
    REQUIRE(gc.found);
    CHECK(gc.obj == Approx(-7.0 + c).margin(1e-9));
    CHECK(h.points().at_bound(gc.obj, h.facts.gap));
    // the polish compares its objective with the completion's
    h.out.mip_dual_bound = -kHighsInf;
    h.out.mip_solution = {1.4, 6.0, 0, 0, 0, 0, 0};
    const bool found14 = h.driver.greedy_compute_root(&h.out, h.points());
    REQUIRE(found14);
    const HeurCandidate src = h.driver.greedy_candidate(found14);
    REQUIRE(src.found);
    CHECK(src.obj == Approx(-5.0 + c).margin(1e-9));
    const HeurCandidate pc =
        h.driver.polish_candidate(src, {}, &h.out, h.points());
    REQUIRE(pc.found);
    CHECK(pc.obj == Approx(-7.0 + c).margin(1e-9));
  }
}

TEST_CASE("driver-polish-bar-counts-only-integral-candidates",
          "[greedy][driver]") {
  // Integer x: a fractional candidate carries a relaxation-grade objective
  // and does not count.  The source (1, 1.75), F = -6, is on the R1 pattern
  // below its face; its polish fixes x = 1 and gives y = 2, F = -7.  A
  // fractional -8 does not block it, an integral one does.
  using P = HeurCandidate::Producer;
  auto polished = [&](std::vector<HeurCandidate> cands) {
    GreedyHarness h(bard_int());
    HeurCandidate s = candidate(P::kGreedy, -6.0, {1.0, 1.75});
    s.duals = {1, 0, 0, 0, 0};
    const HeurCandidate pc =
        h.driver.polish_candidate(s, cands, &h.out, h.points());
    if (pc.found) CHECK(pc.obj == Approx(-7.0).margin(1e-9));
    return pc.found;
  };
  CHECK(polished({}));
  CHECK(polished({candidate(P::kPadm, -8.0, {1.5, 2.0})}));
  CHECK_FALSE(polished({candidate(P::kPadm, -8.0, {2.0, 2.0})}));
}

TEST_CASE("driver-hands-the-feasibility-tolerance-to-the-dual-gate",
          "[greedy][driver][gate]") {
  // adopt_effective_bounds: the engine takes the effective box and the
  // MIP's feasibility tolerance as its gate tolerance (dual-gate-tolerance
  // above, through the driver).
  for (const bool violated : {false, true}) {
    CAPTURE(violated);
    GreedyHarness h(bard());
    model_bounds(bard(), h.facts.eff_lb_, h.facts.eff_ub_);
    h.facts.eff_lb_[kL3] = violated ? 0.75 + 1e-7 : 0.75 - 1e-7;
    h.options.feasibility_tol = 0.25;
    h.driver.adopt_effective_bounds(false);
    h.out.mip_solution = {3.0, 6.0, 0, 0, 0, 0, 0};
    REQUIRE(h.driver.greedy_compute_root(&h.out, h.points()));
    CHECK(h.greedy.engine->sel_checked() == 1);
    CHECK(h.greedy.engine->sel_violated() == (violated ? 1 : 0));
  }
}
