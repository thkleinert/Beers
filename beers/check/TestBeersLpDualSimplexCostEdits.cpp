// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The cost part of beers-test-lp-dual-simplex: cost edits and primal phase
// 2.  Hand cases (Unbounded, reversal, raw costs on a cold solve) and random
// cost-edit sequences (mixed with bound edits, iteration limits, methods
// auto / dual / primal) checked by the certificates;
// checkpoints across cost edits (lean round trip, restore of a checkpoint
// with edited costs, full cost diff back).  Also a primal tolerance changed
// in place (run with the hand part) and checkpoint/restore with outstanding
// shifts (whole state, eligible partition, next solve vs cold; run with the
// random part).
#include "BeersLpDualSimplexTestSupport.hpp"

namespace beers_lp_dual_simplex_test {

// Random cost edits of one round (applied to md): 1..6 columns, each to 0,
// 1 (in the column's cost units), its original cost, a fresh random cost
// or (allowUnbounded) a cost pointing at an unboxed side.
std::vector<CostEdit> randomCostEdits(std::mt19937& rng, LpModel& md, const std::vector<double>& c0,
                                         bool allowUnbounded) {
  std::uniform_real_distribution<double> U(0, 1);
  std::vector<CostEdit> out;
  const int n = md.num_col;
  const int ne = 1 + int(U(rng) * 6);
  for (int e = 0; e < ne; ++e) {
    const int j = int(U(rng) * n);
    const double unit = c0[size_t(j)] != 0 ? std::fabs(c0[size_t(j)]) : 1.0;
    const double lo = md.col_lower[size_t(j)], up = md.col_upper[size_t(j)];
    const double kind = U(rng);
    double c;
    if (kind < 0.25) c = 0;
    else if (kind < 0.45) c = unit;
    else if (kind < 0.6) c = c0[size_t(j)];
    else if (kind < 0.9) c = std::round(U(rng) * 20 - 10) * unit * 0.1;
    else c = -unit;
    // Keep the LP bounded unless asked: a cost may only point at a finite side.
    if (!allowUnbounded) {
      if (c < 0 && !std::isfinite(up)) c = -c;
      if (c > 0 && !std::isfinite(lo)) c = std::isfinite(up) ? -c : 0.0;
    }
    md.col_cost[size_t(j)] = c;
    out.push_back({LpIndex(j), c});
  }
  return out;
}

Edits fullEditsWithCosts(const LpModel& md) {
  Edits full = fullEdits(md);
  full.colCost = md.col_cost.data();
  return full;
}

struct CostStats {
  int64_t primalEntries = 0, primalIterations = 0, dualIterations = 0, boundPerturbations = 0,
          primalFlips = 0, rebuilds = 0, cleanupRuns = 0, midRestores = 0, endRestores = 0;
};

void testCostEditSeed(uint32_t seed, int trials, RandomStats& st, CostStats& cs) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> U(0, 1);
  for (int trial = 0; trial < trials; ++trial) {
    const int m = 2 + int(U(rng) * 40), n = 2 + int(U(rng) * 60);
    const bool bad = trial % 3 == 2;
    RandomLp R = makeRandom(rng, m, n, 0.05 + U(rng) * 0.3, bad);
    LpModel md = R.md;
    DualSimplex ds;
    // BEERS_TEST_LP_FUZZ_LANE=1: the lambda-cleanup lane's configuration:
    // approximate DSE update (primal weights follow it), tolP 1e-9.
    static const bool lane = std::getenv("BEERS_TEST_LP_FUZZ_LANE") && std::atoi(std::getenv("BEERS_TEST_LP_FUZZ_LANE")) != 0;
    if (lane) {
      ds.config().weightUpdate = 2;
      ds.tolerances().primal = 1e-9;
    }
    if (!ds.load(md)) {
      check(false, "costedit load");
      continue;
    }
    // Knob coverage: weight update, bound perturbation, entry perturbation
    // of the dual path (the cleanup instance runs it off).  The first draw
    // is unused; it keeps each seed's trials, which the captured cases
    // below are named after.
    (void)U(rng);
    ds.testHooks().overrides.primalExactWeights = U(rng) < 0.8;
    if (lane) ds.testHooks().overrides.primalExactWeights = -1;
    ds.testHooks().overrides.primalPerturb = U(rng) < 0.8;
    if (U(rng) < 0.3) ds.testHooks().overrides.primalPerturbAfter = 0;
    ds.config().entryPerturb = U(rng) < 0.5;
    // Lane perturbation (the cleanup lane form on LPs with >= 1000
    // rows): the perturbation also on cold solves and with free structurals.
    if (lane && ds.config().entryPerturb) {
      ds.config().perturbColdSolves = true;
      ds.config().perturbFreeAbort = 0;
    }
    if (std::getenv("BEERS_TEST_LP_FULL_VERIFY")) ds.testHooks().overrides.incrementalVerify = false;
    Request req;
    LpBasis none;
    const Result r0 = ds.solveFromBasis(none, req);
    const std::string tag = "costedit seed " + std::to_string(seed) + " trial " + std::to_string(trial) +
                            " m=" + std::to_string(m) + " n=" + std::to_string(n);
    checkResult(tag + " cold", md, ds, r0, inf, st);
    if (r0.status != Status::kOptimal) continue;
    const LpModel md0 = md;
    Checkpoint cp0, cpMid;
    ds.checkpoint(cp0);
    LpModel mdMid;
    double midObjective = 0;
    bool haveMid = false;
    const std::vector<double> cl0 = md.col_lower, cu0 = md.col_upper;
    const Counters c0 = ds.counters();
    for (int round = 0; round < 8; ++round) {
      const std::string rtag = tag + " round " + std::to_string(round);
      // BEERS_TEST_LP_COST_CAPTURE=seed,trial,round,path: the round's start (model,
      // basis, knobs) and edits as a CostRegression initializer.
      bool capture = false;
      std::string capPath;
      LpModel capMd;
      LpBasis capBasis;
      if (const char* cap = std::getenv("BEERS_TEST_LP_COST_CAPTURE")) {
        unsigned cs0 = 0;
        int ct = -1, cr = -1;
        char buf[512] = {0};
        if (std::sscanf(cap, "%u,%d,%d,%511s", &cs0, &ct, &cr, buf) == 4 && cs0 == seed && ct == trial &&
            cr == round) {
          capture = true;
          capPath = buf;
          capMd = md;
          ds.getBasis(capBasis);
        }
      }
      Edits ed;
      ed.costs = randomCostEdits(rng, md, md0.col_cost, U(rng) < 0.1);
      if (U(rng) < 0.35) {
        Edits be = randomEdits(rng, md, ds, cl0, cu0);
        ed.cols = be.cols;
        ed.rows = be.rows;
      }
      Request q;
      const double mk = U(rng);
      q.method = mk < 0.7 ? Method::kAuto : mk < 0.85 ? Method::kDual : Method::kPrimal;
      if (capture) {
        FILE* f = std::fopen(capPath.c_str(), "w");
        if (f) {
          auto vec = [&](const char* name, const std::vector<double>& v) {
            std::fprintf(f, "  /*%s*/ {", name);
            for (size_t k = 0; k < v.size(); ++k) std::fprintf(f, "%s%.17g", k ? ", " : "", v[k]);
            std::fprintf(f, "},\n");
          };
          auto ivec = [&](const char* name, const auto& v) {
            std::fprintf(f, "  /*%s*/ {", name);
            for (size_t k = 0; k < v.size(); ++k) std::fprintf(f, "%s%d", k ? ", " : "", int(v[k]));
            std::fprintf(f, "},\n");
          };
          std::fprintf(f, "{\"%s\", %d, %d, %d, %d, %d, %d, %.17g,\n", rtag.c_str(),
                       int(ds.testHooks().overrides.primalExactWeights), int(ds.testHooks().overrides.primalPerturb), ds.testHooks().overrides.primalPerturbAfter, int(ds.config().entryPerturb),
                       int(q.method), capMd.num_row, capMd.offset);
          vec("cost", capMd.col_cost);
          vec("col_lower", capMd.col_lower);
          vec("col_upper", capMd.col_upper);
          vec("row_lower", capMd.row_lower);
          vec("row_upper", capMd.row_upper);
          ivec("a_start", capMd.a_start);
          ivec("a_index", capMd.a_index);
          vec("a_value", capMd.a_value);
          ivec("col_status", capBasis.col_status);
          ivec("row_status", capBasis.row_status);
          std::fprintf(f, "  /*cost edits*/ {");
          for (size_t k = 0; k < ed.costs.size(); ++k)
            std::fprintf(f, "%s{%d, %.17g}", k ? ", " : "", int(ed.costs[k].index), ed.costs[k].cost);
          std::fprintf(f, "},\n  /*col edits*/ {");
          for (size_t k = 0; k < ed.cols.size(); ++k)
            std::fprintf(f, "%s{%d, %.17g, %.17g}", k ? ", " : "", int(ed.cols[k].index), ed.cols[k].lower,
                         ed.cols[k].upper);
          std::fprintf(f, "},\n  /*row edits*/ {");
          for (size_t k = 0; k < ed.rows.size(); ++k)
            std::fprintf(f, "%s{%d, %.17g, %.17g}", k ? ", " : "", int(ed.rows[k].index), ed.rows[k].lower,
                         ed.rows[k].upper);
          std::fprintf(f, "}},\n");
          std::fclose(f);
        }
      }
      Result wr;
      if (U(rng) < 0.15) {
        Request lq = q;
        lq.iterationLimit = 1 + int(U(rng) * 5);
        wr = ds.solve(ed, lq);
        if (wr.status == Status::kIterationLimit) {
          ++st.limits;
          if (wr.objectiveIsBound) {
            ++st.limitBounds;
            const double L = lagrangeCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
            check(L >= wr.objective - 1e-9 * (1 + std::fabs(wr.objective)),
                  rtag + " limit bound " + fmt(wr.objective) + " independent L " + fmt(L));
          }
          Edits none2;
          wr = ds.solve(none2, q);
        }
      } else {
        wr = ds.solve(ed, q);
      }
      checkResult(rtag, md, ds, wr, inf, st);
      if (wr.status == Status::kUnreliable) break;  // state invalid
      {
        // Every round's checkpoint (incremental bound / cost lists
        // after cost and bound edits) expands to the live state.
        Checkpoint cpRound;
        ds.checkpoint(cpRound);
        check(statesEqual(ds.state(), expanded(ds, cpRound)), rtag + " checkpoint round trip");
      }
      if (!haveMid && wr.status == Status::kOptimal && round >= 2) {
        ds.checkpoint(cpMid);
        check(statesEqual(ds.state(), expanded(ds, cpMid)), rtag + " lean checkpoint round trip (edited costs)");
        mdMid = md;
        midObjective = wr.objective;
        haveMid = true;
      }
    }
    const Counters& c1 = ds.counters();
    cs.primalEntries += c1.primalEntries - c0.primalEntries;
    cs.primalIterations += c1.primalPhase2Iterations - c0.primalPhase2Iterations;
    cs.dualIterations += c1.iterations - c0.iterations;
    cs.boundPerturbations += c1.boundPerturbations - c0.boundPerturbations;
    cs.primalFlips += c1.primalFlips - c0.primalFlips;
    cs.rebuilds += c1.primalRebuilds - c0.primalRebuilds;
    cs.cleanupRuns += c1.primalRuns - c0.primalRuns - (c1.primalEntries - c0.primalEntries);
    if (haveMid) {
      // The checkpoint carries its costs: restored bitwise, the next solve at
      // its bounds and costs is a zero-pivot Optimal at its objective.
      check(ds.activate(cpMid), tag + " mid activate");
      check(statesEqual(ds.state(), expanded(ds, cpMid)), tag + " mid restore: state differs from checkpoint");
      check(ds.testHooks().checkEligible(), tag + " mid restore: eligible partition");
      const Result rm = ds.solve(fullEditsWithCosts(mdMid), req);
      check(rm.status == Status::kOptimal && rm.zeroPivot &&
                std::fabs(rm.objective - midObjective) <= 1e-9 * std::max(1.0, std::fabs(midObjective)),
            tag + " mid restore re-solve " + statusName(rm.status) + " " + fmt(rm.objective) + " vs " +
                fmt(midObjective));
      ++cs.midRestores;
      // From the restored state, the full diff back to the original costs and
      // bounds (primal phase 2 when it stays primal feasible) must reach the
      // original optimum.
      Request pq;
      pq.method = U(rng) < 0.5 ? Method::kPrimal : Method::kAuto;
      const Result rb = ds.solve(fullEditsWithCosts(md0), pq);
      checkResult(tag + " back to the original costs", md0, ds, rb, inf, st);
    }
    // Restore of the cold optimum (original costs) and its zero-pivot re-solve.
    check(ds.activate(cp0), tag + " activate");
    check(statesEqual(ds.state(), expanded(ds, cp0)), tag + " restored state equals checkpoint");
    check(ds.testHooks().checkEligible(), tag + " restored eligible partition");
    const Result rr = ds.solve(fullEditsWithCosts(md0), req);
    check(rr.status == Status::kOptimal && rr.zeroPivot &&
              std::fabs(rr.objective - r0.objective) <= 1e-9 * std::max(1.0, std::fabs(r0.objective)),
          tag + " restore re-solve " + statusName(rr.status) + " " + fmt(rr.objective) + " vs " +
              fmt(r0.objective));
    ++cs.endRestores;
  }
}

// Hand cases: an edit that makes the LP unbounded (Unbounded with a
// verified ray from the primal path), its reversal (back to the optimum),
// and a cold solve with costs passed raw.
void testCostEditHand() {
  // min x0 + x1 s.t. x0 - x1 <= 1, x0 - 2 x1 <= 4, x >= 0.
  Dense A{2, 2, {1, -1, 1, -2}};
  LpModel md = toModel(A, {1, 1}, {0, 0}, {inf, inf}, {-inf, -inf}, {1, 4});
  DualSimplex ds;
  ds.config().entryPerturb = false;
  check(ds.load(md), "costedit-hand load");
  Request req;
  LpBasis none;
  Result r = ds.solveFromBasis(none, req);
  check(r.status == Status::kOptimal && std::fabs(r.objective) <= 1e-12, "costedit-hand cold optimum 0");
  // c = (-1, -1): x0 = 1 + t, x1 = t is feasible for every t >= 0: unbounded.
  Edits ed;
  ed.costs = {{0, -1.0}, {1, -1.0}};
  r = ds.solve(ed, req);
  check(r.status == Status::kUnbounded, std::string("costedit-hand unbounded: ") + statusName(r.status) +
                                               " " + declineName(r.reason));
  // Unbounded leaves a valid (primal feasible) state: back to c = (1, 1).
  ed.costs = {{0, 1.0}, {1, 1.0}};
  r = ds.solve(ed, req);
  check(r.status == Status::kOptimal && std::fabs(r.objective) <= 1e-9,
        std::string("costedit-hand back to the optimum: ") + statusName(r.status) + " " + fmt(r.objective));
  // c = (-1, 3): x0 <= 1 + x1 gives -x0 + 3 x1 >= -1 + 2 x1: optimum -1 at (1, 0).
  ed.costs = {{0, -1.0}, {1, 3.0}};
  md.col_cost = {-1.0, 3.0};
  r = ds.solve(ed, req);
  check(r.status == Status::kOptimal && std::fabs(r.objective + 1) <= 1e-9,
        std::string("costedit-hand primal phase 2: ") + statusName(r.status) + " " + fmt(r.objective));
  check(ds.counters().primalEntries >= 1, "costedit-hand: primal phase 2 not entered");
  // Cold solve with raw costs (the pending-engine path).
  DualSimplex cold;
  cold.config().entryPerturb = false;
  LpModel md1 = md;
  md1.col_cost = {1.0, 1.0};
  check(cold.load(md1), "costedit-hand cold load");
  Edits raw;
  raw.costs = {{0, -1.0}, {1, 3.0}};
  r = cold.solveFromBasis(none, req, WeightMode::kExactIfSmall, &raw);
  check(r.status == Status::kOptimal && std::fabs(r.objective + 1) <= 1e-9,
        std::string("costedit-hand raw costs: ") + statusName(r.status) + " " + fmt(r.objective));
  std::cout << "costedit-hand: ok\n";
}


// Zero-cost recession rays.  min x2 s.t. x0 - x1 = 0, x0 + x2 >= 1,
// x0, x1 >= 0 unbounded above, 0 <= x2 <= 10.  x0 = x1 = t grows without
// bound at cost c0 t.  A cost edit c0 = -5e-9 (-0.05 tolD) leaves an
// unboxed wrong sign beyond the 0.01 tolD cleanup threshold whose primal
// direction is unblocked but improves by less than the dual tolerance: the
// lambda-cleanup lane on enigma hit exactly this (zero-cost lambda rays,
// d_q noise of y ~ 1e7) and declined (unproven_unbounded /
// dual_infeasible_after_shift).  Certified as a zero-cost ray it is
// exempted: Optimal.  Without the exemption: the decline.  A real
// improvement (c0 = -1e-3) stays Unbounded.
void testZeroCostRay() {
  Dense A{2, 3, {1, -1, 0, 1, 0, 1}};
  const LpModel md = toModel(A, {0, 0, 1}, {0, 0, 0}, {inf, inf, 10}, {0, 1}, {0, inf});
  for (int on : {1, 0}) {
    for (int method : {0, 2}) {
      DualSimplex ds;
      ds.config().entryPerturb = false;
      ds.testHooks().overrides.rayExemptOn = on != 0;
      const std::string tag = std::string("zero-cost ray exempt=") + std::to_string(on) + " method=" +
                              std::to_string(method);
      check(ds.load(md), tag + " load");
      Request req;
      LpBasis none;
      Result r = ds.solveFromBasis(none, req);
      check(r.status == Status::kOptimal && std::fabs(r.objective) <= 1e-12, tag + " cold optimum 0");
      Edits ed;
      ed.costs = {{0, -5e-9}};
      req.method = method == 0 ? Method::kAuto : Method::kPrimal;
      r = ds.solve(ed, req);
      if (on) {
        check(r.status == Status::kOptimal && std::fabs(r.objective) <= 1e-6,
              tag + " tiny improvement: " + statusName(r.status) + " " + declineName(r.reason) + " " +
                  fmt(r.objective));
        check(ds.counters().rayExempts >= 1, tag + " no exemption counted");
      } else {
        check(r.status != Status::kOptimal || ds.counters().rayExempts == 0, tag + " exemption while off");
        check(r.status != Status::kUnbounded, tag + " tiny improvement claimed Unbounded");
      }
      // A real improvement along the same ray stays Unbounded.
      DualSimplex ub;
      ub.config().entryPerturb = false;
      ub.testHooks().overrides.rayExemptOn = on != 0;
      check(ub.load(md), tag + " load 2");
      req.method = Method::kAuto;
      r = ub.solveFromBasis(none, req);
      ed.costs = {{0, -1e-3}};
      req.method = method == 0 ? Method::kAuto : Method::kPrimal;
      r = ub.solve(ed, req);
      check(r.status == Status::kUnbounded,
            tag + " real improvement: " + statusName(r.status) + " " + declineName(r.reason));
    }
  }
  std::cout << "zero-cost-ray: ok\n";
}

// Regressions of the long cost-edit fuzz (BEERS_TEST_LP_FUZZ=1): seed 1 trial 1745
// round 5 and seed 4 trial 1082 round 7, captured with
// BEERS_TEST_LP_COST_CAPTURE=seed,trial,round,path (round start: model, basis,
// knobs; then the round's edits).  Both ended Optimal, KKT-clean at 1e-7,
// but 3.5e-6 / 2.8e-5 relative ABOVE the optimum: a ranged row at a bound
// whose dual was wrong-signed within tolD (row 13 y = 2.1e-8, range 3.2e4;
// row 7 y = -3.3e-8, range 4.9e4).  Primal phase 2 prices boxed variables at
// tolD and the verification hands only structurals to the flip cleanup, so
// nothing flipped the logical.  Fixed by the boxed scan that runs at every
// Optimal exit.
struct CostRegression {
  const char* name;
  int primalExactWeights, primalPerturb, primalPerturbAfter, entryPerturb, method, m;
  double offset;
  std::vector<double> cost, colLower, colUpper, rowLower, rowUpper;
  std::vector<int> aStart, aIndex;
  std::vector<double> aValue;
  std::vector<int> colStatus, rowStatus;
  std::vector<CostEdit> costs;
  std::vector<BoundEdit> cols, rows;
  // The optimum after the edits (the regressions of Optimal rounds): the
  // value both the engine and the HiGHS simplex compute (they agree to
  // 1e-15 relative); each optimal answer is confirmed by the KKT check.
  double knownOptimum = 0;
};

const std::vector<CostRegression>& costRegressions() {
  static const std::vector<CostRegression> cases = {
{"costedit seed 1 trial 1745 m=40 n=34 round 5", 1, 1, 3, 1, 2, 40, 6.8985314569907707,
  /*cost*/ {-0, 0, -100, -20, -0.002, -0.70000000000000007, 0, 0, 1000, -1.1000000000000001, -100, 3.6000000000000001, 0.0030000000000000001, 5000, 0.059999999999999998, 0.040000000000000001, 6, 0, 700, -8000, 0.060000000000000005, 0, -5000, 600, -3000, 0.40000000000000002, 0.40000000000000002, -5, 0, -0, 0, 0.10000000000000001, -300, 0},
  /*col_lower*/ {0, 0, -inf, 0.20000000000000001, -inf, 0, 0, -inf, 0, -inf, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -inf, 0, 0, 0, 0, 0, 1, 0, 1, -inf, 0, 0.02, -inf},
  /*col_upper*/ {2000, 0.002, 0.5, 0.20000000000000001, 5000, 20, 100, inf, inf, 50, 0.01, 1, 2000, 0.002, 500, 500, inf, 0.30000000000000004, 0.040000000000000001, 0.002, inf, inf, 0.0050000000000000001, 0.01, 0.0030000000000000001, 20, 10, 1, 0.01, 1, 0.0050000000000000001, 30, 0.02, inf},
  /*row_lower*/ {-190.24700361674306, 0.002429445378900265, -inf, -inf, 5077.9443865637813, -inf, -inf, 0.0073329355441007806, 0.009945287428720492, -inf, -inf, -0.0090198657719383138, -9086.1963377171669, 475693.39360761148, -16.458995434236279, -0.0035033230661966801, -inf, -1.1689860243983923, -24251.814078960662, 0.34059592125861132, 0.013844891314576094, -242401.89250139054, -1.2216956091887436, -4064.7222677023578, -inf, -0.32502766394420746, -0.00088097358061405375, -inf, -inf, 3.2974153256571048, 0.0036844337621729263, -0.0056023362936045455, -inf, -inf, -inf, -inf, -inf, -inf, -inf, 2404.5289458078178},
  /*row_upper*/ {-190.24700361674306, inf, -266.99456646064772, -0.015319093975197803, 12033.278635507111, -56.879764477245637, 10420.306086727374, 0.0073329355441007806, inf, -0.76476126858416871, -0.78282416858858439, inf, -1225.1734759060682, 507446.83977353718, inf, -0.0035033230661966801, 0.44427703771641958, -1.1689860243983923, inf, 0.34059592125861132, 0.01590166999100668, -242401.89250139054, inf, inf, -61.21981352430938, inf, -0.00057077037924063777, 152931.02432097017, -0.18566409199453571, 5.5551855525178988, inf, -0.0056023362936045455, 0.010734618454735136, 3.3383350130393774, -143618.42567177428, 1.6640796437437428, -0.0012500369772148422, -63334.128224877903, -0.13316175742907624, 2404.5289458078178},
  /*a_start*/ {0, 14, 24, 35, 46, 56, 71, 93, 104, 117, 130, 142, 153, 168, 176, 193, 206, 218, 232, 241, 253, 260, 277, 285, 295, 303, 319, 333, 341, 351, 363, 375, 386, 396, 410},
  /*a_index*/ {1, 2, 3, 4, 5, 6, 11, 19, 23, 25, 26, 33, 34, 37, 1, 6, 13, 21, 24, 28, 29, 30, 32, 33, 2, 5, 7, 8, 11, 13, 16, 18, 24, 30, 37, 1, 7, 8, 9, 12, 13, 21, 24, 25, 34, 38, 0, 2, 6, 10, 20, 22, 23, 29, 34, 38, 1, 3, 4, 5, 8, 12, 13, 14, 18, 21, 22, 23, 29, 33, 37, 0, 1, 4, 5, 6, 7, 8, 10, 12, 13, 15, 19, 23, 26, 28, 31, 32, 33, 34, 35, 38, 39, 0, 1, 5, 12, 13, 15, 17, 25, 32, 36, 38, 1, 2, 5, 12, 16, 17, 18, 23, 25, 29, 30, 35, 38, 5, 8, 9, 16, 18, 21, 24, 27, 29, 30, 34, 36, 37, 1, 2, 4, 16, 17, 18, 24, 25, 31, 32, 36, 39, 3, 4, 5, 9, 14, 15, 20, 22, 24, 34, 37, 6, 7, 10, 12, 14, 18, 19, 22, 23, 24, 29, 34, 37, 38, 39, 0, 5, 10, 11, 19, 20, 29, 35, 4, 10, 11, 12, 13, 20, 21, 22, 24, 25, 27, 28, 32, 34, 35, 37, 39, 6, 10, 13, 19, 23, 24, 29, 30, 31, 32, 34, 38, 39, 2, 3, 5, 10, 13, 23, 26, 31, 33, 36, 37, 38, 5, 10, 13, 14, 15, 19, 22, 23, 24, 31, 33, 35, 38, 39, 7, 10, 12, 22, 23, 26, 27, 37, 38, 3, 4, 6, 7, 10, 14, 18, 20, 23, 24, 25, 32, 2, 3, 12, 25, 27, 28, 31, 2, 8, 10, 13, 16, 17, 18, 20, 21, 24, 25, 26, 28, 31, 32, 35, 38, 2, 4, 6, 14, 17, 29, 35, 39, 2, 3, 5, 14, 23, 24, 29, 35, 38, 39, 11, 13, 23, 24, 33, 34, 36, 39, 1, 3, 5, 9, 10, 16, 17, 19, 20, 21, 25, 29, 30, 33, 34, 37, 0, 1, 6, 7, 9, 13, 16, 23, 29, 33, 35, 37, 38, 39, 5, 7, 9, 15, 18, 26, 32, 37, 0, 3, 13, 14, 15, 16, 18, 23, 35, 36, 2, 6, 7, 10, 12, 20, 23, 28, 32, 35, 36, 39, 2, 5, 8, 11, 12, 15, 18, 23, 26, 32, 34, 36, 0, 1, 9, 10, 14, 21, 23, 26, 33, 34, 36, 7, 8, 12, 17, 20, 23, 26, 27, 30, 34, 3, 9, 10, 15, 21, 22, 23, 25, 27, 28, 33, 35, 36, 38},
  /*a_value*/ {1.9999999999999999e-06, -0.040000000000000001, 1.0000000000000001e-05, 4, -0.0050000000000000001, -9, 1.0000000000000001e-05, 8.9999999999999992e-05, 0.40000000000000002, -8.0000000000000007e-05, -9.9999999999999995e-07, -0.00030000000000000003, -50, -3, -8, 1000000, 20000000, -60000000, -5000, -80, -6000, 3, 10, 600.00000000000011, 500, -20, -0.059999999999999998, -0.040000000000000001, -0.029999999999999999, 800000, -0.29999999999999999, 10000, 70, -0.01, -60000, 0.070000000000000007, 0.040000000000000001, -0.02, -70, -70000, 200000, -300000, -80, -0.5, 100000, -0.20000000000000001, -0.080000000000000002, -0.070000000000000007, -1, -6.0000000000000002e-05, 6.9999999999999999e-06, -0.00080000000000000004, -0.70000000000000007, -0.0070000000000000001, -70, -4.0000000000000003e-05, -0.00050000000000000001, 0.0060000000000000001, -200, -0.20000000000000001, -0.0007000000000000001, -900, -2000, 0.30000000000000004, -500, -9000, 0.090000000000000011, -20, -0.30000000000000004, -0.090000000000000011, -300, -0.20000000000000001, -5.0000000000000002e-05, -50, -0.070000000000000007, -20, 4.0000000000000003e-05, 6.0000000000000002e-05, 0.0001, 80, -500, -6.0000000000000002e-05, 0.0001, -2, -2.0000000000000003e-06, 0.00080000000000000004, -5.0000000000000004e-06, 0.00050000000000000001, 0.0040000000000000001, -100, -0.0050000000000000001, 0.0007000000000000001, -5, -10, 0.0030000000000000001, 5, -10000, 70000, -0.0030000000000000001, -0.60000000000000009, -0.059999999999999998, -0.059999999999999998, 0.00090000000000000008, 0.059999999999999998, 1, -4000, -500, -700000, 7.0000000000000009, 70, -900000, -90000, 5, 800, -0.40000000000000002, 80, -9, -0.80000000000000004, -0.00060000000000000006, -0.70000000000000007, 0.0080000000000000002, -600, -3000, -0.60000000000000009, 3000, 0.60000000000000009, -0.00040000000000000002, -1000, -8.0000000000000007e-05, -400, 0.90000000000000013, -3000, 200000, 9, -80, -400000, 800, -8, -0.090000000000000011, 9, 0.040000000000000001, -60000, 0.029999999999999999, -3000, -9, 8, -6, -0.0040000000000000001, -0.0080000000000000002, -0.70000000000000007, -7, 80000, -3000, 9, -6.0000000000000002e-06, -8.9999999999999992e-05, 8, 0.0070000000000000001, 3, -1.0000000000000001e-05, -0.00080000000000000004, -0.90000000000000002, 0.0090000000000000011, -0.002, 50, -5, -3.0000000000000001e-05, 0.59999999999999998, -90000, -1000, -50, 7, -40, -2, 1000, 100, -40, -0.00059999999999999995, 3.0000000000000001e-05, -100, -500, 2.0000000000000002e-05, 500, 0.006000000000000001, -0.029999999999999999, -0.00080000000000000004, 500, -0.001, -0.00040000000000000002, -100, -0.0030000000000000005, -100, -4, 60, -0.0001, 800, 0.001, 4, -0.040000000000000001, 0.080000000000000002, 6.0000000000000002e-05, -3.0000000000000005e-06, -0.00059999999999999995, 600, 0.00050000000000000001, 9, -70, -0.02, -1, -0.01, 10000, 400, -0.00069999999999999999, -0.00090000000000000008, -0.70000000000000007, 0.00040000000000000002, -1000, 0.080000000000000002, -70, -0.59999999999999998, 700000, -50, 0.02, 0.80000000000000004, 1, 3000, -30, -0.0090000000000000011, -1, 2, -0.70000000000000007, -1000, 0.29999999999999999, -4, -600000, 70, -70000, 0.069999999999999993, -5000000, -900000, -3, 10, 8000000, 3000000, -1, 40, 3000, -4000000, 2, 200000, -10000, -40, -80, -0.10000000000000001, 0.0007000000000000001, -10, 0.00050000000000000001, -100, -0.0007000000000000001, 5.0000000000000004e-06, -40000, 8, -80, -90000000, 10, -1000, 2000000, 3, -80000000, -5000, -50, -0.40000000000000002, -30, -0.5, -70, -700.00000000000011, 100, -40000, 3000000, 10000000, 5000, -300.00000000000006, 6000, -100, -200000, 9000, -5, 600, -500, -60000, -100, 1000, 40, -7.0000000000000009, 60000, -6, 10000000, 800000, -6000, 400, -70000000, 0.10000000000000001, 400000, -0.00090000000000000019, -0.0030000000000000001, 0.10000000000000001, 0.80000000000000004, -0.0089999999999999993, 0.0060000000000000001, -0.030000000000000006, -0.0089999999999999993, -0.0007000000000000001, 8000, 0.001, -0.30000000000000004, 0.00020000000000000001, 0.010000000000000002, -4000, -300, -3, 0.00020000000000000001, -400, -0.00060000000000000006, 0.30000000000000004, 9000, 0.001, -60, -0.80000000000000004, 0.060000000000000012, 0.020000000000000004, 800, 0.0080000000000000002, -70, 4, 0.001, 2, 0.001, 9000, 0.00060000000000000006, 0.029999999999999999, -1000, 10000, -6, 6000000, -900, 0.70000000000000007, -5, -200000, 20000, 10, 0.050000000000000003, 100, -6000, -0.0070000000000000001, 0.059999999999999998, 1000, 0.0050000000000000001, 300, -0.02, -0.040000000000000001, 0.70000000000000007, 0.00050000000000000001, 500, -70000, 3000, 9.0000000000000018, -8, 6000000, -1, -4000000, -500000, 0.40000000000000002, 100, 20000000, -0.69999999999999996, 7, 0.00060000000000000006, -0.90000000000000002, -0.007000000000000001, 0.10000000000000001, -5000, 40, -1.0000000000000001e-05, 0.060000000000000012, 4000, 9.0000000000000019e-05, 1, 0.29999999999999999, 500000, 70, 0.5, -40000, -0.030000000000000002, 9000000, 0.10000000000000001, 4000000, 0.0030000000000000001, 0.30000000000000004, 0.010000000000000002, -0.00040000000000000002, 1000, 0.030000000000000006, -20, 0.0089999999999999993, -1000, 0.001, 0.050000000000000003, 0.020000000000000004, -8.0000000000000007e-05, 0.0060000000000000001},
  /*col_status*/ {2, 1, 1, 0, 1, 1, 1, 1, 1, 1, 2, 2, 1, 1, 1, 1, 1, 2, 1, 1, 0, 1, 1, 1, 2, 2, 0, 0, 1, 0, 1, 1, 0, 1},
  /*row_status*/ {0, 0, 2, 1, 2, 1, 1, 0, 0, 1, 2, 0, 2, 2, 1, 0, 1, 0, 1, 0, 2, 0, 1, 1, 1, 0, 2, 1, 2, 2, 1, 0, 1, 1, 1, 1, 1, 1, 2, 0},
  /*cost edits*/ {{30, 0}, {23, 600}, {18, 490}, {10, -20}},
  /*col edits*/ {},
  /*row edits*/ {},
  /*known optimum*/ -36.6320479918406},
{"costedit seed 4 trial 1082 m=15 n=42 round 7", 1, 1, 0, 0, 0, 15, 9.2235690204034135,
  /*cost*/ {0, -0.0018000000000000004, -0.10000000000000001, 0.30000000000000004, 0.10000000000000001, -6, 0, 10, 0, 90, 9000, 0, 0, -0.80000000000000004, 50, -4, -0.0070000000000000001, 0, 6, 3000, 0, 0, 90, -0.050000000000000003, -0, 0, 0.60000000000000009, 0, -0.0060000000000000001, 0, 0, 0, 50, -700, -0.10000000000000001, 0, 0.050000000000000003, 7, 0.0090000000000000011, 0, -0.10000000000000001, 0},
  /*col_lower*/ {0, 922, 0, 0, 0, 0, 0, 0, 0, 0.30000000000000004, 0, 0, 0, 0, 0, 2, 0, -inf, 0, 0, -inf, 0, 0, 100, 0, -inf, 0, -inf, 0, -inf, -inf, -inf, 0, -inf, 0, -inf, 0, 0, 1711, 0, 0, 0},
  /*col_upper*/ {0.002, 4000, 0, 30, 200, 5, 4, 0.40000000000000002, 0.10000000000000001, 0.30000000000000004, inf, 50, 500, 0, 0, 2, 1000, 0.5, inf, 0, inf, 2, inf, 100, 0, 5000, 20, inf, 3000, inf, inf, inf, inf, 0.050000000000000003, 40, inf, 0, 4, 2000, 3000, 10, 0.30000000000000004},
  /*row_lower*/ {-inf, -159680.5189752607, 0.00035509866856375843, 113.71974827129257, -inf, -inf, 0.56233141249639762, -804993.96778220637, -319.91068221886815, -0.0019843476357397096, -inf, -0.45182262079953256, -inf, -inf, -3207.8569602921411},
  /*row_upper*/ {-63670.328738177894, -159680.5189752607, 0.00035509866856375843, 147.7497286290822, 46568.567075126368, 45736.779221803146, 0.56233141249639762, -756194.27290418511, -283.16429234145028, -0.0019843476357397096, 0.0048581875335063623, inf, 12455.926681791776, 1.7325186005887858, inf},
  /*a_start*/ {0, 3, 8, 10, 15, 18, 22, 27, 31, 35, 39, 44, 50, 53, 55, 59, 60, 63, 66, 71, 73, 78, 82, 85, 91, 95, 101, 104, 108, 112, 116, 119, 121, 125, 128, 131, 135, 140, 143, 148, 153, 155, 157},
  /*a_index*/ {5, 6, 9, 0, 1, 4, 6, 8, 1, 4, 0, 2, 3, 5, 8, 0, 4, 11, 3, 4, 6, 10, 1, 3, 8, 10, 11, 1, 4, 5, 13, 3, 5, 6, 14, 7, 8, 10, 14, 0, 1, 3, 12, 14, 3, 4, 8, 9, 11, 13, 3, 5, 9, 8, 13, 3, 4, 6, 7, 4, 1, 4, 7, 4, 5, 8, 4, 5, 6, 8, 11, 4, 8, 3, 5, 6, 9, 12, 3, 4, 5, 7, 2, 4, 11, 0, 1, 2, 3, 9, 13, 2, 7, 8, 13, 0, 3, 7, 10, 11, 13, 4, 10, 13, 6, 7, 11, 13, 1, 5, 6, 7, 0, 1, 6, 7, 6, 8, 11, 8, 11, 3, 6, 11, 13, 1, 2, 7, 3, 13, 14, 0, 3, 9, 11, 1, 4, 7, 11, 12, 8, 13, 14, 0, 2, 3, 10, 14, 2, 3, 6, 8, 10, 3, 8, 1, 12},
  /*a_value*/ {4000000, -40, 0.60000000000000009, -10, -60, -9, -8.9999999999999992e-05, 0.029999999999999999, 3000, 500, 600, 7.0000000000000007e-05, 5, 300, -3, -50, 20, -0.00089999999999999998, -50, -9000, -0.080000000000000002, -0.0060000000000000001, -40000, 90, 90, 0.0090000000000000011, 0.029999999999999999, -500000, 30000, -30000, -9, 400, 90000, 0.89999999999999991, -5000, 900000, 100, -0.070000000000000007, -6000, -4000000, -10000000, 90000, -1000000, -900000, 3, -700, -5, 2.0000000000000002e-05, -0.010000000000000002, 0.010000000000000002, -0.20000000000000001, 30, -9.0000000000000002e-06, 4, 0.070000000000000007, 600, 90000, 0.80000000000000004, -1000000, 3000, -50, -2, -10, 30000, 50000, -400, 6000, 4000, 0.040000000000000001, -70, 0.050000000000000003, 5000000, -60000, 3000, -400000, -1, -0.069999999999999993, 200000, -30, 6000, 8000, -60000, 0.002, 20000, 0.89999999999999991, -70, -200, -1.0000000000000002e-06, 0.90000000000000002, -6.000000000000001e-06, 0.001, -0.0030000000000000001, -800000, -500, 3.0000000000000004, 3, -0.02, -40, -3.9999999999999998e-06, 8.0000000000000007e-05, 0.00040000000000000002, -600, 0.00040000000000000002, 0.080000000000000016, -40, -30000000, 20, 600.00000000000011, 50, 5, 3.0000000000000001e-05, -70, -8000, 20000, 0.050000000000000003, -90000, 0.0089999999999999993, 1, -0.0030000000000000001, 400, -0.70000000000000007, -800, 0.89999999999999991, -0.10000000000000001, 3.0000000000000004, -8000000, -0.050000000000000003, 9000000, -5, -0.040000000000000008, -70, -90000, 100, -0.0050000000000000001, -0.70000000000000007, 400, 40, -500, -0.001, 80, 20, -0.20000000000000001, -500, -9, 4.9999999999999998e-07, -0.059999999999999998, -9.9999999999999995e-07, 0.40000000000000002, -4.9999999999999998e-07, -0.070000000000000007, -5.0000000000000002e-05, 0.089999999999999997, -3.9999999999999998e-06, 10, -6, 900000, 20000},
  /*col_status*/ {0, 2, 0, 1, 0, 2, 2, 0, 0, 0, 0, 1, 2, 0, 0, 0, 2, 1, 0, 0, 1, 0, 0, 0, 0, 2, 0, 1, 2, 1, 1, 1, 0, 2, 1, 1, 0, 0, 0, 0, 2, 2},
  /*row_status*/ {2, 0, 0, 0, 1, 2, 0, 0, 2, 0, 1, 1, 1, 1, 0},
  /*cost edits*/ {{41, 0}, {1, -0.0030000000000000001}, {40, 0}, {19, 3000}, {27, 1}},
  /*col edits*/ {},
  /*row edits*/ {},
  /*known optimum*/ -57.4209309325595},
  };
  return cases;
}

// Cost-edit rounds whose primal phase 2 ended on an unblocked
// improving ray.  seed 11: an empty column with cost -1.8 (the HiGHS
// simplex: Unknown); the ray e_j is exact, the claim stands.  seed 15: the
// HiGHS simplex says Optimal -188.24, but the exact ray (rational
// arithmetic) is unblocked with c^T r = -2.2e-3 per unit of x_3 while x_45
// moves by 5e4 (its dual tolerance hides it); the float ray leaves rounding residue on equality rows, so the claim
// is declined.  Either way: Unbounded only with an exact certificate.
const std::vector<CostRegression>& unboundedRegressions() {
  static const std::vector<CostRegression> cases = {
{"costedit seed 11 trial 1521 m=27 n=42 round 0", 1, 1, 3, 1, 0, 27, 2.9314138536780505,
  /*cost*/ {3, -6, -4, -2, 0, 6, -8, 1, 5, 0, 7, -7, -3, 0, 7, 2, -4, 2, 1, 6, -2, 0, 9, 6, 8, 0, 1, 1, 9, 3, 1, 7, -10, -4, 4, 9, 7, -9, 5, 1, 0, 3},
  /*col_lower*/ {3, 0, 2, 0, -inf, 0, 0, 0, 1, -inf, 0, 0, 0, -inf, 0, 0, 0, 0, 0, 0, 0, -inf, 0, 0, 0, -inf, 0, 0, 0, 0, 0, 0, 0, -inf, 0, 1, 0, 0, 0, 0, -inf, 0},
  /*col_upper*/ {3, 4, 2, 5, inf, 3, 2, 2, 1, inf, inf, 2, 4, inf, 5, 1, 1, 5, 2, 4, 5, inf, 4, inf, 3, inf, inf, 5, inf, inf, 3, 1, 0, 5, 2, 1, 3, 3, 3, 5, inf, 1},
  /*row_lower*/ {-inf, -inf, -3.1442079346738421, -11.223875454990829, -29.9522573092272, -inf, 10.540421450233115, -18.319939605802745, -inf, -3.8359080343355805, -inf, -inf, -10.085120516998215, 1, -16.452557457596313, -inf, -inf, -0.20479638134721867, -inf, -5.923620937535806, -7.2861897320303495, -inf, -31.806269804665174, 28.124833191436313, -13.294442133271001, 3.2321066748158436, -inf},
  /*row_upper*/ {-5.8589053556813715, -0.98155051127751092, -3.1442079346738421, inf, inf, -4.6834898870873509, 10.540421450233115, -18.319939605802745, -6.0529678210986582, inf, 7.7125688691612817, -16.157024647062972, -10.085120516998215, 1, -12.634993687801664, -19.559637134998511, 4.8110857966842255, -0.20479638134721867, 13.505242106508307, -3.4158074356091861, inf, -13.112985694361296, -24.613463508295215, 34.695782452513221, -8.0810026024457002, 3.2321066748158436, -7.1990142906946488},
  /*a_start*/ {0, 2, 5, 9, 11, 13, 13, 14, 17, 18, 19, 20, 21, 23, 26, 26, 28, 30, 31, 31, 33, 33, 36, 40, 42, 44, 46, 49, 50, 50, 52, 52, 52, 52, 53, 57, 59, 60, 60, 63, 66, 69, 71},
  /*a_index*/ {4, 8, 4, 5, 11, 21, 22, 23, 26, 1, 8, 10, 16, 25, 6, 12, 17, 18, 18, 24, 22, 1, 16, 0, 2, 23, 4, 20, 10, 24, 12, 12, 23, 9, 15, 24, 5, 9, 23, 24, 3, 15, 23, 24, 4, 11, 6, 18, 19, 18, 9, 12, 1, 9, 17, 21, 23, 13, 18, 20, 7, 9, 14, 4, 15, 26, 14, 22, 25, 21, 25},
  /*a_value*/ {-4, -5, -8, -7, 3, -9, -10, 8, 1, 6, 4, 3, -1, 2, -1, 6, 5, 7, 7, 5, -3, -5, 8, -9, -3, -9, -1, -6, 3, 9, 2, 5, -6, 1, -7, 1, -1, 6, 7, -4, -6, -10, 1, -10, -8, -8, 8, 2, -3, -6, -5, -10, -6, -3, -8, -5, 3, 1, -6, -1, -8, -3, -5, 7, 8, -8, -7, -5, -4, 7, 1},
  /*col_status*/ {0, 1, 0, 1, 1, 0, 2, 0, 0, 3, 0, 2, 1, 1, 0, 0, 0, 0, 0, 0, 2, 1, 1, 0, 1, 1, 1, 0, 0, 1, 0, 0, 0, 2, 1, 0, 0, 2, 1, 2, 1, 0},
  /*row_status*/ {1, 1, 0, 1, 0, 1, 0, 0, 2, 1, 2, 2, 0, 1, 1, 2, 2, 0, 1, 1, 1, 1, 1, 0, 2, 0, 1},
  /*cost edits*/ {{23, -6}, {10, -7}, {28, -1.8}, {24, -0.80000000000000004}, {35, 9}},
  /*col edits*/ {},
  /*row edits*/ {}},
{"costedit seed 15 trial 1403 m=9 n=44 round 2", 1, 1, 3, 0, 0, 9, 6.068130438075265,
  /*cost*/ {240, 5000, 0, 0, 8000, -0.0070000000000000001, 0.080000000000000002, 0.0060000000000000001, 0.20000000000000001, -0.10000000000000001, -0.20000000000000001, 0.0060000000000000001, 0, -0.70000000000000007, 0, 0.001, 900, 0, 100, -0.30000000000000004, 0, 0.02, 70, 0.070000000000000007, -10, 0.050000000000000003, -0.099999999999999992, 0.001, 0, 0.5, 4000, 0.029999999999999999, 50, -7000, 110, -3000, 0, 0, 0, -2, -500, -0.0060000000000000001, 0.029999999999999999, -0.0070000000000000001},
  /*col_lower*/ {0, 0, -inf, -inf, 0, 0, 0, 0, 20, 0, -inf, 0, -inf, 10, 0, 0, 0, -inf, 0, 0, -inf, 0, 0, 0, -inf, 0, -inf, 0, -inf, 0, 0, 0, 0, 0, 0, -inf, 0, 0, -inf, 0, 0, 0, 0, 0},
  /*col_upper*/ {0.01, 0.0040000000000000001, inf, inf, 0.002, 1000, inf, inf, 20, 500, 50, inf, inf, 10, 0.10000000000000001, 1000, 0.029999999999999999, inf, 0.10000000000000001, 10, inf, inf, 0.20000000000000001, 100, 0.5, inf, 500, inf, inf, 40, 0.001, 100, 0.40000000000000002, 0.002, inf, 0.0050000000000000001, 5, 0, inf, 0, 0.040000000000000001, 3000, 200, 1000},
  /*row_lower*/ {112058.33891378593, -inf, -0.0017545408603350638, -inf, -20766.268231502909, -inf, -39762.818751440922, -inf, 0.00034688266972984685},
  /*row_upper*/ {163713.95478719944, -16274.972754581315, 0.0058921769673440753, -0.0075060824957585226, -14628.8682225023, 57.935692184392863, -34016.485353424388, 235294.19585484074, 0.00034688266972984685},
  /*a_start*/ {0, 3, 7, 9, 11, 11, 15, 17, 20, 22, 24, 25, 27, 30, 30, 32, 35, 36, 38, 41, 43, 45, 49, 51, 53, 55, 57, 61, 61, 64, 65, 67, 70, 71, 75, 79, 81, 85, 90, 92, 97, 99, 100, 101, 101},
  /*a_index*/ {2, 5, 6, 0, 1, 2, 7, 5, 6, 1, 5, 2, 4, 5, 8, 6, 7, 2, 4, 6, 1, 5, 5, 8, 5, 1, 8, 2, 6, 8, 4, 6, 0, 3, 5, 8, 5, 7, 5, 6, 8, 2, 7, 4, 6, 1, 2, 4, 7, 0, 1, 0, 6, 3, 4, 2, 5, 2, 3, 5, 6, 2, 3, 7, 7, 3, 8, 0, 2, 6, 0, 2, 3, 7, 8, 4, 5, 7, 8, 3, 6, 2, 3, 5, 7, 0, 1, 3, 4, 7, 7, 8, 0, 2, 3, 5, 8, 1, 3, 8, 8},
  /*a_value*/ {0.10000000000000001, 700, 900000, 40000000, -10000000, -5, -60000000, 600, 100000, 50000, 50, 3.9999999999999998e-06, 2, -0.002, -3.0000000000000004e-07, 70, -300, 6.0000000000000002e-06, -9, -1, -300, 0.10000000000000001, 0.070000000000000007, 4.0000000000000007e-06, -0.60000000000000009, -5, 8.0000000000000007e-07, -0.0070000000000000001, -9000, -0.00020000000000000001, -70000, -90000, 50, -9.9999999999999995e-07, -0.002, -0.10000000000000001, -0.080000000000000002, 200, -40, 90000, 0.0040000000000000001, 0.001, -6000, -300000, -400000, 30, -1.0000000000000001e-05, 30, -600, 400000, 20000, -500, -90, -0.040000000000000001, -100000, 5.0000000000000002e-05, 0.10000000000000001, -5.0000000000000002e-05, -9.0000000000000006e-05, 0.040000000000000001, -20, 0.001, -0.0030000000000000001, 60000, 2000, -6, -0.20000000000000001, -900, -6.0000000000000002e-05, -50, 300000, -2, 7, 90000000, -0.40000000000000002, 20000, 70, -600000, 0.0050000000000000001, 3, -5000000, 0.0040000000000000001, -0.0060000000000000001, -7, -10000, -30000000, 1000000, 2, -8000000, -60000000, 90000000, -0.40000000000000002, -70000, 0.0050000000000000001, 0.0040000000000000001, 1, 0.00030000000000000003, -400000, -0.80000000000000004, 2.0000000000000002e-07, -8.0000000000000013e-06},
  /*col_status*/ {0, 1, 1, 3, 0, 2, 0, 0, 0, 2, 2, 0, 1, 0, 0, 2, 0, 3, 0, 2, 1, 0, 0, 0, 2, 0, 2, 0, 1, 0, 0, 0, 0, 2, 0, 2, 2, 0, 1, 0, 2, 2, 0, 2},
  /*row_status*/ {0, 1, 0, 1, 0, 1, 2, 2, 0},
  /*cost edits*/ {{5, -0.0063}, {43, -0.0070000000000000001}, {2, -0.10000000000000001}, {28, 0}, {36, -0.90000000000000002}},
  /*col edits*/ {{40, 0, 0.040000000000000001}, {8, 20, 20}, {36, 0, 2}, {39, 0, 0}},
  /*row edits*/ {}},
  };
  return cases;
}

void testUnboundedRegressions() {
  int certified = 0, declined = 0;
  for (const CostRegression& c : unboundedRegressions()) {
    LpModel md;
    md.num_col = int(c.cost.size());
    md.num_row = c.m;
    md.offset = c.offset;
    md.col_cost = c.cost;
    md.col_lower = c.colLower;
    md.col_upper = c.colUpper;
    md.row_lower = c.rowLower;
    md.row_upper = c.rowUpper;
    md.a_start.assign(c.aStart.begin(), c.aStart.end());
    md.a_index.assign(c.aIndex.begin(), c.aIndex.end());
    md.a_value = c.aValue;
    DualSimplex ds;
    ds.testHooks().overrides.primalExactWeights = c.primalExactWeights != 0;
    ds.testHooks().overrides.primalPerturb = c.primalPerturb != 0;
    ds.testHooks().overrides.primalPerturbAfter = c.primalPerturbAfter;
    ds.config().entryPerturb = c.entryPerturb != 0;
    const std::string tag = std::string("unbounded regression ") + c.name;
    check(ds.load(md), tag + " load");
    LpBasis b;
    b.valid = true;
    b.exact = true;
    for (int v : c.colStatus) b.col_status.push_back(LpBasisStatus(v));
    for (int v : c.rowStatus) b.row_status.push_back(LpBasisStatus(v));
    Request req;
    const Result r0 = ds.solveFromBasis(b, req);
    check(r0.status == Status::kOptimal, tag + " start " + statusName(r0.status));
    Edits ed;
    ed.costs = c.costs;
    ed.cols = c.cols;
    ed.rows = c.rows;
    for (const CostEdit& e : c.costs) md.col_cost[size_t(e.index)] = e.cost;
    for (const BoundEdit& e : c.cols) {
      md.col_lower[size_t(e.index)] = e.lower;
      md.col_upper[size_t(e.index)] = e.upper;
    }
    for (const BoundEdit& e : c.rows) {
      md.row_lower[size_t(e.index)] = e.lower;
      md.row_upper[size_t(e.index)] = e.upper;
    }
    Request q;
    q.method = Method(c.method);
    const Result r = ds.solve(ed, q);
    std::string why;
    if (r.status == Status::kUnbounded) {
      ++certified;
      const bool ok = unboundedCheck(md, ds, &why);
      check(ok, tag + " certificate: " + why);
    } else {
      ++declined;
      check(r.status == Status::kUnreliable, tag + " status " + statusName(r.status));
    }
  }
  check(certified == 1 && declined == 1, "unbounded regressions: certified " + std::to_string(certified) +
                                             " declined " + std::to_string(declined));
  std::cout << "unbounded regressions: certified=" << certified << " declined=" << declined << '\n';
}

void testCostEditRegressions() {
  for (const CostRegression& c : costRegressions()) {
    {
      LpModel md;
      md.num_col = int(c.cost.size());
      md.num_row = c.m;
      md.offset = c.offset;
      md.col_cost = c.cost;
      md.col_lower = c.colLower;
      md.col_upper = c.colUpper;
      md.row_lower = c.rowLower;
      md.row_upper = c.rowUpper;
      md.a_start.assign(c.aStart.begin(), c.aStart.end());
      md.a_index.assign(c.aIndex.begin(), c.aIndex.end());
      md.a_value = c.aValue;
      DualSimplex ds;
      ds.testHooks().overrides.primalExactWeights = c.primalExactWeights != 0;
      ds.testHooks().overrides.primalPerturb = c.primalPerturb != 0;
      ds.testHooks().overrides.primalPerturbAfter = c.primalPerturbAfter;
      ds.config().entryPerturb = c.entryPerturb != 0;
      const std::string tag = std::string("costreg ") + c.name;
      check(ds.load(md), tag + " load");
      LpBasis b;
      b.valid = true;
      b.exact = true;
      for (int v : c.colStatus) b.col_status.push_back(LpBasisStatus(v));
      for (int v : c.rowStatus) b.row_status.push_back(LpBasisStatus(v));
      Request req;
      const Result r0 = ds.solveFromBasis(b, req);
      check(r0.status == Status::kOptimal, tag + " start " + statusName(r0.status));
      Edits ed;
      ed.costs = c.costs;
      ed.cols = c.cols;
      ed.rows = c.rows;
      for (const CostEdit& e : c.costs) md.col_cost[size_t(e.index)] = e.cost;
      for (const BoundEdit& e : c.cols) {
        md.col_lower[size_t(e.index)] = e.lower;
        md.col_upper[size_t(e.index)] = e.upper;
      }
      for (const BoundEdit& e : c.rows) {
        md.row_lower[size_t(e.index)] = e.lower;
        md.row_upper[size_t(e.index)] = e.upper;
      }
      Request q;
      q.method = Method(c.method);
      const Result r = ds.solve(ed, q);
      RandomStats st;
      checkResult(tag, md, ds, r, inf, st);
      check(r.status == Status::kOptimal &&
                std::fabs(r.objective - c.knownOptimum) <= 1e-7 * std::max(1.0, std::fabs(c.knownOptimum)),
            tag + " " + statusName(r.status) + " " + fmt(r.objective) + " known optimum " + fmt(c.knownOptimum));
    }
  }
  std::cout << "costedit regressions: " << costRegressions().size() << " cases\n";
}

void testCostEdits() {
  testCostEditHand();
  testUnboundedRegressions();
  testZeroCostRay();
  testCostEditRegressions();
  std::vector<uint32_t> seeds = {20261019u};
  int trials = 160;
  if (std::getenv("BEERS_TEST_LP_FUZZ")) {
    seeds = {1, 2, 3, 4, 5, 6};
    trials = 2000;
  }
  if (const char* t = std::getenv("BEERS_TEST_LP_FUZZ_TRIALS")) trials = std::atoi(t);
  if (const char* sl = std::getenv("BEERS_TEST_LP_FUZZ_SEEDS")) {
    seeds.clear();
    std::stringstream ss(sl);
    std::string item;
    while (std::getline(ss, item, ',')) seeds.push_back(uint32_t(std::stoul(item)));
  }
  for (uint32_t seed : seeds) {
    RandomStats st;
    CostStats cs;
    const int before = beers_test::failures;
    testCostEditSeed(seed, trials, st, cs);
    std::cout << "costedit seed " << seed << " trials=" << trials << ": solves=" << st.solves
              << " optimal=" << st.optimal << " infeasible=" << st.infeasible << " (certified " << st.certifiedInfeasible << ", exact " << st.exactInfeasible << ", tolerance " << st.toleranceInfeasible << " of which held to the LP as given " << st.toleranceAbsolute << ", mislabelled " << st.mislabelled << ")" << " unbounded=" << st.unbounded
              << " unreliable=" << st.unreliable << " limits=" << st.limits << " (bounded "
              << st.limitBounds << ") primal_entries=" << cs.primalEntries << " primal_it=" << cs.primalIterations
              << " dual_it=" << cs.dualIterations << " cleanup_runs=" << cs.cleanupRuns
              << " bound_perturbations=" << cs.boundPerturbations << " flips=" << cs.primalFlips
              << " rebuilds=" << cs.rebuilds << " mid_restores=" << cs.midRestores
              << " end_restores=" << cs.endRestores << " failures=" << beers_test::failures - before << '\n';
    check(cs.primalEntries > 0, "costedit: primal phase 2 never entered");
  }
}

// The checkpoint test with shifts, deterministic: the release LP of the cleanup test leaves
// cost shifts outstanding at an iteration limit of 0 and 1; checkpoint
// there, 3 edit rounds, activate, compare the whole state, then the next
// solve at the checkpoint's bounds must match a cold solve.
// A primal tolerance changed in place: the loose optimum whose basic
// column sits 5e-7 outside its bound is accepted at 1e-6 without a pivot;
// at 1e-9 the same state is re-tested, pivoted and returned feasible at
// 1e-9, with no reload.  Checkpoints follow the tolerance they are
// activated under, whichever one they were taken under.
void testPrimalToleranceInPlace() {
  // min x + 2 y, x + y >= 3, 0 <= x, y <= 10.
  LpModel md;
  md.num_col = 2;
  md.num_row = 1;
  md.sense = LpSense::kMinimize;
  md.col_cost = {1, 2};
  md.col_lower = {0, 0};
  md.col_upper = {10, 10};
  md.row_lower = {3};
  md.row_upper = {inf};
  md.a_start = {0, 1, 2};
  md.a_index = {0, 0};
  md.a_value = {1, 1};
  const double loose = 1e-6, tight = 1e-9, gap = 5e-7, ub = 3 - gap;
  DualSimplex ds;
  ds.tolerances().primal = loose;
  check(ds.load(md), "tolerance in place: load");
  Result r = ds.solveFromBasis(LpBasis(), Request());
  check(r.status == Status::kOptimal && std::fabs(r.objective - 3) <= 1e-12, "tolerance in place: base solve");
  Edits ed;
  ed.cols.push_back({0, 0.0, ub});
  r = ds.solve(ed, Request());
  check(r.status == Status::kOptimal && r.zeroPivot && ds.colValue(0) == 3.0,
        std::string("tolerance in place: the loose tolerance accepts the point ") + statusName(r.status));
  Checkpoint atLoose;
  ds.checkpoint(atLoose);
  const auto feasibleAt = [&](double tol) {
    return ds.colValue(0) <= ub + tol && ds.colValue(0) >= -tol && ds.colValue(1) >= -tol &&
           ds.colValue(0) + ds.colValue(1) >= 3 - tol;
  };
  const int64_t cold = ds.counters().coldSolves;
  ds.setPrimalTolerance(tight);
  check(ds.tolerances().primal == tight && ds.hasState(), "tolerance in place: state kept");
  r = ds.solve(Edits(), Request());
  check(r.status == Status::kOptimal && r.iterations >= 1 && !r.zeroPivot,
        std::string("tolerance in place: the tight solve pivots ") + statusName(r.status));
  check(feasibleAt(tight), "tolerance in place: feasible at the tight tolerance");
  check(std::fabs(r.objective - (3 + gap)) <= 1e-9, "tolerance in place: tight objective");
  Checkpoint atTight;
  ds.checkpoint(atTight);
  // The loose checkpoint under the tight tolerance: tested again.
  check(ds.activate(atLoose), "tolerance in place: activate the loose checkpoint");
  check(ds.colValue(0) == 3.0, "tolerance in place: the loose checkpoint's point");
  r = ds.solve(Edits(), Request());
  check(r.status == Status::kOptimal && r.iterations >= 1 && feasibleAt(tight),
        "tolerance in place: a loose checkpoint is solved at the tight tolerance");
  // Back at the loose tolerance both checkpoints are optimal as they are.
  ds.setPrimalTolerance(loose);
  check(ds.activate(atTight), "tolerance in place: activate the tight checkpoint");
  r = ds.solve(Edits(), Request());
  check(r.status == Status::kOptimal && r.zeroPivot && feasibleAt(tight),
        "tolerance in place: the tight point stays at the loose tolerance");
  check(ds.activate(atLoose), "tolerance in place: activate the loose checkpoint again");
  r = ds.solve(Edits(), Request());
  check(r.status == Status::kOptimal && r.zeroPivot && ds.colValue(0) == 3.0,
        "tolerance in place: the loose checkpoint under its own tolerance");
  check(ds.counters().coldSolves == cold, "tolerance in place: no cold solve");
}

void testShiftCheckpoint() {
  RandomStats st;
  std::mt19937 rng(7);
  for (int k : {2, 3}) {
    for (int limit : {0, 1}) {
      Dense A{k, k, std::vector<double>(size_t(k * k), 0.0)};
      for (int j = 0; j < k; ++j) A.at(j, j) = 1;
      LpModel md = toModel(A, std::vector<double>(size_t(k), -1.0), std::vector<double>(size_t(k), 0.0),
                           std::vector<double>(size_t(k), 5.0), std::vector<double>(size_t(k), -inf),
                           std::vector<double>(size_t(k), 10.0));
      const std::vector<double> cl0 = md.col_lower, cu0 = md.col_upper;
      DualSimplex ds;
      check(ds.load(md), "shift-checkpoint load");
      Request req;
      LpBasis none;
      ds.solveFromBasis(none, req);
      Edits ed;
      for (int j = 0; j < k; ++j) {
        ed.cols.push_back({j, 0.0, inf});
        md.col_upper[size_t(j)] = inf;
      }
      Request lreq;
      lreq.iterationLimit = limit;
      const Result r = ds.solve(ed, lreq);
      const std::string tag = "shift-checkpoint k=" + std::to_string(k) + " limit=" + std::to_string(limit);
      if (r.status != Status::kIterationLimit || ds.state().shifted.empty()) {
        check(r.status == Status::kOptimal || r.status == Status::kIterationLimit,
              tag + ": status " + statusName(r.status));
        continue;
      }
      check(!r.objectiveIsBound && r.objective == -inf,
            tag + ": limit with a shift on an infinite side must not export a bound (" + fmt(r.objective) + ")");
      shiftCutoffRestore(tag, rng, md, ds, inf, cl0, cu0, st);
    }
  }
  check(st.shiftCutoffRestores > 0, "shift-checkpoint: no restore with outstanding shifts was exercised");
  std::cout << "shift-checkpoint: restores=" << st.shiftCutoffRestores << '\n';
}

}  // namespace beers_lp_dual_simplex_test
