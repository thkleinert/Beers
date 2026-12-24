// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The random part of beers-test-lp-dual-simplex: random bounded LPs (mixed
// column/row bound types, badly scaled rows/columns) checked by
// independent certificates: rigorous Farkas check (long double, rounding
// bound, tolP relaxation), Lagrangian bound recomputed from the exported
// duals for Cutoff and limits, KKT at 1e-7 for Optimal.  Cutoffs are placed
// around the optimum of a fresh engine solve (engineOptimum).  Warm re-solves after random
// edits, tight cutoffs, iteration limits 1..5 that must warm-start to the
// answer.  Default 160 trials of one seed; BEERS_TEST_LP_FUZZ=1 runs 2000
// trials x seeds 1..6 (BEERS_TEST_LP_FUZZ_TRIALS / BEERS_TEST_LP_FUZZ_SEEDS
// override).  Also the standalone engines, the phase 1 restores, the seed
// and exchange tests, the bitwise row-wise pricing and export, and the tie
// gates (run with the hand part).
#include "BeersLpDualSimplexTestSupport.hpp"

namespace beers_lp_dual_simplex_test {

// Standalone engines (Config::standalone on)
// on random dual-degenerate LPs (most costs zero) with a stall window of
// one iteration, so the stall rule fires constantly.  Odd trials also
// scale some entries of the free columns to 1e-8 (between the candidate
// and the pivot tolerance), which makes the ratio test meet groups it
// cannot pivot on.  The non-standalone engine declines many of these
// LPs; the standalone one must not decline for a stall or a rejected
// pivot, its Optimal must pass KKT at 1e-7 and its Infeasible the
// tolerance-relaxed Farkas check, and it must agree with the default
// engine (no window override) where that one is definitive.  A standalone engine with its entry
// perturbation (every structural) and the default window must give the
// same statuses, and the same objectives on the well-scaled trials (on a
// scaled one, both Optimal points can pass KKT at 1e-7 with objectives
// 0.4 % apart: duals of 1e8 on the 1e-8 entries).  The entry-perturbed engines skip the perturbation where
// the slack basis is primal feasible.
void testStandaloneRecovery() {
  std::mt19937 rng(2611);
  std::uniform_real_distribution<double> U(0, 1);
  int lps = 0, declinedA = 0, unreliableB = 0;
  int64_t stalls = 0, passed = 0, rejectRefactors = 0, perturbed = 0;
  for (int trial = 0; trial < 300; ++trial) {
    const int m = 5 + int(U(rng) * 40), n = 5 + int(U(rng) * 60);
    RandomLp R = makeRandom(rng, m, n, 0.15 + U(rng) * 0.35, false);
    LpModel md = R.md;
    const bool scaled = trial % 2 == 1;
    for (int j = 0; j < n; ++j) {
      const bool free = !(md.col_lower[size_t(j)] > -inf) && !(md.col_upper[size_t(j)] < inf);
      if (!free && U(rng) < 0.7) md.col_cost[size_t(j)] = 0;
      // The first entry stays: the column is bounded through its row.
      if (free && scaled)
        for (LpIndex e = md.a_start[size_t(j)] + 1; e < md.a_start[size_t(j) + 1]; ++e)
          if (U(rng) < 0.5) md.a_value[size_t(e)] *= 1e-8;
    }
    DualSimplex a, b, c;
    for (DualSimplex* ds : {&a, &b, &c}) {
      ds->config().certifiedInfeasible = true;
      ds->config().entryPerturb = false;
    }
    a.testHooks().overrides.stallWindowMin = 1;
    b.testHooks().overrides.stallWindowMin = 1;
    b.config().standalone = true;
    if (!a.load(md) || !b.load(md) || !c.load(md)) continue;
    Request req;
    LpBasis none;
    const Result ra = a.solveFromBasis(none, req);
    const Result rb = b.solveFromBasis(none, req);
    const Result rc = c.solveFromBasis(none, req);
    ++lps;
    declinedA += ra.status == Status::kUnreliable;
    stalls += b.counters().stalls;
    passed += b.counters().shiftsPassed;
    rejectRefactors += b.counters().rejectRefactors;
    const std::string tag = "standalone trial " + std::to_string(trial);
    if (rb.status == Status::kUnreliable) {
      ++unreliableB;
      check(rb.reason != Decline::kStall && rb.reason != Decline::kPivotRejected,
            tag + ": standalone declined " + declineName(rb.reason));
      continue;
    }
    check(rb.status == Status::kOptimal || rb.status == Status::kInfeasible, tag + ": status " + statusName(rb.status));
    if (rb.status == Status::kOptimal) {
      const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, b);
      check(k.ok(1e-7), tag + ": kkt " + k.str());
    } else if (rb.status == Status::kInfeasible) {
      std::string why;
      const bool ok_ = farkasForClaim(md, b, rb, &why);
      check(ok_, tag + ": farkas certificate " + why);
    }
    if (rc.status == Status::kOptimal || rc.status == Status::kInfeasible) {
      check(rb.status == rc.status, tag + ": " + statusName(rb.status) + " default " + statusName(rc.status));
      if (rb.status == Status::kOptimal && rc.status == Status::kOptimal)
        check(std::fabs(rc.objective - rb.objective) <= 1e-7 * std::max(1.0, std::fabs(rc.objective)),
              tag + ": objective " + fmt(rb.objective) + " default " + fmt(rc.objective));
    }
    // The standalone entry perturbation (every structural) on the same LP
    // and the default stall window: the same answer.
    DualSimplex e;
    e.config().certifiedInfeasible = true;
    e.config().standalone = true;
    if (e.load(md)) {
      const Result re = e.solveFromBasis(none, req);
      perturbed += e.counters().entryPerturbations;
      check(re.status != Status::kUnreliable || (re.reason != Decline::kStall && re.reason != Decline::kPivotRejected),
            tag + ": perturbed standalone declined " + declineName(re.reason));
      if (re.status == Status::kOptimal) {
        const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, e);
        check(k.ok(1e-7), tag + ": perturbed kkt " + k.str());
      }
      if ((re.status == Status::kOptimal || re.status == Status::kInfeasible) &&
          (rb.status == Status::kOptimal || rb.status == Status::kInfeasible)) {
        check(re.status == rb.status, tag + ": perturbed " + statusName(re.status) + " / " + statusName(rb.status));
        if (re.status == Status::kOptimal && rb.status == Status::kOptimal && !scaled)
          check(std::fabs(re.objective - rb.objective) <= 1e-7 * std::max(1.0, std::fabs(rb.objective)),
                tag + ": perturbed objective " + fmt(re.objective) + " / " + fmt(rb.objective));
      }
    }
  }
  check(declinedA > 0, "standalone: the engine with a fallback never declined");
  check(stalls > 0, "standalone: no stall window fired");
  check(passed > 0, "standalone: no small pivot was passed");
  check(perturbed > 0, "standalone: no entry perturbation ran");
  std::cout << "standalone: lps=" << lps << " declined-with-fallback=" << declinedA << " standalone-unreliable="
            << unreliableB << " stalls=" << stalls << " passed=" << passed << " rejectRefactors=" << rejectRefactors
            << " perturbed=" << perturbed << '\n';
}

// On an LP with at least Config::perturbMaxRows rows the standalone entry
// perturbation leaves the structurals with a single entry unperturbed: such
// a column is a scaled logical of its row, and the logicals are not
// perturbed.  Below that size every structural is perturbed (the vertex
// rule of the small LPs: least mass on the zero-cost columns).
//   min x_m; row i (i < m): s_i + 2 d_0 + d_1 >= 1, row 0 also + x_m;
//   s_i, d_0, d_1, x_m in [0, 10]; every cost zero except x_m's.
// From the slack basis every row is infeasible.  Only d_0 and d_1 are
// perturbed (two shifts; x_m is a costed singleton), so in each leaving
// row the unperturbed singleton s_i (ratio 0) comes before the perturbed
// dense columns and enters on a degenerate pivot that clears its own row
// only: m iterations, objective 0.  With every structural perturbed, the
// random magnitudes decide, and here d_0 enters first and clears every
// row in one iteration.  The test sets the size bound to m for the first
// solve and leaves the default for the second.
void testStandaloneSingletons() {
  const int m = 12;
  Dense A{m, m + 3, std::vector<double>(size_t(m) * size_t(m + 3), 0.0)};
  std::vector<double> c(size_t(m + 3), 0.0), cl(size_t(m + 3), 0.0), cu(size_t(m + 3), 10.0);
  for (int i = 0; i < m; ++i) {
    A.at(i, i) = 1;
    A.at(i, m) = 2;
    A.at(i, m + 1) = 1;
  }
  A.at(0, m + 2) = 1;
  c[size_t(m + 2)] = 1;
  LpModel md = toModel(A, c, cl, cu, std::vector<double>(size_t(m), 1.0), std::vector<double>(size_t(m), inf));
  LpBasis none;
  Request req;
  {
    DualSimplex ds;
    ds.config().certifiedInfeasible = true;
    ds.config().standalone = true;
    ds.config().perturbMaxRows = m;
    check(ds.load(md), "standalone singletons load");
    const Result r = ds.solveFromBasis(none, req);
    check(r.status == Status::kOptimal && std::fabs(r.objective) < 1e-9,
          "standalone singletons: " + std::string(statusName(r.status)) + " " + fmt(r.objective));
    check(ds.counters().entryPerturbations == 1 && ds.counters().entryShifts == 2,
          "standalone singletons: perturbed columns " + std::to_string(ds.counters().entryShifts));
    check(r.iterations == m, "standalone singletons: iterations " + std::to_string(r.iterations));
    const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
    check(k.ok(1e-7), "standalone singletons: kkt " + k.str());
  }
  {
    DualSimplex ds;
    ds.config().certifiedInfeasible = true;
    ds.config().standalone = true;
    check(ds.load(md), "standalone singletons, small LP: load");
    const Result r = ds.solveFromBasis(none, req);
    check(r.status == Status::kOptimal && std::fabs(r.objective) < 1e-9,
          "standalone singletons, small LP: " + std::string(statusName(r.status)) + " " + fmt(r.objective));
    check(ds.counters().entryPerturbations == 1 && ds.counters().entryShifts == m + 3,
          "standalone singletons, small LP: perturbed columns " + std::to_string(ds.counters().entryShifts));
    check(r.iterations < m, "standalone singletons, small LP: iterations " + std::to_string(r.iterations));
    const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
    check(k.ok(1e-7), "standalone singletons, small LP: kkt " + k.str());
  }
}

// A cold solve from the slack basis whose costs are dual infeasible beyond
// the shift limit (a free column with cost 1, as the continuous PADM blocks
// have): dual phase 1 runs, and the entry perturbation waits for its end.
// Shifting the wrong signs away instead (the adaptive choice's default on a
// fresh engine), or letting the perturbation's repair shift them, runs
// phase 2 on other costs and leaves the whole LP to the primal cleanup.
//   min x0 + sum_i (1 + 0.1 i) z_i
//   r_i: x0 - y_i + z_i + z_{i-1} = 1 + i, x0 free, y, z >= 0.
// The singleton crash of a dual start from the slack basis on an LP without
// costs, in the shape of a heuristic's dual selection LP: k free columns y
// in every row and one single-entry column s_i >= 0 per row, a_i y + s_i =
// b_i, b = A y* + t (t >= 0, so y* gives a feasible point).  At the slack
// basis every row with b_i != 0 is infeasible; the crash makes s_i basic in
// every row with b_i > 0 (s_i = b_i), the dual simplex is left the rows
// with b_i < 0.  From the slack basis it would pivot every infeasible row
// (each s_i enters at a zero step).  With a cost the LP keeps the slack
// start.
void testSingletonCrash() {
  const int m = 400, k = 12, n = k + m;
  std::mt19937 rng(20261124);
  std::uniform_real_distribution<double> u(-1.0, 1.0);
  Dense A{m, n, std::vector<double>(size_t(m) * size_t(n), 0.0)};
  std::vector<double> c(size_t(n), 0.0), cl(size_t(n), 0.0), cu(size_t(n), inf), b(size_t(m), 0.0);
  std::vector<double> ys(static_cast<size_t>(k), 0.0);
  for (int j = 0; j < k; ++j) {
    cl[size_t(j)] = -inf;
    ys[size_t(j)] = u(rng);
  }
  int positive = 0, infeasible = 0;
  for (int i = 0; i < m; ++i) {
    double v = 0;
    for (int j = 0; j < k; ++j) {
      A.at(i, j) = u(rng);
      v += A.at(i, j) * ys[size_t(j)];
    }
    A.at(i, k + i) = 1;
    b[size_t(i)] = v + 0.25 * (1 + u(rng));
    positive += b[size_t(i)] > 0;
    infeasible += b[size_t(i)] != 0;
  }
  const LpModel md = toModel(A, c, cl, cu, b, b);
  for (int standalone = 0; standalone < 2; ++standalone) {
    const std::string tag = std::string("singleton crash ") + (standalone ? "standalone" : "workspace");
    DualSimplex ds;
    ds.config().standalone = standalone != 0;
    ds.config().certifiedInfeasible = standalone != 0;
    ds.config().entryPerturb = standalone != 0;
    ds.config().perturbColdSolves = standalone != 0;
    check(ds.load(md), tag + ": load");
    const Result r = ds.solveFromBasis(LpBasis(), Request());
    check(r.status == Status::kOptimal, tag + ": " + statusName(r.status));
    const Kkt kk = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
    check(kk.ok(1e-7), tag + ": kkt " + kk.str());
    check(ds.counters().crashSwaps == positive,
          tag + ": swaps " + std::to_string(ds.counters().crashSwaps) + " of " + std::to_string(positive));
    check(r.iterations <= infeasible - positive + k,
          tag + ": " + std::to_string(r.iterations) + " iterations for " + std::to_string(infeasible - positive) +
              " rows left infeasible");
    std::cout << tag << ": " << ds.counters().crashSwaps << " swaps, Optimal in " << r.iterations << " iterations ("
              << infeasible << " rows infeasible at slack)\n";
  }
  {
    // A cost on one column: the slack start, no crash.
    std::vector<double> c1 = c;
    c1[0] = 1e-3;
    const LpModel mc = toModel(A, c1, cl, cu, b, b);
    DualSimplex ds;
    check(ds.load(mc), "singleton crash costed: load");
    ds.solveFromBasis(LpBasis(), Request());
    check(ds.counters().crashSwaps == 0, "singleton crash costed: no crash");
  }
}

void testColdSlackPhase1() {
  const int m = 30;
  const int n = 1 + 2 * m;
  Dense A{m, n, std::vector<double>(size_t(m) * size_t(n), 0.0)};
  std::vector<double> c(size_t(n), 0.0), cl(size_t(n), 0.0), cu(size_t(n), inf), rhs(size_t(m), 0.0);
  c[0] = 1;
  cl[0] = -inf;
  for (int i = 0; i < m; ++i) {
    A.at(i, 0) = 1;
    A.at(i, 1 + i) = -1;
    A.at(i, 1 + m + i) = 1;
    A.at(i, 1 + m + (i + m - 1) % m) = 1;
    c[size_t(1 + m + i)] = 1 + 0.1 * i;
    rhs[size_t(i)] = 1 + i;
  }
  LpModel md = toModel(A, c, cl, cu, rhs, rhs);
  for (int standalone = 0; standalone < 2; ++standalone) {
    const std::string tag = std::string("cold slack phase 1 ") + (standalone ? "standalone" : "workspace");
    DualSimplex ds;
    ds.config().standalone = standalone != 0;
    ds.config().certifiedInfeasible = standalone != 0;
    ds.config().entryPerturb = true;
    ds.config().perturbColdSolves = true;
    check(ds.load(md), tag + ": load");
    const Result r = ds.solveFromBasis(LpBasis(), Request());
    check(r.status == Status::kOptimal, tag + ": " + statusName(r.status));
    const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
    check(k.ok(1e-7), tag + ": kkt " + k.str());
    const Counters& cs = ds.counters();
    check(cs.phase1Runs + cs.artificialSolves >= 1,
          tag + ": phase 1 runs " + std::to_string(cs.phase1Runs) + ", boxed " + std::to_string(cs.artificialSolves));
    check(cs.shiftsInstall == 0, tag + ": install shifts " + std::to_string(cs.shiftsInstall));
    check(cs.entryPerturbations == 1, tag + ": entry perturbations " + std::to_string(cs.entryPerturbations));
    check(cs.perturbRepairShifts == 0 && cs.primalIterations == 0,
          tag + ": perturbation repairs " + std::to_string(cs.perturbRepairShifts) + ", primal cleanup " +
              std::to_string(cs.primalIterations));
    // From the optimal basis: no iteration.
    LpBasis bs;
    ds.getBasis(bs);
    DualSimplex dw;
    dw.config() = ds.config();
    check(dw.load(md), tag + ": reload");
    const Result rw = dw.solveFromBasis(bs, Request());
    check(rw.status == Status::kOptimal && std::fabs(rw.objective - r.objective) <= 1e-9 * (1 + std::fabs(r.objective)),
          tag + ": from the optimal basis " + statusName(rw.status) + " " + fmt(rw.objective) + " vs " + fmt(r.objective));
    check(rw.iterations == 0, tag + ": from the optimal basis, iterations " + std::to_string(rw.iterations));
  }
}

void testRandomSeed(uint32_t seed, int trials, RandomStats& st) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> U(0, 1);
  for (int trial = 0; trial < trials; ++trial) {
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
    Request req;
    LpBasis none;
    Result r = ds.solveFromBasis(none, req);
    const std::string tag = "random seed " + std::to_string(seed) + " trial " + std::to_string(trial) +
                            " m=" + std::to_string(m) + " n=" + std::to_string(n);
    checkResult(tag + " cold", md, ds, r, inf, st);
    if (r.status != Status::kOptimal) continue;
    // Checkpoint the optimum, then warm edits.
    Checkpoint cp;
    ds.checkpoint(cp);
    check(statesEqual(ds.state(), expanded(ds, cp)), tag + " lean checkpoint round trip");
    const std::vector<double> cl0 = md.col_lower, cu0 = md.col_upper, rl0 = md.row_lower,
                              ru0 = md.row_upper;
    bool valid = true;
    for (int round = 0; round < 6 && valid; ++round) {
      const std::string rtag = tag + " warm round " + std::to_string(round);
      Edits ed = randomEdits(rng, md, ds, cl0, cu0);
      Request wreq;
      const EngineOptimum anchor = engineOptimum(md);
      const double cu = U(rng);
      if (cu < 0.3 && anchor.optimal) {
        // Far below the optimum (cutoff claims) or tight around it: the
        // minus side may prune, the plus side never may (proposed test 3).
        if (U(rng) < 0.5) {
          wreq.cutoff = anchor.objective - 0.5 * std::max(1.0, std::fabs(anchor.objective)) * U(rng);
        } else {
          ++st.tightCutoffs;
          wreq.cutoff = anchor.objective + (U(rng) < 0.5 ? -1 : 1) * 1e-9 * (1 + std::fabs(anchor.objective));
        }
      }
      Result wr;
      if (U(rng) < 0.2) {
        // Iteration limit 1..5 first: the limit result must export a
        // valid bound (or none), and the limit state must warm-start to
        // the uninterrupted answer.
        Request lreq = wreq;
        lreq.iterationLimit = 1 + int(U(rng) * 5);
        wr = ds.solve(ed, lreq);
        if (wr.status == Status::kIterationLimit) {
          ++st.limits;
          if (wr.objectiveIsBound) {
            ++st.limitBounds;
            const double L = lagrangeCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
            check(wr.objective == wr.dualBound &&
                      L >= wr.objective - 1e-9 * (1 + std::fabs(wr.objective)),
                  rtag + " limit bound " + fmt(wr.objective) + " independent L " + fmt(L));
          } else {
            check(wr.objective == -inf, rtag + " limit without bound exports " + fmt(wr.objective));
          }
          if (!ds.state().shifted.empty())
            shiftCutoffRestore(rtag + " at limit", rng, md, ds, wreq.cutoff, cl0, cu0, st);
          Edits none2;
          wr = ds.solve(none2, wreq);
        }
      } else {
        wr = ds.solve(ed, wreq);
      }
      checkResult(rtag, md, ds, wr, wreq.cutoff, st);
      if (wr.status == Status::kUnreliable) {
        valid = false;  // the engine state is invalid after a decline
        break;
      }
      if (wr.status == Status::kCutoff && !ds.state().shifted.empty())
        shiftCutoffRestore(rtag, rng, md, ds, wreq.cutoff, cl0, cu0, st);
    }
    // Restore: vectors equal to the checkpoint, then solve at the original
    // bounds (full diff) reproduces the original optimum.
    check(ds.activate(cp), tag + " activate");
    check(statesEqual(ds.state(), expanded(ds, cp)), tag + " restored state equals checkpoint");
    check(ds.testHooks().checkEligible(), tag + " restored eligible partition");
    ++st.restores;
    md.col_lower = cl0;
    md.col_upper = cu0;
    md.row_lower = rl0;
    md.row_upper = ru0;
    Result rr = ds.solve(fullEdits(md), req);
    check(rr.status == Status::kOptimal && rr.zeroPivot &&
              std::fabs(rr.objective - r.objective) <= 1e-9 * std::max(1.0, std::fabs(r.objective)),
          tag + " restore re-solve " + statusName(rr.status) + " " + fmt(rr.objective) +
              " vs " + fmt(r.objective));
  }
}

// Cold restores of a basis from ANOTHER node (pinned columns
// released, the tree's dual-infeasible starts) under each dual phase-1
// mode (0 shifts, 1 artificial bounds, 2 auxiliary problem, 3 adaptive), with random
// cutoffs and iteration limits (the limit state must export a valid bound
// or none and warm-start to a certified answer).  Every certificate is
// checked independently against the true bounds.
void testPhase1Restores() {
  std::uniform_real_distribution<double> U(0, 1);
  // Modes 4 / 5: the auxiliary phase 1 with every free column boxed
  // (4: mode 2 + phase1FreeBox on every LP; 5: the large-LP rule forced on
  // every LP: mode 3 with phase1LargeRows = 1 and phase1FreeBox = 2), on
  // LPs with free columns.
  for (int mode : {0, 1, 2, 3, 4, 5}) {
    std::mt19937 rng(9000u + uint32_t(mode));
    RandomStats st;
    const int before = beers_test::failures;
    int phase1 = 0;
    int64_t freeBoxRuns = 0, resumes = 0, iterations = 0;
    const int trials = std::getenv("BEERS_TEST_LP_FUZZ") ? 1500 : 150;
    for (int trial = 0; trial < trials; ++trial) {
      const int m = 2 + int(U(rng) * 40), n = 2 + int(U(rng) * 60);
      RandomLp R = makeRandom(rng, m, n, 0.05 + U(rng) * 0.3, trial % 3 == 2);
      LpModel md = R.md;
      if (mode >= 4 && n >= 2) {
        // Free columns, half of them duplicates of another column with its
        // cost (d = 0 exactly while the original is basic: the free
        // nonbasics at d = 0 the free box is about).
        std::vector<double> c = md.col_cost, cl = md.col_lower, cu = md.col_upper;
        for (int j = 0; j < n; ++j) {
          if (U(rng) >= 0.15) continue;
          cl[size_t(j)] = -kLpInf;
          cu[size_t(j)] = kLpInf;
          if (U(rng) < 0.5) {
            const int k = (j + 1 + int(U(rng) * (n - 1))) % n;
            for (int i = 0; i < m; ++i) R.A.at(i, j) = R.A.at(i, k);
            c[size_t(j)] = c[size_t(k)];
          } else if (U(rng) < 0.4) {
            c[size_t(j)] = 0;
          }
        }
        md = toModel(R.A, c, cl, cu, md.row_lower, md.row_upper, md.offset);
      }
      DualSimplex ds;
      ds.testHooks().overrides.dualPhase1 = mode == 4 ? 2 : mode == 5 ? 3 : mode;
      if (mode == 4) ds.testHooks().overrides.phase1FreeBox = 1;
      if (mode == 5) {
        ds.testHooks().overrides.phase1LargeRows = 1;
        ds.testHooks().overrides.phase1FreeBox = 2;
      }
      if (!ds.load(md)) continue;
      // Node A: about a third of the columns pinned at their lower bound
      // (or 0), the rest as in the model.
      LpModel mdA = md;
      for (int j = 0; j < n; ++j)
        if (U(rng) < 0.2) {
          const double v = std::isfinite(md.col_lower[size_t(j)]) ? md.col_lower[size_t(j)] : 0.0;
          mdA.col_lower[size_t(j)] = mdA.col_upper[size_t(j)] = v;
        }
      Request req;
      LpBasis none;
      const Edits boundsA = fullEdits(mdA);
      const Result ra = ds.solveFromBasis(none, req, WeightMode::kExactIfSmall, &boundsA);
      if (ra.status != Status::kOptimal) continue;
      LpBasis basisA;
      ds.getBasis(basisA);
      // Node B: the original bounds (releases) plus a few random edits.
      const std::vector<double> cl0 = md.col_lower, cu0 = md.col_upper;
      if (U(rng) < 0.5) randomEdits(rng, md, ds, cl0, cu0);
      const EngineOptimum anchor = engineOptimum(md);
      Request q;
      if (anchor.optimal && U(rng) < 0.5)
        q.cutoff = anchor.objective + (U(rng) < 0.7 ? -1.0 : 1.0) * U(rng) * 0.3 * std::max(1.0, std::fabs(anchor.objective));
      const bool limit = U(rng) < (mode == 5 ? 0.6 : 0.3);
      if (limit) q.iterationLimit = 1 + int(U(rng) * 6);
      const std::string tag = "phase1 mode " + std::to_string(mode) + " trial " + std::to_string(trial);
      const int64_t runs0 = ds.counters().phase1Runs + ds.counters().artificialSolves;
      const Edits boundsB = fullEdits(md);
      Result r = ds.solveFromBasis(basisA, q, WeightMode::kExactIfSmall, &boundsB);
      phase1 += ds.counters().phase1Runs + ds.counters().artificialSolves > runs0;
      if (r.status == Status::kIterationLimit) {
        ++st.limits;
        if (r.objectiveIsBound) {
          ++st.limitBounds;
          const double L = lagrangeCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
          check(L >= r.objective - 1e-9 * (1 + std::fabs(r.objective)),
                tag + " limit bound " + fmt(r.objective) + " independent L " + fmt(L));
        } else {
          check(r.objective == -inf, tag + " limit without bound exports " + fmt(r.objective));
        }
        Request q2 = q;
        q2.iterationLimit = kLpCountInf;
        Edits nothing;
        r = ds.solve(nothing, q2);
      }
      checkResult(tag, md, ds, r, q.cutoff, st);
      freeBoxRuns += ds.counters().phase1FreeBoxRuns;
      resumes += ds.counters().phase1Resumes;
      iterations += ds.counters().iterations;
    }
    if (mode >= 4) check(freeBoxRuns > 0, "phase1 mode " + std::to_string(mode) + ": no free-box phase-1 run");
    if (mode == 5) check(resumes > 0, "phase1 mode 5: no phase-1 resume after a limit");
    std::cout << "phase1 restores mode " << mode << ": trials=" << trials << " phase1_solves=" << phase1
              << " solves=" << st.solves << " optimal=" << st.optimal << " infeasible=" << st.infeasible << " (certified " << st.certifiedInfeasible << ", exact " << st.exactInfeasible << ", tolerance " << st.toleranceInfeasible << " of which held to the LP as given " << st.toleranceAbsolute << ", mislabelled " << st.mislabelled << ")"
              << " cutoff=" << st.cutoffs << " unreliable=" << st.unreliable << " limits=" << st.limits
              << " (bounded " << st.limitBounds << ") freeBoxRuns=" << freeBoxRuns << " resumes=" << resumes
              << " iterations=" << iterations
              << " failures=" << beers_test::failures - before << '\n';
  }
}

// Default: 160 trials of one seed (ctest).  BEERS_TEST_LP_FUZZ=1: 2000 trials of
// each of the seeds 1..6 (the long fuzz); BEERS_TEST_LP_FUZZ_TRIALS and
// BEERS_TEST_LP_FUZZ_SEEDS (comma list) override.
// Blocked DSE weight seeding equals unit-BTRAN seeding, and a cold
// restore through eta exchanges answers like a refactor restore.
void testSeedAndExchange() {
  std::mt19937 rng(4242);
  std::uniform_real_distribution<double> U(0, 1);
  RandomStats st;
  int exchanged = 0;
  for (int trial = 0; trial < 300; ++trial) {
    const int m = 2 + int(U(rng) * 60), n = 2 + int(U(rng) * 90);
    RandomLp R = makeRandom(rng, m, n, 0.05 + U(rng) * 0.3, trial % 3 == 2);
    LpModel md = R.md;
    DualSimplex ds;
    if (!ds.load(md)) continue;
    Request req;
    LpBasis none;
    Result r = ds.solveFromBasis(none, req);
    if (r.status != Status::kOptimal) continue;
    const std::string tag = "seed/exchange trial " + std::to_string(trial);
    LpBasis b1;
    ds.getBasis(b1);
    ds.testHooks().overrides.seedMode = 1;
    check(ds.installBasis(b1, WeightMode::kExact), tag + " install block");
    std::vector<double> w1(ds.state().w.data(), ds.state().w.data() + ds.numRow());
    ds.testHooks().overrides.seedMode = 2;
    check(ds.installBasis(b1, WeightMode::kExact), tag + " install unit");
    double diff = 0;
    for (int i = 0; i < ds.numRow(); ++i)
      diff = std::max(diff, std::fabs(w1[size_t(i)] - ds.state().w[size_t(i)]) /
                                std::max(1.0, std::fabs(ds.state().w[size_t(i)])));
    check(diff <= 1e-9, tag + " block vs unit weights " + std::to_string(diff));
    ds.testHooks().overrides.seedMode = 0;
    // Move to another basis by warm edits, then cold-restore b1 (with the
    // original bounds) from that live state: exchange path vs a fresh
    // engine's refactor path.
    r = ds.solveFromBasis(b1, req);
    const std::vector<double> cl0 = md.col_lower, cu0 = md.col_upper;
    LpModel moved = md;
    for (int round = 0; round < 3; ++round) {
      Edits ed = randomEdits(rng, moved, ds, cl0, cu0);
      ds.solve(ed, req);
      if (!ds.hasState()) break;
    }
    if (!ds.hasState()) continue;
    Edits full;
    full.full = true;
    full.colLower = md.col_lower.data();
    full.colUpper = md.col_upper.data();
    full.rowLower = md.row_lower.data();
    full.rowUpper = md.row_upper.data();
    const int64_t before = ds.counters().coldExchanges;
    const Result ra = ds.solveFromBasis(b1, req, WeightMode::kExactIfSmall, &full);
    exchanged += int(ds.counters().coldExchanges - before);
    DualSimplex fresh;
    fresh.testHooks().overrides.exchangeRestore = false;
    fresh.load(md);
    const Result rb = fresh.solveFromBasis(b1, req, WeightMode::kExactIfSmall, &full);
    if (ra.status == Status::kUnreliable || rb.status == Status::kUnreliable) continue;
    check(ra.status == rb.status, tag + " exchange vs refactor status");
    if (ra.status == Status::kOptimal && rb.status == Status::kOptimal)
      check(std::fabs(ra.objective - rb.objective) <= 1e-7 * std::max(1.0, std::fabs(rb.objective)),
            tag + " exchange vs refactor objective");
    if (ra.status == Status::kOptimal) {
      const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, ds);
      check(k.ok(), tag + " exchange KKT " + k.str());
    }
  }
  check(exchanged > 20, "seed/exchange: exchange path exercised " + std::to_string(exchanged));
  std::cout << "seed/exchange: exchange restores " << exchanged << '\n';
}

// PRICE in the column regime (rho >= 10% dense) taken row-wise over the
// ascending rho rows must give bitwise the column pass's alphaRow, hence
// identical pivots: two engines, row pass forced vs off, run the same cold
// solve and warm edit rounds (incl. fixings, whose columns may still sit in
// the eligible row lists) and must agree on status, iterations and the
// objective bits.
void testPriceRowsBitwise() {
  std::mt19937 rng(5150);
  std::uniform_real_distribution<double> U(0, 1);
  int64_t rowPasses = 0;
  int compared = 0;
  for (int trial = 0; trial < 200; ++trial) {
    const int m = 5 + int(U(rng) * 60), n = 5 + int(U(rng) * 90);
    RandomLp R = makeRandom(rng, m, n, 0.1 + U(rng) * 0.4, trial % 3 == 2);
    LpModel md = R.md;
    DualSimplex a, b;
    a.testHooks().overrides.priceAscendingRows = true;
    a.testHooks().overrides.priceRowsShare = 1e30;  // every column-regime PRICE row-wise
    b.testHooks().overrides.priceAscendingRows = false;
    if (!a.load(md) || !b.load(md)) continue;
    if (!a.data().rowSortedColumns()) continue;
    Request req;
    LpBasis none;
    Result ra = a.solveFromBasis(none, req), rb = b.solveFromBasis(none, req);
    const std::string tag = "price-rows trial " + std::to_string(trial);
    auto same = [&](const Result& x, const Result& y, const std::string& t) {
      {
        const bool ok_ = x.status == y.status && x.iterations == y.iterations &&
                std::memcmp(&x.objective, &y.objective, sizeof(double)) == 0;
        check(ok_, t + ": " + statusName(x.status) + "/" + statusName(y.status) + " it " +
                std::to_string(x.iterations) + "/" + std::to_string(y.iterations) + " obj " +
                fmt(x.objective) + "/" + fmt(y.objective));
      }
      // The updated reduced costs carry every PRICE result of the solve.
      if (a.hasState() && b.hasState()) {
        const size_t nv = size_t(a.numCol() + a.numRow());
        check(std::memcmp(a.state().d.data(), b.state().d.data(), nv * sizeof(double)) == 0 &&
                  std::memcmp(a.state().x.data(), b.state().x.data(), nv * sizeof(double)) == 0,
              t + ": d / x bits differ");
      }
    };
    same(ra, rb, tag + " cold");
    if (ra.status != Status::kOptimal || !a.hasState() || !b.hasState()) continue;
    const std::vector<double> cl0 = md.col_lower, cu0 = md.col_upper;
    LpModel moved = md;
    for (int round = 0; round < 6; ++round) {
      Edits ed = randomEdits(rng, moved, a, cl0, cu0);
      ra = a.solve(ed, req);
      rb = b.solve(ed, req);
      same(ra, rb, tag + " warm " + std::to_string(round));
      if (!a.hasState() || !b.hasState()) break;
    }
    ++compared;
    rowPasses += a.counters().priceRowsAscending;
    check(b.counters().priceRowsAscending == 0, tag + ": row pass ran while off");
  }
  check(rowPasses > 0, "price-rows: the row pass never ran");
  std::cout << "price-rows: lps=" << compared << " rowPasses=" << rowPasses << '\n';
}

// PRICE in the column regime taken row-wise on LPs whose columns do not
// hold their entries in ascending row order (as an LP reordered by
// presolve): the entries of every column of the random LPs are shuffled,
// the row pass is forced for every column-regime PRICE, and each answer of
// the cold solve and the warm edit rounds is checked by its certificate
// (KKT for Optimal, the Farkas ray for Infeasible, the ray for Unbounded).
void testPriceRowsUnsorted() {
  std::mt19937 rng(6160);
  std::uniform_real_distribution<double> U(0, 1);
  int64_t rowPasses = 0;
  int unsorted = 0, answers = 0;
  for (int trial = 0; trial < 200; ++trial) {
    const int m = 5 + int(U(rng) * 60), n = 5 + int(U(rng) * 90);
    RandomLp R = makeRandom(rng, m, n, 0.1 + U(rng) * 0.4, trial % 3 == 2);
    LpModel md = R.md;
    for (int j = 0; j < n; ++j) {
      const LpIndex b = md.a_start[size_t(j)], e = md.a_start[size_t(j) + 1];
      for (LpIndex k = e - 1; k > b; --k) {
        const LpIndex o = b + LpIndex(U(rng) * double(k - b + 1));
        std::swap(md.a_index[size_t(k)], md.a_index[size_t(o)]);
        std::swap(md.a_value[size_t(k)], md.a_value[size_t(o)]);
      }
    }
    DualSimplex a;
    a.testHooks().overrides.priceAscendingRows = true;
    a.testHooks().overrides.priceRowsShare = 1e30;  // every column-regime PRICE row-wise
    if (!a.load(md)) continue;
    if (a.data().rowSortedColumns()) continue;
    ++unsorted;
    Request req;
    const std::string tag = "price-rows-unsorted trial " + std::to_string(trial);
    LpModel moved = md;
    auto certify = [&](const Result& r, const std::string& t) {
      std::string why;
      if (r.status == Status::kOptimal) {
        const Kkt k = kktCheck(moved, moved.col_lower, moved.col_upper, moved.row_lower, moved.row_upper, a);
        check(k.ok(), t + ": KKT " + k.str());
        ++answers;
      } else if (r.status == Status::kInfeasible) {
        check(farkasForClaim(moved, a, r, &why), t + ": Farkas " + why);
        ++answers;
      } else if (r.status == Status::kUnbounded) {
        check(unboundedCheck(moved, a, &why), t + ": ray " + why);
        ++answers;
      }
    };
    LpBasis none;
    Result r = a.solveFromBasis(none, req);
    certify(r, tag + " cold");
    if (r.status != Status::kOptimal || !a.hasState()) continue;
    const std::vector<double> cl0 = md.col_lower, cu0 = md.col_upper;
    for (int round = 0; round < 6; ++round) {
      Edits ed = randomEdits(rng, moved, a, cl0, cu0);
      r = a.solve(ed, req);
      certify(r, tag + " warm " + std::to_string(round));
      if (!a.hasState()) break;
    }
    rowPasses += a.counters().priceRowsAscending;
  }
  check(unsorted > 100, "price-rows-unsorted: only " + std::to_string(unsorted) + " unsorted LPs");
  check(rowPasses > 0, "price-rows-unsorted: the row pass never ran");
  std::cout << "price-rows-unsorted: lps=" << unsorted << " answers=" << answers << " rowPasses=" << rowPasses
            << '\n';
}

// The column-dual export sums the fixed columns row-wise over the rows
// with y_i != 0 (forced here: fixedRowwiseShare = 0) and the dual exports
// multiply by the exact inverse scales.  Every entry must equal the
// column-wise sum c_j - sum_e y_{r_e} a_e divided by the scale, bit for bit;
// some fixed columns carry c_j = -0 (the export sums those column-wise).
void testExportRowwiseBitwise() {
  std::mt19937 rng(6363);
  std::uniform_real_distribution<double> U(0, 1);
  int64_t exports = 0, rowwise = 0, fixedEntries = 0, negZeroFixed = 0, exactScales = 0, lps = 0;
  for (int trial = 0; trial < 150; ++trial) {
    const int m = 5 + int(U(rng) * 60), n = 5 + int(U(rng) * 90);
    RandomLp R = makeRandom(rng, m, n, 0.1 + U(rng) * 0.4, trial % 3 == 2);
    LpModel md = R.md;
    for (int j = 0; j < n; ++j)
      if (U(rng) < 0.15) md.col_cost[size_t(j)] = -0.0;
    DualSimplex a;
    a.testHooks().overrides.fixedRowwiseShare = 0;
    a.testHooks().overrides.fixedRowwiseTry = 0;
    if (!a.load(md)) continue;
    ++lps;
    exactScales += a.testHooks().inverseScalesExact();
    const std::string tag = "export-rowwise trial " + std::to_string(trial);
    auto compare = [&](const std::string& t) {
      const DualState& s = a.state();
      const LpData& lp = a.data();
      const int nc = a.numCol(), mr = a.numRow();
      std::vector<double> cd, rd;
      a.exportColDuals(s, cd);
      a.exportRowDuals(s, rd);
      ++exports;
      const int32_t* const cs = lp.colStart();
      const int32_t* const ri = lp.rowIndex();
      const double* const cv = lp.colValue();
      for (int j = 0; j < nc; ++j) {
        const uint8_t st = s.status[size_t(j)];
        double ref = 0.0;
        if (st != kVarBasic) {
          double dj = s.d[size_t(j)];
          if (st == kVarFixed) {
            ++fixedEntries;
            const double c = s.cost[size_t(j)];
            if (c == 0 && std::signbit(c)) ++negZeroFixed;
            dj = c;
            for (int32_t e = cs[j]; e < cs[j + 1]; ++e) {
              const size_t li = size_t(nc + ri[e]);
              dj -= (s.d[li] - s.cost[li]) * cv[e];
            }
          }
          ref = dj / lp.positionScale(j);
        }
        {
          const bool ok_ = std::memcmp(&ref, &cd[size_t(j)], sizeof(double)) == 0;
          check(ok_, t + ": column " + std::to_string(j) + " " + fmt(cd[size_t(j)]) + " vs " + fmt(ref));
        }
      }
      for (int i = 0; i < mr; ++i) {
        const size_t v = size_t(nc + i);
        const double ref = (s.d[v] - s.cost[v]) / lp.positionScale(int(v));
        check(std::memcmp(&ref, &rd[size_t(i)], sizeof(double)) == 0, t + ": row " + std::to_string(i));
      }
    };
    Request req;
    LpBasis none;
    a.solveFromBasis(none, req);
    if (!a.hasState()) continue;
    compare(tag + " cold");
    const std::vector<double> cl0 = md.col_lower, cu0 = md.col_upper;
    LpModel moved = md;
    for (int round = 0; round < 8; ++round) {
      Edits ed = randomEdits(rng, moved, a, cl0, cu0);
      a.solve(ed, req);
      if (!a.hasState()) break;
      compare(tag + " warm " + std::to_string(round));
    }
    rowwise += a.testHooks().fixedRowwiseExports();
  }
  check(rowwise > 0 && fixedEntries > 0, "export-rowwise: the row-wise path never ran on a fixed column");
  check(negZeroFixed > 0, "export-rowwise: no fixed column with c_j = -0");
  check(exactScales == lps, "export-rowwise: inverse scales not exact on every LP");
  std::cout << "export-rowwise: lps=" << lps << " exports=" << exports << " rowwise=" << rowwise
            << " fixedEntries=" << fixedEntries << " negZeroFixed=" << negZeroFixed << '\n';
}

// The tie-ladder gate (tiePerturbedMinInfeas).  Engine a gates every
// entry-perturbed solve (threshold 1), engine b never (0, ungated);
// same LPs, same edits.  The gate must fire on a and never on b, and the
// two must agree on every outcome (status; objectives when both Optimal).
void testTieLadderGate() {
  std::mt19937 rng(1616);
  std::uniform_real_distribution<double> U(0, 1);
  int64_t gated = 0, ladderA = 0, ladderB = 0;
  int compared = 0;
  for (int trial = 0; trial < 200; ++trial) {
    const int m = 5 + int(U(rng) * 60), n = 5 + int(U(rng) * 90);
    RandomLp R = makeRandom(rng, m, n, 0.1 + U(rng) * 0.4, trial % 3 == 2);
    LpModel md = R.md;
    // Dual degeneracy: most columns cost-free (the dual block of a KKT
    // model), so ratio-test ties are common and the ladder has work.
    for (int j = 0; j < n; ++j)
      if (U(rng) < 0.7) md.col_cost[size_t(j)] = 0;
    DualSimplex a, b;
    a.testHooks().overrides.tiePerturbedMinInfeas = 1;
    b.testHooks().overrides.tiePerturbedMinInfeas = 0;
    if (!a.load(md) || !b.load(md)) continue;
    Request req;
    LpBasis none;
    Result ra = a.solveFromBasis(none, req), rb = b.solveFromBasis(none, req);
    const std::string tag = "tie-gate trial " + std::to_string(trial);
    auto agree = [&](const Result& x, const Result& y, const std::string& t) {
      if (x.status == Status::kUnreliable || y.status == Status::kUnreliable) return;
      check(x.status == y.status, t + ": " + statusName(x.status) + "/" + statusName(y.status));
      if (x.status == Status::kOptimal && y.status == Status::kOptimal)
        check(std::fabs(x.objective - y.objective) <= 1e-7 * std::max(1.0, std::fabs(y.objective)),
              t + ": objective " + fmt(x.objective) + " / " + fmt(y.objective));
    };
    agree(ra, rb, tag + " cold");
    if (ra.status != Status::kOptimal || rb.status != Status::kOptimal) continue;
    const std::vector<double> cl0 = md.col_lower, cu0 = md.col_upper;
    LpModel moved = md;
    for (int round = 0; round < 8; ++round) {
      Edits ed = randomEdits(rng, moved, b, cl0, cu0);
      ra = a.solve(ed, req);
      rb = b.solve(ed, req);
      agree(ra, rb, tag + " warm " + std::to_string(round));
      if (!a.hasState() || !b.hasState()) break;
    }
    ++compared;
    gated += a.counters().tieLadderGated;
    ladderA += a.counters().tieLadderSolves;
    ladderB += b.counters().tieLadderSolves;
    check(b.counters().tieLadderGated == 0, tag + ": gate fired at threshold 0");
  }
  check(gated > 0, "tie-gate: the gate never fired");
  check(ladderA < ladderB, "tie-gate: the gate kept every ladder");
  std::cout << "tie-gate: lps=" << compared << " gated=" << gated << " ladderSolves=" << ladderA << "/" << ladderB
            << '\n';
}

// The pinned-step ladder gate (tiePinnedGate) with the sparse-column
// tie-break (the large-LP rule on every LP: tiePinnedMinRows 0).  Engine a
// runs both, engine b neither; same LPs
// (cost-free columns and free columns, so the ratio test meets zero-ratio
// free candidates), same edits.  The gate must fire on a and never on b,
// and the two must agree on every outcome.
void testTiePinnedGate() {
  std::mt19937 rng(1919);
  std::uniform_real_distribution<double> U(0, 1);
  int64_t pinned = 0, ladderA = 0, ladderB = 0, largeTies = 0;
  int compared = 0;
  for (int trial = 0; trial < 200; ++trial) {
    const int m = 5 + int(U(rng) * 60), n = 5 + int(U(rng) * 90);
    RandomLp R = makeRandom(rng, m, n, 0.1 + U(rng) * 0.4, trial % 3 == 2);
    LpModel md = R.md;
    for (int j = 0; j < n; ++j) {
      if (U(rng) < 0.7) md.col_cost[size_t(j)] = 0;
      if (md.col_cost[size_t(j)] == 0 && U(rng) < 0.15) {
        md.col_lower[size_t(j)] = -kLpInf;
        md.col_upper[size_t(j)] = kLpInf;
      }
    }
    DualSimplex a, b, c;
    a.testHooks().overrides.tiePinnedGate = true;
    a.testHooks().overrides.tiePinnedMinRows = 0;
    b.testHooks().overrides.tiePinnedGate = false;
    a.testHooks().overrides.perturbAfterDegenerate = 0;
    b.testHooks().overrides.perturbAfterDegenerate = 0;
    // c: the gate with the many-free refinement.
    c.testHooks().overrides.tiePinnedGate = true;
    c.testHooks().overrides.tiePinnedMinRows = 0;
    c.testHooks().overrides.perturbAfterDegenerate = 0;
    c.testHooks().overrides.tiePinnedMaxFree = 1;
    if (!a.load(md) || !b.load(md) || !c.load(md)) continue;
    Request req;
    LpBasis none;
    Result ra = a.solveFromBasis(none, req), rb = b.solveFromBasis(none, req);
    Result rc = c.solveFromBasis(none, req);
    const std::string tag = "tie-pinned trial " + std::to_string(trial);
    auto agree = [&](const Result& x, const Result& y, const std::string& t) {
      if (x.status == Status::kUnreliable || y.status == Status::kUnreliable) return;
      check(x.status == y.status, t + ": " + statusName(x.status) + "/" + statusName(y.status));
      if (x.status == Status::kOptimal && y.status == Status::kOptimal)
        check(std::fabs(x.objective - y.objective) <= 1e-7 * std::max(1.0, std::fabs(y.objective)),
              t + ": objective " + fmt(x.objective) + " / " + fmt(y.objective));
    };
    agree(ra, rb, tag + " cold");
    agree(rc, rb, tag + " cold (refined)");
    if (ra.status != Status::kOptimal || rb.status != Status::kOptimal) continue;
    const bool withC = rc.status == Status::kOptimal;
    const std::vector<double> cl0 = md.col_lower, cu0 = md.col_upper;
    LpModel moved = md;
    for (int round = 0; round < 8; ++round) {
      Edits ed = randomEdits(rng, moved, b, cl0, cu0);
      ra = a.solve(ed, req);
      rb = b.solve(ed, req);
      agree(ra, rb, tag + " warm " + std::to_string(round));
      if (withC && c.hasState()) {
        rc = c.solve(ed, req);
        agree(rc, rb, tag + " warm (refined) " + std::to_string(round));
      }
      if (!a.hasState() || !b.hasState()) break;
    }
    ++compared;
    largeTies += c.counters().tiePinnedLargeTies;
    pinned += a.counters().tiePinnedSkips;
    ladderA += a.counters().tieLadderIterations;
    ladderB += b.counters().tieLadderIterations;
    check(b.counters().tiePinnedSkips == 0, tag + ": pinned gate fired while off");
  }
  check(pinned > 0, "tie-pinned: the gate never fired");
  check(largeTies > 0, "tie-pinned: the refinements never overruled a pin");
  std::cout << "tie-pinned: lps=" << compared << " pinnedSkips=" << pinned << " ladderIterations=" << ladderA << "/"
            << ladderB << " refinedOverrules=" << largeTies << '\n';
}

void testRandom() {
  std::vector<uint32_t> seeds = {20261018u};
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
    const int before = beers_test::failures;
    testRandomSeed(seed, trials, st);
    std::cout << "random seed " << seed << " trials=" << trials << ": solves=" << st.solves
              << " optimal=" << st.optimal << " infeasible=" << st.infeasible << " (certified " << st.certifiedInfeasible << ", exact " << st.exactInfeasible << ", tolerance " << st.toleranceInfeasible << " of which held to the LP as given " << st.toleranceAbsolute << ", mislabelled " << st.mislabelled << ")" << " cutoff=" << st.cutoffs
              << " unreliable=" << st.unreliable << " limits=" << st.limits
              << " (bounded " << st.limitBounds << ") tight_cutoffs=" << st.tightCutoffs
              << " shift_cutoff_restores=" << st.shiftCutoffRestores << " restores=" << st.restores
              << " failures=" << beers_test::failures - before << '\n';
  }
}

}  // namespace beers_lp_dual_simplex_test
