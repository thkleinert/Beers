// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The helpers shared by the parts of the Beers LP dual simplex unit tests
// (beers-test-lp-dual-simplex: TestBeersLpDualSimplex.cpp with main, and
// the part files TestBeersLpDualSimplex*.cpp): model building, the
// independent certificate checks, the part guard, random LPs
// with their edits and result checks, and the test functions main calls.
// The functions are defined in BeersLpDualSimplexTestSupport.cpp.
#ifndef BEERS_CHECK_BEERS_LP_DUAL_SIMPLEX_TEST_SUPPORT_HPP
#define BEERS_CHECK_BEERS_LP_DUAL_SIMPLEX_TEST_SUPPORT_HPP 1

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <list>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "beers/lp/Env.h"
#include "beers/lp/Timers.h"
#include "beers/lp/DualSimplex.h"
#include "beers/lp_iface/LpRequestDump.h"
#include "beers/lp_iface/LpRouteTally.h"

#include "LpRayChecks.hpp"
#include "TestUtil.hpp"

namespace beers_lp_dual_simplex_test {

using namespace beers::lp;
using beers_test::quiet::check;

// ---- model helpers ---------------------------------------------------------

std::string fmt(double v);

const double inf = kLpInf;

struct Dense {
  int m = 0, n = 0;
  std::vector<double> a;  // row-major m x n
  double& at(int i, int j) { return a[size_t(i) * size_t(n) + size_t(j)]; }
};

LpModel toModel(Dense& A, const std::vector<double>& c, const std::vector<double>& cl,
                const std::vector<double>& cu, const std::vector<double>& rl,
                const std::vector<double>& ru, double offset = 0);

constexpr double kU = 1.1102230246251565e-16;  // 2^-53

// KKT check in original units from the engine's exports (the 1e-7 contract
// of spec C2/C5).  Primal: column values and row activities A x (from x)
// within bounds; dual: c_j - y^T a_j and y_i with the signs their statuses
// demand.  A violation is measured beyond the floating-point resolution of
// the quantity, (nnz + 64) 2^-53 sum |terms|, the same allowance the
// engine's own verification uses.  residual / redcost: consistency of the
// exported row values and reduced costs (relative).
// atBound: complementary slackness, the largest distance of a nonbasic
// variable (column value, row activity) from the bound its status names
// (a free nonbasic column from zero), beyond the resolution of the bound.
struct Kkt {
  double primal = 0, dual = 0, residual = 0, redcost = 0, atBound = 0, objective = 0;
  bool ok(double tol = 1e-7) const {
    return primal <= tol && dual <= tol && residual <= tol && redcost <= tol && atBound <= tol;
  }
  std::string str() const {
    return "primal=" + fmt(primal) + " dual=" + fmt(dual) + " residual=" + fmt(residual) +
           " redcost=" + fmt(redcost) + " at_bound=" + fmt(atBound);
  }
};

// An answer as the engine exports it: column values, row activities, row
// duals, reduced costs and the basis statuses.
struct Answer {
  std::vector<double> x, s, y, d;
  LpBasis basis;
};
Answer exportAnswer(const DualSimplex& ds);

Kkt kktCheck(const LpModel& md, const std::vector<double>& cl, const std::vector<double>& cu,
             const std::vector<double>& rl, const std::vector<double>& ru,
             const DualSimplex& ds);
Kkt kktCheck(const LpModel& md, const std::vector<double>& cl, const std::vector<double>& cu,
             const std::vector<double>& rl, const std::vector<double>& ru,
             const Answer& answer);

// The certificate checks (comments at the definitions): Unbounded,
// Farkas (Infeasible) and the Lagrangian bound (Cutoff and limits).
bool unboundedCheck(const LpModel& md, const DualSimplex& ds, std::string* why);
bool unboundedCheck(const LpModel& md, const Answer& answer, const std::vector<double>& ray, std::string* why);
// Unbounded at tolerance, for a tolerance claim's ray (the rule at the
// definition); the second form checks a given point x and ray r.
bool unboundedToleranceCheck(const LpModel& md, const DualSimplex& ds, std::string* why);
bool unboundedToleranceCheck(const LpModel& md, const std::vector<double>& x, const std::vector<double>& r,
                             std::string* why);
bool farkasCheck(const LpModel& md, const std::vector<double>& cl, const std::vector<double>& cu,
                 const std::vector<double>& rl, const std::vector<double>& ru,
                 const DualSimplex& ds, std::string* why = nullptr, double relax = 1e-7,
                 bool roundingSkip = false, bool* mislabelled = nullptr);
bool farkasCheck(const LpModel& md, const std::vector<double>& cl, const std::vector<double>& cu,
                 const std::vector<double>& rl, const std::vector<double>& ru,
                 const std::vector<double>& ray, std::string* why = nullptr, double relax = 1e-7,
                 bool roundingSkip = false, bool* mislabelled = nullptr);
double lagrangeCheck(const LpModel& md, const std::vector<double>& cl, const std::vector<double>& cu,
                     const std::vector<double>& rl, const std::vector<double>& ru,
                     const DualSimplex& ds);
double lagrangeCheck(const LpModel& md, const std::vector<double>& cl, const std::vector<double>& cu,
                     const std::vector<double>& rl, const std::vector<double>& ru,
                     const std::vector<double>& rowDuals);

// The guard of a part: no solve of the part ran on a solver object (no
// HiGHS simplex solve, no engine solve as an object's simplex solver):
// the tests check the engine against certificates and known values, not
// against a second solver.  Resets the counts for the next part.  It
// counts the solves that reach a simplex solver (the route tally's HiGHS
// simplex and engine-as-object rows): an object solve that ends without
// one, such as an interior point solve without crossover or a solve
// presolve decides alone, is not counted.
void checkSelfContainedPart(const std::string& part);
// The solver-object solves since `from` by simplex solver, and a restart
// of the part guard's count (the checker self-test runs such solves on
// purpose and then restarts it).
struct ObjectSolves {
  int64_t highs = 0, engine = 0;
};
ObjectSolves objectSolvesSince(const LpRouteCounts& from);
void restartPartGuard();
// The objective an Optimal answer reports is c^T x of its point (1e-9
// relative); a cutoff or limit bound is no larger than the Lagrangian
// bound L(y) of its own duals (1e-9 relative).
bool objectiveIsCx(const Kkt& k, double objective);
// Did the engine make an absolute-rule Infeasible claim since checkResult
// last saw it (its counter of absolute claims)?  An Infeasible result does
// not say which rule made it; a claim made by a solve checkResult does not
// see is attributed to the next checked one.
bool absoluteClaimSince(const DualSimplex& ds);
bool boundWithinLagrange(double bound, double L);

// The optimum of `md` by a fresh engine solve from the slack basis, for
// placing cutoffs near it (status Optimal or not; the answer is checked by
// the caller's certificates where it matters).
struct EngineOptimum {
  bool optimal = false;
  double objective = 0;
};
EngineOptimum engineOptimum(const LpModel& md);

// ---- random LPs ------------------------------------------------------------

struct RandomLp {
  LpModel md;
  Dense A;
};

RandomLp makeRandom(std::mt19937& rng, int m, int n, double density, bool badScale);

DualState expanded(const DualSimplex& ds, const Checkpoint& cp);
bool statesEqual(const DualState& a, const DualState& b);

// Outcome classes of one checked solve.
struct RandomStats {
  int solves = 0, optimal = 0, infeasible = 0, cutoffs = 0, unreliable = 0, restores = 0;
  int limits = 0, limitBounds = 0;
  int shiftCutoffRestores = 0;  // checkpoint/restore tests at Cutoff with shifts
  int tightCutoffs = 0;
  int unbounded = 0;            // Unbounded claims (primal phase 2), certified
  // Infeasible answers by proof kind (Decline.h): certified, exact
  // (absolute rule; met in the fuzz runs), tolerance, and of the tolerance
  // ones those held to the LP as given (absolute rule or recovery chain).
  int certifiedInfeasible = 0, exactInfeasible = 0, toleranceInfeasible = 0, toleranceAbsolute = 0;
  // certified or exact claims whose ray has a nonzero infinite-side entry
  // within its rounding bound (farkasForClaim: a label finding)
  int mislabelled = 0;
};

void checkResult(const std::string& tag, const LpModel& md, const DualSimplex& ds, const Result& r,
                 double cutoff, RandomStats& st);
// The Farkas check of an Infeasible answer against what its claim states
// (the rule per proof kind at the definition); st (optional) counts the
// answers by kind.
bool farkasForClaim(const LpModel& md, const DualSimplex& ds, const Result& r, std::string* why,
                    RandomStats* st = nullptr);
// The label findings of farkasForClaim in the process, and the certified
// and exact claims it checked (main requires no finding).
extern int64_t mislabelledClaims, labelledClaims;
Edits randomEdits(std::mt19937& rng, LpModel& md, const DualSimplex& ds,
                     const std::vector<double>& cl0, const std::vector<double>& cu0);
Edits fullEdits(const LpModel& md);
void shiftCutoffRestore(const std::string& tag, std::mt19937& rng, LpModel& md, DualSimplex& ds,
                        double cutoff, const std::vector<double>& cl0, const std::vector<double>& cu0,
                        RandomStats& st);

// ---- the test functions main calls, by part file --------------------------

// TestBeersLpDualSimplexHand.cpp
void testHand();
void testEngineSeed();

// TestBeersLpDualSimplexSoundness.cpp
void testNoiseColumn();
void testResiduePairFeasible();
void testScaledNearDependentFeasible();
void testLargeCostVerification();
void testPrimalCleanupFault();
void testPhase1Release();
void testBasisRepairShifts();
void testBasisRepairFlagPerSolve();
void testPerturbColdEntry();
void testPerturbCosted();
void testRefinePrimal();
void testPerturbFreeAbort();
void testRatioGroup();
void testRatioPassSmall();
void testRatioLongRow();
void testBoundAndVerifyKernels();
void testFarkasHooks();
void testToleranceEdges();
void testInfeasibleAtTolerance();
void testFarkasRayRepair();
void testFarkasUndroppedTolerance();
void testFarkasMassMove();
void testWarmCostEditPhase1();
void testFarkasRoundingSkip();
void testFarkasZeroEntryCharge();
void testFarkasSignUncertainEntry();
void testFarkasWithinTolerance();
void testTightCutoff();

// TestBeersLpDualSimplexRandom.cpp
void testStandaloneRecovery();
void testStandaloneSingletons();
void testSingletonCrash();
void testColdSlackPhase1();
void testPhase1Restores();
void testSeedAndExchange();
void testPriceRowsBitwise();
void testPriceRowsUnsorted();
void testExportRowwiseBitwise();
void testTieLadderGate();
void testTiePinnedGate();
void testRandom();

// TestBeersLpDualSimplexLimits.cpp
void testMaximizeTwin();
void testInterruptStatus();
void testExactWeightsAfter();
void testIterationCap();
void testRecoveryChain();
void testTimeLimitOverrun();

// TestBeersLpDualSimplexCostEdits.cpp
void testCostEdits();
void testPrimalToleranceInPlace();
void testShiftCheckpoint();

// TestBeersLpDualSimplexRowEvents.cpp
void testRowEvents();

// TestBeersLpDualSimplexColumnEdits.cpp
void testColumnEdits();

// TestBeersLpDualSimplexInstances.cpp
void testKnownOptima();

// TestBeersLpDualSimplexCheckers.cpp
void testCheckers();

}  // namespace beers_lp_dual_simplex_test

#endif
