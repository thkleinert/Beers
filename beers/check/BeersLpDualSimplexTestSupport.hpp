// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The helpers shared by the parts of the Beers LP dual simplex unit tests
// (beers-test-lp-dual-simplex: TestBeersLpDualSimplex.cpp with main, and
// the part files TestBeersLpDualSimplex*.cpp): model building, the
// independent certificate checks, the reference solve by the HiGHS
// simplex and the solver-object path solve, random LPs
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

#include "beers/lp_data/Highs.h"
#include "beers/lp/Env.h"
#include "beers/lp/Timers.h"
#include "beers/lp/DualSimplex.h"
#include "beers/lp_iface/LpRequestDump.h"
#include "beers/lp_iface/LpRouteTally.h"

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
struct Kkt {
  double primal = 0, dual = 0, residual = 0, redcost = 0, objective = 0;
  bool ok(double tol = 1e-7) const {
    return primal <= tol && dual <= tol && residual <= tol && redcost <= tol;
  }
  std::string str() const {
    return "primal=" + fmt(primal) + " dual=" + fmt(dual) + " residual=" + fmt(residual) +
           " redcost=" + fmt(redcost);
  }
};

Kkt kktCheck(const LpModel& md, const std::vector<double>& cl, const std::vector<double>& cu,
             const std::vector<double>& rl, const std::vector<double>& ru,
             const DualSimplex& ds);

// The certificate checks (comments at the definitions): Unbounded,
// Farkas (Infeasible) and the Lagrangian bound (Cutoff and limits).
bool unboundedCheck(const LpModel& md, const DualSimplex& ds, std::string* why);
bool farkasCheck(const LpModel& md, const std::vector<double>& cl, const std::vector<double>& cu,
                 const std::vector<double>& rl, const std::vector<double>& ru,
                 const DualSimplex& ds, std::string* why = nullptr, double relax = 1e-7);
double lagrangeCheck(const LpModel& md, const std::vector<double>& cl, const std::vector<double>& cu,
                     const std::vector<double>& rl, const std::vector<double>& ru,
                     const DualSimplex& ds);

// Solves by a fresh solver object (presolve off, simplex, one thread).
struct Reference {
  HighsModelStatus status;
  double objective;
};
// The simplex solver a test's solver object runs, set on the object
// (bilevel_simplex_solver), never left to the option's default.
enum class ObjectSimplex { kHighs, kEngine };
// The option value of `simplex` ("highs", "beers-lp").
const char* simplexSolverName(ObjectSimplex simplex);
// The reference of the agreement checks: the HiGHS simplex, an
// implementation independent of the engine.
Reference referenceSolve(const LpModel& md);
// The solver-object path: the engine as the object's simplex solver
// (beers-lp), the path the solver runs.  Its checks compare the engine
// through the solver object with the engine called directly.
Reference objectPathSolve(const LpModel& md);
// Runs `h`, whose simplex solver the caller set to `simplex` before
// loading the model, and counts the solve
// for the part's guard: a reference solve the engine answers fails.
void runCounted(Highs& h, ObjectSimplex simplex);
// The guard of a part: its reference solves ran, the HiGHS simplex
// answered them and the engine none; its solver-object path solves ran on
// the engine.  Resets the counts for the next part.
void checkReferencePart(const std::string& part);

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
  int toleranceLevel = 0;       // Optimal, KKT-clean at 1e-7, objective off native (see below)
  int nativeContradicted = 0;   // our certified claim stands against native
  int limits = 0, limitBounds = 0;
  int shiftCutoffRestores = 0;  // checkpoint/restore tests at Cutoff with shifts
  int tightCutoffs = 0;
  int unbounded = 0;            // Unbounded claims (primal phase 2), native agrees
};

void checkResult(const std::string& tag, const LpModel& md, const DualSimplex& ds, const Result& r,
                 const Reference& ref, double cutoff, RandomStats& st);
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

}  // namespace beers_lp_dual_simplex_test

#endif
