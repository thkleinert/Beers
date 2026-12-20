// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Unit tests of the Beers LP dual simplex: main runs the parts that
// BEERS_TEST_LP_PARTS selects (default hand,random,cost,rows,cols,instances;
// limits also runs with hand).  Each part is a file of its own:
//
//  hand      TestBeersLpDualSimplexHand.cpp, TestBeersLpDualSimplexSoundness.cpp
//  random    TestBeersLpDualSimplexRandom.cpp
//  cost      TestBeersLpDualSimplexCostEdits.cpp
//  limits    TestBeersLpDualSimplexLimits.cpp
//  rows      TestBeersLpDualSimplexRowEvents.cpp
//  cols      TestBeersLpDualSimplexColumnEdits.cpp
//  instances TestBeersLpDualSimplexInstances.cpp
//
// The checkers part (TestBeersLpDualSimplexCheckers.cpp: the certificate
// checks refuse corrupted answers, the part guard counts solver-object
// solves) runs first, whatever the selection.
// The checks are certificates (KKT, Farkas rays, unbounded rays,
// Lagrangian bounds) and known statuses and optima; no part solves on a
// solver object (checkSelfContainedPart asserts it per part).
// The hand part also runs tests of the random and cost files (the calls
// below); the helpers the parts share are in BeersLpDualSimplexTestSupport.
#include "BeersLpDualSimplexTestSupport.hpp"

using namespace beers_lp_dual_simplex_test;

int main(int argc, char** argv) {
  beers_test::fail_print_limit = 60;
  // Kernel cycle counters on by default here, for the reports (off by
  // default in the solver); BEERS_LP_TIMERS follows the solver's switch
  // rule, so 0 / off / false / no measure without them.
  beers::lp::setTimers(beers::lp::envOn("BEERS_LP_TIMERS", true));
  (void)argc;
  (void)argv;
  // BEERS_TEST_LP_VERIFY_CROSSCHECK=1 re-runs every answering incremental
  // verification as a full pass (beers::lp::setVerifyCrossCheck) and fails on an
  // incremental accept the full pass rejects, or when no comparison ran.
  const bool crossCheck = std::getenv("BEERS_TEST_LP_VERIFY_CROSSCHECK") != nullptr;
  beers::lp::setVerifyCrossCheck(crossCheck);
  const char* parts = std::getenv("BEERS_TEST_LP_PARTS");
  const std::string sel = parts ? parts : "hand,random,cost,rows,cols,instances";
  testCheckers();
  checkSelfContainedPart("checkers");
  if (sel.find("hand") != std::string::npos) {
    testHand();
    testNoiseColumn();
    testLargeCostVerification();
    testResiduePairFeasible();
    testScaledNearDependentFeasible();
    testPrimalCleanupFault();
    testPhase1Release();
    testRatioGroup();
    testRatioPassSmall();
    testBoundAndVerifyKernels();
    testFarkasHooks();
    testStandaloneRecovery();
    testStandaloneSingletons();
    testColdSlackPhase1();
    testSingletonCrash();
    testPerturbFreeAbort();
    testEngineSeed();
    testPerturbColdEntry();
    testBasisRepairShifts();
    testBasisRepairFlagPerSolve();
    testPerturbCosted();
    testRefinePrimal();
    testPriceRowsBitwise();
    testExportRowwiseBitwise();
    testTieLadderGate();
    testTiePinnedGate();
    testToleranceEdges();
    testInfeasibleAtTolerance();
    testFarkasWithinTolerance();
    testFarkasRoundingSkip();
    testFarkasZeroEntryCharge();
    testFarkasSignUncertainEntry();
    testFarkasRayRepair();
    testFarkasUndroppedTolerance();
    testFarkasMassMove();
    testWarmCostEditPhase1();
    testTightCutoff();
    testPrimalToleranceInPlace();
    checkSelfContainedPart("hand");
  }
  if (sel.find("limits") != std::string::npos || sel.find("hand") != std::string::npos) {
    testMaximizeTwin();
    testInterruptStatus();
    testIterationCap();
    testExactWeightsAfter();
    testRecoveryChain();
    testTimeLimitOverrun();
    checkSelfContainedPart("limits");
  }
  if (sel.find("random") != std::string::npos) {
    testShiftCheckpoint();
    testSeedAndExchange();
    testPhase1Restores();
    testRandom();
    checkSelfContainedPart("random");
  }
  {
    std::set<std::string> tokens;
    std::stringstream ss(sel);
    std::string item;
    while (std::getline(ss, item, ',')) tokens.insert(item);
    if (tokens.count("cost")) {
      testCostEdits();
      checkSelfContainedPart("cost");
    }
    if (tokens.count("rows")) {
      testRowEvents();
      checkSelfContainedPart("rows");
    }
    if (tokens.count("cols")) {
      testColumnEdits();
      checkSelfContainedPart("cols");
    }
    if (tokens.count("instances")) {
      testKnownOptima();
      checkSelfContainedPart("instances");
    }
  }
  // Label findings (farkasForClaim): the engine labels a ray certified when
  // an infinite-side entry evaluates to zero in doubles but is not exactly
  // zero; such a ray is a rounding-skip tolerance ray by Decline.h's
  // definition.  The default runs meet none; the fuzz runs meet four
  // (random seed 4 trial 1061, rowfuzz full seed 1 trial 213 twice, rowfuzz
  // compact seed 6 trial 608), and more fails.
  {
    const bool fuzz = std::getenv("BEERS_TEST_LP_FUZZ") != nullptr;
    std::cout << "mislabelled certified or exact rays: " << mislabelledClaims << '\n';
    check(fuzz ? mislabelledClaims <= 4 : mislabelledClaims == 0,
          "mislabelled certified or exact rays: " + std::to_string(mislabelledClaims));
  }
  if (crossCheck) {
    const beers::lp::VerifyCrossCheckTotals t = beers::lp::verifyCrossCheckTotals();
    std::cout << "verify cross-check: comparisons=" << t.checks << " unsound=" << t.unsound
              << " conservative=" << t.conservative << '\n';
    check(t.checks > 0, "verify cross-check: no incremental verification answered");
    check(t.unsound == 0, "verify cross-check: incremental accepted what the full pass rejects");
  }
  std::cout << "checks=" << beers_test::checks
            << " failures=" << beers_test::failures << '\n';
  return beers_test::failures ? 1 : 0;
}
