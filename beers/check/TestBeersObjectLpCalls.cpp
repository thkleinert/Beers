// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// An LP on its own solver object (BeersObjectLp, through the test LP's call
// forms, BeersTestLp): every edit, view and solve must agree bitwise with a
// raw Highs, the per-solve overrides must be restored, the work clocks and
// limits must act as specified, and requests it cannot honour are refused.
// Design: beers/docs/simplex_interface.md.
#include "BeersObjectLpTestSupport.hpp"
#include "ipm/IpxWrapper.h"

TEST_CASE("LpIfaceStatusMap", "[lp_iface]") {
  for (int s = static_cast<int>(HighsModelStatus::kMin);
       s <= static_cast<int>(HighsModelStatus::kMax); s++) {
    const HighsModelStatus ms = static_cast<HighsModelStatus>(s);
    LpStatus expected = LpStatus::kError;
    switch (ms) {
      case HighsModelStatus::kNotset:
        expected = LpStatus::kNotSolved;
        break;
      case HighsModelStatus::kOptimal:
        expected = LpStatus::kOptimal;
        break;
      case HighsModelStatus::kModelEmpty:
        expected = LpStatus::kUnknown;  // a solve refines it (row bounds)
        break;
      case HighsModelStatus::kInfeasible:
        expected = LpStatus::kInfeasible;
        break;
      case HighsModelStatus::kUnbounded:
        expected = LpStatus::kUnbounded;
        break;
      case HighsModelStatus::kUnboundedOrInfeasible:
        expected = LpStatus::kUnboundedOrInfeasible;
        break;
      case HighsModelStatus::kObjectiveBound:
        expected = LpStatus::kObjectiveCutoff;
        break;
      case HighsModelStatus::kIterationLimit:
        expected = LpStatus::kIterationLimit;
        break;
      case HighsModelStatus::kTimeLimit:
        expected = LpStatus::kTimeLimit;
        break;
      case HighsModelStatus::kInterrupt:
      case HighsModelStatus::kHighsInterrupt:
        expected = LpStatus::kInterrupted;
        break;
      case HighsModelStatus::kUnknown:
      case HighsModelStatus::kObjectiveTarget:
        expected = LpStatus::kUnknown;
        break;
      default:
        expected = LpStatus::kError;
        break;
    }
    REQUIRE(lp_iface_conversions::lpStatusOfModelStatus(ms) == expected);
  }
  std::set<std::string> names;
  for (int s = static_cast<int>(LpStatus::kNotSolved);
       s <= static_cast<int>(LpStatus::kError); s++)
    names.insert(lpStatusToString(static_cast<LpStatus>(s)));
  REQUIRE(names.size() == 12);
}

TEST_CASE("LpIfaceSelection", "[lp_iface]") {
  // A default basis carries no payload.
  LpBasis empty;
  REQUIRE(empty.payload_source == BeersLpSource::kNone);
  REQUIRE(std::string(beersLpSourceName(BeersLpSource::kDefault)) == "default");
  REQUIRE(std::string(beersLpSourceName(BeersLpSource::kBeersLp)) == "beers-lp");

  // The engine-less instance is the HiGHS adapter itself.
  std::unique_ptr<BeersTestLp> plain = makeTestLp(false);
  REQUIRE(plain != nullptr);
  // With the engine it is the adapter too, its solver object's class
  // taking the engine's routes.
  std::unique_ptr<BeersTestLp> routed =
      makeTestLp(true);
  REQUIRE(routed != nullptr);
  REQUIRE(routed->routeClass().lanes ==
          (kBeersSimplexLaneStates | kBeersSimplexLaneCleanup));
  REQUIRE(plain->routeClass().lanes ==
          kBeersSimplexLaneNone);

  std::unique_ptr<BeersTestLp> highs =
      makeTestLp(true);
  REQUIRE(highs != nullptr);
  REQUIRE(highs->numCols() == 0);
}

// The solver option bilevel_simplex_solver selects the simplex solver of the
// LPs that carry routed hints (with the engine's cleanup lane); it is read
// per Highs instance.  There is no
// LP-LP option, and the simplex solver takes no value but its two.
TEST_CASE("LpIfaceSimplexSolverOption", "[lp_iface]") {
  Highs highs;
  highs.setOptionValue("output_flag", false);
  REQUIRE(highs.setOptionValue("lp_backend", "highs") == HighsStatus::kError);
  REQUIRE(highs.setOptionValue("bilevel_simplex_solver", "none") ==
          HighsStatus::kError);
  // The documented default is the Beers LP engine. This test process pins
  // the option sets it creates to "highs" (BeersTestMain.cpp), unless it
  // runs against the engine, so the engine is selected explicitly here.
  const beers::FeatureControl* solver_control =
      beers::find_feature_control("bilevel_simplex_solver");
  REQUIRE(solver_control != nullptr);
  REQUIRE(beers::feature_control_default(*solver_control) == "beers-lp");
  REQUIRE(highs.setOptionValue("bilevel_simplex_solver", "beers-lp") ==
          HighsStatus::kOk);
  REQUIRE(highs.getOptions().bilevel_simplex_solver == "beers-lp");
  // The object's own simplex solver follows the option
  REQUIRE(dynamic_cast<const BeersSimplex*>(&highs.simplexSolver()) !=
          nullptr);
  REQUIRE(beers::util::beers_lp_selected(highs.getOptions()));
  {
    std::unique_ptr<BeersTestLp> lp =
        makeRoutedTestLp(highs.getOptions());
    REQUIRE(routesOf(lp.get())->cleanupEnabled());
  }
  REQUIRE(highs.setOptionValue("bilevel_simplex_solver", "highs") ==
          HighsStatus::kOk);
  REQUIRE(dynamic_cast<const HighsSimplex*>(&highs.simplexSolver()) !=
          nullptr);
  REQUIRE(!beers::util::beers_lp_selected(highs.getOptions()));
  REQUIRE(makeRoutedTestLp(highs.getOptions())->routeClass().lanes ==
          kBeersSimplexLaneNone);
}

// A routed LP (BeersObjectLp::setUpRouted) solves by the engine alone under
// beers-lp and by the HiGHS simplex alone under highs: the process tally's
// HiGHS simplex count stays 0 under the first, its engine counts (route offers,
// engine workspaces, engine solves in solver objects) stay 0 under the
// second.  A routed request leaves the options as they were.
TEST_CASE("LpIfaceRoutedSolveCounts", "[lp_iface]") {
  for (const char* selector : {"beers-lp", "highs"}) {
    INFO("selector " << selector);
    const bool engine = std::string(selector) == "beers-lp";
    Highs host;
    host.setOptionValue("output_flag", false);
    REQUIRE(host.setOptionValue("bilevel_simplex_solver", selector) ==
            HighsStatus::kOk);
    std::unique_ptr<BeersTestLp> lp =
        makeRoutedTestLp(host.getOptions());
    REQUIRE(lp->loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
    const BeersOptions before = lp->highs().getOptions();
    LpRouteCounts c0, c1;
    lpRouteTallyRead(c0);
    LpSolveResult result;
    LpSolveRequest request;
    request.hints = kLpHintBilevelPairTree;
    request.time_limit = 100.0;
    request.iteration_limit = 100000;
    request.objective_cutoff = 1e9;
    request.method = LpMethod::kDualSimplex;
    REQUIRE(lp->solve(request, result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    const double optimum = result.objective;
    for (LpIndex j = 0; j < 8; ++j) {
      // a node's bound change and its re-solve, then the parent's bounds
      LpModel model;
      REQUIRE(BeersObjectLp::fromHighsLp(lp->highs().getLp(), model) == LpReturn::kOk);
      const double lower = model.col_lower[j], upper = model.col_upper[j];
      const double mid = std::isfinite(upper) ? 0.5 * (lower + upper)
                                              : lower + 1.0;
      REQUIRE(lp->changeColBounds(1, &j, &lower, &mid) == LpReturn::kOk);
      REQUIRE(lp->solve(request, result) != LpReturn::kError);
      REQUIRE(lp->changeColBounds(1, &j, &lower, &upper) == LpReturn::kOk);
      REQUIRE(lp->solve(request, result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      REQUIRE(std::abs(result.objective - optimum) <=
              1e-7 * (1.0 + std::abs(optimum)));
    }
    // A reader's reference stays valid and unchanged while the other
    // vectors are read, the duals formed or made mutable (the lazy export
    // never moves a vector a reader holds)
    {
      const std::vector<double>& x = lp->colValues();
      const std::vector<double> x_copy = x;
      const std::vector<double>& y = lp->rowDuals();
      const std::vector<double> y_copy = y;
      (void)lp->colDuals();
      (void)lp->rowValues();
      std::vector<double>& z = lp->mutableColDuals();
      REQUIRE(z.size() == size_t(lp->numCols()));
      REQUIRE(x == x_copy);
      REQUIRE(y == y_copy);
      REQUIRE(lp->colValues() == x_copy);
    }
    lpRouteTallyRead(c1);
    int64_t offered = 0;
    for (int k = 0; k < kLpRouteClassCount; ++k)
      offered += c1.cls[k].offered - c0.cls[k].offered;
    const int64_t builtin = c1.builtin_simplex_solves - c0.builtin_simplex_solves;
    const int64_t seam = c1.seam_simplex_solves - c0.seam_simplex_solves;
    const int64_t loads = c1.workspace_loads - c0.workspace_loads;
    if (engine) {
      REQUIRE(builtin == 0);
      REQUIRE(offered > 0);
    } else {
      REQUIRE(builtin > 0);
      REQUIRE(offered == 0);
      REQUIRE(seam == 0);
      REQUIRE(loads == 0);
    }
    // The request's limits, method and cutoff never reached the options
    const BeersOptions& after = lp->highs().getOptions();
    REQUIRE(after.time_limit == before.time_limit);
    REQUIRE(after.objective_bound == before.objective_bound);
    REQUIRE(after.simplex_iteration_limit == before.simplex_iteration_limit);
    REQUIRE(after.simplex_strategy == before.simplex_strategy);
    REQUIRE(after.solver == before.solver);
    REQUIRE(after.presolve == before.presolve);
  }
}

// After a routed answer the engine's routes may drop their states without
// a new solve (an in-place rewrite of the LP, an option change, an
// external change).  What a reader then sees must be what the HiGHS simplex's
// reader sees: the answer of the last solve with its validity and status,
// never an older solve's vectors under the last answer's flags.
TEST_CASE("LpIfaceRoutedAnswerSurvivesDrop", "[lp_iface]") {
  struct Seen {
    bool primal, dual;
    LpStatus status;
    std::vector<double> x, y, x_solved;
  };
  auto run = [](const char* selector, int how) {
    Highs host;
    host.setOptionValue("output_flag", false);
    REQUIRE(host.setOptionValue("bilevel_simplex_solver", selector) ==
            HighsStatus::kOk);
    std::unique_ptr<BeersTestLp> lp =
        makeRoutedTestLp(host.getOptions());
    REQUIRE(lp->loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
    LpSolveRequest request;
    request.hints = kLpHintBilevelPairTree;
    request.method = LpMethod::kDualSimplex;
    LpSolveResult result;
    REQUIRE(lp->solve(request, result) == LpReturn::kOk);
    // a node: one bound moved, re-solved warm (the routes answer it)
    LpModel model;
    REQUIRE(BeersObjectLp::fromHighsLp(lp->highs().getLp(), model) == LpReturn::kOk);
    const LpIndex j = 0;
    const double lower = model.col_lower[j];
    const double upper = lower + 1.0;
    REQUIRE(lp->changeColBounds(1, &j, &lower, &upper) == LpReturn::kOk);
    REQUIRE(lp->solve(request, result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    const std::vector<double> x_solved = lp->colValues();
    BeersTestLp* hb = lp.get();
    if (how == 0) {
      // an in-place rewrite of the objective offset, reported
      hb->highs().changeObjectiveOffset(hb->highs().getLp().offset_);
      lp->highs().dropSimplexRetainedStates();
    } else if (how == 1) {
      REQUIRE(hb->setHighsOptionValue("random_seed", HighsInt{7}) ==
              HighsStatus::kOk);
    } else {
      lp->highs().dropSimplexRetainedStates();
    }
    Seen seen;
    seen.primal = lp->primalValuesValid();
    seen.dual = lp->dualValuesValid();
    LpSolveResult state;
    lp->currentSolveState(state);
    seen.status = state.status;
    seen.x = lp->colValues();
    seen.y = lp->rowDuals();
    seen.x_solved = x_solved;
    return seen;
  };
  for (int how = 0; how < 3; ++how) {
    INFO("change " << how);
    const Seen engine = run("beers-lp", how);
    const Seen builtin = run("highs", how);
    REQUIRE(engine.primal == builtin.primal);
    REQUIRE(engine.dual == builtin.dual);
    REQUIRE(engine.status == builtin.status);
    REQUIRE(engine.x.size() == builtin.x.size());
    // where the HiGHS simplex still reads its answer, the engine's reader reads
    // the answer of the same solve (the two may be different optimal
    // vertices)
    if (builtin.primal) {
      REQUIRE(builtin.x == builtin.x_solved);
      REQUIRE(engine.x == engine.x_solved);
    }
  }
}

// The routes refuse only what the composite solver object refused (a callback
// chain, a crossed bound): an object that would not skip its skeleton for
// another reason (log output on, no warm start, a run() whose thread count
// is not the calling thread's scheduler size, as a fixed-thread auxiliary
// LP at more than one thread) still has its hinted re-solves answered by
// the engine's routes.
TEST_CASE("LpIfaceRoutesAnswerWithoutTheDirectPath", "[lp_iface]") {
  // The third variant needs a scheduler of more than one thread, the
  // default size; a case before may have left a one-thread scheduler
  // behind, which ensureScheduler() would keep.
  Highs::resetGlobalScheduler(true);
  ensureScheduler();
  const int attached = highs::parallel::attached_num_threads();
  for (int variant = 0; variant < 3; ++variant) {
    if (variant == 2 && attached <= 1) continue;
    INFO("variant " << variant);
    Highs host;
    host.setOptionValue("output_flag", false);
    REQUIRE(host.setOptionValue("bilevel_simplex_solver", "beers-lp") ==
            HighsStatus::kOk);
    std::unique_ptr<BeersTestLp> lp =
        makeRoutedTestLp(host.getOptions());
    BeersTestLp* hb = lp.get();
    REQUIRE(hb != nullptr);
    if (variant == 0) {
      LpSettings settings;
      settings.output = LpToggle::kOn;
      REQUIRE(lp->configure(settings) == LpReturn::kOk);
      hb->setHighsOptionValue("log_to_console", false);
    } else if (variant == 1) {
      REQUIRE(hb->setHighsOptionValue("use_warm_start", false) ==
              HighsStatus::kOk);
    } else {
      LpSettings settings;
      settings.threads = LpThreads::kFixed;
      settings.num_threads = attached == 2 ? 3 : 2;
      REQUIRE(lp->configure(settings) == LpReturn::kOk);
      hb->setRunEntry(true);
    }
    REQUIRE(lp->loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
    LpSolveRequest request;
    request.hints = kLpHintBilevelPairTree;
    request.method = LpMethod::kDualSimplex;
    LpSolveResult result;
    LpRouteCounts c0, c1;
    lpRouteTallyRead(c0);
    // the first solve and three node re-solves after a bound change
    REQUIRE(lp->solve(request, result) != LpReturn::kError);
    for (LpIndex j = 0; j < 3; ++j) {
      LpModel model;
      REQUIRE(BeersObjectLp::fromHighsLp(lp->highs().getLp(), model) == LpReturn::kOk);
      const double lower = model.col_lower[j];
      const double upper = lower + 2.0;
      REQUIRE(lp->changeColBounds(1, &j, &lower, &upper) == LpReturn::kOk);
      REQUIRE(lp->solve(request, result) != LpReturn::kError);
      REQUIRE(result.route == LpSolveRoute::kSpecialised);
    }
    lpRouteTallyRead(c1);
    REQUIRE(c1.builtin_simplex_solves == c0.builtin_simplex_solves);
  }
}

// A repair of sub-tolerance bound crossings by the object's solve is a
// bound edit, not a new LP: the engine's routes keep their workspace (no
// reload at the next routed solve).
TEST_CASE("LpIfaceBoundRepairKeepsRouteState", "[lp_iface]") {
  Highs host;
  host.setOptionValue("output_flag", false);
  REQUIRE(host.setOptionValue("bilevel_simplex_solver", "beers-lp") ==
          HighsStatus::kOk);
  std::unique_ptr<BeersTestLp> lp =
      makeRoutedTestLp(host.getOptions());
  REQUIRE(lp->loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
  LpSolveRequest request;
  request.hints = kLpHintBilevelPairTree;
  request.method = LpMethod::kDualSimplex;
  LpSolveResult result;
  REQUIRE(lp->solve(request, result) == LpReturn::kOk);
  LpModel model;
  REQUIRE(BeersObjectLp::fromHighsLp(lp->highs().getLp(), model) == LpReturn::kOk);
  LpIndex j = 0;
  while (j < model.num_col && !(std::isfinite(model.col_lower[j]))) ++j;
  REQUIRE(j < model.num_col);
  const double lower = model.col_lower[j], upper = model.col_upper[j];
  // a node solve that settles the routes' workspace
  const double up1 = lower + 1.0;
  REQUIRE(lp->changeColBounds(1, &j, &lower, &up1) == LpReturn::kOk);
  REQUIRE(lp->solve(request, result) == LpReturn::kOk);
  LpRouteCounts c0, c1;
  lpRouteTallyRead(c0);
  // a crossing below the primal feasibility tolerance: the object's solve
  // repairs it in place
  const double crossed = lower - 1e-9;
  REQUIRE(lp->changeColBounds(1, &j, &lower, &crossed) == LpReturn::kOk);
  REQUIRE(lp->solve(request, result) != LpReturn::kError);
  // back to the node's bounds: a warm routed solve on the same workspace
  REQUIRE(lp->changeColBounds(1, &j, &lower, &up1) == LpReturn::kOk);
  REQUIRE(lp->solve(request, result) == LpReturn::kOk);
  REQUIRE(result.route == LpSolveRoute::kSpecialised);
  lpRouteTallyRead(c1);
  REQUIRE(c1.workspace_loads == c0.workspace_loads);
  (void)upper;
}

// The object's simplex work counters stay monotone when the selector
// rebuilds its simplex solver.
TEST_CASE("LpIfaceWorkCountersAcrossRebuild", "[lp_iface]") {
  ensureScheduler();
  ProfilingHolder holder;
  Highs h;
  h.setOptionValue("output_flag", false);
  REQUIRE(h.setOptionValue("bilevel_simplex_solver", "beers-lp") ==
          HighsStatus::kOk);
  REQUIRE(h.passModel(ifaceAdlittle()) != HighsStatus::kError);
  REQUIRE(h.run() == HighsStatus::kOk);
  const double t1 = h.cumulativeSyntheticTick();
  REQUIRE(t1 > 0);
  REQUIRE(h.setOptionValue("bilevel_simplex_solver", "highs") ==
          HighsStatus::kOk);
  REQUIRE(h.cumulativeSyntheticTick() >= t1);
  h.clearSolver();
  REQUIRE(h.run() == HighsStatus::kOk);
  const double t2 = h.cumulativeSyntheticTick();
  REQUIRE(t2 >= t1);
  REQUIRE(h.setOptionValue("bilevel_simplex_solver", "beers-lp") ==
          HighsStatus::kOk);
  REQUIRE(h.cumulativeSyntheticTick() >= t2);
  (void)holder;
}

TEST_CASE("LpIfaceForwardingBitwise", "[lp_iface]") {
  std::vector<HighsLp> fixtures;
  fixtures.push_back(ifaceTinyLp());
  fixtures.push_back(ifaceAvgasLp());
  fixtures.push_back(ifaceInfeasibleLp());
  fixtures.push_back(ifaceUnboundedLp());
  fixtures.push_back(ifaceRowKindsLp());
  fixtures.push_back(ifaceAdlittle());
  const BeersTestEntry entries[] = {BeersTestEntry::kRun,
                                  BeersTestEntry::kOptimizeLp};
  for (size_t f = 0; f < fixtures.size(); f++) {
    for (BeersTestEntry entry : entries) {
      INFO("fixture " << f << " entry " << static_cast<int>(entry));
      for (int load_mode = 0; load_mode < 3; load_mode++)
        runForwardingScript(fixtures[f], entry, load_mode);
    }
  }
}

TEST_CASE("LpIfaceRequestRestores", "[lp_iface]") {
  const LpMethod methods[] = {LpMethod::kDualSimplex, LpMethod::kPrimalSimplex,
                              LpMethod::kBarrier};
  for (LpMethod method : methods) {
    BeersTestLp be;
    Highs& h = be.highs();
    REQUIRE(be.loadModel(toModel(ifaceAvgasLp())) == LpReturn::kOk);
    // Distinctive pre-solve values.
    h.setOptionValue("time_limit", 1234.5);
    h.setOptionValue("objective_bound", 9.75e7);
    h.setOptionValue("simplex_iteration_limit", HighsInt{77777});
    h.setOptionValue("ipm_iteration_limit", HighsInt{555});
    h.setOptionValue("presolve", kHighsChooseString);
    h.setOptionValue("run_crossover", kHighsChooseString);
    h.setOptionValue("simplex_strategy", HighsInt{kSimplexStrategyChoose});
    h.setOptionValue("solver", kHighsChooseString);
    const BeersOptions before = h.getOptions();

    std::atomic<bool> flag(false);
    LpSolveRequest request;
    request.method = method;
    request.presolve = LpToggle::kOff;
    request.crossover = LpToggle::kOn;
    request.time_limit = 100.0;
    // Only what the method honours; the rest is refused (LpIfaceMethodLimits).
    if (be.honoursWorkLimit(method)) {
      request.work_limit = 1e12;
      request.work_deadline = 1e13;
    }
    request.iteration_limit = 100000;
    request.ipm_iteration_limit = 1000;
    request.objective_cutoff = 1e9;
    if (be.honoursInterrupt(method)) request.interrupt = &flag;
    LpSolveResult result;
    be.solve(request, result);
    REQUIRE(result.status == LpStatus::kOptimal);

    const BeersOptions& after = h.getOptions();
    REQUIRE(after.time_limit == before.time_limit);
    REQUIRE(after.objective_bound == before.objective_bound);
    REQUIRE(after.simplex_iteration_limit == before.simplex_iteration_limit);
    REQUIRE(after.ipm_iteration_limit == before.ipm_iteration_limit);
    REQUIRE(after.presolve == before.presolve);
    REQUIRE(after.run_crossover == before.run_crossover);
    REQUIRE(after.simplex_strategy == before.simplex_strategy);
    REQUIRE(after.solver == before.solver);
  }
}

// configure() must leave the last solve's results readable: a caller that
// tightens a tolerance for one solve restores it before it reads the answer.
TEST_CASE("LpIfaceConfigureKeepsAnswer", "[lp_iface]") {
  std::unique_ptr<BeersTestLp> be = makeTestLp(true);
  REQUIRE(be->loadModel(toModel(ifaceAvgasLp())) == LpReturn::kOk);
  LpSettings base;
  base.primal_feasibility_tolerance = 1e-7;
  base.dual_feasibility_tolerance = 1e-7;
  REQUIRE(be->configure(base) == LpReturn::kOk);

  // The tightened solve, as the caller issues it.
  LpSettings tight;
  tight.primal_feasibility_tolerance = 1e-10;
  REQUIRE(be->configure(tight) == LpReturn::kOk);
  LpSolveRequest request;
  request.method = LpMethod::kDualSimplex;
  LpSolveResult result;
  be->solve(request, result);
  REQUIRE(result.status == LpStatus::kOptimal);

  const std::vector<double> x = be->colValues(), d = be->colDuals();
  const std::vector<double> r = be->rowValues(), y = be->rowDuals();
  const double objective = be->objectiveValue();
  LpBasis basis;
  be->getBasis(basis);
  LpSolveResult state;
  REQUIRE(be->currentSolveState(state) == LpReturn::kOk);

  auto requireSameAnswer = [&]() {
    REQUIRE(be->primalValuesValid());
    REQUIRE(be->dualValuesValid());
    REQUIRE(be->colValues() == x);
    REQUIRE(be->colDuals() == d);
    REQUIRE(be->rowValues() == r);
    REQUIRE(be->rowDuals() == y);
    REQUIRE(be->objectiveValue() == objective);
    LpBasis now;
    be->getBasis(now);
    REQUIRE(now.col_status == basis.col_status);
    REQUIRE(now.row_status == basis.row_status);
    LpSolveResult current;
    REQUIRE(be->currentSolveState(current) == LpReturn::kOk);
    REQUIRE(current.status == state.status);
    REQUIRE(current.objective == state.objective);
  };

  // The restore of the primal tolerance.
  LpSettings restore;
  restore.primal_feasibility_tolerance = 1e-7;
  REQUIRE(be->configure(restore) == LpReturn::kOk);
  requireSameAnswer();
  // The other settings.
  LpSettings other;
  other.dual_feasibility_tolerance = 1e-9;
  other.random_seed = 7;
  other.output = LpToggle::kOff;
  other.presolve = LpToggle::kOff;
  other.threads = LpThreads::kFixed;
  other.num_threads = 1;
  other.parallel = LpToggle::kOff;
  other.iteration_limit = 12345;
  for (LpMethod method : {LpMethod::kPrimalSimplex, LpMethod::kDualSimplex,
                          LpMethod::kBarrier}) {
    other.method = method;
    REQUIRE(be->configure(other) != LpReturn::kError);
    requireSameAnswer();
  }

  // An LP without columns: its status is decided by the row bounds at the
  // tolerance of the solve, not at the one in force when the state is read.
  std::unique_ptr<BeersTestLp> empty = makeTestLp(true);
  LpModel model;
  model.num_col = 0;
  model.num_row = 1;
  model.row_lower = {1e-8};
  model.row_upper = {2.0};
  model.a_start = {0};
  REQUIRE(empty->loadModel(model) == LpReturn::kOk);
  REQUIRE(empty->configure(tight) == LpReturn::kOk);
  empty->solve(LpSolveRequest(), result);
  REQUIRE(result.status == LpStatus::kInfeasible);
  REQUIRE(empty->configure(restore) == LpReturn::kOk);
  LpSolveResult empty_state;
  empty->currentSolveState(empty_state);
  REQUIRE(empty_state.status == LpStatus::kInfeasible);
}

TEST_CASE("LpIfaceRequestFailureHygiene", "[lp_iface]") {
  BeersTestLp be;
  REQUIRE(be.loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
  // A successful solve that arms the callback with a flag and a work stop.
  std::atomic<bool> flag(false);
  LpSolveRequest armed;
  armed.interrupt = &flag;
  armed.work_limit = 1e12;
  LpSolveResult result;
  REQUIRE(be.solve(armed, result) == LpReturn::kOk);
  REQUIRE(result.status == LpStatus::kOptimal);
  REQUIRE(result.simplex_iterations > 0);
  REQUIRE(be.basisValid());

  // An option that cannot be applied (threads = -5) fails the next request
  // after other overrides went in: they are restored, the kCold clear does
  // not happen, and nothing was solved.
  const BeersOptions before = be.highs().getOptions();
  LpSettings bad;
  bad.threads = LpThreads::kFixed;
  bad.num_threads = -5;
  REQUIRE(be.configure(bad) == LpReturn::kOk);  // applied at solve time
  LpSolveRequest request;
  request.start = LpStart::kCold;
  request.time_limit = 10.0;
  request.presolve = LpToggle::kOff;
  request.iteration_limit = 5;
  request.interrupt = &flag;
  const double effort_before = be.effort();
  REQUIRE(be.solve(request, result) == LpReturn::kError);
  REQUIRE(result.native_status == -1);
  REQUIRE(be.basisValid());
  REQUIRE(be.effort() == effort_before);
  const BeersOptions& after = be.highs().getOptions();
  REQUIRE(after.time_limit == before.time_limit);
  REQUIRE(after.presolve == before.presolve);
  REQUIRE(after.simplex_iteration_limit == before.simplex_iteration_limit);

  // Neither solve left the callback armed: with the flag now set, a cold
  // raw run through the adapter pivots and finishes Optimal (an armed
  // callback would interrupt it at its first check).
  flag.store(true);
  REQUIRE(be.highs().setOptionValue("threads", HighsInt{0}) ==
          HighsStatus::kOk);
  REQUIRE(be.highs().clearSolver() == HighsStatus::kOk);
  REQUIRE(be.highs().run() == HighsStatus::kOk);
  REQUIRE(be.highs().getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(be.highs().getInfo().simplex_iteration_count > 0);
  // Control: the same flag through the interface does interrupt.
  REQUIRE(be.configure(LpSettings()) == LpReturn::kOk);
  LpSolveRequest cold = armed;
  cold.start = LpStart::kCold;
  be.solve(cold, result);
  REQUIRE(result.status == LpStatus::kInterrupted);
}

TEST_CASE("LpIfaceLimits", "[lp_iface]") {
  // Iteration limit.
  {
    BeersTestLp be;
    REQUIRE(be.loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
    LpSolveRequest request;
    request.iteration_limit = 1;
    request.presolve = LpToggle::kOff;
    LpSolveResult result;
    be.solve(request, result);
    REQUIRE(result.status == LpStatus::kIterationLimit);
    REQUIRE(result.native_status ==
            static_cast<HighsInt>(HighsModelStatus::kIterationLimit));
  }
  // Cutoff below the optimum, cold.  The cutoff is advisory: the HiGHS simplex
  // simplex applies it in dual simplex phase 2 of the LP it solves, and the
  // solver object clears it while solving a presolved LP (Highs.cpp, "Don't
  // try dual cut-off when solving the presolved LP"), so with presolve on the
  // HiGHS simplex runs to Optimal; the engine (bilevel_simplex_solver = beers-lp)
  // may apply it in the clean-up solve of the original LP after postsolve and
  // answer Cutoff, which is as correct.
  {
    double optimum = 0;
    {
      BeersTestLp be;
      REQUIRE(be.loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
      LpSolveResult result;
      be.solve(LpSolveRequest(), result);
      REQUIRE(result.status == LpStatus::kOptimal);
      optimum = result.objective;
    }
    const LpToggle presolves[] = {LpToggle::kOff, LpToggle::kOn};
    for (LpToggle presolve : presolves) {
      BeersTestLp be;
      REQUIRE(be.loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
      LpSolveRequest request;
      request.presolve = presolve;
      request.objective_cutoff = optimum - 0.5 * std::fabs(optimum);
      LpSolveResult result;
      be.solve(request, result);
      const bool builtin =
          be.highs().getOptions().bilevel_simplex_solver == "highs";
      if (presolve == LpToggle::kOff || builtin) {
        REQUIRE(result.status == (presolve == LpToggle::kOff
                                      ? LpStatus::kObjectiveCutoff
                                      : LpStatus::kOptimal));
      } else {
        REQUIRE((result.status == LpStatus::kOptimal ||
                 result.status == LpStatus::kObjectiveCutoff));
        if (result.status == LpStatus::kOptimal)
          REQUIRE(std::fabs(result.objective - optimum) <=
                  1e-9 * (1 + std::fabs(optimum)));
      }
      REQUIRE(be.highs().getOptions().objective_bound == kHighsInf);
    }
  }
  // A finite cutoff on a maximisation model is refused before any work.
  {
    BeersTestLp be;
    REQUIRE(be.loadModel(toModel(ifaceTinyLp())) == LpReturn::kOk);
    REQUIRE(be.changeObjectiveSense(LpSense::kMaximize) == LpReturn::kOk);
    const double effort_before = be.effort();
    LpSolveRequest request;
    request.objective_cutoff = 5.0;
    LpSolveResult result;
    REQUIRE(be.solve(request, result) == LpReturn::kError);
    REQUIRE(result.status == LpStatus::kError);
    REQUIRE(result.native_status == -1);
    REQUIRE(be.effort() == effort_before);
    REQUIRE(result.work == 0.0);
    REQUIRE(be.highs().getModelStatus() == HighsModelStatus::kNotset);
  }
}

TEST_CASE("LpIfaceWorkClamp", "[lp_iface]") {
  const HighsLp lp = ifaceAdlittle();
  // Full solve's ticks, to pick a limit that stops mid-solve.
  double full_ticks = 0;
  {
    RawHighs h;
    REQUIRE(h.passModel(lp) == HighsStatus::kOk);
    REQUIRE(h.run() == HighsStatus::kOk);
    full_ticks = h.cumulativeSyntheticTick();
  }
  REQUIRE(full_ticks > 0);
  const double limit = 0.1 * full_ticks;

  const BeersTestEntry entries[] = {BeersTestEntry::kRun,
                                  BeersTestEntry::kOptimizeLp};
  for (BeersTestEntry entry : entries) {
    for (int use_deadline = 0; use_deadline < 2; use_deadline++) {
      INFO("entry " << static_cast<int>(entry) << " deadline "
                    << use_deadline);
      // Raw Highs with today's clamp lambda.
      RawHighs raw(entry);
      REQUIRE(raw.passModel(lp) == HighsStatus::kOk);
      const double stop = raw.cumulativeSyntheticTick() + limit;
      Highs* rp = &raw;
      raw.setCallback(
          [rp, stop](int, const std::string&, const HighsCallbackOutput*,
                     HighsCallbackInput* data_in, void*) {
            if (rp->cumulativeSyntheticTick() > stop)
              data_in->user_interrupt = true;
          },
          nullptr);
      raw.startCallback(kCallbackSimplexInterrupt);
      const HighsStatus raw_call = solveRaw(raw, entry);
      REQUIRE(raw.getModelStatus() == HighsModelStatus::kInterrupt);

      std::unique_ptr<BeersTestLp> be = makeEntryLp(entry);
      REQUIRE(be->loadModel(toModel(lp)) == LpReturn::kOk);
      LpSolveRequest request;
      if (use_deadline)
        request.work_deadline = be->effort() + limit;
      else
        request.work_limit = limit;
      LpSolveResult result;
      const LpReturn be_call = be->solve(request, result);
      requireSameSolve(raw, raw_call, *be, be_call, result, true);
      REQUIRE(result.work == be->effort());
      REQUIRE(result.simplex_iterations > 0);

      // The clamp is disarmed: the next solve without a limit completes,
      // warm, as the raw instance does once its callback is stopped.
      raw.stopCallback(kCallbackSimplexInterrupt);
      const HighsStatus raw_call2 = solveRaw(raw, entry);
      const LpReturn be_call2 = be->solve(LpSolveRequest(), result);
      requireSameSolve(raw, raw_call2, *be, be_call2, result);
      REQUIRE(result.status == LpStatus::kOptimal);
    }
  }
}

TEST_CASE("LpIfaceTimeLimit", "[lp_iface]") {
  // A zero wall limit stops the solve with kTimeLimit, and the configured
  // limit is restored.
  BeersTestLp be;
  REQUIRE(be.loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
  const double configured = be.highs().getOptions().time_limit;
  LpSolveRequest request;
  request.time_limit = 0.0;
  request.presolve = LpToggle::kOff;
  LpSolveResult result;
  be.solve(request, result);
  REQUIRE(result.status == LpStatus::kTimeLimit);
  REQUIRE(be.highs().getOptions().time_limit == configured);
  be.solve(LpSolveRequest(), result);
  REQUIRE(result.status == LpStatus::kOptimal);
  // A negative limit also stops at once; the solver never sees a negative
  // absolute limit (a chained callback reads it during the solve).
  double seen = -1.0;
  be.setCallbackChain(
      [&](int, const std::string&, const HighsCallbackOutput*,
          HighsCallbackInput*, void*) {
        seen = be.highs().getOptions().time_limit;
      },
      nullptr);
  request.time_limit = -5.0;
  request.start = LpStart::kCold;
  be.solve(request, result);
  REQUIRE(result.status == LpStatus::kTimeLimit);
  if (seen != -1.0) REQUIRE(seen >= 0.0);
  REQUIRE(be.highs().getOptions().time_limit == configured);
}

TEST_CASE("LpIfaceInterrupt", "[lp_iface]") {
  const HighsLp lp = ifaceAdlittle();
  // A preset flag, even together with an exhausted work limit.
  for (int with_work = 0; with_work < 2; with_work++) {
    BeersTestLp be;
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    std::atomic<bool> flag(true);
    LpSolveRequest request;
    request.interrupt = &flag;
    if (with_work) request.work_limit = 0.0;
    LpSolveResult result;
    be.solve(request, result);
    REQUIRE(result.status == LpStatus::kInterrupted);
    REQUIRE(result.native_status ==
            static_cast<HighsInt>(HighsModelStatus::kInterrupt));
  }
  // A chained callback is invoked; it does not interrupt here.
  {
    BeersTestLp be;
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    int calls = 0;
    be.setCallbackChain(
        [&calls](int callback_type, const std::string&,
                 const HighsCallbackOutput*, HighsCallbackInput*, void*) {
          if (callback_type == kCallbackSimplexInterrupt) calls++;
        },
        nullptr);
    LpSolveResult result;
    be.solve(LpSolveRequest(), result);
    REQUIRE(result.status == LpStatus::kOptimal);
    REQUIRE(calls > 0);
  }
  // A chained callback's interrupt is kInterrupted, not kWorkLimit.
  {
    BeersTestLp be;
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    int calls = 0;
    be.setCallbackChain(
        [&calls](int, const std::string&, const HighsCallbackOutput*,
                 HighsCallbackInput* data_in, void*) {
          if (++calls >= 3) data_in->user_interrupt = true;
        },
        nullptr);
    LpSolveRequest request;
    request.work_limit = 1e12;  // armed but never fires
    LpSolveResult result;
    be.solve(request, result);
    REQUIRE(calls >= 3);
    REQUIRE(result.status == LpStatus::kInterrupted);
  }
}

TEST_CASE("LpIfaceChainAndFlagPatterns", "[lp_iface]") {
  const HighsLp lp = ifaceAdlittle();
  // The chain also sees the IPM interrupt point, and its interrupt stops a
  // barrier solve.
  {
    BeersTestLp be;
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    int ipm_calls = 0;
    be.setCallbackChain(
        [&ipm_calls](int callback_type, const std::string&,
                     const HighsCallbackOutput*, HighsCallbackInput* data_in,
                     void*) {
          if (callback_type == kCallbackIpmInterrupt &&
              ++ipm_calls >= 2)
            data_in->user_interrupt = true;
        },
        nullptr);
    LpSolveRequest request;
    request.method = LpMethod::kBarrier;
    LpSolveResult result;
    be.solve(request, result);
    REQUIRE(ipm_calls >= 2);
    REQUIRE(result.status == LpStatus::kInterrupted);
  }
  // Today's raw flag pattern (padm_reformulation: one simplex-interrupt
  // callback testing a tick stop and a flag) is reproduced bitwise.
  {
    std::atomic<bool> flag(false);
    double full_ticks = 0;
    {
      RawHighs h;
      REQUIRE(h.passModel(lp) == HighsStatus::kOk);
      h.run();
      full_ticks = h.cumulativeSyntheticTick();
    }
    const double clamp = 0.3 * full_ticks;
    RawHighs raw;
    REQUIRE(raw.passModel(lp) == HighsStatus::kOk);
    const double stop_tick = raw.cumulativeSyntheticTick() + clamp;
    Highs* mp = &raw;
    const std::atomic<bool>* fp = &flag;
    raw.setCallback(
        [mp, stop_tick, fp](int, const std::string&,
                            const HighsCallbackOutput*,
                            HighsCallbackInput* data_in, void*) {
          if (mp->cumulativeSyntheticTick() > stop_tick ||
              (fp && fp->load(std::memory_order_relaxed)))
            data_in->user_interrupt = true;
        },
        nullptr);
    raw.startCallback(kCallbackSimplexInterrupt);
    const HighsStatus raw_call = raw.run();

    BeersTestLp be;
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    LpSolveRequest request;
    request.work_limit = clamp;
    request.interrupt = &flag;
    LpSolveResult result;
    const LpReturn be_call = be.solve(request, result);
    requireSameSolve(raw, raw_call, be, be_call, result, true);
  }
}

TEST_CASE("LpIfaceEffort", "[lp_iface]") {
  BeersTestLp be;
  REQUIRE(be.effort() == 0.0);
  REQUIRE(be.loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
  double previous = be.effort();
  LpSolveResult result;
  be.solve(LpSolveRequest(), result);
  // Simplex only: the methods that did not run report 0, not -1.
  REQUIRE(result.simplex_iterations > 0);
  REQUIRE(result.ipm_iterations == 0);
  REQUIRE(result.crossover_iterations == 0);
  REQUIRE(be.effort() > previous);
  REQUIRE(result.work == be.effort() - previous);
  previous = be.effort();
  REQUIRE(be.clearSolverState() == LpReturn::kOk);
  REQUIRE(be.effort() == previous);
  REQUIRE(be.loadModel(toModel(ifaceAvgasLp())) == LpReturn::kOk);
  REQUIRE(be.effort() == previous);
  be.solve(LpSolveRequest(), result);
  REQUIRE(be.effort() >= previous);
  REQUIRE(result.work == be.effort() - previous);
  REQUIRE(be.lastResult().work == result.work);
  REQUIRE(be.effort() == be.highs().cumulativeSyntheticTick());
}

TEST_CASE("LpIfaceFarkas", "[lp_iface]") {
  // x + y >= 3 and x + y <= 1 over [0, 10]^2, solved cold.
  const HighsLp lp = ifaceInfeasibleLp();
  const LpToggle presolves[] = {LpToggle::kOff, LpToggle::kOn};
  for (LpToggle presolve : presolves) {
    INFO("presolve " << static_cast<int>(presolve));
    const bool on = presolve == LpToggle::kOn;
    RawHighs raw;
    REQUIRE(raw.setOptionValue("presolve", on ? kHighsOnString
                                              : kHighsOffString) ==
            HighsStatus::kOk);
    REQUIRE(raw.passModel(lp) == HighsStatus::kOk);
    raw.run();
    REQUIRE(raw.getModelStatus() == HighsModelStatus::kInfeasible);
    bool raw_has = false;
    HVector raw_ray;
    raw_ray.setup(lp.num_row_);
    REQUIRE(raw.getDualRaySparse(raw_has, raw_ray) == HighsStatus::kOk);

    BeersTestLp be;
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    LpSolveRequest request;
    request.presolve = presolve;
    LpSolveResult result;
    be.solve(request, result);
    REQUIRE(result.status == LpStatus::kInfeasible);
    bool has_ray = !raw_has;
    LpSparseVector w;
    REQUIRE(be.getFarkasRay(has_ray, w) == LpReturn::kOk);
    REQUIRE(has_ray == raw_has);
    REQUIRE(w.dim == lp.num_row_);
    if (on) {
      // Presolve proves infeasibility without a simplex solve: no ray,
      // which the contract allows after kInfeasible.
      REQUIRE(result.simplex_iterations == 0);
      REQUIRE(!has_ray);
      REQUIRE(w.count == 0);
      continue;
    }
    REQUIRE(has_ray);
    REQUIRE(w.count == raw_ray.count);
    for (HighsInt k = 0; k < w.count; k++) {
      REQUIRE(w.index[k] == raw_ray.index[k]);
      REQUIRE(w.array[w.index[k]] == -raw_ray.array[raw_ray.index[k]]);
    }
    // (w^T A) x <= sum_i w_i (w_i > 0 ? upper_i : lower_i) has no solution
    // in the column box.
    double rhs = 0.0;
    for (LpIndex k = 0; k < w.count; k++) {
      const LpIndex i = w.index[k];
      const double wi = w.array[i];
      if (wi == 0.0) continue;
      const double side = wi > 0 ? lp.row_upper_[i] : lp.row_lower_[i];
      REQUIRE(std::fabs(side) < kHighsInf);
      rhs += wi * side;
    }
    std::vector<double> agg(lp.num_col_, 0.0);
    for (HighsInt j = 0; j < lp.num_col_; j++)
      for (HighsInt el = lp.a_matrix_.start_[j];
           el < lp.a_matrix_.start_[j + 1]; el++)
        agg[j] += w.array[lp.a_matrix_.index_[el]] * lp.a_matrix_.value_[el];
    double min_lhs = 0.0;
    for (HighsInt j = 0; j < lp.num_col_; j++)
      min_lhs +=
          std::min(agg[j] * lp.col_lower_[j], agg[j] * lp.col_upper_[j]);
    REQUIRE(min_lhs > rhs + 1e-9);
  }
}

TEST_CASE("LpIfaceTableau", "[lp_iface]") {
  {
  std::unique_ptr<BeersTestLp> be =
      makeEntryLp(BeersTestEntry::kOptimizeLp);
  REQUIRE(be->loadModel(toModel(ifaceAvgasLp())) == LpReturn::kOk);
  LpSolveResult result;
  be->solve(LpSolveRequest(), result);
  REQUIRE(result.status == LpStatus::kOptimal);
  REQUIRE(be->hasFactorization());
  Highs& h = be->highs();
  const LpIndex num_col = be->numCols();
  const LpIndex num_row = be->numRows();
  const LpIndex* header = be->basicHeader();
  REQUIRE(header != nullptr);
  std::vector<HighsInt> raw_header(num_row);
  REQUIRE(h.getBasicVariables(raw_header.data()) == HighsStatus::kOk);
  for (HighsInt p = 0; p < num_row; p++) {
    const HighsInt translated =
        raw_header[p] >= 0 ? raw_header[p] : num_col + (-raw_header[p] - 1);
    REQUIRE(header[p] == translated);
  }
  // Re-read the header: getBasicVariables does not move it.
  header = be->basicHeader();
  LpSparseVector column, row, row_binv, binv;
  HVector raw_binv;
  raw_binv.setup(num_row);
  std::vector<double> raw_row(num_col);
  std::vector<HighsInt> raw_row_index(num_col);
  HighsInt num_structural = 0;
  for (HighsInt p = 0; p < num_row; p++) {
    const LpIndex var = header[p];
    if (var < num_col) {
      num_structural++;
      REQUIRE(be->tableauColumn(var, column) == LpReturn::kOk);
      REQUIRE(column.dim == num_row);
      for (HighsInt i = 0; i < num_row; i++)
        REQUIRE(std::fabs(column.array[i] - (i == p ? 1.0 : 0.0)) < 1e-9);
      // Bitwise the raw indexed getReducedColumn, in its order.
      std::vector<double> raw_column(num_row);
      std::vector<HighsInt> raw_column_index(num_row);
      HighsInt raw_column_nz = -1;
      REQUIRE(h.getReducedColumn(var, raw_column.data(), &raw_column_nz,
                                 raw_column_index.data()) == HighsStatus::kOk);
      REQUIRE(column.count == raw_column_nz);
      for (HighsInt k = 0; k < raw_column_nz; k++)
        REQUIRE(column.index[k] == raw_column_index[k]);
      REQUIRE(column.array == raw_column);
    }
    // basisInverseRow equals the raw sparse B^{-1} row, in order.
    REQUIRE(be->basisInverseRow(p, binv) == LpReturn::kOk);
    REQUIRE(h.getBasisInverseRowSparse(p, raw_binv) == HighsStatus::kOk);
    REQUIRE(binv.count == raw_binv.count);
    for (HighsInt k = 0; k < binv.count; k++) {
      REQUIRE(binv.index[k] == raw_binv.index[k]);
      REQUIRE(binv.array[binv.index[k]] == raw_binv.array[raw_binv.index[k]]);
    }
    // tableauRow is bitwise raw getReducedRow, with and without B^{-1} row.
    for (int pass = 0; pass < 2; pass++) {
      HighsInt raw_nz = 0;
      LpSparseVector& out = pass == 0 ? row : row_binv;
      REQUIRE(be->tableauRow(p, out, pass == 0 ? nullptr : &binv) ==
              LpReturn::kOk);
      REQUIRE(h.getReducedRow(p, raw_row.data(), &raw_nz, raw_row_index.data(),
                              pass == 0 ? nullptr : binv.array.data()) ==
              HighsStatus::kOk);
      REQUIRE(out.count == raw_nz);
      for (HighsInt k = 0; k < raw_nz; k++)
        REQUIRE(out.index[k] == raw_row_index[k]);
      REQUIRE(out.array == raw_row);
    }
  }
  REQUIRE(num_structural > 0);
  // Dual simplex leaves DSE weights, one per basis position.
  const double* weights = be->dualEdgeWeights();
  REQUIRE(weights != nullptr);
  for (LpIndex p = 0; p < num_row; p++) REQUIRE(weights[p] > 0.0);

  // A B^{-1} row of the wrong dimension is refused, output cleared.
  {
    LpSparseVector short_binv;
    short_binv.setup(num_row - 1);
    REQUIRE(row.count > 0);
    REQUIRE(be->tableauRow(0, row, &short_binv) == LpReturn::kError);
    REQUIRE(row.count == 0);
    for (double x : row.array) REQUIRE(x == 0.0);
    REQUIRE(be->tableauRow(0, row) == LpReturn::kOk);  // refill for below
  }

  // Without a factorization every query fails and leaves its output empty
  // (row, binv and column still hold the last position's nonzeros).
  REQUIRE(row.count > 0);
  std::unique_ptr<BeersTestLp> unsolved =
      makeEntryLp(BeersTestEntry::kOptimizeLp);
  REQUIRE(unsolved->loadModel(toModel(ifaceAvgasLp())) == LpReturn::kOk);
  REQUIRE(!unsolved->hasFactorization());
  REQUIRE(unsolved->basicHeader() == nullptr);
  LpSparseVector* outputs[] = {&row, &binv, &column};
  REQUIRE(unsolved->tableauRow(0, row) == LpReturn::kError);
  REQUIRE(unsolved->basisInverseRow(0, binv) == LpReturn::kError);
  REQUIRE(unsolved->tableauColumn(0, column) == LpReturn::kError);
  for (LpSparseVector* v : outputs) {
    REQUIRE(v->count == 0);
    for (double x : v->array) REQUIRE(x == 0.0);
  }
  }
}

TEST_CASE("LpIfaceBasisRoundTrip", "[lp_iface]") {
  std::unique_ptr<BeersTestLp> be = makeEntryLp(BeersTestEntry::kOptimizeLp);
  REQUIRE(be->loadModel(toModel(ifaceAvgasLp())) == LpReturn::kOk);
  LpSolveResult result;
  be->solve(LpSolveRequest(), result);
  REQUIRE(result.status == LpStatus::kOptimal);
  const double optimum = result.objective;

  LpBasis first, second;
  be->getBasis(first);
  REQUIRE(first.valid);
  REQUIRE(first.exact);
  // The untuned HighsBasis carries no payload.
  REQUIRE(first.payload_source == BeersLpSource::kNone);
  REQUIRE(be->setBasis(first) == LpReturn::kOk);
  be->getBasis(second);
  REQUIRE(second.valid == first.valid);
  REQUIRE(second.exact == first.exact);
  REQUIRE(second.col_status == first.col_status);
  REQUIRE(second.row_status == first.row_status);
  REQUIRE(second.payload_tags[0] == first.payload_tags[0]);
  REQUIRE(second.payload_tags[1] == first.payload_tags[1]);
  // Another LP's payload is ignored.
  {
    LpBasis foreign = first;
    foreign.payload_source = BeersLpSource::kBeersLp;
    HighsBasis hb;
    lp_iface_conversions::basisToObject(foreign, hb);
    REQUIRE(hb.col_status.size() == foreign.col_status.size());
  }
  be->solve(LpSolveRequest(), result);
  REQUIRE(result.status == LpStatus::kOptimal);
  REQUIRE(result.simplex_iterations == 0);
  REQUIRE(result.objective == optimum);

  // An incomplete basis with exact = false is repaired like an alien basis.
  const HighsLp lp = ifaceAvgasLp();
  LpBasis partial;
  partial.valid = true;
  partial.exact = false;
  partial.col_status.assign(lp.num_col_, LpBasisStatus::kLower);
  partial.row_status.assign(lp.num_row_, LpBasisStatus::kBasic);
  partial.row_status[0] = LpBasisStatus::kLower;  // one basic short
  partial.col_status[0] = LpBasisStatus::kBasic;
  partial.col_status[1] = LpBasisStatus::kBasic;  // ...and two columns extra
  HighsBasis alien;
  lp_iface_conversions::basisToObject(partial, alien);
  REQUIRE(alien.alien);

  RawHighs raw(BeersTestEntry::kOptimizeLp);
  REQUIRE(raw.passModel(lp) == HighsStatus::kOk);
  std::unique_ptr<BeersTestLp> fresh =
      makeEntryLp(BeersTestEntry::kOptimizeLp);
  REQUIRE(fresh->loadModel(toModel(lp)) == LpReturn::kOk);
  const HighsStatus raw_set = raw.setBasis(alien);
  REQUIRE(fresh->setBasis(partial) == R(raw_set));
  REQUIRE(raw_set == HighsStatus::kOk);
  LpBasis repaired;
  fresh->getBasis(repaired);
  REQUIRE(repaired.exact);
  for (HighsInt j = 0; j < lp.num_col_; j++)
    REQUIRE(static_cast<int>(repaired.col_status[j]) ==
            static_cast<int>(raw.getBasis().col_status[j]));
  for (HighsInt i = 0; i < lp.num_row_; i++)
    REQUIRE(static_cast<int>(repaired.row_status[i]) ==
            static_cast<int>(raw.getBasis().row_status[i]));
  const HighsStatus raw_call = raw.optimizeLp();
  const LpReturn be_call = fresh->solve(LpSolveRequest(), result);
  requireSameSolve(raw, raw_call, *fresh, be_call, result);
  REQUIRE(result.status == LpStatus::kOptimal);
}

TEST_CASE("LpIfaceIterate", "[lp_iface]") {
  const HighsLp lp = ifaceAvgasLp();
  // Native snapshot: bitwise against raw putIterate / getIterate.
  {
    RawHighs raw(BeersTestEntry::kOptimizeLp);
    REQUIRE(raw.passModel(lp) == HighsStatus::kOk);
    std::unique_ptr<BeersTestLp> be =
        makeEntryLp(BeersTestEntry::kOptimizeLp);
    REQUIRE(be->loadModel(toModel(lp)) == LpReturn::kOk);
    LpSolveResult result;
    HighsStatus raw_call = raw.optimizeLp();
    LpReturn be_call = be->solve(LpSolveRequest(), result);
    requireSameSolve(raw, raw_call, *be, be_call, result);

    REQUIRE(R(raw.putIterate()) == be->saveIterate());
    const LpIndex col = basicColumnAboveLower(*be);
    REQUIRE(col >= 0);
    const HighsInt raw_col = col;
    const double lower = lp.col_lower_[col];
    const double upper = 0.5 * (lower + be->colValues()[col]);
    REQUIRE(R(raw.changeColsBounds(1, &raw_col, &lower, &upper)) ==
            be->changeColBounds(1, &col, &lower, &upper));
    raw_call = raw.optimizeLp();
    be_call = be->solve(LpSolveRequest(), result);
    requireSameSolve(raw, raw_call, *be, be_call, result);
    REQUIRE(result.simplex_iterations > 0);

    REQUIRE(R(raw.getIterate()) == be->restoreIterate());
    raw_call = raw.optimizeLp();
    be_call = be->solve(LpSolveRequest(), result);
    requireSameSolve(raw, raw_call, *be, be_call, result);
  }
}

TEST_CASE("LpIfaceClone", "[lp_iface]") {
  const BeersTestEntry entries[] = {BeersTestEntry::kRun,
                                  BeersTestEntry::kOptimizeLp};
  for (BeersTestEntry entry : entries) {
    std::unique_ptr<BeersTestLp> be = makeEntryLp(entry);
    LpSettings settings;
    settings.random_seed = 7;
    REQUIRE(be->configure(settings) == LpReturn::kOk);
    REQUIRE(be->loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
    LpSolveResult result;
    be->solve(LpSolveRequest(), result);
    REQUIRE(result.status == LpStatus::kOptimal);
    // Perturb so the clone has a nontrivial warm start.
    const LpIndex col = 0;
    const double lower = 0.0;
    const double upper = 0.5 * be->colValues()[0] + 1.0;
    REQUIRE(be->changeColBounds(1, &col, &lower, &upper) == LpReturn::kOk);

    // The raw copy recipe the adapter's clone() follows (the LP
    // relaxation's own copy recipe is BeersObjectLp::copyFrom, tested in
    // TestBeersObjectLp.cpp).
    const Highs& source = be->highs();
    RawHighs raw(entry);
    raw.setOptionValue("output_flag", false);
    raw.passOptions(source.getOptions());
    raw.passModel(source.getLp());
    raw.setBasis(source.getBasis());

    HighsProfiling copy_profiling;  // optimizeLp needs a target (see above)
    std::unique_ptr<BeersTestLp> copy = be->clone();
    if (entry == BeersTestEntry::kOptimizeLp)
      copy->highs().initializeSingleThreadedProfiling(&copy_profiling);
    REQUIRE(copy->effort() == 0.0);
    REQUIRE(copy->runEntry() == (entry == BeersTestEntry::kRun));
    REQUIRE(copy->highs().getOptions().random_seed == 7);
    const HighsStatus raw_call = solveRaw(raw, entry);
    const LpReturn copy_call = copy->solve(LpSolveRequest(), result);
    requireSameSolve(raw, raw_call, *copy, copy_call, result);
  }
}

TEST_CASE("LpIfaceThreads", "[lp_iface]") {
  LpSettings serial;
  serial.threads = LpThreads::kSerial;

  // A fresh thread, which belongs to no scheduler.
  {
    LpStatus status = LpStatus::kNotSolved;
    std::thread t([&]() {
      BeersTestLp be;
      be.configure(serial);
      be.loadModel(toModel(ifaceTinyLp()));
      LpSolveResult result;
      be.solve(LpSolveRequest(), result);
      status = result.status;
    });
    t.join();
    REQUIRE(status == LpStatus::kOptimal);
  }

  const int kThreads = 2;
  Highs outer;
  outer.resetGlobalScheduler(true);
  outer.setOptionValue("output_flag", false);
  outer.setOptionValue("threads", kThreads);
  REQUIRE(outer.passModel(ifaceTinyLp()) == HighsStatus::kOk);
  REQUIRE(outer.run() == HighsStatus::kOk);
  REQUIRE(highs::parallel::attached_num_threads() == kThreads);

  // Control: kInherit with a hard-coded threads=1 is refused at -j 2.
  {
    BeersTestLp be;
    be.highs().setOptionValue("threads", HighsInt{1});
    REQUIRE(be.loadModel(toModel(ifaceTinyLp())) == LpReturn::kOk);
    LpSolveResult result;
    REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kError);
    // kSerial on the same instance fixes it.
    REQUIRE(be.configure(serial) == LpReturn::kOk);
    REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
  }

  // kFixed: run() accepts only the calling thread's scheduler size.
  {
    LpSettings fixed;
    fixed.threads = LpThreads::kFixed;
    fixed.num_threads = kThreads;
    BeersTestLp be;
    REQUIRE(be.configure(fixed) == LpReturn::kOk);
    REQUIRE(be.loadModel(toModel(ifaceTinyLp())) == LpReturn::kOk);
    LpSolveResult result;
    REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    REQUIRE(be.highs().getOptions().threads == kThreads);
    REQUIRE(result.simplex_iterations >= 0);
    fixed.num_threads = 1;
    REQUIRE(be.configure(fixed) == LpReturn::kOk);
    REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kError);
    REQUIRE(be.highs().getOptions().threads == 1);
    // run() refused before solving; the previous solve's status and
    // iteration counts are not reported as this one's.
    REQUIRE(be.highs().getModelStatus() == HighsModelStatus::kOptimal);
    REQUIRE(result.status == LpStatus::kError);
    REQUIRE(result.native_status ==
            static_cast<int>(HighsModelStatus::kOptimal));
    REQUIRE(result.simplex_iterations == -1);
    REQUIRE(result.ipm_iterations == -1);
    REQUIRE(result.crossover_iterations == -1);
    REQUIRE(result.objective == kLpInf);
  }
  // kFixed on a fresh thread creates a scheduler of that size.
  {
    LpStatus status = LpStatus::kNotSolved;
    int attached = -1;
    std::thread t([&]() {
      LpSettings fixed;
      fixed.threads = LpThreads::kFixed;
      fixed.num_threads = 1;
      BeersTestLp be;
      be.configure(fixed);
      be.loadModel(toModel(ifaceTinyLp()));
      LpSolveResult result;
      be.solve(LpSolveRequest(), result);
      status = result.status;
      attached = highs::parallel::attached_num_threads();
      Highs::resetGlobalScheduler(true);
    });
    t.join();
    REQUIRE(status == LpStatus::kOptimal);
    REQUIRE(attached == 1);
  }

  // A worker of the -j 2 scheduler.
  {
    std::atomic<bool> ran(false);
    LpStatus status = LpStatus::kNotSolved;
    int attached = -1;
    highs::parallel::spawn([&]() {
      attached = highs::parallel::attached_num_threads();
      BeersTestLp be;
      be.highs().setOptionValue("threads", HighsInt{1});
      be.configure(serial);
      be.loadModel(toModel(ifaceTinyLp()));
      LpSolveResult result;
      be.solve(LpSolveRequest(), result);
      status = result.status;
      ran.store(true, std::memory_order_release);
    });
    const auto deadline =
        std::chrono::steady_clock::now() + std::chrono::seconds(10);
    while (!ran.load(std::memory_order_acquire) &&
           std::chrono::steady_clock::now() < deadline)
      std::this_thread::yield();
    highs::parallel::sync();
    REQUIRE(attached == kThreads);
    REQUIRE(status == LpStatus::kOptimal);
  }

  outer.resetGlobalScheduler(true);
}

TEST_CASE("LpIfaceRefusals", "[lp_iface]") {
  BeersTestLp be;
  REQUIRE(be.loadModel(toModel(ifaceTinyLp())) == LpReturn::kOk);
  // Integer column: refused by the HighsLp load and by the conversion,
  // model untouched.
  HighsLp mip = ifaceAvgasLp();
  mip.integrality_.assign(mip.num_col_, HighsVarType::kContinuous);
  mip.integrality_[1] = HighsVarType::kInteger;
  REQUIRE(be.loadHighsLp(mip) == LpReturn::kError);
  REQUIRE(be.loadHighsLp(HighsLp(mip)) == LpReturn::kError);
  LpModel converted;
  REQUIRE(BeersObjectLp::fromHighsLp(mip, converted) == LpReturn::kError);
  // An inconsistent LpModel: refused, model untouched.
  LpModel broken = toModel(ifaceAvgasLp());
  broken.a_index[0] = broken.num_row;  // row index out of range
  REQUIRE(!broken.consistent());
  REQUIRE(be.loadModel(broken) == LpReturn::kError);
  broken = toModel(ifaceAvgasLp());
  broken.col_cost.pop_back();
  REQUIRE(be.loadModel(std::move(broken)) == LpReturn::kError);
  requireSameModel(ifaceTinyLp(), be);
  // An all-continuous integrality_ is accepted.
  mip.integrality_[1] = HighsVarType::kContinuous;
  REQUIRE(be.loadHighsLp(mip) == LpReturn::kOk);
  REQUIRE(be.numCols() == avgas_num_col);

  // The tableau queries answer after a solve.
  LpSolveResult result;
  be.solve(LpSolveRequest(), result);
  REQUIRE(result.status == LpStatus::kOptimal);
  REQUIRE(be.hasFactorization());
  REQUIRE(be.basicHeader() != nullptr);
}

TEST_CASE("LpIfaceMethodLimits", "[lp_iface]") {
  const HighsLp lp = ifaceAdlittle();
  // What each method honours (BeersObjectLp.h documents the source).
  {
    BeersTestLp be;
    REQUIRE(be.honoursWorkLimit(LpMethod::kDualSimplex));
    REQUIRE(be.honoursWorkLimit(LpMethod::kPrimalSimplex));
    // Barrier counts (and stops within) the simplex clean-up after
    // crossover only: it honours the limit whenever crossover can run.
    REQUIRE(be.highs().getOptions().run_crossover == kHighsOnString);
    REQUIRE(be.honoursWorkLimit(LpMethod::kBarrier));
    REQUIRE(be.honoursWorkLimit(LpMethod::kBarrier, LpToggle::kOn));
    REQUIRE(!be.honoursWorkLimit(LpMethod::kBarrier, LpToggle::kOff));
    // Whether an honoured limit bounds the whole solve: simplex only.
    REQUIRE(be.honoursInterrupt(LpMethod::kDualSimplex));
    REQUIRE(be.honoursInterrupt(LpMethod::kBarrier));
    // kDefault follows the configured `solver`: "choose" is simplex.
    REQUIRE(be.highs().getOptions().solver == kHighsChooseString);
    REQUIRE(be.honoursWorkLimit(LpMethod::kDefault));
    LpSettings settings;
    settings.method = LpMethod::kBarrier;
    REQUIRE(be.configure(settings) == LpReturn::kOk);
    REQUIRE(be.honoursWorkLimit(LpMethod::kDefault));
    REQUIRE(be.highs().setOptionValue("run_crossover", kHighsOffString) ==
            HighsStatus::kOk);
    REQUIRE(!be.honoursWorkLimit(LpMethod::kDefault));
    REQUIRE(be.honoursWorkLimit(LpMethod::kDefault, LpToggle::kOn));
    REQUIRE(be.highs().setOptionValue("run_crossover", kHighsChooseString) ==
            HighsStatus::kOk);
    REQUIRE(be.honoursWorkLimit(LpMethod::kDefault));
    REQUIRE(be.honoursInterrupt(LpMethod::kDefault));
  }
  // Refusals: no work, no side effect.
  struct Case {
    LpMethod method;
    bool work;
    bool interrupt;
    LpToggle crossover;
  };
  const Case refused[] = {
      {LpMethod::kBarrier, true, false, LpToggle::kOff}};
  for (const Case& c : refused) {
    INFO("method " << static_cast<int>(c.method));
    BeersTestLp be;
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    std::atomic<bool> flag(false);
    LpSolveRequest request;
    request.method = c.method;
    request.crossover = c.crossover;
    if (c.work) request.work_limit = 1.0;
    if (c.interrupt) request.interrupt = &flag;
    LpSolveResult result;
    REQUIRE(be.solve(request, result) == LpReturn::kError);
    REQUIRE(result.status == LpStatus::kError);
    REQUIRE(result.native_status == -1);
    REQUIRE(result.simplex_iterations == -1);
    REQUIRE(result.ipm_iterations == -1);
    REQUIRE(result.crossover_iterations == -1);
    REQUIRE(be.effort() == 0.0);
    REQUIRE(be.highs().getModelStatus() == HighsModelStatus::kNotset);
    REQUIRE(be.highs().getOptions().solver == kHighsChooseString);
  }
  // kDefault resolved through the configuration is refused the same way.
  {
    BeersTestLp be;
    LpSettings settings;
    settings.method = LpMethod::kBarrier;
    REQUIRE(be.configure(settings) == LpReturn::kOk);
    REQUIRE(be.highs().setOptionValue("run_crossover", kHighsOffString) ==
            HighsStatus::kOk);
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    LpSolveRequest request;
    request.work_deadline = 1e9;
    LpSolveResult result;
    REQUIRE(be.solve(request, result) == LpReturn::kError);
    REQUIRE(be.highs().getModelStatus() == HighsModelStatus::kNotset);
  }
  // run_centring overrides even an explicit method.
  {
    BeersTestLp be;
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    REQUIRE(be.highs().setOptionValue("run_centring", true) ==
            HighsStatus::kOk);
    REQUIRE(!be.honoursWorkLimit(LpMethod::kDualSimplex));
    REQUIRE(be.honoursInterrupt(LpMethod::kDualSimplex));
    LpSolveRequest request;
    request.method = LpMethod::kDualSimplex;
    request.work_limit = 1.0;
    LpSolveResult result;
    REQUIRE(be.solve(request, result) == LpReturn::kError);
    REQUIRE(result.native_status == -1);
    REQUIRE(be.highs().getModelStatus() == HighsModelStatus::kNotset);
  }
  // Barrier honours a preset interrupt flag.
  {
    BeersTestLp be;
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    std::atomic<bool> flag(true);
    LpSolveRequest request;
    request.method = LpMethod::kBarrier;
    request.interrupt = &flag;
    LpSolveResult result;
    be.solve(request, result);
    REQUIRE(result.status == LpStatus::kInterrupted);
  }
  // Barrier with crossover under a work limit: not refused, and bitwise the
  // raw recipe -- IPX with a tick clamp callback that only the simplex
  // clean-up after crossover polls (the dual-vertex search's IPM dual start).
  // A clamp of one tick stops a clean-up that does any work:
  // adlittle needs none, gas11's takes hundreds of simplex iterations.
  int clamped = 0;
  for (int pass = 0; pass < 4; pass++) {
    const int presolve = pass % 2;
    HighsLp ipm_lp = lp;
    if (pass >= 2) {
      // gas11 reads with a warning (ifaceMpsLp requires kOk)
      Highs reader;
      reader.setOptionValue("output_flag", false);
      REQUIRE(reader.readModel(std::string(BEERS_CHECK_LP_DIR) +
                               "/gas11.mps") !=
              HighsStatus::kError);
      ipm_lp = reader.getLp();
      ipm_lp.integrality_.clear();
    }
    INFO("presolve " << presolve << " fixture " << (pass < 2 ? "adlittle" : "gas11"));
    RawHighs raw;
    raw.setOptionValue("solver", kIpmString);
    if (!presolve) raw.setOptionValue("presolve", kHighsOffString);
    double stop = 0;
    {
      Highs* rp = &raw;
      const double* sp = &stop;
      raw.setCallback(
          [rp, sp](int, const std::string&, const HighsCallbackOutput*,
                   HighsCallbackInput* data_in, void*) {
            data_in->user_interrupt = rp->cumulativeSyntheticTick() > *sp;
          },
          nullptr);
      raw.startCallback(kCallbackSimplexInterrupt);
    }
    REQUIRE(raw.passModel(ipm_lp) == HighsStatus::kOk);
    stop = raw.cumulativeSyntheticTick() + 1.0;
    const HighsStatus raw_call = raw.run();
    BeersTestLp be;
    REQUIRE(be.loadModel(toModel(ipm_lp)) == LpReturn::kOk);
    LpSolveRequest request;
    request.method = LpMethod::kBarrier;
    if (!presolve) request.presolve = LpToggle::kOff;
    request.work_limit = 1.0;
    LpSolveResult result;
    const LpReturn be_call = be.solve(request, result);
    REQUIRE(result.native_status != -1);  // not refused
    const bool stopped = raw.getModelStatus() == HighsModelStatus::kInterrupt;
    requireSameSolve(raw, raw_call, be, be_call, result, stopped);
    // (presolve may solve gas11 without the interior point)
    if (!presolve) REQUIRE(result.ipm_iterations > 0);
    if (stopped) clamped++;
  }
  REQUIRE(clamped > 0);  // the work limit did stop a clean-up
  // Barrier without crossover counts no work (the effort contract's "may
  // be 0").
  {
    BeersTestLp be;
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    LpSolveRequest request;
    request.method = LpMethod::kBarrier;
    request.crossover = LpToggle::kOff;
    LpSolveResult result;
    be.solve(request, result);
    REQUIRE(result.ipm_iterations > 0);
    REQUIRE(result.crossover_iterations == 0);  // did not run
    REQUIRE(result.work == 0.0);
  }
}

TEST_CASE("LpIfaceIpxWorkBooked", "[lp_iface]") {
  // IPX and crossover book their work (ipxWork) on a work account, beside
  // effort(), which stays the simplex clock; two runs book the same.
  const HighsLp lp = ifaceAdlittle();
  struct Booked {
    double account = 0.0;
    double ipx = 0.0;
    double effort = 0.0;
  };
  auto run = [&](LpToggle crossover) {
    Booked booked;
    BeersTestLp be;
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    be.setWorkAccount(&booked.account);
    const double effort0 = be.effort();
    LpSolveRequest request;
    request.method = LpMethod::kBarrier;
    request.presolve = LpToggle::kOff;
    request.crossover = crossover;
    LpSolveResult result;
    be.solve(request, result);
    REQUIRE(result.ipm_iterations > 0);
    if (crossover == LpToggle::kOn) REQUIRE(result.crossover_iterations > 0);
    booked.ipx = be.highs().cumulativeIpxWork();
    booked.effort = be.effort() - effort0;
    return booked;
  };
  const Booked ipm = run(LpToggle::kOff);
  REQUIRE(ipm.ipx > 0.0);
  REQUIRE(ipm.effort == 0.0);
  REQUIRE(ipm.account == Approx(ipm.ipx));
  const Booked both = run(LpToggle::kOn);
  REQUIRE(both.ipx > 0.0);
  REQUIRE(both.account == Approx(both.ipx + both.effort));
  const Booked again = run(LpToggle::kOn);
  REQUIRE(again.ipx == both.ipx);
  REQUIRE(again.account == both.account);
  // The two counters IPX keeps besides its iterations both count on a solve
  // with crossover, and the work prices them beyond the iteration term.
  ipx::Int num_col, num_row;
  double offset;
  std::vector<double> obj, col_lb, col_ub, ax, rhs;
  std::vector<ipx::Int> ap, ai;
  std::vector<char> constraint_type;
  fillInIpxData(lp, num_col, num_row, offset, obj, col_lb, col_ub, ap, ai,
                ax, rhs, constraint_type);
  ipx::LpSolver lps;
  // IPX asserts a callback on every interrupt check; solveLpIpx sets one.
  HighsCallback callback(nullptr);
  lps.SetCallback(&callback);
  ipx::Parameters parameters;
  parameters.display = 0;
  parameters.run_crossover = 1;
  // IPX's default -1 stops at once on its own clock; solveLpIpx passes the
  // solver object's time limit
  parameters.time_limit = kHighsInf;
  lps.SetParameters(parameters);
  REQUIRE(lps.LoadModel(num_col, offset, obj.data(), col_lb.data(),
                        col_ub.data(), num_row, ap.data(), ai.data(),
                        ax.data(), rhs.data(), constraint_type.data()) == 0);
  lps.Solve();
  const ipx::Info info = lps.GetInfo();
  INFO("status_ipm " << info.status_ipm << " status_crossover "
       << info.status_crossover);
  REQUIRE(info.updates_crossover > 0);
  REQUIRE(info.work_tableau_row > 0.0);
  REQUIRE(info.work_lu > 0.0);
  const double size = double(info.num_entries_solver) +
                      double(info.num_rows_solver) +
                      double(info.num_cols_solver);
  REQUIRE(ipxWork(info) ==
          Approx(kIpxTicksPerKktEntry * double(info.kktiter1 + info.kktiter2) *
                     size +
                 kIpxTicksPerTableauRowEntry * info.work_tableau_row +
                 kIpxTicksPerLuOperation * info.work_lu));
}

TEST_CASE("LpIfaceInfiniteBound", "[lp_iface]") {
  // |v| >= kLpInfiniteBound is infinite on input; reported as +-kLpInf.
  BeersTestLp be;
  REQUIRE(be.highs().getOptions().infinite_bound == kLpInfiniteBound);
  LpModel model = toModel(ifaceTinyLp());
  model.col_upper = {kLpInfiniteBound, 5e20};
  model.col_lower = {-kLpInfiniteBound, 0.0};
  model.row_upper = {2e30};
  REQUIRE(be.loadModel(model) == LpReturn::kOk);
  const HighsLp& held = be.highs().getLp();
  REQUIRE(held.col_lower_[0] == -kLpInf);
  REQUIRE(held.col_lower_[1] == 0.0);
  REQUIRE(held.col_upper_[0] == kLpInf);
  REQUIRE(held.col_upper_[1] == kLpInf);
  REQUIRE(held.row_upper_[0] == kLpInf);
  // Just below the threshold is finite.
  const LpIndex col = 1;
  const double lo = 0.0, up = 0.99e20;
  REQUIRE(be.changeColBounds(1, &col, &lo, &up) == LpReturn::kOk);
  REQUIRE(be.highs().getLp().col_upper_[1] == up);
  // Edits apply the same threshold.
  const double huge = 1e21;
  REQUIRE(be.changeColBounds(1, &col, &lo, &huge) == LpReturn::kOk);
  REQUIRE(be.highs().getLp().col_upper_[1] == kLpInf);
}

TEST_CASE("LpIfaceInfiniteBoundOption", "[lp_iface]") {
  // Options that change infinite_bound are corrected back to
  // kLpInfiniteBound, with a warning, at construction and on a later pass.
  BeersOptions options;
  options.infinite_bound = 1e15;
  options.output_flag = false;
  {
    BeersTestLp be;
    REQUIRE(be.highs().getOptions().infinite_bound == kLpInfiniteBound);
    REQUIRE(be.passOptions(options) == HighsStatus::kWarning);
    REQUIRE(be.highs().getOptions().infinite_bound == kLpInfiniteBound);
    options.infinite_bound = kLpInfiniteBound;
    REQUIRE(be.passOptions(options) == HighsStatus::kOk);
  }
}

