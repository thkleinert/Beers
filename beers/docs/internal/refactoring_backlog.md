# Structural backlog

Open structural work on the code base, for whoever picks it up. Each item
names the place, what is wrong, the intended change and what it can collide
with. Every item is meant to be behaviour-preserving unless it says
otherwise; the acceptance test for solver changes is identical search trees
on the 434-instance campaign in `lp-lp`, `mip-lp` and the literature preset.

The items come from read-only reviews of `develop`; line counts and call-site
counts are approximate. Re-verify an item in the code before starting it.

Read `AGENTS.md` first. In addition:

- Every pull request gets an independent review before it merges, and merges
  only on a completed, successful `build-test-linux` run on its head commit.
  A pull request marked ready right after a push can show a skipped run, and
  a skipped run satisfies the branch rule: start a run with
  `gh workflow run ci.yml --ref <branch>` and wait for its conclusion.
- One test fails for reasons outside a change under test:
  `beers_interKP-400-100-5-5_miplp_j4_incumbent_restart` (issue #491). A
  run that fails on it alone is rerun.
- `beers_layers` (`beers/check/check_layers.py`) holds the table of allowed
  include edges between the directories of `beers/`; a new edge needs a line
  there.

## Decisions waiting for the owner

- **Workers asleep at a sub-MIP call.** In a solve with two or more threads,
  worker 0 wakes queued worker tasks only at the top of each loop pass
  (`beers/mip/AsyncTreeSearch.cpp`), and a guessed-cutoff sub-MIP call runs
  inside a pass. If the other workers have not entered their loops, the
  tree runs on worker 0 alone until the call ends. The memory and time
  stops do not depend on them: the call's sub-MIP polls the free-memory
  floor of the solve that runs it beside the tree's stop flag
  (`HighsMipSolver::stopRequested`), and its time limit is what is left of
  the solve's. Waking every queued worker
  before the call would keep the other workers busy during it; it can shift
  trees at two or more threads. Details on issue #473.
- **Pairs the user interface returns.** `column_pairs()` and `row_pairs()` of
  `beers/core/bilevel_heuristic.h` return every pair of the reformulation,
  the tree branches on the registered subset. A panel of 40 instances showed
  no difference when the built-in rounding polish read the subset, so the
  built-in side stays on the full lists.
- **A NaN in three "both sides positive" loops.** The row loop of
  `hasViolatedComplementarityPair` (`beers/mip/MipSolverDataPairs.cpp`)
  counts a pair with a NaN dual and a positive residual as violated, and
  both loops of `ComplementarityCuts::collectViolatedPairs` collect a pair
  with a NaN side; the shared verdict `complBothSidesPositive` counts no
  pair with a NaN side. A comment at each loop says so. The values come from
  the node LP's solution, which nothing checks for finite values, and the
  pairs' reference bounds, which are finite. Moving the loops to the shared
  verdict changes what they report on a NaN point. The choices: keep the
  three loops (a NaN counts as violated), move them to the shared verdict,
  or check the node LP's solution for finite values where it is read.

## Heuristics (`beers/core`)

The heuristics' budget is one ledger per solve (`heuristic_budget.*`,
#532): the drivers admit and charge each run at its call site, and
`heuristic_report` prints its rows. The root heuristic pass holds the
drivers and the state it reads, not the whole `HeuristicManager`.

- **The root dual bound outlives its round.** `HeuristicFacts::root_dual_bound_`
  has one writer, `KktHeuristics`, which records the callback's bound before
  every root heuristic pass and before a separation round's completion
  lane, and the end-of-root bound before the end-of-root no-point fallback.
  The runs of other rounds -- the user entries of a separation round whose
  lane does not run, node PADM, the user node entries -- measure their point
  in hand against whichever of these came last, not against a bound of
  their own round. Giving every round its own bound (a node call: the
  tree's dual bound it publishes) changes the heuristics report and the
  runs: the `pt0` of the `PADM (nodes)` row and of the user heuristics'
  node and separation-round rows and, through the ledger account the
  point-in-hand test picks, its calls, effort and skips and the ledger
  line (#574 measures it on the generalized-interdiction family).
- **Smaller.** `BilevelGreedy::run` returns true for any point produced
  when the completion's own duals are in hand, while its fallback path
  without them applies a strict improvement test against the incumbent
  (the header comment states both). No seed reaches the fallback: a point
  is produced only after a follower solve that leaves its duals. The
  choices: delete the fallback and assert the duals in `finish`, or keep
  it and drop its strict test.

## MIP layer (`beers/mip`, `beers/forked/mip`)

- **`LambdaCleanup.h` and `LambdaProbe.h` in `HighsMipSolverData.h`.**
  `lambda_cleanup_`, `lambda_probe_` and `root_overlay_worker_` are members
  by value.  Owned pointers alone would not keep the two headers from the
  includers: `HighsSearch.h` (a `LambdaProbeWorker` by value) and
  `UserSolutionState.h` (a `LambdaCleanupWorker` by value) include them too.
  Keeping the two headers from the includers takes the workers out of
  those two headers as well.
- **Pair model view.** `LambdaCleanup` and `LambdaProbe` take the whole
  `HighsMipSolverData` and only read it, apart from their own state and
  the solver's profiling clocks. `LambdaCleanup` reads the
  presolved model (pair lists, costs, column and row bounds, integrality),
  the row-wise matrix (`ARstart_`, `ARindex_`, `ARvalue_`, `getRow`),
  `feastol`, the pair valuation (`numComplementarityPairs`,
  `complementarityPairValue`), `presolvedRowScale` (row scales and the
  postsolve stack) and the solver's timer, options and profiling.
  `LambdaProbe` reads the presolved model, `feastol` and the pair valuation;
  its node routine changes the node's `HighsDomain` (`changeBound`,
  `propagate`, `backtrack`), and that domain's propagation reaches the whole
  MIP data through its solver pointer, so a view does not let the probe run
  without a MIP solver. `LambdaCleanup` already runs on a
  `HighsMipSolverData` built from an LP without a solve
  (`TestLambdaCleanupSparse`). A view that does not call back into the MIP
  data needs the pair valuation and the row-wise matrix in a type of their
  own that `HighsMipSolverData` holds; the pair valuation is also read by
  branching, cuts, restarts and the root heuristics.
- **Beers code left inside upstream functions** (issue #453). The Beers
  blocks of `solvingReport`, `printDisplayLine`, `runSetup`,
  `queryExternalSolution`, `HighsSearch::evaluateNode` and `branch` that
  stand on their own are member functions; what is left is woven into
  upstream statements or is a few lines, and a cut would need shared
  mutable locals, reordered statements or a function per line:
  - `solvingReport`: the report's line shapes with the bilevel label width
    (`bl`, `lw`, `row`, `cont`, `num`, about 15 lines) through which every
    upstream row prints; the preparation time folded into the -V Timing
    tree (about 10 lines); the LP-iteration breakdown and synthetic ticks
    split into a -V branch and a plain-MIP branch (about 35 lines); the
    bilevel status text, the unbounded reason, the complementarity
    violation, the guessed-cutoff iterations and the heuristics report
    call (3 to 6 lines each).
  - `printDisplayLine`: the header's terminal styling (about 35 lines) and
    the bold source and best-solution fields with the dimmed diagnostic
    field (about 35 lines), both wrapped around upstream's format strings;
    the tree-view branch around upstream's row print; the root-phase
    suppression with its callback (8 lines, a return); the
    complementarity header strings and the tree snapshot call.
  - `runSetup`: the symmetry gate with the capacity-cut guard (about 25
    lines, mostly comment), which rewrites upstream's `detectSymmetries`
    statement and reads its local `num_binary`; the model sentence with
    its pair count and its bilevel suppression, which rewrite upstream's
    log statement; single statements between upstream statements (the
    user-solution node cadence, the deferred node queries, the leverage
    pairs, the candidate one-opt setup, the probe's improving bound, the
    pair lineage, the fractional-fixing trace, the debug solution's
    domain registration).
  - `queryExternalSolution`: the hook-or-callback dispatch with the root
    lambda overlay, which rewrites upstream's `use_callback` condition;
    the certifier installation and the scope that charges the callback
    time (about 40 lines, mostly comment), wrapped around upstream's
    `callbackAction` call; the certification and the solution source and
    letter that make the arguments of upstream's `addIncumbent` call
    (about 25 lines).
  - `evaluateNode`: the evaluation's upper limits read once and given back
    by a scope object on every return (about 30 lines), and the node
    profile's whole-call timer, both alive until the function returns; the
    profile's timers around upstream's propagation, LP solve, commit and
    reduced-cost steps; the lambda-probe flags that later steps read
    (`lprobe`, `lprobe_reeval`); the node solve through the relaxation
    (request, purpose scopes, outcome), which takes the place of
    upstream's LP calls; the leaf acceptance (about 75 lines), whose
    rejected-leaf retry, branchable pairs and closure rule rewrite
    upstream's leaf statements and change the local `rejected` that later
    statements read; the rejected-leaf state reset, the upper-limit
    assertion, the parent observation flag and the tight-retry read and
    condition on upstream's pseudocost observation (a few lines each).
  - `branch`: the node profile's timer, alive until the function returns;
    the closure of a node whose heuristic LP was interrupted and the
    recovery return (a few lines of code each, under long comments); the
    open-pair branching that replaces upstream's closure of a node whose
    LP no method solves, inside upstream's nested re-solves; the worker
    and work tally of the fresh LP and the kept basis of the child (a few
    lines each).
  - `performRestart`: the bilevel annotations (pairs, row pairs, strong-
    duality template, driver marker) moved out of the presolved model and
    back around the rebuild from the LP relaxation, which takes the place
    of upstream's copy of the LP; the rebuild signature and the
    pair-restart size taken before upstream's re-presolve and compared and
    logged after it, which carry locals across upstream statements; the
    cut removal, which sits after the re-presolve and before the root
    finalization rather than after `runSetup`; the guessed-cutoff request,
    the display flag, the probe's improving bound and the plain-LP point
    (a few lines each).

## LP engine and its interface (`beers/lp`, `beers/lp_iface`)

- **The three engine-status-to-result switches** of the engine's owners
  differ on purpose, and each switch's cases carry the owner's own
  solution statuses, so a shared mapping of the seven statuses removes no
  switch. The simplex interface's own engine (`answeredStatus` in
  `BeersSimplexOwnEngine.cpp`, then `modelStatusOfEngine` in
  `BeersHighsConversions`) maps to the object's model status, not to
  `LpStatus`; it answers Infeasible only with a ray and an iteration limit
  only when it is not the engine's internal cap. The node route
  (`BeersLpRoute::fillResult`, with the Unbounded and work-stop rules in
  `solveOnce`) answers Infeasible without a ray test, Unbounded only for
  cold and auxiliary solves, maps its default branch to kError with native
  code -1, reports the dual status Feasible except for Unbounded (none),
  and takes the trivial bound whenever the engine's objective is no bound.
  The cleanup lane (`BeersLpCleanupLane::solve`) answers Infeasible only
  with a ray, maps a work stop to kWorkLimit with the native code of an
  interrupt, leaves its default branch unanswered, reports the dual status
  Feasible for Optimal and Cutoff and Infeasible for Unbounded, and keeps
  the engine's objective for Optimal and Unbounded.
- **The routes facade reads and writes the node route's state directly**
  in 127 places (`BeersLpRoutes.cpp` 113, `BeersLpRoutesReport.cpp` 14):
  the live state and its answer for the answer views and the basis
  services (`live` 48, `current` 6, `last_result` 1, `cold_current` 3,
  `saved` 6), the start store (8), the workspace (6), the node counters
  (13: the column, coefficient and row event counts, the probe walls, the
  parent requests, `nodeStats` and the report), the configuration
  (`enabled` 14, `aux_class` 4, `report` 3, `report_level` 10) and the
  per-request scratch (`step_max` 2, `row_del` 2, `primal_tolerance_moved`
  1). The node route owns every group; none has an accessor.
- **The routes' host interface** (25 functions and the destructor) has one
  implementation and no test double. The cold route (`BeersLpColdRoute`)
  calls 13 of them itself (`basisValid`, `chargeEngine`, `effort`,
  `expandReduced`, `nativeSolveRequired`, `nativeStatusCode`,
  `objectiveSense`, `reduceModel`, `reducesModels`, `releaseReduction`,
  `resolvedMethod`, `setBasis`, `solveDefaults`) and reaches all others
  but `clearSolverState` through the node route's engine solve, so a test
  double for the cold route alone is one of nearly the whole interface.
- **Smaller.** `BeersSimplexRoutesHost` converts `LpReturn` to the
  object's call status inline in four places, with two different mappings
  (a warning is an error in three, a warning in one), and maps the
  presolve status inside its reduction; `LpRequestDump.cpp` keeps a file
  banner that calls it neutral; `BEERS_LP_NODE_LP_REPORT`,
  `BEERS_LP_DUMP`, `BEERS_LP_SLOW_LOG` (and, in `beers/mip`,
  `BEERS_LP_PROBE_LOG`) are read by `getenv` outside the engine's
  snapshot, and `BEERS_LP_PERTURB_MAX_ROWS` is an environment variable
  that changes the search.
- **The Farkas test of `DualSimplex` has no direct unit test.**
  `farkasTest` reads the BTRAN row of the leaving row that the loop's
  `prepareRow` leaves in the engine's scratch, and `farkasCheck` the
  multiplier vector its caller fills; neither can be called on a prepared
  state through the test hooks, so the test covers them only through
  whole solves (the `testFarkas*` cases). The Lagrangian bound and the full
  verification pass have direct tests through the hooks.

## Architecture and library

- **Environment settings** that change behaviour are read where they are
  used, some on every call, some once per process, and validated in four
  places that check different things. The helpers of
  `beers/util/env_flag.hpp` warn on a malformed value and keep the default
  (`beers_env_on` warns and turns the switch on; `beers_env_switch` is
  silent and leaves the refusal to its caller). The retired-name check stops
  the executable, `Solver::solve` and, for a model with complementarity
  pairs, `Highs::callSolveMip`. The executable's `main` stops on a malformed
  `BEERS_LP_DUMP` or `BEERS_TEST_PADM_NODE_FREQ`, and `Solver::solve` throws
  on a bad `BEERS_TICKS_PER_SEC`. A malformed `BEERS_LP_DUMP` ends a library
  caller's process with `_Exit(1)` at its first LP solve. Every read goes
  through the one reader and the one warning form. Open: one snapshot per
  solve, and the owner's rule that a malformed value is an error (a startup
  error in the executable, an error return of the solve call for a library
  caller, `BEERS_LP_DUMP` included).
- **`beers/util` is a leaf only at header level.** The bodies of its headers
  live in `beers/data/log_layout.cpp` and `beers/core/feature_controls.cpp`;
  the latter is the option table, the banner text and the environment check
  in one file. Three headers that live in `beers/util` declare their
  contents in `namespace beers::core`.
- **The search decodes the node relaxation's start handle**, which the
  interface calls opaque (`DefaultNodeRelaxation::startBasis` in the forked
  search), and the branching code reaches the cleanup worker with a
  `dynamic_cast`; `beers/node` and `beers/mip` include each other.
- **`beers/data`** stays in the include cycle of the kernel through logic
  shared by `model_ops` and `aux_lp`.
- **`beers/lp_iface`** holds two layers, and the engine registers through a
  link side effect.
- **The bilevel types nested in the forked `HighsLp.h`** reach about 150
  translation units; they can move to their own header without a change at
  a call site.
- **`main` of the executable** is one function of about 580 lines
  (`beers/app/RunBeers.cpp`).
- **The run log.** The Beers-written log goes through
  `beers::util::log_out()`; the blocks written through the HiGHS log follow
  the HiGHS log options. A caller that wants one stream sets both.

## Tests (`beers/check`)

- **Tests that read verdicts from logs.** `TestProbeCapout` calls the probe
  pass directly but reads its counters from a trace file; three environment
  switches that exist for tests sit in production code (`solver.cpp`,
  `RunBeers.cpp`, `SdCapBoundCuts.cpp`); about ten parameter variables stay
  alive because tests use them.
- **Shared test support is adopted by a third of the checkers.**
  `beers_check_lib.py` serves 11 of 32 Python checkers; four assertion
  styles and six private copies remain in the C++ programs.
- **Labels follow the command line, not what a test does.** 26 tests labelled
  `beers_unit` solve benchmark instances; the engine's broadest conformance
  run carries the label `upstream`.
- **Every Beers test depends on a fixture that builds.** `ctest -R` of one
  test runs `cmake --build` first, and test binaries started by hand while
  a parallel `ctest` runs can meet a library that is being relinked.
- **The reference table has no entry for an infeasible or unbounded
  instance**, so `check_kkt_bounds.py` fails every such answer; nine
  instance tests have no reference because their instances are not solved
  within an hour or end on node limits.
- **The floor tests.** `beers_submip_call_starting_stopped` (`-j 4`) and
  `_j1` raise the memory at a guessed-cutoff call's start and hold the
  calling thread past one floor reading interval; the call must end at its
  first floor test without an LP iteration, which does not depend on the
  machine's speed. They do not say which of the sub-MIP's polls before its
  first LP iteration (presolve, the entry check, the limit check before the
  root) ended the call. `beers_floor_during_submip_root` (`-j 4`) and `_j1`
  raise it inside the call's own first floor reading from its root probe,
  so the call trips the floor while its sub-MIP works; they depend on the
  clock only in that a reading of the call must fall inside its root probe
  (about 1.8 s against one reading per 0.25 s). `beers_floor_during_submip_sweep_j1`
  places that reading in the probe's propagation-only sweep by pausing the
  calling thread at the pass's warm base solve.
- **Oversized test files** (`TestBeersLpDualSimplex.cpp`,
  `TestBeersObjectLpCalls.cpp`) and Beers registrations inside the upstream
  check file.

## Leave alone

The engine core and its factor family, the ratio test, the PADM library,
`ModelBuilder`, the node-relaxation interface header, the heuristic hook, the
branching registries, the forked/pristine split, the user-heuristic API,
`ProbePass`, `AsyncTreeSearch`, `PairRestartCheck`, the member-file split of
the MIP data, the display seam, `solver.h`, the test registration helpers.
