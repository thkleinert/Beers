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
  (the header comment states both; no seed reaches the fallback).

## MIP layer (`beers/mip`, `beers/forked/mip`)

- **`LambdaCleanup.h` and `LambdaProbe.h` in `HighsMipSolverData.h`.**
  `lambda_cleanup_`, `lambda_probe_` and `root_overlay_worker_` are members
  by value.  Owned pointers alone would not keep the two headers from the
  includers: `HighsSearch.h` (a `LambdaProbeWorker` by value) and
  `UserSolutionState.h` (a `LambdaCleanupWorker` by value) include them too.
  Keeping the two headers from the includers takes the workers out of
  those two headers as well.
- **Pair model view.** `LambdaCleanup` and `LambdaProbe` take the whole
  `HighsMipSolverData`; a narrow view of the pair model would let both be
  tested on their own.
- **Small rules written many times.** "The model has complementarity pairs"
  (about 58 places) and closing the tree (6 places).
- **Three loops test "both sides positive" in a form that differs from the
  shared verdict on NaN** (`hasViolatedComplementarityPair` row loop and
  both loops of `collectViolatedPairs`); they are left open-coded for that
  reason.
- **Complementarity presolve** (`beers/presolve/ComplementarityPresolve.cpp`,
  about 2,800 lines, state on `HPresolve`) and the complementarity
  propagation queue as loose members of `HighsDomain`.
- **Upstream functions grown by Beers blocks**: `queryExternalSolution`,
  `HighsSearch::evaluateNode` and `branch`, `solvingReport`, `runSetup`,
  `performRestart`, `printDisplayLine` (issue #453).

## LP engine and its interface (`beers/lp`, `beers/lp_iface`)

- **The three engine-status-to-result switches** of the engine's owners
  differ on purpose (default branch, dual status, when Infeasible is
  answered, the trivial objective bound); a shared mapping of the seven
  statuses is possible, a shared switch is not.
- **The node route and its cold route are one class**, and the routes
  facade reaches into the route's state in about 125 places. The cold
  route as its own unit. The engine's primal retry after a decline is
  written twice, as two rules: the heuristic-LP retry in `trySolve` starts
  from the basis the declined solve reached, after a first solve outside
  the cold route; the cold route's retry starts from the slack basis and
  only when no postsolved basis was installed.
- **The routes' host interface** (26 functions) has one implementation and no
  test double; three facade functions have no caller.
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
  places that check different things; a malformed `BEERS_LP_DUMP` stops
  only the executable. One snapshot and one error function.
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
