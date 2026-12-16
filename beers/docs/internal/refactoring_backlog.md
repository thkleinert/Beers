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
- **Reduced-LP engine of the cold route.** It does not switch on the recovery
  restarts although its comment says so and the other standalone engine does
  (`beers/lp_iface/BeersLpRoute.cpp` against `beers/lp_iface/BeersSimplex.cpp`).
- **Profiling counters.** Tree workers write them without protection, so a
  profiled run at two or more threads races.

## Heuristics (`beers/core`)

A pull request in work (#532, issue #461) replaces the budget logic of the
heuristics with one ledger per solve: `heuristic_budget.*`, admission and
caps at the call sites in `root_heuristic_pass`, the drivers and the node
cadence, and rows of `heuristic_report`. The first three items below touch
the same code and start after it is merged.

- **The root pass does three drivers' work.** `RootHeuristicPass` holds the
  whole `HeuristicManager`. `root_heuristic_pass.cpp` contains the
  dual-vertex lane (it decides the no-point fallback by comparing a string
  from the engine and writes the search's state; the same rule also lives in
  `DvsDriver::dvs_nopoint`), the loop over the user heuristics' root slots,
  and a copy of the greedy driver's completion for the separation-round
  lane; it writes fields of the budget directly. Move each part to its
  driver and hand the pass the drivers only.
- **`HeuristicFacts` is shared mutable state.** `root_dual_bound_` is written
  in three units, and `pass_has_point_` is a function the pass installs so
  that every driver's `point_in_hand` calls back into the pass. Give each
  value one writer and pass the round's state explicitly. One step can
  change the heuristics report.
- **Heuristic options are not resolved in one place.** Five environment
  reads sit outside `HeuristicOptions::resolve`, one of them on every call,
  and the caps of the dual-vertex search and the no-point cap come from a
  configuration struct in `beers/mip/root_primal.hpp`.
- **`user_heuristic_host.cpp` is three units.** The context and sink classes,
  the two services (`follower_response` and the completion), and the
  scheduling. Certification of a candidate under a budget is written once
  for the root path and once for the node path.
- **Smaller.** Every driver constructor takes the same six shared
  references; the strategy-cut diagnostic lives in `HeuristicReport` and
  keeps a counter on the manager; `KktView` exposes the whole lower-level
  presolve object; `kkt_model.h` includes the PADM header for one enum; the
  header comment of `BilevelGreedy::run` says it returns true only for a
  strictly better point while the code returns true for any point produced,
  and its fallback path without duals still applies the strict test.
- **Pair storage.** `KktModel` keeps the pairs as four lockstep vectors
  beside the per-pair record the MIP side has; one record type with a flag
  for "registered" removes the lockstep rule.

## MIP layer (`beers/mip`, `beers/forked/mip`)

- **Root probe.** `HighsMipSolverData::complementarityRootProbe`
  (`beers/mip/MipSolverDataProbe.cpp`) is one function of about 470 lines,
  and `probePass` is a one-line forwarder. The admission of the root probe
  and that of the cutoff check are two different rules (per-pass budget with
  a floor after a restart against a total), so they stay two functions.
- **`HighsLpRelaxation` holds about 60 Beers fields**, among them the face
  lane's cluster; its copy constructor decides field by field what a copy
  keeps, and seven solve-purpose flags are set and cleared in pairs at about
  20 call sites. Group the fields into owned types that keep the copy rule,
  and replace the flag pairs by a scoped context.
- **Certification repair LP.** Four loose fields on `HighsMipSolverData` and
  a block of about 230 lines inside the upstream function
  `transformNewIntegerFeasibleSolution`.
- **Loose clusters on `HighsMipSolverData`.** The asynchronous incumbent
  limits and the root-LP flags; `LambdaCleanup.h` and `LambdaProbe.h` are
  members by value.
- **Pair model view.** `LambdaCleanup` and `LambdaProbe` take the whole
  `HighsMipSolverData`; a narrow view of the pair model would let both be
  tested on their own.
- **Small rules written many times.** "The model has complementarity pairs"
  (about 58 places) and closing the tree (6 places).
- **Three loops test "both sides positive" in a form that differs from the
  shared verdict on NaN** (`hasViolatedComplementarityPair` row loop and
  both loops of `collectViolatedPairs`); they are left open-coded for that
  reason.
- **Diagnostics.** The global `dstat` and `g_coupling_stats`
  (`beers/mip/LpRelaxationMembers.cpp`); the latter builds its column map
  once per process, so its numbers are wrong in a second solve of a process.
- **Complementarity presolve** (`beers/presolve/ComplementarityPresolve.cpp`,
  about 2,800 lines, state on `HPresolve`) and the complementarity
  propagation queue as loose members of `HighsDomain`.
- **Upstream functions grown by Beers blocks**: `queryExternalSolution`,
  `HighsSearch::evaluateNode` and `branch`, `solvingReport`, `runSetup`,
  `performRestart`, `printDisplayLine` (issue #453).

## LP engine and its interface (`beers/lp`, `beers/lp_iface`)

- **`BeersSimplex` runs two engine paths**, its own `DualSimplex` and the
  routes host, and every service branches between them; four translations
  from engine to object conventions (status map, fixed-variable status,
  sign of the logical column, condition estimate) are written once per
  path. Split into an own-engine part, a routes-host part and one
  conventions header; the condition estimate differs between the paths.
- **The three engine-status-to-result switches** of the engine's owners
  differ on purpose (default branch, dual status, when Infeasible is
  answered, the trivial objective bound); a shared mapping of the seven
  statuses is possible, a shared switch is not.
- **The node route passes its solve mode through six member flags** set
  before `solve()` and reset after it; the primal retry after a decline is
  written twice; the routes facade reaches into the route's state in about
  125 places. A `SolveMode` parameter, then the cold route as its own unit.
- **26 fields of the engine's `Config` are written only by tests**, some
  selecting behaviour production never runs (free-column mode 4, Dantzig
  pricing); one field is written by nobody. A test-overrides struct behind
  `testHooks()`, and deletions that need the owner's word.
- **The routes' host interface** (26 functions) has one implementation and no
  test double; three facade functions have no caller.
- **Smaller.** Status conversions outside `BeersHighsConversions`;
  `BeersObjectLp` keeps six forwarding functions and a file banner that calls
  it neutral; `LpBasis` carries a payload field nobody writes; three
  `BEERS_LP_*` variables are read by `getenv` outside the engine's snapshot,
  and `BEERS_LP_PERTURB_MAX_ROWS` is an environment variable that changes
  the search.
- **Kernels of `DualSimplex`.** The Lagrangian bound, the Farkas test and the
  full verification pass use shared scratch, other member functions and
  side effects on the proof state; none is a pure extraction, so they have
  no direct unit tests.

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
  (about 1.8 s against one reading per 0.25 s).
- **Oversized test files** (`TestBeersLpDualSimplex.cpp`,
  `TestBeersObjectLpCalls.cpp`) and Beers registrations inside the upstream
  check file.

## Leave alone

The engine core and its factor family, the ratio test, the PADM library,
`ModelBuilder`, the node-relaxation interface header, the heuristic hook, the
branching registries, the forked/pristine split, the user-heuristic API,
`ProbePass`, `AsyncTreeSearch`, `PairRestartCheck`, the member-file split of
the MIP data, the display seam, `solver.h`, the test registration helpers.
